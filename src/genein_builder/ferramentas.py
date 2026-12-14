"""Ferramentas externas (minimap2 e MEGAHIT): localizar, conferir a versão e rodar com o stderr guardado em log.

As versões são fixas porque são as únicas testadas. O minimap2 (licença MIT) e o MEGAHIT (GPL-3.0-or-later) são
usados só como executáveis externos e não são redistribuídos com este programa. O filtro lê o PAF do minimap2,
inclusive a marca de primário/secundário (`tp:A`). A correção r1299 do minimap2 2.31 muda a escolha entre primário e
secundário; o efeito disso no filtro não foi medido (ver docs/manual.md, "Limitações").
"""
import os
import re
import shutil
import signal
import subprocess
import sys
from pathlib import Path

from . import __version__, memoria
from .erros import ErroDeExecucao, ErroDeUso

VERSOES = {"minimap2": "2.28", "megahit": "1.2.9"}
LINHAS_DO_LOG_NO_ERRO = 15
ATIVOS = set()   # programas externos ainda em execução (ver encerrar_ativos)
PICOS_KB = {}    # maior pico de memória (ru_maxrss, kB) por programa externo, pelo nome do executável
COMO_INSTALAR = ("Para instalar o minimap2 2.28 e o MEGAHIT 1.2.9 (com ou sem conda), rode ./instalar.sh na pasta "
                 "do genein-builder; se você instalou com conda, abra o ambiente antes: conda activate genein-builder. "
                 "Depois confira com: genein-builder conferir")


def localizar(nome, caminho=None):
    """Caminho do executável `nome`, depois de conferir que a versão é a exigida."""
    return localizar_todos({nome: caminho})[nome]


def localizar_todos(caminhos):
    """{nome: caminho resolvido} para cada programa de `caminhos` ({nome: caminho dado ou None}). Se algum falta ou
    tem outra versão, um único erro lista todos, para não descobrir um de cada vez."""
    achados = {nome: _conferir(nome, caminho) for nome, caminho in caminhos.items()}
    problemas = [problema for _, problema in achados.values() if problema]
    if problemas:
        raise ErroDeUso("; ".join(problemas) + ". " + COMO_INSTALAR)
    return {nome: exe for nome, (exe, _) in achados.items()}


def _conferir(nome, caminho=None):
    """(caminho resolvido, None) se a versão é a exigida; (None, o problema) se não."""
    exigida = VERSOES[nome]
    exe = caminho or shutil.which(nome)
    if not exe or not Path(exe).is_file():
        return None, f"{nome} {exigida} não encontrado{f' em {caminho}' if caminho else ' no PATH'}"
    achada = versao(exe)
    if achada != exigida:
        return None, f"{nome}: é exigida a versão {exigida}, mas {exe} tem {achada or 'versão ilegível'}"
    return str(Path(exe).resolve()), None


def conferir_ambiente():
    """(linhas, pronto): versões, caminhos, memória e CPUs, para `genein-builder conferir` e a `tela`."""
    linhas = [f"genein-builder {__version__}, Python {sys.version.split()[0]}", ""]
    pronto = True
    for nome in VERSOES:
        exe, problema = _conferir(nome)
        pronto = pronto and not problema
        linhas.append(f"[ok] {nome} {VERSOES[nome]}: {exe}" if exe else f"[falta] {problema}")
    if not pronto:
        linhas += ["", COMO_INSTALAR]
    livre = memoria.disponivel()
    linhas += ["", f"Memória disponível: {memoria.gb(livre) if livre is not None else 'desconhecida'}",
               f"CPUs: {os.cpu_count()}", "",
               "No WSL, a memória do Linux é por padrão metade da do Windows (memory= no .wslconfig muda isso).",
               "Prefira guardar saídas e índices no disco do Linux (~) em vez de /mnt/c."]
    return linhas, pronto


def versao(exe):
    """Número da versão impresso por `exe --version` ('2.28-r1209' → '2.28', 'MEGAHIT v1.2.9' → '1.2.9'), ou None."""
    try:
        r = subprocess.run([str(exe), "--version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    m = re.search(r"\d+(\.\d+)+", r.stdout + r.stderr)
    return m.group(0) if r.returncode == 0 and m else None


def _abrir(comando, **opcoes):
    """Cada programa externo ganha um grupo de processos próprio e fica em `ATIVOS` até terminar, para que uma
    interrupção (Ctrl+C, SIGTERM, terminal fechado) encerre também os filhos dele (o MEGAHIT inicia outros)."""
    processo = subprocess.Popen(comando, start_new_session=True, **opcoes)
    ATIVOS.add(processo)
    return processo


def encerrar_ativos(espera=5.0):
    """Encerra os grupos dos programas externos ainda em execução: SIGTERM, e SIGKILL se não saírem a tempo."""
    for processo in list(ATIVOS):
        _sinalizar_grupo(processo, signal.SIGTERM)
        try:
            processo.wait(timeout=espera)
        except subprocess.TimeoutExpired:
            pass
        # O líder pode sair e deixar filhos que ignoraram o SIGTERM: o grupo inteiro recebe SIGKILL.
        _sinalizar_grupo(processo, signal.SIGKILL)
        try:
            processo.wait(timeout=espera)
        except subprocess.TimeoutExpired:
            pass
        ATIVOS.discard(processo)


def _sinalizar_grupo(processo, sinal):
    try:
        os.killpg(processo.pid, sinal)
    except (ProcessLookupError, PermissionError):
        pass


def rodar(comando, log):
    """Roda até o fim, com stdout e stderr acrescentados a `log`."""
    with open(log, "a") as fh:
        codigo = esperar(_abrir(comando, stdout=fh, stderr=fh))
    conferir(comando, codigo, log)


def iniciar(comando, log):
    """Inicia o comando com o stdout num pipe de texto e o stderr acrescentado a `log`; devolve o processo."""
    with open(log, "a") as fh:
        return _abrir(comando, stdout=subprocess.PIPE, stderr=fh, text=True)


def esperar(processo):
    """Espera o processo terminar, guarda o pico de memória dele em `PICOS_KB` e devolve o código de saída.

    O `wait4` devolve o uso de recursos daquele processo e dos filhos que ele esperou (o MEGAHIT inicia outros
    processos): é o pico de cada programa em separado, o que o `RUSAGE_CHILDREN` acumulado não dá.
    """
    _, status, uso = os.wait4(processo.pid, 0)
    ATIVOS.discard(processo)
    processo.returncode = os.waitstatus_to_exitcode(status)
    nome = Path(processo.args[0]).name
    PICOS_KB[nome] = max(PICOS_KB.get(nome, 0), uso.ru_maxrss)
    return processo.returncode


def conferir(comando, codigo, log):
    """Erro com o fim do log se o comando terminou com código diferente de zero."""
    if codigo == 0:
        return
    fim = "\n".join(Path(log).read_text(errors="replace").splitlines()[-LINHAS_DO_LOG_NO_ERRO:])
    raise ErroDeExecucao(f"{Path(comando[0]).name} terminou com código {codigo}. Log completo em {log}; fim do log:\n{fim}")
