"""Fronteiras locais Linux/WSL: caminhos MEGAHIT, diretórios privados e publicação atômica."""
import os
import re
import tempfile
from contextlib import contextmanager
from pathlib import Path

from .erros import ErroDeUso

_SEGURO_MEGAHIT = re.compile(r"[A-Za-z0-9_./+\-]+\Z")
FLAGS_DIRETORIO = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW


def caminho_megahit(valor):
    """O caminho absoluto, se o MEGAHIT 1.2.9 o aceita com segurança; senão, ErroDeUso com o que fazer.

    O wrapper 1.2.9 usa shell internamente: argv/-- não protegem metacaracteres. A restrição fica; aqui ela só é
    explicada (e a `tela` e o `lote` a conferem antes, com `problema_megahit`)."""
    p = Path(valor).expanduser().resolve()
    problema = problema_megahit(p)
    if problema:
        raise ErroDeUso(problema)
    return p


def problema_megahit(*caminhos):
    """None se o MEGAHIT aceita todos os caminhos; senão, a explicação em linguagem simples: quais caracteres, quais
    pastas e quais arquivos têm o problema (todos, não só o primeiro) e o que fazer com cada um."""
    pastas, arquivos, ruins = {}, {}, {}
    for caminho in caminhos:
        p = Path(caminho).expanduser().resolve()
        if _SEGURO_MEGAHIT.fullmatch(str(p)):
            continue
        for c in str(p):
            if not _SEGURO_MEGAHIT.fullmatch(c):
                ruins[c] = None
        e_arquivo = p.is_file()
        for i in range(2, len(p.parts) + (0 if e_arquivo else 1)):
            if not _SEGURO_MEGAHIT.fullmatch(p.parts[i - 1]):
                pastas[str(Path(*p.parts[:i]))] = None     # a de fora basta: as de dentro mudam junto
                break
        if e_arquivo and not _SEGURO_MEGAHIT.fullmatch(p.name):
            arquivos[p.name] = None                        # o nome do arquivo: mover não resolve, renomear sim
    if not ruins:
        return None
    nomes = ", ".join("espaço" if c == " " else repr(c) for c in list(ruins)[:6])
    nomes += " e outros" if len(ruins) > 6 else ""
    texto = [f"o montador (MEGAHIT) não aceita com segurança estes caracteres no caminho: {nomes}. Ele só aceita "
             "letras sem acento, números e os sinais / . _ + -."]
    if pastas:
        texto.append(f"Pasta com o problema: {'; '.join(pastas)}. Mova (ou copie) os arquivos para uma pasta "
                     "sem espaço nem acento no caminho, por exemplo ~/amostras, ou renomeie a pasta "
                     "(\"Amostras João\" → \"Amostras_Joao\").")
    if arquivos:
        texto.append(f"Arquivo com o problema: {'; '.join(arquivos)}. Renomeie o arquivo (troque espaço por _ "
                     "e tire os acentos; \"Amostra 1_R1.fq.gz\" → \"Amostra_1_R1.fq.gz\").")
    return " ".join(texto + ["Depois, tente de novo."])


@contextmanager
def diretorio_fd(caminho):
    """Abre cada componente com O_NOFOLLOW; mantém uma âncora mesmo se o nome mudar."""
    p = Path(caminho).absolute()
    fd = os.open(p.anchor, FLAGS_DIRETORIO)
    try:
        for componente in p.parts[1:]:
            novo = os.open(componente, FLAGS_DIRETORIO, dir_fd=fd)
            os.close(fd)
            fd = novo
        yield fd
    finally:
        os.close(fd)


def criar_diretorio(caminho):
    """Destino NOVO 0700. Nunca reaproveita nem muda permissões de pasta do usuário.

    Link simbólico numa pasta acima do destino é resolvido (a pasta fica no caminho real, que é o devolvido); o
    destino em si nunca pode ser um link nem existir.
    """
    p = Path(caminho).absolute()
    p.parent.mkdir(parents=True, exist_ok=True)
    p = p.parent.resolve() / p.name
    try:
        with diretorio_fd(p.parent) as fd:
            os.mkdir(p.name, 0o700, dir_fd=fd)
    except FileExistsError as exc:
        raise ErroDeUso(f"a saída {p} já existe; escolha outra pasta NOVA e privada") from exc
    except OSError as exc:
        raise ErroDeUso(f"não foi possível criar pasta privada sem links em {p}: {exc}") from exc
    return p


def escrever_atomico(caminho, conteudo):
    """mkstemp exclusivo 0600, mesmo diretório ancorado, fsync de arquivo e diretório.

    /proc/self/fd é próprio do alvo Linux/WSL; não depende do nome mutável do pai.
    Escritores concorrentes publicam conteúdo completo; o último replace vence.
    """
    p = Path(caminho)
    with diretorio_fd(p.parent) as dfd:
        fd, tmp = tempfile.mkstemp(prefix=f".{p.name}.", suffix=".tmp", dir=f"/proc/self/fd/{dfd}")
        nome = Path(tmp).name
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(conteudo)
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(nome, p.name, src_dir_fd=dfd, dst_dir_fd=dfd)
            os.fsync(dfd)
        finally:
            try:
                os.unlink(nome, dir_fd=dfd)
            except FileNotFoundError:
                pass
