"""Máscara de uma referência a depletar (bactérias) contra os genomas que se quer preservar (vírus e fagos).

Um índice bacteriano cru remove fagos e profagos junto com as bactérias, porque o genoma bacteriano contém profagos.
A receita (Hostile: Constantinides, Hunt & Crook, Bioinformatics 2023) corta os genomas a preservar em janelas de
150 pb, alinha as janelas à referência e troca por `N` o que alinhou. Duas diferenças: as janelas andam de 25 em 25 pb,
e o alinhamento é **repetido contra a referência já mascarada até não sobrar nenhum** — numa passada só o minimap2
devolve o melhor lugar de cada janela e os profagos parecidos em outros pontos ficam sem máscara.

O alinhamento das janelas é `minimap2 -x sr`, sem `-c`. A referência é lida e regravada um registro por vez: a memória
é a da maior sequência, não a do arquivo. A máscara não protege vírus ausentes do FASTA de preservação. Sequências da
referência são ligadas aos intervalos do PAF pelo nome (o primeiro token do cabeçalho, como no minimap2): nome repetido
é recusado antes de criar a pasta. Antes de criar a pasta de saída, `conferir_recursos` estima o disco (janelas, cópias
da referência e índice) e avisa no stderr o número de janelas e que o tempo não foi calibrado.
Os intervalos mascarados ficam em `mascara.bed`.
"""
import os
import re
import sys

from . import disco, ferramentas, memoria, seguranca
from .erros import ErroDeUso
from .fastq import GZIP_DANIFICADO, abrir, explicar_danificado
from .filtro import PRESET

JANELA = 150     # comprimento das janelas dos genomas a preservar
PASSO = 25       # distância entre o começo de duas janelas
RODADAS = 10     # teto de repetições
AVISO_JANELAS = 100_000  # a partir daqui o aviso de escala/tempo é explícito
FOLGA_DISCO = 50_000_000
BYTES_POR_JANELA = JANELA + 32   # cabeçalho, quebras de linha e folga
ESPACO_ASCII = " \t\n\v\f\r"   # o que separa o nome no minimap2 (isspace do C); NBSP e outros Unicode não
_SEPARA_NOME = re.compile(f"[{re.escape(ESPACO_ASCII)}]")


def registros(fasta):
    """(cabeçalho sem '>', sequência) de um FASTA, gzip ou não, um registro por vez."""
    cabecalho, partes = None, []
    with abrir(fasta) as fh:
        for linha in fh:
            if linha.startswith(">"):
                if cabecalho is not None:
                    yield cabecalho, "".join(partes)
                cabecalho, partes = linha[1:].strip(ESPACO_ASCII), []
            elif cabecalho is not None:
                partes.append(linha.strip())
    if cabecalho is not None:
        yield cabecalho, "".join(partes)


def gravar_janelas(fastas, destino):
    """Grava em `destino` as janelas de `JANELA` pb, a cada `PASSO` pb, de todos os `fastas`; devolve quantas."""
    n = 0
    with open(destino, "x") as saida:
        for fasta in fastas:
            for _, seq in registros(fasta):
                for i in range(0, max(1, len(seq) - JANELA + PASSO), PASSO):
                    if seq[i:i + JANELA]:
                        n += 1
                        saida.write(f">j{n}\n{seq[i:i + JANELA]}\n")
    return n


def n_janelas_de(seq):
    """Quantas janelas de `JANELA` pb, a cada `PASSO` pb, cabem em `seq` (a mesma conta de `gravar_janelas`)."""
    n = 0
    for i in range(0, max(1, len(seq) - JANELA + PASSO), PASSO):
        if seq[i:i + JANELA]:
            n += 1
    return n


def nome_paf(cabecalho):
    """O nome da sequência no PAF do minimap2: o cabeçalho até o primeiro espaço ASCII (espaço, tab etc.). Um espaço
    Unicode (NBSP) fica no nome, como no minimap2 2.28; `str.split()` o cortaria e a máscara não casaria com o PAF."""
    return _SEPARA_NOME.split(cabecalho.strip(ESPACO_ASCII), maxsplit=1)[0]


def estimar(fasta, preservar):
    """(janelas, bases da referência, bases a preservar) sem gravar arquivo. Recusa nome repetido na referência e
    .gz danificado (os arquivos são lidos inteiros aqui, antes de criar a pasta)."""
    lendo = None
    try:
        n_janelas = bases_preservar = 0
        for lendo in preservar:
            for _, seq in registros(lendo):
                bases_preservar += len(seq)
                n_janelas += n_janelas_de(seq)
        lendo = fasta
        return (n_janelas, _bases_sem_nome_repetido(fasta), bases_preservar)
    except (*GZIP_DANIFICADO, UnicodeDecodeError) as e:
        raise ErroDeUso(f"{explicar_danificado(lendo, e)} O índice não foi criado.") from e


def _bases_sem_nome_repetido(fasta):
    bases_ref = 0
    vistos = set()
    for cabecalho, seq in registros(fasta):
        if nome_paf(cabecalho) in vistos:
            raise ErroDeUso(
                f"o FASTA {fasta} tem mais de uma sequência com o nome '{nome_paf(cabecalho)}' (o começo do "
                "cabeçalho, até o primeiro espaço). Com --preservar, a máscara de uma iria também para a outra. O "
                "índice não foi criado: renomeie as sequências repetidas (por exemplo, acrescente _1, _2 ao nome) e "
                "rode de novo.")
        vistos.add(nome_paf(cabecalho))
        bases_ref += len(seq)
    return bases_ref


def previsto_disco(n_janelas, bases_ref):
    """Bytes que a pasta do índice pode chegar a ocupar com `--preservar` (estimativa conservadora e provisória).

    Conta o arquivo de janelas, duas cópias da referência mascarada e a construção do índice (`disco.previsto_indice`,
    com a cópia em partes), mais folga. Não é uma garantia.
    """
    return int(n_janelas * BYTES_POR_JANELA + 2 * bases_ref + disco.previsto_indice(bases_ref, 2) + FOLGA_DISCO)


def conferir_recursos(fasta, preservar, saida):
    """Portão de disco e aviso de janelas/tempo, antes de criar a pasta de saída. Devolve a estimativa."""
    n_janelas, bases_ref, bases_preservar = estimar(fasta, preservar)
    if not n_janelas:
        raise ErroDeUso("--preservar não tem nenhuma sequência: passe o FASTA dos vírus e fagos a preservar")
    necessario, ha = previsto_disco(n_janelas, bases_ref), disco.livre(saida)
    print(
        f"AVISO: indice --preservar vai alinhar {n_janelas} janelas de {JANELA} pb "
        f"(referência com {bases_ref} bases; {bases_preservar} bases a preservar) em até {RODADAS} passagens do "
        "minimap2. O tempo não foi calibrado.",
        file=sys.stderr,
    )
    if n_janelas >= AVISO_JANELAS:
        print(
            f"AVISO: muitas janelas ({n_janelas}); em referência grande isto pode gerar vários GB e demorar bastante. "
            f"Disco previsto (estimativa provisória): cerca de {memoria.gb(necessario)}; livres: {memoria.gb(ha)}.",
            file=sys.stderr,
        )
    if necessario > ha:
        raise ErroDeUso(
            f"o índice com --preservar pode chegar a ocupar cerca de {memoria.gb(necessario)} e só há "
            f"{memoria.gb(ha)} livres no disco de {saida}. A previsão é uma estimativa conservadora e provisória "
            f"({n_janelas} janelas, até {RODADAS} cópias da referência). Libere espaço ou aponte -o para um disco "
            "com mais espaço livre.")
    livre_mem = memoria.disponivel()
    if livre_mem is not None and bases_ref > 0 and bases_ref > livre_mem * 0.5:
        print(
            f"AVISO: a referência tem {memoria.gb(bases_ref)} em bases, e há {memoria.gb(livre_mem)} de memória "
            "disponível; o minimap2 pode não caber. Isto não é um portão: a execução segue.",
            file=sys.stderr,
        )
    return dict(janelas=n_janelas, bases_ref=bases_ref, previsto_bytes=necessario, livre_bytes=ha)


def unir_intervalos(por_seq):
    """Une intervalos sobrepostos ou encostados, por sequência."""
    unido = {}
    for nome, pares in por_seq.items():
        out = []
        for a, b in sorted(pares):
            if a >= b:
                continue
            if out and a <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], b))
            else:
                out.append((a, b))
        if out:
            unido[nome] = out
    return unido


def gravar_bed(destino, intervalos):
    """BED de intervalos mascarados (0-based, como o PAF): nome, início, fim."""
    with open(destino, "x") as saida:
        for nome in sorted(intervalos):
            for a, b in intervalos[nome]:
                saida.write(f"{nome}\t{a}\t{b}\n")


def alinhados(minimap2, alvo, janelas, log, threads=1):
    """{nome da sequência do alvo: [(início, fim)]} dos trechos em que alguma janela alinhou."""
    comando = [minimap2, "-x", PRESET, "-t", str(threads), str(alvo), str(janelas)]
    processo = ferramentas.iniciar(comando, log)
    intervalos = {}
    try:
        for linha in processo.stdout:
            c = linha.split("\t")
            if len(c) >= 9:
                intervalos.setdefault(c[5], []).append((int(c[7]), int(c[8])))
    finally:
        processo.stdout.close()
        ferramentas.esperar(processo)
    ferramentas.conferir(comando, processo.returncode, log)
    return intervalos


def aplicar(origem, destino, intervalos):
    """Regrava `origem` em `destino` com os `intervalos` trocados por N; devolve (bases novas mascaradas, bases)."""
    novas = total = 0
    with open(destino, "x") as saida:
        for cabecalho, seq in registros(origem):
            s = bytearray(seq, "ascii")
            for a, b in intervalos.get(nome_paf(cabecalho), ()):
                b = min(b, len(s))
                if a < b:
                    novas += (b - a) - s.count(b"N", a, b) - s.count(b"n", a, b)   # n minúsculo já era N
                    s[a:b] = b"N" * (b - a)
            total += len(s)
            saida.write(f">{cabecalho}\n{s.decode('ascii')}\n")
    return novas, total


def mascarar(minimap2, fasta, preservar, pasta, log, threads=1):
    """Cria `pasta` (nova) com a referência mascarada; devolve (caminho do FASTA mascarado, o que foi feito).

    O segundo valor vai para o `indices.json`: quantas bases viraram N, em quantas rodadas, e se o alinhamento parou
    sozinho (`convergiu`) ou no teto de `RODADAS`.
    """
    pasta = seguranca.criar_diretorio(pasta)
    janelas, mascarado, novo = pasta / "janelas.fna", pasta / "mascarado.fna", pasta / "mascarado.novo.fna"
    n_janelas = gravar_janelas(preservar, janelas)
    if not n_janelas:
        raise ErroDeUso("--preservar não tem nenhuma sequência: passe o FASTA dos vírus e fagos a preservar")
    origem, mascaradas, convergiu = fasta, 0, False
    todos = {}
    for rodada in range(1, RODADAS + 1):
        intervalos = alinhados(minimap2, origem, janelas, log, threads)
        for nome, pares in intervalos.items():
            todos.setdefault(nome, []).extend(pares)
        novas, total = aplicar(origem, novo, intervalos)
        os.replace(novo, mascarado)
        origem, mascaradas = mascarado, mascaradas + novas
        if not novas:
            convergiu = True
            break
    unidos = unir_intervalos(todos)
    gravar_bed(pasta / "mascara.bed", unidos)
    return mascarado, dict(preservar=[str(p) for p in preservar], janela_pb=JANELA, passo_pb=PASSO, janelas=n_janelas,
                           rodadas=rodada, convergiu=convergiu, bases_mascaradas=mascaradas, bases_total=total,
                           intervalos=sum(len(v) for v in unidos.values()))
