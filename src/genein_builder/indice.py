"""Índice do minimap2 de um genoma (hospedeiro ou contaminantes), opcionalmente dividido em partes.

Com N partes, o filtro passa as leituras por um índice de cada vez, e o pico de memória é o do maior pedaço, não o do
genoma inteiro; em troca, o `run` lê as leituras N vezes e fica mais lento. Com `preservar`, o genoma é mascarado antes
(`mascara`): é o índice de bactérias que não remove fagos. Memória e disco são conferidos antes de criar a pasta; se a
construção falha ou é interrompida, a pasta nova sai inteira (nada de `partes/` pela metade).
"""
import json
import shutil
import sys
from contextlib import ExitStack
from pathlib import Path

from . import disco, ferramentas, mascara, memoria, seguranca
from .erros import ErroDeUso
from .fastq import GZIP_DANIFICADO, abrir, explicar_danificado
from .filtro import PRESET
from .entradas import sha256_arquivo as entradas_sha256


# O minimap2 parte o índice quando o FASTA passa de `-I` bases, e com índice partido ele relê as consultas a cada
# parte: o filtro envia as leituras por pipe e cruza o PAF na ordem delas, então precisa de índice de uma parte só.
LIMITE_BASES_POR_INDICE = 8_000_000_000
LOTE_MINIMAP2 = "8G"          # `-I` passado ao minimap2: 8 × 2^30 bases, acima do limite conferido aqui


FRACAO_MINIMA_ACGT = 0.5    # abaixo disso o FASTA não parece DNA (proteína, só N): o índice não removeria nada
AMOSTRA_LINHAS = 16         # a fração de ACGT é medida numa linha de sequência a cada 16 (o arquivo inteiro é lido)


def comprimentos(fasta):
    """Comprimento de cada sequência (registro com cabeçalho '>') de um FASTA, gzip ou não, na ordem do arquivo."""
    return _ler_fasta(fasta)[0]


def _ler_fasta(fasta):
    """(comprimentos, fração de A/C/G/T nas linhas amostradas). Lê o arquivo inteiro: .gz danificado para aqui, antes
    de criar a pasta do índice."""
    try:
        return _medir_fasta(fasta)
    except (*GZIP_DANIFICADO, UnicodeDecodeError) as e:
        raise ErroDeUso(f"{explicar_danificado(fasta, e)} Nada foi criado.") from e


def _medir_fasta(fasta):
    tamanhos, acgt, amostradas, n = [], 0, 0, 0
    with abrir(fasta) as fh:
        for linha in fh:
            if linha.startswith(">"):
                tamanhos.append(0)
            elif tamanhos:
                linha = linha.strip()
                tamanhos[-1] += len(linha)
                n += 1
                if n % AMOSTRA_LINHAS == 1:
                    amostradas += len(linha)
                    acgt += sum(map(linha.count, "ACGTacgt"))
    return tamanhos, (acgt / amostradas if amostradas else 0.0)


def distribuir(tamanhos, partes):
    """Parte de cada sequência e bases por parte: a maior sequência primeiro, sempre na parte mais vazia."""
    cargas = [0] * partes
    parte_de = [0] * len(tamanhos)
    for i in sorted(range(len(tamanhos)), key=lambda i: (-tamanhos[i], i)):
        parte_de[i] = cargas.index(min(cargas))
        cargas[parte_de[i]] += tamanhos[i]
    return parte_de, cargas


def conferir_fasta(fasta, partes=1):
    """Recusa, antes de criar qualquer arquivo: FASTA sem sequência, `--partes` maior que o número de sequências e
    parte grande demais para um índice só do minimap2. Devolve os comprimentos das sequências."""
    tamanhos, acgt = _ler_fasta(fasta)
    return _conferir_tamanhos(fasta, tamanhos, partes, acgt)


def resolver_partes(fasta, partes=None, livre=None):
    """(partes, comprimentos, automático): com `partes` None, o menor número de partes que cabe em 80% da memória
    disponível (`partes_sugeridas`); o FASTA é lido uma vez só."""
    tamanhos, acgt = _ler_fasta(fasta)
    automatico = partes is None
    if automatico:
        # nada cabe: tenta com o máximo de partes; o portão de memória recusa e diz o que fazer
        partes = partes_sugeridas(tamanhos, livre)[0] or max(1, min(len(tamanhos), 64))
    return partes, _conferir_tamanhos(fasta, tamanhos, partes, acgt), automatico


def _conferir_tamanhos(fasta, tamanhos, partes, acgt=None):
    n, bases = len(tamanhos), sum(tamanhos)
    if n == 0 or bases == 0:
        raise ErroDeUso(
            f"o FASTA {fasta} não tem nenhuma sequência (faltou o cabeçalho '>' ou as bases estão vazias). "
            "Não é possível criar o índice. Passe um FASTA com ao menos uma sequência.")
    if acgt is not None and acgt < FRACAO_MINIMA_ACGT:
        raise ErroDeUso(
            f"o FASTA {fasta} não parece DNA: só {100 * acgt:.0f}% das bases amostradas são A, C, G ou T (proteína ou "
            "sequência quase toda N). Um índice dele não removeria nada. Passe o genoma em nucleotídeos.")
    if partes > n:
        raise ErroDeUso(
            f"--partes {partes} é maior que o número de sequências no FASTA ({n}); o índice teria partes vazias. "
            f"Use --partes <= {n}.")
    maior = max(distribuir(tamanhos, partes)[1])
    if maior > LIMITE_BASES_POR_INDICE:
        raise ErroDeUso(
            f"o índice é grande demais para o minimap2: com --partes {partes}, a maior parte teria {maior} bases e o "
            f"limite por parte é {LIMITE_BASES_POR_INDICE} (acima disso o minimap2 parte o índice e o filtro não "
            f"funciona). {_partes_que_cabem(tamanhos)}")
    return tamanhos


def _partes_que_cabem(tamanhos):
    """O que fazer quando a parte passa do limite: o menor `--partes` que cabe, ou dizer que nenhum cabe."""
    if max(tamanhos) > LIMITE_BASES_POR_INDICE:
        return "Há uma sequência sozinha acima do limite: este FASTA não pode ser indexado."
    for partes in range(-(-sum(tamanhos) // LIMITE_BASES_POR_INDICE), len(tamanhos) + 1):
        if max(distribuir(tamanhos, partes)[1]) <= LIMITE_BASES_POR_INDICE:
            return f"Use --partes {partes} ou mais."


def conferir_memoria(tamanhos, partes, livre=None, automatico=False, folga=0.8):
    """Recusa, antes de criar a pasta, quando o `minimap2 -d` da maior parte não cabe na memória disponível.

    Sem como medir a memória (fora do Linux), não recusa. A mensagem diz o menor `--partes` que cabe em `folga` da
    memória disponível (a mesma folga da escolha automática).
    """
    livre = memoria.disponivel() if livre is None else livre
    necessario = memoria.bytes_indice(max(distribuir(tamanhos, partes)[1]))
    if livre is None or necessario <= livre:
        return necessario
    sugestao = next((p for p in range(partes + 1, min(len(tamanhos), 64) + 1)
                     if memoria.bytes_indice(max(distribuir(tamanhos, p)[1])) <= folga * livre), None)
    o_que_fazer = (f"Use --partes {sugestao} (cada parte é indexada sozinha; o `run` fica mais lento, porque lê as "
                   "leituras uma vez por parte)" if sugestao else
                   "Nem dividido cabe: rode numa máquina com mais memória livre ou feche outros jobs")
    como = f"em {partes} parte(s), número escolhido automaticamente," if automatico else f"com --partes {partes}"
    raise ErroDeUso(
        f"criar o índice {como} precisa de cerca de {memoria.gb(necessario)} de memória (maior parte: "
        f"{max(distribuir(tamanhos, partes)[1])} bases) e só há {memoria.gb(livre)} disponíveis. {o_que_fazer}. "
        "No WSL, a memória é metade da RAM do Windows por padrão (`memory=` no .wslconfig).")


def partes_sugeridas(tamanhos, livre=None, folga=0.8, maximo=64):
    """(menor `--partes`, memória prevista da maior parte) em que a maior parte cabe no limite do minimap2 e em
    `folga` da memória disponível; (None, None) se nada cabe até `maximo` partes. Só sugere: o portão continua sendo
    `conferir_memoria`."""
    livre = memoria.disponivel() if livre is None else livre
    for partes in range(1, min(len(tamanhos), maximo) + 1):
        maior = max(distribuir(tamanhos, partes)[1])
        necessario = memoria.bytes_indice(maior)
        if maior <= LIMITE_BASES_POR_INDICE and (livre is None or necessario <= folga * livre):
            return partes, necessario
    return None, None


def dividir_fasta(fasta, destino, partes):
    """Divide o FASTA em `partes` arquivos de tamanho parecido, sem quebrar sequência (a maior primeiro, na parte mais
    vazia). Devolve os caminhos. Recusa se alguma parte ficaria vazia ou grande demais."""
    parte_de = distribuir(conferir_fasta(fasta, partes), partes)[0]
    destino = seguranca.criar_diretorio(destino)
    arquivos = [destino / f"parte{n + 1}.fna" for n in range(partes)]
    with ExitStack() as stack:
        saidas = [stack.enter_context(open(a, "x")) for a in arquivos]
        with abrir(fasta) as fh:
            atual, i = None, 0
            for linha in fh:
                if linha.startswith(">"):
                    atual, i = saidas[parte_de[i]], i + 1
                if atual:
                    atual.write(linha)
    return arquivos


def construir(minimap2, fasta, destino, partes=None, threads=1, preservar=(), origem=None, origem_preservados=None,
              mitocondrio=None):
    """Grava destino/parteN.mmi e destino/indices.json; devolve (caminhos dos índices, máscara feita ou None, partes,
    partes escolhidas automaticamente).

    `preservar`: FASTA(s) de vírus e fagos; o que alinha a eles no genoma vira N antes de indexar. O FASTA mascarado
    é intermediário (sai depois de indexado); o que foi mascarado fica em `indices.json`, chave `mascara`, e os
    intervalos em `mascara.bed`. Com `--preservar`, o disco (e um aviso de janelas/tempo) é conferido antes de criar
    a pasta de saída; sem ele, o disco do índice (`disco.conferir_indice`).

    `partes` None: escolhido pela memória disponível. `origem`: o que declarar no `indices.json` (e no RESUMO de cada
    execução) sobre o FASTA; sem ela, o nome e o SHA-256 do FASTA. `origem_preservados`: o mesmo para cada FASTA de
    `preservar`, na ordem. `mitocondrio`: (FASTA, registro) da mitocôndria, indexada à parte em `mito.mmi` (chave
    `mitocondrio` do `indices.json`), para o `run` contar o que ela remove numa linha própria.
    """
    fasta = Path(fasta).resolve()
    preservar = [Path(p).resolve() for p in preservar]
    partes, tamanhos, automatico = resolver_partes(fasta, partes)
    conferir_memoria(tamanhos, partes, automatico=automatico)
    if preservar:
        mascara.conferir_recursos(fasta, preservar, destino)
    else:
        disco.conferir_indice(sum(tamanhos), partes, destino)
    if partes > 1:
        print(f"Índice em {partes} partes: o `run` passa as leituras uma vez por parte e fica mais lento do que com "
              "uma parte só.", file=sys.stderr, flush=True)
    destino = seguranca.criar_diretorio(destino)
    try:
        indices, feita = _construir(minimap2, fasta, destino, partes, threads, preservar)
        mito = _indice_mitocondrio(minimap2, mitocondrio, destino, threads) if mitocondrio else None
    except BaseException:
        shutil.rmtree(destino, ignore_errors=True)       # a pasta é nova: nada do usuário sai junto
        raise
    origem = dict(origem or dict(fasta=fasta.name, sha256=entradas_sha256(fasta)), bases=sum(tamanhos),
                  preservados=origem_preservados or [dict(fasta=p.name, sha256=entradas_sha256(p)) for p in preservar])
    conferidos = indices + ([destino / mito["indice"]] if mito else [])
    seguranca.escrever_atomico(destino / "indices.json", json.dumps(
        dict(fasta=(origem or {}).get("url") or str(fasta), partes=partes, partes_automatico=automatico, preset=PRESET,
             minimap2=ferramentas.VERSOES["minimap2"], indices=[i.name for i in indices], mascara=feita, origem=origem,
             mitocondrio=mito,
             conferencia={i.name: dict(bytes=i.stat().st_size, sha256=entradas_sha256(i)) for i in conferidos}),
        ensure_ascii=False, indent=1) + "\n")
    return indices, feita, partes, automatico


def _construir(minimap2, fasta, destino, partes, threads, preservar):
    minimap2 = str(Path(minimap2).resolve())
    log = destino / "minimap2.log"
    a_indexar, feita = fasta, None
    if preservar:
        a_indexar, feita = mascara.mascarar(minimap2, fasta, preservar, destino / "mascara", log, threads)
        bed = destino / "mascara" / "mascara.bed"
        if bed.is_file():
            bed.rename(destino / "mascara.bed")
            feita = dict(feita, bed="mascara.bed")
    fastas = dividir_fasta(a_indexar, destino / "partes", partes) if partes > 1 else [a_indexar]
    indices = []
    for n, fa in enumerate(fastas, 1):
        indice = destino / f"parte{n}.mmi"
        ferramentas.rodar([minimap2, "-x", PRESET, "-I", LOTE_MINIMAP2, "-t", str(threads), "-d", str(indice), str(fa)],
                          log)
        indices.append(indice)
        if partes > 1:
            fa.unlink()                      # o pedaço do genoma só serve para construir o índice
    if partes > 1:
        (destino / "partes").rmdir()
    if preservar:
        for nome in ("janelas.fna", "mascarado.fna"):
            (destino / "mascara" / nome).unlink()
        (destino / "mascara").rmdir()
    return indices, feita


def _indice_mitocondrio(minimap2, mitocondrio, destino, threads):
    fasta, registro = mitocondrio
    indice = destino / "mito.mmi"
    ferramentas.rodar([str(Path(minimap2).resolve()), "-x", PRESET, "-t", str(threads), "-d", str(indice), str(fasta)],
                      destino / "minimap2.log")
    return dict(registro, indice=indice.name)
