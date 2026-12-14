"""Validação das entradas do `run`, feita antes de criar qualquer arquivo de saída."""
import hashlib
import json
import os
import re
import struct
import sys
import tempfile
from contextlib import ExitStack
from pathlib import Path

from .disco import BYTES_ASSINATURA
from .erros import ErroDeExecucao, ErroDeUso
from .fastq import GZIP_DANIFICADO, abrir, explicar_danificado, nome_par, pares, validar_registro


_LADO_ILLUMINA = re.compile(r"^([12]):[YN]:")


def lado_da_leitura(cabecalho):
    """'1' ou '2' pelo cabeçalho FASTQ (sufixo /1 ou /2, ou o comentário Illumina '1:N:0:...'); None sem marca."""
    partes = cabecalho.lstrip("@").split()
    if partes and partes[0].endswith(("/1", "/2")):
        return partes[0][-1]
    m = _LADO_ILLUMINA.match(partes[1]) if len(partes) > 1 else None
    return m.group(1) if m else None


def conferir_fastq(caminho, primeira_linha=None):
    """Pré-check instantâneo: confere que o arquivo existe e que o primeiro registro é FASTQ válido; devolve o nome do
    par (e guarda o cabeçalho em `primeira_linha`, uma lista, se dada)."""
    p = Path(caminho)
    if not p.is_file():
        raise ErroDeUso(f"arquivo de leituras não encontrado: {p}")
    try:
        with abrir(p) as fh:
            linhas = [fh.readline() for _ in range(4)]
    except (*GZIP_DANIFICADO, UnicodeDecodeError) as e:
        raise ErroDeUso(explicar_danificado(p, e)) from e
    except OSError as e:
        raise ErroDeUso(f"não foi possível ler {p} ({e}). O arquivo é FASTQ, com .gz só se estiver comprimido?")
    if not linhas[0]:
        raise ErroDeUso(f"{p} está vazio")
    try:
        validar_registro(linhas, str(p), 1)
    except ErroDeExecucao as e:
        raise ErroDeUso(f"{p} não parece FASTQ válido ({e})")
    if primeira_linha is not None:
        primeira_linha.append(linhas[0])
    return nome_par(linhas[0])


def conferir_pares(r1, r2):
    if Path(r1).resolve() == Path(r2).resolve():
        raise ErroDeUso("-1 e -2 apontam para o mesmo arquivo; passe o R1 e o R2 da amostra")
    cabecalhos = []
    n1, n2 = conferir_fastq(r1, cabecalhos), conferir_fastq(r2, cabecalhos)
    if n1 != n2:
        raise ErroDeUso(f"R1 e R2 não começam pelo mesmo par ('{n1}' e '{n2}'): os dois arquivos precisam ter as "
                        "mesmas leituras, na mesma ordem")
    if [lado_da_leitura(c) for c in cabecalhos] == ["2", "1"]:
        print(f"AVISO: o cabeçalho de {r1} marca a leitura 2 e o de {r2}, a leitura 1: R1 e R2 parecem trocados. A "
              "montagem e o filtro não dependem da ordem, mas confira os arquivos (os nomes de saída seguem -1/-2).",
              file=sys.stderr)


BALDES = 256      # arquivos temporários de assinaturas de nomes; a conferência carrega um por vez


def _assinatura(nome):
    return hashlib.blake2b(nome.encode(), digest_size=BYTES_ASSINATURA).digest()


def contar_pares(r1, r2, pasta):
    """Percorre R1 e R2 por completo: confere o emparelhamento e recusa nomes de par repetidos. Devolve o nº de pares.

    Roda antes de criar a saída, com ou sem filtro: FASTQ truncado, fora de par ou com nome repetido para aqui, e não
    no meio do mapeamento. O filtro cruza o PAF com o FASTQ pelo nome do par e depende desta conferência.

    A memória não cresce com o número de pares: a assinatura (8 bytes) de cada nome vai para um de `BALDES` arquivos
    numa pasta temporária dentro de `pasta` (8 bytes por par em disco, apagados no fim), e a procura de repetidos
    carrega um arquivo por vez. Assinatura repetida é confirmada pelo nome antes de virar erro.
    """
    try:
        with tempfile.TemporaryDirectory(prefix=".genein-nomes-", dir=pasta) as tmp:
            n = _gravar_assinaturas(r1, r2, Path(tmp))
            repetidas = _assinaturas_repetidas(Path(tmp))
    except ErroDeExecucao as e:      # FASTQ truncado ou inválido, achado antes de criar a saída: erro de entrada
        raise ErroDeUso(str(e)) from e
    nome = _nome_repetido(r1, repetidas) if repetidas else None
    if nome is not None:
        raise ErroDeUso(
            f"nome de par repetido: '{nome}'. Cada par precisa de um identificador único "
            "(depois de tirar o sufixo /1 ou /2 e o comentário depois do espaço, como no Illumina). "
            "Corrija o FASTQ e rode de novo.")
    return n


def _gravar_assinaturas(r1, r2, pasta):
    """Grava a assinatura do nome de cada par no arquivo do balde dela; devolve o número de pares. Recusa R1 e R2 com
    todos os registros iguais (o mesmo FASTQ copiado com outro nome), na mesma passagem."""
    n, iguais = 0, True
    with ExitStack() as pilha:
        baldes = [pilha.enter_context(open(pasta / f"{i:03d}", "wb")) for i in range(BALDES)]
        for nome, x, y in pares(r1, r2, ErroDeUso):
            assinatura = _assinatura(nome)
            baldes[assinatura[0] % BALDES].write(assinatura)
            iguais = iguais and x == y
            n += 1
    if n and iguais:
        raise ErroDeUso(f"FASTQ duplicado: {r1} e {r2} têm os mesmos registros (o mesmo arquivo copiado com outro "
                        "nome). Passe o R1 e o R2 da amostra.")
    return n


def _assinaturas_repetidas(pasta):
    """Assinaturas que aparecem mais de uma vez, olhando um balde por vez."""
    repetidas = set()
    for balde in sorted(pasta.iterdir()):
        dados, vistas = balde.read_bytes(), set()
        for i in range(0, len(dados), BYTES_ASSINATURA):
            assinatura = dados[i:i + BYTES_ASSINATURA]
            if assinatura in vistas:
                repetidas.add(assinatura)
            vistas.add(assinatura)
    return repetidas


def _nome_repetido(r1, repetidas):
    """O primeiro nome de par que aparece duas vezes em R1, entre os de assinatura repetida; None se as assinaturas
    iguais eram de nomes diferentes (colisão)."""
    vezes = {}
    with abrir(r1) as fh:
        for i, linha in enumerate(fh):
            if i % 4:
                continue
            nome = nome_par(linha)
            if _assinatura(nome) in repetidas:
                vezes[nome] = vezes.get(nome, 0) + 1
                if vezes[nome] > 1:
                    return nome
    return None


def conferir_saida(saida):
    """Recusa a saída que já existe (ou é link) e a que não daria para criar: a pasta de cima que existe precisa ser
    uma pasta com permissão de escrita."""
    p = Path(saida)
    if p.exists() or p.is_symlink():
        raise ErroDeUso(f"a saída {p} já existe; escolha outra pasta NOVA e privada")
    acima = p.absolute().parent
    while not acima.exists() and acima != acima.parent:
        acima = acima.parent
    if not acima.is_dir():
        raise ErroDeUso(f"não dá para criar a saída {p}: {acima} existe e não é uma pasta. Escolha outro -o.")
    if not os.access(acima, os.W_OK | os.X_OK):
        raise ErroDeUso(f"sem permissão de escrita em {acima} para criar a saída {p}. Escolha um -o numa pasta sua "
                        "(por exemplo, dentro de ~).")


def resolver_indices(valores):
    """Lista de índices .mmi a partir de arquivos .mmi ou de pastas criadas pelo `genein-builder indice`."""
    indices = []
    for v in valores:
        p = Path(v)
        if p.is_dir():
            da_pasta = _indices_da_pasta(p)
            if not da_pasta:
                raise ErroDeUso(f"{p}/indices.json não lista nenhum índice: a pasta está incompleta. Recrie com "
                                "`genein-builder indice --fasta GENOMA.fna -o PASTA_NOVA`.")
            indices += da_pasta
        else:
            indices.append(p)
            _conferir_parte_avulsa(p)
    for i in indices:
        if not i.is_file():
            raise ErroDeUso(f"índice não encontrado: {i}. Crie com `genein-builder indice --fasta GENOMA.fna -o PASTA`")
        conferir_mmi(i)
    return [i.resolve() for i in indices]


def resolver_mitocondrios(valores):
    """O `mito.mmi` de cada pasta de índice que tem a mitocôndria em índice próprio (`catalogo`), conferido como as
    partes; .mmi avulso não tem."""
    saida = []
    for v in valores:
        p = Path(v)
        lista = p / "indices.json"
        if not p.is_dir() or not lista.is_file():
            continue
        try:
            dados = json.loads(lista.read_text())
        except (OSError, ValueError):
            continue                                              # resolver_indices já recusou
        mito = dados.get("mitocondrio") if isinstance(dados, dict) else None
        if not isinstance(mito, dict) or not mito.get("indice"):
            continue
        indice = p / Path(mito["indice"]).name
        esperado = (dados.get("conferencia") or {}).get(indice.name) or {}
        if not indice.is_file():
            raise ErroDeUso(f"{lista} registra a mitocôndria em {indice.name}, que não está na pasta. Recrie o índice "
                            "com `genein-builder catalogo`.")
        if indice.stat().st_size != esperado.get("bytes") or sha256_arquivo(indice) != esperado.get("sha256"):
            raise ErroDeUso(f"o índice {indice} não confere com indices.json (tamanho ou SHA-256 diferente). Recrie o "
                            "índice com `genein-builder catalogo`.")
        conferir_mmi(indice)
        saida.append(indice.resolve())
    return saida


def sha256_arquivo(caminho, bloco=8 * 1024 * 1024):
    """SHA-256 de um arquivo, lido em blocos."""
    h = hashlib.sha256()
    with open(caminho, "rb") as fh:
        for pedaco in iter(lambda: fh.read(bloco), b""):
            h.update(pedaco)
    return h.hexdigest()


def _indices_da_pasta(pasta):
    """Lê indices.json e confere tamanho e SHA-256 de cada parte contra o registrado pelo `indice`.

    O cabeçalho do .mmi não acusa um arquivo cortado (por exemplo, por uma cópia interrompida), e o minimap2
    aceita a parte que sobrou: o filtro deixaria passar hospedeiro sem avisar. Índices feitos antes da 1.0.1 não
    têm a conferência; eles seguem com um aviso.
    """
    lista = pasta / "indices.json"
    recriar = "Recrie com `genein-builder indice --fasta GENOMA.fna -o PASTA_NOVA`."
    if not lista.is_file():
        raise ErroDeUso(f"{pasta} não tem indices.json: a pasta foi criada pelo `genein-builder indice`?")
    try:
        dados = json.loads(lista.read_text())
        nomes = list(dados["indices"])
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ErroDeUso(f"{lista} está ilegível ou danificado ({exc}). {recriar}") from exc
    conferencia = dados.get("conferencia")
    if not isinstance(conferencia, dict):
        print(f"AVISO: {lista} não tem a conferência de integridade (índice anterior à 1.0.1); "
              f"um índice cortado não seria percebido. {recriar}", file=sys.stderr)
        return [pasta / nome for nome in nomes]
    for nome in nomes:
        parte, esperado = pasta / nome, conferencia.get(nome) or {}
        if not parte.is_file():
            continue                                          # resolver_indices diz qual falta
        if parte.stat().st_size != esperado.get("bytes") or sha256_arquivo(parte) != esperado.get("sha256"):
            raise ErroDeUso(f"o índice {parte} não confere com indices.json (tamanho ou SHA-256 diferente): "
                            f"o arquivo foi cortado ou trocado depois de criado. {recriar}")
    return [pasta / nome for nome in nomes]


def _conferir_parte_avulsa(parte):
    """Um .mmi passado direto (sem a pasta) também é conferido, quando o indices.json ao lado o registra."""
    lista = parte.parent / "indices.json"
    if not parte.is_file() or not lista.is_file():
        if parte.is_file():
            print(f"AVISO: {parte} foi passado sem o indices.json ao lado; a integridade dele não é conferida. "
                  "Passe a pasta criada pelo `genein-builder indice`.", file=sys.stderr)
        return
    try:
        dados = json.loads(lista.read_text())
    except (OSError, ValueError):
        return
    if parte.name in (dados.get("indices") or []):
        _indices_da_pasta(parte.parent)


MAGICA_MMI = b"MMI\x02"              # começo de todo índice do minimap2 2.x; depois vêm w e k (inteiros de 32 bits)
JANELA_E_KMER_SR = (11, 21)          # w e k do preset `-x sr`, o único com que o filtro foi medido


def conferir_mmi(caminho):
    """Recusa o que não é índice do minimap2 feito com `-x sr`, antes de criar a saída.

    Um FASTA passado no lugar do índice seria indexado pelo minimap2 a cada execução, sem a conferência de tamanho
    do `indice` (acima do `-I`, 8G por padrão no minimap2 2.28, o índice sai partido e o filtro precisa de uma parte
    só), e o portão de memória mediria o FASTA, não o índice. Um índice de outro preset
    alinha com outros k e w, fora do que foi medido. Só o começo do arquivo é lido: se o índice tem mais de uma
    parte não dá para saber aqui.
    """
    with open(caminho, "rb") as fh:
        inicio = fh.read(12)
    criar = "Crie o índice com `genein-builder indice --fasta GENOMA.fna -o PASTA` e passe a pasta."
    if inicio[:4] != MAGICA_MMI or len(inicio) < 12:
        raise ErroDeUso(f"{caminho} não é um índice do minimap2 (.mmi); FASTA não é aceito no lugar do índice. {criar}")
    w_k = struct.unpack("<2I", inicio[4:])
    if w_k != JANELA_E_KMER_SR:
        raise ErroDeUso(f"o índice {caminho} foi feito com w={w_k[0]} e k={w_k[1]}; o filtro usa o preset `-x sr` "
                        f"(w={JANELA_E_KMER_SR[0]}, k={JANELA_E_KMER_SR[1]}). {criar}")
