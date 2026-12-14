"""Achar as amostras de uma pasta: pares R1/R2 pelo nome do arquivo, lanes do Illumina, nomes do SampleSheet.csv.

Só lê nomes de arquivos (e o SampleSheet.csv): o conteúdo dos FASTQ é conferido pelo `run` de cada amostra.
Reconhece `x_S1_L001_R1_001.fastq.gz` (Illumina), `x_R1.fq.gz`, `x.R1.fq`, `x_read1.fq`, `R1.fq.gz` e `x_1.fq.gz`;
quando há mais de uma marca (`x_R1_1.fq.gz`), vale a marca R ou read.
"""
import csv
import re
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path, PureWindowsPath

EXT_FASTQ = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
PROFUNDIDADE = 2           # a pasta escolhida e até duas subpastas (BaseSpace: uma pasta por amostra)
_ILLUMINA = re.compile(r"^(?P<amostra>.+?)_S(?P<s>\d+)(?:_L(?P<lane>\d{3}))?_R(?P<lado>[12])_\d{3}$")
_MARCAS = (re.compile(r"(?:^|(?<=[._-]))[Rr](?P<lado>[12])(?=[._-]|$)"),
           re.compile(r"(?:^|(?<=[._-]))[Rr][Ee][Aa][Dd](?P<lado>[12])(?=[._-]|$)"),
           re.compile(r"(?<=[._-])(?P<lado>[12])$"))
_NAO_SEGURO = re.compile(r"[^A-Za-z0-9._+-]+")
_MINION = re.compile(r"^(fastq_pass|fastq_fail|pod5_pass|fast5_pass|barcode\d+)$", re.IGNORECASE)
SECOES_SAMPLESHEET = ("[data]", "[bclconvert_data]", "[cloud_data]")


@dataclass
class Amostra:
    nome: str
    r1: list
    r2: list
    lanes: list = field(default_factory=list)
    avisos: list = field(default_factory=list)     # vão para a coluna `avisos` do lote.tsv


@dataclass
class Busca:
    amostras: list = field(default_factory=list)
    ignorados: list = field(default_factory=list)   # Undetermined
    sem_par: list = field(default_factory=list)
    avisos: list = field(default_factory=list)
    lanes_separadas: bool = False                   # há amostra Illumina em mais de uma lane
    caminhos_recusados: list = field(default_factory=list)   # (amostra, (R1, R2)): o MEGAHIT não aceita o caminho


def tirar_extensao(nome):
    for ext in EXT_FASTQ:
        if nome.lower().endswith(ext):
            return nome[:-len(ext)], nome[-len(ext):]
    return nome, ""


def marca(nome):
    """(início, lado) da marca de leitura no nome sem extensão, ou None. Illumina primeiro; depois R1, read1 e _1."""
    m = _ILLUMINA.match(nome)
    if m:
        return m.start("lado"), m.group("lado")
    for padrao in _MARCAS:
        achadas = list(padrao.finditer(nome))
        if achadas:
            return achadas[-1].start("lado"), achadas[-1].group("lado")
    return None


def parceiro(arquivo):
    """O nome do outro arquivo do par (R1 → R2 e R2 → R1), na mesma pasta; None sem marca reconhecida."""
    p = Path(arquivo)
    base, ext = tirar_extensao(p.name)
    achada = marca(base)
    if not achada or not ext:
        return None
    i, lado = achada
    return p.with_name(base[:i] + ("2" if lado == "1" else "1") + base[i + 1:] + ext)


def nome_seguro(texto):
    """Só caracteres que o MEGAHIT aceita no caminho; acento sai da letra (São → Sao) em vez de virar '_'."""
    sem_acento = unicodedata.normalize("NFKD", texto).encode("ascii", "ignore").decode("ascii")
    return _NAO_SEGURO.sub("_", sem_acento).strip("._-")


def _comparavel(texto):
    """Forma de comparar o Sample_ID/Sample_Name da planilha com o prefixo do arquivo: o bcl2fastq e o BCL Convert
    trocam espaço e símbolos por '-' ou '_' no nome do arquivo."""
    return re.sub(r"[^a-z0-9]+", "_", nome_seguro(texto).lower()).strip("_")


def nome_da_amostra(r1, planilha=None, avisos=None):
    """Nome da amostra a partir do R1. Com SampleSheet, o nome da planilha só vale se a linha do número S do arquivo
    tem Sample_ID ou Sample_Name igual ao prefixo do arquivo; se não, fica o nome do arquivo e um aviso vai para
    `avisos` (planilha de outra corrida ou fora de ordem rotularia a amostra errada). Sem marca de leitura no nome
    (`R1.fq.gz`), o nome da pasta."""
    p = Path(r1)
    base, _ = tirar_extensao(p.name)
    m = _ILLUMINA.match(base)
    if m:
        # Sem planilha (ou sem casar com ela), o número S fica no nome: x_S1 e x_S2 são amostras diferentes.
        nome = f"{m.group('amostra')}_S{m.group('s')}"
        linha = (planilha or {}).get(int(m.group("s")))
        if linha:
            ident, nome_planilha = linha
            if _comparavel(m.group("amostra")) in {_comparavel(ident), _comparavel(nome_planilha)}:
                nome = nome_planilha or ident
            elif avisos is not None:
                avisos.append(f"SampleSheet.csv: a amostra S{m.group('s')} da planilha é {ident!r}, mas o arquivo "
                              f"{p.name} começa com {m.group('amostra')!r}; o nome veio do arquivo ({nome}). Confira "
                              "se a planilha é desta corrida.")
    else:
        achada = marca(base)
        nome = base[:achada[0]] if achada else base
        nome = re.sub(r"[._-]*(?:[Rr]|[Rr][Ee][Aa][Dd])?$", "", nome)
    return nome_seguro(nome) or nome_seguro(p.resolve().parent.name) or "amostra"


def ler_samplesheet(pasta):
    """({número S: (Sample_ID, Sample_Name)}, avisos) do SampleSheet.csv da própria pasta escolhida.

    A pasta de cima não é lida: uma planilha de outra corrida daria nome errado. Planilha em UTF-16 é lida; binária
    ou sem seção de dados vira aviso (os nomes vêm dos arquivos)."""
    candidata, avisos = Path(pasta) / "SampleSheet.csv", []
    if not candidata.is_file():
        if (Path(pasta).parent / "SampleSheet.csv").is_file():
            avisos.append(f"há um SampleSheet.csv em {Path(pasta).parent}, mas ele não foi usado: só vale a planilha "
                          "da pasta escolhida. Para usar os nomes dela, escolha a pasta da corrida.")
        return {}, avisos
    try:
        texto = _texto_da_planilha(candidata.read_bytes())
    except OSError as e:
        return {}, [f"SampleSheet.csv ilegível ({e.strerror or e}); os nomes vieram dos arquivos."]
    if texto is None:
        return {}, ["SampleSheet.csv não é texto (binário ou codificação desconhecida); os nomes vieram dos arquivos."]
    try:
        planilha = _nomes_samplesheet(texto.splitlines(), avisos)
    except csv.Error as e:
        return {}, [f"SampleSheet.csv ilegível ({e}); os nomes vieram dos arquivos."]
    if not planilha:
        avisos.append("SampleSheet.csv sem seção [Data] com Sample_ID; os nomes vieram dos arquivos.")
    return planilha, avisos


def _texto_da_planilha(dados):
    """O texto da planilha (UTF-8, com ou sem BOM, ou UTF-16 com BOM); None se é binária."""
    if dados.startswith((b"\xff\xfe", b"\xfe\xff")):
        codificacao = "utf-16"
    elif b"\x00" in dados:
        return None
    else:
        codificacao = "utf-8-sig"
    try:
        texto = dados.decode(codificacao)
    except UnicodeDecodeError:
        try:
            texto = dados.decode("cp1252")       # planilha salva pelo Excel em português
        except UnicodeDecodeError:
            return None
    return None if "\x00" in texto else texto


def _nomes_samplesheet(linhas, avisos):
    """O bcl2fastq numera as amostras (S1, S2...) na ordem em que o Sample_ID aparece na seção de dados; o mesmo
    Sample_ID em outra lane repete a amostra. O mesmo Sample_ID com outro Sample_Name vira aviso."""
    dentro, cabecalho, planilha, ids = False, None, {}, {}
    for linha in csv.reader(linhas):
        primeira = (linha[0].strip().lower() if linha else "")
        if primeira.startswith("["):
            dentro, cabecalho = primeira in SECOES_SAMPLESHEET, None
            continue
        if not dentro or not any(c.strip() for c in linha):
            continue
        if cabecalho is None:
            cabecalho = [c.strip().lower() for c in linha]
            continue
        valores = dict(zip(cabecalho, (c.strip() for c in linha)))
        ident = valores.get("sample_id")
        if not ident:
            continue
        nome = valores.get("sample_name") or ident
        if ident in ids:
            if planilha[ids[ident]][1] != nome:
                avisos.append(f"SampleSheet.csv: o Sample_ID {ident!r} aparece com dois Sample_Name "
                              f"({planilha[ids[ident]][1]!r} e {nome!r}); vale o primeiro.")
            continue
        ids[ident] = len(ids) + 1
        planilha[ids[ident]] = (ident, nome)
    return planilha


def caminho_do_usuario(texto):
    """(caminho Linux, avisos) para um caminho digitado ou colado, inclusive do Windows (`C:\\...` → `/mnt/c/...`)."""
    texto = texto.strip().strip('"').strip("'")
    avisos = []
    if texto.startswith("\\\\"):
        avisos.append("Caminho de rede do Windows (\\\\servidor\\...): copie os arquivos para o disco do Linux; "
                      "o WSL não abre esse caminho direto.")
    elif re.match(r"^[A-Za-z]:[\\/]", texto):
        win = PureWindowsPath(texto)
        texto = "/mnt/" + win.drive[0].lower() + "/" + "/".join(win.parts[1:])
    if "onedrive" in texto.lower():
        avisos.append("A pasta é do OneDrive: arquivos que estão só na nuvem não abrem. No Windows, marque "
                      "\"Sempre manter neste dispositivo\" ou copie para o disco do Linux.")
    if texto.startswith("/mnt/"):
        avisos.append("Arquivos em /mnt (disco do Windows) são lidos bem mais devagar; prefira copiar para o disco "
                      "do Linux (~).")
    return texto, avisos


def avisos_da_saida(saida):
    """Avisos sobre o -o: no disco do Windows (/mnt/x no WSL), a montagem fica bem mais lenta e o disco previsto conta
    o espaço do Windows."""
    texto = str(Path(saida).expanduser().absolute())
    if re.match(r"^/mnt/[a-z](/|$)", texto):
        return [f"a saída {texto} fica no disco do Windows (/mnt): o minimap2 e o MEGAHIT gravam muitos arquivos ali, "
                "o que é bem mais lento pelo WSL. Prefira uma pasta do Linux (~/...) e copie só o resultado."]
    return []


def procurar(pasta, juntar_lanes=False):
    """As amostras pareadas da pasta (e de até duas subpastas), em ordem de nome."""
    pasta = Path(pasta)
    busca = Busca()
    arquivos = _fastq_da_pasta(pasta, busca)
    planilha, avisos_planilha = ler_samplesheet(pasta)
    busca.avisos += avisos_planilha
    grupos, avisos_por_chave = {}, {}
    for arquivo in arquivos:
        if arquivo.name.lower().startswith("undetermined"):
            busca.ignorados.append(arquivo)
            continue
        outro = parceiro(arquivo)
        if outro is None or not outro.is_file():
            busca.sem_par.append(arquivo)
            continue
        base, _ = tirar_extensao(arquivo.name)
        if marca(base)[1] == "1":
            m = _ILLUMINA.match(base)
            avisos = []
            chave = (nome_da_amostra(arquivo, planilha, avisos), m.group("s") if m else str(arquivo.parent))
            grupos.setdefault(chave, []).append((m.group("lane") if m and m.group("lane") else "", arquivo, outro))
            avisos_por_chave.setdefault(chave, [])
            avisos_por_chave[chave] += [a for a in avisos if a not in avisos_por_chave[chave]]
    busca.amostras = _amostras(grupos, juntar_lanes, busca, avisos_por_chave)
    for amostra in busca.amostras:
        busca.avisos += [a for a in amostra.avisos if a not in busca.avisos]
    if busca.ignorados:
        busca.avisos.append(f"{len(busca.ignorados)} arquivo(s) Undetermined ignorado(s): são leituras sem amostra "
                            "definida pelo sequenciador.")
    if busca.sem_par:
        busca.avisos.append(f"{len(busca.sem_par)} FASTQ sem par reconhecido ficaram de fora (o Builder só monta "
                            "pares R1/R2; ficam listados no lote.tsv): " + ", ".join(a.name for a in busca.sem_par[:3])
                            + (" ..." if len(busca.sem_par) > 3 else ""))
    return busca


def saida_do_builder(pasta):
    """True se a pasta é saída do Builder (de um `run` ou de um `lote`): os FASTQ dela não são amostras."""
    return any((pasta / nome).is_file() for nome in ("manifesto_execucao.json", "lote.tsv"))


def _fastq_da_pasta(pasta, busca, nivel=0):
    arquivos = []
    try:
        filhos = sorted(pasta.iterdir(), key=lambda p: p.name.lower())
    except OSError as e:
        busca.avisos.append(f"Não foi possível ler {pasta}: {e.strerror or e}")
        return arquivos
    for filho in filhos:
        if filho.name.startswith("."):
            continue
        if filho.is_dir():
            if saida_do_builder(filho):
                continue                     # -o dentro da pasta das amostras: a saída não vira amostra
            if _MINION.match(filho.name) and not any("MinION" in a for a in busca.avisos):
                busca.avisos.append(f"{filho.name}/ parece saída de MinION/Nanopore: o Builder só aceita leituras "
                                    "Illumina pareadas (R1/R2). Esses arquivos não são usados.")
            elif nivel < PROFUNDIDADE and not _MINION.match(filho.name):
                arquivos += _fastq_da_pasta(filho, busca, nivel + 1)
        elif tirar_extensao(filho.name)[1]:
            arquivos.append(filho)
    return arquivos


def _amostras(grupos, juntar_lanes, busca, avisos_por_chave=None):
    amostras, usados = [], set()
    for chave, pares in sorted(grupos.items()):
        nome = chave[0]
        pares.sort(key=lambda par: par[0])
        lanes = [lane for lane, _, _ in pares if lane]
        if len(pares) > 1 and lanes:
            busca.lanes_separadas = True
        if juntar_lanes or len(pares) == 1:
            separados = [(nome, pares)]
        else:
            separados = [(f"{nome}_L{par[0]}" if par[0] else f"{nome}_{n + 1}", [par]) for n, par in enumerate(pares)]
        for nome_final, grupo in separados:
            nome_final = _sem_repetir(nome_final, usados)
            amostras.append(Amostra(nome_final, [r1 for _, r1, _ in grupo], [r2 for _, _, r2 in grupo],
                                    [lane for lane, _, _ in grupo if lane],
                                    list((avisos_por_chave or {}).get(chave, []))))
    return amostras


def _sem_repetir(nome, usados):
    candidato, n = nome, 1
    while candidato in usados:
        n += 1
        candidato = f"{nome}_{n}"
    usados.add(candidato)
    return candidato
