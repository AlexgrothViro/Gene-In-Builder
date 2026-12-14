"""`genein-builder catalogo`: baixa do NCBI um genoma de hospedeiro (ou o UniVec_Core), confere e cria o índice.

Cada genoma é baixado da pasta oficial da montagem no FTP do NCBI, com o nome completo da pasta (não só o número
de acesso), e conferido contra o `md5checksums.txt` publicado na mesma pasta. O md5 protege contra download
corrompido ou cortado; como vem do mesmo servidor, não protege contra o servidor adulterado (só o UniVec_Core e as
mitocôndrias curadas têm hash fixo aqui). Downloads só por HTTPS e só do servidor do NCBI (redirecionamento para outra
origem ou para http é recusado), com teto de tamanho, e o FASTA descomprimido tem teto pelas bases que o
`assembly_report.txt` declara.

O `assembly_report.txt` diz o papel e o comprimento de cada sequência: os loci alternativos e os patches
(alt-scaffold, fix-patch, novel-patch) ficam fora do índice, e com os comprimentos os portões de memória e de disco
correm **antes** de baixar o genoma. Mitocôndria, por padrão (`--sem-mito` desliga), entra num índice próprio
(`mito.mmi`, com linha própria no RESUMO): se está no FASTA do RefSeq, sai dele para o índice próprio (não é
duplicada); se a montagem só a declara com acesso GenBank (T2T humano, porco), entra a sequência RefSeq curada
embutida no pacote (humano NC_012920.1, porco NC_000845.1), conferida pelo md5 da sequência; espécie sem mitocôndria
curada segue sem ela, com aviso. O UniVec_Core é conferido por um SHA-256 guardado aqui. `--preservar-refseq` usa o
RefSeq viral inteiro (md5 do catálogo da release, reconferido a cada uso do cache) no `--preservar`.

Mascarar o hospedeiro com vírus preserva as leituras, mas não distingue retrovírus endógeno de exógeno e não garante a
detecção (ver docs/manual.md).
"""
import gzip
import hashlib
import os
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from . import __version__, disco, indice, memoria, referencias, seguranca
from .entradas import sha256_arquivo
from .erros import ErroDeExecucao, ErroDeUso

BASE_NCBI = "https://ftp.ncbi.nlm.nih.gov"
GENOMAS = {   # nome curto: (descrição, pasta da montagem no NCBI); conferidos no NCBI em 04/12/2026
    "suino": ("Suíno (Sus scrofa), Sscrofa_HxYL v2.0",
              "GCF_054392235.1_Sscrofa_HxYL_maternal_Yorkshire_Landrace_v2.0"),
    "bovino": ("Bovino (Bos taurus), ARS-UCD2.0", "GCF_002263795.3_ARS-UCD2.0"),
    "galinha": ("Galinha doméstica (Gallus gallus), GRCg7b", "GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b"),
    "humano": ("Humano (Homo sapiens), T2T-CHM13v2.0 (padrão)", "GCF_009914755.1_T2T-CHM13v2.0"),
    "humano-grch38": ("Humano (Homo sapiens), GRCh38.p14 sem loci alternativos", "GCF_000001405.40_GRCh38.p14"),
    "cao": ("Canino (Canis lupus familiaris), UU_Cfam_GSD_1.0", "GCF_011100685.1_UU_Cfam_GSD_1.0"),
    "cavalo": ("Equino (Equus caballus), TB-T2T", "GCF_041296265.1_TB-T2T"),
    "ovino": ("Ovino (Ovis aries), ARS-UI_Ramb_v3.0", "GCF_016772045.2_ARS-UI_Ramb_v3.0"),
}
UNIVEC = dict(descricao="UniVec_Core (vetores, adaptadores e primers; contaminantes)",
              caminho="/pub/UniVec/UniVec_Core",
              sha256="ea5d15248a4f438069ffa70bb6088f28935379354ea3e924cc5d6db40be92c5c")
FORA_DO_INDICE = ("alt-scaffold", "fix-patch", "novel-patch")
MOTIVO_FORA = "loci alternativos e patches do NCBI (alt-scaffold, fix-patch, novel-patch)"
MITO_CURADO = {"humano": "humano", "humano-grch38": "humano", "suino": "porco"}   # nome do catálogo → MITOCONDRIOS
TENTATIVAS = 3
MAXIMO_TEXTO = 64_000_000             # md5checksums.txt, assembly_report.txt, catálogo da release
MAXIMO_GENOMA_SEM_RELATORIO = 20_000_000_000
MAXIMO_REFSEQ_VIRAL = 2_000_000_000   # por arquivo viral.N.1.genomic.fna.gz
MAXIMO_UNIVEC = 50_000_000
BASES_POR_BYTE_GZ = 4                 # só quando o relatório não traz comprimentos: FASTA genômico em gzip, ~3,3×


def nomes():
    return [*GENOMAS, "univec"]


def descrever():
    linhas = ["Genomas do catálogo (baixados do NCBI, md5 conferido; o índice vai para ~/genein_indices/NOME):"]
    for nome, (descricao, pasta) in GENOMAS.items():
        linhas.append(f"  {nome:<14} {descricao}  [{acesso(pasta)}]")
    linhas.append(f"  {'univec':<14} {UNIVEC['descricao']}")
    linhas.append("O PhiX já vem no genein-builder e entra em toda execução (--sem-phix desliga).")
    return linhas


def acesso(pasta):
    return "_".join(pasta.split("_")[:2])


def url_da_pasta(pasta):
    numero = acesso(pasta).split("_")[1].split(".")[0]
    return f"{BASE_NCBI}/genomes/all/GCF/{numero[0:3]}/{numero[3:6]}/{numero[6:9]}/{pasta}"


def pasta_padrao(nome):
    return Path.home() / "genein_indices" / nome


class _SoNoNcbi(urllib.request.HTTPRedirectHandler):
    """Segue redirecionamento só para a mesma origem (esquema e servidor) do NCBI: nunca para http nem outro site."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        conferir_origem(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def conferir_origem(url):
    """Recusa a URL que não é do servidor do NCBI pelo mesmo esquema (https em uso real)."""
    alvo, base = urllib.parse.urlsplit(url), urllib.parse.urlsplit(BASE_NCBI)
    if (alvo.scheme, alvo.netloc) != (base.scheme, base.netloc):
        raise ErroDeExecucao(f"o download foi redirecionado para fora do NCBI ({alvo.scheme}://{alvo.netloc}); "
                             "nada foi aceito. Confira a rede (proxy) e tente de novo.")


def _abrir_url(url):
    conferir_origem(url)
    abridor = urllib.request.build_opener(_SoNoNcbi)
    pedido = urllib.request.Request(url, headers={"User-Agent": f"genein-builder/{__version__}"})
    for tentativa in range(1, TENTATIVAS + 1):
        try:
            return abridor.open(pedido, timeout=60)
        except urllib.error.HTTPError as e:
            if e.code < 500 or tentativa == TENTATIVAS:
                raise ErroDeExecucao(f"o NCBI respondeu {e.code} para {url}. Confira o nome no catálogo ou tente "
                                     "mais tarde.") from None
        except (urllib.error.URLError, OSError) as e:
            if tentativa == TENTATIVAS:
                raise ErroDeExecucao(f"não foi possível baixar {url} ({getattr(e, 'reason', e)}). Confira a conexão "
                                     "com a internet (e o proxy, se houver) e tente de novo.") from None
        time.sleep(2 * tentativa)
    raise AssertionError("inalcançável")


def ler_texto(url, maximo=MAXIMO_TEXTO):
    with _abrir_url(url) as resposta:
        dados = resposta.read(maximo + 1)
    if len(dados) > maximo:
        raise ErroDeExecucao(f"{url} passa de {maximo / 1e6:.0f} MB, mais do que um arquivo de texto do NCBI teria; "
                             "nada foi aceito.")
    return dados.decode("utf-8", errors="replace")


def _abrir_parcial(parcial):
    """Abre `parcial` como arquivo novo 0600, sem seguir link (um link deixado ali é apagado, nunca seguido)."""
    try:
        os.unlink(parcial)
    except FileNotFoundError:
        pass
    fd = os.open(parcial, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
    return os.fdopen(fd, "wb")


def baixar(url, destino, md5=None, sha256=None, disco_necessario=None, maximo=MAXIMO_GENOMA_SEM_RELATORIO):
    """Baixa `url` para `destino` (via destino.parcial, 0600, apagado se algo falhar), mostra o progresso e confere o
    md5 e/ou o SHA-256. `disco_necessario(tamanho)`: bytes que a etapa toda precisa, para o portão de disco; `maximo`:
    teto do download."""
    hashes = {nome: hashlib.new(nome) for nome, esperado in (("md5", md5), ("sha256", sha256)) if esperado}
    parcial = Path(f"{destino}.parcial")
    try:
        with _abrir_url(url) as resposta:
            total = int(resposta.headers.get("Content-Length") or 0)
            if total > maximo:
                raise ErroDeExecucao(f"{Path(url).name} tem {total / 1e9:.1f} GB, acima do teto de "
                                     f"{maximo / 1e9:.1f} GB esperado para ele; nada foi baixado.")
            livre = shutil.disk_usage(Path(destino).parent).free
            precisa = disco_necessario(total) if (disco_necessario and total) else total
            if precisa > livre:
                raise ErroDeUso(f"{Path(url).name} tem {memoria.gb(total)} e a etapa pede cerca de "
                                f"{memoria.gb(precisa)} livres; só há {memoria.gb(livre)} em {Path(destino).parent}. "
                                "Libere espaço ou use -o noutro disco.")
            feito, proximo = 0, 0.1
            with _abrir_parcial(parcial) as fh:
                for pedaco in iter(lambda: resposta.read(4 * 1024 * 1024), b""):
                    feito += len(pedaco)
                    if feito > maximo:
                        raise ErroDeExecucao(f"{Path(url).name} passou do teto de {maximo / 1e9:.1f} GB; o download "
                                             "foi interrompido e nada foi aceito.")
                    fh.write(pedaco)
                    for h in hashes.values():
                        h.update(pedaco)
                    if total and feito / total >= proximo:
                        print(f"  baixando {Path(url).name}: {100 * feito / total:.0f}% de {total / 1e6:.0f} MB",
                              flush=True)
                        proximo += 0.1
        if total and feito != total:
            raise ErroDeExecucao(f"o download de {url} parou em {feito} de {total} bytes; tente de novo.")
        for nome, esperado in (("md5", md5), ("sha256", sha256)):
            if esperado and hashes[nome].hexdigest() != esperado:
                raise ErroDeExecucao(f"{Path(url).name} não confere com o {nome.upper()} esperado ({esperado}): "
                                     "download corrompido ou arquivo trocado. Nada foi indexado; tente de novo.")
        parcial.replace(destino)
    except BaseException:
        parcial.unlink(missing_ok=True)
        raise
    for nome, esperado in (("md5", md5), ("sha256", sha256)):
        if esperado:
            fonte = "publicado pelo NCBI" if nome == "md5" else "fixo no genein-builder"
            print(f"  {nome.upper()} conferido ({fonte}): {Path(url).name} ({esperado})", flush=True)


def md5_oficial(md5checksums, arquivo):
    """O md5 de `arquivo` no `md5checksums.txt` do NCBI (linhas 'md5  ./nome')."""
    for linha in md5checksums.splitlines():
        partes = linha.split()
        if len(partes) == 2 and partes[1].lstrip("./") == arquivo:
            return partes[0].lower()
    raise ErroDeExecucao(f"o md5checksums.txt do NCBI não lista {arquivo}: a montagem mudou? Avise o mantenedor.")


def ler_relatorio(texto):
    """(acessos fora do índice, mitocôndrio) a partir do assembly_report.txt. O acesso é o RefSeq-Accn (coluna 7) ou,
    se for 'na', o GenBank-Accn: uma sequência sem acesso RefSeq não vem no FASTA do RefSeq."""
    fora, mito = set(), []
    for c in _linhas_do_relatorio(texto):
        refseq = c[6] if c[6] not in ("na", "") else c[4]
        if c[1] in FORA_DO_INDICE:
            fora.add(refseq)
        elif c[7] == "non-nuclear" or c[2].upper() in ("MT", "M") or "mito" in c[0].lower():
            mito.append(refseq)
    return fora, mito


def bases_do_relatorio(texto):
    """(comprimentos das sequências com acesso RefSeq que ficam no índice, bases de todas as sequências com acesso
    RefSeq), pela coluna Sequence-Length; ([], 0) se o relatório não traz os comprimentos."""
    ficam, todas = [], 0
    for c in _linhas_do_relatorio(texto):
        if c[6] in ("na", "") or len(c) < 9 or not c[8].isdigit():
            continue
        todas += int(c[8])
        if c[1] not in FORA_DO_INDICE:
            ficam.append(int(c[8]))
    return ficam, todas


def _linhas_do_relatorio(texto):
    for linha in texto.splitlines():
        if linha.startswith("#") or not linha.strip():
            continue
        c = linha.rstrip("\n").split("\t")
        if len(c) >= 8:
            yield c


def limite_descomprimido(bases_todas, n_sequencias=0):
    """Teto do FASTA descomprimido: as bases declaradas, as quebras de linha (60 por linha, no pior caso), os
    cabeçalhos e folga. Um gzip que passa disso não é o genoma declarado."""
    return int(bases_todas * 1.05 + 300 * n_sequencias + 10_000_000)


def filtrar_fasta(origem, destino, fora, separar=(), destino_separado=None, limite=None):
    """Copia o FASTA (gzip) tirando as sequências cujo primeiro campo do cabeçalho está em `fora`, e mandando as de
    `separar` (a mitocôndria) para `destino_separado`. Devolve (quantas saíram, nomes das que ficaram, nomes das
    separadas). `limite`: caracteres descomprimidos aceitos; passou, é erro."""
    tiradas, ficaram, separadas, lidos = 0, set(), [], 0
    with gzip.open(origem, "rt") as entrada, open(destino, "x") as saida, \
            (open(destino_separado, "x") if separar else open(os.devnull, "w")) as outra:
        atual = saida
        for linha in entrada:
            lidos += len(linha)
            if limite and lidos > limite:
                raise ErroDeExecucao(f"o FASTA descomprimido passou de {limite / 1e9:.1f} GB, mais do que as bases "
                                     "que o assembly_report.txt declara: o arquivo não é o genoma esperado. Nada foi "
                                     "indexado.")
            if linha.startswith(">"):
                nome = linha[1:].split(maxsplit=1)[0]
                if nome in fora:
                    atual, tiradas = None, tiradas + 1
                elif nome in separar:
                    atual = outra
                    separadas.append(nome)
                else:
                    atual = saida
                    ficaram.add(nome)
            if atual is not None:
                atual.write(linha)
    if separar and not separadas:
        Path(destino_separado).unlink()
    return tiradas, ficaram, separadas


def descrever_mitocondrio(mito, ficaram):
    """O que dizer no RESUMO sobre o mitocôndrio quando ele não ganha índice próprio: no FASTA (entra no índice do
    hospedeiro), só declarado no GenBank, ou ausente."""
    no_fasta = [m for m in mito if m in ficaram]
    if no_fasta:
        return f"está no FASTA do RefSeq ({', '.join(no_fasta)}) e entra no índice do hospedeiro"
    if mito:
        return (f"a montagem declara o mitocôndrio ({', '.join(mito)}), mas ele não vem no FASTA do RefSeq; não foi "
                "acrescentado (leituras mitocondriais do hospedeiro podem sobrar do filtro)")
    return "não está na montagem; não foi acrescentado"


def mitocondrio(nome, mito, separadas, ficaram, pasta, sem_mito=False):
    """(FASTA do índice próprio ou None, registro para o indices.json ou None, texto para o RESUMO)."""
    if sem_mito:
        return None, None, descrever_mitocondrio(mito, ficaram) + " (--sem-mito: sem índice próprio)"
    if separadas:
        fasta = pasta / "mitocondrio.fna"
        bases = sum(len(seq) for _, seq in referencias.registros_fasta(fasta))
        info = dict(acessos=separadas, bases=bases, origem="montagem")
        return fasta, info, (f"{', '.join(separadas)} veio da montagem (FASTA do RefSeq) e entra num índice próprio "
                             "(mito.mmi), com linha própria no RESUMO; não foi duplicado no índice do hospedeiro")
    curado = referencias.MITOCONDRIOS.get(MITO_CURADO.get(nome))
    if curado:
        fasta = referencias.mitocondrio_curado(MITO_CURADO[nome], pasta / "mitocondrio.fna")
        declarado = (f"a montagem só declara {', '.join(mito)} (sem acesso RefSeq, não vem no FASTA)" if mito
                     else "a montagem não tem mitocôndrio")
        info = dict(acessos=[curado["acesso"]], bases=curado["bases"], origem="acrescentado",
                    md5_sequencia=curado["md5_sequencia"], fonte=curado["fonte"])
        return fasta, info, (f"{curado['acesso']} acrescentado (RefSeq curado embutido no genein-builder, md5 da "
                             f"sequência {curado['md5_sequencia']}); {declarado}; índice próprio (mito.mmi), com "
                             "linha própria no RESUMO")
    texto = descrever_mitocondrio(mito, ficaram)
    if not any(m in ficaram for m in mito):
        texto += "; não há mitocôndrio curado no catálogo para esta espécie"
    return None, None, texto


def refseq_viral(pasta_cache):
    """[(arquivo, origem)] do RefSeq viral da release atual, baixado uma vez para `pasta_cache` e conferido pelo md5 do
    catálogo da release, também quando já está no cache (arquivo trocado no cache é baixado de novo)."""
    release = ler_texto(f"{BASE_NCBI}/refseq/release/RELEASE_NUMBER").strip()
    if not release.isdigit():
        raise ErroDeExecucao(f"número da release do RefSeq ilegível: {release[:40]!r}")
    instalados = ler_texto(f"{BASE_NCBI}/refseq/release/release-catalog/release{release}.files.installed")
    arquivos = [(md5, nome) for md5, nome in (l.split() for l in instalados.splitlines() if len(l.split()) == 2)
                if re.fullmatch(r"viral\.\d+\.\d+\.genomic\.fna\.gz", nome)]
    if not arquivos:
        raise ErroDeExecucao(f"a release {release} do RefSeq não lista o viral.*.genomic.fna.gz.")
    pasta_cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    saida = []
    for md5, nome in arquivos:
        local = pasta_cache / f"refseq{release}_{nome}"
        if local.is_file() and not local.is_symlink() and referencias.md5_arquivo(local) == md5:
            print(f"  RefSeq viral no cache, md5 reconferido: {local}", flush=True)
        else:
            if local.exists() or local.is_symlink():
                print(f"AVISO: {local} não confere com o md5 da release {release}; será baixado de novo.",
                      flush=True)
                local.unlink()
            print(f"AVISO: o RefSeq viral (release {release}, {nome}, cerca de 180 MB) vai ser baixado para {local} "
                  "e fica guardado ali para as próximas vezes.", flush=True)
            baixar(f"{BASE_NCBI}/refseq/release/viral/{nome}", local, md5=md5, maximo=MAXIMO_REFSEQ_VIRAL)
        saida.append((local, dict(fasta=nome, md5=md5, acesso=f"RefSeq viral, release {release}")))
    return saida


def pasta_cache():
    return Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "genein-builder"


def preparar(nome, saida, minimap2, partes=None, threads=1, preservar=(), preservar_refseq=False, sem_mito=False):
    """Baixa, confere e indexa `nome` em `saida` (pasta nova). Devolve o mesmo que `indice.construir`."""
    # O destino já foi escolhido pelo chamador. Scripts antigos mantêm a pasta porco/.
    if nome == "porco":
        nome = "suino"
    if nome == "phix":
        raise ErroDeUso("o PhiX já vem embutido no genein-builder e é removido em toda execução (--sem-phix "
                        "desliga); não precisa de índice.")
    if nome not in nomes():
        raise ErroDeUso(f"{nome!r} não está no catálogo. Escolha um destes: {', '.join(nomes())}.")
    saida = Path(saida).expanduser()
    if saida.exists() or saida.is_symlink():
        raise ErroDeUso(f"a pasta do índice {saida} já existe: escolha uma pasta nova.")
    saida.parent.mkdir(parents=True, exist_ok=True)
    temporaria = saida.parent / f".{saida.name}.baixando"
    if temporaria.exists() or temporaria.is_symlink():
        shutil.rmtree(temporaria) if temporaria.is_dir() and not temporaria.is_symlink() else temporaria.unlink()
    seguranca.criar_diretorio(temporaria)
    try:
        mito = None
        if nome == "univec":
            fasta = temporaria / "UniVec_Core.fna"
            baixar(BASE_NCBI + UNIVEC["caminho"], fasta, sha256=UNIVEC["sha256"], maximo=MAXIMO_UNIVEC)
            origem = dict(fasta="UniVec_Core", sha256=UNIVEC["sha256"], url=f"{BASE_NCBI}{UNIVEC['caminho']}",
                          catalogo=nome)
        else:
            fasta, origem, mito = _genoma(nome, temporaria, partes, sem_mito)
        preservados, origens = list(preservar), None
        if preservar_refseq:
            refseq = refseq_viral(pasta_cache())
            preservados += [arquivo for arquivo, _ in refseq]
            origens = [*(dict(fasta=Path(p).name, sha256=sha256_arquivo(p)) for p in preservar),
                       *(o for _, o in refseq)]
        print("Criando o índice (minimap2)...", flush=True)
        return indice.construir(minimap2, fasta, saida, partes, threads, preservados, origem=origem,
                                origem_preservados=origens, mitocondrio=mito)
    finally:
        shutil.rmtree(temporaria, ignore_errors=True)


def _portoes_antes_do_download(relatorio, partes):
    """Memória e disco pelos comprimentos do assembly_report.txt, antes de baixar o genoma. Devolve (bases de todas as
    sequências RefSeq, função de disco para o `baixar`), ou (0, None) quando o relatório não traz comprimentos."""
    ficam, todas = bases_do_relatorio(relatorio)
    if not ficam:
        return 0, None
    automatico = partes is None
    if not automatico and partes > len(ficam):
        raise ErroDeUso(f"--partes {partes} é maior que o número de sequências que vão para o índice ({len(ficam)}, "
                        f"pelo assembly_report.txt); o índice teria partes vazias. Nada foi baixado: use --partes "
                        f"<= {len(ficam)} ou deixe sem --partes para a escolha automática.")
    partes = (indice.partes_sugeridas(ficam)[0] or min(len(ficam), 64)) if automatico else partes
    indice.conferir_memoria(ficam, min(partes, len(ficam)), automatico=automatico)
    bases = sum(ficam)

    def necessario(tamanho_gz):
        # o .gz e o FASTA filtrado convivem; depois, o FASTA, as partes e o índice
        return int(bases * 1.02) + max(tamanho_gz, disco.previsto_indice(bases, partes))
    print(f"  {len(ficam)} sequência(s) e {bases} bases vão para o índice (pelo assembly_report.txt); disco previsto "
          f"para baixar e indexar: cerca de {memoria.gb(necessario(int(todas * 0.35)))} (estimativa provisória).",
          flush=True)
    return todas, necessario


def _genoma(nome, temporaria, partes=None, sem_mito=False):
    descricao, pasta = GENOMAS[nome]
    base = url_da_pasta(pasta)
    print(f"Baixando {descricao} ({acesso(pasta)}) do NCBI.", flush=True)
    md5s = ler_texto(f"{base}/md5checksums.txt")
    relatorio, genoma = f"{pasta}_assembly_report.txt", f"{pasta}_genomic.fna.gz"
    baixar(f"{base}/{relatorio}", temporaria / relatorio, md5=md5_oficial(md5s, relatorio), maximo=MAXIMO_TEXTO)
    texto_relatorio = (temporaria / relatorio).read_text(encoding="utf-8", errors="replace")
    todas, disco_necessario = _portoes_antes_do_download(texto_relatorio, partes)
    md5_genoma = md5_oficial(md5s, genoma)
    baixar(f"{base}/{genoma}", temporaria / genoma, md5=md5_genoma, disco_necessario=disco_necessario,
           maximo=int(todas * 1.1) + 100_000_000 if todas else MAXIMO_GENOMA_SEM_RELATORIO)
    fora, mito = ler_relatorio(texto_relatorio)
    fasta = temporaria / f"{pasta}_primario.fna"
    limite = (limite_descomprimido(todas, texto_relatorio.count("\n")) if todas else
              BASES_POR_BYTE_GZ * 5 * (temporaria / genoma).stat().st_size)
    tiradas, ficaram, separadas = filtrar_fasta(temporaria / genoma, fasta, fora, () if sem_mito else set(mito),
                                                temporaria / "mitocondrio.fna", limite)
    (temporaria / genoma).unlink()
    print(f"  {len(ficaram)} sequência(s) no índice do hospedeiro; {tiradas} fora dele ({MOTIVO_FORA})"
          + (f"; {len(separadas)} mitocondrial(is) no índice próprio" if separadas else "") + ".", flush=True)
    fasta_mito, info_mito, texto_mito = mitocondrio(nome, mito, separadas, ficaram, temporaria, sem_mito)
    if fasta_mito is None and not sem_mito and not any(m in ficaram for m in mito):
        print(f"AVISO: mitocôndrio: {texto_mito}.", flush=True)
    origem = dict(acesso=acesso(pasta), pasta_ncbi=pasta, url=f"{base}/{genoma}", fasta=genoma, md5=md5_genoma,
                  sequencias=len(ficaram), excluidas=tiradas, motivo_exclusao=MOTIVO_FORA, catalogo=nome,
                  mitocondrio=texto_mito)
    return fasta, origem, ((fasta_mito, info_mito) if fasta_mito else None)
