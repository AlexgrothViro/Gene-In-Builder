"""PhiX embutido, origem dos índices no RESUMO, alertas de remoção e o catálogo do NCBI (com um servidor local)."""
import gzip
import hashlib
import http.server
import json
import shutil
import threading
from pathlib import Path

import pytest

from genein_builder import catalogo, cli, indice, referencias, resumo
from genein_builder.erros import ErroDeExecucao, ErroDeUso


def test_phix_embutido_confere_com_o_md5_oficial():
    assert referencias.md5_arquivo(referencias.PHIX["arquivo"]) == referencias.PHIX["md5"]
    with gzip.open(referencias.PHIX["arquivo"], "rt") as fh:
        linhas = fh.read().split("\n", 1)
    assert linhas[0].startswith(">NC_001422.1") and len(linhas[1].replace("\n", "")) == referencias.PHIX["bases"]


@pytest.mark.parametrize("texto, faixa", [("80,99", (80.0, 99.0)), (" 0 , 100% ", (0.0, 100.0))])
def test_ler_faixa(texto, faixa):
    assert referencias.ler_faixa(texto) == faixa


@pytest.mark.parametrize("texto", ["80", "a,b", "99,80", "-1,50", "50,101", "1,2,3"])
def test_ler_faixa_recusa(texto):
    with pytest.raises(ErroDeUso, match="--remocao-esperada"):
        referencias.ler_faixa(texto)


def test_alertas_de_remocao():
    assert referencias.alertas(1000, 500) == []
    assert referencias.alertas(1000, 10) == []                                 # 99,0%: não passa de 99%
    acima = referencias.alertas(1000, 9)
    assert len(acima) == 1 and "991/1000 (99,1%)" in acima[0]
    fora = referencias.alertas(1000, 500, (80, 99))
    assert len(fora) == 1 and "fora da faixa esperada" in fora[0] and "80–99%" in fora[0]
    assert referencias.alertas(1000, 100, (80, 99)) == []
    assert referencias.alertas(None, None) == [] and referencias.alertas(10, None) == []


def test_resumo_declara_referencias_e_controle(tmp_path):
    pasta = tmp_path / "idx"
    pasta.mkdir()
    (pasta / "indices.json").write_text(json.dumps(dict(origem=dict(acesso="GCF_1.1", fasta="g.fna.gz", md5="ab" * 16,
                                                                    excluidas=2, motivo_exclusao="alt",
                                                                    mitocondrio="não está na montagem"))))
    refs = referencias.origens("hospedeiro", [pasta]) + referencias.origens("contaminantes", [tmp_path / "solto.mmi"])
    r = dict(referencias=refs + [referencias.origem_phix()], controle_negativo=None, remocao_esperada=[80, 99])
    texto = "\n".join(resumo._referencias(r))
    assert "acesso GCF_1.1; FASTA g.fna.gz; md5 " + "ab" * 16 in texto and "2 sequência(s) fora do índice" in texto
    assert "mitocôndrio: não está na montagem" in texto and "origem não registrada" in texto
    assert "PhiX: embutido" in texto and "nenhum controle negativo declarado" in texto and "80" in texto
    r["controle_negativo"] = "agua_lote3"
    assert "CONTROLE NEGATIVO: agua_lote3" in "\n".join(resumo._referencias(r))
    assert "nenhuma: sem filtro" in "\n".join(resumo._referencias(dict(referencias=[])))


# ---------------------------------------------------------------- catálogo, contra um FTP falso local

PASTA = "GCF_000000123.1_Teste_v1"
RELATORIO = "\n".join([
    "# Assembly name:  Teste_v1",
    "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\t"
    "RefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name",
    "1\tassembled-molecule\t1\tChromosome\tCM1.1\t=\tNC_1.1\tPrimary Assembly\t400\tna",
    "1_alt\talt-scaffold\t1\tChromosome\tKI1.1\t=\tNT_9.1\tALT_REF_LOCI_1\t300\tna",
    "MT\tassembled-molecule\tMT\tMitochondrion\tAY1.1\t=\tNC_2.1\tnon-nuclear\t200\tna", ""])


@pytest.fixture
def ncbi(tmp_path, monkeypatch):
    """Serve uma montagem falsa no layout do FTP do NCBI; devolve a pasta servida."""
    import random
    rng = random.Random(5)
    seq = {n: "".join(rng.choice("ACGT") for _ in range(t)) for n, t in (("NC_1.1", 400), ("NT_9.1", 300),
                                                                          ("NC_2.1", 200))}
    raiz = tmp_path / "ftp"
    pasta = raiz / "genomes/all/GCF/000/000/123" / PASTA
    pasta.mkdir(parents=True)
    with gzip.open(pasta / f"{PASTA}_genomic.fna.gz", "wt") as fh:
        fh.writelines(f">{n} sequência {n}\n{s}\n" for n, s in seq.items())
    (pasta / f"{PASTA}_assembly_report.txt").write_text(RELATORIO)
    md5 = {a.name: hashlib.md5(a.read_bytes()).hexdigest() for a in pasta.iterdir()}
    (pasta / "md5checksums.txt").write_text("".join(f"{m}  ./{n}\n" for n, m in md5.items()))

    class Silencioso(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=str(raiz), **k)

        def log_message(self, *a):
            pass

    servidor = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Silencioso)
    threading.Thread(target=servidor.serve_forever, daemon=True).start()
    for var in ("no_proxy", "NO_PROXY"):
        monkeypatch.setenv(var, "127.0.0.1,localhost")
    monkeypatch.setattr(catalogo, "BASE_NCBI", f"http://127.0.0.1:{servidor.server_port}")
    monkeypatch.setattr(catalogo, "GENOMAS", {"teste": ("teste (Teste v1)", PASTA)})
    monkeypatch.setattr(catalogo, "TENTATIVAS", 1)
    yield pasta
    servidor.shutdown()


def test_url_usa_o_nome_completo_da_pasta():
    assert catalogo.url_da_pasta("GCF_009914755.1_T2T-CHM13v2.0") == (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0")
    assert catalogo.acesso("GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b") == "GCF_016699485.2"


def test_ler_relatorio_separa_alternativos_e_mitocondrio():
    assert catalogo.ler_relatorio(RELATORIO) == ({"NT_9.1"}, ["NC_2.1"])
    so_genbank = RELATORIO.replace("AY1.1\t=\tNC_2.1", "AY1.1\t<>\tna")           # como no T2T humano e no porco
    assert catalogo.ler_relatorio(so_genbank) == ({"NT_9.1"}, ["AY1.1"])
    assert "não vem no FASTA do RefSeq" in catalogo.descrever_mitocondrio(["AY1.1"], {"NC_1.1"})
    assert "entra no índice" in catalogo.descrever_mitocondrio(["NC_2.1"], {"NC_1.1", "NC_2.1"})
    assert "não está na montagem" in catalogo.descrever_mitocondrio([], {"NC_1.1"})


def _construir_falso(vistos):
    def construir(minimap2, fasta, destino, partes=None, threads=1, preservar=(), origem=None, origem_preservados=None,
                  mitocondrio=None):
        vistos.update(fasta=fasta.read_text(), origem=origem, partes=partes,
                      mito=(mitocondrio[0].read_text(), mitocondrio[1]) if mitocondrio else None)
        return [], None, 1, True
    return construir


def test_catalogo_baixa_confere_md5_e_tira_loci_alternativos(ncbi, tmp_path, monkeypatch):
    vistos = {}
    monkeypatch.setattr(catalogo.indice, "construir", _construir_falso(vistos))
    saida = tmp_path / "indices" / "teste"
    catalogo.preparar("teste", saida, "minimap2")
    # o mitocôndrio do FASTA vai para o índice próprio, sem duplicar no do hospedeiro
    assert [l for l in vistos["fasta"].splitlines() if l.startswith(">")] == [">NC_1.1 sequência NC_1.1"]
    assert vistos["mito"][0].startswith(">NC_2.1 ") and vistos["mito"][1] == dict(acessos=["NC_2.1"], bases=200,
                                                                                 origem="montagem")
    o = vistos["origem"]
    assert (o["acesso"], o["pasta_ncbi"], o["excluidas"], o["catalogo"]) == ("GCF_000000123.1", PASTA, 1, "teste")
    assert o["md5"] == hashlib.md5((ncbi / f"{PASTA}_genomic.fna.gz").read_bytes()).hexdigest()
    assert o["url"].endswith(f"/genomes/all/GCF/000/000/123/{PASTA}/{PASTA}_genomic.fna.gz")
    assert o["mitocondrio"].startswith("NC_2.1 veio da montagem") and vistos["partes"] is None
    assert not list((tmp_path / "indices").iterdir())                          # a pasta temporária saiu


def test_catalogo_sem_mito_deixa_o_mitocondrio_como_esta(ncbi, tmp_path, monkeypatch):
    vistos = {}
    monkeypatch.setattr(catalogo.indice, "construir", _construir_falso(vistos))
    catalogo.preparar("teste", tmp_path / "idx", "minimap2", sem_mito=True)
    assert ">NC_2.1 sequência NC_2.1" in vistos["fasta"] and vistos["mito"] is None
    assert "entra no índice do hospedeiro (--sem-mito" in vistos["origem"]["mitocondrio"]


@pytest.mark.parametrize("especie, acesso", [("porco", "NC_000845.1"), ("suino", "NC_000845.1"),
                                       ("humano", "NC_012920.1")])
def test_catalogo_acrescenta_o_mitocondrio_curado_quando_a_montagem_so_tem_genbank(ncbi, tmp_path, monkeypatch,
                                                                                    especie, acesso):
    _relatorio_so_genbank(ncbi)
    nome = "suino" if especie == "porco" else especie
    monkeypatch.setattr(catalogo, "GENOMAS", {nome: ("teste", PASTA)})
    vistos = {}
    monkeypatch.setattr(catalogo.indice, "construir", _construir_falso(vistos))
    catalogo.preparar(especie, tmp_path / "idx", "minimap2")
    fasta_mito, info = vistos["mito"]
    m = referencias.MITOCONDRIOS[catalogo.MITO_CURADO[nome]]
    seq = "".join(fasta_mito.splitlines()[1:])
    assert fasta_mito.startswith(f">{acesso} ") and len(seq) == m["bases"]
    assert hashlib.md5(seq.encode()).hexdigest() == m["md5_sequencia"] == info["md5_sequencia"]
    assert info["origem"] == "acrescentado" and info["acessos"] == [acesso]
    assert f"{acesso} acrescentado" in vistos["origem"]["mitocondrio"] and "AY1.1" in vistos["origem"]["mitocondrio"]


def test_catalogo_sem_mitocondrio_curado_avisa(ncbi, tmp_path, monkeypatch, capsys):
    _relatorio_so_genbank(ncbi)
    vistos = {}
    monkeypatch.setattr(catalogo.indice, "construir", _construir_falso(vistos))
    catalogo.preparar("teste", tmp_path / "idx", "minimap2")
    assert vistos["mito"] is None and "não há mitocôndrio curado" in vistos["origem"]["mitocondrio"]
    assert "AVISO: mitocôndrio" in capsys.readouterr().out


def test_mitocondrio_curado_adulterado_e_recusado(tmp_path, monkeypatch):
    falso = tmp_path / "mito.fna"
    falso.write_text(">NC_012920.1 x\nACGT\n")
    monkeypatch.setitem(referencias.MITOCONDRIOS, "humano", dict(referencias.MITOCONDRIOS["humano"], arquivo=falso))
    with pytest.raises(ErroDeExecucao, match="não confere com o md5 da sequência"):
        referencias.mitocondrio_curado("humano", tmp_path / "saida.fna")


def _relatorio_so_genbank(ncbi):
    """O mitocôndrio só com acesso GenBank (como no T2T humano e no porco): não vem no FASTA do RefSeq."""
    relatorio = ncbi / f"{PASTA}_assembly_report.txt"
    relatorio.write_text(RELATORIO.replace("AY1.1\t=\tNC_2.1", "AY1.1\t<>\tna"))
    md5 = {a.name: hashlib.md5(a.read_bytes()).hexdigest() for a in ncbi.iterdir() if a.name != "md5checksums.txt"}
    (ncbi / "md5checksums.txt").write_text("".join(f"{m}  ./{n}\n" for n, m in md5.items()))


def test_catalogo_recusa_md5_diferente_e_nao_cria_nada(ncbi, tmp_path):
    (ncbi / f"{PASTA}_genomic.fna.gz").write_bytes(gzip.compress(b">trocado\nACGT\n"))
    saida = tmp_path / "indices" / "teste"
    with pytest.raises(ErroDeExecucao, match="não confere com o MD5 esperado"):
        catalogo.preparar("teste", saida, "minimap2")
    assert not saida.exists() and not list((tmp_path / "indices").iterdir())


def test_catalogo_recusa_gzip_maior_que_o_genoma_declarado(ncbi, tmp_path):
    """Um gzip pequeno que descomprime muito além das bases do assembly_report.txt não é o genoma."""
    genoma = ncbi / f"{PASTA}_genomic.fna.gz"
    genoma.write_bytes(gzip.compress(b">NC_1.1\n" + b"A" * 20_000_000 + b"\n"))
    md5 = {a.name: hashlib.md5(a.read_bytes()).hexdigest() for a in ncbi.iterdir() if a.name != "md5checksums.txt"}
    (ncbi / "md5checksums.txt").write_text("".join(f"{m}  ./{n}\n" for n, m in md5.items()))
    with pytest.raises(ErroDeExecucao, match="(teto|passou de)"):
        catalogo.preparar("teste", tmp_path / "idx", "minimap2")
    assert not (tmp_path / "idx").exists() and not list(tmp_path.glob(".idx*"))


def test_catalogo_recusa_por_disco_antes_de_baixar_o_genoma(ncbi, tmp_path, monkeypatch):
    baixados = []
    original = catalogo.baixar

    def baixar(url, destino, **k):
        baixados.append(Path(url).name)
        return original(url, destino, **k)

    monkeypatch.setattr(catalogo, "baixar", baixar)
    monkeypatch.setattr(catalogo.disco, "previsto_indice", lambda bases, partes=1: 10 ** 18)
    with pytest.raises(ErroDeUso, match="livres"):
        catalogo.preparar("teste", tmp_path / "idx", "minimap2")
    assert not (tmp_path / "idx").exists() and not list(tmp_path.glob(".idx*"))


def test_catalogo_recusa_partes_demais_antes_de_baixar_o_genoma(ncbi, tmp_path, monkeypatch):
    """--partes maior que as sequências que ficam no índice (pelo assembly_report.txt): recusa antes do download."""
    baixados = []
    original = catalogo.baixar

    def baixar(url, destino, **k):
        baixados.append(Path(url).name)
        return original(url, destino, **k)

    monkeypatch.setattr(catalogo, "baixar", baixar)
    with pytest.raises(ErroDeUso, match="--partes 3"):
        catalogo.preparar("teste", tmp_path / "idx", "minimap2", partes=3)
    assert f"{PASTA}_genomic.fna.gz" not in baixados
    assert not (tmp_path / "idx").exists() and not list(tmp_path.glob(".idx*"))


def test_download_nao_segue_redirecionamento_para_fora_do_ncbi(monkeypatch):
    monkeypatch.setattr(catalogo, "BASE_NCBI", "https://ftp.ncbi.nlm.nih.gov")
    catalogo.conferir_origem("https://ftp.ncbi.nlm.nih.gov/x")
    for url in ("http://ftp.ncbi.nlm.nih.gov/x", "https://exemplo.org/x", "https://ftp.ncbi.nlm.nih.gov.evil.org/x"):
        with pytest.raises(ErroDeExecucao, match="fora do NCBI"):
            catalogo.conferir_origem(url)


def test_parcial_nao_segue_link_e_sai_quando_falha(ncbi, tmp_path):
    alvo = tmp_path / "alvo_do_link"
    alvo.write_text("não pode ser sobrescrito")
    destino = tmp_path / "relatorio.txt"
    Path(f"{destino}.parcial").symlink_to(alvo)
    url = f"{catalogo.BASE_NCBI}/genomes/all/GCF/000/000/123/{PASTA}/{PASTA}_assembly_report.txt"
    with pytest.raises(ErroDeExecucao, match="MD5 esperado"):
        catalogo.baixar(url, destino, md5="0" * 32)
    assert alvo.read_text() == "não pode ser sobrescrito" and not Path(f"{destino}.parcial").exists()
    assert not destino.exists()
    with pytest.raises(ErroDeExecucao, match="teto"):
        catalogo.baixar(url, destino, maximo=10)
    catalogo.baixar(url, destino)
    assert oct(destino.stat().st_mode & 0o777) == "0o600"


def test_cache_do_refseq_viral_e_reconferido(ncbi, tmp_path, monkeypatch):
    raiz = ncbi.parents[6]
    viral = gzip.compress(b">v1\nACGTACGTAC\n")
    (raiz / "refseq/release/viral").mkdir(parents=True)
    (raiz / "refseq/release/viral/viral.1.1.genomic.fna.gz").write_bytes(viral)
    (raiz / "refseq/release/RELEASE_NUMBER").write_text("238\n")
    (raiz / "refseq/release/release-catalog").mkdir()
    (raiz / "refseq/release/release-catalog/release238.files.installed").write_text(
        f"{hashlib.md5(viral).hexdigest()}\tviral.1.1.genomic.fna.gz\n")
    cache = tmp_path / "cache"
    [(local, _)] = catalogo.refseq_viral(cache)
    local.write_bytes(gzip.compress(b">adulterado\nAAAA\n"))         # trocado no cache
    [(local, origem)] = catalogo.refseq_viral(cache)
    assert local.read_bytes() == viral and origem["md5"] == hashlib.md5(viral).hexdigest()


def test_catalogo_recusa_nome_desconhecido_e_pasta_existente(tmp_path):
    with pytest.raises(ErroDeUso, match="PhiX já vem embutido"):
        catalogo.preparar("phix", tmp_path / "x", "minimap2")
    with pytest.raises(ErroDeUso, match="não está no catálogo"):
        catalogo.preparar("dinossauro", tmp_path / "x", "minimap2")
    with pytest.raises(ErroDeUso, match="já existe"):
        catalogo.preparar("univec", tmp_path, "minimap2")


def test_catalogo_lista_sem_nome(capsys):
    assert cli.main(["catalogo"]) == 0
    saida = capsys.readouterr().out
    assert "GCF_009914755.1" in saida and "univec" in saida and "--sem-phix" in saida


@pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 ausente do PATH")
def test_catalogo_de_ponta_a_ponta_grava_a_origem(ncbi, tmp_path, capsys):
    saida = tmp_path / "idx"
    assert cli.main(["catalogo", "teste", "-o", str(saida)]) == 0
    dados = json.loads((saida / "indices.json").read_text())
    assert dados["partes"] == 1 and dados["partes_automatico"] is True
    assert dados["origem"]["acesso"] == "GCF_000000123.1" and dados["origem"]["bases"] == 400   # sem o mitocôndrio
    assert dados["mitocondrio"] == dict(acessos=["NC_2.1"], bases=200, origem="montagem", indice="mito.mmi")
    assert set(dados["conferencia"]) == {"parte1.mmi", "mito.mmi"}
    from genein_builder import entradas
    assert entradas.resolver_mitocondrios([saida]) == [(saida / "mito.mmi").resolve()]
    (saida / "mito.mmi").write_bytes((saida / "mito.mmi").read_bytes()[:-10])               # cortado
    with pytest.raises(ErroDeUso, match="não confere com indices.json"):
        entradas.resolver_mitocondrios([saida])
    assert "MD5 conferido" in capsys.readouterr().out


@pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 ausente do PATH")
def test_indice_grava_origem_sha256_e_partes_automaticas(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">s1\n" + "ACGTTGCA" * 50 + "\n")
    _, _, partes, automatico = indice.construir(shutil.which("minimap2"), fa, tmp_path / "idx")
    dados = json.loads((tmp_path / "idx" / "indices.json").read_text())
    assert (partes, automatico) == (1, True) and dados["partes_automatico"] is True
    assert dados["origem"] == dict(fasta="g.fna", sha256=hashlib.sha256(fa.read_bytes()).hexdigest(), bases=400,
                                   preservados=[])
