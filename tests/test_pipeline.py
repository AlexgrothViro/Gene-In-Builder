"""O `run` e o `indice` de ponta a ponta, com o minimap2 e o MEGAHIT reais em dados sintéticos pequenos."""
import gzip
import json
import random
import shutil

import pytest

from genein_builder import cli, referencias

pytestmark = pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")),
                                reason="minimap2 ou MEGAHIT ausente do PATH (environment.yml)")
COMPLEMENTO = str.maketrans("ACGT", "TGCA")
LEITURA, INSERTO = 100, 300


def _aleatoria(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _pares(rng, genoma, nome, n):
    """n pares sem erro, em posições aleatórias do genoma: (nome, R1, R2)."""
    for i in range(n):
        p = rng.randrange(len(genoma) - INSERTO)
        trecho = genoma[p:p + INSERTO]
        yield f"{nome}_{i}", trecho[:LEITURA], trecho[-LEITURA:].translate(COMPLEMENTO)[::-1]


@pytest.fixture
def amostra(tmp_path):
    """Hospedeiro com dois cromossomos, um vírus a ~20× e um a ~0,3×; 300 pares do hospedeiro."""
    rng = random.Random(7)
    cromossomos = [_aleatoria(rng, 20000), _aleatoria(rng, 15000)]
    (tmp_path / "hospedeiro.fna").write_text("".join(f">chr{i}\n{c}\n" for i, c in enumerate(cromossomos)))
    pares = [p for i, c in enumerate(cromossomos) for p in _pares(rng, c, f"hosp{i}", 150)]
    pares += list(_pares(rng, _aleatoria(rng, 3000), "virus_alto", 300))
    pares += list(_pares(rng, _aleatoria(rng, 8000), "virus_baixo", 12))
    rng.shuffle(pares)
    with gzip.open(tmp_path / "R1.fq.gz", "wt") as f1, gzip.open(tmp_path / "R2.fq.gz", "wt") as f2:
        for nome, a, b in pares:
            f1.write(f"@{nome}/1\n{a}\n+\n{'I' * LEITURA}\n")
            f2.write(f"@{nome}/2\n{b}\n+\n{'I' * LEITURA}\n")
    return tmp_path


def _escrever(pasta, pares, sufixo=".fq.gz"):
    abrir = gzip.open if sufixo.endswith(".gz") else open
    with abrir(pasta / f"R1{sufixo}", "wt") as f1, abrir(pasta / f"R2{sufixo}", "wt") as f2:
        for nome, a, b in pares:
            f1.write(f"@{nome}/1\n{a}\n+\n{'I' * len(a)}\n")
            f2.write(f"@{nome}/2\n{b}\n+\n{'I' * len(b)}\n")


def _ler_pares(pasta):
    with gzip.open(pasta / "R1.fq.gz", "rt") as f1, gzip.open(pasta / "R2.fq.gz", "rt") as f2:
        return [(a[0][1:].split("/")[0], a[1].strip(), b[1].strip()) for a, b in zip(zip(*[f1] * 4), zip(*[f2] * 4))]


def _nomes(fastq):
    with gzip.open(fastq, "rt") as fh:
        return [linha[1:].split("/")[0] for linha in fh if linha.startswith("@")]


def _run(amostra, saida, *extra):
    return cli.main(["run", "-1", str(amostra / "R1.fq.gz"), "-2", str(amostra / "R2.fq.gz"), "-o", str(saida), *extra])


def test_run_com_hospedeiro_em_partes(amostra):
    assert cli.main(["indice", "--fasta", str(amostra / "hospedeiro.fna"), "-o", str(amostra / "idx"), "--partes", "2"]) == 0
    assert sorted(p.name for p in (amostra / "idx").iterdir()) == ["indices.json", "minimap2.log", "parte1.mmi", "parte2.mmi"]

    saida = amostra / "saida"
    assert _run(amostra, saida, "--hospedeiro", str(amostra / "idx")) == 0
    r = json.loads((saida / "resumo.json").read_text())
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "concluido" and man["status"] == "ok"

    le = r["leituras"]
    assert le["pares_entrada"] == 612
    assert [(e["motivo"], e["pares_removidos"], len(e["indices"])) for e in le["filtro"]] == [
        ("hospedeiro", 300, 2), ("PhiX", 0, 1)]                                   # o PhiX entra por padrão
    assert le["pares_filtrados"] == 312 == le["pares_montados"] + le["pares_nao_montados"]

    filtradas = _nomes(saida / "filtradas_R1.fq.gz")
    assert len(filtradas) == 312 and not any(n.startswith("hosp") for n in filtradas)
    assert _nomes(saida / "filtradas_R2.fq.gz") == filtradas

    # o vírus a ~20× vira contig >= 200 pb; o de ~0,3× sai em fragmentos curtos (50–199 pb) em fragmentos.fasta
    assert r["contigs"]["total"] >= 1 and r["contigs"]["maior"] >= 1000
    assert r["fragmentos"]["curtos_50_199"] >= 10
    nao_montadas = _nomes(saida / "nao_montadas_R1.fq.gz")
    assert len(nao_montadas) == le["pares_nao_montados"]
    assert sum(n.startswith("virus_alto") for n in nao_montadas) < 30

    linhas = (saida / "contigs.tsv").read_text().splitlines()
    assert linhas[0] == "contig\tcomprimento\tcobertura_kmers" and len(linhas) == 1 + r["contigs"]["total"]
    assert (saida / "contigs.fasta").read_text().startswith(">contig_1 comprimento=")
    linhas_frag = (saida / "fragmentos" / "fragmentos.tsv").read_text().splitlines()
    assert linhas_frag[0] == "fragmento\tcomprimento\tcobertura_kmers\tfaixa\tcobertura_baixa"
    assert len(linhas_frag) == 1 + r["fragmentos"]["total"]
    texto = (saida / "RESUMO.txt").read_text()
    assert "removidos por alinhamento a hospedeiro: 300/612 (49,0%)" in texto and "não identifica vírus" in texto
    assert "acesso GCF_000819615.1" in texto and "nenhum controle negativo declarado" in texto
    origem = json.loads((amostra / "idx" / "indices.json").read_text())["origem"]
    assert origem["fasta"] == "hospedeiro.fna" and f"sha256 {origem['sha256']}" in texto
    assert not list((saida / "intermediarios").glob("filtro*"))


def test_run_sem_filtro(amostra):
    saida = amostra / "saida"
    assert _run(amostra, saida, "--sem-phix") == 0
    r = json.loads((saida / "resumo.json").read_text())
    assert r["leituras"]["pares_entrada"] == r["leituras"]["pares_filtrados"] == 612 and r["leituras"]["filtro"] == []
    assert r["arquivos"]["filtradas"] is None and not (saida / "filtradas_R1.fq.gz").exists()
    assert "filtro: desligado" in (saida / "RESUMO.txt").read_text()


def test_phix_por_padrao_tem_porcentagem_propria(amostra):
    """Pares do PhiX embutido saem como PhiX, separados do hospedeiro, sem nenhum índice dado."""
    with gzip.open(referencias.PHIX["arquivo"], "rt") as fh:
        phix = "".join(linha.strip() for linha in fh if not linha.startswith(">"))
    rng = random.Random(3)
    pares = _ler_pares(amostra) + list(_pares(rng, phix, "phix", 40))
    rng.shuffle(pares)
    _escrever(amostra, pares)
    saida = amostra / "saida"
    assert _run(amostra, saida) == 0
    le = json.loads((saida / "resumo.json").read_text())["leituras"]
    assert [(e["motivo"], e["pares_removidos"]) for e in le["filtro"]] == [("PhiX", 40)]
    assert not any(n.startswith("phix") for n in _nomes(saida / "filtradas_R1.fq.gz"))
    texto = (saida / "RESUMO.txt").read_text()
    assert "removidos por alinhamento a PhiX: 40/652 (6,1%)" in texto and "md5 f5d1109dd4fb01f4cd70570c8c9dbef4" in texto


def test_run_em_que_o_filtro_remove_tudo(amostra):
    """Contaminantes = o próprio hospedeiro e, como segundo índice, as leituras virais não existem: sobra zero."""
    with gzip.open(amostra / "R1.fq.gz", "rt") as f1, gzip.open(amostra / "R2.fq.gz", "rt") as f2:
        so_hosp = [("".join(a), "".join(b)) for a, b in zip(zip(*[f1] * 4), zip(*[f2] * 4)) if a[0].startswith("@hosp")]
    (amostra / "h1.fq").write_text("".join(a for a, _ in so_hosp))
    (amostra / "h2.fq").write_text("".join(b for _, b in so_hosp))
    assert cli.main(["indice", "--fasta", str(amostra / "hospedeiro.fna"), "-o", str(amostra / "idx")]) == 0
    saida = amostra / "saida"
    assert cli.main(["run", "-1", str(amostra / "h1.fq"), "-2", str(amostra / "h2.fq"), "-o", str(saida),
                     "--contaminantes", str(amostra / "idx" / "parte1.mmi")]) == 1      # falha: nada para montar
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "falhou" and man["status"] == "falhou"
    assert "removeu todos os 300 pares" in man["erro"] and "contaminantes" in man["erro"]
    assert not (saida / "intermediarios" / "megahit").exists() and not (saida / "contigs.fasta").exists()
    r = json.loads((saida / "resumo.json").read_text())             # o RESUMO é gravado também na falha
    assert r["status"] == "falhou" and r["contigs"] is None and r["leituras"]["pares_entrada"] == 300
    texto = (saida / "RESUMO.txt").read_text()
    assert "STATUS: falhou" in texto and "removeu todos os 300 pares" in texto and "MONTAGEM: não executada" in texto
    assert "pares: 300 de entrada = 300 removidos pelo filtro + 0 montados + 0 não montados" in texto


def test_remocao_acima_de_99_por_cento_so_alerta(amostra, capsys):
    """299 de 300 pares do hospedeiro + 1 par viral: 299/300 removidos não é falha, mas avisa; a faixa esperada e o
    controle negativo vão para o RESUMO."""
    pares = _ler_pares(amostra)
    hosp = [p for p in pares if p[0].startswith("hosp")][:299]
    _escrever(amostra, hosp + [p for p in pares if p[0].startswith("virus_alto")][:1], ".fq")
    assert cli.main(["indice", "--fasta", str(amostra / "hospedeiro.fna"), "-o", str(amostra / "idx")]) == 0
    saida = amostra / "saida"
    assert cli.main(["run", "-1", str(amostra / "R1.fq"), "-2", str(amostra / "R2.fq"), "-o", str(saida),
                     "--hospedeiro", str(amostra / "idx"), "--remocao-esperada", "50,90",
                     "--controle-negativo", "agua_lote3"]) == 0
    err = capsys.readouterr().err
    assert "299/300 (99,7%)" in err and "fora da faixa esperada" in err
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "concluido"
    texto = (saida / "RESUMO.txt").read_text()
    assert "ALERTAS" in texto and "acima de 99%" in texto and "50–90%" in texto
    assert "CONTROLE NEGATIVO: agua_lote3" in texto


def test_entrada_invalida_nao_cria_a_saida(amostra, capsys):
    saida = amostra / "saida"
    assert _run(amostra, saida, "--hospedeiro", str(amostra / "nao_existe.mmi")) == 2
    assert "índice não encontrado" in capsys.readouterr().err and not saida.exists()

def test_indice_de_bacterias_mascarado_preserva_o_fago(tmp_path):
    """Bactéria com um profago idêntico ao fago livre: o índice cru remove os pares do fago, o mascarado não."""
    rng = random.Random(11)
    fago = _aleatoria(rng, 3000)
    bacteria = _aleatoria(rng, 5000) + fago + _aleatoria(rng, 12000)
    (tmp_path / "bacteria.fna").write_text(f">bact\n{bacteria}\n")
    (tmp_path / "fago.fna").write_text(f">fago\n{fago}\n")
    pares = list(_pares(rng, bacteria[8000:], "bact", 100)) + list(_pares(rng, fago, "fago", 60))
    pares += list(_pares(rng, _aleatoria(rng, 3000), "outro", 20))   # o índice cru não pode remover 100%
    rng.shuffle(pares)
    with gzip.open(tmp_path / "R1.fq.gz", "wt") as f1, gzip.open(tmp_path / "R2.fq.gz", "wt") as f2:
        for nome, a, b in pares:
            f1.write(f"@{nome}/1\n{a}\n+\n{'I' * LEITURA}\n")
            f2.write(f"@{nome}/2\n{b}\n+\n{'I' * LEITURA}\n")

    base = ["indice", "--fasta", str(tmp_path / "bacteria.fna")]
    assert cli.main(base + ["-o", str(tmp_path / "cru")]) == 0
    assert cli.main(base + ["-o", str(tmp_path / "mascarado"), "--preservar", str(tmp_path / "fago.fna")]) == 0
    feita = json.loads((tmp_path / "mascarado" / "indices.json").read_text())["mascara"]
    assert feita["convergiu"] and 2900 <= feita["bases_mascaradas"] <= 3100 and feita["bases_total"] == 20000
    assert json.loads((tmp_path / "cru" / "indices.json").read_text())["mascara"] is None
    assert feita.get("bed") == "mascara.bed"
    assert sorted(p.name for p in (tmp_path / "mascarado").iterdir()) == [
        "indices.json", "mascara.bed", "minimap2.log", "parte1.mmi"]
    assert (tmp_path / "mascarado" / "mascara.bed").read_text().startswith("bact\t")

    sobraram = {}
    for nome in ("cru", "mascarado"):
        assert _run(tmp_path, tmp_path / f"saida_{nome}", "--contaminantes", str(tmp_path / nome)) == 0
        sobraram[nome] = _nomes(tmp_path / f"saida_{nome}" / "filtradas_R1.fq.gz")
    assert not any(n.startswith("fago") for n in sobraram["cru"])
    assert sum(n.startswith("fago") for n in sobraram["mascarado"]) == 60
    assert not any(n.startswith("bact") for n in sobraram["mascarado"])
