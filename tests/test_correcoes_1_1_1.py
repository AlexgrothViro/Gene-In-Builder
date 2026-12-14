"""Testes de regressão da versão 1.1.1 para entradas, caminhos, referências e empacotamento."""
import gzip
import random
import shutil
from pathlib import Path

import pytest

from genein_builder import amostras, disco, fastq, indice, lote, mascara
from genein_builder.erros import ErroDeUso


def _fastq_gz(caminho, nomes, sufixo):
    with gzip.open(caminho, "wt") as fh:
        for n in nomes:
            fh.write(f"@{n}{sufixo}\nACGTACGTAC\n+\nIIIIIIIIII\n")
    return caminho


# ---------------------------------------------------------------- #17: .FASTQ.GZ em maiúsculas

def test_fastq_abrir_reconhece_gz_em_maiusculas(tmp_path):
    arquivo = _fastq_gz(tmp_path / "A_R1.FASTQ.GZ", ["a"], "/1")
    with fastq.abrir(arquivo) as fh:
        assert fh.readline() == "@a/1\n"


def test_disco_estima_descomprimido_de_gz_em_maiusculas(tmp_path):
    arquivo = _fastq_gz(tmp_path / "A_R1.FQ.GZ", [f"r{i}" for i in range(2000)], "/1")
    assert disco.bytes_descomprimidos(arquivo) > arquivo.stat().st_size


def test_lote_junta_lanes_gz_em_maiusculas_como_gz(tmp_path):
    pasta = tmp_path / "entrada"
    pasta.mkdir()
    for lane in (1, 2):
        for lado in (1, 2):
            _fastq_gz(pasta / f"x_S1_L00{lane}_R{lado}_001.FASTQ.GZ", [f"l{lane}"], f"/{lado}")
    busca = amostras.procurar(pasta, juntar_lanes=True)
    saida = tmp_path / "saida"
    saida.mkdir()
    r1, r2 = lote._juntar_lanes(busca.amostras[0], saida)
    assert r1.endswith(".fq.gz") and r2.endswith(".fq.gz")
    with fastq.abrir(r1) as fh:
        assert [linha for linha in fh if linha.startswith("@")] == ["@l1/1\n", "@l2/1\n"]


def test_tela_nome_do_genoma_tira_extensao_em_maiusculas():
    from genein_builder import tela
    assert tela.nome_amostra("/dados/Galinha.FNA.GZ", marca_r1=False) == "Galinha"


# ---------------------------------------------------------------- #18: máscara com `n` pré-existente e nomes repetidos

def test_mascara_nao_conta_n_minusculo_pre_existente_como_base_nova(tmp_path):
    fa = tmp_path / "b.fna"
    fa.write_text(">chr1\nACnnnnGTNN\n")
    novas, total = mascara.aplicar(fa, tmp_path / "m.fna", {"chr1": [(0, 10)]})
    assert (novas, total) == (4, 10)                                  # só A, C, G e T eram bases; n e N já eram N
    assert (tmp_path / "m.fna").read_text() == ">chr1\nNNNNNNNNNN\n"


def _referencia_com_nome_repetido(tmp_path):
    bact, virus = tmp_path / "b.fna", tmp_path / "v.fna"
    bact.write_text(f">chr1 plasmidio A\n{'ACGT' * 100}\n>chr2\n{'GATC' * 50}\n>chr1 plasmidio B\n{'TTGC' * 100}\n")
    virus.write_text(f">fago\n{'TTGA' * 50}\n")
    return bact, virus


def test_mascara_recusa_primeiro_token_repetido_antes_de_criar_a_pasta(tmp_path):
    bact, virus = _referencia_com_nome_repetido(tmp_path)
    with pytest.raises(ErroDeUso) as e:
        mascara.conferir_recursos(bact, [virus], tmp_path / "idx")
    msg = str(e.value)
    assert "chr1" in msg and "--preservar" in msg and "renomeie" in msg
    with pytest.raises(ErroDeUso, match="chr1"):
        indice.construir("minimap2", bact, tmp_path / "idx", preservar=[virus])
    assert not (tmp_path / "idx").exists()


def test_indice_sem_preservar_aceita_nome_repetido(tmp_path, monkeypatch):
    """A recusa é só da máscara (o PAF liga o intervalo ao registro pelo nome); o índice cru não usa nomes."""
    bact, _ = _referencia_com_nome_repetido(tmp_path)
    monkeypatch.setattr(indice.ferramentas, "rodar", lambda comando, log: Path(comando[comando.index("-d") + 1])
                        .write_text("x"))
    assert indice.construir("minimap2", bact, tmp_path / "idx")[0]


@pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 ausente do PATH")
def test_mascara_real_conta_bases_novas_com_n_minusculo_no_profago(tmp_path):
    """minimap2 real: profago com um trecho de `n` minúsculo; as bases mascaradas declaradas são as do BED menos as
    que já eram N/n (receita da máscara inalterada)."""
    rng = random.Random(23)
    aleatoria = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    fago = aleatoria(3000)
    profago = fago[:1400] + "n" * 10 + fago[1410:]
    bacteria = aleatoria(5000) + profago + aleatoria(6000)
    (tmp_path / "b.fna").write_text(f">bact\n{bacteria}\n")
    (tmp_path / "v.fna").write_text(f">fago\n{fago}\n")
    mascarado, feita = mascara.mascarar(shutil.which("minimap2"), tmp_path / "b.fna", [tmp_path / "v.fna"],
                                        tmp_path / "m", tmp_path / "m.log")
    bed = [tuple(map(int, l.split("\t")[1:])) for l in (tmp_path / "m" / "mascara.bed").read_text().splitlines()]
    no_bed = sum(b - a for a, b in bed)
    ja_eram_n = sum(bacteria[a:b].upper().count("N") for a, b in bed)
    assert ja_eram_n > 0 and feita["convergiu"]
    assert feita["bases_mascaradas"] == no_bed - ja_eram_n
    assert Path(mascarado).read_text().count("n") == bacteria.count("n") - ja_eram_n


# ---------------------------------------------------------------- #23: espaço de R1 + R2 conferido antes de juntar lanes

def test_lote_confere_espaco_de_r1_e_r2_antes_de_gravar_o_r1(tmp_path, monkeypatch):
    pasta = tmp_path / "entrada"
    pasta.mkdir()
    for lane in (1, 2):
        for lado in (1, 2):
            _fastq_gz(pasta / f"x_S1_L00{lane}_R{lado}_001.fastq.gz", [f"l{lane}"], f"/{lado}")
    amostra = amostras.procurar(pasta, juntar_lanes=True).amostras[0]
    um_lado = sum(a.stat().st_size for a in amostra.r1)
    saida = tmp_path / "saida"
    saida.mkdir()
    def uso(caminho):                       # disco com espaço para o R1 juntado, não para o R1 e o R2
        gravado = sum(a.stat().st_size for a in saida.rglob("*") if a.is_file())
        return type("Uso", (), {"free": int(um_lado * 1.5) - gravado})()
    monkeypatch.setattr(lote.shutil, "disk_usage", uso)
    with pytest.raises(ErroDeUso, match="espaço"):
        lote._juntar_lanes(amostra, saida)
    assert not list(saida.rglob("*.fq*"))


def test_lote_recusa_lanes_que_misturam_gz_e_sem_compressao(tmp_path):
    pasta = tmp_path / "entrada"
    pasta.mkdir()
    for lado in (1, 2):
        _fastq_gz(pasta / f"x_S1_L001_R{lado}_001.fastq.gz", ["a"], f"/{lado}")
        (pasta / f"x_S1_L002_R{lado}_001.fastq").write_text(f"@b/{lado}\nACGT\n+\nIIII\n")
    amostra = amostras.procurar(pasta, juntar_lanes=True).amostras[0]
    (tmp_path / "saida").mkdir()
    with pytest.raises(ErroDeUso, match="misturam"):
        lote._juntar_lanes(amostra, tmp_path / "saida")
    assert not (tmp_path / "saida" / "lanes_juntadas").exists()


# ---------------------------------------------------------------- #12: caminho com espaço ou acento, avisado cedo

def _pasta_com_acento(tmp_path):
    pasta = tmp_path / "Área de Trabalho" / "Amostras João"
    pasta.mkdir(parents=True)
    exemplo = Path(__file__).resolve().parents[1] / "exemplos" / "pcv2_pequeno"
    for lado in ("R1", "R2"):
        shutil.copy(exemplo / f"{lado}.fq.gz", pasta / f"pcv2_{lado}.fq.gz")
    return pasta


def test_mensagem_do_caminho_recusado_e_simples_e_diz_o_que_fazer(tmp_path):
    from genein_builder import seguranca
    caminho = tmp_path / "Área de Trabalho" / "R1.fq.gz"
    with pytest.raises(ErroDeUso) as e:
        seguranca.caminho_megahit(caminho)
    msg = str(e.value)
    for jargao in ("ASCII", "metacaracter", "shell"):
        assert jargao not in msg
    assert "espaço" in msg and "'Á'" in msg and "MEGAHIT" in msg
    assert "mova" in msg.lower() and "renomeie" in msg.lower()
    assert seguranca.problema_megahit(tmp_path / "Area_de_Trabalho" / "R1.fq.gz") is None


def test_lote_listar_avisa_amostra_em_caminho_com_acento(tmp_path, capsys):
    from genein_builder import cli
    pasta = _pasta_com_acento(tmp_path)
    assert cli.main(["lote", "--pasta", str(pasta), "--listar"]) == 0
    saida = capsys.readouterr()
    texto = saida.out + saida.err
    assert "pcv2" in texto and "ATENÇÃO" in texto and "MEGAHIT" in texto and "renomeie" in texto.lower()


def test_lote_recusa_caminho_com_acento_antes_de_criar_a_saida(tmp_path, capsys):
    from genein_builder import cli
    pasta = _pasta_com_acento(tmp_path)
    assert cli.main(["lote", "--pasta", str(pasta), "-o", str(tmp_path / "lote")]) == 2
    assert "pcv2" in capsys.readouterr().err
    assert not (tmp_path / "lote").exists()


def test_lote_com_lanes_juntadas_aceita_pasta_com_acento(tmp_path):
    """Com --juntar-lanes, o MEGAHIT lê as cópias dentro da pasta do lote: a pasta de origem pode ter acento."""
    pasta = tmp_path / "Amostras João"
    pasta.mkdir()
    for lane in (1, 2):
        for lado in (1, 2):
            _fastq_gz(pasta / f"x_S1_L00{lane}_R{lado}_001.fastq.gz", [f"l{lane}"], f"/{lado}")
    busca = lote.planejar(pasta, tmp_path / "lote", juntar_lanes=True)
    assert [a.nome for a in busca.amostras] == ["x_S1"] and not busca.caminhos_recusados


# ---------------------------------------------------------------- #10: empacotamento com setuptools antigo e novo

RAIZ = Path(__file__).resolve().parents[1]
CHAVES_PEP621 = {"name", "version", "description", "readme", "requires-python", "license", "authors", "maintainers",
                 "keywords", "classifiers", "urls", "scripts", "gui-scripts", "entry-points", "dependencies",
                 "optional-dependencies", "dynamic"}


def test_pyproject_aceito_por_setuptools_anterior_ao_77():
    """`pip install --no-build-isolation` usa o setuptools da máquina (68.1.2 no Ubuntu 24.04): a licença SPDX em
    texto (`license = "MIT"`) e `project.license-files` (PEP 639) só existem a partir do setuptools 77."""
    import tomllib
    projeto = tomllib.loads((RAIZ / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert projeto["license"] == {"text": "MIT"}
    assert set(projeto) <= CHAVES_PEP621, f"chaves fora da PEP 621 original: {set(projeto) - CHAVES_PEP621}"


def _construir(alvo, destino):
    """Constrói o wheel ou o sdist com o setuptools deste Python (sem rede, sem isolamento) a partir de uma cópia."""
    import subprocess
    import sys
    fonte = destino / "fonte"
    shutil.copytree(RAIZ, fonte, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.egg-info", "build", "dist",
                                                                ".pytest_cache"))
    codigo = (f"import setuptools.build_meta as b; print(b.build_{alvo}({str(destino)!r}))")
    r = subprocess.run([sys.executable, "-c", codigo], cwd=fonte, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    return destino / r.stdout.strip().splitlines()[-1]


@pytest.mark.parametrize("alvo", ["wheel", "sdist"])
def test_pacote_leva_os_dados_embutidos_e_a_licenca(tmp_path, alvo):
    import tarfile
    import zipfile
    from genein_builder import __version__
    pacote = _construir(alvo, tmp_path)
    if alvo == "wheel":
        nomes = zipfile.ZipFile(pacote).namelist()
    else:
        nomes = [n.split("/", 1)[1] for n in tarfile.open(pacote).getnames() if "/" in n]
    dados = sorted(Path(n).name for n in nomes if "genein_builder/dados/" in n and n.endswith(".fna.gz"))
    assert dados == ["mito_NC_000845.1.fna.gz", "mito_NC_012920.1.fna.gz", "phix_GCF_000819615.1_genomic.fna.gz"]
    assert any(Path(n).name == "LICENSE" for n in nomes)
    assert f"-{__version__}" in pacote.name


# ---------------------------------------------------------------- #27: textos para quem começa

def test_ajuda_da_tela_e_do_conferir_em_linguagem_simples(capsys):
    from genein_builder import cli
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    ajuda = " ".join(capsys.readouterr().out.split())
    assert "uma pasta inteira" in ajuda and "ver o resultado" in ajuda      # a tela não é só `run` e `indice`
    assert "sai com 2" not in ajuda and "nas versões certas" in ajuda


def test_instalar_explica_pasta_com_acento_sem_pedir_o_impossivel(tmp_path):
    import os
    import subprocess
    dados = tmp_path / "Área de Trabalho"
    env = dict(os.environ, HOME=str(tmp_path), XDG_DATA_HOME=str(dados))
    r = subprocess.run(["bash", str(RAIZ / "instalar.sh"), "--sem-conda", "--sem-atalho"], capture_output=True,
                       text=True, env=env, stdin=subprocess.DEVNULL)
    assert r.returncode == 1 and not dados.exists()
    assert "acento" in r.stderr and "sudo mkdir -p /opt/genein" in r.stderr     # /opt precisa da senha: dito
    assert "XDG_DATA_HOME=/opt/genein ./instalar.sh --sem-conda" in r.stderr


# ---------------------------------------------------------------- #11: INSTALACAO.md pelo caminho simples

def test_instalacao_para_iniciantes_segue_o_instalar_sh_e_a_versao_atual():
    import subprocess
    from genein_builder import __version__
    texto = (RAIZ / "INSTALACAO.md").read_text(encoding="utf-8")
    assert "./instalar.sh" in texto and "Gene-In Builder.bat" in texto
    assert texto.index("./instalar.sh") < texto.index("conda activate")       # conda à mão só como alternativa
    assert f"--branch genein-builder-{__version__}" in texto and f"`genein-builder {__version__}`" in texto
    ajuda = subprocess.run(["bash", str(RAIZ / "instalar.sh"), "--help"], capture_output=True, text=True).stdout
    for opcao in ("--conda",):
        assert opcao in texto and opcao in ajuda
    assert "Gene-In Builder.bat" in (RAIZ / "instalar.sh").read_text()


# ================================================================ rodada 2 (caçada adversarial de 10/12/2026)
# ---------------------------------------------------------------- C1: nome no PAF como o minimap2 lê

def test_nome_paf_separa_so_em_espaco_ascii_como_o_minimap2():
    assert mascara.nome_paf("chr1 x desc") == "chr1 x"          # NBSP fica no nome (minimap2 2.28)
    assert mascara.nome_paf("chr2\tdesc") == "chr2" and mascara.nome_paf("chr3\x0bfoo") == "chr3"
    assert mascara.nome_paf("") == ""


def test_registros_nao_tiram_espaco_unicode_do_cabecalho(tmp_path):
    fa = tmp_path / "r.fa"
    fa.write_text("> chr1 x\nACGT\n", encoding="utf-8")
    assert [mascara.nome_paf(c) for c, _ in mascara.registros(fa)] == [" chr1"]


@pytest.mark.skipif(not shutil.which("minimap2"), reason="minimap2 ausente do PATH")
def test_mascara_real_com_nbsp_no_cabecalho_preserva_o_fago(tmp_path):
    rng = random.Random(29)
    aleatoria = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    fago = aleatoria(2000)
    (tmp_path / "b.fna").write_text(f">bact cepa 1\n{aleatoria(4000) + fago + aleatoria(4000)}\n", encoding="utf-8")
    (tmp_path / "v.fna").write_text(f">fago\n{fago}\n")
    _, feita = mascara.mascarar(shutil.which("minimap2"), tmp_path / "b.fna", [tmp_path / "v.fna"], tmp_path / "m",
                                tmp_path / "m.log")
    assert feita["bases_mascaradas"] >= 1900


def test_indice_avisa_quando_preservar_nao_mascarou_nada(capsys, tmp_path):
    from genein_builder import cli
    feita = dict(bases_mascaradas=0, bases_total=12500, rodadas=1, convergiu=True)
    cli._relatar_indice([], feita, 1, False, tmp_path)
    err = capsys.readouterr().err
    assert "AVISO" in err and "nenhuma base" in err and "--preservar" in err


# ---------------------------------------------------------------- C2: gzip corrompido vira recusa em português

def _gzip_corrompido(caminho, offset, lado=1, n=3000):
    rng = random.Random(1)
    with gzip.open(caminho, "wt") as fh:
        for i in range(n):
            fh.write(f"@r{i}/{lado}\n{''.join(rng.choice('ACGT') for _ in range(100))}\n+\n{'I' * 100}\n")
    if offset is not None:
        dados = bytearray(caminho.read_bytes())
        dados[offset] ^= 0xFF
        caminho.write_bytes(bytes(dados))
    return caminho


@pytest.mark.parametrize("offset", [30, 200])
def test_run_com_gzip_corrompido_recusa_sem_traceback(tmp_path, capsys, offset):
    from genein_builder import cli
    r1 = _gzip_corrompido(tmp_path / "R1.fq.gz", offset)
    r2 = _gzip_corrompido(tmp_path / "R2.fq.gz", None, lado=2)
    assert cli.main(["run", "-1", str(r1), "-2", str(r2), "-o", str(tmp_path / "saida")]) == 2
    err = capsys.readouterr().err
    assert "corrompido" in err and "Traceback" not in err and "zlib" not in err
    assert not (tmp_path / "saida").exists()


def test_indice_com_fasta_gzip_corrompido_recusa_sem_traceback(tmp_path, capsys):
    from genein_builder import cli
    fa = tmp_path / "g.fa.gz"
    rng = random.Random(2)
    with gzip.open(fa, "wt") as fh:
        for i in range(20):
            fh.write(f">s{i}\n{''.join(rng.choice('ACGT') for _ in range(3000))}\n")
    dados = bytearray(fa.read_bytes())
    dados[300] ^= 0xFF
    fa.write_bytes(bytes(dados))
    assert cli.main(["indice", "--fasta", str(fa), "-o", str(tmp_path / "idx")]) == 2
    err = capsys.readouterr().err
    assert "corrompido" in err and "zlib" not in err and not (tmp_path / "idx").exists()


def test_preservar_com_gzip_corrompido_recusa_antes_de_criar_a_pasta(tmp_path):
    bact = tmp_path / "b.fna"
    bact.write_text(f">chr\n{'ACGT' * 100}\n")
    virus = tmp_path / "v.fna.gz"
    rng = random.Random(4)
    with gzip.open(virus, "wt") as fh:
        fh.write(f">fago\n{''.join(rng.choice('ACGT') for _ in range(60000))}\n")
    dados = bytearray(virus.read_bytes())
    dados[300] ^= 0xFF
    virus.write_bytes(bytes(dados))
    with pytest.raises(ErroDeUso, match="corrompido"):
        indice.construir("minimap2", bact, tmp_path / "idx", preservar=[virus])
    assert not (tmp_path / "idx").exists()


# ---------------------------------------------------------------- C3: dizer se o problema é o arquivo ou a pasta

def test_espaco_no_nome_do_arquivo_manda_renomear_o_arquivo_e_cita_todos(tmp_path, capsys):
    from genein_builder import cli
    pasta = tmp_path / "corrida"
    pasta.mkdir()
    for lado in (1, 2):
        _fastq_gz(pasta / f"Amostra 1_S1_L001_R{lado}_001.fastq.gz", ["a"], f"/{lado}")
    assert cli.main(["lote", "--pasta", str(pasta), "--listar"]) == 0
    texto = " ".join(capsys.readouterr().out.split())
    assert "renomeie o arquivo" in texto.lower()
    assert "Amostra 1_S1_L001_R1_001.fastq.gz" in texto and "Amostra 1_S1_L001_R2_001.fastq.gz" in texto
    assert "Mova" not in texto                         # mover para outra pasta não resolve


def test_pasta_e_arquivo_com_problema_citam_os_dois(tmp_path):
    from genein_builder import seguranca
    pasta = tmp_path / "Amostras João"
    pasta.mkdir()
    arquivo = pasta / "R 1.fq"
    arquivo.write_text("")
    msg = seguranca.problema_megahit(arquivo)
    assert str(pasta) in msg and "R 1.fq" in msg and "Mova" in msg and "renomeie o arquivo" in msg.lower()


# ---------------------------------------------------------------- C4: R1 e R2 com o mesmo conteúdo

def test_r1_e_r2_com_o_mesmo_conteudo_sao_recusados_antes_da_saida(tmp_path, capsys):
    from genein_builder import cli
    r1 = _fastq_gz(tmp_path / "A_R1.fq.gz", ["a", "b", "c"], "")
    shutil.copy(r1, tmp_path / "copia_R2.fq.gz")
    assert cli.main(["run", "-1", str(r1), "-2", str(tmp_path / "copia_R2.fq.gz"), "-o", str(tmp_path / "s")]) == 2
    err = capsys.readouterr().err
    assert "FASTQ duplicado" in err and "copia_R2.fq.gz" in err and not (tmp_path / "s").exists()


def test_r1_e_r2_iguais_so_em_parte_sao_aceitos(tmp_path):
    from genein_builder import entradas
    r1 = _fastq_gz(tmp_path / "R1.fq.gz", ["a", "b"], "")
    with gzip.open(tmp_path / "R2.fq.gz", "wt") as fh:
        fh.write("@a\nACGTACGTAC\n+\nIIIIIIIIII\n@b\nTTTTACGTAC\n+\nIIIIIIIIII\n")
    assert entradas.contar_pares(r1, tmp_path / "R2.fq.gz", tmp_path) == 2


# ---------------------------------------------------------------- C5: linhas em branco no fim e BOM

def _fastq_texto(caminho, nomes, sufixo, fim=""):
    caminho.write_text("".join(f"@{n}{sufixo}\nACGTACGTAC\n+\nIIIIIIIIII\n" for n in nomes) + fim)
    return caminho


@pytest.mark.parametrize("fim", ["\n", "\n\n", "\r\n", "\n\n\n\n\n"])
def test_linhas_em_branco_no_fim_sao_toleradas_sem_mudar_a_contagem(tmp_path, fim):
    from genein_builder import entradas
    r1 = _fastq_texto(tmp_path / "R1.fq", ["a", "b", "c"], "/1", fim)
    r2 = _fastq_texto(tmp_path / "R2.fq", ["a", "b", "c"], "/2")
    assert entradas.contar_pares(r1, r2, tmp_path) == 3
    with fastq.abrir(r1) as fh:
        assert len(list(fastq.registros(fh))) == 3


def test_linha_em_branco_no_meio_e_explicada(tmp_path):
    from genein_builder.erros import ErroDeExecucao
    r1 = tmp_path / "R1.fq"
    r1.write_text("@a/1\nACGT\n+\nIIII\n\n@b/1\nACGT\n+\nIIII\n")
    with fastq.abrir(r1) as fh, pytest.raises(ErroDeExecucao, match="linha em branco"):
        list(fastq.registros(fh, str(r1)))


def test_bom_no_comeco_do_fastq_e_citado(tmp_path, capsys):
    from genein_builder import cli
    r1 = tmp_path / "R1.fq"
    r1.write_text("﻿@a/1\nACGT\n+\nIIII\n", encoding="utf-8")
    r2 = _fastq_texto(tmp_path / "R2.fq", ["a"], "/2")
    assert cli.main(["run", "-1", str(r1), "-2", str(r2), "-o", str(tmp_path / "s")]) == 2
    err = capsys.readouterr().err
    assert "BOM" in err and "sem BOM" in err


def test_comprimento_medio_ignora_linhas_em_branco_no_fim(tmp_path):
    from genein_builder import memoria
    r1 = _fastq_texto(tmp_path / "R1.fq", ["a"], "/1", "\n\n\n")
    assert memoria.comprimento_medio(r1) == 10


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")), reason="minimap2/MEGAHIT fora do PATH")
@pytest.mark.parametrize("phix", [True, False])
def test_pcv2_com_linhas_em_branco_no_fim_da_o_mesmo_resultado(tmp_path, phix):
    from genein_builder import cli
    import json
    exemplo = RAIZ / "exemplos" / "pcv2_pequeno"
    for lado in ("R1", "R2"):
        with gzip.open(exemplo / f"{lado}.fq.gz", "rt") as fh:
            (tmp_path / f"{lado}.fq").write_text(fh.read() + "\n\n")
    argv = ["run", "-1", str(tmp_path / "R1.fq"), "-2", str(tmp_path / "R2.fq"), "-o", str(tmp_path / "s")]
    assert cli.main(argv + ([] if phix else ["--sem-phix"])) == 0
    r = json.loads((tmp_path / "s" / "resumo.json").read_text())
    assert (r["contigs"]["total"], r["fragmentos"]["curtos_50_199"], r["leituras"]["pares_entrada"]) == (14, 10, 59)


def test_bloco_em_branco_seguido_de_leitura_e_erro_com_o_arquivo(tmp_path):
    from genein_builder.erros import ErroDeExecucao
    r1 = tmp_path / "R1.fq"
    r1.write_text("@a/1\nACGT\n+\nIIII\n\n\n\n\n\n@b/1\nACGT\n+\nIIII\n")
    with fastq.abrir(r1) as fh, pytest.raises(ErroDeExecucao, match=r"R1\.fq, registro 2: linha em branco"):
        list(fastq.registros(fh, str(r1)))


# ---------------------------------------------------------------- C13 e B-N7: INSTALACAO.md e instalar.sh com conda

def test_instalacao_cria_a_pasta_antes_de_copiar_e_fala_das_aspas():
    texto = (RAIZ / "INSTALACAO.md").read_text(encoding="utf-8")
    assert texto.index("mkdir -p ~/amostras") < texto.index("cp /mnt/c/")
    assert "aspas" in texto and '"/mnt/c/Users/' in texto


@pytest.mark.parametrize("gerente", ["conda", "mamba"])
def test_instalar_com_conda_recusa_ambiente_em_caminho_com_acento(tmp_path, gerente):
    import os
    import subprocess
    falsos = tmp_path / "bin"
    falsos.mkdir()
    prefixo = tmp_path / "Área" / "envs" / "genein-builder"
    # O instalador procura mamba antes de conda. Nenhum gerenciador do runner deve ser executado.
    for util in ("bash", "dirname", "uname", "mkdir", "mktemp", "rm", "sed", "head", "grep", "cut", "tr", "id"):
        (falsos / util).symlink_to(shutil.which(util))
    (falsos / gerente).write_text(f'#!/usr/bin/env bash\n[[ "$*" == *"python -c"* ]] && echo "{prefixo}"\nexit 0\n')
    (falsos / gerente).chmod(0o755)
    env = dict(HOME=str(tmp_path / "casa"), PATH=str(falsos), LANG="C.UTF-8")
    r = subprocess.run(["bash", str(RAIZ / "instalar.sh"), "--conda", "--sem-atalho"], capture_output=True, text=True,
                       env=env, stdin=subprocess.DEVNULL)
    assert r.returncode == 1 and "acento" in r.stderr and str(prefixo) in r.stderr
    assert not (tmp_path / "casa" / ".local" / "bin" / "genein-builder").exists()


# ---------------------------------------------------------------- rodada cega: clone no Windows usado no WSL

def test_scripts_shell_ficam_com_fim_de_linha_lf_em_qualquer_clone():
    regras = [linha.split() for linha in (RAIZ / ".gitattributes").read_text(encoding="utf-8").splitlines()
              if linha.strip() and not linha.startswith("#")]
    assert ["*.sh", "text", "eol=lf"] in regras


def test_documentos_e_scripts_sem_bom_utf8():
    com_bom = [str(p.relative_to(RAIZ)) for padrao in ("*.md", "*.sh", "*.toml", "*.yml")
               for p in RAIZ.rglob(padrao)
               if ".git" not in p.parts and p.read_bytes().startswith(b"\xef\xbb\xbf")]
    assert com_bom == []
