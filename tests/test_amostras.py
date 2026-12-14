"""Achar amostras numa pasta e o comando `lote`."""
import gzip
import shutil
from pathlib import Path

import pytest

from genein_builder import amostras, cli, lote
from genein_builder.erros import ErroDeUso

EXEMPLO = Path(__file__).resolve().parents[1] / "exemplos" / "pcv2_pequeno"


def tocar(pasta, *nomes):
    for nome in nomes:
        (pasta / nome).parent.mkdir(parents=True, exist_ok=True)
        (pasta / nome).write_text("")


@pytest.mark.parametrize("arquivo, outro", [
    ("x_S1_L001_R1_001.fastq.gz", "x_S1_L001_R2_001.fastq.gz"), ("x_R1.fq", "x_R2.fq"), ("x.R2.fq", "x.R1.fq"),
    ("x_R1_1.fq.gz", "x_R2_1.fq.gz"), ("read1.fq.gz", "read2.fq.gz"), ("x_1.fastq", "x_2.fastq"),
    ("R1.fq.gz", "R2.fq.gz")])
def test_parceiro(arquivo, outro):
    assert amostras.parceiro(Path("/p") / arquivo) == Path("/p") / outro


def test_sem_marca_ou_sem_extensao_nao_tem_parceiro():
    assert amostras.parceiro("/p/leituras.fq") is None
    assert amostras.parceiro("/p/x_R1.txt") is None


def test_procura_pares_ignora_undetermined_minion_e_soltos(tmp_path):
    tocar(tmp_path, "a_R1.fq.gz", "a_R2.fq.gz", "sub/b_S2_L001_R1_001.fastq.gz", "sub/b_S2_L001_R2_001.fastq.gz",
          "Undetermined_S0_L001_R1_001.fastq.gz", "Undetermined_S0_L001_R2_001.fastq.gz", "solto_R1.fq",
          "fastq_pass/barcode01/x.fastq.gz", "notas.txt", ".oculto/c_R1.fq", ".oculto/c_R2.fq")
    busca = amostras.procurar(tmp_path)
    assert [(a.nome, a.r1[0].name, a.r2[0].name) for a in busca.amostras] == [
        ("a", "a_R1.fq.gz", "a_R2.fq.gz"), ("b_S2", "b_S2_L001_R1_001.fastq.gz", "b_S2_L001_R2_001.fastq.gz")]
    assert len(busca.ignorados) == 2 and [p.name for p in busca.sem_par] == ["solto_R1.fq"]
    texto = " ".join(busca.avisos)
    assert "MinION" in texto and "Undetermined" in texto and "solto_R1.fq" in texto


def test_lanes_separadas_ou_juntas_e_nomes_do_samplesheet(tmp_path):
    tocar(tmp_path, *(f"fezes-suino-01_S1_{lane}_{lado}_001.fastq.gz" for lane in ("L001", "L002")
                      for lado in ("R1", "R2")))
    (tmp_path / "SampleSheet.csv").write_text("[Header]\nIEMFileVersion,4\n[Data]\nSample_ID,Sample_Name,index\n"
                                              "S01,fezes suino 01,ACGT\n", encoding="utf-8")
    separadas = amostras.procurar(tmp_path)
    assert separadas.lanes_separadas and [a.nome for a in separadas.amostras] == ["fezes_suino_01_L001",
                                                                                  "fezes_suino_01_L002"]
    juntas = amostras.procurar(tmp_path, juntar_lanes=True)
    assert [(a.nome, a.lanes, len(a.r1)) for a in juntas.amostras] == [("fezes_suino_01", ["001", "002"], 2)]


def test_planilha_que_nao_casa_com_o_prefixo_nao_rotula_a_amostra(tmp_path):
    """A planilha fora de ordem (ou de outra corrida) daria o nome do paciente errado: vale o arquivo, com aviso."""
    tocar(tmp_path, "pacA_S1_L001_R1_001.fastq.gz", "pacA_S1_L001_R2_001.fastq.gz",
          "pacB_S2_L001_R1_001.fastq.gz", "pacB_S2_L001_R2_001.fastq.gz")
    (tmp_path / "SampleSheet.csv").write_text("[Data]\nSample_ID,Sample_Name\npacB,Paciente B\npacA,Paciente A\n")
    busca = amostras.procurar(tmp_path)
    assert [a.nome for a in busca.amostras] == ["pacA_S1", "pacB_S2"]
    assert all(a.avisos and "o nome veio do arquivo" in a.avisos[0] for a in busca.amostras)
    (tmp_path / "SampleSheet.csv").write_text("[Data]\nSample_ID,Sample_Name\npacA,Paciente Á\npacB,Paciente B\n")
    busca = amostras.procurar(tmp_path)
    assert [a.nome for a in busca.amostras] == ["Paciente_A", "Paciente_B"] and not any(a.avisos for a in busca.amostras)


def test_planilha_da_pasta_de_cima_nao_e_usada(tmp_path):
    tocar(tmp_path, "corrida/x_S1_L001_R1_001.fastq.gz", "corrida/x_S1_L001_R2_001.fastq.gz")
    (tmp_path / "SampleSheet.csv").write_text("[Data]\nSample_ID,Sample_Name\nx,Outro paciente\n")
    busca = amostras.procurar(tmp_path / "corrida")
    assert [a.nome for a in busca.amostras] == ["x_S1"] and "não foi usado" in " ".join(busca.avisos)


def test_planilha_utf16_binaria_e_id_repetido(tmp_path):
    tocar(tmp_path, "x_S1_L001_R1_001.fastq.gz", "x_S1_L001_R2_001.fastq.gz")
    planilha = tmp_path / "SampleSheet.csv"
    planilha.write_text("[Data]\nSample_ID,Sample_Name\nx,São Paulo 1\nx,Outro\n", encoding="utf-16")
    busca = amostras.procurar(tmp_path)
    assert [a.nome for a in busca.amostras] == ["Sao_Paulo_1"] and "dois Sample_Name" in " ".join(busca.avisos)
    planilha.write_bytes(b"\x00\x01binario\x00")
    busca = amostras.procurar(tmp_path)
    assert [a.nome for a in busca.amostras] == ["x_S1"] and "não é texto" in " ".join(busca.avisos)


def test_saida_do_builder_dentro_da_pasta_nao_vira_amostra(tmp_path):
    tocar(tmp_path, "a_R1.fq", "a_R2.fq", "saida/a/nao_montadas_R1.fq.gz", "saida/a/nao_montadas_R2.fq.gz",
          "saida/a/manifesto_execucao.json", "saida/lote.tsv")
    assert [a.nome for a in amostras.procurar(tmp_path).amostras] == ["a"]


def test_aviso_relativo_do_lote_so_com_cinco_amostras():
    linhas = [dict(amostra=f"s{i}", pares_entrada=1000, pares_removidos=r)
              for i, r in enumerate([500, 510, 490, 505, 495])]
    assert lote.avisar_fora_do_lote(linhas[:3] + [dict(amostra="x", pares_entrada=1000, pares_removidos=990)]) == []
    linhas.append(dict(amostra="fora", pares_entrada=1000, pares_removidos=990))
    avisos = lote.avisar_fora_do_lote(linhas)
    assert len(avisos) == 1 and avisos[0].startswith("fora: o filtro removeu 990/1000 (99,0%)")
    assert "3 MAD" in linhas[-1]["avisos"] and "não calibrada" in linhas[-1]["avisos"]
    iguais = [dict(amostra=f"s{i}", pares_entrada=10, pares_removidos=5) for i in range(5)]
    assert lote.avisar_fora_do_lote(iguais + [dict(amostra="y", pares_entrada=10, pares_removidos=9)]) == []


def test_nomes_repetidos_ganham_sufixo(tmp_path):
    tocar(tmp_path, "p1/a_R1.fq", "p1/a_R2.fq", "p2/a_R1.fq", "p2/a_R2.fq")
    assert [a.nome for a in amostras.procurar(tmp_path).amostras] == ["a", "a_2"]


def test_lote_recusa_antes_de_criar(tmp_path, capsys):
    tocar(tmp_path, "in/a_R1.fq", "in/a_R2.fq")
    assert cli.main(["lote", "--pasta", str(tmp_path / "in")]) == 2
    assert "falta -o" in capsys.readouterr().err
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "-o", str(tmp_path / "s"), "--amostras", "zz"]) == 2
    assert "zz" in capsys.readouterr().err
    assert cli.main(["lote", "--pasta", str(tmp_path / "vazia"), "-o", str(tmp_path / "s")]) == 2
    assert not (tmp_path / "s").exists()
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "--listar"]) == 0
    assert "a: a_R1.fq + a_R2.fq" in capsys.readouterr().out


def test_lote_segue_depois_de_uma_amostra_recusada(tmp_path, monkeypatch, capsys):
    tocar(tmp_path, "in/a_R1.fq", "in/a_R2.fq", "in/b_R1.fq", "in/b_R2.fq")
    monkeypatch.setattr(lote.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    chamadas = []

    def executar(r1, r2, saida, hospedeiro, contaminantes, threads, minimap2, megahit, comando, ignorar, *resto):
        chamadas.append(comando)
        if "a_R1" in r1:
            raise ErroDeUso("disco insuficiente")
        leituras = dict(pares_entrada=10, pares_filtrados=6, pares_nao_montados=1)
        return dict(status="ok", leituras=leituras, contigs=dict(total=2), fragmentos=dict(curtos_50_199=3))

    monkeypatch.setattr(lote.pipeline, "executar", executar)
    saida = tmp_path / "s"
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "-o", str(saida), "--hospedeiro", "idx", "-t", "2"]) == 1
    linhas = [l.split("\t") for l in (saida / "lote.tsv").read_text().splitlines()]
    assert [l[:8] for l in linhas[1:]] == [["a", "recusada", "", "", "", "", "", ""],
                                           ["b", "concluida", "ok", "10", "4", "2", "3", "1"]]
    assert chamadas[1].endswith(f"-o {saida / 'b'} --hospedeiro idx -t 2")
    assert "1/2 amostras terminaram" in capsys.readouterr().out


def test_sem_planilha_o_numero_s_fica_no_nome(tmp_path):
    tocar(tmp_path, *(f"porco_{s}_L001_{lado}_001.fastq.gz" for s in ("S1", "S2") for lado in ("R1", "R2")))
    assert [a.nome for a in amostras.procurar(tmp_path).amostras] == ["porco_S1", "porco_S2"]


def test_tudo_removido_pelo_filtro_diz_qual_indice():
    le = dict(pares_entrada=59, pares_filtrados=0, filtro=[dict(motivo="hospedeiro", indices=["/i/pcv2"],
                                                                 pares_removidos=59)])
    texto = lote.resumo.explicar_sem_registros(le)
    assert "removeu todos os 59 pares" in texto and "hospedeiro [/i/pcv2]: 59/59 (100,0%)" in texto


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")), reason="minimap2/MEGAHIT fora do PATH")
def test_lote_real_com_lanes_juntas_da_o_mesmo_que_o_arquivo_inteiro(tmp_path):
    entrada = tmp_path / "corrida"
    entrada.mkdir()
    for lado in ("R1", "R2"):
        linhas = gzip.open(EXEMPLO / f"{lado}.fq.gz", "rt").read().splitlines(keepends=True)
        for lane, pedaco in (("L001", linhas[:120]), ("L002", linhas[120:])):
            with gzip.open(entrada / f"pcv2_S1_{lane}_{lado}_001.fastq.gz", "wt") as fh:
                fh.writelines(pedaco)
    saida = tmp_path / "lote"
    assert cli.main(["lote", "--pasta", str(entrada), "-o", str(saida), "--juntar-lanes"]) == 0
    resumo = (saida / "pcv2_S1" / "RESUMO.txt").read_text(encoding="utf-8")
    assert "STATUS: ok" in resumo
    assert (saida / "lote.tsv").read_text().splitlines()[1].split("\t")[:8] == [
        "pcv2_S1", "concluida", "ok", "59", "0", "14", "10", "0"]


def test_lote_marca_falhou_quando_o_filtro_remove_tudo_e_repassa_as_opcoes_novas(tmp_path, monkeypatch, capsys):
    tocar(tmp_path, "in/a_R1.fq", "in/a_R2.fq")
    monkeypatch.setattr(lote.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    vistos = []

    def executar(*a):
        vistos.append(a)
        raise lote.ErroDeExecucao("STATUS falhou: o filtro removeu todos os 10 pares")

    monkeypatch.setattr(lote.pipeline, "executar", executar)
    saida = tmp_path / "s"
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "-o", str(saida), "--sem-phix",
                     "--controle-negativo", "agua", "--remocao-esperada", "80,99"]) == 1
    linha = (saida / "lote.tsv").read_text().splitlines()[1].split("\t")
    assert linha[:2] == ["a", "falhou"] and "removeu todos os 10 pares" in linha[-1]
    assert vistos[0][10:] == (False, "agua", (80.0, 99.0))
    assert vistos[0][8].endswith("--sem-phix --controle-negativo agua --remocao-esperada 80,99 -t 1")
