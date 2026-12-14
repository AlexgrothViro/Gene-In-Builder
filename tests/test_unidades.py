"""Testes unitários do pacote genein_builder (sem ferramentas externas) e contrato via GENEIN_DIR."""
import gzip
import io
import json
import os
import struct
import sys
import threading
from pathlib import Path

import pytest

from genein_builder import (cli, disco, entradas, fastq, ferramentas, filtro, indice, mascara, memoria, montagem, pipeline,
                            resumo)
from genein_builder.erros import ErroDeExecucao, ErroDeUso

MMI_SR = b"MMI\x02" + struct.pack("<2I", 11, 21)     # começo de um índice do minimap2 feito com `-x sr`


def escrever_fastq(caminho, nomes, sufixo="", seq="ACGT", qual="IIII"):
    texto = "".join(f"@{n}{sufixo}\n{seq}\n+\n{qual}\n" for n in nomes)
    caminho.write_text(texto)
    return caminho


def paf(*nomes, qlen=100, qstart=0, qend=80, matches=80, blen=80, mapq=60, tags=None):
    extra = f"\t{tags}" if tags else ""
    return [f"{n}\t{qlen}\t{qstart}\t{qend}\t+\talvo\t1000\t0\t{qend}\t{matches}\t{blen}\t{mapq}{extra}\n" for n in nomes]


def escrever_fastq_illumina(caminho, nomes, mate, seq="ACGT", qual="IIII"):
    texto = "".join(f"@{n} {mate}:N:0:ATCACG\n{seq}\n+\n{qual}\n" for n in nomes)
    caminho.write_text(texto)
    return caminho


def rodar_separar_illumina(tmp_path, nomes, pafs, seq="ACGT", qual="IIII"):
    r1 = escrever_fastq_illumina(tmp_path / "r1.fq", nomes, "1", seq=seq, qual=qual)
    r2 = escrever_fastq_illumina(tmp_path / "r2.fq", nomes, "2", seq=seq, qual=qual)
    s1, s2 = io.StringIO(), io.StringIO()
    contagem = filtro.separar(r1, r2, pafs, s1, s2)
    return contagem, s1.getvalue()


def rodar_separar(tmp_path, nomes, pafs, exigir=any, nomes2=None, ponta_a_ponta=False, seq="ACGT", qual="IIII"):
    r1 = escrever_fastq(tmp_path / "r1.fq", nomes, "/1", seq=seq, qual=qual)
    r2 = escrever_fastq(tmp_path / "r2.fq", nomes2 or nomes, "/2", seq=seq, qual=qual)
    s1, s2 = io.StringIO(), io.StringIO()
    contagem = filtro.separar(r1, r2, pafs, s1, s2, exigir=exigir, ponta_a_ponta=ponta_a_ponta)
    return contagem, s1.getvalue()


def executavel(tmp_path, nome, saida):
    exe = tmp_path / nome
    exe.write_text(f"#!/bin/sh\necho '{saida}'\n")
    os.chmod(exe, 0o755)
    return exe


# 1-2 fastq (incluindo minúsculas, IUPAC e validação completa em fluxo)
@pytest.mark.parametrize("texto", ["@a/1 x", "a/2", "@a 1:N:0", "@a 2:N:0", "@a 1:N:18:ATCACG"])
def test_nome_par(texto):
    assert fastq.nome_par(texto) == "a"


def test_registros_truncado():
    with pytest.raises(ErroDeExecucao):
        list(fastq.registros(io.StringIO("@a\nACGT\n+\n")))


@pytest.mark.parametrize("seq,qual", [
    ("acgtn", "IIIII"),
    ("ACGTRYSWKMBDHVN", "I" * 15),
])
def test_registros_aceita_minusculas_e_iupac_sem_alterar(seq, qual):
    recs = list(fastq.registros(io.StringIO(f"@ok\n{seq}\n+\n{qual}\n")))
    assert recs[0][1].rstrip("\n") == seq


@pytest.mark.parametrize("bloco", [
    "sem_arroba\nACGT\n+\nIIII\n",
    "@\nACGT\n+\nIIII\n",
    "@a\n\n+\n\n",
    "@a\nACGT\n-\nIIII\n",
    "@a\nACGT\n+outro\nIIII\n",
    "@a\nACGT1\n+\nIIIII\n",
    "@a\nAC GT\n+\nIIIII\n",
    "@a\nACGT*\n+\nIIIII\n",
    "@a\nACGTÃ\n+\nIIIII\n",
    "@a\nACGT\n+\nIII\n",
    "@a\nACGT\n+\nIII\x1f\n",
])
def test_registros_invalidos_em_fluxo(bloco):
    with pytest.raises(ErroDeExecucao):
        list(fastq.registros(io.StringIO("@ok\nACGT\n+\nIIII\n" + bloco)))


# 3-6 filtro e regra ponta a ponta (com suporte a minúsculas e IUPAC)
def test_separar_um_paf(tmp_path):
    linhas = paf("b/1", "b/2")
    contagem, saida = rodar_separar(tmp_path, ["a", "b", "c"], [linhas])
    assert contagem == (3, 1)
    assert "@a/1" in saida and "@c/1" in saida and "@b/1" not in saida


def test_separar_hospedeiro_repetitivo_mapq0_e_preserva_homologia_viral(tmp_path):
    linhas = [
        *paf("a/1", qlen=100, qstart=0, qend=45, matches=45, blen=45, mapq=60),   # motivo curto (45% < 60%): preserva
        *paf("b/1", qlen=100, qstart=0, qend=80, matches=67, blen=80, mapq=48),   # homologia 83.75% (< 90%): preserva
        *paf("c/1", qlen=100, qstart=0, qend=65, matches=60, blen=65, mapq=0),    # cov 65% (< 70%) sem MAPQ>=20: preserva
        *paf("d/1", qlen=100, qstart=0, qend=75, matches=72, blen=75, mapq=0),    # hospedeiro repetitivo (MAPQ=0, cov=75%, id=96%): remove
        *paf("e/1", qlen=100, qstart=0, qend=60, matches=54, blen=60, mapq=25),   # auxiliar numa ponta só: preserva (C3)
        *paf("f/1", qlen=100, qstart=0, qend=60, matches=54, blen=60, mapq=25),   # auxiliar nas duas pontas: remove
        *paf("f/2", qlen=100, qstart=0, qend=60, matches=54, blen=60, mapq=25),
    ]
    contagem, saida = rodar_separar(tmp_path, ["a", "b", "c", "d", "e", "f"], [linhas])
    assert contagem == (6, 2)
    assert "@a/1" in saida and "@b/1" in saida and "@c/1" in saida and "@e/1" in saida
    assert "@d/1" not in saida and "@f/1" not in saida


def test_separar_preserva_minusculas_e_iupac(tmp_path):
    contagem, saida = rodar_separar(tmp_path, ["a", "b"], [], seq="acgtRY", qual="IIIIII")
    assert contagem == (2, 0)
    assert "\nacgtRY\n" in saida


def test_separar_dois_pafs_all(tmp_path):
    contagem, saida = rodar_separar(tmp_path, ["a", "b", "c"], [paf("a/1", "b/1"), paf("a/1")], exigir=all)
    assert contagem == (3, 1)
    assert "@b/1" in saida and "@c/1" in saida and "@a/1" not in saida


def test_separar_ponta_a_ponta(tmp_path):
    paf_r1 = [
        *paf("a/1", qlen=100, qstart=0, qend=100, matches=100, blen=100),
        *paf("b/1", qlen=100, qstart=0, qend=90, matches=90, blen=90),
        *paf("c/1", qlen=100, qstart=0, qend=99, matches=93, blen=99),
    ]
    paf_r2 = [
        *paf("a/2", qlen=100, qstart=0, qend=98, matches=95, blen=98),
        *paf("b/2", qlen=100, qstart=0, qend=100, matches=100, blen=100),
        *paf("c/2", qlen=100, qstart=0, qend=100, matches=100, blen=100),
    ]
    contagem, saida = rodar_separar(tmp_path, ["a", "b", "c"], [paf_r1, paf_r2], exigir=all, ponta_a_ponta=True)
    assert contagem == (3, 1)
    assert "@a/1" not in saida and "@b/1" in saida and "@c/1" in saida


def test_comando_mapear_sempre_passa_c():
    assert filtro.comando_mapear("minimap2", "alvo.fa", ["r1.fq"], 2) == \
        ["minimap2", "-x", "sr", "-c", "-t", "2", "alvo.fa", "r1.fq"]


def test_separar_sem_pafs(tmp_path):
    assert rodar_separar(tmp_path, ["a", "b"], [])[0] == (2, 0)


@pytest.mark.parametrize("linhas", [paf("z/1"), paf("c/1", "b/1")])
def test_separar_paf_fora_de_ordem(tmp_path, linhas):
    with pytest.raises(ErroDeExecucao):
        rodar_separar(tmp_path, ["a", "b", "c"], [linhas])


@pytest.mark.parametrize("n1,n2", [(["a", "b"], ["a"]), (["a"], ["a", "b"])])
def test_separar_numeros_diferentes(tmp_path, n1, n2):
    r1 = escrever_fastq(tmp_path / "r1.fq", n1, "/1")
    r2 = escrever_fastq(tmp_path / "r2.fq", n2, "/2")
    with pytest.raises(ErroDeExecucao):
        filtro.separar(r1, r2, [], io.StringIO(), io.StringIO())


def test_separar_nomes_diferentes(tmp_path):
    with pytest.raises(ErroDeExecucao):
        rodar_separar(tmp_path, ["a", "b"], [], nomes2=["a", "x"])


# 7-10 entradas
def test_conferir_fastq_ausente(tmp_path):
    with pytest.raises(ErroDeUso):
        entradas.conferir_fastq(tmp_path / "nao_existe.fq")


def test_conferir_fastq_vazio(tmp_path):
    p = tmp_path / "v.fq"
    p.write_text("")
    with pytest.raises(ErroDeUso):
        entradas.conferir_fastq(p)


def test_conferir_fastq_nao_fastq(tmp_path):
    p = tmp_path / "x.fq"
    p.write_text(">seq\nACGT\nAC\nGT\n")
    with pytest.raises(ErroDeUso):
        entradas.conferir_fastq(p)


def test_conferir_fastq_gz_valido(tmp_path):
    p = tmp_path / "r.fq.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("@par1/1\nacgtR\n+\nIIIII\n")
    assert entradas.conferir_fastq(p) == "par1"


def test_conferir_pares_mesmo_arquivo(tmp_path):
    p = escrever_fastq(tmp_path / "r.fq", ["a"])
    with pytest.raises(ErroDeUso):
        entradas.conferir_pares(p, p)


def test_conferir_pares_nomes_diferentes(tmp_path):
    r1 = escrever_fastq(tmp_path / "r1.fq", ["a"])
    r2 = escrever_fastq(tmp_path / "r2.fq", ["b"])
    with pytest.raises(ErroDeUso):
        entradas.conferir_pares(r1, r2)


def test_conferir_saida(tmp_path):
    entradas.conferir_saida(tmp_path / "nova")
    vazia = tmp_path / "vazia"
    vazia.mkdir()
    with pytest.raises(ErroDeUso, match="NOVA"):
        entradas.conferir_saida(vazia)
    (vazia / "arquivo").write_text("intacto")
    with pytest.raises(ErroDeUso):
        entradas.conferir_saida(vazia)
    assert (vazia / "arquivo").read_text() == "intacto"


def test_resolver_indices_pasta(tmp_path):
    (tmp_path / "indices.json").write_text(json.dumps({"indices": ["parte1.mmi"]}))
    (tmp_path / "parte1.mmi").write_bytes(MMI_SR)
    assert entradas.resolver_indices([str(tmp_path)]) == [tmp_path / "parte1.mmi"]


def test_resolver_indices_sem_json(tmp_path):
    with pytest.raises(ErroDeUso):
        entradas.resolver_indices([str(tmp_path)])


@pytest.mark.parametrize("conteudo, trecho", [
    (b">chr1\nACGTACGTACGT\n", "FASTA não é aceito"),                       # FASTA no lugar do índice
    (b"MMI\x02", "não é um índice"),                                        # cabeçalho cortado
    (b"MMI\x02" + struct.pack("<2I", 10, 15), "w=10 e k=15"),               # índice de outro preset (map-ont)
])
def test_resolver_indices_recusa_o_que_nao_e_indice_sr(tmp_path, conteudo, trecho):
    (tmp_path / "h.mmi").write_bytes(conteudo)
    with pytest.raises(ErroDeUso) as e:
        entradas.resolver_indices([str(tmp_path / "h.mmi")])
    assert trecho in str(e.value) and "genein-builder indice" in str(e.value)


def test_ponta_a_ponta_ignora_linha_de_paf_invalida_sem_quebrar():
    boa = "r/1\t100\t0\t100\t+\tc\t500\t0\t100\t100\t100\t60"
    assert filtro.alinhamento_ponta_a_ponta(boa)
    assert not filtro.alinhamento_ponta_a_ponta(boa.replace("\t100\t0\t100\t", "\t100\tx\t100\t"))
    assert not filtro.alinhamento_ponta_a_ponta("r/1\t100\t0")


def test_resolver_indices_mmi_inexistente(tmp_path):
    with pytest.raises(ErroDeUso):
        entradas.resolver_indices([str(tmp_path / "x.mmi")])


# 11 indice
def test_dividir_fasta_soma_bases(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text("".join(f">s{n}\n{'A' * n}\n" for n in (40, 30, 20, 10)))
    partes = indice.dividir_fasta(fa, tmp_path / "p", 2)
    totais, cabecalhos = [], []
    for p in partes:
        linhas = p.read_text().split("\n")
        cabecalhos += [l for l in linhas if l.startswith(">")]
        totais.append(sum(len(l) for l in linhas if l and not l.startswith(">")))
    assert totais == [50, 50]
    assert sorted(cabecalhos) == [">s10", ">s20", ">s30", ">s40"]


def test_dividir_fasta_cabecalhos_repetidos(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">x\nAC\n>x\nGGGG\n")
    p1, p2 = indice.dividir_fasta(fa, tmp_path / "p", 2)
    assert p1.read_text() == ">x\nGGGG\n"
    assert p2.read_text() == ">x\nAC\n"


# 11b máscara do índice (--preservar)
def test_mascara_janelas_de_150_a_cada_25(tmp_path):
    fa = tmp_path / "v.fna"
    fa.write_text(f">curto\n{'A' * 40}\n>longo desc\n{'ACGT' * 50}\n")          # 40 pb e 200 pb
    assert mascara.gravar_janelas([fa], tmp_path / "j.fna") == 1 + 3            # inícios 0; 0, 25, 50
    seqs = [l for l in (tmp_path / "j.fna").read_text().splitlines() if not l.startswith(">")]
    assert [len(s) for s in seqs] == [40, 150, 150, 150] and seqs[3] == ("ACGT" * 50)[50:200]


def test_mascara_aplicar_conta_so_bases_novas(tmp_path):
    fa = tmp_path / "b.fna"
    fa.write_text(">chr1 descricao\nACGTACGT\nACGT\n>chr2\nGGGG\n")
    novas, total = mascara.aplicar(fa, tmp_path / "m.fna", {"chr1": [(2, 6), (4, 99)]})
    assert (novas, total) == (10, 16)                                           # 4 + 6 novas; o trecho 4–6 não repete
    assert (tmp_path / "m.fna").read_text() == ">chr1 descricao\nACNNNNNNNNNN\n>chr2\nGGGG\n"


def test_mascara_repete_ate_nao_sobrar_alinhamento_e_registra(tmp_path, monkeypatch):
    bact, virus = tmp_path / "b.fna", tmp_path / "v.fna"
    bact.write_text(f">chr\n{'ACGT' * 100}\n")
    virus.write_text(f">fago\n{'TTGA' * 50}\n")
    rodadas = iter([{"chr": [(0, 100)]}, {"chr": [(200, 250)]}, {}])
    monkeypatch.setattr(mascara, "alinhados", lambda *a, **k: next(rodadas))

    def falso_indexar(comando, log):                                            # "índice" = cópia do FASTA indexado
        Path(comando[comando.index("-d") + 1]).write_text(Path(comando[-1]).read_text())
    monkeypatch.setattr(indice.ferramentas, "rodar", falso_indexar)
    indices, feita, _, _ = indice.construir("minimap2", bact, tmp_path / "idx", preservar=[virus])
    assert feita == dict(preservar=[str(virus)], janela_pb=150, passo_pb=25, janelas=3, rodadas=3, convergiu=True,
                         bases_mascaradas=150, bases_total=400, intervalos=2, bed="mascara.bed")
    assert indices[0].read_text().count("N") == 150
    assert json.loads((tmp_path / "idx" / "indices.json").read_text())["mascara"] == feita
    assert sorted(p.name for p in (tmp_path / "idx").iterdir()) == ["indices.json", "mascara.bed", "parte1.mmi"]
    assert (tmp_path / "idx" / "mascara.bed").read_text() == "chr\t0\t100\nchr\t200\t250\n"


def test_mascara_sem_sequencia_a_preservar_e_erro_de_uso(tmp_path):
    (tmp_path / "b.fna").write_text(">chr\nACGT\n")
    (tmp_path / "v.fna").write_text("")
    with pytest.raises(ErroDeUso, match="--preservar"):
        mascara.mascarar("minimap2", tmp_path / "b.fna", [tmp_path / "v.fna"], tmp_path / "m", tmp_path / "log")


# 12 montagem
def test_ler_e_gravar_contigs(tmp_path):
    fa = tmp_path / "m.fa"
    fa.write_text(">k141_1 flag=1 multi=2.5000 len=4\nACGT\n>k141_0 flag=1 multi=1.0000 len=6\nAAA\nCCC\n")
    contigs = montagem.ler_contigs(fa)
    assert contigs == [("AAACCC", 1.0), ("ACGT", 2.5)]
    saida, tsv = tmp_path / "c.fasta", tmp_path / "c.tsv"
    montagem.gravar_contigs(contigs, saida, tsv)
    assert ">contig_1 comprimento=6 cobertura_kmers=1.00" in saida.read_text()
    assert tsv.read_text().splitlines()[0] == "contig\tcomprimento\tcobertura_kmers"


def test_fragmentos_tem_so_comprimento_cobertura_do_megahit_e_faixa(tmp_path):
    contigs = [("ACGT" * 75, 3.0), ("TGCA" * 25, 1.5), ("A" * 40, 1.0), ("C" * 20, 2.0)]
    validados, contigs_200, restritos = montagem.gravar_produtos_montagem(contigs, tmp_path)
    assert (len(validados), len(contigs_200), len(restritos)) == (2, 1, 2)
    frag = tmp_path / "fragmentos"
    assert (frag / "fragmentos.tsv").read_text().splitlines() == [
        "fragmento\tcomprimento\tcobertura_kmers\tfaixa\tcobertura_baixa",
        "contig_1\t300\t3.00\t>=200\tnao", "contig_2\t100\t1.50\t50-199\tsim"]
    assert (frag / "fragmentos_restritos.tsv").read_text().splitlines() == [
        "fragmento\tcomprimento\tcobertura_kmers\trestricao\tfaixa\tcobertura_baixa",
        "restrito_1\t40\t1.00\tESPECIFICIDADE_NAO_VALIDADA\t31-49\tsim",
        "restrito_2\t20\t2.00\tESPECIFICIDADE_NAO_VALIDADA\t<31\tnao"]
    assert (frag / "fragmentos.fasta").read_text().startswith(">contig_1 comprimento=300 cobertura_kmers=3.00\n")
    assert ">restrito_1 comprimento=40 cobertura_kmers=1.00 restricao=ESPECIFICIDADE_NAO_VALIDADA\n" in \
        (frag / "fragmentos_restritos.fasta").read_text()


# 13 resumo
def test_resumir_contigs():
    contigs = [("A" * n, c) for n, c in [(200, 1.0), (499, 2.0), (500, 5.0), (5000, 20.0)]]
    r = resumo.resumir_contigs(contigs)
    assert r["total"] == 4 and r["maior"] == 5000
    assert r["por_comprimento"] == {"200–499": 2, "500–999": 1, "1 000–4 999": 0, "≥ 5 000": 1}
    assert r["por_cobertura"] == {"< 2×": 1, "2 a < 5×": 1, "5 a < 20×": 1, "≥ 20×": 1}


def test_resumir_contigs_vazio():
    r = resumo.resumir_contigs([])
    assert r["total"] == 0 and r["maior"] == 0


# 14-15 ferramentas
def test_versao_executaveis_falsos(tmp_path):
    assert ferramentas.versao(executavel(tmp_path, "mm", "2.28-r1209")) == "2.28"
    assert ferramentas.versao(executavel(tmp_path, "mh", "MEGAHIT v1.2.9")) == "1.2.9"


def test_localizar(tmp_path):
    ok = executavel(tmp_path, "minimap2", "2.28-r1209")
    assert ferramentas.localizar("minimap2", ok) == str(ok)
    velho = executavel(tmp_path, "novo", "2.31-r1")
    with pytest.raises(ErroDeUso):
        ferramentas.localizar("minimap2", velho)
    with pytest.raises(ErroDeUso):
        ferramentas.localizar("minimap2", tmp_path / "nao_existe")


def test_falta_de_ferramentas_vem_num_erro_so_com_o_que_fazer(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(ErroDeUso) as erro:
        ferramentas.localizar_todos({"minimap2": None, "megahit": None})
    texto = str(erro.value)
    assert "minimap2 2.28 não encontrado" in texto and "megahit 1.2.9 não encontrado" in texto
    assert "instalar.sh" in texto and "conda activate genein-builder" in texto and "mamba install" not in texto


def test_conferir_sai_com_2_quando_falta_e_0_quando_esta_tudo(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert cli.main(["conferir"]) == 2
    saida = capsys.readouterr().out
    assert "[falta] minimap2" in saida and "[falta] megahit" in saida and "instalar.sh" in saida
    executavel(tmp_path, "minimap2", "2.28-r1209")
    executavel(tmp_path, "megahit", "MEGAHIT v1.2.9")
    assert cli.main(["conferir"]) == 0
    assert "[ok] minimap2 2.28" in capsys.readouterr().out


def test_rodar_falha(tmp_path):
    log = tmp_path / "x.log"
    with pytest.raises(ErroDeExecucao) as e:
        ferramentas.rodar(["sh", "-c", "echo falhou >&2; exit 3"], log)
    assert "falhou" in str(e.value) and "código 3" in str(e.value)
    assert "falhou" in log.read_text()


# 16-18 pipeline, manifesto e contrato via GENEIN_DIR
def _rodar_pipeline_mock(tmp_path, monkeypatch, texto_bruto, nome_saida="saida"):
    seq_r = "ACGT" * 12 + "RY"
    for n in (1, 2):
        (tmp_path / f"R{n}.fq").write_text(f"@a/{n}\n{seq_r}\n+\n{'I' * 50}\n")
    bruto = tmp_path / f"{nome_saida}_bruto.fa"
    bruto.write_text(texto_bruto)
    chamadas_remover = []

    def falso_remover(minimap2, alvo, r1, r2, d1, d2, *a, **k):
        chamadas_remover.append((alvo, k))
        for m, d in ((1, d1), (2, d2)):
            with gzip.open(d, "wt") as fh:
                fh.write(f"@a/{m}\n{seq_r}\n+\n{'I' * 50}\n")
        return 1, 0

    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.montagem, "montar", lambda *a, **k: bruto)
    monkeypatch.setattr(pipeline.filtro, "remover", falso_remover)
    saida = tmp_path / nome_saida
    r = pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida, phix=False)
    return saida, r, chamadas_remover


def test_pipeline_combinado_e_contrato_genein_dir(tmp_path, monkeypatch):
    """Separa não montadas contra fragmentos.fasta (>= 50 pb) com ponta_a_ponta=True e valida GENEIN_DIR."""
    seq_300 = "ACGT" * 75
    seq_100 = "TGCA" * 25
    seq_40 = "AAAA" * 10
    saida, r, chamadas = _rodar_pipeline_mock(
        tmp_path, monkeypatch,
        f">k1 flag=1 multi=3.0000 len=300\n{seq_300}\n"
        f">k2 flag=1 multi=1.5000 len=100\n{seq_100}\n"
        f">k3 flag=1 multi=1.0000 len=40\n{seq_40}\n",
    )
    assert chamadas == [(saida / "fragmentos" / "fragmentos.fasta",
                         {"as_duas_leituras": True, "ponta_a_ponta": True, "bases": {}})]
    assert pipeline.montagem.argumentos()[-2:] == ["--min-contig-len", "1"]
    assert (saida / "contigs.fasta").read_text().count(">") == 1
    assert (saida / "fragmentos" / "fragmentos.fasta").read_text().count(">") == 2
    assert ">restrito_1 " in (saida / "fragmentos" / "fragmentos_restritos.fasta").read_text()

    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "concluido" and man["status"] == "ok"
    assert r["fragmentos"]["total"] == 2 and r["fragmentos"]["curtos_50_199"] == 1

    genein_dir = os.environ.get("GENEIN_DIR")
    if not genein_dir:
        pytest.skip("GENEIN_DIR não definida; pulando validação direta contra o checkout do Gene-In")

    coletor = Path(genein_dir) / "scripts" / "pipeline" / "collect_candidate_queries.py"
    if not coletor.is_file():
        pytest.skip(f"collect_candidate_queries.py ausente em GENEIN_DIR ({genein_dir})")
    sys.path.insert(0, str(coletor.parent))
    import collect_candidate_queries
    seqs, man_q = collect_candidate_queries.collect(
        contigs=saida / "contigs.fasta",
        short_fasta=saida / "fragmentos" / "fragmentos.fasta",
        fastqs=[saida / "nao_montadas_R1.fq.gz", saida / "nao_montadas_R2.fq.gz"],
    )
    assert "contig_1" in seqs and seqs["contig_1"] == seq_300
    assert any(s == seq_100 for s in seqs.values())
    assert man_q["queries"]["contig_1"]["source_counts"]["contig"] == 1


def test_contrato_builder_adapter_todos_status(tmp_path, monkeypatch):
    """Valida contrato direto com builder_adapter.py (via GENEIN_DIR) nos status ok, so_fragmentos e sem_registros."""
    genein_dir = os.environ.get("GENEIN_DIR")
    if not genein_dir:
        pytest.skip("GENEIN_DIR não definida")
    adapter_path = Path(genein_dir) / "scripts" / "pipeline" / "assemblers" / "builder_adapter.py"
    if not adapter_path.is_file():
        pytest.skip(f"builder_adapter.py ausente em GENEIN_DIR ({genein_dir})")

    sys.path.insert(0, str(adapter_path.parent))
    import builder_adapter

    # 1. Status 'ok'
    s_ok, _, _ = _rodar_pipeline_mock(
        tmp_path, monkeypatch,
        f">k1 multi=3 len=300\n{'ACGT' * 75}\n>k2 multi=1 len=100\n{'TGCA' * 25}\n>k3 multi=1 len=40\n{'AAAA' * 10}\n",
        "s_ok",
    )
    man_ok = builder_adapter.read_manifest(s_ok / "manifesto_execucao.json")
    assert man_ok["status"] == "ok" and man_ok["status"] in builder_adapter.STATUS_CODE_0
    fasta_ok, counts_ok = builder_adapter.convert_builder_products(s_ok / "contigs.fasta", s_ok / "fragmentos", k="NA")
    assert counts_ok == {"contigs": 1, "fragments": 1, "dropped_lt20": 0, "restricted_excluded": 1} and "contig_1" in fasta_ok

    # 2. Status 'so_fragmentos'
    s_frag, _, _ = _rodar_pipeline_mock(
        tmp_path, monkeypatch,
        f">k2 multi=1 len=100\n{'TGCA' * 25}\n>k3 multi=1 len=40\n{'AAAA' * 10}\n",
        "s_frag",
    )
    man_frag = builder_adapter.read_manifest(s_frag / "manifesto_execucao.json")
    assert man_frag["status"] == "so_fragmentos" and man_frag["status"] in builder_adapter.STATUS_CODE_0
    fasta_frag, counts_frag = builder_adapter.convert_builder_products(
        s_frag / "contigs.fasta", s_frag / "fragmentos", k="NA"
    )
    assert counts_frag == {"contigs": 0, "fragments": 1, "dropped_lt20": 0, "restricted_excluded": 1} and "contig_1" in fasta_frag

    # 3. Status 'sem_registros'
    s_vazio, _, _ = _rodar_pipeline_mock(tmp_path, monkeypatch, "", "s_vazio")
    man_vazio = builder_adapter.read_manifest(s_vazio / "manifesto_execucao.json")
    assert man_vazio["status"] == "sem_registros"
    assert man_vazio["status"] in builder_adapter.STATUS_BY_MANIFEST
    fasta_vazio, counts_vazio = builder_adapter.convert_builder_products(
        s_vazio / "contigs.fasta", s_vazio / "fragmentos", k="NA"
    )
    assert fasta_vazio == "" and counts_vazio == {"contigs": 0, "fragments": 0, "dropped_lt20": 0, "restricted_excluded": 0}
    # A versão moderna conclui com código zero. A compatibilidade com a saída antiga permanece.
    assert man_vazio["status"] in builder_adapter.STATUS_CODE_0_MODERN
    assert man_vazio["status"] in builder_adapter.STATUS_CODE_3


def test_manifesto_registra_falha_em_excecao(tmp_path, monkeypatch):
    for n in (1, 2):
        (tmp_path / f"R{n}.fq").write_text(f"@a/{n}\nACGT\n+\nIIII\n")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.montagem, "montar", lambda *a, **k: (_ for _ in ()).throw(ErroDeExecucao("megahit quebrou")))
    saida = tmp_path / "saida_erro"
    with pytest.raises(ErroDeExecucao):
        pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida, phix=False)  # sem minimap2 no PATH: o PhiX não é o assunto
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "falhou" and "megahit quebrou" in man["erro"]
    assert not (saida / "resumo.json").exists()


# ---------------------------------------------------------------- portão de memória (desenvolvimento:docs/amostras_complexas.md)

def test_memoria_conferir_passa_quando_cabe():
    assert memoria.conferir(10, "etapa", livre=100) is None


def test_memoria_conferir_recusa_e_diz_o_que_fazer():
    with pytest.raises(ErroDeUso) as e:
        memoria.conferir(200_000_000_000, "a montagem", livre=1_000_000_000)
    msg = str(e.value)
    assert "a montagem" in msg and "200,0 GB" in msg and "1,0 GB" in msg
    assert "--contaminantes" in msg and "mais memória livre" in msg


def test_memoria_sem_saber_o_que_ha_livre_nao_atrapalha(monkeypatch):
    """Numa máquina sem /proc/meminfo legível o portão não pode impedir execução nenhuma."""
    monkeypatch.setattr(memoria, "disponivel", lambda: None)
    assert memoria.conferir(10 ** 15, "etapa") is None
    assert memoria.limite_megahit() is None


def test_memoria_limite_megahit_e_fracao_do_disponivel():
    assert memoria.limite_megahit(livre=10_000_000_000) == 8_000_000_000


def test_memoria_limite_megahit_respeita_o_piso():
    with pytest.raises(ErroDeUso, match="mínimo operacional"):
        memoria.limite_megahit(livre=100_000_000)


def test_memoria_comprimento_medio_e_bases_estimadas(tmp_path):
    r1 = escrever_fastq(tmp_path / "R1.fq", ["a", "b"], seq="ACGTAC", qual="IIIIII")
    assert memoria.comprimento_medio(r1) == 6
    assert memoria.bases_estimadas(r1, 10) == 120            # 10 pares x 2 leituras x 6 pb


def test_pipeline_portao_de_memoria_para_antes_de_montar(tmp_path, monkeypatch):
    for n in (1, 2):
        escrever_fastq(tmp_path / f"R{n}.fq", ["a"], sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.memoria, "disponivel", lambda: len(MMI_SR))  # só o índice falso cabe
    monkeypatch.setattr(pipeline.filtro, "remover",
                        lambda *a, **k: (_copiar_pares(a), (10, 0))[1])
    def nao_deveria_montar(*a, **k):
        raise AssertionError("montou mesmo sem memória")
    monkeypatch.setattr(pipeline.montagem, "montar", nao_deveria_montar)
    saida = tmp_path / "saida_mem"
    with pytest.raises(ErroDeUso) as e:
        pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida, hospedeiro=[_indice_falso(tmp_path)],
                          phix=False)  # sem minimap2 no PATH: o PhiX não é o assunto
    assert "memória disponível" in str(e.value)
    assert json.loads((saida / "manifesto_execucao.json").read_text())["estado"] == "falhou"


def _indice_falso(tmp_path):
    i = tmp_path / "idx.mmi"
    i.write_bytes(MMI_SR)
    return str(i)


def _copiar_pares(args):
    """Escreve nos destinos de filtro.remover (args[4], args[5]) um par, para a etapa seguinte ter o que ler."""
    for destino in (args[4], args[5]):
        with gzip.open(destino, "wt") as fh:
            fh.write("@a/1\nACGT\n+\nIIII\n")


# ---------------------------------------------------------------- RESUMO.txt: volume entregue ao classificador

def _leituras(filtrados, nao_montados, lido=150):
    return dict(pares_entrada=filtrados, filtro=[], pares_filtrados=filtrados,
                pares_montados=filtrados - nao_montados, pares_nao_montados=nao_montados,
                bases_filtradas=2 * filtrados * lido, bases_nao_montadas=2 * nao_montados * lido)


def _fragmentos(total, bases):
    return dict(total=total, curtos_50_199=0, bases=bases)


def test_volume_entregue_soma_fragmentos_e_leituras():
    v = resumo.volume_entregue(_leituras(100, 40), _fragmentos(70, 21000))
    assert v["queries"] == 70 + 80            # fragmentos + 2 x pares nao montados
    assert v["bases"] == 21000 + 40 * 2 * 150
    assert v["entrada_queries"] == 200 and v["entrada_bases"] == 30000


def test_volume_entregue_mostra_quando_sai_mais_do_que_entrou():
    """O caso medido em fezes: a saida tem mais queries e mais bases do que entraram na montagem."""
    v = resumo.volume_entregue(_leituras(300_458, 136_502, lido=301), _fragmentos(465_332, 132_100_000))
    assert v["queries"] > v["entrada_queries"]
    assert round(v["pct_queries"]) == 123 and round(v["pct_bases"]) == 118


def test_volume_entregue_sem_fragmentos_e_none():
    assert resumo.volume_entregue(_leituras(10, 10), None) is None


def _resumo_minimo(le, fr=None):
    return dict(versao="3", status="ok", ferramentas=dict(megahit="1.2.9"),
                montagem=dict(argumentos=montagem.argumentos()), leituras=le,
                contigs=resumo.resumir_contigs([]), fragmentos=fr or _fragmentos(0, 0),
                arquivos=dict(contigs="contigs.fasta"))


def test_resumo_txt_informa_o_volume_sem_julgar():
    texto = resumo.texto(_resumo_minimo(_leituras(300_458, 136_502, lido=301), _fragmentos(465_332, 132_100_000)))
    assert "MATERIAL PRODUZIDO" in texto
    assert "738 336" in texto                  # 465 332 fragmentos + 273 004 leituras
    assert "123%" in texto and "118%" in texto
    assert "parte da sequência pode aparecer nos dois arquivos" in texto


def test_resumo_txt_nao_inventa_porcentagem_sem_a_contagem_de_bases():
    """Resumo antigo, sem bases_filtradas: informa queries e bases, mas nao finge saber a porcentagem."""
    le = _leituras(100, 40)
    del le["bases_filtradas"]
    texto = resumo.texto(_resumo_minimo(le, _fragmentos(70, 21000)))
    assert "MATERIAL PRODUZIDO" in texto
    assert "razão de bases" not in texto


def test_resumo_txt_so_explica_a_duplicacao_quando_ha_leitura_nao_montada():
    """Sem par não montado não há duplicação possível: a explicação não deve poluir o resumo."""
    texto = resumo.texto(_resumo_minimo(_leituras(59, 0), _fragmentos(24, 6248)))
    assert "MATERIAL PRODUZIDO" in texto
    assert "pode aparecer nos dois arquivos" not in texto


# ---------------------------------------------------------------- disco: portão antes da saída e acompanhamento

def test_disco_previsto_cobre_as_assinaturas_da_conferencia_dos_pares(tmp_path):
    """O temporário de `contar_pares` (8 bytes por par, apagado antes da saída) cabe na previsão no pior caso:
    registros do menor tamanho possível, sem filtro (a menor previsão)."""
    menor_registro = "@a\nA\n+\n!\n"                # 9 bytes: não há registro FASTQ válido menor
    fastq.validar_registro(menor_registro.splitlines(keepends=True))
    texto = menor_registro * 5000
    (tmp_path / "R1.fq").write_text(texto)
    (tmp_path / "R2.fq").write_text(texto)
    assinaturas = 5000 * disco.BYTES_ASSINATURA
    assert assinaturas < disco.previsto(tmp_path / "R1.fq", tmp_path / "R2.fq", False) - disco.FOLGA
    por_byte = disco.FRACAO_GZIP_NIVEL_1 + disco.BASES_POR_BYTE_FASTQ * (
        disco.BYTES_MEGAHIT_POR_BASE + disco.BYTES_PRODUTOS_POR_BASE)
    assert disco.BYTES_ASSINATURA / len(menor_registro) < 2 * por_byte          # vale para qualquer tamanho


def test_disco_previsto_usa_o_tamanho_descomprimido(tmp_path):
    texto = "".join(f"@l{i}/1\n{'ACGT' * 25}\n+\n{'I' * 100}\n" for i in range(2000))
    (tmp_path / "R.fq").write_text(texto)
    with gzip.open(tmp_path / "R.fq.gz", "wt") as fh:
        fh.write(texto)
    exato = len(texto)
    assert disco.bytes_descomprimidos(tmp_path / "R.fq") == exato
    assert disco.bytes_descomprimidos(tmp_path / "R.fq.gz") == exato     # o arquivo inteiro cabe na amostra
    sem = disco.previsto(tmp_path / "R.fq", tmp_path / "R.fq.gz", False)
    com_fifo = disco.previsto(tmp_path / "R.fq", tmp_path / "R.fq.gz", True, com_fifo=True)
    sem_fifo = disco.previsto(tmp_path / "R.fq", tmp_path / "R.fq.gz", True, com_fifo=False)
    bases = 2 * exato * disco.BASES_POR_BYTE_FASTQ
    assert sem == int(2 * exato * disco.FRACAO_GZIP_NIVEL_1
                      + bases * (disco.BYTES_MEGAHIT_POR_BASE + disco.BYTES_PRODUTOS_POR_BASE) + disco.FOLGA)
    # com filtro e FIFO: só filtradas_R1/R2 a mais; o pipe não grava as cópias descomprimidas
    assert com_fifo - sem == int(2 * exato * disco.FRACAO_GZIP_NIVEL_1)
    # sem FIFO (fallback): entram também as cópias descomprimidas do mapeamento em par
    assert sem_fifo - com_fifo == 2 * exato
    assert disco.fifo_disponivel(tmp_path) is True        # tmp_path aceita FIFO


def test_disco_razao_gzip_de_arquivo_truncado_ou_invalido():
    inteiro = gzip.compress(b"ACGT" * 50_000)
    assert disco.razao_gzip(inteiro) == pytest.approx(200_000 / len(inteiro))
    assert disco.razao_gzip(inteiro + inteiro) == pytest.approx(200_000 / len(inteiro))      # dois membros (bgzip)
    assert disco.razao_gzip(inteiro[:len(inteiro) // 2]) > 1                                  # cortado no meio
    assert disco.razao_gzip(b"isto nao e gzip") == disco.RAZAO_GZIP_SEM_AMOSTRA


def test_disco_insuficiente_sai_com_codigo_2_sem_criar_a_saida(tmp_path, monkeypatch, capsys):
    for n in (1, 2):
        escrever_fastq(tmp_path / f"R{n}.fq", ["a"], sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(disco.shutil, "disk_usage", lambda p: type("U", (), {"free": 1_000_000})())
    saida = tmp_path / "pasta_nova" / "saida"
    assert cli.main(["run", "-1", str(tmp_path / "R1.fq"), "-2", str(tmp_path / "R2.fq"), "-o", str(saida)]) == 2
    erro = capsys.readouterr().err
    assert "50,0 MB" in erro and "1,0 MB livres" in erro                 # necessário e disponível
    assert "libere espaço" in erro and "provisória" in erro
    assert not saida.exists() and not saida.parent.exists()


def test_disco_tamanho_e_amostrador(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "a" / "x").write_bytes(b"x" * 10_000)
    cheio = disco.tamanho(tmp_path)
    assert cheio >= 10_000
    amostrador = disco.Amostrador(tmp_path, intervalo=0.01)
    amostrador.iniciar()
    assert amostrador.amostrar() == cheio
    (tmp_path / "a" / "x").unlink()
    amostrador.parar()
    amostrador.parar()                                                   # parar duas vezes não é erro
    assert amostrador.pico == cheio and amostrador.amostras >= 1 and disco.tamanho(tmp_path) == 0


# ---------------------------------------------------------------- limpeza dos intermediários do MEGAHIT

def _montar_falso(megahit, r1, r2, pasta, log, threads=1):
    """Imita a pasta que o MEGAHIT deixa: FASTA final, log, opções e intermediários."""
    (pasta / "intermediate_contigs").mkdir(parents=True)
    (pasta / "intermediate_contigs" / "k21.contigs.fa").write_text(">x\nACGT\n")
    (pasta / "tmp").mkdir()
    for nome in ("checkpoints.txt", "done", "log", "options.json"):
        (pasta / nome).write_text("x\n")
    (pasta / "final.contigs.fa").write_text(f">k1 flag=1 multi=3.0000 len=300\n{'ACGT' * 75}\n"
                                            f">k3 flag=1 multi=1.0000 len=40\n{'AAAA' * 10}\n")
    return pasta / "final.contigs.fa"


def _executar_com_montagem_falsa(tmp_path, monkeypatch, remover, **opcoes):
    for n in (1, 2):
        escrever_fastq(tmp_path / f"R{n}.fq", ["a"], sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.montagem, "montar", _montar_falso)
    monkeypatch.setattr(pipeline.filtro, "remover", remover)
    saida = tmp_path / "saida"
    opcoes.setdefault("phix", False)        # o PhiX tem testes próprios; aqui o filtro é falso
    return saida, pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida, **opcoes)


def test_sucesso_apaga_os_intermediarios_do_megahit_e_mantem_fasta_e_log(tmp_path, monkeypatch):
    saida, r = _executar_com_montagem_falsa(tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), (1, 0))[1])
    assert sorted(p.name for p in (saida / "intermediarios" / "megahit").iterdir()) == \
        ["final.contigs.fa", "log", "options.json"]
    assert (saida / "contigs.fasta").is_file() and (saida / "nao_montadas_R1.fq.gz").is_file()
    assert (saida / "logs").is_dir() and r["arquivos"]["intermediarios"] == "intermediarios/megahit/"
    d = r["recursos"]["disco"]
    # Relatórios/manifesto são acrescentados depois da amostra anterior à limpeza;
    # em fixtures mínimas podem ocupar mais blocos que os intermediários removidos.
    assert d["final_bytes"] > 0 and d["antes_da_limpeza_bytes"] <= d["pico_amostrado_bytes"]
    assert d["previsto_bytes"] > 0 and d["amostras"] >= 4 and d["intervalo_amostragem_s"] == disco.INTERVALO_AMOSTRAGEM


def test_falha_depois_da_montagem_mantem_tudo_para_o_diagnostico(tmp_path, monkeypatch):
    def remover_quebra(*a, **k):
        raise ErroDeExecucao("minimap2 quebrou na separação")
    with pytest.raises(ErroDeExecucao):
        _executar_com_montagem_falsa(tmp_path, monkeypatch, remover_quebra)
    saida = tmp_path / "saida"
    megahit = saida / "intermediarios" / "megahit"
    assert (megahit / "intermediate_contigs" / "k21.contigs.fa").is_file() and (megahit / "checkpoints.txt").is_file()
    assert (megahit / "final.contigs.fa").is_file() and (saida / "fragmentos" / "fragmentos.fasta").is_file()
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["estado"] == "falhou" and "separação" in man["erro"]
    assert not (saida / "resumo.json").exists() and "fragmentos_restritos" not in man


def test_falha_na_montagem_mantem_a_pasta_do_megahit(tmp_path, monkeypatch):
    def montar_quebra(megahit, r1, r2, pasta, log, threads=1):
        _montar_falso(megahit, r1, r2, pasta, log)
        raise ErroDeExecucao("megahit terminou com código 1")
    for n in (1, 2):
        escrever_fastq(tmp_path / f"R{n}.fq", ["a"], sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.montagem, "montar", montar_quebra)
    with pytest.raises(ErroDeExecucao):
        pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", tmp_path / "saida", phix=False)  # sem minimap2 no PATH
    assert (tmp_path / "saida" / "intermediarios" / "megahit" / "intermediate_contigs").is_dir()


def test_limpar_intermediarios_sem_pasta_nao_faz_nada(tmp_path):
    assert montagem.limpar_intermediarios(tmp_path / "nao_existe") is None


# ---------------------------------------------------------------- verificação de memória da montagem: opção de ignorar

def _executar_sem_memoria(tmp_path, monkeypatch, **opcoes):
    monkeypatch.setattr(pipeline.memoria, "disponivel", lambda: len(MMI_SR))  # só o índice falso cabe
    return _executar_com_montagem_falsa(
        tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), (10, 0))[1],
        hospedeiro=[_indice_falso(tmp_path)], **opcoes)


def test_portao_de_memoria_recusa_por_padrao_e_diz_como_ignorar(tmp_path, monkeypatch):
    with pytest.raises(ErroDeUso) as e:
        _executar_sem_memoria(tmp_path, monkeypatch)
    assert "--ignorar-memoria-montagem" in str(e.value) and "modelo calibrado" in str(e.value)
    assert not (tmp_path / "saida" / "intermediarios" / "megahit").exists()          # não montou


def test_ignorar_memoria_montagem_monta_e_registra_no_resumo(tmp_path, monkeypatch):
    saida, r = _executar_sem_memoria(tmp_path, monkeypatch, ignorar_memoria_montagem=True)
    portao = r["recursos"]["memoria"]["portao_montagem"]
    assert portao["estado"] == "recusa_ignorada" and portao["disponivel_bytes"] == len(MMI_SR)
    assert "RECUSA IGNORADA por --ignorar-memoria-montagem" in (saida / "RESUMO.txt").read_text()
    assert json.loads((saida / "resumo.json").read_text())["recursos"]["memoria"]["portao_montagem"] == portao


def test_cli_passa_a_opcao_de_ignorar_e_o_padrao_e_recusar(monkeypatch, tmp_path):
    vistos = []
    def falso_executar(*a):
        vistos.append(a[9])
        return dict(leituras=dict(pares_nao_montados=0, pares_entrada=0), contigs=dict(total=0),
                    fragmentos=dict(curtos_50_199=0))
    monkeypatch.setattr(cli.pipeline, "executar", falso_executar)
    base = ["run", "-1", "a", "-2", "b", "-o", str(tmp_path / "s")]
    assert cli.main(base) == 0 and cli.main(base + ["--ignorar-memoria-montagem"]) == 0
    assert vistos == [False, True]


def test_memoria_conferir_montagem_estados(tmp_path, monkeypatch):
    r1 = escrever_fastq(tmp_path / "R1.fq", ["a"], seq="ACGTAC", qual="IIIIII")
    assert memoria.conferir_montagem(r1, 10, livre=10 ** 9) == dict(
        estado="passou", estimado_bytes=memoria.bytes_montagem(120), disponivel_bytes=10 ** 9)
    monkeypatch.setattr(memoria, "disponivel", lambda: None)
    assert memoria.conferir_montagem(r1, 10)["estado"] == "sem_medida"


# ---------------------------------------------------------------- resumo e manifesto: recursos e fragmentos restritos

def test_resumo_e_manifesto_registram_recursos_e_restritos(tmp_path, monkeypatch):
    saida, r = _executar_com_montagem_falsa(tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), (1, 0))[1])
    man = json.loads((saida / "manifesto_execucao.json").read_text())
    assert man["fragmentos_restritos"] == dict(
        arquivos=["fragmentos/fragmentos_restritos.fasta", "fragmentos/fragmentos_restritos.tsv"],
        restricao="ESPECIFICIDADE_NAO_VALIDADA", comprimento_menor_que_pb=50, registros=1)
    assert all((saida / a).is_file() for a in man["fragmentos_restritos"]["arquivos"])
    assert montagem.RESTRITO == 50 and man["estado"] == "concluido"
    js = json.loads((saida / "resumo.json").read_text())
    assert js["montagem"]["min_contig"] == 200 and js["montagem"]["min_fragmento"] == 50

    m = r["recursos"]["memoria"]
    assert m["portao_montagem"]["estado"] == "passou"                              # sem filtro, o portão agora corre
    assert m["prevista_montagem_bytes"] == memoria.bytes_montagem(r["leituras"]["bases_filtradas"])
    assert "prevista_medicao_bytes" not in m
    assert m["pico_programa_kb"] > 0 and m["pico_por_ferramenta_kb"] == {}       # nenhum programa externo rodou aqui
    assert "pico_maior_processo_externo_kb" not in m
    assert "pico_kb_ferramentas" not in r
    texto = (saida / "RESUMO.txt").read_text()
    for trecho in ("RECURSOS: previsto e observado", "disco previsto antes da execução", "o pico real pode ter sido maior",
                   "modelo calibrado: sobrecarga fixa + bytes por base", "não devem ser somados",
                   "verificação de memória do filtro: NÃO APLICADO (sem filtro)", "verificação de memória da montagem: passou"):
        assert trecho in texto


def test_pico_de_memoria_e_guardado_por_programa(tmp_path):
    ferramentas.PICOS_KB.clear()
    ferramentas.rodar(["sh", "-c", "true"], tmp_path / "log")
    p = ferramentas.iniciar(["sh", "-c", "echo oi"], tmp_path / "log")
    assert p.stdout.read() == "oi\n"
    p.stdout.close()
    assert ferramentas.esperar(p) == 0 and p.returncode == 0
    assert set(ferramentas.PICOS_KB) == {"sh"} and ferramentas.PICOS_KB["sh"] > 0


def test_resumo_separa_o_pico_do_megahit_do_pico_do_minimap2():
    rec = dict(disco=dict(previsto_bytes=1, livre_no_inicio_bytes=1, pico_amostrado_bytes=1, amostras=1,
                          intervalo_amostragem_s=5.0, final_bytes=1, antes_da_limpeza_bytes=1),
               memoria=dict(prevista_montagem_bytes=1, pico_programa_kb=1000,
                            pico_por_ferramenta_kb=dict(megahit=2_000_000, minimap2=13_000_000),
                            portao_filtro=dict(estado="nao_aplicado", motivo="sem filtro"),
                            portao_montagem=dict(estado="sem_medida")))
    texto = "\n".join(resumo._recursos(rec))
    assert "memória observada, megahit: 2,0 GB" in texto and "memória observada, minimap2: 13,3 GB" in texto
    assert "compare o pico do MEGAHIT" in texto
    rec["memoria"]["pico_por_ferramenta_kb"] = dict(minimap2=13_000_000)     # o filtro removeu tudo: sem montagem
    assert "compare o pico do MEGAHIT" not in "\n".join(resumo._recursos(rec))
    rec["memoria"]["pico_por_ferramenta_kb"] = {}
    assert "programas externos: nenhuma medição registrada" in "\n".join(resumo._recursos(rec))


@pytest.mark.parametrize("alvo", ["resumo", "manifesto"])
def test_falha_na_gravacao_final_preserva_intermediarios(tmp_path, monkeypatch, alvo):
    if alvo == "resumo":
        def quebrar(*a, **k):
            raise OSError("falha ao gravar resumo")
        monkeypatch.setattr(pipeline.resumo, "gravar", quebrar)
    else:
        original = pipeline.resumo.gravar_manifesto
        def quebrar(*a, **k):
            if k.get("estado") == "concluido":
                raise OSError("falha ao gravar manifesto final")
            return original(*a, **k)
        monkeypatch.setattr(pipeline.resumo, "gravar_manifesto", quebrar)
    with pytest.raises(OSError):
        _executar_com_montagem_falsa(tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), (1, 0))[1])
    pasta = tmp_path / "saida" / "intermediarios" / "megahit"
    assert (pasta / "intermediate_contigs" / "k21.contigs.fa").is_file()
    assert (pasta / "checkpoints.txt").is_file()
    assert json.loads((tmp_path / "saida" / "manifesto_execucao.json").read_text())["estado"] == "falhou"


def test_contorno_avisa_e_fica_no_manifesto_mesmo_se_etapa_posterior_falhar(tmp_path, monkeypatch, capsys):
    def gravar_quebra(*a, **k):
        raise ErroDeExecucao("falha ao gravar fragmentos")
    monkeypatch.setattr(pipeline.montagem, "gravar_produtos_montagem", gravar_quebra)
    with pytest.raises(ErroDeExecucao, match="fragmentos"):
        _executar_sem_memoria(tmp_path, monkeypatch, ignorar_memoria_montagem=True)
    aviso = capsys.readouterr().err
    assert "AVISO" in aviso and "RECUSA DE MEMÓRIA IGNORADA" in aviso
    man = json.loads((tmp_path / "saida" / "manifesto_execucao.json").read_text())
    assert man["estado"] == "falhou"
    assert man["memoria"]["ignorar_memoria_montagem_solicitado"] is True
    assert man["memoria"]["portao_montagem"]["estado"] == "recusa_ignorada"

# ---------------------------------------------------------------- nada é descartado em silêncio

def test_pares_que_somem_entre_o_filtro_e_a_separacao_param_a_execucao(tmp_path, monkeypatch):
    contagens = iter([(10, 4), (5, 0)])                      # o filtro deixou 6; só 5 chegaram à separação
    with pytest.raises(ErroDeExecucao, match="leituras sumiram"):
        _executar_com_montagem_falsa(tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), next(contagens))[1],
                                     hospedeiro=[_indice_falso(tmp_path)])
    assert json.loads((tmp_path / "saida" / "manifesto_execucao.json").read_text())["estado"] == "falhou"


def test_resumo_txt_conferencia_soma_pares_e_registros():
    le = dict(_leituras(60, 20), pares_entrada=100,
              filtro=[dict(motivo="hospedeiro", indices=["h.mmi"], pares_entrada=100, pares_removidos=40)])
    r = dict(_resumo_minimo(le, _fragmentos(7, 900)), contigs_restritos=dict(total=3, bases=90))
    texto = resumo.texto(r)
    assert "pares: 100 de entrada = 40 removidos pelo filtro + 40 montados + 20 não montados" in texto
    assert "registros do MEGAHIT: 10 = 7 em fragmentos.fasta + 3 em fragmentos_restritos.fasta" in texto
    assert "não são regravados" in texto and "leituras: filtradas_*" in texto


# ---------------------------------------------------------------- correções 3.0.0b2: FASTA vazio, nomes repetidos, portão --preservar

def test_indice_fasta_sem_cabecalho_recusa_e_nao_cria_saida(tmp_path):
    fa = tmp_path / "vazio.fna"
    fa.write_text("ACGTACGT\n")
    saida = tmp_path / "idx"
    with pytest.raises(ErroDeUso, match="não tem nenhuma sequência"):
        indice.conferir_fasta(fa)
    with pytest.raises(ErroDeUso, match="não tem nenhuma sequência"):
        indice.construir("minimap2", fa, saida)
    assert not saida.exists()
    assert cli.main(["indice", "--fasta", str(fa), "-o", str(saida)]) == 2
    assert not saida.exists()


def test_indice_fasta_so_cabecalho_recusa(tmp_path):
    fa = tmp_path / "so_cab.fna"
    fa.write_text(">seq\n")
    with pytest.raises(ErroDeUso, match="não tem nenhuma sequência"):
        indice.conferir_fasta(fa)


def test_indice_partes_maior_que_contigs_recusa(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">s1\nACGT\n>s2\nGGGG\n")
    saida = tmp_path / "idx"
    with pytest.raises(ErroDeUso, match="partes 3 é maior que o número de sequências"):
        indice.conferir_fasta(fa, partes=3)
    with pytest.raises(ErroDeUso, match="partes vazias"):
        indice.dividir_fasta(fa, saida / "p", 3)
    assert not saida.exists()
    assert cli.main(["indice", "--fasta", str(fa), "-o", str(saida), "--partes", "3"]) == 2
    assert not saida.exists()


def test_indice_grande_demais_para_o_minimap2_recusa_antes_de_criar(tmp_path, monkeypatch):
    fa = tmp_path / "g.fna"
    fa.write_text(">s1\nACGT\n>s2\nGGGG\n")
    saida = tmp_path / "idx"
    monkeypatch.setattr(indice, "LIMITE_BASES_POR_INDICE", 6)
    with pytest.raises(ErroDeUso, match="grande demais para o minimap2.*Use --partes 2 ou mais"):
        indice.construir("minimap2", fa, saida, partes=1)
    assert cli.main(["indice", "--fasta", str(fa), "-o", str(saida), "--partes", "1"]) == 2
    assert not saida.exists()
    assert indice.conferir_fasta(fa, partes=2) == [4, 4]                         # 4 bases por parte: cabe
    assert indice.resolver_partes(fa, livre=10 ** 12)[0] == 2                    # sem --partes: o menor que cabe


def test_remover_mostra_o_erro_de_leitura_quando_o_pipe_foi_fechado_aqui(tmp_path):
    """R1 e R2 fora de par no meio do mapeamento: o erro é esse, não 'minimap2 terminou com código -13'."""
    r1 = escrever_fastq(tmp_path / "r1.fq", ["x"], "/1")
    r2 = escrever_fastq(tmp_path / "r2.fq", ["y"], "/2")
    mm = tmp_path / "mm_tagarela"                                               # enche o pipe e fica esperando leitor
    linha = r'x\t4\t0\t4\t+\ta\t8\t0\t4\t4\t4\t60\n'
    mm.write_text(f"#!/bin/sh\ni=0\nwhile [ $i -lt 200000 ]; do printf '{linha}'; i=$((i+1)); done\n")
    os.chmod(mm, 0o755)
    with pytest.raises(ErroDeExecucao) as e:
        filtro.remover(str(mm), tmp_path / "alvo.fa", r1, r2, tmp_path / "d1.fq.gz", tmp_path / "d2.fq.gz",
                       tmp_path / "mm.log", as_duas_leituras=True, ponta_a_ponta=True)
    assert "fora de par" in str(e.value) and "código" not in str(e.value)
    assert not (tmp_path / "d1.fq.gz").exists()


def test_contar_pares_nao_guarda_nomes_e_confirma_assinatura_repetida_pelo_nome(tmp_path, monkeypatch):
    """As assinaturas ficam em disco, numa pasta temporária que some no fim; colisão de assinatura não é erro."""
    r1 = escrever_fastq(tmp_path / "r1.fq", ["a", "b", "c"], "/1")
    r2 = escrever_fastq(tmp_path / "r2.fq", ["a", "b", "c"], "/2")
    pasta = tmp_path / "tmp"
    pasta.mkdir()
    monkeypatch.setattr(entradas, "_assinatura", lambda nome: b"12345678")     # todos os nomes colidem
    assert entradas.contar_pares(r1, r2, pasta) == 3
    assert list(pasta.iterdir()) == []
    escrever_fastq(tmp_path / "r1.fq", ["a", "b", "a"], "/1")
    escrever_fastq(tmp_path / "r2.fq", ["a", "b", "a"], "/2")
    with pytest.raises(ErroDeUso, match="nome de par repetido: 'a'"):
        entradas.contar_pares(r1, r2, pasta)
    assert list(pasta.iterdir()) == []


def test_run_com_filtro_recusa_nome_repetido_antes_da_saida_e_do_minimap2(tmp_path, monkeypatch):
    for n in (1, 2):
        escrever_fastq(tmp_path / f"R{n}.fq", ["a", "b", "a"], sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(pipeline.filtro, "remover", lambda *a, **k: pytest.fail("mapeou com nome repetido"))
    saida = tmp_path / "saida"
    with pytest.raises(ErroDeUso, match="nome de par repetido: 'a'"):
        pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida, hospedeiro=[_indice_falso(tmp_path)])
    assert not saida.exists()


def test_portao_de_memoria_do_filtro(tmp_path):
    pequeno, grande = tmp_path / "p.mmi", tmp_path / "g.mmi"
    pequeno.write_bytes(b"x" * 10)
    grande.write_bytes(b"x" * 1000)
    assert memoria.conferir_filtro([]) == dict(estado="nao_aplicado", motivo="sem filtro")
    folga = memoria.bytes_filtro(1000)
    assert memoria.conferir_filtro([pequeno, grande], livre=folga) == dict(
        estado="passou", indice=str(grande), indice_bytes=1000, estimado_bytes=folga, disponivel_bytes=folga)
    assert memoria.conferir_filtro([pequeno, grande], livre=1000)["estado"] == "aviso"   # o índice cabe; a estimativa não
    with pytest.raises(ErroDeUso, match="carrega inteiro na memória.*--partes"):
        memoria.conferir_filtro([pequeno, grande], livre=999)


def test_run_registra_o_portao_do_filtro_e_avisa(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(pipeline.memoria, "conferir_montagem",
                        lambda *a, **k: dict(estado="passou", estimado_bytes=1, disponivel_bytes=2))
    monkeypatch.setattr(pipeline.memoria, "disponivel", lambda: len(MMI_SR))     # o índice falso cabe, com aviso
    saida, r = _executar_com_montagem_falsa(
        tmp_path, monkeypatch, lambda *a, **k: (_copiar_pares(a), (1, 0))[1], hospedeiro=[_indice_falso(tmp_path)])
    assert r["recursos"]["memoria"]["portao_filtro"]["estado"] == "aviso"
    assert "o filtro pode precisar de cerca de" in capsys.readouterr().err
    assert "verificação de memória do filtro: AVISO" in (saida / "RESUMO.txt").read_text()
    assert json.loads((saida / "manifesto_execucao.json").read_text())["memoria"]["portao_filtro"]["estado"] == "aviso"


def test_contar_pares_recusa_repetido_e_aceita_comentario_illumina(tmp_path):
    r1 = tmp_path / "R1.fq"
    r2 = tmp_path / "R2.fq"
    r1.write_text("@p 1:N:0\nACGT\n+\nIIII\n@q 1:N:0\nACGT\n+\nIIII\n")
    r2.write_text("@p 2:N:0\nACGT\n+\nIIII\n@q 2:N:0\nACGT\n+\nIIII\n")
    assert entradas.contar_pares(r1, r2, tmp_path) == 2
    r1.write_text("@p 1:N:0\nACGT\n+\nIIII\n@x 1:N:0\nACGT\n+\nIIII\n@p 1:N:0\nACGT\n+\nIIII\n")
    r2.write_text("@p 2:N:0\nACGT\n+\nIIII\n@x 2:N:0\nACGT\n+\nIIII\n@p 2:N:0\nACGT\n+\nIIII\n")
    with pytest.raises(ErroDeUso, match="nome de par repetido: 'p'"):
        entradas.contar_pares(r1, r2, tmp_path)


def test_run_sem_filtro_recusa_nome_repetido_antes_da_saida(tmp_path, monkeypatch):
    for n, nomes in ((1, ["a", "b", "a"]), (2, ["a", "b", "a"])):
        escrever_fastq(tmp_path / f"R{n}.fq", nomes, sufixo=f"/{n}")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    saida = tmp_path / "saida"
    with pytest.raises(ErroDeUso, match="nome de par repetido"):
        pipeline.executar(tmp_path / "R1.fq", tmp_path / "R2.fq", saida)
    assert not saida.exists()


def test_preservar_recusa_disco_insuficiente_antes_de_criar_saida(tmp_path, monkeypatch):
    bact, virus = tmp_path / "b.fna", tmp_path / "v.fna"
    bact.write_text(f">chr\n{'ACGT' * 100}\n")
    virus.write_text(f">fago\n{'TTGA' * 50}\n")
    monkeypatch.setattr(mascara.disco, "livre", lambda saida: 1)
    saida = tmp_path / "idx"
    with pytest.raises(ErroDeUso, match="--preservar"):
        mascara.conferir_recursos(bact, [virus], saida)
    with pytest.raises(ErroDeUso, match="--preservar"):
        indice.construir("minimap2", bact, saida, preservar=[virus])
    assert not saida.exists()


def test_aviso_de_muitas_janelas_quando_o_limiar_e_baixo(tmp_path, monkeypatch, capsys):
    bact, virus = tmp_path / "b.fna", tmp_path / "v.fna"
    bact.write_text(f">chr\n{'ACGT' * 100}\n")
    virus.write_text(f">fago\n{'TTGA' * 50}\n")
    monkeypatch.setattr(mascara, "AVISO_JANELAS", 1)
    est = mascara.conferir_recursos(bact, [virus], tmp_path / "idx")
    err = capsys.readouterr().err
    assert "muitas janelas" in err and est["janelas"] == 3



def test_filtro_mantem_quimera_de_integracao_parcial(tmp_path):
    """100 pb perfeitos em 150 (66%) numa ponta, a outra sem alinhamento: a regra auxiliar sozinha não remove."""
    linhas = paf("integ/1", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60)
    contagem, saida = rodar_separar(tmp_path, ["integ"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 0) and "@integ/1" in saida


def test_filtro_remove_se_a_outra_ponta_tambem_alinha(tmp_path):
    """O auxiliar continua removendo quando as duas pontas têm evidência de hospedeiro."""
    linhas = [
        *paf("duo/1", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60),
        *paf("duo/2", qlen=150, qstart=0, qend=40, matches=40, blen=40, mapq=10),
    ]
    contagem, saida = rodar_separar(tmp_path, ["duo"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 1) and "@duo/1" not in saida


def test_filtro_principal_remove_mesmo_com_a_outra_ponta_viral(tmp_path):
    """Cobertura >= 70% em uma ponta remove o par, ainda que a outra não alinhe."""
    linhas = paf("longa/1", qlen=150, qstart=0, qend=120, matches=120, blen=120, mapq=60)
    contagem, saida = rodar_separar(tmp_path, ["longa"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 1) and "@longa/1" not in saida


def test_cabecalho_com_mate_illumina_e_ja_com_sufixo():
    assert filtro.cabecalho_com_mate("@READX 1:N:0:ATCACG\n", "/1") == "@READX/1 1:N:0:ATCACG\n"
    assert filtro.cabecalho_com_mate("@READX 2:N:0:ATCACG\n", "/2") == "@READX/2 2:N:0:ATCACG\n"
    assert filtro.cabecalho_com_mate("@READX/1 1:N:0\n", "/1") == "@READX/1 1:N:0\n"
    assert filtro.cabecalho_com_mate("@READX/1\n", "/1") == "@READX/1\n"


def test_filtro_illumina_mesmo_nome_parcial_com_secundario_mantem(tmp_path):
    """Mesmo QNAME Illumina, uma ponta com 66% (auxiliar) e um secundário: a outra não alinha, o par fica."""
    linhas = [
        *paf("integ", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60, tags="tp:A:P"),
        *paf("integ", qlen=150, qstart=10, qend=90, matches=80, blen=80, mapq=0, tags="tp:A:S"),
    ]
    # A regra antiga (contar linhas) removia este par; com atribuição por tipo, fica.
    assert filtro.par_alinha_ao_hospedeiro(linhas) is False
    contagem, saida = rodar_separar_illumina(tmp_path, ["integ"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 0) and "@integ 1:N:0:ATCACG" in saida


def test_filtro_illumina_mesmo_nome_duas_primarias_auxiliares_remove(tmp_path):
    """Duas linhas primárias com o mesmo QNAME Illumina = as duas pontas; o auxiliar remove."""
    linhas = [
        *paf("duo", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60, tags="tp:A:P"),
        *paf("duo", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60, tags="tp:A:P"),
    ]
    assert filtro.par_alinha_ao_hospedeiro(linhas) is True
    contagem, saida = rodar_separar_illumina(tmp_path, ["duo"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 1) and "@duo 1:N:0:ATCACG" not in saida


def test_filtro_secundario_na_mesma_ponta_com_sufixo_mantem(tmp_path):
    """Com /1, primário parcial + secundário na mesma ponta não conta como a outra ponta."""
    linhas = [
        *paf("integ/1", qlen=150, qstart=0, qend=100, matches=100, blen=100, mapq=60, tags="tp:A:P"),
        *paf("integ/1", qlen=150, qstart=10, qend=90, matches=80, blen=80, mapq=0, tags="tp:A:S"),
    ]
    assert filtro.par_alinha_ao_hospedeiro(linhas) is False
    contagem, saida = rodar_separar(tmp_path, ["integ"], [linhas], seq="A" * 150, qual="I" * 150)
    assert contagem == (1, 0) and "@integ/1" in saida


def _minimap2_consome_consultas(tmp_path):
    """Executável falso que lê os dois FASTQ de consulta (desbloqueia os FIFOs), não emite PAF e termina bem."""
    exe = tmp_path / "minimap2_falso"
    # Args do comando_mapear: -x sr -c -t N alvo consulta1 consulta2 -> $7 e $8 são as consultas. Terminar com exit 0.
    exe.write_text("#!/bin/sh\ncat \"$7\" >/dev/null\ncat \"$8\" >/dev/null\nexit 0\n")
    os.chmod(exe, 0o755)
    return exe


def test_alimentar_fastq_recusa_gz_truncado(tmp_path):
    r1 = tmp_path / "r1.fq.gz"
    with gzip.open(r1, "wt") as fh:
        for n in "abcde":
            fh.write(f"@{n}/1\nACGT\n+\nIIII\n")
    r1.write_bytes(r1.read_bytes()[: r1.stat().st_size // 2])
    dest = tmp_path / "out.fq"
    with pytest.raises(ErroDeExecucao, match="truncado ou corrompido"):
        filtro._alimentar_fastq(r1, "/1", dest)


def test_remover_recusa_gz_truncado_e_nao_aceita_o_par(tmp_path):
    """Um .gz truncado não pode silenciar o envio ao minimap2 e deixar o par passar como 'não é hospedeiro'."""
    r1 = tmp_path / "r1.fq.gz"
    r2 = tmp_path / "r2.fq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for n in range(8):
            f1.write(f"@p{n}/1\nACGTACGT\n+\nIIIIIIII\n")
            f2.write(f"@p{n}/2\nACGTACGT\n+\nIIIIIIII\n")
    r1.write_bytes(r1.read_bytes()[: max(20, r1.stat().st_size // 2)])
    inter = tmp_path / "inter"
    inter.mkdir()
    (tmp_path / "alvo.fa").write_text(">a\nACGTACGT\n")
    log = tmp_path / "mm.log"
    with pytest.raises(ErroDeExecucao, match="truncado ou corrompido|enviar as leituras"):
        filtro.remover(
            str(_minimap2_consome_consultas(tmp_path)), tmp_path / "alvo.fa",
            r1, r2, inter / "d1.fq.gz", inter / "d2.fq.gz", log)
    assert not (inter / "d1.fq.gz").exists()


def test_remover_repassa_a_falha_da_ferramenta_antes_do_erro_de_leitura(tmp_path):
    """Um minimap2 que sai com erro explica o PAF fora de ordem; a falha da ferramenta vem antes, não é escondida."""
    r1 = tmp_path / "r1.fq.gz"
    r2 = tmp_path / "r2.fq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for n in range(4):
            f1.write(f"@p{n}/1\nACGTACGT\n+\nIIIIIIII\n")
            f2.write(f"@p{n}/2\nACGTACGT\n+\nIIIIIIII\n")
    mm = tmp_path / "mm_quebra"
    linha = r'p%d/1\t8\t0\t8\t+\ta\t8\t0\t8\t8\t8\t60\ttp:A:P\n'
    mm.write_text("#!/bin/sh\ncat \"$7\" >/dev/null\ncat \"$8\" >/dev/null\n"
                  f"printf '{linha % 3}'\nprintf '{linha % 0}'\nexit 1\n")   # PAF fora de ordem (p3 antes de p0)
    os.chmod(mm, 0o755)
    inter = tmp_path / "inter"
    inter.mkdir()
    (tmp_path / "alvo.fa").write_text(">a\nACGTACGT\n")
    with pytest.raises(ErroDeExecucao) as e:
        filtro.remover(str(mm), tmp_path / "alvo.fa", r1, r2,
                       inter / "d1.fq.gz", inter / "d2.fq.gz", tmp_path / "mm.log")
    assert "código 1" in str(e.value) and "não segue a ordem" not in str(e.value)
    assert not (inter / "d1.fq.gz").exists()


def test_consultas_com_mate_grava_na_pasta_da_saida(tmp_path):
    r1 = escrever_fastq(tmp_path / "r1.fq", ["a", "b"], "/1")
    r2 = escrever_fastq(tmp_path / "r2.fq", ["a", "b"], "/2")
    pasta = tmp_path / "saida" / "intermediarios"
    with filtro.consultas_com_mate(r1, r2, pasta) as (consultas, estado):
        for c in consultas:
            assert Path(c).resolve().is_relative_to(pasta.resolve())
        assert any(pasta.glob("genein-mate-*"))

        def _drenar(caminho):
            with open(caminho) as fh:
                fh.read()
        t1 = threading.Thread(target=_drenar, args=(consultas[0],))
        t2 = threading.Thread(target=_drenar, args=(consultas[1],))
        t1.start()
        t2.start()
        t1.join()
        t2.join()
    assert estado["n1"] == 2 and estado["n2"] == 2 and not estado["erros"]


def test_consultas_fallback_grava_descomprimido_na_pasta_da_saida(tmp_path, monkeypatch):
    monkeypatch.setattr(filtro.os, "mkfifo", lambda *a, **k: (_ for _ in ()).throw(OSError("sem FIFO")))
    r1 = escrever_fastq(tmp_path / "r1.fq", ["a"], "/1", seq="ACGT", qual="IIII")
    r2 = escrever_fastq(tmp_path / "r2.fq", ["a"], "/2", seq="ACGT", qual="IIII")
    pasta = tmp_path / "saida" / "inter"
    with filtro.consultas_com_mate(r1, r2, pasta) as (consultas, estado):
        p1, p2 = map(Path, consultas)
        assert p1.is_file() and p2.is_file()
        assert p1.resolve().is_relative_to(pasta.resolve())
        assert p1.read_text().startswith("@a/1\n")
        assert estado["n1"] == 1 and estado["n2"] == 1


def test_bytes_montagem_e_modelo_com_sobrecarga_e_folga():
    """O modelo cobre os picos medidos do MEGAHIT e não recusa 10 M pares numa máquina de 16 GB."""
    # 2×150 pb; picos /usr/bin/time -v com os argumentos do Builder (10k, 100k, 1M, 3M)
    pontos = (
        (3_000_000, 33_660_928),
        (30_000_000, 228_483_072),
        (300_000_000, 670_289_920),
        (900_000_000, 2_593_583_104),
    )
    for bases, medido in pontos:
        assert memoria.bytes_montagem(bases) >= medido
    dez_m = memoria.bytes_montagem(10_000_000 * 2 * 150)
    assert dez_m < 16 * 10 ** 9          # modelo ~10,4 GB: não recusa numa máquina de 16 GB
    assert 16 * 10_000_000 * 2 * 150 > 16 * 10 ** 9  # a constante antiga de 16 B/base (~48 GB) recusaria


def test_conferir_montagem_10M_pares_em_16gb(tmp_path):
    r1 = escrever_fastq(tmp_path / "R1.fq", ["a"], seq="A" * 150, qual="I" * 150)
    livre = 16 * 10 ** 9
    portao = memoria.conferir_montagem(r1, 10_000_000, livre=livre)
    assert portao["estado"] == "passou"
    assert portao["estimado_bytes"] == memoria.bytes_montagem(3_000_000_000)
    assert portao["estimado_bytes"] < livre
    # só recusa se o modelo ultrapassar o que há disponível
    with pytest.raises(ErroDeUso, match="montagem"):
        memoria.conferir_montagem(r1, 10_000_000, livre=portao["estimado_bytes"] - 1)


def test_versao_igual_no_pacote_no_pyproject_e_na_citacao():
    import tomllib
    import genein_builder
    raiz = Path(__file__).resolve().parents[1]
    projeto = tomllib.loads((raiz / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    citacao = next(linha.split(":", 1)[1].strip() for linha in (raiz / "CITATION.cff").read_text(encoding="utf-8").splitlines()
                   if linha.startswith("version:"))
    assert genein_builder.__version__ == projeto == citacao


def test_interpretacao_independente_e_rastreabilidade(tmp_path):
    import json
    import time
    from genein_builder import __version__, catalogo
    assert catalogo.nomes().count("suino") == 1 and "porco" not in catalogo.nomes()
    assert "Suíno (Sus scrofa)" in "\n".join(catalogo.descrever())
    assert catalogo.pasta_padrao("porco").name == "porco"
    assert catalogo.pasta_padrao("suino").name == "suino"
    le = _leituras(90, 27)
    r = dict(_resumo_minimo(le, _fragmentos(3, 180)), versao=__version__, controle_negativo="CN",
             status="so_fragmentos", comando="teste")
    r["fragmentos"]["curtos_50_199"] = 3
    resumo.gravar(tmp_path, r)
    resumo.gravar_manifesto(tmp_path, __version__, time.time(), estado="concluido",
                            status=r["status"], comando=r["comando"])
    manifest = json.loads((tmp_path / "manifesto_execucao.json").read_text())
    dados = json.loads((tmp_path / "resumo.json").read_text())
    txt = (tmp_path / "RESUMO.txt").read_text()
    assert manifest["genein_builder"] == dados["versao"] == __version__ and __version__ in txt
    assert manifest["comando"] == dados["comando"]
    assert manifest["status"] == dados["status"] and "STATUS: so_fragmentos" in txt
    assert "63/90 (70,0%)" in txt and "27/90 (30,0%)" in txt
    assert "sem avaliação automática" in txt and "integração com o Gene-In é opcional" in txt
    assert "duplica registros" in txt and "não equivale à profundidade" in txt
    assert "não se aplica" in resumo._parte(0, 0)
