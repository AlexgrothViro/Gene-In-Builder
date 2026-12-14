"""Correções antes da liberação (revisão de 05/12/2026): mitocôndria em índice próprio no `run`, portões do índice,
interrupção, entradas inválidas e textos."""
import gzip
import json
import random
import shutil

import pytest

from genein_builder import cli, disco, entradas, ferramentas, indice, lote, resumo
from genein_builder.erros import ErroDeUso, FiltroRemoveuTudo

COM_FERRAMENTAS = pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")),
                                     reason="minimap2 ou MEGAHIT ausente do PATH")
COMPLEMENTO = str.maketrans("ACGT", "TGCA")


def _aleatoria(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _gravar_pares(pasta, genomas, rng, sufixo=".fq.gz"):
    pares = []
    for nome, genoma, n in genomas:
        for i in range(n):
            p = rng.randrange(len(genoma) - 300)
            trecho = genoma[p:p + 300]
            pares.append((f"{nome}_{i}", trecho[:100], trecho[-100:].translate(COMPLEMENTO)[::-1]))
    rng.shuffle(pares)
    abrir = gzip.open if sufixo.endswith(".gz") else open
    with abrir(pasta / f"R1{sufixo}", "wt") as f1, abrir(pasta / f"R2{sufixo}", "wt") as f2:
        for nome, a, b in pares:
            f1.write(f"@{nome}/1\n{a}\n+\n{'I' * 100}\n")
            f2.write(f"@{nome}/2\n{b}\n+\n{'I' * 100}\n")


@COM_FERRAMENTAS
def test_mitocondrio_em_indice_proprio_tem_linha_propria_no_resumo(tmp_path):
    rng = random.Random(11)
    nuclear, mito, virus = _aleatoria(rng, 20000), _aleatoria(rng, 16000), _aleatoria(rng, 3000)
    (tmp_path / "nuclear.fna").write_text(f">chr1\n{nuclear}\n")
    (tmp_path / "mito.fna").write_text(f">NC_000000.1 mitocondrio\n{mito}\n")
    _gravar_pares(tmp_path, [("hosp", nuclear, 100), ("mito", mito, 60), ("virus", virus, 200)], rng)
    info = dict(acessos=["NC_000000.1"], bases=16000, origem="acrescentado")
    indice.construir(shutil.which("minimap2"), tmp_path / "nuclear.fna", tmp_path / "idx",
                     origem=dict(fasta="nuclear.fna", mitocondrio="NC_000000.1 acrescentado (teste)"),
                     mitocondrio=(tmp_path / "mito.fna", info))
    saida = tmp_path / "saida"
    assert cli.main(["run", "-1", str(tmp_path / "R1.fq.gz"), "-2", str(tmp_path / "R2.fq.gz"), "-o", str(saida),
                     "--hospedeiro", str(tmp_path / "idx")]) == 0
    filtro = {e["motivo"]: e["pares_removidos"] for e in json.loads((saida / "resumo.json").read_text())
              ["leituras"]["filtro"]}
    assert filtro["hospedeiro"] == 100 and filtro["mitocôndrio do hospedeiro"] == 60
    texto = (saida / "RESUMO.txt").read_text()
    assert "removidos por alinhamento a mitocôndrio do hospedeiro: 60/360 (16,7%)" in texto
    assert "mitocôndrio: NC_000000.1 acrescentado (teste)" in texto


@COM_FERRAMENTAS
def test_so_phix_o_portao_do_filtro_diz_o_motivo(tmp_path):
    rng = random.Random(3)
    _gravar_pares(tmp_path, [("virus", _aleatoria(rng, 3000), 200)], rng)
    saida = tmp_path / "saida"
    assert cli.main(["run", "-1", str(tmp_path / "R1.fq.gz"), "-2", str(tmp_path / "R2.fq.gz"), "-o", str(saida)]) == 0
    texto = (saida / "RESUMO.txt").read_text()
    assert "verificação de memória do filtro: NÃO APLICADO (só o PhiX embutido, 5386 pb)" in texto
    assert "NÃO APLICADO (sem filtro)" not in texto.split("verificação de memória do filtro:")[1].split("\n")[0]


def test_interrupcao_no_run_tira_os_intermediarios(tmp_path, monkeypatch, capsys):
    rng = random.Random(1)
    _gravar_pares(tmp_path, [("virus", _aleatoria(rng, 3000), 20)], rng)
    from genein_builder import pipeline
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda c: {"minimap2": "minimap2",
                                                                          "megahit": "/usr/bin/megahit"})
    monkeypatch.setattr(pipeline, "_filtrar", lambda *a: (_ for _ in ()).throw(KeyboardInterrupt))
    monkeypatch.setattr(pipeline.referencias, "indice_phix", lambda *a: tmp_path / "phix.mmi")
    saida = tmp_path / "saida"
    assert cli.main(["run", "-1", str(tmp_path / "R1.fq.gz"), "-2", str(tmp_path / "R2.fq.gz"), "-o", str(saida)]) == 130
    assert not (saida / "intermediarios").exists() and (saida / "logs").is_dir()
    assert json.loads((saida / "manifesto_execucao.json").read_text())["estado"] == "interrompido"
    assert "manifesto" in capsys.readouterr().err


def test_indice_recusa_por_disco_antes_de_criar_a_pasta(tmp_path, monkeypatch):
    fasta = tmp_path / "g.fna"
    fasta.write_text(">a\n" + "ACGT" * 1000 + "\n")
    monkeypatch.setattr(disco, "livre", lambda destino: 1000)
    with pytest.raises(ErroDeUso, match="livres no disco"):
        indice.construir("minimap2", fasta, tmp_path / "idx")
    assert not (tmp_path / "idx").exists()


def test_indice_que_falha_ou_e_interrompido_nao_deixa_residuo(tmp_path, monkeypatch, capsys):
    fasta = tmp_path / "g.fna"
    fasta.write_text(">a\n" + "ACGT" * 1000 + "\n>b\n" + "TTGA" * 1000 + "\n")
    chamadas = []

    def rodar(argv, log):
        chamadas.append(argv)
        if len(chamadas) == 2:
            raise KeyboardInterrupt
        open(argv[argv.index("-d") + 1], "wb").close()

    monkeypatch.setattr(ferramentas, "rodar", rodar)
    with pytest.raises(KeyboardInterrupt):
        indice.construir("minimap2", fasta, tmp_path / "idx", partes=2)
    assert not (tmp_path / "idx").exists()
    assert "mais lento" in capsys.readouterr().err                   # aviso das partes
    assert "não existe" not in cli.INTERROMPIDO["indice"] and "manifesto" not in cli.INTERROMPIDO["indice"]


@pytest.mark.parametrize("conteudo", [">p\n" + "MKVLAAGIVGLLLAHQSERTW" * 20 + "\n", ">n\n" + "N" * 500 + "\n"])
def test_fasta_que_nao_e_dna_e_recusado(tmp_path, conteudo):
    fasta = tmp_path / "x.fna"
    fasta.write_text(conteudo)
    with pytest.raises(ErroDeUso, match="não parece DNA"):
        indice.construir("minimap2", fasta, tmp_path / "idx")
    assert not (tmp_path / "idx").exists()


def test_indices_json_sem_indices_e_recusado(tmp_path):
    (tmp_path / "idx").mkdir()
    (tmp_path / "idx" / "indices.json").write_text(json.dumps(dict(indices=[], conferencia={})))
    with pytest.raises(ErroDeUso, match="não lista nenhum índice"):
        entradas.resolver_indices([tmp_path / "idx"])


def test_saida_que_nao_da_para_criar_e_erro_de_uso(tmp_path):
    (tmp_path / "arquivo").write_text("")
    with pytest.raises(ErroDeUso, match="não é uma pasta"):
        entradas.conferir_saida(tmp_path / "arquivo" / "saida")


def test_gzip_truncado_sai_com_2(tmp_path, capsys):
    rng = random.Random(2)
    _gravar_pares(tmp_path, [("v", _aleatoria(rng, 3000), 2000)], rng)
    dados = (tmp_path / "R1.fq.gz").read_bytes()
    (tmp_path / "R1.fq.gz").write_bytes(dados[:len(dados) // 2])
    assert entradas.contar_pares is not None
    with pytest.raises(ErroDeUso, match="truncado"):
        entradas.contar_pares(tmp_path / "R1.fq.gz", tmp_path / "R2.fq.gz", tmp_path)


def test_r1_e_r2_trocados_avisam(tmp_path, capsys):
    (tmp_path / "a.fq").write_text("@x 2:N:0:1\nACGT\n+\nIIII\n")
    (tmp_path / "b.fq").write_text("@x 1:N:0:1\nACGT\n+\nIIII\n")
    entradas.conferir_pares(tmp_path / "a.fq", tmp_path / "b.fq")
    assert "parecem trocados" in capsys.readouterr().err
    entradas.conferir_pares(tmp_path / "b.fq", tmp_path / "a.fq")
    assert capsys.readouterr().err == ""


def test_controle_negativo_com_controle_de_terminal_e_recusado(tmp_path, capsys):
    assert cli.main(["run", "-1", "a", "-2", "b", "-o", str(tmp_path / "s"), "--controle-negativo", "agua\x1b[31m"]) == 2
    assert "uma linha" in capsys.readouterr().err and not (tmp_path / "s").exists()


def test_erros_sem_sequencias_de_controle(tmp_path, capsys):
    assert cli.main(["run", "-1", str(tmp_path / "x\x1b[2J.fq"), "-2", "b", "-o", str(tmp_path / "s")]) == 2
    err = capsys.readouterr().err
    assert "\x1b" not in err and "\\x1b[2J" in err


def test_textos_da_cli(capsys):
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    ajuda = capsys.readouterr().out
    assert "--sem-phix" in ajuda and "--remocao-esperada" in ajuda and "--sem-mito" in ajuda
    assert "mostra a versão" in ajuda and "show program" not in ajuda
    with pytest.raises(SystemExit):
        cli.main(["run", "-h"])
    assert "O PhiX já vem embutido" in capsys.readouterr().out


def test_lote_registra_as_contagens_quando_o_filtro_remove_tudo(tmp_path, monkeypatch, capsys):
    for nome in ("in/a_R1.fq", "in/a_R2.fq", "in/solto_R1.fq"):
        (tmp_path / nome).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / nome).write_text("")
    monkeypatch.setattr(lote.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    r = dict(leituras=dict(pares_entrada=10))

    def executar(*a):
        raise FiltroRemoveuTudo("STATUS falhou: o filtro removeu todos os 10 pares", r)

    monkeypatch.setattr(lote.pipeline, "executar", executar)
    saida = tmp_path / "s"
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "-o", str(saida)]) == 1
    linhas = [l.split("\t") for l in (saida / "lote.tsv").read_text().splitlines()]
    cab = linhas[0]
    a = dict(zip(cab, linhas[1]))
    assert (a["situacao"], a["status"], a["pares_entrada"], a["pares_removidos"]) == ("falhou", "falhou", "10", "10")
    solto = dict(zip(cab, linhas[2]))
    assert solto["amostra"] == "solto_R1.fq" and solto["situacao"] == "fora_sem_par"


def test_lote_interrompido_lista_as_que_nao_comecaram(tmp_path, monkeypatch):
    for nome in ("in/a_R1.fq", "in/a_R2.fq", "in/b_R1.fq", "in/b_R2.fq", "in/c_R1.fq", "in/c_R2.fq"):
        (tmp_path / nome).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / nome).write_text("")
    monkeypatch.setattr(lote.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(lote.pipeline, "executar", lambda *a: (_ for _ in ()).throw(KeyboardInterrupt))
    saida = tmp_path / "s"
    assert cli.main(["lote", "--pasta", str(tmp_path / "in"), "-o", str(saida)]) == 130
    situacoes = [l.split("\t")[:2] for l in (saida / "lote.tsv").read_text().splitlines()[1:]]
    assert situacoes == [["a", "interrompida"], ["b", "nao_iniciada"], ["c", "nao_iniciada"]]


def test_resumo_falhou_sem_produtos():
    r = dict(versao="x", status="falhou", alertas=["STATUS falhou: nada sobrou"], referencias=[],
             leituras=dict(pares_entrada=5, filtro=[dict(motivo="hospedeiro", indices=["i"], pares_entrada=5,
                                                          pares_removidos=5)],
                           pares_filtrados=0, pares_montados=0, pares_nao_montados=0),
             contigs=None, fragmentos=None, arquivos=dict(manifesto="manifesto_execucao.json", logs="logs/"))
    texto = resumo.texto(r)
    assert "STATUS: falhou" in texto and "MONTAGEM: não executada" in texto and "COMPATIBILIDADE" not in texto
