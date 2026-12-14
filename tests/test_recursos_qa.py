"""Pisos operacionais e visibilidade de risco; simulação de informação, sem esgotar RAM."""
import pytest
from genein_builder import cli, memoria, pipeline
from genein_builder.erros import ErroDeUso


def test_windows_nativo_informa_requisito_wsl2(monkeypatch, capsys):
    monkeypatch.setattr(cli.sys, "platform", "win32")

    assert cli.main(["--help"]) == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "No Windows, execute pelo WSL2." in captured.err


def test_memoria_zero_nao_e_confundida_com_desconhecida():
    with pytest.raises(ErroDeUso):
        memoria.conferir(1, "etapa", livre=0)
    with pytest.raises(ErroDeUso):
        memoria.limite_megahit(livre=0)


def test_sem_filtro_recusa_minimo_operacional_antes_da_saida(tmp_path, monkeypatch, capsys):
    for n in (1, 2):
        (tmp_path / f"R{n}.fq").write_text(f"@a/{n}\nACGT\n+\nIIII\n")
    monkeypatch.setattr(pipeline.ferramentas, "localizar_todos", lambda caminhos: {n: n for n in caminhos})
    monkeypatch.setattr(memoria, "disponivel", lambda: 1_048_576)
    saida = tmp_path / "saida"
    assert cli.main(["run", "-1", str(tmp_path / "R1.fq"), "-2", str(tmp_path / "R2.fq"), "-o", str(saida)]) == 2
    assert "mínimo operacional" in capsys.readouterr().err and not saida.exists()


def test_terminal_destaca_sem_registros(monkeypatch, capsys):
    monkeypatch.setattr(pipeline, "executar", lambda *a: dict(status="sem_registros",
        leituras=dict(pares_nao_montados=0, pares_entrada=59, pares_filtrados=59, filtro=[]), contigs=dict(total=0),
        fragmentos=dict(curtos_50_199=0)))
    assert cli.main(["run", "-1", "R1", "-2", "R2", "-o", "nova"]) == 0
    out = capsys.readouterr()
    assert "STATUS: sem_registros" in out.out and "AVISO" in out.err
    assert "não estabelece ausência de vírus" in out.err
    assert "FASTA viral do exemplo" not in out.err
    assert "Nenhum filtro foi aplicado" in out.err and "índices de filtragem" not in out.err


def test_sem_registros_com_filtro_indica_revisao_dos_indices():
    from genein_builder import resumo
    msg = resumo.explicar_sem_registros(dict(pares_entrada=59, pares_filtrados=20, filtro=[{"motivo": "teste"}]))
    assert "índices de filtragem selecionados" in msg
    assert "Nenhum filtro foi aplicado" not in msg and "não estabelece ausência" in msg


def test_ajuda_e_erro_basico_em_portugues(capsys):
    with pytest.raises(SystemExit) as e:
        cli.main([])
    assert e.value.code == 2
    assert "faltam argumentos obrigatórios" in capsys.readouterr().err
    with pytest.raises(SystemExit) as e:
        cli.main(["indice", "--help"])
    ajuda = capsys.readouterr().out
    assert e.value.code == 0 and "mostra esta ajuda" in ajuda and "threads do minimap2" in ajuda
    with pytest.raises(SystemExit) as e:
        cli.main(["run", "-1", "a", "-2", "b", "-o", "s", "--hospedeiro"])
    err = capsys.readouterr().err
    assert e.value.code == 2 and "espera pelo menos um argumento" in err
    assert "expected at least one argument" not in err


def test_indice_recusa_antes_de_criar_a_pasta_quando_a_parte_nao_cabe(tmp_path, monkeypatch):
    from genein_builder import indice
    fasta = tmp_path / "genoma.fna"
    fasta.write_text(">a\n" + "ACGT" * 2500 + "\n>b\n" + "TTGA" * 2500 + "\n")
    tamanhos = indice.comprimentos(fasta)
    duas_partes = memoria.bytes_indice(10_000)
    # Cabe numa parte de 10 kb (com a folga de 80% da escolha automática), não nas 20 kb de uma parte só: a
    # mensagem sugere --partes 2 e diz que o `run` fica mais lento.
    grandes = [1_000_000_000, 1_000_000_000]
    with pytest.raises(ErroDeUso, match="com --partes 1 .*Use --partes 2 .*mais lento"):
        indice.conferir_memoria(grandes, 1, livre=9_500_000_000)
    with pytest.raises(ErroDeUso, match="Nem dividido cabe"):          # 2 partes caberiam, mas não em 80%
        indice.conferir_memoria(grandes, 1, livre=7_500_000_000)
    assert indice.conferir_memoria(tamanhos, 2, livre=duas_partes) == duas_partes
    # Nem uma sequência sozinha cabe; com a escolha automática, a mensagem não cita um --partes não pedido.
    with pytest.raises(ErroDeUso, match="Nem dividido cabe") as e:
        indice.conferir_memoria(tamanhos, 2, livre=1, automatico=True)
    assert "escolhido automaticamente" in str(e.value) and "--partes 2" not in str(e.value)
    # Sem como medir, não recusa.
    monkeypatch.setattr(memoria, "disponivel", lambda: None)
    assert indice.conferir_memoria(tamanhos, 1) == memoria.bytes_indice(20_000)
    monkeypatch.setattr(memoria, "disponivel", lambda: 1)
    destino = tmp_path / "indice"
    with pytest.raises(ErroDeUso):
        indice.construir("minimap2", fasta, destino)
    assert not destino.exists()


def test_estimativa_do_indice_cobre_as_medidas():
    # Picos medidos (minimap2 2.28, genomas aleatórios): 25 Mb 209 MB, 100 Mb 714 MB, 400 Mb 2,76 GB.
    for bases, pico in ((25_000_000, 209_219_584), (100_000_000, 714_141_696), (400_000_000, 2_755_620_864)):
        assert memoria.bytes_indice(bases) >= pico
