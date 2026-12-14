"""Regressões de segurança local, só sandboxes tmp_path; sem executar payload de shell."""
import concurrent.futures
import os
import stat

import pytest

from genein_builder import entradas, indice, montagem, resumo, seguranca
from genein_builder.erros import ErroDeUso


@pytest.mark.parametrize("nome", ["R$(touch_MARCADOR).gz", "R;marcador.gz", "R 1.gz", "R,1.gz", "R'1.gz", "R`id`.gz"])
@pytest.mark.parametrize("alvo", ["r1", "r2", "pasta", "megahit"])
def test_megahit_recusa_metacaracteres_antes_do_externo(tmp_path, monkeypatch, nome, alvo):
    argumentos = dict(megahit="megahit", r1=tmp_path / "R1.fq", r2=tmp_path / "R2.fq",
                      pasta=tmp_path / "saida", log=tmp_path / "log")
    argumentos[alvo] = tmp_path / nome
    monkeypatch.setattr(montagem.ferramentas, "rodar", lambda *a: pytest.fail("executou caminho inseguro"))
    with pytest.raises(ErroDeUso, match="segurança"):
        montagem.montar(**argumentos)
    assert not (tmp_path / "MARCADOR").exists()


def test_megahit_operandos_com_hifen_viram_absolutos(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    comandos = []
    monkeypatch.setattr(montagem.ferramentas, "rodar", lambda comando, log: comandos.append(comando))
    montagem.montar("megahit", "-R1.fq.gz", "-R2.fq.gz", "-saida", "log")
    c = comandos[0]
    for opcao, nome in (("-1", "-R1.fq.gz"), ("-2", "-R2.fq.gz"), ("-o", "-saida")):
        assert c[c.index(opcao) + 1] == str(tmp_path / nome)


@pytest.mark.parametrize("ancestral", [False, True])
def test_limpeza_recusa_raiz_ou_ancestral_symlink(tmp_path, ancestral):
    vitima = tmp_path / "vitima"
    vitima.mkdir()
    (vitima / "dado").write_text("intacto")
    if ancestral:
        (vitima / "megahit").mkdir()
        (vitima / "megahit" / "dado").write_text("intacto")
    link = tmp_path / "link"
    link.symlink_to(vitima, target_is_directory=True)
    with pytest.raises(OSError):
        montagem.limpar_intermediarios(link / "megahit" if ancestral else link)
    assert (vitima / "dado").read_text() == "intacto"
    if ancestral:
        assert (vitima / "megahit" / "dado").read_text() == "intacto"


def test_limpeza_ancorada_nao_segue_troca_da_raiz(tmp_path, monkeypatch):
    inter = tmp_path / "saida" / "intermediarios"
    pasta = inter / "megahit"
    pasta.mkdir(parents=True)
    (pasta / "descartavel").write_text("a")
    vitima = tmp_path / "vitima"
    vitima.mkdir()
    (vitima / "dado").write_text("intacto")
    original = os.open
    def trocar(nome, flags, *a, **kw):
        if nome == "megahit" and kw.get("dir_fd") is not None:
            pasta.rename(inter / "movida")
            pasta.symlink_to(vitima, target_is_directory=True)
        return original(nome, flags, *a, **kw)
    with seguranca.diretorio_fd(inter) as fd:
        monkeypatch.setattr(os, "open", trocar)
        with pytest.raises(OSError):
            montagem.limpar_intermediarios(pasta, inter_fd=fd, saida=tmp_path / "saida")
    assert (vitima / "dado").read_text() == "intacto"
    assert (inter / "movida" / "descartavel").exists()


def test_limpeza_remove_link_filho_sem_tocar_alvo(tmp_path):
    pasta = tmp_path / "megahit"
    pasta.mkdir()
    vitima = tmp_path / "dado_usuario"
    vitima.write_text("intacto")
    (pasta / "link").symlink_to(vitima)
    (pasta / "final.contigs.fa").write_text(">a\nACGT\n")
    montagem.limpar_intermediarios(pasta)
    assert vitima.read_text() == "intacto"
    assert [x.name for x in pasta.iterdir()] == ["final.contigs.fa"]


def test_atomico_nao_toca_temporario_preplantado_nem_destino_symlink(tmp_path):
    vitima = tmp_path / "vitima"
    vitima.write_text("intacto")
    p = tmp_path / "manifesto.json"
    antigo = tmp_path / f".manifesto.json.{os.getpid()}.tmp"
    antigo.symlink_to(vitima)
    p.symlink_to(vitima)
    resumo.escrever_atomico(p, "novo")
    assert vitima.read_text() == "intacto"
    assert p.read_text() == "novo" and not p.is_symlink()
    assert stat.S_IMODE(p.stat().st_mode) == 0o600


def test_atomico_concorrente_so_publica_conteudo_completo(tmp_path):
    p = tmp_path / "manifesto.json"
    textos = [str(i) * 10000 for i in range(8)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(lambda texto: resumo.escrever_atomico(p, texto), textos))
    assert p.read_text() in textos
    assert not list(tmp_path.glob("*.tmp"))


def test_destino_privado_novo_e_nao_reutilizado(tmp_path):
    p = seguranca.criar_diretorio(tmp_path / "privado")
    assert stat.S_IMODE(p.stat().st_mode) == 0o700
    with pytest.raises(ErroDeUso, match="NOVA"):
        seguranca.criar_diretorio(p)
    with pytest.raises(ErroDeUso):
        entradas.conferir_saida(p)


def test_pasta_acima_do_destino_pode_ser_link_mas_o_destino_nao(tmp_path):
    real = tmp_path / "real"
    real.mkdir()
    (tmp_path / "atalho").symlink_to(real, target_is_directory=True)
    p = seguranca.criar_diretorio(tmp_path / "atalho" / "saida")
    assert p == real.resolve() / "saida" and p.is_dir() and not p.is_symlink()
    (tmp_path / "atalho" / "link_saida").symlink_to(real / "saida", target_is_directory=True)
    with pytest.raises(ErroDeUso, match="NOVA"):
        seguranca.criar_diretorio(tmp_path / "atalho" / "link_saida")
    with pytest.raises(ErroDeUso):
        entradas.conferir_saida(tmp_path / "atalho" / "link_saida")


def test_indice_nao_sobrescreve_pasta_ou_link_preexistente(tmp_path):
    fa = tmp_path / "f.fa"
    fa.write_text(">a\nAAAA\n")
    destino = tmp_path / "partes"
    destino.mkdir()
    vitima = tmp_path / "vitima"
    vitima.write_text("intacto")
    (destino / "parte1.fna").symlink_to(vitima)
    with pytest.raises(ErroDeUso):
        indice.dividir_fasta(fa, destino, 1)
    with pytest.raises(ErroDeUso):
        indice.construir("minimap2", fa, destino)
    assert vitima.read_text() == "intacto"
