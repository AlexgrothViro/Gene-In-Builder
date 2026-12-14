"""Correções da revisão de QA de 01/12/2026 (Builder 1.0.1): índice cortado, cgroup, interrupção e erros."""
import json
import shutil
import struct
import subprocess
import sys
import time

import pytest

from genein_builder import cli, entradas, ferramentas, memoria
from genein_builder.erros import ErroDeUso

MMI_SR = b"MMI\x02" + struct.pack("<2I", 11, 21)


def pasta_de_indice(tmp_path, conteudo=MMI_SR + b"x" * 100, com_conferencia=True):
    pasta = tmp_path / "idx"
    pasta.mkdir()
    (pasta / "parte1.mmi").write_bytes(conteudo)
    dados = {"indices": ["parte1.mmi"]}
    if com_conferencia:
        dados["conferencia"] = {"parte1.mmi": {"bytes": len(conteudo),
                                               "sha256": entradas.sha256_arquivo(pasta / "parte1.mmi")}}
    (pasta / "indices.json").write_text(json.dumps(dados))
    return pasta


def test_indice_inteiro_passa_na_conferencia(tmp_path):
    pasta = pasta_de_indice(tmp_path)
    assert entradas.resolver_indices([str(pasta)]) == [(pasta / "parte1.mmi").resolve()]


@pytest.mark.parametrize("dano", ["cortado", "trocado"])
def test_indice_cortado_ou_trocado_e_recusado_antes_da_saida(tmp_path, dano):
    pasta = pasta_de_indice(tmp_path)
    parte = pasta / "parte1.mmi"
    dados = parte.read_bytes()
    parte.write_bytes(dados[: len(dados) * 9 // 10] if dano == "cortado" else dados[:-1] + b"y")
    with pytest.raises(ErroDeUso, match="não confere com indices.json"):
        entradas.resolver_indices([str(pasta)])


def test_indice_antigo_sem_conferencia_segue_com_aviso(tmp_path, capsys):
    pasta = pasta_de_indice(tmp_path, com_conferencia=False)
    assert entradas.resolver_indices([str(pasta)])
    assert "conferência de integridade" in capsys.readouterr().err


def test_indices_json_ilegivel_vira_erro_de_uso(tmp_path):
    pasta = pasta_de_indice(tmp_path)
    (pasta / "indices.json").write_text("isto não é json")
    with pytest.raises(ErroDeUso, match="ilegível ou danificado"):
        entradas.resolver_indices([str(pasta)])


def test_memoria_disponivel_respeita_o_limite_do_cgroup(tmp_path, monkeypatch):
    raiz = tmp_path / "cgroup"
    (raiz / "job").mkdir(parents=True)
    (raiz / "job" / "memory.max").write_text(f"{300 * 1024**2}\n")
    (raiz / "job" / "memory.current").write_text(f"{100 * 1024**2}\n")
    proprio = tmp_path / "self_cgroup"
    proprio.write_text("0::/job\n")
    meminfo = tmp_path / "meminfo"
    meminfo.write_text(f"MemAvailable: {11 * 1024**2} kB\n")      # 11 GB livres na máquina
    monkeypatch.setattr(memoria, "MEMINFO", meminfo)
    monkeypatch.setattr(memoria, "CGROUP_RAIZ", raiz)
    monkeypatch.setattr(memoria, "CGROUP_PROPRIO", proprio)
    assert memoria.disponivel() == 200 * 1024**2
    (raiz / "job" / "memory.max").write_text("max\n")
    assert memoria.disponivel() == 11 * 1024**3


def test_encerrar_ativos_mata_o_grupo_do_programa_externo(tmp_path):
    log = tmp_path / "log"
    # O filho ignora SIGTERM, como um programa que demora a sair: precisa cair no SIGKILL do grupo.
    processo = ferramentas.iniciar(["bash", "-c", "trap '' TERM; sleep 60 & wait"], log)
    time.sleep(0.3)
    ferramentas.encerrar_ativos(espera=1)
    assert processo.poll() is not None
    assert not ferramentas.ATIVOS
    time.sleep(0.3)
    estados = subprocess.run(["ps", "-o", "stat=", "-g", str(processo.pid)], capture_output=True, text=True).stdout
    # Um zumbi já morreu; só espera o processo 1 recolhê-lo (num contêiner isso pode demorar).
    assert [s for s in estados.split() if not s.startswith("Z")] == []


def test_erros_de_sistema_viram_mensagem_curta(tmp_path, monkeypatch, capsys):
    def falha(_a, _comando):
        raise PermissionError(13, "Permissão negada", str(tmp_path / "pai" / ".genein-nomes"))
    monkeypatch.setattr(cli, "_rodar", falha)
    assert cli.main(["indice", "--fasta", "x.fna", "-o", str(tmp_path / "o")]) == 1
    err = capsys.readouterr().err
    assert err.startswith("erro:") and "Traceback" not in err


def test_interrupcao_encerra_e_sai_com_130(tmp_path, monkeypatch, capsys):
    chamadas = []
    monkeypatch.setattr(ferramentas, "encerrar_ativos", lambda: chamadas.append(True))
    def interrompe(_a, _comando):
        raise KeyboardInterrupt
    monkeypatch.setattr(cli, "_rodar", interrompe)
    assert cli.main(["indice", "--fasta", "x.fna", "-o", str(tmp_path / "o")]) == 130
    assert chamadas and "interrompido" in capsys.readouterr().err


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")), reason="minimap2/MEGAHIT ausentes")
def test_indice_real_cortado_e_recusado_pelo_run(tmp_path):
    import random
    random.seed(4)
    genoma = "".join(random.choice("ACGT") for _ in range(200_000))
    (tmp_path / "h.fna").write_text(">h\n" + genoma + "\n")
    assert cli.main(["indice", "--fasta", str(tmp_path / "h.fna"), "-o", str(tmp_path / "idx")]) == 0
    parte = tmp_path / "idx" / "parte1.mmi"
    parte.write_bytes(parte.read_bytes()[: parte.stat().st_size * 9 // 10])
    leituras = "".join(f"@r{i}/1\n{genoma[i*100:i*100+100]}\n+\n{'I'*100}\n" for i in range(50))
    (tmp_path / "R1.fq").write_text(leituras)
    (tmp_path / "R2.fq").write_text(leituras.replace("/1\n", "/2\n"))
    codigo = subprocess.run([sys.executable, "-m", "genein_builder.cli", "run", "-1", str(tmp_path / "R1.fq"),
                             "-2", str(tmp_path / "R2.fq"), "--hospedeiro", str(tmp_path / "idx"),
                             "-o", str(tmp_path / "saida")], capture_output=True, text=True)
    assert codigo.returncode == 2, codigo.stderr
    assert "não confere com indices.json" in codigo.stderr
    assert not (tmp_path / "saida").exists()


def test_mmi_avulso_cortado_tambem_e_recusado(tmp_path):
    pasta = pasta_de_indice(tmp_path)
    parte = pasta / "parte1.mmi"
    parte.write_bytes(parte.read_bytes()[:-10])
    with pytest.raises(ErroDeUso, match="não confere com indices.json"):
        entradas.resolver_indices([str(parte)])


def test_mmi_avulso_sem_indices_json_avisa(tmp_path, capsys):
    (tmp_path / "solto.mmi").write_bytes(MMI_SR)
    assert entradas.resolver_indices([str(tmp_path / "solto.mmi")])
    assert "não é conferida" in capsys.readouterr().err
