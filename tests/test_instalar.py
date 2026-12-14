"""instalar.sh: sintaxe, ajuda e hashes fixos. A instalação de verdade baixa da internet e não roda na suíte."""
import re
import subprocess
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "instalar.sh"


def test_sintaxe_e_ajuda():
    subprocess.run(["bash", "-n", str(SCRIPT)], check=True)
    ajuda = subprocess.run(["bash", str(SCRIPT), "--help"], capture_output=True, text=True, check=True).stdout
    assert "--sem-conda" in ajuda and "--remover" in ajuda


def test_versoes_e_hashes_fixos():
    texto = SCRIPT.read_text()
    assert "minimap2/releases/download/v2.28/" in texto and "megahit/releases/download/v1.2.9/" in texto
    assert len(re.findall(r'_SHA256="[0-9a-f]{64}"', texto)) == 3


def test_opcao_desconhecida_recusa():
    r = subprocess.run(["bash", str(SCRIPT), "--xyz"], capture_output=True, text=True)
    assert r.returncode == 1 and "opção desconhecida" in r.stderr


def test_atalho_windows_com_nome_simples_e_caminho_entre_aspas(tmp_path):
    # Executa o gerador sem acionar o instalador nem consultar a área de trabalho real.
    funcoes = SCRIPT.read_text().rsplit('\nmain "$@"', 1)[0]
    assert funcoes != SCRIPT.read_text()
    script = tmp_path / "gerar-atalho.sh"
    script.write_text(funcoes + '\nWSL_DISTRO_NAME="$1" atalho_windows "/pasta teste/abrir-tela" "$2"\n')
    destino = tmp_path / "Área de Trabalho"
    destino.mkdir()
    bat = destino / "Gene-In Builder.bat"
    for nome, selecao in [("Ubuntu-24.04", "-d Ubuntu-24.04 "), ("Meu Ubuntu", '-d "Meu Ubuntu" '), ("", "")]:
        subprocess.run(["bash", str(script), nome, str(destino)], check=True)
        assert bat.read_bytes() == (b'@echo off\r\n"%SystemRoot%\\System32\\wsl.exe" ' + selecao.encode()
                                    + b'-e "/pasta teste/abrir-tela"\r\n')
