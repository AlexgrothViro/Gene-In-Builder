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
