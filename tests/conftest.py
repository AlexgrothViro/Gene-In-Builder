"""A suíte roda também sem `pip install` (instalação sem conda): o pacote em src/ vale para este processo (pythonpath
no pyproject) e para os processos filhos que os testes iniciam (PYTHONPATH)."""
import os
from pathlib import Path

SRC = str(Path(__file__).resolve().parents[1] / "src")
os.environ["PYTHONPATH"] = os.pathsep.join(dict.fromkeys([SRC, *filter(None, os.environ.get("PYTHONPATH", "").split(os.pathsep))]))

# O instalar.sh sem conda guarda o minimap2 e o MEGAHIT fora do PATH (o comando `genein-builder` os acrescenta): os
# testes usam a mesma pasta, para não pular os testes com as ferramentas de verdade.
FERRAMENTAS = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share") / "genein-builder" / "bin"
if (FERRAMENTAS / "minimap2").exists():
    os.environ["PATH"] = os.pathsep.join([os.environ.get("PATH", ""), str(FERRAMENTAS)])
