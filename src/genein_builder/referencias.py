"""Referências de cada execução: o PhiX embutido, a origem dos índices usados e os alertas de remoção.

O PhiX (phiX174, GCF_000819615.1 / NC_001422.1, 5.386 pb) vem dentro do pacote, conferido pelo md5 oficial do NCBI
(`md5checksums.txt` da montagem), e entra como contaminante em toda execução, salvo com `--sem-phix`: é o controle de
sequenciamento da Illumina. Num estudo de Microviridae, use `--sem-phix`, porque ele removeria sinal real.

A origem de cada índice vem do `indices.json` (gravada pelo `indice` e pelo `catalogo` a partir desta versão): FASTA,
SHA-256, acesso e md5 do NCBI, FASTA preservados. O RESUMO declara tudo isso em toda execução.
"""
import hashlib
import json
from pathlib import Path

from . import ferramentas
from .erros import ErroDeExecucao, ErroDeUso

PHIX = dict(acesso="GCF_000819615.1", sequencia="NC_001422.1", nome="Escherichia phage phiX174", bases=5386,
            md5="f5d1109dd4fb01f4cd70570c8c9dbef4",
            arquivo=Path(__file__).resolve().parent / "dados" / "phix_GCF_000819615.1_genomic.fna.gz")
MOTIVO_PHIX = "PhiX"
MOTIVO_MITO = "mitocôndrio do hospedeiro"
ALERTA_REMOCAO = 0.99            # limiar convencional, não calibrado em dado real: acima dele, só alerta; 100% é falha

# Mitocôndrias curadas por espécie (decisão do orientador): a sequência RefSeq vem dentro do pacote, extraída de
# mitochondrion.1.1.genomic.fna.gz da release 238 do RefSeq (md5 do arquivo c7b9e78f78e5895e7df48340907fa79c,
# conferido com o catálogo da release em 05/12/2026), e é conferida pelo md5 da sequência (maiúsculas, sem quebras).
_DADOS = Path(__file__).resolve().parent / "dados"
_FONTE_MITO = "RefSeq release 238, mitochondrion.1.1.genomic.fna.gz"
MITOCONDRIOS = {
    "humano": dict(acesso="NC_012920.1", nome="Homo sapiens mitochondrion", bases=16569,
                   md5_sequencia="c68f52674c9fb33aef52dcf399755519", fonte=_FONTE_MITO,
                   arquivo=_DADOS / "mito_NC_012920.1.fna.gz"),
    "porco": dict(acesso="NC_000845.1", nome="Sus scrofa mitochondrion", bases=16613,
                  md5_sequencia="8401891f01996eeeaf8fa3b710dfed4b", fonte=_FONTE_MITO,
                  arquivo=_DADOS / "mito_NC_000845.1.fna.gz"),
}


def md5_arquivo(caminho):
    h = hashlib.md5()
    with open(caminho, "rb") as fh:
        for pedaco in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(pedaco)
    return h.hexdigest()


def registros_fasta(fasta):
    """(cabeçalho sem '>', sequência) de um FASTA, gzip ou não, um registro por vez."""
    from .mascara import registros
    return registros(fasta)


def mitocondrio_curado(especie, destino):
    """Grava em `destino` a mitocôndria curada de `especie`, depois de conferir o md5 da sequência; devolve o caminho."""
    m = MITOCONDRIOS[especie]
    registros = list(registros_fasta(m["arquivo"]))
    sequencia = "".join(seq for _, seq in registros).upper()
    if (len(registros) != 1 or not registros[0][0].startswith(m["acesso"])
            or hashlib.md5(sequencia.encode()).hexdigest() != m["md5_sequencia"]):
        raise ErroDeExecucao(f"a mitocôndria embutida {m['arquivo'].name} não confere com o md5 da sequência "
                             f"{m['acesso']}: a instalação está danificada. Reinstale o genein-builder.")
    with open(destino, "x") as fh:
        fh.write(f">{registros[0][0]}\n")
        fh.writelines(sequencia[i:i + 80] + "\n" for i in range(0, len(sequencia), 80))
    return Path(destino)


def indice_phix(minimap2, pasta, log):
    """Cria pasta/phix.mmi a partir do PhiX embutido, depois de conferir o md5; devolve o caminho."""
    from .indice import LOTE_MINIMAP2, PRESET
    if md5_arquivo(PHIX["arquivo"]) != PHIX["md5"]:
        raise ErroDeExecucao(f"o PhiX embutido ({PHIX['arquivo']}) não confere com o md5 oficial: a instalação está "
                             "danificada. Reinstale o genein-builder.")
    destino = Path(pasta) / "phix.mmi"
    ferramentas.rodar([minimap2, "-x", PRESET, "-I", LOTE_MINIMAP2, "-d", str(destino), str(PHIX["arquivo"])], log)
    return destino


def origem_phix():
    return dict(motivo=MOTIVO_PHIX, indice="embutido no genein-builder",
                origem=dict(acesso=PHIX["acesso"], sequencias=[PHIX["sequencia"]], md5=PHIX["md5"],
                            fasta=PHIX["arquivo"].name, bases=PHIX["bases"]))


def origens(motivo, valores):
    """[{motivo, indice, origem}] para cada índice dado (pasta do `indice` ou .mmi avulso)."""
    saida = []
    for valor in valores:
        p = Path(valor)
        lista = p / "indices.json" if p.is_dir() else p.parent / "indices.json"
        try:
            dados = json.loads(lista.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            dados = {}
        saida.append(dict(motivo=motivo, indice=str(p.resolve()), origem=dados.get("origem") or None))
    return saida


def descrever(ref):
    """Uma linha (com continuação) sobre a origem de um índice, para o RESUMO."""
    o = ref.get("origem")
    cabeca = f"  {ref['motivo']}: {ref['indice']}"
    if not o:
        return [cabeca, "    origem não registrada (índice criado antes desta versão ou .mmi avulso): recrie com "
                        "`genein-builder indice` ou `genein-builder catalogo` para declarar FASTA e checksum"]
    partes = [f"acesso {o['acesso']}" if o.get("acesso") else (f"de {o['url']}" if o.get("url") else None),
              f"FASTA {o['fasta']}" if o.get("fasta") else None,
              f"md5 {o['md5']}" if o.get("md5") else None,
              f"sha256 {o['sha256']}" if o.get("sha256") else None]
    linhas = [cabeca, "    " + "; ".join(p for p in partes if p)]
    if o.get("excluidas"):
        linhas.append(f"    {o['excluidas']} sequência(s) fora do índice ({o.get('motivo_exclusao', '')})")
    if o.get("mitocondrio"):
        linhas.append(f"    mitocôndrio: {o['mitocondrio']}")
    for pres in o.get("preservados") or []:
        extra = f"; acesso {pres['acesso']}" if pres.get("acesso") else ""
        linhas.append(f"    preservado (mascarado antes de indexar): {pres['fasta']}; "
                      f"{'md5 ' + pres['md5'] if pres.get('md5') else 'sha256 ' + pres.get('sha256', '?')}{extra}")
    return linhas


def ler_faixa(texto):
    """'80,99' → (80.0, 99.0): a faixa de remoção esperada em %, para `--remocao-esperada`."""
    try:
        minimo, maximo = (float(v.replace("%", "").strip()) for v in texto.split(","))
    except ValueError:
        raise ErroDeUso(f"--remocao-esperada espera dois percentuais separados por vírgula, como 80,99 (recebeu "
                        f"{texto!r})") from None
    if not 0 <= minimo <= maximo <= 100:
        raise ErroDeUso(f"--remocao-esperada: use 0 <= mínimo <= máximo <= 100 (recebeu {texto!r})")
    return minimo, maximo


def alertas(pares_entrada, sobraram, faixa=None):
    """Alertas sobre a fração removida pelo filtro (só avisam; nada sobrar é tratado como falha no pipeline)."""
    if not pares_entrada or sobraram is None:
        return []
    removida = (pares_entrada - sobraram) / pares_entrada
    taxa = f"{pares_entrada - sobraram}/{pares_entrada} ({100 * removida:.1f}%)".replace(".", ",")
    saida = []
    if removida > ALERTA_REMOCAO:
        saida.append(f"o filtro removeu {taxa} dos pares (acima de 99%, limiar convencional, não calibrado em dado "
                     "real): confira se o índice é o certo para esta amostra; sobrou pouco para montar")
    if faixa and not faixa[0] <= 100 * removida <= faixa[1]:
        saida.append(f"o filtro removeu {taxa} dos pares, fora da faixa esperada para este tipo de amostra "
                     f"({faixa[0]:g}–{faixa[1]:g}%, --remocao-esperada)")
    return saida
