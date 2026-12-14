"""Resumo e manifesto da execução, com escrita atômica (`seguranca.escrever_atomico`):
  - manifesto_execucao.json: criado desde o início com estado='em_execucao' e atualizado a cada etapa e no fim
  - resumo.json (para máquina) e RESUMO.txt (para quem vai ler a saída)
"""
import importlib.metadata
import json
import subprocess
import time
import tomllib
from pathlib import Path

from .referencias import descrever as descrever_referencia
from .seguranca import escrever_atomico
from .memoria import gb
from .montagem import MIN_CONTIG, RESTRITO

DISTRIBUICAO = "genein-builder"
MANIFESTO = "manifesto_execucao.json"

# (rótulo, mínimo incluído, máximo excluído); None = sem limite
FAIXAS_COMPRIMENTO = [("200–499", 200, 500), ("500–999", 500, 1000), ("1 000–4 999", 1000, 5000), ("≥ 5 000", 5000, None)]
FAIXAS_COBERTURA = [("< 2×", 0, 2), ("2 a < 5×", 2, 5), ("5 a < 20×", 5, 20), ("≥ 20×", 20, None)]   # k-mers do MEGAHIT

def volume_entregue(le, fr):
    """Quanto vai para o classificador: queries e bases, e quanto isso é do que entrou na montagem.

    São fatos, sem juízo: o programa não tem como saber o que é sinal e o que é fundo. Parte da sequência aparece
    nos dois arquivos de saída, porque um par só conta como montado quando as **duas** leituras alinham ponta a ponta
    a `fragmentos.fasta` (`filtro.FRACAO_PONTA_A_PONTA`); quando não alinham, o par é entregue inteiro mesmo que a
    sequência já esteja num fragmento. A regra estrita foi escolhida de propósito depois da medição de 10/11/2026
    (branch `desenvolvimento`): não perder base viral, ao custo de duplicar leitura.
    """
    if not fr:
        return None
    leituras_nao_montadas = 2 * le["pares_nao_montados"]
    queries = fr["total"] + leituras_nao_montadas
    bases = fr["bases"] + le.get("bases_nao_montadas", 0)
    entrada_bases = le.get("bases_filtradas", 0)
    entrada_queries = 2 * le["pares_filtrados"]
    return dict(queries=queries, bases=bases, fragmentos=fr["total"], leituras=leituras_nao_montadas,
                bases_fragmentos=fr["bases"], bases_leituras=le.get("bases_nao_montadas", 0),
                entrada_queries=entrada_queries, entrada_bases=entrada_bases,
                pct_queries=(100 * queries / entrada_queries) if entrada_queries else None,
                pct_bases=(100 * bases / entrada_bases) if entrada_bases else None)


def _git(d, *args):
    try:
        return subprocess.run(["git", "-C", str(d), *args], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return None


def _repositorio_do_builder(topo):
    try:
        with open(Path(topo) / "pyproject.toml", "rb") as fh:
            return tomllib.load(fh).get("project", {}).get("name") == DISTRIBUICAO
    except (OSError, tomllib.TOMLDecodeError, AttributeError):
        return False


def _commit_pip():
    try:
        texto = importlib.metadata.distribution(DISTRIBUICAO).read_text("direct_url.json")
        commit = json.loads(texto or "{}").get("vcs_info", {}).get("commit_id")
    except (importlib.metadata.PackageNotFoundError, ValueError, AttributeError):
        return None
    return commit if isinstance(commit, str) and commit else None


def info_commit():
    """Commit do código instalado (`commit`, `commit_head` quando árvore suja, `commit_origem`), compatível com builder_adapter.py."""
    d = Path(__file__).resolve().parent
    topo = _git(d, "rev-parse", "--show-toplevel")
    if topo is not None and topo.returncode == 0 and _repositorio_do_builder(topo.stdout.strip()):
        head = _git(d, "rev-parse", "HEAD")
        mudou = _git(d, "status", "--porcelain", "--untracked-files=no")
        if head is not None and mudou is not None and head.returncode == 0 and mudou.returncode == 0:
            if mudou.stdout.strip():
                return {"commit": "árvore suja", "commit_head": head.stdout.strip(), "commit_origem": "git"}
            return {"commit": head.stdout.strip(), "commit_origem": "git"}
    commit = _commit_pip()
    if commit:
        return {"commit": commit, "commit_origem": "pip (direct_url)"}
    return {"commit": "sem git", "commit_origem": "nenhuma"}


def status_manifesto(n_contigs_200, n_fragmentos_50, n_restritos):
    """Status compatível com builder_adapter.py:
      - 'ok': pelo menos 1 contig >= 200 pb
      - 'so_fragmentos': 0 contigs >= 200 pb, mas pelo menos 1 fragmento (< 200 pb)
      - 'sem_registros': nenhum contig nem fragmento produzido
    """
    if n_contigs_200 > 0:
        return "ok"
    if n_fragmentos_50 > 0 or n_restritos > 0:
        return "so_fragmentos"
    return "sem_registros"


def gravar_manifesto(saida, versao, t0, *, estado, status, comando="", etapa=None, segundos_etapas=None, erro=None,
                     restritos=None, memoria=None):
    """Grava atomicamente `manifesto_execucao.json` em `saida`.

    `restritos` (só no manifesto final): arquivos, rótulo e limite de comprimento de `fragmentos_restritos.*`, para
    quem lê o manifesto não tomar esses registros por fragmentos com especificidade validada.
    """
    agora = time.time()
    man = {
        "genein_builder": versao,
        "estado": estado,
        "status": status,
        "etapa_em_curso": etapa,
        **info_commit(),
        "comando": comando,
        "inicio": time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(t0)),
        "atualizado_em": time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(agora)),
        "segundos": round(agora - t0, 2),
        "segundos_etapas": segundos_etapas or {},
    }
    if memoria is not None:
        man["memoria"] = memoria
    if restritos is not None:
        man["fragmentos_restritos"] = restritos
    if erro is not None:
        man["erro"] = erro
    escrever_atomico(Path(saida) / MANIFESTO, json.dumps(man, ensure_ascii=False, indent=2) + "\n")
    return man


def _contar(valores, faixas):
    """{rótulo da faixa: quantos valores caem nela}."""
    return {rotulo: sum(1 for v in valores if v >= a and (b is None or v < b)) for rotulo, a, b in faixas}


def faixas_comprimento(min_contig=MIN_CONTIG):
    """As faixas de comprimento, incluindo 50–199 quando `min_contig` é menor que 200."""
    piso = max(min_contig, RESTRITO)
    return ([(f"{piso}–199", piso, MIN_CONTIG)] if piso < MIN_CONTIG else []) + FAIXAS_COMPRIMENTO


def resumir_contigs(contigs, min_contig=MIN_CONTIG):
    """Contagens dos contigs [(sequência, cobertura)] por faixa de comprimento e de cobertura."""
    comprimentos = [len(s) for s, _ in contigs]
    return dict(
        total=len(contigs), bases=sum(comprimentos), maior=max(comprimentos, default=0),
        por_comprimento=_contar(comprimentos, faixas_comprimento(min_contig)),
        por_cobertura=_contar([c for _, c in contigs], FAIXAS_COBERTURA))


def _n(valor):
    return f"{valor:,}".replace(",", " ")


def _parte(valor, total):
    if not total:
        return f"{_n(valor)}/{_n(total)} (percentual não se aplica)"
    return f"{_n(valor)}/{_n(total)} ({100 * valor / total:.1f}%)".replace(".", ",")


def explicar_sem_registros(le):
    """Por que nada foi montado, para o aviso do `run` e do `lote`: quando o filtro removeu todos os pares, diz quanto
    cada índice removeu."""
    total = le["pares_entrada"]
    if le["filtro"] and le["pares_filtrados"] == 0:
        por_indice = "; ".join(f"{e['motivo']} [{', '.join(e['indices'])}]: {_parte(e['pares_removidos'], total)}"
                               for e in le["filtro"] if e["pares_removidos"])
        return (f"o filtro removeu todos os {_n(total)} pares ({por_indice}). Não há pares para a montagem. "
                "Confira a seleção das referências de filtragem. Isso não estabelece ausência de vírus.")
    orientacao = ("Confira os índices de filtragem selecionados e os registros da execução."
                  if le["filtro"] else "Nenhum filtro foi aplicado. Confira os arquivos de entrada e os registros da execução.")
    return ("nenhum contig ou fragmento foi obtido. " + orientacao
            + " Esse resultado não estabelece ausência de vírus.")


def _mpb(bases):
    """Bases em Mpb quando passa de 1 milhão, senão em pb."""
    return f"{bases / 1e6:.1f} Mpb".replace(".", ",") if bases >= 1_000_000 else f"{_n(bases)} pb"


def _pct(valor):
    return f"{valor:.0f}%" if valor is not None else "—"


def _faixas(contagens):
    return "   ".join(f"{rotulo}: {_n(n)}" for rotulo, n in contagens.items())


def texto(r):
    """RESUMO.txt a partir do dicionário do resumo.json: um bloco por assunto, na ordem em que se lê."""
    le, fr = r["leituras"], r.get("fragmentos")
    ferramentas = ", ".join(f"{k} {v}" for k, v in sorted(r.get("ferramentas", {}).items()))
    linhas = [f"Gene-In Builder {r['versao']} — relatório de processamento", "",
              f"STATUS: {r.get('status', 'não informado')}",
              "O estado descreve a execução computacional. O Builder não identifica vírus nem estabelece diagnóstico.",
              *_alertas(r.get("alertas")), "", "ENTRADA",
              f"  pares de leituras: {_n(le['pares_entrada'])}",
              f"  versões das dependências: {ferramentas or 'não registradas'}", "",
              *_referencias(r), *_leituras(le), *_montagem(r, fr), *_material(le, fr),
              *_conferencia(r, le, fr), *_recursos(r.get("recursos")), *_arquivos(r["arquivos"]),
              *(_uso(le) if r.get("contigs") is not None else [""]),
              "RASTREABILIDADE",
              "  Consulte resumo.json para as métricas e manifesto_execucao.json para a origem do código,",
              "  o comando, as etapas, os horários e o commit, quando disponível.", ""]
    return "\n".join(linhas)


def _alertas(alertas):
    return ["ALERTAS", *(f"  {a}" for a in alertas), ""] if alertas else []


def _referencias(r):
    """O que foi usado para remover e o controle negativo: declarado em toda execução."""
    linhas = ["REFERÊNCIAS USADAS NO FILTRO (acesso e checksum)"]
    refs = r.get("referencias") or []
    linhas += [linha for ref in refs for linha in descrever_referencia(ref)] or ["  nenhuma: sem filtro"]
    faixa = r.get("remocao_esperada")
    if faixa:
        linhas.append(f"  faixa de remoção informada pelo usuário: {faixa[0]:g}–{faixa[1]:g}%")
    controle = r.get("controle_negativo")
    linhas.append(f"CONTROLE NEGATIVO: {controle} (declarado pelo usuário, sem avaliação automática)" if controle else "CONTROLE NEGATIVO: nenhum controle negativo declarado")
    return linhas + [""]


def _leituras(le):
    """Pares de entrada, removidos por motivo, montados e não montados."""
    total = le["pares_entrada"]
    linhas = ["BALANÇO DE PARES DE LEITURAS (denominador: pares de entrada)", f"  entrada: {_n(total)}"]
    if not le["filtro"]:
        linhas.append("  filtro: desligado (nenhum índice de hospedeiro ou de contaminantes foi dado)")
    for etapa in le["filtro"]:
        linhas.append(f"  removidos por alinhamento a {etapa['motivo']}: {_parte(etapa['pares_removidos'], total)}"
                      f"   [{', '.join(etapa['indices'])}]")
    subtotal = "retidos após filtragem" if le["filtro"] else "encaminhados à montagem sem filtragem"
    return linhas + [
        f"  {subtotal}: {_parte(le['pares_filtrados'], total)}",
        f"  classificados como montados: "
        f"{_parte(le['pares_montados'], total)}",
        f"  classificados como não montados: {_parte(le['pares_nao_montados'], total)}",
        "  Critério de classificação dos pares após a filtragem: ambas as leituras devem alinhar",
        f"  a fragmentos de pelo menos {RESTRITO} pb, com ≥ 98% do comprimento e ≥ 95% de identidade.", ""]


def _material(le, fr):
    """Volume que sai para o classificador (fragmentos + leituras não montadas); nada, se o resumo não tem fragmentos."""
    vol = volume_entregue(le, fr)
    if not vol:
        return []
    linhas = ["", "MATERIAL PRODUZIDO (volume de saída)",
              f"  registros: {_n(vol['queries'])} = {_n(vol['fragmentos'])} fragmentos (>= {RESTRITO} pb) + "
              f"{_n(vol['leituras'])} leituras não montadas",
              f"  bases: {_mpb(vol['bases'])}, sendo {_mpb(vol['bases_fragmentos'])} em fragmentos e "
              f"{_mpb(vol['bases_leituras'])} nas leituras não montadas"]
    if vol["pct_bases"] is not None:
        linhas += [f"  razão de registros de saída por leitura de entrada na montagem: "
                   f"{_n(vol['queries'])}/{_n(vol['entrada_queries'])} ({_pct(vol['pct_queries'])})",
                   f"  razão de bases de saída por base de entrada na montagem: "
                   f"{_n(vol['bases'])}/{_n(vol['entrada_bases'])} ({_pct(vol['pct_bases'])})",
                   "  Essas razões descrevem volume computacional. Podem exceder 100% e não medem recuperação biológica."]
    if vol["leituras"]:
        linhas += ["  Atenção: parte da sequência pode aparecer nos dois arquivos. O par é mantido por inteiro",
                   "  se uma das leituras não satisfaz o critério, mesmo quando há alinhamento parcial."]
    return linhas


def _montagem(r, fr):
    """Contigs >= 200 pb, fragmentos >= 50 pb e restritos."""
    co = r["contigs"]
    if co is None:
        return ["MONTAGEM: não executada. A filtragem removeu todos os pares de entrada."]
    linhas = [
        f"CONTIGS >= {MIN_CONTIG} pb (MEGAHIT {r['ferramentas']['megahit']} {' '.join(r['montagem']['argumentos'])}, fixo)",
        f"  total: {_n(co['total'])}   bases: {_n(co['bases'])}   maior: {_n(co['maior'])} pb",
        f"  por comprimento (pb): {_faixas(co['por_comprimento'])}",
        f"  por cobertura de k-mers: {_faixas(co['por_cobertura'])}"]
    if fr:
        linhas += ["",
                   f"FRAGMENTOS >= {RESTRITO} pb (fragmentos/fragmentos.fasta e .tsv)",
                   f"  total: {_n(fr['total'])} (sendo {_n(fr['curtos_50_199'])} entre {RESTRITO} e {MIN_CONTIG - 1} pb)"
                   f"   bases: {_n(fr['bases'])}"]
    if r.get("contigs_restritos"):
        linhas.append(f"  restritos (< {RESTRITO} pb, em fragmentos/fragmentos_restritos.*): "
                      f"{_n(r['contigs_restritos']['total'])}   bases: {_n(r['contigs_restritos']['bases'])}")
    return linhas


def _conferencia(r, le, fr):
    """A conta fechada: pares de entrada = removidos + montados + não montados; registros = fragmentos + restritos."""
    removidos = sum(etapa["pares_removidos"] for etapa in le["filtro"])
    linhas = ["",
              "CONFERÊNCIA DO BALANÇO",
              f"  pares: {_n(le['pares_entrada'])} de entrada = {_n(removidos)} removidos pelo filtro + "
              f"{_n(le['pares_montados'])} montados + {_n(le['pares_nao_montados'])} não montados"]
    if removidos:
        linhas.append("  os pares removidos pelo filtro não são regravados: continuam nos FASTQ de entrada")
    if le["pares_montados"]:
        linhas.append("  pares classificados como montados não integram nao_montadas_*. Localização das "
                      + ("leituras: filtradas_*" if le["filtro"] else "leituras: FASTQ de entrada"))
    if fr:
        n_restritos = (r.get("contigs_restritos") or {}).get("total", 0)
        linhas.append(f"  registros do MEGAHIT: {_n(fr['total'] + n_restritos)} = {_n(fr['total'])} em fragmentos.fasta + "
                      f"{_n(n_restritos)} em fragmentos_restritos.fasta (nenhum corte de comprimento descarta registro)")
    return linhas


DESCRICOES_DOS_ARQUIVOS = dict(
    contigs=f"contigs >= {MIN_CONTIG} pb, do maior para o menor",
    tabela_contigs="comprimento e cobertura de k-mers de cada contig >= 200 pb",
    fragmentos=f"todos os registros montados >= {RESTRITO} pb (contigs + fragmentos curtos), com a cobertura de k-mers "
               "do MEGAHIT",
    restritos=f"fragmentos < {RESTRITO} pb (ESPECIFICIDADE_NAO_VALIDADA): não misture com fragmentos.fasta",
    nao_montadas="pares retidos que não atendem ao critério de alinhamento de ambas as leituras",
    filtradas="todos os pares retidos após a filtragem (entrada da montagem)",
    manifesto="estado da execução, commit, versão, status e o rótulo dos fragmentos restritos",
    logs="mensagens do minimap2 e do MEGAHIT",
    intermediarios="FASTA bruto, registro de execução e opções do MEGAHIT")


def _arquivos(arq):
    """Uma linha por arquivo que existe nesta execução."""
    linhas = ["", "ARQUIVOS DE SAÍDA"]
    for chave, descricao in DESCRICOES_DOS_ARQUIVOS.items():
        if arq.get(chave):
            caminhos = arq[chave] if isinstance(arq[chave], list) else [arq[chave]]
            linhas.append(f"  {', '.join(caminhos)}: {descricao}")
    return linhas


def _uso(le):
    linhas = ["", "INTERPRETAÇÃO E USO",
              "  Os contigs já integram fragmentos.fasta. Somar os dois conjuntos duplica registros.",
              "  A classificação de pares usa o alinhamento aos fragmentos após a montagem.",
              "  Ela não comprova a participação de cada leitura na construção do contig.",
              "  A cobertura de k-mers informada pelo MEGAHIT não equivale à profundidade por base.",
              "  Cobertura de k-mers < 2× é um alerta, não uma confirmação de erro.",
              "  A ausência de sequências montadas não demonstra ausência de um organismo.",
              "  FASTA, FASTQ e TSV podem ser usados em análises independentes.",
              "  A integração com o Gene-In é opcional. Verifique a compatibilidade da versão utilizada."]
    if le["pares_nao_montados"]:
        linhas.append("  Analisar apenas os fragmentos não inclui todas as leituras dos FASTQ de pares não montados.")
    return linhas + [""]


def _kb(valor):
    return gb(valor * 1024)


def _portao(portao):
    """Uma linha sobre o portão de memória da montagem; a recusa ignorada aparece em maiúsculas."""
    estado = portao["estado"]
    if estado == "recusa_ignorada":
        return (f"RECUSA IGNORADA por --ignorar-memoria-montagem (estimado {gb(portao['estimado_bytes'])}, "
                f"disponível {gb(portao['disponivel_bytes'])})")
    if estado == "nao_aplicado":
        return "NÃO APLICADO (sem filtro)" if portao["motivo"].startswith("sem filtro") else f"NÃO APLICADO ({portao['motivo']})"
    if estado == "sem_medida":
        return "memória disponível não medida. Execução autorizada sem essa estimativa"
    return f"passou (estimado {gb(portao['estimado_bytes'])}, disponível {gb(portao['disponivel_bytes'])})"


def _portao_filtro(portao):
    """Uma linha sobre o portão de memória do filtro."""
    estado = portao["estado"]
    if estado == "nao_aplicado":
        return f"NÃO APLICADO ({portao.get('motivo') or 'sem filtro'})"
    if estado == "sem_medida":
        return "memória disponível não medida. Execução autorizada sem essa estimativa"
    numeros = (f"estimado {gb(portao['estimado_bytes'])} para o maior índice, de {gb(portao['indice_bytes'])}; "
               f"disponível {gb(portao['disponivel_bytes'])}")
    if estado == "aviso":
        return f"AVISO, a estimativa passava do disponível e a execução seguiu ({numeros})"
    return f"passou ({numeros})"


def _recursos(rec):
    """Disco e memória, previsto ao lado do observado. As previsões são estimativas provisórias, não garantias."""
    if not rec:
        return []
    d, m = rec["disco"], rec["memoria"]
    proprio = m["pico_programa_kb"]
    externos = [f"  memória observada, {nome}: {_kb(kb)}" + (" (igual à do próprio programa: herdada no fork; o pico "
                                                              "real dele pode ter sido menor)"
                                                              if abs(kb - proprio) <= 0.01 * proprio else "")
                for nome, kb in sorted(m["pico_por_ferramenta_kb"].items())]
    return ["",
            "RECURSOS: previsto e observado (as previsões são estimativas provisórias, não garantias)",
            f"  disco previsto antes da execução: {gb(d['previsto_bytes'])} (havia {gb(d['livre_no_inicio_bytes'])} livres)",
            f"  pico observado em disco: {gb(d['pico_amostrado_bytes'])} em {_n(d['amostras'])} "
            f"amostras (uma a cada {d['intervalo_amostragem_s']:g} s e no fim de cada etapa);",
            "    o pico real pode ter sido maior entre duas amostras",
            f"  uso final em disco: {gb(d['final_bytes'])} (antes de apagar os intermediários do MEGAHIT: "
            f"{gb(d['antes_da_limpeza_bytes'])})",
            f"  memória prevista para a montagem: {gb(m['prevista_montagem_bytes'])} "
            "(modelo calibrado: sobrecarga fixa + bytes por base, com folga; a previsão NÃO é teto)",
            *(externos or ["  memória observada, programas externos: nenhuma medição registrada"]),
            f"  memória observada, Builder: {_kb(m['pico_programa_kb'])}",
            "    cada linha é o maior pico (ru_maxrss) entre as execuções daquele programa",
            *(["    compare o pico do MEGAHIT com a estimativa de memória da montagem"]
              if "megahit" in m["pico_por_ferramenta_kb"] else []),
            "    os picos correspondem a processos e momentos distintos e não devem ser somados",
            "    o valor de um programa externo nunca fica abaixo do que o próprio programa ocupava ao iniciá-lo (fork)",
            f"  verificação de memória do filtro: {_portao_filtro(m['portao_filtro'])}",
            f"  verificação de memória da montagem: {_portao(m['portao_montagem'])}"]


def gravar(saida, r):
    saida = Path(saida)
    escrever_atomico(saida / "resumo.json", json.dumps(r, ensure_ascii=False, indent=1) + "\n")
    escrever_atomico(saida / "RESUMO.txt", texto(r))
