"""`genein-builder lote`: o `run` em cada amostra de uma pasta, uma depois da outra, com os mesmos índices.

Cada amostra vai para SAIDA/<nome>/ com o manifesto e o RESUMO.txt dela, e o manifesto registra o comando `run`
equivalente. O lote não muda nada na montagem: só acha os pares, chama o `run` e junta o que aconteceu em
SAIDA/lote.tsv. Uma amostra recusada ou com erro não para as outras; Ctrl+C ou SIGTERM param o lote inteiro, e as
amostras que não chegaram a começar ficam no lote.tsv como `nao_iniciada`. FASTQ sem par também ganha linha
(`fora_sem_par`), e os avisos de cada amostra (planilha que não casa com o arquivo, remoção fora do padrão do lote)
vão para a coluna `avisos`.

Aviso relativo dentro do lote: com 5 ou mais amostras com filtro, a amostra cuja fração removida passa da mediana do
lote em mais de 3 MAD (desvio absoluto mediano, sem fator de escala) ganha um aviso. É comparação interna, não
calibrada: não diz qual amostra está certa. Com MAD zero o aviso não é calculado.
"""
import csv
import shlex
import statistics
import shutil
import sys
from pathlib import Path

from . import amostras, entradas, fastq, ferramentas, memoria, pipeline, resumo, seguranca
from .erros import ErroDeExecucao, ErroDeUso

COLUNAS = ["amostra", "situacao", "status", "pares_entrada", "pares_removidos", "contigs", "fragmentos_50_199",
           "pares_nao_montados", "pasta", "r1", "r2", "avisos", "erro"]
TABELA = "lote.tsv"
MINIMO_PARA_COMPARAR = 5       # amostras com filtro para o aviso relativo do lote
LIMITE_MAD = 3


def planejar(pasta, saida=None, nomes=(), juntar_lanes=False):
    """Confere a pasta, a saída e os nomes pedidos antes de criar qualquer coisa; devolve a busca com as amostras."""
    if not Path(pasta).is_dir():
        raise ErroDeUso(f"pasta de amostras não encontrada: {pasta}")
    if saida is not None:
        entradas.conferir_saida(saida)
        seguranca.caminho_megahit(saida)
    busca = amostras.procurar(pasta, juntar_lanes)
    if not busca.amostras:
        raise ErroDeUso(f"nenhum par R1/R2 encontrado em {pasta} nem em duas subpastas abaixo dela. "
                        + " ".join(busca.avisos))
    if nomes:
        conhecidos = {a.nome for a in busca.amostras}
        faltam = [n for n in nomes if n not in conhecidos]
        if faltam:
            raise ErroDeUso(f"amostra(s) não encontrada(s) em {pasta}: {', '.join(faltam)}. Veja os nomes com: "
                            f"genein-builder lote --pasta {shlex.quote(str(pasta))} --listar")
        busca.amostras = [a for a in busca.amostras if a.nome in set(nomes)]
    busca.caminhos_recusados = caminhos_recusados(busca.amostras)
    if saida is not None and busca.caminhos_recusados:
        raise ErroDeUso(f"o lote não começou: {explicar_recusados(busca.caminhos_recusados)} Nada foi criado.")
    return busca


def explicar_recusados(recusados):
    """Quais amostras o MEGAHIT não vai aceitar e o que fazer, em linguagem simples (CLI e `tela`): todas as pastas e
    todos os arquivos com problema, de todas as amostras."""
    nomes = ", ".join(nome for nome, _ in recusados)
    quais = (f"a amostra {nomes} tem um caminho que o montador não aceita" if len(recusados) == 1 else
             f"as amostras {nomes} têm caminhos que o montador não aceita")
    problema = seguranca.problema_megahit(*(c for _, caminhos in recusados for c in caminhos))
    return f"{quais}. {problema[:1].upper()}{problema[1:]}"


def caminhos_recusados(lista):
    """(amostra, (R1, R2)) das amostras cujo R1 ou R2 vai direto ao MEGAHIT por um caminho que ele não aceita.
    Lanes juntadas não entram: o MEGAHIT lê a cópia dentro da pasta do lote."""
    return [(a.nome, (a.r1[0], a.r2[0])) for a in lista
            if len(a.r1) == 1 and seguranca.problema_megahit(a.r1[0], a.r2[0])]


def descrever(busca, juntar_lanes):
    """Linhas com as amostras achadas e os avisos, para `--listar` e para o início do lote."""
    linhas = [f"{len(busca.amostras)} amostra(s):"]
    for a in busca.amostras:
        lanes = f"  (lanes {', '.join('L' + lane for lane in a.lanes)} juntas)" if len(a.r1) > 1 else ""
        linhas.append(f"  {a.nome}: {a.r1[0].name} + {a.r2[0].name}{lanes}")
    if busca.lanes_separadas and not juntar_lanes:
        linhas.append("Há amostras em mais de uma lane: cada lane é montada como uma amostra. Para juntar as lanes "
                      "de cada amostra antes de montar, use --juntar-lanes.")
    if busca.caminhos_recusados:
        linhas.append(f"ATENÇÃO: o lote vai recusar: {explicar_recusados(busca.caminhos_recusados)}")
    return linhas + [f"Obs.: {aviso}" for aviso in busca.avisos]   # informativos: não impedem o lote


def executar(busca, saida, opcoes_run, minimap2=None, megahit=None):
    """Roda cada amostra; devolve 0 se todas terminaram e 1 se alguma foi recusada ou falhou."""
    ferramentas.localizar_todos({"minimap2": minimap2, "megahit": megahit})   # antes de criar a pasta do lote
    saida = seguranca.criar_diretorio(saida)
    linhas, soltos = [], [_sem_par(arquivo) for arquivo in busca.sem_par]
    try:
        for n, amostra in enumerate(busca.amostras, 1):
            print(f"[{n}/{len(busca.amostras)}] {amostra.nome}", flush=True)
            linhas.append(_uma(amostra, saida, opcoes_run, minimap2, megahit))
            _gravar_tabela(saida, linhas + soltos)
    except KeyboardInterrupt:
        linhas.append(dict(amostra=busca.amostras[len(linhas)].nome, situacao="interrompida",
                           pasta=str(saida / busca.amostras[len(linhas)].nome)))
        linhas += [dict(amostra=a.nome, situacao="nao_iniciada", pasta=str(saida / a.nome))
                   for a in busca.amostras[len(linhas):]]
        _gravar_tabela(saida, linhas + soltos)
        raise
    for alerta in avisar_fora_do_lote(linhas):
        print(f"AVISO: {alerta}", file=sys.stderr, flush=True)
    _gravar_tabela(saida, linhas + soltos)
    ok = sum(linha["situacao"] == "concluida" for linha in linhas)
    print(f"Lote: {ok}/{len(linhas)} amostras terminaram. Tabela em {saida / TABELA}; o RESUMO.txt de cada uma "
          f"fica na pasta dela.")
    return 0 if ok == len(linhas) else 1


def _sem_par(arquivo):
    return dict(amostra=arquivo.name, situacao="fora_sem_par", r1=str(arquivo),
                avisos="FASTQ sem par reconhecido (o Builder só monta pares R1/R2): não foi usado")


def avisar_fora_do_lote(linhas):
    """Aviso relativo: a amostra cuja fração removida passa da mediana do lote em mais de `LIMITE_MAD` MAD. Só com
    `MINIMO_PARA_COMPARAR` amostras com filtro; acrescenta o aviso na linha e devolve os textos."""
    com_filtro = [linha for linha in linhas
                  if linha.get("pares_entrada") and isinstance(linha.get("pares_removidos"), int)]
    if len(com_filtro) < MINIMO_PARA_COMPARAR:
        return []
    fracoes = [linha["pares_removidos"] / linha["pares_entrada"] for linha in com_filtro]
    mediana = statistics.median(fracoes)
    mad = statistics.median(abs(f - mediana) for f in fracoes)
    if mad == 0:
        return []
    saida = []
    for linha, fracao in zip(com_filtro, fracoes):
        if fracao - mediana > LIMITE_MAD * mad:
            texto = (f"{linha['amostra']}: o filtro removeu {linha['pares_removidos']}/{linha['pares_entrada']} "
                     f"({_pct(fracao)}) dos pares, acima das outras amostras do lote (mediana {_pct(mediana)}, mais de "
                     f"{LIMITE_MAD} MAD; comparação interna, não calibrada). Confira o índice e a amostra.")
            linha["avisos"] = "; ".join(filter(None, [linha.get("avisos"), texto]))
            saida.append(texto)
    return saida


def _pct(fracao):
    return f"{100 * fracao:.1f}%".replace(".", ",")


def _uma(amostra, saida, opcoes_run, minimap2, megahit):
    destino = saida / amostra.nome
    linha = dict(amostra=amostra.nome, pasta=str(destino), avisos="; ".join(amostra.avisos))
    try:
        r1, r2 = _juntar_lanes(amostra, saida)
        linha.update(r1=r1, r2=r2)
        argv = ["run", "-1", r1, "-2", r2, "-o", str(destino), *opcoes_run["argv"]]
        r = pipeline.executar(r1, r2, destino, opcoes_run["hospedeiro"], opcoes_run["contaminantes"],
                              opcoes_run["threads"], minimap2, megahit, shlex.join(["genein-builder", *argv]),
                              opcoes_run["ignorar_memoria_montagem"], opcoes_run.get("phix", True),
                              opcoes_run.get("controle_negativo"), opcoes_run.get("remocao_esperada"))
    except (ErroDeUso, ErroDeExecucao, OSError, ValueError) as e:
        ferramentas.encerrar_ativos()
        print(f"  erro: {e}", file=sys.stderr, flush=True)
        le = (getattr(e, "resumo", None) or {}).get("leituras") or {}     # filtro que removeu tudo: há contagem
        if le:
            linha.update(status="falhou", pares_entrada=le["pares_entrada"], pares_removidos=le["pares_entrada"],
                         contigs=0, fragmentos_50_199=0, pares_nao_montados=0)
        return dict(linha, situacao="recusada" if isinstance(e, ErroDeUso) else "falhou",
                    erro=" ".join(str(e).split())[:300])
    le = r["leituras"]
    for alerta in r.get("alertas", []):
        print(f"  AVISO: {alerta}", file=sys.stderr, flush=True)
    linha["avisos"] = "; ".join(filter(None, [linha["avisos"], *r.get("alertas", [])]))
    if r["status"] == "sem_registros":
        print(f"  AVISO: STATUS sem_registros: {resumo.explicar_sem_registros(le)}", file=sys.stderr, flush=True)
    print(f"  pronto (STATUS: {r['status']}): {r['contigs']['total']} contigs, {r['fragmentos']['curtos_50_199']} "
          f"fragmentos curtos e {le['pares_nao_montados']} pares não montados de {le['pares_entrada']}", flush=True)
    return dict(linha, situacao="concluida", status=r["status"], pares_entrada=le["pares_entrada"],
                pares_removidos=le["pares_entrada"] - le["pares_filtrados"], contigs=r["contigs"]["total"],
                fragmentos_50_199=r["fragmentos"]["curtos_50_199"], pares_nao_montados=le["pares_nao_montados"])


def _juntar_lanes(amostra, saida):
    """O R1 e o R2 da amostra; com várias lanes, os arquivos de cada lado concatenados em saida/lanes_juntadas
    (gzip concatenado continua gzip válido). Recusa misturar .gz com arquivo sem compressão."""
    if len(amostra.r1) == 1:
        return str(amostra.r1[0]), str(amostra.r2[0])
    comprimido = {}
    for lado, arquivos in (("R1", amostra.r1), ("R2", amostra.r2)):
        extensoes = {fastq.comprimido(a.name) for a in arquivos}
        if len(extensoes) > 1:
            raise ErroDeUso(f"{amostra.nome}: as lanes misturam .gz e arquivos sem compressão; comprima todos ou "
                            "nenhum.")
        comprimido[lado] = extensoes.pop()
    tamanho = sum(a.stat().st_size for a in (*amostra.r1, *amostra.r2))     # R1 e R2 juntos, antes de gravar o R1
    if shutil.disk_usage(saida).free < tamanho * 1.1:
        raise ErroDeUso(f"{amostra.nome}: não há espaço para juntar as lanes do R1 e do R2 ({memoria.gb(tamanho)}); "
                        f"libere espaço em {saida} ou rode sem --juntar-lanes.")
    pasta = saida / "lanes_juntadas"
    pasta.mkdir(mode=0o700, exist_ok=True)
    juntos = []
    for lado, arquivos in (("R1", amostra.r1), ("R2", amostra.r2)):
        destino = pasta / f"{amostra.nome}_{lado}{'.fq.gz' if comprimido[lado] else '.fq'}"
        with open(destino, "xb") as fh:
            for arquivo in arquivos:
                with open(arquivo, "rb") as origem:
                    shutil.copyfileobj(origem, fh, 8 * 1024 * 1024)
        juntos.append(str(destino))
    return juntos[0], juntos[1]


def _gravar_tabela(saida, linhas):
    temporario = saida / f".{TABELA}.tmp"
    with open(temporario, "w", newline="", encoding="utf-8") as fh:
        escritor = csv.DictWriter(fh, COLUNAS, delimiter="\t", restval="", lineterminator="\n")
        escritor.writeheader()
        escritor.writerows(linhas)
    temporario.replace(saida / TABELA)
