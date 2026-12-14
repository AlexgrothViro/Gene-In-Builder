"""`genein-builder tela`: interface de menus dentro do terminal (curses), sem navegador e sem porta.

A tela só monta o comando: preenche o `run` ou o `indice` num formulário, mostra o comando antes de rodar e roda o
próprio genein-builder num processo filho. Validações, portões, mensagens e códigos de saída são os da linha de
comando, e o comando fica registrado no manifesto como se tivesse sido digitado. Durante o `run`, a etapa vem do
`manifesto_execucao.json`; no fim, a tela abre o RESUMO.txt.

Preferências (índices, threads, pastas de entrada e de resultados) ficam em ~/.config/genein-builder/tela.json.
"""
import csv
import curses
import json
import locale
import os
import re
import shlex
import signal
import subprocess
import sys
import termios
import textwrap
import threading
import time
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__, amostras, catalogo, ferramentas, indice, lote, memoria, referencias, resumo, seguranca
from .erros import ErroDeUso

EXT_FASTQ = (".fq", ".fastq", ".fq.gz", ".fastq.gz")
EXT_FASTA = (".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz")
EXT_INDICE = (".mmi",)
ETAPAS = {"filtro": "filtro (minimap2)", "montagem": "montagem (MEGAHIT)",
          "nao_montadas": "separação dos pares não montados (minimap2)"}
CODIGOS = {0: "terminou", 1: "uma etapa falhou", 2: "recusado (entrada, opção, disco ou memória)",
           130: "interrompido"}
_LOTE = re.compile(r"^\[(\d+)/(\d+)\] (.+)$")   # linha do `lote` ao começar cada amostra
ENTER, ESC, CTRL_C, CTRL_U = ("\n", "\r", curses.KEY_ENTER), "\x1b", "\x03", "\x15"
APAGAR = (curses.KEY_BACKSPACE, "\x7f", "\b")
LARGURA_MINIMA, ALTURA_MINIMA = 60, 16
TITULO_CAMINHO_RECUSADO = "Caminho incompatível com a montagem"
STATUS_SIMPLES = {
    "ok": "Montagem com contigs de 200 pb ou mais. STATUS: ok",
    "so_fragmentos": "Apenas fragmentos abaixo de 200 pb. STATUS: so_fragmentos",
}
MENU = [
    ("Processar amostras", "montar",
     "Selecione um FASTQ R1 para uma amostra ou uma pasta de pares R1/R2 para um lote."),
    ("Gerenciar referências", "criar_indice",
     "Consulte o catálogo do NCBI ou selecione um FASTA local para criar um índice."),
    ("Consultar resultados", "ver_resultado", "Abra o relatório de uma amostra ou o resumo de um lote."),
    ("Verificar ambiente", "conferir",
     "Verifique se o minimap2 e o MEGAHIT estão instalados e consulte a memória disponível."),
    ("Sair", None, "Encerrar a sessão."),
]


# ---------- partes sem curses (testadas direto) ----------

@dataclass
class Campo:
    chave: str
    rotulo: str
    tipo: str            # arquivo, lista, nova_pasta, inteiro, sim_nao, selecao, texto
    ajuda: str
    valor: object = ""
    extensoes: tuple = ()
    modo: str = "arquivo"  # do navegador: arquivo, pasta ou qualquer
    obrigatorio: bool = False
    sugerido: str = ""     # último valor sugerido pela tela; trocado de novo se o usuário não o editou

    def sugerir(self, valor):
        if not self.valor or self.valor == self.sugerido:
            self.valor = self.sugerido = valor or ""


@dataclass
class Formulario:
    comando: str
    titulo: str
    campos: list = field(default_factory=list)
    contexto: dict = field(default_factory=dict)   # lote: pasta, busca e juntar_lanes

    def valores(self):
        return {c.chave: c.valor for c in self.campos}

    def faltando(self):
        return [c.rotulo for c in self.campos if c.obrigatorio and not c.valor]

    def argv(self):
        if self.comando == "lote":
            return comando_lote(self.valores(), self.contexto)
        if self.comando == "catalogo":
            return comando_catalogo(self.valores(), self.contexto)
        return (comando_run if self.comando == "run" else comando_indice)(self.valores())


def formulario_run(pref):
    return Formulario("run", "Montar uma amostra (run)", [
        Campo("r1", "FASTQ R1", "arquivo", "Leituras R1, .gz ou não. O R2 e a saída são sugeridos a partir dele.",
              extensoes=EXT_FASTQ, obrigatorio=True),
        Campo("r2", "FASTQ R2", "arquivo", "Leituras R2, com os mesmos pares na mesma ordem do R1.",
              extensoes=EXT_FASTQ, obrigatorio=True),
        Campo("saida", "Pasta de saída (nova)", "nova_pasta",
              "Pasta que ainda não existe. Só letras sem acento, números e / . _ + - (exigência do MEGAHIT).",
              obrigatorio=True),
        *_campos_de_montagem(pref)])


def formulario_lote(pref, pasta, busca, escolhidas, juntar_lanes):
    total = len(busca.amostras)
    return Formulario("lote", "Processar amostras em lote", [
        Campo("amostras", "Amostras", "selecao", f"Enter abre a lista para marcar ou desmarcar ({total} achadas em "
              f"{pasta}).", list(escolhidas), obrigatorio=True),
        Campo("saida", "Pasta do lote (nova)", "nova_pasta",
              "Pasta que ainda não existe; cada amostra vai para uma pasta dentro dela. Só letras sem acento, números "
              "e / . _ + - (exigência do MEGAHIT).", pasta_nova(Path.home() / "genein_saidas",
                                                            amostras.nome_seguro(Path(pasta).name) or "lote"),
              obrigatorio=True),
        *_campos_de_montagem(pref)],
        contexto=dict(pasta=str(pasta), busca=busca, juntar_lanes=juntar_lanes))


def _campos_de_montagem(pref):
    return [
        Campo("hospedeiro", "Índice(s) do hospedeiro", "lista",
              "Enter mostra os índices já criados. Vazio: as leituras do hospedeiro não são removidas (a tela pede "
              "confirmação). A seleção anterior é mantida.",
              list(pref.get("hospedeiro", [])), EXT_INDICE, "qualquer"),
        Campo("contaminantes", "Índice(s) de contaminantes", "lista",
              "Bactérias, rRNA, UniVec (o PhiX já sai por padrão). Para fezes e swab, índice feito com --preservar. "
              "A seleção anterior é mantida.", list(pref.get("contaminantes", [])), EXT_INDICE, "qualquer"),
        Campo("phix", "Remover o PhiX", "sim_nao",
              "A filtragem de PhiX é padrão. A proporção removida consta no relatório. "
              "Desmarque só em estudo de Microviridae (--sem-phix).", pref.get("phix", True)),
        Campo("controle_negativo", "Controle negativo", "texto",
              "Identificação declarada, sem avaliação do controle. Vazio: o RESUMO diz 'nenhum "
              "controle negativo declarado'."),
        Campo("remocao_esperada", "Remoção esperada (%)", "texto",
              "Faixa esperada para o tipo de amostra, como 80,99. Fora dela, o RESUMO alerta. Vazio: sem faixa.",
              pref.get("remocao_esperada", "")),
        Campo("threads", "Threads (-t)", "inteiro",
              f"Esta máquina tem {os.cpu_count()} CPUs. Com mais de 1, o MEGAHIT pode variar um pouco entre execuções.",
              int(pref.get("threads", 1))),
        Campo("ignorar_memoria", "Ignorar limite de memória", "sim_nao",
              "Monta mesmo se a estimativa não couber; fica anotado no RESUMO. O mínimo do MEGAHIT continua.", False),
    ]


AJUDA_PARTES = "0 = automático (o menor número que cabe na memória livre). Mais partes, menos memória."
AJUDA_MITO = ("A mitocôndria do hospedeiro entra num índice próprio, com linha própria no RESUMO: a da montagem, ou a "
              "RefSeq curada (humano, suíno) quando a montagem não a traz. Desmarque para --sem-mito.")
AJUDA_REFSEQ = ("Baixa o RefSeq viral inteiro (uma vez, md5 conferido) e mascara no genoma o que alinha a ele. Preserva "
                "as leituras, mas não distingue retrovírus endógeno de exógeno e não garante a detecção.")


def formulario_indice(pref):
    return Formulario("indice", "Criar índice de uma referência local (FASTA)", [
        Campo("fasta", "Genoma (FASTA)", "arquivo", "Genoma do hospedeiro ou das bactérias, .gz ou não.",
              extensoes=EXT_FASTA, obrigatorio=True),
        Campo("saida", "Pasta do índice (nova)", "nova_pasta", "Pasta que ainda não existe.", obrigatorio=True),
        Campo("partes", "Partes (--partes)", "inteiro", AJUDA_PARTES, 0),
        Campo("preservar", "FASTA a preservar", "lista",
              "Vírus e fagos que o índice não deve remover (use no índice de bactérias). Vazio: sem máscara.",
              [], EXT_FASTA, "arquivo"),
        Campo("preservar_refseq", "Preservar o RefSeq viral", "sim_nao", AJUDA_REFSEQ, False),
        Campo("threads", "Threads (-t)", "inteiro", f"Esta máquina tem {os.cpu_count()} CPUs.",
              int(pref.get("threads", 1))),
    ])


def formulario_catalogo(pref, nome):
    return Formulario("catalogo", f"Baixar do NCBI: {nome} (catalogo)", [
        Campo("saida", "Pasta do índice (nova)", "nova_pasta", "Pasta que ainda não existe.",
              pasta_nova(Path.home() / "genein_indices", nome), obrigatorio=True),
        Campo("partes", "Partes (--partes)", "inteiro", AJUDA_PARTES, 0),
        *([Campo("mito", "Mitocôndria em índice próprio", "sim_nao", AJUDA_MITO, True)] if nome != "univec" else []),
        Campo("preservar_refseq", "Preservar o RefSeq viral", "sim_nao", AJUDA_REFSEQ, False),
        Campo("threads", "Threads (-t)", "inteiro", f"Esta máquina tem {os.cpu_count()} CPUs.",
              int(pref.get("threads", 1))),
    ], contexto=dict(nome=nome))


def comando_run(v):
    return ["run", "-1", v["r1"], "-2", v["r2"], "-o", v["saida"], *_opcoes_de_montagem(v)]


def comando_lote(v, contexto):
    argv = ["lote", "--pasta", contexto["pasta"], "-o", v["saida"]]
    if contexto["juntar_lanes"]:
        argv.append("--juntar-lanes")
    if len(v["amostras"]) < len(contexto["busca"].amostras):
        argv += ["--amostras", *v["amostras"]]
    return argv + _opcoes_de_montagem(v)


def _opcoes_de_montagem(v):
    argv = []
    if v["hospedeiro"]:
        argv += ["--hospedeiro", *v["hospedeiro"]]
    if v["contaminantes"]:
        argv += ["--contaminantes", *v["contaminantes"]]
    if not v.get("phix", True):
        argv.append("--sem-phix")
    for chave in ("controle_negativo", "remocao_esperada"):
        if v.get(chave):
            argv += ["--" + chave.replace("_", "-"), v[chave]]
    argv += ["-t", str(v["threads"])]
    return argv + (["--ignorar-memoria-montagem"] if v["ignorar_memoria"] else [])


def comando_indice(v):
    argv = ["indice", "--fasta", v["fasta"], "-o", v["saida"]]
    if v["preservar"]:
        argv += ["--preservar", *v["preservar"]]
    return argv + _opcoes_de_indice(v)


def comando_catalogo(v, contexto):
    return ["catalogo", contexto["nome"], "-o", v["saida"], *(["--sem-mito"] if v.get("mito") is False else []),
            *_opcoes_de_indice(v)]


def _opcoes_de_indice(v):
    return [*(["--partes", str(v["partes"])] if v["partes"] else []),
            *(["--preservar-refseq"] if v.get("preservar_refseq") else []), "-t", str(v["threads"])]


def sugerir_r2(r1):
    """O outro arquivo do par (ver `amostras.parceiro`: 'x_R1_1.fq' → 'x_R2_1.fq', 'read1.fq' → 'read2.fq'), se existir."""
    r2 = amostras.parceiro(r1)
    return str(r2) if r2 and r2.is_file() else None


def nome_amostra(arquivo, marca_r1=True):
    """Nome da amostra (FASTQ: ver `amostras.nome_da_amostra`) ou do genoma (FASTA, sem extensões), só com
    caracteres que o MEGAHIT aceita."""
    if marca_r1:
        return amostras.nome_da_amostra(arquivo)
    nome = Path(arquivo).name
    for ext in (".gz", ".fasta", ".fna", ".fa"):
        if nome.lower().endswith(ext):
            nome = nome[:-len(ext)]
    return amostras.nome_seguro(nome) or amostras.nome_seguro(Path(arquivo).resolve().parent.name) or "genoma"


def pasta_nova(base, nome):
    """base/nome, ou base/nome_2, base/nome_3... o primeiro que não existe."""
    candidato, n = Path(base) / nome, 1
    while candidato.exists():
        n += 1
        candidato = Path(base) / f"{nome}_{n}"
    return str(candidato)


def listar(pasta, ocultos=False, extensoes=(), so_pastas=False):
    """[(nome, é_pasta)] da pasta, pastas primeiro, em ordem alfabética; '..' no topo quando há pai. Com `extensoes`,
    só os arquivos que terminam nelas; com `so_pastas`, nenhum arquivo."""
    p = Path(pasta)
    itens = []
    for filho in p.iterdir():
        if not ocultos and filho.name.startswith("."):
            continue
        e_pasta = filho.is_dir()
        if e_pasta or not so_pastas and (not extensoes or filho.name.lower().endswith(extensoes)):
            itens.append((filho.name, e_pasta))
    itens.sort(key=lambda item: (not item[1], item[0].lower()))
    return ([("..", True)] if p.parent != p else []) + itens


def cortar(texto, largura):
    """Corta o fim do texto para caber na largura, com '…' quando corta."""
    return texto if len(texto) <= largura else texto[:max(0, largura - 1)] + "…"


def encaixar_rodape(rodape, largura):
    """O rodapé na largura: tira os trechos do meio (separados por ' · ') antes do último, que é o 'Esc volta'; se
    ainda não couber, corta com '…'."""
    trechos = rodape.split(" · ")
    while len(" · ".join(trechos)) > largura and len(trechos) > 2:
        del trechos[-2]
    return cortar(" · ".join(trechos), largura)


def encurtar(texto, largura):
    """Corta o começo do texto para caber na largura: o fim de um caminho diz mais que o começo."""
    return texto if len(texto) <= largura else "…" + texto[len(texto) - largura + 1:]


def quebrar(linha, largura):
    """Quebra uma linha na largura, mantendo o recuo dela nas continuações."""
    recuo = " " * (len(linha) - len(linha.lstrip(" ")))
    return textwrap.wrap(linha, max(10, largura), subsequent_indent=recuo + "  ", break_on_hyphens=False) or [""]


def caminho_digitado(texto):
    """(caminho absoluto, avisos); aceita o caminho colado do Windows (ver `amostras.caminho_do_usuario`)."""
    if not texto.strip():
        return "", []
    caminho, avisos = amostras.caminho_do_usuario(texto)
    return os.path.abspath(os.path.expanduser(caminho)), avisos


def indices_instalados(bases):
    """[(pasta, descrição)] dos índices (pastas com indices.json) logo abaixo de cada pasta de `bases`."""
    achados = []
    for base in dict.fromkeys(Path(b) for b in bases):
        try:
            pastas = sorted(p for p in base.iterdir() if p.is_dir())
        except OSError:
            continue
        for pasta in pastas:
            dados = _ler_json(pasta / "indices.json")
            if isinstance(dados, dict) and dados.get("indices"):
                origem = dados.get("origem") or {}
                tipo = ("com vírus preservados (contaminantes)" if dados.get("mascara") else
                        "contaminantes" if origem.get("catalogo") == "univec" else "sem máscara")
                genoma = origem.get("acesso") or Path(str(dados.get("fasta", ""))).name
                achados.append((str(pasta), f"{pasta.name}  ({dados.get('partes', '?')} parte(s), {tipo}; {genoma})"))
    return achados


def explicar_partes(tamanhos, livre):
    """(partes sugeridas ou None, texto) para o campo --partes do formulário do índice."""
    tamanho = f"{sum(tamanhos) / 1e9:.2f}".replace(".", ",")
    partes, necessario = indice.partes_sugeridas(tamanhos, livre)
    tem = f"há {memoria.gb(livre)} disponíveis" if livre is not None else "a memória disponível não pôde ser medida"
    if partes is None:
        return None, (f"Genoma de {tamanho} Gb: nem com muitas partes o índice cabe na memória ({tem}). Use "
                      "uma máquina com mais memória ou feche outros programas.")
    return partes, (f"Sugerido para este genoma ({tamanho} Gb): {partes} parte(s). Cada parte precisa de cerca "
                    f"de {memoria.gb(necessario)} de memória para ser criada; {tem}. Mais partes gastam menos memória "
                    "e deixam o filtro um pouco mais lento.")


def arquivo_preferencias():
    base = os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config"
    return Path(base) / "genein-builder" / "tela.json"


def ler_preferencias():
    """As preferências gravadas; o que estiver com tipo errado (arquivo editado à mão ou danificado) é ignorado."""
    try:
        dados = json.loads(arquivo_preferencias().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(dados, dict):
        return {}
    tipos = dict(threads=int, phix=bool, remocao_esperada=str, ultima_pasta=str,
                 pasta_resultados=str, hospedeiro=list, contaminantes=list)
    validas = {k: v for k, v in dados.items() if k in tipos and type(v) is tipos[k]}
    for chave in ("hospedeiro", "contaminantes"):
        if chave in validas and not all(isinstance(i, str) for i in validas[chave]):
            del validas[chave]
    if validas.get("threads", 1) < 1:
        del validas["threads"]
    return validas


def gravar_preferencias(pref):
    """Grava as preferências; falhar aqui não pode impedir a execução."""
    try:
        destino = arquivo_preferencias()
        destino.parent.mkdir(parents=True, exist_ok=True)
        destino.write_text(json.dumps(pref, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    except OSError:
        pass


def lembrar(pref, form):
    v = form.valores()
    novas = dict(pref, threads=v["threads"])
    if form.comando in ("run", "lote"):
        novas.update(hospedeiro=v["hospedeiro"], contaminantes=v["contaminantes"], phix=v["phix"],
                     remocao_esperada=v["remocao_esperada"])
    return novas


def pasta_resultados(pref):
    """A consulta independe da última pasta de entrada, inclusive após reiniciar."""
    salva = pref.get("pasta_resultados")
    if salva and "\x00" not in salva and Path(salva).is_absolute() and Path(salva).is_dir():
        return Path(salva)
    padrao = Path.home() / "genein_saidas"
    return padrao if padrao.is_dir() else Path.home()


def etapa_atual(saida):
    """(estado, etapa em curso, segundos por etapa terminada) lidos do manifesto, ou None se ele ainda não existe."""
    try:
        man = json.loads((Path(saida) / "manifesto_execucao.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return man.get("estado"), man.get("etapa_em_curso"), man.get("segundos_etapas") or {}


def descrever_codigo(codigo):
    return f"código {codigo}: {CODIGOS.get(codigo, 'erro')}"


def _ler_json(caminho):
    try:
        return json.loads(caminho.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _taxa(parte, total):
    return f"{parte}/{total} ({100 * parte / total:.0f}%)" if total else "não se aplica (denominador zero)"


def explicar_lote(pasta):
    """Linhas em linguagem simples sobre um lote, a partir do lote.tsv."""
    try:
        with open(Path(pasta) / "lote.tsv", encoding="utf-8") as fh:
            linhas = list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return ["Sem lote.tsv: o lote não chegou a começar."]
    feitas = [l for l in linhas if l["situacao"] == "concluida"]
    texto = [f"Lote: {_taxa(len(feitas), len(linhas))} amostras terminaram.", ""]
    for l in linhas:
        if l["situacao"] == "concluida":
            entrada = int(l["pares_entrada"])
            texto.append(f"  {l['amostra']}: STATUS {l['status']}; {l['contigs']} contigs, {l['fragmentos_50_199']} "
                         f"fragmentos curtos; removidos {_taxa(int(l['pares_removidos']), entrada)}, não montados "
                         f"{_taxa(int(l['pares_nao_montados']), entrada)}")
        else:
            texto.append(f"  {l['amostra']}: {l['situacao'].upper()}" + (f" ({l['erro']})" if l.get("erro") else ""))
    return texto + ["", "Pressione Enter para consultar uma amostra.",
                    "Este resumo não identifica vírus e não é diagnóstico."]


def explicar_resultado(pasta):
    """Linhas em linguagem simples sobre uma saída do `run` (resumo.json e manifesto), para ler antes do RESUMO.txt.
    Só reorganiza números que já estão no resumo; não acrescenta interpretação biológica."""
    manifesto = _ler_json(Path(pasta) / "manifesto_execucao.json") or {}
    estado = manifesto.get("estado")
    r = _ler_json(Path(pasta) / "resumo.json")
    if estado != "concluido" or not r:
        motivo = [f"Motivo: {manifesto['erro']}", ""] if manifesto.get("erro") else []
        return [f"Esta execução não terminou (estado: {estado or 'desconhecido'}).", "", *motivo,
                "Os dados podem estar incompletos. Repita a execução em outra pasta de saída.",
                "Consulte a etapa registrada em manifesto_execucao.json e os detalhes em logs/."]
    le, co, fr = r["leituras"], r["contigs"], r["fragmentos"]
    entrada, filtradas = le["pares_entrada"], le["pares_filtrados"]
    restritos = (r.get("contigs_restritos") or {}).get("total", 0)
    baixa = (co.get("por_cobertura") or {}).get("< 2×", 0)
    situacao = (f"Nenhuma sequência obtida (STATUS: sem_registros): {resumo.explicar_sem_registros(le)}"
                if r.get("status") == "sem_registros" else STATUS_SIMPLES.get(r.get("status"), r.get("status")))
    alertas = [f"Alerta: {a}" for a in r.get("alertas") or []]
    linhas = [f"Resultado: {situacao}", *alertas, "",
              f"Balanço de pares de leituras (entrada: {entrada})",
              f"  Removidos por filtragem: {_taxa(entrada - filtradas, entrada)}"
              + ("" if le.get("filtro") else "  (sem filtro nesta execução)"),
              f"  Pares que atendem ao critério de alinhamento: {_taxa(le['pares_montados'], entrada)}",
              f"  Demais pares retidos: {_taxa(le['pares_nao_montados'], entrada)}", "",
              "Produtos da montagem",
              f"  {co['total']} contigs (200 pb ou mais)" + (f"; o maior tem {co['maior']} pb" if co["total"] else ""),
              f"  {fr['curtos_50_199']} fragmentos curtos (50 a 199 pb)",
              f"  {restritos} fragmentos restritos (< 50 pb, especificidade não validada)"]
    if co["total"]:
        linhas.append(f"  {_taxa(baixa, co['total'])} dos contigs têm cobertura de k-mers abaixo de 2×: consulte "
                      "o indicador cobertura_baixa na tabela TSV")
    linhas += ["", "Arquivos de saída"]
    for chave, descricao in (("contigs", "Contigs"), ("fragmentos", "Fragmentos, incluindo os contigs"),
                             ("restritos", "Fragmentos restritos"), ("nao_montadas", "Pares não montados"),
                             ("filtradas", "Pares após a filtragem")):
        caminhos = r.get("arquivos", {}).get(chave)
        if caminhos:
            nomes = ", ".join(caminhos) if isinstance(caminhos, list) else caminhos
            linhas.append(f"  {descricao}: {nomes}")
    return linhas + ["  RESUMO.txt (Enter abre o relatório completo)", "",
                     "Uso independente dos arquivos ou integração opcional com o Gene-In.",
                     "O resultado descreve a execução e não é diagnóstico."]


def terminal_aberto():
    """False quando o terminal foi fechado: depois disso, o kernel responde EIO a qualquer ioctl nele."""
    try:
        termios.tcgetattr(sys.stdin.fileno())
    except (OSError, termios.error):
        return False
    return True


def _ambiente_do_filho():
    """O filho importa o mesmo genein_builder que a tela, instalado com pip ou não (instalar.sh sem conda)."""
    pacote = str(Path(__file__).resolve().parents[1])
    caminhos = [pacote, *filter(None, os.environ.get("PYTHONPATH", "").split(os.pathsep))]
    return dict(os.environ, PYTHONUNBUFFERED="1", PYTHONPATH=os.pathsep.join(dict.fromkeys(caminhos)))


class Execucao:
    """Roda `genein-builder ARGV` num processo filho e guarda as linhas que ele escreve (stdout e stderr juntos).

    O filho fica num grupo de processos próprio: o terminal fechado não o alcança direto, e a tela manda um único
    SIGTERM. Dois sinais seguidos interromperiam o filho enquanto ele grava `estado: interrompido` no manifesto.
    """

    def __init__(self, argv):
        self.argv = argv
        self.linhas = deque(maxlen=5000)
        self.inicio = time.time()
        self.processo = subprocess.Popen(
            [sys.executable, "-m", "genein_builder.cli", *argv], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True, errors="replace", env=_ambiente_do_filho(),
            start_new_session=True)
        self.leitor = threading.Thread(target=self._ler, daemon=True)
        self.leitor.start()

    def _ler(self):
        for linha in self.processo.stdout:
            self.linhas.append(linha.rstrip("\n").replace("\t", "    "))

    @property
    def codigo(self):
        codigo = self.processo.poll()
        if codigo is None or self.leitor.is_alive():
            return None
        return 130 if codigo == -signal.SIGTERM else codigo

    def cancelar(self):
        """SIGTERM: o filho encerra o minimap2 e o MEGAHIT e marca o manifesto como interrompido."""
        if self.processo.poll() is None:
            self.processo.send_signal(signal.SIGTERM)

    def esperar(self):
        self.processo.wait()
        self.leitor.join()


# ---------- curses ----------

class Interface:
    def __init__(self, tela):
        self.tela = tela
        self.pref = ler_preferencias()
        self.cores = self._cores()
        self.aviso = ""
        self.pronto = ferramentas.conferir_ambiente()[1]   # conferido ao abrir: o que falta aparece no menu

    def _cores(self):
        if not curses.has_colors():
            return dict(titulo=curses.A_REVERSE, destaque=curses.A_REVERSE, ok=curses.A_BOLD, erro=curses.A_BOLD,
                        dica=curses.A_DIM)
        curses.use_default_colors()
        for n, (frente, fundo) in enumerate([(curses.COLOR_BLACK, curses.COLOR_CYAN), (curses.COLOR_GREEN, -1),
                                             (curses.COLOR_RED, -1), (curses.COLOR_YELLOW, -1)], start=1):
            curses.init_pair(n, frente, fundo)
        return dict(titulo=curses.color_pair(1) | curses.A_BOLD, destaque=curses.A_REVERSE,
                    ok=curses.color_pair(2) | curses.A_BOLD, erro=curses.color_pair(3) | curses.A_BOLD,
                    dica=curses.color_pair(4))

    # --- desenho ---

    def escrever(self, y, x, texto, attr=0):
        altura, largura = self.tela.getmaxyx()
        if 0 <= y < altura and 0 <= x < largura:
            try:
                self.tela.addnstr(y, x, texto, largura - x - (y == altura - 1), attr)
            except curses.error:
                pass

    def moldura(self, titulo, rodape):
        """Limpa, desenha a barra de título e o rodapé; devolve (altura, largura) ou None se a janela é pequena."""
        self.tela.erase()
        altura, largura = self.tela.getmaxyx()
        if altura < ALTURA_MINIMA or largura < LARGURA_MINIMA:
            self.escrever(0, 0, f"Aumente a janela (mínimo {LARGURA_MINIMA}x{ALTURA_MINIMA}).")
            return None
        barra = f" Gene-In Builder {__version__} · {titulo}"
        if len(barra) > largura:
            barra = " " + titulo
        if " · /" in barra and len(barra) > largura:
            rotulo, caminho = barra.split(" · ", 1)
            barra = rotulo + " · " + encurtar(caminho, largura - len(rotulo) - 3)
        self.escrever(0, 0, cortar(barra, largura).ljust(largura), self.cores["titulo"])
        if self.aviso:   # até 3 linhas acima do rodapé, para não cortar o aviso
            linhas = textwrap.wrap(self.aviso, largura - 2)[:3]
            for i, linha in enumerate(linhas):
                self.escrever(altura - 1 - len(linhas) + i, 1, linha, self.cores["erro"])
        self.escrever(altura - 1, 0, f" {encaixar_rodape(rodape, largura - 2)}".ljust(largura), self.cores["titulo"])
        return altura, largura

    def paragrafo(self, y, texto, largura, attr=0, maximo=99):
        """Texto quebrado na largura a partir da linha y; se passar de `maximo` linhas, a última termina em '…'."""
        todas = textwrap.wrap(texto, max(10, largura - 4), break_on_hyphens=False)
        linhas = todas[:max(0, min(maximo, self.tela.getmaxyx()[0] - 1 - y))]     # nunca sobre o rodapé
        if linhas and len(todas) > len(linhas):
            linhas[-1] = linhas[-1][:max(10, largura - 4) - 1] + "…"
        for i, linha in enumerate(linhas):
            self.escrever(y + i, 2, linha, attr)
        return y + len(linhas)

    def tecla(self):
        """Próxima tecla, ou None no fim do tempo de espera. Terminal fechado vira interrupção, como no Ctrl+C."""
        try:
            return self.tela.get_wch()
        except curses.error:
            if not terminal_aberto():
                raise KeyboardInterrupt("terminal fechado") from None
            return None

    # --- menu principal ---

    def principal(self):
        atual = 0
        while True:
            escolha, atual = self.escolher("Menu", [o[0] for o in MENU], atual, self._apresentacao,
                                           [o[2] for o in MENU])
            if escolha is None or MENU[escolha][1] is None:
                return
            self.aviso = ""
            getattr(self, MENU[escolha][1])()

    def _apresentacao(self, y, largura):
        y = self.paragrafo(y, "Processamento de leituras pareadas e montagem metagenômica de novo.", largura)
        y = self.paragrafo(y, "FASTA, FASTQ e TSV para análises independentes.", largura, self.cores["dica"])
        if not self.pronto:
            y = self.paragrafo(y, "Falta instalar uma dependência. Consulte Verificar ambiente.",
                               largura, self.cores["erro"])
        return y + 1

    def escolher(self, titulo, opcoes, atual=0, cabecalho=None, descricoes=None,
                 rodape="↑↓ escolhe · Enter abre · Esc ou q sai"):
        """Lista de opções, com a descrição da opção marcada embaixo; devolve (índice escolhido ou None, posição)."""
        while True:
            dims = self.moldura(titulo, rodape)
            if dims:
                y = cabecalho(2, dims[1]) if cabecalho else 2
                cabem = max(1, dims[0] - y - 1)                          # janela pequena: a lista rola
                inicio = min(max(0, atual - cabem + 1), max(0, len(opcoes) - cabem))
                for i, texto in enumerate(opcoes[inicio:inicio + cabem], inicio):
                    marca = "↑" if i == inicio and inicio else "↓" if i == inicio + cabem - 1 < len(opcoes) - 1 else " "
                    self.escrever(y + i - inicio, 1, f"{marca} {texto} ".ljust(dims[1] - 3),
                                  self.cores["destaque"] if i == atual else 0)
                if descricoes:
                    inicio_desc = y + min(cabem, len(opcoes)) + 1
                    self.paragrafo(inicio_desc, descricoes[atual], dims[1], self.cores["dica"],
                                   maximo=dims[0] - 1 - inicio_desc)
            tecla = self.tecla()
            if tecla in ENTER:
                return atual, atual
            if tecla in ("q", ESC, CTRL_C):
                return None, atual
            atual = self._mover(tecla, atual, len(opcoes))

    @staticmethod
    def _mover(tecla, atual, total, pagina=10):
        passo = {curses.KEY_UP: -1, "k": -1, curses.KEY_DOWN: 1, "j": 1, curses.KEY_PPAGE: -pagina,
                 curses.KEY_NPAGE: pagina, curses.KEY_HOME: -total, curses.KEY_END: total}.get(tecla, 0)
        return min(max(atual + passo, 0), total - 1) if total else 0

    # --- formulários ---

    def montar(self):
        escolhido = self.navegador("FASTQ R1 ou pasta do lote", modo="qualquer",
                                   extensoes=EXT_FASTQ)
        if not escolhido:
            return
        if Path(escolhido).is_file():
            if self._recusar_caminho(escolhido):
                return
            form = formulario_run(self.pref)
            self._atribuir(form, form.campos[0], escolhido)
            self.formulario(form)
        else:
            self.montar_pasta(Path(escolhido))

    def montar_pasta(self, pasta):
        self.mensagem("Procurando as amostras", f"Lendo os nomes dos arquivos em {pasta}...")
        busca, juntar = amostras.procurar(pasta), False
        if busca.lanes_separadas:
            resposta = self.confirmar(
                "Juntar as lanes?", "Há amostras sequenciadas em mais de uma lane (L001, L002...). Juntar as lanes de "
                "cada amostra antes de montar? Os arquivos são concatenados dentro da pasta do lote (ocupam o mesmo "
                "espaço que eles). Se não, cada lane é montada como uma amostra.",
                rodape="Enter ou s junta · n segue sem juntar · Esc volta")
            if resposta is None:
                return
            if resposta:
                busca, juntar = amostras.procurar(pasta, juntar_lanes=True), True
        if not busca.amostras:
            self.aviso = f"Nenhum par R1/R2 em {pasta} (nem em duas subpastas). " + " ".join(busca.avisos)
            return
        recusados = lote.caminhos_recusados(busca.amostras)
        if recusados:                     # avisado já na escolha da pasta, não depois do formulário
            self.visualizar(TITULO_CAMINHO_RECUSADO, [lote.explicar_recusados(recusados)])
            return
        escolhidas = self.marcar_amostras(busca, [a.nome for a in busca.amostras])
        if escolhidas:
            self.formulario(formulario_lote(self.pref, pasta, busca, escolhidas, juntar))

    def marcar_amostras(self, busca, marcadas):
        """Tabela das amostras com caixas; devolve os nomes marcados, ou None se voltar."""
        marcadas, atual, topo = set(marcadas), 0, 0
        nomes = [a.nome for a in busca.amostras]
        while True:
            dims = self.moldura(f"Amostras: {len(marcadas)} de {len(nomes)} marcadas",
                                "↑↓ · Espaço marca/desmarca · a todas · Enter continua · Esc volta")
            if dims:
                altura, largura = dims
                avisos = [p for aviso in busca.avisos for p in quebrar("! " + aviso, largura - 4)][:4]
                pagina = max(1, altura - 5 - len(avisos))
                topo = min(max(topo, atual - pagina + 1), atual)
                for i, a in enumerate(busca.amostras[topo:topo + pagina]):
                    n = topo + i
                    caixa = "[x]" if a.nome in marcadas else "[ ]"
                    lanes = f"  lanes {'+'.join('L' + lane for lane in a.lanes)}" if len(a.r1) > 1 else ""
                    texto = f" {caixa} {a.nome.ljust(24)} {a.r1[0].name} + {a.r2[0].name}{lanes}"
                    self.escrever(2 + i, 1, texto[:largura - 3].ljust(largura - 3),
                                  self.cores["destaque"] if n == atual else 0)
                for i, linha in enumerate(avisos):
                    self.escrever(altura - 2 - len(avisos) + i, 2, linha, self.cores["dica"])
            tecla = self.tecla()
            if tecla in (ESC, CTRL_C):
                return None
            if tecla in ENTER:
                if marcadas:
                    return [n for n in nomes if n in marcadas]
                self.aviso = "Marque pelo menos uma amostra."
            elif tecla == " ":
                marcadas ^= {nomes[atual]}
            elif tecla in ("a", "A"):
                marcadas = set() if len(marcadas) == len(nomes) else set(nomes)
            else:
                atual = self._mover(tecla, atual, len(nomes), max(1, self.tela.getmaxyx()[0] - 6))

    def _recusar_caminho(self, *caminhos):
        """True (e a explicação na tela) se o MEGAHIT não aceita algum dos caminhos; a escolha não é guardada."""
        problema = seguranca.problema_megahit(*caminhos)
        if problema:
            self.visualizar(TITULO_CAMINHO_RECUSADO, [problema[:1].upper() + problema[1:]])
        return bool(problema)

    def mensagem(self, titulo, texto):
        """Mostra um texto enquanto a tela faz algo demorado (ler um genoma grande, por exemplo)."""
        dims = self.moldura(titulo, "aguarde...")
        if dims:
            self.paragrafo(2, texto, dims[1])
        self.tela.refresh()

    def criar_indice(self):
        nomes = catalogo.nomes()
        opcoes = [*(f"{n}: {catalogo.GENOMAS[n][0]}" for n in nomes if n in catalogo.GENOMAS),
                  f"univec: {catalogo.UNIVEC['descricao']}", "Selecionar referência FASTA local"]
        texto = ("Os genomas da lista são baixados do NCBI (pasta oficial da montagem, md5 conferido) e indexados em "
                 "~/genein_indices. Precisa de internet; um genoma de mamífero tem ~1 GB comprimido e leva tempo. "
                 "O PhiX já vem no programa.")
        escolha = 0
        while True:                       # Esc no formulário volta a esta lista, não ao menu
            escolha, _ = self.escolher("Gerenciar referências", opcoes, escolha,
                                       cabecalho=lambda y, largura: self.paragrafo(y, texto, largura,
                                                                                   self.cores["dica"]) + 1,
                                       rodape="↑↓ escolhe · Enter segue · Esc volta")
            if escolha is None:
                return
            form = (formulario_indice(self.pref) if escolha == len(nomes) else
                    formulario_catalogo(self.pref, nomes[escolha]))
            if self.formulario(form):
                return

    def formulario(self, form):
        """Edita e roda o formulário; devolve True se rodou, False se voltou."""
        atual, botoes = 0, ["[ Executar ]", "[ Voltar ]"]
        while True:
            total = len(form.campos) + len(botoes)
            self._desenhar_formulario(form, atual, botoes)
            tecla = self.tecla()
            if tecla in (ESC, CTRL_C) or (tecla in ENTER and atual == total - 1):
                return False
            if tecla in ENTER and atual == total - 2:
                if self.confirmar_e_rodar(form):
                    return True
            elif atual < len(form.campos):
                campo = form.campos[atual]
                if tecla == "?":
                    self.visualizar(campo.rotulo, [self._mostrar(form, campo), "", campo.ajuda])
                else:
                    self._agir_no_campo(form, campo, tecla)
            atual = self._mover(tecla, atual, total)

    def _desenhar_formulario(self, form, atual, botoes):
        dims = self.moldura(form.titulo, "↑↓ campo · Enter edita · ? detalhes · e digita · Del apaga · Esc volta")
        if not dims:
            return
        altura, largura = dims
        rotulo = max(len(c.rotulo) for c in form.campos) + 2
        for i, c in enumerate(form.campos):
            valor, cabe = self._mostrar(form, c), largura - rotulo - 5
            if c.tipo in ("arquivo", "nova_pasta") or (c.tipo == "lista" and c.valor):
                valor = encurtar(valor, cabe)                       # caminho: o fim diz mais que o começo
            elif len(valor) > cabe:
                valor = valor[:cabe - 1] + "…"
            texto = f" {c.rotulo.ljust(rotulo)}{valor}"
            self.escrever(2 + i, 1, texto.ljust(largura - 2), self.cores["destaque"] if i == atual else 0)
        y = 3 + len(form.campos)
        for j, botao in enumerate(botoes):
            marcado = atual == len(form.campos) + j
            self.escrever(y, 2 + 14 * j, botao, self.cores["destaque"] if marcado else self.cores["ok"])
        y += 2
        if atual < len(form.campos):
            ajuda = form.campos[atual].ajuda
            if len(textwrap.wrap(ajuda, largura - 4, break_on_hyphens=False)) > min(3, altura - y - 1):
                ajuda = "Pressione ? para ver o valor e a orientação completos."
            y = self.paragrafo(y, ajuda, largura, self.cores["dica"], 3) + 1
        if y < altura - 2:
            comando = shlex.join(["genein-builder", *form.argv()])
            if len(textwrap.wrap(comando, largura - 4, break_on_hyphens=False)) <= altura - y - 2:
                self.escrever(y, 2, "Comando:", curses.A_BOLD)
                self.paragrafo(y + 1, comando, largura)
            else:
                self.escrever(y, 2, "O comando completo aparece na confirmação.", self.cores["dica"])

    @staticmethod
    def _mostrar(form, campo):
        if campo.tipo == "sim_nao":
            return "[x] sim" if campo.valor else "[ ] não"
        if campo.tipo == "selecao":
            juntas = ", lanes juntas" if form.contexto.get("juntar_lanes") else ""
            return f"{len(campo.valor)} de {len(form.contexto['busca'].amostras)} marcadas{juntas}"
        if campo.tipo == "lista":
            vazio = "(sem filtro de hospedeiro)" if campo.chave == "hospedeiro" else "(nenhum)"
            return " ; ".join(campo.valor) or vazio
        if campo.chave == "partes" and not campo.valor:
            return "automático"
        if campo.tipo == "texto":
            return campo.valor or "(nenhum)"
        return str(campo.valor) if campo.valor != "" else "(escolha)"

    def _agir_no_campo(self, form, campo, tecla):
        self.aviso = ""
        if tecla in ENTER:
            self._editar(form, campo)
        elif tecla == "e" and campo.tipo in ("arquivo", "lista", "nova_pasta"):
            texto = self.editar_linha(f"{campo.rotulo}:", "" if campo.tipo == "lista" else str(campo.valor))
            if texto:
                self._atribuir(form, campo, self._caminho(texto))
        elif tecla in (curses.KEY_DC, "x", *APAGAR) and campo.tipo in ("arquivo", "lista", "nova_pasta", "texto"):
            if campo.tipo == "lista":
                if campo.valor and self.confirmar("Tirar este da lista?", campo.valor[-1]):
                    campo.valor = campo.valor[:-1]      # um de cada vez: o último da lista
                    if campo.chave == "hospedeiro" and not campo.valor:
                        self.aviso = "Sem índice de hospedeiro: as leituras do hospedeiro não serão removidas."
            else:
                campo.valor = ""

    def _caminho(self, texto):
        caminho, avisos = caminho_digitado(texto)
        self.aviso = " ".join(avisos)
        return caminho

    def _editar(self, form, campo):
        if campo.tipo == "sim_nao":
            campo.valor = not campo.valor
        elif campo.tipo == "inteiro":
            self._editar_inteiro(campo)
        elif campo.tipo == "texto":
            self._editar_texto_livre(campo)
        elif campo.tipo == "selecao":
            escolhidas = self.marcar_amostras(form.contexto["busca"], campo.valor)
            if escolhidas:
                campo.valor = escolhidas
        elif campo.tipo == "nova_pasta":
            self._escolher_pasta_nova(form, campo)
        elif campo.chave in ("hospedeiro", "contaminantes") and self._escolher_indice_instalado(campo):
            return
        else:
            inicio = Path(campo.valor[-1] if campo.tipo == "lista" and campo.valor else campo.valor or "").parent
            escolhido = self.navegador(campo.rotulo, inicio if campo.valor else None, campo.modo, campo.extensoes)
            if escolhido:
                self._atribuir(form, campo, escolhido)

    def _escolher_pasta_nova(self, form, campo):
        """Onde criar (pelo navegador) e o nome da pasta nova (digitado, com a sugestão preenchida)."""
        sugestao = Path(str(campo.valor) or self._sugestao_saida(form) or Path.home() / "saida")
        onde = self.navegador("local da nova pasta", sugestao.parent, "pasta")
        if not onde:
            return
        nome = self.editar_linha(f"Nome da pasta nova dentro de {onde}:", sugestao.name)
        if nome and nome.strip():
            caminho = self._caminho(os.path.join(onde, nome.strip()))
            if not (form.comando in ("run", "lote") and self._recusar_caminho(caminho)):
                campo.valor = caminho

    def _escolher_indice_instalado(self, campo):
        """Lista os índices já criados; devolve False para seguir ao navegador (nenhum ou "outra pasta")."""
        bases = [Path.home() / "genein_indices",
                 *(Path(i).parent for chave in ("hospedeiro", "contaminantes") for i in self.pref.get(chave, []))]
        instalados = [(pasta, texto) for pasta, texto in indices_instalados(bases) if pasta not in campo.valor]
        if not instalados:
            return False
        opcoes = [texto for _, texto in instalados] + ["Procurar em outra pasta..."]
        escolha, _ = self.escolher(f"{campo.rotulo}: índices já criados", opcoes,
                                   rodape="↑↓ escolhe · Enter usa · Esc volta")
        if escolha is None:
            return True
        if escolha == len(instalados):
            return False
        campo.valor.append(instalados[escolha][0])
        return True

    def _sugerir_partes(self, form, fasta):
        campo = next(c for c in form.campos if c.chave == "partes")
        self.mensagem("Lendo o genoma", f"Lendo {Path(fasta).name} para sugerir em quantas partes dividir o índice. "
                                        "Num genoma de mamífero, leva alguns minutos.")
        try:
            tamanhos = indice.comprimentos(fasta)
        except (OSError, ValueError, EOFError) as e:
            self.aviso = f"Não foi possível ler {fasta}: {e}"
            return
        if not tamanhos:
            self.aviso = f"{Path(fasta).name} não tem nenhuma sequência ('>'): não parece um FASTA."
            return
        partes, campo.ajuda = explicar_partes(tamanhos, memoria.disponivel())
        if partes:
            campo.valor = partes

    def _editar_inteiro(self, campo):
        texto = self.editar_linha(f"{campo.rotulo}:", str(campo.valor))
        if texto is None:
            return
        minimo = 0 if campo.chave == "partes" else 1         # partes 0: automático
        if texto.strip().isdigit() and int(texto) >= minimo:
            campo.valor = int(texto)
        else:
            self.aviso = f"{campo.rotulo}: use um número inteiro maior ou igual a {minimo}."

    def _editar_texto_livre(self, campo):
        texto = self.editar_linha(f"{campo.rotulo}:", campo.valor)
        if texto is None:
            return
        texto = texto.strip()
        if texto and campo.chave == "remocao_esperada":
            try:
                referencias.ler_faixa(texto)
            except ErroDeUso as e:
                self.aviso = str(e)
                return
        campo.valor = texto

    def _atribuir(self, form, campo, caminho):
        """Guarda o caminho e, ao escolher o R1 ou o FASTA, sugere o R2 e a pasta de saída (sem apagar o que foi
        digitado). Na montagem, o R1, o R2 e a saída que o MEGAHIT não aceita são recusados já aqui."""
        if form.comando in ("run", "lote") and campo.chave in ("r1", "r2", "saida") and self._recusar_caminho(caminho):
            return
        if campo.tipo == "lista":
            if caminho not in campo.valor:
                campo.valor.append(caminho)
        else:
            campo.valor = caminho
        if campo.tipo != "nova_pasta":
            self.pref["ultima_pasta"] = str(Path(caminho).parent)
        por_chave = {c.chave: c for c in form.campos}
        if campo.chave == "r1":
            por_chave["r2"].sugerir(sugerir_r2(caminho))
        if campo.chave in ("r1", "fasta"):
            por_chave["saida"].sugerir(self._sugestao_saida(form))
        if campo.chave == "fasta":
            self._sugerir_partes(form, caminho)

    @staticmethod
    def _sugestao_saida(form):
        if form.comando == "lote":
            return ""
        v = form.valores()
        origem, base = (v["r1"], "genein_saidas") if form.comando == "run" else (v["fasta"], "genein_indices")
        return pasta_nova(Path.home() / base, nome_amostra(origem, form.comando == "run")) if origem else ""

    def confirmar_e_rodar(self, form):
        faltam = form.faltando()
        if faltam:
            self.aviso = "Preencha: " + ", ".join(faltam)
            return False
        if Path(form.valores()["saida"]).exists():
            self.aviso = "A pasta de saída já existe: escolha uma pasta nova."
            return False
        v = form.valores()
        if form.comando in ("run", "lote") and self._recusar_caminho(*(v[c] for c in ("r1", "r2", "saida") if c in v)):
            return False                  # a saída sugerida (pasta pessoal com acento, por exemplo)
        comando = shlex.join(["genein-builder", *form.argv()])
        if form.comando in ("run", "lote") and not form.valores()["hospedeiro"]:
            pergunta, texto = "Continuar sem filtro de hospedeiro?", (
                "Nenhum índice do hospedeiro foi selecionado. Leituras do hospedeiro podem permanecer na amostra. "
                "Use Esc para revisar a seleção ou confirme para prosseguir. "
                f"Comando: {comando}")
        else:
            pergunta, texto = "Executar este comando?", comando
        if not self.confirmar(pergunta, texto):
            return False
        self.pref = lembrar(self.pref, form)
        gravar_preferencias(self.pref)
        self.acompanhar(form)
        return True

    def confirmar(self, pergunta, texto="", rodape="Enter ou s confirma · Esc ou n volta"):
        """True (Enter ou s), False (n) ou None (Esc); quem só quer sim/não trata None como não."""
        topo = 0
        while True:
            altura, largura = self.tela.getmaxyx()
            linhas = textwrap.wrap(texto, max(10, largura - 4), break_on_hyphens=False)
            pagina = max(1, altura - 5)
            topo = min(topo, max(0, len(linhas) - pagina))
            dica = "↑↓ rola · " if len(linhas) > pagina else ""
            if self.moldura(pergunta, dica + rodape):
                for i, linha in enumerate(linhas[topo:topo + pagina]):
                    self.escrever(2 + i, 2, linha)
                self.escrever(altura - 2, 2, pergunta, curses.A_BOLD)
            tecla = self.tecla()
            topo = self._mover(tecla, topo, len(linhas), pagina)
            if tecla in (*ENTER, "s", "S"):
                return True
            if tecla in ("n", "N"):
                return False
            if tecla in (ESC, CTRL_C):
                return None

    # --- edição de uma linha ---

    def editar_linha(self, rotulo, valor=""):
        """Edita um texto na parte de baixo da tela. Enter confirma; Esc cancela (devolve None). O valor sugerido vem
        selecionado: digitar ou colar (um caminho absoluto, por exemplo) substitui; ← → Home End ou apagar mantêm."""
        texto, cursor, selecionado = list(valor), len(valor), bool(valor)
        try:
            while True:
                self._desenhar_linha(rotulo, texto, cursor, selecionado)
                tecla = self.tecla()
                if tecla in ENTER:
                    return "".join(texto)
                if tecla in (ESC, CTRL_C):
                    return None
                if selecionado and isinstance(tecla, str) and tecla.isprintable():
                    texto, cursor = [], 0
                selecionado = False
                texto, cursor = self._editar_texto(texto, cursor, tecla)
        finally:
            self._cursor(0)

    def _cursor(self, visivel):
        try:
            curses.curs_set(visivel)
        except curses.error:
            pass

    def _desenhar_linha(self, rotulo, texto, cursor, selecionado=False):
        altura, largura = self.tela.getmaxyx()
        visivel = max(10, largura - 4)
        inicio = max(0, cursor - visivel + 1)
        for y in (altura - 5, altura - 4, altura - 3):
            self.escrever(y, 0, " " * largura)
        dica = ("digitar ou colar substitui · ← → mantém · " if selecionado else "Ctrl+U apaga · ")
        self.escrever(altura - 5, 1, cortar(rotulo, largura - 2), curses.A_BOLD)
        self.escrever(altura - 4, 1, encaixar_rodape(f"Enter confirma · {dica}Esc cancela", largura - 2),
                      self.cores["dica"])
        self.escrever(altura - 3, 1, "".join(texto)[inicio:inicio + visivel],
                      curses.A_REVERSE if selecionado else curses.A_UNDERLINE)
        self._cursor(1)
        try:
            self.tela.move(altura - 3, 1 + cursor - inicio)
        except curses.error:
            pass

    @staticmethod
    def _editar_texto(texto, cursor, tecla):
        if tecla in APAGAR and cursor > 0:
            return texto[:cursor - 1] + texto[cursor:], cursor - 1
        if tecla == curses.KEY_DC:
            return texto[:cursor] + texto[cursor + 1:], cursor
        if tecla == CTRL_U:
            return texto[cursor:], 0
        movimento = {curses.KEY_LEFT: cursor - 1, curses.KEY_RIGHT: cursor + 1, curses.KEY_HOME: 0,
                     curses.KEY_END: len(texto)}
        if tecla in movimento:
            return texto, min(max(movimento[tecla], 0), len(texto))
        if isinstance(tecla, str) and tecla.isprintable():
            return texto[:cursor] + [tecla] + texto[cursor:], cursor + 1
        return texto, cursor

    # --- navegador de arquivos ---

    def navegador(self, titulo, inicio=None, modo="arquivo", extensoes=()):
        """Escolhe um arquivo (modo 'arquivo'), uma pasta ('pasta') ou qualquer um ('qualquer'). None se cancelar."""
        pasta = Path(inicio or self.pref.get("ultima_pasta") or os.getcwd())
        pasta = pasta if pasta.is_dir() else Path.home()
        estado = dict(pasta=pasta.resolve(), atual=0, topo=0, ocultos=False, todos=False, modo=modo,
                      extensoes=extensoes)
        while True:
            itens = self._itens(estado)
            self._desenhar_navegador(titulo, estado, itens, modo, extensoes)
            tecla = self.tecla()
            if tecla == "?":
                destino = estado["pasta"] / itens[estado["atual"]][0] if itens else estado["pasta"]
                ajuda = [str(destino), "", "Enter abre a pasta ou seleciona o arquivo.",
                         "/ digita um caminho. ~ abre a pasta pessoal.",
                         "t alterna o filtro. h mostra ou oculta arquivos ocultos."]
                if modo != "arquivo":
                    ajuda.append("Espaço escolhe o item marcado. A tecla . escolhe a pasta atual.")
                if Path("/mnt/c").is_dir():
                    ajuda.append("w abre o disco do Windows.")
                self.visualizar("Caminho completo", ajuda)
                continue
            resultado = self._tecla_navegador(tecla, estado, itens, modo)
            if resultado is not None:
                return resultado or None

    def _itens(self, estado):
        filtro = dict(ocultos=estado["ocultos"], extensoes=() if estado["todos"] else estado["extensoes"],
                      so_pastas=estado["modo"] == "pasta" and not estado["todos"])
        try:
            return listar(estado["pasta"], **filtro)
        except OSError as e:
            self.aviso = f"Não foi possível abrir {estado['pasta']}: {e.strerror or e}"
            estado["pasta"] = estado["pasta"].parent
            return listar(estado["pasta"], **filtro)

    def _desenhar_navegador(self, titulo, estado, itens, modo, extensoes):
        rodape = {"arquivo": "Enter abre/escolhe",
                  "pasta": "Enter abre · Espaço escolhe a marcada · . esta pasta",
                  "qualquer": "Enter abre/escolhe · Espaço escolhe a marcada · . esta pasta"}[modo]
        extra = " · w Windows" if Path("/mnt/c").is_dir() else ""
        filtro = " · t todos os arquivos" if (extensoes or modo == "pasta") and not estado["todos"] else ""
        completo = f"{rodape} · ? detalhes · / digita · ~ início{extra}{filtro} · h ocultos · Esc volta"
        if self.tela.getmaxyx()[1] < 90:
            completo = ("Enter abre · Espaço escolhe · . aqui · ? ajuda · Esc volta" if modo != "arquivo"
                        else "Enter abre/escolhe · ? ajuda · / digita · Esc volta")
        dims = self.moldura(f"Escolher: {titulo}", completo)
        if not dims:
            return
        altura, largura = dims
        self.escrever(1, 1, encurtar(str(estado["pasta"]), largura - 2), curses.A_BOLD)
        linhas = altura - 5
        estado["atual"] = min(estado["atual"], max(len(itens) - 1, 0))
        estado["topo"] = min(max(estado["topo"], estado["atual"] - linhas + 1), estado["atual"])
        for i, (nome, e_pasta) in enumerate(itens[estado["topo"]:estado["topo"] + linhas]):
            n = estado["topo"] + i
            attr = self.cores["destaque"] if n == estado["atual"] else self._attr_item(nome, e_pasta, extensoes)
            self.escrever(2 + i, 2, f" {encurtar(nome, largura - 7)}{'/' if e_pasta else ''} ".ljust(largura - 4), attr)

    def _attr_item(self, nome, e_pasta, extensoes):
        if e_pasta:
            return curses.A_BOLD
        return self.cores["ok"] if nome.lower().endswith(extensoes) and extensoes else 0

    def _tecla_navegador(self, tecla, estado, itens, modo):
        """Devolve o caminho escolhido, '' para cancelar, ou None para continuar navegando."""
        self.aviso = ""
        marcado = estado["pasta"] / itens[estado["atual"]][0] if itens else estado["pasta"]
        e_pasta = bool(itens) and itens[estado["atual"]][1]
        if tecla in (ESC, CTRL_C):
            return ""
        if tecla in ENTER:
            if e_pasta:
                return self._entrar(estado, marcado)
            return str(marcado) if itens and modo != "pasta" else None
        if tecla == " " and itens and (e_pasta and modo != "arquivo" or not e_pasta and modo != "pasta"):
            return str(marcado.resolve()) if e_pasta else str(marcado)
        if tecla == "." and modo != "arquivo":
            return str(estado["pasta"])
        if tecla in (*APAGAR, curses.KEY_LEFT):
            return self._entrar(estado, estado["pasta"].parent)
        atalhos = {"~": Path.home(), "w": Path("/mnt/c")}
        if tecla in atalhos and atalhos[tecla].is_dir():
            return self._entrar(estado, atalhos[tecla])
        if tecla == "h":
            estado["ocultos"] = not estado["ocultos"]
        elif tecla == "t":
            estado["todos"] = not estado["todos"]
        elif tecla == "/":
            return self._digitar_no_navegador(estado, modo)
        else:
            estado["atual"] = self._mover(tecla, estado["atual"], len(itens), max(1, self.tela.getmaxyx()[0] - 6))
        return None

    @staticmethod
    def _entrar(estado, pasta):
        estado.update(pasta=pasta.resolve(), atual=0, topo=0)
        return None

    def _digitar_no_navegador(self, estado, modo):
        texto = self.editar_linha("Caminho (pode colar C:\\... do Windows):", str(estado["pasta"]) + "/")
        if not texto:
            return None
        p = Path(self._caminho(texto))
        if p.is_dir():
            return self._entrar(estado, p) if modo == "arquivo" else str(p)
        if p.is_file() and modo != "pasta":
            return str(p)
        self.aviso = f"Não encontrado: {p}. {self.aviso}".strip()
        return None

    # --- execução ---

    def acompanhar(self, form):
        saida = form.valores()["saida"]
        execucao = Execucao(form.argv())
        try:
            self._enquanto_roda(form, execucao, saida)
        except KeyboardInterrupt:        # SIGTERM ou SIGHUP na interface: o filho não pode ficar sozinho
            execucao.cancelar()
            execucao.esperar()
            raise
        self._fim_da_execucao(form, execucao, saida)

    def _enquanto_roda(self, form, execucao, saida):
        cancelando = False
        while execucao.codigo is None:
            self._desenhar_execucao(form, execucao, saida, cancelando)
            self.tela.timeout(300)
            tecla = self.tecla()
            self.tela.timeout(-1)
            if tecla in ("c", "C", CTRL_C) and not cancelando:
                cancelando = self.confirmar("Cancelar a execução?",
                                            "Os programas externos são encerrados e a saída fica incompleta "
                                            "(estado interrompido no manifesto).")
                if cancelando:
                    execucao.cancelar()

    def _desenhar_execucao(self, form, execucao, saida, cancelando):
        dims = self.moldura("Executando", "c cancela" if not cancelando else "cancelando...")
        if not dims:
            return
        altura, largura = dims
        y = self.paragrafo(2, shlex.join(["genein-builder", *execucao.argv]), largura, curses.A_BOLD,
                           max(3, (altura - 6) // 2))
        decorrido = time.strftime("%H:%M:%S", time.gmtime(time.time() - execucao.inicio))
        y = self.paragrafo(y + 1, f"Tempo: {decorrido}    Etapa: {self._etapa(form, saida, execucao)}", largura,
                           self.cores["ok"], 3)
        self._ultimas_linhas(execucao.linhas, y + 1, altura - 3, largura)

    @staticmethod
    def _etapa(form, saida, execucao):
        if form.comando == "indice":
            return "criando o índice (minimap2)"
        if form.comando == "catalogo":
            return "baixando do NCBI, conferindo o md5 e criando o índice (minimap2)"
        if form.comando == "lote":
            atual = next((m for m in map(_LOTE.match, reversed(list(execucao.linhas))) if m), None)
            if not atual:
                return "localização e conferência das amostras"
            n, total, nome = atual.groups()
            return f"amostra {n} de {total} ({nome}): {Interface._etapa_run(Path(saida) / nome)}"
        return Interface._etapa_run(saida)

    @staticmethod
    def _etapa_run(saida):
        lido = etapa_atual(saida)
        if lido is None:
            return "conferindo entradas, disco e memória"
        estado, etapa, segundos = lido
        feitas = ", ".join(f"{ETAPAS.get(k, k).split(' (')[0]} {s:.0f} s" for k, s in segundos.items())
        return f"{ETAPAS.get(etapa, etapa or estado)}" + (f"   (etapas concluídas: {feitas})" if feitas else "")

    def _ultimas_linhas(self, linhas, y0, y1, largura):
        quebradas = [parte for linha in list(linhas) for parte in quebrar(linha, largura - 4)]
        for i, linha in enumerate(quebradas[-max(0, y1 - y0):]):
            texto = linha.lstrip()
            if texto.startswith(("erro", "interrompido", "ERRO")):
                attr = self.cores["erro"]
            elif texto.startswith(("AVISO", "Alerta:", "Obs.")):
                attr = self.cores["dica"]
            else:
                attr = 0
            self.escrever(y0 + i, 2, linha, attr)

    def _fim_da_execucao(self, form, execucao, saida):
        execucao.esperar()
        codigo = execucao.codigo
        resumo = Path(saida) / "RESUMO.txt"
        tem_resumo = resumo.is_file() or (Path(saida) / "lote.tsv").is_file()
        if form.comando in ("run", "lote") and (tem_resumo or (Path(saida) / "manifesto_execucao.json").is_file()):
            self._lembrar_resultado(Path(saida))
        while True:
            rodape = ("Enter mostra o resultado · " if tem_resumo else "") + "Esc volta ao menu"
            dims = self.moldura("Processamento concluído" if codigo == 0 else "Execução encerrada", rodape)
            if dims:
                altura, largura = dims
                cor = self.cores["ok"] if codigo == 0 else self.cores["erro"]
                y = self.paragrafo(2, shlex.join(["genein-builder", *execucao.argv]), largura, curses.A_BOLD,
                                   max(3, (altura - 6) // 2))
                self.escrever(y + 1, 2, f"Resultado: {descrever_codigo(codigo)}", cor)
                self._ultimas_linhas(execucao.linhas, y + 3, altura - 3, largura)
            tecla = self.tecla()
            if tecla in ENTER and tem_resumo:
                self.ver_saida(Path(saida))
            elif tecla in (ESC, CTRL_C, "q") or tecla in ENTER:
                return

    # --- resultado e conferência ---

    def _lembrar_resultado(self, pasta):
        self.pref["pasta_resultados"] = str(pasta.absolute().parent)
        gravar_preferencias(self.pref)

    def ver_resultado(self):
        escolhido = self.navegador("pasta de resultados", inicio=pasta_resultados(self.pref), modo="qualquer",
                                   extensoes=("resumo.txt", "lote.tsv"))
        if not escolhido:
            return
        pasta = Path(escolhido) if Path(escolhido).is_dir() else Path(escolhido).parent
        if any((pasta / nome).is_file() for nome in ("RESUMO.txt", "manifesto_execucao.json", "lote.tsv")):
            self._lembrar_resultado(pasta)
            self.ver_saida(pasta)
        else:
            self.aviso = (f"Em {pasta} não há resultado do Gene-In Builder (RESUMO.txt, manifesto_execucao.json ou "
                          "lote.tsv). Escolha a pasta de saída de uma amostra ou de um lote.")

    def ver_saida(self, pasta):
        """Resumo em linguagem simples; Enter abre o RESUMO.txt (ou o manifesto, se não terminou). Num lote, a tabela
        das amostras; Enter escolhe uma."""
        if (pasta / "lote.tsv").is_file():
            self.visualizar(f"Lote · {pasta}", explicar_lote(pasta), lambda: self._amostra_do_lote(pasta),
                            "Enter escolhe uma amostra")
            return
        completo = pasta / "RESUMO.txt"
        if not completo.is_file():
            completo = pasta / "manifesto_execucao.json"
        self.visualizar(f"Resultado · {pasta}", explicar_resultado(pasta),
                        lambda: self.ver_arquivo(f"{completo.name} · {pasta}", completo), f"Enter abre o {completo.name}")

    def _amostra_do_lote(self, pasta):
        pastas = sorted(p for p in pasta.iterdir() if (p / "manifesto_execucao.json").is_file())
        if not pastas:
            self.aviso = "Nenhuma amostra deste lote chegou a criar a pasta."
            return
        escolha, _ = self.escolher("Escolha a amostra", [p.name for p in pastas], rodape="↑↓ escolhe · Enter abre · Esc volta")
        if escolha is not None:
            self.ver_saida(pastas[escolha])

    def ver_arquivo(self, titulo, caminho):
        try:
            linhas = caminho.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError as e:
            self.aviso = f"Não foi possível ler {caminho}: {e.strerror or e}"
            return
        self.visualizar(titulo, linhas)

    def conferir(self):
        linhas, self.pronto = ferramentas.conferir_ambiente()
        self.visualizar("Verificar ambiente", linhas)

    def visualizar(self, titulo, linhas, ao_enter=None, rotulo_enter=""):
        topo = 0
        while True:
            dims = self.moldura(titulo, f"↑↓ PgUp PgDn rola · {rotulo_enter + ' · ' if ao_enter else ''}Esc volta")
            altura, largura = dims or self.tela.getmaxyx()
            quebradas = [p for linha in linhas for p in quebrar(linha, largura - 3)]
            pagina = max(1, altura - 3)
            topo = min(max(topo, 0), max(len(quebradas) - pagina, 0))
            if dims:
                for i, linha in enumerate(quebradas[topo:topo + pagina]):
                    self.escrever(1 + i, 1, linha)
            tecla = self.tecla()
            if tecla in ENTER and ao_enter:
                ao_enter()
            elif tecla in (ESC, CTRL_C, "q", *ENTER):
                return
            else:
                topo = self._mover(tecla, topo, len(quebradas), pagina)


def _iniciar(tela):
    curses.noecho()
    curses.raw()            # Ctrl+C vira tecla: a tela decide se cancela, em vez de matar a interface
    tela.keypad(True)
    if curses.has_colors():
        curses.start_color()
    interface = Interface(tela)
    interface._cursor(0)
    try:
        interface.principal()
    finally:
        gravar_preferencias(interface.pref)
    return 0


def abrir():
    """Abre a interface. Devolve o código de saída do programa."""
    if not (sys.stdin.isatty() and sys.stdout.isatty()):
        print("erro: `genein-builder tela` precisa de um terminal interativo; para scripts, use `run` e `indice`.",
              file=sys.stderr)
        return 2
    locale.setlocale(locale.LC_ALL, "")
    os.environ.setdefault("ESCDELAY", "25")
    tela = curses.initscr()
    try:
        return _iniciar(tela)
    except KeyboardInterrupt:  # SIGTERM ou terminal fechado; um run em curso já foi encerrado em `acompanhar`
        return 130
    finally:
        try:
            curses.endwin()
        except curses.error:   # terminal já fechado: não há o que restaurar
            pass
