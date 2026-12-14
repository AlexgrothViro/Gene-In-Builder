"""Gene-In Builder — processamento de leituras pareadas e montagem metagenômica de novo.

  genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o SAIDA [--hospedeiro INDICE ...] [--contaminantes INDICE ...] [-t N]
                     [--sem-phix] [--controle-negativo TEXTO] [--remocao-esperada MIN,MAX] [--ignorar-memoria-montagem]
  genein-builder lote --pasta PASTA_DAS_AMOSTRAS -o SAIDA [--amostras NOME ...] [--juntar-lanes] [--listar]
                      [as opções do run]
  genein-builder indice --fasta GENOMA.fna -o PASTA [--partes N] [--preservar VIRUS.fna ... | --preservar-refseq] [-t N]
  genein-builder catalogo [NOME [-o PASTA] [--partes N] [--sem-mito] [--preservar-refseq]]
                         (genomas do NCBI, md5 conferido; sem NOME, lista o catálogo)
  genein-builder tela    (menus no próprio terminal para montar o `run`, o `lote`, o `indice` e o `catalogo`)
  genein-builder conferir  (minimap2, MEGAHIT, memória e CPUs; código 2 se falta um programa)

`genein-builder COMANDO -h` mostra todas as opções de um comando.
Códigos de saída: 0 terminou; 2 entrada ou opção inválida, ou disco ou memória insuficiente; 1 uma etapa falhou;
130 interrompido. Com entrada inválida ou disco insuficiente, nada é gravado.
"""
import argparse
import re
import shlex
import signal
import sys
from pathlib import Path

from . import __version__
from .erros import ErroDeExecucao, ErroDeUso

if sys.platform != "win32":
    from . import amostras, catalogo, entradas, ferramentas, indice, lote, pipeline, referencias, resumo


class ArgumentosPT(argparse.ArgumentParser):
    """Ajuda e erros comuns em português; mantém semântica/códigos do argparse."""
    def __init__(self, *args, **kwargs):
        kwargs.setdefault("add_help", False)
        super().__init__(*args, **kwargs)
        self._positionals.title = "comandos/argumentos"
        self._optionals.title = "opções"
        self.add_argument("-h", "--help", action="help", help="mostra esta ajuda e sai")

    def format_usage(self):
        return super().format_usage().replace("usage:", "uso:", 1)

    def format_help(self):
        return super().format_help().replace("usage:", "uso:", 1)

    def error(self, message):
        for original, traducao in (("the following arguments are required", "faltam argumentos obrigatórios"),
                                    ("unrecognized arguments", "argumentos não reconhecidos"),
                                    ("invalid choice", "opção inválida"), ("choose from", "escolha entre"),
                                    ("expected at least one argument", "espera pelo menos um argumento"),
                                    ("expected one argument", "espera um argumento"),
                                    ("invalid int value", "número inteiro inválido"),
                                    ("not allowed with argument", "não combina com o argumento"),
                                    ("argument ", "argumento ")):
            message = message.replace(original, traducao)
        self.print_usage(sys.stderr)
        self.exit(2, f"{self.prog}: erro: {message}\n")


def _argumentos():
    ap = ArgumentosPT(prog="genein-builder", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"genein-builder {__version__}",
                    help="mostra a versão e sai")
    sub = ap.add_subparsers(dest="comando", required=True, metavar="COMANDO", parser_class=ArgumentosPT)

    r = sub.add_parser("run", help="processa uma amostra e exporta sequências, tabelas e relatórios")
    r.add_argument("-1", "--r1", required=True, help="FASTQ R1 (gzip ou não)")
    r.add_argument("-2", "--r2", required=True, help="FASTQ R2, com as leituras correspondentes na mesma ordem de R1")
    r.add_argument("-o", "--saida", required=True, help="pasta de saída NOVA (não existente)")
    _opcoes_run(r)

    lt = sub.add_parser("lote", help="processa sequencialmente as amostras pareadas de uma pasta")
    lt.add_argument("--pasta", required=True, help="pasta com os FASTQ (e até duas subpastas); aceita C:\\... do Windows")
    lt.add_argument("-o", "--saida", help="pasta NOVA do lote; cada amostra vai para SAIDA/<nome>")
    lt.add_argument("--amostras", nargs="+", default=[], metavar="NOME",
                    help="só estas amostras (os nomes que --listar mostra); sem isso, todas")
    lt.add_argument("--juntar-lanes", action="store_true",
                    help="junta as lanes (L001, L002...) de cada amostra antes de montar; sem isso, cada lane é "
                         "uma amostra")
    lt.add_argument("--listar", action="store_true", help="lista as amostras sem processá-las")
    _opcoes_run(lt)

    i = sub.add_parser("indice", help="cria o índice de um genoma para --hospedeiro ou --contaminantes")
    i.add_argument("--fasta", required=True, help="genoma em FASTA (gzip ou não)")
    i.add_argument("-o", "--saida", required=True, help="pasta NOVA do índice (não existente)")
    _opcoes_indice(i)

    c = sub.add_parser("catalogo", help="lista os genomas do catálogo; com um NOME, baixa do NCBI (md5 conferido) e "
                                        "cria o índice")
    c.add_argument("nome", nargs="?", help="referência do catálogo (ex.: suino). Omita o nome para listar")
    c.add_argument("-o", "--saida", help="pasta NOVA do índice (padrão: ~/genein_indices/NOME)")
    c.add_argument("--sem-mito", action="store_true",
                   help="não cria o índice próprio da mitocôndria (por padrão ela entra: da montagem, ou o RefSeq "
                        "curado para humano e suíno)")
    _opcoes_indice(c)

    sub.add_parser("tela", help="abre menus no terminal, sem decorar comandos: montar uma amostra ou uma pasta inteira, "
                                "preparar o genoma do hospedeiro e ver o resultado")
    sub.add_parser("conferir", help="confere se o minimap2 e o MEGAHIT estão instalados nas versões certas e mostra a "
                                    "memória e os processadores; diz o que falta")
    return ap


def _opcoes_indice(i):
    i.add_argument("--partes", type=int, default=None,
                   help="divide o genoma em N índices para gastar menos memória (padrão: automático, o menor N que cabe "
                        "em 80%% da memória disponível)")
    i.add_argument("--preservar", nargs="+", default=[], metavar="FASTA",
                   help="FASTA de vírus e fagos a preservar: o que alinha a eles no genoma vira N antes de indexar. "
                        "Use no índice de bactérias (fezes, swab) para o filtro não remover fagos e profagos")
    i.add_argument("--preservar-refseq", action="store_true",
                   help="preserva o RefSeq viral inteiro (baixado do NCBI uma vez, md5 conferido); não distingue "
                        "retrovírus endógeno de exógeno")
    i.add_argument("-t", "--threads", type=int, default=1, help="threads do minimap2 (padrão 1)")
    i.add_argument("--minimap2", help="caminho do minimap2, se não estiver no PATH")


def _opcoes_run(r):
    r.add_argument("--hospedeiro", nargs="+", default=[], metavar="INDICE",
                   help="índice(s) do hospedeiro: pasta do `indice` ou arquivos .mmi feitos com `minimap2 -x sr`; "
                        "a omissão desativa apenas a filtragem por hospedeiro")
    r.add_argument("--contaminantes", nargs="+", default=[], metavar="INDICE",
                   help="índice(s) de outras sequências a remover (UniVec, rRNA, bactérias). O PhiX já vem embutido. "
                        "Para bactérias, crie o índice com `indice --preservar` para não remover fagos junto")
    r.add_argument("--sem-phix", action="store_true",
                   help="não remove o PhiX (que vem embutido e é removido por padrão); use em estudos de Microviridae")
    r.add_argument("--controle-negativo", metavar="TEXTO",
                   help="identificação do controle, sem avaliação automática. Quando ausente, o relatório indica "
                        "'nenhum controle negativo declarado'")
    r.add_argument("--remocao-esperada", metavar="MIN,MAX",
                   help="faixa de remoção esperada para o tipo de amostra, em %% (ex.: 80,99); fora dela, alerta")
    r.add_argument("-t", "--threads", type=int, default=1, help="threads do minimap2 e do MEGAHIT (padrão 1)")
    r.add_argument("--ignorar-memoria-montagem", action="store_true",
                   help="monta mesmo quando a estimativa de memória da montagem (modelo calibrado) não cabe na "
                        "memória disponível; fica registrado no RESUMO.txt. O mínimo operacional do MEGAHIT continua exigido")
    r.add_argument("--minimap2", help="caminho do minimap2, se não estiver no PATH")
    r.add_argument("--megahit", help="caminho do MEGAHIT, se não estiver no PATH")


def _conferir_opcoes_indice(a):
    if a.partes is not None and a.partes < 1:
        raise ErroDeUso("--partes deve ser >= 1")
    for fasta in a.preservar:
        if not Path(fasta).is_file():
            raise ErroDeUso(f"FASTA a preservar não encontrado: {fasta}")


def _catalogo(a):
    if not a.nome:
        print("\n".join(catalogo.descrever()))
        return
    _conferir_opcoes_indice(a)
    saida = a.saida or str(catalogo.pasta_padrao(a.nome))
    if a.nome != "phix":                  # o PhiX é recusado com explicação, sem pedir o minimap2
        minimap2 = ferramentas.localizar("minimap2", a.minimap2)
    else:
        minimap2 = None
    _relatar_indice(*catalogo.preparar(a.nome, saida, minimap2, a.partes, a.threads, a.preservar,
                                       a.preservar_refseq, a.sem_mito), saida, contaminante=a.nome == "univec")


def _indice(a):
    _conferir_opcoes_indice(a)
    if not Path(a.fasta).is_file():
        raise ErroDeUso(f"FASTA não encontrado: {a.fasta}")
    minimap2 = ferramentas.localizar("minimap2", a.minimap2)
    preservar, origens = list(a.preservar), None
    if a.preservar_refseq:
        refseq = catalogo.refseq_viral(catalogo.pasta_cache())
        origens = [*(dict(fasta=Path(p).name, sha256=entradas.sha256_arquivo(p)) for p in a.preservar),
                   *(o for _, o in refseq)]
        preservar += [arquivo for arquivo, _ in refseq]
    _relatar_indice(*indice.construir(minimap2, a.fasta, a.saida, a.partes, a.threads, preservar,
                                      origem_preservados=origens), a.saida)


def _relatar_indice(indices, mascara, partes, automatico, saida, contaminante=False):
    if mascara:
        parte = 100 * mascara["bases_mascaradas"] / mascara["bases_total"] if mascara["bases_total"] else 0
        print(f"Máscara: {mascara['bases_mascaradas']} de {mascara['bases_total']} bases ({parte:.3f}%) trocadas "
              f"por N em {mascara['rodadas']} rodada(s); registrado em {saida}/indices.json")
        if not mascara["bases_mascaradas"]:
            print("AVISO: --preservar não mascarou nenhuma base: nenhuma janela dos genomas a preservar alinhou a esta "
                  "referência, e o índice ficou igual ao feito sem --preservar. Confira se o FASTA de --preservar é o "
                  "dos vírus e fagos que você quer manter.", file=sys.stderr)
        if not mascara["convergiu"]:
            print(f"AVISO: ainda havia alinhamento aos genomas a preservar depois de {mascara['rodadas']} rodadas; "
                  "o índice pode remover parte deles.", file=sys.stderr)
    opcao = "--contaminantes" if mascara or contaminante else "--hospedeiro"
    escolha = " (número de partes escolhido pela memória disponível)" if automatico else ""
    mito = " e a mitocôndria em índice próprio (mito.mmi)" if (Path(saida) / "mito.mmi").is_file() else ""
    print(f"{partes} parte(s){escolha}{mito} em {saida}. Use: genein-builder run ... {opcao} {shlex.quote(str(saida))}")


def opcoes_de_montagem(a):
    """Os argumentos do `run` que o `lote` repassa a cada amostra (para o pipeline e para o comando registrado)."""
    if a.controle_negativo is not None and (_CONTROLE.search(a.controle_negativo) or not a.controle_negativo.strip()):
        raise ErroDeUso("--controle-negativo aceita só texto de uma linha (nome ou pasta), sem quebra de linha nem "
                        "caracteres de controle")
    faixa = referencias.ler_faixa(a.remocao_esperada) if a.remocao_esperada else None
    argv = [*(["--hospedeiro", *a.hospedeiro] if a.hospedeiro else []),
            *(["--contaminantes", *a.contaminantes] if a.contaminantes else []),
            *(["--sem-phix"] if a.sem_phix else []),
            *(["--controle-negativo", a.controle_negativo] if a.controle_negativo else []),
            *(["--remocao-esperada", a.remocao_esperada] if a.remocao_esperada else []),
            "-t", str(a.threads), *(["--ignorar-memoria-montagem"] if a.ignorar_memoria_montagem else [])]
    return dict(argv=argv, hospedeiro=a.hospedeiro, contaminantes=a.contaminantes, threads=a.threads,
                ignorar_memoria_montagem=a.ignorar_memoria_montagem, phix=not a.sem_phix,
                controle_negativo=a.controle_negativo, remocao_esperada=faixa)


def _run(a, comando):
    o = opcoes_de_montagem(a)
    for aviso in amostras.avisos_da_saida(a.saida):
        print(f"AVISO: {aviso}", file=sys.stderr)
    r = pipeline.executar(a.r1, a.r2, a.saida, a.hospedeiro, a.contaminantes, a.threads, a.minimap2, a.megahit, comando,
                          a.ignorar_memoria_montagem, o["phix"], o["controle_negativo"], o["remocao_esperada"])
    for alerta in r.get("alertas", []):
        print(f"AVISO: {alerta}", file=sys.stderr)
    le, co, fr = r["leituras"], r["contigs"], r["fragmentos"]
    restritos = (r.get("contigs_restritos") or {}).get("total", 0)
    if r.get("status") == "sem_registros":
        print(f"AVISO: STATUS sem_registros: {resumo.explicar_sem_registros(le)}", file=sys.stderr)
    print(f"Pronto (STATUS: {r.get('status', 'ok')}): {co['total']} contigs (>= 200 pb), "
          f"{fr['curtos_50_199']} fragmentos curtos (50–199 pb), {restritos} restritos (< 50 pb) e "
          f"{le['pares_nao_montados']} pares não montados de {le['pares_entrada']} pares de entrada. "
          f"Leia {a.saida}/RESUMO.txt")


def _conferir():
    linhas, pronto = ferramentas.conferir_ambiente()
    print("\n".join(linhas))
    return 0 if pronto else 2


def _lote(a):
    pasta, avisos = amostras.caminho_do_usuario(a.pasta)
    for aviso in avisos:
        print(f"AVISO: {aviso}", file=sys.stderr)
    if not a.listar and not a.saida:
        raise ErroDeUso("falta -o: a pasta nova do lote (ou use --listar para só ver as amostras)")
    for aviso in ([] if a.listar else amostras.avisos_da_saida(a.saida)):
        print(f"AVISO: {aviso}", file=sys.stderr)
    busca = lote.planejar(pasta, None if a.listar else a.saida, a.amostras, a.juntar_lanes)
    print("\n".join(lote.descrever(busca, a.juntar_lanes)), flush=True)
    if a.listar:
        return 0
    return lote.executar(busca, a.saida, opcoes_de_montagem(a), a.minimap2, a.megahit)


def _rodar(a, comando):
    if a.threads < 1:
        raise ErroDeUso("-t deve ser >= 1")
    if a.comando == "indice":
        _indice(a)
    elif a.comando == "catalogo":
        _catalogo(a)
    elif a.comando == "lote":
        return _lote(a)
    else:
        _run(a, comando)
    return 0


def _sinal_como_interrupcao(signum, _frame):
    raise KeyboardInterrupt(signal.Signals(signum).name)


_CONTROLE = re.compile(r"[\x00-\x1f\x7f-\x9f]")


def sem_controle(texto):
    """O texto sem sequências de controle de terminal (ESC, quebras, etc.): cada uma vira \\xNN visível. Uma
    quebra de linha simples fica."""
    return _CONTROLE.sub(lambda m: m.group() if m.group() == "\n" else f"\\x{ord(m.group()):02x}", str(texto))


INTERROMPIDO = {
    "run": "a saída ficou incompleta (estado interrompido no manifesto). Use uma pasta nova ao repetir.",
    "lote": "a amostra em curso ficou incompleta e as que não começaram estão no lote.tsv como nao_iniciada. Use "
            "uma pasta nova ao repetir.",
    "indice": "a pasta do índice foi apagada (estava incompleta). Rode de novo.",
    "catalogo": "a pasta do índice e os arquivos baixados foram apagados (estavam incompletos). Rode de novo.",
}


def main(argv=None):
    if sys.platform == "win32":
        print("erro: o Gene-In Builder requer Linux. No Windows, execute pelo WSL2.", file=sys.stderr)
        return 2

    argv = sys.argv[1:] if argv is None else list(argv)
    a = _argumentos().parse_args(argv)
    # SIGTERM (cancelamento de um job) e SIGHUP (terminal fechado) seguem o mesmo caminho do Ctrl+C.
    for sinal in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sinal, _sinal_como_interrupcao)
    try:
        if a.comando == "tela":
            from . import tela   # curses só é carregado quando a tela é pedida
            return tela.abrir()
        if a.comando == "conferir":
            return _conferir()
        return _rodar(a, shlex.join(["genein-builder", *argv]))
    except ErroDeUso as e:
        print(f"erro: {sem_controle(e)}", file=sys.stderr)
        return 2
    except ErroDeExecucao as e:
        print(f"erro: {sem_controle(e)}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        ferramentas.encerrar_ativos()
        print(f"interrompido: os programas externos foram encerrados; {INTERROMPIDO.get(a.comando, '')}",
              file=sys.stderr)
        return 130
    except (OSError, ValueError) as e:
        # Pasta sem permissão, gzip corrompido, JSON ilegível: mensagem curta em vez de traceback.
        ferramentas.encerrar_ativos()
        print(f"erro: {sem_controle(e)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
