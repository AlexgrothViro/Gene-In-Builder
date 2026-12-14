"""Montagem com o MEGAHIT (--min-contig-len 1 fixo) e gravação de contigs e fragmentos.

`--min-count 1` mantém os k-mers vistos uma só vez: em 0,5–2× quase todo k-mer viral é visto uma vez, e o padrão do
MEGAHIT (2) os descarta. `--min-count 1` pode produzir um grafo maior e mais ruidoso.
`--min-contig-len 1` é apenas o comprimento mínimo da saída: emite mais fragmentos
curtos, inclusive espúrios, sem alterar a construção do grafo.

Organização da saída:
  - Todos os registros >= 50 pb (`RESTRITO`) são ordenados do maior para o menor e numerados `contig_1 .. contig_N`.
  - `contigs.fasta` e `contigs.tsv` recebem o subconjunto >= 200 pb (`MIN_CONTIG`), mantendo os mesmos IDs `contig_1 .. contig_M`.
  - `fragmentos/fragmentos.fasta` e `fragmentos/fragmentos.tsv` recebem todos os registros >= 50 pb (`contig_1 .. contig_N`).
  - Registros < 50 pb são numerados `restrito_1 .. restrito_K` e gravados em `fragmentos/fragmentos_restritos.fasta` e `.tsv`
    com `restricao = ESPECIFICIDADE_NAO_VALIDADA`.

Medidas por fragmento: comprimento, faixa de comprimento e `cobertura_kmers`, que é a cobertura que o próprio MEGAHIT
informa (`multi=` no cabeçalho dele). Nada é recontado nas leituras.
"""
import re
import os
import stat
import shutil
from pathlib import Path

from . import ferramentas, memoria, seguranca

MIN_CONTIG = 200      # corte de contigs.fasta (>= 200 pb)
RESTRITO = 50         # corte de fragmentos/fragmentos.fasta (>= 50 pb); abaixo disso vai para fragmentos_restritos.*
MIN_MEGAHIT = 1       # valor fixo de --min-contig-len passado ao MEGAHIT para preservar fragmentos curtos
MANTIDOS_DO_MEGAHIT = ("final.contigs.fa", "log", "options.json")   # o FASTA bruto, o log e as opções do MEGAHIT
MARCA_RESTRICAO = "ESPECIFICIDADE_NAO_VALIDADA"
FAIXAS = ((MIN_CONTIG, ">=200"), (RESTRITO, "50-199"), (31, "31-49"))   # rótulos lidos pelo adaptador do Gene-In
FAIXA_ABAIXO = "<31"
COBERTURA_BAIXA = 2.0   # < 2× de cobertura de k-mers do MEGAHIT: k-mer visto uma só vez, pode ser leitura crua/erro
# `cobertura_baixa` é coluna auxiliar no fim da tabela: o adaptador do Gene-In lê por nome (fragmento, comprimento,
# faixa, restricao) e ignora as demais colunas, então acrescentá-la não muda o contrato.
COLUNAS_FRAGMENTOS = ["fragmento", "comprimento", "cobertura_kmers", "faixa", "cobertura_baixa"]
COLUNAS_RESTRITOS = ["fragmento", "comprimento", "cobertura_kmers", "restricao", "faixa", "cobertura_baixa"]
_COBERTURA = re.compile(r"multi=([0-9.]+)")


def faixa(comprimento):
    for minimo, rotulo in FAIXAS:
        if comprimento >= minimo:
            return rotulo
    return FAIXA_ABAIXO


def cobertura_baixa(cobertura):
    """'sim' quando a cobertura de k-mers do MEGAHIT é < 2× (pode ser leitura crua/erro), senão 'nao'."""
    return "sim" if cobertura < COBERTURA_BAIXA else "nao"


def argumentos():
    return ["--min-count", "1", "--min-contig-len", str(MIN_MEGAHIT)]


def montar(megahit, r1, r2, pasta, log, threads=1):
    """Roda o MEGAHIT em `pasta` (que não pode existir) e devolve o caminho do FASTA de contigs dele.

    Passa `-m` com a memória disponível (`memoria.limite_megahit`): o padrão do MEGAHIT é 90% da memória *total* da
    máquina, que com mais de um job ao mesmo tempo é mais do que existe. O `-m` não é um teto global de RAM de todas as fases.
    """
    megahit, r1, r2, pasta = map(seguranca.caminho_megahit, (megahit, r1, r2, pasta))
    limite = memoria.limite_megahit()
    extra = ["-m", str(limite)] if limite else []
    ferramentas.rodar([megahit, *argumentos(), *extra, "-t", str(threads),
                       "-1", str(r1), "-2", str(r2), "-o", str(pasta)], log)
    return Path(pasta) / "final.contigs.fa"


def limpar_intermediarios(pasta, *, inter_fd=None, saida=None):
    """Remove por dir_fd, sem seguir links na raiz/ancestrais/filhos.

    No pipeline inter_fd é retido desde a criação do diretório privado. Não reabre
    a âncora por um nome controlável no fim da execução. Mesmo UID malicioso não é sandbox.
    """
    p = Path(pasta).absolute()
    if not p.exists() and not p.is_symlink():
        return
    if not shutil.rmtree.avoids_symlink_attacks:
        raise OSError("limpeza segura indisponível nesta plataforma; intermediários preservados")
    if saida is not None and not p.resolve().is_relative_to(Path(saida).resolve()):
        raise OSError("pasta do MEGAHIT fora da saída; limpeza recusada")
    # Valida todos os componentes sem links; não usa este nome como âncora de exclusão.
    with seguranca.diretorio_fd(p) as verificado:
        if inter_fd is None:
            _limpar_fd(verificado)
            return
    if p.name != "megahit":
        raise OSError("nome inesperado na limpeza do MEGAHIT")
    fd = os.open("megahit", seguranca.FLAGS_DIRETORIO, dir_fd=inter_fd)
    try:
        _limpar_fd(fd)
    finally:
        os.close(fd)


def _limpar_fd(fd):
    for nome in os.listdir(fd):
        if nome in MANTIDOS_DO_MEGAHIT:
            continue
        modo = os.stat(nome, dir_fd=fd, follow_symlinks=False).st_mode
        if stat.S_ISDIR(modo):
            shutil.rmtree(nome, dir_fd=fd)
        else:
            os.unlink(nome, dir_fd=fd)


def ler_contigs(fasta):
    """[(sequência, cobertura de k-mers)] do FASTA do MEGAHIT, do maior para o menor (ordem que não depende do número
    de threads, ao contrário dos nomes que o MEGAHIT dá)."""
    contigs, cobertura, partes = [], None, []
    with open(fasta) as fh:
        for linha in fh:
            if linha.startswith(">"):
                if partes:
                    contigs.append(("".join(partes), cobertura))
                m = _COBERTURA.search(linha)
                cobertura, partes = (float(m.group(1)) if m else 0.0), []
            else:
                partes.append(linha.strip())
    if partes:
        contigs.append(("".join(partes), cobertura))
    return sorted(contigs, key=lambda c: (-len(c[0]), c[0]))


def gravar_contigs(contigs, fasta, tsv):
    """Grava o FASTA e a tabela com os nomes contig_1, contig_2, … (do maior para o menor)."""
    with open(fasta, "w") as fa, open(tsv, "w") as tb:
        tb.write("contig\tcomprimento\tcobertura_kmers\n")
        for n, (sequencia, cobertura) in enumerate(contigs, 1):
            fa.write(f">contig_{n} comprimento={len(sequencia)} cobertura_kmers={cobertura:.2f}\n{sequencia}\n")
            tb.write(f"contig_{n}\t{len(sequencia)}\t{cobertura:.2f}\n")


def _gravar_fragmentos(prefixo_caminho, registros, restrito=False):
    """Grava `prefixo.fasta` e `prefixo.tsv` de `[(nome, sequência, cobertura do MEGAHIT)]`."""
    colunas = COLUNAS_RESTRITOS if restrito else COLUNAS_FRAGMENTOS
    with open(f"{prefixo_caminho}.tsv", "w") as tb, open(f"{prefixo_caminho}.fasta", "w") as fa:
        tb.write("\t".join(colunas) + "\n")
        for nome, sequencia, cobertura in registros:
            linha = dict(fragmento=nome, comprimento=len(sequencia), cobertura_kmers=f"{cobertura:.2f}",
                         restricao=MARCA_RESTRICAO, faixa=faixa(len(sequencia)),
                         cobertura_baixa=cobertura_baixa(cobertura))
            tb.write("\t".join(str(linha[c]) for c in colunas) + "\n")
            tags = f"comprimento={len(sequencia)} cobertura_kmers={cobertura:.2f}"
            if restrito:
                tags += f" restricao={MARCA_RESTRICAO}"
            fa.write(f">{nome} {tags}\n{sequencia}\n")


def gravar_produtos_montagem(todos_contigs, saida):
    """Separa `todos_contigs` `[(seq, cob)]` (já ordenados do maior para o menor) em:
      - `saida/contigs.fasta` e `saida/contigs.tsv`: registros >= `MIN_CONTIG` (200 pb), numerados `contig_1 .. contig_M`.
      - `saida/fragmentos/fragmentos.fasta` e `.tsv`: registros >= `RESTRITO` (50 pb), numerados `contig_1 .. contig_N`.
      - `saida/fragmentos/fragmentos_restritos.fasta` e `.tsv`: registros < `RESTRITO`, numerados `restrito_1 .. restrito_K`.
    Devolve `(fragmentos >= 50 pb, contigs >= 200 pb, restritos)`, cada um como `[(seq, cob)]`.
    """
    saida = Path(saida)
    pasta_frag = saida / "fragmentos"
    pasta_frag.mkdir(parents=True, exist_ok=True)

    validados = [(s, c) for s, c in todos_contigs if len(s) >= RESTRITO]
    contigs_200 = [(s, c) for s, c in validados if len(s) >= MIN_CONTIG]
    restritos = [(s, c) for s, c in todos_contigs if len(s) < RESTRITO]

    gravar_contigs(contigs_200, saida / "contigs.fasta", saida / "contigs.tsv")
    _gravar_fragmentos(pasta_frag / "fragmentos", [(f"contig_{i}", s, c) for i, (s, c) in enumerate(validados, 1)])
    _gravar_fragmentos(pasta_frag / "fragmentos_restritos",
                       [(f"restrito_{i}", s, c) for i, (s, c) in enumerate(restritos, 1)], restrito=True)
    return validados, contigs_200, restritos
