"""Separa os pares de leituras que alinham a um alvo (índice do hospedeiro, de contaminantes ou os fragmentos montados).

O minimap2 grava o PAF na ordem das leituras de entrada. O PAF e o FASTQ são cruzados em fluxo, par a par, sem guardar
nomes: a memória não cresce com o número de leituras (nomes repetidos são recusados antes, em `entradas.contar_pares`).
Se o PAF sair de ordem, o filtro para com erro em vez de deixar
passar em silêncio leituras que deviam sair.

Todo mapeamento usa alinhamento em nível de base (`-c` no minimap2) para que `matches` e `blen` reflitam identidade real
base a base, e não apenas escore de encadeamento de minimizers.

No filtro de hospedeiro/contaminantes (`ponta_a_ponta=False`), o par é removido quando:
- critério principal (inclui regiões repetitivas do hospedeiro com `MAPQ = 0`): qualquer leitura cobre pelo menos 70%
  (`(qend - qstart) >= 0.70 * qlen`) com pelo menos 90% de identidade base a base (`matches / blen >= 0.90`); ou
- critério auxiliar por MAPQ (alinhamento único, `mapq >= 20`, cobertura >= 60%, identidade >= 90%), **exceto** quando
  só uma das duas leituras alinha (cobertura < 70%) e a outra não tem nenhum alinhamento no PAF. Esse caso é mantido
  para não remover vírus integrado, junção de profago ou homólogo (EVE) em que só um fragmento da leitura é hospedeiro.
  Cada linha do PAF é atribuída a R1 ou a R2 pelo sufixo /1 ou /2 do QNAME. Quando a entrada Illumina usa o mesmo
  nome nas duas pontas (sem /1 ou /2, comentário `1:N:0` já removido pelo minimap2), o filtro acrescenta esses
  sufixos internamente antes do mapeamento em par, para o PAF distinguir as pontas. Alinhamentos secundários
  (`tp:A:S`) não contam como a outra ponta.

Na separação de leituras não montadas (`ponta_a_ponta=True`), uma linha do PAF só conta como alinhamento quando cobre
pelo menos 98% do comprimento da leitura (`(qend - qstart) >= 0.98 * qlen`) com pelo menos 95% de identidade
(`matches / blen >= 0.95`).
"""
import gzip
import os
import shutil
import signal
import tempfile
import threading
from contextlib import contextmanager
from functools import partial
from pathlib import Path

from . import ferramentas
from .erros import ErroDeExecucao, ErroDeUso
from .fastq import abrir, nome_par, pares, registros

PRESET = "sr"
FRACAO_MINIMA_HOSPEDEIRO = 0.70
IDENTIDADE_MINIMA_HOSPEDEIRO = 0.90
MAPQ_AUXILIAR_HOSPEDEIRO = 20
FRACAO_AUXILIAR_HOSPEDEIRO = 0.60
IDENTIDADE_AUXILIAR_HOSPEDEIRO = 0.90
FRACAO_PONTA_A_PONTA = 0.98
IDENTIDADE_PONTA_A_PONTA = 0.95


def _tipo_alinhamento(colunas):
    """Tipo do alinhamento no PAF: 'P' (primário, ou tag ausente), 'S' (secundário/suplementar)."""
    for t in colunas[12:]:
        if t.startswith("tp:A:"):
            return t[5:6]
    return "P"


def _campos_paf(linha):
    """Dicionário da linha PAF ou None se for inválida."""
    c = linha.split("\t")
    if len(c) < 12:
        return None
    try:
        qlen, qstart, qend = int(c[1]), int(c[2]), int(c[3])
        matches, blen, mapq = int(c[9]), int(c[10]), int(c[11])
    except ValueError:
        return None
    if qlen <= 0 or blen <= 0:
        return None
    return dict(qname=c[0], qlen=qlen, qstart=qstart, qend=qend, cobertura=(qend - qstart) / qlen, identidade=matches / blen, mapq=mapq,
                tipo=_tipo_alinhamento(c))


def _mate(qname):
    """'1' ou '2' se o nome tiver sufixo /1 ou /2; '?' quando as duas pontas compartilham o mesmo QNAME (Illumina)."""
    n = qname.split()[0]
    if n.endswith("/1"):
        return "1"
    if n.endswith("/2"):
        return "2"
    return "?"


def cabecalho_com_mate(linha, sufixo):
    """Acrescenta /1 ou /2 ao identificador do cabeçalho FASTQ se ainda não tiver esse sufixo."""
    if not linha.startswith("@"):
        return linha
    fim = "\n" if linha.endswith("\n") else ""
    corpo = linha[1:].rstrip("\r\n")
    partes = corpo.split(None, 1)
    ident = partes[0]
    if not ident.endswith(("/1", "/2")):
        ident += sufixo
    comentario = f" {partes[1]}" if len(partes) > 1 else ""
    return f"@{ident}{comentario}{fim}"


def _alimentar_fastq(origem, sufixo, destino):
    """Copia o FASTQ para `destino` (FIFO ou arquivo), com /1 ou /2 no identificador. Devolve o número de leituras."""
    n = 0
    try:
        with abrir(origem) as fh, open(destino, "w") as out:
            for rec in registros(fh, str(origem)):
                rec = list(rec)
                rec[0] = cabecalho_com_mate(rec[0], sufixo)
                out.write("".join(rec))
                n += 1
        return n
    except BrokenPipeError:
        return n


def _correr_alimentacao(origem, sufixo, destino, estado, chave):
    """Alimenta um FASTQ e guarda a contagem ou a exceção em `estado` (para a thread não engolir o erro)."""
    try:
        estado[chave] = _alimentar_fastq(origem, sufixo, destino)
    except Exception as e:
        estado["erros"].append(e)


def conferir_alimentacao(estado, pares=None):
    """Erro se a cópia para o minimap2 falhou ou não enviou o mesmo número de leituras que o filtro leu."""
    if estado["erros"]:
        e = estado["erros"][0]
        if isinstance(e, (ErroDeExecucao, ErroDeUso)):
            raise e
        raise ErroDeExecucao(
            f"falha ao enviar as leituras ao minimap2: {e}. "
            "O FASTQ pode estar truncado ou corrompido; nada foi aceito.") from e
    if pares is not None and (estado.get("n1") != pares or estado.get("n2") != pares):
        raise ErroDeExecucao(
            f"o envio das leituras ao minimap2 parou antes do fim "
            f"(R1 {estado.get('n1', 0)}, R2 {estado.get('n2', 0)}, pares lidos {pares}). "
            "O FASTQ pode estar truncado ou corrompido; nada foi aceito.")


@contextmanager
def consultas_com_mate(r1, r2, pasta):
    """Caminhos de consulta para o minimap2, com /1 e /2 nos cabeçalhos.

    A pasta temporária fica em `pasta` (a saída da execução), não no /tmp do sistema, para entrar no portão de disco.
    Com FIFO, quase não ocupa espaço; sem FIFO, grava R1 e R2 descomprimidos nessa pasta (já previstos no portão).
    """
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="genein-mate-", dir=pasta))
    f1, f2 = tmp / "1.fq", tmp / "2.fq"
    threads = []
    usar_fifo = False
    estado = {"n1": 0, "n2": 0, "erros": []}
    try:
        try:
            os.mkfifo(f1)
            os.mkfifo(f2)
            usar_fifo = True
        except OSError:
            usar_fifo = False
        if usar_fifo:
            t1 = threading.Thread(target=_correr_alimentacao, args=(r1, "/1", f1, estado, "n1"), daemon=True)
            t2 = threading.Thread(target=_correr_alimentacao, args=(r2, "/2", f2, estado, "n2"), daemon=True)
            t1.start()
            t2.start()
            threads = [t1, t2]
            yield [str(f1), str(f2)], estado
        else:
            estado["n1"] = _alimentar_fastq(r1, "/1", f1)
            estado["n2"] = _alimentar_fastq(r2, "/2", f2)
            yield [str(f1), str(f2)], estado
    finally:
        if usar_fifo:
            for f in (f1, f2):
                try:
                    fd = os.open(f, os.O_RDONLY | os.O_NONBLOCK)
                    os.close(fd)
                except OSError:
                    pass
        for t in threads:
            t.join(timeout=120)
            if t.is_alive():
                estado["erros"].append(TimeoutError("tempo esgotado ao enviar as leituras ao minimap2"))
        shutil.rmtree(tmp, ignore_errors=True)
    conferir_alimentacao(estado)


def _por_mate(campos):
    """Agrupa as linhas PAF por ponta (R1/R2).

    Com sufixo /1 ou /2, o agrupamento é direto. Sem sufixo (mesmo QNAME Illumina, se o
    remapeamento interno não tiver corrido), cada alinhamento primário (`tp:A:P` ou tag
    ausente) é uma ponta; linhas `tp:A:S` não abrem uma ponta nova — ficam na única
    primária, se houver só uma.
    """
    por = {}
    for c in campos:
        por.setdefault(_mate(c["qname"]), []).append(c)
    if list(por) != ["?"]:
        return por
    primarios = [c for c in campos if c["tipo"] != "S"]
    if len(primarios) <= 1:
        return {"1": list(campos)}
    por = {}
    for i, c in enumerate(primarios, start=1):
        por[str(i)] = [c]
    return por


def alinhamento_principal(campos):
    """Critério principal: cobertura >= 70% e identidade >= 90%, qualquer MAPQ."""
    return campos["cobertura"] >= FRACAO_MINIMA_HOSPEDEIRO and campos["identidade"] >= IDENTIDADE_MINIMA_HOSPEDEIRO


def alinhamento_auxiliar(campos):
    """Critério auxiliar por leitura: MAPQ >= 20, cobertura >= 60% e identidade >= 90%."""
    return (
        campos["mapq"] >= MAPQ_AUXILIAR_HOSPEDEIRO
        and campos["cobertura"] >= FRACAO_AUXILIAR_HOSPEDEIRO
        and campos["identidade"] >= IDENTIDADE_AUXILIAR_HOSPEDEIRO
    )


def par_alinha_ao_hospedeiro(linhas):
    """True se o par deve ser removido, olhando todas as linhas PAF daquele par.

    O critério principal em qualquer leitura remove o par. O auxiliar só remove quando não é o caso
    'uma leitura com alinhamento parcial (cobertura < 70%) e a outra sem nenhum alinhamento'.
    """
    campos = [c for c in (_campos_paf(l) for l in linhas) if c]
    if not campos:
        return False
    if any(alinhamento_principal(c) for c in campos):
        return True
    por_mate = _por_mate(campos)
    passou_aux = [m for m, xs in por_mate.items() if any(alinhamento_auxiliar(c) for c in xs)]
    if not passou_aux:
        return False
    # Só uma ponta aparece no PAF e ela só passa no auxiliar: mantém o par.
    if len(passou_aux) == 1 and len(por_mate) == 1:
        return False
    return True


def alinhamento_ponta_a_ponta(linha):
    """True se a linha PAF cobre >= 98% da leitura com >= 95% de identidade."""
    campos = _campos_paf(linha)
    return bool(campos) and (campos["qend"] - campos["qstart"] >= FRACAO_PONTA_A_PONTA * campos["qlen"]
                             and campos["identidade"] >= IDENTIDADE_PONTA_A_PONTA)


def pares_alinhados(linhas_paf, ponta_a_ponta=False):
    """Nome do par de cada grupo de linhas do PAF que passa no critério, na ordem, sem repetir seguidos.

    No filtro de hospedeiro as linhas de um mesmo par vêm juntas (minimap2 -x sr com R1 e R2). A decisão usa
    `par_alinha_ao_hospedeiro` (critério principal ou auxiliar com a exceção da ponta única parcial).
    """
    if ponta_a_ponta:
        ultimo = None
        for linha in linhas_paf:
            if not linha.strip() or not alinhamento_ponta_a_ponta(linha):
                continue
            nome = nome_par(linha.split("\t", 1)[0])
            if nome != ultimo:
                yield nome
                ultimo = nome
        return
    ultimo, buffer = None, []
    for linha in linhas_paf:
        if not linha.strip():
            continue
        nome = nome_par(linha.split("\t", 1)[0])
        if ultimo is not None and nome != ultimo:
            if par_alinha_ao_hospedeiro(buffer):
                yield ultimo
            buffer = []
        buffer.append(linha)
        ultimo = nome
    if ultimo is not None and par_alinha_ao_hospedeiro(buffer):
        yield ultimo


def separar(r1, r2, pafs, saida1, saida2, exigir=any, ponta_a_ponta=False, bases=None):
    """Grava em saida1/saida2 os pares que ficam e devolve (pares de entrada, pares removidos).

    `pafs`: um iterável de linhas de PAF por mapeamento, cada um na ordem das leituras. Um par é removido quando está
    em algum dos PAFs (`exigir=any`) ou em todos (`exigir=all`). O cruzamento é pelo nome do par e supõe nomes
    únicos, já conferidos por `entradas.contar_pares` antes de criar a saída: aqui nenhum nome é guardado.

    `bases`: dicionário opcional que recebe a contagem **exata** de bases que entraram (`entrada`) e que ficaram
    (`mantidas`). Sai de graça: esta função já percorre toda leitura. O resumo usa isso para dizer o volume que vai
    para o classificador sem uma passagem a mais pelos arquivos.
    """
    fluxos = [pares_alinhados(paf, ponta_a_ponta=ponta_a_ponta) for paf in pafs]
    proximos = [next(f, None) for f in fluxos]
    entrada = removidos = 0
    contagem = dict(entrada=0, mantidas=0)      # bases, na mesma passagem
    for nome, x, y in pares(r1, r2):
        presente = [p == nome for p in proximos]
        for i, achou in enumerate(presente):
            if achou:
                proximos[i] = next(fluxos[i], None)
        entrada += 1
        n_bases = len(x[1].rstrip("\r\n")) + len(y[1].rstrip("\r\n"))
        contagem["entrada"] += n_bases
        if presente and exigir(presente):
            removidos += 1
        else:
            saida1.write("".join(x))
            saida2.write("".join(y))
            contagem["mantidas"] += n_bases
    if bases is not None:
        for chave, n in contagem.items():
            bases[chave] = bases.get(chave, 0) + n
    sobra = [p for p in proximos if p is not None]
    if sobra:
        raise ErroDeExecucao(f"o PAF do minimap2 não segue a ordem das leituras (sobrou '{sobra[0]}'); nada foi aceito")
    return entrada, removidos


def comando_mapear(minimap2, alvo, leituras, threads):
    """minimap2 com alinhamento base a base (`-c`): sem ele, `matches`/`blen` do PAF não medem identidade."""
    return [minimap2, "-x", PRESET, "-c", "-t", str(threads), str(alvo), *map(str, leituras)]


def _mapear_e_separar(comandos, *, r1, r2, parciais, log, exigir, ponta_a_ponta, bases):
    """Inicia os mapeamentos de `comandos`, cruza os PAFs com R1/R2 e grava os pares que ficam em `parciais` (.gz).
    Devolve (pares de entrada, pares removidos)."""
    processos = [ferramentas.iniciar(c, log) for c in comandos]
    erro_leitura = None
    try:
        with gzip.open(parciais[0], "wt", compresslevel=1) as s1, gzip.open(parciais[1], "wt", compresslevel=1) as s2:
            contagem = separar(r1, r2, [p.stdout for p in processos], s1, s2,
                               exigir=exigir, ponta_a_ponta=ponta_a_ponta, bases=bases)
    except Exception as e:
        erro_leitura = e      # pode ser efeito de o minimap2 ter caído; a causa-raiz vem primeiro
    finally:
        for p in processos:
            p.stdout.close()
            ferramentas.esperar(p)
    # O erro de execução da ferramenta (código de saída) vem antes do erro de leitura do PAF: um minimap2 que caiu
    # explica um PAF truncado ou fora de ordem, e esconder isso atrás de "o PAF não segue a ordem" despista. Só
    # depois de confirmar que a ferramenta terminou bem é que o erro de leitura, se houver, é repassado.
    # A exceção é o SIGPIPE depois de um erro de leitura: foi este programa que fechou o pipe ao parar de ler, e a
    # causa é o erro de leitura (FASTQ fora de par, por exemplo), não "minimap2 terminou com código -13".
    for comando, p in zip(comandos, processos):
        if erro_leitura is not None and p.returncode == -signal.SIGPIPE:
            continue
        ferramentas.conferir(comando, p.returncode, log)
    if erro_leitura is not None:
        raise erro_leitura
    return contagem


def remover(minimap2, alvo, r1, r2, destino1, destino2, log, threads=1, as_duas_leituras=False, ponta_a_ponta=False,
            bases=None):
    """Mapeia os pares em `alvo` (.mmi ou FASTA) com alinhamento base a base (`-c`) e grava em destino1/destino2 (.fq.gz) os que ficam.

    Padrão: o par sai quando qualquer das duas leituras alinha (R1 e R2 mapeados juntos, como par). Com
    `as_duas_leituras`, R1 e R2 são mapeados em separado e o par só sai quando as duas alinham. Com `ponta_a_ponta`,
    só contam alinhamentos que cobrem >= 98% da leitura com >= 95% de identidade. No filtro de hospedeiro/contaminantes
    (`ponta_a_ponta=False`), o par sai pelo critério principal (cobertura >= 70% e identidade >= 90%, qualquer MAPQ)
    ou pelo auxiliar (MAPQ >= 20, cobertura >= 60%, identidade >= 90%), salvo quando só uma leitura alinha
    parcialmente e a outra não alinha — nesse caso o par é mantido. No mapeamento em par, os cabeçalhos recebem
    /1 e /2 internamente quando ainda não os têm, para o PAF distinguir as pontas Illumina de mesmo nome.
    Essa cópia fica na pasta de `destino1` (não no /tmp do sistema). Se a cópia falha ou não envia o mesmo
    número de leituras que o filtro lê, a execução para com erro (um FASTQ truncado não pode passar como
    "não é hospedeiro"). `alvo=None` não mapeia nada e mantém todos os pares. Devolve (pares de entrada, pares removidos).
    """
    parciais = [f"{d}.parcial" for d in (destino1, destino2)]
    rodar = partial(_mapear_e_separar, r1=r1, r2=r2, parciais=parciais, log=log,
                    exigir=all if as_duas_leituras else any, ponta_a_ponta=ponta_a_ponta, bases=bases)
    if alvo is None:
        contagem = rodar([])
    elif as_duas_leituras:
        contagem = rodar([comando_mapear(minimap2, alvo, [r], threads) for r in (r1, r2)])
    else:
        with consultas_com_mate(r1, r2, Path(destino1).parent) as (consultas, alimentacao):
            contagem = rodar([comando_mapear(minimap2, alvo, consultas, threads)])
        conferir_alimentacao(alimentacao, pares=contagem[0])
    for parcial, destino in zip(parciais, (destino1, destino2)):
        os.replace(parcial, destino)
    return contagem
