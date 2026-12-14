"""Portão de memória: avisa **antes** de começar a etapa quando ela não vai caber, e limita o MEGAHIT ao que há livre.

Por que existe: o programa foi medido em amostras com hospedeiro
dominante, em que sobram ~0,3% dos pares depois do filtro. Com fundo bacteriano sobra a maior parte da entrada, e o
**MEGAHIT** sai da faixa medida: sem `-m` ele usa o padrão `-m 0.9` — 90% da memória *total* da máquina, não da livre;
com dois jobs numa máquina de 21 GB isso são 18,9 GB cada. Aqui o `-m` passa a ser calculado da memória **disponível**.

A estimativa da montagem é `folga × (sobrecarga + bytes_por_base × bases)`. Os coeficientes foram ajustados aos
picos de RSS do MEGAHIT 1.2.9 com os mesmos argumentos do Builder (fundo simulado); a folga cobre os pontos medidos.
Também validado num ponto em leituras reais de fezes de suíno (SRR17241648, 1M de pares, sem índice): o pico ficou
abaixo da previsão (medidas no corpo do commit). Não é teto: fundo real muito diverso pode crescer mais rápido.
O contorno `--ignorar-memoria-montagem` só vale para essa estimativa, não para o mínimo operacional do MEGAHIT.

O filtro tem portão próprio (`conferir_filtro`): recusa o índice que sozinho não cabe na memória disponível e avisa
quando a estimativa do pico do minimap2 passa do disponível.

Picos observados: `ru_maxrss` é o maior RSS de **um** processo. O do próprio programa vem de `pico_programa`; o de
cada programa externo (minimap2, MEGAHIT) é guardado em separado por `ferramentas.esperar`. São processos e momentos
diferentes: os números não se somam, e dois minimap2 rodando ao mesmo tempo (separação dos pares não montados) ocupam
juntos mais do que o pico de um. No Linux o `ru_maxrss` de um filho herda, no fork, o RSS que o próprio programa
tinha ao iniciá-lo: o número do processo externo nunca fica abaixo disso.
"""
import resource
from pathlib import Path

from .erros import ErroDeUso
from .fastq import abrir

MEMINFO = Path("/proc/meminfo")
CGROUP_PROPRIO = Path("/proc/self/cgroup")
CGROUP_RAIZ = Path("/sys/fs/cgroup")
FRACAO_PARA_MEGAHIT = 0.8      # do que está disponível; o resto fica para o resto do processo e para o sistema
MINIMO_MEGAHIT = 1_000_000_000  # piso do `-m`: abaixo disso o MEGAHIT falha com mensagem obscura em vez de adaptar
LEITURAS_AMOSTRADAS = 1000     # para o comprimento médio de leitura; leitura limitada, não passa pelo arquivo todo

# Modelo calibrado: folga × (sobrecarga + bytes_por_base × bases).
# A reta passa pelos picos de 100k e 3M pares (envoltória dos quatro pontos medidos; ver o corpo do commit).
SOBRECARGA_MONTAGEM = 147_000_000          # bytes (~147 MB), arredondado para cima
BYTES_POR_BASE_MONTAGEM = 2.72
MARGEM_MONTAGEM = 1.25

# Filtro: o minimap2 carrega o índice inteiro. Envoltória de seis medidas de pico de RSS (12/11/2026, `-t 6`, índices
# de 2,3 a 7,7 GB): pico <= 1,4 × tamanho do .mmi + 2 GB. Poucas medidas, uma máquina: serve de aviso, não de teto.
FATOR_INDICE_FILTRO = 1.4
SOBRECARGA_FILTRO = 2_000_000_000

# Construção do índice (`minimap2 -x sr -d`): pico de RSS medido em genomas aleatórios de 25, 50, 100, 200 e 400 Mb
# (02/12/2026, minimap2 2.28, `-t 2`) entre 6,6 e 8,4 bytes por base (2,76 GB para 400 Mb). Sequência aleatória tem
# mais minimizadores distintos que um genoma real, então a envoltória abaixo tende a sobrar. Uma máquina, cinco medidas.
BYTES_POR_BASE_INDICE = 7.0
SOBRECARGA_INDICE = 200_000_000

O_QUE_FAZER = (
    "O que fazer: (1) reduza o fundo que sobra do filtro — num fundo bacteriano, passe um índice de bactérias "
    "mascarado contra genomas virais e de fago em --contaminantes (crie com `genein-builder indice --preservar`); "
    "(2) ou rode numa máquina com mais memória livre (feche os outros jobs); "
    "(3) ou enriqueça a amostra (VLP/ultrafiltração) antes de sequenciar."
)


def _meminfo_disponivel():
    try:
        for linha in MEMINFO.read_text().splitlines():
            if linha.startswith("MemAvailable:"):
                return int(linha.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        return None
    return None


def _arquivo_cgroup(nome):
    """Arquivo do cgroup v2 deste processo (`/sys/fs/cgroup/<grupo>/<nome>`), ou None."""
    try:
        for linha in CGROUP_PROPRIO.read_text().splitlines():
            if linha.startswith("0::"):
                caminho = CGROUP_RAIZ / linha[3:].lstrip("/") / nome
                return caminho if caminho.is_file() else None
    except OSError:
        return None
    return None


def _cgroup_livre():
    """O que ainda cabe no limite de memória do cgroup (contêiner, systemd-run, WSL com limite): `memory.max`
    menos `memory.current`. None sem limite (`max`) ou sem cgroup v2."""
    limite, atual = _arquivo_cgroup("memory.max"), _arquivo_cgroup("memory.current")
    try:
        texto = limite.read_text().strip() if limite else "max"
        if texto == "max":
            return None
        uso = int(atual.read_text().strip()) if atual else 0
        return max(0, int(texto) - uso)
    except (OSError, ValueError):
        return None


def disponivel():
    """Memória disponível em bytes: o menor entre `MemAvailable` do /proc/meminfo e o que ainda cabe no limite
    do cgroup. Sem o cgroup, o portão via 11 GB livres numa máquina com `memory.max` de 300 MB e o minimap2 era
    morto pelo kernel. None quando não há como saber."""
    valores = [v for v in (_meminfo_disponivel(), _cgroup_livre()) if v is not None]
    return min(valores) if valores else None


COMO_IGNORAR = (
    "(4) ou repita com --ignorar-memoria-montagem: a estimativa da montagem é um modelo calibrado "
    "(sobrecarga fixa + bytes por base, com folga), calibrado principalmente com simulação, e pode errar para os dois "
    "lados; o mínimo operacional continua sendo exigido e o -m não limita todas as etapas; o MEGAHIT pode falhar sozinho."
)


def gb(bytes_):
    """Tamanho legível: GB a partir de 1 GB, senão MB."""
    valor, unidade = (bytes_ / 1e9, "GB") if bytes_ >= 1e9 else (bytes_ / 1e6, "MB")
    return f"{valor:.1f} {unidade}".replace(".", ",")


def limite_megahit(livre=None):
    """Bytes para o `-m` do MEGAHIT: uma fração do que está disponível, nunca abaixo de `MINIMO_MEGAHIT`.

    None quando não há como saber, e aí o MEGAHIT fica com o padrão dele.
    """
    livre = disponivel() if livre is None else livre
    if livre is None:
        return None
    limite = int(livre * FRACAO_PARA_MEGAHIT)
    if limite < MINIMO_MEGAHIT:
        raise ErroDeUso(f"o mínimo operacional do MEGAHIT é {gb(MINIMO_MEGAHIT)} e só há {gb(livre)} "
                        "disponíveis (20% ficam reservados). Feche outros jobs ou use máquina com mais RAM; "
                        "--ignorar-memoria-montagem não contorna este mínimo.")
    return limite


def comprimento_medio(fastq, amostradas=LEITURAS_AMOSTRADAS):
    """Comprimento médio das primeiras `amostradas` leituras de um FASTQ; 0 se não houver nenhuma."""
    total = n = 0
    with abrir(fastq) as fh:
        for i, linha in enumerate(fh):
            if i >= 4 * amostradas:
                break
            if i % 4 == 1 and linha.strip():          # linhas em branco no fim do arquivo não são leitura
                total += len(linha.strip())
                n += 1
    return total / n if n else 0


def bases_estimadas(fastq, pares):
    """Estimativa das bases que entram na montagem: pares × 2 × comprimento médio amostrado. É estimativa, não contagem."""
    return int(2 * pares * comprimento_medio(fastq))


def conferir(necessario, etapa, livre=None):
    """Erro de uso quando `necessario` não cabe no que está disponível. Não faz nada quando não há como saber."""
    livre = disponivel() if livre is None else livre
    if livre is None or necessario <= livre:
        return
    raise ErroDeUso(f"{etapa} precisa de cerca de {gb(necessario)} e só há {gb(livre)} de memória disponível. "
                    f"{O_QUE_FAZER}")


def bytes_filtro(tamanho_indice):
    """Memória prevista para o minimap2 com um índice de `tamanho_indice` bytes (envoltória de poucas medidas)."""
    return int(FATOR_INDICE_FILTRO * tamanho_indice + SOBRECARGA_FILTRO)


def conferir_filtro(indices, livre=None):
    """Portão de memória do filtro, antes de criar a saída, pelo maior índice da cascata (um é carregado por vez).

    Recusa quando o arquivo do índice sozinho já é maior que a memória disponível: o minimap2 o carrega inteiro, então
    não cabe. Quando só a estimativa (`bytes_filtro`) passa do disponível, o estado é 'aviso' e a execução segue: a
    estimativa vem de poucas medidas. Devolve o que o portão viu (`estado`: 'passou', 'aviso', 'sem_medida' ou
    'nao_aplicado').
    """
    if not indices:
        return dict(estado="nao_aplicado", motivo="sem filtro")
    tamanho, maior = max((Path(i).stat().st_size, str(i)) for i in indices)
    livre = disponivel() if livre is None else livre
    portao = dict(estado="passou", indice=maior, indice_bytes=tamanho, estimado_bytes=bytes_filtro(tamanho),
                  disponivel_bytes=livre)
    if livre is None:
        portao["estado"] = "sem_medida"
    elif tamanho > livre:
        raise ErroDeUso(f"o índice {maior} tem {gb(tamanho)} e o minimap2 o carrega inteiro na memória, mas só há "
                        f"{gb(livre)} disponíveis. O que fazer: recrie o índice em partes menores "
                        "(`genein-builder indice --partes N`), ou feche outros jobs, ou use máquina com mais memória.")
    elif portao["estimado_bytes"] > livre:
        portao["estado"] = "aviso"
    return portao


def bytes_indice(bases):
    """Memória prevista para o `minimap2 -d` de uma parte com `bases` bases."""
    return int(SOBRECARGA_INDICE + BYTES_POR_BASE_INDICE * max(0, int(bases)))


def bytes_montagem(bases):
    """Memória prevista para o MEGAHIT com `bases` de entrada: folga × (sobrecarga + bytes por base × bases)."""
    bases = max(0, int(bases))
    return int((SOBRECARGA_MONTAGEM + BYTES_POR_BASE_MONTAGEM * bases) * MARGEM_MONTAGEM)


def conferir_montagem(fastq, pares, livre=None, ignorar=False):
    """Portão antes da montagem, a partir do volume que sobrou do filtro.

    Devolve o que o portão viu: `estado` ('passou', 'sem_medida' quando não há como saber a memória disponível, ou
    'recusa_ignorada'), `estimado_bytes` e `disponivel_bytes`. Com `ignorar`, a recusa vira registro em vez de erro.
    """
    bases = bases_estimadas(fastq, pares)
    livre = disponivel() if livre is None else livre
    portao = dict(estado="passou" if livre is not None else "sem_medida", estimado_bytes=bytes_montagem(bases),
                  disponivel_bytes=livre)
    try:
        conferir(portao["estimado_bytes"],
                 f"a montagem de {pares} pares que sobraram do filtro (cerca de {bases / 1e9:.2f} Gpb)".replace(".", ","),
                 livre)
    except ErroDeUso as e:
        if not ignorar:
            raise ErroDeUso(f"{e} {COMO_IGNORAR}") from None
        portao["estado"] = "recusa_ignorada"
    return portao


def pico_programa():
    """Pico de memória do próprio programa, em kB (`ru_maxrss` no Linux)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
