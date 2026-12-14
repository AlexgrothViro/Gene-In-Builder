"""Disco da pasta de saída: portão antes de criar qualquer arquivo e acompanhamento do tamanho durante a execução.

A previsão é uma **estimativa conservadora e PROVISÓRIA**, não uma garantia: supõe que o filtro não remove nada (antes
de rodar não há como saber quanto ele remove) e usa constantes que **não foram calibradas** em amostras grandes.

    descomprimido = tamanho de R1 + R2 (em .gz, tamanho × razão de compressão medida no começo do arquivo)
    bases         = descomprimido × BASES_POR_BYTE_FASTQ
    gz_nivel_1    = descomprimido × FRACAO_GZIP_NIVEL_1          (um par de FASTQ regravado pelo programa)
    previsto      = gz_nivel_1 × (1 se há filtro, para filtradas_R1/R2)
                  + gz_nivel_1                                    (nao_montadas_R1/R2, se nenhum par for montado)
                  + descomprimido, se há filtro                   (cópias R1/R2 do mapeamento em par, se não houver FIFO)
                  + bases × BYTES_MEGAHIT_POR_BASE                (pico da pasta do MEGAHIT)
                  + bases × BYTES_PRODUTOS_POR_BASE               (contigs, fragmentos e tabelas)
                  + FOLGA                                         (logs e arquivos pequenos)

Antes de a saída existir, a conferência dos pares (`entradas.contar_pares`) grava `BYTES_ASSINATURA` por par numa
pasta temporária no mesmo disco e a apaga ao terminar. Esse temporário não se soma à saída (some antes de ela ser
criada) e já cabe na previsão: o menor registro FASTQ válido tem 9 bytes ("@a", uma base, "+", uma qualidade e 4
quebras de linha), então as assinaturas ocupam no máximo `BYTES_ASSINATURA / 9` do tamanho descomprimido de R1, e a
previsão é sempre várias vezes o tamanho descomprimido de R1 + R2 (há um teste que confere isso com as constantes).
Em `.gz` o tamanho descomprimido é estimado pelo começo do arquivo; a folga cobre o erro dessa estimativa, sem
medida em escala.

`BYTES_MEGAHIT_POR_BASE` vem de **uma** execução real pequena (11/11/2026: 10.000 pares de 2 × 150 pb de fezes de
suíno, SRR17241648, sem filtro, quase sem sobreposição entre leituras): no fim da montagem a pasta do MEGAHIT tinha
cerca de 7,4 bytes por base de entrada. O valor usado dá ~1,6× de folga sobre isso. O pico dos temporários do MEGAHIT
dentro da montagem não foi medido, e nada foi medido em amostra grande.

Índice (`indice` e `catalogo`): `previsto_indice` conta o que a construção grava, a cópia do FASTA em partes (com mais
de uma parte) e o `.mmi`, a `BYTES_INDICE_POR_BASE`. Esse valor vem de **uma** medida (revisão de QA de 12/2026): o índice da galinha
(GRCg7b, ~1,05 Gb) ficou com 3,26 GB, ~3,1 bytes por base; o pico da pasta foi 4,59 GB. Não é teto.

O acompanhamento soma os blocos alocados da pasta de saída (como o `du`) a cada `INTERVALO_AMOSTRAGEM` segundos e no
fim de cada etapa. O maior valor visto é um **pico amostrado**: entre duas amostras o disco pode ter passado disso.
"""
import os
import shutil
import threading
import zlib
from pathlib import Path

from . import fastq
from .erros import ErroDeUso
from .memoria import gb

AMOSTRA_GZIP = 1_000_000         # bytes comprimidos lidos do começo de cada .gz para medir a razão de compressão
RAZAO_GZIP_SEM_AMOSTRA = 6       # usada só se a amostra não puder ser descomprimida
BASES_POR_BYTE_FASTQ = 0.5       # sequência e qualidade têm o mesmo comprimento; o cabeçalho fica de folga
FRACAO_GZIP_NIVEL_1 = 0.35       # PROVISÓRIO: tamanho de um FASTQ em gzip nível 1 sobre o descomprimido
BYTES_MEGAHIT_POR_BASE = 12      # PROVISÓRIO: pico em disco da pasta do MEGAHIT por base de entrada (ver acima)
BYTES_PRODUTOS_POR_BASE = 3      # contigs.fasta + fragmentos.fasta + tabelas, se tudo virasse fragmento
FOLGA = 50_000_000
BYTES_ASSINATURA = 8             # por par, no temporário da conferência dos pares (apagado antes de criar a saída)
INTERVALO_AMOSTRAGEM = 5.0       # segundos entre duas amostras do tamanho da pasta de saída
BYTES_INDICE_POR_BASE = 3.5      # PROVISÓRIO: .mmi do preset sr por base (galinha: ~3,1; ver acima)
FOLGA_INDICE = 1.2
_LOTE = 1 << 20


def razao_gzip(bloco):
    """Bytes descomprimidos por byte comprimido no começo de um .gz (aceita vários membros, como o bgzip)."""
    saida, resto = 0, bloco
    try:
        while resto:
            d = zlib.decompressobj(31)
            while resto and not d.eof:
                saida += len(d.decompress(resto, _LOTE))
                resto = d.unconsumed_tail
            resto = d.unused_data if d.eof else b""
    except zlib.error:
        return RAZAO_GZIP_SEM_AMOSTRA
    return saida / len(bloco) if bloco and saida else RAZAO_GZIP_SEM_AMOSTRA


def bytes_descomprimidos(caminho):
    """Tamanho do FASTQ descomprimido: exato se não é .gz; em .gz, estimado pela razão do começo do arquivo."""
    tamanho_em_disco = Path(caminho).stat().st_size
    if not fastq.comprimido(caminho):
        return tamanho_em_disco
    with open(caminho, "rb") as fh:
        return int(tamanho_em_disco * max(1.0, razao_gzip(fh.read(AMOSTRA_GZIP))))


def pasta_existente(saida):
    """A primeira pasta que já existe no caminho de `saida` (a saída ainda não foi criada)."""
    p = Path(saida).resolve()
    while not p.exists():
        p = p.parent
    return p


def fifo_disponivel(saida):
    """True se dá para criar um FIFO onde a saída vai ficar: aí o filtro envia R1/R2 ao minimap2 por pipe, sem
    gravar as cópias descomprimidas. Testa na primeira pasta que já existe no caminho (a saída ainda não existe)."""
    alvo = pasta_existente(saida) / f".genein-fifo-teste-{os.getpid()}"
    try:
        os.mkfifo(alvo)
    except OSError:
        return False
    finally:
        try:
            os.unlink(alvo)
        except OSError:
            pass
    return True


def previsto(r1, r2, com_filtro, com_fifo=True):
    """Bytes que a pasta de saída pode chegar a ocupar. Estimativa provisória (ver o começo do módulo).

    As cópias descomprimidas de R1/R2 do mapeamento em par só entram na previsão quando **não** há FIFO: com FIFO o
    filtro envia as leituras por pipe e quase não ocupa disco. Contá-las sempre recusava à toa num disco apertado.
    """
    descomprimido = bytes_descomprimidos(r1) + bytes_descomprimidos(r2)
    bases = descomprimido * BASES_POR_BYTE_FASTQ
    gz_nivel_1 = descomprimido * FRACAO_GZIP_NIVEL_1
    copias_mate = descomprimido if (com_filtro and not com_fifo) else 0
    return int(gz_nivel_1 * (2 if com_filtro else 1) + copias_mate
               + bases * (BYTES_MEGAHIT_POR_BASE + BYTES_PRODUTOS_POR_BASE) + FOLGA)


def livre(saida):
    """Bytes livres no disco onde `saida` vai ficar (olha a primeira pasta que já existe no caminho)."""
    return shutil.disk_usage(pasta_existente(saida)).free


def conferir(r1, r2, saida, com_filtro):
    """Erro de uso, antes de criar a saída, se a previsão não cabe no disco. Devolve (previsto, livre) em bytes."""
    necessario, ha = previsto(r1, r2, com_filtro, com_fifo=fifo_disponivel(saida)), livre(saida)
    if necessario > ha:
        raise ErroDeUso(
            f"a saída pode chegar a ocupar cerca de {gb(necessario)} e só há {gb(ha)} livres no disco de {saida}. "
            "A previsão é uma estimativa conservadora e provisória (supõe que o filtro não remove nada). O que fazer: "
            "libere espaço, ou aponte -o para um disco com mais espaço livre, ou rode uma parte menor das leituras.")
    return necessario, ha


def previsto_indice(bases, partes=1):
    """Bytes que a construção do índice grava: a cópia do FASTA em partes (com mais de uma parte) e o .mmi."""
    copia = bases * 1.02 if partes > 1 else 0
    return int(FOLGA_INDICE * (copia + BYTES_INDICE_POR_BASE * bases) + FOLGA)


def conferir_indice(bases, partes, destino):
    """Erro de uso, antes de criar a pasta do índice, se a previsão não cabe. Devolve (previsto, livre)."""
    necessario, ha = previsto_indice(bases, partes), livre(destino)
    if necessario > ha:
        raise ErroDeUso(
            f"o índice ({bases} bases, {partes} parte(s)) pode ocupar cerca de {gb(necessario)} e só há {gb(ha)} "
            f"livres no disco de {destino}. A previsão é uma estimativa provisória. Libere espaço ou aponte -o para "
            "outro disco.")
    return necessario, ha


def tamanho(pasta):
    """Bytes ocupados em disco (blocos alocados, como o `du`) pelos arquivos de `pasta`."""
    total = 0
    for raiz, _, arquivos in os.walk(pasta):
        for nome in arquivos:
            try:
                total += os.lstat(os.path.join(raiz, nome)).st_blocks * 512
            except OSError:        # apagado entre a listagem e a leitura (temporários do MEGAHIT)
                pass
    return total


class Amostrador:
    """Mede `tamanho(pasta)` a cada `intervalo` segundos numa thread e guarda o maior valor visto (`pico`)."""

    def __init__(self, pasta, intervalo=INTERVALO_AMOSTRAGEM):
        self.pasta, self.intervalo = pasta, intervalo
        self.pico = self.amostras = 0
        self._trava, self._fim = threading.Lock(), threading.Event()
        self._thread = threading.Thread(target=self._laco, daemon=True)

    def amostrar(self):
        """Tira uma amostra agora (usada também no fim de cada etapa) e devolve o tamanho medido."""
        medido = tamanho(self.pasta)
        with self._trava:
            self.pico, self.amostras = max(self.pico, medido), self.amostras + 1
        return medido

    def _laco(self):
        while not self._fim.wait(self.intervalo):
            self.amostrar()

    def iniciar(self):
        self._thread.start()

    def parar(self):
        self._fim.set()
        self._thread.join()
