"""Erros que a CLI transforma em mensagem e código de saída. A mensagem diz o que fazer."""


class ErroDeUso(Exception):
    """Entrada ou opção inválida: nada foi gravado. Código de saída 2."""


class ErroDeExecucao(Exception):
    """Uma etapa falhou depois de começar (ferramenta externa, FASTQ inconsistente). Código de saída 1."""


class FiltroRemoveuTudo(ErroDeExecucao):
    """O filtro removeu todos os pares: nada para o MEGAHIT. O RESUMO (com STATUS falhou) já foi gravado; `resumo`
    traz o dicionário dele, para o `lote` registrar as contagens."""

    def __init__(self, mensagem, resumo):
        super().__init__(mensagem)
        self.resumo = resumo
