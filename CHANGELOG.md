# Histórico de versões

## [1.1.2](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.2) — 14 de dezembro de 2026

### Interface e instalação

- A consulta de resultados registra a última pasta de saída separadamente da pasta das amostras.
- A tecla `?` exibe caminhos, valores e orientações completos. A confirmação de comandos longos permite rolagem.
- O atalho do Windows identifica distribuições WSL com nomes simples, como `Ubuntu-24.04`, sem as aspas que provocavam `WSL_E_DISTRO_NOT_FOUND` em alguns ambientes.
- O guia distingue os comandos do Windows e do Ubuntu e descreve a instalação por Git ou arquivo compactado.

### Relatórios e rastreabilidade

- Os relatórios apresentam denominadores explícitos e distinguem o balanço de pares, a cobertura de *k*-mers e o volume dos produtos.
- O catálogo identifica o hospedeiro suíno como *Sus scrofa*. O identificador `suino` está disponível e o identificador anterior `porco` permanece válido para preservar instalações existentes.
- A documentação descreve o uso independente dos arquivos de saída e os limites de interpretação dos resultados.

### Compatibilidade

Os algoritmos, limiares e formatos de saída da versão 1.1.1 foram mantidos. O identificador de versão registrado nos arquivos passou a 1.1.2. O Motor 2.1.0 e o Desktop 0.2.0 reconhecem versões até 1.1.1. Consulte a [matriz de compatibilidade](README.md#compatibilidade).

## [1.1.1](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.1)

Correções de empacotamento e compatibilidade com setuptools, reconhecimento de extensões em maiúsculas, validação de caminhos, verificação de espaço em disco e tratamento de identificadores duplicados em referências.

## Versões anteriores

| Versão | Alterações principais |
|---|---|
| 1.1.0 | Registro separado de referências mitocondriais, inclusão de PhiX na filtragem padrão, relatórios para filtragem integral e avisos por amostra em `lote.tsv`. |
| 1.0.2 | Verificação de memória antes da indexação e orientação para uso do WSL2 no Windows. |
| 1.0.1 | Verificações de integridade dos índices e tratamento de entradas inválidas. |
| 1.0.0 | Consolidação da interface de linha de comando, processamento de pares e geração de relatórios. |

O histórico detalhado anterior à versão 1.1.2 permanece disponível no [arquivo da versão 1.1.1](https://github.com/AlexgrothViro/Gene-In-Builder/blob/genein-builder-1.1.1/CHANGELOG.md).
