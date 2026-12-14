# Gene-In Builder 1.1.2 — Manual técnico

[Instalação](../INSTALACAO.md) · [Uso](#uso) · [Opções](#opções) · [Saídas](#saídas) · [Integração](#entrega-ao-gene-in) · [Erros comuns](#erros-comuns) · [Limitações](#limitações) · [Testes](#testes)

O Builder processa leituras pareadas e produz sequências, tabelas e registros de execução para uso independente. A unidade de entrada é o **par de leituras**. As medidas de comprimento dos produtos são expressas em pares de bases (pb).

## Requisitos

| Recurso | Especificação |
|---|---|
| Plataforma | Linux x86_64 ou Ubuntu no WSL2. No Windows, execute os comandos no terminal do Ubuntu. |
| Dependências | Python ≥ 3.11, minimap2 2.28 e MEGAHIT 1.2.9. |
| Memória | Mínimo operacional de 1,25 GB disponíveis para a montagem. A necessidade efetiva varia com a amostra. |
| Filtragem | A estimativa de memória corresponde a 1,4 vez o tamanho do índice mais 2 GB. |
| Indexação | Estimativa de 7 bytes por base da maior partição, acrescida de 200 MB. |
| Armazenamento | O programa verifica o espaço disponível antes de criar o diretório de saída. No WSL2, recomenda-se utilizar o sistema de arquivos do Linux. |

As estimativas de recursos estão sujeitas a variações entre ambientes e conjuntos de dados. Consulte `genein-builder conferir` para identificar versões e recursos disponíveis.

## Instalação

O [guia de instalação](../INSTALACAO.md) descreve a instalação pelo Git ou pelo arquivo da versão, a configuração no Windows e o uso de Conda. A versão de referência deste manual é `genein-builder-1.1.2`.

A execução de `./instalar.sh --remover` remove o comando e os executáveis instalados localmente. O ambiente Conda e os dados do usuário são preservados. O arquivo `Gene-In Builder.bat` da Área de Trabalho do Windows deve ser removido separadamente, se necessário.

## Uso

### Exemplo de verificação

Execute o comando na raiz do projeto, em um ambiente com as dependências instaladas. O diretório de saída deve ser novo.

```bash
genein-builder run -1 exemplos/pcv2_pequeno/R1.fq.gz -2 exemplos/pcv2_pequeno/R2.fq.gz -o /tmp/exemplo_saida
```

O exemplo contém 59 pares simulados. Confira o estado da execução no arquivo `RESUMO.txt`. O filtro de PhiX permanece ativo por padrão, mesmo sem índices adicionais.

### Interface interativa

O atalho **Gene-In Builder** e o comando abaixo abrem o mesmo menu no terminal.

```bash
genein-builder tela
```

Selecione uma opção com as setas e pressione Enter. Esc retorna à tela anterior. No menu principal, Esc ou `q` encerra a sessão.

| Opção | Função |
|---|---|
| Processar amostras | Selecione um arquivo R1 para uma amostra ou um diretório para processamento em lote. O programa sugere o R2 e a pasta de saída. |
| Gerenciar referências | Consulte o catálogo ou selecione uma referência FASTA local. |
| Consultar resultados | Abra a pasta que contém a última saída gerada ou consultada. Na ausência de histórico válido, a interface procura `~/genein_saidas` e, em seguida, a pasta pessoal. |
| Verificar ambiente | Confira as versões das dependências, a memória e os processadores disponíveis. |

A interface exige pelo menos 60 colunas e 16 linhas. Pressione `?` no navegador ou em um campo do formulário para consultar detalhes. As setas e PgUp/PgDn permitem percorrer confirmações longas.

- **Navegação.** Enter abre um diretório ou seleciona um arquivo. Espaço seleciona o item marcado e `.` seleciona a pasta atual nos modos que aceitam pastas. Use `/` para inserir um caminho, `w` para acessar o disco do Windows, `t` para alternar o filtro e `h` para exibir arquivos ocultos.
- **Seleção de amostras.** No lote, Espaço alterna a seleção de uma amostra e `a` alterna a seleção de todas. Quando há múltiplas *lanes*, a interface solicita confirmação antes de agrupá-las.
- **Preferências.** O arquivo `~/.config/genein-builder/tela.json` registra as pastas de entrada e de resultados separadamente, além das referências, da faixa de remoção e do número de *threads*. Os diretórios sugeridos são `~/genein_saidas` e `~/genein_indices`.
- **Execução.** Confira o comando apresentado antes de confirmar. O manifesto registra os parâmetros efetivos. A tecla `c` solicita o cancelamento. Em caso de interrupção, consulte `manifesto_execucao.json`.
- **Consulta.** Selecione a pasta da amostra para abrir a síntese. Enter exibe o relatório completo ou o manifesto disponível. Nos lotes, a tabela apresenta uma linha por amostra.

### Processamento em lote

```bash
genein-builder lote --pasta corrida/ --listar                     # lista as amostras identificadas
genein-builder lote --pasta corrida/ -o saidas_corrida --hospedeiro indices/hospedeiro -t 4
```

O comando `lote` reconhece pares R1/R2 no diretório selecionado e em até dois níveis de subdiretórios. Entre os padrões aceitos estão `x_S1_L001_R1_001.fastq.gz`, `x_R1.fq.gz`, `x.R1.fq`, `x_read1.fq` e `x_1.fq.gz`.

**Identificação das amostras.** O programa consulta apenas o `SampleSheet.csv` do diretório selecionado. Utiliza a identificação da planilha quando o número da amostra corresponde à linha e o prefixo do arquivo coincide com `Sample_ID` ou `Sample_Name`. Divergências geram avisos e preservam a identificação derivada do arquivo. O formato UTF-16 é aceito. Acentos são normalizados nos nomes de saída.

**Seleção e organização.** O processamento é sequencial. Cada *lane* constitui uma unidade independente por padrão. A opção `--juntar-lanes` concatena os arquivos correspondentes em `lanes_juntadas/` e requer espaço para as cópias. A opção `--amostras` restringe a seleção. Arquivos `Undetermined`, resultados anteriores e diretórios de MinION não integram o lote.

**Registro.** Cada amostra possui diretório, relatório e manifesto próprios. A tabela `lote.tsv` registra avisos, falhas, arquivos sem par (`fora_sem_par`) e amostras pendentes após interrupção (`nao_iniciada`). A falha de uma amostra permite o processamento das demais e resulta em código final 1.

**Comparação interna.** Em lotes com pelo menos cinco amostras, o relatório indica frações removidas superiores à mediana por mais de três desvios absolutos medianos (MAD), quando o MAD é positivo. O aviso é descritivo e não constitui critério de exclusão.

Nos exemplos seguintes, os nomes de arquivos representam dados fornecidos pelo usuário.

### Catálogo de referências do NCBI

A opção **Suíno** (*Sus scrofa*) utiliza o identificador `suino`. O nome legado `porco` continua aceito e mantém o caminho anterior. Índices existentes podem ser selecionados sem renomear pastas.

```bash
genein-builder catalogo                        # lista os genomas
genein-builder catalogo suino -t 4             # baixa, confere e indexa em ~/genein_indices/suino
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida --hospedeiro ~/genein_indices/suino -t 4
```

| Nome | Montagem (RefSeq) |
|---|---|
| `suino` | GCF_054392235.1, Sscrofa_HxYL v2.0 |
| `bovino` | GCF_002263795.3, ARS-UCD2.0 |
| `galinha` | GCF_016699485.2, GRCg7b |
| `humano` | GCF_009914755.1, T2T-CHM13v2.0 (padrão para humano) |
| `humano-grch38` | GCF_000001405.40, GRCh38.p14 |
| `cao` | GCF_011100685.1, UU_Cfam_GSD_1.0 |
| `cavalo` | GCF_041296265.1, TB-T2T |
| `ovino` | GCF_016772045.2, ARS-UI_Ramb_v3.0 |
| `univec` | UniVec_Core (vetores, adaptadores e primers): use em `--contaminantes` |

Os arquivos do catálogo são obtidos por HTTPS na origem oficial do NCBI. O programa verifica a integridade dos dados com `md5checksums.txt` e consulta `assembly_report.txt` para identificar as sequências, estimar o uso de recursos e excluir loci alternativos e correções de montagem (`alt-scaffold`, `fix-patch` e `novel-patch`). Divergências na soma de verificação interrompem a indexação.

#### Referências mitocondriais

A configuração padrão utiliza um índice mitocondrial separado (`mito.mmi`) quando existe referência apropriada. O relatório identifica a origem da sequência e o número de acesso.

| Nome | Mitocôndria |
|---|---|
| `humano` (T2T) | NC_012920.1 complementar à montagem com CP068254.1 (GenBank) |
| `humano-grch38` | NC_012920.1 da montagem, em índice separado do nuclear |
| `suino` | NC_000845.1 complementar à montagem com CM136219.1 (GenBank) |
| `bovino`, `galinha`, `cavalo`, `ovino` | a RefSeq da montagem (NC_006853.1, NC_053523.1, NC_091244.1, NC_001941.1), no índice próprio |
| `cao` | Sem referência mitocondrial curada. O relatório sinaliza possível retenção de leituras mitocondriais. |

As referências complementares pertencem à versão 238 do RefSeq. O software verifica o MD5 de cada sequência. Com `--sem-mito`, a referência presente no FASTA permanece no índice do hospedeiro, sem inclusão de sequências externas.

O programa verifica o UniVec_Core por SHA-256. A estimativa de armazenamento considera o arquivo compactado, o FASTA, as partições e o índice, com margem de 20%. O PhiX integra a distribuição.

### Referência local do hospedeiro

Os índices podem ser reutilizados entre amostras que utilizam a mesma referência.

```bash
genein-builder indice --fasta hospedeiro.fna.gz -o indices/hospedeiro -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida --hospedeiro indices/hospedeiro -t 4
```

O particionamento automático considera a memória disponível. O arquivo `indices.json` registra a identificação da referência e as somas de verificação. O comando `run` aceita o diretório do índice ou arquivos `.mmi` compatíveis. O FASTA original permanece como fonte de referência.

### Mascaramento de referências

O mascaramento substitui por `N` os intervalos identificados pelo alinhamento às referências fornecidas. A seleção das referências e a interpretação do efeito desse procedimento devem ser documentadas em cada análise.

```bash
genein-builder indice --fasta bacterias.fna.gz --preservar virus.fna.gz -o indices/bacterias -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida \
  --hospedeiro indices/hospedeiro --contaminantes indices/bacterias -t 4
```

A opção `--preservar-refseq` utiliza o conjunto de referências disponível no RefSeq. O programa verifica o MD5 dos arquivos em cache. Cada sequência do FASTA deve possuir identificador exclusivo.

O mascaramento não estabelece a origem endógena ou exógena de uma sequência. A retenção de leituras após a filtragem não demonstra a presença de um agente infeccioso.

### PhiX, controle negativo e remoção esperada

- **PhiX.** A referência incluída na distribuição corresponde a GCF_000819615.1 / NC_001422.1. O relatório registra a fração de pares removidos nesta etapa.
- **Controle negativo.** O campo identifica o controle declarado pelo usuário. O programa não efetua comparação automática com a amostra.
- **Remoção esperada.** Quando o usuário declara um intervalo, o relatório indica valores externos a esse intervalo. Não há intervalo predefinido.
- **Remoção superior a 99%.** O alerta é convencional e ainda não foi calibrado em amostras reais. A remoção integral dos pares interrompe o processamento e gera um relatório de falha.

### Opções

| Comando | Opção | Descrição |
|---|---|---|
| `run` | `-1`, `-2` | FASTQ R1 e R2, `.gz` ou não, com os mesmos pares na mesma ordem |
| `run` | `-o` | pasta de saída **nova**; o programa não usa nem apaga uma pasta que já existe |
| `run` | `--hospedeiro`, `--contaminantes` | um ou mais índices a remover; sem eles, aplica-se apenas o filtro de PhiX |
| `run` | `--sem-phix` | não remove o PhiX embutido (Microviridae) |
| `run` | `--controle-negativo TEXTO` | declara o controle negativo da corrida no RESUMO (uma linha, sem caracteres de controle) |
| `run` | `--remocao-esperada MIN,MAX` | faixa de remoção esperada em %; fora dela, alerta |
| `run` | `--ignorar-memoria-montagem` | registra no resumo a opção de prosseguir quando a estimativa excede a memória disponível |
| `indice` | `--fasta`, `-o` | genoma em FASTA (`.gz` ou não) e pasta nova do índice |
| `catalogo` | `NOME`, `-o` | genoma do catálogo (sem nome: lista) e pasta nova (padrão `~/genein_indices/NOME`) |
| `catalogo` | `--sem-mito` | não cria o índice próprio da mitocôndria |
| `indice`, `catalogo` | `--partes N` | divide o índice em N partes, para usar menos memória (padrão: automático pela memória livre) |
| `indice`, `catalogo` | `--preservar`, `--preservar-refseq` | FASTA de vírus e fagos que o índice não deve remover; o RefSeq viral inteiro |
| `run`, `lote`, `indice`, `catalogo` | `-t N` | número de threads (padrão: 1) |
| `run`, `lote`, `indice`, `catalogo` | `--minimap2` (e `--megahit` no `run` e no `lote`) | caminho do programa, se ele não estiver no `PATH` |
| `tela` | (nenhuma) | abre os menus no terminal; configura e executa o `run`, o `lote`, o `indice` ou o `catalogo` acima |
| `lote` | `--pasta`, `-o` | pasta com os FASTQ (aceita `C:\...` do Windows) e pasta nova do lote |
| `lote` | `--listar`, `--amostras`, `--juntar-lanes` | listagem, seleção de amostras e agrupamento de *lanes*, respectivamente |
| `lote` | as do `run` | `--hospedeiro`, `--contaminantes`, `--sem-phix`, `--controle-negativo`, `--remocao-esperada`, `-t`, `--ignorar-memoria-montagem`, valem para todas as amostras |
| `conferir` | (nenhuma) | mostra a versão e o caminho do minimap2 e do MEGAHIT, a memória e as CPUs; sai com `2` se falta um programa |

## Saídas

| Arquivo | Conteúdo |
|---|---|
| `RESUMO.txt` | Estado, alertas, balanço dos pares, referências, controle declarado e produtos da execução |
| `fragmentos/fragmentos.fasta` e `.tsv` | Sequências ≥ 50 pb, incluindo os contigs, com comprimento e cobertura de *k*-mers |
| `contigs.fasta` e `contigs.tsv` | Subconjunto dos fragmentos com comprimento ≥ 200 pb |
| `fragmentos/fragmentos_restritos.fasta` e `.tsv` | Sequências < 50 pb, mantidas separadamente devido à especificidade ainda não validada |
| `nao_montadas_R1.fq.gz` e `nao_montadas_R2.fq.gz` | Pares retidos que não satisfazem o critério de alinhamento de ambas as leituras |
| `filtradas_R1.fq.gz` e `filtradas_R2.fq.gz` | Pares retidos após filtragem, disponíveis quando essa etapa é executada |
| `manifesto_execucao.json` e `resumo.json` | Estado e proveniência da execução, métricas e referências |
| `lote.tsv` | Estado, contagens e avisos por amostra ou arquivo sem par |
| `logs/` e `intermediarios/` | Registros e produtos intermediários dos programas externos |

O campo `estado` do manifesto permite distinguir uma execução concluída de uma execução interrompida ou com falha. Para execuções concluídas, `ok` indica presença de contigs, `so_fragmentos` indica apenas sequências menores que 200 pb e `sem_registros` indica pares retidos sem sequências montadas. Esses estados não estabelecem presença ou ausência de organismos.

### Como interpretar o relatório

O denominador do balanço é o total de pares de entrada. Os pares retidos são o subtotal após a
filtragem. Somam-se apenas três categorias mutuamente exclusivas para recuperar o total inicial:
removidos, classificados como montados e classificados como não montados. Com denominador zero,
o percentual não se aplica.

A classificação como montado indica que ambas as leituras satisfazem o critério operacional de
alinhamento aos fragmentos após a montagem. Isso não demonstra contribuição individual na construção
do contig. Um par pode ser exportado integralmente mesmo que uma de suas leituras esteja representada
em um fragmento. As razões entre volumes de saída e entrada podem ultrapassar 100% e não medem
sensibilidade, recuperação biológica ou qualidade da montagem.

A cobertura de k-mers fornecida pelo MEGAHIT difere da profundidade de alinhamento por posição.
O campo `cobertura_baixa` é um alerta descritivo. O controle negativo informado é registrado
como metadado, sem análise comparativa automática.

Para verificar a proveniência, compare o estado e a versão no manifesto com os valores no resumo.
A duração, o comando e o commit disponível identificam a execução. Registre também as versões das
dependências e as somas de verificação das referências. Uma árvore modificada exige registrar
as alterações locais para reproduzir a execução.

### Entrega ao Gene-In

A integração é opcional. Os arquivos FASTA, FASTQ e TSV podem ser utilizados diretamente em
programas compatíveis com esses formatos. Consulte os requisitos de entrada de cada programa.

O Motor 2.1.0 e o Desktop 0.2.0 aceitam resultados de versões até o Builder 1.1.1. Para esses ambientes, mantenha o [Builder 1.1.1](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.1). O suporte ao Builder 1.1.2 está previsto no Motor 2.1.1 e no Desktop 0.2.1, ainda sem publicação na data desta versão.

Preserve o diretório completo, os nomes dos arquivos e a identificação de versão do manifesto. A instalação independente não altera o componente integrado ao Desktop. Consulte a [matriz de compatibilidade](../README.md#compatibilidade).

## Erros comuns

| Código | Significado |
|---|---|
| 0 | Execução concluída. Consulte o estado e os avisos do relatório. |
| 1 | Falha de processamento ou de validação após o primeiro registro. |
| 2 | Parâmetro, entrada ou recurso incompatível na verificação inicial. |
| 130 | Execução interrompida. Consulte o manifesto e os registros disponíveis. |

| Condição | Orientação |
|---|---|
| Diretório de saída existente | Escolha um novo diretório para preservar resultados anteriores. |
| Caminho incompatível | Utilize letras sem acentos, números e `/ . _ + -` nos caminhos das entradas e saídas. |
| Contagens de R1 e R2 divergentes, pares fora de ordem ou arquivos duplicados | Confira a identificação dos arquivos da mesma amostra, a integridade e a ordem dos registros. |
| FASTQ ou gzip truncado, sequência e qualidade com extensões distintas | Verifique o arquivo original e a soma de integridade antes de repetir a transferência. |
| Linha vazia entre registros ou marca BOM | Consulte o arquivo original e verifique sua codificação. |
| Dependência ausente ou versão incompatível | Execute `genein-builder conferir` e consulte o [guia de instalação](../INSTALACAO.md). |
| Índice incompatível, incompleto ou divergente de `indices.json` | Verifique a procedência do índice e a integridade da cópia. Índices antigos podem não conter somas de verificação. |
| Remoção de todos os pares | Consulte o balanço de pares no relatório de falha e a identificação das referências. Não há produtos de montagem. |
| Erro de transferência ou divergência de MD5 | Verifique o acesso à origem oficial e a integridade do arquivo. A indexação é interrompida nesses casos. |
| Espaço ou memória insuficiente | Consulte os requisitos, os recursos disponíveis no sistema e a estimativa apresentada pelo programa. |
| Interrupção | Consulte `manifesto_execucao.json` e `logs/`. Use outro diretório ao iniciar uma nova execução. |

## Limitações

- Os dados simulados verificam o funcionamento do programa. A sensibilidade e a especificidade em amostras reais com resultados conhecidos ainda não foram estabelecidas.
- Os critérios de filtragem e comprimento são parâmetros operacionais. Alertas de remoção e comparações internas do lote não constituem critérios validados de qualidade.
- Os resultados do MEGAHIT podem variar entre execuções com múltiplas *threads*. Registre o valor de `-t` e as versões das dependências.
- A cobertura de *k*-mers não equivale à profundidade de alinhamento por posição. A classificação de um par após a montagem não estabelece sua contribuição individual para um contig.
- Sequências mitocondriais integradas ao genoma nuclear podem ser contabilizadas na etapa nuclear. O efeito do índice mitocondrial independente em amostras reais ainda não foi quantificado.
- A seleção e o mascaramento das referências influenciam o conjunto de leituras retidas. A origem biológica das sequências requer avaliação independente.
- Os valores de memória e armazenamento são estimativas. Registre a configuração computacional utilizada.

## Testes

Na raiz do projeto, execute `pytest -q -rs` em um ambiente com as dependências de desenvolvimento. A opção `-rs` apresenta os motivos das omissões. O arquivo `environment.yml` inclui o pytest. Na instalação sem Conda, utilize um ambiente virtual separado para as dependências de teste.

A suíte procura os executáveis externos no `PATH` e no diretório de instalação local do Builder. Os testes de integração com outros componentes dependem de uma cópia compatível indicada por `GENEIN_DIR`. Registre o número de testes executados, as omissões e as versões utilizadas.

## Licença

O Gene-In Builder utiliza a [licença MIT](../LICENSE). O minimap2 (MIT) e o MEGAHIT (GPL-3.0-or-later) são executáveis externos. Consulte as [referências bibliográficas](../README.md#citação-e-licença) e os [metadados de citação](../CITATION.cff).
