# Gene-In Builder — manual

Manual completo, em português. A apresentação curta, em português e em inglês, está no [README](../README.md); as
mudanças de cada versão, no [CHANGELOG](../CHANGELOG.md). Os comandos têm ajuda própria: `genein-builder COMANDO -h`.

- [Requisitos](#requisitos) · [Instalação](#instalação) · [Uso](#uso) · [Opções](#opções) · [Saídas](#saídas) ·
  [Entrega ao Gene-In](#entrega-ao-gene-in) · [Erros comuns](#erros-comuns) · [Limitações](#limitações) ·
  [Testes](#testes) · [Licença](#licença)

## Requisitos

- Linux x86_64 ou Windows com WSL2 (execute os comandos no terminal Linux do WSL2; o Python nativo do Windows exibe o aviso de plataforma). No WSL, a máquina Linux recebe por padrão metade da RAM do
  Windows (`memory=` no `.wslconfig` muda isso).
- Memória: a montagem exige pelo menos **1,25 GB disponíveis** (o mínimo operacional do MEGAHIT é
  1 GB e 20% ficam reservados); o filtro precisa de cerca de 1,4 × o tamanho do índice + 2 GB; o
  `indice` precisa de cerca de 7 bytes por base da maior parte + 200 MB (um genoma de 3 Gb numa parte
  só pede ~21 GB; com `--partes 4`, ~5,5 GB). Os portões recusam antes de começar quando não cabe.
- Disco: prefira o disco do Linux a `/mnt/c`. O `run` confere o espaço antes de criar a saída. O uso de disco em
  escala (20 milhões de pares) não foi medido; a estimativa, também não medida, é de 100–120 GB de saída, o que não é
  para um PC comum.
- `git` e `curl` (ou `wget`). Conda não é obrigatório: o `instalar.sh` usa o Python do sistema ou, se não houver
  um que sirva, instala o Miniforge (conda) depois de perguntar.
- minimap2 **2.28** e MEGAHIT **1.2.9**. O `instalar.sh` (ou o `environment.yml`) instala os dois, e o programa
  recusa outras versões. Os pacotes do `apt` não servem: o Ubuntu e o Debian trazem outras versões (e, sem o
  repositório `universe`, nem os acham).
- Python 3.11 ou mais novo. A suíte passa no 3.11 (o do `environment.yml`) e no 3.13. Não há outras dependências
  Python.

## Instalação

```bash
cd ~
git clone --branch genein-builder-1.1.1 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

O `instalar.sh` não pede senha de administrador e escolhe o caminho sozinho:

- **sem conda**, quando há Python 3.11 ou mais novo e nenhum conda: baixa os binários oficiais do minimap2 2.28 e do
  MEGAHIT 1.2.9 (cerca de 11 MB, do GitHub dos autores, só por HTTPS, conferidos pelo SHA-256) para
  `~/.local/share/genein-builder` (`./instalar.sh --sem-conda` força este caminho, mesmo com conda instalado);
- **com conda**, quando já há conda ou mamba: cria o ambiente do `environment.yml` (`./instalar.sh --conda` força
  este caminho);
- quando não há nem um nem outro (o Ubuntu 22.04 traz o Python 3.10), pergunta e instala o
  [Miniforge](https://github.com/conda-forge/miniforge) em `~/miniforge3`, depois segue com conda.

Nos três casos, ele cria o comando `genein-builder` em `~/.local/bin`, que funciona em qualquer terminal novo **sem
`conda activate`** (se `~/.local/bin` não está no `PATH`, o instalador pergunta antes de acrescentar uma linha ao
`~/.bashrc`; sem terminal para perguntar, não mexe nele), um atalho **Gene-In Builder** que abre os menus com dois cliques (no menu de aplicativos do Linux;
no WSL, um `Gene-In Builder.bat` na Área de Trabalho do Windows) e, no fim, roda `genein-builder conferir`, que diz
se o minimap2 e o MEGAHIT estão certos e quanta memória há. `./instalar.sh --sem-atalho` não cria os atalhos;
`./instalar.sh --remover` apaga o comando, os atalhos e os binários baixados. O atalho do WSL não foi testado.

<details>
<summary>Instalação manual com conda (o caminho antigo)</summary>

```bash
conda env create -f environment.yml      # ou: mamba env create -f environment.yml
conda activate genein-builder
python -m pip install -e .                 # -e: o manifesto registra o commit usado
genein-builder conferir
```

Assim, é preciso dar `conda activate genein-builder` em cada terminal novo. Um `venv` sozinho não basta, porque o
minimap2 e o MEGAHIT precisam estar no `PATH`. O `micromamba` também serve: `micromamba create -f environment.yml` e
`micromamba activate genein-builder`.
</details>

## Uso

### Exemplo mínimo (sem índice, com os dados de exemplo)

```bash
genein-builder run -1 exemplos/pcv2_pequeno/R1.fq.gz -2 exemplos/pcv2_pequeno/R2.fq.gz -o /tmp/exemplo_saida
```

O comando termina com `Pronto (STATUS: ok)` e o caminho do `RESUMO.txt`. Mesmo sem índice, o PhiX sai (ver
[PhiX, controle negativo e remoção esperada](#phix-controle-negativo-e-remoção-esperada)).

### Pelos menus, no próprio terminal

Quem prefere não digitar o comando pode abrir os menus pelo atalho **Gene-In Builder** do `instalar.sh` ou no
próprio terminal (não abre navegador nem porta):

```bash
genein-builder tela
```

As setas escolhem, Enter abre, Esc volta (no menu principal, Esc ou `q` sai). Ao abrir, a tela confere o minimap2 e
o MEGAHIT e avisa no menu se falta algum. As quatro opções, com a descrição da marcada embaixo:

- **Montar amostras**: escolha a **pasta** da corrida (`.` ou Espaço) e a tela acha sozinha os pares R1/R2, como no
  `lote` (abaixo), numa tabela com caixas: Espaço desmarca uma amostra, `a` marca ou desmarca todas. Se há amostras em
  mais de uma lane, a tela pergunta se deve juntar as lanes (`n` segue sem juntar; Esc volta). Ou escolha **um arquivo R1** (Enter) para montar só
  aquela amostra; o R2 e a pasta de saída são sugeridos. Um arquivo, pasta de amostras ou pasta de saída com espaço
  ou acento no caminho (`Área de Trabalho`, `Amostras João`) é recusado já na escolha, com o que fazer: o MEGAHIT não
  aceita esses caracteres.
- **Preparar um genoma para remover**: a lista do catálogo (comando `catalogo`: porco, bovino, galinha, humano
  T2T, humano GRCh38, cão, cavalo, ovino e o UniVec_Core, baixados do NCBI com o md5 conferido) ou **Usar um FASTA
  meu** (comando `indice`). Esc no formulário volta à lista. Partes `0` é automático; ao escolher um FASTA seu, a tela lê o genoma e sugere o `--partes` pela memória
  da máquina ("cada parte precisa de cerca de X GB; há Y disponíveis").
- **Ver o resultado** de uma amostra ou de um lote.
- **Conferir a instalação**.

O navegador de pastas mostra só pastas e os arquivos do tipo pedido (`t` mostra todos). `/` digita ou cola um caminho,
também do Windows (`C:\Users\...` vira `/mnt/c/Users/...`), com aviso quando a pasta é do OneDrive ou de rede; `w`
vai ao disco do Windows. Num campo de texto, o valor sugerido vem selecionado: digitar ou colar substitui, e ← → ou
Home/End mantêm. A pasta de saída é escolhida pelo navegador (onde criar) e depois recebe um nome. No campo do
hospedeiro, Enter lista os índices já criados em `~/genein_indices` e nas pastas usadas antes; Del tira o último da
lista. A pasta de saída sugerida fica em `~/genein_saidas` (a do índice, em `~/genein_indices`). Sem índice de
hospedeiro, a confirmação antes de rodar avisa que o hospedeiro não será removido. Os campos
**Remover o PhiX**, **Controle negativo** e **Remoção esperada (%)** são as opções `--sem-phix`,
`--controle-negativo` e `--remocao-esperada` (abaixo).

Antes de rodar, a tela mostra o comando completo (numa só confirmação), também durante e no fim da execução; ele é o
mesmo da linha de comando, com as mesmas validações, e fica
registrado no manifesto. Durante a execução, a tela mostra o tempo, a amostra e a etapa; `c` cancela (o MEGAHIT e o
minimap2 são encerrados e o manifesto fica `estado: interrompido`, como no Ctrl+C), e fechar o terminal faz o mesmo.
No fim, e na opção de ver o resultado, a tela mostra primeiro um resumo em linguagem simples (o `STATUS` explicado, os
pares removidos, montados e não montados em `x/y (z%)`, as sequências entregues e onde está cada arquivo; num lote,
uma linha por amostra); Enter abre o `RESUMO.txt` completo. Numa execução que falhou, a tela mostra o motivo
gravado no manifesto. Os índices, o PhiX, a faixa de remoção e o número de threads da última execução ficam em
`~/.config/genein-builder/tela.json` e voltam preenchidos na próxima vez. A janela precisa ter pelo menos 60
colunas e 16 linhas.

### Várias amostras de uma vez (lote)

```bash
genein-builder lote --pasta corrida/ --listar                     # só mostra as amostras achadas
genein-builder lote --pasta corrida/ -o saidas_corrida --hospedeiro indices/hospedeiro -t 4
```

O `lote` acha os pares R1/R2 na pasta e em até duas subpastas pelos nomes (`x_S1_L001_R1_001.fastq.gz`,
`x_R1.fq.gz`, `x.R1.fq`, `x_read1.fq`, `x_1.fq.gz`) e roda o `run` em cada um, uma amostra por vez, com os mesmos
índices e opções. Cada amostra vai para `saidas_corrida/<nome>/`, com o `RESUMO.txt` dela, e o manifesto registra o
comando `run` equivalente; `saidas_corrida/lote.tsv` diz o que aconteceu com cada uma. Uma amostra recusada ou com
erro não para as outras (o código de saída é `1` se alguma não terminou). Os nomes vêm do `SampleSheet.csv` da
própria pasta escolhida (a da pasta de cima não é usada), e só quando a linha do número S do arquivo tem `Sample_ID`
ou `Sample_Name` igual ao começo do nome do arquivo; se não casar, o nome vem do arquivo (`porco_S1`) e o aviso vai
para o terminal e para a coluna `avisos` do `lote.tsv`. Sem planilha, o número da amostra fica no nome (`porco_S1`,
`porco_S2`). Planilha em UTF-16 é lida; binária, sem seção `[Data]` ou com `Sample_ID` repetido com outro nome vira
aviso. Acento no nome sai da letra (`São` → `Sao`). Os arquivos `Undetermined` são ignorados; FASTQ sem par ganha uma
linha `fora_sem_par` no `lote.tsv`; uma pasta de saída do Builder dentro da pasta das amostras não vira amostra;
pastas de MinION (`fastq_pass`, `barcodeNN`) não são usadas, com aviso. Se o lote é interrompido, as amostras que
não começaram ficam no `lote.tsv` como `nao_iniciada`. Com 5 ou mais amostras, a que tiver a fração removida acima da
mediana do lote por mais de 3 MAD (desvio absoluto mediano) ganha um aviso: é comparação interna, não calibrada. Cada lane é uma amostra; `--juntar-lanes` concatena as lanes de cada amostra
em `saidas_corrida/lanes_juntadas/` antes de montar (ocupa o mesmo espaço que elas; o espaço do R1 e do R2 é
conferido antes de gravar). `--amostras A B` roda só essas. Se o caminho das amostras tem espaço ou acento, o
`--listar` avisa (`ATENÇÃO`) e o lote recusa antes de criar a pasta de saída (com `--juntar-lanes`, as cópias ficam
na pasta do lote e a pasta de origem pode ter acento).

Nos exemplos a seguir, `R1.fq.gz`, `R2.fq.gz`, `hospedeiro.fna.gz`, `bacterias.fna.gz` e
`virus.fna.gz` são **arquivos seus**: troque pelos nomes reais. Eles não vêm no repositório.

### Genomas prontos do NCBI (catalogo)

```bash
genein-builder catalogo                        # lista os genomas
genein-builder catalogo porco -t 4             # baixa, confere e indexa em ~/genein_indices/porco
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida --hospedeiro ~/genein_indices/porco -t 4
```

| Nome | Montagem (RefSeq) |
|---|---|
| `porco` | GCF_054392235.1, Sscrofa_HxYL v2.0 |
| `bovino` | GCF_002263795.3, ARS-UCD2.0 |
| `galinha` | GCF_016699485.2, GRCg7b |
| `humano` | GCF_009914755.1, T2T-CHM13v2.0 (padrão para humano) |
| `humano-grch38` | GCF_000001405.40, GRCh38.p14 |
| `cao` | GCF_011100685.1, UU_Cfam_GSD_1.0 |
| `cavalo` | GCF_041296265.1, TB-T2T |
| `ovino` | GCF_016772045.2, ARS-UI_Ramb_v3.0 |
| `univec` | UniVec_Core (vetores, adaptadores e primers): use em `--contaminantes` |

O genoma vem da pasta oficial da montagem no FTP do NCBI, com o nome completo da pasta, só por HTTPS (redirecionamento
para outro servidor ou para http é recusado), e é conferido contra o `md5checksums.txt` publicado na mesma pasta; se
o md5 não bate, nada é indexado. Esse md5 detecta download corrompido ou cortado; como vem do mesmo servidor, não
protege contra um servidor adulterado. O `assembly_report.txt` da montagem diz o papel e o comprimento de cada
sequência: os loci alternativos e os patches (`alt-scaffold`, `fix-patch`, `novel-patch`; 515 sequências no
GRCh38.p14, nenhuma no T2T) ficam fora do índice, e com os comprimentos a memória e o disco são conferidos **antes**
de baixar o genoma. Um arquivo maior que o declarado (no download ou ao descomprimir) é recusado. O terminal diz
quantas sequências ficaram no índice e quantas saíram.

**Mitocôndria** (por padrão; `--sem-mito` desliga): entra num índice próprio (`mito.mmi`, na mesma pasta), e o `run`
mostra no RESUMO uma linha própria, `removidos por alinhar a mitocôndrio do hospedeiro`. O RESUMO diz o acesso e se
ela veio da montagem ou foi acrescentada:

| Nome | Mitocôndria |
|---|---|
| `humano` (T2T) | NC_012920.1 acrescentado (a montagem só tem CP068254.1, GenBank) |
| `humano-grch38` | NC_012920.1 da montagem (sai do índice nuclear para o próprio; não é duplicado) |
| `porco` | NC_000845.1 acrescentado (a montagem só tem CM136219.1, GenBank) |
| `bovino`, `galinha`, `cavalo`, `ovino` | a RefSeq da montagem (NC_006853.1, NC_053523.1, NC_091244.1, NC_001941.1), no índice próprio |
| `cao` | nenhuma: a montagem só tem a GenBank e não há mitocôndria curada; o RESUMO avisa que leituras mitocondriais podem sobrar |

As acrescentadas vêm dentro do programa (extraídas do `mitochondrion.1.1.genomic.fna.gz` da release 238 do RefSeq,
md5 do arquivo conferido com o catálogo da release) e são conferidas pelo md5 da sequência a cada uso. Com
`--sem-mito`, nada é acrescentado e a mitocôndria que já vem no FASTA fica no índice do hospedeiro, como antes.

O UniVec_Core não tem md5 oficial e é conferido por um SHA-256 guardado no programa. Precisa de internet. O disco
previsto conta o `.gz`, o FASTA, a cópia em partes e o índice a 3,5 bytes por base, com folga de 20% (uma medida: o
índice da galinha, ~1,05 Gb, ficou com 3,26 GB e o pico foi 4,59 GB); não é teto. O download e o índice de um
genoma de mamífero inteiro ainda não foram cronometrados. `genein-builder catalogo phix` não existe: o PhiX já vem
embutido.

### Com filtro de hospedeiro (FASTA seu)

Crie o índice do genoma do hospedeiro uma vez e use-o em todas as amostras:

```bash
genein-builder indice --fasta hospedeiro.fna.gz -o indices/hospedeiro -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida --hospedeiro indices/hospedeiro -t 4
```

- Sem `--partes`, o `indice` e o `catalogo` escolhem o menor número de partes que cabe em 80% da memória livre
  (pela conta do portão: 7 bytes por base da maior parte + 200 MB). `--partes N` fixa o número; quando não cabe, a
  mensagem sugere o `--partes` com a mesma folga de 80%. Mais partes gastam menos memória, mas o `run` lê as leituras
  uma vez por parte e fica mais lento (o `indice` avisa).
- O `indice` confere também o disco antes de criar a pasta (índice a 3,5 bytes por base, mais a cópia em partes) e
  recusa FASTA que não parece DNA (proteína, só N). Se a construção falha ou é interrompida, a pasta nova é apagada.
- O `indices.json` guarda o nome, o SHA-256 (ou o acesso e o md5 do NCBI) do FASTA e dos FASTA preservados; o
  RESUMO de cada execução repete isso.
- `--hospedeiro` é o genoma do hospedeiro, nunca uma referência viral.
- O `run` aceita a pasta criada pelo `indice` ou arquivos `.mmi` feitos com `minimap2 -x sr`.
  Ele recusa um FASTA no lugar do índice.

### Fezes, swab e outras amostras com muitas bactérias

Um índice de bactérias comum também remove os fagos. Para evitar isso, crie o índice com
`--preservar`, dando um FASTA dos vírus e fagos a manter (o RefSeq viral, por exemplo). O que
alinha a eles vira N antes de indexar:

```bash
genein-builder indice --fasta bacterias.fna.gz --preservar virus.fna.gz -o indices/bacterias -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida \
  --hospedeiro indices/hospedeiro --contaminantes indices/bacterias -t 4
```

`--preservar-refseq` faz o mesmo com o RefSeq viral inteiro da release atual (baixado uma vez para
`~/.cache/genein-builder`, com aviso antes; md5 conferido pelo catálogo da release, também a cada uso do cache; cerca
de 180 MB), no `indice` e no `catalogo`.

A escolha das bactérias é sua: o Builder não traz banco nenhum. Com `--preservar`, cada sequência do FASTA precisa de
um nome próprio (o começo do cabeçalho, até o primeiro espaço): nome repetido é recusado antes de criar o índice,
porque a máscara de uma sequência iria também para a outra.

**Retrovírus endógenos:** mascarar um hospedeiro com vírus (por exemplo `catalogo porco --preservar-refseq`)
preserva as leituras que alinham ao vírus, mas **não distingue retrovírus endógeno de exógeno**: as leituras de um
provírus endógeno (o PERV, no porco) também passam e podem montar. Preservar as leituras não garante a detecção, e a
saída não diz se o sinal é endógeno.

### PhiX, controle negativo e remoção esperada

- **PhiX:** o phiX174 (GCF_000819615.1 / NC_001422.1, 5.386 pb) vem dentro do programa, conferido pelo md5 do NCBI,
  e entra como último contaminante em toda execução, com porcentagem própria no RESUMO (`removidos por alinhar a
  PhiX`). Num estudo de Microviridae, use `--sem-phix`.
- **Controle negativo:** `--controle-negativo NOME` declara no RESUMO o controle da corrida; sem ele, o RESUMO diz
  `nenhum controle negativo declarado`. O programa não compara a amostra com o controle.
- **Remoção esperada:** `--remocao-esperada 80,99` dá a faixa (em %) esperada para o tipo de amostra; fora dela, o
  RESUMO e o terminal alertam. Não há faixa padrão.
- **Remoção alta:** acima de 99% removido (limiar convencional, **não calibrado** em dado real), o RESUMO e o
  terminal alertam e a execução segue (código `0`). Se o filtro remove **todos** os pares, nada sobra para o MEGAHIT e
  a execução **falha**: código `1`, `estado: falhou` no manifesto, `RESUMO.txt` e `resumo.json` com `STATUS: falhou`
  e a conta fechada (sem produtos de montagem), e `falhou` no `lote.tsv`, com os pares de entrada e removidos.
- **No lote**, além disso, a amostra muito acima das outras ganha aviso (ver o `lote`, acima).

### Opções

| Comando | Opção | Para que serve |
|---|---|---|
| `run` | `-1`, `-2` | FASTQ R1 e R2, `.gz` ou não, com os mesmos pares na mesma ordem |
| `run` | `-o` | pasta de saída **nova**; o programa não usa nem apaga uma pasta que já existe |
| `run` | `--hospedeiro`, `--contaminantes` | um ou mais índices a remover; sem eles, só o PhiX sai |
| `run` | `--sem-phix` | não remove o PhiX embutido (Microviridae) |
| `run` | `--controle-negativo TEXTO` | declara o controle negativo da corrida no RESUMO (uma linha, sem caracteres de controle) |
| `run` | `--remocao-esperada MIN,MAX` | faixa de remoção esperada em %; fora dela, alerta |
| `run` | `--ignorar-memoria-montagem` | monta mesmo quando a estimativa de memória não cabe; fica anotado no resumo |
| `indice` | `--fasta`, `-o` | genoma em FASTA (`.gz` ou não) e pasta nova do índice |
| `catalogo` | `NOME`, `-o` | genoma do catálogo (sem nome: lista) e pasta nova (padrão `~/genein_indices/NOME`) |
| `catalogo` | `--sem-mito` | não cria o índice próprio da mitocôndria |
| `indice`, `catalogo` | `--partes N` | divide o índice em N partes, para usar menos memória (padrão: automático pela memória livre) |
| `indice`, `catalogo` | `--preservar`, `--preservar-refseq` | FASTA de vírus e fagos que o índice não deve remover; o RefSeq viral inteiro |
| `run`, `lote`, `indice`, `catalogo` | `-t N` | número de threads (padrão: 1) |
| `run`, `lote`, `indice`, `catalogo` | `--minimap2` (e `--megahit` no `run` e no `lote`) | caminho do programa, se ele não estiver no `PATH` |
| `tela` | (nenhuma) | abre os menus no terminal; monta e roda o `run`, o `lote`, o `indice` ou o `catalogo` acima |
| `lote` | `--pasta`, `-o` | pasta com os FASTQ (aceita `C:\...` do Windows) e pasta nova do lote |
| `lote` | `--listar`, `--amostras`, `--juntar-lanes` | só mostra as amostras; só algumas; junta as lanes de cada amostra |
| `lote` | as do `run` | `--hospedeiro`, `--contaminantes`, `--sem-phix`, `--controle-negativo`, `--remocao-esperada`, `-t`, `--ignorar-memoria-montagem`, valem para todas as amostras |
| `conferir` | (nenhuma) | mostra a versão e o caminho do minimap2 e do MEGAHIT, a memória e as CPUs; sai com `2` se falta um programa |

## Saídas

| Arquivo | O que é |
|---|---|
| `RESUMO.txt` | Leia primeiro. Traz o `STATUS`, os alertas, quantos pares saíram em cada etapa (o PhiX à parte), as referências usadas no filtro com acesso e checksum, o controle negativo declarado, o que foi produzido e uma conferência de que nenhum par se perdeu. |
| `fragmentos/fragmentos.fasta` e `.tsv` | Tudo o que foi montado com 50 pb ou mais, contigs incluídos, com o comprimento e a cobertura. `cobertura_baixa = sim` marca a sequência que pode ter erro de sequenciamento. |
| `nao_montadas_R1.fq.gz`, `nao_montadas_R2.fq.gz` | Pares que passaram pelo filtro e não estão inteiros nos fragmentos. |
| `contigs.fasta` e `.tsv` | Só os montados com 200 pb ou mais (já estão dentro dos fragmentos). |
| `fragmentos/fragmentos_restritos.fasta` e `.tsv` | Montados com menos de 50 pb. A especificidade deles não foi validada: não misture com os fragmentos. |
| `filtradas_R1.fq.gz`, `filtradas_R2.fq.gz` | Todos os pares que sobraram do filtro (não existem com `--sem-phix` e sem índice). |
| `manifesto_execucao.json`, `resumo.json` | O mesmo resumo para programas. Só `estado: concluido` no manifesto garante que a execução terminou. |
| `lote.tsv` (no `lote`) | Uma linha por amostra (situação, STATUS, pares, contigs, fragmentos, `avisos`, `erro`) e uma por FASTQ sem par (`fora_sem_par`). |
| `logs/`, `intermediarios/` | Mensagens e arquivos originais do minimap2 e do MEGAHIT. |

O `STATUS` pode ser `ok` (há contigs), `so_fragmentos` (só sequências menores que 200 pb) ou
`sem_registros` (sobraram pares, mas nada montou). `sem_registros` não quer dizer que não há vírus. Quando o filtro
remove todos os pares, a execução falha (`estado: falhou`, código `1`) em vez de terminar com `sem_registros`.

### Entrega ao Gene-In

- **Gene-In Desktop 0.2.0:** o Builder é um montador opcional do aplicativo (integrado com a versão
  1.1.0; a 1.1.1 tem os mesmos produtos e entra quando o Desktop a reconhecer); escolha **Gene-In Builder (opcional)** na configuração da análise. Os
  `fragmentos_restritos` ficam de fora das consultas por padrão.
- **Motor Gene-In** ([repositório](https://github.com/AlexgrothViro/Gene-In)): passe a pasta de
  saída inteira com `--builder-dir`, de dentro da pasta do Gene-In:

```bash
bash bundle/run.sh genein run --sample AMOSTRA --builder-dir /caminho/da/saida_do_builder \
  --blast-db /bancos/painel --output-root /resultados/amostra_builder --evidence-v2 --threads 2
```

O motor 2.1.0 aceita saídas das versões 1.0.0, 1.0.1, 1.0.2 e 1.1.0; a 1.1.1 (mesmos produtos e mesmo contrato da
1.1.0) só numa revisão do motor que a reconheça, e as anteriores recusam a importação. O motor confere os produtos e os hashes declarados e grava um
recibo da importação. Contigs, fragmentos e leituras não montadas entram como consultas; as não
montadas entram inteiras a partir de 20 pb, como no Desktop, e acima de 250.000 nenhuma é coletada
(aviso `UNASSEMBLED_READS_ABOVE_LIMIT`). Os `fragmentos_restritos` são contados, não buscados.
Conferido com o `pcv2_pequeno` (14 contigs com hit) e com ele mais 10 pares que o MEGAHIT não monta
(as 20 leituras de 150 pb entram e alinham); não houve teste com dados reais.
Se o Gene-In identifica mais com a saída do Builder do que sem ela não foi medido.

## Erros comuns

O programa sai com código `0` quando termina (isso não diz se há vírus), `2` quando recusa uma
opção, a entrada, o disco ou a memória, e `1` quando uma etapa falha. O FASTQ truncado ou com
registro malformado depois do primeiro sai com código `1`; só o problema no primeiro registro sai
com `2`. Os FASTQ são lidos inteiros antes de criar a saída, e com qualquer desses erros nada é
gravado. As exceções são a memória da montagem quando há índice (ela só é conferida depois do filtro) e o filtro
que remove todos os pares: a pasta de saída fica com `estado: falhou` no manifesto e com o `RESUMO.txt` da falha.
Interrompida, a saída fica com o manifesto e `logs/`; `intermediarios/` é apagada.

| Mensagem | O que fazer |
|---|---|
| `a saída ... já existe` | Escolha outra pasta em `-o`. |
| `o montador (MEGAHIT) não aceita com segurança estes caracteres no caminho` | Os caminhos dos FASTQ e da saída só podem ter letras sem acento, números e `/ . _ + -`. A mensagem lista as pastas e os arquivos com o problema: mova (ou copie) os arquivos para uma pasta sem espaço nem acento (por exemplo `~/amostras`), renomeie a pasta (`Amostras João` → `Amostras_Joao`) ou renomeie o arquivo (`Amostra 1_R1.fq.gz` → `Amostra_1_R1.fq.gz`). |
| `R1 e R2 têm números diferentes de leituras` ou `fora de par` | R1 e R2 não são da mesma amostra, ou um arquivo está truncado. |
| `FASTQ truncado`, `FASTQ gzip truncado ou corrompido` ou `sequência com N pb e qualidade com M caracteres` | O arquivo está incompleto ou corrompido. Baixe ou copie de novo. |
| `está corrompido ou truncado (a descompressão do .gz falhou` ou `não é texto` | O `.gz` tem bytes danificados (ou o arquivo não é FASTQ). Baixe ou copie de novo e confira o tamanho. |
| `FASTQ duplicado: ... têm os mesmos registros` | O R2 é uma cópia do R1. Passe os dois arquivos da amostra. |
| `linha em branco antes do fim do arquivo` | Linhas em branco só são aceitas no fim do FASTQ (como as que um editor de texto deixa); apague as do meio. |
| `marca BOM (U+FEFF)` | O arquivo foi salvo por um editor que acrescenta o BOM no começo. Salve como UTF-8 sem BOM ou use o FASTQ original. |
| `-1 e -2 apontam para o mesmo arquivo` | Passe o R1 e o R2. |
| `não é um índice do minimap2 (.mmi)` ou `foi feito com w=... e k=...` | Crie o índice com `genein-builder indice` e passe a pasta. |
| `minimap2 2.28 não encontrado no PATH` (ou `megahit 1.2.9`), ou `é exigida a versão 2.28` | O erro lista todos os que faltam. Rode `./instalar.sh` na pasta do genein-builder; se instalou à mão com conda, `conda activate genein-builder`. Confira com `genein-builder conferir`. |
| `o índice ... não confere com indices.json` | O índice foi cortado ou trocado depois de criado (por exemplo, numa cópia interrompida). Crie de novo com `genein-builder indice`. |
| `indices.json ... não tem a conferência de integridade` (aviso) | O índice é anterior à 1.0.1 e um arquivo cortado não seria percebido. Crie de novo quando puder. |
| `STATUS falhou: o filtro removeu todos os N pares` (código 1) | O índice tirou tudo. Confira se é o do hospedeiro certo (nunca o do vírus procurado). O resultado não estabelece ausência de vírus. |
| `não confere com o MD5 esperado` (`catalogo`) | O download veio corrompido ou o arquivo mudou no NCBI; nada foi indexado. Tente de novo. |
| `redirecionado para fora do NCBI` ou `acima do teto` (`catalogo`) | A rede (um proxy, por exemplo) desviou o download ou o arquivo não é o esperado; nada foi aceito. |
| `não parece DNA` (`indice`) | O FASTA é de proteína ou quase todo N; passe o genoma em nucleotídeos. |
| `R1 e R2 parecem trocados` (aviso) | O cabeçalho do `-1` marca a leitura 2. A montagem não muda, mas confira os arquivos. |
| `não foi possível baixar` ou `o NCBI respondeu` (`catalogo`) | Sem internet, proxy bloqueando `ftp.ncbi.nlm.nih.gov` ou NCBI fora do ar. Tente mais tarde. |
| `origem não registrada` (no RESUMO) | O índice é anterior a esta versão ou é um `.mmi` avulso: o RESUMO não tem o checksum do FASTA. Recrie com `indice` ou `catalogo`. |
| `interrompido` (código 130) | Ctrl+C, SIGTERM ou terminal fechado: o MEGAHIT e o minimap2 foram encerrados e o manifesto fica `estado: interrompido`. Repita com uma pasta nova. |
| disco insuficiente | Use em `-o` um disco com mais espaço (no WSL, prefira o disco do Linux a `/mnt/c`). |
| memória insuficiente para o índice | Crie o índice com mais `--partes`. |
| memória insuficiente para a montagem | Use uma máquina com mais memória ou, por sua conta, `--ignorar-memoria-montagem`. |

## Limitações

- Até agora o programa só foi avaliado com dados simulados. Ainda não foi validado em amostras
  reais com resultado conhecido.
- Os limites do filtro e dos fragmentos são escolhas do programa, não validação biológica.
- Com `-t` maior que 1, o MEGAHIT pode montar sequências um pouco diferentes a cada execução.
- Só o minimap2 2.28 é aceito. A versão 2.31 mudou a escolha entre alinhamento primário e
  secundário, e o filtro usa essa marca (`tp:A`); o efeito disso no filtro não foi medido.
- As estimativas de disco e de memória são aproximadas, não limites garantidos.
- O índice mascarado com vírus não distingue retrovírus endógeno de exógeno (ver acima).
- O alerta de remoção acima de 99% e a faixa de `--remocao-esperada` só avisam; nenhum limiar foi calibrado em dado
  real. O aviso relativo do lote (3 MAD) é comparação interna, também não calibrada.
- O efeito do índice próprio da mitocôndria na remoção não foi medido em dado real; leituras de NUMTs (cópias
  mitocondriais no genoma nuclear) saem pelo índice nuclear, que vem antes.
- No WSL, os temporários do minimap2 e do MEGAHIT ficam dentro da pasta de saída (o `TMPDIR` não é usado), para o
  portão de disco valer para o disco certo.

## Testes

Da pasta do genein-builder, a suíte encontra o `src/` sozinha, e também o minimap2 e o MEGAHIT que o `instalar.sh`
sem conda guardou em `~/.local/share/genein-builder`. Os testes que usam as ferramentas só são pulados se elas não
estão nem lá nem no `PATH`.

O pytest vem no ambiente conda, mas não no `instalar.sh` sem conda, e o Debian e o Ubuntu recusam `pip install` no
Python do sistema. Sem conda, use um ambiente virtual só para os testes (no Ubuntu, antes:
`sudo apt install python3-venv`):

```bash
python3 -m venv ~/.venv-genein-testes
```

```bash
~/.venv-genein-testes/bin/pip install pytest
```

```bash
~/.venv-genein-testes/bin/python -m pytest -q
```

## Licença

O Builder usa a licença MIT ([LICENSE](../LICENSE)). O minimap2 (MIT) e o MEGAHIT (GPL-3.0-or-later)
são chamados como programas externos e não vêm junto com o Builder. Referências: minimap2, Li 2018,
[10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191); MEGAHIT, Li et al.
2015, [10.1093/bioinformatics/btv033](https://doi.org/10.1093/bioinformatics/btv033).
