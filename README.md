# Gene-In Builder

[![CI](https://github.com/AlexgrothViro/Gene-In-Builder/actions/workflows/ci.yml/badge.svg)](https://github.com/AlexgrothViro/Gene-In-Builder/actions/workflows/ci.yml)
![versão 1.1.1](https://img.shields.io/badge/vers%C3%A3o-1.1.1-blue)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)
![Linux | WSL2](https://img.shields.io/badge/plataforma-Linux%20%7C%20WSL2-lightgrey)
[![Licença MIT](https://img.shields.io/badge/licen%C3%A7a-MIT-green)](LICENSE)

**[Português](#português)** · **[English](#english)**

```mermaid
flowchart LR
    A["FASTQ pareados<br/>R1 + R2"] --> B["Filtro (minimap2 2.28)<br/>hospedeiro · mitocôndria<br/>contaminantes · PhiX"]
    B --> C["Montagem<br/>(MEGAHIT 1.2.9)"]
    C --> D["contigs ≥ 200 pb"]
    C --> E["fragmentos ≥ 50 pb"]
    C --> F["pares não montados"]
    D & E & F --> G["RESUMO.txt<br/>conta fechada de cada par"]
```

---

## Português

O Gene-In Builder prepara leituras Illumina **pareadas** de uma amostra para a busca de vírus em **baixa cobertura**.
Ele faz três coisas:

1. tira os pares que vêm do hospedeiro e de contaminantes;
2. monta o que sobra com o MEGAHIT;
3. entrega os contigs, os fragmentos curtos e os pares que não montaram, com a conta de cada par fechada no
   `RESUMO.txt`.

A saída é a entrada do [Gene-In](docs/manual.md#entrega-ao-gene-in), ou de qualquer programa que organize candidatos virais para
revisão. Serve para qualquer vírus e qualquer hospedeiro: você escolhe o genoma a remover.

### Destaques

- **Nada descartado em silêncio.** Cada par de entrada termina em uma destas categorias:
  - removido (com a porcentagem de cada índice);
  - montado;
  - entregue como não montado.

  O RESUMO confere a soma e declara o acesso e o checksum de cada referência usada.
- **Genomas prontos do NCBI.** `genein-builder catalogo porco` baixa o genoma por HTTPS, confere o md5 e cria o índice.
  O catálogo traz porco, bovino, galinha, humano (T2T ou GRCh38), cão, cavalo, ovino e UniVec_Core. A mitocôndria fica
  num índice próprio, com linha própria no RESUMO.
- **Cabe na máquina que você tem.** O índice é dividido em partes pela memória livre. Os portões de memória e de disco
  recusam antes de começar, não no meio.
- **Fezes e swab.** O índice bacteriano mascarado (`--preservar`) mantém as leituras de fagos e vírus que um índice
  comum removeria.
- **Uma corrida inteira de uma vez.** `lote` acha os pares R1/R2 de uma pasta e lê a `SampleSheet.csv`; `tela` abre
  menus no próprio terminal.
- **Rastreável.** O `manifesto_execucao.json` e o `resumo.json` registram versões, comando, referências e contas.

**O que ele não faz:** não identifica vírus, não classifica e não faz diagnóstico. Também não corta adaptadores nem
filtra qualidade; faça isso antes, com o fastp, por exemplo.

### Instalação

Nunca usou terminal, ou o computador não tem nada instalado (nem WSL, nem conda)? Siga o
[passo a passo de instalação](INSTALACAO.md).

Execute os comandos abaixo no terminal do Linux x86_64 ou do Ubuntu no WSL2.

```bash
cd ~
git clone --branch genein-builder-1.1.1 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

O repositório é público. Você pode baixar o Builder sem conta no GitHub.

O `instalar.sh` não pede senha de administrador nem exige conda. Ele baixa o minimap2 2.28 e o MEGAHIT 1.2.9 oficiais,
conferidos pelo SHA-256, ou usa o conda, se você já tiver. Depois cria o comando `genein-builder` e roda
`genein-builder conferir`.

Requisitos e outros caminhos de instalação estão no [manual](docs/manual.md#requisitos).

Se o instalador pedir para atualizar o `~/.bashrc`, aperte **Enter**. Abra outro terminal e rode
`genein-builder --version`. A versão esperada é `genein-builder 1.1.1`.

### Uso rápido

```bash
# exemplo que vem no repositório (PCV2, 59 pares)
genein-builder run -1 ~/genein-builder/exemplos/pcv2_pequeno/R1.fq.gz -2 ~/genein-builder/exemplos/pcv2_pequeno/R2.fq.gz -o /tmp/exemplo_saida

# sua amostra, com o genoma do hospedeiro baixado do NCBI
genein-builder catalogo porco -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o saida --hospedeiro ~/genein_indices/porco -t 4

# uma corrida inteira
genein-builder lote --pasta corrida/ -o saidas_corrida --hospedeiro ~/genein_indices/porco -t 4

# menus no terminal
genein-builder tela
```

### Saídas principais

| Arquivo | O que é |
|---|---|
| `RESUMO.txt` | Leia primeiro: `STATUS`, alertas, pares removidos por referência, o que foi produzido e a conferência de que nenhum par se perdeu |
| `fragmentos/fragmentos.fasta` | tudo o que foi montado com 50 pb ou mais, contigs incluídos |
| `contigs.fasta` | só os montados com 200 pb ou mais |
| `nao_montadas_R1.fq.gz`, `_R2` | pares que passaram pelo filtro e não estão inteiros nos fragmentos |
| `resumo.json`, `manifesto_execucao.json` | o mesmo, para programas |

Lista completa no [manual](docs/manual.md#saídas).

### Estado da validação

O que foi medido e o que não foi:

- O programa só foi avaliado com **dados simulados**. Ainda não foi validado em amostras reais com resultado
  conhecido.
- Os limiares do filtro e dos fragmentos são escolhas do programa, não validação biológica.
- O alerta de remoção acima de 99% é um limiar convencional, não calibrado.
- Se o Gene-In identifica mais vírus com a saída do Builder do que sem ela não foi medido.

Detalhes nas [Limitações](docs/manual.md#limitações).

### Documentação

- [Manual completo](docs/manual.md): uso, opções, saídas, erros comuns e limitações.
- [CHANGELOG](CHANGELOG.md), [SECURITY](SECURITY.md) (inclui o uso de rede) e [CONTRIBUTING](CONTRIBUTING.md).
- [Entrega ao Gene-In](docs/manual.md#entrega-ao-gene-in).

### Citação e licença

Se usar o Builder, cite-o pelo [CITATION.cff](CITATION.cff) e registre a versão e o commit de cada execução (o
`manifesto_execucao.json` traz os dois quando o programa vem de um clone do git). Cite também o minimap2 (Li 2018,
[10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)) e o MEGAHIT (Li et al. 2015,
[10.1093/bioinformatics/btv033](https://doi.org/10.1093/bioinformatics/btv033)).

O Builder usa a licença [MIT](LICENSE). O minimap2 (MIT) e o MEGAHIT (GPL-3.0-or-later) são chamados como programas
externos e não vêm junto com ele.

---

## English

Gene-In Builder prepares **paired-end** Illumina reads from one sample for **low-coverage** virus discovery. It does
three things:

1. removes host and contaminant pairs;
2. assembles the rest with MEGAHIT;
3. delivers contigs, short fragments and unassembled pairs, with every pair accounted for in `RESUMO.txt`.

Its output feeds Gene-In, or any tool that organizes viral candidates for review. It works for any virus and any host:
you choose the genome to remove.

### Highlights

- **Nothing is dropped silently.** Each input pair ends up in one of these categories:
  - removed (with a percentage per index);
  - assembled;
  - delivered as unassembled.

  The summary checks the total and records the accession and checksum of every reference used.
- **Ready-made NCBI genomes.** `genein-builder catalogo porco` (pig) downloads the genome over HTTPS, verifies its md5
  and builds the index. The catalog has pig, cattle, chicken, human (T2T or GRCh38), dog, horse, sheep and
  UniVec_Core. Mitochondria get their own index and their own line in the summary.
- **Fits the machine you have.** The index is split into parts by available memory. Memory and disk gates refuse before
  starting, not halfway through.
- **Faecal and swab samples.** A masked bacterial index (`--preservar`) keeps phage and virus reads that a plain index
  would remove.
- **A whole run at once.** `lote` finds the R1/R2 pairs in a folder and reads `SampleSheet.csv`; `tela` opens menus in
  the terminal.
- **Traceable.** `manifesto_execucao.json` and `resumo.json` record versions, command, references and counts.

**What it does not do:** it does not identify viruses, classify them or make diagnoses. It does not trim adapters or
filter by quality either; do that first, with fastp for example.

### Installation

See the [step-by-step installation guide](INSTALACAO.md) (in Portuguese) for help setting up WSL2.
You can download the public release without a GitHub account.

Run these commands in a Linux x86_64 terminal or in Ubuntu on WSL2.

```bash
cd ~
git clone --branch genein-builder-1.1.1 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

The installer needs neither administrator rights nor conda. It downloads the official minimap2 2.28 and MEGAHIT 1.2.9
binaries, checked by SHA-256, or uses conda if you already have it. It then creates the `genein-builder` command and
runs `genein-builder conferir` to check the setup.

If the installer asks to update `~/.bashrc`, press **Enter**. Open a new terminal and run
`genein-builder --version`. You should see `genein-builder 1.1.1`.

### Quick start

```bash
# bundled example (PCV2, 59 pairs)
genein-builder run -1 ~/genein-builder/exemplos/pcv2_pequeno/R1.fq.gz -2 ~/genein-builder/exemplos/pcv2_pequeno/R2.fq.gz -o /tmp/example_out

# your sample, with the host genome from NCBI
genein-builder catalogo porco -t 4
genein-builder run -1 R1.fq.gz -2 R2.fq.gz -o out --hospedeiro ~/genein_indices/porco -t 4

# a whole sequencing run
genein-builder lote --pasta run_folder/ -o run_out --hospedeiro ~/genein_indices/porco -t 4
```

Commands, options and messages are in Portuguese. `genein-builder COMMAND -h` lists the options. The full
[manual](docs/manual.md) is in Portuguese.

### Main outputs

| File | Contents |
|---|---|
| `RESUMO.txt` | Read first: status, alerts, pairs removed per reference, what was produced, and a check that no pair was lost |
| `fragmentos/fragmentos.fasta` | everything assembled at 50 bp or longer, contigs included |
| `contigs.fasta` | assembled sequences of 200 bp or longer |
| `nao_montadas_R1.fq.gz`, `_R2` | pairs that passed the filter but are not fully contained in the fragments |
| `resumo.json`, `manifesto_execucao.json` | the same, machine-readable |

### Validation status

What has and has not been measured:

- The program has been evaluated on **simulated data only**. It has not yet been validated on real samples with a
  known answer.
- The filter and fragment thresholds are design choices, not biological validation.
- The 99% removal alert is a conventional threshold, not calibrated.
- Whether Gene-In identifies more viruses with Builder output than without it has not been measured.

### Citation and license

If you use Gene-In Builder, cite it through [CITATION.cff](CITATION.cff) and record the version and commit of each run
(`manifesto_execucao.json` holds both when the program comes from a git clone). Please also cite minimap2 (Li 2018,
[10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)) and MEGAHIT (Li et al. 2015,
[10.1093/bioinformatics/btv033](https://doi.org/10.1093/bioinformatics/btv033)).

Released under the [MIT license](LICENSE). minimap2 (MIT) and MEGAHIT (GPL-3.0-or-later) are called as external
programs and are not distributed with it.
