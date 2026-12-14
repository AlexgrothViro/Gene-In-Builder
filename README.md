# Gene-In Builder

[![CI](https://github.com/AlexgrothViro/Gene-In-Builder/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/AlexgrothViro/Gene-In-Builder/actions/workflows/ci.yml)
[Versão 1.1.2](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.2) · [Instalação](INSTALACAO.md) · [Manual](docs/manual.md) · [Histórico](CHANGELOG.md) · [English](#english)

O **Gene-In Builder** é um software independente para processamento de leituras Illumina pareadas e montagem metagenômica *de novo*. Processa amostras individuais ou lotes e exporta sequências e tabelas em FASTA, FASTQ e TSV. Os arquivos podem ser utilizados em análises externas. A integração com o Gene-In é opcional.

## Instalação

Plataformas suportadas nesta distribuição — Linux x86_64 e Ubuntu em WSL2 no Windows. No Windows, abra o **Ubuntu** antes de executar os comandos. O [guia de instalação](INSTALACAO.md) inclui a configuração do WSL2, o pacote sem Git e a atualização de instalações anteriores.

Para uma instalação nova, execute no terminal Linux:

```bash
cd ~
git clone --branch genein-builder-1.1.2 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

Em um novo terminal, confira a versão e as dependências e abra a interface interativa.

```bash
genein-builder --version
genein-builder conferir
genein-builder tela
```

A versão esperada é `genein-builder 1.1.2`. O programa utiliza Python 3.11 ou superior, minimap2 2.28 e MEGAHIT 1.2.9. Consulte o [exemplo de verificação](INSTALACAO.md#verificação-funcional) e a [referência de comandos](docs/manual.md#opções).

## Produtos e interpretação

| Arquivo | Conteúdo |
|---|---|
| `RESUMO.txt` | Estado da execução, balanço dos pares, referências e alertas |
| `contigs.fasta` e `contigs.tsv` | Contigs de comprimento ≥ 200 pb e estatísticas correspondentes |
| `fragmentos/fragmentos.fasta` e `fragmentos/fragmentos.tsv` | Fragmentos ≥ 50 pb, incluindo os contigs |
| `nao_montadas_R1.fq.gz` e `nao_montadas_R2.fq.gz` | Pares retidos que não satisfazem o critério de alinhamento de ambas as leituras |
| `resumo.json` e `manifesto_execucao.json` | Métricas estruturadas, parâmetros, versões e estado da execução |

**Os contigs são um subconjunto dos fragmentos.** Por exemplo, 14 contigs e 10 fragmentos curtos correspondem a 24 fragmentos no total. A cobertura de *k*-mers e a profundidade de alinhamento por posição são medidas distintas. O [manual](docs/manual.md#como-interpretar-o-relatório) descreve os denominadores e os critérios de classificação.

## Compatibilidade

| Componente | Compatibilidade com o Builder 1.1.2 |
|---|---|
| Uso independente | Disponível nesta versão. O Motor e o Desktop são opcionais. |
| [Gene-In 2.1.0](https://github.com/AlexgrothViro/Gene-In/releases/tag/v2.1.0) | Aceita saídas até o Builder 1.1.1. |
| [Desktop Windows 0.2.0](https://github.com/AlexgrothViro/GENE-IN-Desktop-Windows/releases/tag/v0.2.0) | Inclui o Builder 1.1.1. A instalação independente não atualiza a cópia integrada. |
| Motor 2.1.1 e Desktop 0.2.1 | Suporte previsto. Essas versões ainda não foram publicadas na data desta edição. |

Para fluxos que exigem as versões 2.1.0 ou 0.2.0, mantenha o [Builder 1.1.1](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.1). Preserve os identificadores de versão e o [diretório de resultados completo](docs/manual.md#entrega-ao-gene-in).

## Escopo científico

Os testes com dados simulados verificam o funcionamento do software. A sensibilidade e a especificidade em amostras reais com resultados conhecidos ainda não foram estabelecidas. O Builder não realiza diagnóstico, classificação taxonômica, remoção de adaptadores ou controle de qualidade das bases. Consulte as [limitações](docs/manual.md#limitações).

## Citação e licença

Cite o software conforme [CITATION.cff](CITATION.cff). Registre a versão, o commit ou o SHA-256 do pacote, os parâmetros, as referências e as versões das dependências.

- minimap2 — Li, 2018. [DOI 10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
- MEGAHIT — Li et al., 2015. [DOI 10.1093/bioinformatics/btv033](https://doi.org/10.1093/bioinformatics/btv033).

O Builder é distribuído sob a [licença MIT](LICENSE). O minimap2 e o MEGAHIT são executáveis externos, sujeitos às respectivas licenças.

[Contribuições](CONTRIBUTING.md) · [Segurança](SECURITY.md) · [Código de conduta](CODE_OF_CONDUCT.md)

---

## English

**Gene-In Builder 1.1.2** is standalone software for paired-end Illumina read processing and *de novo* metagenomic assembly. It supports single samples and batches. FASTA, FASTQ and TSV outputs can be used independently of Gene-In.

**Installation.** Use Linux x86_64 or Ubuntu under WSL2. Run the [installation commands](#instalação) in a Linux terminal. Open a new session and run `genein-builder conferir` to verify dependencies. The interactive menu (`genein-builder tela`), command help and [manual](docs/manual.md) are in Portuguese.

**Outputs.** Contigs ≥ 200 bp are included in the set of fragments ≥ 50 bp. Do not add the two counts. The execution manifest records run status and provenance. Read-pair accounting uses a post-assembly alignment criterion.

**Compatibility.** Gene-In 2.1.0 and Desktop 0.2.0 support Builder versions up to 1.1.1. Retain [Builder 1.1.1](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.1) for these workflows. Support for 1.1.2 is planned for Gene-In 2.1.1 and Desktop 0.2.1. Neither was released at the time of this publication.

**Scope.** Simulated data support functional testing. Diagnostic performance on real samples has not been established. The software does not provide taxonomic classification or diagnosis.

**Citation.** See [CITATION.cff](CITATION.cff) and the [dependency references](#citação-e-licença). Record the software version, source revision or archive checksum, parameters and reference identifiers.
