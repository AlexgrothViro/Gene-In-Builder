# Security policy

## Reporting a vulnerability

Please do **not** open a public issue for a security problem. Use GitHub's private reporting instead: on the repository page, open **Security → Report a vulnerability**. You will get an answer there; please allow up to 14 days.

Useful details: the version or commit (`genein-builder --version`), the operating system (Linux, or Windows with WSL2), how to reproduce the problem, and what an attacker could do with it.

## Scope

Gene-In Builder runs locally, without a server. `run`, `lote` and `indice` do not use the network. Two parts do: `genein-builder catalogo` (and `indice --preservar-refseq`) download genomes from the NCBI FTP server, and `instalar.sh` downloads minimap2, MEGAHIT and, if asked, Miniforge from GitHub. Downloads go over HTTPS only (redirects to another origin or to plain http are refused), have a size ceiling and are checked: the installer's files and UniVec_Core against SHA-256 values fixed in the code, the curated mitochondria (embedded in the package) against an MD5 of the sequence, and NCBI genomes against the `md5checksums.txt` published in the same NCBI folder. That last check detects a corrupted or truncated download, not a tampered server. Reports about the command line, the handling of input files (FASTQ, FASTA, indexes), the downloads and the writing of the output folder are in scope. Scientific limitations (for example sensitivity on real samples) are not security issues; please open a normal issue for them.

## Supported versions

Only the latest release receives security fixes.

---

# Política de segurança (PT)

O `catalogo` e o `instalar.sh` usam a rede (só HTTPS, com teto de tamanho e checksum; o md5 dos genomas vem do próprio NCBI e protege contra download corrompido, não contra servidor adulterado); `run`, `lote` e `indice` não usam. Não abra uma issue pública para um problema de segurança. Use o relato privado do GitHub: na página do repositório, **Security → Report a vulnerability**. Informe a versão ou o commit (`genein-builder --version`), o sistema (Linux ou Windows com WSL2), como reproduzir e o que um atacante conseguiria fazer. Só a release mais recente recebe correções de segurança.
