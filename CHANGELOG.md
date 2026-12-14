# Mudanças

## 1.1.1 — 10/12/2026 (candidata, sem tag)

Correções do parecer do painel crítico de 10/12/2026. Os limiares do filtro, da montagem e da máscara não mudam, e
os produtos são os mesmos da 1.1.0 (`pcv2_pequeno`: 14 contigs, 10 fragmentos de 50–199 pb, 0 restritos, 59 pares,
PhiX 0/59). Mudam o número de versão gravado (`resumo.json`, `manifesto_execucao.json`, RESUMO) e algumas recusas,
que passam a vir antes e com o que fazer. Os consumidores (Motor e Desktop) precisam aceitar `1.1.1`
explicitamente, como fizeram com a 1.1.0.

- **Empacotamento:** `license = { text = "MIT" }` no `pyproject.toml` (a forma SPDX da PEP 639 quebrava o
  `pip install --no-build-isolation` com setuptools < 77, como o 68.1.2 do Ubuntu 24.04). Conferido com setuptools
  68.1.2, 76.1.0 e 84.2.1: instala, e os `dados/*.fna.gz` vão para o site-packages. O setuptools ≥ 77 avisa que a
  tabela está obsoleta (fim anunciado para 2027-02-18).
- **`INSTALACAO.md`** pelo caminho simples (`./instalar.sh` e o atalho **Gene-In Builder**), como o README; o conda
  à mão ficou como alternativa.
- **Caminho com espaço ou acento** (`Área de Trabalho`, `Amostras João`): a `tela` recusa já na escolha do R1, do
  R2, da pasta de amostras ou da pasta de saída; `lote --listar` mostra `ATENÇÃO` e o `lote` recusa antes de criar a
  saída; a mensagem diz quais caracteres atrapalham e o que fazer (mover ou renomear a pasta), sem "ASCII" nem
  "metacaracteres". A restrição do MEGAHIT continua.
- **`.FASTQ.GZ` em maiúsculas** lido como gzip também na leitura, na estimativa de disco, nas lanes juntadas e no
  nome sugerido do genoma (antes: `utf-8 codec can't decode byte 0x8b`).
- **Máscara (`--preservar`):** `n` minúsculo que já estava na referência não conta mais como base nova mascarada em
  `bases_mascaradas`; referência com duas sequências de mesmo nome (primeiro token do cabeçalho) é recusada antes de
  criar o índice, porque a máscara de uma iria para a outra. A receita (janelas de 150 pb a cada 25 pb, `-x sr`, até
  10 rodadas) não muda.
- **Portões antes de gravar:** `catalogo --partes N` maior que as sequências do `assembly_report.txt` é recusado
  antes de baixar o genoma; `lote --juntar-lanes` confere o espaço do R1 e do R2 juntos antes de gravar o R1.
- **Textos:** `--help` da `tela` e do `conferir`, "Ver o resultado" numa pasta sem saída e o erro do `instalar.sh`
  com acento no caminho (agora com os comandos, inclusive o `sudo` do `/opt`). `instalar.sh` sem avisos do
  shellcheck.
- **Instalação:** `INSTALACAO.md` cria `~/amostras` antes de copiar e explica as aspas para caminhos do Windows com
  espaço ou acento; `instalar.sh --conda` recusa, antes de criar o comando, um ambiente conda em caminho com acento
  ou espaço (antes só aparecia no `run`).
- **Testes:** os 3 de `test_unidades.py` que pediam o minimap2 no PATH passam sem ele (`phix=False`); novos testes
  de empacotamento (wheel e sdist com os dados) e de cada correção.

## 1.1.0 — 09/12/2026

Primeira versão consolidada da série 1.1. Os limiares do filtro e da montagem não mudam.
O que entra no filtro por padrão e a saída mudam: PhiX, índice próprio da mitocôndria, RESUMO quando o filtro remove
tudo e coluna `avisos` no `lote.tsv`. Por isso a versão sobe para 1.1.0, e os consumidores (Motor `2.1.0` e Desktop `0.2.0`) passam a aceitá-la explicitamente.

### Empacotamento e documentação

- `MANIFEST.in` incluído no pacote-fonte (`sdist`) e expressão SPDX `MIT` (`license = "MIT"`, `license-files = ["LICENSE"]`) em `pyproject.toml`.
- `INSTALACAO.md`: guia passo a passo para computador sem ferramentas prévias (WSL2, Miniforge, login no GitHub enquanto o repositório for privado, teste e atualização) e links no `README.md`.

### Revisão antes da liberação

Limiares do filtro e da montagem não mudam. Mudam: a mitocôndria do hospedeiro no `catalogo` (índice próprio, por
padrão), o RESUMO quando o filtro remove tudo, as colunas do `lote.tsv` e os portões do `indice`/`catalogo`.

- **`lote` não rotula mais pela posição na planilha**: o nome do `SampleSheet.csv` só vale quando o `Sample_ID` ou o
  `Sample_Name` da linha do número S casa com o prefixo do arquivo; se não casar, o nome vem do arquivo e o aviso vai
  ao terminal e à nova coluna `avisos` do `lote.tsv`. A planilha da pasta de cima não é mais usada. Planilha UTF-16 é
  lida; binária ou sem `[Data]` vira aviso; `Sample_ID` repetido com outro nome vira aviso; acento sai da letra.
- **Portão de disco do `catalogo`** pelos comprimentos do `assembly_report.txt`, **antes** de baixar o genoma:
  `.gz` + FASTA + cópia em partes + índice a 3,5 bytes por base, com folga de 20% (antes, 6× o `.gz`: na galinha,
  previa 1,96 GB e o pico foi 4,59 GB). O portão de memória também corre antes do download.
- **`indice` e `catalogo` conferem o disco sem `--preservar`** e, se a construção falha ou é interrompida, apagam a
  pasta nova (antes ficava `partes/` pela metade). A previsão de disco do `--preservar` usa a mesma conta do índice.
- **Mitocôndria por espécie, por padrão** (`catalogo --sem-mito` desliga): índice próprio `mito.mmi` (registrado e
  conferido no `indices.json`), com linha própria no RESUMO (`removidos por alinhar a mitocôndrio do hospedeiro`). Da
  montagem, quando está no FASTA do RefSeq (sai do índice nuclear, sem duplicar: GRCh38, bovino, galinha, cavalo,
  ovino); RefSeq curado embutido quando a montagem só a declara no GenBank (humano T2T: NC_012920.1; porco:
  NC_000845.1), conferido pelo md5 da sequência; sem curada (cão), segue sem ela, com aviso.
- **Alerta de remoção**: o texto diz "limiar convencional, não calibrado em dado real"; no `lote`, com 5 ou mais
  amostras, aviso para a amostra acima da mediana do lote por mais de 3 MAD (sem piso fixo; MAD zero não avisa).
- RESUMO: o portão de memória do filtro com só o PhiX diz `NÃO APLICADO (só o PhiX embutido, 5386 pb)`, não "sem
  filtro"; a memória de um programa externo igual à do próprio programa é marcada como herdada no fork.
- **Filtro que remove 100%**: além do código `1` e do `estado: falhou`, grava `RESUMO.txt` e `resumo.json` com
  `STATUS: falhou`, a conta fechada e sem produtos de montagem; o `lote.tsv` traz os pares de entrada e removidos.
- `catalogo`: diz quantas sequências ficaram no índice, não só quantas saíram.
- Segurança dos downloads: só HTTPS e só do servidor do NCBI (redirecionamento para outra origem ou para http é
  recusado); teto de tamanho no download e no FASTA descomprimido (pelo `assembly_report.txt`); o `.parcial` é criado
  0600 sem seguir link e apagado em qualquer falha; o cache do RefSeq viral é reconferido pelo md5 a cada uso (o
  trocado é baixado de novo), com aviso de tamanho e lugar antes de baixar; as mensagens dizem "md5 publicado pelo
  NCBI" em vez de "oficial". SECURITY.md diz o que usa a rede.
- `instalar.sh`: `curl --proto '=https' --proto-redir '=https'` (e `wget --https-only`); extração conferida membro a
  membro no Python 3.11.0–3.11.3 (sem o filtro `data`); o shebang do MEGAHIT é trocado sem `sed` (caminho com `|` ou
  `&`); pergunta antes de mexer no `~/.bashrc` (sem terminal, não mexe); chama o `powershell.exe` pelo caminho
  completo e o `.bat` chama `%SystemRoot%\System32\wsl.exe`.
- `tela`: o valor sugerido de um campo vem selecionado (colar um caminho absoluto substitui, sem Ctrl+U); títulos e
  rodapés cortados terminam em "…" e o rodapé mantém o "Esc volta"; a ajuda não cobre mais o rodapé em 60×16; na
  pergunta das lanes, `n` segue sem juntar e Esc volta; o comando aparece inteiro em Executando e Terminou; Esc no
  formulário do catálogo volta à lista; uma confirmação só antes de rodar; campo da mitocôndria no catálogo; um
  `tela.json` com tipos errados não derruba a tela.
- Textos: `--help` lista as opções novas e manda ver `COMANDO -h`; `--version` e os erros do argparse em português;
  a ajuda de `--contaminantes` diz que o PhiX já vem embutido; `catalogo phix` explica que ele já vem; a dica
  `--hospedeiro` sai com aspas quando precisa; sequências de controle de terminal aparecem escapadas nas mensagens
  de erro; `--controle-negativo` com quebra de linha ou caractere de controle é recusado.
- Memória e partes: a sugestão de `--partes` usa a mesma folga de 80% da escolha automática; com partes automáticas,
  a mensagem não cita um `--partes` que o usuário não passou; o `indice` avisa que mais partes deixam o `run` mais
  lento.
- Robustez: FASTA de proteína ou só N é recusado no `indice`; R1/R2 trocados (pelo cabeçalho) dão aviso; FASTQ sem
  par ganha linha `fora_sem_par` no `lote.tsv`; `indices.json` sem índices é recusado; a pasta de saída do Builder
  dentro da pasta das amostras não vira amostra; `.gz` truncado sai com código `2` (antes `1`); `-o` numa pasta sem
  permissão ou abaixo de um arquivo é erro de uso (código `2`), sem `[Errno]`.
- Interrupção: Ctrl+C no `indice`/`catalogo` apaga a pasta incompleta e a mensagem não cita manifesto; no `run`,
  `intermediarios/` sai (fica `logs/`); no `lote`, as amostras que não começaram ficam no `lote.tsv` como
  `nao_iniciada`.
- WSL: aviso quando `-o` fica em `/mnt/x`.
- README: `--sem-conda`, `humano-grch38` na lista da `tela`, tabela de opções sem "os dois", mitocôndria por espécie,
  `lote.tsv`, novas mensagens de erro.

### PhiX, catálogo, `tela`, `lote` e instalador

Limiares do filtro e da montagem não mudam. Muda o que entra no filtro por padrão (o PhiX) e o que acontece quando o
filtro remove tudo; com `--sem-phix` e sem índice, os produtos são os mesmos da 1.0.2.

- **Filtro que remove 100% dos pares é falha**: nada sobra para o MEGAHIT, o `run` sai com código `1`, o manifesto
  fica `estado: falhou` (e `status: falhou`, sem string nova de STATUS para o Gene-In) e o `lote.tsv` marca `falhou`,
  com quanto cada índice removeu. Antes, terminava com `sem_registros` e código `0`.
- Acima de 99% removido (sem chegar a 100%): só alerta, no terminal, no RESUMO (bloco `ALERTAS`) e no `resumo.json`
  (`alertas`); código `0`.
- **PhiX embutido** (phiX174, GCF_000819615.1 / NC_001422.1, md5 oficial do NCBI conferido a cada uso) entra como
  último contaminante em toda execução, com porcentagem própria no RESUMO; `--sem-phix` desliga (Microviridae). Sem
  índice do usuário, os portões de memória da montagem continuam antes de criar a saída.
- RESUMO e `resumo.json` declaram em toda execução as referências usadas no filtro (acesso, FASTA, md5 ou SHA-256,
  sequências tiradas, mitocôndrio, FASTA preservados) e o controle negativo (`--controle-negativo`; sem ele,
  "nenhum controle negativo declarado").
- `--remocao-esperada MIN,MAX` (vazio por padrão): fora da faixa, alerta.
- `genein-builder catalogo [NOME]`: baixa do FTP do NCBI (pasta com o nome completo) o porco, bovino, galinha, humano
  (T2T-CHM13v2.0 por padrão; GRCh38.p14 como alternativa), cão, cavalo, ovino ou o UniVec_Core, confere o md5 do
  `md5checksums.txt` (UniVec_Core: SHA-256 guardado), tira loci alternativos e patches pelo `assembly_report.txt`,
  diz se o mitocôndrio está no FASTA (não acrescenta) e cria o índice em `~/genein_indices/NOME`.
- `indice` e `catalogo`: `--partes` automático pela memória livre quando não é dado (`partes_automatico` no
  `indices.json`); `--preservar-refseq` usa o RefSeq viral inteiro da release atual (md5 do catálogo da release, em
  cache). O `indices.json` ganha `origem` (FASTA, SHA-256 ou acesso e md5, preservados).
- `tela`: catálogo em "Preparar um genoma para remover"; campos Remover o PhiX, Controle negativo e Remoção esperada;
  o resultado de uma execução que falhou mostra o motivo; listas longas rolam e textos longos terminam em "…" na
  janela mínima (60×16).
- README: retrovírus endógenos (a máscara preserva as leituras, mas não distingue endógeno de exógeno nem garante a
  detecção).

- `genein-builder tela`: menus dentro do próprio terminal (curses, da biblioteca padrão do Python; sem navegador,
  sem porta e sem dependência nova) para montar o `run` e o `indice`, escolher arquivos num navegador de pastas, ver
  o comando antes de rodar, acompanhar a etapa pelo manifesto, cancelar e abrir o `RESUMO.txt`. A tela roda o próprio
  `genein-builder` num processo filho: validações, portões, mensagens e manifesto são os da linha de comando. Cancelar
  ou fechar o terminal manda um único SIGTERM ao filho, que encerra o minimap2 e o MEGAHIT e grava
  `estado: interrompido`.
- `instalar.sh`: instala com um comando, sem senha e sem conda obrigatório. Sem conda, usa o Python do sistema
  (3.11 ou mais novo) e baixa os binários oficiais do minimap2 2.28 e do MEGAHIT 1.2.9, conferidos pelo SHA-256; com
  conda, usa o `environment.yml`; sem nenhum dos dois, instala o Miniforge depois de perguntar. Cria o comando
  `genein-builder` em `~/.local/bin` (sem `conda activate`), um atalho que abre a `tela` com dois cliques e roda
  `genein-builder conferir` no fim. `--remover` desfaz.
- `genein-builder conferir`: o minimap2, o MEGAHIT, a memória e as CPUs fora da `tela`; código 2 se falta um programa.
- Ferramenta ausente ou de outra versão: um único erro lista todas, e diz o que fazer sem supor mamba (`instalar.sh`
  ou `conda activate genein-builder`).
- `tela`: menu sem nome de comando nos rótulos e com a descrição da opção marcada; Esc no rodapé; conferência do
  minimap2 e do MEGAHIT ao abrir, com aviso no menu; resultado em linguagem simples (STATUS explicado, pares em
  `x/y (z%)`, sequências entregues, onde está cada arquivo) antes do `RESUMO.txt`.
- `pyproject.toml`: extra `[dev]` com o pytest; a suíte roda da pasta do repositório sem `pip install`.
- README: `instalar.sh` como caminho principal; Python 3.11 ou mais novo (a suíte passa no 3.11 e no 3.13).
- `genein-builder lote`: acha os pares R1/R2 de uma pasta (Illumina `_S1_L001_R1_001`, `_R1`, `.R1`, `_read1`, `_1`;
  até duas subpastas) e roda o `run` em cada um, um por vez, com os mesmos índices; uma pasta por amostra e
  `lote.tsv`. Usa os nomes do `SampleSheet.csv`, ignora `Undetermined`, avisa de pastas de MinION, junta as lanes só
  com `--juntar-lanes`, aceita caminho do Windows. Uma amostra recusada não para as outras.
- `tela`: "Montar amostras" aceita uma pasta (tabela com caixas e o `lote`) ou um R1 (o `run`); o `indice` sugere o
  `--partes` pela memória da máquina; o campo do hospedeiro lista os índices já criados; montar sem hospedeiro pede
  confirmação; o navegador mostra só pastas e os arquivos do tipo pedido (`t` mostra todos) e escolhe também a pasta
  de saída; caminho colado do Windows vira `/mnt/...`, com aviso de OneDrive e de rede.
- Quando nada é montado porque o filtro removeu todos os pares, o aviso do `run`, do `lote` e da `tela` diz quanto
  cada índice removeu e lembra que o índice deve ser o do hospedeiro, nunca o do vírus (agora com código `1`, acima).
- Sem `SampleSheet.csv`, o número S do Illumina fica no nome (`porco_S1`, `porco_S2`). A `tela` pede confirmação
  antes de tirar um índice da lista e avisa quando o hospedeiro fica vazio; avisos longos quebram em até três linhas;
  os avisos só informativos do lote (MinION, Undetermined) saem como `Obs.` em amarelo. O `instalar.sh` mostra cada
  SHA-256 conferido. Os testes acham o minimap2 e o MEGAHIT do `instalar.sh` sem conda.
- Correções: a sugestão do R2 errava em `x_R1_1.fq.gz` (procurava `x_R1_2`) e não reconhecia `read1.fq.gz`; Del
  numa lista de índices apagava todos (agora tira o último); o README anterior mandava clonar a tag `genein-builder-1.0.2`
  antes da criação das tags de release.

## 1.0.2 — 02/12/2026

Limiares, filtro e montagem não mudam: com as mesmas entradas, os produtos são os mesmos da 1.0.1.

- `indice`: antes de criar a pasta, confere se o `minimap2 -d` da maior parte cabe na memória disponível (o menor entre
  `MemAvailable` e o limite do cgroup) e, se não couber, recusa dizendo o menor `--partes` que cabe. Antes, um genoma
  grande num WSL de 8–16 GB fazia o kernel matar o minimap2 sem explicação. A estimativa (7 bytes por base + 200 MB)
  vem de cinco medidas em genomas aleatórios de 25 a 400 Mb (pico de 6,6 a 8,4 bytes por base; 2,76 GB para 400 Mb),
  numa máquina; é envoltória, não teto garantido.
- No Windows sem WSL, o `genein-builder` sai com código 2 e diz para rodar pelo WSL2, em vez de falhar ao importar
  módulos de Linux (PR #59).
- README: a entrega ao motor Gene-In 2.0.2 passa a ser `genein run --builder-dir` (o motor ganhou essa entrada), no
  lugar do coletor chamado à mão; as leituras não montadas entram inteiras a partir de 20 pb, como no Desktop. Duas sobras de código (uma f-string sem campo, um import) removidas.

## 1.0.1 — 01/12/2026

Correções da revisão de QA de 01/12/2026, antes da publicação. Limiares, filtro e montagem não mudam: com as mesmas
entradas, os produtos são os mesmos da 1.0.0.

- Índice cortado ou trocado: o `indice` grava em `indices.json` o tamanho e o SHA-256 de cada parte, e o `run`
  confere antes de criar a saída, também quando uma parte `.mmi` é passada direto (sem a pasta) e o `indices.json`
  ao lado a registra. Antes, um `.mmi` cortado em 90% (cópia interrompida) era aceito e o filtro deixava
  passar 63,8% dos pares do hospedeiro sem aviso. Índices anteriores, sem a conferência, seguem com um aviso.
- Interrupção: Ctrl+C, SIGTERM e terminal fechado encerram também o MEGAHIT e o minimap2 (cada um roda no seu grupo
  de processos) e o manifesto fica `estado: interrompido`, em vez de `em_execucao` com o MEGAHIT órfão. Sai com
  código 130, sem traceback.
- Memória: o portão usa o menor entre `MemAvailable` e o que cabe no limite do cgroup (`memory.max`), em vez de só o
  da máquina; antes, com 300 MB de limite, o portão via 11 GB e o minimap2 era morto pelo kernel.
- Erros de sistema (pasta sem permissão, `indices.json` ilegível, gzip corrompido) viram uma mensagem curta, sem
  traceback.
- README: instalação pela tag pública, sem `gh auth`; requisitos de memória e disco; a seção "Entrega ao Gene-In"
  descreve o Desktop 0.1.8 e o caminho manual do motor 2.0.2 (testado mecanicamente), sem a recusa "3.0.0b1", que
  não existe no código. CI com actions fixadas por SHA; `CITATION.cff`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md` e
  `SECURITY.md`.

## 1.0.0 — 17/11/2026

Primeira versão publicada. Reúne todo o trabalho das versões de desenvolvimento 3.0.0a1, 3.0.0b1, 3.0.0b2 e
3.0.0rc1 (listadas abaixo, nunca publicadas). O código é o da 3.0.0rc1 (`8574dea`); só o número de versão e a
documentação mudam. A numeração recomeça em 1.0.0 porque nenhuma versão anterior foi lançada: a 1.0.0 substitui as
pré-versões internas 3.0.0b* e 3.0.0rc1, cujas tags ficam como histórico. Pela PEP 440, 1.0.0 é menor que 3.0.0rc1:
um `pip install -U` a partir de um índice não troca a pré-versão pela 1.0.0. Instale a partir do clone da tag
(`python -m pip install -e .`, que troca a versão instalada; em caso de dúvida, acrescente `--force-reinstall`).

- README reescrito: curto, genérico (qualquer vírus e qualquer hospedeiro), com instalação, uso, saídas, erros
  comuns e o comando de entrega ao Gene-In conferidos contra o código e a execução.
- Texto corrigido (sem mudar código): códigos de saída do FASTQ truncado ou malformado, e o que a versão 2.31 do
  minimap2 muda para o filtro.

## 3.0.0rc1 — 16/11/2026

Candidata à versão 3.0.0: o código é o que se pretende lançar; a validação em dado real ainda falta (ver "Limitações"
no README). Reúne as correções da auditoria de 13/11/2026 (PR #52) e os ajustes do PR #53, que chegaram a ser
numerados 3.0.0b3 sem tag. Não muda limiares científicos.

- `RESUMO.txt`: a frase que compara o pico do megahit com a memória prevista só aparece quando o MEGAHIT rodou.
- Portão de disco: o temporário da conferência dos pares (8 bytes por par, apagado antes de criar a saída) está
  documentado como coberto pela previsão, com teste do pior caso; a previsão não mudou.
- README: a versão a fixar passa a ser a tag `genein-builder-3.0.0rc1`.
- `run`: `--hospedeiro` e `--contaminantes` recusam, antes de criar a saída, o arquivo que não é índice do minimap2
  (um FASTA no lugar do `.mmi`) e o índice feito com outro preset que não `-x sr` (w=11, k=21). Antes, um FASTA era
  indexado pelo minimap2 a cada execução, com o `-I` padrão, e o portão de memória media o FASTA.
- Separação dos não montados: linha de PAF com coluna inválida não conta como alinhamento, em vez de parar com
  `ValueError` sem mensagem.
- Refatoração sem mudança de saída: `pipeline.executar` e `resumo.texto` divididos em funções curtas; um só laço
  percorre R1 e R2 em par (`fastq.pares`); função sem uso apagada.

- Portão de memória do filtro antes de criar a saída: recusa o índice que sozinho é maior que a memória disponível e
  avisa quando a estimativa do pico do minimap2 (1,4 × `.mmi` + 2 GB, envoltória de seis medidas) passa do
  disponível. Fica no manifesto, no `resumo.json` (`memoria.portao_filtro`) e no `RESUMO.txt`.
- A conferência dos pares (emparelhamento e nome repetido) roda sempre antes de criar a saída, com ou sem filtro, e
  não cresce com a entrada (assinaturas de 8 bytes em arquivos temporários). Custa uma leitura a mais de R1/R2 quando
  há filtro.
- `RESUMO.txt` e `resumo.json`: pico de memória por programa externo (`pico_por_ferramenta_kb`) no lugar de
  `pico_maior_processo_externo_kb` e `pico_maior_processo_externo_ate_etapa_kb`.
- Filtro: o erro de leitura (FASTQ fora de par, PAF inválido) aparece no lugar do `minimap2 terminou com código -13`
  que ele causa.
- `indice`: recusa parte com mais de 8 bilhões de bases, diz quantas `--partes` usar e passa `-I 8G` ao minimap2.
  Que o filtro falha com índice partido pelo minimap2 é inferência, não foi testado.
- Saída (`run -o` e `indice -o`): link simbólico numa pasta acima é aceito e resolvido; a saída em si continua
  tendo de ser nova e não pode ser link.
- README: a comparação com MEGAHIT padrão e metaSPAdes passa para o que ainda não foi avaliado.

## 3.0.0b2 — 12/11/2026

Correções do beta 3.0.0b1 e ajuste da regra auxiliar do filtro. Medidas no corpo dos commits e do PR, não no README.

- `indice` recusa FASTA sem sequência (código 2, nada é gravado) e `--partes` maior que o número de contigs (evita índice vazio).
- Nomes de par repetidos (depois de `nome_par`, inclusive comentário Illumina `1:N:0` / `2:N:0`) recusam com código 2. A conferência só do primeiro registro não basta.
- `STATUS: sem_registros` ganhou mensagem neutra (o filtro pode ter esvaziado a amostra); não cita mais o exemplo.
- `indice --preservar` confere disco antes de criar a pasta, avisa o número de janelas e que o tempo não foi calibrado, e grava `mascara.bed`.
- `resumo.json`: `montagem.min_contig` passa a ser 200; entra `min_fragmento=50`.
- O portão de memória da montagem também corre sem filtro (os pares são contados antes de criar a saída). A estimativa
  da montagem passa a ser um modelo calibrado (sobrecarga fixa + bytes por base, com folga); as medidas ficam no
  corpo do commit e do PR, não no README.
- Tradução de `expected at least one argument` (por exemplo, `--hospedeiro` sem valor).
- Filtro: o critério auxiliar (MAPQ ≥ 20, cobertura ≥ 60%, identidade ≥ 90%) deixa de remover o par quando só uma leitura alinha parcialmente e a outra não alinha. O critério principal (≥ 70% e ≥ 90%) não muda.
- Filtro: cada linha do PAF é atribuída a R1 ou R2 (sufixos internos /1 e /2 no mapeamento em par; secundários `tp:A:S` não contam como a outra ponta), inclusive com nomes Illumina iguais.
- Filtro: erro se a cópia para o minimap2 falha ou não envia todas as leituras (FASTQ `.gz` truncado não vaza como "não é hospedeiro"); as cópias temporárias ficam na pasta de saída, previstas no portão de disco.

## 3.0.0b1 — 12/11/2026

Beta do Builder 3. Qualidade científica avaliada só em simulação; resultados e limitações no README.

**Saída**
- Além dos contigs (≥ 200 pb), `fragmentos/fragmentos.fasta` e `.tsv` com tudo o que foi montado com ≥ 50 pb, e
  `fragmentos/fragmentos_restritos.*` para < 50 pb, com o rótulo `ESPECIFICIDADE_NAO_VALIDADA` (também no manifesto).
- Colunas dos fragmentos: `fragmento`, `comprimento`, `cobertura_kmers` (a que o MEGAHIT informa), `faixa` (e
  `restricao` nos restritos). A recontagem de k-mers e o Phred nas leituras (`n_kmers`, `cobertura_mediana`,
  `cobertura_media`, `phred_medio`, `phred_mediana`) saíram, com o módulo `medir.py`, o portão de memória da medição,
  as chaves `*_medicao_bytes` do `resumo.json` e a dependência NumPy.
- Pares não montados: o par só conta como montado quando as duas leituras alinham ponta a ponta (≥ 98% do
  comprimento, ≥ 95% de identidade) a `fragmentos.fasta`.
- `manifesto_execucao.json` gravado desde o início, com estado e `status`.
- Bloco `CONFERÊNCIA` no `RESUMO.txt` (pares de entrada = removidos + montados + não montados; registros do MEGAHIT =
  fragmentos + restritos); a execução para se a contagem de pares divergir entre o filtro e a separação. O resumo
  informa o volume produzido, sem julgar a montagem.

**Filtro e montagem**
- Filtro com alinhamento base a base (`minimap2 -c`): o par sai com ≥ 70% do comprimento e ≥ 90% de identidade, ou
  ≥ 60% do comprimento com MAPQ ≥ 20. Em 1.000.000 de pares simulados com hospedeiro humano, resultado idêntico ao do
  filtro anterior (999.000/1.000.000 removidos).
- `genein-builder indice --preservar VIRUS.fna` cria o índice de bactérias mascarado (janelas de 150 pb a cada 25 pb,
  repetindo até não sobrar alinhamento, teto de 10 rodadas); o que foi mascarado fica em `indices.json`. No cenário
  simulado `vlp`, os pares do fago que sobram do filtro passaram de 104/131 para 131/131, com a mesma remoção de
  bactérias (3.595/3.600).
- `--min-contig-len 1` fixo no MEGAHIT; a opção `--min-contig-len` saiu da CLI.
- FASTQ com minúsculas e códigos IUPAC é aceito sem alterar a sequência.

**Recursos**
- Disco: antes de criar a saída, o programa estima (estimativa conservadora e provisória) quanto a pasta pode ocupar
  e recusa (código 2) se não couber. Os intermediários do MEGAHIT só são apagados depois de produtos e relatórios
  gravados; numa falha, fica tudo.
- Memória: estimativa provisória da montagem depois do filtro (recusa com código 2) e mínimo operacional do MEGAHIT
  mesmo sem filtro. `--ignorar-memoria-montagem` monta apesar da recusa da estimativa e registra isso no resumo e no
  manifesto. O `-m` do MEGAHIT não limita todas as fases.
- `RESUMO.txt` e `resumo.json` (`recursos`) trazem disco e memória previstos ao lado do observado. A chave
  `pico_kb_ferramentas` saiu do `resumo.json`.

**Instalação, segurança e organização**
- Instalação do zero documentada (Miniforge com checksum); BLAST fora do ambiente beta; sem dependência Python.
  Lock com builds e hashes continua pendente.
- Caminhos passados ao MEGAHIT absolutos e em ASCII seguro; saídas e índices sempre novos e privados; escrita atômica
  e limpeza que não segue links.
- Terminal avisa `sem_registros` e cita os restritos; mensagens de ajuda e de erro em português.
- Evidências, benchmarks, configurações e documentos de desenvolvimento ficam no repositório de desenvolvimento,
  fora do repositório público; a árvore publicada tem só programa, exemplos, testes e instruções.

## 3.0.0a1 — 10/11/2026

Programa novo: filtro em cascata (minimap2 2.28), montagem com MEGAHIT 1.2.9 (`--min-count 1`), pares não montados e
resumo legível. Substitui o v1 e o v2.
