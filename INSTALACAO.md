# Instalação passo a passo (computador sem nada instalado)

Este guia é para quem nunca usou terminal. Siga os passos na ordem. Tudo o que está em caixa cinza
é um comando: copie, cole no terminal e aperte **Enter**. Espere terminar (o cursor volta a
piscar numa linha nova) antes de colar o próximo.

O caminho simples é o do **passo 4**: o `./instalar.sh` baixa o que falta, cria o comando
`genein-builder` e um atalho de dois cliques. Não precisa instalar o conda nem ativar nada depois.
Se o computador já tem Linux (Ubuntu), pule para o **passo 2**.

## 1. Windows: instalar o Linux (WSL2)

O Builder só roda em Linux. No Windows 10 ou 11, o WSL2 instala um Ubuntu dentro do Windows.

1. Clique no menu Iniciar, digite **PowerShell**, clique com o botão direito em
   **Windows PowerShell** e escolha **Executar como administrador**.
2. Cole:

   ```powershell
   wsl --install -d Ubuntu
   ```

3. Quando terminar, **reinicie o computador**.
4. Depois de reiniciar, abra **Ubuntu** pelo menu Iniciar (pode abrir sozinho). Na primeira vez
   ele pede um nome de usuário e uma senha para o Linux. Escolha um nome **sem acento e sem espaço**
   (o montador não aceita acento no caminho das pastas). Ao digitar a senha, nada aparece na tela:
   é normal. Guarde essa senha (o `sudo` pede ela).

Daqui em diante, **todos os comandos são colados na janela do Ubuntu**, não no PowerShell.

Memória: o Ubuntu do WSL recebe metade da RAM do Windows. Para o exemplo deste guia isso basta.

## 2. Programas básicos do Linux

```bash
sudo apt update && sudo apt install -y git curl
```

Ele pede a senha do Linux do passo 1. O Python que o Builder usa já vem no Ubuntu.

## 3. Encontrar o Builder no GitHub

Abra [AlexgrothViro/Gene-In-Builder](https://github.com/AlexgrothViro/Gene-In-Builder) no navegador.
O repositório é público. Você pode baixar o Builder pelo terminal sem conta no GitHub e sem instalar a CLI do GitHub.
Se já está lendo este guia, vá direto ao passo 4.

## 4. Baixar e instalar o Builder

```bash
cd ~
git clone --branch genein-builder-1.1.1 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

Ao baixar uma versão específica, o Git pode mostrar `detached HEAD`. Isso é esperado. Continue com a instalação.
Se preferir instalar sem criar atalhos, use `./instalar.sh --sem-atalho` no lugar de `./instalar.sh`.

O `./instalar.sh` não pede senha. Ele:

- baixa o minimap2 2.28 e o MEGAHIT 1.2.9 oficiais (cerca de 11 MB) e confere cada arquivo pelo SHA-256;
  se o computador já tem conda, usa o conda no lugar;
- cria o comando `genein-builder`;
- se perguntar `Acrescentar uma linha no ~/.bashrc para isso?`, aperte **Enter** (sim), para o comando
  funcionar em toda janela nova do Ubuntu;
- cria o atalho **Gene-In Builder**: no Windows, o arquivo `Gene-In Builder.bat` na Área de Trabalho;
  no Linux com área de trabalho, no menu de aplicativos;
- no fim, roda `genein-builder conferir`, que deve mostrar `[ok]` no minimap2 e no MEGAHIT.

**Feche a janela do Ubuntu e abra de novo.** Depois confira:

```bash
genein-builder --version
```

Deve mostrar `genein-builder 1.1.1`.

Use sempre a pasta do Linux (`~`), não `/mnt/c/...`: o disco do Windows visto pelo WSL é bem mais
lento.

## 5. Testar com o exemplo

```bash
genein-builder run -1 ~/genein-builder/exemplos/pcv2_pequeno/R1.fq.gz -2 ~/genein-builder/exemplos/pcv2_pequeno/R2.fq.gz -o ~/teste_exemplo
```

Deve terminar com `Pronto (STATUS: ok)`, 14 contigs, 10 fragmentos curtos e 59 pares de entrada.
Para ler o resumo:

```bash
cat ~/teste_exemplo/RESUMO.txt
```

Para ver os arquivos no Explorador do Windows:

```bash
explorer.exe ~/teste_exemplo
```

## Toda vez que for usar

- **Windows:** dois cliques em **Gene-In Builder** na Área de Trabalho. Abre os menus (`tela`).
- **Ou**, numa janela do Ubuntu: `genein-builder tela` (menus) ou os comandos do [manual](docs/manual.md).

Não precisa ativar nada antes.

Seus FASTQ do Windows ficam em `/mnt/c/Users/<seu usuário do Windows>/...`. Copie para o Linux
antes de rodar, por exemplo:

```bash
mkdir -p ~/amostras
cp /mnt/c/Users/Maria/Downloads/*.fq.gz ~/amostras/
```

Se o caminho do Windows tiver espaço ou acento, ponha-o entre aspas e deixe o `*` fora delas, por exemplo
`cp "/mnt/c/Users/Maria/Área de Trabalho/Amostras João/"*.fq.gz ~/amostras/`. Os nomes de pastas e
arquivos não podem ter espaço nem acento: o MEGAHIT recusa. A `tela` avisa já na escolha do arquivo ou da
pasta, e o `lote --listar` também; mova os arquivos para uma pasta como `~/amostras` ou renomeie a pasta
(`Amostras João` → `Amostras_Joao`).

## Atualizar para uma versão nova

```bash
cd ~/genein-builder
git fetch --tags
git checkout genein-builder-X.Y.Z
./instalar.sh
genein-builder --version
```

Troque `X.Y.Z` pela versão nova.

## Alternativa: conda à mão

Só para quem prefere o conda ou já o usa. O `./instalar.sh --conda` faz isto sozinho (instala o
Miniforge em `~/miniforge3` se faltar, depois de perguntar). À mão:

```bash
cd ~
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b
~/miniforge3/bin/conda init bash
```

Feche e abra o Ubuntu (o começo da linha passa a mostrar `(base)`). Depois, na pasta do Builder:

```bash
cd ~/genein-builder
conda env create -f environment.yml
conda activate genein-builder
python -m pip install -e .
genein-builder --version
pytest -q
```

Neste caminho, rode `conda activate genein-builder` toda vez que abrir o Ubuntu (sem isso aparece
`genein-builder: command not found`). O `pytest -q` (opcional) deve terminar com `passed` e nenhum `failed`.

## Problemas comuns

| O que aparece | O que fazer |
|---|---|
| `wsl` não é reconhecido, ou erro de virtualização | Atualize o Windows. Se persistir, ative a virtualização na BIOS do computador. |
| `Username for 'https://github.com'` | Cancele com **Ctrl+C** e copie o comando completo do passo 4. Confira se o endereço termina em `/Gene-In-Builder.git`, com dois hífens. O download é público. |
| `Remote branch genein-builder-1.1.1 not found` | Confira o nome da versão na [lista de releases](https://github.com/AlexgrothViro/Gene-In-Builder/releases) e copie novamente o comando do passo 4. |
| `genein-builder: command not found` | Feche e abra o Ubuntu (o `~/.bashrc` só vale em janela nova). Se respondeu "não" à pergunta do `~/.bashrc`, rode `./instalar.sh` de novo e aperte Enter. No caminho do conda à mão: `conda activate genein-builder`. |
| `[falta]` no fim do `./instalar.sh` | Rode de novo; ele diz o que falta. Sem internet, os downloads falham. |
| `o montador (MEGAHIT) não aceita com segurança estes caracteres` | Espaço ou acento no caminho. A mensagem diz qual pasta e qual arquivo: mova os arquivos para uma pasta como `~/amostras`, renomeie a pasta ou renomeie o arquivo. |
| Outros erros do `run` | Veja a tabela de erros do [manual](docs/manual.md#erros-comuns). |
