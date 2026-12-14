# Instalação do Gene-In Builder 1.1.2

[Requisitos](#requisitos) · [Windows](#windows-com-wsl2) · [Git](#instalação-com-git) · [Arquivo compactado](#instalação-sem-git) · [Verificação](#verificação-funcional) · [Atualização](#atualização) · [Problemas comuns](#problemas-comuns)

O Builder funciona de forma independente. Para importar resultados no Motor 2.1.0 ou usar o Desktop 0.2.0, mantenha a versão 1.1.1. Consulte a [matriz de compatibilidade](README.md#compatibilidade).

## Requisitos

- Linux x86_64 ou Ubuntu no WSL2, em computador com arquitetura x86_64.
- Acesso à internet para baixar o software e as dependências. O repositório é público e dispensa autenticação.
- Python 3.11 ou superior para instalação sem Conda. O instalador também reconhece Mamba ou Conda.
- Diretório de trabalho no sistema de arquivos do Linux. Utilize caminhos sem espaços ou acentos para os dados de processamento e resultados.

## Windows com WSL2

No **Prompt de Comando (CMD)** ou **PowerShell**, consulte as distribuições instaladas.

```powershell
wsl --list --verbose
```

Se houver uma distribuição Ubuntu com `VERSION 2`, abra-a pelo menu Iniciar. Também é possível executar `wsl -d Ubuntu-24.04`, substituindo `Ubuntu-24.04` pelo nome listado. Use uma distribuição própria, independente das distribuições internas do Gene-In Desktop.

Caso o Ubuntu ainda não esteja instalado, execute o comando abaixo no PowerShell como administrador. Reinicie o computador se solicitado e conclua a criação da conta Linux.

```powershell
wsl --install -d Ubuntu
```

**A partir deste ponto, execute os comandos no Ubuntu ou no Linux.** Os prefixos `C:\Users\Nome>` e `PS C:\Users\Nome>` indicam terminais do Windows. O instalador `./instalar.sh` requer Bash.

No Ubuntu, instale os utilitários ausentes, se necessário.

```bash
sudo apt update
sudo apt install -y git curl
```

Escolha **um** dos métodos de instalação abaixo. A instalação atualiza o comando do usuário e pode substituir o atalho anterior. Para preservar uma instalação existente, utilize outro perfil Linux e a opção `--sem-atalho`.

## Instalação com Git

Em uma instalação nova, execute cada comando após a conclusão do anterior.

```bash
cd ~
git clone --branch genein-builder-1.1.2 https://github.com/AlexgrothViro/Gene-In-Builder.git genein-builder
cd genein-builder
./instalar.sh
```

A mensagem `detached HEAD` é esperada ao selecionar uma tag específica. Mantenha o diretório do projeto após a instalação. Prossiga para [verificação funcional](#verificação-funcional).

## Instalação sem Git

Na [página da versão 1.1.2](https://github.com/AlexgrothViro/Gene-In-Builder/releases/tag/genein-builder-1.1.2), baixe os dois arquivos da distribuição para a mesma pasta.

- [Gene-In-Builder-1.1.2.tar.gz](https://github.com/AlexgrothViro/Gene-In-Builder/releases/download/genein-builder-1.1.2/Gene-In-Builder-1.1.2.tar.gz)
- [SHA256SUMS.txt](https://github.com/AlexgrothViro/Gene-In-Builder/releases/download/genein-builder-1.1.2/SHA256SUMS.txt)

Os arquivos automáticos `Source code` do GitHub têm nomes e estrutura de diretório diferentes. Use o pacote indicado acima para os comandos a seguir.

**Windows com WSL2.** No Ubuntu, execute a linha abaixo.

```bash
read -r -p 'Caminho do arquivo no Windows: ' arquivo
```

No Explorador de Arquivos, selecione o arquivo `.tar.gz` e use **Copiar como caminho**. No Windows 10, mantenha Shift pressionado ao clicar com o botão direito. Retorne ao Ubuntu, cole o caminho com ou sem aspas e pressione Enter. Converta o caminho para o formato do WSL.

```bash
pacote=$(wslpath -u "${arquivo//\"/}")
```

**Linux nativo.** Defina o caminho do pacote conforme a pasta de download.

```bash
pacote="$HOME/Downloads/Gene-In-Builder-1.1.2.tar.gz"
```

**Em ambos os sistemas**, verifique a integridade e extraia o conteúdo em uma pasta nova. O bloco interrompe a sequência se uma verificação falhar ou se a pasta de destino já existir.

```bash
destino="$HOME/builder-1.1.2"
test "$(basename "$pacote")" = Gene-In-Builder-1.1.2.tar.gz &&
  (cd "$(dirname "$pacote")" && sha256sum -c SHA256SUMS.txt) &&
  mkdir "$destino" &&
  tar -xzf "$pacote" -C "$destino" &&
  cd "$destino/genein-builder" &&
  test -x ./instalar.sh && echo 'Pasta pronta para instalar.'
```

Após a mensagem `Pasta pronta para instalar.`, execute `./instalar.sh` no mesmo terminal. Mantenha a pasta extraída. Para rastreabilidade, guarde a soma SHA-256 com o registro da análise.

## Opções do instalador

| Comando | Comportamento |
|---|---|
| `./instalar.sh` | Detecta Mamba ou Conda. Na ausência de ambos, utiliza Python compatível ou solicita confirmação para instalar o Miniforge. |
| `./instalar.sh --sem-conda` | Utiliza o Python do sistema e verifica o SHA-256 dos executáveis externos. |
| `./instalar.sh --conda` | Cria ou reutiliza o ambiente `genein-builder`. |
| `./instalar.sh --sem-atalho` | Instala o comando sem criar atalhos. |

O instalador cria `~/.local/bin/genein-builder`. Se o diretório ainda não estiver no `PATH`, confirme a alteração de `~/.bashrc` com Enter. No WSL2, o atalho `Gene-In Builder.bat` abre o menu na distribuição utilizada durante a instalação.

Para instalação manual em um ambiente Conda já criado com `environment.yml`, execute `conda activate genein-builder` e `python -m pip install --no-build-isolation --no-deps -e .` na pasta do projeto. Nesse modo, ative o ambiente em cada nova sessão.

## Verificação funcional

Abra um novo terminal Linux.

```bash
genein-builder --version
genein-builder conferir
genein-builder tela
```

Confirme `genein-builder 1.1.2`, minimap2 2.28 e MEGAHIT 1.2.9. Para encerrar o menu principal, pressione Esc ou `q`.

O [exemplo distribuído](docs/manual.md#exemplo-de-verificação) utiliza dados simulados. Para executá-lo, abra `~/genein-builder` na instalação por Git ou `~/builder-1.1.2/genein-builder` na instalação por arquivo. O resultado de referência contém 59 pares de entrada, 14 contigs e 10 fragmentos curtos. Essa conferência avalia o funcionamento do programa.

### Arquivos do Windows

No Ubuntu, `C:\Users\Maria\Downloads` corresponde a `/mnt/c/Users/Maria/Downloads`. Adapte o nome de usuário. Para copiar arquivos para o sistema de arquivos do Linux, utilize uma pasta de destino sem dados homônimos.

```bash
mkdir -p ~/amostras
cp /mnt/c/Users/Maria/Downloads/*.fq.gz ~/amostras/
```

Quando a origem contiver espaços, use aspas ao redor do diretório, como em `"/mnt/c/Users/Maria/Área de Trabalho/"*.fq.gz`. Os nomes dos arquivos de processamento também devem atender às restrições descritas no [manual](docs/manual.md#erros-comuns).

## Atualização

Em uma cópia Git, verifique se há alterações locais com `git status`. Preserve essas alterações antes de selecionar a tag. Se a instalação anterior utilizou um arquivo compactado, extraia a versão nova em outro diretório.

```bash
cd ~/genein-builder
git fetch --tags
git checkout genein-builder-1.1.2
./instalar.sh
genein-builder --version
```

Execute o instalador na distribuição Ubuntu que deverá abrir o atalho. A atualização independente não modifica o Builder incorporado ao Desktop.

## Problemas comuns

| Mensagem ou sintoma | Ação |
|---|---|
| `'.' não é reconhecido` ou falha em `cd ~` | Abra o Ubuntu pelo menu Iniciar e utilize o terminal Linux. |
| `WSL_E_DISTRO_NOT_FOUND` | Verifique `wsl --list --verbose` no Windows. Recrie o atalho com o instalador 1.1.2 na distribuição correta. |
| Solicitação de credenciais do GitHub | Interrompa o comando e confira o endereço público `AlexgrothViro/Gene-In-Builder`. |
| Falha no SHA-256 | Interrompa a instalação. Baixe novamente o pacote e a soma da mesma versão. |
| `genein-builder: command not found` | Abra uma nova sessão. Confira se `~/.local/bin` está no `PATH`. |
| `[falta]` na conferência | Verifique a conexão e a instalação das versões exigidas. Execute novamente `genein-builder conferir`. |
| Caminho incompatível | Utilize letras sem acentos, números e os caracteres `/ . _ + -`. |

Consulte também o [manual técnico](docs/manual.md) e a [política de segurança](SECURITY.md).
