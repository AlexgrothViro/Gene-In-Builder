#!/usr/bin/env bash
# Instala o Gene-In Builder no Linux x86_64 (também no WSL2), sem senha de administrador e sem ativar nada depois.
#
#   ./instalar.sh              escolhe sozinho: conda/mamba se já houver; senão, o Python do sistema (3.11 ou mais
#                              novo) com os binários oficiais do minimap2 2.28 e do MEGAHIT 1.2.9; senão, instala
#                              o Miniforge (conda) em ~/miniforge3, depois de perguntar
#   ./instalar.sh --conda      usa o conda (instala o Miniforge se faltar) e o environment.yml
#   ./instalar.sh --sem-conda  usa o Python do sistema e os binários oficiais (conferidos pelo SHA-256)
#   ./instalar.sh --sem-atalho não cria os atalhos de abrir com dois cliques
#   ./instalar.sh --remover    apaga o comando, os atalhos e os binários baixados (não apaga o conda nem dados)
#
# No fim: o comando `genein-builder` fica em ~/.local/bin, há um atalho "Gene-In Builder" que abre a `tela`, e roda
# `genein-builder conferir`. Se ~/.local/bin não está no PATH, pergunta antes de acrescentar uma linha ao ~/.bashrc.
# Downloads só por HTTPS (inclusive nos redirecionamentos), conferidos pelo SHA-256.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DADOS="${XDG_DATA_HOME:-$HOME/.local/share}/genein-builder"
BIN="$HOME/.local/bin"
COMANDO="$BIN/genein-builder"
APLICATIVOS="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
MINIMAP2_URL="https://github.com/lh3/minimap2/releases/download/v2.28/minimap2-2.28_x64-linux.tar.bz2"
MINIMAP2_SHA256="51f2cf0e486d0f9f88ace1aa58fdc56571382a676ea0889ae607301c60693377"
MEGAHIT_URL="https://github.com/voutcn/megahit/releases/download/v1.2.9/MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz"
MEGAHIT_SHA256="7e5710f62b0743471c5d6938ebc28132dcea2104ccdbeafb4f2ca8dbb47728d3"
MINIFORGE_URL="https://github.com/conda-forge/miniforge/releases/download/26.9.4-1/Miniforge3-26.9.4-1-Linux-x86_64.sh"
MINIFORGE_SHA256="571b410272cc434f28bc6c5c49ca8ffd4a4d1bcba9f57f1b6baccdb46446cfcc"
SEGURO='^[A-Za-z0-9/._+-]+$'   # o MEGAHIT 1.2.9 recusa outros caracteres no caminho (ver seguranca.py)

falhar() { printf 'erro: %s\n' "$*" >&2; exit 1; }
passo() { printf '\n== %s\n' "$*"; }
perguntar() {   # perguntar TEXTO: sim com Enter; sem terminal (instalação automática), não pergunta e responde não
    local resposta
    [[ -t 0 ]] || return 1
    read -r -p "$1 [S/n] " resposta
    [[ "${resposta:-s}" =~ ^[SsYy] ]]
}

baixar() {   # baixar URL DESTINO SHA256
    if command -v curl >/dev/null; then
        curl -fL --proto '=https' --proto-redir '=https' --retry 3 --progress-bar -o "$2" "$1"
    elif command -v wget >/dev/null; then
        wget -q --https-only --show-progress -O "$2" "$1"
    else
        falhar "falta o curl ou o wget para baixar $1. Instale um deles (no Ubuntu: sudo apt install curl)."
    fi
    echo "$3  $2" | sha256sum -c --quiet - \
        || falhar "o arquivo baixado de $1 não confere com o SHA-256 esperado (download corrompido ou trocado)."
    echo "SHA-256 conferido: ${1##*/} ($3)"
}

python_do_sistema() {   # o primeiro Python 3.11 ou mais novo
    local py
    for py in python3 python3.14 python3.13 python3.12 python3.11; do
        if command -v "$py" >/dev/null && "$py" -c 'import sys; sys.exit(sys.version_info < (3, 11))' 2>/dev/null; then
            command -v "$py"
            return
        fi
    done
}

conda_existente() {
    local c
    for c in mamba conda "$HOME/miniforge3/bin/mamba" "$HOME/miniforge3/bin/conda"; do
        if command -v "$c" >/dev/null; then
            command -v "$c"
            return
        fi
    done
}

extrair() {   # extrair PYTHON ARQUIVO PASTA, com o tarfile do Python (não depende do bzip2 instalado)
    # O filtro "data" só existe a partir do Python 3.11.4; antes dele, cada membro é conferido aqui: nada de caminho
    # absoluto, "..", link para fora da pasta nem arquivo especial.
    "$1" - "$2" "$3" <<'PY'
import os, sys, tarfile
destino = os.path.realpath(sys.argv[2])
def dentro(caminho):
    return os.path.realpath(os.path.join(destino, caminho)).startswith(destino + os.sep)
with tarfile.open(sys.argv[1]) as t:
    if hasattr(tarfile, "data_filter"):
        t.extractall(destino, filter="data")
    else:
        for m in t.getmembers():
            alvo = os.path.join(os.path.dirname(m.name), m.linkname) if m.issym() else m.linkname
            if (os.path.isabs(m.name) or not dentro(m.name) or not (m.isfile() or m.isdir() or m.issym() or m.islnk())
                    or ((m.issym() or m.islnk()) and (os.path.isabs(m.linkname) or not dentro(alvo)))):
                sys.exit(f"erro: o arquivo {sys.argv[1]} tem um membro suspeito ({m.name}); nada foi instalado.")
        t.extractall(destino)
PY
}

instalar_sem_conda() {
    local py="$1" ferr
    [[ "$DADOS" =~ $SEGURO ]] || falhar "o minimap2 e o MEGAHIT ficariam em $DADOS, e esse caminho tem acento, \
espaço ou outro símbolo: o MEGAHIT não funciona num caminho assim. Nada foi instalado. Use uma pasta sem acento \
e sem espaço; por exemplo, com estes dois comandos (o primeiro pede a senha do Linux uma vez):
  sudo mkdir -p /opt/genein && sudo chown \"\$USER\" /opt/genein
  XDG_DATA_HOME=/opt/genein ./instalar.sh --sem-conda"
    passo "Baixando o minimap2 2.28 e o MEGAHIT 1.2.9 (binários oficiais, cerca de 11 MB)"
    baixar "$MINIMAP2_URL" "$TMP/minimap2.tar.bz2" "$MINIMAP2_SHA256"
    baixar "$MEGAHIT_URL" "$TMP/megahit.tar.gz" "$MEGAHIT_SHA256"
    ferr="$DADOS/ferramentas"
    rm -rf "$ferr" "${DADOS:?}/bin"
    mkdir -p "$ferr" "$DADOS/bin"
    extrair "$py" "$TMP/minimap2.tar.bz2" "$ferr"
    extrair "$py" "$TMP/megahit.tar.gz" "$ferr"
    # O megahit é um script que pede `python`, que o Ubuntu não tem; aponta para o Python 3 encontrado (sem sed: um
    # caminho com | ou & quebraria a substituição).
    local script="$ferr/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit"
    { printf '#!%s\n' "$py"; tail -n +2 "$script"; } > "$script.novo" && chmod +x "$script.novo" && mv "$script.novo" "$script"
    ln -s "$ferr/minimap2-2.28_x64-linux/minimap2" "$DADOS/bin/minimap2"
    ln -s "$ferr/MEGAHIT-1.2.9-Linux-x86_64-static/bin/megahit" "$DADOS/bin/megahit"
    criar_comando "$DADOS/bin" "$py" "$REPO/src"
}

instalar_miniforge() {
    echo "Não há conda nem Python 3.11 neste computador. O instalador pode instalar o Miniforge (o conda da"
    echo "comunidade conda-forge) em $HOME/miniforge3. Ocupa cerca de 500 MB e não pede senha."
    perguntar "Instalar o Miniforge?" \
        || falhar "instalação cancelada (ou sem terminal para perguntar). Instale o Python 3.11 ou o conda e rode de novo."
    [[ -e "$HOME/miniforge3" ]] && falhar "$HOME/miniforge3 já existe, mas sem conda funcionando. Apague a pasta ou conserte o conda e rode de novo."
    passo "Baixando o Miniforge 26.9.4-1 (cerca de 130 MB)"
    baixar "$MINIFORGE_URL" "$TMP/miniforge.sh" "$MINIFORGE_SHA256"
    bash "$TMP/miniforge.sh" -b -p "$HOME/miniforge3"
}

instalar_com_conda() {
    local conda="$1" prefixo
    passo "Criando o ambiente conda genein-builder (minimap2 2.28, MEGAHIT 1.2.9, Python 3.11; alguns minutos)"
    if "$conda" run -n genein-builder true >/dev/null 2>&1; then
        echo "O ambiente genein-builder já existe; ele é reaproveitado."
    else
        "$conda" env create -f "$REPO/environment.yml"
    fi
    prefixo="$("$conda" run -n genein-builder python -c 'import sys; print(sys.prefix)')"
    [[ "$prefixo" =~ $SEGURO ]] || falhar "o ambiente conda genein-builder está em $prefixo, e esse caminho tem \
acento, espaço ou outro símbolo: o MEGAHIT não funciona num caminho assim. O comando não foi criado. Instale o \
conda numa pasta sem acento e sem espaço (por exemplo $HOME/miniforge3, se o seu usuário do Linux não tiver \
acento) ou use ./instalar.sh --sem-conda com XDG_DATA_HOME numa pasta sem acento."
    "$prefixo/bin/python" -m pip install --quiet --no-deps --no-build-isolation -e "$REPO"
    criar_comando "$prefixo/bin" "$prefixo/bin/python" ""
}

criar_comando() {   # criar_comando PASTA_DAS_FERRAMENTAS PYTHON PYTHONPATH_EXTRA
    passo "Criando o comando $COMANDO"
    mkdir -p "$BIN"
    {
        echo "#!/usr/bin/env bash"
        echo "# Criado por $REPO/instalar.sh. Para refazer, rode o instalar.sh de novo; para remover, instalar.sh --remover."
        echo "export PATH=$(printf %q "$1"):\"\$PATH\""
        [[ -n "$3" ]] && echo "export PYTHONPATH=$(printf %q "$3")\${PYTHONPATH:+:\$PYTHONPATH}"
        echo "exec $(printf %q "$2") -m genein_builder.cli \"\$@\""
    } > "$COMANDO"
    chmod +x "$COMANDO"
    case ":$PATH:" in
        *":$BIN:"*) ;;
        *) if grep -qs 'genein-builder: ~/.local/bin' "$HOME/.bashrc"; then
               echo "O ~/.bashrc já põe ~/.local/bin no PATH: vale nos terminais abertos a partir de agora."
           elif perguntar "O ~/.local/bin não está no PATH. Acrescentar uma linha no ~/.bashrc para isso?"; then
               # shellcheck disable=SC2016  # a linha vai literal para o ~/.bashrc, que expande na hora de abrir
               printf '\nexport PATH="$HOME/.local/bin:$PATH"   # genein-builder: ~/.local/bin no PATH\n' >> "$HOME/.bashrc"
               echo "$BIN foi acrescentado ao PATH no ~/.bashrc: vale nos terminais abertos a partir de agora."
           else
               echo "O ~/.bashrc não foi mudado. Chame o comando pelo caminho ($COMANDO) ou ponha ~/.local/bin no PATH."
           fi ;;
    esac
}

atalho_windows() {
    # Algumas versões do WSL tratam as aspas de -d como parte do nome.
    # Só interpolar sem aspas os nomes simples, sem metacaracteres do CMD.
    local abrir="$1" destino="$2" distro="${WSL_DISTRO_NAME:-}" selecao=""
    if [[ "$distro" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]*$ ]]; then
        selecao="-d $distro "
    elif [[ "$distro" =~ ^[A-Za-z0-9_][A-Za-z0-9_.\ -]*$ ]]; then
        selecao="-d \"$distro\" "
    elif [[ -n "$distro" ]]; then
        echo "Não foi possível criar o atalho para esta distribuição. No Ubuntu, use genein-builder tela."
        return
    fi
    printf '@echo off\r\n"%%SystemRoot%%\\System32\\wsl.exe" %s-e "%s"\r\n' "$selecao" "$abrir" > "$destino/Gene-In Builder.bat"
    echo "Atalho na Área de Trabalho do Windows: Gene-In Builder.bat"
}

criar_atalhos() {
    local abrir="$DADOS/abrir-tela" desktop pasta_win
    passo "Criando o atalho Gene-In Builder"
    mkdir -p "$DADOS"
    {
        echo "#!/usr/bin/env bash"
        echo "$(printf %q "$COMANDO") tela || { echo; read -r -p 'Enter fecha esta janela.' _; }"
    } > "$abrir"
    chmod +x "$abrir"
    if grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null; then
        # WSL: um .bat na Área de Trabalho do Windows abre o terminal do WSL já na tela.
        # Caminho completo, não o nome curto: um powershell.exe qualquer no PATH não é chamado.
        local ps=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
        pasta_win=""
        if [[ -x "$ps" ]]; then
            pasta_win="$("$ps" -NoProfile -Command '[Environment]::GetFolderPath("Desktop")' 2>/dev/null | tr -d '\r')" || true
        fi
        if [[ -n "$pasta_win" ]] && pasta_win="$(wslpath -u "$pasta_win" 2>/dev/null)" && [[ -d "$pasta_win" ]]; then
            atalho_windows "$abrir" "$pasta_win"
        else
            echo "Não achei a Área de Trabalho do Windows; abra pelo terminal com: genein-builder tela"
        fi
        return
    fi
    mkdir -p "$APLICATIVOS"
    desktop="$APLICATIVOS/genein-builder.desktop"
    cat > "$desktop" <<EOF
[Desktop Entry]
Type=Application
Name=Gene-In Builder
Comment=Prepara leituras de uma amostra para a busca de vírus (menus no terminal)
Exec="$abrir"
Icon=utilities-terminal
Terminal=true
Categories=Science;Biology;
EOF
    echo "Atalho no menu de aplicativos: Gene-In Builder"
    local area
    area="$(xdg-user-dir DESKTOP 2>/dev/null || true)"
    if [[ -n "$area" && -d "$area" && "$area" != "$HOME" ]]; then
        cp "$desktop" "$area/genein-builder.desktop"
        chmod +x "$area/genein-builder.desktop"
        gio set "$area/genein-builder.desktop" metadata::trusted true 2>/dev/null || true
        echo "Atalho na Área de Trabalho: Gene-In Builder (no GNOME, se pedir, clique com o botão direito e \"Permitir executar\")"
    fi
}

remover() {
    rm -rf "${DADOS:?}/ferramentas" "${DADOS:?}/bin" "${DADOS:?}/abrir-tela"
    rm -f "$COMANDO" "$APLICATIVOS/genein-builder.desktop"
    local area
    area="$(xdg-user-dir DESKTOP 2>/dev/null || true)"
    [[ -n "$area" ]] && rm -f "$area/genein-builder.desktop"
    echo "Removidos o comando, os atalhos do Linux e os binários baixados. O ambiente conda (se houver) fica:"
    echo "  conda env remove -n genein-builder. No WSL, apague à mão o Gene-In Builder.bat da Área de Trabalho."
}

main() {
    local modo=auto atalho=1 py conda
    for arg in "$@"; do
        case "$arg" in
            --conda) modo=conda ;;
            --sem-conda) modo=sem-conda ;;
            --sem-atalho) atalho=0 ;;
            --remover) remover; return ;;
            -h|--help) sed -n '2,/^[^#]/{/^#/s/^# \{0,1\}//p}' "${BASH_SOURCE[0]}"; return ;;
            *) falhar "opção desconhecida: $arg (use --help)" ;;
        esac
    done
    [[ "$(uname -s)" == Linux ]] || falhar "o Gene-In Builder roda no Linux. No Windows, use o WSL2; no macOS não há suporte."
    [[ "$(uname -m)" == x86_64 ]] || falhar "só há binários para x86_64; este computador é $(uname -m)."
    TMP="$(mktemp -d)"
    trap 'rm -rf "$TMP"' EXIT
    py="$(python_do_sistema)"
    conda="$(conda_existente)"
    if [[ "$modo" == auto ]]; then
        if [[ -n "$conda" ]]; then modo=conda; elif [[ -n "$py" ]]; then modo=sem-conda; else modo=conda; fi
    fi
    if [[ "$modo" == sem-conda ]]; then
        [[ -n "$py" ]] || falhar "não há Python 3.11 ou mais novo (python3 --version mostra a versão). \
Instale-o pelo sistema ou rode ./instalar.sh --conda, que traz o próprio Python."
        echo "Instalação sem conda, com $py ($("$py" --version 2>&1))."
        instalar_sem_conda "$py"
    else
        if [[ -z "$conda" ]]; then
            instalar_miniforge
            conda="$HOME/miniforge3/bin/conda"
        fi
        echo "Instalação com conda ($conda)."
        instalar_com_conda "$conda"
    fi
    [[ "$atalho" == 1 ]] && criar_atalhos
    passo "Conferindo a instalação"
    "$COMANDO" conferir || falhar "a conferência acima mostra o que falta."
    cat <<EOF

Pronto. Em qualquer terminal novo (com ~/.local/bin no PATH; senão, use $COMANDO):
  genein-builder tela        interface de processamento e consulta de resultados
  genein-builder run -1 $REPO/exemplos/pcv2_pequeno/R1.fq.gz -2 $REPO/exemplos/pcv2_pequeno/R2.fq.gz -o ~/teste_builder
Neste terminal, até abrir outro: $COMANDO tela
EOF
}

main "$@"
