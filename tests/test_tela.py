"""Interface no terminal (`genein-builder tela`): partes sem curses e a tela de verdade num pseudo-terminal."""
import fcntl
import json
import os
import pty
import re
import select
import shutil
import struct
import subprocess
import sys
import termios
import time
from pathlib import Path

import pytest

from genein_builder import cli, tela

RAIZ = Path(__file__).resolve().parents[1]
EXEMPLO = RAIZ / "exemplos" / "pcv2_pequeno"
_ESCAPE = re.compile(r"\x1b(\[[0-9;?]*[A-Za-z]|[()][A-Z0-9]|[=>]|O[A-Z])")


def valores_run(**mudancas):
    v = dict(r1="a_R1.fq.gz", r2="a_R2.fq.gz", saida="saida", hospedeiro=[], contaminantes=[], threads=1,
             ignorar_memoria=False)
    return dict(v, **mudancas)


def test_comando_run_minimo_e_completo():
    assert tela.comando_run(valores_run()) == ["run", "-1", "a_R1.fq.gz", "-2", "a_R2.fq.gz", "-o", "saida", "-t", "1"]
    completo = tela.comando_run(valores_run(hospedeiro=["h1", "h2"], contaminantes=["b"], threads=4,
                                            ignorar_memoria=True))
    assert completo[7:] == ["--hospedeiro", "h1", "h2", "--contaminantes", "b", "-t", "4",
                            "--ignorar-memoria-montagem"]


def test_comando_montado_e_aceito_pela_linha_de_comando():
    argv = tela.comando_run(valores_run(hospedeiro=["h1", "h2"], contaminantes=["b"], ignorar_memoria=True))
    a = cli._argumentos().parse_args(argv)
    assert (a.r1, a.hospedeiro, a.contaminantes, a.threads, a.ignorar_memoria_montagem) == (
        "a_R1.fq.gz", ["h1", "h2"], ["b"], 1, True)
    v = dict(fasta="g.fna", saida="idx", partes=4, preservar=["v.fna"], threads=2)
    a = cli._argumentos().parse_args(tela.comando_indice(v))
    assert (a.fasta, a.saida, a.partes, a.preservar, a.threads) == ("g.fna", "idx", 4, ["v.fna"], 2)
    a = cli._argumentos().parse_args(tela.comando_indice(dict(v, partes=0, preservar=[], preservar_refseq=True)))
    assert (a.partes, a.preservar_refseq) == (None, True)                     # 0: automático pela memória


def test_campos_novos_de_montagem_e_catalogo_viram_opcoes_da_linha_de_comando():
    argv = tela.comando_run(valores_run(phix=False, controle_negativo="agua lote 3", remocao_esperada="80,99"))
    a = cli._argumentos().parse_args(argv)
    assert (a.sem_phix, a.controle_negativo, a.remocao_esperada) == (True, "agua lote 3", "80,99")
    assert not cli._argumentos().parse_args(tela.comando_run(valores_run(phix=True))).sem_phix
    form = tela.formulario_catalogo({}, "humano")
    assert form.valores()["saida"].endswith("genein_indices/humano") and "humano" in form.titulo
    a = cli._argumentos().parse_args(form.argv())
    assert (a.comando, a.nome, a.partes, a.preservar_refseq, a.sem_mito) == ("catalogo", "humano", None, False, False)
    next(c for c in form.campos if c.chave == "mito").valor = False
    assert cli._argumentos().parse_args(form.argv()).sem_mito
    assert not any(c.chave == "mito" for c in tela.formulario_catalogo({}, "univec").campos)


def test_resultado_que_falhou_mostra_o_motivo(tmp_path):
    (tmp_path / "manifesto_execucao.json").write_text(json.dumps(
        {"estado": "falhou", "erro": "STATUS falhou: o filtro removeu todos os 59 pares"}))
    texto = "\n".join(tela.explicar_resultado(tmp_path))
    assert "estado: falhou" in texto and "Motivo: STATUS falhou: o filtro removeu todos os 59 pares" in texto


@pytest.mark.parametrize("r1, r2", [("R1.fq.gz", "R2.fq.gz"), ("am_S1_L001_R1_001.fastq.gz", "am_S1_L001_R2_001.fastq.gz"),
                                    ("am_1.fq", "am_2.fq"), ("am.R1.fq", "am.R2.fq"), ("am_r1.fq", "am_r2.fq"),
                                    ("sample_R1_1.fq.gz", "sample_R2_1.fq.gz"), ("read1.fq.gz", "read2.fq.gz"),
                                    ("am_read1.fq", "am_read2.fq")])
def test_sugere_o_r2_que_existe(tmp_path, r1, r2):
    (tmp_path / r2).write_text("")
    assert tela.sugerir_r2(tmp_path / r1) == str(tmp_path / r2)


def test_nao_sugere_r2_inexistente_nem_sem_marca(tmp_path):
    assert tela.sugerir_r2(tmp_path / "am_R1.fq") is None
    (tmp_path / "leituras.fq").write_text("")
    assert tela.sugerir_r2(tmp_path / "leituras.fq") is None


def test_nome_da_amostra_e_seguro_para_o_megahit(tmp_path):
    assert tela.nome_amostra("/x/am_S1_L001_R1_001.fastq.gz") == "am_S1"
    assert tela.nome_amostra("/x/fezes suíno_1.fq") == "fezes_suino"
    pasta = tmp_path / "pcv2_pequeno"
    pasta.mkdir()
    assert tela.nome_amostra(pasta / "R1.fq.gz") == "pcv2_pequeno"
    assert tela.nome_amostra("/x/NC_005148.1.fasta", marca_r1=False) == "NC_005148.1"


def test_pasta_nova_nao_reaproveita_pasta_existente(tmp_path):
    assert tela.pasta_nova(tmp_path, "a") == str(tmp_path / "a")
    (tmp_path / "a").mkdir()
    (tmp_path / "a_2").mkdir()
    assert tela.pasta_nova(tmp_path, "a") == str(tmp_path / "a_3")


def test_sugestao_nao_apaga_o_que_foi_digitado():
    campo = tela.Campo("saida", "Saída", "nova_pasta", "")
    campo.sugerir("/s/a")
    campo.sugerir("/s/b")
    assert campo.valor == "/s/b"
    campo.valor = "/minha"
    campo.sugerir("/s/c")
    assert campo.valor == "/minha"


def test_listar_pastas_primeiro_e_sem_ocultos(tmp_path):
    (tmp_path / "b.fq").write_text("")
    (tmp_path / "A").mkdir()
    (tmp_path / ".oculto").write_text("")
    assert tela.listar(tmp_path) == [("..", True), ("A", True), ("b.fq", False)]
    assert (".oculto", False) in tela.listar(tmp_path, ocultos=True)


def test_navegador_mostra_so_pastas_e_os_arquivos_do_tipo_pedido(tmp_path):
    for nome in ("a_R1.fq.gz", "notas.txt", "g.fna"):
        (tmp_path / nome).write_text("")
    (tmp_path / "A").mkdir()
    assert tela.listar(tmp_path, extensoes=tela.EXT_FASTQ) == [("..", True), ("A", True), ("a_R1.fq.gz", False)]
    assert tela.listar(tmp_path, so_pastas=True) == [("..", True), ("A", True)]


def test_caminho_colado_do_windows():
    caminho, avisos = tela.caminho_digitado(r"C:\Users\ana\OneDrive\corrida 1")
    assert caminho == "/mnt/c/Users/ana/OneDrive/corrida 1"
    assert any("OneDrive" in a for a in avisos) and any("/mnt" in a for a in avisos)
    assert tela.caminho_digitado("   ") == ("", [])


def test_comando_do_lote_so_lista_amostras_quando_ha_desmarcadas(tmp_path):
    busca = tela.amostras.Busca(amostras=[tela.amostras.Amostra(n, [], []) for n in ("a", "b")])
    form = tela.formulario_lote({}, tmp_path, busca, ["a", "b"], juntar_lanes=True)
    form.campos[1].valor = "/s/lote"
    assert form.argv() == ["lote", "--pasta", str(tmp_path), "-o", "/s/lote", "--juntar-lanes", "-t", "1"]
    form.campos[0].valor = ["b"]
    assert form.argv()[-4:] == ["--amostras", "b", "-t", "1"]


def test_indices_instalados_sao_listados(tmp_path):
    for nome, mascara in (("porco", None), ("bacterias", {"rodadas": 2})):
        (tmp_path / nome).mkdir()
        (tmp_path / nome / "indices.json").write_text(json.dumps(
            dict(fasta=f"/g/{nome}.fna.gz", partes=4, indices=["parte1.mmi"], mascara=mascara)))
    (tmp_path / "vazia").mkdir()
    achados = tela.indices_instalados([tmp_path, tmp_path / "nao_existe"])
    assert [Path(p).name for p, _ in achados] == ["bacterias", "porco"]
    assert "vírus preservados" in achados[0][1] and "4 parte(s), sem máscara; porco.fna.gz" in achados[1][1]


def test_partes_sugeridas_pela_memoria():
    gb = 1024 ** 3
    tamanhos = [100_000_000] * 30                                # 3 Gb em 30 cromossomos, como um mamífero
    partes, texto = tela.explicar_partes(tamanhos, 8 * gb)
    assert partes == 4 and "3,00 Gb" in texto and tela.memoria.gb(8 * gb) in texto
    assert tela.explicar_partes(tamanhos, 30 * gb)[0] == 1
    assert tela.explicar_partes(tamanhos, 1 * gb)[0] is None


def test_encurtar_e_quebrar():
    assert tela.encurtar("/a/b/c/arquivo.fq", 10) == "…rquivo.fq"
    assert tela.encurtar("curto", 10) == "curto"
    assert tela.quebrar("   " + "palavra " * 5, 20)[1].startswith("     palavra")


def test_rodape_e_titulo_cortados_mantem_o_esc_e_a_reticencia():
    rodape = "↑↓ campo · Enter edita · e digita · Del apaga · Esc volta"
    assert tela.encaixar_rodape(rodape, 80) == rodape
    assert tela.encaixar_rodape(rodape, 30) == "↑↓ campo · Esc volta"
    assert tela.cortar("Gene-In Builder · título comprido", 20) == "Gene-In Builder · t…"


def test_preferencias_adulteradas_nao_derrubam_a_tela(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    (tmp_path / "genein-builder").mkdir()
    (tmp_path / "genein-builder" / "tela.json").write_text(json.dumps(
        dict(threads="muitos", hospedeiro="/não/é/lista", contaminantes=[1, 2], phix="sim", ultima_pasta=7,
             remocao_esperada="80,99", outra=1)))
    pref = tela.ler_preferencias()
    assert pref == {"remocao_esperada": "80,99"}
    form = tela.formulario_run(pref)
    assert form.valores()["threads"] == 1 and form.valores()["hospedeiro"] == []


def test_formulario_lista_o_que_falta_e_lembra_indices(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    form = tela.formulario_run({"hospedeiro": ["/idx/h"], "threads": 3})
    assert form.faltando() == ["FASTQ R1", "FASTQ R2", "Pasta de saída (nova)"]
    assert form.valores()["hospedeiro"] == ["/idx/h"] and form.valores()["threads"] == 3
    tela.gravar_preferencias(tela.lembrar({}, form))
    assert tela.ler_preferencias() == {"threads": 3, "hospedeiro": ["/idx/h"], "contaminantes": [], "phix": True,
                                       "remocao_esperada": ""}
    (tmp_path / "genein-builder" / "tela.json").write_text("isto não é json")
    assert tela.ler_preferencias() == {}


def test_etapa_vem_do_manifesto(tmp_path):
    assert tela.etapa_atual(tmp_path) is None
    (tmp_path / "manifesto_execucao.json").write_text(json.dumps(
        {"estado": "em_execucao", "etapa_em_curso": "montagem", "segundos_etapas": {"filtro": 3.2}}))
    assert tela.etapa_atual(tmp_path) == ("em_execucao", "montagem", {"filtro": 3.2})


def test_execucao_guarda_a_saida_e_o_codigo():
    execucao = tela.Execucao(["--version"])
    execucao.esperar()
    assert execucao.codigo == 0
    assert list(execucao.linhas) == [f"genein-builder {tela.__version__}"]
    recusa = tela.Execucao(["run", "-1", "nao_existe_R1.fq", "-2", "nao_existe_R2.fq", "-o", "/nao/existe/saida"])
    recusa.esperar()
    assert recusa.codigo == 2 and tela.descrever_codigo(2).startswith("código 2: recusado")


def escrever_saida(pasta, estado="concluido", status="ok", contigs=14):
    pasta.mkdir()
    (pasta / "manifesto_execucao.json").write_text(json.dumps({"estado": estado}))
    leituras = dict(pares_entrada=100, filtro=[{"indice": "h"}], pares_filtrados=60, pares_montados=50,
                    pares_nao_montados=10)
    resumo = dict(status=status, leituras=leituras, contigs=dict(total=contigs, maior=868, por_cobertura={"< 2×": 8}),
                  fragmentos=dict(curtos_50_199=10), contigs_restritos=dict(total=0))
    (pasta / "resumo.json").write_text(json.dumps(resumo, ensure_ascii=False))
    return pasta


def test_resultado_explicado_em_taxas_x_de_y(tmp_path):
    texto = "\n".join(tela.explicar_resultado(escrever_saida(tmp_path / "s")))
    assert "STATUS: ok" in texto
    assert "40/100 (40%)" in texto and "50/100 (50%)" in texto and "10/100 (10%)" in texto
    assert "14 contigs" in texto and "8/14 (57%)" in texto
    assert "não é diagnóstico" in texto


def test_lote_explicado(tmp_path):
    (tmp_path / "lote.tsv").write_text(
        "amostra\tsituacao\tstatus\tpares_entrada\tpares_removidos\tcontigs\tfragmentos_50_199\tpares_nao_montados"
        "\tpasta\tr1\tr2\terro\n"
        "a\tconcluida\tok\t100\t40\t3\t2\t10\t/s/a\tr1\tr2\t\n"
        "b\trecusada\t\t\t\t\t\t\t/s/b\t\t\tdisco insuficiente\n", encoding="utf-8")
    texto = "\n".join(tela.explicar_lote(tmp_path))
    assert "1/2 (50%) amostras terminaram" in texto
    assert "removidos 40/100 (40%)" in texto and "b: RECUSADA (disco insuficiente)" in texto


def test_resultado_sem_registros_e_execucao_incompleta(tmp_path):
    texto = "\n".join(tela.explicar_resultado(escrever_saida(tmp_path / "a", status="sem_registros", contigs=0)))
    assert "não estabelece ausência de vírus" in texto and "cobertura" not in texto
    incompleta = "\n".join(tela.explicar_resultado(escrever_saida(tmp_path / "b", estado="interrompido")))
    assert "não terminou (estado: interrompido)" in incompleta


def test_tela_sem_terminal_recusa_com_codigo_2(capsys):
    assert cli.main(["tela"]) == 2
    assert "terminal interativo" in capsys.readouterr().err


# ---------- a tela de verdade, num pseudo-terminal ----------

class Terminal:
    """`genein-builder tela` num pseudo-terminal (32x110 por padrão): envia teclas e espera textos na tela."""

    def __init__(self, cwd, env, linhas=32, colunas=110):
        mestre, escravo = pty.openpty()
        fcntl.ioctl(escravo, termios.TIOCSWINSZ, struct.pack("HHHH", linhas, colunas, 0, 0))
        self.processo = subprocess.Popen([sys.executable, "-m", "genein_builder.cli", "tela"], stdin=escravo,
                                         stdout=escravo, stderr=escravo, cwd=cwd, env=env, start_new_session=True)
        os.close(escravo)
        self.mestre, self.texto = mestre, ""

    def esperar(self, palavra, segundos=20, *, ignorar_quebras=False):
        fim = time.time() + segundos
        while time.time() < fim:
            observado = "".join(self.texto.split()) if ignorar_quebras else self.texto
            if palavra in observado:
                return
            prontos, _, _ = select.select([self.mestre], [], [], 0.2)
            if prontos:
                try:
                    self.texto += _ESCAPE.sub(" ", os.read(self.mestre, 65536).decode("utf-8", "replace"))
                except OSError:
                    break
        raise AssertionError(f"'{palavra}' não apareceu na tela; fim do que apareceu: {self.texto[-500:]!r}")

    def teclas(self, *sequencia):
        for tecla in sequencia:
            os.write(self.mestre, tecla.encode())
            time.sleep(0.15)

    def fechar(self, segundos=20):
        try:
            return self.processo.wait(timeout=segundos)
        finally:
            os.close(self.mestre)


def ambiente(tmp_path, **mudancas):
    env = {k: v for k, v in os.environ.items() if k != "XDG_CONFIG_HOME"}
    return dict(env, HOME=str(tmp_path), TERM="xterm", LANG="C.UTF-8", **mudancas)


def test_tela_abre_confere_o_ambiente_e_sai(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("j", "j", "j", "\r")
    t.esperar("Python")
    t.teclas("\x1b", "q")
    assert t.fechar() == 0


def test_tela_pequena_mantem_o_esc_no_rodape_e_o_catalogo_volta_a_lista(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path), linhas=16, colunas=60)
    t.esperar("Menu")
    t.teclas("j", "\r")
    t.esperar("Gerenciar referências")
    t.teclas("\r")
    t.esperar("Baixar do NCBI")
    t.esperar("Esc volta")
    t.texto = ""
    t.teclas("\x1b")
    t.esperar("Enter segue")                             # Esc no formulário volta à lista do catálogo
    t.teclas("\x1b", "q")
    assert t.fechar() == 0


def test_tela_avisa_ao_abrir_quando_falta_ferramenta(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path, PATH=str(tmp_path)))
    t.esperar("Falta instalar")
    t.teclas("j", "j", "j")
    t.esperar("minimap2 e o MEGAHIT estão instalados")     # a descrição da opção marcada aparece embaixo
    t.teclas("\r")
    t.esperar("instalar.sh")
    t.teclas("\x1b", "\x1b")
    assert t.fechar() == 0


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")), reason="minimap2/MEGAHIT fora do PATH")
def test_tela_roda_um_lote_pela_interface(tmp_path):
    pasta = tmp_path / "corrida"
    pasta.mkdir()
    for amostra in ("a", "b"):
        for lado in ("R1", "R2"):
            shutil.copy(EXEMPLO / f"{lado}.fq.gz", pasta / f"{amostra}_{lado}.fq.gz")
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("\r")
    t.esperar("Escolher")
    t.teclas("/", "\x15", f"{pasta}\r")
    t.esperar("2 de 2 marcadas")
    t.teclas(" ", "\r")                              # desmarca a primeira e continua
    t.esperar("Pasta do lote")
    t.teclas(*["j"] * 9, "\r")
    t.esperar("sem filtro de hospedeiro")                # uma confirmação só, já com o comando
    t.esperar("Comando: genein-builder lote")
    t.teclas("\r")
    t.esperar("Processamento concluído", segundos=300)
    t.teclas("\r")
    t.esperar("amostras terminaram")
    t.teclas("\x1b", "\x1b", "q")
    assert t.fechar() == 0
    lote = tmp_path / "genein_saidas" / "corrida"
    tabela = (lote / "lote.tsv").read_text(encoding="utf-8").splitlines()
    assert len(tabela) == 2 and tabela[1].startswith("b\tconcluida\tok\t59")
    assert not (lote / "a").exists()


@pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("megahit")), reason="minimap2/MEGAHIT fora do PATH")
def test_tela_roda_o_exemplo_pela_interface(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("\r")
    t.esperar("Escolher")
    t.teclas("/", f"{EXEMPLO / 'R1.fq.gz'}\r")      # colar por cima do caminho sugerido, sem Ctrl+U
    t.esperar("FASTQ R2")
    t.teclas(*["j"] * 10, "\r")
    t.esperar("sem filtro de hospedeiro")
    t.teclas("\r")
    t.esperar("Processamento concluído", segundos=300)
    t.teclas("\x1b", "q")
    assert t.fechar() == 0
    saida = tmp_path / "genein_saidas" / "pcv2_pequeno"           # R2 e saída sugeridos a partir do R1
    assert "STATUS: ok" in (saida / "RESUMO.txt").read_text(encoding="utf-8")
    manifesto = json.loads((saida / "manifesto_execucao.json").read_text(encoding="utf-8"))
    assert manifesto["estado"] == "concluido"
    assert manifesto["comando"] == (f"genein-builder run -1 {EXEMPLO / 'R1.fq.gz'} -2 {EXEMPLO / 'R2.fq.gz'} "
                                    f"-o {saida} -t 1")
    prefs = json.loads((tmp_path / ".config" / "genein-builder" / "tela.json").read_text())
    assert prefs["threads"] == 1
    assert prefs["pasta_resultados"] == str(saida.parent)
    assert prefs["ultima_pasta"] == str(EXEMPLO)


# ---------- 1.1.1: caminho com espaço ou acento recusado na escolha, não no fim ----------

def _amostras_em_pasta_com_acento(tmp_path):
    pasta = tmp_path / "Área de Trabalho" / "Amostras João"
    pasta.mkdir(parents=True)
    for lado in ("R1", "R2"):
        shutil.copy(EXEMPLO / f"{lado}.fq.gz", pasta / f"pcv2_{lado}.fq.gz")
    return pasta


def test_tela_recusa_r1_em_pasta_com_acento_ao_escolher(tmp_path):
    pasta = _amostras_em_pasta_com_acento(tmp_path)
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("\r")
    t.esperar("Escolher")
    t.teclas("/", f"{pasta / 'pcv2_R1.fq.gz'}\r")
    t.esperar("Mova (ou copie)")                         # explicado já na escolha do arquivo
    assert "FASTQ R2" not in t.texto and "letras ASCII" not in t.texto
    t.teclas("\x1b")
    t.esperar("Menu")
    t.teclas("q")
    assert t.fechar() == 0


def test_tela_recusa_pasta_de_lote_com_acento_ao_escolher(tmp_path):
    pasta = _amostras_em_pasta_com_acento(tmp_path)
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("\r")
    t.esperar("Escolher")
    t.teclas("/", "\x15", f"{pasta}\r")
    t.esperar("Mova (ou copie)")
    assert "marcadas" not in t.texto
    t.teclas("\x1b")
    t.esperar("Menu")
    t.teclas("q")
    assert t.fechar() == 0


def test_tela_recusa_saida_com_acento_ao_digitar(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("\r")
    t.esperar("Escolher")
    t.teclas("/", f"{EXEMPLO / 'R1.fq.gz'}\r")
    t.esperar("FASTQ R2")
    t.teclas("j", "j", "e", "\x15", f"{tmp_path / 'Área de Trabalho' / 'saida nova'}\r")
    t.esperar("Mova (ou copie)")
    t.teclas("\x1b")                                     # fecha o aviso e volta ao formulário
    t.esperar("FASTQ R2")
    t.teclas("\x1b", "q")
    assert t.fechar() == 0


def test_ver_resultado_em_pasta_sem_resultado_explica_o_que_escolher(tmp_path):
    vazia = tmp_path / "vazia"
    vazia.mkdir()
    t = Terminal(tmp_path, ambiente(tmp_path))
    t.esperar("Menu")
    t.teclas("j", "j", "\r")
    t.esperar("Escolher")
    t.teclas("/", "\x15", f"{vazia}\r")
    t.esperar("resultado do Gene-In Builder")
    assert "saída do run" not in t.texto
    t.teclas("q")
    assert t.fechar() == 0


def test_menu_em_terminal_minimo(tmp_path):
    t = Terminal(tmp_path, ambiente(tmp_path), linhas=16, colunas=60)
    try:
        t.esperar("Processar amostras")
        t.esperar("Gerenciar referências")
        t.esperar("Consultar resultados")
        t.esperar("Verificar ambiente")
    finally:
        t.teclas("q")
        assert t.fechar() == 0


def test_resultado_antigo_e_so_restritos(tmp_path):
    pasta = escrever_saida(tmp_path / "anterior", status="so_fragmentos", contigs=0)
    arquivo = pasta / "resumo.json"
    r = json.loads(arquivo.read_text())
    r.update(versao="1.1.1", contigs_restritos={"total": 1})
    r["fragmentos"]["curtos_50_199"] = 0
    arquivo.write_text(json.dumps(r))
    texto = "\n".join(tela.explicar_resultado(pasta))
    assert "STATUS: so_fragmentos" in texto and "abaixo de 200 pb" in texto
    assert "integração opcional" in texto and "entregue a pasta inteira" not in texto
    assert "não se aplica" in tela._taxa(0, 0)


def test_resultados_independentes_da_entrada(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    entrada = tmp_path / "entrada"
    entrada.mkdir()
    pref = {"ultima_pasta": str(entrada)}
    assert tela.pasta_resultados(pref) == tmp_path
    padrao = tmp_path / "genein_saidas"
    padrao.mkdir()
    assert tela.pasta_resultados(pref) == padrao
    personalizada = tmp_path / "outros"
    lote = personalizada / "lote"
    lote.mkdir(parents=True)
    (lote / "lote.tsv").touch()
    ui = tela.Interface.__new__(tela.Interface)
    ui.pref = pref
    ui.navegador = lambda *a, **kw: str(lote)
    ui.ver_saida = lambda p: None
    ui.ver_resultado()
    gravada = tela.ler_preferencias()
    assert gravada["ultima_pasta"] == str(entrada)
    assert tela.pasta_resultados(gravada) == personalizada
    ui.navegador = lambda *a, **kw: str(entrada)
    ui.ver_resultado()
    assert tela.ler_preferencias() == gravada
    personalizada.rename(tmp_path / "movida")
    assert tela.pasta_resultados(gravada) == padrao


@pytest.mark.parametrize("altura,largura", [(16, 60), (24, 80)])
def test_navegacao_e_detalhes_em_janela_estreita(tmp_path, altura, largura):
    entrada = tmp_path / "leituras"
    entrada.mkdir()
    saidas = tmp_path / "genein_saidas"
    (saidas / "amostra_final").mkdir(parents=True)
    nome = "prefixo_importante_" + "a" * 70 + "_R1.fq.gz"
    arquivo = entrada / nome
    arquivo.touch()
    t = Terminal(entrada, ambiente(tmp_path), linhas=altura, colunas=largura)
    t.esperar("Menu")
    t.teclas("j", "j", "\r")
    t.esperar("pasta de resultados")
    t.esperar("amostra_final")
    t.teclas("\x1b", "k", "k", "\r")
    t.esperar("FASTQ R1 ou pasta do lote")
    t.esperar("_R1.fq.gz")
    t.teclas("j", "?")
    t.esperar("Caminho completo")
    t.esperar("prefixo_importante", ignorar_quebras=True)
    t.teclas("\x1b", "\r")
    t.esperar("sem filtro de hospedeiro")
    t.esperar("? detalhes")
    t.texto = ""
    t.teclas("?")
    t.esperar("prefixo_importante", ignorar_quebras=True)
    t.teclas("\x1b", "\x1b", "q")
    assert t.fechar() == 0


def test_confirmacao_longa_permite_ler_ate_o_fim_e_cancelar():
    ui = tela.Interface.__new__(tela.Interface)
    ui.tela = type("Janela", (), {"getmaxyx": lambda self: (16, 60)})()
    linhas = []
    teclas = iter([tela.curses.KEY_NPAGE, tela.curses.KEY_NPAGE, tela.ESC])
    ui.tecla = lambda: next(teclas)
    ui.moldura = lambda pergunta, rodape: "rola" in rodape
    ui.escrever = lambda y, x, valor, *a: linhas.append(valor)
    assert ui.confirmar("Continuar?", "texto " * 220 + "FIM") is None
    assert any(linha.endswith("FIM") for linha in linhas)
