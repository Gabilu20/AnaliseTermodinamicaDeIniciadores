# ==============================================================================
# SCRIPT COMPLETO (Partes 1, 1b, 2 e 3) — versão com ONE/CLAD/GEM em todos os gráficos,
# tema científico e gráficos novos de ΔTm (<= 3 °C) e %GC (40–60%).
# Rode de cima para baixo (ou cada PARTE separadamente, na ordem). Saídas em "resultados/".
# ==============================================================================

# ==============================================================================
# PARTE 1/3 — DADOS, SEQUÊNCIAS DO GENBANK, MAPEAMENTO, IDENTIDADE E COMPATIBILIDADE
# ------------------------------------------------------------------------------
# Saídas (pasta "resultados/"):
#   - parte1_tabelas.xlsx  (primers, identidade cruzada, compatibilidade, mapeamento)
#   - fig1_identidade_cruzada.png, fig2_compatibilidade_pares.png
#   - parte1.rds           (objetos usados nas Partes 2 e 3)
# ==============================================================================

# ---- 0. Pacotes --------------------------------------------------------------
pkgs_cran <- c("tidyverse", "rentrez", "writexl", "patchwork", "gridExtra")
novos <- setdiff(pkgs_cran, rownames(installed.packages()))
if (length(novos)) install.packages(novos)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("Biostrings", "pwalign"))
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)

# Biostrings e pwalign ANTES do tidyverse, para as funções do dplyr prevalecerem
suppressPackageStartupMessages({
  library(Biostrings); library(pwalign); library(tidyverse); library(rentrez)
  library(writexl); library(patchwork)
})

# Biostrings ANTES do tidyverse, para que as funções do dplyr prevaleçam
suppressPackageStartupMessages({
  library(Biostrings); library(pwalign); library(tidyverse); library(patchwork); library(writexl)
})
# ---- Tema científico (vale para TODAS as figuras) ------------------------------
# Fundo branco, moldura preta, grade bem discreta, texto preto, paleta amigável a daltônicos.
tema_cient <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          panel.grid.minor = element_blank(),
          axis.text = element_text(colour = "black"),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          strip.background = element_rect(fill = "grey93", colour = "black", linewidth = 0.5),
          strip.text = element_text(face = "bold", colour = "black"),
          legend.key = element_blank(), legend.background = element_blank(),
          plot.title = element_text(face = "bold", size = base_size + 1),
          plot.subtitle = element_text(colour = "grey25", size = base_size - 2),
          plot.title.position = "plot")
}
PAL_CIENT <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7A7A7A",
               "#000000", "#882255", "#44AA99", "#117733", "#AA4499", "#999933")  # Okabe-Ito + extras
pal_cient <- function(n) rep_len(PAL_CIENT, n)
theme_set(tema_cient())

# ---- 1. Configurações (ajuste aqui) -------------------------------------------
DIR_OUT     <- "resultados"
FASTA_LOCAL <- file.path(DIR_OUT, "genbank.fasta")  # cache; se estiver sem internet,
# coloque aqui um FASTA com os acessos
LIM_IDENT   <- 80    # % mínima de identidade para considerar que o primer "liga"
N_3         <- 5     # nº de nucleotídeos que definem a extremidade 3'
MAX_MM_3    <- 1     # máx. de mismatches tolerados nesses N_3 nt
TOL_AMP     <- 0.20  # tolerância (±20%) do tamanho do amplicon vs. esperado
dir.create(DIR_OUT, showWarnings = FALSE)

# ---- 2. Dados dos primers (transcritos do PDF) ---------------------------------
# NA = "_" no PDF. Hp_* = hairpin (PBLAST, IDT, MERCK).
primers <- tribble(
  ~conjunto, ~nome, ~seq, ~produto_pb,
  ~Tm_Fabricante, ~Tm_PBLAST, ~Tm_IDT, ~Tm_MERCK, ~Tm_OLP,
  ~GC_PBLAST, ~GC_IDT, ~GC_MERCK, ~GC_OLP,
  ~Hp_PBLAST, ~Hp_IDT, ~Hp_MERCK,
  ~NN_Owczarzy, ~NN_SL98, ~NN_vonAhsen, ~GC_formula, ~Wallace,
  # --- L1L2 -------------------------------------------------------------------
  "L1L2", "L1", "GGGGAGGGGCGTTCTGCGAA", 127,
  65.0, 67.0, 65.0, 76.4, 65.6,   70.0, 70.0, 70.0, 70.0,   4, 3, 1,   70.8, 63.4, 65.6, 54.9, 68.0,
  "L1L2", "L2", "GGCCCACTATATTACACCAACCCC", 127,
  59.3, 62.8, 59.3, 68.6, 59.2,   54.2, 54.2, 54.2, 54.2,   4, 3, 0,   65.8, 58.7, 59.2, 54.0, 74.0,
  # --- F3B3 (qPCR, 217 pb) ----------------------------------------------------
  "F3B3", "F3", "TGATATTAAAGGTAAGTGCTTGG", 217,
  50.6, 54.4, 50.6, 58.8, 48.7,   34.8, 34.8, 34.8, 34.8,   4, 3, 1,   57.0, 50.5, 48.7, 44.8, 62.0,
  "F3B3", "B3", "CGGTATAGATATTACTACTACACAC", 217,
  49.9, 54.0, 49.9, 52.5, 48.2,   36.0, 36.0, 36.0, 36.0,   8, 10, 1,  56.3, 50.0, 48.2, 47.7, 68.0,
  # --- Leish 1 / Leish 2 ------------------------------------------------------
  "Leish1Leish2", "Leish1", "AACTTTTCTGGTCCTCCGGGTAG", 120,
  NA, 61.8, 58.2, 67.2, 58.1,     52.2, 52.2, 52.2, 52.2,   4, 2, 0,   64.9, 57.9, 58.1, 51.9, 70.0,
  "Leish1Leish2", "Leish2", "ACCCCCAGTTTCCCGCC", 120,
  NA, 61.7, 61.1, 69.6, 61.0,     70.6, 70.6, 70.6, 70.6,   2, 3, 0,   66.3, 58.3, 61.0, 49.1, 58.0,
  # --- Ln-PCR 1ª reação (603 pb) ----------------------------------------------
  "LnPCR_1a", "R221", "GGTTCCTTTCCTGATTTACG", 603,
  51.0, 54.0, 51.0, 60.0, 49.6,   45.0, 45.0, 45.0, 45.0,   2, 10, 0,  57.0, 50.5, 49.6, 44.6, 58.0,
  "LnPCR_1a", "R332", "GGCCGGTAAAGGCCGAATAG", 603,
  58.3, 60.8, 58.3, 68.3, 58.1,   60.0, 60.0, 60.0, 60.0,   6, 2, 5,   64.2, 57.3, 58.1, 50.8, 64.0,
  # --- Ln-PCR 2ª reação (interna) ---------------------------------------------
  "LnPCR_2a", "R223", "TCCCATCGCAACCTCGGTT", NA,
  59.3, 61.5, 59.3, 70.0, 58.8,   57.9, 57.9, 57.9, 57.9,   6, 2, 1,   65.2, 58.1, 58.8, 48.1, 60.0,
  "LnPCR_2a", "R333", "AAAGCGGGCGCGGTGCTG", NA,
  65.1, 66.9, 65.1, 76.0, 65.5,   72.2, 72.2, 72.2, 72.2,   4, 5, 2,   70.6, 63.7, 65.5, 52.0, 62.0,
  # --- LAMP FIP/BIP -----------------------------------------------------------
  "LAMP_FIPBIP", "LeishFIP", "GAGTCGAACTATTCTAAAGCGCTTGATATTAAAGGTAAGTGCTTGGA", NA,
  63.8, NA, 63.8, 77.0, 63.1,     NA, 38.3, 38.3, 38.3,     NA, 5, 3,   71.3, 65.1, 63.1, 61.2, 130.0,
  "LAMP_FIPBIP", "LeishBIP", "GAAGACCCAGTCTGAGGTAGTGTAGTGTACGAGTAATGTCAGTT", NA,
  65.0, NA, 65.0, 75.9, 65.4,     NA, 45.5, 45.5, 45.5,     NA, 4, 3,   72.9, 66.3, 65.4, 63.2, 128.0,
  # --- LAMP F3/B3 -------------------------------------------------------------
  "LAMP_F3B3", "F3_LAMP", "CCTTAGGTGGTGATTCTCTT", NA,
  51.4, 54.0, 51.4, 57.3, 50.0,   45.0, 45.0, 45.0, 45.0,   5, 7, 0,   57.4, 50.4, 50.0, 44.6, 58.0,
  "LAMP_F3B3", "B3_LAMP", "CACACAAATACATACTACAGCAATA", NA,
  51.2, 55.5, 51.2, 57.4, 49.1,   32.0, 32.0, 32.0, 32.0,   3, 10, 0,  57.7, 51.4, 49.1, 46.0, 66.0
) %>% mutate(pb = nchar(seq))

# Conferência: comprimentos informados no PDF
pb_pdf <- c(L1 = 20, L2 = 24, F3 = 23, B3 = 25, Leish1 = 23, Leish2 = 17, R221 = 20,
            R332 = 20, R223 = 19, R333 = 18, LeishFIP = 47, LeishBIP = 44,
            F3_LAMP = 20, B3_LAMP = 25)
chk <- primers %>% filter(pb != pb_pdf[nome])
if (nrow(chk)) warning("Comprimento diferente do PDF em: ", paste(chk$nome, collapse = ", "))

# Pares de primers (amp_esperado = produto visualizado no gel, quando existe)
pares <- tribble(
  ~par,              ~p1,       ~p2,       ~amp_esperado,
  "L1L2",            "L1",      "L2",      127,
  "F3B3",            "F3",      "B3",      217,
  "Leish1Leish2",    "Leish1",  "Leish2",  120,
  "LnPCR_1a",        "R221",    "R332",    603,
  "LnPCR_2a",        "R223",    "R333",    NA,
  "LAMP_FIP_BIP",    "LeishFIP","LeishBIP",NA,
  "LAMP_F3_B3",      "F3_LAMP", "B3_LAMP", NA
)

# FIP/BIP são primers compostos (F1c+F2 / B1c+B2). Para mapear no alvo, usa-se a
# parte 3' (F2/B2); a parte 5' (F1c/B1c) entra como "primer" extra só p/ identidade.
# >>> Ajuste o tamanho da parte 5' (F1c/B1c) se conhecer o desenho exato <<<
LAMP_5P <- c(LeishFIP = 22, LeishBIP = 22)

prim_aln <- primers %>% transmute(nome, seq_aln = seq)
for (nm in names(LAMP_5P)) {
  s <- primers$seq[primers$nome == nm]; k <- LAMP_5P[[nm]]
  prim_aln$seq_aln[prim_aln$nome == nm] <- substring(s, k + 1)
  prim_aln <- bind_rows(prim_aln, tibble(
    nome = paste0(nm, ifelse(nm == "LeishFIP", "_F1c", "_B1c")),
    seq_aln = substring(s, 1, k)))
}

# ---- 3. Sequências do GenBank --------------------------------------------------
# Acessos listados no PDF (a ordem no PDF está embaralhada; todos são testados
# contra todos os primers, então a associação conjunto↔acesso não é necessária).
acessos <- c("HQ585884.1", "AJ131633.1", "MT066190.1", "MH605317.1", "PQ202463.1",
             "PP848102.1", "MN757921.1", "MN757920.1", "PX467116.1", "PX070520.1",
             "MW959170.1")

carregar_genbank <- function(acessos, arquivo) {
  alvos <- if (file.exists(arquivo)) readDNAStringSet(arquivo) else DNAStringSet()
  if (length(alvos)) names(alvos) <- sub("\\s.*$", "", names(alvos))
  faltam <- setdiff(acessos, names(alvos))
  for (ac in faltam) {
    message("Baixando ", ac, " ...")
    txt <- tryCatch(entrez_fetch(db = "nuccore", id = ac, rettype = "fasta", retmode = "text"),
                    error = function(e) NULL)
    if (is.null(txt) || !grepl("^>", txt)) { warning("Não foi possível baixar ", ac); next }
    tmp <- tempfile(fileext = ".fasta"); writeLines(txt, tmp)
    s <- readDNAStringSet(tmp); names(s) <- ac
    alvos <- c(alvos, s); Sys.sleep(0.5)       # respeita o limite do NCBI
  }
  if (length(alvos)) writeXStringSet(alvos, arquivo)
  alvos[intersect(acessos, names(alvos))]
}
alvos <- carregar_genbank(acessos, FASTA_LOCAL)
if (!length(alvos)) stop("Nenhuma sequência carregada. Verifique a internet ou coloque o FASTA em ", FASTA_LOCAL)
message(length(alvos), " sequências carregadas: ", paste(names(alvos), collapse = ", "))

# ---- 4. Funções de alinhamento ---------------------------------------------------
IUPAC <- c(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC",
           B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT")
comp_chr <- function(x) chartr("ACGTRYSWKMBDHVN-", "TGCAYRSWMKVHDBN-", toupper(x))
rc_chr <- function(x) vapply(x, function(s) paste(rev(strsplit(comp_chr(s), "")[[1]]), collapse = ""),
                             character(1), USE.NAMES = FALSE)
iupac_ok <- function(a, b) {                       # TRUE se as bases são compatíveis
  mapply(function(x, y) {
    bx <- IUPAC[x]; by <- IUPAC[y]
    if (is.na(bx) || is.na(by)) return(FALSE)
    length(intersect(strsplit(bx, "")[[1]], strsplit(by, "")[[1]])) > 0
  }, a, b, USE.NAMES = FALSE)
}

MAT_ALVO <- nucleotideSubstitutionMatrix(match = 1, mismatch = -1, baseOnly = FALSE)

alinhar_fita <- function(primer_chr, alvo) {
  a <- pairwiseAlignment(DNAString(primer_chr), alvo, type = "overlap",   # permite primer "pendurado" nas pontas
                         substitutionMatrix = MAT_ALVO, gapOpening = 5, gapExtension = 2)
  list(score = score(a), pa = as.character(pattern(a)), ta = as.character(subject(a)),
       ini = start(subject(a)), fim = end(subject(a)),
       p_ini = start(pattern(a)), p_fim = end(pattern(a)), L = nchar(primer_chr))
}

melhor_hit <- function(primer_chr, alvo) {
  f <- alinhar_fita(primer_chr, alvo)
  r <- alinhar_fita(rc_chr(primer_chr), alvo)
  if (f$score >= r$score) {
    list(fita = "+", ini = f$ini, fim = f$fim, pa = f$pa, ta = f$ta, score = f$score,
         fora5 = f$p_ini - 1, fora3 = f$L - f$p_fim)
  } else {          # no rc, o 5' do primer é o fim do rc (e vice-versa)
    list(fita = "-", ini = r$ini, fim = r$fim, pa = rc_chr(r$pa), ta = rc_chr(r$ta), score = r$score,
         fora5 = r$L - r$p_fim, fora3 = r$p_ini - 1)
  }
}

metricas_hit <- function(h, n3 = N_3) {
  p <- strsplit(h$pa, "")[[1]]; t <- strsplit(h$ta, "")[[1]]
  ok <- iupac_ok(p, t)
  pos_p <- which(p != "-")
  L <- length(pos_p) + h$fora5 + h$fora3            # comprimento total do primer
  n_ok <- sum(ok & p != "-")
  cobertura    <- 100 * length(pos_p) / L
  ident_total  <- 100 * n_ok / L
  ident_regiao <- 100 * n_ok / length(pos_p)
  k_in <- max(n3 - h$fora3, 0)                      # nt do 3' dentro da sequência
  mm3  <- min(h$fora3, n3) + if (k_in > 0) sum(!ok[tail(pos_p, k_in)]) else 0
  tibble(ident = if (cobertura >= 60) ident_regiao else ident_total,   # identidade efetiva
         ident_total = ident_total, cobertura = cobertura,
         nt_fora_5 = h$fora5, nt_fora_3 = h$fora3,
         mismatches = sum(!ok & p != "-" & t != "-"),
         gaps = sum(p == "-") + sum(t == "-"),
         mm_3 = mm3,
         ultimo_nt_ok = (h$fora3 == 0) && ok[tail(pos_p, 1)])
}
# ---- 5. Alinhar todos os primers contra todas as sequências -------------------------
grade <- expand_grid(i = seq_len(nrow(prim_aln)), j = seq_along(alvos))
lst <- vector("list", nrow(grade))
for (k in seq_len(nrow(grade))) {
  i <- grade$i[k]; j <- grade$j[k]
  if (j == 1) message("Alinhando ", prim_aln$nome[i], " ...")
  h <- melhor_hit(prim_aln$seq_aln[i], alvos[[j]])
  lst[[k]] <- bind_cols(
    tibble(primer = prim_aln$nome[i], acesso = names(alvos)[j], tam_alvo = width(alvos)[j],
           fita = h$fita, ini = h$ini, fim = h$fim, score = h$score,
           aln_primer = h$pa, aln_alvo = h$ta),
    metricas_hit(h))
}
hits <- bind_rows(lst)

# ---- 6. Identidade cruzada (primer x sequência) ---------------------------------------
tab_ident <- hits %>%
  mutate(ident = round(ident, 1)) %>%
  select(primer, acesso, ident) %>%
  pivot_wider(names_from = acesso, values_from = ident) %>%
  arrange(match(primer, prim_aln$nome))

p_ident <- hits %>%
  mutate(primer = factor(primer, levels = rev(prim_aln$nome))) %>%
  ggplot(aes(acesso, primer, fill = ident)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(ident), colour = ident > 60), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, limits = c(0, 100), name = "Identidade (%)") +
  labs(title = "Identidade de cada primer com cada sequência do GenBank",
       subtitle = "Melhor alinhamento nas duas fitas; identidade sobre o comprimento total do primer (FIP/BIP: parte 3' F2/B2 + parte 5' separada)",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(DIR_OUT, "fig1_identidade_cruzada.png"), p_ident, width = 11, height = 8, dpi = 300, bg = "white")

# ---- 7. Mapeamento e compatibilidade dos pares ------------------------------------------
len_aln <- setNames(nchar(prim_aln$seq_aln), prim_aln$nome)   # comprimento do trecho alinhado

# Acessos de referência (top 2 do BLAST do forward, alinhados no MEGA)
ref_por_par <- tribble(
  ~par,            ~acesso,
  "L1L2",          "HQ585884.1",
  "L1L2",          "AJ131633.1",
  "F3B3",          "MT066190.1",
  "F3B3",          "MH605317.1",
  "Leish1Leish2",  "PQ202463.1",
  "Leish1Leish2",  "PP848102.1",
  "LnPCR_1a",      "MN757921.1",
  "LnPCR_1a",      "MN757920.1",
  "LnPCR_2a",      "PX467116.1",
  "LnPCR_2a",      "PX070520.1",
  "LAMP_FIP_BIP",  "MT066190.1",
  "LAMP_FIP_BIP",  "MH605317.1",
  "LAMP_F3_B3",    "MT066190.1",
  "LAMP_F3_B3",    "MW959170.1"
)
stopifnot(all(ref_por_par$acesso %in% names(alvos)))

# O sítio esperado do primer parceiro cabe dentro do registro?
# (primer "âncora" na fita fita, posições ini-fim; L = tamanho do parceiro;
#  A = amplicon esperado, pode ser NA; T = tamanho do registro)
cabe_parceiro <- function(fita, ini, fim, L, A, T) {
  ifelse(fita == "+",
         ifelse(is.na(A), fim + L, ini + A - 1) <= T,    # fim esperado do parceiro <= fim do registro
         ifelse(is.na(A), ini - L, fim - A + 1) >= 1)    # início esperado do parceiro >= 1
}

h1 <- hits %>% mutate(fora = nt_fora_5 + nt_fora_3) %>%
  select(p1 = primer, acesso, tam_alvo, fita1 = fita, ini1 = ini, fim1 = fim,
         id1 = ident, mm3_1 = mm_3, fora1 = fora)
h2 <- hits %>% mutate(fora = nt_fora_5 + nt_fora_3) %>%
  select(p2 = primer, acesso, fita2 = fita, ini2 = ini, fim2 = fim,
         id2 = ident, mm3_2 = mm_3, fora2 = fora)

mapeamento <- pares %>%
  crossing(tibble(acesso = names(alvos))) %>%
  left_join(h1, by = c("p1", "acesso")) %>%
  left_join(h2, by = c("p2", "acesso")) %>%
  left_join(ref_por_par %>% mutate(referencia = TRUE), by = c("par", "acesso")) %>%
  mutate(
    referencia   = replace_na(referencia, FALSE),
    convergentes = (fita1 == "+" & fita2 == "-" & ini1 < fim2) |
      (fita1 == "-" & fita2 == "+" & ini2 < fim1),
    amplicon     = pmax(fim1, fim2) - pmin(ini1, ini2) + 1,
    tam_ok       = is.na(amp_esperado) | abs(amplicon - amp_esperado) <= TOL_AMP * amp_esperado,
    compativel   = id1 >= LIM_IDENT & id2 >= LIM_IDENT & mm3_1 <= MAX_MM_3 & mm3_2 <= MAX_MM_3 &
      convergentes & tam_ok,
    # --- indeterminado: um primer liga, o outro não, e o sítio dele cairia fora do registro
    ancora1 = id1 >= LIM_IDENT,
    ancora2 = id2 >= LIM_IDENT,
    cabe_2  = cabe_parceiro(fita1, ini1, fim1, unname(len_aln[p2]), amp_esperado, tam_alvo),
    cabe_1  = cabe_parceiro(fita2, ini2, fim2, unname(len_aln[p1]), amp_esperado, tam_alvo),
    indeterminado = (ancora1 & !ancora2 & !cabe_2) | (ancora2 & !ancora1 & !cabe_1),
    parcial = (fora1 + fora2) > 0,        # algum primer com nt fora do registro
    status  = case_when(indeterminado ~ "indeterminado",
                        compativel ~ "compatível",
                        TRUE ~ "incompatível")
  ) %>%
  arrange(match(par, pares$par), acesso)

# Taxas: referência x cruzada; indeterminados saem do denominador
taxa_compat <- mapeamento %>%
  group_by(par) %>%
  summarise(
    n_ref            = sum(referencia),
    n_ref_indet      = sum(referencia & indeterminado, na.rm = TRUE),
    n_ref_avaliaveis = n_ref - n_ref_indet,
    compat_ref       = sum(compativel & referencia, na.rm = TRUE),
    taxa_ref_pct     = ifelse(n_ref_avaliaveis > 0, round(100 * compat_ref / n_ref_avaliaveis, 1), NA_real_),
    ident_p1_ref     = round(mean(id1[referencia]), 1),
    ident_p2_ref     = round(mean(id2[referencia]), 1),
    n_cruzadas       = sum(!referencia),
    n_cruz_indet     = sum(!referencia & indeterminado, na.rm = TRUE),
    n_cruz_avaliaveis = n_cruzadas - n_cruz_indet,
    compat_cruzada   = sum(compativel & !referencia, na.rm = TRUE),
    taxa_cruzada_pct = ifelse(n_cruz_avaliaveis > 0, round(100 * compat_cruzada / n_cruz_avaliaveis, 1), NA_real_),
    ident_p1_cruz    = round(mean(id1[!referencia]), 1),
    ident_p2_cruz    = round(mean(id2[!referencia]), 1),
    .groups = "drop") %>%
  arrange(match(par, pares$par))

tab_compat_matriz <- mapeamento %>%
  mutate(celula = ifelse(status == "indeterminado", "INDETERMINADO",
                         paste0(toupper(status), " (", amplicon, " pb)")),
         celula = ifelse(referencia, paste0(celula, " [ref]"), celula)) %>%
  select(par, acesso, celula) %>%
  pivot_wider(names_from = acesso, values_from = celula)

tab_mapeamento <- mapeamento %>%
  transmute(par, acesso, referencia, status, parcial,
            primer_1 = p1, fita_1 = fita1, inicio_1 = ini1, fim_1 = fim1, ident_1 = round(id1, 1),
            primer_2 = p2, fita_2 = fita2, inicio_2 = ini2, fim_2 = fim2, ident_2 = round(id2, 1),
            tam_registro = tam_alvo, amplicon_pb = amplicon, amplicon_esperado = amp_esperado,
            convergentes, tamanho_ok = tam_ok, compativel, indeterminado)

# Gráfico de compatibilidade
p_comp <- mapeamento %>%
  mutate(par = factor(par, levels = rev(pares$par)),
         rot = paste0(ifelse(status == "indeterminado", "", amplicon), ifelse(referencia, "*", ""))) %>%
  ggplot(aes(acesso, par, fill = status)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = rot), size = 3) +
  scale_fill_manual(values = c("compatível" = "#91cf60", "incompatível" = "#fc8d59",
                               "indeterminado" = "grey80"), name = NULL) +
  labs(title = "Compatibilidade de cada par de primers com cada sequência",
       subtitle = sprintf("Critério: identidade ≥ %d%%, ≤ %d mismatch nos %d nt 3', convergentes, amplicon ±%d%% | número = amplicon (pb) | * = acesso de referência | cinza = indeterminado (sítio fora do registro)",
                          LIM_IDENT, MAX_MM_3, N_3, TOL_AMP * 100),
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(DIR_OUT, "fig2_compatibilidade_pares.png"), p_comp, width = 11, height = 5, dpi = 300, bg = "white")

# ---- 8. Exportar ------------------------------------------------------------------------------
write_xlsx(list(Primers = primers, Pares = pares, Identidade_cruzada = tab_ident,
                Compat_taxa = taxa_compat, Compat_matriz = tab_compat_matriz,
                Mapeamento = tab_mapeamento, Hits_detalhado = hits),
           file.path(DIR_OUT, "parte1_tabelas.xlsx"))
saveRDS(list(primers = primers, pares = pares, prim_aln = prim_aln, hits = hits,
             mapeamento = mapeamento, alvos = alvos, LIM_IDENT = LIM_IDENT, MAX_MM_3 = MAX_MM_3,
             N_3 = N_3, DIR_OUT = DIR_OUT),
        file.path(DIR_OUT, "parte1.rds"))

print(p_ident); print(p_comp)
print(taxa_compat)

message("Parte 1 concluída. Resultados em: ", normalizePath(DIR_OUT))
# ==============================================================================
# PARTE 1b — VALIDAÇÃO POR MONTAGEM IN SILICO (registros parciais que se sobrepõem)
# ------------------------------------------------------------------------------
# Quando nenhum registro do GenBank cobre o amplicon inteiro (ex.: Leish1/Leish2),
# monta-se uma sequência composta a partir de dois registros que se sobrepõem e
# avalia-se o par nela.
#
# Rode DEPOIS da Parte 1 (precisa dos objetos e das funções dela na sessão).
# Saídas (pasta "resultados/"):
#   - parte1b_montagens.xlsx   (montagens, sobreposição e avaliação do par)
#   - montagens_insilico.fasta (sequências compostas)
#   - fig3b_montagens.png      (esquema: registros A e B, sobreposição, primers e amplicon)
#   - fig3d_mapa_coordenadas.png (posição de cada primer na numeração de CADA registro)
#   - fig3e_real_vs_inferido.png (o que é observado em registros reais x o que é inferido na montagem)
#   - fig3c_sobreposicao.png   (alinhamento base a base da região de sobreposição A x B)
# ATENÇÃO: a sequência composta é uma INFERÊNCIA, não um registro real do GenBank.
# ==============================================================================

suppressPackageStartupMessages({
  library(Biostrings); library(pwalign); library(tidyverse); library(writexl); library(patchwork)
})
theme_set(tema_cient())

# ---- Verificações: a Parte 1 precisa ter sido executada nesta sessão ---------------
necessarios <- c("alvos", "primers", "pares", "prim_aln", "melhor_hit", "metricas_hit",
                 "iupac_ok", "MAT_ALVO", "LIM_IDENT", "MAX_MM_3", "N_3", "TOL_AMP", "DIR_OUT")
faltam <- necessarios[!vapply(necessarios, exists, logical(1))]
if (length(faltam)) stop("Rode a Parte 1 antes. Objetos ausentes: ", paste(faltam, collapse = ", "))

# ---- Configuração (ajuste aqui) ---------------------------------------------------------
K_CAUDA        <- 30   # nt finais do registro A usados para achar a sobreposição com B
ID_MIN_SOBREP  <- 90   # % mínima de identidade na sobreposição para aceitar a montagem

# reg_A = registro que contém o 1º sítio; a "cauda" dele deve se sobrepor ao INÍCIO de reg_B.
# (O código tenta B na fita + e também reverso-complementar.)
montagens <- tribble(
  ~par,            ~reg_A,       ~reg_B,
  "Leish1Leish2",  "PP848102.1", "HQ585884.1",
  "Leish1Leish2",  "PQ202463.1", "AJ131633.1"
  # , "Leish1Leish2", "MH605317.1", "HQ585884.1"     # exemplo de linha adicional
)
stopifnot(all(c(montagens$reg_A, montagens$reg_B) %in% names(alvos)))

# ---- Funções -------------------------------------------------------------------------------
montar <- function(a, b, K = K_CAUDA) {
  K <- min(K, length(a))
  cauda <- subseq(a, length(a) - K + 1, length(a))
  tentar <- function(bs, fita_b) {
    aln <- pairwiseAlignment(cauda, bs, type = "global-local", substitutionMatrix = MAT_ALVO,
                             gapOpening = 5, gapExtension = 2)
    list(aln = aln, score = score(aln), fita_b = fita_b, bs = bs)
  }
  t1 <- tentar(b, "+"); t2 <- tentar(reverseComplement(b), "-")
  t  <- if (t1$score >= t2$score) t1 else t2
  pa <- strsplit(as.character(pattern(t$aln)), "")[[1]]
  sa <- strsplit(as.character(subject(t$aln)), "")[[1]]
  ident <- 100 * sum(iupac_ok(pa, sa) & pa != "-") / K
  b_ini <- start(subject(t$aln)); b_fim <- end(subject(t$aln))
  ext   <- length(t$bs) - b_fim                    # nt que B acrescenta além da sobreposição
  ok    <- ident >= ID_MIN_SOBREP && ext > 0
  list(ok = ok, ident = ident, K = K, fita_b = t$fita_b, b_ini = b_ini, b_fim = b_fim, ext = ext,
       aln_cauda = paste(pa, collapse = ""), aln_B = paste(sa, collapse = ""),
       comp = if (ok) xscat(a, subseq(t$bs, b_fim + 1, length(t$bs))) else NULL)
}

seq_aln_de <- setNames(prim_aln$seq_aln, prim_aln$nome)

avaliar_par <- function(comp, par_nome) {
  pr <- pares %>% filter(par == par_nome)
  h1 <- melhor_hit(seq_aln_de[[pr$p1]], comp); m1 <- metricas_hit(h1)
  h2 <- melhor_hit(seq_aln_de[[pr$p2]], comp); m2 <- metricas_hit(h2)
  conv <- (h1$fita == "+" & h2$fita == "-" & h1$ini < h2$fim) |
    (h1$fita == "-" & h2$fita == "+" & h2$ini < h1$fim)
  amp  <- max(h1$fim, h2$fim) - min(h1$ini, h2$ini) + 1
  tam_ok <- is.na(pr$amp_esperado) || abs(amp - pr$amp_esperado) <= TOL_AMP * pr$amp_esperado
  comp_ok <- m1$ident >= LIM_IDENT && m2$ident >= LIM_IDENT && m1$mm_3 <= MAX_MM_3 &&
    m2$mm_3 <= MAX_MM_3 && conv && tam_ok
  tibble(primer_1 = pr$p1, fita_1 = h1$fita, inicio_1 = h1$ini, fim_1 = h1$fim,
         ident_1 = round(m1$ident, 1), mm3_1 = m1$mm_3,
         primer_2 = pr$p2, fita_2 = h2$fita, inicio_2 = h2$ini, fim_2 = h2$fim,
         ident_2 = round(m2$ident, 1), mm3_2 = m2$mm_3,
         convergentes = conv, amplicon_pb = amp, amplicon_esperado = pr$amp_esperado,
         tamanho_ok = tam_ok, compativel = comp_ok)
}

# ---- Execução -----------------------------------------------------------------------------------
res <- vector("list", nrow(montagens)); comps <- list(); plot_rows <- list()
for (i in seq_len(nrow(montagens))) {
  m  <- montagens[i, ]
  id <- paste0(m$par, " | ", m$reg_A, " + ", m$reg_B)
  a  <- alvos[[m$reg_A]]; b <- alvos[[m$reg_B]]
  mt <- montar(a, b)
  base <- tibble(id_montagem = id, par = m$par, reg_A = m$reg_A, reg_B = m$reg_B,
                 tam_A = length(a), tam_B = length(b), fita_B = mt$fita_b,
                 sobreposicao_pb = mt$K, ident_sobreposicao = round(mt$ident, 1),
                 posicao_B_na_sobreposicao = paste0(mt$b_ini, "–", mt$b_fim),
                 nt_acrescentados_por_B = mt$ext, montagem_ok = mt$ok)
  if (!mt$ok) {
    warning("Montagem não aceita: ", id, " (identidade ", round(mt$ident, 1),
            "% ou B não acrescenta sequência).")
    res[[i]] <- base %>% mutate(tam_composto = NA_integer_)
    next
  }
  comp <- mt$comp; comps[[id]] <- comp
  av <- avaliar_par(comp, m$par)
  res[[i]] <- bind_cols(base %>% mutate(tam_composto = length(comp)), av)
  plot_rows[[id]] <- list(id = id, reg_A = m$reg_A, reg_B = m$reg_B, len_A = length(a), len_B = length(b),
                          len_tot = length(comp), K = mt$K, b_ini = mt$b_ini, fita_b = mt$fita_b,
                          ident = mt$ident, b_fim = mt$b_fim, pa = mt$aln_cauda, sa = mt$aln_B, av = av)
  message("Montagem ", id, ": ", length(comp), " pb | ", av$primer_1, " ", av$inicio_1, "–", av$fim_1,
          " (", av$ident_1, "%) | ", av$primer_2, " ", av$inicio_2, "–", av$fim_2, " (", av$ident_2,
          "%) | amplicon ", av$amplicon_pb, " pb")
}
tab_montagem <- bind_rows(res)

# Alinhamento da região de sobreposição (para documentar)
tab_sobreposicao <- bind_rows(lapply(seq_len(nrow(montagens)), function(i) {
  m <- montagens[i, ]; mt <- montar(alvos[[m$reg_A]], alvos[[m$reg_B]])
  tibble(id_montagem = paste0(m$par, " | ", m$reg_A, " + ", m$reg_B),
         cauda_A = mt$aln_cauda, trecho_B = mt$aln_B, identidade = round(mt$ident, 1))
}))

# ---- Figuras: junção dos registros A e B + posição dos primers ----------------------------------------
plot_sobrep <- function(r) {            # alinhamento da região de sobreposição (A final x B)
  p <- strsplit(r$pa, "")[[1]]; s <- strsplit(r$sa, "")[[1]]
  ok <- iupac_ok(p, s) & p != "-"; n <- length(p)
  d  <- bind_rows(tibble(x = 1:n, y = 3, base = p, ok = ok), tibble(x = 1:n, y = 1, base = s, ok = ok))
  m  <- tibble(x = 1:n, y = 2, base = ifelse(ok, "|", " "))
  ggplot() +
    geom_tile(data = d, aes(x, y, fill = ok), colour = "white", width = 0.92, height = 0.85) +
    geom_text(data = d, aes(x, y, label = base), size = 3, fontface = "bold") +
    geom_text(data = m, aes(x, y, label = base), size = 3) +
    scale_fill_manual(values = c(`TRUE` = "#8fd18f", `FALSE` = "#f08080"), guide = "none") +
    scale_y_continuous(breaks = c(1, 3), limits = c(0.4, 3.6),
                       labels = c(paste0("B: ", r$reg_B, ifelse(r$fita_b == "-", " (rev-comp)", "")),
                                  paste0("A (final): ", r$reg_A))) +
    labs(title = paste0("Sobreposição entre os registros — ", r$id),
         subtitle = sprintf("%d nt finais de A alinhados a B | identidade %.1f%% | verde = igual, vermelho = diferente", r$K, r$ident)) +
    tema_cient(10) + theme(panel.border = element_blank(), panel.grid = element_blank(),
                           axis.ticks = element_blank()) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.title = element_blank(),
          plot.title = element_text(face = "bold", size = 10))
}

if (length(plot_rows)) {
  trilhas <- bind_rows(lapply(plot_rows, function(r) {
    startB <- (r$len_A - r$K + 1) - (r$b_ini - 1)          # onde B começa na sequência composta
    tibble(id = r$id, y = c(4, 3, 2),
           trilha = c("Sequência composta", paste0("Registro A: ", r$reg_A), paste0("Registro B: ", r$reg_B)),
           xmin = c(1, 1, startB), xmax = c(r$len_tot, r$len_A, startB + r$len_B - 1),
           tipo = c("Composta", "Registro A", "Registro B"))
  }))
  sobrep <- bind_rows(lapply(plot_rows, function(r)
    tibble(id = r$id, xmin = r$len_A - r$K + 1, xmax = r$len_A,
           rot = sprintf("sobreposição: %d pb (%.0f%% de identidade)", r$K, r$ident))))
  setas <- bind_rows(lapply(plot_rows, function(r) {
    a <- r$av
    tibble(id = r$id, primer = c(a$primer_1, a$primer_2), fita = c(a$fita_1, a$fita_2),
           ini = c(a$inicio_1, a$inicio_2), fim = c(a$fim_1, a$fim_2), ident = c(a$ident_1, a$ident_2))
  })) %>% mutate(x = ifelse(fita == "+", ini, fim), xend = ifelse(fita == "+", fim, ini),
                 rot = sprintf("%s (%.0f%%)", primer, ident))
  amp <- setas %>% group_by(id) %>%
    summarise(xmin = min(ini), xmax = max(fim), .groups = "drop") %>%
    mutate(rot = sprintf("amplicon previsto: %d pb", xmax - xmin + 1))
  
  p_mont <- ggplot() +
    geom_rect(data = sobrep, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = 1.55, ymax = 4.45),
              fill = "#fdd835", alpha = 0.35) +
    geom_rect(data = trilhas, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = y - 0.28, ymax = y + 0.28, fill = tipo),
              colour = "grey30") +
    geom_text(data = trilhas, aes(x = xmin, y = y, label = trilha), hjust = 0, nudge_x = 4, size = 3) +
    geom_text(data = sobrep, aes(x = (xmin + xmax) / 2, y = 4.8, label = rot), size = 3) +
    geom_segment(data = setas, aes(x = x, xend = xend, y = 1, yend = 1), linewidth = 2.2,
                 arrow = arrow(length = unit(0.2, "cm"), type = "closed")) +
    geom_text(data = setas, aes(x = (x + xend) / 2, y = 1.3, label = rot), size = 3) +
    geom_segment(data = amp, aes(x = xmin - 0.5, xend = xmax + 0.5, y = 0.5, yend = 0.5), colour = "#d73027",
                 arrow = arrow(ends = "both", length = unit(0.12, "cm"))) +
    geom_text(data = amp, aes(x = (xmin + xmax) / 2, y = 0.2, label = rot), colour = "#d73027", size = 3) +
    facet_wrap(~id, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = c(Composta = "grey85", `Registro A` = "#92c5de", `Registro B` = "#f4a582"), guide = "none") +
    scale_y_continuous(limits = c(0, 5.1)) +
    labs(title = "Montagem in silico: como os registros A e B se unem e onde cada primer liga",
         subtitle = "Faixa amarela = região de sobreposição entre A e B; setas = primers (identidade); a sequência composta NÃO é um registro real do GenBank",
         x = "Posição na sequência composta (pb)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
  ggsave(file.path(DIR_OUT, "fig3b_montagens.png"), p_mont, width = 12,
         height = 3.2 * length(plot_rows) + 1, dpi = 300, bg = "white")
  
  p_sob <- wrap_plots(lapply(plot_rows, plot_sobrep), ncol = 1)
  ggsave(file.path(DIR_OUT, "fig3c_sobreposicao.png"), p_sob, width = 11,
         height = 2.6 * length(plot_rows), dpi = 300, bg = "white")
  print(p_mont); print(p_sob)
}

# ---- Mapa de coordenadas: posição de cada primer em CADA registro e como A e B se unem -------------------
# (acréscimo: não substitui nenhuma figura/tabela anterior)
tab_coord <- tibble(); tab_juncao <- tibble()
b_orig <- function(r, p1, p2) {   # converte posições de B' (como entra na composta) para as do registro B original
  if (r$fita_b == "-") paste0(r$len_B - p2 + 1, "–", r$len_B - p1 + 1) else paste0(p1, "–", p2)
}
b_orig1 <- function(r, p) if (r$fita_b == "-") r$len_B - p + 1 else p

if (length(plot_rows)) {
  L_coord <- list(); L_junc <- list(); L_trk <- list(); L_band <- list(); L_lab <- list()
  L_seta <- list(); L_amp <- list()
  yA <- 4; yB <- 2.4; yC <- 0.9
  for (r in plot_rows) {
    a <- r$av
    startB <- (r$len_A - r$K + 1) - (r$b_ini - 1)          # onde o 1º nt de B cai na composta
    endB   <- startB + r$len_B - 1
    ov1 <- r$len_A - r$K + 1; ov2 <- r$len_A
    prim <- tibble(primer = c(a$primer_1, a$primer_2), fita = c(a$fita_1, a$fita_2),
                   ini = c(a$inicio_1, a$inicio_2), fim = c(a$fim_1, a$fim_2),
                   ident = c(a$ident_1, a$ident_2)) %>%
      mutate(en_A = ini >= 1 & fim <= r$len_A,
             Bp1 = ini - startB + 1, Bp2 = fim - startB + 1,
             en_B = Bp1 >= 1 & Bp2 <= r$len_B,
             pos_A = ifelse(en_A, paste0(ini, "–", fim), "fora do registro"),
             pos_B = ifelse(en_B, mapply(function(p1, p2) b_orig(r, p1, p2), Bp1, Bp2), "fora do registro"),
             trilha = ifelse(en_A, "A", "B"))
    xmin <- min(prim$ini); xmax <- max(prim$fim)
    amp_A <- max(0, min(r$len_A, xmax) - xmin + 1); amp_tot <- xmax - xmin + 1
    
    L_coord[[r$id]] <- tibble(id_montagem = r$id, primer = prim$primer, fita = prim$fita,
                              identidade = round(prim$ident, 1),
                              posicao_na_composta = paste0(prim$ini, "–", prim$fim),
                              posicao_no_registro_A = paste0(r$reg_A, ": ", prim$pos_A),
                              posicao_no_registro_B = paste0(r$reg_B, ": ", prim$pos_B))
    L_junc[[r$id]] <- tibble(id_montagem = r$id,
                             trecho = c("só registro A", "sobreposição (A = B)", "só registro B"),
                             na_composta = c(paste0(1, "–", ov1 - 1), paste0(ov1, "–", ov2), paste0(ov2 + 1, "–", r$len_tot)),
                             no_registro_A = c(paste0(1, "–", ov1 - 1), paste0(ov1, "–", ov2), "—"),
                             no_registro_B = c("—", b_orig(r, r$b_ini, r$b_fim), b_orig(r, r$b_fim + 1, r$len_B)))
    
    L_trk[[r$id]] <- tibble(id = r$id, y = c(yA, yB, yC),
                            nome = c(paste0("Registro A: ", r$reg_A, " (", r$len_A, " pb)"),
                                     paste0("Registro B: ", r$reg_B, " (", r$len_B, " pb)"),
                                     paste0("Sequência composta (", r$len_tot, " pb)")),
                            xmin = c(1, startB, 1), xmax = c(r$len_A, endB, r$len_tot), tipo = c("A", "B", "C"))
    L_band[[r$id]] <- tibble(id = r$id, xmin = ov1, xmax = ov2)
    
    pA <- unique(c(1, ov1, ov2, prim$ini[prim$trilha == "A"], prim$fim[prim$trilha == "A"]))
    pB <- unique(c(1, r$b_ini, r$b_fim, r$len_B, prim$Bp1[prim$trilha == "B"], prim$Bp2[prim$trilha == "B"]))
    pB <- pB[pB >= 1 & pB <= r$len_B]
    L_lab[[r$id]] <- bind_rows(
      tibble(id = r$id, x = pA, y = yA - 0.5, lab = as.character(pA)),                       # coordenadas do registro A
      tibble(id = r$id, x = startB + pB - 1, y = yB + 0.5, lab = as.character(b_orig1(r, pB))))  # coordenadas do registro B
    L_seta[[r$id]] <- prim %>% transmute(
      id = r$id, x = ifelse(fita == "+", ini, fim), xend = ifelse(fita == "+", fim, ini),
      y = ifelse(trilha == "A", yA + 0.6, yB - 0.6), yt = ifelse(trilha == "A", yA + 1.0, yB - 1.0),
      rot = sprintf("%s (%.0f%%) | %s: %s", primer, ident,
                    ifelse(trilha == "A", r$reg_A, r$reg_B), ifelse(trilha == "A", pos_A, pos_B)),
      xm = (ini + fim) / 2)
    L_amp[[r$id]] <- tibble(id = r$id, xmin = xmin, xmax = xmax,
                            rot = sprintf("amplicon previsto: %d pb = %d nt do registro A + %d nt do registro B",
                                          amp_tot, amp_A, amp_tot - amp_A))
    cat(sprintf(paste0("\n[%s]\n  %s (fita %s) liga em %s nas posições %s (%s tem %d pb).\n",
                       "  Os %d nt finais de %s (%d–%d) equivalem às posições %s de %s; depois disso B continua (%s).\n",
                       "  %s (fita %s) liga em %s nas posições %s.\n  Amplicon: %d pb = %d (de A) + %d (de B).\n"),
                r$id, prim$primer[1], prim$fita[1], ifelse(prim$trilha[1] == "A", r$reg_A, r$reg_B),
                ifelse(prim$trilha[1] == "A", prim$pos_A[1], prim$pos_B[1]), r$reg_A, r$len_A,
                r$K, r$reg_A, ov1, ov2, b_orig(r, r$b_ini, r$b_fim), r$reg_B, b_orig(r, r$b_fim + 1, r$len_B),
                prim$primer[2], prim$fita[2], ifelse(prim$trilha[2] == "A", r$reg_A, r$reg_B),
                ifelse(prim$trilha[2] == "A", prim$pos_A[2], prim$pos_B[2]),
                amp_tot, amp_A, amp_tot - amp_A))
  }
  tab_coord  <- bind_rows(L_coord); tab_juncao <- bind_rows(L_junc)
  trk <- bind_rows(L_trk); band <- bind_rows(L_band); lab <- bind_rows(L_lab)
  seta <- bind_rows(L_seta); ampd <- bind_rows(L_amp)
  
  p_coord <- ggplot() +
    geom_rect(data = band, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = yC - 0.3, ymax = yA + 0.3),
              fill = "#fdd835", alpha = 0.35) +
    geom_rect(data = trk, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = y - 0.28, ymax = y + 0.28, fill = tipo),
              colour = "grey30") +
    geom_text(data = trk, aes(x = xmin, y = y, label = nome), hjust = 0, nudge_x = 3, size = 3) +
    geom_text(data = lab, aes(x = x, y = y, label = lab), size = 2.7, colour = "grey20") +
    geom_segment(data = seta, aes(x = x, xend = xend, y = y, yend = y), linewidth = 2,
                 arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    geom_text(data = seta, aes(x = xm, y = yt, label = rot), size = 3) +
    geom_segment(data = ampd, aes(x = xmin - 0.5, xend = xmax + 0.5, y = 0.35, yend = 0.35), colour = "#d73027",
                 arrow = arrow(ends = "both", length = unit(0.12, "cm"))) +
    geom_text(data = ampd, aes(x = (xmin + xmax) / 2, y = 0.05, label = rot), colour = "#d73027", size = 3) +
    facet_wrap(~id, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = c(A = "#92c5de", B = "#f4a582", C = "grey85"), guide = "none") +
    scale_y_continuous(limits = c(-0.3, 5.4)) +
    labs(title = "Onde cada primer está em cada registro e como A e B se encaixam",
         subtitle = "Números sob o registro A = posições em A; números sobre o registro B = posições em B; faixa amarela = trecho igual nos dois registros (sobreposição)",
         x = "Posição na sequência composta (pb)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
  ggsave(file.path(DIR_OUT, "fig3d_mapa_coordenadas.png"), p_coord, width = 13,
         height = 4.2 * length(plot_rows) + 1, dpi = 300, bg = "white")
  print(p_coord); print(tab_coord); print(tab_juncao)
}

# ---- Figura: o que é OBSERVADO (registros reais) x INFERIDO (in silico) ---------------------------------
# Nível 1 (observado): cada primer em um registro real do GenBank.
# Nível 2 (inferido): amplicon e orientação do PAR na sequência composta (junção A+B).
if (length(plot_rows)) {
  yA <- 4; yB <- 2.4; yC <- 0.9
  trk2 <- trk %>% mutate(status = ifelse(tipo == "C", "Inferido (in silico)", "Real (GenBank)"))
  sob2 <- bind_rows(lapply(plot_rows, function(r)
    tibble(id = r$id, x = (r$len_A - r$K + 1 + r$len_A) / 2,
           rot = sprintf("JUNÇÃO INFERIDA: sobreposição de %d pb, %.0f%% de identidade", r$K, r$ident))))
  seta2 <- seta %>% mutate(rot2 = paste0("OBSERVADO — ", rot))
  amp2  <- ampd %>% mutate(rot2 = paste0("INFERIDO — ", rot, "; primers convergentes"))
  niveis <- bind_rows(
    tibble(id = unique(trk$id), y = 5.3,
           lab = "NÍVEL 1 — OBSERVADO: cada primer em um registro real do GenBank"),
    tibble(id = unique(trk$id), y = -0.5,
           lab = "NÍVEL 2 — INFERIDO: tamanho e orientação do par na sequência composta (junção A+B montada in silico)"))
  
  p_obs <- ggplot() +
    geom_rect(data = band, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = yC - 0.3, ymax = yA + 0.3),
              fill = "#fdd835", alpha = 0.3) +
    geom_rect(data = trk2, aes(xmin = xmin - 0.5, xmax = xmax + 0.5, ymin = y - 0.28, ymax = y + 0.28,
                               fill = tipo, linetype = status), colour = "grey25", linewidth = 0.6) +
    geom_text(data = trk2, aes(x = xmin, y = y, label = nome), hjust = 0, nudge_x = 3, size = 3) +
    geom_segment(data = seta, aes(x = x, xend = xend, y = y, yend = y), linewidth = 2, colour = "black",
                 arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    geom_text(data = seta2, aes(x = xm, y = yt, label = rot2), size = 3) +
    geom_text(data = sob2, aes(x = x, y = (yA + yB) / 2, label = rot), size = 3, fontface = "bold") +
    geom_segment(data = amp2, aes(x = xmin - 0.5, xend = xmax + 0.5, y = 0.3, yend = 0.3),
                 colour = "#d73027", linetype = "dashed", linewidth = 0.8,
                 arrow = arrow(ends = "both", length = unit(0.12, "cm"))) +
    geom_text(data = amp2, aes(x = (xmin + xmax) / 2, y = -0.05, label = rot2), colour = "#d73027", size = 3) +
    geom_text(data = niveis, aes(x = -Inf, y = y, label = lab), hjust = -0.02, size = 3.3, fontface = "bold") +
    facet_wrap(~id, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = c(A = "#92c5de", B = "#f4a582", C = "grey96"), guide = "none") +
    scale_linetype_manual(values = c(`Real (GenBank)` = "solid", `Inferido (in silico)` = "dashed"), name = NULL) +
    scale_y_continuous(limits = c(-0.8, 5.7)) +
    labs(title = "Validação por primer (observada) x validação por par (inferida)",
         subtitle = "Linha contínua = sequência real do GenBank | tracejada = sequência composta montada in silico | faixa amarela = sobreposição entre A e B",
         x = "Posição na sequência composta (pb)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
          legend.position = "bottom")
  ggsave(file.path(DIR_OUT, "fig3e_real_vs_inferido.png"), p_obs, width = 13,
         height = 4.6 * length(plot_rows) + 1, dpi = 300, bg = "white")
  print(p_obs)
}

# ---- Texto-base para a metodologia/resultados -----------------------------------------------------
cat("\n--- Texto-base (confira os números antes de usar) ---\n")
for (k in seq_len(nrow(tab_montagem))) {
  r <- tab_montagem[k, ]
  if (!isTRUE(r$montagem_ok)) {
    cat(sprintf("- %s: montagem não aceita (identidade na sobreposição %.1f%%).\n",
                r$id_montagem, r$ident_sobreposicao)); next
  }
  cat(sprintf(paste0("- Par %s: os registros %s (%d pb) e %s (%d pb) se sobrepõem em %d pb (%.1f%% de identidade). ",
                     "A montagem in silico (%d pb) permitiu avaliar o par: %s alinhou com %.1f%% e %s com %.1f%% de identidade, ",
                     "%s, amplicon previsto de %d pb (esperado: %s pb). Compatível: %s.\n"),
              r$par, r$reg_A, r$tam_A, r$reg_B, r$tam_B, r$sobreposicao_pb, r$ident_sobreposicao,
              r$tam_composto, r$primer_1, r$ident_1, r$primer_2, r$ident_2,
              ifelse(r$convergentes, "em orientação convergente", "SEM orientação convergente"),
              r$amplicon_pb, ifelse(is.na(r$amplicon_esperado), "n/d", r$amplicon_esperado),
              ifelse(r$compativel, "sim", "não")))
}

# ---- Exportar ----------------------------------------------------------------------------------------
if (length(comps)) {
  fa <- DNAStringSet(comps); names(fa) <- gsub("[ |]+", "_", names(comps))
  writeXStringSet(fa, file.path(DIR_OUT, "montagens_insilico.fasta"))
}
write_xlsx(list(Montagens = tab_montagem, Sobreposicao = tab_sobreposicao,
                Coordenadas_primers = tab_coord, Juncao_A_B = tab_juncao),
           file.path(DIR_OUT, "parte1b_montagens.xlsx"))
print(tab_montagem %>% select(any_of(c("id_montagem", "montagem_ok", "ident_sobreposicao",
                                       "tam_composto", "ident_1", "ident_2", "amplicon_pb", "compativel"))))
message("Parte 1b concluída. Resultados em: ", normalizePath(DIR_OUT))
# ==============================================================================
# PARTE 2/3 — ALINHAMENTOS (ALVO), EXTREMIDADES 3' E DÍMEROS DE PRIMERS
# ------------------------------------------------------------------------------
# Requer a Parte 1 já executada (na mesma sessão ou via resultados/parte1.rds).
# Saídas (pasta "resultados/"):
#   - parte2_tabelas.xlsx
#   - fig4_extremidades3.png, fig5_3linha_pares.png, fig6_resumo_dimeros.png
#   - alinhamentos_alvo.pdf   (1 esquema por primer x sequência)
#   - alinhamentos_dimeros_{estrita,tolerante}_{completo,compacto}.pdf (4 PDFs de dímeros)
#   - fig6_resumo_dimeros.png (as duas versões lado a lado)
# ==============================================================================

suppressPackageStartupMessages({
  library(Biostrings); library(tidyverse); library(patchwork); library(writexl)
})
# ---- Tema científico (vale para TODAS as figuras) ------------------------------
# Fundo branco, moldura preta, grade bem discreta, texto preto, paleta amigável a daltônicos.
tema_cient <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          panel.grid.minor = element_blank(),
          axis.text = element_text(colour = "black"),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          strip.background = element_rect(fill = "grey93", colour = "black", linewidth = 0.5),
          strip.text = element_text(face = "bold", colour = "black"),
          legend.key = element_blank(), legend.background = element_blank(),
          plot.title = element_text(face = "bold", size = base_size + 1),
          plot.subtitle = element_text(colour = "grey25", size = base_size - 2),
          plot.title.position = "plot")
}
PAL_CIENT <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7A7A7A",
               "#000000", "#882255", "#44AA99", "#117733", "#AA4499", "#999933")  # Okabe-Ito + extras
pal_cient <- function(n) rep_len(PAL_CIENT, n)
theme_set(tema_cient())

if (!exists("DIR_OUT")) DIR_OUT <- "resultados"
if (!exists("hits") || !exists("mapeamento")) {
  list2env(readRDS(file.path(DIR_OUT, "parte1.rds")), envir = .GlobalEnv)
}

# ---- Configurações ---------------------------------------------------------------
LIM_PLOT           <- 70     # só desenha alinhamentos com identidade >= este valor
K_VIS_3            <- 8      # nt exibidos na extremidade 3' (figura)
MIN_PARES_DIMERO   <- 4      # mínimo de pb COMPLEMENTARES CONTÍNUAS para desenhar um dímero (padrão único)
TODOS_CONTRA_TODOS <- FALSE  # TRUE = testa dímeros entre TODOS os primers do estudo

# ---- Funções auxiliares (idênticas às da Parte 1) ----------------------------------
IUPAC <- c(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT", M="AC",
           B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT")
comp_chr <- function(x) chartr("ACGTRYSWKMBDHVN-", "TGCAYRSWMKVHDBN-", toupper(x))
rc_chr <- function(x) vapply(x, function(s) paste(rev(strsplit(comp_chr(s), "")[[1]]), collapse = ""),
                             character(1), USE.NAMES = FALSE)
iupac_ok <- function(a, b) {
  mapply(function(x, y) {
    bx <- IUPAC[x]; by <- IUPAC[y]
    if (is.na(bx) || is.na(by)) return(FALSE)
    length(intersect(strsplit(bx, "")[[1]], strsplit(by, "")[[1]])) > 0
  }, a, b, USE.NAMES = FALSE)
}

# Esquema de alinhamento (3 linhas: topo, marcas, base). Verde = pareia/igual; vermelho = não.
plot_aln <- function(top, bottom, ok, titulo, sub = NULL,
                     lab_top = "Primer", lab_bot = "Alvo",
                     ext_top = c("5'", "3'"), ext_bot = c("5'", "3'")) {
  n <- length(top)
  d <- bind_rows(
    tibble(x = seq_len(n), y = 3, base = top, ok = ok, tipo = "base"),
    tibble(x = seq_len(n), y = 2, base = ifelse(ok, "|", " "), ok = ok, tipo = "marca"),
    tibble(x = seq_len(n), y = 1, base = bottom, ok = ok, tipo = "base"))
  ext <- tibble(x = c(0, n + 1, 0, n + 1), y = c(3, 3, 1, 1), lab = c(ext_top, ext_bot))
  ggplot() +
    geom_tile(data = filter(d, tipo == "base"), aes(x, y, fill = ok),
              colour = "white", width = 0.92, height = 0.85) +
    geom_text(data = d, aes(x, y, label = base), size = 3.2, fontface = "bold") +
    geom_text(data = ext, aes(x, y, label = lab), size = 3, colour = "grey30") +
    scale_fill_manual(values = c(`TRUE` = "#cfe8cf", `FALSE` = "#f4a6a6"), guide = "none") +
    scale_x_continuous(limits = c(-0.5, n + 1.5)) +
    scale_y_continuous(breaks = c(1, 3), labels = c(lab_bot, lab_top), limits = c(0.4, 3.6)) +
    labs(title = titulo, subtitle = sub) +
    tema_cient(10) + theme(panel.border = element_blank(), panel.grid = element_blank(),
                           axis.ticks = element_blank()) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(),
          axis.title = element_blank(), plot.title = element_text(face = "bold", size = 10))
}

salvar_paginas <- function(lista, arquivo, por_pagina = 6, w = 11, h = 8.5) {
  if (!length(lista)) return(invisible(NULL))
  pdf(arquivo, width = w, height = h)
  for (ii in split(seq_along(lista), ceiling(seq_along(lista) / por_pagina)))
    print(wrap_plots(lista[ii], ncol = 1))
  dev.off()
}

# ==============================================================================
# A. ALINHAMENTO PRIMER x ALVO (GenBank)
# ==============================================================================
marca_chr <- function(pa, ta) {
  p <- strsplit(pa, "")[[1]]; t <- strsplit(ta, "")[[1]]
  paste(ifelse(iupac_ok(p, t), "|", "."), collapse = "")
}
tab_alvo <- hits %>%
  mutate(marcas = mapply(marca_chr, aln_primer, aln_alvo, USE.NAMES = FALSE),
         ident = round(ident, 1)) %>%
  select(primer, acesso, fita, inicio = ini, fim, ident, mismatches, gaps, mm_3,
         aln_primer, marcas, aln_alvo) %>%
  arrange(match(primer, prim_aln$nome), desc(ident))

hits_plot <- hits %>% filter(ident >= LIM_PLOT) %>%
  arrange(match(primer, prim_aln$nome), desc(ident))

plots_alvo <- lapply(seq_len(nrow(hits_plot)), function(k) {
  h <- hits_plot[k, ]
  p <- strsplit(h$aln_primer, "")[[1]]; t <- strsplit(h$aln_alvo, "")[[1]]
  plot_aln(p, t, iupac_ok(p, t),
           titulo = paste0(h$primer, "  ×  ", h$acesso),
           sub = sprintf("fita %s | posição %d–%d | identidade %.1f%% | %d mismatch(es) | %d gap(s)",
                         h$fita, h$ini, h$fim, h$ident, h$mismatches, h$gaps),
           lab_top = "Primer 5'→3'",
           lab_bot = ifelse(h$fita == "+", "Alvo (fita +)", "Alvo (compl.)"))
})
salvar_paginas(plots_alvo, file.path(DIR_OUT, "alinhamentos_alvo.pdf"))

# ==============================================================================
# B. EXTREMIDADES 3' (primers individuais e pares)
# ==============================================================================
ext3 <- function(pa, ta, k) {
  p <- strsplit(pa, "")[[1]]; t <- strsplit(ta, "")[[1]]
  pos <- tail(which(p != "-"), k)
  list(p = paste(p[pos], collapse = ""), t = paste(t[pos], collapse = ""),
       bp = p[pos], bt = t[pos], ok = iupac_ok(p[pos], t[pos]))
}

# Tabela (todos os hits)
tab_3 <- hits %>%
  rowwise() %>%
  mutate(`3'_primer` = ext3(aln_primer, aln_alvo, K_VIS_3)$p,
         `3'_alvo`   = ext3(aln_primer, aln_alvo, K_VIS_3)$t) %>%
  ungroup() %>%
  transmute(primer, acesso, fita, ident = round(ident, 1), `3'_primer`, `3'_alvo`,
            mismatches_3 = mm_3, ultimo_nt_ok = ultimo_nt_ok) %>%
  arrange(match(primer, prim_aln$nome), desc(ident))

# Figura (hits com identidade >= LIM_PLOT)
d3 <- bind_rows(lapply(seq_len(nrow(hits_plot)), function(k) {
  h <- hits_plot[k, ]; e <- ext3(h$aln_primer, h$aln_alvo, K_VIS_3)
  tibble(primer = h$primer, acesso = h$acesso, pos = seq(-(length(e$bp) - 1), 0),
         base_primer = e$bp, base_alvo = e$bt, ok = e$ok)
})) %>% mutate(primer = factor(primer, levels = prim_aln$nome))

p3 <- ggplot(d3, aes(pos, acesso, fill = ok)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = paste0(base_primer, "/", base_alvo)), size = 2.4) +
  facet_wrap(~primer, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = "#cfe8cf", `FALSE` = "#f4a6a6"),
                    labels = c(`TRUE` = "match", `FALSE` = "mismatch"), name = NULL) +
  scale_x_continuous(breaks = seq(-(K_VIS_3 - 1), 0),
                     labels = c(paste0("-", (K_VIS_3 - 1):1), "3'")) +
  labs(title = sprintf("Extremidade 3' (últimos %d nt) de cada primer vs. alvo", K_VIS_3),
       subtitle = "Cada célula = base do primer / base do alvo; a coluna '3'' é o nucleotídeo terminal",
       x = "Posição a partir da extremidade 3'", y = NULL) +
  theme(legend.position = "bottom")
ggsave(file.path(DIR_OUT, "fig4_extremidades3.png"), p3, width = 13,
       height = max(8, 2.2 * ceiling(nlevels(d3$primer) / 3)), dpi = 300, bg = "white")

# Pares: mismatches nas extremidades 3' de ambos os primers
tab_3_pares <- mapeamento %>%
  transmute(par, acesso, primer_1 = p1, mm3_primer_1 = mm3_1, primer_2 = p2, mm3_primer_2 = mm3_2,
            ambos_3_ok = mm3_1 <= MAX_MM_3 & mm3_2 <= MAX_MM_3)

p3p <- tab_3_pares %>%
  mutate(par = factor(par, levels = rev(pares$par)),
         pior = pmax(mm3_primer_1, mm3_primer_2)) %>%
  ggplot(aes(acesso, par, fill = factor(pior, levels = 0:N_3))) +
  geom_tile(colour = "white") +
  geom_text(aes(label = paste0(mm3_primer_1, " | ", mm3_primer_2)), size = 3) +
  scale_fill_brewer(palette = "RdYlGn", direction = -1, drop = FALSE,
                    name = "Pior nº de\nmismatches 3'") +
  labs(title = sprintf("Mismatches nos %d nt 3' dos pares de primers", N_3),
       subtitle = "Rótulo = mismatches do primer 1 | primer 2", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(DIR_OUT, "fig5_3linha_pares.png"), p3p, width = 11, height = 5, dpi = 300, bg = "white")

# ==============================================================================
# C. DÍMEROS DE PRIMERS (F×R, F×F, R×R)
# ==============================================================================
seq_de <- setNames(primers$seq, primers$nome)

comp3 <- function(a, b, kmin = 3) {   # maior k tal que o 3' de A (k nt) pareia com algum trecho de B
  for (k in seq(min(nchar(a), nchar(b)), kmin, by = -1)) {
    fr <- substring(a, nchar(a) - k + 1)
    if (grepl(rc_chr(fr), b, fixed = TRUE)) return(k)
  }
  0L
}

alinhar_dimero <- function(a, b, mat) {    # A pareia com o reverso-complementar de B
  sb  <- rc_chr(b)
  aln <- pairwiseAlignment(DNAString(a), DNAString(sb), type = "local",
                           substitutionMatrix = mat, gapOpening = 20, gapExtension = 20)  # sem gaps na prática
  pa <- as.character(pattern(aln)); sa <- as.character(subject(aln))
  p <- strsplit(pa, "")[[1]]; s <- strsplit(sa, "")[[1]]
  ok <- p == s & p != "-"
  n_par <- sum(ok); gc <- sum(ok & p %in% c("G", "C"))
  r <- rle(ok); maior <- if (any(r$values)) max(r$lengths[r$values]) else 0L
  tibble(n_pareados = n_par, n_mismatch = sum(!ok), maior_trecho_cont = maior,
         comprimento_aln = length(p), pontes_H = 3 * gc + 2 * (n_par - gc),
         A_ini = start(pattern(aln)), A_fim = end(pattern(aln)),
         S_ini = start(subject(aln)), S_fim = end(subject(aln)),
         B_ini = nchar(b) - end(subject(aln)) + 1, B_fim = nchar(b) - start(subject(aln)) + 1,
         envolve_3A = end(pattern(aln)) == nchar(a), envolve_3B = start(subject(aln)) == 1,
         aln_A = pa, aln_Bcompl = sa)
}

combos <- bind_rows(
  pares %>% transmute(par, A = p1, B = p2, tipo = "F×R (heterodímero)"),
  pares %>% transmute(par, A = p1, B = p1, tipo = "F×F (autodímero)"),
  pares %>% transmute(par, A = p2, B = p2, tipo = "R×R (autodímero)"))
if (TODOS_CONTRA_TODOS) {
  combos <- expand_grid(A = primers$nome, B = primers$nome) %>%
    filter(match(A, primers$nome) <= match(B, primers$nome)) %>%
    mutate(par = "todos", tipo = ifelse(A == B, "autodímero", "heterodímero"))
}

# Esquema de duplex com os dois primers INTEIROS (mesmo layout para todos):
#   verde = par complementar (A–T, G–C) | vermelho = não pareia (mismatch) | cinza = extremidade livre
plot_duplex <- function(a, b, d, titulo, sub = NULL) {
  A  <- strsplit(a, "")[[1]]; Bp <- strsplit(rc_chr(b), "")[[1]]     # Bp = reverso-complementar de B
  LA <- length(A); LB <- length(Bp)
  shift <- d$S_ini - d$A_ini                                         # deslocamento de A em relação a B'
  cols  <- seq(min(1, 1 + shift), max(LB, LA + shift))
  iA <- cols - shift                                                 # índice de A em cada coluna
  topb <- ifelse(iA >= 1 & iA <= LA, A[pmin(pmax(iA, 1), LA)], NA_character_)
  bpc  <- ifelse(cols >= 1 & cols <= LB, Bp[pmin(pmax(cols, 1), LB)], NA_character_)
  botb <- ifelse(is.na(bpc), NA_character_, comp_chr(bpc))          # B lido de 3' para 5'
  estado <- case_when(is.na(topb) | is.na(bpc) ~ "livre", topb == bpc ~ "par", TRUE ~ "mismatch")
  x <- seq_along(cols)
  d1 <- bind_rows(tibble(x = x, y = 3, base = topb, estado = estado),
                  tibble(x = x, y = 1, base = botb, estado = estado)) %>% filter(!is.na(base))
  d2 <- tibble(x = x, y = 2, base = ifelse(estado == "par", "|", " "))
  xA1 <- x[which(iA == 1)]; xAL <- x[which(iA == LA)]                # 5' e 3' de A
  xB1 <- x[which(cols == 1)]; xBL <- x[which(cols == LB)]            # 3' e 5' de B (B' invertido)
  ext <- tibble(x = c(xA1 - 1, xAL + 1, xB1 - 1, xBL + 1), y = c(3, 3, 1, 1),
                lab = c("5'", "3'", "3'", "5'"))
  ggplot() +
    geom_tile(data = d1, aes(x, y, fill = estado), colour = "white", width = 0.92, height = 0.85) +
    geom_text(data = d1, aes(x, y, label = base), size = 3.2, fontface = "bold") +
    geom_text(data = d2, aes(x, y, label = base), size = 3.2) +
    geom_text(data = ext, aes(x, y, label = lab), size = 3, colour = "grey30") +
    scale_fill_manual(values = c(par = "#8fd18f", mismatch = "#f08080", livre = "grey88"),
                      labels = c(par = "par complementar", mismatch = "não pareia (mismatch)",
                                 livre = "extremidade livre"), name = NULL, drop = FALSE) +
    scale_y_continuous(breaks = c(1, 3), labels = c(d$B, d$A), limits = c(0.4, 3.6)) +
    scale_x_continuous(limits = c(min(ext$x) - 0.5, max(ext$x) + 0.5)) +
    labs(title = titulo, subtitle = sub) +
    tema_cient(10) + theme(panel.border = element_blank(), panel.grid = element_blank(),
                           axis.ticks = element_blank()) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.title = element_blank(),
          legend.position = "bottom", plot.title = element_text(face = "bold", size = 10))
}

# ------------------------------------------------------------------------------
# Roda a análise de dímeros em UMA versão de pontuação e gera, para essa versão:
#   - PDF "completo": primers inteiros, verde/vermelho/cinza
#   - PDF "compacto": só a região alinhada (estilo mais simples)
# Duas versões são rodadas lado a lado para a orientadora escolher:
#   estrita   (mismatch -3): só trechos 100% complementares
#   tolerante (mismatch -1): aceita um mismatch isolado entre trechos complementares
# ------------------------------------------------------------------------------
analisar_dimeros <- function(mismatch, rotulo, sufixo) {
  mat <- nucleotideSubstitutionMatrix(match = 1, mismatch = mismatch, baseOnly = TRUE)
  res <- lapply(seq_len(nrow(combos)), function(i) {
    a <- seq_de[[combos$A[i]]]; b <- seq_de[[combos$B[i]]]
    bind_cols(combos[i, ], alinhar_dimero(a, b, mat),
              tibble(comp3_A_em_B = comp3(a, b), comp3_B_em_A = comp3(b, a)))
  })
  tab <- bind_rows(res) %>%
    mutate(versao = rotulo,
           `3'_4nt_A` = comp3_A_em_B >= 4, `3'_4nt_B` = comp3_B_em_A >= 4,
           risco = case_when((envolve_3A | envolve_3B) & maior_trecho_cont >= 4 ~ "alto",
                             maior_trecho_cont >= 6 ~ "moderado", TRUE ~ "baixo")) %>%
    arrange(match(par, pares$par), desc(maior_trecho_cont))
  dp <- tab %>% filter(maior_trecho_cont >= MIN_PARES_DIMERO)
  
  txt_sub <- function(d) sprintf(
    "versão %s | maior trecho contínuo: %d pb | %d pb pareadas, %d mismatch(es) | %d pontes de H | 3' envolvido: %s | risco: %s",
    sufixo, d$maior_trecho_cont, d$n_pareados, d$n_mismatch, d$pontes_H,
    ifelse(d$envolve_3A | d$envolve_3B, "SIM", "não"), d$risco)
  tit <- function(d) paste0(d$A, "  ×  ", d$B, "   [", d$tipo, "]")
  
  completo <- lapply(seq_len(nrow(dp)), function(k) {
    d <- dp[k, ]
    plot_duplex(seq_de[[d$A]], seq_de[[d$B]], d, titulo = tit(d), sub = txt_sub(d))
  })
  compacto <- lapply(seq_len(nrow(dp)), function(k) {
    d <- dp[k, ]
    p <- strsplit(d$aln_A, "")[[1]]; s <- strsplit(d$aln_Bcompl, "")[[1]]
    plot_aln(p, strsplit(comp_chr(d$aln_Bcompl), "")[[1]], ok = p == s & p != "-",
             titulo = tit(d), sub = txt_sub(d), lab_top = d$A, lab_bot = d$B,
             ext_top = c("5'", "3'"), ext_bot = c("3'", "5'"))
  })
  salvar_paginas(completo, file.path(DIR_OUT, paste0("alinhamentos_dimeros_", sufixo, "_completo.pdf")))
  salvar_paginas(compacto, file.path(DIR_OUT, paste0("alinhamentos_dimeros_", sufixo, "_compacto.pdf")))
  message("Dímeros (", sufixo, "): ", nrow(dp), " com maior trecho contínuo >= ", MIN_PARES_DIMERO, " pb")
  tab
}

tab_dim_estrita   <- analisar_dimeros(-3, "estrita (só trechos contínuos)",   "estrita")
tab_dim_tolerante <- analisar_dimeros(-1, "tolerante (aceita mismatch)",      "tolerante")
tab_dimeros <- bind_rows(tab_dim_estrita, tab_dim_tolerante)

# Comparação lado a lado das duas versões (para a orientadora decidir)
tab_dimeros_comp <- tab_dim_estrita %>%
  select(par, tipo, A, B, trecho_estrita = maior_trecho_cont, pareados_estrita = n_pareados,
         risco_estrita = risco) %>%
  left_join(tab_dim_tolerante %>%
              select(par, tipo, A, B, trecho_tolerante = maior_trecho_cont,
                     pareados_tolerante = n_pareados, mismatch_tolerante = n_mismatch,
                     risco_tolerante = risco),
            by = c("par", "tipo", "A", "B")) %>%
  mutate(muda_algo = trecho_estrita != trecho_tolerante | risco_estrita != risco_tolerante)

# Resumo visual (as duas versões lado a lado)
p_dim <- tab_dimeros %>%
  mutate(par = factor(par, levels = rev(unique(par))),
         rot = paste0(maior_trecho_cont, ifelse(envolve_3A | envolve_3B, " (3')", ""))) %>%
  ggplot(aes(tipo, par, fill = maior_trecho_cont)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = rot), size = 3) +
  facet_wrap(~versao) +
  scale_fill_gradient(low = "white", high = "#d73027", name = "maior trecho\ncontínuo (pb)") +
  labs(title = "Dímeros de primers: maior trecho complementar por combinação",
       subtitle = "Rótulo = maior trecho contínuo de pb complementares; '(3')' = extremidade 3' de algum primer participa do pareamento",
       x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(DIR_OUT, "fig6_resumo_dimeros.png"), p_dim, width = 13, height = 5, dpi = 300, bg = "white")

# ---- Exportar ------------------------------------------------------------------------------
write_xlsx(list(Alinhamento_alvo = tab_alvo, Extremidades_3_primers = tab_3,
                Extremidades_3_pares = tab_3_pares, Dimeros = tab_dimeros,
                Dimeros_comparacao = tab_dimeros_comp),
           file.path(DIR_OUT, "parte2_tabelas.xlsx"))

print(p3); print(p3p); print(p_dim); print(tab_dimeros_comp)
message("Parte 2 concluída. Resultados em: ", normalizePath(DIR_OUT))
# ==============================================================================
# PARTE 3/3 — PARÂMETROS FÍSICO-QUÍMICOS (Tm, %GC, HAIRPIN) — MODELO CIENTÍFICO
# PALETA VERMELHA ÚNICA: mesma cor para a mesma fonte em todas as figuras
# Saídas (pasta "resultados/"):
#   - parte3_tabelas.xlsx
#   - fig7 a fig12 em PNG
#   - Figuras_modelo_cientifico.pdf
# ==============================================================================
suppressPackageStartupMessages({
  library(tidyverse); library(patchwork); library(writexl); library(gridExtra)
})
if (!exists("DIR_OUT")) DIR_OUT <- "resultados"
if (!exists("primers")) list2env(readRDS(file.path(DIR_OUT, "parte1.rds")), envir = .GlobalEnv)
if (!exists("pares"))   list2env(readRDS(file.path(DIR_OUT, "parte1.rds")), envir = .GlobalEnv)

INCLUIR_FABRICANTE <- TRUE
ZOOM_TM_MAX <- 90
LIM_DTM <- 3      # |ΔTm| máximo entre os primers do par (°C)
GC_MIN  <- 40
GC_MAX  <- 60

# ---- Paleta vermelha ----------------------------------------------------------------
VERM       <- "#B2182B"   # vermelho principal
VERM_CLARO <- "#FDDBC7"
VERM_FAIXA <- "#FDE0DD"   # faixa de referência

COR_FONTE <- c(
  "Fabricante"            = "#67000D",
  "Primer-BLAST"          = "#B2182B",
  "IDT"                   = "#E0474C",
  "MERCK"                 = "#D6604D",
  "OLP"                   = "#8B0000",
  "ONE"                   = "#FB6A4A",
  "CLAD"                  = "#CB181D",
  "GEM"                   = "#A50F15",
  "NN + Owczarzy"         = "#EF3B2C",
  "NN + Sal SL98"         = "#F4A582",
  "NN + von Ahsen"        = "#E9967A",
  "%GC (fórmula)"         = "#7F0000",
  "Wallace 1978"          = "#FF6F61",
  "Calculado (sequência)" = "#67000D"
)
pal_fonte <- function(niveis) {
  cores <- COR_FONTE[niveis]
  cores[is.na(cores)] <- "#D6604D"
  setNames(cores, niveis)
}
forma_cient <- function(n) rep_len(c(16, 17, 15, 18, 1, 2, 0, 5, 6, 7, 8, 3, 4), n)

# ---- Tema científico ----------------------------------------------------------------
theme_cient <- function(base = 10) {
  theme_classic(base_size = base, base_family = "serif") +
    theme(
      axis.line        = element_line(colour = "black", linewidth = 0.4),
      axis.ticks       = element_line(colour = "black", linewidth = 0.3),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.3),
      strip.text       = element_text(face = "bold", size = base - 1),
      legend.key       = element_blank(),
      legend.title     = element_text(face = "bold"),
      plot.title       = element_text(face = "bold", hjust = 0, size = base + 1),
      plot.subtitle    = element_text(hjust = 0, size = base - 1),
      plot.caption     = element_text(hjust = 0, size = base - 2, colour = "grey20"),
      axis.text.x      = element_text(angle = 50, hjust = 1))
}
theme_set(theme_cient())
tema_x <- theme(axis.text.x = element_text(angle = 50, hjust = 1), legend.position = "bottom")

# ---- 0b. Dados do PDF (ONE, CLAD, GEM) ----------------------------------------------
extra_pdf <- tribble(
  ~nome,      ~Tm_ONE, ~Tm_CLAD, ~Tm_GEM, ~GC_ONE, ~GC_CLAD, ~GC_GEM,
  "L1",         64.0,    63.4,     66.2,    80.0,    70.0,     70.0,
  "L2",         58.0,    58.7,     61.8,    50.0,    54.2,     54.2,
  "F3",         55.0,    50.5,     53.5,    39.1,    34.8,     34.8,
  "B3",         56.0,    50.0,     55.2,    40.0,    36.0,     36.0,
  "Leish1",     60.0,    57.9,     62.8,    56.5,    52.2,     52.2,
  "Leish2",     59.0,    58.5,     63.4,    75.0,    70.6,     70.6,
  "R221",       55.0,    50.0,     55.9,    45.0,    45.0,     45.0,
  "R332",       62.0,    57.3,     60.0,    60.0,    60.0,     60.0,
  "R223",       61.0,    58.1,     59.5,    63.2,    57.9,     57.9,
  "R333",       63.0,    63.7,     67.5,    76.5,    72.2,     72.2,
  "LeishFIP",   76.0,    65.1,     70.5,    46.8,    38.3,     38.3,
  "LeishBIP",   73.0,    66.3,     69.1,    45.5,    45.5,     45.5,
  "F3_LAMP",    56.0,    50.4,     55.9,    50.0,    45.0,     45.0,
  "B3_LAMP",    54.0,    51.4,     53.6,    32.0,    32.0,     32.0
)
primers <- primers %>%
  select(-any_of(setdiff(names(extra_pdf), "nome"))) %>%
  left_join(extra_pdf, by = "nome")
primers$Tm_IDT[primers$nome == "Leish1"] <- 58.5
primers$GC_calc <- vapply(primers$seq, function(s) 100 * mean(strsplit(s, "")[[1]] %in% c("G", "C")),
                          numeric(1), USE.NAMES = FALSE)
if (!"dG_IDT" %in% names(primers)) primers$dG_IDT <- NA_real_

ord_prim <- primers$nome
ord_conj <- unique(primers$conjunto)
ordena <- function(d) d %>% mutate(nome = factor(nome, levels = ord_prim),
                                   conjunto = factor(conjunto, levels = ord_conj))

plat_tm <- c(Tm_Fabricante = "Fabricante", Tm_PBLAST = "Primer-BLAST", Tm_IDT = "IDT",
             Tm_MERCK = "MERCK", Tm_OLP = "OLP", Tm_ONE = "ONE", Tm_CLAD = "CLAD", Tm_GEM = "GEM")
if (!INCLUIR_FABRICANTE) plat_tm <- plat_tm[names(plat_tm) != "Tm_Fabricante"]
met_tm  <- c(NN_Owczarzy = "NN + Owczarzy", NN_SL98 = "NN + Sal SL98", NN_vonAhsen = "NN + von Ahsen",
             GC_formula = "%GC (fórmula)", Wallace = "Wallace 1978")
PLAT_REF <- c("Tm_PBLAST", "Tm_IDT", "Tm_MERCK", "Tm_OLP", "Tm_ONE", "Tm_CLAD", "Tm_GEM")
plat_gc  <- c(GC_PBLAST = "Primer-BLAST", GC_IDT = "IDT", GC_MERCK = "MERCK", GC_OLP = "OLP",
              GC_ONE = "ONE", GC_CLAD = "CLAD", GC_GEM = "GEM")
plat_hp  <- c(Hp_PBLAST = "Primer-BLAST", Hp_IDT = "IDT", Hp_MERCK = "MERCK")

# ==============================================================================
# 1. TEMPERATURA DE MELTING
# ==============================================================================
dA <- primers %>%
  select(conjunto, nome, all_of(names(plat_tm))) %>%
  pivot_longer(all_of(names(plat_tm)), names_to = "fonte", values_to = "Tm") %>%
  mutate(fonte = factor(unname(plat_tm[fonte]), levels = unname(plat_tm))) %>%
  filter(!is.na(Tm))
pA <- dA %>% ordena() %>%
  ggplot(aes(nome, Tm, colour = fonte, shape = fonte)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  facet_grid(~conjunto, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = pal_fonte(levels(dA$fonte)), name = "Plataforma") +
  scale_shape_manual(values = forma_cient(nlevels(dA$fonte)), name = "Plataforma") +
  labs(title = "Temperatura de melting por plataforma", x = NULL, y = "Tm (°C)",
       caption = "Valores extraídos diretamente de cada plataforma.") + tema_x
ggsave(file.path(DIR_OUT, "fig7_TmA_plataformas.png"), pA, width = 14, height = 6, dpi = 300, bg = "white")

tab_tmA <- primers %>%
  select(conjunto, nome, all_of(names(plat_tm))) %>%
  rename_with(~ unname(plat_tm[.x]), all_of(names(plat_tm)))
mA <- as.matrix(tab_tmA[, unname(plat_tm)])
tab_tmA$media     <- rowMeans(mA, na.rm = TRUE)
tab_tmA$dp        <- apply(mA, 1, sd, na.rm = TRUE)
tab_tmA$amplitude <- apply(mA, 1, function(v) diff(range(v, na.rm = TRUE)))
tab_tmA <- tab_tmA %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
resumo_tmA <- dA %>%
  left_join(primers %>% select(nome, Tm_IDT), by = "nome") %>%
  group_by(plataforma = fonte) %>%
  summarise(n = n(), media = mean(Tm), dp = sd(Tm), minimo = min(Tm), maximo = max(Tm),
            vies_vs_IDT = mean(Tm - Tm_IDT, na.rm = TRUE),
            r_vs_IDT = suppressWarnings(cor(Tm, Tm_IDT, use = "complete.obs")), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

fontes_B <- c(plat_tm, met_tm)
dB <- primers %>%
  select(conjunto, nome, all_of(names(fontes_B))) %>%
  pivot_longer(all_of(names(fontes_B)), names_to = "fonte", values_to = "Tm") %>%
  mutate(fonte = factor(unname(fontes_B[fonte]), levels = unname(fontes_B)),
         tipo = ifelse(fonte %in% unname(plat_tm), "Plataforma", "Método calculado")) %>%
  filter(!is.na(Tm))
grafB <- function(d, titulo, subtitulo = NULL) {
  d %>% ordena() %>%
    ggplot(aes(nome, Tm, colour = fonte, shape = tipo)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.8)) +
    facet_grid(~conjunto, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = pal_fonte(levels(dB$fonte)), name = "Fonte") +
    scale_shape_manual(values = c(Plataforma = 16, `Método calculado` = 1), name = NULL) +
    labs(title = titulo, subtitle = subtitulo, x = NULL, y = "Tm (°C)") + tema_x
}
pB <- (grafB(dB, "Tm: plataformas vs. métodos calculados", "Painel superior: todos os valores") /
         grafB(dB %>% filter(Tm <= ZOOM_TM_MAX), "Ampliação", sprintf("Tm ≤ %d °C", ZOOM_TM_MAX))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(DIR_OUT, "fig8_TmB_plataformas_vs_metodos.png"), pB, width = 15, height = 11, dpi = 300, bg = "white")

tab_tmB <- primers %>%
  select(conjunto, nome, all_of(names(fontes_B))) %>%
  rename_with(~ unname(fontes_B[.x]), all_of(names(fontes_B)))
tab_tmB$media_plataformas <- rowMeans(as.matrix(primers[, PLAT_REF]), na.rm = TRUE)
delta <- sweep(as.matrix(tab_tmB[, unname(fontes_B)]), 1, tab_tmB$media_plataformas, "-")
colnames(delta) <- paste0("Δ ", colnames(delta))
tab_tmB <- bind_cols(tab_tmB, as_tibble(delta)) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
resumo_tmB <- dB %>%
  left_join(tab_tmB %>% select(nome, media_plataformas), by = "nome") %>%
  group_by(fonte, tipo) %>%
  summarise(n = n(), vies_medio = mean(Tm - media_plataformas),
            MAE = mean(abs(Tm - media_plataformas)),
            RMSE = sqrt(mean((Tm - media_plataformas)^2)),
            r = suppressWarnings(cor(Tm, media_plataformas)), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# ==============================================================================
# 2. PORCENTAGEM DE GC
# ==============================================================================
dGC <- primers %>%
  select(conjunto, nome, GC_calc, all_of(names(plat_gc))) %>%
  pivot_longer(all_of(names(plat_gc)), names_to = "plataforma", values_to = "GC") %>%
  mutate(plataforma = factor(unname(plat_gc[plataforma]), levels = unname(plat_gc)),
         delta = GC - GC_calc) %>%
  filter(!is.na(GC))
reg_gc <- dGC %>%
  group_by(plataforma) %>%
  summarise(n = n(), inclinacao = unname(coef(lm(GC ~ GC_calc))[2]),
            intercepto = unname(coef(lm(GC ~ GC_calc))[1]),
            R2 = summary(lm(GC ~ GC_calc))$r.squared,
            desvio_medio_abs = mean(abs(delta)), desvio_max_abs = max(abs(delta)), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)),
         rotulo = sprintf("y = %.3fx %+.2f\nR² = %.4f", inclinacao, intercepto, R2))
lim_gc <- range(c(dGC$GC, dGC$GC_calc)) + c(-3, 3)
pGC1 <- ggplot(dGC, aes(GC_calc, GC)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey30") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.6, colour = VERM) +
  geom_point(size = 2, colour = VERM) +
  geom_text(data = reg_gc, aes(x = lim_gc[1] + 1, y = lim_gc[2] - 1, label = rotulo),
            hjust = 0, vjust = 1, size = 2.8, inherit.aes = FALSE, family = "serif") +
  facet_wrap(~plataforma, nrow = 1) +
  coord_equal(xlim = lim_gc, ylim = lim_gc) +
  labs(title = "%GC: cada plataforma vs. %GC calculado da sequência",
       subtitle = "Tracejado = identidade (y = x); linha vermelha = regressão linear",
       x = "%GC calculado", y = "%GC da plataforma")
lim_d <- max(1, max(abs(dGC$delta)))
pGC2 <- dGC %>% ordena() %>%
  ggplot(aes(nome, delta, colour = plataforma, shape = plataforma)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_point(size = 2.4, position = position_dodge(width = 0.6)) +
  facet_grid(~conjunto, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = pal_fonte(levels(dGC$plataforma)), name = "Plataforma") +
  scale_shape_manual(values = forma_cient(nlevels(dGC$plataforma)), name = "Plataforma") +
  coord_cartesian(ylim = c(-lim_d, lim_d)) +
  labs(title = "Desvio (plataforma − calculado) por primer", x = NULL, y = "Δ %GC (pontos percentuais)") + tema_x
pGC <- pGC1 / pGC2 + plot_layout(heights = c(1.1, 1))
ggsave(file.path(DIR_OUT, "fig9_GC_plataformas.png"), pGC, width = 14, height = 10, dpi = 300, bg = "white")

tab_gc <- primers %>%
  select(conjunto, nome, `GC calculado (R)` = GC_calc, all_of(names(plat_gc))) %>%
  rename_with(~ unname(plat_gc[.x]), all_of(names(plat_gc)))
mG <- as.matrix(tab_gc[, unname(plat_gc)])
tab_gc$amplitude_entre_plataformas <- apply(mG, 1, function(v) diff(range(v, na.rm = TRUE)))
tab_gc <- tab_gc %>% mutate(across(where(is.numeric), ~ round(.x, 2)))

# ==============================================================================
# 3. GRAMPO / HAIRPIN
# ==============================================================================
param_hairpin <- tribble(
  ~plataforma,    ~o_que_mede,                                      ~escala_max, ~limiar_alerta, ~escala_txt,        ~limiar_txt,      ~Na_mM,    ~Mg_mM,    ~oligo_uM, ~temp_C,
  "Primer-BLAST", "Self-complementarity (escore de alinhamento)",   8,           6,              "0–8*",             "≥ 6*",           "—",       "—",       "—",       "—",
  "IDT",          "Hairpin (UNAFold; confirmar se nº ou ΔG)",       10,          NA,             "0–10 (máx. obs.)", "não definido",   "50*",     "0*",      "0.25*",   "conferir",
  "MERCK",        "Índice qualitativo de grampo (legenda do PDF)",  5,           3,              "0–5",              "≥ 3 (moderado)", "conferir", "conferir", "conferir", "conferir"
)
dH <- primers %>%
  select(conjunto, nome, all_of(names(plat_hp))) %>%
  pivot_longer(all_of(names(plat_hp)), names_to = "plataforma", values_to = "valor") %>%
  mutate(plataforma = factor(unname(plat_hp[plataforma]), levels = param_hairpin$plataforma)) %>%
  left_join(param_hairpin %>% select(plataforma, escala_max, limiar_alerta), by = "plataforma") %>%
  mutate(norm = valor / escala_max)
pH1 <- dH %>% filter(!is.na(valor)) %>% ordena() %>%
  ggplot(aes(nome, valor)) +
  geom_col(fill = VERM, colour = "black", linewidth = 0.2, width = 0.7) +
  geom_hline(data = param_hairpin %>% filter(!is.na(limiar_alerta)),
             aes(yintercept = limiar_alerta), linetype = "dashed") +
  geom_hline(data = param_hairpin, aes(yintercept = escala_max), linetype = "dotted") +
  facet_wrap(~plataforma, nrow = 1, scales = "free_y") +
  labs(title = "Predição de grampo: valores brutos por plataforma",
       subtitle = "Tracejado = limiar de alerta; pontilhado = máximo da escala", x = NULL, y = "Valor reportado") +
  tema_x
pH2 <- dH %>% ordena() %>%
  mutate(plataforma = factor(plataforma, levels = rev(param_hairpin$plataforma))) %>%
  ggplot(aes(nome, plataforma, fill = norm)) +
  geom_tile(colour = "black", linewidth = 0.2) +
  geom_text(aes(label = valor), size = 2.8, family = "serif") +
  facet_grid(~conjunto, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "white", high = "#EF8A62", limits = c(0, 1), na.value = "grey90",
                      name = "valor / máx.") +
  labs(title = "Mesmos dados normalizados pela escala de cada plataforma",
       subtitle = "Número = valor bruto; cinza-claro = indisponível", x = NULL, y = NULL) +
  tema_x + theme(panel.grid = element_blank())
tab_param_fig <- param_hairpin %>%
  transmute(Plataforma = plataforma, `O que o valor mede` = o_que_mede, Escala = escala_txt,
            `Limiar de alerta` = limiar_txt, `Na+ (mM)` = Na_mM, `Mg2+ (mM)` = Mg_mM,
            `Oligo (µM)` = oligo_uM, `Temp. (°C)` = temp_C)
pH3 <- wrap_elements(full = tableGrob(tab_param_fig, rows = NULL, theme = ttheme_minimal(base_size = 8)))
if (any(!is.na(primers$dG_IDT))) {
  pH4 <- primers %>% filter(!is.na(dG_IDT)) %>% ordena() %>%
    ggplot(aes(nome, dG_IDT)) + geom_col(fill = VERM, colour = "black", width = 0.7) +
    labs(title = "ΔG do hairpin (IDT)", x = NULL, y = "ΔG (kcal/mol)") + tema_x
  pHairpin <- pH1 / pH2 / pH4 / pH3 + plot_layout(heights = c(3, 1.4, 2, 1.3))
} else {
  pHairpin <- pH1 / pH2 / pH3 + plot_layout(heights = c(3, 1.4, 1.3))
}
ggsave(file.path(DIR_OUT, "fig10_hairpin_plataformas.png"), pHairpin, width = 15, height = 13, dpi = 300, bg = "white")
tab_hairpin <- primers %>%
  select(conjunto, nome, Hp_PBLAST, Hp_IDT, Hp_MERCK) %>%
  mutate(norm_PBLAST = Hp_PBLAST / param_hairpin$escala_max[1],
         norm_IDT    = Hp_IDT    / param_hairpin$escala_max[2],
         norm_MERCK  = Hp_MERCK  / param_hairpin$escala_max[3],
         alerta_PBLAST = Hp_PBLAST >= param_hairpin$limiar_alerta[1],
         alerta_MERCK  = Hp_MERCK  >= param_hairpin$limiar_alerta[3]) %>%
  mutate(across(starts_with("norm_"), ~ round(.x, 2)))
corr_hairpin <- round(cor(primers[, names(plat_hp)], use = "pairwise.complete.obs", method = "spearman"), 2)
colnames(corr_hairpin) <- rownames(corr_hairpin) <- unname(plat_hp)
corr_hairpin <- as_tibble(corr_hairpin, rownames = "plataforma")

# ==============================================================================
# 4. CRITÉRIO DA LITERATURA: |ΔTm| ≤ 3 °C ENTRE OS DOIS PRIMERS DO PAR
# ==============================================================================
fontes_tm_all <- c(plat_tm, met_tm)
tm_val <- primers %>%
  select(nome, all_of(names(fontes_tm_all))) %>%
  pivot_longer(-nome, names_to = "cod", values_to = "Tm")
d_tm_par <- pares %>%
  select(par, p1, p2) %>%
  left_join(tm_val %>% rename(Tm1 = Tm), by = c("p1" = "nome")) %>%
  left_join(tm_val %>% rename(Tm2 = Tm), by = c("p2" = "nome", "cod")) %>%
  mutate(fonte = factor(unname(fontes_tm_all[cod]), levels = unname(fontes_tm_all)),
         tipo  = factor(ifelse(fonte %in% unname(met_tm), "Método calculado", "Plataforma"),
                        levels = c("Plataforma", "Método calculado")),
         delta = round(abs(Tm1 - Tm2), 2),
         dentro = delta <= LIM_DTM,
         par = factor(par, levels = pares$par))
dp_tm <- d_tm_par %>% filter(!is.na(delta))
pTm_d1 <- ggplot(dp_tm, aes(par, delta, colour = fonte, shape = fonte)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = LIM_DTM, fill = VERM_FAIXA) +
  geom_hline(yintercept = LIM_DTM, linetype = "dashed") +
  geom_point(size = 2.2, position = position_dodge(width = 0.7)) +
  expand_limits(y = 0) +
  facet_wrap(~tipo, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = pal_fonte(levels(dp_tm$fonte)), name = "Fonte") +
  scale_shape_manual(values = forma_cient(nlevels(dp_tm$fonte)), name = "Fonte") +
  labs(x = "Par de primers", y = expression("|" * Delta * "Tm| (°C)"),
       title = sprintf("Diferença de Tm entre os primers de cada par (critério ≤ %g °C)", LIM_DTM),
       caption = sprintf("Faixa rosada: |ΔTm| ≤ %g °C; linha tracejada: limite.", LIM_DTM))
pTm_d2 <- ggplot(dp_tm, aes(par, fct_rev(fonte), fill = dentro)) +
  geom_tile(colour = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f", delta)), size = 2.8, family = "serif") +
  facet_grid(tipo ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(`TRUE` = VERM_CLARO, `FALSE` = "#F4A582"),
                    labels = c(`TRUE` = sprintf("ΔTm ≤ %g °C", LIM_DTM),
                               `FALSE` = sprintf("ΔTm > %g °C", LIM_DTM)), name = NULL) +
  labs(title = "Valores de |ΔTm| por par e por fonte", x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), legend.position = "bottom")
pTm_dif <- pTm_d1 / pTm_d2 + plot_layout(heights = c(1.1, 1))
ggsave(file.path(DIR_OUT, "fig11_deltaTm_pares.png"), pTm_dif, width = 14, height = 14, dpi = 300, bg = "white")
tab_dtm_largo <- d_tm_par %>% select(par, p1, p2, fonte, delta) %>%
  pivot_wider(names_from = fonte, values_from = delta) %>% mutate(par = as.character(par))
resumo_dtm_fonte <- dp_tm %>% group_by(fonte, tipo) %>%
  summarise(n_pares = n(), n_ate_limite = sum(dentro),
            pct_ate_limite = round(100 * n_ate_limite / n_pares, 1),
            delta_medio = round(mean(delta), 2), delta_max = max(delta), .groups = "drop") %>%
  mutate(tipo = as.character(tipo))
resumo_dtm_par <- dp_tm %>% group_by(par, p1, p2, tipo) %>%
  summarise(n_fontes = n(), n_ate_limite = sum(dentro),
            pct_ate_limite = round(100 * n_ate_limite / n_fontes, 1),
            delta_min = min(delta), delta_max = max(delta), .groups = "drop") %>%
  mutate(par = as.character(par), tipo = as.character(tipo))

# ==============================================================================
# 5. CRITÉRIO DA LITERATURA: %GC ENTRE 40% E 60%
# ==============================================================================
fontes_gc_all <- c(GC_calc = "Calculado (sequência)", GC_PBLAST = "Primer-BLAST", GC_IDT = "IDT",
                   GC_MERCK = "MERCK", GC_OLP = "OLP", GC_ONE = "ONE", GC_CLAD = "CLAD", GC_GEM = "GEM")
lab_abaixo <- sprintf("abaixo de %g%%", GC_MIN)
lab_dentro <- sprintf("dentro (%g–%g%%)", GC_MIN, GC_MAX)
lab_acima  <- sprintf("acima de %g%%", GC_MAX)
d_gc_f <- primers %>%
  select(conjunto, nome, all_of(names(fontes_gc_all))) %>%
  pivot_longer(all_of(names(fontes_gc_all)), names_to = "cod", values_to = "GC") %>%
  filter(!is.na(GC)) %>%
  mutate(GC = round(GC, 1),
         fonte = factor(unname(fontes_gc_all[cod]), levels = unname(fontes_gc_all)),
         status = factor(case_when(GC < GC_MIN ~ lab_abaixo, GC > GC_MAX ~ lab_acima, TRUE ~ lab_dentro),
                         levels = c(lab_abaixo, lab_dentro, lab_acima))) %>%
  ordena()
pGCf1 <- ggplot(d_gc_f, aes(nome, GC, colour = fonte, shape = fonte)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = GC_MIN, ymax = GC_MAX, fill = VERM_FAIXA) +
  geom_hline(yintercept = c(GC_MIN, GC_MAX), linetype = "dashed") +
  geom_point(size = 2.4, position = position_dodge(width = 0.7)) +
  facet_grid(~conjunto, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = pal_fonte(levels(d_gc_f$fonte)), name = "Fonte") +
  scale_shape_manual(values = forma_cient(nlevels(d_gc_f$fonte)), name = "Fonte") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10)) +
  labs(title = sprintf("%%GC de cada primer vs. faixa recomendada (%g–%g%%)", GC_MIN, GC_MAX),
       caption = sprintf("Faixa rosada: %g–%g%%; linhas tracejadas: limites.", GC_MIN, GC_MAX),
       x = NULL, y = "Conteúdo de GC (%)") + tema_x
pGCf2 <- ggplot(d_gc_f, aes(nome, fct_rev(fonte), fill = status)) +
  geom_tile(colour = "black", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f", GC)), size = 2.8, family = "serif") +
  facet_grid(~conjunto, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(c("#FDE0DD", "#F4A582", "#B2182B"),
                                      c(lab_abaixo, lab_dentro, lab_acima)),
                    drop = FALSE, name = NULL) +
  labs(title = "Valores de %GC por primer e por fonte", x = NULL, y = NULL) +
  tema_x + theme(panel.grid = element_blank())
pGC_faixa <- pGCf1 / pGCf2 + plot_layout(heights = c(1.1, 1))
ggsave(file.path(DIR_OUT, "fig12_GC_faixa_40_60.png"), pGC_faixa, width = 15, height = 12, dpi = 300, bg = "white")
tab_gc_faixa <- d_gc_f %>% select(conjunto, nome, fonte, GC) %>%
  pivot_wider(names_from = fonte, values_from = GC) %>% mutate(across(c(conjunto, nome), as.character))
resumo_gc_primer <- d_gc_f %>% group_by(conjunto, nome) %>%
  summarise(GC_calculado = GC[fonte == "Calculado (sequência)"][1],
            status_calculado = as.character(status[fonte == "Calculado (sequência)"][1]),
            n_fontes = n(), n_dentro = sum(status == lab_dentro),
            dentro_em_todas = n_dentro == n_fontes,
            GC_min = min(GC), GC_max = max(GC), .groups = "drop") %>%
  mutate(across(c(conjunto, nome), as.character))
resumo_gc_fonte <- d_gc_f %>% group_by(fonte) %>%
  summarise(n_primers = n(), n_dentro = sum(status == lab_dentro),
            pct_dentro = round(100 * n_dentro / n_primers, 1),
            n_abaixo = sum(status == lab_abaixo), n_acima = sum(status == lab_acima),
            GC_medio = round(mean(GC), 1), .groups = "drop")

# ==============================================================================
# EXPORTAR TABELAS E PDF FINAL
# ==============================================================================
write_xlsx(list(TmA_tabela = tab_tmA, TmA_resumo = resumo_tmA,
                TmB_tabela = tab_tmB, TmB_resumo = resumo_tmB,
                GC_tabela = tab_gc, GC_regressao = reg_gc %>% select(-rotulo),
                Hairpin_tabela = tab_hairpin, Hairpin_correlacao = corr_hairpin,
                Hairpin_parametros = param_hairpin,
                dTm_pares = tab_dtm_largo, dTm_resumo_fonte = resumo_dtm_fonte,
                dTm_resumo_par = resumo_dtm_par,
                GC_faixa_tabela = tab_gc_faixa, GC_faixa_primer = resumo_gc_primer,
                GC_faixa_fonte = resumo_gc_fonte, Dados_PDF_extra = extra_pdf),
           file.path(DIR_OUT, "parte3_tabelas.xlsx"))

figs_pdf <- list(pA, pB, pGC, pHairpin, pTm_dif, pGC_faixa)
pdf(file.path(DIR_OUT, "Figuras_modelo_cientifico.pdf"), width = 11, height = 8.5)
for (p in figs_pdf) print(p)
dev.off()
message("Parte 3 concluída. Figuras e PDF em: ", normalizePath(DIR_OUT))