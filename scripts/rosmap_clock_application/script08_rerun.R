# =============================================================================
# 08_clock_gene_breakdown_rerun.R
# =============================================================================
# What is the astrocyte clock reading in ROSMAP? Uses the per-donor values
# script 06 saved (no big load; about a minute).
#
#   1. Halves. Splits the clock into the genes it treats as rising with age
#      and those it treats as falling with age. Tests each half against real
#      age (controls) and against Braak stage (all donors).
#   2. Exact per-gene breakdown. Each gene's contribution = its clock weight x
#      its own Braak effect (same donors, same covariates). The contributions
#      add up exactly to the clock's Braak effect from script 06 (+0.9 per
#      stage), so this shows which genes carry the signal. Same for age.
#   3. Rescoring without reactive-astrocyte genes: (a) the 6 marker genes,
#      (b) clock genes whose expression follows the reactive score closely.
#
# The plan below is fixed before running and saved to a file.
# HOW TO RUN: click Source. Paste everything from "==== 1. HALVES".
# =============================================================================


# ---- SETTINGS ----------------------------------------------------------------

WORK_DIR    <- "F:/scentropy/ROSMAP"
OUT_DIR     <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "gene_breakdown")
CLOCK_DIR   <- file.path(WORK_DIR, "aging_clock_id_matched")
CLOCK_FILE  <- "Supplementary_Data_5n.csv"
INPUT_CACHE <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "clock_input_mean_lognorm.rds")
RESULTS_06  <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "aging_clock_results.csv")
META_FILE     <- file.path(WORK_DIR, "Astrocyte_donor_metadata.rds")
CASE_LABEL    <- "yes"
CONTROL_LABEL <- "no"

MIN_CELLS_ALL      <- 50
REACTIVE_GENES     <- c("GFAP", "VIM", "CD44", "SERPINA3", "CHI3L1", "OSMR")
REACTIVE_R_CUTOFF  <- 0.5   # clock genes correlating at least this much with the reactive score
TOP_N              <- 10    # "concentrated" = this many genes give >= 50% of the Braak signal

PLAN <- c(
  "ASTROCYTE CLOCK GENE BREAKDOWN - PLAN (fixed before running)",
  "Data: clock 5n, all astrocytes, donors with >= 50 nuclei; covariates as in script 06",
  "  (age group, sex, PMI, study, chemistry, log nuclei count).",
  "1. Halves: genes with positive average weight ('rises with age') and negative weight",
  "   ('falls with age'), each tested against age band in controls and Braak stage in all donors.",
  sprintf("2. Exact breakdown: contribution = weight x gene's Braak effect. Concentrated if <= %d genes", TOP_N),
  "   give >= 50% of the clock's Braak effect; otherwise spread. Same breakdown for age in controls.",
  "3. Rescore without (a) the 6 reactive marker genes, (b) clock genes correlating",
  sprintf("   r >= %.1f with the reactive score; report how much of the Braak effect remains.", REACTIVE_R_CUTOFF))


# ---- Setup -------------------------------------------------------------------

options(error = NULL, width = 150)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (p in c("ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install ", p, " first.", call. = FALSE)
}
suppressPackageStartupMessages(library(ggplot2))
writeLines(PLAN, file.path(OUT_DIR, "gene_breakdown_plan.txt"))


# ---- Helpers -----------------------------------------------------------------

norm_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\.0+$", "", x)
  sub("^0+", "", x)
}
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
clean_factor <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("NA", "")] <- NA
  factor(x)
}
usable <- function(d, vars) {
  vars[vapply(vars, function(v) length(unique(na.omit(d[[v]]))) >= 2, logical(1))]
}
find_clock_file <- function(fname) {
  pat  <- paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$")
  hits <- list.files(CLOCK_DIR, pattern = pat, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) stop(fname, " not found inside ", CLOCK_DIR, call. = FALSE)
  hits[1]
}
read_clock <- function(path) {
  d    <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  fold_cols <- grep("fold", colnames(d), ignore.case = TRUE)
  if (!length(fold_cols)) fold_cols <- seq(2, ncol(d))
  B <- vapply(d[fold_cols], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d)))
  B <- matrix(B, nrow = nrow(d))
  int_row <- grep("intercept", feat, ignore.case = TRUE)
  B <- B[-int_row, , drop = FALSE]
  rownames(B) <- feat[-int_row]
  B[is.na(B)] <- 0
  if (anyDuplicated(rownames(B))) B <- rowsum(B, rownames(B))
  B
}
# One model per response column; returns the focal term's beta, se, p
term_stats <- function(D, Y, focal, covs) {
  rhs <- paste(c(focal, covs), collapse = " + ")
  t(vapply(seq_len(ncol(Y)), function(j) {
    D$y_ <- Y[, j]
    co <- coef(summary(lm(as.formula(paste("y_ ~", rhs)), data = D)))
    if (focal %in% rownames(co)) co[focal, c(1, 2, 4)] else c(NA_real_, NA_real_, NA_real_)
  }, numeric(3)))
}
one_stat <- function(D, y, focal, covs) {
  s <- term_stats(D, matrix(y, ncol = 1), focal, covs)
  setNames(s[1, ], c("beta", "se", "p"))
}


# ---- STEP 1: data ------------------------------------------------------------

cat("==== STEP 1: data ====\n")
if (!file.exists(INPUT_CACHE)) stop("Not found: ", INPUT_CACHE, " (it comes from script 06).", call. = FALSE)
cin <- readRDS(INPUT_CACHE)
M   <- cin$mean_lognorm
gm  <- cin$meta

B <- read_clock(find_clock_file(CLOCK_FILE))
w <- rowMeans(B)                  # mean of the 5 folds = the weight that matters
w <- w[w != 0]
genes <- intersect(names(w), rownames(M))
cat(length(genes), "of", length(w), "clock genes with a nonzero average weight are measured in ROSMAP\n")

meta_raw <- as.data.frame(readRDS(META_FILE))
meta <- data.frame(donor = norm_id(meta_raw$projid), stringsAsFactors = FALSE)
meta$AD        <- trimws(as.character(meta_raw$AD))
meta$tau       <- to_num(meta_raw$braaksc)
meta$sex       <- clean_factor(meta_raw$msex)
meta$pmi       <- to_num(meta_raw$pmi)
meta$study     <- clean_factor(meta_raw$study)
meta$chemistry <- clean_factor(meta_raw$chemistry)
age_chr        <- trimws(as.character(meta_raw$age_death))
AGE_CENSORED   <- any(grepl("+", age_chr, fixed = TRUE))
meta$age_num   <- to_num(sub("+", "", age_chr, fixed = TRUE))
meta$age_group <- cut(meta$age_num, breaks = c(-Inf, 80, 85, 90, Inf), right = FALSE,
                      labels = c("<80", "80-84", "85-89", "90+"))
meta$age_band  <- as.numeric(meta$age_group)
meta$age_per5  <- meta$age_num / 5
meta <- meta[!duplicated(meta$donor), ]
AGE_TERM_COV   <- if (AGE_CENSORED) "age_group" else "age_num"
AGE_TERM_FOCAL <- if (AGE_CENSORED) "age_band"  else "age_per5"

g_all <- gm[gm$celltype == "ALL" & gm$n_cells >= MIN_CELLS_ALL, ]
X <- t(M[genes, g_all$group, drop = FALSE])          # donors x genes
d <- data.frame(donor = g_all$donor, n_cells = g_all$n_cells, row_ = seq_len(nrow(g_all)),
                stringsAsFactors = FALSE)
R6 <- REACTIVE_GENES[REACTIVE_GENES %in% rownames(M)]
rz <- scale(t(M[R6, g_all$group, drop = FALSE]))
d$reactive <- rowMeans(rz, na.rm = TRUE)
d <- merge(d, meta, by = "donor")
d <- d[order(d$row_), ]
X <- X[d$row_, , drop = FALSE]
d$log_ncells <- log(d$n_cells)
cat(nrow(d), "donors with >= ", MIN_CELLS_ALL, " astrocyte nuclei and metadata\n", sep = "")

tech  <- c("sex", "pmi", "study", "chemistry", "log_ncells")
cov_b <- c(AGE_TERM_COV, tech)
ib <- which(complete.cases(d[, c("tau", cov_b)]))
Db <- droplevels(d[ib, ])
Xb <- X[ib, , drop = FALSE]
cov_b <- usable(Db, cov_b)
ia <- which(d$AD == CONTROL_LABEL & complete.cases(d[, c(AGE_TERM_FOCAL, tech)]))
Da <- droplevels(d[ia, ])
Xa <- X[ia, , drop = FALSE]
cov_a <- usable(Da, tech)
cat("Braak models:", nrow(Db), "donors | age models (controls):", nrow(Da), "donors\n")

up   <- genes[w[genes] > 0]
down <- genes[w[genes] < 0]
score <- function(Xm, set) if (length(set)) as.numeric(Xm[, set, drop = FALSE] %*% w[set]) else rep(0, nrow(Xm))


# ---- STEP 2: halves ----------------------------------------------------------

cat("\n==== 1. HALVES ====\n")
cat("Braak beta = clock-years per Braak stage (all donors); age beta = clock-years per",
    if (AGE_CENSORED) "age band (about 5 years)" else "5 years", "(controls)\n")
halves <- list(whole_clock = genes, rises_with_age = up, falls_with_age = down)
half_tab <- do.call(rbind, lapply(names(halves), function(h) {
  sb <- one_stat(Db, score(Xb, halves[[h]]), "tau", cov_b)
  sa <- one_stat(Da, score(Xa, halves[[h]]), AGE_TERM_FOCAL, cov_a)
  data.frame(part = h, n_genes = length(halves[[h]]),
             braak_beta = sb[["beta"]], braak_p = sb[["p"]],
             age_beta = sa[["beta"]], age_p = sa[["p"]], stringsAsFactors = FALSE)
}))
for (i in seq_len(nrow(half_tab))) {
  h <- half_tab[i, ]
  cat(sprintf("  %-15s %4d genes | Braak beta = %+7.3f, p = %-9.3g | age beta = %+7.3f, p = %-9.3g\n",
              h$part, h$n_genes, h$braak_beta, h$braak_p, h$age_beta, h$age_p))
}
write.csv(half_tab, file.path(OUT_DIR, "halves.csv"), row.names = FALSE)

if (file.exists(RESULTS_06)) {
  r6 <- read.csv(RESULTS_06, stringsAsFactors = FALSE)
  h2 <- r6[r6$clock == "bootstrap_5n" & r6$celltype == "ALL" & r6$set == "all_donors" &
             r6$model == "H2_gap_vs_braak", ]
  if (nrow(h2)) {
    cat(sprintf("  (script 06 gave %+.3f per Braak stage; small differences = slightly different donor sets)\n",
                h2$beta[1]))
  }
}


# ---- STEP 3: exact per-gene breakdown ----------------------------------------

cat("\n==== 2. WHICH GENES CARRY THE SIGNAL ====\n")
sb <- term_stats(Db, Xb, "tau", cov_b)
sa <- term_stats(Da, Xa, AGE_TERM_FOCAL, cov_a)
tab <- data.frame(gene = genes, weight = unname(w[genes]),
                  clock_direction = ifelse(w[genes] > 0, "rises with age", "falls with age"),
                  braak_beta = sb[, 1], braak_p = sb[, 3],
                  braak_contribution = unname(w[genes]) * sb[, 1],
                  age_beta_controls = sa[, 1], age_p_controls = sa[, 3],
                  age_contribution = unname(w[genes]) * sa[, 1],
                  r_with_reactive = as.numeric(cor(Xb, Db$reactive)),
                  stringsAsFactors = FALSE)
tot_b <- half_tab$braak_beta[half_tab$part == "whole_clock"]
tot_a <- half_tab$age_beta[half_tab$part == "whole_clock"]
cat(sprintf("Clock's Braak effect %+.4f = sum of gene contributions %+.4f (should match)\n",
            tot_b, sum(tab$braak_contribution, na.rm = TRUE)))
tab$braak_share_pct <- 100 * tab$braak_contribution / tot_b
tab <- tab[order(-tab$braak_contribution), ]

pos <- sort(tab$braak_contribution, decreasing = TRUE)
cum <- cumsum(pos)
n50 <- if (tot_b > 0) which(cum >= 0.5 * tot_b)[1] else NA
n80 <- if (tot_b > 0) which(cum >= 0.8 * tot_b)[1] else NA
cat(sprintf("Genes needed to reach 50%% of the Braak effect: %s; 80%%: %s (of %d clock genes)\n",
            n50, n80, length(genes)))
cat("->", if (!is.na(n50) && n50 <= TOP_N) "CONCENTRATED in a few genes" else "SPREAD across many genes",
    sprintf("(rule: <= %d genes for 50%%)\n", TOP_N))

show <- function(t, k) {
  for (i in seq_len(min(k, nrow(t)))) {
    cat(sprintf("  %-14s weight %+8.4f (%s) | Braak effect %+.4f, p = %-9.2g | contribution %+.4f (%5.1f%%) | r with reactive %+.2f\n",
                t$gene[i], t$weight[i], t$clock_direction[i], t$braak_beta[i], t$braak_p[i],
                t$braak_contribution[i], t$braak_share_pct[i], t$r_with_reactive[i]))
  }
}
cat("\nTop 15 genes pushing the clock UP with Braak stage:\n")
show(tab, 15)
cat("\nTop 5 genes pulling the other way:\n")
show(tab[order(tab$braak_contribution), ], 5)

cat(sprintf("\nAge in controls: clock's age effect %+.4f per band. Top 10 genes by size of contribution:\n", tot_a))
ta <- tab[order(-abs(tab$age_contribution)), ]
for (i in seq_len(min(10, nrow(ta)))) {
  cat(sprintf("  %-14s weight %+8.4f | age effect %+.4f, p = %-9.2g | contribution %+.4f\n",
              ta$gene[i], ta$weight[i], ta$age_beta_controls[i], ta$age_p_controls[i],
              ta$age_contribution[i]))
}
write.csv(tab, file.path(OUT_DIR, "clock_gene_contributions.csv"), row.names = FALSE)


# ---- STEP 4: rescoring without reactive genes --------------------------------

cat("\n==== 3. WITHOUT REACTIVE GENES ====\n")
sets <- list(
  marker_genes = intersect(genes, REACTIVE_GENES),
  reactive_linked = tab$gene[which(tab$r_with_reactive >= REACTIVE_R_CUTOFF)])
for (nm in names(sets)) {
  s <- sets[[nm]]
  if (!length(s)) {
    cat(sprintf("  %-16s none of these are clock genes\n", nm))
    next
  }
  st <- one_stat(Db, score(Xb, setdiff(genes, s)), "tau", cov_b)
  cat(sprintf("  %-16s %3d genes removed (%s%s)\n", nm, length(s),
              paste(head(s, 8), collapse = ", "), if (length(s) > 8) ", ..." else ""))
  cat(sprintf("  %-16s Braak effect without them %+.3f (p = %.3g) vs %+.3f with them: %.0f%% remains\n",
              "", st[["beta"]], st[["p"]], tot_b, 100 * st[["beta"]] / tot_b))
}


# ---- STEP 5: figure ----------------------------------------------------------

top <- head(tab[tab$braak_contribution > 0, ], 20)
top$gene <- factor(top$gene, levels = rev(top$gene))
p <- ggplot(top, aes(braak_contribution, gene, fill = clock_direction)) +
  geom_col() +
  labs(x = "Contribution to the clock's Braak signal\n(clock-years per Braak stage)", y = NULL,
       fill = "In the clock, gene") +
  theme_classic(base_size = 13) +
  theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "top_genes_braak_signal.png"), p, width = 7, height = 6, dpi = 300)
ggsave(file.path(OUT_DIR, "top_genes_braak_signal.pdf"), p, width = 7, height = 6)
cat("\nDone. Tables and figure in:", OUT_DIR, "\n")