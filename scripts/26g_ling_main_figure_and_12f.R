# =============================================================================
# 26g_ling_main_figure_and_12f.R
# =============================================================================
# Part A. Main figure for the manuscript: Ling
#         predicted vs actual age (A) above the age-window results (B).
#         Drawn from saved CSVs; nothing recomputed.
# Part B. Plan section 12f (exploratory, written before running): gene
#         comparison WITHOUT clock weights. Each gene's partial correlation
#         with age (Ling, 12a covariates) vs with Braak stage (ROSMAP H2
#         covariates; SEA-AD T4 covariates); Spearman rho across genes;
#         significance from 2,000 permutations of residualized Ling age.
# About 3-5 minutes.
#
# HOW TO RUN: click Source. Paste everything from "==== A." down.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
suppressPackageStartupMessages(library(patchwork))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
options(width = 170)
set.seed(20261207)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
OUT <- file.path(SO, "26_ling")
ROS <- "F:/scentropy/ROSMAP"
RO  <- file.path(ROS, "outputs", "aging_clock_id_matched")
CT  <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
K   <- c(Astrocytes = "Ast", Microglia = "Mic", Oligodendrocytes = "Oli", OPCs = "Opc")
CLF <- c(Astrocytes = "Supplementary_Data_5n.csv", Microglia = "Supplementary_Data_5o.csv",
         Oligodendrocytes = "Supplementary_Data_5m.csv", OPCs = "Supplementary_Data_5p.csv")
NPERM <- 2000
F <- list(pred    = file.path(OUT, "26d_predictions.csv"),
          a12     = file.path(OUT, "26d_12a_full_range.csv"),
          win     = file.path(OUT, "26d_12b_windows.csv"),
          gmap    = file.path(OUT, "26b_ling_clock_gene_map.csv"),
          pairs   = file.path(OUT, "26e_gene_comparisons.csv"),
          map16a  = file.path(SO, "16a_clock_gene_map", "16a_clock_gene_map.csv"),
          prof15b = file.path(SO, "15b_donor_profiles_relabeled", "15b_donor_profiles.rds"),
          map14   = file.path(SO, "14_library_to_donor", "14_library_to_donor.rds"),
          clk_or  = file.path(ROS, "aging_clock"),
          clk_id  = file.path(ROS, "aging_clock_id_matched"),
          r_meta  = file.path(ROS, "Astrocyte_donor_metadata.rds"),
          r_a_in  = file.path(RO, "clock_input_mean_lognorm.rds"),
          r_o_in  = file.path(RO, "other_celltypes", "inputs"))
for (ct in CT) F[[paste0("prof_", ct)]] <- file.path(OUT, sprintf("26c_profiles_%s.rds", ct))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)

num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }
find_file <- function(dir, f) {
  h <- list.files(dir, pattern = paste0("^", gsub(".", "\\.", f, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop(f, " not found in ", dir); h[1]
}
read_clock <- function(path) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  isn <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!isn)[1]]])); W <- as.matrix(d[, isn, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE); W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  W[rowSums(W != 0) > 0, , drop = FALSE]
}
clock_read <- function(path) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  g <- trimws(as.character(d[[1]])); fc <- which(vapply(d, is.numeric, logical(1)))
  W <- as.matrix(d[, fc]); W[is.na(W)] <- 0
  ic <- grepl("intercept", g, ignore.case = TRUE)
  W <- rowsum(W[!ic, , drop = FALSE], g[!ic]); W[rowSums(W != 0) > 0, , drop = FALSE]
}
covmat <- function(d, batch = FALSE) {
  Z <- cbind(male = as.numeric(d$sex == "Male"), pmi = num(d$pmi), log_n = log(d$n_nuclei))
  if (batch && !all(is.na(d$batch))) {
    b <- as.character(d$batch)
    if (length(unique(b)) >= 2) { B <- model.matrix(~ factor(b))[, -1, drop = FALSE]
      colnames(B) <- paste0("batch", seq_len(ncol(B))); Z <- cbind(Z, B) }
  }
  Z
}
# Partial correlation of every column of Y with x, given covariates Z
partial_r <- function(Y, x, Z) {
  q <- qr(cbind(1, Z)); Yr <- qr.resid(q, Y); xr <- qr.resid(q, x)
  sy <- apply(Yr, 2, stats::sd); keep <- is.finite(sy) & sy > 0
  r <- rep(NA_real_, ncol(Y)); names(r) <- colnames(Y)
  r[keep] <- as.numeric(cor(Yr[, keep, drop = FALSE], xr))
  df <- nrow(Y) - q$rank - 1
  t <- r * sqrt(df / (1 - r^2)); p <- 2 * pt(-abs(t), df)
  list(r = r, p = p, Yr = Yr[, keep, drop = FALSE], xr = xr, n = nrow(Y), df = df)
}

th <- theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom", panel.spacing = unit(1.1, "lines"),
        plot.tag = element_text(face = "bold", size = 14))

# =============================================================================
cat("\n==== A. MAIN FIGURE: LING PREDICTED VS ACTUAL AGE + AGE WINDOWS ====\n")
pred <- read.csv(F$pred, stringsAsFactors = FALSE); a12 <- read.csv(F$a12, stringsAsFactors = FALSE)
pd <- pred[pred$included, ]
pd$group <- factor(ifelse(pd$dx == "Unaffected", "Unaffected", "Schizophrenia"), levels = c("Unaffected", "Schizophrenia"))
pd$cell_type <- factor(pd$cell_type, levels = CT)
lab <- a12[a12$group == "Unaffected", ]
lab$txt <- sprintf("Unaffected donors\nrho = %.2f, slope = %.2f per year\nn = %d", lab$rho, lab$slope, lab$n)
lab$cell_type <- factor(lab$cell_type, levels = CT)
pA <- ggplot(pd, aes(age, pred, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 1.2, alpha = 0.75) +
  geom_text(data = lab, aes(x = 22, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 0, vjust = 1.15, size = 2.6, lineheight = 0.95) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_x_continuous(breaks = c(30, 50, 70, 90)) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.30))) +
  scale_colour_manual(values = c(Unaffected = "#3B6FB6", Schizophrenia = "#E07B39")) +
  guides(colour = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +   # solid, larger legend keys
  labs(x = "Age at death (years)", y = "Predicted age (years)", colour = NULL) + th

W <- read.csv(F$win, stringsAsFactors = FALSE)
w <- W[(W$dataset == "Ling" & W$group == "Unaffected") | W$dataset == "ROSMAP", ]
w$mid <- w$start + 10 + ifelse(w$dataset == "ROSMAP", 0.8, 0)
MEAS <- c("Spearman rho", "Age slope\n(predicted years per year)", "Mean absolute\nerror (years)")
mk <- function(m, e, lo, hi) data.frame(w[, c("dataset", "cell_type", "mid", "n", "complete", "age_sd")],
                                        measure = m, est = w[[e]], lo = w[[lo]], hi = w[[hi]])
lw <- rbind(mk(MEAS[1], "rho", "rho_boot_lo", "rho_boot_hi"), mk(MEAS[2], "slope", "slope_boot_lo", "slope_boot_hi"),
            mk(MEAS[3], "mae", "mae_boot_lo", "mae_boot_hi"))
lw <- lw[!is.na(lw$est), ]
lw$dataset <- factor(ifelse(lw$dataset == "Ling", "Ling, unaffected", "ROSMAP, no pathologic AD"),
                     levels = c("Ling, unaffected", "ROSMAP, no pathologic AD"))
lw$coverage <- factor(ifelse(lw$complete, "Complete window", "Incomplete window (< 3 donors in a 5-year quarter)"),
                      levels = c("Complete window", "Incomplete window (< 3 donors in a 5-year quarter)"))
lw$measure <- factor(lw$measure, levels = MEAS); lw$cell_type <- factor(lw$cell_type, levels = CT)
y_lab <- min(lw$lo[lw$measure == MEAS[1]], na.rm = TRUE) - 0.25
refl  <- data.frame(measure = factor(c(MEAS[1], MEAS[2], MEAS[2]), levels = MEAS), y = c(0, 0, 1))
blank <- data.frame(measure = factor(MEAS[1], levels = MEAS), mid = 60, est = y_lab - 0.15)
nl <- lw[lw$measure == MEAS[1] & lw$dataset == "Ling, unaffected", ]; nl$txt <- sprintf("%d\n%.1f", nl$n, nl$age_sd)
pB <- ggplot(lw, aes(mid, est, colour = dataset)) +
  geom_blank(data = blank, aes(mid, est), inherit.aes = FALSE) +
  geom_hline(data = refl, aes(yintercept = y), linetype = 2, colour = "grey70") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5) +
  geom_point(aes(shape = coverage), size = 1.9, fill = "white") +
  geom_text(data = nl, aes(x = mid, y = y_lab, label = txt), size = 2, lineheight = 0.9,
            colour = "grey30", show.legend = FALSE) +
  facet_grid(measure ~ cell_type, scales = "free_y", switch = "y") +
  scale_colour_manual(values = c("Ling, unaffected" = "#3B6FB6", "ROSMAP, no pathologic AD" = "#7F7F7F")) +
  scale_shape_manual(values = c(16, 21)) +
  scale_x_continuous(breaks = seq(40, 100, 10)) +
  labs(x = "Window midpoint (years); 20-year windows in 5-year steps", y = NULL, colour = NULL, shape = NULL) +
  th + theme(strip.placement = "outside", legend.box = "horizontal")
fig <- pA / pB + plot_layout(heights = c(1, 2.6)) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUT, "26g_Figure_Ling_main.pdf"), fig, width = 12, height = 12)
ggsave(file.path(OUT, "26g_Figure_Ling_main.png"), fig, width = 12, height = 12, dpi = 300)
cat("  saved 26g_Figure_Ling_main (.pdf, .png)\n")
cat("  Legend notes for the manuscript: A, dashed line = identity; B, bars = 95% donor-bootstrap intervals;\n",
    "  numbers = Ling donors per window and their age SD; open circles = incomplete windows; dashed lines = 0 and 1.\n")

# =============================================================================
cat("\n==== B. 12f GENE COMPARISON WITHOUT CLOCK WEIGHTS (exploratory) ====\n")
gmap <- read.csv(F$gmap, stringsAsFactors = FALSE)
PT <- read.csv(F$pairs, stringsAsFactors = FALSE)

# Ling: partial correlation with age (unaffected donors, 12a covariates)
LG <- list()
for (ct in CT) {
  X <- readRDS(F[[paste0("prof_", ct)]])$mean_lognorm
  Wc <- read_clock(find_file(F$clk_or, CLF[[ct]]))
  g <- gmap[gmap$cell_type == ct & !is.na(gmap$ling_name), c("clock_gene", "ling_name")]
  g <- g[g$clock_gene %in% rownames(Wc) & g$ling_name %in% colnames(X), ]; g <- g[!duplicated(g$clock_gene), ]
  d <- pred[pred$cell_type == ct & pred$included & pred$dx == "Unaffected", ]
  Z <- covmat(d, batch = TRUE); ok <- complete.cases(Z)
  Y <- X[d$Donor[ok], g$ling_name, drop = FALSE]; colnames(Y) <- g$clock_gene
  LG[[ct]] <- partial_r(Y, d$age[ok], Z[ok, , drop = FALSE])
}

# ROSMAP: partial correlation with Braak stage (H2 covariates)
mr <- as.data.frame(readRDS(F$r_meta))
RM <- data.frame(donor = norm_id(mr$projid), tau = num(mr$braaksc), sex = fct(mr$msex), pmi = num(mr$pmi),
                 study = fct(mr$study), chemistry = fct(mr$chemistry),
                 age_num = num(sub("+", "", trimws(as.character(mr$age_death)), fixed = TRUE)), stringsAsFactors = FALSE)
RM <- RM[!duplicated(RM$donor), ]
ai <- readRDS(F$r_a_in); RG <- list()
for (ct in CT) {
  if (ct == "Astrocytes") {
    s <- ai$meta$celltype == "ALL"
    E <- ai$mean_lognorm[, ai$meta$group[s], drop = FALSE]; nc <- ai$meta$n_cells[s]; colnames(E) <- norm_id(ai$meta$donor[s])
  } else {
    x <- readRDS(file.path(F$r_o_in, paste0(ct, "_clock_input.rds")))
    E <- x$mean_lognorm; nc <- x$meta$n_cells[match(colnames(E), x$meta$donor)]; colnames(E) <- norm_id(colnames(E))
  }
  d <- merge(data.frame(donor = colnames(E), n_cells = nc, stringsAsFactors = FALSE), RM, by = "donor")
  d <- d[d$n_cells >= 50, ]; d$log_ncells <- log(d$n_cells)
  v <- c("tau", "age_num", "sex", "pmi", "study", "chemistry", "log_ncells")
  d <- droplevels(d[complete.cases(d[, v]), ])
  cv <- v[-1][vapply(v[-1], function(z) length(unique(d[[z]])) >= 2, logical(1))]
  Z <- model.matrix(reformulate(cv), d)[, -1, drop = FALSE]
  Wr <- clock_read(file.path(F$clk_id, CLF[[ct]])); gr <- intersect(rownames(Wr), rownames(E))
  o <- read.csv(find_file(F$clk_or, CLF[[ct]]), check.names = FALSE, stringsAsFactors = FALSE)
  nn <- read.csv(file.path(F$clk_id, CLF[[ct]]), check.names = FALSE, stringsAsFactors = FALSE)
  r2c <- setNames(trimws(o[[1]]), trimws(nn[[1]]))
  Y <- t(E[gr, d$donor, drop = FALSE]); colnames(Y) <- unname(r2c[gr])
  Y <- Y[, !duplicated(colnames(Y)) & !is.na(colnames(Y)), drop = FALSE]
  RG[[ct]] <- partial_r(Y, d$tau, Z)
}

# SEA-AD: partial correlation with Braak stage (T4 covariates)
PROF <- readRDS(F$prof15b); DN <- readRDS(F$map14)$donors
GMAP <- read.csv(F$map16a, stringsAsFactors = FALSE)
DN$age_group <- factor(ifelse(DN$age_90plus, "90+", ifelse(DN$age_num >= 85, "85-89",
                        ifelse(DN$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
SG <- list()
for (ct in CT) {
  k <- K[[ct]]; keep <- PROF$n_cells[, k] >= 50
  P <- PROF$profiles[[k]][keep, , drop = FALSE]
  d <- merge(data.frame(donor_id = rownames(P), n_nuclei = PROF$n_cells[keep, k], stringsAsFactors = FALSE), DN, by = "donor_id")
  d <- d[d$dataset == "SEA-AD", ]; d$log_n <- log(d$n_nuclei)
  d <- droplevels(d[complete.cases(d[, c("braak", "age_group", "sex", "pmi", "log_n")]), ])
  Z <- model.matrix(~ age_group + sex + pmi + log_n, d)[, -1, drop = FALSE]
  Wc <- clock_read(find_file(F$clk_or, CLF[[ct]]))
  tg <- GMAP$seaad_rowname[match(rownames(Wc), GMAP$clock_gene)]; f <- !is.na(tg) & tg %in% PROF$genes
  Y <- P[d$donor_id, tg[f], drop = FALSE]; colnames(Y) <- rownames(Wc)[f]
  SG[[ct]] <- partial_r(Y, d$braak, Z)
}

# Comparisons with permutation p values
rk <- function(v) rank(v, ties.method = "average")
RES <- list(); LEAD <- list(); ALLG <- list()
for (ct in CT) {
  L <- LG[[ct]]; lr <- L$r[!is.na(L$r)]
  # permutation null: residualized Ling age permuted across donors
  Yz <- scale(L$Yr); xperm <- replicate(NPERM, sample(L$xr)); xz <- scale(xperm)
  Rperm <- crossprod(Yz, xz) / (L$n - 1)                  # genes x permutations
  for (coh in c("ROSMAP", "SEA-AD")) {
    B <- if (coh == "ROSMAP") RG[[ct]] else SG[[ct]]; br <- B$r[!is.na(B$r)]
    g <- intersect(names(lr), names(br)); g <- intersect(g, rownames(Rperm))
    obs <- cor(rk(lr[g]), rk(br[g]))
    rb <- rk(br[g]); null <- apply(Rperm[g, , drop = FALSE], 2, function(z) cor(rk(z), rb))
    pp <- (1 + sum(abs(null) >= abs(obs))) / (NPERM + 1)
    wrho <- PT$spearman_rho[PT$cell_type == ct & PT$comparison == paste0("Ling age vs ", coh, " Braak")][1]
    RES[[length(RES) + 1]] <- data.frame(cell_type = ct, comparison = paste0("Ling age vs ", coh, " Braak"), genes = length(g),
      rho_unweighted = obs, perm_p = pp, null_sd = stats::sd(null), rho_weighted_12e = wrho, stringsAsFactors = FALSE)
    sh <- PT$top10_shared[PT$cell_type == ct & PT$comparison == paste0("Ling age vs ", coh, " Braak")][1]
    for (gn in trimws(strsplit(ifelse(is.na(sh), "", sh), ",")[[1]])) if (nchar(gn)) {
      LEAD[[length(LEAD) + 1]] <- data.frame(cell_type = ct, cohort = coh, gene = gn,
        ling_age_r = unname(L$r[gn]), ling_age_p = unname(L$p[gn]),
        braak_r = unname(B$r[gn]), braak_p = unname(B$p[gn]), stringsAsFactors = FALSE)
    }
  }
  rr <- RG[[ct]]$r; sr <- SG[[ct]]$r; g2 <- intersect(names(rr)[!is.na(rr)], names(sr)[!is.na(sr)])
  RES[[length(RES) + 1]] <- data.frame(cell_type = ct, comparison = "ROSMAP Braak vs SEA-AD Braak (context)",
    genes = length(g2), rho_unweighted = cor(rk(rr[g2]), rk(sr[g2])), perm_p = NA, null_sd = NA,
    rho_weighted_12e = PT$spearman_rho[PT$cell_type == ct & PT$comparison == "ROSMAP Braak vs SEA-AD Braak"][1],
    stringsAsFactors = FALSE)
  ug <- union(names(L$r), union(names(RG[[ct]]$r), names(SG[[ct]]$r)))
  ALLG[[ct]] <- data.frame(cell_type = ct, clock_gene = ug, ling_age_r = unname(L$r[ug]), ling_age_p = unname(L$p[ug]),
                           rosmap_braak_r = unname(RG[[ct]]$r[ug]), rosmap_braak_p = unname(RG[[ct]]$p[ug]),
                           seaad_braak_r = unname(SG[[ct]]$r[ug]), seaad_braak_p = unname(SG[[ct]]$p[ug]))
}
RES <- do.call(rbind, RES)
tst <- !is.na(RES$perm_p); RES$perm_p_BH <- NA; RES$perm_p_BH[tst] <- p.adjust(RES$perm_p[tst], "BH")
RES$agreement <- ifelse(tst, ifelse(RES$rho_unweighted > 0 & RES$perm_p_BH < 0.05, "YES", "no"), "")
cat(sprintf("  Donors: Ling unaffected %s | ROSMAP %s | SEA-AD %s (astrocytes, microglia, oligodendrocytes, OPCs)\n",
            paste(vapply(LG, function(z) as.numeric(z$n), numeric(1)), collapse = "/"),
            paste(vapply(RG, function(z) as.numeric(z$n), numeric(1)), collapse = "/"),
            paste(vapply(SG, function(z) as.numeric(z$n), numeric(1)), collapse = "/")))
for (i in seq_len(nrow(RES))) with(RES[i, ], cat(sprintf(
  "  %-17s %-40s %4d genes | unweighted rho %5.2f%s | weighted (12e) %5.2f%s\n",
  cell_type, comparison, genes, rho_unweighted,
  ifelse(is.na(perm_p), "", sprintf(" (permutation p %.3f, BH %.3f; null SD %.2f) agreement: %s", perm_p, perm_p_BH, null_sd, agreement)),
  rho_weighted_12e, "")))
cat("  Reading rule (12f): agreement if rho > 0 and BH p < 0.05. Exploratory; does not show which changes come first.\n")

LEAD <- do.call(rbind, LEAD)
if (!is.null(LEAD) && nrow(LEAD)) {
  LEAD$same_direction <- sign(LEAD$ling_age_r) == sign(LEAD$braak_r)
  cat("\n  Leading genes shared in 12e: each gene's own partial correlations (no weights):\n")
  for (i in seq_len(nrow(LEAD))) with(LEAD[i, ], cat(sprintf(
    "    %-17s %-7s %-12s Ling age r %5.2f (p %.2g) | Braak r %5.2f (p %.2g) | same direction: %s\n",
    cell_type, cohort, gene, ling_age_r, ling_age_p, braak_r, braak_p, ifelse(same_direction, "yes", "no"))))
}
write.csv(RES, file.path(OUT, "26g_12f_unweighted_comparison.csv"), row.names = FALSE)
write.csv(LEAD, file.path(OUT, "26g_12f_leading_genes.csv"), row.names = FALSE)
write.csv(do.call(rbind, ALLG), file.path(OUT, "26g_12f_gene_partial_correlations.csv"), row.names = FALSE)
cat("\nSaved to:", OUT, "\n")
