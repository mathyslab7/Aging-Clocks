# =============================================================================
# 26e_ling_genes_and_figures.R     Plan section 12e, and the Ling figures
# =============================================================================
# Reads saved outputs only (26b, 26c, 26d, and the saved ROSMAP and SEA-AD
# inputs). About 3-5 minutes.
#
#   A. 12e  For each clock (all four track age in Ling, 26d), split the Ling
#           full-range age slope (unaffected donors, 12a covariates) into
#           per-gene contributions: mean clock weight x the gene's age slope.
#           Same split of the Braak-stage effect in ROSMAP (H2 model) and
#           SEA-AD (T4 model), now for all four clocks. Checks: contributions
#           must sum to the saved slopes (12a, H2, T4).
#   B. 12e  Comparison across genes measured in both datasets: Spearman rho of
#           contributions, overlap of the ten leading genes, share of one
#           effect carried by the other's ten leading genes, FKBP5.
#           Descriptive (plan: agreement would show the same weighted genes
#           carry both associations, not which changes come first).
#   C. Figures: Ling predicted vs actual age; age windows (rho, slope, MAE)
#      with bootstrap intervals, donor counts, age SDs, incomplete windows
#      marked, and ROSMAP; gene contributions, Ling age vs pathology.
#
# HOW TO RUN: click Source. Paste everything from "==== A." down.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
options(width = 170)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
OUT <- file.path(SO, "26_ling")
ROS <- "F:/scentropy/ROSMAP"
RO  <- file.path(ROS, "outputs", "aging_clock_id_matched")
CT  <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
K   <- c(Astrocytes = "Ast", Microglia = "Mic", Oligodendrocytes = "Oli", OPCs = "Opc")
CLF <- c(Astrocytes = "Supplementary_Data_5n.csv", Microglia = "Supplementary_Data_5o.csv",
         Oligodendrocytes = "Supplementary_Data_5m.csv", OPCs = "Supplementary_Data_5p.csv")
F <- list(pred    = file.path(OUT, "26d_predictions.csv"),
          a12     = file.path(OUT, "26d_12a_full_range.csv"),
          win     = file.path(OUT, "26d_12b_windows.csv"),
          gmap    = file.path(OUT, "26b_ling_clock_gene_map.csv"),
          map16a  = file.path(SO, "16a_clock_gene_map", "16a_clock_gene_map.csv"),
          prof15b = file.path(SO, "15b_donor_profiles_relabeled", "15b_donor_profiles.rds"),
          map14   = file.path(SO, "14_library_to_donor", "14_library_to_donor.rds"),
          res16   = file.path(SO, "16_clock_results", "16_results_table.csv"),
          clk_or  = file.path(ROS, "aging_clock"),
          clk_id  = file.path(ROS, "aging_clock_id_matched"),
          r_meta  = file.path(ROS, "Astrocyte_donor_metadata.rds"),
          r_a_in  = file.path(RO, "clock_input_mean_lognorm.rds"),
          r_o_in  = file.path(RO, "other_celltypes", "inputs"),
          r_a_res = file.path(RO, "aging_clock_results.csv"),
          r_o_res = file.path(RO, "other_celltypes", "other_celltype_results.csv"))
for (ct in CT) F[[paste0("prof_", ct)]] <- file.path(OUT, sprintf("26c_profiles_%s.rds", ct))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)

# ---- Helpers -----------------------------------------------------------------
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }
find_file <- function(dir, f) {
  h <- list.files(dir, pattern = paste0("^", gsub(".", "\\.", f, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop(f, " not found in ", dir); h[1]
}
read_clock <- function(path) {                 # as in 26d (Ling predictions)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  isn <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!isn)[1]]])); W <- as.matrix(d[, isn, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  list(b0 = b0, W = W[rowSums(W != 0) > 0, , drop = FALSE])
}
clock_read <- function(path) {                 # as in the audit (ROSMAP and SEA-AD)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  g <- trimws(as.character(d[[1]])); fc <- which(vapply(d, is.numeric, logical(1)))
  W <- as.matrix(d[, fc]); W[is.na(W)] <- 0
  ic <- grepl("intercept", g, ignore.case = TRUE)
  W <- rowsum(W[!ic, , drop = FALSE], g[!ic]); W[rowSums(W != 0) > 0, , drop = FALSE]
}
covmat <- function(d, batch = FALSE) {         # as in 26d
  Z <- cbind(male = as.numeric(d$sex == "Male"), pmi = num(d$pmi), log_n = log(d$n_nuclei))
  if (batch && !all(is.na(d$batch))) {
    b <- as.character(d$batch)
    if (length(unique(b)) >= 2) { B <- model.matrix(~ factor(b))[, -1, drop = FALSE]
      colnames(B) <- paste0("batch", seq_len(ncol(B))); Z <- cbind(Z, B) }
  }
  Z
}
collapse <- function(v) { v <- v[!is.na(names(v))]; tapply(v, names(v), sum) }

# =============================================================================
cat("\n==== A. GENE CONTRIBUTIONS ====\n")
pred <- read.csv(F$pred, stringsAsFactors = FALSE)
a12  <- read.csv(F$a12, stringsAsFactors = FALSE)
gmap <- read.csv(F$gmap, stringsAsFactors = FALSE)
LING <- list(); ROSC <- list(); SEAC <- list(); CHK <- list()

# Ling: full-range age slope, unaffected donors, 12a covariates
for (ct in CT) {
  X <- readRDS(F[[paste0("prof_", ct)]])$mean_lognorm
  cl <- read_clock(find_file(F$clk_or, CLF[[ct]]))
  g <- gmap[gmap$cell_type == ct & !is.na(gmap$ling_name), c("clock_gene", "ling_name")]
  g <- g[g$clock_gene %in% rownames(cl$W) & g$ling_name %in% colnames(X), ]; g <- g[!duplicated(g$clock_gene), ]
  wbar <- rowMeans(cl$W[g$clock_gene, , drop = FALSE])
  d <- pred[pred$cell_type == ct & pred$included & pred$dx == "Unaffected", ]
  M <- cbind(intercept = 1, age = d$age, covmat(d, batch = TRUE)); ok <- complete.cases(M)
  Y <- X[d$Donor[ok], g$ling_name, drop = FALSE]
  B <- qr.coef(qr(M[ok, , drop = FALSE]), Y)
  LING[[ct]] <- setNames(wbar * B["age", ], g$clock_gene)
  CHK[[length(CHK) + 1]] <- data.frame(dataset = "Ling", cell_type = ct, effect = "age slope (12a)",
    sum_of_genes = sum(LING[[ct]]), saved = a12$slope[a12$cell_type == ct & a12$group == "Unaffected"][1])
}

# ROSMAP: Braak-stage effect, H2 model (as in the audit, check R3)
mr <- as.data.frame(readRDS(F$r_meta))
RM <- data.frame(donor = norm_id(mr$projid), tau = num(mr$braaksc), sex = fct(mr$msex), pmi = num(mr$pmi),
                 study = fct(mr$study), chemistry = fct(mr$chemistry),
                 age_num = num(sub("+", "", trimws(as.character(mr$age_death)), fixed = TRUE)), stringsAsFactors = FALSE)
RM <- RM[!duplicated(RM$donor), ]
ra <- read.csv(F$r_a_res, stringsAsFactors = FALSE)
ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL" & ra$set == "all_donors" & ra$model == "H2_gap_vs_braak", ]
ro <- read.csv(F$r_o_res, stringsAsFactors = FALSE); ro <- ro[ro$set == "all_donors" & ro$model == "H2_gap_vs_braak", ]
ai <- readRDS(F$r_a_in)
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
  Xm <- model.matrix(reformulate(c("tau", cv)), d)
  W <- clock_read(file.path(F$clk_id, CLF[[ct]])); wr <- rowMeans(W); wr <- wr[wr != 0]
  gr <- intersect(names(wr), rownames(E))
  sl <- solve(crossprod(Xm), crossprod(Xm, t(E[gr, d$donor, drop = FALSE])))["tau", ]
  o <- read.csv(find_file(F$clk_or, CLF[[ct]]), check.names = FALSE, stringsAsFactors = FALSE)
  n <- read.csv(file.path(F$clk_id, CLF[[ct]]), check.names = FALSE, stringsAsFactors = FALSE)
  r2c <- setNames(trimws(o[[1]]), trimws(n[[1]]))                     # ROSMAP name -> clock name
  ROSC[[ct]] <- setNames(wr[gr] * sl, unname(r2c[gr]))
  saved <- if (ct == "Astrocytes") ra$beta[1] else ro$beta[ro$celltype == ct][1]
  CHK[[length(CHK) + 1]] <- data.frame(dataset = "ROSMAP", cell_type = ct, effect = "Braak stage (H2)",
    sum_of_genes = sum(ROSC[[ct]]), saved = saved)
}

# SEA-AD: Braak-stage effect, T4 model (as in the audit, check S7)
PROF <- readRDS(F$prof15b); DN <- readRDS(F$map14)$donors
GMAP <- read.csv(F$map16a, stringsAsFactors = FALSE); R16 <- read.csv(F$res16, stringsAsFactors = FALSE)
DN$age_group <- factor(ifelse(DN$age_90plus, "90+", ifelse(DN$age_num >= 85, "85-89",
                        ifelse(DN$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
for (ct in CT) {
  k <- K[[ct]]; keep <- PROF$n_cells[, k] >= 50
  P <- PROF$profiles[[k]][keep, , drop = FALSE]
  d <- merge(data.frame(donor_id = rownames(P), n_nuclei = PROF$n_cells[keep, k], stringsAsFactors = FALSE), DN, by = "donor_id")
  d <- d[d$dataset == "SEA-AD", ]; d$log_n <- log(d$n_nuclei)
  d <- droplevels(d[complete.cases(d[, c("braak", "age_group", "sex", "pmi", "log_n")]), ])
  Xm <- model.matrix(~ braak + age_group + sex + pmi + log_n, d)
  W <- clock_read(find_file(F$clk_or, CLF[[ct]]))
  tg <- GMAP$seaad_rowname[match(rownames(W), GMAP$clock_gene)]; f <- !is.na(tg) & tg %in% PROF$genes
  w <- rowMeans(W[f, , drop = FALSE])
  sl <- solve(crossprod(Xm), crossprod(Xm, P[d$donor_id, tg[f], drop = FALSE]))["braak", ]
  SEAC[[ct]] <- setNames(w * sl, rownames(W)[f])
  CHK[[length(CHK) + 1]] <- data.frame(dataset = "SEA-AD", cell_type = ct, effect = "Braak stage (T4)",
    sum_of_genes = sum(SEAC[[ct]]), saved = R16$estimate[R16$cell_type == ct & R16$test == "T4"][1])
}
CHK <- do.call(rbind, CHK); CHK$difference <- CHK$sum_of_genes - CHK$saved
CHK$result <- ifelse(abs(CHK$difference) < 1e-6, "PASS", "FAIL")
cat("  Contributions sum to the saved effect (difference must be < 1e-6):\n")
print(CHK, row.names = FALSE, digits = 6)
write.csv(CHK, file.path(OUT, "26e_sum_checks.csv"), row.names = FALSE)

# =============================================================================
cat("\n==== B. GENES CARRYING THE AGE SLOPE (LING) VS THE BRAAK EFFECT (ROSMAP, SEA-AD) ====\n")
cat("Descriptive (plan 12e). Genes matched by the clock's gene names (Ensembl 98, via Ensembl IDs).\n")
top_n <- function(v, n = 10) names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
half <- function(v) which(cumsum(sort(v / sum(v), decreasing = TRUE)) >= 0.5)[1]
GENES <- list(); PAIRS <- list()
for (ct in CT) {
  L <- collapse(LING[[ct]]); R <- collapse(ROSC[[ct]]); S <- collapse(SEAC[[ct]])
  ug <- union(names(L), union(names(R), names(S)))
  tab <- data.frame(cell_type = ct, clock_gene = ug, ling_age = as.numeric(L[ug]), rosmap_braak = as.numeric(R[ug]),
                    seaad_braak = as.numeric(S[ug]), stringsAsFactors = FALSE)
  tab$ling_share <- tab$ling_age / sum(L); tab$rosmap_share <- tab$rosmap_braak / sum(R)
  tab$seaad_share <- tab$seaad_braak / sum(S)
  tab$ling_rank <- match(tab$clock_gene, names(sort(L, decreasing = TRUE)))
  tab$rosmap_rank <- match(tab$clock_gene, names(sort(R, decreasing = TRUE)))
  tab$seaad_rank <- match(tab$clock_gene, names(sort(S, decreasing = TRUE)))
  GENES[[ct]] <- tab
  sets <- list(`Ling age` = L, `ROSMAP Braak` = R, `SEA-AD Braak` = S)
  cat(sprintf("\n  %s: genes for half of each effect: Ling age %d of %d | ROSMAP Braak %d of %d | SEA-AD Braak %d of %d\n",
              ct, half(L), length(L), half(R), length(R), half(S), length(S)))
  for (pr in list(c("Ling age", "ROSMAP Braak"), c("Ling age", "SEA-AD Braak"), c("ROSMAP Braak", "SEA-AD Braak"))) {
    a <- sets[[pr[1]]]; b <- sets[[pr[2]]]; g <- intersect(names(a), names(b))
    rs <- suppressWarnings(cor.test(a[g], b[g], method = "spearman", exact = FALSE))
    ta <- top_n(a[g]); tb <- top_n(b[g]); ov <- intersect(ta, tb)
    PAIRS[[length(PAIRS) + 1]] <- data.frame(cell_type = ct, comparison = paste(pr, collapse = " vs "), genes = length(g),
      spearman_rho = unname(rs$estimate), spearman_p = rs$p.value, top10_overlap = length(ov),
      top10_shared = paste(ov, collapse = ", "),
      share_of_2nd_from_1st_top10 = sum(b[intersect(ta, names(b))]) / sum(b),
      share_of_1st_from_2nd_top10 = sum(a[intersect(tb, names(a))]) / sum(a), stringsAsFactors = FALSE)
    with(PAIRS[[length(PAIRS)]], cat(sprintf(
      "    %-28s %4d genes | rho %5.2f | top-10 overlap %d%s | %s's top 10 carry %3.0f%% of %s; reverse %3.0f%%\n",
      comparison, genes, spearman_rho, top10_overlap, ifelse(nchar(top10_shared) > 0, paste0(" (", top10_shared, ")"), ""),
      pr[1], 100 * share_of_2nd_from_1st_top10, pr[2], 100 * share_of_1st_from_2nd_top10)))
  }
  tl <- tab[order(tab$ling_rank), ][1:10, ]
  cat("    Ling age slope, ten leading genes (share %; rank in ROSMAP / SEA-AD Braak):\n      ",
      paste(sprintf("%s %.1f%% (%s/%s)", tl$clock_gene, 100 * tl$ling_share,
                    ifelse(is.na(tl$rosmap_rank), "-", tl$rosmap_rank), ifelse(is.na(tl$seaad_rank), "-", tl$seaad_rank)),
            collapse = "; "), "\n")
  fk <- tab[tab$clock_gene == "FKBP5", ]
  if (nrow(fk)) cat(sprintf("    FKBP5: Ling age rank %s (%.1f%%) | ROSMAP Braak rank %s (%.1f%%) | SEA-AD Braak rank %s (%.1f%%)\n",
    fk$ling_rank, 100 * fk$ling_share, fk$rosmap_rank, 100 * fk$rosmap_share, fk$seaad_rank, 100 * fk$seaad_share))
}
GT <- do.call(rbind, GENES); PT <- do.call(rbind, PAIRS)
write.csv(GT, file.path(OUT, "26e_gene_contributions.csv"), row.names = FALSE)
write.csv(PT, file.path(OUT, "26e_gene_comparisons.csv"), row.names = FALSE)

# =============================================================================
cat("\n==== C. FIGURES ====\n")
th <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom")
save_both <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("  saved", name, "\n")
}

# Predicted vs actual age
pd <- pred[pred$included, ]
pd$group <- factor(ifelse(pd$dx == "Unaffected", "Unaffected", "Schizophrenia"), levels = c("Unaffected", "Schizophrenia"))
pd$cell_type <- factor(pd$cell_type, levels = CT)
lab <- a12[a12$group == "Unaffected", ]
lab$txt <- sprintf("Unaffected: rho = %.2f\nslope = %.2f per year\nn = %d", lab$rho, lab$slope, lab$n)
lab$cell_type <- factor(lab$cell_type, levels = CT)
f1 <- ggplot(pd, aes(age, pred, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 1.3, alpha = 0.75) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.1, size = 2.8) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_colour_manual(values = c(Unaffected = "#3B6FB6", Schizophrenia = "#E07B39")) +
  labs(title = "Ling et al. 2024: clock-predicted vs. actual age across adulthood",
       subtitle = "Dashed line: predicted = actual. Donors with >= 50 nuclei of the cell type.",
       x = "Age at death (years)", y = "Predicted age (years)", colour = NULL) + th
save_both(f1, "26e_figure_ling_predicted_vs_actual", 11, 3.9)

# Windows
W <- read.csv(F$win, stringsAsFactors = FALSE)
w <- W[(W$dataset == "Ling" & W$group == "Unaffected") | W$dataset == "ROSMAP", ]
w$mid <- w$start + 10 + ifelse(w$dataset == "ROSMAP", 0.8, 0)
MEAS <- c("Spearman rho", "Age slope (predicted years per year)", "Mean absolute error (years)")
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
refl <- data.frame(measure = factor(c(MEAS[1], MEAS[2], MEAS[2]), levels = MEAS), y = c(0, 0, 1))
nl <- lw[lw$measure == MEAS[1] & lw$dataset == "Ling, unaffected", ]
nl$txt <- sprintf("%d\n%.1f", nl$n, nl$age_sd)
f2 <- ggplot(lw, aes(mid, est, colour = dataset)) +
  geom_hline(data = refl, aes(yintercept = y), linetype = 2, colour = "grey70") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5) +
  geom_point(aes(shape = coverage), size = 2, fill = "white") +
  geom_text(data = nl, aes(x = mid, y = -Inf, label = txt), vjust = -0.2, size = 2.1, colour = "grey30", show.legend = FALSE) +
  facet_grid(measure ~ cell_type, scales = "free_y", switch = "y") +
  scale_colour_manual(values = c("Ling, unaffected" = "#3B6FB6", "ROSMAP, no pathologic AD" = "#7F7F7F")) +
  scale_shape_manual(values = c(16, 21)) +
  scale_x_continuous(breaks = seq(40, 100, 10)) +
  labs(title = "Age tracking in 20-year windows (5-year steps)",
       subtitle = "Points at window midpoints; bars: 95% donor-bootstrap intervals. Numbers: Ling donors in the window and their age SD (years).",
       x = "Window midpoint (years)", y = NULL, colour = NULL, shape = NULL) +
  th + theme(strip.placement = "outside", legend.box = "vertical")
save_both(f2, "26e_figure_age_windows", 12, 8)

# Gene contributions: Ling age vs pathology
g2 <- rbind(data.frame(GT[, c("cell_type", "clock_gene")], x = 100 * GT$rosmap_share, y = 100 * GT$ling_share, cmp = "ROSMAP, Braak stage"),
            data.frame(GT[, c("cell_type", "clock_gene")], x = 100 * GT$seaad_share, y = 100 * GT$ling_share, cmp = "SEA-AD, Braak stage"))
g2 <- g2[!is.na(g2$x) & !is.na(g2$y), ]
g2$lab <- ""
for (ct in CT) for (cm in unique(g2$cmp)) {
  i <- which(g2$cell_type == ct & g2$cmp == cm)
  pick <- i[unique(c(order(-g2$y[i])[1:4], order(-g2$x[i])[1:4]))]
  g2$lab[pick] <- g2$clock_gene[pick]
}
g2$cell_type <- factor(g2$cell_type, levels = CT)
rl <- PT[PT$comparison != "ROSMAP Braak vs SEA-AD Braak", ]
rl$cmp <- ifelse(grepl("ROSMAP", rl$comparison), "ROSMAP, Braak stage", "SEA-AD, Braak stage")
rl$txt <- sprintf("rho = %.2f (%d genes)\ntop-10 shared: %d", rl$spearman_rho, rl$genes, rl$top10_overlap)
rl$cell_type <- factor(rl$cell_type, levels = CT)
hl <- g2[g2$lab != "", ]
f3 <- ggplot(g2, aes(x, y)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(colour = "grey60", alpha = 0.5, size = 0.8) +
  geom_point(data = hl, colour = "#C0392B", size = 1.5) +
  (if (has_repel) ggrepel::geom_text_repel(data = hl, aes(label = lab), size = 2.4, max.overlaps = 30, min.segment.length = 0)
   else geom_text(data = hl, aes(label = lab), size = 2.4, vjust = -0.7, check_overlap = TRUE)) +
  geom_text(data = rl, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.05, vjust = 1.1, size = 2.5) +
  facet_grid(cmp ~ cell_type, scales = "free") +
  labs(title = "Genes carrying the age slope in Ling vs. the Braak-stage effect in ROSMAP and SEA-AD",
       subtitle = "Each gene's share of the effect: mean clock weight x the gene's slope. Descriptive.",
       x = "Share of the Braak-stage effect (%)", y = "Share of the Ling age slope (%)") + th
save_both(f3, "26e_figure_gene_contributions", 12, 6.5)
cat("\nSaved to:", OUT, "\n")
