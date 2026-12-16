# =============================================================================
# 17_pooled_estimates.R          (replaces 17_checks_pooled_sensitivity.R)
# =============================================================================
# Combines ROSMAP (re-run with Ensembl-ID gene matching) and SEA-AD.
# Reads saved results only. Re-runs nothing. Under a minute.
#
#   1. Pooled estimates (plan test T9), per cell type:
#        - age tracking in donors without pathologic AD (Spearman rho)
#        - age gap with pathologic AD (years)
#        - age gap per Braak stage (years)
#      Fixed-effect, inverse-variance pooling, with I-squared.
#   2. Astrocyte clock: each gene's share of the Braak effect in both cohorts,
#      genes matched by Ensembl ID (plan test T8; figure panel E).
#
# Not repeated here, because the ROSMAP re-run does not change them:
#   - oligodendrocyte training-donor check (all four clocks passed)
#   - SEA-AD sensitivity analyses (saved in 17_checks_pooled_sensitivity/)
#
# HOW TO RUN: click Source. Paste everything from "==== 1." down.
# =============================================================================

options(width = 160)

SEA <- "F:/SEA_AD_Aging_Clock/outputs"
ROS <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"     # ROSMAP re-run (9 Nov)
OUT <- file.path(SEA, "17_pooled_rerun")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

FILES <- list(
  sea_gate    = file.path(SEA, "16_clock_results", "16_gate.csv"),
  sea_results = file.path(SEA, "16_clock_results", "16_results_table.csv"),
  sea_genes   = file.path(SEA, "16_clock_results", "16_T8_astrocyte_gene_contributions.csv"),
  gene_map    = file.path(SEA, "16a_clock_gene_map", "16a_clock_gene_map.csv"),
  ros_renamed = file.path(SEA, "19_rosmap_gene_matching", "19c_rosmap_genes_that_change.csv"),
  ros_ast_res = file.path(ROS, "aging_clock_results.csv"),
  ros_ast_don = file.path(ROS, "aging_clock_per_donor.csv"),
  ros_oth_res = file.path(ROS, "other_celltypes", "other_celltype_results.csv"),
  ros_oth_don = file.path(ROS, "other_celltypes", "other_celltype_per_donor.csv"),
  ros_genes   = file.path(ROS, "gene_breakdown", "clock_gene_contributions.csv"))
OLD_POOLED <- file.path(SEA, "17_checks_pooled_sensitivity", "17_pooled_T9.csv")  # earlier, published ROSMAP
for (nm in names(FILES)) if (!file.exists(FILES[[nm]])) stop("Missing file: ", FILES[[nm]])

CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
WORKING_CLOCK_LOW <- 0.24       # lowest age-tracking rho expected for a working clock

# ---- Read ---------------------------------------------------------------------------
gate   <- read.csv(FILES$sea_gate, stringsAsFactors = FALSE)
tested <- intersect(CELLS, gate$cell_type[gate$gate != "FAIL"])
sea    <- read.csv(FILES$sea_results, stringsAsFactors = FALSE)

cols_r <- c("cell", "model", "beta", "se", "ci_low", "ci_high", "p", "n")
ra <- read.csv(FILES$ros_ast_res, stringsAsFactors = FALSE)
ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL" & ra$set == "all_donors", ]
ra$cell <- "Astrocytes"
ro <- read.csv(FILES$ros_oth_res, stringsAsFactors = FALSE)
ro <- ro[ro$set == "all_donors", ]
ro$cell <- ro$celltype
ROSR <- rbind(ra[, cols_r], ro[, cols_r])

cols_d <- c("cell", "donor", "pred", "age_num", "AD")
da <- read.csv(FILES$ros_ast_don, stringsAsFactors = FALSE)
da <- da[da$clock == "bootstrap_5n" & da$celltype == "ALL", ]
da$cell <- "Astrocytes"
dd <- read.csv(FILES$ros_oth_don, stringsAsFactors = FALSE)
dd$cell <- dd$celltype
ROSD <- rbind(da[, cols_d], dd[, cols_d])

# ---- 1. Pooled estimates --------------------------------------------------------------
fe <- function(b, se) {                         # fixed-effect, inverse-variance
  w <- 1 / se^2; est <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  Q <- sum(w * (b - est)^2); I2 <- if (Q > 0) max(0, (Q - (length(b) - 1)) / Q) else 0
  c(est = est, ci_low = est - 1.96 * s, ci_high = est + 1.96 * s,
    p = 2 * pnorm(-abs(est / s)), I2 = I2)
}
three_rows <- function(cell, test, est, lo, hi, p, n, I2)
  data.frame(cell_type = cell, test = test, cohort = c("ROSMAP", "SEA-AD", "Pooled"),
             est = est, ci_low = lo, ci_high = hi, p = p, n = n, I2 = c(NA, NA, I2),
             stringsAsFactors = FALSE)

pool <- list()
for (cell in tested) {
  # Age tracking: Spearman rho in donors without pathologic AD, pooled on Fisher's z
  x <- ROSD[ROSD$cell == cell & ROSD$AD %in% "no" & !is.na(ROSD$age_num) & !is.na(ROSD$pred), ]
  x <- x[!duplicated(x$donor), ]
  ctR <- suppressWarnings(cor.test(x$pred, x$age_num, method = "spearman", exact = FALSE))
  s1 <- sea[sea$cell_type == cell & sea$test == "T1", ]
  rho <- c(unname(ctR$estimate), s1$estimate); n <- c(nrow(x), s1$n)
  z <- atanh(rho); se <- 1 / sqrt(n - 3); pz <- fe(z, se)
  pool[[length(pool) + 1]] <- three_rows(cell, "Age tracking (rho)",
    c(rho, tanh(pz[["est"]])), c(tanh(z - 1.96 * se), tanh(pz[["ci_low"]])),
    c(tanh(z + 1.96 * se), tanh(pz[["ci_high"]])), c(ctR$p.value, s1$p, pz[["p"]]),
    c(n, sum(n)), pz[["I2"]])
  # Pathologic AD and Braak stage
  for (tt in list(c("H1_gap_AD_vs_control", "T3", "Pathologic AD (years)"),
                  c("H2_gap_vs_braak", "T4", "Per Braak stage (years)"))) {
    r <- ROSR[ROSR$cell == cell & ROSR$model == tt[1], ][1, ]
    s <- sea[sea$cell_type == cell & sea$test == tt[2], ][1, ]
    if (is.na(r$beta) || is.na(s$estimate)) { cat("  missing", tt[3], "for", cell, "\n"); next }
    pz <- fe(c(r$beta, s$estimate), c(r$se, s$se))
    pool[[length(pool) + 1]] <- three_rows(cell, tt[3],
      c(r$beta, s$estimate, pz[["est"]]), c(r$ci_low, s$ci_low, pz[["ci_low"]]),
      c(r$ci_high, s$ci_high, pz[["ci_high"]]), c(r$p, s$p, pz[["p"]]),
      c(r$n, s$n, r$n + s$n), pz[["I2"]])
  }
}
pool_tab <- do.call(rbind, pool)
write.csv(pool_tab, file.path(OUT, "17_pooled_T9.csv"), row.names = FALSE)

cat("\n==== 1. POOLED ROSMAP (re-run, ID-matched) + SEA-AD ====\n")
cat("Cell types:", paste(tested, collapse = ", "), "\n\n")
print(data.frame(cell = pool_tab$cell_type, test = pool_tab$test, cohort = pool_tab$cohort,
                 est = round(pool_tab$est, 2),
                 ci = sprintf("[%.2f, %.2f]", pool_tab$ci_low, pool_tab$ci_high),
                 p = signif(pool_tab$p, 2), n = pool_tab$n, I2 = round(pool_tab$I2, 2)),
      row.names = FALSE)
cat("\nAge tracking, pooled (a working clock should reach at least", WORKING_CLOCK_LOW, "):\n")
pt <- pool_tab[pool_tab$test == "Age tracking (rho)" & pool_tab$cohort == "Pooled", ]
for (i in seq_len(nrow(pt))) cat(sprintf("  %-17s rho %5.2f [%5.2f, %5.2f]  %s\n",
  pt$cell_type[i], pt$est[i], pt$ci_low[i], pt$ci_high[i],
  if (pt$ci_high[i] < WORKING_CLOCK_LOW) "-> whole CI below the working-clock range"
  else "-> CI reaches the working-clock range"))

if (file.exists(OLD_POOLED)) {
  old <- read.csv(OLD_POOLED, stringsAsFactors = FALSE)
  old <- old[old$cohort == "Pooled", ]
  new <- pool_tab[pool_tab$cohort == "Pooled", ]
  cmp <- merge(old[, c("cell_type", "test", "est", "p")], new[, c("cell_type", "test", "est", "p")],
               by = c("cell_type", "test"), suffixes = c("_before", "_after"))
  cat("\nPooled estimates before (published ROSMAP) vs after (ROSMAP re-run):\n")
  print(data.frame(cell = cmp$cell_type, test = cmp$test,
                   before = sprintf("%5.2f (p=%.2g)", cmp$est_before, cmp$p_before),
                   after  = sprintf("%5.2f (p=%.2g)", cmp$est_after, cmp$p_after)), row.names = FALSE)
}

# ---- 2. Astrocyte gene contributions, both cohorts, matched by Ensembl ID -------------
gmap <- read.csv(FILES$gene_map, stringsAsFactors = FALSE)        # clock_gene, ensembl_id, seaad_rowname
ren  <- read.csv(FILES$ros_renamed, stringsAsFactors = FALSE)
ren  <- ren[ren$clock == "Astrocytes" & !is.na(ren$rosmap_gene), ]

s8 <- read.csv(FILES$sea_genes, stringsAsFactors = FALSE)          # gene = SEA-AD name
s8$clock_gene <- gmap$clock_gene[match(s8$gene, gmap$seaad_rowname)]
s8$clock_gene[is.na(s8$clock_gene)] <- s8$gene[is.na(s8$clock_gene)]
r8 <- read.csv(FILES$ros_genes, stringsAsFactors = FALSE)          # gene = ROSMAP name
k  <- match(r8$gene, ren$rosmap_gene)
r8$clock_gene <- ifelse(is.na(k), r8$gene, ren$clock_gene[k])

m8 <- merge(data.frame(gene = s8$clock_gene, seaad_name = s8$gene,
                       seaad_share = s8$contribution / sum(s8$contribution, na.rm = TRUE)),
            data.frame(gene = r8$clock_gene, rosmap_name = r8$gene,
                       rosmap_share = r8$braak_contribution / sum(r8$braak_contribution, na.rm = TRUE)),
            by = "gene", all = TRUE)
m8 <- m8[!duplicated(m8$gene), ]
m8$ensembl_id <- gmap$ensembl_id[match(m8$gene, gmap$clock_gene)]
write.csv(m8, file.path(OUT, "17_T8_contributions_both_cohorts.csv"), row.names = FALSE)

cat("\n==== 2. ASTROCYTE CLOCK: GENES CARRYING THE BRAAK SIGNAL ====\n")
cat("Names: clock (Ensembl 98) | as named in ROSMAP | as named in SEA-AD\n")
top_show <- function(col, label) {
  t <- m8[order(-m8[[col]]), ][1:10, ]
  cat("\nTop 10 in", label, ":\n")
  print(data.frame(rank = 1:10, clock_name = t$gene, rosmap_name = t$rosmap_name,
                   seaad_name = t$seaad_name, ensembl_id = t$ensembl_id,
                   rosmap_pct = round(100 * t$rosmap_share, 1), seaad_pct = round(100 * t$seaad_share, 1)),
        row.names = FALSE)
  t$gene
}
top_r <- top_show("rosmap_share", "ROSMAP")
top_s <- top_show("seaad_share", "SEA-AD")
both <- m8[!is.na(m8$seaad_share) & !is.na(m8$rosmap_share), ]
rs <- suppressWarnings(cor.test(both$seaad_share, both$rosmap_share, method = "spearman", exact = FALSE))
rank_of <- function(g, col) match(g, m8$gene[order(-m8[[col]])])
cat("\nIn both top 10s:", paste(intersect(top_r, top_s), collapse = ", "), "\n")
cat(sprintf("FKBP5: ROSMAP rank %d (%.1f%%) | SEA-AD rank %d (%.1f%%)\n",
            rank_of("FKBP5", "rosmap_share"), 100 * m8$rosmap_share[m8$gene == "FKBP5"],
            rank_of("FKBP5", "seaad_share"), 100 * m8$seaad_share[m8$gene == "FKBP5"]))
cat(sprintf("Share of the SEA-AD effect from ROSMAP's top 10: %.0f%%\n",
            100 * sum(m8$seaad_share[m8$gene %in% top_r], na.rm = TRUE)))
cat(sprintf("Genes in both cohorts: %d | Spearman rho %.2f (p %.2g) | Pearson r %.2f\n",
            nrow(both), rs$estimate, rs$p.value, cor(both$seaad_share, both$rosmap_share)))
cat("\nSaved to:", OUT, "\n")
