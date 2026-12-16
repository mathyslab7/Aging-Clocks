# =============================================================================
# 19d_rosmap_before_after.R
# =============================================================================
# Before/after table for the ROSMAP re-run with Ensembl-ID gene matching.
#   - Every primary test (CHECK 0, H1-H4) for all five clocks: published
#     (name-matched) vs re-run (ID-matched), estimate [95% CI] and p.
#   - Per clock: how closely re-run predictions agree with the published ones
#     (the r the pre-set rule was about), mean shift, and age tracking in
#     controls (Spearman rho) before and after.
# Reads saved files only; a few seconds.
# HOW TO RUN: click Source. Paste everything from "==== PREDICTIONS" down.
# =============================================================================

OLD <- "F:/scentropy/ROSMAP/outputs/aging_clock"              # published, name-matched
NEW <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"   # re-run, ID-matched
OUT <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 170)

MODELS <- c(C0 = "C0_predicted_age_vs_real_age_controls", H1 = "H1_gap_AD_vs_control",
            H2 = "H2_gap_vs_braak", H3 = "H3_cognition_vs_gap",
            H4 = "H4_cognition_vs_gap_plus_tau_amyloid")
CELLS <- c("Astrocytes", "Astrocytes (5b)", "Microglia", "Oligodendrocytes", "OPCs")
for (d in c(OLD, NEW)) for (f in c("aging_clock_results.csv", "aging_clock_per_donor.csv",
                                   "other_celltypes/other_celltype_results.csv",
                                   "other_celltypes/other_celltype_per_donor.csv"))
  if (!file.exists(file.path(d, f))) stop("Missing: ", file.path(d, f))

astro_name <- function(clock) ifelse(grepl("5n", clock), "Astrocytes", "Astrocytes (5b)")
get_res <- function(dir) {
  a <- read.csv(file.path(dir, "aging_clock_results.csv"), stringsAsFactors = FALSE)
  a <- a[a$celltype == "ALL" & a$set == "all_donors" & a$model %in% MODELS, ]
  a$cell <- astro_name(a$clock)
  o <- read.csv(file.path(dir, "other_celltypes", "other_celltype_results.csv"), stringsAsFactors = FALSE)
  o <- o[o$set == "all_donors" & o$model %in% MODELS, ]
  o$cell <- o$celltype
  cols <- c("cell", "model", "beta", "ci_low", "ci_high", "p", "n")
  rbind(a[, cols], o[, cols])
}
get_don <- function(dir) {
  a <- read.csv(file.path(dir, "aging_clock_per_donor.csv"), stringsAsFactors = FALSE)
  a <- a[a$celltype == "ALL", ]
  a$cell <- astro_name(a$clock)
  o <- read.csv(file.path(dir, "other_celltypes", "other_celltype_per_donor.csv"), stringsAsFactors = FALSE)
  o$cell <- o$celltype
  cols <- c("cell", "donor", "pred", "age_num", "AD")
  rbind(a[, cols], o[, cols])
}

# ---- Predictions: published vs re-run -------------------------------------------
do <- get_don(OLD); dn <- get_don(NEW)
pred_tab <- do.call(rbind, lapply(CELLS, function(cn) {
  a <- do[do$cell == cn, ]; b <- dn[dn$cell == cn, ]
  k <- merge(a, b, by = "donor", suffixes = c("_old", "_new"))
  rho <- function(x) {
    x <- x[x$AD %in% "no" & !is.na(x$age_num), ]
    suppressWarnings(cor(x$pred, x$age_num, method = "spearman"))
  }
  data.frame(clock = cn, donors_matched = nrow(k),
             r_published_vs_rerun = round(cor(k$pred_old, k$pred_new), 4),
             mean_shift_years = round(mean(k$pred_new - k$pred_old), 2),
             rho_controls_published = round(rho(a), 3), rho_controls_rerun = round(rho(b), 3),
             stringsAsFactors = FALSE)
}))

# ---- Tests: published vs re-run -------------------------------------------------
ro <- get_res(OLD); rn <- get_res(NEW)
m <- merge(ro, rn, by = c("cell", "model"), suffixes = c("_old", "_new"), all = TRUE)
m$test <- names(MODELS)[match(m$model, MODELS)]
m <- m[order(match(m$cell, CELLS), m$test), ]
fmt <- function(b, lo, hi, p) ifelse(is.na(b), "", sprintf("%7.3f [%7.3f, %7.3f]  p=%-8.2g", b, lo, hi, p))
show_tab <- data.frame(clock = m$cell, test = m$test,
                       published = fmt(m$beta_old, m$ci_low_old, m$ci_high_old, m$p_old),
                       rerun = fmt(m$beta_new, m$ci_low_new, m$ci_high_new, m$p_new),
                       n_old = m$n_old, n_new = m$n_new, stringsAsFactors = FALSE)
write.csv(m, file.path(OUT, "19d_rosmap_tests_before_after.csv"), row.names = FALSE)
write.csv(pred_tab, file.path(OUT, "19d_rosmap_predictions_before_after.csv"), row.names = FALSE)

cat("\n==== PREDICTIONS: published (name-matched) vs re-run (ID-matched) ====\n")
print(pred_tab, row.names = FALSE)
cat("(Pre-set rule: ROSMAP stands only if r >= 0.999 for every clock; otherwise re-run.)\n")
cat("\n==== TESTS (all donors) ====\n")
cat("C0: predicted age per 5 years of real age, controls | H1: age gap, AD vs control (years)\n")
cat("H2: age gap per Braak stage (years) | H3/H4: cognition slope per SD age gap (H4 + tau, amyloid)\n\n")
print(show_tab, row.names = FALSE)
cat("\nSaved to:", OUT, "\n")
