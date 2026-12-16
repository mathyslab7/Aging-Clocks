# =============================================================================
# 24_age_groups_and_r2.R            Plan section 11 (fixed 17 Nov 2026)
# =============================================================================
# Additional analyses (analysis plan section 11). Reads saved per-donor results only (no clock
# re-run). Under a minute.
#   11a  Age tracking in all donors, donors with pathologic AD, and donors
#        without: n, age distribution, Spearman rho, age slope; age x AD
#        interaction in all donors. Correlations pooled across cohorts.
#   11b  Age versus pathology in the same donors: R2 of predicted age with
#        age + pathology (i), age only (ii), pathology only (iii);
#        contributions and an r2redux::r2_diff test of (iii) vs (ii).
# HOW TO RUN: click Source. Paste everything from "==== 11a" down.
# =============================================================================

if (!requireNamespace("r2redux", quietly = TRUE)) install.packages("r2redux")
suppressPackageStartupMessages(library(r2redux))
options(width = 170)
if (exists("SHOWN_R2REDUX")) rm(SHOWN_R2REDUX)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
RO  <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
F <- list(r_meta = "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds",
          r_ast  = file.path(RO, "aging_clock_per_donor.csv"),
          r_oth  = file.path(RO, "other_celltypes", "other_celltype_per_donor.csv"),
          s_pred = file.path(SO, "16_clock_results", "16_donor_predictions.csv"),
          s_meta = file.path(SO, "14_library_to_donor", "donor_metadata_clean.csv"))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)
OUT <- file.path(SO, "24_age_groups_and_r2"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")

norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }

# ---- Data ----------------------------------------------------------------------------
mr <- as.data.frame(readRDS(F$r_meta))
rb <- data.frame(donor = norm_id(mr$projid), sex = fct(mr$msex), pmi = num(mr$pmi),
                 study = fct(mr$study), chemistry = fct(mr$chemistry), stringsAsFactors = FALSE)
rb <- rb[!duplicated(rb$donor), ]
a <- read.csv(F$r_ast, stringsAsFactors = FALSE); a <- a[a$clock == "bootstrap_5n" & a$celltype == "ALL", ]
a$cell <- "Astrocytes"
o <- read.csv(F$r_oth, stringsAsFactors = FALSE); o$cell <- o$celltype
keep <- c("cell", "donor", "n_cells", "pred", "age_num", "AD", "tau")
ros <- merge(rbind(a[, keep], o[, keep]), rb, by = "donor")
ros$donor <- norm_id(ros$donor)
ros$ad <- ifelse(ros$AD == "yes", 1, ifelse(ros$AD == "no", 0, NA))
ros$braak <- ros$tau; ros$log_n <- log(ros$n_cells)
ros$age_cor <- ros$age_num; ros$age_slope <- ros$age_num / 5; ros$age_adj <- ros$age_num

sp <- read.csv(F$s_pred, stringsAsFactors = FALSE); sp <- sp[sp$dataset == "SEA-AD", ]
sm <- read.csv(F$s_meta, stringsAsFactors = FALSE)
sea <- merge(sp, sm[, c("donor_id", "pmi", "age_90plus", "age_num")], by = "donor_id")
sea$cell <- sea$cell_type; sea$donor <- sea$donor_id
sea$age_group <- factor(ifelse(sea$age_90plus, "90+", ifelse(sea$age_num >= 85, "85-89",
                        ifelse(sea$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
sea$ad <- num(sea$path_AD); sea$braak <- num(sea$braak); sea$log_n <- log(sea$n_nuclei); sea$sex <- factor(sea$sex)
sea$age_cor <- sea$age_rank; sea$age_slope <- as.numeric(sea$age_group); sea$age_adj <- sea$age_group

COH <- list(
  ROSMAP = list(d = ros, covs = c("sex", "pmi", "study", "chemistry", "log_n"), slope_unit = "per 5 years"),
  `SEA-AD` = list(d = sea, covs = c("sex", "pmi", "log_n"), slope_unit = "per age band"))

usable <- function(d, v) v[vapply(v, function(x) length(unique(na.omit(d[[x]]))) >= 2, logical(1))]
coef_row <- function(f, term) {
  co <- coef(summary(f)); ci <- suppressMessages(confint(f))
  if (!term %in% rownames(co)) return(c(est = NA, lo = NA, hi = NA, p = NA))
  c(est = co[term, 1], lo = ci[term, 1], hi = ci[term, 2], p = co[term, 4])
}
age_desc <- function(d, cohort) {
  if (cohort == "ROSMAP") sprintf("median %.1f [IQR %.1f-%.1f], range %.0f-%.0f, %d aged 90+",
    median(d$age_num), quantile(d$age_num, .25), quantile(d$age_num, .75),
    min(d$age_num), max(d$age_num), sum(d$age_num >= 90))
  else paste(sprintf("%s: %d", levels(d$age_group), as.integer(table(d$age_group))), collapse = "; ")
}
fisher <- function(r, n) { z <- atanh(r); s <- 1 / sqrt(n - 3); c(lo = tanh(z - 1.96 * s), hi = tanh(z + 1.96 * s)) }

# ---- 11a: age tracking in three groups ---------------------------------------------------
GROUPS <- c(all = "All older donors", ad = "Pathologic AD", nonad = "No pathologic AD")
A <- list()
for (cn in names(COH)) {
  D <- COH[[cn]]$d; covs <- COH[[cn]]$covs
  for (cell in CELLS) for (g in names(GROUPS)) {
    d <- D[D$cell == cell & !is.na(D$ad), ]
    if (g == "ad") d <- d[d$ad == 1, ]
    if (g == "nonad") d <- d[d$ad == 0, ]
    d <- droplevels(d[complete.cases(d[, c("pred", "age_cor", "age_slope", covs)]), ])
    ct <- suppressWarnings(cor.test(d$pred, d$age_cor, method = "spearman", exact = FALSE))
    ci <- fisher(unname(ct$estimate), nrow(d))
    cv <- usable(d, covs)
    sl <- coef_row(lm(reformulate(c("age_slope", cv), "pred"), data = d), "age_slope")
    ix <- c(est = NA, lo = NA, hi = NA, p = NA)
    if (g == "all") ix <- coef_row(lm(reformulate(c("age_slope * ad", cv), "pred"), data = d), "age_slope:ad")
    A[[length(A) + 1]] <- data.frame(cohort = cn, cell_type = cell, group = GROUPS[[g]], n = nrow(d),
      age_distribution = age_desc(d, cn), rho = unname(ct$estimate), rho_lo = ci[["lo"]], rho_hi = ci[["hi"]],
      rho_p = ct$p.value, slope_unit = COH[[cn]]$slope_unit, slope = sl[["est"]], slope_lo = sl[["lo"]],
      slope_hi = sl[["hi"]], slope_p = sl[["p"]], interaction = ix[["est"]], int_lo = ix[["lo"]],
      int_hi = ix[["hi"]], int_p = ix[["p"]], stringsAsFactors = FALSE)
  }
}
A <- do.call(rbind, A)
A$int_p_bh <- NA_real_
for (cn in names(COH)) { i <- which(A$cohort == cn & A$group == GROUPS[["all"]]); A$int_p_bh[i] <- p.adjust(A$int_p[i], "BH") }
PA <- do.call(rbind, lapply(split(A, paste(A$cell_type, A$group)), function(x) {
  if (nrow(x) != 2) return(NULL)
  z <- atanh(x$rho); w <- x$n - 3; e <- sum(w * z) / sum(w); s <- sqrt(1 / sum(w))
  Q <- sum(w * (z - e)^2); I2 <- if (Q > 0) max(0, (Q - 1) / Q) else 0
  data.frame(cell_type = x$cell_type[1], group = x$group[1], n = sum(x$n), rho = tanh(e),
             lo = tanh(e - 1.96 * s), hi = tanh(e + 1.96 * s), p = 2 * pnorm(-abs(e / s)), I2_pct = 100 * I2)
}))
PA <- PA[order(match(PA$cell_type, CELLS), match(PA$group, GROUPS)), ]
write.csv(A, file.path(OUT, "24a_age_tracking_by_group.csv"), row.names = FALSE)
write.csv(PA, file.path(OUT, "24a_pooled_correlations.csv"), row.names = FALSE)

# ---- 11b: age versus pathology in the same donors -----------------------------------------
MEAS <- c(braak = "Braak stage", ad = "Pathologic AD")
B <- list()
for (cn in names(COH)) {
  D <- COH[[cn]]$d; covs <- COH[[cn]]$covs
  for (cell in CELLS) for (m in names(MEAS)) {
    d <- droplevels(D[D$cell == cell & complete.cases(D[, c("pred", "age_adj", m, covs)]), ])
    cv <- usable(d, covs)
    r2 <- function(terms) summary(lm(reformulate(terms, "pred"), data = d))$r.squared
    R_i <- r2(c("age_adj", m, cv)); R_ii <- r2(c("age_adj", cv)); R_iii <- r2(c(m, cv))
    y_adj <- as.numeric(scale(resid(lm(reformulate(cv, "pred"), data = d))))
    X_age <- if (is.factor(d$age_adj)) model.matrix(~ age_adj, d)[, -1, drop = FALSE] else matrix(d$age_adj, ncol = 1)
    X_age <- X_age[, apply(X_age, 2, function(v) length(unique(v)) > 1), drop = FALSE]
    dat <- data.frame(y_adj, as.numeric(scale(d[[m]])), scale(X_age))
    names(dat) <- paste0("V", seq_len(ncol(dat)))
    rr <- r2_diff(dat, v1 = 1, v2 = seq(2, ncol(dat) - 1), nv = nrow(dat))
    g <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(unlist(x))[1]
    p_nn <- g(rr$p$nonnested); if (is.na(p_nn)) p_nn <- g(rr$r2_based_p)   # documented as the same value
    # Deviation (17 Nov 2026): r2_diff() handles at most two predictor columns per model, so it
    # returns nothing for SEA-AD's three age-group columns. Package-documented alternative for
    # shared covariates: compare fitted values of model (iii) with those of model (ii).
    # R2(y ~ fitted(iii)) = R2(iii), so the tested difference is exactly R2(iii) - R2(ii).
    fit_ii  <- lm(reformulate(c("age_adj", cv), "pred"), data = d)
    fit_iii <- lm(reformulate(c(m, cv), "pred"), data = d)
    rm2 <- r2_diff(data.frame(V1 = d$pred, V2 = fitted(fit_iii), V3 = fitted(fit_ii)),
                   v1 = 1, v2 = 2, nv = nrow(d))
    B[[length(B) + 1]] <- data.frame(cohort = cn, cell_type = cell, measure = MEAS[[m]], n = nrow(d),
      age_columns = ncol(X_age), R2_i = R_i, R2_ii = R_ii, R2_iii = R_iii,
      contrib_pathology = R_i - R_ii, contrib_age = R_i - R_iii, difference = R_iii - R_ii,
      r2redux_R2_pathology = g(rr$rsq1), r2redux_R2_age = g(rr$rsq2), r2redux_diff = g(rr$mean_diff),
      r2redux_lo = g(rr$lower_diff), r2redux_hi = g(rr$upper_diff), r2redux_p = p_nn,
      merged_R2_iii = g(rm2$rsq1), merged_R2_ii = g(rm2$rsq2), merged_diff = g(rm2$mean_diff),
      merged_lo = g(rm2$lower_diff), merged_hi = g(rm2$upper_diff), merged_p = g(rm2$p$nonnested),
      stringsAsFactors = FALSE)
  }
}
B <- do.call(rbind, B)
B$p_bh <- NA_real_; B$merged_p_bh <- NA_real_
for (cn in names(COH)) {
  i <- which(B$cohort == cn)
  if (any(!is.na(B$r2redux_p[i]))) B$p_bh[i] <- p.adjust(B$r2redux_p[i], "BH")
  B$merged_p_bh[i] <- p.adjust(B$merged_p[i], "BH")
}
read_rule <- function(d, p) ifelse(is.na(p), NA, ifelse(p < 0.05 & d > 0, "pathology explains more",
                                   ifelse(p < 0.05 & d < 0, "age explains more", "no clear difference")))
B$reading <- read_rule(B$r2redux_diff, B$p_bh)
B$merged_reading <- read_rule(B$merged_diff, B$merged_p_bh)
write.csv(B, file.path(OUT, "24b_age_vs_pathology_r2.csv"), row.names = FALSE)

# ---- Summary ------------------------------------------------------------------------------
f2 <- function(e, lo, hi) sprintf("%6.2f [%6.2f, %6.2f]", e, lo, hi)
cat("\n==== 11a. AGE TRACKING BY GROUP ====\n")
cat("rho: Spearman, predicted vs chronological age. Slope: years of predicted age per 5 years (ROSMAP) or per age band (SEA-AD), adjusted for covariates.\n")
for (cn in names(COH)) {
  cat("\n", cn, "\n", sep = "")
  x <- A[A$cohort == cn, ]
  print(data.frame(cell = x$cell_type, group = x$group, n = x$n, rho = f2(x$rho, x$rho_lo, x$rho_hi),
                   slope = f2(x$slope, x$slope_lo, x$slope_hi), slope_p = signif(x$slope_p, 2)), row.names = FALSE)
  y <- x[x$group == GROUPS[["all"]], ]
  cat("Age x pathologic AD interaction (slope in AD minus non-AD):\n")
  print(data.frame(cell = y$cell_type, interaction = f2(y$interaction, y$int_lo, y$int_hi),
                   p = signif(y$int_p, 2), p_BH = signif(y$int_p_bh, 2)), row.names = FALSE)
  cat("Age distribution (all older donors):\n")
  for (cell in CELLS) cat(sprintf("  %-17s %s\n", cell, y$age_distribution[y$cell_type == cell]))
}
cat("\nPooled correlations (fixed effect, Fisher's z):\n")
print(data.frame(cell = PA$cell_type, group = PA$group, n = PA$n, rho = f2(PA$rho, PA$lo, PA$hi),
                 p = signif(PA$p, 2), I2_pct = round(PA$I2_pct)), row.names = FALSE)

cat("\n==== 11b. AGE VERSUS PATHOLOGY, SAME DONORS ====\n")
cat("Contributions = increase in R2 when the term is added to the other + covariates; difference = R2(iii) - R2(ii).\n")
cat("Test A (both cohorts): r2redux on fitted values of models (iii) vs (ii), i.e. R2(iii) - R2(ii) directly.\n")
cat("Test B (pre-specified; ROSMAP only, not possible with SEA-AD age groups): covariate-adjusted predicted age ~ pathology vs ~ age.\n")
for (cn in names(COH)) {
  cat("\n", cn, "\n", sep = "")
  x <- B[B$cohort == cn, ]
  print(data.frame(cell = x$cell_type, measure = x$measure, n = x$n,
                   R2_full = round(x$R2_i, 3), from_pathology = round(x$contrib_pathology, 3),
                   from_age = round(x$contrib_age, 3), difference = round(x$difference, 3),
                   testA = sprintf("%6.3f [%6.3f, %6.3f]", x$merged_diff, x$merged_lo, x$merged_hi),
                   A_p = signif(x$merged_p, 2), A_p_BH = signif(x$merged_p_bh, 2), A_reading = x$merged_reading),
        row.names = FALSE)
  if (any(!is.na(x$r2redux_p))) {
    cat("Test B (pre-specified):\n")
    print(data.frame(cell = x$cell_type, measure = x$measure,
                     testB = sprintf("%6.3f [%6.3f, %6.3f]", x$r2redux_diff, x$r2redux_lo, x$r2redux_hi),
                     B_p = signif(x$r2redux_p, 2), B_p_BH = signif(x$p_bh, 2), B_reading = x$reading), row.names = FALSE)
  }
}
cat("\nSaved to:", OUT, "\n")
