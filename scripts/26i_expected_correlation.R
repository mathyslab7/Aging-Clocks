# =============================================================================
# 26i_expected_correlation.R   Expected age correlation within the late-life range
# =============================================================================
# Fills the Methods highlights (per-clock validation r, target age SD) and gives
# the values for Supplementary Table S11. Under a minute; reads saved files only.
#
# STEP 1. Type each clock's external-validation Pearson r below. Source:
#   Muralidharan et al. 2025, Supplementary Data 11 (summary of the external
#   cohorts; use the Frohlich et al. cohort, donors aged 26-84, and the
#   cell-type-specific BOOTSTRAPPED PSEUDOBULK clocks). The paper's text gives
#   their range as 0.56-0.78 across all cell types. Per-clock predictions are
#   in Supplementary Data 9m-r if 11 is not in your download.
# STEP 2. Click Source. Paste the output.
# =============================================================================

# Donor-level validation r from Supplementary Data 11n, 11o, 11m, 11p (Frohlich cohort, 33 donors;
# each donor's predictions averaged over bootstrap samples and the 5 folds). Computed 8 Dec 2026.
VAL_R <- c(Astrocytes = 0.7237, Microglia = 0.6294, Oligodendrocytes = 0.6033, OPCs = 0.7815)
# Optional: if the four CSVs are copied to the workstation, recompute VAL_R from them instead.
SD11 <- "F:/scentropy/ROSMAP/aging_clock/Supplementary_Data_11"   # put 11m, 11n, 11o, 11p here
F11  <- c(Astrocytes = "Supplementary_Data_11n.csv", Microglia = "Supplementary_Data_11o.csv",
          Oligodendrocytes = "Supplementary_Data_11m.csv", OPCs = "Supplementary_Data_11p.csv")
if (all(file.exists(file.path(SD11, F11)))) {
  cat("Recomputing validation r from Supplementary Data 11 (donor-level means):\n")
  for (ct in names(F11)) {
    v <- read.csv(file.path(SD11, F11[[ct]]))
    dd <- aggregate(cbind(age, predicted_age) ~ donor_id, data = v, FUN = mean)
    r_new <- cor(dd$age, dd$predicted_age)
    cat(sprintf("  %-17s r = %.4f (typed value %.4f) | %d donors, age SD %.2f\n", ct, r_new, VAL_R[[ct]], nrow(dd), stats::sd(dd$age)))
    VAL_R[[ct]] <- r_new
  }
} else cat("Using the typed validation r (Supplementary Data 11 CSVs not found in", SD11, ")\n")
SD_V  <- c(12.55, 12, 15, 18) # 12.55 = actual age SD of those 33 donors; 12, 15, 18 = sensitivity

RO <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
a <- read.csv(file.path(RO, "aging_clock_per_donor.csv"), stringsAsFactors = FALSE)
a <- a[a$clock == "bootstrap_5n" & a$celltype == "ALL", ]; a$cell <- "Astrocytes"
o <- read.csv(file.path(RO, "other_celltypes", "other_celltype_per_donor.csv"), stringsAsFactors = FALSE)
o$cell <- o$celltype
r <- rbind(a[, c("cell", "age_num", "AD", "n_cells")], o[, c("cell", "age_num", "AD", "n_cells")])
r$age_num <- suppressWarnings(as.numeric(sub("+", "", as.character(r$age_num), fixed = TRUE)))
r <- r[r$AD %in% "no" & !is.na(r$age_num) & r$n_cells >= 50, ]
exp_r <- function(rv, sdv, sdt) { k <- sdv * sqrt(1 / rv^2 - 1); 1 / sqrt(1 + (k / sdt)^2) }

cat("\n==== TARGET AGE SD: ROSMAP donors without pathologic AD (exact ages) ====\n")
SD_T <- tapply(r$age_num, r$cell, stats::sd)[names(VAL_R)]; N_T <- table(r$cell)[names(VAL_R)]
for (ct in names(VAL_R)) cat(sprintf("  %-17s n = %3d, age SD = %.2f years\n", ct, N_T[[ct]], SD_T[[ct]]))

cat("\n==== CHECK: script 07 values (r = 0.56 and 0.78, astrocyte SD) ====\n")
rng <- range(outer(c(0.56, 0.78), c(12, 15, 18), function(rv, sdv) exp_r(rv, sdv, SD_T[["Astrocytes"]])))
cat(sprintf("  Expected range: %.2f to %.2f (the manuscript states about 0.24-0.57)\n", rng[1], rng[2]))

cat("\n==== PER CLOCK ====\n")
if (all(is.na(VAL_R))) {
  cat("  Type the four validation correlations into VAL_R (Step 1), then Source again.\n")
} else {
  out <- do.call(rbind, lapply(names(VAL_R), function(ct) {
    e <- exp_r(VAL_R[[ct]], SD_V, SD_T[[ct]])
    data.frame(cell_type = ct, validation_r = VAL_R[[ct]], target_SD = round(SD_T[[ct]], 2),
               SDv12.55_actual = round(e[1], 3), SDv12 = round(e[2], 2), SDv15 = round(e[3], 2), SDv18 = round(e[4], 2))
  }))
  print(out, row.names = FALSE)
  cat(sprintf("  Across clocks and assumptions: %.2f to %.2f\n", min(out[, 4:7], na.rm = TRUE), max(out[, 4:7], na.rm = TRUE)))
  write.csv(out, "F:/SEA_AD_Aging_Clock/outputs/26_ling/26i_expected_correlation.csv", row.names = FALSE)
}
