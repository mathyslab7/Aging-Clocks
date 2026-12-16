# =============================================================================
# 27_supplementary_tables_S1-S12.R   Supplementary workbook matching the manuscript
# =============================================================================
# Builds Supplementary_Tables_S1-S12.xlsx from saved outputs. Nothing is
# recomputed. The old S1-S8 workbook is read, not changed. Under a minute.
#
#   S1  SEA-AD pre-specified tests                 old S1 (unchanged)
#   S2  Gene matching and training-donor checks    16_gate + 26b + 26h (identifier matching only)
#   S3  Sensitivity analyses                       old S4 + single-cell astrocyte clock rows (ROSMAP re-run)
#   S4  Co-pathology adjustment                    old S5
#   S5  Astrocyte gene contributions               old S6
#   S6  Pooled estimates                           old S7
#   S7  Age tracking by group                      script 24 (24a files)
#   S8  Age vs pathology, same donors              script 24 (24b files)
#   S9  Co-pathology exclusion                     script 25
#   S10 Expected-correlation calculation           26i
#   S11 Adult cohort (Ling)                        26d files
#   S12 Gene contributions, with/without weights   26e + 26g files
# Dropped: old S3 (name vs ID matching) and old S8 (audit).
#
# HOW TO RUN: click Source. Paste the printed summary.
# =============================================================================

if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
suppressPackageStartupMessages(library(openxlsx))
SO  <- "F:/SEA_AD_Aging_Clock/outputs"
OLD <- file.path(SO, "23_tables", "Supplementary_Tables_S1-S8.xlsx")
OUT <- file.path(SO, "27_tables"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NEW <- file.path(OUT, "Supplementary_Tables_S1-S12.xlsx")
L   <- file.path(SO, "26_ling")
if (!file.exists(OLD)) stop("Missing: ", OLD)

wb <- loadWorkbook(OLD)
old_sheets <- names(wb)
cat("Sheets in the old workbook:", paste(old_sheets, collapse = ", "), "\n")
bold <- createStyle(textDecoration = "bold")
log <- list()
note <- function(sheet, what, src) log[[length(log) + 1]] <<- data.frame(sheet = sheet, block = what, source = src)

# Write several titled tables, one under another, on one sheet
put_blocks <- function(sheet, blocks) {
  if (sheet %in% names(wb)) removeWorksheet(wb, sheet)
  addWorksheet(wb, sheet)
  r <- 1
  for (b in blocks) {
    writeData(wb, sheet, b$title, startRow = r, startCol = 1); addStyle(wb, sheet, bold, rows = r, cols = 1)
    r <- r + 1
    if (is.null(b$df)) {
      writeData(wb, sheet, paste("Not found:", b$src), startRow = r); r <- r + 2
      note(sheet, b$title, paste("MISSING", b$src)); next
    }
    writeData(wb, sheet, b$df, startRow = r, headerStyle = bold)
    note(sheet, b$title, b$src)
    r <- r + nrow(b$df) + 3
  }
}
rd <- function(p) if (length(p) == 1 && file.exists(p)) read.csv(p, check.names = FALSE, stringsAsFactors = FALSE) else NULL
blk <- function(title, path) list(title = title, df = rd(path), src = if (length(path)) path else "(no file)")
first_match <- function(dir, pattern) { f <- list.files(dir, pattern = pattern, full.names = TRUE); if (length(f)) f[1] else character(0) }

# ---- Remove dropped sheets, rename kept ones -------------------------------------
for (s in c("S3_ROSMAP_before_after", "S8_audit", "README")) if (s %in% names(wb)) removeWorksheet(wb, s)
ren <- c(S4_sensitivity = "S3_sensitivity", S5_copathology = "S4_copathology",
         S6_astrocyte_genes = "S5_astrocyte_genes", S7_pooled = "S6_pooled")
for (o in names(ren)) if (o %in% names(wb)) renameWorksheet(wb, o, ren[[o]])
note("S1_SEAAD_tests", "kept from old S1", OLD)
for (o in names(ren)) note(ren[[o]], paste("kept from old", sub("_.*", "", o)), OLD)

# ---- S2: identifier matching and training-donor checks ---------------------------
put_blocks("S2_gene_matching", list(
  blk("S2a. SEA-AD: clock genes found by Ensembl identifier and share of clock weight missing (gate).",
      file.path(SO, "16_clock_results", "16_gate.csv")),
  blk("S2b. Adult cohort (Ling et al.): clock genes matched by Ensembl identifier and share of clock weight covered.",
      file.path(L, "26b_ling_gene_coverage.csv")),
  blk("S2c. Clock authors' training donors: our predictions vs chronological age (check A), and predictions with all clock genes vs with only the genes available in ROSMAP, SEA-AD and the adult cohort (check B), in years.",
      file.path(L, "26h_training_donor_checks.csv"))))

# ---- S3: append the single-cell astrocyte clock rows (ROSMAP, identifier matching)
f19 <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched/aging_clock_results.csv"   # ROSMAP re-run (ID-matched)
M5 <- c(C0 = "C0_predicted_age_vs_real_age_controls", H1 = "H1_gap_AD_vs_control", H2 = "H2_gap_vs_braak",
        H3 = "H3_cognition_vs_gap", H4 = "H4_cognition_vs_gap_plus_tau_amyloid")
if ("S3_sensitivity" %in% names(wb) && file.exists(f19)) {
  x <- read.csv(f19, check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[!grepl("5n", x$clock) & x$celltype == "ALL" & x$set == "all_donors" & x$model %in% M5, ]
  x <- data.frame(cell = "Astrocytes (5b)", model = x$model, test = names(M5)[match(x$model, M5)],
                  beta = x$beta, ci_low = x$ci_low, ci_high = x$ci_high, p = x$p, n = x$n)
  x <- x[order(x$test), ]
  start <- nrow(read.xlsx(wb, "S3_sensitivity", colNames = FALSE, skipEmptyRows = FALSE)) + 3
  writeData(wb, "S3_sensitivity", "S3c. ROSMAP: the clock authors' single-cell astrocyte clock (Supplementary Data 5b), identifier-matched, primary tests.",
            startRow = start); addStyle(wb, "S3_sensitivity", bold, rows = start, cols = 1)
  writeData(wb, "S3_sensitivity", x, startRow = start + 1, headerStyle = bold)
  note("S3_sensitivity", "S3c single-cell astrocyte clock rows added", f19)
} else note("S3_sensitivity", "S3c single-cell astrocyte clock rows", paste("MISSING", f19))

# ---- S7, S8: script 24 -------------------------------------------------------------
D24 <- file.path(SO, "24_age_groups_and_r2")
put_blocks("S7_age_tracking_by_group", list(
  blk("S7a. Age tracking by group in each cohort: Spearman rho, covariate-adjusted age slope and age x pathologic AD interaction.",
      first_match(D24, "^24a_age_tracking_by_group\\.csv$")),
  blk("S7b. Pooled correlations by group (fixed effect, Fisher's z), with I2.",
      first_match(D24, "^24a_pooled_correlations\\.csv$"))))
f24b <- list.files(D24, pattern = "^24b.*\\.csv$", full.names = TRUE)
S8T <- c("24b_age_vs_pathology_r2" = "Age versus pathology in the same donors: R2 of models with (i) age and pathology, (ii) age, (iii) pathology (same covariates); contributions of pathology [R2(i)-R2(ii)] and age [R2(i)-R2(iii)]; r2redux test (ROSMAP) and fitted-value test (both cohorts), with Benjamini-Hochberg correction.")
put_blocks("S8_age_vs_pathology", if (length(f24b)) lapply(seq_along(f24b), function(i) {
  key <- sub("\\.csv$", "", basename(f24b[i]))
  blk(sprintf("S8%s. %s", if (length(f24b) > 1) letters[i] else "", if (key %in% names(S8T)) S8T[[key]] else key), f24b[i]) }) else
  list(blk("S8. Age versus pathology in the same donors.", character(0))))

# ---- S9: script 25 -------------------------------------------------------------------
put_blocks("S9_copathology_exclusion", list(
  blk("S9. Pathology associations in the main sample (main), refitted on donors with co-pathology data (Model 0), adjusted (Model 1) and after excluding donors with neocortical Lewy body disease or TDP-43/LATE-NC stage 2-3 (ex; ex2 also excludes ROSMAP donors with missing information), by cohort and pooled.",
      file.path(SO, "25_copathology_exclusion", "25_copathology_before_adjusted_excluded.csv"))))

# ---- S10: expected correlation -------------------------------------------------------
put_blocks("S10_expected_correlation", list(
  blk("S10. Expected age correlation within the late-life age range: per-clock external-validation r (Frohlich et al. cohort, 33 donors, age SD 12.55 years), ROSMAP target age SD, and the expected correlation for the actual and assumed validation age SDs.",
      file.path(L, "26i_expected_correlation.csv"))))

# ---- S11: adult cohort ---------------------------------------------------------------
put_blocks("S11_adult_cohort", list(
  blk("S11a. Full adult range (unaffected and schizophrenia donors).", file.path(L, "26d_12a_full_range.csv")),
  blk("S11b. 20-year age windows: donor counts per 5-year quarter, coverage, batch composition, estimates and bootstrap intervals (Ling and ROSMAP).", file.path(L, "26d_12b_windows.csv")),
  blk("S11c. Windows complete in both Ling and ROSMAP.", file.path(L, "26d_12b_ling_vs_rosmap.csv")),
  blk("S11d. Two-segment model: change in age slope after 70.", file.path(L, "26d_12b_two_segment.csv")),
  blk("S11e. Donors aged 70 and over: Ling, ROSMAP and SEA-AD.", file.path(L, "26d_12b_age70.csv")),
  blk("S11f. Batch composition over the full range.", file.path(L, "26d_12b_batch_composition.csv")),
  blk("S11g. Combined cohort with diagnosis and age x diagnosis.", file.path(L, "26d_12c_combined.csv")),
  blk("S11h. Sensitivity: leave one batch out and leave one donor out.", file.path(L, "26d_12d_sensitivity.csv"))))

# ---- S12: gene contributions -----------------------------------------------------------
put_blocks("S12_gene_contributions", list(
  blk("S12a. Per-gene contributions (mean clock weight x slope) to the Ling age slope and the ROSMAP and SEA-AD Braak-stage associations, all four clocks.", file.path(L, "26e_gene_contributions.csv")),
  blk("S12b. Comparisons of contributions across genes (weighted).", file.path(L, "26e_gene_comparisons.csv")),
  blk("S12c. Comparisons without clock weights: partial correlations with age (Ling) and Braak stage, Spearman rho and permutation p values (exploratory).", file.path(L, "26g_12f_unweighted_comparison.csv")),
  blk("S12d. Leading genes shared in S12b: each gene's own partial correlations.", file.path(L, "26g_12f_leading_genes.csv")),
  blk("S12e. All genes: partial correlations with age (Ling) and Braak stage (ROSMAP, SEA-AD).", file.path(L, "26g_12f_gene_partial_correlations.csv"))))

# ---- README and sheet order --------------------------------------------------------------
desc <- c(S1_SEAAD_tests = "S1. All SEA-AD pre-specified tests, with permutation p values and leave-one-donor-out ranges.",
  S2_gene_matching = "S2. Clock-gene matching in each cohort: genes and weight matched by identifier, and the training-donor checks.",
  S3_sensitivity = "S3. Sensitivity analyses in SEA-AD, ROSMAP results without the 12 donors with outlier libraries, and the single-cell astrocyte clock in ROSMAP.",
  S4_copathology = "S4. Co-pathology adjustment (Models 0, 1 and 2) by cohort, and co-pathology terms.",
  S5_astrocyte_genes = "S5. Astrocyte clock gene contributions in both cohorts.",
  S6_pooled = "S6. Pooled ROSMAP and SEA-AD estimates.",
  S7_age_tracking_by_group = "S7. Age tracking in all older donors, donors with pathologic AD and donors without, with age x pathologic AD interactions.",
  S8_age_vs_pathology = "S8. Age versus pathology in the same donors: R2 contributions and tests.",
  S9_copathology_exclusion = "S9. Co-pathology exclusion by cohort and pooled.",
  S10_expected_correlation = "S10. Expected-correlation calculation: inputs and sensitivity to the assumed validation age spread.",
  S11_adult_cohort = "S11. Adult cohort: full-range results, age windows with quarter counts and batch composition, two-segment model, schizophrenia and combined analyses, sensitivity analyses.",
  S12_gene_contributions = "S12. Adult cohort and late-life cohorts: gene contributions to the age slope and the Braak-stage association for all four clocks, with and without clock weights.")
addWorksheet(wb, "README")
writeData(wb, "README", "Supplementary Tables S1-S12. Built by script 27 from saved outputs; values as saved (full precision).", startRow = 1)
addStyle(wb, "README", bold, rows = 1, cols = 1)
writeData(wb, "README", data.frame(sheet = names(desc), contents = unname(desc)), startRow = 3, headerStyle = bold)
writeData(wb, "README", paste("Note on S1: the 'call' column uses the Benjamini-Hochberg-adjusted p value (p_BH) where one is given (T3-T6),",
  "and the unadjusted p value otherwise; the manuscript reports unadjusted p values with adjusted values where stated."),
  startRow = 3 + length(desc) + 2)
setColWidths(wb, "README", cols = 1:2, widths = c(28, 140))
# ---- Harmonize the kept sheets with the manuscript -------------------------------------
# Only the changed cells are rewritten, so numbers keep their type.
fix_cells <- function(sheet, fun) {
  g <- read.xlsx(wb, sheet, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  n <- 0
  for (j in seq_len(ncol(g))) for (i in seq_len(nrow(g))) {
    v <- g[i, j]; if (is.na(v) || !is.character(v)) next
    nv <- fun(v); if (!identical(nv, v)) { writeData(wb, sheet, nv, startRow = i, startCol = j); n <- n + 1 }
  }
  cat(sprintf("  %-26s %d cells updated\n", sheet, n))
}
cat("\nHarmonizing kept sheets:\n")
fix_cells("S3_sensitivity", function(v) sub("^S4([ab])\\. ", "S3\\1. ", v))
fix_cells("S4_copathology", function(v) { v <- sub("^S5([abc])\\. ", "S4\\1. ", v)
  if (v == "robust") "retained" else if (v == "partly reduced") "partly attenuated" else v })
fix_cells("S5_astrocyte_genes", function(v) sub("^Supplementary Table S6\\.", "Supplementary Table S5.", v))
fix_cells("S6_pooled", function(v) sub("^Supplementary Table S7\\.", "Supplementary Table S6.", v))
fix_cells("S9_copathology_exclusion", function(v) if (v == "partly reduced") "partly attenuated" else v)
# I2 in S6 as a percentage (it was saved as a fraction)
g <- read.xlsx(wb, "S6_pooled", colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
hit <- which(g == "I2", arr.ind = TRUE)
if (nrow(hit)) {
  r0 <- hit[1, 1]; c0 <- hit[1, 2]
  writeData(wb, "S6_pooled", "I2_pct", startRow = r0, startCol = c0)
  for (i in (r0 + 1):nrow(g)) { x <- suppressWarnings(as.numeric(g[i, c0])); if (!is.na(x)) writeData(wb, "S6_pooled", 100 * x, startRow = i, startCol = c0) }
  cat("  S6_pooled                  I2 converted to percent\n")
}
s3 <- read.xlsx(wb, "S3_sensitivity", colNames = FALSE, skipEmptyRows = FALSE)
cat("  S3c single-cell astrocyte clock block present:", any(grepl("^S3c\\.", unlist(s3))), "\n")

missing_sheets <- setdiff(c("README", names(desc)), names(wb))
if (length(missing_sheets)) cat("WARNING, sheets missing:", paste(missing_sheets, collapse = ", "), "\n")
want <- c("README", names(desc)); want <- want[want %in% names(wb)]
worksheetOrder(wb) <- match(want, names(wb))
saveWorkbook(wb, NEW, overwrite = TRUE)

cat("\nSheets written:", paste(names(wb), collapse = ", "), "\n\nBlocks and sources:\n")
lg <- do.call(rbind, log); print(lg, row.names = FALSE)
if (any(grepl("^MISSING", lg$source))) cat("\nSome sources were not found (marked MISSING above); paste this output and I will fix the paths.\n")
cat("\nSaved:", NEW, "\n")
