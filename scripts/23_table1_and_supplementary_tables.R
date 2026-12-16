# =============================================================================
# 23_table1_and_supplementary_tables.R
# =============================================================================
# 1. Computes the Table 1 values still missing from the manuscript (ROSMAP
#    pathologic AD, Braak V-VI, sex, ages, cognition, astrocyte nuclei; SEA-AD
#    sex) from the metadata and saved inputs. Prints them and saves a CSV.
# 2. Gathers the supplementary tables from saved outputs into one Excel
#    workbook (one sheet per table, README sheet listing every source file).
# Reads saved files only. Under a minute.
# HOW TO RUN: click Source. Paste everything from "==== TABLE 1" down.
# =============================================================================

if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
suppressPackageStartupMessages(library(openxlsx))
options(width = 160)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
RO  <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
F <- list(
  r_meta  = "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds",
  r_slope = "F:/scentropy/ROSMAP/outputs/metadata/Ast_donor_meta_with_CR.csv",
  r_ast_in = file.path(RO, "clock_input_mean_lognorm.rds"),
  r_oth_in = file.path(RO, "other_celltypes", "inputs"),
  r_ast_res = file.path(RO, "aging_clock_results.csv"),
  r_oth_res = file.path(RO, "other_celltypes", "other_celltype_results.csv"),
  s_meta  = file.path(SO, "14_library_to_donor", "donor_metadata_clean.csv"),
  s1  = file.path(SO, "16_clock_results", "16_results_table.csv"),
  s2a = file.path(SO, "16_clock_results", "16_gate.csv"),
  s2b = file.path(SO, "19_rosmap_gene_matching", "19c_rosmap_gene_matching_summary.csv"),
  s2c = file.path(SO, "17_checks_pooled_sensitivity", "17_training_check.csv"),
  s4  = file.path(SO, "17_checks_pooled_sensitivity", "17_sensitivity.csv"),
  s5a = file.path(SO, "20_copathology", "20_copathology_models.csv"),
  s5b = file.path(SO, "20_copathology", "20_copathology_terms.csv"),
  s5c = file.path(SO, "20_copathology", "20_copathology_pooled.csv"),
  s6  = file.path(SO, "17_pooled_rerun", "17_T8_contributions_both_cohorts.csv"),
  s7  = file.path(SO, "17_pooled_rerun", "17_pooled_T9.csv"),
  s8  = file.path(SO, "21_audit", "21_audit_results.csv"))
miss <- names(F)[!file.exists(unlist(F)) & names(F) != "r_oth_in"]
if (length(miss)) stop("Missing:\n  ", paste(unlist(F[miss]), collapse = "\n  "))
OUT <- file.path(SO, "23_tables"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
pct <- function(k, n) sprintf("%d of %d (%.0f%%)", k, n, 100 * k / n)

# ---- 1. Table 1 values ----------------------------------------------------------------
mr <- as.data.frame(readRDS(F$r_meta))
mr <- mr[!duplicated(norm_id(mr$projid)), ]
ad  <- trimws(as.character(mr$AD)); ad[ad %in% c("", "NA")] <- NA
sex <- num(mr$msex); braak <- num(mr$braaksc)
age <- num(sub("+", "", trimws(as.character(mr$age_death)), fixed = TRUE))
sl <- read.csv(F$r_slope, stringsAsFactors = FALSE, check.names = FALSE)
slope <- num(sl$cogng_random_slope)[match(norm_id(mr$projid), norm_id(sl$projid))]
ai <- readRDS(F$r_ast_in)
n_ast <- sum(ai$meta$n_cells[ai$meta$celltype == "ALL"])
n_oth <- vapply(c("Microglia", "Oligodendrocytes", "OPCs"), function(ct) {
  f <- file.path(F$r_oth_in, paste0(ct, "_clock_input.rds"))
  if (file.exists(f)) sum(readRDS(f)$meta$n_cells) else NA_real_ }, numeric(1))
sm <- read.csv(F$s_meta, stringsAsFactors = FALSE)
ss <- sm[sm$dataset == "SEA-AD", ]

T1 <- data.frame(item = c(
  "ROSMAP donors in metadata", "ROSMAP pathologic AD (AD = yes)", "ROSMAP AD column values",
  "ROSMAP Braak stage V-VI", "ROSMAP female (msex = 0)", "ROSMAP age at death, median [IQR]",
  "ROSMAP age at death 90 or older", "ROSMAP donors with a cognitive decline slope",
  "ROSMAP astrocyte nuclei", "ROSMAP microglia nuclei", "ROSMAP oligodendrocyte nuclei", "ROSMAP OPC nuclei",
  "SEA-AD donors (excluding reference)", "SEA-AD female", "SEA-AD reference donors female"),
  value = c(
  nrow(mr), pct(sum(ad == "yes", na.rm = TRUE), sum(!is.na(ad))),
  paste(names(table(ad, useNA = "ifany")), table(ad, useNA = "ifany"), sep = ": ", collapse = "; "),
  pct(sum(braak >= 5, na.rm = TRUE), sum(!is.na(braak))),
  pct(sum(sex == 0, na.rm = TRUE), sum(!is.na(sex))),
  sprintf("%.1f [%.1f-%.1f]", median(age, na.rm = TRUE), quantile(age, 0.25, na.rm = TRUE), quantile(age, 0.75, na.rm = TRUE)),
  pct(sum(age >= 90, na.rm = TRUE), sum(!is.na(age))),
  sum(!is.na(slope)),
  format(n_ast, big.mark = ","), format(n_oth[["Microglia"]], big.mark = ","),
  format(n_oth[["Oligodendrocytes"]], big.mark = ","), format(n_oth[["OPCs"]], big.mark = ","),
  nrow(ss), pct(sum(ss$sex == "female", na.rm = TRUE), sum(!is.na(ss$sex))),
  pct(sum(sm$sex[sm$dataset == "Reference"] == "female", na.rm = TRUE), sum(sm$dataset == "Reference"))),
  stringsAsFactors = FALSE)
write.csv(T1, file.path(OUT, "Table1_values.csv"), row.names = FALSE)

# ---- 2. Supplementary workbook --------------------------------------------------------
rd <- function(f) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
ra <- rd(F$r_ast_res); ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL" & ra$set == "without_flagged", ]
ra$celltype <- "Astrocytes"
ro <- rd(F$r_oth_res); ro <- ro[ro$set == "without_flagged", ]
keep <- c("celltype", "model", "beta", "se", "ci_low", "ci_high", "p", "n")
ros_flag <- rbind(ra[, intersect(keep, names(ra))], ro[, intersect(keep, names(ro))])

SHEETS <- list(
  S1_SEAAD_tests = list(
    "Supplementary Table S1. All pre-specified SEA-AD tests (T1-T7), with permutation p values, leave-one-donor-out ranges and multiple-testing corrections." = rd(F$s1)),
  S2_gene_matching = list(
    "S2a. SEA-AD: clock genes found and share of clock weight missing (gate)." = rd(F$s2a),
    "S2b. ROSMAP: clock genes and weight found by name and by Ensembl ID." = rd(F$s2b),
    "S2c. Training-donor check: predictions with all clock genes vs without the genes absent from SEA-AD." = rd(F$s2c)),
  S4_sensitivity = list(
    "S4a. SEA-AD sensitivity analyses (T3-T6): + RIN and pH; without library NW_TX0135-9; without donors with neocortical Lewy body disease or LATE-NC stage 2-3." = rd(F$s4),
    "S4b. ROSMAP primary tests without the 12 donors with outlier libraries (ID-matched clocks)." = ros_flag),
  S5_copathology = list(
    "S5a. Co-pathology adjustment by cohort: Model 0 (main model, same donors), Model 1 (+ TDP-43/LATE-NC, Lewy body), Model 2 (+ vascular)." = rd(F$s5a),
    "S5b. Co-pathology terms in Model 1 (pathologic AD models)." = rd(F$s5b),
    "S5c. Pooled ROSMAP + SEA-AD, Models 0 and 1." = rd(F$s5c)),
  S6_astrocyte_genes = list(
    "Supplementary Table S6. Astrocyte clock gene contributions to the Braak-stage effect in both cohorts (share of the net effect; genes matched by Ensembl ID)." = rd(F$s6)),
  S7_pooled = list(
    "Supplementary Table S7. Pooled ROSMAP + SEA-AD estimates (age tracking, pathologic AD, Braak stage)." = rd(F$s7)),
  S8_audit = list(
    "Supplementary Table S8. Independent audit: checks and results." = rd(F$s8)))

wb <- createWorkbook()
modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
st_title <- createStyle(textDecoration = "bold", fontSize = 11)
st_head  <- createStyle(textDecoration = "bold", fgFill = "#E7E6E6", border = "Bottom")
addWorksheet(wb, "README")
readme <- data.frame(
  sheet = names(SHEETS),
  contents = vapply(SHEETS, function(s) paste(names(s), collapse = " | "), character(1)),
  source_files = c(F$s1, paste(F$s2a, F$s2b, F$s2c, sep = " | "),
                   paste(F$s4, paste(F$r_ast_res, F$r_oth_res, sep = " + "), sep = " | "),
                   paste(F$s5a, F$s5b, F$s5c, sep = " | "), F$s6, F$s7, F$s8),
  stringsAsFactors = FALSE)
writeData(wb, "README", "Supplementary tables. Built by script 23 from saved outputs; values are as saved (full precision).", startRow = 1)
addStyle(wb, "README", st_title, rows = 1, cols = 1)
writeData(wb, "README", readme, startRow = 3, headerStyle = st_head)
setColWidths(wb, "README", cols = 1:3, widths = c(24, 90, 90))
for (sh in names(SHEETS)) {
  addWorksheet(wb, sh)
  r <- 1
  for (ttl in names(SHEETS[[sh]])) {
    df <- SHEETS[[sh]][[ttl]]
    writeData(wb, sh, ttl, startRow = r); addStyle(wb, sh, st_title, rows = r, cols = 1)
    writeData(wb, sh, df, startRow = r + 1, headerStyle = st_head)
    r <- r + nrow(df) + 4
  }
  if (length(SHEETS[[sh]]) == 1) freezePane(wb, sh, firstActiveRow = 3)   # keep title + header visible
  w <- rep(8, max(vapply(SHEETS[[sh]], ncol, numeric(1))))                 # widths from data, not titles
  for (df in SHEETS[[sh]]) for (j in seq_along(df)) {
    txt <- c(names(df)[j], format(df[[j]]))
    w[j] <- max(w[j], min(40, max(nchar(txt), na.rm = TRUE) + 2))
  }
  setColWidths(wb, sh, cols = seq_along(w), widths = w)
}
xfile <- file.path(OUT, "Supplementary_Tables_S1-S8.xlsx")
saveWorkbook(wb, xfile, overwrite = TRUE)

# ---- Summary ----------------------------------------------------------------------------
cat("\n==== TABLE 1 VALUES ====\n")
for (i in seq_len(nrow(T1))) cat(sprintf("  %-46s %s\n", T1$item[i], T1$value[i]))
cat("\n==== SUPPLEMENTARY WORKBOOK ====\n")
for (sh in names(SHEETS)) cat(sprintf("  %-24s %s\n", sh, paste(vapply(SHEETS[[sh]], nrow, numeric(1)), "rows", collapse = " + ")))
cat("\nSaved:", xfile, "\n       ", file.path(OUT, "Table1_values.csv"), "\n")
