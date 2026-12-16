# =============================================================================
# 25_copathology_exclusion.R           Plan section 11c (fixed 17 Nov 2026)
# =============================================================================
# Co-pathology handled the same way in both cohorts. For each clock and
# pathology measure (pathologic AD; Braak stage), in ROSMAP, SEA-AD and pooled:
#   main       main model, all donors (as published)
#   Model 0/1  section 10: before / after adjustment for TDP-43/LATE-NC stage
#              and limbic or neocortical Lewy body disease (same donors)
#   excluded   main model after removing donors with neocortical Lewy body
#              disease or TDP-43/LATE-NC stage 2-3
# Reads saved results only. Under a minute. Checks itself against scripts
# 16 and 06/09 (main), 20 (Models 0/1) and 17 (SEA-AD exclusion).
# HOW TO RUN: click Source. Paste everything from "==== CHECKS" down.
# =============================================================================

options(width = 175)
SO  <- "F:/SEA_AD_Aging_Clock/outputs"
RO  <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
F <- list(r_meta  = "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds",
          r_slope = "F:/scentropy/ROSMAP/outputs/metadata/Ast_donor_meta_with_CR.csv",
          radc    = "F:/ROSMAP_data/dataset_652_basic_04-23-2020.csv",
          r_ast   = file.path(RO, "aging_clock_per_donor.csv"),
          r_oth   = file.path(RO, "other_celltypes", "other_celltype_per_donor.csv"),
          r_ast_res = file.path(RO, "aging_clock_results.csv"),
          r_oth_res = file.path(RO, "other_celltypes", "other_celltype_results.csv"),
          s_pred  = file.path(SO, "16_clock_results", "16_donor_predictions.csv"),
          s_res   = file.path(SO, "16_clock_results", "16_results_table.csv"),
          s_meta  = file.path(SO, "14_library_to_donor", "donor_metadata_clean.csv"),
          s_indiv = "F:/SEA_AD_Aging_Clock/data/metadata/SEA-AD_individual_metadata.csv",
          s_sens  = file.path(SO, "17_checks_pooled_sensitivity", "17_sensitivity.csv"),
          cop20   = file.path(SO, "20_copathology", "20_copathology_models.csv"))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)
OUT <- file.path(SO, "25_copathology_exclusion"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
MEAS  <- c(ad = "Pathologic AD (years)", braak = "Per Braak stage (years)")

norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }
usable <- function(d, v) v[vapply(v, function(x) length(unique(na.omit(d[[x]]))) >= 2, logical(1))]

# ---- ROSMAP ------------------------------------------------------------------------------
mr <- as.data.frame(readRDS(F$r_meta))
sl <- read.csv(F$r_slope, stringsAsFactors = FALSE, check.names = FALSE)
rc <- read.csv(F$radc, stringsAsFactors = FALSE, check.names = FALSE)
pick <- function(cands, srcs) {                     # same source order as script 20
  for (src in srcs) { h <- intersect(cands, names(src))
    if (length(h) && "projid" %in% names(src)) { v <- setNames(num(src[[h[1]]]), norm_id(src$projid))
      return(v[!duplicated(names(v))]) } }
  stop("Column not found: ", paste(cands, collapse = "/"))
}
tdp <- pick(c("tdp_st4", "tdp_stage4"), list(mr, sl, rc)); dlb <- pick("dlbdx", list(mr, sl, rc))
rb <- data.frame(donor = norm_id(mr$projid), sex = fct(mr$msex), pmi = num(mr$pmi),
                 study = fct(mr$study), chemistry = fct(mr$chemistry), stringsAsFactors = FALSE)
rb <- rb[!duplicated(rb$donor), ]
rb$late <- unname(tdp[rb$donor]); dl <- unname(dlb[rb$donor])
rb$lbd <- as.numeric(dl >= 2); rb$lbd_neo <- as.numeric(dl == 3)
a <- read.csv(F$r_ast, stringsAsFactors = FALSE); a <- a[a$clock == "bootstrap_5n" & a$celltype == "ALL", ]
a$cell <- "Astrocytes"
o <- read.csv(F$r_oth, stringsAsFactors = FALSE); o$cell <- o$celltype
keep <- c("cell", "donor", "n_cells", "gap", "age_num", "AD", "tau")
pr <- rbind(a[, keep], o[, keep]); pr$donor <- norm_id(pr$donor)
ros <- merge(pr, rb, by = "donor")
ros$ad <- ifelse(ros$AD == "yes", 1, ifelse(ros$AD == "no", 0, NA)); ros$braak <- ros$tau; ros$log_n <- log(ros$n_cells)

# ---- SEA-AD ------------------------------------------------------------------------------
ind <- read.csv(F$s_indiv, colClasses = "character", check.names = FALSE)
lb  <- trimws(ind$`Lewy body disease pathology`)
sc  <- data.frame(donor_id = ind$individualID,
                  late = unname(c("Not Identified" = 0, "LATE Stage 1" = 1, "LATE Stage 2" = 2,
                                  "LATE Stage 3" = 3)[trimws(ind$`LATE-NC stage`)]),
                  lbd = ifelse(lb == "", NA, as.numeric(grepl("Limbic|Neocortical", lb))),
                  lbd_neo = ifelse(lb == "", NA, as.numeric(grepl("Neocortical", lb))), stringsAsFactors = FALSE)
sp <- read.csv(F$s_pred, stringsAsFactors = FALSE); sp <- sp[sp$dataset == "SEA-AD", ]
sm <- read.csv(F$s_meta, stringsAsFactors = FALSE)
sm$age_group <- factor(ifelse(sm$age_90plus, "90+", ifelse(sm$age_num >= 85, "85-89",
                       ifelse(sm$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
sea <- merge(merge(sp, sm[, c("donor_id", "pmi", "age_group")], by = "donor_id"), sc, by = "donor_id")
sea$cell <- sea$cell_type; sea$ad <- num(sea$path_AD); sea$braak <- num(sea$braak)
sea$log_n <- log(sea$n_nuclei); sea$sex <- factor(sea$sex)

COH <- list(ROSMAP = list(d = ros, covs = c("age_num", "sex", "pmi", "study", "chemistry", "log_n")),
            `SEA-AD` = list(d = sea, covs = c("age_group", "sex", "pmi", "log_n")))

# ---- Models ------------------------------------------------------------------------------
fitm <- function(d, focal, covs, add = character(0), need = character(0)) {
  d <- droplevels(d[complete.cases(d[, unique(c("gap", focal, covs, add, need))]), ])
  f <- lm(reformulate(c(focal, add, usable(d, covs)), "gap"), data = d)
  co <- coef(summary(f)); ci <- suppressMessages(confint(f))
  c(est = co[focal, 1], se = co[focal, 2], lo = ci[focal, 1], hi = ci[focal, 2], p = co[focal, 4], n = nrow(d))
}
is_excl <- function(d) (d$late %in% c(2, 3)) | (d$lbd_neo %in% 1)
rule <- function(b_est, b_p, est, lo, p) {
  if (is.na(b_p) || b_p >= 0.05 || b_est <= 0) return("not read (comparison estimate p >= 0.05)")
  k <- est / b_est
  if (k >= 0.5 && p < 0.05) "retained" else if (k < 0.5 && lo <= 0) "substantially reduced" else "partly reduced"
}
R <- list(); EX <- list()
for (cn in names(COH)) {
  D <- COH[[cn]]$d; covs <- COH[[cn]]$covs
  for (cell in CELLS) for (m in names(MEAS)) {
    dc <- D[D$cell == cell, ]
    main <- fitm(dc, m, covs)
    m0 <- fitm(dc, m, covs, need = c("late", "lbd"))
    m1 <- fitm(dc, m, covs, add = c("late", "lbd"), need = c("late", "lbd"))
    dmain <- dc[complete.cases(dc[, c("gap", m, covs)]), ]
    ex  <- fitm(dc[!is_excl(dc), ], m, covs)
    ex2 <- if (cn == "ROSMAP") fitm(dc[!is_excl(dc) & !is.na(dc$late) & !is.na(dc$lbd_neo), ], m, covs) else rep(NA, 6)
    R[[length(R) + 1]] <- data.frame(cohort = cn, cell_type = cell, measure = MEAS[[m]],
      main_est = main[["est"]], main_se = main[["se"]], main_lo = main[["lo"]], main_hi = main[["hi"]], main_p = main[["p"]], main_n = main[["n"]],
      m0_est = m0[["est"]], m0_se = m0[["se"]], m0_p = m0[["p"]], m0_n = m0[["n"]],
      m1_est = m1[["est"]], m1_se = m1[["se"]], m1_lo = m1[["lo"]], m1_hi = m1[["hi"]], m1_p = m1[["p"]],
      ex_est = ex[["est"]], ex_se = ex[["se"]], ex_lo = ex[["lo"]], ex_hi = ex[["hi"]], ex_p = ex[["p"]], ex_n = ex[["n"]],
      ex_removed = sum(is_excl(dmain)),
      ex2_est = ex2[[1]], ex2_lo = ex2[[3]], ex2_hi = ex2[[4]], ex2_p = ex2[[5]], ex2_n = ex2[[6]],
      stringsAsFactors = FALSE)
  }
}
R <- do.call(rbind, R)
fe <- function(b, se) { w <- 1 / se^2; e <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  c(est = e, se = s, lo = e - 1.96 * s, hi = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }
P <- do.call(rbind, lapply(split(R, paste(R$cell_type, R$measure)), function(x) {
  mn <- fe(x$main_est, x$main_se); a0 <- fe(x$m0_est, x$m0_se); a1 <- fe(x$m1_est, x$m1_se); e <- fe(x$ex_est, x$ex_se)
  data.frame(cohort = "Pooled", cell_type = x$cell_type[1], measure = x$measure[1],
    main_est = mn[["est"]], main_se = mn[["se"]], main_lo = mn[["lo"]], main_hi = mn[["hi"]], main_p = mn[["p"]], main_n = sum(x$main_n),
    m0_est = a0[["est"]], m0_se = a0[["se"]], m0_p = a0[["p"]], m0_n = sum(x$m0_n),
    m1_est = a1[["est"]], m1_se = a1[["se"]], m1_lo = a1[["lo"]], m1_hi = a1[["hi"]], m1_p = a1[["p"]],
    ex_est = e[["est"]], ex_se = e[["se"]], ex_lo = e[["lo"]], ex_hi = e[["hi"]], ex_p = e[["p"]], ex_n = sum(x$ex_n),
    ex_removed = sum(x$ex_removed), ex2_est = NA, ex2_lo = NA, ex2_hi = NA, ex2_p = NA, ex2_n = NA, stringsAsFactors = FALSE)
}))
TAB <- rbind(R, P)
TAB$adj_kept_pct <- 100 * TAB$m1_est / TAB$m0_est
TAB$ex_kept_pct  <- 100 * TAB$ex_est / TAB$main_est
TAB$adj_reading <- mapply(rule, TAB$m0_est, TAB$m0_p, TAB$m1_est, TAB$m1_lo, TAB$m1_p)
TAB$ex_reading  <- mapply(rule, TAB$main_est, TAB$main_p, TAB$ex_est, TAB$ex_lo, TAB$ex_p)
TAB <- TAB[order(match(TAB$cell_type, CELLS), match(TAB$measure, MEAS), match(TAB$cohort, c("ROSMAP", "SEA-AD", "Pooled"))), ]
write.csv(TAB, file.path(OUT, "25_copathology_before_adjusted_excluded.csv"), row.names = FALSE)

# ---- Checks against earlier scripts -------------------------------------------------------
cat("\n==== CHECKS (differences should be ~0) ====\n")
s16 <- read.csv(F$s_res, stringsAsFactors = FALSE)
ra <- read.csv(F$r_ast_res, stringsAsFactors = FALSE); ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL" & ra$set == "all_donors", ]
ra$celltype <- "Astrocytes"
ro <- read.csv(F$r_oth_res, stringsAsFactors = FALSE); ro <- ro[ro$set == "all_donors", ]
rr <- rbind(ra[, c("celltype", "model", "beta")], ro[, c("celltype", "model", "beta")])
ref_main <- mapply(function(cn, cell, ms) {
  if (cn == "ROSMAP") rr$beta[rr$celltype == cell & rr$model == ifelse(ms == MEAS[["ad"]], "H1_gap_AD_vs_control", "H2_gap_vs_braak")][1]
  else s16$estimate[s16$cell_type == cell & s16$test == ifelse(ms == MEAS[["ad"]], "T3", "T4")][1]
}, R$cohort, R$cell_type, R$measure)
c20 <- read.csv(F$cop20, stringsAsFactors = FALSE)
j20 <- match(paste(R$cohort, R$cell_type, R$measure), paste(c20$cohort, c20$cell_type, c20$measure))
s17 <- read.csv(F$s_sens, stringsAsFactors = FALSE)
s17 <- s17[s17$scenario == "Without LBD / LATE-NC>=2", ]
ref_ex <- mapply(function(cell, ms) s17$est[s17$cell_type == cell & s17$test == ifelse(ms == MEAS[["ad"]], "T3", "T4")][1],
                 R$cell_type[R$cohort == "SEA-AD"], R$measure[R$cohort == "SEA-AD"])
cat(sprintf("  main vs scripts 16 / 06+09:   largest difference %.2g\n", max(abs(R$main_est - ref_main))))
cat(sprintf("  Models 0/1 vs script 20:      largest difference %.2g\n",
            max(abs(c(R$m0_est - c20$m0_beta[j20], R$m1_est - c20$m1_beta[j20])))))
cat(sprintf("  SEA-AD exclusion vs script 17: largest difference %.2g\n", max(abs(R$ex_est[R$cohort == "SEA-AD"] - ref_ex))))
cat(sprintf("  SEA-AD donors excluded: %d of %d\n", sum(is_excl(sea[!duplicated(sea$donor_id), ])), length(unique(sea$donor_id))))
ru <- ros[!duplicated(ros$donor), ]
cat(sprintf("  ROSMAP donors excluded: %d of %d (TDP-43 stage 2-3: %d; neocortical Lewy body: %d; a measure not recorded: %d)\n",
            sum(is_excl(ru)), nrow(ru), sum(ru$late %in% c(2, 3)), sum(ru$lbd_neo %in% 1),
            sum(is.na(ru$late) | is.na(ru$lbd_neo))))

# ---- Table --------------------------------------------------------------------------------
fm <- function(e, lo, hi, n) sprintf("%5.2f [%5.2f, %5.2f] n=%d", e, lo, hi, as.integer(n))
cat("\n==== AGE-GAP ESTIMATES: MAIN, ADJUSTED, EXCLUDED ====\n")
cat("adjusted = Model 1 (+ TDP-43/LATE-NC stage, limbic/neocortical Lewy body), % of Model 0 on the same donors;\n")
cat("excluded = without donors with neocortical Lewy body or TDP-43/LATE-NC stage 2-3, % of main.\n")
for (cell in CELLS) for (m in MEAS) {
  x <- TAB[TAB$cell_type == cell & TAB$measure == m, ]
  cat(sprintf("\n%s, %s\n", cell, m))
  print(data.frame(cohort = x$cohort, main = fm(x$main_est, x$main_lo, x$main_hi, x$main_n),
                   adjusted = sprintf("%s (%3.0f%%)", fm(x$m1_est, x$m1_lo, x$m1_hi, x$m0_n), x$adj_kept_pct),
                   excluded = sprintf("%s (%3.0f%%)", fm(x$ex_est, x$ex_lo, x$ex_hi, x$ex_n), x$ex_kept_pct),
                   excl_reading = x$ex_reading), row.names = FALSE)
}
cat("\n==== ROSMAP CHECK: exclusion also dropping donors with a measure not recorded ====\n")
x <- TAB[TAB$cohort == "ROSMAP", ]
print(data.frame(cell = x$cell_type, measure = x$measure, excluded = fm(x$ex_est, x$ex_lo, x$ex_hi, x$ex_n),
                 complete_only = fm(x$ex2_est, x$ex2_lo, x$ex2_hi, x$ex2_n)), row.names = FALSE)
cat("\nSaved to:", OUT, "\n")
