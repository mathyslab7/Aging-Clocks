# =============================================================================
# 20_copathology_adjusted.R        EXPLORATORY (plan section 10, 10 Nov 2026)
# =============================================================================
# Is the link between clock age gap and AD pathology explained by co-occurring
# LATE/TDP-43 or Lewy body pathology? Reads saved results only (no clock re-run).
#
#   Model 0  the main pathology models (SEA-AD T3/T4 = ROSMAP H1/H2), refit on
#            the same donors as Model 1
#   Model 1  Model 0 + LATE/TDP-43 stage (0-3) + limbic/neocortical Lewy body (yes/no)
#   Model 2  Model 1 + amyloid angiopathy (0-3) + arteriolosclerosis + any microinfarct
#   Pooled   fixed-effect ROSMAP + SEA-AD, for Model 0 and Model 1
#
# Reading (fixed in advance; only where Model 0 has p < 0.05):
#   robust             Model 1 keeps >= 50% of the Model 0 estimate, p < 0.05
#   largely explained  Model 1 keeps < 50% and its 95% CI includes 0
#   partly attenuated  anything else
#
# Coding: SEA-AD LATE-NC Not Identified = 0, Stage 1-3 = 1-3, Unclassifiable =
# missing; Lewy body = 1 for Limbic (Transitional) or Neocortical (Diffuse).
# ROSMAP TDP-43 stage = tdp_st4 (0-3); Lewy body = 1 if dlbdx >= 2.
# If ROSMAP's co-pathology columns aren't found, only SEA-AD is analysed.
#
# HOW TO RUN: click Source. Paste everything from "==== 1." down.
# =============================================================================

options(width = 170)

SEA_OUT   <- "F:/SEA_AD_Aging_Clock/outputs"
SEA_PRED  <- file.path(SEA_OUT, "16_clock_results", "16_donor_predictions.csv")
SEA_RES   <- file.path(SEA_OUT, "16_clock_results", "16_results_table.csv")
SEA_META  <- file.path(SEA_OUT, "14_library_to_donor", "donor_metadata_clean.csv")
SEA_INDIV <- "F:/SEA_AD_Aging_Clock/data/metadata/SEA-AD_individual_metadata.csv"
ROS_DIR   <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"      # ROSMAP re-run
ROS_META  <- "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds"
ROS_SLOPE <- "F:/scentropy/ROSMAP/outputs/metadata/Ast_donor_meta_with_CR.csv"
# RADC files with Lewy body (dlbdx), in order of preference: the first that covers
# >= 95% of ROSMAP donors is used (rule fixed before running).
ROS_EXTRA <- c("F:/ROSMAP_data/Data_received_20240708/Selected_projids.csv",   # 2024 delivery
               "F:/ROSMAP_data/dataset_652_basic_04-23-2020.csv")             # 2020 basic dataset
OUT       <- file.path(SEA_OUT, "20_copathology")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in c(SEA_PRED, SEA_RES, SEA_META, SEA_INDIV, ROS_META,
            file.path(ROS_DIR, "aging_clock_per_donor.csv"),
            file.path(ROS_DIR, "aging_clock_results.csv"),
            file.path(ROS_DIR, "other_celltypes", "other_celltype_per_donor.csv"),
            file.path(ROS_DIR, "other_celltypes", "other_celltype_results.csv")))
  if (!file.exists(f)) stop("Missing file: ", f)

CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
ROS_COPATH <- list(late = c("tdp_st4", "tdp_stage4"), lbd = c("dlbdx"),
                   caa = c("caa_4gp"), arteriol = c("arteriol_scler"),
                   microinf = c("ci_num2_mct"))

norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }

# ---- SEA-AD donor table -------------------------------------------------------------
ind <- read.csv(SEA_INDIV, colClasses = "character", check.names = FALSE)
map_lvl <- function(x, m, label) {
  x <- trimws(x); out <- unname(m[x])
  odd <- unique(x[!is.na(x) & x != "" & is.na(out) & x != "Unclassifiable"])
  if (length(odd)) cat("  NOTE: unmapped", label, "values set to missing:", paste(odd, collapse = "; "), "\n")
  out
}
sea_cp <- data.frame(
  donor_id = ind$individualID,
  late     = map_lvl(ind$`LATE-NC stage`, c("Not Identified" = 0, "LATE Stage 1" = 1,
                                             "LATE Stage 2" = 2, "LATE Stage 3" = 3), "LATE-NC"),
  lbd      = ifelse(trimws(ind$`Lewy body disease pathology`) == "", NA,
                    as.numeric(grepl("Limbic|Neocortical", ind$`Lewy body disease pathology`))),
  caa      = map_lvl(ind$`Overall CAA Score`, c("Not identified" = 0, "Not Identified" = 0,
                                                 "Mild" = 1, "Moderate" = 2, "Severe" = 3), "CAA"),
  arteriol = map_lvl(ind$Arteriolosclerosis, c("Not identified" = 0, "Not Identified" = 0,
                                               "Mild" = 1, "Moderate" = 2, "Severe" = 3), "arteriolosclerosis"),
  microinf = as.numeric(num(ind$`Microinfarcts in screening sections`) > 0),
  stringsAsFactors = FALSE)
sm <- read.csv(SEA_META, stringsAsFactors = FALSE)
sm$age_group <- factor(ifelse(sm$age_90plus, "90+", ifelse(sm$age_num >= 85, "85-89",
                       ifelse(sm$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
sp <- read.csv(SEA_PRED, stringsAsFactors = FALSE)
sp <- sp[sp$dataset == "SEA-AD", ]
sea <- merge(merge(sp, sm[, c("donor_id", "pmi", "age_group")], by = "donor_id"), sea_cp, by = "donor_id")
sea$log_n <- log(sea$n_nuclei)
sea$cell <- sea$cell_type
sea$ad_case <- sea$path_AD
sea$sex <- factor(sea$sex)

# ---- ROSMAP donor table -------------------------------------------------------------
mr <- as.data.frame(readRDS(ROS_META))
sl <- if (file.exists(ROS_SLOPE)) read.csv(ROS_SLOPE, stringsAsFactors = FALSE, check.names = FALSE) else NULL
ros_ids <- unique(norm_id(mr$projid))
cand <- list(); ex <- NULL
cat("Lewy body (dlbdx) sources:\n")
for (f in ROS_EXTRA[file.exists(ROS_EXTRA)]) {
  x <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("projid", "dlbdx") %in% names(x))) { cat("  ", basename(f), ": no projid/dlbdx columns, skipped\n"); next }
  v <- setNames(num(x$dlbdx), norm_id(x$projid)); v <- v[!duplicated(names(v))]
  cand[[f]] <- list(x = x, v = v, cov = mean(!is.na(v[ros_ids])))
  cat(sprintf("  %s: dlbdx for %.0f%% of the %d ROSMAP donors\n", basename(f), 100 * cand[[f]]$cov, length(ros_ids)))
}
if (length(cand)) {
  ok <- names(cand)[vapply(cand, function(z) z$cov >= 0.95, logical(1))]
  chosen <- if (length(ok)) ok[1] else names(cand)[which.max(vapply(cand, function(z) z$cov, numeric(1)))]
  ex <- cand[[chosen]]$x
  cat("  Using:", chosen, "\n")
  if (length(cand) == 2) {
    a <- cand[[1]]$v[ros_ids]; b <- cand[[2]]$v[ros_ids]; both <- !is.na(a) & !is.na(b)
    cat(sprintf("  dlbdx identical in both files for %.1f%% of %d donors\n", 100 * mean(a[both] == b[both]), sum(both)))
  }
}
pick_col <- function(cands) {
  for (src in list(mr, sl, ex)) if (!is.null(src) && "projid" %in% names(src)) { hit <- intersect(cands, names(src)); if (length(hit))
    return(setNames(num(src[[hit[1]]]), norm_id(src$projid))) }
  NULL
}
rcp <- lapply(ROS_COPATH, pick_col)
ros_ok <- !is.null(rcp$late) && !is.null(rcp$lbd)
cat("ROSMAP co-pathology columns found:",
    paste(names(ROS_COPATH)[!vapply(rcp, is.null, logical(1))], collapse = ", "), "\n")
if (!ros_ok) cat("  ROSMAP is skipped. Missing:",
                 paste(c(if (is.null(rcp$late)) "TDP-43 stage (tdp_st4)", if (is.null(rcp$lbd)) "Lewy body (dlbdx)"),
                       collapse = " and "), "\n  Set ROS_EXTRA to a ROSMAP file that has it, then run again.\n")
ros <- NULL
if (ros_ok) {
  base <- data.frame(donor = norm_id(mr$projid), sex = fct(mr$msex), pmi = num(mr$pmi),
                     study = fct(mr$study), chemistry = fct(mr$chemistry), stringsAsFactors = FALSE)
  base <- base[!duplicated(base$donor), ]
  for (v in names(rcp)) base[[v]] <- if (is.null(rcp[[v]])) NA_real_ else unname(rcp[[v]][base$donor])
  base$lbd <- as.numeric(base$lbd >= 2)
  base$microinf <- as.numeric(base$microinf > 0)
  a <- read.csv(file.path(ROS_DIR, "aging_clock_per_donor.csv"), stringsAsFactors = FALSE)
  a <- a[a$clock == "bootstrap_5n" & a$celltype == "ALL", ]; a$cell <- "Astrocytes"
  o <- read.csv(file.path(ROS_DIR, "other_celltypes", "other_celltype_per_donor.csv"), stringsAsFactors = FALSE)
  o$cell <- o$celltype
  keep <- c("cell", "donor", "n_cells", "gap", "age_num", "AD", "tau")
  rd <- rbind(a[, keep], o[, keep])
  rd$donor <- norm_id(rd$donor)
  ros <- merge(rd, base, by = "donor")
  ros$ad_case <- ifelse(ros$AD == "yes", 1, ifelse(ros$AD == "no", 0, NA))
  ros$braak <- ros$tau
  ros$log_n <- log(ros$n_cells)
}

COHORTS <- list(`SEA-AD` = list(d = sea, covs = c("age_group", "sex", "pmi", "log_n")))
if (ros_ok) COHORTS$ROSMAP <- list(d = ros, covs = c("age_num", "sex", "pmi", "study", "chemistry", "log_n"))
LATE_LBD <- c("late", "lbd"); VASC <- c("caa", "arteriol", "microinf")
MEASURES <- c(ad_case = "Pathologic AD (years)", braak = "Per Braak stage (years)")

# ---- Model helpers --------------------------------------------------------------------
fit_terms <- function(d, focal, covs, report) {
  d <- droplevels(d)
  covs <- covs[vapply(covs, function(v) length(unique(na.omit(d[[v]]))) >= 2, logical(1))]
  f <- lm(reformulate(c(focal, covs), "gap"), data = d)
  co <- coef(summary(f)); ci <- suppressMessages(confint(f))
  do.call(rbind, lapply(report, function(r) if (r %in% rownames(co))
    data.frame(term = r, beta = co[r, 1], se = co[r, 2], ci_low = ci[r, 1], ci_high = ci[r, 2],
               p = co[r, 4], n = nobs(f), stringsAsFactors = FALSE)))
}
reading <- function(b0, p0, b1, lo1, p1) {
  if (is.na(p0) || p0 >= 0.05 || b0 <= 0) return("Model 0 not significant: not read")
  keep <- b1 / b0
  if (keep >= 0.5 && p1 < 0.05) "robust" else if (keep < 0.5 && lo1 <= 0) "largely explained" else "partly attenuated"
}

# ---- Run --------------------------------------------------------------------------------
main <- list(); cop <- list()
for (cn in names(COHORTS)) {
  D <- COHORTS[[cn]]$d; covs <- COHORTS[[cn]]$covs
  for (cell in CELLS) {
    dc <- D[D$cell == cell, ]
    if (!nrow(dc)) next
    for (m in names(MEASURES)) {
      v1 <- c("gap", m, covs, LATE_LBD)
      d1 <- dc[complete.cases(dc[, v1]), ]
      v2 <- c(v1, VASC)
      d2 <- dc[complete.cases(dc[, intersect(v2, names(dc))]), ]
      has_vasc <- all(VASC %in% names(dc)) && nrow(d2) >= 30 &&
                  all(vapply(VASC, function(v) length(unique(d2[[v]])) >= 2, logical(1)))
      m0  <- fit_terms(d1, m, covs, m)
      m1  <- fit_terms(d1, c(m, LATE_LBD), covs, c(m, LATE_LBD))
      m0b <- if (has_vasc) fit_terms(d2, m, covs, m) else NULL
      m2  <- if (has_vasc) fit_terms(d2, c(m, LATE_LBD, VASC), covs, m) else NULL
      a1 <- m1[m1$term == m, ]
      main[[length(main) + 1]] <- data.frame(
        cohort = cn, cell_type = cell, measure = MEASURES[[m]], n = m0$n,
        m0_beta = m0$beta, m0_se = m0$se, m0_lo = m0$ci_low, m0_hi = m0$ci_high, m0_p = m0$p,
        m1_beta = a1$beta, m1_se = a1$se, m1_lo = a1$ci_low, m1_hi = a1$ci_high, m1_p = a1$p,
        kept_pct = 100 * a1$beta / m0$beta,
        m2_n = if (has_vasc) m2$n else NA, m2_beta = if (has_vasc) m2$beta else NA,
        m2_p = if (has_vasc) m2$p else NA,
        m2_kept_pct = if (has_vasc) 100 * m2$beta / m0b$beta else NA,
        reading = reading(m0$beta, m0$p, a1$beta, a1$ci_low, a1$p), stringsAsFactors = FALSE)
      if (m == "ad_case") cop[[length(cop) + 1]] <- cbind(cohort = cn, cell_type = cell,
                                                          m1[m1$term %in% LATE_LBD, ])
    }
  }
}
res <- do.call(rbind, main); copt <- do.call(rbind, cop)

# Pooled Model 0 and Model 1 (fixed effect)
fe <- function(b, se) { w <- 1 / se^2; e <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  c(est = e, lo = e - 1.96 * s, hi = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }
pooled <- NULL
if (ros_ok) {
  pooled <- do.call(rbind, lapply(split(res, paste(res$cell_type, res$measure)), function(x) {
    if (nrow(x) != 2) return(NULL)
    p0 <- fe(x$m0_beta, x$m0_se); p1 <- fe(x$m1_beta, x$m1_se)
    data.frame(cell_type = x$cell_type[1], measure = x$measure[1], n = sum(x$n),
               m0 = p0[["est"]], m0_p = p0[["p"]], m1 = p1[["est"]], m1_lo = p1[["lo"]],
               m1_hi = p1[["hi"]], m1_p = p1[["p"]], kept_pct = 100 * p1[["est"]] / p0[["est"]],
               reading = reading(p0[["est"]], p0[["p"]], p1[["est"]], p1[["lo"]], p1[["p"]]),
               stringsAsFactors = FALSE)
  }))
}
write.csv(res, file.path(OUT, "20_copathology_models.csv"), row.names = FALSE)
write.csv(copt, file.path(OUT, "20_copathology_terms.csv"), row.names = FALSE)
if (!is.null(pooled)) write.csv(pooled, file.path(OUT, "20_copathology_pooled.csv"), row.names = FALSE)

# ---- Summary ----------------------------------------------------------------------------
f3 <- function(b, lo, hi, p) sprintf("%5.2f [%5.2f, %5.2f] p=%-7.2g", b, lo, hi, p)
cat("\n==== 1. CO-PATHOLOGY IN EACH COHORT ====\n")
for (cn in names(COHORTS)) {
  D <- COHORTS[[cn]]$d; D <- D[!duplicated(D[[if (cn == "SEA-AD") "donor_id" else "donor"]]), ]
  cat(sprintf("%-7s donors %d | LATE/TDP-43 stage >= 2: %d of %d | limbic/neocortical Lewy body: %d of %d\n",
              cn, nrow(D), sum(D$late >= 2, na.rm = TRUE), sum(!is.na(D$late)),
              sum(D$lbd == 1, na.rm = TRUE), sum(!is.na(D$lbd))))
}
cat("\n==== 2. AGE GAP WITH AD PATHOLOGY: before and after co-pathology adjustment ====\n")
cat("Model 0 = main model on the same donors | Model 1 = + LATE/TDP-43 + Lewy body | Model 2 = + vascular\n\n")
print(data.frame(cohort = res$cohort, cell = res$cell_type, measure = res$measure, n = res$n,
                 model0 = f3(res$m0_beta, res$m0_lo, res$m0_hi, res$m0_p),
                 model1 = f3(res$m1_beta, res$m1_lo, res$m1_hi, res$m1_p),
                 kept = sprintf("%4.0f%%", res$kept_pct),
                 model2_kept = ifelse(is.na(res$m2_kept_pct), "", sprintf("%4.0f%%", res$m2_kept_pct)),
                 reading = res$reading), row.names = FALSE)
if (!is.null(pooled)) {
  cat("\n==== 3. POOLED ROSMAP + SEA-AD ====\n")
  print(data.frame(cell = pooled$cell_type, measure = pooled$measure, n = pooled$n,
                   model0 = sprintf("%5.2f p=%-7.2g", pooled$m0, pooled$m0_p),
                   model1 = f3(pooled$m1, pooled$m1_lo, pooled$m1_hi, pooled$m1_p),
                   kept = sprintf("%4.0f%%", pooled$kept_pct), reading = pooled$reading), row.names = FALSE)
}
cat("\n==== 4. CO-PATHOLOGY TERMS IN MODEL 1 (pathologic AD models) ====\n")
cat("late = years of age gap per LATE/TDP-43 stage | lbd = years of age gap with limbic/neocortical Lewy body\n")
print(data.frame(cohort = copt$cohort, cell = copt$cell_type, term = copt$term,
                 estimate = f3(copt$beta, copt$ci_low, copt$ci_high, copt$p), n = copt$n), row.names = FALSE)
cat("\nCheck: Model 0 on ALL donors should equal the main results (SEA-AD T3/T4; ROSMAP H1/H2).\n")
sr <- read.csv(SEA_RES, stringsAsFactors = FALSE)
for (cell in CELLS) for (m in names(MEASURES)) {
  d <- sea[sea$cell == cell, ]; d <- d[complete.cases(d[, c("gap", m, COHORTS$`SEA-AD`$covs)]), ]
  if (!nrow(d)) next
  b <- fit_terms(d, m, COHORTS$`SEA-AD`$covs, m)$beta
  ref <- sr$estimate[sr$cell_type == cell & sr$test == ifelse(m == "ad_case", "T3", "T4")]
  cat(sprintf("  SEA-AD %-16s %-24s refit %6.3f | main %6.3f\n", cell, MEASURES[[m]], b, ref[1]))
}
cat("\nSaved to:", OUT, "\n")
