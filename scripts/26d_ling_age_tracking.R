# =============================================================================
# 26d_ling_age_tracking.R      Ling et al. 2024: plan section 12a-12d
# =============================================================================
# Applies the four bootstrapped glial clocks to the Ling donor profiles (26c)
# and runs the pre-specified analyses. 12e (gene contributions) follows in 26e,
# only for clocks that track age across adulthood here (analysis plan section 12e).
# About 5-10 minutes (2,000 donor bootstraps per analysis).
#
#   0. Predictions (clock genes matched by Ensembl ID, 26b map; >= 50 nuclei)
#   1. 12a  Full adult range, unaffected donors (primary)
#   2. 12b  20-year windows (5-year steps): quarter coverage, batch composition,
#           bootstrap intervals; two-segment test at age 70; donors aged >= 70;
#           ROSMAP (no pathologic AD) windows, compared where complete in both
#   3. 12c  Schizophrenia donors; combined cohort with diagnosis and age x diagnosis
#   4. 12d  Leave-one-batch-out and leave-one-donor-out
#
# HOW TO RUN: click Source. Paste everything from "==== 0." down.
# =============================================================================

suppressPackageStartupMessages(library(Matrix))
options(width = 170, warn = 1)
set.seed(20261202)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
OUT <- file.path(SO, "26_ling")
CLK <- "F:/scentropy/ROSMAP/aging_clock"
RO  <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
CT  <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
F <- list(dt     = file.path(OUT, "26c_donor_table.csv"),
          gmap   = file.path(OUT, "26b_ling_clock_gene_map.csv"),
          r_meta = "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds",
          r_ast  = file.path(RO, "aging_clock_per_donor.csv"),
          r_oth  = file.path(RO, "other_celltypes", "other_celltype_per_donor.csv"),
          s_pred = file.path(SO, "16_clock_results", "16_donor_predictions.csv"))
for (ct in CT) F[[paste0("prof_", ct)]] <- file.path(OUT, sprintf("26c_profiles_%s.rds", ct))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)
CLF  <- c(Astrocytes = "Supplementary_Data_5n.csv", Microglia = "Supplementary_Data_5o.csv",
          Oligodendrocytes = "Supplementary_Data_5m.csv", OPCs = "Supplementary_Data_5p.csv")
NCOL <- c(Astrocytes = "n_astrocytes", Microglia = "n_microglia",
          Oligodendrocytes = "n_oligodendrocytes", OPCs = "n_opcs")
MIN_NUC <- 50; NBOOT <- 2000; WIN_W <- 20; MIN_WIN_N <- 10; MIN_Q <- 3; HINGE <- 70
LING_STARTS <- seq(30, 75, 5); ROS_STARTS <- seq(65, 90, 5)

# ---- Helpers ------------------------------------------------------------------
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
read_clock <- function(fname) {
  hits <- list.files(CLK, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) stop("Clock file ", fname, " not found in ", CLK)
  d <- read.csv(hits[1], check.names = FALSE, stringsAsFactors = FALSE)
  isn <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!isn)[1]]])); W <- as.matrix(d[, isn, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  list(b0 = b0, W = W[rowSums(W != 0) > 0, , drop = FALSE])
}
fisher <- function(r, n) { z <- atanh(r); s <- 1 / sqrt(n - 3); c(tanh(z - 1.96 * s), tanh(z + 1.96 * s)) }
sp_rho <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
covmat <- function(d, batch = FALSE, pool_batch = FALSE) {      # sex, PMI, log nuclei (+ batch)
  Z <- cbind(male = as.numeric(d$sex == "Male"), pmi = num(d$pmi), log_n = log(d$n_nuclei))
  if (batch && !all(is.na(d$batch))) {
    b <- as.character(d$batch)
    if (pool_batch) { tb <- table(b); b[b %in% names(tb)[tb < 2]] <- "pooled" }
    if (length(unique(b)) >= 2) {
      B <- model.matrix(~ factor(b))[, -1, drop = FALSE]
      colnames(B) <- paste0("batch", seq_len(ncol(B))); Z <- cbind(Z, B)
    }
  }
  Z
}
fit_term <- function(y, M, term = "age") {               # lm estimate, 95% CI, p
  df <- data.frame(y = y, M, check.names = TRUE); df <- df[complete.cases(df), , drop = FALSE]
  na <- c(est = NA, lo = NA, hi = NA, p = NA, n = nrow(df))
  if (nrow(df) < ncol(df) + 2) return(na)
  f <- lm(y ~ ., data = df); co <- coef(summary(f))
  if (!term %in% rownames(co)) return(na)
  ci <- suppressMessages(confint(f, term))
  c(est = co[term, 1], lo = ci[1], hi = ci[2], p = co[term, 4], n = nrow(df))
}
fast_term <- function(y, M, j = 2) {                     # coefficient j of cbind(1, M), for bootstraps
  X <- cbind(1, M); ok <- complete.cases(X, y)
  if (sum(ok) < ncol(X) + 2) return(NA_real_)
  unname(lm.fit(X[ok, , drop = FALSE], y[ok])$coefficients[j])
}
exp_r <- function(sd_t) {                                # range-restriction reference (Methods)
  v <- c(); for (r in c(0.56, 0.78)) for (s in c(12, 15, 18)) { k <- s * sqrt(1 / r^2 - 1); v <- c(v, 1 / sqrt(1 + (k / sd_t)^2)) }
  range(v)
}
ci_txt <- function(e, lo, hi, dg = 2) ifelse(is.na(e), "-", sprintf(paste0("%.", dg, "f [%.", dg, "f, %.", dg, "f]"), e, lo, hi))

full_range <- function(d, extra = NULL) {                # 12a
  n <- nrow(d)
  st <- suppressWarnings(cor.test(d$pred, d$age, method = "spearman", exact = FALSE))
  pe <- cor.test(d$pred, d$age); rci <- fisher(unname(st$estimate), n)
  sl <- fit_term(d$pred, cbind(age = d$age, extra, covmat(d, batch = TRUE)))
  er <- exp_r(sd(d$age))
  data.frame(n = n, age_sd = sd(d$age), rho = unname(st$estimate), rho_lo = rci[1], rho_hi = rci[2], rho_p = st$p.value,
             r = unname(pe$estimate), r_lo = pe$conf.int[1], r_hi = pe$conf.int[2],
             slope = unname(sl["est"]), slope_lo = unname(sl["lo"]), slope_hi = unname(sl["hi"]),
             slope_p = unname(sl["p"]), slope_n = unname(sl["n"]),
             mae = mean(abs(d$pred - d$age)), mean_error = mean(d$pred - d$age),
             expected_r_low = er[1], expected_r_high = er[2], row.names = NULL)
}
win_one <- function(d, L) {                              # 12b, one window
  w <- d[d$age >= L & d$age < L + WIN_W, , drop = FALSE]
  q <- tabulate(findInterval(w$age, L + c(0, 5, 10, 15)), 4)
  hb <- nrow(w) > 0 && !all(is.na(w$batch))
  out <- data.frame(start = L, end = L + WIN_W, n = nrow(w), q1 = q[1], q2 = q[2], q3 = q[3], q4 = q[4],
                    complete = all(q >= MIN_Q), age_sd = if (nrow(w) > 1) sd(w$age) else NA,
                    age_min = if (nrow(w)) min(w$age) else NA, age_max = if (nrow(w)) max(w$age) else NA,
                    rho = NA, slope = NA, slope_lo = NA, slope_hi = NA, slope_with_batch = NA,
                    mae = NA, mean_error = NA,
                    n_batches = if (hb) length(unique(w$batch)) else NA,
                    max_batch_share = if (hb) max(table(w$batch)) / nrow(w) else NA)
  if (nrow(w) >= MIN_WIN_N) {
    out$rho <- sp_rho(w$pred, w$age)
    s <- fit_term(w$pred, cbind(age = w$age, covmat(w)))
    out$slope <- s[["est"]]; out$slope_lo <- s[["lo"]]; out$slope_hi <- s[["hi"]]
    if (hb) out$slope_with_batch <- fit_term(w$pred, cbind(age = w$age, covmat(w, batch = TRUE, pool_batch = TRUE)))[["est"]]
    out$mae <- mean(abs(w$pred - w$age)); out$mean_error <- mean(w$pred - w$age)
  }
  out
}
windows <- function(d, starts, B = NBOOT) {              # 12b, all windows + bootstrap
  tab <- do.call(rbind, lapply(starts, function(L) win_one(d, L)))
  Zall <- covmat(d); n <- nrow(d)
  res <- array(NA_real_, c(B, length(starts), 3), dimnames = list(NULL, starts, c("rho", "slope", "mae")))
  for (b in seq_len(B)) {
    i <- sample.int(n, n, replace = TRUE); a <- d$age[i]; y <- d$pred[i]; Z <- Zall[i, , drop = FALSE]
    for (k in seq_along(starts)) {
      s <- a >= starts[k] & a < starts[k] + WIN_W
      if (sum(s) < MIN_WIN_N) next
      res[b, k, "rho"]   <- sp_rho(y[s], a[s])
      res[b, k, "slope"] <- fast_term(y[s], cbind(a[s], Z[s, , drop = FALSE]))
      res[b, k, "mae"]   <- mean(abs(y[s] - a[s]))
    }
  }
  for (v in c("rho", "slope", "mae")) {
    qq <- apply(res[, , v, drop = FALSE], 2, quantile, c(.025, .975), na.rm = TRUE)
    tab[[paste0(v, "_boot_lo")]] <- ifelse(is.na(tab[[v]]), NA, qq[1, ])
    tab[[paste0(v, "_boot_hi")]] <- ifelse(is.na(tab[[v]]), NA, qq[2, ])
  }
  tab
}
hinge <- function(d, extra = NULL, B = NBOOT) {          # 12b, change in slope after 70
  M <- cbind(age = d$age, h = pmax(d$age - HINGE, 0), extra, covmat(d, batch = TRUE))
  e <- fit_term(d$pred, M, "h"); a <- fit_term(d$pred, M, "age")
  n <- nrow(d)
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); fast_term(d$pred[i], M[i, , drop = FALSE], j = 3) })
  bs <- bs[!is.na(bs)]
  data.frame(n = n, donors_70_plus = sum(d$age >= HINGE),
             slope_before_70 = a[["est"]], slope_after_70 = a[["est"]] + e[["est"]],
             change = e[["est"]], change_model_lo = e[["lo"]], change_model_hi = e[["hi"]],
             change_boot_lo = unname(quantile(bs, .025)), change_boot_hi = unname(quantile(bs, .975)),
             p_boot = min(1, 2 * min(mean(bs >= 0), mean(bs <= 0))), row.names = NULL)
}
batch_comp <- function(d) {
  a <- anova(lm(age ~ factor(batch), data = d))
  data.frame(n = nrow(d), batches = length(unique(d$batch)),
             kruskal_p = kruskal.test(d$age ~ factor(d$batch))$p.value,
             eta2_age_by_batch = a[1, "Sum Sq"] / sum(a[, "Sum Sq"]), row.names = NULL)
}

# =============================================================================
cat("\n==== 0. CLOCK PREDICTIONS FOR LING DONORS ====\n")
dt <- read.csv(F$dt, stringsAsFactors = FALSE)
gmap <- read.csv(F$gmap, stringsAsFactors = FALSE)
PRED <- list()
for (ct in CT) {
  pr <- readRDS(F[[paste0("prof_", ct)]]); X <- pr$mean_lognorm
  cl <- read_clock(CLF[[ct]])
  g <- gmap[gmap$cell_type == ct & !is.na(gmap$ling_name), c("clock_gene", "ling_name")]
  g <- g[g$clock_gene %in% rownames(cl$W) & g$ling_name %in% colnames(X), ]
  g <- g[!duplicated(g$clock_gene), ]
  w <- rowMeans(abs(cl$W))
  p <- rowMeans(sweep(X[, g$ling_name, drop = FALSE] %*% cl$W[g$clock_gene, , drop = FALSE], 2, cl$b0, "+"))
  m <- match(names(p), dt$Donor)
  d <- data.frame(cell_type = ct, Donor = names(p), pred = unname(p), n_nuclei = dt[[NCOL[[ct]]]][m],
                  age = dt$Age[m], sex = dt$Sex[m], pmi = dt$PMI[m], dx = dt$Schizophrenia[m],
                  batch = dt$batch_primary[m], stringsAsFactors = FALSE)
  d$included <- d$n_nuclei >= MIN_NUC
  PRED[[ct]] <- d
  cat(sprintf("  %-17s %4d clock genes used (%.1f%% of weight) | >= %d nuclei: %3d donors (unaffected %d, schizophrenia %d) | PMI missing: %d\n",
              ct, nrow(g), 100 * sum(w[g$clock_gene]) / sum(w), MIN_NUC, sum(d$included),
              sum(d$included & d$dx == "Unaffected"), sum(d$included & d$dx == "Affected"),
              sum(d$included & is.na(num(d$pmi)))))
}
write.csv(do.call(rbind, PRED), file.path(OUT, "26d_predictions.csv"), row.names = FALSE)
SETS <- list(Unaffected = function(d) d[d$included & d$dx == "Unaffected", ],
             Schizophrenia = function(d) d[d$included & d$dx == "Affected", ],
             Combined = function(d) d[d$included, ])

# =============================================================================
cat("\n==== 1. 12a FULL ADULT RANGE (unaffected donors, primary) ====\n")
A <- do.call(rbind, lapply(CT, function(ct) cbind(cell_type = ct, group = "Unaffected", full_range(SETS$Unaffected(PRED[[ct]])))))
A$rho_p_BH <- p.adjust(A$rho_p, "BH"); A$slope_p_BH <- p.adjust(A$slope_p, "BH")
A$tracks_age <- A$rho > 0 & A$slope > 0 & A$rho_p_BH < 0.05 & A$slope_p_BH < 0.05
for (i in seq_len(nrow(A))) with(A[i, ], cat(sprintf(
  "  %-17s n %3d (age SD %.1f) | rho %s, BH p %.2g | r %s (expected about %.2f-%.2f) | slope %s per year, BH p %.2g | MAE %.1f, mean error %+.1f y | tracks: %s\n",
  cell_type, n, age_sd, ci_txt(rho, rho_lo, rho_hi), rho_p_BH, ci_txt(r, r_lo, r_hi), expected_r_low, expected_r_high,
  ci_txt(slope, slope_lo, slope_hi, 3), slope_p_BH, mae, mean_error, ifelse(tracks_age, "YES", "no"))))
cat("  Reading rule: rho and slope both positive, BH p < 0.05 for both. Oligodendrocyte mean error includes the -5.5 y gene-coverage shift (26b).\n")

# =============================================================================
cat("\n==== 2. 12b AGE WINDOWS ====\n")
cat("  Batch composition over the full range (unaffected donors):\n")
BC <- do.call(rbind, lapply(CT, function(ct) cbind(cell_type = ct, batch_comp(SETS$Unaffected(PRED[[ct]])))))
for (i in seq_len(nrow(BC))) with(BC[i, ], cat(sprintf("    %-17s %d batches | Kruskal-Wallis p %.2g | age variance explained by batch %.1f%%%s\n",
  cell_type, batches, kruskal_p, 100 * eta2_age_by_batch, ifelse(eta2_age_by_batch > 0.10, "  <- above 10%", ""))))

WL <- list()
for (ct in CT) for (gr in c("Unaffected", "Schizophrenia"))
  WL[[length(WL) + 1]] <- cbind(dataset = "Ling", cell_type = ct, group = gr, windows(SETS[[gr]](PRED[[ct]]), LING_STARTS))

# ROSMAP, no pathologic AD (saved predictions; exact ages)
mr <- as.data.frame(readRDS(F$r_meta))
rb <- data.frame(donor = norm_id(mr$projid), msex = num(mr$msex), pmi = num(mr$pmi), stringsAsFactors = FALSE)
rb <- rb[!duplicated(rb$donor), ]
ra <- read.csv(F$r_ast, stringsAsFactors = FALSE); ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL", ]
ra$cell <- "Astrocytes"
ro <- read.csv(F$r_oth, stringsAsFactors = FALSE); ro$cell <- ro$celltype
kp <- c("cell", "donor", "n_cells", "pred", "age_num", "AD")
ros <- rbind(ra[, kp], ro[, kp]); ros$donor <- norm_id(ros$donor)
ros <- merge(ros, rb, by = "donor")
ros <- data.frame(cell_type = ros$cell, Donor = ros$donor, pred = ros$pred, n_nuclei = ros$n_cells,
                  age = num(ros$age_num), sex = ifelse(ros$msex == 1, "Male", "Female"), pmi = ros$pmi,
                  dx = ros$AD, batch = NA_character_, stringsAsFactors = FALSE)
ros <- ros[ros$dx %in% "no" & !is.na(ros$age), ]
for (ct in CT) {
  d <- ros[ros$cell_type == ct, ]
  if (!nrow(d)) { cat("  ROSMAP: no rows for", ct, "\n"); next }
  WL[[length(WL) + 1]] <- cbind(dataset = "ROSMAP", cell_type = ct, group = "No pathologic AD", windows(d, ROS_STARTS))
}
W <- do.call(rbind, WL)
write.csv(W, file.path(OUT, "26d_12b_windows.csv"), row.names = FALSE)

pw <- W[W$dataset == "Ling" & W$group == "Unaffected", ]
cat("\n  Ling, unaffected donors (quarters = donors per 5-year quarter; * = incomplete, < 3 in a quarter):\n")
for (i in seq_len(nrow(pw))) with(pw[i, ], cat(sprintf(
  "    %-17s [%d,%d) n %2d q %2d/%2d/%2d/%2d%s | rho %s | slope %s (with batch %s) | MAE %s | batches %s, largest share %s%s\n",
  cell_type, start, end, n, q1, q2, q3, q4, ifelse(complete, " ", "*"), ci_txt(rho, rho_boot_lo, rho_boot_hi),
  ci_txt(slope, slope_boot_lo, slope_boot_hi, 2), ifelse(is.na(slope_with_batch), "-", sprintf("%.2f", slope_with_batch)),
  ifelse(is.na(mae), "-", sprintf("%.1f", mae)), ifelse(is.na(n_batches), "-", n_batches),
  ifelse(is.na(max_batch_share), "-", sprintf("%.0f%%", 100 * max_batch_share)),
  ifelse(!is.na(max_batch_share) & max_batch_share > 0.40 & n >= MIN_WIN_N, "  <- one batch > 40%", ""))))

cat("\n  Windows complete in both Ling (unaffected) and ROSMAP (no pathologic AD), compared:\n")
rw <- W[W$dataset == "ROSMAP", ]
cmp <- merge(pw, rw, by = c("cell_type", "start", "end"), suffixes = c("_ling", "_ros"))
cmp <- cmp[cmp$complete_ling & cmp$complete_ros, ]
if (!nrow(cmp)) cat("    none\n") else for (i in seq_len(nrow(cmp))) with(cmp[i, ], cat(sprintf(
  "    %-17s [%d,%d) | Ling n %2d, SD %.1f, rho %s, slope %s | ROSMAP n %3d, SD %.1f, rho %s, slope %s\n",
  cell_type, start, end, n_ling, age_sd_ling, ci_txt(rho_ling, rho_boot_lo_ling, rho_boot_hi_ling),
  ci_txt(slope_ling, slope_boot_lo_ling, slope_boot_hi_ling), n_ros, age_sd_ros,
  ci_txt(rho_ros, rho_boot_lo_ros, rho_boot_hi_ros), ci_txt(slope_ros, slope_boot_lo_ros, slope_boot_hi_ros))))
write.csv(cmp, file.path(OUT, "26d_12b_ling_vs_rosmap.csv"), row.names = FALSE)
rq <- unique(rw[, c("cell_type", "start", "end", "n", "q1", "q2", "q3", "q4", "complete")])
cat("  ROSMAP windows and quarter counts:\n")
for (i in seq_len(nrow(rq))) with(rq[i, ], cat(sprintf("    %-17s [%d,%d) n %3d q %3d/%3d/%3d/%3d%s\n",
  cell_type, start, end, n, q1, q2, q3, q4, ifelse(complete, "", "  incomplete"))))

cat("\n  Two-segment test (change in age slope after 70; pre-specified):\n")
H <- do.call(rbind, lapply(CT, function(ct) cbind(cell_type = ct, group = "Unaffected", hinge(SETS$Unaffected(PRED[[ct]])))))
H$p_boot_BH <- p.adjust(H$p_boot, "BH"); H$weakening <- H$change < 0 & H$p_boot_BH < 0.05
for (i in seq_len(nrow(H))) with(H[i, ], cat(sprintf(
  "    %-17s n %3d (%d aged 70+) | slope before 70 %.3f, after %.3f | change %s (bootstrap %.3f to %.3f), BH p %.2g | weakening: %s\n",
  cell_type, n, donors_70_plus, slope_before_70, slope_after_70, ci_txt(change, change_model_lo, change_model_hi, 3),
  change_boot_lo, change_boot_hi, p_boot_BH, ifelse(weakening, "YES", "no"))))

cat("\n  Donors aged >= 70 (slope covariates: sex, PMI, log nuclei):\n")
sea <- read.csv(F$s_pred, stringsAsFactors = FALSE); sea <- sea[sea$dataset == "SEA-AD", ]
O70 <- list()
for (ct in CT) {
  l <- SETS$Unaffected(PRED[[ct]]); l <- l[l$age >= HINGE, ]
  r <- ros[ros$cell_type == ct, ]
  s <- sea[sea$cell_type == ct & num(sea$path_AD) %in% 0, ]
  row <- data.frame(cell_type = ct, ling_n = nrow(l), ling_rho = sp_rho(l$pred, l$age),
                    ling_slope = fit_term(l$pred, cbind(age = l$age, covmat(l)))[["est"]],
                    rosmap_n = nrow(r), rosmap_rho = sp_rho(r$pred, r$age),
                    rosmap_slope = fit_term(r$pred, cbind(age = r$age, covmat(r)))[["est"]],
                    seaad_n = nrow(s), seaad_rho = if (nrow(s) > 3) sp_rho(s$pred, num(s$age_rank)) else NA)
  O70[[ct]] <- row
  cat(sprintf("    %-17s Ling n %2d rho %.2f slope %.2f | ROSMAP n %3d rho %.2f slope %.2f | SEA-AD n %2d rho %.2f (ranked ages, 90+ tied)\n",
              ct, row$ling_n, row$ling_rho, row$ling_slope, row$rosmap_n, row$rosmap_rho, row$rosmap_slope, row$seaad_n, row$seaad_rho))
}
write.csv(do.call(rbind, O70), file.path(OUT, "26d_12b_age70.csv"), row.names = FALSE)

# =============================================================================
cat("\n==== 3. 12c SCHIZOPHRENIA DONORS AND COMBINED COHORT ====\n")
Aa <- do.call(rbind, lapply(CT, function(ct) cbind(cell_type = ct, group = "Schizophrenia", full_range(SETS$Schizophrenia(PRED[[ct]])))))
Aa$rho_p_BH <- p.adjust(Aa$rho_p, "BH"); Aa$slope_p_BH <- p.adjust(Aa$slope_p, "BH")
for (i in seq_len(nrow(Aa))) with(Aa[i, ], cat(sprintf("  Schizophrenia %-17s n %3d | rho %s, BH p %.2g | slope %s, BH p %.2g | MAE %.1f\n",
  cell_type, n, ci_txt(rho, rho_lo, rho_hi), rho_p_BH, ci_txt(slope, slope_lo, slope_hi, 3), slope_p_BH, mae)))
C <- list(); Hc <- list()
for (ct in CT) {
  d <- SETS$Combined(PRED[[ct]]); s <- as.numeric(d$dx == "Affected")
  fr <- full_range(d, extra = cbind(scz = s))
  ix <- fit_term(d$pred, cbind(age = d$age, scz = s, age_x_scz = d$age * s, covmat(d, batch = TRUE)), "age_x_scz")
  C[[ct]] <- cbind(cell_type = ct, group = "Combined", fr, interaction = ix[["est"]], interaction_lo = ix[["lo"]],
                   interaction_hi = ix[["hi"]], interaction_p = ix[["p"]])
  Hc[[ct]] <- cbind(cell_type = ct, group = "Combined", hinge(d, extra = cbind(scz = s)))
}
C <- do.call(rbind, C); Hc <- do.call(rbind, Hc)
for (i in seq_len(nrow(C))) with(C[i, ], cat(sprintf(
  "  Combined %-17s n %3d | slope (diagnosis adjusted) %s | age x schizophrenia %s, p %.2g | change after 70 %.3f (bootstrap %.3f to %.3f)\n",
  cell_type, n, ci_txt(slope, slope_lo, slope_hi, 3), ci_txt(interaction, interaction_lo, interaction_hi, 3), interaction_p,
  Hc$change[i], Hc$change_boot_lo[i], Hc$change_boot_hi[i])))

# =============================================================================
cat("\n==== 4. 12d SENSITIVITY (unaffected donors) ====\n")
S <- list()
for (ct in CT) {
  d <- SETS$Unaffected(PRED[[ct]])
  lobo <- vapply(sort(unique(d$batch)), function(b) {
    x <- d[d$batch != b, ]; fit_term(x$pred, cbind(age = x$age, covmat(x, batch = TRUE)))[["est"]] }, numeric(1))
  base <- A[A$cell_type == ct, ]
  lodo <- t(vapply(seq_len(nrow(d)), function(i) { x <- d[-i, ]
    c(sp_rho(x$pred, x$age), fit_term(x$pred, cbind(age = x$age, covmat(x, batch = TRUE)))[["est"]]) }, numeric(2)))
  S[[ct]] <- data.frame(cell_type = ct, slope = base$slope, lobo_min = min(lobo, na.rm = TRUE), lobo_max = max(lobo, na.rm = TRUE),
                        rho = base$rho, lodo_max_rho_change = max(abs(lodo[, 1] - base$rho), na.rm = TRUE),
                        lodo_max_slope_change = max(abs(lodo[, 2] - base$slope), na.rm = TRUE))
  with(S[[ct]], cat(sprintf("  %-17s slope %.3f | leave one batch out %.3f to %.3f | leave one donor out: largest change in rho %.3f, in slope %.3f\n",
                            cell_type, slope, lobo_min, lobo_max, lodo_max_rho_change, lodo_max_slope_change)))
}

write.csv(rbind(A[, intersect(names(A), names(Aa))], Aa[, intersect(names(A), names(Aa))]),
          file.path(OUT, "26d_12a_full_range.csv"), row.names = FALSE)
write.csv(rbind(cbind(H[, setdiff(names(H), c("p_boot_BH", "weakening"))]), Hc), file.path(OUT, "26d_12b_two_segment.csv"), row.names = FALSE)
write.csv(H, file.path(OUT, "26d_12b_two_segment_primary.csv"), row.names = FALSE)
write.csv(BC, file.path(OUT, "26d_12b_batch_composition.csv"), row.names = FALSE)
write.csv(C, file.path(OUT, "26d_12c_combined.csv"), row.names = FALSE)
write.csv(do.call(rbind, S), file.path(OUT, "26d_12d_sensitivity.csv"), row.names = FALSE)
cat("\nClocks tracking age across adulthood (eligible for 12e):",
    if (any(A$tracks_age)) paste(A$cell_type[A$tracks_age], collapse = ", ") else "none", "\n")
cat("Saved to:", OUT, "\n")
