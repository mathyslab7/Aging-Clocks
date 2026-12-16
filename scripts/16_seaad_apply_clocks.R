# =============================================================================
# 16_seaad_apply_clocks.R
# =============================================================================
# SEA-AD replication, step 3: applies the four glial clocks and runs the
# pre-specified tests T1-T8 from SEA-AD_analysis_plan_v1.md.
#
# Clock application is copied from the ROSMAP scripts (06/09):
#   - Muralidharan et al. 2025 bootstrapped-pseudobulk clocks:
#     5n astrocytes, 5o microglia, 5m oligodendrocytes, 5p OPCs
#   - predicted age = mean of the 5 fold models
#   - clock genes absent from the data contribute 0
#   - clock genes matched to SEA-AD genes by Ensembl ID (16a_clock_gene_map.csv;
#     run 16a_map_clock_genes.R first)
#   - age gap = residual of predicted age on age band (ages capped at 90+)
#   - covariates: age band, sex, PMI, log nuclei count (+ education for cognition)
#
# Tests: T1 age tracking (no pathologic AD) | T2 lifespan test with Reference
# donors | T3 pathologic AD | T4 Braak | T5 cognition (CASI) | T6 T5 + Braak +
# Thal | T7 the clock authors' High-AD comparison | T8 astrocyte gene breakdown.
# T3-T6: Freedman-Lane permutation p (5,000) and leave-one-donor-out.
# Pooled ROSMAP + SEA-AD estimates (T9) and the sensitivity analyses come next,
# in script 17.
#
# Runs in about 2-5 minutes.
# HOW TO RUN: click Source. Paste everything from "==== GATE" down.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
options(width = 160)
set.seed(2026)

SEA_DIR   <- "F:/SEA_AD_Aging_Clock/outputs"
PROF_RDS  <- file.path(SEA_DIR, "15b_donor_profiles_relabeled", "15b_donor_profiles.rds")
LAB_CSV   <- file.path(SEA_DIR, "15b_donor_profiles_relabeled", "15b_library_labels.csv")
META_RDS  <- file.path(SEA_DIR, "14_library_to_donor", "14_library_to_donor.rds")
BATCH_CSV <- file.path(SEA_DIR, "15_donor_profiles", "15_library_batches.csv")
CLOCK_DIR <- "F:/scentropy/ROSMAP/aging_clock"
ROSMAP_BREAKDOWN_DIR <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched/gene_breakdown"   # ROSMAP re-run (ID-matched)
OUT_DIR   <- file.path(SEA_DIR, "16_clock_results")
MAP_CSV   <- file.path(SEA_DIR, "16a_clock_gene_map", "16a_clock_gene_map.csv")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CLOCKS   <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
              Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
CT_NAME  <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
MIN_NUCLEI         <- 50
MAX_MISSING_WEIGHT <- 0.02   # gate: share of clock weight on genes absent from SEA-AD
N_PERM <- 5000
N_BOOT <- 2000
REACTIVE_GENES <- c("GFAP", "VIM", "CD44", "SERPINA3", "CHI3L1", "OSMR")
COVS <- "age_group + sex + pmi + log_n"

for (f in c(PROF_RDS, LAB_CSV, META_RDS, BATCH_CSV)) if (!file.exists(f)) stop("Missing: ", f)
if (!dir.exists(CLOCK_DIR)) stop("Missing clock folder: ", CLOCK_DIR)
if (!file.exists(MAP_CSV)) stop("Run 16a_map_clock_genes.R first (missing ", MAP_CSV, ")")
gmap <- read.csv(MAP_CSV, stringsAsFactors = FALSE)

# ---- Helpers -----------------------------------------------------------------
find_clock <- function(fname) {
  pat  <- paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$")
  hits <- list.files(CLOCK_DIR, pattern = pat, recursive = TRUE, full.names = TRUE)
  if (!length(hits)) stop("Clock file ", fname, " not found anywhere under ", CLOCK_DIR)
  hits[1]
}
read_clock <- function(path) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  num <- vapply(d, is.numeric, logical(1))
  if (sum(num) != 5) stop(basename(path), ": expected 5 numeric fold columns, found ",
                          sum(num), " (columns: ", paste(names(d), collapse = ", "), ")")
  nm <- trimws(as.character(d[[which(!num)[1]]]))
  W  <- as.matrix(d[, num, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  if (sum(ic) != 1) stop(basename(path), ": expected exactly one intercept row")
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  if (anyDuplicated(rownames(W))) stop(basename(path), ": duplicate gene names")
  mon <- "(jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)"
  datey <- grepl(paste0("^[0-9]{1,2}-", mon, "$|^", mon, "-[0-9]{1,2}$"), rownames(W),
                 ignore.case = TRUE)
  if (any(datey)) stop(basename(path), ": gene names look like Excel dates: ",
                       paste(head(rownames(W)[datey]), collapse = ", "))
  W <- W[rowSums(W != 0) > 0, , drop = FALSE]          # clock genes = non-zero weight
  list(b0 = b0, W = W, path = path)
}
remap_W <- function(W) {          # clock gene names -> SEA-AD gene names (via Ensembl ID)
  new <- gmap$seaad_rowname[match(rownames(W), gmap$clock_gene)]
  new[is.na(new)] <- paste0("UNMAPPED:", rownames(W)[is.na(new)])
  rowsum(W, new)
}
prep <- function(data, vars) droplevels(data[complete.cases(data[, vars, drop = FALSE]), ,
                                             drop = FALSE])
fit_term <- function(fml, data, term) {
  f  <- lm(as.formula(fml), data = data)
  cf <- summary(f)$coefficients
  if (!term %in% rownames(cf))
    return(list(beta = NA, se = NA, ci_low = NA, ci_high = NA, p = NA, n = nobs(f)))
  ci <- suppressMessages(confint(f, term))
  list(beta = cf[term, 1], se = cf[term, 2], ci_low = ci[1], ci_high = ci[2],
       p = cf[term, 4], n = nobs(f))
}
fl_perm <- function(fml, data, term) {                  # Freedman-Lane permutation p
  fml <- as.formula(fml)
  mf <- model.frame(fml, data); y <- model.response(mf)
  X  <- model.matrix(fml, mf); j <- match(term, colnames(X))
  if (is.na(j)) return(NA_real_)
  fz <- lm.fit(X[, -j, drop = FALSE], y)
  r <- fz$residuals; yhat <- y - r
  XtXi <- solve(crossprod(X)); A <- XtXi %*% t(X)
  tst <- function(Y) {
    B <- A %*% Y; R <- Y - X %*% B
    B[j, ] / sqrt(colSums(R^2) / (nrow(X) - ncol(X)) * XtXi[j, j])
  }
  t_obs <- tst(matrix(y, ncol = 1))
  Yp <- yhat + matrix(r[replicate(N_PERM, sample.int(length(r)))], nrow = length(r))
  (1 + sum(abs(tst(Yp)) >= abs(t_obs))) / (N_PERM + 1)
}
lodo <- function(fml, data, term) {                     # leave-one-donor-out
  res <- t(vapply(seq_len(nrow(data)), function(i) {
    r <- fit_term(fml, droplevels(data[-i, , drop = FALSE]), term); c(r$beta, r$p)
  }, numeric(2)))
  list(lodo_n_lose = sum(res[, 2] >= 0.05, na.rm = TRUE),
       lodo_beta_min = min(res[, 1], na.rm = TRUE), lodo_beta_max = max(res[, 1], na.rm = TRUE))
}
boot_rho <- function(x, y) {
  b <- replicate(N_BOOT, { i <- sample.int(length(x), replace = TRUE)
                           suppressWarnings(cor(x[i], y[i], method = "spearman")) })
  quantile(b, c(0.025, 0.975), na.rm = TRUE)
}
row_of <- function(ct, test, what, expected = NA, r = list(), p_perm = NA, lo = list()) {
  g <- function(x, k) if (!is.null(x[[k]])) x[[k]] else NA
  data.frame(cell_type = CT_NAME[[ct]], test = test, what = what, expected = expected,
             estimate = g(r, "beta"), se = g(r, "se"), ci_low = g(r, "ci_low"),
             ci_high = g(r, "ci_high"), p = g(r, "p"), n = g(r, "n"), p_perm = p_perm,
             lodo_n_lose = g(lo, "lodo_n_lose"), lodo_beta_min = g(lo, "lodo_beta_min"),
             lodo_beta_max = g(lo, "lodo_beta_max"), stringsAsFactors = FALSE)
}

# ---- Donor data ----------------------------------------------------------------
prof <- readRDS(PROF_RDS)
m14  <- readRDS(META_RDS)
dn   <- m14$donors
dn$age_rank  <- ifelse(dn$age_90plus, 90, dn$age_num)
dn$age_group <- factor(ifelse(dn$age_90plus, "90+",
                       ifelse(dn$age_num >= 85, "85-89",
                       ifelse(dn$age_num >= 80, "80-84", "<80"))),
                       levels = c("<80", "80-84", "85-89", "90+"))
dn$path_AD <- as.numeric(dn$path_AD)
batches <- read.csv(BATCH_CSV, stringsAsFactors = FALSE)
lab15b  <- read.csv(LAB_CSV, check.names = FALSE, stringsAsFactors = FALSE)
ref_ids <- dn$donor_id[dn$dataset == "Reference"]

rows <- list(); donor_out <- list(); gate <- list(); t8_out <- NULL; t8_genes <- NULL

for (ct in names(CLOCKS)) {
  cl <- read_clock(find_clock(CLOCKS[[ct]]))
  cl$W <- remap_W(cl$W)
  genes_all <- rownames(cl$W)
  found <- intersect(genes_all, prof$genes)
  miss  <- setdiff(genes_all, prof$genes)
  aw <- abs(cl$W)
  share_miss <- mean(colSums(aw[miss, , drop = FALSE]) / colSums(aw))
  passed <- share_miss <= MAX_MISSING_WEIGHT
  via_check <- !passed && exists("GATE_OVERRIDE") && ct %in% GATE_OVERRIDE   # set by script 17
  passed <- passed || via_check
  top_miss <- if (length(miss)) paste(head(miss[order(-rowMeans(aw[miss, , drop = FALSE]))], 8),
                                      collapse = ", ") else ""
  gate[[ct]] <- data.frame(cell_type = CT_NAME[[ct]], clock_file = basename(cl$path),
                           clock_genes = length(genes_all), found = length(found),
                           missing = length(miss), weight_missing_pct = round(100 * share_miss, 2),
                           gate = ifelse(via_check, "PASS (training-donor check)", ifelse(passed, "PASS", "FAIL")),
                           top_missing = top_miss)

  keep <- prof$n_cells[, ct] >= MIN_NUCLEI
  X <- prof$profiles[[ct]][keep, , drop = FALSE]
  P <- sweep(X[, found, drop = FALSE] %*% cl$W[found, , drop = FALSE], 2, cl$b0, "+")
  d <- data.frame(donor_id = rownames(X), pred = rowMeans(P),
                  n_nuclei = prof$n_cells[keep, ct], stringsAsFactors = FALSE)
  d <- merge(d, dn, by = "donor_id")
  d$log_n <- log(d$n_nuclei)
  sea <- d$dataset == "SEA-AD"
  d$gap <- NA_real_
  d$gap[sea] <- residuals(lm(pred ~ age_group, data = d[sea, ], na.action = na.exclude))
  donor_out[[ct]] <- data.frame(cell_type = CT_NAME[[ct]],
                                d[, c("donor_id", "dataset", "age_raw", "age_rank", "sex",
                                      "adnc", "path_AD", "braak", "dementia", "casi",
                                      "n_nuclei", "pred", "gap")])
  if (!passed) next
  dS <- d[sea, ]

  # T1: age tracking without pathologic AD
  d1 <- dS[dS$path_AD %in% 0, ]
  for (k in 1:2) {
    dd <- if (k == 1) d1 else d1[d1$dementia %in% FALSE, ]
    rho <- cor(dd$pred, dd$age_rank, method = "spearman"); ci <- boot_rho(dd$pred, dd$age_rank)
    p <- suppressWarnings(cor.test(dd$pred, dd$age_rank, method = "spearman", exact = FALSE)$p.value)
    rows[[length(rows) + 1]] <- row_of(ct, if (k == 1) "T1" else "T1_sens",
      if (k == 1) "Spearman rho, predicted vs actual age, no pathologic AD"
      else "Same, also excluding dementia", "+",
      list(beta = rho, ci_low = ci[1], ci_high = ci[2], p = p, n = nrow(dd)))
  }

  # T2: lifespan test with the Reference donors
  d2 <- d[(sea & d$path_AD %in% 0) | d$dataset == "Reference", ]
  is_ref <- d2$dataset == "Reference"
  if (sum(is_ref) >= 2) {
    rho2 <- cor(d2$pred, d2$age_rank, method = "spearman")
    p2a  <- suppressWarnings(cor.test(d2$pred, d2$age_rank, method = "spearman",
                                      exact = FALSE)$p.value)
    rows[[length(rows) + 1]] <- row_of(ct, "T2a", "Spearman rho, predicted vs actual age, incl. Reference",
                                       "+", list(beta = rho2, p = p2a, n = nrow(d2)))
    obs  <- mean(d2$pred[!is_ref]) - mean(d2$pred[is_ref])
    cmb  <- combn(nrow(d2), sum(is_ref))
    null <- apply(cmb, 2, function(i) mean(d2$pred[-i]) - mean(d2$pred[i]))
    rows[[length(rows) + 1]] <- row_of(ct, "T2b",
      sprintf("Predicted age, old non-AD minus Reference (real age difference %.0f y)",
              mean(d2$age_rank[!is_ref]) - mean(d2$age_rank[is_ref])), "+",
      list(beta = obs, p = mean(null >= obs), n = nrow(d2)))
  }

  # T3-T6
  d34 <- list(T3 = prep(dS, c("gap", "path_AD", "age_group", "sex", "pmi", "log_n")),
              T4 = prep(dS, c("gap", "braak", "age_group", "sex", "pmi", "log_n")))
  d56 <- prep(dS, c("casi", "gap", "braak", "thal", "age_group", "sex", "pmi", "log_n",
                    "education", "casi_interval"))
  d56$gap_z <- as.numeric(scale(d56$gap))
  tests <- list(
    T3 = list(fml = paste("gap ~ path_AD +", COVS), term = "path_AD", exp = "+",
              what = "Age gap (y), pathologic AD vs not", data = d34$T3),
    T4 = list(fml = paste("gap ~ braak +", COVS), term = "braak", exp = "+",
              what = "Age gap (y) per Braak stage", data = d34$T4),
    T5 = list(fml = paste("casi ~ gap_z +", COVS, "+ education + casi_interval"),
              term = "gap_z", exp = "-", what = "CASI per SD age gap", data = d56),
    T6 = list(fml = paste("casi ~ gap_z + braak + thal +", COVS, "+ education + casi_interval"),
              term = "gap_z", exp = "-", what = "CASI per SD age gap, + Braak + Thal", data = d56))
  for (tn in names(tests)) {
    tt <- tests[[tn]]
    r  <- fit_term(tt$fml, tt$data, tt$term)
    pp <- fl_perm(tt$fml, tt$data, tt$term)
    lo <- if (!is.na(r$p) && r$p < 0.05) lodo(tt$fml, tt$data, tt$term) else list()
    rows[[length(rows) + 1]] <- row_of(ct, tn, tt$what, tt$exp, r, pp, lo)
  }

  # T7: the clock authors' High-AD vs control comparison
  for (k in 1:3) {
    ctrl <- if (k == 2) "Not AD" else c("Not AD", "Low")
    d7 <- dS[dS$adnc %in% c(ctrl, "High"), ]
    d7$high <- as.numeric(d7$adnc == "High")
    fml <- paste("gap ~ high + age_group + sex + pmi + pH", if (k == 3) "+ braak" else "")
    d7 <- prep(d7, c("gap", "high", "age_group", "sex", "pmi", "pH", if (k == 3) "braak"))
    r <- fit_term(fml, d7, "high")
    lo <- if (!is.na(r$p) && r$p < 0.05) lodo(fml, d7, "high") else list()
    rows[[length(rows) + 1]] <- row_of(ct, c("T7", "T7_sens", "T7_braak")[k],
      c("Age gap (y), High-AD vs Not AD/Low (authors' covariates)",
        "Same, controls = Not AD only", "Same as T7, + Braak")[k], "+", r, NA, lo)
  }

  # T8: astrocyte gene breakdown
  if (ct == "Ast") {
    d4 <- d34$T4
    Xg <- X[d4$donor_id, found, drop = FALSE]
    des <- model.matrix(as.formula(paste("~ braak +", COVS)), d4)
    slope <- qr.coef(qr(des), Xg)["braak", ]
    slope[is.na(slope)] <- 0
    contrib <- rowMeans(cl$W[found, , drop = FALSE]) * slope
    total <- sum(contrib)
    ord <- names(sort(contrib * sign(total), decreasing = TRUE))
    top10 <- head(ord, 10)
    rg <- intersect(REACTIVE_GENES, colnames(X))
    react <- rowMeans(scale(X[d4$donor_id, rg, drop = FALSE]), na.rm = TRUE)
    rcor <- apply(Xg, 2, function(v) suppressWarnings(cor(v, react)))
    removed <- union(intersect(rg, found), names(rcor)[which(rcor >= 0.5)])
    t8_genes <- data.frame(gene = names(contrib), weight = rowMeans(cl$W[found, , drop = FALSE]),
                           braak_slope = slope, contribution = contrib,
                           share = contrib / total, r_reactive = rcor[names(contrib)])
    t8_genes <- t8_genes[order(-t8_genes$contribution * sign(total)), ]
    t8_out <- list(total = total, top10 = top10, share10 = sum(contrib[top10]) / total,
                   n_for_half = which(cumsum(contrib[ord]) / total >= 0.5)[1],
                   fkbp5_share = if ("FKBP5" %in% names(contrib)) contrib[["FKBP5"]] / total else NA,
                   fkbp5_rank = match("FKBP5", ord), n_removed = length(removed),
                   remaining_after_reactive = sum(contrib[setdiff(names(contrib), removed)]) / total)
    ros <- NULL
    if (dir.exists(ROSMAP_BREAKDOWN_DIR)) {
      for (f in list.files(ROSMAP_BREAKDOWN_DIR, "\\.csv$", full.names = TRUE)) {
        h <- tryCatch(read.csv(f, nrows = 3, check.names = FALSE), error = function(e) NULL)
        if (is.null(h)) next
        gcol <- grep("^gene", names(h), ignore.case = TRUE, value = TRUE)[1]
        ccol <- grep("contrib.*braak|braak.*contrib", names(h), ignore.case = TRUE, value = TRUE)[1]
        if (is.na(ccol)) ccol <- grep("contrib", names(h), ignore.case = TRUE, value = TRUE)[1]
        if (!is.na(gcol) && !is.na(ccol)) {
          full <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
          ros <- data.frame(gene = full[[gcol]], contrib = suppressWarnings(as.numeric(full[[ccol]])))
          ros <- ros[!is.na(ros$contrib) & !duplicated(ros$gene), ]
          t8_out$rosmap_file <- paste0(basename(f), " [", gcol, " / ", ccol, "]")
          break
        }
      }
    }
    if (!is.null(ros)) {
      ros_top10 <- head(ros$gene[order(-ros$contrib * sign(sum(ros$contrib)))], 10)
      common <- intersect(ros$gene, names(contrib))
      ct8 <- suppressWarnings(cor.test(contrib[common], ros$contrib[match(common, ros$gene)],
                                       method = "spearman", exact = FALSE))
      t8_out$rosmap_top10 <- ros_top10
      t8_out$share_rosmap_top10 <- sum(contrib[intersect(ros_top10, names(contrib))]) / total
      t8_out$rho_between_cohorts <- unname(ct8$estimate); t8_out$p_between <- ct8$p.value
    }
  }
}

# ---- Assemble -------------------------------------------------------------------
gate_tab <- do.call(rbind, gate)
if (!length(rows)) {
  print(gate_tab, row.names = FALSE)
  stop("No cell type passed the missing-gene gate, so no tests were run. Paste the table above to Claude.")
}
res <- do.call(rbind, rows)
res$p_BH <- NA_real_
for (cn in unique(res$cell_type)) {
  i <- res$cell_type == cn & res$test %in% c("T3", "T4", "T5", "T6")
  res$p_BH[i] <- p.adjust(res$p[i], "BH")
}
res$p_BH_across_celltypes <- NA_real_
for (tn in c("T5", "T6")) { i <- res$test == tn; res$p_BH_across_celltypes[i] <- p.adjust(res$p[i], "BH") }
sgn <- ifelse(res$expected == "+", 1, -1)
padj <- ifelse(is.na(res$p_BH), res$p, res$p_BH)
res$call <- ifelse(is.na(res$estimate), "not run",
            ifelse(sign(res$estimate) != sgn, "opposite to expected",
            ifelse(padj < 0.05, "expected direction, significant", "expected direction, n.s.")))
pa <- do.call(rbind, donor_out)
write.csv(gate_tab, file.path(OUT_DIR, "16_gate.csv"), row.names = FALSE)
write.csv(res, file.path(OUT_DIR, "16_results_table.csv"), row.names = FALSE)
write.csv(pa, file.path(OUT_DIR, "16_donor_predictions.csv"), row.names = FALSE)
if (!is.null(t8_genes)) write.csv(t8_genes, file.path(OUT_DIR, "16_T8_astrocyte_gene_contributions.csv"),
                                  row.names = FALSE)

glial_libs <- lab15b$library[rowSums(lab15b[, c("Ast", "Mic", "Oli", "Opc")]) > 0]
bt <- batches[batches$library %in% glial_libs, ]
bt$is_ref <- bt$donor_id %in% ref_ids
ov <- do.call(rbind, lapply(which(bt$is_ref), function(i) data.frame(
  library = bt$library[i], donor_id = bt$donor_id[i], libraryBatch = bt$libraryBatch[i],
  seaad_libs_same_libraryBatch = sum(!bt$is_ref & bt$libraryBatch %in% bt$libraryBatch[i]),
  sequencingBatch = bt$sequencingBatch[i],
  seaad_libs_same_seqBatch = sum(!bt$is_ref & bt$sequencingBatch %in% bt$sequencingBatch[i]))))
if (!is.null(ov)) write.csv(ov, file.path(OUT_DIR, "16_reference_batch_overlap.csv"), row.names = FALSE)

# ---- Figures --------------------------------------------------------------------
pa <- pa[pa$cell_type %in% gate_tab$cell_type[gate_tab$gate != "FAIL"], ]
pa$group <- ifelse(pa$dataset == "Reference", "Reference donors (29-50)",
            ifelse(pa$path_AD %in% 1, "SEA-AD, pathologic AD", "SEA-AD, no pathologic AD"))
pa$age_plot <- ifelse(pa$age_raw == "90+", 92, suppressWarnings(as.numeric(pa$age_raw)))
g1 <- ggplot(pa, aes(age_plot, pred, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_point(alpha = 0.8, size = 1.8) +
  facet_wrap(~ cell_type, scales = "free_y") +
  scale_x_continuous(breaks = c(30, 40, 50, 60, 70, 80, 92),
                     labels = c("30", "40", "50", "60", "70", "80", "90+")) +
  labs(x = "Age at death", y = "Clock-predicted age", colour = NULL,
       subtitle = "Dashed line: predicted = actual") +
  theme_classic(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "fig1_predicted_vs_actual_age.png"), g1, width = 9, height = 7.5, dpi = 200)
g2 <- ggplot(pa[pa$dataset == "SEA-AD" & !is.na(pa$braak) & !is.na(pa$gap), ],
             aes(factor(braak), gap)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  facet_wrap(~ cell_type, scales = "free_y") +
  labs(x = "Braak stage", y = "Age gap (years)") + theme_classic(base_size = 12)
ggsave(file.path(OUT_DIR, "fig2_age_gap_by_braak.png"), g2, width = 9, height = 7, dpi = 200)
f3 <- res[res$test %in% c("T3", "T4", "T7") & !is.na(res$estimate), ]
if (nrow(f3)) {
  g3 <- ggplot(f3, aes(cell_type, estimate, ymin = ci_low, ymax = ci_high)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_pointrange() + coord_flip() + facet_wrap(~ what, scales = "free_x", ncol = 1) +
    labs(x = NULL, y = "Estimate (95% CI)") + theme_classic(base_size = 12)
  ggsave(file.path(OUT_DIR, "fig3_pathology_effects.png"), g3, width = 7, height = 7.5, dpi = 200)
}
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

# ---- Summary -----------------------------------------------------------------------
fmt <- function(x, k = 3) ifelse(is.na(x), "", formatC(x, digits = k, format = "g"))
show <- function(tests) {
  s <- res[res$test %in% tests, ]
  if (!nrow(s)) return(invisible())
  print(data.frame(cell = s$cell_type, test = s$test, est = round(s$estimate, 2),
                   ci = ifelse(is.na(s$ci_low), "", sprintf("[%.2f, %.2f]", s$ci_low, s$ci_high)),
                   p = fmt(s$p), p_perm = fmt(s$p_perm), p_BH = fmt(s$p_BH), n = s$n,
                   LODO_lose = s$lodo_n_lose, call = s$call), row.names = FALSE)
}
cat("\n==== GATE (clock genes missing from SEA-AD) ====\n")
print(gate_tab[, c("cell_type", "clock_genes", "found", "missing", "weight_missing_pct", "gate")],
      row.names = FALSE)
if (any(gate_tab$gate == "FAIL")) cat("FAILED cell types were not tested. Top missing genes:\n",
  paste(gate_tab$cell_type, gate_tab$top_missing, sep = ": ", collapse = "\n "), "\n")
cat("\n==== PREDICTED AGE (mean) BY GROUP ====\n")
print(round(tapply(pa$pred, list(pa$cell_type, pa$group), mean), 1))
cat("\n==== T1 / T2: does the clock track age? ====\n"); show(c("T1", "T1_sens", "T2a", "T2b"))
for (r in which(res$test == "T2b")) cat(" ", res$cell_type[r], ":", res$what[r], "\n")
cat("\nReference libraries vs SEA-AD batches:\n"); if (!is.null(ov)) print(ov, row.names = FALSE)
cat("\n==== T3-T6: pathology and cognition ====\n"); show(c("T3", "T4", "T5", "T6"))
cat("BH across cell types, T5/T6:\n")
print(res[res$test %in% c("T5", "T6"), c("cell_type", "test", "p_BH_across_celltypes")], row.names = FALSE)
cat("\n==== T7: clock authors' High-AD comparison ====\n"); show(c("T7", "T7_sens", "T7_braak"))
if (!is.null(t8_out)) {
  cat("\n==== T8: astrocyte gene breakdown (Braak) ====\n")
  cat(sprintf("Total Braak effect %.3f y/stage (should equal T4 astrocytes)\n", t8_out$total))
  cat("SEA-AD top 10:", paste(t8_out$top10, collapse = ", "), "\n")
  cat(sprintf("Top 10 share %.0f%% | genes needed for half: %s | FKBP5 share %.1f%%, rank %s\n",
              100 * t8_out$share10, t8_out$n_for_half, 100 * t8_out$fkbp5_share, t8_out$fkbp5_rank))
  cat(sprintf("Reactive genes removed: %d | Braak effect remaining: %.0f%%\n",
              t8_out$n_removed, 100 * t8_out$remaining_after_reactive))
  if (!is.null(t8_out$rosmap_file)) {
    cat("ROSMAP breakdown used:", t8_out$rosmap_file, "\n")
    cat("ROSMAP top 10:", paste(t8_out$rosmap_top10, collapse = ", "), "\n")
    cat(sprintf("Share of SEA-AD effect from ROSMAP's top 10: %.0f%% | between-cohort rho %.2f, p %s\n",
                100 * t8_out$share_rosmap_top10, t8_out$rho_between_cohorts, fmt(t8_out$p_between)))
  } else cat("ROSMAP gene breakdown CSV not found in", ROSMAP_BREAKDOWN_DIR, "(comparison skipped)\n")
}
cat("\nSaved to:", OUT_DIR, "\n")
