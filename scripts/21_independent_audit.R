# =============================================================================
# 21_independent_audit.R
# =============================================================================
# Re-derives every number we plan to report from the most basic saved inputs
# (183 per-library files, donor metadata, clock files, saved ROSMAP inputs),
# with code written separately from scripts 14-20: its own clock reader, its
# own regression (normal equations, not lm), its own pooling, and its own
# Ensembl-ID checks. Compares each against the saved results.
#
# Changes nothing. About 5-10 minutes (reading 183 small files and the
# Ensembl 93 annotation). Each check prints PASS / FAIL / ERROR and the audit
# continues after a failure.
#
# HOW TO RUN: click Source. Paste everything from "==== AUDIT SUMMARY" down.
# =============================================================================

suppressPackageStartupMessages(library(Matrix))
options(width = 170)

SEA <- "F:/SEA_AD_Aging_Clock"; SO <- file.path(SEA, "outputs")
ROS <- "F:/scentropy/ROSMAP";   RO <- file.path(ROS, "outputs", "aging_clock_id_matched")
P <- list(
  map14   = file.path(SO, "14_library_to_donor", "14_library_to_donor.rds"),
  lib15b  = file.path(SO, "15b_donor_profiles_relabeled", "per_library"),
  prof15b = file.path(SO, "15b_donor_profiles_relabeled", "15b_donor_profiles.rds"),
  map16a  = file.path(SO, "16a_clock_gene_map", "16a_clock_gene_map.csv"),
  gate16  = file.path(SO, "16_clock_results", "16_gate.csv"),
  pred16  = file.path(SO, "16_clock_results", "16_donor_predictions.csv"),
  res16   = file.path(SO, "16_clock_results", "16_results_table.csv"),
  t8_16   = file.path(SO, "16_clock_results", "16_T8_astrocyte_gene_contributions.csv"),
  sens17  = file.path(SO, "17_checks_pooled_sensitivity", "17_sensitivity.csv"),
  train17 = file.path(SO, "17_checks_pooled_sensitivity", "17_training_check.csv"),
  pool17  = file.path(SO, "17_pooled_rerun", "17_pooled_T9.csv"),
  t8_17   = file.path(SO, "17_pooled_rerun", "17_T8_contributions_both_cohorts.csv"),
  cop20   = file.path(SO, "20_copathology", "20_copathology_models.csv"),
  cop20p  = file.path(SO, "20_copathology", "20_copathology_pooled.csv"),
  indiv   = file.path(SEA, "data", "metadata", "SEA-AD_individual_metadata.csv"),
  counts  = file.path(SEA, "data", "DLPFC", "counts"),
  clk_or  = file.path(ROS, "aging_clock"),
  clk_id  = file.path(ROS, "aging_clock_id_matched"),
  r_meta  = file.path(ROS, "Astrocyte_donor_metadata.rds"),
  r_slope = file.path(ROS, "outputs", "metadata", "Ast_donor_meta_with_CR.csv"),
  radc    = "F:/ROSMAP_data/dataset_652_basic_04-23-2020.csv",
  gtf93   = file.path(SO, "19_rosmap_gene_matching", "Homo_sapiens.GRCh38.93.gtf.gz"),
  r_a_res = file.path(RO, "aging_clock_results.csv"),
  r_a_don = file.path(RO, "aging_clock_per_donor.csv"),
  r_a_in  = file.path(RO, "clock_input_mean_lognorm.rds"),
  r_o_res = file.path(RO, "other_celltypes", "other_celltype_results.csv"),
  r_o_don = file.path(RO, "other_celltypes", "other_celltype_per_donor.csv"),
  r_o_in  = file.path(RO, "other_celltypes", "inputs"),
  r_t8    = file.path(RO, "gene_breakdown", "clock_gene_contributions.csv"))
miss <- names(P)[!file.exists(unlist(P))]
if (length(miss)) stop("Missing:\n  ", paste(unlist(P[miss]), collapse = "\n  "))
OUT <- file.path(SO, "21_audit"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CL <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
        Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
CT <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
TOL_B <- 1e-6; TOL_P <- 1e-4

# ---- Helpers (written for this audit) ---------------------------------------------
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fct <- function(x) { x <- trimws(as.character(x)); x[x %in% c("", "NA")] <- NA; factor(x) }
find_file <- function(dir, f) {
  h <- list.files(dir, pattern = paste0("^", gsub(".", "\\.", f, fixed = TRUE), "$"),
                  recursive = TRUE, full.names = TRUE)
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop(f, " not found in ", dir); h[1]
}
clock_read <- function(path) {                       # genes x folds, intercepts apart
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  g <- trimws(as.character(d[[1]]))
  fc <- which(vapply(d, is.numeric, logical(1)))
  if (length(fc) != 5) stop("expected 5 numeric fold columns in ", basename(path))
  W <- as.matrix(d[, fc]); W[is.na(W)] <- 0
  ic <- grepl("intercept", g, ignore.case = TRUE)
  b0 <- colSums(W[ic, , drop = FALSE]); W <- W[!ic, , drop = FALSE]
  W <- rowsum(W, g[!ic]); W <- W[rowSums(W != 0) > 0, , drop = FALSE]
  list(b0 = b0, W = W)
}
predict_from <- function(cl, X) {                    # X: samples x genes
  g <- intersect(rownames(cl$W), colnames(X))
  pf <- vapply(seq_len(ncol(cl$W)), function(f) cl$b0[f] + as.numeric(X[, g, drop = FALSE] %*% cl$W[g, f]),
               numeric(nrow(X)))
  setNames(rowMeans(matrix(pf, nrow = nrow(X))), rownames(X))
}
ols <- function(fml, data, term) {                   # normal equations; drops constant covariates
  fml <- as.formula(fml); v <- all.vars(fml)
  d <- droplevels(data[complete.cases(data[, v, drop = FALSE]), v, drop = FALSE])
  rhs <- attr(terms(fml), "term.labels")
  rhs <- rhs[vapply(rhs, function(x) x == term || length(unique(d[[x]])) >= 2, logical(1))]
  X <- model.matrix(reformulate(rhs), d); y <- d[[v[1]]]
  XtXi <- solve(crossprod(X)); b <- drop(XtXi %*% crossprod(X, y))
  df <- nrow(X) - ncol(X); s2 <- sum((y - drop(X %*% b))^2) / df
  j <- match(term, colnames(X)); se <- sqrt(XtXi[j, j] * s2)
  list(beta = unname(b[j]), se = se, p = 2 * pt(-abs(b[j] / se), df), n = nrow(X))
}
fe <- function(b, se) { w <- 1 / se^2; e <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  c(est = e, lo = e - 1.96 * s, hi = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }
close_b <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= TOL_B * pmax(1, abs(b))))
close_p <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= TOL_P * pmax(b, 1e-300)))

AUD <- list()
chk <- function(id, what, expr) {
  r <- tryCatch(expr, error = function(e) list(ok = NA, detail = paste("ERROR:", conditionMessage(e))))
  st <- if (is.na(r$ok)) "ERROR" else if (isTRUE(r$ok)) "PASS" else "FAIL"
  AUD[[length(AUD) + 1]] <<- data.frame(id = id, check = what, result = st, detail = r$detail,
                                        stringsAsFactors = FALSE)
  cat(sprintf("[%-5s] %-4s %s\n        %s\n", st, id, what, r$detail))
}
cat("Running the audit...\n")

# =============================================================================
# SEA-AD
# =============================================================================
chk("S1", "SEA-AD libraries and donors", {
  m14 <- readRDS(P$map14); MAP <- m14$map; DN <- m14$donors
  disk <- list.dirs(P$counts, full.names = FALSE, recursive = FALSE)
  disk <- disk[file.exists(file.path(P$counts, disk, "outs", "filtered_feature_bc_matrix.h5"))]
  ok <- nrow(MAP) == 183 && setequal(MAP$library, disk) && all(MAP$n_donors == 1) &&
        length(unique(MAP$donor_id)) == 85
  list(ok = ok, detail = sprintf("%d libraries on disk, %d matched to one donor each, %d donors (%d SEA-AD, %d Reference)",
                                 length(disk), sum(MAP$n_donors == 1), length(unique(MAP$donor_id)),
                                 sum(DN$dataset == "SEA-AD"), sum(DN$dataset == "Reference")))
})

chk("S2", "SEA-AD donor profiles rebuilt from the 183 per-library files", {
  PROF <- readRDS(P$prof15b); acc <- list(); nn <- list()
  for (L in MAP$library) {
    r <- readRDS(file.path(P$lib15b, paste0(L, ".rds")))
    if (!identical(r$donor_id, MAP$donor_id[MAP$library == L])) stop("donor mismatch in ", L)
    if (!identical(rownames(r$sums), PROF$genes)) stop("gene order differs in ", L)
    d <- r$donor_id
    acc[[d]] <- if (is.null(acc[[d]])) r$sums else acc[[d]] + r$sums
    nn[[d]]  <- if (is.null(nn[[d]])) r$n else nn[[d]] + r$n
  }
  bad_n <- 0; mx <- 0
  for (k in names(CL)) for (d in names(acc)) {
    if (nn[[d]][[k]] != PROF$n_cells[d, k]) bad_n <- bad_n + 1
    if (nn[[d]][[k]] > 0) mx <- max(mx, max(abs(acc[[d]][, k] / nn[[d]][[k]] - PROF$profiles[[k]][d, ])))
  }
  NUC <- colSums(PROF$n_cells); DON50 <- colSums(PROF$n_cells >= 50)
  list(ok = bad_n == 0 && mx < 1e-9,
       detail = sprintf("nuclei-count mismatches %d | largest profile difference %.2g", bad_n, mx))
})

chk("S3", "SEA-AD gene map: each ID-matched clock gene lands on the SEA-AD gene with that Ensembl ID", {
  if (!requireNamespace("hdf5r", quietly = TRUE)) stop("hdf5r not installed")
  h <- hdf5r::H5File$new(file.path(P$counts, MAP$library[1], "outs", "filtered_feature_bc_matrix.h5"), mode = "r")
  ids <- h[["matrix/features/id"]][]; nms <- h[["matrix/features/name"]][]
  ty  <- h[["matrix/features/feature_type"]][]; h$close_all()
  ge <- ty == "Gene Expression"; rn <- make.unique(nms)[ge]; id <- sub("\\.[0-9]+$", "", ids[ge])
  GMAP <- read.csv(P$map16a, stringsAsFactors = FALSE)
  bi <- GMAP[GMAP$method == "Ensembl ID", ]
  agree <- id[match(bi$seaad_rowname, rn)] == bi$ensembl_id
  list(ok = all(agree %in% TRUE), detail = sprintf("%d of %d agree", sum(agree, na.rm = TRUE), nrow(bi)))
})

chk("S4", "SEA-AD share of each clock's weight missing", {
  GATE <- read.csv(P$gate16, stringsAsFactors = FALSE)
  CLK <- lapply(CL, function(f) clock_read(find_file(P$clk_or, f)))
  MISS <- vapply(names(CL), function(k) {
    W <- abs(CLK[[k]]$W); tg <- GMAP$seaad_rowname[match(rownames(W), GMAP$clock_gene)]
    f <- !is.na(tg) & tg %in% PROF$genes
    100 * mean(colSums(W[!f, , drop = FALSE]) / colSums(W))
  }, numeric(1))
  ref <- GATE$weight_missing_pct[match(CT[names(CL)], GATE$cell_type)]
  list(ok = all(abs(MISS - ref) < 0.006),
       detail = paste(sprintf("%s %.2f%% (saved %.2f%%)", names(CL), MISS, ref), collapse = " | "))
})

chk("S5", "SEA-AD predicted ages and age gaps", {
  PRED16 <- read.csv(P$pred16, stringsAsFactors = FALSE)
  DNx <- DN; DNx$path_AD <- as.numeric(DNx$path_AD)
  DNx$age_rank <- ifelse(DNx$age_90plus, 90, DNx$age_num)
  DNx$age_group <- factor(ifelse(DNx$age_90plus, "90+", ifelse(DNx$age_num >= 85, "85-89",
                          ifelse(DNx$age_num >= 80, "80-84", "<80"))), levels = c("<80", "80-84", "85-89", "90+"))
  SD <- list(); mx <- 0
  for (k in names(CL)) {
    W <- CLK[[k]]$W; tg <- GMAP$seaad_rowname[match(rownames(W), GMAP$clock_gene)]
    cl2 <- list(b0 = CLK[[k]]$b0, W = rowsum(W[!is.na(tg), , drop = FALSE], tg[!is.na(tg)]))
    keep <- PROF$n_cells[, k] >= 50
    pr <- predict_from(cl2, PROF$profiles[[k]][keep, , drop = FALSE])
    d <- merge(data.frame(donor_id = names(pr), pred = pr, n_nuclei = PROF$n_cells[keep, k],
                          stringsAsFactors = FALSE), DNx, by = "donor_id")
    s <- d$dataset == "SEA-AD"
    d$gap <- NA_real_; d$gap[s] <- d$pred[s] - ave(d$pred[s], d$age_group[s])   # residual on age group
    d$log_n <- log(d$n_nuclei)
    SD[[k]] <- d
    ref <- PRED16[PRED16$cell_type == CT[[k]], ]; j <- match(d$donor_id, ref$donor_id)
    mx <- max(mx, abs(d$pred - ref$pred[j]), abs(d$gap - ref$gap[j]), na.rm = TRUE)
  }
  list(ok = mx < 1e-6, detail = sprintf("largest difference in predicted age or age gap: %.2g years", mx))
})

chk("S6", "SEA-AD tests T1-T7", {
  R16 <- read.csv(P$res16, stringsAsFactors = FALSE)
  row <- function(cell, test, r) data.frame(cell_type = cell, test = test, est = r$beta, se = r$se,
                                            p = r$p, n = r$n, stringsAsFactors = FALSE)
  out <- list(); covs <- "age_group + sex + pmi + log_n"
  for (k in names(CL)) {
    d <- SD[[k]]; dS <- d[d$dataset == "SEA-AD", ]
    d1 <- dS[dS$path_AD %in% 0, ]
    ct1 <- suppressWarnings(cor.test(d1$pred, d1$age_rank, method = "spearman", exact = FALSE))
    out[[length(out) + 1]] <- row(CT[[k]], "T1", list(beta = unname(ct1$estimate), se = NA, p = ct1$p.value, n = nrow(d1)))
    d2 <- d[(d$dataset == "SEA-AD" & d$path_AD %in% 0) | d$dataset == "Reference", ]
    ir <- d2$dataset == "Reference"
    obs <- mean(d2$pred[!ir]) - mean(d2$pred[ir])
    nul <- apply(combn(nrow(d2), sum(ir)), 2, function(i) mean(d2$pred[-i]) - mean(d2$pred[i]))
    out[[length(out) + 1]] <- row(CT[[k]], "T2b", list(beta = obs, se = NA, p = mean(nul >= obs - 1e-9), n = nrow(d2)))
    out[[length(out) + 1]] <- row(CT[[k]], "T3", ols(paste("gap ~ path_AD +", covs), dS, "path_AD"))
    out[[length(out) + 1]] <- row(CT[[k]], "T4", ols(paste("gap ~ braak +", covs), dS, "braak"))
    v56 <- c("casi", "gap", "braak", "thal", "age_group", "sex", "pmi", "log_n", "education", "casi_interval")
    d56 <- dS[complete.cases(dS[, v56]), ]; d56$gap_z <- (d56$gap - mean(d56$gap)) / sd(d56$gap)
    out[[length(out) + 1]] <- row(CT[[k]], "T5", ols(paste("casi ~ gap_z +", covs, "+ education + casi_interval"), d56, "gap_z"))
    out[[length(out) + 1]] <- row(CT[[k]], "T6", ols(paste("casi ~ gap_z + braak + thal +", covs, "+ education + casi_interval"), d56, "gap_z"))
    d7 <- dS[dS$adnc %in% c("Not AD", "Low", "High"), ]; d7$high <- as.numeric(d7$adnc == "High")
    out[[length(out) + 1]] <- row(CT[[k]], "T7", ols("gap ~ high + age_group + sex + pmi + pH", d7, "high"))
  }
  ST <- do.call(rbind, out)
  j <- match(paste(ST$cell_type, ST$test), paste(R16$cell_type, R16$test))
  ST$est_saved <- R16$estimate[j]; ST$p_saved <- R16$p[j]
  ok <- vapply(seq_len(nrow(ST)), function(i) close_b(ST$est[i], ST$est_saved[i]) && close_p(ST$p[i], ST$p_saved[i]),
               logical(1))
  if (any(!ok)) print(ST[!ok, ])
  list(ok = all(ok), detail = sprintf("%d of %d estimates and p-values match", sum(ok), length(ok)))
})

chk("S7", "SEA-AD astrocyte gene breakdown (T8)", {
  T8s <- read.csv(P$t8_16, stringsAsFactors = FALSE)
  dS <- SD$Ast[SD$Ast$dataset == "SEA-AD", ]
  d4 <- droplevels(dS[complete.cases(dS[, c("gap", "braak", "age_group", "sex", "pmi", "log_n")]), ])
  W <- CLK$Ast$W; tg <- GMAP$seaad_rowname[match(rownames(W), GMAP$clock_gene)]
  f <- !is.na(tg) & tg %in% PROF$genes
  w <- setNames(rowMeans(W[f, , drop = FALSE]), tg[f])
  Y <- PROF$profiles$Ast[d4$donor_id, names(w), drop = FALSE]
  X <- model.matrix(~ braak + age_group + sex + pmi + log_n, d4)
  sl <- solve(crossprod(X), crossprod(X, Y))["braak", ]
  SC <- w * sl; tot <- sum(SC); ord <- names(sort(SC, decreasing = TRUE))
  t4 <- ST$est[ST$cell_type == "Astrocytes" & ST$test == "T4"]
  same_top <- identical(head(ord, 10), head(T8s$gene, 10))
  list(ok = abs(tot - t4) < 1e-6 && same_top,
       detail = sprintf("contributions sum to %.4f (T4 %.4f) | FKBP5 rank %d, %.1f%% | top 10 identical to saved: %s",
                        tot, t4, match("FKBP5", ord), 100 * SC[["FKBP5"]] / tot, same_top))
})

chk("S8", "SEA-AD exclusion check: without neocortical Lewy body / LATE-NC 2-3", {
  ind <- read.csv(P$indiv, colClasses = "character", check.names = FALSE)
  excl <- ind$individualID[grepl("Neocortical", ind$`Lewy body disease pathology`, ignore.case = TRUE) |
                           ind$`LATE-NC stage` %in% c("LATE Stage 2", "LATE Stage 3")]
  s17 <- read.csv(P$sens17, stringsAsFactors = FALSE)
  s17 <- s17[s17$scenario == "Without LBD / LATE-NC>=2" & s17$test == "T3", ]
  b <- vapply(names(CL), function(k) {
    d <- SD[[k]]; d <- d[d$dataset == "SEA-AD" & !d$donor_id %in% excl, ]
    d$gap <- d$pred - ave(d$pred, d$age_group)
    ols("gap ~ path_AD + age_group + sex + pmi + log_n", d, "path_AD")$beta
  }, numeric(1))
  ref <- s17$est[match(CT[names(CL)], s17$cell_type)]
  N_EXCL <- length(intersect(excl, DN$donor_id[DN$dataset == "SEA-AD"]))
  list(ok = close_b(b, ref), detail = sprintf("%d donors excluded | pathologic AD: %s", N_EXCL,
       paste(sprintf("%s %.2f (saved %.2f)", names(CL), b, ref), collapse = ", ")))
})

# =============================================================================
# ROSMAP (re-run with ID-matched clocks)
# =============================================================================
chk("R0", "ROSMAP ID-matched clock genes are the same Ensembl genes (Ensembl 93 vs 98)", {
  con <- gzfile(P$gtf93); L <- readLines(con); close(con)
  L <- L[!startsWith(L, "#") & grepl("\tgene\t", L, fixed = TRUE)]
  ga <- function(key) { hz <- grepl(paste0(key, ' "'), L, fixed = TRUE); o <- rep(NA_character_, length(L))
    o[hz] <- sub(paste0(".*", key, ' "([^"]*)".*'), "\\1", L[hz]); o }
  gid <- ga("gene_id"); gnm <- ga("gene_name"); gbt <- ga("gene_biotype"); rm(L)
  gnm[is.na(gnm)] <- gid[is.na(gnm)]
  bt <- c("protein_coding", "lincRNA", "antisense", "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene",
          "IG_D_gene", "IG_J_gene", "IG_J_pseudogene", "IG_C_gene", "IG_C_pseudogene", "TR_V_gene",
          "TR_V_pseudogene", "TR_D_gene", "TR_J_gene", "TR_J_pseudogene", "TR_C_gene")
  kk <- gbt %in% bt; r93 <- setNames(gid[kk], make.unique(gnm[kk]))
  bad <- 0; tot <- 0
  for (k in names(CL)) {
    o <- read.csv(find_file(P$clk_or, CL[[k]]), check.names = FALSE, stringsAsFactors = FALSE)
    n <- read.csv(file.path(P$clk_id, CL[[k]]), check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(o) != nrow(n)) stop("row counts differ for ", CL[[k]])
    on <- trimws(o[[1]]); nw <- trimws(n[[1]])
    nz <- rowSums(abs(as.matrix(o[, vapply(o, is.numeric, logical(1))])), na.rm = TRUE) > 0
    use <- nz & !grepl("intercept", on, ignore.case = TRUE) & !startsWith(nw, "NOT_IN_ROSMAP:") &
           on %in% GMAP$clock_gene
    id98 <- GMAP$ensembl_id[match(on[use], GMAP$clock_gene)]; id93 <- unname(r93[nw[use]])
    t <- !is.na(id98); tot <- tot + sum(t); bad <- bad + sum(t & (is.na(id93) | id93 != id98))
  }
  list(ok = bad == 0, detail = sprintf("%d of %d clock genes (nonzero weight, with an Ensembl ID) point to the same gene in ROSMAP",
                                       tot - bad, tot))
})

chk("R1", "ROSMAP predicted ages from the saved inputs and ID-matched clocks", {
  CLKI <- lapply(CL, function(f) clock_read(file.path(P$clk_id, f)))
  ai <- readRDS(P$r_a_in); sel <- ai$meta$group[ai$meta$celltype == "ALL"]
  pa <- predict_from(CLKI$Ast, t(ai$mean_lognorm[, sel, drop = FALSE]))
  RP <- list(Ast = data.frame(donor = ai$meta$donor[match(sel, ai$meta$group)], pred = unname(pa),
                              n_cells = ai$meta$n_cells[match(sel, ai$meta$group)], stringsAsFactors = FALSE))
  ROS_FOUND <- c(Ast = 100 * sum(rowMeans(abs(CLKI$Ast$W))[intersect(rownames(CLKI$Ast$W), rownames(ai$mean_lognorm))]) /
                       sum(rowMeans(abs(CLKI$Ast$W))))
  for (k in c("Mic", "Oli", "Opc")) {
    x <- readRDS(file.path(P$r_o_in, paste0(CT[[k]], "_clock_input.rds")))
    p <- predict_from(CLKI[[k]], t(x$mean_lognorm))
    RP[[k]] <- data.frame(donor = names(p), pred = unname(p), n_cells = x$meta$n_cells[match(names(p), x$meta$donor)],
                          stringsAsFactors = FALSE)
    wk <- rowMeans(abs(CLKI[[k]]$W))
    ROS_FOUND[k] <- 100 * sum(wk[intersect(names(wk), rownames(x$mean_lognorm))]) / sum(wk)
  }
  da <- read.csv(P$r_a_don, stringsAsFactors = FALSE); da <- da[da$clock == "bootstrap_5n" & da$celltype == "ALL", ]
  dd <- read.csv(P$r_o_don, stringsAsFactors = FALSE)
  mx <- 0
  for (k in names(CL)) {
    ref <- if (k == "Ast") da else dd[dd$celltype == CT[[k]], ]
    j <- match(norm_id(ref$donor), norm_id(RP[[k]]$donor))
    if (anyNA(j)) stop(sum(is.na(j)), " saved ", CT[[k]], " donors not recomputed")
    mx <- max(mx, abs(RP[[k]]$pred[j] - ref$pred))
  }
  list(ok = mx < 1e-6, detail = sprintf("largest difference %.2g years | clock weight used: %s", mx,
       paste(sprintf("%s %.1f%%", names(ROS_FOUND), ROS_FOUND), collapse = ", ")))
})

chk("R2", "ROSMAP CHECK 0 and H1-H4", {
  mr <- as.data.frame(readRDS(P$r_meta)); sl <- read.csv(P$r_slope, stringsAsFactors = FALSE, check.names = FALSE)
  RM <- data.frame(donor = norm_id(mr$projid), AD = trimws(as.character(mr$AD)), tau = num(mr$braaksc),
                   amyloid = num(mr$amyloid), sex = fct(mr$msex), educ = num(mr$educ), pmi = num(mr$pmi),
                   study = fct(mr$study), chemistry = fct(mr$chemistry),
                   age_num = num(sub("+", "", trimws(as.character(mr$age_death)), fixed = TRUE)),
                   stringsAsFactors = FALSE)
  RM$AD[RM$AD %in% c("NA", "")] <- NA
  RM <- RM[!duplicated(RM$donor), ]
  tdp_m <- intersect(c("tdp_st4", "tdp_stage4"), names(mr))[1]
  tdp_s <- intersect(c("tdp_st4", "tdp_stage4"), names(sl))[1]
  RM$late <- if (!is.na(tdp_m)) num(mr[[tdp_m]])[match(RM$donor, norm_id(mr$projid))] else
             if (!is.na(tdp_s)) num(sl[[tdp_s]])[match(RM$donor, norm_id(sl$projid))] else NA
  RM$cog_slope <- num(sl$cogng_random_slope)[match(RM$donor, norm_id(sl$projid))]
  ra <- read.csv(P$r_a_res, stringsAsFactors = FALSE)
  ra <- ra[ra$clock == "bootstrap_5n" & ra$celltype == "ALL" & ra$set == "all_donors", ]
  ro <- read.csv(P$r_o_res, stringsAsFactors = FALSE); ro <- ro[ro$set == "all_donors", ]
  tech <- "sex + pmi + study + chemistry + log_ncells"
  RD <- list(); out <- list()
  for (k in names(CL)) {
    d <- merge(RP[[k]][RP[[k]]$n_cells >= 50, ], RM, by = "donor")
    d$log_ncells <- log(d$n_cells); d$AD_case <- ifelse(d$AD == "yes", 1, ifelse(d$AD == "no", 0, NA))
    ok <- !is.na(d$pred) & !is.na(d$age_num); X <- cbind(1, d$age_num[ok])
    d$gap <- NA_real_; d$gap[ok] <- d$pred[ok] - drop(X %*% solve(crossprod(X), crossprod(X, d$pred[ok])))
    d$gap_z <- d$gap / sd(d$gap, na.rm = TRUE); d$age_per5 <- d$age_num / 5
    RD[[k]] <- d
    d4 <- d[complete.cases(d[, c("cog_slope", "gap_z", "tau", "amyloid", "age_num", "educ",
                                 "sex", "pmi", "study", "chemistry", "log_ncells")]), ]
    fits <- list(
      C0_predicted_age_vs_real_age_controls = ols(paste("pred ~ age_per5 +", tech), d[d$AD %in% "no", ], "age_per5"),
      H1_gap_AD_vs_control = ols(paste("gap ~ AD_case + age_num +", tech), d, "AD_case"),
      H2_gap_vs_braak      = ols(paste("gap ~ tau + age_num +", tech), d, "tau"),
      H3_cognition_vs_gap  = ols(paste("cog_slope ~ gap_z + age_num + educ +", tech), d4, "gap_z"),
      H4_cognition_vs_gap_plus_tau_amyloid = ols(paste("cog_slope ~ gap_z + tau + amyloid + age_num + educ +", tech), d4, "gap_z"))
    ref <- if (k == "Ast") ra else ro[ro$celltype == CT[[k]], ]
    for (m in names(fits)) {
      r <- ref[ref$model == m, ][1, ]
      out[[length(out) + 1]] <- data.frame(cell_type = CT[[k]], model = m, beta = fits[[m]]$beta,
                                           se = fits[[m]]$se, p = fits[[m]]$p, n = fits[[m]]$n,
                                           beta_saved = r$beta, p_saved = r$p, stringsAsFactors = FALSE)
    }
  }
  RT <- do.call(rbind, out)
  ok <- vapply(seq_len(nrow(RT)), function(i) close_b(RT$beta[i], RT$beta_saved[i]) && close_p(RT$p[i], RT$p_saved[i]),
               logical(1))
  if (any(!ok)) print(RT[!ok, ])
  list(ok = all(ok), detail = sprintf("%d of %d estimates and p-values match", sum(ok), length(ok)))
})

chk("R3", "ROSMAP astrocyte gene breakdown", {
  T8r <- read.csv(P$r_t8, stringsAsFactors = FALSE)
  sel <- ai$meta$group[ai$meta$celltype == "ALL" & ai$meta$n_cells >= 50]
  wr <- rowMeans(CLKI$Ast$W); wr <- wr[wr != 0]
  gr <- intersect(names(wr), rownames(ai$mean_lognorm))
  Db <- RD$Ast[complete.cases(RD$Ast[, c("tau", "age_num", "sex", "pmi", "study", "chemistry", "log_ncells")]), ]
  Db <- droplevels(Db)
  cv <- c("age_num", "sex", "pmi", "study", "chemistry", "log_ncells")
  cv <- cv[vapply(cv, function(v) length(unique(Db[[v]])) >= 2, logical(1))]
  grp <- ai$meta$group[match(paste(Db$donor, "ALL", sep = "|"), ai$meta$group)]
  Y <- t(ai$mean_lognorm[gr, grp, drop = FALSE])
  X <- model.matrix(reformulate(c("tau", cv)), Db)
  sl <- solve(crossprod(X), crossprod(X, Y))["tau", ]
  RC <- wr[gr] * sl; tot <- sum(RC)
  h2 <- RT$beta[RT$cell_type == "Astrocytes" & RT$model == "H2_gap_vs_braak"]
  j <- match(T8r$gene, names(RC))
  mx <- max(abs(RC[j] - T8r$braak_contribution), na.rm = TRUE)
  ordr <- names(sort(RC, decreasing = TRUE))
  list(ok = abs(tot - h2) < 1e-6 && mx < 1e-8,
       detail = sprintf("contributions sum to %.4f (H2 %.4f) | largest difference vs saved %.2g | top gene %s | FKBP5 rank %d, %.1f%%",
                        tot, h2, mx, ordr[1], match("FKBP5", ordr), 100 * RC[["FKBP5"]] / tot))
})

# =============================================================================
# Both cohorts
# =============================================================================
chk("P1", "Pooled ROSMAP + SEA-AD estimates", {
  p17 <- read.csv(P$pool17, stringsAsFactors = FALSE)
  out <- list()
  for (k in names(CL)) {
    x <- RD[[k]]; x <- x[x$AD %in% "no" & !is.na(x$age_num), ]
    rR <- suppressWarnings(cor(x$pred, x$age_num, method = "spearman"))
    s1 <- ST[ST$cell_type == CT[[k]] & ST$test == "T1", ]
    z <- atanh(c(rR, s1$est)); se <- 1 / sqrt(c(nrow(x), s1$n) - 3); pz <- fe(z, se)
    out[[length(out) + 1]] <- data.frame(cell_type = CT[[k]], test = "Age tracking (rho)",
      cohort = c("ROSMAP", "SEA-AD", "Pooled"), est = c(rR, s1$est, tanh(pz[["est"]])),
      lo = c(NA, NA, tanh(pz[["lo"]])), hi = c(NA, NA, tanh(pz[["hi"]])), p = c(NA, NA, pz[["p"]]))
    for (tt in list(c("H1_gap_AD_vs_control", "T3", "Pathologic AD (years)"),
                    c("H2_gap_vs_braak", "T4", "Per Braak stage (years)"))) {
      r <- RT[RT$cell_type == CT[[k]] & RT$model == tt[1], ]; s <- ST[ST$cell_type == CT[[k]] & ST$test == tt[2], ]
      pz <- fe(c(r$beta, s$est), c(r$se, s$se))
      out[[length(out) + 1]] <- data.frame(cell_type = CT[[k]], test = tt[3], cohort = c("ROSMAP", "SEA-AD", "Pooled"),
        est = c(r$beta, s$est, pz[["est"]]), lo = c(NA, NA, pz[["lo"]]), hi = c(NA, NA, pz[["hi"]]),
        p = c(r$p, s$p, pz[["p"]]))
    }
  }
  PT <- do.call(rbind, out)
  j <- match(paste(PT$cell_type, PT$test, PT$cohort), paste(p17$cell_type, p17$test, p17$cohort))
  okb <- vapply(seq_len(nrow(PT)), function(i) close_b(PT$est[i], p17$est[j[i]]), logical(1))
  pp <- PT$cohort == "Pooled"
  okp <- close_p(PT$p[pp], p17$p[j[pp]])
  list(ok = all(okb) && okp, detail = sprintf("%d of %d estimates match; pooled p-values match: %s",
                                              sum(okb), length(okb), okp))
})

chk("P2", "Astrocyte genes compared across cohorts (by Ensembl ID)", {
  t17 <- read.csv(P$t8_17, stringsAsFactors = FALSE)
  o <- read.csv(find_file(P$clk_or, CL[["Ast"]]), check.names = FALSE, stringsAsFactors = FALSE)
  n <- read.csv(file.path(P$clk_id, CL[["Ast"]]), check.names = FALSE, stringsAsFactors = FALSE)
  nz <- rowSums(abs(as.matrix(o[, vapply(o, is.numeric, logical(1))])), na.rm = TRUE) > 0 &
        !grepl("intercept", trimws(o[[1]]), ignore.case = TRUE)
  r2c <- setNames(trimws(o[[1]])[nz], trimws(n[[1]])[nz])                   # ROSMAP name -> clock name (genes in use)
  s2c <- setNames(GMAP$clock_gene, GMAP$seaad_rowname)                      # SEA-AD name -> clock name
  sea_sh <- setNames(SC / sum(SC), unname(s2c[names(SC)]))
  ros_sh <- setNames(RC / sum(RC), unname(r2c[names(RC)]))
  g <- intersect(names(sea_sh), names(ros_sh)); g <- g[!is.na(g)]
  rho <- cor(sea_sh[g], ros_sh[g], method = "spearman")
  b17 <- t17[!is.na(t17$seaad_share) & !is.na(t17$rosmap_share), ]
  rho17 <- cor(b17$seaad_share, b17$rosmap_share, method = "spearman")
  topS <- head(names(sort(sea_sh, decreasing = TRUE)), 10); topR <- head(names(sort(ros_sh, decreasing = TRUE)), 10)
  XC <- list(rho = rho, n = length(g), overlap = intersect(topS, topR),
             share_rtop_in_s = 100 * sum(sea_sh[intersect(topR, names(sea_sh))]),
             fk_r = match("FKBP5", names(sort(ros_sh, decreasing = TRUE))),
             fk_s = match("FKBP5", names(sort(sea_sh, decreasing = TRUE))))
  list(ok = abs(rho - rho17) < 1e-9 && length(g) == nrow(b17),
       detail = sprintf("%d genes in both (saved %d) | Spearman rho %.3f (saved %.3f) | shared top-10: %s",
                        length(g), nrow(b17), rho, rho17, paste(XC$overlap, collapse = ", ")))
})

chk("C1", "Co-pathology adjustment (Models 0 and 1, both cohorts, pooled)", {
  c20 <- read.csv(P$cop20, stringsAsFactors = FALSE); c20p <- read.csv(P$cop20p, stringsAsFactors = FALSE)
  ind <- read.csv(P$indiv, colClasses = "character", check.names = FALSE)
  late_map <- c("Not Identified" = 0, "LATE Stage 1" = 1, "LATE Stage 2" = 2, "LATE Stage 3" = 3)
  scp <- data.frame(donor_id = ind$individualID, late = unname(late_map[trimws(ind$`LATE-NC stage`)]),
                    lbd = ifelse(trimws(ind$`Lewy body disease pathology`) == "", NA,
                                 as.numeric(grepl("Limbic|Neocortical", ind$`Lewy body disease pathology`))),
                    stringsAsFactors = FALSE)
  radc <- read.csv(P$radc, stringsAsFactors = FALSE)
  dl <- setNames(num(radc$dlbdx), norm_id(radc$projid)); dl <- dl[!duplicated(names(dl))]
  MEAS <- c(ad = "Pathologic AD (years)", braak = "Per Braak stage (years)")
  out <- list()
  for (k in names(CL)) {
    s <- merge(SD[[k]][SD[[k]]$dataset == "SEA-AD", ], scp, by = "donor_id")
    s$ad <- s$path_AD
    r <- RD[[k]]; r$ad <- r$AD_case; r$braak <- r$tau; r$lbd <- as.numeric(dl[r$donor] >= 2)
    for (cohort in c("SEA-AD", "ROSMAP")) {
      d <- if (cohort == "SEA-AD") s else r
      cv <- if (cohort == "SEA-AD") "age_group + sex + pmi + log_n" else "age_num + sex + pmi + study + chemistry + log_ncells"
      for (m in names(MEAS)) {
        vv <- c("gap", m, "late", "lbd", all.vars(as.formula(paste("~", cv))))
        d1 <- d[complete.cases(d[, vv]), ]
        m0 <- ols(paste("gap ~", m, "+", cv), d1, m); m1 <- ols(paste("gap ~", m, "+ late + lbd +", cv), d1, m)
        out[[length(out) + 1]] <- data.frame(cohort = cohort, cell_type = CT[[k]], measure = MEAS[[m]],
          m0 = m0$beta, m0_se = m0$se, m1 = m1$beta, m1_se = m1$se, m1_p = m1$p, stringsAsFactors = FALSE)
      }
    }
  }
  CA <- do.call(rbind, out)
  j <- match(paste(CA$cohort, CA$cell_type, CA$measure), paste(c20$cohort, c20$cell_type, c20$measure))
  okc <- close_b(CA$m0, c20$m0_beta[j]) && close_b(CA$m1, c20$m1_beta[j])
  CP <- do.call(rbind, lapply(split(CA, paste(CA$cell_type, CA$measure)), function(x) {
    p0 <- fe(x$m0, x$m0_se); p1 <- fe(x$m1, x$m1_se)
    data.frame(cell_type = x$cell_type[1], measure = x$measure[1], m0 = p0[["est"]], m1 = p1[["est"]],
               m1_p = p1[["p"]], kept = 100 * p1[["est"]] / p0[["est"]], stringsAsFactors = FALSE)
  }))
  jp <- match(paste(CP$cell_type, CP$measure), paste(c20p$cell_type, c20p$measure))
  okp <- close_b(CP$m1, c20p$m1[jp]) && close_p(CP$m1_p, c20p$m1_p[jp])
  list(ok = okc && okp, detail = sprintf("per-cohort Model 0/1 match: %s | pooled Model 1 match: %s | pooled kept %.0f-%.0f%%",
                                         okc, okp, min(CP$kept), max(CP$kept)))
})

# =============================================================================
# Summary and numbers to quote
# =============================================================================
aud <- do.call(rbind, AUD)
write.csv(aud, file.path(OUT, "21_audit_results.csv"), row.names = FALSE)
cat("\n==== AUDIT SUMMARY ====\n")
print(aud[, c("id", "check", "result")], row.names = FALSE)
cat(sprintf("\n%d PASS | %d FAIL | %d ERROR\n", sum(aud$result == "PASS"), sum(aud$result == "FAIL"),
            sum(aud$result == "ERROR")))
if (any(aud$result != "PASS")) cat("Details of non-passing checks are printed above each line; paste them to Claude.\n")

q <- function(...) cat(sprintf(...), "\n")
cat("\n==== NUMBERS TO QUOTE (from the audited values) ====\n")
try({
  q("SEA-AD: %d libraries, %d donors (%d SEA-AD, %d Reference; %d Reference donors with glia).",
    nrow(MAP), length(unique(MAP$donor_id)), sum(DN$dataset == "SEA-AD"), sum(DN$dataset == "Reference"),
    sum(rowSums(PROF$n_cells[DN$donor_id[DN$dataset == "Reference"], , drop = FALSE] >= 50) > 0))
  q("SEA-AD nuclei kept: %s.", paste(sprintf("%s %s", CT[names(NUC)], trimws(format(NUC, big.mark = ","))), collapse = ", "))
  q("SEA-AD donors with >= 50 nuclei: %s.", paste(sprintf("%s %d", CT[names(DON50)], DON50), collapse = ", "))
  q("Clock weight missing in SEA-AD after ID matching: %s.", paste(sprintf("%s %.1f%%", CT[names(MISS)], MISS), collapse = ", "))
  q("Clock weight used in ROSMAP after ID matching: %s.", paste(sprintf("%s %.1f%%", CT[names(ROS_FOUND)], ROS_FOUND), collapse = ", "))
}, silent = TRUE)
try({
  tr <- read.csv(P$train17, stringsAsFactors = FALSE)
  q("Training-donor check (script 17, not recomputed): r between full and SEA-AD-gene predictions %s for all clocks.",
    if (min(tr$r_full_vs_seaad_genes) >= 0.99995) "> 0.9999" else sprintf(">= %.4f", min(tr$r_full_vs_seaad_genes)))
}, silent = TRUE)
try({
  for (k in names(CL)) {
    a <- PT[PT$cell_type == CT[[k]] & PT$cohort == "Pooled", ]
    q("%s pooled: age tracking rho %.2f [%.2f, %.2f]; pathologic AD %.2f y [%.2f, %.2f] p=%.2g; per Braak stage %.2f y [%.2f, %.2f] p=%.2g.",
      CT[[k]], a$est[1], a$lo[1], a$hi[1], a$est[2], a$lo[2], a$hi[2], a$p[2], a$est[3], a$lo[3], a$hi[3], a$p[3])
  }
}, silent = TRUE)
try({
  t2 <- ST[ST$test == "T2b", ]
  q("SEA-AD old non-AD minus Reference donors, predicted age: %s (exact permutation p).",
    paste(sprintf("%s %.1f y (p=%.2g)", t2$cell_type, t2$est, t2$p), collapse = ", "))
  t7 <- ST[ST$test == "T7", ]
  q("SEA-AD High-AD vs Not AD/Low (authors' comparison): %s.",
    paste(sprintf("%s %.2f y (p=%.2g)", t7$cell_type, t7$est, t7$p), collapse = ", "))
  h4 <- RT[RT$model == "H4_cognition_vs_gap_plus_tau_amyloid", ]
  q("ROSMAP cognition beyond tau and amyloid (H4): %s.",
    paste(sprintf("%s %.3f (p=%.2g)", h4$cell_type, h4$beta, h4$p), collapse = ", "))
  t6 <- ST[ST$test == "T6", ]
  q("SEA-AD CASI beyond Braak and Thal (T6): %s.",
    paste(sprintf("%s %.2f (p=%.2g)", t6$cell_type, t6$est, t6$p), collapse = ", "))
}, silent = TRUE)
try({
  q("Astrocyte genes: FKBP5 rank %d in ROSMAP and %d in SEA-AD; shared top-10: %s; ROSMAP top 10 carry %.0f%% of the SEA-AD effect; rho = %.2f across %d genes.",
    XC$fk_r, XC$fk_s, paste(XC$overlap, collapse = ", "), XC$share_rtop_in_s, XC$rho, XC$n)
  q("Co-pathology (LATE/TDP-43 + Lewy body), pooled: estimates keep %.0f-%.0f%%, all p <= %.2g. SEA-AD exclusion check removed %d of 80 donors.",
    min(CP$kept), max(CP$kept), max(CP$m1_p), N_EXCL)
}, silent = TRUE)
cat("\nSaved to:", OUT, "\n")
