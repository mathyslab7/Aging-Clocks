# =============================================================================
# 26c_ling_donor_profiles.R    Ling et al. 2024: donor profiles for the four glial types
# =============================================================================
# Plan section 12 ("Data", 12d). Builds the per-donor profiles that the clocks
# will be applied to in the next script. Applies NO clock.
# About 15-30 minutes (reads 348 count files).
#
#   A. Per-nucleus metadata. Batch = the reaction date (11 dates = 11 batches);
#      checked against the donor table's batch columns.
#   B. Each glial count file: match barcodes to the metadata (reaction + "_" +
#      barcode), keep nuclei whose metadata class matches the file, apply our QC
#      (UMIs and genes counted in the matrix; mitochondrial fraction from the
#      metadata), add log(1 + counts per 10,000) to the donor's running sums.
#   C. Checks: are genes missing from some files just genes without counts?
#      nuclei kept at each step; donors with >= 50 nuclei.
#   D. The authors' outlier list: which donor each metacell column is, decided by
#      matching column totals with our per-donor totals (pre-set rule: the
#      labelling under which >= 90% of columns agree within 1% wins).
#
# Saves to F:/SEA_AD_Aging_Clock/outputs/26_ling:
#   26c_profiles_<CellType>.rds   donor x gene mean log-normalized expression
#   26c_donor_table.csv           donors, ages, batch, nuclei per type, outlier flag
#   26c_file_qc.csv               one row per count file
#   26c_outlier_mapping.csv       the metacell-label check
#
# HOW TO RUN: click Source. Paste everything from "==== A." down.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(hdf5r) })
options(width = 160)

D       <- "F:/Published_data/Ling_2024"
OD      <- file.path(D, "other")
CD      <- file.path(D, "counts")
OUT     <- "F:/SEA_AD_Aging_Clock/outputs/26_ling"
DONORS  <- file.path(OD, "SZvillage_donorMetadata.txt")
JM      <- file.path(OD, "BA46.jointMetadata.txt.gz")
TYPES   <- c(Astrocytes = "astrocyte", Microglia = "microglia",
             Oligodendrocytes = "oligodendrocyte", OPCs = "polydendrocyte")
UMI_RNG <- c(1200, 1e5); GENE_RNG <- c(800, 12000); MT_MAX <- 0.05; MIN_NUC <- 50
EXPECTED_UNAFFECTED <- c(Astrocytes = 96, Microglia = 70, Oligodendrocytes = 92, OPCs = 96)  # 26a
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in c(DONORS, JM)) if (!file.exists(f)) stop("Missing: ", f)

num <- function(x) as.numeric(x)
read_10x_h5 <- function(p) {
  h <- H5File$new(p, mode = "r"); on.exit(h$close_all())
  sh <- as.integer(num(h[["matrix/shape"]][]))
  m <- Matrix::sparseMatrix(i = as.integer(num(h[["matrix/indices"]][])) + 1L,
                            p = as.integer(num(h[["matrix/indptr"]][])),
                            x = num(h[["matrix/data"]][]), dims = sh)
  rownames(m) <- as.character(h[["matrix/features/name"]][])
  colnames(m) <- as.character(h[["matrix/barcodes"]][])
  m
}
h5_col_totals <- function(p) {
  h <- H5File$new(p, mode = "r"); on.exit(h$close_all())
  x <- num(h[["matrix/data"]][]); ip <- num(h[["matrix/indptr"]][])
  cs <- cumsum(c(0, x)); tot <- cs[ip[-1] + 1] - cs[ip[-length(ip)] + 1]
  setNames(tot, as.character(h[["matrix/barcodes"]][]))
}
tab_txt <- function(x) { t <- table(x); paste(sprintf("%s %d", names(t), t), collapse = ", ") }

# =============================================================================
cat("\n==== A. METADATA AND BATCHES ====\n")
dm <- read.delim(DONORS, check.names = FALSE, stringsAsFactors = FALSE)
cols <- c("PREFIX", "CELL_BARCODE", "DONOR", "cellclass", "pct_mt")
jm <- if (requireNamespace("data.table", quietly = TRUE)) {
  as.data.frame(data.table::fread(JM, select = cols))
} else {
  read.delim(gzfile(JM), check.names = FALSE, stringsAsFactors = FALSE)[, cols]
}
jm$key   <- paste0(jm$PREFIX, "_", jm$CELL_BARCODE)
jm$batch <- sub("^BA46_([0-9]{2}-[0-9]{2}-[0-9]{4})_rxn.*$", "\\1", jm$PREFIX)
if (anyDuplicated(jm$key)) stop("Nucleus keys (reaction + barcode) are not unique.")
cat(sprintf("  %d nuclei, %d reactions, %d batches (reaction dates)\n",
            nrow(jm), length(unique(jm$PREFIX)), length(unique(jm$batch))))

tb <- table(jm$DONOR, jm$batch)
tb <- tb[dm$Donor, , drop = FALSE]
prim <- colnames(tb)[apply(tb, 1, which.max)]
nb_any <- rowSums(tb > 0); nb_50 <- rowSums(tb >= 50)
bcols <- grep("^Batch", names(dm), value = TRUE); nb_tab <- rowSums(dm[, bcols])
cat(sprintf("  Batches per donor (dates with >= 50 nuclei) agree with the donor table for %d of %d donors\n",
            sum(nb_50 == nb_tab), nrow(dm)))
cat(sprintf("  Donors with any nuclei in more batches than the table lists: %d\n", sum(nb_any > nb_tab)))
cat("  Donor-table batch columns matched to reaction dates (Jaccard overlap of donor sets):\n")
for (bc in bcols) {
  inb <- dm$Donor[dm[[bc]] == 1]
  jac <- vapply(colnames(tb), function(dt) { s <- dm$Donor[tb[, dt] >= 50]
    length(intersect(inb, s)) / length(union(inb, s)) }, numeric(1))
  cat(sprintf("    %-9s -> %s (Jaccard %.2f)\n", bc, names(which.max(jac)), max(jac)))
}

# =============================================================================
cat("\n==== B. DONOR PROFILES ====\n")
files_all <- list.files(CD, full.names = TRUE, pattern =
  "^BA46_.*\\.digital_expression\\.(astrocyte|microglia|oligodendrocyte|polydendrocyte)\\.All\\.counts\\.h5$")
ft_all <- sub(".*\\.digital_expression\\.([a-z]+)\\.All\\.counts\\.h5$", "\\1", basename(files_all))
cat("  Reading gene lists...\n")
U <- unique(unlist(lapply(files_all, function(p) {
  h <- H5File$new(p, mode = "r"); on.exit(h$close_all()); as.character(h[["matrix/features/name"]][]) })))
cat(sprintf("  %d files, %d features in any file\n", length(files_all), length(U)))

nD <- nrow(dm)
file_log <- list(); raw_tot <- matrix(0, length(TYPES), nD, dimnames = list(names(TYPES), dm$Donor))
NN <- matrix(0L, nD, length(TYPES), dimnames = list(dm$Donor, names(TYPES)))
gene_chk <- list()
for (ct in names(TYPES)) {
  ty <- TYPES[[ct]]; fl <- files_all[ft_all == ty]
  S <- matrix(0, length(U), nD); det <- numeric(length(U)); pres <- integer(length(U)); ntot <- 0
  t0 <- Sys.time()
  for (p in fl) {
    x <- read_10x_h5(p)
    if (anyDuplicated(rownames(x))) stop("Duplicated gene names in ", basename(p))
    ri <- match(rownames(x), U); pres[ri] <- pres[ri] + 1L
    j <- match(colnames(x), jm$key); matched <- !is.na(j)
    agree <- matched & jm$cellclass[j] %in% ty
    tot <- Matrix::colSums(x); ng <- Matrix::colSums(x > 0)
    mt  <- jm$pct_mt[j]
    pass <- agree & tot >= UMI_RNG[1] & tot <= UMI_RNG[2] & ng >= GENE_RNG[1] & ng <= GENE_RNG[2] &
            !is.na(mt) & mt < MT_MAX
    don <- match(jm$DONOR[j], dm$Donor)
    if (any(matched)) {                                  # all matched nuclei: for the metacell check
      rt <- tapply(tot[matched], don[matched], sum)
      ii <- as.integer(names(rt)); raw_tot[ct, ii] <- raw_tot[ct, ii] + rt
    }
    k <- which(pass)
    if (length(k)) {
      xs <- x[, k, drop = FALSE]
      ln <- xs %*% Matrix::Diagonal(x = 1e4 / tot[k]); ln@x <- log1p(ln@x)
      fd <- factor(don[k]); di <- as.integer(levels(fd))
      G  <- Matrix::sparseMatrix(i = seq_along(fd), j = as.integer(fd), x = 1,
                                 dims = c(length(fd), nlevels(fd)))
      S[ri, di] <- S[ri, di] + as.matrix(ln %*% G)
      NN[di, ct] <- NN[di, ct] + tabulate(as.integer(fd), nlevels(fd))
      det[ri] <- det[ri] + Matrix::rowSums(xs > 0); ntot <- ntot + length(k)
    }
    file_log[[length(file_log) + 1]] <- data.frame(
      file = basename(p), cell_type = ct, batch = sub("^BA46_([0-9-]+)_rxn.*$", "\\1", basename(p)),
      features = nrow(x), barcodes = ncol(x), matched = sum(matched), class_agrees = sum(agree),
      pass_qc = length(k), donors = length(unique(don[k])), stringsAsFactors = FALSE)
  }
  keep <- NN[, ct] > 0
  prof <- t(S[, keep, drop = FALSE]) / NN[keep, ct]
  dimnames(prof) <- list(dm$Donor[keep], U)
  saveRDS(list(cell_type = ct, mean_lognorm = prof, n_nuclei = NN[keep, ct],
               note = "mean of log1p(counts per 10,000) over QC-passing nuclei; genes absent from a file count as zero"),
          file.path(OUT, sprintf("26c_profiles_%s.rds", ct)))
  fl_tab <- do.call(rbind, file_log[vapply(file_log, function(z) z$cell_type == ct, logical(1))])
  in_all <- pres == length(fl); seen <- pres > 0
  gene_chk[[ct]] <- data.frame(
    cell_type = ct, files = length(fl),
    rho_features_vs_barcodes = round(cor(fl_tab$features, fl_tab$barcodes, method = "spearman"), 2),
    genes_in_every_file = sum(in_all), genes_missing_from_some = sum(seen & !in_all),
    detect_pct_in_every_file_median = round(100 * median(det[in_all]) / ntot, 3),
    detect_pct_missing_from_some_median = round(100 * median(det[seen & !in_all]) / ntot, 4),
    detect_pct_missing_from_some_p95 = round(100 * quantile(det[seen & !in_all], 0.95) / ntot, 4),
    stringsAsFactors = FALSE)
  cat(sprintf("  %-17s %d files | barcodes %d | matched %d (%.1f%%) | class agrees %d | pass QC %d | %.1f min\n",
              ct, length(fl), sum(fl_tab$barcodes), sum(fl_tab$matched), 100 * sum(fl_tab$matched) / sum(fl_tab$barcodes),
              sum(fl_tab$class_agrees), sum(fl_tab$pass_qc), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(S); invisible(gc(verbose = FALSE))
}
file_qc <- do.call(rbind, file_log)
write.csv(file_qc, file.path(OUT, "26c_file_qc.csv"), row.names = FALSE)

# =============================================================================
cat("\n==== C. CHECKS ====\n")
cat("  Genes missing from some files (if they are genes without counts, files with fewer nuclei\n",
    " list fewer genes, and the missing genes are rarely detected where present):\n")
print(do.call(rbind, gene_chk), row.names = FALSE)
cat("\n  Donors with >= 50 nuclei after QC:\n")
for (ct in names(TYPES)) {
  ok <- NN[, ct] >= MIN_NUC; un <- dm$Schizophrenia == "Unaffected"
  cat(sprintf("    %-17s %3d of 191 | unaffected %2d (expected about %d) | schizophrenia %2d | median nuclei (included) %.0f\n",
              ct, sum(ok), sum(ok & un), EXPECTED_UNAFFECTED[[ct]], sum(ok & !un), median(NN[ok, ct])))
}

# =============================================================================
cat("\n==== D. AUTHORS' OUTLIER LIST: WHICH DONOR IS EACH METACELL COLUMN? ====\n")
map_rows <- list(); excl_sets <- list()
for (ct in names(TYPES)) {
  mt_tot <- h5_col_totals(file.path(CD, sprintf("BA46.%s.All.noOutliers.counts.metacells.h5", TYPES[[ct]])))
  lab <- suppressWarnings(as.integer(names(mt_tot)))
  for (off in c(0L, 1L)) {
    idx <- match(lab + off, dm$Study_ID); ours <- raw_tot[ct, idx]
    ratio <- mt_tot / ours
    map_rows[[length(map_rows) + 1]] <- data.frame(
      cell_type = ct, labelling = if (off == 0) "label = Study_ID" else "label = Study_ID - 1",
      columns = length(mt_tot), matched_to_a_donor = sum(!is.na(idx)),
      within_1pct = sum(abs(ratio - 1) < 0.01, na.rm = TRUE),
      median_ratio = round(median(ratio, na.rm = TRUE), 4),
      r_log_totals = round(cor(log1p(mt_tot), log1p(ours), use = "complete.obs"), 4),
      stringsAsFactors = FALSE)
  }
}
map_tab <- do.call(rbind, map_rows)
print(map_tab, row.names = FALSE)
win <- vapply(split(map_tab, map_tab$labelling), function(z) all(z$within_1pct >= 0.9 * z$columns), logical(1))
decided <- if (sum(win) == 1) names(win)[win] else NA_character_
cat("\n  Decision (>= 90% of columns within 1% in every cell type):",
    if (is.na(decided)) "UNDECIDED; both lists reported, log before analysis" else decided, "\n")
mt_lab <- suppressWarnings(as.integer(names(h5_col_totals(file.path(CD, "BA46.astrocyte.All.noOutliers.counts.metacells.h5")))))
out_A <- setdiff(dm$Study_ID, mt_lab); out_B <- setdiff(dm$Study_ID, mt_lab + 1L)
outlier <- if (is.na(decided)) rep(NA, nD) else dm$Study_ID %in% (if (grepl("- 1", decided)) out_B else out_A)
if (!is.na(decided)) {
  o <- dm[outlier, c("Study_ID", "Donor", "Age", "Sex", "Schizophrenia")]
  cat(sprintf("  Authors' outlier donors: %d (%d unaffected)\n", nrow(o), sum(o$Schizophrenia == "Unaffected")))
  print(o, row.names = FALSE)
}
write.csv(map_tab, file.path(OUT, "26c_outlier_mapping.csv"), row.names = FALSE)

dt <- data.frame(Study_ID = dm$Study_ID, Donor = dm$Donor, Age = dm$Age, Sex = dm$Sex, PMI = dm$PMI,
                 Schizophrenia = dm$Schizophrenia, batch_primary = prim,
                 batches_with_50_nuclei = nb_50, batches_in_table = nb_tab,
                 n_astrocytes = NN[, "Astrocytes"], n_microglia = NN[, "Microglia"],
                 n_oligodendrocytes = NN[, "Oligodendrocytes"], n_opcs = NN[, "OPCs"],
                 authors_outlier = outlier, stringsAsFactors = FALSE)
write.csv(dt, file.path(OUT, "26c_donor_table.csv"), row.names = FALSE)
cat("\nSaved to:", OUT, "\n")
