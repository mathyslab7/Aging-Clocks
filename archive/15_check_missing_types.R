# =============================================================================
# 15_check_missing_types.R
# =============================================================================
# Quick diagnostic (a few minutes). Nothing is overwritten.
#
# Some libraries ended up with zero astrocytes, microglia, oligodendrocytes or
# OPCs, including two Reference donors. This script looks at just those
# libraries, using the SAME nuclei and clusters script 15 saved, and shows for
# every cluster:
#   - its absolute marker expression (mean normalized expression of each
#     marker set), which doesn't depend on what the other clusters are
#   - the label it got in script 15 ("old")
#   - the label a composition-independent rule would give ("new"):
#       best marker set >= 0.5 AND at least 2x the next-best set
#
# It does NOT apply the clocks and looks at no outcomes.
#
# HOW TO RUN: click Source. Then upload
#   F:/SEA_AD_Aging_Clock/outputs/15_donor_profiles/15_check_missing_types.txt
# =============================================================================

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

COUNTS_DIR <- "F:/SEA_AD_Aging_Clock/data/DLPFC/counts"
OUT_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/15_donor_profiles"
LIB_DIR    <- file.path(OUT_DIR, "per_library")
f_qc <- file.path(OUT_DIR, "15_library_qc.csv")
if (!file.exists(f_qc)) stop("Missing ", f_qc, ". Run script 15 first.")

KEEP <- c("Ast", "Mic", "Oli", "Opc")
MARKERS <- list(
  Ast  = c("AQP4", "SLC1A2", "ALDH1L1", "FGFR3", "SLC4A4"),
  Mic  = c("P2RY12", "CSF1R", "CX3CR1", "DOCK8", "APBB1IP"),
  Oli  = c("MOBP", "PLP1", "ST18", "MOG", "OPALIN"),
  Opc  = c("PDGFRA", "VCAN", "CSPG4", "PCDH15"),
  Neu  = c("SNAP25", "RBFOX3", "SYT1", "SLC17A7", "GAD1", "GAD2"),
  Vasc = c("CLDN5", "FLT1", "PDGFRB", "DCN"))
NEW_RULE <- list(min_abs = 0.5, min_ratio = 2)

sink(file.path(OUT_DIR, "15_check_missing_types.txt"), split = TRUE)

qc <- read.csv(f_qc, check.names = FALSE)
flag <- qc$library[apply(qc[, KEEP] < 20, 1, any)]
cat("Libraries with < 20 nuclei of at least one kept cell type:", length(flag), "\n\n")
print(qc[qc$library %in% flag,
         c("library", "donor_id", "n_kept", "n_clusters", KEEP, "Neu", "Vasc", "Ambiguous")],
      row.names = FALSE)

totals <- list()
for (L in flag) {
  r <- readRDS(file.path(LIB_DIR, paste0(L, ".rds")))
  x <- Read10X_h5(file.path(COUNTS_DIR, L, "outs", "filtered_feature_bc_matrix.h5"),
                  use.names = TRUE)
  if (is.list(x)) x <- x[["Gene Expression"]]
  colnames(x) <- paste0(L, "_", colnames(x))
  if (!all(r$cells$cell %in% colnames(x))) stop("Saved nuclei not found in ", L)
  x <- x[, r$cells$cell, drop = FALSE]

  tot <- Matrix::colSums(x)
  mk  <- intersect(unique(unlist(MARKERS)), rownames(x))
  M   <- log1p(sweep(as.matrix(x[mk, , drop = FALSE]), 2, 1e4 / tot, "*"))
  cl  <- r$cells$cluster
  cm  <- sapply(split(seq_along(cl), cl), function(i) rowMeans(M[, i, drop = FALSE]))
  ab  <- sapply(MARKERS, function(g) colMeans(cm[intersect(g, rownames(cm)), , drop = FALSE]))
  rownames(ab) <- colnames(cm)                                   # clusters x marker sets

  srt  <- t(apply(ab, 1, sort, decreasing = TRUE))
  best <- colnames(ab)[apply(ab, 1, which.max)]
  new  <- ifelse(srt[, 1] >= NEW_RULE$min_abs & srt[, 1] >= NEW_RULE$min_ratio * srt[, 2],
                 best, "Ambiguous")
  n    <- as.integer(table(cl)[rownames(ab)])
  out  <- data.frame(cluster = rownames(ab), n_nuclei = n, round(ab, 2),
                     old = unname(r$cluster_labels[rownames(ab)]), new = unname(new),
                     check.names = FALSE)

  cat("\n=================================================================\n")
  cat(L, "| donor", r$donor_id, "|", ncol(x), "nuclei,", nrow(out), "clusters\n")
  cat("Absolute marker expression per cluster (largest clusters first):\n")
  print(out[order(-out$n_nuclei), ], row.names = FALSE)
  old_n <- sapply(KEEP, function(k) sum(out$n_nuclei[out$old == k]))
  new_n <- sapply(KEEP, function(k) sum(out$n_nuclei[out$new == k]))
  cat("Kept nuclei  old:", paste(KEEP, old_n, collapse = "  "), "\n")
  cat("             new:", paste(KEEP, new_n, collapse = "  "), "\n")
  totals[[L]] <- data.frame(library = L, donor_id = r$donor_id,
                            t(setNames(old_n, paste0(KEEP, "_old"))),
                            t(setNames(new_n, paste0(KEEP, "_new"))))
  rm(x, M); invisible(gc(verbose = FALSE))
}

cat("\n==== OLD vs NEW kept nuclei, flagged libraries ====\n")
print(do.call(rbind, totals), row.names = FALSE)
sink()
cat("\nSaved: ", file.path(OUT_DIR, "15_check_missing_types.txt"), "\n")
