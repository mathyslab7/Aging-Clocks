# =============================================================================
# 15b_seaad_relabel.R
# =============================================================================
# SEA-AD replication, step 2b. About 30-45 minutes.
#
# Replaces script 15's cell-type labels, which were found to be unreliable:
# the old rule compared clusters only to each other, so in libraries with no
# real glia (neuron-sorted libraries) it labeled neuron clusters as glia, and
# in some libraries it missed real astrocytes. Found by 15_check_missing_types.R
# BEFORE any clock was applied.
#
# Keeps everything else from script 15 unchanged: the same nuclei (after QC
# and doublet removal), the same clusters, the same normalization. Only the
# rule that names each cluster changes. New rule, using ABSOLUTE marker
# expression (cluster mean of normalized expression, averaged per marker set):
#   - if the neuron set is highest -> "Neu"
#   - otherwise the top glial/vascular set is the label if it is
#       >= 0.5, AND
#       >= 2 x every other glial/vascular set, AND
#       >= 1.5 x the neuron set   (lenient: all glia carry some neuronal
#                                  background RNA, ~0.4-0.6)
#   - else "Ambiguous" (dropped)
#
# Script 15's outputs are left untouched. New outputs go to 15b_... folders.
# It does NOT apply the clocks and looks at no outcomes.
#
# SAFE TO STOP AND RESTART (finished libraries are skipped).
# HOW TO RUN: click Source. Paste me everything from "==== SUMMARY" down.
# =============================================================================

suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

COUNTS_DIR <- "F:/SEA_AD_Aging_Clock/data/DLPFC/counts"
MAP_RDS    <- "F:/SEA_AD_Aging_Clock/outputs/14_library_to_donor/14_library_to_donor.rds"
OLD_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/15_donor_profiles"
OLD_LIB    <- file.path(OLD_DIR, "per_library")
OUT_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/15b_donor_profiles_relabeled"
LIB_DIR    <- file.path(OUT_DIR, "per_library")
dir.create(LIB_DIR, recursive = TRUE, showWarnings = FALSE)
for (f in c(MAP_RDS, OLD_LIB)) if (!file.exists(f)) stop("Missing: ", f)

m14 <- readRDS(MAP_RDS)
map <- m14$map[, c("library", "donor_id")]
h5_path  <- function(L) file.path(COUNTS_DIR, L, "outs", "filtered_feature_bc_matrix.h5")
old_file <- function(L) file.path(OLD_LIB, paste0(L, ".rds"))
miss <- map$library[!file.exists(old_file(map$library))]
if (length(miss)) stop("Script 15 output missing for: ", paste(miss, collapse = ", "))

MARKERS <- list(
  Ast  = c("AQP4", "SLC1A2", "ALDH1L1", "FGFR3", "SLC4A4"),
  Mic  = c("P2RY12", "CSF1R", "CX3CR1", "DOCK8", "APBB1IP"),
  Oli  = c("MOBP", "PLP1", "ST18", "MOG", "OPALIN"),
  Opc  = c("PDGFRA", "VCAN", "CSPG4", "PCDH15"),
  Neu  = c("SNAP25", "RBFOX3", "SYT1", "SLC17A7", "GAD1", "GAD2"),
  Vasc = c("CLDN5", "FLT1", "PDGFRB", "DCN"))
KEEP   <- c("Ast", "Mic", "Oli", "Opc")
NONNEU <- setdiff(names(MARKERS), "Neu")
RULE   <- list(min_abs = 0.5, min_ratio_glia = 2, min_ratio_neu = 1.5)
MIN_NUCLEI  <- 50
settings_id <- paste(deparse(list(MARKERS, RULE)), collapse = "")

writeLines(c(paste("Written:", format(Sys.time())),
             "Labeling rule revised after inspecting cell-type counts (15_check_missing_types.R),",
             "before any clock was applied. Nuclei, QC, doublets and clusters are from script 15.",
             "Markers:", capture.output(str(MARKERS)),
             "Rule:", capture.output(str(RULE)),
             paste("Minimum nuclei per donor per cell type:", MIN_NUCLEI)),
           file.path(OUT_DIR, "15b_settings.txt"))

label_clusters <- function(ab) {
  lab <- vapply(seq_len(nrow(ab)), function(i) {
    s <- ab[i, ]; b <- names(s)[which.max(s)]
    if (b == "Neu") return("Neu")
    ok <- s[[b]] >= RULE$min_abs &&
          s[[b]] >= RULE$min_ratio_glia * max(s[setdiff(NONNEU, b)]) &&
          s[[b]] >= RULE$min_ratio_neu * s[["Neu"]]
    if (ok) b else "Ambiguous"
  }, character(1))
  setNames(lab, rownames(ab))
}

relabel_library <- function(L, donor) {
  old <- readRDS(old_file(L))
  x <- Read10X_h5(h5_path(L), use.names = TRUE)
  if (is.list(x)) x <- x[["Gene Expression"]]
  colnames(x) <- paste0(L, "_", colnames(x))
  if (!all(old$cells$cell %in% colnames(x))) stop("saved nuclei not found in the count file")
  x <- x[, old$cells$cell, drop = FALSE]

  tot <- Matrix::colSums(x)
  lognorm <- x %*% Matrix::Diagonal(x = 1e4 / tot)
  lognorm@x <- log1p(lognorm@x)
  dimnames(lognorm) <- dimnames(x)

  cl  <- old$cells$cluster
  mk  <- intersect(unique(unlist(MARKERS)), rownames(lognorm))
  M   <- as.matrix(lognorm[mk, , drop = FALSE])
  idx <- split(seq_along(cl), cl)
  cm  <- sapply(idx, function(i) rowMeans(M[, i, drop = FALSE]))   # markers x clusters
  ab  <- sapply(MARKERS, function(g) colMeans(cm[intersect(g, rownames(cm)), , drop = FALSE]))
  rownames(ab) <- colnames(cm)                                       # clusters x marker sets
  lab <- label_clusters(ab)
  cell_label <- unname(lab[cl])

  sums <- vapply(KEEP, function(k) {
    i <- which(cell_label == k)
    if (length(i)) Matrix::rowSums(lognorm[, i, drop = FALSE]) else numeric(nrow(lognorm))
  }, numeric(nrow(lognorm)))
  rownames(sums) <- rownames(lognorm)
  n <- vapply(KEEP, function(k) sum(cell_label == k), integer(1))

  all_labels   <- c(names(MARKERS), "Ambiguous")
  label_counts <- vapply(all_labels, function(k) sum(cell_label == k), integer(1))
  marker_sums  <- vapply(all_labels, function(k) {
    i <- which(cell_label == k)
    if (length(i)) rowSums(M[, i, drop = FALSE]) else numeric(nrow(M))
  }, numeric(nrow(M)))
  rownames(marker_sums) <- rownames(M)

  old_lab <- old$cells$label
  list(library = L, donor_id = donor, settings_id = settings_id,
       sums = sums, n = n, label_counts = label_counts, marker_sums = marker_sums,
       cluster_abs = ab, cluster_labels = lab, qc = old$qc,
       old_n = old$n,
       fake_glia_to_neu = sum(old_lab %in% KEEP & cell_label == "Neu"),
       rescued = sum(!(old_lab %in% KEEP) & cell_label %in% KEEP),
       cells = data.frame(cell = old$cells$cell, cluster = cl,
                          label = cell_label, label_old = old_lab,
                          stringsAsFactors = FALSE))
}

# ---- Main loop (resumable) ---------------------------------------------------
lib_file <- function(L) file.path(LIB_DIR, paste0(L, ".rds"))
is_done  <- function(L) {
  f <- lib_file(L)
  file.exists(f) && identical(tryCatch(readRDS(f)$settings_id, error = function(e) ""),
                              settings_id)
}
errors <- data.frame(library = character(0), error = character(0))
times  <- numeric(0)
for (j in seq_len(nrow(map))) {
  L <- map$library[j]
  if (is_done(L)) { cat(sprintf("[%3d/%d] %s already done, skipping\n", j, nrow(map), L)); next }
  t0 <- Sys.time()
  res <- tryCatch(relabel_library(L, map$donor_id[j]), error = function(e) conditionMessage(e))
  if (is.character(res)) {
    errors <- rbind(errors, data.frame(library = L, error = res))
    cat(sprintf("[%3d/%d] %s FAILED: %s\n", j, nrow(map), L, res)); next
  }
  saveRDS(res, lib_file(L))
  times <- c(times, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(sprintf("[%3d/%d] %s | Ast %4d Mic %4d Oli %5d Opc %4d | was %4d %4d %5d %4d | %2.0fs, ~%2.0f min left\n",
              j, nrow(map), L, res$n["Ast"], res$n["Mic"], res$n["Oli"], res$n["Opc"],
              res$old_n["Ast"], res$old_n["Mic"], res$old_n["Oli"], res$old_n["Opc"],
              tail(times, 1), mean(times) * (nrow(map) - j) / 60))
  rm(res); invisible(gc(verbose = FALSE))
}
if (nrow(errors)) {
  write.csv(errors, file.path(OUT_DIR, "15b_ERRORS.csv"), row.names = FALSE)
  print(errors)
  stop(nrow(errors), " libraries failed (saved to 15b_ERRORS.csv). Paste the table above to Claude.")
}

# ---- Combine into donor profiles ---------------------------------------------
cat("\nAll libraries relabeled. Combining per donor...\n")
acc <- list(); ncell <- list(); genes <- NULL
lib_rows <- list(); mk_sums <- NULL; mk_n <- NULL
for (L in map$library) {
  r <- readRDS(lib_file(L)); d <- r$donor_id
  if (is.null(genes)) genes <- rownames(r$sums)
  if (!identical(rownames(r$sums), genes)) stop("Gene order differs in ", L)
  if (is.null(acc[[d]])) { acc[[d]] <- r$sums; ncell[[d]] <- r$n
  } else { acc[[d]] <- acc[[d]] + r$sums; ncell[[d]] <- ncell[[d]] + r$n }
  lib_rows[[L]] <- data.frame(r$qc, t(r$label_counts),
                              t(setNames(r$old_n, paste0(KEEP, "_old"))),
                              fake_glia_to_neu = r$fake_glia_to_neu, rescued = r$rescued,
                              check.names = FALSE)
  mk_sums <- if (is.null(mk_sums)) r$marker_sums else mk_sums + r$marker_sums
  mk_n    <- if (is.null(mk_n)) r$label_counts else mk_n + r$label_counts
}
donors  <- sort(names(acc))
n_cells <- do.call(rbind, ncell[donors]); rownames(n_cells) <- donors
profiles <- lapply(KEEP, function(k) {
  m <- t(vapply(donors, function(d) acc[[d]][, k] / max(ncell[[d]][k], 1),
                numeric(length(genes))))
  dimnames(m) <- list(donors, genes)
  m[n_cells[, k] == 0, ] <- NA
  m
})
names(profiles) <- KEEP
lib_tab <- do.call(rbind, lib_rows)
write.csv(lib_tab, file.path(OUT_DIR, "15b_library_labels.csv"), row.names = FALSE)
write.csv(data.frame(donor_id = donors, n_cells, check.names = FALSE),
          file.path(OUT_DIR, "15b_nuclei_per_donor.csv"), row.names = FALSE)
saveRDS(list(profiles = profiles, n_cells = n_cells, genes = genes, min_nuclei = MIN_NUCLEI,
             settings_file = file.path(OUT_DIR, "15b_settings.txt")),
        file.path(OUT_DIR, "15b_donor_profiles.rds"))

# ---- Summary -----------------------------------------------------------------
cat("\n==== SUMMARY ====\n")
cat("Libraries:", nrow(lib_tab), " | Donors:", length(donors), "\n")
cat("\nNuclei per label (new), all libraries:\n"); print(mk_n)
cat("\nKept glia, old vs new:\n")
cmp <- rbind(old = colSums(lib_tab[, paste0(KEEP, "_old")]), new = colSums(lib_tab[, KEEP]))
colnames(cmp) <- KEEP; print(cmp)
cat("\nNuclei that were labeled glia before but are neurons:", sum(lib_tab$fake_glia_to_neu),
    "in", sum(lib_tab$fake_glia_to_neu > 0), "libraries\n")
cat("Nuclei newly recovered as glia:", sum(lib_tab$rescued),
    "in", sum(lib_tab$rescued > 0), "libraries\n")

cat("\nMarker check (new): mean expression of each marker set, by label\n")
cat("(each row should be highest in its own column)\n")
mk_mean <- sweep(mk_sums, 2, pmax(mk_n, 1), "/")
print(round(t(vapply(names(MARKERS), function(s) {
  g <- intersect(MARKERS[[s]], rownames(mk_mean)); colMeans(mk_mean[g, , drop = FALSE])
}, numeric(ncol(mk_mean)))), 2))

no_glia <- lib_tab[rowSums(lib_tab[, KEEP]) == 0, c("library", "donor_id", "n_kept", "Neu")]
cat("\nLibraries with no glia at all (likely neuron-sorted):", nrow(no_glia), "\n")
if (nrow(no_glia)) print(no_glia, row.names = FALSE)

cat("\nDonors with at least", MIN_NUCLEI, "nuclei, per cell type:\n")
print(colSums(n_cells >= MIN_NUCLEI))
cat("\nMedian nuclei per donor:\n"); print(apply(n_cells, 2, median))
dn <- m14$donors
cat("\nDonors below", MIN_NUCLEI, "nuclei in any cell type:\n")
lowd <- rownames(n_cells)[apply(n_cells < MIN_NUCLEI, 1, any)]
if (length(lowd)) print(data.frame(donor_id = lowd, dn[match(lowd, dn$donor_id),
                                    c("dataset", "age_raw", "adnc")],
                                   n_cells[lowd, , drop = FALSE]), row.names = FALSE)
cat("\nReference donors:\n")
ref <- dn$donor_id[dn$dataset == "Reference"]
print(data.frame(donor_id = ref, age = dn$age_raw[match(ref, dn$donor_id)],
                 n_cells[ref, , drop = FALSE]), row.names = FALSE)
cat("\nSaved to:", OUT_DIR, "\n")
