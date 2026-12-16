# =============================================================================
# 15_seaad_donor_profiles.R
# =============================================================================
# SEA-AD replication, step 2. The long one: roughly 3-6 hours. Overnight is fine.
#
# Reads the 183 SEA-AD DLPFC count files ONE AT A TIME. For each library:
#   1. QC       Keeps nuclei with 1,200-100,000 UMIs, 800-12,000 genes and
#               < 5% mitochondrial reads (the clock authors' own thresholds).
#   2. Doublets Removes doublets with scDblFinder (also what the authors used).
#   3. Normalize Exactly as in ROSMAP: counts / total x 10,000, then log(1 + x).
#   4. Label    Clusters the library, then names each cluster from canonical
#               marker genes (astrocyte, microglia, oligodendrocyte, OPC,
#               neuron, vascular). Clusters that look like two cell types at
#               once are dropped as "Ambiguous". Labels are given to whole
#               clusters, so no single gene can pick out individual nuclei.
#   5. Save     Per cell type: the sum of normalized expression and the number
#               of nuclei, so libraries can be combined per donor.
#
# At the end it combines each donor's libraries into one averaged profile per
# cell type (astrocytes, microglia, oligodendrocytes, OPCs).
#
# It also saves each library's batch and RIN from the assay metadata, where
# they can be matched, so we can check later that batch doesn't mimic age.
#
# It does NOT apply the clocks and looks at no outcomes.
#
# SAFE TO STOP AND RESTART. Finished libraries are saved and skipped next time.
# If a library fails, the error is logged and the loop moves on; the combine
# step only runs once every library has finished.
#
# BEFORE RUNNING, once only, if any of these are missing:
#   install.packages(c("hdf5r", "BiocManager"))
#   BiocManager::install(c("scDblFinder", "SingleCellExperiment"))
#
# HOW TO RUN: click Source. Leave RStudio open.
# When it finishes, paste me everything from "==== SUMMARY" down.
# =============================================================================

for (p in c("Seurat", "Matrix", "hdf5r", "scDblFinder", "SingleCellExperiment")) {
  if (!requireNamespace(p, quietly = TRUE)) stop(
    "Package '", p, "' is not installed. Install it, then run again:\n  ",
    if (p %in% c("scDblFinder", "SingleCellExperiment"))
      sprintf('BiocManager::install("%s")', p) else sprintf('install.packages("%s")', p))
}
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

COUNTS_DIR <- "F:/SEA_AD_Aging_Clock/data/DLPFC/counts"
MAP_RDS    <- "F:/SEA_AD_Aging_Clock/outputs/14_library_to_donor/14_library_to_donor.rds"
OUT_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/15_donor_profiles"
LIB_DIR    <- file.path(OUT_DIR, "per_library")
dir.create(LIB_DIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(MAP_RDS)) stop("Run script 14 first. Missing: ", MAP_RDS)

m14 <- readRDS(MAP_RDS)
map <- m14$map[, c("library", "donor_id")]
h5_path <- function(L) file.path(COUNTS_DIR, L, "outs", "filtered_feature_bc_matrix.h5")
missing_h5 <- map$library[!file.exists(h5_path(map$library))]
if (length(missing_h5)) stop("Missing count files: ", paste(missing_h5, collapse = ", "))

# ---- Library batches and RIN (to check later that batch doesn't mimic age) --
ASSAY_CSV <- "F:/SEA_AD_Aging_Clock/data/metadata/SEA-AD_assay_snRNAseq_metadata.csv"
batches <- data.frame(library = m14$map$library, donor_id = m14$map$donor_id,
                      specimen_id = m14$map$specimen_id, stringsAsFactors = FALSE)
batches$libraryBatch <- NA_character_; batches$sequencingBatch <- NA_character_
batches$RIN <- NA_real_
if (file.exists(ASSAY_CSV)) {
  a <- read.csv(ASSAY_CSV, colClasses = "character", check.names = FALSE)
  k <- match(batches$specimen_id, a$specimenID)
  k2 <- match(sub("_[A-Z][0-9]{2}$", "", batches$specimen_id), a$specimenID)
  k[is.na(k)] <- k2[is.na(k)]
  batches$libraryBatch    <- a$libraryBatch[k]
  batches$sequencingBatch <- a$sequencingBatch[k]
  batches$RIN             <- suppressWarnings(as.numeric(a$RIN[k]))
}
write.csv(batches, file.path(OUT_DIR, "15_library_batches.csv"), row.names = FALSE)
cat("Library batch found for", sum(!is.na(batches$libraryBatch)), "of",
    nrow(batches), "libraries\n")

# ---- Fixed settings (saved to 15_settings.txt before anything runs) ---------
QC <- list(min_umi = 1200, max_umi = 1e5, min_genes = 800, max_genes = 12000,
           max_mito_pct = 5)
MARKERS <- list(
  Ast  = c("AQP4", "SLC1A2", "ALDH1L1", "FGFR3", "SLC4A4"),
  Mic  = c("P2RY12", "CSF1R", "CX3CR1", "DOCK8", "APBB1IP"),
  Oli  = c("MOBP", "PLP1", "ST18", "MOG", "OPALIN"),
  Opc  = c("PDGFRA", "VCAN", "CSPG4", "PCDH15"),
  Neu  = c("SNAP25", "RBFOX3", "SYT1", "SLC17A7", "GAD1", "GAD2"),
  Vasc = c("CLDN5", "FLT1", "PDGFRB", "DCN"))
KEEP       <- c("Ast", "Mic", "Oli", "Opc")
LABEL_RULE <- list(min_score = 1.0, min_margin = 0.5)   # in z-units across clusters
CLUSTER    <- list(n_hvg = 2000, n_pcs = 30, dims = 1:20, resolution = 1.0)
MIN_NUCLEI <- 50                                         # same donor threshold as ROSMAP
settings_id <- paste(deparse(list(QC, MARKERS, LABEL_RULE, CLUSTER)), collapse = "")

writeLines(c(paste("Written:", format(Sys.time())),
             "QC:", capture.output(str(QC)),
             "Markers:", capture.output(str(MARKERS)),
             "Label rule:", capture.output(str(LABEL_RULE)),
             "Clustering:", capture.output(str(CLUSTER)),
             paste("Minimum nuclei per donor per cell type:", MIN_NUCLEI)),
           file.path(OUT_DIR, "15_settings.txt"))

# ---- Pre-check: every file opens and has the same gene list -----------------
read_features <- function(path) {
  h <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h$close_all())
  data.frame(id   = h[["matrix/features/id"]][],
             type = h[["matrix/features/feature_type"]][],
             stringsAsFactors = FALSE)
}
cat("Checking gene lists in all", nrow(map), "files...\n")
ref_ids <- NULL; mismatch <- character(0)
for (L in map$library) {
  ft <- tryCatch(read_features(h5_path(L)), error = function(e) NULL)
  if (is.null(ft)) stop("Could not read the gene list in ", L, ". The file may be damaged.")
  ge <- ft$id[ft$type == "Gene Expression"]
  if (is.null(ref_ids)) ref_ids <- ge else if (!identical(ge, ref_ids)) mismatch <- c(mismatch, L)
}
if (length(mismatch)) stop(length(mismatch), " libraries use a different gene list from the ",
                           "first one (different Cell Ranger reference?): ",
                           paste(head(mismatch, 10), collapse = ", "))
cat("OK: all files share the same", length(ref_ids), "genes.\n\n")

# ---- One library -------------------------------------------------------------
process_library <- function(L, donor) {
  set.seed(1)
  x <- Read10X_h5(h5_path(L), use.names = TRUE)
  if (is.list(x)) x <- x[["Gene Expression"]]
  colnames(x) <- paste0(L, "_", colnames(x))
  n_raw <- ncol(x)

  # 1. QC
  umi   <- Matrix::colSums(x)
  ngene <- Matrix::colSums(x > 0)
  pmito <- 100 * Matrix::colSums(x[grepl("^MT-", rownames(x)), , drop = FALSE]) / pmax(umi, 1)
  pass  <- umi >= QC$min_umi & umi <= QC$max_umi & ngene >= QC$min_genes &
           ngene <= QC$max_genes & pmito < QC$max_mito_pct
  x <- x[, pass, drop = FALSE]; pmito <- pmito[pass]
  n_qc <- ncol(x)
  if (n_qc < 200) stop("only ", n_qc, " nuclei passed QC")

  # 2. Doublets
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = x))
  sce <- scDblFinder::scDblFinder(sce, verbose = FALSE)
  is_dbl <- sce$scDblFinder.class == "doublet"
  rm(sce)
  x <- x[, !is_dbl, drop = FALSE]; pmito <- pmito[!is_dbl]

  # 3. Normalize (same as ROSMAP)
  tot <- Matrix::colSums(x)
  lognorm <- x %*% Matrix::Diagonal(x = 1e4 / tot)
  lognorm@x <- log1p(lognorm@x)
  dimnames(lognorm) <- dimnames(x)

  # 4. Cluster, then label clusters from markers
  so <- suppressWarnings(CreateSeuratObject(counts = x, min.cells = 0, min.features = 0))
  so <- NormalizeData(so, verbose = FALSE)
  so <- FindVariableFeatures(so, nfeatures = CLUSTER$n_hvg, verbose = FALSE)
  so <- ScaleData(so, verbose = FALSE)
  so <- RunPCA(so, npcs = CLUSTER$n_pcs, verbose = FALSE)
  so <- FindNeighbors(so, dims = CLUSTER$dims, verbose = FALSE)
  so <- FindClusters(so, resolution = CLUSTER$resolution, verbose = FALSE)
  cl <- as.character(so@meta.data[colnames(x), "seurat_clusters"])
  rm(so)
  if (length(unique(cl)) < 3) stop("fewer than 3 clusters; cannot label")

  mk <- intersect(unique(unlist(MARKERS)), rownames(lognorm))
  M  <- as.matrix(lognorm[mk, , drop = FALSE])
  idx <- split(seq_along(cl), cl)
  cl_means <- sapply(idx, function(i) rowMeans(M[, i, drop = FALSE]))   # markers x clusters
  z <- t(scale(t(cl_means))); z[is.na(z)] <- 0
  scores <- sapply(MARKERS, function(g) {
    g <- intersect(g, rownames(z))
    if (length(g)) colMeans(z[g, , drop = FALSE]) else rep(0, ncol(z))
  })                                                                     # clusters x classes
  rownames(scores) <- colnames(z)
  srt    <- t(apply(scores, 1, sort, decreasing = TRUE))
  best   <- colnames(scores)[apply(scores, 1, which.max)]
  margin <- srt[, 1] - srt[, 2]
  lab <- ifelse(srt[, 1] >= LABEL_RULE$min_score & margin >= LABEL_RULE$min_margin,
                best, "Ambiguous")
  names(lab) <- rownames(scores)
  cell_label <- unname(lab[cl])

  # 5. Sums per kept cell type
  sums <- vapply(KEEP, function(k) {
    i <- which(cell_label == k)
    if (length(i)) Matrix::rowSums(lognorm[, i, drop = FALSE]) else numeric(nrow(lognorm))
  }, numeric(nrow(lognorm)))
  rownames(sums) <- rownames(lognorm)
  n <- vapply(KEEP, function(k) sum(cell_label == k), integer(1))

  all_labels <- c(names(MARKERS), "Ambiguous")
  label_counts <- vapply(all_labels, function(k) sum(cell_label == k), integer(1))
  marker_sums <- vapply(all_labels, function(k) {
    i <- which(cell_label == k)
    if (length(i)) rowSums(M[, i, drop = FALSE]) else numeric(nrow(M))
  }, numeric(nrow(M)))
  rownames(marker_sums) <- rownames(M)

  list(library = L, donor_id = donor, settings_id = settings_id,
       sums = sums, n = n, label_counts = label_counts, marker_sums = marker_sums,
       qc = data.frame(library = L, donor_id = donor, n_raw = n_raw, n_qc_pass = n_qc,
                       n_doublet = sum(is_dbl), n_kept = ncol(x),
                       n_clusters = length(idx), median_umi = median(tot),
                       median_genes = median(Matrix::colSums(x > 0)),
                       stringsAsFactors = FALSE),
       cluster_scores = scores, cluster_labels = lab,
       cells = data.frame(cell = colnames(x), cluster = cl, label = cell_label,
                          umi = tot, pct_mito = pmito, stringsAsFactors = FALSE))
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
  res <- tryCatch(process_library(L, map$donor_id[j]),
                  error = function(e) conditionMessage(e))
  if (is.character(res)) {
    errors <- rbind(errors, data.frame(library = L, error = res))
    cat(sprintf("[%3d/%d] %s FAILED: %s\n", j, nrow(map), L, res))
    next
  }
  saveRDS(res, lib_file(L))
  times <- c(times, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  remaining <- nrow(map) - j
  cat(sprintf("[%3d/%d] %s  kept %5d | Ast %4d Mic %4d Oli %5d Opc %4d | %3.0fs, ~%3.0f min left\n",
              j, nrow(map), L, res$qc$n_kept, res$n["Ast"], res$n["Mic"], res$n["Oli"],
              res$n["Opc"], tail(times, 1), mean(times) * remaining / 60))
  rm(res); invisible(gc(verbose = FALSE))
}
if (nrow(errors)) {
  write.csv(errors, file.path(OUT_DIR, "15_ERRORS.csv"), row.names = FALSE)
  print(errors)
  stop(nrow(errors), " libraries failed (saved to 15_ERRORS.csv). Paste the table above ",
       "to Claude. Finished libraries are saved, so a rerun only redoes the failed ones.")
}

# ---- Combine libraries into donor profiles ---------------------------------
cat("\nAll libraries done. Combining per donor...\n")
acc <- list(); ncell <- list(); genes <- NULL
qc_all <- list(); lab_counts <- list(); mk_sums <- NULL; mk_n <- NULL
for (L in map$library) {
  r <- readRDS(lib_file(L)); d <- r$donor_id
  if (is.null(genes)) genes <- rownames(r$sums)
  if (!identical(rownames(r$sums), genes)) stop("Gene order differs in ", L)
  if (is.null(acc[[d]])) { acc[[d]] <- r$sums; ncell[[d]] <- r$n
  } else { acc[[d]] <- acc[[d]] + r$sums; ncell[[d]] <- ncell[[d]] + r$n }
  qc_all[[L]] <- cbind(r$qc, t(r$label_counts))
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
qc_tab <- do.call(rbind, qc_all)
write.csv(qc_tab, file.path(OUT_DIR, "15_library_qc.csv"), row.names = FALSE)
write.csv(data.frame(donor_id = donors, n_cells, check.names = FALSE),
          file.path(OUT_DIR, "15_nuclei_per_donor.csv"), row.names = FALSE)
saveRDS(list(profiles = profiles, n_cells = n_cells, genes = genes,
             min_nuclei = MIN_NUCLEI, settings_file = file.path(OUT_DIR, "15_settings.txt")),
        file.path(OUT_DIR, "15_donor_profiles.rds"))

# ---- Summary -----------------------------------------------------------------
cat("\n==== SUMMARY ====\n")
cat("Libraries:", nrow(qc_tab), " | Donors:", length(donors), "\n")
cat("Nuclei: raw", sum(qc_tab$n_raw), "| passed QC", sum(qc_tab$n_qc_pass),
    "| doublets removed", sum(qc_tab$n_doublet), "| kept", sum(qc_tab$n_kept), "\n")
cat("\nNuclei per label (all libraries):\n"); print(mk_n)
cat("\nMarker check: mean normalized expression of each marker set, by label\n")
cat("(each row should be highest in its own column)\n")
mk_mean <- sweep(mk_sums, 2, pmax(mk_n, 1), "/")
set_means <- t(vapply(names(MARKERS), function(s) {
  g <- intersect(MARKERS[[s]], rownames(mk_mean)); colMeans(mk_mean[g, , drop = FALSE])
}, numeric(ncol(mk_mean))))
print(round(set_means, 2))
cat("\nDonors with at least", MIN_NUCLEI, "nuclei, per cell type:\n")
print(colSums(n_cells >= MIN_NUCLEI))
cat("\nMedian nuclei per donor:\n"); print(apply(n_cells, 2, median))
ref <- m14$donors$donor_id[m14$donors$dataset == "Reference"]
cat("\nReference donors (ages 29-60), nuclei per cell type:\n")
print(n_cells[rownames(n_cells) %in% ref, , drop = FALSE])
amb <- qc_tab$Ambiguous / pmax(qc_tab$n_kept, 1)
cat("\nLibraries with > 20% ambiguous nuclei:", sum(amb > 0.2), "\n")
low <- qc_tab$library[qc_tab$Mic < 20 | qc_tab$Opc < 20 | qc_tab$Ast < 20]
cat("Libraries with < 20 astrocytes, microglia or OPCs:", length(low), "\n")
if (length(low)) cat("  ", paste(head(low, 15), collapse = ", "), "\n")
cat("\nLibrary batch found for", sum(!is.na(batches$libraryBatch)), "of",
    nrow(batches), "libraries (Reference donors:",
    sum(!is.na(batches$libraryBatch[batches$donor_id %in% ref])), "of",
    sum(batches$donor_id %in% ref), ")\n")
cat("\nSaved to:", OUT_DIR, "\n")
