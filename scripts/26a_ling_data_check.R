# =============================================================================
# 26a_ling_data_check.R      Ling et al. 2024 (NeMO open data): check before plan section 12
# =============================================================================
# Read-only. Applies NO clock (only counts how much clock weight the genes cover,
# as the SEA-AD gate did before the clocks were applied). About 5-10 minutes:
# reads the 70 MB per-nucleus metadata, downloads the Ensembl 89 annotation
# (about 45 MB) and reads it and the Ensembl 93 annotation already on F:.
#
#   1. Donors: age by schizophrenia status, sex, PMI, batches
#   2. Donors the authors left out of their "noOutliers" metacell files
#   3. Nuclei: do the per-reaction cell-type files match the per-nucleus metadata?
#      cell classes, doublets, our QC thresholds, donors with >= 50 nuclei
#   4. Gene names: which Ensembl release they match; clock weight found by name
#      and by Ensembl ID; genes that name matching would assign to the wrong gene
#
# HOW TO RUN: click Source. Paste everything from "==== 1." down.
# =============================================================================

suppressPackageStartupMessages(library(hdf5r))
options(width = 160, timeout = 900)

D   <- "F:/Published_data/Ling_2024"
OD  <- file.path(D, "other")
CD  <- file.path(D, "counts")
GM  <- "F:/SEA_AD_Aging_Clock/outputs/16a_clock_gene_map/16a_clock_gene_map.csv"
G93 <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching/Homo_sapiens.GRCh38.93.gtf.gz"
G89 <- file.path(OD, "Homo_sapiens.GRCh38.89.gtf.gz")
CLK <- "F:/scentropy/ROSMAP/aging_clock"
CL  <- c(Astrocytes = "Supplementary_Data_5n.csv", Microglia = "Supplementary_Data_5o.csv",
         Oligodendrocytes = "Supplementary_Data_5m.csv", OPCs = "Supplementary_Data_5p.csv")
GLIA <- c(Astrocytes = "astrocyte", Microglia = "microglia",
          Oligodendrocytes = "oligodendrocyte", OPCs = "polydendrocyte")

for (f in c(GM, G93, file.path(OD, "SZvillage_donorMetadata.txt"), file.path(OD, "BA46.jointMetadata.txt.gz")))
  if (!file.exists(f)) stop("Missing: ", f)
if (!file.exists(G89))
  download.file("https://ftp.ensembl.org/pub/release-89/gtf/homo_sapiens/Homo_sapiens.GRCh38.89.gtf.gz",
                G89, mode = "wb")

h5get <- function(p, what) { h <- H5File$new(p, mode = "r"); on.exit(h$close_all()); h[[what]][] }
gtf_genes <- function(path) {
  con <- gzfile(path); L <- readLines(con); close(con)
  L <- L[!startsWith(L, "#") & grepl("\tgene\t", L, fixed = TRUE)]
  ga <- function(k) {
    o <- rep(NA_character_, length(L)); h <- grepl(paste0(k, ' "'), L, fixed = TRUE)
    o[h] <- sub(paste0(".*", k, ' "([^"]*)".*'), "\\1", L[h]); o
  }
  data.frame(id = ga("gene_id"), name = ga("gene_name"), stringsAsFactors = FALSE)
}
tab_txt <- function(x) { t <- table(x, useNA = "ifany"); paste(sprintf("%s %d", names(t), t), collapse = "; ") }

# =============================================================================
dm <- read.delim(file.path(OD, "SZvillage_donorMetadata.txt"), check.names = FALSE, stringsAsFactors = FALSE)
cat("\n==== 1. DONORS ====\n")
ag <- cut(dm$Age, c(-Inf, 39, 59, 69, 79, 89, Inf),
          labels = c("<40", "40-59", "60-69", "70-79", "80-89", "90+"))
print(table(Schizophrenia = dm$Schizophrenia, Age = ag))
for (s in sort(unique(dm$Schizophrenia))) {
  k <- dm$Schizophrenia == s; a <- dm$Age[k]
  cat(sprintf("  %-10s %3d donors | age %d-%d, median %.0f, SD %.1f | female %d | PMI median %.1f h\n",
              s, sum(k), min(a), max(a), median(a), sd(a), sum(dm$Sex[k] == "Female"),
              median(dm$PMI[k], na.rm = TRUE)))
}
bc <- grep("^Batch", names(dm), value = TRUE); nb <- rowSums(dm[, bc])
cat("  Batches per donor:", tab_txt(nb), "\n")
cat("  Donors per batch: ", paste(colSums(dm[, bc]), collapse = ", "), "\n")

# =============================================================================
cat("\n==== 2. DONORS LEFT OUT OF THE AUTHORS' noOutliers METACELLS ====\n")
for (ct in names(GLIA)) {
  p <- file.path(CD, sprintf("BA46.%s.All.noOutliers.counts.metacells.h5", GLIA[[ct]]))
  if (!file.exists(p)) { cat("  ", ct, ": file not found\n"); next }
  mb <- as.character(h5get(p, "matrix/barcodes"))
  idcol <- if (mean(mb %in% dm$Donor) >= mean(mb %in% as.character(dm$Study_ID))) "Donor" else "Study_ID"
  miss <- dm[!as.character(dm[[idcol]]) %in% mb, ]
  cat(sprintf("  %-17s %d donors in file (IDs = %s); left out %d: %s\n", ct, length(mb), idcol, nrow(miss),
              paste(sprintf("%s (%d y, %s)", miss$Donor, miss$Age, substr(miss$Schizophrenia, 1, 1)),
                    collapse = ", ")))
}

# =============================================================================
cat("\n==== 3. NUCLEI ====\n")
cols <- c("PREFIX", "CELL_BARCODE", "DONOR", "cellclass", "doublet", "NUM_TRANSCRIPTS", "NUM_GENES", "pct_mt")
jf <- file.path(OD, "BA46.jointMetadata.txt.gz")
jm <- if (requireNamespace("data.table", quietly = TRUE)) {
  as.data.frame(data.table::fread(jf, select = cols))
} else {
  read.delim(gzfile(jf), check.names = FALSE, stringsAsFactors = FALSE)[, cols]
}
cat(sprintf("  %d nuclei | %d reactions | %d donors (%d of them in the donor table)\n", nrow(jm),
            length(unique(jm$PREFIX)), length(unique(jm$DONOR)), sum(unique(jm$DONOR) %in% dm$Donor)))
cat("  cellclass:", tab_txt(jm$cellclass), "\n")
cat("  doublet:  ", tab_txt(jm$doublet), "\n")
cat("  pct_mt range:", paste(signif(range(jm$pct_mt, na.rm = TRUE), 3), collapse = " to "),
    "(a fraction if the maximum is <= 1)\n")

f1 <- list.files(CD, pattern = "^BA46_05-07-2019_rxn2_MyelinRemoved.*astrocyte\\.All\\.counts\\.h5$",
                 full.names = TRUE)[1]
b1 <- as.character(h5get(f1, "matrix/barcodes"))
pfx <- sub("(_rxn[0-9]+).*$", "\\1", basename(f1))
j1 <- jm[jm$PREFIX == pfx, ]
hit <- match(sub("-1$", "", b1), j1$CELL_BARCODE)
cat(sprintf("  Check file %s ... astrocyte.All.counts.h5:\n", pfx))
cat(sprintf("    %d barcodes (e.g. %s); %d found in the metadata for %s\n",
            length(b1), b1[1], sum(!is.na(hit)), pfx))
cat("    their cellclass:", tab_txt(j1$cellclass[hit[!is.na(hit)]]),
    "| donors:", length(unique(j1$DONOR[hit[!is.na(hit)]])), "\n")

qc <- with(jm, NUM_TRANSCRIPTS >= 1200 & NUM_TRANSCRIPTS <= 1e5 & NUM_GENES >= 800 & NUM_GENES <= 12000 &
               pct_mt < 0.05 & !(doublet %in% TRUE))
qc[is.na(qc)] <- FALSE
ctrl <- dm$Donor[dm$Schizophrenia == "Unaffected"]
cat("  Glial nuclei passing our QC (1,200-100,000 UMIs, 800-12,000 genes, < 5% mitochondrial, not doublet):\n")
for (ct in names(GLIA)) {
  k <- jm$cellclass %in% GLIA[[ct]]
  t <- table(jm$DONOR[k & qc])
  cat(sprintf("    %-17s %8d of %8d pass | donors with >= 50 nuclei: %3d of 191 (%3d of %d unaffected) | median per donor %.0f\n",
              ct, sum(k & qc), sum(k), sum(t >= 50), sum(t[names(t) %in% ctrl] >= 50), length(ctrl),
              if (length(t)) median(as.numeric(t)) else NA))
}

# =============================================================================
cat("\n==== 4. GENE NAMES ====\n")
fn <- as.character(h5get(f1, "matrix/features/name"))
ft <- as.character(h5get(f1, "matrix/features/feature_type"))
mfn <- as.character(h5get(file.path(CD, "BA46.astrocyte.All.noOutliers.counts.metacells.h5"), "matrix/features/name"))
cat(sprintf("  Per-nucleus file: %d features (types: %s) | astrocyte metacell file: %d | in both: %d\n",
            length(fn), paste(unique(ft), collapse = ", "), length(mfn), length(intersect(fn, mfn))))
mg <- grepl("[:,]", fn)
cat(sprintf("  Names that look like metagenes (contain ':' or ','): %d, e.g. %s\n",
            sum(mg), paste(head(fn[mg], 4), collapse = "; ")))

g89 <- gtf_genes(G89); g93 <- gtf_genes(G93)
cat(sprintf("  Other feature names found among Ensembl 89 gene names: %.2f%% | Ensembl 93: %.2f%%\n",
            100 * mean(fn[!mg] %in% g89$name), 100 * mean(fn[!mg] %in% g93$name)))

gm <- read.csv(GM, stringsAsFactors = FALSE)
g89u <- g89[!is.na(g89$name), ]
dup <- unique(g89u$name[duplicated(g89u$name)])
id_of <- setNames(g89u$id, g89u$name)
id_of <- id_of[!names(id_of) %in% dup]                # names that point to exactly one Ensembl 89 gene
ling_ids <- unname(id_of[fn[!mg]]); ling_ids <- unique(ling_ids[!is.na(ling_ids)])
cat(sprintf("  Feature names with exactly one Ensembl 89 gene: %d of %d\n", length(ling_ids), sum(!mg)))

wts <- function(f) {
  p <- list.files(CLK, pattern = paste0("^", gsub(".", "\\.", f, fixed = TRUE), "$"),
                  recursive = TRUE, full.names = TRUE)
  p <- p[!grepl("__MACOSX", p)][1]
  x <- read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
  g <- trimws(as.character(x[[1]]))
  w <- rowMeans(abs(as.matrix(x[, vapply(x, is.numeric, logical(1)), drop = FALSE])), na.rm = TRUE)
  k <- !grepl("intercept", g, ignore.case = TRUE) & w > 0
  tapply(w[k], g[k], sum)
}
cat("  Clock weight available in Ling (for comparison: SEA-AD missed 1.3-4.1%; ROSMAP used 83.6-88.9%):\n")
for (ct in names(CL)) {
  w <- wts(CL[[ct]]); g <- names(w)
  id98 <- gm$ensembl_id[match(g, gm$clock_gene)]
  by_name <- g %in% fn
  by_id <- !is.na(id98) & id98 %in% ling_ids
  i89 <- unname(id_of[g])
  wrong <- by_name & !is.na(id98) & !is.na(i89) & i89 != id98
  cat(sprintf("    %-17s %4d genes | by name: %4d (%5.1f%% of weight) | by ID: %4d (%5.1f%%) | same name, different gene: %d\n",
              ct, length(g), sum(by_name), 100 * sum(w[by_name]) / sum(w),
              sum(by_id), 100 * sum(w[by_id]) / sum(w), sum(wrong)))
}
cat("\nDone. Nothing changed; only the Ensembl 89 annotation was added to", OD, "\n")
