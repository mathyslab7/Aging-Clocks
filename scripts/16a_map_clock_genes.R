# =============================================================================
# 16a_map_clock_genes.R
# =============================================================================
# Fixes the gene-name mismatch found by script 16's gate: about 30% of each
# clock's genes (mostly lncRNAs with clone-style names like AC009269.5) were
# "missing" from SEA-AD because the SEA-AD count files were made with a newer
# gene reference that names those genes differently.
#
# Matches clock genes to SEA-AD genes through Ensembl gene IDs:
#   1. Reads gene IDs + names from one SEA-AD count file (same naming the
#      donor profiles use).
#   2. Downloads Ensembl gene tables (releases 98, 93, 104) via Bioconductor
#      AnnotationHub and picks the release whose names match the clocks best.
#   3. Clock gene name -> Ensembl ID (that release) -> SEA-AD gene.
#      A clock name that now belongs to a DIFFERENT gene in SEA-AD is not used.
#
# Writes 16a_clock_gene_map.csv, which script 16 picks up automatically.
# Needs internet the first time (about 100-300 MB of annotation downloads).
# HOW TO RUN: click Source. Paste everything from "==== MAPPING" down.
# =============================================================================

for (p in c("hdf5r", "BiocManager")) if (!requireNamespace(p, quietly = TRUE))
  stop("Install ", p, " first: install.packages(\"", p, "\")")
for (p in c("AnnotationHub", "ensembldb")) if (!requireNamespace(p, quietly = TRUE)) {
  cat("Installing", p, "(one time)...\n")
  BiocManager::install(p, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({ library(AnnotationHub); library(ensembldb) })

COUNTS_DIR <- "F:/SEA_AD_Aging_Clock/data/DLPFC/counts"
PROF_RDS   <- "F:/SEA_AD_Aging_Clock/outputs/15b_donor_profiles_relabeled/15b_donor_profiles.rds"
CLOCK_DIR  <- "F:/scentropy/ROSMAP/aging_clock"
OUT_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/16a_clock_gene_map"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
CLOCKS   <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
              Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
RELEASES <- c(98, 93, 104)
CHROMS   <- c(as.character(1:22), "X", "Y", "MT")

# ---- 1. SEA-AD gene IDs, named exactly as in the donor profiles --------------
lib1 <- list.dirs(COUNTS_DIR, recursive = FALSE)[1]
h <- hdf5r::H5File$new(file.path(lib1, "outs", "filtered_feature_bc_matrix.h5"), mode = "r")
ids <- h[["matrix/features/id"]][]; nms <- h[["matrix/features/name"]][]
typ <- h[["matrix/features/feature_type"]][]
h$close_all()
rn <- make.unique(nms)                      # what Seurat::Read10X_h5 does
ge <- typ == "Gene Expression"
sea <- data.frame(rowname = rn[ge], id = sub("\\.[0-9]+$", "", ids[ge]), name = nms[ge],
                  stringsAsFactors = FALSE)
prof_genes <- readRDS(PROF_RDS)$genes
if (!identical(sea$rowname, prof_genes)) {
  bad <- setdiff(prof_genes, sea$rowname)
  if (length(bad) > 10) stop("Gene names in the profiles don't match the count file (",
                             length(bad), " differ). Paste this to Claude.")
}
if (anyDuplicated(sea$id)) warning(sum(duplicated(sea$id)), " duplicated Ensembl IDs in SEA-AD")
id2row <- setNames(sea$rowname, sea$id)

# ---- 2. Clock genes ------------------------------------------------------------
find_clock <- function(fname) {
  hits <- list.files(CLOCK_DIR, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  if (!length(hits)) stop("Clock file ", fname, " not found under ", CLOCK_DIR)
  hits[1]
}
clock_w <- lapply(CLOCKS, function(f) {
  d <- read.csv(find_clock(f), check.names = FALSE, stringsAsFactors = FALSE)
  num <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!num)[1]]]))
  W <- as.matrix(d[, num, drop = FALSE]); rownames(W) <- nm
  W <- W[!grepl("intercept", nm, ignore.case = TRUE), , drop = FALSE]
  W[rowSums(W != 0) > 0, , drop = FALSE]
})
clock_genes <- unique(unlist(lapply(clock_w, rownames)))
cat("Clock genes (all four clocks):", length(clock_genes), "\n")

# ---- 3. Ensembl release that matches the clocks' names --------------------------
cat("Loading AnnotationHub (first time downloads an index)...\n")
ah <- AnnotationHub(ask = FALSE)
q  <- query(ah, c("EnsDb", "Homo sapiens"))
best <- NULL
for (v in RELEASES) {
  hit <- q[q$title == sprintf("Ensembl %d EnsDb for Homo sapiens", v)]
  if (!length(hit)) { cat("  Ensembl", v, "not available, skipping\n"); next }
  cat("  Downloading/reading Ensembl", v, "...\n")
  g <- ensembldb::genes(hit[[1]], filter = SeqNameFilter(CHROMS),
                        columns = c("gene_id", "gene_name"), return.type = "data.frame")
  g <- g[!is.na(g$gene_name) & g$gene_name != "", c("gene_id", "gene_name")]
  cov <- mean(clock_genes %in% g$gene_name)
  cat(sprintf("  Ensembl %d: %.1f%% of clock gene names found\n", v, 100 * cov))
  if (is.null(best) || cov > best$cov) best <- list(v = v, g = g, cov = cov)
  if (cov >= 0.99) break
}
if (is.null(best)) stop("Could not load any Ensembl release from AnnotationHub. Paste this to Claude.")
if (best$cov < 0.95) warning("Best release matches only ", round(100 * best$cov, 1),
                             "% of clock names; mapping may be incomplete.")

# ---- 4. Map ------------------------------------------------------------------------
g <- best$g
amb <- names(which(table(g$gene_name) > 1))
sym2id <- setNames(g$gene_id, g$gene_name)
sym2id <- sym2id[!duplicated(names(sym2id)) & !names(sym2id) %in% amb]
id <- unname(sym2id[clock_genes])
row_by_id <- unname(id2row[id])
in_sea_by_name <- clock_genes %in% sea$rowname
row <- ifelse(!is.na(row_by_id), row_by_id,
       ifelse(is.na(id) & in_sea_by_name, clock_genes, NA_character_))
method <- ifelse(!is.na(row_by_id), "Ensembl ID",
          ifelse(is.na(id) & in_sea_by_name, "name only (no unique ID in reference)",
          ifelse(!is.na(id) & in_sea_by_name, "name now belongs to a different gene: not used",
                 "missing")))
map <- data.frame(clock_gene = clock_genes, ensembl_release = best$v, ensembl_id = id,
                  seaad_rowname = row, method = method, stringsAsFactors = FALSE)
dup_rows <- unique(map$seaad_rowname[!is.na(map$seaad_rowname) & duplicated(map$seaad_rowname)])
write.csv(map, file.path(OUT_DIR, "16a_clock_gene_map.csv"), row.names = FALSE)

# ---- Summary -----------------------------------------------------------------------
cat("\n==== MAPPING ====\n")
cat("SEA-AD genes:", nrow(sea), "| SEA-AD gene names that are Ensembl IDs:",
    sum(grepl("^ENSG", sea$name)), "\n")
cat("Ensembl release used for clock names:", best$v,
    sprintf("(%.1f%% of clock names found)\n", 100 * best$cov))
cat("\nHow clock genes were matched (all four clocks):\n"); print(table(map$method))
cat("Clock genes renamed in SEA-AD (matched by ID, different name):",
    sum(map$method == "Ensembl ID" & map$seaad_rowname != map$clock_gene, na.rm = TRUE), "\n")
cat("SEA-AD genes receiving more than one clock gene:", length(dup_rows), "\n")
cat("\nShare of each clock's weight still missing after mapping:\n")
for (ct in names(clock_w)) {
  W <- abs(clock_w[[ct]])
  r <- map$seaad_rowname[match(rownames(W), map$clock_gene)]
  cat(sprintf("  %-4s %4d of %4d genes found | weight missing %.2f%% (was name-only: %.2f%%)\n",
              ct, sum(!is.na(r)), nrow(W),
              100 * mean(colSums(W[is.na(r), , drop = FALSE]) / colSums(W)),
              100 * mean(colSums(W[!rownames(W) %in% sea$rowname, , drop = FALSE]) / colSums(W))))
}
cat("\nExamples of renamed genes:\n")
ex <- map[map$method == "Ensembl ID" & map$seaad_rowname != map$clock_gene, ]
print(head(ex[, c("clock_gene", "ensembl_id", "seaad_rowname")], 8), row.names = FALSE)
cat("\nSaved:", file.path(OUT_DIR, "16a_clock_gene_map.csv"), "\n")
