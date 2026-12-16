# =============================================================================
# 26b_ling_gene_gate.R     Ling et al. 2024: gene matching and the training-donor gate
# =============================================================================
# Plan section 12, "Genes and gate". Applies NO clock to Ling data. About 10-15
# minutes (it reads the clock authors' 1.5 GB training object, as script 17 did).
#
#   A. Ling gene list: features of every glial per-reaction count file; names ->
#      Ensembl 89 IDs; clock genes matched by Ensembl ID; share of clock weight
#      covered. Saves the gene map the next script will use.
#   B. Training-donor gate: on the clock authors' training donors, predictions
#      with all clock genes vs with the Ling-matched genes only.
#      Pass (fixed in the plan): r >= 0.95. Also reports the mean shift and the
#      mean absolute difference in years.
#   C. Two loose ends in the plan: the youngest ages in ROSMAP and SEA-AD (for the
#      age-70 split) and the donor-ID mismatch in the authors' outlier list.
#
# HOW TO RUN: click Source. Paste everything from "==== A." down.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(hdf5r) })
options(width = 160)

D    <- "F:/Published_data/Ling_2024"
OD   <- file.path(D, "other")
CD   <- file.path(D, "counts")
OUT  <- "F:/SEA_AD_Aging_Clock/outputs/26_ling"
G89  <- file.path(OD, "Homo_sapiens.GRCh38.89.gtf.gz")
GM   <- "F:/SEA_AD_Aging_Clock/outputs/16a_clock_gene_map/16a_clock_gene_map.csv"
CLK  <- "F:/scentropy/ROSMAP/aging_clock"
TRAIN_FILE <- file.path(CLK, "training_data_so_final.rds")
TRAIN_META <- file.path(CLK, "training_cohort_metadata.csv")
ROS_META   <- "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds"
SEA_META   <- "F:/SEA_AD_Aging_Clock/outputs/14_library_to_donor/donor_metadata_clean.csv"
DONORS     <- file.path(OD, "SZvillage_donorMetadata.txt")
GATE_R_MIN <- 0.95                                   # plan section 12
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in c(G89, GM, TRAIN_FILE, TRAIN_META, ROS_META, SEA_META, DONORS))
  if (!file.exists(f)) stop("Missing: ", f)

CL   <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
          Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
CT   <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
PATS <- c(Ast = "astro|^ast", Mic = "microglia|^mic", Oli = "oligo|^oli",
          Opc = "opc|precursor|polydendro")

normk <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))
h5get <- function(p, what) { h <- H5File$new(p, mode = "r"); on.exit(h$close_all()); h[[what]][] }
read_clock <- function(fname) {                       # as in script 17
  hits <- list.files(CLK, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) stop("Clock file ", fname, " not found in ", CLK)
  d <- read.csv(hits[1], check.names = FALSE, stringsAsFactors = FALSE)
  num <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!num)[1]]])); W <- as.matrix(d[, num, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  list(b0 = b0, W = W[rowSums(W != 0) > 0, , drop = FALSE])
}
gtf_genes <- function(path) {
  con <- gzfile(path); L <- readLines(con); close(con)
  L <- L[!startsWith(L, "#") & grepl("\tgene\t", L, fixed = TRUE)]
  ga <- function(k) {
    o <- rep(NA_character_, length(L)); h <- grepl(paste0(k, ' "'), L, fixed = TRUE)
    o[h] <- sub(paste0(".*", k, ' "([^"]*)".*'), "\\1", L[h]); o
  }
  data.frame(id = ga("gene_id"), name = ga("gene_name"), stringsAsFactors = FALSE)
}
tab_txt <- function(x) { t <- table(x); paste(sprintf("%s %d", names(t), t), collapse = ", ") }

# =============================================================================
cat("\n==== A. LING GENE LIST AND CLOCK-GENE MATCHING ====\n")
files <- list.files(CD, full.names = TRUE, pattern =
  "^BA46_.*\\.digital_expression\\.(astrocyte|microglia|oligodendrocyte|polydendrocyte)\\.All\\.counts\\.h5$")
if (!length(files)) stop("No glial per-reaction count files found in ", CD)
ct_of <- sub(".*\\.digital_expression\\.([a-z]+)\\.All\\.counts\\.h5$", "\\1", basename(files))
cat(sprintf("  Glial per-reaction count files: %d (%s)\n", length(files), tab_txt(ct_of)))
feats <- lapply(files, function(p) as.character(h5get(p, "matrix/features/name")))
nf <- lengths(feats)
same <- vapply(feats, identical, logical(1), feats[[1]])
U <- unique(unlist(feats)); I <- Reduce(intersect, feats)
cat(sprintf("  Features per file: %d-%d | same list as the first file: %d of %d | in any file: %d | in every file: %d\n",
            min(nf), max(nf), sum(same), length(files), length(U), length(I)))

mg <- grepl("[:,]", U)                                # merged "metagene" features
mg_parts <- unique(unlist(strsplit(U[mg], "[:,]")))
g89 <- gtf_genes(G89); g89 <- g89[!is.na(g89$name), ]
dup <- unique(g89$name[duplicated(g89$name)])
id_of <- setNames(g89$id, g89$name); id_of <- id_of[!names(id_of) %in% dup]
ling <- data.frame(ling_name = U[!mg], ensembl_89 = unname(id_of[U[!mg]]),
                   in_every_file = U[!mg] %in% I, stringsAsFactors = FALSE)
cat(sprintf("  Metagene features: %d | other features: %d, of which %d have exactly one Ensembl 89 ID\n",
            sum(mg), sum(!mg), sum(!is.na(ling$ensembl_89))))
ling <- ling[!is.na(ling$ensembl_89), ]

gm <- read.csv(GM, stringsAsFactors = FALSE)
CLOCKS <- list(); gmap <- list(); cov <- list()
for (k in names(CL)) {
  cl <- read_clock(CL[[k]]); CLOCKS[[k]] <- cl
  w <- rowMeans(abs(cl$W)); g <- rownames(cl$W)
  id98 <- gm$ensembl_id[match(g, gm$clock_gene)]
  j <- match(id98, ling$ensembl_89); hit <- !is.na(j)
  only_mg <- !hit & g %in% mg_parts
  gmap[[k]] <- data.frame(cell_type = CT[[k]], clock_gene = g, ensembl_id = id98,
                          ling_name = ling$ling_name[j], in_every_file = ling$in_every_file[j],
                          mean_abs_weight = w, stringsAsFactors = FALSE)
  cov[[k]] <- data.frame(cell_type = CT[[k]], clock_genes = length(g), matched = sum(hit),
                         weight_matched_pct = round(100 * sum(w[hit]) / sum(w), 1),
                         matched_in_every_file = sum(hit & ling$in_every_file[j] %in% TRUE),
                         no_ensembl_id = sum(is.na(id98)),
                         only_inside_metagenes = sum(only_mg),
                         weight_inside_metagenes_pct = round(100 * sum(w[only_mg]) / sum(w), 1),
                         stringsAsFactors = FALSE)
}
gmap_tab <- do.call(rbind, gmap); cov_tab <- do.call(rbind, cov)
write.csv(gmap_tab, file.path(OUT, "26b_ling_clock_gene_map.csv"), row.names = FALSE)
write.csv(cov_tab, file.path(OUT, "26b_ling_gene_coverage.csv"), row.names = FALSE)
print(cov_tab, row.names = FALSE)

# =============================================================================
cat("\n==== B. TRAINING-DONOR GATE ====\n")
suppressPackageStartupMessages(library(SeuratObject))
cat("Loading the clock authors' training data (a few minutes)...\n")
obj <- readRDS(TRAIN_FILE)
if (!inherits(obj, "Seurat")) stop("The training file is not a Seurat object.")
md <- obj@meta.data
tm <- read.csv(TRAIN_META, check.names = FALSE, stringsAsFactors = FALSE)

sc <- vapply(md, function(x) {
  if (!(is.character(x) || is.factor(x))) return(0L)
  u <- unique(as.character(x)); if (length(u) > 80) return(0L)
  as.integer(sum(vapply(PATS, function(p) any(grepl(p, u, ignore.case = TRUE)), logical(1))))
}, integer(1))
if (max(sc) < 3) stop("No metadata column in the training object looks like cell types.")
ct_col <- names(sc)[which.max(sc)]
labs <- as.character(md[[ct_col]])

best_n <- 0; dcol <- NA; icol <- NA
cand_md <- names(md)[vapply(md, function(x) { u <- length(unique(x)); u >= 10 && u <= 200 }, logical(1))]
for (mc in cand_md) {
  um <- unique(normk(md[[mc]]))
  for (tc in colnames(tm)) {
    n <- length(intersect(um, normk(tm[[tc]])))
    if (n > best_n) { best_n <- n; dcol <- mc; icol <- tc }
  }
}
if (best_n < 0.8 * nrow(tm)) stop("Couldn't match training donors between object and metadata.")
age_cand <- grep("age", colnames(tm), ignore.case = TRUE, value = TRUE)
age_cand <- age_cand[!grepl("stage|average|percent|image|page", age_cand, ignore.case = TRUE)]
age_ok <- vapply(age_cand, function(cc) {
  v <- suppressWarnings(as.numeric(tm[[cc]]))
  mean(!is.na(v)) > 0.8 && all(v[!is.na(v)] >= 0 & v[!is.na(v)] <= 120)
}, logical(1))
age_col <- age_cand[age_ok][1]
if (is.na(age_col)) stop("No age column found in the training metadata.")
tm_age <- setNames(suppressWarnings(as.numeric(tm[[age_col]])), normk(tm[[icol]]))
cat(sprintf("Cell types: '%s' | donors: '%s' = '%s' (%d donors) | age: '%s'\n",
            ct_col, dcol, icol, best_n, age_col))

assay <- SeuratObject::DefaultAssay(obj)
a <- obj[[assay]]
cnt <- if (inherits(a, "Assay5")) {
  if (length(SeuratObject::Layers(a, search = "counts")) > 1) a <- SeuratObject::JoinLayers(a)
  SeuratObject::LayerData(a, layer = "counts")
} else {
  tryCatch(suppressWarnings(SeuratObject::GetAssayData(a, layer = "counts")),
           error = function(e) SeuratObject::GetAssayData(a, slot = "counts"))
}
cnt <- cnt[, rownames(md), drop = FALSE]
donor_vec <- normk(md[[dcol]])
rm(obj, a); invisible(gc(verbose = FALSE))

gate <- list()
for (k in names(CL)) {
  is_ct <- grepl(PATS[[k]], labs, ignore.case = TRUE)
  if (k == "Oli") is_ct <- is_ct & !grepl(PATS[["Opc"]], labs, ignore.case = TRUE)
  cells <- which(is_ct)
  x  <- cnt[, cells, drop = FALSE]
  ln <- x %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(x)); ln@x <- log1p(ln@x)
  fd <- factor(donor_vec[cells])
  G  <- Matrix::sparseMatrix(i = seq_along(fd), j = as.integer(fd), x = 1, dims = c(length(fd), nlevels(fd)))
  nd <- Matrix::colSums(G)
  M  <- t(as.matrix(ln %*% G)) / nd
  dimnames(M) <- list(levels(fd), rownames(cnt))
  M  <- M[nd >= 50, , drop = FALSE]
  cl <- CLOCKS[[k]]
  g_all  <- intersect(rownames(cl$W), colnames(M))
  g_ling <- intersect(g_all, gmap[[k]]$clock_gene[!is.na(gmap[[k]]$ling_name)])
  pr <- function(g) rowMeans(sweep(M[, g, drop = FALSE] %*% cl$W[g, , drop = FALSE], 2, cl$b0, "+"))
  pA <- pr(g_all); pB <- pr(g_ling); age <- tm_age[rownames(M)]
  r_ab <- cor(pA, pB)
  gate[[k]] <- data.frame(cell_type = CT[[k]], training_donors = nrow(M),
                          clock_genes = length(g_all), zeroed_for_ling = length(g_all) - length(g_ling),
                          r_full_vs_ling_genes = round(r_ab, 4),
                          mean_shift_years = round(mean(pB - pA), 2),
                          mean_abs_diff_years = round(mean(abs(pB - pA)), 2),
                          max_abs_diff_years = round(max(abs(pB - pA)), 2),
                          r_age_full = round(cor(pA, age, use = "complete.obs"), 3),
                          r_age_ling_genes = round(cor(pB, age, use = "complete.obs"), 3),
                          mae_full = round(mean(abs(pA - age), na.rm = TRUE), 1),
                          mae_ling_genes = round(mean(abs(pB - age), na.rm = TRUE), 1),
                          result = ifelse(r_ab >= GATE_R_MIN, "PASS", "FAIL"), stringsAsFactors = FALSE)
}
rm(cnt); invisible(gc(verbose = FALSE))
gate_tab <- do.call(rbind, gate)
write.csv(gate_tab, file.path(OUT, "26b_training_gate.csv"), row.names = FALSE)
print(gate_tab, row.names = FALSE)
cat(sprintf("Pass rule (plan section 12): r >= %.2f between predictions with all clock genes and with Ling-matched genes.\n",
            GATE_R_MIN))
cat("Clocks passing:", paste(gate_tab$cell_type[gate_tab$result == "PASS"], collapse = ", "), "\n")

# =============================================================================
cat("\n==== C. LOOSE ENDS ====\n")
q <- function(a) { a <- a[!is.na(a)]
  sprintf("n %3d | youngest %5.1f | 5th percentile %5.1f | under 70: %3d | under 75: %3d",
          length(a), min(a), quantile(a, 0.05), sum(a < 70), sum(a < 75)) }
mr <- as.data.frame(readRDS(ROS_META)); mr <- mr[!duplicated(mr$projid), ]
age_r <- suppressWarnings(as.numeric(sub("+", "", trimws(as.character(mr$age_death)), fixed = TRUE)))
ad_r <- trimws(as.character(mr$AD))
cat("  Youngest ages (for the age-70 split in 12b):\n")
cat("    ROSMAP, all donors          ", q(age_r), "\n")
cat("    ROSMAP, no pathologic AD    ", q(age_r[ad_r %in% "no"]), "\n")
sm <- read.csv(SEA_META, stringsAsFactors = FALSE); ss <- sm[sm$dataset == "SEA-AD", ]
cat("    SEA-AD, all donors          ", q(ss$age_num), "\n")
if ("path_AD" %in% names(ss))
  cat("    SEA-AD, no pathologic AD    ", q(ss$age_num[as.character(ss$path_AD) %in% c("0", "FALSE")]), "\n")

dm <- read.delim(DONORS, check.names = FALSE, stringsAsFactors = FALSE)
mb <- as.character(h5get(file.path(CD, "BA46.astrocyte.All.noOutliers.counts.metacells.h5"), "matrix/barcodes"))
cat(sprintf("\n  Authors' noOutliers metacells: %d columns | matching a Study_ID: %d | a Donor ID: %d | duplicated: %d\n",
            length(mb), sum(mb %in% as.character(dm$Study_ID)), sum(mb %in% dm$Donor), sum(duplicated(mb))))
odd <- mb[!mb %in% as.character(dm$Study_ID)]
cat("  Columns matching no Study_ID:", if (length(odd)) paste(odd, collapse = ", ") else "none", "\n")
excl <- dm[!as.character(dm$Study_ID) %in% mb, c("Study_ID", "Donor", "Age", "Sex", "Schizophrenia")]
cat(sprintf("  Donors absent from the file: %d\n", nrow(excl))); print(excl, row.names = FALSE)
write.csv(excl, file.path(OUT, "26b_authors_outlier_donors.csv"), row.names = FALSE)

cat("\nSaved to:", OUT, "\n")
