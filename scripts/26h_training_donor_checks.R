# =============================================================================
# 26h_training_donor_checks.R   Training-donor checks, reported in years
# =============================================================================
# For the manuscript: differences reported in years, not only as r.
# On the clock authors' training donors (Muralidharan et al.), for each clock:
#   Check A  our predictions vs the donors' chronological ages: r and mean
#            absolute error (this repeats script 07 Check A and 26b; these
#            donors trained the clocks, so it checks our pipeline, not accuracy)
#   Check B  predictions with ALL clock genes vs with only the genes available
#            in each dataset (ROSMAP with Ensembl-ID matching, SEA-AD, Ling):
#            r, mean shift, mean absolute difference and largest difference.
# Applies no clock to any cohort. About 10-15 minutes (1.5 GB training object).
#
# HOW TO RUN: click Source (restart R first: Session > Restart R).
#             Paste everything from "==== RESULTS" down.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
options(width = 170)

CLK    <- "F:/scentropy/ROSMAP/aging_clock"
CLK_ID <- "F:/scentropy/ROSMAP/aging_clock_id_matched"
RO     <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"
SO     <- "F:/SEA_AD_Aging_Clock/outputs"
F <- list(train   = file.path(CLK, "training_data_so_final.rds"),
          tmeta   = file.path(CLK, "training_cohort_metadata.csv"),
          r_a_in  = file.path(RO, "clock_input_mean_lognorm.rds"),
          r_o_in  = file.path(RO, "other_celltypes", "inputs"),
          map16a  = file.path(SO, "16a_clock_gene_map", "16a_clock_gene_map.csv"),
          prof15b = file.path(SO, "15b_donor_profiles_relabeled", "15b_donor_profiles.rds"),
          lingmap = file.path(SO, "26_ling", "26b_ling_clock_gene_map.csv"))
for (f in F) if (!file.exists(f)) stop("Missing: ", f)
OUT <- file.path(SO, "26_ling")
CT  <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
CLF <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
         Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
PATS <- c(Ast = "astro|^ast", Mic = "microglia|^mic", Oli = "oligo|^oli", Opc = "opc|precursor|polydendro")

normk <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))
find_file <- function(dir, f) {
  h <- list.files(dir, pattern = paste0("^", gsub(".", "\\.", f, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop(f, " not found in ", dir); h[1]
}
read_clock <- function(path) {
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  isn <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!isn)[1]]])); W <- as.matrix(d[, isn, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  list(b0 = b0, W = W[rowSums(W != 0) > 0, , drop = FALSE])
}

# ---- Clock genes available in each dataset (clock names) ----------------------
cat("Reading gene lists...\n")
gm   <- read.csv(F$map16a, stringsAsFactors = FALSE)
prof <- readRDS(F$prof15b); sea_genes <- prof$genes; rm(prof); invisible(gc(verbose = FALSE))
lmap <- read.csv(F$lingmap, stringsAsFactors = FALSE)
ai   <- readRDS(F$r_a_in); ros_feat <- list(Ast = rownames(ai$mean_lognorm)); rm(ai)
for (k in c("Mic", "Oli", "Opc")) {
  x <- readRDS(file.path(F$r_o_in, paste0(CT[[k]], "_clock_input.rds"))); ros_feat[[k]] <- rownames(x$mean_lognorm); rm(x)
}
invisible(gc(verbose = FALSE))
AVAIL <- list(); CLOCKS <- list()
for (k in names(CT)) {
  CLOCKS[[k]] <- read_clock(find_file(CLK, CLF[[k]]))
  o <- read.csv(find_file(CLK, CLF[[k]]), check.names = FALSE, stringsAsFactors = FALSE)
  n <- read.csv(file.path(CLK_ID, CLF[[k]]), check.names = FALSE, stringsAsFactors = FALSE)
  if (nrow(o) != nrow(n)) stop("Original and ID-matched clock files differ in rows for ", CT[[k]])
  r2c <- setNames(trimws(o[[1]]), trimws(n[[1]]))            # ROSMAP name -> clock name
  AVAIL[[k]] <- list(
    ROSMAP  = unique(unname(r2c[names(r2c) %in% ros_feat[[k]]])),
    `SEA-AD` = unique(gm$clock_gene[!is.na(gm$seaad_rowname) & gm$seaad_rowname %in% sea_genes]),
    Ling    = unique(lmap$clock_gene[lmap$cell_type == CT[[k]] & !is.na(lmap$ling_name)]))
}

# ---- Training donors ----------------------------------------------------------
cat("Loading the clock authors' training data (a few minutes)...\n")
obj <- readRDS(F$train); md <- obj@meta.data
tm  <- read.csv(F$tmeta, check.names = FALSE, stringsAsFactors = FALSE)
sc <- vapply(md, function(x) {
  if (!(is.character(x) || is.factor(x))) return(0L)
  u <- unique(as.character(x)); if (length(u) > 80) return(0L)
  as.integer(sum(vapply(PATS, function(p) any(grepl(p, u, ignore.case = TRUE)), logical(1))))
}, integer(1))
ct_col <- names(sc)[which.max(sc)]; labs <- as.character(md[[ct_col]])
best_n <- 0; dcol <- NA; icol <- NA
for (mc in names(md)[vapply(md, function(x) { u <- length(unique(x)); u >= 10 && u <= 200 }, logical(1))]) {
  um <- unique(normk(md[[mc]]))
  for (tc in colnames(tm)) { nn <- length(intersect(um, normk(tm[[tc]]))); if (nn > best_n) { best_n <- nn; dcol <- mc; icol <- tc } }
}
if (best_n < 0.8 * nrow(tm)) stop("Couldn't match training donors between object and metadata.")
age_cand <- grep("age", colnames(tm), ignore.case = TRUE, value = TRUE)
age_cand <- age_cand[!grepl("stage|average|percent|image|page", age_cand, ignore.case = TRUE)]
age_col <- age_cand[vapply(age_cand, function(cc) { v <- suppressWarnings(as.numeric(tm[[cc]]))
  mean(!is.na(v)) > 0.8 && all(v[!is.na(v)] >= 0 & v[!is.na(v)] <= 120) }, logical(1))][1]
tm_age <- setNames(suppressWarnings(as.numeric(tm[[age_col]])), normk(tm[[icol]]))
a <- obj[[SeuratObject::DefaultAssay(obj)]]
cnt <- if (inherits(a, "Assay5")) {
  if (length(SeuratObject::Layers(a, search = "counts")) > 1) a <- SeuratObject::JoinLayers(a)
  SeuratObject::LayerData(a, layer = "counts")
} else tryCatch(suppressWarnings(SeuratObject::GetAssayData(a, layer = "counts")),
                error = function(e) SeuratObject::GetAssayData(a, slot = "counts"))
cnt <- cnt[, rownames(md), drop = FALSE]; donor_vec <- normk(md[[dcol]])
rm(obj, a); invisible(gc(verbose = FALSE))

RES <- list()
for (k in names(CT)) {
  is_ct <- grepl(PATS[[k]], labs, ignore.case = TRUE)
  if (k == "Oli") is_ct <- is_ct & !grepl(PATS[["Opc"]], labs, ignore.case = TRUE)
  cells <- which(is_ct); x <- cnt[, cells, drop = FALSE]
  ln <- x %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(x)); ln@x <- log1p(ln@x)
  fd <- factor(donor_vec[cells])
  G  <- Matrix::sparseMatrix(i = seq_along(fd), j = as.integer(fd), x = 1, dims = c(length(fd), nlevels(fd)))
  nd <- Matrix::colSums(G); M <- t(as.matrix(ln %*% G)) / nd
  dimnames(M) <- list(levels(fd), rownames(cnt)); M <- M[nd >= 50, , drop = FALSE]
  cl <- CLOCKS[[k]]; g_all <- intersect(rownames(cl$W), colnames(M))
  w <- rowMeans(abs(cl$W)); age <- tm_age[rownames(M)]
  pr <- function(g) rowMeans(sweep(M[, g, drop = FALSE] %*% cl$W[g, , drop = FALSE], 2, cl$b0, "+"))
  pA <- pr(g_all)
  RES[[length(RES) + 1]] <- data.frame(check = "A: vs chronological age", dataset = "all clock genes", cell_type = CT[[k]],
    donors = nrow(M), weight_pct = 100, r = cor(pA, age, use = "complete.obs"),
    mean_shift = mean(pA - age, na.rm = TRUE), mean_abs = mean(abs(pA - age), na.rm = TRUE),
    max_abs = max(abs(pA - age), na.rm = TRUE), stringsAsFactors = FALSE)
  for (ds in c("ROSMAP", "SEA-AD", "Ling")) {
    g <- intersect(g_all, AVAIL[[k]][[ds]]); pB <- pr(g)
    RES[[length(RES) + 1]] <- data.frame(check = "B: all genes vs dataset genes", dataset = ds, cell_type = CT[[k]],
      donors = nrow(M), weight_pct = 100 * sum(w[g]) / sum(w[g_all]), r = cor(pA, pB),
      mean_shift = mean(pB - pA), mean_abs = mean(abs(pB - pA)), max_abs = max(abs(pB - pA)),
      stringsAsFactors = FALSE)
  }
}
RES <- do.call(rbind, RES)
write.csv(RES, file.path(OUT, "26h_training_donor_checks.csv"), row.names = FALSE)

cat("\n==== RESULTS ====\n")
cat("Training donors:", best_n, "| cell types from '", ct_col, "' | ages from '", age_col, "'\n", sep = "")
for (ck in unique(RES$check)) {
  cat("\n", ck, "\n", sep = "")
  x <- RES[RES$check == ck, ]
  print(data.frame(dataset = x$dataset, cell_type = x$cell_type, donors = x$donors, weight_pct = round(x$weight_pct, 1),
                   r = round(x$r, 4), mean_shift_y = round(x$mean_shift, 2), mean_abs_y = round(x$mean_abs, 2),
                   max_abs_y = round(x$max_abs, 2)), row.names = FALSE)
}
cat("\nSaved:", file.path(OUT, "26h_training_donor_checks.csv"), "\n")
