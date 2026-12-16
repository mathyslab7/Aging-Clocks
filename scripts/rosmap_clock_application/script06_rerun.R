# =============================================================================
# 06_astrocyte_aging_clock_rerun.R
# =============================================================================
# Applies a published astrocyte aging clock (Muralidharan et al., Advanced
# Science 2025; Zenodo 10.5281/zenodo.15188642, Supplementary Data 5n and 5b)
# to ROSMAP astrocytes. Asks whether astrocytes look "older" than the donor's
# real age with AD, tau and amyloid, and whether that age gap goes with faster
# cognitive decline.
#
#   Part A  Per donor: average log-normalized expression of the clock genes
#           (Seurat-style: counts / nucleus total x 10,000, then log1p), for
#           all astrocytes and for GRM3, DPP10 and CHI3L1 separately.
#           Needs the 21 GB object the FIRST run only; the result is saved.
#   Part B  Predicted age per donor = average of the 5 fold models (as in the
#           paper). The clock is linear, so the paper's average over 100 random
#           50-nucleus samples equals the prediction from the donor's overall
#           average. No resampling needed.
#   Part C  Tests, following the plan fixed below (also saved to a file).
#
# HOW TO RUN
#   1. Wait until script 04 has finished. Don't run both at once (memory).
#   2. Extract Supplementary_Data_5n.csv and Supplementary_Data_5b.csv into
#      F:/scentropy/ROSMAP/aging_clock/   (subfolders are fine).
#   3. Click Source. The first run spends 20-40 minutes loading the big object.
#      Paste everything from "==== CHECK 0" down.
#
# READING THE NUMBERS
#   Age gap = predicted age minus what's typical for the donor's real age, in
#   years. Positive = astrocytes look older than expected.
#   Cognition slopes are mostly negative: more negative = faster decline.
#   A NEGATIVE cognition beta means an older-looking astrocyte profile goes
#   with FASTER decline.
# =============================================================================


# ---- SETTINGS ----------------------------------------------------------------

WORK_DIR  <- "F:/scentropy/ROSMAP"
OUT_DIR   <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched")
CLOCK_DIR <- file.path(WORK_DIR, "aging_clock_id_matched")
CLOCKS    <- c(bootstrap_5n   = "Supplementary_Data_5n.csv",   # primary
               single_cell_5b = "Supplementary_Data_5b.csv")   # sensitivity
PRIMARY_CLOCK <- "bootstrap_5n"

SEURAT_FILE      <- file.path(WORK_DIR, "Ast_5000_with_ROSMAPmeta_updated.rds")
CELL_DONOR_COL   <- "projid"
CELL_SUBTYPE_COL <- "cell_type_high_resolution"   # auto-detected if different
SUBTYPES <- c(GRM3   = "Ast GRM3",
              DPP10  = "Ast DPP10",
              CHI3L1 = "Ast CHI3L1")
INPUT_CACHE <- file.path(OUT_DIR, "clock_input_mean_lognorm.rds")   # saved Part A

META_FILE     <- file.path(WORK_DIR, "Astrocyte_donor_metadata.rds")
SLOPE_FILE    <- file.path(WORK_DIR, "outputs", "metadata", "Ast_donor_meta_with_CR.csv")
SLOPE_COL     <- "cogng_random_slope"
CASE_LABEL    <- "yes"
CONTROL_LABEL <- "no"

SFN_PB_FILE <- file.path(WORK_DIR, "Astrocyte_pseudobulk_SCE.rds")  # to re-find the 12 flagged donors

MIN_CELLS_ALL  <- 50   # all astrocytes (the paper sampled 50 per draw)
MIN_CELLS_SUB  <- 30   # each subtype
REACTIVE_GENES <- c("GFAP", "VIM", "CD44", "SERPINA3", "CHI3L1", "OSMR")


# ---- THE PLAN (fixed before running; saved to analysis_plan.txt) -------------

PLAN <- c(
  "ASTROCYTE AGING CLOCK IN ROSMAP - ANALYSIS PLAN (fixed in the code before running)",
  "1. Clock: Muralidharan et al. 2025 bootstrapped-pseudobulk astrocyte clock (Data S5n) is",
  "   primary; their single-cell astrocyte clock (Data S5b) is a sensitivity check.",
  "   Predicted age = mean of the 5 fold models. Clock genes missing from ROSMAP contribute 0;",
  "   that shifts every donor by the same amount, so age gaps and associations are unaffected.",
  "2. Input: per donor, mean log-normalized expression (counts / nucleus total x 1e4, log1p).",
  sprintf("   Primary = all astrocytes, donors with >= %d nuclei. Subtypes (GRM3, DPP10, CHI3L1) are", MIN_CELLS_ALL),
  sprintf("   secondary, >= %d nuclei.", MIN_CELLS_SUB),
  "3. Age gap = residual of predicted age on real age (age bands if ages are capped at 90+).",
  "4. CHECK 0: in control donors, predicted age should rise with real age (beta > 0, p < 0.05).",
  "   If not, the clock does not transfer to ROSMAP, and gap results are reported with that caveat.",
  "5. Primary tests (all astrocytes, clock 5n). Covariates: age, sex, PMI, study, chemistry,",
  "   log nuclei count (+ education for cognition):",
  "   H1 age gap, AD vs control | H2 age gap vs Braak stage |",
  "   H3 cognition slope vs age gap | H4 H3 + tau + amyloid (same donors as H3).",
  "   BH correction across H1-H4.",
  "6. Sensitivity: without the 12 flagged libraries; clock 5b. Secondary: subtypes, BH across",
  "   the three subtypes per test. Exploratory: H2 adjusted for a reactive-astrocyte score",
  paste0("   (mean z of ", paste(REACTIVE_GENES, collapse = ", "), "), to ask whether"),
  "   'older-looking' just means 'reactive'.")


# ---- STEP 0: setup -----------------------------------------------------------

options(error = NULL, width = 150)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

need_pkgs <- c("Matrix", "ggplot2")
if (!file.exists(INPUT_CACHE)) need_pkgs <- c(need_pkgs, "SeuratObject")
missing_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install these packages first, then click Source again: ",
       paste(missing_pkgs, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})


# ---- Helpers (nothing to edit) -----------------------------------------------

norm_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\.0+$", "", x)
  sub("^0+", "", x)
}

to_num <- function(x, name) {
  out  <- suppressWarnings(as.numeric(as.character(x)))
  lost <- sum(!is.na(x) & is.na(out) & !(as.character(x) %in% c("NA", "")))
  if (lost > 0) cat("  NOTE:", lost, "values in", name, "were not numbers and became NA\n")
  out
}

clean_factor <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("NA", "")] <- NA
  factor(x)
}

usable <- function(d, vars) {
  vars[vapply(vars, function(v) length(unique(na.omit(d[[v]]))) >= 2, logical(1))]
}

find_clock_file <- function(fname) {
  if (!dir.exists(CLOCK_DIR)) {
    stop("Folder not found: ", CLOCK_DIR, "\n  Make it and extract the clock csv files into it.",
         call. = FALSE)
  }
  pat  <- paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$")
  hits <- list.files(CLOCK_DIR, pattern = pat, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) {
    stop(fname, " not found anywhere inside ", CLOCK_DIR,
         "\n  Extract it from Supplementary_Data.zip (folder 'Supplementary Data 5').",
         call. = FALSE)
  }
  hits[1]
}

# Reads one clock: intercept row + gene rows, one column per fold
read_clock <- function(path) {
  d    <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  fold_cols <- grep("fold", colnames(d), ignore.case = TRUE)
  if (!length(fold_cols)) fold_cols <- seq(2, ncol(d))
  B <- vapply(d[fold_cols], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d)))
  B <- matrix(B, nrow = nrow(d))
  int_row <- grep("intercept", feat, ignore.case = TRUE)
  if (length(int_row) != 1) {
    stop("Expected exactly one 'intercept' row in ", path, call. = FALSE)
  }
  intercepts <- B[int_row, ]
  B <- B[-int_row, , drop = FALSE]
  rownames(B) <- feat[-int_row]
  B[is.na(B)] <- 0
  mangled <- grepl("^[0-9]{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)$",
                   rownames(B), ignore.case = TRUE)
  if (any(mangled)) {
    cat("  WARNING:", sum(mangled), "gene names look like Excel dates (e.g.",
        paste(head(rownames(B)[mangled], 3), collapse = ", "),
        "). Re-extract the csv from the zip and don't save it in Excel.\n")
  }
  if (anyDuplicated(rownames(B))) {
    cat("  NOTE:", sum(duplicated(rownames(B))), "duplicated gene names; their weights are summed.\n")
    B <- rowsum(B, rownames(B))
  }
  nz <- rowSums(B != 0) > 0
  list(file = path, intercepts = intercepts, B = B[nz, , drop = FALSE],
       n_features = nrow(B), n_folds = ncol(B))
}

predict_clock <- function(clock, M) {
  genes <- rownames(clock$B)
  found <- genes[genes %in% rownames(M)]
  Bf    <- clock$B[found, , drop = FALSE]
  per_fold <- crossprod(M[found, , drop = FALSE], Bf)          # groups x folds
  per_fold <- sweep(per_fold, 2, clock$intercepts, "+")
  w <- rowMeans(abs(clock$B))
  list(pred = rowMeans(per_fold), per_fold = per_fold,
       n_genes = length(genes), n_found = length(found),
       share_found = sum(w[found]) / sum(w),
       missing = setdiff(genes, found))
}

# Re-finds the 12 flagged donors (extreme GRID2 in the SfN pseudobulk, as in script 02)
find_flagged <- function() {
  if (!file.exists(SFN_PB_FILE)) {
    cat("SfN pseudobulk not found; the flagged-donor sensitivity check is skipped.\n")
    return(character(0))
  }
  tryCatch({
    invisible(requireNamespace("SingleCellExperiment", quietly = TRUE))
    sfn  <- readRDS(SFN_PB_FILE)
    sc   <- SummarizedExperiment::assay(sfn, "counts")
    ids  <- norm_id(colnames(sfn))
    lib  <- Matrix::colSums(sc)
    keep <- lib > 0
    g    <- as.matrix(sc["GRID2", keep, drop = FALSE])
    lc   <- as.numeric(edgeR::cpm(g, lib.size = lib[keep], log = TRUE, prior.count = 2))
    z    <- (lc - median(lc)) / mad(lc)
    ids[keep][which(z > 5)]
  }, error = function(e) {
    cat("Flag check failed (", conditionMessage(e), "); sensitivity check skipped.\n")
    character(0)
  })
}

to_dgc <- function(m) {
  if (methods::is(m, "dgCMatrix")) return(m)
  if (is.matrix(m)) return(methods::as(Matrix::Matrix(m, sparse = TRUE), "CsparseMatrix"))
  methods::as(m, "dgCMatrix")
}

# Part A: per-donor mean log-normalized expression of the needed genes
build_clock_input <- function(genes_needed) {
  suppressPackageStartupMessages(library(SeuratObject))
  cat("No saved clock input yet, so building it from the Seurat object.\n")
  cat("Loading", SEURAT_FILE, "\n  (21 GB: this can take 20-40 minutes. Leave RStudio alone.)\n")
  t0  <- Sys.time()
  obj <- readRDS(SEURAT_FILE)
  cat("Loaded in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
  if (!inherits(obj, "Seurat")) {
    stop("SEURAT_FILE is a '", class(obj)[1], "', not a Seurat object.", call. = FALSE)
  }
  md <- obj@meta.data
  cat(nrow(md), "nuclei in the object\n")
  
  donor_col <- CELL_DONOR_COL
  if (!donor_col %in% colnames(md)) {
    cand <- grep("projid", colnames(md), ignore.case = TRUE, value = TRUE)
    if (!length(cand)) {
      stop("No '", CELL_DONOR_COL, "' column in the cell metadata. Columns: ",
           paste(colnames(md), collapse = ", "), call. = FALSE)
    }
    donor_col <- cand[1]
    cat("Using donor column:", donor_col, "\n")
  }
  sub_col <- CELL_SUBTYPE_COL
  if (!sub_col %in% colnames(md)) {
    has_all <- vapply(colnames(md), function(v) {
      x <- md[[v]]
      if (!(is.character(x) || is.factor(x))) return(FALSE)
      u <- unique(as.character(x))
      length(u) <= 200 &&
        all(vapply(names(SUBTYPES), function(s) any(grepl(s, u, ignore.case = TRUE)), logical(1)))
    }, logical(1))
    if (!any(has_all)) {
      stop("No cell metadata column contains all three subtype labels. Columns: ",
           paste(colnames(md), collapse = ", "), call. = FALSE)
    }
    sub_col <- colnames(md)[has_all][1]
    cat("Using subtype column:", sub_col, "\n")
  }
  
  labs_all <- as.character(md[[sub_col]])
  cat("Cell labels in '", sub_col, "':\n", sep = "")
  print(sort(table(labs_all, useNA = "ifany"), decreasing = TRUE))
  present <- unique(labs_all[!is.na(labs_all)])
  labmap  <- vapply(names(SUBTYPES), function(s) {
    if (SUBTYPES[[s]] %in% present) return(SUBTYPES[[s]])
    m <- present[grepl(s, present, ignore.case = TRUE)]
    if (length(m) == 1) m else NA_character_
  }, character(1))
  if (anyNA(labmap)) {
    stop("Could not find one clear label for: ", paste(names(labmap)[is.na(labmap)], collapse = ", "),
         ". Edit SUBTYPES to match the labels printed above.", call. = FALSE)
  }
  
  is_ast <- grepl("^Ast", labs_all)
  if (!any(is_ast)) {
    cat("No labels start with 'Ast'; every nucleus counts as an astrocyte.\n")
    is_ast <- rep(TRUE, length(labs_all))
  }
  left_out <- setdiff(unique(labs_all[!is_ast]), NA)
  if (length(left_out)) {
    cat("Not counted as astrocytes:", paste(left_out, collapse = ", "), "\n")
  }
  keep  <- which(is_ast & !is.na(md[[donor_col]]))
  cells <- rownames(md)[keep]
  
  rna <- obj[["RNA"]]
  if (inherits(rna, "Assay5") && length(SeuratObject::Layers(rna, search = "counts")) > 1) {
    cat("Joining split count layers...\n")
    rna <- SeuratObject::JoinLayers(rna)
  }
  counts <- tryCatch(SeuratObject::LayerData(rna, layer = "counts"),
                     error = function(e) SeuratObject::GetAssayData(rna, slot = "counts"))
  if (!all(cells %in% colnames(counts))) {
    stop("Some nuclei in the metadata are missing from the RNA counts.", call. = FALSE)
  }
  counts <- counts[, cells]
  rm(obj, rna)
  invisible(gc())
  
  cat("Computing per-nucleus totals over", nrow(counts), "genes...\n")
  lib <- Matrix::colSums(counts)
  ok  <- lib > 0
  found <- intersect(genes_needed, rownames(counts))
  cat(length(found), "of", length(genes_needed), "needed genes are in the object\n")
  
  X <- to_dgc(counts[found, ok, drop = FALSE])
  rm(counts)
  invisible(gc())
  X <- X %*% Matrix::Diagonal(x = 1e4 / lib[ok])
  X <- to_dgc(X)
  X@x <- log1p(X@x)
  
  donor <- norm_id(md[[donor_col]][keep])[ok]
  short <- names(labmap)[match(labs_all[keep], labmap)][ok]
  g_all <- paste(donor, "ALL", sep = "|")
  g_sub <- ifelse(is.na(short), NA_character_, paste(donor, short, sep = "|"))
  lev   <- c(sort(unique(g_all)), sort(unique(g_sub[!is.na(g_sub)])))
  ii <- c(seq_along(g_all), which(!is.na(g_sub)))
  jj <- c(match(g_all, lev), match(g_sub[!is.na(g_sub)], lev))
  G  <- Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(length(g_all), length(lev)))
  n  <- Matrix::colSums(G)
  
  cat("Averaging over", length(lev), "donor x cell-type groups...\n")
  M <- sweep(as.matrix(X %*% G), 2, n, "/")
  dimnames(M) <- list(found, lev)
  
  gmeta <- data.frame(group     = lev,
                      donor     = sub("\\|.*$", "", lev),
                      celltype  = sub("^.*\\|", "", lev),
                      n_cells   = as.numeric(n),
                      mean_umis = as.numeric(Matrix::crossprod(G, lib[ok])) / as.numeric(n),
                      stringsAsFactors = FALSE)
  out <- list(mean_lognorm = M, meta = gmeta, genes_requested = genes_needed,
              genes_found = found, labels = labmap, subtype_col = sub_col,
              donor_col = donor_col, source = SEURAT_FILE, built = Sys.time())
  saveRDS(out, INPUT_CACHE)
  cat("Saved to", INPUT_CACHE, "(later runs skip the big load)\n")
  out
}

# Fits one model and returns the requested terms
fit1 <- function(model, data, response, focal, covars, report = focal[1]) {
  need <- unique(c(response, focal, covars))
  dd   <- droplevels(data[complete.cases(data[, need, drop = FALSE]), , drop = FALSE])
  if (nrow(dd) < 15) return(NULL)
  terms <- c(focal, usable(dd, setdiff(covars, focal)))
  tryCatch({
    f  <- lm(reformulate(terms, response), data = dd)
    co <- coef(summary(f))
    ci <- suppressMessages(confint(f))
    do.call(rbind, lapply(report, function(r) {
      if (!r %in% rownames(co)) return(NULL)
      data.frame(model = model, term = r, beta = co[r, 1], se = co[r, 2],
                 ci_low = ci[r, 1], ci_high = ci[r, 2], p = co[r, 4], n = nobs(f),
                 row.names = NULL, stringsAsFactors = FALSE)
    }))
  }, error = function(e) {
    cat("    ", model, "failed:", conditionMessage(e), "\n")
    NULL
  })
}


# ---- STEP 1: quick checks before anything slow -------------------------------

cat("==== STEP 1: quick checks ====\n")
writeLines(PLAN, file.path(OUT_DIR, "analysis_plan.txt"))
cat("Plan saved to", file.path(OUT_DIR, "analysis_plan.txt"), "\n")

clocks <- lapply(CLOCKS, function(f) read_clock(find_clock_file(f)))
for (cl in names(clocks)) {
  k <- clocks[[cl]]
  cat(sprintf("Clock %-15s %d folds | %d genes listed, %d with a nonzero weight in any fold\n",
              cl, k$n_folds, k$n_features, nrow(k$B)))
  cat("   intercepts:", paste(round(k$intercepts, 1), collapse = ", "), "\n")
  cat("   nonzero genes per fold:", paste(colSums(k$B != 0), collapse = ", "), "\n")
}
pk  <- clocks[[PRIMARY_CLOCK]]
avg <- rowMeans(pk$B)
cat("\nPrimary clock: genes with the largest average weight\n")
cat("   rise with age: ", paste(names(head(sort(avg, decreasing = TRUE), 12)), collapse = ", "), "\n")
cat("   fall with age: ", paste(names(head(sort(avg), 12)), collapse = ", "), "\n")

genes_needed <- sort(unique(c(unlist(lapply(clocks, function(k) rownames(k$B))), REACTIVE_GENES)))

meta_raw  <- as.data.frame(readRDS(META_FILE))
slope_raw <- read.csv(SLOPE_FILE, stringsAsFactors = FALSE, check.names = FALSE)
need_meta <- c("projid", "AD", "age_death", "msex", "educ", "pmi", "study",
               "chemistry", "braaksc", "amyloid")
miss <- setdiff(need_meta, colnames(meta_raw))
if (length(miss)) stop("Missing from META_FILE: ", paste(miss, collapse = ", "), call. = FALSE)
if (!all(c("projid", SLOPE_COL) %in% colnames(slope_raw))) {
  stop("SLOPE_FILE needs columns 'projid' and '", SLOPE_COL, "'.", call. = FALSE)
}

meta <- data.frame(donor = norm_id(meta_raw$projid), stringsAsFactors = FALSE)
meta$AD        <- trimws(as.character(meta_raw$AD))
meta$AD[meta$AD %in% c("NA", "")] <- NA
meta$tau       <- to_num(meta_raw$braaksc, "braaksc")
meta$amyloid   <- to_num(meta_raw$amyloid, "amyloid")
meta$sex       <- clean_factor(meta_raw$msex)
meta$educ      <- to_num(meta_raw$educ, "educ")
meta$pmi       <- to_num(meta_raw$pmi, "pmi")
meta$study     <- clean_factor(meta_raw$study)
meta$chemistry <- clean_factor(meta_raw$chemistry)
meta$braak_group <- cut(meta$tau, breaks = c(-Inf, 2, 4, Inf),
                        labels = c("Braak 0-2", "Braak 3-4", "Braak 5-6"))
age_chr      <- trimws(as.character(meta_raw$age_death))
AGE_CENSORED <- any(grepl("+", age_chr, fixed = TRUE))
meta$age_num   <- to_num(sub("+", "", age_chr, fixed = TRUE), "age_death")
meta$age_group <- cut(meta$age_num, breaks = c(-Inf, 80, 85, 90, Inf), right = FALSE,
                      labels = c("<80", "80-84", "85-89", "90+"))
meta$age_band  <- as.numeric(meta$age_group)
meta$age_per5  <- meta$age_num / 5
AGE_TERM_COV   <- if (AGE_CENSORED) "age_group" else "age_num"
AGE_TERM_FOCAL <- if (AGE_CENSORED) "age_band"  else "age_per5"

slope <- data.frame(donor = norm_id(slope_raw$projid),
                    cog_slope = to_num(slope_raw[[SLOPE_COL]], SLOPE_COL),
                    stringsAsFactors = FALSE)
meta <- merge(meta[!duplicated(meta$donor), ], slope[!duplicated(slope$donor), ],
              by = "donor", all.x = TRUE)
cat("\nMetadata:", nrow(meta), "donors,", sum(!is.na(meta$cog_slope)), "with a cognition slope\n")
cat("Age at death:", if (AGE_CENSORED) "capped at 90+, so age bands are used" else "continuous", "\n")
if (!all(c(CASE_LABEL, CONTROL_LABEL) %in% meta$AD)) {
  stop("CASE_LABEL / CONTROL_LABEL don't match the AD column values: ",
       paste(unique(meta$AD), collapse = ", "), call. = FALSE)
}
cat("Step 1 OK.\n\n")


# ---- STEP 2 (Part A): clock input --------------------------------------------

cat("==== STEP 2: clock input ====\n")
if (file.exists(INPUT_CACHE)) {
  cat("Using saved clock input:", INPUT_CACHE, "\n")
  cin <- readRDS(INPUT_CACHE)
  if (!all(genes_needed %in% cin$genes_requested)) {
    stop("The saved clock input was built for a different gene list. Delete ", INPUT_CACHE,
         " and click Source again.", call. = FALSE)
  }
} else {
  cin <- build_clock_input(genes_needed)
}
M  <- cin$mean_lognorm
gm <- cin$meta
cat("Donors per cell type (all / enough nuclei):\n")
for (ct in c("ALL", names(SUBTYPES))) {
  nc    <- gm$n_cells[gm$celltype == ct]
  min_n <- if (ct == "ALL") MIN_CELLS_ALL else MIN_CELLS_SUB
  cat(sprintf("  %-7s %4d / %4d  (>= %d nuclei)  median nuclei = %d\n",
              ct, length(nc), sum(nc >= min_n), min_n, as.integer(median(nc))))
}


# ---- STEP 3 (Part B): predicted age ------------------------------------------

cat("\n==== STEP 3: predicted age ====\n")
pred_list <- list()
diag_list <- list()
for (cl in names(clocks)) {
  pr <- predict_clock(clocks[[cl]], M)
  cat(sprintf("%-15s %d of %d clock genes found in ROSMAP, carrying %.0f%% of the clock's weight\n",
              cl, pr$n_found, pr$n_genes, 100 * pr$share_found))
  if (pr$share_found < 0.8) {
    cat("   WARNING: under 80% of the weight found. Missing genes, e.g.:",
        paste(head(pr$missing, 10), collapse = ", "), "\n")
  }
  all_idx <- gm$celltype[match(colnames(M), gm$group)] == "ALL"
  fc <- suppressWarnings(cor(pr$per_fold[all_idx, , drop = FALSE]))
  cat(sprintf("   agreement between the 5 fold models (all astrocytes): median r = %.2f, lowest r = %.2f\n",
              median(fc[upper.tri(fc)]), min(fc[upper.tri(fc)])))
  pred_list[[cl]] <- data.frame(clock = cl, group = colnames(M), pred = pr$pred,
                                stringsAsFactors = FALSE)
  diag_list[[cl]] <- pr
}
P <- merge(do.call(rbind, pred_list), gm, by = "group")
R <- REACTIVE_GENES[REACTIVE_GENES %in% rownames(M)]
if (length(R)) {
  rx <- as.data.frame(t(M[R, , drop = FALSE]))
  colnames(rx) <- paste0("rx_", R)
  rx$group <- rownames(rx)
  P <- merge(P, rx, by = "group")
}
cat("Reactive-score genes found:", paste(R, collapse = ", "), "\n")

flagged <- find_flagged()
cat("Flagged donors (extreme GRID2 libraries):", length(flagged), "\n")


# ---- STEP 4 (Part C): tests --------------------------------------------------

prep <- function(cl, ct, set) {
  d <- P[P$clock == cl & P$celltype == ct, , drop = FALSE]
  d <- d[d$n_cells >= (if (ct == "ALL") MIN_CELLS_ALL else MIN_CELLS_SUB), , drop = FALSE]
  d <- merge(d, meta, by = "donor")
  if (set == "without_flagged") d <- d[!d$donor %in% flagged, , drop = FALSE]
  d$log_ncells <- log(d$n_cells)
  d$AD_case <- ifelse(d$AD == CASE_LABEL, 1, ifelse(d$AD == CONTROL_LABEL, 0, NA))
  ok <- !is.na(d$pred) & !is.na(d[[AGE_TERM_COV]])
  d$gap <- NA_real_
  if (sum(ok) > 10) d$gap[ok] <- resid(lm(reformulate(AGE_TERM_COV, "pred"), data = d[ok, ]))
  d$gap_z <- d$gap / sd(d$gap, na.rm = TRUE)
  rcols <- grep("^rx_", colnames(d), value = TRUE)
  if (length(rcols)) {
    z <- vapply(rcols, function(v) (d[[v]] - mean(d[[v]], na.rm = TRUE)) / sd(d[[v]], na.rm = TRUE),
                numeric(nrow(d)))
    d$reactive <- rowMeans(matrix(z, nrow = nrow(d)), na.rm = TRUE)
  } else {
    d$reactive <- NA_real_
  }
  d
}

run_models <- function(d) {
  tech <- c("sex", "pmi", "study", "chemistry", "log_ncells")
  ctrl <- d[which(d$AD == CONTROL_LABEL), , drop = FALSE]
  v4   <- c("cog_slope", "gap_z", "tau", "amyloid", AGE_TERM_COV, "educ", tech)
  d4   <- d[complete.cases(d[, v4]), , drop = FALSE]
  rbind(
    fit1("C0_predicted_age_vs_real_age_controls", ctrl, "pred", AGE_TERM_FOCAL, tech),
    fit1("C0b_predicted_age_vs_real_age_all", d, "pred", AGE_TERM_FOCAL, tech),
    fit1("H1_gap_AD_vs_control", d, "gap", "AD_case", c(AGE_TERM_COV, tech)),
    fit1("H2_gap_vs_braak", d, "gap", "tau", c(AGE_TERM_COV, tech)),
    fit1("S_gap_vs_amyloid", d, "gap", "amyloid", c(AGE_TERM_COV, tech)),
    fit1("S_gap_vs_braak_and_amyloid", d, "gap", c("tau", "amyloid"), c(AGE_TERM_COV, tech),
         report = c("tau", "amyloid")),
    fit1("H3_cognition_vs_gap", d4, "cog_slope", "gap_z", c(AGE_TERM_COV, "educ", tech)),
    fit1("H4_cognition_vs_gap_plus_tau_amyloid", d4, "cog_slope", "gap_z",
         c("tau", "amyloid", AGE_TERM_COV, "educ", tech)),
    fit1("E1_gap_vs_braak_adjusted_for_reactive", d, "gap", c("tau", "reactive"),
         c(AGE_TERM_COV, tech), report = c("tau", "reactive")))
}

cat("\n==== STEP 4: models ====\n")
res_list   <- list()
donor_list <- list()
for (cl in names(clocks)) {
  for (ct in c("ALL", names(SUBTYPES))) {
    for (set in c("all_donors", "without_flagged")) {
      if (set == "without_flagged" && !length(flagged)) next
      d <- prep(cl, ct, set)
      if (nrow(d) < 20) next
      r <- run_models(d)
      if (!is.null(r)) {
        res_list[[length(res_list) + 1]] <- cbind(clock = cl, celltype = ct, set = set, r,
                                                  stringsAsFactors = FALSE)
      }
      if (set == "all_donors") {
        donor_list[[length(donor_list) + 1]] <-
          d[, c("clock", "celltype", "donor", "n_cells", "pred", "gap", "gap_z", "reactive",
                "age_num", "age_group", "AD", "tau", "amyloid", "cog_slope")]
      }
    }
  }
}
res <- do.call(rbind, res_list)
primary_models <- c("H1_gap_AD_vs_control", "H2_gap_vs_braak",
                    "H3_cognition_vs_gap", "H4_cognition_vs_gap_plus_tau_amyloid")
res$p_bh_primary <- NA_real_
for (k in unique(paste(res$clock, res$celltype, res$set))) {
  i <- which(paste(res$clock, res$celltype, res$set) == k & res$model %in% primary_models)
  res$p_bh_primary[i] <- p.adjust(res$p[i], method = "BH")
}
res$p_bh_subtypes <- NA_real_
for (k in unique(paste(res$clock, res$set, res$model, res$term))) {
  i <- which(paste(res$clock, res$set, res$model, res$term) == k & res$celltype %in% names(SUBTYPES))
  if (length(i)) res$p_bh_subtypes[i] <- p.adjust(res$p[i], method = "BH")
}
write.csv(res, file.path(OUT_DIR, "aging_clock_results.csv"), row.names = FALSE)
donors_out <- do.call(rbind, donor_list)
write.csv(donors_out, file.path(OUT_DIR, "aging_clock_per_donor.csv"), row.names = FALSE)


# ---- STEP 5: summary (paste this back) ---------------------------------------

show_rows <- function(r, bh = NULL) {
  for (i in seq_len(nrow(r))) {
    extra <- if (!is.null(bh)) sprintf("  BH = %-8.3g", r[[bh]][i]) else ""
    cat(sprintf("  %-40s %-9s beta = %8.3f [%8.3f, %8.3f]  p = %-9.3g%s n = %d\n",
                r$model[i], r$term[i], r$beta[i], r$ci_low[i], r$ci_high[i], r$p[i], extra,
                as.integer(r$n[i])))
  }
}
pick <- function(cl, ct, set, models) {
  r <- res[res$clock == cl & res$celltype == ct & res$set == set & res$model %in% models, ]
  r[order(match(r$model, models)), ]
}

cat("\n==== CHECK 0: does the clock track real age in ROSMAP? ====\n")
cat("beta = years of predicted age per",
    if (AGE_CENSORED) "age band (about 5 years)" else "5 years of real age",
    "(a perfect clock gives about 5)\n")
for (cl in names(clocks)) {
  d   <- prep(cl, "ALL", "all_donors")
  ctl <- d[which(d$AD == CONTROL_LABEL), ]
  sp  <- suppressWarnings(cor.test(ctl$pred, ctl$age_num, method = "spearman", exact = FALSE))
  c0  <- res[res$clock == cl & res$celltype == "ALL" & res$set == "all_donors" &
               res$model == "C0_predicted_age_vs_real_age_controls", ]
  cat(sprintf("\n%s: %d donors; predicted age median %.1f (range %.1f to %.1f); real age median %.1f\n",
              cl, nrow(d), median(d$pred), min(d$pred), max(d$pred), median(d$age_num, na.rm = TRUE)))
  cat(sprintf("  controls: Spearman rho = %.3f, p = %.3g (n = %d)\n", sp$estimate, sp$p.value, nrow(ctl)))
  if (nrow(c0)) {
    verdict <- if (c0$beta > 0 && c0$p < 0.05) "TRACKS AGE" else "DOES NOT TRACK AGE"
    cat(sprintf("  adjusted: beta = %.2f [%.2f, %.2f], p = %.3g  ->  %s\n",
                c0$beta, c0$ci_low, c0$ci_high, c0$p, verdict))
  }
}

cat("\n==== PRIMARY: all astrocytes, clock", PRIMARY_CLOCK, "====\n")
cat("H1/H2/S: beta = years of age gap (AD vs control; per Braak stage; per unit amyloid)\n")
cat("H3/H4:   beta = change in cognition slope per 1 SD of age gap (negative = faster decline)\n")
show_rows(pick(PRIMARY_CLOCK, "ALL", "all_donors", primary_models), bh = "p_bh_primary")
cat("Supporting and exploratory:\n")
show_rows(pick(PRIMARY_CLOCK, "ALL", "all_donors",
               c("S_gap_vs_amyloid", "S_gap_vs_braak_and_amyloid",
                 "E1_gap_vs_braak_adjusted_for_reactive")))

cat("\n==== SENSITIVITY ====\n")
if (length(flagged)) {
  cat("Without the", length(flagged), "flagged donors (clock", PRIMARY_CLOCK, "):\n")
  show_rows(pick(PRIMARY_CLOCK, "ALL", "without_flagged", primary_models))
}
for (cl in setdiff(names(clocks), PRIMARY_CLOCK)) {
  cat("Clock", cl, "(all donors):\n")
  show_rows(pick(cl, "ALL", "all_donors", primary_models))
}

cat("\n==== SUBTYPES (clock", PRIMARY_CLOCK, ", all donors; BH across subtypes) ====\n")
for (m in c("C0_predicted_age_vs_real_age_controls", primary_models)) {
  r <- res[res$clock == PRIMARY_CLOCK & res$set == "all_donors" & res$model == m &
             res$celltype %in% names(SUBTYPES), ]
  if (!nrow(r)) next
  cat(m, "\n")
  for (i in seq_len(nrow(r))) {
    cat(sprintf("  %-7s beta = %8.3f [%8.3f, %8.3f]  p = %-9.3g BH = %-8.3g n = %d\n",
                r$celltype[i], r$beta[i], r$ci_low[i], r$ci_high[i], r$p[i],
                r$p_bh_subtypes[i], as.integer(r$n[i])))
  }
}


# ---- STEP 6: figures and methods notes ---------------------------------------

save_both <- function(p, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
d1 <- prep(PRIMARY_CLOCK, "ALL", "all_donors")
d1$Diagnosis <- factor(ifelse(d1$AD == CASE_LABEL, "AD",
                              ifelse(d1$AD == CONTROL_LABEL, "Control", NA)),
                       levels = c("Control", "AD"))
f1 <- ggplot(d1[!is.na(d1$age_num), ], aes(age_num, pred, colour = Diagnosis)) +
  geom_jitter(width = 0.3, height = 0, alpha = 0.6, size = 1.2) +
  geom_smooth(data = d1[which(d1$Diagnosis == "Control"), ], method = "lm",
              formula = y ~ x, colour = "black") +
  labs(x = if (AGE_CENSORED) "Age at death (90+ shown at 90)" else "Age at death",
       y = "Predicted astrocyte age", colour = NULL,
       subtitle = "Line: control donors") +
  theme_classic(base_size = 14)
save_both(f1, "fig1_predicted_vs_real_age", 6.5, 5)

f2 <- ggplot(d1[!is.na(d1$braak_group) & !is.na(d1$gap), ], aes(braak_group, gap)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.15, alpha = 0.35, size = 0.9) +
  labs(x = NULL, y = "Astrocyte age gap (years)") +
  theme_classic(base_size = 14)
save_both(f2, "fig2_age_gap_by_braak", 6, 4.5)

f3 <- ggplot(d1[!is.na(d1$cog_slope) & !is.na(d1$gap_z), ], aes(gap_z, cog_slope)) +
  geom_point(aes(colour = Diagnosis), alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black") +
  labs(x = "Astrocyte age gap (SD)", y = "Global cognition slope", colour = NULL,
       subtitle = "Unadjusted view; adjusted estimates are in the results table") +
  theme_classic(base_size = 14)
save_both(f3, "fig3_age_gap_vs_cognition_slope", 6.5, 5)

f4 <- res[res$clock == PRIMARY_CLOCK & res$set == "all_donors" &
            res$model %in% c("H2_gap_vs_braak", "H4_cognition_vs_gap_plus_tau_amyloid"), ]
if (nrow(f4)) {
  f4$celltype <- factor(f4$celltype, levels = rev(c("ALL", names(SUBTYPES))))
  f4$model <- factor(f4$model, levels = c("H2_gap_vs_braak", "H4_cognition_vs_gap_plus_tau_amyloid"),
                     labels = c("Age gap per Braak stage (years)",
                                "Cognition slope per SD age gap\n(adjusted for tau, amyloid)"))
  p4 <- ggplot(f4, aes(x = beta, y = celltype, xmin = ci_low, xmax = ci_high)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange() +
    facet_wrap(~ model, scales = "free_x") +
    labs(x = "Estimate (95% CI)", y = NULL) +
    theme_classic(base_size = 13)
  save_both(p4, "fig4_effects_by_celltype", 9, 4)
}

pd <- diag_list[[PRIMARY_CLOCK]]
notes <- c(
  paste("Run date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Clock: Muralidharan et al., Advanced Science 2025; Zenodo 10.5281/zenodo.15188642.",
  paste("Primary clock file:", clocks[[PRIMARY_CLOCK]]$file),
  sprintf("Clock genes found: %d of %d (%.0f%% of weight); mean of %d fold models.",
          pd$n_found, pd$n_genes, 100 * pd$share_found, clocks[[PRIMARY_CLOCK]]$n_folds),
  paste("Input source:", cin$source),
  "Per donor: mean of per-nucleus log1p(counts / nucleus total x 1e4) over astrocyte nuclei.",
  sprintf("Minimum nuclei: %d (all astrocytes), %d (subtypes).", MIN_CELLS_ALL, MIN_CELLS_SUB),
  paste("Age gap: residual of predicted age on", AGE_TERM_COV, "."),
  "Covariates: age, sex, PMI, study, chemistry, log nuclei count; + education for cognition.",
  paste("Flagged donors excluded in sensitivity analysis:", length(flagged)))
writeLines(notes, file.path(OUT_DIR, "methods_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nDone. Tables, figures, the plan and methods notes are in:", OUT_DIR, "\n")