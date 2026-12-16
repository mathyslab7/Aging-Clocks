# =============================================================================
# 09_other_celltype_clocks_rerun.R
# =============================================================================
# Is it just astrocytes? Applies the same paper's clocks for OPCs (5p),
# microglia (5o) and oligodendrocytes (5m) to the matching ROSMAP cell-type
# files, with exactly the plan script 06 used for astrocytes.
#
#   Part A  Per donor: average log-normalized expression of each clock's
#           genes over that cell type's nuclei. One big file load per cell
#           type, saved afterwards, so a rerun skips finished cell types.
#   Part B  Predicted age = mean of the 5 fold models.
#   Part C  The tests below.
#
# HOW TO RUN
#   - Start it when you can leave the workstation alone: each file takes
#     20-60 minutes to load. Order: OPCs, microglia, oligodendrocytes
#     (largest last). If R runs out of memory on one, restart RStudio and
#     Source again: finished cell types are reused, so it picks up where it
#     stopped.
#   - Needs 5m, 5o and 5p in F:/scentropy/ROSMAP/aging_clock/ (extract the
#     whole "Supplementary Data 5" folder there).
#   - Paste everything from "==== SUMMARY" down.
# =============================================================================


# ---- SETTINGS ----------------------------------------------------------------

WORK_DIR  <- "F:/scentropy/ROSMAP"
OUT_DIR    <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "other_celltypes")
CACHE_DIR <- file.path(OUT_DIR, "inputs")
CLOCK_DIR  <- file.path(WORK_DIR, "aging_clock_id_matched")
RESULTS_06 <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "aging_clock_results.csv")

# file = Seurat object name in WORK_DIR (".rds" added if needed)
# labels = which cell labels count as this cell type (checked against the
#          printed label table; edit if needed)
CELLTYPES <- list(
  OPCs             = list(file   = "Opc_5000_with_ROSMAPmeta_updated",
                          clock  = "Supplementary_Data_5p.csv",
                          labels = "^OPC"),
  Microglia        = list(file   = "Immune_5000_with_ROSMAPmeta_updated",
                          clock  = "Supplementary_Data_5o.csv",
                          labels = "^Mic"),
  Oligodendrocytes = list(file   = "Oli_5000_with_ROSMAPmeta_updated",
                          clock  = "Supplementary_Data_5m.csv",
                          labels = "^Oli"))

CELL_DONOR_COL <- "projid"
CELL_LABEL_COL <- "cell_type_high_resolution"   # auto-detected if missing

META_FILE     <- file.path(WORK_DIR, "Astrocyte_donor_metadata.rds")
SLOPE_FILE    <- file.path(WORK_DIR, "outputs", "metadata", "Ast_donor_meta_with_CR.csv")
SLOPE_COL     <- "cogng_random_slope"
CASE_LABEL    <- "yes"
CONTROL_LABEL <- "no"
SFN_PB_FILE   <- file.path(WORK_DIR, "Astrocyte_pseudobulk_SCE.rds")   # to re-find the 12 flagged donors
RESULTS_06 <- file.path(WORK_DIR, "outputs", "aging_clock_id_matched", "aging_clock_results.csv")

MIN_CELLS <- 50

PLAN <- c(
  "OTHER CELL-TYPE CLOCKS IN ROSMAP - PLAN (fixed before running)",
  "Clocks: Muralidharan et al. 2025 bootstrapped-pseudobulk clocks for OPCs (5p), microglia (5o),",
  "oligodendrocytes (5m). Same pipeline as script 06 (mean log-normalized expression per donor,",
  sprintf("mean of 5 fold models), donors with >= %d nuclei of that cell type.", MIN_CELLS),
  "CHECK 0 per cell type: in controls, predicted age should rise with real age (beta > 0, p < 0.05).",
  "Then, as in script 06: H1 age gap AD vs control; H2 age gap vs Braak; H3 cognition slope vs gap;",
  "H4 H3 + tau + amyloid. Covariates: age, sex, PMI, study, chemistry, log nuclei count",
  "(+ education for cognition). BH across H1-H4 within each cell type.",
  "Sensitivity: without the 12 flagged donors.",
  "Summary question: how many of the four glial clocks (with astrocytes from script 06) track age",
  "in ROSMAP controls. A clock's results only count if it passed script 07's input check.")


# ---- Setup -------------------------------------------------------------------

options(error = NULL, width = 150)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
need_pkgs <- c("Matrix", "ggplot2", "SeuratObject")
missing_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install these packages first, then click Source again: ",
       paste(missing_pkgs, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(Matrix)
  library(ggplot2)
})
writeLines(PLAN, file.path(OUT_DIR, "analysis_plan.txt"))


# ---- Helpers -----------------------------------------------------------------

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
  pat  <- paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$")
  hits <- list.files(CLOCK_DIR, pattern = pat, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) {
    stop(fname, " not found inside ", CLOCK_DIR,
         "\n  Extract the 'Supplementary Data 5' folder from Supplementary_Data.zip there.",
         call. = FALSE)
  }
  hits[1]
}
read_clock <- function(path) {
  d    <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  fold_cols <- grep("fold", colnames(d), ignore.case = TRUE)
  if (!length(fold_cols)) fold_cols <- seq(2, ncol(d))
  B <- vapply(d[fold_cols], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d)))
  B <- matrix(B, nrow = nrow(d))
  int_row <- grep("intercept", feat, ignore.case = TRUE)
  if (length(int_row) != 1) stop("Expected one 'intercept' row in ", path, call. = FALSE)
  intercepts <- B[int_row, ]
  B <- B[-int_row, , drop = FALSE]
  rownames(B) <- feat[-int_row]
  B[is.na(B)] <- 0
  if (anyDuplicated(rownames(B))) B <- rowsum(B, rownames(B))
  list(file = path, intercepts = intercepts, B = B[rowSums(B != 0) > 0, , drop = FALSE])
}
predict_clock <- function(clock, M) {
  genes <- rownames(clock$B)
  found <- genes[genes %in% rownames(M)]
  pf <- crossprod(M[found, , drop = FALSE], clock$B[found, , drop = FALSE])
  pf <- sweep(pf, 2, clock$intercepts, "+")
  w  <- rowMeans(abs(clock$B))
  list(pred = rowMeans(pf), n_genes = length(genes), n_found = length(found),
       share_found = sum(w[found]) / sum(w))
}
to_dgc <- function(m) {
  if (methods::is(m, "dgCMatrix")) return(m)
  if (is.matrix(m)) return(methods::as(Matrix::Matrix(m, sparse = TRUE), "CsparseMatrix"))
  methods::as(m, "dgCMatrix")
}
resolve_file <- function(base) {
  f <- file.path(WORK_DIR, paste0(base, ".rds"))
  if (file.exists(f)) return(f)
  hits <- list.files(WORK_DIR, pattern = paste0("^", base), full.names = TRUE, ignore.case = TRUE)
  hits <- hits[grepl("\\.rds$", hits, ignore.case = TRUE)]
  if (length(hits)) return(hits[1])
  stop("Can't find ", base, ".rds in ", WORK_DIR, call. = FALSE)
}
find_flagged <- function() {
  if (!file.exists(SFN_PB_FILE)) return(character(0))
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
  }, error = function(e) character(0))
}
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

# Part A for one cell type (cached)
build_input <- function(ct, genes_needed) {
  info  <- CELLTYPES[[ct]]
  cache <- file.path(CACHE_DIR, paste0(ct, "_clock_input.rds"))
  if (file.exists(cache)) {
    x <- readRDS(cache)
    if (all(genes_needed %in% x$genes_requested)) {
      cat("Using saved input for", ct, "\n")
      return(x)
    }
    cat("Saved input for", ct, "was built for a different gene list; rebuilding.\n")
  }
  suppressPackageStartupMessages(library(SeuratObject))
  path <- resolve_file(info$file)
  cat("Loading", path, "\n  (this can take 20-60 minutes; leave RStudio alone)\n")
  t0  <- Sys.time()
  obj <- readRDS(path)
  cat("Loaded in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
  if (!inherits(obj, "Seurat")) stop(path, " is not a Seurat object.", call. = FALSE)
  md <- obj@meta.data
  cat(nrow(md), "nuclei in the object\n")
  
  donor_col <- CELL_DONOR_COL
  if (!donor_col %in% colnames(md)) {
    cand <- grep("projid", colnames(md), ignore.case = TRUE, value = TRUE)
    if (!length(cand)) stop("No donor (projid) column in ", path, call. = FALSE)
    donor_col <- cand[1]
  }
  lab_col <- CELL_LABEL_COL
  if (!lab_col %in% colnames(md)) {
    ok <- vapply(colnames(md), function(v) {
      x <- md[[v]]
      if (!(is.character(x) || is.factor(x))) return(FALSE)
      u <- unique(as.character(x))
      length(u) <= 200 && any(grepl(info$labels, u, ignore.case = TRUE))
    }, logical(1))
    if (!any(ok)) {
      stop("No metadata column has labels matching '", info$labels, "' in ", path,
           ". Columns: ", paste(colnames(md), collapse = ", "), call. = FALSE)
    }
    lab_col <- colnames(md)[ok][1]
  }
  labs <- as.character(md[[lab_col]])
  cat("Labels in '", lab_col, "':\n", sep = "")
  print(sort(table(labs, useNA = "ifany"), decreasing = TRUE))
  sel <- grepl(info$labels, labs, ignore.case = TRUE) & !is.na(md[[donor_col]])
  if (!any(sel)) {
    stop("No labels match '", info$labels, "' for ", ct, ". Edit 'labels' in CELLTYPES.",
         call. = FALSE)
  }
  cat("Counted as ", ct, ": ", paste(unique(labs[sel]), collapse = ", "),
      " (", sum(sel), " nuclei)\n", sep = "")
  cells <- rownames(md)[sel]
  
  rna <- obj[["RNA"]]
  if (inherits(rna, "Assay5") && length(SeuratObject::Layers(rna, search = "counts")) > 1) {
    cat("Joining split count layers...\n")
    rna <- SeuratObject::JoinLayers(rna)
  }
  counts <- tryCatch(SeuratObject::LayerData(rna, layer = "counts"),
                     error = function(e) SeuratObject::GetAssayData(rna, slot = "counts"))
  rm(obj, rna)
  invisible(gc())
  if (!all(cells %in% colnames(counts))) {
    stop("Some nuclei in the metadata are missing from the RNA counts.", call. = FALSE)
  }
  lib   <- Matrix::colSums(counts)[match(cells, colnames(counts))]   # totals over all genes
  found <- intersect(genes_needed, rownames(counts))
  X <- to_dgc(counts[found, cells, drop = FALSE])                    # only the clock genes
  rm(counts)
  invisible(gc())
  X <- to_dgc(X %*% Matrix::Diagonal(x = 1e4 / pmax(lib, 1)))
  X@x <- log1p(X@x)
  
  grp <- factor(norm_id(md[[donor_col]][sel]))
  G   <- Matrix::sparseMatrix(i = seq_along(grp), j = as.integer(grp), x = 1,
                              dims = c(length(grp), nlevels(grp)))
  n   <- Matrix::colSums(G)
  M   <- sweep(as.matrix(X %*% G), 2, n, "/")
  dimnames(M) <- list(found, levels(grp))
  out <- list(mean_lognorm = M,
              meta = data.frame(donor = levels(grp), n_cells = as.numeric(n), stringsAsFactors = FALSE),
              genes_requested = genes_needed, genes_found = found,
              labels_used = unique(labs[sel]), source = path, built = Sys.time())
  saveRDS(out, cache)
  cat("Saved to", cache, "\n")
  out
}


# ---- STEP 1: quick checks before anything slow -------------------------------

cat("==== STEP 1: quick checks ====\n")
clocks <- lapply(CELLTYPES, function(info) read_clock(find_clock_file(info$clock)))
for (ct in names(CELLTYPES)) {
  cat(sprintf("  %-17s clock %s: %d genes | file %s\n", ct, CELLTYPES[[ct]]$clock,
              nrow(clocks[[ct]]$B), basename(resolve_file(CELLTYPES[[ct]]$file))))
}

meta_raw  <- as.data.frame(readRDS(META_FILE))
slope_raw <- read.csv(SLOPE_FILE, stringsAsFactors = FALSE, check.names = FALSE)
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
cat("Metadata:", nrow(meta), "donors\n")
flagged <- find_flagged()
cat("Flagged donors (extreme GRID2 libraries):", length(flagged), "\n")
cat("Step 1 OK.\n")


# ---- STEP 2: per cell type ---------------------------------------------------

prep <- function(P, set) {
  d <- P[P$n_cells >= MIN_CELLS, , drop = FALSE]
  d <- merge(d, meta, by = "donor")
  if (set == "without_flagged") d <- d[!d$donor %in% flagged, , drop = FALSE]
  d$log_ncells <- log(d$n_cells)
  d$AD_case <- ifelse(d$AD == CASE_LABEL, 1, ifelse(d$AD == CONTROL_LABEL, 0, NA))
  ok <- !is.na(d$pred) & !is.na(d[[AGE_TERM_COV]])
  d$gap <- NA_real_
  if (sum(ok) > 10) d$gap[ok] <- resid(lm(reformulate(AGE_TERM_COV, "pred"), data = d[ok, ]))
  d$gap_z <- d$gap / sd(d$gap, na.rm = TRUE)
  d
}
run_models <- function(d) {
  tech <- c("sex", "pmi", "study", "chemistry", "log_ncells")
  ctrl <- d[which(d$AD == CONTROL_LABEL), , drop = FALSE]
  v4   <- c("cog_slope", "gap_z", "tau", "amyloid", AGE_TERM_COV, "educ", tech)
  d4   <- d[complete.cases(d[, v4]), , drop = FALSE]
  rbind(
    fit1("C0_predicted_age_vs_real_age_controls", ctrl, "pred", AGE_TERM_FOCAL, tech),
    fit1("H1_gap_AD_vs_control", d, "gap", "AD_case", c(AGE_TERM_COV, tech)),
    fit1("H2_gap_vs_braak", d, "gap", "tau", c(AGE_TERM_COV, tech)),
    fit1("H3_cognition_vs_gap", d4, "cog_slope", "gap_z", c(AGE_TERM_COV, "educ", tech)),
    fit1("H4_cognition_vs_gap_plus_tau_amyloid", d4, "cog_slope", "gap_z",
         c("tau", "amyloid", AGE_TERM_COV, "educ", tech)))
}

res_list   <- list()
donor_list <- list()
diag_list  <- list()
for (ct in names(CELLTYPES)) {
  cat("\n==== ", ct, " ====\n", sep = "")
  inp <- tryCatch(build_input(ct, rownames(clocks[[ct]]$B)),
                  error = function(e) {
                    cat("  ", ct, "skipped:", conditionMessage(e), "\n")
                    NULL
                  })
  if (is.null(inp)) next
  pr <- predict_clock(clocks[[ct]], inp$mean_lognorm)
  P  <- data.frame(donor = colnames(inp$mean_lognorm), pred = pr$pred, stringsAsFactors = FALSE)
  P  <- merge(P, inp$meta, by = "donor")
  diag_list[[ct]] <- data.frame(celltype = ct, n_genes = pr$n_genes, n_found = pr$n_found,
                                weight_found_pct = 100 * pr$share_found,
                                labels_used = paste(inp$labels_used, collapse = ", "),
                                stringsAsFactors = FALSE)
  for (set in c("all_donors", "without_flagged")) {
    if (set == "without_flagged" && !length(flagged)) next
    d <- prep(P, set)
    if (nrow(d) < 20) next
    r <- run_models(d)
    if (!is.null(r)) {
      res_list[[length(res_list) + 1]] <- cbind(celltype = ct, set = set, r, stringsAsFactors = FALSE)
    }
    if (set == "all_donors") {
      donor_list[[ct]] <- d[, c("donor", "n_cells", "pred", "gap", "gap_z", "age_num", "age_group",
                                "AD", "tau", "amyloid", "cog_slope")]
      donor_list[[ct]]$celltype <- ct
    }
  }
}
if (!length(res_list)) stop("No cell type finished; see the messages above.", call. = FALSE)
res <- do.call(rbind, res_list)
primary_models <- c("H1_gap_AD_vs_control", "H2_gap_vs_braak",
                    "H3_cognition_vs_gap", "H4_cognition_vs_gap_plus_tau_amyloid")
res$p_bh_primary <- NA_real_
for (k in unique(paste(res$celltype, res$set))) {
  i <- which(paste(res$celltype, res$set) == k & res$model %in% primary_models)
  res$p_bh_primary[i] <- p.adjust(res$p[i], method = "BH")
}
write.csv(res, file.path(OUT_DIR, "other_celltype_results.csv"), row.names = FALSE)
donors_out <- do.call(rbind, donor_list)
write.csv(donors_out, file.path(OUT_DIR, "other_celltype_per_donor.csv"), row.names = FALSE)


# ---- STEP 3: summary (paste this back) ---------------------------------------

cat("\n==== SUMMARY ====\n")
cat("CHECK 0 beta = years of predicted age per",
    if (AGE_CENSORED) "age band (about 5 years)" else "5 years", "in controls (a perfect clock gives about 5)\n")
cat("H1/H2: years of age gap (AD vs control; per Braak stage). H3/H4: cognition slope per SD of gap.\n")
overview <- list()
for (ct in names(diag_list)) {
  dg <- diag_list[[ct]]
  dd <- donor_list[[ct]]
  cat(sprintf("\n[%s] labels: %s\n", ct, dg$labels_used))
  cat(sprintf("  %d of %d clock genes found, carrying %.0f%% of the weight\n",
              dg$n_found, dg$n_genes, dg$weight_found_pct))
  if (is.null(dd)) next
  ctl <- dd[which(dd$AD == CONTROL_LABEL & !is.na(dd$age_num)), ]
  sp  <- suppressWarnings(cor.test(ctl$pred, ctl$age_num, method = "spearman", exact = FALSE))
  cat(sprintf("  %d donors; predicted age median %.1f vs real %.1f\n",
              nrow(dd), median(dd$pred), median(dd$age_num, na.rm = TRUE)))
  cat(sprintf("  controls: Spearman rho = %.3f, p = %.3g (n = %d)\n", sp$estimate, sp$p.value, nrow(ctl)))
  c0 <- res[res$celltype == ct & res$set == "all_donors" &
              res$model == "C0_predicted_age_vs_real_age_controls", ]
  verdict <- NA
  if (nrow(c0)) {
    verdict <- isTRUE(c0$beta > 0 && c0$p < 0.05)
    cat(sprintf("  CHECK 0 adjusted: beta = %.2f [%.2f, %.2f], p = %.3g -> %s\n", c0$beta, c0$ci_low,
                c0$ci_high, c0$p, if (verdict) "TRACKS AGE" else "DOES NOT TRACK AGE"))
  }
  overview[[ct]] <- data.frame(celltype = ct, rho_controls = unname(sp$estimate), p_controls = sp$p.value,
                               tracks_age = verdict, stringsAsFactors = FALSE)
  for (set in c("all_donors", "without_flagged")) {
    r <- res[res$celltype == ct & res$set == set & res$model %in% primary_models, ]
    if (!nrow(r)) next
    r <- r[order(match(r$model, primary_models)), ]
    cat("  ", if (set == "all_donors") "All donors:" else "Without the flagged donors:", "\n", sep = "")
    for (i in seq_len(nrow(r))) {
      cat(sprintf("    %-38s beta = %8.3f [%8.3f, %8.3f]  p = %-9.3g BH = %-8.3g n = %d\n",
                  r$model[i], r$beta[i], r$ci_low[i], r$ci_high[i], r$p[i], r$p_bh_primary[i],
                  as.integer(r$n[i])))
    }
  }
}

ov <- do.call(rbind, overview)
if (file.exists(RESULTS_06)) {
  r6 <- read.csv(RESULTS_06, stringsAsFactors = FALSE)
  a0 <- r6[r6$clock == "bootstrap_5n" & r6$celltype == "ALL" & r6$set == "all_donors" &
             r6$model == "C0_predicted_age_vs_real_age_controls", ]
  if (nrow(a0)) {
    ov <- rbind(data.frame(celltype = "Astrocytes (script 06)", rho_controls = NA, p_controls = NA,
                           tracks_age = isTRUE(a0$beta[1] > 0 && a0$p[1] < 0.05),
                           stringsAsFactors = FALSE), ov)
  }
}
cat("\n==== HOW MANY GLIAL CLOCKS TRACK AGE IN ROSMAP CONTROLS? ====\n")
print(ov, row.names = FALSE)
cat(sprintf("-> %d of %d track age\n", sum(ov$tracks_age, na.rm = TRUE), sum(!is.na(ov$tracks_age))))
cat("(each clock's result only counts if it passed script 07's input check)\n")


# ---- STEP 4: figures ---------------------------------------------------------

if (!is.null(donors_out) && nrow(donors_out)) {
  donors_out$Diagnosis <- factor(ifelse(donors_out$AD == CASE_LABEL, "AD",
                                        ifelse(donors_out$AD == CONTROL_LABEL, "Control", NA)),
                                 levels = c("Control", "AD"))
  f1 <- ggplot(donors_out[!is.na(donors_out$age_num), ], aes(age_num, pred, colour = Diagnosis)) +
    geom_jitter(width = 0.3, height = 0, alpha = 0.6, size = 1) +
    geom_smooth(data = donors_out[which(donors_out$Diagnosis == "Control"), ], method = "lm",
                formula = y ~ x, colour = "black") +
    facet_wrap(~ celltype, scales = "free_y") +
    labs(x = if (AGE_CENSORED) "Age at death (90+ shown at 90)" else "Age at death",
         y = "Predicted age", colour = NULL, subtitle = "Line: control donors") +
    theme_classic(base_size = 13) +
    theme(legend.position = "bottom")
  ggsave(file.path(OUT_DIR, "fig_predicted_vs_real_age.png"), f1, width = 10, height = 4.5, dpi = 300)
  ggsave(file.path(OUT_DIR, "fig_predicted_vs_real_age.pdf"), f1, width = 10, height = 4.5)
}
f2 <- res[res$set == "all_donors" & res$model %in% c("C0_predicted_age_vs_real_age_controls",
                                                     "H2_gap_vs_braak"), ]
if (file.exists(RESULTS_06)) {
  r6 <- read.csv(RESULTS_06, stringsAsFactors = FALSE)
  a2 <- r6[r6$clock == "bootstrap_5n" & r6$celltype == "ALL" & r6$set == "all_donors" &
             r6$model %in% c("C0_predicted_age_vs_real_age_controls", "H2_gap_vs_braak"),
           c("model", "term", "beta", "se", "ci_low", "ci_high", "p", "n")]
  if (nrow(a2)) {
    a2 <- cbind(celltype = "Astrocytes", set = "all_donors", a2, p_bh_primary = NA,
                stringsAsFactors = FALSE)
    f2 <- rbind(a2[, colnames(f2)], f2)
  }
}
if (nrow(f2)) {
  f2$model <- factor(f2$model, levels = c("C0_predicted_age_vs_real_age_controls", "H2_gap_vs_braak"),
                     labels = c("Predicted age per age band\n(controls; ~5 = perfect)",
                                "Age gap per Braak stage\n(all donors)"))
  p2 <- ggplot(f2, aes(x = beta, y = celltype, xmin = ci_low, xmax = ci_high)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange() +
    facet_wrap(~ model, scales = "free_x") +
    labs(x = "Estimate (95% CI)", y = NULL) +
    theme_classic(base_size = 13)
  ggsave(file.path(OUT_DIR, "fig_age_vs_braak_by_celltype.png"), p2, width = 9, height = 4, dpi = 300)
  ggsave(file.path(OUT_DIR, "fig_age_vs_braak_by_celltype.pdf"), p2, width = 9, height = 4)
}
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nDone. Outputs in:", OUT_DIR, "\n")