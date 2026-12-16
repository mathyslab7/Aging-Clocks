# =============================================================================
# 19_rosmap_gene_matching_audit.R
# =============================================================================
# Audit item: apply the Ensembl-ID gene matching used
# for SEA-AD (script 16a) to ROSMAP as well.
#
# ROSMAP scripts 06/09 matched clock genes to ROSMAP genes by NAME. This script:
#   1. Reads ROSMAP's gene list from the saved clock inputs of scripts 06/09
#      (or, if those inputs only kept the matched genes, from a ROSMAP 10x
#      count file on the lab drive).
#   2. Gets Ensembl IDs for ROSMAP's genes (straight from the 10x file if
#      available, otherwise from the Ensembl release that matches ROSMAP's
#      gene names best).
#   3. Matches every clock gene to ROSMAP by Ensembl ID, as in SEA-AD.
#   4. Per clock: genes and clock weight found by name (as used) vs by ID;
#      genes ID matching adds; names that point to a DIFFERENT gene in ROSMAP;
#      and, where the saved inputs allow, the correlation between ROSMAP
#      predictions by name and by ID. It also re-creates the published
#      name-based predictions to confirm it is reading the right inputs.
#
# DECISION RULE (fixed before running): the ROSMAP results stand unchanged if,
# for every clock, ID matching changes no genes or the ID-based predictions
# correlate r >= 0.999 with the name-based ones. Otherwise ROSMAP is re-run
# with ID matching and the pooled estimates are rebuilt.
#
# Reads only saved files; changes nothing. A few minutes.
# HOW TO RUN: click Source. Paste everything from "==== SUMMARY" down.
# =============================================================================

suppressPackageStartupMessages(library(Matrix))
for (p in c("AnnotationHub", "ensembldb", "hdf5r"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Package ", p, " is missing (it was installed for script 16a).")
suppressPackageStartupMessages({ library(AnnotationHub); library(ensembldb) })
options(width = 160)

AC_DIR <- "F:/scentropy/ROSMAP/outputs/aging_clock"
OTHER  <- file.path(AC_DIR, "other_celltypes")
CACHE  <- c(Ast = file.path(AC_DIR, "clock_input_mean_lognorm.rds"),
            Mic = file.path(OTHER, "inputs", "Microglia_clock_input.rds"),
            Oli = file.path(OTHER, "inputs", "Oligodendrocytes_clock_input.rds"),
            Opc = file.path(OTHER, "inputs", "OPCs_clock_input.rds"))
PRED   <- c(Ast = file.path(AC_DIR, "aging_clock_per_donor.csv"),
            Mic = file.path(OTHER, "other_celltype_per_donor.csv"),
            Oli = file.path(OTHER, "other_celltype_per_donor.csv"),
            Opc = file.path(OTHER, "other_celltype_per_donor.csv"))
CLOCK_DIR <- "F:/scentropy/ROSMAP/aging_clock"
CLOCKS <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
            Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
CT     <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
MAP16A <- "F:/SEA_AD_Aging_Clock/outputs/16a_clock_gene_map/16a_clock_gene_map.csv"
ROSMAP_COUNTS <- "N:/TraceND/Integrated_analysis/Mathys_2024/Data/count"
RELEASES <- c(98, 93, 104, 100, 110)
CHROMS   <- c(as.character(1:22), "X", "Y", "MT")
R_KEEP   <- 0.999
OUT <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in c(CACHE, MAP16A)) if (!file.exists(f)) stop("Missing: ", f)

normk <- function(x) gsub("[^a-z0-9]", "", tolower(trimws(as.character(x))))

# Same clock reader as the ROSMAP scripts (06/09/13)
read_clock <- function(fname) {
  hits <- list.files(CLOCK_DIR, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (!length(hits)) stop(fname, " not found under ", CLOCK_DIR)
  d <- read.csv(hits[1], check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  fold_cols <- grep("fold", colnames(d), ignore.case = TRUE)
  if (!length(fold_cols)) fold_cols <- seq(2, ncol(d))
  B <- vapply(d[fold_cols], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d)))
  B <- matrix(B, nrow = nrow(d))
  int_row <- grep("intercept", feat, ignore.case = TRUE)
  intercepts <- B[int_row, ]; B <- B[-int_row, , drop = FALSE]; rownames(B) <- feat[-int_row]
  B[is.na(B)] <- 0
  if (anyDuplicated(rownames(B))) B <- rowsum(B, rownames(B))
  list(intercepts = intercepts, B = B[rowSums(B != 0) > 0, , drop = FALSE])
}
# Find the genes x donors matrix inside a saved clock input
get_M <- function(x, genes) {
  mats <- if (is.matrix(x) || inherits(x, "Matrix")) list(x)
          else if (is.list(x)) Filter(function(e) is.matrix(e) || inherits(e, "Matrix"), x) else list()
  if (!length(mats)) { str(x, max.level = 1); stop("No matrix found in the saved clock input (structure above).") }
  sc <- vapply(mats, function(m) max(sum(rownames(m) %in% genes), sum(colnames(m) %in% genes)), numeric(1))
  m <- mats[[which.max(sc)]]
  if (sum(colnames(m) %in% genes) > sum(rownames(m) %in% genes)) m <- t(m)
  m
}
pred_from <- function(cl, M, gmap) {          # gmap: clock gene -> ROSMAP row (NA = absent)
  ok <- !is.na(gmap) & gmap %in% rownames(M)
  pf <- as.matrix(crossprod(M[gmap[ok], , drop = FALSE], cl$B[names(gmap)[ok], , drop = FALSE]))
  rowMeans(sweep(pf, 2, cl$intercepts, "+"))
}

# ---- 1. Clocks and saved ROSMAP inputs ---------------------------------------------
clocks <- lapply(CLOCKS, read_clock)
all_clock_genes <- unique(unlist(lapply(clocks, function(k) rownames(k$B))))
Ms <- list()
for (ct in names(CACHE)) {
  cat("Reading saved ROSMAP clock input:", CT[[ct]], "\n")
  Ms[[ct]] <- get_M(readRDS(CACHE[[ct]]), all_clock_genes)
}
cache_rows <- vapply(Ms, nrow, numeric(1))
cat("Genes in the saved inputs:", paste(CT, cache_rows, collapse = " | "), "\n")
full_cache <- all(cache_rows >= 10000)

# ---- 2. ROSMAP gene list and Ensembl IDs -----------------------------------------
ros10x <- NULL
if (dir.exists(ROSMAP_COUNTS)) {
  for (sd in head(list.dirs(ROSMAP_COUNTS, recursive = FALSE), 30)) {
    f <- file.path(sd, "outs", "filtered_feature_bc_matrix.h5")
    if (!file.exists(f)) next
    h <- hdf5r::H5File$new(f, mode = "r")
    ids <- h[["matrix/features/id"]][]; nms <- h[["matrix/features/name"]][]
    typ <- h[["matrix/features/feature_type"]][]; h$close_all()
    ge <- typ == "Gene Expression"
    ros10x <- data.frame(name = make.unique(nms)[ge], id = sub("\\.[0-9]+$", "", ids[ge]),
                         stringsAsFactors = FALSE)
    cat("ROSMAP 10x count file used for gene IDs:", f, "\n")
    break
  }
}
ros_genes <- if (full_cache) unique(unlist(lapply(Ms, rownames))) else if (!is.null(ros10x)) ros10x$name else NULL
if (is.null(ros_genes)) stop("The saved ROSMAP inputs only contain matched genes, and no ROSMAP 10x ",
                             "count file was found at ", ROSMAP_COUNTS, ". Paste this to Claude.")
id_source <- NULL
if (!is.null(ros10x)) {
  cache_genes <- unique(unlist(lapply(Ms, rownames)))
  agree <- mean(cache_genes %in% ros10x$name)
  cat(sprintf("Saved-input genes found in the 10x file: %.1f%%\n", 100 * agree))
  if (agree >= 0.99) { name2id <- setNames(ros10x$id, ros10x$name); id_source <- "ROSMAP 10x count file" }
}
if (is.null(id_source)) {
  ah <- AnnotationHub(ask = FALSE); q <- query(ah, c("EnsDb", "Homo sapiens")); best <- NULL
  for (v in RELEASES) {
    hit <- q[q$title == sprintf("Ensembl %d EnsDb for Homo sapiens", v)]
    if (!length(hit)) next
    g <- ensembldb::genes(hit[[1]], filter = SeqNameFilter(CHROMS),
                          columns = c("gene_id", "gene_name"), return.type = "data.frame")
    g <- g[!is.na(g$gene_name) & g$gene_name != "", ]
    cov <- mean(ros_genes %in% g$gene_name)
    cat(sprintf("  Ensembl %d: %.1f%% of ROSMAP gene names found\n", v, 100 * cov))
    if (is.null(best) || cov > best$cov) best <- list(v = v, g = g, cov = cov)
    if (cov >= 0.995) break
  }
  amb <- names(which(table(best$g$gene_name) > 1))
  gg <- best$g[!best$g$gene_name %in% amb & !duplicated(best$g$gene_name), ]
  name2id <- setNames(gg$gene_id, gg$gene_name)
  id_source <- sprintf("Ensembl %d gene names (%.1f%% of ROSMAP genes)", best$v, 100 * best$cov)
}
id2name <- setNames(names(name2id), unname(name2id))
id2name <- id2name[!duplicated(names(id2name))]

# ---- 3. Match each clock by name and by ID ---------------------------------------
cmap <- read.csv(MAP16A, stringsAsFactors = FALSE)            # clock gene -> Ensembl ID
clock_id <- setNames(cmap$ensembl_id, cmap$clock_gene)
summ <- list(); detail <- list()
for (ct in names(clocks)) {
  cl <- clocks[[ct]]; g <- rownames(cl$B); w <- rowMeans(abs(cl$B))
  M <- Ms[[ct]]
  ros_full <- if (full_cache) rownames(M) else ros_genes        # all ROSMAP genes for this cell type
  # As used in ROSMAP (scripts 06/09): a clock gene counts if its NAME is in the input matrix
  by_name <- setNames(ifelse(g %in% rownames(M), g, NA_character_), g)
  # By Ensembl ID: clock gene -> Ensembl ID (release 98, from 16a) -> ROSMAP gene with that ID
  cid <- unname(clock_id[g])
  by_id <- setNames(unname(id2name[cid]), g)
  by_id[!is.na(by_id) & !by_id %in% ros_full] <- NA
  no_id <- is.na(cid)
  by_id[no_id] <- by_name[no_id]                               # no ID in reference: keep name match
  ros_id_of_name <- unname(name2id[by_name])
  wrong  <- !is.na(by_name) & !is.na(cid) & !is.na(ros_id_of_name) & ros_id_of_name != cid
  gained <- is.na(by_name) & !is.na(by_id)
  lost   <- !is.na(by_name) & is.na(by_id)
  changed <- gained | lost | wrong | (!is.na(by_name) & !is.na(by_id) & by_name != by_id)
  can_predict <- all(by_id[changed & !is.na(by_id)] %in% rownames(M))
  p_name <- pred_from(cl, M, by_name)
  p_id   <- if (can_predict) pred_from(cl, M, by_id) else NULL
  r_id <- if (!any(changed)) 1 else if (!is.null(p_id)) cor(p_name, p_id) else NA
  saved <- tryCatch(read.csv(PRED[[ct]], stringsAsFactors = FALSE), error = function(e) NULL)
  r_saved <- NA
  if (!is.null(saved) && all(c("celltype", "donor", "pred") %in% names(saved))) {
    s <- if (ct == "Ast") saved[saved$celltype %in% "ALL" & grepl("5n", saved$clock), ]
         else saved[saved$celltype %in% CT[[ct]], ]
    s <- s[!duplicated(s$donor), ]
    k <- match(normk(names(p_name)), normk(s$donor))
    if (sum(!is.na(k)) > 10) r_saved <- cor(p_name[!is.na(k)], s$pred[k[!is.na(k)]])
  }
  summ[[ct]] <- data.frame(
    clock = CT[[ct]], clock_genes = length(g),
    found_by_name = sum(!is.na(by_name)),
    weight_by_name_pct = round(100 * sum(w[!is.na(by_name)]) / sum(w), 2),
    found_by_id = sum(!is.na(by_id)),
    weight_by_id_pct = round(100 * sum(w[!is.na(by_id)]) / sum(w), 2),
    gained_by_id = sum(gained), name_is_other_gene = sum(wrong), lost_by_id = sum(lost),
    r_name_vs_id = round(r_id, 5), r_name_vs_published = round(r_saved, 5),
    decision = ifelse(!is.na(r_id) && r_id >= R_KEEP, "ROSMAP stands",
               ifelse(is.na(r_id), "re-run needed (saved inputs lack the added genes)",
                      "re-run with ID matching")),
    stringsAsFactors = FALSE)
  detail[[ct]] <- data.frame(clock = CT[[ct]], clock_gene = g, clock_id = cid,
                             rosmap_by_name = unname(by_name), rosmap_by_id = unname(by_id),
                             mean_abs_weight = w, gained = gained, name_is_other_gene = wrong,
                             lost = lost, stringsAsFactors = FALSE)[changed, ]
}
summ_tab <- do.call(rbind, summ); det_tab <- do.call(rbind, detail)
write.csv(summ_tab, file.path(OUT, "19_rosmap_gene_matching_summary.csv"), row.names = FALSE)
write.csv(det_tab, file.path(OUT, "19_rosmap_genes_that_change.csv"), row.names = FALSE)

# ---- Summary -----------------------------------------------------------------------
cat("\n==== SUMMARY ====\n")
cat("ROSMAP gene IDs from:", id_source, "\n")
cat("Saved inputs hold all genes:", full_cache, "\n\n")
print(summ_tab, row.names = FALSE)
cat("\nr_name_vs_published should be ~1: it confirms the saved inputs reproduce the published ROSMAP predictions.\n")
cat(sprintf("Decision rule: ROSMAP stands if r_name_vs_id >= %.3f for every clock.\n", R_KEEP))
if (nrow(det_tab)) {
  cat("\nLargest-weight genes that change under ID matching:\n")
  print(head(det_tab[order(-det_tab$mean_abs_weight), ], 12), row.names = FALSE)
}
cat("\nOVERALL:", if (all(summ_tab$decision == "ROSMAP stands")) "ROSMAP results stand under ID matching."
    else "At least one clock needs a ROSMAP re-run with ID matching.", "\n")
cat("Saved to:", OUT, "\n")
