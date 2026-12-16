# =============================================================================
# 19b_rosmap_full_gene_list.R
# =============================================================================
# Replaces the gene-list step of script 19, which could not see ROSMAP's full
# gene list: the saved clock inputs only hold the genes matched by name, and
# the 10x count file it found belongs to a later reprocessing (only 75.5% of
# ROSMAP's genes are in it).
#
# This script:
#   1. Loads the SMALLEST ROSMAP object (*_5000_with_ROSMAPmeta_updated.rds)
#      only to read its full gene list, plus Ensembl IDs if the object stores
#      them. Checks that every gene in the saved clock inputs is in that list.
#   2. Gets ROSMAP gene IDs: from the object if stored, otherwise from the
#      Ensembl release whose names match ROSMAP's gene list best.
#   3. Matches every clock gene to ROSMAP by Ensembl ID (clock names are
#      Ensembl 98, as found in script 16a).
#   4. Reports, per clock: weight used by name (as published) vs weight
#      reachable by ID, genes ID matching adds, and names that point to a
#      different gene in ROSMAP.
#   5. If ID matching changes anything, writes ID-matched copies of the clock
#      files to F:/scentropy/ROSMAP/aging_clock_id_matched/ (originals are
#      untouched), ready for a ROSMAP re-run.
#
# Same decision rule as script 19, fixed before running: ROSMAP stands only if
# ID matching changes no clock genes; otherwise ROSMAP is re-run with the
# ID-matched clock files and the pooled estimates are rebuilt.
#
# Loading one object takes several minutes and a lot of memory: close other
# large R sessions first.
# HOW TO RUN: click Source. Paste everything from "==== SUMMARY" down.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
for (p in c("AnnotationHub", "ensembldb"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Package ", p, " is missing (it was installed for script 16a).")
suppressPackageStartupMessages({ library(AnnotationHub); library(ensembldb) })
options(width = 160)

ROS_DIR   <- "F:/scentropy/ROSMAP"
AC_DIR    <- file.path(ROS_DIR, "outputs", "aging_clock")
OTHER     <- file.path(AC_DIR, "other_celltypes")
CACHE     <- c(Ast = file.path(AC_DIR, "clock_input_mean_lognorm.rds"),
               Mic = file.path(OTHER, "inputs", "Microglia_clock_input.rds"),
               Oli = file.path(OTHER, "inputs", "Oligodendrocytes_clock_input.rds"),
               Opc = file.path(OTHER, "inputs", "OPCs_clock_input.rds"))
CLOCK_DIR <- file.path(ROS_DIR, "aging_clock")
NEW_CLOCK_DIR <- file.path(ROS_DIR, "aging_clock_id_matched")
CLOCKS <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
            Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv",
            Ast_sc = "Supplementary_Data_5b.csv")
CT  <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs",
         Ast_sc = "Astrocytes (single-cell clock, 5b)")
CLOCK_RELEASE <- 98
RELEASES <- c(98, 93, 104, 100, 110)
CHROMS   <- c(as.character(1:22), "X", "Y", "MT")
OUT <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (f in CACHE) if (!file.exists(f)) stop("Missing: ", f)

find_clock <- function(fname) {
  hits <- list.files(CLOCK_DIR, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("__MACOSX", hits)]
  if (length(hits)) hits[1] else NA_character_
}
read_clock <- function(path) {                      # same reader as ROSMAP scripts 06/09/13
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  fold_cols <- grep("fold", colnames(d), ignore.case = TRUE)
  if (!length(fold_cols)) fold_cols <- seq(2, ncol(d))
  B <- vapply(d[fold_cols], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d)))
  B <- matrix(B, nrow = nrow(d))
  int_row <- grep("intercept", feat, ignore.case = TRUE)
  B <- B[-int_row, , drop = FALSE]; rownames(B) <- feat[-int_row]
  B[is.na(B)] <- 0
  if (anyDuplicated(rownames(B))) B <- rowsum(B, rownames(B))
  B[rowSums(B != 0) > 0, , drop = FALSE]
}
get_rows <- function(x) {                            # gene names in a saved clock input
  mats <- if (is.matrix(x) || inherits(x, "Matrix")) list(x)
          else Filter(function(e) is.matrix(e) || inherits(e, "Matrix"), x)
  m <- mats[[which.max(vapply(mats, length, numeric(1)))]]
  if (nrow(m) < ncol(m) && ncol(m) > 1000) colnames(m) else rownames(m)
}
ens_table <- function(v) {
  hit <- q[q$title == sprintf("Ensembl %d EnsDb for Homo sapiens", v)]
  if (!length(hit)) return(NULL)
  g <- ensembldb::genes(hit[[1]], filter = SeqNameFilter(CHROMS),
                        columns = c("gene_id", "gene_name"), return.type = "data.frame")
  g[!is.na(g$gene_name) & g$gene_name != "", c("gene_id", "gene_name")]
}
unique_map <- function(names, ids) {                 # name -> ID, names with one ID only
  amb <- names(which(table(names) > 1))
  keep <- !names %in% amb & !duplicated(names)
  setNames(ids[keep], names[keep])
}

# ---- 1. ROSMAP's full gene list -------------------------------------------------------
objs <- list.files(ROS_DIR, pattern = "_5000_with_ROSMAPmeta_updated\\.rds$",
                   full.names = TRUE, ignore.case = TRUE)
if (!length(objs)) stop("No *_5000_with_ROSMAPmeta_updated.rds files in ", ROS_DIR)
obj_file <- objs[which.min(file.size(objs))]
cat(sprintf("Loading %s (%.1f GB) to read its gene list...\n", basename(obj_file),
            file.size(obj_file) / 1e9))
obj <- readRDS(obj_file)
assay <- SeuratObject::DefaultAssay(obj)
G <- rownames(obj[[assay]])
feat <- tryCatch(obj[[assay]][[]], error = function(e) NULL)
if (is.null(feat) || !ncol(feat)) feat <- tryCatch(obj[[assay]]@meta.features, error = function(e) NULL)
obj_ids <- NULL
if (!is.null(feat) && ncol(feat)) for (cc in names(feat)) {
  v <- as.character(feat[[cc]])
  if (mean(grepl("^ENSG[0-9]{11}", v)) > 0.9) { obj_ids <- setNames(sub("\\.[0-9]+$", "", v), rownames(feat)); break }
}
rm(obj, feat); invisible(gc(verbose = FALSE))
cat("ROSMAP genes:", length(G), "| Ensembl IDs stored in the object:", !is.null(obj_ids), "\n")

cache_genes <- unique(unlist(lapply(CACHE, function(f) get_rows(readRDS(f)))))
in_G <- mean(cache_genes %in% G)
cat(sprintf("Saved clock-input genes present in this gene list: %.2f%%\n", 100 * in_G))
if (in_G < 0.99) stop("The gene list in ", basename(obj_file), " does not match the saved clock inputs ",
                      "(", round(100 * in_G, 1), "%). Paste this to Claude.")

# ---- 2. ROSMAP gene IDs ----------------------------------------------------------------
ah <- AnnotationHub(ask = FALSE); q <- query(ah, c("EnsDb", "Homo sapiens"))
clock_tab <- ens_table(CLOCK_RELEASE)
if (!is.null(obj_ids)) {
  ros_name2id <- obj_ids[!is.na(obj_ids)]
  id_source <- "Ensembl IDs stored in the ROSMAP object"
} else {
  best <- NULL
  for (v in RELEASES) {
    g <- if (v == CLOCK_RELEASE) clock_tab else ens_table(v)
    if (is.null(g)) next
    cov <- mean(G %in% g$gene_name)
    cat(sprintf("  Ensembl %d: %.1f%% of ROSMAP gene names found\n", v, 100 * cov))
    if (is.null(best) || cov > best$cov) best <- list(v = v, g = g, cov = cov)
    if (cov >= 0.995) break
  }
  ros_name2id <- unique_map(best$g$gene_name, best$g$gene_id)
  ros_name2id <- ros_name2id[names(ros_name2id) %in% G]
  id_source <- sprintf("Ensembl %d gene names (%.1f%% of ROSMAP genes)", best$v, 100 * best$cov)
}
ros_id2name <- setNames(names(ros_name2id), unname(ros_name2id))
ros_id2name <- ros_id2name[!duplicated(names(ros_id2name))]
clock_name2id <- unique_map(clock_tab$gene_name, clock_tab$gene_id)

# ---- 3-5. Match, report, write ID-matched clock files -----------------------------------
summ <- list(); detail <- list(); any_change <- FALSE
dir.create(NEW_CLOCK_DIR, recursive = TRUE, showWarnings = FALSE)
for (ct in names(CLOCKS)) {
  path <- find_clock(CLOCKS[[ct]])
  if (is.na(path)) { cat("  (", CLOCKS[[ct]], "not found, skipped)\n"); next }
  B <- read_clock(path); g <- rownames(B); w <- rowMeans(abs(B))
  used <- g %in% G                                         # as in ROSMAP: name present
  cid  <- unname(clock_name2id[g])
  tgt  <- unname(ros_id2name[cid])                          # ROSMAP gene with the same ID
  tgt[is.na(cid)] <- ifelse(used[is.na(cid)], g[is.na(cid)], NA)
  ros_id_of_name <- unname(ros_name2id[g])
  keep_name <- is.na(tgt) & used & is.na(ros_id_of_name)   # ROSMAP name has no known ID: keep the name match
  tgt[keep_name] <- g[keep_name]
  other  <- used & !is.na(cid) & !is.na(ros_id_of_name) & ros_id_of_name != cid
  gained <- !used & !is.na(tgt)
  new_name <- ifelse(!is.na(tgt), tgt, paste0("NOT_IN_ROSMAP:", g))
  changed <- gained | other | (used & !is.na(tgt) & tgt != g)
  if (any(changed)) any_change <- TRUE
  summ[[ct]] <- data.frame(
    clock = CT[[ct]], clock_genes = length(g),
    used_by_name = sum(used), weight_by_name_pct = round(100 * sum(w[used]) / sum(w), 2),
    reachable_by_id = sum(!is.na(tgt)), weight_by_id_pct = round(100 * sum(w[!is.na(tgt)]) / sum(w), 2),
    genes_added = sum(gained), weight_added_pct = round(100 * sum(w[gained]) / sum(w), 2),
    name_is_other_gene = sum(other), stringsAsFactors = FALSE)
  detail[[ct]] <- data.frame(clock = CT[[ct]], clock_gene = g, ensembl_id = cid,
                             rosmap_gene = tgt, mean_abs_weight = w, used_by_name = used,
                             added_by_id = gained, name_is_other_gene = other,
                             stringsAsFactors = FALSE)[changed, ]
  # ID-matched copy of the clock file (gene names replaced by ROSMAP's names)
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]]))
  k <- match(feat, g)
  d[[1]][!is.na(k)] <- new_name[k[!is.na(k)]]
  write.csv(d, file.path(NEW_CLOCK_DIR, CLOCKS[[ct]]), row.names = FALSE)
}
summ_tab <- do.call(rbind, summ); det_tab <- do.call(rbind, detail)
write.csv(summ_tab, file.path(OUT, "19b_rosmap_gene_matching_summary.csv"), row.names = FALSE)
write.csv(det_tab, file.path(OUT, "19b_rosmap_genes_that_change.csv"), row.names = FALSE)
writeLines(c(paste("Written:", format(Sys.time())), paste("Gene list from:", obj_file),
             paste("ROSMAP gene IDs from:", id_source),
             "Clock gene names: Ensembl 98. Genes not in ROSMAP renamed NOT_IN_ROSMAP:<name> so they are skipped."),
           file.path(NEW_CLOCK_DIR, "README.txt"))

# ---- Summary -----------------------------------------------------------------------------
cat("\n==== SUMMARY ====\n")
cat("Gene list from:", basename(obj_file), "|", length(G), "genes\n")
cat("ROSMAP gene IDs from:", id_source, "\n\n")
print(summ_tab, row.names = FALSE)
if (nrow(det_tab)) {
  cat("\nLargest-weight clock genes that ID matching changes:\n")
  print(head(det_tab[order(-det_tab$mean_abs_weight), ], 12), row.names = FALSE)
}
cat("\nDECISION:", if (!any_change) "ID matching changes no clock genes in ROSMAP. ROSMAP results stand."
    else paste0("ID matching changes clock genes in ROSMAP -> re-run ROSMAP with the ID-matched clock files in ",
                NEW_CLOCK_DIR, " and rebuild the pooled estimates."), "\n")
cat("Saved to:", OUT, "\n")
