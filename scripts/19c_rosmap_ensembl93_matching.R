# =============================================================================
# 19c_rosmap_ensembl93_matching.R
# =============================================================================
# Replaces the ID step of script 19b. ROSMAP has 33,538 genes, the exact size
# of 10x's GRCh38-3.0.0 reference (Ensembl 93), but Bioconductor has no
# Ensembl 93 table, so 19b looked up ROSMAP's IDs with Ensembl 98 names. That
# missed the ~2.5% of ROSMAP genes whose names changed between 93 and 98,
# which are exactly the genes that matter here.
#
# This script:
#   1. Downloads the Ensembl 93 gene annotation (GTF, ~45 MB) from Ensembl.
#   2. Rebuilds 10x's GRCh38-3.0.0 gene list from it: the gene types 10x kept,
#      in file order, with duplicate names made unique the way Seurat does.
#      It must reproduce ROSMAP's 33,538 gene names, or the script stops.
#   3. Matches every clock gene (Ensembl 98 names) to ROSMAP by Ensembl ID.
#   4. Reports per clock: weight used by name (as published), weight reachable
#      by ID, genes added, and names that point to a DIFFERENT gene in ROSMAP.
#   5. Rewrites the ID-matched clock files in
#      F:/scentropy/ROSMAP/aging_clock_id_matched/ (originals untouched).
#
# Same decision rule as before, fixed in advance: ROSMAP stands only if ID
# matching changes no clock genes; otherwise ROSMAP is re-run with the
# ID-matched clock files and the pooled estimates are rebuilt.
#
# Needs internet once (the GTF is kept for later). Reads ROSMAP's gene list
# from 19b's output if present, otherwise loads the smallest ROSMAP object.
# HOW TO RUN: click Source. Paste everything from "==== SUMMARY" down.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
for (p in c("AnnotationHub", "ensembldb"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Package ", p, " is missing (it was installed for script 16a).")
suppressPackageStartupMessages({ library(AnnotationHub); library(ensembldb) })
options(width = 160, timeout = 1800)

ROS_DIR   <- "F:/scentropy/ROSMAP"
CLOCK_DIR <- file.path(ROS_DIR, "aging_clock")
NEW_CLOCK_DIR <- file.path(ROS_DIR, "aging_clock_id_matched")
OUT       <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching"
GENES_RDS <- file.path(OUT, "rosmap_gene_list.rds")
GTF_URL   <- "https://ftp.ensembl.org/pub/release-93/gtf/homo_sapiens/Homo_sapiens.GRCh38.93.gtf.gz"
GTF_FILE  <- file.path(OUT, "Homo_sapiens.GRCh38.93.gtf.gz")
CR3_BIOTYPES <- c("protein_coding", "lincRNA", "antisense",
                  "IG_LV_gene", "IG_V_gene", "IG_V_pseudogene", "IG_D_gene", "IG_J_gene",
                  "IG_J_pseudogene", "IG_C_gene", "IG_C_pseudogene",
                  "TR_V_gene", "TR_V_pseudogene", "TR_D_gene", "TR_J_gene",
                  "TR_J_pseudogene", "TR_C_gene")
CLOCKS <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
            Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv",
            Ast_sc = "Supplementary_Data_5b.csv")
CT  <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs",
         Ast_sc = "Astrocytes (single-cell clock, 5b)")
CHROMS <- c(as.character(1:22), "X", "Y", "MT")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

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
unique_map <- function(names, ids) {
  amb <- names(which(table(names) > 1))
  keep <- !names %in% amb & !duplicated(names)
  setNames(ids[keep], names[keep])
}

# ---- ROSMAP gene list ---------------------------------------------------------------
if (exists("G") && is.character(G) && length(G) > 20000 && "GAPDH" %in% G) {
  cat("Using the ROSMAP gene list still in memory from script 19b.\n")
  saveRDS(G, GENES_RDS)
} else if (file.exists(GENES_RDS)) {
  G <- readRDS(GENES_RDS)
} else {
  objs <- list.files(ROS_DIR, pattern = "_5000_with_ROSMAPmeta_updated\\.rds$", full.names = TRUE,
                     ignore.case = TRUE)
  obj_file <- objs[which.min(file.size(objs))]
  cat("Loading", basename(obj_file), "to read its gene list (several minutes)...\n")
  obj <- readRDS(obj_file); G <- rownames(obj[[SeuratObject::DefaultAssay(obj)]]); rm(obj); invisible(gc())
  saveRDS(G, GENES_RDS)
}
cat("ROSMAP genes:", length(G), "\n")

# ---- 1-2. Ensembl 93 / GRCh38-3.0.0 gene list with IDs -------------------------------
if (!file.exists(GTF_FILE)) {
  cat("Downloading the Ensembl 93 gene annotation (~45 MB)...\n")
  download.file(GTF_URL, GTF_FILE, mode = "wb")
}
cat("Reading the Ensembl 93 annotation...\n")
con <- gzfile(GTF_FILE); L <- readLines(con); close(con)
L <- L[!startsWith(L, "#") & grepl("\tgene\t", L, fixed = TRUE)]
attr_of <- function(x, key) {
  has <- grepl(paste0(key, ' "'), x, fixed = TRUE)
  out <- rep(NA_character_, length(x))
  out[has] <- sub(paste0('.*', key, ' "([^"]*)".*'), "\\1", x[has])
  out
}
gid <- attr_of(L, "gene_id"); gname <- attr_of(L, "gene_name"); gbt <- attr_of(L, "gene_biotype")
gname[is.na(gname)] <- gid[is.na(gname)]
keep <- gbt %in% CR3_BIOTYPES
cr3 <- data.frame(id = gid[keep], name = gname[keep], stringsAsFactors = FALSE)
cr3$rowname <- make.unique(cr3$name)
rm(L); invisible(gc(verbose = FALSE))
match_pct <- 100 * mean(G %in% cr3$rowname)
cat(sprintf("Rebuilt GRCh38-3.0.0 gene list: %d genes | ROSMAP names reproduced: %.2f%%\n",
            nrow(cr3), match_pct))
if (match_pct < 99.9) stop("The rebuilt Ensembl 93 gene list does not reproduce ROSMAP's gene names ",
                           "(", round(match_pct, 2), "%). Paste this to Claude.")
ros_name2id <- setNames(cr3$id, cr3$rowname)[G[G %in% cr3$rowname]]
ros_id2name <- setNames(names(ros_name2id), unname(ros_name2id))
ros_id2name <- ros_id2name[!duplicated(names(ros_id2name))]

# Clock names are Ensembl 98 (script 16a found 99.9% of them there)
ah <- AnnotationHub(ask = FALSE); q <- query(ah, c("EnsDb", "Homo sapiens"))
hit98 <- q[q$title == "Ensembl 98 EnsDb for Homo sapiens"]
g98 <- ensembldb::genes(hit98[[1]], filter = SeqNameFilter(CHROMS),
                        columns = c("gene_id", "gene_name"), return.type = "data.frame")
g98 <- g98[!is.na(g98$gene_name) & g98$gene_name != "", ]
clock_name2id <- unique_map(g98$gene_name, g98$gene_id)

# ---- 3-5. Match, report, write ID-matched clock files ----------------------------------
summ <- list(); detail <- list(); any_change <- FALSE
dir.create(NEW_CLOCK_DIR, recursive = TRUE, showWarnings = FALSE)
for (ct in names(CLOCKS)) {
  path <- find_clock(CLOCKS[[ct]])
  if (is.na(path)) { cat("  (", CLOCKS[[ct]], "not found, skipped)\n"); next }
  B <- read_clock(path); g <- rownames(B); w <- rowMeans(abs(B))
  used <- g %in% G                                          # as published: name present in ROSMAP
  cid  <- unname(clock_name2id[g])
  tgt  <- unname(ros_id2name[cid])                           # ROSMAP gene with the same Ensembl ID
  tgt[is.na(cid)] <- ifelse(used[is.na(cid)], g[is.na(cid)], NA)
  ros_id_of_name <- unname(ros_name2id[g])
  keep_name <- is.na(tgt) & used & is.na(ros_id_of_name)   # ROSMAP name not in rebuilt list: keep name match
  tgt[keep_name] <- g[keep_name]
  other   <- used & !is.na(cid) & !is.na(ros_id_of_name) & ros_id_of_name != cid
  gained  <- !used & !is.na(tgt)
  dropped <- used & is.na(tgt)                              # ROSMAP used a different gene; true gene absent
  changed <- gained | other | dropped | (used & !is.na(tgt) & tgt != g)
  if (any(changed)) any_change <- TRUE
  summ[[ct]] <- data.frame(
    clock = CT[[ct]], clock_genes = length(g),
    used_by_name = sum(used), weight_by_name_pct = round(100 * sum(w[used]) / sum(w), 2),
    reachable_by_id = sum(!is.na(tgt)), weight_by_id_pct = round(100 * sum(w[!is.na(tgt)]) / sum(w), 2),
    genes_added = sum(gained), weight_added_pct = round(100 * sum(w[gained]) / sum(w), 2),
    name_is_other_gene = sum(other),
    weight_other_gene_pct = round(100 * sum(w[other]) / sum(w), 2),
    of_which_no_counterpart = sum(dropped), kept_by_name_no_id = sum(keep_name),
    stringsAsFactors = FALSE)
  detail[[ct]] <- data.frame(clock = CT[[ct]], clock_gene = g, ensembl_id = cid,
                             rosmap_gene = tgt, mean_abs_weight = w, used_by_name = used,
                             added_by_id = gained, name_is_other_gene = other,
                             dropped = dropped, stringsAsFactors = FALSE)[changed, ]
  new_name <- ifelse(!is.na(tgt), tgt, paste0("NOT_IN_ROSMAP:", g))
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  feat <- trimws(as.character(d[[1]])); k <- match(feat, g)
  d[[1]][!is.na(k)] <- new_name[k[!is.na(k)]]
  write.csv(d, file.path(NEW_CLOCK_DIR, CLOCKS[[ct]]), row.names = FALSE)
}
summ_tab <- do.call(rbind, summ); det_tab <- do.call(rbind, detail)
write.csv(summ_tab, file.path(OUT, "19c_rosmap_gene_matching_summary.csv"), row.names = FALSE)
write.csv(det_tab, file.path(OUT, "19c_rosmap_genes_that_change.csv"), row.names = FALSE)
writeLines(c(paste("Written:", format(Sys.time())),
             "ROSMAP gene IDs: Ensembl 93 GTF, rebuilt as 10x GRCh38-3.0.0 (script 19c).",
             "Clock gene names: Ensembl 98. Genes absent from ROSMAP renamed NOT_IN_ROSMAP:<name>."),
           file.path(NEW_CLOCK_DIR, "README.txt"))

# ---- Summary ------------------------------------------------------------------------------
cat("\n==== SUMMARY ====\n")
cat(sprintf("ROSMAP genes: %d | rebuilt GRCh38-3.0.0 list: %d | names reproduced: %.2f%%\n\n",
            length(G), nrow(cr3), match_pct))
print(summ_tab, row.names = FALSE)
if (nrow(det_tab)) {
  cat("\nLargest-weight clock genes that ID matching changes:\n")
  print(head(det_tab[order(-det_tab$mean_abs_weight), ], 15), row.names = FALSE)
}
cat("\nDECISION:", if (!any_change) "ID matching changes no clock genes in ROSMAP. ROSMAP results stand."
    else paste0("ID matching changes clock genes in ROSMAP -> re-run ROSMAP with the ID-matched clock ",
                "files in ", NEW_CLOCK_DIR, " and rebuild the pooled estimates."), "\n")
cat("Saved to:", OUT, "\n")
