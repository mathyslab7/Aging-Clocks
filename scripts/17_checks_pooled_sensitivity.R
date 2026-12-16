# =============================================================================
# 17_checks_pooled_sensitivity.R
# =============================================================================
# SEA-AD replication, step 4. About 10-20 minutes.
#
#   A. Training-donor check (plan section 3 and the 6 Nov deviation): on the
#      clock authors' own training donors, compare predictions using all clock
#      genes with predictions after zeroing the genes absent from SEA-AD.
#      A clock passes if r >= 0.95. This decides the oligodendrocyte clock,
#      which failed the 2% screen (4.1% of its weight missing).
#   B. Re-runs script 16, so oligodendrocytes are tested if they pass A.
#   C. T9: pooled ROSMAP + SEA-AD estimates (age tracking, pathologic AD,
#      Braak), fixed-effect inverse-variance, with I-squared.
#   D. Sensitivity analyses (plan section 6): + RIN and pH; without library
#      NW_TX0135-9; without donors with neocortical Lewy body disease or
#      LATE-NC stage 2-3.
#   E. T8 between-cohort comparison of astrocyte gene contributions, with
#      genes matched through Ensembl IDs (fixes renamed genes like MIR9-1HG).
#
# It finds the UPDATED script 16 (the one that mentions GATE_OVERRIDE) on its
# own, in F:/SEA_AD_Aging_Clock or your Downloads / Documents / Desktop.
#
# HOW TO RUN: click Source. Paste everything from "==== A." down.
# =============================================================================

suppressPackageStartupMessages(library(Matrix))
options(width = 160)

SEA_DIR     <- "F:/SEA_AD_Aging_Clock/outputs"
OUT17       <- file.path(SEA_DIR, "17_checks_pooled_sensitivity")
TRAIN_FILE  <- "F:/scentropy/ROSMAP/aging_clock/training_data_so_final.rds"
TRAIN_META  <- "F:/scentropy/ROSMAP/aging_clock/training_cohort_metadata.csv"
CLOCK_DIR17 <- "F:/scentropy/ROSMAP/aging_clock"
MAP_CSV17   <- file.path(SEA_DIR, "16a_clock_gene_map", "16a_clock_gene_map.csv")
ROS_DIR     <- "F:/scentropy/ROSMAP/outputs/aging_clock_id_matched"   # ROSMAP re-run with ID-matched clocks (9 Nov)
ROS_19C     <- "F:/SEA_AD_Aging_Clock/outputs/19_rosmap_gene_matching/19c_rosmap_genes_that_change.csv"
ROS_T8_CSV  <- file.path(ROS_DIR, "gene_breakdown", "clock_gene_contributions.csv")
INDIV_CSV   <- "F:/SEA_AD_Aging_Clock/data/metadata/SEA-AD_individual_metadata.csv"
LIB15B      <- file.path(SEA_DIR, "15b_donor_profiles_relabeled", "per_library")
EXCL_LIB    <- "NW_TX0135-9"
GATE_R_MIN  <- 0.95
WORKING_CLOCK_RHO <- c(0.24, 0.57)  # expected age tracking for a working clock (ROSMAP script 07)
dir.create(OUT17, recursive = TRUE, showWarnings = FALSE)
for (f in c(TRAIN_FILE, TRAIN_META, MAP_CSV17, INDIV_CSV)) if (!file.exists(f)) stop("Missing: ", f)

# ---- Find the updated script 16 ----------------------------------------------------
places <- c("F:/SEA_AD_Aging_Clock",
            file.path(Sys.getenv("USERPROFILE"), c("Downloads", "Documents", "Desktop")), getwd())
places <- unique(places[dir.exists(places)])
cand16 <- unique(unlist(lapply(places, function(p)
  list.files(p, pattern = "^16_seaad_apply_clocks.*\\.R$", recursive = TRUE, full.names = TRUE))))
cand16 <- cand16[vapply(cand16, function(f) any(grepl("GATE_OVERRIDE", readLines(f, warn = FALSE))),
                        logical(1))]
if (!length(cand16)) stop("Couldn't find the UPDATED 16_seaad_apply_clocks.R (it mentions ",
                          "GATE_OVERRIDE). Download it again from Claude and save it in ",
                          "F:/SEA_AD_Aging_Clock, then run this again.")
SCRIPT_16 <- cand16[which.max(file.mtime(cand16))]

CL17 <- c(Ast = "Supplementary_Data_5n.csv", Mic = "Supplementary_Data_5o.csv",
          Oli = "Supplementary_Data_5m.csv", Opc = "Supplementary_Data_5p.csv")
CT17 <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs")
PATS <- c(Ast = "astro|^ast", Mic = "microglia|^mic", Oli = "oligo|^oli",
          Opc = "opc|precursor|polydendro")
normk <- function(x) tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))
read_clock17 <- function(fname) {
  hits <- list.files(CLOCK_DIR17, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  if (!length(hits)) stop("Clock file ", fname, " not found")
  d <- read.csv(hits[1], check.names = FALSE, stringsAsFactors = FALSE)
  num <- vapply(d, is.numeric, logical(1))
  nm <- trimws(as.character(d[[which(!num)[1]]])); W <- as.matrix(d[, num, drop = FALSE])
  ic <- grepl("intercept", nm, ignore.case = TRUE)
  b0 <- W[ic, ]; W <- W[!ic, , drop = FALSE]; rownames(W) <- nm[!ic]
  list(b0 = b0, W = W[rowSums(W != 0) > 0, , drop = FALSE])
}
gmap17 <- read.csv(MAP_CSV17, stringsAsFactors = FALSE)
sea_missing <- gmap17$clock_gene[is.na(gmap17$seaad_rowname)]

# =============================================================================
# A. Training-donor check
# =============================================================================
cat("\n==== A. TRAINING-DONOR CHECK ====\n")
cat("Using script 16:", SCRIPT_16, "\n")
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

check <- list()
for (ct in names(CL17)) {
  is_ct <- grepl(PATS[[ct]], labs, ignore.case = TRUE)
  if (ct == "Oli") is_ct <- is_ct & !grepl(PATS[["Opc"]], labs, ignore.case = TRUE)
  cells <- which(is_ct)
  x  <- cnt[, cells, drop = FALSE]
  ln <- x %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(x)); ln@x <- log1p(ln@x)
  fd <- factor(donor_vec[cells])
  G  <- Matrix::sparseMatrix(i = seq_along(fd), j = as.integer(fd), x = 1,
                             dims = c(length(fd), nlevels(fd)))
  nd <- Matrix::colSums(G)
  M  <- t(as.matrix(ln %*% G)) / nd
  dimnames(M) <- list(levels(fd), rownames(cnt))
  M  <- M[nd >= 50, , drop = FALSE]
  cl <- read_clock17(CL17[[ct]])
  g_all <- intersect(rownames(cl$W), colnames(M))
  g_sea <- setdiff(g_all, sea_missing)
  pr <- function(g) rowMeans(sweep(M[, g, drop = FALSE] %*% cl$W[g, , drop = FALSE], 2, cl$b0, "+"))
  pA <- pr(g_all); pB <- pr(g_sea); age <- tm_age[rownames(M)]
  r_ab <- cor(pA, pB)
  check[[ct]] <- data.frame(cell_type = CT17[[ct]], training_donors = nrow(M),
                            clock_genes = length(g_all), zeroed_for_seaad = length(g_all) - length(g_sea),
                            r_full_vs_seaad_genes = round(r_ab, 4),
                            mean_shift_years = round(mean(pB - pA), 2),
                            r_age_full = round(cor(pA, age, use = "complete.obs"), 3),
                            r_age_seaad_genes = round(cor(pB, age, use = "complete.obs"), 3),
                            result = ifelse(r_ab >= GATE_R_MIN, "PASS", "FAIL"))
}
rm(cnt); invisible(gc(verbose = FALSE))
check_tab <- do.call(rbind, check)
write.csv(check_tab, file.path(OUT17, "17_training_check.csv"), row.names = FALSE)
print(check_tab, row.names = FALSE)
cat(sprintf("Pass rule: r >= %.2f between full and SEA-AD-gene predictions on training donors.\n", GATE_R_MIN))
GATE_OVERRIDE <- names(CL17)[check_tab$result == "PASS"]

# =============================================================================
# B. Re-run script 16 (oligodendrocytes are tested if they passed A)
# =============================================================================
cat("\n==== B. RE-RUNNING SCRIPT 16 ====\n")
source(SCRIPT_16)

# =============================================================================
# C. T9: pooled ROSMAP + SEA-AD
# =============================================================================
cat("\n==== C. POOLED ROSMAP + SEA-AD (T9) ====\n")
take <- function(df, cols) { for (cc in setdiff(cols, names(df))) df[[cc]] <- NA; df[, cols] }
rr <- list(); rd <- list()
for (f in list.files(ROS_DIR, "\\.csv$", recursive = TRUE, full.names = TRUE)) {
  h <- tryCatch(names(read.csv(f, nrows = 1, check.names = FALSE)), error = function(e) NULL)
  if (is.null(h)) next
  tag <- file.path(basename(dirname(f)), basename(f))
  if (all(c("model", "beta", "se", "celltype", "set") %in% h))
    rr[[f]] <- cbind(take(read.csv(f, stringsAsFactors = FALSE),
                          c("clock", "celltype", "set", "model", "beta", "se", "ci_low", "ci_high", "p", "n")),
                     file = tag, stringsAsFactors = FALSE)
  if (all(c("celltype", "donor", "pred", "age_num", "AD") %in% h))
    rd[[f]] <- cbind(take(read.csv(f, stringsAsFactors = FALSE),
                          c("clock", "celltype", "donor", "pred", "age_num", "AD")),
                     file = tag, stringsAsFactors = FALSE)
}
R <- if (length(rr)) do.call(rbind, rr) else NULL
D <- if (length(rd)) do.call(rbind, rd) else NULL
if (is.null(R)) stop("No ROSMAP results tables found under ", ROS_DIR)
pick_r <- function(ct, model) {
  s <- R[R$set %in% "all_donors" & R$model %in% model, ]
  s <- if (ct == "Ast") s[s$celltype %in% "ALL" & grepl("5n", s$clock), ] else s[s$celltype %in% CT17[[ct]], ]
  s <- s[!duplicated(signif(s$beta, 10)), , drop = FALSE]
  if (nrow(s)) s[1, ] else NULL
}
pick_d <- function(ct) {
  if (is.null(D)) return(NULL)
  s <- if (ct == "Ast") D[D$celltype %in% "ALL" & grepl("5n", D$clock), ] else D[D$celltype %in% CT17[[ct]], ]
  s <- s[!duplicated(s$donor), ]
  s[s$AD %in% "no" & !is.na(s$age_num) & !is.na(s$pred), ]
}
fe <- function(b, se) {
  w <- 1 / se^2; est <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  Q <- sum(w * (b - est)^2); I2 <- if (Q > 0) max(0, (Q - (length(b) - 1)) / Q) else 0
  c(est = est, se = s, ci_low = est - 1.96 * s, ci_high = est + 1.96 * s,
    p = 2 * pnorm(-abs(est / s)), I2 = I2)
}
tested_ct <- names(CT17)[CT17 %in% gate_tab$cell_type[gate_tab$gate != "FAIL"]]
pool <- list(); used <- list()
for (ct in tested_ct) {
  cn <- CT17[[ct]]
  dR <- pick_d(ct); sS <- res[res$cell_type == cn & res$test == "T1", ]
  if (!is.null(dR) && nrow(dR) > 3 && nrow(sS)) {
    ctR <- suppressWarnings(cor.test(dR$pred, dR$age_num, method = "spearman", exact = FALSE))
    rho <- c(unname(ctR$estimate), sS$estimate); nn <- c(nrow(dR), sS$n)
    z <- atanh(rho); se <- 1 / sqrt(nn - 3); pz <- fe(z, se)
    pool[[length(pool) + 1]] <- data.frame(cell_type = cn, test = "Age tracking (rho)",
      cohort = c("ROSMAP", "SEA-AD", "Pooled"), est = c(rho, tanh(pz[["est"]])),
      ci_low = c(tanh(z - 1.96 * se), tanh(pz[["ci_low"]])),
      ci_high = c(tanh(z + 1.96 * se), tanh(pz[["ci_high"]])),
      p = c(ctR$p.value, sS$p, pz[["p"]]), n = c(nn, sum(nn)), I2 = c(NA, NA, pz[["I2"]]))
    used[[length(used) + 1]] <- paste(cn, "age tracking: ROSMAP per-donor file", dR$file[1])
  }
  for (tt in list(c("T3", "H1_gap_AD_vs_control", "Pathologic AD (years)"),
                  c("T4", "H2_gap_vs_braak", "Per Braak stage (years)"))) {
    rR <- pick_r(ct, tt[2]); sS <- res[res$cell_type == cn & res$test == tt[1], ]
    if (is.null(rR) || !nrow(sS)) next
    b <- c(rR$beta, sS$estimate); se <- c(rR$se, sS$se); pz <- fe(b, se)
    pool[[length(pool) + 1]] <- data.frame(cell_type = cn, test = tt[3],
      cohort = c("ROSMAP", "SEA-AD", "Pooled"), est = c(b, pz[["est"]]),
      ci_low = c(ifelse(is.na(rR$ci_low), b[1] - 1.96 * se[1], rR$ci_low), sS$ci_low, pz[["ci_low"]]),
      ci_high = c(ifelse(is.na(rR$ci_high), b[1] + 1.96 * se[1], rR$ci_high), sS$ci_high, pz[["ci_high"]]),
      p = c(rR$p, sS$p, pz[["p"]]), n = c(rR$n, sS$n, rR$n + sS$n), I2 = c(NA, NA, pz[["I2"]]))
    used[[length(used) + 1]] <- paste(cn, tt[3], ": ROSMAP row from", rR$file)
  }
}
if (!length(pool)) stop("No pooled estimates could be built from the ROSMAP files under ", ROS_DIR,
                         ". Paste the output above to Claude.")
pool_tab <- do.call(rbind, pool)
write.csv(pool_tab, file.path(OUT17, "17_pooled_T9.csv"), row.names = FALSE)
cat("ROSMAP inputs used:\n "); cat(unlist(used), sep = "\n ")
cat("\n")
print(data.frame(cell = pool_tab$cell_type, test = pool_tab$test, cohort = pool_tab$cohort,
                 est = round(pool_tab$est, 2),
                 ci = sprintf("[%.2f, %.2f]", pool_tab$ci_low, pool_tab$ci_high),
                 p = signif(pool_tab$p, 3), n = pool_tab$n, I2 = round(pool_tab$I2, 2)),
      row.names = FALSE)
pt <- pool_tab[pool_tab$test == "Age tracking (rho)" & pool_tab$cohort == "Pooled", ]
for (i in seq_len(nrow(pt))) cat(sprintf(
  "  %s pooled rho %.2f [%.2f, %.2f]: %s\n", pt$cell_type[i], pt$est[i], pt$ci_low[i], pt$ci_high[i],
  if (pt$ci_high[i] < WORKING_CLOCK_RHO[1]) "entirely below the range expected for a working clock (0.24-0.57)"
  else if (pt$ci_low[i] > WORKING_CLOCK_RHO[1]) "consistent with a working clock"
  else "overlaps the lower end of the working-clock range"))

# =============================================================================
# D. Sensitivity analyses
# =============================================================================
cat("\n==== D. SENSITIVITY ANALYSES (T3-T6) ====\n")
ind <- read.csv(INDIV_CSV, colClasses = "character", check.names = FALSE)
excl_ids <- ind$individualID[grepl("Neocortical", ind$`Lewy body disease pathology`, ignore.case = TRUE) |
                             ind$`LATE-NC stage` %in% c("LATE Stage 2", "LATE Stage 3")]
rin_donor <- tapply(batches$RIN, batches$donor_id, mean, na.rm = TRUE)
map14 <- m14$map
don_x <- unique(map14$donor_id[map14$library == EXCL_LIB])
other <- setdiff(map14$library[map14$donor_id %in% don_x], EXCL_LIB)
prof_x <- prof
if (length(don_x) == 1) {
  if (length(other)) {
    acc <- NULL; nn <- NULL
    for (L in other) {
      r <- readRDS(file.path(LIB15B, paste0(L, ".rds")))
      acc <- if (is.null(acc)) r$sums else acc + r$sums
      nn  <- if (is.null(nn)) r$n else nn + r$n
    }
    for (k in names(prof$profiles)) {
      prof_x$profiles[[k]][don_x, ] <- if (nn[[k]] > 0) acc[, k] / nn[[k]] else NA
      prof_x$n_cells[don_x, k] <- nn[[k]]
    }
  } else for (k in names(prof$profiles)) prof_x$n_cells[don_x, k] <- 0
}
build_d <- function(ct, P = prof, drop_ids = character(0)) {
  cl <- read_clock(find_clock(CLOCKS[[ct]])); cl$W <- remap_W(cl$W)
  found <- intersect(rownames(cl$W), P$genes)
  keep <- P$n_cells[, ct] >= MIN_NUCLEI
  X <- P$profiles[[ct]][keep, , drop = FALSE]
  pr <- rowMeans(sweep(X[, found, drop = FALSE] %*% cl$W[found, , drop = FALSE], 2, cl$b0, "+"))
  d <- merge(data.frame(donor_id = rownames(X), pred = pr, n_nuclei = P$n_cells[keep, ct],
                        stringsAsFactors = FALSE), dn, by = "donor_id")
  d <- d[d$dataset == "SEA-AD" & !d$donor_id %in% drop_ids, ]
  d$log_n <- log(d$n_nuclei); d$rin <- as.numeric(rin_donor[d$donor_id])
  d$gap <- residuals(lm(pred ~ age_group, data = d))
  d
}
run_tests <- function(d, add = character(0)) {
  cv <- paste(c(COVS, add), collapse = " + ")
  base <- c("age_group", "sex", "pmi", "log_n", add)
  dT3 <- prep(d, c("gap", "path_AD", base)); dT4 <- prep(d, c("gap", "braak", base))
  d56 <- prep(d, c("casi", "gap", "braak", "thal", base, "education", "casi_interval"))
  d56$gap_z <- as.numeric(scale(d56$gap))
  tl <- list(T3 = list(paste("gap ~ path_AD +", cv), dT3, "path_AD"),
             T4 = list(paste("gap ~ braak +", cv), dT4, "braak"),
             T5 = list(paste("casi ~ gap_z +", cv, "+ education + casi_interval"), d56, "gap_z"),
             T6 = list(paste("casi ~ gap_z + braak + thal +", cv, "+ education + casi_interval"), d56, "gap_z"))
  do.call(rbind, lapply(names(tl), function(tn) {
    r <- fit_term(tl[[tn]][[1]], tl[[tn]][[2]], tl[[tn]][[3]])
    data.frame(test = tn, est = r$beta, p = r$p, n = r$n)
  }))
}
sens <- list()
for (ct in tested_ct) {
  d0 <- build_d(ct)
  sc_list <- list("Main" = run_tests(d0),
                  "+ RIN + pH" = run_tests(d0, c("rin", "pH")),
                  "Without NW_TX0135-9" = run_tests(build_d(ct, prof_x)),
                  "Without LBD / LATE-NC>=2" = run_tests(build_d(ct, drop_ids = excl_ids)))
  for (sn in names(sc_list)) sens[[length(sens) + 1]] <- cbind(cell_type = CT17[[ct]], scenario = sn,
                                                               sc_list[[sn]])
}
sens_tab <- do.call(rbind, sens)
write.csv(sens_tab, file.path(OUT17, "17_sensitivity.csv"), row.names = FALSE)
sens_tab$cell <- sprintf("%.2f (p=%s, n=%d)", sens_tab$est, formatC(sens_tab$p, digits = 2, format = "g"),
                         as.integer(sens_tab$n))
wide <- reshape(sens_tab[, c("cell_type", "test", "scenario", "cell")], idvar = c("cell_type", "test"),
                timevar = "scenario", direction = "wide")
names(wide) <- sub("^cell\\.", "", names(wide))
cat("Donors excluded for Lewy body / LATE-NC:", length(intersect(excl_ids, dn$donor_id)), "\n")
print(wide, row.names = FALSE)

# =============================================================================
# E. T8: astrocyte gene contributions, both cohorts, genes matched by ID
# =============================================================================
cat("\n==== E. T8 BETWEEN-COHORT GENE COMPARISON (ID-matched) ====\n")
if (!is.null(t8_genes) && file.exists(ROS_T8_CSV)) {
  ros8 <- read.csv(ROS_T8_CSV, stringsAsFactors = FALSE)
  ros8 <- ros8[!is.na(ros8$braak_contribution) & !duplicated(ros8$gene), ]
  # The ROSMAP re-run reports ROSMAP's own (Ensembl 93) gene names; translate renamed genes
  # back to the clock's names so both cohorts are compared gene by gene.
  if (file.exists(ROS_19C)) {
    r19 <- read.csv(ROS_19C, stringsAsFactors = FALSE)
    r19 <- r19[r19$clock == "Astrocytes" & !is.na(r19$rosmap_gene), ]
    k <- match(ros8$gene, r19$rosmap_gene)
    cat("ROSMAP gene names translated back to clock names:", sum(!is.na(k)), "\n")
    ros8$gene[!is.na(k)] <- r19$clock_gene[k[!is.na(k)]]
    ros8 <- ros8[!duplicated(ros8$gene), ]
  } else cat("Note:", ROS_19C, "not found; ROSMAP gene names used as they are.\n")
  s8 <- t8_genes
  s8$clock_name <- gmap$clock_gene[match(s8$gene, gmap$seaad_rowname)]
  s8$clock_name[is.na(s8$clock_name)] <- s8$gene[is.na(s8$clock_name)]
  m8 <- merge(data.frame(gene = s8$clock_name, seaad_name = s8$gene,
                         seaad_share = s8$contribution / sum(s8$contribution)),
              data.frame(gene = ros8$gene,
                         rosmap_share = ros8$braak_contribution / sum(ros8$braak_contribution)),
              by = "gene", all = TRUE)
  write.csv(m8, file.path(OUT17, "17_T8_contributions_both_cohorts.csv"), row.names = FALSE)
  both <- m8[!is.na(m8$seaad_share) & !is.na(m8$rosmap_share), ]
  top_s <- head(m8$gene[order(-m8$seaad_share)], 10)
  top_r <- head(m8$gene[order(-m8$rosmap_share)], 10)
  rs <- suppressWarnings(cor.test(both$seaad_share, both$rosmap_share, method = "spearman", exact = FALSE))
  rp <- cor(both$seaad_share, both$rosmap_share)
  cat("SEA-AD top 10 (clock names):", paste(top_s, collapse = ", "), "\n")
  cat("ROSMAP top 10:              ", paste(top_r, collapse = ", "), "\n")
  cat("In both top 10s:", paste(intersect(top_s, top_r), collapse = ", "), "\n")
  cat(sprintf("Share of the SEA-AD effect from ROSMAP's top 10: %.0f%%\n",
              100 * sum(m8$seaad_share[m8$gene %in% top_r], na.rm = TRUE)))
  cat(sprintf("Genes in both cohorts: %d | Spearman rho %.2f (p %.2g) | Pearson r %.2f\n",
              nrow(both), rs$estimate, rs$p.value, rp))
  ren <- m8[!is.na(m8$seaad_name) & m8$seaad_name != m8$gene & m8$gene %in% c(top_s, top_r), ]
  if (nrow(ren)) { cat("Renamed genes among the top genes:\n"); print(ren, row.names = FALSE) }
} else cat("Skipped: T8 results or", ROS_T8_CSV, "not found.\n")

cat("\nSaved to:", OUT17, "\n")
