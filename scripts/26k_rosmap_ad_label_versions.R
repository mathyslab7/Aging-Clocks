# =============================================================================
# 26k_rosmap_ad_label_versions.R   ROSMAP pathologic AD: does the label match
#                                  NIA-Reagan in each metadata release?
# =============================================================================
# Pathologic AD = NIA-Reagan (intermediate or high likelihood). Checks that the
# label matches each RADC metadata release and reports any changes between releases.
#
#   1. Our label: Astrocyte_donor_metadata.rds (AD yes/no; 238 yes, 189 no)
#   2. Finds every metadata file under the folders below that has an NIA-Reagan
#      column (niareagansc or ad_reagan) and prints its name, size and date
#   3. For each file: pathologic AD = niareagansc 1-2 (high or intermediate) or
#      ad_reagan = 1; compares with our label donor by donor; also compares
#      Braak and CERAD scores with ours
#   4. Compares the files with each other, so changes between releases show up
# Read-only. Usually under a few minutes.
#
# If a release is stored somewhere else, add its folder to SEARCH below.
# HOW TO RUN: click Source. Paste everything from "==== 1." down.
# =============================================================================

options(width = 160)
OURS   <- "F:/scentropy/ROSMAP/Astrocyte_donor_metadata.rds"
SEARCH <- list(recursive = c("F:/ROSMAP_data"),
               top_only  = c("F:/scentropy/ROSMAP", "F:/scentropy/ROSMAP/outputs/metadata"))
OUT    <- "F:/scentropy/ROSMAP/outputs/metadata/26k_ad_label_versions"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

num     <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_id <- function(x) { x <- trimws(as.character(x)); x <- sub("\\.0+$", "", x); sub("^0+", "", x) }
has_dt  <- requireNamespace("data.table", quietly = TRUE)
has_xl  <- requireNamespace("readxl", quietly = TRUE)
read_any <- function(f, n = Inf) {
  if (grepl("\\.xlsx?$", f, ignore.case = TRUE)) {
    if (!has_xl) return(NULL)
    as.data.frame(readxl::read_excel(f, n_max = if (is.finite(n)) n else Inf))
  } else if (has_dt) {
    as.data.frame(data.table::fread(f, nrows = if (is.finite(n)) n else -1L, showProgress = FALSE))
  } else {
    sep <- if (grepl("\\.(tsv|txt)$", f, ignore.case = TRUE)) "\t" else ","
    read.delim(f, sep = sep, nrows = if (is.finite(n)) n else -1L, check.names = FALSE, stringsAsFactors = FALSE)
  }
}

# ---- 1. Our label ---------------------------------------------------------------
cat("\n==== 1. OUR LABEL ====\n")
m <- as.data.frame(readRDS(OURS)); m <- m[!duplicated(m$projid), ]
ours <- data.frame(projid = norm_id(m$projid), AD = as.character(m$AD),
                   braak = num(m$braaksc), cerad = num(m$ceradsc), stringsAsFactors = FALSE)
cat(sprintf("  %d donors | AD yes %d, no %d\n", nrow(ours), sum(ours$AD == "yes"), sum(ours$AD == "no")))

# ---- 2. Find releases with an NIA-Reagan column -----------------------------------
cat("\n==== 2. METADATA FILES WITH AN NIA-REAGAN COLUMN ====\n")
pat <- "\\.(csv|tsv|txt|xlsx|xls)$"
files <- c(unlist(lapply(SEARCH$recursive[dir.exists(SEARCH$recursive)], list.files, pattern = pat,
                         recursive = TRUE, full.names = TRUE, ignore.case = TRUE)),
           unlist(lapply(SEARCH$top_only[dir.exists(SEARCH$top_only)], list.files, pattern = pat,
                         recursive = FALSE, full.names = TRUE, ignore.case = TRUE)))
files <- unique(files[file.info(files)$size < 300e6])
hdr <- lapply(files, function(f) tryCatch(names(read_any(f, n = 1)), error = function(e) character(0)))
REAG <- c("niareagansc", "ad_reagan")
cand <- files[vapply(hdr, function(h) any(tolower(h) %in% REAG), logical(1))]
if (!length(cand)) stop("No file with niareagansc or ad_reagan found. Add the release folders to SEARCH.")
fi <- file.info(cand)
for (k in seq_along(cand)) cat(sprintf("  [%d] %s  (%.1f MB, modified %s)\n", k, cand[k], fi$size[k] / 1e6,
                                        format(fi$mtime[k], "%Y-%m-%d")))

# ---- 3. Each release vs our label -------------------------------------------------
cat("\n==== 3. EACH RELEASE VS OUR LABEL ====\n")
REL <- list(); SUM <- list()
for (k in seq_along(cand)) {
  d <- tryCatch(read_any(cand[k]), error = function(e) NULL); if (is.null(d)) next
  nm <- tolower(names(d)); names(d) <- nm
  idc <- intersect(c("projid", "proj_id", "individualid"), nm)[1]
  if (is.na(idc)) { cat(sprintf("  [%d] no projid column; skipped\n", k)); next }
  x <- data.frame(projid = norm_id(d[[idc]]),
                  reagan = if ("niareagansc" %in% nm) num(d$niareagansc) else NA,
                  ad_reagan = if ("ad_reagan" %in% nm) num(d$ad_reagan) else NA,
                  braak = if ("braaksc" %in% nm) num(d$braaksc) else NA,
                  cerad = if ("ceradsc" %in% nm) num(d$ceradsc) else NA, stringsAsFactors = FALSE)
  x <- x[!duplicated(x$projid) & x$projid %in% ours$projid, ]
  x$AD_release <- ifelse(!is.na(x$reagan), ifelse(x$reagan <= 2, "yes", "no"),
                         ifelse(!is.na(x$ad_reagan), ifelse(x$ad_reagan == 1, "yes", "no"), NA))
  j <- merge(ours, x, by = "projid", all.x = TRUE, suffixes = c("_ours", "_release"))
  disc <- j[!is.na(j$AD_release) & j$AD != j$AD_release, ]
  bchg <- sum(!is.na(j$braak_ours) & !is.na(j$braak_release) & j$braak_ours != j$braak_release)
  cchg <- sum(!is.na(j$cerad_ours) & !is.na(j$cerad_release) & j$cerad_ours != j$cerad_release)
  tag <- sprintf("[%d] %s", k, basename(cand[k]))
  cat(sprintf("\n  %s\n    our 427 donors found: %d | with an NIA-Reagan value: %d | AD yes in release: %d, no: %d\n",
              tag, sum(!is.na(match(ours$projid, x$projid))), sum(!is.na(j$AD_release)),
              sum(j$AD_release == "yes", na.rm = TRUE), sum(j$AD_release == "no", na.rm = TRUE)))
  print(table(ours = j$AD, release = j$AD_release, useNA = "ifany"))
  cat(sprintf("    label differs for %d donors%s | Braak differs for %d | CERAD differs for %d\n", nrow(disc),
              if (nrow(disc)) paste0(" (projid: ", paste(head(disc$projid, 15), collapse = ", "),
                                     if (nrow(disc) > 15) ", ..." else "", ")") else "", bchg, cchg))
  REL[[tag]] <- j[, c("projid", "AD_release", "reagan", "braak_release", "cerad_release")]
  SUM[[tag]] <- data.frame(release = tag, modified = format(fi$mtime[k], "%Y-%m-%d"),
                           donors_with_reagan = sum(!is.na(j$AD_release)),
                           AD_yes = sum(j$AD_release == "yes", na.rm = TRUE), AD_no = sum(j$AD_release == "no", na.rm = TRUE),
                           label_differs = nrow(disc), braak_differs = bchg, cerad_differs = cchg)
  write.csv(j, file.path(OUT, sprintf("26k_release_%d_vs_ours.csv", k)), row.names = FALSE)
}
S <- do.call(rbind, SUM)
write.csv(S, file.path(OUT, "26k_summary.csv"), row.names = FALSE)

# ---- 4. Releases vs each other ----------------------------------------------------
cat("\n==== 4. RELEASES VS EACH OTHER (our 427 donors) ====\n")
if (length(REL) < 2) {
  cat("  Only one release found; nothing to compare. Add the other release's folder to SEARCH if it exists.\n")
} else {
  tg <- names(REL)
  for (a in 1:(length(tg) - 1)) for (b in (a + 1):length(tg)) {
    x <- merge(REL[[tg[a]]], REL[[tg[b]]], by = "projid", suffixes = c("_a", "_b"))
    both <- !is.na(x$AD_release_a) & !is.na(x$AD_release_b)
    dl <- x$projid[both & x$AD_release_a != x$AD_release_b]
    dr <- sum(!is.na(x$reagan_a) & !is.na(x$reagan_b) & x$reagan_a != x$reagan_b)
    db <- sum(!is.na(x$braak_release_a) & !is.na(x$braak_release_b) & x$braak_release_a != x$braak_release_b)
    cat(sprintf("  %s  vs  %s\n    both have a value: %d | pathologic AD differs: %d%s | NIA-Reagan score differs: %d | Braak differs: %d\n",
                tg[a], tg[b], sum(both), length(dl),
                if (length(dl)) paste0(" (projid: ", paste(head(dl, 15), collapse = ", "), ")") else "", dr, db))
  }
}
cat("\nSummary:\n"); print(S, row.names = FALSE)
cat("Saved to:", OUT, "\n")
