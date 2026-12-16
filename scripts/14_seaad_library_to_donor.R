# =============================================================================
# 14_seaad_library_to_donor.R
# =============================================================================
# SEA-AD replication, step 1.
#
# Matches each SEA-AD DLPFC count library (the NW_TX.... folders) to its donor
# using the AD Knowledge Portal file manifest, then builds one clean
# donor-level metadata table for the clock analyses.
#
# Fast (under a minute). It reads only the small metadata CSVs and the folder
# names. It does NOT open any count files and does NOT compute any clock
# results, so it is safe to run before the analysis plan is fixed.
#
# It stops with a clear message if:
#   - a library matches no donor, or more than one donor
#   - a library's tissue is something other than prefrontal cortex
#   - a matched donor is missing from the individual metadata
#   - an age, Braak or Thal value can't be read
#
# HOW TO RUN: click Source (not highlight-and-run).
# Then paste me everything from "==== SUMMARY" down.
# =============================================================================

META_DIR   <- "F:/SEA_AD_Aging_Clock/data/metadata"
COUNTS_DIR <- "F:/SEA_AD_Aging_Clock/data/DLPFC/counts"
OUT_DIR    <- "F:/SEA_AD_Aging_Clock/outputs/14_library_to_donor"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

f_manifest <- file.path(META_DIR, "SEA-AD_file_manifest_metadata.csv")
f_indiv    <- file.path(META_DIR, "SEA-AD_individual_metadata.csv")
for (f in c(f_manifest, f_indiv)) if (!file.exists(f)) stop("Missing file: ", f)
if (!dir.exists(COUNTS_DIR)) stop("Missing folder: ", COUNTS_DIR)

num <- function(x) suppressWarnings(as.numeric(trimws(x)))
blank_to_na <- function(x) { x <- trimws(x); x[x == ""] <- NA; x }

# ---- 1. Libraries on disk ---------------------------------------------------
libs <- list.dirs(COUNTS_DIR, full.names = FALSE, recursive = FALSE)
has_h5 <- file.exists(file.path(COUNTS_DIR, libs, "outs",
                                "filtered_feature_bc_matrix.h5"))
libs <- sort(libs[has_h5])
cat("Libraries with a filtered_feature_bc_matrix.h5:", length(libs), "\n")
if (length(libs) == 0) stop("No libraries found. Check COUNTS_DIR.")
if (length(libs) != 183) warning("Expected 183 libraries, found ", length(libs))

bad_names <- libs[!grepl("^[A-Za-z0-9_-]+$", libs)]
if (length(bad_names)) stop("Unexpected characters in library names: ",
                            paste(bad_names, collapse = ", "))

# ---- 2. Match each library to the file manifest ------------------------------
man <- read.csv(f_manifest, colClasses = "character", check.names = FALSE)
need <- c("file_name", "donor_id", "specimen_id", "tissue")
miss <- setdiff(need, names(man))
if (length(miss)) stop("Manifest is missing column(s): ", paste(miss, collapse = ", "))
for (cc in need) man[[cc]] <- blank_to_na(man[[cc]])

# Whole-name match only, so NW_TX0030-1 can never match NW_TX0030-10
map <- do.call(rbind, lapply(libs, function(L) {
  pat <- paste0("(^|[^A-Za-z0-9])", L, "($|[^0-9])")
  hit <- man[grepl(pat, man$file_name), , drop = FALSE]
  d   <- sort(unique(na.omit(hit$donor_id)))
  data.frame(
    library      = L,
    n_files      = nrow(hit),
    n_donors     = length(d),
    donor_id     = paste(d, collapse = ";"),
    specimen_id  = paste(sort(unique(na.omit(hit$specimen_id))), collapse = ";"),
    tissue       = paste(sort(unique(na.omit(hit$tissue))), collapse = ";"),
    example_file = if (nrow(hit)) hit$file_name[1] else NA_character_,
    stringsAsFactors = FALSE)
}))
write.csv(map, file.path(OUT_DIR, "library_to_donor_raw.csv"), row.names = FALSE)

tissue_bad <- map$tissue != "" & !grepl("prefrontal", map$tissue, ignore.case = TRUE)
problems <- map[map$n_files == 0 | map$n_donors != 1 | tissue_bad, ]
if (nrow(problems)) {
  write.csv(problems, file.path(OUT_DIR, "PROBLEM_libraries.csv"), row.names = FALSE)
  print(problems[, c("library", "n_files", "n_donors", "donor_id", "tissue")])
  stop(nrow(problems), " of ", nrow(map), " libraries failed the donor match. ",
       "Paste the table above to Claude. Saved: PROBLEM_libraries.csv")
}
if (any(map$tissue == "")) warning(sum(map$tissue == ""),
                                   " libraries have no tissue listed in the manifest")

# ---- 3. Clean donor table ------------------------------------------------------
ind <- read.csv(f_indiv, colClasses = "character", check.names = FALSE)
ind <- ind[, names(ind) != "", drop = FALSE]   # drop the unnamed row-number column
need_ind <- c("individualID", "dataset", "sex", "yearsEducation", "ageDeath",
              "apoe4Status", "pmi", "pH", "Braak", "CERAD", "Thal phase", "ADNC",
              "Cognitive status", "CASI score", "Interval from last CASI", "diagnosis")
miss <- setdiff(need_ind, names(ind))
if (length(miss)) stop("Individual metadata is missing column(s): ",
                       paste(miss, collapse = ", "))
for (cc in need_ind) ind[[cc]] <- blank_to_na(ind[[cc]])
if (anyDuplicated(ind$individualID)) stop("Duplicate donor IDs in individual metadata")

donors_needed <- sort(unique(map$donor_id))
not_found <- setdiff(donors_needed, ind$individualID)
if (length(not_found)) stop("Donors in the manifest but not in the individual metadata: ",
                            paste(not_found, collapse = ", "))

don <- ind[match(donors_needed, ind$individualID), ]
libs_per_donor <- table(map$donor_id)

clean <- data.frame(
  donor_id      = don$individualID,
  dataset       = don$dataset,
  n_libraries   = as.integer(libs_per_donor[don$individualID]),
  sex           = don$sex,
  age_raw       = don$ageDeath,
  age_90plus    = !is.na(don$ageDeath) & don$ageDeath == "90+",
  age_num       = num(don$ageDeath),          # NA for "90+"
  education     = num(don$yearsEducation),
  pmi           = num(don$pmi),
  pH            = num(don$pH),
  apoe4         = ifelse(is.na(don$apoe4Status), NA, don$apoe4Status == "Y"),
  braak         = num(don$Braak),
  thal          = num(sub("Thal", "", don$`Thal phase`, fixed = TRUE)),
  cerad         = num(don$CERAD),
  adnc          = don$ADNC,
  dementia      = ifelse(is.na(don$`Cognitive status`), NA,
                         don$`Cognitive status` == "Dementia"),
  casi          = num(don$`CASI score`),
  casi_interval = num(don$`Interval from last CASI`),
  diagnosis     = don$diagnosis,
  stringsAsFactors = FALSE)
clean$path_AD <- ifelse(is.na(clean$adnc), NA,
                        clean$adnc %in% c("Intermediate", "High"))
clean$age_band <- ifelse(clean$age_90plus, "90+",
                         as.character(cut(clean$age_num, c(-Inf, 64, 69, 79, 84, 89),
                                          labels = c("<65", "65-69", "70-79",
                                                     "80-84", "85-89"))))

# Values that exist but couldn't be read as numbers
unreadable <- function(raw, parsed) sum(!is.na(raw) & is.na(parsed))
bad <- c(age   = sum(!is.na(clean$age_raw) & !clean$age_90plus & is.na(clean$age_num)),
         braak = unreadable(don$Braak, clean$braak),
         thal  = unreadable(don$`Thal phase`, clean$thal))
if (any(bad > 0)) stop("Unreadable values: ",
                       paste(names(bad), bad, sep = "=", collapse = ", "),
                       ". Check the raw columns in the individual metadata.")
adnc_odd <- setdiff(na.omit(clean$adnc), c("Not AD", "Low", "Intermediate", "High"))
if (length(adnc_odd)) stop("Unexpected ADNC values: ", paste(adnc_odd, collapse = ", "))

write.csv(map[, c("library", "donor_id", "specimen_id", "tissue", "n_files")],
          file.path(OUT_DIR, "library_to_donor.csv"), row.names = FALSE)
write.csv(clean, file.path(OUT_DIR, "donor_metadata_clean.csv"), row.names = FALSE)
saveRDS(list(map = map, donors = clean), file.path(OUT_DIR, "14_library_to_donor.rds"))

# ---- 4. Summary (cohort make-up only; no clock results) ----------------------
cat("\n==== SUMMARY ====\n")
cat("Libraries matched:", nrow(map), " | Donors:", nrow(clean), "\n")
cat("Tissue(s):", paste(unique(map$tissue), collapse = " / "), "\n")
cat("\nLibraries per donor:\n"); print(table(clean$n_libraries))
cat("\nDataset:\n"); print(table(clean$dataset, useNA = "ifany"))
cat("\nAge band at death:\n"); print(table(clean$age_band, useNA = "ifany"))
cat("Numeric ages range:", paste(range(clean$age_num, na.rm = TRUE), collapse = "-"), "\n")
if (any(clean$dataset == "Reference", na.rm = TRUE)) {
  cat("Reference donors' ages:",
      paste(clean$age_raw[clean$dataset == "Reference"], collapse = ", "), "\n")
}
cat("\nADNC:\n"); print(table(clean$adnc, useNA = "ifany"))
cat("\nPathologic AD (ADNC Intermediate/High):\n"); print(table(clean$path_AD, useNA = "ifany"))
cat("\nBraak:\n"); print(table(clean$braak, useNA = "ifany"))
cat("\nDementia:\n"); print(table(clean$dementia, useNA = "ifany"))
cat("\nNo pathologic AD, by age band:\n")
print(table(clean$age_band[clean$path_AD %in% FALSE], useNA = "ifany"))
cat("\nNon-missing counts:\n")
print(sapply(clean[, c("sex", "education", "pmi", "pH", "apoe4", "braak", "thal",
                       "cerad", "casi", "casi_interval")], function(x) sum(!is.na(x))))
cat("\nSaved to:", OUT_DIR, "\n")
