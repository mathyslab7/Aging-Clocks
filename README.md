# Glial transcriptomic clock associations with chronological age and Alzheimer's pathology in late life

Analysis code for Thumar K, Mathys H. *Glial transcriptomic clock associations with chronological age and Alzheimer's pathology in late life* (preprint, [bioRxiv DOI]).

We applied the published bootstrapped-pseudobulk glial aging clocks of Muralidharan et al. (2025; astrocytes, microglia, oligodendrocytes and OPCs), with the published model weights and without retraining, to single-nucleus RNA-seq of dorsolateral prefrontal cortex from two late-life cohorts (ROSMAP and SEA-AD) and from an independent adult cohort (Ling et al., 2024). The scripts test how clock scores relate to chronological age and to AD pathology, adjust for and exclude TDP-43 and Lewy body co-pathology, examine age tracking across adulthood in 20-year windows, and decompose the associations into gene contributions.

## Contents

| Folder | What it holds |
|---|---|
| `scripts/` | All scripts used for the reported results (numbered in the order they were written; see Run order for the order to run them) |
| `scripts/rosmap_clock_application/` | The three ROSMAP scripts used for the reported results (re-run with identifier-matched clock genes) |
| `analysis_plan/` | The analysis plan, fixed before any clock was applied to SEA-AD and to the adult cohort, with its addenda and dated deviations log (Supplementary Note 1) |
| `archive/` | Diagnostic and superseded scripts (including the name-versus-identifier gene-matching comparison); not needed to reproduce the results |

No data are included. All datasets are available from their providers (below).

## Data

| Dataset | Source |
|---|---|
| ROSMAP snRNA-seq (Mathys et al., 2023) | AD Knowledge Portal, Synapse syn52293417 (controlled access) |
| ROSMAP clinical and neuropathological data | Rush Alzheimer's Disease Center Research Resource Sharing Hub, https://www.radc.rush.edu |
| SEA-AD snRNA-seq and metadata | AD Knowledge Portal, syn26223298; SEA-AD portal |
| Ling et al. (2024) processed data | NeMO archive, collection nemo:dat-djf3v1i (open access) |
| Glial aging clocks | Muralidharan et al. (2025), Zenodo 10.5281/zenodo.15188642; external-validation predictions in their Supplementary Data 11 |

## Requirements

R 4.4.0 with Bioconductor 3.19: Seurat 5.5.1, SeuratObject 5.4.0, scDblFinder 1.18.0, AnnotationHub 3.12.0, ensembldb 2.28.1, hdf5r 1.3.15, data.table 1.18.6.1, r2redux 1.0.18, readxl 1.5.0.1, openxlsx, Matrix, ggplot2 4.0.3, ggrepel 0.9.8, patchwork 1.3.2.

The scripts were run in RStudio on Windows with `source()`. Input and output folders are set as path constants near the top of each script (for example `F:/SEA_AD_Aging_Clock/outputs`). Edit these to match your own folders before running. Each script's header describes what it reads, what it writes and roughly how long it takes.

## Run order

| Step | Script(s) | Purpose | Used for |
|---|---|---|---|
| **SEA-AD** | | | |
| 1 | `14_seaad_library_to_donor.R` | Match the 183 snRNA-seq libraries to 85 donors | Table 1 |
| 2 | `15_seaad_donor_profiles.R` | Per-library QC, doublet removal and clustering | Methods |
| 3 | `15b_seaad_relabel.R` | Cell-type labels from absolute marker expression; donor profiles | Methods; Supplementary Fig. S1 |
| 4 | `16a_map_clock_genes.R` | Match clock genes to SEA-AD by Ensembl identifier | Supplementary Table S2 |
| 5 | `16_seaad_apply_clocks.R` | Apply the clocks; pre-specified SEA-AD tests | Tables 2, 3; Supplementary Table S1 |
| **ROSMAP** | | | |
| 6 | `19c_rosmap_ensembl93_matching.R` | Rebuild the ROSMAP gene list (10x GRCh38-3.0.0, Ensembl 93) and write identifier-matched clock files | Methods |
| 7 | `rosmap_clock_application/script06_rerun.R` | Astrocyte clock (and the single-cell astrocyte clock), donor profiles and primary ROSMAP tests, also without the 12 donors with outlier libraries | Tables 2, 3; Supplementary Table S3 |
| 8 | `rosmap_clock_application/script09_rerun.R` | Microglia, oligodendrocyte and OPC clocks and their primary tests, also without the 12 donors with outlier libraries | Tables 2, 3; Supplementary Table S3 |
| 9 | `rosmap_clock_application/script08_rerun.R` | Astrocyte clock gene contributions to the Braak-stage association | Figure 4; Supplementary Table S5 |
| 10 | `26k_rosmap_ad_label_versions.R` | Pathologic AD (NIA-Reagan) across RADC metadata releases | Methods |
| **Both late-life cohorts** | | | |
| 11 | `17_checks_pooled_sensitivity.R` | Training-donor check; SEA-AD sensitivity analyses | Supplementary Tables S2, S3 |
| 12 | `17_pooled_estimates.R` | Pooled ROSMAP + SEA-AD estimates; astrocyte gene contributions | Table 2; Supplementary Tables S5, S6 |
| 13 | `20_copathology_adjusted.R` | Adjustment for TDP-43/LATE-NC and Lewy body pathology (Models 0-2) | Table 4; Supplementary Table S4 |
| 14 | `24_age_groups_and_r2.R` | Age tracking by AD group; age versus pathology in the same donors | Supplementary Tables S7, S8 |
| 15 | `25_copathology_exclusion.R` | Exclusion of donors with co-pathology | Table 4; Supplementary Table S9 |
| **Adult cohort (Ling et al.)** | | | |
| 16 | `26a_ling_data_check.R` | Inspect files, donors, nuclei and gene names | Methods |
| 17 | `26b_ling_gene_gate.R` | Gene matching by Ensembl identifier; training-donor gate | Supplementary Table S2 |
| 18 | `26c_ling_donor_profiles.R` | Donor profiles for the four glial types | Methods |
| 19 | `26d_ling_age_tracking.R` | Full adult range, 20-year windows, two-segment model, schizophrenia and combined analyses | Table 5; Supplementary Table S11 |
| 20 | `26e_ling_genes_and_figures.R` | Gene contributions to the age slope and Braak-stage associations | Supplementary Table S12 |
| 21 | `26g_ling_main_figure_and_12f.R` | Figure 3; gene comparison without clock weights | Figure 3; Supplementary Table S12 |
| **Checks, figures and tables** | | | |
| 22 | `26h_training_donor_checks.R` | Training-donor checks in years for every dataset's gene set | Supplementary Table S2 |
| 23 | `26i_expected_correlation.R` | Expected age correlations under range restriction | Supplementary Table S10 |
| 24 | `21_independent_audit.R` | Recomputes the reported values with separately written code | Verification |
| 25 | `18_final_figure_v3.R` | Figure 1 | Figure 1 |
| 26 | `26j_figure2_copathology_v2.R` | Figure 2 | Figure 2 |
| 27 | `22_manuscript_figures.R` | Figure 4 and Supplementary Fig. S1 (its other outputs are superseded) | Figure 4; Supplementary Fig. S1 |
| 28 | `26f_ling_figures_v2.R` | Supplementary Fig. S2 | Supplementary Fig. S2 |
| 29 | `23_table1_and_supplementary_tables.R` | Table 1 values; first supplementary workbook (read by step 30) | Table 1 |
| 30 | `27_supplementary_tables_S1-S12.R` | Supplementary Tables S1-S12 workbook | Supplementary Tables |

Script numbers follow the order in which the analyses were written; the table gives the order in which they depend on each other.

Reproducing the reported results needs only the datasets and clock files listed above and the outputs of the scripts in this table. No output of the earlier ROSMAP analysis with name-matched clock genes is used. The ROSMAP donor metadata (`Astrocyte_donor_metadata.rds`, `Ast_donor_meta_with_CR.csv`) are donor-level clinical and neuropathological tables assembled from the RADC data before this study.

## Analysis plan

`analysis_plan/analysis_plan.md` was written before any clock was applied to SEA-AD (sections 1-9) and to the adult cohort (section 12). Additional analyses (sections 10, 11 and 12f) were added before they were run. Every change to the plan is listed with its date and reason in the deviations log (section 9).

## Contact

Hansruedi Mathys (mathysh@pitt.edu), Department of Neurobiology, University of Pittsburgh School of Medicine.
