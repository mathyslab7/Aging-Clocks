# Supplementary Note 1. Analysis plan and deviations log

*Thumar K, Mathys H. Glial transcriptomic clock associations with chronological age and Alzheimer's pathology in late life.*

**About this copy.** The plan below was written and dated before the analyses it describes, and was extended with dated addenda as analyses were added. Its wording is unchanged from the working version, except that references to individuals are given by role ("the senior author", H.M.), "review" refers to internal review of the analyses by the senior author, one reference to an earlier conference presentation is described as such, one row was added to the deviations log on 8 December 2026, and on 15 December 2026 the remaining [confirm] items were resolved from the code as run, the T5 model specification was completed, the "Any clock output seen?" entries were made explicit, and one sentence in section 12 was reworded (all logged in section 9). Script numbers refer to the analysis code (see Code availability).

---

# SEA-AD replication of the ROSMAP aging-clock analysis
## Analysis plan, fixed before any clock is applied

Version 1 · 6 November 2026 · Keya Thumar, Mathys lab

**Status when written.** Scripts 14, 15 and 15b are complete: libraries matched to donors, nuclei quality-controlled, doublets removed, glia labeled, donor-level profiles built. Cohort composition and cell-type counts have been inspected. No clock has been applied to SEA-AD data, and no association between any clock output and any donor variable has been looked at. Any change after this point goes in the deviations log (section 9), with the date and the reason.

Items marked **[confirm]** must be checked against the ROSMAP scripts (06, 09) and filled in before script 16 runs, so the two cohorts are analysed identically. *[Resolved 15 Dec 2026: the resolution of each item, taken from the code as run (script 16 for SEA-AD; for ROSMAP, the independent audit, script 21, which reproduced the saved ROSMAP results using these definitions), is given in brackets after it.]*

---

## 1. Questions

**Q1 — Replication.** Do the ROSMAP findings hold in an independent cohort?
(a) the clocks fail to track age in donors without pathologic AD; (b) predicted age is higher with pathologic AD and with Braak stage; (c) the microglial age gap predicts worse cognition beyond tau and amyloid; (d) the astrocyte Braak signal is concentrated in a few genes, led by FKBP5.

**Q2 — Transfer.** Do the clocks track age at all in SEA-AD data, using the three younger Reference donors (ages 29, 42, 50)? This separates the two explanations raised by the earlier ROSMAP results (presented as a conference poster): a technical mismatch between the clocks and the data, versus expression changing little with age late in life.

**Q3 — Reanalysis.** Does the clock authors' SEA-AD result (higher oligodendrocyte and microglia "age acceleration" in High-AD donors) reproduce, and how much of it does pathology account for?

## 2. Data

- SEA-AD dorsolateral prefrontal cortex snRNA-seq: 183 libraries from 85 donors (80 SEA-AD, 5 Reference). Metadata from the AD Knowledge Portal (syn28256462).
- Nuclei: kept if 1,200–100,000 UMIs, 800–12,000 genes and < 5% mitochondrial reads (the clock authors' thresholds); doublets removed with scDblFinder; glia labeled per cluster from absolute marker expression (script 15b rule).
- Donor profile: mean of log(1 + counts per 10,000) over all of a donor's nuclei of that cell type, all libraries pooled. Same as ROSMAP.
- Inclusion: at least 50 nuclei of the cell type (same as ROSMAP). Expected n: astrocytes 83, microglia 83, oligodendrocytes 83, OPCs 82.
- Excluded by that rule: Reference donors H18.30.001 (60) and H200.1023 (43), whose only libraries are neuron-sorted; H21.33.001 for OPCs only (0 OPC nuclei).
- Reference donors included: H18.30.002 (50), H19.30.001 (42), H19.30.002 (29). They have no pathology, APOE or education data, so they enter only the age tests (T1 sensitivity, T2).

## 3. Clocks

- Muralidharan et al. (Advanced Science 2025) bootstrapped-pseudobulk clocks for astrocytes, microglia, oligodendrocytes and OPCs (Data S5m–p). Prediction is the average of the five fold models.
- Applied with the ROSMAP code unchanged (scripts 06/09), including how missing genes are handled. **[confirm]** *[Resolved: as in ROSMAP, clock genes absent from the data contribute zero, and predicted age is the mean of the five fold-specific models.]*
- **Pipeline gate, run before any test:** report how many clock genes are absent from SEA-AD, per cell type. On the authors' training donors, compare predictions with all genes against predictions with the SEA-AD-missing genes removed (as done for ROSMAP, r ≈ 0.997). If r < 0.95 for any cell type, stop and report before running tests for that cell type.

## 4. Variables

- **Age:** ageDeath. "90+" is top-coded (45 of 85 donors). In correlations: Spearman, with 90+ as a tied top rank. As a covariate: age group <80, 80–84, 85–89, 90+. **[confirm the grouping matches ROSMAP]** *[Resolved: ROSMAP ages are exact and ROSMAP models use continuous age; the age groups are used in SEA-AD only, because SEA-AD ages of 90 and over are capped.]*
- **Age gap:** predicted age adjusted for age group, defined exactly as in ROSMAP. **[confirm]** In the pathology models, predicted age is the outcome, with age group as a covariate. *[Resolved: in both cohorts the age gap is the residual of predicted age after regression on age (continuous in ROSMAP, age group in SEA-AD), and age is also included as a covariate in every model. The models use the age gap as the outcome with age as a covariate, which gives the same estimates as using predicted age as the outcome.]*
- **Pathologic AD:** ADNC Intermediate or High (NIA-AA criteria), versus Not AD or Low. ROSMAP's pathologic AD label uses different criteria; this is stated in the Methods.
- **Pathology:** Braak 0–6 (entered as a number), Thal phase 0–5, CERAD 0–3, ADNC.
- **Cognition:** CASI score at the last visit before death (about 66 donors), with the interval from that visit to death as a covariate. Dementia (yes/no) is secondary. SEA-AD has no public rate of decline, so this is a level, not ROSMAP's slope; stated in the Methods.
- **Covariates (T3–T6):** age group, sex, PMI, number of nuclei. **[confirm the nuclei term matches ROSMAP, e.g. raw or log]** *[Resolved: log number of nuclei, as in ROSMAP.]* ROSMAP's study and 10x-chemistry covariates have no SEA-AD equivalent. Education is added in the cognition models.

## 5. Pre-specified tests

**T1. Age tracking without pathologic AD** (ROSMAP test 1).
SEA-AD donors without pathologic AD (n ≈ 21; 10 of them are 90+). Spearman ρ between predicted and actual age, with a bootstrap 95% CI.
*Reading:* descriptive only. There are too few donors to separate ρ ≈ 0 from a working clock's expected 0.24–0.57. It contributes to the pooled estimate (T9).
*Sensitivity:* also excluding donors with dementia.

**T2. Lifespan / transfer test** (new).
Donors without pathologic AD plus the three Reference donors (n ≈ 24).
(a) Spearman ρ between predicted and actual age.
(b) Difference in mean predicted age, SEA-AD non-AD donors minus Reference donors. Exact permutation p, one-sided (Reference donors predicted younger).
*Reading:* the clocks transfer to SEA-AD data if (b) is positive with p < 0.05.
*Always reported with it:* whether the Reference libraries share any library batch with SEA-AD donors. If they share none, age and batch cannot be separated in this test, and the conclusion is weakened accordingly.

**How T1 and T2 together will be read (fixed now):**
- T2 passes and T1 ρ is near zero: the clocks work on SEA-AD data but flatten in late life. The ROSMAP failure reflects late life, not a technical mismatch.
- T2 fails: the clocks do not transfer to SEA-AD data, or batch prevents a test. "Age acceleration" in SEA-AD, including the authors' AD result, cannot then be read as faster aging.

**T3. Pathologic AD** (ROSMAP test 2). Predicted age ~ pathologic AD + covariates, per cell type.

**T4. Braak stage** (ROSMAP test 3). Predicted age ~ Braak + covariates, per cell type.

**T5. Cognition** (ROSMAP test 4, adapted). CASI ~ age gap + age group + sex + education + CASI interval. *[Completed 15 Dec 2026: the model also included PMI and log number of nuclei, the covariates listed in section 4; script 16 used age group, sex, PMI, log number of nuclei, education and CASI interval. The ROSMAP cognition models likewise included PMI and log number of nuclei, with study, sequencing chemistry, age and education.]* Microglia is the primary cell type, as in ROSMAP; the others are reported too.

**T6. Cognition beyond pathology** (ROSMAP test 5, adapted). T5 plus Braak and Thal phase.

*Multiple testing (as ROSMAP):* Benjamini–Hochberg across T3–T6 within each cell type, and across cell types for T5–T6.
*Replication criterion, per test and cell type:* same direction as ROSMAP with BH-adjusted p < 0.05. "Same direction, not significant" is reported as such; with about 80 donors, it is the expected outcome for a real effect of ROSMAP's size.

**T7. Reproduce the authors' SEA-AD result.**
Age acceleration = residual of predicted age on age group. Compare ADNC High with controls, adjusting for age group, sex, PMI and brain pH (the authors' covariates).
Controls: Not AD + Low (primary); Not AD only (sensitivity). If the authors' supplementary data (Data S17/S18) specify their control group, that definition becomes primary and the change is logged.
*Reading:* reproduction succeeds if oligodendrocytes and microglia show higher age acceleration in High-AD donors (p < 0.05). Report alongside it how much of the High-AD difference remains once Braak is added to the model.

**T8. Astrocyte gene breakdown** (ROSMAP result).
Each clock gene's contribution to the Braak association = clock weight × the gene's Braak slope. Report: (a) the share carried by ROSMAP's top-10 genes; (b) FKBP5's share; (c) the Spearman correlation of gene contributions between the two cohorts; (d) the result after removing the 69 reactive-astrocyte genes, as in ROSMAP.
*Reading:* replicates if (c) is positive with p < 0.05 and FKBP5 is among SEA-AD's top 10.

**T9. Pooled two-cohort estimates.** Fixed-effect, inverse-variance meta-analysis of ROSMAP and SEA-AD for T1 (Fisher z), T3 and T4, per cell type, with heterogeneity (I²).

## 6. Robustness checks (all reported, whatever they show)

- Freedman–Lane permutation tests, 5,000 shuffles, for T3–T6.
- Leave-one-donor-out for every significant result.
- Adding RIN and brain pH as covariates.
- Excluding library NW_TX0135-9 (small, noisy library with one borderline oligodendrocyte cluster).
- Excluding donors with neocortical Lewy body disease or LATE-NC stage 2 or higher.
- Independent audit script that re-derives every number in the manuscript from saved results (as ROSMAP script 13).

## 7. Not planned

No new clocks are trained. No neuronal clocks. No further changes to cell labeling beyond the script 15b rule. Any additional analysis added later is labelled exploratory in the manuscript.

## 8. Outputs

All T1–T9 results, in a single table per cell type, whatever the outcome, plus the robustness checks above. Figures are made only from that table.

## 9. Deviations log

| Date | Change | Reason | Any clock output seen? |
|---------|--------------------------------------------|--------------------------------|---------------|
| 5 Nov 2026 | Cell labeling rule revised (script 15 → 15b): clusters named from absolute marker expression instead of comparison between clusters. | The original rule labeled neuron clusters as glia in neuron-sorted libraries and missed some astrocyte clusters (found with 15_check_missing_types.R). | No |
| 6 Nov 2026 | Pipeline gate (section 3) run as a screen instead: share of each clock's absolute weight on genes absent from SEA-AD must be ≤ 2%. The training-donor comparison is run only if a cell type fails the screen. | Speed: the training-donor check needs the 1.5 GB training object; when ≤ 2% of the weight is missing, predictions cannot change materially. | No |
| 6 Nov 2026 | Pooled estimates (T9) and sensitivity analyses (section 6, except permutation and leave-one-donor-out) moved to a second script (17). Analyses unchanged. | Speed: main results first. | No |
| 9 Nov 2026 | ROSMAP re-run with clock genes matched by Ensembl ID (scripts 19, 19b, 19c), so both cohorts are matched the same way. ROSMAP uses 10x GRCh38-3.0.0 (Ensembl 93) gene names, the clocks use Ensembl 98: name matching missed 53-62 clock genes per clock (2.1-4.3% of weight) and matched 13-25 per clock (1.2-2.5% of weight) to a different gene. Pooled estimates (T9) and figure rebuilt from the re-run. | Audit requested by the senior author. Decision rule fixed before the check: re-run ROSMAP if ID matching changes any clock gene. | ROSMAP: yes (results already existed). SEA-AD: unaffected. |
| 2 Dec 2026 | Section 12d: the sensitivity excluding the Ling authors' outlier donors is dropped and replaced by a leave-one-donor-out check of the full-range ρ and age slope (as in ROSMAP). | The metacell column labels are neither Study_ID nor Study_ID − 1: column totals are uncorrelated with our per-donor totals under both (r −0.19 to 0.01; at most 4 of 180 columns within 1%), so the pre-set rule left the mapping undecided. The README places the donor-ID conversion under controlled access. | No clock had been applied to the Ling data; ROSMAP and SEA-AD results were available. |
| 2 Dec 2026 | Section 12d: the single-cell astrocyte clock (5b) is not applied in Ling. | It would need its own training-donor gate, and the Ling question concerns the four bootstrapped clocks. | No clock had been applied to the Ling data; ROSMAP and SEA-AD results were available. |
| 2 Dec 2026 | Section 12 (note, no change of method): genes missing from some Ling files are treated as zero, as planned. | Script 26c: they are rarely detected where present (median 0.000–0.003% of nuclei, against 0.34–1.08% for genes in every file). Gene lists are unrelated to the number of nuclei per file (ρ 0.02–0.21), so they were probably set per reaction. With UMIs and genes counted in the matrix, 92, 69, 89 and 93 unaffected donors have ≥ 50 nuclei (astrocytes, microglia, oligodendrocytes, OPCs), slightly fewer than the metadata-based count in 26a. | No clock had been applied to the Ling data; ROSMAP and SEA-AD results were available. |
| 7 Dec 2026 | Section 12f added (exploratory): gene comparison without clock weights. | Requested by the senior author after internal review of 12a–12e; written before it was run. | Yes: the results of 12a–12e, including the weighted gene comparison (12e), had been seen; 12f had not been run. |
| 7 Dec 2026 | Reporting (no change of method): the 12b two-segment result is described as an estimate that was not statistically significant, with its intervals, rather than as an analysis lacking donors. | Internal review by the senior author, 7 Dec 2026. | Yes: the 12b results had been seen; the change concerns wording only. |
| 8 Dec 2026 | Reporting (no change of method): the expected-correlation reference (sections 5 and 12a) is computed per clock from the clock authors' external-validation predictions (their Supplementary Data 11m–p) and that cohort's actual age SD (12.55 years): 0.48, 0.40, 0.37 and 0.55 in late life, 0.73, 0.63, 0.60 and 0.79 in the adult cohort. The earlier range (0.24–0.57) is kept as a sensitivity range over assumed validation age SDs. | The per-clock validation predictions became available; the reference is descriptive and is not a test. | Yes (results already existed) |
| 15 Dec 2026 | Clarification (no change of method): the remaining [confirm] items in sections 3–4 resolved from the code as run; the T5 specification in section 5 completed with PMI and log number of nuclei, which were included as listed in section 4; the "Any clock output seen?" entries for 2 and 7 December made explicit; section 12 wording on AD neuropathology in the Ling cohort clarified. | Internal review by the senior author, 15 Dec 2026. | Yes: all results had been seen; text only, analyses unchanged. |
| | | | |

*"Any clock output seen?" records which results of applying the clocks were available when the change was made.*

## 10. Exploratory addendum: co-pathology adjustment

*Written 10 Nov 2026, before running (script 20). Labelled exploratory in the manuscript.*

**Why.** The pre-specified sensitivity analysis that excluded donors with neocortical Lewy body disease or LATE-NC stage 2–3 removed 41 of 80 SEA-AD donors and roughly halved the astrocyte and microglia pathologic-AD estimates. With 39 donors left it could not separate AD from co-pathology. Adjusting instead keeps all donors and can be done in both cohorts.

**Question.** Is the association between clock age gap and AD pathology (pathologic AD; Braak stage) explained by co-occurring LATE-NC/TDP-43 or Lewy body pathology?

**Models.**
- Model 0: the main pathology models (SEA-AD T3/T4; ROSMAP H1/H2), refit on the same donors as Model 1.
- Model 1 (primary exploratory): Model 0 + LATE-NC/TDP-43 stage (0–3) + limbic or neocortical Lewy body disease (yes/no).
- Model 2 (secondary): Model 1 + cerebral amyloid angiopathy (0–3) + arteriolosclerosis + any microinfarct.
- Pooled fixed-effect ROSMAP + SEA-AD estimates for Model 0 and Model 1, where ROSMAP has the variables.

**Coding.** SEA-AD: LATE-NC Not Identified = 0, Stages 1–3 = 1–3, Unclassifiable = missing; Lewy body = 1 for Limbic (Transitional) or Neocortical (Diffuse), otherwise 0. ROSMAP: TDP-43 stage `tdp_st4` (0–3); Lewy body = 1 if `dlbdx` ≥ 2.

**Reading (only where Model 0 has p < 0.05).** Robust: Model 1 keeps ≥ 50% of the Model 0 estimate with p < 0.05. Largely explained: Model 1 keeps < 50% and its 95% CI includes 0. Otherwise: partly attenuated.

**ROSMAP data sources (rule set before the ROSMAP part was run, 10 Nov 2026).** TDP-43 stage (`tdp_st4`), CAA (`caa_4gp`) and arteriolosclerosis (`arteriol_scler`) from `Astrocyte_donor_metadata.rds`. Lewy body (`dlbdx`) and microinfarcts (`ci_num2_mct`) from the first RADC file covering ≥ 95% of ROSMAP donors: the 2024 delivery (`Selected_projids.csv`) has no columns under these names, so `dataset_652_basic_04-23-2020.csv` was used (dlbdx available for 96% of the 427 donors).

## 11. Additional analyses requested in internal review by the senior author (17 Nov 2026)

*Written 17 Nov 2026, before running (script 24). Data: the same per-donor predictions as the main analyses (ROSMAP re-run with Ensembl-ID matching; SEA-AD script 16), donors with ≥ 50 nuclei, the same covariates. Chronological age enters each cohort as in the main analyses: continuous in ROSMAP; in SEA-AD, age group (< 80, 80–84, 85–89, ≥ 90) for adjustment, age band (1–4, about 5 years each) for slopes, and age rank (90+ tied) for correlations.*

**11a. Age tracking in three groups.** For each cohort and clock, in (i) all donors with known pathologic AD status, (ii) donors with pathologic AD, (iii) donors without:
- n and age distribution (ROSMAP: median, IQR, range, number ≥ 90; SEA-AD: donors per age group);
- Spearman ρ between predicted and chronological age, 95% CI by Fisher's z;
- age slope: predicted age regressed on age (ROSMAP per 5 years; SEA-AD per age band) plus covariates (ROSMAP: sex, PMI, study, chemistry, log nuclei; SEA-AD: sex, PMI, log nuclei), with 95% CI.
- In group (i), an age × pathologic AD interaction added to the slope model; the interaction coefficient is the difference in age slope (AD minus non-AD). Benjamini–Hochberg across the four clocks within each cohort.
- Correlations pooled across cohorts within each group (fixed-effect, Fisher's z; I² reported). Slopes and interactions are not pooled because their age units differ between cohorts.
- Reading: a correlation is described as distinguishable from zero only if its 95% CI excludes 0; an age slope is described as differing by AD status only if the interaction has BH-adjusted p < 0.05. Otherwise results are reported as estimates with intervals.

**11b. Age versus pathology in the same donors.** For each cohort, clock and pathology measure (Braak stage; pathologic AD, analysed separately), using one set of donors complete for all variables:
- Model (i): predicted age ~ age + pathology + covariates; (ii) predicted age ~ age + covariates; (iii) predicted age ~ pathology + covariates.
- Additional contribution of pathology = R²(i) − R²(ii); of age = R²(i) − R²(iii). Their difference equals R²(iii) − R²(ii).
- Test: r2redux::r2_diff() for the non-nested comparison of (iii) with (ii). Following the package documentation, predicted age is first adjusted for the covariates (standardized residuals); pathology (one column) is compared with age (one column in ROSMAP; three age-group indicator columns in SEA-AD). Reported: both contributions, their difference, the r2redux difference with 95% CI, and the non-nested p value. Benjamini–Hochberg across the eight tests (four clocks × two measures) within each cohort.
- Reading: pathology explains more variation in predicted age than chronological age if the r2redux difference is positive with BH-adjusted p < 0.05; age explains more if it is negative with BH-adjusted p < 0.05; otherwise no clear difference.

**Deviation (17 Nov 2026, after the first run of script 24).** r2redux::r2_diff() handles at most two predictor columns per model; with SEA-AD's three age-group columns it returned no result, so the pre-specified 11b test could be run in ROSMAP only. Added for both cohorts: the package's documented approach for models that share covariates, comparing the fitted values of model (iii) with those of model (ii), which tests R²(iii) − R²(ii) directly (Test A). This change was made after the ROSMAP results of the pre-specified test (Test B) had been seen; both are reported for ROSMAP, Test A is the only test available for SEA-AD, and the reading rule is unchanged.

**11c. Co-pathology exclusion in both cohorts** *(written 17 Nov 2026, before running script 25).*
- Exclusion rule, as in the SEA-AD sensitivity analysis (section 6): remove donors recorded as having neocortical Lewy body disease or LATE-NC/TDP-43 stage 2–3. SEA-AD: Lewy body "Neocortical (Diffuse)"; LATE-NC stage 2 or 3. ROSMAP: dlbdx = 3 (neocortical type); tdp_st4 ≥ 2 (TDP-43 beyond the amygdala, the ROSMAP staging that corresponds to LATE-NC stages 2–3). Donors with a measure not recorded are kept, as in SEA-AD. Check (ROSMAP): also remove donors missing either measure.
- Models: the main pathology models (pathologic AD; Braak stage) with the main covariates, including chronological age, fitted in the remaining donors. With age in the model, recomputing the age gap within the restricted sample gives the same pathology coefficient, so the saved gap is used.
- One table per clock and measure, for ROSMAP, SEA-AD and pooled (fixed-effect, inverse-variance): main estimate (all donors); Model 0 and Model 1 from section 10; estimate after exclusion; each with 95% CI and n.
- Reading (only where the main estimate has p < 0.05, for exclusion; where Model 0 has p < 0.05, for adjustment). Labels renamed descriptively, definitions unchanged from section 10: "retained" = keeps ≥ 50% of the comparison estimate with p < 0.05; "substantially reduced" = keeps < 50% with a 95% CI including 0; "partly reduced" = otherwise. Exclusion is compared with the main estimate, adjustment with Model 0. The smaller SEA-AD analysis may remain inconclusive; cohort and pooled results are interpreted together.

## 12. Broader adult age range: Ling et al. 2024 (internal review by the senior author, item 5)

*Written 1 Dec 2026, before any clock was applied to these data. Seen so far (scripts 26a and 26b): file structure, donor ages and diagnoses, nuclei counts after QC, the share of clock weight the genes cover, and the training-donor gate (run on the clock authors' training donors only). No predicted age has been computed for any Ling donor. Approved by the senior author on 2 Dec 2026, with three additions made the same day, before any clock was applied to Ling data: age coverage within windows, batch composition across windows, and limiting 12e to clocks with a clear age association (marked "review, 2 Dec"). Fixed from 2 Dec 2026; later changes go in the deviations log.*

**Question.** Applied with the published weights, without retraining or recalibration, do the clocks track chronological age across adulthood in an independent dataset, and does tracking weaken in older age windows? This separates weak tracking specific to late life from a general limitation in applying the clocks to another dataset. AD neuropathology measures were unavailable for the Ling cohort, so no pathology test is run.

**Data** (NeMO, open access; Ling et al., Nature 2024)
- Dorsolateral prefrontal cortex (BA46) snRNA-seq from 191 donors, processed in 11 batches of about 20 donors pooled per reaction; nuclei were assigned to donors by the authors from transcribed SNPs. 177 donors appear in one batch, 14 in two to four.
- Donor table (`SZvillage_donorMetadata.txt`): exact age, sex, PMI, schizophrenia status. Unaffected: 97 donors, ages 33–93 (median 66, SD 12.9), 33 female. Schizophrenia: 94 donors, ages 22–97 (median 62, SD 15.7), 42 female.
- Counts: the authors' per-reaction, per-cell-type files (`...donors.digital_expression.<type>.All.counts.h5`). Cell type: the authors' class (astrocyte, microglia, oligodendrocyte, polydendrocyte = OPC). Donor: from `BA46.jointMetadata.txt.gz`, matching each h5 barcode to reaction + "_" + cell barcode. Reported: share of nuclei matched (expected ≥ 99%) and agreement between the file's cell type and the metadata class. Unmatched nuclei are dropped.
- Nuclei QC as for the clocks and SEA-AD: 1,200–100,000 UMIs and 800–12,000 genes, counted in the matrix used; mitochondrial fraction < 0.05 (metadata `pct_mt`, a fraction); the authors' doublet removal (no nucleus is flagged as a doublet in the metadata).
- Donor profile: mean of log(1 + counts per 10,000) over the donor's nuclei of that type, all reactions pooled; library size is the nucleus's total count in the file. Inclusion: ≥ 50 nuclei. Expected unaffected donors (metadata-based count in 26a): astrocytes 96, microglia 70, oligodendrocytes 92, OPCs 96.

**Genes and gate**
- Feature names match Ensembl 89 (99.96% of names outside metagenes, against 97.46% for Ensembl 93). Names are converted to Ensembl 89 IDs where a name points to exactly one gene. Merged "metagene" features (names joined by ":"; 1,293 across all files) and ambiguous names stay unmatched. Clock genes are matched by Ensembl ID (16a map), as in ROSMAP and SEA-AD; unmatched clock genes contribute zero.
- Gene lists differ between the 348 glial count files (33,292–35,150 features; 36,228 in any file, 32,551 in every file), consistent with genes without counts being left out of a file. A gene absent from a file is counted as zero for that file's nuclei. Checked in the build script: features per file against nuclei per file.
- Clock weight covered (genes in any file): astrocytes 86.0%, microglia 89.6%, oligodendrocytes 84.1%, OPCs 84.8%; 0.4–0.8% sits in genes present only inside metagenes. Name matching would have assigned 25–41 genes per clock to a different gene. Coverage fails the SEA-AD screen (≤ 2% of weight missing), so the training-donor check of section 3 is required: on the authors' training donors, predictions with all clock genes versus with Ling-matched genes only. Pass: r ≥ 0.95. Reported with it: mean absolute difference and mean shift, in years. A clock that fails is not analysed further.
- Gate result (26b, 25–28 training donors per clock): all four pass, r 0.9995–0.9998. Mean shift +0.99 (astrocytes), −1.27 (microglia), −5.54 (oligodendrocytes) and +1.23 years (OPCs); mean absolute difference 1.26–1.41 years, 5.54 for oligodendrocytes. A constant shift leaves correlations and slopes unchanged but adds to the mean error, so the oligodendrocyte mean error in Ling is read alongside its −5.5-year shift.

**12a. Full adult range** (primary; unaffected donors)
- Spearman ρ and Pearson r between predicted and chronological age, 95% CI by Fisher's z.
- Age slope: predicted age ~ age + sex + PMI + log nuclei + batch (the batch contributing most of the donor's nuclei), in years of predicted age per year of chronological age (1 = perfectly calibrated), with 95% CI.
- Mean absolute error and mean signed error (predicted minus actual), in years.
- Expected correlation under the range-restriction assumptions of the Methods (validation r 0.56–0.78; validation age SD 12, 15 or 18 years) for this age SD (12.9): about 0.44–0.80 (Pearson). Reported as an assumption-dependent reference, not a pass mark.
- Reading: a clock is described as tracking age across adulthood in Ling if ρ and the age slope are both positive with 95% CIs excluding 0 (Benjamini–Hochberg across the four clocks). Otherwise: no detectable age tracking.

**12b. Equal-width age windows** (unaffected donors)
- 20-year windows advanced in 5-year steps: [30, 50), [35, 55), ..., [75, 95). In each: n, age SD and range; ρ; age slope (covariates sex, PMI and log nuclei; batch omitted because its levels are sparse within a window); mean absolute and mean signed error. Estimates are shown only for windows with ≥ 10 donors.
- Uncertainty: 2,000 bootstrap resamples of donors, recomputing every window in each resample; percentile 95% intervals. Overlapping windows are not treated as independent.
- Age coverage (review, 2 Dec): each window is split into four 5-year quarters, and a window counts as complete in a dataset if every quarter holds at least 3 donors. Quarter counts are reported for every window. Windows incomplete in Ling are shown but marked, and are not used to describe trends.
- Batch composition (review, 2 Dec), checked before any window pattern is interpreted: for each window, the number of batches represented and the largest share of the window's donors from one batch (each donor assigned to the batch contributing most of their nuclei); over the full range, the association of age with batch (Kruskal–Wallis test and the share of age variance explained by batch). Each window's age slope is also estimated with batch added, pooling batches with fewer than 2 donors in that window into one level. Composition counts as differing substantially if one batch supplies more than 40% of a window's donors or batch explains more than 10% of age variance. A window pattern is interpreted only if it holds with and without the batch term; otherwise it is reported as possibly reflecting batch.
- One pre-specified test of weakening: a continuous two-segment model over the full range, predicted age ~ age + max(age − 70, 0) + covariates of 12a. The second coefficient is the change in slope after age 70, the lower end of the ROSMAP and SEA-AD age ranges (youngest donors 70.3 and 68.0 years; no ROSMAP donor is under 70); 95% CI by donor bootstrap. Weakening is described if the change is negative with a CI excluding 0 (Benjamini–Hochberg across clocks).
- Also reported, for donors aged ≥ 70 (about 38): ρ and age slope, next to the ROSMAP and SEA-AD values in donors without pathologic AD.
- Comparison with ROSMAP (descriptive): the same window measures, with the same covariates, in ROSMAP donors without pathologic AD, who have exact ages, from the saved predictions. Only windows complete in both datasets are compared (review, 2 Dec); [65, 85) is therefore excluded, as no ROSMAP donor is under 70.3. Quarter counts for both datasets are shown, so excluded windows and the reason are visible.

**12c. Schizophrenia donors and combined cohort**
- 12a and 12b repeated in donors with schizophrenia.
- Combined (191 donors): predicted age ~ age + diagnosis + covariates, with an age × diagnosis term (difference in age slope); the 12a test and the two-segment model repeated with diagnosis as a covariate.

**12d. Sensitivity**
- ~~Excluding the donors the authors removed as outliers~~ (dropped 2 Dec 2026, see deviations log: the authors' donor labels could not be matched to Study_IDs). Replaced by leave-one-donor-out: the largest change in full-range ρ and age slope when any one donor is removed.
- Leave-one-batch-out range of the full-range age slope.
- ~~Astrocyte single-cell clock (5b), as in ROSMAP and SEA-AD~~ (dropped 2 Dec 2026, see deviations log).

**12e. Genes carrying the age association** (secondary; suggested in the internal review)
- Done only for clocks that track age across adulthood by the 12a reading rule (review, 2 Dec). For other clocks the gene contributions would be hard to interpret, so the comparison is omitted and the reason stated.
- For each clock, the full-range age slope in unaffected donors decomposed into per-gene contributions (mean clock weight × the gene's age slope, same covariates); by linearity the contributions sum to the clock's age slope, as in the Braak decomposition (T8).
- Compared with the Braak contributions in ROSMAP and SEA-AD across genes measured in both: Spearman correlation of contributions, overlap of the ten leading genes, FKBP5's share.
- Reading: descriptive. Agreement would show that the same weighted genes carry both associations; it would not show whether those changes precede or follow pathology, or which changes count as aging.

**12f. Gene comparison without clock weights** (exploratory; requested by the senior author on 7 Dec 2026 after internal review of 12a–12e; written before it was run)
- Why: in 12e both effects are multiplied by the same clock weights, so heavily weighted genes can lead both lists without shared biology. 12f compares the genes' own associations, with no weights.
- Genes: each clock's genes measured in Ling and in the cohort (as in 12e), excluding genes with no variation.
- Each gene's association, as a partial correlation, which puts genes on a common scale: with age in Ling unaffected donors (12a covariates); with Braak stage in ROSMAP (H2 covariates) and SEA-AD (T4 covariates).
- Comparison: Spearman ρ across genes between the Ling age correlations and the Braak correlations, per clock and cohort (8 comparisons). Genes are correlated with each other, so significance comes from 2,000 permutations of Ling age residualized on the 12a covariates, which keeps the gene–gene structure; two-sided, Benjamini–Hochberg across the 8 comparisons. Reported alongside, without tests: the weighted ρ from 12e, and the unweighted ρ between ROSMAP and SEA-AD Braak correlations.
- Leading genes: for genes in both top-ten lists in 12e, each gene's own Ling age and Braak partial correlations, with p values (descriptive).
- Reading: agreement if ρ > 0 with BH p < 0.05, meaning genes that change with age across adulthood in Ling tend to change in the same direction with Braak stage. Otherwise no detectable agreement. Either way this does not show which changes come first.

**Outputs.** One table per clock covering 12a–12e, whatever the outcome; a window table with quarter counts (Ling and ROSMAP) and batch composition; one figure of ρ, age slope and mean absolute error against window midpoint, with bootstrap bands, donor counts and age SDs, and incomplete windows marked.

**How the Ling results will be read with ROSMAP and SEA-AD (fixed now).**
- Tracking across adulthood (12a) with weakening after 70 (12b): consistent with weak tracking specific to late life.
- Tracking across adulthood without detectable weakening: the weak late-life correlations in ROSMAP and SEA-AD are not explained by a flattening seen in Ling; cohort-specific factors (selection, pathology, processing) remain possible. With about 38 donors aged ≥ 70, a modest weakening could go undetected, and this is stated.
- No detectable tracking across adulthood: points to a general limitation in applying the clocks to another dataset, so the late-life results cannot be attributed to late life specifically.
