# ROSMAP: clock application (re-run with Ensembl-ID-matched clocks)

These three scripts produced the ROSMAP results reported in the manuscript. They read the
ID-matched clock files written by ../19c_rosmap_ensembl93_matching.R
(F:/scentropy/ROSMAP/aging_clock_id_matched/) and write their results to
F:/scentropy/ROSMAP/outputs/aging_clock_id_matched/, which scripts 17-27 read.

- script06_rerun.R : astrocyte clock (bootstrapped pseudobulk 5n; single-cell clock 5b as
                     sensitivity), donor profiles and the primary ROSMAP tests
- script09_rerun.R : microglia, oligodendrocyte and OPC clocks and their primary tests
- script08_rerun.R : astrocyte gene contributions to the Braak-stage association

Run in this order: 06, 09, 08. They are the re-run copies of the original ROSMAP scripts,
changed only to use the ID-matched clock files and the new output folder (9 Nov 2026;
Supplementary Note 1, deviations log).
