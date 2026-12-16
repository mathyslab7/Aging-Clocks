# =============================================================================
# 26j_figure2_copathology_v2.R    Figure 2 with adjustment AND exclusion estimates
# =============================================================================
# Reads script 25's saved table only (25_copathology_before_adjusted_excluded.csv).
# Under a minute. Saves Figure2_copathology_v2 (.pdf, .png) in 22_manuscript_figures.
#
# For each clock, measure and cohort (ROSMAP, SEA-AD, pooled), three estimates:
#   Model 0  main model refitted on donors with co-pathology data (before adjustment)
#   Model 1  + TDP-43/LATE-NC stage and limbic or neocortical Lewy body disease
#   Excluded donors with neocortical Lewy body disease or TDP-43/LATE-NC stage 2-3 removed
# Pooled labels: % of Model 0 kept after adjustment; % of the main estimate kept
# after exclusion (as in Table 4).
#
# HOW TO RUN: click Source.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
SO  <- "F:/SEA_AD_Aging_Clock/outputs"
IN  <- file.path(SO, "25_copathology_exclusion", "25_copathology_before_adjusted_excluded.csv")
OUT <- file.path(SO, "22_manuscript_figures")
if (!file.exists(IN)) stop("Missing: ", IN, "  (run 25_copathology_exclusion.R first)")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
MEAS  <- c("Pathologic AD (years)", "Per Braak stage (years)")
MLAB  <- c("Age gap, pathologic AD vs. not (years)", "Age gap per Braak stage (years)")
COHS  <- c("ROSMAP", "SEA-AD", "Pooled")
M     <- c("Before adjustment (Model 0)", "Adjusted for TDP-43 and Lewy body (Model 1)",
           "Excluding TDP-43 stage 2-3 or neocortical Lewy body")

t <- read.csv(IN, stringsAsFactors = FALSE)
t <- t[t$cohort %in% COHS & t$cell_type %in% CELLS & t$measure %in% MEAS, ]
long <- rbind(
  data.frame(t[, c("cohort", "cell_type", "measure")], model = M[1], est = t$m0_est,
             lo = t$m0_est - 1.96 * t$m0_se, hi = t$m0_est + 1.96 * t$m0_se),
  data.frame(t[, c("cohort", "cell_type", "measure")], model = M[2], est = t$m1_est, lo = t$m1_lo, hi = t$m1_hi),
  data.frame(t[, c("cohort", "cell_type", "measure")], model = M[3], est = t$ex_est, lo = t$ex_lo, hi = t$ex_hi))
long <- long[!is.na(long$est), ]
long$model <- factor(long$model, levels = M)
long$y <- (4 - match(long$cohort, COHS)) + c(0.24, 0, -0.24)[as.integer(long$model)]
long$cell_type <- factor(long$cell_type, levels = CELLS)
long$measure <- factor(long$measure, levels = MEAS, labels = MLAB)

pl <- t[t$cohort == "Pooled", ]
lab <- data.frame(cell_type = factor(pl$cell_type, levels = CELLS),
                  measure = factor(pl$measure, levels = MEAS, labels = MLAB), y = 1,
                  label = sprintf("adjusted %.0f%%; excluded %.0f%%", pl$adj_kept_pct, pl$ex_kept_pct))

f2 <- ggplot(long, aes(est, y, colour = model)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.55, ymax = 1.45, fill = "grey94") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 0.55) +
  geom_point(aes(shape = model), size = 2.1, fill = "white") +
  geom_text(data = lab, aes(x = Inf, y = y, label = label), inherit.aes = FALSE,
            hjust = 1.03, vjust = -1.25, size = 2.6, colour = "grey25") +
  facet_grid(cell_type ~ measure, scales = "free_x") +
  scale_y_continuous(breaks = 1:3, labels = rev(COHS), limits = c(0.5, 3.5)) +
  scale_colour_manual(values = setNames(c("grey45", "#C0392B", "#2E86AB"), M)) +
  scale_shape_manual(values = setNames(c(21, 16, 17), M)) +
  guides(colour = guide_legend(nrow = 3), shape = guide_legend(nrow = 3)) +
  labs(x = "Estimate (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom", panel.spacing.y = unit(0.9, "lines"))
ggsave(file.path(OUT, "Figure2_copathology_v2.pdf"), f2, width = 9, height = 9.5)
ggsave(file.path(OUT, "Figure2_copathology_v2.png"), f2, width = 9, height = 9.5, dpi = 300)

cat("Pooled percentages shown on the figure (check against Table 4):\n")
print(data.frame(cell_type = pl$cell_type, measure = pl$measure,
                 adjusted_pct = round(pl$adj_kept_pct), excluded_pct = round(pl$ex_kept_pct)), row.names = FALSE)
cat("Saved:", file.path(OUT, "Figure2_copathology_v2.png"), "\n")
