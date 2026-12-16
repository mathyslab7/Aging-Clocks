# =============================================================================
# 26f_ling_figures_v2.R     Ling figures, layout fixes (numbers unchanged)
# =============================================================================
# Redraws the three 26e figures from the saved CSVs. Nothing is recomputed.
# Under a minute. The 26e versions are kept; these are saved as 26f_*.
#
#   Fix 1 (predicted vs actual): x-axis labels no longer run into each other
#         between panels ("10020"); the statistics box no longer touches the axis.
#   Fix 2 (age windows): donor counts and age SDs moved below the lowest error
#         bar so they no longer overlap it; dashed lines explained.
#   Fix 3 (gene contributions): each panel gets its own axes (the SEA-AD
#         oligodendrocyte shares no longer squash the ROSMAP panel); the
#         statistics move into the panel titles so they cannot collide with
#         gene labels; caption notes the shared clock weights and the small
#         SEA-AD oligodendrocyte Braak effect.
#
# HOW TO RUN: click Source.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
OUT <- "F:/SEA_AD_Aging_Clock/outputs/26_ling"
F <- list(pred = "26d_predictions.csv", a12 = "26d_12a_full_range.csv", win = "26d_12b_windows.csv",
          genes = "26e_gene_contributions.csv", pairs = "26e_gene_comparisons.csv")
F <- lapply(F, function(f) file.path(OUT, f))
for (f in F) if (!file.exists(f)) stop("Missing: ", f, "  (run 26d and 26e first)")
CT <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")

th <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom",
        panel.spacing = unit(1.1, "lines"))
save_both <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("saved", name, "\n")
}

# ---- 1. Predicted vs actual age -------------------------------------------------
pred <- read.csv(F$pred, stringsAsFactors = FALSE); a12 <- read.csv(F$a12, stringsAsFactors = FALSE)
pd <- pred[pred$included, ]
pd$group <- factor(ifelse(pd$dx == "Unaffected", "Unaffected", "Schizophrenia"), levels = c("Unaffected", "Schizophrenia"))
pd$cell_type <- factor(pd$cell_type, levels = CT)
lab <- a12[a12$group == "Unaffected", ]
lab$txt <- sprintf("Unaffected donors\nrho = %.2f, slope = %.2f per year\nn = %d", lab$rho, lab$slope, lab$n)
lab$cell_type <- factor(lab$cell_type, levels = CT)
f1 <- ggplot(pd, aes(age, pred, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 1.3, alpha = 0.75) +
  geom_text(data = lab, aes(x = 22, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 0, vjust = 1.15, size = 2.7, lineheight = 0.95) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_x_continuous(breaks = c(30, 50, 70, 90)) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.30))) +   # headroom so the text box clears the points
  scale_colour_manual(values = c(Unaffected = "#3B6FB6", Schizophrenia = "#E07B39")) +
  labs(title = "Ling et al. 2024: clock-predicted vs. actual age across adulthood",
       subtitle = "Dashed line: predicted = actual. Donors with at least 50 nuclei of the cell type.",
       x = "Age at death (years)", y = "Predicted age (years)", colour = NULL) + th
save_both(f1, "26f_figure_ling_predicted_vs_actual", 11, 4)

# ---- 2. Age windows ----------------------------------------------------------------
W <- read.csv(F$win, stringsAsFactors = FALSE)
w <- W[(W$dataset == "Ling" & W$group == "Unaffected") | W$dataset == "ROSMAP", ]
w$mid <- w$start + 10 + ifelse(w$dataset == "ROSMAP", 0.8, 0)
MEAS <- c("Spearman rho", "Age slope\n(predicted years per year)", "Mean absolute\nerror (years)")
mk <- function(m, e, lo, hi) data.frame(w[, c("dataset", "cell_type", "mid", "n", "complete", "age_sd")],
                                        measure = m, est = w[[e]], lo = w[[lo]], hi = w[[hi]])
lw <- rbind(mk(MEAS[1], "rho", "rho_boot_lo", "rho_boot_hi"), mk(MEAS[2], "slope", "slope_boot_lo", "slope_boot_hi"),
            mk(MEAS[3], "mae", "mae_boot_lo", "mae_boot_hi"))
lw <- lw[!is.na(lw$est), ]
lw$dataset <- factor(ifelse(lw$dataset == "Ling", "Ling, unaffected", "ROSMAP, no pathologic AD"),
                     levels = c("Ling, unaffected", "ROSMAP, no pathologic AD"))
lw$coverage <- factor(ifelse(lw$complete, "Complete window", "Incomplete window (< 3 donors in a 5-year quarter)"),
                      levels = c("Complete window", "Incomplete window (< 3 donors in a 5-year quarter)"))
lw$measure <- factor(lw$measure, levels = MEAS); lw$cell_type <- factor(lw$cell_type, levels = CT)
low <- min(lw$lo[lw$measure == MEAS[1]], na.rm = TRUE)           # lowest rho interval
y_lab <- low - 0.25
refl <- data.frame(measure = factor(c(MEAS[1], MEAS[2], MEAS[2]), levels = MEAS), y = c(0, 0, 1))
blank <- data.frame(measure = factor(MEAS[1], levels = MEAS), mid = 60, est = y_lab - 0.15)
nl <- lw[lw$measure == MEAS[1] & lw$dataset == "Ling, unaffected", ]
nl$txt <- sprintf("%d\n%.1f", nl$n, nl$age_sd)
f2 <- ggplot(lw, aes(mid, est, colour = dataset)) +
  geom_blank(data = blank, aes(mid, est), inherit.aes = FALSE) +
  geom_hline(data = refl, aes(yintercept = y), linetype = 2, colour = "grey70") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5) +
  geom_point(aes(shape = coverage), size = 2, fill = "white") +
  geom_text(data = nl, aes(x = mid, y = y_lab, label = txt), size = 2.1, lineheight = 0.9,
            colour = "grey30", show.legend = FALSE) +
  facet_grid(measure ~ cell_type, scales = "free_y", switch = "y") +
  scale_colour_manual(values = c("Ling, unaffected" = "#3B6FB6", "ROSMAP, no pathologic AD" = "#7F7F7F")) +
  scale_shape_manual(values = c(16, 21)) +
  scale_x_continuous(breaks = seq(40, 100, 10)) +
  labs(title = "Age tracking in 20-year windows (5-year steps)",
       subtitle = paste0("Points at window midpoints; bars: 95% donor-bootstrap intervals. Dashed lines: 0, and 1 for a perfectly calibrated slope.\n",
                         "Numbers under the rho points: Ling donors in the window (top) and their age SD in years (bottom)."),
       x = "Window midpoint (years)", y = NULL, colour = NULL, shape = NULL) +
  th + theme(strip.placement = "outside", legend.box = "vertical")
save_both(f2, "26f_figure_age_windows", 12, 8.3)

# ---- 3. Gene contributions ----------------------------------------------------------
GT <- read.csv(F$genes, stringsAsFactors = FALSE); PT <- read.csv(F$pairs, stringsAsFactors = FALSE)
CMP <- c("ROSMAP" = "Ling age vs ROSMAP Braak", "SEA-AD" = "Ling age vs SEA-AD Braak")
g2 <- rbind(data.frame(GT[, c("cell_type", "clock_gene")], x = 100 * GT$rosmap_share, y = 100 * GT$ling_share, coh = "ROSMAP"),
            data.frame(GT[, c("cell_type", "clock_gene")], x = 100 * GT$seaad_share, y = 100 * GT$ling_share, coh = "SEA-AD"))
g2 <- g2[!is.na(g2$x) & !is.na(g2$y), ]
st <- PT[PT$comparison %in% CMP, ]; st$coh <- names(CMP)[match(st$comparison, CMP)]
st$panel <- sprintf("%s: Ling age vs %s Braak\nrho = %.2f (%s genes); top-10 shared: %d",
                    st$cell_type, st$coh, st$spearman_rho, format(st$genes, big.mark = ","), st$top10_overlap)
lev <- st$panel[order(match(st$coh, names(CMP)), match(st$cell_type, CT))]
g2$panel <- factor(st$panel[match(paste(g2$cell_type, g2$coh), paste(st$cell_type, st$coh))], levels = lev)
g2$lab <- ""
for (p in levels(g2$panel)) {
  i <- which(g2$panel == p)
  pick <- i[unique(c(order(-g2$y[i])[1:4], order(-g2$x[i])[1:4]))]
  g2$lab[pick] <- g2$clock_gene[pick]
}
hl <- g2[g2$lab != "", ]
f3 <- ggplot(g2, aes(x, y)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(colour = "grey60", alpha = 0.5, size = 0.8) +
  geom_point(data = hl, colour = "#C0392B", size = 1.5) +
  (if (has_repel) ggrepel::geom_text_repel(data = hl, aes(label = lab), size = 2.4, max.overlaps = Inf,
                                           min.segment.length = 0, box.padding = 0.6, force = 3, seed = 1)
   else geom_text(data = hl, aes(label = lab), size = 2.4, vjust = -0.7, check_overlap = TRUE)) +
  facet_wrap(~ panel, nrow = 2, scales = "free") +
  labs(title = "Genes carrying the age slope in Ling vs. the Braak-stage effect in ROSMAP and SEA-AD",
       subtitle = "Each gene's share of the effect: mean clock weight x the gene's slope. Descriptive.",
       caption = paste0("Both axes use the same clock weights, so some overlap among leading genes is expected without shared biology.\n",
                        "The SEA-AD oligodendrocyte Braak effect is small (0.32 years per stage, 95% CI -0.88 to 1.51), so its gene shares are unstable."),
       x = "Share of the Braak-stage effect (%)", y = "Share of the Ling age slope (%)") +
  th + theme(strip.text = element_text(face = "bold", size = 8), plot.caption = element_text(hjust = 0, size = 8))
save_both(f3, "26f_figure_gene_contributions", 12.5, 7)
cat("\nSaved to:", OUT, "\n")
