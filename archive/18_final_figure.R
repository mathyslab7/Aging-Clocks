# =============================================================================
# 18_final_figure.R
# =============================================================================
# Summary figure from scripts 16-17 (under a minute):
#   A  SEA-AD: clock-predicted vs actual age, per cell type
#   B  Age tracking in donors without pathologic AD: ROSMAP, SEA-AD, pooled
#   C  Age gap with pathologic AD: ROSMAP, SEA-AD, pooled
#   D  Age gap per Braak stage: ROSMAP, SEA-AD, pooled
#   E  Astrocyte clock: each gene's share of the Braak signal, ROSMAP vs SEA-AD
# Layout: A on top, then B | C, then D | E (reading order). One shared cohort legend.
# Only cell types that passed the missing-gene gate are shown.
# Saves final_figure.pdf / .png (300 dpi) and each panel separately.
# HOW TO RUN: click Source.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
suppressPackageStartupMessages(library(patchwork))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

SEA_DIR <- "F:/SEA_AD_Aging_Clock/outputs"
R16 <- file.path(SEA_DIR, "16_clock_results")
R17 <- file.path(SEA_DIR, "17_checks_pooled_sensitivity")
OUT <- file.path(SEA_DIR, "18_final_figure")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
need <- c(file.path(R16, c("16_gate.csv", "16_donor_predictions.csv")),
          file.path(R17, c("17_pooled_T9.csv", "17_T8_contributions_both_cohorts.csv")))
for (f in need) if (!file.exists(f)) stop("Missing: ", f, " (run scripts 16 and 17 first)")
gate <- read.csv(need[1], stringsAsFactors = FALSE)
pa   <- read.csv(need[2], stringsAsFactors = FALSE)
pool <- read.csv(need[3], stringsAsFactors = FALSE)
t8   <- read.csv(need[4], stringsAsFactors = FALSE)

CT_ORDER <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
tested <- intersect(CT_ORDER, gate$cell_type[gate$gate != "FAIL"])
if (!length(tested)) stop("No cell type passed the gate.")
COH  <- c(ROSMAP = "#3B6FB6", "SEA-AD" = "#E07B39", Pooled = "black")
SHP  <- c(ROSMAP = 16, "SEA-AD" = 16, Pooled = 18)
OFFS <- c(ROSMAP = 0.22, "SEA-AD" = 0, Pooled = -0.22)
GRP  <- c("Reference donors, age 29-50" = "#1B9E77", "No pathologic AD" = "grey40",
          "Pathologic AD" = "#C0392B")
th <- theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

# ---- A. Predicted vs actual age (SEA-AD) ---------------------------------------
pa <- pa[pa$cell_type %in% tested, ]
pa$cell_type <- factor(pa$cell_type, levels = tested)
pa$group <- factor(ifelse(pa$dataset == "Reference", names(GRP)[1],
                   ifelse(pa$path_AD %in% 1, names(GRP)[3], names(GRP)[2])), levels = names(GRP))
pa$age_plot <- ifelse(pa$age_raw == "90+", 92, suppressWarnings(as.numeric(pa$age_raw)))
set.seed(1)
pA <- ggplot(pa, aes(age_plot, pred, colour = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey70") +
  geom_point(position = position_jitter(width = 0.7, height = 0), size = 1.6, alpha = 0.8) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_colour_manual(values = GRP) +
  scale_x_continuous(breaks = c(30, 50, 70, 92), labels = c("30", "50", "70", "90+")) +
  labs(title = "A   SEA-AD: clock-predicted vs. actual age", x = "Age at death (years)",
       y = "Predicted age (years)", colour = NULL,
       subtitle = "Dashed line: predicted = actual. Donors aged 90 or older (age reported as 90+) are plotted together.") +
  th + theme(legend.position = "bottom")

# ---- helper for horizontal cohort-by-cell-type estimates ----------------------
lev <- rev(tested)
place <- function(d) {
  d$cohort <- factor(d$cohort, levels = names(COH))
  d$y <- match(d$cell_type, lev) + unname(OFFS[as.character(d$cohort)])
  d
}
est_layers <- function() list(
  geom_segment(aes(x = ci_low, xend = ci_high, yend = y), linewidth = 0.6),
  geom_point(aes(shape = cohort), size = 2.2),
  scale_colour_manual(values = COH, drop = FALSE),
  scale_shape_manual(values = SHP, drop = FALSE),
  scale_y_continuous(breaks = seq_along(lev), labels = lev, limits = c(0.5, length(lev) + 0.5)),
  labs(y = NULL, colour = NULL, shape = NULL))

# ---- B. Age tracking (rho) ------------------------------------------------------
b <- place(pool[pool$test == "Age tracking (rho)" & pool$cell_type %in% tested, ])
pB <- ggplot(b, aes(x = est, y = y, colour = cohort)) +
  annotate("rect", xmin = 0.24, xmax = 0.57, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  est_layers() +
  labs(title = "B   Age tracking without pathologic AD",
       subtitle = "Grey band: range expected for a working clock",
       x = "Spearman rho, predicted vs. actual age") +
  th

# ---- C, D. Pathology effects (two panels) -------------------------------------
path_panel <- function(test, title, xlab) {
  d <- place(pool[pool$test == test & pool$cell_type %in% tested, ])
  ggplot(d, aes(x = est, y = y, colour = cohort)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
    est_layers() + labs(title = title, x = xlab) + th
}
pC <- path_panel("Pathologic AD (years)", "C   Age gap with pathologic AD",
                 "Age gap, pathologic AD vs. not (years, 95% CI)")
pD <- path_panel("Per Braak stage (years)", "D   Age gap per Braak stage",
                 "Age gap per Braak stage (years, 95% CI)")

# ---- E. Astrocyte gene contributions ---------------------------------------------
t8b <- t8[!is.na(t8$seaad_share) & !is.na(t8$rosmap_share), ]
t8b$s_pct <- 100 * t8b$seaad_share; t8b$r_pct <- 100 * t8b$rosmap_share
lab_genes <- unique(c(head(t8b$gene[order(-t8b$seaad_share)], 6),
                      head(t8b$gene[order(-t8b$rosmap_share)], 6)))
renamed <- !is.na(t8b$seaad_name) & t8b$seaad_name != t8b$gene & !grepl("^ENSG", t8b$seaad_name)
t8b$lab <- ifelse(t8b$gene %in% lab_genes,
                  ifelse(renamed, paste0(t8b$seaad_name, " (", t8b$gene, ")"), t8b$gene), "")
rho8 <- suppressWarnings(cor(t8b$seaad_share, t8b$rosmap_share, method = "spearman"))
hl <- t8b[t8b$lab != "", ]
pE <- ggplot(t8b, aes(r_pct, s_pct)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(colour = "grey60", alpha = 0.5, size = 1) +
  geom_point(data = hl, colour = "#C0392B", size = 1.9) +
  (if (has_repel) ggrepel::geom_text_repel(data = hl, aes(label = lab), size = 3, max.overlaps = 30,
                                           min.segment.length = 0)
   else geom_text(data = hl, aes(label = lab), size = 3, vjust = -0.7, check_overlap = TRUE)) +
  labs(title = "E   Astrocyte clock: genes carrying the Braak signal",
       subtitle = sprintf("Spearman rho = %.2f across %s genes in both cohorts", rho8,
                          format(nrow(t8b), big.mark = ",")),
       x = "ROSMAP: share of Braak effect (%)", y = "SEA-AD: share of Braak effect (%)") + th

# ---- Assemble and save ------------------------------------------------------------
lower <- ((pB | pC) / (pD | pE)) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
fig <- pA / lower + plot_layout(heights = c(1, 2.1))
ggsave(file.path(OUT, "final_figure.pdf"), fig, width = 12, height = 14)
ggsave(file.path(OUT, "final_figure.png"), fig, width = 12, height = 14, dpi = 300)
panels <- list(A_predicted_vs_actual_age = list(pA, 11, 4.5), B_age_tracking = list(pB, 6, 4.5),
               C_pathologic_AD = list(pC, 6, 4.5), D_braak = list(pD, 6, 4.5),
               E_astrocyte_genes = list(pE, 6, 5))
for (nm in names(panels)) {
  p <- panels[[nm]]
  ggsave(file.path(OUT, paste0("panel_", nm, ".png")), p[[1]] + theme(legend.position = "bottom"),
         width = p[[2]], height = p[[3]], dpi = 300)
  ggsave(file.path(OUT, paste0("panel_", nm, ".pdf")), p[[1]] + theme(legend.position = "bottom"),
         width = p[[2]], height = p[[3]])
}
cat("Cell types shown:", paste(tested, collapse = ", "), "\n")
if (!has_repel) cat("(Gene labels in panel E may overlap; install.packages(\"ggrepel\") for cleaner labels.)\n")
cat("Saved to:", OUT, "\n")
