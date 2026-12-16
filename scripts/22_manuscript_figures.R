# =============================================================================
# 22_manuscript_figures.R
# =============================================================================
# Manuscript figures from saved outputs (nothing is re-run). About 1-2 minutes.
#   Figure 2   Co-pathology: age-gap estimates before (Model 0) and after
#              (Model 1) adjustment for TDP-43/LATE and Lewy body pathology
#   Figure 3   Astrocyte clock genes: (A) leading genes in each cohort,
#              (B) cumulative share of the Braak-stage effect by gene rank
#   Figure S1  SEA-AD cell labels: mean marker-set expression by label
#   Figure S2  ROSMAP predictions, name-matched vs ID-matched clock genes
# Saves PDF + PNG (300 dpi) to F:/SEA_AD_Aging_Clock/outputs/22_manuscript_figures/
# and prints the plotted numbers so they can be checked against the text.
# HOW TO RUN: click Source. Paste everything from "==== PLOTTED NUMBERS" down.
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
suppressPackageStartupMessages(library(patchwork))
options(width = 160)

SO  <- "F:/SEA_AD_Aging_Clock/outputs"
ROS <- "F:/scentropy/ROSMAP/outputs"
FILES <- list(
  cop   = file.path(SO, "20_copathology", "20_copathology_models.csv"),
  t8    = file.path(SO, "17_pooled_rerun", "17_T8_contributions_both_cohorts.csv"),
  lib   = file.path(SO, "15b_donor_profiles_relabeled", "per_library"))
for (nm in names(FILES)) if (!file.exists(FILES[[nm]])) stop("Missing: ", FILES[[nm]])
OUT <- file.path(SO, "22_manuscript_figures"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CELLS <- c("Astrocytes", "Microglia", "Oligodendrocytes", "OPCs")
COH   <- c(ROSMAP = "#3B6FB6", "SEA-AD" = "#E07B39")
th <- theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom")
save_both <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
fe <- function(b, se) { w <- 1 / se^2; e <- sum(w * b) / sum(w); s <- sqrt(1 / sum(w))
  c(est = e, lo = e - 1.96 * s, hi = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }

# ---- Figure 2: co-pathology ---------------------------------------------------------
cop <- read.csv(FILES$cop, stringsAsFactors = FALSE)
pooled <- do.call(rbind, lapply(split(cop, paste(cop$cell_type, cop$measure)), function(x) {
  if (nrow(x) != 2) return(NULL)
  a <- fe(x$m0_beta, x$m0_se); b <- fe(x$m1_beta, x$m1_se)
  data.frame(cohort = "Pooled", cell_type = x$cell_type[1], measure = x$measure[1],
             m0_beta = a[["est"]], m0_lo = a[["lo"]], m0_hi = a[["hi"]],
             m1_beta = b[["est"]], m1_lo = b[["lo"]], m1_hi = b[["hi"]], m1_p = b[["p"]],
             kept_pct = 100 * b[["est"]] / a[["est"]], stringsAsFactors = FALSE)
}))
M0 <- "Model 0: main model"; M1 <- "Model 1: + TDP-43/LATE-NC and Lewy body"
both <- rbind(cop[, c("cohort", "cell_type", "measure", "m0_beta", "m0_lo", "m0_hi", "m1_beta", "m1_lo", "m1_hi")],
              pooled[, c("cohort", "cell_type", "measure", "m0_beta", "m0_lo", "m0_hi", "m1_beta", "m1_lo", "m1_hi")])
long <- rbind(data.frame(both[, 1:3], model = M0, est = both$m0_beta, lo = both$m0_lo, hi = both$m0_hi),
              data.frame(both[, 1:3], model = M1, est = both$m1_beta, lo = both$m1_lo, hi = both$m1_hi))
long$model <- factor(long$model, levels = c(M0, M1))
long$y <- (4 - match(long$cohort, c("ROSMAP", "SEA-AD", "Pooled"))) + ifelse(long$model == M0, 0.15, -0.15)
MEAS <- c("Pathologic AD (years)", "Per Braak stage (years)")
MLAB <- c("Age gap, pathologic AD vs. not (years)", "Age gap per Braak stage (years)")
long$cell_type <- factor(long$cell_type, levels = CELLS)
long$measure <- factor(long$measure, levels = MEAS, labels = MLAB)
kept <- data.frame(cell_type = factor(pooled$cell_type, levels = CELLS),
                   measure = factor(pooled$measure, levels = MEAS, labels = MLAB),
                   y = 1, label = sprintf("%.0f%% kept", pooled$kept_pct))
f2 <- ggplot(long, aes(est, y, colour = model)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.55, ymax = 1.45, fill = "grey94") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 0.6) +
  geom_point(aes(shape = model), size = 2.2, fill = "white") +
  geom_text(data = kept, aes(x = Inf, y = y, label = label), inherit.aes = FALSE,
            hjust = 1.05, vjust = -1.1, size = 2.8, colour = "grey25") +
  facet_grid(cell_type ~ measure, scales = "free_x") +
  scale_y_continuous(breaks = 1:3, labels = c("Pooled", "SEA-AD", "ROSMAP"), limits = c(0.5, 3.5)) +
  scale_colour_manual(values = setNames(c("grey45", "#C0392B"), c(M0, M1))) +
  scale_shape_manual(values = setNames(c(21, 16), c(M0, M1))) +
  labs(x = "Estimate (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  th + theme(panel.spacing.y = unit(0.9, "lines"))
save_both(f2, "Figure2_copathology", 9, 8.5)

# ---- Figure 3: astrocyte genes ---------------------------------------------------------
t8 <- read.csv(FILES$t8, stringsAsFactors = FALSE)
newer <- !is.na(t8$seaad_name) & t8$seaad_name != t8$gene & !grepl("^ENSG", t8$seaad_name)
t8$label <- ifelse(newer, paste0(t8$gene, " / ", t8$seaad_name), t8$gene)
topR <- head(t8$gene[order(-t8$rosmap_share)], 10)
topS <- head(t8$gene[order(-t8$seaad_share)], 10)
shared <- intersect(topR, topS)
sel <- t8[t8$gene %in% union(topR, topS), ]
sel$label <- ifelse(sel$gene %in% shared, paste0(sel$label, " *"), sel$label)
sel$mean_share <- rowMeans(cbind(sel$rosmap_share, sel$seaad_share), na.rm = TRUE)
lev <- sel$label[order(sel$mean_share)]
bars <- rbind(data.frame(label = sel$label, cohort = "ROSMAP", share = 100 * sel$rosmap_share),
              data.frame(label = sel$label, cohort = "SEA-AD", share = 100 * sel$seaad_share))
bars$label <- factor(bars$label, levels = lev)
bars$cohort <- factor(bars$cohort, levels = c("SEA-AD", "ROSMAP"))
f3a <- ggplot(bars, aes(label, share, fill = cohort)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, na.rm = TRUE) +
  coord_flip() +
  scale_fill_manual(values = COH, breaks = c("ROSMAP", "SEA-AD")) +
  labs(x = NULL, y = "Share of the astrocyte clock's Braak-stage effect (%)", fill = NULL,
       title = "A   Leading genes in each cohort",
       subtitle = "Each cohort's top 10 genes; * = in both top 10s") + th
cum_tab <- function(sh, cohort) {
  s <- sort(sh[!is.na(sh)], decreasing = TRUE)
  data.frame(rank = seq_along(s), cum = 100 * cumsum(s), cohort = cohort)
}
cc <- rbind(cum_tab(t8$rosmap_share, "ROSMAP"), cum_tab(t8$seaad_share, "SEA-AD"))
n50 <- tapply(seq_len(nrow(cc)), cc$cohort, function(i) cc$rank[i][which(cc$cum[i] >= 50)[1]])
ng  <- tapply(cc$rank, cc$cohort, max)
cc <- cc[cc$rank <= 20, ]
pts <- data.frame(cohort = names(n50), rank = as.numeric(n50), cum = 50)
note <- sprintf("Half of the net effect:\n%s",
                paste(sprintf("%s %d of %s genes", names(n50), as.integer(n50),
                              format(as.integer(ng[names(n50)]), big.mark = ",")), collapse = "\n"))
f3b <- ggplot(cc, aes(rank, cum, colour = cohort)) +
  geom_hline(yintercept = 50, linetype = 2, colour = "grey60") +
  geom_hline(yintercept = 100, linetype = 3, colour = "grey40") +
  annotate("text", x = 20, y = 100, label = "net effect (100%)", hjust = 1, vjust = -0.5,
           size = 3, colour = "grey30") +
  geom_segment(data = pts, aes(x = rank, xend = rank, y = 0, yend = cum), linetype = 3,
               show.legend = FALSE) +
  geom_step(linewidth = 0.8) +
  geom_point(data = pts, size = 2.4, show.legend = FALSE) +
  annotate("text", x = 20, y = 8, label = note, hjust = 1, vjust = 0, size = 3.1, colour = "grey20") +
  scale_colour_manual(values = COH) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Genes, ranked by contribution", y = "Cumulative share of the net Braak-stage effect (%)",
       colour = NULL, title = "B   A few genes carry half the signal",
       subtitle = "Above 100% because other genes push the clock the other way") + th
f3 <- f3a + f3b + plot_layout(widths = c(1.35, 1))
save_both(f3, "Figure3_astrocyte_genes", 12, 6)

# ---- Figure S1: SEA-AD marker check ---------------------------------------------------
MARKERS <- list(Ast = c("AQP4", "SLC1A2", "ALDH1L1", "FGFR3", "SLC4A4"),
                Mic = c("P2RY12", "CSF1R", "CX3CR1", "DOCK8", "APBB1IP"),
                Oli = c("MOBP", "PLP1", "ST18", "MOG", "OPALIN"),
                Opc = c("PDGFRA", "VCAN", "CSPG4", "PCDH15"),
                Neu = c("SNAP25", "RBFOX3", "SYT1", "SLC17A7", "GAD1", "GAD2"),
                Vasc = c("CLDN5", "FLT1", "PDGFRB", "DCN"))
NICE <- c(Ast = "Astrocytes", Mic = "Microglia", Oli = "Oligodendrocytes", Opc = "OPCs",
          Neu = "Neurons", Vasc = "Vascular", Ambiguous = "Ambiguous")
ms <- NULL; lc <- NULL
for (f in list.files(FILES$lib, "\\.rds$", full.names = TRUE)) {
  r <- readRDS(f)
  ms <- if (is.null(ms)) r$marker_sums else ms + r$marker_sums
  lc <- if (is.null(lc)) r$label_counts else lc + r$label_counts
}
mm <- sweep(ms, 2, pmax(lc, 1), "/")
sm <- t(vapply(names(MARKERS), function(s) colMeans(mm[intersect(MARKERS[[s]], rownames(mm)), , drop = FALSE]),
               numeric(ncol(mm))))
hm <- as.data.frame(as.table(sm)); names(hm) <- c("set", "label", "value")
hm$set <- factor(NICE[as.character(hm$set)], levels = rev(NICE[names(MARKERS)]))
col_lab <- sprintf("%s\n(%s)", NICE[colnames(sm)], trimws(format(as.integer(lc[colnames(sm)]), big.mark = ",")))
hm$label <- factor(col_lab[match(hm$label, colnames(sm))], levels = col_lab)
fs1 <- ggplot(hm, aes(label, set, fill = value)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 3) +
  scale_fill_gradient(low = "white", high = "#3B6FB6", name = "Mean\nexpression") +
  labs(x = "Label assigned (number of nuclei)", y = "Marker set") +
  theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 12),
                                        axis.text.x = element_text(size = 8.5))
save_both(fs1, "FigureS1_SEAAD_label_check", 10, 5)

# (The earlier name-vs-ID comparison figure was removed; it needed the original name-matched outputs.)

# ---- Plotted numbers ----------------------------------------------------------------------
cat("\n==== PLOTTED NUMBERS ====\n")
cat("Figure 2, pooled (Model 0 -> Model 1, % kept):\n")
for (i in seq_len(nrow(pooled))) cat(sprintf("  %-17s %-24s %5.2f [%5.2f, %5.2f] -> %5.2f [%5.2f, %5.2f]  p=%.2g  %3.0f%%\n",
  pooled$cell_type[i], pooled$measure[i], pooled$m0_beta[i], pooled$m0_lo[i], pooled$m0_hi[i],
  pooled$m1_beta[i], pooled$m1_lo[i], pooled$m1_hi[i], pooled$m1_p[i], pooled$kept_pct[i]))
cat("\nFigure 3A genes (share %, ROSMAP | SEA-AD):\n")
o <- sel[order(-sel$mean_share), ]
for (i in seq_len(nrow(o))) cat(sprintf("  %-26s %6.1f | %6.1f\n", o$label[i], 100 * o$rosmap_share[i], 100 * o$seaad_share[i]))
cat("\nFigure 3B: genes for 50% of the Braak effect:", paste(sprintf("%s %d of %d", names(n50), as.integer(n50), as.integer(ng[names(n50)])), collapse = "; "), "\n")
cat("\nFigure S1: own-label value vs largest other label, per marker set:\n")
for (s in names(MARKERS)) { v <- sm[s, ]; own <- v[[s]]; oth <- max(v[setdiff(names(v), c(s, "Ambiguous"))])
  cat(sprintf("  %-17s own %.2f | largest other cell type %.2f\n", NICE[[s]], own, oth)) }
cat("\nFigure S2:\n"); print(rs[, c("cell", "r", "shift", "n")], row.names = FALSE)
cat("\nSaved to:", OUT, "\n")
