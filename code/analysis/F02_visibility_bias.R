# ==============================================================================
# Attentive Asset Demand - exhibit F02 (Figure 2, fig:visibility_bias)
# File: code/analysis/F02_visibility_bias.R
# Purpose: single-stage price-slope bias and visibility across Lipper classes.
#   Panel A: per-class Stage-2 IV-PPML slope (held stocks) and single-stage IV-PPML
#            slope (full choice set), one row per class, region b0 >= 1 shaded.
#   Panel B: single-stage bias (single-stage minus Stage-2) against the Stage-1
#            logit slope on log ME, 45-degree line and OLS fit across classes.
#   Point estimates only: no error bars and no confidence band (house rule against
#   coefficient plots with error bars). The figure is a cross-class comparison of
#   estimates, which the per-class table in T06 also reports.
# Port of: code/06_fig_visibility_bias.R (read out/approachB_prop4_by_lipper.csv).
# Input: out/exhibits/T06_prop4_by_lipper.csv written by T06_prop4.R (run T06 first).
# Outputs: out/exhibits/F02_visibility_bias.pdf and .png (not paper/figures);
#   out/exhibits/F02_visibility_bias_numbers.csv.
# Changes vs the old script: paper-figures house style (theme_paper, Okabe-Ito blue
#   and vermillion with distinct markers); the OLS confidence ribbon of Panel B is
#   removed; class labels placed with ggrepel instead of hand-tuned nudges (the
#   class set and positions change with the full-universe estimates); classes
#   without a known long name are labelled by their Lipper code.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "lib", "paperfig.R"))
suppressPackageStartupMessages({ library(patchwork); library(ggrepel) })
EX <- "F02_visibility_bias"

f_in <- p_exh("T06_prop4_by_lipper.csv")
if (!file.exists(f_in)) stop("Missing ", f_in, " (run code/analysis/T06_prop4.R first)")
dt <- fread(f_in)
if (any(!dt$converged)) warning("Some Lipper classes have non-converged fits: ", paste(dt[converged == FALSE, lipper], collapse = ", "))

lipper_labels <- c(
  LCGE = "Large-Cap Growth", LCCE = "Large-Cap Core", LCVE = "Large-Cap Value",
  MLGE = "Multi-Cap Growth", MLCE = "Multi-Cap Core", MLVE = "Multi-Cap Value",
  MCGE = "Mid-Cap Growth", MCCE = "Mid-Cap Core", MCVE = "Mid-Cap Value",
  SCGE = "Small-Cap Growth", SCCE = "Small-Cap Core", SCVE = "Small-Cap Value",
  MTAG = "Multi-Cap Target", TK = "Science & Tech", EIEI = "Equity Income",
  H = "Health/Biotech", CS = "Consumer Services", NR = "Natural Resources",
  GNR = "Global Nat. Resources", UT = "Utilities", FS = "Financial Services",
  ID = "Industrials", EMN = "Equity Market Neutral", LSE = "Long/Short Equity",
  ABR = "Absolute Return")
dt[, label := fifelse(lipper %in% names(lipper_labels), lipper_labels[lipper], lipper)]
dt[, label_ord := factor(label, levels = dt[order(b0_1stage)]$label)]
r_val <- cor(dt$wedge, dt$alpha_s1)

# Figure palette shared with F03. Ink blue #1B365D = Stage-2 / two-stage (the model),
# burnt orange #C1662F = single-stage (the biased benchmark), greys for everything
# else. Chosen for a large lightness gap (L* 23 vs 53, so it survives grayscale print),
# colour-difference above 70 under deutan, protan and tritan simulation, and contrast
# on white of 12.1 and 4.0.
col_s2 <- "#1B365D"; col_1s <- "#C1662F"; col_ref <- "#8A94A1"; col_rule <- "#D3D8DE"; col_tint <- "#F7F0EA"
theme_set(theme_paper("full"))
x_hi <- max(1.2, ceiling(2 * max(dt$b0_1stage, dt$alpha_s1, dt$wedge)) / 2 + 0.05)
x_lo <- min(-0.05, min(dt$b0_stage2, dt$wedge, dt$alpha_s1) - 0.05)
brks <- seq(0, floor(x_hi), by = 0.5)

# ---- Panel A: per-class slopes, connected pairs ---------------------------------
lev <- c("Stage-2 (held stocks)", "Single-stage (with zeros)")
p_a <- ggplot(dt, aes(y = label_ord)) +
  annotate("rect", xmin = 1.0, xmax = x_hi, ymin = -Inf, ymax = Inf, fill = col_tint, colour = NA) +
  geom_vline(xintercept = 1, colour = col_ref, linewidth = lw(0.5), linetype = "22") +
  geom_segment(aes(x = b0_stage2, xend = b0_1stage, yend = label_ord), colour = col_rule, linewidth = lw(1.1)) +
  geom_point(aes(x = b0_stage2, colour = lev[1], shape = lev[1]), size = 1.5) +
  geom_point(aes(x = b0_1stage, colour = lev[2], shape = lev[2]), size = 1.6) +
  scale_colour_manual(name = NULL, values = setNames(c(col_s2, col_1s), lev), breaks = lev) +
  scale_shape_manual(name = NULL, values = setNames(c(16, 17), lev), breaks = lev) +
  scale_x_continuous(limits = c(x_lo, x_hi), breaks = brks, expand = c(0.01, 0)) +
  labs(x = expression("Price slope " * b[0]), y = NULL) +
  panel_label("A. Price slopes by Lipper class") +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03), legend.justification = c(1, 0),
        legend.background = element_blank(), legend.key = element_blank(), legend.text = element_text(size = 7.5),
        axis.text.y = element_text(size = 7),
        axis.ticks.y = element_blank(), axis.line.y = element_blank())

# ---- Panel B: bias against the Stage-1 visibility slope ---------------------------
# One series, so no legend, no fit line and no point labels (r is in the caption);
# the y-axis title sits horizontally above the panel.
p_b <- ggplot(dt, aes(x = alpha_s1, y = wedge)) +
  geom_abline(intercept = 0, slope = 1, colour = col_ref, linewidth = lw(0.6), linetype = "22") +
  geom_point(colour = "#3D4652", size = 1.6, alpha = 0.8) +
  annotate("text", x = 2.05, y = 2.4, label = "45-degree line", hjust = 1, vjust = 0.5,
           colour = col_ref, size = fs(7.5)) +
  scale_x_continuous(limits = c(x_lo, x_hi), breaks = brks, expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(x_lo, x_hi), breaks = brks, expand = c(0.01, 0)) +
  labs(x = expression("Stage-1 visibility slope " * hat(alpha)[lme]), y = NULL,
       subtitle = expression("Single-stage bias " * tilde(b)[0] - hat(b)[0])) +
  panel_label("B. Visibility slope and single-stage bias") +
  theme(plot.subtitle = element_text(size = 8, colour = paper_axis_colour, hjust = 0, margin = margin(b = 4)),
        plot.title.position = "plot")

fig <- p_a + plot_spacer() + p_b + plot_layout(widths = c(1.1, 0.12, 1)) & theme(plot.margin = margin(4, 8, 2, 2))
out <- save_fig(fig, p_exh(EX), target = "full", width = 6.5, height = 3.8)
cat("Saved:", out, sep = "\n")

ols <- coef(lm(wedge ~ alpha_s1, data = dt))
save_numbers(EX, data.table(
  key_ = c("n_classes", "corr_wedge_alpha", "ols_intercept", "ols_slope", "n_1s_ge1", "s2_min", "s2_max", "max_1s"),
  value = c(nrow(dt), r_val, ols[[1]], ols[[2]], sum(dt$b0_1stage >= 1), min(dt$b0_stage2), max(dt$b0_stage2), max(dt$b0_1stage)),
  old_value = c(15, 0.974, NA, NA, 8, -0.01, 0.22, 2.82),
  note = c("caption: 15 classes", "caption: r = 0.974", "", "", "text: eight of fifteen", "text: -0.01 to 0.22", "",
           "text: 2.82 Large-Cap Growth")))
