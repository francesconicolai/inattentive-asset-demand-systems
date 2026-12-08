# ==============================================================================
# Attentive Asset Demand - exhibit F03 (Figure 3, fig:horizon_mult)
# File: code/analysis/F03_horizon_mult.R
# Purpose: median US-stock market-clearing price multiplier M(h) = 1/E(h) by
#   shock horizon h = 1..20 quarters (exact two-state cohort recursion), with the
#   95% Krinsky-Robb band, against the single-stage KY19 multiplier (with its
#   band), the Stage-2 intensive multiplier and the stationary multiplier.
#   This is a model-implied multiplier path, not a coefficient plot.
# Port of: the Figure 3 block of code/29_section6_fixed1k_counterfactuals.R
#   (old output paper/figures/fig_counterfactuals.pdf).
# Inputs: p_res("T10_cf2.rds") (run T10_cf2.R first). No data reads.
# Outputs: out/exhibits/F03_horizon_mult.pdf and .png (paper-figures house style,
#   full width 6.5 x 4.0 in), AAD_WORK/results/F03_horizon_mult.rds (the plotted
#   data), out/exhibits/F03_horizon_mult.csv, out/exhibits/F03_horizon_mult_numbers.csv.
# rds structure: list(h_df = data.table(h, E, M, lo, hi), refs = data.table(line, M, lo, hi)).
# Changes vs old script 29:
#   - Same parameter set as Tables 9-10 and Section 6.2 (Table 8 exact-cutoff fit),
#     exact cohort path (old 29: geometric interpolation on the linear-cutoff fit),
#     so the figure, Table 10 and Section 6.2 quote one M(4) and one M(20).
#   - House style from the paper-figures skill (paperfig.R); the old figure used a
#     project copy of the same helpers. Lines are labelled directly; no title in
#     the image; colour paired with line type.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "lib", "paperfig.R"))
suppressMessages(library(ggplot2))
EX <- "F03_horizon_mult"

r10 <- readRDS(p_res("T10_cf2.rds"))
h_df <- copy(r10$h_df)
ky_M <- r10$M_1s; ky_lo <- r10$M_1s_lo; ky_hi <- r10$M_1s_hi
s2_M <- r10$M_s2; lr_M <- r10$M_lr
refs <- data.table(line = c("KY19 single-stage", "Stage-2 intensive", "Stationary (two-stage LR)"),
                   M = c(ky_M, s2_M, lr_M), lo = c(ky_lo, NA, NA), hi = c(ky_hi, NA, NA))

theme_set(theme_paper("full", grid = TRUE))
# Figure palette shared with F02: ink blue = two-stage, burnt orange = single-stage
# KY19, greys = references (see F02 for why these two colours).
col_2s <- "#1B365D"; col_ky <- "#C1662F"; col_ref <- "#8A94A1"
has_lr <- is.finite(lr_M) && lr_M > 0
y_lo <- min(1.0, s2_M * 0.95, min(h_df$lo, na.rm = TRUE) * 0.95)
y_hi <- max(h_df$hi, ky_hi, if (has_lr) lr_M else NA, na.rm = TRUE) * 1.04
# direct labels in the right margin, at the level of each line's right end
ends <- data.table(y = c(h_df[h == max(h), M], ky_M, s2_M, if (has_lr) lr_M),
                   txt = c(sprintf("Two-stage M(h)\n%.2f at 5 years", h_df[h == max(h), M]),
                           sprintf("Single-stage KY19\n%.2f", ky_M), sprintf("Stage-2 intensive\n%.2f", s2_M),
                           if (has_lr) sprintf("Stationary limit\n%.2f", lr_M)),
                   col = c(col_2s, col_ky, col_ref, if (has_lr) col_ref),
                   face = c("bold", "plain", "plain", if (has_lr) "plain"))
p <- ggplot(h_df, aes(x = h, y = M)) +
  annotate("rect", xmin = 1, xmax = 20, ymin = ky_lo, ymax = ky_hi, fill = col_ky, alpha = 0.09) +
  geom_hline(yintercept = ky_M, colour = col_ky, linewidth = lw(0.9), linetype = "52") +
  geom_hline(yintercept = s2_M, colour = col_ref, linewidth = lw(0.8), linetype = "13") +
  band(aes(ymin = lo, ymax = hi), fill = col_2s) +
  geom_line(colour = col_2s, linewidth = lw(1.5)) +
  annotate("text", x = 20.6, y = ends$y, label = ends$txt, hjust = 0, vjust = 0.5, lineheight = 0.9,
           colour = ends$col, fontface = ends$face, size = fs(7.5)) +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16, 20), labels = c("1q", "1y", "2y", "3y", "4y", "5y"),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = lab_comma(1), breaks = seq(1, 3, by = 0.5)) +
  coord_cartesian(ylim = c(y_lo, y_hi), xlim = c(1, 20), clip = "off") +
  labs(x = "Horizon of a persistent supply shock", y = NULL, subtitle = "Median price multiplier M(h)") +
  theme(plot.margin = margin(6, 92, 4, 4), plot.title.position = "plot",
        plot.subtitle = element_text(size = 8, colour = paper_axis_colour, hjust = 0, margin = margin(b = 4)), panel.grid.major.y = element_line(colour = "#ECEEF1", linewidth = lw(0.4)))
if (has_lr && lr_M < y_hi) p <- p + geom_hline(yintercept = lr_M, colour = col_ref, linewidth = lw(0.7), linetype = "13")
save_fig(p, p_exh(EX), target = "full", height = 3.7)

save_exhibit(EX, h_df, list(h_df = h_df, refs = refs))
o29 <- if (file.exists(file.path(OLD_WORK, "res_29_cf_fixed1k.rds"))) readRDS(file.path(OLD_WORK, "res_29_cf_fixed1k.rds")) else NULL
oh <- function(hh) if (is.null(o29)) NA_real_ else o29$h_df$M[o29$h_df$h == hh]
save_numbers(EX, data.table(
  key_ = c("M_h1", "M_h4", "M_h8", "M_h20", "M_lr", "M_ky19", "M_ky19_ci_lo", "M_ky19_ci_hi", "M_s2", "h_cross_ky19",
          "M_h4_text62", "M_h20_text62"),
  value = c(h_df[h == 1, M], h_df[h == 4, M], h_df[h == 8, M], h_df[h == 20, M], lr_M, ky_M, ky_lo, ky_hi, s2_M,
            r10$h_cross, h_df[h == 4, M], h_df[h == 20, M]),
  old_value = c(oh(1), oh(4), oh(8), oh(20), 4.26, 2.47, 2.19, 2.81, 1.45, 9, 1.87, 3.40),
  note = c("Fig 3 caption / Sec 6.2 / intro", "Fig 3 caption '1.88 at one year' (old 29 interpolation)",
           "old_value = old 29 figure path; Sec 6.2 / intro / conclusion quoted 2.32 (old 35 exact path)", "Fig 3 caption '3.46 at 20 quarters' (old 29)",
           "stationary dotted line", "dashed red line", "red band", "red band", "lower dotted line",
           "text: 'crosses the one-stage benchmark near nine quarters'",
           "same object as M_h4; old Sec 6.2 / intro / conclusion quoted 1.87 (old 35 exact path)",
           "same object as M_h20; old Sec 6.2 quoted 3.40 (old 35 exact path)")))
cat("F03 done:", p_exh(paste0(EX, ".pdf")), "\n")
