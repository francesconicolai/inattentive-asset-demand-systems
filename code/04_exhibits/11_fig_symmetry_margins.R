# ==============================================================================
# 11_fig_symmetry_margins.R
# Figure 1: Extensive-vs-intensive cross-price symmetry contrast across
#           G = 5 quintiles, G = 10 deciles, and G = 4 robustness partitions.
# Reads:    out/m4_symmetry_G4_G5_G10.csv
# Writes:   paper/figures/fig_symmetry_margins.{pdf,png}
# ==============================================================================

source("code/00_config.R")
paperfig_path <- if (file.exists("code/lib/paperfig.R")) {
  "code/lib/paperfig.R"
} else {
  "replication_package/code/lib/paperfig.R"
}
source(paperfig_path)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

dt <- fread(p_out("m4_symmetry_G4_G5_G10.csv"))

spec_order <- c(
  "ME_Quintiles_G5",
  "ME_Deciles_G10",
  "IBES_Quintiles_G5",
  "IBES_Deciles_G10",
  "ME_Quartiles_G4",
  "IBES_Quartiles_G4",
  "Size_x_BM_2x2_G4"
)
spec_labels <- c(
  ME_Quintiles_G5   = "ME quintiles (G=5)",
  ME_Deciles_G10    = "ME deciles (G=10)",
  IBES_Quintiles_G5 = "IBES quintiles (G=5)",
  IBES_Deciles_G10  = "IBES deciles (G=10)",
  ME_Quartiles_G4   = "ME quartiles (G=4)",
  IBES_Quartiles_G4 = "IBES quartiles (G=4)",
  Size_x_BM_2x2_G4  = "Size x BM 2x2 (G=4)"
)

dt[, spec_lbl := factor(spec_labels[spec], levels = rev(spec_labels[spec_order]))]
dt[, margin_lbl := factor(
  fifelse(margin == "Ext_N_held", "Extensive: counts",
  fifelse(margin == "Ext_N_entry", "Extensive: entries",
          "Intensive: continuing weights")),
  levels = c("Extensive: counts", "Extensive: entries", "Intensive: continuing weights")
)]
dt[, neg_log10_p := -log10(pmax(p_wald, 1e-6))]

cols <- c(
  "Extensive: counts"             = unname(paper_palette["vermillion"]),
  "Extensive: entries"            = unname(paper_palette["orange"]),
  "Intensive: continuing weights" = unname(paper_palette["blue"])
)
shps <- c(
  "Extensive: counts"             = 16,
  "Extensive: entries"            = 17,
  "Intensive: continuing weights" = 15
)

theme_set(theme_paper("full", grid = FALSE))

# Panel A: Omnibus Joint Wald test (-log10 p-value, labeled with p-values)
p_breaks <- c(1.0, 0.50, 0.10, 0.05, 0.01, 0.003)
pA <- ggplot(dt, aes(x = neg_log10_p, y = spec_lbl, colour = margin_lbl, shape = margin_lbl)) +
  geom_hline(yintercept = 3.5, colour = paper_grid_colour, linewidth = lw(0.6), linetype = "solid") +
  geom_vline(xintercept = -log10(0.05), colour = paper_ref_colour, linewidth = lw(0.7), linetype = "42") +
  geom_point(position = position_dodge(width = 0.42), size = 2.4) +
  annotate("text", x = -log10(0.05) + 0.05, y = 7.35, label = "5% threshold",
           hjust = 0, colour = paper_ref_colour, size = fs(7.5)) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = shps) +
  scale_x_continuous(
    breaks = -log10(p_breaks),
    labels = c("1.00", "0.50", "0.10", "0.05", "0.01", "0.003"),
    limits = c(0, 2.75),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  labs(
    title = "A. Omnibus Wald test (p-value, log scale)",
    x = "Joint Wald p-value (right = stronger rejection)",
    y = NULL
  ) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(t = 2),
    axis.text.y = element_text(size = 8),
    panel.grid.major.x = element_line(colour = paper_grid_colour, linewidth = lw(0.35))
  )

# Panel B: Directional asymmetry t-statistic (upper-minus-lower d_gh)
pB <- ggplot(dt, aes(x = t_mean, y = spec_lbl, colour = margin_lbl, shape = margin_lbl)) +
  geom_hline(yintercept = 3.5, colour = paper_grid_colour, linewidth = lw(0.6), linetype = "solid") +
  geom_vline(xintercept = 0, colour = paper_axis_colour, linewidth = lw(0.55), linetype = "solid") +
  geom_vline(xintercept = -1.96, colour = paper_ref_colour, linewidth = lw(0.65), linetype = "42") +
  geom_point(position = position_dodge(width = 0.42), size = 2.4) +
  annotate("text", x = -2.02, y = 7.35, label = "-1.96",
           hjust = 1, colour = paper_ref_colour, size = fs(7.5)) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = shps) +
  scale_x_continuous(
    breaks = c(-3, -2, -1, 0, 1),
    limits = c(-3.0, 1.35),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "B. Directional asymmetry t-statistic",
    x = "Mean asymmetry t-stat (Theorem 1 < 0)",
    y = NULL
  ) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(colour = paper_grid_colour, linewidth = lw(0.35))
  )

fig <- (pA | pB) +
  plot_layout(widths = c(1.15, 1.0), guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    plot.margin = margin(4, 6, 4, 4)
  )

fig_dir  <- if (exists("PAPER_FIG_DIR")) PAPER_FIG_DIR else file.path(AAD_PROJ, "paper", "figures")
out_stem <- file.path(fig_dir, "fig_symmetry_margins")
save_fig(fig, out_stem, width = 6.5, height = 3.5)
cat("Saved:", out_stem, ".{pdf,png}\n")
