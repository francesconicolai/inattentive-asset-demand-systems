# ==============================================================================
# Figure 1: Single-Stage Price-Slope Bias and Visibility Across Mutual Fund Styles
# Reads verified Lipper-class estimates from res_approach_B.rds (lip_prop4)
# Outputs: paper/figures/fig_visibility_bias.pdf and .png
# ==============================================================================

source("code/00_config.R")
source("code/lib/paperfig.R")

suppressPackageStartupMessages({
  library(data.table)
  library(patchwork)
})

res <- readRDS(p_aad("res_approach_B.rds"))
dt  <- copy(as.data.table(res$lip_prop4))

r_val <- cor(dt$wedge, dt$alpha_s1)

lipper_labels <- c(
  LCGE = "Large-Cap Growth",
  LCCE = "Large-Cap Core",
  MLGE = "Multi-Cap Growth",
  MCGE = "Mid-Cap Growth",
  MLCE = "Multi-Cap Core",
  MTAG = "Multi-Cap Target",
  LCVE = "Large-Cap Value",
  TK   = "Science & Tech",
  EIEI = "Equity Income",
  SCGE = "Small-Cap Growth",
  MCCE = "Mid-Cap Core",
  MCVE = "Mid-Cap Value",
  MLVE = "Multi-Cap Value",
  SCCE = "Small-Cap Core",
  SCVE = "Small-Cap Value"
)
dt[, label := lipper_labels[lipper]]
dt[, crosses_1 := factor(ifelse(b0_1stage >= 1, "Single-stage \u2265 1", "Single-stage < 1"),
                         levels = c("Single-stage < 1", "Single-stage \u2265 1"))]
dt[, label_ord := factor(label, levels = dt[order(b0_1stage)]$label)]

# Refined JF palette matching companion paper & ChadRed captions
col_blue <- "#0072B2"   # Deep publication blue (Stage-2 / < 1)
col_red  <- "#B83227"   # Deep crimson matching ChadRed (Single-stage / >= 1)
col_ink  <- "#1F2937"   # Soft charcoal ink
col_mute <- "#6B7280"   # Muted slate for reference labels
col_seg  <- "#CBD5E1"   # Subtle cool grey connectors
col_wash <- "#FDF2F0"   # Very pale rose tint for upward-sloping region (b0 >= 1)
col_grid <- "#F1F5F9"   # Ultra-subtle gridlines

base_pt <- 8.8
theme_jf <- theme_classic(base_size = base_pt, base_family = "Arial") +
  theme(
    plot.background   = element_rect(fill = "white", colour = NA),
    panel.background  = element_rect(fill = "white", colour = NA),
    axis.line         = element_line(colour = "#374151", linewidth = lw(0.6)),
    axis.ticks        = element_line(colour = "#374151", linewidth = lw(0.55)),
    axis.ticks.length = unit(3, "pt"),
    axis.text         = element_text(size = base_pt - 0.6, colour = "#374151"),
    axis.title        = element_text(size = base_pt + 0.2, colour = col_ink),
    axis.title.x      = element_text(margin = margin(t = 6)),
    axis.title.y      = element_text(margin = margin(r = 6)),
    plot.title        = element_text(face = "bold", size = base_pt + 0.6, colour = col_ink,
                                     hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    legend.background = element_blank(),
    legend.key        = element_blank(),
    legend.title      = element_blank(),
    legend.text       = element_text(size = base_pt - 0.8, colour = col_ink),
    legend.key.height = unit(10, "pt"),
    legend.key.width  = unit(12, "pt"),
    plot.margin       = margin(6, 10, 6, 4)
  )

# ---- Panel A: Refined Dumbbell with Pale Shaded Upward-Sloping Region ----
p_a <- ggplot(dt, aes(y = label_ord)) +
  annotate("rect", xmin = 1.0, xmax = 3.05, ymin = -Inf, ymax = Inf,
           fill = col_wash, colour = NA) +
  geom_vline(xintercept = seq(0, 3, by = 0.5), colour = col_grid, linewidth = lw(0.45)) +
  geom_vline(xintercept = 1.0, colour = col_red, linewidth = lw(0.65), linetype = "42", alpha = 0.75) +
  geom_segment(aes(x = b0_stage2, xend = b0_1stage, yend = label_ord),
               colour = col_seg, linewidth = lw(1.35), lineend = "round") +
  geom_point(aes(x = b0_stage2, fill = "Stage-2 (held only)", shape = "Stage-2 (held only)"),
             colour = "white", stroke = 0.45, size = 2.6) +
  geom_point(aes(x = b0_1stage, fill = "Single-stage (with zeros)", shape = "Single-stage (with zeros)"),
             colour = "white", stroke = 0.45, size = 2.8) +
  annotate("text", x = 1.07, y = 1.75, label = "Upward-sloping\ndemand (b\u2080 \u2265 1)",
           hjust = 0, vjust = 0.5, colour = col_red, alpha = 0.85,
           size = fs(base_pt - 1.3), lineheight = 1.02) +
  scale_fill_manual(name = NULL,
                    values = c("Stage-2 (held only)" = col_blue,
                               "Single-stage (with zeros)" = col_red)) +
  scale_shape_manual(name = NULL,
                     values = c("Stage-2 (held only)" = 21,
                                "Single-stage (with zeros)" = 24)) +
  scale_x_continuous(limits = c(-0.02, 3.05), breaks = seq(0, 3, by = 0.5), expand = c(0.01, 0)) +
  labs(x = expression("Estimated price slope (" * hat(b)[0] * ")"),
       y = NULL,
       title = "A. Price slopes by Lipper class") +
  theme_jf +
  theme(
    axis.text.y = element_text(size = base_pt - 0.8, colour = col_ink),
    legend.position = "top",
    legend.location = "plot",
    legend.justification = "left",
    legend.direction = "horizontal",
    legend.margin = margin(t = -2, b = 3, l = 0, r = 0),
    legend.key.spacing.x = unit(8, "pt")
  )

# ---- Panel B: Scatter of Empirical Bias vs Stage-1 Visibility Slope ----
dt[, show_code := lipper %in% c("LCGE", "LCCE", "MLGE", "MCGE", "LCVE", "MLCE", "EIEI", "SCVE", "TK")]
dt[, `:=`(nudge_x = 0.0, nudge_y = 0.0, hj = 0.5, vj = 0.5)]
dt[lipper == "LCGE", `:=`(nudge_x = -0.11, nudge_y =  0.03, hj = 1, vj = 0.5)]
dt[lipper == "LCCE", `:=`(nudge_x =  0.10, nudge_y = -0.04, hj = 0, vj = 0.5)]
dt[lipper == "MLGE", `:=`(nudge_x = -0.10, nudge_y =  0.08, hj = 1, vj = 0.5)]
dt[lipper == "MCGE", `:=`(nudge_x =  0.10, nudge_y = -0.08, hj = 0, vj = 0.5)]
dt[lipper == "LCVE", `:=`(nudge_x =  0.10, nudge_y = -0.04, hj = 0, vj = 0.5)]
dt[lipper == "MLCE", `:=`(nudge_x = -0.10, nudge_y =  0.05, hj = 1, vj = 0.5)]
dt[lipper == "TK",   `:=`(nudge_x =  0.10, nudge_y = -0.06, hj = 0, vj = 0.5)]
dt[lipper == "EIEI", `:=`(nudge_x = -0.09, nudge_y =  0.08, hj = 1, vj = 0.5)]
dt[lipper == "SCVE", `:=`(nudge_x =  0.10, nudge_y = -0.06, hj = 0, vj = 0.5)]

p_b <- ggplot(dt, aes(x = alpha_s1, y = wedge)) +
  geom_hline(yintercept = seq(0, 3, by = 0.5), colour = col_grid, linewidth = lw(0.45)) +
  geom_vline(xintercept = seq(0, 3, by = 0.5), colour = col_grid, linewidth = lw(0.45)) +
  geom_abline(intercept = 0, slope = 1, colour = col_mute, linewidth = lw(0.65), linetype = "42") +
  geom_smooth(method = "lm", se = TRUE, colour = col_ink, fill = "#94A3B8", alpha = 0.16,
              linewidth = lw(0.95), fullrange = FALSE) +
  geom_point(aes(fill = crosses_1, shape = crosses_1),
             colour = "white", stroke = 0.45, size = 2.8) +
  geom_text(data = dt[show_code == TRUE],
            aes(x = alpha_s1 + nudge_x, y = wedge + nudge_y, label = lipper, hjust = hj, vjust = vj),
            colour = "#4B5563", size = fs(base_pt - 1.7)) +
  annotate("text", x = 2.75, y = 2.93, label = "45\u00b0 line",
           hjust = 1, vjust = 0, colour = col_mute, size = fs(base_pt - 1.2)) +
  scale_fill_manual(name = NULL,
                    values = c("Single-stage < 1" = col_blue,
                               "Single-stage \u2265 1" = col_red)) +
  scale_shape_manual(name = NULL,
                     values = c("Single-stage < 1" = 21,
                                "Single-stage \u2265 1" = 24)) +
  scale_x_continuous(limits = c(-0.02, 3.08), breaks = seq(0, 3, by = 0.5), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(-0.10, 3.08), breaks = seq(0, 3, by = 0.5), expand = c(0.01, 0)) +
  labs(x = expression("Stage-1 visibility slope (" * hat(alpha)[lme] * ")"),
       y = expression("Single-stage bias (" * tilde(b)[0] - hat(b)[0] * ")"),
       title = "B. Visibility slope vs. bias") +
  theme_jf +
  theme(
    legend.position = "top",
    legend.location = "plot",
    legend.justification = "left",
    legend.direction = "horizontal",
    legend.margin = margin(t = -2, b = 3, l = 0, r = 0),
    legend.key.spacing.x = unit(8, "pt")
  )

fig_dir <- file.path(AAD_PROJ, "paper", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

combined <- p_a + p_b + plot_layout(widths = c(1.16, 1.0))
save_fig(combined, file.path(fig_dir, "fig_visibility_bias"),
         target = "full", width = 6.5, height = 3.6)
cat("Saved upgraded fig_visibility_bias.pdf and .png to", fig_dir, "\n")
