# House style for paper figures (ggplot2). Mirrors paperfig.py.
#
# Usage:
#   source("paperfig.R")
#   theme_set(theme_paper("full"))          # or "half", "slide", "tall"
#   p <- ggplot(...) + ... + scale_colour_paper() + scale_linetype_paper()
#   save_fig(p, "figures/event_study_rents", target = "full")  # .pdf and .png

suppressPackageStartupMessages(library(ggplot2))

# ---- spec (keep in sync with references/style-spec.md and paperfig.py) ----
paper_sizes <- list(              # width, height (inches), base font (pt)
  full  = c(6.5, 4.0, 9),
  half  = c(3.15, 2.4, 8),
  slide = c(4.8, 3.0, 11),
  tall  = c(6.5, 6.0, 9)
)
paper_palette <- c(   # Okabe-Ito (colour-blind safe); ink replaces pure black
  ink = "#1A1A1A", blue = "#0072B2", vermillion = "#D55E00",
  green = "#009E73", orange = "#E69F00", purple = "#CC79A7"
)
paper_linetypes <- c("solid", "52", "13", "5212", "93", "313131")
paper_context_colour <- "#BDBDBD"   # grey for non-focus series
paper_context_pt <- 0.8
paper_diverging <- c("#0072B2", "#F7F7F7", "#D55E00")  # negative, zero, positive
paper_axis_colour  <- "#333333"
paper_grid_colour  <- "#E5E5E5"
paper_ref_colour   <- "#7F7F7F"
paper_shade_colour <- "#EDEDED"
paper_band_alpha   <- 0.18

# Convert points to ggplot units.
lw <- function(pt) pt / (ggplot2::.pt * 72 / 96)   # linewidth from points
fs <- function(pt) pt / ggplot2::.pt               # geom_text size from points

theme_paper <- function(target = "full", serif = FALSE, grid = FALSE) {
  base <- paper_sizes[[target]][3]
  family <- if (serif) "Times New Roman" else "Arial"
  thin <- lw(0.6)
  update_geom_defaults("line", list(linewidth = lw(1.2)))
  update_geom_defaults("path", list(linewidth = lw(1.2)))
  update_geom_defaults("point", list(size = 1.5))
  update_geom_defaults("text", list(family = family))
  theme_classic(base_size = base, base_family = family) %+replace%
    theme(
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      axis.line         = element_line(colour = paper_axis_colour, linewidth = thin),
      axis.ticks        = element_line(colour = paper_axis_colour, linewidth = thin),
      axis.ticks.length = unit(3, "pt"),
      axis.text         = element_text(size = base - 1, colour = paper_axis_colour),
      axis.title        = element_text(size = base, colour = paper_axis_colour),
      axis.title.x      = element_text(margin = margin(t = 4), size = base),
      axis.title.y      = element_text(margin = margin(r = 4), angle = 90, size = base),
      panel.grid.major.y = if (grid) element_line(colour = paper_grid_colour, linewidth = lw(0.4))
                           else element_blank(),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.title      = element_blank(),
      legend.text       = element_text(size = base - 1),
      legend.key.height = unit(base + 1, "pt"),
      legend.key.width  = unit(2.2 * (base - 1), "pt"),
      legend.key.spacing.y = unit(0.3 * (base - 1), "pt"),
      legend.position   = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1),
      plot.title        = element_text(face = "bold", size = base, hjust = 0,
                                       margin = margin(b = 4)),
      plot.title.position = "plot",
      strip.background  = element_blank(),
      strip.text        = element_text(face = "bold", size = base, hjust = 0),
      plot.margin       = margin(4, 6, 4, 4)
    )
}

scale_colour_paper   <- function(...) scale_colour_manual(values = unname(paper_palette), ...)
scale_fill_paper     <- function(...) scale_fill_manual(values = unname(paper_palette), ...)
scale_linetype_paper <- function(...) scale_linetype_manual(values = paper_linetypes, ...)

# Thin gray dashed reference line(s).
ref_line <- function(x = NULL, y = NULL) {
  out <- list()
  if (!is.null(x)) out <- c(out, list(geom_vline(xintercept = x, colour = paper_ref_colour,
                                                 linewidth = lw(0.6), linetype = "42")))
  if (!is.null(y)) out <- c(out, list(geom_hline(yintercept = y, colour = paper_ref_colour,
                                                 linewidth = lw(0.6), linetype = "42")))
  out
}

# Grey context + highlighted focus series. Draws `data` rows whose `group` is not in
# `keep` as thin grey lines; add your own geom_line for the focus rows after it.
geom_context_lines <- function(data, x, y, group, keep) {
  ctx <- data[!(data[[group]] %in% keep), , drop = FALSE]
  geom_line(data = ctx, aes(x = .data[[x]], y = .data[[y]], group = .data[[group]]),
            colour = paper_context_colour, linewidth = lw(paper_context_pt),
            linetype = "solid", inherit.aes = FALSE)
}

# Log axis with plain labels on 1-2-5 steps.
paper_log_breaks <- function(lims) {
  e <- floor(log10(lims[1])):ceiling(log10(lims[2]))
  b <- as.vector(outer(c(1, 2, 5), 10^e))
  b[b >= lims[1] & b <= lims[2]]
}
scale_y_log_paper <- function(...) {
  scale_y_log10(breaks = paper_log_breaks, labels = scales::label_comma(), ...)
}

# Tick-label helpers: pass as `labels =` in any continuous scale.
lab_comma   <- function(digits = 0, scale = 1) scales::label_comma(accuracy = 10^-digits, scale = scale)
lab_percent <- function(digits = 0, scale = 1) scales::label_number(accuracy = 10^-digits, scale = scale, suffix = "%")
lab_bp      <- function(digits = 0, scale = 1) scales::label_number(accuracy = 10^-digits, scale = scale, suffix = " bp")
lab_dollar  <- function(digits = 0, scale = 1) scales::label_dollar(accuracy = 10^-digits, scale = scale)

# Vertical reference line with a small grey label near the top.
annotate_event <- function(x, text, target = "full", hjust = 1.08) {
  base <- paper_sizes[[target]][3]
  list(ref_line(x = x),
       annotate("text", x = x, y = Inf, label = text, hjust = hjust, vjust = 1.3,
                colour = paper_ref_colour, size = fs(base - 1)))
}

# Confidence band; map ymin/ymax (and fill) in aes.
band <- function(mapping = NULL, ...) {
  geom_ribbon(mapping, alpha = paper_band_alpha, colour = NA, ...)
}

# Light gray spans behind data. periods: data.frame(start, end). Add before data layers.
shade_periods <- function(periods) {
  annotate("rect", xmin = periods$start, xmax = periods$end,
           ymin = -Inf, ymax = Inf, fill = paper_shade_colour, colour = NA)
}

# Labels at the right end of each line; removes the legend.
# data: the plotted data; x, y, group: column names as strings.
# Labels sit outside the panel (clip off), as in the Python version.
label_lines <- function(data, x, y, group, target = "full") {
  base <- paper_sizes[[target]][3]
  ends <- do.call(rbind, lapply(split(data, data[[group]]), function(d) d[which.max(d[[x]]), ]))
  right <- max(nchar(as.character(ends[[group]]))) * 0.55 * (base - 1) + 8
  list(
    geom_text(data = ends, aes(x = .data[[x]], y = .data[[y]], label = .data[[group]],
                               colour = .data[[group]]),
              hjust = 0, nudge_x = diff(range(data[[x]])) * 0.012,
              size = fs(base - 1), show.legend = FALSE, inherit.aes = FALSE),
    coord_cartesian(clip = "off"),
    guides(colour = "none", linetype = "none"),
    theme(plot.margin = margin(4, right, 4, 4))
  )
}

panel_label <- function(text) labs(title = text)

# Save at the exact target size: vector PDF (cairo, fonts embedded) + 300 dpi PNG.
save_fig <- function(plot, path, target = "full", width = NULL, height = NULL,
                     formats = c("pdf", "png"), dpi = 300) {
  sz <- paper_sizes[[target]]
  width  <- if (is.null(width)) sz[1] else width
  height <- if (is.null(height)) sz[2] else height
  stem <- sub("\\.(pdf|png|svg)$", "", path, ignore.case = TRUE)
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  out <- character()
  for (fmt in formats) {
    f <- paste0(stem, ".", fmt)
    dev <- switch(fmt,
      pdf = grDevices::cairo_pdf,
      png = if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png",
      fmt)
    ggsave(f, plot, width = width, height = height, units = "in", dpi = dpi,
           device = dev, bg = "white")
    out <- c(out, f)
  }
  invisible(out)
}
