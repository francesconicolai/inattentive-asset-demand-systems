# ==============================================================================
# Figure 2: Market-Clearing Price Multiplier Across Horizons (h = 1 to 20 Quarters)
# Exact Markov horizon path M(h) = 1 / E(h) with 1,000-draw Krinsky-Robb 95% CI
# Outputs: paper/figures/fig_counterfactuals.pdf and .png
# ==============================================================================

source("code/00_config.R")
source("code/lib/paperfig.R")

suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
})

set.seed(20261203L)

r04  <- readRDS(p_aad("res_04_13f_scaling.rds"))
p4_t <- as.data.table(r04$p4_13f)[order(type)]
m4_t <- as.data.table(r04$m4_13f)[order(type)]
ts13 <- readRDS(p_iia("t_ky19_twostage_13f_full.rds"))
hh_b0 <- ts13$by_type_q[type == 0 & year %in% 2015:2017, median(b0_gmm_aum, na.rm = TRUE)]
hh_se <- ts13$by_type_q[type == 0 & year %in% 2015:2017, sd(b0_gmm_aum, na.rm = TRUE) / sqrt(.N)]
if (is.na(hh_se) || hh_se == 0) hh_se <- 0.03

res_cf <- readRDS(p_aad("res_05_counterfactuals.rds"))
res_u  <- readRDS(p_aad("res_05b_cf_uncertainty.rds"))

ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type))])
type_map <- type_map[, .N, by = .(mgrno, type)][order(-N), .SD[1], by = mgrno][, .(mgrno, type)]
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(me) & me > 0 & as.IDate(qtr) %in% as.IDate(c("2015-12-31", "2016-12-31", "2017-12-31")),
  .(k = as.integer(k), r = as.IDate(qtr), me)
]
con <- db_connect_mem()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "tmap", type_map); duckdb_register(con, "sq_t", sq)
own <- setDT(dbGetQuery(con, "
  WITH ftype AS (SELECT DISTINCT m.f, t.type FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno)
  SELECT CAST(h.r AS DATE) AS r, h.k, ft.type, sum(h.mv) AS mv_type
  FROM d13.h h JOIN ftype ft ON ft.f = h.f JOIN sq_t s ON s.k = h.k AND s.r = CAST(h.r AS DATE)
  WHERE h.mv > 0 GROUP BY 1, 2, 3
"))
dbDisconnect(con, shutdown = TRUE)
own[, r := as.IDate(r)]
own_w <- dcast(own, r + k ~ type, value.var = "mv_type", fill = 0.0)
setnames(own_w, as.character(1:6), paste0("mv_", 1:6))
mkt <- merge(sq, own_w, by = c("r", "k"), all.x = TRUE)
for (tp in 1:6) mkt[is.na(get(paste0("mv_", tp))), (paste0("mv_", tp)) := 0.0]
mkt[, tot_inst := mv_1 + mv_2 + mv_3 + mv_4 + mv_5 + mv_6]
mkt[, cap_fac  := fifelse(tot_inst > 0.95 * me, 0.95 * me / tot_inst, 1.0)]
for (tp in 1:6) mkt[, (paste0("om_", tp)) := (get(paste0("mv_", tp)) * cap_fac) / me]
mkt[, om_0 := pmax(1.0 - (om_1 + om_2 + om_3 + om_4 + om_5 + om_6), 0.05)]
OM_all <- as.matrix(mkt[, .(om_0, om_1, om_2, om_3, om_4, om_5, om_6)])

horizons <- c(1, 2, 3, 4, 6, 8, 10, 12, 16, 20)
nH <- length(horizons)

calc_horizon_M <- function(b0_s2, a_s1, phi, mu, c_pos, e_hh) {
  q_R <- pmin(pmax(1.0 - 0.10 / pmax(mu, 0.05), 0.30), 0.95)
  q_E <- pmin(pmax(0.10 / pmax(phi, 0.05), 0.05), 0.65)
  P_ret <- (1.0 - mu) + mu * q_R
  P_ent <- phi * q_E
  P_LR  <- P_ent / (P_ent + (1.0 - P_ret))
  lam   <- P_ret - P_ent
  tau_del <- -0.50

  e_s2_v <- 1.0 - b0_s2
  e_lr_shift <- -(1.0 - P_LR) * c_pos * b0_s2 * ((1.0 - q_E) + q_R) -
                (1.0 - P_LR) * (a_s1 * (1.0 - phi) - (tau_del * b0_s2) * (1.0 - mu))

  sapply(horizons, function(h) {
    eh <- c(e_hh, e_s2_v + (1.0 - lam^h) * e_lr_shift)
    E_vec <- as.numeric(OM_all %*% eh)
    median(1.0 / pmax(E_vec, 0.05))
  })
}

M_pt <- calc_horizon_M(p4_t$b0_s2_ppml, p4_t$alpha_s1, m4_t$mean_phi, m4_t$mean_mu,
                       pmax(m4_t$c_s2, 0.0), 1.0 - hh_b0)

B <- 1000L
M_draws <- matrix(0.0, B, nH)
for (b in 1:B) {
  b0_s2 <- rnorm(6, p4_t$b0_s2_ppml, p4_t$se_s2_ppml)
  a_s1  <- pmax(rnorm(6, p4_t$alpha_s1, p4_t$se_s1), 0.0)
  phi   <- pmin(pmax(rnorm(6, m4_t$mean_phi, m4_t$se_phi), 0.02), 0.995)
  mu    <- pmin(pmax(rnorm(6, m4_t$mean_mu,  m4_t$se_mu),  0.02), 0.995)
  c_pos <- pmax(rnorm(6, m4_t$c_s2, m4_t$se_c), 0.0)
  e_hh  <- 1.0 - rnorm(1, hh_b0, hh_se)
  M_draws[b, ] <- calc_horizon_M(b0_s2, a_s1, phi, mu, c_pos, e_hh)
}

h_dt <- data.table(
  h    = horizons,
  M    = M_pt,
  lo95 = apply(M_draws, 2, quantile, 0.025),
  hi95 = apply(M_draws, 2, quantile, 0.975)
)

col_blue <- "#0072B2"
col_red  <- "#B83227"
col_ink  <- "#1F2937"
col_mute <- "#6B7280"
col_grid <- "#F1F5F9"

base_pt <- 9.2
theme_jf <- theme_classic(base_size = base_pt, base_family = "Arial") +
  theme(
    plot.background   = element_rect(fill = "white", colour = NA),
    panel.background  = element_rect(fill = "white", colour = NA),
    axis.line         = element_line(colour = "#374151", linewidth = lw(0.6)),
    axis.ticks        = element_line(colour = "#374151", linewidth = lw(0.55)),
    axis.ticks.length = unit(3, "pt"),
    axis.text         = element_text(size = base_pt - 0.5, colour = "#374151"),
    axis.title        = element_text(size = base_pt + 0.3, colour = col_ink),
    axis.title.x      = element_text(margin = margin(t = 6)),
    axis.title.y      = element_text(margin = margin(r = 6)),
    plot.margin       = margin(6, 10, 6, 4)
  )

ky_M  <- res_cf$cf2[group == "All US Stocks", M_1s_med]
ky_lo <- quantile(res_u$cf2_M[, 1, 1], 0.025)
ky_hi <- quantile(res_u$cf2_M[, 1, 1], 0.975)
s2_M  <- res_cf$cf2[group == "All US Stocks", M_s2_med]
lr_M  <- res_cf$cf2[group == "All US Stocks", M_lr_med]

p <- ggplot(h_dt, aes(x = h, y = M)) +
  geom_hline(yintercept = seq(1.5, 3.5, by = 0.5), colour = col_grid, linewidth = lw(0.45)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = ky_lo, ymax = ky_hi,
           fill = col_red, alpha = 0.07) +
  geom_hline(yintercept = ky_M, colour = col_red, linewidth = lw(0.9), linetype = "42") +
  geom_hline(yintercept = lr_M, colour = col_mute, linewidth = lw(0.65), linetype = "13") +
  geom_hline(yintercept = s2_M, colour = col_mute, linewidth = lw(0.65), linetype = "13") +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = col_blue, alpha = 0.16) +
  geom_line(colour = col_blue, linewidth = lw(1.3)) +
  geom_point(colour = "white", fill = col_blue, shape = 21, size = 2.6, stroke = 0.5) +
  annotate("text", x = 20.0, y = ky_M - 0.08, label = sprintf("Single-stage KY19 (%.2f)", ky_M),
           hjust = 1, vjust = 1, colour = col_red, size = fs(base_pt - 0.6), fontface = "bold") +
  annotate("text", x = 1.0, y = lr_M + 0.07, label = sprintf("Stationary long-run (%.2f)", lr_M),
           hjust = 0, vjust = 0, colour = col_mute, size = fs(base_pt - 0.8)) +
  annotate("text", x = 20.0, y = s2_M - 0.07, label = sprintf("Stage-2 intensive only (%.2f)", s2_M),
           hjust = 1, vjust = 1, colour = col_mute, size = fs(base_pt - 0.8)) +
  annotate("text", x = 2.6, y = 1.60, label = sprintf("Two-stage attentive M(h)  (1q = %.2f)", M_pt[1]),
           hjust = 0, vjust = 0.5, colour = col_blue, size = fs(base_pt - 0.6), fontface = "bold") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16, 20), limits = c(0.6, 20.4)) +
  scale_y_continuous(limits = c(1.22, 3.82), breaks = seq(1.5, 3.5, by = 0.5)) +
  labs(x = "Horizon (quarters)",
       y = "Market-clearing price multiplier (M = 1 / elasticity)") +
  theme_jf

fig_dir <- file.path(AAD_PROJ, "paper", "figures")
save_fig(p, file.path(fig_dir, "fig_counterfactuals"),
         target = "full", width = 5.8, height = 3.25)
cat("Saved single-panel fig_counterfactuals.pdf and .png\n")
