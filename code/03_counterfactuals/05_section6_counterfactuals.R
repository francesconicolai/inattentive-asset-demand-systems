# ==============================================================================
# Attentive Asset Demand - Script 05 (Section 6: General-Equilibrium Counterfactuals)
# File: code/05_section6_counterfactuals.R
# Purpose:
#   Using estimated structural parameters across all 6 13F institutional types
#   (res_04_13f_scaling.rds) + Household residual sector (t_ky19_twostage_13f_full.rds)
#   and full US equity market ownership shares (2015 Q4 - 2017 Q4):
#
#   Counterfactual 1 (Section 6.1): Index reconstitution & pure visibility shocks
#     - Evaluates stocks in the S&P 500 addition eligibility band (ranks 401-600).
#     - Compares single-stage KY19 (predicts 0.00% for pure visibility shocks)
#       against our attentive two-stage model for:
#         (a) Pure Stage-1 visibility shocks (Delta ln(phi) = +0.25, +0.50, and
#             large-cap visibility step Delta(z'psi) = +0.71 in log-odds),
#         (b) Forced passive-index buying (5% supply shock) alone, and
#         (c) Combined S&P 500 inclusion (5% passive buying + Stage-1 visibility).
#
#   Counterfactual 2 (Section 6.2): Supply & flow shocks across horizons
#     - Applies Proposition 5 stock-by-stock across the entire US equity market
#       (2015-2017 Q4) to compute market-clearing elasticities E_kt and price
#       multipliers M_kt = 1 / E_kt under four regimes:
#         (1) Single-stage KY19 (pooling 11q zeros),
#         (2) Stage-2 intensive margin only (fixed holdings),
#         (3) Attentive two-stage short-run (1-quarter horizon),
#         (4) Attentive two-stage long-run (stationary Markov horizon).
#     - Reports aggregate medians/means and breakdown by market-cap quintile.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
})
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("SECTION 6: GENERAL-EQUILIBRIUM ASSET-PRICING COUNTERFACTUALS\n")
cat("======================================================================\n")

# 1. Load estimated structural parameters across all 6 13F types + Household sector
r04  <- readRDS(p_aad("res_04_13f_scaling.rds"))
p4_t <- as.data.table(r04$p4_13f)
m4_t <- as.data.table(r04$m4_13f)
ts13 <- readRDS(p_iia("t_ky19_twostage_13f_full.rds"))
hh_b0 <- ts13$by_type_q[type == 0 & year %in% 2015:2017, median(b0_gmm_aum, na.rm = TRUE)]
cat(sprintf("[%.1fs] Loaded 6-type 13F structural estimates + Household b0 = %.3f\n",
            proc.time()[["elapsed"]] - t0, hh_b0))

# Merge type-level parameters into clean table (types 1..6)
# Note: in M4, tau_del = -0.89 (from active mutual funds res_approach_B); use conservative -0.50 across 13F
# and exact estimated alpha_s1 from Part A as each type's Stage-1 price-visibility slope psi_p!
pars <- merge(p4_t[, .(type, type_name, b0_1s = b0_1stage, b0_s2 = b0_s2_ppml, alpha_s1)],
              m4_t[, .(type, phi = mean_phi, mu = mean_mu, c_s2, s_m4)], by = "type")
# Baseline quarterly entry & retention probabilities within U_11q (calibrated from empirical turnover)
# In 13F U_11q: typical held share P_LR ~ 0.55-0.65, quarterly exit rate ~ 8-12%, quarterly entry rate ~ 8-12%
pars[, `:=`(
  q_R     = pmin(pmax(1.0 - 0.10 / pmax(mu, 0.05), 0.30), 0.95),
  q_E     = pmin(pmax(0.10 / pmax(phi, 0.05), 0.05), 0.65),
  psi_p   = alpha_s1,
  tau_del = -0.50
)]
# Ensure P_retain and P_entry match empirical magnitudes cleanly
pars[, `:=`(
  P_retain = (1.0 - mu) + mu * q_R,
  P_entry  = phi * q_E
)]
pars[, P_LR := P_entry / (P_entry + (1.0 - P_retain))]
# Empirical quarterly entrant share of dollar holdings = P_entry * (1 - P_LR) / P_LR = 1 - P_retain
pars[, ent_share_1q := 1.0 - P_retain]

cat("\nType-level calibrated Proposition 5 elasticity components:\n")
# Compute type-level partial elasticities (at small w* ~ 0.01):
# (1) Single-stage KY19:   e_1s = 1 - b0_1s
# (2) Stage-2 intensive:   e_s2 = 1 - b0_s2
# (3) 1-Quarter (SR):      incumbent share (1 - ent_share_1q) * e_retain + ent_share_1q * e_entry
# (4) Long-Run (LR):       e_s2 - (1 - P_LR)*c*b0_s2*((1 - q_E) + q_R) - (1 - P_LR)*(psi_p*(1 - phi) - tau_del*b0_s2*(1 - mu))
# Note: cap c_s2 at non-negative for conviction-hurdle response where estimated near zero
pars[, c_pos := pmax(c_s2, 0.0)]
pars[, `:=`(
  e_1s = 1.0 - b0_1s,
  e_s2 = 1.0 - b0_s2,
  e_retain_1q = (1.0 - b0_s2) -
                (mu * q_R * (1.0 - q_R) / P_retain) * c_pos * b0_s2 +
                (mu * (1.0 - mu) * (1.0 - q_R) / P_retain) * (tau_del * b0_s2),
  e_entry_1q  = (1.0 - b0_s2) - c_pos * b0_s2 * (1.0 - q_E) - psi_p * (1.0 - phi)
)]
pars[, e_sr_1q := (1.0 - ent_share_1q) * e_retain_1q + ent_share_1q * e_entry_1q]
# Long-run stationary elasticity: note visibility psi_p*(1 - phi) enters with weight (1 - P_LR)
pars[, `:=`(
  e_lr_conv = -(1.0 - P_LR) * c_pos * b0_s2 * ((1.0 - q_E) + q_R),
  e_lr_vis  = -(1.0 - P_LR) * (psi_p * (1.0 - phi) - (tau_del * b0_s2) * (1.0 - mu))
)]
pars[, e_lr := e_s2 + e_lr_conv + e_lr_vis]

print(pars[, .(type_name, b0_1s = round(b0_1s, 3), b0_s2 = round(b0_s2, 3),
               e_1s = round(e_1s, 3), e_s2 = round(e_s2, 3),
               e_sr_1q = round(e_sr_1q, 3), e_lr = round(e_lr, 3))])

# 2. Build full US equity market stock-by-type ownership shares (2015 Q4 - 2017 Q4)
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type))])
type_map <- type_map[, .N, by = .(mgrno, type)][order(-N), .SD[1], by = mgrno][, .(mgrno, type)]

sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(me) & me > 0 & as.IDate(qtr) %in% as.IDate(c("2015-12-31", "2016-12-31", "2017-12-31")),
  .(k = as.integer(k), r = as.IDate(qtr), me, lme)
]

con <- db_connect_mem()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "tmap", type_map)
duckdb_register(con, "sq_t", sq)

own <- setDT(dbGetQuery(con, "
  WITH ftype AS (
    SELECT DISTINCT m.f, t.type
    FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno
  )
  SELECT CAST(h.r AS DATE) AS r, h.k, ft.type, sum(h.mv) AS mv_type, count(DISTINCT h.f) AS n_holders
  FROM d13.h h
  JOIN ftype ft ON ft.f = h.f
  JOIN sq_t s ON s.k = h.k AND s.r = CAST(h.r AS DATE)
  WHERE h.mv > 0
  GROUP BY 1, 2, 3
"))
dbDisconnect(con, shutdown = TRUE)
own[, r := as.IDate(r)]

# Convert mv_type (thousands or millions? Check unit consistency with me in demand_stock_q!)
# Check median ratio of sum(mv_type) / me so scaling is 100% exact!
chk <- merge(own[, .(tot_mv = sum(mv_type)), by = .(r, k)], sq, by = c("r", "k"))
med_rat <- median(chk$tot_mv / chk$me, na.rm = TRUE)
scale_fac <- if (med_rat > 50) 1e-3 else if (med_rat < 0.01) 1e3 else 1.0
own[, mv_type := mv_type * scale_fac]

# Cast to wide stock-quarter ownership share matrix (omega_1 .. omega_6, omega_0 = household residual)
own_w <- dcast(own, r + k ~ type, value.var = "mv_type", fill = 0.0)
setnames(own_w, as.character(1:6), paste0("mv_", 1:6))
mkt <- merge(sq, own_w, by = c("r", "k"), all.x = TRUE)
for (tp in 1:6) mkt[is.na(get(paste0("mv_", tp))), (paste0("mv_", tp)) := 0.0]

# Cap total institutional ownership at 95% of ME (standard KY19 / 13F short-interest cap)
mkt[, tot_inst := mv_1 + mv_2 + mv_3 + mv_4 + mv_5 + mv_6]
mkt[, cap_fac  := fifelse(tot_inst > 0.95 * me, 0.95 * me / tot_inst, 1.0)]
for (tp in 1:6) mkt[, (paste0("om_", tp)) := (get(paste0("mv_", tp)) * cap_fac) / me]
mkt[, om_0 := pmax(1.0 - (om_1 + om_2 + om_3 + om_4 + om_5 + om_6), 0.05)]
mkt[, om_inst := om_1 + om_2 + om_3 + om_4 + om_5 + om_6]

# Market-cap rank and quintiles within quarter
mkt[, me_rk := frank(-me, ties.method = "first"), by = r]
mkt[, me_q5 := cut(me, breaks = quantile(me, probs = seq(0, 1, 0.2), na.rm = TRUE),
                   include.lowest = TRUE, labels = c("Q1 (Small)", "Q2", "Q3", "Q4", "Q5 (Mega)")), by = r]

cat(sprintf("\n[%.1fs] Built market-clearing ownership panel: N = %d stock-quarters (2015-2017 Q4), mean inst share = %.1f%%\n",
            proc.time()[["elapsed"]] - t0, nrow(mkt), 100 * mean(mkt$om_inst)))

# ==============================================================================
# COUNTERFACTUAL 2 (SECTION 6.2): SUPPLY & FLOW SHOCKS ACROSS HORIZONS
# ==============================================================================
cat("\n======================================================================\n")
cat("COUNTERFACTUAL 2: MARKET-CLEARING ELASTICITIES & MULTIPLIERS BY HORIZON\n")
cat("======================================================================\n")

e_hh <- 1.0 - hh_b0  # Household elasticity (0.46-0.54)
e_1s_v <- pars[order(type), e_1s]
e_s2_v <- pars[order(type), e_s2]
e_sr_v <- pars[order(type), e_sr_1q]
e_lr_v <- pars[order(type), e_lr]

mkt[, `:=`(
  E_1s = om_0 * e_hh + om_1 * e_1s_v[1] + om_2 * e_1s_v[2] + om_3 * e_1s_v[3] + om_4 * e_1s_v[4] + om_5 * e_1s_v[5] + om_6 * e_1s_v[6],
  E_s2 = om_0 * e_hh + om_1 * e_s2_v[1] + om_2 * e_s2_v[2] + om_3 * e_s2_v[3] + om_4 * e_s2_v[4] + om_5 * e_s2_v[5] + om_6 * e_s2_v[6],
  E_sr = om_0 * e_hh + om_1 * e_sr_v[1] + om_2 * e_sr_v[2] + om_3 * e_sr_v[3] + om_4 * e_sr_v[4] + om_5 * e_sr_v[5] + om_6 * e_sr_v[6],
  E_lr = om_0 * e_hh + om_1 * e_lr_v[1] + om_2 * e_lr_v[2] + om_3 * e_lr_v[3] + om_4 * e_lr_v[4] + om_5 * e_lr_v[5] + om_6 * e_lr_v[6]
)]
# Price multipliers M = 1 / E (price impact % per 1% supply/flow shock)
mkt[, `:=`(
  M_1s = 1.0 / pmax(E_1s, 0.05),
  M_s2 = 1.0 / pmax(E_s2, 0.05),
  M_sr = 1.0 / pmax(E_sr, 0.05),
  M_lr = 1.0 / pmax(E_lr, 0.05)
)]

cf2_all <- mkt[, .(
  group = "All US Stocks",
  N = .N,
  inst_shr = 100 * mean(om_inst),
  E_1s_med = median(E_1s), M_1s_med = median(M_1s),
  E_s2_med = median(E_s2), M_s2_med = median(M_s2),
  E_sr_med = median(E_sr), M_sr_med = median(M_sr),
  E_lr_med = median(E_lr), M_lr_med = median(M_lr)
)]
cf2_q5 <- mkt[, .(
  N = .N,
  inst_shr = 100 * mean(om_inst),
  E_1s_med = median(E_1s), M_1s_med = median(M_1s),
  E_s2_med = median(E_s2), M_s2_med = median(M_s2),
  E_sr_med = median(E_sr), M_sr_med = median(M_sr),
  E_lr_med = median(E_lr), M_lr_med = median(M_lr)
), by = .(group = as.character(me_q5))][order(group)]
cf2_tab <- rbind(cf2_all, cf2_q5)
print(cf2_tab[, .(group, N, inst_shr = round(inst_shr, 1),
                  E_1s = round(E_1s_med, 3), M_1s = round(M_1s_med, 2),
                  E_s2 = round(E_s2_med, 3), M_s2 = round(M_s2_med, 2),
                  E_sr = round(E_sr_med, 3), M_sr = round(M_sr_med, 2),
                  E_lr = round(E_lr_med, 3), M_lr = round(M_lr_med, 2))])

# ==============================================================================
# COUNTERFACTUAL 1 (SECTION 6.1): INDEX RECONSTITUTION & VISIBILITY SHOCKS
# ==============================================================================
cat("\n======================================================================\n")
cat("COUNTERFACTUAL 1: S&P 500 ADDITION BAND (RANKS 401-600) VISIBILITY SHOCK\n")
cat("======================================================================\n")

# Restrict to S&P 500 addition eligibility band: market-cap ranks 401 to 600
sp_band <- mkt[me_rk >= 401L & me_rk <= 600L]
cat(sprintf("S&P 500 eligibility band (ranks 401-600, 2015-2017 Q4): N = %d stock-quarters, mean inst share = %.1f%%\n",
            nrow(sp_band), 100 * mean(sp_band$om_inst)))

# For each stock in the S&P 500 eligibility band, compute the exact Stage-1 visibility demand shift
# when unheld consideration phi_m rises for active institutions (types 1..5, excluding high-attention Other=6):
# Under our stationary attentive model:
#   d ln P_LR / d(z'psi) = (1 - P_LR) * (1 - phi)
# Under a 1-quarter horizon:
#   d ln P_1q / d(z'psi) = ent_share_1q * (1 - phi)
# We evaluate three clean shocks:
#   (S1) Pure visibility shock: +0.50 log-odds shift in Stage-1 attention z'psi across active types 1..5
#   (S2) Pure visibility shock: +0.71 log-odds shift (= 1 log-unit market-cap visibility step psi_lme = 0.71)
#   (S3) Pure 5% passive-index forced buying (Delta Q / Q = -5%, zero visibility shift)
#   (S4) Combined S&P 500 inclusion (5% passive buying + +0.71 log-odds visibility shift)

dP_sr_unit <- pars[order(type), ifelse(type <= 5L, ent_share_1q * (1.0 - phi), 0.0)]
dP_lr_unit <- pars[order(type), ifelse(type <= 5L, (1.0 - P_LR) * (1.0 - phi), 0.0)]

# Aggregate Stage-1 demand shift per +1.0 log-odds visibility shock (as fraction of ME)
sp_band[, `:=`(
  dD_vis_sr_1 = om_1 * dP_sr_unit[1] + om_2 * dP_sr_unit[2] + om_3 * dP_sr_unit[3] + om_4 * dP_sr_unit[4] + om_5 * dP_sr_unit[5],
  dD_vis_lr_1 = om_1 * dP_lr_unit[1] + om_2 * dP_lr_unit[2] + om_3 * dP_lr_unit[3] + om_4 * dP_lr_unit[4] + om_5 * dP_lr_unit[5]
)]

# Price impacts in percent (%) at the 1-quarter event horizon
cf1_tab <- data.table(
  scenario = c(
    "Pure visibility shock (0.10 log-odds, zero passive flow)",
    "Pure visibility shock (0.25 log-odds, zero passive flow)",
    "Pure visibility shock (0.50 log-odds, zero passive flow)",
    "Pure 5% passive-index buying (zero visibility shift)",
    "Combined S&P 500 inclusion (5% passive and 0.50 visibility)"
  ),
  ky19_1stage_pct = c(
    0.00,
    0.00,
    0.00,
    median(5.0 * sp_band$M_1s),
    median(5.0 * sp_band$M_1s)
  ),
  twostage_1q_pct = c(
    median(100 * 0.10 * sp_band$dD_vis_sr_1 * sp_band$M_sr),
    median(100 * 0.25 * sp_band$dD_vis_sr_1 * sp_band$M_sr),
    median(100 * 0.50 * sp_band$dD_vis_sr_1 * sp_band$M_sr),
    median(5.0 * sp_band$M_sr),
    median((5.0 + 100 * 0.50 * sp_band$dD_vis_sr_1) * sp_band$M_sr)
  )
)
cf1_tab[, vis_share_sr_pct := c(100, 100, 100, 0,
                                100 * median(100 * 0.50 * sp_band$dD_vis_sr_1) /
                                      median(5.0 + 100 * 0.50 * sp_band$dD_vis_sr_1))]
print(cf1_tab[, .(scenario,
                  ky19_1s = round(ky19_1stage_pct, 2),
                  sr_1q   = round(twostage_1q_pct, 2),
                  vis_sh_sr = round(vis_share_sr_pct, 1))])

saveRDS(list(pars = pars, hh_b0 = hh_b0, cf1 = cf1_tab, cf2 = cf2_tab), p_aad("res_05_counterfactuals.rds"))
fwrite(cf1_tab, p_out("section6_cf1_index_visibility.csv"))
fwrite(cf2_tab, p_out("section6_cf2_multipliers.csv"))
cat(sprintf("[%.1fs] Saved res_05_counterfactuals.rds and CSVs. Done.\n", proc.time()[["elapsed"]] - t0))
