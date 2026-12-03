# ==============================================================================
# Attentive Asset Demand - Script 19b (M7 & M8 Sensitivity of Table 9 Multipliers)
# File: code/19b_m7_m8_sensitivity_table9.R
# Purpose:
#   1. M7 sensitivity: recompute Table 9 median stationary long-run multiplier
#      M_LR when the causal price-to-visibility fraction of alpha_s1 is
#      0%, 25%, 50%, 75%, or 100%.
#   2. M8 sensitivity: recompute Table 9 median 1-quarter multiplier M_SR if
#      institutional Stage-2 b0 shifts by the active-MF control-function
#      difference (2SLS CF: -0.064; PPML CF: -0.185).
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(arrow); library(data.table); library(duckdb); library(DBI)})

r04  <- readRDS(p_aad("res_04_13f_scaling.rds"))
p4_t <- as.data.table(r04$p4_13f)[order(type)]
m4_t <- as.data.table(r04$m4_13f)[order(type)]
ts13 <- readRDS(p_iia("t_ky19_twostage_13f_full.rds"))
hh_b0 <- ts13$by_type_q[type == 0 & year %in% 2015:2017, median(b0_gmm_aum, na.rm = TRUE)]

# Load ownership matrix OM_all (exact same as Script 05 / Script 10)
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type))])[, .N, by = .(mgrno, type)][order(-N), .SD[1], by = mgrno][, .(mgrno, type)]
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
chk <- merge(own[, .(tot_mv = sum(mv_type)), by = .(r, k)], sq, by = c("r", "k"))
sc  <- if (median(chk$tot_mv / chk$me, na.rm = TRUE) > 50) 1e-3 else 1.0
own[, mv_type := mv_type * sc]
own_w <- dcast(own, r + k ~ type, value.var = "mv_type", fill = 0.0)
setnames(own_w, as.character(1:6), paste0("mv_", 1:6))
mkt <- merge(sq, own_w, by = c("r", "k"), all.x = TRUE)
for (tp in 1:6) mkt[is.na(get(paste0("mv_", tp))), (paste0("mv_", tp)) := 0.0]
mkt[, tot_inst := mv_1 + mv_2 + mv_3 + mv_4 + mv_5 + mv_6]
mkt[, cap_fac  := fifelse(tot_inst > 0.95 * me, 0.95 * me / tot_inst, 1.0)]
for (tp in 1:6) mkt[, (paste0("om_", tp)) := (get(paste0("mv_", tp)) * cap_fac) / me]
mkt[, om_0 := pmax(1.0 - (om_1 + om_2 + om_3 + om_4 + om_5 + om_6), 0.05)]
OM <- as.matrix(mkt[, .(om_0, om_1, om_2, om_3, om_4, om_5, om_6)])

eval_mults <- function(psi_scale = 1.0, b0_shift = 0.0) {
  b0_s2 <- p4_t$b0_s2_ppml + b0_shift
  psi_p <- p4_t$alpha_s1 * psi_scale
  phi   <- m4_t$mean_phi
  mu    <- m4_t$mean_mu
  c_pos <- pmax(m4_t$c_s2, 0.0)
  q_R   <- pmin(pmax(1.0 - 0.10 / pmax(mu, 0.05), 0.30), 0.95)
  q_E   <- pmin(pmax(0.10 / pmax(phi, 0.05), 0.05), 0.65)
  P_ret <- (1.0 - mu) + mu * q_R
  P_ent <- phi * q_E
  P_LR  <- P_ent / (P_ent + (1.0 - P_ret))
  ent_s <- 1.0 - P_ret
  tau_d <- -0.50

  e_s2  <- 1.0 - b0_s2
  e_ret <- e_s2 - (mu * q_R * (1 - q_R) / P_ret) * c_pos * b0_s2 + (mu * (1 - mu) * (1 - q_R) / P_ret) * (tau_d * b0_s2)
  e_ent <- e_s2 - c_pos * b0_s2 * (1 - q_E) - psi_p * (1 - phi)
  e_sr  <- (1 - ent_s) * e_ret + ent_s * e_ent
  e_lr  <- e_s2 - (1 - P_LR) * c_pos * b0_s2 * ((1 - q_E) + q_R) - (1 - P_LR) * (psi_p * (1 - phi) - (tau_d * b0_s2) * (1 - mu))

  e_hh  <- 1.0 - hh_b0
  E_sr  <- as.numeric(OM %*% c(e_hh, e_sr))
  E_lr  <- as.numeric(OM %*% c(e_hh, e_lr))
  c(E_sr = median(E_sr), M_sr = median(1 / E_sr), E_lr = median(E_lr), M_lr = median(1 / E_lr))
}

cat("=== M7 SENSITIVITY: FRACTION OF CROSS-SECTIONAL alpha_s1 THAT IS CAUSAL psi_p ===\n")
m7_sens <- rbindlist(lapply(c(0.0, 0.25, 0.50, 0.75, 1.0), function(s) {
  v <- eval_mults(psi_scale = s, b0_shift = 0.0)
  data.table(causal_frac_psi = s, E_sr = round(v["E_sr"], 3), M_sr = round(v["M_sr"], 2),
             E_lr = round(v["E_lr"], 3), M_lr = round(v["M_lr"], 2))
}))
print(m7_sens)

cat("\n=== M8 SENSITIVITY: STAGE-2 b0 SHIFT UNDER SELECTION CORRECTION ===\n")
m8_sens <- rbindlist(lapply(c(0.0, -0.064, -0.185, +0.10), function(sh) {
  v <- eval_mults(psi_scale = 1.0, b0_shift = sh)
  data.table(b0_shift = sh, E_sr = round(v["E_sr"], 3), M_sr = round(v["M_sr"], 2),
             E_lr = round(v["E_lr"], 3), M_lr = round(v["M_lr"], 2))
}))
print(m8_sens)

fwrite(m7_sens, p_out("m7_table9_psi_sensitivity.csv"))
fwrite(m8_sens, p_out("m8_table9_b0_sensitivity.csv"))
