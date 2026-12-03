# Fast 2,000-draw Krinsky-Robb parametric bootstrap for Tables 8 & 9
source("code/00_config.R")
suppressMessages({ library(arrow); library(data.table); library(duckdb); library(DBI) })

set.seed(20261203L)
r04  <- readRDS(p_aad("res_04_13f_scaling.rds"))
p4_t <- as.data.table(r04$p4_13f)[order(type)]
m4_t <- as.data.table(r04$m4_13f)[order(type)]
ts13 <- readRDS(p_iia("t_ky19_twostage_13f_full.rds"))
hh_b0 <- ts13$by_type_q[type == 0 & year %in% 2015:2017, median(b0_gmm_aum, na.rm = TRUE)]
# Household SE from cross-quarter dispersion of type==0 estimates (conservative)
hh_se <- ts13$by_type_q[type == 0 & year %in% 2015:2017, sd(b0_gmm_aum, na.rm = TRUE) / sqrt(.N)]
if (is.na(hh_se) || hh_se == 0) hh_se <- 0.03

# Rebuild ownership matrix (same as 05_section6_counterfactuals.R)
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
mkt[, me_rk := frank(-me, ties.method = "first"), by = r]
mkt[, me_q5 := cut(me, breaks = quantile(me, probs = seq(0, 1, 0.2), na.rm = TRUE),
                   include.lowest = TRUE, labels = c("Q1", "Q2", "Q3", "Q4", "Q5")), by = r]

# Ownership matrices (N x 7: hh, type1..6)
OM_all <- as.matrix(mkt[, .(om_0, om_1, om_2, om_3, om_4, om_5, om_6)])
idx_sp <- which(mkt$me_rk >= 401L & mkt$me_rk <= 600L)
OM_sp  <- OM_all[idx_sp, , drop = FALSE]
q_idx  <- lapply(c("Q1", "Q2", "Q3", "Q4", "Q5"), function(q) which(mkt$me_q5 == q))

B <- 2000L
cf1_draws <- matrix(0.0, B, 7) # 5 scenarios + KY19_5pct + vis_share
colnames(cf1_draws) <- c("vis010", "vis025", "vis050", "pass5", "comb", "ky19_5", "vis_sh")
cf2_E <- array(0.0, dim = c(B, 6, 4)) # 6 groups (All, Q1..Q5) x 4 regimes (1s, s2, sr, lr)
cf2_M <- array(0.0, dim = c(B, 6, 4))

for (b in 1:B) {
  b0_1s <- rnorm(6, p4_t$b0_1stage,  p4_t$se_1stage)
  b0_s2 <- rnorm(6, p4_t$b0_s2_ppml, p4_t$se_s2_ppml)
  a_s1  <- pmax(rnorm(6, p4_t$alpha_s1, p4_t$se_s1), 0.0)
  phi   <- pmin(pmax(rnorm(6, m4_t$mean_phi, m4_t$se_phi), 0.02), 0.995)
  mu    <- pmin(pmax(rnorm(6, m4_t$mean_mu,  m4_t$se_mu),  0.02), 0.995)
  c_pos <- pmax(rnorm(6, m4_t$c_s2, m4_t$se_c), 0.0)
  e_hh  <- 1.0 - rnorm(1, hh_b0, hh_se)

  q_R <- pmin(pmax(1.0 - 0.10 / pmax(mu, 0.05), 0.30), 0.95)
  q_E <- pmin(pmax(0.10 / pmax(phi, 0.05), 0.05), 0.65)
  P_ret <- (1.0 - mu) + mu * q_R
  P_ent <- phi * q_E
  P_LR  <- P_ent / (P_ent + (1.0 - P_ret))
  ent_sh <- 1.0 - P_ret
  tau_del <- -0.50

  e_1s <- c(e_hh, 1.0 - b0_1s)
  e_s2 <- c(e_hh, 1.0 - b0_s2)
  e_ret <- (1.0 - b0_s2) - (mu * q_R * (1.0 - q_R) / P_ret) * c_pos * b0_s2 +
           (mu * (1.0 - mu) * (1.0 - q_R) / P_ret) * (tau_del * b0_s2)
  e_ent <- (1.0 - b0_s2) - c_pos * b0_s2 * (1.0 - q_E) - a_s1 * (1.0 - phi)
  e_sr  <- c(e_hh, (1.0 - ent_sh) * e_ret + ent_sh * e_ent)
  e_lr  <- c(e_hh, (1.0 - b0_s2) - (1.0 - P_LR) * c_pos * b0_s2 * ((1.0 - q_E) + q_R) -
                   (1.0 - P_LR) * (a_s1 * (1.0 - phi) - (tau_del * b0_s2) * (1.0 - mu)))

  # Table 8 (S&P 500 band)
  E1_sp <- as.numeric(OM_sp %*% e_1s); M1_sp <- 1.0 / pmax(E1_sp, 0.05)
  Es_sp <- as.numeric(OM_sp %*% e_sr); Ms_sp <- 1.0 / pmax(Es_sp, 0.05)
  dP_sr <- c(0.0, ifelse(1:6 <= 5L, ent_sh * (1.0 - phi), 0.0))
  dD_1  <- as.numeric(OM_sp %*% dP_sr)

  cf1_draws[b, "vis010"] <- median(100 * 0.10 * dD_1 * Ms_sp)
  cf1_draws[b, "vis025"] <- median(100 * 0.25 * dD_1 * Ms_sp)
  cf1_draws[b, "vis050"] <- median(100 * 0.50 * dD_1 * Ms_sp)
  cf1_draws[b, "pass5"]  <- median(5.0 * Ms_sp)
  cf1_draws[b, "comb"]   <- median((5.0 + 100 * 0.50 * dD_1) * Ms_sp)
  cf1_draws[b, "ky19_5"] <- median(5.0 * M1_sp)
  cf1_draws[b, "vis_sh"] <- 100 * median(100 * 0.50 * dD_1) / median(5.0 + 100 * 0.50 * dD_1)

  # Table 9 (All + Q1..Q5)
  E_mat <- cbind(as.numeric(OM_all %*% e_1s), as.numeric(OM_all %*% e_s2),
                 as.numeric(OM_all %*% e_sr), as.numeric(OM_all %*% e_lr))
  M_mat <- 1.0 / pmax(E_mat, 0.05)
  for (r_i in 1:4) {
    cf2_E[b, 1, r_i] <- median(E_mat[, r_i]); cf2_M[b, 1, r_i] <- median(M_mat[, r_i])
    for (q_i in 1:5) {
      cf2_E[b, q_i + 1, r_i] <- median(E_mat[q_idx[[q_i]], r_i])
      cf2_M[b, q_i + 1, r_i] <- median(M_mat[q_idx[[q_i]], r_i])
    }
  }
}

cat("=== TABLE 8 KRINSKY-ROBB SEs & 95% CIs (B = 2,000) ===\n")
t8_ci <- rbindlist(lapply(colnames(cf1_draws), function(nm) {
  v <- cf1_draws[, nm]
  data.table(metric = nm, se = sd(v), lo95 = quantile(v, 0.025), hi95 = quantile(v, 0.975))
}))
print(t8_ci)

cat("\n=== TABLE 9 KRINSKY-ROBB SEs & 95% CIs (All US Stocks, B = 2,000) ===\n")
reg_nms <- c("KY19", "Stage2", "TwoStage_1q", "TwoStage_LR")
t9_all <- rbindlist(lapply(1:4, function(r_i) {
  ve <- cf2_E[, 1, r_i]; vm <- cf2_M[, 1, r_i]
  data.table(regime = reg_nms[r_i], se_E = sd(ve), loE = quantile(ve, 0.025), hiE = quantile(ve, 0.975),
             se_M = sd(vm), loM = quantile(vm, 0.025), hiM = quantile(vm, 0.975))
}))
print(t9_all)

# Formal tests: TwoStage_1q - KY19 and TwoStage_1q - TwoStage_LR
d_sr_ky <- cf2_E[, 1, 3] - cf2_E[, 1, 1]
d_sr_lr <- cf2_E[, 1, 3] - cf2_E[, 1, 4]
cat(sprintf("\nAll US Stocks Tests:\n  E_sr - E_ky19: mean = %.3f, SE = %.3f, t = %.2f (95%% CI [%.3f, %.3f])\n",
            mean(d_sr_ky), sd(d_sr_ky), mean(d_sr_ky)/sd(d_sr_ky), quantile(d_sr_ky, 0.025), quantile(d_sr_ky, 0.975)))
cat(sprintf("  E_sr - E_lr:   mean = %.3f, SE = %.3f, t = %.2f (95%% CI [%.3f, %.3f])\n",
            mean(d_sr_lr), sd(d_sr_lr), mean(d_sr_lr)/sd(d_sr_lr), quantile(d_sr_lr, 0.025), quantile(d_sr_lr, 0.975)))
cat(sprintf("  M_ky19 / M_sr: 95%% CI [%.2f, %.2f]\n",
            quantile(cf2_M[, 1, 1] / cf2_M[, 1, 3], 0.025), quantile(cf2_M[, 1, 1] / cf2_M[, 1, 3], 0.975)))

saveRDS(list(t8_ci = t8_ci, cf1_draws = cf1_draws, cf2_E = cf2_E, cf2_M = cf2_M),
        p_aad("res_05b_cf_uncertainty.rds"))
