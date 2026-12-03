# ==============================================================================
# Attentive Asset Demand - Script 02c (Literature-Borrowed Robustness Checks)
# File: code/02c_lit_robustness_checks.R
# Purpose:
#   1. Crawford, Griffith & Iaria (2021, JoE): Panel sufficient-set Stage-2 b0
#      on predetermined lagged holdings S_{f,t-1} and continuing S_{f,t-1} \cap S_{ft}
#      and union S_{f,t-1} \cup S_{ft}, ruling out Stage-1 selection on eps_{fkt}.
#   2. Barseghyan, Molinari & Thirkettle (2021, AER): Preference-dependent
#      consideration phi(delta_s2) in M4 (M4-PrefDep), evaluated strictly OOS
#      on 2017-2023 (3.56M rows).
#   3. Cattaneo, Ma, Masatlioglu & Suleymanov (2020, JPE): Menu-size monotonicity
#      check testing whether entry hazard into a fixed unheld stock declines when
#      peer universe size log(|U_{ft}|) expands.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(fixest)
})
setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

# ==============================================================================
# CHECK 1: CRAWFORD, GRIFFITH & IARIA (2021) SUFFICIENT-SET STAGE-2 b0
# ==============================================================================
cat("======================================================================\n")
cat("CHECK 1: Crawford, Griffith & Iaria (2021) Sufficient-Set Stage-2 b0\n")
cat("======================================================================\n")

u_full <- setDT(read_parquet(p_iia("kslot_full_u_eval.parquet")))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))

# Construct exact lagged holding indicator D_l1 from s2_all (q_idx -> q_idx + 1)
lag_h <- unique(s2_all[, .(f, q_idx = q_idx + 1L, k, D_l1_exact = 1L)])
u_full <- merge(u_full, s2_all[, .(f, q_idx, k, w_tot, w0)], by = c("f", "q_idx", "k"), all.x = TRUE)
u_full <- merge(u_full, lag_h, by = c("f", "q_idx", "k"), all.x = TRUE)
u_full[is.na(w_tot), w_tot := 0.0]
u_full[is.na(D_l1_exact), D_l1_exact := 0L]

fq_w0 <- unique(s2_all[, .(f, q_idx, w0_fq = w0)])
u_full <- merge(u_full, fq_w0, by = c("f", "q_idx"), all.x = FALSE)
u_full <- u_full[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
u_full[, rel_w := w_tot / pmax(w0_fq, 1e-4)]

# Restrict to fund-quarters that have at least one lagged holding in s2_all (so t-1 is observed)
fq_has_l1 <- u_full[, .(n_l1 = sum(D_l1_exact)), by = .(f, q_idx)][n_l1 >= 10L]
u_full <- merge(u_full, fq_has_l1[, .(f, q_idx)], by = c("f", "q_idx"))

fs_u <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_full)
u_full[, cf_v := resid(fs_u)]
u_full[, fq_id := .GRP, by = .(f, q_idx)]

# Four support sets on the exact same fund-quarters:
# (a) Contemporaneous held S_{ft} (baseline Stage-2)
# (b) Continuing holdings S_{f,t-1} \cap S_{ft} (predetermined positive sufficient set)
# (c) Full lagged holdings S_{f,t-1} (includes exits to w=0 at t -> zero contemporaneous selection!)
# (d) Two-quarter union S_{f,t-1} \cup S_{ft} (CGI 2021 union sufficient set)
m_s2_base <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                    data = u_full[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_cont <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                    data = u_full[D == 1L & D_l1_exact == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_lag  <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                    data = u_full[D_l1_exact == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_uni  <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                    data = u_full[D == 1L | D_l1_exact == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_c_lin <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                    data = u_full[D == 1L & D_l1_exact == 1L & rel_w > 0], cluster = ~f, notes = FALSE, warn = FALSE)

cgi_tab <- data.table(
  support = c("Contemporaneous S_ft (IV-PPML)",
              "Continuing S_{f,t-1} cap S_ft (IV-PPML)",
              "Continuing S_{f,t-1} cap S_ft (Linear 2SLS)",
              "Predetermined lagged S_{f,t-1} incl. exits (IV-PPML)",
              "Two-quarter union S_{f,t-1} cup S_ft (IV-PPML)"),
  N  = c(nobs(m_s2_base), nobs(m_s2_cont), nobs(m_s2_c_lin), nobs(m_s2_lag), nobs(m_s2_uni)),
  b0 = c(coef(m_s2_base)[["lme"]], coef(m_s2_cont)[["lme"]], coef(m_s2_c_lin)[["lme"]],
         coef(m_s2_lag)[["lme"]],  coef(m_s2_uni)[["lme"]]),
  se = c(se(m_s2_base)[["lme"]],   se(m_s2_cont)[["lme"]],   se(m_s2_c_lin)[["lme"]],
         se(m_s2_lag)[["lme"]],    se(m_s2_uni)[["lme"]])
)
cgi_tab[, elast := 1.0 - b0]
print(cgi_tab)
rm(u_full, lag_h); gc()

# ==============================================================================
# CHECK 2: BARSEGHYAN, MOLINARI & THIRKETTLE (2021) PREFERENCE-DEPENDENT phi(delta)
# ==============================================================================
cat("\n======================================================================\n")
cat("CHECK 2: Barseghyan, Molinari & Thirkettle (2021) M4-PrefDep (phi(delta))\n")
cat("======================================================================\n")

s1_tr <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))

s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_tr <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f)
b_s2 <- coef(m_s2_tr)
fs_tr <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw)
bf_tr <- coef(fs_tr)

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) dt[, ipw := 1.0]
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                  bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                  bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe +
                    b_s2[["op"]] * op + b_s2[["inv"]] * inv +
                    b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe),
                              bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, is_test = FALSE)
te_dt <- prep_panel(s1_te, is_test = TRUE)

iE <- which(tr_dt$D_l1 == 0L); iR <- which(tr_dt$D_l1 == 1L)
D_E <- tr_dt$D[iE]; w_E <- tr_dt$ipw[iE]; d0_E <- tr_dt$D_fk0[iE]
dist_E <- tr_dt$style_dist[iE]; lme_E <- tr_dt$lme_z[iE]; del_E <- tr_dt$delta_s2[iE]; sl_E <- tr_dt$slot_logit[iE]
D_R <- tr_dt$D[iR]; w_R <- tr_dt$ipw[iR]; dist_R <- tr_dt$style_dist[iR]; del_R <- tr_dt$delta_s2[iR]; sl_R <- tr_dt$slot_logit[iR]
W_tot <- sum(w_E) + sum(w_R)

# 12-parameter M4-PrefDep: adds psi_del * del_E inside phi!
# par = (g0, g_sl, c_s2, s_c, psi0, psi_d0, psi_dist, psi_lme, psi_del, tau0, tau_del, tau_dist)
nll_prefdep <- function(par) {
  phi <- plogis(par[5] + par[6] * d0_E + par[7] * dist_E + par[8] * lme_E + par[9] * del_E)
  qE  <- plogis(par[1] + par[2] * sl_E + par[3] * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
  mu  <- plogis(par[10] + par[11] * del_R + par[12] * dist_R)
  qR  <- plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4])
  pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
  -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) +
    sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))) / W_tot
}

grad_prefdep <- function(par) {
  phi <- plogis(par[5] + par[6] * d0_E + par[7] * dist_E + par[8] * lme_E + par[9] * del_E)
  qE  <- plogis(par[1] + par[2] * sl_E + par[3] * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
  rE  <- -w_E * (D_E / pE - (1 - D_E) / (1 - pE)) / W_tot
  dE_q <- rE * phi * qE * (1 - qE)
  dE_p <- rE * qE * phi * (1 - phi)

  mu  <- plogis(par[10] + par[11] * del_R + par[12] * dist_R)
  qR  <- plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4])
  pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
  rR  <- -w_R * (D_R / pR - (1 - D_R) / (1 - pR)) / W_tot
  dR_q <- rR * mu * qR * (1 - qR)
  dR_m <- rR * (qR - 1) * mu * (1 - mu)

  c(
    sum(dE_q) + sum(dR_q),
    sum(dE_q * sl_E) + sum(dR_q * sl_R),
    sum(dE_q * del_E) + sum(dR_q * del_R),
    sum(dR_q),
    sum(dE_p),
    sum(dE_p * d0_E),
    sum(dE_p * dist_E),
    sum(dE_p * lme_E),
    sum(dE_p * del_E),
    sum(dR_m),
    sum(dR_m * del_R),
    sum(dR_m * dist_R)
  )
}

# Initialize cleanly near empirical M4 estimates
p_init <- c(-1.5, 0.5, 0.28, 1.20, -2.0, 2.0, -0.70, 0.70, 0.0, -1.80, -0.90, 0.0)
opt_pd <- optim(p_init, nll_prefdep, grad_prefdep, method = "BFGS", control = list(maxit = 400, reltol = 1e-10))
p_pd <- opt_pd$par
names(p_pd) <- c("g0", "g_slot", "c_s2", "s_cost", "psi0", "psi_d0", "psi_dist", "psi_lme", "psi_del", "tau0", "tau_del", "tau_dist")

# Evaluate strictly OOS on 2017-2023 holdout (3.56M rows)
jE <- which(te_dt$D_l1 == 0L); jR <- which(te_dt$D_l1 == 1L)
phi_te <- plogis(p_pd["psi0"] + p_pd["psi_d0"] * te_dt$D_fk0[jE] + p_pd["psi_dist"] * te_dt$style_dist[jE] +
                 p_pd["psi_lme"] * te_dt$lme_z[jE] + p_pd["psi_del"] * te_dt$delta_s2[jE])
qE_te  <- plogis(p_pd["g0"] + p_pd["g_slot"] * te_dt$slot_logit[jE] + p_pd["c_s2"] * te_dt$delta_s2[jE])
pE_te  <- pmin(pmax(phi_te * qE_te, 1e-12), 1 - 1e-12)
mu_te  <- plogis(p_pd["tau0"] + p_pd["tau_del"] * te_dt$delta_s2[jR] + p_pd["tau_dist"] * te_dt$style_dist[jR])
qR_te  <- plogis(p_pd["g0"] + p_pd["g_slot"] * te_dt$slot_logit[jR] + p_pd["c_s2"] * te_dt$delta_s2[jR] + p_pd["s_cost"])
pR_te  <- pmin(pmax((1 - mu_te) + mu_te * qR_te, 1e-12), 1 - 1e-12)

ll_E <- -mean(te_dt$D[jE] * log(pE_te) + (1 - te_dt$D[jE]) * log(1 - pE_te))
ll_R <- -mean(te_dt$D[jR] * log(pR_te) + (1 - te_dt$D[jR]) * log(1 - pR_te))
ll_all <- (ll_E * length(jE) + ll_R * length(jR)) / nrow(te_dt)

# Top-10% entrant capture
te_e <- te_dt[jE, .(f, q_idx, D, pE = pE_te)]
te_e[, rk := frank(-pE, ties.method = "average") / .N, by = .(f, q_idx)]
top10_pd <- te_e[D == 1L, mean(rk <= 0.10)]

cat(sprintf("M4-PrefDep (12 params, conv = %d) vs M4 (11 params) on 2017-2023 Holdout (N = %d):\n", opt_pd$convergence, nrow(te_dt)))
cat(sprintf("  OOS log-loss: M4-PrefDep = %.5f (Entry %.5f, Retain %.5f, Top-10%% %.1f%%)\n",
            ll_all, ll_E, ll_R, 100 * top10_pd))
cat(sprintf("  Mean phi = %.1f%% | Mean mu = %.1f%% | c_s2 = %+.3f | s_cost = %.3f | psi_del = %+.3f\n",
            100 * mean(phi_te), 100 * mean(mu_te), p_pd["c_s2"], p_pd["s_cost"], p_pd["psi_del"]))
print(round(p_pd, 4))

# ==============================================================================
# CHECK 3: CATTANEO, MA, MASATLIOGLU & SULEYMANOV (2020) MENU-SIZE MONOTONICITY
# ==============================================================================
cat("\n======================================================================\n")
cat("CHECK 3: Cattaneo et al. (2020) Menu-Size Monotonicity Check\n")
cat("======================================================================\n")

# Test whether entry probability into a fixed unheld stock (D == 1 | D_l1 == 0) declines
# as the Lipper peer universe size log(N_univ) expands, with fund + stock FE (and fund*stock FE)!
u_te <- te_dt[D_l1 == 0L, .(f, k, q_idx, D, log_U = log(N_univ), log_K = log(nh_l1),
                            delta_s2, lme_z, style_dist, D_fk0)]
u_tr <- tr_dt[D_l1 == 0L, .(f, k, q_idx, D, ipw, log_U = log(N_univ), log_K = log(nh_l1),
                            delta_s2, lme_z, style_dist, D_fk0)]

# Logit & LPM on 2003-2016 (long time variation in |U_ft| across 56 quarters!)
m_ram_lpm  <- feols(I(1e4 * D) ~ log_U + log_K + delta_s2 + lme_z + style_dist + D_fk0 | f + k,
                    data = u_tr, weights = ~ipw, cluster = ~f + q_idx)
m_ram_logit <- feglm(D ~ log_U + log_K + delta_s2 + lme_z + style_dist + D_fk0 | f + k,
                     data = u_tr, family = binomial(), weights = ~ipw, cluster = ~f + q_idx, notes = FALSE, warn = FALSE)
m_ram_te   <- feols(I(1e4 * D) ~ log_U + log_K + delta_s2 + lme_z + style_dist + D_fk0 | f + k,
                    data = u_te, cluster = ~f + q_idx)

cat(sprintf("2003-2016 (56 qtrs, N = %d unheld rows, f + k FE, cluster ~f + q_idx):\n", nrow(u_tr)))
cat(sprintf("  LPM (bp):   d Pr(Entry) / d ln|U_ft| = %+.2f bp (SE %.2f, t = %.2f) | d / d ln(K) = %+.2f bp (SE %.2f)\n",
            coef(m_ram_lpm)[["log_U"]], se(m_ram_lpm)[["log_U"]], coef(m_ram_lpm)[["log_U"]] / se(m_ram_lpm)[["log_U"]],
            coef(m_ram_lpm)[["log_K"]], se(m_ram_lpm)[["log_K"]]))
cat(sprintf("  Logit:      d logit(P) / d ln|U_ft|  = %+.3f (SE %.3f, t = %.2f) | d / d ln(K) = %+.3f (SE %.3f)\n",
            coef(m_ram_logit)[["log_U"]], se(m_ram_logit)[["log_U"]], coef(m_ram_logit)[["log_U"]] / se(m_ram_logit)[["log_U"]],
            coef(m_ram_logit)[["log_K"]], se(m_ram_logit)[["log_K"]]))
cat(sprintf("2017-2023 (full unsubsampled, N = %d unheld rows, f + k FE, cluster ~f + q_idx):\n", nrow(u_te)))
cat(sprintf("  LPM (bp):   d Pr(Entry) / d ln|U_ft| = %+.2f bp (SE %.2f, t = %.2f) | d / d ln(K) = %+.2f bp (SE %.2f)\n",
            coef(m_ram_te)[["log_U"]], se(m_ram_te)[["log_U"]], coef(m_ram_te)[["log_U"]] / se(m_ram_te)[["log_U"]],
            coef(m_ram_te)[["log_K"]], se(m_ram_te)[["log_K"]]))

saveRDS(list(
  cgi_tab = cgi_tab,
  m4_prefdep = list(par = p_pd, conv = opt_pd$convergence, ll_all = ll_all, ll_E = ll_E, ll_R = ll_R,
                    top10 = top10_pd, mean_phi = mean(phi_te), mean_mu = mean(mu_te)),
  ram_tr_lpm = coeftable(m_ram_lpm),
  ram_tr_logit = coeftable(m_ram_logit),
  ram_te_lpm = coeftable(m_ram_te)
), p_aad("res_02c_lit_robustness.rds"))
cat(sprintf("[%.1fs] Saved res_02c_lit_robustness.rds. Done.\n", proc.time()[["elapsed"]] - t0))
