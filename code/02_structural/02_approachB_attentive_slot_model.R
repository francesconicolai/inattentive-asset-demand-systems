# ==============================================================================
# Attentive Asset Demand - Prototype Script 02 (Approach B: Structural AA Models)
# File: code/02_approachB_attentive_slot_model.R
# Purpose:
#   Test B1 (Proposition 4 - Resolving Upward-Sloping Single-Stage Demand):
#     Compare Single-Stage IV-PPML / KY19 GMM (pooling zeros in U_ft) against
#     Stage-2 Conditional-on-Consideration (w > 0) and Stage-1 Consideration
#     across 13F institutions and CRSP active mutual funds (overall & by Lipper).
#   Test B2 (Factored Abaluck-Adams Hybrid Attentive K-Slot Estimator):
#     Train 4 nested Stage-1 models on 2003-2016 (excluding all merger windows):
#       (M1) Full-Consideration Shared-Score K-Slot (phi = 1, mu = 1)
#       (M2) DSC-Only Incumbent Inattention         (phi = 1, mu = Lambda(w'tau))
#       (M3) ASC-Only Pipeline Consideration        (phi = Lambda(z'psi), mu = 1)
#       (M4) Hybrid Attentive K-Slot (DSC + ASC)    (phi = Lambda(z'psi), mu = Lambda(w'tau))
#     Evaluate strictly out-of-sample on 2017-2023 holdout (kslot_test_2017_2023.parquet)
#     and compute decomposed two-stage own-price elasticities.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(fixest)
})

setFixest_nthreads(N_THREADS)
t0_script <- proc.time()[3]

cat("======================================================================\n")
cat("TEST B1: Single-Stage Zeros Bias & KY19 Upward-Sloping Demand Anomaly\n")
cat("======================================================================\n")

# 1A. Inspect 13F & MF unconstrained b0 >= 1 violations in KY19 replication bundle
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
cat("13F Institutions (KY19 Replication, 2005-2017):\n")
if ("b0_gmm" %in% names(r13)) {
  b13_sum <- r13[, .(
    n_obs          = .N,
    share_lin_ge1  = mean(b0_lin >= 1.0, na.rm = TRUE),
    aum_lin_ge1    = sum(aum * (b0_lin >= 1.0), na.rm = TRUE) / sum(aum, na.rm = TRUE),
    share_gmm_cap  = mean(b0_gmm >= 0.989, na.rm = TRUE),
    aum_gmm_cap    = sum(aum * (b0_gmm >= 0.989), na.rm = TRUE) / sum(aum, na.rm = TRUE),
    med_b0_lin     = median(b0_lin, na.rm = TRUE),
    med_b0_gmm     = median(b0_gmm, na.rm = TRUE)
  ), by = .(type, type_name)]
  print(b13_sum)
} else {
  print(names(r13))
}

# 1B. Direct Apples-to-Apples Proposition 4 Test on Full Lipper Universe Panel
# Load kslot_full_u_eval.parquet (full unsubsampled U_ft for 635 active funds across benchmark quarters)
# and attach portfolio weights w_tot and w0 from kslot_stage2.parquet!
u_full <- setDT(read_parquet(p_iia("kslot_full_u_eval.parquet")))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
u_full <- merge(u_full, s2_all[, .(f, q_idx, k, w_tot, w0)], by = c("f", "q_idx", "k"), all.x = TRUE)
u_full[is.na(w_tot), w_tot := 0.0]
# Fill fund-quarter w0 for zero-weight rows from positive rows of same (f, q_idx)
fq_w0 <- unique(s2_all[, .(f, q_idx, w0_fq = w0)])
u_full <- merge(u_full, fq_w0, by = c("f", "q_idx"), all.x = FALSE)
u_full <- u_full[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
u_full[, rel_w := w_tot / pmax(w0_fq, 1e-4)]  # KY19 dependent variable in levels: w_{fkt} / w_{f0t} >= 0!

# Exact fund-stock-quarter KY19 leave-one-out first-stage control function residual
fs_u <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_full)
u_full[, cf_v := resid(fs_u)]
u_full[, fq_id := .GRP, by = .(f, q_idx)]

# Compare on the EXACT SAME fund-quarters (N = ~2.6M fund-stock-quarters):
# (i)   Single-Stage IV-PPML with Zeros (KY19 moment E[w_k/w_0 | Z] = exp(b0*lme + b'x + a_ft) on ALL k in U_ft!)
# (ii)  Stage-2 Conditional-on-Consideration IV-PPML & Linear 2SLS on Held Stocks (D == 1, w_k > 0 only!)
# (iii) Stage-1 Inclusion Logit on U_ft (Pr(D = 1 | Z))
m_1stage_zeros <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                         data = u_full, cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_ppml_pos  <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                         data = u_full[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_lin_pos   <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                        data = u_full[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE, warn = FALSE)
m_s1_logit_u   <- feglm(D ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                        data = u_full, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)

cat(sprintf("\nProposition 4 Test on Active Mutual Funds (Full Lipper Universe, N = %d, held = %d):\n",
            nrow(u_full), sum(u_full$D == 1L)))
cat(sprintf("  (1) Single-Stage IV-PPML WITH zeros (all U_ft): b0_lme = %+.4f (SE %.4f) -> implied elasticity 1 - b0 = %+.4f!\n",
            coef(m_1stage_zeros)[["lme"]], se(m_1stage_zeros)[["lme"]], 1.0 - coef(m_1stage_zeros)[["lme"]]))
cat(sprintf("  (2) Stage-2 IV-PPML on HELD only (D == 1):      b0_lme = %+.4f (SE %.4f) -> implied elasticity 1 - b0 = %+.4f\n",
            coef(m_s2_ppml_pos)[["lme"]], se(m_s2_ppml_pos)[["lme"]], 1.0 - coef(m_s2_ppml_pos)[["lme"]]))
cat(sprintf("  (3) Stage-2 Linear 2SLS on HELD only (D == 1):  b0_lme = %+.4f (SE %.4f) -> implied elasticity 1 - b0 = %+.4f\n",
            coef(m_s2_lin_pos)[["lme"]], se(m_s2_lin_pos)[["lme"]], 1.0 - coef(m_s2_lin_pos)[["lme"]]))
cat(sprintf("  (4) Stage-1 Inclusion Logit on U_ft:         alpha_lme = %+.4f (SE %.4f) [Large-cap visibility!]\n",
            coef(m_s1_logit_u)[["lme"]], se(m_s1_logit_u)[["lme"]]))

# Cross-Lipper-class check of Proposition 4: (b0_1stage - b0_stage2) vs Stage-1 alpha_lme!
lip_prop4 <- rbindlist(lapply(sort(unique(u_full$lipper)), function(lp) {
  d_lp <- u_full[lipper == lp]
  if (sum(d_lp$D == 1L) < 800L || uniqueN(d_lp$f) < 8L) return(NULL)
  f1 <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                        data = d_lp, notes = FALSE, warn = FALSE), error = function(e) NULL)
  f2 <- tryCatch(feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                       data = d_lp[D == 1L & rel_w > 0], notes = FALSE, warn = FALSE), error = function(e) NULL)
  fs1 <- tryCatch(feglm(D ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                        data = d_lp, family = binomial(), notes = FALSE, warn = FALSE), error = function(e) NULL)
  if (is.null(f1) || is.null(f2) || is.null(fs1)) return(NULL)
  data.table(
    lipper     = lp,
    n_funds    = uniqueN(d_lp$f),
    b0_1stage  = coef(f1)[["lme"]],
    b0_stage2  = coef(f2)[["lme"]],
    wedge      = coef(f1)[["lme"]] - coef(f2)[["lme"]],
    alpha_s1   = coef(fs1)[["lme"]]
  )
}))
cat(sprintf("Across %d Lipper classes:\n", nrow(lip_prop4)))
cat(sprintf("  Share violating downward-sloping demand (b0 >= 1): Single-Stage = %.1f%% vs Stage-2 Held = %.1f%%\n",
            100 * mean(lip_prop4$b0_1stage >= 1.0), 100 * mean(lip_prop4$b0_stage2 >= 1.0)))
cat(sprintf("  Mean wedge (b0_1stage - b0_stage2) = %+.3f; corr(wedge, alpha_s1) = %+.3f\n",
            mean(lip_prop4$wedge), cor(lip_prop4$wedge, lip_prop4$alpha_s1)))
rm(u_full); gc()

cat("\n======================================================================\n")
cat("TEST B2: Factored Abaluck-Adams Hybrid Attentive K-Slot Estimation\n")
cat("======================================================================\n")

# Load 2003-2016 training panel (kslot_stage1_cre.parquet) and 2017-2023 holdout (kslot_test_2017_2023.parquet)
s1_tr <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))

# Stage-2 conviction score delta_hat from 2003-2016 non-event training positive holdings ONLY (strictly pre-holdout!)
s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_tr <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f)
b_s2 <- coef(m_s2_tr)

# First-stage fitted lme on training vs holdout (using training coefficients so zero look-ahead!)
fs_tr <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw)
bf_tr <- coef(fs_tr)

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) {
    dt[, ipw := 1.0]  # kslot_test_2017_2023 is the FULL unsubsampled Lipper universe!
  }
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                  bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                  bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  # Stage-2 conviction index delta_hat (demeaned within quarter so scale is stationary across years)
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe +
                    b_s2[["op"]] * op + b_s2[["inv"]] * inv +
                    b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]

  # Fund-specific pre-determined style distance: Euclidean distance of (lme, lbe, op, inv, beta) from fund's Mundlak/prior style!
  # Note: m_lme, m_lbe, ... in s1_tr / s1_te are fund-stock or fund means; compute fund's lagged held style bar_z_f at (f, q_idx)!
  f_style <- dt[D_l1 == 1L, .(
    bar_lme  = mean(lme),
    bar_lbe  = mean(lbe),
    bar_op   = mean(op),
    bar_beta = mean(beta),
    U_size   = NA_real_
  ), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]

  # Style mandate distance (standardized): closer = 0, atypical = large positive
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  # Baseline slot ratio logit: qlogis(nh_l1 / N_univ) — strictly lagged (known at t-1)!
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, is_test = FALSE)
te_dt <- prep_panel(s1_te, is_test = TRUE)
cat(sprintf("Prepared panels: Train (2003-2016) = %d rows (%d funds); Holdout (2017-2023) = %d rows (%d funds)\n",
            nrow(tr_dt), uniqueN(tr_dt$f), nrow(te_dt), uniqueN(te_dt$f)))

# Fast vectorized log-likelihood for the 4 nested Stage-1 models:
# Unheld (D_l1 == 0):    P_E = phi * q_E
#   phi = plogis(psi_0 + psi_d0 * D_fk0 + psi_dist * style_dist + psi_lme * lme_z)
#   q_E = plogis(g_0 + g_slot * slot_logit + c_s2 * delta_s2)
# Incumbent (D_l1 == 1): P_R = (1 - mu) + mu * q_R
#   mu  = plogis(tau_0 + tau_del * delta_s2 + tau_dist * style_dist)
#   q_R = plogis(g_0 + g_slot * slot_logit + c_s2 * delta_s2 + s_cost)

idx_E_tr <- which(tr_dt$D_l1 == 0L)
idx_R_tr <- which(tr_dt$D_l1 == 1L)

D_E   <- tr_dt$D[idx_E_tr];          w_E    <- tr_dt$ipw[idx_E_tr]
d0_E  <- tr_dt$D_fk0[idx_E_tr];      dist_E <- tr_dt$style_dist[idx_E_tr]
lme_E <- tr_dt$lme_z[idx_E_tr];      del_E  <- tr_dt$delta_s2[idx_E_tr]
sl_E  <- tr_dt$slot_logit[idx_E_tr]

D_R    <- tr_dt$D[idx_R_tr];         w_R    <- tr_dt$ipw[idx_R_tr]
dist_R <- tr_dt$style_dist[idx_R_tr]; del_R <- tr_dt$delta_s2[idx_R_tr]
sl_R   <- tr_dt$slot_logit[idx_R_tr]

W_tot_tr <- sum(w_E) + sum(w_R)

eval_model <- function(par, mode = "hybrid", dt_eval = NULL) {
  # Unpack parameters according to mode
  if (mode == "m1_rational") {
    # par: g0, g_slot, c_s2, s_cost (4 params; phi = 1, mu = 1)
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0
    tau0 <- 50; tau_del <- 0; tau_dist <- 0
  } else if (mode == "m2_dsc") {
    # par: g0, g_slot, c_s2, s_cost, tau0, tau_del, tau_dist (7 params; phi = 1)
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0
    tau0 <- par[5]; tau_del <- par[6]; tau_dist <- par[7]
  } else if (mode == "m3_asc") {
    # par: g0, g_slot, c_s2, s_cost, psi0, psi_d0, psi_dist, psi_lme (8 params; mu = 1)
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- 50; tau_del <- 0; tau_dist <- 0
  } else {
    # m4_hybrid: 11 params
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
  }

  if (is.null(dt_eval)) {
    phi <- if (psi0 >= 40) 1.0 else plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E)
    qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)

    mu  <- if (tau0 >= 40) 1.0 else plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
    qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)

    nll <- -(sum(w_E * (D_E * log(pE) + (1.0 - D_E) * log(1.0 - pE))) +
             sum(w_R * (D_R * log(pR) + (1.0 - D_R) * log(1.0 - pR)))) / W_tot_tr
    return(nll)
  } else {
    iE <- which(dt_eval$D_l1 == 0L)
    iR <- which(dt_eval$D_l1 == 1L)
    phi <- if (psi0 >= 40) rep(1.0, length(iE)) else
      plogis(psi0 + psi_d0 * dt_eval$D_fk0[iE] + psi_dist * dt_eval$style_dist[iE] + psi_lme * dt_eval$lme_z[iE])
    qE  <- plogis(g0 + g_sl * dt_eval$slot_logit[iE] + c_s2 * dt_eval$delta_s2[iE])
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)

    mu  <- if (tau0 >= 40) rep(1.0, length(iR)) else
      plogis(tau0 + tau_del * dt_eval$delta_s2[iR] + tau_dist * dt_eval$style_dist[iR])
    qR  <- plogis(g0 + g_sl * dt_eval$slot_logit[iR] + c_s2 * dt_eval$delta_s2[iR] + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)

    DE_t <- dt_eval$D[iE]; DR_t <- dt_eval$D[iR]
    wE_t <- dt_eval$ipw[iE]; wR_t <- dt_eval$ipw[iR]

    ll_E    <- -sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) / sum(wE_t)
    ll_R    <- -sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR))) / sum(wR_t)
    ll_all  <- -(sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) +
                 sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR)))) / (sum(wE_t) + sum(wR_t))
    br_all  <- (sum(wE_t * (DE_t - pE)^2) + sum(wR_t * (DR_t - pR)^2)) / (sum(wE_t) + sum(wR_t))

    # Also compute out-of-sample entrant percentile rank within each (f, q_idx) among D_l1 == 0!
    tmp_e <- data.table(f = dt_eval$f[iE], q_idx = dt_eval$q_idx[iE], D = DE_t, pE = pE, phi = phi, N_u = dt_eval$N_univ[iE])
    rk_dt <- tmp_e[, {
      if (sum(D) > 0L && .N > 10L) {
        rk <- frank(pE, ties.method = "average") / .N
        .(ent_rk = mean(rk[D == 1L]), top10 = mean(rk[D == 1L] >= 0.90), exp_C = sum(phi))
      } else {
        .(ent_rk = NA_real_, top10 = NA_real_, exp_C = sum(phi))
      }
    }, by = .(f, q_idx)]

    list(
      ll_all   = ll_all,
      ll_E     = ll_E,
      ll_R     = ll_R,
      brier    = br_all,
      ent_rk   = mean(rk_dt$ent_rk, na.rm = TRUE),
      top10    = mean(rk_dt$top10, na.rm = TRUE),
      mean_phi = weighted.mean(phi, wE_t),
      mean_C   = mean(rk_dt$exp_C, na.rm = TRUE),
      mean_mu  = weighted.mean(mu, wR_t)
    )
  }
}

grad_model <- function(par, mode = "hybrid") {
  if (mode == "m1_rational") {
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0
    tau0 <- 50; tau_del <- 0; tau_dist <- 0
  } else if (mode == "m2_dsc") {
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0
    tau0 <- par[5]; tau_del <- par[6]; tau_dist <- par[7]
  } else if (mode == "m3_asc") {
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- 50; tau_del <- 0; tau_dist <- 0
  } else {
    g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
  }

  phi <- if (psi0 >= 40) 1.0 else plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E)
  qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)

  mu  <- if (tau0 >= 40) 1.0 else plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
  qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
  pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)

  # Exact analytical score of log-likelihood wrt linear predictors:
  s_eta_qE  <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - qE)
  s_eta_qR  <- w_R * ((D_R - pR) / pR) * qR

  g_g0   <- -(sum(s_eta_qE) + sum(s_eta_qR)) / W_tot_tr
  g_gsl  <- -(sum(s_eta_qE * sl_E) + sum(s_eta_qR * sl_R)) / W_tot_tr
  g_cs2  <- -(sum(s_eta_qE * del_E) + sum(s_eta_qR * del_R)) / W_tot_tr
  g_sc   <- -sum(s_eta_qR) / W_tot_tr

  if (mode == "m1_rational") return(c(g_g0, g_gsl, g_cs2, g_sc))

  if (mode %in% c("m3_asc", "m4_hybrid")) {
    s_eta_phi <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - phi)
    g_p0   <- -sum(s_eta_phi) / W_tot_tr
    g_pd0  <- -sum(s_eta_phi * d0_E) / W_tot_tr
    g_pdst <- -sum(s_eta_phi * dist_E) / W_tot_tr
    g_plme <- -sum(s_eta_phi * lme_E) / W_tot_tr
    if (mode == "m3_asc") return(c(g_g0, g_gsl, g_cs2, g_sc, g_p0, g_pd0, g_pdst, g_plme))
  }

  s_eta_mu <- -w_R * ((D_R - pR) / pR) * (1.0 - mu)
  g_t0   <- -sum(s_eta_mu) / W_tot_tr
  g_tdel <- -sum(s_eta_mu * del_R) / W_tot_tr
  g_tdst <- -sum(s_eta_mu * dist_R) / W_tot_tr

  if (mode == "m2_dsc") return(c(g_g0, g_gsl, g_cs2, g_sc, g_t0, g_tdel, g_tdst))
  c(g_g0, g_gsl, g_cs2, g_sc, g_p0, g_pd0, g_pdst, g_plme, g_t0, g_tdel, g_tdst)
}

cat("Fitting M1 (Rational Shared-Score K-Slot)...\n")
fit_m1 <- optim(c(0.0, 1.0, 0.5, 6.0), eval_model, gr = grad_model, mode = "m1_rational",
                method = "BFGS", control = list(maxit = 200L, reltol = 1e-10))

cat("Fitting M2 (DSC-Only Incumbent Inattention)...\n")
p0_m2 <- c(fit_m1$par, -1.0, -0.3, 0.2)
fit_m2 <- optim(p0_m2, eval_model, gr = grad_model, mode = "m2_dsc",
                method = "BFGS", control = list(maxit = 250L, reltol = 1e-10))

cat("Fitting M3 (ASC-Only Pipeline Consideration)...\n")
p0_m3 <- c(-1.0, 1.0, 0.5, 4.0, -1.5, 2.0, -0.5, 0.3)
fit_m3 <- optim(p0_m3, eval_model, gr = grad_model, mode = "m3_asc",
                method = "BFGS", control = list(maxit = 300L, reltol = 1e-10))

cat("Fitting M4 (Full Abaluck-Adams Hybrid Attentive K-Slot)...\n")
p0_m4 <- c(fit_m3$par, -1.0, -0.3, 0.2)
fit_m4 <- optim(p0_m4, eval_model, gr = grad_model, mode = "m4_hybrid",
                method = "BFGS", control = list(maxit = 400L, reltol = 1e-10))

names_m4 <- c("g0", "g_slot", "c_s2", "s_cost",
              "psi0", "psi_Dfk0", "psi_style_dist", "psi_lme",
              "tau0", "tau_delta", "tau_style_dist")
names(fit_m4$par) <- names_m4
cat("\nEstimated M4 (Hybrid Attentive K-Slot) Parameters on 2003-2016:\n")
print(round(fit_m4$par, 4))

# Strict Out-of-Sample Evaluation on 2017-2023 Holdout (N = ~4.8M unsubsampled rows!)
cat("\nEvaluating M1..M4 strictly out-of-sample on 2017-2023 holdout...\n")
ev_m1 <- eval_model(fit_m1$par, "m1_rational", te_dt)
ev_m2 <- eval_model(fit_m2$par, "m2_dsc",      te_dt)
ev_m3 <- eval_model(fit_m3$par, "m3_asc",      te_dt)
ev_m4 <- eval_model(fit_m4$par, "m4_hybrid",   te_dt)

oos_tab <- rbindlist(list(
  as.data.table(c(list(model = "M1: Rational Shared-Score K-Slot (phi=1, mu=1)"), ev_m1)),
  as.data.table(c(list(model = "M2: DSC Incumbent Inattention (phi=1, mu<1)"),    ev_m2)),
  as.data.table(c(list(model = "M3: ASC Pipeline Consideration (phi<1, mu=1)"),   ev_m3)),
  as.data.table(c(list(model = "M4: AA Hybrid Attentive K-Slot (phi<1, mu<1)"),   ev_m4))
))
print(oos_tab[, .(model, ll_all = round(ll_all, 5), ll_E = round(ll_E, 5), ll_R = round(ll_R, 5),
                  ent_rk = round(100 * ent_rk, 1), top10 = round(100 * top10, 1),
                  mean_phi = round(100 * mean_phi, 2), mean_C = round(mean_C, 1),
                  mean_mu = round(100 * mean_mu, 1))])

# Compare Structural Switching Cost Reduction (exact analogue of AA Table 4: $1,224 -> $287!)
cat(sprintf("\nStructural Switching Cost Parameter s_cost (log-odds units, AA Table 4 analogue):\n"))
cat(sprintf("  M1 (Full Consideration): s_cost = %.3f | M2 (DSC): %.3f | M3 (ASC): %.3f | M4 (AA Hybrid): %.3f\n",
            fit_m1$par[4], fit_m2$par[4], fit_m3$par[4], fit_m4$par[["s_cost"]]))

res_B <- list(
  b13_sum = if (exists("b13_sum")) b13_sum else NULL,
  prop4_pool = data.table(
    spec = c("1-Stage IV-PPML with Zeros", "Stage-2 IV-PPML (Held>0)", "Stage-2 Linear 2SLS (Held>0)", "Stage-1 Inclusion Logit"),
    b_lme = c(coef(m_1stage_zeros)[["lme"]], coef(m_s2_ppml_pos)[["lme"]], coef(m_s2_lin_pos)[["lme"]], coef(m_s1_logit_u)[["lme"]]),
    se_lme = c(se(m_1stage_zeros)[["lme"]],  se(m_s2_ppml_pos)[["lme"]],  se(m_s2_lin_pos)[["lme"]],  se(m_s1_logit_u)[["lme"]])
  ),
  lip_prop4 = lip_prop4,
  fit_m1 = fit_m1,
  fit_m2 = fit_m2,
  fit_m3 = fit_m3,
  fit_m4 = fit_m4,
  oos_tab = oos_tab
)
saveRDS(res_B, p_aad("res_approach_B.rds"))
fwrite(oos_tab, p_out("approachB_oos_2017_2023.csv"))
fwrite(lip_prop4, p_out("approachB_prop4_by_lipper.csv"))
cat(sprintf("\nApproach B finished in %.1fs. Saved to %s\n", proc.time()[3] - t0_script, p_aad("res_approach_B.rds")))
