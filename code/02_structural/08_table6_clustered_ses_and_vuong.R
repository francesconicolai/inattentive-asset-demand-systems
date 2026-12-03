# ==============================================================================
# Attentive Asset Demand - Script 08: Fund-Clustered SEs & OOS Vuong Tests (Table 6)
# File: code/08_table6_clustered_ses_and_vuong.R
# Purpose:
#   1. Compute exact fund-clustered sandwich standard errors (320 training funds)
#      for switching cost s_hat and delta-method SE for mean consideration phi_bar
#      across all 7 models in Table 6 (M1, M1-Rich, M2, M3, M4, M4-PrefDep, M4-IBES).
#   2. Compute exact fund-clustered out-of-sample log-likelihood difference tests
#      (256 holdout funds, 3,559,535 observations) for M4 vs M1, M4 vs M1-Rich,
#      M4-PrefDep vs M4, and M4-IBES vs M4.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(fixest)
})
setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

# Load data & saved MLEs
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
s1_tr  <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te  <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))
sq     <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))
ibes_j <- sq[!is.na(q_idx), .(k, q_idx, numest)]

s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
b_s2  <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f))
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw))

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) dt[, ipw := 1.0]
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt <- merge(dt, ibes_j, by = c("k", "q_idx"), all.x = TRUE)
  dt[is.na(numest), numest := 0.0]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                  bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe + b_s2[["op"]] * op +
                    b_s2[["inv"]] * inv + b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  dt[, cov_v    := asinh(numest)]
  dt[, cov_z    := cov_v - weighted.mean(cov_v, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, FALSE)
te_dt <- prep_panel(s1_te, TRUE)
cat(sprintf("[%.1fs] Prepared panels: train=%d (%d funds), holdout=%d (%d funds)\n",
            proc.time()[["elapsed"]] - t0, nrow(tr_dt), uniqueN(tr_dt$f), nrow(te_dt), uniqueN(te_dt$f)))

# Load saved MLE parameter vectors
res_b    <- readRDS(p_aad("res_approach_B.rds"))
res_rich <- readRDS(p_aad("res_02b_m1_rich.rds"))
res_lit  <- readRDS(p_aad("res_02c_lit_robustness.rds"))
res_ibes <- readRDS(p_aad("res_m4_ibes_asinh.rds"))

# Training arrays
iE_tr <- which(tr_dt$D_l1 == 0L); iR_tr <- which(tr_dt$D_l1 == 1L)
f_E <- tr_dt$f[iE_tr]; f_R <- tr_dt$f[iR_tr]
D_E <- tr_dt$D[iE_tr]; w_E <- tr_dt$ipw[iE_tr]
d0_E <- tr_dt$D_fk0[iE_tr]; dist_E <- tr_dt$style_dist[iE_tr]
lme_E <- tr_dt$lme_z[iE_tr]; cov_E <- tr_dt$cov_z[iE_tr]
del_E <- tr_dt$delta_s2[iE_tr]; sl_E <- tr_dt$slot_logit[iE_tr]

D_R <- tr_dt$D[iR_tr]; w_R <- tr_dt$ipw[iR_tr]
dist_R <- tr_dt$style_dist[iR_tr]; del_R <- tr_dt$delta_s2[iR_tr]
sl_R <- tr_dt$slot_logit[iR_tr]

# Holdout arrays
iE_te <- which(te_dt$D_l1 == 0L); iR_te <- which(te_dt$D_l1 == 1L)

# Exact per-observation score matrix & predicted probabilities for all 6 structural models
score_and_pred <- function(par, mode) {
  # Unpack parameters
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0; psi_extra <- 0
  tau0 <- 50; tau_del <- 0; tau_dist <- 0
  has_phi <- FALSE; has_mu <- FALSE; extra_type <- "none"
  if (mode == "M2") {
    tau0 <- par[5]; tau_del <- par[6]; tau_dist <- par[7]; has_mu <- TRUE
  } else if (mode == "M3") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; has_phi <- TRUE
  } else if (mode == "M4") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
    has_phi <- TRUE; has_mu <- TRUE
  } else if (mode == "M4-PrefDep") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_extra <- par[9]
    tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
    has_phi <- TRUE; has_mu <- TRUE; extra_type <- "delta"
  } else if (mode == "M4-IBES") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_extra <- par[9]
    tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
    has_phi <- TRUE; has_mu <- TRUE; extra_type <- "cov"
  }

  x_extra_E <- if (extra_type == "delta") del_E else if (extra_type == "cov") cov_E else 0
  phi <- if (has_phi) plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_extra * x_extra_E) else rep(1.0, length(iE_tr))
  qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)

  mu  <- if (has_mu) plogis(tau0 + tau_del * del_R + tau_dist * dist_R) else rep(1.0, length(iR_tr))
  qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
  pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)

  # Exact observation-level scores of LOG-LIKELIHOOD (positive)
  s_qE  <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - qE)
  s_phi <- if (has_phi) w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - phi) else rep(0.0, length(iE_tr))
  s_qR  <- w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * qR * (1.0 - qR)
  s_mu  <- if (has_mu) w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * (1.0 - mu) * (qR - 1.0) else rep(0.0, length(iR_tr))

  K <- length(par)
  SE_mat <- matrix(0.0, nrow = length(iE_tr), ncol = K)
  SR_mat <- matrix(0.0, nrow = length(iR_tr), ncol = K)
  SE_mat[, 1] <- s_qE;  SE_mat[, 2] <- s_qE * sl_E;  SE_mat[, 3] <- s_qE * del_E
  SR_mat[, 1] <- s_qR;  SR_mat[, 2] <- s_qR * sl_R;  SR_mat[, 3] <- s_qR * del_R;  SR_mat[, 4] <- s_qR

  if (mode == "M2") {
    SR_mat[, 5] <- s_mu; SR_mat[, 6] <- s_mu * del_R; SR_mat[, 7] <- s_mu * dist_R
  } else if (mode == "M3") {
    SE_mat[, 5] <- s_phi; SE_mat[, 6] <- s_phi * d0_E; SE_mat[, 7] <- s_phi * dist_E; SE_mat[, 8] <- s_phi * lme_E
  } else if (mode == "M4") {
    SE_mat[, 5] <- s_phi; SE_mat[, 6] <- s_phi * d0_E; SE_mat[, 7] <- s_phi * dist_E; SE_mat[, 8] <- s_phi * lme_E
    SR_mat[, 9] <- s_mu;  SR_mat[, 10] <- s_mu * del_R; SR_mat[, 11] <- s_mu * dist_R
  } else if (mode %in% c("M4-PrefDep", "M4-IBES")) {
    SE_mat[, 5] <- s_phi; SE_mat[, 6] <- s_phi * d0_E; SE_mat[, 7] <- s_phi * dist_E; SE_mat[, 8] <- s_phi * lme_E
    SE_mat[, 9] <- s_phi * x_extra_E
    SR_mat[, 10] <- s_mu; SR_mat[, 11] <- s_mu * del_R; SR_mat[, 12] <- s_mu * dist_R
  }

  # Sum scores by fund f
  g_tot <- colSums(SE_mat) + colSums(SR_mat)
  list(g_tot = g_tot, SE_mat = SE_mat, SR_mat = SR_mat)
}

compute_sandwich <- function(par, mode) {
  K <- length(par)
  eps <- 1e-5
  H <- matrix(0.0, K, K)
  for (j in 1:K) {
    dp <- rep(0.0, K); dp[j] <- eps
    gp <- score_and_pred(par + dp, mode)$g_tot
    gm <- score_and_pred(par - dp, mode)$g_tot
    H[, j] <- -(gp - gm) / (2 * eps)   # Hessian of negative log-likelihood
  }
  H <- 0.5 * (H + t(H))

  sc <- score_and_pred(par, mode)
  dtE <- as.data.table(sc$SE_mat); dtE[, f := f_E]
  dtR <- as.data.table(sc$SR_mat); dtR[, f := f_R]
  gf  <- rbindlist(list(dtE, dtR))[, lapply(.SD, sum), by = f]
  G   <- as.matrix(gf[, -1])
  M   <- crossprod(G)
  nF  <- nrow(G)
  Hinv <- solve(H)
  V   <- (nF / (nF - 1)) * (Hinv %*% M %*% Hinv)

  # Delta-method SE for holdout mean_phi
  se_phi <- NA_real_
  if (mode %in% c("M3", "M4", "M4-PrefDep", "M4-IBES")) {
    x_ex_te <- if (mode == "M4-PrefDep") te_dt$delta_s2[iE_te] else if (mode == "M4-IBES") te_dt$cov_z[iE_te] else 0
    psi_idx <- if (mode %in% c("M4-PrefDep", "M4-IBES")) 5:9 else 5:8
    eta_te  <- par[5] + par[6] * te_dt$D_fk0[iE_te] + par[7] * te_dt$style_dist[iE_te] + par[8] * te_dt$lme_z[iE_te] +
               (if (length(psi_idx) == 5) par[9] * x_ex_te else 0)
    phi_te  <- plogis(eta_te)
    dphi    <- phi_te * (1.0 - phi_te)
    grad_phi <- rep(0.0, K)
    grad_phi[5] <- mean(dphi)
    grad_phi[6] <- mean(dphi * te_dt$D_fk0[iE_te])
    grad_phi[7] <- mean(dphi * te_dt$style_dist[iE_te])
    grad_phi[8] <- mean(dphi * te_dt$lme_z[iE_te])
    if (length(psi_idx) == 5) grad_phi[9] <- mean(dphi * x_ex_te)
    se_phi <- sqrt(as.numeric(t(grad_phi) %*% V %*% grad_phi))
  }

  se_vec <- sqrt(pmax(diag(V), 0))
  list(se_s = se_vec[4], se_phi = se_phi, se_all = se_vec)
}

# M1-Rich exact fund-clustered SE via fixest::feglm
m1_rich_fe <- feglm(
  D ~ slot_logit + delta_s2 + D_l1 + D_fk0 + style_dist + lme_z +
      D_l1:delta_s2 + D_l1:style_dist + D_l1:D_fk0 + D_l1:lme_z,
  data = tr_dt, weights = ~ipw, family = binomial(), cluster = ~f
)
# Effective switching cost in M1-Rich evaluated at mean incumbent covariates (matches res_02b_m1_rich.rds)
V_rich <- vcov(m1_rich_fe)
b_rich <- coef(m1_rich_fe)
inc_means <- tr_dt[D_l1 == 1L, .(
  delta_s2 = weighted.mean(delta_s2, ipw),
  style_dist = weighted.mean(style_dist, ipw),
  D_fk0 = weighted.mean(D_fk0, ipw),
  lme_z = weighted.mean(lme_z, ipw)
)]
c_vec <- rep(0.0, length(b_rich)); names(c_vec) <- names(b_rich)
c_vec["D_l1"] <- 1.0
c_vec["delta_s2:D_l1"] <- inc_means$delta_s2
c_vec["D_l1:style_dist"] <- inc_means$style_dist
c_vec["D_l1:D_fk0"] <- inc_means$D_fk0
c_vec["D_l1:lme_z"] <- inc_means$lme_z
s_rich_val <- sum(c_vec * b_rich)
se_s_rich  <- sqrt(as.numeric(t(c_vec) %*% V_rich %*% c_vec))

models <- list(
  M1         = list(par = unname(res_b$fit_m1$par), mode = "M1"),
  M2         = list(par = unname(res_b$fit_m2$par), mode = "M2"),
  M3         = list(par = unname(res_b$fit_m3$par), mode = "M3"),
  M4         = list(par = unname(res_b$fit_m4$par), mode = "M4"),
  M4_PrefDep = list(par = unname(res_lit$m4_prefdep$par), mode = "M4-PrefDep"),
  M4_IBES    = list(par = unname(res_ibes$fit$par), mode = "M4-IBES")
)

se_rows <- rbindlist(lapply(names(models), function(nm) {
  m <- models[[nm]]
  sw <- compute_sandwich(m$par, m$mode)
  s_val <- m$par[4]
  data.table(model = m$mode, s_hat = s_val, se_s = sw$se_s, t_s = s_val / sw$se_s, se_phi = sw$se_phi)
}))
se_rows <- rbindlist(list(
  se_rows[1],
  data.table(model = "M1-Rich", s_hat = s_rich_val, se_s = se_s_rich, t_s = s_rich_val / se_s_rich, se_phi = NA_real_),
  se_rows[2:6]
))
cat("\n=== TABLE 6 FUND-CLUSTERED STANDARD ERRORS (320 TRAINING FUNDS) ===\n")
print(se_rows)

# Holdout per-observation log-likelihoods for fund-clustered Vuong tests (256 holdout funds)
ll_vec_struct <- function(par, mode) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- 50; psi_d0 <- 0; psi_dist <- 0; psi_lme <- 0; psi_extra <- 0
  tau0 <- 50; tau_del <- 0; tau_dist <- 0
  has_phi <- FALSE; has_mu <- FALSE; extra_type <- "none"
  if (mode == "M2") {
    tau0 <- par[5]; tau_del <- par[6]; tau_dist <- par[7]; has_mu <- TRUE
  } else if (mode == "M3") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; has_phi <- TRUE
  } else if (mode == "M4") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
    tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
    has_phi <- TRUE; has_mu <- TRUE
  } else if (mode == "M4-PrefDep") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_extra <- par[9]
    tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
    has_phi <- TRUE; has_mu <- TRUE; extra_type <- "delta"
  } else if (mode == "M4-IBES") {
    psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_extra <- par[9]
    tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
    has_phi <- TRUE; has_mu <- TRUE; extra_type <- "cov"
  }
  p <- numeric(nrow(te_dt))
  x_ex <- if (extra_type == "delta") te_dt$delta_s2[iE_te] else if (extra_type == "cov") te_dt$cov_z[iE_te] else 0
  phi <- if (has_phi) plogis(psi0 + psi_d0 * te_dt$D_fk0[iE_te] + psi_dist * te_dt$style_dist[iE_te] +
                             psi_lme * te_dt$lme_z[iE_te] + psi_extra * x_ex) else 1.0
  qE  <- plogis(g0 + g_sl * te_dt$slot_logit[iE_te] + c_s2 * te_dt$delta_s2[iE_te])
  p[iE_te] <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
  mu  <- if (has_mu) plogis(tau0 + tau_del * te_dt$delta_s2[iR_te] + tau_dist * te_dt$style_dist[iR_te]) else 1.0
  qR  <- plogis(g0 + g_sl * te_dt$slot_logit[iR_te] + c_s2 * te_dt$delta_s2[iR_te] + s_c)
  p[iR_te] <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
  te_dt$D * log(p) + (1.0 - te_dt$D) * log(1.0 - p)
}

ll_m1      <- ll_vec_struct(models$M1$par, "M1")
p_rich_te  <- pmin(pmax(predict(m1_rich_fe, newdata = te_dt, type = "response"), 1e-12), 1.0 - 1e-12)
ll_m1_rich <- te_dt$D * log(p_rich_te) + (1.0 - te_dt$D) * log(1.0 - p_rich_te)
ll_m4      <- ll_vec_struct(models$M4$par, "M4")
ll_m4_pd   <- ll_vec_struct(models$M4_PrefDep$par, "M4-PrefDep")
ll_m4_ibes <- ll_vec_struct(models$M4_IBES$par, "M4-IBES")

vuong_cluster <- function(ll_a, ll_b, label) {
  d_dt <- data.table(f = te_dt$f, diff = ll_a - ll_b)[, .(df = sum(diff)), by = f]
  nF   <- nrow(d_dt)
  tot  <- sum(d_dt$df)
  t_st <- mean(d_dt$df) / (sd(d_dt$df) / sqrt(nF))
  data.table(comparison = label, ll_gain_pts = tot, t_cluster = t_st, share_funds_pos = mean(d_dt$df > 0))
}

v_tab <- rbindlist(list(
  vuong_cluster(ll_m4,      ll_m1,      "M4 vs M1"),
  vuong_cluster(ll_m4,      ll_m1_rich, "M4 vs M1-Rich"),
  vuong_cluster(ll_m4_pd,   ll_m4,      "M4-PrefDep vs M4"),
  vuong_cluster(ll_m4_ibes, ll_m4,      "M4-IBES vs M4")
))
cat("\n=== FUND-CLUSTERED OUT-OF-SAMPLE LOG-LIKELIHOOD TESTS (256 HOLDOUT FUNDS) ===\n")
print(v_tab)

saveRDS(list(se_rows = se_rows, v_tab = v_tab), p_aad("res_08_table6_ses.rds"))
cat(sprintf("[%.1fs] Saved res_08_table6_ses.rds cleanly!\n", proc.time()[["elapsed"]] - t0))
