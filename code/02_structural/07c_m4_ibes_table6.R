source("code/00_config.R")
suppressMessages({ library(arrow); library(data.table); library(fixest) })
setFixest_nthreads(N_THREADS)

sq     <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
ibes_j <- sq[!is.na(q_idx), .(k, q_idx, numest)]

s1_tr <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))
s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
b_s2  <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f))
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw))

prep_m4 <- function(dt, is_test = FALSE) {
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

tr_dt <- prep_m4(s1_tr, FALSE); te_dt <- prep_m4(s1_te, TRUE)
idx_E_tr <- which(tr_dt$D_l1 == 0L); idx_R_tr <- which(tr_dt$D_l1 == 1L)
D_E <- tr_dt$D[idx_E_tr]; w_E <- tr_dt$ipw[idx_E_tr]
d0_E <- tr_dt$D_fk0[idx_E_tr]; dist_E <- tr_dt$style_dist[idx_E_tr]
lme_E <- tr_dt$lme_z[idx_E_tr]; cov_E <- tr_dt$cov_z[idx_E_tr]
del_E <- tr_dt$delta_s2[idx_E_tr]; sl_E <- tr_dt$slot_logit[idx_E_tr]
D_R <- tr_dt$D[idx_R_tr]; w_R <- tr_dt$ipw[idx_R_tr]
dist_R <- tr_dt$style_dist[idx_R_tr]; del_R <- tr_dt$delta_s2[idx_R_tr]
sl_R <- tr_dt$slot_logit[idx_R_tr]; W_tot_tr <- sum(w_E) + sum(w_R)

eval_fn <- function(par, dt_eval = NULL) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_cov <- par[9]
  tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  if (is.null(dt_eval)) {
    phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
    qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E); pE <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
    qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c); pR <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) + sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))) / W_tot_tr
  } else {
    iE <- which(dt_eval$D_l1 == 0L); iR <- which(dt_eval$D_l1 == 1L)
    phi <- plogis(psi0 + psi_d0 * dt_eval$D_fk0[iE] + psi_dist * dt_eval$style_dist[iE] +
                  psi_lme * dt_eval$lme_z[iE] + psi_cov * dt_eval$cov_z[iE])
    qE  <- plogis(g0 + g_sl * dt_eval$slot_logit[iE] + c_s2 * dt_eval$delta_s2[iE]); pE <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    mu  <- plogis(tau0 + tau_del * dt_eval$delta_s2[iR] + tau_dist * dt_eval$style_dist[iR])
    qR  <- plogis(g0 + g_sl * dt_eval$slot_logit[iR] + c_s2 * dt_eval$delta_s2[iR] + s_c); pR <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    DE_t <- dt_eval$D[iE]; DR_t <- dt_eval$D[iR]; wE_t <- dt_eval$ipw[iE]; wR_t <- dt_eval$ipw[iR]
    ll_E   <- -sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) / sum(wE_t)
    ll_R   <- -sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR))) / sum(wR_t)
    ll_all <- -(sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) +
                sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR)))) / (sum(wE_t) + sum(wR_t))
    tmp_e <- data.table(f = dt_eval$f[iE], q_idx = dt_eval$q_idx[iE], D = DE_t, pE = pE, phi = phi)
    rk_dt <- tmp_e[, if (sum(D) > 0L && .N > 10L) {
      .(top10 = mean((frank(pE, ties.method = "average") / .N)[D == 1L] >= 0.90), exp_C = sum(phi))
    } else .(top10 = NA_real_, exp_C = sum(phi)), by = .(f, q_idx)]
    list(ll_all = ll_all, ll_E = ll_E, ll_R = ll_R,
         top10 = mean(rk_dt$top10, na.rm = TRUE),
         mean_phi = weighted.mean(phi, wE_t), mean_C = mean(rk_dt$exp_C, na.rm = TRUE),
         mean_mu = weighted.mean(mu, wR_t))
  }
}

grad_fn <- function(par) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_cov <- par[9]
  tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
  qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E); pE <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
  mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
  qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c); pR <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
  s_eta_qE  <- w_E * ((D_E - pE) / (1 - pE)) * (1 - qE)
  s_eta_phi <- w_E * ((D_E - pE) / (1 - pE)) * (1 - phi)
  s_eta_mu  <- w_R * (D_R / pR - (1 - D_R) / (1 - pR)) * mu * (1 - mu) * (qR - 1)
  s_eta_qR  <- w_R * (D_R / pR - (1 - D_R) / (1 - pR)) * mu * qR * (1 - qR)
  c(-(sum(s_eta_qE) + sum(s_eta_qR)), -(sum(s_eta_qE * sl_E) + sum(s_eta_qR * sl_R)),
    -(sum(s_eta_qE * del_E) + sum(s_eta_qR * del_R)), -sum(s_eta_qR),
    -sum(s_eta_phi), -sum(s_eta_phi * d0_E), -sum(s_eta_phi * dist_E), -sum(s_eta_phi * lme_E), -sum(s_eta_phi * cov_E),
    -sum(s_eta_mu), -sum(s_eta_mu * del_R), -sum(s_eta_mu * dist_R)) / W_tot_tr
}

p_base <- unname(readRDS(p_aad("res_approach_B.rds"))$fit_m4$par)
fit_asinh <- optim(c(p_base[1:8], 0.30, p_base[9:11]), eval_fn, grad_fn, method = "BFGS", control = list(maxit = 400, reltol = 1e-10))
oos_asinh <- eval_fn(fit_asinh$par, te_dt)
cat(sprintf("M4-IBES: ll_all=%.5f | ll_E=%.5f | ll_R=%.5f | top10=%.1f%% | mean_phi=%.1f%% (E[|C|]=%.0f) | s=%.3f | psi_cov=%.3f\n",
            oos_asinh$ll_all, oos_asinh$ll_E, oos_asinh$ll_R,
            100 * oos_asinh$top10, 100 * oos_asinh$mean_phi, oos_asinh$mean_C,
            fit_asinh$par[4], fit_asinh$par[9]))
saveRDS(list(fit = fit_asinh, oos = oos_asinh), p_aad("res_m4_ibes_asinh.rds"))
