# ==============================================================================
# Attentive Asset Demand - Script 07b: IBES Functional-Form Robustness
# File: code/07b_ibes_functional_form_robustness.R
# Purpose:
#   Verify that the IBES analyst-coverage robustness checks in Sections 5.1-5.2
#   do not depend on the log(1 + NumEst) transformation, comparing:
#     (1) Baseline (no IBES)
#     (2) log(1 + NumEst)
#     (3) Two-part: I(NumEst > 0) + I(NumEst > 0) * log(NumEst)
#     (4) Bounded exponential visibility: 1 - exp(-NumEst / 5)
#     (5) Nonparametric coverage bins: 1-5, 6-15, 16+ analysts (vs. 0)
#   in Panel B (Section 5.1 single-stage vs. Stage-2 wedge) and in M4 OOS holdout.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(fixest)
})

setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

# 1. Load prebuilt IBES quarterly panel and Panel B dataset
sq     <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
ibes_j <- sq[!is.na(q_idx), .(k, q_idx, numest)]

u_full <- setDT(read_parquet(p_iia("kslot_full_u_eval.parquet")))
u_full <- merge(u_full, s2_all[, .(f, q_idx, k, w_tot, w0)], by = c("f", "q_idx", "k"), all.x = TRUE)
u_full[is.na(w_tot), w_tot := 0.0]
fq_w0 <- unique(s2_all[, .(f, q_idx, w0_fq = w0)])
u_full <- merge(u_full, fq_w0, by = c("f", "q_idx"), all.x = FALSE)
u_full <- u_full[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
u_full[, rel_w := w_tot / pmax(w0_fq, 1e-4)]
u_full[, fq_id := .GRP, by = .(f, q_idx)]

u_full <- merge(u_full, ibes_j, by = c("k", "q_idx"), all.x = TRUE)
u_full[is.na(numest), numest := 0.0]

# Construct alternative functional forms
u_full[, `:=`(
  log1p_cov = log1p(numest),
  has_cov   = as.integer(numest > 0),
  log_pos   = ifelse(numest > 0, log(numest), 0.0),
  exp_vis   = 1.0 - exp(-numest / 5.0),
  bin_1_5   = as.integer(numest >= 1 & numest <= 5),
  bin_6_15  = as.integer(numest >= 6 & numest <= 15),
  bin_16p   = as.integer(numest >= 16)
)]

run_spec <- function(label, cov_rhs) {
  base_x <- "lbe + op + inv + dbe + beta"
  rhs_fs <- if (nzchar(cov_rhs)) paste("iv_lme_ky +", cov_rhs, "+", base_x) else paste("iv_lme_ky +", base_x)
  rhs_ss <- if (nzchar(cov_rhs)) paste("lme +", cov_rhs, "+", base_x, "+ cf_v") else paste("lme +", base_x, "+ cf_v")

  fs <- feols(as.formula(paste("lme ~", rhs_fs, "| q_idx")), data = u_full)
  u_full[, cf_v := resid(fs)]

  m1 <- fepois(as.formula(paste("rel_w ~", rhs_ss, "| fq_id")),
               data = u_full, cluster = ~f, notes = FALSE, warn = FALSE)
  m2 <- fepois(as.formula(paste("rel_w ~", rhs_ss, "| fq_id")),
               data = u_full[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
  ms1 <- feglm(as.formula(paste("D ~", rhs_ss, "| fq_id")),
               data = u_full, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)

  # Share of 15 Lipper classes crossing b0_1stage >= 1
  n_ge1 <- sum(sapply(sort(unique(u_full$lipper)), function(lp) {
    d_lp <- u_full[lipper == lp]
    if (sum(d_lp$D == 1L) < 800L || uniqueN(d_lp$f) < 8L) return(NA)
    f1 <- tryCatch(fepois(as.formula(paste("rel_w ~", rhs_ss, "| fq_id")),
                          data = d_lp, notes = FALSE, warn = FALSE), error = function(e) NULL)
    if (is.null(f1)) return(NA)
    as.integer(coef(f1)[["lme"]] >= 1.0)
  }), na.rm = TRUE)

  data.table(
    spec       = label,
    b0_1s      = coef(m1)[["lme"]],
    se_1s      = se(m1)[["lme"]],
    b0_s2      = coef(m2)[["lme"]],
    se_s2      = se(m2)[["lme"]],
    wedge      = coef(m1)[["lme"]] - coef(m2)[["lme"]],
    alpha_lme  = coef(ms1)[["lme"]],
    se_alpha   = se(ms1)[["lme"]],
    lip_ge1    = n_ge1 / 15.0
  )
}

specs <- list(
  list("Baseline (no IBES)", ""),
  list("log(1 + NumEst)", "log1p_cov"),
  list("Two-part: I(NumEst>0) + log(NumEst)", "has_cov + log_pos"),
  list("Exponential: 1 - exp(-NumEst/5)", "exp_vis"),
  list("Coverage bins: 1-5, 6-15, 16+", "bin_1_5 + bin_6_15 + bin_16p")
)

res_p4 <- rbindlist(lapply(specs, function(s) run_spec(s[[1]], s[[2]])))
res_p4[, wedge_red_pct := 100 * (res_p4$wedge[1] - wedge) / res_p4$wedge[1]]
cat("\n=== SECTION 5.1 PANEL B FUNCTIONAL-FORM ROBUSTNESS ===\n")
print(res_p4)

rm(u_full); gc()

# 2. M4 OOS holdout with exponential visibility 1 - exp(-NumEst/5) vs log(1+NumEst)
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
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                  bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                  bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe +
                    b_s2[["op"]] * op + b_s2[["inv"]] * inv +
                    b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  dt[, exp_vis  := 1.0 - exp(-numest / 5.0)]
  dt[, exp_z    := exp_vis - weighted.mean(exp_vis, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_m4(s1_tr, FALSE)
te_dt <- prep_m4(s1_te, TRUE)

idx_E_tr <- which(tr_dt$D_l1 == 0L); idx_R_tr <- which(tr_dt$D_l1 == 1L)
D_E <- tr_dt$D[idx_E_tr]; w_E <- tr_dt$ipw[idx_E_tr]
d0_E <- tr_dt$D_fk0[idx_E_tr]; dist_E <- tr_dt$style_dist[idx_E_tr]
lme_E <- tr_dt$lme_z[idx_E_tr]; cov_E <- tr_dt$exp_z[idx_E_tr]
del_E <- tr_dt$delta_s2[idx_E_tr]; sl_E <- tr_dt$slot_logit[idx_E_tr]
D_R <- tr_dt$D[idx_R_tr]; w_R <- tr_dt$ipw[idx_R_tr]
dist_R <- tr_dt$style_dist[idx_R_tr]; del_R <- tr_dt$delta_s2[idx_R_tr]
sl_R <- tr_dt$slot_logit[idx_R_tr]; W_tot_tr <- sum(w_E) + sum(w_R)

eval_exp <- function(par, dt_eval = NULL) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_cov <- par[9]
  tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  if (is.null(dt_eval)) {
    phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
    qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
    mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
    qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) +
      sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))) / W_tot_tr
  } else {
    iE <- which(dt_eval$D_l1 == 0L); iR <- which(dt_eval$D_l1 == 1L)
    phi <- plogis(psi0 + psi_d0 * dt_eval$D_fk0[iE] + psi_dist * dt_eval$style_dist[iE] +
                  psi_lme * dt_eval$lme_z[iE] + psi_cov * dt_eval$exp_z[iE])
    qE  <- plogis(g0 + g_sl * dt_eval$slot_logit[iE] + c_s2 * dt_eval$delta_s2[iE])
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
    mu  <- plogis(tau0 + tau_del * dt_eval$delta_s2[iR] + tau_dist * dt_eval$style_dist[iR])
    qR  <- plogis(g0 + g_sl * dt_eval$slot_logit[iR] + c_s2 * dt_eval$delta_s2[iR] + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
    DE_t <- dt_eval$D[iE]; DR_t <- dt_eval$D[iR]
    wE_t <- dt_eval$ipw[iE]; wR_t <- dt_eval$ipw[iR]
    ll_all <- -(sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) +
                sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR)))) / (sum(wE_t) + sum(wR_t))
    tmp_e <- data.table(f = dt_eval$f[iE], q_idx = dt_eval$q_idx[iE], D = DE_t, pE = pE)
    rk_dt <- tmp_e[, if (sum(D) > 0L && .N > 10L) {
      rk <- frank(pE, ties.method = "average") / .N
      .(top10 = mean(rk[D == 1L] >= 0.90))
    } else .(top10 = NA_real_), by = .(f, q_idx)]
    list(ll_all = ll_all, top10 = mean(rk_dt$top10, na.rm = TRUE),
         mean_phi = weighted.mean(phi, wE_t), mean_mu = weighted.mean(mu, wR_t))
  }
}

grad_exp <- function(par) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]; psi_cov <- par[9]
  tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
  qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
  mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
  qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
  pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
  s_eta_qE  <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - qE)
  s_eta_phi <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - phi)
  s_eta_mu  <- w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * (1.0 - mu) * (qR - 1.0)
  s_eta_qR  <- w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * qR * (1.0 - qR)
  c(-(sum(s_eta_qE) + sum(s_eta_qR)),
    -(sum(s_eta_qE * sl_E) + sum(s_eta_qR * sl_R)),
    -(sum(s_eta_qE * del_E) + sum(s_eta_qR * del_R)),
    -sum(s_eta_qR),
    -sum(s_eta_phi), -sum(s_eta_phi * d0_E), -sum(s_eta_phi * dist_E),
    -sum(s_eta_phi * lme_E), -sum(s_eta_phi * cov_E),
    -sum(s_eta_mu), -sum(s_eta_mu * del_R), -sum(s_eta_mu * dist_R)) / W_tot_tr
}

res_07 <- readRDS(p_aad("res_07_ibes_tests.rds"))
p_base <- unname(readRDS(p_aad("res_approach_B.rds"))$fit_m4$par)
fit_exp <- optim(c(p_base[1:8], 0.50, p_base[9:11]), eval_exp, grad_exp, method = "BFGS",
                 control = list(maxit = 400, reltol = 1e-10))
oos_exp <- eval_exp(fit_exp$par, te_dt)
ll_gain_exp <- (res_07$oos_m4_base$ll_all - oos_exp$ll_all) * nrow(te_dt)

cat("\n=== SECTION 5.2 M4 + EXPONENTIAL VISIBILITY (1 - exp(-NumEst/5)) ===\n")
cat(sprintf("psi_exp = %+.4f, ll_all = %.5f (gain vs M4 = %+.1f pts), top10 = %.2f%%, mean_phi = %.2f%%\n",
            fit_exp$par[9], oos_exp$ll_all, ll_gain_exp, 100 * oos_exp$top10, 100 * oos_exp$mean_phi))

saveRDS(list(res_p4 = res_p4, fit_exp = fit_exp, oos_exp = oos_exp, ll_gain_exp = ll_gain_exp),
        p_aad("res_07b_ibes_ff.rds"))
cat(sprintf("[%.1fs] Saved res_07b_ibes_ff.rds cleanly!\n", proc.time()[["elapsed"]] - t0))
