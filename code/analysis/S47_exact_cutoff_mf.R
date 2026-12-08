# ==============================================================================
# Attentive Asset Demand - exhibit S47: mutual-fund exact capacity-clearing cutoff
# File: code/analysis/S47_exact_cutoff_mf.R
# Paper: quoted in the text of Section 4 (paragraph after Table tab:oos_hybrid,
#   paper line ~614), the introduction (line ~112: 13.1% waking, 4.4% screening)
#   and Appendix sec:mc (line ~914: "solved" M1 / M1-Rich / M4 estimates, c >= 0).
#   Not a numbered table.
# Purpose:
#   ONE exact-cutoff mutual-fund Stage-1 fit. gamma*_ft(theta) solves the
#   capacity-clearing condition F_ft(gamma) = K_ft inside the likelihood
#   (per-fund-quarter safeguarded Newton, exact IFT gradients, C++ kernels in
#   _exact_cutoff.cpp / _exact_cutoff_lib.R). On the training panel:
#     M1_cap (2 par), M1_Rich_cap (9 par), M4_cap (9 par), M4_cap with c >= 0.
#   Then, around THAT SAME M4_cap fit:
#     (a) fund-clustered sandwich SEs, 2017-2023 holdout log-loss, fund-clustered
#         Vuong t-statistics and log-likelihood point gains;
#     (b) profile likelihood over the screening intercept psi0 in [-3, 5] with
#         1q / 4q / 8q / long-run own-price elasticities (old deliverable 1);
#     (c) held-out reciprocal-substitution test: observed vs model-implied 2SLS
#         cross-group asymmetry under the frozen exact-cutoff models, full
#         2006-2023 and 2017-2023 holdout samples (old deliverable 2).
# Ports: old 33_unified_exact_cutoff_mf_and_13f.R PART A (MF; PART B = 13F is
#   ported to T08 by another script), 30_exact_capacity_m4_and_id.R (profile),
#   34_d2_and_table3_model_null.R (held-out test), and the solved-cutoff fits of
#   31_solved_cutoff_estimation.R (M1 / M1-Rich / M4 / M4 c >= 0).
# Inputs: IN$mf_train (training 2006-2016, choice-based non-entrant subsample with
#   ipw), IN$mf_test (2017-2023 holdout, unsubsampled), IN$mf_stage2 (Stage-2
#   index), IN$ibes_q (IBES NumEst for visibility quartiles),
#   p_res("T07_oos_hybrid.rds") (linear-cutoff M4 fit_m4$par: start values; its
#   b_s2 / bf_tr are used if stored, so delta is identical to Table 7).
# Outputs:
#   p_res("S47_exact_cutoff_mf.rds"): list(
#     mf = list(f_m1, f_m1r, f_m4, se_m4, ev_m1, ev_m1r, ev_m4, t_m1, t_m1r,
#               b_s2, bf_tr, n_tr, n_te,                      # old res_33$mf names
#               f_m4_c0, ev_m4_c0, vcov_m4, gains, vuong, grad_check, starts,
#               prof_res, null_test, b0_elast, n_fq_tr, n_fq_te, n_funds_tr, n_funds_te),
#     f13 = NULL)   # 13F part lives in T08 (old res_33$f13)
#     f_* are nlminb results (par named, convergence, iterations, objective,
#     max_abs_grad, max_cap_resid). ev_* hold ll_all, ll_E, ll_R, mean_phi,
#     mean_qE, mean_mu, mean_qR, cap_err, ll_fq, pred_buy, pred_exit (row-level
#     pE / pR of the old rds dropped: tens of millions of rows).
#   out/exhibits/S47_exact_cutoff_mf.csv (model comparison), S47_profile.csv,
#   S47_null_test.csv, S47_exact_cutoff_mf_numbers.csv.
# Changes vs the old scripts:
#   - All eligible funds (B01 full universe), not the 327-fund hash draw.
#   - ONE exact-cutoff MF fit. Old 33 (headline, c=-0.618, s=-0.023), old 31
#     (appendix, c=-0.679, s=-0.003, loose 12-iteration solver at tol 1e-6) and
#     old 30_exact (profile, c=-0.667, s=0.003, extra K >= 5 filter) were three
#     different fits of the same model; the profile is now computed around the
#     same fit that gives the headline numbers, and the appendix "solved" numbers
#     (paper line ~914) are the same fit. M1-Rich is the 9-parameter version of 33
#     (31 used 8 parameters).
#   - Convergence enforced: nlminb rel.tol 1e-10, iter.max 1000, one restart,
#     stop() if M1 / M1-Rich / M4 do not report code 0; c >= 0 and profile fits are
#     flagged loudly. M4 is multi-started (T07 linear values and the old 33 start)
#     and the profile is checked for points that beat the "MLE".
#   - Cutoff solver tolerance 1e-10 on capacity residuals (all fund-quarters).
#   - Long-run elasticities in the profile use B0_MF, the pooled MF Stage-2
#     IV-PPML slope from Table 6 (T06_prop4.rds$prop4_pool); old 30 hard-coded 0.1436.
#   - No bootstrap in these exhibits (analytic fund-clustered sandwich SEs and
#     two-way fund / Lipper-quarter clustered SEs in the null test, as before).
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S47_exact_cutoff_mf"
t06_ <- p_res("T06_prop4.rds")
if (!file.exists(t06_)) stop("S47 needs T06_prop4.rds (pooled Stage-2 IV-PPML slope); run T06_prop4 first")
B0_MF <- readRDS(t06_)$prop4_pool[spec == "Stage-2 IV-PPML (Held>0)", b_lme]
stopifnot(length(B0_MF) == 1L, is.finite(B0_MF))
rm(t06_)
tic()
set.seed(SEED_AAD)

# ---- 1. Inputs ------------------------------------------------------------------
t07_path <- p_res("T07_oos_hybrid.rds")
t07 <- if (file.exists(t07_path)) readRDS(t07_path) else NULL
if (is.null(t07)) warning("T07_oos_hybrid.rds not found: using default start values", immediate. = TRUE)
p_lin <- if (!is.null(t07)) unname(t07$fit_m4$par) else NULL
if (!is.null(p_lin) && length(p_lin) != 11L) stop("T07 fit_m4$par must have 11 elements")

s1_tr <- ec_add_rel(rd(IN$mf_train, c(EC_RAW_COLS, "ipw")))
cf <- ec_stage2_coefs(s1_tr)
if (!is.null(t07$b_s2) && !is.null(t07$bf_tr)) {
  d_b <- max(abs(t07$b_s2[names(cf$b_s2)] - cf$b_s2), abs(t07$bf_tr[names(cf$bf_tr)] - cf$bf_tr))
  if (d_b > 1e-6) warning(sprintf("T07 Stage-2 coefficients differ from S47 recomputation by %.2e; using T07's", d_b),
                          immediate. = TRUE)
  cf <- list(b_s2 = t07$b_s2, bf_tr = t07$bf_tr)
}
b_s2 <- cf$b_s2; bf_tr <- cf$bf_tr
toc("Stage-2 index coefficients")

tr_dt <- ec_prep_mf(s1_tr, b_s2, bf_tr, is_test = FALSE, filter = "nh"); rm(s1_tr); gc(FALSE)
P_tr <- ec_pack(tr_dt, grad = TRUE)
te_dt <- ec_prep_mf(rd(IN$mf_test, EC_RAW_COLS), b_s2, bf_tr, is_test = TRUE, filter = "nh"); gc(FALSE)
P_te <- ec_pack(te_dt, grad = FALSE)
cat(sprintf("Train: %d rows, %d fund-quarters, %d funds | Holdout: %d rows, %d fund-quarters, %d funds\n",
            P_tr$N, P_tr$n_fq, P_tr$n_f, P_te$N, P_te$n_fq, P_te$n_f))
toc("panels prepared")

# ---- 2. Exact-cutoff fits on the training panel ----------------------------------
obj_m1  <- ec_objective("m1",  P_tr)
obj_m1r <- ec_objective("m1r", P_tr)
obj_m4  <- ec_objective("m4",  P_tr)

start_m4_old <- c(-0.6, 0.0, -3.0, 1.1, -0.6, 0.84, -1.6, -1.0, 0.08)   # old 33
start_m4_lin <- if (!is.null(p_lin)) p_lin[3:11] else c(0.3, 1.2, -1.5, 2.0, -1.5, 0.7, -1.8, -0.5, 0.3)
grad_check <- c(m4_at_start = ec_grad_check(obj_m4, start_m4_lin))
cat(sprintf("IFT gradient vs finite differences at the M4 start: max abs diff %.2e\n", grad_check))

f_m1  <- ec_fit(obj_m1,  c(2.6, 6.8), "M1_cap")
f_m1r <- ec_fit(obj_m1r, c(-1.0, 6.7, 1.5, -1.0, 0.5, -0.5, -1.0, 0.5, -0.3), "M1_Rich_cap")
f_m4a <- ec_fit(obj_m4, start_m4_lin, "M4_cap start=T07 linear")
f_m4b <- ec_fit(obj_m4, start_m4_old, "M4_cap start=old 33", must_converge = FALSE)
starts <- data.table(start = c("T07_linear", "old33"), conv = c(f_m4a$convergence, f_m4b$convergence),
                     nll = c(f_m4a$objective, f_m4b$objective))
f_m4 <- if (f_m4b$convergence == 0L && f_m4b$objective < f_m4a$objective) f_m4b else f_m4a
starts[, chosen := nll == f_m4$objective]
print(starts)
c0_start <- c(0.1, f_m4$par[-1])
f_m4_c0 <- ec_fit(obj_m4, c0_start, "M4_cap c>=0", lower = c(0, rep(-Inf, 8L)), must_converge = FALSE)
names(f_m1$par) <- EC_NAMES$m1; names(f_m1r$par) <- EC_NAMES$m1r
names(f_m4$par) <- EC_NAMES$m4; names(f_m4_c0$par) <- EC_NAMES$m4
for (nm in c("f_m4a", "f_m4b")) rm(list = nm)

vc_m4 <- ec_cluster_vcov(obj_m4, unname(f_m4$par), P_tr)
se_m4 <- setNames(vc_m4$se, EC_NAMES$m4)
cat("M4_cap estimates (fund-clustered SE):\n"); print(round(rbind(est = f_m4$par, se = se_m4), 4))
toc("training fits and SEs")

# ---- 3. Holdout evaluation -------------------------------------------------------
ev_m1    <- ec_eval("m1",  unname(f_m1$par),    P_te)
ev_m1r   <- ec_eval("m1r", unname(f_m1r$par),   P_te)
ev_m4    <- ec_eval("m4",  unname(f_m4$par),    P_te)
ev_m4_c0 <- ec_eval("m4",  unname(f_m4_c0$par), P_te)
vuong <- list(m4_vs_m1  = ec_vuong(ev_m1$ll_fq,  ev_m4$ll_fq, P_te),
              m4_vs_m1r = ec_vuong(ev_m1r$ll_fq, ev_m4$ll_fq, P_te),
              m4_vs_c0  = ec_vuong(ev_m4_c0$ll_fq, ev_m4$ll_fq, P_te))
t_m1 <- vuong$m4_vs_m1$t; t_m1r <- vuong$m4_vs_m1r$t
gains <- vapply(vuong, `[[`, 0.0, "gain")
cat(sprintf("Holdout log-loss: M1 %.6f | M1-Rich %.6f | M4 %.6f | M4 c>=0 %.6f\n",
            ev_m1$ll_all, ev_m1r$ll_all, ev_m4$ll_all, ev_m4_c0$ll_all))
cat(sprintf("M4 vs M1 %+.1f pts (t=%.2f) | vs M1-Rich %+.1f (t=%.2f) | vs c>=0 %+.1f (t=%.2f)\n",
            gains[1], t_m1, gains[2], t_m1r, gains[3], vuong$m4_vs_c0$t))
toc("holdout evaluation")

# ---- 4. Profile likelihood over psi0 around the SAME M4 fit ------------------------
elast_h <- function(ev, par8, b0 = B0_MF) {
  c_hat <- max(par8[1], 0.0); psi_p <- par8[5]; tau_p <- par8[7] * b0
  phi_m <- ev$mean_phi; qE_m <- ev$mean_qE; mu_m <- ev$mean_mu; qR_m <- ev$mean_qR
  pE_m <- phi_m * qE_m; pR_m <- (1.0 - mu_m) + mu_m * qR_m
  P_lr <- pE_m / (pE_m + (1.0 - pR_m))
  dpE <- pE_m * (c_hat * b0 * (1.0 - qE_m) + psi_p * (1.0 - phi_m))
  dpR <- mu_m * qR_m * (1.0 - qR_m) * c_hat * b0 - mu_m * (1.0 - mu_m) * (1.0 - qR_m) * tau_p
  lam_m <- pR_m - pE_m
  dP_1q <- P_lr * dpR + (1.0 - P_lr) * dpE
  e_h <- function(h) (1.0 - b0) - (dP_1q * (1.0 - lam_m^h) / (1.0 - lam_m)) / P_lr
  c(e_1q = e_h(1L), e_4q = e_h(4L), e_8q = e_h(8L),
    e_lr = (1.0 - b0) - (dP_1q / (1.0 - lam_m)) / P_lr)
}
psi0_grid <- c(-3.0, -2.2, -1.5, -0.8, 0.0, 1.0, 2.5, 5.0)
psi0_hat <- f_m4$par[["psi0"]]
prof_one <- function(p0, init) {
  obj_p <- ec_objective("m4", P_tr, psi0_fix = p0)
  fp <- ec_fit(obj_p, init, sprintf("profile psi0=%+.2f", p0), must_converge = FALSE)
  ev <- ec_eval("m4", fp$par, P_te, psi0_fix = p0)
  list(fp = fp, row = data.table(
    psi0_fix = p0, conv = fp$convergence, train_nll = fp$objective,
    delta_ll_pts = -(fp$objective - f_m4$objective) * P_tr$W_tot, oos_nll = ev$ll_all,
    mean_phi = ev$mean_phi, mean_qE = ev$mean_qE, mean_mu = ev$mean_mu,
    c_s2 = fp$par[1], s_cost = fp$par[2], psi_lm = fp$par[5], t(elast_h(ev, fp$par))))
}
prof_rows <- list()
init <- unname(f_m4$par[-3L])
for (p0 in sort(psi0_grid[psi0_grid >= psi0_hat])) {
  r <- prof_one(p0, init); init <- unname(r$fp$par); prof_rows[[length(prof_rows) + 1L]] <- r$row
}
init <- unname(f_m4$par[-3L])
for (p0 in sort(psi0_grid[psi0_grid < psi0_hat], decreasing = TRUE)) {
  r <- prof_one(p0, init); init <- unname(r$fp$par); prof_rows[[length(prof_rows) + 1L]] <- r$row
}
mle_row <- data.table(psi0_fix = psi0_hat, conv = f_m4$convergence, train_nll = f_m4$objective,
                      delta_ll_pts = 0, oos_nll = ev_m4$ll_all, mean_phi = ev_m4$mean_phi,
                      mean_qE = ev_m4$mean_qE, mean_mu = ev_m4$mean_mu, c_s2 = f_m4$par[["c_s2"]],
                      s_cost = f_m4$par[["s_cost"]], psi_lm = f_m4$par[["psi_lm"]],
                      t(elast_h(ev_m4, unname(f_m4$par[-3L]))))
prof_res <- rbindlist(c(prof_rows, list(mle_row)))[, is_mle := c(rep(FALSE, length(prof_rows)), TRUE)]
setorder(prof_res, psi0_fix)
prof_flag <- prof_res[is_mle == FALSE & delta_ll_pts > 1.0]
if (nrow(prof_flag)) warning(sprintf("PROFILE POINT BEATS THE M4 FIT by up to %.1f points (psi0 = %s): M4 fit is not the global MLE",
                                     max(prof_flag$delta_ll_pts), paste(prof_flag$psi0_fix, collapse = ", ")), immediate. = TRUE)
if (any(prof_res$conv != 0L)) warning("Some profile fits did not converge (see conv column)", immediate. = TRUE)
print(prof_res)
toc("profile likelihood")

# ---- 5. Held-out reciprocal substitution test (old 34) -------------------------------
add_probs <- function(dt, P) {
  dt[, P_m1  := ec_eval("m1",  unname(f_m1$par),  P, keep_p = TRUE)$p]
  dt[, P_m1r := ec_eval("m1r", unname(f_m1r$par), P, keep_p = TRUE)$p]
  dt[, P_m4  := ec_eval("m4",  unname(f_m4$par),  P, keep_p = TRUE)$p]
  dt[, `:=`(Pe_m1 = fifelse(D_l1 == 0L, P_m1, 0.0), Pe_m1r = fifelse(D_l1 == 0L, P_m1r, 0.0),
            Pe_m4 = fifelse(D_l1 == 0L, P_m4, 0.0), D_entry = as.integer(D == 1L & D_l1 == 0L))]
  invisible(dt)
}
ib <- rd(IN$ibes_q, c("k", "q_idx", "numest"))[!is.na(q_idx)]
ib <- unique(ib, by = c("k", "q_idx"))
make_qbin_det <- function(x, tie1, tie2, G) {
  ord <- order(x, tie1, tie2); rk <- integer(length(x)); rk[ord] <- seq_along(x)
  pmin(as.integer(ceiling((rk / length(x)) * G)), G)
}
add_bins <- function(d) {
  d[ib, on = .(k, q_idx), numest := i.numest]
  d[is.na(numest), numest := 0.0]
  sb <- d[, .(lme = lme[1L], numest = numest[1L]), by = .(lipper, q_idx, k)]
  sb[, `:=`(g_me5 = make_qbin_det(lme, numest, k, 5L), g_ibes4 = make_qbin_det(numest, lme, k, 4L)),
     by = .(lipper, q_idx)]
  d[sb, on = .(lipper, q_idx, k), `:=`(g_me5 = i.g_me5, g_ibes4 = i.g_ibes4)]
  invisible(d)
}
null_agg <- function(d, g_col) {
  d[, .(lipper = lipper[1L],
        N_obs = sum(D * ipw), N_m4 = sum(P_m4 * ipw), N_m1r = sum(P_m1r * ipw), N_m1 = sum(P_m1 * ipw),
        E_obs = sum(D_entry * ipw), E_m4 = sum(Pe_m4 * ipw), E_m1r = sum(Pe_m1r * ipw), E_m1 = sum(Pe_m1 * ipw),
        N_lag = sum(D_l1 * ipw), n_pool = sum(ipw),
        lme = weighted.mean(lme, ipw), iv = weighted.mean(iv_lme_ky, ipw),
        lbe = weighted.mean(lbe, ipw), op = weighted.mean(op, ipw), beta = weighted.mean(beta, ipw)),
    by = .(f, q_idx, g = get(g_col))]
}
add_probs(tr_dt, P_tr); add_bins(tr_dt)
add_probs(te_dt, P_te); add_bins(te_dt)
aggs <- list(
  tr_me = null_agg(tr_dt, "g_me5"), tr_ib = null_agg(tr_dt, "g_ibes4"),
  te_me = null_agg(te_dt, "g_me5"), te_ib = null_agg(te_dt, "g_ibes4"))
toc("null-test aggregates")

run_null_test <- function(agg, G, sample_lbl, spec_lbl) {
  fq_lip <- unique(agg[, .(f, q_idx, lipper)])
  pw <- dcast(agg, f + q_idx ~ g,
              value.var = c("N_obs", "N_m4", "N_m1r", "N_m1", "E_obs", "E_m4", "E_m1r", "E_m1",
                            "N_lag", "n_pool", "lme", "iv", "lbe", "op", "beta"))
  pw <- merge(pw, fq_lip, by = c("f", "q_idx"), all.x = TRUE)
  pw[, lq_id := .GRP, by = .(lipper, q_idx)]
  ok <- rep(TRUE, nrow(pw))
  for (gg in 1:G) ok <- ok & !is.na(pw[[paste0("n_pool_", gg)]]) & pw[[paste0("n_pool_", gg)]] >= 5
  pw <- pw[ok]
  f_cnt <- pw[, .N, by = f][N >= 2L, f]; pw <- pw[f %in% f_cnt]

  N <- nrow(pw); fe_mat <- pw[, .(f, q_idx)]
  P_mat <- as.matrix(pw[, paste0("lme_", 1:G), with = FALSE])
  Z_mat <- as.matrix(pw[, paste0("iv_",  1:G), with = FALSE])
  X_mat <- as.matrix(pw[, c(paste0("lbe_", 1:G), paste0("op_", 1:G), paste0("beta_", 1:G)), with = FALSE])
  C_raw <- as.matrix(pw[, paste0("N_lag_", 1:G), with = FALSE])

  min_fs_t <- Inf
  for (gg in 1:G) {
    m_fs <- feols(as.formula(paste0("lme_", gg, " ~ ",
                  paste(c(paste0("iv_", 1:G), paste0("lbe_", 1:G), paste0("op_", 1:G), paste0("beta_", 1:G)), collapse = " + "),
                  " | f + q_idx")), data = pw, cluster = ~f, notes = FALSE)
    min_fs_t <- min(min_fs_t, abs(tstat(m_fs)[[paste0("iv_", gg)]]))
  }

  all_rhs <- demean(cbind(P_mat, Z_mat, X_mat, C_raw), f = fe_mat)
  Pd <- all_rhs[, 1:G, drop = FALSE]; Zd <- all_rhs[, (G + 1):(2 * G), drop = FALSE]
  Xd <- all_rhs[, (2 * G + 1):(5 * G), drop = FALSE]; Cd <- all_rhs[, (5 * G + 1):(6 * G), drop = FALSE]
  f_idx <- match(pw$f, unique(pw$f)); n_f <- max(f_idx)
  lq_idx <- match(pw$lq_id, unique(pw$lq_id)); n_lq <- max(lq_idx)
  pairs <- list(); for (g in 2:G) for (h in 1:(g - 1L)) pairs[[length(pairs) + 1L]] <- c(g, h)
  n_pairs <- length(pairs)

  proj <- lapply(1:G, function(e) {
    W_e <- cbind(Pd, Xd, Cd[, e]); Z_e <- cbind(Zd, Xd, Cd[, e])
    W_hat <- Z_e %*% (solve(crossprod(Z_e)) %*% crossprod(Z_e, W_e))
    M_inv <- solve(crossprod(W_hat, W_e))
    list(W_e = W_e, W_hat = W_hat, M_inv = M_inv, Mt = t(M_inv[1:G, , drop = FALSE]))
  })

  est_y <- function(Y_raw) {
    Yd <- demean(Y_raw, f = fe_mat)
    B <- matrix(0.0, G, G); Pf <- list(); Plq <- list(); Pi <- list()
    for (e in 1:G) {
      pr <- proj[[e]]; be <- as.numeric(pr$M_inv %*% crossprod(pr$W_hat, Yd[, e]))
      ue <- Yd[, e] - as.numeric(pr$W_e %*% be); B[e, ] <- be[1:G]
      S <- pr$W_hat * ue; Pi[[e]] <- S %*% pr$Mt
      Sf <- rowsum(S, f_idx, reorder = FALSE); Sf <- Sf[order(as.integer(rownames(Sf))), , drop = FALSE]; Pf[[e]] <- Sf %*% pr$Mt
      Slq <- rowsum(S, lq_idx, reorder = FALSE); Slq <- Slq[order(as.integer(rownames(Slq))), , drop = FALSE]; Plq[[e]] <- Slq %*% pr$Mt
    }
    dv <- numeric(n_pairs); Pdf <- matrix(0, n_f, n_pairs); Pdlq <- matrix(0, n_lq, n_pairs); Pdi <- matrix(0, N, n_pairs)
    for (i in seq_len(n_pairs)) {
      g <- pairs[[i]][1]; h <- pairs[[i]][2]
      dv[i] <- B[g, h] - B[h, g]
      Pdf[, i] <- Pf[[g]][, h] - Pf[[h]][, g]; Pdlq[, i] <- Plq[[g]][, h] - Plq[[h]][, g]; Pdi[, i] <- Pi[[g]][, h] - Pi[[h]][, g]
    }
    Vf <- (n_f / (n_f - 1)) * crossprod(Pdf); Vlq <- (n_lq / (n_lq - 1)) * crossprod(Pdlq); Vi <- (N / (N - 1)) * crossprod(Pdi)
    Vt <- Vf + Vlq - Vi; eg <- eigen(0.5 * (Vt + t(Vt)), symmetric = TRUE)
    Vtw <- eg$vectors %*% diag(pmax(eg$values, 1e-12), nrow = n_pairs) %*% t(eg$vectors)
    md <- mean(dv); se <- sqrt(max(sum(Vtw), 1e-16)) / n_pairs
    W <- as.numeric(t(dv) %*% solve(Vtw) %*% dv)
    list(md = md, se = se, t = md / se, W = W, p = 1 - pchisq(W, df = n_pairs))
  }

  rbindlist(lapply(list(list(m = "Counts", p = c("N_obs", "N_m1", "N_m1r", "N_m4")),
                        list(m = "Entries", p = c("E_obs", "E_m1", "E_m1r", "E_m4"))), function(mt) {
    Y <- lapply(mt$p, function(v) as.matrix(pw[, paste0(v, "_", 1:G), with = FALSE]))
    r_obs <- est_y(Y[[1]]); r_m1 <- est_y(Y[[2]]); r_m1r <- est_y(Y[[3]]); r_m4 <- est_y(Y[[4]])
    r_om1 <- est_y(Y[[1]] - Y[[2]]); r_om1r <- est_y(Y[[1]] - Y[[3]]); r_om4 <- est_y(Y[[1]] - Y[[4]])
    data.table(sample = sample_lbl, spec = spec_lbl, G = G, margin = mt$m, n_fq = N, n_funds = n_f, min_fs_t = min_fs_t,
               d_obs = r_obs$md, se_obs = r_obs$se, t_obs = r_obs$t, p_obs = r_obs$p,
               d_m1 = r_m1$md, d_m1r = r_m1r$md, d_m4 = r_m4$md,
               d_obs_minus_m1 = r_om1$md, se_om1 = r_om1$se, t_om1 = r_om1$t, p_om1 = r_om1$p,
               d_obs_minus_m1r = r_om1r$md, t_om1r = r_om1r$t, p_om1r = r_om1r$p,
               d_obs_minus_m4 = r_om4$md, t_om4 = r_om4$t, p_om4 = r_om4$p)
  }))
}
null_test <- rbindlist(list(
  run_null_test(rbind(aggs$tr_me, aggs$te_me), 5L, "Full_06_23", "ME_Quintiles_G5"),
  run_null_test(rbind(aggs$tr_ib, aggs$te_ib), 4L, "Full_06_23", "IBES_Quartiles_G4"),
  run_null_test(aggs$te_me, 5L, "Hold_17_23", "ME_Quintiles_G5"),
  run_null_test(aggs$te_ib, 4L, "Hold_17_23", "IBES_Quartiles_G4")))
print(null_test[, .(sample, spec, margin, n_fq, min_fs_t, d_obs, se_obs, d_m1, d_m1r, d_m4,
                    d_obs_minus_m1, t_om1, p_om1, d_obs_minus_m4, t_om4)])
toc("null test")

# ---- 6. Exhibit table, numbers, rds ----------------------------------------------------
mrow <- function(model, n_par, f, ev, se = NULL, c_nm, s_nm, gain = NA_real_, t = NA_real_) data.table(
  model = model, n_params = n_par, conv = f$convergence, iterations = f$iterations,
  max_abs_grad = f$max_abs_grad, train_nll = f$objective, oos_ll = ev$ll_all, oos_ll_E = ev$ll_E,
  oos_ll_R = ev$ll_R, gain_m4_pts = gain, t_m4 = t,
  c_hat = f$par[[c_nm]], se_c = if (is.null(se)) NA_real_ else se[[c_nm]],
  s_hat = f$par[[s_nm]], se_s = if (is.null(se)) NA_real_ else se[[s_nm]],
  mean_phi = ev$mean_phi, mean_mu = ev$mean_mu, pred_buy = ev$pred_buy, pred_exit = ev$pred_exit,
  cap_err = ev$cap_err)
tab <- rbind(
  mrow("M1_cap", 2L, f_m1, ev_m1, NULL, "c_s2", "s_cost", gains[["m4_vs_m1"]], t_m1),
  mrow("M1_Rich_cap", 9L, f_m1r, ev_m1r, NULL, "c_E", "s_cost", gains[["m4_vs_m1r"]], t_m1r),
  mrow("M4_cap", 9L, f_m4, ev_m4, se_m4, "c_s2", "s_cost"),
  mrow("M4_cap_cge0", 9L, f_m4_c0, ev_m4_c0, NULL, "c_s2", "s_cost", gains[["m4_vs_c0"]], vuong$m4_vs_c0$t))
print(tab)
fwrite(prof_res, p_exh("S47_profile.csv"))
fwrite(null_test, p_exh("S47_null_test.csv"))

# Old values (frozen outputs)
o33 <- readRDS(file.path(OLD_WORK, "res_33_unified_exact_cutoff.rds"))$mf
o31 <- old_csv("appendixB_solved_cutoff_estimation.csv")
r31 <- readRDS(file.path(OLD_WORK, "res_31_solved_cutoff.rds"))
o_prof <- old_csv("deliverable1_id_profile.csv")
o_null <- old_csv("deliverable2_model_null_comparison.csv")
o31m <- function(m, col) o31[model == m][[col]]
obs_te <- te_dt[, .(buy = sum(D[D_l1 == 0L]), ex = sum(1L - D[D_l1 == 1L])), by = .(f, q_idx)][, .(buy = mean(buy), ex = mean(ex))]
o_obs_te <- o31[model == "Observed_Holdout"]
W_te_old <- o33$n_te
nb <- function(key, value, old = NA_real_, note = "") data.table(key_ = key, value = as.numeric(value), old_value = as.numeric(old), note = note)
nums <- rbind(
  # sample (paper 614: 703,947 training and 3,559,535 holdout rows; 607: 320 / 256 funds)
  nb("n_rows_train", P_tr$N, o33$n_tr), nb("n_rows_holdout", P_te$N, o33$n_te),
  nb("n_fq_train", P_tr$n_fq), nb("n_fq_holdout", P_te$n_fq, 3616, "old from paper line 914"),
  nb("n_funds_train", P_tr$n_f, 320, "old = Table 7 caption"), nb("n_funds_holdout", P_te$n_f, 256, "old = Table 7 caption"),
  # convergence and capacity residual (614: code 0, max residual <= 1e-7)
  nb("conv_m1", f_m1$convergence, o33$f_m1$convergence), nb("conv_m1r", f_m1r$convergence, o33$f_m1r$convergence),
  nb("conv_m4", f_m4$convergence, o33$f_m4$convergence), nb("conv_m4_cge0", f_m4_c0$convergence),
  nb("cap_err_max_holdout", max(ev_m1$cap_err, ev_m1r$cap_err, ev_m4$cap_err), o33$ev_m4$cap_err, "paper: <= 1.0e-7"),
  nb("grad_check_m4", grad_check[[1]], NA, "max |analytical - FD gradient| at start"),
  # holdout log-loss and gains (614)
  nb("oos_ll_m4", ev_m4$ll_all, o33$ev_m4$ll_all, "paper 614: 0.031295; 914: 0.03130"),
  nb("oos_ll_m1", ev_m1$ll_all, o33$ev_m1$ll_all, "paper 614: 0.032623; 914: 0.03262"),
  nb("oos_ll_m1r", ev_m1r$ll_all, o33$ev_m1r$ll_all, "paper 614: 0.031501 (9p); 914: 0.03144 (old 8p fit)"),
  nb("gain_m4_vs_m1_pts", gains[["m4_vs_m1"]], (o33$ev_m1$ll_all - o33$ev_m4$ll_all) * W_te_old, "614: +4,727.6; 914: +4,693.0"),
  nb("t_m4_vs_m1", t_m1, o33$t_m1, "614: 10.40; 914: 10.37"),
  nb("gain_m4_vs_m1r_pts", gains[["m4_vs_m1r"]], (o33$ev_m1r$ll_all - o33$ev_m4$ll_all) * W_te_old, "614: +736.7; 914: +486.6"),
  nb("t_m4_vs_m1r", t_m1r, o33$t_m1r, "614: 2.69; 914: 1.84"),
  # parameters (614, 112, 914)
  nb("s_m1", f_m1$par[["s_cost"]], o33$f_m1$par[2], "914: 6.823"),
  nb("s_m1r", f_m1r$par[["s_cost"]], o33$f_m1r$par[2], "614: 6.715; 914: 6.808 (8p)"),
  nb("c_m4", f_m4$par[["c_s2"]], o33$f_m4$par[1], "614: -0.618; 914: -0.679"),
  nb("se_c_m4", se_m4[["c_s2"]], o33$se_m4[1], "614: 0.417; 914: 0.413"),
  nb("s_m4", f_m4$par[["s_cost"]], o33$f_m4$par[2], "614: -0.023; 914: -0.003"),
  nb("se_s_m4", se_m4[["s_cost"]], o33$se_m4[2], "614: 0.753; 914: 0.785"),
  nb("s_m4_ci_lo", f_m4$par[["s_cost"]] - 1.96 * se_m4[["s_cost"]], -1.54, "914"),
  nb("s_m4_ci_hi", f_m4$par[["s_cost"]] + 1.96 * se_m4[["s_cost"]], 1.54, "914"),
  nb("mean_mu_m4", ev_m4$mean_mu, o33$ev_m4$mean_mu, "614/112: 13.1%; 914: 13.3%"),
  nb("mean_phi_m4", ev_m4$mean_phi, o33$ev_m4$mean_phi, "614/112: 4.4%; 914: 4.3%"),
  nb("pred_buy_m4", ev_m4$pred_buy, o31m("Solved_M4_9p", "pred_buy"), "914: 4.315"),
  nb("pred_buy_m1", ev_m1$pred_buy, o31m("Solved_M1_2p", "pred_buy"), "914: 4.297"),
  nb("pred_buy_m1r", ev_m1r$pred_buy, o31m("Solved_M1Rich_8p", "pred_buy"), "914: 4.288 (old 8p)"),
  nb("overpred_gross_trading_pct_m4", 100 * ((ev_m4$pred_buy + ev_m4$pred_exit) / (obs_te$buy + obs_te$ex) - 1),
     100 * ((o31m("Solved_M4_9p", "pred_buy") + o31m("Solved_M4_9p", "pred_exit")) /
              (o_obs_te$pred_buy + o_obs_te$pred_exit) - 1), "914: 27%"),
  # c >= 0 (614: log-loss virtually unchanged; 914 details)
  nb("c_m4_cge0", f_m4_c0$par[["c_s2"]], o31m("Solved_M4_cge0_9p", "c_hat"), "914: 0.000"),
  nb("s_m4_cge0", f_m4_c0$par[["s_cost"]], o31m("Solved_M4_cge0_9p", "s_hat"), "914: -0.127"),
  nb("mean_phi_m4_cge0", ev_m4_c0$mean_phi, o31m("Solved_M4_cge0_9p", "mean_phi"), "914: 4.7%"),
  nb("mean_mu_m4_cge0", ev_m4_c0$mean_mu, o31m("Solved_M4_cge0_9p", "mean_mu"), "914: 12.8%"),
  nb("pred_buy_m4_cge0", ev_m4_c0$pred_buy, o31m("Solved_M4_cge0_9p", "pred_buy"), "914: 4.320"),
  nb("oos_ll_m4_cge0", ev_m4_c0$ll_all, o31m("Solved_M4_cge0_9p", "oos_ll"), "914: 0.03130"),
  nb("gain_m4_vs_cge0_pts", gains[["m4_vs_c0"]], r31$vuong$m4_vs_c0$gain, "914: -25.9"),
  nb("t_m4_vs_cge0", vuong$m4_vs_c0$t, r31$vuong$m4_vs_c0$t, "914: -0.65"),
  # profile (614): ranges across the psi0 grid
  nb("prof_phi_min", min(prof_res$mean_phi), min(o_prof$mean_phi), "614: 4.4%"),
  nb("prof_phi_max", max(prof_res$mean_phi), max(o_prof$mean_phi), "614: 46.9%"),
  nb("prof_qE_max", max(prof_res$mean_qE), max(o_prof$mean_qE), "614: 13.3%"),
  nb("prof_qE_min", min(prof_res$mean_qE), min(o_prof$mean_qE), "614: 0.7%"),
  nb("prof_max_rejection_pts", -min(prof_res$delta_ll_pts), -min(o_prof$delta_ll_pts), "614: 2,625"),
  nb("prof_max_gain_pts", max(prof_res[is_mle == FALSE]$delta_ll_pts), max(o_prof$delta_ll_pts), "should be <= 0 (old +2.1: old fit not at MLE)"),
  nb("prof_oos_min", min(prof_res$oos_nll), min(o_prof$oos_nll), "614: 0.03133"),
  nb("prof_oos_max", max(prof_res$oos_nll), max(o_prof$oos_nll), "614: 0.03171"),
  nb("prof_e1q_min", min(prof_res$e_1q), min(o_prof$e_1q), "614: 0.749"),
  nb("prof_e1q_max", max(prof_res$e_1q), max(o_prof$e_1q), "614: 0.780"),
  nb("prof_e4q_min", min(prof_res$e_4q), min(o_prof$e_4q), "614: 0.498"),
  nb("prof_e4q_max", max(prof_res$e_4q), max(o_prof$e_4q), "614: 0.599"),
  nb("prof_elr_min", min(prof_res$e_lr), min(o_prof$e_lr), "614: -0.037"),
  nb("prof_elr_max", max(prof_res$e_lr), max(o_prof$e_lr), "614: +0.195"),
  # held-out substitution test (614)
  nb("null_hold_min_fs_t_min", min(null_test[sample == "Hold_17_23"]$min_fs_t), min(o_null[sample == "Hold_17_23"]$min_fs_t), "614: 5.0"),
  nb("null_hold_min_fs_t_max", max(null_test[sample == "Hold_17_23"]$min_fs_t), max(o_null[sample == "Hold_17_23"]$min_fs_t), "614: 11.9"),
  nb("null_full_min_fs_t_min", min(null_test[sample == "Full_06_23"]$min_fs_t), min(o_null[sample == "Full_03_23"]$min_fs_t), "614: 23.7"),
  nb("null_full_min_fs_t_max", max(null_test[sample == "Full_06_23"]$min_fs_t), max(o_null[sample == "Full_03_23"]$min_fs_t), "614: 39.6"),
  nb("null_hold_model_d_min", null_test[sample == "Hold_17_23" & margin == "Counts", min(d_m1, d_m1r, d_m4)],
     o_null[sample == "Hold_17_23" & margin == "Counts", min(d_m1, d_m1r, d_m4)], "614: -0.13 (old range over counts rows)"),
  nb("null_hold_model_d_max", null_test[sample == "Hold_17_23" & margin == "Counts", max(d_m1, d_m1r, d_m4)],
     o_null[sample == "Hold_17_23" & margin == "Counts", max(d_m1, d_m1r, d_m4)], "614: +0.21")
)
nt_new <- copy(null_test)[, sample := sub("Full_06_23", "Full_03_23", sample)]
nums <- rbind(nums,
  tab_numbers(nt_new, o_null, c("sample", "spec", "margin"), "null",
              "614 quotes Hold IBES Counts: n_fq 3612, d_obs -0.553 (0.318), d_obs_minus_m1 -0.583 t -1.92 p 0.034, d_obs_minus_m4 -0.622 t -2.12; Hold ME Counts d_obs -0.406 (0.362). Full sample now 2006-2023"),
  tab_numbers(prof_res[is_mle == FALSE], o_prof, "psi0_fix", "profile"))
save_numbers(EX, nums)

res <- list(
  mf = list(f_m1 = f_m1, f_m1r = f_m1r, f_m4 = f_m4, se_m4 = se_m4,
            ev_m1 = ev_m1, ev_m1r = ev_m1r, ev_m4 = ev_m4, t_m1 = t_m1, t_m1r = t_m1r,
            b_s2 = b_s2, bf_tr = bf_tr, n_tr = P_tr$N, n_te = P_te$N,
            f_m4_c0 = f_m4_c0, ev_m4_c0 = ev_m4_c0, vcov_m4 = vc_m4$V, H_eig_min = vc_m4$H_eig_min,
            gains = gains, vuong = vuong, grad_check = grad_check, starts = starts,
            prof_res = prof_res, null_test = null_test, b0_elast = B0_MF,
            n_fq_tr = P_tr$n_fq, n_fq_te = P_te$n_fq, n_funds_tr = P_tr$n_f, n_funds_te = P_te$n_f,
            obs_holdout = obs_te),
  f13 = NULL)
save_exhibit(EX, tab, res)
toc("done")
