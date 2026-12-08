# ==============================================================================
# Attentive Asset Demand - exhibit T08 (Table 8, tab:m4_13f)
# File: code/analysis/T08_13f_m4.R
# Purpose: exact capacity-clearing Stage-1 MLE (fund-quarter cutoff gamma*_ft(theta)
#   solved inside the likelihood, implicit-function-theorem gradients) for the six
#   KY19 Form 13F institution types on the fixed top-1,000 universe:
#   8-parameter hybrid attentive K-slot M4 versus 2-parameter full-consideration M1
#   and 7-parameter M1-Rich. Train 2005Q1-2016Q4, evaluate on the unsubsampled
#   2017Q1-2023Q4 holdout; institution-clustered sandwich SEs for M4 and
#   institution-clustered OOS log-likelihood t-statistics (M4 vs M1, M4 vs M1-Rich).
# Port of: code/33_unified_exact_cutoff_mf_and_13f.R, PART B only (Part A, the
#   mutual-fund exact cutoff, is ported elsewhere). Old outputs:
#   out/table8_13f_fixed1k_exact_cutoff.csv, res_33_unified_exact_cutoff.rds ($f13).
# Inputs (via _common.R):
#   IN$f13fix_panel    fixed top-1,000 grid (B02 section 5), hive by type; columns
#                      f, q_idx, k, eqv, nh, nh_l1, D, D_l1, mv, lme, lbe, op, inv,
#                      dbe, beta, iv_lme_ky, N_u, blme, blbe, bop, bbeta, n_00,
#                      cb_keep, ipw, is_train (is_train = q_idx <= 2016Q4)
#   IN$f13fix_holdings positive holdings on the same universe (Stage-2 IV sample)
# Outputs:
#   AAD_WORK/results/T08_13f_m4.rds, out/exhibits/T08_13f_m4.csv,
#   out/exhibits/T08_13f_m4.tex (table body rows), out/exhibits/T08_13f_m4_numbers.csv
#
# rds structure (Section 6 counterfactual scripts and T13 READ THE TABLE 8
# PARAMETERS FROM HERE):
#   $f13   data.table, one row per type, ordered by type. Same columns as the old
#          res_33_unified_exact_cutoff.rds$f13 / table8 csv:
#            type, type_name, n_te, n_inst, hold_rate, exit_rate, entry_rate,
#            ll_m1, ll_m1r, ll_m4, gain_m1, t_m1, gain_m1r, t_m1r,
#            c_m1, s_m1, c_m1r_E, c_m1r_R, s_m1r, c_m4, se_c, s_m4, se_s,
#            psi0, psi_ds, psi_lm, tau0, tau_dl, tau_ds,
#            mean_phi, mean_mu, mean_qE, mean_qR, cap_err
#          plus new columns: n_inst_tr (= n_inst, training institutions),
#            n_inst_te, n_fq_tr, n_fq_te, n_tr (training rows, cb subsample),
#            W_tr (ipw-weighted training rows), n_q_tr, n_q_te, conv_m1, conv_m1r,
#            conv_m4, cap_err_tr, se_psi0..se_tau_ds (all M4 SEs), b0_s2 (Stage-2
#            IV slope on log ME used in delta), n_s2.
#          Units: ll_* = holdout mean negative log-likelihood per row; gain_* =
#            total holdout log-likelihood points (NLL_M1 - NLL_M4 summed over rows);
#            t_* = institution-clustered t of per-institution summed differences;
#            mean_phi = mean screening prob over holdout non-incumbent rows;
#            mean_mu = mean waking prob over holdout incumbent rows;
#            cap_err = max |expected - actual| capacity residual on the holdout.
#   $fits  list of 6 (index = type): type, type_name,
#            b_s2 (Stage-2 IV coefficients: fit_lme, lbe, op, inv, dbe, beta),
#            se_b_s2 (institution-clustered), n_s2,
#            par_m1 (named: c, s), par_m1r (named: c_E, s, b_ds, b_lm, c_R_diff,
#            ds_R_diff, lm_R_diff), par_m4 (named: c, s, psi0, psi_ds, psi_lm,
#            tau0, tau_dl, tau_ds), se_m4 (named), V_m4 (8x8 institution-clustered
#            sandwich vcov, for Krinsky-Robb draws), conv/message/iterations/
#            grad_max for each model, ctr (per-quarter centering means of delta and
#            log ME over universe stocks).
#   $design list: quarters, universe, sampling, estimator settings, run time.
#   (The old $mf element belongs to the mutual-fund exact-cutoff exhibit.)
#   Model definitions (no D_fk0 for 13F):
#     M4: phi = plogis(psi0 + psi_ds*style_dist + psi_lm*lme_z),
#         mu  = plogis(tau0 + tau_dl*delta + tau_ds*style_dist),
#         P(D=1|D_l1=0) = phi*plogis(c*delta + gamma_fq),
#         P(D=1|D_l1=1) = 1 - mu + mu*plogis(c*delta + s + gamma_fq),
#     gamma_fq solves sum_E w*phi*qE = sum_R w*mu*(1-qR) (expected entries =
#     expected exits) in every institution-quarter.
#
# Changes vs the old script (33 Part B):
#   - ALL institutions of each type (old: at most 120 random institutions per type,
#     seed 20261204 + type). Training/holdout institution counts are reported
#     straight from the estimation samples (old caption said 120/69/120/120/63/120
#     while the old csv had 117/68/114/119/63/113).
#   - ALL quarters: training 2005Q1-2016Q4 (old: Q2 and Q4 only, 2005Q2-2016Q4),
#     holdout 2017Q1-2023Q4 (old: Q2 and Q4 only). TRAIN_QSTEP below can thin the
#     training quarters if the run is infeasible; it is 1 (no thinning) by default.
#   - Non-entrant subsampling in training: builder's deterministic choice-based
#     subsample (cb_keep, N00_KEEP = 80 non-entrants per institution-quarter,
#     ipw = n_00 / 80) instead of a 15% runif draw with ipw = 1/0.15. The holdout
#     is unsubsampled (ipw = 1), streamed quarter by quarter.
#   - Stage-2 IV (KY19 leave-own-out instrument, institution-quarter FE) on all
#     training-quarter positive holdings of the type (old: sampled institutions,
#     Q2/Q4 only). delta uses the Stage-2 log-ME slope times actual lme (unchanged).
#   - delta and lme_z are centred each quarter at their means over the universe
#     stocks (old: unweighted mean over the subsampled training grid, which
#     over-weights held stocks; holdout means were already universe means).
#   - Cutoff solver: Newton with bisection safeguard, up to 200 iterations,
#     tolerance 1e-10, residual recorded (old: 40 iterations, no check).
#   - nlminb iter.max 1000 / eval.max 2000 with up to 3 restarts; convergence codes
#     stored; the script stops (after saving) if any model did not converge.
#   - The sandwich also returns the full M4 vcov for downstream parametric draws.
#   - No bootstrap in this exhibit (sandwich SEs, as before).
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
suppressMessages(library(Matrix))
EX <- "T08_13f_m4"
set.seed(SEED_AAD)
tic()

Q_TR_FIRST <- 2005L * 4L + 1L; Q_TR_LAST <- 2016L * 4L + 4L
Q_TE_FIRST <- 2017L * 4L + 1L; Q_TE_LAST <- 2023L * 4L + 4L
TRAIN_QSTEP <- 1L            # 1 = every training quarter; 2 would thin (flag in report)
N_U_MIN     <- 200L          # old: skip quarters with a universe below 200 stocks
NLMINB_CTRL <- list(iter.max = 1000L, eval.max = 2000L, rel.tol = 1e-10)
GAMMA_MAXIT <- 200L; GAMMA_TOL <- 1e-10
USE_TRADES  <- TRUE          # M4 incumbents: waking state revealed by re-trading (B04, TRADE_TOL)
M4_NAMES  <- c("c", "s", "psi0", "psi_ds", "psi_lm", "tau0", "tau_dl", "tau_ds")
M1_NAMES  <- c("c", "s")
M1R_NAMES <- c("c_E", "s", "b_ds", "b_lm", "c_R_diff", "ds_R_diff", "lm_R_diff")
PANEL_COLS <- "f, q_idx, k, D, D_l1, ipw, nh_l1, N_u, lme, lbe, op, inv, dbe, beta, blme, blbe, bop, bbeta"

# ==============================================================================
# Exact capacity-clearing engine (13F: no D_fk0 term)
# ==============================================================================
pack_exact <- function(dt) {
  setorder(dt, f, q_idx, k)
  dt[, fq_idx := .GRP, by = .(f, q_idx)]
  n_fq <- dt$fq_idx[nrow(dt)]
  iE <- which(dt$D_l1 == 0L); iR <- which(dt$D_l1 == 1L)
  fq_E <- dt$fq_idx[iE]; fq_R <- dt$fq_idx[iR]
  w_E <- dt$ipw[iE]; w_R <- dt$ipw[iR]
  sm <- function(i, x) sparseMatrix(i = i, j = seq_along(i), x = x, dims = c(n_fq, length(i)))
  fqs <- dt[, .(K = sum(ipw * D_l1), sl = sl[1L], f = f[1L], q_idx = q_idx[1L]), keyby = fq_idx]
  list(
    n_fq = n_fq, K = fqs$K, sl0 = fqs$sl, f_fq = fqs$f, q_fq = fqs$q_idx,
    fq_E = fq_E, fq_R = fq_R, nE = length(iE), nR = length(iR),
    M_E = sm(fq_E, 1.0), M_R = sm(fq_R, 1.0), Mw_E = sm(fq_E, w_E), Mw_R = sm(fq_R, w_R),
    D_E = dt$D[iE], D_R = dt$D[iR], w_E = w_E, w_R = w_R,
    # 1 = exit (awake), 2 = kept and re-traded (awake), 3 = kept untouched (asleep), 0 = unknown
    c_R = if ("rel" %in% names(dt)) {
      cr <- integer(length(iR)); cr[dt$D[iR] == 0L] <- 1L
      kt <- dt$D[iR] == 1L & !is.na(dt$rel[iR]); cr[kt] <- ifelse(abs(dt$rel[iR][kt]) >= TRADE_TOL, 2L, 3L); cr
    } else integer(length(iR)),
    ds_E = dt$style_dist[iE], ds_R = dt$style_dist[iR],
    lm_E = dt$lme_z[iE], lm_R = dt$lme_z[iR],
    dl_E = dt$del[iE], dl_R = dt$del[iR],
    W_tot = sum(dt$ipw), n_rows = nrow(dt)
  )
}

# Newton on each institution-quarter cutoff with a bisection safeguard.
# Returns gamma and the max absolute capacity residual.
solve_gamma <- function(P, phi, mu, uE, uR, g_init = NULL) {
  g <- if (is.null(g_init)) P$sl0 else g_init
  lo <- rep(-50.0, P$n_fq); hi <- rep(50.0, P$n_fq)
  res <- Inf
  for (it in seq_len(GAMMA_MAXIT)) {
    qE <- plogis(uE + g[P$fq_E]); qR <- plogis(uR + g[P$fq_R])
    f_val <- as.numeric(P$Mw_E %*% (phi * qE) - P$Mw_R %*% (mu * (1.0 - qR)))
    res <- max(abs(f_val))
    if (res < GAMMA_TOL) break
    neg <- f_val < 0
    lo[neg]  <- pmax(lo[neg],  g[neg])
    hi[!neg] <- pmin(hi[!neg], g[!neg])
    fp <- as.numeric(P$Mw_E %*% (phi * qE * (1.0 - qE)) + P$Mw_R %*% (mu * qR * (1.0 - qR)))
    g_new <- g - ifelse(fp > 1e-15, f_val / fp, 0.0)
    bad <- (g_new <= lo) | (g_new >= hi) | !is.finite(g_new)
    if (any(bad)) g_new[bad] <- 0.5 * (lo[bad] + hi[bad])
    g <- g_new
  }
  list(g = g, resid = res)
}

make_exact_obj <- function(P, mode) {
  env <- new.env(parent = emptyenv())
  env$g_last <- P$sl0; env$par_last <- NULL; env$resid_max <- 0.0

  unpack <- function(par, Pt = P) {
    if (mode == "m1") {
      uE <- par[1] * Pt$dl_E; uR <- par[1] * Pt$dl_R + par[2]
      phi <- rep(1.0, Pt$nE); mu <- rep(1.0, Pt$nR)
    } else if (mode == "m1r") {
      uE <- par[1] * Pt$dl_E + par[3] * Pt$ds_E + par[4] * Pt$lm_E
      uR <- (par[1] + par[5]) * Pt$dl_R + par[2] + (par[3] + par[6]) * Pt$ds_R + (par[4] + par[7]) * Pt$lm_R
      phi <- rep(1.0, Pt$nE); mu <- rep(1.0, Pt$nR)
    } else {
      uE <- par[1] * Pt$dl_E; uR <- par[1] * Pt$dl_R + par[2]
      phi <- plogis(par[3] + par[4] * Pt$ds_E + par[5] * Pt$lm_E)
      mu  <- plogis(par[6] + par[7] * Pt$dl_R + par[8] * Pt$ds_R)
    }
    list(uE = uE, uR = uR, phi = phi, mu = mu)
  }
  get_g <- function(par, cp) {
    if (!is.null(env$par_last) && length(par) == length(env$par_last) && all(par == env$par_last)) return(env$g_last)
    sg <- solve_gamma(P, cp$phi, cp$mu, cp$uE, cp$uR, g_init = env$g_last)
    env$resid_max <- max(env$resid_max, sg$resid)
    env$par_last <- par; env$g_last <- sg$g
    sg$g
  }
  probs <- function(cp, g, Pt = P) {
    qE <- plogis(cp$uE + g[Pt$fq_E]); qR <- plogis(cp$uR + g[Pt$fq_R])
    list(qE = qE, qR = qR,
         pE = pmin(pmax(cp$phi * qE, 1e-12), 1.0 - 1e-12),
         pR = pmin(pmax((1.0 - cp$mu) + cp$mu * qR, 1e-12), 1.0 - 1e-12))
  }
  use_case <- mode == "m4" && USE_TRADES && any(P$c_R > 0L)
  llR_rows <- function(cp, pr) {
    if (!use_case) return(P$D_R * log(pr$pR) + (1.0 - P$D_R) * log(1.0 - pr$pR))
    cR <- P$c_R; mu <- pmin(pmax(cp$mu, 1e-300), 1 - 1e-16); qR <- pmin(pmax(pr$qR, 1e-300), 1 - 1e-16)
    ifelse(cR == 1L, log(mu) + log1p(-qR), ifelse(cR == 2L, log(mu) + log(qR),
      ifelse(cR == 3L, log1p(-mu), P$D_R * log(pr$pR) + (1.0 - P$D_R) * log(1.0 - pr$pR))))
  }
  fn <- function(par) {
    cp <- unpack(par); pr <- probs(cp, get_g(par, cp))
    -(sum(P$w_E * (P$D_E * log(pr$pE) + (1.0 - P$D_E) * log(1.0 - pr$pE))) +
      sum(P$w_R * llR_rows(cp, pr))) / P$W_tot
  }
  # IFT-adjusted row scores (derivatives of +LL with respect to each index)
  scores <- function(par) {
    cp <- unpack(par); pr <- probs(cp, get_g(par, cp))
    qE <- pr$qE; qR <- pr$qR; pE <- pr$pE; pR <- pr$pR
    s_qE <- P$w_E * ((P$D_E - pE) / (1.0 - pE)) * (1.0 - qE)
    s_qR <- P$w_R * ((P$D_R - pR) / pR) * qR
    if (use_case) s_qR <- ifelse(P$c_R == 1L, -P$w_R * qR, ifelse(P$c_R == 2L, P$w_R * (1.0 - qR),
                                 ifelse(P$c_R == 3L, 0.0, s_qR)))
    num  <- as.numeric(P$M_E %*% s_qE + P$M_R %*% s_qR)
    den  <- as.numeric(P$Mw_E %*% (cp$phi * qE * (1.0 - qE)) + P$Mw_R %*% (cp$mu * qR * (1.0 - qR)))
    lam  <- num / pmax(den, 1e-15)
    out <- list(e_qE = s_qE - lam[P$fq_E] * P$w_E * cp$phi * qE * (1.0 - qE),
                e_qR = s_qR - lam[P$fq_R] * P$w_R * cp$mu  * qR * (1.0 - qR))
    if (mode == "m4") {
      s_phi <- P$w_E * ((P$D_E - pE) / (1.0 - pE)) * (1.0 - cp$phi)
      s_mu  <- -P$w_R * ((P$D_R - pR) / pR) * (1.0 - cp$mu)
      if (use_case) s_mu <- ifelse(P$c_R == 1L | P$c_R == 2L, P$w_R * (1.0 - cp$mu),
                                   ifelse(P$c_R == 3L, -P$w_R * cp$mu, s_mu))
      out$e_phi <- s_phi - lam[P$fq_E] * P$w_E * cp$phi * (1.0 - cp$phi) * qE
      out$e_mu  <- s_mu  + lam[P$fq_R] * P$w_R * cp$mu  * (1.0 - cp$mu)  * (1.0 - qR)
    }
    out
  }
  gr <- function(par) {
    e <- scores(par)
    g <- if (mode == "m1") {
      c(sum(e$e_qE * P$dl_E) + sum(e$e_qR * P$dl_R), sum(e$e_qR))
    } else if (mode == "m1r") {
      c(sum(e$e_qE * P$dl_E) + sum(e$e_qR * P$dl_R), sum(e$e_qR),
        sum(e$e_qE * P$ds_E) + sum(e$e_qR * P$ds_R), sum(e$e_qE * P$lm_E) + sum(e$e_qR * P$lm_R),
        sum(e$e_qR * P$dl_R), sum(e$e_qR * P$ds_R), sum(e$e_qR * P$lm_R))
    } else {
      c(sum(e$e_qE * P$dl_E) + sum(e$e_qR * P$dl_R), sum(e$e_qR),
        sum(e$e_phi), sum(e$e_phi * P$ds_E), sum(e$e_phi * P$lm_E),
        sum(e$e_mu), sum(e$e_mu * P$dl_R), sum(e$e_mu * P$ds_R))
    }
    -g / P$W_tot
  }
  # Out-of-sample evaluation on a packed holdout chunk (cutoff re-solved there).
  # Returns totals so chunks (quarters) can be accumulated.
  eval_oos <- function(par, P_ev) {
    cp <- unpack(par, P_ev)
    sg <- solve_gamma(P_ev, cp$phi, cp$mu, cp$uE, cp$uR)
    pr <- probs(cp, sg$g, P_ev)
    llE_i <- -(P_ev$D_E * log(pr$pE) + (1.0 - P_ev$D_E) * log(1.0 - pr$pE))
    llR_i <- -(P_ev$D_R * log(pr$pR) + (1.0 - P_ev$D_R) * log(1.0 - pr$pR))
    list(
      nll_E = sum(P_ev$w_E * llE_i), nll_R = sum(P_ev$w_R * llR_i),
      W_E = sum(P_ev$w_E), W_R = sum(P_ev$w_R),
      sum_phi = sum(P_ev$w_E * cp$phi), sum_qE = sum(P_ev$w_E * pr$qE),
      sum_mu = sum(P_ev$w_R * cp$mu),   sum_qR = sum(P_ev$w_R * pr$qR),
      cap_err = max(abs(as.numeric(P_ev$Mw_E %*% pr$pE + P_ev$Mw_R %*% pr$pR) - P_ev$K)),
      gamma_resid = sg$resid,
      ll_fq = as.numeric(P_ev$Mw_E %*% llE_i + P_ev$Mw_R %*% llR_i)
    )
  }
  # Institution-clustered sandwich: numerical Hessian of total NLL (central
  # differences of the analytical gradient) and outer product of institution
  # score sums. M4 only.
  cluster_vcov <- function(par) {
    stopifnot(mode == "m4")
    e <- scores(par)
    S_fq <- cbind(
      as.numeric(P$M_E %*% (e$e_qE * P$dl_E) + P$M_R %*% (e$e_qR * P$dl_R)),
      as.numeric(P$M_R %*% e$e_qR),
      as.numeric(P$M_E %*% e$e_phi),
      as.numeric(P$M_E %*% (e$e_phi * P$ds_E)),
      as.numeric(P$M_E %*% (e$e_phi * P$lm_E)),
      as.numeric(P$M_R %*% e$e_mu),
      as.numeric(P$M_R %*% (e$e_mu * P$dl_R)),
      as.numeric(P$M_R %*% (e$e_mu * P$ds_R)))
    S_f <- rowsum(S_fq, P$f_fq, reorder = FALSE)
    n_c <- nrow(S_f)
    B_mat <- (n_c / (n_c - 1.0)) * crossprod(S_f)
    kp <- length(par); H <- matrix(0.0, kp, kp); eps <- 1e-5
    for (j in seq_len(kp)) {
      pp <- par; pm <- par; pp[j] <- pp[j] + eps; pm[j] <- pm[j] - eps
      H[, j] <- (gr(pp) - gr(pm)) / (2 * eps) * P$W_tot
    }
    H <- 0.5 * (H + t(H))
    H_inv <- tryCatch(solve(H), error = function(err) { warning("Singular Hessian: using ginv"); MASS::ginv(H) })
    V <- H_inv %*% B_mat %*% H_inv
    dimnames(V) <- list(M4_NAMES, M4_NAMES)
    list(V = V, se = setNames(sqrt(pmax(diag(V), 0.0)), M4_NAMES), n_clusters = n_c)
  }
  list(fn = fn, gr = gr, eval_oos = eval_oos, cluster_vcov = cluster_vcov,
       resid_max = function() env$resid_max)
}

fit_nl <- function(start, obj, label, par_names) {
  fit <- nlminb(start, obj$fn, obj$gr, control = NLMINB_CTRL)
  tries <- 1L
  while (fit$convergence != 0L && tries < 4L) {
    cat(sprintf("    %s: nlminb code %d (%s); restart %d from last point\n",
                label, fit$convergence, fit$message, tries))
    fit <- nlminb(fit$par, obj$fn, obj$gr, control = NLMINB_CTRL)
    tries <- tries + 1L
  }
  names(fit$par) <- par_names
  fit$tries <- tries
  fit$grad_max <- max(abs(obj$gr(unname(fit$par))))
  if (fit$convergence != 0L)
    cat(sprintf("    !!!! NOT CONVERGED: %s code %d (%s), max|grad| = %.2e\n",
                label, fit$convergence, fit$message, fit$grad_max))
  cat(sprintf("    %-6s conv=%d (%s) iter=%d tries=%d NLL=%.6f max|grad|=%.1e  par=%s\n",
              label, fit$convergence, fit$message, fit$iterations, tries, fit$objective,
              fit$grad_max, paste(sprintf("%.3f", fit$par), collapse = " ")))
  fit
}

cl_t <- function(d_f) mean(d_f) / (sd(d_f) / sqrt(length(d_f)))

# ==============================================================================
# 1. Universe stocks per quarter (for centring delta and log ME)
# ==============================================================================
u_stk <- rd_sql(sprintf("
  SELECT q_idx, k, any_value(lme) AS lme, any_value(lbe) AS lbe, any_value(op) AS op,
         any_value(inv) AS inv, any_value(dbe) AS dbe, any_value(beta) AS beta
  FROM read_parquet('%s/*/*.parquet', hive_partitioning = true)
  GROUP BY q_idx, k", IN$f13fix_panel))
u_sz <- u_stk[, .N, by = q_idx]
cat(sprintf("Universe: %d quarters, %d-%d stocks per quarter\n", nrow(u_sz), min(u_sz$N), max(u_sz$N)))
toc("universe stocks")

prep_fix <- function(dt, bs2, ctr) {
  dt[ctr, on = "q_idx", `:=`(m_del = i.m_del, m_lme = i.m_lme)]
  dt[, `:=`(
    del = bs2[["fit_lme"]] * lme + bs2[["lbe"]] * lbe + bs2[["op"]] * op + bs2[["inv"]] * inv +
          bs2[["dbe"]] * dbe + bs2[["beta"]] * beta - m_del,
    lme_z = lme - m_lme,
    style_dist = sqrt(0.5 * (lme - blme)^2 + 0.5 * (lbe - blbe)^2 + (op - bop)^2 + 0.5 * (beta - bbeta)^2),
    sl = qlogis(pmin(pmax(nh_l1 / N_u, 1e-4), 1 - 1e-4)),
    D = as.integer(D), D_l1 = as.integer(D_l1)
  )]
  dt[, c("m_del", "m_lme", "lme", "lbe", "op", "inv", "dbe", "beta",
         "blme", "blbe", "bop", "bbeta", "nh_l1") := NULL]
  dt
}

# ==============================================================================
# 2. Estimation by type
# ==============================================================================
tr_qs_all <- seq(Q_TR_FIRST, Q_TR_LAST)
tr_qs <- tr_qs_all[seq(1L, length(tr_qs_all), by = TRAIN_QSTEP)]
rows <- vector("list", 6L); fits <- vector("list", 6L)

for (tp in 1:6) {
  t_tp <- proc.time()[["elapsed"]]
  cat(sprintf("\n==== Type %d %s ====\n", tp, TYPE_NAMES[tp]))

  # ---- 2a. Stage-2 IV on training-quarter positive holdings -------------------
  s2 <- rd_sql(sprintf("
    SELECT f, q_idx, y_ky, lme, lbe, op, inv, dbe, beta, iv_lme_ky FROM read_parquet('%s')
    WHERE type = %d AND q_idx BETWEEN %d AND %d AND q_idx IN (%s)",
    IN$f13fix_holdings, tp, Q_TR_FIRST, Q_TR_LAST, paste(tr_qs, collapse = ",")))
  s2[, fq_id := .GRP, by = .(f, q_idx)]
  m_s2 <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2,
                cluster = ~f, notes = FALSE, warn = FALSE)
  bs2 <- coef(m_s2); se_bs2 <- se(m_s2); n_s2 <- nobs(m_s2)
  rm(s2); gc(verbose = FALSE)
  cat(sprintf("  Stage 2: b_lme = %.3f (%.3f), N = %s\n", bs2[["fit_lme"]], se_bs2[["fit_lme"]],
              format(n_s2, big.mark = ",")))

  # Universe-stock centring means of delta and log ME, per quarter
  ctr <- u_stk[, .(m_del = mean(bs2[["fit_lme"]] * lme + bs2[["lbe"]] * lbe + bs2[["op"]] * op +
                                bs2[["inv"]] * inv + bs2[["dbe"]] * dbe + bs2[["beta"]] * beta),
                   m_lme = mean(lme)), by = q_idx]

  # ---- 2b. Training panel: choice-based subsample with ipw ----------------------
  tr <- rd_sql(sprintf("
    SELECT t.*, pt.rel FROM (SELECT %s FROM read_parquet('%s/type=%d/*.parquet')
      WHERE cb_keep = 1 AND is_train = 1 AND q_idx IN (%s) AND N_u >= %d) t
    LEFT JOIN read_parquet('%s') pt ON pt.f = t.f AND pt.q_idx = t.q_idx AND pt.k = t.k",
    PANEL_COLS, IN$f13fix_panel, tp, paste(tr_qs, collapse = ","), N_U_MIN, IN$f13_pos_trades))
  prep_fix(tr, bs2, ctr)
  n_inst_tr <- uniqueN(tr$f)
  P_tr <- pack_exact(tr)
  n_tr <- nrow(tr); W_tr <- P_tr$W_tot; n_fq_tr <- P_tr$n_fq; n_q_tr <- uniqueN(tr$q_idx)
  rm(tr); gc(verbose = FALSE)
  cat(sprintf("  Training: %s rows (W = %s), %s inst-quarters, %d institutions, %d quarters\n",
              format(n_tr, big.mark = ","), format(round(W_tr), big.mark = ","),
              format(n_fq_tr, big.mark = ","), n_inst_tr, n_q_tr))
  toc(sprintf("type %d training panel", tp))

  o1  <- make_exact_obj(P_tr, "m1")
  o1r <- make_exact_obj(P_tr, "m1r")
  o4  <- make_exact_obj(P_tr, "m4")
  f1  <- fit_nl(c(0.8, 5.0), o1, "M1", M1_NAMES)
  f1r <- fit_nl(c(0.5, 5.0, -0.5, 0.5, 0.0, 0.2, -0.2), o1r, "M1-Rich", M1R_NAMES)
  st4 <- c(0.8, 0.5, -0.5, -0.5, 0.5, 0.0, -0.5, 0.2)   # tau0 = 0: about half of incumbents re-traded
  g_an <- o4$gr(st4)
  g_nu <- sapply(seq_along(st4), function(j) { e <- 1e-6
    (o4$fn(replace(st4, j, st4[j] + e)) - o4$fn(replace(st4, j, st4[j] - e))) / (2 * e) })
  cat(sprintf("  M4 gradient check at start: max|analytic - numeric| = %.2e (max|grad| %.2e)
",
              max(abs(g_an - g_nu)), max(abs(g_nu))))
  f4  <- fit_nl(st4, o4, "M4", M4_NAMES)
  cv4 <- o4$cluster_vcov(unname(f4$par))
  ev_tr4 <- o4$eval_oos(unname(f4$par), P_tr)
  cat(sprintf("  M4: c = %.3f (%.3f), s = %.3f (%.3f); training cap residual %.1e; %d clusters\n",
              f4$par[["c"]], cv4$se[["c"]], f4$par[["s"]], cv4$se[["s"]], ev_tr4$cap_err, cv4$n_clusters))
  rm(P_tr); gc(verbose = FALSE)
  toc(sprintf("type %d fits", tp))

  # ---- 2c. Holdout, unsubsampled, streamed by quarter ---------------------------
  te_qs <- rd_sql(sprintf("SELECT DISTINCT q_idx FROM read_parquet('%s/type=%d/*.parquet')
                           WHERE is_train = 0 AND q_idx BETWEEN %d AND %d ORDER BY 1",
                          IN$f13fix_panel, tp, Q_TE_FIRST, Q_TE_LAST))$q_idx
  acc <- list(); fq_ll <- list(); f_te <- integer(0)
  for (qq in te_qs) {
    te <- rd_sql(sprintf("SELECT %s FROM read_parquet('%s/type=%d/*.parquet') WHERE q_idx = %d AND N_u >= %d",
                         PANEL_COLS, IN$f13fix_panel, tp, qq, N_U_MIN))
    if (nrow(te) == 0L) next
    te[, ipw := 1.0]
    prep_fix(te, bs2, ctr)
    rates <- te[, .(n = .N, n_D = sum(D), n_R = sum(D_l1), n_R_exit = sum(D_l1 == 1L & D == 0L),
                    n_E_entry = sum(D_l1 == 0L & D == 1L))]
    P_te <- pack_exact(te)
    rm(te)
    e1  <- o1$eval_oos(unname(f1$par), P_te)
    e1r <- o1r$eval_oos(unname(f1r$par), P_te)
    e4  <- o4$eval_oos(unname(f4$par), P_te)
    fq_ll[[length(fq_ll) + 1L]] <- data.table(f = P_te$f_fq, q_idx = qq,
                                             ll1 = e1$ll_fq, ll1r = e1r$ll_fq, ll4 = e4$ll_fq)
    acc[[length(acc) + 1L]] <- data.table(
      q_idx = qq, rates, n_fq = P_te$n_fq,
      nll1 = e1$nll_E + e1$nll_R, nll1r = e1r$nll_E + e1r$nll_R, nll4 = e4$nll_E + e4$nll_R,
      nll4_E = e4$nll_E, nll4_R = e4$nll_R, W_E = e4$W_E, W_R = e4$W_R,
      sum_phi = e4$sum_phi, sum_mu = e4$sum_mu, sum_qE = e4$sum_qE, sum_qR = e4$sum_qR,
      cap_err = max(e1$cap_err, e1r$cap_err, e4$cap_err),
      gamma_resid = max(e1$gamma_resid, e1r$gamma_resid, e4$gamma_resid))
    rm(P_te); gc(verbose = FALSE)
  }
  acc <- rbindlist(acc); fq_ll <- rbindlist(fq_ll)
  toc(sprintf("type %d holdout (%d quarters)", tp, nrow(acc)))

  n_te <- sum(acc$n)
  by_f <- fq_ll[, .(d1 = sum(ll1 - ll4), d1r = sum(ll1r - ll4)), by = f]
  gain_m1 <- sum(acc$nll1) - sum(acc$nll4); gain_m1r <- sum(acc$nll1r) - sum(acc$nll4)

  rows[[tp]] <- data.table(
    type = tp, type_name = TYPE_NAMES[tp], n_te = n_te, n_inst = n_inst_tr,
    hold_rate = sum(acc$n_D) / n_te,
    exit_rate = sum(acc$n_R_exit) / sum(acc$n_R),
    entry_rate = sum(acc$n_E_entry) / (n_te - sum(acc$n_R)),
    ll_m1 = sum(acc$nll1) / n_te, ll_m1r = sum(acc$nll1r) / n_te, ll_m4 = sum(acc$nll4) / n_te,
    gain_m1 = gain_m1, t_m1 = cl_t(by_f$d1), gain_m1r = gain_m1r, t_m1r = cl_t(by_f$d1r),
    c_m1 = f1$par[["c"]], s_m1 = f1$par[["s"]],
    c_m1r_E = f1r$par[["c_E"]], c_m1r_R = f1r$par[["c_E"]] + f1r$par[["c_R_diff"]], s_m1r = f1r$par[["s"]],
    c_m4 = f4$par[["c"]], se_c = cv4$se[["c"]], s_m4 = f4$par[["s"]], se_s = cv4$se[["s"]],
    psi0 = f4$par[["psi0"]], psi_ds = f4$par[["psi_ds"]], psi_lm = f4$par[["psi_lm"]],
    tau0 = f4$par[["tau0"]], tau_dl = f4$par[["tau_dl"]], tau_ds = f4$par[["tau_ds"]],
    mean_phi = sum(acc$sum_phi) / sum(acc$W_E), mean_mu = sum(acc$sum_mu) / sum(acc$W_R),
    mean_qE = sum(acc$sum_qE) / sum(acc$W_E), mean_qR = sum(acc$sum_qR) / sum(acc$W_R),
    cap_err = max(acc$cap_err),
    # new columns
    n_inst_tr = n_inst_tr, n_inst_te = nrow(by_f), n_fq_tr = n_fq_tr, n_fq_te = sum(acc$n_fq),
    n_tr = n_tr, W_tr = W_tr, n_q_tr = n_q_tr, n_q_te = nrow(acc),
    conv_m1 = f1$convergence, conv_m1r = f1r$convergence, conv_m4 = f4$convergence,
    cap_err_tr = ev_tr4$cap_err, gamma_resid_te = max(acc$gamma_resid),
    se_psi0 = cv4$se[["psi0"]], se_psi_ds = cv4$se[["psi_ds"]], se_psi_lm = cv4$se[["psi_lm"]],
    se_tau0 = cv4$se[["tau0"]], se_tau_dl = cv4$se[["tau_dl"]], se_tau_ds = cv4$se[["tau_ds"]],
    b0_s2 = bs2[["fit_lme"]], n_s2 = n_s2
  )
  strip <- function(f) f[c("par", "objective", "convergence", "iterations", "evaluations", "message", "tries", "grad_max")]
  fits[[tp]] <- list(type = tp, type_name = TYPE_NAMES[tp], b_s2 = bs2, se_b_s2 = se_bs2, n_s2 = n_s2,
                     par_m1 = f1$par, par_m1r = f1r$par, par_m4 = f4$par, se_m4 = cv4$se, V_m4 = cv4$V,
                     fit_m1 = strip(f1), fit_m1r = strip(f1r), fit_m4 = strip(f4), ctr = ctr,
                     fq_ll_te = fq_ll)
  with(rows[[tp]], cat(sprintf(
    "  [%.1f min] %-11s N_te=%s inst(tr/te)=%d/%d | LL M1/M1R/M4 = %.4f/%.4f/%.4f | dM1=%+.0f (t=%+.2f) dM1R=%+.0f (t=%+.2f) | c=%+.3f (%.3f) s=%+.2f (%.2f) phi=%.1f%% mu=%.1f%%\n",
    (proc.time()[["elapsed"]] - t_tp) / 60, type_name, format(n_te, big.mark = ","), n_inst_tr, n_inst_te,
    ll_m1, ll_m1r, ll_m4, gain_m1, t_m1, gain_m1r, t_m1r, c_m4, se_c, s_m4, se_s,
    100 * mean_phi, 100 * mean_mu)))
}
res_13f <- rbindlist(rows)[order(type)]

# ==============================================================================
# 3. Outputs
# ==============================================================================
res <- list(
  f13 = res_13f,
  fits = fits,
  design = list(
    universe = "top 1,000 CRSP stocks by market equity at q-1 with full characteristics at q (B02 section 5)",
    inst_filter = "20-900 universe holdings at q and q-1; all KY19-typed institutions, no sampling",
    train_quarters = range(tr_qs), train_qstep = TRAIN_QSTEP,
    test_quarters = c(Q_TE_FIRST, Q_TE_LAST),
    train_sampling = sprintf("builder choice-based subsample: all incumbents and entries, %d non-entrants per inst-quarter, ipw = n_00/%d", N00_KEEP, N00_KEEP),
    holdout_sampling = "unsubsampled, ipw = 1, evaluated quarter by quarter (cutoff re-solved per inst-quarter)",
    centring = "delta and lme_z centred per quarter at the universe-stock mean",
    nlminb = NLMINB_CTRL, gamma = list(maxit = GAMMA_MAXIT, tol = GAMMA_TOL),
    q_idx = "4*year + quarter", run_minutes = (proc.time()[["elapsed"]] - get(".t0_ex")) / 60)
)

# Exhibit table (paper layout) and .tex rows
stars <- function(t) fifelse(abs(t) >= 2.576, "^{***}", fifelse(abs(t) >= 1.960, "^{**}", fifelse(abs(t) >= 1.645, "^{*}", "")))
lab <- c("Banks", "Insurers", "Inv.\\ advisors", "Mutual fund fam.\\", "Pensions", "Other institutions")
tab <- res_13f[, .(type, type_name, n_te, n_inst_tr, n_inst_te, exit_rate, ll_m1, ll_m1r, ll_m4,
                   gain_m1, t_m1, gain_m1r, t_m1r, mean_phi, mean_mu, s_m1, s_m4, se_s,
                   c_m4, se_c, hold_rate, conv_m1, conv_m1r, conv_m4)]
save_exhibit(EX, tab, res)
fmtn <- function(x) formatC(x, format = "d", big.mark = "{,}")
tex <- res_13f[, sprintf("%s & $%s$ & $%.1f\\%%$ & $%.4f$ / $%.4f$ / $%.4f$ & $%s$ / $%s$ & $%.1f\\%%$ & $%.1f\\%%$ & $%.2f \\to %.2f%s$ $(%.2f)$ \\\\",
                         lab[type], fmtn(n_te), 100 * exit_rate, ll_m1, ll_m1r, ll_m4,
                         fmtn(round(gain_m1)), fmtn(round(gain_m1r)), 100 * mean_phi, 100 * mean_mu,
                         s_m1, s_m4, stars(s_m4 / se_s), se_s)]
writeLines(c("% T08_13f_m4: body rows for tab:m4_13f (generated by code/analysis/T08_13f_m4.R)", tex),
           p_exh(paste0(EX, ".tex")))

# Numbers quoted in the paper (Table 8, its caption, Section 5.3 text, intro)
old <- old_csv("table8_13f_fixed1k_exact_cutoff.csv")[order(type)]
num <- list()
add <- function(key, value, old_value = NA_real_, note = "")
  num[[length(num) + 1L]] <<- data.table(key_ = key, value = as.numeric(value), old_value = as.numeric(old_value), note = note)
s_m1_paper <- c(5.69, 5.91, 5.13, 5.29, 5.44, 4.57)
for (tp in 1:6) {
  r <- res_13f[type == tp]; o <- old[type == tp]; nm <- TYPE_NAMES[tp]
  add(paste0("n_te_", nm), r$n_te, o$n_te, "holdout rows")
  add(paste0("n_inst_tr_", nm), r$n_inst_tr, o$n_inst, "training institutions (caption); old caption printed 120/69/120/120/63/120")
  add(paste0("n_inst_te_", nm), r$n_inst_te, NA, "holdout institutions")
  add(paste0("exit_rate_", nm), r$exit_rate, o$exit_rate, "holdout quarterly exit rate")
  add(paste0("hold_rate_", nm), r$hold_rate, o$hold_rate, "holdout holding rate P (also Table 13 col 2)")
  add(paste0("ll_m1_", nm), r$ll_m1, o$ll_m1); add(paste0("ll_m1r_", nm), r$ll_m1r, o$ll_m1r)
  add(paste0("ll_m4_", nm), r$ll_m4, o$ll_m4)
  add(paste0("gain_m1_", nm), r$gain_m1, o$gain_m1, "LL points M4 vs M1")
  add(paste0("gain_m1r_", nm), r$gain_m1r, o$gain_m1r, "LL points M4 vs M1-Rich")
  add(paste0("t_m1_", nm), r$t_m1, o$t_m1, "institution-clustered OOS t, M4 vs M1")
  add(paste0("t_m1r_", nm), r$t_m1r, o$t_m1r, "institution-clustered OOS t, M4 vs M1-Rich")
  add(paste0("mean_phi_", nm), r$mean_phi, o$mean_phi); add(paste0("mean_mu_", nm), r$mean_mu, o$mean_mu)
  add(paste0("s_m1_", nm), r$s_m1, o$s_m1,
      sprintf("exact-cutoff M1 switching cost; paper Table 8 prints %.2f, which matches neither the old csv s_m1 nor s_m1r", s_m1_paper[tp]))
  add(paste0("s_m4_", nm), r$s_m4, o$s_m4); add(paste0("se_s_", nm), r$se_s, o$se_s)
  add(paste0("c_m4_", nm), r$c_m4, o$c_m4, "Table 13 col 1"); add(paste0("se_c_", nm), r$se_c, o$se_c, "Table 13 col 1")
  add(paste0("t_c_", nm), r$c_m4 / r$se_c, o$c_m4 / o$se_c, "text: t range of c")
}
add("n_te_total", sum(res_13f$n_te), sum(old$n_te), "text: 4.39 million holdout rows")
add("c_min", min(res_13f$c_m4), min(old$c_m4), "caption/text: c range [0.68, 1.74]")
add("c_max", max(res_13f$c_m4), max(old$c_m4))
add("t_c_min", min(res_13f$c_m4 / res_13f$se_c), min(old$c_m4 / old$se_c), "text: t = 3.65 to 19.3")
add("t_c_max", max(res_13f$c_m4 / res_13f$se_c), max(old$c_m4 / old$se_c))
add("s_m1_min", min(res_13f$s_m1), 4.57, "text: M1 switching costs 4.57 to 5.91 (old_value = paper; old csv range 4.16-5.53)")
add("s_m1_max", max(res_13f$s_m1), 5.91)
add("gain_m1_min", min(res_13f$gain_m1), min(old$gain_m1), "text: gains 1,033 (pensions) to 4,642 (MF families)")
add("gain_m1_max", max(res_13f$gain_m1), max(old$gain_m1))
add("mean_phi_min", min(res_13f$mean_phi), min(old$mean_phi), "text: 19.0% to 54.4%")
add("mean_phi_max", max(res_13f$mean_phi), max(old$mean_phi))
add("n_types_m4_beats_m1r_5pct", sum(res_13f$t_m1r > 1.96), sum(old$t_m1r > 1.96), "text/intro: five of six classes")
add("n_types_s_m4_le0_or_insig", sum(res_13f$s_m4 < 0 | abs(res_13f$s_m4 / res_13f$se_s) < 1.96),
    sum(old$s_m4 < 0 | abs(old$s_m4 / old$se_s) < 1.96), "text: s zero or negative in five of six classes")
save_numbers(EX, rbindlist(num))

toc("T08 done")
bad <- res_13f[conv_m1 != 0L | conv_m1r != 0L | conv_m4 != 0L]
if (nrow(bad) > 0L)
  stop(sprintf("T08: optimizer did not converge for types %s (results saved with conv codes; inspect before use)",
               paste(bad$type_name, collapse = ", ")))
if (max(res_13f$cap_err) > 1e-6 || max(res_13f$cap_err_tr) > 1e-6)
  warning(sprintf("T08: capacity residual up to %.2e (holdout) / %.2e (training)",
                  max(res_13f$cap_err), max(res_13f$cap_err_tr)))
