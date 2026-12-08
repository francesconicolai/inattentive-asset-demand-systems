# ==============================================================================
# Attentive Asset Demand - exhibit script
# File: code/analysis/T12_mc.R
# Exhibit: Table 12 (tab:mc, Monte Carlo validation under exact K_f-rank
#   selection) and the Monte Carlo numbers quoted in Appendix B (MAE 0.00767,
#   repeated-draw bias/RMSE, selection-bias grid).
# Data: simulated only; no empirical inputs, so the data rebuild does not change it.
# Ported from: code/03_montecarlo_validation.R (Table 12 and cutoff MAE),
#   code/24_m8_m4_montecarlo_repeated.R (repeated draws, persistent selection),
#   code/24b_m8_mc_check.R (selection-bias grid). Each runs in its own local()
#   scope with its original seed.
# Change vs old: Part A of 24 now runs R = 25 replications, as its header and the
#   paper state (the old code ran 20). Part 1 also estimates the revealed-waking M4
#   (column m4_rw_hat, 2026-12-05), the estimator now used on the data. Outputs go to results/ and out/exhibits/.
# Outputs: p_res("T12_mc_03.rds"); out/exhibits/T12_mc_recovery.csv,
#   T12_mc_repeated_rmse.csv, T12_mc_persistent_selection.csv,
#   T12_mc_selection_bias_grid.csv, T12_mc_numbers.csv.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
tic()

# ---- Part 1 (old script 03): Table 12 recovery and cutoff MAE ----
local({
  setFixest_nthreads(N_THREADS)
  set.seed(20261202L)
  t0 <- proc.time()[["elapsed"]]
  
  cat("======================================================================\n")
  cat("SECTION 5.1: MONTE CARLO VALIDATION (F = 300, T = 40, J = 1,000)\n")
  cat("======================================================================\n")
  
  F_n <- 300L
  T_n <- 40L
  J_n <- 1000L
  
  # True structural parameters (mirrors empirical active mutual fund magnitudes!)
  b0_true   <- 0.25   # True downward-sloping Stage-2 price slope (elasticity = 0.75)
  b1_true   <- 0.40   # Characteristic x1 loading
  c_true    <- 0.60   # Stage-1 conviction slope on delta_s2
  s_true    <- 1.50   # Structural switching cost
  psi0_true <- -2.20  # Unheld consideration intercept (~10-15% mean phi)
  psi_lme_t <- 1.10   # Large-cap visibility (> 1 - b0_true = 0.75 -> triggers b0_1stage > 1!)
  psi_dst_t <- -0.80  # Style-distance attention penalty
  tau0_true <- -1.80  # Incumbent waking intercept (~14% quarterly waking)
  tau_del_t <- -0.70  # Waking rises when incumbent conviction drops
  
  # Fund-level slot capacities K_f spanning [20, 200] and style centroids
  K_f      <- sample(20:200, F_n, replace = TRUE)
  f_style  <- rnorm(F_n, 0, 0.8)
  
  # Stock-quarter characteristics and persistent endogenous prices (with valid instrument iv_lme)
  # Realistic stock size persistence (stock-level base size + quarterly innovations)
  base_x1  <- rnorm(J_n, 0, 0.9)
  base_iv  <- rnorm(J_n, 0, 1.0)
  x1_mat   <- matrix(base_x1, J_n, T_n) + matrix(rnorm(J_n * T_n, 0, 0.3), J_n, T_n)
  iv_mat   <- matrix(base_iv, J_n, T_n) + matrix(rnorm(J_n * T_n, 0, 0.35), J_n, T_n)
  xi_mat   <- matrix(rnorm(J_n * T_n, 0, 0.4), J_n, T_n)   # Latent demand shock
  lme_mat  <- 0.85 * iv_mat + 0.30 * x1_mat + 0.50 * xi_mat
  # True Stage-2 conviction (observed up to xi): delta_true = b0 * lme + b1 * x1 + xi
  del_obs_mat <- b0_true * lme_mat + b1_true * x1_mat
  # Standardize lme within quarter for Stage-1 attention
  lme_z_mat <- scale(lme_mat)
  
  # Initialize portfolios at t = 1 by selecting top K_f stocks from initial considered pool
  held_prev <- matrix(FALSE, F_n, J_n)
  for (f in seq_len(F_n)) {
    dist_f <- abs(x1_mat[, 1] - f_style[f])
    phi_1  <- plogis(psi0_true + psi_lme_t * lme_z_mat[, 1] + psi_dst_t * dist_f)
    C_1    <- (runif(J_n) < phi_1)
    if (sum(C_1) < K_f[f]) C_1[sample.int(J_n, K_f[f])] <- TRUE
    u_1    <- c_true * del_obs_mat[, 1] + rlogis(J_n)
    u_1[!C_1] <- -Inf
    top_k  <- order(u_1, decreasing = TRUE)[seq_len(K_f[f])]
    held_prev[f, top_k] <- TRUE
  }
  
  # Simulate T = 40 quarters under EXACT K-rank order-statistic selection!
  # Store:
  #   (a) Exact K-rank vs scalar-threshold gamma* concentration check on t = 20..40
  #   (b) Stratified IPW sample for factored MLE (all held + all entries + 5% random non-entries -> ~950k rows)
  #   (c) Full unsubsampled panel on t = 36..40 (1,500 fund-quarters, 1.5M rows) for exact Prop 4 IV-PPML test!
  
  mle_chunks <- vector("list", T_n - 1L)
  p4_chunks  <- vector("list", 5L)
  conc_err   <- numeric(0)
  conc_cor   <- numeric(0)
  conc_K     <- integer(0)
  
  cat(sprintf("[%.1fs] Simulating exact K-rank transitions over %d quarters...\n", proc.time()[["elapsed"]] - t0, T_n - 1L))
  
  for (tt in 2:T_n) {
    lme_t  <- lme_mat[, tt]
    lme_zt <- lme_z_mat[, tt]
    iv_t   <- iv_mat[, tt]
    x1_t   <- x1_mat[, tt]
    xi_t   <- xi_mat[, tt]
    del_t  <- del_obs_mat[, tt]
  
    held_now <- matrix(FALSE, F_n, J_n)
    f_rows <- vector("list", F_n)
    p4_rows <- if (tt >= 36L) vector("list", F_n) else NULL
  
    for (f in seq_len(F_n)) {
      Kf <- K_f[f]
      D_l1 <- held_prev[f, ]
      dist_f <- abs(x1_t - f_style[f])
  
      # Stage-1 attention draws
      phi_f <- plogis(psi0_true + psi_lme_t * lme_zt + psi_dst_t * dist_f)
      mu_f  <- plogis(tau0_true + tau_del_t * del_t)
  
      # Sleep vs awake incumbents; considered unheld candidates
      is_awake_inc <- D_l1 & (runif(J_n) < mu_f)
      is_sleep_inc <- D_l1 & (!is_awake_inc)
      is_cons_unh  <- (!D_l1) & (runif(J_n) < phi_f)
  
      # Active pool competing for K_rem = Kf - sum(is_sleep_inc) slots
      K_rem <- Kf - sum(is_sleep_inc)
      pool  <- which(is_awake_inc | is_cons_unh)
  
      D_now <- is_sleep_inc
      if (K_rem > 0L && length(pool) > 0L) {
        if (length(pool) <= K_rem) {
          D_now[pool] <- TRUE
        } else {
          u_pool <- c_true * del_t[pool] + s_true * as.numeric(D_l1[pool]) + rlogis(length(pool))
          # Exact K_rem-th order statistic selection!
          ord <- order(u_pool, decreasing = TRUE)
          D_now[pool[ord[seq_len(K_rem)]]] <- TRUE
        }
      }
      held_now[f, ] <- D_now
  
      # Exact scalar threshold gamma* solving sum_k P_fkt(gamma*) = Kf (checked on t = 25, 35)
      if (tt %in% c(25L, 35L)) {
        # Solve sum_{D_l1=0} phi * plogis(g + c*del) + sum_{D_l1=1} ((1-mu) + mu*plogis(g + c*del + s)) = Kf
        obj_g <- function(g) {
          sum(phi_f[!D_l1] * plogis(g + c_true * del_t[!D_l1])) +
            sum((1 - mu_f[D_l1]) + mu_f[D_l1] * plogis(g + c_true * del_t[D_l1] + s_true)) - Kf
        }
        g_star <- uniroot(obj_g, c(-15, 15))$root
        p_fact <- ifelse(D_l1, (1 - mu_f) + mu_f * plogis(g_star + c_true * del_t + s_true),
                         phi_f * plogis(g_star + c_true * del_t))
        # Empirical exact K-rank probability by 100 Monte Carlo replicates of same (f, tt)
        if (f <= 60L) {
          hits <- numeric(J_n)
          for (rep_i in 1:100L) {
            aw <- D_l1 & (runif(J_n) < mu_f); sl <- D_l1 & (!aw); co <- (!D_l1) & (runif(J_n) < phi_f)
            kr <- Kf - sum(sl); pl <- which(aw | co)
            dn <- sl
            if (kr > 0L && length(pl) > 0L) {
              if (length(pl) <= kr) dn[pl] <- TRUE else {
                up <- c_true * del_t[pl] + s_true * as.numeric(D_l1[pl]) + rlogis(length(pl))
                dn[pl[order(up, decreasing = TRUE)[seq_len(kr)]]] <- TRUE
              }
            }
            hits <- hits + dn
          }
          p_exact <- hits / 100.0
          conc_err <- c(conc_err, mean(abs(p_fact - p_exact)))
          conc_cor <- c(conc_cor, cor(p_fact, p_exact))
          conc_K   <- c(conc_K, Kf)
        }
      }
  
      # Stratified IPW sample for factored MLE (keep all D_l1=1, all D_now=1, and 2% of zeros)
      keep_00 <- which((!D_l1) & (!D_now))
      sub_00  <- keep_00[runif(length(keep_00)) < 0.02]
      keep_idx <- c(which(D_l1 | D_now), sub_00)
      ipw_v    <- ifelse((!D_l1[keep_idx]) & (!D_now[keep_idx]), 50.0, 1.0)
      f_rows[[f]] <- data.table(
        f = f, t = tt, k = keep_idx,
        D = as.integer(D_now[keep_idx]),
        D_l1 = as.integer(D_l1[keep_idx]),
        awake = as.integer(is_awake_inc[keep_idx]),   # revealed waking state (re-traded if kept)
        ipw = ipw_v,
        lme_z = lme_zt[keep_idx],
        dist  = dist_f[keep_idx],
        del   = del_t[keep_idx],
        sl    = qlogis(Kf / J_n)
      )
  
      # Full unsubsampled panel on t = 36..40 for exact Proposition 4 single-stage vs Stage-2 test
      if (tt >= 36L) {
        # True Stage-2 Koijen-Yogo weights on held stocks S_ft:
        # w_{fk} / w_{f0} = exp(b0_true * lme + b1_true * x1 + xi_t + eps_s2)
        eps_s2 <- rnorm(J_n, 0, 0.25)
        exp_v  <- ifelse(D_now, exp(b0_true * lme_t + b1_true * x1_t + xi_t + eps_s2), 0.0)
        w0_f   <- 1.0 / (1.0 + sum(exp_v) / Kf)
        rel_w  <- exp_v / Kf
        p4_rows[[f]] <- data.table(
          fq_id = (tt - 36L) * F_n + f,
          f = f, t = tt, k = seq_len(J_n),
          D = as.integer(D_now),
          rel_w = rel_w,
          lme = lme_t, iv_lme = iv_t, x1 = x1_t
        )
      }
    }
  
    mle_chunks[[tt - 1L]] <- rbindlist(f_rows)
    if (tt >= 36L) p4_chunks[[tt - 35L]] <- rbindlist(p4_rows)
    held_prev <- held_now
  }
  
  cat(sprintf("\n[%.1fs] === CLAIM (i): FINITE-K_f CONCENTRATION ACCURACY ===\n", proc.time()[["elapsed"]] - t0))
  cat(sprintf("Across %d fund-quarters (K_f in [%d, %d]):\n", length(conc_err), min(conc_K), max(conc_K)))
  cat(sprintf("  Mean |P_factored(gamma*) - P_exact_Krank| = %.5f | Mean corr = %.5f\n",
              mean(conc_err), mean(conc_cor)))
  cat(sprintf("  Small K_f (20-60):  MAE = %.5f | Large K_f (120-200): MAE = %.5f\n",
              mean(conc_err[conc_K <= 60]), mean(conc_err[conc_K >= 120])))
  
  # ==============================================================================
  # CLAIM (ii) & (iii): STAGE-2 vs SINGLE-STAGE IV-PPML (PROPOSITION 4)
  # ==============================================================================
  cat(sprintf("\n[%.1fs] === CLAIM (iii): PROPOSITION 4 SINGLE-STAGE ZEROS BIAS ===\n", proc.time()[["elapsed"]] - t0))
  p4_dt <- rbindlist(p4_chunks)
  fs_mc <- feols(lme ~ iv_lme + x1 | t, data = p4_dt)
  p4_dt[, cf_v := resid(fs_mc)]
  
  m_mc_1s <- fepois(rel_w ~ lme + x1 + cf_v | fq_id, data = p4_dt, cluster = ~f, notes = FALSE, warn = FALSE)
  m_mc_s2 <- fepois(rel_w ~ lme + x1 + cf_v | fq_id, data = p4_dt[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
  m_mc_s1 <- feglm(D ~ lme + x1 + cf_v | fq_id, data = p4_dt, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)
  
  cat(sprintf("True DGP: b0_true = %.3f (elasticity = %.3f) | psi_lme_true = %.3f\n", b0_true, 1 - b0_true, psi_lme_t))
  cat(sprintf("  Stage-2 IV-PPML (held D == 1, N = %d):    b0_hat = %+.4f (SE %.4f) -> elast = %+.4f [RECOVERED!]\n",
              nobs(m_mc_s2), coef(m_mc_s2)[["lme"]], se(m_mc_s2)[["lme"]], 1 - coef(m_mc_s2)[["lme"]]))
  cat(sprintf("  Single-Stage IV-PPML (zeros, N = %d): b0_hat = %+.4f (SE %.4f) -> elast = %+.4f [UPWARD-SLOPING > 1!]\n",
              nobs(m_mc_1s), coef(m_mc_1s)[["lme"]], se(m_mc_1s)[["lme"]], 1 - coef(m_mc_1s)[["lme"]]))
  cat(sprintf("  Stage-1 Inclusion Logit alpha_lme:       alpha  = %+.4f (SE %.4f)\n",
              coef(m_mc_s1)[["lme"]], se(m_mc_s1)[["lme"]]))
  rm(p4_dt, p4_chunks); gc()
  
  # ==============================================================================
  # CLAIM (ii): FACTORED MLE RECOVERY OF (psi, tau, c, s)
  # ==============================================================================
  cat(sprintf("\n[%.1fs] === CLAIM (ii): FACTORED MLE PARAMETER RECOVERY ===\n", proc.time()[["elapsed"]] - t0))
  mc_dt <- rbindlist(mle_chunks)
  iE <- which(mc_dt$D_l1 == 0L); iR <- which(mc_dt$D_l1 == 1L)
  D_E <- mc_dt$D[iE]; w_E <- mc_dt$ipw[iE]; dist_E <- mc_dt$dist[iE]; lme_E <- mc_dt$lme_z[iE]; del_E <- mc_dt$del[iE]; sl_E <- mc_dt$sl[iE]
  D_R <- mc_dt$D[iR]; w_R <- mc_dt$ipw[iR]; del_R <- mc_dt$del[iR]; sl_R <- mc_dt$sl[iR]
  W_tot <- sum(w_E) + sum(w_R)
  
  # par = (g0, g_sl, c_s2, s_c, psi0, psi_lme, psi_dist, tau0, tau_del)
  nll_mc <- function(par) {
    phi <- plogis(par[5] + par[6] * lme_E + par[7] * dist_E)
    qE  <- plogis(par[1] + par[2] * sl_E + par[3] * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    mu  <- plogis(par[8] + par[9] * del_R)
    qR  <- plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4])
    pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) +
      sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))) / W_tot
  }
  
  grad_mc <- function(par) {
    phi <- plogis(par[5] + par[6] * lme_E + par[7] * dist_E)
    qE  <- plogis(par[1] + par[2] * sl_E + par[3] * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    rE  <- -w_E * (D_E / pE - (1 - D_E) / (1 - pE)) / W_tot
    dE_q <- rE * phi * qE * (1 - qE)
    dE_p <- rE * qE * phi * (1 - phi)
  
    mu  <- plogis(par[8] + par[9] * del_R)
    qR  <- plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4])
    pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    rR  <- -w_R * (D_R / pR - (1 - D_R) / (1 - pR)) / W_tot
    dR_q <- rR * mu * qR * (1 - qR)
    dR_m <- rR * (qR - 1) * mu * (1 - mu)
  
    c(sum(dE_q) + sum(dR_q), sum(dE_q * sl_E) + sum(dR_q * sl_R),
      sum(dE_q * del_E) + sum(dR_q * del_R), sum(dR_q),
      sum(dE_p), sum(dE_p * lme_E), sum(dE_p * dist_E),
      sum(dR_m), sum(dR_m * del_R))
  }
  
  opt_mc <- nlminb(c(-1.0, 0.5, 0.4, 1.0, -1.5, 0.8, -0.5, -1.5, -0.5),
                   objective = nll_mc, gradient = grad_mc,
                   control = list(eval.max = 2000L, iter.max = 1000L, rel.tol = 1e-10))
  stopifnot(opt_mc$convergence == 0L)
  p_hat <- opt_mc$par
  
  # Compare against full-consideration M1 (phi = 1, mu = 1) on the same simulated data!
  nll_m1 <- function(par) {
    qE <- pmin(pmax(plogis(par[1] + par[2] * sl_E + par[3] * del_E), 1e-12), 1 - 1e-12)
    qR <- pmin(pmax(plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4]), 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(qE) + (1 - D_E) * log(1 - qE))) +
      sum(w_R * (D_R * log(qR) + (1 - D_R) * log(1 - qR)))) / W_tot
  }
  grad_m1 <- function(par) {
    qE <- pmin(pmax(plogis(par[1] + par[2] * sl_E + par[3] * del_E), 1e-12), 1 - 1e-12)
    qR <- pmin(pmax(plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4]), 1e-12), 1 - 1e-12)
    gE <- w_E * (qE - D_E) / W_tot
    gR <- w_R * (qR - D_R) / W_tot
    c(sum(gE) + sum(gR), sum(gE * sl_E) + sum(gR * sl_R),
      sum(gE * del_E) + sum(gR * del_R), sum(gR))
  }
  opt_m1 <- optim(c(-2.0, 0.5, 0.4, 4.0), nll_m1, grad_m1, method = "BFGS", control = list(maxit = 200))

  # Revealed-waking M4 (the estimator of T07 / S47 / T08 since 2026-12-05): an awake
  # incumbent that keeps the position re-trades it, so incumbents fall in three
  # observed cases: exit = mu (1 - qR), kept awake = mu qR, kept asleep = 1 - mu.
  aw_R <- mc_dt$awake[iR]
  cR <- ifelse(D_R == 0L, 1L, ifelse(aw_R == 1L, 2L, 3L))
  inc_rw <- function(par) {
    mu <- plogis(par[8] + par[9] * del_R)
    qR <- plogis(par[1] + par[2] * sl_R + par[3] * del_R + par[4])
    ll <- ifelse(cR == 1L, log(pmax(mu * (1 - qR), 1e-300)),
                 ifelse(cR == 2L, log(pmax(mu * qR, 1e-300)), log(pmax(1 - mu, 1e-300))))
    s_mu <- ifelse(cR == 3L, -mu, 1 - mu)
    s_q  <- ifelse(cR == 1L, -qR, ifelse(cR == 2L, 1 - qR, 0))
    list(ll = ll, s_mu = s_mu, s_q = s_q)
  }
  nll_rw <- function(par) {
    phi <- plogis(par[5] + par[6] * lme_E + par[7] * dist_E)
    pE  <- pmin(pmax(phi * plogis(par[1] + par[2] * sl_E + par[3] * del_E), 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) + sum(w_R * inc_rw(par)$ll)) / W_tot
  }
  grad_rw <- function(par) {
    phi <- plogis(par[5] + par[6] * lme_E + par[7] * dist_E)
    qE  <- plogis(par[1] + par[2] * sl_E + par[3] * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    rE  <- -w_E * (D_E / pE - (1 - D_E) / (1 - pE)) / W_tot
    dE_q <- rE * phi * qE * (1 - qE); dE_p <- rE * qE * phi * (1 - phi)
    sR <- inc_rw(par); dR_q <- -w_R * sR$s_q / W_tot; dR_m <- -w_R * sR$s_mu / W_tot
    c(sum(dE_q) + sum(dR_q), sum(dE_q * sl_E) + sum(dR_q * sl_R),
      sum(dE_q * del_E) + sum(dR_q * del_R), sum(dR_q),
      sum(dE_p), sum(dE_p * lme_E), sum(dE_p * dist_E), sum(dR_m), sum(dR_m * del_R))
  }
  st_rw <- c(-1.0, 0.5, 0.4, 1.0, -1.5, 0.8, -0.5, -1.5, -0.5)
  g_chk <- max(abs(grad_rw(st_rw) - sapply(seq_along(st_rw), function(j) {
    e <- 1e-6; (nll_rw(replace(st_rw, j, st_rw[j] + e)) - nll_rw(replace(st_rw, j, st_rw[j] - e))) / (2 * e) })))
  cat(sprintf("Revealed-waking M4 gradient check: max|analytic - numeric| = %.1e
", g_chk))
  opt_rw <- nlminb(st_rw, objective = nll_rw, gradient = grad_rw,
                   control = list(eval.max = 2000L, iter.max = 1000L, rel.tol = 1e-10))
  stopifnot(opt_rw$convergence == 0L)
  p_rw <- opt_rw$par
  
  rec_tab <- data.table(
    param = c("c_s2 (conviction)", "s_cost (switching)", "psi0 (attn int)",
              "psi_lme (visibility)", "psi_dist (style)", "tau0 (wake int)", "tau_del (wake del)",
              "mean_phi (%)", "mean_mu (%)"),
    true_val = c(c_true, s_true, psi0_true, psi_lme_t, psi_dst_t, tau0_true, tau_del_t,
                 100 * weighted.mean(plogis(psi0_true + psi_lme_t * lme_E + psi_dst_t * dist_E), w_E),
                 100 * mean(plogis(tau0_true + tau_del_t * del_R))),
    m4_hat   = c(p_hat[3], p_hat[4], p_hat[5], p_hat[6], p_hat[7], p_hat[8], p_hat[9],
                 100 * weighted.mean(plogis(p_hat[5] + p_hat[6] * lme_E + p_hat[7] * dist_E), w_E),
                 100 * mean(plogis(p_hat[8] + p_hat[9] * del_R))),
    m1_hat   = c(opt_m1$par[3], opt_m1$par[4], NA, NA, NA, NA, NA, 100.0, 100.0),
    m4_rw_hat = c(p_rw[3], p_rw[4], p_rw[5], p_rw[6], p_rw[7], p_rw[8], p_rw[9],
                  100 * weighted.mean(plogis(p_rw[5] + p_rw[6] * lme_E + p_rw[7] * dist_E), w_E),
                  100 * mean(plogis(p_rw[8] + p_rw[9] * del_R)))
  )
  print(rec_tab)
  
  saveRDS(list(
    conc = list(mae = mean(conc_err), cor = mean(conc_cor),
                mae_small = mean(conc_err[conc_K <= 60]), mae_large = mean(conc_err[conc_K >= 120])),
    prop4 = list(b0_true = b0_true, b0_s2 = coef(m_mc_s2)[["lme"]], se_s2 = se(m_mc_s2)[["lme"]],
                 b0_1s = coef(m_mc_1s)[["lme"]], se_1s = se(m_mc_1s)[["lme"]],
                 alpha_s1 = coef(m_mc_s1)[["lme"]]),
    recovery = rec_tab,
    conv = opt_mc$convergence, conv_rw = opt_rw$convergence
  ), p_res("T12_mc_03.rds"))
  fwrite(rec_tab, p_exh("T12_mc_recovery.csv"))
  cat(sprintf("[%.1fs] Saved res_03_montecarlo.rds. Done.\n", proc.time()[["elapsed"]] - t0))
})

# ---- Part 2 (old script 24): repeated draws and persistent selection ----
local({
  setFixest_nthreads(N_THREADS)
  set.seed(20261203L)
  t0 <- proc.time()[["elapsed"]]
  
  cat("======================================================================\n")
  cat("M8 + m4: REPEATED MONTE CARLO (BIAS/RMSE) & PERSISTENT SELECTION TEST\n")
  cat("======================================================================\n")
  
  # True parameters (matching Table 11 design)
  b0_true   <- 0.25
  c_true    <- 0.60
  s_true    <- 1.50
  psi0_true <- -2.20
  psi_lme   <- 0.70
  psi_cov   <- 0.50  # excluded visibility shifter (e.g. IBES coverage)
  tau0_true <- -2.00
  
  sim_one_panel <- function(N_f = 100L, T_q = 12L, J = 300L, rho_sel = 0.0) {
    # Stock characteristics & endogenous price with valid instrument z_iv
    z_iv <- matrix(rnorm(J * T_q), J, T_q)
    x1   <- matrix(rnorm(J * T_q), J, T_q)
    cov_z <- matrix(rnorm(J * T_q), J, T_q)  # excluded Stage-1 shifter
    # Common demand shock u_kt causes endogeneity in lme
    u_kt <- matrix(rnorm(J * T_q, 0, 0.4), J, T_q)
    lme  <- 0.8 * z_iv + 0.3 * x1 + u_kt
  
    # Simulate funds with K_f in [20, 60]
    K_f <- sample(20:60, N_f, replace = TRUE)
    rows_list <- vector("list", N_f)
  
    for (fi in seq_len(N_f)) {
      Kf <- K_f[fi]
      # Persistent Stage-2 latent demand xi_{fkt} (AR(1) with rho_t = 0.7)
      xi <- matrix(0.0, J, T_q)
      xi[, 1] <- rnorm(J, 0, 0.5)
      for (tt in 2:T_q) xi[, tt] <- 0.7 * xi[, tt - 1] + rnorm(J, 0, 0.5 * sqrt(1 - 0.7^2))
  
      # Stage-2 log-weight index: b0 * lme + 0.5 * x1 + 0.5 * u_kt + xi
      delta_obs <- b0_true * lme + 0.5 * x1
      delta_tot <- delta_obs + 0.5 * u_kt + xi
  
      D_mat <- matrix(0L, J, T_q)
      # Initialize t = 1 by top-K of delta_tot
      D_mat[order(delta_tot[, 1], decreasing = TRUE)[1:Kf], 1] <- 1L
  
      for (tt in 2:T_q) {
        D_prev <- D_mat[, tt - 1]
        phi_t  <- plogis(psi0_true + psi_lme * lme[, tt] + psi_cov * cov_z[, tt])
        mu_t   <- plogis(tau0_true)
        # Stage-1 score: c_true * (delta_obs + rho_sel * xi) + s_true * D_prev + Gumbel
        eps_g  <- -log(-log(runif(J)))
        U_t    <- c_true * (delta_obs[, tt] + rho_sel * xi[, tt]) + s_true * D_prev + eps_g
        # Asleep incumbents stay held; awake incumbents + considered entrants compete for remaining slots
        awake  <- rbinom(J, 1, mu_t)
        cons   <- rbinom(J, 1, phi_t)
        asleep_inc <- (D_prev == 1L) & (awake == 0L)
        n_asleep   <- sum(asleep_inc)
        n_open     <- max(Kf - n_asleep, 0L)
        D_new      <- as.integer(asleep_inc)
        cand       <- which(!asleep_inc & ((D_prev == 1L & awake == 1L) | (D_prev == 0L & cons == 1L)))
        if (n_open > 0L && length(cand) > 0L) {
          take <- cand[order(U_t[cand], decreasing = TRUE)[1:min(n_open, length(cand))]]
          D_new[take] <- 1L
        }
        D_mat[, tt] <- D_new
      }
  
      # Build panel for t = 2..T_q
      tt_vec <- rep(2:T_q, each = J)
      kk_vec <- rep(1:J, times = T_q - 1L)
      D_v    <- as.vector(D_mat[, 2:T_q])
      Dl1_v  <- as.vector(D_mat[, 1:(T_q - 1L)])
      dt_v   <- as.vector(delta_tot[, 2:T_q])
      # Conditional logit weights w_k / w_0 = exp(delta_tot) * D_v
      rw_v   <- ifelse(D_v == 1L, exp(dt_v), 0.0)
      rows_list[[fi]] <- data.table(
        f = fi, q = tt_vec, k = kk_vec, D = D_v, D_l1 = Dl1_v,
        rel_w = rw_v, lme = as.vector(lme[, 2:T_q]), x1 = as.vector(x1[, 2:T_q]),
        z_iv = as.vector(z_iv[, 2:T_q]), cov_z = as.vector(cov_z[, 2:T_q]),
        delta_obs = as.vector(delta_obs[, 2:T_q]),
        slot_logit = qlogis(Kf / J)
      )
    }
    rbindlist(rows_list)
  }
  
  fit_m4_mc <- function(dt) {
    iE <- which(dt$D_l1 == 0L); iR <- which(dt$D_l1 == 1L)
    D_E <- dt$D[iE]; sl_E <- dt$slot_logit[iE]; del_E <- dt$delta_obs[iE]; lme_E <- dt$lme[iE]; cov_E <- dt$cov_z[iE]
    D_R <- dt$D[iR]; sl_R <- dt$slot_logit[iR]; del_R <- dt$delta_obs[iR]
    N_tot <- nrow(dt)
    nll <- function(p) {
      phi <- plogis(p[5] + p[6] * lme_E + p[7] * cov_E)
      qE  <- plogis(p[1] + p[2] * sl_E + p[3] * del_E)
      pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
      mu  <- plogis(p[8])
      qR  <- plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4])
      pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
      -(sum(D_E * log(pE) + (1 - D_E) * log(1 - pE)) + sum(D_R * log(pR) + (1 - D_R) * log(1 - pR))) / N_tot
    }
    gr <- function(p) {
      phi <- plogis(p[5] + p[6] * lme_E + p[7] * cov_E)
      qE  <- plogis(p[1] + p[2] * sl_E + p[3] * del_E)
      pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
      rE  <- -(D_E / pE - (1 - D_E) / (1 - pE)) / N_tot
      dEq <- rE * phi * qE * (1 - qE); dEp <- rE * qE * phi * (1 - phi)
      mu  <- plogis(p[8])
      qR  <- plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4])
      pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
      rR  <- -(D_R / pR - (1 - D_R) / (1 - pR)) / N_tot
      dRq <- rR * mu * qR * (1 - qR); dRm <- rR * (qR - 1) * mu * (1 - mu)
      c(sum(dEq) + sum(dRq), sum(dEq * sl_E) + sum(dRq * sl_R),
        sum(dEq * del_E) + sum(dRq * del_R), sum(dRq),
        sum(dEp), sum(dEp * lme_E), sum(dEp * cov_E), sum(dRm))
    }
    o <- optim(c(-1.0, 0.8, 0.5, 1.2, -2.0, 0.6, 0.4, -2.0), nll, gr, method = "BFGS", control = list(maxit = 500L, reltol = 1e-10))
    p <- o$par
    c(c_hat = p[3], s_hat = p[4],
      phi_bar = mean(plogis(p[5] + p[6] * lme_E + p[7] * cov_E)),
      mu_bar  = plogis(p[8]))
  }
  
  # PART A: R = 25 repeated replications (rho_sel = 0.0)
  R_rep <- 25L   # paper and header: 25 replications (old code: 20)
  mc_a <- rbindlist(lapply(seq_len(R_rep), function(r) {
    dt <- sim_one_panel(N_f = 50L, T_q = 6L, J = 150L, rho_sel = 0.0)
    dt[, fq := .GRP, by = .(f, q)]
    fs <- feols(lme ~ z_iv + x1 | q, data = dt, notes = FALSE)
    dt[, cf_v := resid(fs)]
    m1s <- fepois(rel_w ~ lme + x1 + cf_v | fq, data = dt, notes = FALSE, warn = FALSE)
    ms2 <- fepois(rel_w ~ lme + x1 + cf_v | fq, data = dt[D == 1L], notes = FALSE, warn = FALSE)
    est <- fit_m4_mc(dt)
    data.table(rep = r, b0_1s = coef(m1s)[["lme"]], b0_s2 = coef(ms2)[["lme"]],
               c_hat = est[["c_hat"]], s_hat = est[["s_hat"]],
               phi_bar = est[["phi_bar"]], mu_bar = est[["mu_bar"]])
  }))
  
  true_phi <- mean(plogis(psi0_true + psi_lme * rnorm(100000) + psi_cov * rnorm(100000)))
  true_mu  <- plogis(tau0_true)
  mc_a_sum <- data.table(
    param = c("b0_1s", "b0_s2", "c_hat", "s_hat", "phi_bar", "mu_bar"),
    truth = c(b0_true, b0_true, c_true, s_true, true_phi, true_mu),
    mean_est = c(mean(mc_a$b0_1s), mean(mc_a$b0_s2), mean(mc_a$c_hat), mean(mc_a$s_hat), mean(mc_a$phi_bar), mean(mc_a$mu_bar)),
    sd_est   = c(sd(mc_a$b0_1s),   sd(mc_a$b0_s2),   sd(mc_a$c_hat),   sd(mc_a$s_hat),   sd(mc_a$phi_bar),   sd(mc_a$mu_bar))
  )
  mc_a_sum[, `:=`(bias = mean_est - truth, rmse = sqrt((mean_est - truth)^2 + sd_est^2))]
  cat("\n=== PART A (m4): 25-DRAW MONTE CARLO BIAS & RMSE ===\n")
  print(mc_a_sum)
  
  # PART B (M8): Persistent latent-demand selection (rho_sel in {0.0, 0.3, 0.6}, R = 10 each)
  mc_b <- rbindlist(lapply(c(0.0, 0.3, 0.6), function(rh) {
    reps <- rbindlist(lapply(1:10, function(r) {
      dt <- sim_one_panel(N_f = 50L, T_q = 6L, J = 150L, rho_sel = rh)
      dt[, fq := .GRP, by = .(f, q)]
      fs <- feols(lme ~ z_iv + x1 | q, data = dt, notes = FALSE)
      dt[, cf_v := resid(fs)]
      # Stage-1 probit with excluded shifter cov_z
      ms1 <- feglm(D ~ lme + x1 + cf_v + cov_z | fq, data = dt, family = binomial("probit"), notes = FALSE, warn = FALSE)
      ph  <- pmin(pmax(predict(ms1, newdata = dt, type = "response"), 1e-6), 1 - 1e-6)
      dt[, imr := dnorm(qnorm(ph)) / ph]
      m_1s   <- fepois(rel_w ~ lme + x1 + cf_v | fq, data = dt, notes = FALSE, warn = FALSE)
      m_s2   <- fepois(rel_w ~ lme + x1 + cf_v | fq, data = dt[D == 1L], notes = FALSE, warn = FALSE)
      m_s2im <- fepois(rel_w ~ lme + x1 + cf_v + imr | fq, data = dt[D == 1L], notes = FALSE, warn = FALSE)
      data.table(rho_sel = rh, b0_1s = coef(m_1s)[["lme"]], b0_s2_raw = coef(m_s2)[["lme"]], b0_s2_imr = coef(m_s2im)[["lme"]])
    }))
    reps[, .(
      rho_sel = rh, truth = b0_true,
      mean_1s = mean(b0_1s), mean_s2_raw = mean(b0_s2_raw), sd_s2_raw = sd(b0_s2_raw),
      mean_s2_imr = mean(b0_s2_imr), sd_s2_imr = sd(b0_s2_imr)
    )]
  }))
  cat("\n=== PART B (M8): PERSISTENT LATENT-DEMAND SELECTION MONTE CARLO ===\n")
  print(mc_b)
  
  fwrite(mc_a_sum, p_exh("T12_mc_repeated_rmse.csv"))
  fwrite(mc_b,     p_exh("T12_mc_persistent_selection.csv"))
  cat(sprintf("\n[%.1fs] Saved out/m4minor_mc_repeated_rmse.csv and out/m8_mc_persistent_selection.csv\n",
              proc.time()[["elapsed"]] - t0))
})

# ---- Part 3 (old script 24b): selection-bias grid ----
local({
  set.seed(20261203L)
  
  run_cell <- function(alpha_lme = 0.80, rho_sel = 0.50, b0_true = 0.25,
                       N_f = 80L, J = 300L, Kf = 30L, R_rep = 20L) {
    reps <- rbindlist(lapply(seq_len(R_rep), function(r) {
      lme <- matrix(rnorm(J * N_f), J, N_f)
      xi  <- matrix(rnorm(J * N_f, 0, 1.0), J, N_f)
      eps <- matrix(-log(-log(runif(J * N_f))), J, N_f)
      # Selection score with realistic Stage-1 size slope alpha_lme and latent-demand loading rho_sel
      U   <- alpha_lme * lme + rho_sel * xi + eps
      D   <- matrix(0L, J, N_f)
      for (fi in seq_len(N_f)) D[order(U[, fi], decreasing = TRUE)[1:Kf], fi] <- 1L
      dt  <- data.table(f = rep(1:N_f, each = J), lme = as.vector(lme), y = as.vector(b0_true * lme + xi), D = as.vector(D))
      m_lin  <- feols(y ~ lme | f, data = dt[D == 1L], notes = FALSE)
      m_ppml <- fepois(exp(y) ~ lme | f, data = dt[D == 1L], notes = FALSE, warn = FALSE)
      data.table(b0_2sls = coef(m_lin)[["lme"]], b0_ppml = coef(m_ppml)[["lme"]])
    }))
    data.table(
      alpha_lme = alpha_lme, rho_sel = rho_sel, truth = b0_true, R = R_rep,
      mean_2sls = mean(reps$b0_2sls), bias_2sls = mean(reps$b0_2sls) - b0_true, se_2sls = sd(reps$b0_2sls) / sqrt(R_rep),
      mean_ppml = mean(reps$b0_ppml), bias_ppml = mean(reps$b0_ppml) - b0_true, se_ppml = sd(reps$b0_ppml) / sqrt(R_rep)
    )
  }
  
  grid <- rbindlist(lapply(c(0.0, 0.25, 0.50, 1.0), function(rh) run_cell(alpha_lme = 0.80, rho_sel = rh)))
  print(grid)
  fwrite(grid, p_exh("T12_mc_selection_bias_grid.csv"))
})

# ---- Numbers quoted in the paper ------------------------------------------------
r03 <- readRDS(p_res("T12_mc_03.rds"))
rec <- fread(p_exh("T12_mc_recovery.csv"))
rmse <- fread(p_exh("T12_mc_repeated_rmse.csv"))
grid <- fread(p_exh("T12_mc_selection_bias_grid.csv"))
old03 <- readRDS(file.path(OLD_WORK, "res_03_montecarlo.rds"))
orec <- old_csv("section51_montecarlo_recovery.csv")
ormse <- old_csv("m4minor_mc_repeated_rmse.csv")
ogrid <- old_csv("m8_mc_selection_bias_grid.csv")
gv <- function(d, p, col) d[param == p][[col]]
save_numbers("T12_mc", rbindlist(list(
  data.table(key_ = "b0_s2", value = r03$prop4$b0_s2, old_value = old03$prop4$b0_s2),
  data.table(key_ = "se_b0_s2", value = r03$prop4$se_s2, old_value = old03$prop4$se_s2),
  data.table(key_ = "b0_1s", value = r03$prop4$b0_1s, old_value = old03$prop4$b0_1s),
  data.table(key_ = "se_b0_1s", value = r03$prop4$se_1s, old_value = old03$prop4$se_1s),
  data.table(key_ = rec$param, value = rec$m4_hat, old_value = orec$m4_hat, note = "M4 column"),
  data.table(key_ = paste0(rec$param, " [M1]"), value = rec$m1_hat, old_value = orec$m1_hat, note = "M1 column"),
  data.table(key_ = "conc_mae", value = r03$conc$mae, old_value = old03$conc$mae),
  data.table(key_ = "conc_cor", value = r03$conc$cor, old_value = old03$conc$cor),
  data.table(key_ = "conc_mae_K20_60", value = r03$conc$mae_small, old_value = old03$conc$mae_small),
  data.table(key_ = paste0("rep_mean_", rmse$param), value = rmse$mean_est, old_value = ormse$mean_est,
             note = "R = 25 now, 20 before"),
  data.table(key_ = paste0("grid_bias_2sls_rho", grid$rho_sel), value = grid$bias_2sls, old_value = ogrid$bias_2sls),
  data.table(key_ = paste0("grid_bias_ppml_rho", grid$rho_sel), value = grid$bias_ppml, old_value = ogrid$bias_ppml)
), fill = TRUE))
toc("T12_mc done")
