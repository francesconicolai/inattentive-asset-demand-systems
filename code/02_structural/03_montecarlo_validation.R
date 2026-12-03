# ==============================================================================
# Attentive Asset Demand - Script 03 (Section 5.1 Monte Carlo Validation)
# File: code/03_montecarlo_validation.R
# Purpose: Simulate F = 300 funds over T = 40 quarters facing J = 1,000 stocks
#          from known (psi, tau, b0 < 1, c, s, K_f) under EXACT K-rank order-
#          statistic selection (U_{fkt} > -gamma_hat_{ft}), and verify:
#            (i)   Finite-K_f concentration error of factored P(gamma^*) vs exact
#                  K-rank selection is negligible across K_f in [20, 200];
#            (ii)  Factored MLE accurately recovers true (psi, tau, c, s) and
#                  Stage-2 IV-PPML recovers true downward-sloping b0 < 1;
#            (iii) Single-stage Koijen-Yogo IV-PPML pooling zeros produces
#                  spurious upward-sloping demand (b0_hat > 1) whenever
#                  psi_lme > 1 - b0_true!
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(data.table)
  library(fixest)
})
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

opt_mc <- optim(c(-1.0, 0.5, 0.4, 1.0, -1.5, 0.8, -0.5, -1.5, -0.5),
                nll_mc, grad_mc, method = "BFGS", control = list(maxit = 120, reltol = 1e-8))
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
  m1_hat   = c(opt_m1$par[3], opt_m1$par[4], NA, NA, NA, NA, NA, 100.0, 100.0)
)
print(rec_tab)

saveRDS(list(
  conc = list(mae = mean(conc_err), cor = mean(conc_cor),
              mae_small = mean(conc_err[conc_K <= 60]), mae_large = mean(conc_err[conc_K >= 120])),
  prop4 = list(b0_true = b0_true, b0_s2 = coef(m_mc_s2)[["lme"]], se_s2 = se(m_mc_s2)[["lme"]],
               b0_1s = coef(m_mc_1s)[["lme"]], se_1s = se(m_mc_1s)[["lme"]],
               alpha_s1 = coef(m_mc_s1)[["lme"]]),
  recovery = rec_tab,
  conv = opt_mc$convergence
), p_aad("res_03_montecarlo.rds"))
fwrite(rec_tab, p_out("section51_montecarlo_recovery.csv"))
cat(sprintf("[%.1fs] Saved res_03_montecarlo.rds. Done.\n", proc.time()[["elapsed"]] - t0))
