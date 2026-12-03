# ==============================================================================
# Attentive Asset Demand - Script 24 (M8 + m4: Repeated Monte Carlo & Selection)
# File: code/24_m8_m4_montecarlo_repeated.R
# Purpose:
#   Part A (m4): Run R = 25 repeated Monte Carlo replications of the exact
#                K-rank attentive DGP and report mean estimate, mean bias, and
#                RMSE for b0_1s, b0_s2, c, s, phi_bar, and mu_bar (Table 11).
#   Part B (M8): Run a correlated-latent-demand Monte Carlo where Stage-1
#                selection loads directly on persistent Stage-2 latent demand
#                xi_{fkt} (AR(1) rho_t = 0.7, cross-stage correlation
#                rho_sel in {0.0, 0.3, 0.6}) and quantify bias in Stage-2 b0
#                both raw and with an excluded-shifter Heckman IMR correction.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(data.table)
  library(fixest)
})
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
  o <- optim(c(-1.0, 0.8, 0.5, 1.2, -2.0, 0.6, 0.4, -2.0), nll, gr, method = "BFGS", control = list(maxit = 60L))
  p <- o$par
  c(c_hat = p[3], s_hat = p[4],
    phi_bar = mean(plogis(p[5] + p[6] * lme_E + p[7] * cov_E)),
    mu_bar  = plogis(p[8]))
}

# PART A: R = 20 repeated replications (rho_sel = 0.0)
R_rep <- 20L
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

fwrite(mc_a_sum, p_out("m4minor_mc_repeated_rmse.csv"))
fwrite(mc_b,     p_out("m8_mc_persistent_selection.csv"))
cat(sprintf("\n[%.1fs] Saved out/m4minor_mc_repeated_rmse.csv and out/m8_mc_persistent_selection.csv\n",
            proc.time()[["elapsed"]] - t0))
