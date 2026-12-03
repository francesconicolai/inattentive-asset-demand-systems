# ==============================================================================
# Attentive Asset Demand - Script 24b (M8: Realistic Stage-1 Selection Bias Grid)
# File: code/24b_m8_mc_check.R
# Purpose:
#   Quantify downward selection bias in Stage-2 b0 when Stage-1 selection loads
#   on BOTH realistic market-cap visibility (alpha_lme = 0.80, matching Table 5)
#   AND Stage-2 latent demand xi (rho_sel in {0.0, 0.25, 0.50, 1.0}), across
#   R = 20 Monte Carlo replications per cell (b0_true = 0.25).
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(data.table); library(fixest)})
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
fwrite(grid, p_out("m8_mc_selection_bias_grid.csv"))
