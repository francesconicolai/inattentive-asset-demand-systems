# ==============================================================================
# Attentive Asset Demand - Script 26c (Multi-Group Symmetry: G = 4, 5, 10)
# File: code/26c_symmetry_G5_G10_robustness.R
# Purpose:
#   Baseline G = 5 quintiles (standard asset-pricing split, 10 pairs) plus
#   robustness across G = 4 (quartiles, 6 pairs) and G = 10 (deciles, 45 pairs)
#   for Market Equity and IBES Analyst Coverage, plus Size x BM (2x2, G = 4).
#   Uses fast exact equation-by-equation 2SLS with fund-clustered influence
#   functions (identical to stacked feols, scaling cleanly to G = 10).
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(arrow); library(data.table); library(fixest)})
setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))[, .(f, q_idx, k, w_tot)]
s2_lag <- s2_all[, .(f, q_idx = q_idx + 1L, k, w_tot_l1 = w_tot)]
sq_ib  <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))[!is.na(q_idx), .(k, q_idx, numest)]

tr <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))[, .(f, q_idx, k, lipper, D, D_l1, ipw, lme, lbe, op, inv, dbe, beta, iv_lme_ky)]
te <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))[, .(f, q_idx, k, lipper, D, D_l1, ipw = 1.0, lme, lbe, op, inv, dbe, beta, iv_lme_ky)]
dt <- rbindlist(list(tr, te)); rm(tr, te); gc()

dt <- merge(dt, s2_all, by = c("f", "q_idx", "k"), all.x = TRUE)
dt <- merge(dt, s2_lag, by = c("f", "q_idx", "k"), all.x = TRUE)
dt[is.na(w_tot), w_tot := 0.0]; dt[is.na(w_tot_l1), w_tot_l1 := 0.0]
dt <- merge(dt, sq_ib, by = c("k", "q_idx"), all.x = TRUE)
dt[is.na(numest), numest := 0.0]
dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]

dt[, `:=`(
  D_entry   = as.integer(D == 1L & D_l1 == 0L),
  D_cont    = as.integer(D == 1L & D_l1 == 1L),
  w_cont    = fifelse(D == 1L & D_l1 == 1L, w_tot, 0.0),
  w_cont_l1 = fifelse(D == 1L & D_l1 == 1L, w_tot_l1, 0.0),
  bm        = lbe - lme
)]

make_qbin <- function(x, G) {
  rk <- frank(x, ties.method = "random") / length(x)
  pmin(as.integer(ceiling(rk * G)), G)
}

set.seed(20261203L)
dt[, g_me4    := make_qbin(lme, 4L),     by = .(lipper, q_idx)]
dt[, g_me5    := make_qbin(lme, 5L),     by = .(lipper, q_idx)]
dt[, g_me10   := make_qbin(lme, 10L),    by = .(lipper, q_idx)]
dt[, g_ibes4  := make_qbin(numest, 4L),  by = .(lipper, q_idx)]
dt[, g_ibes5  := make_qbin(numest, 5L),  by = .(lipper, q_idx)]
dt[, g_ibes10 := make_qbin(numest, 10L), by = .(lipper, q_idx)]
dt[, g_sb4    := as.integer(1L + 2L * (lme >= median(lme)) + (bm >= median(bm))), by = .(lipper, q_idx)]

# Fast exact multi-equation 2SLS + fund-clustered joint Wald & directional mean test
# Uses demean() from fixest so all G equations share identical FWL projection | f + q_idx!
run_fast_G <- function(sub_dt, g_col, G, label) {
  agg <- sub_dt[, .(
    N_held = sum(D * ipw), N_lag = sum(D_l1 * ipw),
    N_entry = sum(D_entry * ipw), N_cont = sum(D_cont * ipw),
    dW_cont = sum(w_cont - w_cont_l1), n_pool = sum(ipw),
    lme = weighted.mean(lme, ipw), iv = weighted.mean(iv_lme_ky, ipw),
    lbe = weighted.mean(lbe, ipw), op = weighted.mean(op, ipw), beta = weighted.mean(beta, ipw)
  ), by = .(f, q_idx, g = get(g_col))]

  pw <- dcast(agg, f + q_idx ~ g,
              value.var = c("N_held","N_lag","N_entry","N_cont","dW_cont","n_pool","lme","iv","lbe","op","beta"))
  min_pool <- if (G >= 10L) 2 else 5
  ok <- rep(TRUE, nrow(pw))
  for (gg in 1:G) ok <- ok & !is.na(pw[[paste0("n_pool_", gg)]]) & pw[[paste0("n_pool_", gg)]] >= min_pool
  pw <- pw[ok]
  # Remove fund singletons (needed for | f + q_idx)
  f_cnt <- pw[, .N, by = f][N >= 2L, f]
  pw <- pw[f %in% f_cnt]

  N <- nrow(pw)
  fe_mat <- pw[, .(f, q_idx)]
  # Build matrices of P (N x G), Z (N x G), X_shared (N x 3G: lbe, op, beta)
  P_mat <- as.matrix(pw[, paste0("lme_", 1:G), with = FALSE])
  Z_mat <- as.matrix(pw[, paste0("iv_",  1:G), with = FALSE])
  X_mat <- as.matrix(pw[, c(paste0("lbe_", 1:G), paste0("op_", 1:G), paste0("beta_", 1:G)), with = FALSE])

  # Demean P, Z, X by | f + q_idx once!
  all_rhs <- demean(cbind(P_mat, Z_mat, X_mat), f = fe_mat)
  Pd <- all_rhs[, 1:G, drop = FALSE]
  Zd <- all_rhs[, (G + 1):(2 * G), drop = FALSE]
  Xd <- all_rhs[, (2 * G + 1):ncol(all_rhs), drop = FALSE]

  # Quick first-stage min t-stat across groups
  Q_zx <- qr(cbind(Zd, Xd))
  P_hat_base <- qr.fitted(Q_zx, Pd)
  min_fs_t <- Inf
  for (gg in 1:G) {
    m_fs <- feols(as.formula(paste0("lme_", gg, " ~ ",
                  paste(c(paste0("iv_", 1:G), paste0("lbe_", 1:G), paste0("op_", 1:G), paste0("beta_", 1:G)), collapse = " + "),
                  " | f + q_idx")), data = pw, cluster = ~f, notes = FALSE)
    min_fs_t <- min(min_fs_t, abs(tstat(m_fs)[[paste0("iv_", gg)]]))
  }

  cat(sprintf("\n--- %s (G=%d, df=%d, FQs=%d, funds=%d, min FS t=%.1f) ---\n",
              label, G, G * (G - 1L) / 2L, N, uniqueN(pw$f), min_fs_t))

  f_ids <- pw$f
  u_f   <- unique(f_ids)
  n_f   <- length(u_f)
  f_idx <- match(f_ids, u_f)

  pairs <- list()
  for (g in 2:G) for (h in 1:(g - 1L)) pairs[[length(pairs) + 1L]] <- c(g, h)
  n_pairs <- length(pairs)

  specs <- list(
    list(name = "Ext_N_held",  y = "N_held",  ctrl = "N_lag"),
    list(name = "Ext_N_entry", y = "N_entry", ctrl = "N_lag"),
    list(name = "Int_dW_cont", y = "dW_cont", ctrl = "N_cont")
  )

  rbindlist(lapply(specs, function(sp) {
    Y_raw <- as.matrix(pw[, paste0(sp$y, "_", 1:G), with = FALSE])
    C_raw <- as.matrix(pw[, paste0(sp$ctrl, "_", 1:G), with = FALSE])
    YC_d  <- demean(cbind(Y_raw, C_raw), f = fe_mat)
    Yd    <- YC_d[, 1:G, drop = FALSE]
    Cd    <- YC_d[, (G + 1):(2 * G), drop = FALSE]

    # Estimate each equation e = 1..G by exact 2SLS, collecting beta_P (G x G) and
    # fund-clustered influence functions psi_f (n_f x G) for the G price slopes in eq e!
    B_mat <- matrix(0.0, G, G) # B_mat[e, h] = dY_e / dp_h
    Psi_list <- vector("list", G) # Psi_list[[e]] is n_f x G

    for (e in 1:G) {
      # Regressors: [Pd, Xd, Cd[, e]]; Instruments: [Zd, Xd, Cd[, e]]
      W_e <- cbind(Pd, Xd, Cd[, e])
      Z_e <- cbind(Zd, Xd, Cd[, e])
      # 2SLS: W_hat = Z_e (Z_e'Z_e)^-1 Z_e' W_e
      ZtZ_inv <- solve(crossprod(Z_e))
      ZtW     <- crossprod(Z_e, W_e)
      W_hat   <- Z_e %*% (ZtZ_inv %*% ZtW)
      M_inv   <- solve(crossprod(W_hat, W_e))
      beta_e  <- as.numeric(M_inv %*% crossprod(W_hat, Yd[, e]))
      u_e     <- Yd[, e] - as.numeric(W_e %*% beta_e)
      B_mat[e, ] <- beta_e[1:G]
      # Score per obs for first G params: (W_hat * u_e) %*% M_inv[, 1:G]' -> aggregate by fund!
      # Efficient: aggregate (W_hat * u_e) by fund first (n_f x K), then multiply by t(M_inv[1:G, ])!
      S_obs <- W_hat * u_e
      S_f   <- rowsum(S_obs, f_idx, reorder = FALSE)
      # Reorder to 1..n_f
      S_f   <- S_f[order(as.integer(rownames(S_f))), , drop = FALSE]
      Psi_list[[e]] <- S_f %*% t(M_inv[1:G, , drop = FALSE])
    }

    # Build vector of pairwise differences d_i = B[g, h] - B[h, g] and its n_f x n_pairs influence matrix!
    d_vec   <- numeric(n_pairs)
    Psi_d   <- matrix(0.0, n_f, n_pairs)
    for (i in seq_len(n_pairs)) {
      g <- pairs[[i]][1]; h <- pairs[[i]][2]
      d_vec[i]    <- B_mat[g, h] - B_mat[h, g]
      Psi_d[, i]  <- Psi_list[[g]][, h] - Psi_list[[h]][, g]
    }
    # Small-sample cluster adjustment n_f / (n_f - 1)
    V_d   <- (n_f / (n_f - 1.0)) * crossprod(Psi_d)
    W_st  <- as.numeric(t(d_vec) %*% solve(V_d) %*% d_vec)
    p_w   <- 1.0 - pchisq(W_st, df = n_pairs)
    md    <- mean(d_vec)
    se_md <- sqrt(sum(V_d)) / n_pairs
    t_md  <- md / se_md
    p_md  <- 2 * pnorm(-abs(t_md))

    cat(sprintf("  %-12s: chi2(%2d) = %6.2f (p = %.4f) | mean = %+7.4f (t = %+5.2f, p = %.4f) | neg = %2d/%2d\n",
                sp$name, n_pairs, W_st, p_w, md, t_md, p_md, sum(d_vec < 0), n_pairs))
    data.table(spec = label, G = G, df = n_pairs, margin = sp$name, n_fq = N, n_funds = n_f,
               min_fs_t = min_fs_t, chi2 = W_st, p_wald = p_w, mean_diff = md, se_mean = se_md,
               t_mean = t_md, p_mean = p_md, n_neg = sum(d_vec < 0), n_pairs = n_pairs)
  }))
}

res <- rbindlist(list(
  run_fast_G(dt, "g_me5",    5L,  "ME_Quintiles_G5"),
  run_fast_G(dt, "g_me4",    4L,  "ME_Quartiles_G4"),
  run_fast_G(dt, "g_me10",   10L, "ME_Deciles_G10"),
  run_fast_G(dt, "g_ibes5",  5L,  "IBES_Quintiles_G5"),
  run_fast_G(dt, "g_ibes4",  4L,  "IBES_Quartiles_G4"),
  run_fast_G(dt, "g_ibes10", 10L, "IBES_Deciles_G10"),
  run_fast_G(dt, "g_sb4",    4L,  "Size_x_BM_2x2_G4")
))
fwrite(res, p_out("m4_symmetry_G4_G5_G10.csv"))
cat(sprintf("\n[%.1fs] Saved out/m4_symmetry_G4_G5_G10.csv\n", proc.time()[["elapsed"]] - t0))
