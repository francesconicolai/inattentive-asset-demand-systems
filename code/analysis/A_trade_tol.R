# ==============================================================================
# Attentive Asset Demand - robustness check A_trade_tol (not a paper exhibit yet)
# File: code/analysis/A_trade_tol.R
# Purpose: sensitivity of the revealed-waking M4 (exact capacity-clearing cutoff,
#   mutual funds, training 2006-2016) to the re-trading tolerance that marks a
#   continuing position as re-examined: |rel| >= tol, rel = share change net of
#   the fund-quarter median share change (B04). Baseline tol = TRADE_TOL (0.02).
#   For each tol: M4_cap fit from the S47 estimate, training shares of
#   exit / re-traded / untouched, mean mu and phi, and the 2017-2023 holdout
#   log-loss (marginal hold/exit, comparable across tol).
# Inputs: IN$mf_train, IN$mf_test, p_res("S47_exact_cutoff_mf.rds") (start values,
#   Stage-2 coefficients).
# Outputs: p_res("A_trade_tol.rds"), out/exhibits/A_trade_tol.csv
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "A_trade_tol"
tic()
TOLS <- c(0.005, 0.01, 0.02, 0.05, 0.10)
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
b_s2 <- s47$b_s2; bf_tr <- s47$bf_tr
start0 <- unname(s47$f_m4$par)

s1_tr <- ec_add_rel(rd(IN$mf_train, c(EC_RAW_COLS, "ipw")))
tr_dt <- ec_prep_mf(s1_tr, b_s2, bf_tr, is_test = FALSE, filter = "nh"); rm(s1_tr); gc(FALSE)
te_dt <- ec_prep_mf(rd(IN$mf_test, EC_RAW_COLS), b_s2, bf_tr, is_test = TRUE, filter = "nh"); gc(FALSE)
P_te <- ec_pack(te_dt, grad = FALSE); rm(te_dt); gc(FALSE)
toc("panels prepared")

TOL_BASE <- TRADE_TOL
rows <- list(); fits <- list()
for (tol in TOLS) {
  TRADE_TOL <<- tol
  P_tr <- ec_pack(tr_dt, grad = TRUE)
  wR <- P_tr$w[P_tr$iR]; cR <- P_tr$caseR[P_tr$iR]
  sh <- vapply(1:3, function(j) sum(wR[cR == j]) / sum(wR), 0.0)
  obj <- ec_objective("m4", P_tr)
  f <- ec_fit(obj, start0, sprintf("M4_cap tol=%.3f", tol), must_converge = FALSE)
  names(f$par) <- EC_NAMES$m4
  se <- setNames(tryCatch(ec_cluster_vcov(obj, unname(f$par), P_tr)$se, error = function(e) rep(NA_real_, 9L)), EC_NAMES$m4)
  ev_tr <- ec_eval("m4", unname(f$par), P_tr)
  ev_te <- ec_eval("m4", unname(f$par), P_te)
  fits[[sprintf("%.3f", tol)]] <- list(fit = f, se = se, ev_tr = ev_tr[setdiff(names(ev_tr), "ll_fq")],
                                       ev_te = ev_te[setdiff(names(ev_te), "ll_fq")])
  rows[[length(rows) + 1L]] <- data.table(
    tol = tol, baseline = tol == TOL_BASE, conv = f$convergence,
    share_exit = sh[1], share_retraded = sh[2], share_untouched = sh[3],
    c = f$par[["c_s2"]], se_c = se[["c_s2"]], s = f$par[["s_cost"]], se_s = se[["s_cost"]],
    mean_mu = ev_tr$mean_mu, mean_qR = ev_tr$mean_qR, mean_phi = ev_tr$mean_phi, mean_qE = ev_tr$mean_qE,
    ll_hold_all = ev_te$ll_all, ll_hold_E = ev_te$ll_E, ll_hold_R = ev_te$ll_R)
  print(rows[[length(rows)]])
  rm(P_tr, obj); gc(FALSE)
  toc(sprintf("tol %.3f", tol))
}
TRADE_TOL <<- TOL_BASE
tab <- rbindlist(rows)
print(tab, digits = 4)
saveRDS(list(table = tab, fits = fits, start = start0), p_res(sprintf("%s.rds", EX)))
fwrite(tab, p_exh(sprintf("%s.csv", EX)))
toc("done")
