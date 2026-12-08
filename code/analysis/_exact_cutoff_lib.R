# ==============================================================================
# Attentive Asset Demand - exact capacity-clearing cutoff library (MF Stage 1)
# File: code/analysis/_exact_cutoff_lib.R
# Used by: S47_exact_cutoff_mf.R, A_cutoff_checks.R (source after _common.R).
# Purpose: one implementation of the mutual-fund Stage-1 panel preparation and of
#   the exact fund-quarter cutoff gamma*_ft(theta) likelihood (M1_cap, M1_Rich_cap,
#   M4_cap), so every exhibit that quotes exact-cutoff numbers uses the same rows,
#   the same delta index and the same solver.
#   - C++ kernels (_exact_cutoff.cpp): per-fund-quarter safeguarded Newton solve
#     of F_ft(gamma) = K_ft, weighted log-likelihood with implicit-function-theorem
#     (IFT) gradient pieces, group sums, exact top-K simulation with common random
#     numbers. They replace the old sparse-matrix Newton (scripts 30/33/34) and the
#     12-iteration, 1e-6-tolerance rowsum solver of old script 31.
#   - Model parameterisations follow old script 33 exactly:
#       M1_cap  (2): c, s
#       M1_Rich_cap (9): c_E, s, b_d0, b_ds, b_lm, c_R_diff, d0_R_diff, ds_R_diff, lm_R_diff
#       M4_cap  (9): c, s, psi0, psi_d0, psi_ds, psi_lm, tau0, tau_dl, tau_ds
#     (old script 31 used an 8-parameter M1-Rich without the d0 x incumbent term;
#     the rebuilt pipeline keeps only the 9-parameter version of script 33).
# ==============================================================================
suppressMessages(library(Rcpp))
local({
  cache <- file.path(AAD_WORK, "rcpp_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  Rcpp::sourceCpp(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff.cpp"),
                  cacheDir = cache, env = .GlobalEnv)
})

EC_NAMES <- list(
  m1  = c("c_s2", "s_cost"),
  m1r = c("c_E", "s_cost", "b_d0", "b_ds", "b_lm", "c_R_diff", "d0_R_diff", "ds_R_diff", "lm_R_diff"),
  m4  = c("c_s2", "s_cost", "psi0", "psi_d0", "psi_ds", "psi_lm", "tau0", "tau_dl", "tau_ds"),
  # Trigger models (S73, 2026-12-05): waking mu driven by changes to the position,
  # t1 = |leave-own-fund-out FIT| (pct of ME), t2 = |abnormal return| / 10 (tens of
  # pct), B06; the level of delta enters only the keep decision (Heiss et al. 2021).
  m4t  = c("c_s2", "s_cost", "psi0", "psi_d0", "psi_ds", "psi_lm", "tau0", "tau_fit", "tau_ar", "tau_ds"),
  m4tx = c("c_s2", "s_cost", "psi0", "psi_d0", "psi_ds", "psi_lm", "tau0", "tau_fit", "tau_ar", "tau_ds", "tau_dl"),
  m4tq = c("c_s2", "s_cost", "psi0", "psi_d0", "psi_ds", "psi_lm", "tau0", "tau_fit", "tau_ar", "tau_ds",
           "kq_fit", "kq_ar"))
EC_TRIG_MODES <- c("m4t", "m4tx", "m4tq")
# Forced active choice (S74): M4 with mu = 1 for every incumbent (manager change);
# 6 parameters, incumbents contribute keep / exit with P = qR.
EC_NAMES$m4mu1 <- c("c_s2", "s_cost", "psi0", "psi_d0", "psi_ds", "psi_lm")
# Order of the 11 linear-cutoff M4 parameters (old res_approach_B$fit_m4$par, new T07)
LIN_M4_NAMES <- c("g0", "g_slot", "c_s2", "s_cost", "psi0", "psi_Dfk0", "psi_style_dist",
                  "psi_lme", "tau0", "tau_delta", "tau_style_dist")
EC_SOLVE_TOL <- 1e-10
EC_USE_TRADES <- TRUE   # M4 incumbents: waking state revealed by re-trading (B04)

# ---- Stage-2 index ingredients (old 02/30/31/33 recipe) --------------------------
# b_s2 : 2SLS of y_ky on lme (instrument iv_lme_ky) + lbe op inv dbe beta with
#        fund-quarter fixed effects, training non-event positive holdings.
# bf_tr: IPW-weighted first stage lme ~ iv_lme_ky + characteristics on the
#        Stage-1 training panel (fitted lme enters the delta index).
ec_stage2_coefs <- function(s1_tr) {
  s2 <- rd(IN$mf_stage2, c("f", "q_idx", "is_train", "excl_event", "y_ky", "lme", "lbe",
                           "op", "inv", "dbe", "beta", "iv_lme_ky"))
  s2 <- s2[is_train == 1L & excl_event == 0L]
  b_s2 <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | f^q_idx | lme ~ iv_lme_ky,
                     data = s2, notes = FALSE))
  rm(s2); gc(FALSE)
  bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr,
                      weights = ~ipw, notes = FALSE))
  list(b_s2 = b_s2, bf_tr = bf_tr)
}

# ---- Panel preparation (port of prep_mf in old 33 / prep_panel in old 31) -------
# filter = "nh" : keep fund-quarters with weighted menu size N_univ > nh_l1 + 10
#                 (old 31/33/34; the exact-cutoff estimation rows)
# filter = "K10": keep fund-quarters with K_filt >= 10 and N_univ > K_filt + 10
#                 (old 30 / 30b open-slot validation rows)
# The delta index and lme_z are demeaned by quarter BEFORE the fund-quarter filter,
# as in the old scripts. Returns a new data.table sorted by f, q_idx, k.
EC_RAW_COLS <- c("f", "q_idx", "lipper", "nh_l1", "k", "D", "D_l1", "D_fk0",
                 "lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky")
ec_prep_mf <- function(dt, b_s2, bf_tr, is_test, filter = c("nh", "K10")) {
  filter <- match.arg(filter)
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) &
             !is.na(beta) & !is.na(iv_lme_ky)]
  if (is_test || !"ipw" %in% names(dt)) dt[, ipw := 1.0]
  dt[, del := b_s2[["fit_lme"]] * (bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta) +
             b_s2[["lbe"]] * lbe + b_s2[["op"]] * op + b_s2[["inv"]] * inv +
             b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, del := del - weighted.mean(del, ipw), by = q_idx]
  dt[, lme_z := lme - weighted.mean(lme, ipw), by = q_idx]
  fs <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op),
                         bar_beta = mean(beta), K_filt = sum(ipw)), by = .(f, q_idx)]
  us <- dt[, .(N_univ = sum(ipw), nh_l1_fq = nh_l1[1L]), by = .(f, q_idx)]
  fs <- fs[us, on = .(f, q_idx), nomatch = NULL]
  fs <- if (filter == "nh") fs[N_univ > nh_l1_fq + 10] else fs[K_filt >= 10 & N_univ > K_filt + 10]
  fs[, nh_l1_fq := NULL]
  dt <- dt[fs, on = .(f, q_idx), nomatch = NULL]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, sl := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt[, c("bar_lme", "bar_lbe", "bar_op", "bar_beta") := NULL]
  setorder(dt, f, q_idx, k)
  dt[]
}

# Attach the B04 relative share change of continuing positions (rel) to a raw panel.
ec_add_rel <- function(dt) {
  con <- db_connect_mem(); on.exit(dbDisconnect(con, shutdown = TRUE))
  duckdb::duckdb_register(con, "keys_", unique(dt[D_l1 == 1L & D == 1L, .(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]))
  r <- setDT(DBI::dbGetQuery(con, sprintf("SELECT p.f, p.q_idx, p.k, p.rel FROM read_parquet('%s') p
    JOIN keys_ USING (f, q_idx, k)", IN$mf_pos_trades)))
  r[, `:=`(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]
  dt[, `:=`(f_ = as.numeric(f), q_ = as.integer(q_idx), k_ = as.numeric(k))]
  dt[r, rel := i.rel, on = .(f_ = f, q_ = q_idx, k_ = k)]
  dt[, c("f_", "q_", "k_") := NULL]
  cat(sprintf("ec_add_rel: share changes found for %.1f%% of continuing positions
",
              100 * dt[D_l1 == 1L & D == 1L, mean(!is.na(rel))]))
  dt[]
}

# Attach B06 waking triggers to the incumbent rows of a raw or prepared panel:
# t1 = |fit_loo| (pct of ME), t2 = |abret| / 10. Missing triggers are set to 0
# (share reported). Unheld rows get 0 (triggers enter only mu of incumbents).
ec_add_triggers <- function(dt) {
  con <- db_connect_mem(); on.exit(dbDisconnect(con, shutdown = TRUE))
  duckdb::duckdb_register(con, "keys_", unique(dt[D_l1 == 1L, .(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]))
  r <- setDT(DBI::dbGetQuery(con, sprintf("SELECT p.f, p.q_idx, p.k, p.fit_loo, p.abret FROM read_parquet('%s') p
    JOIN keys_ USING (f, q_idx, k)", IN$mf_pos_triggers)))
  r[, `:=`(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]
  dt[, `:=`(f_ = as.numeric(f), q_ = as.integer(q_idx), k_ = as.numeric(k))]
  dt[, `:=`(t1 = 0.0, t2 = 0.0)]
  dt[, s2 := 0.0]
  dt[r, `:=`(t1 = abs(i.fit_loo), t2 = abs(i.abret) / 10, s2 = sign(i.abret)), on = .(f_ = f, q_ = q_idx, k_ = k)]
  dt[, c("f_", "q_", "k_") := NULL]
  dt[is.na(t1), t1 := 0.0]; dt[is.na(t2), t2 := 0.0]; dt[is.na(s2), s2 := 0.0]
  cat(sprintf("ec_add_triggers: %d of %d incumbent rows matched (%.2f%%)
", nrow(r), dt[D_l1 == 1L, .N],
              100 * nrow(r) / max(1, dt[D_l1 == 1L, .N])))
  dt[]
}

# ---- Pack a prepared panel into flat vectors ---------------------------------------
ec_pack <- function(dt, grad = TRUE) {
  stopifnot(!is.unsorted(dt$f))
  fq <- rleidv(dt, c("f", "q_idx"))
  n_fq <- fq[length(fq)]
  cnt <- tabulate(fq, n_fq)
  start <- as.integer(c(0L, cumsum(cnt)))
  first <- start[-length(start)] + 1L
  u_f <- unique(dt$f)
  P <- list(N = nrow(dt), n_fq = n_fq, start = start, fq = fq,
            w = as.numeric(dt$ipw), D = as.numeric(dt$D), isR = as.integer(dt$D_l1),
            dl = dt$del, d0 = as.numeric(dt$D_fk0), ds = dt$style_dist, lm = dt$lme_z,
            sl0 = dt$sl[first], f_fq = dt$f[first], q_fq = dt$q_idx[first],
            f_id = match(dt$f, u_f), n_f = length(u_f), u_f = u_f)
  P$iE <- which(P$isR == 0L); P$iR <- which(P$isR == 1L)
  # revealed waking state of incumbents (B04 share changes; see _exact_cutoff.cpp)
  P$caseR <- integer(P$N)
  if ("rel" %in% names(dt)) {
    P$caseR[P$isR == 1L & P$D == 0] <- 1L
    kt <- P$isR == 1L & P$D == 1 & !is.na(dt$rel)
    P$caseR[kt] <- ifelse(abs(dt$rel[kt]) >= TRADE_TOL, 2L, 3L)
  }
  if (all(c("t1", "t2") %in% names(dt))) { P$t1 <- dt$t1; P$t2 <- dt$t2 }
  P$ones <- rep(1.0, P$N)
  P$W_tot <- sum(P$w)
  P$f_id_fq <- match(P$f_fq, u_f)
  if (grad) {
    P$f_id_E <- P$f_id[P$iE]; P$f_id_R <- P$f_id[P$iR]
    P$d0_E <- P$d0[P$iE]; P$ds_E <- P$ds[P$iE]; P$lm_E <- P$lm[P$iE]
    P$dl_R <- P$dl[P$iR]; P$d0_R <- P$d0[P$iR]; P$ds_R <- P$ds[P$iR]; P$lm_R <- P$lm[P$iR]
    if (!is.null(P$t1)) { P$t1_R <- P$t1[P$iR]; P$t2_R <- P$t2[P$iR] }
  }
  P
}

# ---- Score index u and attention probability a for each model ----------------------
ec_model <- function(mode, par, P, psi0_fix = NULL) {
  if (!is.null(psi0_fix)) par <- c(par[1:2], psi0_fix, par[3:8])
  if (mode == "m1") return(list(u = par[1] * P$dl + par[2] * P$isR, a = P$ones))
  if (mode == "m1r") {
    u <- par[1] * P$dl + par[3] * P$d0 + par[4] * P$ds + par[5] * P$lm +
      P$isR * (par[2] + par[6] * P$dl + par[7] * P$d0 + par[8] * P$ds + par[9] * P$lm)
    return(list(u = u, a = P$ones))
  }
  u <- par[1] * P$dl + par[2] * P$isR
  if (mode == "m4mu1") {
    a <- plogis(par[3] + par[4] * P$d0 + par[5] * P$ds + par[6] * P$lm)
    a[P$iR] <- 1.0
    return(list(u = u, a = a))
  }
  if (mode %in% EC_TRIG_MODES) {
    iR <- P$iR
    eta <- par[3] + par[4] * P$d0 + par[5] * P$ds + par[6] * P$lm
    eta[iR] <- par[7] + par[8] * P$t1[iR] + par[9] * P$t2[iR] + par[10] * P$ds[iR]
    if (mode == "m4tx") eta[iR] <- eta[iR] + par[11] * P$dl[iR]
    if (mode == "m4tq") u[iR] <- u[iR] + par[11] * P$t1[iR] + par[12] * P$t2[iR]
    return(list(u = u, a = plogis(eta)))
  }
  eta <- par[3] + par[4] * P$d0 + par[5] * P$ds + par[6] * P$lm
  eta[P$iR] <- par[7] + par[8] * P$dl[P$iR] + par[9] * P$ds[P$iR]
  list(u = u, a = plogis(eta))
}

# Gradient components of the LOG-likelihood (sum) or per-fund scores (by_fund)
ec_gcomp <- function(mode, gu, ga, P, fixed = FALSE, by_fund = FALSE) {
  S <- function(x, sub) {
    if (!by_fund) return(sum(x))
    gsum(x, switch(sub, all = P$f_id, E = P$f_id_E, R = P$f_id_R), P$n_f)
  }
  guR <- gu[P$iR]
  out <- if (mode == "m1") {
    list(S(gu * P$dl, "all"), S(guR, "R"))
  } else if (mode == "m1r") {
    list(S(gu * P$dl, "all"), S(guR, "R"), S(gu * P$d0, "all"), S(gu * P$ds, "all"),
         S(gu * P$lm, "all"), S(guR * P$dl_R, "R"), S(guR * P$d0_R, "R"),
         S(guR * P$ds_R, "R"), S(guR * P$lm_R, "R"))
  } else if (mode == "m4mu1") {
    gaE <- ga[P$iE]
    list(S(gu * P$dl, "all"), S(guR, "R"), S(gaE, "E"), S(gaE * P$d0_E, "E"),
         S(gaE * P$ds_E, "E"), S(gaE * P$lm_E, "E"))
  } else if (mode %in% EC_TRIG_MODES) {
    gaE <- ga[P$iE]; gaR <- ga[P$iR]
    o <- list(S(gu * P$dl, "all"), S(guR, "R"), S(gaE, "E"), S(gaE * P$d0_E, "E"),
              S(gaE * P$ds_E, "E"), S(gaE * P$lm_E, "E"), S(gaR, "R"),
              S(gaR * P$t1_R, "R"), S(gaR * P$t2_R, "R"), S(gaR * P$ds_R, "R"))
    if (mode == "m4tx") o <- c(o, list(S(gaR * P$dl_R, "R")))
    if (mode == "m4tq") o <- c(o, list(S(guR * P$t1_R, "R"), S(guR * P$t2_R, "R")))
    o
  } else {
    gaE <- ga[P$iE]; gaR <- ga[P$iR]
    o <- list(S(gu * P$dl, "all"), S(guR, "R"), S(gaE, "E"), S(gaE * P$d0_E, "E"),
              S(gaE * P$ds_E, "E"), S(gaE * P$lm_E, "E"), S(gaR, "R"),
              S(gaR * P$dl_R, "R"), S(gaR * P$ds_R, "R"))
    if (fixed) o[-3L] else o
  }
  if (by_fund) do.call(cbind, out) else unlist(out)
}

# ---- Objective (mean weighted NLL) with exact IFT gradient, warm-started cutoffs ---
ec_objective <- function(mode, P, psi0_fix = NULL) {
  env <- new.env(parent = emptyenv())
  env$g <- P$sl0; env$par <- NULL; env$res <- NULL; env$n_eval <- 0L
  eval_at <- function(par) {
    if (!is.null(env$par) && identical(par, env$par)) return(env$res)
    m <- ec_model(mode, par, P, psi0_fix)
    sv <- ec_solve(P$start, P$w, P$isR, m$u, m$a, env$g, EC_SOLVE_TOL, 200L)
    lk <- ec_lik(P$start, P$w, P$D, P$isR, m$u, m$a, sv$g, TRUE, FALSE,
                 if (mode %in% c("m4", EC_TRIG_MODES) && EC_USE_TRADES) P$caseR else integer(0))
    env$g <- sv$g; env$par <- par; env$n_eval <- env$n_eval + 1L
    env$res <- list(nll = lk$nll / P$W_tot,
                    gr = -ec_gcomp(mode, lk$gu, lk$ga, P, !is.null(psi0_fix)) / P$W_tot,
                    gu = lk$gu, ga = lk$ga, g = sv$g, resid = max(abs(sv$resid)))
    env$res
  }
  list(fn = function(p) eval_at(p)$nll, gr = function(p) eval_at(p)$gr,
       eval_at = eval_at, env = env, mode = mode, fixed = !is.null(psi0_fix))
}

# Analytical vs central finite-difference gradient at a point
ec_grad_check <- function(obj, par, eps = 1e-6) {
  ga <- obj$gr(par)
  gn <- vapply(seq_along(par), function(j) {
    pp <- par; pm <- par; pp[j] <- pp[j] + eps; pm[j] <- pm[j] - eps
    (obj$fn(pp) - obj$fn(pm)) / (2 * eps)
  }, 0.0)
  max(abs(ga - gn))
}

# nlminb with convergence enforcement. One restart from the end point if the first
# run does not report convergence code 0; then stop() (must_converge) or flag.
ec_fit <- function(obj, start, label, lower = -Inf, iter_max = 1000L, must_converge = TRUE) {
  ctl <- list(iter.max = iter_max, eval.max = 3L * iter_max, rel.tol = 1e-10, x.tol = 1e-10)
  t0 <- proc.time()[["elapsed"]]
  fit <- nlminb(start, obj$fn, obj$gr, lower = lower, control = ctl)
  n_restart <- 0L
  if (fit$convergence != 0L) {
    n_restart <- 1L
    cat(sprintf("  [%s] first run: conv=%d (%s); restarting from end point\n",
                label, fit$convergence, fit$message))
    fit <- nlminb(fit$par, obj$fn, obj$gr, lower = lower, control = ctl)
  }
  r <- obj$eval_at(fit$par)
  fit$n_restart <- n_restart
  fit$max_abs_grad <- max(abs(r$gr))
  fit$max_cap_resid <- r$resid
  fit$seconds <- proc.time()[["elapsed"]] - t0
  cat(sprintf("  [%s] conv=%d (%s) it=%d nll=%.8f max|grad|=%.2e cap_resid=%.1e (%.1f min)\n",
              label, fit$convergence, fit$message, fit$iterations, fit$objective,
              fit$max_abs_grad, fit$max_cap_resid, fit$seconds / 60))
  if (fit$convergence != 0L) {
    msg <- sprintf("NOT CONVERGED: %s (code %d, %s)", label, fit$convergence, fit$message)
    if (must_converge) stop(msg) else warning(msg, immediate. = TRUE)
  }
  fit
}

# Fund-clustered sandwich SEs: numerical Hessian of the analytical gradient,
# meat from per-fund IFT scores (old 33 cluster_se recipe, small-sample n/(n-1)).
ec_cluster_vcov <- function(obj, par, P) {
  r <- obj$eval_at(par)
  S_f <- ec_gcomp(obj$mode, r$gu, r$ga, P, obj$fixed, by_fund = TRUE)
  n_c <- nrow(S_f)
  B <- (n_c / (n_c - 1.0)) * crossprod(S_f)
  kp <- length(par); H <- matrix(0.0, kp, kp)
  for (j in seq_len(kp)) {
    eps <- 1e-5 * max(1.0, abs(par[j]))
    pp <- par; pm <- par; pp[j] <- pp[j] + eps; pm[j] <- pm[j] - eps
    H[, j] <- (obj$gr(pp) - obj$gr(pm)) / (2 * eps) * P$W_tot
  }
  invisible(obj$eval_at(par))
  H <- 0.5 * (H + t(H))
  H_inv <- tryCatch(solve(H), error = function(e) MASS::ginv(H))
  V <- H_inv %*% B %*% H_inv
  list(V = V, se = sqrt(pmax(diag(V), 0.0)), H_eig_min = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
}

# ---- Out-of-sample evaluation on a packed panel -----------------------------------
# Returns the old ev_* element names (ll_all, ll_E, ll_R, mean_phi, mean_qE, mean_mu,
# mean_qR, cap_err, ll_fq) plus pred_buy / pred_exit per fund-quarter; the row-level
# pE / pR vectors of the old rds are not stored (tens of millions of rows); set
# keep_p = TRUE to return p (row order of P).
ec_eval <- function(mode, par, P, psi0_fix = NULL, keep_p = FALSE) {
  m <- ec_model(mode, par, P, psi0_fix)
  sv <- ec_solve(P$start, P$w, P$isR, m$u, m$a, P$sl0, EC_SOLVE_TOL, 200L)
  lk <- ec_lik(P$start, P$w, P$D, P$isR, m$u, m$a, sv$g, FALSE, TRUE, integer(0))   # marginal P(D)
  p <- lk$p; q <- lk$q; iE <- P$iE; iR <- P$iR
  ll <- -(P$D * log(p) + (1.0 - P$D) * log(1.0 - p))
  wE <- P$w[iE]; wR <- P$w[iR]
  out <- list(
    ll_all = lk$nll / P$W_tot,
    ll_E = sum(wE * ll[iE]) / sum(wE), ll_R = sum(wR * ll[iR]) / sum(wR),
    mean_phi = sum(wE * m$a[iE]) / sum(wE), mean_qE = sum(wE * q[iE]) / sum(wE),
    mean_mu = sum(wR * m$a[iR]) / sum(wR), mean_qR = sum(wR * q[iR]) / sum(wR),
    cap_err = max(abs(lk$cap)), ll_fq = lk$ll_fq,
    pred_buy = sum(wE * p[iE]) / P$n_fq, pred_exit = sum(wR * (1.0 - p[iR])) / P$n_fq,
    n_rows = P$N, n_fq = P$n_fq, n_funds = P$n_f, W_tot = P$W_tot)
  if (keep_p) out$p <- p
  out
}

# Fund-clustered out-of-sample comparison: positive gain/t = model b beats model a.
# gain = total log-likelihood points (sum over rows of ll_a - ll_b).
ec_vuong <- function(ll_fq_a, ll_fq_b, P) {
  d <- gsum(ll_fq_a - ll_fq_b, P$f_id_fq, P$n_f)
  list(gain = sum(d), t = mean(d) / (sd(d) / sqrt(length(d))), n_funds = length(d))
}

# ---- Linear-cutoff M4 (11 parameters, old 02/31 form) on a packed panel -------------
# sl: slot logit per row (stored nh_l1 version = P$sl0[P$fq]; K_filt version supplied)
ec_lin_m4_probs <- function(par, P, sl) {
  iE <- P$iE; iR <- P$iR
  phi <- plogis(par[5] + par[6] * P$d0[iE] + par[7] * P$ds[iE] + par[8] * P$lm[iE])
  qE  <- plogis(par[1] + par[2] * sl[iE] + par[3] * P$dl[iE])
  mu  <- plogis(par[9] + par[10] * P$dl[iR] + par[11] * P$ds[iR])
  qR  <- plogis(par[1] + par[2] * sl[iR] + par[3] * P$dl[iR] + par[4])
  list(phi = phi, qE = qE, mu = mu, qR = qR,
       pE = pmin(pmax(phi * qE, 1e-12), 1 - 1e-12),
       pR = pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12))
}
ec_lin_m4_eval <- function(par, P, sl) {
  pr <- ec_lin_m4_probs(par, P, sl); iE <- P$iE; iR <- P$iR
  ll <- numeric(P$N)
  ll[iE] <- -(P$D[iE] * log(pr$pE) + (1 - P$D[iE]) * log(1 - pr$pE))
  ll[iR] <- -(P$D[iR] * log(pr$pR) + (1 - P$D[iR]) * log(1 - pr$pR))
  wl <- P$w * ll
  list(ll_all = sum(wl) / P$W_tot, ll_fq = gsum(wl, P$fq, P$n_fq),
       pred_buy = sum(P$w[iE] * pr$pE) / P$n_fq, pred_exit = sum(P$w[iR] * (1 - pr$pR)) / P$n_fq,
       mean_phi = sum(P$w[iE] * pr$phi) / sum(P$w[iE]), mean_mu = sum(P$w[iR] * pr$mu) / sum(P$w[iR]))
}
# Mean weighted NLL and analytical gradient (old 31 fg_lin_kf)
ec_lin_m4_fg <- function(par, P, sl) {
  pr <- ec_lin_m4_probs(par, P, sl); iE <- P$iE; iR <- P$iR
  wE <- P$w[iE]; wR <- P$w[iR]; DE <- P$D[iE]; DR <- P$D[iR]
  nll <- -(sum(wE * (DE * log(pr$pE) + (1 - DE) * log(1 - pr$pE))) +
           sum(wR * (DR * log(pr$pR) + (1 - DR) * log(1 - pr$pR)))) / P$W_tot
  dlE <- wE * (DE - pr$pE) / (pr$pE * (1 - pr$pE))
  dlR <- wR * (DR - pr$pR) / (pr$pR * (1 - pr$pR))
  dvE <- dlE * pr$phi * pr$qE * (1 - pr$qE)
  dvR <- dlR * pr$mu * pr$qR * (1 - pr$qR)
  dpE <- dlE * pr$qE * pr$phi * (1 - pr$phi)
  dmR <- dlR * (pr$qR - 1) * pr$mu * (1 - pr$mu)
  cR <- if (EC_USE_TRADES) P$caseR[iR] else integer(length(iR))
  if (any(cR > 0L)) {   # revealed waking state (same likelihood as the exact kernel)
    llR <- ifelse(cR == 1L, log(pr$mu) + log1p(-pr$qR), ifelse(cR == 2L, log(pr$mu) + log(pr$qR),
           ifelse(cR == 3L, log1p(-pr$mu), DR * log(pr$pR) + (1 - DR) * log(1 - pr$pR))))
    nll <- -(sum(wE * (DE * log(pr$pE) + (1 - DE) * log(1 - pr$pE))) + sum(wR * llR)) / P$W_tot
    dvR <- ifelse(cR == 1L, -wR * pr$qR, ifelse(cR == 2L, wR * (1 - pr$qR), ifelse(cR == 3L, 0, dvR)))
    dmR <- ifelse(cR == 1L | cR == 2L, wR * (1 - pr$mu), ifelse(cR == 3L, -wR * pr$mu, dmR))
  }
  gr <- -c(sum(dvE) + sum(dvR), sum(dvE * sl[iE]) + sum(dvR * sl[iR]),
           sum(dvE * P$dl[iE]) + sum(dvR * P$dl[iR]), sum(dvR),
           sum(dpE), sum(dpE * P$d0[iE]), sum(dpE * P$ds[iE]), sum(dpE * P$lm[iE]),
           sum(dmR), sum(dmR * P$dl[iR]), sum(dmR * P$ds[iR])) / P$W_tot
  list(nll = nll, gr = gr)
}

# ---- save_numbers helper: every cell of a table vs the frozen old table ------------
# Rows matched on id column(s); numeric columns only.
tab_numbers <- function(new, old, id, prefix, note = "") {
  new <- as.data.table(new); old <- if (is.null(old)) NULL else as.data.table(old)
  num_cols <- setdiff(names(new)[vapply(new, is.numeric, TRUE)], id)
  key_of <- function(d) do.call(paste, c(lapply(id, function(x) as.character(d[[x]])), sep = "|"))
  kn <- key_of(new); ko <- if (!is.null(old)) key_of(old) else character(0)
  rbindlist(lapply(seq_len(nrow(new)), function(i) {
    j <- match(kn[i], ko)
    rbindlist(lapply(num_cols, function(cc) data.table(
      key_ = sprintf("%s.%s.%s", prefix, kn[i], cc), value = as.numeric(new[[cc]][i]),
      old_value = if (!is.na(j) && cc %in% names(old)) suppressWarnings(as.numeric(old[[cc]][j])) else NA_real_,
      note = note)))
  }))
}
