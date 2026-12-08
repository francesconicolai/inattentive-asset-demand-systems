# ==============================================================================
# Attentive Asset Demand - exhibit A_cutoff_checks: appendix cutoff validation
# File: code/analysis/A_cutoff_checks.R
# Paper: Appendix sec:mc, first validation paragraph (paper line ~914): scalar
#   cutoff gamma*_ft vs exact top-K ranking on actual 2017-2023 CRSP holdout
#   portfolios, at the linear-cutoff M4 parameters and at the solved (exact-cutoff)
#   M4 parameters; holding-input audit; linear vs solved M4 holdout comparison
#   including the Vuong gains +774.0 (vs linear M4 on stored holdings) and +189.8
#   (vs linear M4 refitted on filtered holdings). Not a numbered table.
# Ports: 30_cutoff_open_slots_validation.R, 30b_cutoff_validation_at_solved_params.R,
#   31_solved_cutoff_estimation.R (audit, linear M4 refit and comparisons; the
#   solved M1 / M1-Rich / M4 / M4 c >= 0 fits themselves now come from S47).
# Inputs: IN$mf_train, IN$mf_test (via the shared preparation in
#   _exact_cutoff_lib.R); p_res("T07_oos_hybrid.rds") (linear-cutoff M4
#   fit_m4$par, 11 parameters); p_res("S47_exact_cutoff_mf.rds") (the ONE
#   exact-cutoff MF fit, its b_s2 / bf_tr delta index and holdout evaluations).
# Outputs:
#   p_res("A_cutoff_checks.rds"): list(
#     out_tab, fit_lin_kf, fit_s_m1, fit_s_m1r, fit_s_m4, fit_s_m4_c0, se_m4,
#     vuong = list(m4_vs_m1, m4_vs_m1r, m4_vs_lin, m4_vs_linkf, m4_vs_c0),
#     nh_audit,                                  # old res_31 element names
#     open_slots_lin    = list(final_tab, dist_tab, fq_res, par),
#     open_slots_solved = list(final_tab, dist_tab, fq_res, par), r_draws, seed)
#   out/exhibits/A_cutoff_checks.csv (linear vs solved holdout table),
#   A_cutoff_open_slots_lin.csv, A_cutoff_open_slots_solved.csv,
#   A_cutoff_checks_numbers.csv.
# Changes vs the old scripts:
#   - All eligible funds (B01 full universe).
#   - Open-slot validation: the old scripts drew 60 fund-quarters per open-slot
#     bin (240 in total) with sample(); now EVERY eligible holdout fund-quarter is
#     simulated (400 common-random-number draws each). The exact top-K simulation
#     runs in C++ (ec_topk_sim) and the scalar cutoff is solved for all
#     fund-quarters at once (ec_solve) instead of uniroot per fund-quarter.
#     Logistic shocks are drawn only for woken incumbents and screened outsiders
#     (the only rows that enter the ranking), so draws differ from the old R loop
#     but have the same distribution. Processing is by quarter to bound memory.
#   - Solved-cutoff M1 / M1-Rich / M4 / M4 c >= 0 are no longer re-estimated here
#     (old 31 re-fitted them with a loose 12-iteration, 1e-6 solver, giving a
#     second exact-cutoff fit that differed from old 33). They are read from S47.
#     M1-Rich is therefore the 9-parameter model (old 31 used 8 parameters).
#   - The Vuong gains vs linear M4 (+774.0 / +189.8), previously only in
#     res_31_solved_cutoff.rds, are saved in the numbers file and the rds.
#   - Linear M4 refit on K_filt: nlminb iter.max 1000, rel.tol 1e-10, stop() if
#     not converged (old: iter.max 200, rel.tol 1e-8, convergence not checked).
#   - Seeds from SEED_AAD (old: 20261204). No bootstrap in this exhibit.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "A_cutoff_checks"
R_DRAWS <- 400L
tic()

# ---- 1. Inputs ------------------------------------------------------------------
t07 <- readRDS(p_res("T07_oos_hybrid.rds"))
# rounded to 6 decimals: T07 parameters carry about 1e-9 noise from the parallel DuckDB
# build, which can swap boundary ranks in the exact top-K simulation below
p_lin <- round(unname(t07$fit_m4$par), 6)
if (length(p_lin) != 11L) stop("T07 fit_m4$par must have 11 elements (linear-cutoff M4)")
if (!is.null(names(t07$fit_m4$par)) && !identical(names(t07$fit_m4$par), LIN_M4_NAMES))
  warning("T07 fit_m4$par names differ from the old order: ", paste(names(t07$fit_m4$par), collapse = ", "), immediate. = TRUE)
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
b_s2 <- s47$b_s2; bf_tr <- s47$bf_tr
par_s_m4 <- unname(s47$f_m4$par)

tr_dt <- ec_prep_mf(ec_add_rel(rd(IN$mf_train, c(EC_RAW_COLS, "ipw"))), b_s2, bf_tr, is_test = FALSE, filter = "nh")
P_tr <- ec_pack(tr_dt, grad = FALSE)
te_raw <- rd(IN$mf_test, EC_RAW_COLS)
te_dt <- ec_prep_mf(te_raw, b_s2, bf_tr, is_test = TRUE, filter = "nh")
P_te <- ec_pack(te_dt, grad = FALSE)
if (P_te$N != s47$n_te || P_te$n_fq != s47$n_fq_te || P_tr$N != s47$n_tr)
  stop("Prepared panels differ from S47: rerun S47 on the current build")
toc("panels prepared")

# ---- 2. Holding-input audit (old 31 part 2) ---------------------------------------
fq_tr <- tr_dt[, .(K_filt = sum(ipw[D_l1 == 1L]),
                   obs_buy = sum(ipw[D_l1 == 0L] * D[D_l1 == 0L]),
                   obs_exit = sum(ipw[D_l1 == 1L] * (1 - D[D_l1 == 1L]))), by = .(f, q_idx)]
fq_te <- te_dt[, .(nh_l1 = nh_l1[1L], K_filt = sum(D_l1 == 1L), obs_buy = sum(D[D_l1 == 0L]),
                   obs_exit = sum(1L - D[D_l1 == 1L])), by = .(f, q_idx)]
nh_audit <- list(n_fq_tr = nrow(fq_tr), mean_K_filt_tr = mean(fq_tr$K_filt),
                 tr_buy = mean(fq_tr$obs_buy), tr_exit = mean(fq_tr$obs_exit),
                 n_fq_te = nrow(fq_te), n_rows_te = P_te$N,
                 mean_nh_l1 = mean(fq_te$nh_l1), mean_K_filt = mean(fq_te$K_filt),
                 share_eq = mean(fq_te$nh_l1 == fq_te$K_filt),
                 te_buy = mean(fq_te$obs_buy), te_exit = mean(fq_te$obs_exit))
str(nh_audit)

# ---- 3. Linear-cutoff M4 vs solved-cutoff M4 on identical holdout rows -------------
sl_nh_te <- P_te$sl0[P_te$fq]
sl_kf_te <- qlogis(pmin(pmax(te_dt$K_filt / te_dt$N_univ, 1e-4), 1 - 1e-4))
sl_kf_tr <- qlogis(pmin(pmax(tr_dt$K_filt / tr_dt$N_univ, 1e-4), 1 - 1e-4))
lin_nh <- ec_lin_m4_eval(p_lin, P_te, sl_nh_te)
lin_kf <- ec_lin_m4_eval(p_lin, P_te, sl_kf_te)
nh_audit$lin_nh_buy <- lin_nh$pred_buy; nh_audit$lin_kf_buy <- lin_kf$pred_buy

lin_obj <- local({
  cp <- NULL; cache <- NULL
  ev <- function(p) {
    if (is.null(cp) || !identical(p, cp)) { cache <<- ec_lin_m4_fg(p, P_tr, sl_kf_tr); cp <<- p }
    cache
  }
  list(fn = function(p) ev(p)$nll, gr = function(p) ev(p)$gr,
       eval_at = function(p) { r <- ev(p); list(nll = r$nll, gr = r$gr, resid = 0) })
})
fit_lin_kf <- ec_fit(lin_obj, p_lin, "Linear M4 refit on K_filt (11p)")
# Newton polish (as in T13): BFGS-type stopping leaves max|grad| near 1e-6 on a flat
# likelihood, which lets the end point differ across rebuilds; polish to 1e-10
fit_lin_kf <- local({
  x <- fit_lin_kf$par; f <- lin_obj$fn(x); g <- lin_obj$gr(x)
  for (it in 1:8) {
    if (max(abs(g)) < 1e-10) break
    p <- length(x); H <- matrix(0, p, p)
    for (i in seq_len(p)) { h <- 1e-5 * max(1, abs(x[i])); e <- replace(numeric(p), i, h)
      H[, i] <- (lin_obj$gr(x + e) - lin_obj$gr(x - e)) / (2 * h) }
    H <- (H + t(H)) / 2
    if (min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) <= 0) break
    d <- -solve(H, g); a <- 1; ok <- FALSE
    while (a > 1e-4) { xn <- x + a * d; fn_ <- lin_obj$fn(xn)
      if (is.finite(fn_) && fn_ <= f + 1e-15) { ok <- TRUE; break }; a <- a / 2 }
    if (!ok) break
    x <- xn; f <- fn_; g <- lin_obj$gr(x)
  }
  cat(sprintf("  [Linear M4 refit] Newton polish: nll=%.10f max|grad|=%.2e\n", f, max(abs(g))))
  fit_lin_kf$par <- x; fit_lin_kf$objective <- f; fit_lin_kf$max_abs_grad <- max(abs(g)); fit_lin_kf
})
names(fit_lin_kf$par) <- LIN_M4_NAMES
ev_lin_kf <- ec_lin_m4_eval(unname(fit_lin_kf$par), P_te, sl_kf_te)
toc("linear M4 comparisons")

# Solved-cutoff holdout log-losses: the S47 evaluations on the same rows
if (length(s47$ev_m4$ll_fq) != P_te$n_fq) stop("S47 ll_fq length does not match the holdout panel")
v_m4_lin   <- ec_vuong(lin_nh$ll_fq,    s47$ev_m4$ll_fq, P_te)
v_m4_linkf <- ec_vuong(ev_lin_kf$ll_fq, s47$ev_m4$ll_fq, P_te)
vuong <- list(m4_vs_m1 = s47$vuong$m4_vs_m1, m4_vs_m1r = s47$vuong$m4_vs_m1r,
              m4_vs_lin = v_m4_lin, m4_vs_linkf = v_m4_linkf, m4_vs_c0 = s47$vuong$m4_vs_c0)
cat(sprintf("Solved M4 vs linear M4 (stored nh_l1): %+.1f pts, t = %.2f | vs linear M4 refit on K_filt: %+.1f pts, t = %.2f\n",
            v_m4_lin$gain, v_m4_lin$t, v_m4_linkf$gain, v_m4_linkf$t))

sv <- function(nm, ev, f, se = NULL, c_nm = "c_s2", s_nm = "s_cost", n_par) data.table(
  model = nm, n_params = n_par, oos_ll = ev$ll_all, pred_buy = ev$pred_buy, pred_exit = ev$pred_exit,
  mean_phi = ev$mean_phi, mean_mu = ev$mean_mu, c_hat = f$par[[c_nm]],
  se_c = if (is.null(se)) NA_real_ else se[[c_nm]], s_hat = f$par[[s_nm]],
  se_s = if (is.null(se)) NA_real_ else se[[s_nm]])
out_tab <- rbind(
  data.table(model = "Observed_Holdout", pred_buy = nh_audit$te_buy, pred_exit = nh_audit$te_exit),
  data.table(model = "Observed_Train_IPW", pred_buy = nh_audit$tr_buy, pred_exit = nh_audit$tr_exit),
  data.table(model = "Linear_M4_11p", n_params = 11L, oos_ll = lin_nh$ll_all, pred_buy = lin_nh$pred_buy,
             pred_exit = lin_nh$pred_exit, mean_phi = lin_nh$mean_phi, mean_mu = lin_nh$mean_mu,
             c_hat = p_lin[3], s_hat = p_lin[4]),
  data.table(model = "Linear_M4_Kfilt_11p", n_params = 11L, oos_ll = ev_lin_kf$ll_all, pred_buy = ev_lin_kf$pred_buy,
             pred_exit = ev_lin_kf$pred_exit, mean_phi = ev_lin_kf$mean_phi, mean_mu = ev_lin_kf$mean_mu,
             c_hat = fit_lin_kf$par[["c_s2"]], s_hat = fit_lin_kf$par[["s_cost"]]),
  sv("Solved_M1_2p", s47$ev_m1, s47$f_m1, n_par = 2L),
  sv("Solved_M1Rich_9p", s47$ev_m1r, s47$f_m1r, c_nm = "c_E", n_par = 9L),
  sv("Solved_M4_9p", s47$ev_m4, s47$f_m4, s47$se_m4, n_par = 9L),
  sv("Solved_M4_cge0_9p", s47$ev_m4_c0, s47$f_m4_c0, n_par = 9L), fill = TRUE)
out_tab[model %in% c("Solved_M1_2p", "Solved_M1Rich_9p"), `:=`(mean_phi = 1, mean_mu = 1)]
out_tab[, gain_solved_m4_pts := c(NA, NA, v_m4_lin$gain, v_m4_linkf$gain, vuong$m4_vs_m1$gain,
                                  vuong$m4_vs_m1r$gain, NA, vuong$m4_vs_c0$gain)]
out_tab[, t_solved_m4 := c(NA, NA, v_m4_lin$t, v_m4_linkf$t, vuong$m4_vs_m1$t, vuong$m4_vs_m1r$t, NA, vuong$m4_vs_c0$t)]
print(out_tab)
rm(tr_dt, P_tr, te_dt, P_te, sl_nh_te, sl_kf_te, sl_kf_tr); gc(FALSE)

# ---- 4. Exact top-K vs scalar cutoff on every eligible holdout fund-quarter ---------
# par9: c, s, psi0, psi_d0, psi_ds, psi_lm, tau0, tau_dl, tau_ds ; lin = c(g0, g_slot)
qgrp5 <- function(x) {
  br <- unique(quantile(x, probs = seq(0, 1, by = 0.2), names = FALSE))
  if (length(br) < 2L) return(rep(1L, length(x)))
  as.integer(cut(x, breaks = br, include.lowest = TRUE))
}
sim_quarter <- function(d, par9, lin) {
  fq <- rleid(d$f); n_fq <- fq[length(fq)]
  J <- tabulate(fq, n_fq); start <- as.integer(c(0L, cumsum(J)))
  isR <- as.integer(d$D_l1); iR <- which(isR == 1L); iE <- which(isR == 0L)
  a <- plogis(par9[3] + par9[4] * d$D_fk0 + par9[5] * d$style_dist + par9[6] * d$lme_z)
  a[iR] <- plogis(par9[7] + par9[8] * d$del[iR] + par9[9] * d$style_dist[iR])
  v <- par9[1] * d$del + par9[2] * isR
  w1 <- rep(1.0, nrow(d))
  K <- gsum(as.numeric(isR), fq, n_fq)
  slot_logit <- qlogis(pmin(pmax(K / J, 1e-4), 1 - 1e-4))
  # focal outsider: 90th-percentile screening probability among unheld stocks
  # rank on phi rounded to 1e-10 with ties broken by stock id, so floating-point noise
  # from the panel build (about 1e-11) cannot swap near-equal stocks
  E <- data.table(row = iE, fq = fq[iE], phi = round(a[iE], 10), k = d$k[iE])
  E[, `:=`(rk = frank(.SD, phi, k, ties.method = "first"), nE = .N), by = fq]
  ks <- E[rk == pmax(1L, round(0.90 * nE)), .(fq, row)][order(fq)]
  stopifnot(nrow(ks) == n_fq)
  kstar0 <- ks$row - 1L
  a1 <- pmin(a[ks$row] + 0.25, 0.99)
  a_sh <- a; a_sh[ks$row] <- a1
  sv0 <- ec_solve(start, w1, isR, v, a, slot_logit, 1e-10, 200L)
  sv1 <- ec_solve(start, w1, isR, v, a_sh, sv0$g, 1e-10, 200L)
  if (max(abs(c(sv0$resid, sv1$resid))) > 1e-6) warning("cutoff solve residual > 1e-6", immediate. = TRUE)
  prob <- function(aa, g) { q <- plogis(v + g[fq]); p <- aa * q; p[iR] <- p[iR] + 1 - aa[iR]; list(p = p, q = q) }
  pg0 <- prob(a, sv0$g); pg1 <- prob(a_sh, sv1$g)
  sim <- ec_topk_sim(start, isR, a, v, kstar0, a1, R_DRAWS)
  dg <- pg1$p - pg0$p; dx <- sim$p1 - sim$p0
  isE <- 1.0 - isR
  out <- data.table(
    f = d$f[start[-1L]], q_idx = d$q_idx[1L], K_l1 = K, J = J,
    m_open = gsum(a * isR, fq, n_fq), n_screen = gsum(a * isE, fq, n_fq),
    V_ft = gsum(pg0$p * (1 - pg0$p), fq, n_fq), M_ft = gsum(a * pg0$q * (1 - pg0$q), fq, n_fq),
    buy_ex = gsum(sim$p0 * isE, fq, n_fq), buy_gam = gsum(pg0$p * isE, fq, n_fq),
    mae_pp = 100 * gsum(abs(pg0$p - sim$p0), fq, n_fq) / J,
    own_gain_ex = dx[ks$row], own_gain_gam = dg[ks$row],
    d_ex_0 = -gsum(dx * isR, fq, n_fq), d_gm_0 = -gsum(dg * isR, fq, n_fq))
  out[, ratio_sV_M := sqrt(V_ft) / M_ft]
  out[, `:=`(inc_disp_ex = 100 * fifelse(own_gain_ex > 1e-6, d_ex_0 / own_gain_ex, NA_real_),
             inc_disp_gam = 100 * fifelse(own_gain_gam > 1e-6, d_gm_0 / own_gain_gam, NA_real_))]
  if (!is.null(lin)) {
    g_lin <- lin[1] + lin[2] * slot_logit
    pl0 <- prob(a, g_lin)$p; pl1 <- prob(a_sh, g_lin)$p
    out[, `:=`(buy_lin = gsum(pl0 * isE, fq, n_fq), own_gain_lin = (pl1 - pl0)[ks$row])]
  }
  Eo <- E[!row %in% ks$row, .(fq, row, phi)]
  Eo[, grp := qgrp5(phi), by = fq]
  Eo[, `:=`(dx = dx[row], dg = dg[row])]
  gs <- Eo[, .(dx = -sum(dx), dg = -sum(dg)), by = .(fq, grp)]
  for (gg in 1:5) {
    s <- gs[grp == gg]
    vx <- numeric(n_fq); vg <- numeric(n_fq); vx[s$fq] <- s$dx; vg[s$fq] <- s$dg
    set(out, j = paste0("d_ex_", gg), value = vx); set(out, j = paste0("d_gm_", gg), value = vg)
  }
  out[]
}
run_open_slots <- function(te, par9, lin = NULL, label) {
  set.seed(SEED_AAD)
  qs <- sort(unique(te$q_idx))
  fq_res <- rbindlist(lapply(qs, function(qq) {
    r <- sim_quarter(te[q_idx == qq], par9, lin)
    cat(sprintf("  [%s] q_idx %d: %d fund-quarters\n", label, qq, nrow(r))); r
  }), use.names = TRUE)
  fq_res[, open_bin := factor(fcase(m_open < 3, "< 3", m_open < 5, "3-5", m_open < 10, "5-10", default = ">= 10"),
                              levels = c("< 3", "3-5", "5-10", ">= 10"))]
  dist_tab <- fq_res[, .(n_fq = .N, share_pct = 100 * .N / nrow(fq_res), med_K = as.numeric(median(K_l1)),
                         med_m_open = median(m_open), med_screen = median(n_screen)), by = open_bin][order(open_bin)]
  has_lin <- "buy_lin" %in% names(fq_res)
  bin_out <- fq_res[, {
    v_ex <- c(sum(d_ex_0), sum(d_ex_1), sum(d_ex_2), sum(d_ex_3), sum(d_ex_4), sum(d_ex_5))
    v_gm <- c(sum(d_gm_0), sum(d_gm_1), sum(d_gm_2), sum(d_gm_3), sum(d_gm_4), sum(d_gm_5))
    o <- list(n_sim = .N, mean_K = mean(K_l1), mean_m_open = mean(m_open), mean_V = mean(V_ft),
              mean_M = mean(M_ft), mean_sV_M = mean(ratio_sV_M),
              buy_ex = mean(buy_ex), buy_gam = mean(buy_gam),
              overpred_pct = 100 * (mean(buy_gam) - mean(buy_ex)) / mean(buy_ex),
              mae_pp = mean(mae_pp), own_gain_ex = 100 * mean(own_gain_ex), own_gain_gam = 100 * mean(own_gain_gam),
              inc_disp_ex = 100 * v_ex[1] / sum(v_ex), inc_disp_gam = 100 * v_gm[1] / sum(v_gm),
              corr_6grp = cor(v_ex, v_gm))
    if (has_lin) o <- c(o, list(buy_lin = mean(buy_lin), lin_err_pct = 100 * (mean(buy_lin) - mean(buy_ex)) / mean(buy_ex),
                                own_gain_lin = 100 * mean(own_gain_lin)))
    o
  }, by = open_bin][order(open_bin)]
  bin_out <- merge(dist_tab, bin_out, by = "open_bin")[order(open_bin)]
  w_bin <- bin_out$share_pct / 100
  wsum <- function(x) sum(w_bin * x)
  tot <- data.table(open_bin = "All_CRSP", n_fq = sum(bin_out$n_fq), share_pct = 100,
                    med_K = wsum(bin_out$med_K), med_m_open = wsum(bin_out$med_m_open),
                    med_screen = wsum(bin_out$med_screen), n_sim = sum(bin_out$n_sim))
  for (cc in c("mean_K", "mean_m_open", "mean_V", "mean_M", "mean_sV_M", "buy_ex", "buy_gam", "mae_pp",
               "own_gain_ex", "own_gain_gam", "inc_disp_ex", "inc_disp_gam", "corr_6grp",
               if (has_lin) c("buy_lin", "own_gain_lin"))) set(tot, j = cc, value = wsum(bin_out[[cc]]))
  tot[, overpred_pct := 100 * (buy_gam - buy_ex) / buy_ex]
  if (has_lin) tot[, lin_err_pct := 100 * (buy_lin - buy_ex) / buy_ex]
  final_tab <- rbind(bin_out[, open_bin := as.character(open_bin)], tot, use.names = TRUE)
  print(final_tab)
  list(final_tab = final_tab, dist_tab = dist_tab, fq_res = fq_res, par = par9, lin = lin)
}

te_k10 <- ec_prep_mf(te_raw, b_s2, bf_tr, is_test = TRUE, filter = "K10")
rm(te_raw); gc(FALSE)
te_k10 <- te_k10[, .(f, q_idx, k, D_l1, D_fk0, style_dist, lme_z, del)]
gc(FALSE)
os_lin <- run_open_slots(te_k10, p_lin[3:11], lin = p_lin[1:2], label = "linear M4 params")
toc("open-slot validation at linear-M4 parameters")
os_sol <- run_open_slots(te_k10, par_s_m4, lin = NULL, label = "solved M4 params")
toc("open-slot validation at solved-M4 parameters")
fwrite(os_lin$final_tab, p_exh("A_cutoff_open_slots_lin.csv"))
fwrite(os_sol$final_tab, p_exh("A_cutoff_open_slots_solved.csv"))

# ---- 5. Numbers, exhibit, rds ----------------------------------------------------------
o31 <- old_csv("appendixB_solved_cutoff_estimation.csv")
r31 <- readRDS(file.path(OLD_WORK, "res_31_solved_cutoff.rds"))
o_lin <- old_csv("appendixB_cutoff_open_slots.csv")
o_sol <- old_csv("appendixB_cutoff_open_slots_solved_params.csv")
nb <- function(key, value, old = NA_real_, note = "") data.table(key_ = key, value = as.numeric(value), old_value = as.numeric(old), note = note)
o31m <- function(m, col) o31[model == m][[col]]
range_note <- "paper quotes the per-bin values; see open_slots_* keys"
nums <- rbind(
  # audit (914)
  nb("audit_train_n_fq", nh_audit$n_fq_tr, 5598, "914: 5,598"),
  nb("audit_train_mean_K_filt", nh_audit$mean_K_filt_tr, 41.945, "914: 41.945"),
  nb("audit_train_obs_buy", nh_audit$tr_buy, r31$nh_audit$tr_buy, "914: 4.458"),
  nb("audit_train_obs_exit", nh_audit$tr_exit, r31$nh_audit$tr_exit, "914: 4.893"),
  nb("audit_hold_n_fq", nh_audit$n_fq_te, 3616, "914: 3,616"),
  nb("audit_hold_n_rows", nh_audit$n_rows_te, 3559535, "914: 3,559,535"),
  nb("audit_hold_mean_nh_l1", nh_audit$mean_nh_l1, r31$nh_audit$mean_nh_l1, "914: 50.315"),
  nb("audit_hold_mean_K_filt", nh_audit$mean_K_filt, r31$nh_audit$mean_K_filt, "914: 38.328"),
  nb("audit_hold_share_nh_eq_K", nh_audit$share_eq, r31$nh_audit$share_eq),
  nb("audit_hold_obs_buy", nh_audit$te_buy, o31m("Observed_Holdout", "pred_buy"), "914: 3.290"),
  nb("audit_hold_obs_exit", nh_audit$te_exit, o31m("Observed_Holdout", "pred_exit"), "914: 3.505"),
  # linear M4 (914)
  nb("lin_m4_oos_ll", lin_nh$ll_all, o31m("Linear_M4_11p", "oos_ll"), "914: 0.03152"),
  nb("lin_m4_pred_buy", lin_nh$pred_buy, o31m("Linear_M4_11p", "pred_buy"), "914: 4.117"),
  nb("lin_m4_pred_exit", lin_nh$pred_exit, o31m("Linear_M4_11p", "pred_exit"), "914: 4.486"),
  nb("lin_m4_Kfilt_eval_pred_buy", lin_kf$pred_buy, r31$nh_audit$lin_kf_buy, "T07 params evaluated with K_filt slot logit"),
  nb("lin_m4_refit_conv", fit_lin_kf$convergence, NA),
  nb("lin_m4_refit_oos_ll", ev_lin_kf$ll_all, o31m("Linear_M4_Kfilt_11p", "oos_ll"), "914: 0.03136"),
  nb("lin_m4_refit_pred_buy", ev_lin_kf$pred_buy, o31m("Linear_M4_Kfilt_11p", "pred_buy"), "914: 4.070"),
  nb("lin_m4_refit_pred_exit", ev_lin_kf$pred_exit, o31m("Linear_M4_Kfilt_11p", "pred_exit"), "914: 4.531"),
  nb("lin_m4_refit_mean_phi", ev_lin_kf$mean_phi, o31m("Linear_M4_Kfilt_11p", "mean_phi"), "914: 5.2%"),
  nb("lin_m4_refit_mean_mu", ev_lin_kf$mean_mu, o31m("Linear_M4_Kfilt_11p", "mean_mu"), "914: 12.0%"),
  nb("lin_m4_refit_s", fit_lin_kf$par[["s_cost"]], o31m("Linear_M4_Kfilt_11p", "s_hat"), "914: -2.430"),
  nb("lin_m4_refit_c", fit_lin_kf$par[["c_s2"]], o31m("Linear_M4_Kfilt_11p", "c_hat")),
  # Vuong gains of the solved (S47) M4 over linear M4 (914; previously only in res_31 rds)
  nb("vuong_solved_m4_vs_lin_pts", v_m4_lin$gain, r31$vuong$m4_vs_lin$gain, "914: +774.0"),
  nb("vuong_solved_m4_vs_lin_t", v_m4_lin$t, r31$vuong$m4_vs_lin$t, "914: 4.30"),
  nb("vuong_solved_m4_vs_linkf_pts", v_m4_linkf$gain, r31$vuong$m4_vs_linkf$gain, "914: +189.8"),
  nb("vuong_solved_m4_vs_linkf_t", v_m4_linkf$t, r31$vuong$m4_vs_linkf$t, "914: 1.39"),
  # open-slot validation, linear params (914)
  nb("open_slots_lin_n_fq", os_lin$final_tab[open_bin == "All_CRSP"]$n_fq, 3356, "914: 3,356 eligible fund-quarters"),
  nb("open_slots_lin_n_sim", os_lin$final_tab[open_bin == "All_CRSP"]$n_sim, 240, "old: 240 sampled fund-quarters; now all"),
  nb("open_slots_lin_med_screen_min", min(os_lin$dist_tab$med_screen), 95, "914: 95 (old from text)"),
  nb("open_slots_lin_med_screen_max", max(os_lin$dist_tab$med_screen), 116, "914: 116 (old from text)"),
  nb("open_slots_solved_med_screen_all", os_sol$final_tab[open_bin == "All_CRSP"]$med_screen,
     o_sol[open_bin == "All_CRSP"]$med_screen, "914: median 47 screened outsiders"),
  nb("open_slots_solved_mean_phi", s47$ev_m4$mean_phi, o31m("Solved_M4_9p", "mean_phi"), "914: 4.3% screening")
)
nums <- rbind(nums,
  tab_numbers(os_lin$final_tab, o_lin, "open_bin", "open_slots_lin", range_note),
  tab_numbers(os_sol$final_tab, o_sol, "open_bin", "open_slots_solved", range_note),
  tab_numbers(out_tab[, !c("gain_solved_m4_pts", "t_solved_m4")],
              o31[, model := sub("Solved_M1Rich_8p", "Solved_M1Rich_9p", model)], "model", "solved_tab",
              "Solved rows are the S47 fit; old Solved_M1Rich was an 8-parameter model"))
save_numbers(EX, nums)

res <- list(
  out_tab = out_tab, fit_lin_kf = fit_lin_kf,
  fit_s_m1 = s47$f_m1, fit_s_m1r = s47$f_m1r, fit_s_m4 = s47$f_m4, fit_s_m4_c0 = s47$f_m4_c0,
  se_m4 = s47$se_m4, vuong = vuong, nh_audit = nh_audit,
  open_slots_lin = os_lin, open_slots_solved = os_sol, r_draws = R_DRAWS, seed = SEED_AAD,
  p_lin_t07 = p_lin)
save_exhibit(EX, out_tab, res)
toc("done")
