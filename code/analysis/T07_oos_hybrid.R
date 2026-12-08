# ==============================================================================
# Attentive Asset Demand - exhibit script
# File: code/analysis/T07_oos_hybrid.R
# Exhibit: Table 7 (tab:oos_hybrid), out-of-sample evaluation of nested Stage-1
#   models on active mutual funds, and the numbers Section 5 and the introduction
#   quote from it (switching costs, odds ratios, Vuong t-statistics, c-hat SEs,
#   delta-method SEs of mean phi, training/holdout sample sizes).
#
# Models (estimated ONCE each on the 2006-2016 training panel; every SE, Vuong
#   statistic and holdout number below comes from that single fit):
#   M1          shared-score full consideration (phi = 1, mu = 1), 4 params
#   M1-Rich     flexible full-consideration logit, all covariates interacted with
#               D_l1, 11 params (weighted logit, Newton/IRLS)
#   M2          incumbent inattention (phi = 1, mu < 1), 7 params
#   M3          pipeline consideration (phi < 1, mu = 1), 8 params
#   M4          hybrid (phi < 1, mu < 1), 11 params
#   M4-PrefDep  M4 + delta_s2 inside phi (BMT 2021), 12 params
#   M4-IBES     M4 + asinh(numest) (quarter-demeaned) inside phi, 12 params
#   M4-Rich     M4 + incumbent-side covariates in qR (separate c_R, D_fk0, style_dist, lme_z),
#               the same incumbent flexibility as M1-Rich, 15 params (added 2026-12-05).
#               delta_s2 and lme_z correlate 0.92-0.94, so with lme_z free in qR the
#               conviction slope c measures only delta's non-size residual (fit benchmark).
#   M4-RichX    M4-Rich without lme_z in qR: size enters only through phi (the paper's
#               exclusion), 14 params
#   Unheld (D_l1 = 0):    P = phi * qE,  qE = plogis(g0 + g_slot*slot_logit + c*delta_s2)
#                         phi = plogis(psi0 + psi_Dfk0*D_fk0 + psi_dist*style_dist + psi_lme*lme_z [+ extra])
#   Incumbent (D_l1 = 1): P = (1 - mu) + mu * qR,  qR = plogis(... + s_cost)
#                         mu = plogis(tau0 + tau_delta*delta_s2 + tau_dist*style_dist)
#
# Ported from (frozen copies in code/_attic_20261204/):
#   02_approachB_attentive_slot_model.R  TEST B2 only (M1-M4 fits, holdout metrics).
#                                         TEST B1 (b13_sum, prop4_pool, lip_prop4:
#                                         Table prop4 / Figure visibility_bias) is NOT
#                                         ported here.
#   02b_adversarial_rich_m1_check.R       M1-Rich
#   02c_lit_robustness_checks.R           Check 2 only (M4-PrefDep)
#   replication_package/code/02_structural/07c_m4_ibes_table6.R  (M4-IBES)
#   08_table6_clustered_ses_and_vuong.R   fund-clustered SEs, delta-method SE of
#                                         mean phi, fund-clustered OOS Vuong t-stats
#   22_m3_c_ses_and_13f_m1rich.R          Part A only (c-hat SEs)
#
# Inputs (via _common.R): IN$mf_train (2006-2016 training, choice-based subsample
#   with ipw), IN$mf_test (2017-2023 holdout, unsubsampled), IN$mf_stage2 (training
#   non-event positive holdings -> Stage-2 conviction score), IN$ibes_q (numest).
#   Old res_*.rds in AAD_WORK are read ONLY for starting values of the optimizer and
#   for old_value in save_numbers.
#
# What changed vs the old scripts:
#   * Sample: all eligible funds (B01 builder), no 300-fund draw. Non-entrants are
#     subsampled only through the builder's cb_keep/ipw (N00_KEEP = 80 per
#     fund-quarter, IPW), not the old 5% draw. All training and holdout quarters.
#   * One estimate per model. The old Table 7 mixed sources: M1-Rich s = 6.282 came
#     from 02b (incumbent premium at mean incumbent covariates WITHOUT the
#     delta_s2:D_l1 term), its SE 0.090 from 08 (estimate 6.073, WITH that term), and
#     22 reported the raw D_l1 coefficient 6.713. Here M1-Rich s_hat is defined once
#     as the full incumbent log-odds premium at mean incumbent covariates,
#       s_eff = b_D_l1 + b_{delta:D_l1}*mean(delta) + b_{D_l1:dist}*mean(dist)
#               + b_{D_l1:D_fk0}*mean(D_fk0) + b_{D_l1:lme}*mean(lme_z)
#     (means over training incumbents, ipw = 1 for incumbents), with its SE from the
#     same fit's clustered vcov. The raw D_l1 coefficient is also stored.
#   * Convergence: old M2, M3, M4, M4-PrefDep, M4-IBES stopped at maxit (code 1).
#     Now: analytic gradient (vectorized, crossprod), Newton iterations with a
#     finite-difference Hessian of the analytic gradient, Levenberg damping and
#     Armijo line search, BFGS fallback. Converged = Newton decrement
#     g' H^-1 g < 1e-4 log-likelihood points (or < 1e-2 when the line search stalls
#     at floating-point precision) AND negative-definite Hessian. The script stops
#     (after saving T07_oos_hybrid_NOTCONVERGED.rds) if any model fails.
#   * SEs: the old method was an analytic fund-clustered sandwich (not a bootstrap)
#     and is kept: V = G/(G-1) * A^-1 (sum_f s_f s_f') A^-1, A = -Hessian of the
#     ipw-weighted log likelihood, s_f = fund score sums, G = training funds. The
#     same formula is now used for M1-Rich (old: fixest feglm, slightly different
#     small-sample factor). delta_s2 is treated as known (as before; generated-
#     regressor uncertainty from Stage 2 is not propagated).
#   * Holdout is processed one quarter at a time (all within-quarter transforms are
#     by q_idx), so the ~20x larger unsubsampled holdout never sits in memory.
#   * Top-10% hit rate uses one definition for all seven models (old 02/02b/07c
#     definition): within each fund-quarter with >= 1 entry and > 10 unheld rows,
#     share of entries whose average-tie rank of predicted P among unheld rows,
#     divided by the number of unheld rows, is >= 0.90; averaged over fund-quarters.
#     (Old 02c used rank(-p)/N <= 0.10 on all fund-quarters for M4-PrefDep.)
#   * Vuong-type statistics: per-fund sums of holdout log-likelihood differences,
#     t = mean/(sd/sqrt(n_funds)), for every model against M1 and against M1-Rich,
#     plus M4-PrefDep vs M4 and M4-IBES vs M4.
#
# Outputs:
#   p_res("T07_oos_hybrid.rds"), list with
#     $fit_m1, $fit_m2, $fit_m3, $fit_m4  optim-style lists as in old res_approach_B
#           (par [named], value = training mean nll, convergence [0 = ok], counts,
#           message, newton_dec); fit_m4$par names: g0 g_slot c_s2 s_cost psi0
#           psi_Dfk0 psi_style_dist psi_lme tau0 tau_delta tau_style_dist
#     $oos_tab       data.table M1-M4 (old columns: model, ll_all, ll_E, ll_R, brier,
#                    ent_rk, top10, mean_phi, mean_C, mean_mu)
#     $oos_tab_all   same for all 7 models (model codes M1, M1-Rich, M2, M3, M4,
#                    M4-PrefDep, M4-IBES)
#     $m1_rich_coef  named coefficients with glm names (as old res_02b_m1_rich.rds):
#                    (Intercept) slot_logit delta_s2 D_l1 D_fk0 style_dist lme_z
#                    delta_s2:D_l1 D_l1:style_dist D_l1:D_fk0 D_l1:lme_z
#     $s_eff_m1_rich, $se_s_eff_m1_rich, $inc_means (means used for s_eff)
#     $m4_prefdep    list(par, conv, ll_all, ll_E, ll_R, top10, mean_phi, mean_mu)
#                    (as old res_02c_lit_robustness.rds$m4_prefdep)
#     $m4_ibes       list(fit = fit-list, oos = metrics) (as old res_m4_ibes_asinh.rds)
#     $se_rows       data.table(model, s_hat, se_s, t_s, se_phi) (as old res_08)
#     $v_tab         data.table(comparison, ll_gain_pts, t_cluster, share_funds_pos)
#                    (old four rows); $v_tab_all every comparison
#     $c_se_tab      data.table(model, c_hat, se_c, s_hat, se_s, t_c) (as old 22)
#     $models        named list (M1 ... M4-IBES), each: par, se, vcov, convergence,
#                    newton_dec, n_par, nll_train (mean), ll_train (total, ipw-
#                    weighted), ll_test (total), ll_test_mean, oos (metrics list),
#                    se_phi, se_mu
#     $fund_ll_test  data.table(f, <model>...) per-fund holdout log-likelihood sums
#     $b_s2, $bf_tr  Stage-2 IV coefficients and first-stage lme coefficients used
#                    to build delta_s2 (so downstream scripts can rebuild it)
#     $sample        list of training/holdout row, fund, fund-quarter counts,
#                    quarter range, mean number of unheld peers
#   p_res("T07_train_panel.parquet"): prepared training rows (f, q_idx, k, D, D_l1,
#     ipw, D_fk0, nh_l1, N_univ, slot_logit, delta_s2, lme_z, style_dist, cov_z)
#   out/exhibits/T07_oos_hybrid.csv, T07_oos_hybrid.tex (table body),
#   T07_oos_hybrid_vuong.csv, T07_oos_hybrid_numbers.csv
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
tic()
set.seed(SEED_AAD)   # no random draws below; fixed for reproducibility only
EX  <- "T07_oos_hybrid"
EPS <- 1e-12
USE_TRADES <- TRUE   # waking state revealed by position re-trading (B04); see header
clip <- function(p) pmin(pmax(p, EPS), 1 - EPS)
for (p_ in c(IN$mf_train, IN$mf_test, IN$mf_stage2, IN$ibes_q, IN$mf_pos_trades))
  if (!file.exists(p_)) stop("Missing build input: ", p_, " (run code/build first)")

# ---- 0. Old results: starting values and old_value only ----------------------
old_rd <- function(f) { p <- file.path(OLD_WORK, f); if (file.exists(p)) tryCatch(readRDS(p), error = function(e) NULL) else NULL }
OLD <- list(B = old_rd("res_approach_B.rds"), R = old_rd("res_02b_m1_rich.rds"),
            L = old_rd("res_02c_lit_robustness.rds"), I = old_rd("res_m4_ibes_asinh.rds"),
            S = old_rd("res_08_table6_ses.rds"),
            C = tryCatch(old_csv("m3_table6_c_ses.csv"), error = function(e) NULL))
og <- function(expr) { v <- tryCatch(as.numeric(expr), error = function(e) numeric(0)); if (length(v) == 0L) NA_real_ else v[1L] }

# ---- 1. Training panel and Stage-2 conviction score ---------------------------
CH <- c("lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky")
nonna <- paste(sprintf("t.%s IS NOT NULL", CH), collapse = " AND ")
ibes_sub <- sprintf("(SELECT CAST(k AS INTEGER) AS k, CAST(q_idx AS INTEGER) AS q_idx, max(numest) AS numest
                      FROM read_parquet('%s') WHERE q_idx IS NOT NULL GROUP BY 1, 2)", IN$ibes_q)
load_s1 <- function(path, has_ipw, where = "TRUE") rd_sql(sprintf("
  SELECT CAST(t.f AS INTEGER) AS f, CAST(t.q_idx AS INTEGER) AS q_idx, CAST(t.k AS INTEGER) AS k,
         CAST(t.D AS INTEGER) AS D, CAST(t.D_l1 AS INTEGER) AS D_l1, CAST(t.D_fk0 AS DOUBLE) AS D_fk0,
         CAST(t.nh_l1 AS DOUBLE) AS nh_l1, t.lme, t.lbe, t.op, t.inv, t.dbe, t.beta, t.iv_lme_ky,
         %s AS ipw, coalesce(i.numest, 0.0) AS numest, pt.rel AS rel
  FROM read_parquet('%s') t LEFT JOIN %s i ON i.k = t.k AND i.q_idx = t.q_idx
  LEFT JOIN read_parquet('%s') pt ON pt.f = t.f AND pt.q_idx = t.q_idx AND pt.k = t.k
  WHERE %s AND %s", if (has_ipw) "CAST(t.ipw AS DOUBLE)" else "1.0", path, ibes_sub, IN$mf_pos_trades, nonna, where))

tr <- load_s1(IN$mf_train, has_ipw = TRUE)
toc(sprintf("training panel loaded: %s rows, %s funds", format(nrow(tr), big.mark = ","), format(uniqueN(tr$f), big.mark = ",")))

# Stage-2 conviction score from training non-event positive holdings (pre-holdout)
s2 <- rd_sql(sprintf("
  SELECT CAST(f AS INTEGER) AS f, CAST(q_idx AS INTEGER) AS q_idx, y_ky, lme, lbe, op, inv, dbe, beta, iv_lme_ky
  FROM read_parquet('%s') t WHERE is_train = 1 AND excl_event = 0 AND y_ky IS NOT NULL AND %s", IN$mf_stage2, nonna))
m_s2 <- feols(y_ky ~ lbe + op + inv + dbe + beta | f^q_idx | lme ~ iv_lme_ky, data = s2, notes = FALSE)
b_s2 <- coef(m_s2)
n_s2 <- c(rows = nobs(m_s2), funds = uniqueN(s2$f))
rm(s2, m_s2); gc(verbose = FALSE)
# First stage of lme on the training panel (applied unchanged to the holdout: no look-ahead)
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = tr, weights = ~ipw, notes = FALSE))
toc("Stage-2 score and first stage estimated")

# Panel preparation (identical for training and holdout; all transforms within q_idx)
prep_panel <- function(dt) {
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                  bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe + b_s2[["op"]] * op +
                    b_s2[["inv"]] * inv + b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, cov_v := asinh(numest)]
  dt[, `:=`(delta_s2 = delta_raw - sum(ipw * delta_raw) / sum(ipw),
            lme_z    = lme - sum(ipw * lme) / sum(ipw),
            cov_z    = cov_v - sum(ipw * cov_v) / sum(ipw)), by = q_idx]
  fs <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)),
           by = .(f, q_idx)]
  dt[, N_univ := sum(ipw), by = .(f, q_idx)]
  dt <- dt[fs, on = .(f, q_idx), nomatch = NULL][N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  # Incumbent outcome with the waking state revealed by trading (B04): 1 = exit (awake),
  # 2 = kept and re-traded (awake), 3 = kept untouched relative to fund scaling (asleep),
  # 0 = kept, share change unobserved (marginal likelihood). Entry rows: 0.
  dt[, caseR := 0L]
  dt[D_l1 == 1L & D == 0L, caseR := 1L]
  dt[D_l1 == 1L & D == 1L & !is.na(rel), caseR := fifelse(abs(rel) >= TRADE_TOL, 2L, 3L)]
  dt[, rel := NULL]
  dt[, c("lme_hat", "delta_raw", "cov_v", "bar_lme", "bar_lbe", "bar_op", "bar_beta",
         "lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky", "numest") := NULL]
  dt
}
# Arrays split into unheld (E) and incumbent (R) rows
make_arrays <- function(dt) {
  e <- dt$D_l1 == 0L; r <- !e
  list(fE = dt$f[e], DE = dt$D[e], wE = dt$ipw[e],
       XqE = cbind(1, dt$slot_logit[e], dt$delta_s2[e]),
       XphiB = cbind(1, dt$D_fk0[e], dt$style_dist[e], dt$lme_z[e]),
       covE = dt$cov_z[e],
       fR = dt$f[r], DR = dt$D[r], wR = dt$ipw[r],
       XqR = cbind(1, dt$slot_logit[r], dt$delta_s2[r], 1),
       Xmu = cbind(1, dt$delta_s2[r], dt$style_dist[r]),
       XqRx = cbind(dt$delta_s2[r], dt$D_fk0[r], dt$style_dist[r], dt$lme_z[r]),
       d0R = dt$D_fk0[r], lmeR = dt$lme_z[r], cR = dt$caseR[r])
}

tr <- prep_panel(tr)
write_parquet(tr[, .(f, q_idx, k, D, D_l1, ipw, D_fk0, nh_l1, N_univ, slot_logit, delta_s2, lme_z, style_dist, cov_z)],
              p_res("T07_train_panel.parquet"))
q_map <- rd(IN$q_map)[, .(q_idx = as.integer(q_idx), qtr = as.IDate(qtr))]
qlab <- function(q) { d <- q_map[match(q, q_map$q_idx), qtr]; sprintf("%dQ%d", year(d), quarter(d)) }
SAMPLE <- list(n_train_rows = nrow(tr), n_train_funds = uniqueN(tr$f), n_train_fq = uniqueN(tr[, .(f, q_idx)]),
               n_train_E = sum(tr$D_l1 == 0L), n_train_R = sum(tr$D_l1 == 1L), sum_ipw_train = sum(tr$ipw),
               train_q = qlab(range(tr$q_idx)), n_stage2_rows = n_s2[["rows"]], n_stage2_funds = n_s2[["funds"]])
A_tr <- make_arrays(tr)
W_TR <- sum(A_tr$wE) + sum(A_tr$wR)
inc_means <- tr[D_l1 == 1L, .(delta_s2 = weighted.mean(delta_s2, ipw), style_dist = weighted.mean(style_dist, ipw),
                              D_fk0 = weighted.mean(D_fk0, ipw), lme_z = weighted.mean(lme_z, ipw))]
rm(tr); gc(verbose = FALSE)
toc(sprintf("training panel prepared: %s rows (%s unheld, %s incumbent), %s funds, %s-%s",
            format(SAMPLE$n_train_rows, big.mark = ","), format(SAMPLE$n_train_E, big.mark = ","),
            format(SAMPLE$n_train_R, big.mark = ","), format(SAMPLE$n_train_funds, big.mark = ","),
            SAMPLE$train_q[1], SAMPLE$train_q[2]))

# ---- 2. Model specifications ---------------------------------------------------
G_NM   <- c("g0", "g_slot", "c_s2", "s_cost")
PSI_NM <- c("psi0", "psi_Dfk0", "psi_style_dist", "psi_lme")
TAU_NM <- c("tau0", "tau_delta", "tau_style_dist")
RX_NM  <- c("cR_delta_diff", "rx_Dfk0", "rx_style_dist", "rx_lme")   # M4-Rich: incumbent covariates in qR (as M1-Rich)
mk_spec <- function(phi, mu, rich = FALSE, rx_cols = 1:4) {
  psi <- if (is.null(phi)) character(0) else c(PSI_NM, switch(phi, base = NULL, del = "psi_del", cov = "psi_cov"))
  nm  <- c(G_NM, psi, if (mu) TAU_NM, if (rich) RX_NM[rx_cols])
  list(phi = phi, has_phi = !is.null(phi), has_mu = mu, rich = rich, rx_cols = rx_cols, names = nm, K = length(nm),
       i_psi = if (length(psi)) 4L + seq_along(psi) else integer(0),
       i_tau = if (mu) 4L + length(psi) + 1:3 else integer(0),
       i_rx  = if (rich) 4L + length(psi) + 3L * mu + seq_along(rx_cols) else integer(0))
}
SPECS <- list(M1 = mk_spec(NULL, FALSE), M2 = mk_spec(NULL, TRUE), M3 = mk_spec("base", FALSE),
              M4 = mk_spec("base", TRUE), `M4-PrefDep` = mk_spec("del", TRUE), `M4-IBES` = mk_spec("cov", TRUE),
              `M4-Rich` = mk_spec("base", TRUE, rich = TRUE),
              `M4-RichX` = mk_spec("base", TRUE, rich = TRUE, rx_cols = 1:3))   # keeps the size exclusion
xphi <- function(A, sp) switch(sp$phi, base = A$XphiB, del = cbind(A$XphiB, A$XqE[, 3]), cov = cbind(A$XphiB, A$covE))

# Starting values: old estimates (inits only), else neutral defaults
st_def <- list(M1 = c(-5, 0.25, 2.4, 6.9), M2 = c(-4.8, 0.45, 3.9, 4.3, -1.8, 0.9, 0.2),
               M3 = c(-2.5, 0.23, 0.73, 4.9, -1.7, 1.7, -0.67, 0.6),
               M4 = c(-1.75, 0.5, 0.29, 1.19, -1.54, 2.04, -0.73, 0.71, -1.61, -0.89, 0.07),
               `M4-PrefDep` = c(-1.5, 0.5, 0.28, 1.2, -2.0, 2.0, -0.7, 0.7, 0.0, -1.8, -0.9, 0.0),
               `M4-IBES` = c(-1.14, 0.53, -0.27, 0.16, -2.2, 1.62, -0.66, 0.69, 0.35, -1.67, -0.96, 0.07))
st_old <- list(M1 = OLD$B$fit_m1$par, M2 = OLD$B$fit_m2$par, M3 = OLD$B$fit_m3$par, M4 = OLD$B$fit_m4$par,
               `M4-PrefDep` = OLD$L$m4_prefdep$par, `M4-IBES` = OLD$I$fit$par)
start_for <- function(m) {
  if (m %in% c("M4-Rich", "M4-RichX")) return(c(unname(FITS[["M4"]]$par), numeric(length(SPECS[[m]]$rx_cols))))
  s <- unname(as.numeric(st_old[[m]]))
  if (length(s) != SPECS[[m]]$K || any(!is.finite(s))) s <- st_def[[m]]
  s
}

# ---- 3. Likelihood, analytic gradient, clustered scores ------------------------
# Total ipw-weighted log likelihood (positive) and its gradient. Xphi is the phi
# design of the model (precomputed once per model on the training panel).
ll_struct <- function(par, sp, A, Xphi, grad = FALSE, scores = FALSE) {
  qE  <- plogis(drop(A$XqE %*% par[1:3]))
  phi <- if (sp$has_phi) plogis(drop(Xphi %*% par[sp$i_psi])) else 1
  pE  <- clip(phi * qE)
  etq <- drop(A$XqR %*% par[1:4])
  if (sp$rich) etq <- etq + drop(A$XqRx[, sp$rx_cols, drop = FALSE] %*% par[sp$i_rx])
  qR  <- plogis(etq)
  etm <- if (sp$has_mu) drop(A$Xmu %*% par[sp$i_tau]) else NULL
  mu  <- if (sp$has_mu) plogis(etm) else 1
  pR  <- clip(1 - mu * (1 - qR))
  LLE <- sum(A$wE * (A$DE * log(pE) + (1 - A$DE) * log1p(-pE)))
  rR  <- A$wR * (A$DR / pR - (1 - A$DR) / (1 - pR))
  dRq <- rR * mu * qR * (1 - qR)
  dRm <- if (sp$has_mu) rR * (qR - 1) * mu * (1 - mu) else NULL
  if (sp$has_mu && USE_TRADES) {
    # waking state observed: exit and re-traded rows are awake, untouched rows asleep
    lmu <- plogis(etm, log.p = TRUE); l1mu <- plogis(-etm, log.p = TRUE)
    lq  <- plogis(etq, log.p = TRUE); l1q  <- plogis(-etq, log.p = TRUE)
    cR  <- A$cR
    llR <- ifelse(cR == 1L, lmu + l1q, ifelse(cR == 2L, lmu + lq, ifelse(cR == 3L, l1mu,
                  A$DR * log(pR) + (1 - A$DR) * log1p(-pR))))
    LL  <- LLE + sum(A$wR * llR)
    dRq <- ifelse(cR == 1L, -A$wR * qR, ifelse(cR == 2L, A$wR * (1 - qR), ifelse(cR == 3L, 0, dRq)))
    dRm <- ifelse(cR == 1L | cR == 2L, A$wR * (1 - mu), ifelse(cR == 3L, -A$wR * mu, dRm))
  } else {
    LL <- LLE + sum(A$wR * (A$DR * log(pR) + (1 - A$DR) * log1p(-pR)))
  }
  if (!grad && !scores) return(LL)
  rE  <- A$wE * (A$DE / pE - (1 - A$DE) / (1 - pE))
  dEq <- rE * phi * qE * (1 - qE)
  dEp <- if (sp$has_phi) rE * qE * phi * (1 - phi) else NULL
  if (scores) {   # per-fund score sums (G x K)
    SE <- matrix(0, length(dEq), sp$K); SR <- matrix(0, length(dRq), sp$K)
    SE[, 1:3] <- A$XqE * dEq; SR[, 1:4] <- A$XqR * dRq
    if (sp$has_phi) SE[, sp$i_psi] <- Xphi * dEp
    if (sp$has_mu)  SR[, sp$i_tau] <- A$Xmu * dRm
    if (sp$rich)    SR[, sp$i_rx]  <- A$XqRx[, sp$rx_cols, drop = FALSE] * dRq
    return(rowsum(rbind(SE, SR), c(A$fE, A$fR)))
  }
  g <- numeric(sp$K)
  g[1:3] <- drop(crossprod(A$XqE, dEq))
  g[1:4] <- g[1:4] + drop(crossprod(A$XqR, dRq))
  if (sp$has_phi) g[sp$i_psi] <- drop(crossprod(Xphi, dEp))
  if (sp$has_mu)  g[sp$i_tau] <- drop(crossprod(A$Xmu, dRm))
  if (sp$rich)    g[sp$i_rx]  <- drop(crossprod(A$XqRx[, sp$rx_cols, drop = FALSE], dRq))
  list(LL = LL, g = g)
}
hess_fd <- function(gfun, par) {
  K <- length(par); H <- matrix(0, K, K)
  for (j in seq_len(K)) {
    h <- 1e-5 * max(1, abs(par[j])); e <- replace(numeric(K), j, h)
    H[, j] <- (gfun(par + e) - gfun(par - e)) / (2 * h)
  }
  0.5 * (H + t(H))
}
# Newton maximizer with Levenberg damping, Armijo line search and one BFGS fallback.
# llfun(par) -> LL; gfun(par) -> gradient; hfun(par) -> Hessian of LL.
newton_max <- function(par, llfun, gfun, hfun, label, max_it = 60L, tol = 1e-4, tol_stall = 1e-2) {
  used_bfgs <- FALSE; counts <- 0L; status <- "max_it"; dec <- NA_real_; H <- NULL
  for (it in seq_len(max_it)) {
    counts <- counts + 1L
    g <- gfun(par); H <- hfun(par); A <- -H
    ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
    pd <- min(ev) > 1e-10 * max(abs(ev))
    Ad <- if (pd) A else A + diag(abs(min(ev)) + 1e-4 * max(abs(ev)), length(par))
    step <- solve(Ad, g); dec <- sum(g * step); LL0 <- llfun(par)
    cat(sprintf("  [%s] it %2d  LL = %.4f  decrement = %.3e  PD = %s\n", label, it, LL0, dec, pd))
    if (pd && dec < tol) { status <- "converged"; break }
    t <- 1; ok <- FALSE
    while (t > 1e-10) {
      LL1 <- llfun(par + t * step)
      if (is.finite(LL1) && LL1 >= LL0 + 1e-4 * t * dec) { ok <- TRUE; break }
      t <- t / 2
    }
    if (!ok) {
      if (pd && dec < tol_stall) { status <- "converged_stall"; break }
      if (used_bfgs) { status <- "line_search_failed"; break }
      cat(sprintf("  [%s] line search failed (dec %.3e); BFGS fallback\n", label, dec))
      W <- abs(LL0) + 1
      o <- optim(par, function(p) -llfun(p) / W, function(p) -gfun(p) / W, method = "BFGS",
                 control = list(maxit = 5000L, reltol = 1e-14))
      par <- o$par; used_bfgs <- TRUE; next
    }
    par <- par + t * step
  }
  if (status == "max_it" || is.null(H)) H <- hfun(par)
  ev <- eigen(-H, symmetric = TRUE, only.values = TRUE)$values
  conv <- as.integer(!(status %in% c("converged", "converged_stall") && min(ev) > 0))
  list(par = par, H = H, convergence = conv, message = status, newton_dec = dec, counts = counts,
       used_bfgs = used_bfgs, min_eig = min(ev))
}
clust_vcov <- function(H, Gf) {
  nG <- nrow(Gf); Ainv <- solve(-H)
  (nG / (nG - 1)) * Ainv %*% crossprod(Gf) %*% Ainv
}

# ---- 4. Fit the six structural models -----------------------------------------
FITS <- list()
for (m in names(SPECS)) {
  sp <- SPECS[[m]]
  Xphi <- if (sp$has_phi) xphi(A_tr, sp) else NULL
  llf <- function(p) ll_struct(p, sp, A_tr, Xphi)
  gf  <- function(p) ll_struct(p, sp, A_tr, Xphi, grad = TRUE)$g
  hf  <- function(p) hess_fd(gf, p)
  cat(sprintf("Fitting %s (%d params)\n", m, sp$K))
  nt <- newton_max(start_for(m), llf, gf, hf, m)
  Gf <- ll_struct(nt$par, sp, A_tr, Xphi, scores = TRUE)
  V  <- clust_vcov(nt$H, Gf)
  par <- setNames(nt$par, sp$names); dimnames(V) <- list(sp$names, sp$names)
  LLtr <- llf(nt$par)
  FITS[[m]] <- list(par = par, se = setNames(sqrt(pmax(diag(V), 0)), sp$names), vcov = V,
                    convergence = nt$convergence, message = nt$message, newton_dec = nt$newton_dec,
                    counts = nt$counts, used_bfgs = nt$used_bfgs, min_eig_info = nt$min_eig,
                    n_par = sp$K, ll_train = LLtr, nll_train = -LLtr / W_TR, n_clusters = nrow(Gf))
  rm(Xphi, Gf); gc(verbose = FALSE)
  toc(sprintf("%s: conv = %d (%s), s = %.3f (%.3f), c = %.3f (%.3f)", m, nt$convergence, nt$message,
              par[["s_cost"]], FITS[[m]]$se[["s_cost"]], par[["c_s2"]], FITS[[m]]$se[["c_s2"]]))
}

# ---- 5. M1-Rich: weighted logit, Newton/IRLS ------------------------------------
RICH_NM <- c("(Intercept)", "slot_logit", "delta_s2", "D_l1", "D_fk0", "style_dist", "lme_z",
             "delta_s2:D_l1", "D_l1:style_dist", "D_l1:D_fk0", "D_l1:lme_z")
rich_X <- function(A) {
  nE <- length(A$DE); nR <- length(A$DR); z <- numeric(nE)
  sR <- A$XqR[, 2]; dR <- A$XqR[, 3]; distR <- A$Xmu[, 3]
  rbind(cbind(1, A$XqE[, 2], A$XqE[, 3], z, A$XphiB[, 2], A$XphiB[, 3], A$XphiB[, 4], z, z, z, z),
        cbind(1, sR, dR, 1, A$d0R, distR, A$lmeR, dR, distR, A$d0R, A$lmeR))
}
X_r <- rich_X(A_tr); D_r <- c(A_tr$DE, A_tr$DR); w_r <- c(A_tr$wE, A_tr$wR); f_r <- c(A_tr$fE, A_tr$fR)
ll_rich <- function(b) { p <- clip(plogis(drop(X_r %*% b))); sum(w_r * (D_r * log(p) + (1 - D_r) * log1p(-p))) }
b_r <- unname(as.numeric(OLD$R$m1_rich_coef))
if (length(b_r) != 11L || any(!is.finite(b_r))) b_r <- c(qlogis(weighted.mean(D_r, w_r)), rep(0, 10))
rich_status <- "max_it"; rich_dec <- NA_real_
for (it in 1:100) {
  p <- plogis(drop(X_r %*% b_r))
  g <- drop(crossprod(X_r, w_r * (D_r - p)))
  Info <- crossprod(X_r, X_r * (w_r * p * (1 - p)))
  step <- solve(Info, g); rich_dec <- sum(g * step)
  cat(sprintf("  [M1-Rich] it %2d  LL = %.4f  decrement = %.3e\n", it, ll_rich(b_r), rich_dec))
  if (rich_dec < 1e-4) { rich_status <- "converged"; break }
  LL0 <- ll_rich(b_r); t <- 1
  while (t > 1e-10 && ll_rich(b_r + t * step) < LL0 + 1e-4 * t * rich_dec) t <- t / 2
  if (t <= 1e-10) { rich_status <- if (rich_dec < 1e-2) "converged_stall" else "line_search_failed"; break }
  b_r <- b_r + t * step
}
p <- plogis(drop(X_r %*% b_r))
Info <- crossprod(X_r, X_r * (w_r * p * (1 - p)))
Gf_r <- rowsum(X_r * (w_r * (D_r - p)), f_r)
V_r  <- clust_vcov(-Info, Gf_r)
names(b_r) <- RICH_NM; dimnames(V_r) <- list(RICH_NM, RICH_NM)
c_vec <- setNames(numeric(11), RICH_NM)
c_vec[c("D_l1", "delta_s2:D_l1", "D_l1:style_dist", "D_l1:D_fk0", "D_l1:lme_z")] <-
  c(1, inc_means$delta_s2, inc_means$style_dist, inc_means$D_fk0, inc_means$lme_z)
s_eff_rich <- sum(c_vec * b_r); se_s_eff_rich <- sqrt(drop(t(c_vec) %*% V_r %*% c_vec))
LL_r <- ll_rich(b_r)
FITS[["M1-Rich"]] <- list(par = b_r, se = setNames(sqrt(pmax(diag(V_r), 0)), RICH_NM), vcov = V_r,
                          convergence = as.integer(!(rich_status %in% c("converged", "converged_stall"))),
                          message = rich_status, newton_dec = rich_dec, n_par = 11L,
                          ll_train = LL_r, nll_train = -LL_r / W_TR, n_clusters = nrow(Gf_r),
                          s_eff = s_eff_rich, se_s_eff = se_s_eff_rich, c_vec_s_eff = c_vec)
rm(X_r, D_r, w_r, f_r, p, Gf_r); gc(verbose = FALSE)
toc(sprintf("M1-Rich: conv = %d (%s), s_eff = %.3f (%.3f), raw D_l1 = %.3f",
            FITS[["M1-Rich"]]$convergence, rich_status, s_eff_rich, se_s_eff_rich, b_r[["D_l1"]]))
rm(A_tr); gc(verbose = FALSE)

MODELS <- c("M1", "M1-Rich", "M2", "M3", "M4", "M4-PrefDep", "M4-IBES", "M4-Rich", "M4-RichX")
conv_vec <- sapply(MODELS, function(m) FITS[[m]]$convergence)
if (any(conv_vec != 0L)) {
  saveRDS(list(models = FITS, b_s2 = b_s2, bf_tr = bf_tr, sample = SAMPLE), p_res(sprintf("%s_NOTCONVERGED.rds", EX)))
  stop("Not converged: ", paste(MODELS[conv_vec != 0L], collapse = ", "),
       ". Fits saved to ", p_res(sprintf("%s_NOTCONVERGED.rds", EX)))
}

# ---- 6. Holdout evaluation, streamed one quarter at a time ---------------------
# Per-model predictions on arrays A (unheld rows E, incumbents R)
predict_model <- function(m, A) {
  if (m == "M1-Rich") {
    b <- FITS[[m]]$par
    pE <- clip(plogis(b[[1]] + b[[2]] * A$XqE[, 2] + b[[3]] * A$XqE[, 3] + b[[5]] * A$XphiB[, 2] +
                      b[[6]] * A$XphiB[, 3] + b[[7]] * A$XphiB[, 4]))
    pR <- clip(plogis(b[[1]] + b[[4]] + b[[2]] * A$XqR[, 2] + (b[[3]] + b[[8]]) * A$XqR[, 3] +
                      (b[[5]] + b[[10]]) * A$d0R + (b[[6]] + b[[9]]) * A$Xmu[, 3] + (b[[7]] + b[[11]]) * A$lmeR))
    return(list(pE = pE, pR = pR, phi = NULL, mu = NULL, Xphi = NULL))
  }
  sp <- SPECS[[m]]; par <- unname(FITS[[m]]$par)
  Xphi <- if (sp$has_phi) xphi(A, sp) else NULL
  qE  <- plogis(drop(A$XqE %*% par[1:3]))
  phi <- if (sp$has_phi) plogis(drop(Xphi %*% par[sp$i_psi])) else NULL
  qR  <- plogis(drop(A$XqR %*% par[1:4]) + if (sp$rich) drop(A$XqRx[, sp$rx_cols, drop = FALSE] %*% par[sp$i_rx]) else 0)
  mu  <- if (sp$has_mu) plogis(drop(A$Xmu %*% par[sp$i_tau])) else NULL
  list(pE = clip(if (is.null(phi)) qE else phi * qE), pR = clip(if (is.null(mu)) qR else 1 - mu * (1 - qR)),
       phi = phi, mu = mu, Xphi = Xphi)
}
gsum <- function(x, g, nb) { out <- numeric(nb); if (length(x)) { s <- rowsum(x, g); out[as.integer(rownames(s))] <- s[, 1] }; out }
# Average-tie rank of p within integer groups g (vectorized)
rank_in_group <- function(g, p) {
  o <- order(g, p); gs <- g[o]; ps <- p[o]; n <- length(o); pos <- seq_len(n)
  newg <- c(TRUE, gs[-1L] != gs[-n])
  r <- pos - cummax(ifelse(newg, pos, 0L)) + 1L
  tb <- cumsum(newg | c(TRUE, ps[-1L] != ps[-n]))
  ra <- (rowsum(as.numeric(r), tb)[, 1] / tabulate(tb))[tb]
  out <- numeric(n); out[o] <- ra; out
}
acc0 <- function(K) list(sllE = 0, sllR = 0, nE = 0, nR = 0, sbr = 0, sphi = 0, smu = 0, sC = 0, nFQ = 0,
                         s_top = 0, s_rk = 0, n_el = 0, gphi = numeric(K), gmu = numeric(K))
ACC <- setNames(lapply(MODELS, function(m) acc0(FITS[[m]]$n_par)), MODELS)
FUND_LL <- list(); TE_N <- 0; TE_F <- integer(0); TE_FQ <- 0; TE_UNHELD <- 0

q_te <- rd_sql(sprintf("SELECT DISTINCT CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s') ORDER BY 1", IN$mf_test))$q_idx
for (qq in q_te) {
  te <- prep_panel(load_s1(IN$mf_test, has_ipw = FALSE, where = sprintf("t.q_idx = %d", qq)))
  if (!nrow(te)) next
  TE_N <- TE_N + nrow(te); TE_F <- union(TE_F, unique(te$f)); TE_FQ <- TE_FQ + uniqueN(te$f)
  A <- make_arrays(te); rm(te)
  uf <- sort(unique(c(A$fE, A$fR))); gE <- match(A$fE, uf); gR <- match(A$fR, uf); nb <- length(uf)
  nGE <- tabulate(gE, nb); entE <- A$DE == 1L; nEnt <- tabulate(gE[entE], nb)
  elig <- nEnt > 0 & nGE > 10
  TE_UNHELD <- TE_UNHELD + sum(nGE)
  fl <- data.table(f = uf)
  for (m in MODELS) {
    pr <- predict_model(m, A); a <- ACC[[m]]
    llE <- A$DE * log(pr$pE) + (1 - A$DE) * log1p(-pr$pE)
    llR <- A$DR * log(pr$pR) + (1 - A$DR) * log1p(-pr$pR)
    a$sllE <- a$sllE + sum(llE); a$sllR <- a$sllR + sum(llR)
    a$nE <- a$nE + length(llE); a$nR <- a$nR + length(llR)
    a$sbr <- a$sbr + sum((A$DE - pr$pE)^2) + sum((A$DR - pr$pR)^2)
    set(fl, j = m, value = gsum(llE, gE, nb) + gsum(llR, gR, nb))
    # consideration and waking probabilities, delta-method gradient sums
    sp <- SPECS[[m]]
    if (!is.null(pr$phi)) {
      a$sphi <- a$sphi + sum(pr$phi); cfq <- gsum(pr$phi, gE, nb)
      a$gphi[sp$i_psi] <- a$gphi[sp$i_psi] + drop(crossprod(pr$Xphi, pr$phi * (1 - pr$phi)))
    } else { a$sphi <- a$sphi + length(llE); cfq <- as.numeric(nGE) }
    a$sC <- a$sC + sum(cfq[nGE > 0]); a$nFQ <- a$nFQ + sum(nGE > 0)
    if (!is.null(pr$mu)) {
      a$smu <- a$smu + sum(pr$mu)
      a$gmu[sp$i_tau] <- a$gmu[sp$i_tau] + drop(crossprod(A$Xmu, pr$mu * (1 - pr$mu)))
    } else a$smu <- a$smu + length(llR)
    # entry ranking among each fund-quarter's unheld rows
    rk <- rank_in_group(gE, pr$pE) / nGE[gE]
    s_rk <- gsum(rk[entE], gE[entE], nb); s_hit <- gsum(as.numeric(rk[entE] >= 0.90), gE[entE], nb)
    a$s_rk <- a$s_rk + sum(s_rk[elig] / nEnt[elig]); a$s_top <- a$s_top + sum(s_hit[elig] / nEnt[elig])
    a$n_el <- a$n_el + sum(elig)
    ACC[[m]] <- a
  }
  FUND_LL[[length(FUND_LL) + 1L]] <- fl
  rm(A); gc(verbose = FALSE)
  toc(sprintf("holdout quarter %s done (%s rows so far)", qlab(qq), format(TE_N, big.mark = ",")))
}
fund_ll <- rbindlist(FUND_LL)[, lapply(.SD, sum), by = f]
SAMPLE <- c(SAMPLE, list(n_test_rows = TE_N, n_test_funds = length(TE_F), n_test_fq = TE_FQ,
                         test_q = qlab(range(q_te)), mean_unheld_peers = TE_UNHELD / TE_FQ))

# ---- 7. Assemble metrics, SEs, Vuong statistics ---------------------------------
for (m in MODELS) {
  a <- ACC[[m]]; F_ <- FITS[[m]]
  F_$oos <- list(ll_all = -(a$sllE + a$sllR) / (a$nE + a$nR), ll_E = -a$sllE / a$nE, ll_R = -a$sllR / a$nR,
                 brier = a$sbr / (a$nE + a$nR), ent_rk = a$s_rk / a$n_el, top10 = a$s_top / a$n_el,
                 mean_phi = a$sphi / a$nE, mean_C = a$sC / a$nFQ, mean_mu = a$smu / a$nR)
  F_$ll_test <- a$sllE + a$sllR; F_$ll_test_mean <- F_$ll_test / (a$nE + a$nR)
  F_$se_phi <- if (any(a$gphi != 0)) sqrt(drop(t(a$gphi / a$nE) %*% F_$vcov %*% (a$gphi / a$nE))) else NA_real_
  F_$se_mu  <- if (any(a$gmu != 0)) sqrt(drop(t(a$gmu / a$nR) %*% F_$vcov %*% (a$gmu / a$nR))) else NA_real_
  FITS[[m]] <- F_
}
vuong <- function(a, b) {
  d <- fund_ll[[a]] - fund_ll[[b]]; n <- length(d)
  data.table(comparison = sprintf("%s vs %s", a, b), ll_gain_pts = sum(d),
             t_cluster = mean(d) / (sd(d) / sqrt(n)), share_funds_pos = mean(d > 0), n_funds = n)
}
v_tab_all <- rbindlist(c(lapply(setdiff(MODELS, "M1"), vuong, b = "M1"),
                         lapply(setdiff(MODELS, c("M1", "M1-Rich")), vuong, b = "M1-Rich"),
                         list(vuong("M4-PrefDep", "M4"), vuong("M4-IBES", "M4"), vuong("M4-Rich", "M4"), vuong("M4-RichX", "M4"))))
v_tab <- v_tab_all[comparison %in% c("M4 vs M1", "M4 vs M1-Rich", "M4-PrefDep vs M4", "M4-IBES vs M4")]
tv <- function(a, b) v_tab_all[comparison == sprintf("%s vs %s", a, b), t_cluster]

s_of  <- function(m) if (m == "M1-Rich") FITS[[m]]$s_eff else FITS[[m]]$par[["s_cost"]]
ss_of <- function(m) if (m == "M1-Rich") FITS[[m]]$se_s_eff else FITS[[m]]$se[["s_cost"]]
c_of  <- function(m) if (m == "M1-Rich") FITS[[m]]$par[["delta_s2"]] else FITS[[m]]$par[["c_s2"]]
sc_of <- function(m) if (m == "M1-Rich") FITS[[m]]$se[["delta_s2"]] else FITS[[m]]$se[["c_s2"]]
LABEL <- c(M1 = "M1. Shared-score full consideration", `M1-Rich` = "M1-Rich. Flexible full consideration",
           M2 = "M2. Incumbent inattention (phi=1, mu<1)", M3 = "M3. Pipeline consideration (phi<1, mu=1)",
           M4 = "M4. Hybrid attentive K-slot (phi<1, mu<1)", `M4-PrefDep` = "M4-PrefDep. Hybrid + phi(delta)",
           `M4-IBES` = "M4-IBES. Hybrid + phi(IBES)",
           `M4-Rich` = "M4-Rich. Hybrid + incumbent covariates in qR (as M1-Rich)",
           `M4-RichX` = "M4-RichX. M4-Rich without size in qR (size only in phi)")
stars <- function(t) ifelse(abs(t) >= qnorm(0.995), "***", ifelse(abs(t) >= qnorm(0.975), "**", ifelse(abs(t) >= qnorm(0.95), "*", "")))
tab <- rbindlist(lapply(MODELS, function(m) {
  F_ <- FITS[[m]]; o <- F_$oos
  data.table(model = m, label = LABEL[[m]], panel = if (m %in% c("M1", "M1-Rich")) "A" else "B",
             n_par = F_$n_par, ll_all = o$ll_all, ll_E = o$ll_E, ll_R = o$ll_R, brier = o$brier,
             ent_rk = o$ent_rk, top10 = o$top10, mean_phi = o$mean_phi, mean_C = o$mean_C, mean_mu = o$mean_mu,
             s_hat = s_of(m), se_s = ss_of(m), t_s = s_of(m) / ss_of(m), stars_s = stars(s_of(m) / ss_of(m)),
             c_hat = c_of(m), se_c = sc_of(m), se_phi = F_$se_phi, se_mu = F_$se_mu,
             t_vs_M1 = if (m == "M1") NA_real_ else tv(m, "M1"),
             t_vs_M1Rich = if (m %in% c("M1", "M1-Rich")) NA_real_ else tv(m, "M1-Rich"),
             nll_train = F_$nll_train, convergence = F_$convergence, newton_dec = F_$newton_dec)
}))
print(tab[, .(model, n_par, ll_all = round(ll_all, 5), ll_E = round(ll_E, 5), ll_R = round(ll_R, 5),
              top10 = round(100 * top10, 1), phi = round(100 * mean_phi, 1), C = round(mean_C),
              s = round(s_hat, 3), se_s = round(se_s, 3), c = round(c_hat, 3), se_c = round(se_c, 3), convergence)])
print(v_tab_all)

# Old-structure elements
fit_list <- function(m) { F_ <- FITS[[m]]
  list(par = F_$par, value = F_$nll_train, counts = c(newton = F_$counts), convergence = F_$convergence,
       message = F_$message, newton_dec = F_$newton_dec) }
oos_row <- function(m) as.data.table(c(list(model = m), FITS[[m]]$oos))
oos_tab_all <- rbindlist(lapply(MODELS, oos_row))
se_rows <- tab[, .(model, s_hat, se_s, t_s, se_phi)]
c_se_tab <- tab[, .(model, c_hat, se_c, s_hat, se_s, t_c = c_hat / se_c)]
pd_ <- FITS[["M4-PrefDep"]]
res <- list(
  fit_m1 = fit_list("M1"), fit_m2 = fit_list("M2"), fit_m3 = fit_list("M3"), fit_m4 = fit_list("M4"), fit_m4_rich = fit_list("M4-Rich"), fit_m4_richx = fit_list("M4-RichX"),
  oos_tab = oos_tab_all[model %in% c("M1", "M2", "M3", "M4")], oos_tab_all = oos_tab_all,
  m1_rich_coef = FITS[["M1-Rich"]]$par, s_eff_m1_rich = s_eff_rich, se_s_eff_m1_rich = se_s_eff_rich,
  inc_means = inc_means,
  m4_prefdep = list(par = pd_$par, conv = pd_$convergence, ll_all = pd_$oos$ll_all, ll_E = pd_$oos$ll_E,
                    ll_R = pd_$oos$ll_R, top10 = pd_$oos$top10, mean_phi = pd_$oos$mean_phi, mean_mu = pd_$oos$mean_mu),
  m4_ibes = list(fit = fit_list("M4-IBES"), oos = FITS[["M4-IBES"]]$oos),
  se_rows = se_rows, v_tab = v_tab, v_tab_all = v_tab_all, c_se_tab = c_se_tab,
  models = FITS, fund_ll_test = fund_ll, b_s2 = b_s2, bf_tr = bf_tr, sample = SAMPLE, table = tab)

# ---- 8. Outputs -------------------------------------------------------------------
save_exhibit(EX, tab, res)
fwrite(v_tab_all, p_exh(sprintf("%s_vuong.csv", EX)))

f3 <- function(x) formatC(x, format = "f", digits = 3); f5 <- function(x) formatC(x, format = "f", digits = 5)
TEX_LAB <- c(M1 = "M1.\\ Shared-score full consideration", `M1-Rich` = "M1-Rich.\\ Flexible full consideration",
             M2 = "M2.\\ Incumbent inattention ($\\phi{=}1, \\mu{<}1$)", M3 = "M3.\\ Pipeline consideration ($\\phi{<}1, \\mu{=}1$)",
             M4 = "M4.\\ Hybrid attentive $K$-slot ($\\phi{<}1, \\mu{<}1$)",
             `M4-PrefDep` = "M4-PrefDep.\\ Hybrid + $\\phi(\\hat{\\delta}_{kt})$", `M4-IBES` = "M4-IBES.\\ Hybrid + $\\phi(\\mathrm{IBES})$")
tex_row <- function(r) sprintf("%s & $%d$ & $%s$ & $%s$ & $%s$ & $%.1f\\%%$ & $%.1f\\%%$ ($%s$) & $%s^{%s}$ $(%s)$ \\\\",
  TEX_LAB[[r$model]], r$n_par, f5(r$ll_all), f5(r$ll_E), f5(r$ll_R), 100 * r$top10, 100 * r$mean_phi,
  formatC(round(r$mean_C), format = "d", big.mark = "{,}"), f3(r$s_hat), r$stars_s, f3(r$se_s))
tex <- c("\\multicolumn{8}{@{}l}{\\textit{Panel A: Full-consideration benchmarks ($\\phi = 1,\\; \\mu = 1$)}} \\\\[2pt]",
         sapply(c("M1", "M1-Rich"), function(m) tex_row(tab[model == m])), "\\addlinespace[5pt]",
         "\\multicolumn{8}{@{}l}{\\textit{Panel B: Limited-attention models}} \\\\[2pt]",
         sapply(c("M2", "M3", "M4", "M4-PrefDep", "M4-IBES"), function(m) tex_row(tab[model == m])))
writeLines(tex, p_exh(sprintf("%s.tex", EX)))

# ---- 9. Every number the paper quotes from Table 7, with old values -------------
B_oos <- OLD$B$oos_tab; old_se <- OLD$S$se_rows; old_v <- OLD$S$v_tab; old_c <- OLD$C
old_m <- list(
  M1 = list(ll_all = og(B_oos$ll_all[1]), ll_E = og(B_oos$ll_E[1]), ll_R = og(B_oos$ll_R[1]), top10 = og(B_oos$top10[1]),
            mean_phi = 1, mean_C = og(B_oos$mean_C[1]), s = og(OLD$B$fit_m1$par[4])),
  `M1-Rich` = list(ll_all = og(OLD$R$ll_all_r), ll_E = og(OLD$R$ll_E_r), ll_R = og(OLD$R$ll_R_r), top10 = og(OLD$R$top10_r),
                   mean_phi = 1, mean_C = og(B_oos$mean_C[1]), s = og(OLD$R$s_eff_m1_rich)),
  M2 = list(ll_all = og(B_oos$ll_all[2]), ll_E = og(B_oos$ll_E[2]), ll_R = og(B_oos$ll_R[2]), top10 = og(B_oos$top10[2]),
            mean_phi = og(B_oos$mean_phi[2]), mean_C = og(B_oos$mean_C[2]), s = og(OLD$B$fit_m2$par[4])),
  M3 = list(ll_all = og(B_oos$ll_all[3]), ll_E = og(B_oos$ll_E[3]), ll_R = og(B_oos$ll_R[3]), top10 = og(B_oos$top10[3]),
            mean_phi = og(B_oos$mean_phi[3]), mean_C = og(B_oos$mean_C[3]), s = og(OLD$B$fit_m3$par[4])),
  M4 = list(ll_all = og(B_oos$ll_all[4]), ll_E = og(B_oos$ll_E[4]), ll_R = og(B_oos$ll_R[4]), top10 = og(B_oos$top10[4]),
            mean_phi = og(B_oos$mean_phi[4]), mean_C = og(B_oos$mean_C[4]), s = og(OLD$B$fit_m4$par[4])),
  `M4-PrefDep` = list(ll_all = og(OLD$L$m4_prefdep$ll_all), ll_E = og(OLD$L$m4_prefdep$ll_E), ll_R = og(OLD$L$m4_prefdep$ll_R),
                      top10 = og(OLD$L$m4_prefdep$top10), mean_phi = og(OLD$L$m4_prefdep$mean_phi), mean_C = 75,
                      s = og(OLD$L$m4_prefdep$par[4])),
  `M4-IBES` = list(ll_all = og(OLD$I$oos$ll_all), ll_E = og(OLD$I$oos$ll_E), ll_R = og(OLD$I$oos$ll_R), top10 = og(OLD$I$oos$top10),
                   mean_phi = og(OLD$I$oos$mean_phi), mean_C = og(OLD$I$oos$mean_C), s = og(OLD$I$fit$par[4])))
old_se_of <- function(m, col) og(old_se[model == m][[col]])
old_c_of  <- function(m, col) og(old_c[model == m][[col]])
key_m <- function(m) gsub("-", "", m)
nums <- list()
add <- function(key, value, old_value = NA_real_, note = "") nums[[length(nums) + 1L]] <<- data.table(key_ = key, value = as.numeric(value), old_value = as.numeric(old_value), note = note)
add("n_train_rows", SAMPLE$n_train_rows, 703947, "training rows after prep (choice-based subsample; old: 5% draw, now 80 non-entrants per fund-quarter)")
add("n_train_funds", SAMPLE$n_train_funds, 320, "training funds = fund clusters for SEs")
add("n_test_rows", SAMPLE$n_test_rows, 3559535, "holdout rows after prep (unsubsampled)")
add("n_test_funds", SAMPLE$n_test_funds, 256, "holdout funds = clusters for Vuong t")
add("mean_unheld_peers", SAMPLE$mean_unheld_peers, og(B_oos$mean_C[1]), "mean unheld peers per holdout fund-quarter (946 in caption)")
for (m in setdiff(MODELS, c("M4-Rich", "M4-RichX"))) {
  F_ <- FITS[[m]]; o <- F_$oos; om <- old_m[[m]]; k <- key_m(m)
  add(sprintf("%s_n_par", k), F_$n_par, c(M1 = 4, M1Rich = 11, M2 = 7, M3 = 8, M4 = 11, M4PrefDep = 12, M4IBES = 12)[[k]])
  add(sprintf("%s_ll_all", k), o$ll_all, om$ll_all, "OOS log-loss")
  add(sprintf("%s_ll_E", k), o$ll_E, om$ll_E, "entry log-loss")
  add(sprintf("%s_ll_R", k), o$ll_R, om$ll_R, "retention log-loss")
  add(sprintf("%s_top10", k), o$top10, om$top10, if (m == "M4-PrefDep") "old value used the 02c rank(-p)<=0.10 definition" else "top-decile entry hit rate")
  add(sprintf("%s_mean_phi", k), o$mean_phi, om$mean_phi)
  add(sprintf("%s_mean_C", k), o$mean_C, om$mean_C, if (m == "M4-PrefDep") "old value from paper table (not stored)" else "E|C|")
  add(sprintf("%s_s_hat", k), s_of(m), om$s,
      if (m == "M1-Rich") "s_eff incl. delta_s2:D_l1 term at mean incumbent covariates; old table 6.282 omitted that term (08 gave 6.073)" else "switching cost")
  add(sprintf("%s_se_s", k), ss_of(m), old_se_of(m, "se_s"),
      if (m == "M1-Rich") "old SE 0.090 belonged to the 6.073 estimate (08), not to the 6.282 shown" else "fund-clustered sandwich")
  add(sprintf("%s_c_hat", k), c_of(m), old_c_of(m, "c_hat"), if (m == "M1-Rich") "M1-Rich: unheld slope on delta_s2" else "conviction slope")
  add(sprintf("%s_se_c", k), sc_of(m), old_c_of(m, "se_c"))
  if (!is.na(F_$se_phi)) add(sprintf("%s_se_phi", k), F_$se_phi, old_se_of(m, "se_phi"), "delta-method SE of holdout mean phi")
  add(sprintf("%s_convergence", k), F_$convergence, c(M1 = 0, M1Rich = 0, M2 = 1, M3 = 1, M4 = 1, M4PrefDep = 1, M4IBES = 1)[[k]], "0 = converged")
}
for (mm in c("M4-Rich", "M4-RichX")) { kk <- key_m(mm)
  for (v in c("ll_all", "ll_E", "ll_R", "top10", "mean_phi", "mean_mu")) add(sprintf("%s_%s", kk, v), FITS[[mm]]$oos[[v]], NA, "new model, no old counterpart")
  for (v in names(FITS[[mm]]$par)) add(sprintf("%s_par_%s", kk, v), FITS[[mm]]$par[[v]], NA, sprintf("SE %.4f", FITS[[mm]]$se[[v]]))
  add(sprintf("%s_convergence", kk), FITS[[mm]]$convergence, NA, "0 = converged") }
add("M1Rich_D_l1_raw", FITS[["M1-Rich"]]$par[["D_l1"]], og(OLD$R$m1_rich_coef[["D_l1"]]), "raw D_l1 coefficient (22 reported 6.713 as s_hat)")
add("M4IBES_psi_cov", FITS[["M4-IBES"]]$par[["psi_cov"]], og(OLD$I$fit$par[9]), "IBES coverage loading in phi")
add("M4PrefDep_psi_del", FITS[["M4-PrefDep"]]$par[["psi_del"]], og(OLD$L$m4_prefdep$par[9]))
add("M4_mean_mu", FITS[["M4"]]$oos$mean_mu, og(B_oos$mean_mu[4]), "holdout mean waking probability (linear cutoff)")
old_t <- function(lbl) og(old_v[comparison == lbl, t_cluster]); old_g <- function(lbl) og(old_v[comparison == lbl, ll_gain_pts])
for (lbl in c("M4 vs M1", "M4 vs M1-Rich", "M4-PrefDep vs M4", "M4-IBES vs M4")) {
  k <- gsub(" ", "_", gsub("-", "", lbl))
  add(sprintf("t_%s", k), v_tab_all[comparison == lbl, t_cluster], old_t(lbl), "fund-clustered holdout LL-difference t")
  add(sprintf("gain_%s", k), v_tab_all[comparison == lbl, ll_gain_pts], old_g(lbl), "holdout LL points")
}
for (lbl in c("M4-Rich vs M1-Rich", "M4-Rich vs M4", "M4-Rich vs M1", "M4-RichX vs M1-Rich", "M4-RichX vs M4", "M4-RichX vs M1")) {
  k <- gsub(" ", "_", gsub("-", "", lbl))
  add(sprintf("t_%s", k), v_tab_all[comparison == lbl, t_cluster], NA, "fund-clustered holdout LL-difference t (new model)")
  add(sprintf("gain_%s", k), v_tab_all[comparison == lbl, ll_gain_pts], NA, "holdout LL points (new model)")
}
add("odds_M1", exp(s_of("M1")), exp(og(OLD$B$fit_m1$par[4])), "exp(s_hat M1): '989-fold' in intro and Section 5")
add("odds_M1Rich", exp(s_of("M1-Rich")), exp(og(OLD$R$s_eff_m1_rich)), "exp(s_hat M1-Rich): '535-fold' in intro")
add("s_cut_M4_vs_M1Rich", 1 - s_of("M4") / s_of("M1-Rich"), 1 - og(OLD$B$fit_m4$par[4]) / og(OLD$R$s_eff_m1_rich), "'cutting implied switching costs by 81%'")
save_numbers(EX, rbindlist(nums))
toc(sprintf("%s done: %s", EX, p_res(sprintf("%s.rds", EX))))
