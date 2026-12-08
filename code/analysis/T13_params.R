# ==============================================================================
# Attentive Asset Demand - exhibit T13 (Appendix Table 13, tab:app_params)
# File: code/analysis/T13_params.R
# Purpose: supplementary 13F parameters by KY19 institution type.
#   Cols (1)-(2): fixed top-1,000 exact-cutoff M4 conviction slope c (institution-
#                 clustered sandwich SE) and holdout holding rate P  -> from T08.
#   Cols (3)-(4): manager-by-manager IV-PPML, equal-weighted share of managers with
#                 b0 >= 1 and median b0, single stage (with zeros) -> Stage 2
#                 (positive holdings only)                           -> from T06.
#   Cols (5)-(6): recent-holdings universe U_11q: linear-cutoff hybrid M4 mean
#                 screening phi and waking mu on the 2017-2023 holdout, and the
#                 institution-clustered out-of-sample (Vuong-type) t of M4 against
#                 the 10-parameter M1-Rich                           -> estimated here.
#   Also (text of Section 5.3, untabulated): active mutual funds split at the
#   median pre-2017 exit rate, linear-cutoff M1 vs M4 fitted separately per group
#   (mean phi and mu on the holdout), and a raw 13F turnover diagnostic by type.
# Port of:
#   - Cols (5)-(6): the U_11q M4 of code/04_13f_scaling_prop4_and_m4.R Part B (old
#     out/section53_13f_m4.csv: mean_phi, mean_mu, the numbers printed in the
#     paper) and the M1-Rich Vuong test of code/22_m3_c_ses_and_13f_m1rich.R
#     Part B (old out/m3_table7_13f_m1rich_vuong.csv: t_vs_m1r). The two old
#     scripts fitted the same 10-parameter M4 on two different random samples;
#     here ONE fit on all institutions gives phi, mu and both t statistics.
#   - Turnover split and 13F turnover: code/09_attention_heterogeneity_validation.R
#     Checks 1-2. Check 3 of script 09 only printed res_05_counterfactuals.rds
#     (from the dead script 05; its phi/mu were copies of script 04's U_11q
#     estimates); it feeds no number in the paper and is not ported.
#   - Cols (1)-(2) are read from T08; cols (3)-(4) from T06 (port of script 17).
# Inputs:
#   p_res("T08_13f_m4.rds")  $f13 (c_m4, se_c, hold_rate) - required.
#   p_res("T06_prop4.rds")   manager-level IV-PPML summary - required. Expected:
#       element $mgr_sum, a data.table with one row per type and columns
#       type, n_mgr, ew_1s_ge1, ew_s2_ge1, med_1s_ppml, med_s2_ppml (percent for
#       ew_*; same columns as the old out/m6_manager_level_iv_ppml.csv). If the
#       element has another name, any list element with these columns is used;
#       otherwise the script stops with a message.
#   p_res("T07_oos_hybrid.rds") $fit_m4$par (11-parameter linear-cutoff MF M4,
#       old res_approach_B.rds) - optional, starting values for the MF split only.
#   IN$f13_panel (own 12-quarter universe, B02 section 4), IN$f13_holdings
#   (Stage-2 IV sample), IN$mf_stage2, IN$mf_train, IN$mf_test.
# Outputs: AAD_WORK/results/T13_params.rds, out/exhibits/T13_params.csv,
#   out/exhibits/T13_params.tex (body rows), out/exhibits/T13_params_numbers.csv.
# rds structure:
#   $table     data.table, one row per type: type, type_name, c_m4, se_c, t_c,
#              hold_rate, n_mgr, ew_1s_ge1, ew_s2_ge1, med_1s_ppml, med_s2_ppml,
#              u11_phi, u11_mu, u11_t_m1r.
#   $u11       data.table, one row per type (columns of old section53_13f_m4.csv
#              and m3_table7_13f_m1rich_vuong.csv): type, type_name, n_inst_tr,
#              n_inst_te, n_tr, W_tr, N_te, ll_m1, ll_m1r, ll_m4 (= oos_ll_*),
#              gain_vs_m1, t_vs_m1, gain_vs_m1r, t_vs_m1r, mean_phi, mean_mu,
#              c_s2, s_m4, s_m1, conv_m1, conv_m1r, conv_m4.
#   $u11_fits  list by type: b_s2, par_m1 (g0, g_sl, c, s), coef_m1r (feglm),
#              par_m4 (g0, g_sl, c, s, psi0, psi_ds, psi_lm, tau0, tau_dl, tau_ds),
#              optimizer diagnostics.
#   $mf_split  data.table (old res_09$mf_split columns): group, n_tr_funds,
#              n_te_funds, n_te_rows, exit_rate_tr, ll_m1, ll_m4, ll_gain, mean_phi,
#              mean_mu, s_m1, s_m4, conv_m1, conv_m4; plus $mf_split_fits.
#   $type_turn data.table: 13F quarterly exit rates by type (script 09 Check 1).
#   $design    list of settings.
# Changes vs the old scripts:
#   - Revealed waking (2026-12-05): both M4 likelihoods (13F U_11q and the MF
#     turnover split) use the B04 incumbent cases exit / re-traded / untouched, as
#     T07, S47 and T08 do; the old hold/exit-only likelihood identifies only
#     mu (1 - qR). Holdout log-loss stays on marginal hold/exit.
#   - U_11q: ALL institutions (old 04 and 22: top 60 by AUM + 60 random per type,
#     at least 4 sampled training quarters); ALL quarters (old: every second
#     quarter in training and holdout); training non-entrants from the builder's
#     choice-based subsample (cb_keep, 80 per inst-quarter, ipw) instead of a 25%
#     runif draw; holdout unsubsampled and streamed by quarter.
#   - U_11q centring of delta and lme_z: ipw-weighted quarter means in training
#     (old: unweighted means of the subsampled rows for lme_z), plain quarter
#     means on the holdout (as before).
#   - Optimizers: BFGS maxit 5000 (old M4: 120 iterations, M1: 100), convergence
#     codes stored, script stops after saving if any fit did not converge.
#     M1-Rich by fixest::feglm (old: glm), convergence status stored.
#   - The old institution Bayesian bootstrap SEs of phi/mu (script 04, B = 15)
#     are not reported in Table 13 and are dropped.
#   - MF split: all eligible funds (old: 327 sampled funds), builder training
#     subsample and unsubsampled holdout (streamed by quarter); analytic M1
#     gradient; maxit raised (old M1: optim BFGS with numerical gradient, maxit 200).
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
EX <- "T13_params"
set.seed(SEED_AAD)
tic()
Q_TR_FIRST <- 2005L * 4L + 1L; Q_TR_LAST <- 2016L * 4L + 4L
Q_TE_FIRST <- 2017L * 4L + 1L; Q_TE_LAST <- 2023L * 4L + 4L
OPTIM_CTRL <- list(maxit = 5000L, reltol = 1e-12)
# Revealed waking (B04, as in T07/S47/T08): incumbent case 1 = exit, 2 = kept and
# re-traded (|rel| >= TRADE_TOL), 3 = kept untouched, 0 = kept with no share data
# (marginal). Returns per-row log-likelihood and its derivatives with respect to the
# mu index (s_mu) and the qR index (s_q).
case_of <- function(D, rel) {
  cr <- integer(length(D)); cr[D == 0] <- 1L
  kt <- D == 1 & !is.na(rel); cr[kt] <- ifelse(abs(rel[kt]) >= TRADE_TOL, 2L, 3L); cr
}
inc_ll <- function(cr, mu, qR) {
  eps <- 1e-12
  pm <- pmin(pmax((1 - mu) + mu * qR, eps), 1 - eps)
  ll <- numeric(length(cr)); s_mu <- ll; s_q <- ll
  i1 <- cr == 1L; i2 <- cr == 2L; i3 <- cr == 3L; i0 <- cr == 0L
  ll[i1] <- log(pmax(mu[i1] * (1 - qR[i1]), eps)); s_mu[i1] <- 1 - mu[i1]; s_q[i1] <- -qR[i1]
  ll[i2] <- log(pmax(mu[i2] * qR[i2], eps));       s_mu[i2] <- 1 - mu[i2]; s_q[i2] <- 1 - qR[i2]
  ll[i3] <- log(pmax(1 - mu[i3], eps));            s_mu[i3] <- -mu[i3]
  ll[i0] <- log(pm[i0]); s_mu[i0] <- mu[i0] * (1 - mu[i0]) * (qR[i0] - 1) / pm[i0]
  s_q[i0] <- mu[i0] * qR[i0] * (1 - qR[i0]) / pm[i0]
  list(ll = ll, s_mu = s_mu, s_q = s_q)
}

# ==============================================================================
# 1. Columns (1)-(2): T08 fixed top-1,000 M4
# ==============================================================================
if (!file.exists(p_res("T08_13f_m4.rds")))
  stop("T13 needs p_res('T08_13f_m4.rds'): run code/analysis/T08_13f_m4.R first.")
t08 <- as.data.table(readRDS(p_res("T08_13f_m4.rds"))$f13)[order(type)]
stopifnot(all(c("type", "c_m4", "se_c", "hold_rate") %in% names(t08)))

# ==============================================================================
# 2. Columns (3)-(4): manager-level IV-PPML from T06
# ==============================================================================
MGR_COLS <- c("type", "n_mgr", "ew_1s_ge1", "ew_s2_ge1", "med_1s_ppml", "med_s2_ppml")
if (!file.exists(p_res("T06_prop4.rds")))
  stop("T13 needs p_res('T06_prop4.rds') with element $mgr_sum (columns ",
       paste(MGR_COLS, collapse = ", "), "): run the T06 exhibit (port of script 17) first.")
t06 <- readRDS(p_res("T06_prop4.rds"))
find_mgr <- function(x) {
  if (is.data.frame(x)) return(if (all(MGR_COLS %in% names(x))) as.data.table(x) else NULL)
  if (is.list(x)) {
    if (!is.null(x$mgr_sum) && is.data.frame(x$mgr_sum) && all(MGR_COLS %in% names(x$mgr_sum)))
      return(as.data.table(x$mgr_sum))
    for (el in x) { r <- find_mgr(el); if (!is.null(r)) return(r) }
  }
  NULL
}
mgr <- find_mgr(t06)
if (is.null(mgr) || nrow(mgr) != 6L)
  stop("T06_prop4.rds has no 6-row manager-level summary with columns ", paste(MGR_COLS, collapse = ", "),
       " (expected as $mgr_sum, same columns as the old out/m6_manager_level_iv_ppml.csv).")
mgr <- mgr[, ..MGR_COLS][order(type)]

# ==============================================================================
# 3. Columns (5)-(6): U_11q linear-cutoff M4 vs M1 and M1-Rich, all institutions
# ==============================================================================
U11_COLS <- "f, q_idx, k, D, D_l1, ipw, nh_l1, N_m AS N_u, lme, lbe, op, inv, dbe, beta, blme, blbe, bop, bbeta"
# Menu = stocks held in q-11..q-1 (predetermined); stocks held only at q enter from
# outside the menu and are excluded (they were mechanical purchases before 2026-12-06).
U11_WHERE <- "nh_l1 IS NOT NULL AND blme IS NOT NULL AND in_menu = 1 AND N_m > nh_l1 + 5"

prep_u11 <- function(dt, bs2) {
  dt[, `:=`(
    del = bs2[["fit_lme"]] * lme + bs2[["lbe"]] * lbe + bs2[["op"]] * op + bs2[["inv"]] * inv +
          bs2[["dbe"]] * dbe + bs2[["beta"]] * beta,
    style_dist = sqrt(0.5 * (lme - blme)^2 + 0.5 * (lbe - blbe)^2 + (op - bop)^2 + 0.5 * (beta - bbeta)^2),
    slot_logit = qlogis(pmin(pmax(nh_l1 / N_u, 1e-4), 1 - 1e-4)),
    D = as.integer(D), D_l1 = as.integer(D_l1))]
  dt[, `:=`(del = del - weighted.mean(del, ipw), lme_z = lme - weighted.mean(lme, ipw)), by = q_idx]
  dt[, c("lbe", "op", "inv", "dbe", "beta", "blme", "blbe", "bop", "bbeta", "nh_l1", "N_u", "lme", "k") := NULL]
  dt
}

# Linear-cutoff M1 (4p) and M4 (10p) of script 04, analytic gradients
make_lin <- function(D_E, w_E, ds_E, lm_E, dl_E, sl_E, D_R, w_R, ds_R, dl_R, sl_R, cr_R) {
  W <- sum(w_E) + sum(w_R)
  nll1 <- function(p) {
    qE <- pmin(pmax(plogis(p[1] + p[2] * sl_E + p[3] * dl_E), 1e-12), 1 - 1e-12)
    qR <- pmin(pmax(plogis(p[1] + p[2] * sl_R + p[3] * dl_R + p[4]), 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(qE) + (1 - D_E) * log(1 - qE))) + sum(w_R * (D_R * log(qR) + (1 - D_R) * log(1 - qR)))) / W
  }
  gr1 <- function(p) {
    gE <- w_E * (plogis(p[1] + p[2] * sl_E + p[3] * dl_E) - D_E) / W
    gR <- w_R * (plogis(p[1] + p[2] * sl_R + p[3] * dl_R + p[4]) - D_R) / W
    c(sum(gE) + sum(gR), sum(gE * sl_E) + sum(gR * sl_R), sum(gE * dl_E) + sum(gR * dl_R), sum(gR))
  }
  nll4 <- function(p) {
    phi <- plogis(p[5] + p[6] * ds_E + p[7] * lm_E)
    pE  <- pmin(pmax(phi * plogis(p[1] + p[2] * sl_E + p[3] * dl_E), 1e-12), 1 - 1e-12)
    mu  <- plogis(p[8] + p[9] * dl_R + p[10] * ds_R)
    lR  <- inc_ll(cr_R, mu, plogis(p[1] + p[2] * sl_R + p[3] * dl_R + p[4]))$ll
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) + sum(w_R * lR)) / W
  }
  gr4 <- function(p) {
    phi <- plogis(p[5] + p[6] * ds_E + p[7] * lm_E)
    qE  <- plogis(p[1] + p[2] * sl_E + p[3] * dl_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    rE  <- -w_E * (D_E / pE - (1 - D_E) / (1 - pE)) / W
    dEq <- rE * phi * qE * (1 - qE); dEp <- rE * qE * phi * (1 - phi)
    mu  <- plogis(p[8] + p[9] * dl_R + p[10] * ds_R)
    qR  <- plogis(p[1] + p[2] * sl_R + p[3] * dl_R + p[4])
    sR  <- inc_ll(cr_R, mu, qR)
    dRq <- -w_R * sR$s_q / W; dRm <- -w_R * sR$s_mu / W
    c(sum(dEq) + sum(dRq), sum(dEq * sl_E) + sum(dRq * sl_R), sum(dEq * dl_E) + sum(dRq * dl_R), sum(dRq),
      sum(dEp), sum(dEp * ds_E), sum(dEp * lm_E), sum(dRm), sum(dRm * dl_R), sum(dRm * ds_R))
  }
  list(nll1 = nll1, gr1 = gr1, nll4 = nll4, gr4 = gr4)
}

# Newton polish after BFGS. BFGS stops with max|grad| about 1e-7, which along a nearly
# flat direction (13F screening rates) leaves the optimum undetermined in the fourth
# digit, so last-bit noise in the build moved one printed cell. A few Newton steps with
# a Hessian from central differences of the analytic gradient (step-halving, accepted
# only if the NLL does not rise) pin the optimum down to max|grad| below 1e-10.
newton_polish <- function(o, fn, gr, max_step = 8L, tol = 1e-10) {
  x <- o$par; f <- o$value; g <- gr(x)
  for (it in seq_len(max_step)) {
    if (max(abs(g)) < tol) break
    p <- length(x); H <- matrix(0, p, p)
    for (i in seq_len(p)) {
      h <- 1e-5 * max(1, abs(x[i])); e <- replace(numeric(p), i, h)
      H[, i] <- (gr(x + e) - gr(x - e)) / (2 * h)
    }
    H <- (H + t(H)) / 2
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) < -1e-10 * max(abs(ev))) break
    # tiny ridge keeps the step defined along flat directions (singular Hessian)
    d <- tryCatch(-solve(H + diag(1e-10 * max(abs(ev)), p), g), error = function(e) NULL)
    if (is.null(d)) break
    a <- 1; ok <- FALSE
    while (a > 1e-4) {
      xn <- x + a * d; fn_ <- fn(xn)
      if (is.finite(fn_) && fn_ <= f + 1e-15) { ok <- TRUE; break }
      a <- a / 2
    }
    if (!ok) break
    x <- xn; f <- fn_; g <- gr(x)
  }
  o$par <- x; o$value <- f; o$newton_grad <- max(abs(g)); o
}

run_optim <- function(start, fn, gr, label, nms) {
  o <- optim(start, fn, gr, method = "BFGS", control = OPTIM_CTRL)
  tries <- 1L
  while (o$convergence != 0L && tries < 4L) {
    o <- optim(o$par, fn, gr, method = "BFGS", control = OPTIM_CTRL); tries <- tries + 1L
  }
  # Newton polish also after the iteration cap: BFGS can crawl along a flat ridge (a
  # boundary where only a combination of parameters is identified, e.g. U11 Pensions,
  # 2026-12-07). The fit counts as converged if the polished gradient is below 1e-8;
  # min_eig records the smallest Hessian eigenvalue so weak identification is flagged.
  capped <- o$convergence != 0L
  o <- newton_polish(o, fn, gr, max_step = if (capped) 30L else 8L)
  if (capped && o$newton_grad < 1e-8) o$convergence <- 0L
  x <- unname(o$par); p <- length(x); H <- matrix(0, p, p)
  for (i in seq_len(p)) {
    h <- 1e-5 * max(1, abs(x[i])); e <- replace(numeric(p), i, h)
    H[, i] <- (gr(x + e) - gr(x - e)) / (2 * h)
  }
  o$min_eig <- min(eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  names(o$par) <- nms
  o$tries <- tries; o$grad_max <- max(abs(gr(unname(o$par))))
  cat(sprintf("    %-8s conv=%d iter=%s tries=%d NLL=%.6f max|grad|=%.1e min_eig=%.1e%s%s%s\n", label, o$convergence,
              paste(o$counts, collapse = "/"), tries, o$value, o$grad_max, o$min_eig,
              if (capped && o$convergence == 0L) "   (converged after Newton polish at iteration cap)" else "",
              if (o$min_eig < 1e-8) "   WEAKLY IDENTIFIED: flat direction, see min_eig" else "",
              if (o$convergence != 0L) "   !!!! NOT CONVERGED" else ""))
  o
}

M1_NM <- c("g0", "g_sl", "c", "s")
M4_NM <- c("g0", "g_sl", "c", "s", "psi0", "psi_ds", "psi_lm", "tau0", "tau_dl", "tau_ds")
X_M1R <- c("slot_logit", "del", "D_l1", "style_dist", "lme_z", "x_sl1", "x_del1", "x_ds1", "x_lm1")
add_m1r_x <- function(dt) dt[, `:=`(x_sl1 = D_l1 * slot_logit, x_del1 = D_l1 * del,
                                     x_ds1 = D_l1 * style_dist, x_lm1 = D_l1 * lme_z)]
cl_t <- function(d_f) mean(d_f) / (sd(d_f) / sqrt(length(d_f)))

u11_rows <- vector("list", 6L); u11_fits <- vector("list", 6L)
for (tp in 1:6) {
  cat(sprintf("\n==== U_11q type %d %s ====\n", tp, TYPE_NAMES[tp]))
  s2 <- rd_sql(sprintf("
    SELECT f, q_idx, y_ky, lme, lbe, op, inv, dbe, beta, iv_lme_ky FROM read_parquet('%s')
    WHERE type = %d AND q_idx BETWEEN %d AND %d", IN$f13_holdings, tp, Q_TR_FIRST, Q_TR_LAST))
  s2[, fq_id := .GRP, by = .(f, q_idx)]
  bs2 <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2,
                    notes = FALSE, warn = FALSE))
  rm(s2); gc(verbose = FALSE)

  tr <- rd_sql(sprintf("SELECT t.*, pt.rel FROM (SELECT %s FROM read_parquet('%s/type=%d/*.parquet')
                        WHERE cb_keep = 1 AND is_train = 1 AND q_idx >= %d AND %s) t
                        LEFT JOIN read_parquet('%s') pt ON pt.f = t.f AND pt.q_idx = t.q_idx AND pt.k = t.k",
                       U11_COLS, IN$f13_panel, tp, Q_TR_FIRST, U11_WHERE, IN$f13_pos_trades))
  prep_u11(tr, bs2)
  iE <- which(tr$D_l1 == 0L); iR <- which(tr$D_l1 == 1L)
  ob <- make_lin(tr$D[iE], tr$ipw[iE], tr$style_dist[iE], tr$lme_z[iE], tr$del[iE], tr$slot_logit[iE],
                 tr$D[iR], tr$ipw[iR], tr$style_dist[iR], tr$del[iR], tr$slot_logit[iR],
                 case_of(tr$D[iR], tr$rel[iR]))
  cat(sprintf("    incumbent cases (weighted): exit %.1f%%, re-traded %.1f%%, untouched %.1f%%, no share data %.1f%%
",
              100 * sum(tr$ipw[iR][case_of(tr$D[iR], tr$rel[iR]) == 1L]) / sum(tr$ipw[iR]),
              100 * sum(tr$ipw[iR][case_of(tr$D[iR], tr$rel[iR]) == 2L]) / sum(tr$ipw[iR]),
              100 * sum(tr$ipw[iR][case_of(tr$D[iR], tr$rel[iR]) == 3L]) / sum(tr$ipw[iR]),
              100 * sum(tr$ipw[iR][case_of(tr$D[iR], tr$rel[iR]) == 0L]) / sum(tr$ipw[iR])))
  o1 <- run_optim(c(-1.5, 0.5, 0.2, 5.0), ob$nll1, ob$gr1, "M1", M1_NM)
  o4 <- run_optim(c(-1.5, 0.5, 0.2, 1.5, -1.5, -0.5, 0.5, -2.0, -0.5, 0.2), ob$nll4, ob$gr4, "M4", M4_NM)
  add_m1r_x(tr)
  m1r <- feglm(as.formula(paste("D ~", paste(X_M1R, collapse = " + "))), data = tr, weights = ~ipw,
               family = binomial(), notes = FALSE, warn = FALSE)
  b1r <- coef(m1r); conv_m1r <- as.integer(!isTRUE(m1r$convStatus))
  cat(sprintf("    M1-Rich  conv=%d iter=%d\n", conv_m1r, m1r$iterations))
  n_inst_tr <- uniqueN(tr$f); n_tr <- nrow(tr); W_tr <- sum(tr$ipw)
  rm(tr, ob); gc(verbose = FALSE)
  toc(sprintf("U11 type %d fits", tp))

  p1 <- unname(o1$par); p4 <- unname(o4$par)
  te_qs <- rd_sql(sprintf("SELECT DISTINCT q_idx FROM read_parquet('%s/type=%d/*.parquet')
                           WHERE is_train = 0 AND q_idx BETWEEN %d AND %d ORDER BY 1",
                          IN$f13_panel, tp, Q_TE_FIRST, Q_TE_LAST))$q_idx
  acc <- list(); dfs <- list()
  for (qq in te_qs) {
    te <- rd_sql(sprintf("SELECT %s FROM read_parquet('%s/type=%d/*.parquet') WHERE q_idx = %d AND %s",
                         U11_COLS, IN$f13_panel, tp, qq, U11_WHERE))
    if (nrow(te) == 0L) next
    te[, ipw := 1.0]
    prep_u11(te, bs2); add_m1r_x(te)
    te[, pr1 := plogis(p1[1] + p1[2] * slot_logit + p1[3] * del + p1[4] * D_l1)]
    te[, pr1r := plogis(b1r[["(Intercept)"]] + as.vector(as.matrix(.SD) %*% b1r[X_M1R])), .SDcols = X_M1R]
    te[, `:=`(phi = fifelse(D_l1 == 0L, plogis(p4[5] + p4[6] * style_dist + p4[7] * lme_z), NA_real_),
              mu  = fifelse(D_l1 == 1L, plogis(p4[8] + p4[9] * del + p4[10] * style_dist), NA_real_),
              q4  = plogis(p4[1] + p4[2] * slot_logit + p4[3] * del + p4[4] * D_l1))]
    te[, pr4 := fifelse(D_l1 == 0L, phi * q4, (1 - mu) + mu * q4)]
    llf <- function(p, D) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); D * log(p) + (1 - D) * log(1 - p) }
    te[, `:=`(ll1 = llf(pr1, D), ll1r = llf(pr1r, D), ll4 = llf(pr4, D))]
    dfs[[length(dfs) + 1L]] <- te[, .(s1 = sum(ll4 - ll1), s1r = sum(ll4 - ll1r)), by = f]
    acc[[length(acc) + 1L]] <- te[, .(q_idx = qq, n = .N, ll1 = sum(ll1), ll1r = sum(ll1r), ll4 = sum(ll4),
                                      nE = sum(D_l1 == 0L), nR = sum(D_l1 == 1L),
                                      s_phi = sum(phi, na.rm = TRUE), s_mu = sum(mu, na.rm = TRUE))]
    rm(te)
  }
  acc <- rbindlist(acc); dfs <- rbindlist(dfs)[, .(s1 = sum(s1), s1r = sum(s1r)), by = f]
  N_te <- sum(acc$n)
  u11_rows[[tp]] <- data.table(
    type = tp, type_name = TYPE_NAMES[tp], n_inst_tr = n_inst_tr, n_inst_te = nrow(dfs),
    n_tr = n_tr, W_tr = W_tr, N_te = N_te, n_q_te = nrow(acc),
    ll_m1 = -sum(acc$ll1) / N_te, ll_m1r = -sum(acc$ll1r) / N_te, ll_m4 = -sum(acc$ll4) / N_te,
    gain_vs_m1 = sum(acc$ll4) - sum(acc$ll1), t_vs_m1 = cl_t(dfs$s1),
    gain_vs_m1r = sum(acc$ll4) - sum(acc$ll1r), t_vs_m1r = cl_t(dfs$s1r),
    mean_phi = sum(acc$s_phi) / sum(acc$nE), mean_mu = sum(acc$s_mu) / sum(acc$nR),
    c_s2 = p4[3], s_m4 = p4[4], s_m1 = p1[4],
    conv_m1 = o1$convergence, conv_m1r = conv_m1r, conv_m4 = o4$convergence)
  u11_fits[[tp]] <- list(type = tp, b_s2 = bs2, par_m1 = o1$par, coef_m1r = b1r, par_m4 = o4$par,
                         opt_m1 = o1[c("value", "counts", "convergence", "tries", "grad_max")],
                         opt_m4 = o4[c("value", "counts", "convergence", "tries", "grad_max", "min_eig")],
                         m1r_iter = m1r$iterations)
  rm(m1r); gc(verbose = FALSE)
  with(u11_rows[[tp]], cat(sprintf("  %-11s N_te=%s inst=%d/%d | phi=%.1f%% mu=%.1f%% | t vs M1=%+.2f, vs M1-Rich=%+.2f\n",
                                   type_name, format(N_te, big.mark = ","), n_inst_tr, n_inst_te,
                                   100 * mean_phi, 100 * mean_mu, t_vs_m1, t_vs_m1r)))
  toc(sprintf("U11 type %d holdout", tp))
}
u11 <- rbindlist(u11_rows)

# ---- 13F quarterly turnover by type (script 09 Check 1), 2005-2017 -------------
type_turn <- rbindlist(lapply(1:6, function(tp) {
  fq <- rd_sql(sprintf("SELECT f, q_idx, 1.0 - avg(D) AS exit_rate, count(*) AS n_held_l1
                        FROM read_parquet('%s/type=%d/*.parquet')
                        WHERE D_l1 = 1 AND q_idx BETWEEN %d AND %d GROUP BY f, q_idx",
                       IN$f13_panel, tp, Q_TR_FIRST, 2017L * 4L + 4L))
  fq[, .(type = tp, type_name = TYPE_NAMES[tp], n_inst = uniqueN(f), med_nh = as.numeric(median(n_held_l1)),
         mean_exit_q = mean(exit_rate), med_exit_q = median(exit_rate))]
}))
print(type_turn)
toc("13F turnover")

# ==============================================================================
# 4. Active mutual funds split by pre-2017 turnover (script 09 Check 2)
# ==============================================================================
s2m <- rd(IN$mf_stage2, c("f", "q_idx", "is_train", "excl_event", "y_ky", "lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky"))
s2m <- s2m[is_train == 1L & excl_event == 0L]
s2m[, fq_id := .GRP, by = .(f, q_idx)]
b_s2m <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2m,
                    cluster = ~f, notes = FALSE, warn = FALSE))
rm(s2m); gc(verbose = FALSE)
MF_COLS <- c("f", "q_idx", "k", "D", "D_l1", "D_fk0", "nh_l1", "ipw", "lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky")
trm <- rd_sql(sprintf("SELECT t.*, pt.rel FROM (SELECT %s FROM read_parquet('%s')) t
  LEFT JOIN read_parquet('%s') pt ON pt.f = t.f AND pt.q_idx = t.q_idx AND pt.k = t.k",
  paste(MF_COLS, collapse = ", "), IN$mf_train, IN$mf_pos_trades))
trm <- trm[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
setorder(trm, q_idx, f, k)  # fixed row order: the Parquet build's row order is not reproducible
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = trm, weights = ~ipw, notes = FALSE))

prep_mf <- function(dt) {
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                  bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2m[["fit_lme"]] * lme_hat + b_s2m[["lbe"]] * lbe + b_s2m[["op"]] * op +
                    b_s2m[["inv"]] * inv + b_s2m[["dbe"]] * dbe + b_s2m[["beta"]] * beta]
  dt[, `:=`(delta_s2 = delta_raw - weighted.mean(delta_raw, ipw), lme_z = lme - weighted.mean(lme, ipw)), by = q_idx]
  dt[, `:=`(bar_lme  = mean(lme[D_l1 == 1L]), bar_lbe = mean(lbe[D_l1 == 1L]),
            bar_op   = mean(op[D_l1 == 1L]),  bar_beta = mean(beta[D_l1 == 1L]),
            N_univ   = sum(ipw)), by = .(f, q_idx)]
  dt <- dt[is.finite(bar_lme) & N_univ > nh_l1 + 10]
  dt[, `:=`(style_dist = sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2),
            slot_logit = qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4)),
            D = as.integer(D), D_l1 = as.integer(D_l1))]
  dt[, c("lme_hat", "delta_raw", "bar_lme", "bar_lbe", "bar_op", "bar_beta", "N_univ", "lbe", "op", "inv",
         "dbe", "beta", "iv_lme_ky", "lme", "k", "nh_l1") := NULL]
  dt
}
trm <- prep_mf(trm)
f_turn <- trm[D_l1 == 1L, .(exit_rate = 1.0 - mean(D)), by = f]
med_turn <- median(f_turn$exit_rate)
f_turn[, high_turn := as.integer(exit_rate >= med_turn)]
cat(sprintf("Active MF pre-2017 median quarterly exit rate = %.2f%% (low mean %.2f%%, high mean %.2f%%; %d funds)\n",
            100 * med_turn, 100 * f_turn[high_turn == 0L, mean(exit_rate)],
            100 * f_turn[high_turn == 1L, mean(exit_rate)], nrow(f_turn)))

# MF M4 (11p, with D_fk0 in phi) and M1 (4p), linear cutoff, analytic gradients
make_mf <- function(dt) {
  iE <- which(dt$D_l1 == 0L); iR <- which(dt$D_l1 == 1L)
  DE <- dt$D[iE]; wE <- dt$ipw[iE]; d0E <- dt$D_fk0[iE]; diE <- dt$style_dist[iE]
  lmE <- dt$lme_z[iE]; deE <- dt$delta_s2[iE]; slE <- dt$slot_logit[iE]
  DR <- dt$D[iR]; wR <- dt$ipw[iR]; diR <- dt$style_dist[iR]; deR <- dt$delta_s2[iR]; slR <- dt$slot_logit[iR]
  crR <- case_of(DR, dt$rel[iR])
  W <- sum(wE) + sum(wR)
  nll1 <- function(p) {
    pE <- pmin(pmax(plogis(p[1] + p[2] * slE + p[3] * deE), 1e-12), 1 - 1e-12)
    pR <- pmin(pmax(plogis(p[1] + p[2] * slR + p[3] * deR + p[4]), 1e-12), 1 - 1e-12)
    -(sum(wE * (DE * log(pE) + (1 - DE) * log(1 - pE))) + sum(wR * (DR * log(pR) + (1 - DR) * log(1 - pR)))) / W
  }
  gr1 <- function(p) {
    gE <- wE * (plogis(p[1] + p[2] * slE + p[3] * deE) - DE) / W
    gR <- wR * (plogis(p[1] + p[2] * slR + p[3] * deR + p[4]) - DR) / W
    c(sum(gE) + sum(gR), sum(gE * slE) + sum(gR * slR), sum(gE * deE) + sum(gR * deR), sum(gR))
  }
  nll4 <- function(p) {
    phi <- plogis(p[5] + p[6] * d0E + p[7] * diE + p[8] * lmE)
    pE  <- pmin(pmax(phi * plogis(p[1] + p[2] * slE + p[3] * deE), 1e-12), 1 - 1e-12)
    mu  <- plogis(p[9] + p[10] * deR + p[11] * diR)
    lR  <- inc_ll(crR, mu, plogis(p[1] + p[2] * slR + p[3] * deR + p[4]))$ll
    -(sum(wE * (DE * log(pE) + (1 - DE) * log(1 - pE))) + sum(wR * lR)) / W
  }
  gr4 <- function(p) {
    phi <- plogis(p[5] + p[6] * d0E + p[7] * diE + p[8] * lmE)
    qE  <- plogis(p[1] + p[2] * slE + p[3] * deE); pE <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    mu  <- plogis(p[9] + p[10] * deR + p[11] * diR)
    qR  <- plogis(p[1] + p[2] * slR + p[3] * deR + p[4]); sR <- inc_ll(crR, mu, qR)
    sqE <- wE * ((DE - pE) / (1 - pE)) * (1 - qE); sphi <- wE * ((DE - pE) / (1 - pE)) * (1 - phi)
    smu <- wR * sR$s_mu
    sqR <- wR * sR$s_q
    c(-(sum(sqE) + sum(sqR)), -(sum(sqE * slE) + sum(sqR * slR)), -(sum(sqE * deE) + sum(sqR * deR)), -sum(sqR),
      -sum(sphi), -sum(sphi * d0E), -sum(sphi * diE), -sum(sphi * lmE),
      -sum(smu), -sum(smu * deR), -sum(smu * diR)) / W
  }
  list(nll1 = nll1, gr1 = gr1, nll4 = nll4, gr4 = gr4)
}
MF4_NM <- c("g0", "g_slot", "c_s2", "s_cost", "psi0", "psi_Dfk0", "psi_style_dist", "psi_lme",
            "tau0", "tau_delta", "tau_style_dist")
p0_mf4 <- c(-1.749, 0.502, 0.287, 1.189, -1.539, 2.040, -0.726, 0.710, -1.606, -0.890, 0.066)  # old res_approach_B fit_m4
if (file.exists(p_res("T07_oos_hybrid.rds"))) {
  t07 <- readRDS(p_res("T07_oos_hybrid.rds"))
  if (!is.null(t07$fit_m4$par) && length(t07$fit_m4$par) == 11L) p0_mf4 <- unname(t07$fit_m4$par)
  rm(t07)
}

mf_fits <- list()
for (g in 0:1) {
  lab <- if (g == 0L) "Low-turnover active MF" else "High-turnover active MF"
  cat(sprintf("\n==== %s ====\n", lab))
  ob <- make_mf(trm[f %in% f_turn[high_turn == g, f]])
  o1 <- run_optim(c(-4.5, 0.3, 0.5, 6.0), ob$nll1, ob$gr1, "M1", M1_NM)
  o4 <- run_optim(p0_mf4, ob$nll4, ob$gr4, "M4", MF4_NM)
  mf_fits[[g + 1L]] <- list(group = lab, par_m1 = o1$par, par_m4 = o4$par,
                            conv_m1 = o1$convergence, conv_m4 = o4$convergence,
                            n_tr_funds = f_turn[high_turn == g, .N],
                            exit_rate_tr = f_turn[high_turn == g, mean(exit_rate)])
  rm(ob)
}
rm(trm); gc(verbose = FALSE)
toc("MF split fits")

te_qs <- rd_sql(sprintf("SELECT DISTINCT q_idx FROM read_parquet('%s') ORDER BY 1", IN$mf_test))$q_idx
acc <- list()
for (qq in te_qs) {
  te <- rd_sql(sprintf("SELECT %s FROM read_parquet('%s') WHERE q_idx = %d",
                       paste(setdiff(MF_COLS, "ipw"), collapse = ", "), IN$mf_test, qq))
  te[, ipw := 1.0]; setorder(te, f, k)  # fixed row order: the Parquet build's row order is not reproducible
  te <- prep_mf(te)
  te[f_turn, on = "f", high_turn := i.high_turn]
  te <- te[!is.na(high_turn)]
  for (g in 0:1) {
    s <- te[high_turn == g]
    if (nrow(s) == 0L) next
    p1 <- unname(mf_fits[[g + 1L]]$par_m1); p <- unname(mf_fits[[g + 1L]]$par_m4)
    E <- s$D_l1 == 0L
    pm1 <- plogis(p1[1] + p1[2] * s$slot_logit + p1[3] * s$delta_s2 + p1[4] * s$D_l1)
    phi <- plogis(p[5] + p[6] * s$D_fk0 + p[7] * s$style_dist + p[8] * s$lme_z)
    mu  <- plogis(p[9] + p[10] * s$delta_s2 + p[11] * s$style_dist)
    q4  <- plogis(p[1] + p[2] * s$slot_logit + p[3] * s$delta_s2 + p[4] * s$D_l1)
    pm4 <- ifelse(E, phi * q4, (1 - mu) + mu * q4)
    llf <- function(pp) { pp <- pmin(pmax(pp, 1e-12), 1 - 1e-12); s$D * log(pp) + (1 - s$D) * log(1 - pp) }
    acc[[length(acc) + 1L]] <- data.table(grp = g, q_idx = qq, n = nrow(s), ll1 = sum(llf(pm1)), ll4 = sum(llf(pm4)),
                                          nE = sum(E), nR = sum(!E), s_phi = sum(phi[E]), s_mu = sum(mu[!E]),
                                          funds = list(unique(s$f)))
  }
  rm(te); gc(verbose = FALSE)
}
acc <- rbindlist(acc)
mf_split <- rbindlist(lapply(0:1, function(gg) {
  a <- acc[grp == gg]
  fi <- mf_fits[[gg + 1L]]
  data.table(group = fi$group, n_tr_funds = fi$n_tr_funds, n_te_funds = uniqueN(unlist(a$funds)),
             n_te_rows = sum(a$n), exit_rate_tr = fi$exit_rate_tr,
             ll_m1 = -sum(a$ll1) / sum(a$n), ll_m4 = -sum(a$ll4) / sum(a$n), ll_gain = sum(a$ll4) - sum(a$ll1),
             mean_phi = sum(a$s_phi) / sum(a$nE), mean_mu = sum(a$s_mu) / sum(a$nR),
             s_m1 = fi$par_m1[["s"]], s_m4 = fi$par_m4[["s_cost"]],
             conv_m1 = fi$conv_m1, conv_m4 = fi$conv_m4)
}))
print(mf_split)
toc("MF split holdout")

# ==============================================================================
# 5. Assemble Table 13 and outputs
# ==============================================================================
tab <- merge(t08[, .(type, type_name, c_m4, se_c, t_c = c_m4 / se_c, hold_rate)], mgr, by = "type")
tab <- merge(tab, u11[, .(type, u11_phi = mean_phi, u11_mu = mean_mu, u11_t_m1r = t_vs_m1r)], by = "type")[order(type)]

res <- list(table = tab, u11 = u11, u11_fits = u11_fits, mf_split = mf_split, mf_split_fits = mf_fits,
            type_turn = type_turn,
            design = list(u11_universe = "own holdings q-11..q-1 (B02 f13_panel, in_menu = 1), N_m > nh_l1 + 5",
                          u11_train = c(Q_TR_FIRST, Q_TR_LAST), u11_test = c(Q_TE_FIRST, Q_TE_LAST),
                          u11_sampling = sprintf("all institutions; training cb_keep with ipw (%d non-entrants); holdout unsubsampled", N00_KEEP),
                          mf_split_median_exit = med_turn, optim = OPTIM_CTRL,
                          inputs = c("T08_13f_m4.rds", "T06_prop4.rds"),
                          run_minutes = (proc.time()[["elapsed"]] - get(".t0_ex")) / 60))
save_exhibit(EX, tab, res)

stars <- function(t) fifelse(abs(t) >= 2.576, "^{***}", fifelse(abs(t) >= 1.960, "^{**}", fifelse(abs(t) >= 1.645, "^{*}", "")))
lab <- c("Banks", "Insurers", "Inv.\\ advisors", "Mutual fund fam.", "Pensions", "Other institutions")
tex <- tab[, sprintf("%s & $%+.3f%s$ $(%.3f)$ & $%.1f\\%%$ & $%.1f\\%% \\to %.1f\\%%$ & $%.3f \\to %.3f$ & $%.1f\\%%\\; /\\; %.1f\\%%$ & $%+.2f$ \\\\",
                     lab[type], c_m4, stars(t_c), se_c, 100 * hold_rate, ew_1s_ge1, ew_s2_ge1,
                     med_1s_ppml, med_s2_ppml, 100 * u11_phi, 100 * u11_mu, u11_t_m1r)]
writeLines(c("% T13_params: body rows for tab:app_params (generated by code/analysis/T13_params.R)", tex),
           p_exh(paste0(EX, ".tex")))

# ---- Numbers quoted in the paper ------------------------------------------------
o8  <- old_csv("table8_13f_fixed1k_exact_cutoff.csv")[order(type)]
o6  <- old_csv("m6_manager_level_iv_ppml.csv")[order(type)]
o53 <- old_csv("section53_13f_m4.csv")[order(type)]
o22 <- old_csv("m3_table7_13f_m1rich_vuong.csv")[order(type)]
num <- list()
add <- function(key, value, old_value = NA_real_, note = "")
  num[[length(num) + 1L]] <<- data.table(key_ = key, value = as.numeric(value), old_value = as.numeric(old_value), note = note)
for (tp in 1:6) {
  r <- tab[type == tp]; nm <- TYPE_NAMES[tp]
  add(paste0("c_", nm), r$c_m4, o8[type == tp, c_m4], "col 1 (from T08)")
  add(paste0("se_c_", nm), r$se_c, o8[type == tp, se_c], "col 1 (from T08)")
  add(paste0("hold_rate_", nm), r$hold_rate, o8[type == tp, hold_rate], "col 2 (from T08)")
  add(paste0("ew_1s_ge1_", nm), r$ew_1s_ge1, o6[type == tp, ew_1s_ge1], "col 3, percent (from T06)")
  add(paste0("ew_s2_ge1_", nm), r$ew_s2_ge1, o6[type == tp, ew_s2_ge1], "col 3, percent (from T06)")
  add(paste0("med_1s_", nm), r$med_1s_ppml, o6[type == tp, med_1s_ppml], "col 4 (from T06)")
  add(paste0("med_s2_", nm), r$med_s2_ppml, o6[type == tp, med_s2_ppml], "col 4 (from T06)")
  add(paste0("n_mgr_", nm), r$n_mgr, o6[type == tp, n_mgr], "caption: N managers (from T06)")
  add(paste0("u11_phi_", nm), r$u11_phi, o53[type == tp, mean_phi], "col 5 (old: script 04 section53_13f_m4.csv)")
  add(paste0("u11_mu_", nm), r$u11_mu, o53[type == tp, mean_mu], "col 5 (old: script 04 section53_13f_m4.csv)")
  add(paste0("u11_t_m1r_", nm), r$u11_t_m1r, o22[type == tp, t_vs_m1r], "col 6 (old: script 22 m3_table7_13f_m1rich_vuong.csv)")
}
add("med_b0_shift_min", min(tab$med_1s_ppml - tab$med_s2_ppml), min(o6$med_1s_ppml - o6$med_s2_ppml), "intro: median b0 falls by 0.38 to 0.72")
add("med_b0_shift_max", max(tab$med_1s_ppml - tab$med_s2_ppml), max(o6$med_1s_ppml - o6$med_s2_ppml))
add("u11_phi_Other_text", u11[type == 6L, mean_phi], o53[type == 6L, mean_phi], "text Sec 5.3: other institutions re-screen 98.6%")
add("u11_n_types_m4_beats_m1r", sum(u11$t_vs_m1r > 0), sum(o22$t_vs_m1r > 0), "footnote: M4 higher OOS fit in all but other institutions")
old9 <- if (file.exists(file.path(OLD_WORK, "res_09_attention_heterogeneity.rds")))
  as.data.table(readRDS(file.path(OLD_WORK, "res_09_attention_heterogeneity.rds"))$mf_split) else NULL
ov <- function(i, col) if (is.null(old9)) NA_real_ else old9[[col]][i]
add("mf_high_mu", mf_split$mean_mu[2], ov(2, "mean_mu"), "text Sec 5.3: high-turnover funds wake 20.7%")
add("mf_low_mu", mf_split$mean_mu[1], ov(1, "mean_mu"), "text Sec 5.3: low-turnover funds wake 6.4%")
add("mf_high_phi", mf_split$mean_phi[2], ov(2, "mean_phi"), "text Sec 5.3: screen 6.5%")
add("mf_low_phi", mf_split$mean_phi[1], ov(1, "mean_phi"), "text Sec 5.3: screen 7.3%")
add("mf_mu_ratio_high_low", mf_split$mean_mu[2] / mf_split$mean_mu[1],
    if (is.null(old9)) NA_real_ else old9$mean_mu[2] / old9$mean_mu[1], "text: more than three times as often")
# Caption numbers owned by other exhibits (not computed here)
add("b0_HH", NA, 0.341, "caption: household GMM slope; owned by the Section 6 counterfactual scripts")
add("mf_m1rich_slope_unheld", NA, 0.598, "caption: from old script 27 (M1 broker-closure / M1-Rich); not computed here")
add("mf_m1rich_slope_held", NA, 0.162, "caption: from old script 27; not computed here")
add("mf_m1rich_dbar_gh", NA, 0.022, "caption: from old script 27; not computed here")
add("sampling_T06B_rows", NA, 1313516, "caption sampling details: owned by T06 Panel B")
add("sampling_T06B_held", NA, 58057, "caption sampling details: owned by T06 Panel B")
add("sampling_T07_train_rows", NA, 703947, "caption sampling details: owned by T07")
add("sampling_T07_holdout_rows", NA, 3559535, "caption sampling details: owned by T07")
add("sampling_T06D_cap", NA, 250, "caption: 'Panel D caps each 13F type at 250 institutions' is obsolete (no caps)")
add("sampling_T08_cap", NA, 120, "caption: 'caps each training type at 120 institutions' and '15% non-holder subsampling' are obsolete; see T08 numbers")
add("sampling_T08_holdout_rows", sum(t08$n_te), sum(o8$n_te), "caption: 4.39M holdout rows (from T08)")
save_numbers(EX, rbindlist(num))

toc("T13 done")
# (paste() on zero rows returns "U11 ", so select the names first)
bad_u11 <- u11[conv_m1 != 0L | conv_m1r != 0L | conv_m4 != 0L, type_name]
bad <- c(if (length(bad_u11)) paste("U11", bad_u11) else character(),
         mf_split[conv_m1 != 0L | conv_m4 != 0L, group])
if (length(bad)) stop("T13: optimizer did not converge for: ", paste(bad, collapse = "; "),
                      " (results saved with conv codes; inspect before use)")
