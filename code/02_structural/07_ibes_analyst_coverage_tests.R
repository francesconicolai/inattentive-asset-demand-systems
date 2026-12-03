# ==============================================================================
# Attentive Asset Demand - Script 07: IBES Analyst Coverage Visibility Tests
# File: code/07_ibes_analyst_coverage_tests.R
# Purpose:
#   Step 1: Build quarterly CRSP-linked IBES FY1 analyst coverage panel
#           (WRDS_DIR/tr_ibes/statsum_epsus + wrdsapps_link_crsp_ibes/ibcrsphist).
#   Test 1 (Section 5.1 Mechanism): Add log(1 + NumEst) to Panel B (single-stage
#           IV-PPML, Stage-2 IV-PPML, Stage-2 2SLS, Stage-1 inclusion logit) to
#           measure mediation of the single-stage price-slope bias and compare
#           extensive vs. intensive loadings on analyst coverage.
#   Test 2 (Section 5.2 Structural M4): Add log(1 + NumEst) inside Stage-1
#           consideration phi_fkt (leaving Stage-2 delta_kt unchanged) and
#           evaluate strictly out of sample on 2017-2023 holdout.
#   Test 3 (Coverage Shocks): Within-stock regressions (fq_id + stock FE) of
#           extensive-margin entry (D_l1 == 0) vs. intensive-margin continuing
#           weight changes (D_l1 == 1 & D == 1) on analyst coverage changes,
#           initiations (0 -> >=1), and sharp coverage drops.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
  library(fixest)
})

setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("STEP 1: BUILD QUARTERLY CRSP-LINKED IBES ANALYST COVERAGE PANEL\n")
cat("======================================================================\n")

con <- db_connect_mem()
ibes_q <- setDT(dbGetQuery(con, sprintf("
  WITH linked AS (
    SELECT
      CAST(l.permno AS INTEGER) AS k,
      CAST(s.statpers AS DATE) AS statpers,
      DATE_TRUNC('quarter', CAST(s.statpers AS DATE)) AS q_start,
      CAST(s.numest AS DOUBLE) AS numest,
      l.score
    FROM read_parquet('%s') s
    INNER JOIN read_parquet('%s') l
      ON s.ticker = l.ticker
     AND CAST(s.statpers AS DATE) >= CAST(l.sdate AS DATE)
     AND CAST(s.statpers AS DATE) <= CAST(l.edate AS DATE)
    WHERE s.fpi = '1'
      AND s.usfirm = 1
      AND l.permno IS NOT NULL
      AND l.score IN (1, 2)
      AND CAST(s.statpers AS DATE) >= DATE '2001-10-01'
      AND CAST(s.statpers AS DATE) <= DATE '2024-03-31'
  ),
  ranked AS (
    SELECT
      k,
      q_start,
      numest,
      ROW_NUMBER() OVER (PARTITION BY k, q_start ORDER BY statpers DESC, score ASC, numest DESC) AS rn
    FROM linked
  )
  SELECT
    k,
    CAST((q_start + INTERVAL 3 MONTH - INTERVAL 1 DAY) AS DATE) AS qtr,
    numest
  FROM ranked
  WHERE rn = 1
", p_wrds("tr_ibes/statsum_epsus"), p_wrds("wrdsapps_link_crsp_ibes/ibcrsphist"))))
dbDisconnect(con, shutdown = TRUE)
ibes_q[, qtr := as.IDate(qtr)]
cat(sprintf("[%.1fs] Pulled %d stock-quarters from IBES FY1 summary (%d unique stocks)\n",
            proc.time()[["elapsed"]] - t0, nrow(ibes_q), uniqueN(ibes_q$k)))

# Align with demand_stock_q.parquet so uncovered stocks get numest = 0
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet"), col_select = c("k", "qtr", "lme")))
sq[, `:=`(k = as.integer(k), qtr = as.IDate(qtr))]
sq <- merge(sq, ibes_q, by = c("k", "qtr"), all.x = TRUE)
sq[is.na(numest), numest := 0.0]
sq[, `:=`(
  log_numest = log1p(numest),
  has_cov    = as.integer(numest > 0)
)]
setorder(sq, k, qtr)
sq[, `:=`(
  q_ord = year(qtr) * 4L + quarter(qtr)
)]
sq[, `:=`(
  q_ord_l1      = shift(q_ord, 1L),
  numest_l1     = shift(numest, 1L),
  log_numest_l1 = shift(log_numest, 1L),
  lme_l1        = shift(lme, 1L)
), by = k]
# Keep lags only when consecutive quarter
sq[is.na(q_ord_l1) | (q_ord - q_ord_l1) != 1L, `:=`(
  numest_l1 = NA_real_, log_numest_l1 = NA_real_, lme_l1 = NA_real_
)]
sq[, `:=`(
  d_log_numest = log_numest - log_numest_l1,
  d_numest     = numest - numest_l1,
  d_lme        = lme - lme_l1,
  cov_init     = as.integer(!is.na(numest_l1) & numest_l1 == 0 & numest >= 1),
  cov_drop_big = as.integer(!is.na(numest_l1) & numest_l1 >= 3 & (numest - numest_l1) <= -2)
)]

# Attach q_idx mapping from kslot_stage2.parquet
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
q_map  <- unique(s2_all[, .(q_idx = as.integer(q_idx), qtr = as.IDate(qtr))])
sq <- merge(sq, q_map, by = "qtr", all.x = TRUE)

write_parquet(sq, p_aad("ibes_stock_q.parquet"))
cat(sprintf("[%.1fs] Saved ibes_stock_q.parquet (%d rows; %.1f%% covered; mean numest = %.2f; corr(lme, log_numest) = %.3f)\n",
            proc.time()[["elapsed"]] - t0, nrow(sq), 100 * mean(sq$has_cov),
            mean(sq$numest), cor(sq$lme, sq$log_numest, use = "complete.obs")))

cat("\n======================================================================\n")
cat("TEST 1: SECTION 5.1 MECHANISM TEST (ANALYST COVERAGE IN PANEL B)\n")
cat("======================================================================\n")

u_full <- setDT(read_parquet(p_iia("kslot_full_u_eval.parquet")))
u_full <- merge(u_full, s2_all[, .(f, q_idx, k, w_tot, w0)], by = c("f", "q_idx", "k"), all.x = TRUE)
u_full[is.na(w_tot), w_tot := 0.0]
fq_w0 <- unique(s2_all[, .(f, q_idx, w0_fq = w0)])
u_full <- merge(u_full, fq_w0, by = c("f", "q_idx"), all.x = FALSE)
u_full <- u_full[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
u_full[, rel_w := w_tot / pmax(w0_fq, 1e-4)]
u_full[, fq_id := .GRP, by = .(f, q_idx)]

# Merge IBES coverage
ibes_join <- sq[!is.na(q_idx), .(k, q_idx, numest, log_numest, has_cov)]
u_full <- merge(u_full, ibes_join, by = c("k", "q_idx"), all.x = TRUE)
u_full[is.na(numest), `:=`(numest = 0.0, log_numest = 0.0, has_cov = 0L)]

# Baseline CF vs IBES-augmented CF
fs_base <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_full)
u_full[, cf_base := resid(fs_base)]
fs_ibes <- feols(lme ~ iv_lme_ky + log_numest + lbe + op + inv + dbe + beta | q_idx, data = u_full)
u_full[, cf_ibes := resid(fs_ibes)]

# Baseline models (exact Panel B replication)
m_1s_base  <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_base | fq_id,
                     data = u_full, cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_base  <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_base | fq_id,
                     data = u_full[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2l_base <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_base | fq_id,
                    data = u_full[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE, warn = FALSE)
m_s1_base  <- feglm(D ~ lme + lbe + op + inv + dbe + beta + cf_base | fq_id,
                    data = u_full, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)

# IBES-augmented models (+ log_numest)
m_1s_ibes  <- fepois(rel_w ~ lme + log_numest + lbe + op + inv + dbe + beta + cf_ibes | fq_id,
                     data = u_full, cluster = ~f, notes = FALSE, warn = FALSE)
m_s2_ibes  <- fepois(rel_w ~ lme + log_numest + lbe + op + inv + dbe + beta + cf_ibes | fq_id,
                     data = u_full[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
m_s2l_ibes <- feols(log(rel_w) ~ lme + log_numest + lbe + op + inv + dbe + beta + cf_ibes | fq_id,
                    data = u_full[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE, warn = FALSE)
m_s1_ibes  <- feglm(D ~ lme + log_numest + lbe + op + inv + dbe + beta + cf_ibes | fq_id,
                    data = u_full, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)

t1_tab <- data.table(
  spec = c("Single-stage IV-PPML (U_ft)", "Stage-2 IV-PPML (Held S_ft)",
           "Stage-2 linear 2SLS (Held S_ft)", "Stage-1 inclusion logit (U_ft)"),
  b_lme_base   = c(coef(m_1s_base)[["lme"]],  coef(m_s2_base)[["lme"]],
                   coef(m_s2l_base)[["lme"]], coef(m_s1_base)[["lme"]]),
  se_lme_base  = c(se(m_1s_base)[["lme"]],    se(m_s2_base)[["lme"]],
                   se(m_s2l_base)[["lme"]],   se(m_s1_base)[["lme"]]),
  b_lme_ibes   = c(coef(m_1s_ibes)[["lme"]],  coef(m_s2_ibes)[["lme"]],
                   coef(m_s2l_ibes)[["lme"]], coef(m_s1_ibes)[["lme"]]),
  se_lme_ibes  = c(se(m_1s_ibes)[["lme"]],    se(m_s2_ibes)[["lme"]],
                   se(m_s2l_ibes)[["lme"]],   se(m_s1_ibes)[["lme"]]),
  b_cov_ibes   = c(coef(m_1s_ibes)[["log_numest"]],  coef(m_s2_ibes)[["log_numest"]],
                   coef(m_s2l_ibes)[["log_numest"]], coef(m_s1_ibes)[["log_numest"]]),
  se_cov_ibes  = c(se(m_1s_ibes)[["log_numest"]],    se(m_s2_ibes)[["log_numest"]],
                   se(m_s2l_ibes)[["log_numest"]],   se(m_s1_ibes)[["log_numest"]])
)
print(t1_tab)

wedge_base <- coef(m_1s_base)[["lme"]] - coef(m_s2_base)[["lme"]]
wedge_ibes <- coef(m_1s_ibes)[["lme"]] - coef(m_s2_ibes)[["lme"]]
cat(sprintf("Single-stage wedge (b0_1s - b0_s2): Baseline = %+.4f -> +log(1+NumEst) = %+.4f (reduction = %.1f%%)\n",
            wedge_base, wedge_ibes, 100 * (wedge_base - wedge_ibes) / wedge_base))
cat(sprintf("Stage-1 inclusion logit on lme:     Baseline = %+.4f -> +log(1+NumEst) = %+.4f (reduction = %.1f%%)\n",
            coef(m_s1_base)[["lme"]], coef(m_s1_ibes)[["lme"]],
            100 * (coef(m_s1_base)[["lme"]] - coef(m_s1_ibes)[["lme"]]) / coef(m_s1_base)[["lme"]]))

# Cross-Lipper check with IBES
lip_ibes <- rbindlist(lapply(sort(unique(u_full$lipper)), function(lp) {
  d_lp <- u_full[lipper == lp]
  if (sum(d_lp$D == 1L) < 800L || uniqueN(d_lp$f) < 8L) return(NULL)
  f1_b <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_base | fq_id,
                          data = d_lp, notes = FALSE, warn = FALSE), error = function(e) NULL)
  f1_i <- tryCatch(fepois(rel_w ~ lme + log_numest + lbe + op + inv + dbe + beta + cf_ibes | fq_id,
                          data = d_lp, notes = FALSE, warn = FALSE), error = function(e) NULL)
  if (is.null(f1_b) || is.null(f1_i)) return(NULL)
  data.table(lipper = lp, b1_base = coef(f1_b)[["lme"]], b1_ibes = coef(f1_i)[["lme"]],
             cov_1s = coef(f1_i)[["log_numest"]])
}))
cat(sprintf("Lipper classes crossing b0_1stage >= 1: Baseline = %.1f%% (%d/15) -> +log(1+NumEst) = %.1f%% (%d/15)\n",
            100 * mean(lip_ibes$b1_base >= 1), sum(lip_ibes$b1_base >= 1),
            100 * mean(lip_ibes$b1_ibes >= 1), sum(lip_ibes$b1_ibes >= 1)))

rm(u_full); gc()

cat("\n======================================================================\n")
cat("TEST 2: SECTION 5.2 STRUCTURAL M4 WITH IBES IN STAGE-1 CONSIDERATION\n")
cat("======================================================================\n")

s1_tr <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))

s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_tr <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f)
b_s2 <- coef(m_s2_tr)

fs_tr <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw)
bf_tr <- coef(fs_tr)

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) dt[, ipw := 1.0]
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt <- merge(dt, ibes_join, by = c("k", "q_idx"), all.x = TRUE)
  dt[is.na(numest), `:=`(numest = 0.0, log_numest = 0.0, has_cov = 0L)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                  bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                  bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe +
                    b_s2[["op"]] * op + b_s2[["inv"]] * inv +
                    b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  dt[, cov_z    := log_numest - weighted.mean(log_numest, ipw), by = q_idx]

  f_style <- dt[D_l1 == 1L, .(
    bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)
  ), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, is_test = FALSE)
te_dt <- prep_panel(s1_te, is_test = TRUE)

idx_E_tr <- which(tr_dt$D_l1 == 0L); idx_R_tr <- which(tr_dt$D_l1 == 1L)
D_E <- tr_dt$D[idx_E_tr]; w_E <- tr_dt$ipw[idx_E_tr]
d0_E <- tr_dt$D_fk0[idx_E_tr]; dist_E <- tr_dt$style_dist[idx_E_tr]
lme_E <- tr_dt$lme_z[idx_E_tr]; cov_E <- tr_dt$cov_z[idx_E_tr]
del_E <- tr_dt$delta_s2[idx_E_tr]; sl_E <- tr_dt$slot_logit[idx_E_tr]

D_R <- tr_dt$D[idx_R_tr]; w_R <- tr_dt$ipw[idx_R_tr]
dist_R <- tr_dt$style_dist[idx_R_tr]; del_R <- tr_dt$delta_s2[idx_R_tr]
sl_R <- tr_dt$slot_logit[idx_R_tr]
W_tot_tr <- sum(w_E) + sum(w_R)

eval_m4 <- function(par, with_cov = TRUE, dt_eval = NULL) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
  if (with_cov) {
    psi_cov <- par[9]; tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  } else {
    psi_cov <- 0.0; tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
  }
  if (is.null(dt_eval)) {
    phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
    qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
    mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
    qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1.0 - D_E) * log(1.0 - pE))) +
      sum(w_R * (D_R * log(pR) + (1.0 - D_R) * log(1.0 - pR)))) / W_tot_tr
  } else {
    iE <- which(dt_eval$D_l1 == 0L); iR <- which(dt_eval$D_l1 == 1L)
    phi <- plogis(psi0 + psi_d0 * dt_eval$D_fk0[iE] + psi_dist * dt_eval$style_dist[iE] +
                  psi_lme * dt_eval$lme_z[iE] + psi_cov * dt_eval$cov_z[iE])
    qE  <- plogis(g0 + g_sl * dt_eval$slot_logit[iE] + c_s2 * dt_eval$delta_s2[iE])
    pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
    mu  <- plogis(tau0 + tau_del * dt_eval$delta_s2[iR] + tau_dist * dt_eval$style_dist[iR])
    qR  <- plogis(g0 + g_sl * dt_eval$slot_logit[iR] + c_s2 * dt_eval$delta_s2[iR] + s_c)
    pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)
    DE_t <- dt_eval$D[iE]; DR_t <- dt_eval$D[iR]
    wE_t <- dt_eval$ipw[iE]; wR_t <- dt_eval$ipw[iR]
    ll_E <- -sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) / sum(wE_t)
    ll_R <- -sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR))) / sum(wR_t)
    ll_all <- -(sum(wE_t * (DE_t * log(pE) + (1 - DE_t) * log(1 - pE))) +
                sum(wR_t * (DR_t * log(pR) + (1 - DR_t) * log(1 - pR)))) / (sum(wE_t) + sum(wR_t))
    tmp_e <- data.table(f = dt_eval$f[iE], q_idx = dt_eval$q_idx[iE], D = DE_t, pE = pE, phi = phi)
    rk_dt <- tmp_e[, if (sum(D) > 0L && .N > 10L) {
      rk <- frank(pE, ties.method = "average") / .N
      .(top10 = mean(rk[D == 1L] >= 0.90), exp_C = sum(phi))
    } else .(top10 = NA_real_, exp_C = sum(phi)), by = .(f, q_idx)]
    list(ll_all = ll_all, ll_E = ll_E, ll_R = ll_R,
         top10 = mean(rk_dt$top10, na.rm = TRUE),
         mean_phi = weighted.mean(phi, wE_t), mean_C = mean(rk_dt$exp_C, na.rm = TRUE),
         mean_mu = weighted.mean(mu, wR_t))
  }
}

grad_m4 <- function(par, with_cov = TRUE) {
  g0 <- par[1]; g_sl <- par[2]; c_s2 <- par[3]; s_c <- par[4]
  psi0 <- par[5]; psi_d0 <- par[6]; psi_dist <- par[7]; psi_lme <- par[8]
  if (with_cov) {
    psi_cov <- par[9]; tau0 <- par[10]; tau_del <- par[11]; tau_dist <- par[12]
  } else {
    psi_cov <- 0.0; tau0 <- par[9]; tau_del <- par[10]; tau_dist <- par[11]
  }
  phi <- plogis(psi0 + psi_d0 * d0_E + psi_dist * dist_E + psi_lme * lme_E + psi_cov * cov_E)
  qE  <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
  pE  <- pmin(pmax(phi * qE, 1e-12), 1.0 - 1e-12)
  mu  <- plogis(tau0 + tau_del * del_R + tau_dist * dist_R)
  qR  <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
  pR  <- pmin(pmax((1.0 - mu) + mu * qR, 1e-12), 1.0 - 1e-12)

  s_eta_qE <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - qE)
  s_eta_qR <- w_R * ((D_R - pR) / pR) * qR
  s_eta_phi <- w_E * ((D_E - pE) / (1.0 - pE)) * (1.0 - phi)
  s_eta_mu  <- w_R * ((D_R - pR) / pR) * (qR - 1.0) * mu * (1.0 - mu) / (1.0 - pR + 1e-12)
  # Exact derivative d log(pR)/d eta_mu = (D_R/pR - (1-D_R)/(1-pR)) * mu*(1-mu)*(qR - 1)
  s_eta_mu  <- w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * (1.0 - mu) * (qR - 1.0)
  s_eta_qR  <- w_R * (D_R / pR - (1.0 - D_R) / (1.0 - pR)) * mu * qR * (1.0 - qR)

  g_core <- c(
    -(sum(s_eta_qE) + sum(s_eta_qR)),
    -(sum(s_eta_qE * sl_E) + sum(s_eta_qR * sl_R)),
    -(sum(s_eta_qE * del_E) + sum(s_eta_qR * del_R)),
    -sum(s_eta_qR),
    -sum(s_eta_phi),
    -sum(s_eta_phi * d0_E),
    -sum(s_eta_phi * dist_E),
    -sum(s_eta_phi * lme_E)
  )
  g_tau <- c(-sum(s_eta_mu), -sum(s_eta_mu * del_R), -sum(s_eta_mu * dist_R))
  if (with_cov) c(g_core, -sum(s_eta_phi * cov_E), g_tau) / W_tot_tr else c(g_core, g_tau) / W_tot_tr
}

res_b <- readRDS(p_aad("res_approach_B.rds"))
p_m4_base <- unname(res_b$fit_m4$par)
oos_m4_base <- eval_m4(p_m4_base, with_cov = FALSE, dt_eval = te_dt)

init_cov <- c(p_m4_base[1:8], 0.30, p_m4_base[9:11])
fit_m4_cov <- optim(init_cov, eval_m4, grad_m4, with_cov = TRUE, method = "BFGS",
                    control = list(maxit = 400, reltol = 1e-10))
names(fit_m4_cov$par) <- c("g0", "g_slot", "c_s2", "s_cost", "psi0", "psi_d0",
                           "psi_dist", "psi_lme", "psi_cov", "tau0", "tau_del", "tau_dist")
oos_m4_cov <- eval_m4(fit_m4_cov$par, with_cov = TRUE, dt_eval = te_dt)

ll_gain_cov <- (oos_m4_base$ll_all - oos_m4_cov$ll_all) * nrow(te_dt)
cat("M4 + IBES parameters:\n")
print(round(fit_m4_cov$par, 4))
cat(sprintf("OOS Holdout (N = %d):\n", nrow(te_dt)))
cat(sprintf("  M4 baseline: ll_all = %.5f, ll_E = %.5f, ll_R = %.5f, top10 = %.2f%%, mean_phi = %.2f%%, s = %.3f\n",
            oos_m4_base$ll_all, oos_m4_base$ll_E, oos_m4_base$ll_R,
            100 * oos_m4_base$top10, 100 * oos_m4_base$mean_phi, p_m4_base[4]))
cat(sprintf("  M4 + IBES:   ll_all = %.5f, ll_E = %.5f, ll_R = %.5f, top10 = %.2f%%, mean_phi = %.2f%%, s = %.3f\n",
            oos_m4_cov$ll_all, oos_m4_cov$ll_E, oos_m4_cov$ll_R,
            100 * oos_m4_cov$top10, 100 * oos_m4_cov$mean_phi, fit_m4_cov$par[["s_cost"]]))
cat(sprintf("  Holdout OOS LL gain of adding IBES log(1+NumEst) to Stage-1 phi: %+.1f points!\n", ll_gain_cov))

cat("\n======================================================================\n")
cat("TEST 3: WITHIN-STOCK COVERAGE SHOCKS (EXTENSIVE ENTRY VS INTENSIVE WEIGHT)\n")
cat("======================================================================\n")

# Attach coverage changes to holdout + train entry panel (unheld D_l1 == 0)
cov_chg <- sq[!is.na(q_idx), .(k, q_idx, log_numest, d_log_numest, d_numest, d_lme, cov_init, cov_drop_big)]

# Extensive margin: entry into unheld stocks (2006 Q2-2016 Q4 weighted + 2017-2023 full)
ent_dt <- rbindlist(list(
  tr_dt[D_l1 == 0L, .(f, q_idx, k, D, ipw, lme, lbe, op, inv, dbe, beta, style_dist)],
  te_dt[D_l1 == 0L, .(f, q_idx, k, D, ipw, lme, lbe, op, inv, dbe, beta, style_dist)]
))
ent_dt <- merge(ent_dt, cov_chg, by = c("k", "q_idx"), all.x = FALSE)
ent_dt <- ent_dt[!is.na(d_log_numest) & !is.na(d_lme)]
ent_dt[, fq_id := .GRP, by = .(f, q_idx)]
ent_dt[, D_bp := D * 10000]  # entry probability in basis points (mean ~ 70-100 bp)

m_ext_cont <- feols(D_bp ~ d_log_numest + d_lme + lme + lbe + op + inv + dbe + beta + style_dist | fq_id + k,
                    data = ent_dt, weights = ~ipw, cluster = ~k)
m_ext_evt  <- feols(D_bp ~ cov_init + cov_drop_big + d_lme + lme + lbe + op + inv + dbe + beta + style_dist | fq_id + k,
                    data = ent_dt, weights = ~ipw, cluster = ~k)

# Intensive margin: continuing holders' log relative-weight changes in kslot_stage2.parquet
s2_int <- copy(s2_all[excl_event == 0L & w_tot > 0 & w0 > 0, .(f, q_idx, k, y_ky, lme, lbe, op, inv, dbe, beta)])
setorder(s2_int, f, k, q_idx)
s2_int[, `:=`(q_l1 = shift(q_idx, 1L), y_l1 = shift(y_ky, 1L)), by = .(f, k)]
s2_int <- s2_int[!is.na(q_l1) & (q_idx - q_l1) == 1L]
s2_int[, dy_ky := y_ky - y_l1]
s2_int <- merge(s2_int, cov_chg, by = c("k", "q_idx"), all.x = FALSE)
s2_int <- s2_int[!is.na(d_log_numest) & !is.na(d_lme)]
s2_int[, fq_id := .GRP, by = .(f, q_idx)]

m_int_cont <- feols(dy_ky ~ d_log_numest + d_lme + lme + lbe + op + inv + dbe + beta | fq_id + k,
                    data = s2_int, cluster = ~k)
m_int_evt  <- feols(dy_ky ~ cov_init + cov_drop_big + d_lme + lme + lbe + op + inv + dbe + beta | fq_id + k,
                    data = s2_int, cluster = ~k)

cat(sprintf("Extensive margin (entry prob in bp, mean = %.1f bp, N = %d, fq_id + stock FE):\n",
            weighted.mean(ent_dt$D_bp, ent_dt$ipw), nrow(ent_dt)))
cat(sprintf("  d_log_numest: %+.3f bp (SE %.3f, t = %+.2f)\n",
            coef(m_ext_cont)[["d_log_numest"]], se(m_ext_cont)[["d_log_numest"]],
            coef(m_ext_cont)[["d_log_numest"]] / se(m_ext_cont)[["d_log_numest"]]))
cat(sprintf("  cov_init (0->1+): %+.3f bp (SE %.3f, t = %+.2f) | cov_drop_big (<=-2): %+.3f bp (SE %.3f, t = %+.2f)\n",
            coef(m_ext_evt)[["cov_init"]], se(m_ext_evt)[["cov_init"]],
            coef(m_ext_evt)[["cov_init"]] / se(m_ext_evt)[["cov_init"]],
            coef(m_ext_evt)[["cov_drop_big"]], se(m_ext_evt)[["cov_drop_big"]],
            coef(m_ext_evt)[["cov_drop_big"]] / se(m_ext_evt)[["cov_drop_big"]]))

cat(sprintf("Intensive margin (continuing log rel-weight change, N = %d, fq_id + stock FE):\n", nrow(s2_int)))
cat(sprintf("  d_log_numest: %+.4f (SE %.4f, t = %+.2f)\n",
            coef(m_int_cont)[["d_log_numest"]], se(m_int_cont)[["d_log_numest"]],
            coef(m_int_cont)[["d_log_numest"]] / se(m_int_cont)[["d_log_numest"]]))
cat(sprintf("  cov_init (0->1+): %+.4f (SE %.4f, t = %+.2f) | cov_drop_big (<=-2): %+.4f (SE %.4f, t = %+.2f)\n",
            coef(m_int_evt)[["cov_init"]], se(m_int_evt)[["cov_init"]],
            coef(m_int_evt)[["cov_init"]] / se(m_int_evt)[["cov_init"]],
            coef(m_int_evt)[["cov_drop_big"]], se(m_int_evt)[["cov_drop_big"]],
            coef(m_int_evt)[["cov_drop_big"]] / se(m_int_evt)[["cov_drop_big"]]))

res_07 <- list(
  t1_tab = t1_tab,
  wedge_base = wedge_base,
  wedge_ibes = wedge_ibes,
  lip_ibes = lip_ibes,
  fit_m4_cov = fit_m4_cov,
  oos_m4_base = oos_m4_base,
  oos_m4_cov = oos_m4_cov,
  ll_gain_cov = ll_gain_cov,
  ext_cont = coeftable(m_ext_cont),
  ext_evt  = coeftable(m_ext_evt),
  int_cont = coeftable(m_int_cont),
  int_evt  = coeftable(m_int_evt),
  n_ext = nrow(ent_dt),
  mean_ent_bp = weighted.mean(ent_dt$D_bp, ent_dt$ipw),
  n_int = nrow(s2_int)
)
saveRDS(res_07, p_aad("res_07_ibes_tests.rds"))
cat(sprintf("\n[%.1fs] Saved res_07_ibes_tests.rds cleanly!\n", proc.time()[["elapsed"]] - t0))
