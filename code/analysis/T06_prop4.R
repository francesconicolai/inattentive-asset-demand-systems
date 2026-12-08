# ==============================================================================
# Attentive Asset Demand - exhibit T06 (Table 6, tab:prop4) and its in-text numbers
# File: code/analysis/T06_prop4.R
# Purpose: single-stage (pooling zeros) vs Stage-2 (held only) price slopes and the
#   Stage-1 visibility slope, eq. (zeros_bias), across mutual funds and 13F types.
#   Section A  Panel A: KY19 13F replication summary (2SLS on w > 0 vs KY19 GMM).
#   Section B  Panel B: active MF single-stage IV-PPML vs Stage-2 IV-PPML / 2SLS vs
#              Stage-1 logit on full choice sets U_ft at the evaluation quarters,
#              pooled and by Lipper class (feeds Figure 2), plus
#              - IBES functional-form robustness of the wedge (the "10.7%" cut),
#              - Stage-2 selection control function with IBES as excluded shifter,
#              - Panel C: CGI (2021) predetermined sufficient sets.
#   Section B4 Robustness: the pooled Panel B specs on ALL Q4 quarters.
#   Section C  Lag-4 instrument and OLS check of Stage-2 2SLS (training holdings).
#   Section D  Menu-size monotonicity check (CMMS 2020; appendix 58.5 bp).
#   Section E  Panel D: 13F by type on U_11q (Q4 2005-2017), holding rates P, and
#              manager-level / manager-quarter-level IV-PPML (Appendix Table 13).
# Ports of: 02_approachB_attentive_slot_model.R (TEST B1 only), 02c_lit_robustness_checks.R
#   (checks 1 and 3), 04_13f_scaling_prop4_and_m4.R (Part A only), 07b_ibes_functional_form_robustness.R
#   (part 1 only), 17_m6_manager_level_iv_ppml.R, 23_m8_stage2_selection_and_iv.R.
# Inputs (via _common.R): IN$mf_s1_full + IN$mf_stage2 (full choice sets with weights),
#   IN$mf_train, IN$mf_test_cb, IN$ibes_q, IN$q_map, IN$f13_panel; the KY19 bundle
#   IIA_WORK/t_ky19_replication_and_mf.rds (Panel A summary only, read-only).
# Outputs: AAD_WORK/results/T06_prop4.rds; out/exhibits/T06_prop4.csv (table rows);
#   out/exhibits/T06_prop4_by_lipper.csv (Figure 2 input); out/exhibits/T06_prop4_numbers.csv.
# rds structure (element names of the old rds files are kept inside each sub-list):
#   $res_approach_B          list(b13_sum, prop4_pool, lip_prop4)        [old res_approach_B.rds, B1 part;
#                            fit_m1..fit_m4 and oos_tab (TEST B2) are NOT produced here]
#   $res_02c_lit_robustness  list(cgi_tab, ram_tr_lpm, ram_tr_logit, ram_te_lpm)
#                            [m4_prefdep (check 2) is NOT produced here]
#   $res_04_13f_scaling      list(p4_13f)  [m4_13f (old Part B, M4 by 13F type) is NOT produced here]
#   $res_07b_ibes_ff         list(res_p4)  [fit_exp, oos_exp, ll_gain_exp (M4 part) NOT produced here]
#   $m6                      list(mgr_all, mgr_sum, fq_all, fq_sum)  manager-level results (Table 13 reads them)
#   $mgr_sum                 top-level copy of m6$mgr_sum (read by T13_params.R: type, n_mgr, ew_1s_ge1,
#                            ew_s2_ge1, med_1s_ppml, med_s2_ppml, ...; one row per 13F type, old CSV columns)
#   $b13_sum, $prop4_pool, $lip_prop4  top-level copies of the TEST B1 elements (same names as old res_approach_B.rds)
#   $m7_u11q_holding_rates   data.table(type, type_name, N_u11, N_held, hold_rate_u11)
#   $m8                      data.table res_m8 (same columns as old m8_stage2_selection_and_iv.csv)
#   $prop4_pool_q4           pooled Panel B specs on all Q4 quarters (robustness; NULL if skipped)
#   $conv                    convergence log of every pooled GLM
#   $design                  evaluation quarters and sample notes
# Changes vs the old scripts:
#   - Mutual funds: ALL funds in the B01 Stage-1 universe at the evaluation quarters
#     (old: kslot_full_u_eval, 481 sampled funds at q_idx 36, 56, 76). Same three
#     base quarters; ALL fund-quarters including event quarters, as in the old kslot_full_u_eval (decision 2026-12-04: the event exclusion is for transition analysis; here it removes about half of fund-quarters, mostly small-cap funds holding merger targets).
#   - Panel C: D_l1 is the builder's lagged-holding flag (held at q-1, whatever the
#     characteristics at q-1); old D_l1_exact came from the Stage-2 file at q-1.
#   - 13F: every KY19-typed institution (old 04 and 17 kept 250 per type: top-125 by
#     AUM + 125 random, drawn separately in each script); 17's cap of 400
#     manager-quarters per type removed. Panel D, holding rates and manager-level
#     results now come from one common U_11q panel (B02 f13_panel).
#   - Menu-size check, 2017-2023: choice-based holdout subsample with ipw
#     (mf_test_cb) instead of the unsubsampled holdout, so both periods use the same
#     design; training unchanged (mf_stage1_cre with ipw).
#   - 07b: share of Lipper classes with b0 >= 1 divides by the number of classes
#     estimated (old: hard-coded 15). Per-class Stage-2 2SLS added to lip_prop4.
#   - Convergence: every pooled fepois/feglm uses glm.iter = 200 and stops if not
#     converged; per-class and per-manager fits that fail are dropped and counted.
#   - No bootstrap and no random draws remain in this exhibit.
# Heavy: full-universe fepois/feglm with fund-quarter FE on tens of millions of rows
#   (sections B4, D, E). Columns are selected in SQL; fixest uses N_THREADS.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
EX <- "T06_prop4"
set.seed(SEED_AAD)
tic()

BASE_Q        <- c(36L, 56L, 76L)  # evaluation quarters of the old kslot_full_u_eval
RUN_Q4_ROBUST <- TRUE              # pooled Panel B on all Q4 quarters (heavy)
GLM_ITER      <- 200L
X_RHS         <- "lbe + op + inv + dbe + beta"

conv_log <- list()
chk <- function(m, label, hard = TRUE) {
  ok <- is.null(m$convStatus) || isTRUE(m$convStatus)
  conv_log[[label]] <<- data.table(model = label, converged = ok,
                                   iterations = if (is.null(m$iterations)) NA_integer_ else as.integer(m$iterations[1]))
  if (!ok) {
    msg <- sprintf("NOT CONVERGED: %s", label)
    if (hard) stop(msg) else warning(msg)
  }
  m
}
b_ <- function(m, v = "lme") unname(coef(m)[v])
s_ <- function(m, v = "lme") unname(se(m)[v])
ppml <- function(fml, data, ...) fepois(fml, data = data, notes = FALSE, warn = FALSE, glm.iter = GLM_ITER, ...)
logit <- function(fml, data, link = "logit", ...)
  feglm(fml, data = data, family = binomial(link = link), notes = FALSE, warn = FALSE, glm.iter = GLM_ITER, ...)
# Control-function residual aligned to the rows actually used by the first stage
add_cf <- function(dt, rhs_extra = "", col = "cf_v") {
  rhs <- paste(c("iv_lme_ky", if (nzchar(rhs_extra)) rhs_extra, X_RHS), collapse = " + ")
  fs <- feols(as.formula(paste("lme ~", rhs, "| q_idx")), data = dt, notes = FALSE)
  dt[, (col) := NA_real_]
  dt[obs(fs), (col) := resid(fs)]
  invisible(fs)
}
old_rds <- function(name) tryCatch(readRDS(file.path(OLD_WORK, name)), error = function(e) NULL)
old_c   <- function(file) tryCatch(old_csv(file), error = function(e) NULL)

q_map <- rd(IN$q_map)[, .(q_idx = as.integer(q_idx), qtr = as.IDate(qtr))]
cat("Base evaluation quarters:\n"); print(q_map[q_idx %in% BASE_Q])

# ==============================================================================
# A. Panel A: KY19 13F replication summary (bundle, read-only)
# ==============================================================================
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f); rm(ky)
b13_sum <- r13[, .(
  n_obs = .N,
  share_lin_ge1 = mean(b0_lin >= 1.0, na.rm = TRUE),
  aum_lin_ge1   = sum(aum * (b0_lin >= 1.0), na.rm = TRUE) / sum(aum, na.rm = TRUE),
  share_gmm_cap = mean(b0_gmm >= 0.989, na.rm = TRUE),
  aum_gmm_cap   = sum(aum * (b0_gmm >= 0.989), na.rm = TRUE) / sum(aum, na.rm = TRUE),
  med_b0_lin    = median(b0_lin, na.rm = TRUE),
  med_b0_gmm    = median(b0_gmm, na.rm = TRUE)), by = .(type, type_name)]
rm(r13)
print(b13_sum)

# ==============================================================================
# B. Panel B / C, per-Lipper table, IBES checks on full choice sets (base quarters)
# ==============================================================================
# Same join as load_mf_u_eval() (rel_w = w_tot / w0) but keeping event quarters, with
# the columns needed here selected in SQL to bound memory.
load_u <- function(q_idxs) {
  rd_sql(sprintf("
    SELECT u.f, u.q_idx, u.k, u.lipper, u.D, u.D_l1, u.lme, u.lbe, u.op, u.inv, u.dbe, u.beta, u.iv_lme_ky,
           coalesce(s.w_tot, 0.0) / greatest(u.w0, 1e-4) AS rel_w
    FROM read_parquet('%s/*/*.parquet', hive_partitioning = true) u
    LEFT JOIN read_parquet('%s') s ON s.f = u.f AND s.q_idx = u.q_idx AND s.k = u.k
    WHERE u.q_idx IN (%s)
      AND u.lme IS NOT NULL AND u.lbe IS NOT NULL AND u.op IS NOT NULL AND u.inv IS NOT NULL
      AND u.dbe IS NOT NULL AND u.beta IS NOT NULL AND u.iv_lme_ky IS NOT NULL",
    IN$mf_s1_full, IN$mf_stage2, paste(as.integer(q_idxs), collapse = ",")))
}
u <- load_u(BASE_Q)
u[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx), k = as.integer(k))]
u[, fq_id := .GRP, by = .(f, q_idx)]
toc(sprintf("U_ft at base quarters: %s rows, %s funds, %s fund-quarters, %s held",
            format(nrow(u), big.mark = ","), format(uniqueN(u$f), big.mark = ","),
            format(uniqueN(u$fq_id), big.mark = ","), format(sum(u$D), big.mark = ",")))
ib <- rd(IN$ibes_q, c("k", "q_idx", "numest"))[!is.na(q_idx)]
ib[, `:=`(k = as.integer(k), q_idx = as.integer(q_idx))]
u <- merge(u, ib, by = c("k", "q_idx"), all.x = TRUE)
u[is.na(numest), numest := 0.0]
rm(ib)

f_main <- as.formula(paste("rel_w ~ lme +", X_RHS, "+ cf_v | fq_id"))
f_lin  <- as.formula(paste("log(rel_w) ~ lme +", X_RHS, "+ cf_v | fq_id"))
f_s1   <- as.formula(paste("D ~ lme +", X_RHS, "+ cf_v | fq_id"))

run_pool <- function(d, tag) {
  add_cf(d)
  m1 <- chk(ppml(f_main, d, cluster = ~f), paste(tag, "1S_ppml"))
  m2 <- chk(ppml(f_main, d[D == 1L], cluster = ~f), paste(tag, "S2_ppml"))
  m3 <- feols(f_lin, data = d[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE)
  m4 <- chk(logit(f_s1, d, cluster = ~f), paste(tag, "S1_logit"))
  data.table(
    spec   = c("1-Stage IV-PPML with Zeros", "Stage-2 IV-PPML (Held>0)", "Stage-2 Linear 2SLS (Held>0)", "Stage-1 Inclusion Logit"),
    b_lme  = c(b_(m1), b_(m2), b_(m3), b_(m4)),
    se_lme = c(s_(m1), s_(m2), s_(m3), s_(m4)),
    N      = c(nobs(m1), nobs(m2), nobs(m3), nobs(m4)),
    N_held = c(sum(d$D), sum(d$D), sum(d$D), sum(d$D)),
    n_funds = uniqueN(d$f), n_fq = uniqueN(d$fq_id), hold_rate = mean(d$D))
}
prop4_pool <- run_pool(u, "base")
print(prop4_pool)

# Per-Lipper class (Figure 2): identical specifications within each class
lip_prop4 <- rbindlist(lapply(sort(unique(u$lipper)), function(lp) {
  d <- u[lipper == lp]
  if (sum(d$D == 1L) < 800L || uniqueN(d$f) < 8L) return(NULL)
  f1  <- tryCatch(ppml(f_main, d, cluster = ~f), error = function(e) NULL)
  f2  <- tryCatch(ppml(f_main, d[D == 1L], cluster = ~f), error = function(e) NULL)
  fl  <- tryCatch(feols(f_lin, data = d[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE), error = function(e) NULL)
  fs1 <- tryCatch(logit(f_s1, d, cluster = ~f), error = function(e) NULL)
  if (is.null(f1) || is.null(f2) || is.null(fl) || is.null(fs1)) {
    warning("Lipper class ", lp, ": estimation error, class dropped"); return(NULL)
  }
  conv <- isTRUE(f1$convStatus) && isTRUE(f2$convStatus) && isTRUE(fs1$convStatus)
  if (!conv) warning("Lipper class ", lp, ": a GLM did not converge (flagged in lip_prop4$converged)")
  data.table(lipper = lp, n_funds = uniqueN(d$f), N = nrow(d), N_held = sum(d$D),
             b0_1stage = b_(f1), b0_stage2 = b_(f2), wedge = b_(f1) - b_(f2), alpha_s1 = b_(fs1),
             b0_s2_lin = b_(fl), se_1stage = s_(f1), se_stage2 = s_(f2), se_alpha = s_(fs1),
             converged = conv)
}))
cat(sprintf("Lipper classes: %d; single-stage >= 1: %.1f%%; Stage-2 >= 1: %.1f%%; corr(wedge, alpha) = %.3f\n",
            nrow(lip_prop4), 100 * mean(lip_prop4$b0_1stage >= 1), 100 * mean(lip_prop4$b0_stage2 >= 1),
            cor(lip_prop4$wedge, lip_prop4$alpha_s1)))
fwrite(lip_prop4, p_exh("T06_prop4_by_lipper.csv"))
toc("Panel B pooled and per Lipper class")

# ---- B2. IBES functional-form robustness of the wedge (old 07b part 1) ----------
u[, `:=`(log1p_cov = log1p(numest), has_cov = as.integer(numest > 0),
         log_pos = ifelse(numest > 0, log(numest), 0.0), exp_vis = 1.0 - exp(-numest / 5.0),
         bin_1_5 = as.integer(numest >= 1 & numest <= 5), bin_6_15 = as.integer(numest >= 6 & numest <= 15),
         bin_16p = as.integer(numest >= 16))]
run_spec_ibes <- function(label, cov_rhs) {
  add_cf(u, cov_rhs, col = "cf_s")
  rhs <- paste(c("lme", if (nzchar(cov_rhs)) cov_rhs, X_RHS, "cf_s"), collapse = " + ")
  fm <- as.formula(paste("rel_w ~", rhs, "| fq_id")); fd <- as.formula(paste("D ~", rhs, "| fq_id"))
  m1  <- chk(ppml(fm, u, cluster = ~f), paste("07b", label, "1S"))
  m2  <- chk(ppml(fm, u[D == 1L], cluster = ~f), paste("07b", label, "S2"))
  ms1 <- chk(logit(fd, u, cluster = ~f), paste("07b", label, "S1"))
  lp_b <- sapply(sort(unique(u$lipper)), function(lp) {
    d <- u[lipper == lp]
    if (sum(d$D == 1L) < 800L || uniqueN(d$f) < 8L) return(NA_real_)
    f1 <- tryCatch(ppml(fm, d), error = function(e) NULL)
    if (is.null(f1) || !isTRUE(f1$convStatus)) return(NA_real_)
    b_(f1)
  })
  data.table(spec = label, b0_1s = b_(m1), se_1s = s_(m1), b0_s2 = b_(m2), se_s2 = s_(m2),
             wedge = b_(m1) - b_(m2), alpha_lme = b_(ms1), se_alpha = s_(ms1),
             lip_ge1 = mean(lp_b >= 1.0, na.rm = TRUE), n_lip = sum(!is.na(lp_b)))
}
specs_ibes <- list(
  list("Baseline (no IBES)", ""),
  list("log(1 + NumEst)", "log1p_cov"),
  list("Two-part: I(NumEst>0) + log(NumEst)", "has_cov + log_pos"),
  list("Exponential: 1 - exp(-NumEst/5)", "exp_vis"),
  list("Coverage bins: 1-5, 6-15, 16+", "bin_1_5 + bin_6_15 + bin_16p"))
res_p4 <- rbindlist(lapply(specs_ibes, function(s) run_spec_ibes(s[[1]], s[[2]])))
res_p4[, wedge_red_pct := 100 * (wedge[1] - wedge) / wedge[1]]
u[, c("cf_s", "log1p_cov", "has_cov", "log_pos", "exp_vis", "bin_1_5", "bin_6_15", "bin_16p") := NULL]
print(res_p4)
toc("IBES functional-form robustness")

# ---- B3. Stage-2 selection control function, IBES as excluded shifter (old 23) ---
u[, cov_v := asinh(numest)]
m_s1_probit <- chk(logit(as.formula(paste("D ~ lme +", X_RHS, "+ cf_v + cov_v | fq_id")), u,
                         link = "probit", cluster = ~f), "m8 S1 probit")
u[, p_hat := NA_real_]
u[obs(m_s1_probit), p_hat := pmin(pmax(fitted(m_s1_probit), 1e-6), 1 - 1e-6)]
u[, `:=`(z_hat = qnorm(p_hat))][, `:=`(imr = dnorm(z_hat) / p_hat, p_hat2 = p_hat^2)]
held <- u[D == 1L & rel_w > 0 & !is.na(p_hat)]
fb <- paste("lme +", X_RHS, "+ cf_v")
m8_1 <- chk(ppml(as.formula(paste("rel_w ~", fb, "| fq_id")), held, cluster = ~f), "m8 PPML base")
m8_2 <- chk(ppml(as.formula(paste("rel_w ~", fb, "+ imr | fq_id")), held, cluster = ~f), "m8 PPML IMR")
m8_3 <- chk(ppml(as.formula(paste("rel_w ~", fb, "+ p_hat + p_hat2 | fq_id")), held, cluster = ~f), "m8 PPML polyCF")
m8_4 <- feols(as.formula(paste("log(rel_w) ~", fb, "| fq_id")), data = held, cluster = ~f, notes = FALSE)
m8_5 <- feols(as.formula(paste("log(rel_w) ~", fb, "+ imr | fq_id")), data = held, cluster = ~f, notes = FALSE)
m8_6 <- feols(as.formula(paste("log(rel_w) ~", fb, "+ p_hat + p_hat2 | fq_id")), data = held, cluster = ~f, notes = FALSE)
m8_7 <- feols(as.formula(paste("log(rel_w) ~ lme +", X_RHS, "| fq_id")), data = held, cluster = ~f, notes = FALSE)
m8_probit <- data.table(cov_v = b_(m_s1_probit, "cov_v"), se = s_(m_s1_probit, "cov_v"),
                        t = unname(tstat(m_s1_probit)[["cov_v"]]), hold_rate = mean(u$D), N = nobs(m_s1_probit))
rm(held); u[, c("cov_v", "p_hat", "z_hat", "imr", "p_hat2") := NULL]
toc("Stage-2 selection control function")

# ---- B4. Panel C: CGI (2021) predetermined sufficient sets (old 02c check 1) ------
u[, n_l1 := sum(D_l1), by = fq_id]
uc <- u[n_l1 >= 10L]
add_cf(uc)
m_c_base <- chk(ppml(f_main, uc[D == 1L], cluster = ~f), "cgi base")
m_c_cont <- chk(ppml(f_main, uc[D == 1L & D_l1 == 1L], cluster = ~f), "cgi cont")
m_c_lag  <- chk(ppml(f_main, uc[D_l1 == 1L], cluster = ~f), "cgi lag")
m_c_uni  <- chk(ppml(f_main, uc[D == 1L | D_l1 == 1L], cluster = ~f), "cgi union")
m_c_lin  <- feols(f_lin, data = uc[D == 1L & D_l1 == 1L & rel_w > 0], cluster = ~f, notes = FALSE)
cgi_tab <- data.table(
  support = c("Contemporaneous S_ft (IV-PPML)", "Continuing S_{f,t-1} cap S_ft (IV-PPML)",
              "Continuing S_{f,t-1} cap S_ft (Linear 2SLS)", "Predetermined lagged S_{f,t-1} incl. exits (IV-PPML)",
              "Two-quarter union S_{f,t-1} cup S_ft (IV-PPML)"),
  N  = c(nobs(m_c_base), nobs(m_c_cont), nobs(m_c_lin), nobs(m_c_lag), nobs(m_c_uni)),
  b0 = c(b_(m_c_base), b_(m_c_cont), b_(m_c_lin), b_(m_c_lag), b_(m_c_uni)),
  se = c(s_(m_c_base), s_(m_c_cont), s_(m_c_lin), s_(m_c_lag), s_(m_c_uni)))
cgi_tab[, elast := 1.0 - b0]
print(cgi_tab)
rm(uc, u); gc()
toc("Panel C")

# ---- B5. Robustness: pooled Panel B on all Q4 quarters --------------------------
prop4_pool_q4 <- NULL
q4_qs <- NULL
if (RUN_Q4_ROBUST) {
  avail <- as.integer(sub("^q_idx=", "", basename(list.dirs(IN$mf_s1_full, recursive = FALSE))))
  q4_qs <- q_map[month(qtr) == 12L & q_idx %in% avail, sort(q_idx)]
  u4 <- load_u(q4_qs)
  u4[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx))]
  u4[, fq_id := .GRP, by = .(f, q_idx)]
  toc(sprintf("U_ft at %d Q4 quarters: %s rows", length(q4_qs), format(nrow(u4), big.mark = ",")))
  prop4_pool_q4 <- run_pool(u4, "Q4")
  print(prop4_pool_q4)
  rm(u4); gc()
}

# ==============================================================================
# C. + D. Training-panel checks: lag-4 IV (old 23) and menu-size (old 02c check 3)
# ==============================================================================
s2_tr <- rd_sql(sprintf("
  SELECT f, q_idx, k, y_ky, lme, lbe, op, inv, dbe, beta, iv_lme_ky FROM read_parquet('%s')
  WHERE is_train = 1 AND excl_event = 0", IN$mf_stage2))
iv_k <- rd_sql(sprintf("SELECT k, q_idx + 4 AS q_idx, avg(DISTINCT iv_lme_ky) AS iv_lag4 FROM read_parquet('%s') GROUP BY 1, 2",
                       IN$mf_stage2))
s2_tr <- merge(s2_tr, iv_k, by = c("k", "q_idx"), all.x = TRUE); rm(iv_k)
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_tr <- feols(as.formula(paste("y_ky ~", X_RHS, "| fq_id | lme ~ iv_lme_ky")), data = s2_tr, cluster = ~f, notes = FALSE)
m_lag4  <- feols(as.formula(paste("y_ky ~", X_RHS, "| fq_id | lme ~ iv_lag4")), data = s2_tr[!is.na(iv_lag4)],
                 cluster = ~f, notes = FALSE)
b_s2 <- coef(m_s2_tr)
rm(s2_tr); gc()

res_m8 <- data.table(
  spec = c("S2_IV_PPML_Base", "S2_IV_PPML_Heckman_IMR", "S2_IV_PPML_PolyCF", "S2_2SLS_Base",
           "S2_2SLS_Heckman_IMR", "S2_2SLS_PolyCF", "S2_OLS_NoIV", "S2_2SLS_Lag4_IV"),
  b0 = c(b_(m8_1), b_(m8_2), b_(m8_3), b_(m8_4), b_(m8_5), b_(m8_6), b_(m8_7), b_(m_lag4, "fit_lme")),
  se = c(s_(m8_1), s_(m8_2), s_(m8_3), s_(m8_4), s_(m8_5), s_(m8_6), s_(m8_7), s_(m_lag4, "fit_lme")),
  imr_coef = c(NA, b_(m8_2, "imr"), NA, NA, b_(m8_5, "imr"), NA, NA, NA),
  imr_se   = c(NA, s_(m8_2, "imr"), NA, NA, s_(m8_5, "imr"), NA, NA, NA),
  N = c(nobs(m8_1), nobs(m8_2), nobs(m8_3), nobs(m8_4), nobs(m8_5), nobs(m8_6), nobs(m8_7), nobs(m_lag4)))
res_m8[, elasticity := 1.0 - b0]
print(res_m8)

# Menu-size monotonicity: entry hazard on log universe size, f + k FE, cluster f + q
cols_s1 <- "f, q_idx, k, D, D_l1, D_fk0, ipw, nh_l1, lme, lbe, op, inv, dbe, beta, iv_lme_ky"
s1_tr <- rd_sql(sprintf("SELECT %s FROM read_parquet('%s')", cols_s1, IN$mf_train))
s1_te <- rd_sql(sprintf("SELECT %s FROM read_parquet('%s')", cols_s1, IN$mf_test_cb))
bf_tr <- coef(feols(as.formula(paste("lme ~ iv_lme_ky +", X_RHS)), data = s1_tr, weights = ~ipw, notes = FALSE))
prep_panel <- function(dt) {
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                  bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe + b_s2[["op"]] * op +
                    b_s2[["inv"]] * inv + b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z := lme - weighted.mean(lme, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)),
                by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz, by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[D_l1 == 0L, .(f, k, q_idx, D, ipw, log_U = log(N_univ), log_K = log(nh_l1), delta_s2, lme_z, style_dist, D_fk0)]
}
u_tr <- prep_panel(s1_tr); rm(s1_tr)
u_te <- prep_panel(s1_te); rm(s1_te); gc()
f_ram <- I(1e4 * D) ~ log_U + log_K + delta_s2 + lme_z + style_dist + D_fk0 | f + k
m_ram_lpm   <- feols(f_ram, data = u_tr, weights = ~ipw, cluster = ~f + q_idx, notes = FALSE)
m_ram_logit <- chk(feglm(D ~ log_U + log_K + delta_s2 + lme_z + style_dist + D_fk0 | f + k, data = u_tr,
                         family = binomial(), weights = ~ipw, cluster = ~f + q_idx, notes = FALSE, warn = FALSE,
                         glm.iter = GLM_ITER), "menu-size logit train")
m_ram_te    <- feols(f_ram, data = u_te, weights = ~ipw, cluster = ~f + q_idx, notes = FALSE)
ram_n <- c(train = nrow(u_tr), test = nrow(u_te))
ram_q <- list(train = range(u_tr$q_idx), test = range(u_te$q_idx))
rm(u_tr, u_te); gc()
print(coeftable(m_ram_lpm)["log_U", ]); print(coeftable(m_ram_te)["log_U", ])
toc("lag-4 IV and menu-size checks")

# ==============================================================================
# E. Panel D: 13F by type on U_11q at Q4 2005-2017; holding rates; manager level
# ==============================================================================
eval_qs <- as.integer(4L * (2005:2017) + 4L)     # 13F q_idx = 4*year + quarter
ql <- paste(eval_qs, collapse = ",")
p4_list <- list(); hr_list <- list(); mgr_list <- list(); fq_list <- list(); nc_list <- list()
f_ppml_q <- as.formula(paste("rel_w ~ lme +", X_RHS, "+ cf_v | q_idx"))
f_lin_q  <- as.formula(paste("log(rel_w) ~ lme +", X_RHS, "+ cf_v | q_idx"))
f_ppml_0 <- as.formula(paste("rel_w ~ lme +", X_RHS, "+ cf_v"))
f_lin_0  <- as.formula(paste("log(rel_w) ~ lme +", X_RHS, "+ cf_v"))
fit3 <- function(df, fp, fl) {   # 1-stage PPML, Stage-2 PPML, Stage-2 2SLS on one manager (or manager-quarter)
  f1 <- tryCatch(fepois(fp, data = df, notes = FALSE, warn = FALSE, nthreads = 1, glm.iter = GLM_ITER), error = function(e) NULL)
  f2 <- tryCatch(fepois(fp, data = df[D == 1L], notes = FALSE, warn = FALSE, nthreads = 1, glm.iter = GLM_ITER), error = function(e) NULL)
  f3 <- tryCatch(feols(fl, data = df[D == 1L & rel_w > 0], notes = FALSE, warn = FALSE, nthreads = 1), error = function(e) NULL)
  if (is.null(f1) || is.null(f2) || is.null(f3)) return(list(status = "error"))
  if (!isTRUE(f1$convStatus) || !isTRUE(f2$convStatus)) return(list(status = "nonconv"))
  b <- c(b_(f1), b_(f2), b_(f3))
  if (any(!is.finite(b))) return(list(status = "nonfinite"))
  list(status = "ok", b = b)
}

for (tp in 1:6) {
  tp_nm <- TYPE_NAMES[tp]
  u_tp <- rd_sql(sprintf("
    SELECT f, q_idx, k, eqv, nh, D, mv, lme, lbe, op, inv, dbe, beta, iv_lme_ky
    FROM read_parquet('%s/type=%d/*.parquet') WHERE q_idx IN (%s)", IN$f13_panel, tp, ql))
  u_tp[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx), rel_w = mv / eqv)]
  u_tp[, fq_id := .GRP, by = .(f, q_idx)]
  add_cf(u_tp)
  hr_list[[tp]] <- data.table(type = tp, type_name = tp_nm, N_u11 = nrow(u_tp), N_held = sum(u_tp$D),
                              hold_rate_u11 = mean(u_tp$D))

  m_1s  <- chk(ppml(f_main, u_tp, cluster = ~f), paste("13F", tp_nm, "1S"))
  m_s2  <- chk(ppml(f_main, u_tp[D == 1L], cluster = ~f), paste("13F", tp_nm, "S2"))
  m_s2l <- feols(f_lin, data = u_tp[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE)
  m_s1  <- chk(logit(f_s1, u_tp, cluster = ~f), paste("13F", tp_nm, "S1"))
  p4_list[[tp]] <- data.table(
    type = tp, type_name = tp_nm, n_inst = uniqueN(u_tp$f), N_u11 = nrow(u_tp), N_held = sum(u_tp$D == 1L),
    b0_1stage = b_(m_1s), se_1stage = s_(m_1s), b0_s2_ppml = b_(m_s2), se_s2_ppml = s_(m_s2),
    b0_s2_lin = b_(m_s2l), se_s2_lin = s_(m_s2l), alpha_s1 = b_(m_s1), se_s1 = s_(m_s1),
    wedge = b_(m_1s) - b_(m_s2), elast_1s = 1.0 - b_(m_1s), elast_s2 = 1.0 - b_(m_s2))
  print(p4_list[[tp]])
  rm(m_1s, m_s2, m_s2l, m_s1); gc()
  toc(sprintf("Panel D %s (%s institutions, %s rows)", tp_nm, format(uniqueN(u_tp$f), big.mark = ","),
              format(nrow(u_tp), big.mark = ",")))

  # Manager level: pooled across quarters per manager, quarter FE (all managers)
  setkey(u_tp, f, q_idx)
  mc <- u_tp[, .(n_pos = sum(D == 1L), n_zer = sum(D == 0L), maum = mean(eqv[!duplicated(q_idx)])), by = f]
  mc <- mc[n_pos >= 30L & n_zer >= 5L]
  st <- character(nrow(mc))
  m_rows <- vector("list", nrow(mc))
  for (i in seq_len(nrow(mc))) {
    r <- fit3(u_tp[.(mc$f[i])], f_ppml_q, f_lin_q); st[i] <- r$status
    if (r$status == "ok")
      m_rows[[i]] <- data.table(type = tp, type_name = tp_nm, f = mc$f[i], maum = mc$maum[i], n_pos = mc$n_pos[i],
                                n_zer = mc$n_zer[i], b0_1s_ppml = r$b[1], b0_s2_ppml = r$b[2], b0_s2_2sls = r$b[3])
  }
  mgr_list[[tp]] <- rbindlist(m_rows)
  nc_mgr <- table(factor(st, levels = c("ok", "nonconv", "error", "nonfinite")))

  # Manager-quarter level: every manager-quarter with >= 30 held and >= 5 zero rows (no FE)
  fc <- u_tp[, .(n_pos = sum(D == 1L), n_zer = sum(D == 0L), eqv = eqv[1]), by = .(f, q_idx)][n_pos >= 30L & n_zer >= 5L]
  st2 <- character(nrow(fc))
  q_rows <- vector("list", nrow(fc))
  for (i in seq_len(nrow(fc))) {
    r <- fit3(u_tp[.(fc$f[i], fc$q_idx[i])], f_ppml_0, f_lin_0); st2[i] <- r$status
    if (r$status == "ok")
      q_rows[[i]] <- data.table(type = tp, type_name = tp_nm, f = fc$f[i], q_idx = fc$q_idx[i], eqv = fc$eqv[i],
                                b0_1s_ppml = r$b[1], b0_s2_ppml = r$b[2], b0_s2_2sls = r$b[3])
  }
  fq_list[[tp]] <- rbindlist(q_rows)
  nc_fq <- table(factor(st2, levels = c("ok", "nonconv", "error", "nonfinite")))
  nc_list[[tp]] <- data.table(type = tp, type_name = tp_nm, level = c("manager", "manager_quarter"),
                              n_eligible = c(nrow(mc), nrow(fc)), n_ok = c(nc_mgr[["ok"]], nc_fq[["ok"]]),
                              n_nonconv = c(nc_mgr[["nonconv"]], nc_fq[["nonconv"]]),
                              n_error = c(nc_mgr[["error"]] + nc_mgr[["nonfinite"]], nc_fq[["error"]] + nc_fq[["nonfinite"]]))
  if (nc_mgr[["nonconv"]] + nc_fq[["nonconv"]] > 0)
    warning(sprintf("%s: %d managers and %d manager-quarters dropped for non-convergence",
                    tp_nm, nc_mgr[["nonconv"]], nc_fq[["nonconv"]]))
  rm(u_tp, mc, fc, m_rows, q_rows); gc()
  toc(sprintf("manager-level %s", tp_nm))
}
p4_13f_tab <- rbindlist(p4_list)
hr_all  <- rbindlist(hr_list)
mgr_all <- rbindlist(mgr_list)
fq_all  <- rbindlist(fq_list)
nonconv_13f <- rbindlist(nc_list)
print(nonconv_13f)
mgr_sum <- mgr_all[, .(
  n_mgr = .N,
  aum_1s_ge1 = 100 * sum(maum * (b0_1s_ppml >= 1)) / sum(maum), aum_s2_ge1 = 100 * sum(maum * (b0_s2_ppml >= 1)) / sum(maum),
  aum_s2lin_ge1 = 100 * sum(maum * (b0_s2_2sls >= 1)) / sum(maum),
  ew_1s_ge1 = 100 * mean(b0_1s_ppml >= 1), ew_s2_ge1 = 100 * mean(b0_s2_ppml >= 1),
  med_1s_ppml = median(b0_1s_ppml), med_s2_ppml = median(b0_s2_ppml), med_s2_2sls = median(b0_s2_2sls),
  med_wedge = median(b0_1s_ppml - b0_s2_ppml)), by = .(type, type_name)][order(type)]
fq_sum <- fq_all[, .(
  n_fq = .N,
  aum_1s_ge1 = 100 * sum(eqv * (b0_1s_ppml >= 1)) / sum(eqv), aum_s2_ge1 = 100 * sum(eqv * (b0_s2_ppml >= 1)) / sum(eqv),
  aum_s2lin_ge1 = 100 * sum(eqv * (b0_s2_2sls >= 1)) / sum(eqv),
  ew_1s_ge1 = 100 * mean(b0_1s_ppml >= 1), ew_s2_ge1 = 100 * mean(b0_s2_ppml >= 1),
  med_1s_ppml = median(b0_1s_ppml), med_s2_ppml = median(b0_s2_ppml),
  med_wedge = median(b0_1s_ppml - b0_s2_ppml)), by = .(type, type_name)][order(type)]
print(mgr_sum); print(fq_sum); print(hr_all)

# ==============================================================================
# Outputs
# ==============================================================================
pp <- function(i) prop4_pool[i]
tab <- rbindlist(list(
  b13_sum[type %in% 1:6][order(type), .(panel = "A", row = type_name, support = sprintf("%d mgr-qtrs", n_obs),
                                         b0 = med_b0_lin, b0_alt = med_b0_gmm, se = NA_real_,
                                         col5 = 100 * aum_lin_ge1, col5_alt = 100 * aum_gmm_cap)],
  data.table(panel = "B", row = prop4_pool$spec,
             support = sprintf("%s (%s)", c("Full U_ft", "Held S_ft", "Held S_ft", "Full U_ft"),
                               format(prop4_pool$N, big.mark = ",")),
             b0 = prop4_pool$b_lme, b0_alt = NA_real_, se = prop4_pool$se_lme,
             col5 = c(100 * mean(lip_prop4$b0_1stage >= 1), 100 * mean(lip_prop4$b0_stage2 >= 1),
                      100 * mean(lip_prop4$b0_s2_lin >= 1), cor(lip_prop4$wedge, lip_prop4$alpha_s1)),
             col5_alt = NA_real_),
  data.table(panel = "C", row = cgi_tab$support[c(2, 4, 5)], support = format(cgi_tab$N[c(2, 4, 5)], big.mark = ","),
             b0 = cgi_tab$b0[c(2, 4, 5)], b0_alt = NA_real_, se = cgi_tab$se[c(2, 4, 5)], col5 = NA_real_, col5_alt = NA_real_),
  p4_13f_tab[, .(panel = "D", row = type_name, support = sprintf("%d inst., %s rows", n_inst, format(N_u11, big.mark = ",")),
                 b0 = b0_1stage, b0_alt = b0_s2_ppml, se = se_1stage, col5 = alpha_s1, col5_alt = se_s2_ppml)]
), use.names = TRUE)
tab[, elast := 1 - b0][, elast_alt := 1 - b0_alt]

res <- list(
  res_approach_B = list(b13_sum = b13_sum, prop4_pool = prop4_pool, lip_prop4 = lip_prop4),
  b13_sum = b13_sum, prop4_pool = prop4_pool, lip_prop4 = lip_prop4,   # top-level copies (T07/F02 interface)
  mgr_sum = mgr_sum,                                                  # read by T13_params.R
  res_02c_lit_robustness = list(cgi_tab = cgi_tab, ram_tr_lpm = coeftable(m_ram_lpm),
                                ram_tr_logit = coeftable(m_ram_logit), ram_te_lpm = coeftable(m_ram_te),
                                ram_n = ram_n, ram_q = ram_q),
  res_04_13f_scaling = list(p4_13f = p4_13f_tab),
  res_07b_ibes_ff = list(res_p4 = res_p4),
  m6 = list(mgr_all = mgr_all, mgr_sum = mgr_sum, fq_all = fq_all, fq_sum = fq_sum, nonconv = nonconv_13f),
  m7_u11q_holding_rates = hr_all,
  m8 = res_m8, m8_probit = m8_probit,
  prop4_pool_q4 = prop4_pool_q4,
  conv = rbindlist(conv_log),
  design = list(base_q = q_map[q_idx %in% BASE_Q], q4_q = q4_qs, eval_qs_13f = eval_qs,
                mf = "all B01 Stage-1 funds, all fund-quarters incl. event quarters, full choice sets",
                f13 = "all KY19-typed institutions, B02 f13_panel (own 12q universe), Q4 2005-2017"))
save_exhibit(EX, tab, res)
fwrite(mgr_sum, p_exh("T06_m6_manager_level.csv"))
fwrite(fq_sum,  p_exh("T06_m6_manager_quarter.csv"))

# ---- Numbers quoted in the paper ----------------------------------------------------
oB   <- old_rds("res_approach_B.rds"); o02c <- old_rds("res_02c_lit_robustness.rds"); o07b <- old_rds("res_07b_ibes_ff.rds")
o52  <- old_c("section52_13f_prop4.csv"); o_m6 <- old_c("m6_manager_level_iv_ppml.csv")
o_hr <- old_c("m7_u11q_holding_rates.csv"); o_m8 <- old_c("m8_stage2_selection_and_iv.csv")
o_lip <- old_c("approachB_prop4_by_lipper.csv")
ov <- function(expr) { v <- tryCatch(as.numeric(expr), error = function(e) NA_real_); if (length(v) != 1L) NA_real_ else v }
N <- list()
add <- function(key, value, old = NA_real_, note = "")
  N[[length(N) + 1L]] <<- data.table(key_ = key, value = as.numeric(value), old_value = ov(old), note = note)

# Panel A
for (tp in 1:6) {
  r <- b13_sum[type == tp]; o <- if (!is.null(oB)) as.data.table(oB$b13_sum)[type == tp] else NULL
  nm <- r$type_name
  add(sprintf("A.%s.n_mgr_qtrs", nm), r$n_obs, o$n_obs)
  add(sprintf("A.%s.med_b0_2sls", nm), r$med_b0_lin, o$med_b0_lin)
  add(sprintf("A.%s.med_b0_gmm", nm), r$med_b0_gmm, o$med_b0_gmm)
  add(sprintf("A.%s.aum_pct_2sls_ge1", nm), 100 * r$aum_lin_ge1, 100 * o$aum_lin_ge1)
  add(sprintf("A.%s.aum_pct_gmm_cap", nm), 100 * r$aum_gmm_cap, 100 * o$aum_gmm_cap)
}
add("A.aum_pct_2sls_ge1_min", 100 * b13_sum[type %in% 1:6, min(aum_lin_ge1)], 16.4, "text: 16.4% to 73.7%")
add("A.aum_pct_2sls_ge1_max", 100 * b13_sum[type %in% 1:6, max(aum_lin_ge1)], 73.7)
# Panel B
nmB <- c("1S_ppml", "S2_ppml", "S2_2sls", "S1_logit")
for (i in 1:4) {
  o <- if (!is.null(oB)) as.data.table(oB$prop4_pool)[i] else NULL
  add(sprintf("B.%s.b0", nmB[i]), pp(i)$b_lme, o$b_lme)
  add(sprintf("B.%s.se", nmB[i]), pp(i)$se_lme, o$se_lme)
  add(sprintf("B.%s.N", nmB[i]), pp(i)$N, c(1313516, 58057, 58057, 1313516)[i], "old N from the table")
}
add("B.N_held", prop4_pool$N_held[1], 58057)
add("B.n_funds", prop4_pool$n_funds[1], 481, "old: 481 sampled funds in kslot_full_u_eval")
add("B.hold_rate_pct", 100 * prop4_pool$hold_rate[1], 4.4, "text: 4.4% holding rate")
add("B.wedge", pp(1)$b_lme - pp(2)$b_lme, 0.570)
add("B.one_minus_P_times_alpha", (1 - prop4_pool$hold_rate[1]) * pp(4)$b_lme, 0.745, "text: pooled MF local approximation")
add("B.ratio_wedge_to_approx", (pp(1)$b_lme - pp(2)$b_lme) / ((1 - prop4_pool$hold_rate[1]) * pp(4)$b_lme), 0.77)
add("B.lip.n_classes", nrow(lip_prop4), 15)
add("B.lip.pct_1s_ge1", 100 * mean(lip_prop4$b0_1stage >= 1), ov(100 * mean(o_lip$b0_1stage >= 1)))
add("B.lip.n_1s_ge1", sum(lip_prop4$b0_1stage >= 1), ov(sum(o_lip$b0_1stage >= 1)), "text: eight of fifteen")
add("B.lip.pct_s2_ge1", 100 * mean(lip_prop4$b0_stage2 >= 1), ov(100 * mean(o_lip$b0_stage2 >= 1)))
add("B.lip.pct_s2lin_ge1", 100 * mean(lip_prop4$b0_s2_lin >= 1), 0, "old table reports 0.0%; per-class 2SLS was not estimated")
add("B.lip.corr_wedge_alpha", cor(lip_prop4$wedge, lip_prop4$alpha_s1), ov(cor(o_lip$wedge, o_lip$alpha_s1)),
    "table says 0.977, text and Fig. 2 say 0.974")
add("B.lip.s2_min", min(lip_prop4$b0_stage2), ov(min(o_lip$b0_stage2)), "text: -0.01 to 0.22")
add("B.lip.s2_max", max(lip_prop4$b0_stage2), ov(max(o_lip$b0_stage2)))
add("B.lip.1s_max", max(lip_prop4$b0_1stage), ov(max(o_lip$b0_1stage)), "text: 2.82 in Large-Cap Growth")
add("B.lip.1s_max_is_LCGE", as.numeric(lip_prop4[which.max(b0_1stage), lipper] == "LCGE"), 1)
# IBES functional form (10.7% cut = two-part spec)
for (i in seq_len(nrow(res_p4))) {
  o <- if (!is.null(o07b)) as.data.table(o07b$res_p4)[i] else NULL
  add(sprintf("07b.%d.wedge", i), res_p4$wedge[i], o$wedge, res_p4$spec[i])
  add(sprintf("07b.%d.wedge_red_pct", i), res_p4$wedge_red_pct[i], o$wedge_red_pct, res_p4$spec[i])
  add(sprintf("07b.%d.pct_lip_ge1", i), 100 * res_p4$lip_ge1[i], 100 * o$lip_ge1, res_p4$spec[i])
}
add("07b.text.wedge_red_pct_twopart", res_p4$wedge_red_pct[3], 10.7, "text: 10.7% (0.570 to 0.509)")
add("07b.text.wedge_twopart", res_p4$wedge[3], 0.509)
# Panel C
for (i in 1:5) {
  o <- if (!is.null(o02c)) as.data.table(o02c$cgi_tab)[i] else NULL
  add(sprintf("C.%d.b0", i), cgi_tab$b0[i], o$b0, cgi_tab$support[i])
  add(sprintf("C.%d.se", i), cgi_tab$se[i], o$se, cgi_tab$support[i])
  add(sprintf("C.%d.N", i), cgi_tab$N[i], o$N, cgi_tab$support[i])
}
# Stage-2 selection and IV checks
for (i in seq_len(nrow(res_m8))) {
  o <- if (!is.null(o_m8)) o_m8[spec == res_m8$spec[i]] else NULL
  add(sprintf("m8.%s.b0", res_m8$spec[i]), res_m8$b0[i], o$b0)
  add(sprintf("m8.%s.se", res_m8$spec[i]), res_m8$se[i], o$se)
  add(sprintf("m8.%s.elast", res_m8$spec[i]), res_m8$elasticity[i], o$elasticity)
}
add("m8.probit_t_cov", m8_probit$t, 3.94, "text: Stage-1 probit t = 3.94")
# Menu size (appendix)
add("menu.train.lpm_bp", coeftable(m_ram_lpm)["log_U", 1], ov(o02c$ram_tr_lpm["log_U", 1]), "appendix: 58.5 bp")
add("menu.train.lpm_se", coeftable(m_ram_lpm)["log_U", 2], ov(o02c$ram_tr_lpm["log_U", 2]), "appendix: SE 21.0")
add("menu.test.lpm_bp", coeftable(m_ram_te)["log_U", 1], ov(o02c$ram_te_lpm["log_U", 1]), "appendix: -1.9 bp")
add("menu.test.lpm_se", coeftable(m_ram_te)["log_U", 2], ov(o02c$ram_te_lpm["log_U", 2]), "appendix: SE 21.3")
# Panel D and holding rates
for (tp in 1:6) {
  r <- p4_13f_tab[type == tp]; o <- if (!is.null(o52)) o52[type == tp] else NULL
  h <- hr_all[type == tp]; oh <- if (!is.null(o_hr)) o_hr[type == tp] else NULL
  nm <- r$type_name
  for (v in c("n_inst", "N_u11", "b0_1stage", "se_1stage", "b0_s2_ppml", "se_s2_ppml", "alpha_s1", "wedge"))
    add(sprintf("D.%s.%s", nm, v), r[[v]], o[[v]])
  add(sprintf("D.%s.elast_1s", nm), r$elast_1s, o$elast_1s)
  add(sprintf("D.%s.elast_s2", nm), r$elast_s2, o$elast_s2)
  add(sprintf("D.%s.hold_rate_P", nm), h$hold_rate_u11, oh$hold_rate_u11, "caption")
  apx <- (1 - h$hold_rate_u11) * r$alpha_s1
  add(sprintf("D.%s.approx_1mP_alpha", nm), apx, ov((1 - oh$hold_rate_u11) * o$alpha_s1), "text")
  add(sprintf("D.%s.ratio_wedge_approx", nm), r$wedge / apx, ov(o$wedge / ((1 - oh$hold_rate_u11) * o$alpha_s1)), "text")
}
add("D.wedge_min", min(p4_13f_tab$wedge), ov(min(o52$wedge)), "text: 0.142 to 0.492")
add("D.wedge_max", max(p4_13f_tab$wedge), ov(max(o52$wedge)))
add("D.max_s2_b0", max(p4_13f_tab$b0_s2_ppml), ov(max(o52$b0_s2_ppml)), "text and intro: b0 <= 0.521")
add("D.P_min", min(hr_all$hold_rate_u11), ov(min(o_hr$hold_rate_u11)), "text: P in [0.549, 0.713]")
add("D.P_max", max(hr_all$hold_rate_u11), ov(max(o_hr$hold_rate_u11)))
add("D.corr_wedge_alpha", cor(p4_13f_tab$wedge, p4_13f_tab$alpha_s1), ov(cor(o52$wedge, o52$alpha_s1)))
# Manager level (text and Appendix Table 13)
for (tp in 1:6) {
  r <- mgr_sum[type == tp]; o <- if (!is.null(o_m6)) o_m6[type == tp] else NULL
  for (v in c("n_mgr", "aum_1s_ge1", "aum_s2_ge1", "ew_1s_ge1", "ew_s2_ge1", "med_1s_ppml", "med_s2_ppml"))
    add(sprintf("m6.%s.%s", r$type_name, v), r[[v]], o[[v]])
  add(sprintf("m6.%s.med_drop", r$type_name), r$med_1s_ppml - r$med_s2_ppml, ov(o$med_1s_ppml - o$med_s2_ppml))
  add(sprintf("m6.%s.aum_drop_pp", r$type_name), r$aum_1s_ge1 - r$aum_s2_ge1, ov(o$aum_1s_ge1 - o$aum_s2_ge1))
}
add("m6.ew_1s_min", min(mgr_sum$ew_1s_ge1), ov(min(o_m6$ew_1s_ge1)), "text: 36.4%-51.0%")
add("m6.ew_1s_max", max(mgr_sum$ew_1s_ge1), ov(max(o_m6$ew_1s_ge1)))
add("m6.ew_s2_min", min(mgr_sum$ew_s2_ge1), ov(min(o_m6$ew_s2_ge1)), "text: 11.9%-23.5%")
add("m6.ew_s2_max", max(mgr_sum$ew_s2_ge1), ov(max(o_m6$ew_s2_ge1)))
add("m6.aum_drop_min", min(mgr_sum$aum_1s_ge1 - mgr_sum$aum_s2_ge1), ov(min(o_m6$aum_1s_ge1 - o_m6$aum_s2_ge1)), "text: 11 to 49 pp")
add("m6.aum_drop_max", max(mgr_sum$aum_1s_ge1 - mgr_sum$aum_s2_ge1), ov(max(o_m6$aum_1s_ge1 - o_m6$aum_s2_ge1)))
add("m6.med_drop_min", min(mgr_sum$med_1s_ppml - mgr_sum$med_s2_ppml), ov(min(o_m6$med_1s_ppml - o_m6$med_s2_ppml)), "text: 0.38 to 0.72")
add("m6.med_drop_max", max(mgr_sum$med_1s_ppml - mgr_sum$med_s2_ppml), ov(max(o_m6$med_1s_ppml - o_m6$med_s2_ppml)))
add("m6.aum_s2_min", min(mgr_sum$aum_s2_ge1), ov(min(o_m6$aum_s2_ge1)), "text: residual 27.9% to 54.0%")
add("m6.aum_s2_max", max(mgr_sum$aum_s2_ge1), ov(max(o_m6$aum_s2_ge1)))
if (!is.null(prop4_pool_q4)) for (i in 1:4)
  add(sprintf("B_Q4robust.%s.b0", nmB[i]), prop4_pool_q4$b_lme[i], NA, sprintf("all Q4 quarters (%d), not in paper", length(q4_qs)))
save_numbers(EX, rbindlist(N))
toc("T06 done")
