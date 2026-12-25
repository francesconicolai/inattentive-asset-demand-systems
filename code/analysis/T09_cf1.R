# ==============================================================================
# Attentive Asset Demand - exhibit T09 (Table 9, tab:cf1)
# File: code/analysis/T09_cf1.R
# Purpose: one-quarter price impact of visibility and passive-flow shocks in the
#   S&P 500 addition band (ranks 401-600, 2015Q4-2017Q4).
#   Panel A: balanced-cohort active-only ownership responses around S&P 500
#     additions 2005-2017 (excess net holding-fraction log-odds change, gross
#     initiation rate, incumbent exit rate vs same-quarter non-added stocks with
#     lagged ME rank 401-600), for active 13F institutions (fewer than 400 S&P 500
#     stocks at q-1 and q) and active mutual funds; mapped into the model's
#     one-quarter visibility counterfactual.
#   Panel B: stylized grid of 0.10 / 0.25 / 0.50 log-odds visibility shocks and a
#     5% passive-buying shock, with 95% Krinsky-Robb intervals.
#   Text numbers of Section 6.1: realized addition-quarter DiD market-adjusted
#     return and the share of additions migrating from the S&P 400.
# Port of: code/18b_m9_active_only_sp500.R (Panel A inputs),
#   code/29_section6_fixed1k_counterfactuals.R (Table 9 block, KR draws),
#   code/18_m9_sp500_empirical_calibration.R steps 2-3 (S&P 400 migrations, DiD
#   returns; script 18 itself is retracted, only these two text numbers are kept
#   because the paper still quotes them).
# Inputs: WRDS dsp500list, msf, comp idxcst_his, ccmxpf_lnkhist (F:/WRDS, read-only);
#   IN$stock_q (ME ranks); all-typed 13F holdings (see _s6_lib.R; old: all of
#   iia13f_ky.duckdb h); IN$mf_fq (active-fund screen) and raw iia.duckdb h
#   (mutual fund holdings); Section 6 parameters via _s6_lib.R.
# Outputs: AAD_WORK/results/T09_cf1.rds, out/exhibits/T09_cf1.csv,
#   out/exhibits/T09_cf1.tex (table body), out/exhibits/T09_cf1_numbers.csv.
# rds structure: list(
#   sp_emp  = data.table, old m9_active_only_sp500_entry.csv columns minus the
#             stale *_ge_pct columns (sample, N, act13f_*, actmf_*),
#   cf1     = data.table (scenario, d_psi, d_pass, dp_ky19, dp_2s, vis_share) as old
#             res_29$cf1, plus rows Comb_A13F / Comb_AMF,
#   kr_cf1  = 2000 x 5 matrix (Vis .10, .25, .50, Pass5 two-stage, Pass5 KY19) as old,
#   cf1_ci  = data.table of the KR intervals,
#   migr    = data.table of S&P 400 migration shares, did_ret = data.table of DiD returns,
#   n_band, own_src, hh_b0).
# Changes vs the old scripts:
#   - ONE Section 6 parameter set (Table 8 exact-cutoff fit via _s6_lib.R); old 29
#     read the linear-cutoff res_28b fit.
#   - 13F side of Panel A: all KY19-typed institutions from the rebuilt holdings
#     (old: every filer in iia13f_ky.duckdb, typed or not). Active = fewer than
#     400 S&P 500 stocks held at q-1 and at q, as before.
#   - MF side of Panel A: funds restricted to IN$mf_fq (active domestic equity
#     after the Sammon-Shim passive screen; no holding-count filter); old used
#     every fund in iia.duckdb h.
#   - Dropped the old act13f_ge_pct / actmf_ge_pct columns (linear 0.944 scaling
#     from retracted script 05); Panel A price impacts come from the model.
#   - Added Comb_A13F / Comb_AMF rows (Panel A shock + 5% passive) so the
#     visibility share quoted in the introduction ('7% to 16%') is computed, not
#     borrowed from the stylized 0.10 / 0.25 rows.
#   - S&P 400 migration shares and the DiD return are saved (old: console only /
#     retracted script 18). Migration share reported both over all dsp500list
#     additions 2005-2017 and over the Panel A event sample.
#   - No sampling. KR: 2,000 parameter draws, seed SEED_AAD, shared with T10.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_s6_lib.R"))
EX <- "T09_cf1"
tic()
Q_LO <- 2004L * 4L + 3L; Q_HI <- 2018L * 4L + 1L      # 2004Q3 - 2018Q1, 13F q_idx convention

# ---- 1. S&P 500 additions, ME ranks, event panel -----------------------------------
con <- db_connect_mem()
sp5_all <- db_query(con, "SELECT CAST(permno AS INTEGER) AS k, CAST(start AS DATE) AS sp_s, CAST(ending AS DATE) AS sp_e
                          FROM read_parquet('{WRDS}/crsp_a_indexes/dsp500list/*.parquet')")
sp5_all[, `:=`(sp_s = as.IDate(sp_s), sp_e = as.IDate(sp_e))]
sp5_add <- sp5_all[sp_s >= as.IDate("2005-01-01") & sp_s <= as.IDate("2017-12-31")]
sp5_add[, `:=`(add_yr = year(sp_s), q_idx = as.integer(year(sp_s) * 4L + quarter(sp_s)))]

sq <- rd(IN$stock_q, c("k", "qtr", "me"))[!is.na(me) & me > 0]
sq[, `:=`(k = as.integer(k), r = as.IDate(qtr))]
sq <- sq[r >= as.IDate("2004-09-30") & r <= as.IDate("2018-03-31"), .(k, r, me)]
sq[, q_idx := as.integer(year(r) * 4L + quarter(r))]
sq[, me_rk := frank(-me, ties.method = "first"), by = q_idx]
setorder(sq, k, q_idx)
sq[, `:=`(lag_q = shift(q_idx), lag_rk = shift(me_rk)), by = k]
sq <- sq[lag_q == q_idx - 1L]
sp_tag <- unique(sp5_add[, .(k, q_idx, add_yr, sp_s)], by = c("k", "q_idx"))
sq <- merge(sq, sp_tag, by = c("k", "q_idx"), all.x = TRUE)
sq[, is_add := as.integer(!is.na(add_yr))]
ev_stocks <- sq[is_add == 1L | (lag_rk >= 401L & lag_rk <= 600L)]
cat(sprintf("Event panel: %d additions 2005-2017 with lagged rank, %d control stock-quarters\n",
            ev_stocks[is_add == 1L, .N], ev_stocks[is_add == 0L, .N]))
duckdb_register(con, "ev_s", ev_stocks[, .(k, q_idx, add_yr, is_add)])
duckdb_register(con, "sp5_t", sp5_all)

# Transition counts for a balanced cohort; `hq` (f, k, q_idx) and `bal_f` (f, q_idx) must exist
cohort_sql <- "
  WITH n_bal AS (SELECT q_idx, COUNT(*) AS N_bal FROM bal_f GROUP BY 1),
  hh AS (
    SELECT COALESCE(p.k, c.k) AS k, COALESCE(p.q_idx, c.q_idx) AS q_idx,
           CASE WHEN p.f IS NOT NULL THEN 1 ELSE 0 END AS held_prev,
           CASE WHEN c.f IS NOT NULL THEN 1 ELSE 0 END AS held_curr
    FROM (SELECT h.f, h.k, h.q_idx + 1 AS q_idx FROM hq h JOIN bal_f b ON h.f = b.f AND b.q_idx = h.q_idx + 1) p
    FULL OUTER JOIN (SELECT h.f, h.k, h.q_idx FROM hq h JOIN bal_f b ON h.f = b.f AND b.q_idx = h.q_idx) c
      ON p.f = c.f AND p.k = c.k AND p.q_idx = c.q_idx)
  SELECT e.k, e.q_idx, e.add_yr, e.is_add, nb.N_bal,
         COALESCE(SUM(hh.held_prev), 0) AS n_prev, COALESCE(SUM(hh.held_curr), 0) AS n_curr,
         COALESCE(SUM(CASE WHEN hh.held_prev = 0 AND hh.held_curr = 1 THEN 1 ELSE 0 END), 0) AS n_init,
         COALESCE(SUM(CASE WHEN hh.held_prev = 1 AND hh.held_curr = 0 THEN 1 ELSE 0 END), 0) AS n_exit
  FROM ev_s e JOIN n_bal nb ON e.q_idx = nb.q_idx
  LEFT JOIN hh ON e.k = hh.k AND e.q_idx = hh.q_idx
  GROUP BY 1, 2, 3, 4, 5"
qend_sql <- function(q) sprintf("last_day(make_date(CAST((%s - 1) // 4 AS INTEGER), CAST(((%s - 1) %% 4) * 3 + 3 AS INTEGER), 1))", q, q)

# ---- 2. Active 13F institutions (balanced cohort, < 400 S&P 500 stocks at q-1 and q) ---
hp <- s6_holdings_path()
db_exec(con, sprintf("CREATE TEMP TABLE h13 AS SELECT DISTINCT f, CAST(k AS INTEGER) AS k, q_idx
                      FROM read_parquet('%s') WHERE mv > 0 AND q_idx BETWEEN %d AND %d", hp$path, Q_LO, Q_HI))
db_exec(con, sprintf("
  CREATE TEMP TABLE inst_sp5 AS
  SELECT h.f, h.q_idx, COUNT(DISTINCT s.k) AS n_sp5
  FROM h13 h LEFT JOIN sp5_t s ON h.k = s.k AND %s BETWEEN s.sp_s AND s.sp_e
  GROUP BY 1, 2", qend_sql("h.q_idx")))
db_exec(con, "CREATE TEMP TABLE bal_f AS
  WITH act AS (SELECT f, q_idx FROM inst_sp5 WHERE n_sp5 < 400)
  SELECT a.f, a.q_idx FROM act a JOIN act b ON a.f = b.f AND b.q_idx = a.q_idx - 1")
db_exec(con, "CREATE TEMP TABLE hq AS SELECT * FROM h13 WHERE k IN (SELECT DISTINCT k FROM ev_s)")
f13_flow <- db_query(con, cohort_sql)
for (tb_ in c("hq", "bal_f", "h13", "inst_sp5")) db_exec(con, paste("DROP TABLE", tb_))
toc(sprintf("13F cohort counts: %d event rows", nrow(f13_flow)))

# ---- 3. Active mutual funds (IN$mf_fq screen, balanced cohort) ----------------------
if (!file.exists(IN$mf_fq)) stop("Missing build input: ", IN$mf_fq)
db_exec(con, sprintf("CREATE TEMP TABLE mffq AS SELECT DISTINCT CAST(f AS BIGINT) AS f, CAST(qtr AS DATE) AS qtr
                      FROM read_parquet('%s')", IN$mf_fq))
dbExecute(con, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
db_exec(con, sprintf("
  CREATE TEMP TABLE hq_all AS
  SELECT DISTINCT h.f, CAST(h.k AS INTEGER) AS k,
         CAST(year(CAST(h.r AS DATE)) * 4 + quarter(CAST(h.r AS DATE)) AS INTEGER) AS q_idx
  FROM iia.h h SEMI JOIN mffq m ON m.f = CAST(h.f AS BIGINT) AND m.qtr = CAST(h.r AS DATE)
  WHERE h.mv > 0 AND CAST(h.r AS DATE) BETWEEN DATE '2004-09-30' AND DATE '2018-03-31'"))
db_exec(con, "CREATE TEMP TABLE bal_f AS
  WITH fq AS (SELECT DISTINCT f, q_idx FROM hq_all)
  SELECT a.f, a.q_idx FROM fq a JOIN fq b ON a.f = b.f AND b.q_idx = a.q_idx - 1")
db_exec(con, "CREATE TEMP TABLE hq AS SELECT * FROM hq_all WHERE k IN (SELECT DISTINCT k FROM ev_s)")
mf_flow <- db_query(con, cohort_sql)
toc(sprintf("MF cohort counts: %d event rows", nrow(mf_flow)))

# ---- 4. DiD returns and S&P 400 migrations (text numbers) ----------------------------
msf_q <- db_query(con, "
  WITH m AS (
    SELECT CAST(permno AS INTEGER) AS k, CAST(date AS DATE) AS dt,
           CAST(year(CAST(date AS DATE)) * 4 + quarter(CAST(date AS DATE)) AS INTEGER) AS q_idx,
           CAST(ret AS DOUBLE) AS ret, abs(CAST(prc AS DOUBLE)) * CAST(shrout AS DOUBLE) AS me_m
    FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
    WHERE CAST(date AS DATE) BETWEEN DATE '2004-07-01' AND DATE '2018-06-30' AND ret IS NOT NULL),
  mkt AS (SELECT dt, SUM(ret * me_m) / NULLIF(SUM(me_m), 0) AS mkt_ret FROM m WHERE me_m > 0 GROUP BY dt)
  SELECT m.k, m.q_idx, exp(sum(ln(1.0 + greatest(m.ret, -0.99)))) - 1.0 AS qret,
         exp(sum(ln(1.0 + greatest(mkt.mkt_ret, -0.99)))) - 1.0 AS mkt_qret
  FROM m JOIN mkt ON m.dt = mkt.dt GROUP BY 1, 2")
sp1500 <- db_query(con, "
  SELECT DISTINCT CAST(l.lpermno AS INTEGER) AS k, c.gvkeyx, CAST(c.\"from\" AS DATE) AS dt_from,
         COALESCE(CAST(c.thru AS DATE), DATE '2099-12-31') AS dt_thru
  FROM read_parquet('{WRDS}/comp_na_daily_all/idxcst_his/*.parquet') c
  JOIN read_parquet('{WRDS}/crsp_a_ccm/ccmxpf_lnkhist/*.parquet') l
    ON c.gvkey = l.gvkey AND l.linktype IN ('LU', 'LC') AND l.linkprim IN ('P', 'C') AND l.lpermno IS NOT NULL
  WHERE c.gvkeyx IN ('031855', '000003', '030824')")
dbDisconnect(con, shutdown = TRUE)
msf_q[, ex_qret := qret - mkt_qret]
sp1500[, `:=`(dt_from = as.IDate(dt_from), dt_thru = as.IDate(dt_thru))]

# S&P 400 = S&P 1500 minus S&P 500 and S&P 600, member over [add - 30d, add - 15d] (old 18)
in_idx <- function(gv) {
  x <- sp1500[gvkeyx == gv]
  a <- sp5_add[, .(k, sp_s, lo = sp_s - 15L, hi = sp_s - 30L)]
  m <- x[a, .(k, sp_s = i.sp_s), on = .(k, dt_from <= lo, dt_thru >= hi), nomatch = 0L]
  unique(m)[, flag := 1L]
}
mig <- copy(sp5_add[, .(k, sp_s, add_yr, q_idx)])
for (g in list(c("031855", "in1500"), c("000003", "in500"), c("030824", "in600"))) {
  m <- in_idx(g[1]); setnames(m, "flag", g[2])
  mig <- merge(mig, m, by = c("k", "sp_s"), all.x = TRUE)
  mig[is.na(get(g[2])), (g[2]) := 0L]
}
mig[, from_sp400 := as.integer(in1500 == 1L & in500 == 0L & in600 == 0L)]

# DiD return: addition-quarter market-adjusted return minus the same-quarter mean of
# non-added stocks with lagged rank 401-600 (old 18 definition)
evr <- merge(ev_stocks[, .(k, q_idx, is_add, add_yr, lag_rk, sp_s)], msf_q[, .(k, q_idx, ex_qret)],
             by = c("k", "q_idx"), all.x = TRUE)
ctrl_r <- evr[is_add == 0L, .(c_ret = mean(ex_qret, na.rm = TRUE)), by = q_idx]
adds_r <- merge(evr[is_add == 1L], ctrl_r, by = "q_idx")
adds_r[, did := ex_qret - c_ret]
adds_r <- merge(adds_r, mig[, .(k, sp_s, from_sp400)], by = c("k", "sp_s"), all.x = TRUE)
summ_r <- function(d, lab) data.table(sample = lab, N = nrow(d), did_pct = 100 * mean(d$did, na.rm = TRUE),
                                      se_pct = 100 * sd(d$did, na.rm = TRUE) / sqrt(sum(!is.na(d$did))),
                                      n_sp400 = sum(d$from_sp400 == 1L, na.rm = TRUE))
did_ret <- rbindlist(list(summ_r(adds_r, "All_2005_2017"), summ_r(adds_r[add_yr <= 2014L], "2005_2014"),
                          summ_r(adds_r[add_yr >= 2015L], "2015_2017")))
migr <- rbindlist(list(
  data.table(base = "dsp500list additions", period = "2005-2017", n_add = nrow(mig), n_sp400 = sum(mig$from_sp400)),
  data.table(base = "dsp500list additions", period = "2015-2017", n_add = mig[add_yr >= 2015L, .N], n_sp400 = mig[add_yr >= 2015L, sum(from_sp400)]),
  data.table(base = "Panel A event sample", period = "2005-2017", n_add = nrow(adds_r), n_sp400 = sum(adds_r$from_sp400, na.rm = TRUE)),
  data.table(base = "Panel A event sample", period = "2015-2017", n_add = adds_r[add_yr >= 2015L, .N], n_sp400 = adds_r[add_yr >= 2015L, sum(from_sp400, na.rm = TRUE)])))
migr[, share_pct := 100 * n_sp400 / n_add]
print(migr); print(did_ret)

# ---- 5. Panel A DiD (old 18b prep_did / summ_pair) ----------------------------------
prep_did <- function(dt) {
  dt <- copy(dt)
  dt[, `:=`(p_prev = pmin(pmax(n_prev / N_bal, 1e-5), 1 - 1e-5), p_curr = pmin(pmax(n_curr / N_bal, 1e-5), 1 - 1e-5),
            init_rate = n_init / pmax(N_bal - n_prev, 1), exit_rate = ifelse(n_prev > 0, n_exit / n_prev, NA_real_))]
  dt[, d_logit := qlogis(p_curr) - qlogis(p_prev)]
  ctrl <- dt[is_add == 0L, .(c_dlog = mean(d_logit, na.rm = TRUE), c_init = mean(init_rate, na.rm = TRUE),
                             c_exit = mean(exit_rate, na.rm = TRUE)), by = q_idx]
  a <- merge(dt[is_add == 1L], ctrl, by = "q_idx")
  a[, `:=`(ex_dlog = d_logit - c_dlog, ex_init = init_rate - c_init, ex_exit = exit_rate - c_exit)]
  a
}
a13 <- prep_did(f13_flow); amf <- prep_did(mf_flow)
se_fn <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
summ_pair <- function(d13, dmf, label) data.table(
  sample = label, N = nrow(d13), N_mf = nrow(dmf),
  act13f_dlogit = mean(d13$ex_dlog, na.rm = TRUE), act13f_se = se_fn(d13$ex_dlog),
  act13f_init_pp = 100 * mean(d13$ex_init, na.rm = TRUE), act13f_init_se = 100 * se_fn(d13$ex_init),
  act13f_exit_pp = 100 * mean(d13$ex_exit, na.rm = TRUE), act13f_exit_se = 100 * se_fn(d13$ex_exit),
  actmf_dlogit = mean(dmf$ex_dlog, na.rm = TRUE), actmf_se = se_fn(dmf$ex_dlog),
  actmf_init_pp = 100 * mean(dmf$ex_init, na.rm = TRUE), actmf_init_se = 100 * se_fn(dmf$ex_init),
  actmf_exit_pp = 100 * mean(dmf$ex_exit, na.rm = TRUE), actmf_exit_se = 100 * se_fn(dmf$ex_exit))
sp_emp <- rbindlist(list(summ_pair(a13, amf, "All_2005_2017"),
                         summ_pair(a13[add_yr <= 2014L], amf[add_yr <= 2014L], "2005_2014"),
                         summ_pair(a13[add_yr >= 2015L], amf[add_yr >= 2015L], "2015_2017")))
print(sp_emp)
se0 <- sp_emp[sample == "All_2005_2017"]

# ---- 6. Model counterfactuals (Table 9) ---------------------------------------------
L <- s6_load_pars(); pars <- L$pars; hh_e <- 1.0 - L$hh_b0
own <- s6_ownership(hp); stw <- own$stw
band <- stw[me_rk >= 401L & me_rk <= 600L]
OM_b <- s6_OM(band)
el <- s6_type_el(pars)
scens <- list(
  list(name = "Active_13F", d_psi = se0$act13f_dlogit, d_pass = 0.00),
  list(name = "Active_MF",  d_psi = se0$actmf_dlogit,  d_pass = 0.00),
  list(name = "Vis_0.10",   d_psi = 0.10, d_pass = 0.00),
  list(name = "Vis_0.25",   d_psi = 0.25, d_pass = 0.00),
  list(name = "Vis_0.50",   d_psi = 0.50, d_pass = 0.00),
  list(name = "Pass_5pct",  d_psi = 0.00, d_pass = 0.05),
  list(name = "Comb_0.10",  d_psi = 0.10, d_pass = 0.05),
  list(name = "Comb_0.25",  d_psi = 0.25, d_pass = 0.05),
  list(name = "Comb_0.50",  d_psi = 0.50, d_pass = 0.05),
  list(name = "Comb_A13F",  d_psi = se0$act13f_dlogit, d_pass = 0.05),
  list(name = "Comb_AMF",   d_psi = se0$actmf_dlogit,  d_pass = 0.05))
cf1 <- rbindlist(lapply(scens, function(sc) {
  v <- s6_eval_cf1(OM_b, hh_e, el, sc$d_psi, sc$d_pass)
  data.table(scenario = sc$name, d_psi = sc$d_psi, d_pass = sc$d_pass,
             dp_ky19 = v[["ky19"]], dp_2s = v[["two_stage"]], vis_share = v[["vis_share"]])
}))
print(cf1)

D <- s6_kr_draws(pars, draw_phi_mu = L$kr_phi_mu)       # identical draws to T10 (same seed and order)
kr_cf1 <- matrix(NA_real_, D$B, 5L, dimnames = list(NULL, c("Vis_0.10", "Vis_0.25", "Vis_0.50", "Pass5_2S", "Pass5_1S")))
for (b in seq_len(D$B)) {
  eb <- s6_type_el(s6_par_draw(pars, D, b))
  kr_cf1[b, 1] <- s6_eval_cf1(OM_b, hh_e, eb, 0.10, 0)[["two_stage"]]
  kr_cf1[b, 2] <- s6_eval_cf1(OM_b, hh_e, eb, 0.25, 0)[["two_stage"]]
  kr_cf1[b, 3] <- s6_eval_cf1(OM_b, hh_e, eb, 0.50, 0)[["two_stage"]]
  v5 <- s6_eval_cf1(OM_b, hh_e, eb, 0.00, 0.05)
  kr_cf1[b, 4] <- v5[["two_stage"]]; kr_cf1[b, 5] <- v5[["ky19"]]
}
cf1_ci <- data.table(draw = colnames(kr_cf1), se = apply(kr_cf1, 2, sd),
                     lo = apply(kr_cf1, 2, quantile, 0.025), hi = apply(kr_cf1, 2, quantile, 0.975))
print(cf1_ci)

res <- list(sp_emp = sp_emp, cf1 = cf1, kr_cf1 = kr_cf1, cf1_ci = cf1_ci, migr = migr, did_ret = did_ret,
            n_band = nrow(band), own_src = hp$src, hh_b0 = L$hh_b0, hh_src = L$hh_src,
            kr_meta = list(B = D$B, seed = D$seed, phi_mu_drawn = L$kr_phi_mu))
save_exhibit(EX, cf1, res)

# .tex body rows
g <- function(s, col) cf1[scenario == s][[col]]
se_f <- function(d) sprintf("$(%.2f)$", cf1_ci[draw == d, se])
pc <- function(x, d = 2) sprintf("$%.*f\\%%$", d, x)
tex <- c(
  sprintf("\\multicolumn{4}{@{}l}{\\textit{Panel A: Active-only S\\&P~500 addition benchmarks (2005--2017, $N = %d$)}} \\\\[2pt]", se0$N),
  sprintf("Active 13F shift ($\\widehat{\\Delta\\psi} = %.3f$, SE $%.3f$) & %s & %s & %s \\\\", se0$act13f_dlogit, se0$act13f_se,
          pc(g("Active_13F", "dp_ky19")), pc(g("Active_13F", "dp_2s")), pc(g("Active_13F", "vis_share"), 1)),
  sprintf("Uniform shock, MF scale ($\\widehat{\\Delta\\psi} = %.3f$, SE $%.3f$) & %s & %s & %s \\\\", se0$actmf_dlogit, se0$actmf_se,
          pc(g("Active_MF", "dp_ky19")), pc(g("Active_MF", "dp_2s")), pc(g("Active_MF", "vis_share"), 1)),
  "\\addlinespace[5pt]",
  sprintf("\\multicolumn{4}{@{}l}{\\textit{Panel B: Stylised sensitivity grid (ranks 401--600, 2015 Q4--2017 Q4, $N = %d$)}} \\\\[2pt]", nrow(band)),
  unlist(lapply(c("0.10", "0.25", "0.50"), function(v) c(
    sprintf("Pure visibility shock ($%s$ log-odds, zero flow) & %s & %s & %s \\\\", v, pc(g(paste0("Vis_", v), "dp_ky19")),
            pc(g(paste0("Vis_", v), "dp_2s")), pc(g(paste0("Vis_", v), "vis_share"), 1)),
    sprintf(" & & %s & \\\\[3pt]", se_f(paste0("Vis_", v)))))),
  sprintf("Pure $5\\%%$ passive-index buying (zero visibility shift) & %s & %s & %s \\\\", pc(g("Pass_5pct", "dp_ky19")),
          pc(g("Pass_5pct", "dp_2s")), pc(g("Pass_5pct", "vis_share"), 1)),
  sprintf(" & %s & %s & \\\\[3pt]", se_f("Pass5_1S"), se_f("Pass5_2S")),
  sprintf("Combined ($5\\%%$ passive + $0.10$ / $0.25$ / $0.50$ vis.) & %s & %s / %s / %s & %s / %s / %s \\\\",
          pc(g("Comb_0.10", "dp_ky19")), pc(g("Comb_0.10", "dp_2s")), pc(g("Comb_0.25", "dp_2s")), pc(g("Comb_0.50", "dp_2s")),
          pc(g("Comb_0.10", "vis_share"), 1), pc(g("Comb_0.25", "vis_share"), 1), pc(g("Comb_0.50", "vis_share"), 1)))
writeLines(tex, p_exh(sprintf("%s.tex", EX)))

# ---- Numbers quoted in the paper -----------------------------------------------------
oe <- tryCatch(old_csv("m9_active_only_sp500_entry.csv")[sample == "All_2005_2017"], error = function(e) NULL)
oc1 <- tryCatch(old_csv("section6_cf1_index_visibility.csv"), error = function(e) NULL)
oa <- tryCatch(old_csv("m9_sp500_empirical_additions.csv"), error = function(e) NULL)
o29 <- if (file.exists(file.path(OLD_WORK, "res_29_cf_fixed1k.rds"))) readRDS(file.path(OLD_WORK, "res_29_cf_fixed1k.rds")) else NULL
ov <- function(col) if (is.null(oe)) NA_real_ else oe[[col]]
ocv <- function(s, col) if (is.null(oc1) || !s %in% oc1$scenario) NA_real_ else oc1[scenario == s][[col]]
okr <- function(j, p) if (is.null(o29)) NA_real_ else unname(quantile(o29$kr_cf1[, j], p))
tval <- function(m, s) m / s
nums <- rbindlist(list(
  data.table(key_ = c("N_additions", "N_additions_mf"), value = c(se0$N, se0$N_mf), old_value = c(229, 229), note = "Panel A event sample"),
  data.table(key_ = c("act13f_dlogit", "act13f_se", "act13f_t", "act13f_init_pp", "act13f_init_se", "act13f_init_t",
                     "act13f_exit_pp", "act13f_exit_se"),
             value = c(se0$act13f_dlogit, se0$act13f_se, tval(se0$act13f_dlogit, se0$act13f_se), se0$act13f_init_pp,
                       se0$act13f_init_se, tval(se0$act13f_init_pp, se0$act13f_init_se), se0$act13f_exit_pp, se0$act13f_exit_se),
             old_value = c(ov("act13f_dlogit"), ov("act13f_se"), 1.65, ov("act13f_init_pp"), ov("act13f_init_se"), 6.29,
                           ov("act13f_exit_pp"), ov("act13f_exit_se")), note = "Panel A / Sec 6.1 / caption, active 13F"),
  data.table(key_ = c("actmf_dlogit", "actmf_se", "actmf_t", "actmf_init_pp", "actmf_init_se", "actmf_init_t",
                     "actmf_exit_pp", "actmf_exit_se"),
             value = c(se0$actmf_dlogit, se0$actmf_se, tval(se0$actmf_dlogit, se0$actmf_se), se0$actmf_init_pp,
                       se0$actmf_init_se, tval(se0$actmf_init_pp, se0$actmf_init_se), se0$actmf_exit_pp, se0$actmf_exit_se),
             old_value = c(ov("actmf_dlogit"), ov("actmf_se"), 17.81, ov("actmf_init_pp"), ov("actmf_init_se"), 28.87,
                           ov("actmf_exit_pp"), ov("actmf_exit_se")), note = "Panel A / Sec 6.1 / caption, active MF"),
  data.table(key_ = paste0("dp2s_", cf1$scenario), value = cf1$dp_2s, old_value = sapply(cf1$scenario, ocv, col = "dp_2s"),
             note = "Table 9 two-stage 1-quarter price impact, percent"),
  data.table(key_ = paste0("dpky19_", cf1$scenario), value = cf1$dp_ky19, old_value = sapply(cf1$scenario, ocv, col = "dp_ky19"),
             note = "Table 9 KY19 column, percent"),
  data.table(key_ = paste0("visshare_", cf1$scenario), value = cf1$vis_share, old_value = sapply(cf1$scenario, ocv, col = "vis_share"),
             note = "Table 9 Stage-1 visibility share, percent; intro '7% to 16%' = Comb_A13F / Comb_AMF (old text used Comb_0.10 / Comb_0.25)"),
  data.table(key_ = c(paste0("ci_lo_", colnames(kr_cf1)), paste0("ci_hi_", colnames(kr_cf1))),
             value = c(cf1_ci$lo, cf1_ci$hi), old_value = c(sapply(1:5, okr, p = 0.025), sapply(1:5, okr, p = 0.975)),
             note = "Table 9 brackets, 2,000 KR draws"),
  data.table(key_ = "N_band", value = nrow(band), old_value = 600, note = "Panel B stock-quarters"),
  data.table(key_ = c("sp400_share_all_2005_2017", "sp400_share_all_2015_2017", "sp400_share_event_2005_2017", "sp400_share_event_2015_2017"),
             value = migr$share_pct, old_value = c(32.3, 40.2, 100 * 94 / 229, 100 * 29 / 57),
             note = "Sec 6.1: old text 32.3% / 40.2% were console-only (base unclear); old CSV gives 94/229 and 29/57 on the event sample"),
  data.table(key_ = c("did_ret_pct_2005_2017", "did_ret_se_2005_2017"), value = c(did_ret[1, did_pct], did_ret[1, se_pct]),
             old_value = if (is.null(oa)) c(NA, NA) else c(oa[sample == "All_2005_2017", did_qret_pct], oa[sample == "All_2005_2017", se_qret_pct]),
             note = "Sec 6.1 '+3.05%' full-quarter DiD market-adjusted return (old: retracted script 18)"),
  data.table(key_ = "hh_b0", value = L$hh_b0, old_value = 0.341, note = L$hh_src)
))
save_numbers(EX, nums)
toc("T09 done")
