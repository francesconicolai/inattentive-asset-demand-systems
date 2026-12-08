# ==============================================================================
# Attentive Asset Demand - build step B01
# File: code/build/B01_mf_panels.R
# Purpose: Active US equity mutual-fund panels on the FULL eligible universe.
#   Port of Asset_Diversion_IIA/archive/code/01_data/25_kslot_demand_panel.R with
#   one design change: no fund-level sampling. The upstream script kept a
#   hash-random, Lipper-stratified draw of ~300 funds (327 after rounding) for the
#   Stage-1 panels and the 2017-2023 holdout; every fund that passes the filters
#   is kept here. The old candidacy rule (>= 12 clean training quarters) is kept
#   only as a flag (cand12) so old and new samples can be compared.
# Inputs (read-only): IIA_WORK/iia.duckdb (qfr, fr, tna, h, fea), IIA_WORK/fattr.parquet,
#   F:/WRDS CRSP stock, CCM, Compustat funda, SDC, CRSP MF fund_summary2.
# Outputs (AAD_WORK/build): demand_stock_q, mf_fq, mf_stage2, mf_z_ky, mf_u_lip,
#   mf_stage1_cre (training, choice-based non-entrant subsample with IPW),
#   mf_stage1_fe, mf_test_full (2017-2023, unsubsampled), mf_test_cb (2017-2023,
#   same choice-based subsample with IPW), mf_s1_full/ (all choice sets, all
#   fund-quarters, partitioned by q_idx), mf_fk_mundlak_train, mf_f_q0, mf_funds.
# Sample flow: out/sample_flow.csv (script = B01_mf_panels).
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(arrow); library(data.table) })

SCR <- "B01_mf_panels"
t0 <- proc.time()[3]
P <- p_build
fl <- function(step, desc, n_f = NA, n_fq = NA, n_rows = NA, entity = "funds")
  flow_log(SCR, step, desc, n_f, n_fq, n_rows, entity)

# ---- 1. Quarterly CRSP-Compustat stock characteristics -----------------------
if (!file.exists(P("demand_stock_q.parquet"))) {
  cat("Building demand_stock_q.parquet from WRDS CRSP-Compustat...\n")
  con0 <- db_connect_mem()
  db_exec(con0, "
    CREATE TABLE msf_m AS
    SELECT permno::BIGINT AS k, last_day(CAST(date AS DATE)) AS mo, ret,
           abs(prc) * shrout / 1000.0 AS me, hsiccd::BIGINT AS hsiccd
    FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
    WHERE date >= '1999-01-01' AND date <= '2024-03-31'")
  db_exec(con0, "
    CREATE TABLE nm AS
    SELECT permno::BIGINT AS k, CAST(namedt AS DATE) AS namedt,
           CAST(nameendt AS DATE) AS nameendt, shrcd, exchcd
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')")
  db_exec(con0, "
    CREATE TABLE lnk AS
    SELECT gvkey, lpermno::BIGINT AS k, CAST(linkdt AS DATE) AS linkdt,
           coalesce(CAST(linkenddt AS DATE), DATE '2100-01-01') AS linkenddt
    FROM read_parquet('{WRDS}/crsp_a_ccm/ccmxpf_lnkhist/*.parquet')
    WHERE linktype IN ('LU', 'LC') AND linkprim IN ('P', 'C')")
  db_exec(con0, "
    CREATE TABLE fa AS
    SELECT gvkey, CAST(datadate AS DATE) AS datadate,
           \"at\" AS at_, seq, ceq, pstk, pstkrv, pstkl, txditc, lt, revt, cogs, xsga, xint, dvc
    FROM read_parquet('{WRDS}/comp_na_daily_all/funda/*.parquet')
    WHERE indfmt = 'INDL' AND datafmt = 'STD' AND popsrc = 'D' AND consol = 'C'
      AND datadate >= '1997-01-01'")
  db_exec(con0, "
    CREATE TABLE be AS
    SELECT gvkey, datadate,
           coalesce(seq, ceq + coalesce(pstk, 0), at_ - lt) + coalesce(txditc, 0) - coalesce(pstkrv, pstkl, pstk, 0) AS be,
           at_,
           CASE WHEN cogs IS NOT NULL OR xsga IS NOT NULL OR xint IS NOT NULL
                THEN revt - coalesce(cogs, 0) - coalesce(xsga, 0) - coalesce(xint, 0) END AS op_num,
           dvc,
           CASE WHEN lag(at_) OVER (PARTITION BY gvkey ORDER BY datadate) > 0
                THEN at_ / lag(at_) OVER (PARTITION BY gvkey ORDER BY datadate) - 1.0 END AS inv
    FROM fa")
  db_exec(con0, "
    CREATE TABLE mkt_m AS
    SELECT mo, sum(me * ret) / nullif(sum(me), 0) AS rm
    FROM (SELECT k, mo, ret, lag(me) OVER (PARTITION BY k ORDER BY mo) AS me FROM msf_m)
    WHERE ret IS NOT NULL AND me > 0 GROUP BY mo")
  db_exec(con0, "
    CREATE TABLE qtrs AS
    SELECT DISTINCT mo AS qtr FROM msf_m
    WHERE month(mo) IN (3, 6, 9, 12) AND mo >= '2002-03-31' AND mo <= '2023-12-31' ORDER BY qtr")
  sq <- db_query(con0, "
    WITH base AS (
      SELECT m.k, m.mo AS qtr, m.me, coalesce(m.hsiccd // 100, 0) AS sic2
      FROM msf_m m JOIN qtrs q ON q.qtr = m.mo
      JOIN nm ON nm.k = m.k AND m.mo BETWEEN nm.namedt AND nm.nameendt
      WHERE nm.shrcd IN (10, 11) AND nm.exchcd IN (1, 2, 3) AND m.me > 0
    ),
    acc AS (
      SELECT b.k, b.qtr, arg_max(be.be, be.datadate) AS be, arg_max(be.op_num, be.datadate) AS opn,
             arg_max(be.dvc, be.datadate) AS dvc, arg_max(be.inv, be.datadate) AS inv
      FROM base b JOIN lnk l ON l.k = b.k AND b.qtr BETWEEN l.linkdt AND l.linkenddt
      JOIN be ON be.gvkey = l.gvkey
        AND be.datadate <= last_day(date_trunc('month', b.qtr) - INTERVAL 6 MONTH)
        AND be.datadate >  last_day(date_trunc('month', b.qtr) - INTERVAL 20 MONTH)
      GROUP BY 1, 2
    ),
    mom_cte AS (
      SELECT b.k, b.qtr, exp(sum(ln(greatest(1.0 + r.ret, 1e-6)))) - 1.0 AS mom, count(*) AS n_m
      FROM base b JOIN msf_m r ON r.k = b.k
        AND r.mo <= last_day(date_trunc('month', b.qtr) - INTERVAL 1 MONTH)
        AND r.mo >  last_day(date_trunc('month', b.qtr) - INTERVAL 12 MONTH)
      WHERE r.ret IS NOT NULL GROUP BY 1, 2
    ),
    beta_cte AS (
      SELECT b.k, b.qtr, covar_samp(r.ret, mk.rm) / nullif(var_samp(mk.rm), 0) AS beta, count(*) AS n_b
      FROM base b JOIN msf_m r ON r.k = b.k
        AND r.mo <= b.qtr AND r.mo > last_day(date_trunc('month', b.qtr) - INTERVAL 36 MONTH)
      JOIN mkt_m mk ON mk.mo = r.mo WHERE r.ret IS NOT NULL GROUP BY 1, 2
    ),
    qret_cte AS (
      SELECT b.k, b.qtr, exp(sum(ln(greatest(1.0 + r.ret, 1e-6)))) - 1.0 AS ret_q
      FROM base b JOIN msf_m r ON r.k = b.k
        AND r.mo <= b.qtr AND r.mo > last_day(date_trunc('month', b.qtr) - INTERVAL 3 MONTH)
      WHERE r.ret IS NOT NULL GROUP BY 1, 2
    )
    SELECT b.k, b.qtr, b.me, ln(b.me) AS lme, b.sic2,
           CASE WHEN a.be > 0 THEN ln(a.be) END AS lbe,
           CASE WHEN a.be > 0 THEN a.be / b.me END AS bm,
           CASE WHEN a.be > 0 THEN a.opn / a.be END AS op,
           a.inv,
           CASE WHEN a.be > 0 THEN greatest(coalesce(a.dvc, 0.0), 0.0) / a.be END AS dbe,
           CASE WHEN mc.n_m >= 8 THEN mc.mom END AS mom,
           CASE WHEN bc.n_b >= 18 THEN bc.beta END AS beta,
           qr.ret_q
    FROM base b
    LEFT JOIN acc a ON a.k = b.k AND a.qtr = b.qtr
    LEFT JOIN mom_cte mc ON mc.k = b.k AND mc.qtr = b.qtr
    LEFT JOIN beta_cte bc ON bc.k = b.k AND bc.qtr = b.qtr
    LEFT JOIN qret_cte qr ON qr.k = b.k AND qr.qtr = b.qtr")
  dbDisconnect(con0, shutdown = TRUE)
  sq[, qtr := as.IDate(qtr)]
  for (v in c("bm", "op", "inv", "dbe", "mom", "beta", "ret_q")) {
    sq[!is.na(get(v)), (v) := wins(get(v), 0.01), by = qtr]
  }
  write_parquet(sq, P("demand_stock_q.parquet"))
} else {
  sq <- setDT(read_parquet(P("demand_stock_q.parquet")))
}
fl("S01", "CRSP common stocks (shrcd 10/11, NYSE/AMEX/Nasdaq), quarter-ends 2002-2023",
   n_f = uniqueN(sq$k), n_fq = nrow(sq), entity = "stocks")

# ---- 2. Fund-quarters, event exclusions --------------------------------------
con <- db_connect_with_iia()
fq_raw <- db_query(con, "
  SELECT q.f, CAST(q.r AS DATE) AS qtr, q.eqv, fr.nh,
         t.tna * 1e6 AS tna_d, fa.lipper
  FROM iia.qfr q JOIN iia.fr fr ON fr.f = q.f AND fr.r = q.r
  LEFT JOIN iia.tna t ON t.f = q.f AND last_day(t.d) = q.r
  LEFT JOIN read_parquet('{IIA}/fattr.parquet') fa ON fa.f = q.f
  WHERE q.r >= '2000-03-31' AND q.r <= '2023-12-31'")
fl("F01", "CRSP MF active domestic-equity portfolio-quarters with holdings (upstream qfr: ED objective, no CRSP index/ETF flag), 2002Q4-2023Q4",
   uniqueN(fq_raw$f), nrow(fq_raw))

# Passive-fund screen of Sammon and Shim (2024), following Appel, Gormley and Keim
# (2016): a share class-year is passive if CRSP flags it as an ETF or index fund,
# or its name contains an index string (case-sensitive list, plus "index" in any
# case). A portfolio-year is passive if ANY of its share classes is. Port of
# MF Learning/code/reference/SammonShim/code_datacleaning/2_identify_passive_funds.do.
idx_strings <- c("Index", "Idx", "Indx", "Ind ", "S & P", "S and P", "S&P", "SandP", "SP",
                 "DOW", "Dow", "DJ", "MSCI", "Bloomberg", "KBW", "NASDAQ", "NYSE", "STOXX",
                 "FTSE", "Wilshire", "Morningstar", "100", "400", "500", "600", "900",
                 "1000", "1500", "2000", "5000")
name_sql <- paste0("(", paste(sprintf("contains(fund_name, '%s')", idx_strings), collapse = " OR "),
                   " OR contains(lower(fund_name), 'index'))")
passive_fy <- db_query(con, sprintf("
  SELECT crsp_portno::BIGINT AS f, year(CAST(caldt AS DATE)) AS yr,
         max(CASE WHEN coalesce(trim(et_flag), '') <> '' OR coalesce(trim(index_fund_flag), '') <> '' THEN 1 ELSE 0 END) AS p_flag,
         max(CASE WHEN fund_name IS NOT NULL AND %s THEN 1 ELSE 0 END) AS p_name
  FROM read_parquet('{MF:fund_summary2}', union_by_name=true)
  WHERE crsp_portno IS NOT NULL GROUP BY 1, 2", name_sql))
fq_raw[, yr := year(as.IDate(qtr))]
fq_raw <- merge(fq_raw, passive_fy, by = c("f", "yr"), all.x = TRUE)
fq_raw[is.na(p_flag), p_flag := 0L][is.na(p_name), p_name := 0L]
fl("F01a", "  passive by CRSP index/ETF flag in that year (Sammon-Shim)", fq_raw[p_flag == 1L, uniqueN(f)], fq_raw[p_flag == 1L, .N])
fl("F01b", "  passive by fund-name index string in that year (Sammon-Shim / AGK)", fq_raw[p_name == 1L, uniqueN(f)], fq_raw[p_name == 1L, .N])
fq_raw <- fq_raw[p_flag == 0L & p_name == 0L][, c("yr", "p_flag", "p_name") := NULL]
fl("F01c", "  active after the Sammon-Shim passive screen", uniqueN(fq_raw$f), nrow(fq_raw))

cash_holders <- db_query(con, "SELECT DISTINCT f, CAST(r0 AS DATE) AS r0 FROM iia.fea WHERE wj > 0")
stk_ev <- db_query(con, "
  WITH dl AS (
    SELECT CAST(permno AS BIGINT) AS j, CAST(dlstdt AS DATE) AS D
    FROM read_parquet('{WRDS}/crsp_a_stock/msedelist/*.parquet')
    WHERE dlstcd = 231 AND CAST(dlstdt AS DATE) BETWEEN DATE '2002-06-01' AND DATE '2023-06-30'),
  nm AS (
    SELECT DISTINCT CAST(permno AS BIGINT) AS permno, substr(ncusip, 1, 6) AS cusip6,
           CAST(namedt AS DATE) AS namedt, CAST(nameendt AS DATE) AS nameendt, shrcd
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet') WHERE ncusip IS NOT NULL),
  dl_c AS (
    SELECT dl.j, dl.D, nm.cusip6
    FROM dl JOIN nm ON nm.permno = dl.j AND dl.D BETWEEN nm.namedt AND nm.nameendt AND nm.shrcd IN (10, 11)),
  sdc AS (
    SELECT substr(master_cusip, 1, 6) AS tcusip6, CAST(dateann AS DATE) AS A, CAST(dateeff AS DATE) AS E
    FROM read_parquet('{WRDS}/tr_sdc_ma/wrds_ma_details/*.parquet')
    WHERE status = 'Completed' AND tpublic = 'Public'
      AND dateann IS NOT NULL AND dateeff IS NOT NULL
      AND form IN ('Merger', 'Acq. Rem. Int.', 'Acq. Maj. Int.')
      AND (pctacq >= 50 OR pctacq IS NULL) AND pct_stk = 100 AND (pct_cash = 0 OR pct_cash IS NULL))
  SELECT DISTINCT dc.j, s.A, dc.D
  FROM dl_c dc JOIN sdc s ON s.tcusip6 = dc.cusip6
    AND abs(date_diff('day', s.E, dc.D)) <= 10 AND date_diff('day', s.A, dc.D) BETWEEN 0 AND 365")
duckdb_register(con, "stk_ev_tmp", stk_ev)
stk_holders <- db_query(con, "
  SELECT DISTINCT h.f, CAST(h.r AS DATE) AS r0, e.D AS delist_dt
  FROM stk_ev_tmp e JOIN iia.h h ON h.k = e.j AND h.mv > 0
    AND CAST(h.r AS DATE) <= e.A AND CAST(h.r AS DATE) > e.A - INTERVAL 120 DAY")
f_meta <- db_query(con, "
  SELECT crsp_portno::BIGINT AS f, last_day(CAST(caldt AS DATE)) AS qtr,
         min(CAST(first_offer_dt AS DATE)) AS launch_dt, max(CAST(mgr_dt AS DATE)) AS mgr_dt
  FROM read_parquet('{MF:fund_summary2}', union_by_name=true)
  WHERE crsp_portno IS NOT NULL AND caldt >= '2002-01-01'
  GROUP BY 1, 2")

fq_raw[, qtr := as.IDate(qtr)]
all_qtrs <- sort(unique(fq_raw$qtr))
q_map <- data.table(qtr = all_qtrs, q_idx = seq_along(all_qtrs))
fq_raw <- merge(fq_raw, q_map, by = "qtr")
sq[, qtr := as.IDate(qtr)]
sq <- merge(sq, q_map, by = "qtr", all.x = TRUE)

fq_raw[, eq_to_tna := eqv / tna_d]
fq_raw[, A_f := fifelse(!is.na(tna_d) & eq_to_tna >= 0.50 & eq_to_tna <= 1.05,
                        pmax(tna_d, eqv / 0.99), eqv / 0.934)]
fq_raw[, w0 := pmax(1.0 - eqv / A_f, 0.01)]
setorder(fq_raw, f, q_idx)
fq_raw[, nh_l1 := fifelse(shift(q_idx, 1L) == q_idx - 1L, shift(nh, 1L), NA_integer_), by = f]

cash_holders[, r0 := as.IDate(r0)]
cash_holders <- merge(cash_holders, q_map, by.x = "r0", by.y = "qtr", all.x = TRUE)
if (any(is.na(cash_holders$q_idx))) {
  mi <- which(is.na(cash_holders$q_idx))
  cash_holders[mi, q_idx := q_map$q_idx[findInterval(r0, q_map$qtr, all.inside = TRUE)]]
}
excl_cash <- unique(rbindlist(lapply(-1:2, function(d) cash_holders[!is.na(q_idx), .(f, q_idx = q_idx + d)])))
stk_holders[, `:=`(r0 = as.IDate(r0), delist_dt = as.IDate(delist_dt))]
stk_holders[, q_r0 := q_map$q_idx[findInterval(r0, q_map$qtr, all.inside = TRUE)]]
stk_holders[, q_d  := q_map$q_idx[findInterval(delist_dt, q_map$qtr, all.inside = TRUE)]]
excl_stk <- unique(stk_holders[!is.na(q_r0) & !is.na(q_d) & q_d >= q_r0 - 1L,
  .(q_idx = seq(q_r0 - 1L, q_d + 4L)), by = .(f, q_r0, q_d)][, .(f, q_idx)])
f_meta[, `:=`(qtr = as.IDate(qtr), launch_dt = as.IDate(launch_dt), mgr_dt = as.IDate(mgr_dt))]
f_meta[, mgr_chg := as.integer(!is.na(mgr_dt) & as.numeric(qtr - mgr_dt) >= 0 & as.numeric(qtr - mgr_dt) <= 95)]
excl_mgr <- merge(f_meta[mgr_chg == 1L, .(f, qtr)], q_map, by = "qtr")[, .(f, q_idx)]
f_launch <- f_meta[!is.na(launch_dt), .(launch_dt = min(launch_dt)), by = f]
fq_first <- fq_raw[, .SD[which.min(q_idx)], by = f]
excl_lnch <- merge(fq_first, f_launch, by = "f")[
  as.numeric(qtr - launch_dt) >= -30 & as.numeric(qtr - launch_dt) <= 185, .(f, q_idx)]
excl_fq <- unique(rbindlist(list(excl_cash, excl_stk, excl_mgr, excl_lnch)))
excl_fq[, excl_event := 1L]
fq_raw <- merge(fq_raw, excl_fq, by = c("f", "q_idx"), all.x = TRUE)
fq_raw[is.na(excl_event), excl_event := 0L]
fq_raw[, is_train := as.integer(qtr <= as.IDate(TRAIN_END))]

# Sample flow on fund-quarters
fl("F02", "  with Lipper class", fq_raw[!is.na(lipper), uniqueN(f)], fq_raw[!is.na(lipper), .N])
fl("F03", "  and 20-200 holdings", fq_raw[!is.na(lipper) & nh %between% c(NH_MIN, NH_MAX), uniqueN(f)],
   fq_raw[!is.na(lipper) & nh %between% c(NH_MIN, NH_MAX), .N])
sel4 <- fq_raw[!is.na(lipper) & nh %between% c(NH_MIN, NH_MAX) & q_idx >= 14 & nh_l1 %between% c(NH_MIN, NH_MAX)]
fl("F04", "  and quarter >= 2006Q1 (12-quarter lookback) with lagged 20-200 holdings",
   uniqueN(sel4$f), nrow(sel4))
fl("F05", "  of which event quarters (cash/stock merger, manager change, launch)",
   sel4[excl_event == 1L, uniqueN(f)], sel4[excl_event == 1L, .N])
fl("F06", "  non-event, training 2006Q1-2016Q4", sel4[excl_event == 0L & is_train == 1L, uniqueN(f)],
   sel4[excl_event == 0L & is_train == 1L, .N])
fl("F07", "  non-event, holdout 2017Q1-2023Q4", sel4[excl_event == 0L & is_train == 0L, uniqueN(f)],
   sel4[excl_event == 0L & is_train == 0L, .N])

# ---- 3. Panels in a file-backed DuckDB (full universe is larger than memory) --
dbDisconnect(con, shutdown = TRUE)
dbfile <- P("b01_work.duckdb")
if (file.exists(dbfile)) file.remove(dbfile)
con2 <- .db_settings(dbConnect(duckdb::duckdb(dbfile)))
dbExecute(con2, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))

sq_clean <- sq[!is.na(q_idx) & !is.na(lme) & !is.na(lbe) & !is.na(op) &
               !is.na(inv) & !is.na(dbe) & !is.na(beta),
               .(k, q_idx, qtr, me, lme, lbe, bm, op, inv, dbe, mom, beta, sic2)]
fl("S02", "  stock-quarters with lme, lbe, op, inv, dbe, beta", uniqueN(sq_clean$k), nrow(sq_clean),
   entity = "stocks")
dbWriteTable(con2, "fq_r", fq_raw[, .(f, q_idx, qtr, A_f, w0, nh, nh_l1, lipper, excl_event, is_train)])
dbWriteTable(con2, "sq_r", sq_clean)
dbWriteTable(con2, "q_map", q_map)

db_exec(con2, "
  CREATE TABLE hq_r AS
  SELECT h.f, qm.q_idx, h.k, h.mv, h.mv / fq.A_f AS w_tot
  FROM iia.h h
  JOIN q_map qm ON qm.qtr = CAST(h.r AS DATE)
  JOIN fq_r fq ON fq.f = h.f AND fq.q_idx = qm.q_idx
  WHERE h.mv > 0")
n_h <- flow_counts(con2, "hq_r")
fl("H01", "Holdings (mv > 0) of those fund-quarters", n_h$n_f, n_h$n_fq, n_h$n_rows)

# KY19 counterfactual-AUM instrument (all funds)
db_exec(con2, "
  CREATE TABLE u_ky AS
  SELECT DISTINCT fq.f, fq.q_idx, h.k
  FROM fq_r fq JOIN hq_r h ON h.f = fq.f AND h.q_idx BETWEEN fq.q_idx - 11 AND fq.q_idx
  SEMI JOIN sq_r s ON s.k = h.k AND s.q_idx = fq.q_idx WHERE fq.q_idx >= 13")
db_exec(con2, "CREATE TABLE u_ky_cnt AS SELECT f, q_idx, count(*) AS u_n FROM u_ky GROUP BY 1, 2")
db_exec(con2, "
  CREATE TABLE z_ky_tot AS
  SELECT u.q_idx, u.k, sum(fq.A_f / uc.u_n) AS z_tot
  FROM u_ky u JOIN fq_r fq ON fq.f = u.f AND fq.q_idx = u.q_idx
  JOIN u_ky_cnt uc ON uc.f = u.f AND uc.q_idx = u.q_idx GROUP BY 1, 2")

# Stage-2 panel: positive holdings (unchanged design; already full universe upstream)
db_exec(con2, sprintf("
  COPY (
  SELECT h.f, h.q_idx, fq.qtr, fq.lipper, fq.A_f, fq.w0, fq.nh, fq.excl_event, fq.is_train,
         h.k, h.w_tot, ln(h.w_tot / fq.w0) AS y_ky,
         s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta,
         ln(greatest(zk.z_tot - fq.A_f / uc.u_n, 1e3)) AS iv_lme_ky
  FROM hq_r h JOIN fq_r fq ON fq.f = h.f AND fq.q_idx = h.q_idx
  JOIN sq_r s ON s.k = h.k AND s.q_idx = h.q_idx
  JOIN u_ky_cnt uc ON uc.f = h.f AND uc.q_idx = h.q_idx
  JOIN z_ky_tot zk ON zk.k = h.k AND zk.q_idx = h.q_idx
  WHERE fq.q_idx >= 13 AND fq.nh BETWEEN %d AND %d AND fq.lipper IS NOT NULL
  ) TO '%s' (FORMAT parquet)", NH_MIN, NH_MAX, P("mf_stage2.parquet")))
n_s2 <- flow_counts(con2, sprintf("read_parquet('%s')", P("mf_stage2.parquet")))
fl("P01", "Stage-2 panel: positive holdings with characteristics and instrument (2005Q4-2023Q4)",
   n_s2$n_f, n_s2$n_fq, n_s2$n_rows)

# Valid Lipper classes and predetermined peer universe
db_exec(con2, sprintf("
  CREATE TABLE lip_valid AS
  SELECT lipper, count(DISTINCT f) AS nf_tot FROM fq_r
  WHERE lipper IS NOT NULL AND nh BETWEEN %d AND %d AND q_idx >= 13 AND is_train = 1
  GROUP BY 1 HAVING count(DISTINCT f) >= 10", NH_MIN, NH_MAX))
db_exec(con2, sprintf("
  CREATE TABLE lip_h_q AS
  SELECT DISTINCT fq.lipper, fq.q_idx, h.k
  FROM fq_r fq JOIN lip_valid lv ON lv.lipper = fq.lipper
  JOIN hq_r h ON h.f = fq.f AND h.q_idx = fq.q_idx WHERE fq.nh BETWEEN %d AND %d", NH_MIN, NH_MAX))
db_exec(con2, "
  CREATE TABLE u_lip AS
  SELECT DISTINCT q.lipper, q.q_idx, lh.k
  FROM (SELECT DISTINCT lipper, q_idx FROM fq_r WHERE q_idx >= 14 AND lipper IN (SELECT lipper FROM lip_valid)) q
  JOIN lip_h_q lh ON lh.lipper = q.lipper AND lh.q_idx BETWEEN q.q_idx - 12 AND q.q_idx - 1
  SEMI JOIN sq_r s ON s.k = lh.k AND s.q_idx = q.q_idx")

# FULL eligible universe (replaces the upstream 300-fund draw)
db_exec(con2, sprintf("
  CREATE TABLE s1_funds AS
  SELECT f, any_value(lipper) AS lipper,
         count(*) FILTER (WHERE is_train = 1 AND excl_event = 0) AS n_q_train_clean,
         count(*) FILTER (WHERE is_train = 0 AND excl_event = 0) AS n_q_test_clean
  FROM fq_r
  WHERE q_idx >= 14 AND nh BETWEEN %d AND %d AND nh_l1 BETWEEN %d AND %d
    AND lipper IN (SELECT lipper FROM lip_valid)
  GROUP BY f", NH_MIN, NH_MAX, NH_MIN, NH_MAX))
db_exec(con2, "ALTER TABLE s1_funds ADD COLUMN cand12 INTEGER")
db_exec(con2, "UPDATE s1_funds SET cand12 = CASE WHEN n_q_train_clean >= 12 THEN 1 ELSE 0 END")
nf <- db_query(con2, "SELECT count(*) n, sum(cand12) n12, sum(CASE WHEN n_q_train_clean > 0 THEN 1 ELSE 0 END) ntr FROM s1_funds")
fl("F08", "Stage-1 universe: funds in Lipper classes with >= 10 training funds (no fund sampling)", nf$n)
fl("F09", "  of which with >= 12 clean training quarters (old candidacy rule; flag cand12)", nf$n12)
assert_min(nf$n, 1500, "Stage-1 fund universe")

# Full, unsubsampled choice sets for every fund-quarter (all funds, all quarters,
# event quarters flagged). Replaces the old kslot_full_u_eval.parquet, which held
# 481 sampled funds at three quarters. Built one quarter at a time and written
# straight to a hive-partitioned parquet dataset (q_idx=<q>/part.parquet; the
# partition column is not stored in the files), then exposed as a view. A single
# monolithic CREATE TABLE over all quarters ran > 110 min without finishing.
dir_full <- P("mf_s1_full")
if (dir.exists(dir_full)) unlink(dir_full, recursive = TRUE)
dir.create(dir_full)
db_exec(con2, sprintf("
  CREATE TABLE fqs_all AS
  SELECT fq.f, fq.q_idx, fq.qtr, sf.lipper, fq.A_f, fq.w0, fq.nh, fq.nh_l1, fq.excl_event, fq.is_train
  FROM fq_r fq JOIN s1_funds sf ON sf.f = fq.f
  WHERE fq.q_idx >= 14 AND fq.nh BETWEEN %d AND %d AND fq.nh_l1 BETWEEN %d AND %d",
  NH_MIN, NH_MAX, NH_MIN, NH_MAX))
qs_s1 <- db_query(con2, "SELECT DISTINCT q_idx FROM fqs_all ORDER BY 1")$q_idx
cov_acc <- c(n_act = 0, n_cov = 0)
for (q_ in qs_s1) {
  t_q <- proc.time()[3]
  db_exec(con2, sprintf("
    CREATE OR REPLACE TEMP TABLE s1_q AS
    WITH fqs AS (SELECT * FROM fqs_all WHERE q_idx = %1$d),
    hq_win AS (SELECT h.f, h.q_idx, h.k FROM hq_r h SEMI JOIN fqs ON fqs.f = h.f
               WHERE h.q_idx BETWEEN %1$d - 12 AND %1$d),
    sq_q AS (SELECT * FROM sq_r WHERE q_idx = %1$d),
    base_k AS (
      SELECT fqs.f, ul.k FROM fqs JOIN u_lip ul ON ul.lipper = fqs.lipper AND ul.q_idx = %1$d
      UNION
      SELECT hp.f, hp.k FROM hq_win hp SEMI JOIN sq_q s ON s.k = hp.k
      WHERE hp.q_idx BETWEEN %1$d - 12 AND %1$d - 1)
    SELECT fqs.f, fqs.q_idx, fqs.qtr, fqs.lipper, fqs.A_f, fqs.w0, fqs.nh, fqs.nh_l1,
           fqs.excl_event, fqs.is_train, bk.k,
           CASE WHEN h1.k IS NOT NULL THEN 1 ELSE 0 END AS D,
           CASE WHEN h0.k IS NOT NULL THEN 1 ELSE 0 END AS D_l1,
           s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta,
           ln(greatest(zk.z_tot - CASE WHEN uk.k IS NOT NULL THEN fqs.A_f / uc.u_n ELSE 0.0 END, 1e3)) AS iv_lme_ky
    FROM base_k bk JOIN fqs ON fqs.f = bk.f
    JOIN sq_q s ON s.k = bk.k
    JOIN z_ky_tot zk ON zk.k = bk.k AND zk.q_idx = %1$d
    LEFT JOIN (SELECT f, k FROM u_ky WHERE q_idx = %1$d) uk ON uk.f = bk.f AND uk.k = bk.k
    LEFT JOIN (SELECT f, u_n FROM u_ky_cnt WHERE q_idx = %1$d) uc ON uc.f = bk.f
    LEFT JOIN (SELECT f, k FROM hq_win WHERE q_idx = %1$d) h1 ON h1.f = bk.f AND h1.k = bk.k
    LEFT JOIN (SELECT f, k FROM hq_win WHERE q_idx = %1$d - 1) h0 ON h0.f = bk.f AND h0.k = bk.k", q_))
  dq_ <- file.path(dir_full, sprintf("q_idx=%d", q_)); dir.create(dq_)
  db_exec(con2, sprintf("COPY (SELECT * EXCLUDE (q_idx) FROM s1_q) TO '%s' (FORMAT parquet)",
                        file.path(dq_, "part.parquet")))
  # coverage of actual holdings (with characteristics) by the choice set, this quarter
  cv_ <- db_query(con2, sprintf("
    WITH act_h AS (
      SELECT h.f, h.k FROM hq_r h JOIN fqs_all fq ON fq.f = h.f AND fq.q_idx = h.q_idx
      SEMI JOIN sq_r s ON s.k = h.k AND s.q_idx = h.q_idx WHERE h.q_idx = %d)
    SELECT count(*) AS n_act, count(u.k) AS n_cov
    FROM act_h a LEFT JOIN s1_q u ON u.f = a.f AND u.k = a.k", q_))
  cov_acc <- cov_acc + c(cv_$n_act, cv_$n_cov)
  n_q_ <- db_query(con2, "SELECT count(*) n FROM s1_q")$n
  cat(sprintf("[s1_full] q_idx=%d rows=%s (%.1fs)\n", q_, format(n_q_, big.mark = ","), proc.time()[3] - t_q))
}
db_exec(con2, "DROP TABLE IF EXISTS s1_q")
db_exec(con2, sprintf("CREATE VIEW s1_full AS SELECT * FROM read_parquet('%s/*/*.parquet', hive_partitioning = true)",
                      dir_full))
n_full <- flow_counts(con2, "s1_full")
fl("P02", "Stage-1 choice sets (12q Lipper peers + own 12q holdings), all fund-quarters",
   n_full$n_f, n_full$n_fq, n_full$n_rows)
fl("P03", sprintf("  choice sets cover %.2f%% of actual holdings with characteristics",
                  100 * cov_acc[["n_cov"]] / cov_acc[["n_act"]]), n_rows = cov_acc[["n_cov"]])

db_exec(con2, "
  CREATE TABLE f_q0 AS
  SELECT f, min(q_idx) AS q0_f, avg(lbe) AS mf_lbe, avg(op) AS mf_op, avg(inv) AS mf_inv,
         avg(dbe) AS mf_dbe, avg(beta) AS mf_beta, avg(lme) AS mf_lme
  FROM s1_full WHERE is_train = 1 GROUP BY f")
db_exec(con2, "
  CREATE TABLE fk_mundlak_train AS
  WITH tr AS (SELECT * FROM s1_full WHERE is_train = 1),
  mq AS (SELECT f, k, min(q_idx) AS q0_fk, arg_min(D, q_idx) AS D_fk0 FROM tr GROUP BY f, k)
  SELECT tr.f, tr.k, mq.q0_fk, mq.D_fk0,
         CASE WHEN mq.q0_fk > fq0.q0_f THEN 1 ELSE 0 END AS late_entry,
         count(*) FILTER (WHERE tr.q_idx > mq.q0_fk AND tr.excl_event = 0) AS T_fk_est,
         sum(tr.D) FILTER (WHERE tr.q_idx > mq.q0_fk AND tr.excl_event = 0) AS sum_D_fk_est,
         avg(tr.lbe) AS m_lbe, avg(tr.op) AS m_op, avg(tr.inv) AS m_inv,
         avg(tr.dbe) AS m_dbe, avg(tr.beta) AS m_beta, avg(tr.lme) AS m_lme
  FROM tr JOIN mq ON mq.f = tr.f AND mq.k = tr.k JOIN f_q0 fq0 ON fq0.f = tr.f
  GROUP BY tr.f, tr.k, mq.q0_fk, mq.D_fk0, fq0.q0_f")

# ---- 4. Training panels --------------------------------------------------------
db_exec(con2, sprintf("
  COPY (
  SELECT s.f, s.q_idx, s.qtr, s.lipper, s.nh, s.nh_l1, s.k, s.D, s.D_l1,
         m.D_fk0, m.late_entry, m.m_lbe, m.m_op, m.m_inv, m.m_dbe, m.m_beta, m.m_lme,
         s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta, s.iv_lme_ky
  FROM s1_full s JOIN fk_mundlak_train m ON m.f = s.f AND m.k = s.k
  WHERE s.is_train = 1 AND s.excl_event = 0 AND s.q_idx > m.q0_fk
    AND m.T_fk_est >= 8 AND m.sum_D_fk_est > 0 AND m.sum_D_fk_est < m.T_fk_est
  ) TO '%s' (FORMAT parquet)", P("mf_stage1_fe.parquet")))
n_fe <- flow_counts(con2, sprintf("read_parquet('%s')", P("mf_stage1_fe.parquet")))
fl("P04", "Stage-1 FE panel: training switching pairs (T >= 8, both states seen)", n_fe$n_f, n_fe$n_fq, n_fe$n_rows)

cb_select <- function(where) sprintf("
  WITH post0 AS (
    SELECT s.*, coalesce(m.D_fk0, 0) AS D_fk0, coalesce(m.late_entry, 1) AS late_entry,
           CASE WHEN m.k IS NOT NULL THEN 1 ELSE 0 END AS seen_in_train,
           CASE WHEN m.T_fk_est >= 8 AND m.sum_D_fk_est > 0 AND m.sum_D_fk_est < m.T_fk_est
                THEN 1 ELSE 0 END AS in_fe_sample,
           coalesce(m.m_lbe, fq0.mf_lbe) AS m_lbe, coalesce(m.m_op, fq0.mf_op) AS m_op,
           coalesce(m.m_inv, fq0.mf_inv) AS m_inv, coalesce(m.m_dbe, fq0.mf_dbe) AS m_dbe,
           coalesce(m.m_beta, fq0.mf_beta) AS m_beta, coalesce(m.m_lme, fq0.mf_lme) AS m_lme
    FROM s1_full s JOIN f_q0 fq0 ON fq0.f = s.f
    LEFT JOIN fk_mundlak_train m ON m.f = s.f AND m.k = s.k
    WHERE %s),
  rk AS (
    SELECT p.*,
           count(*) FILTER (WHERE D = 0 AND D_l1 = 0) OVER (PARTITION BY f, q_idx) AS n_00,
           row_number() OVER (PARTITION BY f, q_idx, D, D_l1 ORDER BY hash(f, q_idx, k, 777)) AS rn_cell
    FROM post0 p)
  SELECT f, q_idx, qtr, lipper, A_f, w0, nh, nh_l1, k, D, D_l1, D_fk0, late_entry, seen_in_train,
         in_fe_sample, m_lbe, m_op, m_inv, m_dbe, m_beta, m_lme,
         lme, lbe, op, inv, dbe, beta, iv_lme_ky, n_00,
         CASE WHEN D_l1 = 0 AND n_00 > %d THEN -ln(%d.0 / n_00) ELSE 0.0 END AS cb_offset,
         CASE WHEN D = 0 AND D_l1 = 0 AND n_00 > %d THEN n_00 / %d.0 ELSE 1.0 END AS ipw
  FROM rk WHERE D_l1 = 1 OR D = 1 OR rn_cell <= %d",
  where, N00_KEEP, N00_KEEP, N00_KEEP, N00_KEEP, N00_KEEP)

# The window in cb_select partitions by (f, q_idx), so running it one quarter at a
# time is exact; per-quarter files are then streamed into one parquet file.
cb_copy <- function(where, out) {
  tmpd <- file.path(AAD_TMP, paste0("cb_", basename(out))); unlink(tmpd, recursive = TRUE); dir.create(tmpd)
  for (q_ in qs_s1) db_exec(con2, sprintf("COPY (%s) TO '%s' (FORMAT parquet)",
    cb_select(sprintf("(%s) AND s.q_idx = %d", where, q_)), file.path(tmpd, sprintf("q%03d.parquet", q_))))
  db_exec(con2, sprintf("COPY (SELECT * FROM read_parquet('%s/*.parquet')) TO '%s' (FORMAT parquet)", tmpd, out))
  unlink(tmpd, recursive = TRUE)
}
cb_copy("s.is_train = 1 AND s.excl_event = 0 AND s.q_idx > m.q0_fk", P("mf_stage1_cre.parquet"))
n_cre <- flow_counts(con2, sprintf("read_parquet('%s')", P("mf_stage1_cre.parquet")))
fl("P05", sprintf("Stage-1 training panel 2006-2016, non-event; all incumbents and entries, %d non-entrants per fund-quarter (IPW)", N00_KEEP),
   n_cre$n_f, n_cre$n_fq, n_cre$n_rows)
assert_min(n_cre$n_f, 1500, "Stage-1 training funds")

# ---- 5. Holdout 2017-2023 (funds need training history for Mundlak means) -----
db_exec(con2, sprintf("
  COPY (
  SELECT s.f, s.q_idx, s.qtr, s.lipper, s.A_f, s.w0, s.nh, s.nh_l1, s.k, s.D, s.D_l1,
         coalesce(m.D_fk0, 0) AS D_fk0, coalesce(m.late_entry, 1) AS late_entry,
         CASE WHEN m.k IS NOT NULL THEN 1 ELSE 0 END AS seen_in_train,
         coalesce(m.m_lbe, fq0.mf_lbe) AS m_lbe, coalesce(m.m_op, fq0.mf_op) AS m_op,
         coalesce(m.m_inv, fq0.mf_inv) AS m_inv, coalesce(m.m_dbe, fq0.mf_dbe) AS m_dbe,
         coalesce(m.m_beta, fq0.mf_beta) AS m_beta, coalesce(m.m_lme, fq0.mf_lme) AS m_lme,
         s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta, s.iv_lme_ky
  FROM s1_full s JOIN f_q0 fq0 ON fq0.f = s.f
  LEFT JOIN fk_mundlak_train m ON m.f = s.f AND m.k = s.k
  WHERE s.is_train = 0 AND s.excl_event = 0
  ) TO '%s' (FORMAT parquet)", P("mf_test_full.parquet")))
n_te <- flow_counts(con2, sprintf("read_parquet('%s')", P("mf_test_full.parquet")))
n_te_all <- db_query(con2, "SELECT count(DISTINCT f) n_f, count(DISTINCT (f, q_idx)) n_fq FROM s1_full WHERE is_train = 0 AND excl_event = 0")
fl("P06", "Holdout 2017-2023 non-event fund-quarters in the Stage-1 universe", n_te_all$n_f, n_te_all$n_fq)
fl("P07", "  with a 2006-2016 training history (needed for Mundlak means); unsubsampled",
   n_te$n_f, n_te$n_fq, n_te$n_rows)
cb_copy("s.is_train = 0 AND s.excl_event = 0", P("mf_test_cb.parquet"))
n_tcb <- flow_counts(con2, sprintf("read_parquet('%s')", P("mf_test_cb.parquet")))
fl("P08", sprintf("  holdout choice-based subsample (%d non-entrants per fund-quarter, IPW)", N00_KEEP),
   n_tcb$n_f, n_tcb$n_fq, n_tcb$n_rows)
assert_min(n_te$n_f, 1000, "Holdout funds")

# ---- 6. Lookups ----------------------------------------------------------------
db_exec(con2, sprintf("COPY u_lip TO '%s' (FORMAT parquet)", P("mf_u_lip.parquet")))
db_exec(con2, sprintf("COPY z_ky_tot TO '%s' (FORMAT parquet)", P("mf_z_ky.parquet")))
db_exec(con2, sprintf("COPY fk_mundlak_train TO '%s' (FORMAT parquet)", P("mf_fk_mundlak_train.parquet")))
db_exec(con2, sprintf("COPY f_q0 TO '%s' (FORMAT parquet)", P("mf_f_q0.parquet")))
db_exec(con2, sprintf("COPY s1_funds TO '%s' (FORMAT parquet)", P("mf_funds.parquet")))
write_parquet(fq_raw, P("mf_fq.parquet"))
write_parquet(q_map, P("q_map.parquet"))

dbDisconnect(con2, shutdown = TRUE)
file.remove(dbfile)
cat(sprintf("B01_mf_panels.R finished in %.1f min.\n", (proc.time()[3] - t0) / 60))
