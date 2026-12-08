# ==============================================================================
# Inattentive Asset Demand Systems - Upstream Step U06b
# File: code/upstream/U06b_ky19_iv.R
# Purpose: Pure-WRDS construction of stock characteristics and the Koijen & Yogo
#   (2019, JPE) counterfactual-AUM market-equity instrument (IVme, IVmeBE) for
#   1980Q1-2023Q4 (fq = 80..255), replacing KY19's pre-built IV.dta.
#   Follows KY19 Stocks_Monthly.do, Beta.do, Stocks.do, Data0.do, and Data1.do:
#     - Characteristics from CRSP msf/msenames + CCM ccmxpf_lnkhist + Compustat
#       funda (6-month reporting lag), 60-month rolling market beta (min 24m),
#       winsorized at 2.5%/97.5% (divA_be at 0%/97.5%) by quarter.
#     - 13F manager panel from WRDS tr_13f/s34 + s34type1 (with KY19 mgrid split
#       on >2-quarter gap + name change), 11-quarter lookback investment universe,
#       95% persistence cutoff (Mholding >= 95), equal-weighted (IVme) and
#       book-equity-weighted (IVmeBE) counterfactual demand excluding households.
# Inputs (read-only, WRDS only):
#   - {WRDS}/crsp_a_stock/{msf,msenames}/*.parquet
#   - {WRDS}/crsp_a_ccm/ccmxpf_lnkhist/*.parquet
#   - {WRDS}/comp_na_daily_all/funda/*.parquet
#   - {WRDS}/tr_13f/{s34,s34type1}/*.parquet
# Output:
#   - IIA_WORK/iv_ky19.parquet (fdate, permno, profit, Gat, divA_be, LNbe, LNme,
#                               beta, IVme, IVmeBE)
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table); library(arrow) })

t0 <- proc.time()[3]
cat("=== U06b: Pure-WRDS KY19 characteristics & IV construction (1980Q1-2023Q4) ===\n")

FQ_MIN <- (1980L - 1960L) * 4L + 0L  # 80 = 1980Q1
FQ_MAX <- (2023L - 1960L) * 4L + 3L  # 255 = 2023Q4

con <- db_connect()

# ---- 1. Stock characteristics & 60-month rolling beta (1974-2023) -----------
cat("1. Building CRSP-Compustat quarterly stock characteristics...\n")
db_exec(con, "
  CREATE TABLE msf_m AS
  SELECT permno::INT AS permno,
         last_day(CAST(date AS DATE)) AS mo,
         abs(prc) AS prc,
         shrout / 1000.0 AS shrout,
         abs(prc) * shrout / 1000.0 AS me,
         ret, retx
  FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
  WHERE date >= '1974-01-01' AND date <= '2023-12-31' AND prc IS NOT NULL AND shrout > 0
")

db_exec(con, "
  CREATE TABLE mnames AS
  SELECT permno::INT AS permno, ncusip, shrcd::INT AS shrcd,
         CAST(namedt AS DATE) AS namedt, CAST(nameendt AS DATE) AS nameendt
  FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')
  WHERE ncusip IS NOT NULL
")

# CRSP value-weighted market return for 60-month rolling market beta
db_exec(con, "
  CREATE TABLE mkt_m AS
  SELECT mo, sum(me_l1 * ret) / nullif(sum(me_l1), 0) AS rm
  FROM (
    SELECT permno, mo, ret, lag(me) OVER (PARTITION BY permno ORDER BY mo) AS me_l1
    FROM msf_m
  )
  WHERE ret IS NOT NULL AND me_l1 > 0
  GROUP BY mo
")

# Compustat annual fundamentals (exact KY19 definitions)
db_exec(con, "
  CREATE TABLE lnk AS
  SELECT gvkey, lpermno::INT AS permno, CAST(linkdt AS DATE) AS linkdt,
         coalesce(CAST(linkenddt AS DATE), DATE '2100-01-01') AS linkenddt
  FROM read_parquet('{WRDS}/crsp_a_ccm/ccmxpf_lnkhist/*.parquet')
  WHERE linktype IN ('LU', 'LC') AND linkprim IN ('P', 'C')
")

db_exec(con, "
  CREATE TABLE fa AS
  SELECT gvkey, CAST(datadate AS DATE) AS datadate, fyear::INT AS fyear,
         \"at\" AS at_, seq, ceq, pstk, pstkrv, pstkl, txditc, lt, revt, cogs, xsga, xint, dvc
  FROM read_parquet('{WRDS}/comp_na_daily_all/funda/*.parquet')
  WHERE indfmt = 'INDL' AND datafmt = 'STD' AND popsrc = 'D' AND consol = 'C'
    AND datadate >= '1975-01-01' AND datadate <= '2023-12-31'
")

db_exec(con, "
  CREATE TABLE comp_be AS
  SELECT gvkey, datadate,
         coalesce(seq, ceq + coalesce(pstk, 0), at_ - lt) + coalesce(txditc, 0) - coalesce(pstkrv, pstkl, pstk, 0) AS be,
         CASE WHEN cogs IS NOT NULL OR xsga IS NOT NULL OR xint IS NOT NULL
              THEN revt - coalesce(cogs, 0) - coalesce(xsga, 0) - coalesce(xint, 0) END AS op_num,
         CASE WHEN at_ > 0 AND lag(at_) OVER (PARTITION BY gvkey ORDER BY datadate) > 0
                   AND fyear = lag(fyear) OVER (PARTITION BY gvkey ORDER BY datadate) + 1
              THEN ln(at_ / lag(at_) OVER (PARTITION BY gvkey ORDER BY datadate)) END AS Gat,
         greatest(coalesce(dvc, 0.0), 0.0) AS dvc
  FROM fa
")

# Quarter-end CRSP universe (shrcd 10,11,12,18 for holdings; inside = 10,11 with all chars)
db_exec(con, "
  CREATE TABLE qtrs AS
  SELECT DISTINCT mo AS qtr,
         (year(mo) - 1960) * 4 + (month(mo) // 3 - 1) AS fq
  FROM msf_m
  WHERE month(mo) IN (3, 6, 9, 12) AND year(mo) BETWEEN 1980 AND 2023
  ORDER BY fq
")

sq <- db_query(con, "
  WITH base AS (
    SELECT q.fq, m.mo AS qtr, m.permno, n.shrcd, m.prc, m.shrout, m.me
    FROM msf_m m
    JOIN qtrs q ON q.qtr = m.mo
    JOIN mnames n ON n.permno = m.permno AND m.mo BETWEEN n.namedt AND n.nameendt
    WHERE n.shrcd IN (10, 11, 12, 18) AND m.me > 0
  ),
  acc AS (
    SELECT b.fq, b.permno,
           arg_max(c.be, c.datadate) AS be,
           arg_max(c.op_num, c.datadate) AS op_num,
           arg_max(c.Gat, c.datadate) AS Gat,
           arg_max(c.dvc, c.datadate) AS dvc
    FROM base b
    JOIN lnk l ON l.permno = b.permno AND b.qtr BETWEEN l.linkdt AND l.linkenddt
    JOIN comp_be c ON c.gvkey = l.gvkey
      AND c.datadate <= last_day(date_trunc('month', b.qtr) - INTERVAL 6 MONTH)
      AND c.datadate >  last_day(date_trunc('month', b.qtr) - INTERVAL 24 MONTH)
    WHERE c.be > 0
    GROUP BY 1, 2
  ),
  beta_cte AS (
    SELECT b.fq, b.permno,
           covar_samp(r.ret, mk.rm) / nullif(var_samp(mk.rm), 0) AS beta,
           count(*) AS n_b
    FROM base b
    JOIN msf_m r ON r.permno = b.permno
      AND r.mo < b.qtr
      AND r.mo >= last_day(date_trunc('month', b.qtr) - INTERVAL 60 MONTH)
    JOIN mkt_m mk ON mk.mo = r.mo
    WHERE r.ret IS NOT NULL
    GROUP BY 1, 2
  ),
  qret_cte AS (
    SELECT b.fq, b.permno, count(*) AS n_r
    FROM base b
    JOIN msf_m r ON r.permno = b.permno
      AND r.mo <= b.qtr
      AND r.mo > last_day(date_trunc('month', b.qtr) - INTERVAL 3 MONTH)
    WHERE r.ret IS NOT NULL
    GROUP BY 1, 2
  )
  SELECT b.fq, b.permno, b.shrcd, b.prc, b.shrout, b.me,
         ln(b.me) AS LNme,
         a.be,
         CASE WHEN a.be > 0 THEN ln(a.be) END AS LNbe,
         CASE WHEN a.be > 0 THEN a.op_num / a.be END AS profit,
         a.Gat,
         CASE WHEN a.be > 0 THEN a.dvc / a.be END AS divA_be,
         CASE WHEN bc.n_b >= 24 THEN bc.beta END AS beta,
         (coalesce(qr.n_r, 0) >= 1) AS has_ret
  FROM base b
  LEFT JOIN acc a ON a.fq = b.fq AND a.permno = b.permno
  LEFT JOIN beta_cte bc ON bc.fq = b.fq AND bc.permno = b.permno
  LEFT JOIN qret_cte qr ON qr.fq = b.fq AND qr.permno = b.permno
")

# KY19 winsorization: 2.5%/97.5% for profit, Gat, beta; 0%/97.5% for divA_be on shrcd 10,11
w_ky <- function(x, lo, hi) {
  q <- quantile(x, c(lo, hi), na.rm = TRUE)
  pmin(pmax(x, q[1]), q[2])
}
for (v in c("profit", "Gat", "beta")) {
  sq[shrcd %in% c(10L, 11L) & !is.na(get(v)), (v) := w_ky(get(v), 0.025, 0.975), by = fq]
}
sq[shrcd %in% c(10L, 11L) & !is.na(divA_be), divA_be := w_ky(divA_be, 0.0, 0.975), by = fq]
sq[, inside := (shrcd %in% c(10L, 11L)) & !is.na(profit) & !is.na(Gat) &
               !is.na(divA_be) & !is.na(LNbe) & !is.na(beta) & !is.na(LNme) & has_ret]
cat(sprintf("   Stock-quarters built: %s (inside: %s, %.1fs)\n",
            format(nrow(sq), big.mark = ","), format(sq[inside == TRUE, .N], big.mark = ","),
            proc.time()[3] - t0))

# ---- 2. Clean 13F s34 + mgrid (1977Q2-2023Q4) -------------------------------
cat("2. Building clean 13F holdings with KY19 mgrid...\n")
mg <- db_query(con, "
  SELECT mgrno::INT AS mgrno,
         (year(rdate) - 1960) * 4 + (month(rdate) // 3 - 1) AS fq,
         min(upper(trim(mgrname))) AS mgrname
  FROM read_parquet('{WRDS}/tr_13f/s34type1/*.parquet')
  WHERE fdate = rdate AND year(rdate) BETWEEN 1977 AND 2023
  GROUP BY 1, 2
")
setorder(mg, mgrno, fq)
mg[, change := as.integer(!is.na(shift(fq)) & (fq > shift(fq) + 2L) & (mgrname != shift(mgrname))), by = mgrno]
mg[is.na(change), change := 0L]
mg[, mgrid := cumsum(change), by = mgrno]
mg <- mg[, .(mgrno, fq, mgrid)]

duckdb_register(con, "mg_r", mg)
db_exec(con, "
  CREATE TABLE s34_clean AS
  WITH raw AS (
    SELECT mgrno::INT AS mgrno, rdate,
           (year(rdate) - 1960) * 4 + (month(rdate) // 3 - 1) AS fq,
           cusip, sum(shares) / 1e6 AS shares
    FROM read_parquet('{WRDS}/tr_13f/s34/*.parquet')
    WHERE fdate = rdate AND year(rdate) BETWEEN 1977 AND 2023
      AND shares > 0 AND cusip IS NOT NULL
    GROUP BY 1, 2, 3, 4
  ),
  nm AS (
    SELECT permno, ncusip, namedt, nameendt
    FROM mnames WHERE shrcd IN (10, 11, 12, 18)
  )
  SELECT r.fq, r.mgrno, coalesce(m.mgrid, 0) AS mgrid, nm.permno, sum(r.shares) AS shares
  FROM raw r
  LEFT JOIN mg_r m ON m.mgrno = r.mgrno AND m.fq = r.fq
  JOIN nm ON nm.ncusip = r.cusip AND r.rdate BETWEEN nm.namedt AND nm.nameendt
  GROUP BY 1, 2, 3, 4
")
rm(mg); gc(FALSE)
cat(sprintf("   s34_clean rows: %s (%.1fs)\n",
            format(dbGetQuery(con, "SELECT count(*) FROM s34_clean")[[1]], big.mark = ","),
            proc.time()[3] - t0))

# ---- 3. Compute KY19 Data0 + Data1 counterfactual-AUM IV quarter by quarter -
cat("3. Computing KY19 IVme and IVmeBE across 1980Q1-2023Q4...\n")
duckdb_register(con, "sq_r", sq[, .(fq, permno, prc, shrout, be, inside)])

# Precompute first quarter per (mgrno, mgrid) and per permno (KY19 Data1.do lines 28-29)
db_exec(con, "CREATE TABLE first_mgr AS SELECT mgrno, mgrid, min(fq) AS fq0_m FROM s34_clean GROUP BY 1, 2")
db_exec(con, "CREATE TABLE first_stk AS SELECT permno, min(fq) AS fq0_k FROM sq_r WHERE inside GROUP BY 1")

iv_list <- vector("list", FQ_MAX - FQ_MIN + 1L)
idx <- 0L
for (q in FQ_MIN:FQ_MAX) {
  idx <- idx + 1L
  # Current holdings + 11-quarter lookback universe for active managers in quarter q
  dt <- db_query(con, sprintf("
    WITH act_m AS (
      SELECT DISTINCT mgrno, mgrid FROM s34_clean WHERE fq = %d
    ),
    lb AS (
      SELECT DISTINCT s.mgrno, s.mgrid, s.permno,
             max(CASE WHEN s.fq < %d THEN 1 ELSE 0 END) AS held_prev11
      FROM s34_clean s
      JOIN act_m a ON a.mgrno = s.mgrno AND a.mgrid = s.mgrid
      WHERE s.fq BETWEEN %d AND %d
      GROUP BY 1, 2, 3
    ),
    cur AS (
      SELECT mgrno, mgrid, permno, shares FROM s34_clean WHERE fq = %d
    ),
    cq AS (
      SELECT permno, prc, shrout, be, inside FROM sq_r WHERE fq = %d
    )
    SELECT lb.mgrno, lb.mgrid, lb.permno,
           coalesce(c.shares, 0.0) AS shares,
           lb.held_prev11,
           cq.prc, cq.shrout, cq.be, cq.inside,
           fm.fq0_m, fk.fq0_k
    FROM lb
    JOIN cq ON cq.permno = lb.permno
    LEFT JOIN cur c ON c.mgrno = lb.mgrno AND c.mgrid = lb.mgrid AND c.permno = lb.permno
    LEFT JOIN first_mgr fm ON fm.mgrno = lb.mgrno AND fm.mgrid = lb.mgrid
    LEFT JOIN first_stk fk ON fk.permno = lb.permno
  ", q, q, q - 11L, q, q, q))

  if (nrow(dt) == 0L) next

  # Cap shares at shrout and scale down if institutional sum > shrout (Holdings.do)
  dt[, shares := pmin(shares, shrout)]
  dt[, Tshares := sum(shares), by = permno]
  dt[Tshares > shrout & Tshares > 0, shares := shares / Tshares * shrout]
  dt[, holding := prc * shares]

  # Manager AUM and small-institution screen (Data0.do lines 36-39)
  ma <- dt[, .(aum = sum(holding), outaum = sum(holding * (!inside))), by = .(mgrno, mgrid)]
  ma[, small := (aum < 10) | (outaum <= 0) | (outaum >= aum)]
  dt <- merge(dt, ma[small == FALSE, .(mgrno, mgrid, aum)], by = c("mgrno", "mgrid"))
  dt <- dt[inside == TRUE]
  if (nrow(dt) == 0L) next

  # Persistence Mholding (Data1.do lines 31-41)
  if (q == FQ_MIN) {
    dt[, Mholding := 100.0]
  } else {
    dt[, Ihold := fifelse(holding > 0 & q > pmax(fq0_m, fq0_k, na.rm = TRUE),
                          100.0 * held_prev11, NA_real_)]
    dt[, Mholding := mean(Ihold, na.rm = TRUE), by = .(mgrno, mgrid)]
  }

  # Equal-weighted and BE-weighted counterfactual demand for Mholding >= 95
  dt_p <- dt[!is.na(Mholding) & Mholding >= 95.0]
  if (nrow(dt_p) == 0L) next
  dt_p[, N_u := .N, by = .(mgrno, mgrid)]
  dt_p[, sum_be := sum(be, na.rm = TRUE), by = .(mgrno, mgrid)]
  iv_q <- dt_p[, .(
    fdate = q,
    IVme   = log(sum(aum / (1.0 + N_u))),
    IVmeBE = log(sum(aum * be / sum_be))
  ), by = permno]
  iv_list[[idx]] <- iv_q

  if (idx %% 20L == 0L || q == FQ_MAX) {
    yr <- 1960L + q %/% 4L; qr <- (q %% 4L) + 1L
    cat(sprintf("   [%3d/%d] %dQ%d done (stocks=%d, %.1fs)\n",
                idx, FQ_MAX - FQ_MIN + 1L, yr, qr, nrow(iv_q), proc.time()[3] - t0))
  }
}

dbDisconnect(con, shutdown = TRUE)

iv_all <- rbindlist(iv_list, use.names = TRUE)
out <- merge(
  sq[inside == TRUE, .(fdate = fq, permno, profit, Gat, divA_be, LNbe, LNme, beta)],
  iv_all, by = c("fdate", "permno"), all.x = TRUE
)
setorder(out, fdate, permno)
write_parquet(out, p_work("iv_ky19.parquet"))
cat(sprintf("Saved %s (%s rows, non-missing IVme: %s, %.1fs)\n",
            p_work("iv_ky19.parquet"), format(nrow(out), big.mark = ","),
            format(out[!is.na(IVme), .N], big.mark = ","), proc.time()[3] - t0))
