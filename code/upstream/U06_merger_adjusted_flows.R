# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/01_data/23_merger_adjusted_flows.R
# Purpose: Construct merger-adjusted monthly portfolio flows following Chen (2025).
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))

suppressMessages({library(duckdb); library(data.table); library(arrow)})

con <- db_connect()

db_exec(con, "CREATE TABLE pm AS
  SELECT DISTINCT crsp_fundno, crsp_portno f, begdt, coalesce(enddt, DATE '2100-01-01') enddt
  FROM read_parquet('{MF:crsp_portno_map}')")
db_exec(con, "CREATE TABLE mt AS
  SELECT crsp_fundno, last_day(caldt) mo,
         CASE WHEN mtna > 0.1 THEN mtna END tna,
         CASE WHEN mtna > 0 THEN mtna END tna_raw, mret
  FROM read_parquet('{MF:monthly_tna_ret_nav}') WHERE caldt >= '2001-01-01'")
db_exec(con, "CREATE TABLE mt2 AS
  SELECT *, lag(tna) OVER (PARTITION BY crsp_fundno ORDER BY mo) ltna,
            lag(mo) OVER (PARTITION BY crsp_fundno ORDER BY mo) lmo FROM mt")

## Portfolio-month TNA and lagged-TNA-weighted NAV return
db_exec(con, "CREATE TABLE pmo AS
  SELECT pm.f, mt2.mo, sum(mt2.tna) tna,
         sum(coalesce(CASE WHEN mt2.lmo = last_day(date_trunc('month', mt2.mo) - INTERVAL 1 MONTH) THEN mt2.ltna END, mt2.tna) * mt2.mret) /
           nullif(sum(CASE WHEN mt2.mret IS NOT NULL THEN coalesce(CASE WHEN mt2.lmo = last_day(date_trunc('month', mt2.mo) - INTERVAL 1 MONTH) THEN mt2.ltna END, mt2.tna) END), 0) r
  FROM mt2 JOIN pm ON pm.crsp_fundno = mt2.crsp_fundno AND mt2.mo BETWEEN pm.begdt AND pm.enddt
  GROUP BY 1,2")

## Fund mergers: target's last TNA within 3 months before end_dt, credited to acquiring portfolio
db_exec(con, "CREATE TABLE mg AS
  WITH m AS (
    SELECT DISTINCT crsp_fundno tgt, merge_fundno acq, end_dt
    FROM read_parquet('{MF:fund_names}')
    WHERE merge_fundno IS NOT NULL AND end_dt IS NOT NULL AND end_dt >= '2001-01-01'
  ),
  t AS (
    SELECT m.*,
           (SELECT arg_max(tna_raw, mo ORDER BY mo, tna_raw) FROM mt
            WHERE mt.crsp_fundno = m.tgt AND mt.mo <= last_day(m.end_dt)
              AND mt.mo > last_day(date_trunc('month', m.end_dt) - INTERVAL 3 MONTH)) tgt_tna,
           (SELECT max(pm.f) FROM pm
            WHERE pm.crsp_fundno = m.tgt AND m.end_dt BETWEEN pm.begdt AND pm.enddt + INTERVAL 31 DAY) tgt_f
    FROM m
  )
  SELECT DISTINCT pm.f, last_day(t.end_dt) end_mo, t.end_dt, t.tgt, t.tgt_tna, t.tgt_f
  FROM t JOIN pm ON pm.crsp_fundno = t.acq AND t.end_dt BETWEEN pm.begdt AND pm.enddt
  WHERE t.tgt_f IS NULL OR t.tgt_f <> pm.f")

db_exec(con, sprintf("CREATE TABLE a AS SELECT eid, f, r0, r1 FROM read_parquet('%s')", p_work("fea.parquet")))

fl <- db_query(con, "
  WITH g AS (
    SELECT a.eid, a.f,
           exp(sum(ln(greatest(1 + coalesce(p.r, 0), 1e-6)))) G,
           count(p.r) nr, count(*) nm,
           (year(last_day(a.r1)) - year(last_day(a.r0))) * 12 + month(last_day(a.r1)) - month(last_day(a.r0)) exp_m
    FROM a JOIN pmo p ON p.f = a.f AND p.mo > last_day(a.r0) AND p.mo <= last_day(a.r1)
    GROUP BY 1,2, exp_m
  ),
  mm AS (
    SELECT a.eid, a.f, sum(mg.tgt_tna) mtna, count(*) n_merge
    FROM a JOIN mg ON mg.f = a.f AND mg.end_mo > last_day(a.r0) AND mg.end_mo <= last_day(a.r1)
    GROUP BY 1,2
  )
  SELECT a.eid, a.f, p0.tna tna0m, p1.tna tna1m, g.G, g.nr, g.nm, g.exp_m,
         coalesce(mm.mtna, 0) mtna, coalesce(mm.n_merge, 0) n_merge
  FROM a
  LEFT JOIN pmo p0 ON p0.f = a.f AND p0.mo = last_day(a.r0)
  LEFT JOIN pmo p1 ON p1.f = a.f AND p1.mo = last_day(a.r1)
  LEFT JOIN g ON g.eid = a.eid AND g.f = a.f
  LEFT JOIN mm ON mm.eid = a.eid AND mm.f = a.f")

dbDisconnect(con, shutdown = TRUE)

fl[, flow2 := fifelse(tna0m > 1 & tna1m > 1 & nr == nm & nm == exp_m, (tna1m - tna0m * G - mtna) / tna0m, NA_real_)]
cat("Fund-deals:", nrow(fl), " | with flow2:", fl[!is.na(flow2), .N], "\n")
write_parquet(fl, p_work("flows2.parquet"))
