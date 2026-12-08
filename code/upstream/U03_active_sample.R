# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/01_data/03_active_sample.R
# Purpose: Restrict to active domestic equity mutual funds and draw sampled stock pairs.
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))

## Active domestic equity funds only; subsample other stocks k within fund-event
suppressMessages({library(duckdb); library(data.table)})
W <- WORK_DIR
con <- db_connect("iia.duckdb")
## portfolio classification: active = domestic equity objective, never index or ETF/ETN flagged
dbExecute(con, sql_path("CREATE OR REPLACE TABLE act AS
  SELECT m.crsp_portno f
  FROM read_parquet('{MF:crsp_portno_map}') m
  JOIN read_parquet('{MF:fund_summary2}') s USING (crsp_fundno)
  GROUP BY 1
  HAVING bool_or(s.crsp_obj_cd LIKE 'ED%') AND NOT bool_or(s.index_fund_flag IS NOT NULL) AND NOT bool_or(s.et_flag IS NOT NULL)"))
cat("active portfolios:", dbGetQuery(con, sql_path("SELECT count(*) FROM act"))[[1]], "\n")
## active fund-event table, quarterly active fund-reports, and portfolio quarterly TNA
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fea AS SELECT s.* FROM fes s JOIN act a ON a.f = s.f"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE qfr AS
  SELECT f, r, eqv FROM fr
  WHERE month(r) IN (3, 6, 9, 12) AND r = last_day(r) AND f IN (SELECT f FROM act)"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE tna AS
  SELECT m.crsp_portno::BIGINT AS f, s.caldt::DATE AS d, sum(s.tna_latest) AS tna
  FROM read_parquet('{MF:crsp_portno_map}') m
  JOIN read_parquet('{MF:fund_summary2}') s
    ON s.crsp_fundno = m.crsp_fundno AND s.caldt BETWEEN m.begdt AND coalesce(m.enddt, DATE '2099-12-31')
  WHERE s.tna_latest > 0
  GROUP BY 1, 2"))
cat("fea:", dbGetQuery(con, "SELECT count(*) FROM fea")[[1]],
    " qfr:", dbGetQuery(con, "SELECT count(*) FROM qfr")[[1]],
    " tna:", dbGetQuery(con, "SELECT count(*) FROM tna")[[1]], "\n")
## SIC of target and of k at announcement month
dbExecute(con, sql_path("CREATE OR REPLACE TABLE sic AS SELECT e.eid, m.permno, m.hsiccd FROM ev e JOIN msf m ON m.mo = last_day(e.A - INTERVAL 1 MONTH)"))
## sample: up to 60 random k per fund-event plus every k in the target's SIC2
dbExecute(con, sql_path("CREATE OR REPLACE TABLE ps AS
  WITH p AS (SELECT p.*, (s1.hsiccd // 100) = (s2.hsiccd // 100) sic2, (s1.hsiccd // 10) = (s2.hsiccd // 10) sic3
             FROM pan p JOIN act a ON a.f = p.f JOIN ev USING (eid)
             LEFT JOIN sic s1 ON s1.eid = p.eid AND s1.permno = ev.j
             LEFT JOIN sic s2 ON s2.eid = p.eid AND s2.permno = p.k),
       q AS (SELECT *, row_number() OVER (PARTITION BY eid, f ORDER BY hash(k, eid, f)) rk FROM p)
  SELECT * EXCLUDE (rk), coalesce(sic2, false) OR rk <= 60 AS keep_rand, rk <= 60 AS in_rand FROM q WHERE coalesce(sic2, false) OR rk <= 60"))
print(dbGetQuery(con, sql_path("SELECT (wj > 0) holder, count(*) n, count(DISTINCT (eid, f)) fe, count(DISTINCT eid) ev, avg(sic2::INT) sic2 FROM ps GROUP BY 1")))
dbExecute(con, sql_path(sprintf("COPY ps TO '%s' (FORMAT parquet, COMPRESSION zstd)", file.path(W, "ps.parquet"))))
dbExecute(con, sql_path(sprintf("COPY (SELECT DISTINCT eid, k FROM ps) TO '%s' (FORMAT parquet)", file.path(W, "pairs.parquet"))))
dbDisconnect(con, shutdown = TRUE)
