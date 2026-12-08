# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/01_data/12_other_investors_13f_ky.R
# Purpose: Rebuild 13F institutional holdings panel following Koijen and Yogo (2019) conventions.
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))

## 13F institutions, rebuilt as in the Koijen-Yogo (2019) package (replication review fix 7): only fresh reports
## (fdate = rdate); shares capped at CRSP shares outstanding; a new manager identity when a manager number reappears after
## a gap of more than two quarters under a different name. (KY also splice an older s34 vintage before 2013Q2, which is
## not available locally.) Otherwise the same design as 09_13f.R.
suppressMessages({library(duckdb); library(data.table)})
W <- WORK_DIR
con <- db_connect("iia13f_ky.duckdb", tmp_subdir = "tmp13fky")
dbExecute(con, sql_path(sprintf("CREATE OR REPLACE TABLE ev AS SELECT * FROM read_parquet('%s')", file.path(W, "ev.parquet"))))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE msf AS SELECT permno, last_day(date) mo, cfacshr, abs(prc) prc, hsiccd, shrout
  FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet') WHERE date >= '2001-01-01'"))
## fresh reports only; manager spells; CUSIP -> PERMNO by historical NCUSIP; cap at shares outstanding
dbExecute(con, sql_path("CREATE OR REPLACE TABLE mg AS
  WITH x AS (SELECT mgrno::BIGINT mgrno, rdate, min(mgrname) mgrname FROM read_parquet('{WRDS}/tr_13f/s34type1/*.parquet') WHERE fdate = rdate AND rdate >= '2001-06-30' GROUP BY 1, 2),
       y AS (SELECT *, lag(rdate) OVER w lr, lag(mgrname) OVER w lname FROM x WINDOW w AS (PARTITION BY mgrno ORDER BY rdate)),
       z AS (SELECT *, sum(CASE WHEN lr IS NOT NULL AND rdate - lr > 280 AND mgrname <> lname THEN 1 ELSE 0 END) OVER (PARTITION BY mgrno ORDER BY rdate) spell FROM y)
  SELECT mgrno, rdate, mgrno * 100 + spell f FROM z"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE h AS
  WITH s AS (SELECT mgrno::BIGINT mgrno, rdate r, cusip, shares FROM read_parquet('{WRDS}/tr_13f/s34/*.parquet')
             WHERE fdate = rdate AND rdate >= '2001-06-30' AND shares > 0 AND cusip IS NOT NULL),
       n AS (SELECT permno, ncusip, namedt, nameendt FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet') WHERE ncusip IS NOT NULL AND shrcd IN (10,11)),
       x AS (SELECT mg.f, s.r, n.permno k, sum(s.shares) sh FROM s JOIN mg ON mg.mgrno = s.mgrno AND mg.rdate = s.r
             JOIN n ON n.ncusip = s.cusip AND s.r BETWEEN n.namedt AND n.nameendt GROUP BY 1,2,3)
  SELECT x.f, x.r, x.k, least(x.sh, mr.shrout * 1000) * mr.cfacshr ash, least(x.sh, mr.shrout * 1000) * mr.prc mv
  FROM x JOIN msf mr ON mr.permno = x.k AND mr.mo = last_day(x.r)
  WHERE mr.cfacshr > 0 AND mr.prc > 0 AND mr.shrout > 0"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fr AS SELECT f, r, sum(mv) eqv, count(*) nh FROM h GROUP BY 1,2"))
cat("13F holdings rows:", dbGetQuery(con, sql_path("SELECT count(*) FROM h"))[[1]], "\n")
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fe AS
  WITH t0 AS (SELECT e.eid, fr.f, max(fr.r) r0 FROM ev e JOIN fr ON fr.r > e.A - INTERVAL 190 DAY AND fr.r <= e.A GROUP BY 1,2),
       t1 AS (SELECT e.eid, fr.f, min(fr.r) r1 FROM ev e JOIN fr ON fr.r > e.D AND fr.r <= e.D + INTERVAL 190 DAY GROUP BY 1,2)
  SELECT t0.eid, t0.f, r0, r1, a.eqv eqv0, a.nh nh0 FROM t0 JOIN t1 USING (eid, f)
  JOIN fr a ON a.f = t0.f AND a.r = r0 WHERE a.nh >= 20"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fe2 AS SELECT fe.*, coalesce(h.mv, 0) / fe.eqv0 wj FROM fe JOIN ev USING (eid)
  LEFT JOIN h ON h.f = fe.f AND h.r = fe.r0 AND h.k = ev.j"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fes AS SELECT * FROM fe2 WHERE wj > 0 UNION ALL
  SELECT * EXCLUDE (rk) FROM (SELECT *, row_number() OVER (PARTITION BY eid ORDER BY hash(f, eid)) rk FROM fe2 WHERE wj = 0) WHERE rk <= 100"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE sic AS SELECT e.eid, m.permno, m.hsiccd FROM ev e JOIN msf m ON m.mo = last_day(e.A - INTERVAL 1 MONTH)"))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE ps AS
  WITH p AS (SELECT s.eid, s.f, s.wj, a.k, a.ash ash0, b.ash ash1,
                    coalesce((s1.hsiccd // 100) = (s2.hsiccd // 100), false) sic2, coalesce((s1.hsiccd // 10) = (s2.hsiccd // 10), false) sic3
             FROM fes s JOIN ev USING (eid)
             JOIN h a ON a.f = s.f AND a.r = s.r0 AND a.k <> ev.j
             JOIN msf m ON m.permno = a.k AND m.mo = last_day(s.r1) AND m.prc > 0
             LEFT JOIN h b ON b.f = s.f AND b.r = s.r1 AND b.k = a.k
             LEFT JOIN sic s1 ON s1.eid = s.eid AND s1.permno = ev.j
             LEFT JOIN sic s2 ON s2.eid = s.eid AND s2.permno = a.k),
       q AS (SELECT *, row_number() OVER (PARTITION BY eid, f ORDER BY hash(k, eid, f)) rk,
                       row_number() OVER (PARTITION BY eid, f, sic2 ORDER BY hash(k, eid, f)) rk2 FROM p)
  SELECT * EXCLUDE (rk, rk2) FROM q WHERE rk <= 60 OR (sic2 AND rk2 <= 60)"))
print(dbGetQuery(con, sql_path("SELECT (wj > 0) holder, count(*) n, count(DISTINCT (eid, f)) fe, avg((ash1 IS NULL)::INT) exit FROM ps GROUP BY 1")))
dbExecute(con, sql_path(sprintf("COPY ps TO '%s' (FORMAT parquet, COMPRESSION zstd)", file.path(W, "ps13f_ky.parquet"))))
dbExecute(con, sql_path(sprintf("COPY (SELECT DISTINCT eid, k FROM ps) TO '%s' (FORMAT parquet)", file.path(W, "pairs13f_ky.parquet"))))
dbDisconnect(con, shutdown = TRUE)
