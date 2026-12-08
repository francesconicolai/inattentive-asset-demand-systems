# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/01_data/09_peer_benchmarks.R
# Purpose: Construct fund attributes (Lipper class, turnover) and Lipper peer-group benchmark weights.
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))

## Fund attributes (Lipper class, turnover) and peer-group benchmark weights of the target.
## Benchmark of class c for deal e: aggregate portfolio of all active CRSP funds in class c at their t0 report
## (sums stored so the fund's own position can be left out in the regressions).
suppressMessages({library(duckdb); library(data.table)})
W <- WORK_DIR
con <- db_connect("iia.duckdb")
dbExecute(con, sql_path("CREATE OR REPLACE TABLE fattr AS
  SELECT m.crsp_portno f, mode(s.lipper_class ORDER BY s.caldt DESC, s.crsp_fundno, s.lipper_class) lipper, median(s.turn_ratio) turn
  FROM read_parquet('{MF:crsp_portno_map}') m
  JOIN read_parquet('{MF:fund_summary2}') s USING (crsp_fundno)
  WHERE m.crsp_portno IN (SELECT f FROM act) GROUP BY 1"))
print(dbGetQuery(con, sql_path("SELECT count(*) n, avg((lipper IS NULL)::INT) no_class, median(turn) med_turn FROM fattr")))
dbExecute(con, sql_path("CREATE OR REPLACE TABLE bench AS
  SELECT fe2.eid, fa.lipper, sum(fe2.wj * fe2.eqv0) sjv, sum(fe2.eqv0) sv, sum(fe2.wj * fe2.eqv0) / sum(fe2.eqv0) bj, count(*) nfunds
  FROM fe2 JOIN act a ON a.f = fe2.f JOIN fattr fa ON fa.f = fe2.f
  WHERE fa.lipper IS NOT NULL GROUP BY 1,2"))
print(dbGetQuery(con, sql_path("SELECT count(*) n, median(nfunds) med_funds, avg(bj) mean_bj, median(bj) med_bj FROM bench")))
dbExecute(con, sql_path(sprintf("COPY fattr TO '%s' (FORMAT parquet)", file.path(W, "fattr.parquet"))))
dbExecute(con, sql_path(sprintf("COPY bench TO '%s' (FORMAT parquet)", file.path(W, "bench.parquet"))))
dbExecute(con, sql_path(sprintf("COPY (SELECT eid, f, eqv0, r0, r1 FROM fea) TO '%s' (FORMAT parquet)", file.path(W, "fea.parquet"))))
dbDisconnect(con, shutdown = TRUE)
