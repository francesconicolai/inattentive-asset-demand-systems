# ==============================================================================
# Attentive Asset Demand - build step B04
# File: code/build/B04_position_trades.R
# Purpose: position-level share changes for continuing positions (held at q-1 and
#   at q), mutual funds and 13F institutions. They identify the waking probability
#   mu of the Stage-1 model: a continuing position whose share count moved
#   relative to the fund's own pro-rata scaling was re-examined in the quarter.
#   For every continuing (f, q, k):
#     dl  = ln(ash_q / ash_{q-1})            (ash = split-adjusted shares)
#     m   = median of dl over the fund-quarter's continuing positions
#           (pro-rata scaling from flows, applied to the whole book)
#     rel = dl - m
#   Downstream: traded_<tol> = |rel| >= tol; T07/S47/T08 use TRADE_TOL (00_config).
# Inputs (read-only): IIA iia.duckdb table h (mutual funds); iia13f_ky.duckdb table h
#   (13F); AAD_WORK/build/q_map.parquet (B01), f13_types.parquet (B02).
# Outputs: AAD_WORK/build/mf_pos_trades.parquet, f13_pos_trades.parquet
#   columns f, q_idx, k, dl, m, rel (13F q_idx = 4*year + quarter).
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table) })
SCR <- "B04_position_trades"
stopifnot(file.exists(p_build("q_map.parquet")), file.exists(p_build("f13_types.parquet")))
t0 <- proc.time()[3]

con <- db_connect_with_iia()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))

# ---- Mutual funds ----------------------------------------------------------------
db_exec(con, sprintf("CREATE TEMP TABLE qm AS SELECT CAST(qtr AS DATE) AS qtr, CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s')",
                     p_build("q_map.parquet")))
db_exec(con, "
  CREATE TEMP TABLE hm AS
  SELECT h.f, qm.q_idx, h.k, sum(h.ash) AS ash
  FROM iia.h h JOIN qm ON qm.qtr = CAST(h.r AS DATE)
  WHERE h.mv > 0 AND h.ash > 0 GROUP BY 1, 2, 3")
db_exec(con, sprintf("
  COPY (
    WITH c AS (
      SELECT a.f, a.q_idx, a.k, ln(a.ash / b.ash) AS dl
      FROM hm a JOIN hm b ON b.f = a.f AND b.k = a.k AND b.q_idx = a.q_idx - 1)
    SELECT f, q_idx, k, dl, median(dl) OVER (PARTITION BY f, q_idx) AS m,
           dl - median(dl) OVER (PARTITION BY f, q_idx) AS rel
    FROM c
  ) TO '%s' (FORMAT parquet)", p_build("mf_pos_trades.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("mf_pos_trades.parquet")))
flow_log(SCR, "T01", "MF continuing positions (held at q-1 and q) with share change", n$n_f, n$n_fq, n$n_rows)
st <- db_query(con, sprintf("SELECT avg(CASE WHEN abs(rel) < %f THEN 1.0 ELSE 0.0 END) AS untouched,
  avg(CASE WHEN abs(dl) < 1e-6 THEN 1.0 ELSE 0.0 END) AS exact0 FROM read_parquet('%s')", TRADE_TOL, p_build("mf_pos_trades.parquet")))
flow_log(SCR, "T02", sprintf("  untouched relative to fund scaling (|rel| < %.2f): %.1f%%; shares exactly unchanged: %.1f%%",
                             TRADE_TOL, 100 * st$untouched, 100 * st$exact0), entity = "positions")

# ---- 13F institutions -----------------------------------------------------------
db_exec(con, sprintf("
  CREATE TEMP TABLE h13 AS
  SELECT h.f, CAST(year(CAST(h.r AS DATE)) * 4 + quarter(CAST(h.r AS DATE)) AS INTEGER) AS q_idx,
         CAST(h.k AS BIGINT) AS k, sum(h.ash) AS ash
  FROM d13.h h SEMI JOIN read_parquet('%s') t ON t.f = h.f
  WHERE h.mv > 0 AND h.ash > 0 AND CAST(h.r AS DATE) BETWEEN DATE '2002-03-31' AND DATE '2023-12-31'
  GROUP BY 1, 2, 3", p_build("f13_types.parquet")))
db_exec(con, sprintf("
  COPY (
    WITH c AS (
      SELECT a.f, a.q_idx, a.k, ln(a.ash / b.ash) AS dl
      FROM h13 a JOIN h13 b ON b.f = a.f AND b.k = a.k AND b.q_idx = a.q_idx - 1)
    SELECT f, q_idx, k, dl, median(dl) OVER (PARTITION BY f, q_idx) AS m,
           dl - median(dl) OVER (PARTITION BY f, q_idx) AS rel
    FROM c
  ) TO '%s' (FORMAT parquet)", p_build("f13_pos_trades.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("f13_pos_trades.parquet")))
flow_log(SCR, "T03", "13F continuing positions (held at q-1 and q) with share change", n$n_f, n$n_fq, n$n_rows,
         entity = "institutions")
st <- db_query(con, sprintf("SELECT avg(CASE WHEN abs(rel) < %f THEN 1.0 ELSE 0.0 END) AS untouched,
  avg(CASE WHEN abs(dl) < 1e-6 THEN 1.0 ELSE 0.0 END) AS exact0 FROM read_parquet('%s')", TRADE_TOL, p_build("f13_pos_trades.parquet")))
flow_log(SCR, "T04", sprintf("  untouched relative to institution scaling (|rel| < %.2f): %.1f%%; shares exactly unchanged: %.1f%%",
                             TRADE_TOL, 100 * st$untouched, 100 * st$exact0), entity = "positions")
dbDisconnect(con, shutdown = TRUE)
cat(sprintf("%s finished in %.1f min.\n", SCR, (proc.time()[3] - t0) / 60))
