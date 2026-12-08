# ==============================================================================
# Attentive Asset Demand - build step B06
# File: code/build/B06_position_triggers.R
# Purpose: attention triggers for every mutual-fund position held at q-1 (the
#   incumbent rows of the Stage-1 panel at q), following the "changes trigger
#   attention, levels drive choice" exclusion of Heiss et al. (2021) and Ho, Hogan
#   and Scott Morton (2017):
#     fit_loo = flow-induced trading in stock k at q from all OTHER funds,
#               percent of ME_{k,q-1}  (B05 FIT minus fund f's own term
#               100 * mv_{f,k,q-1} * flow_pct_{f,q} / ME_{k,q-1})
#     abret   = quarterly return of k at q minus the value-weighted (lagged ME)
#               cross-sectional mean return at q, in percent
#   Also writes the stock-quarter abnormal return for unheld rows.
# Inputs (read-only): IIA iia.duckdb table h (holdings, mv in $);
#   AAD_WORK/build/q_map.parquet, stock_fit.parquet, mf_fund_flows.parquet,
#   demand_stock_q.parquet (me in $ millions, ret_q).
# Outputs: AAD_WORK/build/mf_pos_triggers.parquet (f, q_idx, k, fit_loo, own, abret)
#          AAD_WORK/build/stock_abret.parquet (k, q_idx, abret)
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table) })
SCR <- "B06_position_triggers"
t0 <- proc.time()[3]
con <- db_connect_with_iia()
db_exec(con, sprintf("CREATE TEMP TABLE qm AS SELECT CAST(qtr AS DATE) AS qtr, CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s')",
                     p_build("q_map.parquet")))
db_exec(con, sprintf("
  CREATE TEMP TABLE sq AS
  SELECT CAST(d.k AS BIGINT) AS k, q.q_idx, d.me * 1e6 AS me, d.ret_q
  FROM read_parquet('%s') d JOIN qm q ON q.qtr = CAST(d.qtr AS DATE) WHERE d.me > 0",
  p_build("demand_stock_q.parquet")))
# value-weighted market return with lagged ME; abnormal return in percent
db_exec(con, sprintf("
  COPY (
    WITH x AS (SELECT a.k, a.q_idx, a.ret_q, b.me AS me_l1 FROM sq a JOIN sq b ON b.k = a.k AND b.q_idx = a.q_idx - 1
               WHERE a.ret_q IS NOT NULL),
    m AS (SELECT q_idx, sum(me_l1 * ret_q) / sum(me_l1) AS mkt FROM x GROUP BY 1)
    SELECT x.k, x.q_idx, 100 * (x.ret_q - m.mkt) AS abret FROM x JOIN m USING (q_idx)
  ) TO '%s' (FORMAT parquet)", p_build("stock_abret.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("stock_abret.parquet")), f_col = "k")
flow_log(SCR, "W01", "Stock-quarters with abnormal return (VW market, lagged ME)", n$n_f, n$n_fq, n$n_rows, entity = "stocks")

db_exec(con, sprintf("
  COPY (
    WITH hm AS (SELECT h.f, qm.q_idx + 1 AS q_idx, CAST(h.k AS BIGINT) AS k, sum(h.mv) AS mv
                FROM iia.h h JOIN qm ON qm.qtr = CAST(h.r AS DATE) WHERE h.mv > 0 GROUP BY 1, 2, 3)
    SELECT hm.f, hm.q_idx, hm.k,
           100 * s.fit - coalesce(100 * hm.mv * fl.flow_pct / me.me, 0.0) AS fit_loo,
           coalesce(100 * hm.mv * fl.flow_pct / me.me, 0.0) AS own,
           ab.abret
    FROM hm
    JOIN read_parquet('%s') s ON s.k = hm.k AND s.q_idx = hm.q_idx
    JOIN sq me ON me.k = hm.k AND me.q_idx = hm.q_idx - 1
    LEFT JOIN read_parquet('%s') fl ON fl.f = hm.f AND fl.q_idx = hm.q_idx
    LEFT JOIN read_parquet('%s') ab ON ab.k = hm.k AND ab.q_idx = hm.q_idx
  ) TO '%s' (FORMAT parquet)", p_build("stock_fit.parquet"), p_build("mf_fund_flows.parquet"),
  p_build("stock_abret.parquet"), p_build("mf_pos_triggers.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("mf_pos_triggers.parquet")))
flow_log(SCR, "W02", "Positions held at q-1 with leave-own-fund-out FIT and abnormal return at q", n$n_f, n$n_fq, n$n_rows,
         entity = "funds")
print(db_query(con, sprintf("SELECT count(*) n, avg(abs(fit_loo)) mean_abs_fit, stddev(fit_loo) sd_fit,
  avg(abs(own)) mean_abs_own, avg(abs(abret)) mean_abs_abret, avg(CASE WHEN abret IS NULL THEN 1.0 ELSE 0 END) miss_abret
  FROM read_parquet('%s')", p_build("mf_pos_triggers.parquet"))))
dbDisconnect(con, shutdown = TRUE)
cat(sprintf("%s finished in %.1f min.\n", SCR, (proc.time()[3] - t0) / 60))
