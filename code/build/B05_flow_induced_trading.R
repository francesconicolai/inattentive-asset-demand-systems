# ==============================================================================
# Attentive Asset Demand - build step B05
# File: code/build/B05_flow_induced_trading.R
# Purpose: mutual-fund flow-induced trading (FIT) per stock-quarter, the price
#   pressure instrument for own and cross price shocks (Lou 2012; scaled by market
#   value as recommended by Wardlaw 2020, lagged weights only), with the pieces
#   needed for leave-one-fund-out versions downstream.
#   Fund flows: CRSP monthly TNA and returns, aggregated to crsp_portno and quarter:
#     flow_pct_{g,q} = (TNA_{g,q} - TNA_{g,q-1} (1 + R_{g,q})) / TNA_{g,q-1},
#     R_{g,q} = TNA-weighted compounded quarterly return across share classes,
#     winsorized at [-0.5, 2] (Lou 2012 uses similar bounds).
#   FIT_{k,q} = sum_g mv_{g,k,q-1} * flow_pct_{g,q} / ME_{k,q-1}
#   Leave-one-out for fund f: FIT_{k,q} - mv_{f,k,q-1} * flow_pct_{f,q} / ME_{k,q-1}
#   (computed downstream from the holdings and mf_fund_flows).
#   ALL funds in the CRSP holdings (not only the estimation universe, and including
#   index funds), because flow pressure comes from every holder.
# Inputs (read-only): F:/WRDS crsp_q_mutualfunds monthly_tna_ret_nav, portnomap;
#   IIA iia.duckdb table h (holdings); AAD_WORK/build/q_map.parquet,
#   demand_stock_q.parquet (me, $ millions; holdings mv in $).
# Outputs: AAD_WORK/build/mf_fund_flows.parquet (f, q_idx, tna_lag, ret_q, flow_pct)
#          AAD_WORK/build/stock_fit.parquet (k, q_idx, fit, n_holders)
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table) })
SCR <- "B05_flow_induced_trading"
t0 <- proc.time()[3]
con <- db_connect_with_iia()
mf <- CRSP_MF_DIR
db_exec(con, sprintf("CREATE TEMP TABLE qm AS SELECT CAST(qtr AS DATE) AS qtr, CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s')",
                     p_build("q_map.parquet")))
# share class -> portfolio by month
db_exec(con, sprintf("
  CREATE TEMP TABLE cls AS
  SELECT m.crsp_fundno, last_day(CAST(m.caldt AS DATE)) AS mo, CAST(m.mtna AS DOUBLE) AS tna, CAST(m.mret AS DOUBLE) AS ret,
         p.crsp_portno::BIGINT AS f
  FROM read_parquet('%s/monthly_tna_ret_nav/*.parquet') m
  JOIN read_parquet('%s/portnomap/*.parquet') p
    ON p.crsp_fundno = m.crsp_fundno AND CAST(m.caldt AS DATE) BETWEEN CAST(p.begdt AS DATE) AND coalesce(CAST(p.enddt AS DATE), DATE '2099-12-31')
  WHERE p.crsp_portno IS NOT NULL AND m.mtna > 0 AND CAST(m.caldt AS DATE) >= DATE '2001-01-01'", mf, mf))
# quarterly portfolio TNA (sum of classes at quarter end) and TNA-weighted quarterly return
db_exec(con, "
  CREATE TEMP TABLE cls_q AS
  SELECT f, crsp_fundno, last_day(date_trunc('quarter', mo) + INTERVAL 2 MONTH) AS qtr,
         exp(sum(ln(1 + greatest(coalesce(ret, 0), -0.99)))) - 1 AS ret_q,
         arg_max(tna, mo) AS tna_end, count(*) AS n_m
  FROM cls GROUP BY 1, 2, 3")
db_exec(con, sprintf("
  COPY (
    WITH pq AS (
      SELECT c.f, qm.q_idx, sum(c.tna_end) AS tna, count(*) AS n_cls FROM cls_q c JOIN qm ON qm.qtr = c.qtr
      WHERE c.n_m = 3 GROUP BY 1, 2),
    cr AS (   -- class returns weighted by lagged class TNA
      SELECT c.f, qm.q_idx, sum(c0.tna_end * c.ret_q) / sum(c0.tna_end) AS ret_q
      FROM cls_q c JOIN qm ON qm.qtr = c.qtr
      JOIN cls_q c0 ON c0.crsp_fundno = c.crsp_fundno AND c0.qtr = last_day(date_trunc('quarter', c.qtr) - INTERVAL 1 DAY)
      WHERE c.n_m = 3 AND c0.tna_end > 0 GROUP BY 1, 2)
    SELECT a.f, a.q_idx, b.tna AS tna_lag, cr.ret_q,
           least(greatest((a.tna - b.tna * (1 + cr.ret_q)) / b.tna, -0.5), 2.0) AS flow_pct
    FROM pq a JOIN pq b ON b.f = a.f AND b.q_idx = a.q_idx - 1
    JOIN cr ON cr.f = a.f AND cr.q_idx = a.q_idx
    WHERE b.tna > 1
  ) TO '%s' (FORMAT parquet)", p_build("mf_fund_flows.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("mf_fund_flows.parquet")))
flow_log(SCR, "W01", "Fund-quarter flows (CRSP TNA and returns, all share classes, portfolio level)", n$n_f, n$n_fq, n$n_rows)

db_exec(con, "
  CREATE TEMP TABLE hm AS
  SELECT h.f, qm.q_idx, h.k, sum(h.mv) AS mv
  FROM iia.h h JOIN qm ON qm.qtr = CAST(h.r AS DATE) WHERE h.mv > 0 GROUP BY 1, 2, 3")
db_exec(con, sprintf("
  COPY (
    SELECT h.k, h.q_idx + 1 AS q_idx,
           sum(h.mv * fl.flow_pct) / max(s.me) AS fit,
           count(*) AS n_holders
    FROM hm h
    JOIN read_parquet('%s') fl ON fl.f = h.f AND fl.q_idx = h.q_idx + 1
    JOIN (SELECT CAST(k AS BIGINT) AS k, q.q_idx, me * 1e6 AS me
          FROM read_parquet('%s') d JOIN qm q ON q.qtr = CAST(d.qtr AS DATE) WHERE me > 0) s
      ON s.k = h.k AND s.q_idx = h.q_idx
    GROUP BY 1, 2
  ) TO '%s' (FORMAT parquet)", p_build("mf_fund_flows.parquet"), p_build("demand_stock_q.parquet"), p_build("stock_fit.parquet")))
n <- flow_counts(con, sprintf("read_parquet('%s')", p_build("stock_fit.parquet")), f_col = "k")
flow_log(SCR, "W02", "Stock-quarters with flow-induced trading (lagged MF weights x fund flows / ME)",
         n$n_f, n$n_fq, n$n_rows, entity = "stocks")
dbDisconnect(con, shutdown = TRUE)
cat(sprintf("%s finished in %.1f min.\n", SCR, (proc.time()[3] - t0) / 60))
