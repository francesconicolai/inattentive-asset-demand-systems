# ==============================================================================
# Attentive Asset Demand - build step B03
# File: code/build/B03_ibes_stock_q.R
# Purpose: quarterly CRSP-linked IBES FY1 analyst coverage for every stock-quarter
#   of demand_stock_q (uncovered stocks get numest = 0). Moved out of the old
#   analysis script 07 (step 1), unchanged in substance; q_idx now comes from the
#   B01 quarter map.
# Inputs (read-only): F:/WRDS tr_ibes/statsum_epsus, wrdsapps_link_crsp_ibes/ibcrsphist;
#   AAD_WORK/build/demand_stock_q.parquet and q_map.parquet (B01).
# Output: AAD_WORK/build/ibes_stock_q.parquet
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(arrow); library(data.table) })
SCR <- "B03_ibes_stock_q"
stopifnot(file.exists(p_build("demand_stock_q.parquet")), file.exists(p_build("q_map.parquet")))

con <- db_connect_mem()
ibes_q <- db_query(con, "
  WITH linked AS (
    SELECT CAST(l.permno AS INTEGER) AS k, CAST(s.statpers AS DATE) AS statpers,
           date_trunc('quarter', CAST(s.statpers AS DATE)) AS q_start,
           CAST(s.numest AS DOUBLE) AS numest, l.score
    FROM read_parquet('{WRDS}/tr_ibes/statsum_epsus/*.parquet') s
    JOIN read_parquet('{WRDS}/wrdsapps_link_crsp_ibes/ibcrsphist/*.parquet') l
      ON s.ticker = l.ticker AND CAST(s.statpers AS DATE) BETWEEN CAST(l.sdate AS DATE) AND CAST(l.edate AS DATE)
    WHERE s.fpi = '1' AND s.usfirm = 1 AND l.permno IS NOT NULL AND l.score IN (1, 2)
      AND CAST(s.statpers AS DATE) BETWEEN DATE '2001-10-01' AND DATE '2024-03-31'),
  ranked AS (
    SELECT k, q_start, numest,
           row_number() OVER (PARTITION BY k, q_start ORDER BY statpers DESC, score ASC, numest DESC) AS rn
    FROM linked)
  SELECT k, CAST(q_start + INTERVAL 3 MONTH - INTERVAL 1 DAY AS DATE) AS qtr, numest FROM ranked WHERE rn = 1")
dbDisconnect(con, shutdown = TRUE)
ibes_q[, qtr := as.IDate(qtr)]

sq <- setDT(read_parquet(p_build("demand_stock_q.parquet"), col_select = c("k", "qtr", "lme")))
sq[, `:=`(k = as.integer(k), qtr = as.IDate(qtr))]
sq <- merge(sq, ibes_q, by = c("k", "qtr"), all.x = TRUE)
sq[is.na(numest), numest := 0.0]
sq[, `:=`(log_numest = log1p(numest), has_cov = as.integer(numest > 0))]
setorder(sq, k, qtr)
sq[, q_ord := year(qtr) * 4L + quarter(qtr)]
sq[, `:=`(q_ord_l1 = shift(q_ord), numest_l1 = shift(numest), log_numest_l1 = shift(log_numest),
          lme_l1 = shift(lme)), by = k]
sq[is.na(q_ord_l1) | (q_ord - q_ord_l1) != 1L, `:=`(numest_l1 = NA_real_, log_numest_l1 = NA_real_, lme_l1 = NA_real_)]
sq[, `:=`(
  d_log_numest = log_numest - log_numest_l1, d_numest = numest - numest_l1, d_lme = lme - lme_l1,
  cov_init     = as.integer(!is.na(numest_l1) & numest_l1 == 0 & numest >= 1),
  cov_drop_big = as.integer(!is.na(numest_l1) & numest_l1 >= 3 & (numest - numest_l1) <= -2))]
q_map <- setDT(read_parquet(p_build("q_map.parquet")))[, .(q_idx = as.integer(q_idx), qtr = as.IDate(qtr))]
sq <- merge(sq, q_map, by = "qtr", all.x = TRUE)
write_parquet(sq, p_build("ibes_stock_q.parquet"))
flow_log(SCR, "S01", "Stock-quarters with IBES FY1 coverage merged (numest = 0 if uncovered)",
         uniqueN(sq$k), nrow(sq), entity = "stocks")
flow_log(SCR, "S02", "  of which covered by at least one analyst", sq[has_cov == 1L, uniqueN(k)],
         sq[has_cov == 1L, .N], entity = "stocks")
