# ==============================================================================
# Attentive Asset Demand - exhibit T14 (revealed waking, Section 4 text)
# File: code/analysis/T14_revealed_waking.R
# Purpose: how often a continuing position is left untouched in a quarter, the
#   direct evidence that incumbents are not re-examined every quarter (mu < 1)
#   before any structural estimation.
#   Unit: continuing position (fund f holds stock k at q-1 and at q), from B04.
#   dl  = change in log shares held (split-adjusted), q-1 to q;
#   rel = dl minus the fund-quarter median dl (the fund's common scaling).
#   untouched        : |rel| < TRADE_TOL (0.02), the B04 revealed-asleep state;
#   exact zero change: dl = 0 (share count unchanged).
#   Reported for all mutual-fund positions, by sample period, and for 13F.
# Inputs: IN$mf_pos_trades, IN$f13_pos_trades, IN$q_map.
# Outputs: out/exhibits/T14_revealed_waking.csv, T14_revealed_waking_numbers.csv.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ", Sys.getenv("AAD_PROJ")), "/code/analysis/_common.R"))
EX <- "T14_revealed_waking"
tic()
con <- db_connect_mem()
q17 <- rd(IN$q_map, c("qtr", "q_idx"))[as.IDate(qtr) == as.IDate("2017-03-31"), as.integer(q_idx)]
stats <- function(path, label) {
  db_query(con, sprintf("
    SELECT '%s' AS sample, CASE WHEN q_idx < %d THEN '2006-2016' ELSE '2017-2023' END AS period,
           count(*) AS n_positions, count(DISTINCT f) AS n_holders,
           avg(CASE WHEN rel IS NOT NULL AND abs(rel) < %f THEN 1.0 ELSE 0.0 END) AS share_untouched,
           avg(CASE WHEN dl = 0 THEN 1.0 ELSE 0.0 END) AS share_zero_change
    FROM read_parquet('%s') GROUP BY ALL
    UNION ALL
    SELECT '%s', 'all', count(*), count(DISTINCT f),
           avg(CASE WHEN rel IS NOT NULL AND abs(rel) < %f THEN 1.0 ELSE 0.0 END),
           avg(CASE WHEN dl = 0 THEN 1.0 ELSE 0.0 END)
    FROM read_parquet('%s')", label, q17, TRADE_TOL, path, label, TRADE_TOL, path))
}
# NOTE: the 13F q_idx scale differs from the MF one (4*year + quarter); the period
# split is computed only for mutual funds.
tab <- stats(IN$mf_pos_trades, "mutual funds")
f13 <- db_query(con, sprintf("
    SELECT '13F institutions' AS sample, 'all' AS period, count(*) AS n_positions, count(DISTINCT f) AS n_holders,
           avg(CASE WHEN rel IS NOT NULL AND abs(rel) < %f THEN 1.0 ELSE 0.0 END) AS share_untouched,
           avg(CASE WHEN dl = 0 THEN 1.0 ELSE 0.0 END) AS share_zero_change
    FROM read_parquet('%s')", TRADE_TOL, IN$f13_pos_trades))
dbDisconnect(con, shutdown = TRUE)
tab <- rbind(tab, f13)[order(sample, period)]
print(tab)
save_exhibit(EX, tab)
mf_all <- tab[sample == "mutual funds" & period == "all"]
save_numbers(EX, data.table(
  key_ = c("mf_n_positions", "mf_share_untouched_pct", "mf_share_zero_change_pct", "f13_share_untouched_pct", "f13_share_zero_change_pct"),
  value = c(mf_all$n_positions, 100 * mf_all$share_untouched, 100 * mf_all$share_zero_change,
            100 * f13$share_untouched, 100 * f13$share_zero_change),
  note = c("continuing MF positions", "|rel| < TRADE_TOL", "dl = 0", "13F, |rel| < TRADE_TOL", "13F, dl = 0")))
toc("T14 done")
