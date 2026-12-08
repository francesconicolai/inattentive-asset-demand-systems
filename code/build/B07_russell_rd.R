# ==============================================================================
# Attentive Asset Demand - build step B07
# File: code/build/B07_russell_rd.R
# Purpose: predicted Russell 1000/2000 membership and a regression-discontinuity
#   demand shock for every US common stock near the 1000/2000 boundary, June
#   reconstitutions 2006-2023 (Chang, Hong and Liskovich 2015; Appel, Gormley and
#   Keim 2016; banding as in Coles, Heath and Ringgenberg 2022).
#   Ranking: May-end total market cap (CRSP msf, |prc| x shrout, summed by permco),
#     common shares (shrcd 10, 11) on NYSE, AMEX and Nasdaq (exchcd 1, 2, 3).
#   Membership: 2006 hard cutoff (rank <= 1000 -> R1000). From 2007 Russell bands:
#     with C = cumulative market-cap share at rank 1000, a previous R1000 member
#     stays unless its cumulative share exceeds C + 2.5 pp; a previous R2000 member
#     moves up only if its cumulative share is below C - 2.5 pp. Previous membership
#     is the predicted membership of the year before (recursion from 2006).
#   RD variables (each stock-year): prev_r1000, pred_r1000, running variable
#     run = cumulative-share distance (pp) to the edge that applies to the stock
#     (upper edge C + 2.5 for previous R1000, lower edge C - 2.5 for previous R2000;
#     2006: C), signed so run > 0 means the stock is on the R2000 side;
#     d_ru = +1 if predicted to move R1000 -> R2000 (index demand rises),
#            -1 if predicted to move R2000 -> R1000, 0 otherwise;
#     z_ru = 1{run > 0} (on the R2000 side of its applicable edge).
#   Validation against the actual switches in IIA ev_ru_dir (read-only).
# Inputs (read-only): F:/WRDS crsp_a_stock msf, msenames; IIA_WORK ev_ru_dir.parquet;
#   AAD_WORK/build/q_map.parquet.
# Output: AAD_WORK/build/russell_rd.parquet (k, year, q_idx, rank, cum_pp, C_pp,
#   prev_r1000, pred_r1000, run, z_ru, d_ru, actual_switch)
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table) })
SCR <- "B07_russell_rd"
t0 <- proc.time()[3]
con <- db_connect_mem()
mc <- setDT(db_query(con, "
  WITH nm AS (SELECT permno, permco, CAST(namedt AS DATE) AS d0, CAST(nameendt AS DATE) AS d1, shrcd, exchcd
              FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')),
  m AS (SELECT permno, CAST(date AS DATE) AS date, abs(prc) * shrout AS me
        FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
        WHERE month(CAST(date AS DATE)) = 5 AND year(CAST(date AS DATE)) BETWEEN 2006 AND 2023 AND prc IS NOT NULL AND shrout > 0)
  SELECT m.permno AS k, nm.permco, year(m.date) AS year, m.me
  FROM m JOIN nm ON nm.permno = m.permno AND m.date BETWEEN nm.d0 AND nm.d1
  WHERE nm.shrcd IN (10, 11) AND nm.exchcd IN (1, 2, 3)"))
dbDisconnect(con, shutdown = TRUE)
mc <- unique(mc, by = c("k", "year"))
# company-level cap (permco) for ranking; every share class of the company gets its rank
co <- mc[, .(me_co = sum(me)), by = .(permco, year)]
setorder(co, year, -me_co)
co[, `:=`(rank = seq_len(.N), cum_pp = 100 * cumsum(me_co) / sum(me_co)), by = year]
co[, C_pp := cum_pp[rank == 1000L], by = year]
yrs <- sort(unique(co$year))
prev <- NULL; out <- list()
for (y in yrs) {
  d <- co[year == y]
  d[, prev_r1000 := NA]
  if (!is.null(prev)) d[prev, prev_r1000 := i.r1000, on = "permco"]
  if (y == 2006L) {
    d[, `:=`(pred_r1000 = rank <= 1000L, edge = C_pp)]
  } else {
    # new firms without a previous assignment: treat as previous R2000 if ranked below 1000
    d[is.na(prev_r1000), prev_r1000 := rank <= 1000L]
    d[, edge := fifelse(prev_r1000, C_pp + 2.5, C_pp - 2.5)]
    d[, pred_r1000 := fifelse(prev_r1000, cum_pp <= edge, cum_pp < edge)]
  }
  d[, run := cum_pp - edge]
  out[[as.character(y)]] <- d
  prev <- d[, .(permco, r1000 = pred_r1000)]
}
ru <- rbindlist(out, fill = TRUE)
ru[, `:=`(z_ru = as.integer(run > 0),
          d_ru = fcase(!is.na(prev_r1000) & prev_r1000 & !pred_r1000, 1L,
                       !is.na(prev_r1000) & !prev_r1000 & pred_r1000, -1L, default = 0L))]
ru <- mc[, .(k, permco, year)][ru, on = .(permco, year), nomatch = NULL]
qm <- setDT(arrow::read_parquet(p_build("q_map.parquet")))[, .(qtr = as.IDate(qtr), q_idx = as.integer(q_idx))]
qm[, year := year(qtr)]
ru <- qm[month(qtr) == 6L, .(year, q_idx)][ru, on = "year", nomatch = NULL]
# validation against actual switches (optional; skipped if ev_ru_dir.parquet is absent)
ru[, k := as.numeric(k)]
ev_ru_path <- file.path(IIA_WORK, "ev_ru_dir.parquet")
if (file.exists(ev_ru_path)) {
  ev <- setDT(arrow::read_parquet(ev_ru_path))[, .(k = as.numeric(j), year = year(as.IDate(A)), dir)]
  ru[ev, actual_switch := fifelse(i.dir == "down", 1L, -1L), on = .(k, year)]
  ru[is.na(actual_switch), actual_switch := 0L]
} else {
  ru[, actual_switch := NA_integer_]
}
val <- ru[, .(n_actual = sum(actual_switch != 0), n_pred = sum(d_ru != 0),
              hit_actual = sum(actual_switch != 0 & d_ru == actual_switch) / max(1, sum(actual_switch != 0)),
              pred_confirmed = sum(d_ru != 0 & d_ru == actual_switch) / max(1, sum(d_ru != 0)))]
print(val)
print(ru[, .(n_switch_pred = sum(d_ru != 0), n_actual = sum(actual_switch != 0)), by = year][order(year)])
arrow::write_parquet(ru[, .(k, year, q_idx, rank, cum_pp, C_pp, prev_r1000, pred_r1000, run, z_ru, d_ru, actual_switch)],
                     p_build("russell_rd.parquet"))
flow_log(SCR, "W01", sprintf("Stock-years ranked for Russell RD (May cap, banding); predicted switches %d, actual %d, actual matched %.0f%%",
                             val$n_pred, val$n_actual, 100 * val$hit_actual),
         uniqueN(ru$k), nrow(ru), nrow(ru), entity = "stocks")
cat(sprintf("%s finished in %.1f min.\n", SCR, (proc.time()[3] - t0) / 60))
