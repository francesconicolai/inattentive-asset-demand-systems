# ==============================================================================
# Attentive Asset Demand - Script 18b (M9: Active-Only S&P 500 Entry Shock)
# File: code/18b_m9_active_only_sp500.R
# Purpose:
#   Fix the passive-indexer contamination in Script 18 by measuring S&P 500
#   addition entry strictly among:
#     (1) Active US equity mutual funds (CRSP active OEFs in iia.duckdb,
#         which exclude index funds and ETFs by construction), and
#     (2) Non-indexer Form 13F institutions (excluding institutions holding
#         >= 400 S&P 500 stocks, i.e., passive/quasi-index S&P 500 trackers).
#   Computes DiD excess entry (log-odds Delta psi) vs rank 401-600 controls.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
})
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("M9 FIX: ACTIVE-ONLY S&P 500 ADDITION ENTRY SHOCK (NO PASSIVE INDEXERS)\n")
cat("======================================================================\n")

con <- db_connect_mem()

# 1. S&P 500 additions (2005-2017) + full historical S&P 500 membership
sp5_all <- setDT(dbGetQuery(con, sprintf("
  SELECT CAST(permno AS INTEGER) AS k, CAST(start AS DATE) AS sp_s, CAST(ending AS DATE) AS sp_e
  FROM read_parquet('%s')
", p_wrds("crsp_a_indexes/dsp500list"))))

sp5_add <- sp5_all[sp_s >= as.IDate("2005-01-01") & sp_s <= as.IDate("2017-12-31")]
sp5_add[, `:=`(add_yr = year(sp_s), q_idx = as.integer(year(sp_s) * 4L + quarter(sp_s)))]

# Stock market-cap ranks (2004-2018)
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(me) & me > 0 & as.IDate(qtr) >= as.IDate("2004-09-30") & as.IDate(qtr) <= as.IDate("2018-03-31"),
  .(k = as.integer(k), r = as.IDate(qtr), me)
]
sq[, q_idx := as.integer(year(r) * 4L + quarter(r))]
sq[, me_rk := frank(-me, ties.method = "first"), by = q_idx]

# 2. Active-only 13F: exclude any 13F institution holding >= 400 S&P 500 stocks in a quarter
#    (removes Vanguard, BlackRock, State Street, and all S&P 500 index/closet-index trackers)
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "sp5_t", sp5_all)

h13_active <- setDT(dbGetQuery(con, "
  WITH inst_sp5 AS (
    SELECT h.f, CAST(h.r AS DATE) AS r,
           COUNT(DISTINCT CASE WHEN s.k IS NOT NULL THEN h.k END) AS n_sp5
    FROM d13.h h
    LEFT JOIN sp5_t s
      ON h.k = s.k AND CAST(h.r AS DATE) >= s.sp_s AND CAST(h.r AS DATE) <= s.sp_e
    WHERE h.mv > 0 AND CAST(h.r AS DATE) >= '2004-09-30' AND CAST(h.r AS DATE) <= '2018-03-31'
    GROUP BY 1, 2
  ),
  active_f AS (
    SELECT f, r FROM inst_sp5 WHERE n_sp5 < 400
  )
  SELECT CAST(h.r AS DATE) AS r, h.k, COUNT(DISTINCT h.f) AS n_act13f
  FROM d13.h h
  JOIN active_f a ON h.f = a.f AND CAST(h.r AS DATE) = a.r
  WHERE h.mv > 0
  GROUP BY 1, 2
"))
n_act13f_q <- setDT(dbGetQuery(con, "
  WITH inst_sp5 AS (
    SELECT h.f, CAST(h.r AS DATE) AS r,
           COUNT(DISTINCT CASE WHEN s.k IS NOT NULL THEN h.k END) AS n_sp5
    FROM d13.h h
    LEFT JOIN sp5_t s
      ON h.k = s.k AND CAST(h.r AS DATE) >= s.sp_s AND CAST(h.r AS DATE) <= s.sp_e
    WHERE h.mv > 0 AND CAST(h.r AS DATE) >= '2004-09-30' AND CAST(h.r AS DATE) <= '2018-03-31'
    GROUP BY 1, 2
  )
  SELECT r, COUNT(DISTINCT f) AS N_act13f_tot
  FROM inst_sp5 WHERE n_sp5 < 400
  GROUP BY 1
"))

# 3. Strictly active CRSP US equity mutual funds (from iia.duckdb, nh in [20, 200], excludes all index funds!)
dbExecute(con, sprintf("ATTACH '%s' AS mf (READ_ONLY)", p_iia("iia.duckdb")))
hmf_active <- setDT(dbGetQuery(con, "
  SELECT CAST(r AS DATE) AS r, k, COUNT(DISTINCT f) AS n_actmf
  FROM mf.h
  WHERE mv > 0 AND CAST(r AS DATE) >= '2004-09-30' AND CAST(r AS DATE) <= '2018-03-31'
  GROUP BY 1, 2
"))
n_actmf_q <- setDT(dbGetQuery(con, "
  SELECT CAST(r AS DATE) AS r, COUNT(DISTINCT f) AS N_actmf_tot
  FROM mf.h
  WHERE mv > 0 AND CAST(r AS DATE) >= '2004-09-30' AND CAST(r AS DATE) <= '2018-03-31'
  GROUP BY 1
"))
dbDisconnect(con, shutdown = TRUE)

for (dt_ in list(h13_active, n_act13f_q, hmf_active, n_actmf_q)) {
  dt_[, `:=`(r = as.IDate(r), q_idx = as.integer(year(as.IDate(r)) * 4L + quarter(as.IDate(r))))]
}
# Collapse to unique (k, q_idx) and (q_idx) (mf.h can have multiple month-ends inside a quarter)
h13_active <- h13_active[, .(n_act13f = max(n_act13f)), by = .(k, q_idx)]
n_act13f_q <- n_act13f_q[, .(N_act13f_tot = max(N_act13f_tot)), by = q_idx]
hmf_active <- hmf_active[, .(n_actmf = max(n_actmf)), by = .(k, q_idx)]
n_actmf_q  <- n_actmf_q[, .(N_actmf_tot = max(N_actmf_tot)), by = q_idx]

# Merge into stock-quarter panel
panel <- merge(sq, h13_active[, .(k, q_idx, n_act13f)], by = c("k", "q_idx"), all.x = TRUE)
panel <- merge(panel, n_act13f_q[, .(q_idx, N_act13f_tot)], by = "q_idx", all.x = TRUE)
panel <- merge(panel, hmf_active[, .(k, q_idx, n_actmf)], by = c("k", "q_idx"), all.x = TRUE)
panel <- merge(panel, n_actmf_q[, .(q_idx, N_actmf_tot)], by = "q_idx", all.x = TRUE)
panel[is.na(n_act13f), n_act13f := 0L]
panel[is.na(n_actmf),  n_actmf  := 0L]

panel[, `:=`(
  p13 = pmin(pmax(n_act13f / N_act13f_tot, 1e-5), 1 - 1e-5),
  pmf = pmin(pmax(n_actmf  / N_actmf_tot,  1e-5), 1 - 1e-5)
)]
panel[, `:=`(logit13 = qlogis(p13), logitmf = qlogis(pmf))]

setorder(panel, k, q_idx)
panel[, `:=`(
  lag_q      = shift(q_idx),
  lag_rk     = shift(me_rk),
  d_logit13  = logit13 - shift(logit13),
  d_logitmf  = logitmf - shift(logitmf),
  d_ln_n13   = log(pmax(n_act13f, 1)) - log(pmax(shift(n_act13f), 1)),
  d_ln_nmf   = log(pmax(n_actmf,  1)) - log(pmax(shift(n_actmf),  1))
), by = k]
panel <- panel[lag_q == q_idx - 1L]

sp_tag <- unique(sp5_add[, .(k, q_idx, add_yr)])
panel <- merge(panel, sp_tag, by = c("k", "q_idx"), all.x = TRUE)
panel[, is_add := as.integer(!is.na(add_yr))]

ctrl <- panel[is_add == 0L & lag_rk >= 401L & lag_rk <= 600L, .(
  c_dlog13 = mean(d_logit13, na.rm = TRUE),
  c_dlogmf = mean(d_logitmf, na.rm = TRUE),
  c_dln13  = mean(d_ln_n13,  na.rm = TRUE),
  c_dlnmf  = mean(d_ln_nmf,  na.rm = TRUE)
), by = q_idx]

adds <- merge(panel[is_add == 1L], ctrl, by = "q_idx")
adds[, `:=`(
  ex_dlog13 = d_logit13 - c_dlog13,
  ex_dlogmf = d_logitmf - c_dlogmf,
  ex_dln13  = d_ln_n13  - c_dln13,
  ex_dlnmf  = d_ln_nmf  - c_dlnmf
)]

summ <- function(dt, label) {
  data.table(
    sample = label, N = nrow(dt),
    act13f_dlogit = mean(dt$ex_dlog13, na.rm = TRUE),
    act13f_se     = sd(dt$ex_dlog13, na.rm = TRUE) / sqrt(sum(!is.na(dt$ex_dlog13))),
    act13f_dln    = mean(dt$ex_dln13,  na.rm = TRUE),
    actmf_dlogit  = mean(dt$ex_dlogmf, na.rm = TRUE),
    actmf_se      = sd(dt$ex_dlogmf, na.rm = TRUE) / sqrt(sum(!is.na(dt$ex_dlogmf))),
    actmf_dln     = mean(dt$ex_dlnmf,  na.rm = TRUE)
  )
}

res <- rbindlist(list(
  summ(adds, "All_2005_2017"),
  summ(adds[add_yr <= 2014], "2005_2014"),
  summ(adds[add_yr >= 2015], "2015_2017")
))
print(res)
fwrite(res, p_out("m9_active_only_sp500_entry.csv"))
cat(sprintf("[%.1fs] Saved out/m9_active_only_sp500_entry.csv\n", proc.time()[["elapsed"]] - t0))
