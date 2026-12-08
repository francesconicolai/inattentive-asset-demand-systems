# ==============================================================================
# Attentive Asset Demand - shared setup for code/analysis/ exhibit scripts
# File: code/analysis/_common.R
# Rules for every exhibit script:
#   1. Read panels ONLY through IN$... below (the rebuilt data layer in
#      AAD_WORK/build). Never read the old kslot_*.parquet, iia13f_ky.duckdb
#      panels or old res_*.rds files.
#   2. Never sample funds or institutions. Row subsampling of non-entrants is
#      allowed only through the cb_keep / ipw columns written by the builders.
#   3. Save estimates to p_res("<exhibit>.rds"), the exhibit table to
#      out/exhibits/<exhibit>.csv (and .tex fragment if a table), and every number
#      the paper quotes from this exhibit via save_numbers().
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({
  library(data.table); library(arrow); library(duckdb); library(DBI); library(fixest)
})
setFixest_nthreads(N_THREADS)
data.table::setDTthreads(N_THREADS)

AAD_RES <- file.path(AAD_WORK, "results")
AAD_EXH <- file.path(AAD_OUT, "exhibits")
for (d_ in c(AAD_RES, AAD_EXH)) dir.create(d_, showWarnings = FALSE, recursive = TRUE)
p_res <- function(...) file.path(AAD_RES, ...)
p_exh <- function(...) file.path(AAD_EXH, ...)
OLD_OUT  <- file.path(AAD_PROJ, "reference", "old_out")   # frozen old outputs, for comparison only
OLD_WORK <- file.path(AAD_PROJ, "reference", "old_results")                               # old res_*.rds live directly in AAD_WORK

# ---- Input registry (rebuilt data layer) --------------------------------------
IN <- list(
  # stocks
  stock_q        = p_build("demand_stock_q.parquet"),
  ibes_q         = p_build("ibes_stock_q.parquet"),
  q_map          = p_build("q_map.parquet"),
  # mutual funds (B01): all funds passing the filters, no fund sampling
  mf_fq          = p_build("mf_fq.parquet"),            # fund-quarters, A_f, w0, nh, excl_event, is_train
  mf_funds       = p_build("mf_funds.parquet"),         # Stage-1 universe, cand12 = old candidacy flag
  mf_stage2      = p_build("mf_stage2.parquet"),        # positive holdings, y_ky, iv_lme_ky
  mf_train       = p_build("mf_stage1_cre.parquet"),    # 2006-2016 training, cb subsample + ipw/cb_offset
  mf_fe          = p_build("mf_stage1_fe.parquet"),     # training switching pairs
  mf_pos_trades  = p_build("mf_pos_trades.parquet"),    # B04: share changes of continuing positions
  f13_pos_trades = p_build("f13_pos_trades.parquet"),   # B04: same for 13F
  mf_fund_flows  = p_build("mf_fund_flows.parquet"),    # B05: CRSP fund flows (portno-quarter)
  stock_fit      = p_build("stock_fit.parquet"),        # B05: flow-induced trading / ME
  mf_pos_triggers = p_build("mf_pos_triggers.parquet"), # B06: leave-own-out FIT and abnormal return of q-1 positions
  stock_abret    = p_build("stock_abret.parquet"),      # B06: stock-quarter abnormal return (pct)
  russell_rd     = p_build("russell_rd.parquet"),       # B07: predicted Russell 1000/2000 membership, RD variables
  mf_test        = p_build("mf_test_full.parquet"),     # 2017-2023 holdout, unsubsampled
  mf_test_cb     = p_build("mf_test_cb.parquet"),       # 2017-2023 holdout, cb subsample + ipw
  mf_s1_full     = p_build("mf_s1_full"),               # all choice sets, all fund-quarters (hive by q_idx)
  mf_z_ky        = p_build("mf_z_ky.parquet"),
  mf_u_lip       = p_build("mf_u_lip.parquet"),
  mf_fk_mundlak  = p_build("mf_fk_mundlak_train.parquet"),
  mf_f_q0        = p_build("mf_f_q0.parquet"),
  # 13F (B02): all typed institutions, no institution sampling; q_idx = 4*year + quarter
  f13_types      = p_build("f13_types.parquet"),
  f13_fq         = p_build("f13_fq.parquet"),
  f13_holdings   = p_build("f13_holdings.parquet"),
  f13_holdings_all = p_build("f13_holdings_all.parquet"), # no holdings band (Section 6 ownership, flows)
  f13_z_ky       = p_build("f13_z_ky.parquet"),
  f13_panel      = p_build("f13_panel"),                # own 12q universe (hive by type)
  f13fix_fq      = p_build("f13fix_fq.parquet"),
  f13fix_holdings= p_build("f13fix_holdings.parquet"),
  f13fix_panel   = p_build("f13fix_panel")              # fixed top-1,000 grid (hive by type)
)
# Raw upstream inputs that exhibit scripts may still read directly (read-only,
# unsampled): iia.duckdb base tables h, fr, qfr, tna, fea and the parquet files
# fattr, flows2, pos, ev* in IIA_WORK; the KY19 replication bundle
# t_ky19_replication_and_mf.rds (Table 6 Panel A summary only) and
# t_ky19_twostage_13f_full.rds (household b0 in Section 6); F:/WRDS tables.

TYPE_NAMES <- c("Banks", "Insurers", "InvAdvisors", "MutualFunds", "Pensions", "Other")

# ---- Loaders --------------------------------------------------------------------
rd <- function(path, cols = NULL) {
  if (!file.exists(path)) stop("Missing build input: ", path, " (run code/build first)")
  if (is.null(cols)) setDT(read_parquet(path)) else setDT(read_parquet(path, col_select = tidyselect::all_of(cols)))
}
# Open a hive-partitioned dataset with an optional dplyr-free filter expressed in SQL
rd_sql <- function(sql) {
  con <- db_connect_mem(); on.exit(dbDisconnect(con, shutdown = TRUE))
  db_query(con, sql)
}
# Full choice sets for chosen quarters, with fund-quarter weights attached
# (w_tot = 0 for non-held stocks; rel_w = w_tot / w0). Replaces kslot_full_u_eval.
load_mf_u_eval <- function(q_idxs, non_event_only = TRUE) {
  ql <- paste(as.integer(q_idxs), collapse = ",")
  rd_sql(sprintf("
    SELECT u.*, coalesce(s.w_tot, 0.0) AS w_tot, coalesce(s.w_tot, 0.0) / greatest(u.w0, 1e-4) AS rel_w
    FROM read_parquet('%s/*/*.parquet', hive_partitioning = true) u
    LEFT JOIN read_parquet('%s') s ON s.f = u.f AND s.q_idx = u.q_idx AND s.k = u.k
    WHERE u.q_idx IN (%s) %s",
    IN$mf_s1_full, IN$mf_stage2, ql, if (non_event_only) "AND u.excl_event = 0" else ""))
}
# 13F panels by type; cb_only keeps the choice-based subsample (use ipw as weight)
load_13f_panel <- function(type, fixed = FALSE, q_idxs = NULL, cb_only = FALSE) {
  root <- if (fixed) IN$f13fix_panel else IN$f13_panel
  w <- c(if (!is.null(q_idxs)) sprintf("q_idx IN (%s)", paste(as.integer(q_idxs), collapse = ",")),
         if (cb_only) "cb_keep = 1")
  rd_sql(sprintf("SELECT * FROM read_parquet('%s/type=%d/*.parquet') %s", root, as.integer(type),
                 if (length(w)) paste("WHERE", paste(w, collapse = " AND ")) else ""))
}

# ---- Outputs --------------------------------------------------------------------
# Every number the paper quotes from an exhibit, with the old value for comparison.
# dt: data.table(key, value, old_value = NA, note = "")
save_numbers <- function(exhibit, dt) {
  dt <- as.data.table(dt)
  if ("key_" %in% names(dt)) setnames(dt, "key_", "key")   # data.table(key = ...) would set a sort key
  if (!"old_value" %in% names(dt)) dt[, old_value := NA_real_]
  if (!"note" %in% names(dt)) dt[, note := ""]
  dt[, exhibit := exhibit]
  setcolorder(dt, c("exhibit", "key", "value", "old_value", "note"))
  fwrite(dt, p_exh(sprintf("%s_numbers.csv", exhibit)))
  invisible(dt)
}
save_exhibit <- function(exhibit, tab, res = NULL) {
  fwrite(as.data.table(tab), p_exh(sprintf("%s.csv", exhibit)))
  if (!is.null(res)) saveRDS(res, p_res(sprintf("%s.rds", exhibit)))
  invisible(tab)
}
# Old value helper: read a column/row from a frozen old CSV
old_csv <- function(file) fread(file.path(OLD_OUT, file))
tic <- function() assign(".t0_ex", proc.time()[["elapsed"]], envir = .GlobalEnv)
toc <- function(msg = "") cat(sprintf("[%.1f min] %s\n", (proc.time()[["elapsed"]] - get(".t0_ex", envir = .GlobalEnv)) / 60, msg))
