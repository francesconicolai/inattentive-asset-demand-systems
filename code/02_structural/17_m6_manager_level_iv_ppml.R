# ==============================================================================
# Attentive Asset Demand - Script 17 (M6 Option B: Manager-Level IV-PPML)
# File: code/17_m6_manager_level_iv_ppml.R
# Purpose:
#   Apples-to-apples manager-level and manager-quarter-level estimation of b0
#   using the EXACT SAME IV-PPML estimator with and without zero holdings on
#   the exact same 13F institutions across all 6 Koijen-Yogo investor types.
#   Tests whether dropping zeros eliminates upward-sloping demand (b0 >= 1)
#   at the manager level as well as the pooled type level.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
  library(fixest)
})
setFixest_nthreads(N_THREADS)
set.seed(20261203L)
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("M6 OPTION B: APPLES-TO-APPLES MANAGER-LEVEL IV-PPML (WITH VS NO ZEROS)\n")
cat("======================================================================\n")

# 1. Load 13F type map and stock characteristics (exact same setup as Script 04)
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type), type_name = as.character(type_name))])
type_map <- type_map[, .N, by = .(mgrno, type, type_name)][order(-N), .SD[1], by = mgrno][, .(mgrno, type, type_name)]

sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) &
    as.IDate(qtr) >= as.IDate("2002-03-31") & as.IDate(qtr) <= as.IDate("2023-12-31"),
  .(k = as.integer(k), r = as.IDate(qtr), me, lme, lbe, op, inv, dbe, beta)
]
sq[, q_idx := as.integer(year(r) * 4L + quarter(r))]

con <- db_connect_mem()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "tmap", type_map)
duckdb_register(con, "sq_t", sq)

f_type <- setDT(dbGetQuery(con, "
  SELECT DISTINCT m.f, t.mgrno, t.type, t.type_name
  FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno
"))[, .SD[1], by = f]
duckdb_register(con, "ftype", f_type)

h13 <- setDT(dbGetQuery(con, "
  SELECT h.f, ft.type, ft.type_name, CAST(h.r AS DATE) AS r, h.k, h.mv, fr.eqv, fr.nh
  FROM d13.h h
  JOIN d13.fr fr ON fr.f = h.f AND fr.r = h.r
  JOIN ftype ft ON ft.f = h.f
  JOIN sq_t s ON s.k = h.k AND s.r = CAST(h.r AS DATE)
  WHERE h.mv > 0 AND fr.eqv > 0 AND fr.nh BETWEEN 20 AND 1000
    AND CAST(h.r AS DATE) >= '2002-03-31' AND CAST(h.r AS DATE) <= '2023-12-31'
"))
dbDisconnect(con, shutdown = TRUE)
h13[, `:=`(r = as.IDate(r), q_idx = as.integer(year(r) * 4L + quarter(r)), aum_per_k = eqv / nh)]
tot_k <- h13[, .(tot_aum_k = sum(aum_per_k)), by = .(q_idx, k)]
sq <- merge(sq, tot_k, by = c("q_idx", "k"), all.x = FALSE)

eval_qs <- sort(unique(sq[year(r) %in% 2005:2017 & quarter(r) == 4L, q_idx]))
type_names <- c("Banks", "Insurers", "InvAdvisors", "MutualFunds", "Pensions", "Other")

mgr_res_all <- list()
fq_res_all  <- list()
hold_rates  <- list()

for (tp in 1:6) {
  tp_nm <- type_names[tp]
  ht <- h13[type == tp]
  f_u <- unique(ht[q_idx %in% eval_qs, f])
  if (length(f_u) > 250L) {
    f_aum <- ht[q_idx %in% eval_qs, .(maum = mean(eqv)), by = f][order(-maum)]
    f_keep <- c(f_aum$f[1:125], sample(f_aum$f[126:nrow(f_aum)], 125L))
    ht <- ht[f %in% f_keep]
  }

  u_chunks <- lapply(eval_qs, function(qq) {
    f_act <- unique(ht[q_idx == qq, .(f, eqv, nh)])
    if (nrow(f_act) == 0L) return(NULL)
    u11 <- unique(ht[f %in% f_act$f & q_idx >= (qq - 11L) & q_idx <= qq, .(f, k)])
    u11 <- merge(u11, sq[q_idx == qq], by = "k", all.x = FALSE)
    u11 <- merge(u11, f_act, by = "f", all.x = FALSE)
    hq <- ht[q_idx == qq, .(f, k, mv, aum_per_k)]
    u11 <- merge(u11, hq, by = c("f", "k"), all.x = TRUE)
    u11[is.na(mv), `:=`(mv = 0.0, aum_per_k = 0.0)]
    u11[, `:=`(D = as.integer(mv > 0), rel_w = mv / eqv, iv_lme_ky = log(pmax(tot_aum_k - aum_per_k, 1e-6)))]
    u11
  })
  u_tp <- rbindlist(u_chunks)

  # Also record exact holding rate on U_11q (needed for M7 check of eq. 19!)
  hold_rates[[tp]] <- data.table(
    type = tp, type_name = tp_nm,
    N_u11 = nrow(u_tp), N_held = sum(u_tp$D == 1L),
    hold_rate_u11 = mean(u_tp$D)
  )

  # First-stage control function residual
  fs_tp <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_tp)
  u_tp[, cf_v := resid(fs_tp)]

  # (A) Manager-level (pooled across quarters per manager f with | q_idx FE)
  f_list <- unique(u_tp$f)
  m_rows <- lapply(f_list, function(fid) {
    df <- u_tp[f == fid]
    n_pos <- sum(df$D == 1L)
    n_zer <- sum(df$D == 0L)
    if (n_pos < 30L || n_zer < 5L) return(NULL)
    maum <- mean(unique(df[, .(q_idx, eqv)])$eqv)
    f1 <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | q_idx,
                          data = df, notes = FALSE, warn = FALSE), error = function(e) NULL)
    f2 <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | q_idx,
                          data = df[D == 1L], notes = FALSE, warn = FALSE), error = function(e) NULL)
    fl <- tryCatch(feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | q_idx,
                         data = df[D == 1L & rel_w > 0], notes = FALSE, warn = FALSE), error = function(e) NULL)
    if (is.null(f1) || is.null(f2) || is.null(fl)) return(NULL)
    b1 <- coef(f1)[["lme"]]; b2 <- coef(f2)[["lme"]]; bl <- coef(fl)[["lme"]]
    if (any(!is.finite(c(b1, b2, bl)))) return(NULL)
    data.table(type = tp, type_name = tp_nm, f = fid, maum = maum, n_pos = n_pos, n_zer = n_zer,
               b0_1s_ppml = b1, b0_s2_ppml = b2, b0_s2_2sls = bl)
  })
  mgr_dt <- rbindlist(m_rows)
  mgr_res_all[[tp]] <- mgr_dt

  # (B) Manager-quarter level (exact KY19 granularity, nh >= 30 & n_zer >= 5)
  fq_counts <- u_tp[, .(n_pos = sum(D == 1L), n_zer = sum(D == 0L), eqv = eqv[1]), by = .(f, q_idx)]
  fq_ok <- fq_counts[n_pos >= 30L & n_zer >= 5L]
  # Sample up to 400 manager-quarters per type if > 400 to keep runtime under ~20s
  if (nrow(fq_ok) > 400L) fq_ok <- fq_ok[sample(.N, 400L)]
  fq_rows <- lapply(seq_len(nrow(fq_ok)), function(i) {
    df <- u_tp[f == fq_ok$f[i] & q_idx == fq_ok$q_idx[i]]
    f1 <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v,
                          data = df, notes = FALSE, warn = FALSE), error = function(e) NULL)
    f2 <- tryCatch(fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v,
                          data = df[D == 1L], notes = FALSE, warn = FALSE), error = function(e) NULL)
    fl <- tryCatch(feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v,
                         data = df[D == 1L & rel_w > 0], notes = FALSE, warn = FALSE), error = function(e) NULL)
    if (is.null(f1) || is.null(f2) || is.null(fl)) return(NULL)
    b1 <- coef(f1)[["lme"]]; b2 <- coef(f2)[["lme"]]; bl <- coef(fl)[["lme"]]
    if (any(!is.finite(c(b1, b2, bl)))) return(NULL)
    data.table(type = tp, type_name = tp_nm, f = fq_ok$f[i], q_idx = fq_ok$q_idx[i], eqv = fq_ok$eqv[i],
               b0_1s_ppml = b1, b0_s2_ppml = b2, b0_s2_2sls = bl)
  })
  fq_res_all[[tp]] <- rbindlist(fq_rows)
  cat(sprintf("[%.1fs] %s: %d managers, %d manager-quarters estimated (hold rate U11q = %.3f)\n",
              proc.time()[["elapsed"]] - t0, tp_nm, nrow(mgr_dt), nrow(fq_res_all[[tp]]), mean(u_tp$D)))
}

mgr_all <- rbindlist(mgr_res_all)
fq_all  <- rbindlist(fq_res_all)
hr_all  <- rbindlist(hold_rates)

mgr_sum <- mgr_all[, .(
  n_mgr         = .N,
  aum_1s_ge1    = 100 * sum(maum * (b0_1s_ppml >= 1)) / sum(maum),
  aum_s2_ge1    = 100 * sum(maum * (b0_s2_ppml >= 1)) / sum(maum),
  aum_s2lin_ge1 = 100 * sum(maum * (b0_s2_2sls >= 1)) / sum(maum),
  ew_1s_ge1     = 100 * mean(b0_1s_ppml >= 1),
  ew_s2_ge1     = 100 * mean(b0_s2_ppml >= 1),
  med_1s_ppml   = median(b0_1s_ppml),
  med_s2_ppml   = median(b0_s2_ppml),
  med_s2_2sls   = median(b0_s2_2sls),
  med_wedge     = median(b0_1s_ppml - b0_s2_ppml)
), by = .(type, type_name)][order(type)]

fq_sum <- fq_all[, .(
  n_fq          = .N,
  aum_1s_ge1    = 100 * sum(eqv * (b0_1s_ppml >= 1)) / sum(eqv),
  aum_s2_ge1    = 100 * sum(eqv * (b0_s2_ppml >= 1)) / sum(eqv),
  aum_s2lin_ge1 = 100 * sum(eqv * (b0_s2_2sls >= 1)) / sum(eqv),
  ew_1s_ge1     = 100 * mean(b0_1s_ppml >= 1),
  ew_s2_ge1     = 100 * mean(b0_s2_ppml >= 1),
  med_1s_ppml   = median(b0_1s_ppml),
  med_s2_ppml   = median(b0_s2_ppml),
  med_wedge     = median(b0_1s_ppml - b0_s2_ppml)
), by = .(type, type_name)][order(type)]

cat("\n=== MANAGER-LEVEL IV-PPML (POOLED ACROSS QUARTERS PER MANAGER) ===\n")
print(mgr_sum)
cat("\n=== MANAGER-QUARTER-LEVEL IV-PPML (EXACT KY19 GRANULARITY) ===\n")
print(fq_sum)
cat("\n=== HOLDING RATES ON U_11q (FOR EQ. 19 CHECK) ===\n")
print(hr_all)

fwrite(mgr_sum, p_out("m6_manager_level_iv_ppml.csv"))
fwrite(fq_sum,  p_out("m6_manager_quarter_iv_ppml.csv"))
fwrite(hr_all,  p_out("m7_u11q_holding_rates.csv"))
cat(sprintf("\n[%.1fs] Done.\n", proc.time()[["elapsed"]] - t0))
