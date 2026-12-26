# ==============================================================================
# Attentive Asset Demand - exhibit T16 (Table 5, tab:default_passivity)
# File: code/analysis/T16_default_passivity.R
# Purpose: Brot-Goldberg et al. (2023, AER) exogenous default-passivity test on
#   CRSP corporate spin-offs (distcd = 3763) and 100%-stock mergers
#   (distcd = 3723, facshr = -1) over 2003-2022.
# Outputs: out/exhibits/T16_default_passivity.csv,
#          out/exhibits/T16_default_passivity_inertia.csv,
#          AAD_WORK/results/T16_default_passivity.rds
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "analysis", "_common.R"))
EX <- "T16_default_passivity"
set.seed(SEED_AAD)
tic()

con <- db_connect_with_iia()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)

q_map <- rd(IN$q_map)[, .(q_idx = as.integer(q_idx), qtr = as.IDate(qtr))]
setorder(q_map, qtr)

ev_raw <- db_query(con, "
  SELECT DISTINCT
    CAST(permno AS BIGINT) AS parent_k,
    CAST(acperm AS BIGINT) AS new_k,
    CAST(distcd AS INTEGER) AS distcd,
    COALESCE(exdt, paydt) AS ev_dt
  FROM read_parquet('{WRDS}/crsp_a_stock/dsedist/*.parquet')
  WHERE ((distcd = 3763) OR (distcd = 3723 AND facshr = -1))
    AND acperm IS NOT NULL AND acperm > 0 AND acperm <> permno
    AND COALESCE(exdt, paydt) >= DATE '2003-04-01'
    AND COALESCE(exdt, paydt) <= DATE '2022-06-30'
")
ev_raw[, ev_dt := as.IDate(ev_dt)]
ev_raw[, ev_type := ifelse(distcd == 3763L, "Spinoff", "StockMerger")]

q_dates <- q_map$qtr
idx_m <- findInterval(ev_raw$ev_dt - 1L, q_dates) + 1L
keep_m <- idx_m >= 2L & idx_m <= (nrow(q_map) - 4L)
ev_raw <- ev_raw[keep_m]
ev_raw[, q_ev := q_map$q_idx[idx_m[keep_m]]]
ev <- unique(ev_raw[, .(ev_type, parent_k, new_k, q_ev)])
ev[, eid := .I]

mf_fq <- rd(IN$mf_fq, c("f", "q_idx", "lipper", "A_f", "nh"))
mf_fq[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx))]
setkey(mf_fq, f, q_idx)

rel_k <- unique(c(ev$parent_k, ev$new_k))
rel_f <- unique(mf_fq$f)
DBI::dbWriteTable(con, "rel_k_tmp", data.frame(k = as.integer(rel_k)), temporary = TRUE, overwrite = TRUE)
DBI::dbWriteTable(con, "rel_f_tmp", data.frame(f = as.integer(rel_f)), temporary = TRUE, overwrite = TRUE)

h_ev <- db_query(con, "
  WITH h_q AS (
    SELECT
      CAST(h.f AS INTEGER) AS f,
      CAST(h.k AS INTEGER) AS k,
      EXTRACT(YEAR FROM h.r) AS yr,
      EXTRACT(QUARTER FROM h.r) AS qtr_num,
      h.r, h.ash, h.mv,
      ROW_NUMBER() OVER (
        PARTITION BY h.f, EXTRACT(YEAR FROM h.r), EXTRACT(QUARTER FROM h.r), h.k
        ORDER BY h.r DESC
      ) AS rn
    FROM iia.h h
    INNER JOIN rel_k_tmp rk ON CAST(h.k AS INTEGER) = rk.k
    INNER JOIN rel_f_tmp rf ON CAST(h.f AS INTEGER) = rf.f
    WHERE h.ash > 0 AND h.mv > 0
  )
  SELECT f, k, yr, qtr_num, r, ash, mv FROM h_q WHERE rn = 1
")
q_map[, `:=`(yr = year(qtr), qtr_num = quarter(qtr))]
h_ev <- merge(h_ev, q_map[, .(yr, qtr_num, q_idx)], by = c("yr", "qtr_num"))
h_ev[, c("yr", "qtr_num") := NULL]
setkey(h_ev, f, q_idx, k)

msf_me <- db_query(con, "
  WITH m_q AS (
    SELECT
      CAST(permno AS INTEGER) AS k,
      EXTRACT(YEAR FROM date) AS yr,
      EXTRACT(QUARTER FROM date) AS qtr_num,
      date,
      LN(GREATEST(ABS(prc) * shrout / 1000.0, 1e-6)) AS lme_msf,
      ROW_NUMBER() OVER (
        PARTITION BY permno, EXTRACT(YEAR FROM date), EXTRACT(QUARTER FROM date)
        ORDER BY date DESC
      ) AS rn
    FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
    INNER JOIN rel_k_tmp rk ON CAST(permno AS INTEGER) = rk.k
    WHERE date >= DATE '2003-01-01' AND date <= DATE '2023-12-31'
      AND prc IS NOT NULL AND shrout > 0
  )
  SELECT k, yr, qtr_num, lme_msf FROM m_q WHERE rn = 1
")
msf_me <- merge(msf_me, q_map[, .(yr, qtr_num, q_idx)], by = c("yr", "qtr_num"))
msf_me[, c("yr", "qtr_num") := NULL]
setkey(msf_me, k, q_idx)

s2 <- rd(IN$mf_stage2, c("f", "q_idx", "k", "lme"))
s2[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx), k = as.integer(k))]
fq_size <- s2[, .(
  f_lme_p10 = quantile(lme, 0.10, na.rm = TRUE),
  f_lme_p25 = quantile(lme, 0.25, na.rm = TRUE),
  f_lme_med = median(lme, na.rm = TRUE)
), by = .(f, q_idx)]
setkey(fq_size, f, q_idx)
rm(s2); gc()

h_pre <- h_ev[, .(f, q_idx, k, ash, mv)]
setkey(h_pre, k, q_idx, f)

ev_pre_parent <- merge(ev[, .(eid, ev_type, parent_k, new_k, q_ev, q_pre = q_ev - 1L)],
                       h_pre[, .(f, q_pre = q_idx, parent_k = k, parent_mv = mv)],
                       by = c("parent_k", "q_pre"), allow.cartesian = TRUE)
ev_pre_parent <- merge(ev_pre_parent, mf_fq[, .(f, q_pre = q_idx, lipper, A_f_pre = A_f)], by = c("f", "q_pre"))
ev_pre_parent <- merge(ev_pre_parent, mf_fq[, .(f, q_ev = q_idx, A_f_ev = A_f)], by = c("f", "q_ev"))
ev_pre_parent[, held_new_pre := 0L]
ev_pre_parent[h_pre[, .(f, q_pre = q_idx, new_k = k)], on = .(f, q_pre, new_k), held_new_pre := 1L]
treated <- ev_pre_parent[held_new_pre == 0L]

ev_lip <- unique(treated[, .(eid, ev_type, parent_k, new_k, q_ev, q_pre, lipper)])
fq_pair <- merge(mf_fq[, .(f, q_pre = q_idx, q_ev = q_idx + 1L, lipper)],
                 mf_fq[, .(f, q_ev = q_idx, A_f_ev = A_f)], by = c("f", "q_ev"))
setkey(fq_pair, lipper, q_pre)
setkey(ev_lip, lipper, q_pre)
panel <- merge(ev_lip, fq_pair[, .(f, q_pre, lipper, A_f_ev)], by = c("lipper", "q_pre"), allow.cartesian = TRUE)

panel[, `:=`(T_def = 0L, held_new_pre = 0L)]
panel[h_pre[, .(f, q_pre = q_idx, parent_k = k)], on = .(f, q_pre, parent_k), T_def := 1L]
panel[h_pre[, .(f, q_pre = q_idx, new_k = k)],    on = .(f, q_pre, new_k),    held_new_pre := 1L]
panel <- panel[held_new_pre == 0L]

for (hh in c(0L, 1L, 2L, 4L)) {
  qh_col <- paste0("q_h", hh)
  ex_col <- paste0("alive_h", hh)
  hd_col <- paste0("hold_h", hh)
  sh_col <- paste0("ash_h", hh)
  mv_col <- paste0("mv_h", hh)
  panel[, (qh_col) := q_ev + hh]
  panel[, (ex_col) := 0L]
  on_ex <- c("f", setNames("q_tmp", qh_col))
  panel[mf_fq[, .(f, q_tmp = q_idx)], on = on_ex, (ex_col) := 1L]
  panel[, (hd_col) := ifelse(get(ex_col) == 1L, 0L, NA_integer_)]
  panel[, c(sh_col, mv_col) := list(NA_real_, NA_real_)]
  on_hd <- c("f", setNames("q_tmp", qh_col), "new_k")
  panel[h_pre[, .(f, q_tmp = q_idx, new_k = k, ash_tmp = ash, mv_tmp = mv)],
        on = on_hd,
        c(hd_col, sh_col, mv_col) := list(ifelse(get(ex_col) == 1L, 1L, NA_integer_), i.ash_tmp, i.mv_tmp)]
}

panel[msf_me, on = .(new_k = k, q_ev = q_idx), lme_new := i.lme_msf]
panel[, q_ev1 := q_ev + 1L]
panel[msf_me, on = .(new_k = k, q_ev1 = q_idx), lme_new := fifelse(is.na(lme_new), i.lme_msf, lme_new)]
panel[fq_size, on = .(f, q_pre = q_idx), `:=`(f_lme_p10 = i.f_lme_p10, f_lme_p25 = i.f_lme_p25)]
panel[, off_size_p10 := as.integer(!is.na(lme_new) & !is.na(f_lme_p10) & lme_new < f_lme_p10)]
panel[, off_size_p25 := as.integer(!is.na(lme_new) & !is.na(f_lme_p25) & lme_new < f_lme_p25)]
panel[, exact_zero_h01 := fifelse(hold_h0 == 1L & hold_h1 == 1L & !is.na(ash_h0) & !is.na(ash_h1),
                                  as.integer(abs(ash_h1 - ash_h0) / pmax(ash_h0, 1) < 1e-4), NA_integer_)]
panel[, within2pct_h01 := fifelse(hold_h0 == 1L & hold_h1 == 1L & !is.na(ash_h0) & !is.na(ash_h1),
                                  as.integer(abs(ash_h1 - ash_h0) / pmax(ash_h0, 1) <= 0.02), NA_integer_)]
panel[, el_fe := .GRP, by = .(eid, lipper)]

run_bg_block <- function(dt, ev_label, sub_label) {
  rows <- list()
  for (hh in c(0L, 1L, 2L, 4L)) {
    hd <- paste0("hold_h", hh)
    d <- dt[!is.na(get(hd))]
    if (nrow(d) < 100L || sum(d$T_def == 1L) < 20L) next
    m_t <- mean(d[T_def == 1L, get(hd)])
    m_c <- mean(d[T_def == 0L, get(hd)])
    fit <- feols(as.formula(paste(hd, "~ T_def | el_fe + f")), data = d, cluster = ~eid + f, notes = FALSE)
    rows[[length(rows) + 1L]] <- data.table(
      ev_type = ev_label, subsample = sub_label, horizon_q = hh,
      n_treated = sum(d$T_def == 1L), n_control = sum(d$T_def == 0L),
      n_events = uniqueN(d$eid),
      mean_treated = m_t, mean_control = m_c, raw_diff = m_t - m_c,
      fe_diff = unname(coef(fit)["T_def"]), fe_se = unname(se(fit)["T_def"]),
      fe_t = unname(coef(fit)["T_def"] / se(fit)["T_def"])
    )
  }
  rbindlist(rows)
}

res_list <- list()
for (et in c("Spinoff", "StockMerger")) {
  d_et <- panel[ev_type == et]
  res_list[[length(res_list) + 1L]] <- run_bg_block(d_et, et, "All events")
  res_list[[length(res_list) + 1L]] <- run_bg_block(d_et[off_size_p10 == 1L], et, "Off-style: new_k < fund p10 size")
  res_list[[length(res_list) + 1L]] <- run_bg_block(d_et[off_size_p10 == 0L & !is.na(lme_new) & !is.na(f_lme_p10)], et, "On-style: new_k >= fund p10 size")
  res_list[[length(res_list) + 1L]] <- run_bg_block(d_et[off_size_p25 == 1L], et, "Off-style: new_k < fund p25 size")
}
res_tab <- rbindlist(res_list)
unt_all <- panel[hold_h0 == 1L & hold_h1 == 1L, .(
  subsample = "All events",
  n_kept = .N,
  exact_zero_share = mean(exact_zero_h01, na.rm = TRUE),
  within2pct_share = mean(within2pct_h01, na.rm = TRUE)
), by = .(ev_type, T_def)]
unt_off <- panel[hold_h0 == 1L & hold_h1 == 1L & off_size_p10 == 1L, .(
  subsample = "Off-style: new_k < fund p10 size",
  n_kept = .N,
  exact_zero_share = mean(exact_zero_h01, na.rm = TRUE),
  within2pct_share = mean(within2pct_h01, na.rm = TRUE)
), by = .(ev_type, T_def)]
unt <- rbindlist(list(unt_all, unt_off))
setorder(unt, ev_type, subsample, -T_def)
print(unt)

save_exhibit(EX, res_tab, list(default_tab = res_tab, inertia_tab = unt))
fwrite(unt, p_exh("T16_default_passivity_inertia.csv"))
toc("T16_default_passivity done")
