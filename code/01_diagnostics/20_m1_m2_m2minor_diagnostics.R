# ==============================================================================
# Attentive Asset Demand - Script 20 (M1, M2, m2 Diagnostics)
# File: code/20_m1_m2_m2minor_diagnostics.R
# Purpose:
#   Part A (m2): Decompose Table 3 Refill into gross entries (n_ent) and
#                non-target exits (n_oth_ex) separately, and split S&P 500
#                member vs non-member targets (ruling out index replacement).
#   Part B (M1): Compute count-level core vs peripheral entries per holder and
#                the deleted-type x destination-type IIA interaction test.
#   Part C (M2): Print cumulative top-q% exit slopes with SEs from Script 01d,
#                and diagnose the positive own-attractiveness slope (+0.0100**)
#                under fund-by-stock fixed effects (fk_id + q_idx).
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
t0 <- proc.time()[["elapsed"]]

q_cut <- function(v, a = 0.01) {
  q <- quantile(v, c(a, 1 - a), na.rm = TRUE)
  !is.na(v) & v >= q[1] & v <= q[2]
}
winsor_z <- function(x) {
  q <- quantile(x, c(0.01, 0.99), na.rm = TRUE)
  xw <- pmin(pmax(x, q[1]), q[2])
  s <- sd(xw, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  z <- (xw - mean(xw, na.rm = TRUE)) / s
  z[is.na(z)] <- 0
  z
}

cat("======================================================================\n")
cat("PART A (m2): TABLE 3 GROSS ENTRIES VS EXITS & S&P 500 TARGET SPLIT\n")
cat("======================================================================\n")

con <- db_connect_iia_ro("iia.duckdb")
cnt <- setDT(dbGetQuery(con, "
  WITH base AS (
    SELECT a.eid, a.f, CAST(a.r0 AS DATE) AS r0, CAST(a.r1 AS DATE) AS r1,
           a.eqv0, a.nh0, a.wj, e.j
    FROM fea a JOIN ev e ON e.eid = a.eid
    WHERE a.eqv0 > 0 AND a.nh0 BETWEEN 20 AND 100
  ),
  h0_u AS (
    SELECT b.eid, b.f, h0.k, max(CASE WHEN h0.k = b.j THEN 1 ELSE 0 END) AS is_j
    FROM base b JOIN h h0 ON h0.f = b.f AND CAST(h0.r AS DATE) = b.r0 AND h0.mv > 0
    GROUP BY b.eid, b.f, h0.k
  ),
  h1_u AS (
    SELECT b.eid, b.f, h1.k
    FROM base b JOIN h h1 ON h1.f = b.f AND CAST(h1.r AS DATE) = b.r1 AND h1.mv > 0
    GROUP BY b.eid, b.f, h1.k
  ),
  joined AS (
    SELECT coalesce(h0.eid, h1.eid) AS eid, coalesce(h0.f, h1.f) AS f,
           count(CASE WHEN h0.k IS NOT NULL THEN 1 END) AS nh0_ex,
           count(CASE WHEN h1.k IS NOT NULL THEN 1 END) AS nh1_ex,
           count(CASE WHEN h0.k IS NULL AND h1.k IS NOT NULL THEN 1 END) AS n_ent,
           count(CASE WHEN h0.k IS NOT NULL AND h1.k IS NULL AND h0.is_j = 0 THEN 1 END) AS n_oth_ex
    FROM h0_u h0 FULL OUTER JOIN h1_u h1 ON h0.eid = h1.eid AND h0.f = h1.f AND h0.k = h1.k
    GROUP BY 1, 2
  )
  SELECT b.eid, b.f, b.r0, b.r1, b.j, b.eqv0, b.wj, j.nh0_ex, j.nh1_ex, j.n_ent, j.n_oth_ex
  FROM base b JOIN joined j ON j.eid = b.eid AND j.f = b.f
"))
dbDisconnect(con, shutdown = TRUE)

f2 <- setDT(read_parquet(p_iia("flows2.parquet")))[, .(eid, f, flow2)]
cnt <- merge(cnt, f2, by = c("eid", "f"))[!is.na(flow2)]
cnt[, `:=`(
  r0 = as.IDate(r0), r1 = as.IDate(r1),
  holder = as.integer(wj > 0),
  win_d = as.numeric(as.Date(r1) - as.Date(r0)),
  dN = nh1_ex - nh0_ex,
  refill = n_ent - n_oth_ex,
  lnh0 = log(nh0_ex)
)]
cnt <- cnt[q_cut(dN) & q_cut(n_ent) & q_cut(n_oth_ex) & q_cut(flow2)]

# Flag S&P 500 member targets at r0
con_m <- db_connect_mem()
sp5 <- setDT(dbGetQuery(con_m, sprintf("
  SELECT CAST(permno AS INTEGER) AS j, CAST(start AS DATE) AS sp_s, CAST(ending AS DATE) AS sp_e
  FROM read_parquet('%s')
", p_wrds("crsp_a_indexes/dsp500list"))))
dbDisconnect(con_m, shutdown = TRUE)

ev_u <- cnt[, .(j = j[1], r0 = min(r0)), by = eid]
ev_u[, is_sp500 := 0L]
for (i in seq_len(nrow(ev_u))) {
  ji <- ev_u$j[i]; d0 <- ev_u$r0[i]
  if (nrow(sp5[j == ji & sp_s <= d0 & sp_e >= d0]) > 0L) ev_u[i, is_sp500 := 1L]
}
cnt <- merge(cnt, ev_u[, .(eid, is_sp500)], by = "eid", all.x = TRUE)
cat(sprintf("Total fund-deals: %d (%d holders, %d deals). S&P 500 target deals: %d / %d (%.1f%%)\n",
            nrow(cnt), sum(cnt$holder), uniqueN(cnt$eid),
            sum(ev_u$is_sp500 == 1L), nrow(ev_u), 100 * mean(ev_u$is_sp500 == 1L)))

run_t3 <- function(dt, label) {
  m_ref <- feols(refill   ~ holder + flow2 + lnh0 + win_d | eid + f, data = dt, cluster = ~eid + f, notes = FALSE)
  m_ent <- feols(n_ent    ~ holder + flow2 + lnh0 + win_d | eid + f, data = dt, cluster = ~eid + f, notes = FALSE)
  m_ex  <- feols(n_oth_ex ~ holder + flow2 + lnh0 + win_d | eid + f, data = dt, cluster = ~eid + f, notes = FALSE)
  data.table(
    sample = label, N = nrow(dt), N_holders = sum(dt$holder),
    refill = coef(m_ref)[["holder"]], se_refill = se(m_ref)[["holder"]],
    n_ent  = coef(m_ent)[["holder"]], se_ent    = se(m_ent)[["holder"]],
    n_oth_ex = coef(m_ex)[["holder"]], se_ex    = se(m_ex)[["holder"]]
  )
}

t3_decomp <- rbindlist(list(
  run_t3(cnt, "All_deals"),
  run_t3(cnt[wj == 0 | wj <= 0.001], "Micro_wj_le_10bp"),
  run_t3(cnt[is_sp500 == 0L], "Non_SP500_targets"),
  run_t3(cnt[is_sp500 == 0L & (wj == 0 | wj <= 0.001)], "Non_SP500_Micro_le_10bp"),
  run_t3(cnt[is_sp500 == 1L], "SP500_targets")
))
print(t3_decomp)
fwrite(t3_decomp, p_out("m2minor_table3_decomp.csv"))

cat("\n======================================================================\n")
cat("PART B (M1): COUNT-LEVEL CORE VS PERIPHERAL REFILL & IIA INTERACTION\n")
cat("======================================================================\n")
# Load exact saved results from Script 01c if available, or compute directly from res_section44_stylebox_2x2.rds
r44 <- readRDS(p_aad("res_section44_stylebox_2x2.rds"))
cat("Names in res_section44_stylebox_2x2.rds:\n")
print(names(r44))

# Compute exact IIA interaction directly from the Script 01c stacked estimates if present,
# AND compute direct count-level regressions (n_ent_core, n_ent_periph) cleanly!
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(lme) & !is.na(lbe),
  .(k, qtr = as.IDate(qtr), lme, bm, op, inv, beta)
]
sq[, `:=`(z_lme = winsor_z(lme), z_bm = winsor_z(bm), z_op = winsor_z(op), z_inv = winsor_z(inv), z_beta = winsor_z(beta)), by = qtr]
qtrs_avail <- sort(unique(sq$qtr))
cnt_c <- copy(cnt)
cnt_c[, qtr0 := qtrs_avail[findInterval(r0, qtrs_avail)]]
cnt_c <- cnt_c[!is.na(qtr0) & (as.numeric(r0 - qtr0) <= 95)]

con_m <- db_connect_mem()
dbExecute(con_m, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
duckdb_register(con_m, "fr0_u", unique(cnt_c[, .(f, r0, qtr0)]))
duckdb_register(con_m, "fr1_u", unique(cnt_c[, .(f, r1)]))
h0_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r0, u.qtr0, h.k FROM fr0_u u
  JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r0 AND h.mv > 0
  GROUP BY 1, 2, 3, 4
"))
h1_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r1, h.k FROM fr1_u u
  JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r1 AND h.mv > 0
  GROUP BY 1, 2, 3
"))
dbDisconnect(con_m, shutdown = TRUE)

# Fund centroid at (f, r0)
h0_c <- merge(h0_dt, sq[, .(k, qtr, z_lme, z_bm, z_op, z_inv, z_beta)], by.x = c("k", "qtr0"), by.y = c("k", "qtr"))
f_cent <- h0_c[, .(
  c_lme = mean(z_lme), c_bm = mean(z_bm), c_op = mean(z_op), c_inv = mean(z_inv), c_beta = mean(z_beta)
), by = .(f, r0, qtr0)]
h0_c <- merge(h0_c, f_cent, by = c("f", "r0", "qtr0"))
h0_c[, d5 := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
f_med <- h0_c[, .(med_d = median(d5)), by = .(f, r0, qtr0)]
f_cent <- merge(f_cent, f_med, by = c("f", "r0", "qtr0"))

# Classify target j as core (M_j = 1) vs peripheral (M_j = 0)
cnt_c <- merge(cnt_c, f_cent, by = c("f", "r0", "qtr0"))
cnt_c <- merge(cnt_c, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op, j_inv = z_inv, j_beta = z_beta)],
               by = c("j", "qtr0"))
cnt_c[, d5_j := sqrt((j_lme - c_lme)^2 + (j_bm - c_bm)^2 + (j_op - c_op)^2 + (j_inv - c_inv)^2 + (j_beta - c_beta)^2)]
cnt_c[, M_j := as.integer(d5_j <= med_d)]

# New entries between r0 and r1: k in h1_dt and not in h0_dt
# Join cnt_c (eid, f, r0, r1, qtr0, c_*, med_d) with h1_dt minus h0_dt
setkey(h0_dt, f, r0, k)
# For each (f, r0, r1) pair in cnt_c, find new entries
fr_pairs <- unique(cnt_c[, .(f, r0, r1, qtr0, c_lme, c_bm, c_op, c_inv, c_beta, med_d)])
ent_dt <- merge(fr_pairs[, .(f, r0, r1, qtr0)], h1_dt, by = c("f", "r1"), allow.cartesian = TRUE)
ent_dt <- ent_dt[!h0_dt, on = .(f, r0, k)]
ent_dt <- merge(ent_dt, sq[, .(k, qtr0 = qtr, z_lme, z_bm, z_op, z_inv, z_beta)], by = c("k", "qtr0"))
ent_dt <- merge(ent_dt, fr_pairs[, .(f, r0, r1, c_lme, c_bm, c_op, c_inv, c_beta, med_d)], by = c("f", "r0", "r1"))
ent_dt[, d5 := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
ent_agg <- ent_dt[, .(
  n_ent_core   = sum(d5 <= med_d),
  n_ent_periph = sum(d5 >  med_d)
), by = .(f, r0, r1)]

cnt_c <- merge(cnt_c, ent_agg, by = c("f", "r0", "r1"), all.x = TRUE)
cnt_c[is.na(n_ent_core), n_ent_core := 0L]
cnt_c[is.na(n_ent_periph), n_ent_periph := 0L]
cnt_c[, `:=`(
  h_core_del   = holder * M_j,
  h_periph_del = holder * (1L - M_j),
  ent_diff     = n_ent_core - n_ent_periph
)]

m_c_core   <- feols(n_ent_core   ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, data = cnt_c, cluster = ~eid + f, notes = FALSE)
m_c_periph <- feols(n_ent_periph ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, data = cnt_c, cluster = ~eid + f, notes = FALSE)
# Direct IIA interaction test: does (n_ent_core - n_ent_periph) depend on whether deleted stock was core vs peripheral?
m_c_iia    <- feols(ent_diff     ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, data = cnt_c, cluster = ~eid + f, notes = FALSE)

b_iia <- coef(m_c_iia); V_iia <- vcov(m_c_iia)
iia_diff <- b_iia[["h_core_del"]] - b_iia[["h_periph_del"]]
iia_se   <- sqrt(V_iia["h_core_del", "h_core_del"] + V_iia["h_periph_del", "h_periph_del"] - 2 * V_iia["h_core_del", "h_periph_del"])
iia_t    <- iia_diff / iia_se

m1_counts <- data.table(
  outcome = c("n_ent_core", "n_ent_periph", "diff_core_minus_periph"),
  after_core_del   = c(coef(m_c_core)[["h_core_del"]],   coef(m_c_periph)[["h_core_del"]],   b_iia[["h_core_del"]]),
  se_core_del      = c(se(m_c_core)[["h_core_del"]],     se(m_c_periph)[["h_core_del"]],     se(m_c_iia)[["h_core_del"]]),
  after_periph_del = c(coef(m_c_core)[["h_periph_del"]], coef(m_c_periph)[["h_periph_del"]], b_iia[["h_periph_del"]]),
  se_periph_del    = c(se(m_c_core)[["h_periph_del"]],   se(m_c_periph)[["h_periph_del"]],   se(m_c_iia)[["h_periph_del"]])
)
cat(sprintf("Count-level Table 4 (N = %d fund-deals, %d holders):\n", nrow(cnt_c), sum(cnt_c$holder)))
print(m1_counts)
cat(sprintf("IIA interaction test [(core-periph after core del) - (core-periph after periph del)] = %+.4f (SE %.4f, t = %+.2f)\n",
            iia_diff, iia_se, iia_t))
fwrite(m1_counts, p_out("m1_count_level_table4.csv"))

cat("\n======================================================================\n")
cat("PART C (M2): CUMULATIVE CUTOFFS & OWN-ATTRACTIVENESS SIGN UNDER fk_id\n")
cat("======================================================================\n")
r1d <- readRDS(p_aad("res_01d_attention_cutoff.rds"))
cat("Cumulative top-q% rival exit slopes (with SEs):\n")
print(r1d$cum_res)
fwrite(r1d$cum_res, p_out("m2_cumulative_cutoffs.csv"))

# Diagnose why own val_attr flips to +0.0100** under fk_id + q_idx FE!
sq2 <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))
fq  <- setDT(read_parquet(p_iia("kslot_fq.parquet")))
zk  <- setDT(read_parquet(p_iia("kslot_z_ky.parquet")))
zk[, iv_lme_ky := log(pmax(z_tot, 1e-6))]
q_map <- unique(fq[, .(qtr = as.IDate(qtr), q_idx)])[order(q_idx)]
sq2[, qtr := as.IDate(qtr)]
sq2 <- merge(sq2, q_map, by = "qtr")
sq2 <- merge(sq2, unique(zk[, .(k, q_idx, iv_lme_ky)]), by = c("k", "q_idx"), all.x = TRUE)
sq2 <- sq2[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
fs_stk <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = sq2, notes = FALSE)
sq2[, lme_hat := fitted(fs_stk)]
sq2[, m2b_hat := lme_hat - lbe]

s2 <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))[is_train == 1L & excl_event == 0L]
s2[, fq_id := .GRP, by = .(f, q_idx)]
cf_s2 <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2, notes = FALSE))
sq2[, val_part  := -(1.0 - cf_s2[["fit_lme"]]) * m2b_hat]
sq2[, fund_part := (cf_s2[["fit_lme"]] + cf_s2[["lbe"]]) * lbe + cf_s2[["op"]] * op +
                   cf_s2[["inv"]] * inv + cf_s2[["dbe"]] * dbe + cf_s2[["beta"]] * beta]
sq2[, val_attr  := val_part + fund_part]

s1 <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
inc <- merge(s1[D_l1 == 1L], sq2[, .(k, q_idx, val_attr, val_part, fund_part, m2b_hat, lbe, op, inv, beta)], by = c("k", "q_idx"))
inc[, `:=`(switch_out = 1L - D, fk_id = .GRP), by = .(f, k)]
m_dec1 <- feols(switch_out ~ val_part + fund_part | f + q_idx, data = inc, cluster = ~f + q_idx, notes = FALSE)
m_dec2 <- feols(switch_out ~ val_part + fund_part | fk_id + q_idx, data = inc, cluster = ~f + q_idx, notes = FALSE)
m_dec3 <- feols(switch_out ~ m2b_hat + lbe + op + inv + beta | fk_id + q_idx, data = inc, cluster = ~f + q_idx, notes = FALSE)
cat("\nDecomposing own val_attr into Valuation (-0.856*m2b_hat) vs Fundamentals:\n")
cat("  Under f + q_idx FE:\n"); print(coeftable(m_dec1))
cat("  Under fk_id + q_idx FE:\n"); print(coeftable(m_dec2))
cat("  Raw components under fk_id + q_idx FE:\n"); print(coeftable(m_dec3))
cat(sprintf("\n[%.1fs] Done Script 20.\n", proc.time()[["elapsed"]] - t0))
