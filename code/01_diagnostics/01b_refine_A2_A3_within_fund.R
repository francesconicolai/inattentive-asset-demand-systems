# ==============================================================================
# Attentive Asset Demand - Prototype Script 01b (Within-Fund FE Refinement for A2 & A3)
# File: code/01b_refine_A2_A3_within_fund.R
# Purpose: Estimate Test A2 (2x2 Directional Diversion Matrix) and Test A3
#          (Zero-Stake Refill Discontinuity RD at w_j -> 0+) with exact
#          deal x Lipper + fund fixed effects (| el_id + f) and 1% tail screen
#          matching 15_cash_deployment_and_slot_margins.R.
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(arrow); library(data.table); library(duckdb); library(DBI); library(fixest)})
setFixest_nthreads(N_THREADS)

q_cut <- function(v, a = 0.01) {
  q <- quantile(v, c(a, 1 - a), na.rm = TRUE)
  !is.na(v) & v >= q[1] & v <= q[2]
}

con <- db_connect_iia_ro("iia.duckdb")

cat("=== REFINED TEST A3: Exact Zero-Stake Refill Discontinuity (20 <= nh0 <= 100, | eid + f) ===\n")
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
           count(CASE WHEN h0.k IS NOT NULL AND h1.k IS NULL AND h0.is_j = 0 THEN 1 END) AS n_oth_ex,
           count(CASE WHEN h0.k IS NOT NULL AND h1.k IS NULL AND h0.is_j = 1 THEN 1 END) AS n_tgt_ex
    FROM h0_u h0 FULL OUTER JOIN h1_u h1 ON h0.eid = h1.eid AND h0.f = h1.f AND h0.k = h1.k
    GROUP BY 1, 2
  )
  SELECT b.eid, b.f, b.r0, b.r1, b.wj, j.nh0_ex, j.nh1_ex, j.n_ent, j.n_oth_ex, j.n_tgt_ex
  FROM base b JOIN joined j ON j.eid = b.eid AND j.f = b.f
"))

f2 <- setDT(read_parquet(p_iia("flows2.parquet")))[, .(eid, f, flow2)]
cnt <- merge(cnt, f2, by = c("eid", "f"))[!is.na(flow2)]
cnt[, `:=`(
  holder  = as.integer(wj > 0),
  wj_pct  = 100 * wj,
  win_d   = as.numeric(as.Date(r1) - as.Date(r0)),
  dN      = nh1_ex - nh0_ex,
  refill  = n_ent - n_oth_ex,  # Exact surviving-portfolio slot refill (= dN + n_tgt_ex)!
  lnh0    = log(nh0_ex)
)]
cnt <- cnt[q_cut(dN) & q_cut(n_ent) & q_cut(n_oth_ex) & q_cut(flow2)]

cnt[, wj_bin := fcase(
  wj == 0,        "0_nonholder",
  wj_pct <= 0.10, "1_micro_le10bp",
  wj_pct <= 0.25, "2_tiny_10to25bp",
  wj_pct <= 0.75, "3_small_25to75bp",
  wj_pct <= 2.00, "4_med_75to200bp",
  default =       "5_large_gt200bp"
)]

m_ref_all  <- feols(refill ~ holder + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt, cluster = ~eid + f)
m_ref_bins <- feols(refill ~ i(wj_bin, ref = "0_nonholder") + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt, cluster = ~eid + f)
m_rd50     <- feols(refill ~ holder + wj_pct + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt[wj_pct <= 0.50], cluster = ~eid + f)
m_rd25     <- feols(refill ~ holder + wj_pct + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt[wj_pct <= 0.25], cluster = ~eid + f)

cat(sprintf("Exact slot-refill sample N = %d fund-deals (%d holders; %d micro <=10bp, %d tiny 10-25bp)\n",
            nrow(cnt), sum(cnt$holder), sum(cnt$wj_bin == "1_micro_le10bp"), sum(cnt$wj_bin == "2_tiny_10to25bp")))
cat(sprintf("Pooled holder slot refill = %+.3f slots (SE %.3f) | inflow slope = %+.3f (SE %.3f)\n",
            coef(m_ref_all)[["holder"]], se(m_ref_all)[["holder"]],
            coef(m_ref_all)[["flow2"]],  se(m_ref_all)[["flow2"]]))
print(coeftable(m_ref_bins)[1:5, ])
cat(sprintf("Zero-Stake RD Limit lim_{w_j -> 0+} E[Refill] (KKT corners predict 0.000):\n"))
cat(sprintf("  Bandwidth <= 50 bp: jump at 0+ = %+.3f slots (SE %.3f, t = %.2f) | slope on w_j(%%) = %+.3f (SE %.3f)\n",
            coef(m_rd50)[["holder"]], se(m_rd50)[["holder"]], coef(m_rd50)[["holder"]] / se(m_rd50)[["holder"]],
            coef(m_rd50)[["wj_pct"]], se(m_rd50)[["wj_pct"]]))
cat(sprintf("  Bandwidth <= 25 bp: jump at 0+ = %+.3f slots (SE %.3f, t = %.2f) | slope on w_j(%%) = %+.3f (SE %.3f)\n",
            coef(m_rd25)[["holder"]], se(m_rd25)[["holder"]], coef(m_rd25)[["holder"]] / se(m_rd25)[["holder"]],
            coef(m_rd25)[["wj_pct"]], se(m_rd25)[["wj_pct"]]))

cat("\n=== REFINED TEST A2: Within-Fund (| el_id + f) 2x2 Directional Diversion ===\n")
# Re-run 2x2 entry hazard with fund FE (| el_id + f) so niche-fund baseline entry into M_k=0 is absorbed!
fa_dt <- setDT(read_parquet(p_iia("fattr.parquet")))
cnt_f <- merge(cnt[, .(eid, f, r0 = as.IDate(r0), r1 = as.IDate(r1), wj, holder, flow2, nh0_ex, win_d)], fa_dt[, .(f, lipper)], by = "f")
cnt_f <- cnt_f[month(r0) %in% c(3L, 6L, 9L, 12L) & r0 >= as.IDate("2006-03-31") & r0 <= as.IDate("2023-12-31") & !is.na(lipper)]

con_m <- db_connect_mem()
dbExecute(con_m, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[!is.na(lme) & !is.na(lbe), .(k, r0 = as.IDate(qtr))]
duckdb_register(con_m, "fea_r", cnt_f)
duckdb_register(con_m, "univ_r", unique(sq))
dbExecute(con_m, sprintf("
  CREATE TABLE h_q AS
  SELECT h.f, CAST(h.r AS DATE) AS r, h.k, fa.lipper
  FROM iia.h h JOIN iia.qfr q ON q.f = h.f AND q.r = h.r
  JOIN iia.fr fr ON fr.f = h.f AND fr.r = h.r
  JOIN read_parquet('%s') fa ON fa.f = h.f
  WHERE h.mv > 0 AND fr.nh BETWEEN 20 AND 200 AND fa.lipper IS NOT NULL
    AND CAST(h.r AS DATE) >= '2003-01-01' AND CAST(h.r AS DATE) <= '2023-12-31'
", p_iia("fattr.parquet")))
dbExecute(con_m, "
  CREATE TABLE lip_cnt AS
  SELECT lr.lipper, lr.r0, h.k, count(DISTINCT h.f) AS n_peers_raw
  FROM (SELECT DISTINCT lipper, r0 FROM fea_r) lr
  JOIN h_q h ON h.lipper = lr.lipper AND h.r <= lr.r0 AND h.r >= lr.r0 - INTERVAL '1095 days'
  GROUP BY 1, 2, 3
")
dbExecute(con_m, "
  CREATE TABLE f_own3y AS
  SELECT DISTINCT fr.f, fr.r0, h.k, 1 AS own_3y
  FROM (SELECT DISTINCT f, r0 FROM fea_r) fr
  JOIN h_q h ON h.f = fr.f AND h.r <= fr.r0 AND h.r >= fr.r0 - INTERVAL '1095 days'
")
dbExecute(con_m, "
  CREATE TABLE h_r0 AS
  SELECT DISTINCT fr.f, fr.r0, h.k
  FROM (SELECT DISTINCT f, r0 FROM fea_r) fr
  JOIN iia.h h ON h.f = fr.f AND CAST(h.r AS DATE) = fr.r0 AND h.mv > 0
")
dbExecute(con_m, "
  CREATE TABLE h_r1 AS
  SELECT DISTINCT fr.f, fr.r1, h.k
  FROM (SELECT DISTINCT f, r1 FROM fea_r) fr
  JOIN iia.h h ON h.f = fr.f AND CAST(h.r AS DATE) = fr.r1 AND h.mv > 0
")

# Classify deal target j at (eid, lipper)
ev_j <- setDT(dbGetQuery(con, "SELECT eid, j FROM ev"))
cnt_f <- merge(cnt_f, ev_j, by = "eid")
duckdb_register(con_m, "fea_j", cnt_f)

div2 <- setDT(dbGetQuery(con_m, "
  WITH fr_l AS (SELECT DISTINCT f, r0, lipper FROM fea_j),
  u_tot AS (SELECT r0, count(*) AS n_univ FROM univ_r GROUP BY 1),
  lip_m1 AS (
    SELECT lc.lipper, lc.r0, count(*) AS n_raw_m1
    FROM lip_cnt lc JOIN univ_r u ON u.r0 = lc.r0 AND u.k = lc.k
    WHERE lc.n_peers_raw >= 3 GROUP BY 1, 2
  ),
  f_drop_bdy AS (
    SELECT fl.f, fl.r0, count(*) AS n_bdy
    FROM fr_l fl JOIN f_own3y fo ON fo.f = fl.f AND fo.r0 = fl.r0
    JOIN univ_r u ON u.r0 = fl.r0 AND u.k = fo.k
    JOIN lip_cnt lc ON lc.lipper = fl.lipper AND lc.r0 = fl.r0 AND lc.k = fo.k
    LEFT JOIN h_r0 h0 ON h0.f = fl.f AND h0.r0 = fl.r0 AND h0.k = fo.k
    WHERE lc.n_peers_raw = 3 AND h0.k IS NULL GROUP BY 1, 2
  ),
  f_held_u AS (
    SELECT fl.f, fl.r0, count(*) AS n_held_u,
           sum(CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) >= 3 THEN 1 ELSE 0 END) AS n_held_m1
    FROM fr_l fl JOIN h_r0 h0 ON h0.f = fl.f AND h0.r0 = fl.r0
    JOIN univ_r u ON u.r0 = fl.r0 AND u.k = h0.k
    LEFT JOIN lip_cnt lc ON lc.lipper = fl.lipper AND lc.r0 = fl.r0 AND lc.k = h0.k
    LEFT JOIN f_own3y fo ON fo.f = fl.f AND fo.r0 = fl.r0 AND fo.k = h0.k
    GROUP BY 1, 2
  ),
  cp AS (
    SELECT fl.f, fl.r0,
           coalesce(lm.n_raw_m1, 0) - coalesce(fb.n_bdy, 0) - coalesce(fh.n_held_m1, 0) AS n_cand_1,
           (ut.n_univ - coalesce(fh.n_held_u, 0)) - (coalesce(lm.n_raw_m1, 0) - coalesce(fb.n_bdy, 0) - coalesce(fh.n_held_m1, 0)) AS n_cand_0
    FROM fr_l fl JOIN u_tot ut ON ut.r0 = fl.r0
    LEFT JOIN lip_m1 lm ON lm.lipper = fl.lipper AND lm.r0 = fl.r0
    LEFT JOIN f_drop_bdy fb ON fb.f = fl.f AND fb.r0 = fl.r0
    LEFT JOIN f_held_u fh ON fh.f = fl.f AND fh.r0 = fl.r0
  ),
  ents AS (
    SELECT a.eid, a.f,
           sum(CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) >= 3 THEN 1 ELSE 0 END) AS ent_1,
           sum(CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) <  3 THEN 1 ELSE 0 END) AS ent_0
    FROM fea_j a
    JOIN h_r1 h1 ON h1.f = a.f AND h1.r1 = a.r1
    JOIN univ_r u ON u.r0 = a.r0 AND u.k = h1.k
    LEFT JOIN h_r0 h0 ON h0.f = a.f AND h0.r0 = a.r0 AND h0.k = h1.k
    LEFT JOIN lip_cnt lc ON lc.lipper = a.lipper AND lc.r0 = a.r0 AND lc.k = h1.k
    LEFT JOIN f_own3y fo ON fo.f = a.f AND fo.r0 = a.r0 AND fo.k = h1.k
    WHERE h0.k IS NULL AND h1.k <> a.j
    GROUP BY 1, 2
  )
  SELECT a.*, cp.n_cand_1, cp.n_cand_0,
         coalesce(e.ent_1, 0) AS ent_1, coalesce(e.ent_0, 0) AS ent_0,
         coalesce(lcj.n_peers_raw, 0) - coalesce(foj.own_3y, 0) AS loo_j
  FROM fea_j a
  JOIN cp ON cp.f = a.f AND cp.r0 = a.r0
  LEFT JOIN ents e ON e.eid = a.eid AND e.f = a.f
  LEFT JOIN lip_cnt lcj ON lcj.lipper = a.lipper AND lcj.r0 = a.r0 AND lcj.k = a.j
  LEFT JOIN f_own3y foj ON foj.f = a.f AND foj.r0 = a.r0 AND foj.k = a.j
"))

div2 <- div2[n_cand_1 >= 50L & n_cand_0 >= 50L]
lip_m <- div2[holder == 1L, .(M_j = as.integer(median(loo_j) >= 3L)), by = .(eid, lipper)]
div2 <- merge(div2, lip_m, by = c("eid", "lipper"))
div2[, `:=`(
  haz_1 = 1e4 * ent_1 / n_cand_1,
  haz_0 = 1e4 * ent_0 / n_cand_0,
  el_id = .GRP
), by = .(eid, lipper)]

# With BOTH deal x Lipper FE AND fund FE (| el_id + f), controlling for flow2, nh0_ex, win_d!
g11 <- feols(haz_1 ~ holder + flow2 + nh0_ex + win_d | el_id + f, div2[M_j == 1L], cluster = ~eid + f)
g10 <- feols(haz_0 ~ holder + flow2 + nh0_ex + win_d | el_id + f, div2[M_j == 1L], cluster = ~eid + f)
g01 <- feols(haz_1 ~ holder + flow2 + nh0_ex + win_d | el_id + f, div2[M_j == 0L], cluster = ~eid + f)
g00 <- feols(haz_0 ~ holder + flow2 + nh0_ex + win_d | el_id + f, div2[M_j == 0L], cluster = ~eid + f)

cat(sprintf("Within-Fund 2x2 Causal Entry Hazard (bp per unheld stock | deal*Lipper + fund FE, N = %d):\n", nrow(div2)))
cat(sprintf("  Core Target Deleted (M_j = 1):       D_{1 -> 1} = %+.3f bp (SE %.3f) | D_{1 -> 0} = %+.3f bp (SE %.3f)\n",
            coef(g11)[["holder"]], se(g11)[["holder"]], coef(g10)[["holder"]], se(g10)[["holder"]]))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): D_{0 -> 1} = %+.3f bp (SE %.3f) | D_{0 -> 0} = %+.3f bp (SE %.3f)\n",
            coef(g01)[["holder"]], se(g01)[["holder"]], coef(g00)[["holder"]], se(g00)[["holder"]]))

saveRDS(list(
  ref_all = coeftable(m_ref_all), ref_bins = coeftable(m_ref_bins),
  rd50 = coeftable(m_rd50), rd25 = coeftable(m_rd25),
  div2_wf = data.table(
    cell = c("1->1", "1->0", "0->1", "0->0"),
    est  = c(coef(g11)[["holder"]], coef(g10)[["holder"]], coef(g01)[["holder"]], coef(g00)[["holder"]]),
    se   = c(se(g11)[["holder"]],   se(g10)[["holder"]],   se(g01)[["holder"]],   se(g00)[["holder"]])
  )
), p_aad("res_approach_A_refined.rds"))

dbDisconnect(con_m, shutdown = TRUE)
dbDisconnect(con, shutdown = TRUE)
cat("Done.\n")
