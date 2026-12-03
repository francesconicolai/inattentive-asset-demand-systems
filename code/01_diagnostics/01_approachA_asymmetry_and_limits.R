# ==============================================================================
# Attentive Asset Demand - Prototype Script 01 (Approach A: Nonparametric & Reduced-Form)
# File: code/01_approachA_asymmetry_and_limits.R
# Purpose: Test standard full-consideration asset-demand models (Expected Utility,
#          Mean-Variance with/without KKT short-sale corners, single-stage Logit,
#          and full-consideration K-slot) against Attentive Two-Stage Demand:
#   Test A1: Abaluck & Adams-Prassl (2021) Table 3 Excess-Default / Incumbent vs.
#            Rival Shock Asymmetry in routine quarterly portfolio transitions.
#   Test A2: Directional Leave-One-Out Diversion Asymmetry (D_{0->1} vs D_{1->0})
#            across the pre-announcement consideration boundary vs. Intensive IIA.
#   Test A3: Zero-Stake Refill Discontinuity (lim_{w_j -> 0+} E[Refill]) separating
#            KKT short-sale corners & fixed monitoring costs kappa from |S| <= K.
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
t0_script <- proc.time()[3]

cat("======================================================================\n")
cat("TEST A1: Abaluck-Adams Table 3 Excess Sensitivity to Incumbent Shocks\n")
cat("======================================================================\n")

# 1. Load clean quarterly stock characteristics + KY19 instrument & Stage-2 positive holdings
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))
fq <- setDT(read_parquet(p_iia("kslot_fq.parquet")))
zk <- setDT(read_parquet(p_iia("kslot_z_ky.parquet")))
zk[, iv_lme_ky := log(pmax(z_tot, 1e-6))]
q_map <- unique(fq[, .(qtr = as.IDate(qtr), q_idx)])[order(q_idx)]
sq[, qtr := as.IDate(qtr)]
sq <- merge(sq, q_map, by = "qtr", all.x = FALSE)
sq <- merge(sq, unique(zk[, .(k, q_idx, iv_lme_ky)]), by = c("k", "q_idx"), all.x = TRUE)
sq <- sq[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]

# First stage for endogenous log market equity (quarter FE)
fs_stk <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = sq)
sq[, lme_hat := fitted(fs_stk)]
sq[, m2b_hat := lme_hat - lbe]  # instrumented log market-to-book (price per unit book!)

# Stage-2 conditional-on-consideration (w > 0) 2SLS conviction index on training non-event panel
s2 <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))[is_train == 1L & excl_event == 0L]
s2[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_iv <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2, cluster = ~f)
cf_s2 <- coef(m_s2_iv)
cat(sprintf("Stage-2 (w > 0) 2SLS: b0_lme = %.4f (SE %.4f), b_lbe = %.4f, b_op = %.4f, b_inv = %.4f, b_beta = %.4f\n",
            cf_s2[["fit_lme"]], se(m_s2_iv)[["fit_lme"]], cf_s2[["lbe"]], cf_s2[["op"]], cf_s2[["inv"]], cf_s2[["beta"]]))

# Note: In Stage 2, conditional on fundamental lbe, higher price (m2b_hat) lowers expected return when b0_lme < 1:
# Share-demand attractiveness wrt price is -(1 - b0_lme)*m2b_hat, while weight log-odds index is delta_hat:
sq[, delta_iv := cf_s2[["fit_lme"]] * lme_hat + cf_s2[["lbe"]] * lbe +
                 cf_s2[["op"]] * op + cf_s2[["inv"]] * inv +
                 cf_s2[["dbe"]] * dbe + cf_s2[["beta"]] * beta]
# Fundamental non-price conviction index (pure fundamental attributes + valuation discount -(1 - b0)*m2b_hat):
sq[, val_attr := -(1.0 - cf_s2[["fit_lme"]]) * m2b_hat + (cf_s2[["fit_lme"]] + cf_s2[["lbe"]]) * lbe +
                 cf_s2[["op"]] * op + cf_s2[["inv"]] * inv + cf_s2[["dbe"]] * dbe + cf_s2[["beta"]] * beta]

setkey(sq, k, q_idx)
sq[, q_prev := shift(q_idx, 1L), by = k]
sq[, `:=`(
  d_m2b   = fifelse(q_idx - q_prev == 1L, m2b_hat - shift(m2b_hat, 1L), NA_real_),
  d_op    = fifelse(q_idx - q_prev == 1L, op      - shift(op, 1L),      NA_real_),
  d_inv   = fifelse(q_idx - q_prev == 1L, inv     - shift(inv, 1L),     NA_real_),
  d_beta  = fifelse(q_idx - q_prev == 1L, beta    - shift(beta, 1L),    NA_real_),
  d_delta = fifelse(q_idx - q_prev == 1L, delta_iv - shift(delta_iv, 1L), NA_real_),
  d_val   = fifelse(q_idx - q_prev == 1L, val_attr - shift(val_attr, 1L), NA_real_)
), by = k]

sq_chg <- sq[!is.na(d_m2b) & !is.na(d_op) & !is.na(d_inv) & !is.na(d_beta)]

# Load Stage-1 panel (contains both incumbents D_l1 == 1 and sampled unheld Lipper peers D_l1 == 0 with IPW!)
s1 <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1 <- merge(s1, sq_chg[, .(k, q_idx, m2b_hat, d_m2b, d_op, d_inv, d_beta, d_delta, d_val, delta_iv, val_attr)],
            by = c("k", "q_idx"), all.x = FALSE)

# Compute IPW-weighted rival attribute levels AND changes among unheld Lipper peers (D_l1 == 0)
riv_all <- s1[D_l1 == 0L, {
  q90 <- quantile(val_attr, 0.90, na.rm = TRUE)
  top <- val_attr >= q90
  .(riv_l_m2b   = weighted.mean(m2b_hat,  ipw, na.rm = TRUE),
    riv_l_op    = weighted.mean(op,       ipw, na.rm = TRUE),
    riv_l_val   = weighted.mean(val_attr, ipw, na.rm = TRUE),
    top_l_m2b   = weighted.mean(m2b_hat[top],  ipw[top], na.rm = TRUE),
    top_l_val   = weighted.mean(val_attr[top], ipw[top], na.rm = TRUE),
    riv_d_val   = weighted.mean(d_val,    ipw, na.rm = TRUE),
    top_d_val   = weighted.mean(d_val[top],    ipw[top], na.rm = TRUE),
    n_riv       = .N)
}, by = .(f, q_idx)]

inc_dt <- merge(s1[D_l1 == 1L], riv_all[n_riv >= 10L], by = c("f", "q_idx"))
inc_dt[, switch_out := 1L - D]  # 1 if incumbent holding is exited at quarter t (AA Eq. 37 y_it)
inc_dt[, fk_id := .GRP, by = .(f, k)]
inc_dt[, lq_id := .GRP, by = .(lipper, q_idx)]
inc_dt[, `:=`(
  rel_l_val   = val_attr - riv_l_val,
  rel_top_val = val_attr - top_l_val,
  rel_l_m2b   = m2b_hat  - riv_l_m2b,
  rel_top_m2b = m2b_hat  - top_l_m2b,
  rel_l_op    = op       - riv_l_op,
  rel_d_val   = d_val    - riv_d_val
)]

# Exact AA Eq. (37) in levels with fund + quarter FE (and with fund*stock + quarter FE!):
# switch_out = alpha_d * x_{fkt} + alpha_x * (x_{fkt} - bar_x_{f,-S,t}) + FE
m_aa_val    <- feols(switch_out ~ val_attr + rel_l_val | f + q_idx,     data = inc_dt, cluster = ~f + q_idx)
m_aa_sep    <- feols(switch_out ~ val_attr + riv_l_val | f + q_idx,     data = inc_dt, cluster = ~f + q_idx)
m_aa_top    <- feols(switch_out ~ val_attr + top_l_val | f + q_idx,     data = inc_dt, cluster = ~f + q_idx)
m_aa_fk     <- feols(switch_out ~ val_attr + riv_l_val | fk_id + q_idx, data = inc_dt, cluster = ~f + q_idx)
m_aa_top_fk <- feols(switch_out ~ val_attr + top_l_val | fk_id + q_idx, data = inc_dt, cluster = ~f + q_idx)
m_aa_all    <- feols(switch_out ~ m2b_hat + op + rel_l_m2b + rel_l_op | fk_id + q_idx, data = inc_dt, cluster = ~f + q_idx)
m_aa_top_lq <- feols(switch_out ~ d_val + top_d_val | f + lq_id,        data = inc_dt, cluster = ~f + q_idx)

cat(sprintf("Incumbent transitions N = %d (%d funds, %d quarters), mean quarterly exit rate = %.2f%%\n",
            nrow(inc_dt), uniqueN(inc_dt$f), uniqueN(inc_dt$q_idx), 100 * mean(inc_dt$switch_out)))
cat("Exact AA Eq. (37) Levels Specification (switch_out on Own vs Rival Attractiveness):\n")
cat(sprintf("  All rivals (f + q FE):          own = %+.4f (SE %.4f), rival = %+.4f (SE %.4f), excess alpha_d = %+.4f (SE %.4f)\n",
            coef(m_aa_sep)[["val_attr"]], se(m_aa_sep)[["val_attr"]],
            coef(m_aa_sep)[["riv_l_val"]], se(m_aa_sep)[["riv_l_val"]],
            coef(m_aa_val)[["val_attr"]], se(m_aa_val)[["val_attr"]]))
cat(sprintf("  Top-10%% rivals (f + q FE):      own = %+.4f (SE %.4f), rival = %+.4f (SE %.4f)\n",
            coef(m_aa_top)[["val_attr"]], se(m_aa_top)[["val_attr"]],
            coef(m_aa_top)[["top_l_val"]], se(m_aa_top)[["top_l_val"]]))
cat(sprintf("  All rivals (f*k + q FE):        own = %+.4f (SE %.4f), rival = %+.4f (SE %.4f)\n",
            coef(m_aa_fk)[["val_attr"]], se(m_aa_fk)[["val_attr"]],
            coef(m_aa_fk)[["riv_l_val"]], se(m_aa_fk)[["riv_l_val"]]))
cat(sprintf("  Top-10%% rivals (f*k + q FE):    own = %+.4f (SE %.4f), rival = %+.4f (SE %.4f)\n",
            coef(m_aa_top_fk)[["val_attr"]], se(m_aa_top_fk)[["val_attr"]],
            coef(m_aa_top_fk)[["top_l_val"]], se(m_aa_top_fk)[["top_l_val"]]))
cat("AA Eq. (37) Attribute Excess Incumbent Weights alpha_d (f*k + q FE):\n")
for (v in c("m2b_hat", "op")) {
  vr <- paste0("rel_l_", sub("_hat$", "", v))
  cat(sprintf("  %-8s: excess alpha_d = %+.4f (SE %.4f) | relative slope alpha_x = %+.4f (SE %.4f)\n",
              v, coef(m_aa_all)[[v]], se(m_aa_all)[[v]], coef(m_aa_all)[[vr]], se(m_aa_all)[[vr]]))
}

cat("\n======================================================================\n")
cat("TEST A2: Directional Leave-One-Out Diversion Asymmetry (2x2 Mandate Matrix)\n")
cat("======================================================================\n")

# Use cash-merger causal panel: classify target j and candidate/continuing k into
# In-Mandate Core (M = 1: held by >= 3 leave-one-out Lipper peer funds in prior 3 years)
# vs Peripheral/Atypical (M = 0: held by 0..2 Lipper peer funds in prior 3 years).
con <- db_connect_iia_ro("iia.duckdb")

fea_ev <- dbGetQuery(con, sprintf("
  SELECT a.eid, a.f, e.j, CAST(a.r0 AS DATE) AS r0, CAST(a.r1 AS DATE) AS r1,
         a.eqv0, a.nh0, a.wj, fa.lipper
  FROM fea a
  JOIN ev e ON e.eid = a.eid
  JOIN read_parquet('%s') fa ON fa.f = a.f
  WHERE a.eqv0 > 0 AND a.nh0 BETWEEN 20 AND 200
    AND month(CAST(a.r0 AS DATE)) IN (3, 6, 9, 12)
    AND CAST(a.r0 AS DATE) >= '2006-03-31' AND CAST(a.r0 AS DATE) <= '2023-12-31'
    AND fa.lipper IS NOT NULL
", p_iia("fattr.parquet")))
setDT(fea_ev)
fea_ev[, `:=`(r0 = as.IDate(r0), r1 = as.IDate(r1))]

# Compute pre-announcement Lipper peer holder counts at (lipper, r0, k) strictly <= r0
con_m <- db_connect_mem()
dbExecute(con_m, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
duckdb_register(con_m, "fea_r", fea_ev)

dbExecute(con_m, sprintf("
  CREATE TABLE h_q AS
  SELECT h.f, CAST(h.r AS DATE) AS r, h.k, fa.lipper
  FROM iia.h h
  JOIN iia.qfr q ON q.f = h.f AND q.r = h.r
  JOIN iia.fr fr ON fr.f = h.f AND fr.r = h.r
  JOIN read_parquet('%s') fa ON fa.f = h.f
  WHERE h.mv > 0 AND fr.nh BETWEEN 20 AND 200
    AND CAST(h.r AS DATE) >= '2003-01-01' AND CAST(h.r AS DATE) <= '2023-12-31'
    AND fa.lipper IS NOT NULL
", p_iia("fattr.parquet")))

dbExecute(con_m, "CREATE TABLE lr0 AS SELECT DISTINCT lipper, r0 FROM fea_r")
dbExecute(con_m, "
  CREATE TABLE lip_cnt AS
  SELECT lr.lipper, lr.r0, h.k, count(DISTINCT h.f) AS n_peers_raw
  FROM lr0 lr
  JOIN h_q h ON h.lipper = lr.lipper AND h.r <= lr.r0 AND h.r >= lr.r0 - INTERVAL '1095 days'
  GROUP BY 1, 2, 3
")
# Also check whether fund f itself held k in [r0 - 1095d, r0] for exact leave-one-out peer count!
dbExecute(con_m, "
  CREATE TABLE f_own3y AS
  SELECT DISTINCT fr.f, fr.r0, h.k, 1 AS own_3y
  FROM (SELECT DISTINCT f, r0 FROM fea_r) fr
  JOIN h_q h ON h.f = fr.f AND h.r <= fr.r0 AND h.r >= fr.r0 - INTERVAL '1095 days'
")

# Universe size of listed common stocks at each r0 (from demand_stock_q.parquet)
sq_univ <- unique(sq[, .(k, r0 = qtr)])
duckdb_register(con_m, "univ_r", sq_univ)

# Classify target j as Core Mandate (M_j = 1 if leave-one-out peer count >= 3) vs Peripheral (M_j = 0)
tgt_class <- setDT(dbGetQuery(con_m, "
  SELECT a.eid, a.f, a.j, a.r0, a.r1, a.wj, a.nh0, a.eqv0, a.lipper,
         coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) AS loo_peers_j
  FROM fea_r a
  LEFT JOIN lip_cnt lc ON lc.lipper = a.lipper AND lc.r0 = a.r0 AND lc.k = a.j
  LEFT JOIN f_own3y fo ON fo.f = a.f AND fo.r0 = a.r0 AND fo.k = a.j
"))
tgt_class[, M_j := as.integer(loo_peers_j >= 3L)]

# Count unheld candidate pool sizes N_cand(M_k = 1) and N_cand(M_k = 0) for each (f, r0) WITHOUT expanding 500M rows!
dbExecute(con_m, "
  CREATE TABLE h_r0 AS
  SELECT DISTINCT fr.f, fr.r0, h.k
  FROM (SELECT DISTINCT f, r0 FROM fea_r) fr
  JOIN iia.h h ON h.f = fr.f AND CAST(h.r AS DATE) = fr.r0 AND h.mv > 0
")

cand_pool <- setDT(dbGetQuery(con_m, "
  WITH fr_l AS (SELECT DISTINCT f, r0, lipper FROM fea_r),
  u_tot AS (SELECT r0, count(*) AS n_univ FROM univ_r GROUP BY 1),
  lip_m1 AS (
    SELECT lc.lipper, lc.r0, count(*) AS n_raw_m1
    FROM lip_cnt lc JOIN univ_r u ON u.r0 = lc.r0 AND u.k = lc.k
    WHERE lc.n_peers_raw >= 3 GROUP BY 1, 2
  ),
  f_drop_bdy AS (
    SELECT fl.f, fl.r0, count(*) AS n_bdy
    FROM fr_l fl
    JOIN f_own3y fo ON fo.f = fl.f AND fo.r0 = fl.r0
    JOIN univ_r u   ON u.r0 = fl.r0 AND u.k = fo.k
    JOIN lip_cnt lc ON lc.lipper = fl.lipper AND lc.r0 = fl.r0 AND lc.k = fo.k
    LEFT JOIN h_r0 h0 ON h0.f = fl.f AND h0.r0 = fl.r0 AND h0.k = fo.k
    WHERE lc.n_peers_raw = 3 AND h0.k IS NULL
    GROUP BY 1, 2
  ),
  f_held_u AS (
    SELECT fl.f, fl.r0,
           count(*) AS n_held_u,
           sum(CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) >= 3 THEN 1 ELSE 0 END) AS n_held_m1
    FROM fr_l fl
    JOIN h_r0 h0 ON h0.f = fl.f AND h0.r0 = fl.r0
    JOIN univ_r u ON u.r0 = fl.r0 AND u.k = h0.k
    LEFT JOIN lip_cnt lc ON lc.lipper = fl.lipper AND lc.r0 = fl.r0 AND lc.k = h0.k
    LEFT JOIN f_own3y fo ON fo.f = fl.f AND fo.r0 = fl.r0 AND fo.k = h0.k
    GROUP BY 1, 2
  )
  SELECT fl.f, fl.r0,
         coalesce(lm.n_raw_m1, 0) - coalesce(fb.n_bdy, 0) - coalesce(fh.n_held_m1, 0) AS n_cand_1,
         (ut.n_univ - coalesce(fh.n_held_u, 0)) - (coalesce(lm.n_raw_m1, 0) - coalesce(fb.n_bdy, 0) - coalesce(fh.n_held_m1, 0)) AS n_cand_0
  FROM fr_l fl
  JOIN u_tot ut ON ut.r0 = fl.r0
  LEFT JOIN lip_m1 lm     ON lm.lipper = fl.lipper AND lm.r0 = fl.r0
  LEFT JOIN f_drop_bdy fb ON fb.f = fl.f AND fb.r0 = fl.r0
  LEFT JOIN f_held_u fh   ON fh.f = fl.f AND fh.r0 = fl.r0
"))

# Load realized new entries (ash0 == 0 & ash1 > 0) and continuing holdings (ash0 > 0 & ash1 > 0) from pos.parquet
pos <- setDT(read_parquet(p_iia("pos.parquet"), col_select = c("eid", "f", "k", "ash0", "ash1", "p0", "eqv0")))
pos_sub <- pos[eid %in% unique(tgt_class$eid)]
rm(pos); gc()

duckdb_register(con_m, "pos_r", pos_sub)
ent_agg <- setDT(dbGetQuery(con_m, "
  WITH pe AS (
    SELECT p.eid, p.f, p.k, (p.ash1 * p.p0) / p.eqv0 AS dol_sh,
           a.r0, a.lipper, a.j,
           CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) >= 3 THEN 1 ELSE 0 END AS M_k
    FROM pos_r p
    JOIN fea_r a ON a.eid = p.eid AND a.f = p.f
    JOIN univ_r u ON u.r0 = a.r0 AND u.k = p.k
    LEFT JOIN lip_cnt lc ON lc.lipper = a.lipper AND lc.r0 = a.r0 AND lc.k = p.k
    LEFT JOIN f_own3y fo ON fo.f = a.f AND fo.r0 = a.r0 AND fo.k = p.k
    WHERE p.ash0 = 0 AND p.ash1 > 0 AND p.p0 > 0 AND p.eqv0 > 0 AND p.k <> a.j
  )
  SELECT eid, f,
         sum(CASE WHEN M_k = 1 THEN 1 ELSE 0 END) AS ent_cnt_1,
         sum(CASE WHEN M_k = 0 THEN 1 ELSE 0 END) AS ent_cnt_0,
         sum(CASE WHEN M_k = 1 THEN dol_sh ELSE 0.0 END) AS ent_dol_1,
         sum(CASE WHEN M_k = 0 THEN dol_sh ELSE 0.0 END) AS ent_dol_0
  FROM pe GROUP BY 1, 2
"))

# Also compute intensive-margin continuing share growth dlq = log(ash1/ash0) by M_k on holders!
cont_dt <- setDT(dbGetQuery(con_m, "
  SELECT p.eid, p.f, p.k, ln(p.ash1 / p.ash0) AS dlq,
         a.wj, a.r0, a.lipper,
         CASE WHEN coalesce(lc.n_peers_raw, 0) - coalesce(fo.own_3y, 0) >= 3 THEN 1 ELSE 0 END AS M_k
  FROM pos_r p
  JOIN fea_r a ON a.eid = p.eid AND a.f = p.f
  LEFT JOIN lip_cnt lc ON lc.lipper = a.lipper AND lc.r0 = a.r0 AND lc.k = p.k
  LEFT JOIN f_own3y fo ON fo.f = a.f AND fo.r0 = a.r0 AND fo.k = p.k
  WHERE a.wj > 0 AND p.ash0 > 0 AND p.ash1 > 0 AND p.k <> a.j
"))

div_pan <- merge(tgt_class, cand_pool, by = c("f", "r0"))
div_pan <- merge(div_pan, ent_agg, by = c("eid", "f"), all.x = TRUE)
for (cl in c("ent_cnt_1", "ent_cnt_0", "ent_dol_1", "ent_dol_0")) {
  div_pan[is.na(get(cl)), (cl) := 0]
}
div_pan <- div_pan[n_cand_1 >= 50L & n_cand_0 >= 50L]
div_pan[, `:=`(
  is_holder = as.integer(wj > 0),
  wj_pct    = 100 * wj,
  haz_1_bp  = 1e4 * ent_cnt_1 / n_cand_1,  # entry probability in basis points per Core candidate!
  haz_0_bp  = 1e4 * ent_cnt_0 / n_cand_0,  # entry probability in basis points per Peripheral candidate!
  el_id     = .GRP
), by = .(eid, lipper)]

# Note: For non-holders (wj == 0), M_j is a deal-by-Lipper property (was target j in that Lipper class's core mandate?)!
# Look how clean that is: within (eid, lipper), target j is FIXED, and we compare holders of j vs non-holders in the SAME Lipper class on the SAME deal!
# Wait: for a holder, loo_peers_j subtracts own_3y = 1, whereas for non-holder own_3y may be 0 or 1; to ensure treatment & control share a deal-Lipper group cleanly, classify target M_j_grp at (eid, lipper) using peer holders excluding focal holders, OR compare holder indicator interacted with holder's M_j! Let's use (eid, lipper) pre-deal non-event peer count >= 3 so M_j_lip is predetermined at the (eid, lipper) level!
lip_tgt_m <- div_pan[wj > 0, .(M_j_lip = as.integer(median(loo_peers_j) >= 3)), by = .(eid, lipper)]
div_pan <- merge(div_pan, lip_tgt_m, by = c("eid", "lipper"))

# Estimate 2x2 causal extensive-margin diversion (holder vs same-Lipper non-holder on same deal!)
m_haz_1_core <- feols(haz_1_bp ~ is_holder | el_id, data = div_pan[M_j_lip == 1L], cluster = ~eid + f)
m_haz_0_core <- feols(haz_0_bp ~ is_holder | el_id, data = div_pan[M_j_lip == 1L], cluster = ~eid + f)
m_haz_1_peri <- feols(haz_1_bp ~ is_holder | el_id, data = div_pan[M_j_lip == 0L], cluster = ~eid + f)
m_haz_0_peri <- feols(haz_0_bp ~ is_holder | el_id, data = div_pan[M_j_lip == 0L], cluster = ~eid + f)

m_dol_1_core <- feols(I(100 * ent_dol_1) ~ wj_pct | el_id, data = div_pan[M_j_lip == 1L], cluster = ~eid + f)
m_dol_0_core <- feols(I(100 * ent_dol_0) ~ wj_pct | el_id, data = div_pan[M_j_lip == 1L], cluster = ~eid + f)
m_dol_1_peri <- feols(I(100 * ent_dol_1) ~ wj_pct | el_id, data = div_pan[M_j_lip == 0L], cluster = ~eid + f)
m_dol_0_peri <- feols(I(100 * ent_dol_0) ~ wj_pct | el_id, data = div_pan[M_j_lip == 0L], cluster = ~eid + f)

# Formal difference-in-asymmetry test: D_{0->1} - D_{1->0} in per-candidate entry hazard!
div_pan[, haz_diff_1m0 := haz_1_bp - haz_0_bp]
m_asym_peri <- feols(haz_diff_1m0 ~ is_holder | el_id, data = div_pan[M_j_lip == 0L], cluster = ~eid + f)

# Intensive-margin check on continuing holdings (holders wj > 0): does wj * M_k tilt toward M_j?!
cont_dt <- merge(cont_dt, tgt_class[, .(eid, f, M_j)], by = c("eid", "f"))
cont_dt[, `:=`(fe_id = .GRP), by = .(eid, f)]
cont_dt[, `:=`(ek_id = .GRP), by = .(eid, k)]
cont_dt[, wj_pct := 100 * wj]
m_int_core <- feols(dlq ~ I(wj_pct * M_k) | fe_id + ek_id, data = cont_dt[M_j == 1L], cluster = ~eid + f)
m_int_peri <- feols(dlq ~ I(wj_pct * M_k) | fe_id + ek_id, data = cont_dt[M_j == 0L], cluster = ~eid + f)

cat(sprintf("2x2 Causal Diversion Sample: %d fund-deals (%d core-mandate deals, %d peripheral-target deals)\n",
            nrow(div_pan), sum(div_pan$M_j_lip == 1L), sum(div_pan$M_j_lip == 0L)))
cat("Per-Candidate Extensive Entry Hazard (bp per unheld stock, Holder vs Same-Lipper Non-Holder | deal*Lipper FE):\n")
cat(sprintf("  Core Target Deleted (M_j = 1):       D_{1 -> 1} = %+.3f bp (SE %.3f) | D_{1 -> 0} = %+.3f bp (SE %.3f)\n",
            coef(m_haz_1_core)[["is_holder"]], se(m_haz_1_core)[["is_holder"]],
            coef(m_haz_0_core)[["is_holder"]], se(m_haz_0_core)[["is_holder"]]))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): D_{0 -> 1} = %+.3f bp (SE %.3f) | D_{0 -> 0} = %+.3f bp (SE %.3f)\n",
            coef(m_haz_1_peri)[["is_holder"]], se(m_haz_1_peri)[["is_holder"]],
            coef(m_haz_0_peri)[["is_holder"]], se(m_haz_0_peri)[["is_holder"]]))
cat("Extensive Dollar Diversion (cents per $1 of target w_j | deal*Lipper FE):\n")
cat(sprintf("  Core Target (M_j = 1):       to Core (1->1) = %+.3f (SE %.3f) | to Peripheral (1->0) = %+.3f (SE %.3f)\n",
            coef(m_dol_1_core)[["wj_pct"]], se(m_dol_1_core)[["wj_pct"]],
            coef(m_dol_0_core)[["wj_pct"]], se(m_dol_0_core)[["wj_pct"]]))
cat(sprintf("  Peripheral Target (M_j = 0): to Core (0->1) = %+.3f (SE %.3f) | to Peripheral (0->0) = %+.3f (SE %.3f)\n",
            coef(m_dol_1_peri)[["wj_pct"]], se(m_dol_1_peri)[["wj_pct"]],
            coef(m_dol_0_peri)[["wj_pct"]], se(m_dol_0_peri)[["wj_pct"]]))
cat("Intensive-Margin Continuing Holdings Tilt on w_j(%) * M_k (with fund*deal + stock*deal FE):\n")
cat(sprintf("  Core Target (M_j = 1):       slope = %+.5f (SE %.5f)\n",
            coef(m_int_core)[[1]], se(m_int_core)[[1]]))
cat(sprintf("  Peripheral Target (M_j = 0): slope = %+.5f (SE %.5f)\n",
            coef(m_int_peri)[[1]], se(m_int_peri)[[1]]))

cat("\n======================================================================\n")
cat("TEST A3: Zero-Stake Refill Discontinuity (lim_{w_j -> 0+} E[Refill])\n")
cat("======================================================================\n")

# Query exact pre and post holding counts nh0, nh1 from fea + fr in iia.duckdb
cnt_dt <- setDT(dbGetQuery(con, sprintf("
  SELECT a.eid, a.f, a.wj, a.nh0, fr1.nh AS nh1, fa.lipper
  FROM fea a
  JOIN fr fr1 ON fr1.f = a.f AND fr1.r = a.r1
  JOIN read_parquet('%s') fa ON fa.f = a.f
  WHERE a.eqv0 > 0 AND a.nh0 BETWEEN 20 AND 200 AND fa.lipper IS NOT NULL
", p_iia("fattr.parquet"))))
f2 <- setDT(read_parquet(p_iia("flows2.parquet")))[, .(eid, f, flow2)]
cnt_dt <- merge(cnt_dt, f2, by = c("eid", "f"))
cnt_dt <- cnt_dt[!is.na(flow2)]

# Excess surviving count change: (nh1 - (nh0 - 1{wj > 0}))!
# For non-holders (wj == 0), surviving pre-count is nh0; for holders (wj > 0), j disappears so surviving pre-count is nh0 - 1!
# Refill = 1 means holder replaces 100% of the lost stock relative to same-Lipper non-holders on the same deal;
# Refill = 0 means KKT short-sale corner / no replacement!
cnt_dt[, `:=`(
  surv_chg  = nh1 - (nh0 - as.integer(wj > 0)),
  is_holder = as.integer(wj > 0),
  wj_pct    = 100 * wj,
  el_id     = .GRP
), by = .(eid, lipper)]

# Create fine micro-stake bins of w_j (% of TNA):
# Control: wj == 0
# Bin 1: (0, 0.05%]  (<= 5 basis points!)
# Bin 2: (0.05%, 0.15%]
# Bin 3: (0.15%, 0.50%]
# Bin 4: (0.50%, 1.50%]
# Bin 5: > 1.50%
cnt_dt[, wj_bin := fcase(
  wj == 0,              "0_nonholder",
  wj_pct <= 0.05,       "1_micro_le5bp",
  wj_pct <= 0.15,       "2_tiny_5to15bp",
  wj_pct <= 0.50,       "3_small_15to50bp",
  wj_pct <= 1.50,       "4_med_50to150bp",
  default =             "5_large_gt150bp"
)]

m_bins <- feols(surv_chg ~ i(wj_bin, ref = "0_nonholder") + flow2 + nh0 | el_id,
                data = cnt_dt, cluster = ~eid + f)

# Local linear RD-at-zero-stake estimate on wj <= 0.25% (holders <= 25 bp vs non-holders):
m_rd25 <- feols(surv_chg ~ is_holder + wj_pct + flow2 + nh0 | el_id,
                data = cnt_dt[wj_pct <= 0.25], cluster = ~eid + f)
m_rd10 <- feols(surv_chg ~ is_holder + wj_pct + flow2 + nh0 | el_id,
                data = cnt_dt[wj_pct <= 0.10], cluster = ~eid + f)

cat(sprintf("Count-refill sample N = %d fund-deals (%d holders, %d micro-holders <= 5bp)\n",
            nrow(cnt_dt), sum(cnt_dt$is_holder), sum(cnt_dt$wj_bin == "1_micro_le5bp")))
print(coeftable(m_bins)[1:5, ])
cat(sprintf("Local linear zero-stake limit lim_{w_j -> 0+} E[Refill]:\n"))
cat(sprintf("  Bandwidth w_j <= 25 bp: jump at 0+ = %+.3f slots (SE %.3f), slope on w_j(%%) = %+.3f (SE %.3f)\n",
            coef(m_rd25)[["is_holder"]], se(m_rd25)[["is_holder"]],
            coef(m_rd25)[["wj_pct"]], se(m_rd25)[["wj_pct"]]))
cat(sprintf("  Bandwidth w_j <= 10 bp: jump at 0+ = %+.3f slots (SE %.3f), slope on w_j(%%) = %+.3f (SE %.3f)\n",
            coef(m_rd10)[["is_holder"]], se(m_rd10)[["is_holder"]],
            coef(m_rd10)[["wj_pct"]], se(m_rd10)[["wj_pct"]]))

dbDisconnect(con_m, shutdown = TRUE)
dbDisconnect(con, shutdown = TRUE)

res_A <- list(
  n_inc = nrow(inc_dt),
  n_inc_funds = uniqueN(inc_dt$f),
  exit_rate = mean(inc_dt$switch_out),
  aa_sep = coeftable(m_aa_sep),
  aa_val = coeftable(m_aa_val),
  aa_top = coeftable(m_aa_top),
  aa_top_lq = coeftable(m_aa_top_lq),
  aa_all = coeftable(m_aa_all),
  div_n = nrow(div_pan),
  div_haz = data.table(
    cell = c("Core->Core (1->1)", "Core->Peri (1->0)", "Peri->Core (0->1)", "Peri->Peri (0->0)"),
    haz_bp = c(coef(m_haz_1_core)[1], coef(m_haz_0_core)[1], coef(m_haz_1_peri)[1], coef(m_haz_0_peri)[1]),
    haz_se = c(se(m_haz_1_core)[1],   se(m_haz_0_core)[1],   se(m_haz_1_peri)[1],   se(m_haz_0_peri)[1]),
    dol_c  = c(coef(m_dol_1_core)[1], coef(m_dol_0_core)[1], coef(m_dol_1_peri)[1], coef(m_dol_0_peri)[1]),
    dol_se = c(se(m_dol_1_core)[1],   se(m_dol_0_core)[1],   se(m_dol_1_peri)[1],   se(m_dol_0_peri)[1])
  ),
  asym_peri = coeftable(m_asym_peri),
  int_core = coeftable(m_int_core),
  int_peri = coeftable(m_int_peri),
  refill_bins = coeftable(m_bins),
  rd25 = coeftable(m_rd25),
  rd10 = coeftable(m_rd10)
)
saveRDS(res_A, p_aad("res_approach_A.rds"))
fwrite(res_A$div_haz, p_out("approachA_diversion_2x2.csv"))
cat(sprintf("\nApproach A finished in %.1fs. Saved to %s\n", proc.time()[3] - t0_script, p_aad("res_approach_A.rds")))
