# ==============================================================================
# Attentive Asset Demand - Script 01d (Section 4.2 Attention Cutoff Bands)
# File: code/01d_attention_cutoff_bands.R
# Purpose: Locate the exact rival-attractiveness percentile where incumbent
#          exits stop responding (cumulative top-q% cutoffs + joint disjoint
#          band horse race reported in Table 2 Column 5 and Section 4.2).
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(arrow); library(data.table); library(fixest)})
setFixest_nthreads(N_THREADS)

sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))
fq <- setDT(read_parquet(p_iia("kslot_fq.parquet")))
zk <- setDT(read_parquet(p_iia("kslot_z_ky.parquet")))
zk[, iv_lme_ky := log(pmax(z_tot, 1e-6))]
q_map <- unique(fq[, .(qtr = as.IDate(qtr), q_idx)])[order(q_idx)]
sq[, qtr := as.IDate(qtr)]
sq <- merge(sq, q_map, by = "qtr", all.x = FALSE)
sq <- merge(sq, unique(zk[, .(k, q_idx, iv_lme_ky)]), by = c("k", "q_idx"), all.x = TRUE)
sq <- sq[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]

fs_stk <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = sq)
sq[, lme_hat := fitted(fs_stk)]
sq[, m2b_hat := lme_hat - lbe]

s2 <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))[is_train == 1L & excl_event == 0L]
s2[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_iv <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2, cluster = ~f)
cf_s2 <- coef(m_s2_iv)
sq[, val_attr := -(1.0 - cf_s2[["fit_lme"]]) * m2b_hat + (cf_s2[["fit_lme"]] + cf_s2[["lbe"]]) * lbe +
                 cf_s2[["op"]] * op + cf_s2[["inv"]] * inv + cf_s2[["dbe"]] * dbe + cf_s2[["beta"]] * beta]

setkey(sq, k, q_idx)
sq[, q_prev := shift(q_idx, 1L), by = k]
sq[, `:=`(d_m2b = fifelse(q_idx - q_prev == 1L, m2b_hat - shift(m2b_hat, 1L), NA_real_),
          d_op  = fifelse(q_idx - q_prev == 1L, op - shift(op, 1L), NA_real_),
          d_inv = fifelse(q_idx - q_prev == 1L, inv - shift(inv, 1L), NA_real_),
          d_beta = fifelse(q_idx - q_prev == 1L, beta - shift(beta, 1L), NA_real_)), by = k]
sq_chg <- sq[!is.na(d_m2b) & !is.na(d_op) & !is.na(d_inv) & !is.na(d_beta)]

s1 <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1 <- merge(s1, sq_chg[, .(k, q_idx, val_attr)], by = c("k", "q_idx"), all.x = FALSE)

riv <- s1[D_l1 == 0L, {
  qs <- quantile(val_attr, probs = c(0.50, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95), na.rm = TRUE)
  wm <- function(idx) if (any(idx)) weighted.mean(val_attr[idx], ipw[idx], na.rm = TRUE) else NA_real_
  .(
    top05 = wm(val_attr >= qs["95%"]),
    top10 = wm(val_attr >= qs["90%"]),
    top15 = wm(val_attr >= qs["85%"]),
    top20 = wm(val_attr >= qs["80%"]),
    top25 = wm(val_attr >= qs["75%"]),
    top30 = wm(val_attr >= qs["70%"]),
    top50 = wm(val_attr >= qs["50%"]),
    all100 = weighted.mean(val_attr, ipw, na.rm = TRUE),
    b_90_100 = wm(val_attr >= qs["90%"]),
    b_80_90  = wm(val_attr >= qs["80%"] & val_attr < qs["90%"]),
    b_70_80  = wm(val_attr >= qs["70%"] & val_attr < qs["80%"]),
    b_50_70  = wm(val_attr >= qs["50%"] & val_attr < qs["70%"]),
    b_00_50  = wm(val_attr <  qs["50%"]),
    n_riv = .N
  )
}, by = .(f, q_idx)]

inc_dt <- merge(s1[D_l1 == 1L], riv[n_riv >= 10L], by = c("f", "q_idx"))
inc_dt[, switch_out := 1L - D]
inc_dt[, fk_id := .GRP, by = .(f, k)]

cum_res <- rbindlist(lapply(c("top05", "top10", "top15", "top20", "top25", "top30", "top50", "all100"), function(v) {
  m1 <- feols(as.formula(paste0("switch_out ~ val_attr + ", v, " | f + q_idx")), inc_dt, cluster = ~f + q_idx)
  m2 <- feols(as.formula(paste0("switch_out ~ val_attr + ", v, " | fk_id + q_idx")), inc_dt, cluster = ~f + q_idx)
  data.table(cutoff = v, est_ft = coef(m1)[[v]], se_ft = se(m1)[[v]], est_fkt = coef(m2)[[v]], se_fkt = se(m2)[[v]])
}))

mj1 <- feols(switch_out ~ val_attr + b_90_100 + b_80_90 + b_70_80 + b_50_70 + b_00_50 | f + q_idx, inc_dt, cluster = ~f + q_idx)
mj2 <- feols(switch_out ~ val_attr + b_90_100 + b_80_90 + b_70_80 + b_50_70 + b_00_50 | fk_id + q_idx, inc_dt, cluster = ~f + q_idx)

saveRDS(list(cum_res = cum_res, joint_ft = coeftable(mj1), joint_fkt = coeftable(mj2)),
        p_aad("res_01d_attention_cutoff.rds"))
cat("Saved res_01d_attention_cutoff.rds\n")
