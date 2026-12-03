# ==============================================================================
# Attentive Asset Demand - Script 23 (M8: Stage-2 Selection Correction & IV Check)
# File: code/23_m8_stage2_selection_and_iv.R
# Purpose:
#   Address M8:
#   1. Implement a Stage-2 control-function selection correction (Heckman IMR
#      and polynomial in predicted Stage-1 inclusion probability P_hat) using
#      IBES analyst coverage asinh(numest) as the excluded Stage-1 visibility
#      shifter on the active mutual fund Lipper-universe panel.
#   2. Check robustness of Stage-2 b0 to instrument choice (vBDO 2025 critique):
#      baseline KY19 IV, lagged 4-quarter KY19 IV, and OLS.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(fixest)
})
setFixest_nthreads(N_THREADS)
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("M8: STAGE-2 SELECTION CORRECTION (EXCLUDED IBES SHIFTER) & IV CHECKS\n")
cat("======================================================================\n")

u_full <- setDT(read_parquet(p_iia("kslot_full_u_eval.parquet")))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
sq_ib  <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))[!is.na(q_idx), .(k, q_idx, numest)]

u_full <- merge(u_full, s2_all[, .(f, q_idx, k, w_tot, w0)], by = c("f", "q_idx", "k"), all.x = TRUE)
u_full[is.na(w_tot), w_tot := 0.0]
fq_w0 <- unique(s2_all[, .(f, q_idx, w0_fq = w0)])
u_full <- merge(u_full, fq_w0, by = c("f", "q_idx"))
u_full <- merge(u_full, sq_ib, by = c("k", "q_idx"), all.x = TRUE)
u_full[is.na(numest), numest := 0.0]
u_full <- u_full[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
u_full[, `:=`(
  rel_w = w_tot / pmax(w0_fq, 1e-4),
  cov_v = asinh(numest),
  fq_id = .GRP
), by = .(f, q_idx)]

# First-stage control function for endogenous lme
fs_u <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_full, notes = FALSE)
u_full[, cf_v := resid(fs_u)]

# Stage-1 inclusion probit/logit with EXCLUDED IBES analyst coverage shifter cov_v
# (cov_v shifts Stage-1 visibility/inclusion strongly, t > 15, while excluded from Stage-2 conditional weights)
m_s1_probit <- feglm(D ~ lme + lbe + op + inv + dbe + beta + cf_v + cov_v | fq_id,
                     data = u_full, family = binomial(link = "probit"), cluster = ~f, notes = FALSE, warn = FALSE)
cat(sprintf("[%.1fs] Stage-1 Probit excluded shifter cov_v = %+.4f (SE %.4f, t = %+.2f)\n",
            proc.time()[["elapsed"]] - t0, coef(m_s1_probit)[["cov_v"]], se(m_s1_probit)[["cov_v"]],
            tstat(m_s1_probit)[["cov_v"]]))

# Predict Stage-1 linear index z_hat and inverse Mills ratio lambda = dnorm(z_hat)/pnorm(z_hat) on held positions
u_full[, p_hat := pmin(pmax(predict(m_s1_probit, newdata = u_full, type = "response"), 1e-6), 1 - 1e-6)]
u_full[, z_hat := qnorm(p_hat)]
u_full[, imr   := dnorm(z_hat) / p_hat]
u_full[, p_hat2 := p_hat^2]

held <- u_full[D == 1L & rel_w > 0]

# Compare Stage-2 b0 across:
# (1) Baseline IV-PPML (no selection correction)
# (2) IV-PPML + Heckman IMR (excluded IBES shifter)
# (3) IV-PPML + Quadratic Control Function (p_hat + p_hat^2)
# (4) Baseline Linear 2SLS (no selection correction)
# (5) Linear 2SLS + Heckman IMR
# (6) Linear 2SLS + Quadratic Control Function
# (7) Naive OLS (no IV, no selection) for vBDO comparison
m1 <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id, data = held, cluster = ~f, notes = FALSE)
m2 <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v + imr | fq_id, data = held, cluster = ~f, notes = FALSE)
m3 <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v + p_hat + p_hat2 | fq_id, data = held, cluster = ~f, notes = FALSE)
m4 <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id, data = held, cluster = ~f, notes = FALSE)
m5 <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v + imr | fq_id, data = held, cluster = ~f, notes = FALSE)
m6 <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v + p_hat + p_hat2 | fq_id, data = held, cluster = ~f, notes = FALSE)
m7 <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta | fq_id, data = held, cluster = ~f, notes = FALSE)

# Also check lagged-IV robustness on full s2_all training panel (2003-2016)
s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
setorder(s2_tr, f, k, q_idx)
# Stock-level 4-quarter lagged IV
iv_k <- unique(s2_all[, .(k, q_idx, iv_k = iv_lme_ky)])[, .(iv_k = mean(iv_k, na.rm = TRUE)), by = .(k, q_idx)]
iv_k[, q_lead4 := q_idx + 4L]
s2_tr <- merge(s2_tr, iv_k[, .(k, q_idx = q_lead4, iv_lag4 = iv_k)], by = c("k", "q_idx"), all.x = TRUE)
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
m_lag4 <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lag4, data = s2_tr[!is.na(iv_lag4)], cluster = ~f, notes = FALSE)

res_m8 <- data.table(
  spec = c("S2_IV_PPML_Base", "S2_IV_PPML_Heckman_IMR", "S2_IV_PPML_PolyCF",
           "S2_2SLS_Base", "S2_2SLS_Heckman_IMR", "S2_2SLS_PolyCF",
           "S2_OLS_NoIV", "S2_2SLS_Lag4_IV"),
  b0 = c(coef(m1)[["lme"]], coef(m2)[["lme"]], coef(m3)[["lme"]],
         coef(m4)[["lme"]], coef(m5)[["lme"]], coef(m6)[["lme"]],
         coef(m7)[["lme"]], coef(m_lag4)[["fit_lme"]]),
  se = c(se(m1)[["lme"]], se(m2)[["lme"]], se(m3)[["lme"]],
         se(m4)[["lme"]], se(m5)[["lme"]], se(m6)[["lme"]],
         se(m7)[["lme"]], se(m_lag4)[["fit_lme"]]),
  imr_coef = c(NA, coef(m2)[["imr"]], NA, NA, coef(m5)[["imr"]], NA, NA, NA),
  imr_se   = c(NA, se(m2)[["imr"]],   NA, NA, se(m5)[["imr"]],   NA, NA, NA)
)
res_m8[, elasticity := 1.0 - b0]
print(res_m8)
fwrite(res_m8, p_out("m8_stage2_selection_and_iv.csv"))
cat(sprintf("\n[%.1fs] Saved out/m8_stage2_selection_and_iv.csv\n", proc.time()[["elapsed"]] - t0))
