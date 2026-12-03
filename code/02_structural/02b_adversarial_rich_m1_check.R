# ==============================================================================
# Attentive Asset Demand - Adversarial Check 02b
# Purpose: Compare M4 (AA Hybrid Attentive K-Slot) against M1_Rich (a rich
#          full-consideration two-transition logit containing ALL the exact same
#          covariates D_fk0, style_dist, lme_z, delta_s2, slot_logit, and D_l1
#          interactions, with phi = 1 and mu = 1) on 2003-2016 train and
#          strictly out-of-sample 2017-2023 holdout!
# ==============================================================================

source("code/00_config.R")
suppressMessages({library(arrow); library(data.table); library(fixest)})
setFixest_nthreads(N_THREADS)

res_B <- readRDS(p_aad("res_approach_B.rds"))
s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
s1_tr  <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te  <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))

s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
b_s2  <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr))
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw))

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) dt[, ipw := 1.0]
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky +
                  bf_tr[["lbe"]] * lbe + bf_tr[["op"]] * op + bf_tr[["inv"]] * inv +
                  bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe +
                    b_s2[["op"]] * op + b_s2[["inv"]] * inv +
                    b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
  u_sz    <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(merge(dt, f_style, by = c("f", "q_idx")), u_sz, by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 +
                          (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, FALSE)
te_dt <- prep_panel(s1_te, TRUE)

# Fit M1_Rich: Single-index two-transition logit (phi=1, mu=1) with ALL 10 covariates/interactions!
m1_rich <- glm(
  D ~ slot_logit + delta_s2 + D_l1 + D_fk0 + style_dist + lme_z +
      D_l1:delta_s2 + D_l1:style_dist + D_l1:D_fk0 + D_l1:lme_z,
  data = tr_dt, weights = ipw, family = binomial()
)
cat("M1_Rich (11-param Full-Consideration Two-Transition Logit) coefficients:\n")
print(round(coef(m1_rich), 4))

# Evaluate M1_Rich on 2017-2023 holdout
p_te <- pmin(pmax(predict(m1_rich, newdata = te_dt, type = "response"), 1e-12), 1 - 1e-12)
iE <- which(te_dt$D_l1 == 0L); iR <- which(te_dt$D_l1 == 1L)
ll_E_r   <- -mean(te_dt$D[iE] * log(p_te[iE]) + (1 - te_dt$D[iE]) * log(1 - p_te[iE]))
ll_R_r   <- -mean(te_dt$D[iR] * log(p_te[iR]) + (1 - te_dt$D[iR]) * log(1 - p_te[iR]))
ll_all_r <- -mean(te_dt$D * log(p_te) + (1 - te_dt$D) * log(1 - p_te))
br_r     <- mean((te_dt$D - p_te)^2)

tmp_e <- data.table(f = te_dt$f[iE], q_idx = te_dt$q_idx[iE], D = te_dt$D[iE], pE = p_te[iE])
rk_r <- tmp_e[, {
  if (sum(D) > 0L && .N > 10L) {
    rk <- frank(pE, ties.method = "average") / .N
    .(ent_rk = mean(rk[D == 1L]), top10 = mean(rk[D == 1L] >= 0.90))
  } else .(ent_rk = NA_real_, top10 = NA_real_)
}, by = .(f, q_idx)]

# Evaluate switching cost at sample-mean covariates in M1_Rich vs M4:
mean_dist_R <- mean(tr_dt$style_dist[tr_dt$D_l1 == 1L])
mean_d0_R   <- mean(tr_dt$D_fk0[tr_dt$D_l1 == 1L])
mean_lme_R  <- mean(tr_dt$lme_z[tr_dt$D_l1 == 1L])
cf_r <- coef(m1_rich)
s_eff_m1_rich <- cf_r[["D_l1"]] + cf_r[["D_l1:style_dist"]] * mean_dist_R +
                 cf_r[["D_l1:D_fk0"]] * mean_d0_R + cf_r[["D_l1:lme_z"]] * mean_lme_R

cat(sprintf("\nApples-to-Apples 11-Param Comparison on 2017-2023 Holdout (N = %d):\n", nrow(te_dt)))
cat(sprintf("  M1_Rich (11p Full-Consideration): ll_all = %.5f | ll_E = %.5f | ll_R = %.5f | ent_rk = %.1f%% | top10 = %.1f%% | eff s_cost = %.3f\n",
            ll_all_r, ll_E_r, ll_R_r, 100 * mean(rk_r$ent_rk, na.rm = TRUE), 100 * mean(rk_r$top10, na.rm = TRUE), s_eff_m1_rich))
ev4 <- res_B$oos_tab[4]
cat(sprintf("  M4 (11p AA Hybrid Attentive):     ll_all = %.5f | ll_E = %.5f | ll_R = %.5f | ent_rk = %.1f%% | top10 = %.1f%% | s_cost     = %.3f\n",
            ev4$ll_all, ev4$ll_E, ev4$ll_R, 100 * ev4$ent_rk, 100 * ev4$top10, res_B$fit_m4$par[["s_cost"]]))

saveRDS(list(
  m1_rich_coef = cf_r,
  s_eff_m1_rich = s_eff_m1_rich,
  ll_all_r = ll_all_r, ll_E_r = ll_E_r, ll_R_r = ll_R_r, br_r = br_r,
  ent_rk_r = mean(rk_r$ent_rk, na.rm = TRUE), top10_r = mean(rk_r$top10, na.rm = TRUE)
), p_aad("res_02b_m1_rich.rds"))
