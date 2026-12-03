# ==============================================================================
# Attentive Asset Demand - Script 09: Attention Heterogeneity Validation
# File: code/09_attention_heterogeneity_validation.R
# Purpose:
#   Check 1: Form 13F raw quarterly turnover & portfolio size across all 6 types
#            (verifying that "Other institutions" is the highest-turnover class).
#   Check 2: Within-CRSP active mutual funds split by pre-2017 turnover
#            (Low-turnover vs. High-turnover funds): estimate M1 vs. M4 separately
#            and evaluate out of sample on 2017-2023.
#   Check 3: Section 6 cross-sectional asset-pricing elasticities by investor-type
#            attention (from res_05_counterfactuals.rds + 2015-2017 ownership shares).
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

cat("======================================================================\n")
cat("CHECK 1: FORM 13F RAW QUARTERLY TURNOVER BY INSTITUTIONAL TYPE\n")
cat("======================================================================\n")

ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type), type_name = as.character(type_name))])
type_map <- type_map[, .N, by = .(mgrno, type, type_name)][order(-N), .SD[1], by = mgrno][, .(mgrno, type, type_name)]

con <- db_connect_mem()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "tmap", type_map)

# Pull 2005-2017 consecutive quarterly holdings for active 13F institutions (20 <= nh <= 1000)
h13 <- setDT(dbGetQuery(con, "
  WITH ftype AS (
    SELECT f, MIN(t.type) AS type, MIN(t.type_name) AS type_name
    FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno
    GROUP BY f
  )
  SELECT h.f, ft.type, ft.type_name, CAST(h.r AS DATE) AS r, h.k, fr.nh
  FROM d13.h h
  JOIN d13.fr fr ON fr.f = h.f AND fr.r = h.r
  JOIN ftype ft ON ft.f = h.f
  WHERE h.mv > 0 AND fr.eqv > 0 AND fr.nh BETWEEN 20 AND 1000
    AND CAST(h.r AS DATE) >= DATE '2005-03-31' AND CAST(h.r AS DATE) <= DATE '2017-12-31'
"))
dbDisconnect(con, shutdown = TRUE)
h13[, `:=`(r = as.IDate(r), q_ord = year(r) * 4L + quarter(r))]

# Compute manager-quarter exit rate (share of t-1 holdings exited at t)
setkey(h13, f, q_ord, k)
fq_list <- unique(h13[, .(f, type, type_name, q_ord, nh)])
setorder(fq_list, f, q_ord)
fq_list[, q_prev := shift(q_ord, 1L), by = f]
fq_consec <- fq_list[!is.na(q_prev) & (q_ord - q_prev) == 1L]

# Fast exit rate via anti-join on consecutive quarters
h_prev <- h13[, .(f, q_next = q_ord + 1L, k, type, type_name)]
h_curr <- h13[, .(f, q_next = q_ord, k, held_next = 1L)]
h_prev <- merge(h_prev, fq_consec[, .(f, q_next = q_ord)], by = c("f", "q_next"))
h_prev <- merge(h_prev, h_curr, by = c("f", "q_next", "k"), all.x = TRUE)
h_prev[is.na(held_next), held_next := 0L]

fq_turn <- h_prev[, .(exit_rate = 1.0 - mean(held_next), n_held_l1 = .N), by = .(f, type, type_name, q_next)]
type_turn <- fq_turn[, .(
  n_inst       = uniqueN(f),
  med_nh       = as.numeric(median(n_held_l1)),
  mean_exit_q  = mean(exit_rate),
  med_exit_q   = median(exit_rate)
), by = .(type, type_name)][order(type)]

res_cf <- readRDS(p_aad("res_05_counterfactuals.rds"))
type_turn <- merge(type_turn, res_cf$pars[, .(type, phi, mu, s_m4, e_sr_1q, e_lr, e_lr_vis)], by = "type")
print(type_turn)
cat(sprintf("Cross-type corr(mean_exit_q, mu) = %.3f | corr(mean_exit_q, phi) = %.3f\n",
            cor(type_turn$mean_exit_q, type_turn$mu), cor(type_turn$mean_exit_q, type_turn$phi)))
rm(h13, h_prev, h_curr, fq_turn); gc()

cat("\n======================================================================\n")
cat("CHECK 2: WITHIN-CRSP ACTIVE MUTUAL FUNDS (LOW VS HIGH TURNOVER)\n")
cat("======================================================================\n")

s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
s1_tr  <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
s1_te  <- setDT(read_parquet(p_iia("kslot_test_2017_2023.parquet")))
s2_tr  <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
b_s2   <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, cluster = ~f))
bf_tr  <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw))

prep_panel <- function(dt, is_test = FALSE) {
  dt <- copy(dt)
  if (is_test) dt[, ipw := 1.0]
  dt <- dt[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
  dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                  bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
  dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe + b_s2[["op"]] * op +
                    b_s2[["inv"]] * inv + b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
  dt[, delta_s2 := delta_raw - weighted.mean(delta_raw, ipw), by = q_idx]
  dt[, lme_z    := lme - weighted.mean(lme, ipw), by = q_idx]
  f_style <- dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
  u_sz <- dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
  dt <- merge(dt, f_style, by = c("f", "q_idx"))
  dt <- merge(dt, u_sz,    by = c("f", "q_idx"))
  dt <- dt[N_univ > nh_l1 + 10]
  dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
  dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]
  dt
}

tr_dt <- prep_panel(s1_tr, FALSE)
te_dt <- prep_panel(s1_te, TRUE)

# Pre-2017 fund-level quarterly exit rate (strictly pre-holdout)
f_turn <- tr_dt[D_l1 == 1L, .(exit_rate = 1.0 - mean(D)), by = f]
med_turn <- median(f_turn$exit_rate)
f_turn[, high_turn := as.integer(exit_rate >= med_turn)]
cat(sprintf("Active MF pre-2017 median quarterly exit rate = %.2f%% (Low mean = %.2f%%, High mean = %.2f%%)\n",
            100 * med_turn, 100 * mean(f_turn[high_turn == 0L]$exit_rate),
            100 * mean(f_turn[high_turn == 1L]$exit_rate)))

fit_m1_m4_sub <- function(tr_s, te_s, label) {
  iE <- which(tr_s$D_l1 == 0L); iR <- which(tr_s$D_l1 == 1L)
  DE <- tr_s$D[iE]; wE <- tr_s$ipw[iE]; d0E <- tr_s$D_fk0[iE]; diE <- tr_s$style_dist[iE]
  lmE <- tr_s$lme_z[iE]; deE <- tr_s$delta_s2[iE]; slE <- tr_s$slot_logit[iE]
  DR <- tr_s$D[iR]; wR <- tr_s$ipw[iR]; diR <- tr_s$style_dist[iR]; deR <- tr_s$delta_s2[iR]; slR <- tr_s$slot_logit[iR]
  Wtot <- sum(wE) + sum(wR)

  # M1
  nll1 <- function(p) {
    pE <- pmin(pmax(plogis(p[1] + p[2]*slE + p[3]*deE), 1e-12), 1-1e-12)
    pR <- pmin(pmax(plogis(p[1] + p[2]*slR + p[3]*deR + p[4]), 1e-12), 1-1e-12)
    -(sum(wE*(DE*log(pE)+(1-DE)*log(1-pE))) + sum(wR*(DR*log(pR)+(1-DR)*log(1-pR)))) / Wtot
  }
  f1 <- optim(c(-4.5, 0.3, 0.5, 6.0), nll1, method = "BFGS", control = list(maxit = 200))

  # M4
  nll4 <- function(p) {
    phi <- plogis(p[5] + p[6]*d0E + p[7]*diE + p[8]*lmE)
    qE  <- plogis(p[1] + p[2]*slE + p[3]*deE); pE <- pmin(pmax(phi*qE, 1e-12), 1-1e-12)
    mu  <- plogis(p[9] + p[10]*deR + p[11]*diR)
    qR  <- plogis(p[1] + p[2]*slR + p[3]*deR + p[4]); pR <- pmin(pmax((1-mu)+mu*qR, 1e-12), 1-1e-12)
    -(sum(wE*(DE*log(pE)+(1-DE)*log(1-pE))) + sum(wR*(DR*log(pR)+(1-DR)*log(1-pR)))) / Wtot
  }
  gr4 <- function(p) {
    phi <- plogis(p[5] + p[6]*d0E + p[7]*diE + p[8]*lmE)
    qE  <- plogis(p[1] + p[2]*slE + p[3]*deE); pE <- pmin(pmax(phi*qE, 1e-12), 1-1e-12)
    mu  <- plogis(p[9] + p[10]*deR + p[11]*diR)
    qR  <- plogis(p[1] + p[2]*slR + p[3]*deR + p[4]); pR <- pmin(pmax((1-mu)+mu*qR, 1e-12), 1-1e-12)
    sqE <- wE*((DE-pE)/(1-pE))*(1-qE); sphi <- wE*((DE-pE)/(1-pE))*(1-phi)
    smu <- wR*(DR/pR - (1-DR)/(1-pR))*mu*(1-mu)*(qR-1)
    sqR <- wR*(DR/pR - (1-DR)/(1-pR))*mu*qR*(1-qR)
    c(-(sum(sqE)+sum(sqR)), -(sum(sqE*slE)+sum(sqR*slR)), -(sum(sqE*deE)+sum(sqR*deR)), -sum(sqR),
      -sum(sphi), -sum(sphi*d0E), -sum(sphi*diE), -sum(sphi*lmE),
      -sum(smu), -sum(smu*deR), -sum(smu*diR)) / Wtot
  }
  p0 <- unname(readRDS(p_aad("res_approach_B.rds"))$fit_m4$par)
  f4 <- optim(p0, nll4, gr4, method = "BFGS", control = list(maxit = 400, reltol = 1e-10))

  # Holdout eval
  jE <- which(te_s$D_l1 == 0L); jR <- which(te_s$D_l1 == 1L)
  p1E <- pmin(pmax(plogis(f1$par[1]+f1$par[2]*te_s$slot_logit[jE]+f1$par[3]*te_s$delta_s2[jE]), 1e-12), 1-1e-12)
  p1R <- pmin(pmax(plogis(f1$par[1]+f1$par[2]*te_s$slot_logit[jR]+f1$par[3]*te_s$delta_s2[jR]+f1$par[4]), 1e-12), 1-1e-12)
  ll1 <- -(sum(te_s$D[jE]*log(p1E)+(1-te_s$D[jE])*log(1-p1E)) + sum(te_s$D[jR]*log(p1R)+(1-te_s$D[jR])*log(1-p1R))) / nrow(te_s)

  p <- f4$par
  phi_te <- plogis(p[5] + p[6]*te_s$D_fk0[jE] + p[7]*te_s$style_dist[jE] + p[8]*te_s$lme_z[jE])
  qE_te  <- plogis(p[1] + p[2]*te_s$slot_logit[jE] + p[3]*te_s$delta_s2[jE])
  p4E    <- pmin(pmax(phi_te*qE_te, 1e-12), 1-1e-12)
  mu_te  <- plogis(p[9] + p[10]*te_s$delta_s2[jR] + p[11]*te_s$style_dist[jR])
  qR_te  <- plogis(p[1] + p[2]*te_s$slot_logit[jR] + p[3]*te_s$delta_s2[jR] + p[4])
  p4R    <- pmin(pmax((1-mu_te)+mu_te*qR_te, 1e-12), 1-1e-12)
  ll4 <- -(sum(te_s$D[jE]*log(p4E)+(1-te_s$D[jE])*log(1-p4E)) + sum(te_s$D[jR]*log(p4R)+(1-te_s$D[jR])*log(1-p4R))) / nrow(te_s)

  data.table(
    group = label, n_tr_funds = uniqueN(tr_s$f), n_te_rows = nrow(te_s),
    ll_m1 = ll1, ll_m4 = ll4, ll_gain = (ll1 - ll4) * nrow(te_s),
    mean_phi = mean(phi_te), mean_mu = mean(mu_te),
    s_m1 = f1$par[4], s_m4 = p[4]
  )
}

tr_low  <- tr_dt[f %in% f_turn[high_turn == 0L]$f]
te_low  <- te_dt[f %in% f_turn[high_turn == 0L]$f]
tr_high <- tr_dt[f %in% f_turn[high_turn == 1L]$f]
te_high <- te_dt[f %in% f_turn[high_turn == 1L]$f]

mf_split <- rbindlist(list(
  fit_m1_m4_sub(tr_low,  te_low,  "Low-turnover active MF"),
  fit_m1_m4_sub(tr_high, te_high, "High-turnover active MF")
))
print(mf_split)

cat("\n======================================================================\n")
cat("CHECK 3: SECTION 6 ELASTICITY WEDGE BY INVESTOR-TYPE ATTENTION\n")
cat("======================================================================\n")
print(res_cf$pars[, .(type_name, phi, mu, b0_s2, e_sr_1q, e_lr, lr_minus_sr = e_lr - e_sr_1q, vis_drag = e_lr_vis)])

saveRDS(list(type_turn = type_turn, mf_split = mf_split, cf_pars = res_cf$pars),
        p_aad("res_09_attention_heterogeneity.rds"))
cat(sprintf("[%.1fs] Saved res_09_attention_heterogeneity.rds cleanly!\n", proc.time()[["elapsed"]] - t0))
