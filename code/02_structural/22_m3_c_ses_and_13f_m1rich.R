# ==============================================================================
# Attentive Asset Demand - Script 22 (M3: c-hat SEs & 13F M1-Rich Benchmarks)
# File: code/22_m3_c_ses_and_13f_m1rich.R
# Purpose:
#   Part A: Compute exact fund-clustered sandwich SEs for c_hat across all 7
#           models in Table 6 (M1, M1-Rich, M2, M3, M4, M4-PrefDep, M4-IBES).
#   Part B: Estimate parameter-matched M1-Rich alongside M1 and M4 for all 6
#           Form 13F institutional types (2005-2016 train, 2017-2023 holdout)
#           and compute institution-clustered OOS Vuong t-statistics for both
#           M4 vs M1 and M4 vs M1-Rich (Table 7).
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
set.seed(20261202L)
t0 <- proc.time()[["elapsed"]]

cat("======================================================================\n")
cat("PART A (M3): FUND-CLUSTERED SEs FOR c_hat IN TABLE 6 (ALL 7 MODELS)\n")
cat("======================================================================\n")

s2_all <- setDT(read_parquet(p_iia("kslot_stage2.parquet")))
s1_tr  <- setDT(read_parquet(p_iia("kslot_stage1_cre.parquet")))
sq_ib  <- setDT(read_parquet(p_aad("ibes_stock_q.parquet")))[!is.na(q_idx), .(k, q_idx, numest)]

s2_tr <- s2_all[is_train == 1L & excl_event == 0L]
s2_tr[, fq_id := .GRP, by = .(f, q_idx)]
b_s2  <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tr, notes = FALSE))
bf_tr <- coef(feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta, data = s1_tr, weights = ~ipw, notes = FALSE))

tr_dt <- copy(s1_tr)[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
tr_dt <- merge(tr_dt, sq_ib, by = c("k", "q_idx"), all.x = TRUE)
tr_dt[is.na(numest), numest := 0.0]
tr_dt[, lme_hat := bf_tr[["(Intercept)"]] + bf_tr[["iv_lme_ky"]] * iv_lme_ky + bf_tr[["lbe"]] * lbe +
                   bf_tr[["op"]] * op + bf_tr[["inv"]] * inv + bf_tr[["dbe"]] * dbe + bf_tr[["beta"]] * beta]
tr_dt[, delta_raw := b_s2[["fit_lme"]] * lme_hat + b_s2[["lbe"]] * lbe + b_s2[["op"]] * op +
                     b_s2[["inv"]] * inv + b_s2[["dbe"]] * dbe + b_s2[["beta"]] * beta]
tr_dt[, `:=`(
  delta_s2 = delta_raw - weighted.mean(delta_raw, ipw),
  lme_z    = lme - weighted.mean(lme, ipw),
  cov_z    = asinh(numest) - weighted.mean(asinh(numest), ipw)
), by = q_idx]
f_style <- tr_dt[D_l1 == 1L, .(bar_lme = mean(lme), bar_lbe = mean(lbe), bar_op = mean(op), bar_beta = mean(beta)), by = .(f, q_idx)]
u_sz    <- tr_dt[, .(N_univ = sum(ipw)), by = .(f, q_idx)]
tr_dt   <- merge(merge(tr_dt, f_style, by = c("f", "q_idx")), u_sz, by = c("f", "q_idx"))[N_univ > nh_l1 + 10]
tr_dt[, style_dist := sqrt(0.5 * (lme - bar_lme)^2 + 0.5 * (lbe - bar_lbe)^2 + (op - bar_op)^2 + 0.5 * (beta - bar_beta)^2)]
tr_dt[, slot_logit := qlogis(pmin(pmax(nh_l1 / N_univ, 1e-4), 1 - 1e-4))]

res_b    <- readRDS(p_aad("res_approach_B.rds"))
res_lit  <- readRDS(p_aad("res_02c_lit_robustness.rds"))
res_ibes <- readRDS(p_aad("res_m4_ibes_asinh.rds"))

iE <- which(tr_dt$D_l1 == 0L); iR <- which(tr_dt$D_l1 == 1L)
f_E <- tr_dt$f[iE]; f_R <- tr_dt$f[iR]
D_E <- tr_dt$D[iE]; w_E <- tr_dt$ipw[iE]
d0_E <- tr_dt$D_fk0[iE]; dist_E <- tr_dt$style_dist[iE]; lme_E <- tr_dt$lme_z[iE]
cov_E <- tr_dt$cov_z[iE]; del_E <- tr_dt$delta_s2[iE]; sl_E <- tr_dt$slot_logit[iE]
D_R <- tr_dt$D[iR]; w_R <- tr_dt$ipw[iR]; dist_R <- tr_dt$style_dist[iR]; del_R <- tr_dt$delta_s2[iR]; sl_R <- tr_dt$slot_logit[iR]

get_c_se <- function(par, mode) {
  # Exact numerical Hessian + fund-clustered outer product of observation scores
  ll_fn <- function(p) {
    g0 <- p[1]; g_sl <- p[2]; c_s2 <- p[3]; s_c <- p[4]
    has_phi <- mode %in% c("M3", "M4", "M4-PrefDep", "M4-IBES")
    has_mu  <- mode %in% c("M2", "M4", "M4-PrefDep", "M4-IBES")
    phi <- if (has_phi) {
      lin <- p[5] + p[6] * d0_E + p[7] * dist_E + p[8] * lme_E
      if (mode == "M4-PrefDep") lin <- lin + p[9] * del_E
      if (mode == "M4-IBES")    lin <- lin + p[9] * cov_E
      plogis(lin)
    } else rep(1.0, length(iE))
    mu <- if (has_mu) {
      off <- if (mode == "M2") 5L else if (mode == "M4") 9L else 10L
      plogis(p[off] + p[off + 1L] * del_R + p[off + 2L] * dist_R)
    } else rep(1.0, length(iR))
    pE <- pmin(pmax(phi * plogis(g0 + g_sl * sl_E + c_s2 * del_E), 1e-12), 1 - 1e-12)
    pR <- pmin(pmax((1 - mu) + mu * plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c), 1e-12), 1 - 1e-12)
    sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) +
      sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))
  }
  score_by_f <- function(p) {
    g0 <- p[1]; g_sl <- p[2]; c_s2 <- p[3]; s_c <- p[4]
    has_phi <- mode %in% c("M3", "M4", "M4-PrefDep", "M4-IBES")
    has_mu  <- mode %in% c("M2", "M4", "M4-PrefDep", "M4-IBES")
    phi <- if (has_phi) {
      lin <- p[5] + p[6] * d0_E + p[7] * dist_E + p[8] * lme_E
      if (mode == "M4-PrefDep") lin <- lin + p[9] * del_E
      if (mode == "M4-IBES")    lin <- lin + p[9] * cov_E
      plogis(lin)
    } else rep(1.0, length(iE))
    mu <- if (has_mu) {
      off <- if (mode == "M2") 5L else if (mode == "M4") 9L else 10L
      plogis(p[off] + p[off + 1L] * del_R + p[off + 2L] * dist_R)
    } else rep(1.0, length(iR))
    qE <- plogis(g0 + g_sl * sl_E + c_s2 * del_E)
    pE <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    qR <- plogis(g0 + g_sl * sl_R + c_s2 * del_R + s_c)
    pR <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    rE <- w_E * (D_E / pE - (1 - D_E) / (1 - pE))
    rR <- w_R * (D_R / pR - (1 - D_R) / (1 - pR))
    dEq <- rE * phi * qE * (1 - qE)
    dRq <- rR * mu * qR * (1 - qR)
    dEp <- if (has_phi) rE * qE * phi * (1 - phi) else NULL
    dRm <- if (has_mu)  rR * (qR - 1) * mu * (1 - mu) else NULL

    G <- length(p)
    S_E <- matrix(0.0, length(iE), G)
    S_R <- matrix(0.0, length(iR), G)
    S_E[, 1] <- dEq; S_E[, 2] <- dEq * sl_E; S_E[, 3] <- dEq * del_E
    S_R[, 1] <- dRq; S_R[, 2] <- dRq * sl_R; S_R[, 3] <- dRq * del_R; S_R[, 4] <- dRq
    if (has_phi) {
      S_E[, 5] <- dEp; S_E[, 6] <- dEp * d0_E; S_E[, 7] <- dEp * dist_E; S_E[, 8] <- dEp * lme_E
      if (mode == "M4-PrefDep") S_E[, 9] <- dEp * del_E
      if (mode == "M4-IBES")    S_E[, 9] <- dEp * cov_E
    }
    if (has_mu) {
      off <- if (mode == "M2") 5L else if (mode == "M4") 9L else 10L
      S_R[, off] <- dRm; S_R[, off + 1L] <- dRm * del_R; S_R[, off + 2L] <- dRm * dist_R
    }
    dtE <- as.data.table(S_E); dtE[, f := f_E]
    dtR <- as.data.table(S_R); dtR[, f := f_R]
    sf  <- rbind(dtE, dtR)[, lapply(.SD, sum), by = f]
    as.matrix(sf[, -1])
  }
  # Finite-difference Hessian of total log-likelihood via score_by_f
  K <- length(par)
  H <- matrix(0.0, K, K)
  eps <- 1e-5
  for (j in seq_len(K)) {
    dp <- rep(0.0, K); dp[j] <- eps
    gp <- colSums(score_by_f(par + dp))
    gm <- colSums(score_by_f(par - dp))
    H[, j] <- (gp - gm) / (2 * eps)
  }
  H <- 0.5 * (H + t(H))
  Sf <- score_by_f(par)
  B  <- crossprod(Sf)
  Hinv <- tryCatch(solve(-H), error = function(e) MASS::ginv(-H))
  V  <- Hinv %*% B %*% Hinv
  data.table(model = mode, c_hat = par[3], se_c = sqrt(max(V[3, 3], 0)),
             s_hat = par[4], se_s = sqrt(max(V[4, 4], 0)))
}

# M1-Rich clustered SE for delta_s2 directly via fixest::feglm
m1r <- feglm(D ~ slot_logit + delta_s2 + D_l1 + D_fk0 + style_dist + lme_z +
               D_l1:delta_s2 + D_l1:style_dist + D_l1:D_fk0 + D_l1:lme_z,
             data = tr_dt, weights = ~ipw, family = binomial(), cluster = ~f, notes = FALSE)

c_se_tab <- rbindlist(list(
  get_c_se(res_b$fit_m1$par, "M1"),
  data.table(model = "M1-Rich", c_hat = coef(m1r)[["delta_s2"]], se_c = se(m1r)[["delta_s2"]],
             s_hat = coef(m1r)[["D_l1"]], se_s = se(m1r)[["D_l1"]]),
  get_c_se(res_b$fit_m2$par, "M2"),
  get_c_se(res_b$fit_m3$par, "M3"),
  get_c_se(res_b$fit_m4$par, "M4"),
  get_c_se(unname(res_lit$m4_prefdep$par), "M4-PrefDep"),
  get_c_se(unname(res_ibes$fit$par), "M4-IBES")
))
c_se_tab[, t_c := c_hat / se_c]
print(c_se_tab)
fwrite(c_se_tab, p_out("m3_table6_c_ses.csv"))
rm(tr_dt, s1_tr); gc()

cat("\n======================================================================\n")
cat("PART B (M3): 13F M1-RICH BENCHMARK & CLUSTERED VUONG TESTS (TABLE 7)\n")
cat("======================================================================\n")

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
  SELECT DISTINCT m.f, t.mgrno, t.type, t.type_name FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno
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

tr_qs <- sort(unique(sq[year(r) %in% 2005:2016, q_idx]))
te_qs <- sort(unique(sq[year(r) %in% 2017:2023, q_idx]))
tr_qs_sub <- tr_qs[seq(1L, length(tr_qs), by = 2L)]
te_qs_sub <- te_qs[seq(1L, length(te_qs), by = 2L)]
type_names <- c("Banks", "Insurers", "InvAdvisors", "MutualFunds", "Pensions", "Other")

fit_m4_fast <- function(D_E, w_E, dist_E, lme_E, del_E, sl_E, D_R, w_R, dist_R, del_R, sl_R) {
  W_tot <- sum(w_E) + sum(w_R)
  nll4 <- function(p) {
    phi <- plogis(p[5] + p[6] * dist_E + p[7] * lme_E)
    qE  <- plogis(p[1] + p[2] * sl_E + p[3] * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    mu  <- plogis(p[8] + p[9] * del_R + p[10] * dist_R)
    qR  <- plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4])
    pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    -(sum(w_E * (D_E * log(pE) + (1 - D_E) * log(1 - pE))) +
      sum(w_R * (D_R * log(pR) + (1 - D_R) * log(1 - pR)))) / W_tot
  }
  gr4 <- function(p) {
    phi <- plogis(p[5] + p[6] * dist_E + p[7] * lme_E)
    qE  <- plogis(p[1] + p[2] * sl_E + p[3] * del_E)
    pE  <- pmin(pmax(phi * qE, 1e-12), 1 - 1e-12)
    rE  <- -w_E * (D_E / pE - (1 - D_E) / (1 - pE)) / W_tot
    dEq <- rE * phi * qE * (1 - qE); dEp <- rE * qE * phi * (1 - phi)
    mu  <- plogis(p[8] + p[9] * del_R + p[10] * dist_R)
    qR  <- plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4])
    pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    rR  <- -w_R * (D_R / pR - (1 - D_R) / (1 - pR)) / W_tot
    dRq <- rR * mu * qR * (1 - qR); dRm <- rR * (qR - 1) * mu * (1 - mu)
    c(sum(dEq) + sum(dRq), sum(dEq * sl_E) + sum(dRq * sl_R),
      sum(dEq * del_E) + sum(dRq * del_R), sum(dRq),
      sum(dEp), sum(dEp * dist_E), sum(dEp * lme_E),
      sum(dRm), sum(dRm * del_R), sum(dRm * dist_R))
  }
  optim(c(-1.5, 0.5, 0.2, 1.5, -1.5, -0.5, 0.5, -2.0, -0.5, 0.2), nll4, gr4,
        method = "BFGS", control = list(maxit = 120L, reltol = 1e-7))$par
}

t7_rows <- list()
for (tp in 1:6) {
  tp_nm <- type_names[tp]
  ht <- h13[type == tp]
  f_tr <- ht[q_idx %in% tr_qs_sub, .(n_q = uniqueN(q_idx), maum = mean(eqv)), by = f][n_q >= 4L][order(-maum)]
  f_keep <- if (nrow(f_tr) > 120L) c(f_tr$f[1:60], sample(f_tr$f[61:nrow(f_tr)], 60L)) else f_tr$f
  ht <- ht[f %in% f_keep]

  s2_tp <- merge(ht[q_idx %in% tr_qs], sq[, .(q_idx, k, lme, lbe, op, inv, dbe, beta, tot_aum_k)], by = c("q_idx", "k"))
  s2_tp[, `:=`(y_ky = log(mv / eqv), iv_lme_ky = log(pmax(tot_aum_k - aum_per_k, 1e-6)), fq_id = .GRP), by = .(f, q_idx)]
  bs2 <- coef(feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tp, notes = FALSE, warn = FALSE))
  rm(s2_tp)

  build_tr <- function(q_vec, sub_00 = 0.25) {
    rbindlist(lapply(q_vec, function(qq) {
      f_both <- merge(unique(ht[q_idx == qq, .(f, eqv)]), unique(ht[q_idx == (qq - 1L), .(f, nh_l1 = nh)]), by = "f")
      if (nrow(f_both) == 0L) return(NULL)
      u11 <- unique(rbind(
        unique(ht[f %in% f_both$f & q_idx >= (qq - 11L) & q_idx <= (qq - 1L), .(f, k)]),
        ht[q_idx == qq & f %in% f_both$f, .(f, k)]
      ))
      u11 <- merge(u11, ht[q_idx == qq & f %in% f_both$f, .(f, k, D = 1L)], by = c("f", "k"), all.x = TRUE)
      u11 <- merge(u11, ht[q_idx == (qq - 1L) & f %in% f_both$f, .(f, k, D_l1 = 1L)], by = c("f", "k"), all.x = TRUE)
      u11[is.na(D), D := 0L]; u11[is.na(D_l1), D_l1 := 0L]
      u11 <- merge(u11, sq[q_idx == qq, .(k, lme, lbe, op, inv, dbe, beta)], by = "k")
      u11 <- merge(u11, f_both[, .(f, nh_l1)], by = "f")
      u11 <- merge(u11, u11[, .(N_u = .N), by = f], by = "f")
      u11 <- merge(u11, u11[D_l1 == 1L, .(blme = mean(lme), blbe = mean(lbe), bop = mean(op), bbeta = mean(beta)), by = f], by = "f")
      u11 <- u11[N_u > nh_l1 + 5L]
      if (nrow(u11) == 0L) return(NULL)
      if (sub_00 < 1.0) {
        u11 <- u11[(D == 1L) | (D_l1 == 1L) | (runif(.N) < sub_00)]
        u11[, ipw := fifelse(D == 0L & D_l1 == 0L, 1.0 / sub_00, 1.0)]
      } else u11[, ipw := 1.0]
      u11[, `:=`(
        q_idx = qq,
        del = bs2[["fit_lme"]] * lme + bs2[["lbe"]] * lbe + bs2[["op"]] * op +
              bs2[["inv"]] * inv + bs2[["dbe"]] * dbe + bs2[["beta"]] * beta,
        lme_z = lme - mean(lme),
        style_dist = sqrt(0.5 * (lme - blme)^2 + 0.5 * (lbe - blbe)^2 + (op - bop)^2 + 0.5 * (beta - bbeta)^2),
        slot_logit = qlogis(pmin(pmax(nh_l1 / N_u, 1e-4), 1 - 1e-4))
      )]
      u11[, del := del - weighted.mean(del, ipw)]
      u11[, .(f, q_idx, D, D_l1, ipw, style_dist, lme_z, del, slot_logit)]
    }))
  }

  tr_t <- build_tr(tr_qs_sub, 0.25)
  te_t <- build_tr(te_qs_sub, 1.00)

  # Fit M1 (4p), M1-Rich (10p, exact parameter-matched!), and M4 (10p)
  m1_fit  <- glm(D ~ slot_logit + del + D_l1, data = tr_t, weights = ipw, family = binomial())
  m1r_fit <- glm(D ~ slot_logit + del + D_l1 + style_dist + lme_z +
                   D_l1:slot_logit + D_l1:del + D_l1:style_dist + D_l1:lme_z,
                 data = tr_t, weights = ipw, family = binomial())
  iE <- which(tr_t$D_l1 == 0L); iR <- which(tr_t$D_l1 == 1L)
  p4 <- fit_m4_fast(tr_t$D[iE], tr_t$ipw[iE], tr_t$style_dist[iE], tr_t$lme_z[iE], tr_t$del[iE], tr_t$slot_logit[iE],
                    tr_t$D[iR], tr_t$ipw[iR], tr_t$style_dist[iR], tr_t$del[iR], tr_t$slot_logit[iR])

  # Holdout log-likelihoods per observation for institution-clustered Vuong test!
  p_m1  <- pmin(pmax(predict(m1_fit,  newdata = te_t, type = "response"), 1e-12), 1 - 1e-12)
  p_m1r <- pmin(pmax(predict(m1r_fit, newdata = te_t, type = "response"), 1e-12), 1 - 1e-12)
  p_m4  <- numeric(nrow(te_t))
  jE <- which(te_t$D_l1 == 0L); jR <- which(te_t$D_l1 == 1L)
  p_m4[jE] <- pmin(pmax(plogis(p4[5] + p4[6] * te_t$style_dist[jE] + p4[7] * te_t$lme_z[jE]) *
                        plogis(p4[1] + p4[2] * te_t$slot_logit[jE] + p4[3] * te_t$del[jE]), 1e-12), 1 - 1e-12)
  mu_te    <- plogis(p4[8] + p4[9] * te_t$del[jR] + p4[10] * te_t$style_dist[jR])
  p_m4[jR] <- pmin(pmax((1 - mu_te) + mu_te * plogis(p4[1] + p4[2] * te_t$slot_logit[jR] + p4[3] * te_t$del[jR] + p4[4]), 1e-12), 1 - 1e-12)

  ll_1  <- te_t$D * log(p_m1)  + (1 - te_t$D) * log(1 - p_m1)
  ll_1r <- te_t$D * log(p_m1r) + (1 - te_t$D) * log(1 - p_m1r)
  ll_4  <- te_t$D * log(p_m4)  + (1 - te_t$D) * log(1 - p_m4)

  # Institution-clustered t-test on sum of per-obs log-likelihood differences
  df_v <- data.table(f = te_t$f, d_m4_m1 = ll_4 - ll_1, d_m4_m1r = ll_4 - ll_1r)[, .(
    s1 = sum(d_m4_m1), s1r = sum(d_m4_m1r)
  ), by = f]
  nf <- nrow(df_v)
  t_m4_m1  <- mean(df_v$s1)  / (sd(df_v$s1)  / sqrt(nf))
  t_m4_m1r <- mean(df_v$s1r) / (sd(df_v$s1r) / sqrt(nf))

  t7_rows[[tp]] <- data.table(
    type = tp, type_name = tp_nm, n_inst_te = nf, N_te = nrow(te_t),
    ll_m1 = -mean(ll_1), ll_m1r = -mean(ll_1r), ll_m4 = -mean(ll_4),
    gain_vs_m1 = sum(ll_4 - ll_1), t_vs_m1 = t_m4_m1,
    gain_vs_m1r = sum(ll_4 - ll_1r), t_vs_m1r = t_m4_m1r
  )
  cat(sprintf("[%.1fs] %-12s (n_f=%3d, N=%6d): LL M1=%.5f M1R=%.5f M4=%.5f | vs M1: %+6.0f (t=%+5.2f) | vs M1R: %+6.0f (t=%+5.2f)\n",
              proc.time()[["elapsed"]] - t0, tp_nm, nf, nrow(te_t),
              -mean(ll_1), -mean(ll_1r), -mean(ll_4),
              sum(ll_4 - ll_1), t_m4_m1, sum(ll_4 - ll_1r), t_m4_m1r))
}

t7_tab <- rbindlist(t7_rows)
fwrite(t7_tab, p_out("m3_table7_13f_m1rich_vuong.csv"))
cat(sprintf("\n[%.1fs] Saved out/m3_table6_c_ses.csv and out/m3_table7_13f_m1rich_vuong.csv\n",
            proc.time()[["elapsed"]] - t0))
