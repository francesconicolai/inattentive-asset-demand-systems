# ==============================================================================
# Attentive Asset Demand - Script 04 (Sections 5.2-5.3: Full 13F Institutional Scaling)
# File: code/04_13f_scaling_prop4_and_m4.R
# Purpose:
#   Part A (Section 5.2): Proposition 4 single-stage (pooling 11q zeros) vs
#          Stage-2 (held w > 0) IV-PPML + Stage-1 inclusion logit across all 6
#          Koijen-Yogo 13F institutional types (Banks, Insurers, InvAdvisors,
#          MutualFunds, Pensions, Other) using exact leave-one-out KY19 iv_lme.
#   Part B (Section 5.3): Hybrid Attentive K-Slot MLE (M4 vs M1) separately by
#          all 6 13F institutional types (2005-2016 train, 2017-2023 holdout)
#          with institution-clustered Bayesian bootstrap SEs.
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
cat("SECTIONS 5.2-5.3: FULL 13F INSTITUTIONAL SCALING (6 INVESTOR TYPES)\n")
cat("======================================================================\n")

# 1. Load institutional type map (mgrno -> type 1..6) from KY19 replication bundle
ky <- readRDS(p_iia("t_ky19_replication_and_mf.rds"))
r13 <- as.data.table(ky$res_13f)
type_map <- unique(r13[type %in% 1:6, .(mgrno = as.integer(mgrno), type = as.integer(type), type_name = as.character(type_name))])
# If a mgrno ever changed type, take its modal type
type_map <- type_map[, .N, by = .(mgrno, type, type_name)][order(-N), .SD[1], by = mgrno][, .(mgrno, type, type_name)]
cat(sprintf("[%.1fs] Loaded 13F type map: %d unique managers across 6 types\n",
            proc.time()[["elapsed"]] - t0, nrow(type_map)))

# 2. Load quarterly stock characteristics (2002-2023)
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) &
    as.IDate(qtr) >= as.IDate("2002-03-31") & as.IDate(qtr) <= as.IDate("2023-12-31"),
  .(k = as.integer(k), r = as.IDate(qtr), me, lme, lbe, op, inv, dbe, beta)
]
sq[, q_idx := as.integer(year(r) * 4L + quarter(r))]

# 3. Connect read-only to iia13f_ky.duckdb and pull holdings + 11q investment universe
con <- db_connect_mem()
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
duckdb_register(con, "tmap", type_map)
duckdb_register(con, "sq_t", sq)

# Map f -> mgrno -> type (unique per f)
f_type <- setDT(dbGetQuery(con, "
  SELECT DISTINCT m.f, t.mgrno, t.type, t.type_name
  FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno
"))
f_type <- f_type[, .SD[1], by = f]
duckdb_register(con, "ftype", f_type)
cat(sprintf("[%.1fs] Mapped %d 13F f-ids to 6 institutional types\n",
            proc.time()[["elapsed"]] - t0, nrow(f_type)))

# Pull active 13F holdings (2002-2023, 20 <= nh <= 1000) joined with sq_t
cat(sprintf("[%.1fs] Pulling 13F holdings panel (2002-2023, 20 <= nh <= 1000)...\n", proc.time()[["elapsed"]] - t0))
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

h13[, `:=`(r = as.IDate(r), q_idx = as.integer(year(r) * 4L + quarter(r)))]
cat(sprintf("[%.1fs] Pulled %d held 13F stock-quarters across %d institutions\n",
            proc.time()[["elapsed"]] - t0, nrow(h13), uniqueN(h13$f)))

# Compute exact KY19 leave-one-institution-out counterfactual AUM instrument iv_lme_ky
# Using each institution's contemporaneous AUM eqv distributed equally over its held stocks (or 11q universe):
# z_hat_{fkt} = log( sum_{m != f} (eqv_{mt} / nh_{mt}) * I(k in U_{mt}) )
# Fast exact computation in data.table!
h13[, aum_per_k := eqv / nh]
tot_k <- h13[, .(tot_aum_k = sum(aum_per_k)), by = .(q_idx, k)]
# Note: for unheld k, leave-f-out sum is simply tot_aum_k; for held k, it is tot_aum_k - aum_per_k!
# Attach tot_aum_k to sq for clean lookup
sq <- merge(sq, tot_k, by = c("q_idx", "k"), all.x = FALSE)
sq[, iv_lme_base := log(pmax(tot_aum_k, 1e-6))]

# ==============================================================================
# PART A (SECTION 5.2): PROPOSITION 4 DECOMPOSITION ACROSS ALL 6 13F TYPES
# ==============================================================================
cat("\n======================================================================\n")
cat("PART A: PROPOSITION 4 SINGLE-STAGE VS STAGE-2 BY 13F INSTITUTIONAL TYPE\n")
cat("======================================================================\n")

# Use year-end (Q4) quarters 2005-2017 (13 annual snapshots, exact KY19 11-quarter universe U_11q)
# For each (f, q_eval), U_11q = all stocks k held by f in [q_eval - 11, q_eval] that exist in sq at q_eval.
eval_qs <- sort(unique(sq[year(r) %in% 2005:2017 & quarter(r) == 4L, q_idx]))

# Build 11q universe efficiently per eval quarter
p4_type_res <- vector("list", 6L)
type_names  <- c("Banks", "Insurers", "InvAdvisors", "MutualFunds", "Pensions", "Other")

for (tp in 1:6) {
  tp_nm <- type_names[tp]
  ht <- h13[type == tp]
  # Sample up to 250 institutions per type if very large (InvAdvisors has >3000) to keep memory & speed crisp
  f_u <- unique(ht[q_idx %in% eval_qs, f])
  if (length(f_u) > 250L) {
    # Keep top 125 by mean AUM + 125 random so both large and small institutions are represented
    f_aum <- ht[q_idx %in% eval_qs, .(maum = mean(eqv)), by = f][order(-maum)]
    f_keep <- c(f_aum$f[1:125], sample(f_aum$f[126:nrow(f_aum)], 125L))
    ht <- ht[f %in% f_keep]
  }

  # Build U_11q across eval_qs
  u_chunks <- lapply(eval_qs, function(qq) {
    # Active funds at qq
    f_act <- unique(ht[q_idx == qq, .(f, eqv, nh)])
    if (nrow(f_act) == 0L) return(NULL)
    # 11-quarter trailing holdings of these funds
    u11 <- unique(ht[f %in% f_act$f & q_idx >= (qq - 11L) & q_idx <= qq, .(f, k)])
    # Intersect with stocks available in sq at qq
    sq_q <- sq[q_idx == qq]
    u11 <- merge(u11, sq_q, by = "k", all.x = FALSE)
    u11 <- merge(u11, f_act, by = "f", all.x = FALSE)
    # Attach contemporaneous holdings at qq
    hq <- ht[q_idx == qq, .(f, k, mv, aum_per_k)]
    u11 <- merge(u11, hq, by = c("f", "k"), all.x = TRUE)
    u11[is.na(mv), `:=`(mv = 0.0, aum_per_k = 0.0)]
    u11[, `:=`(
      D = as.integer(mv > 0),
      rel_w = mv / eqv,
      iv_lme_ky = log(pmax(tot_aum_k - aum_per_k, 1e-6))
    )]
    u11
  })
  u_tp <- rbindlist(u_chunks)
  u_tp[, fq_id := .GRP, by = .(f, q_idx)]

  # Exact leave-one-out control function residual
  fs_tp <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = u_tp)
  u_tp[, cf_v := resid(fs_tp)]

  m_1s <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                 data = u_tp, cluster = ~f, notes = FALSE, warn = FALSE)
  m_s2 <- fepois(rel_w ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                 data = u_tp[D == 1L], cluster = ~f, notes = FALSE, warn = FALSE)
  m_s2l <- feols(log(rel_w) ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                 data = u_tp[D == 1L & rel_w > 0], cluster = ~f, notes = FALSE, warn = FALSE)
  m_s1 <- feglm(D ~ lme + lbe + op + inv + dbe + beta + cf_v | fq_id,
                data = u_tp, family = binomial(), cluster = ~f, notes = FALSE, warn = FALSE)

  p4_type_res[[tp]] <- data.table(
    type = tp, type_name = tp_nm,
    n_inst = uniqueN(u_tp$f),
    N_u11  = nrow(u_tp),
    N_held = sum(u_tp$D == 1L),
    b0_1stage = coef(m_1s)[["lme"]],  se_1stage = se(m_1s)[["lme"]],
    b0_s2_ppml = coef(m_s2)[["lme"]], se_s2_ppml = se(m_s2)[["lme"]],
    b0_s2_lin  = coef(m_s2l)[["lme"]], se_s2_lin = se(m_s2l)[["lme"]],
    alpha_s1   = coef(m_s1)[["lme"]], se_s1 = se(m_s1)[["lme"]],
    wedge      = coef(m_1s)[["lme"]] - coef(m_s2)[["lme"]],
    elast_1s   = 1.0 - coef(m_1s)[["lme"]],
    elast_s2   = 1.0 - coef(m_s2)[["lme"]]
  )
  cat(sprintf("  %-12s (inst=%3d, N_11q=%7d, held=%6d): 1-Stage b0=%+.3f (SE %.3f) | Stage-2 b0=%+.3f (SE %.3f) | Wedge=%+.3f | alpha_S1=%+.3f\n",
              tp_nm, uniqueN(u_tp$f), nrow(u_tp), sum(u_tp$D == 1L),
              coef(m_1s)[["lme"]], se(m_1s)[["lme"]],
              coef(m_s2)[["lme"]], se(m_s2)[["lme"]],
              coef(m_1s)[["lme"]] - coef(m_s2)[["lme"]],
              coef(m_s1)[["lme"]]))
  rm(u_tp, u_chunks); gc()
}
p4_13f_tab <- rbindlist(p4_type_res)
cat(sprintf("Cross-type correlation between Proposition 4 wedge and Stage-1 alpha_lme = %+.3f\n",
            cor(p4_13f_tab$wedge, p4_13f_tab$alpha_s1)))

# ==============================================================================
# PART B (SECTION 5.3): HYBRID ATTENTIVE K-SLOT MLE BY ALL 6 13F TYPES
# ==============================================================================
cat("\n======================================================================\n")
cat("PART B: HYBRID ATTENTIVE K-SLOT MLE (M4 vs M1) BY 13F INSTITUTIONAL TYPE\n")
cat("======================================================================\n")

# Build quarterly transition panel per type (Train: 2005-2016; Holdout: 2017-2023)
# Universe per institution-quarter: 11-quarter investment universe U_11q (with 100% of D=1 and D_l1=1,
# and 25% subsampled non-entries with IPW = 4 for fast exact estimation + bootstrap SEs!).
# Compute Stage-2 delta_s2 per type strictly on 2005-2016 positive holdings!

m4_type_res <- vector("list", 6L)

fit_m4_and_m1 <- function(D_E, w_E, dist_E, lme_E, del_E, sl_E, D_R, w_R, dist_R, del_R, sl_R,
                          p4_init = NULL, skip_m1 = FALSE, maxit4 = 120L) {
  W_tot <- sum(w_E) + sum(w_R)
  p1_res <- NULL
  if (!skip_m1) {
    nll1 <- function(p) {
      qE <- pmin(pmax(plogis(p[1] + p[2] * sl_E + p[3] * del_E), 1e-12), 1 - 1e-12)
      qR <- pmin(pmax(plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4]), 1e-12), 1 - 1e-12)
      -(sum(w_E * (D_E * log(qE) + (1 - D_E) * log(1 - qE))) +
        sum(w_R * (D_R * log(qR) + (1 - D_R) * log(1 - qR)))) / W_tot
    }
    gr1 <- function(p) {
      qE <- pmin(pmax(plogis(p[1] + p[2] * sl_E + p[3] * del_E), 1e-12), 1 - 1e-12)
      qR <- pmin(pmax(plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4]), 1e-12), 1 - 1e-12)
      gE <- w_E * (qE - D_E) / W_tot
      gR <- w_R * (qR - D_R) / W_tot
      c(sum(gE) + sum(gR), sum(gE * sl_E) + sum(gR * sl_R),
        sum(gE * del_E) + sum(gR * del_R), sum(gR))
    }
    o1 <- optim(c(-1.5, 0.5, 0.2, 5.0), nll1, gr1, method = "BFGS", control = list(maxit = 100, reltol = 1e-8))
    p1_res <- o1$par
  }

  # M4 (10 params: g0, g_sl, c_s2, s_c, psi0, psi_dist, psi_lme, tau0, tau_del, tau_dist)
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
    dEq <- rE * phi * qE * (1 - qE)
    dEp <- rE * qE * phi * (1 - phi)

    mu  <- plogis(p[8] + p[9] * del_R + p[10] * dist_R)
    qR  <- plogis(p[1] + p[2] * sl_R + p[3] * del_R + p[4])
    pR  <- pmin(pmax((1 - mu) + mu * qR, 1e-12), 1 - 1e-12)
    rR  <- -w_R * (D_R / pR - (1 - D_R) / (1 - pR)) / W_tot
    dRq <- rR * mu * qR * (1 - qR)
    dRm <- rR * (qR - 1) * mu * (1 - mu)
    c(sum(dEq) + sum(dRq), sum(dEq * sl_E) + sum(dRq * sl_R),
      sum(dEq * del_E) + sum(dRq * del_R), sum(dRq),
      sum(dEp), sum(dEp * dist_E), sum(dEp * lme_E),
      sum(dRm), sum(dRm * del_R), sum(dRm * dist_R))
  }
  init4 <- if (is.null(p4_init)) c(-1.5, 0.5, 0.2, 1.5, -1.5, -0.5, 0.5, -2.0, -0.5, 0.2) else p4_init
  o4 <- optim(init4, nll4, gr4, method = "BFGS", control = list(maxit = maxit4, reltol = 1e-7))
  list(p1 = p1_res, p4 = o4$par, conv4 = o4$convergence)
}

tr_qs <- sort(unique(sq[year(r) %in% 2005:2016, q_idx]))
te_qs <- sort(unique(sq[year(r) %in% 2017:2023, q_idx]))
# Use 24 alternating quarters in train (every 2nd qtr) + 14 in test (every 2nd qtr) for speed & broad coverage
tr_qs_sub <- tr_qs[seq(1L, length(tr_qs), by = 2L)]
te_qs_sub <- te_qs[seq(1L, length(te_qs), by = 2L)]

for (tp in 1:6) {
  tp_nm <- type_names[tp]
  ht <- h13[type == tp]
  # Keep up to 120 institutions per type that have both train and test presence (or active in train)
  f_tr <- ht[q_idx %in% tr_qs_sub, .(n_q = uniqueN(q_idx), maum = mean(eqv)), by = f][n_q >= 4L][order(-maum)]
  if (nrow(f_tr) > 120L) {
    f_keep <- c(f_tr$f[1:60], sample(f_tr$f[61:nrow(f_tr)], 60L))
  } else {
    f_keep <- f_tr$f
  }
  ht <- ht[f %in% f_keep]

  # Stage-2 conviction delta_s2 strictly on 2005-2016 positive holdings
  s2_tp <- merge(ht[q_idx %in% tr_qs], sq[, .(q_idx, k, lme, lbe, op, inv, dbe, beta, tot_aum_k)], by = c("q_idx", "k"))
  s2_tp[, `:=`(y_ky = log(mv / eqv), iv_lme_ky = log(pmax(tot_aum_k - aum_per_k, 1e-6)), fq_id = .GRP), by = .(f, q_idx)]
  m_s2_tp <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2_tp, notes = FALSE, warn = FALSE)
  bs2 <- coef(m_s2_tp)
  rm(s2_tp)

  build_trans <- function(q_vec, sub_00 = 0.25) {
    chunks <- lapply(q_vec, function(qq) {
      # Need both qq and qq-1 observed for fund f
      f_cur <- unique(ht[q_idx == qq, .(f, eqv)])
      f_prv <- unique(ht[q_idx == (qq - 1L), .(f, nh_l1 = nh)])
      f_both <- merge(f_cur, f_prv, by = "f")
      if (nrow(f_both) == 0L) return(NULL)
      # 11-quarter universe up to qq-1 (predetermined!)
      u11 <- unique(ht[f %in% f_both$f & q_idx >= (qq - 11L) & q_idx <= (qq - 1L), .(f, k)])
      # Also include any new entry at qq (so D=1 is never dropped)
      h_now <- ht[q_idx == qq & f %in% f_both$f, .(f, k, D = 1L)]
      u11 <- unique(rbind(u11, h_now[, .(f, k)]))
      h_l1  <- ht[q_idx == (qq - 1L) & f %in% f_both$f, .(f, k, D_l1 = 1L)]
      u11 <- merge(u11, h_now, by = c("f", "k"), all.x = TRUE)
      u11 <- merge(u11, h_l1,  by = c("f", "k"), all.x = TRUE)
      u11[is.na(D), D := 0L]; u11[is.na(D_l1), D_l1 := 0L]
      # Join stock characteristics at qq
      sq_q <- sq[q_idx == qq, .(k, lme, lbe, op, inv, dbe, beta)]
      u11 <- merge(u11, sq_q, by = "k", all.x = FALSE)
      u11 <- merge(u11, f_both[, .(f, nh_l1)], by = "f", all.x = FALSE)
      # Universe size and lagged style centroid per fund
      u_sz <- u11[, .(N_u = .N), by = f]
      f_st <- u11[D_l1 == 1L, .(blme = mean(lme), blbe = mean(lbe), bop = mean(op), bbeta = mean(beta)), by = f]
      u11 <- merge(u11, u_sz, by = "f")
      u11 <- merge(u11, f_st, by = "f")
      u11 <- u11[N_u > nh_l1 + 5L]
      if (nrow(u11) == 0L) return(NULL)
      # Subsample (D==0 & D_l1==0) if requested
      if (sub_00 < 1.0) {
        keep <- (u11$D == 1L) | (u11$D_l1 == 1L) | (runif(nrow(u11)) < sub_00)
        u11 <- u11[keep]
        u11[, ipw := fifelse(D == 0L & D_l1 == 0L, 1.0 / sub_00, 1.0)]
      } else {
        u11[, ipw := 1.0]
      }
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
    })
    rbindlist(chunks)
  }

  tr_t <- build_trans(tr_qs_sub, sub_00 = 0.25)
  te_t <- build_trans(te_qs_sub, sub_00 = 1.00)

  iE <- which(tr_t$D_l1 == 0L); iR <- which(tr_t$D_l1 == 1L)
  fit_tp <- fit_m4_and_m1(tr_t$D[iE], tr_t$ipw[iE], tr_t$style_dist[iE], tr_t$lme_z[iE], tr_t$del[iE], tr_t$slot_logit[iE],
                          tr_t$D[iR], tr_t$ipw[iR], tr_t$style_dist[iR], tr_t$del[iR], tr_t$slot_logit[iR])
  p1 <- fit_tp$p1; p4 <- fit_tp$p4

  # Evaluate strictly OOS on 2017-2023 holdout
  jE <- which(te_t$D_l1 == 0L); jR <- which(te_t$D_l1 == 1L)
  qE1 <- pmin(pmax(plogis(p1[1] + p1[2] * te_t$slot_logit[jE] + p1[3] * te_t$del[jE]), 1e-12), 1 - 1e-12)
  qR1 <- pmin(pmax(plogis(p1[1] + p1[2] * te_t$slot_logit[jR] + p1[3] * te_t$del[jR] + p1[4]), 1e-12), 1 - 1e-12)
  ll1 <- -(sum(te_t$D[jE] * log(qE1) + (1 - te_t$D[jE]) * log(1 - qE1)) +
           sum(te_t$D[jR] * log(qR1) + (1 - te_t$D[jR]) * log(1 - qR1))) / nrow(te_t)

  phi_te <- plogis(p4[5] + p4[6] * te_t$style_dist[jE] + p4[7] * te_t$lme_z[jE])
  qE4    <- plogis(p4[1] + p4[2] * te_t$slot_logit[jE] + p4[3] * te_t$del[jE])
  pE4    <- pmin(pmax(phi_te * qE4, 1e-12), 1 - 1e-12)
  mu_te  <- plogis(p4[8] + p4[9] * te_t$del[jR] + p4[10] * te_t$style_dist[jR])
  qR4    <- plogis(p4[1] + p4[2] * te_t$slot_logit[jR] + p4[3] * te_t$del[jR] + p4[4])
  pR4    <- pmin(pmax((1 - mu_te) + mu_te * qR4, 1e-12), 1 - 1e-12)
  ll4    <- -(sum(te_t$D[jE] * log(pE4) + (1 - te_t$D[jE]) * log(1 - pE4)) +
              sum(te_t$D[jR] * log(pR4) + (1 - te_t$D[jR]) * log(1 - pR4))) / nrow(te_t)

  # Fast warm-started institution-level Bayesian bootstrap (B = 15) for SEs
  B_boot <- 15L
  f_ids_tr <- unique(tr_t$f)
  boot_mat <- matrix(NA_real_, B_boot, 4L) # mean_phi, mean_mu, c_s2, s_cost
  for (b_i in seq_len(B_boot)) {
    bw <- rexp(length(f_ids_tr), 1.0)
    names(bw) <- as.character(f_ids_tr)
    w_row <- bw[as.character(tr_t$f)]
    fb <- fit_m4_and_m1(tr_t$D[iE], tr_t$ipw[iE] * w_row[iE], tr_t$style_dist[iE], tr_t$lme_z[iE], tr_t$del[iE], tr_t$slot_logit[iE],
                        tr_t$D[iR], tr_t$ipw[iR] * w_row[iR], tr_t$style_dist[iR], tr_t$del[iR], tr_t$slot_logit[iR],
                        p4_init = p4, skip_m1 = TRUE, maxit4 = 50L)
    pb <- fb$p4
    boot_mat[b_i, 1] <- mean(plogis(pb[5] + pb[6] * te_t$style_dist[jE] + pb[7] * te_t$lme_z[jE]))
    boot_mat[b_i, 2] <- mean(plogis(pb[8] + pb[9] * te_t$del[jR] + pb[10] * te_t$style_dist[jR]))
    boot_mat[b_i, 3] <- pb[3]
    boot_mat[b_i, 4] <- pb[4]
  }
  se_b <- apply(boot_mat, 2, sd, na.rm = TRUE)

  m4_type_res[[tp]] <- data.table(
    type = tp, type_name = tp_nm,
    n_inst_tr = uniqueN(tr_t$f), N_te = nrow(te_t),
    oos_ll_m1 = ll1, oos_ll_m4 = ll4,
    ll_gain_pts = (ll1 - ll4) * nrow(te_t),
    mean_phi = mean(phi_te), se_phi = se_b[1],
    mean_mu  = mean(mu_te),  se_mu  = se_b[2],
    c_s2     = p4[3],        se_c   = se_b[3],
    s_m4     = p4[4],        se_s   = se_b[4],
    s_m1     = p1[4]
  )
  cat(sprintf("  %-12s (N_te=%7d): OOS LL M1=%.5f -> M4=%.5f (+%5.0f pts) | phi=%.1f%% (%.1f) | mu=%.1f%% (%.1f) | s: %.2f -> %.2f (SE %.2f)\n",
              tp_nm, nrow(te_t), ll1, ll4, (ll1 - ll4) * nrow(te_t),
              100 * mean(phi_te), 100 * se_b[1],
              100 * mean(mu_te),  100 * se_b[2],
              p1[4], p4[4], se_b[4]))
  rm(tr_t, te_t); gc()
}

m4_13f_tab <- rbindlist(m4_type_res)
saveRDS(list(p4_13f = p4_13f_tab, m4_13f = m4_13f_tab), p_aad("res_04_13f_scaling.rds"))
fwrite(p4_13f_tab, p_out("section52_13f_prop4.csv"))
fwrite(m4_13f_tab, p_out("section53_13f_m4.csv"))
cat(sprintf("[%.1fs] Saved res_04_13f_scaling.rds and CSVs. Done.\n", proc.time()[["elapsed"]] - t0))
