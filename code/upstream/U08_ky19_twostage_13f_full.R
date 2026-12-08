# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/02_analysis/27_ky19_twostage_13f_full.R
# Purpose: FULL-SAMPLE (1980Q1 - 2017Q4, all 152 quarters) R translation of
#          Koijen & Yogo (2019, JPE) on 13F institutions + our Stage 1 K-slot
#          membership logit and stock-level own-price elasticity comparison:
#            (1) KY19 Nonlinear GMM (with 11q zeros, beta_0 <= 0.99)
#            (2) Stage 2 Only (KY19 Linear 2SLS on positive holdings, <= 0.99)
#            (3) Two-Stage K-Slot (1-quarter dynamic, with D_{t-1})
#            (4) Two-Stage K-Slot (long-run / static, without D_{t-1})
# Output:
#   - IIA_WORK/t_ky19_twostage_13f_full.rds
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))
suppressMessages({
  library(duckdb)
  library(arrow)
  library(data.table)
  library(fixest)
})

t0_all <- proc.time()[3]
P <- p_work
setFixest_nthreads(4L)

# ---- 1. Core KY19 Estimators ------------------------------------------------
ky19_linear_2sls <- function(dt) {
  d <- dt[holding > 0]
  if (nrow(d) < 20L) return(rep(NA_real_, 7L))
  y <- d$LNrweight - d$cons
  X <- cbind(d$LNme, d$LNbe, d$profit, d$Gat, d$divA_be, d$beta, 1.0)
  Z <- cbind(d$IVme, d$LNbe, d$profit, d$Gat, d$divA_be, d$beta, 1.0)
  tryCatch(as.numeric(solve(crossprod(Z, X), crossprod(Z, y))),
           error = function(e) rep(NA_real_, 7L))
}

ky19_nonlinear_gmm <- function(dt, b_init = NULL, max_b0 = 0.99) {
  r_tilde <- dt$rweight * exp(-dt$cons)
  X <- cbind(dt$LNme, dt$LNbe, dt$profit, dt$Gat, dt$divA_be, dt$beta, 1.0)
  Z <- cbind(dt$IVme, dt$LNbe, dt$profit, dt$Gat, dt$divA_be, dt$beta, 1.0)
  n <- nrow(X)

  b <- if (is.null(b_init) || any(!is.finite(b_init))) ky19_linear_2sls(dt) else b_init
  if (any(!is.finite(b))) b <- c(0.4, 0.1, 0, 0, 0, 0, 0)
  b[1] <- pmin(pmax(b[1], -2.0), max_b0 - 0.05)

  solve_nr <- function(b_start, fix_b0 = NULL) {
    b_cur <- b_start
    if (!is.null(fix_b0)) b_cur[1] <- fix_b0
    idx <- if (is.null(fix_b0)) 1:7 else 2:7

    eval_g <- function(bv) {
      eta <- pmin(pmax(as.numeric(X %*% bv), -40), 40)
      w <- r_tilde * exp(-eta)
      g <- as.numeric(crossprod(Z[, idx, drop = FALSE], w - 1.0)) / n
      list(g = g, w = w)
    }

    cur <- eval_g(b_cur)
    obj <- sum(cur$g^2)
    for (iter in 1:40) {
      if (max(abs(cur$g)) < 1e-8) break
      J <- -crossprod(Z[, idx, drop = FALSE], X[, idx, drop = FALSE] * cur$w) / n
      step <- tryCatch(as.numeric(solve(J, -cur$g)), error = function(e) NULL)
      if (is.null(step) || any(!is.finite(step))) break
      alpha <- 1.0
      improved <- FALSE
      for (ls in 1:15) {
        b_try <- b_cur
        b_try[idx] <- b_cur[idx] + alpha * step
        nxt <- eval_g(b_try)
        nxt_obj <- sum(nxt$g^2)
        if (is.finite(nxt_obj) && nxt_obj < obj) {
          b_cur <- b_try; cur <- nxt; obj <- nxt_obj
          improved <- TRUE
          break
        }
        alpha <- alpha * 0.5
      }
      if (!improved) break
    }
    list(b = b_cur, max_g = max(abs(cur$g)))
  }

  sol <- solve_nr(b, fix_b0 = NULL)
  if (!is.finite(sol$b[1]) || sol$b[1] > max_b0) {
    sol_c <- solve_nr(b, fix_b0 = max_b0)
    if (sol_c$max_g < 1e-4) sol <- sol_c
  }
  c(sol$b, sol$max_g)
}

# ---- 2. Load Bushee Manager Types & Pure-WRDS IV (1980Q1 - 2017Q4) ----------
cat("Loading Bushee mgr_bushee.parquet & pure-WRDS iv_ky19.parquet (1980Q1 - 2017Q4)...\n")
mgr <- as.data.table(read_parquet(P("mgr_bushee.parquet")))[fq <= 231L, .(
  fdate = as.Date(fdate), mgrno = as.integer(mgrno),
  mgrid = as.integer(mgrid), type = as.integer(type), fq = as.integer(fq)
)]

iv_all <- as.data.table(read_parquet(P("iv_ky19.parquet")))
setnames(iv_all, c("fdate", "permno"), c("fq", "k"))
iv_all <- iv_all[fq <= 231L]   # 1980Q1-2017Q4 (matching Manager.dta)
iv_all[, k := as.integer(k)]

all_fq <- sort(unique(iv_all$fq)) # 80 (1980Q1) .. 231 (2017Q4)
cat(sprintf("Total KY19 quarters: %d (%d to %d)\n", length(all_fq), min(all_fq), max(all_fq)))

# ---- 3. Build unified CRSP quarter-ends & clean 13F s34 once in DuckDB ------
con <- db_connect()
dbExecute(con, "SET memory_limit='28GB'; SET threads=8;")
duckdb_register(con, "ky_mgr", mgr)

cat("Building CRSP quarter-end table (1980-2017)...\n")
db_exec(con, "
  CREATE TEMP TABLE crsp_q AS
  WITH m AS (
    SELECT permno::INT k, last_day(date) rdate, abs(prc) prc, shrout / 1000.0 shrout
    FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
    WHERE date >= '1980-01-01' AND date <= '2017-12-31'
      AND month(last_day(date)) IN (3, 6, 9, 12)
      AND prc IS NOT NULL AND shrout > 0
  ),
  n AS (
    SELECT permno::INT k, ncusip, shrcd::INT shrcd, namedt, nameendt
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')
    WHERE ncusip IS NOT NULL AND shrcd IN (10, 11, 12, 18)
  )
  SELECT (year(m.rdate) - 1960) * 4 + (month(m.rdate) // 3 - 1) AS fq,
         m.k, n.shrcd, m.prc, m.shrout
  FROM m JOIN n ON m.k = n.k AND m.rdate BETWEEN n.namedt AND n.nameendt
")
cat("CRSP quarter-end rows:", dbGetQuery(con, "SELECT count(*) FROM crsp_q")[[1]], "\n")

cat("Building clean 13F s34 table (1978-2017, ordered by fq)...\n")
db_exec(con, "
  CREATE TEMP TABLE s34_clean AS
  WITH raw AS (
    SELECT mgrno::INT mgrno, rdate,
           (year(rdate) - 1960) * 4 + (month(rdate) // 3 - 1) AS fq,
           cusip, sum(shares) / 1e6 AS shares
    FROM read_parquet('{WRDS}/tr_13f/s34/*.parquet')
    WHERE fdate = rdate AND year(rdate) BETWEEN 1978 AND 2017 AND shares > 0 AND cusip IS NOT NULL
    GROUP BY 1, 2, 3, 4
  ),
  nm AS (
    SELECT permno::INT k, ncusip, namedt, nameendt
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')
    WHERE ncusip IS NOT NULL AND shrcd IN (10, 11, 12, 18)
  )
  SELECT r.fq, m.mgrno, m.mgrid, m.type, nm.k, sum(r.shares) AS shares
  FROM raw r
  JOIN ky_mgr m ON m.mgrno = r.mgrno AND m.fq = r.fq
  JOIN nm ON nm.ncusip = r.cusip AND r.rdate BETWEEN nm.namedt AND nm.nameendt
  GROUP BY 1, 2, 3, 4, 5
  ORDER BY 1, 2, 3, 5
")
cat(sprintf("s34_clean built: %d rows (%.1fs)\n",
            dbGetQuery(con, "SELECT count(*) FROM s34_clean")[[1]], proc.time()[3] - t0_all))

# ---- 4. Quarter-by-quarter KY19 GMM + Stage 1 Logit + Stock Elasticities ----
type_labels <- c("0" = "Households", "1" = "Banks", "2" = "Insurers",
                 "3" = "InvAdvisors", "4" = "MutualFunds", "5" = "Pensions", "6" = "Other")

by_type_q_list <- list()
s1_q_list      <- list()
stk_all_list   <- list()
stk_mkt_list   <- list()
stk_mf_list    <- list()

for (idx_q in seq_along(all_fq)) {
  q <- all_fq[idx_q]
  yr <- 1960L + (q %/% 4L)
  qtr_num <- (q %% 4L) + 1L

  iv_q <- iv_all[fq == q & !is.na(IVme) & !is.na(LNme) & !is.na(LNbe) &
                 !is.na(profit) & !is.na(Gat) & !is.na(divA_be) & !is.na(beta)]
  if (nrow(iv_q) < 100L) next

  # Cross-sectional first stage for Stage 1 control function
  fs_q <- lm(LNme ~ IVme + LNbe + profit + Gat + divA_be + beta, data = iv_q)
  iv_q[, cf_v := resid(fs_q)]

  # Pull 11-quarter universe + current shares + lagged (q-1) indicator D_l1 for quarter q
  dq <- db_query(con, sprintf("
    WITH active_mgr AS (
      SELECT DISTINCT mgrno, mgrid, type FROM s34_clean WHERE fq = %d
    ),
    univ AS (
      SELECT DISTINCT am.mgrno, am.mgrid, am.type, s.k
      FROM active_mgr am
      JOIN s34_clean s ON s.fq BETWEEN %d AND %d AND s.mgrno = am.mgrno AND s.mgrid = am.mgrid
    ),
    cur AS (
      SELECT mgrno, mgrid, k, shares FROM s34_clean WHERE fq = %d
    ),
    lag1 AS (
      SELECT mgrno, mgrid, k, 1 AS D_l1 FROM s34_clean WHERE fq = %d
    ),
    cq AS (
      SELECT k, shrcd, prc, shrout FROM crsp_q WHERE fq = %d
    )
    SELECT u.mgrno, u.mgrid, u.type, u.k,
           coalesce(c.shares, 0.0) AS shares,
           coalesce(l.D_l1, 0) AS D_l1,
           cq.prc, cq.shrout, cq.shrcd
    FROM univ u
    JOIN cq ON cq.k = u.k
    LEFT JOIN cur c ON c.mgrno = u.mgrno AND c.mgrid = u.mgrid AND c.k = u.k
    LEFT JOIN lag1 l ON l.mgrno = u.mgrno AND l.mgrid = u.mgrid AND l.k = u.k
  ", q, q - 11L, q, q, q - 1L, q))

  if (nrow(dq) == 0L) next

  # Holdings.do: cap at shrout, scale if > shrout, construct residual household sector
  dq[, shares := pmin(shares, shrout)]
  tot_sh <- dq[, .(Tshares = sum(shares)), by = k]
  dq <- merge(dq, tot_sh, by = "k")
  dq[Tshares > shrout & Tshares > 0, shares := shares / Tshares * shrout]

  hh <- dq[, .(Tshares = sum(shares), prc = prc[1], shrout = shrout[1], shrcd = shrcd[1]), by = k]
  hh[, `:=`(mgrno = 0L, mgrid = 0L, type = 0L, shares = pmax(shrout - Tshares, 0.0), D_l1 = 1L)]
  dq[, Tshares := NULL]; hh[, Tshares := NULL]
  dq <- rbindlist(list(dq, hh), use.names = TRUE)

  # Merge KY19 IV.dta + cf_v
  dq <- merge(dq, iv_q, by = "k", all.x = TRUE)
  dq[, inside := (shrcd %in% c(10L, 11L)) & !is.na(LNme) & !is.na(IVme)]
  dq[, holding := prc * shares]

  mgr_aum <- dq[, .(aum = sum(holding), outaum = sum(holding * (!inside))), by = mgrno]
  mgr_aum[, small := (aum < 10) | (outaum <= 0) | (outaum >= aum)]
  dq <- merge(dq, mgr_aum, by = "mgrno")
  dq[small == TRUE, `:=`(mgrno = 0L, mgrid = 0L, type = 0L)]

  dq_hh <- dq[mgrno == 0L, .(
    mgrid = 0L, type = 0L, shares = sum(shares), holding = sum(holding), D_l1 = 1L,
    inside = inside[1], prc = prc[1], shrout = shrout[1], shrcd = shrcd[1],
    profit = profit[1], Gat = Gat[1], divA_be = divA_be[1],
    LNbe = LNbe[1], LNme = LNme[1], beta = beta[1], IVme = IVme[1], cf_v = cf_v[1]
  ), by = .(mgrno, k)]
  dq_in <- dq[mgrno > 0L, .(
    mgrno, k, mgrid, type, shares, holding, D_l1, inside, prc, shrout, shrcd,
    profit, Gat, divA_be, LNbe, LNme, beta, IVme, cf_v
  )]
  dq <- rbindlist(list(dq_in, dq_hh), use.names = TRUE)

  mgr_aum2 <- dq[, .(aum = sum(holding), outaum = sum(holding * (!inside))), by = mgrno]
  dq <- merge(dq, mgr_aum2, by = "mgrno")
  dq <- dq[inside == TRUE & outaum > 0 & aum >= 10]

  dq[, rweight := holding / outaum]
  dq[holding > 0, LNrweight := log(rweight)]
  dq[, Nholding := sum(holding > 0), by = mgrno]
  dq[, cons := mean(LNrweight, na.rm = TRUE), by = mgrno]
  dq <- dq[Nholding > 0 & is.finite(cons)]

  # KY19 Bins.ado grouping
  mgr_q <- dq[, .(aum = aum[1], Nholding = Nholding[1], type = type[1]), by = mgrno]
  mgr_q[, est_grp := NA_character_]
  mgr_q[mgrno == 0L | Nholding >= 1000L, est_grp := paste0("M_", mgrno)]

  for (tp in 1:6) {
    sub <- mgr_q[type == tp & is.na(est_grp)]
    if (nrow(sub) == 0L) next
    nbin <- max(1L, as.integer(round(sum(sub$Nholding) / 2000)))
    if (nbin == 1L) {
      mgr_q[type == tp & is.na(est_grp), est_grp := paste0("T", tp, "_B1")]
    } else {
      pos_aum <- dq[mgrno %in% sub$mgrno & holding > 0, aum]
      cuts <- unique(quantile(pos_aum, probs = seq(0, 1, length.out = nbin + 1L), na.rm = TRUE))
      if (length(cuts) <= 2L) {
        mgr_q[type == tp & is.na(est_grp), est_grp := paste0("T", tp, "_B1")]
      } else {
        b_id <- cut(sub$aum, breaks = c(-Inf, cuts[2:(length(cuts) - 1L)], Inf), labels = FALSE)
        mgr_q[type == tp & is.na(est_grp), est_grp := paste0("T", tp, "_B", b_id)]
      }
    }
  }

  dq <- merge(dq, mgr_q[, .(mgrno, est_grp)], by = "mgrno")
  grp_est <- rbindlist(lapply(unique(dq$est_grp), function(g) {
    dg <- dq[est_grp == g]
    b_lin <- ky19_linear_2sls(dg)
    b_gmm <- ky19_nonlinear_gmm(dg, b_init = b_lin, max_b0 = 0.99)
    data.table(est_grp = g, b0_lin = b_lin[1], b1_lin = b_lin[2],
               b0_gmm = b_gmm[1], b1_gmm = b_gmm[2], max_g = b_gmm[8])
  }))
  mgr_q <- merge(mgr_q, grp_est, by = "est_grp")

  by_type_q_list[[idx_q]] <- mgr_q[, .(
    fq = q, year = yr, qtr = qtr_num,
    n_mgr = .N, tot_aum = sum(aum),
    b0_gmm_aum  = weighted.mean(b0_gmm, aum, na.rm = TRUE),
    b0_gmm_ew   = mean(b0_gmm, na.rm = TRUE),
    b0_lin_aum  = weighted.mean(b0_lin, aum, na.rm = TRUE),
    lbe_gmm_aum = weighted.mean(b0_gmm + b1_gmm, aum, na.rm = TRUE),
    conv_ok     = mean(max_g < 1e-4, na.rm = TRUE)
  ), by = type]

  # Stage 1 membership logit by 13F type (dynamic w/ D_l1 & static w/o D_l1)
  dq <- merge(dq, mgr_q[, .(mgrno, b0_gmm, b0_lin)], by = "mgrno")
  dq[, `:=`(D = as.integer(holding > 0), weight = holding / aum)]
  dq[, `:=`(p_dyn = as.numeric(D), p_sta = as.numeric(D),
            alpha_m_dyn = 0.0, alpha_m_sta = 0.0)]

  s1_tp_rows <- list()
  for (tp in 1:6) {
    sub <- dq[type == tp]
    if (nrow(sub) < 100L) next
    sub[, `:=`(sD = sum(D), nD = .N), by = mgrno]
    sub_ok <- sub[sD > 0L & sD < nD]
    if (nrow(sub_ok) < 100L) next

    m_dyn <- tryCatch(
      fixest::feglm(D ~ LNme + LNbe + profit + Gat + divA_be + beta + D_l1 + cf_v | mgrno,
                    data = sub_ok, family = binomial(), notes = FALSE),
      error = function(e) NULL
    )
    m_sta <- tryCatch(
      fixest::feglm(D ~ LNme + LNbe + profit + Gat + divA_be + beta + cf_v | mgrno,
                    data = sub_ok, family = binomial(), notes = FALSE),
      error = function(e) NULL
    )
    if (is.null(m_dyn) || is.null(m_sta)) next

    a_d <- coef(m_dyn)[["LNme"]]; r_d <- coef(m_dyn)[["D_l1"]]; a_s <- coef(m_sta)[["LNme"]]
    sub_ok[, `:=`(p_d = fitted(m_dyn), p_s = fitted(m_sta))]
    dq[type == tp, `:=`(alpha_m_dyn = a_d, alpha_m_sta = a_s)]
    dq[sub_ok[, .(mgrno, k, p_d, p_s)], on = .(mgrno, k), `:=`(p_dyn = i.p_d, p_sta = i.p_s)]
    s1_tp_rows[[tp]] <- data.table(fq = q, year = yr, type = tp, n_obs = nrow(sub_ok),
                                   alpha_m_dyn = a_d, rho_dyn = r_d, alpha_m_sta = a_s)
  }
  s1_q_list[[idx_q]] <- rbindlist(s1_tp_rows)

  # Compute stock-level aggregate own-price elasticities (KY19 Eq. 15)
  dq[, b0_s2 := pmin(b0_lin, 0.99)]
  dq[, `:=`(pq_dyn = p_dyn * (1.0 - p_dyn), pq_sta = p_sta * (1.0 - p_sta))]
  dq[, `:=`(sum_pq_dyn = sum(pq_dyn), sum_pq_sta = sum(pq_sta)), by = mgrno]
  dq[, `:=`(
    s_dyn = fifelse(sum_pq_dyn > 1e-12, pq_dyn / sum_pq_dyn, 0.0),
    s_sta = fifelse(sum_pq_sta > 1e-12, pq_sta / sum_pq_sta, 0.0)
  )]
  dq[, `:=`(
    el_ky_gmm = 1.0 - b0_gmm * (1.0 - weight),
    el_stage2 = 1.0 - b0_s2  * (1.0 - weight),
    ext_dyn   = alpha_m_dyn * (1.0 - p_dyn) * (1.0 - s_dyn),
    ext_sta   = alpha_m_sta * (1.0 - p_sta) * (1.0 - s_sta)
  )]
  dq[, `:=`(el_2s_dyn = el_stage2 - ext_dyn, el_2s_sta = el_stage2 - ext_sta)]

  # 13F All Institutions
  stk_all <- dq[mgrno > 0L & holding > 0, .(
    fq = q, year = yr, tot_dol = sum(holding),
    E_ky_gmm = sum(holding * el_ky_gmm) / sum(holding),
    E_stage2 = sum(holding * el_stage2) / sum(holding),
    E_2s_dyn = sum(holding * el_2s_dyn) / sum(holding),
    E_2s_sta = sum(holding * el_2s_sta) / sum(holding)
  ), by = k]
  stk_all_list[[idx_q]] <- stk_all

  # 13F Mutual Fund Families (type == 4)
  stk_mf_list[[idx_q]] <- dq[type == 4L & holding > 0, .(
    fq = q, year = yr, tot_dol = sum(holding),
    E_ky_gmm = sum(holding * el_ky_gmm) / sum(holding),
    E_stage2 = sum(holding * el_stage2) / sum(holding),
    E_2s_dyn = sum(holding * el_2s_dyn) / sum(holding),
    E_2s_sta = sum(holding * el_2s_sta) / sum(holding)
  ), by = k]

  # 13F + Households (Full Market)
  stk_mkt_list[[idx_q]] <- dq[holding > 0, .(
    fq = q, year = yr, tot_dol = sum(holding),
    E_ky_gmm = sum(holding * el_ky_gmm) / sum(holding),
    E_stage2 = sum(holding * el_stage2) / sum(holding),
    E_2s_dyn = sum(holding * el_2s_dyn) / sum(holding),
    E_2s_sta = sum(holding * el_2s_sta) / sum(holding)
  ), by = k]

  if (idx_q %% 20L == 0L || idx_q == length(all_fq)) {
    cat(sprintf("  [%3d/%d] %dQ%d done (%.1fs) | 13F med E_ky=%.3f, E_s2=%.3f, E_2s1q=%.3f, E_2sLR=%.3f\n",
                idx_q, length(all_fq), yr, qtr_num, proc.time()[3] - t0_all,
                median(stk_all$E_ky_gmm, na.rm = TRUE),
                median(stk_all$E_stage2, na.rm = TRUE),
                median(stk_all$E_2s_dyn, na.rm = TRUE),
                median(stk_all$E_2s_sta, na.rm = TRUE)))
  }
}

dbDisconnect(con, shutdown = TRUE)

by_type_q <- rbindlist(by_type_q_list)
by_type_q[, type_name := type_labels[as.character(type)]]
s1_q      <- rbindlist(s1_q_list)
s1_q[, type_name := type_labels[as.character(type)]]
stk_all   <- rbindlist(stk_all_list)
stk_mkt   <- rbindlist(stk_mkt_list)
stk_mf    <- rbindlist(stk_mf_list)

summ_el <- function(dt, label, yr_min, yr_max) {
  d <- dt[year >= yr_min & year <= yr_max]
  data.table(
    dataset = label, sample = sprintf("%d-%d", yr_min, yr_max),
    n_stk_q = nrow(d), n_qtrs = uniqueN(d$fq),
    KY19_GMM_med = median(d$E_ky_gmm, na.rm = TRUE), KY19_GMM_mean = mean(d$E_ky_gmm, na.rm = TRUE),
    Stage2_med   = median(d$E_stage2, na.rm = TRUE), Stage2_mean   = mean(d$E_stage2, na.rm = TRUE),
    TwoStg_1q_med = median(d$E_2s_dyn, na.rm = TRUE), TwoStg_1q_mean = mean(d$E_2s_dyn, na.rm = TRUE),
    TwoStg_LR_med = median(d$E_2s_sta, na.rm = TRUE), TwoStg_LR_mean = mean(d$E_2s_sta, na.rm = TRUE),
    pct_1q_vs_s2 = 100 * (median(d$E_2s_dyn, na.rm = TRUE) / median(d$E_stage2, na.rm = TRUE) - 1),
    pct_LR_vs_s2 = 100 * (median(d$E_2s_sta, na.rm = TRUE) / median(d$E_stage2, na.rm = TRUE) - 1)
  )
}

comp_13f <- rbindlist(list(
  summ_el(stk_all, "13F All Institutions",     1980L, 2017L),
  summ_el(stk_mkt, "13F + Households (Market)",1980L, 2017L),
  summ_el(stk_mf,  "13F Mutual Fund Families", 1980L, 2017L),
  summ_el(stk_all, "13F All Institutions",     2003L, 2017L),
  summ_el(stk_mkt, "13F + Households (Market)",2003L, 2017L),
  summ_el(stk_mf,  "13F Mutual Fund Families", 2003L, 2017L)
))

s1_summary_full <- s1_q[, .(
  n_qtrs = .N, tot_obs = sum(n_obs),
  alpha_m_dyn_mean = mean(alpha_m_dyn, na.rm = TRUE),
  rho_dyn_mean     = mean(rho_dyn, na.rm = TRUE),
  alpha_m_sta_mean = mean(alpha_m_sta, na.rm = TRUE)
), by = .(type, type_name)][order(type)]

s1_summary_0317 <- s1_q[year >= 2003L, .(
  n_qtrs = .N, tot_obs = sum(n_obs),
  alpha_m_dyn_mean = mean(alpha_m_dyn, na.rm = TRUE),
  rho_dyn_mean     = mean(rho_dyn, na.rm = TRUE),
  alpha_m_sta_mean = mean(alpha_m_sta, na.rm = TRUE)
), by = .(type, type_name)][order(type)]

cat("\n=== 13F FULL-SAMPLE STAGE 1 (1980-2017) ===\n"); print(s1_summary_full)
cat("\n=== 13F OVERLAP-SAMPLE STAGE 1 (2003-2017) ===\n"); print(s1_summary_0317)
cat("\n=== 13F FULL-SAMPLE & 2003-2017 ELASTICITIES ===\n"); print(comp_13f)

out <- list(
  by_type_q       = by_type_q,
  s1_q            = s1_q,
  s1_summary_full = s1_summary_full,
  s1_summary_0317 = s1_summary_0317,
  comp_13f        = comp_13f,
  stk_all_q_med   = stk_all[, .(E_ky_gmm = median(E_ky_gmm), E_stage2 = median(E_stage2),
                                E_2s_dyn = median(E_2s_dyn), E_2s_sta = median(E_2s_sta)), by = .(fq, year)],
  stk_mkt_q_med   = stk_mkt[, .(E_ky_gmm = median(E_ky_gmm), E_stage2 = median(E_stage2),
                                E_2s_dyn = median(E_2s_dyn), E_2s_sta = median(E_2s_sta)), by = .(fq, year)],
  stk_mf_q_med    = stk_mf[,  .(E_ky_gmm = median(E_ky_gmm), E_stage2 = median(E_stage2),
                                E_2s_dyn = median(E_2s_dyn), E_2s_sta = median(E_2s_sta)), by = .(fq, year)]
)
saveRDS(out, P("t_ky19_twostage_13f_full.rds"))
cat(sprintf("\nSaved %s (%.1fs)\n", P("t_ky19_twostage_13f_full.rds"), proc.time()[3] - t0_all))
