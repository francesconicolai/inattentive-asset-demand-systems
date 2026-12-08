# ==============================================================================
# Asset Diversion and IIA - Replication Package
# Author: Francesco Nicolai
# Script: code/02_analysis/25_ky19_replication_and_mf.R
# Purpose: R translation of Koijen and Yogo (2019, JPE) estimation pipeline
#          (Holdings.do, Data0.do, Bins.ado, Data1.do, Nonlinear GMM & Linear
#          2SLS) and verification on:
#            (1) 13F institutions (1985-2017): reproduces KY19 Fig. 2 (Vanguard
#                index fund) and Fig. 3 (AUM-weighted beta_0 by investor type);
#            (2) CRSP active US equity mutual funds (2005-2017): applies the
#                exact KY19 nonlinear GMM (with 11q zeros) and linear 2SLS
#                (positive holdings only) to active mutual funds and bridges
#                KY19's 13F mutual-fund estimate to our Stage 2 estimate.
# Inputs:
#   - WRDS tr_13f/s34, crsp_a_stock/msf, crsp_a_stock/msenames
#   - IIA_WORK/mgr_bushee.parquet (U06c), IIA_WORK/iv_ky19.parquet (U06b)
#   - IIA_WORK/iia.duckdb, IIA_WORK/fattr.parquet
# Output:
#   - IIA_WORK/t_ky19_replication_and_mf.rds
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

# ---- 1. Core KY19 Estimators (R translation of KY19 Stata Estimation) -------

# Linear 2SLS on strictly positive holdings (KY19 Appendix F / log-linear IV):
#   LNrweight - cons = b0 * LNme + b1' * x + bK + log(eps)
#   instrumenting LNme with IVme.
ky19_linear_2sls <- function(dt, pos_col = "holding") {
  d <- dt[get(pos_col) > 0]
  if (nrow(d) < 20L) return(rep(NA_real_, 7L))
  y <- d$LNrweight - d$cons
  X <- cbind(d$LNme, d$LNbe, d$profit, d$Gat, d$divA_be, d$beta, 1.0)
  Z <- cbind(d$IVme, d$LNbe, d$profit, d$Gat, d$divA_be, d$beta, 1.0)
  tryCatch(as.numeric(solve(crossprod(Z, X), crossprod(Z, y))),
           error = function(e) rep(NA_real_, 7L))
}

# Exact KY19 Nonlinear GMM in levels including zero holdings in 11q universe:
#   E[(rweight * exp(-cons - b0 * LNme - b1' * x - bK) - 1) * Z] = 0
#   with Z = (IVme, LNbe, profit, Gat, divA_be, beta, 1)' and constraint b0 <= max_b0
#   (KY19 Assumption 2: b0 < 1, ensuring downward-sloping demand & unique equilibrium).
# Solved via damped Newton-Raphson with analytical Jacobian; if unconstrained root
# exceeds max_b0, fixes b0 = max_b0 and solves the remaining 6 moment conditions.
ky19_nonlinear_gmm <- function(dt, pos_col = "holding", b_init = NULL, max_b0 = 0.99) {
  r_tilde <- dt$rweight * exp(-dt$cons)
  X <- cbind(dt$LNme, dt$LNbe, dt$profit, dt$Gat, dt$divA_be, dt$beta, 1.0)
  Z <- cbind(dt$IVme, dt$LNbe, dt$profit, dt$Gat, dt$divA_be, dt$beta, 1.0)
  n <- nrow(X)

  b <- if (is.null(b_init) || any(!is.finite(b_init))) {
    ky19_linear_2sls(dt, pos_col = pos_col)
  } else {
    b_init
  }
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

# ---- 2. Part A: 13F Replication (1985Q4 - 2017Q4) ---------------------------
cat("=== PART A: 13F Replication of Koijen & Yogo (2019) ===\n")
bench_years_13f <- c(1985L, 1990L, 1995L, 2000L, 2005L, 2010L, 2015L, 2017L)
bench_dates_13f <- as.Date(sprintf("%d-12-31", bench_years_13f))
bench_tq_13f    <- (bench_years_13f - 1960L) * 4L + 3L

mgr <- as.data.table(read_parquet(P("mgr_bushee.parquet")))[, .(
  fdate = as.Date(fdate), mgrno = as.integer(mgrno),
  mgrid = as.integer(mgrid), type = as.integer(type), fq = as.integer(fq)
)]

iv_all <- as.data.table(read_parquet(P("iv_ky19.parquet")))
setnames(iv_all, "fdate", "fq")
iv_all[, permno := as.integer(permno)]
iv_13f <- iv_all[fq %in% bench_tq_13f]

con <- db_connect()
duckdb_register(con, "ky_mgr", mgr)
date_list <- paste(sprintf("'%s'", as.character(bench_dates_13f)), collapse = ",")

db_exec(con, sprintf("
  CREATE TEMP TABLE crsp_q AS
  WITH m AS (
    SELECT permno::INT permno, last_day(date) rdate, abs(prc) prc, shrout / 1000.0 shrout
    FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
    WHERE last_day(date) IN (%s) AND prc IS NOT NULL AND shrout > 0
  ),
  n AS (
    SELECT permno::INT permno, ncusip, shrcd::INT shrcd, namedt, nameendt
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')
    WHERE ncusip IS NOT NULL AND shrcd IN (10, 11, 12, 18)
  )
  SELECT m.permno, m.rdate,
         (year(m.rdate) - 1960) * 4 + (month(m.rdate) // 3 - 1) AS fq,
         n.ncusip, n.shrcd, m.prc, m.shrout
  FROM m JOIN n ON m.permno = n.permno AND m.rdate BETWEEN n.namedt AND n.nameendt
", date_list))

lb_dt <- rbindlist(lapply(bench_tq_13f, function(q) data.table(target_fq = q, lb_fq = (q - 11L):q)))
duckdb_register(con, "lb_map", lb_dt)

db_exec(con, sprintf("
  CREATE TEMP TABLE s34_clean AS
  WITH raw AS (
    SELECT mgrno::INT mgrno, rdate,
           (year(rdate) - 1960) * 4 + (month(rdate) // 3 - 1) AS fq,
           cusip, sum(shares) / 1e6 AS shares
    FROM read_parquet('{WRDS}/tr_13f/s34/*.parquet')
    WHERE fdate = rdate AND year(rdate) BETWEEN %d AND %d AND shares > 0 AND cusip IS NOT NULL
    GROUP BY 1, 2, 3, 4
  ),
  nm AS (
    SELECT permno::INT permno, ncusip, namedt, nameendt
    FROM read_parquet('{WRDS}/crsp_a_stock/msenames/*.parquet')
    WHERE ncusip IS NOT NULL AND shrcd IN (10, 11, 12, 18)
  )
  SELECT r.fq, m.mgrno, m.mgrid, m.type, nm.permno, sum(r.shares) AS shares
  FROM raw r
  JOIN ky_mgr m ON m.mgrno = r.mgrno AND m.fq = r.fq
  JOIN nm ON nm.ncusip = r.cusip AND r.rdate BETWEEN nm.namedt AND nm.nameendt
  WHERE r.fq IN (SELECT DISTINCT lb_fq FROM lb_map)
  GROUP BY 1, 2, 3, 4, 5
", min(bench_years_13f) - 3L, max(bench_years_13f)))

panel <- db_query(con, "
  WITH active_mgr AS (
    SELECT DISTINCT fq AS target_fq, mgrno, mgrid, type
    FROM s34_clean WHERE fq IN (SELECT DISTINCT target_fq FROM lb_map)
  ),
  univ AS (
    SELECT DISTINCT lm.target_fq, am.mgrno, am.mgrid, am.type, s.permno
    FROM active_mgr am
    JOIN lb_map lm ON lm.target_fq = am.target_fq
    JOIN s34_clean s ON s.fq = lm.lb_fq AND s.mgrno = am.mgrno AND s.mgrid = am.mgrid
  ),
  cur AS (
    SELECT fq AS target_fq, mgrno, mgrid, permno, shares
    FROM s34_clean WHERE fq IN (SELECT DISTINCT target_fq FROM lb_map)
  )
  SELECT u.target_fq AS fq, u.mgrno, u.mgrid, u.type, u.permno,
         coalesce(c.shares, 0.0) AS shares, q.prc, q.shrout, q.shrcd
  FROM univ u
  JOIN crsp_q q ON q.fq = u.target_fq AND q.permno = u.permno
  LEFT JOIN cur c ON c.target_fq = u.target_fq AND c.mgrno = u.mgrno
                 AND c.mgrid = u.mgrid AND c.permno = u.permno
")
dbDisconnect(con, shutdown = TRUE)

# Holdings.do + Data0.do: cap shares, scale > shrout, construct residual household sector
panel[, shares := pmin(shares, shrout)]
tot_sh <- panel[, .(Tshares = sum(shares)), by = .(fq, permno)]
panel <- merge(panel, tot_sh, by = c("fq", "permno"))
panel[Tshares > shrout & Tshares > 0, shares := shares / Tshares * shrout]

hh <- panel[, .(Tshares = sum(shares), prc = prc[1], shrout = shrout[1], shrcd = shrcd[1]), by = .(fq, permno)]
hh[, `:=`(mgrno = 0L, mgrid = 0L, type = 0L, shares = pmax(shrout - Tshares, 0.0))]
panel[, Tshares := NULL]; hh[, Tshares := NULL]
panel <- rbindlist(list(panel, hh), use.names = TRUE)

panel <- merge(panel, iv_13f, by = c("fq", "permno"), all.x = TRUE)
panel[, inside := (shrcd %in% c(10L, 11L)) & !is.na(profit) & !is.na(Gat) &
                  !is.na(divA_be) & !is.na(LNbe) & !is.na(beta) & !is.na(LNme)]
panel[, holding := prc * shares]

mgr_aum <- panel[, .(aum = sum(holding), outaum = sum(holding * (!inside))), by = .(fq, mgrno)]
mgr_aum[, small := (aum < 10) | (outaum <= 0) | (outaum >= aum)]
panel <- merge(panel, mgr_aum, by = c("fq", "mgrno"))
panel[small == TRUE, `:=`(mgrno = 0L, mgrid = 0L, type = 0L)]

panel_hh <- panel[mgrno == 0L, .(
  mgrid = 0L, type = 0L, shares = sum(shares), holding = sum(holding),
  inside = inside[1], prc = prc[1], shrout = shrout[1], shrcd = shrcd[1],
  profit = profit[1], Gat = Gat[1], divA_be = divA_be[1],
  LNbe = LNbe[1], LNme = LNme[1], beta = beta[1], IVme = IVme[1]
), by = .(fq, mgrno, permno)]
panel_inst <- panel[mgrno > 0L, .(
  fq, mgrno, permno, mgrid, type, shares, holding, inside, prc, shrout, shrcd,
  profit, Gat, divA_be, LNbe, LNme, beta, IVme
)]
panel <- rbindlist(list(panel_inst, panel_hh), use.names = TRUE)
rm(panel_inst, panel_hh); gc()

mgr_aum2 <- panel[, .(aum = sum(holding), outaum = sum(holding * (!inside))), by = .(fq, mgrno)]
panel <- merge(panel, mgr_aum2, by = c("fq", "mgrno"))
panel <- panel[inside == TRUE & !is.na(IVme) & outaum > 0 & aum >= 10]
panel[, rweight := holding / outaum]
panel[holding > 0, LNrweight := log(rweight)]
panel[, Nholding := sum(holding > 0), by = .(fq, mgrno)]
panel[, cons := mean(LNrweight, na.rm = TRUE), by = .(fq, mgrno)]
panel <- panel[Nholding > 0 & is.finite(cons)]

# Test 1: Hypothetical Vanguard Index Fund (KY19 Figure 2)
fig2_vanguard <- rbindlist(lapply(bench_tq_13f[bench_tq_13f >= 148L], function(q) {
  d <- copy(panel[fq == q & mgrno == 90457L])
  if (nrow(d) < 500L) return(NULL)
  d[, rweight := exp(LNme - mean(LNme))]
  d[, LNrweight := log(rweight)]
  d[, cons := mean(LNrweight)]
  b <- ky19_nonlinear_gmm(d, pos_col = "holding", max_b0 = 1.5)
  data.table(year = 1960L + (q %/% 4L), N = nrow(d),
             beta_m2b = b[1], beta_lbe = b[1] + b[2],
             beta_op = b[3], beta_inv = b[4], beta_div = b[5], beta_beta = b[6])
}))

# Test 2: Full 13F Bins.ado + Nonlinear GMM vs Linear 2SLS
res_13f_list <- lapply(bench_tq_13f, function(q) {
  yr <- 1960L + (q %/% 4L)
  dq <- panel[fq == q]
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
    b_lin <- ky19_linear_2sls(dg, pos_col = "holding")
    b_gmm <- ky19_nonlinear_gmm(dg, pos_col = "holding", b_init = b_lin, max_b0 = 0.99)
    data.table(est_grp = g, b0_lin = b_lin[1], b1_lin = b_lin[2],
               b0_gmm = b_gmm[1], b1_gmm = b_gmm[2], max_g = b_gmm[8])
  }))
  out <- merge(mgr_q, grp_est, by = "est_grp")
  out[, `:=`(fq = q, year = yr)]
  out
})
res_13f <- rbindlist(res_13f_list)
type_labels <- c("0" = "Households", "1" = "Banks", "2" = "Insurers",
                 "3" = "InvAdvisors", "4" = "MutualFunds", "5" = "Pensions", "6" = "Other")
res_13f[, type_name := type_labels[as.character(type)]]

summary_13f_0517 <- res_13f[year >= 2005L, .(
  n_mgr_q     = .N,
  b0_gmm_aum  = weighted.mean(b0_gmm, aum, na.rm = TRUE),
  b0_gmm_ew   = mean(b0_gmm, na.rm = TRUE),
  b0_lin_aum  = weighted.mean(b0_lin, aum, na.rm = TRUE),
  b0_lin_ew   = mean(b0_lin, na.rm = TRUE),
  lbe_gmm_aum = weighted.mean(b0_gmm + b1_gmm, aum, na.rm = TRUE),
  conv_ok_pct = 100 * mean(max_g < 1e-4, na.rm = TRUE)
), by = .(type, type_name)][order(type)]

rm(panel); gc()

# ---- 3. Part B: Apply Exact KY19 Estimator to CRSP Active Mutual Funds ------
cat("\n=== PART B: Exact KY19 Estimator on CRSP Active Mutual Funds (2005-2017) ===\n")
bench_years_mf <- c(2005L, 2008L, 2010L, 2012L, 2015L, 2017L)
bench_tq_mf    <- (bench_years_mf - 1960L) * 4L + 3L
iv_mf <- copy(iv_all[fq %in% bench_tq_mf])
setnames(iv_mf, "permno", "k")

con_mf <- db_connect("iia.duckdb", read_only = TRUE)
fr_q <- db_query(con_mf, sprintf("
  SELECT q.f::BIGINT AS f, CAST(q.r AS DATE) AS qtr, q.eqv, fr.nh,
         t.tna * 1e6 AS tna_d, fa.lipper AS lip
  FROM qfr q JOIN fr ON fr.f = q.f AND fr.r = q.r
  LEFT JOIN tna t ON t.f = q.f AND last_day(t.d) = q.r
  LEFT JOIN read_parquet('%s') fa ON fa.f = q.f
  WHERE q.r >= '2002-03-31' AND q.r <= '2017-12-31' AND fr.nh >= 15
", P("fattr.parquet")))
hq <- db_query(con_mf, "
  SELECT h.f::BIGINT AS f, CAST(h.r AS DATE) AS qtr, h.k::INT AS k, h.mv
  FROM h JOIN qfr q ON q.f = h.f AND q.r = h.r
  WHERE q.r >= '2002-03-31' AND q.r <= '2017-12-31' AND h.mv > 0
")
dbDisconnect(con_mf, shutdown = TRUE)

hq[, fq := (as.integer(format(qtr, "%Y")) - 1960L) * 4L + (as.integer(format(qtr, "%m")) %/% 3L - 1L)]
fr_q[, fq := (as.integer(format(qtr, "%Y")) - 1960L) * 4L + (as.integer(format(qtr, "%m")) %/% 3L - 1L)]
fr_q[, eq_to_tna := eqv / tna_d]
fr_q[, A_f := fifelse(!is.na(tna_d) & eq_to_tna >= 0.50 & eq_to_tna <= 1.05,
                      pmax(tna_d, eqv / 0.99), eqv / 0.934)]
fr_q[, lip_grp := fifelse(is.na(lip) | lip == "", "OTHER", lip)]

res_mf_list <- list()
pooled_pos_list <- list()

for (q in bench_tq_mf) {
  yr <- 1960L + (q %/% 4L)
  iv_q <- iv_mf[fq == q & !is.na(IVme) & !is.na(LNme) & !is.na(LNbe) &
                !is.na(profit) & !is.na(Gat) & !is.na(divA_be) & !is.na(beta)]
  fq_cur <- fr_q[fq == q & A_f >= 10e6]
  u_q <- unique(hq[fq >= (q - 11L) & fq <= q & f %in% fq_cur$f, .(f, k)])
  cur_h <- hq[fq == q & f %in% fq_cur$f, .(f, k, mv)]

  dq <- merge(u_q, cur_h, by = c("f", "k"), all.x = TRUE)
  dq[is.na(mv), mv := 0.0]
  dq <- merge(dq, iv_q, by = "k")
  dq <- merge(dq, fq_cur[, .(f, A_f, lip_grp)], by = "f")

  in_aum <- dq[, .(in_mv = sum(mv), Nholding = sum(mv > 0), Nuniv = .N), by = f]
  dq <- merge(dq, in_aum, by = "f")
  dq[, outaum := A_f - in_mv]
  dq <- dq[outaum > 0 & Nholding >= 15L]

  dq[, rweight := mv / outaum]
  dq[mv > 0, LNrweight := log(rweight)]
  dq[, cons := mean(LNrweight, na.rm = TRUE), by = f]
  dq <- dq[is.finite(cons)]

  pooled_pos_list[[length(pooled_pos_list) + 1L]] <- dq[mv > 0, .(
    fq = q, f, k, A_f, LNrweight, cons, LNme, IVme, LNbe, profit, Gat, divA_be, beta
  )]

  fm <- dq[, .(A_f = A_f[1], Nholding = Nholding[1], Nuniv = Nuniv[1], lip_grp = lip_grp[1]), by = f]
  fm[, est_grp := NA_character_]
  fm[Nholding >= 1000L, est_grp := paste0("F_", f)]

  lip_cnt <- fm[is.na(est_grp), .(tot_pos = sum(Nholding)), by = lip_grp]
  small_lips <- lip_cnt[tot_pos < 2000L, lip_grp]
  fm[, lip_bin := fifelse(lip_grp %in% small_lips, "OTHER_SMALL", lip_grp)]

  for (lb in unique(fm[is.na(est_grp), lip_bin])) {
    sub <- fm[lip_bin == lb & is.na(est_grp)]
    nbin <- max(1L, as.integer(round(sum(sub$Nholding) / 2000)))
    if (nbin == 1L) {
      fm[lip_bin == lb & is.na(est_grp), est_grp := paste0("L_", lb, "_B1")]
    } else {
      pos_aum <- dq[f %in% sub$f & mv > 0, A_f]
      cuts <- unique(quantile(pos_aum, probs = seq(0, 1, length.out = nbin + 1L), na.rm = TRUE))
      if (length(cuts) <= 2L) {
        fm[lip_bin == lb & is.na(est_grp), est_grp := paste0("L_", lb, "_B1")]
      } else {
        b_id <- cut(sub$A_f, breaks = c(-Inf, cuts[2:(length(cuts) - 1L)], Inf), labels = FALSE)
        fm[lip_bin == lb & is.na(est_grp), est_grp := paste0("L_", lb, "_B", b_id)]
      }
    }
  }

  dq <- merge(dq, fm[, .(f, est_grp)], by = "f")
  grp_est <- rbindlist(lapply(unique(dq$est_grp), function(g) {
    dg <- dq[est_grp == g]
    b_lin <- ky19_linear_2sls(dg, pos_col = "mv")
    b_gmm <- ky19_nonlinear_gmm(dg, pos_col = "mv", b_init = b_lin, max_b0 = 0.99)
    data.table(est_grp = g, b0_lin = b_lin[1], b1_lin = b_lin[2],
               b0_gmm = b_gmm[1], b1_gmm = b_gmm[2], max_g = b_gmm[8])
  }))
  fm <- merge(fm, grp_est, by = "est_grp")
  fm[, `:=`(fq = q, year = yr)]
  res_mf_list[[length(res_mf_list) + 1L]] <- fm
}

res_mf <- rbindlist(res_mf_list)
res_mf[, aum_q := cut(A_f, breaks = quantile(A_f, probs = seq(0, 1, 0.2), na.rm = TRUE),
                      include.lowest = TRUE, labels = 1:5), by = year]

summary_mf_overall <- res_mf[, .(
  n_fq         = .N,
  b0_gmm_aum   = weighted.mean(b0_gmm, A_f, na.rm = TRUE),
  b0_gmm_ew    = mean(b0_gmm, na.rm = TRUE),
  b0_gmm_med   = median(b0_gmm, na.rm = TRUE),
  b0_lin_aum   = weighted.mean(b0_lin, A_f, na.rm = TRUE),
  b0_lin_ew    = mean(b0_lin, na.rm = TRUE),
  elas_gmm_aum = 1 - weighted.mean(b0_gmm, A_f, na.rm = TRUE),
  elas_gmm_ew  = 1 - mean(b0_gmm, na.rm = TRUE),
  elas_lin_aum = 1 - weighted.mean(b0_lin, A_f, na.rm = TRUE),
  elas_lin_ew  = 1 - mean(b0_lin, na.rm = TRUE),
  conv_ok_pct  = 100 * mean(max_g < 1e-4, na.rm = TRUE)
)]

summary_mf_aumq <- res_mf[, .(
  n_fq       = .N,
  med_aum_M  = as.numeric(median(A_f)) / 1e6,
  med_nh     = as.numeric(median(Nholding)),
  med_nuniv  = as.numeric(median(Nuniv)),
  b0_gmm_aum = weighted.mean(b0_gmm, A_f, na.rm = TRUE),
  b0_lin_aum = weighted.mean(b0_lin, A_f, na.rm = TRUE),
  elas_gmm   = 1 - weighted.mean(b0_gmm, A_f, na.rm = TRUE),
  elas_lin   = 1 - weighted.mean(b0_lin, A_f, na.rm = TRUE)
), by = aum_q][order(aum_q)]

# Pooled Stage-2 2SLS on positive holdings (same 6 benchmark quarters & KY19 IV.dta)
ppos <- rbindlist(pooled_pos_list)
ppos[, fq_id := .GRP, by = .(fq, f)]
m_pool_ew  <- feols(LNrweight ~ LNbe + profit + Gat + divA_be + beta | fq_id | LNme ~ IVme,
                    data = ppos, cluster = ~k)
m_pool_aum <- feols(LNrweight ~ LNbe + profit + Gat + divA_be + beta | fq_id | LNme ~ IVme,
                    data = ppos, weights = ~A_f, cluster = ~k)

summary_pooled <- data.table(
  weighting = c("Equal-weighted", "AUM-weighted"),
  N_pos     = nrow(ppos),
  b0        = c(coef(m_pool_ew)[["fit_LNme"]], coef(m_pool_aum)[["fit_LNme"]]),
  se        = c(se(m_pool_ew)[["fit_LNme"]], se(m_pool_aum)[["fit_LNme"]]),
  elas      = c(1 - coef(m_pool_ew)[["fit_LNme"]], 1 - coef(m_pool_aum)[["fit_LNme"]])
)

out <- list(
  fig2_vanguard      = fig2_vanguard,
  res_13f            = res_13f,
  summary_13f_0517   = summary_13f_0517,
  res_mf             = res_mf,
  summary_mf_overall = summary_mf_overall,
  summary_mf_aumq    = summary_mf_aumq,
  summary_pooled     = summary_pooled
)
saveRDS(out, P("t_ky19_replication_and_mf.rds"))

cat("\n--- KY19 13F (2005-2017) ---\n"); print(summary_13f_0517)
cat("\n--- CRSP Active MFs (2005-2017): KY19 GMM vs Lin2SLS ---\n"); print(summary_mf_overall)
cat("\n--- CRSP Active MFs by AUM Quintile ---\n"); print(summary_mf_aumq)
cat("\n--- Pooled Stage-2 2SLS (same 6 quarters, KY19 IV.dta) ---\n"); print(summary_pooled)
cat(sprintf("\nSaved %s (%.1fs)\n", P("t_ky19_replication_and_mf.rds"), proc.time()[3] - t0_all))
