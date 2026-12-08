# ==============================================================================
# Attentive Asset Demand - shared helpers for the cash-merger exhibits
# File: code/analysis/_cash_merger_base.R
# Used by: T04_ex2.R (Table 4), T05_ex3.R (Table 5), T11_core_rob.R (Table 11).
# Source AFTER _common.R.
#
# Purpose: one definition of the 100%-cash-merger fund-deal sample shared by the
#   three exhibits (the old scripts 01b, 01c, 01e and 20 each copied the same
#   SQL block), plus the holdings and standardised characteristics that 01c/01e
#   used for core/peripheral classification.
#
# Inputs (read-only, unsampled): IIA_WORK/iia.duckdb tables fea, ev, h;
#   IIA_WORK/flows2.parquet; IN$mf_fq (B01, post Sammon-Shim passive screen);
#   IN$stock_q (B01 demand_stock_q).
#
# Fund universe (CHANGE vs old scripts). The old scripts used every fund in
#   iia.fea with 20 <= nh0 <= 100: all CRSP MF portfolios in the upstream event
#   panel, with NO fund sampling (they never touched the 327-fund kslot draw) but
#   also WITHOUT the active-equity (qfr) restriction and WITHOUT the Sammon-Shim
#   passive screen used in B01. To make the event exhibits consistent with B01,
#   a fund-deal is now kept only if the fund appears in IN$mf_fq (active domestic
#   equity, passive screen applied) in the calendar year of r0 (rule "fy"; the
#   passive screen of B01 is defined at the fund-year level). mf_fq ends in
#   2023Q4, so deals with r0 in 2024 use the fund's 2023 status. Alternative rule
#   "fq": the quarter-end on or before r0 must itself be an mf_fq fund-quarter
#   (stricter; drops funds whose qfr record is missing at that quarter-end).
#   Lipper codes are NOT required (old design did not require them).
# Event exclusions and bands kept from the old design: fea.eqv0 > 0,
#   20 <= nh0 <= 100, flows2 non-missing, 1% two-sided tail screens on dN, n_ent,
#   n_oth_ex and flow2 (computed AFTER the universe filter).
# ==============================================================================

CM_NH_LO <- 20L
CM_NH_HI <- 100L
CM_UNIV_RULE <- "fy"      # "fy" (default) or "fq"; see header
CM_MF_LAST_YEAR <- 2023L

cm_q_cut <- function(v, a = 0.01) {
  q <- quantile(v, c(a, 1 - a), na.rm = TRUE)
  !is.na(v) & v >= q[1] & v <= q[2]
}
cm_winsor_z <- function(x) {
  q <- quantile(x, c(0.01, 0.99), na.rm = TRUE)
  xw <- pmin(pmax(x, q[1]), q[2])
  s <- sd(xw, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  z <- (xw - mean(xw, na.rm = TRUE)) / s
  z[is.na(z)] <- 0      # old design: missing characteristic -> cross-sectional mean
  z
}

# Fund universe tables from B01
cm_universe <- function() {
  fq <- rd(IN$mf_fq, c("f", "qtr"))
  fq[, qtr := as.IDate(qtr)]
  list(fy = unique(fq[, .(f = as.numeric(f), yr = year(qtr))]),
       fq = unique(fq[, .(f = as.numeric(f), qtr)]))
}

# Fund-deal counts around each cash merger (port of the SQL block in 01b/01c/01e/20).
# Returns cnt with eid, f, r0, r1, j, eqv0, wj, nh0_ex, nh1_ex, n_ent, n_oth_ex, n_tgt_ex,
# flow2, holder, wj_pct, win_d, dN, refill, lnh0. attr(cnt, "flow") holds sample counts.
build_cm_counts <- function(rule = CM_UNIV_RULE, nh_lo = CM_NH_LO, nh_hi = CM_NH_HI) {
  un <- cm_universe()
  con <- db_connect_iia_ro("iia.duckdb")
  on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb_register(con, "univ_fy", un$fy)
  duckdb_register(con, "univ_fq", un$fq)
  base_n <- db_query(con, sprintf("
    SELECT count(*) AS n_fd, count(DISTINCT f) AS n_f, count(DISTINCT eid) AS n_e
    FROM fea WHERE eqv0 > 0 AND nh0 BETWEEN %d AND %d", nh_lo, nh_hi))
  univ_sql <- switch(rule,
    fy = sprintf("EXISTS (SELECT 1 FROM univ_fy u WHERE u.f = a.f AND u.yr = least(year(CAST(a.r0 AS DATE)), %d))",
                 CM_MF_LAST_YEAR),
    fq = "EXISTS (SELECT 1 FROM univ_fq u WHERE u.f = a.f AND u.qtr =
            last_day(CAST(a.r0 AS DATE) - to_months(CAST(month(CAST(a.r0 AS DATE)) AS INTEGER) % 3)))",
    stop("Unknown universe rule: ", rule))
  cnt <- db_query(con, sprintf("
    WITH base AS (
      SELECT a.eid, a.f, CAST(a.r0 AS DATE) AS r0, CAST(a.r1 AS DATE) AS r1,
             a.eqv0, a.nh0, a.wj, e.j
      FROM fea a JOIN ev e ON e.eid = a.eid
      WHERE a.eqv0 > 0 AND a.nh0 BETWEEN %d AND %d AND %s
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
    SELECT b.eid, b.f, b.r0, b.r1, b.j, b.eqv0, b.wj, j.nh0_ex, j.nh1_ex, j.n_ent, j.n_oth_ex, j.n_tgt_ex
    FROM base b JOIN joined j ON j.eid = b.eid AND j.f = b.f", nh_lo, nh_hi, univ_sql))
  n_univ <- nrow(cnt)
  f2 <- rd(p_iia("flows2.parquet"), c("eid", "f", "flow2"))
  cnt <- merge(cnt, f2, by = c("eid", "f"))[!is.na(flow2)]
  n_flow <- nrow(cnt)
  cnt[, `:=`(
    r0 = as.IDate(r0), r1 = as.IDate(r1),
    holder = as.integer(wj > 0),
    wj_pct = 100 * wj,
    win_d  = as.numeric(as.Date(r1) - as.Date(r0)),
    dN     = nh1_ex - nh0_ex,
    refill = n_ent - n_oth_ex,          # = dN + n_tgt_ex
    lnh0   = log(nh0_ex)
  )]
  cnt <- cnt[cm_q_cut(dN) & cm_q_cut(n_ent) & cm_q_cut(n_oth_ex) & cm_q_cut(flow2)]
  flow <- data.table(
    step = c("fea_band", "in_mf_universe", "with_flow2", "after_tail_screen"),
    n_fund_deals = c(base_n$n_fd, n_univ, n_flow, nrow(cnt)),
    note = c(sprintf("fea eqv0 > 0, %d <= nh0 <= %d (old sample frame)", nh_lo, nh_hi),
             sprintf("fund in IN$mf_fq (rule %s)", rule), "flows2 non-missing",
             "1%% tails on dN, n_ent, n_oth_ex, flow2"))
  cat("[cash-merger sample]\n"); print(flow)
  setorder(cnt, eid, f)   # fixed row order (DuckDB output order is not fixed)
  setattr(cnt, "flow", flow)
  cnt
}

# Standardised quarterly stock characteristics (old 01c/01e/20 design): stocks with
# lme and lbe; winsorised (1/99) z-scores by quarter. with_style25 adds the 5x5
# size-by-B/M cell (independent all-stock quintiles of lme and bm within quarter
# among stocks with bm, = the style25 column of the old upstream demand_stock_q,
# which the B01 rebuild does not carry).
load_cm_stock_z <- function(with_style25 = FALSE) {
  sq <- rd(IN$stock_q, c("k", "qtr", "lme", "lbe", "bm", "op", "inv", "beta"))
  setorder(sq, qtr, k)   # fixed row order: grouped sums/means and ties do not depend on file order
  sq <- sq[!is.na(lme) & !is.na(lbe)]
  sq[, qtr := as.IDate(qtr)]
  sq[, `:=`(z_lme = cm_winsor_z(lme), z_bm = cm_winsor_z(bm), z_op = cm_winsor_z(op),
            z_inv = cm_winsor_z(inv), z_beta = cm_winsor_z(beta)), by = qtr]
  # Round to 1e-10: the upstream characteristic build is not bit-reproducible (last-bit
  # noise in beta), and distance-to-median classifications must not depend on it.
  for (z_ in c("z_lme", "z_bm", "z_op", "z_inv", "z_beta")) set(sq, j = z_, value = round(sq[[z_]], 10))
  if (with_style25) {
    sq[, style25 := NA_integer_]
    sq[!is.na(bm), `:=`(
      q_sz = as.integer(ceiling(5 * frank(lme, ties.method = "first") / .N)),
      q_bm = as.integer(ceiling(5 * frank(bm,  ties.method = "first") / .N))), by = qtr]
    sq[!is.na(bm), style25 := (q_sz - 1L) * 5L + q_bm]
    sq[, c("q_sz", "q_bm") := NULL]
  }
  sq[, c("lbe", "lme", "bm", "op", "inv", "beta") := NULL]
  sq[]
}

# Map r0 to the latest characteristic quarter-end <= r0 (within 95 days), as in 01c/01e/20
cm_attach_qtr0 <- function(cnt, sq) {
  qtrs <- sort(unique(sq$qtr))
  cnt[, qtr0 := qtrs[findInterval(r0, qtrs)]]
  cnt[!is.na(qtr0) & (as.numeric(r0 - qtr0) <= 95)]
}

# Holdings (market value) at r0 and r1 for the fund-deals in cnt
load_cm_holdings <- function(cnt) {
  con <- db_connect_with_iia()
  on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb_register(con, "fr0_u", unique(cnt[, .(f, r0, qtr0)]))
  duckdb_register(con, "fr1_u", unique(cnt[, .(f, r1)]))
  h0 <- db_query(con, "
    SELECT u.f, u.r0, u.qtr0, h.k, sum(h.mv) AS mv0
    FROM fr0_u u JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r0 AND h.mv > 0
    GROUP BY 1, 2, 3, 4")
  h1 <- db_query(con, "
    SELECT u.f, u.r1, h.k, sum(h.mv) AS mv1
    FROM fr1_u u JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r1 AND h.mv > 0
    GROUP BY 1, 2, 3")
  h0[, `:=`(r0 = as.IDate(r0), qtr0 = as.IDate(qtr0))]
  h1[, r1 := as.IDate(r1)]
  setorder(h0, f, r0, k); setorder(h1, f, r1, k)   # DuckDB GROUP BY output order is not fixed
  list(h0 = h0, h1 = h1)
}

# Coefficient + SE extraction helpers
cm_b  <- function(m, v) unname(coef(m)[v])
cm_se <- function(m, v) unname(se(m)[v])
cm_diff <- function(m, a, b) {
  V <- vcov(m); cf <- coef(m)
  d <- cf[[a]] - cf[[b]]
  s <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  c(est = d, se = s, t = d / s, p = 2 * pnorm(-abs(d / s)))
}
