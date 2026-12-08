# ==============================================================================
# Attentive Asset Demand - exhibit S71 (held-versus-unheld cross-price symmetry)
# File: code/analysis/S71_sym_held_unheld.R
# Purpose: pair-level symmetry test of default-specific consideration (design memo
#   out/design_symmetry_tests_and_cross_price_ivs.md, Section 4, group 1).
#   Unit: fund f, quarter q, a stock k held at q-1 and a stock j in the same
#   Fama-French 12 industry that is in f's choice set and not held at q-1.
#   Each held position is paired with M_PAIR unheld partners, chosen by a
#   deterministic hash (no RNG state).
#     Eq. E (entry):     D_j = a_E p_j + b_JK p_k + controls + FE
#     Eq. R (retention): D_k = a_R p_k + b_KJ p_j + controls + FE
#   p = log ME at q. Instruments: stock-level flow-induced trading (B05, percent
#   of ME), leaving out fund f's own contribution for k; controls: lagged log ME
#   of both stocks and lbe, op, inv, beta of both. FE: fund x quarter and
#   industry x quarter, so only within-industry stock-level FIT moves prices.
#   Full consideration with linear utility in p implies b_JK = b_KJ (Slutsky
#   symmetry of choice probabilities). Default-specific inattention predicts that
#   a shock to the held stock (which also wakes the fund) moves entry into j more
#   than a shock to j moves retention of k: |b_JK| > |b_KJ|.
#   Waking check (reduced form): among retained k, P(re-traded) on |FIT_k|.
# Inputs (via _common.R): IN$mf_s1_full (all fund-quarters, unsubsampled),
#   IN$stock_fit, IN$mf_fund_flows, IN$ibes_q, IN$stock_q, IN$q_map,
#   IN$mf_pos_trades; IIA holdings iia.h (read-only) for the own-fund term.
# Outputs: AAD_WORK/results/S71_sym_held_unheld.rds, out/exhibits/S71_sym_held_unheld.csv,
#   out/exhibits/S71_sym_held_unheld_numbers.csv.
#   Placebo (2026-12-05): held-held pairs (both held at q-1, same FF12 industry),
#   k = the larger stock by lagged ME, j = the smaller. S72 shows the fitted M4
#   implies essentially no asymmetry for these pairs (9e-8), so a significant
#   asymmetry here points to misspecified utility or confounded instruments.
#   Inference: clustered by fund, by FF12 x quarter, and two-way (fund and
#   FF12 x quarter; the industry-quarter cluster nests both stocks' quarter shocks).
# Status: proposal-stage test; not in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
EX <- "S71_sym_held_unheld"
M_PAIR <- 2L
tic()

# ---- 1. Stock-quarter table: industry, lagged log ME, FIT ---------------------
ib <- rd(IN$ibes_q, c("k", "q_idx", "qtr", "lme_l1"))[!is.na(q_idx) & !is.na(lme_l1)]
ib[, `:=`(k = as.integer(k), qtr = as.IDate(qtr), q_idx = as.integer(q_idx))]
sic <- rd(IN$stock_q, c("k", "qtr", "sic2"))
sic[, `:=`(k = as.integer(k), qtr = as.IDate(qtr))]
sic <- unique(sic, by = c("k", "qtr"))
stk <- merge(ib, sic, by = c("k", "qtr"))
fitq <- rd(IN$stock_fit, c("k", "q_idx", "fit"))
fitq[, `:=`(k = as.integer(k), q_idx = as.integer(q_idx), fit = 100 * fit)]
stk <- merge(stk, fitq, by = c("k", "q_idx"))
map_ff12 <- function(s2) {
  s2 <- as.integer(s2)
  fcase(s2 %in% c(1:9, 20:23, 27, 31), 1L, s2 %in% c(25, 30, 36, 37, 39), 2L,
        s2 %in% c(24, 26, 32:35), 3L, s2 %in% c(12:13, 29), 4L, s2 %in% c(28), 5L,
        s2 %in% c(73), 6L, s2 %in% c(48), 7L, s2 %in% c(49), 8L, s2 %in% c(50:59), 9L,
        s2 %in% c(38, 80), 10L, s2 %in% c(60:67), 11L, default = 12L)
}
stk[, ind := map_ff12(sic2)]
stk <- stk[, .(k, q_idx, ind, lml = lme_l1, fit)]
toc(sprintf("stock-quarters with industry, lagged ME and FIT: %s", format(nrow(stk), big.mark = ",")))

# ---- 2. Pairs in DuckDB --------------------------------------------------------
con <- db_connect_with_iia()
duckdb_register(con, "stk", stk)
db_exec(con, sprintf("CREATE TEMP TABLE qm AS SELECT CAST(qtr AS DATE) AS qtr, CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s')", IN$q_map))
db_exec(con, sprintf("
  CREATE TEMP TABLE r AS
  SELECT p.f, CAST(p.q_idx AS INTEGER) AS q_idx, CAST(p.k AS INTEGER) AS k, p.D, p.D_l1,
         p.lme, p.lbe, p.op, p.inv, p.beta, s.ind, s.lml, s.fit
  FROM read_parquet('%s/*/*.parquet', hive_partitioning = true) p
  JOIN stk s ON s.k = p.k AND s.q_idx = p.q_idx
  WHERE p.lme IS NOT NULL AND p.lbe IS NOT NULL AND p.op IS NOT NULL AND p.inv IS NOT NULL AND p.beta IS NOT NULL",
  IN$mf_s1_full))
n <- flow_counts(con, "r")
flow_log(EX, "S01", "Choice rows with industry, lagged ME, FIT and characteristics (all fund-quarters)", n$n_f, n$n_fq, n$n_rows)
# own-fund FIT contribution for held stocks (percent of ME)
db_exec(con, sprintf("
  CREATE TEMP TABLE own AS
  WITH hk AS (SELECT DISTINCT f, q_idx - 1 AS q0, k FROM r WHERE D_l1 = 1),
  hm AS (SELECT h.f, qm.q_idx, CAST(h.k AS INTEGER) AS k, sum(h.mv) AS mv FROM iia.h h JOIN qm ON qm.qtr = CAST(h.r AS DATE)
         SEMI JOIN hk ON hk.f = h.f AND hk.q0 = qm.q_idx AND hk.k = h.k WHERE h.mv > 0 GROUP BY 1, 2, 3),
  me AS (SELECT CAST(d.k AS INTEGER) AS k, q.q_idx, d.me * 1e6 AS me FROM read_parquet('%s') d
         JOIN qm q ON q.qtr = CAST(d.qtr AS DATE) WHERE d.me > 0)
  SELECT hm.f, hm.q_idx + 1 AS q_idx, hm.k, 100 * hm.mv * fl.flow_pct / me.me AS own
  FROM hm JOIN read_parquet('%s') fl ON fl.f = hm.f AND fl.q_idx = hm.q_idx + 1
  JOIN me ON me.k = hm.k AND me.q_idx = hm.q_idx", IN$stock_q, IN$mf_fund_flows))
db_exec(con, sprintf("
  CREATE TEMP TABLE pairs AS
  WITH h AS (
    SELECT r.*, row_number() OVER (PARTITION BY f, q_idx, ind ORDER BY hash(k, f, q_idx)) AS rk
    FROM r WHERE D_l1 = 1),
  u AS (
    SELECT r.*, row_number() OVER (PARTITION BY f, q_idx, ind ORDER BY hash(k, f, q_idx, 7)) AS rk,
           count(*) OVER (PARTITION BY f, q_idx, ind) AS n_u
    FROM r WHERE D_l1 = 0),
  hu AS (
    SELECT h.f, h.q_idx, h.ind, h.k, h.rk, m.m, nu.n_u
    FROM h JOIN (SELECT DISTINCT f, q_idx, ind, n_u FROM u) nu USING (f, q_idx, ind)
    CROSS JOIN (SELECT range AS m FROM range(%d)) m
    WHERE m.m < nu.n_u)
  SELECT hu.f, hu.q_idx, hu.ind, hu.k, u.k AS j,
         hk.D AS Dk, u.D AS Dj, hk.lme AS p_k, u.lme AS p_j, hk.lml AS pl_k, u.lml AS pl_j,
         hk.fit - coalesce(o.own, 0.0) AS z_k, u.fit AS z_j,
         hk.lbe AS lbe_k, u.lbe AS lbe_j, hk.op AS op_k, u.op AS op_j, hk.inv AS inv_k, u.inv AS inv_j,
         hk.beta AS beta_k, u.beta AS beta_j, pt.rel AS rel_k
  FROM hu
  JOIN u ON u.f = hu.f AND u.q_idx = hu.q_idx AND u.ind = hu.ind
        AND u.rk = ((hu.rk - 1) * %d + hu.m) %% hu.n_u + 1
  JOIN r hk ON hk.f = hu.f AND hk.q_idx = hu.q_idx AND hk.k = hu.k
  LEFT JOIN own o ON o.f = hu.f AND o.q_idx = hu.q_idx AND o.k = hu.k
  LEFT JOIN read_parquet('%s') pt ON pt.f = hu.f AND pt.q_idx = hu.q_idx AND pt.k = hu.k",
  M_PAIR, M_PAIR, IN$mf_pos_trades))
n <- flow_counts(con, "pairs")
flow_log(EX, "S02", sprintf("Held-unheld pairs, same FF12 industry, %d unheld partners per held position", M_PAIR),
         n$n_f, n$n_fq, n$n_rows)
pr <- db_query(con, "SELECT * FROM pairs")
db_exec(con, "DROP TABLE pairs")
# placebo: held-held pairs, each held position with its next M_PAIR held neighbours in
# hash order within fund x quarter x industry; k = larger lagged ME
db_exec(con, sprintf("
  CREATE TEMP TABLE hpairs AS
  WITH h AS (
    SELECT r.*, row_number() OVER (PARTITION BY f, q_idx, ind ORDER BY hash(k, f, q_idx)) AS rk,
           count(*) OVER (PARTITION BY f, q_idx, ind) AS n_h
    FROM r WHERE D_l1 = 1),
  hz AS (SELECT h.*, h.fit - coalesce(o.own, 0.0) AS z FROM h LEFT JOIN own o ON o.f = h.f AND o.q_idx = h.q_idx AND o.k = h.k),
  pp AS (
    SELECT a.f, a.q_idx, a.ind, a.k AS ka, b.k AS kb
    FROM hz a CROSS JOIN (SELECT range AS m FROM range(%d)) m
    JOIN hz b ON b.f = a.f AND b.q_idx = a.q_idx AND b.ind = a.ind AND b.rk = (a.rk + m.m) %% a.n_h + 1
    WHERE a.n_h > %d),
  po AS (SELECT DISTINCT f, q_idx, ind, least(ka, kb) AS k1, greatest(ka, kb) AS k2 FROM pp)
  SELECT po.f, po.q_idx, po.ind,
         CASE WHEN x.lml >= y.lml THEN x.k ELSE y.k END AS k, CASE WHEN x.lml >= y.lml THEN y.k ELSE x.k END AS j,
         CASE WHEN x.lml >= y.lml THEN x.D ELSE y.D END AS Dk, CASE WHEN x.lml >= y.lml THEN y.D ELSE x.D END AS Dj,
         CASE WHEN x.lml >= y.lml THEN x.lme ELSE y.lme END AS p_k, CASE WHEN x.lml >= y.lml THEN y.lme ELSE x.lme END AS p_j,
         CASE WHEN x.lml >= y.lml THEN x.lml ELSE y.lml END AS pl_k, CASE WHEN x.lml >= y.lml THEN y.lml ELSE x.lml END AS pl_j,
         CASE WHEN x.lml >= y.lml THEN x.z ELSE y.z END AS z_k, CASE WHEN x.lml >= y.lml THEN y.z ELSE x.z END AS z_j,
         CASE WHEN x.lml >= y.lml THEN x.lbe ELSE y.lbe END AS lbe_k, CASE WHEN x.lml >= y.lml THEN y.lbe ELSE x.lbe END AS lbe_j,
         CASE WHEN x.lml >= y.lml THEN x.op ELSE y.op END AS op_k, CASE WHEN x.lml >= y.lml THEN y.op ELSE x.op END AS op_j,
         CASE WHEN x.lml >= y.lml THEN x.inv ELSE y.inv END AS inv_k, CASE WHEN x.lml >= y.lml THEN y.inv ELSE x.inv END AS inv_j,
         CASE WHEN x.lml >= y.lml THEN x.beta ELSE y.beta END AS beta_k, CASE WHEN x.lml >= y.lml THEN y.beta ELSE x.beta END AS beta_j
  FROM po JOIN hz x ON x.f = po.f AND x.q_idx = po.q_idx AND x.k = po.k1
          JOIN hz y ON y.f = po.f AND y.q_idx = po.q_idx AND y.k = po.k2", M_PAIR, M_PAIR))
n <- flow_counts(con, "hpairs")
flow_log(EX, "S03", sprintf("Placebo held-held pairs, same FF12 industry, up to %d partners per held position (k = larger)", M_PAIR),
         n$n_f, n$n_fq, n$n_rows)
hp <- db_query(con, "SELECT * FROM hpairs")
dbDisconnect(con, shutdown = TRUE)
toc(sprintf("pairs: %s", format(nrow(pr), big.mark = ",")))

# ---- 3. Two-equation 2SLS with one-way and two-way clustered joint inference -----
Xn <- c("pl_k", "pl_j", "lbe_k", "lbe_j", "op_k", "op_j", "inv_k", "inv_j", "beta_k", "beta_j")
run_pair_2sls <- function(pr, design) {
  pr[, fq_id := .GRP, by = .(f, q_idx)]
  pr[, iq_id := .GRP, by = .(ind, q_idx)]
  all_d <- demean(as.matrix(pr[, c("Dj", "Dk", "p_k", "p_j", "z_k", "z_j", Xn), with = FALSE]), f = pr[, .(fq_id, iq_id)])
  Yd <- all_d[, 1:2]; Pd <- all_d[, 3:4]; Zd <- all_d[, 5:6]; Xd <- all_d[, 7:ncol(all_d)]
  rm(all_d); gc(FALSE)
  N <- nrow(pr)
  g_f <- match(pr$f, unique(pr$f)); g_iq <- pr$iq_id
  g_fiq <- pr[, fiq := .GRP, by = .(f, ind, q_idx)]$fiq
  # V for a row-score vector s (or matrix): one-way by g; two-way f + iq - (f x iq)
  vcl <- function(S, g) { G <- max(g); R <- rowsum(S, g); as.numeric((G / (G - 1)) * crossprod(R)) }
  v3 <- function(S) list(fund = vcl(S, g_f), iq = vcl(S, g_iq), two = vcl(S, g_f) + vcl(S, g_iq) - vcl(S, g_fiq))
  Q <- cbind(Zd, Xd); QtQ_inv <- solve(crossprod(Q))
  fs_t <- function(y, col) {
    b <- QtQ_inv %*% crossprod(Q, y); e <- as.numeric(y - Q %*% b)
    S <- (Q %*% QtQ_inv[, col]) * e; v <- v3(S)
    c(fund = b[col] / sqrt(v$fund), iq = b[col] / sqrt(v$iq), two = b[col] / sqrt(max(v$two, 1e-300)))
  }
  ft_k <- fs_t(Pd[, 1], 1); ft_j <- fs_t(Pd[, 2], 2)
  Wh <- qr.fitted(qr(Q), cbind(Pd, Xd)); XtX_inv <- solve(crossprod(Wh))
  fit_eq <- function(y) {
    b <- as.numeric(XtX_inv %*% crossprod(Wh, y)); u <- as.numeric(y - cbind(Pd, Xd) %*% b)
    list(b = b[1:2], S = (Wh %*% XtX_inv[, 1:2, drop = FALSE]) * u)
  }
  eE <- fit_eq(Yd[, 1]); eR <- fit_eq(Yd[, 2])
  S_JK <- eE$S[, 1]; S_KJ <- eR$S[, 2]; S_d <- S_JK - S_KJ
  vJK <- v3(S_JK); vKJ <- v3(S_KJ); vd <- v3(S_d)
  b_JK <- eE$b[1]; b_KJ <- eR$b[2]
  out <- rbindlist(lapply(c("fund", "iq", "two"), function(cl) data.table(
    design = design, cluster = cl, N_pairs = N, n_funds = max(g_f), n_iq = max(g_iq), mean_Dj = mean(pr$Dj), mean_Dk = mean(pr$Dk),
    fs_t_k = ft_k[[cl]], fs_t_j = ft_j[[cl]], a_E = eE$b[2], a_R = eR$b[1],
    b_JK = b_JK, se_JK = sqrt(vJK[[cl]]), b_KJ = b_KJ, se_KJ = sqrt(vKJ[[cl]]),
    diff = b_JK - b_KJ, se_diff = sqrt(max(vd[[cl]], 1e-300)))))
  out[, `:=`(t_diff = diff / se_diff, p_val = 2 * pnorm(-abs(diff / se_diff)))]
  out[]
}
tab_hu <- run_pair_2sls(pr, "held_unheld")
print(tab_hu)
toc("2SLS held-unheld done")
tab_hh <- run_pair_2sls(hp, "placebo_held_held")
print(tab_hh)
rm(hp); gc(FALSE)
toc("2SLS placebo done")
res <- tab_hu[cluster == "fund"]

# ---- 4. Waking check: re-trading of retained k on |FIT_k| (reduced form) --------
rk <- unique(pr[Dk == 1 & !is.na(rel_k), .(f, q_idx, k, ind, fq_id, iq_id, z_k, pl_k, lbe_k, op_k, inv_k, beta_k, rel_k)],
             by = c("f", "q_idx", "k"))
rk[, `:=`(traded = as.numeric(abs(rel_k) >= TRADE_TOL), az = abs(z_k))]
wk <- feols(traded ~ az + z_k + pl_k + lbe_k + op_k + inv_k + beta_k | fq_id + iq_id, data = rk, cluster = ~f + iq_id, notes = FALSE)
ex <- unique(pr[, .(f, q_idx, k, fq_id, iq_id, Dk, z_k, pl_k, lbe_k, op_k, inv_k, beta_k)], by = c("f", "q_idx", "k"))
ex[, az := abs(z_k)]
we <- feols(I(1 - Dk) ~ az + z_k + pl_k + lbe_k + op_k + inv_k + beta_k | fq_id + iq_id, data = ex, cluster = ~f + iq_id, notes = FALSE)
res[, `:=`(wake_b = coef(wk)[["az"]], wake_se = se(wk)[["az"]], wake_N = nobs(wk), wake_mean = mean(rk$traded),
           exit_b = coef(we)[["az"]], exit_se = se(we)[["az"]], exit_N = nobs(we), sd_z = sd(rk$z_k))]
print(t(res))

# ---- 5. Outputs ----------------------------------------------------------------
res_all <- rbind(tab_hu, tab_hh, fill = TRUE)
save_exhibit(EX, res_all, list(res = res, res_all = res_all, design = list(
  pairs = sprintf("each held position paired with %d unheld same-FF12 stocks in the fund's choice set (hash order)", M_PAIR),
  instruments = "stock FIT in pct of ME (B05); own-fund contribution removed for held k",
  placebo = "held-held pairs, k = larger lagged ME",
  fe = "fund x quarter, FF12 x quarter", se = "fund; FF12 x quarter; two-way (fund + FF12 x quarter - intersection)")))
num <- melt(res[, !c("design", "cluster")], measure.vars = setdiff(names(res), c("design", "cluster")), variable.name = "key_", value.name = "value", variable.factor = FALSE)
num[, `:=`(old_value = NA_real_, note = "new exhibit, no old counterpart")]
save_numbers(EX, num)
toc("S71 done")
