# ==============================================================================
# Attentive Asset Demand - Section 6.2 text numbers (no table)
# File: code/analysis/S62_absorption.R
# Purpose:
#   (1) Absorption path of a persistent 1% supply shock at h = 1, 4, 8, 20
#       quarters: median multiplier M(h) and the split of absorption between
#       existing institutional owners, new institutional entrants and households,
#       with the whole Stage-1 price-to-inclusion response (c*b0, psi_p, tau_p)
#       scaled by 100%, 50%, 25%, 0% (pass-through bounds).
#   (2) Stage-2 b0 shift sensitivity (-0.064, -0.185, +0.10) and the psi_p-only
#       sensitivity (old m7, kept for the rds structure; not quoted).
#   (3) Reduced-form mutual-fund-family flow shock 2005-2020: price response and
#       absorption by unrelated active 13F institutions (existing owners vs new
#       entrants, holder count) at h = 1, 4, 8; Anderson-Rubin 95% set for the
#       one-quarter count-to-price ratio on the SAME h = 1 sample.
# Port of: code/35_d3_unified_absorption_and_ar.R (absorption path, AR set),
#   code/29_section6_fixed1k_counterfactuals.R (m7/m8 sensitivity),
#   code/32b_flow_shock_and_sp500_validation.R Part 2 (flow panel and
#   regressions). 32b Part 1 (S&P 500 absorption DiD) is not quoted in the paper
#   and is not ported.
# Inputs: Section 6 parameters, ownership matrix and KR machinery via _s6_lib.R;
#   all-typed 13F holdings (see _s6_lib.R; old: iia13f_ky.duckdb h with shares
#   ash); CRSP msf from F:/WRDS (old: the msf copy inside iia13f_ky.duckdb).
# Outputs: AAD_WORK/results/S62_absorption.rds, out/exhibits/S62_absorption.csv
#   (absorption table), out/exhibits/S62_absorption_numbers.csv.
# rds structure: list(pars, abs_tab, ar_dt, om_bar  [old res_35_unified_cf.rds],
#   fl_res [old res_32b$fl_res], m7_sens, m8_sens [old res_29 elements],
#   own_src, flow_src, mv_scale).
# Changes vs the old scripts:
#   - ONE parameter set and ONE set of clamps (Table 8 exact-cutoff fit, clamps
#     of _s6_lib.R) for the absorption path, b0 shifts and Tables 9-10. Old 29
#     computed the b0 shifts on the linear-cutoff fit; old 35 used the exact fit
#     but no clamps on c and psi_p.
#   - ONE flow sample for every flow number: the h = 1 rows of the flow panel feed
#     the price/absorption regressions AND the Anderson-Rubin set (old: 32b N =
#     199,781 and 35 N = 201,703 from two separately built panels).
#   - Holdings in adjusted shares = mv / |prc| * cfacshr from CRSP msf (old: the
#     share field ash of iia13f_ky); adjusted price |prc| / cfacpr (old used
#     cfacshr for both).
#   - 13F institutions: all KY19-typed institutions in the rebuilt layer, no caps;
#     unrelated active institutions = types 1, 2, 3, 5 with fewer than 1,500
#     stocks, MF families = type 4, as before.
#   - The b0 shifts -0.064 (2SLS) and -0.185 (PPML) are the old IBES control-
#     function shifts, hard-coded as in old 29; they must be updated if the
#     rebuilt Section 5 exhibit changes them (flagged in the numbers file).
#   - No sampling, no bootstrap in this script (inference: two-way clustered SEs
#     by stock and quarter, AR test inversion on a grid, as before).
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_s6_lib.R"))
EX <- "S62_absorption"
tic()
B0_SHIFTS <- c(0.0, -0.064, -0.185, +0.10)   # old IBES control-function shifts (2SLS, PPML) and +0.10
PASS_SCALES <- c(0.0, 0.25, 0.50, 1.0)
HORIZONS <- c(1L, 4L, 8L, 20L)

# ---- 1. Absorption path ---------------------------------------------------------------
L <- s6_load_pars(); pars <- L$pars; e_hh <- 1.0 - L$hh_b0
hp <- s6_holdings_path()
oc <- s6_ownership(hp); OM <- s6_OM(oc$stw)
om_bar <- colMeans(OM); om_bar <- om_bar / sum(om_bar)

abs_tab <- rbindlist(lapply(PASS_SCALES, function(s) {
  pe <- s6_path_el(pars, max(HORIZONS), c_scale = s, psi_scale = s, tau_scale = s)
  rbindlist(lapply(HORIZONS, function(h) {
    E_med <- median(s6_E(OM, e_hh, pe$e[, h]))
    E_inc <- sum(om_bar[2:7] * (pe$inc_int[, h] + pe$inc_ext[, h]))
    E_ent <- sum(om_bar[2:7] * (pe$ent_int[, h] + pe$ent_ext[, h]))
    E_hh  <- om_bar[1] * e_hh
    E_tot <- E_inc + E_ent + E_hh
    data.table(pass_scale = s, horizon_q = h, E_med = E_med, M_med = 1 / E_med,
               shr_inc = 100 * E_inc / E_tot, shr_ent = 100 * E_ent / E_tot, shr_hh = 100 * E_hh / E_tot,
               inst_inc_pct = 100 * E_inc / (E_inc + E_ent), inst_ent_pct = 100 * E_ent / (E_inc + E_ent))
  }))
}))
print(abs_tab[, lapply(.SD, round, 3)])

# ---- 2. Sensitivities (b0 shift; psi_p-only scaling) ----------------------------------
sens_row <- function(...) {
  el <- s6_type_el(pars, ...)
  E_sr <- median(s6_E(OM, e_hh, el$e_sr)); E_lr <- median(s6_E(OM, e_hh, el$e_lr))
  data.table(E_sr = E_sr, M_sr = 1 / E_sr, E_lr = E_lr, M_lr = 1 / E_lr)
}
m8_sens <- rbindlist(lapply(B0_SHIFTS, function(sh) cbind(data.table(b0_shift = sh), sens_row(b0_shift = sh))))
m7_sens <- rbindlist(lapply(c(0, 0.25, 0.5, 0.75, 1), function(s) cbind(data.table(causal_frac_psi = s), sens_row(psi_scale = s))))
print(m8_sens); print(m7_sens)
toc("model calculations done")

# ---- 3. Mutual-fund-family flow shock --------------------------------------------------
con <- db_connect_mem()
msf_q <- db_query(con, "
  SELECT CAST(permno AS INTEGER) AS k,
         CAST(year(CAST(date AS DATE)) * 4 + quarter(CAST(date AS DATE)) AS INTEGER) AS q_idx,
         abs(CAST(prc AS DOUBLE)) AS aprc, abs(CAST(prc AS DOUBLE)) / CAST(cfacpr AS DOUBLE) AS adj_prc,
         CAST(shrout AS DOUBLE) * 1000.0 * CAST(cfacshr AS DOUBLE) AS adj_shrout,
         CAST(cfacshr AS DOUBLE) AS cfacshr,
         abs(CAST(prc AS DOUBLE)) * CAST(shrout AS DOUBLE) * 1000.0 AS me_usd
  FROM read_parquet('{WRDS}/crsp_a_stock/msf/*.parquet')
  WHERE month(CAST(date AS DATE)) IN (3, 6, 9, 12)
    AND CAST(date AS DATE) BETWEEN DATE '2004-09-30' AND DATE '2023-12-31'
    AND prc IS NOT NULL AND shrout > 0 AND cfacpr > 0 AND cfacshr > 0")
msf_q <- unique(msf_q, by = c("k", "q_idx"))
duckdb_register(con, "msf_q", msf_q)
db_exec(con, sprintf("CREATE TEMP TABLE h0 AS SELECT f, CAST(type AS INTEGER) AS type, CAST(k AS INTEGER) AS k, q_idx, mv
                      FROM read_parquet('%s') WHERE mv > 0 AND type BETWEEN 1 AND 6 AND q_idx BETWEEN %d AND %d",
                     hp$path, 2004L * 4L + 3L, 2022L * 4L + 4L))
rat <- db_query(con, "SELECT median(t.mv / m.me_usd) AS r FROM
  (SELECT k, q_idx, sum(mv) AS mv FROM h0 WHERE q_idx = 2010 * 4 + 4 GROUP BY 1, 2) t
  JOIN msf_q m ON m.k = t.k AND m.q_idx = t.q_idx")$r
mv_sc <- c(1, 1e3, 1e6)[which(rat * c(1, 1e3, 1e6) > 0.005 & rat * c(1, 1e3, 1e6) < 2)[1]]
if (is.na(mv_sc)) stop(sprintf("13F mv unit check failed (median holdings/ME = %g)", rat))
cat(sprintf("13F mv scale to USD: %g (median 13F/ME at 2010Q4 = %.3f)\n", mv_sc, rat * mv_sc))
db_exec(con, sprintf("CREATE TEMP TABLE hq AS
  SELECT h.f, h.type, h.k, h.q_idx, h.mv * %g / m.aprc * m.cfacshr AS ash
  FROM h0 h JOIN msf_q m ON m.k = h.k AND m.q_idx = h.q_idx", mv_sc))
db_exec(con, "DROP TABLE h0")

fl_panel <- db_query(con, "
  WITH mf_aum AS (
    SELECT h.f, h.q_idx, SUM(h.ash * m.adj_prc) AS aum_q
    FROM hq h JOIN msf_q m ON m.k = h.k AND m.q_idx = h.q_idx WHERE h.type = 4 GROUP BY 1, 2),
  mf_pass AS (
    SELECT h.f, h.q_idx + 1 AS q_idx, SUM(h.ash * m.adj_prc) AS aum_pass
    FROM hq h JOIN msf_q m ON m.k = h.k AND m.q_idx = h.q_idx + 1 WHERE h.type = 4 GROUP BY 1, 2),
  mf_flow AS (
    SELECT a.f, a.q_idx, LEAST(GREATEST((a.aum_q - p.aum_pass) / NULLIF(a0.aum_q, 0), -0.25), 0.25) AS fl_rate
    FROM mf_aum a JOIN mf_pass p ON p.f = a.f AND p.q_idx = a.q_idx
    JOIN mf_aum a0 ON a0.f = a.f AND a0.q_idx = a.q_idx - 1
    WHERE a0.aum_q > 1e7 AND a.q_idx BETWEEN 2005 * 4 + 1 AND 2020 * 4 + 4),
  stk_flow AS (
    SELECT h.k, mf.q_idx, 100.0 * SUM(h.ash * mf.fl_rate) / NULLIF(m0.adj_shrout, 0) AS mfflow_pct
    FROM hq h JOIN mf_flow mf ON mf.f = h.f AND mf.q_idx = h.q_idx + 1
    JOIN msf_q m0 ON m0.k = h.k AND m0.q_idx = h.q_idx
    WHERE h.type = 4 GROUP BY 1, 2, m0.adj_shrout HAVING COUNT(DISTINCT h.f) >= 5),
  mgr_sz AS (SELECT f, q_idx, COUNT(DISTINCT k) AS n_stk FROM hq WHERE type IN (1, 2, 3, 5) GROUP BY 1, 2),
  unrel_h AS (
    SELECT h.f, h.k, h.q_idx, h.ash FROM hq h JOIN mgr_sz ms ON ms.f = h.f AND ms.q_idx = h.q_idx
    WHERE h.type IN (1, 2, 3, 5) AND ms.n_stk < 1500),
  base_u AS (
    SELECT sf.k, sf.q_idx, SUM(u.ash) AS ash_u0, COUNT(DISTINCT u.f) AS n_u0
    FROM stk_flow sf JOIN unrel_h u ON u.k = sf.k AND u.q_idx = sf.q_idx - 1 GROUP BY 1, 2),
  ev_h AS (
    SELECT k, q_idx, q_idx - 1 AS q_pre, q_idx AS q_t, 1 AS h FROM stk_flow
    UNION ALL SELECT k, q_idx, q_idx - 1, q_idx + 3, 4 FROM stk_flow
    UNION ALL SELECT k, q_idx, q_idx - 1, q_idx + 7, 8 FROM stk_flow)
  SELECT eh.k, eh.q_idx, eh.h, sf.mfflow_pct, bu.ash_u0, bu.n_u0,
         SUM(CASE WHEN u0.f IS NOT NULL THEN uh.ash ELSE 0 END) AS ash_u_inc,
         SUM(CASE WHEN u0.f IS NULL THEN uh.ash ELSE 0 END) AS ash_u_ent,
         COUNT(DISTINCT uh.f) AS n_u_tot,
         COUNT(DISTINCT CASE WHEN u0.f IS NULL THEN uh.f END) AS n_u_ent
  FROM ev_h eh
  JOIN stk_flow sf ON sf.k = eh.k AND sf.q_idx = eh.q_idx
  JOIN base_u bu ON bu.k = eh.k AND bu.q_idx = eh.q_idx
  JOIN unrel_h uh ON uh.k = eh.k AND uh.q_idx = eh.q_t
  LEFT JOIN unrel_h u0 ON u0.k = eh.k AND u0.q_idx = eh.q_pre AND u0.f = uh.f
  GROUP BY 1, 2, 3, 4, 5, 6")
dbDisconnect(con, shutdown = TRUE)
toc(sprintf("flow panel: %s stock-quarter-horizon rows", format(nrow(fl_panel), big.mark = ",")))

fl_panel[, `:=`(q_pre = q_idx - 1L, q_t = q_idx + h - 1L)]
fl_panel <- merge(fl_panel, msf_q[, .(k, q_pre = q_idx, prc0 = adj_prc, shr0 = adj_shrout, me0 = me_usd)], by = c("k", "q_pre"))
fl_panel <- merge(fl_panel, msf_q[, .(k, q_t = q_idx, prc_h = adj_prc)], by = c("k", "q_t"))
fl_panel[, `:=`(
  mfflow  = wins(mfflow_pct),
  d_u_inc = wins(100 * (ash_u_inc - ash_u0) / shr0),
  d_u_ent = wins(100 * ash_u_ent / shr0),
  d_u_tot = wins(100 * (ash_u_inc + ash_u_ent - ash_u0) / shr0),
  d_ln_p  = wins(100 * log(prc_h / prc0)),
  d_ln_nu = wins(log(pmax(n_u_tot, 1) / pmax(n_u0, 1))),
  lme0    = log(me0)), by = h]
fl_panel[, d_p_dec := d_ln_p / 100]
fl_panel <- fl_panel[is.finite(mfflow) & is.finite(d_u_inc) & is.finite(d_u_ent) & is.finite(d_u_tot) &
                     is.finite(d_ln_p) & is.finite(d_ln_nu) & is.finite(lme0)]

cl <- ~q_idx + k
fl_res <- rbindlist(lapply(c(1L, 4L, 8L), function(hh) {
  sub <- fl_panel[h == hh]
  f_px  <- feols(d_ln_p  ~ mfflow + lme0 | q_idx + k, data = sub, cluster = cl, notes = FALSE)
  f_inc <- feols(d_u_inc ~ mfflow + lme0 | q_idx + k, data = sub, cluster = cl, notes = FALSE)
  f_ent <- feols(d_u_ent ~ mfflow + lme0 | q_idx + k, data = sub, cluster = cl, notes = FALSE)
  f_tot <- feols(d_u_tot ~ mfflow + lme0 | q_idx + k, data = sub, cluster = cl, notes = FALSE)
  f_nu  <- feols(d_ln_nu ~ mfflow + lme0 | q_idx + k, data = sub, cluster = cl, notes = FALSE)
  f_iv  <- feols(d_ln_nu ~ lme0 | q_idx + k | d_p_dec ~ mfflow, data = sub, cluster = cl, notes = FALSE)
  b <- function(m, v = "mfflow") coef(m)[[v]]; s <- function(m, v = "mfflow") se(m)[[v]]
  data.table(horizon_q = hh, N = nobs(f_px),
             d_P_per_1pct_flow = b(f_px), se_px = s(f_px), d_inc = b(f_inc), se_inc = s(f_inc),
             d_ent = b(f_ent), se_ent = s(f_ent), d_tot = b(f_tot), se_tot = s(f_tot),
             inc_share_of_unrel = 100 * b(f_inc) / b(f_tot), ent_share_of_unrel = 100 * b(f_ent) / b(f_tot),
             d_ln_nu = b(f_nu), se_nu = s(f_nu),
             psi_p_iv = b(f_iv, "fit_d_p_dec"), se_psi_iv = s(f_iv, "fit_d_p_dec"),
             psi_ci_lo = b(f_iv, "fit_d_p_dec") - 1.96 * s(f_iv, "fit_d_p_dec"),
             psi_ci_hi = b(f_iv, "fit_d_p_dec") + 1.96 * s(f_iv, "fit_d_p_dec"))
}))
print(fl_res)

# Anderson-Rubin set on the h = 1 sample used above (same rows as fl_res[horizon_q == 1])
s1 <- fl_panel[h == 1L]
rf_n <- feols(d_ln_nu ~ mfflow + lme0 | q_idx + k, data = s1, cluster = cl, notes = FALSE)
fs_p <- feols(d_p_dec ~ mfflow + lme0 | q_idx + k, data = s1, cluster = cl, notes = FALSE)
if (nobs(rf_n) != fl_res[horizon_q == 1L, N] || nobs(fs_p) != nobs(rf_n)) stop("AR sample differs from the h = 1 flow sample")
F_fs <- (coef(fs_p)[["mfflow"]] / se(fs_p)[["mfflow"]])^2
b_grid <- seq(-5.0, 2.0, by = 0.05)
ar_t <- vapply(b_grid, function(b0) {
  s1[, y_ar := d_ln_nu - b0 * d_p_dec]
  m <- feols(y_ar ~ mfflow + lme0 | q_idx + k, data = s1, cluster = cl, notes = FALSE)
  abs(coef(m)[["mfflow"]] / se(m)[["mfflow"]])
}, numeric(1))
in_ar <- b_grid[ar_t <= qnorm(0.975)]
ar_lo <- if (!length(in_ar)) NA_real_ else if (min(in_ar) <= min(b_grid) + 1e-9) -Inf else min(in_ar)
ar_hi <- if (!length(in_ar)) NA_real_ else if (max(in_ar) >= max(b_grid) - 1e-9) Inf else max(in_ar)
if (length(in_ar) && length(in_ar) != (match(max(in_ar), b_grid) - match(min(in_ar), b_grid) + 1L))
  warning("AR acceptance region on the grid is not an interval; reported bounds are its hull")
ar_dt <- data.table(horizon_q = 1L, N = nobs(rf_n),
                    rf_d_ln_n = coef(rf_n)[["mfflow"]], se_rf = se(rf_n)[["mfflow"]],
                    fs_d_ln_p = coef(fs_p)[["mfflow"]], se_fs = se(fs_p)[["mfflow"]],
                    first_stage_F = F_fs, ar_ci_lo = ar_lo, ar_ci_hi = ar_hi)
print(ar_dt)

# ---- Save ---------------------------------------------------------------------------
res <- list(pars = pars, abs_tab = abs_tab, ar_dt = ar_dt, om_bar = om_bar, fl_res = fl_res,
            m7_sens = m7_sens, m8_sens = m8_sens, own_src = hp$src, flow_src = hp$src, mv_scale = mv_sc,
            hh_b0 = L$hh_b0, hh_src = L$hh_src, ar_grid = data.table(b = b_grid, t = ar_t))
save_exhibit(EX, abs_tab, res)

o35 <- if (file.exists(file.path(OLD_WORK, "res_35_unified_cf.rds"))) readRDS(file.path(OLD_WORK, "res_35_unified_cf.rds")) else NULL
o32 <- if (file.exists(file.path(OLD_WORK, "res_32b_empirical_validation.rds"))) readRDS(file.path(OLD_WORK, "res_32b_empirical_validation.rds")) else NULL
o8 <- tryCatch(old_csv("m8_table9_b0_sensitivity.csv"), error = function(e) NULL)
oa <- function(s, h, col) if (is.null(o35)) NA_real_ else as.data.table(o35$abs_tab)[pass_scale == s & horizon_q == h][[col]]
of <- function(h, col) if (is.null(o32)) NA_real_ else as.data.table(o32$fl_res)[horizon_q == h][[col]]
ab <- function(s, h, col) abs_tab[pass_scale == s & horizon_q == h][[col]]
nums <- list()
add <- function(key, value, old, note) nums[[length(nums) + 1L]] <<- data.table(key_ = key, value = value, old_value = old, note = note)
for (h in HORIZONS) {
  add(sprintf("M_h%d", h), ab(1, h, "M_med"), oa(1, h, "M_med"), "Sec 6.2 / intro / conclusion; identical to F03 M(h)")
  add(sprintf("E_h%d", h), ab(1, h, "E_med"), oa(1, h, "E_med"), "Sec 6.2")
  for (col in c("shr_inc", "shr_ent", "shr_hh", "inst_inc_pct", "inst_ent_pct"))
    add(sprintf("%s_h%d", col, h), ab(1, h, col), oa(1, h, col), "Sec 6.2 / intro / conclusion absorption shares, percent")
}
for (s in c(0.5, 0.25, 0)) for (h in HORIZONS)
  add(sprintf("M_h%d_pass%g", h, 100 * s), ab(s, h, "M_med"), oa(s, h, "M_med"), "Sec 6.2 pass-through bounds")
add("M_h1_bound_lo", min(abs_tab[horizon_q == 1, M_med]), 1.45, "conclusion [1.45, 1.54]")
add("M_h1_bound_hi", max(abs_tab[horizon_q == 1, M_med]), 1.54, "conclusion [1.45, 1.54]")
add("M_h4_bound_lo", min(abs_tab[horizon_q == 4, M_med]), 1.45, "conclusion [1.45, 1.87]")
add("M_h4_bound_hi", max(abs_tab[horizon_q == 4, M_med]), 1.87, "conclusion [1.45, 1.87]")
for (i in seq_len(nrow(m8_sens))) {
  sh <- m8_sens$b0_shift[i]
  add(sprintf("M_sr_b0shift_%+.3f", sh), m8_sens$M_sr[i], if (is.null(o8)) NA else o8[abs(b0_shift - sh) < 1e-9, M_sr],
      "Sec 6.2 b0 shifts; -0.064/-0.185 are old IBES control-function shifts, update if Section 5 changes them")
}
f1 <- fl_res[horizon_q == 1L]
add("flow_N", f1$N, c(of(1, "N")), "one flow sample for all flow numbers (old text 199,781 from 32b; AR used 201,703 from 35)")
add("flow_dP_pct", f1$d_P_per_1pct_flow, of(1, "d_P_per_1pct_flow"), "+1% MF inflow -> one-quarter price change, percent")
add("flow_dP_se", f1$se_px, of(1, "se_px"), "two-way clustered (stock, quarter)")
add("flow_first_stage_F", ar_dt$first_stage_F, 5.06, "(coef/se)^2 of the first stage, same sample")
add("flow_d_inc_pct", f1$d_inc, of(1, "d_inc"), "existing unrelated owners, percent of shares outstanding")
add("flow_d_inc_se", f1$se_inc, of(1, "se_inc"), "")
add("flow_d_ent_pct", f1$d_ent, of(1, "d_ent"), "new unrelated entrants, percent of shares outstanding")
add("flow_d_ent_se", f1$se_ent, of(1, "se_ent"), "")
add("flow_d_ln_n_pct", 100 * ar_dt$rf_d_ln_n, if (is.null(o35)) NA else 100 * o35$ar_dt$rf_d_ln_n, "holder count, percent (old text -0.465 from 35)")
add("flow_d_ln_n_se_pct", 100 * ar_dt$se_rf, if (is.null(o35)) NA else 100 * o35$ar_dt$se_rf, "")
add("flow_d_ln_n_t", ar_dt$rf_d_ln_n / ar_dt$se_rf, -3.22, "")
add("flow_ar_ci_lo", ar_dt$ar_ci_lo, -Inf, "AR 95% set for count-to-price ratio, grid [-5, 2] step 0.05")
add("flow_ar_ci_hi", ar_dt$ar_ci_hi, -0.35, "")
save_numbers(EX, rbindlist(nums))
toc("S62 done")
