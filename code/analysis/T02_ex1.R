# ==============================================================================
# Attentive Asset Demand - exhibit T02 (Table 2, tab:ex1)
# File: code/analysis/T02_ex1.R
# Purpose: Incumbent exits and rival attractiveness (Section 4.2): linear
#   probability regressions of Exit_fkt = 1 - D_fkt for incumbents (D_fk,t-1 = 1)
#   on instrumented own valuation attractiveness and the IPW-weighted average
#   attractiveness of unheld Lipper peers (all, top decile, disjoint percentile
#   bands), plus the in-text cumulative cutoff ladder (top 5% ... all) and the
#   valuation-versus-fundamentals split of own attractiveness.
# Ports: code/01_approachA_asymmetry_and_limits.R (Test A1 only: Table 2 cols 1-2,
#          and cols 3-4 which the old script estimated but did not save)
#        code/01d_attention_cutoff_bands.R (cutoff ladder, col 5 bands)
#        code/20_m1_m2_m2minor_diagnostics.R Part C (ladder export, own split)
# Inputs: IN$stock_q, IN$q_map, IN$mf_z_ky (stock-level KY19 instrument),
#   IN$mf_stage2 (Stage-2 2SLS, training non-event), IN$mf_train (Stage-1
#   training panel 2006-2016 non-event, ALL funds, cb subsample of non-entrants
#   with ipw).
# Outputs: AAD_WORK/results/T02_ex1.rds, out/exhibits/T02_ex1.csv, T02_ex1.tex,
#   T02_ex1_numbers.csv.
# rds structure (replaces res_approach_A.rds AND res_01d_attention_cutoff.rds):
#   A1 elements of res_approach_A.rds with the same names: n_inc, n_inc_funds,
#     exit_rate, aa_sep (col 1), aa_val, aa_top (col 2), aa_top_lq, aa_all
#     (fixest coeftables, clustered f & q_idx). The A2/A3 elements of the old file
#     (div_n, div_haz, asym_peri, int_core, int_peri, refill_bins, rd25, rd10) are
#     set to NULL: they belong to superseded designs (Lipper-peer diversion and
#     nh0 <= 200 refill bins) replaced by Tables 4 and 5, and no downstream script
#     reads them.
#   Elements of res_01d_attention_cutoff.rds with the same names: cum_res
#     (cutoff, est_ft, se_ft, est_fkt, se_fkt; = old out/m2_cumulative_cutoffs.csv),
#     joint_ft, joint_fkt (col 5).
#   New: aa_fk (col 3), aa_top_fk (col 4), own_split (list of coeftables dec1,
#     dec2, dec3), stage2 (coeftable of the Stage-2 2SLS), first_stage (coeftable),
#     nobs (per column), n_singletons, n_quarters, ci95_all_rivals_col1.
# Changes vs old scripts:
#   * Fund universe: the old Stage-1 panel kslot_stage1_cre held the hash-random
#     327-fund draw (326 with incumbents). IN$mf_train holds ALL funds of the B01
#     Stage-1 universe (active, Sammon-Shim passive screen, Lipper classes with
#     >= 10 training funds, 20-200 holdings). No fund sampling or caps remain;
#     non-entrants enter only through the builder's choice-based subsample, with
#     ipw weights in the rival averages (as before).
#   * Stage-2 2SLS uses IN$mf_stage2 (all post-screen funds; the old kslot_stage2
#     was already unsampled but not passive-screened).
#   * Own-attractiveness split (old script 20 Part C) is estimated on the Table 2
#     incumbent sample; old script 20 used a different sample (no n_riv >= 10 and
#     no requirement of lagged characteristics).
#   * All quarters 2006-2016 are used (no thinning existed). No bootstrap, no
#     optimiser (OLS/2SLS, clustered SEs).
# Notes on the old code (kept, flagged): rival percentiles are UNWEIGHTED quantiles
#   of val_attr over the subsampled unheld rows (entrants kept with ipw = 1, non-
#   entrants subsampled with ipw > 1), while band means are ipw-weighted. Set
#   RIV_Q_WEIGHTED <- TRUE for ipw-weighted percentiles (population percentiles of
#   unheld peers). Default FALSE reproduces the old definition.
# The 228,911 observations in cols 3-5 of the paper are fixest nobs after
#   fund-by-stock singletons are dropped (235,425 - 6,514); recorded in n_singletons.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
EX <- "T02_ex1"
RIV_Q_WEIGHTED <- FALSE
N_RIV_MIN <- 10L
tic()

# ---- 1. Stock-level instrumented valuation index ------------------------------------
sq <- rd(IN$stock_q, c("k", "qtr", "lme", "lbe", "op", "inv", "dbe", "beta"))
qm <- rd(IN$q_map); qm[, qtr := as.IDate(qtr)]
sq[, qtr := as.IDate(qtr)]
sq <- merge(sq, qm, by = "qtr")
zk <- rd(IN$mf_z_ky, c("q_idx", "k", "z_tot"))
zk[, iv_lme_ky := log(pmax(z_tot, 1e-6))][, z_tot := NULL]
sq <- merge(sq, zk, by = c("k", "q_idx"), all.x = TRUE)
sq <- sq[!is.na(lme) & !is.na(lbe) & !is.na(op) & !is.na(inv) & !is.na(dbe) & !is.na(beta) & !is.na(iv_lme_ky)]
fs_stk <- feols(lme ~ iv_lme_ky + lbe + op + inv + dbe + beta | q_idx, data = sq)
sq[, lme_hat := fitted(fs_stk)]
sq[, m2b_hat := lme_hat - lbe]

s2 <- rd(IN$mf_stage2, c("f", "q_idx", "is_train", "excl_event", "y_ky", "lme", "lbe", "op", "inv", "dbe", "beta", "iv_lme_ky"))
s2 <- s2[is_train == 1L & excl_event == 0L]
s2[, fq_id := .GRP, by = .(f, q_idx)]
m_s2_iv <- feols(y_ky ~ lbe + op + inv + dbe + beta | fq_id | lme ~ iv_lme_ky, data = s2, cluster = ~f)
cf <- coef(m_s2_iv); rm(s2); gc()
cat(sprintf("Stage-2 2SLS b0 = %.4f (SE %.4f)\n", cf[["fit_lme"]], se(m_s2_iv)[["fit_lme"]]))

sq[, val_part  := -(1.0 - cf[["fit_lme"]]) * m2b_hat]
sq[, fund_part := (cf[["fit_lme"]] + cf[["lbe"]]) * lbe + cf[["op"]] * op + cf[["inv"]] * inv +
                  cf[["dbe"]] * dbe + cf[["beta"]] * beta]
sq[, val_attr := val_part + fund_part]
setkey(sq, k, q_idx)
sq[, q_prev := shift(q_idx, 1L), by = k]
sq[, `:=`(
  d_m2b  = fifelse(q_idx - q_prev == 1L, m2b_hat - shift(m2b_hat, 1L), NA_real_),
  d_op   = fifelse(q_idx - q_prev == 1L, op - shift(op, 1L), NA_real_),
  d_inv  = fifelse(q_idx - q_prev == 1L, inv - shift(inv, 1L), NA_real_),
  d_beta = fifelse(q_idx - q_prev == 1L, beta - shift(beta, 1L), NA_real_),
  d_val  = fifelse(q_idx - q_prev == 1L, val_attr - shift(val_attr, 1L), NA_real_)), by = k]
sq_chg <- sq[!is.na(d_m2b) & !is.na(d_op) & !is.na(d_inv) & !is.na(d_beta),
             .(k, q_idx, m2b_hat, op, lbe, inv, beta, val_attr, val_part, fund_part, d_val)]
rm(sq); gc()
toc("valuation index built")

# ---- 2. Stage-1 training panel (all funds) ---------------------------------------------
s1 <- rd(IN$mf_train, c("f", "q_idx", "lipper", "k", "D", "D_l1", "ipw"))
s1 <- merge(s1, sq_chg, by = c("k", "q_idx"))
cat(sprintf("Stage-1 rows with characteristics: %s (%s funds)\n", format(nrow(s1), big.mark = ","), uniqueN(s1$f)))

wq <- function(x, w, p) {           # weighted quantile (lower), for RIV_Q_WEIGHTED
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]) / sum(w)
  vapply(p, function(pp) x[which(cw >= pp)[1L]], numeric(1))
}
probs <- c(0.50, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95)
riv <- s1[D_l1 == 0L, {
  qs <- if (RIV_Q_WEIGHTED) wq(val_attr, ipw, probs) else quantile(val_attr, probs = probs, na.rm = TRUE, names = FALSE)
  names(qs) <- c("q50", "q70", "q75", "q80", "q85", "q90", "q95")
  wm <- function(idx) if (any(idx)) weighted.mean(val_attr[idx], ipw[idx], na.rm = TRUE) else NA_real_
  top <- val_attr >= qs[["q90"]]
  .(top05 = wm(val_attr >= qs[["q95"]]), top10 = wm(top), top15 = wm(val_attr >= qs[["q85"]]),
    top20 = wm(val_attr >= qs[["q80"]]), top25 = wm(val_attr >= qs[["q75"]]), top30 = wm(val_attr >= qs[["q70"]]),
    top50 = wm(val_attr >= qs[["q50"]]), all100 = weighted.mean(val_attr, ipw, na.rm = TRUE),
    b_90_100 = wm(top), b_80_90 = wm(val_attr >= qs[["q80"]] & val_attr < qs[["q90"]]),
    b_70_80 = wm(val_attr >= qs[["q70"]] & val_attr < qs[["q80"]]),
    b_50_70 = wm(val_attr >= qs[["q50"]] & val_attr < qs[["q70"]]), b_00_50 = wm(val_attr < qs[["q50"]]),
    riv_l_m2b = weighted.mean(m2b_hat, ipw, na.rm = TRUE), riv_l_op = weighted.mean(op, ipw, na.rm = TRUE),
    riv_d_val = weighted.mean(d_val, ipw, na.rm = TRUE),
    top_d_val = if (any(top)) weighted.mean(d_val[top], ipw[top], na.rm = TRUE) else NA_real_,
    n_riv = .N)
}, by = .(f, q_idx)]
toc("rival summaries done")

inc_dt <- merge(s1[D_l1 == 1L], riv[n_riv >= N_RIV_MIN], by = c("f", "q_idx"))
rm(s1); gc()
inc_dt[, switch_out := 1L - D]
inc_dt[, fk_id := .GRP, by = .(f, k)]
inc_dt[, lq_id := .GRP, by = .(lipper, q_idx)]
inc_dt[, `:=`(riv_l_val = all100, top_l_val = top10,
              rel_l_val = val_attr - all100, rel_l_m2b = m2b_hat - riv_l_m2b, rel_l_op = op - riv_l_op)]
cat(sprintf("Incumbent transitions N = %d (%d funds, %d quarters), exit rate %.2f%%\n",
            nrow(inc_dt), uniqueN(inc_dt$f), uniqueN(inc_dt$q_idx), 100 * mean(inc_dt$switch_out)))

# ---- 3. Table 2 and related regressions ------------------------------------------------
CL <- ~f + q_idx
m_aa_sep    <- feols(switch_out ~ val_attr + riv_l_val | f + q_idx,     inc_dt, cluster = CL)   # col 1
m_aa_top    <- feols(switch_out ~ val_attr + top_l_val | f + q_idx,     inc_dt, cluster = CL)   # col 2
m_aa_fk     <- feols(switch_out ~ val_attr + riv_l_val | fk_id + q_idx, inc_dt, cluster = CL)   # col 3
m_aa_top_fk <- feols(switch_out ~ val_attr + top_l_val | fk_id + q_idx, inc_dt, cluster = CL)   # col 4
m_aa_val    <- feols(switch_out ~ val_attr + rel_l_val | f + q_idx,     inc_dt, cluster = CL)
m_aa_all    <- feols(switch_out ~ m2b_hat + op + rel_l_m2b + rel_l_op | fk_id + q_idx, inc_dt, cluster = CL)
m_aa_top_lq <- feols(switch_out ~ d_val + top_d_val | f + lq_id,        inc_dt, cluster = CL)
bands <- "b_90_100 + b_80_90 + b_70_80 + b_50_70 + b_00_50"
mj1 <- feols(as.formula(paste("switch_out ~ val_attr +", bands, "| f + q_idx")),     inc_dt, cluster = CL)
mj2 <- feols(as.formula(paste("switch_out ~ val_attr +", bands, "| fk_id + q_idx")), inc_dt, cluster = CL)  # col 5
cuts <- c("top05", "top10", "top15", "top20", "top25", "top30", "top50", "all100")
cum_res <- rbindlist(lapply(cuts, function(v) {
  m1 <- feols(as.formula(paste0("switch_out ~ val_attr + ", v, " | f + q_idx")), inc_dt, cluster = CL)
  m2 <- feols(as.formula(paste0("switch_out ~ val_attr + ", v, " | fk_id + q_idx")), inc_dt, cluster = CL)
  data.table(cutoff = v, est_ft = coef(m1)[[v]], se_ft = se(m1)[[v]], est_fkt = coef(m2)[[v]], se_fkt = se(m2)[[v]])
}))
print(cum_res)
# Own-attractiveness split (old script 20 Part C), on the Table 2 sample
m_dec1 <- feols(switch_out ~ val_part + fund_part | f + q_idx, inc_dt, cluster = CL)
m_dec2 <- feols(switch_out ~ val_part + fund_part | fk_id + q_idx, inc_dt, cluster = CL)
m_dec3 <- feols(switch_out ~ m2b_hat + lbe + op + inv + beta | fk_id + q_idx, inc_dt, cluster = CL)
print(etable(m_aa_sep, m_aa_top, m_aa_fk, m_aa_top_fk, mj2))
toc("regressions done")

# ---- 4. Save ------------------------------------------------------------------------------
b1 <- coef(m_aa_sep)[["riv_l_val"]]; s1b <- se(m_aa_sep)[["riv_l_val"]]
res <- list(
  n_inc = nrow(inc_dt), n_inc_funds = uniqueN(inc_dt$f), exit_rate = mean(inc_dt$switch_out),
  aa_sep = coeftable(m_aa_sep), aa_val = coeftable(m_aa_val), aa_top = coeftable(m_aa_top),
  aa_top_lq = coeftable(m_aa_top_lq), aa_all = coeftable(m_aa_all),
  div_n = NULL, div_haz = NULL, asym_peri = NULL, int_core = NULL, int_peri = NULL,
  refill_bins = NULL, rd25 = NULL, rd10 = NULL,
  cum_res = cum_res, joint_ft = coeftable(mj1), joint_fkt = coeftable(mj2),
  aa_fk = coeftable(m_aa_fk), aa_top_fk = coeftable(m_aa_top_fk),
  own_split = list(dec1 = coeftable(m_dec1), dec2 = coeftable(m_dec2), dec3 = coeftable(m_dec3)),
  stage2 = coeftable(m_s2_iv), first_stage = coeftable(fs_stk),
  nobs = c(col1 = nobs(m_aa_sep), col2 = nobs(m_aa_top), col3 = nobs(m_aa_fk), col4 = nobs(m_aa_top_fk), col5 = nobs(mj2)),
  n_singletons = nrow(inc_dt) - nobs(m_aa_fk), n_quarters = uniqueN(inc_dt$q_idx),
  ci95_all_rivals_col1 = b1 + c(-1, 1) * qnorm(0.975) * s1b,
  riv_q_weighted = RIV_Q_WEIGHTED)

g <- function(m, v) if (v %in% names(coef(m))) c(coef(m)[[v]], se(m)[[v]]) else c(NA_real_, NA_real_)
rows <- list(own = c("val_attr"), all = c("riv_l_val"), top10 = c("top_l_val", "b_90_100"),
             b80 = "b_80_90", b70 = "b_70_80", b50 = "b_50_70", b00 = "b_00_50")
mods <- list(m_aa_sep, m_aa_top, m_aa_fk, m_aa_top_fk, mj2)
tab <- rbindlist(lapply(names(rows), function(r) {
  vals <- lapply(mods, function(m) { v <- intersect(rows[[r]], names(coef(m))); if (length(v)) g(m, v[1]) else c(NA, NA) })
  data.table(row = r, stat = c("est", "se"), c1 = vals[[1]], c2 = vals[[2]], c3 = vals[[3]], c4 = vals[[4]], c5 = vals[[5]])
}))
tab <- rbind(tab, data.table(row = "N_obs", stat = "n", c1 = nobs(m_aa_sep), c2 = nobs(m_aa_top), c3 = nobs(m_aa_fk),
                             c4 = nobs(m_aa_top_fk), c5 = nobs(mj2)))
save_exhibit(EX, tab, res)

star <- function(b, s) { if (is.na(b)) return(""); p <- 2 * pnorm(-abs(b / s)); if (p < .01) "\\sym{***}" else if (p < .05) "\\sym{**}" else if (p < .1) "\\sym{*}" else "" }
lab <- c(own = "Own attractiveness ($\\hat{\\delta}^{\\mathrm{val}}_{kt}$)", all = "All unheld Lipper peers ($\\bar{\\delta}^{\\mathrm{val}}_{f,-S,t}$)",
         top10 = "Unheld peers: 90--100th pct (Top 10\\%)", b80 = "Unheld peers: 80--90th pct", b70 = "Unheld peers: 70--80th pct",
         b50 = "Unheld peers: 50--70th pct", b00 = "Unheld peers: 0--50th pct")
tex <- character()
for (r in names(rows)) {
  e <- tab[row == r & stat == "est"]; s <- tab[row == r & stat == "se"]
  ce <- vapply(paste0("c", 1:5), function(c) if (is.na(e[[c]])) "" else sprintf("$%.4f$%s", e[[c]], star(e[[c]], s[[c]])), "")
  cs <- vapply(paste0("c", 1:5), function(c) if (is.na(s[[c]])) "" else sprintf("$(%.4f)$", s[[c]]), "")
  tex <- c(tex, paste(lab[[r]], paste(ce, collapse = " & "), sep = " & ") |> paste("\\\\"),
           paste("", paste(cs, collapse = " & "), sep = " & ") |> paste("\\\\[3pt]"))
}
tex <- c(tex, paste("Observations &", paste(sprintf("$%s$", format(unlist(tab[row == "N_obs", c1:c5]), big.mark = "{,}")), collapse = " & "), "\\\\"))
writeLines(tex, p_exh(paste0(EX, ".tex")))

# ---- 5. Numbers quoted in the paper -------------------------------------------------------
oA <- readRDS(file.path(OLD_WORK, "res_approach_A.rds"))
oD <- readRDS(file.path(OLD_WORK, "res_01d_attention_cutoff.rds"))
oc <- old_csv("m2_cumulative_cutoffs.csv")
nb <- function(key, value, old, note = "") data.table(key_ = key, value = value, old_value = old, note = note)
nums <- rbindlist(list(
  nb("col1_own", coef(m_aa_sep)[["val_attr"]], oA$aa_sep["val_attr", 1], "Table 2 col 1; text -0.0268"),
  nb("col1_own_se", se(m_aa_sep)[["val_attr"]], oA$aa_sep["val_attr", 2]),
  nb("col1_all", b1, oA$aa_sep["riv_l_val", 1], "text -0.0022"),
  nb("col1_all_se", s1b, oA$aa_sep["riv_l_val", 2], "footnote SE 0.0170"),
  nb("col1_all_ci_lo", res$ci95_all_rivals_col1[1], oA$aa_sep["riv_l_val", 1] - qnorm(0.975) * oA$aa_sep["riv_l_val", 2], "footnote CI -0.0355"),
  nb("col1_all_ci_hi", res$ci95_all_rivals_col1[2], oA$aa_sep["riv_l_val", 1] + qnorm(0.975) * oA$aa_sep["riv_l_val", 2], "footnote CI 0.0311"),
  nb("col2_own", coef(m_aa_top)[["val_attr"]], oA$aa_top["val_attr", 1], "Table 2 col 2"),
  nb("col2_own_se", se(m_aa_top)[["val_attr"]], oA$aa_top["val_attr", 2]),
  nb("col2_top10", coef(m_aa_top)[["top_l_val"]], oA$aa_top["top_l_val", 1], "text 0.0226"),
  nb("col2_top10_se", se(m_aa_top)[["top_l_val"]], oA$aa_top["top_l_val", 2]),
  nb("col3_own", coef(m_aa_fk)[["val_attr"]], 0.0100, "text 0.0100; old not saved (paper)"),
  nb("col3_own_se", se(m_aa_fk)[["val_attr"]], 0.0041, "old from paper"),
  nb("col3_all", coef(m_aa_fk)[["riv_l_val"]], oD$cum_res[cutoff == "all100", est_fkt], "text -0.0034"),
  nb("col3_all_se", se(m_aa_fk)[["riv_l_val"]], oD$cum_res[cutoff == "all100", se_fkt]),
  nb("col4_own", coef(m_aa_top_fk)[["val_attr"]], 0.0098, "old from paper"),
  nb("col4_own_se", se(m_aa_top_fk)[["val_attr"]], 0.0041, "old from paper"),
  nb("col4_top10", coef(m_aa_top_fk)[["top_l_val"]], oD$cum_res[cutoff == "top10", est_fkt], "text 0.0249"),
  nb("col4_top10_se", se(m_aa_top_fk)[["top_l_val"]], oD$cum_res[cutoff == "top10", se_fkt]),
  rbindlist(lapply(c("val_attr", "b_90_100", "b_80_90", "b_70_80", "b_50_70", "b_00_50"), function(v) rbind(
    nb(paste0("col5_", v), coef(mj2)[[v]], oD$joint_fkt[v, 1], if (v == "b_80_90") "Table 2 col 5; text 0.0747" else "Table 2 col 5"),
    nb(paste0("col5_", v, "_se"), se(mj2)[[v]], oD$joint_fkt[v, 2])))),
  nb("nobs_col1_2", nobs(m_aa_sep), oA$n_inc, "235,425"),
  nb("nobs_col3_5", nobs(m_aa_fk), 228911, "228,911 = fixest nobs after singleton removal; old from paper"),
  nb("n_singletons", res$n_singletons, 6514, "caption 6,514 singletons; old from paper"),
  nb("exit_rate_pct", 100 * mean(inc_dt$switch_out), 100 * oA$exit_rate, "caption mean 11.66%"),
  nb("n_funds", uniqueN(inc_dt$f), oA$n_inc_funds, "caption 326 funds (old 327-fund draw)"),
  nb("n_quarters", uniqueN(inc_dt$q_idx), 43, "caption 43 quarters; old from paper"),
  rbindlist(lapply(cuts, function(v) rbind(
    nb(paste0("ladder_fkt_", v), cum_res[cutoff == v, est_fkt], oc[cutoff == v, est_fkt], "text cutoff ladder (fund x stock FE)"),
    nb(paste0("ladder_fkt_", v, "_se"), cum_res[cutoff == v, se_fkt], oc[cutoff == v, se_fkt]),
    nb(paste0("ladder_ft_", v), cum_res[cutoff == v, est_ft], oc[cutoff == v, est_ft], "not quoted; fund FE version"))))
))
save_numbers(EX, nums)
toc("T02 done")
