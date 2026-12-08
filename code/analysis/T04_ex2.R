# ==============================================================================
# Attentive Asset Demand - exhibit T04 (Table 4, tab:ex2)
# File: code/analysis/T04_ex2.R
# Purpose: Net portfolio replacement (Refill = new purchases - non-target exits)
#   around completed US 100%-cash acquisitions, by pre-deal target stake, with
#   the in-text decomposition into gross entries and avoided non-target exits and
#   the S&P 500 / non-S&P 500 target split (Section 4.3).
# Ports: code/01b_refine_A2_A3_within_fund.R (Test A3 part: Table 4 cols 1-3)
#        code/20_m1_m2_m2minor_diagnostics.R Part A (decomposition, S&P split)
# Inputs: iia.duckdb fea/ev/h, flows2.parquet, IN$mf_fq (fund universe),
#   F:/WRDS crsp_a_indexes/dsp500list. All via code/analysis/_cash_merger_base.R.
# Outputs: AAD_WORK/results/T04_ex2.rds, out/exhibits/T04_ex2.csv, T04_ex2.tex,
#   T04_ex2_numbers.csv.
# rds structure (replaces res_approach_A_refined.rds; same element names):
#   ref_all, ref_bins, rd50, rd25 : fixest coeftables (clustered eid & f)
#   div2_wf                       : NULL. The within-fund Lipper-peer 2x2 diversion
#                                   of old 01b (Test A2) is not quoted in the paper,
#                                   is superseded by Table 5, and is not ported.
#   plus new elements: t3_decomp (data.table, = old out/m2minor_table3_decomp.csv,
#   one row per sample, controls as in old script 20), t3_decomp_t4ctrl (same with
#   the Table-4 control set incl. nh0_ex), n (list of sample counts), sp500 (deal
#   counts), flow (sample flow), nobs (fixest nobs per column).
# Changes vs old scripts:
#   * Fund universe: funds must be in IN$mf_fq (active, Sammon-Shim passive screen)
#     in the year of r0. The old sample used every fund in iia.fea (no fund
#     sampling, no passive screen). Event exclusions, 20 <= nh0 <= 100 band, flow
#     merge and 1% tail screens are unchanged.
#   * S&P 500 membership flag via a non-equi join instead of a row loop (same rule:
#     target in dsp500list on the first r0 of the deal).
#   * No bootstrap, no optimiser in this exhibit (OLS with clustered SEs).
# Notes on the old code: the paper calls the decomposition sample "unscreened"
#   (N = 111,400) as opposed to the 1%-screened Table 4 sample (N = 111,039). In
#   old script 20 both samples carry the same 1% tail screens; 111,400 is nrow()
#   while 111,039 is fixest nobs() after singleton removal, and script 20 omits
#   the nh0_ex control. Both versions are reported here (t3_decomp, t3_decomp_t4ctrl).
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_cash_merger_base.R"))
EX <- "T04_ex2"
tic()

# ---- 1. Fund-deal sample --------------------------------------------------------
cnt <- build_cm_counts()
cnt[, wj_bin := fcase(
  wj == 0,        "0_nonholder",
  wj_pct <= 0.10, "1_micro_le10bp",
  wj_pct <= 0.25, "2_tiny_10to25bp",
  wj_pct <= 0.75, "3_small_25to75bp",
  wj_pct <= 2.00, "4_med_75to200bp",
  default =       "5_large_gt200bp")]
toc("sample built")

# ---- 2. Table 4 columns (old 01b) ---------------------------------------------------
m_ref_all  <- feols(refill ~ holder + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt, cluster = ~eid + f)
m_ref_bins <- feols(refill ~ i(wj_bin, ref = "0_nonholder") + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt, cluster = ~eid + f)
m_rd50     <- feols(refill ~ holder + wj_pct + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt[wj_pct <= 0.50], cluster = ~eid + f)
m_rd25     <- feols(refill ~ holder + wj_pct + flow2 + nh0_ex + lnh0 + win_d | eid + f, cnt[wj_pct <= 0.25], cluster = ~eid + f)
print(etable(m_ref_all, m_ref_bins, m_rd50, m_rd25))

# ---- 3. Decomposition and S&P 500 split (old 20, Part A) ------------------------------
con_m <- db_connect_mem()
sp5 <- db_query(con_m, sprintf("
  SELECT CAST(permno AS INTEGER) AS j, CAST(start AS DATE) AS sp_s, CAST(ending AS DATE) AS sp_e
  FROM read_parquet('%s')", p_wrds("crsp_a_indexes/dsp500list")))
dbDisconnect(con_m, shutdown = TRUE)
sp5[, `:=`(sp_s = as.IDate(sp_s), sp_e = as.IDate(sp_e))]
ev_u <- cnt[, .(j = as.integer(j[1]), r0 = min(r0)), by = eid]
hit <- sp5[ev_u, on = .(j, sp_s <= r0, sp_e >= r0), nomatch = 0L, .(eid = i.eid)]
ev_u[, is_sp500 := as.integer(eid %in% hit$eid)]
cnt <- merge(cnt, ev_u[, .(eid, is_sp500)], by = "eid", all.x = TRUE)
cat(sprintf("Fund-deals %d (%d holders, %d deals). S&P 500 target deals: %d / %d (%.1f%%)\n",
            nrow(cnt), sum(cnt$holder), uniqueN(cnt$eid), sum(ev_u$is_sp500), nrow(ev_u),
            100 * mean(ev_u$is_sp500)))

run_t3 <- function(dt, label, ctrl) {
  fm <- function(y) as.formula(sprintf("%s ~ holder + %s | eid + f", y, ctrl))
  m_ref <- feols(fm("refill"),   dt, cluster = ~eid + f, notes = FALSE)
  m_ent <- feols(fm("n_ent"),    dt, cluster = ~eid + f, notes = FALSE)
  m_ex  <- feols(fm("n_oth_ex"), dt, cluster = ~eid + f, notes = FALSE)
  data.table(sample = label, N = nrow(dt), N_obs = nobs(m_ref), N_holders = sum(dt$holder),
             refill = cm_b(m_ref, "holder"), se_refill = cm_se(m_ref, "holder"),
             n_ent = cm_b(m_ent, "holder"), se_ent = cm_se(m_ent, "holder"),
             n_oth_ex = cm_b(m_ex, "holder"), se_ex = cm_se(m_ex, "holder"))
}
t3_samples <- function(ctrl) rbindlist(list(
  run_t3(cnt, "All_deals", ctrl),
  run_t3(cnt[wj == 0 | wj <= 0.001], "Micro_wj_le_10bp", ctrl),
  run_t3(cnt[is_sp500 == 0L], "Non_SP500_targets", ctrl),
  run_t3(cnt[is_sp500 == 0L & (wj == 0 | wj <= 0.001)], "Non_SP500_Micro_le_10bp", ctrl),
  run_t3(cnt[is_sp500 == 1L], "SP500_targets", ctrl)))
t3_decomp        <- t3_samples("flow2 + lnh0 + win_d")            # old script 20 controls
t3_decomp_t4ctrl <- t3_samples("flow2 + nh0_ex + lnh0 + win_d")   # Table 4 controls
print(t3_decomp); print(t3_decomp_t4ctrl)
toc("regressions done")

# ---- 4. Save ---------------------------------------------------------------------
res <- list(
  ref_all = coeftable(m_ref_all), ref_bins = coeftable(m_ref_bins),
  rd50 = coeftable(m_rd50), rd25 = coeftable(m_rd25),
  div2_wf = NULL,
  t3_decomp = t3_decomp, t3_decomp_t4ctrl = t3_decomp_t4ctrl,
  n = list(N = nrow(cnt), N_holders = sum(cnt$holder), N_deals = uniqueN(cnt$eid),
           N_funds = uniqueN(cnt$f), N_rd50 = nrow(cnt[wj_pct <= 0.50]),
           bins = cnt[, .N, by = wj_bin][order(wj_bin)]),
  nobs = c(ref_all = nobs(m_ref_all), ref_bins = nobs(m_ref_bins), rd50 = nobs(m_rd50), rd25 = nobs(m_rd25)),
  sp500 = list(n_deals = nrow(ev_u), n_sp500 = sum(ev_u$is_sp500), share = mean(ev_u$is_sp500)),
  flow = attr(cnt, "flow"), univ_rule = CM_UNIV_RULE)

bins <- c("1_micro_le10bp", "2_tiny_10to25bp", "3_small_25to75bp", "4_med_75to200bp", "5_large_gt200bp")
bterm <- paste0("wj_bin::", bins)
tab <- data.table(
  row = c("holder", bins, "wj_pct", "N_obs"),
  col1_est = c(cm_b(m_ref_all, "holder"), rep(NA, 5), NA, nobs(m_ref_all)),
  col1_se  = c(cm_se(m_ref_all, "holder"), rep(NA, 5), NA, NA),
  col2_est = c(NA, cm_b(m_ref_bins, bterm), NA, nobs(m_ref_bins)),
  col2_se  = c(NA, cm_se(m_ref_bins, bterm), NA, NA),
  col3_est = c(cm_b(m_rd50, "holder"), rep(NA, 5), cm_b(m_rd50, "wj_pct"), nobs(m_rd50)),
  col3_se  = c(cm_se(m_rd50, "holder"), rep(NA, 5), cm_se(m_rd50, "wj_pct"), NA))
save_exhibit(EX, tab, res)

# .tex fragment (body rows only)
star <- function(b, s) { p <- 2 * pnorm(-abs(b / s)); fifelse(p < .01, "\\sym{***}", fifelse(p < .05, "\\sym{**}", fifelse(p < .1, "\\sym{*}", ""))) }
fmt <- function(b, s, d = 3) if (is.na(b)) c("", "") else c(sprintf("$%.*f$%s", d, b, star(b, s)), sprintf("$(%.*f)$", d, s))
lab <- c("Target holder ($\\mathbf{1}\\{w_{fj} > 0\\}$)", "Micro stakes ($0 < w_{fj} \\le 0.10\\%$)",
         "Tiny stakes ($0.10\\% < w_{fj} \\le 0.25\\%$)", "Small stakes ($0.25\\% < w_{fj} \\le 0.75\\%$)",
         "Medium stakes ($0.75\\% < w_{fj} \\le 2.00\\%$)", "Large stakes ($w_{fj} > 2.00\\%$)",
         "Target weight ($w_{fj}$, in \\%)")
tex <- character()
for (i in 1:7) {
  c1 <- fmt(tab$col1_est[i], tab$col1_se[i]); c2 <- fmt(tab$col2_est[i], tab$col2_se[i]); c3 <- fmt(tab$col3_est[i], tab$col3_se[i])
  tex <- c(tex, sprintf("%s & %s & %s & %s \\\\", lab[i], c1[1], c2[1], c3[1]),
           sprintf(" & %s & %s & %s \\\\[3pt]", c1[2], c2[2], c3[2]))
}
tex <- c(tex, sprintf("Observations & $%s$ & $%s$ & $%s$ \\\\", format(nobs(m_ref_all), big.mark = "{,}"),
                      format(nobs(m_ref_bins), big.mark = "{,}"), format(nobs(m_rd50), big.mark = "{,}")))
writeLines(tex, p_exh(paste0(EX, ".tex")))

# ---- 5. Numbers quoted in the paper ------------------------------------------------
oldA <- readRDS(file.path(OLD_WORK, "res_approach_A_refined.rds"))
od <- old_csv("m2minor_table3_decomp.csv")
dn <- t3_decomp
nb <- function(key, value, old, note = "") data.table(key_ = key, value = value, old_value = old, note = note)
nums <- rbindlist(list(
  nb("col1_holder", cm_b(m_ref_all, "holder"), oldA$ref_all["holder", 1], "Table 4 col 1; abstract/intro 0.882"),
  nb("col1_holder_se", cm_se(m_ref_all, "holder"), oldA$ref_all["holder", 2]),
  rbindlist(lapply(seq_along(bins), function(i) rbind(
    nb(paste0("col2_", bins[i]), cm_b(m_ref_bins, bterm[i]), oldA$ref_bins[bterm[i], 1],
       if (i == 1) "Table 4 col 2; intro 0.959" else "Table 4 col 2"),
    nb(paste0("col2_", bins[i], "_se"), cm_se(m_ref_bins, bterm[i]), oldA$ref_bins[bterm[i], 2])))),
  nb("col3_holder", cm_b(m_rd50, "holder"), oldA$rd50["holder", 1], "Table 4 col 3 RD jump"),
  nb("col3_holder_se", cm_se(m_rd50, "holder"), oldA$rd50["holder", 2]),
  nb("col3_wj_pct", cm_b(m_rd50, "wj_pct"), oldA$rd50["wj_pct", 1], "RD slope on stake"),
  nb("col3_wj_pct_se", cm_se(m_rd50, "wj_pct"), oldA$rd50["wj_pct", 2]),
  nb("nobs_col1_col2", nobs(m_ref_all), 111039, "Table 4 Observations (fixest nobs); old from paper"),
  nb("nobs_col3", nobs(m_rd50), 93652, "old from paper"),
  nb("n_target_holders", sum(cnt$holder), od[sample == "All_deals", N_holders], "caption 20,676"),
  nb("decomp_N", dn[sample == "All_deals", N], od[sample == "All_deals", N], "text N = 111,400 fund-deals (nrow)"),
  nb("decomp_refill", dn[sample == "All_deals", refill], od[sample == "All_deals", refill], "text +0.858; also intro 0.858"),
  nb("decomp_refill_se", dn[sample == "All_deals", se_refill], od[sample == "All_deals", se_refill]),
  nb("decomp_n_ent", dn[sample == "All_deals", n_ent], od[sample == "All_deals", n_ent], "text +0.215; intro 0.215"),
  nb("decomp_n_ent_se", dn[sample == "All_deals", se_ent], od[sample == "All_deals", se_ent]),
  nb("decomp_n_oth_ex", dn[sample == "All_deals", n_oth_ex], od[sample == "All_deals", n_oth_ex], "text -0.643; intro -0.643"),
  nb("decomp_n_oth_ex_se", dn[sample == "All_deals", se_ex], od[sample == "All_deals", se_ex]),
  nb("decomp_share_entries", dn[sample == "All_deals", n_ent / refill], od[sample == "All_deals", n_ent / refill], "text 'one-quarter'"),
  nb("nonsp_N", dn[sample == "Non_SP500_targets", N], od[sample == "Non_SP500_targets", N], "text 105,699 fund-deals"),
  nb("nonsp_refill", dn[sample == "Non_SP500_targets", refill], od[sample == "Non_SP500_targets", refill], "text 0.823"),
  nb("nonsp_refill_se", dn[sample == "Non_SP500_targets", se_refill], od[sample == "Non_SP500_targets", se_refill], "text SE 0.074"),
  nb("sp500_deals", sum(ev_u$is_sp500), 62, "text 62 of 2,172; old from paper"),
  nb("n_deals", nrow(ev_u), 2172, "text 2,172 deals; old from paper"),
  nb("sp500_share_pct", 100 * mean(ev_u$is_sp500), 2.9, "text 2.9%; data section 97.1% non-S&P")
))
save_numbers(EX, nums)
toc("T04 done")
