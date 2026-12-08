# ==============================================================================
# Attentive Asset Demand - exhibit T15 (Appendix Table: tab:app_sue_sym)
# File: code/analysis/T15_sue_symmetry.R
# Purpose: Non-price cutoff-units symmetry and busy-day distraction tests using
#   quarterly standardized unexpected earnings (SUE) and earnings announcement
#   date crowding (Hirshleifer, Lim, and Teoh 2009) on the 2017-2023 active US
#   mutual fund holdout panel:
#   Panel A: Held vs. Unheld SUE logit slopes in cutoff units (exact S76 design).
#   Panel B: Busy-day earnings distraction (SUE x 1{top-quintile daily rdq count})
#            separately for unheld entries (D_l1 = 0) and held retentions (D_l1 = 1).
# Inputs: IN$mf_test, IN$ibes_q, IN$q_map, p_res("S47_exact_cutoff_mf.rds"),
#   F:/WRDS comp_na_daily_all/fundq and crsp_a_ccm/ccmxpf_lnkhist.
# Outputs: AAD_WORK/results/T15_sue_symmetry.rds,
#   out/exhibits/T15_sue_symmetry.{csv,tex,numbers.csv}.
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."),
                 "code", "analysis", "_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "T15_sue_symmetry"
set.seed(20261206)
tic()

# ---- 1. Build Compustat seasonal random-walk SUE + rdq busy-day indicator ----
con <- db_connect_mem()
fq <- setDT(dbGetQuery(con, sprintf("
  SELECT f.gvkey, CAST(f.datadate AS DATE) AS datadate, CAST(f.rdq AS DATE) AS rdq,
         f.epspxq, f.ajexq, f.prccq,
         CAST(l.lpermno AS INTEGER) AS k
  FROM read_parquet('%s') f
  JOIN read_parquet('%s') l
    ON f.gvkey = l.gvkey
   AND l.linktype IN ('LU', 'LC')
   AND l.linkprim IN ('P', 'C')
   AND CAST(f.datadate AS DATE) >= CAST(l.linkdt AS DATE)
   AND (l.linkenddt IS NULL OR CAST(f.datadate AS DATE) <= CAST(l.linkenddt AS DATE))
  WHERE f.indfmt = 'INDL' AND f.datafmt = 'STD' AND f.popsrc = 'D' AND f.consol = 'C'
    AND f.rdq IS NOT NULL
    AND CAST(f.rdq AS DATE) BETWEEN DATE '2014-01-01' AND DATE '2024-03-31'
", p_wrds("comp_na_daily_all/fundq"), p_wrds("crsp_a_ccm/ccmxpf_lnkhist"))))
dbDisconnect(con, shutdown = TRUE)

fq[, `:=`(datadate = as.IDate(datadate), rdq = as.IDate(rdq))]
fq[, eps_adj := epspxq / pmax(ajexq, 1e-6)]
fq[, prc_adj := prccq  / pmax(ajexq, 1e-6)]
fq <- unique(fq[!is.na(eps_adj) & !is.na(prc_adj) & prc_adj > 1], by = c("k", "datadate"))
setorder(fq, k, datadate)

fq[, `:=`(
  eps_l4 = shift(eps_adj, 4L),
  dt_l4  = as.integer(datadate - shift(datadate, 4L)),
  prc_l1 = shift(prc_adj, 1L)
), by = k]
fq[dt_l4 >= 330 & dt_l4 <= 400 & !is.na(prc_l1) & prc_l1 > 1,
   sue_raw := (eps_adj - eps_l4) / prc_l1]

day_cnt <- fq[, .(n_ann_day = uniqueN(k)), by = rdq]
fq <- merge(fq, day_cnt, by = "rdq")

qm <- rd(IN$q_map, c("qtr", "q_idx"))
qm[, qtr := as.IDate(qtr)]
setorder(qm, qtr)
fq[, q_idx := qm[fq, on = .(qtr >= rdq), mult = "first", x.q_idx]]
fq <- fq[!is.na(q_idx) & !is.na(sue_raw)]

fq[, sue := {
  qs <- quantile(sue_raw, c(0.01, 0.99), na.rm = TRUE)
  x <- pmin(pmax(sue_raw, qs[1]), qs[2])
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}, by = q_idx]
fq[, busy_day := as.integer(n_ann_day >= quantile(n_ann_day, 0.80, na.rm = TRUE)), by = q_idx]
fq <- fq[order(k, q_idx, rdq)][, .SD[.N], by = .(k, q_idx)]
toc("SUE panel built")

# ---- 2. Load 2017-2023 active mutual-fund holdout (all held + 10% unheld) ----
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
raw <- rd(IN$mf_test, EC_RAW_COLS)
te  <- ec_prep_mf(raw, s47$b_s2, s47$bf_tr, is_test = TRUE, filter = "nh"); rm(raw); gc(FALSE)
setorder(te, f, q_idx, k)
te_sub <- rbind(te[D_l1 == 1L], te[D_l1 == 0L][runif(.N) < 0.10])
rm(te); gc(FALSE)

ib <- rd(IN$ibes_q, c("k", "q_idx", "lme_l1"))
ib[, `:=`(k = as.integer(k), q_idx = as.integer(q_idx))]
ib <- unique(ib[!is.na(lme_l1)], by = c("k", "q_idx"))

te_sub[, `:=`(k_ = as.integer(k), q_ = as.integer(q_idx), f_ = as.integer(f))]
te_sub <- merge(te_sub, ib[, .(k_ = k, q_ = q_idx, lme_l1)], by = c("k_", "q_"), all.x = TRUE)
te_sub <- merge(te_sub, fq[, .(k_ = k, q_ = q_idx, sue, busy_day)], by = c("k_", "q_"), all.x = TRUE)

subA <- te_sub[!is.na(sue) & !is.na(lme_l1) & !is.na(del)]
subA[, `:=`(
  fq_hu = paste0(f_, "_", q_, "_", D_l1),
  fq    = paste0(f_, "_", q_),
  sue_U = fifelse(D_l1 == 0L, sue, 0),
  sue_H = fifelse(D_l1 == 1L, sue, 0),
  lme_U = fifelse(D_l1 == 0L, lme_l1, 0),
  lme_H = fifelse(D_l1 == 1L, lme_l1, 0),
  del_U = fifelse(D_l1 == 0L, del, 0),
  del_H = fifelse(D_l1 == 1L, del, 0),
  sue_x_busy = sue * busy_day
)]

# ---- 3. Panel A: Held vs Unheld SUE cutoff-units symmetry --------------------
mA <- feglm(D ~ sue_U + sue_H + lme_U + lme_H + del_U + del_H | fq_hu,
            subA, family = binomial(), cluster = ~f_ + k_, notes = FALSE)
bA <- coef(mA)[c("sue_U", "sue_H")]
VA <- vcov(mA)[c("sue_U", "sue_H"), c("sue_U", "sue_H")]
b_U <- unname(bA["sue_U"]); se_U <- sqrt(VA[1, 1]); t_U <- b_U / se_U
b_H <- unname(bA["sue_H"]); se_H <- sqrt(VA[2, 2]); t_H <- b_H / se_H
diff_HU <- b_H - b_U; se_HU <- sqrt(VA[1, 1] + VA[2, 2] - 2 * VA[1, 2])
t_HU <- diff_HU / se_HU; p_HU <- 2 * pnorm(-abs(t_HU))

# ---- 4. Panel B: Busy-day earnings distraction -------------------------------
mB_U <- feglm(D ~ sue + busy_day + sue_x_busy + lme_l1 + del | fq,
              subA[D_l1 == 0L], family = binomial(), cluster = ~f_ + k_, notes = FALSE)
mB_H <- feglm(D ~ sue + busy_day + sue_x_busy + lme_l1 + del | fq,
              subA[D_l1 == 1L], family = binomial(), cluster = ~f_ + k_, notes = FALSE)

get_c <- function(m, nm) {
  est <- unname(coef(m)[nm]); s <- unname(se(m)[nm]); tt <- est / s; pp <- 2 * pnorm(-abs(tt))
  list(est = est, se = s, t = tt, p = pp)
}
u_sue  <- get_c(mB_U, "sue"); u_busy <- get_c(mB_U, "sue_x_busy")
h_sue  <- get_c(mB_H, "sue"); h_busy <- get_c(mB_H, "sue_x_busy")

# ---- 5. Assemble outputs -----------------------------------------------------
tab <- data.table(
  panel = c("Panel A", "Panel A", "Panel A", "Panel B", "Panel B", "Panel B", "Panel B"),
  row   = c("Unheld SUE", "Held SUE", "Held minus Unheld",
            "Unheld: Quiet-day SUE", "Unheld: SUE x Busy day",
            "Held: Quiet-day SUE", "Held: SUE x Busy day"),
  est   = c(b_U, b_H, diff_HU, u_sue$est, u_busy$est, h_sue$est, h_busy$est),
  se    = c(se_U, se_H, se_HU, u_sue$se, u_busy$se, h_sue$se, h_busy$se),
  t_stat= c(t_U, t_H, t_HU, u_sue$t, u_busy$t, h_sue$t, h_busy$t),
  p_val = c(2*pnorm(-abs(t_U)), 2*pnorm(-abs(t_H)), p_HU, u_sue$p, u_busy$p, h_sue$p, h_busy$p),
  N_obs = c(nrow(subA), nrow(subA), nrow(subA),
            nrow(subA[D_l1 == 0L]), nrow(subA[D_l1 == 0L]),
            nrow(subA[D_l1 == 1L]), nrow(subA[D_l1 == 1L]))
)
print(tab)

star <- function(p) fifelse(p < .01, "^{***}", fifelse(p < .05, "^{**}", fifelse(p < .10, "^{*}", "")))
fmt_c <- function(e, s, p) sprintf("$%+.4f%s$ $(%.4f)$", e, star(p), s)

tex <- c(
  "% T15_sue_symmetry: body rows for tab:app_sue_sym (generated by code/analysis/T15_sue_symmetry.R)",
  sprintf("\\multicolumn{4}{@{}l}{\\textit{Panel A: Held-versus-unheld SUE symmetry in cutoff units ($N = %s$ rows)}} \\\\[2pt]",
          format(nrow(subA), big.mark = "{,}")),
  sprintf("Unheld stocks ($D_{fk,t-1} = 0$) & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(b_U, se_U, 2*pnorm(-abs(t_U))), t_U, 2*pnorm(-abs(t_U))),
  sprintf("Held stocks ($D_{fk,t-1} = 1$) & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(b_H, se_H, 2*pnorm(-abs(t_H))), t_H, 2*pnorm(-abs(t_H))),
  sprintf("Held minus Unheld ($\\hat{b}_H - \\hat{b}_U$) & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(diff_HU, se_HU, p_HU), t_HU, p_HU),
  "\\addlinespace[5pt]",
  "\\multicolumn{4}{@{}l}{\\textit{Panel B: Busy-day earnings distraction (top-quintile daily announcement count)}} \\\\[2pt]",
  sprintf("Unheld entries: SUE (quiet day) & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(u_sue$est, u_sue$se, u_sue$p), u_sue$t, u_sue$p),
  sprintf("Unheld entries: $\\text{SUE} \\times \\text{Busy day}$ & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(u_busy$est, u_busy$se, u_busy$p), u_busy$t, u_busy$p),
  sprintf("Held retentions: SUE (quiet day) & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(h_sue$est, h_sue$se, h_sue$p), h_sue$t, h_sue$p),
  sprintf("Held retentions: $\\text{SUE} \\times \\text{Busy day}$ & %s & $%+.2f$ & $%.3f$ \\\\", fmt_c(h_busy$est, h_busy$se, h_busy$p), h_busy$t, h_busy$p)
)
writeLines(tex, p_exh(paste0(EX, ".tex")))
save_exhibit(EX, tab, list(tab = tab, n_all = nrow(subA), n_U = nrow(subA[D_l1 == 0L]),
                           n_H = nrow(subA[D_l1 == 1L]), n_funds = uniqueN(subA$f_),
                           n_stocks = uniqueN(subA$k_)))
save_numbers(EX, data.table(
  key_ = c("sue_U", "sue_U_se", "sue_H", "sue_H_se", "sue_diff_HU", "sue_diff_HU_se", "sue_diff_HU_t", "sue_diff_HU_p",
           "busy_U_sue", "busy_U_int", "busy_U_int_se", "busy_U_int_t",
           "busy_H_sue", "busy_H_int", "busy_H_int_se", "busy_H_int_t", "N_all", "N_U", "N_H"),
  value = c(b_U, se_U, b_H, se_H, diff_HU, se_HU, t_HU, p_HU,
            u_sue$est, u_busy$est, u_busy$se, u_busy$t,
            h_sue$est, h_busy$est, h_busy$se, h_busy$t,
            nrow(subA), nrow(subA[D_l1 == 0L]), nrow(subA[D_l1 == 1L])),
  old_value = NA_real_,
  note = "Appendix Table tab:app_sue_sym (SUE cutoff-units symmetry and busy-day distraction)"
))
toc("T15_sue_symmetry done")
