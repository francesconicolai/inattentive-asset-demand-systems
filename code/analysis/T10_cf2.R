# ==============================================================================
# Attentive Asset Demand - exhibit T10 (Table 10, tab:cf2) and the horizon path
#   behind Figure 3 (fig:horizon_mult)
# File: code/analysis/T10_cf2.R
# Purpose: median stock-level market-clearing elasticities E and price multipliers
#   M = 1/E for US stocks (2015Q4, 2016Q4, 2017Q4) under single-stage KY19 demand,
#   Stage-2 intensive demand, the two-stage one-quarter (SR) elasticity and the
#   two-stage stationary (LR) elasticity, overall and by size quintile; 95%
#   Krinsky-Robb intervals; the horizon path M(h), h = 1..20, with Krinsky-Robb
#   bands (plotted by F03_horizon_mult.R).
# Port of: code/29_section6_fixed1k_counterfactuals.R (Table 10, KR draws, Figure
#   3 data). Table 9 is in T09_cf1.R; the b0 and psi sensitivities and the
#   absorption path are in S62_absorption.R.
# Inputs: p_res("T08_13f_m4.rds") (exact-cutoff Table 8 13F fit),
#   p_res("T06_prop4.rds") (b0 single-stage and Stage-2), household b0 (see
#   _s6_lib.R), IN$stock_q (ME), all-typed 13F holdings (see _s6_lib.R).
# Outputs: AAD_WORK/results/T10_cf2.rds, out/exhibits/T10_cf2.csv,
#   out/exhibits/T10_cf2.tex (table body), out/exhibits/T10_cf2_numbers.csv.
# rds structure (old res_29_cf_fixed1k.rds element names where they exist):
#   list(pars     = data.table, one row per 13F type: type, type_name, b0_1s, se_1s,
#                   b0_s2, se_s2, alpha_u11, phi, se_phi, mu, se_mu, c_s2, se_c,
#                   psi_p, tau_del, P_emp, exit_emp, entry_emp, e_1s, e_s2, e_sr,
#                   e_lr, P_LR, ent_s, rho  [old alpha_fix dropped: not in T08],
#        hh_b0, hh_src, own_src, clamp (which clamps bind, by type),
#        cf2      = data.table (group, N, inst_share, E_*_med, M_*_med for 1s, s2, sr, lr),
#        h_df     = data.table (h, M, lo, hi, E) exact cohort path, h = 1..20,
#        M_lr, M_1s, M_1s_lo, M_1s_hi, M_s2, h_cross (first h with M(h) >= M_1s),
#        kr_cf2_E, kr_cf2_M (2000 x 4: KY19, Stage-2, SR, LR medians, all stocks),
#        kr_h_M (2000 x 20), kr_meta (B, seed, phi/mu drawn?),
#        checks (max |path(h=1) - SR|, max |path(h=400) - LR|)).
#   [cf1, kr_cf1 are in T09_cf1.rds; m7_sens, m8_sens in S62_absorption.rds.]
# Changes vs old script 29:
#   - ONE parameter set: Table 8 exact-cutoff fit (old 29 read the linear-cutoff
#     res_28b fit). KR draws of phi and mu only if T08 reports their SEs.
#   - Ownership shares from all typed 13F institutions via the rebuilt layer
#     (old: iia13f_ky.duckdb directly). No institution caps anywhere.
#   - Horizon path M(h) uses the exact two-state cohort recursion (as the Figure 3
#     caption states and as old script 35 did) instead of the geometric
#     interpolation (1 - rho^(h-1)) between SR and LR used by old 29. Both share
#     h = 1 and the limit; the recursion is the model's exact path. This is what
#     made Figure 3 (1.88 at 4q) and the Section 6.2 text (1.87 at 4q) disagree.
#   - Clamps unified across SR, LR and the path (see _s6_lib.R).
#   - Seed SEED_AAD (old 20261204). Still 2,000 KR parameter draws.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_s6_lib.R"))
EX <- "T10_cf2"
tic()

L <- s6_load_pars(); pars <- L$pars; hh_e <- 1.0 - L$hh_b0
cat(sprintf("Household b0 = %.3f (%s)\n", L$hh_b0, L$hh_src))
print(L$clamp)
hp <- s6_holdings_path()
oc <- s6_ownership(hp); stw <- copy(oc$stw); OM <- s6_OM(stw)
toc(sprintf("ownership matrix: %d stock-quarters, mean inst share %.3f (%s)", nrow(stw), mean(stw$th_inst), hp$src))

el <- s6_type_el(pars)
pars[, `:=`(e_1s = el$e_1s, e_s2 = el$e_s2, e_sr = el$e_sr, e_lr = el$e_lr,
            P_LR = el$P_LR, ent_s = el$ent_s, rho = el$rho)]
print(pars[, .(type_name, P_emp = round(P_emp, 3), exit_emp = round(exit_emp, 3), phi = round(phi, 3),
               mu = round(mu, 3), c = round(c_s2, 3), e_1s = round(e_1s, 3), e_s2 = round(e_s2, 3),
               e_sr = round(e_sr, 3), e_lr = round(e_lr, 3))])

# ---- Table 10 -------------------------------------------------------------------
stw[, `:=`(E_1s = s6_E(OM, hh_e, el$e_1s), E_s2 = s6_E(OM, hh_e, el$e_s2),
           E_sr = s6_E(OM, hh_e, el$e_sr), E_lr = s6_E(OM, hh_e, el$e_lr))]
mk_row <- function(d, lbl) data.table(
  group = lbl, N = nrow(d), inst_share = mean(d$th_inst),
  E_1s_med = median(d$E_1s), M_1s_med = 1 / median(d$E_1s),
  E_s2_med = median(d$E_s2), M_s2_med = 1 / median(d$E_s2),
  E_sr_med = median(d$E_sr), M_sr_med = 1 / median(d$E_sr),
  E_lr_med = median(d$E_lr), M_lr_med = 1 / median(d$E_lr))
cf2 <- rbindlist(c(list(mk_row(stw, "All US Stocks")),
                   lapply(1:5, function(q) mk_row(stw[me_q == q], paste0("Q", q)))))
print(cf2)

# ---- Exact horizon path (point estimate) and consistency checks -------------------
med_path <- function(PE, H = S6_H) {
  pe <- s6_path_el(PE, H)$e
  vapply(seq_len(H), function(h) median(s6_E(OM, hh_e, pe[, h])), numeric(1))
}
E_h <- med_path(pars)
pe_chk <- s6_path_el(pars, 400L)$e
checks <- list(sr_vs_h1 = max(abs(pe_chk[, 1] - el$e_sr)),
               lr_vs_h400 = max(abs(pe_chk[, 400] - el$e_lr)))
print(checks)
if (checks$sr_vs_h1 > 1e-10) stop("Cohort path at h = 1 differs from the SR elasticity")
if (checks$lr_vs_h400 > 1e-4) warning("Cohort path at h = 400 not yet at the stationary elasticity (slow types?)")

# ---- 2,000 Krinsky-Robb parameter draws ---------------------------------------------
D <- s6_kr_draws(pars, draw_phi_mu = L$kr_phi_mu)
kr_E <- matrix(NA_real_, D$B, 4L); kr_h_M <- matrix(NA_real_, D$B, S6_H)
for (b in seq_len(D$B)) {
  Pb <- s6_par_draw(pars, D, b)
  eb <- s6_type_el(Pb)
  kr_E[b, ] <- c(median(s6_E(OM, hh_e, eb$e_1s)), median(s6_E(OM, hh_e, eb$e_s2)),
                 median(s6_E(OM, hh_e, eb$e_sr)), median(s6_E(OM, hh_e, eb$e_lr)))
  kr_h_M[b, ] <- 1 / med_path(Pb)
}
kr_M <- 1 / kr_E
toc("Krinsky-Robb draws done")
q_lo <- function(x) unname(quantile(x, 0.025)); q_hi <- function(x) unname(quantile(x, 0.975))

h_df <- data.table(h = seq_len(S6_H), E = E_h, M = 1 / E_h,
                   lo = apply(kr_h_M, 2, q_lo), hi = apply(kr_h_M, 2, q_hi))
M_1s <- cf2[1, M_1s_med]; M_lr <- cf2[1, M_lr_med]
h_cross <- h_df[M >= M_1s, if (.N) min(h) else NA_integer_]
print(h_df)

gap_sr_1s <- cf2[1, E_sr_med - E_1s_med]; t_sr_1s <- gap_sr_1s / sd(kr_E[, 3] - kr_E[, 1])
gap_sr_lr <- cf2[1, E_sr_med - E_lr_med]; t_sr_lr <- gap_sr_lr / sd(kr_E[, 3] - kr_E[, 4])

# ---- Save -------------------------------------------------------------------------
cis <- data.table(col = c("KY19", "Stage2", "SR", "LR"),
                  E_lo = apply(kr_E, 2, q_lo), E_hi = apply(kr_E, 2, q_hi),
                  M_lo = apply(kr_M, 2, q_lo), M_hi = apply(kr_M, 2, q_hi))
res <- list(pars = pars, hh_b0 = L$hh_b0, hh_src = L$hh_src, own_src = hp$src, clamp = L$clamp,
            cf2 = cf2, cf2_ci = cis, h_df = h_df, M_lr = M_lr, M_1s = M_1s,
            M_1s_lo = cis[1, M_lo], M_1s_hi = cis[1, M_hi], M_s2 = cf2[1, M_s2_med], h_cross = h_cross,
            kr_cf2_E = kr_E, kr_cf2_M = kr_M, kr_h_M = kr_h_M,
            kr_meta = list(B = D$B, seed = D$seed, phi_mu_drawn = L$kr_phi_mu),
            gaps = data.table(gap = c("SR-KY19", "SR-LR"), value = c(gap_sr_1s, gap_sr_lr), t = c(t_sr_1s, t_sr_lr)),
            checks = checks, n_capped = oc$n_capped)
save_exhibit(EX, cf2, res)

# .tex body rows (same layout as the paper table)
f3 <- function(x) sprintf("$%.3f$", x); f2 <- function(x) sprintf("%.2f", x)
lab <- c("All US stocks", "Q1 Small-cap", "Q2", "Q3 Mid-cap", "Q4", "Q5 Mega-cap")
rows <- vapply(seq_len(nrow(cf2)), function(i) {
  r <- cf2[i]
  sprintf("%s ($%.1f\\%%$ inst.) & $%.3f$ ($%s$) & $%.3f$ ($%s$) & $%.3f$ ($%s$) & $%.3f$ ($%s$) \\\\%s",
          lab[i], 100 * r$inst_share, r$E_1s_med, f2(r$M_1s_med), r$E_s2_med, f2(r$M_s2_med),
          r$E_sr_med, f2(r$M_sr_med), r$E_lr_med, f2(r$M_lr_med),
          if (i == 1) sprintf("\n & $[%.3f,\\; %.3f]$ & $[%.3f,\\; %.3f]$ & $[%.3f,\\; %.3f]$ & $[%.3f,\\; %.3f]$ \\\\[3pt]",
                              cis$E_lo[1], cis$E_hi[1], cis$E_lo[2], cis$E_hi[2], cis$E_lo[3], cis$E_hi[3],
                              cis$E_lo[4], cis$E_hi[4]) else if (i < nrow(cf2)) "[2pt]" else "")
}, character(1))
writeLines(rows, p_exh(sprintf("%s.tex", EX)))

# ---- Numbers quoted in the paper ------------------------------------------------------
o29 <- if (file.exists(file.path(OLD_WORK, "res_29_cf_fixed1k.rds"))) readRDS(file.path(OLD_WORK, "res_29_cf_fixed1k.rds")) else NULL
ocf <- if (!is.null(o29)) as.data.table(o29$cf2) else NULL
oq <- function(j, col) if (is.null(ocf)) NA_real_ else ocf[[col]][j]
okr <- function(m, j, p) if (is.null(o29)) NA_real_ else unname(quantile(o29[[m]][, j], p))
grp <- c("all", "q1", "q2", "q3", "q4", "q5")
nums <- list(
  data.table(key_ = "hh_b0", value = L$hh_b0, old_value = 0.341, note = L$hh_src),
  data.table(key_ = "N_stock_quarters", value = cf2[1, N], old_value = oq(1, "N"), note = "2015Q4-2017Q4, all CRSP stocks with ME > 0"),
  data.table(key_ = "pct_drop_M_sr_vs_ky19", value = 100 * (1 - cf2[1, M_sr_med / M_1s_med]),
             old_value = if (is.null(ocf)) NA else 100 * (1 - ocf[1, M_sr_med / M_1s_med]), note = "text: 'drops by 38%'"),
  data.table(key_ = "pct_overstate_ky19_vs_sr", value = 100 * (cf2[1, M_1s_med / M_sr_med] - 1),
             old_value = if (is.null(ocf)) NA else 100 * (ocf[1, M_1s_med / M_sr_med] - 1), note = "text: 'overstates ... by roughly 60%'"),
  data.table(key_ = c("exit_rate_min", "exit_rate_max", "hold_rate_min", "hold_rate_max",
                     "incumbent_share_min", "incumbent_share_max"),
             value = 100 * c(min(pars$exit_emp), max(pars$exit_emp), min(pars$P_emp), max(pars$P_emp),
                             min(1 - pars$ent_s), max(1 - pars$ent_s)),
             old_value = c(3.9, 12.1, 14.2, 44.4, 88, 96), note = "percent; text Section 6.2"),
  data.table(key_ = c("gap_E_sr_minus_ky19", "t_gap_sr_ky19", "gap_E_sr_minus_lr", "t_gap_sr_lr"),
             value = c(gap_sr_1s, t_sr_1s, gap_sr_lr, t_sr_lr), old_value = c(0.242, 7.24, 0.413, 11.84),
             note = "Table 10 caption; t from KR sd of the gap")
)
for (j in seq_len(nrow(cf2))) {
  g <- grp[j]
  nums[[length(nums) + 1L]] <- data.table(
    key_ = paste0(g, c("_inst_share_pct", "_E_1s", "_M_1s", "_E_s2", "_M_s2", "_E_sr", "_M_sr", "_E_lr", "_M_lr")),
    value = c(100 * cf2$inst_share[j], cf2$E_1s_med[j], cf2$M_1s_med[j], cf2$E_s2_med[j], cf2$M_s2_med[j],
              cf2$E_sr_med[j], cf2$M_sr_med[j], cf2$E_lr_med[j], cf2$M_lr_med[j]),
    old_value = c(100 * oq(j, "inst_share"), oq(j, "E_1s_med"), oq(j, "M_1s_med"), oq(j, "E_s2_med"), oq(j, "M_s2_med"),
                  oq(j, "E_sr_med"), oq(j, "M_sr_med"), oq(j, "E_lr_med"), oq(j, "M_lr_med")),
    note = "Table 10")
}
cn <- c("ky19", "s2", "sr", "lr")
for (j in 1:4) nums[[length(nums) + 1L]] <- data.table(
  key_ = paste0("all_", cn[j], c("_E_ci_lo", "_E_ci_hi", "_M_ci_lo", "_M_ci_hi")),
  value = c(cis$E_lo[j], cis$E_hi[j], cis$M_lo[j], cis$M_hi[j]),
  old_value = c(okr("kr_cf2_E", j, 0.025), okr("kr_cf2_E", j, 0.975), okr("kr_cf2_M", j, 0.025), okr("kr_cf2_M", j, 0.975)),
  note = "Table 10 brackets / caption, 2,000 KR draws")
save_numbers(EX, rbindlist(nums))
toc("T10 done")
