# ==============================================================================
# Attentive Asset Demand - exhibit S70 (robustness for Table 3: FIT instrument)
# File: code/analysis/S70_sym_fit.R
# Purpose: the within-industry cross-price symmetry test of T03 with a different
#   price instrument. Group prices (industry-quarter averages of log ME in the
#   High and Low visibility halves) are instrumented by group averages of
#   mutual-fund flow-induced trading (FIT, Lou 2012; B05: lagged MF holdings x
#   quarter-q fund flow / lagged ME), leaving out the fund's own contribution
#   (own = mv_{f,k,q-1} x flow_{f,q} / ME_{k,q-1}). Lagged group prices enter as
#   controls, so FIT moves the current price given its lagged level.
#   For comparison the same sample and controls are also run with the KY19
#   universe instrument of T03 (instrument = "KY_lagctl").
#   Everything else (splits, outcomes, FE, two-way clustering, beta_HL = beta_LH
#   test) is T03's.
# Inputs (via _common.R): as T03, plus IN$stock_fit, IN$mf_fund_flows, IIA
#   holdings (iia.h, read-only) for the own-fund contribution.
# Outputs: AAD_WORK/results/S70_sym_fit.rds, out/exhibits/S70_sym_fit.csv,
#   out/exhibits/S70_sym_fit.tex, out/exhibits/S70_sym_fit_numbers.csv.
# Status: proposal-stage robustness (design memo out/design_symmetry_tests_and_cross_price_ivs.md,
#   Section 3, instrument 1); not yet in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
EX <- "S70_sym_fit"
tic()

# ---- 1. Stock-quarter table: characteristics, instrument, industry, visibility ---
con <- db_connect_with_iia()
db_exec(con, sprintf("
  CREATE VIEW pan AS
  SELECT f, q_idx, k, D, D_l1, ipw, lme, lbe, op, beta, iv_lme_ky FROM read_parquet('%s')
  WHERE lme IS NOT NULL AND lbe IS NOT NULL AND op IS NOT NULL AND beta IS NOT NULL AND iv_lme_ky IS NOT NULL
  UNION ALL
  SELECT f, q_idx, k, D, D_l1, 1.0 AS ipw, lme, lbe, op, beta, iv_lme_ky FROM read_parquet('%s')
  WHERE lme IS NOT NULL AND lbe IS NOT NULL AND op IS NOT NULL AND beta IS NOT NULL AND iv_lme_ky IS NOT NULL",
  IN$mf_train, IN$mf_test))
stk0 <- db_query(con, "
  SELECT q_idx, k, any_value(lme) AS lme, any_value(lbe) AS lbe, any_value(op) AS op,
         any_value(beta) AS beta, avg(iv_lme_ky) AS iv
  FROM pan GROUP BY 1, 2")
stk0[, k := as.integer(k)]
toc(sprintf("stock-quarters in the panel: %s", format(nrow(stk0), big.mark = ",")))

ib <- rd(IN$ibes_q, c("k", "q_idx", "qtr", "numest", "lme_l1"))[!is.na(q_idx)]
ib[, `:=`(k = as.integer(k), qtr = as.IDate(qtr))]
sic <- rd(IN$stock_q, c("k", "qtr", "sic2"))
sic[, `:=`(k = as.integer(k), qtr = as.IDate(qtr))]
sic <- unique(sic, by = c("k", "qtr"))
ib <- merge(ib, sic, by = c("k", "qtr"), all.x = TRUE)
stk0 <- merge(stk0, ib[, .(k, q_idx, numest, lme_l1, sic2)], by = c("k", "q_idx"), all.x = TRUE)
stk0[is.na(numest), numest := 0.0]
stk0 <- stk0[!is.na(sic2)]
fitq <- rd(IN$stock_fit, c("k", "q_idx", "fit"))
fitq[, `:=`(k = as.integer(k), q_idx = as.integer(q_idx))]
stk0 <- merge(stk0, fitq, by = c("k", "q_idx"))          # FIT = 0 holders are absent: drop, not impute
stk0 <- stk0[!is.na(lme_l1)]
toc(sprintf("stock-quarters with FIT and lagged ME: %s", format(nrow(stk0), big.mark = ",")))

map_ff12 <- function(s2) {
  s2 <- as.integer(s2)
  fcase(s2 %in% c(1:9, 20:23, 27, 31), 1L, s2 %in% c(25, 30, 36, 37, 39), 2L,
        s2 %in% c(24, 26, 32:35), 3L, s2 %in% c(12:13, 29), 4L, s2 %in% c(28), 5L,
        s2 %in% c(73), 6L, s2 %in% c(48), 7L, s2 %in% c(49), 8L, s2 %in% c(50:59), 9L,
        s2 %in% c(38, 80), 10L, s2 %in% c(60:67), 11L, default = 12L)
}
map_sec10 <- function(s2) {
  s2 <- as.integer(s2)
  fcase(s2 %in% c(1:9, 20:23, 31, 52:59), 1L, s2 %in% c(24:27, 30, 32:34, 39), 2L,
        s2 %in% c(10:14, 29), 3L, s2 %in% c(15:17, 35, 37, 40:47), 4L, s2 %in% c(28, 38, 80), 5L,
        s2 %in% c(36, 73), 6L, s2 %in% c(48), 7L, s2 %in% c(49), 8L, s2 %in% c(60:67), 9L,
        default = 10L)
}
stk0[, `:=`(ff12 = map_ff12(sic2), sec10 = map_sec10(sic2))]

SPECS <- data.table(
  ind   = c("ff12", "ff12", "ff12", "sec10", "sec10", "sec10"),
  panel = c("PanelA_FF12", "PanelA_FF12", "PanelA_FF12", "PanelB_Sec10", "PanelB_Sec10", "PanelB_Sec10"),
  vis   = c("IBES", "VisComp", "ME_lag1", "IBES", "VisComp", "ME_lag1"),
  spec  = c("FF12_IBES", "FF12_VisComp", "FF12_MElag1", "Sec10_IBES", "Sec10_VisComp", "Sec10_MElag1"))

# Median split within (industry, quarter); 2 = High visibility, 1 = Low visibility.
grp_for <- function(ind_col, vis_type) {
  s <- copy(stk0)
  s[, ind := get(ind_col)]
  if (vis_type == "IBES") {
    s[, rk := frank(numest, ties.method = "average") / .N, by = .(ind, q_idx)]
  } else if (vis_type == "ME_lag1") {
    s[, rk := frank(lme_l1, ties.method = "average") / .N, by = .(ind, q_idx)]
  } else {
    s[, rk := 0.5 * (frank(numest, ties.method = "average") / .N) +
              0.5 * (frank(lme_l1, ties.method = "average") / .N), by = .(ind, q_idx)]
  }
  s[, n_ind := .N, by = .(ind, q_idx)]
  s <- s[n_ind >= 10L]
  s[, grp := fifelse(rk > 0.5, 2L, 1L)]
  s[, .(k, q_idx, ind, grp, lme, lme_l1, iv, fit, lbe, op, beta)]
}

# ---- 2. Continuing-weight changes (spec-independent), materialized once -------
db_exec(con, sprintf("
  CREATE TABLE dw AS
  SELECT p.f, p.q_idx, p.k, coalesce(w1.w_tot, 0.0) - coalesce(w0.w_tot, 0.0) AS dw
  FROM pan p
  LEFT JOIN read_parquet('%s') w1 ON w1.f = p.f AND w1.q_idx = p.q_idx     AND w1.k = p.k
  LEFT JOIN read_parquet('%s') w0 ON w0.f = p.f AND w0.q_idx = p.q_idx - 1 AND w0.k = p.k
  WHERE p.D = 1 AND p.D_l1 = 1", IN$mf_stage2, IN$mf_stage2))
toc("continuing-weight changes built")

# ---- 2b. Own-fund FIT contribution per (f, q, k), funds in the panel only ------
db_exec(con, sprintf("CREATE TEMP TABLE qm AS SELECT CAST(qtr AS DATE) AS qtr, CAST(q_idx AS INTEGER) AS q_idx FROM read_parquet('%s')", IN$q_map))
db_exec(con, sprintf("
  CREATE TABLE own AS
  WITH pf AS (SELECT DISTINCT f FROM pan),
  hm AS (SELECT h.f, qm.q_idx, h.k, sum(h.mv) AS mv FROM iia.h h JOIN qm ON qm.qtr = CAST(h.r AS DATE)
         SEMI JOIN pf ON pf.f = h.f WHERE h.mv > 0 GROUP BY 1, 2, 3),
  me AS (SELECT CAST(d.k AS BIGINT) AS k, q.q_idx, d.me * 1e6 AS me FROM read_parquet('%s') d
         JOIN qm q ON q.qtr = CAST(d.qtr AS DATE) WHERE d.me > 0)
  SELECT hm.f, hm.q_idx + 1 AS q_idx, CAST(hm.k AS INTEGER) AS k, hm.mv * fl.flow_pct / me.me AS own
  FROM hm JOIN read_parquet('%s') fl ON fl.f = hm.f AND fl.q_idx = hm.q_idx + 1
  JOIN me ON me.k = hm.k AND me.q_idx = hm.q_idx", IN$stock_q, IN$mf_fund_flows))
toc("own-fund FIT contributions built")

# ---- 3. Estimation ---------------------------------------------------------------
run_within_industry <- function(ind_col, panel_tag, vis_type, label, instrument) {
  stk <- grp_for(ind_col, vis_type)
  ind_p <- stk[, .(lme = mean(lme), lml = mean(lme_l1), ivky = mean(iv), fitsum = sum(fit), lbe = mean(lbe),
                   op = mean(op), beta = mean(beta), n_s = .N), by = .(ind, q_idx, grp)]
  ind_pw <- dcast(ind_p, ind + q_idx ~ grp, value.var = c("lme", "lml", "ivky", "fitsum", "lbe", "op", "beta", "n_s"))
  ind_pw <- ind_pw[!is.na(n_s_1) & !is.na(n_s_2) & n_s_1 >= 5L & n_s_2 >= 5L]

  duckdb_register(con, "stk_g", stk[, .(k, q_idx, ind, grp)])
  f_agg <- db_query(con, "
    SELECT p.f, p.q_idx, s.ind, s.grp,
           sum(p.D * p.ipw)                                                  AS N_held,
           sum(p.D_l1 * p.ipw)                                               AS N_lag,
           sum(CASE WHEN p.D = 1 AND p.D_l1 = 0 THEN p.ipw ELSE 0.0 END)     AS N_entry,
           sum(CASE WHEN p.D = 1 AND p.D_l1 = 1 THEN p.ipw ELSE 0.0 END)     AS N_cont,
           sum(coalesce(d.dw, 0.0))                                          AS dW_cont
    FROM pan p
    JOIN stk_g s ON s.k = p.k AND s.q_idx = p.q_idx
    LEFT JOIN dw d ON d.f = p.f AND d.q_idx = p.q_idx AND d.k = p.k
    GROUP BY 1, 2, 3, 4")
  o_agg <- db_query(con, "
    SELECT o.f, o.q_idx, s.ind, s.grp, sum(o.own) AS own
    FROM own o JOIN stk_g s ON s.k = o.k AND s.q_idx = o.q_idx GROUP BY 1, 2, 3, 4")
  duckdb_unregister(con, "stk_g")
  f_agg <- merge(f_agg, o_agg, by = c("f", "q_idx", "ind", "grp"), all.x = TRUE)
  f_agg[is.na(own), own := 0.0]
  rm(o_agg)
  f_pw <- dcast(f_agg, f + q_idx + ind ~ grp,
                value.var = c("N_held", "N_lag", "N_entry", "N_cont", "dW_cont", "own"), fill = 0.0)
  rm(f_agg)

  pw <- merge(f_pw, ind_pw, by = c("ind", "q_idx"))
  rm(f_pw)
  if (instrument == "FIT") {   # leave-own-fund-out group-average FIT, in percent of ME
    pw[, `:=`(iv_1 = 100 * (fitsum_1 - own_1) / n_s_1, iv_2 = 100 * (fitsum_2 - own_2) / n_s_2)]
  } else {
    pw[, `:=`(iv_1 = ivky_1, iv_2 = ivky_2)]
  }
  pw[, fq_id := .GRP, by = .(f, q_idx)]
  pw[, fs_id := .GRP, by = .(f, ind)]
  pw[, sq_id := .GRP, by = .(ind, q_idx)]
  for (iter in 1:3) {   # drop singleton FE cells (same three passes as before)
    ok_fq <- pw[, .N, by = fq_id][N >= 2L, fq_id]
    ok_fs <- pw[, .N, by = fs_id][N >= 2L, fs_id]
    pw <- pw[fq_id %in% ok_fq & fs_id %in% ok_fs]
  }
  N <- nrow(pw); fe_mat <- pw[, .(fq_id, fs_id)]

  fs_H <- feols(lme_2 ~ iv_2 + iv_1 + lml_2 + lml_1 + lbe_2 + lbe_1 + op_2 + op_1 + beta_2 + beta_1 | fq_id + fs_id,
                data = pw, cluster = ~sq_id, notes = FALSE)
  fs_L <- feols(lme_1 ~ iv_2 + iv_1 + lml_2 + lml_1 + lbe_2 + lbe_1 + op_2 + op_1 + beta_2 + beta_1 | fq_id + fs_id,
                data = pw, cluster = ~sq_id, notes = FALSE)
  min_fs_t <- min(abs(tstat(fs_H)[["iv_2"]]), abs(tstat(fs_L)[["iv_1"]]))

  all_d <- demean(cbind(as.matrix(pw[, .(lme_1, lme_2)]), as.matrix(pw[, .(iv_1, iv_2)]),
                        as.matrix(pw[, .(lml_1, lml_2, lbe_1, lbe_2, op_1, op_2, beta_1, beta_2)])), f = fe_mat)
  Pd <- all_d[, 1:2]; Zd <- all_d[, 3:4]; Xd <- all_d[, 5:ncol(all_d)]
  f_ids <- pw$f; u_f <- unique(f_ids); n_f <- length(u_f); f_idx <- match(f_ids, u_f)
  sq_ids <- pw$sq_id; u_sq <- unique(sq_ids); n_sq <- length(u_sq); sq_idx <- match(sq_ids, u_sq)
  n_q <- uniqueN(pw$q_idx)

  tw_se <- function(sf, ssq, si) {   # two-way cluster (fund, industry x quarter)
    v <- (n_f / (n_f - 1)) * sum(sf^2) + (n_sq / (n_sq - 1)) * sum(ssq^2) - (N / (N - 1)) * sum(si^2)
    sqrt(max(v, 1e-16))
  }

  rbindlist(lapply(list(
    list(name = "Ext_N_held",  y = "N_held",  ctrl = "N_lag"),
    list(name = "Int_dW_cont", y = "dW_cont", ctrl = "N_cont")
  ), function(sp) {
    YC_d <- demean(cbind(as.matrix(pw[, paste0(sp$y, c("_1", "_2")), with = FALSE]),
                         as.matrix(pw[, paste0(sp$ctrl, c("_1", "_2")), with = FALSE])), f = fe_mat)
    Yd <- YC_d[, 1:2]; Cd <- YC_d[, 3:4]
    B_mat <- matrix(0.0, 2, 2); Psi_f <- vector("list", 2); Psi_sq <- vector("list", 2); Psi_i <- vector("list", 2)
    for (g in 1:2) {
      Xg <- cbind(Xd, Cd[, g]); Zg <- cbind(Zd, Xg); Wg <- cbind(Pd, Xg)
      Wh <- qr.fitted(qr(Zg), Wg); XtX_inv <- solve(crossprod(Wh))
      b_g <- as.numeric(XtX_inv %*% crossprod(Wh, Yd[, g]))
      u_g <- as.numeric(Yd[, g] - Wg %*% b_g)
      B_mat[g, ] <- b_g[1:2]
      S_i <- (Wh %*% XtX_inv[, 1:2, drop = FALSE]) * u_g
      Psi_f[[g]]  <- rowsum(S_i, f_idx,  reorder = TRUE)
      Psi_sq[[g]] <- rowsum(S_i, sq_idx, reorder = TRUE)
      Psi_i[[g]]  <- S_i
    }
    b_HL <- B_mat[2, 1]; b_LH <- B_mat[1, 2]; diff <- b_HL - b_LH
    se_HL  <- tw_se(Psi_f[[2]][, 1], Psi_sq[[2]][, 1], Psi_i[[2]][, 1])
    se_LH  <- tw_se(Psi_f[[1]][, 2], Psi_sq[[1]][, 2], Psi_i[[1]][, 2])
    se_dif <- tw_se(Psi_f[[2]][, 1] - Psi_f[[1]][, 2], Psi_sq[[2]][, 1] - Psi_sq[[1]][, 2],
                    Psi_i[[2]][, 1] - Psi_i[[1]][, 2])
    t_dif <- diff / se_dif; p_dif <- 2 * pnorm(-abs(t_dif))
    data.table(instrument = instrument, panel = panel_tag, vis = vis_type, spec = label, margin = sp$name,
               N_obs = N, n_funds = n_f, n_sq = n_sq, n_q = n_q, min_fs_t = min_fs_t,
               b_HL = b_HL, se_HL = se_HL, b_LH = b_LH, se_LH = se_LH,
               diff = diff, se_diff = se_dif, t_diff = t_dif, p_val = p_dif,
               ci_lo = diff - 1.96 * se_dif, ci_hi = diff + 1.96 * se_dif)
  }))
}

GRID <- CJ(i = seq_len(nrow(SPECS)), instrument = c("FIT", "KY_lagctl"), sorted = FALSE)
res <- rbindlist(lapply(seq_len(nrow(GRID)), function(j) {
  i <- GRID$i[j]
  r <- run_within_industry(SPECS$ind[i], SPECS$panel[i], SPECS$vis[i], SPECS$spec[i], GRID$instrument[j])
  toc(paste(SPECS$spec[i], GRID$instrument[j])); r
}))
dbDisconnect(con, shutdown = TRUE)
print(res[, .(instrument, spec, margin, N_obs, n_funds, min_fs_t = round(min_fs_t, 1), b_HL = round(b_HL, 4),
              b_LH = round(b_LH, 4), diff = round(diff, 4), t_diff = round(t_diff, 2), p_val = round(p_val, 3))])

# ---- 4. Outputs ----------------------------------------------------------------
save_exhibit(EX, res, list(res = res, design = list(
  instrument = "FIT: leave-own-fund-out industry-group average of B05 flow-induced trading (pct of ME); KY_lagctl: T03 instrument",
  controls = "lagged group log ME, group lbe, op, beta; fund x quarter and fund x industry FE",
  se = "two-way clustered by fund and industry x quarter")))

stars <- function(p) fifelse(p < 0.01, "\\sym{***}", fifelse(p < 0.05, "\\sym{**}", fifelse(p < 0.10, "\\sym{*}", "")))
f4 <- function(x) sprintf("$%+.4f$", x)
tex <- character()
for (ins in c("FIT", "KY_lagctl")) for (sp_ in SPECS$spec) {
  e <- res[instrument == ins & spec == sp_ & margin == "Ext_N_held"]; n <- res[instrument == ins & spec == sp_ & margin == "Int_dW_cont"]
  tex <- c(tex,
    sprintf("%s, %s & %s & %s & %s%s & %s & %s & %s%s & %.1f \\\\", ins, sp_, f4(e$b_HL), f4(e$b_LH), f4(e$diff), stars(e$p_val),
            f4(n$b_HL), f4(n$b_LH), f4(n$diff), stars(n$p_val), e$min_fs_t),
    sprintf(" & $(%.4f)$ & $(%.4f)$ & $(%+.2f)$ & $(%.4f)$ & $(%.4f)$ & $(%+.2f)$ & \\\\[2pt]",
            e$se_HL, e$se_LH, e$t_diff, n$se_HL, n$se_LH, n$t_diff))
}
writeLines(tex, p_exh(paste0(EX, ".tex")))
num <- rbindlist(lapply(seq_len(nrow(res)), function(i) {
  r <- res[i]
  rbindlist(lapply(c("b_HL", "se_HL", "b_LH", "se_LH", "diff", "se_diff", "t_diff", "p_val", "N_obs", "n_funds", "min_fs_t"),
    function(v) data.table(key_ = paste(r$instrument, r$spec, r$margin, v, sep = "."), value = r[[v]], old_value = NA_real_,
                           note = "new robustness exhibit, no old counterpart")))
}))
save_numbers(EX, num)
toc("S70 done")
