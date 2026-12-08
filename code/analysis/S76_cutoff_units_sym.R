# ==============================================================================
# Attentive Asset Demand - exhibit S76 (symmetry in cutoff units)
# File: code/analysis/S76_cutoff_units_sym.R
# Purpose: a high-power symmetry test that uses the capacity cutoff.
#   Within a fund-quarter every cross effect runs through the scalar cutoff gamma:
#     dP_j/dp_k = -G_j D_k / S   (j != k),  G = dP/dgamma, D = dP/dp (own), S = sum G.
#   The cross-price matrix is rank one, so it is symmetric if and only if D_k / G_k
#   is the same for every stock: the own-price response measured in cutoff units.
#   Under full consideration (M1) P = plogis(gamma + s isR + c delta) for held and
#   unheld rows alike, so D/G = c b0 for both and, in a logit with fund-quarter
#   intercepts, the price slope is the same for held and unheld rows. The test is
#   the difference of the two logit price slopes (held minus unheld), which uses
#   own-price responses (order 1) instead of cross responses (order 1/S).
#   Price variation: quarterly log-ME change dp = lme - lme_l1, by control function
#   with flow-induced trading (FIT) as instrument; for held rows FIT leaves out fund
#   f's own trade (B06), for unheld rows stock FIT (B05).
#     design "all FIT":     first stage dp ~ FIT + lme_l1 + delta | quarter;
#     design "extreme FIT": first stage dp ~ FIT x 1{top decile |FIT|} + FIT x
#                           1{other} + lme_l1 + delta | quarter, with the non-extreme
#                           FIT also a control in the logit (large moves only).
#   First stages run separately for held and unheld rows.
#   Logit: D ~ dp_U + dp_H + v_U + v_H + lme_l1 x group + delta x group
#          | fund x quarter x group.   (v = first-stage residual, control function)
#   Sample: 2017-2023 holdout panel (exact-cutoff rows, as S47/S72/S75), all held
#   rows and a random U_RATE share of unheld rows (random, not outcome-based, so
#   the observed and simulated regressions have the same pseudo-true target).
#   Inference: Bayesian bootstrap (Exp(1) weights per stock, both stages, B_BOOT
#   draws); the instrument varies at the stock-quarter level. Analytic two-way
#   (fund, stock) clustered SEs, which ignore the generated regressor, for reference.
#   Model benchmark (indirect inference): for M1 and M4 (S47) and M4t (S73), compute
#   each row's model probability with the price change added to the index
#   (c b0 dp, quarter-demeaned; M4 also tau_dl b0 dp in waking; screening and the
#   M4t trigger already respond through lme_z and |abret|), re-solve the cutoff,
#   and run the SAME control-function logit on the model probabilities
#   (quasi-binomial, same rows and first-stage residuals). Also reported: the
#   analytic ratios sum D / sum G by group.
# Inputs: IN$mf_test, IN$mf_pos_triggers, IN$stock_fit, IN$ibes_q; p_res S47, S73.
# Outputs: p_res("S76_cutoff_units_sym.rds"), out/exhibits/S76_cutoff_units_sym.csv.
# Status: proposal-stage; not in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S76_cutoff_units_sym"
U_RATE <- 0.10
EXT_Q <- 0.90
B_BOOT <- as.integer(Sys.getenv("S76_B", "30"))
F_SHARE <- as.numeric(Sys.getenv("S76_FSHARE", "1"))   # < 1 only for smoke tests
set.seed(20261205)
tic()
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
s73 <- readRDS(p_res("S73_trigger_mu.rds"))
b0 <- s47$b_s2[["fit_lme"]]

# ---- 1. Holdout panel with price changes and instruments --------------------------
raw <- rd(IN$mf_test, EC_RAW_COLS)
if (F_SHARE < 1) { uf <- unique(raw$f); raw <- raw[f %in% sample(uf, ceiling(F_SHARE * length(uf)))] }
te <- ec_prep_mf(raw, s47$b_s2, s47$bf_tr, is_test = TRUE, filter = "nh"); rm(raw); gc(FALSE)
te <- ec_add_triggers(te)
ib <- rd(IN$ibes_q, c("k", "q_idx", "lme_l1"))[!is.na(q_idx) & !is.na(lme_l1)]
ib[, `:=`(k = as.numeric(k), q_idx = as.integer(q_idx))]; ib <- unique(ib, by = c("k", "q_idx"))
fitq <- rd(IN$stock_fit, c("k", "q_idx", "fit"))
fitq[, `:=`(k = as.numeric(k), q_idx = as.integer(q_idx), fit = 100 * fit)]
fitq <- unique(fitq, by = c("k", "q_idx"))
fitq[, ext := as.integer(abs(fit) >= quantile(abs(fit), EXT_Q)), by = q_idx]
te[, `:=`(k_ = as.numeric(k), q_ = as.integer(q_idx), f_ = as.numeric(f))]
te[ib, lme_l1 := i.lme_l1, on = .(k_ = k, q_ = q_idx)]
te[fitq, `:=`(fit_s = i.fit, ext = i.ext), on = .(k_ = k, q_ = q_idx)]
con <- db_connect_mem()
duckdb_register(con, "keys_", unique(te[D_l1 == 1L, .(f = f_, q_idx = q_, k = k_)]))
loo <- setDT(dbGetQuery(con, sprintf("SELECT p.f, p.q_idx, p.k, p.fit_loo FROM read_parquet('%s') p JOIN keys_ USING (f, q_idx, k)",
                                     IN$mf_pos_triggers)))
dbDisconnect(con, shutdown = TRUE)
loo[, `:=`(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]
te[loo, fit_loo := i.fit_loo, on = .(f_ = f, q_ = q_idx, k_ = k)]
te[, fv := fifelse(D_l1 == 1L, fit_loo, fit_s)]
te[is.na(ext), ext := 0L]
te[, dp := lme - lme_l1]
te[, dpc := dp - mean(dp, na.rm = TRUE), by = q_idx]
te[is.na(dpc), dpc := 0]
te[, c("k_", "q_", "f_") := NULL]
cov_tab <- te[, .(rows = .N, share_dp = mean(!is.na(dp)), share_fv = mean(!is.na(fv)), sd_dp = sd(dp, na.rm = TRUE),
                  share_ext = mean(ext[!is.na(fv)])), by = .(held = D_l1)]
print(cov_tab)
P <- ec_pack(te, grad = FALSE)
s2_sign <- te$s2; dpc <- te$dpc
te[, samp := D_l1 == 1L | runif(.N) < U_RATE]
rg <- te[samp == TRUE & !is.na(dp) & !is.na(fv), .(row = which(te$samp & !is.na(te$dp) & !is.na(te$fv)),
                                                   f, q_idx, k = as.numeric(k), isR = D_l1, D, dp, fv, ext, lme_l1, del)]
rm(te); gc(FALSE)
rg[, `:=`(zf = fv * ext, cf = fv * (1 - ext), fq_g = paste(f, q_idx, isR))]
flow_log(EX, "S01", "Holdout rows with price change and FIT: all held rows, random share of unheld rows",
         uniqueN(rg$f), uniqueN(rg[, .(f, q_idx)]), nrow(rg))
toc("panel")

# ---- 2. Control-function logit ------------------------------------------------------
first_stage <- function(d, design, w = NULL) {
  v <- numeric(nrow(d)); fs <- list()
  for (g in 0:1) {
    ix <- which(d$isR == g)
    fml <- if (design == "all") dp ~ fv + lme_l1 + del | q_idx else dp ~ zf + cf + lme_l1 + del | q_idx
    m <- feols(fml, data = d[ix], weights = if (is.null(w)) NULL else w[ix], cluster = ~k, notes = FALSE, warn = FALSE)
    v[ix] <- resid(m, na.rm = FALSE)
    fs[[g + 1L]] <- m
  }
  list(v = v, fs = fs)
}
add_terms <- function(d, v) {
  d[, `:=`(v = v, U = 1 - isR)]
  d[, `:=`(dpU = dp * U, dpH = dp * isR, vU = v * U, vH = v * isR, lU = lme_l1 * U, lH = lme_l1 * isR,
           delU = del * U, delH = del * isR, cfU = cf * U, cfH = cf * isR)]
  d
}
logit_fml <- function(design, y = "D") {
  ctrl <- "vU + vH + lU + lH + delU + delH"
  if (design == "ext") ctrl <- paste(ctrl, "+ cfU + cfH")
  as.formula(sprintf("%s ~ dpU + dpH + %s | fq_g", y, ctrl))
}
run_design <- function(design) {
  fsr <- first_stage(rg, design)
  d <- add_terms(copy(rg), fsr$v)
  inst <- if (design == "all") "fv" else "zf"
  fs_tab <- rbindlist(lapply(1:2, function(g) {
    m <- fsr$fs[[g]]; ct <- coeftable(m)
    data.table(design = design, group = c("unheld", "held")[g], inst = inst, coef = ct[inst, 1], t = ct[inst, 3], n = nobs(m))
  }))
  m <- feglm(logit_fml(design), data = d, family = binomial(), cluster = ~f + k, notes = FALSE, warn = FALSE)
  ct <- coeftable(m)
  V <- vcov(m)
  dv <- c(dpH = 1, dpU = -1)
  diff <- sum(dv * coef(m)[names(dv)])
  se_an <- sqrt(as.numeric(t(dv) %*% V[names(dv), names(dv)] %*% dv))
  used <- obs(m)
  # Bayesian bootstrap over stocks (Exp(1) weights), both stages
  uk <- unique(d$k)
  bt <- rbindlist(lapply(seq_len(B_BOOT), function(b) {
    wk <- rexp(length(uk)); w <- wk[match(d$k, uk)]
    fb <- first_stage(d, design, w)
    db <- add_terms(copy(d), fb$v)
    mb <- tryCatch(feglm(logit_fml(design), data = db, weights = w, family = binomial(), notes = FALSE, warn = FALSE),
                   error = function(e) NULL)
    if (is.null(mb)) return(NULL)
    data.table(b = b, dpU = coef(mb)[["dpU"]], dpH = coef(mb)[["dpH"]])
  }))
  bt[, diff := dpH - dpU]
  obs_tab <- data.table(design = design, source = "observed", n_rows = nobs(m), n_fq = uniqueN(d$f[used] * 1e3 + d$q_idx[used]),
                        b_U = coef(m)[["dpU"]], b_H = coef(m)[["dpH"]], diff = diff,
                        se_U_an = ct["dpU", 2], se_H_an = ct["dpH", 2], se_diff_an = se_an,
                        se_U_bb = sd(bt$dpU), se_H_bb = sd(bt$dpH), se_diff_bb = sd(bt$diff), n_boot = nrow(bt),
                        cf_vU = coef(m)[["vU"]], cf_vH = coef(m)[["vH"]])
  list(tab = obs_tab, fs = fs_tab, d = d, used = used, boot = bt)
}

# ---- 3. Model benchmark: same regression on model probabilities --------------------
sim_P <- function(mode, par) {
  m <- ec_model(mode, par, P); cc <- par[1]; iR <- P$iR; iE <- P$iE
  u <- m$u + cc * b0 * dpc
  a <- m$a
  if (mode == "m4") a[iR] <- plogis(qlogis(a[iR]) + par[8] * b0 * dpc[iR])
  sv <- ec_solve(P$start, P$w, P$isR, u, a, P$sl0, EC_SOLVE_TOL, 200L)
  if (max(abs(sv$resid)) > 1e-6) warning(sprintf("%s: cutoff residual %.2e", mode, max(abs(sv$resid))), immediate. = TRUE)
  q <- plogis(sv$g[P$fq] + u)
  p <- a * q; p[iR] <- 1 - a[iR] + a[iR] * q[iR]
  G <- a * q * (1 - q); D <- G * cc * b0
  if (mode %in% c("m4", "m4t")) D[iE] <- D[iE] + q[iE] * a[iE] * (1 - a[iE]) * par[6]
  if (mode == "m4") D[iR] <- D[iR] + (q[iR] - 1) * a[iR] * (1 - a[iR]) * par[8] * b0
  if (mode == "m4t") D[iR] <- D[iR] + (q[iR] - 1) * a[iR] * (1 - a[iR]) * par[9] * 10 * s2_sign[iR]
  list(p = p, G = G, D = D)
}
models <- list(list(mode = "m1", par = unname(s47$f_m1$par), lab = "M1 (S47)"),
               list(mode = "m4", par = unname(s47$f_m4$par), lab = "M4 (S47)"),
               list(mode = "m4t", par = unname(s73$fits$m4t$fit$par), lab = "M4t (S73)"))

out <- list(); fs_all <- list(); boots <- list()
for (design in c("all", "ext")) {
  r <- run_design(design)
  fs_all[[design]] <- r$fs; boots[[design]] <- r$boot
  print(r$fs); print(r$tab)
  rows <- list(r$tab)
  du <- r$d[r$used]
  for (mm in models) {
    sp <- sim_P(mm$mode, mm$par)
    du[, y_sim := sp$p[row]]
    ms <- feglm(logit_fml(design, "y_sim"), data = du, family = quasibinomial(), notes = FALSE, warn = FALSE)
    an <- du[, .(rH = sum(sp$D[row][isR == 1L]) / sum(sp$G[row][isR == 1L]),
                 rU = sum(sp$D[row][isR == 0L]) / sum(sp$G[row][isR == 0L]))]
    rows[[length(rows) + 1L]] <- data.table(design = design, source = mm$lab, n_rows = nrow(du),
                                            b_U = coef(ms)[["dpU"]], b_H = coef(ms)[["dpH"]],
                                            diff = coef(ms)[["dpH"]] - coef(ms)[["dpU"]],
                                            DG_U = an$rU, DG_H = an$rH, DG_diff = an$rH - an$rU,
                                            mean_p_U = du[isR == 0L, mean(y_sim)], mean_p_H = du[isR == 1L, mean(y_sim)])
  }
  out[[design]] <- rbindlist(rows, fill = TRUE)
  rm(r, du); gc(FALSE)
  toc(sprintf("design %s", design))
}
tab <- rbindlist(out, fill = TRUE)
# observed minus model, in bootstrap SEs of the observed difference
obs <- tab[source == "observed", .(design, obs_diff = diff, se = se_diff_bb, se_an = se_diff_an)]
cmp <- merge(tab[source != "observed", .(design, model = source, mod_diff = diff)], obs, by = "design")
cmp[, `:=`(t_obs_minus_model = (obs_diff - mod_diff) / se, mod_diff_over_se = mod_diff / se)]
print(tab, digits = 4); print(cmp, digits = 4)
save_exhibit(EX, tab, list(table = tab, compare = cmp, first_stage = rbindlist(fs_all), boot = boots, coverage = cov_tab,
                           design = list(u_rate = U_RATE, ext_q = EXT_Q, b_boot = B_BOOT, f_share = F_SHARE, b0 = b0,
                                         se = "Bayesian bootstrap over stocks (Exp(1)), both stages; analytic two-way (fund, stock) for reference",
                                         benchmark = "same CF logit on model probabilities, cutoff re-solved with c b0 dp in the index")))
fwrite(cmp, p_exh(sprintf("%s_compare.csv", EX)))
toc("S76 done")
