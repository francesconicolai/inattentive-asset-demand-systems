# ==============================================================================
# Attentive Asset Demand - S76 style-distance split (appendix symmetry table)
# File: code/analysis/S76_dist_split.R
# Same as S76_turn_split.R but groups are the stock's style distance from the fund's
#   lagged portfolio, split at the median within quarter and holding status
#   (1 = close, 2 = distant). Alternative-specific consideration (Abaluck and
#   Adams-Prassl 2021) varies with distance in M4, not in M1.
# Purpose: dose-response version of S76. Same control-function logit, sample and
#   Bayesian bootstrap, but the held and unheld price slopes are estimated separately
#   by size tercile (lagged log ME, terciles within quarter over the regression rows).
#   The held-minus-unheld difference is reported per tercile and benchmarked against
#   the same regression on M1, M4 and M4t model probabilities. In M4 size enters only
#   screening, so the model-implied asymmetry should vary with size; in M1 it should not.
# Outputs: p_res('S76_size_split.rds'), out/exhibits/S76_size_split.csv, _compare.csv.
# Status: proposal-stage diagnostic.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S76_dist_split"
NG <- 2L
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
                                                   f, q_idx, k = as.numeric(k), isR = D_l1, D, dp, fv, ext, lme_l1, del, style_dist)]
rm(te); gc(FALSE)
rg[, `:=`(zf = fv * ext, cf = fv * (1 - ext), fq_g = paste(f, q_idx, isR))]
# groups: style distance of the stock from the fund's lagged portfolio, split at the
# median within quarter and holding status (1 = close, 2 = distant). In M4 screening
# phi falls with distance, so the model asymmetry should differ across the groups.
# distance rounded to 1e-8: the panel build carries about 1e-11 noise, which must not move
# rows across the median
rg[, sd_r := round(style_dist, 8)]
rg[, sz := 1L + as.integer(sd_r >= median(sd_r, na.rm = TRUE)), by = .(q_idx, isR)]
rg[, sd_r := NULL]
cat(sprintf("rows without style distance dropped: %d
", rg[is.na(sz), .N]))
rg <- rg[!is.na(sz)]
print(rg[, .(rows = .N, funds = uniqueN(f)), keyby = .(isR, sz)])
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
  for (g in seq_len(NG)) {
    set(d, j = paste0("dpU", g), value = d$dp * d$U * (d$sz == g))
    set(d, j = paste0("dpH", g), value = d$dp * d$isR * (d$sz == g))
    # control-function terms by status x group, so each group slope is instrumented
    set(d, j = paste0("vU", g), value = d$v * d$U * (d$sz == g))
    set(d, j = paste0("vH", g), value = d$v * d$isR * (d$sz == g))
    set(d, j = paste0("cfU", g), value = d$cf * d$U * (d$sz == g))
    set(d, j = paste0("cfH", g), value = d$cf * d$isR * (d$sz == g))
  }
  d
}
logit_fml <- function(design, y = "D") {
  gs <- seq_len(NG)
  ctrl <- paste(c(paste0("vU", gs), paste0("vH", gs), "lU + lH + delU + delH"), collapse = " + ")
  if (design == "ext") ctrl <- paste(ctrl, "+", paste(c(paste0("cfU", gs), paste0("cfH", gs)), collapse = " + "))
  as.formula(sprintf("%s ~ %s + %s | fq_g", y, paste(c(paste0("dpU", seq_len(NG)), paste0("dpH", seq_len(NG))), collapse = " + "), ctrl))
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
    rbindlist(lapply(seq_len(NG), function(g) data.table(b = b, sz = g, dpU = coef(mb)[[paste0("dpU", g)]],
                                                          dpH = coef(mb)[[paste0("dpH", g)]])))
  }))
  bt[, diff := dpH - dpU]
  obs_tab <- rbindlist(lapply(seq_len(NG), function(g) {
    nU <- paste0("dpU", g); nH <- paste0("dpH", g); dv <- setNames(c(1, -1), c(nH, nU))
    bg <- bt[sz == g]
    data.table(design = design, source = "observed", sz = g, n_rows = nobs(m),
               b_U = coef(m)[[nU]], b_H = coef(m)[[nH]], diff = coef(m)[[nH]] - coef(m)[[nU]],
               se_diff_an = sqrt(as.numeric(t(dv) %*% V[names(dv), names(dv)] %*% dv)),
               se_U_bb = sd(bg$dpU), se_H_bb = sd(bg$dpH), se_diff_bb = sd(bg$diff), n_boot = nrow(bg))
  }))
  # slope of the asymmetry in size (top minus bottom tercile), with bootstrap SE
  bw <- dcast(bt, b ~ sz, value.var = "diff")
  obs_tab[, `:=`(trend = diff[sz == NG] - diff[sz == 1L],
                 se_trend_bb = sd(bw[[as.character(NG)]] - bw[["1"]]))]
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
    rr <- rbindlist(lapply(seq_len(NG), function(g) data.table(design = design, source = mm$lab, sz = g, n_rows = nrow(du),
                                            b_U = coef(ms)[[paste0("dpU", g)]], b_H = coef(ms)[[paste0("dpH", g)]],
                                            diff = coef(ms)[[paste0("dpH", g)]] - coef(ms)[[paste0("dpU", g)]],
                                            mean_p_U = du[isR == 0L & sz == g, mean(y_sim)],
                                            mean_p_H = du[isR == 1L & sz == g, mean(y_sim)])))
    rr[, trend := diff[sz == NG] - diff[sz == 1L]]
    rows[[length(rows) + 1L]] <- rr
  }
  out[[design]] <- rbindlist(rows, fill = TRUE)
  rm(r, du); gc(FALSE)
  toc(sprintf("design %s", design))
}
tab <- rbindlist(out, fill = TRUE)
# observed minus model, in bootstrap SEs of the observed difference
obs <- tab[source == "observed", .(design, sz, obs_diff = diff, se = se_diff_bb, obs_trend = trend, se_trend = se_trend_bb)]
cmp <- merge(tab[source != "observed", .(design, sz, model = source, mod_diff = diff, mod_trend = trend)], obs, by = c("design", "sz"))
cmp[, `:=`(t_diff = (obs_diff - mod_diff) / se, t_trend = (obs_trend - mod_trend) / se_trend)]
print(tab, digits = 4); print(cmp, digits = 4)
saveRDS(list(table = tab, compare = cmp, first_stage = rbindlist(fs_all), boot = boots, coverage = cov_tab,
                           design = list(u_rate = U_RATE, ext_q = EXT_Q, b_boot = B_BOOT, f_share = F_SHARE, b0 = b0,
                                         se = "Bayesian bootstrap over stocks (Exp(1)), both stages; analytic two-way (fund, stock) for reference",
                                         benchmark = "same CF logit on model probabilities, cutoff re-solved with c b0 dp in the index")), p_res(paste0(EX, ".rds")))
fwrite(tab, p_exh(paste0(EX, ".csv")))
fwrite(cmp, p_exh(sprintf("%s_compare.csv", EX)))
toc("S76 done")
