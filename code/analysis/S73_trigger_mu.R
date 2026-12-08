# ==============================================================================
# Attentive Asset Demand - exhibit S73 (waking driven by triggers, not levels)
# File: code/analysis/S73_trigger_mu.R
# Purpose: re-specify the M4 waking probability mu with CHANGES to the position as
#   attention triggers, keeping the LEVEL of the Stage-2 index delta only in the
#   keep-if-awake decision qR (the exclusion of Heiss, McFadden, Winter,
#   Wuppermann and Zhou 2021 and Ho, Hogan and Scott Morton 2017). Exact
#   capacity-clearing cutoff, mutual funds, revealed waking (B04), training
#   2006-2016, holdout 2017-2023 (same panels and delta as S47).
#   Triggers (B06): t1 = |leave-own-fund-out FIT| (pct of ME),
#                   t2 = |abnormal return| / 10 (tens of pct).
#   Models:
#     M4    : mu = f(tau0, tau_dl * delta, tau_ds * style_dist)   (S47 baseline)
#     M4t   : mu = f(tau0, tau_fit t1, tau_ar t2, tau_ds)        (levels excluded)
#     M4tx  : M4t + tau_dl * delta  (does the level still move mu once triggers
#             are in? tests the exclusion in one direction)
#     M4tq  : M4t + kq_fit t1 + kq_ar t2 in the incumbent utility (do triggers move
#             keep-if-awake? over-identification check: Heiss-type exclusion says 0)
# Inputs: IN$mf_train, IN$mf_test, IN$mf_pos_trades, IN$mf_pos_triggers,
#   p_res("S47_exact_cutoff_mf.rds") (b_s2, bf_tr, M4 estimate for starts).
# Outputs: p_res("S73_trigger_mu.rds"), out/exhibits/S73_trigger_mu.csv,
#   out/exhibits/S73_trigger_mu_par.csv.
# Status: proposal-stage; not in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S73_trigger_mu"
tic()
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
b_s2 <- s47$b_s2; bf_tr <- s47$bf_tr
p_m4 <- unname(s47$f_m4$par)

s1_tr <- ec_add_rel(rd(IN$mf_train, c(EC_RAW_COLS, "ipw")))
tr_dt <- ec_prep_mf(s1_tr, b_s2, bf_tr, is_test = FALSE, filter = "nh"); rm(s1_tr); gc(FALSE)
tr_dt <- ec_add_triggers(tr_dt)
te_dt <- ec_prep_mf(rd(IN$mf_test, EC_RAW_COLS), b_s2, bf_tr, is_test = TRUE, filter = "nh"); gc(FALSE)
te_dt <- ec_add_triggers(te_dt)
trig_sum <- tr_dt[D_l1 == 1L, .(mean_t1 = weighted.mean(t1, ipw), sd_t1 = sd(t1), mean_t2 = weighted.mean(t2, ipw),
                                sd_t2 = sd(t2), cor_t1_dl = cor(t1, del), cor_t2_dl = cor(t2, del), cor_t1_t2 = cor(t1, t2))]
print(trig_sum)
P_tr <- ec_pack(tr_dt, grad = TRUE)
P_te <- ec_pack(te_dt, grad = FALSE); rm(te_dt); gc(FALSE)
toc("panels prepared")

# start values: M4 preference and screening block, waking block from M4 intercept
st <- list(
  m4   = p_m4,
  m4t  = c(p_m4[1:7], 0, 0, p_m4[9]),
  m4tx = c(p_m4[1:7], 0, 0, p_m4[9], p_m4[8]),
  m4tq = c(p_m4[1:7], 0, 0, p_m4[9], 0, 0))
fits <- list(); evs <- list(); rows <- list()
for (md in names(st)) {
  obj <- ec_objective(md, P_tr)
  gck <- ec_grad_check(obj, st[[md]])
  cat(sprintf("%s gradient check at start: %.2e\n", md, gck))
  f <- ec_fit(obj, st[[md]], md, must_converge = FALSE)
  names(f$par) <- EC_NAMES[[md]]
  vc <- tryCatch(ec_cluster_vcov(obj, unname(f$par), P_tr), error = function(e) NULL)
  se <- if (is.null(vc)) rep(NA_real_, length(f$par)) else vc$se
  names(se) <- EC_NAMES[[md]]
  ev_tr <- ec_eval(md, unname(f$par), P_tr)
  ev_te <- ec_eval(md, unname(f$par), P_te)
  fits[[md]] <- list(fit = f, se = se, grad_check = gck, ev_tr = ev_tr[setdiff(names(ev_tr), "ll_fq")])
  evs[[md]] <- ev_te
  rows[[md]] <- data.table(model = md, n_par = length(f$par), conv = f$convergence, train_nll = f$objective,
                           c = f$par[["c_s2"]], se_c = se[["c_s2"]], s = f$par[["s_cost"]], se_s = se[["s_cost"]],
                           mean_mu = ev_tr$mean_mu, mean_qR = ev_tr$mean_qR, mean_phi = ev_tr$mean_phi,
                           ll_hold = ev_te$ll_all, ll_hold_R = ev_te$ll_R, ll_hold_E = ev_te$ll_E)
  print(round(rbind(est = f$par, se = se), 4))
  rm(obj); gc(FALSE)
  toc(sprintf("%s fitted", md))
}
tab <- rbindlist(rows)
vu <- rbindlist(lapply(setdiff(names(evs), "m4"), function(md) {
  v <- ec_vuong(evs[["m4"]]$ll_fq, evs[[md]]$ll_fq, P_te)
  data.table(model = md, vs = "m4", gain_pts = v$gain, t = v$t)
}))
vu <- rbind(vu, {
  v <- ec_vuong(evs[["m4t"]]$ll_fq, evs[["m4tq"]]$ll_fq, P_te); data.table(model = "m4tq", vs = "m4t", gain_pts = v$gain, t = v$t) },
  {
  v <- ec_vuong(evs[["m4t"]]$ll_fq, evs[["m4tx"]]$ll_fq, P_te); data.table(model = "m4tx", vs = "m4t", gain_pts = v$gain, t = v$t) })
# in-sample LR tests of the exclusions (nll is mean weighted; scale by W_tot)
lr <- data.table(
  test = c("tau_dl = 0 given triggers (m4tx vs m4t)", "kq_fit = kq_ar = 0 (m4tq vs m4t)"),
  lr = 2 * P_tr$W_tot * c(tab[model == "m4t", train_nll] - tab[model == "m4tx", train_nll],
                         tab[model == "m4t", train_nll] - tab[model == "m4tq", train_nll]),
  df = c(1L, 2L))
lr[, note := "weighted (ipw) LR, indicative only; fund-clustered Wald below"]
wald <- data.table(
  param = c("tau_fit (m4t)", "tau_ar (m4t)", "tau_dl (m4tx)", "kq_fit (m4tq)", "kq_ar (m4tq)"),
  est = c(fits$m4t$fit$par[["tau_fit"]], fits$m4t$fit$par[["tau_ar"]], fits$m4tx$fit$par[["tau_dl"]],
          fits$m4tq$fit$par[["kq_fit"]], fits$m4tq$fit$par[["kq_ar"]]),
  se = c(fits$m4t$se[["tau_fit"]], fits$m4t$se[["tau_ar"]], fits$m4tx$se[["tau_dl"]],
         fits$m4tq$se[["kq_fit"]], fits$m4tq$se[["kq_ar"]]))
wald[, t := est / se]
print(tab, digits = 4); print(vu); print(lr); print(wald)
par_tab <- rbindlist(lapply(names(fits), function(md) data.table(model = md, param = names(fits[[md]]$fit$par),
                                                                 est = fits[[md]]$fit$par, se = fits[[md]]$se)))
saveRDS(list(table = tab, vuong = vu, lr = lr, wald = wald, par = par_tab, fits = fits, trig_sum = trig_sum,
             design = list(t1 = "|fit_loo| pct of ME (B06)", t2 = "|abret| / 10, pct (B06)",
                           start = "S47 M4", se = "fund-clustered sandwich")), p_res(sprintf("%s.rds", EX)))
fwrite(tab, p_exh(sprintf("%s.csv", EX)))
fwrite(par_tab, p_exh(sprintf("%s_par.csv", EX)))
fwrite(rbind(vu[, .(key = paste(model, "vs", vs), value = t, what = "Vuong t")],
             wald[, .(key = param, value = t, what = "Wald t")]), p_exh(sprintf("%s_tests.csv", EX)))
toc("S73 done")
