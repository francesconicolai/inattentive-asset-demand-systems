# ==============================================================================
# Attentive Asset Demand - exhibit S75 (portfolio-level held-versus-unheld symmetry)
# File: code/analysis/S75_portfolio_sym.R
# Purpose: the symmetry test at the level where the model's cross effects are
#   detectable (S72: pair effects are O(1/S); portfolio effects add up), with large
#   exogenous price moves and a model benchmark instead of a zero null.
#   Unit: fund f, quarter q. Portfolios: H = stocks held at q-1, U = unheld menu.
#     N_U = number of entries (stocks of U held at q), N_H = number of H kept.
#     r_H, r_U = mean log-ME change (q-1 to q) over H and over U (a uniform 1-unit
#     shift of every price in the portfolio moves r by 1).
#   Two equations, 2SLS, stacked so the cross coefficients are tested jointly:
#     N_U = b_UH r_H + b_UU r_U + controls + FE
#     N_H = b_HH r_H + b_HU r_U + controls + FE
#   Slutsky symmetry under full consideration: b_UH = b_HU (the effect on all of
#   U of shifting all H prices equals the effect on all of H of shifting all U).
#   Instruments (large exogenous moves only):
#     (1) EXTREME FIT: z_H = mean over H of FIT_k x 1{|FIT_k| in the top decile of
#         the quarter}, FIT leaving out fund f's own trade (B06) for held stocks;
#         z_U likewise over U. The non-extreme part of FIT is a control, so the
#         variation comes from Coval-Stafford-type pressure only.
#     (2) RUSSELL RD (June quarters, 2007-2023): z_H = mean over H of
#         1{in band} x 1{predicted R2000} (B07, banding), with portfolio controls
#         for the share in band and the band running variable on each side.
#   Controls: log |H|, log |U|, mean lagged log ME of H and of U, fund flow (pct)
#   and its square. FE: fund and Lipper class x quarter (both per equation).
#   SEs: two-way clustered by fund and quarter.
#   Model benchmark (2017-2023 holdout, exact cutoff, S47 M1 and M4, S73 M4t):
#     with G = dP/dgamma and D = dP/dp per row, S = sum G over the menu,
#     b_UH = -(sum_U G)(sum_H D)/S,  b_HU = -(sum_H G)(sum_U D)/S,
#     b_HH = sum_H D - (sum_H G)(sum_H D)/S,  b_UU = sum_U D - (sum_U G)(sum_U D)/S,
#     averaged over fund-quarters. M1 implies b_UH = b_HU exactly.
#     M4t adds the trigger channel: a price shift changes |abret|, so for held rows
#     D gains (q - 1) mu (1 - mu) tau_ar x 10 x sign(abret).
# Inputs: IN$mf_s1_full, IN$stock_fit, IN$mf_pos_triggers, IN$russell_rd,
#   IN$ibes_q, IN$mf_fund_flows, IN$mf_test; p_res S47 and S73.
# Outputs: p_res("S75_portfolio_sym.rds"), out/exhibits/S75_portfolio_sym.csv,
#   S75_portfolio_sym_model.csv.
# Status: proposal-stage; not in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S75_portfolio_sym"
EXT_Q <- 0.90      # top decile of |FIT| within the quarter = "large" pressure
RU_BW <- 1.5       # Russell band half-width, pp of cumulative market-cap share
tic()

# ---- 1. Stock-quarter table ------------------------------------------------------
ib <- rd(IN$ibes_q, c("k", "q_idx", "lme_l1"))[!is.na(q_idx) & !is.na(lme_l1)]
ib[, `:=`(k = as.numeric(k), q_idx = as.integer(q_idx))]
ib <- unique(ib, by = c("k", "q_idx"))
fitq <- rd(IN$stock_fit, c("k", "q_idx", "fit"))
fitq[, `:=`(k = as.numeric(k), q_idx = as.integer(q_idx), fit = 100 * fit)]
fitq[, ext := as.integer(abs(fit) >= quantile(abs(fit), EXT_Q)), by = q_idx]
stk <- merge(ib, fitq, by = c("k", "q_idx"), all.x = TRUE)
ru <- rd(IN$russell_rd, c("k", "q_idx", "year", "run", "z_ru", "prev_r1000"))[year >= 2007L]
ru[, `:=`(k = as.numeric(k), q_idx = as.integer(q_idx))]
ru <- unique(ru, by = c("k", "q_idx"))
ru[, band := as.integer(abs(run) <= RU_BW)]
stk <- merge(stk, ru[, .(k, q_idx, run, z_ru, band, prev_r1000)], by = c("k", "q_idx"), all.x = TRUE)
stk[is.na(fit), `:=`(fit = 0, ext = 0L)]
stk[is.na(band), `:=`(band = 0L, z_ru = 0L, run = 0)]
stk[band == 0L, `:=`(z_ru = 0L, run = 0)]
cat(sprintf("stock-quarters %s; extreme-FIT share %.3f; Russell in-band stock-years %d\n",
            format(nrow(stk), big.mark = ","), stk[, mean(ext)], stk[band == 1L, .N]))
# stock-level Russell first stage: June-quarter log-ME change on z_ru, local linear by side
ruq <- merge(stk[band == 1L], rd(IN$stock_q, c("k", "qtr", "lme"))[, .(k = as.numeric(k), qtr = as.IDate(qtr), lme)][
  rd(IN$q_map, c("qtr", "q_idx"))[, .(qtr = as.IDate(qtr), q_idx = as.integer(q_idx))], on = "qtr", nomatch = NULL],
  by = c("k", "q_idx"))
ruq[, dp := lme - lme_l1]
fs_ru_stock <- feols(dp ~ z_ru + run + run:z_ru | q_idx^prev_r1000, data = ruq, cluster = ~k, notes = FALSE)
print(summary(fs_ru_stock))
toc("stock table")

# ---- 2. Fund-quarter portfolios (DuckDB over all choice sets) ---------------------
# One query per quarter partition (a single query over all 198.7M choice rows with
# the trigger join ran for 2.5 hours without finishing on 2026-12-05).
con <- db_connect_mem()
duckdb_register(con, "stk", stk)
trig <- rd(IN$mf_pos_triggers, c("f", "q_idx", "k", "fit_loo"))
trig[, `:=`(f = as.numeric(f), q_idx = as.integer(q_idx), k = as.numeric(k))]
qdirs <- list.dirs(IN$mf_s1_full, recursive = FALSE, full.names = TRUE)
qnums <- as.integer(sub("^q_idx=", "", basename(qdirs)))
fq <- rbindlist(lapply(seq_along(qdirs), function(i) {
  tq <- trig[q_idx == qnums[i]]
  if (DBI::dbExistsTable(con, "tq")) duckdb_unregister(con, "tq")
  duckdb_register(con, "tq", tq)
  setDT(dbGetQuery(con, sprintf("
  WITH r AS (
    SELECT p.f, %d AS q_idx, p.lipper, p.D, p.D_l1, p.lme - s.lme_l1 AS dp, s.lme_l1 AS lml,
           CASE WHEN p.D_l1 = 1 THEN coalesce(t.fit_loo, s.fit) ELSE s.fit END AS fv, s.ext,
           s.band, s.z_ru, s.run
    FROM read_parquet('%s/*.parquet') p
    JOIN (SELECT * FROM stk WHERE q_idx = %d) s ON s.k = p.k
    LEFT JOIN tq t ON t.f = p.f AND t.k = p.k
    WHERE p.lme IS NOT NULL)
  SELECT f, q_idx, any_value(lipper) AS lipper,
         sum(D_l1) AS nH, sum(1 - D_l1) AS nU,
         sum(D * D_l1) AS NH, sum(D * (1 - D_l1)) AS NU,
         avg(CASE WHEN D_l1 = 1 THEN dp END) AS rH, avg(CASE WHEN D_l1 = 0 THEN dp END) AS rU,
         avg(CASE WHEN D_l1 = 1 THEN lml END) AS lmlH, avg(CASE WHEN D_l1 = 0 THEN lml END) AS lmlU,
         avg(CASE WHEN D_l1 = 1 THEN fv * ext END) AS zH, avg(CASE WHEN D_l1 = 0 THEN fv * ext END) AS zU,
         avg(CASE WHEN D_l1 = 1 THEN fv * (1 - ext) END) AS cH, avg(CASE WHEN D_l1 = 0 THEN fv * (1 - ext) END) AS cU,
         avg(CASE WHEN D_l1 = 1 THEN band * z_ru END) AS ruH, avg(CASE WHEN D_l1 = 0 THEN band * z_ru END) AS ruU,
         avg(CASE WHEN D_l1 = 1 THEN band END) AS bH, avg(CASE WHEN D_l1 = 0 THEN band END) AS bU,
         avg(CASE WHEN D_l1 = 1 THEN band * run END) AS brH, avg(CASE WHEN D_l1 = 0 THEN band * run END) AS brU,
         avg(CASE WHEN D_l1 = 1 THEN band * run * z_ru END) AS brzH, avg(CASE WHEN D_l1 = 0 THEN band * run * z_ru END) AS brzU
  FROM r GROUP BY f, q_idx HAVING sum(D_l1) >= 10 AND sum(1 - D_l1) >= 10",
  qnums[i], gsub("\\\\", "/", qdirs[i]), qnums[i])))
}))
dbDisconnect(con, shutdown = TRUE)
rm(trig); gc(FALSE)
cat(sprintf("portfolio query: %d quarters, %d fund-quarters\n", length(qdirs), nrow(fq)))
fl <- rd(IN$mf_fund_flows, c("f", "q_idx", "flow_pct"))[, .(f = as.numeric(f), q_idx = as.integer(q_idx), flow_pct)]
fq[, f := as.numeric(f)]
fq <- merge(fq, fl, by = c("f", "q_idx"), all.x = TRUE)
fq <- fq[!is.na(rH) & !is.na(rU) & !is.na(flow_pct)]
fq[, `:=`(lnH = log(nH), lnU = log(nU), fl2 = flow_pct^2)]
n <- list(n_f = uniqueN(fq$f), n_fq = nrow(fq))
flow_log(EX, "S01", "Fund-quarters with >= 10 held and >= 10 unheld menu stocks, price changes and fund flow",
         n$n_f, n$n_fq, n$n_fq)
print(fq[, lapply(.SD, mean), .SDcols = c("nH", "nU", "NH", "NU", "rH", "rU", "zH", "zU", "ruH", "ruU", "bH", "bU")])
toc("fund-quarter portfolios")

# ---- 3. Stacked 2SLS ----------------------------------------------------------------
stack_2sls <- function(d, inst, ctrl, label) {
  L <- rbind(copy(d)[, `:=`(eq = "E", y = NU)], copy(d)[, `:=`(eq = "R", y = NH)])
  for (e in c("E", "R")) {
    for (v in c("rH", "rU", inst, ctrl)) L[, paste0(v, "_", e) := fifelse(eq == e, get(v), 0)]
  }
  rhs_ctrl <- paste(c(paste0(ctrl, "_E"), paste0(ctrl, "_R")), collapse = " + ")
  endo <- paste(c("rH_E", "rU_E", "rH_R", "rU_R"), collapse = " + ")
  ins <- paste(c(paste0(inst, "_E"), paste0(inst, "_R")), collapse = " + ")
  fml <- as.formula(sprintf("y ~ %s | f^eq + lipper^q_idx^eq | %s ~ %s", rhs_ctrl, endo, ins))
  m <- feols(fml, data = L, cluster = ~f + q_idx, notes = FALSE, warn = FALSE)
  b <- coef(m); V <- vcov(m)
  nm <- c(UH = "fit_rH_E", UU = "fit_rU_E", HH = "fit_rH_R", HU = "fit_rU_R")
  dv <- c(1, -1); ix <- nm[c("UH", "HU")]
  d_est <- sum(dv * b[ix]); d_se <- sqrt(as.numeric(t(dv) %*% V[ix, ix] %*% dv))
  fs_f <- tryCatch({ x <- fitstat(m, "ivf"); sapply(c("rH_E", "rU_E"), function(v) { y <- x[[paste0("ivf1::", v)]]; if (is.null(y)) NA_real_ else y$stat }) },
                   error = function(e) c(NA_real_, NA_real_))
  out <- data.table(design = label, n_fq = nrow(d), n_funds = uniqueN(d$f), n_q = uniqueN(d$q_idx),
                    b_UH = b[[nm["UH"]]], se_UH = sqrt(V[nm["UH"], nm["UH"]]),
                    b_HU = b[[nm["HU"]]], se_HU = sqrt(V[nm["HU"], nm["HU"]]),
                    b_HH = b[[nm["HH"]]], se_HH = sqrt(V[nm["HH"], nm["HH"]]),
                    b_UU = b[[nm["UU"]]], se_UU = sqrt(V[nm["UU"], nm["UU"]]),
                    diff = d_est, se_diff = d_se, fs_F_rH = fs_f[1], fs_F_rU = fs_f[2])
  out[, t_diff := diff / se_diff]
  list(tab = out, model = m)
}
CTRL <- c("lnH", "lnU", "lmlH", "lmlU", "flow_pct", "fl2")
fit_ext <- stack_2sls(fq, c("zH", "zU"), c(CTRL, "cH", "cU"), "extreme FIT, 2006-2023")
Q17 <- rd(IN$q_map, c("qtr", "q_idx"))[as.IDate(qtr) == as.IDate("2017-03-31"), as.integer(q_idx)]
fit_ext_h <- stack_2sls(fq[q_idx >= Q17], c("zH", "zU"), c(CTRL, "cH", "cU"), "extreme FIT, 2017-2023")
juneq <- unique(ru$q_idx)
fq_ru <- fq[q_idx %in% juneq]
fit_ru <- stack_2sls(fq_ru, c("ruH", "ruU"), c(CTRL, "bH", "bU", "brH", "brU", "brzH", "brzU"), "Russell RD, June 2007-2023")
tab <- rbind(fit_ext$tab, fit_ext_h$tab, fit_ru$tab)
print(tab, digits = 4)
# first stages (reduced form of each portfolio return on the instruments), for the record
fs_tab <- rbindlist(lapply(list(list(d = fq, i = c("zH", "zU"), c = c(CTRL, "cH", "cU"), l = "extreme FIT"),
                                list(d = fq_ru, i = c("ruH", "ruU"), c = c(CTRL, "bH", "bU", "brH", "brU", "brzH", "brzU"), l = "Russell RD")),
  function(s) rbindlist(lapply(c("rH", "rU"), function(y) {
    m <- feols(as.formula(sprintf("%s ~ %s | f + lipper^q_idx", y, paste(c(s$i, s$c), collapse = " + "))),
               data = s$d, cluster = ~f + q_idx, notes = FALSE)
    data.table(design = s$l, outcome = y, inst = s$i, coef = coef(m)[s$i], t = tstat(m)[s$i])
  }))))
print(fs_tab)
toc("2SLS")

# ---- 4. Model benchmark on the 2017-2023 holdout --------------------------------------
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
s73 <- readRDS(p_res("S73_trigger_mu.rds"))
b0 <- s47$b_s2[["fit_lme"]]
te <- ec_prep_mf(rd(IN$mf_test, EC_RAW_COLS), s47$b_s2, s47$bf_tr, is_test = TRUE, filter = "nh")
te <- ec_add_triggers(te)
P <- ec_pack(te, grad = FALSE)
s2_sign <- te$s2
rm(te); gc(FALSE)
bench <- function(mode, par, lab) {
  m <- ec_model(mode, par, P)
  sv <- ec_solve(P$start, P$w, P$isR, m$u, m$a, P$sl0, EC_SOLVE_TOL, 200L)
  q <- plogis(sv$g[P$fq] + m$u); a <- m$a
  G <- a * q * (1 - q); D <- G * par[1] * b0
  iE <- P$iE; iR <- P$iR
  if (mode == "m4") {
    D[iE] <- D[iE] + q[iE] * a[iE] * (1 - a[iE]) * par[6]
    D[iR] <- D[iR] + (q[iR] - 1) * a[iR] * (1 - a[iR]) * par[8] * b0
  }
  if (mode == "m4t") {
    D[iE] <- D[iE] + q[iE] * a[iE] * (1 - a[iE]) * par[6]
    D[iR] <- D[iR] + (q[iR] - 1) * a[iR] * (1 - a[iR]) * par[9] * 10 * s2_sign[iR]
  }
  H <- P$isR == 1L
  S <- gsum(G, P$fq, P$n_fq)
  GH <- gsum(G * H, P$fq, P$n_fq); GU <- S - GH
  DH <- gsum(D * H, P$fq, P$n_fq); DU <- gsum(D * (!H), P$fq, P$n_fq)
  data.table(model = lab, b_UH = mean(-GU * DH / S), b_HU = mean(-GH * DU / S),
             b_HH = mean(DH - GH * DH / S), b_UU = mean(DU - GU * DU / S), n_fq = P$n_fq)[, diff := b_UH - b_HU][]
}
mb <- rbind(bench("m1", unname(s47$f_m1$par), "M1 (S47)"),
            bench("m4", unname(s47$f_m4$par), "M4 (S47)"),
            bench("m4t", unname(s73$fits$m4t$fit$par), "M4t (S73)"))
print(mb, digits = 4)
toc("model benchmark")

# ---- 5. Compare observed with model ---------------------------------------------------
cmp <- CJ(design = tab$design, model = mb$model, sorted = FALSE)
cmp <- merge(cmp, tab[, .(design, obs_diff = diff, se_diff, obs_UH = b_UH, obs_HU = b_HU)], by = "design")
cmp <- merge(cmp, mb[, .(model, mod_diff = diff, mod_UH = b_UH, mod_HU = b_HU)], by = "model")
cmp[, `:=`(t_obs_minus_model = (obs_diff - mod_diff) / se_diff, mod_diff_over_se = mod_diff / se_diff)]
print(cmp, digits = 4)
save_exhibit(EX, tab, list(table = tab, first_stage = fs_tab, model = mb, compare = cmp,
                           ru_stock_fs = coeftable(fs_ru_stock),
                           design = list(ext_q = EXT_Q, ru_bw_pp = RU_BW, fe = "fund and Lipper x quarter, per equation",
                                         se = "two-way clustered by fund and quarter",
                                         benchmark = "exact cutoff, 2017-2023 holdout rows, mean over fund-quarters")))
fwrite(mb, p_exh(sprintf("%s_model.csv", EX)))
fwrite(cmp, p_exh(sprintf("%s_compare.csv", EX)))
toc("S75 done")
