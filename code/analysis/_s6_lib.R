# ==============================================================================
# Attentive Asset Demand - shared Section 6 counterfactual machinery
# File: code/analysis/_s6_lib.R
# Sourced by T09_cf1.R, T10_cf2.R, F03_horizon_mult.R (indirectly, via the T10
# rds) and S62_absorption.R so that Tables 9-10, Figure 3 and the Section 6.2
# text use ONE parameter set, ONE ownership matrix, ONE set of clamps and ONE set
# of Krinsky-Robb parameter draws.
#
# Parameter set (the KEY FIX of the rebuild):
#   - Stage-1 13F attention parameters: the exact-cutoff fixed top-1,000 Table 8
#     fit p_res("T08_13f_m4.rds") (same columns as the 13F part of the old
#     res_33_unified_exact_cutoff.rds: c_m4, se_c, psi_lm, tau_dl, mean_phi,
#     mean_mu, hold_rate, exit_rate, entry_rate). The old script 29 read the
#     linear-cutoff fit res_28b_13f_fixed1k.rds instead (banks phi 29.1% vs 22.8%),
#     which is why the old text quoted 1.88/1.87 and 3.46/3.40 for the same object.
#   - Stage-2 and single-stage b0: p_res("T06_prop4.rds")$p4_13f (old
#     res_04_13f_scaling.rds element names: b0_1stage, se_1stage, b0_s2_ppml,
#     se_s2_ppml, alpha_s1).
#   - Household b0: element hh_b0 of T06_prop4.rds if present; otherwise the
#     2015-2017 median AUM-weighted household GMM slope from the upstream KY19
#     two-stage bundle IIA_WORK/t_ky19_twostage_13f_full.rds (read-only, as old
#     scripts 29/35 did). The source is recorded in every output.
#
# Elasticity formulas (Proposition prop:elast), applied type by type:
#   one quarter (SR): eqs. (el_entry)-(el_retain) weighted by entrant/incumbent
#   shares; stationary (LR): eq. (el_lr); horizon h: exact two-state Markov cohort
#   recursion of old script 35. The recursion equals SR at h = 1 and converges
#   to LR as h -> infinity (checked numerically in T10). ONE set of clamps for
#   every horizon (those of old script 29): b0_s2 in [-0.5, 0.95], phi and mu in
#   [0.02, 0.99], c >= 0, psi_p >= 0, tau_p >= -0.5. Old script 35 left c and
#   psi_p unclamped, so its h = 1 elasticity (0.648) differed from Table 10
#   (0.647); with one set of clamps they coincide by construction.
#
# Ownership matrix: stock-by-type 13F ownership shares over 2015Q4, 2016Q4,
#   2017Q4 (all CRSP stocks with ME > 0 in IN$stock_q), households = 1 - 13F
#   (KY19 definition), institutional total capped at 95% of ME as before.
#   This requires positive holdings of ALL KY19-typed 13F institutions with no
#   holding-count filter. IN$f13_holdings keeps only institution-quarters with
#   20-1,000 holdings (and only stocks with full characteristics), which drops
#   the largest quasi-indexers and would mechanically inflate the household
#   share. The pending builder output p_build("f13_holdings_all.parquet")
#   (columns f, type, q_idx, k, mv; every typed institution, every stock) is
#   therefore required; see s6_holdings_path(). Setting the environment variable
#   AAD_S6_ALLOW_FILTERED=1 runs on IN$f13_holdings instead and stamps every
#   output with that source (for smoke tests only, not for the paper).
#
# Krinsky-Robb draws: 2,000 parameter draws (not a fund sample; kept as in the
#   old scripts), seed SEED_AAD. Drawn independently (normal, diagonal) for
#   b0_1s, b0_s2 (T06 SEs), c (T08 se_c), and phi, mu if T08 reports se_phi /
#   se_mu (the exact-cutoff fit of old script 33 reported no SE for the mean
#   attention probabilities; then phi and mu are held at their point estimates
#   and this is recorded in the output).
# ==============================================================================
if (!exists("IN")) source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))

S6_QTRS   <- as.IDate(c("2015-12-31", "2016-12-31", "2017-12-31"))
S6_KR_B   <- 2000L
S6_H      <- 20L
S6_HOLD_ALL <- p_build("f13_holdings_all.parquet")   # PENDING builder output (see header)

# ---- Holdings source --------------------------------------------------------------
s6_holdings_path <- function() {
  if (file.exists(S6_HOLD_ALL))
    return(list(path = S6_HOLD_ALL, src = "f13_holdings_all: all KY19-typed 13F institutions, no holding-count filter"))
  if (identical(Sys.getenv("AAD_S6_ALLOW_FILTERED"), "1")) {
    warning("Section 6 runs on IN$f13_holdings (20-1,000 holdings): institutional ownership is understated. NOT for the paper.")
    return(list(path = IN$f13_holdings, src = "IN$f13_holdings (20-1,000 holdings; understates institutional ownership; smoke test only)"))
  }
  stop("Section 6 needs positive holdings of ALL KY19-typed 13F institutions (no nh filter): ",
       S6_HOLD_ALL, " is missing. Add it to code/build/B02_13f_panels.R, or set AAD_S6_ALLOW_FILTERED=1 for a smoke test.")
}

# Convert a holdings/ME ratio to a common unit (old scripts' heuristic)
s6_mv_scale <- function(ratio_median) {
  if (!is.finite(ratio_median)) stop("Unit check failed: no overlapping holdings and market caps")
  if (ratio_median > 50) 1e-3 else if (ratio_median < 0.01) 1e3 else 1.0
}

# ---- Parameters -------------------------------------------------------------------
s6_load_pars <- function() {
  f06 <- p_res("T06_prop4.rds"); f08 <- p_res("T08_13f_m4.rds")
  for (f_ in c(f06, f08)) if (!file.exists(f_)) stop("Missing upstream exhibit result: ", f_)
  r06 <- readRDS(f06)
  p4_raw <- if (!is.null(r06$p4_13f)) r06$p4_13f else r06$res_04_13f_scaling$p4_13f
  p4 <- as.data.table(p4_raw)[order(type)]
  r08 <- readRDS(f08)
  m4 <- as.data.table(if (is.data.frame(r08)) r08 else r08$f13)[order(type)]
  need4 <- c("type", "b0_1stage", "se_1stage", "b0_s2_ppml", "se_s2_ppml")
  need8 <- c("type", "c_m4", "se_c", "psi_lm", "tau_dl", "mean_phi", "mean_mu", "hold_rate", "exit_rate", "entry_rate")
  if (length(setdiff(need4, names(p4)))) stop("T06_prop4.rds$p4_13f lacks: ", paste(setdiff(need4, names(p4)), collapse = ", "))
  if (length(setdiff(need8, names(m4)))) stop("T08_13f_m4.rds lacks: ", paste(setdiff(need8, names(m4)), collapse = ", "))
  if (!"se_phi" %in% names(m4)) m4[, se_phi := NA_real_]
  if (!"se_mu"  %in% names(m4)) m4[, se_mu  := NA_real_]
  if (!"alpha_s1" %in% names(p4)) p4[, alpha_s1 := NA_real_]
  if (!"type_name" %in% names(p4)) p4[, type_name := TYPE_NAMES[type]]
  pars <- merge(
    p4[, .(type, type_name, b0_1s = b0_1stage, se_1s = se_1stage,
           b0_s2 = b0_s2_ppml, se_s2 = se_s2_ppml, alpha_u11 = alpha_s1)],
    m4[, .(type, phi = mean_phi, se_phi, mu = mean_mu, se_mu, c_s2 = c_m4, se_c,
           psi_p = psi_lm, tau_del = tau_dl, P_emp = hold_rate, exit_emp = exit_rate,
           entry_emp = entry_rate)],
    by = "type")[order(type)]
  if (!identical(pars$type, 1:6)) stop("Section 6 needs all six 13F types 1-6 in T06 and T08")
  # household b0
  if (!is.null(r06$hh_b0)) {
    hh_b0 <- as.numeric(r06$hh_b0); hh_src <- "T06_prop4.rds$hh_b0"
  } else {
    ts13 <- readRDS(p_iia("t_ky19_twostage_13f_full.rds"))
    bt <- as.data.table(ts13$by_type_q)
    hh_b0 <- bt[type == 0 & year %in% 2015:2017, median(b0_gmm_aum, na.rm = TRUE)]
    hh_src <- "IIA_WORK/t_ky19_twostage_13f_full.rds by_type_q (type 0, 2015-2017 median b0_gmm_aum)"
  }
  clamp <- pars[, .(type, b0_s2_clamped = b0_s2 < -0.5 | b0_s2 > 0.95, c_neg = c_s2 < 0,
                    psi_neg = psi_p < 0, tau_floor = tau_del < -0.5,
                    phi_clamped = phi < 0.02 | phi > 0.99, mu_clamped = mu < 0.02 | mu > 0.99)]
  list(pars = pars, hh_b0 = hh_b0, hh_src = hh_src, clamp = clamp,
       kr_phi_mu = all(is.finite(pars$se_phi)) && all(is.finite(pars$se_mu)))
}

# ---- Type-level primitives (single set of clamps) ----------------------------------
# P: list or data.table with b0_s2, phi, mu, c_s2, psi_p, tau_del, exit_emp, P_emp
s6_prim <- function(P, b0_shift = 0, c_scale = 1, psi_scale = 1, tau_scale = 1) {
  b0  <- pmin(pmax(P$b0_s2 + b0_shift, -0.50), 0.95)
  phi <- pmin(pmax(P$phi, 0.02), 0.99)
  mu  <- pmin(pmax(P$mu,  0.02), 0.99)
  cc  <- pmax(P$c_s2, 0.0) * c_scale
  psi <- pmax(P$psi_p, 0.0) * psi_scale
  tau <- pmax(P$tau_del, -0.50) * tau_scale
  qR  <- pmin(pmax(1.0 - P$exit_emp / mu, 0.05), 0.98)
  pR  <- (1.0 - mu) + mu * qR
  pE_t <- (1.0 - pR) * P$P_emp / pmax(1.0 - P$P_emp, 0.05)
  qE  <- pmin(pmax(pE_t / phi, 0.02), 0.95)
  pE  <- phi * qE
  Plr <- pE / (pE + (1.0 - pR))
  A_E <- cc * b0 * (1.0 - qE) + psi * (1.0 - phi)              # entry-margin price response
  dpE <- pE * A_E
  dpR <- mu * qR * (1.0 - qR) * cc * b0 - mu * (1.0 - mu) * (1.0 - qR) * tau * b0
  list(b0 = b0, phi = phi, mu = mu, cc = cc, psi = psi, tau = tau, qR = qR, pR = pR,
       qE = qE, pE = pE, Plr = Plr, A_E = A_E, dpE = dpE, dpR = dpR)
}

# One-quarter, Stage-2 and stationary type elasticities (old script 29 formulas)
s6_type_el <- function(P, ...) {
  m <- s6_prim(P, ...)
  e_s2  <- 1.0 - m$b0
  ent_s <- 1.0 - m$pR
  e_ret <- e_s2 - m$dpR / m$pR
  e_ent <- e_s2 - m$A_E
  e_sr  <- (1.0 - ent_s) * e_ret + ent_s * e_ent
  e_lr  <- e_s2 - (1.0 - m$Plr) * m$cc * m$b0 * ((1.0 - m$qE) + m$qR) -
           (1.0 - m$Plr) * (m$psi * (1.0 - m$phi) - m$tau * m$b0 * (1.0 - m$mu))
  list(e_1s = 1.0 - P$b0_1s, e_s2 = e_s2, e_sr = e_sr, e_lr = e_lr,
       P_ret = m$pR, P_ent = m$pE, P_LR = m$Plr, ent_s = ent_s, phi = m$phi,
       q_E = m$qE, q_R = m$qR, rho = pmin(pmax(m$pR - m$pE, 0.0), 0.99))
}

# Exact cohort recursion (old script 35): type elasticity components at h = 1..H
# Returns 6 x H matrices: inc_int, inc_ext, ent_int, ent_ext and e = their sum.
s6_path_el <- function(P, H = S6_H, ...) {
  m <- s6_prim(P, ...)
  n <- length(m$b0)
  out <- lapply(1:5, function(i) matrix(NA_real_, n, H))
  names(out) <- c("inc_int", "inc_ext", "ent_int", "ent_ext", "e")
  s1 <- rep(1.0, n); ds1 <- rep(0.0, n); s0 <- rep(0.0, n); ds0 <- rep(0.0, n)
  dd <- m$pR - m$pE
  for (h in seq_len(H)) {
    ds1n <- ds1 * dd + s1 * m$dpR + (1.0 - s1) * m$dpE
    s1n  <- s1 * m$pR + (1.0 - s1) * m$pE
    ds0n <- ds0 * dd + s0 * m$dpR + (1.0 - s0) * m$dpE
    s0n  <- s0 * m$pR + (1.0 - s0) * m$pE
    s1 <- s1n; ds1 <- ds1n; s0 <- s0n; ds0 <- ds0n
    out$inc_int[, h] <- s1 * (1.0 - m$b0)
    out$inc_ext[, h] <- -ds1
    out$ent_int[, h] <- (1.0 - s1) * (1.0 - m$b0)
    out$ent_ext[, h] <- -((1.0 - m$Plr) / m$Plr) * ds0
  }
  out$e <- out$inc_int + out$inc_ext + out$ent_int + out$ent_ext
  out
}

# ---- Ownership matrix (cached) ----------------------------------------------------
s6_ownership <- function(hp = s6_holdings_path(), refresh = FALSE) {
  cache <- p_res("S6_ownership_2015_2017.rds")
  if (!refresh && file.exists(cache)) {
    oc <- readRDS(cache)
    if (identical(oc$src, hp$src) && oc$mtime_src == as.numeric(file.mtime(hp$path)) &&
        oc$mtime_sq == as.numeric(file.mtime(IN$stock_q))) return(oc)
  }
  sq <- rd(IN$stock_q, c("k", "qtr", "me"))
  sq <- sq[as.IDate(qtr) %in% S6_QTRS & !is.na(me) & me > 0, .(k = as.integer(k), r = as.IDate(qtr), me)]
  sq[, q13 := as.integer(4L * year(r) + quarter(r))]
  ht <- rd_sql(sprintf("
    SELECT q_idx AS q13, CAST(k AS INTEGER) AS k, CAST(type AS INTEGER) AS type, sum(mv) AS mv_tp
    FROM read_parquet('%s') WHERE mv > 0 AND type BETWEEN 1 AND 6 AND q_idx IN (%s)
    GROUP BY 1, 2, 3", hp$path, paste(sort(unique(sq$q13)), collapse = ",")))
  chk <- merge(ht[, .(tot_mv = sum(mv_tp)), by = .(q13, k)], sq, by = c("q13", "k"))
  sc <- s6_mv_scale(median(chk$tot_mv / chk$me, na.rm = TRUE))
  ht[, mv_tp := mv_tp * sc]
  own_w <- dcast(ht, q13 + k ~ type, value.var = "mv_tp", fill = 0.0)
  for (tp in 1:6) if (!as.character(tp) %in% names(own_w)) own_w[, (as.character(tp)) := 0.0]
  stw <- merge(sq, own_w, by = c("q13", "k"), all.x = TRUE)
  tcols <- as.character(1:6)
  for (tp in tcols) stw[is.na(get(tp)), (tp) := 0.0]
  stw[, tot_inst := `1` + `2` + `3` + `4` + `5` + `6`]
  stw[, cap_fac := fifelse(tot_inst > 0.95 * me, 0.95 * me / tot_inst, 1.0)]
  n_capped <- stw[cap_fac < 1, .N]
  for (tp in tcols) stw[, (tp) := (get(tp) * cap_fac) / me]
  stw[, th_inst := `1` + `2` + `3` + `4` + `5` + `6`]
  stw[, th_hh := pmax(1.0 - th_inst, 0.05)]
  setorder(stw, r, -me)
  stw[, me_rk := seq_len(.N), by = r]
  stw[, me_q := ceiling(frank(me) / .N * 5L), by = r]
  oc <- list(stw = stw, src = hp$src, mv_scale = sc, n_capped = n_capped,
             mtime_src = as.numeric(file.mtime(hp$path)), mtime_sq = as.numeric(file.mtime(IN$stock_q)))
  saveRDS(oc, cache)
  oc
}
s6_OM <- function(stw) as.matrix(stw[, c("th_hh", as.character(1:6)), with = FALSE])
s6_E  <- function(OM, e_hh, e_type) as.numeric(OM %*% c(e_hh, e_type))

# ---- Krinsky-Robb parameter draws (shared by T09, T10, S62) ------------------------
s6_kr_draws <- function(pars, B = S6_KR_B, seed = SEED_AAD, draw_phi_mu = TRUE) {
  set.seed(seed)
  n <- nrow(pars)
  drw <- function(m, s) {
    s <- ifelse(is.finite(s), s, 0.0)
    matrix(rnorm(B * n), B, n) * matrix(s, B, n, byrow = TRUE) + matrix(m, B, n, byrow = TRUE)
  }
  D <- list(b0_1s = drw(pars$b0_1s, pars$se_1s), b0_s2 = drw(pars$b0_s2, pars$se_s2),
            phi = drw(pars$phi, pars$se_phi), mu = drw(pars$mu, pars$se_mu),
            c_s2 = drw(pars$c_s2, pars$se_c))
  if (!draw_phi_mu) { D$phi[] <- matrix(pars$phi, B, n, byrow = TRUE); D$mu[] <- matrix(pars$mu, B, n, byrow = TRUE) }
  D$B <- B; D$seed <- seed
  D
}
s6_par_draw <- function(pars, D, b) {
  list(b0_1s = D$b0_1s[b, ], b0_s2 = D$b0_s2[b, ], phi = D$phi[b, ], mu = D$mu[b, ],
       c_s2 = D$c_s2[b, ], psi_p = pars$psi_p, tau_del = pars$tau_del,
       exit_emp = pars$exit_emp, P_emp = pars$P_emp)
}

# ---- Table 9 evaluator (old script 29 eval_cf1) ------------------------------------
# Band = ranks 401-600 within each quarter of the ownership matrix.
s6_eval_cf1 <- function(OM_b, e_hh, el, d_psi, d_pass) {
  E_1s_b <- s6_E(OM_b, e_hh, el$e_1s)
  E_sr_b <- s6_E(OM_b, e_hh, el$e_sr)
  vis_sh <- as.numeric(OM_b[, 2:7, drop = FALSE] %*% (el$ent_s * (1.0 - el$phi))) * d_psi
  dp_1s  <- 100 * d_pass / E_1s_b
  dp_vis <- 100 * vis_sh / E_sr_b
  dp_pas <- 100 * d_pass / E_sr_b
  dp_tot <- dp_vis + dp_pas
  c(ky19 = median(dp_1s), two_stage = median(dp_tot),
    vis_share = ifelse(median(dp_tot) > 0, 100 * median(dp_vis) / median(dp_tot), 0))
}

# Old-value helper: read an old rds element safely
s6_old <- function(file, expr) {
  p <- file.path(OLD_WORK, file)
  if (!file.exists(p)) return(NA_real_)
  x <- readRDS(p)
  tryCatch(as.numeric(eval(expr, envir = list(x = x))), error = function(e) NA_real_)
}
