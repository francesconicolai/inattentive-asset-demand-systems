# ==============================================================================
# Attentive Asset Demand - exhibit T11 (Table 11, tab:app_core_rob)
# File: code/analysis/T11_core_rob.R
# Purpose: Robustness of the Table 5 core/peripheral reallocation to five style
#   definitions: 5-char Euclidean at the 50th / 25th / 75th percentile of held
#   distances, 5-char L1 at the median, 2-D (size, B/M) Euclidean at the median.
#   Every row requires >= 15 unheld candidates in each bucket.
# Ports: code/01e_core_periph_robustness.R (all of it).
# Inputs: iia.duckdb fea/ev/h, flows2.parquet, IN$mf_fq (fund universe),
#   IN$stock_q. Via code/analysis/_cash_merger_base.R.
# Outputs: AAD_WORK/results/T11_core_rob.rds, out/exhibits/T11_core_rob.csv,
#   T11_core_rob.tex, T11_core_rob_numbers.csv.
# rds structure (replaces res_01e_core_periph_robustness.rds): the SAME
#   data.table as before, one row per definition with columns def, N, h_core,
#   h_per, cand1, cand0, d11, se11, d10, se10, d01, se01, d00, se00, asym,
#   se_asym, t_asym, int1, se_int1, int0, se_int0; sample flow and universe rule
#   are attached as attributes "flow" and "univ_rule".
# Changes vs old script:
#   * Fund universe: funds must be in IN$mf_fq (active, Sammon-Shim passive
#     screen) in the year of r0 (old: every fund in iia.fea; no fund sampling).
#     Event exclusions, 20 <= nh0 <= 100, 1% screens and the 15-candidate filter
#     are unchanged.
#   * The L1 distance block is built column by column with in-place accumulation
#     (same numbers, lower peak memory).
#   * No bootstrap or optimiser (WLS / OLS with two-way clustered SEs).
# Note: the old header lists a sixth definition (Lipper peer popularity) that the
#   old script never estimated; it is not in Table 11 and is not ported.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_cash_merger_base.R"))
EX <- "T11_core_rob"
tic()

cnt <- build_cm_counts()
sq  <- load_cm_stock_z(with_style25 = FALSE)
cnt <- cm_attach_qtr0(cnt, sq)
hh <- load_cm_holdings(cnt); h0_dt <- hh$h0; h1_dt <- hh$h1; rm(hh)
zc <- c("z_lme", "z_bm", "z_op", "z_inv", "z_beta")
sqz <- function() sq[, c("k", "qtr", zc), with = FALSE][, qtr0 := qtr][, qtr := NULL]

# ---- Centroids and cutoffs -----------------------------------------------------------
h0_z <- merge(h0_dt, sqz(), by = c("k", "qtr0"))
h0_z[, w0 := mv0 / sum(mv0), by = .(f, r0)]
cent <- h0_z[, .(c_lme = sum(w0 * z_lme), c_bm = sum(w0 * z_bm), c_op = sum(w0 * z_op),
                 c_inv = sum(w0 * z_inv), c_beta = sum(w0 * z_beta)), by = .(f, r0, qtr0)]
h0_z <- merge(h0_z, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta)], by = c("f", "r0"))
h0_z[, `:=`(
  d_euc5 = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2),
  d_l1   = abs(z_lme - c_lme) + abs(z_bm - c_bm) + abs(z_op - c_op) + abs(z_inv - c_inv) + abs(z_beta - c_beta),
  d_2d   = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2))]
taus <- h0_z[, .(tau_e50 = median(d_euc5), tau_e25 = as.numeric(quantile(d_euc5, 0.25)),
                 tau_e75 = as.numeric(quantile(d_euc5, 0.75)), tau_l1 = median(d_l1), tau_2d = median(d_2d)), by = .(f, r0)]
cent <- merge(cent, taus, by = c("f", "r0"))
h0_z <- merge(h0_z, taus, by = c("f", "r0"))
h_held <- h0_z[, .(n_held_u = .N, nh_e50 = sum(d_euc5 <= tau_e50), nh_e25 = sum(d_euc5 <= tau_e25),
                   nh_e75 = sum(d_euc5 <= tau_e75), nh_l1 = sum(d_l1 <= tau_l1), nh_2d = sum(d_2d <= tau_2d)), by = .(f, r0)]

# ---- Candidate pools per quarter ------------------------------------------------------
q_list <- sort(unique(cent$qtr0))
cp_list <- vector("list", length(q_list))
for (i in seq_along(q_list)) {
  qq <- q_list[i]
  sq_q <- sq[qtr == qq]; ce_q <- cent[qtr0 == qq]
  if (nrow(sq_q) == 0L || nrow(ce_q) == 0L) next
  Z5 <- as.matrix(sq_q[, ..zc]); C5 <- as.matrix(ce_q[, .(c_lme, c_bm, c_op, c_inv, c_beta)])
  # Exact distances, built term by term in the same order as d_euc5 / d_2d above, so a
  # held stock at the cutoff is classified identically in the raw and held counts.
  S2 <- outer(C5[, 1], Z5[, 1], "-")^2 + outer(C5[, 2], Z5[, 2], "-")^2
  D_2 <- sqrt(S2)
  for (cc in 3:5) S2 <- S2 + outer(C5[, cc], Z5[, cc], "-")^2
  D_5 <- sqrt(S2); rm(S2)
  DL1 <- abs(outer(C5[, 1], Z5[, 1], "-"))
  for (cc in 2:5) DL1 <- DL1 + abs(outer(C5[, cc], Z5[, cc], "-"))
  cp_list[[i]] <- data.table(
    f = ce_q$f, r0 = ce_q$r0, n_univ = nrow(sq_q),
    nr_e50 = as.integer(rowSums(D_5 <= ce_q$tau_e50)), nr_e25 = as.integer(rowSums(D_5 <= ce_q$tau_e25)),
    nr_e75 = as.integer(rowSums(D_5 <= ce_q$tau_e75)), nr_l1 = as.integer(rowSums(DL1 <= ce_q$tau_l1)),
    nr_2d = as.integer(rowSums(D_2 <= ce_q$tau_2d)))
  rm(D_5, D_2, DL1)
}
DEFS <- c("e50", "e25", "e75", "l1", "2d")
cp_dt <- merge(rbindlist(cp_list), h_held, by = c("f", "r0"), all.x = TRUE)
for (nm in DEFS) {
  cp_dt[, paste0("nc1_", nm) := pmax(get(paste0("nr_", nm)) - get(paste0("nh_", nm)), 0L)]
  cp_dt[, paste0("nc0_", nm) := pmax((n_univ - n_held_u) - get(paste0("nc1_", nm)), 0L)]
}
toc("candidate pools done")

# ---- Target classification (leave-target-out centroid) --------------------------------
cnt_j <- merge(cnt, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op, j_inv = z_inv, j_beta = z_beta)], by = c("j", "qtr0"))
cnt_j <- merge(cnt_j, cent, by = c("f", "r0", "qtr0"))
cnt_j <- merge(cnt_j, h0_z[, .(f, r0, j = k, wj_z = w0)], by = c("f", "r0", "j"), all.x = TRUE)
cnt_j[is.na(wj_z), wj_z := 0]
cnt_j[, `:=`(cl_lme = (c_lme - wj_z * j_lme) / pmax(1 - wj_z, 1e-6), cl_bm = (c_bm - wj_z * j_bm) / pmax(1 - wj_z, 1e-6),
             cl_op = (c_op - wj_z * j_op) / pmax(1 - wj_z, 1e-6), cl_inv = (c_inv - wj_z * j_inv) / pmax(1 - wj_z, 1e-6),
             cl_beta = (c_beta - wj_z * j_beta) / pmax(1 - wj_z, 1e-6))]
cnt_j[, `:=`(
  dj_euc5 = sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2 + (j_op - cl_op)^2 + (j_inv - cl_inv)^2 + (j_beta - cl_beta)^2),
  dj_l1   = abs(j_lme - cl_lme) + abs(j_bm - cl_bm) + abs(j_op - cl_op) + abs(j_inv - cl_inv) + abs(j_beta - cl_beta),
  dj_2d   = sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2))]
cnt_j[, `:=`(Mj_e50 = as.integer(dj_euc5 <= tau_e50), Mj_e25 = as.integer(dj_euc5 <= tau_e25),
             Mj_e75 = as.integer(dj_euc5 <= tau_e75), Mj_l1 = as.integer(dj_l1 <= tau_l1), Mj_2d = as.integer(dj_2d <= tau_2d))]

# ---- Entries and continuing holdings ----------------------------------------------------
h1_ef <- merge(cnt_j[, .(eid, f, r0, r1, qtr0, j)], h1_dt, by = c("f", "r1"), allow.cartesian = TRUE)[k != j]
h1_ef <- merge(h1_ef, h0_dt[, .(f, r0, k, mv0)], by = c("f", "r0", "k"), all.x = TRUE)
h1_ef <- merge(h1_ef, sqz(), by = c("k", "qtr0"))
h1_ef <- merge(h1_ef, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_e50, tau_e25, tau_e75, tau_l1, tau_2d)], by = c("f", "r0"))
h1_ef[, `:=`(
  dk_euc5 = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2),
  dk_l1   = abs(z_lme - c_lme) + abs(z_bm - c_bm) + abs(z_op - c_op) + abs(z_inv - c_inv) + abs(z_beta - c_beta),
  dk_2d   = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2))]
h1_ef[, `:=`(Mk_e50 = as.integer(dk_euc5 <= tau_e50), Mk_e25 = as.integer(dk_euc5 <= tau_e25),
             Mk_e75 = as.integer(dk_euc5 <= tau_e75), Mk_l1 = as.integer(dk_l1 <= tau_l1), Mk_2d = as.integer(dk_2d <= tau_2d))]
ent_l <- list(); cont_l <- list()
for (nm in DEFS) {
  mk <- paste0("Mk_", nm)
  ent_l[[nm]] <- h1_ef[is.na(mv0), setNames(list(sum(get(mk) == 1L), sum(get(mk) == 0L)),
                                             paste0(c("e1_", "e0_"), nm)), by = .(eid, f)]
  cont_l[[nm]] <- h1_ef[!is.na(mv0), setNames(list(sum(mv0[get(mk) == 1L]), sum(mv1[get(mk) == 1L]),
                                                   sum(mv0[get(mk) == 0L]), sum(mv1[get(mk) == 0L])),
                                              paste0(c("m01_", "m11_", "m00_", "m10_"), nm)), by = .(eid, f)]
}
rm(h1_ef); gc()
dt <- merge(cnt_j, cp_dt, by = c("f", "r0"))
for (nm in DEFS) {
  dt <- merge(dt, ent_l[[nm]], by = c("eid", "f"), all.x = TRUE)
  dt <- merge(dt, cont_l[[nm]], by = c("eid", "f"), all.x = TRUE)
  for (p in c("e1_", "e0_")) set(dt, which(is.na(dt[[paste0(p, nm)]])), paste0(p, nm), 0L)
}
toc("entries done")

# ---- Estimation per definition ------------------------------------------------------------
run_def <- function(nm, label) {
  nc1 <- dt[[paste0("nc1_", nm)]]; nc0 <- dt[[paste0("nc0_", nm)]]
  sub <- dt[nc1 >= 15L & nc0 >= 15L]
  h1 <- as.integer(sub$holder == 1L & sub[[paste0("Mj_", nm)]] == 1L)
  h0 <- as.integer(sub$holder == 1L & sub[[paste0("Mj_", nm)]] == 0L)
  mk <- function(y, w, c1) data.table(eid = sub$eid, f = sub$f, y = y, w_cand = w, is_c1 = c1, h1 = h1, h0 = h0,
                                      flow2 = sub$flow2, nh0_ex = sub$nh0_ex, lnh0 = sub$lnh0, win_d = sub$win_d)
  st <- rbind(mk(1e4 * sub[[paste0("e1_", nm)]] / sub[[paste0("nc1_", nm)]], sub[[paste0("nc1_", nm)]], 1L),
              mk(1e4 * sub[[paste0("e0_", nm)]] / sub[[paste0("nc0_", nm)]], sub[[paste0("nc0_", nm)]], 0L))
  st[, `:=`(d11 = as.integer(is_c1 == 1L & h1 == 1L), d01 = as.integer(is_c1 == 1L & h0 == 1L),
            d10 = as.integer(is_c1 == 0L & h1 == 1L), d00 = as.integer(is_c1 == 0L & h0 == 1L))]
  m <- feols(y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1,
             st, weights = ~w_cand, cluster = ~eid + f)
  b <- coef(m); V <- vcov(m); dd <- cm_diff(m, "d01", "d10")
  m01 <- sub[[paste0("m01_", nm)]]; m11 <- sub[[paste0("m11_", nm)]]
  m00 <- sub[[paste0("m00_", nm)]]; m10 <- sub[[paste0("m10_", nm)]]
  sub[, `:=`(h1 = h1, h0 = h0, int_d = fifelse(m01 > 0 & m11 > 0 & m00 > 0 & m10 > 0, log(m11 / m01) - log(m10 / m00), NA_real_))]
  si <- sub[!is.na(int_d)][cm_q_cut(int_d)]
  mi <- feols(int_d ~ h1 + h0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, si, cluster = ~eid + f)
  data.table(def = label, N = nrow(sub), h_core = sum(h1), h_per = sum(h0),
             cand1 = round(mean(sub[[paste0("nc1_", nm)]])), cand0 = round(mean(sub[[paste0("nc0_", nm)]])),
             d11 = b[["d11"]], se11 = sqrt(V["d11", "d11"]), d10 = b[["d10"]], se10 = sqrt(V["d10", "d10"]),
             d01 = b[["d01"]], se01 = sqrt(V["d01", "d01"]), d00 = b[["d00"]], se00 = sqrt(V["d00", "d00"]),
             asym = dd[["est"]], se_asym = dd[["se"]], t_asym = dd[["t"]],
             int1 = cm_b(mi, "h1"), se_int1 = cm_se(mi, "h1"), int0 = cm_b(mi, "h0"), se_int0 = cm_se(mi, "h0"))
}
labels <- c(e50 = "1. 5-char Euclidean, median (baseline)", e25 = "2. 5-char Euclidean, 25th pct (tight core)",
            e75 = "3. 5-char Euclidean, 75th pct (broad core)", l1 = "4. 5-char L1 Manhattan, median",
            `2d` = "5. 2D Size + BM Euclidean, median")
res_tab <- rbindlist(lapply(DEFS, function(nm) run_def(nm, labels[[nm]])))
print(res_tab)
setattr(res_tab, "flow", attr(cnt, "flow")); setattr(res_tab, "univ_rule", CM_UNIV_RULE)
save_exhibit(EX, res_tab, res_tab)

# .tex body rows
star <- function(b, s) { p <- 2 * pnorm(-abs(b / s)); if (p < .01) "\\sym{***}" else if (p < .05) "\\sym{**}" else if (p < .1) "\\sym{*}" else "" }
rowlab <- c("1.\\ 5-char Euclidean, median", "2.\\ 5-char Euclidean, 25th pct", "3.\\ 5-char Euclidean, 75th pct",
            "4.\\ 5-char $L_1$ Manhattan, median", "5.\\ 2D Size + BM Euclidean, median")
tex <- character()
for (i in seq_len(nrow(res_tab))) {
  r <- res_tab[i]
  e <- function(b, s) sprintf("$%.2f$%s", b, star(b, s)); s2 <- function(s) sprintf("$(%.2f)$", s)
  e4 <- function(b, s) sprintf("$%.4f$%s", b, star(b, s)); s4 <- function(s) sprintf("$(%.4f)$", s)
  tex <- c(tex,
    sprintf("%s & %s & %s & %s & %s & %s & %s / %s \\\\", rowlab[i], e(r$d11, r$se11), e(r$d10, r$se10), e(r$d01, r$se01),
            e(r$d00, r$se00), e(r$asym, r$se_asym), e4(r$int1, r$se_int1), e4(r$int0, r$se_int0)),
    sprintf(" & %s & %s & %s & %s & %s & %s / %s \\\\[3pt]", s2(r$se11), s2(r$se10), s2(r$se01), s2(r$se00), s2(r$se_asym),
            s4(r$se_int1), s4(r$se_int0)))
}
writeLines(tex, p_exh(paste0(EX, ".tex")))

# ---- Numbers quoted in the paper -----------------------------------------------------------
old <- readRDS(file.path(OLD_WORK, "res_01e_core_periph_robustness.rds"))
vals <- c("d11", "se11", "d10", "se10", "d01", "se01", "d00", "se00", "asym", "se_asym", "int1", "se_int1", "int0", "se_int0", "cand1", "cand0", "N")
nums <- rbindlist(lapply(seq_along(DEFS), function(i) data.table(
  key_ = paste0("row", i, "_", DEFS[i], "_", vals),
  value = as.numeric(unlist(res_tab[i, ..vals])), old_value = as.numeric(unlist(old[i, ..vals])),
  note = sprintf("Table 11 row %d", i))))
nums <- rbind(nums, data.table(
  key_ = c("N_min", "N_max"), value = c(min(res_tab$N), max(res_tab$N)),
  old_value = c(min(old$N), max(old$N)), note = "caption 89,731 to 91,565 fund-deals"))
save_numbers(EX, nums)
toc("T11 done")
