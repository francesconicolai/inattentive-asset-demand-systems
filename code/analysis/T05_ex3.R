# ==============================================================================
# Attentive Asset Demand - exhibit T05 (Table 5, tab:ex3)
# File: code/analysis/T05_ex3.R
# Purpose: Core versus peripheral reallocation around 100%-cash acquisitions.
#   (a) Table 5: candidate-weighted entry hazards (bp per unheld stock) by deleted
#       target type x destination type, off-diagonal asymmetry, and continuing-
#       holdings relative growth, fund-specific 5-characteristic Euclidean style
#       distance (Definition A).
#   (b) In-text count-level entries per holder and the deleted-type x destination-
#       type IIA interaction test (Section 4.4).
#   (c) Appendix B.2 box check: coarse 5x5 size-by-B/M cells (Definition B).
# Ports: code/01c_section44_fund_stylebox_2x2.R (all of it)
#        code/20_m1_m2_m2minor_diagnostics.R Part B (count-level, IIA test)
# Inputs: iia.duckdb fea/ev/h, flows2.parquet, IN$mf_fq (fund universe),
#   IN$stock_q (characteristics). Via code/analysis/_cash_merger_base.R.
# Outputs: AAD_WORK/results/T05_ex3.rds, out/exhibits/T05_ex3.csv, T05_ex3.tex,
#   T05_ex3_numbers.csv.
# rds structure (replaces res_section44_stylebox_2x2.rds; same element names):
#   N_euc, n_holders_euc, n_h_euc1, n_h_euc0, mean_cand_euc1, mean_cand_euc0,
#   euc_haz_w, euc_haz_unw, euc_cnt (data.tables cell/est/se), euc_int_h, euc_int_w
#   (coeftables), N_box, n_h_box1, n_h_box0, mean_cand_box1, mean_cand_box0,
#   box_haz_w, box_int_h
#   plus new elements: m1_counts (= old out/m1_count_level_table4.csv), iia_test
#   (est/se/t/p), N_cnt, n_holders_cnt (count-level sample), m1_counts_aligned and
#   iia_test_aligned (count-level test on the Table 5 classification, see notes),
#   flow (sample flow), univ_rule.
# Changes vs old scripts:
#   * Fund universe: funds must be in IN$mf_fq (active, Sammon-Shim passive screen)
#     in the year of r0 (old: every fund in iia.fea; no fund sampling either way).
#     Event exclusions, 20 <= nh0 <= 100 band, 1% screens, >= 25 candidates per
#     bucket (Def. A) and the 1% screen on the continuing-holdings outcome unchanged.
#   * style25 (5x5 size x B/M cell) is rebuilt here from IN$stock_q with the old
#     upstream rule (independent all-stock quintiles of lme and bm by quarter),
#     because the B01 demand_stock_q does not carry it.
#   * No bootstrap or optimiser (OLS / WLS with two-way clustered SEs).
# Notes on the old code (kept for comparability, flagged):
#   * The count-level test quoted in the text (old script 20 Part B) classifies
#     core/peripheral with an EQUAL-weighted centroid, scores the target against
#     the full (not leave-target-out) centroid, and does not impose the >= 25
#     candidate filter, whereas Table 5 uses a value-weighted, leave-target-out
#     centroid. The old version is ported as m1_counts / iia_test (paper numbers);
#     m1_counts_aligned / iia_test_aligned repeat it on the Table 5 classification.
#   * Old 01c box definition counts any held stock with a style25 cell as core in
#     n_held_box1 (sum(n_s25 >= 1)); ported unchanged.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_cash_merger_base.R"))
EX <- "T05_ex3"
tic()

# ---- 1. Sample, characteristics, holdings ------------------------------------------
cnt <- build_cm_counts()
sq  <- load_cm_stock_z(with_style25 = TRUE)
cnt <- cm_attach_qtr0(cnt, sq)
cat(sprintf("Matched to quarterly characteristics: N = %d (%d holders)\n", nrow(cnt), sum(cnt$holder)))
hh <- load_cm_holdings(cnt); h0_dt <- hh$h0; h1_dt <- hh$h1; rm(hh)
toc("holdings loaded")

# ---- 2. Fund-quarter centroids (value-weighted) and median distance -------------------
zc <- c("z_lme", "z_bm", "z_op", "z_inv", "z_beta")
h0_z <- merge(h0_dt, sq[, c("k", "qtr", zc, "style25"), with = FALSE][, qtr0 := qtr][, qtr := NULL],
              by = c("k", "qtr0"))
h0_z[, w0 := mv0 / sum(mv0), by = .(f, r0)]
cent <- h0_z[, .(c_lme = sum(w0 * z_lme), c_bm = sum(w0 * z_bm), c_op = sum(w0 * z_op),
                 c_inv = sum(w0 * z_inv), c_beta = sum(w0 * z_beta), n_hz = .N), by = .(f, r0, qtr0)]
h0_z <- merge(h0_z, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta)], by = c("f", "r0"))
h0_z[, dist := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
tau_dt <- h0_z[, .(tau_med = median(dist)), by = .(f, r0)]
cent <- merge(cent, tau_dt, by = c("f", "r0"))
s25_cnt <- h0_z[!is.na(style25), .(n_s25 = .N), by = .(f, r0, style25)]

h0_z <- merge(h0_z, tau_dt, by = c("f", "r0"))
h0_z <- merge(h0_z, s25_cnt, by = c("f", "r0", "style25"), all.x = TRUE)
h0_z[is.na(n_s25), n_s25 := 0L]
h_held_counts <- h0_z[, .(n_held_u = .N, n_held_euc1 = sum(dist <= tau_med), n_held_box1 = sum(n_s25 >= 1L)), by = .(f, r0)]
s25_u <- sq[!is.na(style25), .(u_s25 = .N), by = .(qtr0 = qtr, style25)]
box_tot <- merge(merge(s25_cnt, cent[, .(f, r0, qtr0)], by = c("f", "r0")), s25_u,
                 by = c("qtr0", "style25"))[, .(n_raw_box1 = sum(u_s25)), by = .(f, r0)]

# ---- 3. Candidate pools: F x J distance blocks per quarter ------------------------------
q_list <- sort(unique(cent$qtr0))
cp_list <- vector("list", length(q_list))
for (i in seq_along(q_list)) {
  qq <- q_list[i]
  sq_q <- sq[qtr == qq]; ce_q <- cent[qtr0 == qq]
  if (nrow(sq_q) == 0L || nrow(ce_q) == 0L) next
  Z <- as.matrix(sq_q[, ..zc]); C <- as.matrix(ce_q[, .(c_lme, c_bm, c_op, c_inv, c_beta)])
  # Exact distances, built term by term in the same order as the held-stock distance
  # above, so the median-distance stock is classified identically in both counts (the
  # expanded |c|^2 + |z|^2 - 2c.z form put it on either side of tau_med by rounding).
  D <- outer(C[, 1], Z[, 1], "-")^2
  for (cc in 2:5) D <- D + outer(C[, cc], Z[, cc], "-")^2
  D <- sqrt(D)
  cp_list[[i]] <- data.table(f = ce_q$f, r0 = ce_q$r0, n_univ = nrow(sq_q),
                             n_raw_euc1 = as.integer(rowSums(D <= ce_q$tau_med)))
  rm(D)
}
cp_dt <- rbindlist(cp_list)
cp_dt <- merge(cp_dt, h_held_counts, by = c("f", "r0"), all.x = TRUE)
cp_dt <- merge(cp_dt, box_tot, by = c("f", "r0"), all.x = TRUE)
cp_dt[is.na(n_raw_box1), n_raw_box1 := 0L]
cp_dt[, `:=`(
  n_cand_euc1 = pmax(n_raw_euc1 - n_held_euc1, 0L),
  n_cand_euc0 = pmax((n_univ - n_held_u) - (n_raw_euc1 - n_held_euc1), 0L),
  n_cand_box1 = pmax(n_raw_box1 - n_held_box1, 0L),
  n_cand_box0 = pmax((n_univ - n_held_u) - (n_raw_box1 - n_held_box1), 0L))]
toc("candidate pools done")

# ---- 4. Target classification (leave-target-out centroid) -------------------------------
cnt_j <- merge(cnt, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op,
                           j_inv = z_inv, j_beta = z_beta, j_s25 = style25)], by = c("j", "qtr0"))
cnt_j <- merge(cnt_j, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_med)], by = c("f", "r0"))
cnt_j <- merge(cnt_j, h0_z[, .(f, r0, j = k, wj_z = w0)], by = c("f", "r0", "j"), all.x = TRUE)
cnt_j[is.na(wj_z), wj_z := 0]
cnt_j[, `:=`(cl_lme = (c_lme - wj_z * j_lme) / pmax(1 - wj_z, 1e-6), cl_bm = (c_bm - wj_z * j_bm) / pmax(1 - wj_z, 1e-6),
             cl_op = (c_op - wj_z * j_op) / pmax(1 - wj_z, 1e-6), cl_inv = (c_inv - wj_z * j_inv) / pmax(1 - wj_z, 1e-6),
             cl_beta = (c_beta - wj_z * j_beta) / pmax(1 - wj_z, 1e-6))]
cnt_j[, dist_j := sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2 + (j_op - cl_op)^2 + (j_inv - cl_inv)^2 + (j_beta - cl_beta)^2)]
cnt_j[, M_j_euc := as.integer(dist_j <= tau_med)]
cnt_j <- merge(cnt_j, s25_cnt[, .(f, r0, j_s25 = style25, n_s25_j = n_s25)], by = c("f", "r0", "j_s25"), all.x = TRUE)
cnt_j[is.na(n_s25_j), n_s25_j := 0L]
cnt_j[, M_j_box := as.integer((n_s25_j - holder) >= 1L)]

# ---- 5. Entries and continuing holdings -------------------------------------------------
ef_keys <- cnt_j[, .(eid, f, r0, r1, qtr0, j)]
h1_ef <- merge(ef_keys, h1_dt, by = c("f", "r1"), allow.cartesian = TRUE)[k != j]
h1_ef <- merge(h1_ef, h0_dt[, .(f, r0, k, mv0)], by = c("f", "r0", "k"), all.x = TRUE)
h1_ef <- merge(h1_ef, sq[, c("k", "qtr", zc, "style25"), with = FALSE][, qtr0 := qtr][, qtr := NULL], by = c("k", "qtr0"))
h1_ef <- merge(h1_ef, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_med)], by = c("f", "r0"))
h1_ef[, M_k_euc := as.integer(sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 +
                                   (z_inv - c_inv)^2 + (z_beta - c_beta)^2) <= tau_med)]
h1_ef <- merge(h1_ef, s25_cnt[, .(f, r0, style25, n_s25_k = n_s25)], by = c("f", "r0", "style25"), all.x = TRUE)
h1_ef[is.na(n_s25_k), n_s25_k := 0L]
h1_ef[, M_k_box := fifelse(is.na(mv0), as.integer(n_s25_k >= 1L), as.integer(n_s25_k >= 2L))]
ents_ef <- h1_ef[is.na(mv0), .(ent_euc1 = sum(M_k_euc == 1L), ent_euc0 = sum(M_k_euc == 0L),
                               ent_box1 = sum(M_k_box == 1L), ent_box0 = sum(M_k_box == 0L)), by = .(eid, f)]
cont_ef <- h1_ef[!is.na(mv0), .(
  mv0_euc1 = sum(mv0[M_k_euc == 1L]), mv1_euc1 = sum(mv1[M_k_euc == 1L]),
  mv0_euc0 = sum(mv0[M_k_euc == 0L]), mv1_euc0 = sum(mv1[M_k_euc == 0L]),
  mv0_box1 = sum(mv0[M_k_box == 1L]), mv1_box1 = sum(mv1[M_k_box == 1L]),
  mv0_box0 = sum(mv0[M_k_box == 0L]), mv1_box0 = sum(mv1[M_k_box == 0L])), by = .(eid, f)]
rm(h1_ef); gc()

dt <- merge(cnt_j, cp_dt, by = c("f", "r0"))
dt <- merge(dt, ents_ef, by = c("eid", "f"), all.x = TRUE)
dt <- merge(dt, cont_ef, by = c("eid", "f"), all.x = TRUE)
for (cc in c("ent_euc1", "ent_euc0", "ent_box1", "ent_box0")) set(dt, which(is.na(dt[[cc]])), cc, 0L)
dt <- dt[n_cand_euc1 >= 25L & n_cand_euc0 >= 25L]
dt[, `:=`(
  haz_euc1 = 1e4 * ent_euc1 / n_cand_euc1, haz_euc0 = 1e4 * ent_euc0 / n_cand_euc0,
  haz_box1 = fifelse(n_cand_box1 >= 25L, 1e4 * ent_box1 / n_cand_box1, NA_real_),
  haz_box0 = fifelse(n_cand_box0 >= 25L, 1e4 * ent_box0 / n_cand_box0, NA_real_),
  int_diff_euc = fifelse(mv0_euc1 > 0 & mv1_euc1 > 0 & mv0_euc0 > 0 & mv1_euc0 > 0,
                         log(mv1_euc1 / mv0_euc1) - log(mv1_euc0 / mv0_euc0), NA_real_),
  int_diff_box = fifelse(mv0_box1 > 0 & mv1_box1 > 0 & mv0_box0 > 0 & mv1_box0 > 0,
                         log(mv1_box1 / mv0_box1) - log(mv1_box0 / mv0_box0), NA_real_),
  h_euc1 = as.integer(holder == 1L & M_j_euc == 1L), h_euc0 = as.integer(holder == 1L & M_j_euc == 0L),
  h_box1 = as.integer(holder == 1L & M_j_box == 1L), h_box0 = as.integer(holder == 1L & M_j_box == 0L),
  wj_euc1 = fifelse(holder == 1L & M_j_euc == 1L, wj, 0), wj_euc0 = fifelse(holder == 1L & M_j_euc == 0L, wj, 0))]
cat(sprintf("Final N = %d | holders %d (core %d, periph %d) | pools core %.0f periph %.0f\n",
            nrow(dt), sum(dt$holder), sum(dt$h_euc1), sum(dt$h_euc0), mean(dt$n_cand_euc1), mean(dt$n_cand_euc0)))

# ---- 6. Definition A: stacked hazards (Table 5 cols 1-2) ---------------------------------
stack_haz <- function(d, y1, y0, w1, w0, h1, h0) {
  st <- rbind(
    d[, .(eid, f, y = get(y1), w_cand = get(w1), is_c1 = 1L, h1 = get(h1), h0 = get(h0), flow2, nh0_ex, lnh0, win_d)],
    d[, .(eid, f, y = get(y0), w_cand = get(w0), is_c1 = 0L, h1 = get(h1), h0 = get(h0), flow2, nh0_ex, lnh0, win_d)])
  st[, `:=`(d11 = as.integer(is_c1 == 1L & h1 == 1L), d01 = as.integer(is_c1 == 1L & h0 == 1L),
            d10 = as.integer(is_c1 == 0L & h1 == 1L), d00 = as.integer(is_c1 == 0L & h0 == 1L))]
  st
}
fml_st <- y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1
haz_tab <- function(m) {
  V <- vcov(m); b <- coef(m); dd <- cm_diff(m, "d01", "d10")
  data.table(cell = c("1->1", "1->0", "0->1", "0->0", "asym_01_minus_10"),
             est = c(b[["d11"]], b[["d10"]], b[["d01"]], b[["d00"]], dd[["est"]]),
             se = c(sqrt(V["d11", "d11"]), sqrt(V["d10", "d10"]), sqrt(V["d01", "d01"]), sqrt(V["d00", "d00"]), dd[["se"]]))
}
st_euc <- stack_haz(dt, "haz_euc1", "haz_euc0", "n_cand_euc1", "n_cand_euc0", "h_euc1", "h_euc0")
m_euc_w  <- feols(fml_st, st_euc, weights = ~w_cand, cluster = ~eid + f)
m_euc_st <- feols(fml_st, st_euc, cluster = ~eid + f)
euc_haz_w <- haz_tab(m_euc_w); euc_haz_unw <- haz_tab(m_euc_st)
print(euc_haz_w)

m_euc_c1 <- feols(ent_euc1 ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt, cluster = ~eid + f)
m_euc_c0 <- feols(ent_euc0 ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt, cluster = ~eid + f)
euc_cnt <- data.table(cell = c("1->1", "1->0", "0->1", "0->0"),
  est = c(cm_b(m_euc_c1, "h_euc1"), cm_b(m_euc_c0, "h_euc1"), cm_b(m_euc_c1, "h_euc0"), cm_b(m_euc_c0, "h_euc0")),
  se  = c(cm_se(m_euc_c1, "h_euc1"), cm_se(m_euc_c0, "h_euc1"), cm_se(m_euc_c1, "h_euc0"), cm_se(m_euc_c0, "h_euc0")))

# Column 3: continuing holdings
dt_i <- dt[!is.na(int_diff_euc)][cm_q_cut(int_diff_euc)]
m_int_euc_h <- feols(int_diff_euc ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt_i, cluster = ~eid + f)
m_int_euc_w <- feols(int_diff_euc ~ wj_euc1 + wj_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt_i, cluster = ~eid + f)

# ---- 7. Definition B: 5x5 box (Appendix B.2) ---------------------------------------------
dt_b <- dt[!is.na(haz_box1) & !is.na(haz_box0)]
st_box <- stack_haz(dt_b, "haz_box1", "haz_box0", "n_cand_box1", "n_cand_box0", "h_box1", "h_box0")
m_box_w <- feols(fml_st, st_box, weights = ~w_cand, cluster = ~eid + f)
box_haz_w <- haz_tab(m_box_w)
dt_bi <- dt_b[!is.na(int_diff_box)][cm_q_cut(int_diff_box)]
box_int_tab <- if (nrow(dt_bi) > 100L) coeftable(feols(int_diff_box ~ h_box1 + h_box0 + flow2 + nh0_ex + lnh0 + win_d | eid + f,
                                                         dt_bi, cluster = ~eid + f))[1:2, ] else NULL
toc("Definitions A and B done")

# ---- 8. Count-level entries and IIA interaction (old script 20 Part B) ----------------------
# Old design: equal-weighted centroid from all r0 holdings with characteristics, median
# Euclidean distance of held stocks; target scored against the full centroid.
run_counts <- function(d) {
  m_c  <- feols(n_ent_core   ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, d, cluster = ~eid + f, notes = FALSE)
  m_p  <- feols(n_ent_periph ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, d, cluster = ~eid + f, notes = FALSE)
  m_d  <- feols(ent_diff     ~ h_core_del + h_periph_del + M_j + flow2 + lnh0 + win_d | eid + f, d, cluster = ~eid + f, notes = FALSE)
  list(tab = data.table(
    outcome = c("n_ent_core", "n_ent_periph", "diff_core_minus_periph"),
    after_core_del   = c(cm_b(m_c, "h_core_del"), cm_b(m_p, "h_core_del"), cm_b(m_d, "h_core_del")),
    se_core_del      = c(cm_se(m_c, "h_core_del"), cm_se(m_p, "h_core_del"), cm_se(m_d, "h_core_del")),
    after_periph_del = c(cm_b(m_c, "h_periph_del"), cm_b(m_p, "h_periph_del"), cm_b(m_d, "h_periph_del")),
    se_periph_del    = c(cm_se(m_c, "h_periph_del"), cm_se(m_p, "h_periph_del"), cm_se(m_d, "h_periph_del"))),
    iia = cm_diff(m_d, "h_core_del", "h_periph_del"))
}
h0_e <- merge(h0_dt[, .(f, r0, qtr0, k)], sq[, c("k", "qtr", zc), with = FALSE][, qtr0 := qtr][, qtr := NULL], by = c("k", "qtr0"))
fc <- h0_e[, .(c_lme = mean(z_lme), c_bm = mean(z_bm), c_op = mean(z_op), c_inv = mean(z_inv), c_beta = mean(z_beta)), by = .(f, r0, qtr0)]
h0_e <- merge(h0_e, fc, by = c("f", "r0", "qtr0"))
h0_e[, d5 := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
fc <- merge(fc, h0_e[, .(med_d = median(d5)), by = .(f, r0, qtr0)], by = c("f", "r0", "qtr0"))
rm(h0_e)
cnt_c <- merge(cnt, fc, by = c("f", "r0", "qtr0"))
cnt_c <- merge(cnt_c, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op, j_inv = z_inv, j_beta = z_beta)], by = c("j", "qtr0"))
cnt_c[, M_j := as.integer(sqrt((j_lme - c_lme)^2 + (j_bm - c_bm)^2 + (j_op - c_op)^2 + (j_inv - c_inv)^2 + (j_beta - c_beta)^2) <= med_d)]
fr_pairs <- unique(cnt_c[, .(f, r0, r1, qtr0, c_lme, c_bm, c_op, c_inv, c_beta, med_d)])
ent_dt <- merge(fr_pairs[, .(f, r0, r1, qtr0)], h1_dt[, .(f, r1, k)], by = c("f", "r1"), allow.cartesian = TRUE)
ent_dt <- ent_dt[!h0_dt, on = .(f, r0, k)]
ent_dt <- merge(ent_dt, sq[, c("k", "qtr", zc), with = FALSE][, qtr0 := qtr][, qtr := NULL], by = c("k", "qtr0"))
ent_dt <- merge(ent_dt, fr_pairs[, .(f, r0, r1, c_lme, c_bm, c_op, c_inv, c_beta, med_d)], by = c("f", "r0", "r1"))
ent_dt[, d5 := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
ent_agg <- ent_dt[, .(n_ent_core = sum(d5 <= med_d), n_ent_periph = sum(d5 > med_d)), by = .(f, r0, r1)]
rm(ent_dt)
cnt_c <- merge(cnt_c, ent_agg, by = c("f", "r0", "r1"), all.x = TRUE)
cnt_c[is.na(n_ent_core), n_ent_core := 0L][is.na(n_ent_periph), n_ent_periph := 0L]
cnt_c[, `:=`(h_core_del = holder * M_j, h_periph_del = holder * (1L - M_j), ent_diff = n_ent_core - n_ent_periph)]
rc <- run_counts(cnt_c)
print(rc$tab); print(rc$iia)

# Aligned variant: Table 5 sample and classification (value-weighted, leave-target-out)
# NOTE: as in old 20, entries counted here include stocks entering the h1 set only
# (target excluded), classified against the fund centroid.
dta <- copy(dt)[, `:=`(n_ent_core = ent_euc1, n_ent_periph = ent_euc0, M_j = M_j_euc,
                       h_core_del = h_euc1, h_periph_del = h_euc0, ent_diff = ent_euc1 - ent_euc0)]
rc_al <- run_counts(dta)
toc("count-level done")

# ---- 9. Save ----------------------------------------------------------------------------
res <- list(
  N_euc = nrow(dt), n_holders_euc = sum(dt$holder), n_h_euc1 = sum(dt$h_euc1), n_h_euc0 = sum(dt$h_euc0),
  mean_cand_euc1 = mean(dt$n_cand_euc1), mean_cand_euc0 = mean(dt$n_cand_euc0),
  euc_haz_w = euc_haz_w, euc_haz_unw = euc_haz_unw, euc_cnt = euc_cnt,
  euc_int_h = coeftable(m_int_euc_h)[1:2, ], euc_int_w = coeftable(m_int_euc_w)[1:2, ],
  N_box = nrow(dt_b), n_h_box1 = sum(dt_b$h_box1), n_h_box0 = sum(dt_b$h_box0),
  mean_cand_box1 = mean(dt_b$n_cand_box1), mean_cand_box0 = mean(dt_b$n_cand_box0),
  box_haz_w = box_haz_w, box_int_h = box_int_tab,
  m1_counts = rc$tab, iia_test = rc$iia, N_cnt = nrow(cnt_c), n_holders_cnt = sum(cnt_c$holder),
  m1_counts_aligned = rc_al$tab, iia_test_aligned = rc_al$iia,
  nobs = c(haz_w = nobs(m_euc_w), int_h = nobs(m_int_euc_h)),
  flow = attr(cnt, "flow"), univ_rule = CM_UNIV_RULE)

it <- coeftable(m_int_euc_h)
tab <- data.table(
  row = c("core_target_deleted", "periph_target_deleted", "asym_01_minus_10", "fund_deals"),
  core_entry_est = c(euc_haz_w[cell == "1->1", est], euc_haz_w[cell == "0->1", est], euc_haz_w[cell == "asym_01_minus_10", est], nrow(dt)),
  core_entry_se  = c(euc_haz_w[cell == "1->1", se],  euc_haz_w[cell == "0->1", se],  euc_haz_w[cell == "asym_01_minus_10", se], NA),
  periph_entry_est = c(euc_haz_w[cell == "1->0", est], euc_haz_w[cell == "0->0", est], NA, nrow(dt)),
  periph_entry_se  = c(euc_haz_w[cell == "1->0", se],  euc_haz_w[cell == "0->0", se], NA, NA),
  cont_est = c(it["h_euc1", 1], it["h_euc0", 1], NA, nrow(dt)),
  cont_se  = c(it["h_euc1", 2], it["h_euc0", 2], NA, NA))
save_exhibit(EX, tab, res)

star <- function(b, s) { p <- 2 * pnorm(-abs(b / s)); if (p < .01) "\\sym{***}" else if (p < .05) "\\sym{**}" else if (p < .1) "\\sym{*}" else "" }
f3 <- function(b, s, d = 3) sprintf("$%.*f$%s", d, b, star(b, s))
p3 <- function(s, d = 3) sprintf("$(%.*f)$", d, s)
writeLines(c(
  sprintf("Core target deleted ($M_{fj} = 1$) & %s & %s & %s \\\\", f3(tab$core_entry_est[1], tab$core_entry_se[1]),
          f3(tab$periph_entry_est[1], tab$periph_entry_se[1]), f3(tab$cont_est[1], tab$cont_se[1], 4)),
  sprintf(" & %s & %s & %s \\\\[3pt]", p3(tab$core_entry_se[1]), p3(tab$periph_entry_se[1]), p3(tab$cont_se[1], 4)),
  sprintf("Peripheral target deleted ($M_{fj} = 0$) & %s & %s & %s \\\\", f3(tab$core_entry_est[2], tab$core_entry_se[2]),
          f3(tab$periph_entry_est[2], tab$periph_entry_se[2]), f3(tab$cont_est[2], tab$cont_se[2], 4)),
  sprintf(" & %s & %s & %s \\\\", p3(tab$core_entry_se[2]), p3(tab$periph_entry_se[2]), p3(tab$cont_se[2], 4)),
  sprintf("Off-diagonal asymmetry & \\multicolumn{2}{c}{%s} & --- \\\\", f3(tab$core_entry_est[3], tab$core_entry_se[3])),
  sprintf(" & \\multicolumn{2}{c}{%s} & \\\\", p3(tab$core_entry_se[3])),
  sprintf("Fund-deals & $%s$ & $%s$ & $%s$ \\\\", format(nrow(dt), big.mark = "{,}"), format(nrow(dt), big.mark = "{,}"),
          format(nrow(dt), big.mark = "{,}"))), p_exh(paste0(EX, ".tex")))

# ---- 10. Numbers quoted in the paper ------------------------------------------------------
o44 <- readRDS(file.path(OLD_WORK, "res_section44_stylebox_2x2.rds"))
oc  <- old_csv("m1_count_level_table4.csv")
nb <- function(key, value, old, note = "") data.table(key_ = key, value = value, old_value = old, note = note)
cells <- c("1->1" = "d11", "1->0" = "d10", "0->1" = "d01", "0->0" = "d00", "asym_01_minus_10" = "asym")
num_cells <- rbindlist(lapply(names(cells), function(cl) rbind(
  nb(paste0("haz_", cells[[cl]]), euc_haz_w[cell == cl, est], o44$euc_haz_w[cell == cl, est], "Table 5 cols 1-2 / intro"),
  nb(paste0("haz_", cells[[cl]], "_se"), euc_haz_w[cell == cl, se], o44$euc_haz_w[cell == cl, se]))))
ctab <- rc$tab
nums <- rbindlist(list(
  num_cells,
  nb("int_core_del", it["h_euc1", 1], o44$euc_int_h["h_euc1", 1], "Table 5 col 3; text -0.0007"),
  nb("int_core_del_se", it["h_euc1", 2], o44$euc_int_h["h_euc1", 2]),
  nb("int_periph_del", it["h_euc0", 1], o44$euc_int_h["h_euc0", 1], "Table 5 col 3; text 0.0016"),
  nb("int_periph_del_se", it["h_euc0", 2], o44$euc_int_h["h_euc0", 2]),
  nb("N_fund_deals", nrow(dt), o44$N_euc, "Table 5 fund-deals 91,135"),
  nb("n_holders", sum(dt$holder), o44$n_holders_euc, "caption 17,960"),
  nb("n_holders_core", sum(dt$h_euc1), o44$n_h_euc1, "caption 7,018"),
  nb("n_holders_periph", sum(dt$h_euc0), o44$n_h_euc0, "caption 10,942"),
  nb("mean_pool_core", mean(dt$n_cand_euc1), o44$mean_cand_euc1, "text 393"),
  nb("mean_pool_periph", mean(dt$n_cand_euc0), o44$mean_cand_euc0, "text 3,384"),
  nb("pool_ratio", mean(dt$n_cand_euc0) / mean(dt$n_cand_euc1), o44$mean_cand_euc0 / o44$mean_cand_euc1, "text 8.6 times"),
  nb("cnt_N", nrow(cnt_c), 92716, "text N = 92,716 fund-deals; old from paper"),
  nb("cnt_holders", sum(cnt_c$holder), 17974, "text 17,974 holders; old from paper"),
  nb("cnt_core_after_periph", ctab[1, after_periph_del], oc[1, after_periph_del], "text +0.179"),
  nb("cnt_core_after_periph_se", ctab[1, se_periph_del], oc[1, se_periph_del], "text 0.053"),
  nb("cnt_periph_after_periph", ctab[2, after_periph_del], oc[2, after_periph_del], "text +0.063"),
  nb("cnt_periph_after_periph_se", ctab[2, se_periph_del], oc[2, se_periph_del], "text 0.070"),
  nb("cnt_diff_after_periph", ctab[3, after_periph_del], oc[3, after_periph_del], "text +0.115"),
  nb("cnt_diff_after_periph_se", ctab[3, se_periph_del], oc[3, se_periph_del], "text 0.069"),
  nb("cnt_core_after_core", ctab[1, after_core_del], oc[1, after_core_del], "text +0.034"),
  nb("cnt_core_after_core_se", ctab[1, se_core_del], oc[1, se_core_del], "text 0.072"),
  nb("cnt_periph_after_core", ctab[2, after_core_del], oc[2, after_core_del], "text +0.291"),
  nb("cnt_periph_after_core_se", ctab[2, se_core_del], oc[2, se_core_del], "text 0.085"),
  nb("cnt_diff_after_core", ctab[3, after_core_del], oc[3, after_core_del], "text -0.257"),
  nb("cnt_diff_after_core_se", ctab[3, se_core_del], oc[3, se_core_del], "text 0.084"),
  nb("iia_interaction", rc$iia[["est"]], oc[3, after_core_del] - oc[3, after_periph_del], "text -0.372"),
  nb("iia_interaction_se", rc$iia[["se"]], 0.103, "text SE 0.103; old from paper"),
  nb("iia_interaction_t", rc$iia[["t"]], -3.62, "text t = -3.62; old from paper"),
  nb("iia_interaction_aligned", rc_al$iia[["est"]], NA, "NEW: same test on Table 5 classification (not in paper)"),
  nb("iia_interaction_aligned_se", rc_al$iia[["se"]], NA, "NEW"),
  nb("box_share_core_targets_pct", 100 * sum(dt_b$h_box1) / sum(dt_b$holder), 100 * o44$n_h_box1 / (o44$n_h_box1 + o44$n_h_box0), "App. B.2 text 91%"),
  nb("box_n_periph_targets", sum(dt_b$h_box0), o44$n_h_box0, "App. B.2 text 1,678"),
  nb("box_haz_d11", box_haz_w[cell == "1->1", est], o44$box_haz_w[cell == "1->1", est], "App. B.2 text 1.925 bp"),
  nb("box_haz_d10", box_haz_w[cell == "1->0", est], o44$box_haz_w[cell == "1->0", est], "App. B.2 text -0.045 bp")
))
save_numbers(EX, nums)
toc("T05 done")
