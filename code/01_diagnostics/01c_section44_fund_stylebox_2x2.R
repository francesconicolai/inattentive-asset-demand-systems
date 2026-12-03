# ==============================================================================
# Attentive Asset Demand - Script 01c (Section 4.4 Fund-Specific Style-Box 2x2)
# File: code/01c_section44_fund_stylebox_2x2.R
# Purpose: Implement Exhibit 3 (Section 4.4): fund-specific core vs peripheral
#          classification (Definition A: Euclidean style distance with leave-j-out
#          centroid; Definition B: Graves style25 box) across all holder fund-deals
#          under two-way deal + fund FE (| eid + f).
#          Tests BOTH extensive-margin directional asymmetry (D^ext_{0->1} vs
#          D^ext_{1->0}) AND intensive-margin symmetry on continuing holdings
#          (D^int invariance to M_j x M_k) on the exact same fund-deals.
# ==============================================================================

source("code/00_config.R")
suppressMessages({
  library(arrow)
  library(data.table)
  library(duckdb)
  library(DBI)
  library(fixest)
})
setFixest_nthreads(N_THREADS)

q_cut <- function(v, a = 0.01) {
  q <- quantile(v, c(a, 1 - a), na.rm = TRUE)
  !is.na(v) & v >= q[1] & v <= q[2]
}

winsor_z <- function(x) {
  q <- quantile(x, c(0.01, 0.99), na.rm = TRUE)
  xw <- pmin(pmax(x, q[1]), q[2])
  s <- sd(xw, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  z <- (xw - mean(xw, na.rm = TRUE)) / s
  z[is.na(z)] <- 0
  z
}

cat("=== SECTION 4.4: FUND-SPECIFIC STYLE-BOX 2x2 REMOVAL DIVERSION ===\n")
t0 <- proc.time()[["elapsed"]]

# 1. Load exact fund-deal sample (matching 01b: 20 <= nh0 <= 100, exact counts)
con <- db_connect_iia_ro("iia.duckdb")
cnt <- setDT(dbGetQuery(con, "
  WITH base AS (
    SELECT a.eid, a.f, CAST(a.r0 AS DATE) AS r0, CAST(a.r1 AS DATE) AS r1,
           a.eqv0, a.nh0, a.wj, e.j
    FROM fea a JOIN ev e ON e.eid = a.eid
    WHERE a.eqv0 > 0 AND a.nh0 BETWEEN 20 AND 100
  ),
  h0_u AS (
    SELECT b.eid, b.f, h0.k, max(CASE WHEN h0.k = b.j THEN 1 ELSE 0 END) AS is_j
    FROM base b JOIN h h0 ON h0.f = b.f AND CAST(h0.r AS DATE) = b.r0 AND h0.mv > 0
    GROUP BY b.eid, b.f, h0.k
  ),
  h1_u AS (
    SELECT b.eid, b.f, h1.k
    FROM base b JOIN h h1 ON h1.f = b.f AND CAST(h1.r AS DATE) = b.r1 AND h1.mv > 0
    GROUP BY b.eid, b.f, h1.k
  ),
  joined AS (
    SELECT coalesce(h0.eid, h1.eid) AS eid, coalesce(h0.f, h1.f) AS f,
           count(CASE WHEN h0.k IS NOT NULL THEN 1 END) AS nh0_ex,
           count(CASE WHEN h1.k IS NOT NULL THEN 1 END) AS nh1_ex,
           count(CASE WHEN h0.k IS NULL AND h1.k IS NOT NULL THEN 1 END) AS n_ent,
           count(CASE WHEN h0.k IS NOT NULL AND h1.k IS NULL AND h0.is_j = 0 THEN 1 END) AS n_oth_ex
    FROM h0_u h0 FULL OUTER JOIN h1_u h1 ON h0.eid = h1.eid AND h0.f = h1.f AND h0.k = h1.k
    GROUP BY 1, 2
  )
  SELECT b.eid, b.f, b.r0, b.r1, b.j, b.eqv0, b.wj, j.nh0_ex, j.nh1_ex, j.n_ent, j.n_oth_ex
  FROM base b JOIN joined j ON j.eid = b.eid AND j.f = b.f
"))

f2 <- setDT(read_parquet(p_iia("flows2.parquet")))[, .(eid, f, flow2)]
cnt <- merge(cnt, f2, by = c("eid", "f"))[!is.na(flow2)]
cnt[, `:=`(
  r0     = as.IDate(r0),
  r1     = as.IDate(r1),
  holder = as.integer(wj > 0),
  win_d  = as.numeric(as.Date(r1) - as.Date(r0)),
  dN     = nh1_ex - nh0_ex,
  lnh0   = log(nh0_ex)
)]
cnt <- cnt[q_cut(dN) & q_cut(n_ent) & q_cut(n_oth_ex) & q_cut(flow2)]
cat(sprintf("[%.1fs] Base fund-deal sample loaded: N = %d (%d holders, %d deals, %d funds)\n",
            proc.time()[["elapsed"]] - t0, nrow(cnt), sum(cnt$holder), uniqueN(cnt$eid), uniqueN(cnt$f)))

# 2. Load quarterly stock characteristics and standardize within quarter
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(lme) & !is.na(lbe),
  .(k, qtr = as.IDate(qtr), lme, bm, op, inv, beta, style25, sic2)
]
sq[, `:=`(
  z_lme  = winsor_z(lme),
  z_bm   = winsor_z(bm),
  z_op   = winsor_z(op),
  z_inv  = winsor_z(inv),
  z_beta = winsor_z(beta)
), by = qtr]

# Map each fund-deal's r0 to the nearest quarter-end <= r0 (exact match for quarter-end reporters)
qtrs_avail <- sort(unique(sq$qtr))
cnt[, qtr0 := qtrs_avail[findInterval(r0, qtrs_avail)]]
cnt <- cnt[!is.na(qtr0) & (as.numeric(r0 - qtr0) <= 95)]
cat(sprintf("[%.1fs] Matched to quarterly stock characteristics: N = %d (%d holders)\n",
            proc.time()[["elapsed"]] - t0, nrow(cnt), sum(cnt$holder)))

# 3. Pull holdings at r0 and r1 for all (f, r0) and (f, r1) in sample
con_m <- db_connect_mem()
dbExecute(con_m, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
duckdb_register(con_m, "fr0_u", unique(cnt[, .(f, r0, qtr0)]))
duckdb_register(con_m, "fr1_u", unique(cnt[, .(f, r1)]))

h0_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r0, u.qtr0, h.k, sum(h.mv) AS mv0
  FROM fr0_u u
  JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r0 AND h.mv > 0
  GROUP BY 1, 2, 3, 4
"))
h1_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r1, h.k, sum(h.mv) AS mv1
  FROM fr1_u u
  JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r1 AND h.mv > 0
  GROUP BY 1, 2, 3
"))
dbDisconnect(con_m, shutdown = TRUE)
dbDisconnect(con, shutdown = TRUE)

h0_dt[, `:=`(r0 = as.IDate(r0), qtr0 = as.IDate(qtr0))]
h1_dt[, r1 := as.IDate(r1)]
cat(sprintf("[%.1fs] Pulled h0 (%d rows) and h1 (%d rows)\n",
            proc.time()[["elapsed"]] - t0, nrow(h0_dt), nrow(h1_dt)))

# 4. Merge characteristics onto h0 to compute fund-quarter centroids & style cutoffs
h0_z <- merge(h0_dt, sq[, .(k, qtr0 = qtr, z_lme, z_bm, z_op, z_inv, z_beta, style25)],
              by = c("k", "qtr0"), all.x = FALSE)
h0_z[, w0 := mv0 / sum(mv0), by = .(f, r0)]

# Fund-quarter value-weighted centroid
cent <- h0_z[, .(
  c_lme  = sum(w0 * z_lme),
  c_bm   = sum(w0 * z_bm),
  c_op   = sum(w0 * z_op),
  c_inv  = sum(w0 * z_inv),
  c_beta = sum(w0 * z_beta),
  n_hz   = .N
), by = .(f, r0, qtr0)]

# Euclidean distance of each held stock to its fund's centroid -> fund-specific median cutoff tau_f
h0_z <- merge(h0_z, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta)], by = c("f", "r0"))
h0_z[, dist := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 +
                    (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
tau_dt <- h0_z[, .(tau_med = median(dist)), by = .(f, r0)]
cent <- merge(cent, tau_dt, by = c("f", "r0"))

# Graves style25 box: style25 cells held by fund f at r0 (count >= 2 so leave-one-out still has >= 1 peer)
s25_cnt <- h0_z[!is.na(style25), .(n_s25 = .N), by = .(f, r0, style25)]

# 5. Compute exact candidate pool sizes (n_cand_1, n_cand_0) per (f, r0) via fast quarterly matrix algebra
cat(sprintf("[%.1fs] Computing exact candidate pools across %d quarters...\n",
            proc.time()[["elapsed"]] - t0, uniqueN(cent$qtr0)))

q_list <- sort(unique(cent$qtr0))
cp_list <- vector("list", length(q_list))

# Pre-index held stock counts in core vs peripheral per (f, r0)
h0_z <- merge(h0_z, tau_dt, by = c("f", "r0"))
h0_z <- merge(h0_z, s25_cnt, by = c("f", "r0", "style25"), all.x = TRUE)
h0_z[is.na(n_s25), n_s25 := 0L]
h_held_counts <- h0_z[, .(
  n_held_u    = .N,
  n_held_euc1 = sum(dist <= tau_med),
  n_held_box1 = sum(n_s25 >= 1L)
), by = .(f, r0)]

# Style25 universe counts per quarter
s25_u <- sq[!is.na(style25), .(u_s25 = .N), by = .(qtr0 = qtr, style25)]
s25_cnt_q <- merge(s25_cnt, cent[, .(f, r0, qtr0)], by = c("f", "r0"))
box_tot <- merge(s25_cnt_q, s25_u, by = c("qtr0", "style25"))[, .(
  n_raw_box1 = sum(u_s25)
), by = .(f, r0)]

for (i in seq_along(q_list)) {
  qq <- q_list[i]
  sq_q <- sq[qtr == qq]
  ce_q <- cent[qtr0 == qq]
  if (nrow(sq_q) == 0L || nrow(ce_q) == 0L) next

  Z <- as.matrix(sq_q[, .(z_lme, z_bm, z_op, z_inv, z_beta)])     # J x 5
  C <- as.matrix(ce_q[, .(c_lme, c_bm, c_op, c_inv, c_beta)])     # F x 5
  z2 <- rowSums(Z^2)
  c2 <- rowSums(C^2)
  # Squared distance matrix F x J
  D2 <- outer(c2, z2, "+") - 2 * tcrossprod(C, Z)
  D2[D2 < 0] <- 0
  tau2 <- ce_q$tau_med^2
  n_raw_euc1 <- rowSums(D2 <= tau2)
  cp_list[[i]] <- data.table(
    f = ce_q$f, r0 = ce_q$r0,
    n_univ = nrow(sq_q),
    n_raw_euc1 = as.integer(n_raw_euc1)
  )
}
cp_dt <- rbindlist(cp_list)
cp_dt <- merge(cp_dt, h_held_counts, by = c("f", "r0"), all.x = TRUE)
cp_dt <- merge(cp_dt, box_tot, by = c("f", "r0"), all.x = TRUE)
cp_dt[is.na(n_raw_box1), n_raw_box1 := 0L]
cp_dt[, `:=`(
  n_cand_euc1 = pmax(n_raw_euc1 - n_held_euc1, 0L),
  n_cand_euc0 = pmax((n_univ - n_held_u) - (n_raw_euc1 - n_held_euc1), 0L),
  n_cand_box1 = pmax(n_raw_box1 - n_held_box1, 0L),
  n_cand_box0 = pmax((n_univ - n_held_u) - (n_raw_box1 - n_held_box1), 0L)
)]

# 6. Classify every target j (using leave-target-out centroid for holders!) and every entry k in h1 \ h0
# Target j characteristics at qtr0
cnt_j <- merge(cnt, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op,
                           j_inv = z_inv, j_beta = z_beta, j_s25 = style25)],
               by = c("j", "qtr0"), all.x = FALSE)
cnt_j <- merge(cnt_j, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_med)], by = c("f", "r0"))
cnt_j <- merge(cnt_j, h0_z[, .(f, r0, j = k, wj_z = w0)], by = c("f", "r0", "j"), all.x = TRUE)
cnt_j[is.na(wj_z), wj_z := 0]

# Exact leave-target-out centroid for scoring target j
cnt_j[, `:=`(
  cl_lme  = (c_lme  - wj_z * j_lme)  / pmax(1 - wj_z, 1e-6),
  cl_bm   = (c_bm   - wj_z * j_bm)   / pmax(1 - wj_z, 1e-6),
  cl_op   = (c_op   - wj_z * j_op)   / pmax(1 - wj_z, 1e-6),
  cl_inv  = (c_inv  - wj_z * j_inv)  / pmax(1 - wj_z, 1e-6),
  cl_beta = (c_beta - wj_z * j_beta) / pmax(1 - wj_z, 1e-6)
)]
cnt_j[, dist_j := sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2 + (j_op - cl_op)^2 +
                       (j_inv - cl_inv)^2 + (j_beta - cl_beta)^2)]
cnt_j[, M_j_euc := as.integer(dist_j <= tau_med)]

# Graves style25 classification for target j (leave-j-out: n_s25 - holder >= 1)
cnt_j <- merge(cnt_j, s25_cnt[, .(f, r0, j_s25 = style25, n_s25_j = n_s25)],
               by = c("f", "r0", "j_s25"), all.x = TRUE)
cnt_j[is.na(n_s25_j), n_s25_j := 0L]
cnt_j[, M_j_box := as.integer((n_s25_j - holder) >= 1L)]

# 7. Count entries in core vs peripheral AND compute intensive-margin continuing weight shifts
# Build entries table (k in h1 \ h0, k != j, k in sq at qtr0)
setkey(h0_dt, f, r0, k)
setkey(h1_dt, f, r1, k)

# Efficiently find entries and continuing positions per (eid, f)
ef_keys <- cnt_j[, .(eid, f, r0, r1, qtr0, j)]
h1_ef <- merge(ef_keys, h1_dt, by = c("f", "r1"), allow.cartesian = TRUE)
h1_ef <- h1_ef[k != j]
h1_ef <- merge(h1_ef, h0_dt[, .(f, r0, k, mv0)], by = c("f", "r0", "k"), all.x = TRUE)
h1_ef <- merge(h1_ef, sq[, .(k, qtr0 = qtr, z_lme, z_bm, z_op, z_inv, z_beta, style25)],
               by = c("k", "qtr0"), all.x = FALSE)
h1_ef <- merge(h1_ef, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_med)], by = c("f", "r0"))
h1_ef[, dist_k := sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 +
                       (z_inv - c_inv)^2 + (z_beta - c_beta)^2)]
h1_ef[, M_k_euc := as.integer(dist_k <= tau_med)]
h1_ef <- merge(h1_ef, s25_cnt[, .(f, r0, style25, n_s25_k = n_s25)],
               by = c("f", "r0", "style25"), all.x = TRUE)
h1_ef[is.na(n_s25_k), n_s25_k := 0L]
h1_ef[, M_k_box := fifelse(is.na(mv0), as.integer(n_s25_k >= 1L), as.integer(n_s25_k >= 2L))]

# Extensive entries (mv0 is NA)
ents_ef <- h1_ef[is.na(mv0), .(
  ent_euc1 = sum(M_k_euc == 1L),
  ent_euc0 = sum(M_k_euc == 0L),
  ent_box1 = sum(M_k_box == 1L),
  ent_box0 = sum(M_k_box == 0L)
), by = .(eid, f)]

# Intensive continuing holdings (mv0 > 0 and mv1 > 0):
# Compute proportional log-weight change / share shift in core vs peripheral continuing buckets
cont_ef <- h1_ef[!is.na(mv0), .(
  mv0_euc1 = sum(mv0[M_k_euc == 1L]),
  mv1_euc1 = sum(mv1[M_k_euc == 1L]),
  mv0_euc0 = sum(mv0[M_k_euc == 0L]),
  mv1_euc0 = sum(mv1[M_k_euc == 0L]),
  mv0_box1 = sum(mv0[M_k_box == 1L]),
  mv1_box1 = sum(mv1[M_k_box == 1L]),
  mv0_box0 = sum(mv0[M_k_box == 0L]),
  mv1_box0 = sum(mv1[M_k_box == 0L])
), by = .(eid, f)]

# Merge everything onto cnt_j
dt <- merge(cnt_j, cp_dt, by = c("f", "r0"))
dt <- merge(dt, ents_ef, by = c("eid", "f"), all.x = TRUE)
dt <- merge(dt, cont_ef, by = c("eid", "f"), all.x = TRUE)
for (cc in c("ent_euc1", "ent_euc0", "ent_box1", "ent_box0")) dt[is.na(get(cc)), (cc) := 0L]

# Construct hazards (bp per unheld candidate) & extensive slot counts
dt <- dt[n_cand_euc1 >= 25L & n_cand_euc0 >= 25L]
dt[, `:=`(
  haz_euc1 = 1e4 * ent_euc1 / n_cand_euc1,
  haz_euc0 = 1e4 * ent_euc0 / n_cand_euc0,
  haz_box1 = fifelse(n_cand_box1 >= 25L, 1e4 * ent_box1 / n_cand_box1, NA_real_),
  haz_box0 = fifelse(n_cand_box0 >= 25L, 1e4 * ent_box0 / n_cand_box0, NA_real_),
  # Intensive-margin relative reallocation: log(mv1_core / mv0_core) - log(mv1_periph / mv0_periph)
  # Under IIA, deleting a core vs peripheral target scales ALL continuing stocks equally -> diff = 0!
  int_diff_euc = fifelse(mv0_euc1 > 0 & mv1_euc1 > 0 & mv0_euc0 > 0 & mv1_euc0 > 0,
                         log(mv1_euc1 / mv0_euc1) - log(mv1_euc0 / mv0_euc0), NA_real_),
  int_diff_box = fifelse(mv0_box1 > 0 & mv1_box1 > 0 & mv0_box0 > 0 & mv1_box0 > 0,
                         log(mv1_box1 / mv0_box1) - log(mv1_box0 / mv0_box0), NA_real_),
  # Indicators for pooled 2-cell holder treatment
  h_euc1 = as.integer(holder == 1L & M_j_euc == 1L),
  h_euc0 = as.integer(holder == 1L & M_j_euc == 0L),
  h_box1 = as.integer(holder == 1L & M_j_box == 1L),
  h_box0 = as.integer(holder == 1L & M_j_box == 0L),
  # Weighted treatment for intensive margin (weight wj in %)
  wj_euc1 = fifelse(holder == 1L & M_j_euc == 1L, wj, 0),
  wj_euc0 = fifelse(holder == 1L & M_j_euc == 0L, wj, 0),
  wj_box1 = fifelse(holder == 1L & M_j_box == 1L, wj, 0),
  wj_box0 = fifelse(holder == 1L & M_j_box == 0L, wj, 0)
)]

cat(sprintf("\n[%.1fs] === FINAL SAMPLE DIAGNOSTICS ===\n", proc.time()[["elapsed"]] - t0))
cat(sprintf("Total fund-deals N = %d | Holders = %d (Core EUC = %d, Periph EUC = %d | Core BOX = %d, Periph BOX = %d)\n",
            nrow(dt), sum(dt$holder), sum(dt$h_euc1), sum(dt$h_euc0), sum(dt$h_box1), sum(dt$h_box0)))
cat(sprintf("Mean candidate pools (EUC): core = %.0f stocks, peripheral = %.0f stocks\n",
            mean(dt$n_cand_euc1), mean(dt$n_cand_euc0)))
cat(sprintf("Mean candidate pools (BOX): core = %.0f stocks, peripheral = %.0f stocks\n",
            mean(dt$n_cand_box1), mean(dt$n_cand_box0)))

# ==============================================================================
# 8. DEFINITION A: EUCLIDEAN STYLE DISTANCE (PRIMARY SECTION 4.4 TEST)
# ==============================================================================
cat("\n=== DEFINITION A: FUND-SPECIFIC EUCLIDEAN STYLE DISTANCE (| eid + f) ===\n")

# Exact stacked asymmetry test for H0: D_{0->1} - D_{1->0} = 0
# (1) Candidate-weighted LPM (= exact stock-level Pr(Entry_{fke} = 1) in bp, zero small-denominator noise!)
# (2) Unweighted fund-deal mean hazard (bp per unheld stock)
st_euc <- rbind(
  dt[, .(eid, f, y = haz_euc1, w_cand = n_cand_euc1, is_c1 = 1L, h_euc1, h_euc0, flow2, nh0_ex, lnh0, win_d)],
  dt[, .(eid, f, y = haz_euc0, w_cand = n_cand_euc0, is_c1 = 0L, h_euc1, h_euc0, flow2, nh0_ex, lnh0, win_d)]
)
st_euc[, `:=`(
  d11 = as.integer(is_c1 == 1L & h_euc1 == 1L),
  d01 = as.integer(is_c1 == 1L & h_euc0 == 1L),
  d10 = as.integer(is_c1 == 0L & h_euc1 == 1L),
  d00 = as.integer(is_c1 == 0L & h_euc0 == 1L)
)]
m_euc_w <- feols(y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1,
                 st_euc, weights = ~w_cand, cluster = ~eid + f)
V_ew <- vcov(m_euc_w); b_ew <- coef(m_euc_w)
diff_ew <- b_ew[["d01"]] - b_ew[["d10"]]
se_diff_ew <- sqrt(V_ew["d01","d01"] + V_ew["d10","d10"] - 2 * V_ew["d01","d10"])

m_euc_st <- feols(y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1,
                  st_euc, cluster = ~eid + f)
V_euc <- vcov(m_euc_st); b_euc <- coef(m_euc_st)
diff_euc <- b_euc[["d01"]] - b_euc[["d10"]]
se_diff_euc <- sqrt(V_euc["d01", "d01"] + V_euc["d10", "d10"] - 2 * V_euc["d01", "d10"])

cat(sprintf("1. Candidate-weighted stock-level LPM (bp per unheld stock, N = %d fund-deals):\n", nrow(dt)))
cat(sprintf("  Core Target Deleted (M_j = 1):       D_{1->1} = %+.3f bp (SE %.3f) | D_{1->0} = %+.3f bp (SE %.3f)\n",
            b_ew[["d11"]], sqrt(V_ew["d11","d11"]), b_ew[["d10"]], sqrt(V_ew["d10","d10"])))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): D_{0->1} = %+.3f bp (SE %.3f) | D_{0->0} = %+.3f bp (SE %.3f)\n",
            b_ew[["d01"]], sqrt(V_ew["d01","d01"]), b_ew[["d00"]], sqrt(V_ew["d00","d00"])))
cat(sprintf("  ASYMMETRY TEST (D_{0->1} - D_{1->0}): %+.3f bp (SE %.3f, t = %.2f)\n",
            diff_ew, se_diff_ew, diff_ew / se_diff_ew))

cat(sprintf("2. Unweighted fund-deal hazard (bp per unheld stock, N = %d):\n", nrow(dt)))
cat(sprintf("  Core Target Deleted (M_j = 1):       D_{1->1} = %+.3f bp (SE %.3f) | D_{1->0} = %+.3f bp (SE %.3f)\n",
            b_euc[["d11"]], sqrt(V_euc["d11","d11"]), b_euc[["d10"]], sqrt(V_euc["d10","d10"])))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): D_{0->1} = %+.3f bp (SE %.3f) | D_{0->0} = %+.3f bp (SE %.3f)\n",
            b_euc[["d01"]], sqrt(V_euc["d01","d01"]), b_euc[["d00"]], sqrt(V_euc["d00","d00"])))
cat(sprintf("  ASYMMETRY TEST (D_{0->1} - D_{1->0}): %+.3f bp (SE %.3f, t = %.2f)\n",
            diff_euc, se_diff_euc, diff_euc / se_diff_euc))

# Extensive slot counts (raw entries into core vs peripheral)
m_euc_c1 <- feols(ent_euc1 ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt, cluster = ~eid + f)
m_euc_c0 <- feols(ent_euc0 ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, dt, cluster = ~eid + f)
cat(sprintf("3. Extensive-margin raw entry counts (slots):\n"))
cat(sprintf("  Core Target Deleted (M_j = 1):       Core entries = %+.3f (SE %.3f) | Periph entries = %+.3f (SE %.3f)\n",
            coef(m_euc_c1)[["h_euc1"]], se(m_euc_c1)[["h_euc1"]],
            coef(m_euc_c0)[["h_euc1"]], se(m_euc_c0)[["h_euc1"]]))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): Core entries = %+.3f (SE %.3f) | Periph entries = %+.3f (SE %.3f)\n",
            coef(m_euc_c1)[["h_euc0"]], se(m_euc_c1)[["h_euc0"]],
            coef(m_euc_c0)[["h_euc0"]], se(m_euc_c0)[["h_euc0"]]))

# Intensive-margin symmetry check on continuing holdings
m_int_euc_h <- feols(int_diff_euc ~ h_euc1 + h_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f,
                     dt[!is.na(int_diff_euc) & q_cut(int_diff_euc)], cluster = ~eid + f)
m_int_euc_w <- feols(int_diff_euc ~ wj_euc1 + wj_euc0 + flow2 + nh0_ex + lnh0 + win_d | eid + f,
                     dt[!is.na(int_diff_euc) & q_cut(int_diff_euc)], cluster = ~eid + f)
cat(sprintf("4. Intensive-margin continuing holdings log(mv1_core/mv0_core) - log(mv1_periph/mv0_periph) (IIA predicts 0):\n"))
cat(sprintf("  Binary holder:  Core target = %+.4f (SE %.4f) | Periph target = %+.4f (SE %.4f)\n",
            coef(m_int_euc_h)[["h_euc1"]], se(m_int_euc_h)[["h_euc1"]],
            coef(m_int_euc_h)[["h_euc0"]], se(m_int_euc_h)[["h_euc0"]]))
cat(sprintf("  Per 100%% w_j:   Core target = %+.4f (SE %.4f) | Periph target = %+.4f (SE %.4f)\n",
            coef(m_int_euc_w)[["wj_euc1"]], se(m_int_euc_w)[["wj_euc1"]],
            coef(m_int_euc_w)[["wj_euc0"]], se(m_int_euc_w)[["wj_euc0"]]))

# ==============================================================================
# 9. DEFINITION B: GRAVES STYLE25 BOX (ROBUSTNESS CHECK)
# ==============================================================================
cat("\n=== DEFINITION B: FUND-SPECIFIC GRAVES STYLE25 BOX (| eid + f) ===\n")
dt_b <- dt[!is.na(haz_box1) & !is.na(haz_box0)]
st_box <- rbind(
  dt_b[, .(eid, f, y = haz_box1, w_cand = n_cand_box1, is_c1 = 1L, h_box1, h_box0, flow2, nh0_ex, lnh0, win_d)],
  dt_b[, .(eid, f, y = haz_box0, w_cand = n_cand_box0, is_c1 = 0L, h_box1, h_box0, flow2, nh0_ex, lnh0, win_d)]
)
st_box[, `:=`(
  d11 = as.integer(is_c1 == 1L & h_box1 == 1L),
  d01 = as.integer(is_c1 == 1L & h_box0 == 1L),
  d10 = as.integer(is_c1 == 0L & h_box1 == 1L),
  d00 = as.integer(is_c1 == 0L & h_box0 == 1L)
)]
m_box_w <- feols(y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1,
                 st_box, weights = ~w_cand, cluster = ~eid + f)
V_bw <- vcov(m_box_w); b_bw <- coef(m_box_w)
diff_bw <- b_bw[["d01"]] - b_bw[["d10"]]
se_diff_bw <- sqrt(V_bw["d01","d01"] + V_bw["d10","d10"] - 2 * V_bw["d01","d10"])

cat(sprintf("1. Candidate-weighted stock-level LPM (bp per unheld stock, N = %d fund-deals):\n", nrow(dt_b)))
cat(sprintf("  Core Target Deleted (M_j = 1):       D_{1->1} = %+.3f bp (SE %.3f) | D_{1->0} = %+.3f bp (SE %.3f)\n",
            b_bw[["d11"]], sqrt(V_bw["d11","d11"]), b_bw[["d10"]], sqrt(V_bw["d10","d10"])))
cat(sprintf("  Peripheral Target Deleted (M_j = 0): D_{0->1} = %+.3f bp (SE %.3f) | D_{0->0} = %+.3f bp (SE %.3f)\n",
            b_bw[["d01"]], sqrt(V_bw["d01","d01"]), b_bw[["d00"]], sqrt(V_bw["d00","d00"])))
cat(sprintf("  ASYMMETRY TEST (D_{0->1} - D_{1->0}): %+.3f bp (SE %.3f, t = %.2f)\n",
            diff_bw, se_diff_bw, diff_bw / se_diff_bw))

dt_bi <- dt_b[!is.na(int_diff_box) & q_cut(int_diff_box)]
if (nrow(dt_bi) > 100L) {
  m_int_box_h <- feols(int_diff_box ~ h_box1 + h_box0 + flow2 + nh0_ex + lnh0 + win_d | eid + f,
                       dt_bi, cluster = ~eid + f)
  cat(sprintf("2. Intensive-margin continuing holdings log(mv1_box1/mv0_box1) - log(mv1_box0/mv0_box0) (N = %d):\n", nrow(dt_bi)))
  cat(sprintf("  Binary holder:  Core target = %+.4f (SE %.4f) | Periph target = %+.4f (SE %.4f)\n",
              coef(m_int_box_h)[["h_box1"]], se(m_int_box_h)[["h_box1"]],
              coef(m_int_box_h)[["h_box0"]], se(m_int_box_h)[["h_box0"]]))
  box_int_tab <- coeftable(m_int_box_h)[1:2, ]
} else {
  box_int_tab <- NULL
}

# Save outputs
res_01c <- list(
  N_euc = nrow(dt),
  n_holders_euc = sum(dt$holder),
  n_h_euc1 = sum(dt$h_euc1),
  n_h_euc0 = sum(dt$h_euc0),
  mean_cand_euc1 = mean(dt$n_cand_euc1),
  mean_cand_euc0 = mean(dt$n_cand_euc0),
  euc_haz_w = data.table(
    cell = c("1->1", "1->0", "0->1", "0->0", "asym_01_minus_10"),
    est  = c(b_ew[["d11"]], b_ew[["d10"]], b_ew[["d01"]], b_ew[["d00"]], diff_ew),
    se   = c(sqrt(V_ew["d11","d11"]), sqrt(V_ew["d10","d10"]), sqrt(V_ew["d01","d01"]), sqrt(V_ew["d00","d00"]), se_diff_ew)
  ),
  euc_haz_unw = data.table(
    cell = c("1->1", "1->0", "0->1", "0->0", "asym_01_minus_10"),
    est  = c(b_euc[["d11"]], b_euc[["d10"]], b_euc[["d01"]], b_euc[["d00"]], diff_euc),
    se   = c(sqrt(V_euc["d11","d11"]), sqrt(V_euc["d10","d10"]), sqrt(V_euc["d01","d01"]), sqrt(V_euc["d00","d00"]), se_diff_euc)
  ),
  euc_cnt = data.table(
    cell = c("1->1", "1->0", "0->1", "0->0"),
    est  = c(coef(m_euc_c1)[["h_euc1"]], coef(m_euc_c0)[["h_euc1"]], coef(m_euc_c1)[["h_euc0"]], coef(m_euc_c0)[["h_euc0"]]),
    se   = c(se(m_euc_c1)[["h_euc1"]],   se(m_euc_c0)[["h_euc1"]],   se(m_euc_c1)[["h_euc0"]],   se(m_euc_c0)[["h_euc0"]])
  ),
  euc_int_h = coeftable(m_int_euc_h)[1:2, ],
  euc_int_w = coeftable(m_int_euc_w)[1:2, ],
  N_box = nrow(dt_b),
  n_h_box1 = sum(dt_b$h_box1),
  n_h_box0 = sum(dt_b$h_box0),
  mean_cand_box1 = mean(dt_b$n_cand_box1),
  mean_cand_box0 = mean(dt_b$n_cand_box0),
  box_haz_w = data.table(
    cell = c("1->1", "1->0", "0->1", "0->0", "asym_01_minus_10"),
    est  = c(b_bw[["d11"]], b_bw[["d10"]], b_bw[["d01"]], b_bw[["d00"]], diff_bw),
    se   = c(sqrt(V_bw["d11","d11"]), sqrt(V_bw["d10","d10"]), sqrt(V_bw["d01","d01"]), sqrt(V_bw["d00","d00"]), se_diff_bw)
  ),
  box_int_h = box_int_tab
)
saveRDS(res_01c, p_aad("res_section44_stylebox_2x2.rds"))
fwrite(res_01c$euc_haz_w, p_out("section44_euc_2x2.csv"))
fwrite(res_01c$box_haz_w, p_out("section44_box_2x2.csv"))
cat(sprintf("[%.1fs] Saved res_section44_stylebox_2x2.rds and CSVs. Done.\n", proc.time()[["elapsed"]] - t0))
