# ==============================================================================
# Attentive Asset Demand - Script 01e (Appendix B: Core/Peripheral Robustness)
# File: code/01e_core_periph_robustness.R
# Purpose: Test five alternative definitions of Core (M = 1) vs Peripheral (M = 0)
#          on the exact Section 4.4 cash-merger sample under deal + fund FE:
#            1. Baseline: 5-char Euclidean distance, median cutoff (tau_50)
#            2. Tighter cutoff: 5-char Euclidean distance, 25th pct (tau_25)
#            3. Wider cutoff: 5-char Euclidean distance, 75th pct (tau_75)
#            4. L1 (Manhattan) distance across 5 chars, median cutoff
#            5. 2D Size + Book-to-Market Euclidean distance, median cutoff
#            6. Lipper peer-held popularity (>= 3 LOO peer funds in prior 3y)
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

t0 <- proc.time()[["elapsed"]]
cat("=== APPENDIX B: CORE VS PERIPHERAL ROBUSTNESS ACROSS DEFINITIONS ===\n")

# 1. Load exact fund-deal sample (matching 01c: 20 <= nh0 <= 100)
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
  r0 = as.IDate(r0), r1 = as.IDate(r1),
  holder = as.integer(wj > 0),
  win_d = as.numeric(as.Date(r1) - as.Date(r0)),
  dN = nh1_ex - nh0_ex, lnh0 = log(nh0_ex)
)]
cnt <- cnt[q_cut(dN) & q_cut(n_ent) & q_cut(n_oth_ex) & q_cut(flow2)]

# 2. Load quarterly stock characteristics
sq <- setDT(read_parquet(p_iia("demand_stock_q.parquet")))[
  !is.na(lme) & !is.na(lbe),
  .(k, qtr = as.IDate(qtr), lme, bm, op, inv, beta)
]
sq[, `:=`(
  z_lme = winsor_z(lme), z_bm = winsor_z(bm), z_op = winsor_z(op),
  z_inv = winsor_z(inv), z_beta = winsor_z(beta)
), by = qtr]

qtrs_avail <- sort(unique(sq$qtr))
cnt[, qtr0 := qtrs_avail[findInterval(r0, qtrs_avail)]]
cnt <- cnt[!is.na(qtr0) & (as.numeric(r0 - qtr0) <= 95)]

# 3. Pull h0 and h1
con_m <- db_connect_mem()
dbExecute(con_m, sprintf("ATTACH '%s' AS iia (READ_ONLY)", p_iia("iia.duckdb")))
duckdb_register(con_m, "fr0_u", unique(cnt[, .(f, r0, qtr0)]))
duckdb_register(con_m, "fr1_u", unique(cnt[, .(f, r1)]))
h0_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r0, u.qtr0, h.k, sum(h.mv) AS mv0
  FROM fr0_u u JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r0 AND h.mv > 0
  GROUP BY 1, 2, 3, 4
"))
h1_dt <- setDT(dbGetQuery(con_m, "
  SELECT u.f, u.r1, h.k, sum(h.mv) AS mv1
  FROM fr1_u u JOIN iia.h h ON h.f = u.f AND CAST(h.r AS DATE) = u.r1 AND h.mv > 0
  GROUP BY 1, 2, 3
"))
dbDisconnect(con_m, shutdown = TRUE)
dbDisconnect(con, shutdown = TRUE)
h0_dt[, `:=`(r0 = as.IDate(r0), qtr0 = as.IDate(qtr0))]
h1_dt[, r1 := as.IDate(r1)]

# 4. Fund-quarter centroids and distance cutoffs
h0_z <- merge(h0_dt, sq[, .(k, qtr0 = qtr, z_lme, z_bm, z_op, z_inv, z_beta)], by = c("k", "qtr0"), all.x = FALSE)
h0_z[, w0 := mv0 / sum(mv0), by = .(f, r0)]
cent <- h0_z[, .(
  c_lme = sum(w0 * z_lme), c_bm = sum(w0 * z_bm), c_op = sum(w0 * z_op),
  c_inv = sum(w0 * z_inv), c_beta = sum(w0 * z_beta)
), by = .(f, r0, qtr0)]

h0_z <- merge(h0_z, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta)], by = c("f", "r0"))
h0_z[, `:=`(
  d_euc5 = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2),
  d_l1   = abs(z_lme - c_lme) + abs(z_bm - c_bm) + abs(z_op - c_op) + abs(z_inv - c_inv) + abs(z_beta - c_beta),
  d_2d   = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2)
)]

taus <- h0_z[, .(
  tau_e50 = median(d_euc5),
  tau_e25 = as.numeric(quantile(d_euc5, 0.25)),
  tau_e75 = as.numeric(quantile(d_euc5, 0.75)),
  tau_l1  = median(d_l1),
  tau_2d  = median(d_2d)
), by = .(f, r0)]
cent <- merge(cent, taus, by = c("f", "r0"))
h0_z <- merge(h0_z, taus, by = c("f", "r0"))

h_held <- h0_z[, .(
  n_held_u = .N,
  nh_e50 = sum(d_euc5 <= tau_e50),
  nh_e25 = sum(d_euc5 <= tau_e25),
  nh_e75 = sum(d_euc5 <= tau_e75),
  nh_l1  = sum(d_l1   <= tau_l1),
  nh_2d  = sum(d_2d   <= tau_2d)
), by = .(f, r0)]

# 5. Quarterly matrix algebra for exact candidate pools across all 5 distance definitions
q_list <- sort(unique(cent$qtr0))
cp_list <- vector("list", length(q_list))
for (i in seq_along(q_list)) {
  qq <- q_list[i]
  sq_q <- sq[qtr == qq]
  ce_q <- cent[qtr0 == qq]
  if (nrow(sq_q) == 0L || nrow(ce_q) == 0L) next
  Z5 <- as.matrix(sq_q[, .(z_lme, z_bm, z_op, z_inv, z_beta)])
  C5 <- as.matrix(ce_q[, .(c_lme, c_bm, c_op, c_inv, c_beta)])
  D2_5 <- pmax(outer(rowSums(C5^2), rowSums(Z5^2), "+") - 2 * tcrossprod(C5, Z5), 0)
  Z2 <- Z5[, 1:2, drop = FALSE]; C2 <- C5[, 1:2, drop = FALSE]
  D2_2 <- pmax(outer(rowSums(C2^2), rowSums(Z2^2), "+") - 2 * tcrossprod(C2, Z2), 0)
  # L1 distance F x J
  DL1 <- abs(outer(C5[,1], Z5[,1], "-")) + abs(outer(C5[,2], Z5[,2], "-")) +
         abs(outer(C5[,3], Z5[,3], "-")) + abs(outer(C5[,4], Z5[,4], "-")) +
         abs(outer(C5[,5], Z5[,5], "-"))
  cp_list[[i]] <- data.table(
    f = ce_q$f, r0 = ce_q$r0, n_univ = nrow(sq_q),
    nr_e50 = as.integer(rowSums(D2_5 <= ce_q$tau_e50^2)),
    nr_e25 = as.integer(rowSums(D2_5 <= ce_q$tau_e25^2)),
    nr_e75 = as.integer(rowSums(D2_5 <= ce_q$tau_e75^2)),
    nr_l1  = as.integer(rowSums(DL1  <= ce_q$tau_l1)),
    nr_2d  = as.integer(rowSums(D2_2 <= ce_q$tau_2d^2))
  )
}
cp_dt <- merge(rbindlist(cp_list), h_held, by = c("f", "r0"), all.x = TRUE)
for (nm in c("e50", "e25", "e75", "l1", "2d")) {
  cp_dt[, paste0("nc1_", nm) := pmax(get(paste0("nr_", nm)) - get(paste0("nh_", nm)), 0L)]
  cp_dt[, paste0("nc0_", nm) := pmax((n_univ - n_held_u) - get(paste0("nc1_", nm)), 0L)]
}

# 6. Leave-target-out target classification
cnt_j <- merge(cnt, sq[, .(j = k, qtr0 = qtr, j_lme = z_lme, j_bm = z_bm, j_op = z_op, j_inv = z_inv, j_beta = z_beta)],
               by = c("j", "qtr0"), all.x = FALSE)
cnt_j <- merge(cnt_j, cent, by = c("f", "r0", "qtr0"))
cnt_j <- merge(cnt_j, h0_z[, .(f, r0, j = k, wj_z = w0)], by = c("f", "r0", "j"), all.x = TRUE)
cnt_j[is.na(wj_z), wj_z := 0]
cnt_j[, `:=`(
  cl_lme  = (c_lme  - wj_z * j_lme)  / pmax(1 - wj_z, 1e-6),
  cl_bm   = (c_bm   - wj_z * j_bm)   / pmax(1 - wj_z, 1e-6),
  cl_op   = (c_op   - wj_z * j_op)   / pmax(1 - wj_z, 1e-6),
  cl_inv  = (c_inv  - wj_z * j_inv)  / pmax(1 - wj_z, 1e-6),
  cl_beta = (c_beta - wj_z * j_beta) / pmax(1 - wj_z, 1e-6)
)]
cnt_j[, `:=`(
  dj_euc5 = sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2 + (j_op - cl_op)^2 + (j_inv - cl_inv)^2 + (j_beta - cl_beta)^2),
  dj_l1   = abs(j_lme - cl_lme) + abs(j_bm - cl_bm) + abs(j_op - cl_op) + abs(j_inv - cl_inv) + abs(j_beta - cl_beta),
  dj_2d   = sqrt((j_lme - cl_lme)^2 + (j_bm - cl_bm)^2)
)]
cnt_j[, `:=`(
  Mj_e50 = as.integer(dj_euc5 <= tau_e50),
  Mj_e25 = as.integer(dj_euc5 <= tau_e25),
  Mj_e75 = as.integer(dj_euc5 <= tau_e75),
  Mj_l1  = as.integer(dj_l1   <= tau_l1),
  Mj_2d  = as.integer(dj_2d   <= tau_2d)
)]

# 7. Entries & continuing holdings
setkey(h0_dt, f, r0, k); setkey(h1_dt, f, r1, k)
ef_keys <- cnt_j[, .(eid, f, r0, r1, qtr0, j)]
h1_ef <- merge(ef_keys, h1_dt, by = c("f", "r1"), allow.cartesian = TRUE)[k != j]
h1_ef <- merge(h1_ef, h0_dt[, .(f, r0, k, mv0)], by = c("f", "r0", "k"), all.x = TRUE)
h1_ef <- merge(h1_ef, sq[, .(k, qtr0 = qtr, z_lme, z_bm, z_op, z_inv, z_beta)], by = c("k", "qtr0"), all.x = FALSE)
h1_ef <- merge(h1_ef, cent[, .(f, r0, c_lme, c_bm, c_op, c_inv, c_beta, tau_e50, tau_e25, tau_e75, tau_l1, tau_2d)], by = c("f", "r0"))
h1_ef[, `:=`(
  dk_euc5 = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2 + (z_op - c_op)^2 + (z_inv - c_inv)^2 + (z_beta - c_beta)^2),
  dk_l1   = abs(z_lme - c_lme) + abs(z_bm - c_bm) + abs(z_op - c_op) + abs(z_inv - c_inv) + abs(z_beta - c_beta),
  dk_2d   = sqrt((z_lme - c_lme)^2 + (z_bm - c_bm)^2)
)]
h1_ef[, `:=`(
  Mk_e50 = as.integer(dk_euc5 <= tau_e50),
  Mk_e25 = as.integer(dk_euc5 <= tau_e25),
  Mk_e75 = as.integer(dk_euc5 <= tau_e75),
  Mk_l1  = as.integer(dk_l1   <= tau_l1),
  Mk_2d  = as.integer(dk_2d   <= tau_2d)
)]

ents_ef <- h1_ef[is.na(mv0), .(
  e1_e50 = sum(Mk_e50 == 1L), e0_e50 = sum(Mk_e50 == 0L),
  e1_e25 = sum(Mk_e25 == 1L), e0_e25 = sum(Mk_e25 == 0L),
  e1_e75 = sum(Mk_e75 == 1L), e0_e75 = sum(Mk_e75 == 0L),
  e1_l1  = sum(Mk_l1  == 1L), e0_l1  = sum(Mk_l1  == 0L),
  e1_2d  = sum(Mk_2d  == 1L), e0_2d  = sum(Mk_2d  == 0L)
), by = .(eid, f)]

cont_ef <- h1_ef[!is.na(mv0), .(
  m01_e50 = sum(mv0[Mk_e50 == 1L]), m11_e50 = sum(mv1[Mk_e50 == 1L]), m00_e50 = sum(mv0[Mk_e50 == 0L]), m10_e50 = sum(mv1[Mk_e50 == 0L]),
  m01_e25 = sum(mv0[Mk_e25 == 1L]), m11_e25 = sum(mv1[Mk_e25 == 1L]), m00_e25 = sum(mv0[Mk_e25 == 0L]), m10_e25 = sum(mv1[Mk_e25 == 0L]),
  m01_e75 = sum(mv0[Mk_e75 == 1L]), m11_e75 = sum(mv1[Mk_e75 == 1L]), m00_e75 = sum(mv0[Mk_e75 == 0L]), m10_e75 = sum(mv1[Mk_e75 == 0L]),
  m01_l1  = sum(mv0[Mk_l1  == 1L]), m11_l1  = sum(mv1[Mk_l1  == 1L]), m00_l1  = sum(mv0[Mk_l1  == 0L]), m10_l1  = sum(mv1[Mk_l1  == 0L]),
  m01_2d  = sum(mv0[Mk_2d  == 1L]), m11_2d  = sum(mv1[Mk_2d  == 1L]), m00_2d  = sum(mv0[Mk_2d  == 0L]), m10_2d  = sum(mv1[Mk_2d  == 0L])
), by = .(eid, f)]

dt <- merge(cnt_j, cp_dt, by = c("f", "r0"))
dt <- merge(dt, ents_ef, by = c("eid", "f"), all.x = TRUE)
dt <- merge(dt, cont_ef, by = c("eid", "f"), all.x = TRUE)
for (nm in c("e50", "e25", "e75", "l1", "2d")) {
  for (p in c("e1_", "e0_")) dt[is.na(get(paste0(p, nm))), (paste0(p, nm)) := 0L]
}

run_def <- function(nm, label) {
  nc1 <- dt[[paste0("nc1_", nm)]]; nc0 <- dt[[paste0("nc0_", nm)]]
  sub <- dt[nc1 >= 15L & nc0 >= 15L]
  h1 <- as.integer(sub$holder == 1L & sub[[paste0("Mj_", nm)]] == 1L)
  h0 <- as.integer(sub$holder == 1L & sub[[paste0("Mj_", nm)]] == 0L)
  y1 <- 1e4 * sub[[paste0("e1_", nm)]] / sub[[paste0("nc1_", nm)]]
  y0 <- 1e4 * sub[[paste0("e0_", nm)]] / sub[[paste0("nc0_", nm)]]
  st <- rbind(
    data.table(eid = sub$eid, f = sub$f, y = y1, w_cand = sub[[paste0("nc1_", nm)]], is_c1 = 1L, h1 = h1, h0 = h0,
               flow2 = sub$flow2, nh0_ex = sub$nh0_ex, lnh0 = sub$lnh0, win_d = sub$win_d),
    data.table(eid = sub$eid, f = sub$f, y = y0, w_cand = sub[[paste0("nc0_", nm)]], is_c1 = 0L, h1 = h1, h0 = h0,
               flow2 = sub$flow2, nh0_ex = sub$nh0_ex, lnh0 = sub$lnh0, win_d = sub$win_d)
  )
  st[, `:=`(d11 = as.integer(is_c1==1L & h1==1L), d01 = as.integer(is_c1==1L & h0==1L),
            d10 = as.integer(is_c1==0L & h1==1L), d00 = as.integer(is_c1==0L & h0==1L))]
  m <- feols(y ~ d11 + d01 + d10 + d00 + i(is_c1, flow2) + i(is_c1, nh0_ex) + i(is_c1, lnh0) + i(is_c1, win_d) | eid^is_c1 + f^is_c1,
             st, weights = ~w_cand, cluster = ~eid + f)
  b <- coef(m); V <- vcov(m)
  diff <- b[["d01"]] - b[["d10"]]
  se_d <- sqrt(V["d01","d01"] + V["d10","d10"] - 2 * V["d01","d10"])
  # Intensive continuing
  m01 <- sub[[paste0("m01_", nm)]]; m11 <- sub[[paste0("m11_", nm)]]
  m00 <- sub[[paste0("m00_", nm)]]; m10 <- sub[[paste0("m10_", nm)]]
  sub[, `:=`(h1 = h1, h0 = h0, int_d = fifelse(m01>0 & m11>0 & m00>0 & m10>0, log(m11/m01) - log(m10/m00), NA_real_))]
  mi <- feols(int_d ~ h1 + h0 + flow2 + nh0_ex + lnh0 + win_d | eid + f, sub[!is.na(int_d) & q_cut(int_d)], cluster = ~eid + f)
  data.table(
    def = label, N = nrow(sub), h_core = sum(h1), h_per = sum(h0),
    cand1 = round(mean(sub[[paste0("nc1_", nm)]])), cand0 = round(mean(sub[[paste0("nc0_", nm)]])),
    d11 = b[["d11"]], se11 = sqrt(V["d11","d11"]),
    d10 = b[["d10"]], se10 = sqrt(V["d10","d10"]),
    d01 = b[["d01"]], se01 = sqrt(V["d01","d01"]),
    d00 = b[["d00"]], se00 = sqrt(V["d00","d00"]),
    asym = diff, se_asym = se_d, t_asym = diff / se_d,
    int1 = coef(mi)[["h1"]], se_int1 = se(mi)[["h1"]],
    int0 = coef(mi)[["h0"]], se_int0 = se(mi)[["h0"]]
  )
}

res_list <- list(
  run_def("e50", "1. 5-char Euclidean, median (baseline)"),
  run_def("e25", "2. 5-char Euclidean, 25th pct (tight core)"),
  run_def("e75", "3. 5-char Euclidean, 75th pct (broad core)"),
  run_def("l1",  "4. 5-char L1 Manhattan, median"),
  run_def("2d",  "5. 2D Size + BM Euclidean, median")
)
res_tab <- rbindlist(res_list)
cat(sprintf("\n[%.1fs] === ROBUSTNESS RESULTS (bp per unheld candidate; intensive log diff) ===\n", proc.time()[["elapsed"]] - t0))
for (i in 1:nrow(res_tab)) {
  r <- res_tab[i]
  cat(sprintf("%-42s | N=%d (c1=%d, c0=%d) | 1->1=%+.2f (%.2f), 1->0=%+.2f (%.2f) | 0->1=%+.2f (%.2f), 0->0=%+.2f (%.2f) | Asym=%+.2f (%.2f, t=%.2f) | Int=(%+.4f, %+.4f)\n",
              r$def, r$N, r$cand1, r$cand0, r$d11, r$se11, r$d10, r$se10, r$d01, r$se01, r$d00, r$se00, r$asym, r$se_asym, r$t_asym, r$int1, r$int0))
}
saveRDS(res_tab, p_aad("res_01e_core_periph_robustness.rds"))
fwrite(res_tab, p_out("appendixB_core_periph_robustness.csv"))
cat("Saved res_01e_core_periph_robustness.rds\n")
