# ==============================================================================
# Attentive Asset Demand - exhibit S72 (model-implied pair asymmetry; power check)
# File: code/analysis/S72_model_pair_asym.R
# Purpose: the cross-price effects that the fitted exact-cutoff models (S47) imply
#   for the S71 pair designs, to judge whether the S71 tests can detect them.
#   With the capacity-clearing cutoff gamma_ft, a price change of stock k moves
#   other stocks only through the cutoff:
#     dgamma/dp_k = -(dP_k/dp_k) / S_ft,   S_ft = sum_i dP_i/dgamma,
#     dP_j/dp_k   = -(dP_j/dgamma) (dP_k/dp_k) / S_ft.
#   With q = plogis(gamma + u), a = attention (phi or mu), G = a q (1 - q):
#     dP/dgamma = G;
#     unheld:  dP/dp = G c b0 + q a (1 - a) psi_lm      (price raises screening)
#     held:    dP/dp = G c b0 + (q - 1) a (1 - a) tau_dl b0   (price changes waking)
#   b0 = Stage-2 slope of delta on log ME (b_s2 fit_lme); p = log ME.
#   Under M1 (a = 1) both cross effects equal -G_j G_k c b0 / S: symmetric.
#   Designs (as in S71): HU = held k (q-1) and unheld j, same FF12 industry;
#   b_JK = dP_j/dp_k (entry on the held price), b_KJ = dP_k/dp_j.
#   HH placebo = two held stocks of the same industry, k the larger (lagged ME).
#   Averages over all ordered pairs within fund x quarter x industry cells,
#   weighted by the number of held positions (the S71 pairing weight).
# Inputs: p_res("S47_exact_cutoff_mf.rds") (f_m4, f_m1, b_s2, bf_tr), IN$mf_test
#   (2017-2023, unsubsampled), IN$stock_q (sic2), IN$q_map; S71 results for the SEs.
# Outputs: p_res("S72_model_pair_asym.rds"), out/exhibits/S72_model_pair_asym.csv.
# Status: proposal-stage; not in the paper.
# ==============================================================================
source(paste0(Sys.getenv("AAD_PROJ"), "/code/analysis/_common.R"))
source(file.path(AAD_PROJ, "code", "analysis", "_exact_cutoff_lib.R"))
EX <- "S72_model_pair_asym"
tic()
s47 <- readRDS(p_res("S47_exact_cutoff_mf.rds"))$mf
b_s2 <- s47$b_s2; bf_tr <- s47$bf_tr; b0 <- b_s2[["fit_lme"]]
te <- ec_prep_mf(rd(IN$mf_test, EC_RAW_COLS), b_s2, bf_tr, is_test = TRUE, filter = "nh")
qm <- rd(IN$q_map, c("qtr", "q_idx")); qm[, `:=`(qtr = as.IDate(qtr), q_idx = as.integer(q_idx))]
sic <- rd(IN$stock_q, c("k", "qtr", "sic2")); sic[, `:=`(k = as.numeric(k), qtr = as.IDate(qtr))]
sic <- unique(sic, by = c("k", "qtr"))[qm, on = "qtr", nomatch = NULL]
map_ff12 <- function(s2) {
  s2 <- as.integer(s2)
  fcase(s2 %in% c(1:9, 20:23, 27, 31), 1L, s2 %in% c(25, 30, 36, 37, 39), 2L,
        s2 %in% c(24, 26, 32:35), 3L, s2 %in% c(12:13, 29), 4L, s2 %in% c(28), 5L,
        s2 %in% c(73), 6L, s2 %in% c(48), 7L, s2 %in% c(49), 8L, s2 %in% c(50:59), 9L,
        s2 %in% c(38, 80), 10L, s2 %in% c(60:67), 11L, default = 12L)
}
sic[, ind := map_ff12(sic2)]
te[, `:=`(k_ = as.numeric(k), q_ = as.integer(q_idx))]
te[sic, ind := i.ind, on = .(k_ = k, q_ = q_idx)]
te[, c("k_", "q_") := NULL]
cat(sprintf("industry matched for %.2f%% of rows\n", 100 * te[, mean(!is.na(ind))]))
P <- ec_pack(te, grad = FALSE)
toc("holdout panel")

implied <- function(mode, par) {
  m <- ec_model(mode, par, P)
  sv <- ec_solve(P$start, P$w, P$isR, m$u, m$a, P$sl0, EC_SOLVE_TOL, 200L)
  q <- plogis(sv$g[P$fq] + m$u); a <- m$a
  G <- a * q * (1 - q)
  cc <- par[1]
  Dp <- G * cc * b0
  if (mode == "m4") {
    iE <- P$iE; iR <- P$iR
    Dp[iE] <- Dp[iE] + q[iE] * a[iE] * (1 - a[iE]) * par[6]
    Dp[iR] <- Dp[iR] + (q[iR] - 1) * a[iR] * (1 - a[iR]) * par[8] * b0
  }
  S <- gsum(P$w * G, P$fq, P$n_fq)
  d <- data.table(fq = P$fq, isR = P$isR, ind = te$ind, lme = te$lme, G = G, Dp = Dp, S = S[P$fq],
                  own = Dp, mu_or_phi = a, q = q)
  d <- d[!is.na(ind)]
  # HU: cell sums
  cell <- d[, .(nH = sum(isR == 1L), nU = sum(isR == 0L),
                mG_H = mean(G[isR == 1L]), mD_H = mean(Dp[isR == 1L]),
                mG_U = mean(G[isR == 0L]), mD_U = mean(Dp[isR == 0L]), S = S[1]), by = .(fq, ind)]
  hu <- cell[nH > 0 & nU > 0]
  hu[, `:=`(bJK = -mG_U * mD_H / S, bKJ = -mG_H * mD_U / S)]
  # HH placebo: ordered pairs (larger, smaller) among held stocks in the cell
  h <- d[isR == 1L][order(fq, ind, lme)]
  h[, `:=`(cG = cumsum(G) - G, cD = cumsum(Dp) - Dp, n_small = seq_len(.N) - 1L), by = .(fq, ind)]
  # k = larger stock (current row), j = each smaller stock: sum_j G_j * D_k and sum_j G_k * D_j
  hh <- h[n_small > 0, .(n_pairs = sum(n_small), sJK = sum(cG * Dp / S), sKJ = sum(G * cD / S), nH = .N + 1L),
          by = .(fq, ind)]
  out <- data.table(
    mode = mode,
    hu_bJK = hu[, weighted.mean(bJK, nH)], hu_bKJ = hu[, weighted.mean(bKJ, nH)],
    hh_bJK = -hh[, sum(sJK) / sum(n_pairs)], hh_bKJ = -hh[, sum(sKJ) / sum(n_pairs)],
    hu_cells = nrow(hu), hh_pairs = hh[, sum(n_pairs)],
    mean_own_H = d[isR == 1L, mean(Dp)], mean_own_U = d[isR == 0L, mean(Dp)],
    mean_S = cell[, mean(S)])
  out[, `:=`(hu_diff = hu_bJK - hu_bKJ, hh_diff = hh_bJK - hh_bKJ)]
  out
}
res <- rbind(implied("m1", unname(s47$f_m1$par)), implied("m4", unname(s47$f_m4$par)))
print(t(res))
s71 <- if (file.exists(p_res("S71_sym_held_unheld.rds"))) readRDS(p_res("S71_sym_held_unheld.rds"))$res else NULL
if (!is.null(s71)) {
  se_d <- s71$se_diff[1]
  res[, `:=`(s71_se_diff_fund = se_d, mde_80 = 2.8 * se_d, ratio_to_mde = hu_diff / (2.8 * se_d))]
  print(res[, .(mode, hu_diff, s71_se_diff_fund, mde_80, ratio_to_mde)])
}
saveRDS(list(res = res, b0 = b0, design = "exact-cutoff S47 parameters, holdout 2017-2023 rows, all ordered pairs within fund x quarter x FF12 cells"),
        p_res(sprintf("%s.rds", EX)))
fwrite(res, p_exh(sprintf("%s.csv", EX)))
toc("S72 done")
