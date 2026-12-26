# ==============================================================================
# Attentive Asset Demand - exhibit T17 (Appendix Table B.6, tab:app_dhj)
# File: code/analysis/T17_dhj_pairwise.R
# Purpose: Dube, Hortacsu, and Joo (2021, Marketing Science) matched-propensity
#   pairwise-differencing Stage-2 selection robustness check on the exact
#   T06_prop4 Panel B active mutual-fund sample (BASE_Q = c(36L, 56L, 76L)).
# Outputs: out/exhibits/T17_dhj_pairwise.csv, AAD_WORK/results/T17_dhj_pairwise.rds
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "analysis", "_common.R"))
EX <- "T17_dhj_pairwise"
set.seed(SEED_AAD)
tic()

BASE_Q <- c(36L, 56L, 76L)
X_RHS  <- "lbe + op + inv + dbe + beta"

u <- rd_sql(sprintf("
  SELECT u.f, u.q_idx, u.k, u.lipper, u.D, u.D_l1, u.lme, u.lbe, u.op, u.inv, u.dbe, u.beta, u.iv_lme_ky,
         coalesce(s.w_tot, 0.0) / greatest(u.w0, 1e-4) AS rel_w
  FROM read_parquet('%s/*/*.parquet', hive_partitioning = true) u
  LEFT JOIN read_parquet('%s') s ON s.f = u.f AND s.q_idx = u.q_idx AND s.k = u.k
  WHERE u.q_idx IN (%s)
    AND u.lme IS NOT NULL AND u.lbe IS NOT NULL AND u.op IS NOT NULL AND u.inv IS NOT NULL
    AND u.dbe IS NOT NULL AND u.beta IS NOT NULL AND u.iv_lme_ky IS NOT NULL",
  IN$mf_s1_full, IN$mf_stage2, paste(BASE_Q, collapse = ",")))
u[, `:=`(f = as.integer(f), q_idx = as.integer(q_idx), k = as.integer(k))]
u[, fq_id := .GRP, by = .(f, q_idx)]

ib <- rd(IN$ibes_q, c("k", "q_idx", "numest"))[!is.na(q_idx)]
ib[, `:=`(k = as.integer(k), q_idx = as.integer(q_idx))]
u <- merge(u, ib, by = c("k", "q_idx"), all.x = TRUE)
u[is.na(numest), numest := 0.0]
u[, log1p_cov := log1p(numest)]
rm(ib)

fs <- feols(as.formula(paste("lme ~ iv_lme_ky +", X_RHS, "| q_idx")), data = u, notes = FALSE)
u[, cf_v := NA_real_]
u[obs(fs), cf_v := resid(fs)]

held <- u[D == 1L & rel_w > 0]
m_base <- feols(as.formula(paste("log(rel_w) ~", X_RHS, "| fq_id | lme ~ iv_lme_ky")),
                data = held, cluster = ~f, notes = FALSE)
m_cf   <- feols(as.formula(paste("log(rel_w) ~ lme +", X_RHS, "+ cf_v | fq_id")),
                data = held, cluster = ~f, notes = FALSE)

s1_rf <- feglm(as.formula(paste("D ~ iv_lme_ky +", X_RHS, "| fq_id")),
               data = u, family = binomial("logit"), notes = FALSE, warn = FALSE, glm.iter = 200L)
u[, p_rf := NA_real_]
u[obs(s1_rf), p_rf := fitted(s1_rf)]

s1_rich <- feglm(as.formula(paste("D ~ iv_lme_ky +", X_RHS, "+ D_l1 + log1p_cov | fq_id")),
                 data = u, family = binomial("logit"), notes = FALSE, warn = FALSE, glm.iter = 200L)
u[, p_rich := NA_real_]
u[obs(s1_rich), p_rich := fitted(s1_rich)]

h <- u[D == 1L & rel_w > 0 & !is.na(p_rf) & !is.na(p_rich),
       .(f, q_idx, fq_id, k, D_l1, lw = log(rel_w), lme, iv_lme_ky, lbe, op, inv, dbe, beta, p_rf, p_rich)]
rm(u); gc()

run_dhj_pairs <- function(dt, p_col, calipers, label_prefix) {
  d <- copy(dt)
  setorderv(d, c("fq_id", p_col))
  d[, idx := seq_len(.N), by = fq_id]
  d[, `:=`(
    dp     = get(p_col) - shift(get(p_col)),
    dlw    = lw - shift(lw),
    dlme   = lme - shift(lme),
    div    = iv_lme_ky - shift(iv_lme_ky),
    dlbe   = lbe - shift(lbe),
    dop    = op - shift(op),
    dinv   = inv - shift(inv),
    ddbe   = dbe - shift(dbe),
    dbeta  = beta - shift(beta),
    is_even = (idx %% 2L == 0L)
  ), by = fq_id]
  pairs <- d[!is.na(dp)]

  out <- list()
  for (cal in calipers) {
    sub <- if (is.infinite(cal)) pairs else pairs[abs(dp) <= cal]
    fit_all <- feols(dlw ~ dlbe + dop + dinv + ddbe + dbeta | 0 | dlme ~ div,
                     data = sub, cluster = ~f, notes = FALSE)
    sub_no <- sub[is_even == TRUE]
    fit_no <- feols(dlw ~ dlbe + dop + dinv + ddbe + dbeta | 0 | dlme ~ div,
                    data = sub_no, cluster = ~f, notes = FALSE)
    fs_f <- tryCatch(fitstat(fit_all, "ivf")[[1]]$stat, error = function(e) NA_real_)
    out[[length(out) + 1L]] <- data.table(
      spec         = sprintf("%s |dp|<=%s", label_prefix, ifelse(is.infinite(cal), "Inf", format(cal))),
      b0_all_adj   = unname(coef(fit_all)["fit_dlme"]),
      se_all_adj   = unname(se(fit_all)["fit_dlme"]),
      n_pairs      = nobs(fit_all),
      fs_F         = fs_f,
      med_abs_dp   = median(abs(sub$dp)),
      b0_nonovlp   = unname(coef(fit_no)["fit_dlme"]),
      se_nonovlp   = unname(se(fit_no)["fit_dlme"]),
      n_nonovlp    = nobs(fit_no)
    )
  }
  rbindlist(out)
}

calipers <- c(Inf, 0.02, 0.01, 0.005, 0.002)
res_rf   <- run_dhj_pairs(h, "p_rf",   calipers, "RF propensity (all held)")
res_rich <- run_dhj_pairs(h, "p_rich", calipers, "Rich propensity (all held)")

h_ent <- h[D_l1 == 0L]
m_ent_base <- feols(as.formula(paste("lw ~", X_RHS, "| fq_id | lme ~ iv_lme_ky")),
                    data = h_ent, cluster = ~f, notes = FALSE)
res_ent_rf <- run_dhj_pairs(h_ent, "p_rf", c(Inf, 0.01, 0.005), "RF propensity (new entries)")

h[, `:=`(p_rf2 = p_rf^2, p_rf3 = p_rf^3, p_rich2 = p_rich^2, p_rich3 = p_rich^3)]
m_poly_rf <- feols(as.formula(paste("lw ~", X_RHS, "+ p_rf + p_rf2 + p_rf3 | fq_id | lme ~ iv_lme_ky")),
                   data = h, cluster = ~f, notes = FALSE)
m_poly_rich <- feols(as.formula(paste("lw ~", X_RHS, "+ p_rich + p_rich2 + p_rich3 | fq_id | lme ~ iv_lme_ky")),
                     data = h, cluster = ~f, notes = FALSE)

bench <- data.table(
  spec = c("Baseline Stage-2 2SLS (all held)",
           "Baseline Stage-2 CF (T06 Panel B)",
           "Series CF: cubic p_rf (all held)",
           "Series CF: cubic p_rich (all held)",
           "Baseline Stage-2 2SLS (new entries only)"),
  b0_all_adj = c(coef(m_base)["fit_lme"], coef(m_cf)["lme"],
                 coef(m_poly_rf)["fit_lme"], coef(m_poly_rich)["fit_lme"],
                 coef(m_ent_base)["fit_lme"]),
  se_all_adj = c(se(m_base)["fit_lme"], se(m_cf)["lme"],
                 se(m_poly_rf)["fit_lme"], se(m_poly_rich)["fit_lme"],
                 se(m_ent_base)["fit_lme"]),
  n_pairs    = c(nobs(m_base), nobs(m_cf), nobs(m_poly_rf), nobs(m_poly_rich), nobs(m_ent_base)),
  fs_F       = NA_real_, med_abs_dp = NA_real_, b0_nonovlp = NA_real_, se_nonovlp = NA_real_, n_nonovlp = NA_integer_
)

tab <- rbindlist(list(bench, res_rf, res_rich, res_ent_rf), use.names = TRUE)
save_exhibit(EX, tab, list(dhj_tab = tab))
toc("T17_dhj_pairwise done")
