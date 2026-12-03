# ==============================================================================
# verify_paper_numbers.R
# Automated exact-match audit: verifies that every key estimate in out/*.csv
# matches the printed numbers in paper/Inattentive_Asset_Demand_Systems.tex.
# Exits with non-zero status if any single number mismatches.
# ==============================================================================

source("code/00_config.R")
suppressPackageStartupMessages(library(data.table))

tex_path <- file.path(PAPER_DIR, "Inattentive_Asset_Demand_Systems.tex")
stopifnot(file.exists(tex_path))
tex <- paste(readLines(tex_path, warn = FALSE), collapse = "\n")

n_checks <- 0L
n_fail   <- 0L

check_in_tex <- function(label, val, digits = 3, abs_val = FALSE, fmt = NULL) {
  n_checks <<- n_checks + 1L
  v <- if (abs_val) abs(val) else val
  s <- if (!is.null(fmt)) sprintf(fmt, v) else sprintf(paste0("%.", digits, "f"), v)
  # Match either plain numeric string or LaTeX minus sign / comma-formatted integer
  found <- grepl(s, tex, fixed = TRUE) ||
           grepl(sub("^-", "$-", s), tex, fixed = TRUE) ||
           grepl(paste0("$", s, "$"), tex, fixed = TRUE)
  if (!found) {
    n_fail <<- n_fail + 1L
    cat(sprintf("  [FAIL] %-48s expected '%s' in manuscript\n", label, s))
  }
}

cat("======================================================================\n")
cat("Automated Exact-Match Audit: out/*.csv vs Inattentive_Asset_Demand_Systems.tex\n")
cat("======================================================================\n")

# ---- 1. Table 3: Multi-group cross-price symmetry (G = 5, 10, 4) ------------
cat("Checking Table 3 (out/m4_symmetry_G4_G5_G10.csv)...\n")
sym <- fread(p_out("m4_symmetry_G4_G5_G10.csv"))
for (i in seq_len(nrow(sym))) {
  r <- sym[i]
  tag <- paste(r$spec, r$margin, sep = ":")
  check_in_tex(paste0(tag, " chi2"), r$chi2, digits = 2)
  check_in_tex(paste0(tag, " p_wald"), r$p_wald, digits = 3)
  if (r$margin != "Int_dW_cont") {
    check_in_tex(paste0(tag, " mean_diff"), r$mean_diff, digits = 3)
    check_in_tex(paste0(tag, " t_mean"), r$t_mean, digits = 2)
  }
}

# ---- 2. Table 4 & Section 4.3: Refill decomposition & non-S&P 500 -----------
cat("Checking Table 4 decomposition (out/m2minor_table3_decomp.csv)...\n")
t3d <- fread(p_out("m2minor_table3_decomp.csv"))
all_d <- t3d[sample == "All_deals"]
nsp_d <- t3d[sample == "Non_SP500_targets"]
check_in_tex("All deals refill", all_d$refill, 3)
check_in_tex("All deals gross entries", all_d$n_ent, 3)
check_in_tex("All deals avoided exits", all_d$n_oth_ex, 3)
check_in_tex("Non-SP500 refill", nsp_d$refill, 3)

# ---- 3. Table 5 & Section 4.4: Style-distance 2x2 & count-level IIA ---------
cat("Checking Table 5 (out/section44_euc_2x2.csv & m1_count_level_table4.csv)...\n")
euc <- fread(p_out("section44_euc_2x2.csv"))
if ("b_bp" %in% names(euc)) {
  for (i in seq_len(min(4L, nrow(euc)))) {
    check_in_tex(paste0("Table 5 row ", i, " bp"), euc$b_bp[i], 3)
  }
}
cnt4 <- fread(p_out("m1_count_level_table4.csv"))
d_row <- cnt4[outcome == "diff_core_minus_periph"]
iia_diff <- d_row$after_core_del - d_row$after_periph_del
check_in_tex("Table 5 count IIA diff", iia_diff, 3)

# ---- 4. Table 6 & Section 5.1: 13F Prop 4, Manager IV-PPML, Selection -------
cat("Checking Table 6 (section52_13f_prop4, m6_manager_level, m8_selection)...\n")
p4_13f <- fread(p_out("section52_13f_prop4.csv"))
if (all(c("b0_1s", "b0_2s") %in% names(p4_13f))) {
  for (i in seq_len(nrow(p4_13f))) {
    check_in_tex(paste0("13F ", p4_13f$type_name[i], " 1S b0"), p4_13f$b0_1s[i], 3)
    check_in_tex(paste0("13F ", p4_13f$type_name[i], " 2S b0"), p4_13f$b0_2s[i], 3)
  }
}
sel <- fread(p_out("m8_stage2_selection_and_iv.csv"))
check_in_tex("S2 IV-PPML Base b0", sel[spec == "S2_IV_PPML_Base", b0], 4)
check_in_tex("S2 2SLS PolyCF b0", sel[spec == "S2_2SLS_PolyCF", b0], 3)
check_in_tex("S2 IV-PPML PolyCF b0", sel[spec == "S2_IV_PPML_PolyCF", b0], 3)

# ---- 5. Table 7 & Table 8: M4 vs M1-Rich c SEs & 13F Vuong ------------------
cat("Checking Tables 7-8 (m3_table6_c_ses.csv & m3_table7_13f_m1rich_vuong.csv)...\n")
cses <- fread(p_out("m3_table6_c_ses.csv"))
check_in_tex("M1-Rich c_hat", cses[model == "M1-Rich", c_hat], 3)
check_in_tex("M1-Rich se_c", cses[model == "M1-Rich", se_c], 3)
check_in_tex("M4 c_hat", cses[model == "M4", c_hat], 3)
check_in_tex("M4 se_c", cses[model == "M4", se_c], 3)

v13f <- fread(p_out("m3_table7_13f_m1rich_vuong.csv"))
for (i in seq_len(nrow(v13f))) {
  check_in_tex(paste0("13F ", v13f$type_name[i], " t vs M1-Rich"), v13f$t_vs_m1r[i], 2)
}

# ---- 6. Table 9 & Table 10: Active S&P 500 & Multiplier sensitivity ---------
cat("Checking Tables 9-10 (m9_active_only_sp500, m7_psi_sens, m8_b0_sens)...\n")
sp <- fread(p_out("m9_active_only_sp500_entry.csv"))[sample == "All_2005_2017"]
check_in_tex("Active 13F SP500 dlogit", sp$act13f_dlogit, 3)
check_in_tex("Active MF SP500 dlogit", sp$actmf_dlogit, 3)

psi_s <- fread(p_out("m7_table9_psi_sensitivity.csv"))
for (i in seq_len(nrow(psi_s))) {
  check_in_tex(paste0("M7 pass=", psi_s$causal_frac_psi[i], " M_sr"), psi_s$M_sr[i], 2)
  check_in_tex(paste0("M7 pass=", psi_s$causal_frac_psi[i], " M_lr"), psi_s$M_lr[i], 2)
}

b0_s <- fread(p_out("m8_table9_b0_sensitivity.csv"))
for (i in seq_len(nrow(b0_s))) {
  check_in_tex(paste0("M8 shift=", b0_s$b0_shift[i], " M_sr"), b0_s$M_sr[i], 2)
  check_in_tex(paste0("M8 shift=", b0_s$b0_shift[i], " M_lr"), b0_s$M_lr[i], 2)
}

# ---- 7. Appendix B: Realistic selection-bias Monte Carlo grid ---------------
cat("Checking Appendix B (m8_mc_selection_bias_grid.csv)...\n")
mcg <- fread(p_out("m8_mc_selection_bias_grid.csv"))
for (i in seq_len(nrow(mcg))) {
  check_in_tex(paste0("MC rho=", mcg$rho_sel[i], " bias_2sls"), mcg$bias_2sls[i], 3)
  check_in_tex(paste0("MC rho=", mcg$rho_sel[i], " bias_ppml"), mcg$bias_ppml[i], 3)
}

cat("======================================================================\n")
cat(sprintf("Audit complete: %d checks run, %d failures.\n", n_checks, n_fail))
cat("======================================================================\n")
if (n_fail > 0L) stop("Verification failed with ", n_fail, " mismatched number(s).")
