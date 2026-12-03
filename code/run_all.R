# ==============================================================================
# Inattentive Asset Demand Systems - Master Replication Script
# Authors: Francesco Nicolai and Simona Risteska
#
# Reproduces all theoretical verifications, model-free diagnostics, multi-group
# cross-price symmetry tests, structural Stage-2 and Stage-1 estimates,
# manager-level IV-PPML, IBES analyst-coverage and selection checks, clustered
# standard errors, Monte Carlo validation, general-equilibrium counterfactuals
# and sensitivity bounds, publication figures (Figures 1-3), exact-match
# paper-number verification, and the compiled manuscript
# (paper/Inattentive_Asset_Demand_Systems.pdf).
#
# Usage (from the repository root):
#   Rscript code/run_all.R                         # Full replication (all stages)
#   Rscript code/run_all.R --stage=theory          # Stage 0: Exact numerical theory checks (1 script)
#   Rscript code/run_all.R --stage=diagnostics     # Stage 1: Section 4 & App. B.1 (7 scripts)
#   Rscript code/run_all.R --stage=structural      # Stage 2: Section 5 & App. B.2 (15 scripts)
#   Rscript code/run_all.R --stage=counterfactuals # Stage 3: Section 6 & sensitivity (4 scripts)
#   Rscript code/run_all.R --stage=exhibits        # Stage 4: Figures 1-3 (3 scripts)
#   Rscript code/run_all.R --stage=verify          # Stage 5: Exact paper-number audit (1 script)
#   Rscript code/run_all.R --stage=paper           # Stage 6: Compile LaTeX manuscript
#   Rscript code/run_all.R --skip-existing         # Skip steps whose outputs exist
#   Rscript code/run_all.R --dry-run               # Print execution plan without running
#   Rscript code/run_all.R --from=N                # Resume from step N
# ==============================================================================

source("code/00_config.R")

# ---- Parse CLI arguments -----------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
stage_arg     <- "all"
skip_existing <- "--skip-existing" %in% args
dry_run       <- "--dry-run" %in% args
from_step     <- 1L

for (a in args) {
  if (grepl("^--stage=", a)) stage_arg <- sub("^--stage=", "", a)
  if (grepl("^--from=",  a)) from_step <- as.integer(sub("^--from=", "", a))
}
valid_stages <- c("all", "theory", "diagnostics", "structural", "counterfactuals", "exhibits", "verify", "paper")
if (!stage_arg %in% valid_stages) {
  stop("Invalid --stage value: ", stage_arg, ". Choose one of: ", paste(valid_stages, collapse = ", "))
}
run_stages <- if (stage_arg == "all") {
  c("theory", "diagnostics", "structural", "counterfactuals", "exhibits", "verify", "paper")
} else {
  stage_arg
}

# ---- Pre-flight Environment Check --------------------------------------------
cat("======================================================================\n")
cat("Inattentive Asset Demand Systems - Replication Package\n")
cat("Authors:     Francesco Nicolai and Simona Risteska\n")
cat("Target:      paper/Inattentive_Asset_Demand_Systems.tex\n")
cat("Started:    ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("R version:  ", R.version.string, "\n")
cat("AAD_PROJ:   ", AAD_PROJ, "\n")
cat("AAD_WORK:   ", AAD_WORK, "\n")
cat("IIA_WORK:   ", IIA_WORK, "\n")
cat("WRDS_DIR:   ", WRDS_DIR, "\n")
cat("Stages:     ", paste(run_stages, collapse = ", "), "\n")
cat("======================================================================\n\n")

req_pkgs <- c("arrow", "data.table", "DBI", "duckdb", "fixest", "ggplot2", "patchwork", "scales")
missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))
}

# ---- Define Exact Pipeline Steps ---------------------------------------------
step <- function(stage, script, output = NULL, label = NULL, runner = "R") {
  list(
    stage  = stage,
    script = script,
    output = output,
    label  = if (is.null(label)) basename(script) else label,
    runner = runner
  )
}

STEPS <- list(
  # ---- Stage 0: Exact numerical verification of Propositions 1-2 & Theorem 1 -
  step("theory", "code/00_theory/00b_verify_theory_props.py",
       output = NULL, runner = "python"),

  # ---- Stage 1: Model-free diagnostics (Section 4 & Appendix Table B.1) ------
  step("diagnostics", "code/01_diagnostics/01_approachA_asymmetry_and_limits.R",
       output = c(p_aad("res_01_approachA.rds"), p_out("approachA_diversion_2x2.csv"))),
  step("diagnostics", "code/01_diagnostics/01b_refine_A2_A3_within_fund.R",
       output = p_aad("res_01b_within_fund.rds")),
  step("diagnostics", "code/01_diagnostics/01c_section44_fund_stylebox_2x2.R",
       output = c(p_aad("res_01c_section44.rds"), p_out("section44_euc_2x2.csv"), p_out("section44_box_2x2.csv"))),
  step("diagnostics", "code/01_diagnostics/01d_attention_cutoff_bands.R",
       output = p_aad("res_01d_cutoff_bands.rds")),
  step("diagnostics", "code/01_diagnostics/01e_core_periph_robustness.R",
       output = c(p_aad("res_01e_core_periph_rob.rds"), p_out("appendixB_core_periph_robustness.csv"))),
  step("diagnostics", "code/01_diagnostics/20_m1_m2_m2minor_diagnostics.R",
       output = c(p_out("m2minor_table3_decomp.csv"), p_out("m1_count_level_table4.csv"), p_out("m2_cumulative_cutoffs.csv"))),
  step("diagnostics", "code/01_diagnostics/26c_symmetry_G5_G10_robustness.R",
       output = p_out("m4_symmetry_G4_G5_G10.csv")),

  # ---- Stage 2: Structural estimation, IBES, SEs, selection & MC -------------
  step("structural", "code/02_structural/02_approachB_attentive_slot_model.R",
       output = c(p_aad("res_02_approachB.rds"), p_out("approachB_oos_2017_2023.csv"), p_out("approachB_prop4_by_lipper.csv"))),
  step("structural", "code/02_structural/02b_adversarial_rich_m1_check.R",
       output = p_aad("res_02b_adversarial.rds")),
  step("structural", "code/02_structural/02c_lit_robustness_checks.R",
       output = p_aad("res_02c_lit_checks.rds")),
  step("structural", "code/02_structural/03_montecarlo_validation.R",
       output = c(p_aad("res_03_montecarlo.rds"), p_out("section51_montecarlo_recovery.csv"))),
  step("structural", "code/02_structural/04_13f_scaling_prop4_and_m4.R",
       output = c(p_aad("res_04_13f_scaling.rds"), p_out("section52_13f_prop4.csv"), p_out("section53_13f_m4.csv"))),
  step("structural", "code/02_structural/07_ibes_analyst_coverage_tests.R",
       output = c(p_aad("ibes_stock_q.parquet"), p_aad("res_07_ibes_tests.rds"))),
  step("structural", "code/02_structural/07b_ibes_functional_form_robustness.R",
       output = p_aad("res_07b_ibes_ff.rds")),
  step("structural", "code/02_structural/07c_m4_ibes_table6.R",
       output = p_aad("res_m4_ibes_asinh.rds")),
  step("structural", "code/02_structural/08_table6_clustered_ses_and_vuong.R",
       output = p_aad("res_08_table6_ses.rds")),
  step("structural", "code/02_structural/09_attention_heterogeneity_validation.R",
       output = p_aad("res_09_attention_heterogeneity.rds")),
  step("structural", "code/02_structural/17_m6_manager_level_iv_ppml.R",
       output = c(p_out("m6_manager_level_iv_ppml.csv"), p_out("m7_u11q_holding_rates.csv"))),
  step("structural", "code/02_structural/22_m3_c_ses_and_13f_m1rich.R",
       output = c(p_out("m3_table6_c_ses.csv"), p_out("m3_table7_13f_m1rich_vuong.csv"))),
  step("structural", "code/02_structural/23_m8_stage2_selection_and_iv.R",
       output = p_out("m8_stage2_selection_and_iv.csv")),
  step("structural", "code/02_structural/24_m8_m4_montecarlo_repeated.R",
       output = p_out("m4minor_mc_repeated_rmse.csv")),
  step("structural", "code/02_structural/24b_m8_mc_check.R",
       output = p_out("m8_mc_selection_bias_grid.csv")),

  # ---- Stage 3: Equilibrium counterfactuals, S&P 500 & sensitivity bounds ----
  step("counterfactuals", "code/03_counterfactuals/05_section6_counterfactuals.R",
       output = c(p_aad("res_05_counterfactuals.rds"), p_out("section6_cf1_index_visibility.csv"), p_out("section6_cf2_multipliers.csv"))),
  step("counterfactuals", "code/03_counterfactuals/05b_cf_uncertainty_bootstrap.R",
       output = p_aad("res_05b_cf_uncertainty.rds")),
  step("counterfactuals", "code/03_counterfactuals/18b_m9_active_only_sp500.R",
       output = p_out("m9_active_only_sp500_entry.csv")),
  step("counterfactuals", "code/03_counterfactuals/19b_m7_m8_sensitivity_table9.R",
       output = c(p_out("m7_table9_psi_sensitivity.csv"), p_out("m8_table9_b0_sensitivity.csv"))),

  # ---- Stage 4: Publication figures (Figures 1-3) ----------------------------
  step("exhibits", "code/04_exhibits/11_fig_symmetry_margins.R",
       output = c(file.path(PAPER_FIG_DIR, "fig_symmetry_margins.pdf"), file.path(PAPER_FIG_DIR, "fig_symmetry_margins.png"))),
  step("exhibits", "code/04_exhibits/06_fig_visibility_bias.R",
       output = c(file.path(PAPER_FIG_DIR, "fig_visibility_bias.pdf"), file.path(PAPER_FIG_DIR, "fig_visibility_bias.png"))),
  step("exhibits", "code/04_exhibits/10_fig_counterfactuals.R",
       output = c(file.path(PAPER_FIG_DIR, "fig_counterfactuals.pdf"), file.path(PAPER_FIG_DIR, "fig_counterfactuals.png"))),

  # ---- Stage 5: Automated exact-match verification against manuscript --------
  step("verify", "code/verify_paper_numbers.R", output = NULL)
)

# ---- Execute Selected Steps --------------------------------------------------
selected <- Filter(function(s) s$stage %in% run_stages, STEPS)
t_all <- proc.time()[["elapsed"]]

for (i in seq_along(selected)) {
  s <- selected[[i]]
  if (i < from_step) next
  tag <- sprintf("[%02d/%02d | %s] %s", i, length(selected), s$stage, s$label)

  if (skip_existing && !is.null(s$output) && all(file.exists(s$output))) {
    cat(sprintf("%s -> SKIP (outputs exist)\n", tag))
    next
  }
  if (dry_run) {
    cat(sprintf("%s -> DRY RUN (%s)\n", tag, s$script))
    next
  }

  log_file <- file.path(AAD_LOG, sprintf("%02d_%s.log", i, tools::file_path_sans_ext(basename(s$script))))
  cat(sprintf("%s -> RUNNING (log: %s)\n", tag, log_file))
  t0 <- proc.time()[["elapsed"]]
  cmd_bin <- if (identical(s$runner, "python")) "python" else RSCRIPT_BIN
  status <- system2(cmd_bin, args = c(s$script), stdout = log_file, stderr = log_file)
  dt <- proc.time()[["elapsed"]] - t0
  if (!identical(status, 0L)) {
    stop(sprintf("Step failed (%s, exit %d). See log: %s", s$script, status, log_file))
  }
  cat(sprintf("%s -> OK (%.1fs)\n", tag, dt))
}

# ---- Stage 6: Compile LaTeX Manuscript ---------------------------------------
if ("paper" %in% run_stages) {
  if (dry_run) {
    cat("[paper] DRY RUN -> pdflatex (2 passes) on paper/Inattentive_Asset_Demand_Systems.tex\n")
  } else {
    cat("[paper] Compiling paper/Inattentive_Asset_Demand_Systems.tex (2 passes)...\n")
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    setwd(PAPER_DIR)
    for (pass in 1:2) {
      st <- system2("pdflatex", args = c("-interaction=nonstopmode", "Inattentive_Asset_Demand_Systems.tex"),
                    stdout = file.path(AAD_LOG, sprintf("pdflatex_pass%d.log", pass)),
                    stderr = file.path(AAD_LOG, sprintf("pdflatex_pass%d.log", pass)))
      if (!identical(st, 0L)) stop("pdflatex failed on pass ", pass)
    }
    setwd(old_wd)
    cat("[paper] OK -> paper/Inattentive_Asset_Demand_Systems.pdf\n")
  }
}

cat(sprintf("\nAll requested stages completed in %.1f seconds.\n", proc.time()[["elapsed"]] - t_all))
