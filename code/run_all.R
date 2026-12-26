# ==============================================================================
# Inattentive Asset Demand Systems - replication package, single entry point
# File: code/run_all.R
# Runs, in order and each in a fresh Rscript process with its own log in logs/:
#   upstream   code/upstream/U01-U08: raw WRDS -> holdings, cash-merger & KY19 base tables
#   build      code/build/B01-B07: data layer from WRDS and upstream tables
#   section4   Section 4 non-price evidence and its appendix robustness table
#   section5   Section 5 two-stage estimation, Monte Carlo and 13F appendix
#   section6   Section 6 counterfactuals
#   appendix   appendix price-based cross-price symmetry tests
#   (exhibit-by-exhibit map: README.md, section 5)
#   theory     numerical checks of the propositions (Python)
#   figures    copies Figures 1-2 to paper/figures
# Usage (from the package root):
#   Rscript code/run_all.R                    # everything
#   Rscript code/run_all.R section5 section6  # chosen stages, in the order given
#   Rscript code/run_all.R T07_oos_hybrid     # one script (name without .R)
#   Rscript code/run_all.R --dry-run          # print the plan only
# Paths: AAD_PROJ (package root; default the working directory), AAD_WORK,
#   IIA_WORK, AAD_WRDS. See README.md.
# Stops at the first failure. Sample flow: out/sample_flow.csv; numbers quoted in
# the paper: out/exhibits/*_numbers.csv (column value; old_value = published
# 2026-12-04 draft, for comparison).
# ==============================================================================
ROOT <- normalizePath(Sys.getenv("AAD_PROJ", "."), winslash = "/")
Sys.setenv(AAD_PROJ = ROOT)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
PYTHON <- Sys.getenv("AAD_PYTHON", "python")

STAGES <- list(
  upstream = c("U01_events", "U02_crsp_mf_panel", "U03_active_sample", "U04_peer_benchmarks",
               "U05_other_investors_13f_ky", "U06_merger_adjusted_flows",
               "U06b_ky19_iv", "U06c_bushee_manager",
               "U07_ky19_replication_and_mf", "U08_ky19_twostage_13f_full"),
  build    = c("B01_mf_panels", "B02_13f_panels", "B03_ibes_stock_q", "B04_position_trades",
               "B05_flow_induced_trading", "B06_position_triggers", "B07_russell_rd"),
  section4 = c("T02_ex1", "T04_ex2", "T05_ex3", "T14_revealed_waking", "T16_default_passivity", "T11_core_rob"),
  section5 = c("T06_prop4", "F02_visibility_bias", "T07_oos_hybrid", "S47_exact_cutoff_mf",
               "A_cutoff_checks", "A_trade_tol", "T12_mc", "T08_13f_m4", "T13_params", "S73_trigger_mu"),
  section6 = c("T09_cf1", "T10_cf2", "F03_horizon_mult", "S62_absorption"),
  appendix = c("T15_sue_symmetry", "T17_dhj_pairwise", "S70_sym_fit", "S71_sym_held_unheld", "S72_model_pair_asym", "S75_portfolio_sym", "S76_cutoff_units_sym", "S76_dist_split"),
  theory   = "00b_verify_theory_props",
  figures  = "copy_figures")

args <- commandArgs(trailingOnly = TRUE)
dry <- "--dry-run" %in% args
args <- setdiff(args, "--dry-run")
steps <- if (!length(args)) unlist(STAGES, use.names = FALSE) else
  unlist(lapply(args, function(a) if (a %in% names(STAGES)) STAGES[[a]] else a), use.names = FALSE)

script_of <- function(s) {
  if (s %in% STAGES$upstream) return(file.path(ROOT, "code", "upstream", paste0(s, ".R")))
  if (s %in% STAGES$build) return(file.path(ROOT, "code", "build", paste0(s, ".R")))
  if (s %in% STAGES$theory) return(file.path(ROOT, "code", "theory", paste0(s, ".py")))
  if (s == "copy_figures") return(NA_character_)
  file.path(ROOT, "code", "analysis", paste0(s, ".R"))
}
copy_figures <- function() {
  map <- c(F02_visibility_bias = "fig_visibility_bias", F03_horizon_mult = "fig_counterfactuals")
  for (k in names(map)) for (ext in c("pdf", "png")) {
    src <- file.path(ROOT, "out", "exhibits", paste0(k, ".", ext))
    if (!file.exists(src)) stop("missing figure ", src)
    file.copy(src, file.path(ROOT, "paper", "figures", paste0(map[[k]], ".", ext)), overwrite = TRUE)
  }
  0L
}

dir.create(file.path(ROOT, "logs"), showWarnings = FALSE)
cat(sprintf("Package root: %s\nSteps (%d): %s\n", ROOT, length(steps), paste(steps, collapse = ", ")))
if (dry) quit(save = "no")
timing <- data.frame(step = character(), minutes = numeric(), status = character())
for (s in steps) {
  f <- script_of(s)
  if (!is.na(f) && !file.exists(f)) stop("Missing script: ", f)
  log <- file.path(ROOT, "logs", paste0(s, ".log"))
  cat(sprintf("[%s] %-24s ... ", format(Sys.time(), "%H:%M:%S"), s))
  t0 <- proc.time()[["elapsed"]]
  rc <- if (s == "copy_figures") copy_figures() else if (grepl("\\.py$", f))
    system2(PYTHON, shQuote(f), stdout = log, stderr = log) else
    system2(RSCRIPT, shQuote(f), stdout = log, stderr = log)
  mins <- (proc.time()[["elapsed"]] - t0) / 60
  timing <- rbind(timing, data.frame(step = s, minutes = round(mins, 2), status = ifelse(rc == 0, "ok", "FAILED")))
  cat(sprintf("%s (%.1f min)\n", ifelse(rc == 0, "ok", "FAILED"), mins))
  write.csv(timing, file.path(ROOT, "logs", "run_all_timing.csv"), row.names = FALSE)
  if (rc != 0) {
    if (file.exists(log)) { cat("---- tail of", log, "----\n"); cat(tail(readLines(log), 30), sep = "\n") }
    stop("Step failed: ", s)
  }
}
cat("All steps finished.\n")
