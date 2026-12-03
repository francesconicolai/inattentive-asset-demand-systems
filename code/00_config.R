# ==============================================================================
# Inattentive Asset Demand Systems - Central Configuration and Helpers
# Authors: Francesco Nicolai and Simona Risteska
#
# Single source of truth for data paths, compute settings, and DuckDB connectors
# for the paper/Inattentive_Asset_Demand_Systems.tex replication package.
# Every script in code/01_diagnostics/, code/02_structural/,
# code/03_counterfactuals/, and code/04_exhibits/ sources this file from the
# repository root.
# ==============================================================================

if (!exists(".AAD_CONFIG_LOADED", envir = .GlobalEnv)) {

  norm_slash <- function(x) gsub("\\\\", "/", x)

  # ---- 1. Paths (override via .Rprofile or OS environment variables) ---------
  AAD_PROJ <- norm_slash(Sys.getenv("AAD_PROJ", getwd()))
  AAD_WORK <- norm_slash(Sys.getenv("AAD_WORK", file.path(AAD_PROJ, "work")))
  IIA_WORK <- norm_slash(Sys.getenv("IIA_WORK", file.path(AAD_PROJ, "work_iia")))
  WRDS_DIR <- norm_slash(Sys.getenv("AAD_WRDS", Sys.getenv("IIA_WRDS", file.path(AAD_PROJ, "wrds"))))

  # Export normalized paths so child Rscript processes inherit them cleanly
  Sys.setenv(
    AAD_PROJ = AAD_PROJ,
    AAD_WORK = AAD_WORK,
    IIA_WORK = IIA_WORK,
    AAD_WRDS = WRDS_DIR,
    IIA_WRDS = WRDS_DIR
  )

  AAD_OUT       <- file.path(AAD_PROJ, "out")
  AAD_LOG       <- file.path(AAD_PROJ, "logs")
  AAD_TMP       <- file.path(AAD_WORK, "tmp")
  PAPER_DIR     <- file.path(AAD_PROJ, "paper")
  PAPER_FIG_DIR <- file.path(PAPER_DIR, "figures")

  for (d_ in c(AAD_WORK, AAD_OUT, AAD_LOG, AAD_TMP, PAPER_FIG_DIR)) {
    dir.create(d_, showWarnings = FALSE, recursive = TRUE)
  }

  RSCRIPT_BIN <- file.path(
    R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  )

  # ---- 2. Compute & Reproducibility Defaults ---------------------------------
  N_THREADS       <- as.integer(Sys.getenv("AAD_THREADS", "8"))
  DUCKDB_THREADS  <- as.integer(Sys.getenv("AAD_DUCKDB_THREADS", "12"))
  DUCKDB_MEM      <- Sys.getenv("AAD_DUCKDB_MEM", "40GB")
  DUCKDB_MAX_TEMP <- Sys.getenv("AAD_DUCKDB_MAX_TEMP", "25GiB")
  SEED_AAD        <- 20261201L

  # ---- 3. Path Helpers -------------------------------------------------------
  p_aad  <- function(...) file.path(AAD_WORK, ...)
  p_out  <- function(...) file.path(AAD_OUT, ...)
  p_iia  <- function(...) file.path(IIA_WORK, ...)
  p_wrds <- function(rel) file.path(WRDS_DIR, rel, "*.parquet")

  # ---- 4. DuckDB Connectors (strictly read-only on IIA_WORK) -----------------
  db_connect_iia_ro <- function(db_name = "iia.duckdb") {
    con <- DBI::dbConnect(duckdb::duckdb(p_iia(db_name), read_only = TRUE))
    DBI::dbExecute(con, sprintf("SET threads=%d", DUCKDB_THREADS))
    DBI::dbExecute(con, sprintf("SET memory_limit='%s'", DUCKDB_MEM))
    DBI::dbExecute(con, sprintf("SET temp_directory='%s'", AAD_TMP))
    DBI::dbExecute(con, sprintf("SET max_temp_directory_size='%s'", DUCKDB_MAX_TEMP))
    con
  }

  db_connect_mem <- function() {
    con <- DBI::dbConnect(duckdb::duckdb())
    DBI::dbExecute(con, sprintf("SET threads=%d", DUCKDB_THREADS))
    DBI::dbExecute(con, sprintf("SET memory_limit='%s'", DUCKDB_MEM))
    DBI::dbExecute(con, sprintf("SET temp_directory='%s'", AAD_TMP))
    DBI::dbExecute(con, sprintf("SET max_temp_directory_size='%s'", DUCKDB_MAX_TEMP))
    con
  }

  assign(".AAD_CONFIG_LOADED", TRUE, envir = .GlobalEnv)
}
