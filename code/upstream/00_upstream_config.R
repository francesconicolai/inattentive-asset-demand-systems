# ==============================================================================
# Substitution in Equity Portfolios - Central Configuration and Helpers
# Authors: Francesco Nicolai and Simona Risteska
#
# Single source of truth for data paths, compute settings, and helper functions
# for the paper/Substitution_in_Equity_Portfolios.tex replication package.
# Every script in code/01_data/, code/02_analysis/, and code/03_exhibits/
# sources this file from the project root.
# ==============================================================================

if (!exists(".IIA_CONFIG_LOADED", envir = .GlobalEnv)) {

  # ---- 1. Paths (override via .Rprofile or OS environment variables) ---------
  norm_slash <- function(x) gsub("\\\\", "/", x)
  AAD_ROOT_   <- norm_slash(Sys.getenv("AAD_PROJ", getwd()))
  WORK_DIR    <- norm_slash(Sys.getenv("IIA_WORK",    file.path(AAD_ROOT_, "upstream", "iia_work")))
  WRDS_DIR    <- norm_slash(Sys.getenv("AAD_WRDS",    Sys.getenv("IIA_WRDS", file.path(AAD_ROOT_, "wrds"))))
  CRSP_MF_DIR <- norm_slash(Sys.getenv("IIA_CRSP_MF", file.path(WRDS_DIR, "crsp_q_mutualfunds")))

  # Export normalized paths so child Rscript processes always inherit them
  Sys.setenv(IIA_WORK = WORK_DIR, IIA_WRDS = WRDS_DIR, IIA_CRSP_MF = CRSP_MF_DIR)

  # Backward-compatible short alias used across scripts
  W <- WORK_DIR

  OUT_DIR       <- file.path(WORK_DIR, "out")
  LOG_DIR       <- file.path(WORK_DIR, "logs")
  PAPER_DIR     <- file.path(WORK_DIR, "paper")
  PAPER_FIG_DIR <- file.path(PAPER_DIR, "figures")
  PAPER_TAB_DIR <- file.path(PAPER_DIR, "tables")
  PRES_DIR      <- file.path(WORK_DIR, "Presentation")
  SLIDE_FIG_DIR <- file.path(PRES_DIR, "figures")
  TMP_DIR       <- file.path(WORK_DIR, "tmp")

  for (d_ in c(WORK_DIR, TMP_DIR, OUT_DIR, LOG_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR)) {
    dir.create(d_, showWarnings = FALSE, recursive = TRUE)
  }

  RSCRIPT_BIN <- file.path(
    R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  )

  # ---- 2. Compute & Reproducibility Defaults ---------------------------------
  # Calibrated for Windows 11 Enterprise, Intel Core i9-13900H (14C/20T), 96 GB RAM
  N_THREADS       <- as.integer(Sys.getenv("AAD_THREADS", Sys.getenv("IIA_THREADS", "8")))
  DUCKDB_THREADS  <- as.integer(Sys.getenv("AAD_DUCKDB_THREADS", Sys.getenv("IIA_DUCKDB_THREADS", "12")))
  DUCKDB_MEM      <- Sys.getenv("AAD_DUCKDB_MEM", Sys.getenv("IIA_DUCKDB_MEM", "40GB"))
  DUCKDB_MAX_TEMP <- Sys.getenv("IIA_DUCKDB_MAX_TEMP", "60GiB")
  SEED_MAIN       <- 20261125L

  # ---- 3. Path Helpers -------------------------------------------------------
  p_work <- function(...) file.path(WORK_DIR, ...)
  P      <- p_work

  # Returns a parquet glob for any WRDS table under WRDS_DIR/<lib>/<table>
  p_wrds <- function(rel_path) {
    full <- file.path(WRDS_DIR, rel_path)
    if (grepl("\\.parquet$", full, ignore.case = TRUE)) return(full)
    file.path(full, "*.parquet")
  }

  # Returns a parquet path or glob for CRSP Mutual Fund tables.
  # Supports both WRDS directory layout (<table>/*.parquet) and flat mirror (tables/<table>.parquet).
  p_mf <- function(table) {
    dir_cand  <- file.path(CRSP_MF_DIR, table)
    flat_cand <- file.path(CRSP_MF_DIR, "tables", paste0(table, ".parquet"))
    if (dir.exists(dir_cand)) return(file.path(dir_cand, "*.parquet"))
    if (file.exists(flat_cand)) return(flat_cand)
    file.path(WRDS_DIR, "crsp_q_mutualfunds", table, "*.parquet")
  }

  # Pure-arrow multi-file parquet reader into data.table
  read_wrds_dt <- function(rel_path, col_select = NULL) {
    rp <- function(f) {
      if (is.null(col_select)) {
        data.table::setDT(arrow::read_parquet(f))
      } else {
        data.table::setDT(arrow::read_parquet(f, col_select = tidyselect::all_of(col_select)))
      }
    }
    full <- file.path(WRDS_DIR, rel_path)
    if (file.exists(full) && !dir.exists(full)) {
      return(rp(full))
    }
    files <- sort(list.files(full, pattern = "\\.parquet$", full.names = TRUE))
    if (!length(files)) stop("No parquet files found in: ", full)
    if (length(files) == 1L) {
      return(rp(files[1L]))
    }
    data.table::rbindlist(lapply(files, rp), use.names = TRUE, fill = TRUE)
  }

  # ---- 4. DuckDB Connection & SQL Path Helpers -------------------------------
  # Expand {WRDS} and {MF:<table>} placeholders in DuckDB SQL strings
  sql_path <- function(sql) {
    sql <- gsub("{WRDS}", WRDS_DIR, sql, fixed = TRUE)
    m <- gregexpr("\\{MF:([A-Za-z0-9_]+)\\}", sql, perl = TRUE)
    if (m[[1L]][1L] != -1L) {
      matches <- unique(regmatches(sql, m)[[1L]])
      for (tok in matches) {
        tbl <- sub("^\\{MF:([A-Za-z0-9_]+)\\}$", "\\1", tok)
        sql <- gsub(tok, p_mf(tbl), sql, fixed = TRUE)
      }
    }
    sql
  }

  db_exec  <- function(con, sql) DBI::dbExecute(con, sql_path(sql))
  db_query <- function(con, sql) data.table::setDT(DBI::dbGetQuery(con, sql_path(sql)))

  db_connect <- function(db_file = NULL, read_only = FALSE, threads = DUCKDB_THREADS,
                         mem = DUCKDB_MEM, max_temp = DUCKDB_MAX_TEMP,
                         tmp_subdir = "tmp") {
    tmp_path <- norm_slash(file.path(WORK_DIR, tmp_subdir))
    dir.create(tmp_path, showWarnings = FALSE, recursive = TRUE)
    con <- if (is.null(db_file)) {
      DBI::dbConnect(duckdb::duckdb())
    } else {
      DBI::dbConnect(duckdb::duckdb(norm_slash(file.path(WORK_DIR, db_file)), read_only = read_only))
    }
    DBI::dbExecute(con, sprintf("SET threads=%d", as.integer(threads)))
    DBI::dbExecute(con, sprintf("SET memory_limit='%s'", mem))
    DBI::dbExecute(con, sprintf("SET temp_directory='%s'", tmp_path))
    DBI::dbExecute(con, sprintf("SET max_temp_directory_size='%s'", max_temp))
    DBI::dbExecute(con, "SET preserve_insertion_order=false")
    con
  }

  # ---- 5. Statistical Helpers ------------------------------------------------
  wins <- function(v, a = 0.01) {
    q <- stats::quantile(v, c(a, 1 - a), na.rm = TRUE)
    pmin(pmax(v, q[1]), q[2])
  }

  q_cut <- function(x, a = 0.01) {
    q <- stats::quantile(x, c(a, 1 - a), na.rm = TRUE)
    x >= q[1] & x <= q[2]
  }

  assign(".IIA_CONFIG_LOADED", TRUE, envir = .GlobalEnv)
}
