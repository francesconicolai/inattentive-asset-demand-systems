# ==============================================================================
# Attentive Asset Demand - central configuration
# File: code/00_config.R
# Purpose: paths, compute settings and helpers shared by every script.
#   - Upstream inputs (Asset_Diversion_IIA work folder, F:/WRDS) are read-only.
#   - Everything this project builds goes to AAD_WORK (outside Dropbox).
#   - Rebuilt pipeline (2026-12-04): code/build/ writes panels to AAD_WORK/build,
#     code/analysis/ writes one output per exhibit, code/run_all.R runs both.
# NEVER writes to Asset_Diversion_IIA or IIA_WORK.
# ==============================================================================

if (!exists(".AAD_CONFIG_LOADED", envir = .GlobalEnv)) {

  norm_slash <- function(x) gsub("\\\\", "/", x)

  AAD_PROJ <- norm_slash(Sys.getenv("AAD_PROJ", normalizePath(".", winslash = "/")))
  AAD_WORK <- norm_slash(Sys.getenv("AAD_WORK", file.path(AAD_PROJ, "work")))
  IIA_WORK <- norm_slash(Sys.getenv("IIA_WORK", file.path(AAD_PROJ, "upstream", "iia_work")))
  WRDS_DIR <- norm_slash(Sys.getenv("AAD_WRDS", Sys.getenv("IIA_WRDS", file.path(AAD_PROJ, "wrds"))))
  CRSP_MF_DIR <- file.path(WRDS_DIR, "crsp_q_mutualfunds")

  AAD_OUT   <- file.path(AAD_PROJ, "out")
  AAD_LOG   <- file.path(AAD_PROJ, "logs")
  AAD_TMP   <- file.path(AAD_WORK, "tmp")
  AAD_BUILD <- file.path(AAD_WORK, "build")
  AAD_TAB   <- file.path(AAD_PROJ, "paper", "tables")
  AAD_FIG   <- file.path(AAD_PROJ, "paper", "figures")

  for (d_ in c(AAD_WORK, AAD_OUT, AAD_LOG, AAD_TMP, AAD_BUILD, AAD_TAB, AAD_FIG)) {
    dir.create(d_, showWarnings = FALSE, recursive = TRUE)
  }

  p_aad   <- function(...) file.path(AAD_WORK, ...)
  p_build <- function(...) file.path(AAD_BUILD, ...)
  p_out   <- function(...) file.path(AAD_OUT, ...)
  p_iia   <- function(...) file.path(IIA_WORK, ...)
  p_wrds  <- function(rel) file.path(WRDS_DIR, rel, "*.parquet")
  p_mf    <- function(tbl) file.path(CRSP_MF_DIR, tbl, "*.parquet")

  N_THREADS      <- 8L
  DUCKDB_THREADS <- 12L
  DUCKDB_MEM     <- "40GB"
  DUCKDB_MAX_TEMP <- "200GiB"
  SEED_AAD       <- 20261201L

  # Sample design constants of the rebuilt pipeline (single source of truth)
  NH_MIN <- 20L; NH_MAX <- 200L          # fund holding-count band
  TRAIN_END <- as.Date("2016-12-31")     # 2003-2016 training, 2017-2023 holdout
  N00_KEEP <- 80L                        # non-entrant rows kept per fund-quarter (choice-based, IPW)
  TRADE_TOL <- 0.02                       # |rel share change| >= TRADE_TOL marks a re-examined (awake) position (B04)

  # {WRDS}, {MF:table}, {IIA}, {BUILD} placeholders in SQL
  sql_path <- function(sql) {
    sql <- gsub("{WRDS}", WRDS_DIR, sql, fixed = TRUE)
    sql <- gsub("{IIA}", IIA_WORK, sql, fixed = TRUE)
    sql <- gsub("{BUILD}", AAD_BUILD, sql, fixed = TRUE)
    m <- gregexpr("\\{MF:([A-Za-z0-9_]+)\\}", sql, perl = TRUE)
    if (m[[1L]][1L] != -1L) {
      for (tok in unique(regmatches(sql, m)[[1L]])) {
        tbl <- sub("^\\{MF:([A-Za-z0-9_]+)\\}$", "\\1", tok)
        sql <- gsub(tok, p_mf(tbl), sql, fixed = TRUE)
      }
    }
    sql
  }
  db_exec  <- function(con, sql) DBI::dbExecute(con, sql_path(sql))
  db_query <- function(con, sql) data.table::setDT(DBI::dbGetQuery(con, sql_path(sql)))

  .db_settings <- function(con) {
    DBI::dbExecute(con, sprintf("SET threads=%d", DUCKDB_THREADS))
    DBI::dbExecute(con, sprintf("SET memory_limit='%s'", DUCKDB_MEM))
    DBI::dbExecute(con, sprintf("SET temp_directory='%s'", AAD_TMP))
    DBI::dbExecute(con, sprintf("SET max_temp_directory_size='%s'", DUCKDB_MAX_TEMP))
    DBI::dbExecute(con, "SET preserve_insertion_order=false")
    con
  }
  db_connect_mem <- function() .db_settings(DBI::dbConnect(duckdb::duckdb()))
  db_connect_iia_ro <- function(db_name = "iia.duckdb") {
    .db_settings(DBI::dbConnect(duckdb::duckdb(p_iia(db_name), read_only = TRUE)))
  }
  # In-memory connection with the upstream database attached read-only as `iia`
  db_connect_with_iia <- function(db_name = "iia.duckdb", alias = "iia") {
    con <- db_connect_mem()
    DBI::dbExecute(con, sprintf("ATTACH '%s' AS %s (READ_ONLY)", p_iia(db_name), alias))
    con
  }

  wins <- function(v, a = 0.01) {
    q <- stats::quantile(v, c(a, 1 - a), na.rm = TRUE)
    pmin(pmax(v, q[1]), q[2])
  }

  # ---- Sample-flow log ---------------------------------------------------------
  # Every build step records counts after each filter. The combined file
  # out/sample_flow.csv becomes the paper's sample-construction table.
  flow_log <- function(script, step, description, n_entities = NA, n_fq = NA, n_rows = NA,
                       entity = "funds", file = p_out("sample_flow.csv")) {
    row <- data.table::data.table(
      time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script = script, step = step,
      description = description, entity = entity, n_entities = n_entities,
      n_entity_quarters = n_fq, n_rows = n_rows)
    if (file.exists(file)) {
      old <- data.table::fread(file)
      old <- old[!(script == row$script & step == row$step)]
      row <- data.table::rbindlist(list(old, row), use.names = TRUE, fill = TRUE)
    }
    data.table::fwrite(row, file)
    cat(sprintf("[flow] %-28s %-10s %-58s %s=%s fq=%s rows=%s\n", script, step,
                substr(description, 1, 58), entity, format(n_entities, big.mark = ","),
                format(n_fq, big.mark = ","), format(n_rows, big.mark = ",")))
    invisible(row)
  }
  # Count helper for a DuckDB table / query with columns f and q_idx
  flow_counts <- function(con, from_sql, f_col = "f", q_col = "q_idx") {
    db_query(con, sprintf("SELECT count(DISTINCT %s) AS n_f, count(DISTINCT (%s, %s)) AS n_fq,
                                  count(*) AS n_rows FROM %s", f_col, f_col, q_col, from_sql))
  }
  # Hard stop if a sample is smaller than the design requires (guards against silent cuts)
  assert_min <- function(value, min_value, what) {
    if (is.na(value) || value < min_value)
      stop(sprintf("Sample check failed: %s = %s < required %s", what, value, min_value))
    cat(sprintf("[check] %s = %s (>= %s) OK\n", what, format(value, big.mark = ","),
                format(min_value, big.mark = ",")))
  }

  assign(".AAD_CONFIG_LOADED", TRUE, envir = .GlobalEnv)
}
