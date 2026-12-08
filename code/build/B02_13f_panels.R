# ==============================================================================
# Attentive Asset Demand - build step B02
# File: code/build/B02_13f_panels.R
# Purpose: 13F institutional panels for ALL institutions (no per-type caps).
#   The old analysis scripts (04, 09, 16b, 17, 19, 22, 28, 28b) each rebuilt a 13F
#   panel in memory and kept 60-400 institutions per type (top-AUM half plus a
#   random draw). This step builds one shared panel with every institution and
#   every quarter; analysis scripts filter it, they never sample institutions.
# Inputs (read-only): IIA_WORK/iia13f_ky.duckdb (h, fr, mg: KY19-convention 13F
#   holdings), IIA_WORK/t_ky19_replication_and_mf.rds (mgrno -> KY19 type),
#   AAD_WORK/build/demand_stock_q.parquet (from B01).
# Outputs (AAD_WORK/build):
#   f13_types.parquet     f -> mgrno, type (1-6), type_name
#   f13_holdings_all.parquet  every holding of every typed institution (no band)
#   f13_fq.parquet        institution-quarters: eqv, nh, nh_l1, type
#   f13_holdings.parquet  positive holdings with characteristics, w = mv/eqv and
#                         the KY19 leave-own-out counterfactual-AUM instrument
#   f13_z_ky.parquet      stock-quarter total counterfactual AUM sum_f eqv_f/nh_f
#   f13_panel/            choice panel by type (hive-partitioned): universe
#                         U_fq = own holdings in q-11..q (equivalently q-11..q-1
#                         plus new entries at q), D, D_l1, mv, characteristics,
#                         lagged-portfolio style centroid, N_u, in_menu (held in
#                         q-11..q-1, the predetermined M4 menu), N_m, and a
#                         deterministic choice-based subsample flag cb_keep with
#                         weight ipw (all incumbents and entries, up to N00_KEEP
#                         non-entrants per institution-quarter, ipw = n_00/N00_KEEP).
# Quarter index: q_idx = 4*year + quarter (the convention of the old 13F scripts).
# Sample flow: out/sample_flow.csv (script = B02_13f_panels).
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ"), "code", "00_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(arrow); library(data.table) })

SCR <- "B02_13f_panels"
t0 <- proc.time()[3]
P <- p_build
fl <- function(step, desc, n_f = NA, n_fq = NA, n_rows = NA, entity = "institutions")
  flow_log(SCR, step, desc, n_f, n_fq, n_rows, entity)
NH13_MIN <- 20L; NH13_MAX <- 1000L
Q_FIRST <- 2005L * 4L + 1L          # first panel quarter (2005Q1): 11-quarter lookback from 2002Q2
stopifnot(file.exists(P("demand_stock_q.parquet")))

# ---- 1. Institution types (Bushee + WRDS s12type5 from U06c) ------------------
mgr_b <- as.data.table(read_parquet(p_iia("mgr_bushee.parquet")))
type_map <- mgr_b[type %in% 1:6, .N, by = .(mgrno = as.integer(mgrno), type = as.integer(type),
                                            type_name = as.character(type_name))][
                  order(-N, type), .SD[1], by = mgrno][, .(mgrno, type, type_name)]
rm(mgr_b)

dbfile <- P("b02_work.duckdb")
if (file.exists(dbfile)) file.remove(dbfile)
con <- .db_settings(dbConnect(duckdb::duckdb(dbfile)))
dbExecute(con, sprintf("ATTACH '%s' AS d13 (READ_ONLY)", p_iia("iia13f_ky.duckdb")))
dbWriteTable(con, "tmap", type_map)

db_exec(con, "
  CREATE TABLE ftype AS
  SELECT f, arg_max(mgrno, n) AS mgrno, arg_max(type, n) AS type, arg_max(type_name, n) AS type_name
  FROM (SELECT m.f, t.mgrno, t.type, t.type_name, count(*) AS n
        FROM d13.mg m JOIN tmap t ON t.mgrno = m.mgrno GROUP BY 1, 2, 3, 4)
  GROUP BY f")
db_exec(con, sprintf("COPY ftype TO '%s' (FORMAT parquet)", P("f13_types.parquet")))

# All holdings of every typed institution, no holdings band and no characteristics
# filter: ownership shares and family flows in Section 6 need the large
# quasi-indexers that the estimation panels exclude.
db_exec(con, sprintf("
  COPY (
  SELECT h.f, t.type, CAST(year(CAST(h.r AS DATE)) * 4 + quarter(CAST(h.r AS DATE)) AS INTEGER) AS q_idx,
         CAST(h.k AS BIGINT) AS k, h.mv
  FROM d13.h h JOIN ftype t ON t.f = h.f
  WHERE h.mv > 0 AND CAST(h.r AS DATE) BETWEEN DATE '2002-03-31' AND DATE '2023-12-31'
  ) TO '%s' (FORMAT parquet)", P("f13_holdings_all.parquet")))
c_all <- flow_counts(con, sprintf("read_parquet('%s')", P("f13_holdings_all.parquet")))
fl("H00", "All holdings of typed institutions (no holdings band; for ownership shares and flows)",
   c_all$n_f, c_all$n_fq, c_all$n_rows)

# ---- 2. Institution-quarters and coverage -------------------------------------
db_exec(con, "
  CREATE TABLE fr_all AS
  SELECT f, CAST(year(CAST(r AS DATE)) * 4 + quarter(CAST(r AS DATE)) AS INTEGER) AS q_idx,
         CAST(r AS DATE) AS r, eqv, nh
  FROM d13.fr WHERE CAST(r AS DATE) BETWEEN DATE '2002-03-31' AND DATE '2023-12-31' AND eqv > 0")
c0 <- db_query(con, "SELECT count(DISTINCT f) n_f, count(*) n_fq, sum(eqv) aum FROM fr_all")
fl("I01", "13F institution-quarters (KY19 conventions: fresh reports, manager spells), 2002Q1-2023Q4",
   c0$n_f, c0$n_fq)
c1 <- db_query(con, "SELECT count(DISTINCT a.f) n_f, count(*) n_fq, sum(a.eqv) aum FROM fr_all a JOIN ftype t ON t.f = a.f")
fl("I02", sprintf("  with a KY19 institution type (%.1f%% of 13F equity AUM)", 100 * c1$aum / c0$aum),
   c1$n_f, c1$n_fq)
db_exec(con, sprintf("
  CREATE TABLE fq13 AS
  SELECT a.f, t.type, t.type_name, a.q_idx, a.r, a.eqv, a.nh
  FROM fr_all a JOIN ftype t ON t.f = a.f WHERE a.nh BETWEEN %d AND %d", NH13_MIN, NH13_MAX))
db_exec(con, "ALTER TABLE fq13 ADD COLUMN nh_l1 INTEGER")
db_exec(con, "UPDATE fq13 SET nh_l1 = p.nh FROM fq13 p WHERE p.f = fq13.f AND p.q_idx = fq13.q_idx - 1")
c2 <- flow_counts(con, "fq13")
fl("I03", sprintf("  and %d-%d holdings", NH13_MIN, NH13_MAX), c2$n_f, c2$n_fq)
by_type <- db_query(con, "SELECT type, any_value(type_name) type_name, count(DISTINCT f) n_f, count(*) n_fq FROM fq13 GROUP BY 1 ORDER BY 1")
for (i in seq_len(nrow(by_type)))
  fl(sprintf("I03_t%d", by_type$type[i]), sprintf("    type %d %s", by_type$type[i], by_type$type_name[i]),
     by_type$n_f[i], by_type$n_fq[i])

# ---- 3. Holdings with characteristics and the KY19 instrument -----------------
db_exec(con, sprintf("
  CREATE TABLE sq AS
  SELECT CAST(k AS BIGINT) AS k, CAST(year(CAST(qtr AS DATE)) * 4 + quarter(CAST(qtr AS DATE)) AS INTEGER) AS q_idx,
         me, lme, lbe, op, inv, dbe, beta
  FROM read_parquet('%s')
  WHERE lme IS NOT NULL AND lbe IS NOT NULL AND op IS NOT NULL AND inv IS NOT NULL
    AND dbe IS NOT NULL AND beta IS NOT NULL", P("demand_stock_q.parquet")))
db_exec(con, "
  CREATE TABLE h13 AS
  SELECT h.f, fq.type, fq.q_idx, CAST(h.k AS BIGINT) AS k, h.mv, fq.eqv, fq.nh, fq.eqv / fq.nh AS aum_per_k
  FROM d13.h h
  JOIN fq13 fq ON fq.f = h.f AND fq.r = CAST(h.r AS DATE)
  SEMI JOIN sq s ON s.k = h.k AND s.q_idx = fq.q_idx
  WHERE h.mv > 0")
c3 <- flow_counts(con, "h13")
fl("H01", "Positive holdings of stocks with full characteristics", c3$n_f, c3$n_fq, c3$n_rows)

db_exec(con, "CREATE TABLE z13 AS SELECT q_idx, k, sum(aum_per_k) AS tot_aum_k FROM h13 GROUP BY 1, 2")
db_exec(con, sprintf("COPY z13 TO '%s' (FORMAT parquet)", P("f13_z_ky.parquet")))
db_exec(con, sprintf("
  COPY (
  SELECT h.f, h.type, h.q_idx, h.k, h.mv, h.eqv, h.nh, h.mv / h.eqv AS w, ln(h.mv / h.eqv) AS y_ky,
         s.me, s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta,
         z.tot_aum_k, ln(greatest(z.tot_aum_k - h.aum_per_k, 1e-6)) AS iv_lme_ky
  FROM h13 h JOIN sq s ON s.k = h.k AND s.q_idx = h.q_idx
  JOIN z13 z ON z.k = h.k AND z.q_idx = h.q_idx
  ) TO '%s' (FORMAT parquet)", P("f13_holdings.parquet")))
db_exec(con, sprintf("COPY fq13 TO '%s' (FORMAT parquet)", P("f13_fq.parquet")))

# ---- 4. Choice panel: own 11-quarter universe, all institutions, 2005Q1-2023Q4 -
# Built type by type to bound memory; written hive-partitioned by type.
dir_panel <- P("f13_panel")
if (dir.exists(dir_panel)) unlink(dir_panel, recursive = TRUE)
dir.create(dir_panel)
tot <- list()
for (tp in sort(by_type$type)) {
  cat(sprintf("[%.1f min] choice panel, type %d\n", (proc.time()[3] - t0) / 60, tp))
  out_tp <- file.path(dir_panel, sprintf("type=%d", tp))
  dir.create(out_tp)
  db_exec(con, sprintf("
    COPY (
    WITH fqs AS (SELECT * FROM fq13 WHERE type = %d AND q_idx >= %d),
    ht AS (SELECT f, q_idx, k, mv FROM h13 WHERE type = %d),
    u AS (
      SELECT fqs.f, fqs.q_idx, ht.k, max(CASE WHEN ht.q_idx < fqs.q_idx THEN 1 ELSE 0 END) AS in_menu
      FROM fqs JOIN ht ON ht.f = fqs.f AND ht.q_idx BETWEEN fqs.q_idx - 11 AND fqs.q_idx
      GROUP BY 1, 2, 3),
    g AS (
      SELECT u.f, u.q_idx, u.k, u.in_menu, fqs.eqv, fqs.nh, fqs.nh_l1, fqs.aum_k,
             CASE WHEN h1.k IS NOT NULL THEN 1 ELSE 0 END AS D,
             CASE WHEN h0.k IS NOT NULL THEN 1 ELSE 0 END AS D_l1,
             coalesce(h1.mv, 0.0) AS mv,
             s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta,
             ln(greatest(z.tot_aum_k - CASE WHEN h1.k IS NOT NULL THEN fqs.aum_k ELSE 0.0 END, 1e-6)) AS iv_lme_ky
      FROM u JOIN (SELECT *, eqv / nh AS aum_k FROM fqs) fqs ON fqs.f = u.f AND fqs.q_idx = u.q_idx
      JOIN sq s ON s.k = u.k AND s.q_idx = u.q_idx
      JOIN z13 z ON z.k = u.k AND z.q_idx = u.q_idx
      LEFT JOIN ht h1 ON h1.f = u.f AND h1.q_idx = u.q_idx     AND h1.k = u.k
      LEFT JOIN ht h0 ON h0.f = u.f AND h0.q_idx = u.q_idx - 1 AND h0.k = u.k),
    w AS (
      SELECT g.*,
        count(*) OVER (PARTITION BY f, q_idx) AS N_u,
        count(*) FILTER (WHERE in_menu = 1) OVER (PARTITION BY f, q_idx) AS N_m,
        avg(lme)  FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS blme,
        avg(lbe)  FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS blbe,
        avg(op)   FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS bop,
        avg(beta) FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS bbeta,
        count(*) FILTER (WHERE D = 0 AND D_l1 = 0) OVER (PARTITION BY f, q_idx) AS n_00,
        row_number() OVER (PARTITION BY f, q_idx, D, D_l1 ORDER BY hash(f, q_idx, k, 777)) AS rn_cell
      FROM g)
    SELECT f, q_idx, k, eqv, nh, nh_l1, D, D_l1, mv, lme, lbe, op, inv, dbe, beta, iv_lme_ky,
           N_u, blme, blbe, bop, bbeta, n_00, in_menu, N_m,
           CASE WHEN D = 1 OR D_l1 = 1 OR rn_cell <= %d THEN 1 ELSE 0 END AS cb_keep,
           CASE WHEN D = 0 AND D_l1 = 0 AND n_00 > %d THEN n_00 / %d.0 ELSE 1.0 END AS ipw,
           CASE WHEN q_idx <= %d THEN 1 ELSE 0 END AS is_train
    FROM w
    ) TO '%s' (FORMAT parquet, PER_THREAD_OUTPUT true)",
    tp, Q_FIRST, tp, N00_KEEP, N00_KEEP, N00_KEEP, 2016L * 4L + 4L, out_tp))
  ct <- flow_counts(con, sprintf("read_parquet('%s/*.parquet')", out_tp))
  cb <- db_query(con, sprintf("SELECT count(*) n FROM read_parquet('%s/*.parquet') WHERE cb_keep = 1", out_tp))
  nm <- by_type[type == tp, type_name]
  fl(sprintf("P01_t%d", tp), sprintf("Choice panel 2005-2023, type %d %s (own 12q universe)", tp, nm),
     ct$n_f, ct$n_fq, ct$n_rows)
  fl(sprintf("P02_t%d", tp), sprintf("  choice-based subsample, type %d %s (%d non-entrants, IPW)", tp, nm, N00_KEEP),
     n_rows = cb$n)
  tot[[length(tot) + 1L]] <- ct
}
tot <- rbindlist(tot)
fl("P01", "Choice panel 2005-2023, all types", sum(tot$n_f), sum(tot$n_fq), sum(tot$n_rows))
assert_min(sum(tot$n_f), 3000, "13F institutions in choice panel")

# ---- 5. Fixed top-1,000 universe panel (Table 8 design), all institutions -----
# Universe at q: the 1,000 largest stocks by market equity at q-1 (predetermined).
# Holdings restricted to that universe; eqv and nh recomputed on it; institutions
# with 20-900 universe holdings at q and at q-1. Grid = every institution x every
# universe stock. Instrument: leave-own-out sum of eqv/nh over all typed
# institutions holding the stock (no nh filter), as in the old scripts 28b/33.
db_exec(con, "
  CREATE TABLE fix_u AS
  SELECT k, q_idx + 1 AS q_idx FROM (
    SELECT k, q_idx, row_number() OVER (PARTITION BY q_idx ORDER BY me DESC) AS rk FROM sq)
  WHERE rk <= 1000")
db_exec(con, "
  CREATE TABLE hfx AS
  WITH x AS (
    SELECT h.f, t.type, CAST(year(CAST(h.r AS DATE)) * 4 + quarter(CAST(h.r AS DATE)) AS INTEGER) AS q_idx,
           CAST(h.k AS BIGINT) AS k, h.mv
    FROM d13.h h JOIN ftype t ON t.f = h.f
    WHERE h.mv > 0 AND CAST(h.r AS DATE) BETWEEN DATE '2004-12-31' AND DATE '2023-12-31')
  SELECT x.*, sum(mv) OVER (PARTITION BY f, q_idx) AS eqv, count(*) OVER (PARTITION BY f, q_idx) AS nh
  FROM x SEMI JOIN fix_u u ON u.k = x.k AND u.q_idx = x.q_idx
  SEMI JOIN sq s ON s.k = x.k AND s.q_idx = x.q_idx")
db_exec(con, "CREATE TABLE zfx AS SELECT q_idx, k, sum(eqv / nh) AS tot_aum_k FROM hfx GROUP BY 1, 2")
# Unrestricted holdings for the lagged-holding flag of the fixed grid. hfx keeps only
# stocks in each quarter's own universe, so a stock entering the universe at q that
# was held at q-1 would otherwise be coded as a new purchase (bug fixed 2026-12-06).
db_exec(con, "
  CREATE TABLE hall AS
  SELECT DISTINCT h.f, CAST(year(CAST(h.r AS DATE)) * 4 + quarter(CAST(h.r AS DATE)) AS INTEGER) AS q_idx,
         CAST(h.k AS BIGINT) AS k
  FROM d13.h h JOIN ftype t ON t.f = h.f
  WHERE h.mv > 0 AND CAST(h.r AS DATE) BETWEEN DATE '2004-12-31' AND DATE '2023-12-31'")
db_exec(con, "
  CREATE TABLE fqfx AS
  SELECT a.f, a.type, a.q_idx, a.eqv, a.nh, b.nh AS nh_l1
  FROM (SELECT DISTINCT f, type, q_idx, eqv, nh FROM hfx) a
  JOIN (SELECT DISTINCT f, q_idx, nh FROM hfx) b ON b.f = a.f AND b.q_idx = a.q_idx - 1
  WHERE a.nh BETWEEN 20 AND 900 AND b.nh BETWEEN 20 AND 900 AND a.q_idx >= 2005 * 4 + 1")
cfx <- flow_counts(con, "fqfx")
fl("X01", "Fixed top-1,000 universe: institution-quarters with 20-900 universe holdings at q and q-1, 2005-2023",
   cfx$n_f, cfx$n_fq)
db_exec(con, sprintf("COPY (SELECT * FROM fqfx) TO '%s' (FORMAT parquet)", P("f13fix_fq.parquet")))
db_exec(con, sprintf("
  COPY (
  SELECT h.f, h.type, h.q_idx, h.k, h.mv, h.eqv, h.nh, ln(h.mv / h.eqv) AS y_ky,
         s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta, z.tot_aum_k,
         ln(greatest(z.tot_aum_k - h.eqv / h.nh, 1e-6)) AS iv_lme_ky
  FROM hfx h JOIN sq s ON s.k = h.k AND s.q_idx = h.q_idx JOIN zfx z ON z.k = h.k AND z.q_idx = h.q_idx
  WHERE h.nh BETWEEN 20 AND 900
  ) TO '%s' (FORMAT parquet)", P("f13fix_holdings.parquet")))

dir_fx <- P("f13fix_panel")
if (dir.exists(dir_fx)) unlink(dir_fx, recursive = TRUE)
dir.create(dir_fx)
totx <- list()
for (tp in sort(by_type$type)) {
  cat(sprintf("[%.1f min] fixed-universe grid, type %d\n", (proc.time()[3] - t0) / 60, tp))
  out_tp <- file.path(dir_fx, sprintf("type=%d", tp))
  dir.create(out_tp)
  db_exec(con, sprintf("
    COPY (
    WITH fb AS (SELECT * FROM fqfx WHERE type = %d),
    g AS (
      SELECT fb.f, fb.q_idx, u.k, fb.eqv, fb.nh,
             CASE WHEN h1.k IS NOT NULL THEN 1 ELSE 0 END AS D,
             CASE WHEN h0.k IS NOT NULL THEN 1 ELSE 0 END AS D_l1,
             coalesce(h1.mv, 0.0) AS mv,
             s.lme, s.lbe, s.op, s.inv, s.dbe, s.beta,
             ln(greatest(coalesce(z.tot_aum_k, 1.0) - CASE WHEN h1.k IS NOT NULL THEN fb.eqv / fb.nh ELSE 0.0 END, 1e-6)) AS iv_lme_ky
      FROM fb JOIN fix_u u ON u.q_idx = fb.q_idx
      JOIN sq s ON s.k = u.k AND s.q_idx = u.q_idx
      LEFT JOIN zfx z ON z.k = u.k AND z.q_idx = u.q_idx
      LEFT JOIN hfx h1 ON h1.f = fb.f AND h1.q_idx = fb.q_idx     AND h1.k = u.k
      LEFT JOIN hall h0 ON h0.f = fb.f AND h0.q_idx = fb.q_idx - 1 AND h0.k = u.k),
    w AS (
      SELECT g.*,
        count(*) OVER (PARTITION BY f, q_idx) AS N_u,
        avg(lme)  FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS blme,
        avg(lbe)  FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS blbe,
        avg(op)   FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS bop,
        avg(beta) FILTER (WHERE D_l1 = 1) OVER (PARTITION BY f, q_idx) AS bbeta,
        count(*) FILTER (WHERE D = 0 AND D_l1 = 0) OVER (PARTITION BY f, q_idx) AS n_00,
        row_number() OVER (PARTITION BY f, q_idx, D, D_l1 ORDER BY hash(f, q_idx, k, 777)) AS rn_cell
      FROM g)
    SELECT f, q_idx, k, eqv, nh, nh_l1, D, D_l1, mv, lme, lbe, op, inv, dbe, beta, iv_lme_ky,
           N_u, blme, blbe, bop, bbeta, n_00,
           CASE WHEN D = 1 OR D_l1 = 1 OR rn_cell <= %d THEN 1 ELSE 0 END AS cb_keep,
           CASE WHEN D = 0 AND D_l1 = 0 AND n_00 > %d THEN n_00 / %d.0 ELSE 1.0 END AS ipw,
           CASE WHEN q_idx <= %d THEN 1 ELSE 0 END AS is_train
    FROM (SELECT w.*, sum(D_l1) OVER (PARTITION BY f, q_idx) AS nh_l1 FROM w) w2 WHERE blme IS NOT NULL
    ) TO '%s' (FORMAT parquet, PER_THREAD_OUTPUT true)",
    tp, N00_KEEP, N00_KEEP, N00_KEEP, 2016L * 4L + 4L, out_tp))
  ct <- flow_counts(con, sprintf("read_parquet('%s/*.parquet')", out_tp))
  nm <- by_type[type == tp, type_name]
  fl(sprintf("X02_t%d", tp), sprintf("Fixed top-1,000 grid 2005-2023, type %d %s", tp, nm),
     ct$n_f, ct$n_fq, ct$n_rows)
  totx[[length(totx) + 1L]] <- ct
}
totx <- rbindlist(totx)
fl("X02", "Fixed top-1,000 grid 2005-2023, all types", sum(totx$n_f), sum(totx$n_fq), sum(totx$n_rows))

dbDisconnect(con, shutdown = TRUE)
file.remove(dbfile)
cat(sprintf("B02_13f_panels.R finished in %.1f min.\n", (proc.time()[3] - t0) / 60))
