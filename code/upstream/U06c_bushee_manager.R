# ==============================================================================
# Inattentive Asset Demand Systems - Upstream Step U06c
# File: code/upstream/U06c_bushee_manager.R
# Purpose: Build 13F institutional investor type panel (1981-2023) from Brian
#   Bushee's public Institutional Investor Classification Data (iiclass.dat,
#   https://bjbushee.github.io/iiclassifications/) and WRDS Thomson-Reuters
#   s34type1 + s12type5, replacing Koijen & Yogo's (2019) Manager.dta.
#   Mapping to the six institutional classes:
#     1 = Banks         (Bushee BNK)
#     2 = Insurers      (Bushee INS)
#     3 = InvAdvisors   (Bushee IIA, not a mutual-fund family in s12type5)
#     4 = MutualFunds   (Bushee INV, or IIA/Other matched to WRDS s12type5 on
#                        (mgrno, substr(mgrname, 1, 19)) within (mgrno, mc))
#     5 = Pensions      (Bushee CPS, PPS)
#     6 = Other         (Bushee UFE, MSC, not in s12type5)
# Inputs (read-only):
#   - AAD_BUSHEE (default <root>/external/bushee/iiclass.dat)
#   - {WRDS}/tr_13f/s34type1/*.parquet
#   - {WRDS}/tr_mutualfunds/s12type5/*.parquet
# Output:
#   - IIA_WORK/mgr_bushee.parquet (fdate, fq, mgrno, mgrid, type, type_name)
# ==============================================================================
source(file.path(Sys.getenv("AAD_PROJ", "."), "code", "upstream", "00_upstream_config.R"))
suppressMessages({ library(duckdb); library(DBI); library(data.table); library(arrow) })

t0 <- proc.time()[3]
BUSHEE_FILE <- Sys.getenv("AAD_BUSHEE", file.path(AAD_ROOT_, "external", "bushee", "iiclass.dat"))
if (!file.exists(BUSHEE_FILE)) {
  stop("Brian Bushee classification file not found: ", BUSHEE_FILE,
       "\nDownload iiclass.dat from https://bjbushee.github.io/iiclassifications/iiclass.dat and set AAD_BUSHEE.")
}

cat("=== U06c: Building 13F manager types from Bushee (1981-2025) + WRDS s12type5 ===\n")

# 1. Read Bushee iiclass.dat (columns 1-5: mgrno, mc, pky, yr, typ)
b <- fread(BUSHEE_FILE, header = FALSE, select = 1:5,
           col.names = c("mgrno", "mc", "pky", "yr", "typ"))
b[, `:=`(mgrno = as.integer(mgrno), mc = as.integer(mc), yr = as.integer(yr),
         typ = trimws(as.character(typ)))]
b <- unique(b, by = c("mgrno", "yr"))

# 2. Load WRDS s34type1 (quarterly mgrno + mgrname) and s12type5 (mutual-fund families)
con <- db_connect()
s1 <- db_query(con, "
  SELECT mgrno::INT AS mgrno,
         CAST(rdate AS DATE) AS fdate,
         year(rdate)::INT AS yr,
         (year(rdate) - 1960) * 4 + (month(rdate) // 3 - 1) AS fq,
         upper(trim(substr(min(mgrname), 1, 19))) AS mgrco,
         upper(trim(min(mgrname))) AS mgrname
  FROM read_parquet('{WRDS}/tr_13f/s34type1/*.parquet')
  WHERE fdate = rdate AND year(rdate) BETWEEN 1980 AND 2023
  GROUP BY 1, 2, 3, 4
")
s5 <- db_query(con, "
  SELECT DISTINCT mgrcocd::INT AS mgrno, upper(trim(mgrco)) AS mgrco
  FROM read_parquet('{WRDS}/tr_mutualfunds/s12type5/*.parquet')
  WHERE mgrcocd IS NOT NULL AND mgrco IS NOT NULL
")
dbDisconnect(con, shutdown = TRUE)

# Construct KY19-style mgrid (increments on >2-quarter gap + name change)
setorder(s1, mgrno, fq)
s1[, change := as.integer(!is.na(shift(fq)) & (fq > shift(fq) + 2L) & (mgrname != shift(mgrname))), by = mgrno]
s1[is.na(change), change := 0L]
s1[, mgrid := cumsum(change), by = mgrno]

# Match mutual-fund families via (mgrno, mgrco) in s12type5 (KY19 Manager.do rule)
s5[, is_mf := 1L]
s1 <- merge(s1, s5, by = c("mgrno", "mgrco"), all.x = TRUE)
s1[is.na(is_mf), is_mf := 0L]
s1[, is_mf := max(is_mf), by = .(mgrno, mgrid)]

# Merge Bushee annual classification onto quarterly s34type1
mgr <- merge(s1[, .(fdate, fq, yr, mgrno, mgrid, is_mf)],
             b[, .(mgrno, yr, typ)], by = c("mgrno", "yr"), all.x = TRUE)

# For boundary quarters (e.g. 1980 before Bushee starts in 1981), carry modal typ within (mgrno, mgrid)
typ_mode <- mgr[!is.na(typ), .N, by = .(mgrno, mgrid, typ)][order(-N, typ), .SD[1], by = .(mgrno, mgrid)]
mgr[typ_mode, typ_fill := i.typ, on = .(mgrno, mgrid)]
mgr[is.na(typ), typ := typ_fill]
mgr <- mgr[!is.na(typ)]

# Map to 6 institutional classes
mgr[, type := fcase(
  typ == "BNK", 1L,
  typ == "INS", 2L,
  typ == "IIA", 3L,
  typ == "INV", 4L,
  typ %in% c("CPS", "PPS"), 5L,
  default = 6L
)]
mgr[type %in% c(3L, 6L) & is_mf == 1L, type := 4L]

TYPE_LABELS <- c("Banks", "Insurers", "InvAdvisors", "MutualFunds", "Pensions", "Other")
mgr[, type_name := TYPE_LABELS[type]]
mgr <- mgr[, .(fdate, fq = as.integer(fq), mgrno = as.integer(mgrno),
               mgrid = as.integer(mgrid), type = as.integer(type), type_name)]
setorder(mgr, mgrno, fq)

cat("Manager-quarters by type (1980-2023):\n")
print(mgr[, .(n_mq = .N, n_mgr = uniqueN(mgrno)), by = .(type, type_name)][order(type)])
write_parquet(mgr, p_work("mgr_bushee.parquet"))
cat(sprintf("Saved %s (%s rows, %.1fs)\n",
            p_work("mgr_bushee.parquet"), format(nrow(mgr), big.mark = ","), proc.time()[3] - t0))
