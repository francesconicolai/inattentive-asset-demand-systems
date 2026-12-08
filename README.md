# Inattentive Asset Demand Systems: replication package

Authors: Francesco Nicolai (BI Norwegian Business School) and Simona Risteska (Warwick Business School).
Manuscript: `paper/Inattentive_Asset_Demand_Systems.tex` and `.pdf` (compile with
`pdflatex` twice in `paper/`; it needs the bundled `chadstyle.sty` and the figures in
`paper/figures/`; the bibliography is inline).

This package replaces the package of 4 December 2026. It rebuilds the data layer from
the raw sources and reproduces every table, figure and number of the paper on the
full samples:

- Mutual funds: every active US domestic equity fund that passes the eligibility
  filters (index funds removed with the Sammon-Shim passive screen); no fund sampling.
- 13F: every typed institution (Banks, Insurers, Investment advisors, Mutual-fund
  filers, Pension funds, Other); index-like institutions removed with a holdings band;
  no institution sampling.
- US common stocks only; no caps on the number of funds, institutions or stocks.

Row subsampling is used only where a script says so: the builders keep a
choice-based subsample of non-entrant rows in the training panels, with inverse
probability weights (`cb_keep`, `ipw`), and the `S76` and `T15` cutoff-units logits
use all held rows plus a 10% random draw of unheld rows. The holdout panel (2017-2023)
is never subsampled for evaluation.

## 1. How to run

```
Rscript code/run_all.R --dry-run        # list the steps
Rscript code/run_all.R                  # everything, in order
Rscript code/run_all.R section4         # one stage
Rscript code/run_all.R T07_oos_hybrid   # one script
```

Run from the package root, or set `AAD_PROJ` to it. Each step runs in a fresh
`Rscript` process, writes `logs/<step>.log`, and the run stops at the first failure.
`logs/run_all_timing.csv` records the minutes per step.

| Stage | Scripts | Content |
| --- | --- | --- |
| `upstream` | `U01`-`U08` (incl. `U06b`, `U06c`) | Raw WRDS + Bushee public classification to base holdings, cash-merger, IV & KY19 tables (into `IIA_WORK`) |
| `build` | `B01`-`B07` | Data layer (see section 3) |
| `section4` | `T02_ex1`, `T04_ex2`, `T05_ex3`, `T14_revealed_waking`, `T11_core_rob` | Non-price evidence |
| `section5` | `T06_prop4`, `F02_visibility_bias`, `T07_oos_hybrid`, `S47_exact_cutoff_mf`, `A_cutoff_checks`, `A_trade_tol`, `T12_mc`, `T08_13f_m4`, `T13_params`, `S73_trigger_mu` | Two-stage estimation |
| `section6` | `T09_cf1`, `T10_cf2`, `F03_horizon_mult`, `S62_absorption` | Counterfactuals |
| `appendix` | `T15_sue_symmetry`, `S70_sym_fit`, `S71_sym_held_unheld`, `S72_model_pair_asym`, `S75_portfolio_sym`, `S76_cutoff_units_sym`, `S76_dist_split` | Non-price SUE and price-based symmetry tests |
| `theory` | `code/theory/00b_verify_theory_props.py` | Numerical checks of the propositions |
| `figures` | (internal) | Copies Figures 1-2 to `paper/figures/` |

## 2. Paths and requirements

All paths come from environment variables read by `code/00_config.R`:

| Variable | Default | Content |
| --- | --- | --- |
| `AAD_PROJ` | working directory | package root |
| `AAD_WORK` | `<root>/work` | built panels (`build/`, about 24 GB) and estimates (`results/`) |
| `IIA_WORK` | `<root>/upstream/iia_work` | upstream holdings, cash-merger & KY19 base tables built by `upstream` (`U01`-`U08`) |
| `AAD_WRDS` | `<root>/wrds` | local Parquet mirror of the WRDS tables (`<schema>/<table>/*.parquet`), read only |
| `AAD_BUSHEE` | `<root>/external/bushee/iiclass.dat` | Brian Bushee's public 1981-2025 13F institutional investor classification file (bundled, or download from `https://bjbushee.github.io/iiclassifications/iiclass.dat`) |
| `AAD_PYTHON` | `python` | Python for the theory checks |

Software: R 4.5.3 with `data.table`, `arrow`, `duckdb`, `DBI`, `fixest`, `Rcpp`,
`Matrix`, `MASS`, `tidyselect`, `ggplot2`, `ggrepel`, `patchwork`, `scales`,
`ragg`; a C++ compiler for `Rcpp` (Rtools on Windows);
Python 3.11+ with `numpy` and `scipy`. Reference machine: Windows 11, Intel Core
i9-13900H (20 threads), 96 GB RAM. DuckDB uses up to 40 GB and 12 threads
(`code/00_config.R`).

Run time on the reference machine, measured on a full end-to-end data-editor run from
empty `IIA_WORK` and `AAD_WORK` directories (Dec 7-8, 2026; `logs/run_all_timing.csv`):
21.0 hours across all 45 steps (19.0 min for `upstream` `U01`-`U08`, 5.5 min for `build`
`B01`-`B07`, and 20.6 hours for analysis, theory checks, and figures). The long steps are
`T13_params` (13F recent-holdings M4 and M1-Rich, 12.7 h), `T08_13f_m4` (13F exact-cutoff
M4 for six institution types, 3.8 h), `S71_sym_held_unheld` (1.6 h), `T07_oos_hybrid`
(44 min), `S47_exact_cutoff_mf` (28 min), `T06_prop4` (16 min), `S73_trigger_mu` (12 min),
`A_trade_tol` (11 min), and `S76_dist_split` (10 min); every other step takes under 10 minutes.

Reproducibility check: the outputs of this run were compared with the authors' working
outputs. The DuckDB build aggregates in parallel, so a rebuild differs from the original
panels by floating-point noise of about 1e-11 in a few averaged columns; keys, weights and
raw characteristics are identical. The analysis scripts sort their inputs by key and break
ties by stock id, so this noise cannot change any discrete choice. All other outputs are
bit-identical or agree to about 1e-7. Every fit reaches max gradient below 2e-6 (the headline M4 fit 6e-8), and the
log-likelihoods agree to six decimals. The 13F appendix fits (`T13_params`) finish with a
Newton step on the analytic gradient (max gradient below 1e-12; for `U_11q` pensions only
the sum of the entry intercept and switching cost `s` is identified, so do not quote `s`
for `U_11q` pensions), so they reproduce to
machine precision. `A_cutoff_checks` polishes its linear-cutoff refit the same way and
rounds the linear-cutoff parameters it reads to six decimals before its exact top-K
simulation, so the rebuild noise cannot swap boundary ranks; its outputs agree within
3e-5 relative. Every number in the paper is reproduced at its printed precision.

## 3. Data

The raw data come exclusively from WRDS (licensed, not redistributed) and one public
dataset (Brian Bushee's Institutional Investor Classification Data, 1981-2025, freely
hosted at `https://bjbushee.github.io/iiclassifications/iiclass.dat` and bundled in
`external/bushee/iiclass.dat`). No Koijen & Yogo `.dta` files are required: both the
counterfactual-AUM market-equity instrument (`U06b_ky19_iv`) and the 6-class 13F
institution-type panel (`U06c_bushee_manager`) are built from WRDS and Bushee's public
file. Place each WRDS table as Parquet files under `AAD_WRDS/<schema>/<table>/*.parquet`:

| Source | Exact `AAD_WRDS` paths (`<schema>/<table>/*.parquet`) |
| --- | --- |
| CRSP Mutual Fund Database | `crsp_q_mutualfunds`: `holdings`, `crsp_portno_map`, `fund_summary2`, `monthly_tna_ret_nav`, `fund_names` |
| Thomson-Reuters (LSEG) 13F & S12 | `tr_13f`: `s34`, `s34type1`; `tr_mutualfunds`: `s12type5` |
| CRSP stocks & indexes | `crsp_a_stock`: `msf`, `msenames`, `msedelist`; `crsp_a_indexes`: `dsp500list` |
| CRSP-Compustat link & Compustat | `crsp_a_ccm`: `ccmxpf_lnkhist`; `comp_na_daily_all`: `funda`, `fundq`, `idxcst_his` |
| SDC Mergers and Acquisitions | `tr_sdc_ma`: `wrds_ma_details` (100%-cash acquisitions) |
| IBES & CRSP-IBES link | `tr_ibes`: `statsum_epsus`; `wrdsapps_link_crsp_ibes`: `ibcrsphist` |

Public external source (set `AAD_BUSHEE`, default `<root>/external/bushee/iiclass.dat`):

| Source | Required file | Used for |
| --- | --- | --- |
| Brian Bushee Institutional Investor Classification Data (1981-2025) | `iiclass.dat` (`https://bjbushee.github.io/iiclassifications/iiclass.dat`) | Cleaned 6-type 13F institution classification (`U06c_bushee_manager`, combined with WRDS `tr_mutualfunds/s12type5` for mutual-fund families) |

The package is completely self-contained from WRDS and Bushee's public file alone: the `upstream` stage (`code/upstream/U01`-`U08`, including `U06b_ky19_iv` and `U06c_bushee_manager`) builds all base holdings, cash-merger event tables, merger-adjusted flows, stock characteristics/IV, 13F institution types, and KY19 replication inputs directly into `IIA_WORK` (`<root>/upstream/iia_work`). If you already have `IIA_WORK` populated, you can skip `upstream` and run `Rscript code/run_all.R build section4 section5 section6 appendix theory figures`.

Upstream steps (`code/upstream/`, written into `IIA_WORK`):

| Script | Output |
| --- | --- |
| `U01_events` | 100%-cash acquisition events (`events.csv`) |
| `U02_crsp_mf_panel` | cleaned CRSP mutual-fund holdings & event tables (`iia.duckdb`) |
| `U03_active_sample` | active mutual-fund sample, `fea`, `qfr`, `tna` (`iia.duckdb`, `ps.parquet`) |
| `U04_peer_benchmarks` | fund attributes & benchmarks (`fattr.parquet`, `fea.parquet`) |
| `U05_other_investors_13f_ky` | KY19-convention 13F holdings (`iia13f_ky.duckdb`) |
| `U06_merger_adjusted_flows` | merger-adjusted fund flows (`flows2.parquet`) |
| `U06b_ky19_iv` | pure-WRDS stock characteristics & counterfactual-AUM IV (`iv_ky19.parquet`) |
| `U06c_bushee_manager` | 6-type 13F manager classification from Bushee + `s12type5` (`mgr_bushee.parquet`) |
| `U07_ky19_replication_and_mf` | KY19 Panel A replication (`t_ky19_replication_and_mf.rds`) |
| `U08_ky19_twostage_13f_full` | residual household GMM slope (`t_ky19_twostage_13f_full.rds`) |

Build steps (each appends its sample counts to `out/sample_flow.csv`):

| Script | Output |
| --- | --- |
| `B01_mf_panels` | mutual-fund universe, Stage-1 choice sets (all fund-quarters), Stage-2 panel, training/holdout split |
| `B02_13f_panels` | 13F universe by institution type, own-universe and fixed top-1,000 panels |
| `B03_ibes_stock_q` | stock-quarter analyst coverage |
| `B04_position_trades` | share changes of continuing positions (revealed waking) |
| `B05_flow_induced_trading` | fund flows and stock flow-induced trading (FIT) |
| `B06_position_triggers` | leave-own-fund-out FIT and abnormal returns of held positions |
| `B07_russell_rd` | predicted Russell 1000/2000 membership with banding |

## 4. Outputs

- `out/exhibits/<script>.csv` (and `.tex` body rows for tables): the exhibit.
- `out/exhibits/<script>_numbers.csv`: every number the paper quotes from that
  exhibit (`value`), with the value in the 4 December 2026 draft (`old_value`) and the
  place in the text (`note`). The old values are read from `reference/` (aggregate
  estimates of the previous draft only).
- `out/sample_flow.csv`: sample construction, step by step.
- `paper/figures/`: Figures 1 and 2.

## 5. Exhibit map

| Paper | Script(s) |
| --- | --- |
| Table 1 (predictions of the model classes) | analytical; `code/theory/00b_verify_theory_props.py` checks the propositions |
| Table 2 (incumbent exits and rival attractiveness) | `T02_ex1` |
| Table 3 (portfolio replacement around cash acquisitions) | `T04_ex2` |
| Table 4 (core versus peripheral reallocation, count-level IIA test) | `T05_ex3` |
| Section 4.5 (portfolio inertia: untouched positions, zero share changes) | `T14_revealed_waking` |
| Table 5 (single-stage and Stage-2 price slopes) | `T06_prop4` |
| Figure 1 (single-stage bias and visibility) | `F02_visibility_bias` |
| Table 6 (out-of-sample evaluation, mutual funds) | `T07_oos_hybrid`, `S47_exact_cutoff_mf`, `A_trade_tol` |
| Table 7 (13F two-stage estimates) | `T08_13f_m4` |
| Table 8 (S&P 500 band, visibility and passive-flow shocks) | `T09_cf1` |
| Table 9 (market elasticities and multipliers) | `T10_cf2`, `S62_absorption` |
| Figure 2 (price multipliers across horizons) | `F03_horizon_mult` |
| Table B.1 (earnings-surprise symmetry and busy-day distraction) | `T15_sue_symmetry` |
| Table B.2 (price-shock symmetry checks under FIT instruments) | `S76_cutoff_units_sym`, `S71_sym_held_unheld` |
| Table B.3 (core versus peripheral reallocation robustness) | `T11_core_rob` |
| Table B.4 (Monte Carlo validation) | `T12_mc` |
| Table B.5 (supplementary 13F Stage-1 and Stage-2 estimates) | `T13_params` |
