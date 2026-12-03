# Inattentive Asset Demand Systems - Replication Package

**Authors:** Francesco Nicolai (BI Norwegian Business School) and Simona Risteska (Warwick Business School)  
**Manuscript:** `paper/Inattentive_Asset_Demand_Systems.tex` (`paper/Inattentive_Asset_Demand_Systems.pdf`, 46 pages, December 2026)

This repository contains the replication package for every table (Tables 1--10 and Appendix Tables B.1--B.2), figure (Figures 1--3), exact numerical theory check, Monte Carlo simulation, sensitivity table, and empirical statistic in *Inattentive Asset Demand Systems*.

---

## 1. Overview and Instructions to Replicators

Empirical scripts are written in R (using DuckDB and `data.table` over Parquet files for joins, `fixest` for high-dimensional fixed-effect regressions and IV-PPML estimation, and `ggplot2` + `patchwork` for publication figures), with one standalone Python script (`code/00_theory/00b_verify_theory_props.py`) that verifies the analytical proofs numerically. A single master script (`code/run_all.R`) executes the full pipeline in seven modular stages from the repository root:

```bash
# Preview the complete execution plan without running anything
Rscript code/run_all.R --dry-run

# Full end-to-end replication (all stages)
Rscript code/run_all.R

# Run individual stages (add --skip-existing to resume after any step)
Rscript code/run_all.R --stage=theory           # Stage 0: Exact numerical theory checks (1 Python script)
Rscript code/run_all.R --stage=diagnostics      # Stage 1: Section 4 & Appendix Table B.1 (7 scripts)
Rscript code/run_all.R --stage=structural       # Stage 2: Section 5, IBES, SEs, selection & MC (15 scripts)
Rscript code/run_all.R --stage=counterfactuals  # Stage 3: Section 6, S&P 500 & sensitivity bounds (4 scripts)
Rscript code/run_all.R --stage=exhibits         # Stage 4: Figures 1-3 (3 scripts)
Rscript code/run_all.R --stage=verify           # Stage 5: Automated exact-match audit against manuscript
Rscript code/run_all.R --stage=paper            # Stage 6: Compile paper/Inattentive_Asset_Demand_Systems.pdf
```

All paths and compute settings are centralised in `code/00_config.R` and overridden via `.Rprofile` or OS environment variables. No other script contains hardcoded paths.

---

## 2. Data Availability and Provenance Statements

This paper uses proprietary institutional holdings, equity return, accounting, analyst-coverage, and M&A databases accessed via Wharton Research Data Services (WRDS). Because WRDS licence agreements prohibit redistribution of raw data, replicators must obtain institutional WRDS access to the tables listed below.

### Proprietary WRDS Datasets

| Dataset | WRDS Library & Tables |
| --- | --- |
| **CRSP Survivor-Bias-Free US Mutual Fund Database** | `crsp_q_mutualfunds/{holdings, crsp_portno_map, fund_summary2, monthly_tna_ret_nav, fund_names}` |
| **SEC Form 13F Institutional Holdings (LSEG s34)** | `tr_13f/{s34, s34type1}` |
| **CRSP US Stock & Compustat** | `crsp_a_stock/{msf, dsf, msedelist, msenames}`, `crsp_a_ccm/ccmxpf_lnkhist`, `comp_na_daily_all/funda` |
| **SDC Platinum M&A (100\%-Cash Acquisitions)** | `tr_sdc_ma/wrds_ma_details` |
| **IBES Summary History & IBES--CRSP Link** | `tr_ibes/statsum_epsus`, `wrdsapps_link_crsp_ibes/ibcrsphist` |

### Upstream Holdings Panels (`IIA_WORK`)
The pre-cleaned CRSP mutual fund holdings, Form 13F holdings (`iia13f_ky.duckdb`), cash-merger event panel (`iia.duckdb`, `ev.parquet`), and stock-characteristic panels (`demand_stock_q.parquet`, `kslot_stage2.parquet`, `kslot_stage1_cre.parquet`, `kslot_test_2017_2023.parquet`, `t_ky19_replication_and_mf.rds`) are read strictly read-only from `IIA_WORK`, produced by the Stage-1 data builder of our companion replication package (*Substitution in Equity Portfolios*, Nicolai and Risteska 2026). The IBES analyst-coverage panel (`ibes_stock_q.parquet`) is constructed directly from `WRDS_DIR` by `code/02_structural/07_ibes_analyst_coverage_tests.R`.

### Derived Outputs Included in `out/`
All 25 CSV files included in `out/` are non-confidential aggregate estimation summaries (regression coefficients, symmetry Wald statistics, style-level slopes, Monte Carlo recovery tables, and equilibrium counterfactual summaries); no security-level or fund-level proprietary observations are redistributed.

---

## 3. Computational Requirements

### Reference Computing Environment

| Component | Specification |
| --- | --- |
| Operating system | Microsoft Windows 11 Enterprise (`10.0.26200`) |
| CPU | 13th Gen Intel Core i9-13900H (14 cores, 20 logical threads) |
| Memory | 96 GB RAM (configurable via `AAD_DUCKDB_MEM`) |
| R runtime | R 4.5.3 (`2026-03-11 ucrt`) |
| R packages | `arrow`, `data.table`, `DBI`, `duckdb`, `fixest`, `ggplot2`, `patchwork`, `scales` |
| Python runtime | Python 3.11+ with `numpy` and `scipy` (Stage 0 theory verification only) |
| LaTeX | MiKTeX 24.1 (`pdflatex`) |

To install all required R packages:

```r
install.packages(c(
  "arrow", "data.table", "DBI", "duckdb",
  "fixest", "ggplot2", "patchwork", "scales"
))
```

### Path & Resource Configuration (`code/00_config.R`)

| Environment Variable | Default | Purpose |
| --- | --- | --- |
| `AAD_PROJ` | `getwd()` | Repository root |
| `AAD_WORK` | `./work` | Intermediate `.rds` and Parquet outputs for this paper |
| `IIA_WORK` | `./work_iia` | Read-only directory containing upstream holdings and merger panels |
| `AAD_WRDS` (or `IIA_WRDS`) | `./wrds` | Root directory of local WRDS Parquet mirror (for IBES tables) |
| `AAD_THREADS` | `8` | `fixest` and `data.table` thread count |
| `AAD_DUCKDB_THREADS` | `12` | DuckDB worker threads |
| `AAD_DUCKDB_MEM` | `40GB` | DuckDB memory limit |
| `AAD_DUCKDB_MAX_TEMP` | `25GiB` | DuckDB temp spill cap in `AAD_WORK/tmp` |

Note that `code/00_theory/00b_verify_theory_props.py`, `code/02_structural/03_montecarlo_validation.R`, `code/02_structural/24_m8_m4_montecarlo_repeated.R`, `code/02_structural/24b_m8_mc_check.R`, `code/04_exhibits/11_fig_symmetry_margins.R`, and `code/verify_paper_numbers.R` run completely standalone without WRDS or `IIA_WORK` access.

---

## 4. Complete Exhibit-to-Script Mapping

### Main Paper Tables and Figures

| Exhibit | Title | Producing Script(s) |
| --- | --- | --- |
| **Table 1** | Theoretical predictions across five classes of asset-demand models | Analytical summary (`code/00_theory/00b_verify_theory_props.py`) |
| **Table 2** | Incumbent exits and rival attractiveness | `code/01_diagnostics/01_approachA_asymmetry_and_limits.R`, `01b_refine_A2_A3_within_fund.R`, `01d_attention_cutoff_bands.R`, `20_m1_m2_m2minor_diagnostics.R` |
| **Table 3** | Multi-group cross-price symmetry tests at the extensive and intensive margins | `code/01_diagnostics/26c_symmetry_G5_G10_robustness.R` |
| **Figure 1** | Extensive-margin symmetry rejections versus intensive-margin symmetry across group partitions | `code/04_exhibits/11_fig_symmetry_margins.R` |
| **Table 4** | Portfolio replacement around 100\%-cash acquisitions by pre-deal stake size | `code/01_diagnostics/01_approachA_asymmetry_and_limits.R`, `20_m1_m2_m2minor_diagnostics.R` |
| **Table 5** | Core versus peripheral reallocation around 100\%-cash acquisitions | `code/01_diagnostics/01c_section44_fund_stylebox_2x2.R`, `20_m1_m2_m2minor_diagnostics.R` |
| **Table 6** | Single-stage and Stage-2 price slopes across mutual funds and Form 13F institutions | `code/02_structural/02_approachB_attentive_slot_model.R`, `02c_lit_robustness_checks.R`, `04_13f_scaling_prop4_and_m4.R`, `07_ibes_analyst_coverage_tests.R`, `07b_ibes_functional_form_robustness.R`, `17_m6_manager_level_iv_ppml.R`, `23_m8_stage2_selection_and_iv.R` |
| **Figure 2** | Single-stage price-slope bias and visibility across mutual fund styles | `code/04_exhibits/06_fig_visibility_bias.R` |
| **Table 7** | Out-of-sample evaluation of nested Stage-1 models on active mutual funds | `code/02_structural/02_approachB_attentive_slot_model.R`, `02b_adversarial_rich_m1_check.R`, `02c_lit_robustness_checks.R`, `07c_m4_ibes_table6.R`, `08_table6_clustered_ses_and_vuong.R`, `22_m3_c_ses_and_13f_m1rich.R` |
| **Table 8** | Hybrid attentive $K$-slot estimates across Form 13F investor types | `code/02_structural/04_13f_scaling_prop4_and_m4.R`, `09_attention_heterogeneity_validation.R`, `22_m3_c_ses_and_13f_m1rich.R` |
| **Table 9** | One-quarter price impact of visibility and passive-flow shocks in the S\&P 500 addition band | `code/03_counterfactuals/05_section6_counterfactuals.R`, `05b_cf_uncertainty_bootstrap.R`, `18b_m9_active_only_sp500.R` |
| **Table 10** | US equity market elasticities and price multipliers across horizons | `code/03_counterfactuals/05_section6_counterfactuals.R`, `05b_cf_uncertainty_bootstrap.R`, `19b_m7_m8_sensitivity_table9.R`, `02_structural/09_attention_heterogeneity_validation.R` |
| **Figure 3** | Market-clearing price multipliers across horizons | `code/04_exhibits/10_fig_counterfactuals.R` |

### Appendix Tables

| Exhibit | Title | Producing Script(s) |
| --- | --- | --- |
| **Table B.1** | Robustness of core versus peripheral reallocation to alternative style distances and cutoffs | `code/01_diagnostics/01e_core_periph_robustness.R` |
| **Table B.2** | Monte Carlo validation under exact $K_f$-rank selection | `code/02_structural/03_montecarlo_validation.R`, `24_m8_m4_montecarlo_repeated.R`, `24b_m8_mc_check.R` |
| **Appendix B.2** | Menu-size monotonicity and coarse style-box checks | `code/02_structural/02c_lit_robustness_checks.R`, `01_diagnostics/01c_section44_fund_stylebox_2x2.R` |

---

## 5. Directory Layout

```text
replication_package/
|-- README.md                                  # Replication guide (this file)
|-- .gitignore                                 # Excludes work/, wrds/, logs/, .Rprofile, LaTeX aux
|-- paper/
|   |-- Inattentive_Asset_Demand_Systems.tex   # Main manuscript + Appendices A-B
|   |-- Inattentive_Asset_Demand_Systems.pdf   # Compiled manuscript (46 pages)
|   |-- chadstyle.sty, aernobold.bst, aernobold.sty
|   `-- figures/                               # Figures 1-3 (generated by Stage 4)
|-- out/                                       # 25 non-confidential aggregate summary CSVs
`-- code/
    |-- 00_config.R                            # Central portable paths & DuckDB helpers
    |-- run_all.R                              # Master runner (--stage=... --dry-run --skip-existing)
    |-- verify_paper_numbers.R                 # Automated exact-match audit of manuscript vs out/*.csv
    |-- lib/
    |   `-- paperfig.R                         # Publication figure theme (Okabe-Ito palette)
    |-- 00_theory/                             # Stage 0: Numerical verification of proofs (1 script)
    |-- 01_diagnostics/                        # Stage 1: Model-free & symmetry tests (7 scripts)
    |-- 02_structural/                         # Stage 2: Structural estimation, IBES, SEs, MC (15 scripts)
    |-- 03_counterfactuals/                    # Stage 3: Equilibrium counterfactuals & bounds (4 scripts)
    `-- 04_exhibits/                           # Stage 4: Figures 1-3 (3 scripts)
```
