# Replication Package: Inattentive Asset Demand Systems

**Authors:** Francesco Nicolai and Simona Risteska  
**Manuscript:** `paper/Inattentive_Asset_Demand_Systems.tex` (compile with `pdflatex` twice in `paper/`)

## 1. Data Inputs

1. **WRDS tables** stored as Parquet files under `AAD_WRDS/<schema>/<table>/*.parquet`:
   - `crsp_q_mutualfunds`: `holdings`, `crsp_portno_map`, `fund_summary2`, `monthly_tna_ret_nav`, `fund_names`
   - `tr_13f`: `s34`, `s34type1`
   - `tr_mutualfunds`: `s12type5`
   - `crsp_a_stock`: `msf`, `msenames`, `msedelist`
   - `crsp_a_indexes`: `dsp500list`
   - `crsp_a_ccm`: `ccmxpf_lnkhist`
   - `comp_na_daily_all`: `funda`, `fundq`, `idxcst_his`
   - `tr_sdc_ma`: `wrds_ma_details`
   - `tr_ibes`: `statsum_epsus`
   - `wrdsapps_link_crsp_ibes`: `ibcrsphist`

2. **Brian Bushee Institutional Investor Classification Data (1981-2025):** `iiclass.dat` from `https://bjbushee.github.io/iiclassifications/iiclass.dat` (bundled in `external/bushee/iiclass.dat`).

## 2. Requirements

- **R 4.5.3:** `data.table`, `arrow`, `duckdb`, `DBI`, `fixest`, `Rcpp`, `Matrix`, `MASS`, `tidyselect`, `ggplot2`, `ggrepel`, `patchwork`, `scales`, `ragg`, and a C++ compiler (Rtools on Windows).
- **Python 3.11+:** `numpy`, `scipy`.
- **Compute:** Tested on Windows 11, 20 threads, 96 GB RAM (DuckDB defaults to 12 threads and 40 GB RAM in `code/00_config.R`), ~50 GB free disk space. Full 45-step runtime: 21.0 hours (`logs/run_all_timing.csv`).

## 3. Environment Variables

| Variable | Default | Purpose |
| --- | --- | --- |
| `AAD_PROJ` | working directory | Package root |
| `AAD_WRDS` | `<root>/wrds` | Local WRDS Parquet root |
| `AAD_BUSHEE` | `<root>/external/bushee/iiclass.dat` | Bushee `iiclass.dat` path |
| `IIA_WORK` | `<root>/upstream/iia_work` | Output directory for `upstream` (`U01`-`U08`) |
| `AAD_WORK` | `<root>/work` | Output directory for `build` panels and `results/` |
| `AAD_PYTHON` | `python` | Python executable |

## 4. How to Run

From the package root:

```bash
Rscript code/run_all.R --dry-run        # list all 45 steps
Rscript code/run_all.R                  # run the full pipeline
Rscript code/run_all.R section4         # run one stage
Rscript code/run_all.R T07_oos_hybrid   # run one script
```

Each step runs in a fresh process, logs to `logs/<step>.log`, and stops on error. Stages in order:

- `upstream`: `U01_events`, `U02_crsp_mf_panel`, `U03_active_sample`, `U04_peer_benchmarks`, `U05_other_investors_13f_ky`, `U06_merger_adjusted_flows`, `U06b_ky19_iv`, `U06c_bushee_manager`, `U07_ky19_replication_and_mf`, `U08_ky19_twostage_13f_full`
- `build`: `B01_mf_panels`, `B02_13f_panels`, `B03_ibes_stock_q`, `B04_position_trades`, `B05_flow_induced_trading`, `B06_position_triggers`, `B07_russell_rd`
- `section4`: `T02_ex1`, `T04_ex2`, `T05_ex3`, `T14_revealed_waking`, `T16_default_passivity`, `T11_core_rob`
- `section5`: `T06_prop4`, `F02_visibility_bias`, `T07_oos_hybrid`, `S47_exact_cutoff_mf`, `A_cutoff_checks`, `A_trade_tol`, `T12_mc`, `T08_13f_m4`, `T13_params`, `S73_trigger_mu`
- `section6`: `T09_cf1`, `T10_cf2`, `F03_horizon_mult`, `S62_absorption`
- `appendix`: `T15_sue_symmetry`, `T17_dhj_pairwise`, `S70_sym_fit`, `S71_sym_held_unheld`, `S72_model_pair_asym`, `S75_portfolio_sym`, `S76_cutoff_units_sym`, `S76_dist_split`
- `theory`: `code/theory/00b_verify_theory_props.py`
- `figures`: copies Figures 1 and 2 to `paper/figures/`

## 5. Exhibit Map

Outputs are written to `out/exhibits/` (`.csv`, `.tex`, `*_numbers.csv`), `out/sample_flow.csv`, and `paper/figures/`.

| Exhibit | Script(s) | Output(s) |
| --- | --- | --- |
| Table 1 | `00b_verify_theory_props.py` | `logs/00b_verify_theory_props.log` |
| Table 2 | `T02_ex1.R` | `out/exhibits/T02_ex1.{csv,tex}` |
| Table 3 | `T04_ex2.R` | `out/exhibits/T04_ex2.{csv,tex}` |
| Table 4 | `T05_ex3.R` | `out/exhibits/T05_ex3.{csv,tex}` |
| Table 5 / Section 4.4 | `T14_revealed_waking.R`, `T16_default_passivity.R` | `out/exhibits/T14_revealed_waking.csv`, `T16_default_passivity.csv` |
| Table 6 | `T06_prop4.R` | `out/exhibits/T06_prop4.csv` |
| Figure 1 | `F02_visibility_bias.R` | `paper/figures/fig_visibility_bias.{pdf,png}` |
| Table 7 | `T07_oos_hybrid.R`, `S47_exact_cutoff_mf.R`, `A_trade_tol.R` | `out/exhibits/T07_oos_hybrid.{csv,tex}`, `S47_exact_cutoff_mf.csv` |
| Table 8 | `T08_13f_m4.R` | `out/exhibits/T08_13f_m4.{csv,tex}` |
| Table 9 | `T09_cf1.R` | `out/exhibits/T09_cf1.{csv,tex}` |
| Table 10 | `T10_cf2.R`, `S62_absorption.R` | `out/exhibits/T10_cf2.{csv,tex}`, `S62_absorption.csv` |
| Figure 2 | `F03_horizon_mult.R` | `paper/figures/fig_counterfactuals.{pdf,png}` |
| Table B.1 | `T15_sue_symmetry.R` | `out/exhibits/T15_sue_symmetry.{csv,tex}` |
| Table B.2 | `S76_cutoff_units_sym.R`, `S71_sym_held_unheld.R` | `out/exhibits/S76_cutoff_units_sym.csv`, `S71_sym_held_unheld.csv` |
| Table B.3 | `T11_core_rob.R` | `out/exhibits/T11_core_rob.{csv,tex}` |
| Table B.4 | `T12_mc.R` | `out/exhibits/T12_mc_*.csv` |
| Table B.5 | `T13_params.R` | `out/exhibits/T13_params.{csv,tex}` |
| Table B.6 | `T17_dhj_pairwise.R` | `out/exhibits/T17_dhj_pairwise.csv` |
