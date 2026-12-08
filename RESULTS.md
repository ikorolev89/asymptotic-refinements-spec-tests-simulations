# Exhibit-to-code map

Numbers refer to the manuscript and supplement in `provenance/manuscript-version.json`. Stable labels and exact input paths are in `provenance/exhibits.csv`. The public archive includes the simulation exhibits; the main paper's Table 1 summarizes theory and does not require simulation code.

All 38 current LaTeX inputs are regenerated and compared by `reproduce.py tables`. The corresponding figures are rebuilt by `reproduce.py figures`. The input manifest lists the specific saved files consumed by this route. Rebuilding a table from saved results verifies aggregation and presentation; it does not repeat the original Monte Carlo experiment.

| Exhibits | Saved source runs | Producing code in `Simulations/2026/` |
| --- | --- | --- |
| Main Tables 2-3; supplement Tables S.7-S.12 and Figures S.6-S.7 | `conference_production_qr_v1_local_20261007`, `conference_quadratic_qr_v1_local_20261007`, and the two `conference_timing*qr_v1_local_20261007` runs | `run_conference_bootstrap.R`, `summarize_conference_bootstrap.R`, `build_conference_paper_inputs.R` |
| Main Table 4; supplement Tables S.5, S.19-S.20 and Figures S.1, S.11 | `decomposition_main_nls_het_20260929_n{100,400}_het_dh0p5_tun_base`; `decomposition_quadratic_round_20260930_n{100,400}_het_dh0p5_tun_base` | `run_decomposition.R`, `build_decomposition_paper_inputs.R` |
| Main Figures 1-3; supplement Figures S.3-S.5 | `stage2_final_hc1_h0p1_g0p3_n{100,400}_het_dh0p5_tun_base` | `functions.R`, `build_compact_nls_figures.R`, `build_paper_inputs.R` |
| Supplement Tables S.1-S.4 | `baseline_fast_qr_v1_local_20261007` | `run_baseline_fast.R`, `make_baseline_fast_output.R` |
| Supplement Tables S.6, S.17-S.18 and Figures S.2, S.10 | `ellison_ellison_main_20260930`, `ellison_ellison_J5_20260930` | `run_ellison_ellison.R`, `build_ellison_ellison_paper_inputs.R` |
| Supplement Tables S.13-S.16 | `hc_sensitivity_main_20261008` | `run_hc_sensitivity.R`, `verify_hc_sensitivity.R`, `make_hc_sensitivity_output.R` |
| Supplement Figures S.8-S.9 | The six `stage2_final_hc1_h0p1_g0p3_n{100,400}_het_dh0p5_tun_{base,klow_hhigh,khigh_hlow}` runs | `analyze_size_adjusted_power.R` applies leave-pair-out Monte Carlo size adjustment to saved H0/H1 statistics |
| Supplement Tables S.21-S.24 | `bootstrap_multiplier_dual_hc1_{ols_hom,nls_het}_n100_n400_h0h1_M1000_B399` | `run_bootstrap_unified.R`, `build_paper_inputs.R` |
| Main Table 5; supplement Tables S.25-S.30 | `ee_kernel_univariate_20261013`, `matched_kernel_20261014`, `kernel_calibrated_n400_20261129` | `run_ee_growing_kernel.R`, `run_matched_kernel.R`, `run_kernel_calibrated_n400.R`, matching `make_*_output` scripts, `build_et_growing_paper_inputs.py` |
| Main Table 6 | `nonnested_series_larger_k_20261013`, `controlled_overlap_larger_k_20261013` | `run_nonnested_series.R`, `run_controlled_overlap.R`, their output scripts, `build_et_growing_paper_inputs.py` |
| Main Table 7; homoskedastic rows of supplement Table S.31 | `ee_series_additive_20261013` (parent `additive_dimension_larger_k_20261013`) | `run_additive_dimension.R`, `run_ee_growing_kernel.R`, their output scripts, `build_et_growing_paper_inputs.py` |
| Main Table 8; heteroskedastic rows of supplement Table S.31 and Table S.32 | `growing_het_univariate_20261013`, `growing_het_additive_capped_20261128`, `growing_het_kernel_calibrated_20261201` | `run_growing_heteroskedastic.R`, `run_het_kernel_calibrated.R`, `make_growing_heteroskedastic_output.R`, `build_et_growing_paper_inputs.py` |

`build_paper_inputs.R` also generates some historical table files not included in the current paper. Its small additional summary dependencies are supplied to preserve the original builder without changing its calculations. The exact-comparison step checks only the 38 currently referenced inputs.

## Fresh-run order

`production.py nls` runs both paired full-bootstrap means, separate serial timings, the fast/intermediate tuning grid, and HC sensitivity, then builds their exhibits. The timing-only larger-n experiments remain separate from the size and power comparisons.

`production.py growing` runs the nonnested, controlled-overlap, and additive parent experiments before the E&E extensions. It then calibrates and evaluates matched bandwidths, freezes the n=400 calibration, runs the heteroskedastic designs, and evaluates the calibrated heteroskedastic kernel. This preserves the explicit parent-sample checks in the original code. The reporting stages finish by constructing the current growing-dimensional tables.

`production.py diagnostics` runs the decomposition, linear E&E comparisons, historical NLS design grid, and two multiplier comparisons with the current shared numerical code. `run_archived_designs.R` reads only design parameters from the 24 archived NLS inputs and simulates new statistics. The original older NLS statistics remain available through the exhibit-reconstruction route. The diagnostic launcher produces the two multiplier summary CSVs; their LaTeX formatter is the final block of `build_paper_inputs.R`, which also expects the historical summary dependencies supplied by `reproduce.py`.

Production launchers use fresh directories and do not claim exact replay of historical timing measurements or earlier fitter versions. Available source snapshots can be used to investigate source-version effects. A complete from-scratch rerun of every original batch was outside the release verification scope.
