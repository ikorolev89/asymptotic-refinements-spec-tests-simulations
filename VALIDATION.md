# Release verification: December 8, 2026

Verification used fresh directories outside the working paper project. The launchers copied only released code, declared inputs, and numerical regression fixtures. The working manuscript's existing output folders and caches were not available to those runs.

| Check | Observed result |
| --- | --- |
| Saved-input integrity | 81 source files and 52 reference exhibit files passed SHA-256 checks |
| Current manuscript and supplement LaTeX inputs | All 38 regenerated inputs matched byte for byte |
| Figure regeneration | All 14 required figures were generated from saved numerical inputs |
| Figure comparison | All four PNG files were byte-identical; all ten PDFs produced identical first-page Poppler rasters at 1000-pixel scale |
| NLS regression fixtures | `check_nls_solver.R` passed |
| Growing-series/E&E and heteroskedastic formulas | `check_ee_growing_kernel.R` and `check_growing_heteroskedastic.R` passed, including dense-matrix reference checks and serial/parallel comparisons |
| Paired bootstrap implementation | `check_conference_bootstrap.R` passed its formula, failure-handling, checkpoint, locking, and reproducibility checks |
| Fresh tiny NLS bootstrap run | Eight of eight original samples completed, B=19, with zero original-fit or bootstrap-fit failures |
| New historical-design launcher | All 24 historical NLS design cells completed with M=2 per cell in an isolated check; this tests the launcher, not production estimates |
| Python kernel-report scripts | Matched and n=400-calibrated reports ran against copied original replication CSVs. Six regenerated source summaries matched archived values at relative tolerance 1e-11 and absolute tolerance 1e-12 |
| Active code correspondence | All 60 shared R/Python source files matched the accompanying private-paper commit; the public archive adds two R launch helpers and two Python entrypoints |
| Syntax | All active R and Python sources parsed successfully |

The table and figure rebuild took about 11 seconds, and the numerical-check/smoke sequence about 5 seconds, on the verification machine. These are observed local runtimes and exclude installation. Commands, timings, figure comparisons, and summary comparisons are recorded in the accompanying `provenance/*-verified.json`, `figure-comparison.json`, and `python-summary-check.json` files.

## Environment

Verification used macOS on Apple Silicon, R 4.6.1, ggplot2 4.0.3, Python 3.13.14, Ghostscript 10.07.0, NumPy 2.5.5, and pandas 3.1.2. The full R session is in `provenance/r-session.txt`; optional Python reporting dependencies are pinned in `requirements.txt`. R's bundled `splines`, `parallel`, `stats`, `graphics`, and `grDevices` packages provide the core numerical routines.

## Scope and limits

The release checks reconstruct the reported exhibits from saved simulation outputs and exercise representative new calculations. They do **not** repeat all M=1,000/B=399 production simulations. `production.py` records and orders the production runners, but its complete long-running branches were not executed end to end during packaging. The large replication CSVs used for the additional Python reporting checks are not duplicated in the release; production runners generate them.

Some historical NLS distribution, decomposition, and multiplier inputs were produced before the QR multistart fitter. Re-running those designs with the current fitter can change individual statistics. This archive preserves the reported numerical inputs and available historical source snapshots, rather than silently replacing the paper's outputs. The figure/table reconstruction route is verified against the exact current manuscript; a current-code Monte Carlo rerun is a separate exercise. Historical computation times are hardware-specific and are not exact-reproduction targets.

The small chi-squared illustration discussed in the theoretical section is not part of the manuscript-exhibit reconstruction pipeline. The release does not claim to have reproduced every numerical statement in the prose.

Twelve decomposition inputs had only their saved absolute `base_dir` metadata made project-relative, with the remaining R objects checked identical. The public payload was inspected for credentials, personal filesystem paths, and private working documents. Only research code, simulated outputs, and relevant provenance are included.

The final December 8 title-page metadata update left all 52 frozen exhibit files unchanged; their hashes were checked against the latest paper sources.
