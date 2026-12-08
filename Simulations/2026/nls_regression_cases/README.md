# NLS numerical regression cases

These are fixed diagnostic inputs, copied on October 7, 2026. They are not new
Monte Carlo observations and must not be pooled with production results.

- `failed_draws_20261007.rds` comes from
  `tables/conference_failure_audit_20261007/replayed_data_and_fits.rds`. It
  contains the 61 reported failed bootstrap responses, their X values, original
  coefficient estimates, and diagnostic optimizer results. Sixty failures
  reproduced locally; one office singularity succeeded locally.
- `successful_fit_disagreements_20261007.csv` comes from
  `tables/conference_successful_fit_audit_20261007/local_minimum_disagreements.csv`.
  It identifies 16 draws with successful convergence codes but SSE differences
  exceeding 0.01 between raw-power and orthonormal-basis fits. Seeds reconstruct
  the bootstrap responses using the retained legacy fitter.

`check_nls_solver.R` uses these inputs to check the proposed production fitter.
The release validation record reports which numerical checks were executed.
Passing these cases will not prove global optimality for every NLS problem.
