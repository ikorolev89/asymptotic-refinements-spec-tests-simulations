"""Summarize the frozen-bandwidth run and pair it with existing experiments."""
from pathlib import Path
from statistics import NormalDist
import html
import json
import math
import hashlib
import shutil
import subprocess

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
TAG = "matched_kernel_20261014"
OUT = BASE / "tables" / TAG
OLD = BASE / "tables" / "ee_kernel_univariate_20261013"
KEYS = ["design", "rho", "n", "k_exponent", "q_exponent", "k", "q"]
METHODS = ["known_conventional", "known_mean", "known_projected", "feasible_conventional",
           "feasible_mean", "feasible_projected", "ee_uncorrected", "ee_trace", "fixed_bootstrap"]
SHOW = ["feasible_conventional", "feasible_mean", "ee_trace", "feasible_projected", "fixed_bootstrap"]
LABEL = dict(zip(SHOW, ["Conventional", "Mean only", "E&E", "Projected", "Fast bootstrap"]))
CRIT = NormalDist().inv_cdf(.95)


def normalized(frame):
    frame = frame.copy()
    frame["rho"] = frame.rho.fillna(-1)
    for col in ["k_exponent", "q_exponent"]:
        frame[col] = frame[col].round(12)
    return frame


def decisions(frame, method):
    return (frame.bootstrap_pvalue <= .05).to_numpy(float) if method == "fixed_bootstrap" else (frame[method] > CRIT).to_numpy(float)


def wilson(p, n):
    z = NormalDist().inv_cdf(.975)
    center = (p+z*z/(2*n))/(1+z*z/n)
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return center-half, center+half


def summarize(rows):
    rate_rows, diag_rows = [], []
    diagnostic_columns = ["bandwidth", "deff_H", "deff_A", "deff_HW_H", "deff_HW_A",
        "standardized_centering_loss", "projection_variance_ratio", "diagonal_fraction",
        "oracle_skewness", "overlap_HW_a", "overlap_HW_b", "kernel_max_pair_energy",
        "kernel_max_row_energy", "kernel_pair_effective_count", "max_null_leverage",
        "gaussian_feasible_variance", "trace_PH", "trace_H2", "trace_A", "trace_A2"]
    for key, group in rows.groupby(KEYS, sort=True):
        meta = dict(zip(KEYS, key))
        assert len(group) == 1000 and group.replication.nunique() == 1000
        diagnostics = dict(meta)
        for col in diagnostic_columns:
            diagnostics["mean_"+col] = group[col].mean()
            diagnostics["mcse_"+col] = group[col].std(ddof=1)/math.sqrt(len(group))
        diag_rows.append(diagnostics)
        for method in METHODS:
            d = decisions(group, method)
            p = d.mean()
            low, high = wilson(p, len(d))
            row = dict(meta, policy="matched", test="kernel", method=method, M=len(d),
                       rejection_rate=p, mcse=d.std(ddof=1)/math.sqrt(len(d)),
                       ci_low=low, ci_high=high, bandwidth=group.bandwidth.iloc[0])
            targets = {
                "known_projected": 1.0,
                "known_conventional": group.projection_variance_ratio.mean(),
                "known_mean": group.projection_variance_ratio.mean(),
                "feasible_projected": group.gaussian_feasible_variance.mean(),
                "feasible_conventional": (group.projection_variance_ratio*group.gaussian_feasible_variance).mean(),
                "feasible_mean": (group.projection_variance_ratio*group.gaussian_feasible_variance).mean(),
            }
            row["target_variance"] = targets.get(method, np.nan)
            if method != "fixed_bootstrap":
                v = group[method].to_numpy()
                row.update(mean_stat=v.mean(), variance_stat=v.var(ddof=1),
                    q95=np.quantile(v, .95), skewness=np.mean((v-v.mean())**3)/np.mean((v-v.mean())**2)**1.5)
            rate_rows.append(row)
    return pd.DataFrame(rate_rows), pd.DataFrame(diag_rows)


def pair_samples(new, old):
    baseline = old[(old.test == "kernel") & np.isclose(old.h_exponent, .2)]
    mergekeys = ["design", "rho", "n", "k", "q", "replication"]
    paired = new.merge(baseline, on=mergekeys, suffixes=("_new", "_old"), validate="one_to_one")
    assert len(paired) == len(new)
    assert (paired.data_seed_new == paired.data_seed_old).all()
    assert np.max(np.abs(paired.sigma2_hat_new-paired.sigma2_hat_old)) < 1e-10
    results = []
    for key, g in paired.groupby(["design", "rho", "n", "k", "q"]):
        meta = dict(zip(["design", "rho", "n", "k", "q"], key))
        for method in SHOW:
            if method == "fixed_bootstrap":
                d1 = (g.bootstrap_pvalue_new <= .05).to_numpy(float)
                d0 = (g.bootstrap_pvalue_old <= .05).to_numpy(float)
            else:
                d1 = (g[method+"_new"] > CRIT).to_numpy(float)
                d0 = (g[method+"_old"] > CRIT).to_numpy(float)
            delta = d1-d0
            results.append(dict(meta, method=method, baseline_rate=d0.mean(), matched_rate=d1.mean(),
                difference=delta.mean(), paired_mcse=delta.std(ddof=1)/math.sqrt(len(delta)),
                disagreement=np.mean(d1 != d0)))
    return pd.DataFrame(results)


def html_table(df, percent_cols=()):
    z = df.copy()
    if "rho" in z:
        z["rho"] = z.rho.map(lambda x: "—" if x == -1 else f"{x:g}")
    for c in percent_cols:
        z[c] = z[c].map(lambda x: f"{100*x:.1f}" if pd.notna(x) else "—")
    for c in z.select_dtypes("floating").columns:
        z[c] = z[c].map(lambda x: f"{x:.4g}" if pd.notna(x) else "—")
    return '<div class="scroll">'+z.to_html(index=False, escape=True, border=0)+'</div>'


def wide(rates):
    z = rates[rates.method.isin(SHOW)].pivot(index=KEYS+["policy", "test"], columns="method", values="rejection_rate").reset_index()
    for c in SHOW:
        if c not in z:
            z[c] = np.nan
    return z[KEYS+["policy", "test"]+SHOW].rename(columns=LABEL)


def main():
    rows = normalized(pd.read_csv(OUT / "replications.csv"))
    expected = 4*2*2*4*1000
    assert len(rows) == expected and not rows.duplicated(KEYS+["replication"]).any()
    assert set(rows.n) == {100, 400, 800, 1600} and set(rows.B) == {399}
    assert np.isfinite(rows[[m for m in METHODS if m != "fixed_bootstrap"]]).all().all()
    for field in ["pairing_sigma_error", "pairing_hw_q_error", "pairing_overlap_error"]:
        assert rows[field].max() < 1e-8
    rates, diagnostics = summarize(rows)
    rates.to_csv(OUT / "rates.csv", index=False)
    diagnostics.to_csv(OUT / "diagnostics.csv", index=False)
    method_pairs = []
    for key, group in rows.groupby(KEYS):
        meta = dict(zip(KEYS, key))
        for first, second in [("feasible_mean", "feasible_projected"),
                              ("ee_trace", "feasible_projected"),
                              ("fixed_bootstrap", "feasible_projected"),
                              ("ee_trace", "fixed_bootstrap")]:
            a, b = decisions(group, first), decisions(group, second)
            delta = a-b
            method_pairs.append(dict(meta, first=first, second=second,
                first_rate=a.mean(), second_rate=b.mean(), difference=delta.mean(),
                paired_mcse=delta.std(ddof=1)/math.sqrt(len(delta)), disagreement=np.mean(a != b)))
    pd.DataFrame(method_pairs).to_csv(OUT / "paired_methods.csv", index=False)

    old_rates = normalized(pd.read_csv(OLD / "rates.csv"))
    old_rates = old_rates[(old_rates.rule == "nominal") & (old_rates.delta == 0) &
        ((old_rates.test != "kernel") | np.isclose(old_rates.h_exponent, .2))].copy()
    old_rates["policy"] = np.where(old_rates.test == "kernel", "baseline", "series")
    assert set(old_rates.test) == {"hw", "sl", "kernel"}
    assert old_rates[old_rates.test == "kernel"].groupby(KEYS).ngroups == 64
    assert old_rates.groupby("test").apply(lambda g: g.groupby(KEYS).ngroups, include_groups=False).eq(64).all()
    assert set(old_rates.M) == {1000}
    comparison = pd.concat([rates, old_rates], ignore_index=True)
    assert not comparison.duplicated(KEYS+["policy", "test", "method"]).any()
    comparison.to_csv(OUT / "comparison_rates.csv", index=False)
    w = wide(comparison)
    w.to_csv(OUT / "comparison_wide.csv", index=False)
    usecols = list(set(KEYS+["replication", "data_seed", "test", "h_exponent", "sigma2_hat", "bootstrap_pvalue",
                           "trace_PH", "trace_H2", "projection_variance_ratio"]+SHOW[:-1]))
    chunks = []
    for chunk in pd.read_csv(OLD / "replications.csv", usecols=usecols, chunksize=50000):
        chunks.append(chunk[(chunk.test == "kernel") & np.isclose(chunk.h_exponent, .2)])
    old = normalized(pd.concat(chunks, ignore_index=True))
    pairs = pair_samples(rows, old)
    pairs.to_csv(OUT / "paired_bandwidth_comparisons.csv", index=False)
    old["standardized_centering_loss"] = old.trace_PH/np.sqrt(2*old.trace_H2)
    baseline_diag = old.groupby(KEYS)[["standardized_centering_loss", "projection_variance_ratio"]].mean().reset_index()
    baseline_diag = baseline_diag.rename(columns={c: "baseline_"+c for c in ["standardized_centering_loss", "projection_variance_ratio"]})
    diagnostics = diagnostics.merge(baseline_diag, on=KEYS, validate="one_to_one")
    diagnostics.to_csv(OUT / "comparison_diagnostics.csv", index=False)

    selected = pd.read_csv(OUT / "pilot_selected.csv")
    validation = pd.read_csv(OUT / "pilot_validation.csv")
    training = pd.read_csv(OUT / "pilot_curves.csv")
    training_seeds, validation_seeds, evaluation_seeds = map(set, [training.seed, validation.seed, rows.data_seed])
    assert not training_seeds & validation_seeds
    assert not (training_seeds | validation_seeds) & evaluation_seeds
    val = validation[validation.k.notna()].groupby(["n", "k"]).deff_H.agg(["mean", "std", "count"]).reset_index()
    val["validation_mcse"] = val["std"]/np.sqrt(val["count"])
    val = val.rename(columns={"mean": "validation_mean_deff", "count": "validation_M"}).drop(columns="std")
    selected = selected.merge(val, on=["n", "k"], validate="one_to_one")
    baseline_validation = validation[validation.k.isna()].groupby("n").deff_H.mean().rename("baseline_validation_mean_deff").reset_index()
    selected = selected.merge(baseline_validation, on="n", validate="many_to_one")
    selected["validation_relative_gap"] = selected.validation_mean_deff/selected.k-1
    selected.to_csv(OUT / "bandwidth_summary.csv", index=False)
    timing = pd.read_csv(OUT / "runtime.csv")
    assert len(timing) == 4000 and not timing.duplicated(["n", "replication"]).any()
    timing_summary = timing.groupby("n")[["kernel_sec", "shared_spectral_sec", "total_sec"]].mean().reset_index()
    timing_summary.to_csv(OUT / "runtime_summary.csv", index=False)
    validation_record = dict(original_samples=len(timing), kernel_cell_replications=len(rows),
        cells=len(diagnostics), replications_per_cell=1000, bootstrap_draws=399,
        exclusions=0, sample_pairing_verified=True,
        pilot_training_samples=len(training_seeds), pilot_validation_samples=len(validation_seeds),
        disjoint_pilot_and_evaluation_seeds=True,
        max_pairing_sigma_error=float(rows.pairing_sigma_error.max()),
        max_pairing_hw_q_error=float(rows.pairing_hw_q_error.max()),
        max_pairing_overlap_error=float(rows.pairing_overlap_error.max()))
    (OUT / "validation.json").write_text(json.dumps(validation_record, indent=2))

    largest = w[(w.n == 1600) & (w.k == 141) & (w.q == 12)].copy()
    polynomial = w[(w.design == "polynomial") & (w.test == "kernel")].copy()
    diag = diagnostics[(diagnostics.n == 1600) & (diagnostics.k == 141) & (diagnostics.q == 12)]
    pilotcols = ["n", "k", "bandwidth", "baseline_bandwidth", "status", "train_mean_deff", "validation_mean_deff", "validation_mcse", "baseline_validation_mean_deff"]
    diagcols = ["design", "rho", "mean_deff_H", "mean_deff_A", "mean_deff_HW_A",
                "baseline_standardized_centering_loss", "mean_standardized_centering_loss",
                "baseline_projection_variance_ratio", "mean_projection_variance_ratio", "mean_oracle_skewness"]
    report = ["<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
        "<title>Kernel tests with matched effective dimensions</title>",
        "<style>body{font:16px/1.5 system-ui;max-width:1300px;margin:36px auto;padding:0 24px;color:#172635}h2{margin-top:38px}.scroll{overflow:auto}table{border-collapse:collapse;font-size:13px;width:100%}td,th{padding:7px;border-bottom:1px solid #ddd;text-align:right}th{background:#eef2f6}img{max-width:100%}details{margin:22px 0}summary{cursor:pointer;font-weight:600}.note{background:#f4f5f7;padding:14px}</style></head><body>",
        "<h1>Kernel tests with matched effective dimensions</h1>",
        "<p>This experiment does not modify the manuscript. It uses the same homoskedastic univariate designs, sample sizes, original samples, and 399 Rademacher draws as the earlier kernel/series comparison. There are 1,000 samples per cell, no exclusions, and a nominal 5% upper-tail test. It evaluates size only.</p>",
        "<h2>Bandwidth selection and independent validation</h2>",
        "<p>For each (n,k), select one deterministic Gaussian-kernel bandwidth using 32 independent covariate-only training draws, targeting the mean exact d<sub>eff</sub>(H) = tr(H²)²/tr(H⁴) at the Hong–White rank k. The bandwidth is common to both q paths and all null spaces. The larger-bandwidth root is chosen when two roots occur. If the pilot cannot reach k, its maximum is used and explicitly flagged. An additional 64 independent covariate draws validate the result without retuning. Neither outcomes nor rejection rates enter selection.</p>",
        html_table(selected[pilotcols]),
        "<p class='note'>At n=100, k=29, the target exceeds the maximum found by the pilot. The corresponding bandwidth is the closest pilot match, not an exact match. Effective dimension can fall again at very small bandwidths when a few neighboring pairs dominate. Matching unprojected Hong–White rank does not match the Sun–Li spectrum or the overlap of the kernel and null spaces.</p>",
        "<h2>Largest-dimension comparison: n=1600, k=141, q=12</h2>",
        "<p>Entries are rejection probabilities in percent. Baseline means h=0.1n<sup>−1/5</sup>; matched uses the frozen pilot bandwidth. A dash for Hong–White E&E indicates that the published zero-diagonal comparison does not apply.</p>",
        html_table(largest.drop(columns=["k_exponent", "q_exponent", "n", "k", "q"]), LABEL.values()),
        "<h2>Projection diagnostics at the largest dimension</h2>",html_table(diag[diagcols]),
        "<p>The standardized centering loss is tr(PH)/√[2tr(H²)], so the conventional oracle mean is its negative. The variance ratio is tr((MHM)²)/tr(H²). Effective dimensions use exact fourth traces; projected skewness is the exact conditional Gaussian value. The series reference here is Hong–White. Fourier ρ describes overlap with the Fourier series space, not necessarily with the kernel matrix.</p>",
        "<h2>Polynomial-null size across the grid</h2>",html_table(polynomial.drop(columns=["design", "rho", "test"]), LABEL.values()),
        "<h2>Size plots</h2><p>Columns distinguish original and matched bandwidths; methods share original samples. The horizontal reference is 5%.</p>"]
    for design in ["polynomial", "fourier_1", "fourier_0_5", "fourier_0"]:
        report.append(f"<img src='size_{design}.png' alt='{html.escape(design)} size comparison'>")
    report += ["<details><summary>All rejection rates</summary>",html_table(w, LABEL.values()),"</details>",
        "<h2>Methods and uncertainty</h2>",
        "<p>All kernels are exact raw Gaussian matrices on X∈[−1,1], with zero diagonal. Scalar-variance methods use e′e/(n−q). Conventional, centering-only, projected, and oracle statistics follow the original comparison. E&E uses Q/√[2Σᵢⱼhᵢⱼ²eᵢ²eⱼ²] + tr(PH)/√[2tr(H²)]. The fixed-matrix bootstrap holds the estimated scalar variance and projected matrix fixed and does not refit the model. No kernel truncation or spectral approximation is used.</p>",
        "<p>The Monte Carlo standard error of a 5% rate with 1,000 samples is about 0.69 percentage points. Rates.csv includes Wilson intervals. Paired bandwidth comparisons provide standard errors for changes using the common original samples and multiplier draws; small differences should be read with that uncertainty.</p>",
        "<h2>Validation and runtime</h2><p>Direct dense-matrix and eigenvalue calculations verify the fourth-trace identities, Gaussian skewness, E&E denominator and correction, bootstrap ranks, and positive-scale invariance. Serial and parallel runs agree exactly. Original data pairing is checked in every production cell against existing series outputs; baseline kernel values are independently reproduced in the verification script.</p>",
        html_table(timing_summary),
        "<p>Times are mean seconds per original sample for all 16 new kernel cells, including exact spectral diagnostics. They are not timings for an individual bootstrap test. Production began with four workers and resumed from checkpoints with eight workers; each worker used one BLAS thread.</p>",
        "<p><a href='bandwidth_summary.csv'>Bandwidths and independent validation</a> · <a href='rates.csv'>New rates</a> · <a href='comparison_wide.csv'>Full comparison</a> · <a href='paired_bandwidth_comparisons.csv'>Paired bandwidth differences</a> · <a href='paired_methods.csv'>Paired method differences</a> · <a href='comparison_diagnostics.csv'>Matrix diagnostics</a> · <a href='validation.json'>Validation record</a></p>",
        "<details><summary>Reproduction</summary><pre>env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_matched_kernel.R pilot\nenv OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/check_matched_kernel.R\nenv OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla Simulations/2026/run_matched_kernel.R run\npython3 Simulations/2026/make_matched_kernel_output.py</pre></details></body></html>"]
    (OUT / "report.html").write_text("\n".join(report))
    subprocess.run(["Rscript", "--vanilla", str(BASE / "plot_matched_kernel.R")], check=True)
    source_hashes = {}
    for name in [Path(__file__).name, "plot_matched_kernel.R", "check_matched_kernel.R"]:
        path = BASE / name
        source_hashes[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        shutil.copy2(path, BASE / "results" / TAG / name)
    (OUT / "report_sources.json").write_text(json.dumps(source_hashes, indent=2))
    print(json.dumps(validation_record, indent=2))
    print(selected[pilotcols].to_string(index=False))
    print(largest.to_string(index=False))
    print("Report:", OUT / "report.html")


if __name__ == "__main__":
    main()
