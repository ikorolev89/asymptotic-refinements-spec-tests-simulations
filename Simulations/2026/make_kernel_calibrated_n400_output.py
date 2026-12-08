"""Summarize the n=400-calibrated kernel run and compare decisions on common samples."""
import hashlib
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from make_matched_kernel_output import METHODS, SHOW, decisions, normalized, summarize

BASE = Path(__file__).resolve().parent
TAG = "kernel_calibrated_n400_20261129"
TABLES = BASE / "tables"
OUT = TABLES / TAG
SIZES = (100, 400, 800, 1600)
PAIR_KEYS = ["n", "replication"]
METHOD_NAMES = ["conventional", "centering_only", "ee", "projected", "fixed_matrix_bootstrap"]
PRIOR_RUNS = {"baseline": "ee_kernel_univariate_20261013", "matched": "matched_kernel_20261014"}


def prior_samples(policy):
    columns = ["n", "k", "q", "design", "test", "h_exponent", "k_exponent", "q_exponent",
               "split", "alternative", "replication", "data_seed", "B", "sigma2_hat",
               "bandwidth", "bootstrap_pvalue", *SHOW[:-1]]
    parts = []
    # R writes missing values as NA. The literal "null" labels the simulation design.
    for frame in pd.read_csv(TABLES / PRIOR_RUNS[policy] / "replications.csv",
                             usecols=columns, chunksize=50000, keep_default_na=False,
                             na_values=["NA", ""]):
        keep = ((frame.design == "polynomial") & (frame.test == "kernel") &
                (frame.split == "evaluation") & (frame.alternative == "null") &
                (frame.k_exponent == 0.4) & (frame.q_exponent == 0.5))
        if policy == "baseline":
            keep &= frame.h_exponent == 0.2
        parts.append(frame.loc[keep])
    return pd.concat(parts).sort_values(PAIR_KEYS).reset_index(drop=True)


def paired_comparisons(rows):
    results = []
    for policy in PRIOR_RUNS:
        old = prior_samples(policy)
        fields = PAIR_KEYS + ["k", "q", "B", "data_seed"]
        np.testing.assert_array_equal(rows[fields], old[fields])
        np.testing.assert_allclose(rows.sigma2_hat, old.sigma2_hat, rtol=0, atol=1e-10)
        for n in SIZES:
            current, previous = rows.loc[rows.n == n], old.loc[old.n == n]
            if n == 400 and policy == "matched":
                anchor_fields = ["bandwidth", *SHOW[:-1], "bootstrap_pvalue"]
                np.testing.assert_allclose(current[anchor_fields], previous[anchor_fields],
                                           rtol=1e-12, atol=1e-12)
            for method in SHOW:
                d1, d0 = decisions(current, method), decisions(previous, method)
                difference = d1 - d0
                if n == 400 and policy == "matched":
                    np.testing.assert_array_equal(d1, d0)
                results.append(dict(n=n, comparator=policy, method=method,
                    calibrated_pct=100*d1.mean(), comparator_pct=100*d0.mean(),
                    difference_pp=100*difference.mean(),
                    paired_mcse_pp=100*difference.std(ddof=1)/math.sqrt(len(d1)),
                    discordant_decisions=int(np.count_nonzero(difference))))
    return pd.DataFrame(results)


def main():
    rows = normalized(pd.read_csv(OUT / "replications.csv", keep_default_na=False,
                                  na_values=["NA", ""]))
    rows = rows.sort_values(PAIR_KEYS).reset_index(drop=True)
    assert set(rows.n) == set(SIZES) and set(rows.B) == {399}
    assert set(rows.design) == {"polynomial"} and set(rows.alternative) == {"null"}
    assert set(rows.test) == {"kernel"} and set(rows.h_exponent) == {0.2}
    assert rows.h_constant.nunique() == 1 and not rows.data_seed.duplicated().any()
    for n in SIZES:
        block = rows.loc[rows.n == n]
        np.testing.assert_array_equal(block.replication, np.arange(1, 1001))
        assert block.k.nunique() == block.q.nunique() == block.bandwidth.nunique() == 1
        assert block.k.iloc[0] == round(n**0.4 * math.log(n))
        assert block.q.iloc[0] == round(math.sqrt(block.k.iloc[0]))
    np.testing.assert_allclose(rows.bandwidth, rows.h_constant * rows.n**(-0.2))
    assert np.isfinite(rows[[m for m in METHODS if m != "fixed_bootstrap"]]).all().all()
    assert rows.bootstrap_pvalue.between(1/400, 1).all()
    np.testing.assert_allclose(rows.bootstrap_pvalue * 400, (rows.bootstrap_pvalue * 400).round())
    for field in ["pairing_sigma_error", "pairing_hw_q_error", "pairing_overlap_error"]:
        assert rows[field].max() < 1e-8
    for filename in ["pilot_curves.csv", "pilot_validation.csv"]:
        seeds = pd.read_csv(TABLES / PRIOR_RUNS["matched"] / filename, usecols=["seed"]).seed
        assert set(rows.data_seed).isdisjoint(seeds)

    rates, diagnostics = summarize(rows)
    rates["policy"] = "calibrated_at_n400"
    wide = []
    for n in SIZES:
        group = rows.loc[rows.n == n]
        record = dict(n=n, k=int(group.k.iloc[0]), q=int(group.q.iloc[0]), M=len(group),
                      B=int(group.B.iloc[0]), h_constant=group.h_constant.iloc[0],
                      bandwidth=group.bandwidth.iloc[0])
        for method, name in zip(SHOW, METHOD_NAMES):
            record[name + "_pct"] = 100*decisions(group, method).mean()
        for method, name in [("ee_trace", "ee"), ("feasible_projected", "projected")]:
            record[name + "_mean"] = group[method].mean()
            record[name + "_variance"] = group[method].var(ddof=1)
        record["mean_oracle_variance_ratio"] = group.projection_variance_ratio.mean()
        record["mean_kernel_effective_dimension"] = group.deff_H.mean()
        wide.append(record)

    files = {"summary.csv": pd.DataFrame(wide), "rates.csv": rates,
             "diagnostics.csv": diagnostics, "paired_bandwidth_comparisons.csv": paired_comparisons(rows)}
    for name, frame in files.items():
        temp = OUT / (name + ".tmp")
        frame.to_csv(temp, index=False)
        temp.replace(OUT / name)
    sources = {}
    for path in (Path(__file__).resolve(), BASE / "make_matched_kernel_output.py"):
        sources[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        shutil.copyfile(path, BASE / "results" / TAG / path.name)
    record = dict(samples=len(rows), replications_per_size=1000, bootstrap_draws=399,
                  anchor_n=400, anchor_k=66, h_constant=rows.h_constant.iloc[0],
                  anchor_replications_reproduced=1000, reference_data_seeds_matched=len(rows),
                  summary_sources_sha256=sources)
    (OUT / "validation.json").write_text(json.dumps(record, indent=2) + "\n")
    print(files["summary.csv"].to_string(index=False))


if __name__ == "__main__":
    main()
