# Projection-Based Corrections for Consistent Specification Tests

Simulation code and saved exhibit inputs for Ivan Korolev's manuscript, prepared for submission to *Econometric Theory*. This release accompanies the manuscript and supplement dated December 8, 2026; the repository snapshot was prepared on December 8, 2026.

## Quick start

Use Python 3 and R with `ggplot2` installed. Figure rebuilding also requires Ghostscript (`gs` on PATH) for embedded PDF fonts. No external datasets, API keys, or access to the private paper repository are required.

```sh
git clone https://github.com/ikorolev89/asymptotic-refinements-spec-tests-simulations.git
cd asymptotic-refinements-spec-tests-simulations
Rscript -e 'install.packages("ggplot2", repos="https://cloud.r-project.org")'
python3 reproduce.py verify
python3 reproduce.py tables
python3 reproduce.py figures
python3 reproduce.py smoke
```

Each rebuild or smoke command writes to its own fresh `output/<mode>/` directory. To repeat a run, use a different destination, for example `python3 reproduce.py tables --output output/tables-second-run`. Existing output directories are never overwritten. Commands can be invoked from another working directory; the launcher locates this repository itself.

- `verify` checks the release, saved inputs, and reference exhibit checksums using only the Python standard library.
- `tables` reconstructs all **38 LaTeX inputs** used by the manuscript and supplement and requires byte-for-byte agreement with the frozen inputs. These include 36 table inputs and two figure-layout inputs; one table input contains four supplementary tables.
- `figures` also recreates all **14 figures** from the saved numerical inputs. PDF metadata and graphics-library versions can affect rendering bytes. The unchanged reference figures are retained for comparison.
- `smoke` runs numerical formula checks, NLS solver regression cases, serial/parallel and checkpoint tests, and a new tiny paired-bootstrap simulation. Seven archived parent checkpoints support the growing-series comparisons.

The LaTeX inputs retain the paper's labels, cross-references, and project-relative paths. They are meant to be included by the manuscript, not compiled as standalone documents. No LaTeX installation is needed to generate or compare them.

## Fresh simulations

`production.py` supplies the execution order for three independent experiment families. It copies the released code into a new workspace and does not reuse frozen statistics. Inspect a command list before a long run:

```sh
python3 production.py nls --list
python3 production.py growing --list
python3 production.py diagnostics --list

python3 production.py nls --workers 2
python3 production.py growing --workers 2
python3 production.py diagnostics --workers 2
```

The growing-family reporting scripts require NumPy and pandas. Install them into an isolated environment, then invoke the launcher with that environment's Python:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python production.py growing --workers 2
```

These commands use the released current numerical code. Some frozen NLS distribution, decomposition, and multiplier exhibits predate the October 2026 QR multistart fitter. **Fresh current-code runs of those historical diagnostics are not promised to match the old saved draws exactly.** Use `reproduce.py` for the exact manuscript exhibit reconstruction. Recorded settings and available original computational source snapshots are in `provenance/`. The release verification did not repeat the full production batches or certify every production-launcher path end to end.

The original paired NLS production runs used 24,000 original samples and 399 bootstrap refits per sample. They took about 6.6 hours with two workers on the original Apple Silicon machine; the complete queue including timing experiments took 6.84 hours. This is a historical measurement, not a runtime guarantee. The historical fast/intermediate grid took about 21 minutes with four workers. Growing designs also include independent reference samples and bandwidth pilots. Allow hours and several GB for a full rerun. Production defaults to one worker and all launchers set numerical-library thread counts to one. Parallel routines target macOS/Linux; Windows was not tested.

## Files and reproducibility

| Location | Contents |
| --- | --- |
| `Simulations/2026/` | Simulation runners, shared statistical routines, reporting scripts, and numerical checks |
| `reference/inputs/` | The 81 saved source files needed to rebuild the current exhibits; large CSVs are gzip-compressed |
| `reference/expected/` | Exact manuscript table inputs and figure exports |
| `reference/smoke/` | Seven fixed parent checkpoints for numerical checks |
| `provenance/exhibits.csv` | Every included exhibit's stable label, current number, page, and input path |
| `provenance/run-settings.json` | Recorded settings and available software/RNG metadata for 18 source runs |
| `provenance/source-snapshots/` | Original computational sources retained where recorded by the source run |
| `RESULTS.md` | Map from the paper's exhibits to source runs and producing scripts |
| `VALIDATION.md` | Checks actually completed for this release and their limits |
| `SHA256SUMS` | Checksums for the release payload |

All observations are simulated. No third-party datasets or software packages are redistributed. Twelve archived decomposition RDS files had only `params$base_dir` changed from the author's absolute path to `Simulations/2026`; every numerical object was verified unchanged. Both original and exported hashes are recorded in `reference/input-manifest.json`. Input files and reference exhibits are never modified by the launchers.

The code uses R's Mersenne-Twister / Inversion / Rejection RNG settings recorded in the source manifests. NLS experiments use base seed 42 with cell-specific replication offsets; growing designs use the recorded 20261013/20261014 seeds, with separate pilot and reference streams. See the source routines and `run-settings.json` for exact offsets, grids, and bootstrap conventions. Timing results depend on hardware. R and graphics versions can affect numerical optimization and rendered plots.

MIT license; see [LICENSE](LICENSE). Please cite the manuscript when using the methods or code. Citation metadata is provided in [CITATION.cff](CITATION.cff).
