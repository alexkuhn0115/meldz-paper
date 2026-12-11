# MELDz paper analyses

Read the scripts in numerical order. Each script shows the inputs, choices,
analysis loops and outputs for that part of the paper. The statistical model
itself is implemented in the separate `meldz` package.

```text
settings.py                  paths and primary analysis choices
scripts/01_prepare_data.py
scripts/02_fit_models.py
scripts/03_compare_methods.py
scripts/04_run_simulations.py
scripts/05_check_sensitivity.py
scripts/06_predictive_checks.py
scripts/07_computational_comparisons.py
scripts/08_make_tables_and_figures.py
helpers/                     fitting, scoring, plotting and competitor routines
data/                        cohort labels, study panels and package version
```

There is no paper package to install and no general command dispatcher. Run the
scripts from this directory. Sensitivity alternatives are written in script 05;
computational settings are written in script 07. Edit shared choices in
`settings.py`. Do not change `meldz` internals for a paper-specific alternative.

## Setup and data

Use Python 3.11. Create the environment, then install the pinned MELDz
revision (version 0.2.0, commit `99b56c3`):

```sh
conda env create -f environment.yml
conda activate meldz-paper
python -m pip install "meldz @ git+https://github.com/alexkuhn0115/meldz.git@99b56c33ffa3b353da24919e756bf9a350a72cd2"
```

The source revision and checksums are recorded in `data/package_version.json`.
The `requirements*.txt` files record dependency versions. Optional integration
methods use `requirements-integration.txt`. CWT-LS needs the separate
`environment-cwt.yml` environment because the released detector uses an older
SciPy wavelet interface; it does not need MELDz installed.

Supply spectra and the external catalog separately, then edit their paths in
`settings.py`. No observed spectra are included. See [data inputs](docs/data.md)
and [sharing notes](docs/sharing.md) before making the repository public.
Generated files go in `results/`, which is excluded from Git.

## Run the analysis

Without `--objects`, cohort-wide steps use the full declared sample. Start with
steps 01 and 02 on `--objects 02896` to check an installation. Scripts can read
saved results without rerunning earlier computations. Per-object fits resume
when the inputs and settings match. Use a new results directory for a changed
scientific specification; `MELDZ_RESULTS` can override the results root.

```sh
# Main data and fits
python scripts/01_prepare_data.py
python scripts/02_fit_models.py
python scripts/03_compare_methods.py --method template
python scripts/03_compare_methods.py --method external
# In the CWT environment: runs the primary and SNR 7/10 checks
python scripts/03_compare_methods.py --method cwt

# Simulations: generate once in an empty directory, then fit each method
python scripts/04_run_simulations.py --part generate
python scripts/04_run_simulations.py --part fit --method meldz
python scripts/04_run_simulations.py --part fit --method template
# In the CWT environment:
python scripts/04_run_simulations.py --part fit --method cwt

# Sensitivity and predictive checks
python scripts/05_check_sensitivity.py
python scripts/06_predictive_checks.py --part modal
python scripts/06_predictive_checks.py --part conditional
python scripts/06_predictive_checks.py --part priors
python scripts/06_predictive_checks.py --part illustration

# Computational comparisons; see docs/computing.md for optional dependencies
python scripts/07_computational_comparisons.py --part integration
python scripts/07_computational_comparisons.py --part variance
python scripts/07_computational_comparisons.py --part pigeons
python scripts/07_computational_comparisons.py --part timing --method meldz
python scripts/07_computational_comparisons.py --part timing --method template
# In the CWT environment:
python scripts/07_computational_comparisons.py --part timing --method cwt

# Tables, figures, redshift catalog and spectrum atlas
python scripts/08_make_tables_and_figures.py
```

Script 08 lists optional studies whose results are not present. Cohort analyses
require complete supplied fits; optional computational runs can be partial and
are labeled in `computational_coverage.csv`. `--partial` permits an explicitly marked small
primary preview. Prior-profile and illustration figures are written by script
06; the other figures and tables are written by script 08. The
[results map](docs/results.md) covers every main and supplementary analysis.
Human inspection judgments are recorded separately; they are not automated truth.

Pigeons is part of script 07 alongside the other comparisons. Its readable
Julia entry, bridge and dependency environment are under `helpers/integration/`.

The computational comparisons use the finalized model throughout. They do not
retain earlier prior allocations or a separate dip-model update stage. Cluster
execution is optional; it is not needed to understand or run the scripts.

## Checks

```sh
python -m unittest discover -s tests
```

See [verification](docs/verification.md) for executed checks and remaining full
reruns. This copy reorganizes the workflow; it does not replace the manuscript's
results with a new full analysis. The source layout is the numbered-script version; local inputs and results are kept separately.
