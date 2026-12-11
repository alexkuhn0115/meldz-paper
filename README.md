# Reproduction code: Bayesian emission-line detection and galaxy redshift estimation

This repository provides analysis scripts for Kuhn et al. (2026),
[*Bayesian emission-line detection and galaxy redshift estimation for large-scale
surveys*](https://arxiv.org/abs/2603.24715). The workflow is organized into eight
numbered scripts; the statistical model is implemented in the separate
[`meldz` package](https://github.com/alexkuhn0115/meldz).

```text
settings.py                  paths and primary analysis settings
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

Run the numbered scripts from the repository root. Shared paths and analysis
settings are defined in `settings.py`; sensitivity alternatives and computational
comparison settings are specified in scripts 05 and 07, respectively.

## Setup and data

Use Python 3.11. Create the environment and install the pinned MELDz revision
(version 0.2.0, commit `99b56c3`):

```sh
conda env create -f environment.yml
conda activate meldz-paper
python -m pip install "meldz @ git+https://github.com/alexkuhn0115/meldz.git@99b56c33ffa3b353da24919e756bf9a350a72cd2"
```

The package revision and source checksums are recorded in
`data/package_version.json`; dependency versions are listed in
`requirements*.txt`.

CWT-LS uses a separate environment for the released detector's older SciPy
wavelet interface:

```sh
conda env create -f environment-cwt.yml
conda activate meldz-paper-cwt
```

Before running script 01, place the Par028 Grizli-extracted `spec1D.fits` files
used in the PASSAGE analysis in `inputs/spectra/`. The external catalog needed
for spectroscopic matching is described under [data inputs](docs/reproduction.md#data-inputs).
Generated outputs are written to `results/`, which is excluded from Git.

### Optional computational dependencies

For the Python integration comparisons, install the additional dependencies in
the main environment:

```sh
conda activate meldz-paper
python -m pip install -r requirements-integration.txt
```

For Pigeons, install Julia and configure it to use the active Python environment:

```sh
export JULIA_PYTHONCALL_EXE="$(command -v python)"
export JULIA_CONDAPKG_BACKEND=Null
julia --project=helpers/integration/julia -e 'using Pkg; Pkg.instantiate()'
```

## Run the analysis

The commands below run the full analysis. For an installation check, begin with
scripts 01 and 02 using `--objects 02896`. Fits resume when their inputs and
settings match. Use a new results directory when changing the configuration or
package pin; the `MELDZ_RESULTS` environment variable overrides the results root.

```sh
# Main data and fits
conda activate meldz-paper
python scripts/01_prepare_data.py
python scripts/02_fit_models.py
python scripts/03_compare_methods.py --method template
python scripts/03_compare_methods.py --method external
# CWT-LS: primary and SNR 7/10 comparisons
conda activate meldz-paper-cwt
python scripts/03_compare_methods.py --method cwt

# Simulations: generate once in an empty directory, then fit each method
conda activate meldz-paper
python scripts/04_run_simulations.py --part generate
python scripts/04_run_simulations.py --part fit --method meldz
python scripts/04_run_simulations.py --part fit --method template
conda activate meldz-paper-cwt
python scripts/04_run_simulations.py --part fit --method cwt

# Sensitivity and predictive checks
conda activate meldz-paper
python scripts/05_check_sensitivity.py
python scripts/06_predictive_checks.py --part modal
python scripts/06_predictive_checks.py --part conditional
python scripts/06_predictive_checks.py --part priors
python scripts/06_predictive_checks.py --part illustration

# Computational comparisons
conda activate meldz-paper
python scripts/07_computational_comparisons.py --part integration
python scripts/07_computational_comparisons.py --part variance
python scripts/07_computational_comparisons.py --part pigeons
python scripts/07_computational_comparisons.py --part timing --method meldz
python scripts/07_computational_comparisons.py --part timing --method template
conda activate meldz-paper-cwt
python scripts/07_computational_comparisons.py --part timing --method cwt

# Tables, figures, redshift catalog and fitted-spectrum diagnostics
conda activate meldz-paper
python scripts/08_make_tables_and_figures.py
```

Script 08 reads saved results and identifies missing optional studies. Cohort
summaries require complete inputs; `--partial` produces a labeled primary
preview. Computational-study coverage is recorded in `computational_coverage.csv`.
Script 06 produces the prior-profile and illustrative posterior figures; script
08 produces the remaining outputs listed in the [results map](docs/reproduction.md#results-map).

The workflow uses the finalized model throughout, including in the integration
benchmarks. The manuscript's integration and variance-integration comparisons
retain earlier doublet-prior allocations, as noted in Supplement A, Section S.5.

## Supplementary results

- Supplement B: [Redshift catalog (PDF)](supplements/supplement_B.pdf) and
  [model probabilities and redshift summaries (CSV)](supplements/redshift_catalog.csv).
  The PDF lists the 225 reported detections; the CSV covers all 3,392 spectra.
- Supplement C: [Spectrum fits and diagnostics (PDF, 20 MB)](supplements/supplement_C.pdf)
  for the 225 reported detections and 109 expert-selected non-detections.

## Verification

```sh
python -m unittest discover -s tests
```

## Third-party code and templates

The CWT-LS comparison uses the released
[PASSAGE detector and fitter](https://github.com/jwstwfss/line-finding) by Alaina
Henry, Marc Rafelski, and Kalina Nedkova. The source revision and adaptations are
documented in `helpers/competitors/vendor/SOURCE.md`, with the original license
retained.

The template-fitting comparison uses continuum and emission-line templates
distributed with [Grizli](https://github.com/gbrammer/grizli). The template arrays
and accompanying software license are included under `helpers/competitors/assets/`.

References for these methods and the integration algorithms are given in the
paper linked above.
