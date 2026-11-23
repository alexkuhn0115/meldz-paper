# MELDz paper reproduction

Code for **Bayesian emission-line detection and galaxy redshift estimation for
large-scale surveys**. The workflow starts with extracted PASSAGE spectra and
uses one finalized four-model specification throughout. Statistical calculations
live in the separate `meldz` package; this repository contains the paper's study
design, competitors, experiments, scoring, figures and catalogs.

## Install

Use Python 3.11. Install the package revision recorded in `config/package.json`,
then this repository:

```sh
conda env create -f environment.yml
conda activate meldz-paper
# Obtain the separate meldz repository, then check out the recorded commit.
python -m pip install -e /path/to/meldz
python -m pip install -e .
python -m unittest discover -s tests
```

The files in `data/` contain the fixed 3,392-object study cohort, public reference
labels, raw-file checksums, the 274 simulation sources, the 20-object timing
panel, and explicitly recorded visual assessments. Raw FITS and external catalog
products are supplied separately; see [data inputs](docs/data.md). Put these in
`inputs/` or elsewhere. Large generated files go in `results/`; both directories
are excluded from Git. There are no machine-specific paths in the analysis code.

The `requirements*.txt` files record the Python versions used for the checks.
They can be used to constrain a fresh installation; the optional sampler set is
separate from the core analysis.

CWT-LS uses a separate environment because the released detector needs SciPy's
older wavelet interface:

```sh
conda env create -f environment-cwt.yml
# Use that environment's Python for the CWT commands below.
```

## Run in order

The commands below run from this directory. Set `RAW` to the directory containing
`Par028_*.spec1D.fits`. Every fitting command requires an explicit `--all`,
`--objects ...`, or `--task-index N`. Start with `--objects 02896` before using
`--all`. Jobs within a spectrum use eight workers by default; `--workers 1`
selects serial fitting. BLAS threads are limited to one per worker.

### 1. Prepare the measured spectra

```sh
python -m paper prepare --data-dir "$RAW" --output results/prepared --all
```

This verifies raw-file checksums and reads combined Grizli flux minus its
contamination estimate, with the published wavelength windows and errors.
The cohort is fixed by `data/cohort.csv`; changing model settings never changes it.
This starts from extracted products, not detector-image reprocessing.

### 2. Fit all four models and obtain the primary redshift posteriors

```sh
python -m paper fit --prepared results/prepared --output results/primary --all
```

One call evaluates MB, MF, MD and MZ with a shared variance estimated under MZ.
Each object has `summary.json`, its conditional redshift posterior, three HPD
sets and the two free-feature grids. These supply every subsequent stage.
Re-running the same command resumes completed compatible objects. Changed
inputs/settings or damaged completed payloads cause an informative error; use
a new output directory when changing the scientific specification.

### 3. Fit the automated competitors and match external redshifts

```sh
python -m paper competitor --prepared results/prepared --method template --output results/competitors/template --all
# Run these commands in meldz-paper-cwt:
python -m paper competitor --prepared results/prepared --method cwt --output results/competitors/cwt --all
python -m paper competitor --prepared results/prepared --method cwt --snr 7 --output results/competitors/cwt_snr7 --all
python -m paper competitor --prepared results/prepared --method cwt --snr 10 --output results/competitors/cwt_snr10 --all
# Return to meldz-paper:
python scripts/prepare_external.py --data-dir "$RAW" --catalog "$COSMOS_FITS" --survey-list "$COSMOS_SURVEYS" --output results/external-inputs
python -m paper match --targets results/external-inputs/positions.csv --catalog results/external-inputs/cosmos.csv --output results/external.csv
```

All methods receive identical prepared measurements. CWT-LS uses the released
PASSAGE routines adapted to the same line inventory, with its fast-fit setting.
The nominal SNR 7 and 10 comparisons rerun detection at those thresholds.
Seed fits also retain the restricted single-feature ranking, and candidate counts
retain the any-width comparison, for the additional S.6.1.2 checks. Template fitting
has no detection rule; it assigns a redshift to every input. External matching
uses a 0.3-arcsecond radius, documented quality/independence flags and an explicit
ambiguity screen. See [data inputs](docs/data.md) and [third-party code](docs/third-party.md).

### 4. Generate and analyze the simulations

```sh
python -m paper simulate --prepared results/prepared --output results/simulated --all
python -m paper fit --prepared results/simulated --cases results/simulated/cases.csv --output results/simulation-fits/meldz --all
python -m paper competitor --prepared results/simulated --cases results/simulated/cases.csv --method template --output results/simulation-fits/template --all
# In meldz-paper-cwt:
python -m paper competitor --prepared results/simulated --cases results/simulated/cases.csv --method cwt --output results/simulation-fits/cwt --all
```

Generate once in an empty output directory. A small `--objects` preview uses a
separate directory and is marked as a preview; it cannot enter a full-study
report. Parallel task indices apply to the subsequent fitting stages.

Generating means are newly fitted template mixtures at PASSAGE reference
redshifts, not draws from MELDz priors. Ten line-containing and ten background-only
replicates per source give 2,740 of each. Mild departures allocate two replicates
per source to each of five settings; stronger structural and combined departures
use the same declared design. Controls are evaluated by MELDz and CWT-LS only.
Each paired spectrum uses a fixed seed determined by source, regime and replicate.
This workflow generates the design directly; it needs no pre-existing fits.

### 5. Run sensitivity checks

```sh
python scripts/run_sensitivity.py --prepared results/prepared --primary results/primary --output results/sensitivity --all
python -m paper reweight --prepared results/prepared --primary results/primary --output results/reweighted --all
```

`config/sensitivity.json` lists each intentional change. Prior/grid checks retain
the primary variance; background/profile checks re-estimate it. Every likelihood
refit evaluates all four models. Model probabilities, redshift priors and reporting
cutoffs are reweighted from primary results without unnecessary refitting.

### 6. Generate predictive checks and prior profiles

```sh
python -m paper ppc --prepared results/prepared --primary results/primary --output results/ppc --all
python -m paper ppc --prepared results/prepared --primary results/primary --output results/conditional-ppc --component MZ --objects 00004 00018 01168 02263 02585
python -m paper prior-profiles --prepared results/prepared --output results/prior-profiles --objects 02169
python -m paper illustration --prepared results/prepared --output results/illustration --objects 02896
```

Field-wide diagnostics use the highest-probability model, independently of the
reporting cutoff. Conditional MZ examples stay separate. Checks start with 5,000
draws and retry with 20,000 if the 1,000-effective-draw requirement is not met.
The prior profiles use exact rejection from the constrained intensity prior;
they include the separate No Balmer comparison. The illustration supplies two
fixed-seed examples of conditional redshift distributions versus model evidence.

### 7. Run computational comparisons

Install optional Python samplers with `python -m pip install -e '.[integration]'`.
All methods use the finalized, marginalized MZ target and the primary variance.

```sh
python scripts/run_benchmarks.py --prepared results/prepared --primary results/primary --output results/benchmarks
python scripts/run_variance.py --prepared results/prepared --primary results/primary --output results/variance
```

The benchmark script includes primary/coarse grids, Gauss-Legendre quadrature,
nested sampling, and SMC, with three declared seeds. Pigeons parallel tempering
and the separate matched-runtime panel are described in
[computing](docs/computing.md). Variance integration evaluates conditional redshift
uncertainty, not a full four-model variance-prior comparison. No benchmark uses
an earlier model specification.

### 8. Rebuild tables, figures, catalogs and the atlas

```sh
python -m paper report --primary results/primary --prepared results/prepared \
  --competitors results/competitors --external results/external.csv \
  --sensitivity results/sensitivity --reweighted results/reweighted \
  --simulation-fits results/simulation-fits --simulation-cases results/simulated/cases.csv \
  --ppc results/ppc --benchmarks results/benchmarks --variance results/variance \
  --output results/report
python -m paper atlas --prepared results/prepared --primary results/primary \
  --ppc results/ppc --output results/report/spectrum-atlas.pdf
```

Reports use complete cohorts and reject missing scientific fits. `--allow-partial`
is available explicitly for a small primary preview; its report is marked partial.
CSV tables have TeX counterparts. Catalog B is written as all-object and
reported-object CSVs with explicit HPD intervals; the atlas covers detections
and expert-selected non-detections. Plots are saved as PDF and PNG.
[Results map](docs/results.md) connects these outputs to all main and supplementary
results. Reports can be regenerated from saved clean-format outputs without
repeating fits; distribute those outputs as a separate archive if desired.

## Scope and validation

This is a fresh, linear implementation of the finalized scientific workflow,
not a replay of revision history. A full rerun has **not** been performed here.
Full-cohort numerical agreement and all optional sampler/runtime measurements
must be checked before replacing submitted numerical results. Randomized
multivariate-normal integration and Monte Carlo simulations need not be bitwise
identical across machines. Tests and executed checks are recorded in
[verification](docs/verification.md). The manuscript and existing analysis
working directories are not modified by this repository.
