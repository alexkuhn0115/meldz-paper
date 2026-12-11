# Reproduction guide

- [Data inputs](#data-inputs)
- [Computational setup](#computational-setup)
- [Results map](#results-map)
- [Verification](#verification)

## Data inputs

### PASSAGE spectra

Supply the combined Par028 `spec1D.fits` products used by Huberty et al. (2026)
and set `RAW_SPECTRA` in `settings.py` (or the `PASSAGE_SPECTRA` environment
variable). Image reduction and extraction precede this analysis; observed
spectra and raw images are not bundled.

`data/cohort.csv` identifies the 3,392 spectra, including 279 expert selections,
and records filenames, FITS checksums, selection labels, quality flags and
reference redshifts. Script 01 verifies the input checksums and retains
measurements strictly within (1.013, 1.283), (1.330, 1.671) and (1.751, 2.240)
micrometers, using the combined unversioned filter extensions. Flux is the
Grizli flux minus contamination; flux and errors are multiplied by 1e20.
Prepared CSV columns include `object_id`, `filter`, `wavelength`, `flux` and `err`.

The fixed cohort was screened for finite flux, positive error, adequate coverage
(minimum 43/54/77 cells across the three regions), and at most one internally
missing cell. Complete coverage gives 245 retained measurements. Model
alternatives use the same cohort.

`data/simulation_sources.csv` defines the 274 simulation-source galaxies;
`data/timing_panel.csv` fixes the 20-object uniform timing sample (seed
20261121); `data/visual_assessments.csv` records five visual assessments.
Visual judgments do not alter the detection rule. These metadata and reference
labels are distinct from the observed spectra; their redistribution remains
subject to the relevant data permissions.

### Independent COSMOS matches

Supply the unique-source FITS catalog and survey lookup from the first release
of the COSMOS spectroscopic compilation, Khostovan et al. (2026), ApJS 282, 6
([DOI](https://doi.org/10.3847/1538-4365/ae1cb9)). Set `COSMOS_CATALOG` and
`COSMOS_SURVEYS` in `settings.py`.

Script 03 (`--method external`) reads target RA/DEC from the spectral FITS
headers and writes normalized `positions.csv` and `cosmos.csv` under
`results/external-inputs/`. It retains catalog provenance, marks quality flags
3 and 4 as reliable, and excludes PASSAGE- or NIRISS-derived measurements from
independent validation.

Matching uses a 0.3-arcsecond radius. An evaluable match requires exactly one
candidate, no catalog entry shared with another analyzed galaxy, reliable
independent provenance, and `0 < z_spec <= 4`. The output retains excluded and
ambiguous cases with an explicit `evaluable` indicator. External matches are
needed only for independent validation, not for fitting or simulations.

## Computational setup

Script 07 specifies the integration methods, settings and seeds. The integration
examples are 02896, 01675 and 02263, with seeds 101, 202 and 303 for stochastic
methods. All methods use the analytically marginalized MZ likelihood and the
stored primary variance. These are conditional integration benchmarks, not
four-model detection analyses.

### Python integration methods

```sh
python -m pip install -r requirements-integration.txt
python scripts/07_computational_comparisons.py --part integration
```

Use `--methods primary_grid coarse_grid` to select comparisons. Each run uses a
fresh process and records evidence, weighted posterior samples or nodes, runtime,
evaluation count and peak process memory. Exceeding an evaluation or time limit
raises an error rather than marking a run complete.

The `--part variance` comparisons integrate over the proper log-uniform prior
on sigma2 from 1e-4 to 1e4. Grid/GL rules cover this support with finer panels
near the plug-in estimate, using 48 or 96 nominal variance nodes. Fine GL uses
64,000 redshift-width evaluations per variance node; static Dynesty integrates
all three parameters.

### Pigeons parallel tempering

Use the same Python environment for Julia/PythonCall and the main analysis:

```sh
export JULIA_PYTHONCALL_EXE="$(command -v python)"
export JULIA_CONDAPKG_BACKEND=Null
julia --project=helpers/integration/julia -e 'using Pkg; Pkg.instantiate()'
python scripts/07_computational_comparisons.py --part pigeons
```

The sampler call is in `helpers/integration/pigeons.jl`; the adjacent bridge
connects the uniform unit-square reference to the Python likelihood. The Python
output helper maps samples back to redshift and width. The Julia manifest
records the environment tested with Julia 1.12.6 and Pigeons 0.4.11.

Runs use ten chains, ten rounds, serial execution, and a slice explorer with
`w=0.25` and `n_passes=1`, matching the reported benchmarks. Inspect round trips,
directional evidence estimates and agreement across seeds before interpreting
convergence. The entry point also accepts prepared CSV, primary-fit directory,
output directory, and optional seed and round count as positional arguments;
use `julia --project=helpers/integration/julia helpers/integration/pigeons.jl --help`.

### Timing and subset runs

The timing comparison uses `data/timing_panel.csv`: 20 uniformly sampled
spectra, each fitted in a fresh process. MELDz includes variance estimation and
all four models. MELDz and template fitting use eight workers; CWT-LS uses one.
Existing timing fits are rejected. CWT times are summarized separately for
detections and non-detections because only detections proceed to least squares.
Hardware and worker allocations should accompany reported timings.

Most fitting scripts accept `--objects`; script 04 interprets these as
simulation-source IDs and fits all cases for those sources. Use a separate
results directory for previews:

```sh
MELDZ_RESULTS=/path/to/preview python scripts/02_fit_models.py --objects 02896 --workers 1
```

Cluster jobs can process disjoint object lists under the site's scheduler.
Generate the simulation registry once, before launching parallel fits. Script 08
records method/object/seed coverage in `computational_coverage.csv`, including
partial computational studies.

## Results map

The tables below connect paper results to the numbered scripts and generated
outputs. Supplement A, Sections S.1-S.4, contains the derivations implemented
in the separate MELDz package.

### Figures

| Document | Figure artifact | Script |
|---|---|---|
| Main | `02896_spectrum_line_identifications.pdf` | `08_make_tables_and_figures.py` |
| Main | `simulated_redshift_posterior_current.pdf` | `06_predictive_checks.py --part illustration` |
| Main | `redshift_comparison_strong_support.pdf` | `08_make_tables_and_figures.py` |
| Main | `redshift_MAP_coverage_histograms.pdf` | `08_make_tables_and_figures.py` |
| Main | `01675_mode_comparison.pdf` | `08_make_tables_and_figures.py` |
| Main | `free_feature_safeguards.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `HPD_all_detections_expert.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `HPD_all_detections_nonexpert.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `simulation_scatter_baseline.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `simulation_generating_pairs_02406.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `simulation_break_false_report.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `prior_balmer_profiles.pdf` | `06_predictive_checks.py --part priors` |
| Supplement A | `sensitivity_intensity_maps.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_intensity_width_ratios.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_redshift_prior_maps.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_redshift_prior_width_ratios.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_background_maps.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_background_width_ratios.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `sensitivity_profile_width_ratios.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `threshold_agreement.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `residual_assessment.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `disagreement_ppc_00211.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `disagreement_ppc_01107.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `disagreement_ppc_01675.pdf` | `08_make_tables_and_figures.py` |
| Supplement A | `disagreement_ppc_03102.pdf` | `08_make_tables_and_figures.py` |

Figure generation requires prepared spectra and the corresponding saved fits,
comparisons, simulations or predictive checks. The simulated break example is
selected from detected background-only controls with an injected break. The
additional 02169 illustration in Supplement A, Section S.13, is assembled
separately from conditional fits and is not exported by script 08.

### Tables and catalogs

| Result | Source command/results | Output |
|---|---|---|
| Main Table 1: intensity priors | Finalized package setup | `intensity_priors.csv` |
| Main Table 2 and detection/redshift discussion | Primary fits and cohort labels | `catalog.csv`, `detection_summary.csv`, `model_preferences.csv` |
| S.5 integration comparison, Table S.1 | Benchmarks including Pigeons | `integration_comparison.csv`; native samples/weights and resources per run |
| S.5 variance integration, Table S.2 | Variance command | `variance_integration.csv`, variance-integrated posteriors and HPDs |
| S.5 runtime comparison, Table S.3 | Timing panel and cohort fit timers | `runtime_summary.csv`, individual method timing CSVs |
| S.6 rest-frame wavelengths, Table S.4 | Package line inventory | `intensity_priors.csv` (`rest_um` column) |
| S.7 CWT threshold/ranking checks, Table S.5 | CWT 5/7/10 and saved seed fits | `competitor_comparison.csv`, `cwt_candidate_sensitivity.csv` |
| S.8 external comparisons, Table S.6 | Raw external preparation and match | `external_matches.csv`, `external_summary.csv` |
| S.8 observed HPD sets | Primary posterior/HPD files | `catalog.csv`, HPD figures |
| S.9 detection, false detections and accuracy, Tables S.7/S.9/S.10/S.11 | Identical generated spectra for the stated methods | `simulation_performance.csv`, `simulation_cases.csv` |
| S.9 HPD containment and widths, Tables S.8/S.12 | Detected simulated spectra | `simulation_hpd.csv` |
| S.10 intensity/background sensitivity, Tables S.13/S.16 | Declared refit recipes | `sensitivity_summary.csv`, `sensitivity_pairs.csv` |
| S.10 redshift priors, Table S.14 | Reweighted primary posteriors | `redshift_prior_sensitivity.csv` |
| S.10 model priors, Table S.15 | Reweighted four-model evidences | `model_prior_sensitivity.csv` |
| S.10 line width, cell averaging and grid checks | Profile and numerical recipes | `sensitivity_summary.csv`, `sensitivity_pairs.csv` |
| S.10 reporting cutoff | Primary probabilities over declared cutoffs | `cutoff_sensitivity.csv` |
| S.11 residual diagnostics | Modal-model PPCs; separate conditional examples | `predictive_diagnostics.csv`, per-cell `wavelength.csv` |
| S.11 visual assessments | Recorded visual assessment | `data/visual_assessments.csv`; fitted-spectrum diagnostics |
| S.12 disagreements, Table S.17 | Detected expert-reference disagreements | `disagreements.csv`, conditional fits and posterior plots |
| Supplement B | Primary fits | `catalog.csv`, `reported_catalog.csv`, `redshift-catalog.pdf` |
| Supplement C | Primary fits, prepared spectra, modal PPCs | `spectrum-atlas.pdf` |
| Supplement D | This repository and pinned MELDz | Source plus separately supplied data/results |

Script 08 writes outputs under `results/report/` and records computational-study
coverage in `computational_coverage.csv`. CSVs retain the underlying counts,
denominators and uncertainty summaries. Template fitting has no detection rule
or control false-positive rate.

MAP agreement uses the strict tolerance `0.01 * (1 + z_reference)`. HPD
agreement means intersection with that neighborhood; exact containment means
containing the reference value itself. Paired sensitivity comparisons use
spectra detected under both settings.

See [verification](#verification) for the scope of completed checks and
differences between regenerated outputs and the submitted results.

## Verification

The workflow pins MELDz 0.2.0 at commit
`99b56c33ffa3b353da24919e756bf9a350a72cd2`. The installation command is in the
README; `data/package_version.json` records checksums for all eight package
modules. New fits verify these checksums and record their configuration and
input fingerprint. Use a fresh results directory when changing the package pin
or analysis settings; existing fits retain their original fingerprints.

### Completed checks

As of 11 December 2026:

- All 26 workflow tests and 133 package tests passed. Workflow tests use
  synthetic measurements and cover numerical rules, saved-fit integrity,
  reweighting, variance integration, matching and the numbered entry points.
- Full-grid fits using the current and previously pinned package were compared
  for 02896, 01168 and 02585. Model setups, estimated variances, selected models,
  detection decisions, MAP redshifts and 99.73% HPD endpoints were unchanged.
  The largest integrated log-evidence difference was 2.87e-5; posterior model
  probabilities differed by at most 4.66e-10.
- All 405 likelihood evaluations with identical multivariate-normal random
  seeds matched exactly, covering the primary specification and four
  sensitivity settings. Thirty seeded predictive draws per model and spectrum
  agreed in conditional means within 1.2e-13.
- Julia confirmed the reported Pigeons explorer settings, `w=0.25` and
  `n_passes=1`.

Run the workflow checks with:

```sh
python -m unittest discover -s tests
```

### Reproduction scope

These checks establish compatibility and selected numerical agreement, not a
full rerun of the 3,392-spectrum analysis, simulations, sensitivity studies,
predictive checks or computational benchmarks. Fresh-environment installation
also requires independent verification. Sampler interface checks alone do not
establish convergence on the astronomical targets.

The workflow uses the finalized model throughout. Supplement A, Section S.5,
explicitly retains earlier doublet-prior allocations for the published
integration and variance-integration benchmarks. Numerical results can also
vary slightly because of finite simulation samples and randomized
multivariate-normal probability calculations. Generated figures may differ in
layout from the submitted versions.
