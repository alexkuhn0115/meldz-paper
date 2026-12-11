# Reproduction guide

- [Data inputs](#data-inputs)
- [Results map](#results-map)

## Data inputs

### PASSAGE spectra

Before running script 01, place the Par028 Grizli-extracted `spec1D.fits` files
used in the PASSAGE analysis in `inputs/spectra/`.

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

To reproduce the external redshift comparison, download the unique-source FITS
catalog and accompanying survey list from the
[COSMOS data repository](https://github.com/cosmosastro/speczcompilation/tree/main/specz_compilation).
Use the first release of Khostovan et al. (2026;
[DOI](https://doi.org/10.3847/1538-4365/ae1cb9)) and save the files as
`inputs/cosmos_unique.fits` and `inputs/cosmos_surveys.txt`, respectively. Then run:

```sh
python scripts/03_compare_methods.py --method external
```

The script matches the PASSAGE galaxies to reliable, independent spectroscopic
redshifts using the criteria described in Supplement A, Section S.8.1.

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
