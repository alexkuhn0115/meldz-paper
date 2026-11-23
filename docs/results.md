# Results map

The commands in the README cover the results below. Analytical derivations in
Supplement A Sections S.1–S.4 are implemented in the separate MELDz package;
they do not require an additional experiment. Figures are regenerated from
clean-format inputs/results rather than copied from the manuscript.

## Figures

| Document | Figure artifact | Command | Generator |
|---|---|---|---|
| Main | `02896_spectrum_line_identifications.pdf` | `report` | `paper/figures.py` |
| Main | `simulated_redshift_posterior_current.pdf` | `illustration` | `paper/illustration.py` |
| Main | `redshift_comparison_strong_support.pdf` | `report` | `paper/supplement_figures.py` |
| Main | `redshift_MAP_coverage_histograms.pdf` | `report` | `paper/figures.py` |
| Main | `01675_mode_comparison.pdf` | `report` | `paper/figures.py` |
| Main | `free_feature_safeguards.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `HPD_all_detections_expert.pdf` | `report` | `paper/figures.py` |
| Supplement A | `HPD_all_detections_nonexpert.pdf` | `report` | `paper/figures.py` |
| Supplement A | `simulation_scatter_baseline.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `simulation_generating_pairs_02406.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `simulation_break_false_report.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `prior_balmer_profiles.pdf` | `prior-profiles` | `paper/figures.py` |
| Supplement A | `sensitivity_intensity_maps.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_intensity_width_ratios.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_redshift_prior_maps.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_redshift_prior_width_ratios.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_background_maps.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_background_width_ratios.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `sensitivity_profile_width_ratios.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `threshold_agreement.pdf` | `report` | `paper/supplement_figures.py` |
| Supplement A | `residual_assessment.pdf` | `report` | `paper/figures.py` |
| Supplement A | `disagreement_ppc_00211.pdf` | `report` | `paper/figures.py` |
| Supplement A | `disagreement_ppc_01107.pdf` | `report` | `paper/figures.py` |
| Supplement A | `disagreement_ppc_01675.pdf` | `report` | `paper/figures.py` |
| Supplement A | `disagreement_ppc_03102.pdf` | `report` | `paper/figures.py` |

`config/artifacts.json` gives the corresponding output paths. Primary plots
require all prepared observations; comparison, simulation and sensitivity plots
require those optional result roots passed to `report`. The simulation break
example is selected from detected background-only controls with an injected break.

## Tables and numerical discussion

| Result | Source command/results | Output |
|---|---|---|
| Main Table 1: intensity priors | Finalized package setup | `intensity_priors.csv` |
| Main Table 2 and detection/redshift discussion | Primary fits and cohort labels | `catalog.csv`, `detection_summary.csv`, `model_preferences.csv` |
| S.5 integration comparison, Table S.1 | Benchmarks including Pigeons | `integration_comparison.csv`; native samples/weights and resources per run |
| S.5 variance integration, Table S.2 | Variance command | `variance_integration.csv`, variance-integrated posteriors and HPDs |
| S.5 runtime comparison, Table S.3 | Timing panel and cohort fit timers | `runtime_summary.csv`, individual method timing CSVs |
| S.6 CWT threshold/ranking checks, Table S.4 | CWT 5/7/10 and saved seed fits | `competitor_comparison.csv`, `cwt_candidate_sensitivity.csv` |
| S.7 external comparisons, Table S.5 | Raw external preparation and match | `external_matches.csv`, `external_summary.csv` |
| S.7 observed HPD sets | Primary posterior/HPD files | `catalog.csv`, HPD figures |
| S.8 detection, false detections and accuracy, Tables S.6/S.8/S.9/S.10 | Identical generated spectra for the stated methods | `simulation_performance.csv`, `simulation_cases.csv` |
| S.8 HPD containment and widths, Tables S.7/S.11 | Detected simulated spectra | `simulation_hpd.csv` |
| S.9 intensity/background sensitivity, Tables S.12/S.15 | Declared refit recipes | `sensitivity_summary.csv`, `sensitivity_pairs.csv` |
| S.9 redshift priors, Table S.13 | Reweighted primary posteriors | `redshift_prior_sensitivity.csv` |
| S.9 model priors, Table S.14 | Reweighted four-model evidences | `model_prior_sensitivity.csv` |
| S.9 line width, cell averaging and grid checks | Profile and numerical recipes | `sensitivity_summary.csv`, `sensitivity_pairs.csv` |
| S.9 reporting cutoff | Primary probabilities over declared cutoffs | `cutoff_sensitivity.csv` |
| S.10 local PPP runs and residual diagnostics | Modal-model PPCs; separate conditional examples | `predictive_diagnostics.csv`, per-cell `wavelength.csv` |
| S.10 visual assessments | Recorded human inspection | `data/visual_assessments.csv`; atlas |
| S.11 disagreements, Table S.16 | Detected expert-reference disagreements | `disagreements.csv`, conditional fits and posterior plots |
| Supplement B | Primary fits | `catalog.csv`, `reported_catalog.csv`, `redshift-catalog.pdf` |
| Supplement C | Primary fits, prepared spectra, modal PPCs | `spectrum-atlas.pdf` |
| Supplement D | This repository and pinned MELDz | Source plus separately supplied data/results |

Every exported CSV also has a TeX table counterpart. Tables retain numerators,
denominators, Monte Carlo standard errors and Wilson intervals in numeric
columns so publication formatting does not hide the calculations. Template
fitting has no detection count or control false-positive rate.

The deterministic score definitions use the 0.01(1+z_reference) tolerance,
with strict MAP agreement, HPD intersection with its neighborhood, and exact
reference containment reported separately. Sensitivity comparisons use jointly
detected spectra for paired MAP/HPD changes. The same strict reporting cutoff
is applied to primary and alternative four-model probabilities.

After a full rerun, check this map against the manuscript before replacing
numbers. New simulations use the declared seeds directly; finite Monte Carlo
samples and stochastic MVN integration can cause small numerical differences.
