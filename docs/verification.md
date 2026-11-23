# Verification

Checked on 22 November 2026 with MELDz 0.2.0, revision
`5560b439ea3379811235cc73dd7df7bbbdb85da7`.

## Executed

- MELDz: all 147 tests passed. These include finalized component allocations,
  retained spline knots, exact and inequality constraints, four-model probabilities,
  shared variance, predictive sampling, and native wavelength-cell averaging.
- Paper repository: all 13 tests passed. These check the frozen cohort and panels,
  fit/resume/integrity behavior, paired simulation seeds, simulation-generation
  boundaries, external-match ambiguity, CLI contracts, grid overrides, variance
  integration, and syntax of every owned Python module.
- Read actual extracted spectra through the data-preparation stage. A fresh
  primary fit of 02896 used the full 0.001 redshift and 0.000375-micrometer
  free-feature grids, eight workers and all four models. It returned MAP 1.870.
  A separate comparison with the finalized manuscript fit differed by less than
  0.0002 in each log evidence and approximately 3e-9 in the MZ probability.
- Template fitting and released CWT-LS completed on the same prepared 02896
  observations. CWT-LS returned redshift 1.8716659; its candidate/ranking records
  and fitted curve were checked.
- Generated the complete 60-case paired design for one declared simulation
  source. This is explicitly a preview, not a completed simulation study.
- Ran a small-grid integration CLI check and a bounded variance-integration
  test. Static/dynamic Dynesty and Particles also completed toy-target adapter
  checks with finite evidence estimates and normalized posterior weights.
- Generated one modal-model predictive check, partial report, catalog, individual
  fit, and atlas. The predictive smoke check used 30 draws and disabled the
  production ESS requirement; it does not validate the production Monte Carlo
  precision. The normal study configuration retains 5,000/20,000 draws and
  the 1,000-effective-draw requirement.
- Rendered and inspected representative report and atlas plots, and checked the
  multi-component fit layout. Verified the pinned package sources and local
  documentation links. Checked source formatting and Git whitespace.

The source package is pinned by version and SHA-256, not by a machine-specific
checkout path. No previous fit files are inputs to the fresh workflow.

## Still requires full rerunning

The 3,392-object cohort, all sensitivity variants, full simulation study, full
predictive checks, integration/variance comparisons on the three stated spectra,
Pigeons runs, and the 20-object runtime panel have not been rerun end to end
from this repository. The Julia bridge has not been executed in this check.
Optional samplers were checked as adapters, not as convergence demonstrations
on the astronomical targets. Installation into brand-new environments likewise
remains a useful independent reproducibility check.

Consequently this repository supplies a clean implementation and verified small
examples, rather than a newly reproduced set of publication numbers. Before
replacing manuscript results, rerun the declared studies and compare numerical
summaries using `docs/results.md`. Computational and variance experiments now use
the same finalized model as the main analysis. Newly generated illustrative and
simulation spectra follow the declared seeds; their finite-sample results need
not reproduce earlier random draws exactly. Plot formatting is regenerated from
the numerical outputs and may differ from the submitted layout.

## Repeat the automated checks

```sh
# From the separate meldz checkout, in its environment:
python -m unittest discover -s tests
# From this repository after installing the pinned package:
python -m unittest discover -s tests
```

Raw inputs, generated outputs, development environments and run logs are excluded
from the source repository. Existing manuscript and analysis working directories
were not edited, and nothing was pushed or published.
