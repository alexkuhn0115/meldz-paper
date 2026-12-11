# Verification and reruns

This is a reorganization of the clean finalized workflow into eight numbered
scripts and shared helpers. It uses MELDz 0.2.0, commit `99b56c3`.
The package pin and numerical checks are described below.

The previous workflow passed 147 package tests and bounded checks of fitting,
CWT/template comparisons, simulations, predictive checks, integration adapters,
reports and the atlas. Those checks are useful provenance, not a claim that
every full scientific analysis was rerun from this copy.

Checks of the simplified copy are recorded after implementation below. Manuscript files and the MELDz package are not modified. The tests use synthetic
measurements; no observed spectra are committed for validation.

A full 3,392-object rerun, every sensitivity/simulation/PPC experiment, the three
astronomical integration/variance benchmarks, Pigeons and the 20-object timing
panel still require full rerunning before replacing publication numbers.
Optional sampler checks alone do not establish convergence on the real targets.
Installation in fresh environments should also be checked independently.

Run the automated checks with `python -m unittest discover -s tests`.

## Executed for this copy

- All 24 tests pass: the retained numerical/manifest checks, safe help commands
  for all eight scripts, direct Python settings, valid CWT non-detection panels,
  partial runtime-panel labeling, and fresh-process integration measurements.
- Primary settings, all 25 sensitivity alternatives and all nine Python
  integration settings match the previous repository exactly. Numerical helper
  formulas were retained; the changes are organization, settings access, entry
  scripts, the reviewed non-detection display and per-run process isolation.
- Script 02 completed the full primary grid for observed spectrum 02896. MAP
  redshift 1.870 and fitted variance were unchanged from the previous clean
  workflow. The largest paired log-evidence difference was approximately 0.00027,
  consistent with the stochastic MVN calculation; this is not a timing benchmark.
- Script 03 completed template fitting and CWT at all three thresholds on 02896.
  A bounded 30-draw modal predictive check supplied a partial report and atlas
  through script 08. The production draw/ESS settings were not reduced in source.
- Representative PDF/PNG report outputs were rendered in the predecessor
  workflow; this copy's report and atlas generated successfully. Full visual
  comparison of every final publication figure remains part of the full rerun.
- SHA-256 checks confirm all 86 tracked files in the original meldz-paper
  directory are unchanged. No raw inputs, generated fits or development source
  archives were copied into this source tree.

Review identified and fixed three issues: legitimate CWT non-detections no longer
require a fitted curve, partial computational studies have explicit coverage
labels, and integration runs use fresh processes for meaningful peak-memory
measurements. These corrections do not modify the inferential model.


## Source replacement

On 23 November 2026, the numbered-script source replaced the earlier layout in
`meldz-paper`. The earlier tracked source was backed up separately before
replacement. The existing Git history/remotes and ignored local inputs/results
were preserved. The original-file checks above describe verification before this
authorized replacement, rather than a claim that the earlier layout is current.

The fitter width is now stated directly as an initial FWHM of 4.7 pixels.
Regression checks preserve the previous fitter size, initial width and bounds;
the unused fixed-CWT-width constant was removed. A one-spectrum CWT check
preserved the detection/candidate results and redshift to floating-point precision.

The integration readability refactor was checked with seeded toy targets for
primary-grid, Gauss-Legendre, static/dynamic Dynesty and Particles. Every saved
array and all non-timing result fields were identical before and after the
reorganization. These small checks do not replace the astronomical benchmarks.

The Gauss-rule construction now uses named redshift panels, explicit interval
mapping and separate width weights. Node arrays, their order and prior-weighted
integration factors match exactly for both paper rules and a small check.
Additional tests verify prior normalization and an analytically known integral.


## Pigeons restructuring checks (29 November 2026)

Pigeons now sits beside the other integration methods. Its entry script shows
setup, the native sampler call and output extraction; the nearby bridge supplies
only the reference distribution and Python likelihood connection. The dependency
manifest records the tested Julia environment.

All 24 Python checks pass, including the updated launcher paths and declared
seeds/rounds. A fresh two-round toy comparison against the previously committed
bridge produced identical samples, stepping-stone estimates, likelihood-call
counts and round trips. Those checks used w=0.25 and the package's default
three passes. The reproduction code now uses one pass to match the reported
paper benchmarks; chains, production rounds, serial execution and recorders
are unchanged. A one-round synthetic-spectrum check exercised the complete
Julia entry and exported finite evidence and normalized physical-coordinate
samples. These are plumbing/parity checks; the production paper benchmarks were
not rerun.


## Current package pin (11 December 2026)

The workflow now pins MELDz commit `99b56c33ffa3b353da24919e756bf9a350a72cd2`
(version 0.2.0). Source checksums cover all eight Python modules in `meldz/`,
including plotting and quadrature. The README installs this exact Git revision.

Compared with the previous pin (`5560b43`):

- All 26 paper-workflow tests and all 133 current package tests passed.
- Full primary redshift and free-feature grids were evaluated with both versions
  for observed spectra 02896, 01168 and 02585. The model setups, estimated
  variances, selected models, detection decisions, conditional MAP redshifts and
  99.73% HPD endpoints were unchanged. The selected models were MZ, MF and MD,
  respectively.
- Across these fits, the largest absolute difference in an integrated log
  evidence was 2.87e-5; posterior model probabilities differed by at most
  4.66e-10. Unseeded multivariate-normal probability calculations introduce
  small differences in grid values and posterior weights.
- With the multivariate-normal calculation seeded identically for each
  evaluation, all 405 tested marginalized log likelihoods matched exactly.
  These covered the three spectra, nine redshifts, three widths, and the primary,
  intensity-scale, background-basis, cell-averaging and no-Balmer settings.
  Model setups also matched exactly across these settings.
- Thirty seeded predictive draws under each of the four models were compared
  for each spectrum. Conditional mean draws agreed to within 1.2e-13.

These checks support compatibility with the current package; they are not a
full-cohort or full-simulation rerun and do not replace the manuscript results.
Existing saved fits retain their original package fingerprint. Use a fresh
results directory for new runs against this pin rather than changing that
fingerprint or overwriting the saved fits.
