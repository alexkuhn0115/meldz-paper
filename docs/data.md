# Data inputs

## PASSAGE

Supply the combined Par028 `spec1D.fits` products used by the PASSAGE analysis
(Huberty et al., 2026) and its expert-redshift catalog. The paper begins with
these Grizli-extracted spectra; image reduction/extraction is outside this
reproduction. No raw images or observed spectra are bundled with this repository.

`data/cohort.csv` fixes the study IDs, spectrum filenames, raw FITS SHA-256
checksums, expert selection, quality flag and reference redshift. There are
3,392 spectra: 279 expert-selected and 3,113 others. The eligibility screen
requires adequate coverage in all three regions (minimum 43/54/77 cells),
finite flux and positive error, and at most one internally missing cell.
Preparation then keeps measurements strictly inside (1.013,1.283),
(1.330,1.671), (1.751,2.240) micrometers. Complete coverage gives 245 retained
measurements. Only combined unversioned filter extensions are used.

The prepared columns are object_id, filter, wavelength, flux, err, plus any
additional informational columns returned by the package. Flux is Grizli flux
minus contamination; flux/error are multiplied by 1e20. Model changes do not
reselect objects. The manifest is study-design metadata, not fitted output.

`simulation_sources.csv` fixes the 274 source galaxies for template reconstructions.
`timing_panel.csv` fixes the uniform random sample of 20 objects (seed 20261121),
chosen before inspecting fit outcomes. `visual_assessments.csv` records human
inspection judgments; these do not alter detection decisions or define truth.

## Independent COSMOS matches

Use Khostovan et al. (2026), COSMOS spectroscopic compilation, first release,
ApJS 282, 6, DOI 10.3847/1538-4365/ae1cb9. Script 03 (`--method external`) reads the unique-source FITS release, its survey
lookup, and target RA/DEC from the primary FITS headers. It uses quality flags
3 and 4 and excludes survey names/references containing PASSAGE or NIRISS.
It writes two normalized CSV files:

* positions.csv: object_id, ra, dec (degrees), using the PASSAGE target positions.
* cosmos.csv: catalog_id, ra, dec, z_spec, reliable, independent, source.

`reliable` and `independent` must be Boolean columns. Translate the release's
quality codes using its documentation, retaining their original values in extra
columns for audit. Exclude PASSAGE and other NIRISS-derived measurements by
setting independent=False. Retain excluded and ambiguous rows in the normalized
catalog. The match command searches within 0.3 arcseconds and records candidate counts, second-neighbor distances and duplicate nearest
assignments. Evaluation requires exactly one candidate, no shared nearest
assignment, reliable independent provenance, and 0 < z_spec <= 4. It exports
every target and the explicit evaluable mask.

An external table with eligible spectroscopic matches is not required for model
fitting or simulations, only for the independent validation results. Spectroscopic
reference values remain estimates; MAP agreement, HPD neighborhood agreement,
and exact containment are separate calculations.
