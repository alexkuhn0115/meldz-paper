# Finalized package and paper reproduction

## Agreed design

Keep all existing working directories unchanged. Develop the package in
`meldz-finalized` and the paper workflow in the separate `meldz-paper` repository.
Use one finalized model throughout; no legacy runs, copied results as numerical
inputs, analysis-side patches to MELDz internals, or a separate dip-model update stage. The reusable package
owns all statistical construction. Paper code owns cohorts, experiments, scoring,
plots and tables. Do not launch a full scientific rerun or publish remotely.

## Implementation plan

1. Update the package's JWST defaults: zero-centered intercept, retained interior
   knots plus boundary knots, PASSAGE doublet allocations, and a public four-model
   fitting call. Test against direct construction and saved representative fits.
2. Create a linear paper workflow: data preparation; primary four-model fits;
   automated competitors and external matches; simulations; sensitivity;
   predictive checks; computational comparisons; reports, catalogs and atlas.
3. Use ordinary editable configurations for intentional alternatives, one output
   format, resumable per-object jobs and optional generic Slurm array wrappers.
   Keep input data and large results outside Git; document external dependencies.
4. Map every main/supplementary table and figure to its command and inputs.
   Support regenerating reports from saved clean-format outputs without refitting.
5. Verify portable imports, no old-directory dependencies, meaningful unit tests
   and small numerical examples. Record what actually ran and what still needs
   full rerunning. No bitwise numerical promises or overly strict tolerances.

## Checks

Test physical constraints, prior total means/scales, exact background basis,
shared variance across four models, independent inputs to competitors, complete
cohort aggregation, and reproducible simulation seeds. Test missing inputs and
resume compatibility. Preserve source directories and the manuscript unchanged.
