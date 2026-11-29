# Optional computational work

Script 07 contains the integration settings, examples and seeds directly.
The examples are 02896, 01675 and 02263; stochastic methods use seeds
101, 202 and 303. Every method evaluates the same analytically marginalized
MZ likelihood with the primary fitted variance. These are integration checks,
not complete four-model comparisons.

Install optional Python samplers in the main environment:

```sh
python -m pip install -r requirements-integration.txt
python scripts/07_computational_comparisons.py --part integration
```

Use `--methods primary_grid coarse_grid` or edit the settings in script 07 to
run selected comparisons. Each integration run uses a fresh process and saves its evidence, weighted
posterior, elapsed time, evaluation count and process memory. A fixed evaluation/time
budget failing is an error, not a completed numerical result.

The variance part uses a proper log-uniform prior over sigma2 from 1e-4 to 1e4.
The grid/GL checks cover the full log-prior support with finer panels around
the plug-in estimate, at 48 and 96 nominal variance nodes. Fine GL uses 64,000
redshift-width evaluations per variance node; static Dynesty integrates all
three remaining parameters. These are conditional redshift-uncertainty checks.
They can be expensive and are separate from the primary fits.

## Pigeons parallel tempering

Julia and PythonCall must use the same Python environment as the main analysis.
Prepare the optional Julia project once, then run the numbered script:

```sh
export JULIA_PYTHONCALL_EXE="$(command -v python)"
export JULIA_CONDAPKG_BACKEND=Null
julia --project=helpers/integration/julia -e 'using Pkg; Pkg.instantiate()'
python scripts/07_computational_comparisons.py --part pigeons
```

The Pigeons files sit beside the other integration methods:

- `helpers/integration/pigeons.jl`: the `Pigeons.pigeons(...)` call first, followed
  by input loading and output extraction in three labeled steps.
- `helpers/integration/pigeons_bridge.jl`: the uniform-prior reference and the
  call into the same marginalized Python likelihood. It contains no custom
  tempering, exchange or evidence-estimation algorithm.
- `helpers/integration/pigeons.py`: maps stored unit coordinates to physical
  redshift/width and writes the common comparison outputs.
- `helpers/integration/julia/`: the dependency project and resolved manifest.
  The manifest records the tested environment with Julia 1.12.6.

Script 07 invokes this Julia entry for each declared spectrum/seed. The run uses
ten chains and ten rounds, with serial execution and standard sample/diagnostic
recorders. The slice explorer uses `w=0.25` on the unit square and the default
three passes in Pigeons 0.4.11. Earlier one-pass results must be distinguished
from results generated with the current setting.

To inspect the Julia entry directly after setting the Python environment above:

```sh
julia --project=helpers/integration/julia helpers/integration/pigeons.jl --help
```

The three required arguments are the prepared spectrum CSV, the primary-fit
folder and the output folder; seed and round count are optional. The Python
likelihood has the same evaluation/time safety limits as the other benchmarks.
Reaching a limit raises an error; it is not an alternative convergence rule.
Inspect round trips, directional evidence and repeated-seed agreement before
interpreting the results. Ten rounds alone do not establish convergence.

## Runtime panel

The timing part uses the fixed 20-object uniform sample in `data/timing_panel.csv`.
Each spectrum runs in a fresh process. MELDz includes variance estimation and
all four models; template fitting uses eight workers and CWT-LS uses one.
Existing timing fits are rejected so resumed work cannot masquerade as a new
measurement. Report CWT detections and non-detections separately, because it
skips least-squares fitting for non-detections. Record the hardware/worker context
when comparing cluster and laptop times. Script 08 combines the three timing files.

## Running subsets or using a cluster

The scripts accept `--objects` to run a fixed subset. Script 04 interprets these
as source-galaxy IDs and fits all generated cases for those sources. A simulation
preview must use its own empty results directory and is excluded from full-study
reporting. Example:

```sh
MELDZ_RESULTS=/path/to/preview python scripts/02_fit_models.py --objects 02896 --workers 1
```

On a cluster, invoke the same scripts for disjoint object lists under the site's
scheduler. Do not generate the simulation registry concurrently in multiple
jobs. There is no automatic submission/controller layer in this repository.

Script 08 writes `computational_coverage.csv` against the declared objects,
settings and seeds. Review this before treating partial comparisons or timing
panels as a complete computational study.

Each integration file starts with its sampling or quadrature calculation.
Option handling, diagnostics and output formatting follow in the same file,
so the main numerical call is visible without navigating between extra modules.
