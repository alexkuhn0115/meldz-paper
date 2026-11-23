# Computing

## Integration comparison

`run_benchmarks.py` uses the same finalized two-dimensional marginalized MZ
likelihood for every method, with the saved current primary variance. There is
no separate background or intensity implementation in any sampler adapter.
The default examples are 02896, 01675 and 02263. All sampler seeds are explicit;
deterministic quadrature runs once per grid. Results include elapsed time,
likelihood evaluations, evidence estimates, posterior samples/weights and peak
process memory. Nested sampling accepts its documented dlogz options via
`python -m paper benchmark --options '{"dlogz":0.1}' ...`. Increasing tolerance
permits more numerical variation; compare estimates and posterior summaries
with the refined grid before drawing conclusions. A budget failure is an error,
not an ordinary completed result.

For Pigeons.jl parallel tempering, use Julia with PythonCall pointed to the
same Python environment and the repository on PYTHONPATH:

```sh
export JULIA_PYTHONCALL_EXE="$(command -v python)"
export JULIA_CONDAPKG_BACKEND=Null
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
julia --project=integration-julia -e 'using Pkg; Pkg.instantiate()'
julia --project=integration-julia scripts/run_pigeons.jl \
  results/prepared/01675.csv results/primary/01675 results/benchmarks/pigeons/seed-101/01675 101 10
```

The paper setting uses ten chains and ten rounds. Repeat the declared objects/seeds for the comparison. Inspect round trips,
directional evidence estimates and repeated-seed agreement; fixed rounds alone
do not establish convergence. The Julia bridge evaluates the same Python target.

The variance comparison integrates a log-uniform prior over sigma2 between
1e-4 and 1e4, using four-point Gauss-Legendre rules on log-variance panels covering the full
prior support, with finer panels around the plug-in estimate. This usually gives
48 nodes; the 96-node check doubles each panel's resolution. Fine GL uses the
64,000-point redshift-width rule and interpolates its marginal density to spacing
0.00025 for HPD construction. Static nested sampling also integrates variance
with the same proper prior. Repeat with more
variance nodes to assess numerical stability. It compares conditional MZ
redshift uncertainty; it is not an assessment of four-model detection under a
continuous variance prior.

## Matched fitting times

The panel in data/timing_panel.csv is a uniform sample of 20 spectra, seed
20261121. Every method receives these same prepared inputs. Use fresh output
directories and run each command in the appropriate environment:

```sh
python scripts/run_timing.py --prepared results/prepared --output results/timing --method meldz --workers 8
python scripts/run_timing.py --prepared results/prepared --output results/timing --method template --workers 8
# In meldz-paper-cwt:
python scripts/run_timing.py --prepared results/prepared --output results/timing --method cwt --workers 1
```

Fit timers exclude output export and include native worker startup. CWT-LS is
serial and skips least-squares fitting when no candidate survives; report its
detection/non-detection times separately. Record hardware, operating system,
environment and allocated workers. To add timing tables to a report, concatenate
the three *_timings.csv files into one CSV and pass it as --timings. Full-cohort
times are available directly in primary/competitor summaries; keep the hardware
and allocation context when comparing cluster and laptop measurements.

## Optional Slurm arrays

The ordinary CLI also accepts --task-index. No controller, automatic scheduler
submission or site-specific account is required. For example:

```sh
export PAPER_ROOT="$PWD"
export PYTHON="$(command -v python)"
export PREPARED="$PWD/results/prepared"
export OUTPUT="$PWD/results/primary"
export TASK_OFFSET=0
sbatch --account=YOUR_ACCOUNT --partition=YOUR_PARTITION --array=0-499%64 scripts/array.sbatch
```

Use offsets 0,500,...,3000 with array lengths 500,...,392 to cover all 3,392
objects if the site's array-size limit requires it. To run a sensitivity,
set STAGE=sensitivity and OUTPUT to results/sensitivity and pass
`--primary results/primary --variant NAME` after the sbatch script. Use the same
pattern for predictive checks, competitors, simulation manifests and benchmarks.
Do not infer completion from an empty scheduler queue: report aggregation checks
that all expected scientific outputs exist. Retry only failed/missing indices.
