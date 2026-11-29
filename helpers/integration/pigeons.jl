"""
Parallel-tempering comparison using Pigeons and the same Python MELDz likelihood.

Usage:
    julia --project=helpers/integration/julia helpers/integration/pigeons.jl \
        prepared.csv primary-folder output-folder [seed] [rounds]

Script 07 calls this entry point for the three example spectra and seeds.
"""

# Match the single-threaded numerical libraries used by the other benchmarks.
for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)
    ENV[variable] = "1"
end

using PythonCall
using Pigeons
include(joinpath(@__DIR__, "pigeons_bridge.jl"))
using .MeldzPigeonsBridge


function run_pigeons(target; seed=101, n_rounds=10, show_report=true)
    # Standard Pigeons parallel tempering. The bridge uses a slice explorer
    # with w=0.25 on the unit square; other explorer settings use defaults.
    return Pigeons.pigeons(
        target=target,
        seed=seed,
        n_chains=10,
        n_rounds=n_rounds,
        multithreaded=false,
        record=[Pigeons.traces; Pigeons.record_online()],
        show_report=show_report,
    )
end


function main(args=ARGS)
    usage = "Usage: pigeons.jl prepared.csv primary-folder output-folder [seed] [rounds]"
    if args == ["--help"]
        println(usage)
        return
    end
    3 <= length(args) <= 5 || error(usage)
    spectrum_file, primary_folder, output_folder = args[1:3]
    seed = length(args) >= 4 ? parse(Int, args[4]) : 101
    n_rounds = length(args) >= 5 ? parse(Int, args[5]) : 10

    # 1. Reuse the Python model, priors and stored primary variance estimate.
    numpy = pyimport("numpy")
    pandas = pyimport("pandas")
    model = pyimport("helpers.integration.target")
    files = pyimport("helpers.common")
    data = pandas.read_csv(spectrum_file, dtype=pydict(object_id="str"))
    primary_fit = files.read_json(joinpath(primary_folder, "summary.json"))
    variance = primary_fit["sigma2"]
    cdf_options = files.configuration()["mvn_cdf"]
    python_target = model.MeldzTarget.from_data(
        data,
        variance,
        cdf_options,
        max_calls=4000000,
        max_seconds=7200.0,
    )
    target = Target(python_target, numpy)

    # 2. Sample redshift/width prior coordinates with Pigeons.
    # Background coefficients and line intensities are already marginalized.
    started = time_ns()
    pt = run_pigeons(target; seed=seed, n_rounds=n_rounds)

    # 3. Extract native samples, evidence estimates and round-trip diagnostics.
    # Python's output helper maps samples back to physical (z, delta) coordinates.
    draws = collect(Pigeons.get_sample(pt))
    unit_samples = [Float64[draw[1], draw[2]] for draw in draws]
    evidence_pair = Pigeons.stepping_stone_pair(pt)
    round_trips = Pigeons.n_round_trips(pt)
    mkpath(output_folder)
    save_results = pyimport("helpers.integration.pigeons").finish
    elapsed_seconds = (time_ns() - started) / 1e9
    save_results(
        python_target,
        output_folder,
        pylist(pylist.(unit_samples)),
        pylist(collect(evidence_pair)),
        elapsed_seconds,
        seed,
        n_rounds,
        round_trips,
    )
end


# Including this file for a check does not launch a data analysis.
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
