for variable in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"]
    ENV[variable] = "1"
end
using PythonCall, Pigeons, Random
include(joinpath(@__DIR__, "..", "integration-julia", "src", "MeldzPigeonsBridge.jl"))
using .MeldzPigeonsBridge
length(ARGS) >= 3 || error("Usage: run_pigeons.jl prepared.csv primary-folder output-folder [seed] [rounds]")
np = pyimport("numpy")
pd = pyimport("pandas")
support = pyimport("paper.integration.target")
common = pyimport("paper.common")
data = pd.read_csv(ARGS[1], dtype=pydict(object_id="str"))
record = common.read_json(joinpath(ARGS[2], "summary.json"))
target = Target(support.MeldzTarget.from_data(data, record["sigma2"], common.configuration()["mvn_cdf"], max_calls=4000000, max_seconds=7200.), np)
seed = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 101
rounds = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 10
started = time_ns()
pt = Pigeons.pigeons(target=target, seed=seed, n_chains=10, n_rounds=rounds,
    multithreaded=false, record=[Pigeons.traces; Pigeons.record_online()], show_report=true)
draws = collect(Pigeons.get_sample(pt))
units = [Float64[draw[1], draw[2]] for draw in draws]
pair = Pigeons.stepping_stone_pair(pt)
mkpath(ARGS[3])
finish = pyimport("paper.integration.pigeons").finish
finish(target.py_target, ARGS[3], pylist(pylist.(units)), pylist(collect(pair)),
       (time_ns()-started)/1e9, seed, rounds, Pigeons.n_round_trips(pt))
