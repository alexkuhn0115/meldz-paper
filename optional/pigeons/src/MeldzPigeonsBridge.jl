module MeldzPigeonsBridge
using PythonCall, Pigeons, Random
export Target, python_call_count

struct Target
    py_target::Py
    np::Py
end
struct UnitSquareReference end

function (target::Target)(x::AbstractVector)::Float64
    length(x) == 2 || throw(ArgumentError("two unit coordinates required"))
    all(isfinite, x) && all(0 .<= x .<= 1) || return -Inf
    return pyconvert(Float64, target.py_target.unit_log_likelihood(target.np.array(x)))
end
(::UnitSquareReference)(x::AbstractVector) =
    length(x) == 2 && all(isfinite, x) && all(0 .<= x .<= 1) ? 0. : -Inf
Pigeons.default_reference(::Target) = UnitSquareReference()
Pigeons.default_explorer(::Target) = Pigeons.SliceSampler(w=0.25, n_passes=1)
Pigeons.initialization(::Target, rng::AbstractRNG, ::Int) = rand(rng, 2)
Pigeons.sample_iid!(::UnitSquareReference, replica, shared) = (rand!(replica.rng, replica.state); nothing)
python_call_count(target::Target) = pyconvert(Int, target.py_target.n_likelihood_calls)
end
