"""Connect Pigeons to the Python likelihood without implementing a sampler."""
module MeldzPigeonsBridge

using PythonCall
using Pigeons
using Random

export Target, python_call_count

struct Target
    python_target::Py
    numpy::Py
end

# Both coordinates are uniform on [0,1]. Python maps u_z through the scaled
# Beta(3,3) inverse CDF and maps u_delta to delta = 1 + 2*u_delta.
function (target::Target)(unit_coordinates::AbstractVector)::Float64
    length(unit_coordinates) == 2 || throw(ArgumentError("two unit coordinates required"))
    all(isfinite, unit_coordinates) && all(0 .<= unit_coordinates .<= 1) || return -Inf
    return pyconvert(
        Float64,
        target.python_target.unit_log_likelihood(target.numpy.array(unit_coordinates)),
    )
end

# The normalized reference density on the unit square has log density zero.
struct UnitSquareReference end
function (::UnitSquareReference)(unit_coordinates::AbstractVector)
    inside = length(unit_coordinates) == 2 &&
             all(isfinite, unit_coordinates) &&
             all(0 .<= unit_coordinates .<= 1)
    return inside ? 0.0 : -Inf
end

Pigeons.default_reference(::Target) = UnitSquareReference()
# Match the reported benchmark: one pass through the unit-square coordinates.
Pigeons.default_explorer(::Target) = Pigeons.SliceSampler(w=0.25, n_passes=1)
Pigeons.initialization(::Target, rng::AbstractRNG, ::Int) = rand(rng, 2)

function Pigeons.sample_iid!(::UnitSquareReference, replica, shared)
    rand!(replica.rng, replica.state)
    return nothing
end

python_call_count(target::Target) = pyconvert(Int, target.python_target.n_likelihood_calls)

end
