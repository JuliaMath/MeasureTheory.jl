# Property-based tests of the symbolic code.
#
#   properties/terms.jl      random expressions with sums, conditions and nested loops
#   properties/staging.jl    staged log-densities agree with `logdensityof`
#   properties/models.jl     so they do for models with random expressions as parameters
#   properties/simplify.jl   simplified measures have the same mass and density
#
# `check` and most generators are those of the other property tests, in `../properties/common.jl`.
module SymbolicPropertyTests

using Test
using Random
using LinearAlgebra
using Supposition
using Supposition: Data
using MeasureTheory
using MeasureTheory.Symbolic
using MeasureBase
using ForwardDiff
using MeasureTheory.LogExpFunctions: logistic
import TransformVariables as TV

const SC = MeasureTheory.SymbolicCodegen

include(joinpath(@__DIR__, "..", "supposition_compat.jl"))
include(joinpath(@__DIR__, "..", "properties", "common.jl"))

# Much of the time goes into compiling the code of each random expression
const FEW = max(1, EXAMPLES ÷ 2)

"One of `xs`, at random"
draw(tc, xs::Tuple) = Data.produce!(tc, Data.SampledFrom(xs))

"The value of `f()`, or the type of the exception that it throws. Anything else is an outcome already."
outcome(x) = x
function outcome(f::Function)
    try
        return f()
    catch e
        e isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
        return typeof(e)
    end
end

"Equal up to rounding, or the same exception"
agree(a, b; kwargs...) = isequal(a, b)
agree(a::Number, b::Number; rtol = 1e-9, atol = 1e-9) =
    isequal(a, b) || a == b || (isfinite(a) && isapprox(a, b; rtol, atol))
agree(a::ForwardDiff.Dual, b::ForwardDiff.Dual; kwargs...) =
    agree(ForwardDiff.value(a), ForwardDiff.value(b); kwargs...) &&
    (!isfinite(b) || all(((p, q),) -> agree(p, q; kwargs...), zip(ForwardDiff.partials(a), ForwardDiff.partials(b))))

"""
    faithful(staged, plain, precisely; tolerance...)

Whether calling `staged` has the outcome of calling `plain`, up to rounding. If not, it must be closer to the exact
value: a sum in another order can cancel less, or avoid a step that over- or underflows. The function `precisely`
computes that value from [`precise`](@ref) arguments.
"""
function faithful(staged, plain, precisely; tolerance...)
    s, p = outcome(staged), outcome(plain)
    agree(s, p; tolerance...) && return true
    # Both throw, but not always the same exception: a loop in another order may meet another bad index first
    s isa Type && p isa Type && return true
    e = setprecision(() -> outcome(precisely), BigFloat, 2048)
    s isa Number && p isa Number && e isa Number || return false
    return all(zip(components(s), components(p), components(e))) do (x, y, z)
        agree(x, y; tolerance...) || (isfinite(x) && (agree(x, Float64(z); tolerance...) || abs(x - z) <= abs(y - z)))
    end
end
components(x::Real) = [x]
components(x::ForwardDiff.Dual) = [components(ForwardDiff.value(x)); collect(ForwardDiff.partials(x))]

# `logdensityof` rounds some terms to the precision of the data, even if the parameters are more precise
tolerance(::Type) = (rtol = 1e-9, atol = 1e-9)
tolerance(::Type{Float32}) = (rtol = 1e-3, atol = 1e-3)

precise(x) = x
precise(x::Union{AbstractFloat,Integer}) = big(x)   # integers can overflow, too
precise(x::ForwardDiff.Dual{T}) where {T} = ForwardDiff.Dual{T}(precise(ForwardDiff.value(x)), map(precise, Tuple(ForwardDiff.partials(x))))
precise(x::Union{AbstractArray,Tuple,NamedTuple}) = map(precise, x)

"The value of a plan without its definition, or `nothing` if it isn't finite. Interpreting its terms saves compiling them."
function fast_value(plan, env)
    env = copy(env)
    prepared = outcome() do
        all(plan.preparation) do s
            all(c -> eval_scalar(c, env), s.checks) || return false
            foreach(((v, t),) -> env[v] = eval_scalar(t, env), s.bindings)
            all(v -> env[v], s.flags)
        end
    end
    prepared === true || return nothing
    x = eval_scalar(plan.eval_expr, env)
    return SC.usable(x) ? x : nothing
end
interpret(plan, env) = @something fast_value(plan, env) eval_scalar(plan.definition, env)

@testset "Symbolic property tests" begin
    include(joinpath(@__DIR__, "properties", "terms.jl"))
    include(joinpath(@__DIR__, "properties", "staging.jl"))
    include(joinpath(@__DIR__, "properties", "models.jl"))
    include(joinpath(@__DIR__, "properties", "simplify.jl"))
end

end # module
