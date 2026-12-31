using Random: AbstractRNG
using KeywordCalls
using ConstructionBase
export @parameterized, @half

"""
    MeasureFamily{N} <: ParameterizedMeasure{N}

A measure declared by [`@parameterized`](@ref), with parameters named `N`. If there's a method
`MeasureBase.rand_impl(ctx::GenContext, d)`, it draws `rand(d)`. Batches of draws can use a separate sampler.
"""
abstract type MeasureFamily{N} <: ParameterizedMeasure{N} end

"""
    ScalarFamily{N} <: MeasureFamily{N}

A [`MeasureFamily`](@ref) whose variates are real numbers.
"""
abstract type ScalarFamily{N} <: MeasureFamily{N} end

# Check structural constraints once, including for positional and keyword aliases.
@inline _check_param_dims(::Type, par) = nothing

function _parameterized_macro(__module__, expr)
    supertype = GlobalRef(@__MODULE__, :MeasureFamily)
    if Meta.isexpr(expr, :<:, 2)
        expr, supertype = expr.args[1], esc(expr.args[2])
    end
    Meta.isexpr(expr, :call) || return nothing
    μ_sym = expr.args[1]
    μ_sym isa Symbol || return nothing
    p = expr.args[2:end]
    all(x -> x isa Symbol, p) || return nothing

    μ = esc(μ_sym)
    q = quote
        struct $μ{N,T} <: $supertype{N}
            par::NamedTuple{N,T}

            function $μ{N,T}(nt::NamedTuple{N,T}) where {N,T<:Tuple}
                _check_param_dims($μ, nt)
                return new{N,T}(nt)
            end
        end

        # `@kwstruct` adds a method for each set of names the measure has
        function KeywordCalls._call_in_default_order(::Type{$μ}, ::NamedTuple{N}) where {N}
            _throw_unknown_params($μ, N)
        end
    end

    if !isempty(p)
        # e.g. Normal(μ, σ) = Normal((μ = μ, σ = σ))
        pnames = QuoteNode.(p)
        push!(q.args, :($μ($(p...)) = $μ(NamedTuple{($(pnames...),)}(($(p...),)))))
    end

    return q
end

"""
    @parameterized <declaration>

Declare a family of measures and its positional constructor. For example,

    @parameterized Normal(μ, σ) <: ScalarFamily

defines `struct Normal{N,T} <: ScalarFamily{N}` and the constructor
`Normal(μ, σ) = Normal((μ = μ, σ = σ))`. Use `KeywordCalls.@kwstruct` to register each
set of parameter names. Without a supertype, it's [`MeasureFamily`](@ref), and then the type
needs a method of `MeasureBase.mspace_ndims`.
"""
macro parameterized(expr)
    q = _parameterized_macro(__module__, expr)
    q === nothing && throw(ArgumentError("Invalid @parameterized declaration: $expr"))
    return q
end

_show_names(names) = string("(", join(names, ", "), ")")

# Something to add to the error for unknown parameter names
_unknown_params_hint(::Type, names) = ""

"The sets of parameter names that `@kwstruct` has declared for the family `M`"
function accepted_params(::Type{M}) where {M}
    accepted = map(methods(KeywordCalls.build, Tuple{Type{M},NamedTuple})) do m
        Base.unwrap_unionall(m.sig).parameters[3].parameters[1]
    end
    return sort!(accepted; by = ns -> (length(ns), string.(ns)))
end

@noinline function _throw_unknown_params(::Type{M}, names) where {M}
    throw(
        ArgumentError(
            string(
                nameof(M),
                " doesn't accept the parameters ",
                _show_names(names),
                ". It accepts ",
                join(_show_names.(accepted_params(M)), ", ", " or "),
                ".",
                _unknown_params_hint(M, names),
            ),
        ),
    )
end

"""
    @half Dist

Starting from an atom-free, symmetric-about-zero univariate measure `Dist`,
create a constructor `HalfDist(args...; kwargs...) = Half(Dist(args...; kwargs...))`.
For example,

    @half Normal
    @half StudentT

creates `HalfNormal` and `HalfStudentT`.
"""
macro half(ex)
    _half_macro(__module__, ex)
end

function _half_macro(__module__, ex)
    dist_sym = if ex isa Symbol
        ex
    elseif Meta.isexpr(ex, :call) && ex.args[1] isa Symbol
        ex.args[1]
    else
        throw(ArgumentError("Invalid @half declaration: $ex"))
    end
    halfdist = esc(Symbol(:Half, dist_sym))
    dist = esc(dist_sym)
    return quote
        $halfdist(arg::NamedTuple) = Half($dist(arg))
        $halfdist(args...) = Half($dist(args...))
        $halfdist(; kwargs...) = Half($dist(; kwargs...))
    end
end
