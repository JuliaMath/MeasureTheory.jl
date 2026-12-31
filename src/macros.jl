using Random: AbstractRNG
using KeywordCalls
using ConstructionBase
export @parameterized, @half

function _parameterized_macro(__module__, expr)
    Meta.isexpr(expr, :call) || return nothing
    μ_sym = expr.args[1]
    μ_sym isa Symbol || return nothing
    p = expr.args[2:end]
    all(x -> x isa Symbol, p) || return nothing

    μ = esc(μ_sym)
    q = quote
        struct $μ{N,T} <: MeasureBase.ParameterizedMeasure{N}
            par::NamedTuple{N,T}

            $μ{N,T}(nt::NamedTuple{N,T}) where {N,T<:Tuple} = new{N,T}(nt)
        end

        @inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::$μ)
            T = MeasureBase.get_precision(ctx)
            _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
        end

        # Measures can be variates too, for example of `pushfwd(Normal, prior)`
        @inline MeasureBase.convert_realtype(::Type{T}, d::$μ) where {T<:Real} = d

        function MeasureBase.Adapt.adapt_structure(to, d::$μ)
            return _adapt_parameterized(to, d)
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

Declare a `ParameterizedMeasure` family and its positional default constructor.
For example,

    @parameterized Normal(μ, σ)

defines `struct Normal{N,T} <: ParameterizedMeasure{N}`, bridges
`MeasureBase.rand_impl(::GenContext, ::Normal)`, and defines the positional
constructor `Normal(μ, σ) = Normal((μ = μ, σ = σ))`. Use `KeywordCalls.@kwstruct`
to register each supported parameter tuple.
"""
macro parameterized(expr)
    q = _parameterized_macro(__module__, expr)
    q === nothing && throw(ArgumentError("Invalid @parameterized declaration: $expr"))
    return q
end

_show_names(names) = string("(", join(names, ", "), ")")

# Something to add to the error for unknown parameter names
_unknown_params_hint(::Type, names) = ""

@noinline function _throw_unknown_params(::Type{M}, names) where {M}
    accepted = map(methods(KeywordCalls.build, Tuple{Type{M},NamedTuple})) do m
        Base.unwrap_unionall(m.sig).parameters[3].parameters[1]
    end
    sort!(accepted; by = ns -> (length(ns), string.(ns)))
    throw(
        ArgumentError(
            string(
                nameof(M),
                " doesn't accept the parameters ",
                _show_names(names),
                ". It accepts ",
                join(_show_names.(accepted), ", ", " or "),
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
