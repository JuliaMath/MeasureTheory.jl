
using MLStyle
using Random: AbstractRNG
using KeywordCalls
using ConstructionBase
export @parameterized, @half

# A fold over ASTs. Example usage in `replace`
function foldast(leaf, branch; kwargs...)
    function go(ast)
        MLStyle.@match ast begin
            Expr(head, args...) => branch(head, map(go, args); kwargs...)
            x                   => leaf(x; kwargs...)
        end
    end

    return go
end

# function replace(p, f, expr)
#     leaf(s) = p(s) ? f(s) : s
#     branch(head, newargs) = Expr(head, newargs...)
#     foldast(leaf, branch)(expr)
# end

# from https://thautwarm.github.io/MLStyle.jl/latest/tutorials/capture.html
function capture(template, ex, action)
    let template = Expr(:quote, template)
        quote
            @match $ex begin
                $template => $action
                _         => nothing
            end
        end
    end
end

macro capture(template, ex, action)
    capture(template, ex, action) |> esc
end

function _parameterized_macro(__module__, expr)
    @capture $μ($(p...)) expr begin
        μ = esc(μ)

        q = quote
            struct $μ{N,T} <: MeasureBase.ParameterizedMeasure{N}
                par::NamedTuple{N,T}

                $μ{N,T}(nt::NamedTuple{N,T}) where {N,T<:Tuple} = new{N,T}(nt)
            end

            @inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::$μ)
                T = MeasureBase.get_precision(ctx)
                _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
            end

            function MeasureBase.Adapt.adapt_structure(to, d::$μ)
                return _adapt_parameterized(to, d)
            end
        end

        if !isempty(p)
            # e.g. Normal(μ,σ) = Normal((μ=μ, σ=σ))
            pnames = QuoteNode.(p)
            push!(q.args, :($μ($(p...)) = $μ(NamedTuple{($(pnames...),)}(($(p...),)))))
        end

        return q
    end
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

"""
    @half Dist

Starting from a symmetric-about-zero univariate measure `Dist`, create a
constructor `HalfDist(args...; kwargs...) = Half(Dist(args...; kwargs...))`.
For example,

    @half Normal
    @half StudentT

creates `HalfNormal` and `HalfStudentT`.
"""
macro half(ex)
    _half_macro(__module__, ex)
end

function _half_macro(__module__, ex)
    dist_sym = MLStyle.@match ex begin
        :($dist($(p...))) => dist
        dist::Symbol      => dist
        _                 => throw(ArgumentError("Invalid @half declaration: $ex"))
    end
    halfdist = esc(Symbol(:Half, dist_sym))
    dist = esc(dist_sym)
    quote
        $halfdist(arg::NamedTuple) = Half($dist(arg))
        $halfdist(args...) = Half($dist(args...))
        $halfdist(; kwargs...) = Half($dist(; kwargs...))
    end
end
