# Every way to make a measure that the documentation names has to work: the parameters listed in the tables of
# docs/src/distributions.md, and the signatures at the top of each docstring. The tables also have to be complete.

const REPO = pkgdir(MeasureTheory)

# Arguments for each name of a parameter, and those that mean something else for some families
const ARGUMENTS = (
    a = -1.0, b = 2.0, c = 0.5, k = 2.5, n = 7, r = 2.5, p = 0.3, logitp = -0.4, probitp = -0.4, α = 1.5, β = 2.5,
    logβ = 0.3, μ = 0.4, logμ = 0.4, logitμ = 0.4, ν = 4.5, ν1 = 3.0, ν2 = 5.0, κ = 2.0, ϕ = 0.7, σ = 1.5, λ = 0.8,
    logσ = 0.3, logλ = -0.3, σ² = 2.0, s² = 2.0, τ = 0.6, λ1 = 2.0, λ2 = 3.0, logλ1 = 0.3, logλ2 = 0.5,
    η = 2.0, logη = 0.5, ns = 6, nf = 5, N = 11, K = 6, μ₀ = 0.4, σ²₀ = 2.0,
    μ_log = 0.4, σ_log = 1.5, λ_log = 0.8, σ²_log = 2.0, τ_log = 0.6, logσ_log = 0.3,
    μ_logit = 0.4, σ_logit = 1.5, λ_logit = 0.8, σ²_logit = 2.0, τ_logit = 0.6, logσ_logit = 0.3,
)
const WEIGHTS = (p = [1.0, 2.0, 1.0], logp = [0.0, -1.0, 2.0], α = [1.0, 2.0, 3.0], logα = [0.0, 0.5, 1.0], μ = [0.2, 0.3, 0.5])
const SCATTER = (Σ = [2.0 0.5; 0.5 1.0], Λ = [2.0 0.5; 0.5 1.0], σ = [1.0 0.2; -0.3 2.0], λ = [1.0 0.2; -0.3 2.0], μ = [1.0, -1.0])
arguments(::Type) = ARGUMENTS
arguments(::Type{<:Pareto}) = merge(ARGUMENTS, (a = 2.0,))
arguments(::Type{<:DiscreteUniform}) = (a = -2, b = 5)
arguments(::Type{<:DiscreteLaplace}) = merge(ARGUMENTS, (μ = 3,))
arguments(::Type{<:LKJCholesky}) = merge(ARGUMENTS, (k = 3,))
arguments(::Type{<:Union{Categorical,Multinomial,Dirichlet,DirichletMultinomial}}) = merge(ARGUMENTS, WEIGHTS)
arguments(::Type{<:Union{MvNormal,MvStudentT,Wishart,InverseWishart}}) = merge(ARGUMENTS, SCATTER)

function is_a_measure(d)
    x = rand(Xoshiro(1), d)
    return insupportof(d, x) && isfinite(logdensityof(d, x)) && isfinite(logdensityof(d, testvalue(d)))
end

"The rows of the tables in the docs, as a family and its sets of parameters"
function documented_params()
    rows = Pair{Symbol,Vector{Vector{Symbol}}}[]
    for line in eachline(joinpath(REPO, "docs", "src", "distributions.md"))
        m = match(r"^\| \[`(\w+)`\]\(@ref\) \| .* \| (`\(.*\)`) \|$", line)
        m === nothing && continue
        sets = [Symbol.(split(strip(in("()"), set), ", "; keepempty = false)) for set in split(replace(m[2], "`" => ""), r"(?<=\)), ")]
        push!(rows, Symbol(m[1]) => sets)
    end
    return rows
end

@testset "The parameters of $name in the docs" for (name, sets) in documented_params()
    M = getglobal(MeasureTheory, name)
    # The older name `shape` only has a mention in the docstring of `InverseGamma`
    accepted = filter(names -> !(:shape in names), MeasureTheory.accepted_params(M))
    @test sort(sets) == sort([collect(names) for names in accepted])
    @testset "$set" for set in sets
        @test is_a_measure(M(; (k => arguments(M)[k] for k in set)...))
    end
end
# These have a sequence or a process as a parameter, and are on the page about nonparametric measures
const NONPARAMETRIC = (:StickBreakingDiscrete, :StickBreakingPredictive)
@test Set(first.(documented_params())) == setdiff(
    Set(nameof(M) for M in getglobal.(Ref(MeasureTheory), names(MeasureTheory)) if M isa Type && M <: MeasureTheory.MeasureFamily),
    NONPARAMETRIC,
)

docstring(name) = join(only(values(Docs.meta(MeasureTheory)[Docs.Binding(MeasureTheory, name)].docs)).text)

"The indented lines at the start of the docstring"
function signatures(name)
    text = docstring(name)
    return strip.(collect(Iterators.takewhile(startswith("    "), eachsplit(lstrip(==('\n'), text), '\n'))))
end

# `f(k)`, `f(k::Integer)`, `f(; k)`, `f(k = k)`: each parameter gets its argument
function call(signature, args)
    ex = Meta.parse(signature)
    M = getglobal(MeasureTheory, ex.args[1])
    positional, keywords = Any[], Pair{Symbol,Any}[]
    for arg in ex.args[2:end]
        if Meta.isexpr(arg, :parameters)
            for kw in arg.args
                kw === :(kwargs...) && return nothing
                kw = Meta.isexpr(kw, :kw) ? first(kw.args) : kw
                push!(keywords, kw => args[kw])
            end
        elseif Meta.isexpr(arg, :kw)
            push!(keywords, first(arg.args) => args[first(arg.args)])
        else
            push!(positional, argument(arg, args))
        end
    end
    return M(positional...; keywords...)
end
argument(name::Symbol, args) = args[name]
function argument(ex::Expr, args)
    name, T = ex.args
    T === :Integer && return round(Int, ARGUMENTS[name])
    T === :Real && return ARGUMENTS[name]
    T === :Cholesky && return cholesky(SCATTER.Σ)
    T === :StickSequence && return rand(Xoshiro(1), StickBreaking(2.0))
    return args[name]
end

@testset "The signatures of $name in its docstring" for (name, _) in documented_params()
    M = getglobal(MeasureTheory, name)
    @testset "$signature" for signature in signatures(name)
        occursin("kwargs...", signature) || @test is_a_measure(call(signature, arguments(M)))
    end
end

"The other names of parameters, documented like \"`scale` / `s` → `σ`\""
function aliases(name)
    found = Pair{Symbol,Symbol}[]
    for m in eachmatch(r"((?:`\w+`(?:\s*/\s*)?)+)\s*→\s*`(\S+)`", docstring(name))
        append!(found, Symbol(alias[1]) => Symbol(m[2]) for alias in eachmatch(r"`(\w+)`", m[1]))
    end
    return found
end

@testset "The names of parameters in the docstring of $name" for (name, sets) in documented_params()
    M = getglobal(MeasureTheory, name)
    @testset "$alias → $param" for (alias, param) in aliases(name)
        with_param = filter(set -> param in set, sets)
        @test !isempty(with_param)
        @test all(with_param) do set
            args = [k => arguments(M)[k] for k in set]
            M(; args...) == M(; (ifelse(k === param, alias, k) => v for (k, v) in args)...)
        end
    end
end
