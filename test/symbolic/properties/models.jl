# Models at random: families with random expressions as parameters, for data of any number type.
# Where a plan doesn't need its definition, it has to give the log-density of the model.

const Index = variable(:i)
const DATA = (n = variable(:n), g = variable(:g), k = variable(:k), l = variable(:l), t = variable(:t), W = variable(:W), y = variable(:y))
const UNKNOWN = (a = variable(:a), b = variable(:b), θ = variable(:θ), β = variable(:β))
const MODEL_STAGES = StageEnv(model_args = collect(Base.structdiff(DATA, (; y = 0))), conditioned = [DATA.y], eval_vars = collect(UNKNOWN))

"A random expression for observation `Index`: `depth` is how deeply calls may be nested"
struct Effects <: Data.Possibility{Any}
    depth::Int
end
function Data.produce!(tc::Supposition.TestCase, e::Effects)
    (; g, k, l, t, W), (; a, b, θ, β), i = DATA, UNKNOWN, Index
    e.depth == 0 && return draw(tc, (
        a, b, a, b, θ[g[i]], θ[g[i]], dot(symview(W, i, :), β), dot(symview(W, i, :), β),
        k[i], l[i], t[i], k[i], l[i], t[i], W[i, 1], 1, 2, -1, 0, 0.5, 1.0,
    ))
    sub() = Data.produce!(tc, Effects(e.depth - 1))
    kind = draw(tc, (:leaf, +, +, +, -, -, :negative, *, *, *, *, /, abs, abs2, :square, exp, log, :branch))
    kind === :leaf && return Data.produce!(tc, Effects(0))
    kind === :negative && return call(-, sub())
    kind === :square && return call(^, sub(), 2)
    kind === log && return call(log, call(abs, sub()))
    kind === :branch && return IfTerm(symgt(draw(tc, (k[i], t[i])), draw(tc, (0, 1, l[i]))), sub(), sub())
    return kind in (+, -, *, /) ? call(kind, sub(), sub()) : call(kind, sub())
end
# Literals stay part of the expression, as they do in a model
call(f, args...) = SymCall(f, Any[args...])

# How the value of an expression becomes a scale, a shape or a rate, that is mostly positive
const LINKS = (exp, abs, abs2, identity, x -> call(+, 1, call(^, x, 2)), x -> call(sqrt, call(abs, x)))
struct Positives <: Data.Possibility{Any}
    depth::Int
end
Data.produce!(tc::Supposition.TestCase, e::Positives) =
    tosym(draw(tc, map(f -> f isa Union{typeof(exp),typeof(abs),typeof(abs2)} ? (x -> call(f, x)) : f, LINKS))(Data.produce!(tc, Effects(e.depth))))

const effects, positives, simple = Effects(2), Positives(1), Positives(0)
const chances = map(x -> call(logistic, x), Effects(1)) | map(x -> call(logistic, x), Effects(1)) | Effects(1)
# Each family with generators of its parameters, and of data
const RANDOM_FAMILIES = [
    (Normal, (μ = effects, σ = positives), :real), (Normal, (μ = effects, logσ = effects), :real), (Normal, (μ = effects, λ = simple), :real),
    (Normal, (μ = effects, σ² = positives), :real), (Normal, (μ = effects, τ = simple), :real), (Normal, (σ = positives,), :real),
    (Cauchy, (μ = effects, σ = positives), :real), (Uniform, (a = Effects(1), b = Effects(1)), :real), (HalfNormal, (σ = positives,), :positive),
    (Gamma, (k = positives, λ = positives), :positive), (Gamma, (k = simple, σ = positives), :positive),
    (Gamma, (k = simple, logλ = effects), :positive), (Exponential, (λ = positives,), :positive), (Exponential, (β = positives,), :positive),
    (Exponential, (logλ = effects,), :positive), (Exponential, (logβ = effects,), :positive), (Beta, (α = simple, β = positives), :unit),
    (Bernoulli, (p = chances,), :binary), (Bernoulli, (logitp = effects,), :binary), (Poisson, (λ = positives,), :count),
    (Poisson, (logλ = effects,), :count), (Binomial, (n = Data.Just(DATA.k[Index]), p = chances), :count),
    (Binomial, (n = Data.Just(DATA.k[Index]), logitp = effects), :count),
]
# There is less to compile without a type for each set of names and values
struct RandomModel
    family::Any
    parameters::Vector{Pair{Symbol,Any}}
end
Base.show(io::IO, m::RandomModel) = print(io, nameof(m.family), "(; ", join(("$k = $e" for (k, e) in m.parameters), ", "), ")")

const NUMBERS = (
    real = (Float64, Float32, Int, UInt8, Int8), positive = (Float64, UInt8, UInt64), unit = (Float64, UInt8), binary = (Int, Bool, UInt8),
    count = (Int, UInt8, UInt32),
)
const DRAWS = (
    real = between(-3.0, 3.0) | Data.SampledFrom([0.0, 1.0, 100.0, NaN]), positive = positive(1e-2, 50.0), unit = between(0.0, 1.0),
    binary = Data.Integers(0, 1), count = Data.Integers(0, 9),
)
as(::Type{T}, x) where {T<:AbstractFloat} = T(x)
as(::Type{T}, x) where {T<:Integer} = isnan(x) ? zero(T) : round(T, clamp(x, typemin(T), typemax(T)))

"A random model, and some values for all variables"
struct RandomCases <: Data.Possibility{Tuple{RandomModel,Vector{Dict{Variable,Any}}}} end
function Data.produce!(tc::Supposition.TestCase, ::RandomCases)
    family, gens, data = RANDOM_FAMILIES[Data.produce!(tc, Data.Integers(1, length(RANDOM_FAMILIES)))]
    model = RandomModel(family, Pair{Symbol,Any}[k => Data.produce!(tc, gen) for (k, gen) in pairs(gens)])
    return (model, [random_values(tc, data) for _ in 1:4])
end
function random_values(tc, data)
    small = between(-2.0, 2.0) | between(-2.0, 2.0) | between(-2.0, 2.0) | Data.SampledFrom([0.0, 1.0, -1.0, 2.0])
    n = Data.produce!(tc, Data.Integers(1, 4))
    array(types, gen, dims...) = (T = draw(tc, types); reshape(T[as(T, Data.produce!(tc, gen)) for _ in 1:prod(dims)], dims))
    # Parameters are floating point numbers, but sometimes somebody writes `a = 0`
    unknown(dims...) = array((Float64, Float64, Float64, Float64, Float32, Int, UInt8), small, dims...)
    integers = (Int, UInt8, Int8, UInt64)
    return Dict{Variable,Any}(
        DATA.n => n, DATA.g => array((Int,), Data.Integers(1, 3), n), DATA.k => array(integers, Data.Integers(0, 9), n),
        DATA.l => array(integers, Data.Integers(-4, 200), n), DATA.t => array((Float64,), small, n),
        DATA.W => array((Float64, Float32, UInt8), small, n, 2), DATA.y => array(NUMBERS[data], DRAWS[data], n),
        UNKNOWN.a => only(unknown(1)), UNKNOWN.b => only(unknown(1)), UNKNOWN.θ => unknown(3), UNKNOWN.β => unknown(2),
    )
end

"The log-density of a random model: the parameters are computed as they are written, one observation at a time"
function plain(m::RandomModel, env)
    env = copy(env)
    return sum(1:env[DATA.n]) do i
        env[Index] = i
        d = m.family(; (k => to_float(eval_scalar(e, env)) for (k, e) in m.parameters)...)
        logdensityof(d, to_float(env[DATA.y][i]))
    end
end
# The log-density doesn't depend on the type of a number, and with one type there's less to compile
to_float(x) = x
to_float(x::Union{Integer,Float32}) = Float64(x)
to_float(x::BigInt) = BigFloat(x)

function plan(m::RandomModel; kwargs...)
    measure = IndexedProduct(1:DATA.n, Lambda(Index, m.family(; m.parameters...)))
    return compile_measure_logdensity(measure, DATA.y, MODEL_STAGES; kwargs...)
end
precision_of(env) = any(x -> eltype(x) === Float32, values(env)) ? Float32 : Float64
precise(env::Dict{Variable,Any}) = Dict{Variable,Any}(v => v == DATA.n || v == DATA.g ? x : precise(x) for (v, x) in env)

@testset "Random models" begin
    options = Data.SampledFrom([
        (;), (;), (; group_covariates = true), (; workload = Workload(prefer_qr = false)), (; workload = Workload(expected_evaluations = 10^7)),
    ])
    check("a plan is right wherever it doesn't use the definition", RandomCases(), options; examples = 6 * EXAMPLES) do (m, envs), kwargs
        p = plan(m; kwargs...)
        all(envs) do env
            x = outcome(() -> fast_value(p, env))
            x === nothing || faithful(x, () -> plain(m, env), () -> plain(m, precise(env)); tolerance(precision_of(env))...)
        end
    end
end
