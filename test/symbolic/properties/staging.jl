# Staged log-densities agree with `logdensityof` up to rounding, for all parameters and data:
# valid, at a boundary, infinite, NaN, of another type, or of the wrong shape.

###############################################################################
# Parametric families

const real_data = between(-3.0, 3.0) | Data.SampledFrom([0.0, 1.0, -0.0, Inf, -Inf, NaN, 1e200, 1e-200, 2])
const positive_data = positive(1e-3, 50.0) | Data.SampledFrom([0.0, -1.0, Inf, NaN, 1e-300, 1e300, 1])
const unit_data = between(0.0, 1.0) | Data.SampledFrom([0.0, 1.0, -0.5, 1.5, NaN, 1])
const count_data = Data.Integers(0, 30) | Data.SampledFrom(Any[0, -1, 0.5, 3.0, 2.0^53, typemax(Int), NaN, true])
const binary_data = Data.Integers(0, 1) | Data.SampledFrom(Any[true, false, 2, 0.5, 1.0, NaN])

# Mostly valid, sometimes not
const any_location = location | location | Data.SampledFrom([0.0, Inf, -Inf, NaN, 1e200, 0])
const any_scale = scale | scale | Data.SampledFrom([0.0, -1.0, Inf, NaN, 1e-200, 1e200, 2])
const any_shape = shape | shape | Data.SampledFrom([0.0, -1.0, 1.0, Inf, NaN, 2])
const any_probability = probability | probability | Data.SampledFrom([0.0, 1.0, -0.5, 1.5, NaN, 0, 1])

# Each family with a generator of data in and around its support, and generators of parameters
const FAMILY_CASES = [
    (Normal, real_data, [
        (;), (μ = any_location,), (σ = any_scale,), (μ = any_location, σ = any_scale), (λ = any_scale,),
        (μ = any_location, λ = any_scale), (σ² = any_scale,), (μ = any_location, σ² = any_scale), (τ = any_scale,),
        (μ = any_location, τ = any_scale), (μ = any_location, logσ = any_location),
    ]),
    (HalfNormal, positive_data, [(σ = any_scale,)]),
    (Cauchy, real_data, [(;), (μ = any_location, σ = any_scale)]),
    (Uniform, unit_data, [(;), (a = any_location, b = any_location)]),
    (Gamma, positive_data, [
        (;), (k = any_shape,), (k = any_shape, σ = any_scale), (k = any_shape, λ = any_scale),
        (k = any_shape, logσ = any_location), (k = any_shape, logλ = any_location),
    ]),
    (Exponential, positive_data, [(;), (β = any_scale,), (λ = any_scale,), (logβ = any_location,), (logλ = any_location,)]),
    (Beta, unit_data, [(;), (α = any_shape, β = any_shape)]),
    (Bernoulli, binary_data, [(;), (p = any_probability,), (logitp = any_location,)]),
    (Poisson, count_data, [(;), (λ = any_scale,), (logλ = any_location,)]),
    (Binomial, count_data, [(n = count_data, p = any_probability), (n = Data.Integers(0, 40), logitp = any_location)]),
    # These have no formula
    (StudentT, real_data, [(ν = any_shape,)]),
    (Laplace, real_data, [(μ = any_location, σ = any_scale)]),
]

"A plan for independent draws, with parameters by name"
struct IIDPlan
    plan::StagedPlan
    size::Variable
    data::Variable
    parameters::Vector{Variable}
end
function IIDPlan(D, names; kwargs...)
    size, data, parameters = variable(:size), variable(:data), Variable[variable(k) for k in names]
    senv = StageEnv(model_args = [size], conditioned = [data], eval_vars = parameters)
    measure = D(; (k => v for (k, v) in zip(names, parameters))...)^size
    return IIDPlan(compile_measure_logdensity(measure, data, senv; kwargs...), size, data, parameters)
end
bind(p::IIDPlan, xs) =
    bind_stages!(StagedRunner(p.plan), Dict{Variable,Any}(p.size => length(xs), p.data => xs))
(p::IIDPlan)(xs, values) = bind(p, xs)(Dict{Variable,Any}(zip(p.parameters, values)))

"Can `x` be written in single precision without overflow or underflow?"
fits_single(x) = x isa Union{Float64,Int} && !(1e30 < abs(x) < Inf || 0 < abs(x) < 1e-30)
single(x) = x isa Float64 ? Float32(x) : x

# `logdensityof` rounds some terms to the precision of the data, even if the parameters are more precise
tolerance(::Type) = (rtol = 1e-9, atol = 1e-9)
tolerance(::Type{Float32}) = (rtol = 1e-3, atol = 1e-3)

"Does the generated code give the result, without help from the definition?"
is_fast(f::SC.BoundStagedCallable{T,Names}, pars) where {T,Names} =
    SC.usable(f.fast(values(f.frozen_env), values(NamedTuple{Names}(pars))))

# Parameters that nothing special happens for
const log_scale = between(-2.0, 2.0)
const ORDINARY = (
    μ = location, σ = scale, λ = scale, σ² = scale, τ = scale, logσ = log_scale, logλ = log_scale, logβ = log_scale,
    a = between(-3.0, 0.0), b = between(1.0, 4.0), k = shape, α = shape, β = shape, ν = shape, p = probability,
    logitp = between(-4.0, 4.0), n = Data.Integers(1, 40),
)
from(gens) = isempty(gens) ? Data.Just((;)) : params(; gens...)

@testset "Families" begin
    for (D, data, parametrizations) in FAMILY_CASES, ps in parametrizations, optimize in (true, false)
        optimize || length(ps) == 2 && D in (Normal, Gamma) || continue
        names = keys(ps)
        plan = IIDPlan(D, names; optimize)
        name = "$(nameof(D))($(join(names, ", ")))$(optimize ? "" : ", not optimized")"
        check(name, from(ps), Data.Vectors(data; max_size = 6)) do p, xs
            exact(ys, q) = logdensityof(D(; q...)^length(ys), ys)
            same(ys, q) = faithful(() -> plan(ys, q), () -> exact(ys, q), () -> exact(precise(ys), precise(q)); tolerance(eltype(ys))...)
            same(xs, p) && same(identity.(xs), p) || return false
            all(fits_single, xs) || return true
            ys = Float32.(xs)
            same(ys, p) || return false
            all(fits_single, p) || return true
            q = map(single, p)
            in_single(f) = outcome(f) isa Float32
            return same(ys, q) && (!in_single(() -> exact(ys, q)) || in_single(() -> plan(ys, q)))
        end
        # Falling back is right, but slow, so it shouldn't happen for no reason
        optimize && check("$name, for its own draws", from(ORDINARY[names]), seed) do p, k
            f = bind(plan, rand(Xoshiro(k), D(; p...)^5))
            f.fast !== nothing && is_fast(f, p)
        end
    end
end

###############################################################################
# Models, in which draws have parameters in common

"""
A model as a symbolic measure of some variables, and the same for values. `data` has values of `known` variables and
the observations `y`, `parameters` those of the others.
"""
struct Model
    name::String
    measure::Any            # as a function of variables or values, in the order of `known` and then `unknown`
    known::Tuple{Vararg{Symbol}}
    unknown::Tuple{Vararg{Symbol}}
    values::Any             # generates a `NamedTuple` of all of them, and `y`
end

const messy = location | location | location | location | Data.SampledFrom([0.0, Inf, -Inf, NaN, 1e200])
const messy_scale = scale | scale | scale | Data.SampledFrom([0.0, -1.0, Inf, NaN, 1e-200, 1e200])
matrices(gen, n, p) = map(v -> reshape(v, n, p), vectors(gen, n * p))

"Sizes `n` and `p`, and what depends on them. An array is sometimes longer than what is used of it."
sized(f) = Data.bind(n -> Data.bind(p -> f(n, p), Data.Integers(1, 3)), Data.Integers(0, 8))
together(names, gens...) = map((xs...) -> NamedTuple{names}(xs), gens...)

# Symbolic and actual measures are written the same way, except for the rows of a matrix and for `IndexedProduct`
row(X, i) = view(X, i, :)
row(X::Variable, i) = symview(X, i, :)
independent(f, n) = For(f, 1:n)
independent(f, n::Variable) = (i = variable(:i); IndexedProduct(1:n, Lambda(i, f(i))))

const MODELS = [
    Model("location and scale", (n, μ, σ) -> independent(i -> Normal(μ, σ), n), (:n,), (:μ, :σ),
        sized((n, _) -> together((:n, :μ, :σ, :y), Data.Just(n), messy, messy_scale, vectors(messy, n)))),
    Model("a line", (n, t, a, b, σ) -> independent(i -> Normal(a + b * t[i], σ), n), (:n, :t), (:a, :b, :σ),
        sized((n, k) -> together((:n, :t, :a, :b, :σ, :y), Data.Just(n), vectors(messy, n + k - 1), messy, messy, messy_scale, vectors(messy, n)))),
    Model("a line through the origin", (n, t, b, σ) -> independent(i -> Normal(b * t[i], σ), n), (:n, :t), (:b, :σ),
        sized((n, _) -> together((:n, :t, :b, :σ, :y), Data.Just(n), vectors(messy, n), messy, messy_scale, vectors(messy, n)))),
    Model("linear regression", (n, X, β, σ) -> independent(i -> Normal(dot(row(X, i), β), σ), n), (:n, :X), (:β, :σ),
        sized((n, p) -> together((:n, :X, :β, :σ, :y), Data.Just(n), matrices(messy, n + p - 1, p), vectors(messy, p), messy_scale, vectors(messy, n)))),
    Model("logistic regression", (n, X, β) -> independent(i -> Bernoulli(logitp = dot(row(X, i), β)), n), (:n, :X), (:β,),
        sized((n, p) -> together((:n, :X, :β, :y), Data.Just(n), matrices(messy, n, p), vectors(messy, p), vectors(Data.Integers(0, 1), n)))),
    Model("Poisson regression with exposures", (n, X, t, β) -> independent(i -> Poisson(logλ = log(t[i]) + dot(row(X, i), β)), n), (:n, :X, :t), (:β,),
        sized((n, p) -> together((:n, :X, :t, :β, :y), Data.Just(n), matrices(messy, n, p), vectors(scale, n), vectors(messy, p), vectors(Data.Integers(-1, 9), n)))),
    Model("groups", (n, g, θ, σ) -> independent(i -> Normal(θ[g[i]], σ), n), (:n, :g), (:θ, :σ),
        # Some indices may be out of bounds
        sized((n, p) -> together((:n, :g, :θ, :σ, :y), Data.Just(n), vectors(Data.Integers(1, 3), n), vectors(messy, p), messy_scale, vectors(messy, n)))),
    Model("groups with their own scales", (n, g, θ, σ) -> independent(i -> Normal(θ[g[i]], σ[g[i]]), n), (:n, :g), (:θ, :σ),
        sized((n, p) -> together((:n, :g, :θ, :σ, :y), Data.Just(n), vectors(Data.Integers(1, p), n), vectors(messy, p), vectors(messy_scale, p), vectors(messy, n)))),
    Model("known scales", (n, s, μ) -> independent(i -> Normal(μ, s[i]), n), (:n, :s), (:μ,),
        sized((n, _) -> together((:n, :s, :μ, :y), Data.Just(n), vectors(messy_scale, n), messy, vectors(messy, n)))),
    Model("a family without a formula", (n, t, b, σ) -> independent(i -> Laplace(b * t[i], σ), n), (:n, :t), (:b, :σ),
        sized((n, _) -> together((:n, :t, :b, :σ, :y), Data.Just(n), vectors(messy, n), messy, messy_scale, vectors(messy, n)))),
]

plain(m::Model, v) = logdensityof(m.measure(values(v[(m.known..., m.unknown...)])...), v.y)
function plan(m::Model; kwargs...)
    known, unknown, y = map(variable, m.known), map(variable, m.unknown), variable(:y)
    senv = StageEnv(model_args = [known...], conditioned = [y], eval_vars = [unknown...])
    return compile_measure_logdensity(m.measure(known..., unknown...), y, senv; kwargs...)
end
bind(p, m::Model, v) = bind_stages!(StagedRunner(p); v[(m.known..., :y)]...)
staged(p, m::Model, v) = bind(p, m, v)(; v[m.unknown]...)

faithful(p, m::Model, v; tolerance...) =
    faithful(() -> staged(p, m, v), () -> plain(m, v), () -> plain(m, precise(v)); tolerance...)

# All parameters in one vector, and back
flat(m::Model, v) = reduce(vcat, map(k -> vec(collect(Float64, v[k] isa Number ? [v[k]] : v[k])), m.unknown))
function unflat(m::Model, v, z)
    at = 0
    parts = map(m.unknown) do k
        n = length(v[k])
        part = v[k] isa Number ? z[at + 1] : z[(at + 1):(at + n)]
        at += n
        part
    end
    return merge(v, NamedTuple{m.unknown}(parts))
end

with_partials(z) = [ForwardDiff.Dual{Symbol(eltype(z))}(z[i], ntuple(j -> eltype(z)(i == j), length(z))) for i in eachindex(z)]

@testset "Models" begin
    for m in MODELS
        p = plan(m)
        check(m.name, m.values) do v
            faithful(p, m, v)
        end
        many = plan(m; workload = Workload(expected_evaluations = 1000, prefer_qr = true))
        check("$(m.name), for many evaluations", m.values) do v
            faithful(many, m, v)
        end
        check("$(m.name), gradient", m.values) do v
            faithful(p, m, unflat(m, v, with_partials(flat(m, v))); rtol = 1e-7, atol = 1e-7)
        end
    end
end

###############################################################################
# One runner, bound again and again

"""
A change of the data that is bound to a runner: `values` are new ones for the model, and `what` is done with those of
part number `k`, counting the known variables and then `y`.
"""
struct Change
    what::Symbol
    values::NamedTuple
    k::Int
    at::Int
end
const CHANGES = Data.SampledFrom([
    :all, :all, :again, :new_part, :edit, :edit, :edit, :edited_copy, :edited_copy, :equal_copy, :single, :partials, :partials,
])
# `map` would need to know the type of the values, which it can't tell for those of a model
struct Changes <: Data.Possibility{Change}
    values::Any
end
Data.produce!(tc::Supposition.TestCase, c::Changes) =
    Change((Data.produce!(tc, g) for g in (CHANGES, c.values, Data.Integers(1, 9), Data.Integers(1, 99)))...)

"The values that a runner is bound to after a change. Editing in place also changes the arrays in `v`."
function changed(m::Model, v, c::Change)
    c.what === :all && return c.values
    c.what === :again && return v
    parts = (m.known..., :y)
    name = parts[mod1(c.k, length(parts))]
    old, new = v[name], c.values[name]
    merge(v, NamedTuple{(name,)}((_changed(Val(c.what), old, new, c.at),)))
end
# This has another size most of the time, which is a mistake
_changed(::Val{:new_part}, old, new, _) = new
_changed(_, old, new, _) = old
_changed(::Val{:equal_copy}, old::AbstractArray, _, _) = copy(old)
_changed(::Val{:single}, old::AbstractArray{Float64}, _, _) = Float32.(old)
_changed(::Val{:edited_copy}, old::AbstractArray, new, at) = _changed(Val(:edit), copy(old), new, at)
_changed(::Val{:partials}, old::AbstractArray{<:Union{AbstractFloat,ForwardDiff.Dual}}, _, at) =
    [with_derivatives(x, at, i) for (i, x) in enumerate(old)]
function _changed(::Val{:edit}, old::AbstractArray, new, at)
    isempty(old) || isempty(new) || edit!(old, new, mod1(at, length(old)), at)
    return old
end
edit!(old, new, i, at) = old[i] = new[mod1(at, length(new))]
# The same value with other derivatives, as when a gradient is computed a few directions at a time
edit!(old::AbstractArray{<:ForwardDiff.Dual}, _, i, at) = old[i] = with_derivatives(old[i], at, i + 1)

struct DataTag end
with_derivatives(x, at, i) =
    ForwardDiff.Dual{DataTag}(ForwardDiff.value(x), 1.0 * mod1(at + i, 7), 1.0 * (i == mod1(at, 5)))

# Values for which the summaries can be used
tame(x) = x
tame(x::AbstractFloat) = 0 < abs(x) < 100 ? x : 1.0
tame(x::Union{AbstractArray,NamedTuple}) = map(tame, x)

@testset "A runner gives what a new one would" begin
    for m in MODELS
        p = plan(m)
        changes = Data.Vectors(Changes(m.values); min_size = 2, max_size = 7)
        check(m.name, m.values, Data.Booleans(), changes; examples = 2 * EXAMPLES) do first_values, is_tame, cs
            runner, v, bound, value = StagedRunner(p), first_values, nothing, NaN
            for c in [Change(:all, first_values, 1, 1); cs]
                v = changed(m, v, is_tame ? Change(c.what, tame(c.values), c.k, c.at) : c)
                before, value_before = bound, value
                bound = outcome(() -> bind_stages!(runner; v[(m.known..., :y)]...))
                value = bound isa Type ? bound : outcome(() -> bound(; v[m.unknown]...))
                faithful(value, () -> plain(m, v), () -> plain(m, precise(v))) || return false
                # A plan that was bound before keeps its data
                before isa SC.BoundStagedCallable && c.what in (:again, :edited_copy, :equal_copy, :single, :partials) &&
                    !isequal(outcome(() -> before(; v[m.unknown]...)), value_before) && return false
            end
            return true
        end
    end
end

###############################################################################
# Measures made of others, at points of any shape and type

const real_points = between(-3.0, 3.0) | Data.SampledFrom(EDGE_REALS)
const pairs_of(a, b) = map(tuple, a, b)
const COMPOSITES = [
    ("half", HalfTerm(Normal()), real_points),
    ("scaled", Scale(2.0, Normal()), real_points),
    ("scaled by zero", Scale(0.0, Normal()), real_points),
    ("log-weight", LogWeight(@λ(x -> -x^2), Lebesgue()), real_points),
    ("weight", Weight(@λ(x -> x^2), Normal()), real_points),
    ("weight that can be negative", Weight(@λ(x -> x), Exponential(1.0)), real_points),
    ("restricted", RestrictTerm(@λ(x -> symgt(x, 0.5)), Normal()), real_points),
    ("superposition", Superpose(Normal(), Exponential(1.0)), real_points),
    ("pushforward", SymPushforward(exp, Normal()), real_points),
    ("Lebesgue", LebesgueTerm(), real_points),
    ("counting", CountingTerm(), real_points | any_int),
    ("Dirac", DiracTerm(0.5), real_points | Data.Just(0.5)),
    ("zero", ZeroMeasure(), real_points),
    ("tuple", Product(Normal(), Bernoulli(0.5)), pairs_of(real_points, real_points)),
    ("record", NamedProduct((a = Normal(), b = Exponential(1.0))), map((a, b) -> (; a, b), real_points, real_points)),
    ("vector", Normal()^3, vectors(real_points, 3)),
    ("vector of counts", CountingTerm()^2, vectors(real_points, 2)),
    ("matrix", Normal()^(2, 2), matrices(real_points, 2, 2)),
    ("vector of vectors", Power(Normal()^2, 2), vectors(vectors(real_points, 2), 2)),
    ("vector in a tuple", Product(Normal()^2, Exponential(1.0)), pairs_of(vectors(real_points, 2), real_points)),
    ("array over a range", IndexedProduct(1:3, @λ i -> Normal(i, 1.0)), vectors(real_points, 3)),
    ("array of an opaque function", tosym(For(i -> Normal(i, 1.0), 3)), vectors(real_points, 3)),
    ("matrix of an opaque function", tosym(For((i, j) -> Normal(i, j), 2, 2)), matrices(real_points, 2, 2)),
    ("array over a list", IndexedProduct([2, 0, 2], @λ i -> Normal(i, 1.0)), vectors(real_points, 3)),
    ("array over two ranges", IndexedProduct((1:2, 1:2), @λ (i, j) -> Normal(i, j)), vectors(real_points, 2) | matrices(real_points, 2, 2)),
    ("joint", Joint(Exponential(1.0), @λ x -> Normal(0.0, x)), pairs_of(real_points, real_points)),
    ("joint record", Joint(
        NamedProduct((s = Exponential(1.0),)), @λ(v -> NamedProduct((y = Normal(0.0, symfield(v, :s)),))), :merge,
    ), map((s, y) -> (; s, y), real_points, real_points)),
    ("chain", Scan(Normal(), @λ((t, x) -> Normal(x, t)), 1:2), vectors(real_points, 3)),
    ("chain with one transition", Scan(Exponential(1.0), @λ(x -> Exponential(x)), 1:2), vectors(real_points, 3)),
]

# Each is a mistake for most of the measures
const ANY_POINTS = Data.SampledFrom(Any[
    WRONG_TYPES..., 0.5, 1, true, 1 // 2, 1.0 + 0im, 'a', (), (0.5,), (0.5, 1), (1, 0.5), (0.5, 1, 2), ([0.5, 1.0], 0.5),
    (;), (a = 0.5,), (a = 0.5, b = 1), (b = 1, a = 0.5), (a = 0.5, b = 1, c = 2), (s = 0.5, y = 1.0), (y = 1.0, s = 0.5),
    Float64[], [0.5], [0.5, 1.0], [0.5, 1.0, 2.0], Float32[0.5, 1, 2], [1, 0, 1], Any[0.5, 1, 2.0], Any[0.5, "a", 1],
    [0.5 1.0], [0.5 1.0; 2.0 3.0], [0.5, 1.0, 2.0, 3.0], zeros(1, 1, 3), [[0.5, 1.0], [1.0, 2.0]], [[0.5], [1.0, 2.0]],
    [missing, 0.5, 1.0], ["a", "b", "c"], [(0.5, 1), (0.5, 1), (0.5, 1)], view([0.5, 1.0, 2.0, 3.0], 1:3), 1:3, [NaN, 1.0, 2.0],
])

@testset "Composite measures" begin
    for (name, measure, points) in COMPOSITES
        x = variable(:x)
        plans = [compile_measure_logdensity(measure, x, StageEnv(x => stage)) for stage in (STAGE_CONDITION, STAGE_EVAL)]
        m = materialize(measure)
        check("$name, at any point", points | points | ANY_POINTS; examples = 4 * EXAMPLES) do point
            all(plans) do p
                faithful(() -> interpret(p, Dict{Variable,Any}(x => point)), () -> logdensityof(m, point), () -> logdensityof(m, precise(point)))
            end
        end
    end
end

###############################################################################
# Relative densities

const RELATIVE_PAIRS = [
    (Normal(), Exponential(1.0)), (Exponential(1.0), Normal()), (Exponential(1.0), Gamma(2.0, 1.0)), (Dirac(0.5), Normal()),
    (Normal(), Dirac(0.5)), (Poisson(1.0), Bernoulli(0.5)), (Uniform(0.0, 2.0), Uniform(0.0, 1.0)), (Normal(), Cauchy()),
    (Beta(2.0, 3.0), Uniform()), (Normal(1.0, 2.0), Lebesgue()), (Lebesgue(), Normal()), (Normal(), Poisson(1.0)), (StudentT(3.0), Normal()),
]
const RELATIVE_CASES = Any[
    [(μ, ν, real_points) for (μ, ν) in RELATIVE_PAIRS]...,
    (Normal(1.0, 2.0)^2, Normal()^2, vectors(real_points, 2)), (Normal()^2, Exponential(1.0)^2, vectors(real_points, 2)),
    (Product(Normal(), Exponential(1.0)), Product(Cauchy(), Normal()), pairs_of(real_points, real_points)),
    (Product(Dirac(0.5), Poisson(1.0)), Product(Normal(), Bernoulli(0.5)), pairs_of(real_points, real_points)),
]
@testset "Relative densities" begin
    for (a, b, points) in RELATIVE_CASES
        x = variable(:x)
        p = compile_staged(LogDensityRel(a, b, x), StageEnv(eval_vars = [x]))
        q, r = materialize(a), materialize(b)
        check("$q relative to $r", points | ANY_POINTS) do point
            faithful(() -> interpret(p, Dict{Variable,Any}(x => point)), () -> logdensity_rel(q, r, point), () -> logdensity_rel(q, r, precise(point)))
        end
    end
end

###############################################################################
# Performance

"Values for a model with `n` observations, none of them special"
function ordinary_values(m::Model, n)
    rng, p = Xoshiro(1), 3
    value = (
        n = n, X = randn(rng, n, p), t = 1 .+ rand(rng, n), g = rand(rng, 1:p, n), s = 1 .+ rand(rng, n), a = 0.3, b = -0.2, μ = 0.4,
        β = randn(rng, p), θ = randn(rng, p), σ = occursin("own scales", m.name) ? [0.8, 1.0, 1.3] : 1.2,
    )
    counts = any(name -> occursin(name, m.name), ("logistic", "Poisson"))
    return merge(value[(m.known..., m.unknown...)], (y = counts ? rand(rng, 0:1, n) : randn(rng, n),))
end

allocated(f, xs) = @allocated f(; xs...)
"The time of a call to `f` in seconds, without interruptions"
function shortest_time(f, repeats = 30)
    calls = max(1, ceil(Int, 1e-4 / max(1e-9, @elapsed f())))
    return minimum(_ -> @elapsed(foreach(_ -> f(), 1:calls)), 1:repeats) / calls
end

@testset "Evaluation of $(m.name) is inferred, doesn't allocate, and is fast" for m in MODELS
    p = plan(m)
    v = ordinary_values(m, 1000)
    f, pars = bind(p, m, v), v[m.unknown]
    @test @inferred(f(; pars...)) isa Float64
    allocated(f, pars)
    @test allocated(f, pars) == 0
    # The time limit leaves room for noise. Ideally the ratio is well below one.
    @test shortest_time(() -> f(; pars...)) < 1.5 * shortest_time(() -> plain(m, v))

    duals = unflat(m, v, with_partials(flat(m, v)))[m.unknown]
    @test @inferred(f(; duals...)) isa ForwardDiff.Dual
    allocated(f, duals)
    @test allocated(f, duals) == 0

    # Optimizers often start at zero, and end where a sum of residuals is exactly zero
    at_zero = merge(v, NamedTuple{keys(pars)}(map((k, x) -> k === :σ ? x : zero(x), keys(pars), values(pars))))
    for u in (v, at_zero, merge(at_zero, (y = zero(v.y),)))
        g = bind(p, m, u)
        first_order = unflat(m, u, with_partials(flat(m, u)))[m.unknown]
        second_order = unflat(m, u, with_partials(with_partials(flat(m, u))))[m.unknown]
        @test is_fast(g, u[m.unknown])
        @test is_fast(g, first_order)
        @test is_fast(g, second_order)
    end
end
