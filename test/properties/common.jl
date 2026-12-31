const MB = MeasureBase
const COV = MeasureBase.ChangesOfVariables
const LEF = MeasureTheory.LogExpFunctions

const EXAMPLES = parse(Int, get(ENV, "MEASURETHEORY_PROPERTY_EXAMPLES", "100"))

# Exported names exercised by at least one property (checked in `coverage.jl`)
const COVERED = Set{Symbol}()
covers!(names::Symbol...) = union!(COVERED, names)

"Argument list drawn from `gens`"
struct Args <: Data.Possibility{Vector{Any}}
    gens::Vector{Any}
end
Data.produce!(tc::Supposition.TestCase, args::Args) = Any[Data.produce!(tc, g) for g in args.gens]

"""
    check(law, name, gens...; examples = EXAMPLES, broken = false)

Assert that `law(x₁, x₂, ...)` holds for values drawn from `gens`, inside a testset called `name`.
Pass `broken = true` for a known upstream defect: the test then fails once the defect is fixed.

The types of `law` and `gens` are hidden from the compiler: otherwise Supposition's engine is
recompiled for each of the ~2000 properties, which takes twice as long as testing them.
"""
function check(@nospecialize(law), name::AbstractString, @nospecialize(gens::Data.Possibility...);
        examples::Int = EXAMPLES, broken::Bool = false)
    args, hidden = Args(Any[gens...]), Ref{Any}(law)
    @testset "$name" begin
        @check max_examples = examples db = false broken = broken function property(x = args)
            hidden[](x...)::Bool
        end
    end
end

###############################################################################
# Generators
#
# `between` and `positive` are uniform on a linear / logarithmic grid, and shrink toward `lo`.

const GRID = 2^20
between(lo, hi) = map(i -> lo + (hi - lo) * (i / GRID), Data.Integers(0, GRID))
positive(lo, hi) = map(i -> exp(log(lo) + (log(hi) - log(lo)) * (i / GRID)), Data.Integers(0, GRID))
vectors(g, n) = Data.Vectors(g; min_size = n, max_size = n)
vectors(g, lo, hi) = Data.Vectors(g; min_size = lo, max_size = hi)
params(; gens...) = map((xs...) -> NamedTuple{keys(gens)}(xs), values(values(gens))...)

const location = between(-10.0, 10.0)
const scale = positive(0.05, 20.0)
const shape = positive(0.3, 30.0)
const probability = between(0.001, 0.999)
const level = between(1e-4, 1 - 1e-4)        # quantile level
# Clear of singular endpoints, and of the mode, where the densities of Laplace and GeneralizedNormal have a kink or cusp:
# finite differences cannot resolve those
const smooth_level = map(u -> u < 0.5 ? u - 1e-3 : u + 1e-3, between(0.02, 0.98))
# The log of a probability. Half of them are close to that of the smallest number.
const loglevel = map(-, positive(1e-12, 1e4)) | between(-745.0, -640.0)
const zscore = between(-5.0, 5.0)
const seed = Data.Integers(0, 2^30)

const normals = map((μ, σ) -> Normal(μ, σ), between(-4.0, 4.0), positive(0.2, 5.0))
const reals = between(-8.0, 8.0)

"Well-conditioned lower-triangular Cholesky factor from a vector of coordinates in [-1, 1]"
function tril_factor(k, u)
    L, n = zeros(k, k), 0
    for j in 1:k, i in j:k
        n += 1
        L[i, j] = i == j ? exp(1.2 * u[n]) : 1.5 * u[n]
    end
    return LowerTriangular(L)
end
const unit = between(-1.0, 1.0)
const factor = Data.bind(k -> map(u -> tril_factor(k, u), vectors(unit, (k * (k + 1)) ÷ 2)), Data.Integers(1, 4))
const coords = vectors(between(-4.0, 4.0), 16)        # enough coordinates for any case
const concentrations = vectors(positive(0.1, 20.0), 2, 5)
const logistic_std = MB.StdLogistic()

const EDGE_REALS = Any[
    0.0, -0.0, 1.0, nextfloat(0.0), -nextfloat(0.0), floatmin(), floatmax(), -floatmax(), Inf, -Inf, NaN,
    prevfloat(1.0), nextfloat(1.0), 2.0^53, 2.0^63, -2.0^63, 1e20, 1e300,
    0, 1, -1, typemax(Int), typemin(Int), typemax(Int) - 1,
]
# Arbitrary IEEE floats and Ints, with the classic overflow boundaries drawn often
const any_real =
    Data.Floats{Float64}(; infs = true, nans = true) |
    Data.Integers(typemin(Int), typemax(Int)) |
    Data.SampledFrom(EDGE_REALS)
const any_int = Data.Integers(typemin(Int), typemax(Int)) | Data.SampledFrom(filter(x -> x isa Int, EDGE_REALS)) |
    Data.Integers(-100, 100)
const WRONG_TYPES = (nothing, missing, "invalid", :x, (1, 2, 3, 4))

###############################################################################
# Numerical helpers

approx(a, b; rtol = 1e-7, atol = 1e-7) = a == b || isapprox(a, b; rtol, atol)

"Is recovering `z` from the rounded `y = f(z)` well conditioned, given `log|dy/dz|`?"
invertible(y::Real, ladj::Real) = eps(float(abs(y))) * exp(-ladj) < 1e-9

"In support ⇒ log-density is not NaN; out of support ⇒ density is exactly zero. Never throws."
function safe_density(d, x)
    ℓ = logdensityof(d, x)
    return insupportof(d, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(d, x)))
end

"The types of the floating-point parameters of `d`"
numbertypes(d) = unique(filter(T -> T <: AbstractFloat, collect(Type, map(eltype, values(MeasureTheory.paramsof(d))))))
numbertypes(d::MB.Half) = numbertypes(MB.unhalf(d))
in_float32(p) = p isa AbstractFloat ? Float32(p) : p isa AbstractArray{<:AbstractFloat} ? Float32.(p) : p
in_float64(p) = p isa Float32 ? Float64(p) : p isa AbstractArray{Float32} ? Float64.(p) : p
in_float64(d::MeasureTheory.MeasureFamily) =
    MeasureTheory.ConstructionBase.constructorof(typeof(d))(map(in_float64, MeasureTheory.paramsof(d)))
in_float64(d::MB.Half) = MB.Half(in_float64(MB.unhalf(d)))

"Is `F` a CDF at `x ≤ y`? Monotone up to rounding, with the right limits."
function cdf_laws(F, x, y)
    (isnan(x) || isnan(y)) && return true
    a, b = F(min(x, y)), F(max(x, y))
    return 0 ≤ a ≤ b + 1e-14 && b ≤ 1 && F(-Inf) == 0 && F(Inf) == 1
end

"The CDF, its complement and their logs, at any real number"
tails_are_total(d, x) =
    isnan(x) || (0 ≤ MB.csmf(d, x) ≤ 1 && all(logF -> logF(d, x) ≤ 0, (MB.logsmf, MB.logcsmf)))

rejects_wrong_types(d, xs = WRONG_TYPES) = all(x -> insupportof(d, x) === false, xs)

"Is `f()` an error that says what's wrong with an argument?"
throws_argument_error(f) =
    try
        f()
        false
    catch e
        e isa ArgumentError || rethrow()
    end
wrong_types_are_errors(d, xs = WRONG_TYPES) =
    rejects_wrong_types(d, xs) && all(x -> throws_argument_error(() -> logdensityof(d, x)), xs)

"""
Numbers just below and above `x`, at the relative distance `near`. Extreme numbers aren't told apart, because `x / σ` can
overflow or underflow.
"""
function neighbors(x, near = 0.0)
    abs(x) < 1e-290 && return (-1e-290, 1e-290)
    abs(x) > 1e290 && return minmax(copysign(1e290, x), copysign(Inf, x))
    δ = near * abs(x)
    return (prevfloat(x - δ, 4), nextfloat(x + δ, 4))
end

"Does `x` solve `F(x) == q` up to relative error `rtol`, or up to the relative error `near` of `x`?"
function solves(F, x, q; rtol = 1e-6, atol = 1e-13, near = 0.0)
    a, b = minmax(map(F, neighbors(x, near))...)
    tol = rtol * abs(q) + atol
    return a ≤ q + tol && b ≥ q - tol
end

"""
Fourth-order central difference of `f` in coordinate `i`. The best step depends on the curvature,
so a derivative is accepted if it matches at any step.
"""
function matches_fd(g, f, θ, i; rtol = 1e-4, atol = 1e-4)
    at(δ) = (v = copy(θ); v[i] += δ; f(v))
    return any((1e-4, 1e-5, 1e-6, 1e-7, 1e-8)) do h
        δ = h * max(abs(θ[i]), 1e-2)
        isapprox(g, (8 * (at(δ) - at(-δ)) - (at(2δ) - at(-2δ))) / (12δ); rtol, atol)
    end
end
gradient_matches_fd(f, θ; kwargs...) =
    (g = ForwardDiff.gradient(f, θ); all(i -> matches_fd(g[i], f, θ, i; kwargs...), eachindex(θ)))

"Lower triangle of a symmetric or triangular matrix, as a vector"
vech(M) = [M[i, j] for j in axes(M, 2) for i in j:size(M, 1)]
spd(M) = Matrix(Symmetric(M))

"""
Laws of the transport `f` from `ν` to `d`, at `z`: inverse, log-Jacobian and measure preservation.
`flat` maps a variate of `d` to independent coordinates.
"""
function transport_laws(d, ν, z; flat = identity, rtol = 1e-4, atol = 1e-4)
    f = transport_to(d, ν)
    y, ladj = COV.with_logabsdet_jacobian(f, z)
    J = first(logabsdet(ForwardDiff.jacobian(v -> flat(f(v)), z)))
    z′, ladj′ = COV.with_logabsdet_jacobian(inverse(f), y)
    return insupportof(d, y) && isapprox(z′, z; rtol, atol) && approx(ladj, J; rtol, atol) &&
        approx(ladj, -ladj′; rtol, atol) && approx(logdensityof(ν, z), logdensityof(d, y) + ladj; rtol, atol)
end

"Laws of a TransformVariables bijection `t` onto the support of `d` (or just onto its image)"
function bijection_laws(t, z; d = nothing, flat = identity, rtol = 1e-5, atol = 1e-5)
    y, ℓ = TV.transform_and_logjac(t, z)
    J = isempty(z) ? 0.0 : first(logabsdet(ForwardDiff.jacobian(v -> flat(TV.transform(t, v)), z)))
    return (d === nothing || insupportof(d, y)) && isapprox(TV.inverse(t, y), z; rtol, atol) && approx(ℓ, J; rtol, atol)
end

###############################################################################
# Do draws have the right distribution?

"""
Could `us` be independent draws from `StdUniform()`? The largest distance `D` between their empirical
CDF and `u -> u` satisfies `P(D > ε) ≤ 2exp(-2nε²)` for every `n` (Massart 1990), so a right sampler
fails with probability at most 1e-12. With `n = 4000`, a CDF that is wrong by 0.12 at any point fails
nearly always.
"""
function looks_uniform(us)
    n, v = length(us), sort!(collect(Float64, us))
    all(u -> 0 ≤ u ≤ 1, v) || return false
    D = maximum(i -> max(i / n - v[i], v[i] - (i - 1) / n), 1:n; init = 0.0)
    return 2exp(-2n * D^2) > 1e-12
end

const DRAWS = 4000

"""
Does the number `f(x)` have the distribution `expected` (from Distributions.jl) for draws `x` from `d`, single ones and those
of a power?
"""
function draws_follow(f, d, expected, rng)
    cdf_below(y) = expected isa Dists.DiscreteDistribution ? Dists.cdf(expected, y - 1) : Dists.cdf(expected, y)
    level(x) = (y = f(x); a = cdf_below(y); a + rand(rng) * (Dists.cdf(expected, y) - a))
    return looks_uniform([level(rand(rng, d)) for _ in 1:DRAWS]) && looks_uniform([level(x) for x in rand(rng, d^DRAWS)])
end

"""
A uniform value for each of the integer draws `xs` from `d`: one between `F(x - 1)` and `F(x)`, where `F` adds up
the density. Only 10^4 values are told apart, because some tails are heavy.
"""
function discrete_levels(d, xs, rng)
    lo = Int(minimum(xs))
    hi = Int(min(maximum(xs), lo + 10^4))
    # Nothing is known about the values below the smallest draw, except that they should be rare
    F = cumsum([sum(k -> densityof(d, k), (lo - 1000):(lo - 1)); [densityof(d, k) for k in lo:hi]])
    return map(xs) do x
        a, b = x > hi ? (F[end], 1.0) : (F[Int(x) - lo + 1], F[Int(x) - lo + 2])
        min(a + rand(rng) * (b - a), 1.0)
    end
end

###############################################################################
# Laws for measures with atoms

# Points next to an atom that have no other atom in between
before(k::Integer) = k - 1
before(x) = x - 1e-9 * (1 + abs(x))
after(k::Integer) = k + 1
after(x) = x + 1e-9 * (1 + abs(x))

"""
Laws for both tails of measures with atoms. A quantile is the first atom that reaches a level, so it can be checked
without a tolerance. Each value of `measures` is a collection of them.
"""
function discrete_tail_laws(label, measures)
    lower = ("lower", smf, invsmf, MB.logsmf, MB.invlogsmf, ≥)
    upper = ("upper", MB.csmf, MB.invcsmf, MB.logcsmf, MB.invlogcsmf, ≤)
    for (tail, F, invF, logF, invlogF, reaches) in (lower, upper)
        isfirst(F, k, p) = reaches(F(k), p) && !reaches(F(before(k)), p)
        check("$(label)quantiles of the $tail tail are the first to reach their level", measures, loglevel) do ds, l
            all(ds) do d
                # The last numbers above zero have less than two digits, and what they're computed from may round to zero
                1e-321 < exp(l) < 1 && !isfirst(k -> F(d, k), invF(d, exp(l)), exp(l)) && return false
                isfirst(k -> logF(d, k), invlogF(d, l), l)
            end
        end
        check("$(label)the $tail tail's probability and log agree", measures, loglevel) do ds, l
            all(ds) do d
                k = invlogF(d, l)
                approx(F(d, k), exp(logF(d, k)); rtol = 1e-11, atol = floatmin())
            end
        end
        check("$(label)the density adds up to the log of the $tail tail", measures, loglevel) do ds, l
            all(ds) do d
                k = invlogF(d, l)
                (more, less) = tail == "lower" ? (k, before(k)) : (before(k), k)
                approx(LEF.logaddexp(logF(d, less), logdensityof(d, k)), logF(d, more); rtol = 1e-10, atol = 1e-12)
            end
        end
    end
    check("$(label)both tails add up to one", measures, level) do ds, u
        all(ds) do d
            k = invsmf(d, u)
            approx(smf(d, k) + MB.csmf(d, k), 1.0; atol = 1e-13)
        end
    end
    check("$(label)intervals", measures, level, level) do ds, u, v
        all(ds) do d
            a, b = invsmf(d, u), invsmf(d, v)
            q = smf(d, a, b)
            approx(q, smf(d, b) - smf(d, a); atol = 1e-13) && approx(smf(d, a, invsmf(d, a, q)), q; atol = 1e-13)
        end
    end
    check("$(label)quantiles agree at both ends", measures; examples = 20) do ds
        all(ds) do d
            lo, hi = invsmf(d, 0.0), invsmf(d, 1.0)
            lo == MB.invcsmf(d, 1.0) == MB.invlogsmf(d, -Inf) == MB.invlogcsmf(d, 0.0) &&
                hi == MB.invcsmf(d, 0.0) == MB.invlogsmf(d, 0.0) == MB.invlogcsmf(d, -Inf) &&
                (isinf(lo) || insupportof(d, lo)) && !insupportof(d, before(lo)) && !insupportof(d, after(hi)) && smf(d, before(lo)) == 0 && smf(d, hi) == 1
        end
    end
end
