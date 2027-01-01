# Log-densities of parametric families as formulas.
#
# These repeat what `logdensity_def` and `basemeasure` compute for numbers. Calling those on
# symbolic parameters isn't an option: they branch on values and types, and where they don't
# fail they can lose a term. So each family has one method here, which is tested against
# `logdensityof` in `test/symbolic/properties/staging.jl`. A family without a method works
# too, but nothing is computed ahead of time for it.

using .MeasureTheory: Normal, Cauchy, Uniform, Gamma, Bernoulli, Poisson, Exponential, Beta, Binomial

"""
    density_formula(family, parameters::NamedTuple, x) -> Union{Nothing,Tuple}

The log-density of `family(; parameters...)` at `x` as `(conditions, value)`, or `nothing` if there
is no formula. The parameters, sorted by name, and `x` are given as variables. In the value, these
stand for floating point numbers, so `-x` and `x - 1` are safe even if the data has unsigned integers.
In the conditions they stand for the original values, so that comparisons are exact.

If all `conditions` hold, then `x` is a real number in the support. They need not hold on the
whole support, and they say nothing about the parameters: for parameters that make no sense the
value is not finite. In both cases `logdensityof` has the last word.
"""
density_formula(_, _, _) = nothing

# Unlike in the package, there's no clamping: for a `p` that isn't a probability the definition is used
_log_probability(p) = 0 <= p <= 1 ? log(p) : oftype(float(p), NaN)
_log1m_probability(p) = 0 <= p <= 1 ? log1p(-p) : oftype(float(p), NaN)
SymbolicCodegen.never_throws(::Union{typeof(_log_probability),typeof(_log1m_probability)}) = true
SymbolicCodegen.op_cost(::Union{typeof(_log_probability),typeof(_log1m_probability)}) = SymbolicCodegen.op_cost(log)

_is_finite(x) = Any[SymCall(MeasureTheory._isfinite_real, Any[x])]
_is_positive(x) = Any[SymCall(MeasureTheory._ispos_real, Any[x])]
_is_nonnegative(x) = Any[SymCall(MeasureTheory._isnonneg_real, Any[x])]
_is_count(x) = Any[SymCall(MeasureTheory._isnonneg_int, Any[x])]
_is_unit(x) = Any[SymCall(MeasureTheory.in𝕀, Any[x])]
_is_binary(x) = Any[SymCall(_zero_or_one, Any[x])]
_zero_or_one(x) = x isa Real && (x == 0 || x == 1)

# Location-scale families: `x` standardized, and the logarithm of the scale. Dividing by the
# scale, not multiplying by its inverse, tells the optimizer which part is the residual.
_standardize(p::NamedTuple, x) = _scaled_by(Base.structdiff(p, NamedTuple{(:μ,)}), haskey(p, :μ) ? x - p.μ : x)
_scaled_by(::@NamedTuple{}, r) = (r, 0)
_scaled_by(p::NamedTuple{(:σ,)}, r) = (r / p.σ, log(abs(p.σ)))
_scaled_by(p::NamedTuple{(:λ,)}, r) = (r / inv(p.λ), -log(abs(p.λ)))
_scaled_by(p::NamedTuple{(:logσ,)}, r) = (r / exp(p.logσ), p.logσ)
_scaled_by(p::NamedTuple{(:σ²,)}, r) = (r / sqrt(p.σ²), log(p.σ²) / 2)
_scaled_by(p::NamedTuple{(:τ,)}, r) = (r / inv(sqrt(p.τ)), -log(p.τ) / 2)
_scaled_by(::NamedTuple, _) = nothing

function density_formula(::Type{Normal}, p, x)
    standardized = _standardize(p, x)
    standardized === nothing && return nothing
    z, logscale = standardized
    return (_is_finite(x), -MeasureTheory.log2π / 2 - logscale - z^2 / 2)
end

function density_formula(::Type{Cauchy}, p, x)
    standardized = _standardize(p, x)
    standardized === nothing && return nothing
    z, logscale = standardized
    return (_is_finite(x), -float(MeasureTheory.logπ) - logscale - log1p(z^2))
end

density_formula(::Type{Uniform}, ::@NamedTuple{}, x) = (_is_unit(x), 0.0)
density_formula(::Type{Uniform}, p::NamedTuple{(:a, :b)}, x) =
    (Any[_is_finite(x); symge(x, p.a); symle(x, p.b)], -log(p.b - p.a))

density_formula(::Type{Gamma}, ::@NamedTuple{}, x) = (_is_positive(x), -x)
density_formula(::Type{Gamma}, (; k)::NamedTuple{(:k,)}, x) = (_is_positive(x), (k - 1) * log(x) - x - loggamma(k))
density_formula(::Type{Gamma}, (; k, σ)::NamedTuple{(:k, :σ)}, x) =
    (_is_positive(x), (k - 1) * log(x) - x / σ - k * log(σ) - loggamma(k))
density_formula(::Type{Gamma}, (; k, λ)::NamedTuple{(:k, :λ)}, x) =
    (_is_positive(x), (k - 1) * log(x) - x * λ + k * log(λ) - loggamma(k))
density_formula(::Type{Gamma}, (; k, logσ)::NamedTuple{(:k, :logσ)}, x) =
    (_is_positive(x), (k - 1) * log(x) - x * exp(-logσ) - k * logσ - loggamma(k))
density_formula(::Type{Gamma}, (; k, logλ)::NamedTuple{(:k, :logλ)}, x) =
    (_is_positive(x), (k - 1) * log(x) - x * exp(logλ) + k * logλ - loggamma(k))

density_formula(::Type{Exponential}, ::@NamedTuple{}, x) = (_is_nonnegative(x), -x)
density_formula(::Type{Exponential}, (; β)::NamedTuple{(:β,)}, x) = (_is_nonnegative(x), -x / β - log(β))
density_formula(::Type{Exponential}, (; λ)::NamedTuple{(:λ,)}, x) = (_is_nonnegative(x), -x * λ + log(λ))
density_formula(::Type{Exponential}, (; logβ)::NamedTuple{(:logβ,)}, x) = (_is_nonnegative(x), -x * exp(-logβ) - logβ)
density_formula(::Type{Exponential}, (; logλ)::NamedTuple{(:logλ,)}, x) = (_is_nonnegative(x), -x * exp(logλ) + logλ)

density_formula(::Type{Beta}, ::@NamedTuple{}, x) = (_is_unit(x), 0.0)
density_formula(::Type{Beta}, (; α, β)::NamedTuple{(:α, :β)}, x) =
    (_is_unit(x), xlogy(α - 1, x) + xlog1py(β - 1, -x) - logbeta(α, β))

# Two values are chosen by the data, not `x * log(p) + (1 - x) * log1p(-p)`, where a
# probability of zero would give `0 * -Inf`
density_formula(::Type{Bernoulli}, ::@NamedTuple{}, x) = (_is_binary(x), -float(MeasureTheory.logtwo))
density_formula(::Type{Bernoulli}, (; p)::NamedTuple{(:p,)}, x) =
    (_is_binary(x), IfTerm(symeq(x, 1), SymCall(_log_probability, [p]), SymCall(_log1m_probability, [p])))
density_formula(::Type{Bernoulli}, (; logitp)::NamedTuple{(:logitp,)}, x) =
    (_is_binary(x), IfTerm(symeq(x, 1), -log1pexp(-logitp), -log1pexp(logitp)))

density_formula(::Type{Poisson}, ::@NamedTuple{}, x) = (_is_count(x), -1.0 - loggamma(x + 1))
density_formula(::Type{Poisson}, (; λ)::NamedTuple{(:λ,)}, x) = (_direct_count(x), xlogy(x, λ) - λ - loggamma(x + 1))
density_formula(::Type{Poisson}, (; logλ)::NamedTuple{(:logλ,)}, x) =
    (_direct_count(x), x * logλ - exp(logλ) - loggamma(x + 1))

density_formula(::Type{Binomial}, (; n, p)::NamedTuple{(:n, :p)}, x) =
    (_is_count_up_to(x, n), _log_binomial(n, x) + xlogy(x, p) + xlog1py(_failures(n, x), -p))
density_formula(::Type{Binomial}, (; logitp, n)::NamedTuple{(:logitp, :n)}, x) =
    (_is_count_up_to(x, n), _log_binomial(n, x) - x * log1pexp(-logitp) - _failures(n, x) * log1pexp(logitp))
# Large counts need the family's cancellation-resistant density.
_direct_count(x) = [_is_count(x); symle(x, MeasureTheory._COUNT_DIRECT_LIMIT)]
_is_count_up_to(x, n) = [_is_count(x); symle(x, n); symle(n, MeasureTheory._COUNT_DIRECT_LIMIT)]
# Keep the failure count together when separating a sum. Distributing a large
# logit or the derivative of log1p(-p) over n - x can erase the other terms
# when all trials succeed. The ordinary log coefficient is exact at x = 0, n.
_failures(n, x) = SymCall(MeasureTheory._centered, [n, x])
_log_binomial(n, x) = SymCall(MeasureTheory._logchoose, [n, x])
