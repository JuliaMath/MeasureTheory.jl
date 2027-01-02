# A log-potential includes its additive constant. It is needed for the
# probability of the observation even when it cancels from the posterior.
abstract type AbstractLogPotential <: SymTerm end
const Coefficient = Union{Real,SymTerm}
SymbolicCodegen.sortof(::AbstractLogPotential) = SORT_MAP
is_function(::AbstractLogPotential) = true

"""
    LogMonomialPotential(a, b, c = 0)

The function `p -> a*log(p) + b*log1p(-p) + c` on probabilities. A zero
exponent contributes zero at either endpoint.
"""
struct LogMonomialPotential <: AbstractLogPotential
    a::Coefficient
    b::Coefficient
    c::Coefficient
end

"""
    LogLinearPotential(a, b, c = 0)

The function `x -> a*log(x) - b*x + c` on nonnegative rates.
"""
struct LogLinearPotential <: AbstractLogPotential
    a::Coefficient
    b::Coefficient
    c::Coefficient
end

"""
    QuadraticPotential(J, h, c = 0)

The scalar log-potential `x -> -J*x^2/2 + h*x + c` in information form.
"""
struct QuadraticPotential <: AbstractLogPotential
    J::Coefficient
    h::Coefficient
    c::Coefficient
end

LogMonomialPotential(a, b) = LogMonomialPotential(a, b, 0.0)
LogLinearPotential(a, b) = LogLinearPotential(a, b, 0.0)
QuadraticPotential(J, h) = QuadraticPotential(J, h, 0.0)

_potential_value(::Type{LogMonomialPotential}, a, b, c, x) = xlogy(a, x) + xlog1py(b, -float(x)) + c
_potential_value(::Type{LogLinearPotential}, a, b, c, x) = xlogy(a, x) - b * float(x) + c
_potential_value(::Type{QuadraticPotential}, J, h, c, x) = (h - (J * float(x)) / 2) * x + c
_function(T, a, b, c) = x -> _potential_value(T, a, b, c, x)
SymbolicCodegen.runtime(p::AbstractLogPotential) = (_function, (typeof(p), TI.arguments(p)...))
(p::AbstractLogPotential)(x) = SymCall(_potential_value, (typeof(p), TI.arguments(p)..., x))

# E-graph actions. Never let the binder of one weight capture a free variable
# of the other, even when both functions already have canonical names.
_combine_weights(_, _, _) = nothing
function _combine_weights(f::T, g::T, m) where {T<:AbstractLogPotential}
    return LogWeight(_add_potentials(f, g), m)
end
_add_potentials(f::T, g::T) where {T<:AbstractLogPotential} = T(map(_increment, TI.arguments(f), TI.arguments(g))...)
_scale_potential(f::T, k) where {T<:AbstractLogPotential} = T(map(v -> _call(*, _call(float, v), k), TI.arguments(f))...)
function _combine_weights(f::Lambda, g::Lambda, m)
    _unary(f) && _unary(g) || return nothing
    x = variable(:x)
    l = substitute(f.body, only(f.vars) => x)
    r = substitute(g.body, only(g.vars) => x)
    return _canonical(LogWeight(Lambda(x, l + r), m))
end
function _combine_weights(f::Union{AbstractLogPotential,Lambda}, c, m)
    return is_function(c) ? nothing : LogWeight(c, LogWeight(f, m))
end

_tilted(_, _) = nothing
function _tilted(f::AbstractLogPotential, m::Dist)
    are_valid(m) || return nothing
    return _update(f, m.ctor, parameters(m))
end
function _tilted(f::Lambda, m::Dist)
    _unary(f) && are_valid(m) || return nothing
    x = only(f.vars)
    if f.body isa LogDensity && f.body.measure isa Dist
        # A bind may have exposed a conjugate prior only after the original
        # joint had been expressed as a likelihood weighting its base.
        q = f.body
        x in freevars(q.point) && return nothing
        pair = conjugate(m, x, q.measure)
        pair === nothing && return nothing
        predictive, posterior = pair
        return LogWeight(LogDensity(predictive, q.point), posterior(q.point))
    end
    f.body isa LogDensity && return _replicates(m, f.body, x)
    p = _potential(m.ctor, f.body, x)
    p !== nothing && can_tilt_from_lambda(m.ctor, parameters(m), p) || return nothing
    return _tilted(p, m)
end

# Integrating a likelihood gives the density of the observation vector. Its
# components share the same latent variable, so it isn't a product of marginals.
function _predictive(m, k, y)
    _unary(k) && k.body isa Power || return nothing
    x = variable(:x)
    likelihood = substitute(k.body, only(k.vars) => x)
    update = _tilted(Lambda(x, LogDensity(likelihood, y)), m)
    return update === nothing ? nothing : update.logpotential
end

_update(_, _, _) = nothing
function _update(f::LogMonomialPotential, ::Type{Beta}, prior::NamedTuple{(:α, :β)})
    (; α, β) = prior
    a, b = _increment(α, f.a), _increment(β, f.b)
    _positive_shape(a) && _positive_shape(b) || return nothing
    z = _numeric(_beta_evidence, α, β, f.a, f.b, f.c)
    return LogWeight(z, _dist(Beta; α = a, β = b))
end
_positive_shape(x) = !(x isa Real) || MeasureTheory._ispos_real(x)
function _beta_evidence(α, β, a, b, c)
    s, t, _ = MeasureTheory._widened(α, β)
    isinf(s + t) && isfinite(s) && isfinite(t) && return c + MeasureTheory._large_beta_moment(s, t, a, b)
    if isinteger(a) && a >= 0 && isinteger(b) && b >= 0
        return c + _rising(s, a) + _rising(t, b) - _rising(s + t, float(a) + b)
    end
    return c + logbeta(s + a, t + b) - logbeta(s, t)
end
_rising(a, n) = MeasureTheory._log_rising(a, log(a), n)

function _update(f::LogLinearPotential, ::Type{Gamma}, prior::NamedTuple)
    pars = _gamma_params(prior)
    pars === nothing && return nothing
    k, logλ = pars
    _positive_shape(_increment(k, f.a)) || return nothing
    f.b isa Real && !MeasureTheory._isnonneg_real(f.b) && return nothing
    z = _numeric(_gamma_evidence, k, logλ, f.a, f.b, f.c)
    return LogWeight(z, _gamma_posterior(prior, k, logλ, f.a, f.b))
end
function _gamma_evidence(k, logλ, a, b, c)
    s = float(k)
    rise = isinteger(a) && a >= 0 ? _rising(s, a) : loggamma(s + a) - loggamma(s)
    return c + rise - s * _rate_change(logλ, b) - a * _add_log_rate(logλ, b)
end

function _update(f::QuadraticPotential, ::Type{Normal}, prior::NamedTuple)
    m, s = get(prior, :μ, 0.0), _normal_sd(prior)
    s === nothing && return nothing
    f.J isa Real && !MeasureTheory._isnonneg_real(f.J) && return nothing
    result = SymCall(_gaussian_update, (m, s, f.J, f.h, f.c))
    return LogWeight(symfield(result, :evidence),
                     _dist(Normal; μ = symfield(result, :mean), σ = symfield(result, :sd)))
end
function _gaussian_update(m, s, J, h, c)
    MeasureTheory._isnonneg_real(J) || throw(DomainError(J, "A Gaussian precision must be nonnegative"))
    v = (float(s) * J) * s
    if isfinite(v)
        logratio = log1p(v) / 2
        ratio = inv(sqrt(1 + v))
        sd = s * ratio
    else
        # Work in precision units when s * sqrt(J) would overflow.
        sd = inv(hypot(inv(float(s)), sqrt(J)))
        ratio = sd / s
        logratio = log(s) - log(sd)
    end
    mean = (m * ratio) * ratio + (h * sd) * sd
    # Evaluate the log-density ratio at the new mean.
    evidence = c - logratio + (h - (J * mean) / 2) * mean - ((mean - m) / s)^2 / 2
    return (; mean, sd, evidence)
end

_potential(_, _, _) = nothing
_potential(::Type{Beta}, t::SymCall, x) = _recognize(LogMonomialPotential, t, x)
_potential(::Type{Gamma}, t::SymCall, x) = _recognize(LogLinearPotential, t, x)
_potential(::Type{Normal}, t::SymCall, x) = _recognize(QuadraticPotential, t, x)

# This analysis is used by the functional-weight e-graph rule. Return a
# candidate only when *every* summand belongs to the same family.
function _recognize(T, t, x)
    t isa Coefficient || return nothing
    x in freevars(t) || return T(0, 0, t)
    t == x && T === QuadraticPotential && return T(0, 1)
    t == x && T === LogLinearPotential && return T(0, -1)
    t isa SymCall || return nothing
    args = t.args
    if T === QuadraticPotential && (t == abs2(x) || t == x^2 || t == x * x)
        return T(-2, 0)
    elseif t.op === log && T !== QuadraticPotential && length(args) == 1
        only(args) == x && return T(1, 0)
        T === LogMonomialPotential && only(args) == 1 - x && return T(0, 1)
    elseif t.op === log1p && T === LogMonomialPotential && length(args) == 1 && only(args) == -x
        return T(0, 1)
    elseif t.op === (-) && length(args) == 1
        a = _recognize(T, only(args), x)
        return a === nothing ? nothing : _scale_potential(a, -1)
    elseif t.op in (+, -) && length(args) == 2
        a, b = map(v -> _recognize(T, v, x), args)
        (a isa T && b isa T) || return nothing
        return _add_potentials(a, t.op === (+) ? b : _scale_potential(b, -1))
    elseif t.op === (*) && length(args) == 2
        a, k = x in freevars(first(args)) ? args : reverse(args)
        (x in freevars(k) || !(k isa Coefficient)) && return nothing
        f = _recognize(T, a, x)
        return f === nothing ? nothing : _scale_potential(f, k)
    end
    return nothing
end

# The summary is an expression in the observations. It can be cached at
# binding time even when the hyperparameters are still unknown.
function _replicates(prior, q::LogDensity, x)
    prior.ctor === Normal && return _normal_replicates(parameters(prior), q, x)
    m, y = q.measure, q.point
    m isa Power && m.base isa Dist && _has_finite_size(m) || return nothing
    (x in freevars(y) || x in freevars(m.dims)) && return nothing
    return _batch(prior.ctor, parameters(prior), m.base.ctor, parameters(m.base), x, m.dims, y)
end
_batch(_, _, _, _, _, _, _) = nothing
function _batch(::Type{Beta}, prior, ::Type{Binomial}, p::NamedTuple{(:n, :p)}, x, dims, y)
    p.p == x && !(x in freevars(p.n)) || return nothing
    return _binomial_update(prior, SymCall(_binomial_stats, (p.n, dims, y)))
end
function _batch(::Type{Beta}, prior, ::Type{Bernoulli}, p::NamedTuple{(:p,)}, x, dims, y)
    p.p == x || return nothing
    return _binomial_update(prior, SymCall(_binomial_stats, (1, dims, y)))
end
function _batch(::Type{Gamma}, prior, ::Type{Poisson}, p::NamedTuple{(:λ,)}, x, dims, y)
    p.λ == x || return nothing
    pars = _gamma_params(prior)
    pars === nothing && return nothing
    k, logλ = pars
    stats = SymCall(_poisson_stats, (dims, y))
    post = _gamma_posterior(prior, k, logλ, symfield(stats, :a), symfield(stats, :b))
    return LogWeight(SymCall(_poisson_evidence, (k, logλ, stats)), post)
end
function _poisson_evidence(k, logλ, stats)
    (; a, b, c) = stats
    iszero(b) && return c
    # The pooled count is Gamma-Poisson with exposure b. Its split
    # over observations is independent of the prior.
    return c + logdensityof(NegativeBinomial(r = k, logitp = log(b) - logλ), a)
end

_binomial_update(_, _) = nothing
function _binomial_update(prior::NamedTuple{(:α, :β)}, stats)
    (; α, β) = prior
    post = _dist(Beta; α = _increment(α, symfield(stats, :a)), β = _increment(β, symfield(stats, :b)))
    return LogWeight(SymCall(_binomial_evidence, (α, β, stats)), post)
end
function _binomial_evidence(α, β, stats)
    (; a, b, c) = stats
    a + b <= MeasureTheory._COUNT_DIRECT_LIMIT && return _beta_evidence(α, β, a, b, c)
    return c + MeasureTheory._betabinom_counts(a, b, α, β)
end

function _check_batch(dims, y)
    shape = dims isa Tuple ? dims : (dims,)
    has_size(y, true, shape...) || throw(DimensionMismatch("Expected a real array of size $dims"))
end
function _binomial_stats(n, dims, y)
    _check_batch(dims, y)
    MeasureTheory._isnonneg_int(n) || throw(DomainError(n, "Expected a nonnegative trial count"))
    a = b = c = 0.0
    large = n > MeasureTheory._COUNT_DIRECT_LIMIT
    for v in y
        MeasureTheory._isnonneg_int(v) && v <= n || return (a = 0., b = 0., c = -Inf)
        k, m = float(v), MeasureTheory._centered(n, v)
        if large
            # Condition on the pooled count. Each split has a hypergeometric
            # probability. Evaluate it as a ratio of binomial probabilities
            # near their peaks, so no large combinatorial terms cancel.
            if !iszero(a + b)
                total = (a + k) + (b + m)
                p, q = (a + k) / total, (b + m) / total
                c += MeasureTheory._log_binomial_counts(a, b, p, q) +
                     MeasureTheory._log_binomial_counts(k, m, p, q) -
                     MeasureTheory._log_binomial_counts(a + k, b + m, p, q)
            end
        else
            c += MeasureTheory._logchoose(n, v)
        end
        a += k
        b += m
    end
    if !large && a + b > MeasureTheory._COUNT_DIRECT_LIMIT
        c -= MeasureTheory._logchoose(a + b, a)
    end
    return (; a, b, c)
end
function _poisson_stats(dims, y)
    _check_batch(dims, y)
    a = b = c = 0.0
    for v in y
        MeasureTheory._isnonneg_int(v) || return (a = 0., b = 0., c = -Inf)
        # Given the first b+1 observations' total, the last count is
        # Binomial with probability 1/(b+1). Accumulate that probability
        # in one pass without large log-factorials.
        iszero(b) || (c += MeasureTheory._log_binomial_counts(float(v), a, inv(b + 1), b / (b + 1)))
        a += v
        b += 1
    end
    return (; a, b, c)
end

# Keep the centered form for a Gaussian sample. Turning this into a
# polynomial in the mean would subtract nearly equal sums of squares.
function _normal_replicates(prior, q, x)
    m, y = q.measure, q.point
    m isa Power && m.base isa Dist && m.base.ctor === Normal || return nothing
    are_valid(m.base) && _has_finite_size(m) || return nothing
    (x in freevars(y) || x in freevars(m.dims)) && return nothing
    p = parameters(m.base)
    s, t = _normal_sd(prior), _normal_sd(p)
    (s === nothing || t === nothing || x in freevars(t)) && return nothing
    line = _affine_mean(get(p, :μ, 0.), x)
    line === nothing && return nothing
    stats = SymCall(_normal_stats, (m.dims, y))
    result = SymCall(_normal_batch, (get(prior, :μ, 0.), s, line..., t, stats))
    return LogWeight(symfield(result, :evidence),
                     _dist(Normal; μ = symfield(result, :mean), σ = symfield(result, :sd)))
end

function _normal_stats(dims, y)
    _check_batch(dims, y)
    n, anchor, shift, rms = 0, 0., 0., 0.
    for v in y
        isfinite(v) || return (n = -1, anchor = 0., shift = 0., rms = NaN)
        n += 1
        if n == 1
            anchor = float(v)
        else
            # Welford's update for the root-mean-square deviation. This
            # remains scaled even when every squared deviation would overflow.
            δ = ((float(v) - anchor) - shift) / n
            if !isfinite(δ)
                shift += anchor
                anchor = zero(anchor)
                δ = float(v) / n - shift / n
            end
            rms = hypot(rms * sqrt((n - 1) / n), δ * sqrt(n - 1))
            shift += δ
        end
    end
    return (; n, anchor, shift, rms)
end

function _normal_batch(m, s, a, b, t, stats)
    (; n, anchor, shift, rms) = stats
    n <= 0 && return (mean = m, sd = s, evidence = n == 0 ? 0. : -Inf)
    args = (m, s, a, b, t, anchor, shift, rms)
    result = _normal_batch_values(n, args...)
    all(isfinite, result) && result.sd > 0 && return result
    return _wide_batch(typeof(result), n, args)
end

# The residual or a*s can overflow even when the posterior and log evidence
# fit. Widen only the summary, preserving the partials of each dual number.
@noinline function _wide_batch(::Type{T}, n, args) where {T}
    wide = map(x -> x * one(BigFloat), args)
    return convert(T, _normal_batch_values(n, wide...))
end

function _normal_batch_values(n, m, s, a, b, t, anchor, shift, rms)
    u, se = a * float(s), t / sqrt(n)
    r = hypot(u, se)
    centered = (anchor - b) + shift
    mean = _posterior_mean(m, centered, 0., s, se, a, u, r)
    sd = _posterior_sd(s, se, r)
    z = (((anchor - b) - a * float(m)) + shift) / r
    evidence = -n * (log(2π) + (rms / t)^2) / 2 - (n - 1) * log(t) - log(n) / 2 - log(r) - z^2 / 2
    return (; mean, sd, evidence)
end
