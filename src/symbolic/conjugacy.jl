# Pairs of a prior and a likelihood for which the marginal and the posterior are known.

"""
    conjugate(prior::Dist, x::Variable, likelihood::Dist) -> Union{Nothing,Tuple}

For `x ~ prior; y ~ likelihood`, the distribution of `y`, and the function that takes `y` to the
distribution of `x` given `y`. Returns `nothing` if these aren't known. Given a `y` that can't
occur, the parameters of that distribution need not be valid.
"""
conjugate(_, _, _) = nothing
conjugate(prior::Dist, x::Variable, likelihood::Dist) = are_valid(prior) && are_valid(likelihood) ?
    conjugate(prior.ctor, likelihood.ctor, parameters(prior), parameters(likelihood), x) : nothing
conjugate(_, _, ::NamedTuple, ::NamedTuple, _) = nothing

function conjugate(::Type{Beta}, ::Type{Binomial}, prior::NamedTuple{(:α, :β)}, likelihood::NamedTuple{(:n, :p)}, x)
    (; α, β), (; n, p) = prior, likelihood
    p == x && !(x in freevars(n)) || return nothing
    # Count failures before adding the prior. (β + n) - n can lose a small β entirely.
    return _dist(BetaBinomial; n, α, β), k -> _beta_posterior(α, β, n, k)
end

# Shapes may be integers, even narrow ones. A count must not wrap the shape.
_increment(a, n) = _call(+, _call(float, a), n)

function _count_shape(shape, count, trials)
    # The whole support fits, so even an unknown observation can use
    # integer arithmetic. Promote narrow priors before the addition.
    if shape isa Integer && trials isa Integer && 0 <= shape <= typemax(Int) &&
       0 <= trials <= typemax(Int) - Int(shape)
        return _call(+, Int(shape), count)
    end
    return _increment(shape, count)
end
_beta_posterior(α, β, n, k) = _dist(Beta; α = _count_shape(α, k, n), β = _count_shape(β, n - k, n))

function conjugate(::Type{Beta}, ::Type{Bernoulli}, prior::NamedTuple{(:α, :β)}, likelihood::NamedTuple{(:p,)}, x)
    likelihood.p == x || return nothing
    (; α, β) = prior
    predicted = _dist(Bernoulli; logitp = log(α) - log(β))
    return predicted, k -> _beta_posterior(α, β, 1, k)
end

function conjugate(::Type{Dirichlet}, ::Type{Multinomial}, prior::NamedTuple{(:α,)}, like::NamedTuple{(:n, :p)}, x)
    (; α), (; n, p) = prior, like
    p == x && !(x in freevars(n)) || return nothing
    return _dist(DirichletMultinomial; n, α), counts -> _dist(Dirichlet; α = SymCall(_concentrations, (α, counts)))
end
function _concentrations(α, counts)
    axes(α) == axes(counts) || throw(DimensionMismatch("One count per category is required"))
    return float.(α) .+ counts
end

# NegativeBinomial counts successes in this package, so its odds are the
# scale of the mixing Gamma. Keep log rates in log space.
_gamma_params(::NamedTuple) = nothing
_gamma_params(::@NamedTuple{}) = (1.0, 0.0)
_gamma_params(p::NamedTuple{(:k,)}) = (p.k, 0.0)
_gamma_params(p::NamedTuple{(:k, :λ)}) = (p.k, log(p.λ))
_gamma_params(p::NamedTuple{(:k, :σ)}) = (p.k, -log(p.σ))
_gamma_params(p::NamedTuple{(:k, :logλ)}) = (p.k, p.logλ)
_gamma_params(p::NamedTuple{(:k, :logσ)}) = (p.k, -_call(float, p.logσ))

function _gamma_posterior(prior, k, logλ, a, b)
    shape = _increment(k, a)
    if haskey(prior, :λ) || keys(prior) in ((), (:k,))
        return _dist(Gamma; k = shape, λ = _increment(get(prior, :λ, 1.), b))
    end
    return _dist(Gamma; k = shape, logλ = _numeric(_add_log_rate, logλ, b))
end

# log(b) has an infinite derivative at zero. The log of the new rate
# is differentiable there, including for a zero initial tilt.
_rate_change(l, b) = iszero(b) ? zero(l) : iszero(MeasureTheory._primal_val(b)) ?
    b * exp(-l) : log1pexp(log(b) - l)
_add_log_rate(l, b) = iszero(MeasureTheory._primal_val(b)) ? l + _rate_change(l, b) : logaddexp(l, log(b))
function conjugate(::Type{Gamma}, ::Type{Poisson}, prior::NamedTuple, likelihood::NamedTuple{(:λ,)}, x)
    likelihood.λ == x || return nothing
    pars = _gamma_params(prior)
    pars === nothing && return nothing
    k, logλ = pars
    return _dist(NegativeBinomial; r = k, logitp = -_call(float, logλ)),
           y -> _gamma_posterior(prior, k, logλ, y, 1)
end

# Pure numeric kernels can run immediately on constants, or in generated code
# when some inputs are variables. No symbolic numbers enter the kernels.
_numeric(f, xs...) = all(x -> x isa Real, xs) ? f(xs...) : SymCall(f, xs)

function conjugate(::Type{Normal}, ::Type{Normal}, prior::NamedTuple, likelihood::NamedTuple, x)
    m, s = get(prior, :μ, 0.0), _normal_sd(prior)
    line, t = _affine_mean(get(likelihood, :μ, 0.0), x), _normal_sd(likelihood)
    (line === nothing || s === nothing || t === nothing || x in freevars(t)) && return nothing
    a, b = line
    u = _call(*, a, _call(float, s))
    r = _numeric(hypot, u, t)
    r isa Real && !(0 < r < Inf) && return nothing
    marginal = _dist(Normal; μ = _affine_location(a, m, b), σ = r)
    posterior(y) = _dist(Normal; μ = _numeric(_posterior_mean, m, y, b, s, t, a, u, r),
                         σ = _numeric(_posterior_sd, s, t, r))
    return marginal, posterior
end

function _affine_location(a, m, b)
    _is(a, 1) && _is(b, 0) && return m
    _is(a, 1) && m isa Integer && iszero(m) && return b
    return _call(+, _call(*, a, _call(float, m)), b)
end

# With u = a*s and r = hypot(u,t), the posterior sd is s*t/r. Divide
# the larger scale first so that a representable product never has to
# pass through s², t² or s*t. The two mean weights are normalized too.
_posterior_sd(s, t, r) = s < t || !isfinite(s / r) ? s * (t / r) : t * (s / r)
function _posterior_mean(m, y, b, s, t, a, u, r)
    iszero(a) && return float(m)
    c, d, k = t / r, u / r, s / r
    residual = float(y) - b
    offset = residual * d
    result = (m * c) * c + offset * k
    if _ordinary_factor(u) && _ordinary_factor(d) && _ordinary_factor(k) &&
       (iszero(residual) || _ordinary_factor(offset)) && isfinite(result)
        return result
    end
    # A slope too small even for a*s may still yield a representable
    # gain a*s²/r². Recompute from the original operands, including a.
    return _wide_mean(typeof(result), m, y, b, s, t, a)
end
function _ordinary_factor(x)
    v = abs(MeasureTheory._primal_val(x))
    return floatmin(typeof(v)) <= v < Inf
end
@noinline function _wide_mean(::Type{T}, m, y, b, s, t, a) where {T}
    # Promotion preserves the partials of a dual number.
    μ, obs, shift, σ, τ, slope, _ = promote(m, y, b, s, t, a, one(BigFloat))
    value = (μ * τ^2 + (obs - shift) * slope * σ^2) / ((slope * σ)^2 + τ^2)
    return convert(T, value)
end

_dist(family; parameters...) = Dist(family, KwArg[KwArg(k, v) for (k, v) in parameters])

_normal_sd(p) = _sd_of(Base.structdiff(p, NamedTuple{(:μ,)}))
_sd_of(::NamedTuple) = nothing
_sd_of(::@NamedTuple{}) = 1.0
_sd_of(p::NamedTuple{(:σ,)}) = p.σ
_sd_of(p::NamedTuple{(:λ,)}) = inv(p.λ)
_sd_of(p::NamedTuple{(:σ²,)}) = sqrt(p.σ²)
_sd_of(p::NamedTuple{(:τ,)}) = inv(sqrt(p.τ))
_sd_of(p::NamedTuple{(:logσ,)}) = exp(p.logσ)

# Recognize a*x + b after a map is composed with a Gaussian kernel. Only
# accept a slope and a shift independent of x, including nested shifts.
_affine_mean(μ, x) = μ == x ? (1, 0) : nothing
function _affine_mean(μ::SymCall, x)
    μ.op === float && length(μ.args) == 1 && return _affine_mean(only(μ.args), x)
    if μ.op === _posterior_mean && length(μ.args) == 8
        # With fixed gain the posterior mean is linear in the three locations.
        # Use the same stable kernel for the slope and the intercept, so an
        # inverse channel can serve as another Gaussian likelihood.
        m, y, b, s, t, a, u, r = μ.args
        any(v -> x in freevars(v), (s, t, a, u, r)) && return nothing
        lines = map(v -> x in freevars(v) ? _affine_mean(v, x) : (0, v), (m, y, b))
        any(isnothing, lines) && return nothing
        component(f) = _numeric(_posterior_mean, map(f, lines)..., s, t, a, u, r)
        return component(first), component(last)
    end
    if μ.op === (-) && length(μ.args) == 1
        line = _affine_mean(only(μ.args), x)
        return line === nothing ? nothing : _negative_line(line)
    end
    length(μ.args) == 2 || return nothing
    u, v = μ.args
    μ.op in (+, -, *) || return nothing
    left = x in freevars(u)
    part, offset = left ? (u, v) : (v, u)
    x in freevars(offset) && return nothing
    line = _affine_mean(part, x)
    line === nothing && return nothing
    if μ.op === (*)
        offset isa Real && !isfinite(offset) && return nothing
        coef = _call(float, offset)
        return _call(*, coef, first(line)), _is(last(line), 0) ? 0 : _call(*, coef, last(line))
    end
    μ.op === (-) && !left && (line = _negative_line(line))
    a, b = line
    op = left ? μ.op : (+)
    return a, _is(b, 0) && op === (+) ? offset : _call(op, _call(float, b), offset)
end
_negative_line((a, b)) = (_call(-, a), _is(b, 0) ? 0 : _call(-, _call(float, b)))
