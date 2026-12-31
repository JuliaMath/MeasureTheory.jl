# Marginal r-th order statistic combinator `OrderStatistic(μ, n, r)` (#69)

export OrderStatistic

"""
    OrderStatistic(μ::AbstractMeasure, n::Integer, r::Integer)

The `r`th smallest of `n` independent draws from `μ`. So `r = 1` is the minimum, and `r = n` is the maximum. `μ` must be
a probability measure on numbers. For all the draws in increasing order, use [`Sorted`](@ref).

```jldoctest
julia> largest = OrderStatistic(Normal(), 5, 5);

julia> smf(largest, 2.0) ≈ smf(Normal(), 2.0)^5
true

julia> round(densityof(OrderStatistic(Poisson(3.0), 5, 3), 3); digits = 12)
0.402285839439
```
"""
struct OrderStatistic{M<:AbstractMeasure} <: AbstractMeasure
    μ::M
    n::Int
    r::Int

    function OrderStatistic(μ::M, n::Integer, r::Integer) where {M<:AbstractMeasure}
        _check_scalar_measure(:OrderStatistic, μ)
        (!(n isa Bool) && !(r isa Bool) && n >= 1 && 1 <= r <= n) ||
            throw(ArgumentError("OrderStatistic requires integers 1 <= r <= n, got n=$n, r=$r"))
        m = massof(μ)
        if !(m isa MeasureBase.AbstractUnknownMass)
            mv = MeasureBase.asnonstatic(m)
            if !_is_ad_dual(mv) && !isapprox(mv, one(mv); rtol = 1e-5, atol = 1e-7)
                throw(ArgumentError("OrderStatistic requires a probability measure (massof(μ) == 1), got $mv"))
            end
        end
        return new{M}(μ, Int(n), Int(r))
    end
end

MeasureBase.Adapt.adapt_structure(to, d::OrderStatistic) =
    OrderStatistic(MeasureBase.Adapt.adapt(to, d.μ), d.n, d.r)

MeasureBase.mspace_flatsize(::Type{<:OrderStatistic}) = ()
MeasureBase.mspace_elsize(::OrderStatistic) = ()
MeasureBase.massof(::OrderStatistic) = static(1.0)

function Pretty.tile(d::OrderStatistic)
    Pretty.list_layout(
        [Pretty.tile(d.μ), Pretty.tile(d.n), Pretty.tile(d.r)];
        prefix = :OrderStatistic,
    )
end

MeasureBase.insupportof(d::OrderStatistic, x) = MeasureBase.insupportof(d.μ, x)

function MeasureBase.basemeasure(d::OrderStatistic)
    bm = MeasureBase.basemeasure(d.μ)
    if !_has_atoms(d.μ)
        return weightedmeasure(-logbeta(d.r, d.n - d.r + 1), bm)
    end
    return MeasureBase.rootmeasure(d.μ)
end

function MeasureBase.localmeasure(d::OrderStatistic, x)
    rm_all = _root(d.μ)
    if MeasureBase._atom_free(rm_all) == true || rm_all isa MeasureBase.CountingBase
        return d
    end
    MeasureBase.insupportof(d.μ, x) || return d
    lp_atom = _atom_logmass(d.μ, x)
    if !(isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom)))
        return weightedmeasure(_orderstat_atomic_logmass(d, x, lp_atom), Dirac(x))
    end
    lp_cont = MeasureBase.logdensity_rel(d.μ, LebesgueBase(), x)
    extra = _orderstat_cont_extra(d, x)
    return weightedmeasure(lp_cont - logbeta(d.r, d.n - d.r + 1) + extra, LebesgueBase())
end

###############################################################################
# Tails
#
# With `a = r` and `b = n - r + 1`, the CDF of `X₍ᵣ₎` at `x` is the CDF of `Beta(a, b)` at `F(x)`.
# Everything here uses both tails (or their logs), see `tails.jl`.

@inline _orderstat_shapes(d::OrderStatistic) = (d.r, d.n - d.r + 1)
@inline _component_tails(d::OrderStatistic, x) = _tails(d, x)

@inline function _tails(d::OrderStatistic, x)
    t = _tails(d.μ, x)
    (t isa MeasureBase.NoSMF || d.n == 1) && return t
    isnan(x) && return map(p -> oftype(p, NaN), t)
    return _incbeta_tails(_orderstat_shapes(d)..., t...)
end

@inline function _log_tails(d::OrderStatistic, x)
    d.n == 1 && return _log_tails(d.μ, x)
    t = _tails(d.μ, x)
    t isa MeasureBase.NoSMF && return t
    isnan(x) && return map(p -> oftype(p, NaN), t)
    return _beta_log_tails(_orderstat_shapes(d)..., t, () -> _log_tails(d.μ, x))
end

# Logs of both tails of `Beta(a, b)` at `x`, from `(x, 1 - x)` and a function for the logs of these
@inline function _beta_log_tails(a::Int, b::Int, (x, y)::Tuple{Any,Any}, logs::F) where {F}
    rare = (() -> _beta_rare_logcdf(a, b, first(logs())), () -> _beta_rare_logcdf(b, a, last(logs())))
    return _log_tails(_incbeta_tails(a, b, x, y), rare)
end

# Log of the CDF of `Beta(a, b)` at `exp(logx)`, for values that can be too small for a float
function _beta_rare_logcdf(a::Int, b::Int, logx)
    lx = _primal_val(logx)
    lx < log(floatmin(lx)) && return _beta_rare_logpower(a, b, logx)
    x = exp(logx)
    return _orderstat_cdf_logdiff(zero(x), -expm1(logx), x, a + b - 1, a)
end

# For small `x`, the CDF of `Beta(a, b)` is close to `exp(-shift) * x^a`
_beta_rare_shift(a::Int, b::Int, ::T) where {T} = convert(T, logbeta(a, b) + log(a))
_beta_rare_logpower(a::Int, b::Int, logx) = a * logx - _beta_rare_shift(a, b, float(_primal_val(logx)))
# The log of its increase from `exp(logx)` to `exp(logx) + exp(logp)`
function _beta_rare_logmass(a::Int, b::Int, logx, logp)
    isfinite(logx) || return _beta_rare_logpower(a, b, logp)
    δ = logp - logx
    factor = δ < log(eps(_primal_val(δ))) ? log(a) + δ : LogExpFunctions.logexpm1(a * LogExpFunctions.log1pexp(δ))
    return _beta_rare_logpower(a, b, logx) + factor
end

# The inverse, by Newton's method. The log CDF is concave in `logx` and below the straight line
# that starts it off, so the steps go up and never too far. The last one has the derivatives.
function _beta_rare_loginvcdf(a::Int, b::Int, lp)
    target = float(_primal_val(lp))
    logx = (target + _beta_rare_shift(a, b, target)) / a
    step(lp, t) = (lp - _beta_rare_logcdf(a, b, t)) *
        exp(_beta_rare_logcdf(a, b, t) - t - _orderstat_beta_logpdf(exp(t), -expm1(t), a + b - 1, a))
    logx < log(floatmin(logx)) && return logx + (lp - target) / a
    for _ in 1:100
        Δ = step(target, logx)
        Δ > 4 * eps(logx) || break
        logx = min(logx + Δ, -eps(typeof(logx)))
    end
    return logx + step(lp, logx)
end

function _from_tails(d::OrderStatistic, p, q)
    0 <= p <= 1 || return invsmf(d.μ, oftype(float(p), NaN))
    (iszero(p) || iszero(q)) && return invsmf(d.μ, p)
    d.n == 1 && return _from_tails(d.μ, p, q)
    # The probability for the parent is even smaller, so it could underflow
    (_is_tiny(p) || _is_tiny(q)) && return _from_log_tails(d, log(p), log(q))
    return _from_tails(d.μ, _incbeta_fromtails(_orderstat_shapes(d)..., p, q)...)
end

function _from_log_tails(d::OrderStatistic, lp, lq)
    lp <= 0 && lq <= 0 || return invsmf(d.μ, oftype(float(lp), NaN))
    (isinf(lp) || isinf(lq)) && return invsmf(d.μ, exp(lp))
    d.n == 1 && return _from_log_tails(d.μ, lp, lq)
    return _from_log_tails(d.μ, _beta_log_quantiles(_orderstat_shapes(d)..., lp, lq)...)
end

# Logs of `x` and `1 - x`, for the point `x` where `lp` and `lq` are the logs of the tails of `Beta(a, b)`
function _beta_log_quantiles(a::Int, b::Int, lp, lq)
    # Far below this, `exp` or the quantile could underflow
    rare = log(floatmin(float(_primal_val(lp)))) / 2
    if lp < rare
        lx = _beta_rare_loginvcdf(a, b, lp)
        return (lx, LogExpFunctions.log1mexp(lx))
    elseif lq < rare
        ly = _beta_rare_loginvcdf(b, a, lq)
        return (LogExpFunctions.log1mexp(ly), ly)
    end
    x, y = _incbeta_fromtails(a, b, exp(lp), exp(lq))
    return _log_tails((x, y), (() -> log(x), () -> log(y)))
end

###############################################################################
# Density

# The factors of the density next to the parent's, `F(x)^(r - 1) * (1 - F(x))^(n - r)`
@inline function _orderstat_cont_extra(d::OrderStatistic, x)
    t = _log_tails(d.μ, x)
    if t isa MeasureBase.NoSMF
        d.n == 1 || _throw_needs_smf(d.μ)
        return 0.0
    end
    logF, logS = t
    # `0 * -Inf` would be `NaN`
    return (d.r == 1 ? zero(logF) : (d.r - 1) * logF) + (d.r == d.n ? zero(logS) : (d.n - d.r) * logS)
end

# Log of ∫₀¹ (a + u * p)^j * (b + (1 - u) * p)^k du
function _orderstat_logint(a::T, b::T, p::T, j::Int, k::Int) where {T}
    pow = Base.power_by_squaring
    total = _integral_0_1(u -> pow(a + u * p, j) * pow(b + (1 - u) * p, k), T)
    _primal_val(total) > sqrt(floatmin(_primal_val(total))) && return log(total)
    # Some of the terms may underflow, but their logs don't
    logterm(u, w) = log(T(w)) + _xlogy(j, a + T(u) * p) + _xlogy(k, b + (1 - T(u)) * p)
    return LogExpFunctions.logsumexp(map(logterm, _GL16_U, _GL16_W))
end

function _orderstat_atomic_logmass(d::OrderStatistic, x, lp_atom)
    n, r = d.n, d.r
    T = float(typeof(lp_atom))
    (isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom))) && return oftype(zero(T), -Inf)
    n == 1 && return lp_atom
    t = _tails(d.μ, x)
    t isa MeasureBase.NoSMF && _throw_needs_smf(d.μ)
    F, S = map(q -> clamp(q, zero(q), one(q)), t)
    p = exp(lp_atom)
    # Powers of smaller probabilities can underflow
    rare = sqrt(floatmin(_primal_val(p)))
    if _primal_val(F) < rare
        logF = first(_log_tails(d.μ, x))
        below = lp_atom < logF ? logF + LogExpFunctions.log1mexp(lp_atom - logF) : oftype(logF, -Inf)
        return convert(T, _beta_rare_logmass(r, n - r + 1, below, lp_atom))
    elseif _primal_val(S + p) < rare
        return convert(T, _beta_rare_logmass(n - r + 1, r, last(_log_tails(d.μ, x)), lp_atom))
    end
    a = max(zero(F), F - p)
    return convert(T, _orderstat_log_betadiff(promote(a, S, p)..., lp_atom, n, r))
end

# log(I(a + p) - I(a)), with I the CDF of Beta(r, n - r + 1), b = 1 - a - p and lp = log(p)
function _orderstat_log_betadiff(a, b, p, lp, n::Int, r::Int)
    if !_orderstat_use_gl(_primal_val(a), _primal_val(b), _primal_val(p), n, r)
        ℓ = _orderstat_cdf_logdiff(a, b, p, n, r)
        _primal_val(ℓ) > -Inf && return ℓ
    end
    return lp - logbeta(r, n - r + 1) + _orderstat_logint(a, b, p, r - 1, n - r)
end

# Quadrature is exact for polynomials up to degree 31, and accurate if the integrand varies little
function _orderstat_use_gl(a, b, p, n::Int, r::Int)
    n <= 32 && return true
    variation = (r == 1 ? zero(p) : (r - 1) * log1p(p / a)) + (n == r ? zero(p) : (n - r) * log1p(p / b))
    return variation <= 10
end

# Uses the smaller tail, to avoid cancellation. ForwardDiff's extension has a rule for its derivatives.
function _orderstat_cdf_logdiff(a, b, p, n::Int, r::Int)
    s = n - r + 1
    α, β, x = (n + 1) * (a + p / 2) <= r ? (r, s, a) : (s, r, b)
    hi, lo = StatsFuns.betalogcdf(α, β, min(one(x), x + p)), StatsFuns.betalogcdf(α, β, x)
    return lo < hi ? LogExpFunctions.logsubexp(hi, lo) : oftype(hi, -Inf)
end

# Log density of Beta(r, n - r + 1) at F = 1 - G
_orderstat_beta_logpdf(F, G, n::Int, r::Int) = _xlogy(r - 1, F) + _xlogy(n - r, G) - oftype(F, logbeta(r, n - r + 1))

function MeasureBase.logdensity_def(d::OrderStatistic, x)
    rm_all = _root(d.μ)
    if MeasureBase._atom_free(rm_all) == true
        ld_base = MeasureBase.logdensity_def(d.μ, x)
        extra = _orderstat_cont_extra(d, x)
        if !MeasureBase.insupportof(d.μ, x)
            return oftype(ld_base + zero(extra), -Inf)
        end
        return ld_base + extra
    end
    return MeasureBase.logdensityof_impl(d, x)
end

function MeasureBase.logdensityof_impl(d::OrderStatistic, x)
    ld_μ = DensityInterface.logdensityof(d.μ, x)
    R = float(typeof(ld_μ))
    if !MeasureBase.insupportof(d.μ, x)
        return oftype(zero(R), -Inf)
    end
    rm_all = _root(d.μ)
    if MeasureBase._atom_free(rm_all) == true
        extra = _orderstat_cont_extra(d, x)
        return ld_μ - logbeta(d.r, d.n - d.r + 1) + extra
    elseif rm_all isa MeasureBase.CountingBase
        return _orderstat_atomic_logmass(d, x, ld_μ)
    end
    lp_atom = convert(R, _atom_logmass(d.μ, x))::R
    if !(isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom)))
        return convert(R, _orderstat_atomic_logmass(d, x, lp_atom))::R
    end
    extra = _orderstat_cont_extra(d, x)
    return convert(R, ld_μ - logbeta(d.r, d.n - d.r + 1) + extra)::R
end

function MeasureBase.testvalue(::Type{T}, d::OrderStatistic) where {T}
    tv0 = testvalue(T, d.μ)
    V = typeof(tv0)
    OutT = (T <: AbstractFloat && !(V <: Integer)) ? T : V
    if !(invsmf(d.μ, 0.5) isa MeasureBase.NoSMFInverse)
        FT = T <: AbstractFloat ? T : Float64
        q_med = FT(d.r) / FT(d.n + 1)
        v = invsmf(d.μ, q_med)
        if MeasureBase.insupportof(d.μ, v)
            return _orderstat_cast(OutT, v)
        end
    end
    return _orderstat_cast(OutT, tv0)
end

@inline _orderstat_cast(::Type{V}, v) where {V<:Integer} = convert(V, round(V, v))
@inline _orderstat_cast(::Type{V}, v) where {V} = convert(V, v)

# `Beta(r, n - r + 1)` is the distribution of the level of an order statistic. A ratio of gamma variates gives both of its tails.
@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::OrderStatistic)
    rng, T = MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx)
    rng isa ConstantRNG && return MeasureBase.testvalue(T, d)
    S = float(promote_type(T, Float64))
    j, k = _orderstat_shapes(d)
    a, b = _gamma_draw(rng, S(j)), _gamma_draw(rng, S(k))
    x = _from_tails(d.μ, a / (a + b), b / (a + b))
    x isa MeasureBase.NoSMFInverse && return partialsort!([MeasureBase.rand_impl(ctx, d.μ) for _ in 1:d.n], d.r)
    return _convert_realtype(T, x)
end
@inline MeasureBase.batched_rand_impl(ctx::MeasureBase.GenContext, d::OrderStatistic, sz::MeasureBase.SizeLike) =
    MeasureBase._batched_rand_pointwise(ctx, d, sz)
@inline MeasureBase.batched_rand_impl(ctx::MeasureBase.GenContext, d::OrderStatistic, ::Tuple{}) = MeasureBase.rand_impl(ctx, d)

###############################################################################
# CDFs and quantiles

_first(t::Tuple) = first(t)
_first(t) = t
_last(t::Tuple) = last(t)
_last(t) = t

MeasureBase.smf(d::OrderStatistic, x::Real) = _first(_tails(d, x))
MeasureBase.csmf(d::OrderStatistic, x::Real) = _last(_tails(d, x))
MeasureBase.logsmf(d::OrderStatistic, x::Real) = _first(_log_tails(d, x))
MeasureBase.logcsmf(d::OrderStatistic, x::Real) = _last(_log_tails(d, x))

function MeasureBase.smf(d::OrderStatistic, x::Real, y::Real)
    d.n == 1 && return smf(d.μ, x, y)
    tx, ty = _tails(d, x), _tails(d, y)
    tx isa MeasureBase.NoSMF && return tx
    return first(tx) > 0.5 && first(ty) > 0.5 ? last(tx) - last(ty) : first(ty) - first(tx)
end

MeasureBase.invsmf(d::OrderStatistic, p::Real) = _exact_quantile(x -> smf(d, x), ≥, _from_tails(d, p, one(p) - p), p)
MeasureBase.invcsmf(d::OrderStatistic, q::Real) = _exact_quantile(x -> csmf(d, x), ≤, _from_tails(d, one(q) - q, q), q)
MeasureBase.invlogsmf(d::OrderStatistic, lp::Real) =
    _exact_quantile(x -> logsmf(d, x), ≥, _from_log_tails(d, lp, _log1mexp(lp)), lp)
MeasureBase.invlogcsmf(d::OrderStatistic, lq::Real) =
    _exact_quantile(x -> logcsmf(d, x), ≤, _from_log_tails(d, _log1mexp(lq), lq), lq)

# `NaN` for a positive argument, which isn't the log of a probability
_log1mexp(lp) = lp <= 0 ? LogExpFunctions.log1mexp(float(lp)) : oftype(float(lp), NaN)

function MeasureBase.invsmf(d::OrderStatistic, a::Real, Δp::Real)
    d.n == 1 && return invsmf(d.μ, a, Δp)
    t = _tails(d, a)
    t isa MeasureBase.NoSMF && return MeasureBase.NoSMFInverse()
    p, q = t
    unit(p) = clamp(p, zero(p), one(p))
    slack = 1 + 4 * eps(float(_primal_val(p)))
    -p * slack ≤ Δp ≤ q * slack || return oftype(float(a), NaN)
    iszero(Δp) && !_has_atoms(d.μ) && return a
    return _exact_quantile(x -> smf(d, a, x), ≥, _from_tails(d, unit(p + Δp), unit(q - Δp)), Δp)
end

@inline MeasureBase.getdof(d::OrderStatistic) = MeasureBase.getdof(d.μ)
@inline MeasureBase.fast_dof(d::OrderStatistic) = MeasureBase.fast_dof(d.μ)

@inline function MeasureBase.preferred_stdmeasure(::Type{OrderStatistic{M}}) where {M}
    if MeasureBase.mspace_ndims(M) === 0 &&
       MeasureBase.preferred_stdmeasure(M) <: MeasureBase.StdMeasure
        return MeasureBase.StdLogistic
    end
    return MeasureBase.NoStdTransport{OrderStatistic{M}}
end

###############################################################################
# Transport: the log-odds of the level. The transport of the parent isn't used, because it can decrease.

function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::OrderStatistic, x)
    t = _log_tails(d, x)
    t isa MeasureBase.NoSMF && _throw_needs_smf(d.μ)
    l = first(t) - last(t)
    return insupportof(d, x) == true ? l : oftype(l, NaN)
end
MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::OrderStatistic, l) = _from_log_tails(d, _log_odds_tails(float(l))...)
_log_odds_tails(l) = (-LogExpFunctions.log1pexp(-l), -LogExpFunctions.log1pexp(l))
