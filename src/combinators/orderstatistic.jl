# Marginal r-th order statistic combinator `OrderStatistic(μ, n, r)` (#69)

export OrderStatistic

# 16-point Gauss–Legendre nodes and weights on [0, 1] (exact for degree <= 31 polynomials)
const _GL16_U = (
    0.0052995325041750336,
    0.027712488463383712,
    0.06718439880608413,
    0.12229779582249849,
    0.19106187779867812,
    0.2709916111713863,
    0.35919822461037054,
    0.45249374508118127,
    0.5475062549188187,
    0.6408017753896295,
    0.7290083888286137,
    0.8089381222013219,
    0.8777022041775015,
    0.9328156011939159,
    0.9722875115366163,
    0.994700467495825,
)

const _GL16_LOGW = (
    log(0.013576229705877047),
    log(0.031126761969323946),
    log(0.04757925584124639),
    log(0.062314485627766936),
    log(0.07479799440828837),
    log(0.08457825969750127),
    log(0.09130170752246179),
    log(0.09472530522753425),
    log(0.09472530522753425),
    log(0.09130170752246179),
    log(0.08457825969750127),
    log(0.07479799440828837),
    log(0.062314485627766936),
    log(0.04757925584124639),
    log(0.031126761969323946),
    log(0.013576229705877047),
)

"""
    OrderStatistic(μ::AbstractMeasure, n::Integer, r::Integer)

Combinator representing the marginal distribution of the `r`-th order statistic
``X_{(r)}`` (`1 <= r <= n`) from `n` i.i.d. draws of a univariate probability
measure `μ` (contrast with [`Sorted`](@ref) `(μ, n)`, which is the joint measure
of all `n` sorted draws).

Supports continuous, discrete, and mixed (e.g. [`censor`](@ref)) univariate
measures `μ`, `O(1)` Beta-quantile sampling when `invsmf` is available on `μ`,
exact Galois `smf` / `invsmf`, `TransformVariables.as`, and `StdLogistic`
measure transport.
"""
struct OrderStatistic{M<:AbstractMeasure} <: AbstractMeasure
    μ::M
    n::Int
    r::Int

    function OrderStatistic(μ::M, n::Integer, r::Integer) where {M<:AbstractMeasure}
        (MeasureBase.mspace_ndims(M) == 0 || MeasureBase.mspace_elsize(μ) === ()) ||
            throw(ArgumentError("OrderStatistic requires a scalar measure, got $(nameof(M))"))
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

Base.:(==)(a::OrderStatistic, b::OrderStatistic) =
    a.μ == b.μ && a.n == b.n && a.r == b.r
Base.isequal(a::OrderStatistic, b::OrderStatistic) =
    isequal(a.μ, b.μ) && a.n == b.n && a.r == b.r
Base.hash(d::OrderStatistic, h::UInt) =
    hash(d.r, hash(d.n, hash(d.μ, hash(:OrderStatistic, h))))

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
# Everything here uses both tails (or their logs), which keeps the smaller one accurate.

@inline _orderstat_shapes(d::OrderStatistic) = (d.r, d.n - d.r + 1)

# `P(X ≤ x)` and `P(X > x)`
@inline function _tails(μ::AbstractMeasure, x)
    p = smf(μ, x)
    p isa MeasureBase.NoSMF && return p
    # `1 - p` only loses digits above 1/2
    q = _primal_val(p) > 0.5 ? MeasureBase.csmf(μ, x) : MeasureBase.NoSMF()
    return promote(float(p), q isa MeasureBase.NoSMF ? one(p) - p : float(q))
end
@inline function _tails(d::OrderStatistic, x)
    t = _tails(d.μ, x)
    (t isa MeasureBase.NoSMF || d.n == 1) && return t
    isnan(x) && return map(p -> oftype(p, NaN), t)
    return _mt_beta_tails(_orderstat_shapes(d)..., t...)
end

# Logs of both tails. The logs of very small ones come from `rare`, a tuple of functions.
@inline function _log_tails((p, q)::Tuple{Any,Any}, rare)
    return (_log_tail(p, q, first(rare)), _log_tail(q, p, last(rare)))
end
@inline function _log_tail(p, q, rare::F) where {F}
    pv = _primal_val(p)
    pv > 0.5 && return log1p(-q)
    pv < floatmin(pv) || return log(p)
    ℓ = rare()
    return ℓ isa MeasureBase.NoSMF ? log(p) : oftype(log(p), ℓ)
end

@inline function _log_tails(μ::AbstractMeasure, x)
    t = _tails(μ, x)
    t isa MeasureBase.NoSMF && return t
    return _log_tails(t, (() -> MeasureBase.logsmf(μ, x), () -> MeasureBase.logcsmf(μ, x)))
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
    return _log_tails(_mt_beta_tails(a, b, x, y), rare)
end

# Log of the CDF of `Beta(a, b)` at `exp(logx)`, for values that can be too small for a float
function _beta_rare_logcdf(a::Int, b::Int, logx)
    lx = _primal_val(logx)
    lx < log(floatmin(lx)) && return a * logx - _beta_rare_shift(a, b, lx)
    x = exp(logx)
    return _orderstat_cdf_logdiff(zero(x), -expm1(logx), x, a + b - 1, a)
end

# For small `x`, the CDF of `Beta(a, b)` is close to `exp(-shift) * x^a`
_beta_rare_shift(a::Int, b::Int, ::T) where {T} = convert(T, logbeta(a, b) + log(a))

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

# The point with tails `p` and `q`, from the smaller one
@inline function _from_tails(μ::AbstractMeasure, p, q)
    if _primal_val(q) < _primal_val(p)
        x = MeasureBase.invcsmf(μ, q)
        x isa MeasureBase.NoSMFInverse || return x
    end
    return invsmf(μ, p)
end
function _from_tails(d::OrderStatistic, p, q)
    0 <= p <= 1 || return invsmf(d.μ, oftype(float(p), NaN))
    (iszero(p) || iszero(q)) && return invsmf(d.μ, p)
    d.n == 1 && return _from_tails(d.μ, p, q)
    return _from_tails(d.μ, _mt_beta_quantiles(_orderstat_shapes(d)..., p, q)...)
end

@inline function _from_log_tails(μ::AbstractMeasure, lp, lq)
    if _primal_val(lq) < _primal_val(lp)
        x = MeasureBase.invlogcsmf(μ, lq)
    else
        x = MeasureBase.invlogsmf(μ, lp)
    end
    x isa MeasureBase.NoSMFInverse || return x
    return _from_tails(μ, exp(lp), exp(lq))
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
    x, y = _mt_beta_quantiles(a, b, exp(lp), exp(lq))
    return _log_tails((x, y), (() -> log(x), () -> log(y)))
end

###############################################################################
# Density

# The factors of the density next to the parent's, `F(x)^(r - 1) * (1 - F(x))^(n - r)`
@inline function _orderstat_cont_extra(d::OrderStatistic, x)
    t = _log_tails(d.μ, x)
    if t isa MeasureBase.NoSMF
        d.n == 1 || _throw_orderstat_needs_smf(d.μ)
        return 0.0
    end
    logF, logS = t
    # `0 * -Inf` would be `NaN`
    return (d.r == 1 ? zero(logF) : (d.r - 1) * logF) + (d.r == d.n ? zero(logS) : (d.n - d.r) * logS)
end

@noinline _throw_orderstat_needs_smf(μ) =
    throw(ArgumentError("the density of an OrderStatistic needs `smf` for $(nameof(typeof(μ)))"))

# Log of ∫_0^1 (a + u*p)^(r-1) * (b + (1-u)*p)^(n-r) du via 16-pt Gauss-Legendre in log-space
function _orderstat_gl16_logint(a, b, p, a_pow::Int, b_pow::Int)
    T = float(promote_type(typeof(a), typeof(b), typeof(p)))
    acc = oftype(zero(T), -Inf)
    @inbounds for i in 1:16
        ui = T(_GL16_U[i])
        t1 = a + ui * p
        t2 = b + (one(T) - ui) * p
        term1 = a_pow == 0 ? zero(T) : (t1 <= zero(t1) ? oftype(zero(T), -Inf) : a_pow * log(t1))
        term2 = b_pow == 0 ? zero(T) : (t2 <= zero(t2) ? oftype(zero(T), -Inf) : b_pow * log(t2))
        acc = LogExpFunctions.logaddexp(acc, T(_GL16_LOGW[i]) + term1 + term2)
    end
    return acc
end

function _orderstat_atomic_logmass(d::OrderStatistic, x, lp_atom)
    n, r = d.n, d.r
    T = float(typeof(lp_atom))
    (isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom))) && return oftype(zero(T), -Inf)
    n == 1 && return lp_atom
    t = _tails(d.μ, x)
    t isa MeasureBase.NoSMF && _throw_orderstat_needs_smf(d.μ)
    F, S = map(q -> clamp(q, zero(q), one(q)), t)
    p = exp(lp_atom)
    a = max(zero(F), F - p)
    return convert(T, _orderstat_log_betadiff(promote(a, S, p)..., lp_atom, n, r))
end

# log(I(a + p) - I(a)), with I the CDF of Beta(r, n - r + 1), b = 1 - a - p and lp = log(p)
function _orderstat_log_betadiff(a, b, p, lp, n::Int, r::Int)
    if !_orderstat_use_gl(_primal_val(a), _primal_val(b), _primal_val(p), n, r)
        ℓ = _orderstat_cdf_logdiff(a, b, p, n, r)
        _primal_val(ℓ) > -Inf && return ℓ
    end
    return lp - logbeta(r, n - r + 1) + _orderstat_gl16_logint(a, b, p, r - 1, n - r)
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

@inline _snap_to_atom(d::OrderStatistic, hits::F, z) where {F} = _snap_to_atom(d.μ, hits, z)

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

function _orderstat_draw(rng::AbstractRNG, ::Type{T}, d::OrderStatistic) where {T}
    tv0 = testvalue(T, d.μ)
    V = typeof(tv0)
    OutT = (T <: AbstractFloat && !(V <: Integer)) ? T : V
    rng isa ConstantRNG && return MeasureBase.testvalue(T, d)
    FT = T <: AbstractFloat ? T : Float64
    probe = invsmf(d.μ, FT(0.5))
    if probe isa MeasureBase.NoSMFInverse
        ctx = MeasureBase.GenContext{FT}(rng)
        draws = Vector{OutT}(undef, d.n)
        @inbounds for i in 1:d.n
            draws[i] = _orderstat_cast(OutT, MeasureBase.rand_impl(ctx, d.μ))
        end
        return partialsort!(draws, d.r)
    end
    lg1 = log(_gamma_draw(rng, FT(d.r)))
    lg2 = log(_gamma_draw(rng, FT(d.n - d.r + 1)))
    ltot = LogExpFunctions.logaddexp(lg1, lg2)
    return _orderstat_cast(OutT, _from_log_tails(d.μ, lg1 - ltot, lg2 - ltot))
end

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::OrderStatistic) =
    _orderstat_draw(MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx), d)

###############################################################################
# CDFs and quantiles

_first(t::Tuple) = first(t)
_first(t) = t
_last(t::Tuple) = last(t)
_last(t) = t

MeasureBase.smf(d::OrderStatistic, x::Real) = _first(_tails(d, x))
MeasureBase.csmf(d::OrderStatistic, x::Real) = _has_atoms(d.μ) ? MeasureBase.NoSMF() : _last(_tails(d, x))
MeasureBase.logsmf(d::OrderStatistic, x::Real) =
    _has_atoms(d.μ) ? MeasureBase.NoSMF() : _first(_log_tails(d, x))
MeasureBase.logcsmf(d::OrderStatistic, x::Real) =
    _has_atoms(d.μ) ? MeasureBase.NoSMF() : _last(_log_tails(d, x))

function MeasureBase.smf(d::OrderStatistic, x::Real, y::Real)
    d.n == 1 && return smf(d.μ, x, y)
    tx, ty = _tails(d, x), _tails(d, y)
    tx isa MeasureBase.NoSMF && return tx
    return first(tx) > 0.5 && first(ty) > 0.5 ? last(tx) - last(ty) : first(ty) - first(tx)
end

function _orderstat_refine_discrete(d::OrderStatistic, x0, target::Real, tol::Real = zero(float(target)))
    if !_has_atoms(d.μ) || !(x0 isa Integer)
        return x0
    end
    tf = float(target)
    thresh = iszero(tol) || tf <= zero(tf) ? tf : max(tf - float(tol), tf / 2, nextfloat(zero(tf)))
    k = Int(x0)
    steps = 0
    while steps < 32 && MeasureBase.insupportof(d.μ, k - 1) && smf(d, k - 1) >= thresh
        k -= 1
        steps += 1
    end
    steps = 0
    while steps < 32 && MeasureBase.insupportof(d.μ, k + 1) && smf(d, k) < thresh
        k += 1
        steps += 1
    end
    return oftype(x0, k)
end

MeasureBase.invsmf(d::OrderStatistic, p::Real) =
    _orderstat_refine_discrete(d, _from_tails(d, p, one(p) - p), p)
MeasureBase.invcsmf(d::OrderStatistic, q::Real) =
    _has_atoms(d.μ) ? MeasureBase.NoSMFInverse() : _from_tails(d, one(q) - q, q)
MeasureBase.invlogsmf(d::OrderStatistic, lp::Real) =
    _has_atoms(d.μ) ? MeasureBase.NoSMFInverse() : _from_log_tails(d, lp, _log1mexp(lp))
MeasureBase.invlogcsmf(d::OrderStatistic, lq::Real) =
    _has_atoms(d.μ) ? MeasureBase.NoSMFInverse() : _from_log_tails(d, _log1mexp(lq), lq)

# `NaN` for a positive argument, which isn't the log of a probability
_log1mexp(lp) = lp <= 0 ? LogExpFunctions.log1mexp(float(lp)) : oftype(float(lp), NaN)

function MeasureBase.invsmf(d::OrderStatistic, a::Real, Δp::Real)
    d.n == 1 && return invsmf(d.μ, a, Δp)
    t = _tails(d, a)
    t isa MeasureBase.NoSMF && return MeasureBase.NoSMFInverse()
    p, q = t
    unit(p) = clamp(p, zero(p), one(p))
    if !_has_atoms(d.μ)
        iszero(Δp) && return a
        return _from_tails(d, unit(p + Δp), unit(q - Δp))
    end
    iszero(Δp) && return invsmf(d, p)
    target = unit(p + Δp)
    x0 = invsmf(d, target)
    (iszero(target) || isone(target)) && return x0
    return _orderstat_refine_discrete(d, x0, target, 4 * eps(max(abs(p), abs(oftype(p, Δp)), target)))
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
# Transport, between the log-odds of the parent and those of the order statistic

function _orderstat_beta_logit(a::Int, b::Int, l::Real)
    a == b == 1 && return l
    lp, lq = _beta_log_tails(a, b, (logistic(l), logistic(-l)), () -> _log_odds_tails(l))
    return lp - lq
end
function _orderstat_beta_inv_logit(a::Int, b::Int, l::Real)
    a == b == 1 && return l
    lp, lq = _beta_log_quantiles(a, b, _log_odds_tails(l)...)
    return lp - lq
end
_log_odds_tails(l) = (-LogExpFunctions.log1pexp(-l), -LogExpFunctions.log1pexp(l))

function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::OrderStatistic,
    x,
)
    Sμ = MeasureBase.preferred_stdmeasure(typeof(d.μ))
    zμ = MeasureBase.transport_to_std(Sμ, d.μ, x)
    lμ = Sμ === MeasureBase.StdLogistic ? float(zμ) :
         float(MeasureBase.stdconvert(MeasureBase.StdLogistic, Sμ, zμ))
    T = typeof(lμ)
    (isnan(lμ) || !MeasureBase.insupportof(d, x)) && return T(NaN)
    return _orderstat_beta_logit(d.r, d.n - d.r + 1, lμ)
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::OrderStatistic,
    l,
)
    Sμ = MeasureBase.preferred_stdmeasure(typeof(d.μ))
    fl = float(l)
    if isnan(fl)
        return MeasureBase.transport_from_std(Sμ, d.μ, fl)
    end
    lμ = _orderstat_beta_inv_logit(d.r, d.n - d.r + 1, fl)
    zμ = Sμ === MeasureBase.StdLogistic ? lμ :
         MeasureBase.stdconvert(Sμ, MeasureBase.StdLogistic, lμ)
    return MeasureBase.transport_from_std(Sμ, d.μ, zμ)
end
