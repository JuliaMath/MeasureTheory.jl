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
    if MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true
        return weightedmeasure(-logbeta(d.r, d.n - d.r + 1), bm)
    end
    return MeasureBase.rootmeasure(d.μ)
end

function MeasureBase.localmeasure(d::OrderStatistic, x)
    rm_all = MeasureBase.rootmeasure(d.μ)
    if MeasureBase._atom_free(rm_all) == true || rm_all isa MeasureBase.CountingBase
        return d
    end
    MeasureBase.insupportof(d.μ, x) || return d
    lp_atom = MeasureBase.logdensity_rel(d.μ, Dirac(x), x)
    if !(isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom)))
        return weightedmeasure(_orderstat_atomic_logmass(d, x, lp_atom), Dirac(x))
    end
    lp_cont = MeasureBase.logdensity_rel(d.μ, LebesgueBase(), x)
    extra = _orderstat_cont_extra(d.μ, x, d.r - 1, d.n - d.r)
    return weightedmeasure(lp_cont - logbeta(d.r, d.n - d.r + 1) + extra, LebesgueBase())
end

function _orderstat_logF_generic(μ::AbstractMeasure, x)
    if !_is_ad_dual(x)
        ls = MeasureBase.logsmf(μ, x)
        if !(ls isa MeasureBase.NoSMF)
            return float(ls)
        end
    end
    s = smf(μ, x)
    s isa MeasureBase.NoSMF &&
        throw(ArgumentError("OrderStatistic density evaluation requires `smf` on $(nameof(typeof(μ)))"))
    sf = float(s)
    return sf <= zero(sf) ? oftype(log(one(sf)), -Inf) : log(sf)
end
_orderstat_logF(μ::AbstractMeasure, x) = _orderstat_logF_generic(μ, x)

function _orderstat_logS_generic(μ::AbstractMeasure, x)
    if !_is_ad_dual(x)
        lc = MeasureBase.logcsmf(μ, x)
        if !(lc isa MeasureBase.NoSMF)
            return float(lc)
        end
        c = MeasureBase.csmf(μ, x)
        if !(c isa MeasureBase.NoSMF)
            cf = float(c)
            return cf <= zero(cf) ? oftype(log(one(cf)), -Inf) : log(cf)
        end
    end
    s = smf(μ, x)
    s isa MeasureBase.NoSMF &&
        throw(ArgumentError("OrderStatistic density evaluation requires `smf` on $(nameof(typeof(μ)))"))
    sf = float(s)
    rem = one(sf) - sf
    return rem <= zero(rem) ? oftype(log(one(sf)), -Inf) : log1p(-sf)
end
_orderstat_logS(μ::AbstractMeasure, x) = _orderstat_logS_generic(μ, x)

function _orderstat_cont_extra(μ::AbstractMeasure, x, a_pow::Int, b_pow::Int)
    if a_pow == 0 && b_pow == 0
        s = smf(μ, x)
        s isa MeasureBase.NoSMF && return zero(Float64)
        return zero(float(s))
    elseif b_pow == 0
        lF = _orderstat_logF(μ, x)
        return a_pow * lF
    elseif a_pow == 0
        lS = _orderstat_logS(μ, x)
        return b_pow * lS
    else
        lF = _orderstat_logF(μ, x)
        lS = _orderstat_logS(μ, x)
        return a_pow * lF + b_pow * lS
    end
end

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
    s_raw = smf(d.μ, x)
    s_raw isa MeasureBase.NoSMF &&
        throw(ArgumentError("OrderStatistic density evaluation requires `smf` on $(nameof(typeof(d.μ)))"))
    F_hi = clamp(float(s_raw), zero(T), one(T))
    c_raw = MeasureBase.csmf(d.μ, x)
    S_hi = c_raw isa MeasureBase.NoSMF ? max(zero(T), one(T) - F_hi) : clamp(float(c_raw), zero(T), one(T))
    p = exp(lp_atom)
    a = max(zero(T), F_hi - p)
    b = S_hi
    return convert(T, _orderstat_log_betadiff(promote(a, b, p)..., lp_atom, n, r))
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
_orderstat_beta_logpdf(F, G, n::Int, r::Int) = _xlogy(r - 1, F) + _xlogy(n - r, G) - logbeta(r, n - r + 1)

@inline _snap_to_atom(d::OrderStatistic, hits::F, z) where {F} = _snap_to_atom(d.μ, hits, z)

function MeasureBase.logdensity_def(d::OrderStatistic, x)
    rm_all = MeasureBase.rootmeasure(d.μ)
    if MeasureBase._atom_free(rm_all) == true
        ld_base = MeasureBase.logdensity_def(d.μ, x)
        extra = _orderstat_cont_extra(d.μ, x, d.r - 1, d.n - d.r)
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
    rm_all = MeasureBase.rootmeasure(d.μ)
    if MeasureBase._atom_free(rm_all) == true
        extra = _orderstat_cont_extra(d.μ, x, d.r - 1, d.n - d.r)
        return ld_μ - logbeta(d.r, d.n - d.r + 1) + extra
    elseif rm_all isa MeasureBase.CountingBase
        return _orderstat_atomic_logmass(d, x, ld_μ)
    end
    lp_atom = convert(R, MeasureBase.logdensity_rel(d.μ, Dirac(x), x))::R
    if !(isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom)))
        return convert(R, _orderstat_atomic_logmass(d, x, lp_atom))::R
    end
    extra = _orderstat_cont_extra(d.μ, x, d.r - 1, d.n - d.r)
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
    lg1 = _log_gamma_draw(rng, FT(d.r))
    lg2 = _log_gamma_draw(rng, FT(d.n - d.r + 1))
    ltot = LogExpFunctions.logaddexp(lg1, lg2)
    if lg1 <= lg2
        li = MeasureBase.invlogsmf(d.μ, lg1 - ltot)
        v = li isa MeasureBase.NoSMFInverse ? invsmf(d.μ, exp(lg1 - ltot)) : li
        return _orderstat_cast(OutT, v)
    else
        lci = MeasureBase.invlogcsmf(d.μ, lg2 - ltot)
        if !(lci isa MeasureBase.NoSMFInverse)
            return _orderstat_cast(OutT, lci)
        end
        ci = MeasureBase.invcsmf(d.μ, exp(lg2 - ltot))
        v = ci isa MeasureBase.NoSMFInverse ? invsmf(d.μ, exp(lg1 - ltot)) : ci
        return _orderstat_cast(OutT, v)
    end
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::OrderStatistic) where {T} =
    _orderstat_draw(rng, T, d)

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::OrderStatistic) =
    _orderstat_draw(MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx), d)

function MeasureBase.smf(d::OrderStatistic, x::Real)
    s = smf(d.μ, x)
    s isa MeasureBase.NoSMF && return s
    T = float(promote_type(typeof(s), typeof(x)))
    isnan(x) && return convert(T, NaN)
    sf = clamp(convert(T, s), zero(T), one(T))
    d.n == 1 && return sf
    if sf > T(0.5)
        c = MeasureBase.csmf(d.μ, x)
        if !(c isa MeasureBase.NoSMF)
            cf = clamp(convert(T, c), zero(T), one(T))
            return convert(T, StatsFuns.betaccdf(d.n - d.r + 1, d.r, cf))
        end
    end
    return convert(T, StatsFuns.betacdf(d.r, d.n - d.r + 1, sf))
end

function MeasureBase.csmf(d::OrderStatistic, x::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMF()
    c = MeasureBase.csmf(d.μ, x)
    if !(c isa MeasureBase.NoSMF)
        T = float(promote_type(typeof(c), typeof(x)))
        isnan(x) && return convert(T, NaN)
        cf = clamp(convert(T, c), zero(T), one(T))
        if cf > T(0.5)
            s = smf(d.μ, x)
            if !(s isa MeasureBase.NoSMF)
                sf = clamp(convert(T, s), zero(T), one(T))
                return convert(T, StatsFuns.betaccdf(d.r, d.n - d.r + 1, sf))
            end
        end
        return convert(T, StatsFuns.betacdf(d.n - d.r + 1, d.r, cf))
    end
    s = smf(d.μ, x)
    s isa MeasureBase.NoSMF && return MeasureBase.NoSMF()
    T = float(promote_type(typeof(s), typeof(x)))
    isnan(x) && return convert(T, NaN)
    sf = clamp(convert(T, s), zero(T), one(T))
    return convert(T, StatsFuns.betaccdf(d.r, d.n - d.r + 1, sf))
end

function MeasureBase.logsmf(d::OrderStatistic, x::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMF()
    s = smf(d.μ, x)
    s isa MeasureBase.NoSMF && return s
    T = float(promote_type(typeof(s), typeof(x)))
    isnan(x) && return convert(T, NaN)
    sf = clamp(convert(T, s), zero(T), one(T))
    if sf > T(0.5)
        c = MeasureBase.csmf(d.μ, x)
        if !(c isa MeasureBase.NoSMF)
            cf = clamp(convert(T, c), zero(T), one(T))
            return convert(T, StatsFuns.betalogccdf(d.n - d.r + 1, d.r, cf))
        end
    elseif sf < floatmin(T)
        ls = MeasureBase.logsmf(d.μ, x)
        if !(ls isa MeasureBase.NoSMF)
            a, b = d.r, d.n - d.r + 1
            return convert(T, T(a) * T(ls) - T(logbeta(a, b)) - log(T(a)))
        end
    end
    return convert(T, StatsFuns.betalogcdf(d.r, d.n - d.r + 1, sf))
end

function MeasureBase.logcsmf(d::OrderStatistic, x::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMF()
    c = MeasureBase.csmf(d.μ, x)
    if !(c isa MeasureBase.NoSMF)
        T = float(promote_type(typeof(c), typeof(x)))
        isnan(x) && return convert(T, NaN)
        cf = clamp(convert(T, c), zero(T), one(T))
        if cf > T(0.5)
            s = smf(d.μ, x)
            if !(s isa MeasureBase.NoSMF)
                sf = clamp(convert(T, s), zero(T), one(T))
                return convert(T, StatsFuns.betalogccdf(d.r, d.n - d.r + 1, sf))
            end
        elseif cf < floatmin(T)
            lc = MeasureBase.logcsmf(d.μ, x)
            if !(lc isa MeasureBase.NoSMF)
                a, b = d.r, d.n - d.r + 1
                return convert(T, T(b) * T(lc) - T(logbeta(a, b)) - log(T(b)))
            end
        end
        return convert(T, StatsFuns.betalogcdf(d.n - d.r + 1, d.r, cf))
    end
    s = smf(d.μ, x)
    s isa MeasureBase.NoSMF && return MeasureBase.NoSMF()
    T = float(promote_type(typeof(s), typeof(x)))
    isnan(x) && return convert(T, NaN)
    sf = clamp(convert(T, s), zero(T), one(T))
    return convert(T, StatsFuns.betalogccdf(d.r, d.n - d.r + 1, sf))
end

function MeasureBase.smf(d::OrderStatistic, x::Real, y::Real)
    d.n == 1 && return smf(d.μ, x, y)
    s_x = smf(d, x)
    s_x isa MeasureBase.NoSMF && return s_x
    s_y = smf(d, y)
    T = float(promote_type(typeof(s_x), typeof(s_y)))
    (isnan(x) || isnan(y)) && return convert(T, NaN)
    if s_x > T(0.5) && s_y > T(0.5)
        c_x = MeasureBase.csmf(d, x)
        if !(c_x isa MeasureBase.NoSMF)
            return convert(T, c_x - MeasureBase.csmf(d, y))
        end
    end
    return convert(T, s_y - s_x)
end

function _orderstat_refine_discrete(d::OrderStatistic, x0, target::Real, tol::Real = zero(float(target)))
    if MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || !(x0 isa Integer)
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

function MeasureBase.invsmf(d::OrderStatistic, p::Real)
    T = float(typeof(p))
    probe = invsmf(d.μ, T(0.5))
    probe isa MeasureBase.NoSMFInverse && return probe
    (isnan(p) || p < zero(p) || p > one(p)) && return invsmf(d.μ, T(NaN))
    iszero(p) && return invsmf(d.μ, zero(T))
    isone(p) && return invsmf(d.μ, one(T))
    pf = convert(T, p)
    d.n == 1 && return invsmf(d.μ, pf)
    x0 = if pf > T(0.5)
        q_u = T(StatsFuns.betainvccdf(d.n - d.r + 1, d.r, pf))
        ci = MeasureBase.invcsmf(d.μ, q_u)
        ci isa MeasureBase.NoSMFInverse ? invsmf(d.μ, T(StatsFuns.betainvcdf(d.r, d.n - d.r + 1, pf))) : ci
    else
        u = T(StatsFuns.betainvcdf(d.r, d.n - d.r + 1, pf))
        invsmf(d.μ, u)
    end
    return _orderstat_refine_discrete(d, x0, pf)
end

function MeasureBase.invcsmf(d::OrderStatistic, q::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMFInverse()
    T = float(typeof(q))
    probe = invsmf(d.μ, T(0.5))
    probe isa MeasureBase.NoSMFInverse && return MeasureBase.NoSMFInverse()
    (isnan(q) || q < zero(q) || q > one(q)) && return invsmf(d.μ, T(NaN))
    iszero(q) && return invsmf(d.μ, one(T))
    isone(q) && return invsmf(d.μ, zero(T))
    qf = convert(T, q)
    if qf <= T(0.5)
        q_u = T(StatsFuns.betainvcdf(d.n - d.r + 1, d.r, qf))
        ci = MeasureBase.invcsmf(d.μ, q_u)
        return ci isa MeasureBase.NoSMFInverse ?
               invsmf(d.μ, T(StatsFuns.betainvccdf(d.r, d.n - d.r + 1, qf))) : ci
    else
        u = T(StatsFuns.betainvccdf(d.r, d.n - d.r + 1, qf))
        return invsmf(d.μ, u)
    end
end

function MeasureBase.invlogsmf(d::OrderStatistic, lp::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMFInverse()
    T = float(typeof(lp))
    probe = invsmf(d.μ, T(0.5))
    probe isa MeasureBase.NoSMFInverse && return MeasureBase.NoSMFInverse()
    (isnan(lp) || lp > zero(lp)) && return invsmf(d.μ, T(NaN))
    lp == T(-Inf) && return invsmf(d.μ, zero(T))
    iszero(lp) && return invsmf(d.μ, one(T))
    lpf = convert(T, lp)
    a, b = d.r, d.n - d.r + 1
    if lpf > -T(logtwo)
        lq = LogExpFunctions.log1mexp(lpf)
        q_u = T(StatsFuns.betainvlogcdf(b, a, lq))
        if q_u < floatmin(T)
            lq_u = (lq + T(logbeta(a, b)) + log(T(b))) / T(b)
            lci = MeasureBase.invlogcsmf(d.μ, lq_u)
            !(lci isa MeasureBase.NoSMFInverse) && return lci
        end
        ci = MeasureBase.invcsmf(d.μ, q_u)
        return ci isa MeasureBase.NoSMFInverse ?
               invsmf(d.μ, T(StatsFuns.betainvlogcdf(a, b, lpf))) : ci
    else
        u = T(StatsFuns.betainvlogcdf(a, b, lpf))
        if u < floatmin(T)
            lu = (lpf + T(logbeta(a, b)) + log(T(a))) / T(a)
            li = MeasureBase.invlogsmf(d.μ, lu)
            !(li isa MeasureBase.NoSMFInverse) && return li
        end
        return invsmf(d.μ, u)
    end
end

function MeasureBase.invlogcsmf(d::OrderStatistic, lq::Real)
    MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true || return MeasureBase.NoSMFInverse()
    T = float(typeof(lq))
    probe = invsmf(d.μ, T(0.5))
    probe isa MeasureBase.NoSMFInverse && return MeasureBase.NoSMFInverse()
    (isnan(lq) || lq > zero(lq)) && return invsmf(d.μ, T(NaN))
    lq == T(-Inf) && return invsmf(d.μ, one(T))
    iszero(lq) && return invsmf(d.μ, zero(T))
    lqf = convert(T, lq)
    a, b = d.r, d.n - d.r + 1
    if lqf <= -T(logtwo)
        q_u = T(StatsFuns.betainvlogcdf(b, a, lqf))
        if q_u < floatmin(T)
            lq_u = (lqf + T(logbeta(a, b)) + log(T(b))) / T(b)
            lci = MeasureBase.invlogcsmf(d.μ, lq_u)
            !(lci isa MeasureBase.NoSMFInverse) && return lci
        end
        ci = MeasureBase.invcsmf(d.μ, q_u)
        return ci isa MeasureBase.NoSMFInverse ?
               invsmf(d.μ, T(StatsFuns.betainvlogccdf(a, b, lqf))) : ci
    else
        u = T(StatsFuns.betainvlogccdf(a, b, lqf))
        if u < floatmin(T)
            lp = LogExpFunctions.log1mexp(lqf)
            lu = (lp + T(logbeta(a, b)) + log(T(a))) / T(a)
            li = MeasureBase.invlogsmf(d.μ, lu)
            !(li isa MeasureBase.NoSMFInverse) && return li
        end
        return invsmf(d.μ, u)
    end
end

function MeasureBase.invsmf(d::OrderStatistic, a::Real, Δp::Real)
    d.n == 1 && return invsmf(d.μ, a, Δp)
    probe = invsmf(d.μ, 0.5)
    probe isa MeasureBase.NoSMFInverse && return probe
    Tnan = float(promote_type(typeof(a), typeof(Δp)))
    (isnan(a) || isnan(Δp)) && return invsmf(d.μ, Tnan(NaN))
    if MeasureBase._atom_free(MeasureBase.rootmeasure(d.μ)) == true
        fa = smf(d, a)
        iszero(Δp) && return a
        T = float(promote_type(typeof(fa), typeof(Δp)))
        if fa > T(0.5)
            ca = MeasureBase.csmf(d, a)
            q_target = clamp(convert(T, ca - Δp), zero(T), one(T))
            return MeasureBase.invcsmf(d, q_target)
        else
            p_target = clamp(convert(T, fa + Δp), zero(T), one(T))
            return invsmf(d, p_target)
        end
    end
    fa = smf(d, a)
    iszero(Δp) && return invsmf(d, fa)
    T = float(promote_type(typeof(fa), typeof(Δp)))
    target = fa + Δp
    target <= zero(target) && return invsmf(d.μ, zero(T))
    target >= one(target) && return invsmf(d.μ, one(T))
    tf = clamp(convert(T, target), zero(T), one(T))
    x0 = invsmf(d, tf)
    tol = 4 * eps(max(abs(T(fa)), abs(T(Δp)), tf))
    return _orderstat_refine_discrete(d, x0, tf, tol)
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

function _orderstat_beta_logit(a::Int, b::Int, lμ::Real)
    T = float(typeof(lμ))
    flμ = convert(T, lμ)
    a == 1 && b == 1 && return flμ
    if flμ <= zero(T)
        u = logistic(flμ)
        iszero(u) && return T(a) * flμ - T(logbeta(a, b)) - log(T(a))
        lcdf = StatsFuns.betalogcdf(a, b, u)
        lccdf = StatsFuns.betalogccdf(a, b, u)
        return convert(T, lcdf - lccdf)
    else
        q = logistic(-flμ)
        iszero(q) && return T(b) * flμ + T(logbeta(a, b)) + log(T(b))
        lcdf = StatsFuns.betalogccdf(b, a, q)
        lccdf = StatsFuns.betalogcdf(b, a, q)
        return convert(T, lcdf - lccdf)
    end
end

function _orderstat_beta_inv_logit(a::Int, b::Int, l::Real)
    T = float(typeof(l))
    fl = convert(T, l)
    a == 1 && b == 1 && return fl
    if fl <= zero(T)
        lp = -LogExpFunctions.log1pexp(-fl)
        u = T(StatsFuns.betainvlogcdf(a, b, lp))
        if u < floatmin(T)
            return (lp + T(logbeta(a, b)) + log(T(a))) / T(a)
        elseif u <= T(0.5)
            u_safe = MeasureBase._positive_prob(u)
            return log(u_safe) - log1p(-u_safe)
        else
            lq = -LogExpFunctions.log1pexp(fl)
            q_safe = MeasureBase._positive_prob(T(StatsFuns.betainvlogcdf(b, a, lq)))
            return log1p(-q_safe) - log(q_safe)
        end
    else
        lq = -LogExpFunctions.log1pexp(fl)
        q = T(StatsFuns.betainvlogcdf(b, a, lq))
        if q < floatmin(T)
            return -(lq + T(logbeta(a, b)) + log(T(b))) / T(b)
        elseif q <= T(0.5)
            q_safe = MeasureBase._positive_prob(q)
            return log1p(-q_safe) - log(q_safe)
        else
            lp = -LogExpFunctions.log1pexp(-fl)
            u_safe = MeasureBase._positive_prob(T(StatsFuns.betainvlogcdf(a, b, lp)))
            return log(u_safe) - log1p(-u_safe)
        end
    end
end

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
