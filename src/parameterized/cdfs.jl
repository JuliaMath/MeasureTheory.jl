# CDFs, quantiles, transports, and draws of univariate families

"""
    cdfrule(d)

Where the CDF of a family comes from. The family gets from this rule its `smf`, `csmf`, `logsmf`, `logcsmf`, their inverses,
the interval forms `smf(d, a, x)` and `invsmf(d, a, p)`, the transports to and from standard measures, and a sampler,
unless it has its own.

| Rule | Meaning | Methods it needs |
|:---|:---|:---|
| `ImageOf(μ)` | `d` is the image of `μ` under an increasing function | [`fromsource`](@ref), `tosource` |
| `ReversedImageOf(μ)` | the same, with a decreasing function | `fromsource`, `tosource` |
| `Folded()` | `d` is symmetric about zero, and we know the probability of being within a distance of zero | [`foldedtails`](@ref), `fromfolded` |
| `FromTails()` | we know the probabilities below and above `x` | [`tails`](@ref), and [`fromtails`](@ref) or [`fromlogit`](@ref tologit) |
| `IntegerTails()` | the same, for a measure on the integers | `tails` |
| `nothing` | the family has its own methods, or none | |

All of them also need [`support_ends`](@ref), unless the support is the whole line. For transports, declare a
`MeasureBase.preferred_stdmeasure`: usually `StdExponential` for an image of it, and `StdLogistic` for the others.
"""
function cdfrule end

struct ImageOf{M<:AbstractMeasure}
    source::M
end

struct ReversedImageOf{M<:AbstractMeasure}
    source::M
end

struct Folded end

struct FromTails end

struct IntegerTails end

const AnyTails = Union{FromTails,IntegerTails}

const AnyImageOf = Union{ImageOf,ReversedImageOf}

cdfrule(::MeasureFamily) = nothing

@inline MeasureBase.smf(d::MeasureFamily, x) = _smf(cdfrule(d), d, x)
@inline MeasureBase.csmf(d::MeasureFamily, x) = _csmf(cdfrule(d), d, x)
@inline MeasureBase.logsmf(d::MeasureFamily, x) = _logsmf(cdfrule(d), d, x)
@inline MeasureBase.logcsmf(d::MeasureFamily, x) = _logcsmf(cdfrule(d), d, x)
@inline MeasureBase.invsmf(d::MeasureFamily, p) = _invsmf(cdfrule(d), d, p)
@inline MeasureBase.invcsmf(d::MeasureFamily, q) = _invcsmf(cdfrule(d), d, q)
@inline MeasureBase.invlogsmf(d::MeasureFamily, lp) = _invlogsmf(cdfrule(d), d, lp)
@inline MeasureBase.invlogcsmf(d::MeasureFamily, lq) = _invlogcsmf(cdfrule(d), d, lq)
@inline MeasureBase.smf(d::MeasureFamily, a, x) = _smf(cdfrule(d), d, a, x)
@inline MeasureBase.invsmf(d::MeasureFamily, a, p) = _invsmf(cdfrule(d), d, a, p)
@inline MeasureBase.transport_to_std(::Type{S}, d::MeasureFamily, x) where {S<:StdMeasure} =
    _to_std(S, cdfrule(d), d, x)
@inline MeasureBase.transport_from_std(::Type{S}, d::MeasureFamily, z) where {S<:StdMeasure} =
    _from_std(S, cdfrule(d), d, z)

# Without a rule, MeasureBase's defaults apply
_smf(::Nothing, d, x) = invoke(smf, Tuple{Any,Any}, d, x)
_csmf(::Nothing, d, x) = invoke(csmf, Tuple{Any,Any}, d, x)
_logsmf(::Nothing, d, x) = invoke(logsmf, Tuple{Any,Any}, d, x)
_logcsmf(::Nothing, d, x) = invoke(logcsmf, Tuple{Any,Any}, d, x)
_invsmf(::Nothing, d, p) = invoke(invsmf, Tuple{Any,Any}, d, p)
_invcsmf(::Nothing, d, q) = invoke(invcsmf, Tuple{Any,Any}, d, q)
_invlogsmf(::Nothing, d, lp) = invoke(invlogsmf, Tuple{Any,Any}, d, lp)
_invlogcsmf(::Nothing, d, lq) = invoke(invlogcsmf, Tuple{Any,Any}, d, lq)
_smf(::Union{Nothing,FromTails}, d, a, x) = invoke(smf, Tuple{Any,Any,Any}, d, a, x)
_invsmf(::Union{Nothing,FromTails}, d, a, p) = invoke(invsmf, Tuple{Any,Any,Any}, d, a, p)
_to_std(::Type{S}, ::Nothing, d, x) where {S} = invoke(transport_to_std, Tuple{Type{S},Any,Any}, S, d, x)
_from_std(::Type{S}, ::Nothing, d, z) where {S} = invoke(transport_from_std, Tuple{Type{S},Any,Any}, S, d, z)

"""
    @delegate M

Like `MeasureBase.@useproxy M`, but also for draws, transports, and masses of intervals. `M` can be a `Union`.
"""
macro delegate(M)
    M = esc(M)
    return quote
        MeasureBase.@useproxy $M
        @inline MeasureBase.smf(d::$M, a, x) = smf(proxy(d), a, x)
        @inline MeasureBase.invsmf(d::$M, a, p) = invsmf(proxy(d), a, p)
        @inline MeasureBase.transport_to_std(::Type{S}, d::$M, x) where {S<:StdMeasure} = transport_to_std(S, proxy(d), x)
        @inline MeasureBase.transport_from_std(::Type{S}, d::$M, z) where {S<:StdMeasure} =
            transport_from_std(S, proxy(d), z)
        @inline MeasureBase._symmetric_about_zero(d::$M) = MeasureBase._symmetric_about_zero(proxy(d))
        @inline MeasureBase.rand_impl(ctx::GenContext, d::$M) = rand_impl(ctx, proxy(d))
        @inline MeasureBase.batched_rand_impl(ctx::GenContext, d::$M, sz::MeasureBase.SizeLike) =
            batched_rand_impl(ctx, proxy(d), sz)
    end
end

# A constructor that changes its parameters can't call itself
@inline _from_params(::Type{P}, par::NamedTuple{N,T}) where {P<:MeasureFamily,N,T} = P{N,T}(par)

"The number type of functions of `d` and of some numbers `xs`"
@inline _numtype(d::MeasureFamily, xs...) =
    float(promote_type(map(_param_numtype, values(paramsof(d)))..., map(eltype, xs)..., Bool))
@inline _param_numtype(x) = eltype(x)

@inline _to_numtype(d, x) = convert(_numtype(d), x)

"The lowest and highest point of the support of `d`, which are limits if they aren't in the support"
@inline support_ends(::MeasureFamily) = (-Inf, Inf)

"Whether the parameters of `d` are in their domain. Draws and quantiles on the integers check it."
@inline valid_params(::MeasureFamily) = true

@inline _check_params(d) = valid_params(d) || _throw_invalid_params(d)
@noinline _throw_invalid_params(d) =
    throw(DomainError(paramsof(d), "A parameter of $(nameof(typeof(d))) is out of its domain"))

# Rounding can take a transported value or a draw to an end that isn't in the support
@inline function _into_support(d, x)
    lo, hi = map(_primal_val, support_ends(d))
    lo < _primal_val(x) < hi && return x
    T = typeof(_primal_val(x))
    return insupportof(d, x) || isnan(x) ? x : clamp(x, nextfloat(T(lo)), prevfloat(T(hi)))
end

@inline _is_tiny(p) = _primal_val(p) < floatmin(typeof(_primal_val(p)))

# Whether `exp(-z)` rounds to 1
@inline _is_flat(z) = _primal_val(z) < eps(typeof(_primal_val(z)))

###############################################################################
# Images of a simpler measure under a monotone function

"""
    fromsource(d, z)
    tosource(d, x)

The function that takes the source `μ` of a family with rule `ImageOf(μ)` or `ReversedImageOf(μ)` to `d`, and its
inverse. `z` can be any value from the lowest to the highest one of `μ`, and `x` can be any number, so `tosource`
moves an `x` outside of the support to its nearest end.
"""
function fromsource end, function tosource end

# In terms of `log(z)`, for families where `z` can underflow while `x` doesn't
@inline logtosource(d, x) = log(tosource(d, x))
@inline fromlogsource(d, lz) = fromsource(d, exp(lz))

# At the lowest and the highest level, the quantile is an end of the support
@inline function _with_ends(d, p, x, at_lo, at_hi)
    min(at_lo, at_hi) < _primal_val(p) < max(at_lo, at_hi) && return x
    lo, hi = support_ends(d)
    T = typeof(x)
    return p == at_lo ? convert(T, lo) : p == at_hi ? convert(T, hi) : x
end

# `tosource` can overflow for a machine integer
@inline _tosource(d, x) = tosource(d, float(x))

@inline _smf(r::ImageOf, d, x) = smf(r.source, _tosource(d, x))
@inline _csmf(r::ImageOf, d, x) = csmf(r.source, _tosource(d, x))
@inline _logsmf(r::ImageOf, d, x) = _source_logsmf(r.source, d, x)
@inline _logcsmf(r::ImageOf, d, x) = logcsmf(r.source, _tosource(d, x))
@inline _invsmf(r::ImageOf, d, p) = _with_ends(d, p, fromsource(d, invsmf(r.source, p)), 0, 1)
@inline _invcsmf(r::ImageOf, d, q) = _with_ends(d, q, fromsource(d, invcsmf(r.source, q)), 1, 0)
@inline _invlogsmf(r::ImageOf, d, lp) = _with_ends(d, lp, _source_invlogsmf(r.source, d, lp), -Inf, 0)
@inline _invlogcsmf(r::ImageOf, d, lq) = _with_ends(d, lq, fromsource(d, invlogcsmf(r.source, lq)), 0, -Inf)
@inline _smf(r::ImageOf, d, a, x) = smf(r.source, _tosource(d, a), _tosource(d, x))
@inline _invsmf(r::ImageOf, d, a, p) = fromsource(d, _source_invsmf(r.source, _tosource(d, a), p))

@inline _smf(r::ReversedImageOf, d, x) = csmf(r.source, _tosource(d, x))
@inline _csmf(r::ReversedImageOf, d, x) = smf(r.source, _tosource(d, x))
@inline _logsmf(r::ReversedImageOf, d, x) = logcsmf(r.source, _tosource(d, x))
@inline _logcsmf(r::ReversedImageOf, d, x) = _source_logsmf(r.source, d, x)
@inline _invsmf(r::ReversedImageOf, d, p) = _with_ends(d, p, fromsource(d, invcsmf(r.source, p)), 0, 1)
@inline _invcsmf(r::ReversedImageOf, d, q) = _with_ends(d, q, fromsource(d, invsmf(r.source, q)), 1, 0)
@inline _invlogsmf(r::ReversedImageOf, d, lp) = _with_ends(d, lp, fromsource(d, invlogcsmf(r.source, lp)), -Inf, 0)
@inline _invlogcsmf(r::ReversedImageOf, d, lq) = _with_ends(d, lq, _source_invlogsmf(r.source, d, lq), 0, -Inf)
@inline _smf(r::ReversedImageOf, d, a, x) = smf(r.source, _tosource(d, x), _tosource(d, a))
@inline _invsmf(r::ReversedImageOf, d, a, p) = fromsource(d, _source_invsmf(r.source, _tosource(d, a), -p))

# In the lower tail of the standard exponential, `log(1 - exp(-z)) ≈ log(z)`. That's also right if `z` underflows.
@inline _source_logsmf(μ, d, x) = logsmf(μ, _tosource(d, x))
@inline function _source_logsmf(μ::StdExponential, d, x)
    z = _tosource(d, x)
    return _is_tiny(z) ? logtosource(d, float(x)) : logsmf(μ, z)
end
@inline _source_invlogsmf(μ, d, lp) = fromsource(d, invlogsmf(μ, lp))
@inline function _source_invlogsmf(μ::StdExponential, d, lp)
    z = invlogsmf(μ, lp)
    return _is_tiny(z) ? fromlogsource(d, oftype(z, lp)) : fromsource(d, z)
end

# The other end of an interval. MeasureBase refines the result for a normal with a Newton step, but that takes most of the
# time, and it's only needed if `p` or `Φ(a) + p` is much smaller than `Φ(a)`, so that rounding matters.
@inline _source_invsmf(μ, a, p) = invsmf(μ, a, p)
@inline function _source_invsmf(μ::StdNormal, a_, p_)
    a, p = promote(float(a_), float(p_))
    _is_plain_zero(a) && abs(p) ≤ 1 / 2 && return sqrt2 * erfinv(2 * p)
    # Reflected into the lower half
    q = a > zero(a) ? -p : p
    F = Φ(-abs(a))
    s, c = F + q, (one(F) - F) - q
    8 * abs(q) ≥ F && 8 * s ≥ F && c > zero(c) || return invsmf(μ, a, p)
    x = s < c ? Φinv(s) : -Φinv(c)
    return a > zero(a) ? -x : x
end

# Not true for a dual number, whose derivative would get lost
@inline _is_plain_zero(a) = !_is_ad_dual_type(typeof(a)) && iszero(a)

# Transports increase, except that those between a reversed image and the standard exponential decrease
@inline _to_std(::Type{S}, r::ImageOf, d, x) where {S} = transport_to_std(S, r.source, _masked_tosource(d, x))
@inline _to_std(::Type{S}, r::ReversedImageOf, d, x) where {S} = -transport_to_std(S, r.source, _masked_tosource(d, x))
@inline _to_std(::Type{StdExponential}, r::ReversedImageOf, d, x) =
    transport_to_std(StdExponential, r.source, _masked_tosource(d, x))
@inline _to_std(::Type{StdUniform}, r::ReversedImageOf, d, x) = csmf(r.source, _masked_tosource(d, x))

@inline function _masked_tosource(d, x)
    z = _tosource(d, x)
    huge = floatmax(typeof(_primal_val(z)))
    return _nan_outside(d, x, clamp(z, -huge, huge))
end

@inline _from_std(::Type{S}, r::ImageOf, d, z) where {S} = _masked_fromsource(r, d, transport_from_std(S, r.source, z))
@inline _from_std(::Type{S}, r::ReversedImageOf, d, z) where {S} =
    _masked_fromsource(r, d, transport_from_std(S, r.source, -z))
@inline _from_std(::Type{StdExponential}, r::ReversedImageOf, d, z) =
    _masked_fromsource(r, d, transport_from_std(StdExponential, r.source, z))
@inline _from_std(::Type{StdUniform}, r::ReversedImageOf, d, u) = _masked_fromsource(r, d, invcsmf(r.source, u))

@inline function _masked_fromsource(r, d, y)
    valid = !isnan(y)
    x = _into_support(d, float(fromsource(d, ifelse(valid, y, one(y)))))
    return ifelse(valid, x, oftype(x, NaN))
end

###############################################################################
# Measures that are symmetric about zero

"""
    foldedtails(d, a)
    foldedlogtail(d, a, Q)
    fromfolded(d, P, Q)

For a family with rule `Folded()`, the probabilities `P` of `|x| ≤ a` and `Q` of `|x| > a`, for a finite `a ≥ 0`. Both of
them should have a small relative error. `foldedlogtail` is `log(Q)`, also if `Q` underflows. `fromfolded` finds `a`.
"""
function foldedtails end, function fromfolded end

@inline foldedlogtail(d, a, Q) = log(Q)

@inline _smf(::Folded, d, x) = _upto(d, float(x))
@inline _csmf(::Folded, d, x) = _upto(d, -float(x))
@inline _logsmf(::Folded, d, x) = _logupto(d, float(x))
@inline _logcsmf(::Folded, d, x) = _logupto(d, -float(x))

@inline function _upto(d, x)
    T = _numtype(d, x)
    isfinite(x) || return x < zero(x) ? zero(T) : x > zero(x) ? one(T) : T(NaN)
    P, Q = foldedtails(d, x < zero(x) ? -x : x)
    return convert(T, x < zero(x) ? Q / 2 : (one(T) + P) / 2)
end

@inline function _logupto(d, x)
    T = _numtype(d, x)
    isfinite(x) || return x < zero(x) ? T(-Inf) : x > zero(x) ? zero(T) : T(NaN)
    a = x < zero(x) ? -x : x
    P, Q = foldedtails(d, a)
    return convert(T, x < zero(x) ? foldedlogtail(d, a, Q) - logtwo : log1p(-Q / 2))
end

@inline _invsmf(::Folded, d, p) = _from_lower(d, p)
@inline _invcsmf(::Folded, d, q) = -_from_lower(d, q)
@inline _invlogsmf(::Folded, d, lp) = _from_loglower(d, lp)
@inline _invlogcsmf(::Folded, d, lq) = -_from_loglower(d, lq)

@inline function _from_lower(d, p_)
    p = float(p_)
    T = _numtype(d, p)
    return zero(p) ≤ p ≤ one(p) ? convert(T, _from_both(d, p, one(p) - p)) : T(NaN)
end

# The point with probability `p` below and `q` above it
@inline function _from_both(d, p, q)
    p < q && return iszero(p) ? oftype(p, -Inf) : -fromfolded(d, q - p, 2p)
    return iszero(q) ? oftype(q, Inf) : fromfolded(d, p - q, 2q)
end

# Masses of intervals are accurate close to zero too, where the probability below a point is close to 1/2
@inline function _smf(::Folded, d, a, x)
    a, x = float(a), float(x)
    (isfinite(a) & isfinite(x)) || return smf(d, x) - smf(d, a)
    _is_plain_zero(a) && return copysign(first(foldedtails(d, abs(x))), x) / 2
    (Pa, Qa), (Px, Qx) = foldedtails(d, abs(a)), foldedtails(d, abs(x))
    (a < zero(a)) == (x < zero(x)) || return copysign(Px, x) / 2 - copysign(Pa, a) / 2
    outward = Pa < Qa ? Px - Pa : Qa - Qx
    return (x < zero(x) ? -outward : outward) / 2
end

@inline function _invsmf(::Folded, d, a, p)
    a, p = float(a), float(p)
    isfinite(a) || return a < zero(a) ? invsmf(d, p) : invcsmf(d, -p)
    P, Q = _is_plain_zero(a) ? (zero(a), one(a)) : foldedtails(d, abs(a))
    outward = a < zero(a) ? -2p : 2p
    # Below zero, the point is on the other side
    P, Q = P + outward, Q - outward
    crossed = P < zero(P)
    crossed && ((P, Q) = (-P, one(P) + P))
    x = _from_folded_or_end(d, P, Q)
    return (a < zero(a)) == crossed ? x : -x
end

@inline function _from_folded_or_end(d, P_, Q_)
    P, Q = promote(P_, Q_)
    Q > zero(Q) && return fromfolded(d, P, Q)
    return oftype(P, iszero(Q) ? Inf : NaN)
end

@inline function _from_loglower(d, lp_)
    lp = float(lp_)
    T = _numtype(d, lp)
    lp ≤ zero(lp) || return T(NaN)
    lp == -Inf && return T(-Inf)
    p, q = exp(lp), -expm1(lp)
    _is_tiny(p) && return convert(T, fromlogit(d, lp - log1mexp(lp)))
    return convert(T, _from_both(d, p, q))
end

# The log-odds of the probability below `x` are accurate for a small `x`, and don't overflow for a large one
@inline _tologit(::Folded, d, x) = x < zero(x) ? -_foldedlogit(d, -x) : _foldedlogit(d, x)
@inline function _foldedlogit(d, a)
    P, Q = foldedtails(d, a)
    return P < Q ? log1p(2 * P / Q) : log1p(P) - foldedlogtail(d, a, Q)
end

@inline function _fromlogit(::Folded, d, l)
    a = l < zero(l) ? -l : l
    Q = 2 * logistic(-a)
    x = _is_tiny(Q) ? _far_folded(d, a) : fromfolded(d, tanh(a / 2), Q)
    return l < zero(l) ? -x : x
end

@inline function _far_folded(d, a)
    tiny = floatmin(typeof(_primal_val(a)))
    x = fromfolded(d, one(tiny), tiny)
    # If this one overflows, then so do all that are farther out
    return isinf(x) ? x : solve_logit(d, a, x)
end

###############################################################################
# Probabilities on both sides of a point

"""
    tails(d, x)
    logtails(d, x)

For a family with rule `FromTails()`, the probabilities `(F, S)` below and above an `x` inside of the support, or their
logs. The smaller one should have a small relative error.
"""
function tails end

@inline logtails(d, x) = _logs_of_tails(tails(d, x)...)
@inline _logs_of_tails(F, S) = F ≤ S ? (log(F), log1p(-F)) : (log1p(-S), log(S))

"""
    fromtails(d, p, q)

The point with probability `p` below and `q = 1 - p` above it.
"""
function fromtails end

@inline _smf(r::AnyTails, d, x) = _between_ends(z -> first(tails(d, z)), r, d, x, 0, 1)
@inline _csmf(r::AnyTails, d, x) = _between_ends(z -> last(tails(d, z)), r, d, x, 1, 0)
@inline _logsmf(r::AnyTails, d, x) = _between_ends(z -> _loglower(d, z), r, d, x, -Inf, 0)
@inline _logcsmf(r::AnyTails, d, x) = _between_ends(z -> _logupper(d, z), r, d, x, 0, -Inf)
@inline _loglower(d, x) = first(logtails(d, x))
@inline _logupper(d, x) = last(logtails(d, x))

@inline function _between_ends(f::F, r, d, x, below, above) where {F}
    T = _numtype(d, x)
    lo, hi = support_ends(d)
    isnan(x) && return T(NaN)
    _is_below(r, x, lo) && return T(below)
    _primal_val(x) ≥ hi && return T(above)
    return convert(T, f(_tails_point(r, x)))
end

@inline _is_below(::FromTails, x, lo) = x ≤ lo
@inline _is_below(::IntegerTails, x, lo) = _primal_val(x) < lo
@inline _tails_point(::FromTails, x) = float(x)
@inline _tails_point(::IntegerTails, x) = _lattice_point(x)

@inline _invsmf(::FromTails, d, p) = _between_levels(p -> fromtails(d, p, one(p) - p), d, p, 0, 1)
@inline _invcsmf(::FromTails, d, q) = _between_levels(q -> fromtails(d, one(q) - q, q), d, q, 1, 0)
@inline _invlogsmf(::FromTails, d, lp) = _between_levels(lp -> _fromlogtail(d, lp, false), d, lp, -Inf, 0)
@inline _invlogcsmf(::FromTails, d, lq) = _between_levels(lq -> _fromlogtail(d, lq, true), d, lq, 0, -Inf)

# At the lowest and the highest level, the quantile is an end of the support
@inline function _between_levels(f::F, d, p, at_lo, at_hi) where {F}
    T = _numtype(d, p)
    lo, hi = support_ends(d)
    p == at_lo && return convert(T, lo)
    p == at_hi && return convert(T, hi)
    min(at_lo, at_hi) < p < max(at_lo, at_hi) || return T(NaN)
    return convert(T, f(float(p)))
end

@inline function _fromlogtail(d, l, is_upper)
    p, q = exp(l), -expm1(l)
    if _is_tiny(min(p, q))
        logit = l - log1mexp(l)
        return fromlogit(d, is_upper ? -logit : logit)
    end
    return is_upper ? fromtails(d, q, p) : fromtails(d, p, q)
end

@inline function _tologit(::FromTails, d, x)
    lF, lS = logtails(d, x)
    return lF - lS
end

@inline function _fromlogit(::FromTails, d, l)
    p, q = logistic(l), logistic(-l)
    _is_tiny(min(p, q)) || return fromtails(d, p, q)
    tiny = floatmin(typeof(_primal_val(p)))
    x = p < q ? fromtails(d, tiny, one(tiny)) : fromtails(d, one(tiny), tiny)
    lo, hi = support_ends(d)
    # If this one rounds to an end, then so do all that are farther out
    return lo < x < hi ? solve_logit(d, l, x) : x
end

###############################################################################
# Families whose transports go through the log-odds

"""
    tologit(d, x)
    fromlogit(d, l)

The log-odds of the probability below `x`, and the inverse. They can tell apart probabilities that round to 0 or 1.
"""
@inline tologit(d, x) = _tologit(cdfrule(d), d, x)
@inline fromlogit(d, l) = _fromlogit(cdfrule(d), d, l)

const ViaLogit = Union{Folded,FromTails}

@inline function _to_std(::Type{S}, ::ViaLogit, d, x) where {S}
    T = _numtype(d, x)
    insupportof(d, x) || return T(NaN)
    huge = floatmax(typeof(_primal_val(zero(T))))
    return stdconvert(S, StdLogistic, convert(T, clamp(tologit(d, float(x)), -huge, huge)))
end
@inline _to_std(::Type{StdUniform}, ::ViaLogit, d, x) = insupportof(d, x) ? smf(d, x) : _numtype(d, x)(NaN)

@inline function _from_std(::Type{S}, ::ViaLogit, d, z) where {S}
    l = stdconvert(StdLogistic, S, z)
    T = _numtype(d, l)
    isnan(l) && return T(NaN)
    huge = floatmax(typeof(_primal_val(l)))
    return _into_support(d, convert(T, fromlogit(d, clamp(l, -huge, huge))))
end
@inline _from_std(::Type{StdUniform}, ::ViaLogit, d, u) = _into_support(d, invsmf(d, u))

"""
    solve_logit(d, l, x[, link])

The `x` with `tologit(d, x) == l`, by Newton's method from a guess. If a step doesn't help, it bisects. If the support
starts at zero, the unknown is `log(x)`, because `x` can be close to zero or very large. With `link = asinh`, it solves
`asinh(tologit(d, x)) == asinh(l)`, which takes fewer steps if the log-odds grow like a power of `x`.
"""
function solve_logit(d::P, l, guess, link::F = identity) where {P<:MeasureFamily,F}
    d64 = constructorof(P)(map(p -> Float64(_primal_val(p)), paramsof(d)))
    l64 = Float64(_primal_val(l))
    lo, hi = map(Float64, support_ends(d64))
    cdfrule(d) isa Folded && (lo = 0.0)
    point = iszero(lo) ? exp : identity
    y, lo, hi = map(iszero(lo) ? log : identity, (Float64(_primal_val(guess)), lo, hi))
    y = clamp(y, nextfloat(lo), prevfloat(hi))
    reach = 2 * max(1.0, abs(y))
    linked_l = link(l64)
    last_error = Inf
    for _ in 1:200
        g, slope = _logit_and_slope(d64, y, point)
        abs(g - l64) ≤ 4eps(max(1.0, abs(l64))) && break
        g < l64 ? (lo = y) : (hi = y)
        error = link(g) - linked_l
        next = y - error / (slope * _derivative(link, g))
        # The slope can be wrong far out in a tail, because of rounding
        stalled = abs(error) > max(last_error / 2, 1e-6 * abs(linked_l))
        newton = !stalled && lo < next < hi && abs(next - y) ≤ reach
        if !newton
            next = isfinite(hi - lo) ? (lo + hi) / 2 : clamp(g < l64 ? y + reach : y - reach, lo, hi)
            reach *= 2
        end
        last_error = abs(error)
        moved = abs(next - y)
        y = next
        # After a step of Newton's method, the error is about the square of that step, relative to the distance from an end
        width = min(max(1.0, abs(y)), hi - y, y - lo)
        moved ≤ max(newton ? 1e-9 * width : 0.0, 2eps(y)) && break
    end
    T = _numtype(d, l)
    _is_ad_dual_type(T) || return convert(T, point(y))
    # Newton steps with dual numbers find the derivatives
    yT = T(y)
    for _ in 1:2
        g, slope = _logit_and_slope(d, yT, point)
        yT -= (g - l) / slope
    end
    return point(yT)
end

@inline _derivative(::typeof(identity), g) = one(g)
@inline _derivative(::typeof(asinh), g) = inv(hypot(one(g), g))

# The log-odds at `point(y)`, and their derivative in `y`
@inline function _logit_and_slope(d, y, point)
    x = point(y)
    lF, lS = _logs_of_both(cdfrule(d), d, x)
    return lF - lS, exp(logdensityof(d, x) - lF - lS + (point === exp ? y : zero(y)))
end
@inline _logs_of_both(::FromTails, d, x) = logtails(d, x)
@inline _logs_of_both(::Folded, d, x) = (_logupto(d, x), _logupto(d, -x))

###############################################################################
# Draws
#
# A family has its own sampler if there's a method `rand_impl(ctx::GenContext, d)`, which gives a draw with number type
# `get_precision(ctx)`. Otherwise, draws come from the quantile function, or from the source of an image.

@inline MeasureBase.rand_impl(ctx::GenContext, d::MeasureFamily) = _rand(drawrule(d), ctx, d)

# `rand(rng, T, d)` with a `T` that isn't a floating-point type
@inline MeasureBase.rand_impl(source::MeasureBase._TypedDraw, d::MeasureFamily) =
    rand_impl(GenContext{Float64}(source.rng), d)

# A family can use another rule for its draws
@inline drawrule(d) = cdfrule(d)

"""
    sampler(d, n)

Something that gives `n` draws from `d` faster than `d` does, because it has computed what's the same for all of them.
It needs a method of `MeasureBase.rand_impl(ctx::GenContext, s)`. Without a method of `sampler`, it's `d` itself.
"""
@inline sampler(d, n) = d

@inline function _rand(r::AnyImageOf, ctx, d)
    _check_params(d)
    return _draw_from_source(d, rand_impl(ctx, r.source))
end
# A probability needs the precision of Float64, because its distance from 1 matters too
@inline function _rand(::ViaLogit, ctx, d)
    _check_params(d)
    T = get_precision(ctx)
    return _into_support(d, _convert_realtype(T, invsmf(d, rand(get_rng(ctx), promote_type(T, Float64)))))
end
@inline _rand(::IntegerTails, ctx, d) = _to_int(invsmf(d, rand(get_rng(ctx))))
@inline _rand(::Nothing, ctx, d) = MeasureBase._rand_default(ctx, d, ())

@inline _draw_from_source(d, z::T) where {T} = _into_support(d, _convert_realtype(T, fromsource(d, z)))

# MeasureBase sends many draws from a standard measure through the quantile function. That's needed on devices, and it
# gives static arrays for static sizes. Otherwise, a family's own sampler is faster, or many draws from the source.
@inline MeasureBase.batched_rand_impl(ctx::GenContext, d::MeasureFamily, sz::MeasureBase.SizeLike) =
    _batched_rand(drawrule(d), ctx, d, sz)
@inline _batched_rand(::Any, ctx, d, ::Tuple{}) = rand_impl(ctx, d)
@inline function _batched_rand(::Any, ctx, d, sz)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    return MeasureBase._batched_rand_pointwise(ctx, sampler(d, prod(sz)), sz)
end
@inline _batched_rand(::Any, ctx, d, sz::MeasureBase.StaticSizeLike) = MeasureBase._rand_default(ctx, d, sz)

@inline _batched_rand(r::AnyImageOf, ctx, d, sz) = _draws_from_source(r, ctx, d, sz)
@inline _batched_rand(r::AnyImageOf, ctx, d, sz::MeasureBase.StaticSizeLike) = _draws_from_source(r, ctx, d, sz)
@inline _batched_rand(::AnyImageOf, ctx, d, ::Tuple{}) = rand_impl(ctx, d)
@inline function _draws_from_source(r, ctx, d, sz)
    _check_params(d)
    return _draw_from_source.(Ref(d), batched_rand_impl(ctx, r.source, sz))
end
