# The CDF of an affine measure, and its inverse

@inline _apply_or_noinv(f, z::MeasureBase.NoSMFInverse) = z
@inline _apply_or_noinv(f, z) = f(z)

# The mass on the other side of a point. An `smf` is only determined up to a constant, so an infinite mass can be left out.
@inline _flip_smf(m, p::MeasureBase.NoSMF) = p
@inline _flip_smf(m, p) = _flip_mass(massof(m), float(p))
@inline _flip_mass(::MeasureBase.AbstractUnknownMass, p) = MeasureBase.NoSMF()
@inline _flip_mass(::StaticFloat64{1.0}, p) = one(p) - p
@inline function _flip_mass(mass, p)
    total = float(MeasureBase.asnonstatic(mass))
    return isinf(total) ? zero(total) - p : total - p
end

@inline _is_increasing(::AffineTransform{(:μ,)}) = true
@inline _is_increasing(f::_WithScale) = f.σ > 0
@inline _is_increasing(f::_WithInverseScale) = f.λ > 0

# The end of `{z : f(z) ≤ x}`, for a parent with atoms, without derivatives
function _affine_1d_bound(d::AffinePushfwd, x)
    f, v = _primal_val ∘ d.f, _primal_val(x)
    z = _primal_val(_affine_preimage(d, x))
    isfinite(z) && isfinite(v) || return z
    up = _is_increasing(d.f)
    if _is_counting_int_1d(parent(d))
        return (isinteger(z) && _maps_to(d.f, z, v)) || abs(z) > typemax(Int) ÷ 2 ? z :
            oftype(z, _last_count(f, z, v, up))
    end
    (f(z) ≤ v || _maps_to(d.f, z, v)) && return z
    return up ? prevfloat(z) : nextfloat(z)
end

# The integer `k` next to the end of `{k : f(k) ≤ v}`, near `z`
function _last_count(f, z, v, up)
    k, s = up ? (floor(Int, z), 1) : (ceil(Int, z), -1)
    # Neighbors have the same image if `f` rounds that much
    f(k + s) == f(k) && return k
    while f(k + s) ≤ v
        k += s
    end
    while f(k) > v
        k -= s
    end
    return k
end

# The `c` with `{z : f(z) ≤ x} = {z ≤ c}`, or `{z > c}` if `f` is decreasing
@inline function _affine_cut(d::AffinePushfwd, x)
    f, m = getfield(d, :f), parent(d)
    z = _affine_pullback(f, x)
    # An infinite endpoint stays at infinity when the map changes.
    _is_ad_dual(z) && isinf(_primal_val(x)) && return oftype(z, _primal_val(z))
    _has_atoms(m) || return z
    c = _affine_1d_bound(d, x)
    isfinite(c) || return z
    if !_is_increasing(f)
        c = _is_counting_int_1d(m) ? c - 1 : prevfloat(c)
    end
    # With the derivatives of `z`
    return c + (z - _primal_val(z))
end

# A tail of `m`. The upper one may need the lower one and the mass, if there's no method for it.
@inline _image_tail(F::Fn, m, z) where {Fn} = F(m, z)
@inline _image_tail(::typeof(csmf), m, z) = _or_else(() -> _flip_smf(m, smf(m, z)), csmf(m, z))
@inline _image_tail(::typeof(logcsmf), m, z) = _or_else(() -> MeasureBase._log_smf(_image_tail(csmf, m, z)), logcsmf(m, z))
@inline _image_tail(::typeof(invcsmf), m, q) = _or_else(() -> _invsmf(m, _flip_smf(m, q)), invcsmf(m, q))
@inline _image_tail(::typeof(invlogcsmf), m, lq) = _or_else(() -> _image_tail(invcsmf, m, exp(lq)), invlogcsmf(m, lq))
# There's no lower one if `smf` counts from somewhere else than -Inf, as it does for `Lebesgue()`
@inline _image_tail(F::Union{typeof(smf),typeof(logsmf)}, m, z) = _counts_from_the_left(m) ? F(m, z) : MeasureBase.NoSMF()
@inline _image_tail(F::Union{typeof(invsmf),typeof(invlogsmf)}, m, q) =
    _counts_from_the_left(m) ? F(m, q) : MeasureBase.NoSMFInverse()
@inline _counts_from_the_left(m) = _counts_from_the_left(m, massof(m))
@inline _counts_from_the_left(m, mass) = isfinite(MeasureBase.asnonstatic(mass)) || iszero(smf(m, -Inf))
@inline _counts_from_the_left(m, ::MeasureBase.AbstractUnknownMass) = true
@inline _invsmf(m, p) = invsmf(m, p)
@inline _invsmf(m, ::MeasureBase.NoSMF) = MeasureBase.NoSMFInverse()
@inline _or_else(f::F, x) where {F} = x
@inline _or_else(f::F, ::Union{MeasureBase.NoSMF,MeasureBase.NoSMFInverse}) where {F} = f()

# Decide which side of a jump to take only once. A second inverse map
# could otherwise snap an open endpoint back onto the atom it excludes.
@inline _cdf_proxy(f, m) = nothing
@inline function _cdf_proxy(f, m::_ScalarAffine)
    g = m.f
    return affine((μ = f(g(false)), σ = _scale(f, _scale(g, true))), parent(m))
end

# A decreasing map swaps the tails
for (F, G) in ((:smf, :csmf), (:csmf, :smf), (:logsmf, :logcsmf), (:logcsmf, :logsmf))
    @eval @inline function MeasureBase.$F(d::_ScalarAffine, x)
        proxy = _cdf_proxy(d.f, parent(d))
        proxy === nothing || return $F(proxy, x)
        c = _affine_cut(d, x)
        return _is_increasing(getfield(d, :f)) ? $F(parent(d), c) : _image_tail($G, parent(d), c)
    end
end

@inline function MeasureBase.smf(d::_ScalarAffine, a, x)
    proxy = _cdf_proxy(d.f, parent(d))
    proxy === nothing || return smf(proxy, a, x)
    p = smf(parent(d), _affine_cut(d, a), _affine_cut(d, x))
    return p isa MeasureBase.NoSMF || _is_increasing(getfield(d, :f)) ? p : -p
end

for (F, G, tail, compare) in (
    (:invsmf, :invcsmf, :csmf, :≥),
    (:invcsmf, :invsmf, :smf, :≤),
    (:invlogsmf, :invlogcsmf, :logcsmf, :≥),
    (:invlogcsmf, :invlogsmf, :logsmf, :≤),
)
    @eval @inline function MeasureBase.$F(d::_ScalarAffine, p)
        m = parent(d)
        proxy = _cdf_proxy(d.f, m)
        proxy === nothing || return $F(proxy, p)
        _is_increasing(getfield(d, :f)) && return _apply_or_noinv(getfield(d, :f), $F(m, p))
        return _decreasing_quantile(c -> _image_tail($tail, m, c), $compare, d, _image_tail($G, m, p), p)
    end
end

function MeasureBase.invsmf(d::_ScalarAffine, a::Real, p::Real)
    proxy = _cdf_proxy(d.f, parent(d))
    proxy === nothing || return invsmf(proxy, a, p)
    m, c = parent(d), _affine_cut(d, a)
    _is_increasing(getfield(d, :f)) && return _apply_or_noinv(getfield(d, :f), invsmf(m, c, p))
    return _decreasing_quantile(z -> -smf(m, c, z), ≥, d, invsmf(m, c, -p), p)
end

# `f(z)` for the quantile `z` of the parent. On the integers, that can be off by one: `z` is the smallest one that
# reaches a level, but under a decreasing `f` we need the largest one, and the tail of `f(z)` is the one above `z - 1`.
@inline function _decreasing_quantile(tail::F, compare::C, d, z, p) where {F,C}
    f = getfield(d, :f)
    z isa Real && isfinite(z) && _is_counting_int_1d(parent(d)) || return _apply_or_noinv(f, z)
    return f(-_exact_quantile(k -> tail(-k - 1), compare, -Int(_primal_val(z)), p))
end
