module MeasureTheoryForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using MeasureBase: MeasureBase, smf, densityof
using MeasureTheory: MeasureTheory, Normal, SymbolicCodegen

const _Dual = ForwardDiff.Dual

@inline MeasureTheory._is_ad_dual(::Dual) = true
@inline MeasureTheory._is_ad_dual_type(::Type{<:Dual}) = true
# First-order `IEEEFloat` `ForwardDiff.Dual` support for 1-`log` `SumLogMonoid`
@inline SymbolicCodegen._is_first_order_ieee_dual(::Dual{TAG,V,N}) where {TAG,V<:Base.IEEEFloat,N} = true
@inline SymbolicCodegen._dual_primal(x::Dual) = ForwardDiff.value(x)
@inline SymbolicCodegen._dual_partials(x::Dual) = ForwardDiff.partials(x)
@inline SymbolicCodegen._dual_reconstruct(::Type{Dual{TAG,V,N}}, primal, partials) where {TAG,V,N} =
    Dual{TAG}(V(primal), partials)

@inline MeasureTheory._primal_iszero(d::Dual) = MeasureTheory._primal_iszero(ForwardDiff.value(d))
@inline MeasureTheory._primal_val(d::Dual) = MeasureTheory._primal_val(ForwardDiff.value(d))

@inline _all_zero_partials(::Real) = true
@inline _all_zero_partials(d::Dual) =
    _all_zero_partials(ForwardDiff.value(d)) &&
    all(_zero_with_partials, Tuple(ForwardDiff.partials(d)))
@inline _zero_with_partials(x) = MeasureTheory._primal_iszero(x) && _all_zero_partials(x)

# Outer-most dual tag selection (preserves inner nested tags cleanly without creating Dual{TAG, Dual{TAG, ...}})
@inline MeasureTheory._mt_dualtag(::Dual{T}, rest::Real...) where {T} =
    _outer_dual(Dual{T}, MeasureTheory._mt_dualtag(rest...))
@inline _outer_dual(::Type{D}, ::Type{Nothing}) where {D<:Dual} = D
@inline _outer_dual(::Type{Dual{S}}, ::Type{Dual{T}}) where {S,T} =
    S === T || !ForwardDiff.:≺(S, T) ? Dual{S} : Dual{T}

@inline _value(::Type{Dual{T}}, x) where {T} = ForwardDiff.value(T, x)
@inline _isdual(::Type{D}, xs...) where {D<:Dual} = any(x -> x isa D, xs)

@inline _add_partials(a, b) = a + b
@inline _add_partials(a, ::Nothing) = a
@inline _add_partials(::Nothing, b) = b
@inline _add_partials(::Nothing, ::Nothing) = nothing

@inline function _scaled_partials(::Type{Dual{T}}, ∂, x::Dual{T}) where {T}
    ForwardDiff.Partials(map(t -> _zero_with_partials(t) ? zero(t * one(∂)) : t * ∂, ForwardDiff.partials(x).values))
end
@inline _scaled_partials(::Type{<:Dual}, ∂, ::Real) = nothing

@inline function _chain(::Type{Dual{T}}, value, ∂s::Tuple, xs::Tuple) where {T}
    parts = reduce(_add_partials, map((∂, x) -> _scaled_partials(Dual{T}, ∂, x), ∂s, xs))
    parts === nothing && return Dual{T}(value)
    return Dual{T}(value, parts)
end

@inline function MeasureTheory._same_param(a::Dual{Tx}, b::Dual{Ty}) where {Tx,Ty}
    if Tx !== Ty
        return _all_zero_partials(a) &&
               _all_zero_partials(b) &&
               MeasureTheory._same_param(ForwardDiff.value(a), ForwardDiff.value(b))
    end
    MeasureTheory._same_param(ForwardDiff.value(a), ForwardDiff.value(b)) || return false
    pa, pb = Tuple(ForwardDiff.partials(a)), Tuple(ForwardDiff.partials(b))
    length(pa) == length(pb) || return false
    return all(map(MeasureTheory._same_param, pa, pb))
end
@inline MeasureTheory._same_param(a::Dual, b::Real) =
    _all_zero_partials(a) && MeasureTheory._same_param(ForwardDiff.value(a), b)
@inline MeasureTheory._same_param(a::Real, b::Dual) =
    _all_zero_partials(b) && MeasureTheory._same_param(a, ForwardDiff.value(b))

@inline function MeasureTheory._same_param_ulp(a::Dual{Tx}, b::Dual{Ty}, scale::Real) where {Tx,Ty}
    sc = ForwardDiff.value(scale)
    if Tx !== Ty
        return _all_zero_partials(a) &&
               _all_zero_partials(b) &&
               MeasureTheory._same_param_ulp(ForwardDiff.value(a), ForwardDiff.value(b), sc)
    end
    MeasureTheory._same_param_ulp(ForwardDiff.value(a), ForwardDiff.value(b), sc) || return false
    pa, pb = Tuple(ForwardDiff.partials(a)), Tuple(ForwardDiff.partials(b))
    length(pa) == length(pb) || return false
    return all(eachindex(pa)) do i
        ps = max(one(sc), abs(ForwardDiff.value(pa[i])), abs(ForwardDiff.value(pb[i])))
        MeasureTheory._same_param_ulp(pa[i], pb[i], ps)
    end
end
@inline MeasureTheory._same_param_ulp(a::Dual, b::Real, scale::Real) =
    _all_zero_partials(a) &&
    MeasureTheory._same_param_ulp(ForwardDiff.value(a), b, ForwardDiff.value(scale))
@inline MeasureTheory._same_param_ulp(a::Real, b::Dual, scale::Real) =
    _all_zero_partials(b) &&
    MeasureTheory._same_param_ulp(a, ForwardDiff.value(b), ForwardDiff.value(scale))

@inline function _mul_nonneg_dual(::Type{D}, x::Real, r::Real) where {D<:Dual}
    xv = _value(D, x)
    rv = _value(D, r)
    if iszero(xv) && isinf(rv)
        return _chain(D, zero(xv * one(rv)), (rv, zero(xv)), (x, r))
    end
    return x * r
end
@inline MeasureTheory._mul_nonneg_rate(x::Dual, r::Real) =
    _mul_nonneg_dual(MeasureTheory._mt_dualtag(x, r), x, r)
@inline MeasureTheory._mul_nonneg_rate(x::Real, r::Dual) =
    _mul_nonneg_dual(MeasureTheory._mt_dualtag(x, r), x, r)
@inline MeasureTheory._mul_nonneg_rate(x::Dual, r::Dual) =
    _mul_nonneg_dual(MeasureTheory._mt_dualtag(x, r), x, r)

for M in (Normal{()}, Normal{(:σ²,)}, Normal{(:τ,)}, Normal{(:μ, :logσ)})
    @eval function MeasureBase.smf(μ::$M, x::Dual{TAG}) where {TAG}
        val = ForwardDiff.value(x)
        s0 = smf(μ, val)
        d0 = ForwardDiff.value(TAG, densityof(μ, val))
        dx_term = Dual{TAG}(zero(ForwardDiff.value(TAG, s0)), _scaled_partials(Dual{TAG}, d0, x))
        return s0 + dx_term
    end
end

# D identifies the outer tag only. Keep the number of directions, including at a support endpoint.
@inline function _constant_dual(::Type{D}, y, xs...) where {D<:Dual}
    return _chain(D, y, map(Returns(zero(y)), xs), xs)
end

# Incomplete Gamma & Beta Dual derivatives (variate & shape parameters, nested-tag safe)
@inline function MeasureTheory._mt_gamma_cdf_pair_impl(::Type{D}, α::Real, x::Real) where {D<:Dual}
    αv, xv = _value(D, α), _value(D, x)
    p, q = MeasureTheory._mt_gamma_cdf_pair(αv, xv)
    if !(MeasureTheory._primal_val(xv) > 0 && isfinite(MeasureTheory._primal_val(xv)))
        return (_constant_dual(D, p, α, x), _constant_dual(D, q, α, x))
    end
    ∂α = _isdual(D, α) ? MeasureBase._gamma_cdf_dshape(αv, xv) : zero(p)
    ∂x = exp(MeasureTheory._mt_gamma_logpdf(αv, xv))
    pd = _chain(D, p, (∂α, ∂x), (α, x))
    return (pd, D(q, -ForwardDiff.partials(pd)))
end

@inline function MeasureTheory._mt_gamma_quantile_impl(::Type{D}, α::Real, p::Real, upper::Bool) where {D<:Dual}
    αv, pv = _value(D, α), _value(D, p)
    xv = MeasureTheory._mt_gamma_quantile(αv, pv, upper)
    if !(0 < MeasureTheory._primal_val(pv) < 1)
        return _constant_dual(D, xv, α, p)
    end
    ∂F = exp(-MeasureTheory._mt_gamma_logpdf(αv, xv))
    ∂α = _isdual(D, α) ? -MeasureBase._gamma_cdf_dshape(αv, xv) * ∂F : zero(xv)
    return _chain(D, xv, (∂α, upper ? -∂F : ∂F), (α, p))
end

# Integrate the expansion of t^(α-1) (1-t)^(β-1) from 0 to x. At zero
# only powers up to the derivative order can contribute.
function MeasureTheory._beta_endpoint(repair::F, α, β, x::Dual) where {F}
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    a, b = MeasureTheory._primal_val(α), MeasureTheory._primal_val(β)
    isfinite(a) && isfinite(b) && a > 0 && b > 0 || return (T(NaN), T(NaN))
    n = ForwardDiff.order(T)
    p = zero(T)
    if _all_zero_partials(x)
        return repair === MeasureTheory._repaired_logs ? (T(-Inf), p) : (p, one(p))
    elseif a ≤ n
        term = x^α * exp(-MeasureTheory.logbeta(α, β))
        p = term / α
        for k in 1:(n - 1)
            term *= x * ((k - float(β)) / k)
            p += term / (α + k)
        end
    end
    return repair === MeasureTheory._repaired_logs ? (log(p), log1p(-p)) : (p, one(p) - p)
end

@inline function MeasureTheory._mt_beta_cdf_pair_impl(
    ::Type{D},
    α::Real,
    β::Real,
    x::Real,
) where {D<:Dual}
    αv, βv, xv = _value(D, α), _value(D, β), _value(D, x)
    p, q = MeasureTheory._mt_beta_cdf_pair(αv, βv, xv)
    if !(0 < MeasureTheory._primal_val(xv) < 1)
        return (_constant_dual(D, p, α, β, x), _constant_dual(D, q, α, β, x))
    end
    ∂α, ∂β = _isdual(D, α, β) ? MeasureBase._beta_cdf_dshape(αv, βv, xv) : (zero(p), zero(p))
    ∂x = exp(MeasureTheory._mt_beta_logpdf(αv, βv, xv))
    pd = _chain(D, p, (∂α, ∂β, ∂x), (α, β, x))
    return (pd, D(q, -ForwardDiff.partials(pd)))
end

@inline function MeasureTheory._mt_beta_quantile_pair_impl(
    ::Type{D},
    α::Real,
    β::Real,
    p::Real,
) where {D<:Dual}
    αv, βv, pv = _value(D, α), _value(D, β), _value(D, p)
    x, y = MeasureTheory._mt_beta_quantile_pair(αv, βv, pv)
    if !(0 < MeasureTheory._primal_val(pv) < 1)
        return (_constant_dual(D, x, α, β, p), _constant_dual(D, y, α, β, p))
    end
    ∂p = exp(-MeasureTheory._mt_beta_logpdf(αv, βv, x, y))
    ∂α, ∂β = if _isdual(D, α, β)
        map(∂ -> -∂ * ∂p, MeasureBase._beta_cdf_dshape(αv, βv, x))
    else
        (zero(x), zero(x))
    end
    xd = _chain(D, x, (∂α, ∂β, ∂p), (α, β, p))
    return (xd, D(y, -ForwardDiff.partials(xd)))
end

function MeasureTheory._orderstat_cdf_logdiff(a::D, b::D, p::D, n::Int, r::Int) where {TAG,D<:Dual{TAG}}
    av, bv, pv = ForwardDiff.value(a), ForwardDiff.value(b), ForwardDiff.value(p)
    ℓ = MeasureTheory._orderstat_cdf_logdiff(av, bv, pv, n, r)
    MeasureTheory._primal_val(ℓ) > -Inf || return D(ℓ)
    at_hi = exp(MeasureTheory._orderstat_beta_logpdf(av + pv, bv, n, r) - ℓ)
    at_lo = exp(MeasureTheory._orderstat_beta_logpdf(av, bv + pv, n, r) - ℓ)
    ∂a, ∂p = ForwardDiff.partials(a), ForwardDiff.partials(p)
    return Dual{TAG}(ℓ, at_hi * (∂a + ∂p) - at_lo * ∂a)
end

@inline function _inv_mills_neg(z)
    t = -z
    acc = zero(float(t))
    @inbounds for k in 16:-1:1
        acc = k / (t + acc)
    end
    return t + acc
end

@inline function MeasureTheory._probit_logp(z::Dual{TAG}) where {TAG}
    val = ForwardDiff.value(z)
    lc = MeasureTheory._probit_logp(val)
    dlog = if !isfinite(val)
        val < 0 ? -float(val) : zero(float(val))
    elseif val < -25
        _inv_mills_neg(val)
    else
        exp(-(val^2 + MeasureBase.log2π) / 2 - lc)
    end
    return Dual{TAG}(lc, ForwardDiff.partials(z) * dlog)
end

@inline MeasureTheory._probit_log1mp(z::Dual) = MeasureTheory._probit_logp(-z)

@inline function MeasureTheory._besselix_order(ν::Real, z::Dual{TAG}) where {TAG}
    val = ForwardDiff.value(z)
    b0 = MeasureTheory._besselix_order(ν, val)
    bm = MeasureTheory._besselix_order(abs(ν - 1), val)
    bp = MeasureTheory._besselix_order(ν + 1, val)
    deriv = (bm + bp) / 2 - b0
    return Dual{TAG}(b0, ForwardDiff.partials(z) * deriv)
end

end # module MeasureTheoryForwardDiffExt
