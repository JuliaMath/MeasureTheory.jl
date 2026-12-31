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
    all(_all_zero_partials, Tuple(ForwardDiff.partials(d)))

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
    ForwardDiff.Partials(map(t -> iszero(t) ? zero(t * one(∂)) : t * ∂, ForwardDiff.partials(x).values))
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

@inline _has_dual_tag(::Dual{TAG}, ::Type{TAG}) where {TAG} = true
@inline _has_dual_tag(d::Dual{T2}, ::Type{TAG}) where {T2,TAG} =
    _has_dual_tag(ForwardDiff.value(d), TAG)
@inline _has_dual_tag(::Number, ::Type{TAG}) where {TAG} = false
@inline _has_dual_tag(t::Tuple, ::Type{TAG}) where {TAG} =
    any(v -> _has_dual_tag(v, TAG), t)
@inline _has_dual_tag(nt::NamedTuple, ::Type{TAG}) where {TAG} =
    any(v -> _has_dual_tag(v, TAG), values(nt))
@inline _has_dual_tag(a::AbstractArray, ::Type{TAG}) where {TAG} =
    any(v -> _has_dual_tag(v, TAG), a)
@generated function _has_dual_tag(x::X, ::Type{TAG}) where {X,TAG}
    fs = fieldnames(X)
    isempty(fs) && return :(false)
    checks = [:(_has_dual_tag(getfield(x, $(QuoteNode(f))), TAG)) for f in fs]
    return Expr(:||, checks...)
end

for M in (Normal{()}, Normal{(:σ²,)}, Normal{(:τ,)}, Normal{(:μ, :logσ)})
    @eval function MeasureBase.smf(μ::$M, x::Dual{TAG}) where {TAG}
        val = ForwardDiff.value(x)
        s0 = smf(μ, val)
        d0 = ForwardDiff.value(TAG, densityof(μ, val))
        dx_term = Dual{TAG}(
            zero(ForwardDiff.value(TAG, s0)),
            ForwardDiff.Partials(
                map(t -> iszero(t) ? zero(t * one(d0)) : t * d0, ForwardDiff.partials(x).values),
            ),
        )
        return s0 + dx_term
    end
end

# Incomplete Gamma & Beta Dual derivatives (variate & shape parameters, nested-tag safe)
@inline function MeasureTheory._mt_gamma_cdf_pair_impl(::Type{D}, α::Real, x::Real) where {D<:Dual}
    αv, xv = _value(D, α), _value(D, x)
    p, q = MeasureTheory._mt_gamma_cdf_pair(αv, xv)
    if !(MeasureTheory._primal_val(xv) > 0 && isfinite(MeasureTheory._primal_val(xv)))
        return (D(p), D(q))
    end
    ∂α = _isdual(D, α) ? MeasureBase._gamma_cdf_dshape(αv, xv) : zero(p)
    ∂x = exp(MeasureTheory._mt_gamma_logpdf(αv, xv))
    pd = _chain(D, p, (∂α, ∂x), (α, x))
    return (pd, D(q, -ForwardDiff.partials(pd)))
end

@inline function MeasureTheory._mt_gamma_quantile_impl(::Type{D}, α::Real, p::Real) where {D<:Dual}
    αv, pv = _value(D, α), _value(D, p)
    xv = MeasureTheory._mt_gamma_quantile(αv, pv)
    if !(0 < MeasureTheory._primal_val(pv) < 1)
        return D(xv)
    end
    ∂p = exp(-MeasureTheory._mt_gamma_logpdf(αv, xv))
    ∂α = _isdual(D, α) ? -MeasureBase._gamma_cdf_dshape(αv, xv) * ∂p : zero(xv)
    return _chain(D, xv, (∂α, ∂p), (α, p))
end

@inline function MeasureTheory._mt_gamma_cquantile_impl(::Type{D}, α::Real, q::Real) where {D<:Dual}
    αv, qv = _value(D, α), _value(D, q)
    xv = MeasureTheory._mt_gamma_cquantile(αv, qv)
    if !(0 < MeasureTheory._primal_val(qv) < 1)
        return D(xv)
    end
    ∂q = -exp(-MeasureTheory._mt_gamma_logpdf(αv, xv))
    ∂α = _isdual(D, α) ? MeasureBase._gamma_cdf_dshape(αv, xv) * ∂q : zero(xv)
    return _chain(D, xv, (∂α, ∂q), (α, q))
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
        return (D(p), D(q))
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
        return (D(x), D(y))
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

function MeasureTheory._orderstat_logF(
    μ::MeasureTheory.AbstractMeasure,
    x::Dual{TAG},
) where {TAG}
    if !_has_dual_tag(μ, TAG) &&
       MeasureBase._atom_free(MeasureBase.rootmeasure(μ)) == true
        val = ForwardDiff.value(x)
        lF = MeasureTheory._orderstat_logF(μ, val)
        ld = MeasureTheory.DensityInterface.logdensityof(μ, val)
        deriv = isfinite(lF) && isfinite(ld) ? exp(ld - lF) : zero(lF)
        return Dual{TAG}(lF, ForwardDiff.partials(x) * deriv)
    end
    return MeasureTheory._orderstat_logF_generic(μ, x)
end

function MeasureTheory._orderstat_logS(
    μ::MeasureTheory.AbstractMeasure,
    x::Dual{TAG},
) where {TAG}
    if !_has_dual_tag(μ, TAG) &&
       MeasureBase._atom_free(MeasureBase.rootmeasure(μ)) == true
        val = ForwardDiff.value(x)
        lS = MeasureTheory._orderstat_logS(μ, val)
        ld = MeasureTheory.DensityInterface.logdensityof(μ, val)
        deriv = isfinite(lS) && isfinite(ld) ? -exp(ld - lS) : zero(lS)
        return Dual{TAG}(lS, ForwardDiff.partials(x) * deriv)
    end
    return MeasureTheory._orderstat_logS_generic(μ, x)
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

function MeasureTheory._orderstat_beta_logit(a::Int, b::Int, lμ::Dual{TAG}) where {TAG}
    a == 1 && b == 1 && return lμ
    val = ForwardDiff.value(lμ)
    l = MeasureTheory._orderstat_beta_logit(a, b, val)
    deriv =
        isnan(l) ? oftype(l, NaN) :
        exp(
            MeasureTheory.LogExpFunctions.log1pexp(-l) +
            MeasureTheory.LogExpFunctions.log1pexp(l) -
            a * MeasureTheory.LogExpFunctions.log1pexp(-val) -
            b * MeasureTheory.LogExpFunctions.log1pexp(val) -
            MeasureTheory.SpecialFunctions.logbeta(a, b),
        )
    return Dual{TAG}(l, ForwardDiff.partials(lμ) * deriv)
end

function MeasureTheory._orderstat_beta_inv_logit(a::Int, b::Int, fl::Dual{TAG}) where {TAG}
    a == 1 && b == 1 && return fl
    val = ForwardDiff.value(fl)
    lμ = MeasureTheory._orderstat_beta_inv_logit(a, b, val)
    deriv =
        isnan(lμ) ? oftype(lμ, NaN) :
        exp(
            a * MeasureTheory.LogExpFunctions.log1pexp(-lμ) +
            b * MeasureTheory.LogExpFunctions.log1pexp(lμ) +
            MeasureTheory.SpecialFunctions.logbeta(a, b) -
            MeasureTheory.LogExpFunctions.log1pexp(-val) -
            MeasureTheory.LogExpFunctions.log1pexp(val),
        )
    return Dual{TAG}(lμ, ForwardDiff.partials(fl) * deriv)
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
