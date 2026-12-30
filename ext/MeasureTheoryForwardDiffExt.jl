module MeasureTheoryForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using MeasureBase: MeasureBase, smf, densityof
using MeasureTheory: MeasureTheory, Normal

@inline MeasureTheory._is_ad_dual(::Dual) = true
@inline MeasureTheory._is_ad_dual_type(::Type{<:Dual}) = true
@inline MeasureTheory._primal_iszero(d::Dual) = MeasureTheory._primal_iszero(ForwardDiff.value(d))
@inline MeasureTheory._primal_val(d::Dual) = MeasureTheory._primal_val(ForwardDiff.value(d))

@inline _all_zero_partials(::Real) = true
@inline _all_zero_partials(d::Dual) =
    _all_zero_partials(ForwardDiff.value(d)) &&
    all(_all_zero_partials, Tuple(ForwardDiff.partials(d)))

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

@inline function MeasureTheory._mul_nonneg_rate(x::Dual{TAG}, r::Real) where {TAG}
    val = ForwardDiff.value(x)
    iszero(val) && isinf(r) ? Dual{TAG}(zero(val * one(r)), ForwardDiff.partials(x) * r) : x * r
end

for M in (Normal{()}, Normal{(:σ²,)}, Normal{(:τ,)}, Normal{(:μ, :logσ)})
    @eval function MeasureBase.smf(μ::$M, x::Dual{TAG}) where {TAG}
        val = ForwardDiff.value(x)
        Δ = ForwardDiff.partials(x)
        return Dual{TAG}(smf(μ, val), Δ * densityof(μ, val))
    end
end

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
