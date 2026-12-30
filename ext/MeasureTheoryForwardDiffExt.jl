module MeasureTheoryForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using MeasureBase: MeasureBase, smf, densityof
using MeasureTheory: MeasureTheory, Normal

@inline MeasureTheory._is_ad_dual(::Dual) = true
@inline MeasureTheory._is_ad_dual_type(::Type{<:Dual}) = true
@inline MeasureTheory._primal_iszero(d::Dual) = MeasureTheory._primal_iszero(ForwardDiff.value(d))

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

end # module MeasureTheoryForwardDiffExt
