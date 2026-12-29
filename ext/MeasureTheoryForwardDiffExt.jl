module MeasureTheoryForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using MeasureBase: MeasureBase, smf, densityof
using MeasureTheory: MeasureTheory, Normal

@inline MeasureTheory._is_ad_dual(::Dual) = true
@inline MeasureTheory._is_ad_dual_type(::Type{<:Dual}) = true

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
