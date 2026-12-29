module MeasureTheoryForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using MeasureBase: MeasureBase, smf, densityof
using MeasureTheory: MeasureTheory, Normal, SymbolicCodegen

@inline MeasureTheory._is_ad_dual(::Dual) = true
@inline MeasureTheory._is_ad_dual_type(::Type{<:Dual}) = true

# First-order `IEEEFloat` `ForwardDiff.Dual` support for 1-`log` `SumLogMonoid`
@inline SymbolicCodegen._is_first_order_ieee_dual(::Dual{TAG,V,N}) where {TAG,V<:Base.IEEEFloat,N} = true
@inline SymbolicCodegen._dual_primal(x::Dual) = ForwardDiff.value(x)
@inline SymbolicCodegen._dual_partials(x::Dual) = ForwardDiff.partials(x)
@inline SymbolicCodegen._dual_reconstruct(::Type{Dual{TAG,V,N}}, primal, partials) where {TAG,V,N} =
    Dual{TAG}(V(primal), partials)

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
