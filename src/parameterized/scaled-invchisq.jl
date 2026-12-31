export ScaledInvChiSq

@parameterized ScaledInvChiSq(ν, s²) <: ScalarFamily

@doc """
    ScaledInvChiSq(ν, s²)
    ScaledInvChiSq(; ν, s²)

Scaled inverse-chi-squared distribution on `(0, ∞)` with degrees of freedom
`ν > 0` and scale parameter `s² > 0` (equivalent to
`InverseGamma(k = ν / 2, σ = ν * s² / 2)`).
Keyword aliases: `df` / `nu` → `ν`.
""" ScaledInvChiSq

@kwstruct ScaledInvChiSq(ν, s²)

@kwalias ScaledInvChiSq [
    df => ν
    nu => ν
]

MeasureBase.preferred_stdmeasure(::Type{<:ScaledInvChiSq}) = StdLogistic

valid_params(d::ScaledInvChiSq) = _ispos_real(d.ν) && _ispos_real(d.s²)

# Apply k separately when the product overflows or vanishes. Otherwise dividing
# a large finite x by k < 1 can move it outside the inverse gamma support.
@inline function MeasureBase.proxy(d::ScaledInvChiSq)
    k = d.ν / 2
    σ = k * d.s²
    split = isinf(_primal_val(σ)) || iszero(_primal_val(σ))
    f = ifelse(split, k, one(k))
    return affine((σ = f,), InverseGamma(k, ifelse(split, oftype(σ, d.s²), σ)))
end
@delegate ScaledInvChiSq

# For a single density we can usually combine the two scales and take
# only one logarithm. In a batch PreparedLogDensity already hoists both.
@inline function _logdensityof_variate(d::ScaledInvChiSq, x)
    k = d.ν / 2
    σ = k * d.s²
    if _ispos_real(σ)
        return _logdensityof_variate(InverseGamma(k, σ), x)
    end
    return PreparedLogDensity(d)(x)
end
