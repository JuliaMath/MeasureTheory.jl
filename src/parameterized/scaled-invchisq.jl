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

# Apply the scale separately. The product (ν / 2) * s² can overflow even
# when a typical draw and its density are representable.
@inline function MeasureBase.proxy(d::ScaledInvChiSq)
    k = d.ν / 2
    return affine((σ = k,), InverseGamma(k, d.s²))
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
