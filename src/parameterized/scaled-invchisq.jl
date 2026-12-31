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

MeasureBase.proxy(d::ScaledInvChiSq) = InverseGamma(d.ν / 2, d.ν * d.s² / 2)
@delegate ScaledInvChiSq
