# ChiSq, InvChiSq, and Chi distributions

export ChiSq, InvChiSq, Chi

###############################################################################
# ChiSq(ν)

@parameterized ChiSq(ν) <: ScalarFamily

@doc """
    ChiSq(ν)
    ChiSq(; ν)

Chi-squared distribution on `(0, ∞)` with degrees of freedom `ν > 0`
(equivalent to `Gamma(k = ν / 2, σ = 2)`).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" ChiSq

###############################################################################
# InvChiSq(ν), the distribution of 1 / X for X ~ ChiSq(ν)

@parameterized InvChiSq(ν) <: ScalarFamily

@doc """
    InvChiSq(ν)
    InvChiSq(; ν)

Unscaled inverse-chi-squared distribution on `(0, ∞)` (`1 / X ~ ChiSq(ν)`,
equivalent to `InverseGamma(k = ν / 2, σ = 1 / 2)`).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" InvChiSq

###############################################################################
# Chi(ν), the distribution of √X for X ~ ChiSq(ν)

@parameterized Chi(ν) <: ScalarFamily

@doc """
    Chi(ν)
    Chi(; ν)

Chi distribution on `(0, ∞)` with degrees of freedom `ν > 0` (`X = √Y` for
`Y ~ ChiSq(ν)`, Euclidean norm of a `ν`-dimensional standard normal vector).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" Chi

###############################################################################

@kwstruct ChiSq(ν)
@kwstruct InvChiSq(ν)
@kwstruct Chi(ν)

@kwalias ChiSq [
    df => ν
    nu => ν
    k  => ν
]

@kwalias InvChiSq [
    df => ν
    nu => ν
    k  => ν
]

@kwalias Chi [
    df => ν
    nu => ν
    k  => ν
]

const ChiFamily = Union{ChiSq,InvChiSq,Chi}

MeasureBase.preferred_stdmeasure(::Type{<:ChiFamily}) = StdLogistic

MeasureBase.proxy(d::ChiSq) = (k = d.ν / 2; Gamma(k, oftype(k, 2)))
MeasureBase.proxy(d::InvChiSq) = (k = d.ν / 2; InverseGamma(k, oftype(k, 1 // 2)))
@delegate Union{ChiSq,InvChiSq}

MeasureBase.massof(::Chi) = static(1.0)
MeasureBase.insupportof(::Chi, x) = _ispos_real(x)

@inline MeasureBase.basemeasure(d::Chi) =
    weightedmeasure((1 - d.ν / 2) * oftype(d.ν / 2, logtwo) - loggamma(d.ν / 2), LebesgueBase())
@inline function MeasureBase.logdensity_def(d::Chi, x)
    _x = _pos(x)
    return _xlogy(d.ν - 1, _x) - _x^2 / 2
end

# The mean is √2 Γ((ν + 1) / 2) / Γ(ν / 2), and the variance is ν minus its square
Statistics.mean(d::Chi) = sqrt(d.ν) * exp(_loggamma_halfstep(d.ν))
Statistics.var(d::Chi) = -float(d.ν) * expm1(2 * _loggamma_halfstep(d.ν))
Statistics.std(d::Chi) = sqrt(var(d))

support_ends(::Chi) = (0, Inf)
cdfrule(::Chi) = FromTails()

@inline function tails(d::Chi, x)
    z = x^2 / 2
    _is_flat(z) || return tails(Gamma(d.ν / 2), z)
    F = exp(_chi_near_logsmf(d.ν, x))
    return (F, one(F) - F)
end
@inline function logtails(d::Chi, x)
    z = x^2 / 2
    _is_flat(z) || return logtails(Gamma(d.ν / 2), z)
    lF = _chi_near_logsmf(d.ν, x)
    return (lF, log1mexp(lF))
end
@inline function fromtails(d::Chi, p, q)
    z = fromtails(Gamma(d.ν / 2), p, q)
    _is_flat(z) || return sqrt(2 * z)
    return exp((log(p) + loggamma(d.ν / 2 + 1)) / d.ν + oftype(z, logtwo) / 2)
end

# Close to zero, `x^2` can underflow, but `exp(-x^2 / 2)` is 1
@inline _chi_near_logsmf(ν, x) = ν * (log(x) - oftype(float(x), logtwo) / 2) - loggamma(ν / 2 + 1)

# A draw takes the root of a gamma variate
drawrule(d::Chi) = ImageOf(Gamma(d.ν / 2))
@inline fromsource(::Chi, z) = sqrt(2 * z)
