# Kumaraswamy distribution on (0, 1)

export Kumaraswamy

@parameterized Kumaraswamy(α, β) <: ScalarFamily

@doc """
    Kumaraswamy(α, β)
    Kumaraswamy(; α, β)

Kumaraswamy distribution on `(0, 1)` with shape parameters `α > 0, β > 0`,
density `α β x^(α - 1) (1 - x^α)^(β - 1)`, and closed-form CDF `1 - (1 - x^α)^β`.
Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` → `β`.
""" Kumaraswamy

@kwstruct Kumaraswamy(α, β)

@kwalias Kumaraswamy [
    a     => α
    alpha => α
    b     => β
    beta  => β
]

MeasureBase.massof(::Kumaraswamy) = static(1.0)
MeasureBase.insupportof(::Kumaraswamy, x) = _isopen_unit(x)
valid_params(d::Kumaraswamy) = _ispos_real(d.α) && _ispos_real(d.β)

@inline MeasureBase.basemeasure(d::Kumaraswamy) = weightedmeasure(log(d.α) + log(d.β), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Kumaraswamy, x)
    _x = _open_unit(x)
    return _xlogy(d.α - 1, _x) + _mul_logp(d.β - 1, log1mexp(d.α * log(_x)))
end

MeasureBase.testvalue(::Type{T}, ::Kumaraswamy) where {T} = _convert_realtype(T, 0.5)

# E[X^m] = Γ(1 + m / α) Γ(1 + β) / Γ(1 + β + m / α)
function Statistics.mean(d::Kumaraswamy)
    t = inv(d.α)
    return d.β * exp(logbeta(1 + t, d.β))
end
Statistics.var(d::Kumaraswamy) = std(d)^2
function Statistics.std(d::Kumaraswamy)
    t = inv(d.α)
    return mean(d) * sqrt(expm1(_loggamma_curvature(1 + t, t) - _loggamma_curvature(1 + d.β + t, t)))
end

# X = (1 - exp(-Z / β))^(1 / α) for a standard exponential Z
MeasureBase.preferred_stdmeasure(::Type{<:Kumaraswamy}) = StdExponential
support_ends(::Kumaraswamy) = (0, 1)
cdfrule(::Kumaraswamy) = ImageOf(StdExponential())
@inline tosource(d::Kumaraswamy, x) = -float(d.β) * log1mexp(d.α * log(clamp(x, zero(x), one(x))))
@inline fromsource(d::Kumaraswamy, z) = exp(log1mexp(-z / d.β) / d.α)
@inline logtosource(d::Kumaraswamy, x) = log(d.β) + d.α * log(max(x, zero(x)))
@inline fromlogsource(d::Kumaraswamy, lz) = exp((lz - log(d.β)) / d.α)
