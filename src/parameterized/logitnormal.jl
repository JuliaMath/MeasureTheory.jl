# LogitNormal distribution
# Parameterized forms are keyword-only with explicit logit-space parameters.

export LogitNormal

@parameterized LogitNormal() <: ScalarFamily

@doc """
    LogitNormal()
    LogitNormal(; μ_logit, σ_logit)
    LogitNormal(; kwargs...)

Logit-normal distribution on `(0, 1)` (`X = logistic(Z)` for
`Z ~ Normal(μ_logit, σ_logit)`). Parameterized forms use explicit logit-space
keywords: `μ_logit`, `σ_logit`, `λ_logit`, `σ²_logit`, `τ_logit`, `logσ_logit`.
""" LogitNormal

@kwstruct LogitNormal()
@kwstruct LogitNormal(μ_logit)
@kwstruct LogitNormal(σ_logit)
@kwstruct LogitNormal(μ_logit, σ_logit)
@kwstruct LogitNormal(μ_logit, λ_logit)
@kwstruct LogitNormal(μ_logit, σ²_logit)
@kwstruct LogitNormal(μ_logit, τ_logit)
@kwstruct LogitNormal(μ_logit, logσ_logit)

MeasureBase.massof(::LogitNormal) = static(1.0)
MeasureBase.insupportof(::LogitNormal, x) = _isopen_unit(x)

@inline normalof(d::LogitNormal) = Normal(_without_suffix(paramsof(d), Val(:_logit)))
valid_params(d::LogitNormal) = _valid_normal(normalof(d))

@inline MeasureBase.basemeasure(d::LogitNormal) = weightedmeasure(-logscale(scaleof(normalof(d))), LebesgueBase())
MeasureBase.basemeasure(::LogitNormal{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(d::LogitNormal, x)
    _x = _open_unit(x)
    lx = log(_x)
    ly = log1p(-_x)
    return _normal_exponent(normalof(d), lx - ly) - lx - ly
end

function MeasureBase.testvalue(::Type{T}, d::LogitNormal) where {T}
    return _convert_realtype(T, clamp(logistic(mean(normalof(d))), 1e-6, 1 - 1e-6))
end

MeasureBase.preferred_stdmeasure(::Type{<:LogitNormal}) = StdNormal
support_ends(::LogitNormal) = (0, 1)
cdfrule(d::LogitNormal) = ImageOf(normalof(d))
@inline tosource(::LogitNormal, x) = logit(min(max(x, zero(x)), one(x)))
@inline fromsource(::LogitNormal, z) = logistic(z)
