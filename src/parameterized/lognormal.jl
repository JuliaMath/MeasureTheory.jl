# LogNormal distribution
# Parameterized forms are keyword-only: native X-space `(μ, ϕ)` (matching `Gamma(μ, ϕ)`)
# or explicit log-space `(μ_log, σ_log)` / `(μ_log, λ_log)` / `(μ_log, σ²_log)` / `(μ_log, τ_log)` / `(μ_log, logσ_log)`.

export LogNormal

@parameterized LogNormal() <: ScalarFamily

@doc """
    LogNormal()
    LogNormal(μ = μ, ϕ = ϕ)
    LogNormal(μ_log = μ_log, σ_log = σ_log)
    LogNormal(; kwargs...)

Log-normal distribution on `(0, ∞)` (`X = exp(Z)` for Gaussian `Z`).
Parameterized forms are keyword-only to avoid ambiguity between native and
log-space moments:

- `LogNormal()`: standard `μ_log = 0, σ_log = 1`
- `(μ = μ, ϕ = ϕ)`: native mean `E[X] = μ > 0` and squared CV `ϕ = Var(X) / μ² > 0`
- Explicit log-space parameters: `μ_log`, `σ_log`, `λ_log`, `σ²_log`, `τ_log`, `logσ_log`.
""" LogNormal

@kwstruct LogNormal()
@kwstruct LogNormal(μ, ϕ)
@kwstruct LogNormal(μ_log)
@kwstruct LogNormal(σ_log)
@kwstruct LogNormal(μ_log, σ_log)
@kwstruct LogNormal(μ_log, λ_log)
@kwstruct LogNormal(μ_log, σ²_log)
@kwstruct LogNormal(μ_log, τ_log)
@kwstruct LogNormal(μ_log, logσ_log)

MeasureBase.massof(::LogNormal) = static(1.0)
MeasureBase.insupportof(::LogNormal, x) = _ispos_real(x)

"""
    normalof(d)

The normal distribution of `log(X)` for `X ~ LogNormal(...)`, or of `logit(X)` for `X ~ LogitNormal(...)`.
"""
@inline normalof(d::LogNormal) = Normal(_without_suffix(paramsof(d), Val(:_log)))
@inline function normalof(d::LogNormal{(:μ, :ϕ)})
    σ² = log1p(d.ϕ)
    return Normal((μ = log(d.μ) - σ² / 2, σ² = σ²))
end

@generated function _without_suffix(p::NamedTuple{N}, ::Val{suffix}) where {N,suffix}
    names = map(n -> Symbol(chopsuffix(string(n), string(suffix))), N)
    return :(NamedTuple{$names}(values(p)))
end

valid_params(d::LogNormal) = _valid_normal(normalof(d))
@inline _valid_normal(z::Normal) = _isfinite_real(locationof(z)) && valid_scale(scaleof(z))

@inline MeasureBase.basemeasure(d::LogNormal) = weightedmeasure(-logscale(scaleof(normalof(d))), LebesgueBase())
MeasureBase.basemeasure(::LogNormal{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(d::LogNormal, x)
    lx = log(_pos(x))
    return _normal_exponent(normalof(d), lx) - lx
end
# The log-density without the scale's Jacobian
@inline function _normal_exponent(d::Normal, x)
    z = unscaled(scaleof(d), x - locationof(d))
    return muladd(z, z, log2π) / (-2)
end

function MeasureBase.testvalue(::Type{T}, d::LogNormal) where {T}
    return _convert_realtype(T, exp(mean(normalof(d))))
end

function Statistics.mean(d::LogNormal)
    z = normalof(d)
    return exp(mean(z) + var(z) / 2)
end
Statistics.mean(d::LogNormal{(:μ, :ϕ)}) = float(d.μ)
Statistics.var(d::LogNormal) = std(d)^2
Statistics.std(d::LogNormal) = mean(d) * sqrt(expm1(var(normalof(d))))
Statistics.std(d::LogNormal{(:μ, :ϕ)}) = d.μ * sqrt(d.ϕ)

MeasureBase.preferred_stdmeasure(::Type{<:LogNormal}) = StdNormal
support_ends(::LogNormal) = (0, Inf)
cdfrule(d::LogNormal) = ImageOf(normalof(d))
@inline tosource(::LogNormal, x) = log(max(x, zero(x)))
@inline fromsource(::LogNormal, z) = exp(z)
