# LogNormal distribution
# Parameterized forms are keyword-only: native X-space `(μ, ϕ)` (matching `Gamma(μ, ϕ)`)
# or explicit log-space `(μ_log, σ_log)` / `(μ_log, λ_log)` / `(μ_log, σ²_log)` / `(μ_log, τ_log)` / `(μ_log, logσ_log)`.

export LogNormal

@parameterized LogNormal()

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

MeasureBase.mspace_flatsize(::Type{<:LogNormal}) = ()
MeasureBase.mspace_elsize(::LogNormal) = ()
MeasureBase.massof(::LogNormal) = static(1.0)
MeasureBase.insupportof(::LogNormal, x) = _ispos_real(x)

@inline _lognormal_params(::LogNormal{()}) = (0.0, 1.0, 0.0)
@inline function _lognormal_params(d::LogNormal{(:μ, :ϕ)})
    s2 = log1p(d.ϕ)
    s = sqrt(s2)
    return (log(d.μ) - s2 / 2, s, log(s))
end
@inline _lognormal_params(d::LogNormal{(:μ_log,)}) = (d.μ_log, one(float(d.μ_log)), zero(float(d.μ_log)))
@inline _lognormal_params(d::LogNormal{(:σ_log,)}) = (zero(float(d.σ_log)), d.σ_log, log(d.σ_log))
@inline _lognormal_params(d::LogNormal{(:μ_log, :σ_log)}) = (d.μ_log, d.σ_log, log(d.σ_log))
@inline _lognormal_params(d::LogNormal{(:μ_log, :λ_log)}) = (d.μ_log, inv(d.λ_log), -log(d.λ_log))
@inline function _lognormal_params(d::LogNormal{(:μ_log, :σ²_log)})
    s = sqrt(d.σ²_log)
    return (d.μ_log, s, log(d.σ²_log) / 2)
end
@inline function _lognormal_params(d::LogNormal{(:μ_log, :τ_log)})
    s = inv(sqrt(d.τ_log))
    return (d.μ_log, s, -log(d.τ_log) / 2)
end
@inline _lognormal_params(d::LogNormal{(:μ_log, :logσ_log)}) =
    (d.μ_log, exp(d.logσ_log), d.logσ_log)

@inline function MeasureBase.basemeasure(d::LogNormal)
    (_, _, logσ) = _lognormal_params(d)
    weightedmeasure(static(-0.5) * static(float(log2π)) - logσ, LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::LogNormal, x::Real)
    (μL, σL, _) = _lognormal_params(d)
    x == Inf && return oftype(float(μL * σL * x), -Inf)
    _x = _pos(x)
    lx = log(_x)
    z = (lx - μL) / σL
    return -0.5 * z^2 - lx
end
@inline function MeasureBase.logdensity_def(d::LogNormal, x)
    (μL, σL, _) = _lognormal_params(d)
    lx = log(x)
    z = (lx - μL) / σL
    return -0.5 * z^2 - lx
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::LogNormal) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return MeasureBase.testvalue(FT, d)
    (μL, σL, _) = _lognormal_params(d)
    return convert(FT, exp(muladd(σL, randn(rng, FT), μL)))
end

function MeasureBase.testvalue(::Type{T}, d::LogNormal) where {T}
    (μL, _, _) = _lognormal_params(d)
    return _convert_realtype(T, exp(μL))
end

function Statistics.mean(d::LogNormal)
    (μL, σL, _) = _lognormal_params(d)
    return exp(μL + σL^2 / 2)
end
Statistics.mean(d::LogNormal{(:μ, :ϕ)}) = float(d.μ)

function Statistics.var(d::LogNormal)
    (μL, σL, _) = _lognormal_params(d)
    s2 = σL^2
    return expm1(s2) * exp(2 * μL + s2)
end
Statistics.var(d::LogNormal{(:μ, :ϕ)}) = float(d.ϕ * d.μ^2)
Statistics.std(d::LogNormal) = sqrt(var(d))

function MeasureBase.smf(d::LogNormal, x::Real)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, Φ((log(x) - μL) / σL))
end

function MeasureBase.csmf(d::LogNormal, x::Real)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, Φ(-(log(x) - μL) / σL))
end

function MeasureBase.logsmf(d::LogNormal, x::Real)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return oftype(zero(T), -Inf)
    isinf(x) && return zero(T)
    return convert(T, _probit_logp((log(x) - μL) / σL))
end

function MeasureBase.logcsmf(d::LogNormal, x::Real)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    isinf(x) && return oftype(zero(T), -Inf)
    return convert(T, _probit_log1mp((log(x) - μL) / σL))
end

function MeasureBase.invsmf(d::LogNormal, p)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, exp(muladd(σL, Φinv(p), μL)))
end

function MeasureBase.invcsmf(d::LogNormal, q)
    (μL, σL, _) = _lognormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, exp(muladd(-σL, Φinv(q), μL)))
end

MeasureBase.preferred_stdmeasure(::Type{<:LogNormal}) = StdNormal

@inline function MeasureBase.transport_to_std(::Type{StdNormal}, d::LogNormal, x)
    (μL, σL, _) = _lognormal_params(d)
    MeasureBase._nan_outside(d, x, float((log(_pos(x)) - μL) / σL))
end

@inline function MeasureBase.transport_from_std(::Type{StdNormal}, d::LogNormal, z)
    (μL, σL, _) = _lognormal_params(d)
    fz = float(z)
    ifelse(isnan(fz), oftype(exp(muladd(σL, zero(fz), μL)), NaN), float(exp(muladd(σL, fz, μL))))
end
