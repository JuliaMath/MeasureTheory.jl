# LogitNormal distribution
# Parameterized forms are keyword-only with explicit logit-space parameters.

export LogitNormal

@parameterized LogitNormal()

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

MeasureBase.mspace_flatsize(::Type{<:LogitNormal}) = ()
MeasureBase.mspace_elsize(::LogitNormal) = ()
MeasureBase.massof(::LogitNormal) = static(1.0)
MeasureBase.insupportof(::LogitNormal, x) = _isopen_unit(x)

@inline _logitnormal_params(::LogitNormal{()}) = (0.0, 1.0, 0.0)
@inline _logitnormal_params(d::LogitNormal{(:μ_logit,)}) =
    (d.μ_logit, one(float(d.μ_logit)), zero(float(d.μ_logit)))
@inline _logitnormal_params(d::LogitNormal{(:σ_logit,)}) =
    (zero(float(d.σ_logit)), d.σ_logit, log(d.σ_logit))
@inline _logitnormal_params(d::LogitNormal{(:μ_logit, :σ_logit)}) =
    (d.μ_logit, d.σ_logit, log(d.σ_logit))
@inline _logitnormal_params(d::LogitNormal{(:μ_logit, :λ_logit)}) =
    (d.μ_logit, inv(d.λ_logit), -log(d.λ_logit))
@inline function _logitnormal_params(d::LogitNormal{(:μ_logit, :σ²_logit)})
    s = sqrt(d.σ²_logit)
    return (d.μ_logit, s, log(d.σ²_logit) / 2)
end
@inline function _logitnormal_params(d::LogitNormal{(:μ_logit, :τ_logit)})
    s = inv(sqrt(d.τ_logit))
    return (d.μ_logit, s, -log(d.τ_logit) / 2)
end
@inline _logitnormal_params(d::LogitNormal{(:μ_logit, :logσ_logit)}) =
    (d.μ_logit, exp(d.logσ_logit), d.logσ_logit)

@inline function MeasureBase.basemeasure(d::LogitNormal)
    (_, _, logσ) = _logitnormal_params(d)
    weightedmeasure(static(-0.5) * static(float(log2π)) - logσ, LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::LogitNormal, x)
    (μL, σL, _) = _logitnormal_params(d)
    _x = _open_unit(x)
    l0 = log(_x)
    l1 = log1p(-_x)
    lx = l0 - l1
    z = (lx - μL) / σL
    return -0.5 * z^2 - l0 - l1
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::LogitNormal) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return MeasureBase.testvalue(FT, d)
    (μL, σL, _) = _logitnormal_params(d)
    (_isfinite_real(μL) && _ispos_real(σL)) ||
        throw(DomainError((μL, σL), "Invalid LogitNormal parameters"))
    raw = convert(FT, logistic(muladd(FT(σL), randn(rng, FT), FT(μL))))
    return clamp(raw, nextfloat(zero(FT)), prevfloat(one(FT)))
end

function MeasureBase.testvalue(::Type{T}, d::LogitNormal) where {T}
    (μL, _, _) = _logitnormal_params(d)
    return _convert_realtype(T, clamp(logistic(μL), 1e-6, 1.0 - 1e-6))
end

function MeasureBase.smf(d::LogitNormal, x::Real)
    (μL, σL, _) = _logitnormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return convert(T, Φ(((log(x) - log1p(-x)) - μL) / σL))
end

function MeasureBase.csmf(d::LogitNormal, x::Real)
    (μL, σL, _) = _logitnormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    x ≥ one(x) && return zero(T)
    return convert(T, Φ(-((log(x) - log1p(-x)) - μL) / σL))
end

function MeasureBase.invsmf(d::LogitNormal, p)
    (μL, σL, _) = _logitnormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return one(T)
    return convert(T, logistic(muladd(σL, Φinv(p), μL)))
end

function MeasureBase.invcsmf(d::LogitNormal, q)
    (μL, σL, _) = _logitnormal_params(d)
    T = float(promote_type(typeof(μL), typeof(σL), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return one(T)
    isone(q) && return zero(T)
    return convert(T, logistic(muladd(-σL, Φinv(q), μL)))
end

MeasureBase.preferred_stdmeasure(::Type{<:LogitNormal}) = StdNormal

@inline function MeasureBase.transport_to_std(::Type{StdNormal}, d::LogitNormal, x)
    (μL, σL, _) = _logitnormal_params(d)
    _x = _open_unit(x)
    MeasureBase._nan_outside(d, x, float(((log(_x) - log1p(-_x)) - μL) / σL))
end

@inline function MeasureBase.transport_from_std(::Type{StdNormal}, d::LogitNormal, z)
    (μL, σL, _) = _logitnormal_params(d)
    fz = float(z)
    raw = logistic(muladd(σL, fz, μL))
    R = float(typeof(_primal_val(zero(typeof(raw)))))
    u = clamp(raw, nextfloat(zero(R)), prevfloat(one(R)))
    ifelse(isnan(fz), oftype(u, NaN), float(u))
end
