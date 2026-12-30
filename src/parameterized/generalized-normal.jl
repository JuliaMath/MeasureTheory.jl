# GeneralizedNormal (Subbotin / Exponential Power) distribution

export GeneralizedNormal, HalfGeneralizedNormal

@parameterized GeneralizedNormal(μ, σ, β)

@kwstruct GeneralizedNormal(β)
@kwstruct GeneralizedNormal(β, μ)
@kwstruct GeneralizedNormal(β, σ)
@kwstruct GeneralizedNormal(β, λ)
@kwstruct GeneralizedNormal(μ, σ, β)
@kwstruct GeneralizedNormal(μ, λ, β)

GeneralizedNormal(β) = GeneralizedNormal((β = β,))

@kwalias GeneralizedNormal [
    location => μ
    mean     => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
    shape    => β
    beta     => β
]

MeasureBase.mspace_flatsize(::Type{<:GeneralizedNormal}) = ()
MeasureBase.mspace_elsize(::GeneralizedNormal) = ()
MeasureBase.massof(::GeneralizedNormal) = static(1.0)
MeasureBase.insupportof(::GeneralizedNormal, x) = _isfinite_real(x)
MeasureBase.insupportof(::GeneralizedNormal) = _isfinite_real

MeasureBase._symmetric_about_zero(::GeneralizedNormal{(:β,)}) = True()
MeasureBase._symmetric_about_zero(d::GeneralizedNormal) =
    MeasureBase._symmetric_about_zero(proxy(d))

@inline function MeasureBase.basemeasure(d::GeneralizedNormal{(:β,)})
    ℓ = log(d.β) - static(float(logtwo)) - loggamma(inv(d.β))
    weightedmeasure(ℓ, LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::GeneralizedNormal{(:β,)}, x::Real)
    (isnan(x) || isinf(x)) && return oftype(float(d.β * x), -Inf)
    iszero(x) && !_is_ad_dual(x) && return zero(float(promote_type(typeof(d.β), typeof(x))))
    return -(abs(x)^d.β)
end
@inline MeasureBase.logdensity_def(d::GeneralizedNormal{(:β,)}, x) = -(abs(x)^d.β)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::GeneralizedNormal{(:β,)}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return zero(FT)
    ib = inv(d.β)
    g = rand(rng, FT, Gamma(ib))
    mag = g^ib
    return convert(FT, rand(rng, Bool) ? mag : -mag)
end

MeasureBase.proxy(d::GeneralizedNormal{(:β, :μ)}) =
    affine((μ = d.μ,), GeneralizedNormal((β = d.β,)))
@useproxy GeneralizedNormal{(:β, :μ)}

MeasureBase.proxy(d::GeneralizedNormal{(:β, :σ)}) =
    affine((σ = d.σ,), GeneralizedNormal((β = d.β,)))
@useproxy GeneralizedNormal{(:β, :σ)}

MeasureBase.proxy(d::GeneralizedNormal{(:β, :λ)}) =
    affine((λ = d.λ,), GeneralizedNormal((β = d.β,)))
@useproxy GeneralizedNormal{(:β, :λ)}

MeasureBase.proxy(d::GeneralizedNormal{(:μ, :σ, :β)}) =
    affine((μ = d.μ, σ = d.σ), GeneralizedNormal((β = d.β,)))
@useproxy GeneralizedNormal{(:μ, :σ, :β)}

MeasureBase.proxy(d::GeneralizedNormal{(:μ, :λ, :β)}) =
    affine((μ = d.μ, λ = d.λ), GeneralizedNormal((β = d.β,)))
@useproxy GeneralizedNormal{(:μ, :λ, :β)}

Base.rand(rng::AbstractRNG, ::Type{T}, d::GeneralizedNormal) where {T} =
    rand(rng, T, proxy(d))

@half GeneralizedNormal
HalfGeneralizedNormal(β, σ) = HalfGeneralizedNormal((β = β, σ = σ))

Statistics.mean(d::GeneralizedNormal{(:β,)}) = zero(float(d.β))
function Statistics.var(d::GeneralizedNormal{(:β,)})
    return exp(loggamma(3 / d.β) - loggamma(inv(d.β)))
end
Statistics.std(d::GeneralizedNormal{(:β,)}) = sqrt(var(d))
Statistics.mean(d::GeneralizedNormal) = mean(proxy(d))
Statistics.var(d::GeneralizedNormal) = var(proxy(d))
Statistics.std(d::GeneralizedNormal) = std(proxy(d))

function MeasureBase.smf(d::GeneralizedNormal{(:β,)}, x::Real)
    T = float(promote_type(typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    ib = inv(d.β)
    _primal_iszero(x) && return convert(T, T(0.5) + (d.β / (2 * exp(loggamma(ib)))) * x)
    gd = Dists.Gamma(ib, one(ib); check_args = false)
    return convert(
        T,
        x > zero(x) ? T(0.5) * (one(T) + MeasureBase.smf(gd, abs(x)^d.β)) :
        T(0.5) * MeasureBase.csmf(gd, abs(x)^d.β),
    )
end

function MeasureBase.csmf(d::GeneralizedNormal{(:β,)}, x::Real)
    T = float(promote_type(typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    return MeasureBase.smf(d, -x)
end

function MeasureBase.invsmf(d::GeneralizedNormal{(:β,)}, p::Real)
    T = float(promote_type(typeof(d.β), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return T(-Inf)
    isone(p) && return T(Inf)
    ib = inv(d.β)
    _primal_val(p) == 0.5 && return convert(T, ((2 * exp(loggamma(ib))) / d.β) * (p - T(0.5)))
    gd = Dists.Gamma(ib, one(ib); check_args = false)
    if p < T(0.5)
        w = MeasureBase.invcsmf(gd, 2 * p)
        return convert(T, -(w^ib))
    else
        w = MeasureBase.invsmf(gd, 2 * p - one(T))
        return convert(T, w^ib)
    end
end

function MeasureBase.invcsmf(d::GeneralizedNormal{(:β,)}, q::Real)
    return -MeasureBase.invsmf(d, q)
end

distproxy(d::GeneralizedNormal{(:β,)}) = Dists.PGeneralizedGaussian(0.0, 1.0, d.β)
distproxy(d::GeneralizedNormal{(:β, :μ)}) = Dists.PGeneralizedGaussian(d.μ, 1.0, d.β)
distproxy(d::GeneralizedNormal{(:β, :σ)}) = Dists.PGeneralizedGaussian(0.0, d.σ, d.β)
distproxy(d::GeneralizedNormal{(:β, :λ)}) = Dists.PGeneralizedGaussian(0.0, inv(d.λ), d.β)
distproxy(d::GeneralizedNormal{(:μ, :σ, :β)}) = Dists.PGeneralizedGaussian(d.μ, d.σ, d.β)
distproxy(d::GeneralizedNormal{(:μ, :λ, :β)}) = Dists.PGeneralizedGaussian(d.μ, inv(d.λ), d.β)

MeasureBase.preferred_stdmeasure(::Type{<:GeneralizedNormal}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::GeneralizedNormal{(:β,)},
    x,
)
    fx = float(x)
    T = float(promote_type(typeof(d.β), typeof(fx)))
    !MeasureBase.insupportof(d, fx) && return T(NaN)
    ib = inv(d.β)
    _primal_iszero(fx) && return convert(T, (2 * d.β / exp(loggamma(ib))) * fx)
    lW = MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(ib, one(ib); check_args = false),
        abs(fx)^d.β,
    )
    l = LogExpFunctions.log1pexp(lW + T(logtwo))
    return convert(T, fx > zero(fx) ? l : -l)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::GeneralizedNormal{(:β,)},
    l,
)
    fl = float(l)
    T = float(promote_type(typeof(d.β), typeof(fl)))
    isnan(fl) && return T(NaN)
    ib = inv(d.β)
    _primal_iszero(fl) && return convert(T, (exp(loggamma(ib)) / (2 * d.β)) * fl)
    lW = LogExpFunctions.logexpm1(abs(fl)) - T(logtwo)
    w = MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(ib, one(ib); check_args = false),
        lW,
    )
    mag = w^ib
    return convert(T, fl > zero(fl) ? mag : -mag)
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::GeneralizedNormal, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::GeneralizedNormal, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
