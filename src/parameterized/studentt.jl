
# StudentT distribution

export StudentT, HalfStudentT
using Statistics: quantile

@parameterized StudentT(ν)

@kwstruct StudentT(ν)
@kwstruct StudentT(ν, μ)
@kwstruct StudentT(ν, σ)
@kwstruct StudentT(ν, λ)
@kwstruct StudentT(ν, μ, σ)
@kwstruct StudentT(ν, μ, λ)

for N in AFFINEPARS
    @eval begin
        function MeasureBase.proxy(d::StudentT{(:ν, $N...)})
            affine(NamedTuple{$N}(paramsof(d)), StudentT((ν = d.ν,)))
        end
    end
end

MeasureBase.logdensity_def(d::StudentT, x) = logdensity_def(proxy(d), x)
MeasureBase.basemeasure(d::StudentT) = basemeasure(proxy(d))
Base.rand(rng::AbstractRNG, ::Type{T}, μ::StudentT) where {T} = rand(rng, T, proxy(μ))

# @affinepars StudentT

StudentT(ν, μ, σ) = StudentT((ν = ν, μ = μ, σ = σ))

@kwalias StudentT [
    df       => ν
    nu       => ν
    location => μ
    mean     => μ # Doesn't really always exist, but ok fine
    mu       => μ
    scale    => σ
    sigma    => σ
]

@inline function MeasureBase.logdensity_def(d::StudentT{(:ν,),Tuple{T}}, x::Number) where {T<:Number}
    ν = d.ν
    return _xlog1py((ν + 1) / (-2), x^2 / ν)
end

@inline function MeasureBase.logdensity_def(d::StudentT{(:ν,)}, x)
    ν = d.ν
    return (ν + 1) / (-2) * log1p(x^2 / ν)
end

@inline function MeasureBase.basemeasure(d::StudentT{(:ν,)})
    ℓ = loggamma((d.ν + 1) / 2) - loggamma(d.ν / 2) - log(π * d.ν) / 2
    weightedmeasure(ℓ, LebesgueBase())
end

Base.rand(rng::AbstractRNG, T::Type, μ::StudentT{(:ν,)}) = _dist_rand(rng, T, Dists.TDist(μ.ν))

@half StudentT

HalfStudentT(ν, σ) = HalfStudentT((ν = ν, σ = σ))

MeasureBase.insupportof(::StudentT, x) = _isfinite_real(x)
MeasureBase.insupportof(::StudentT) = _isfinite_real

function Statistics.mean(d::StudentT{(:ν,)})
    T = float(typeof(d.ν))
    return d.ν > one(d.ν) ? zero(T) : T(NaN)
end
Statistics.mean(d::StudentT) = mean(proxy(d))

function Statistics.var(d::StudentT{(:ν,)})
    T = float(typeof(d.ν))
    return d.ν > 2 ? d.ν / (d.ν - 2) : (d.ν > one(d.ν) ? T(Inf) : T(NaN))
end
Statistics.var(d::StudentT) = var(proxy(d))
Statistics.std(d::StudentT) = sqrt(var(d))

distproxy(d::StudentT{(:ν,)}) = Dists.TDist(d.ν)

MeasureBase.smf(d::StudentT, x) = smf(proxy(d), x)
MeasureBase.invsmf(d::StudentT, p) = invsmf(proxy(d), p)

MeasureBase.smf(d::StudentT{(:ν,)}, x) = MeasureBase.smf(Dists.TDist(d.ν; check_args = false), x)
MeasureBase.invsmf(d::StudentT{(:ν,)}, p) =
    MeasureBase.invsmf(Dists.TDist(d.ν; check_args = false), p)

MeasureBase.preferred_stdmeasure(::Type{<:StudentT}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::StudentT{(:ν,)},
    x,
)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.TDist(d.ν; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::StudentT{(:ν,)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.TDist(d.ν; check_args = false),
        l,
    )
end
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::StudentT, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::StudentT, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)

MeasureBase.massof(::StudentT) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:StudentT}) = ()
MeasureBase.mspace_elsize(::StudentT) = ()
MeasureBase._symmetric_about_zero(::StudentT{(:ν,)}) = True()
MeasureBase._symmetric_about_zero(d::StudentT) = MeasureBase._symmetric_about_zero(proxy(d))
