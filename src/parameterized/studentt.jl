
# StudentT distribution

export StudentT, HalfStudentT
using Statistics: quantile

@parameterized StudentT(ν)

@doc """
    StudentT(ν)
    StudentT(ν, μ, σ)
    StudentT(; kwargs...)

Univariate Student's ``t``-distribution on `ℝ` with degrees of freedom `ν > 0`
and optional affine location/scale or precision parameters:

- `(ν,)`: standard Student-``t`` with density proportional to `(1 + x²/ν)^{-(ν+1)/2}`
- `(ν, μ)`, `(ν, σ)`, `(ν, λ)`, `(ν, μ, σ)`, `(ν, μ, λ)`: affine location `μ`,
  scale `σ > 0`, or inverse-scale `λ = 1/σ > 0`.

Keyword aliases: `df` / `nu` → `ν`, `location` / `mean` / `mu` → `μ`,
`scale` / `sigma` → `σ`.
""" StudentT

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
    return _xlog1py((ν + 1) / (-2), x * (x / ν))
end

@inline function MeasureBase.logdensity_def(d::StudentT{(:ν,)}, x)
    ν = d.ν
    return (ν + 1) / (-2) * log1p(x * (x / ν))
end

# log(Γ((ν + 1) / 2) / (Γ(ν / 2) √(π ν)))
@inline function _tdist_lognorm(ν)
    ν > 64 || return loggamma((ν + 1) / 2) - loggamma(ν / 2) - log(π * ν) / 2
    # The `loggamma`s would cancel, so expand in 1 / ν instead. The next term is below 1 / ν^9.
    T = float(typeof(ν))
    r = inv(T(ν))
    return r * evalpoly(r^2, map(T, (-1 / 4, 1 / 24, -1 / 20, 17 / 112))) - T(log2π) / 2
end

@inline function MeasureBase.basemeasure(d::StudentT{(:ν,)})
    weightedmeasure(_tdist_lognorm(d.ν), LebesgueBase())
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::StudentT{(:ν,)}) where {T} = _rand_tdist(rng, T, μ.ν)

@half StudentT

HalfStudentT(ν, σ) = HalfStudentT((ν = ν, σ = σ))

@doc """
    HalfStudentT(ν)
    HalfStudentT(ν, σ)
    HalfStudentT(; kwargs...)

Half-Student-``t`` distribution on `[0, ∞)` constructed as `Half(StudentT(...))`.
""" HalfStudentT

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

MeasureBase.smf(d::StudentT, x) = smf(proxy(d), x)
MeasureBase.csmf(d::StudentT, x) = MeasureBase.csmf(proxy(d), x)
MeasureBase.logsmf(d::StudentT, x) = MeasureBase.logsmf(proxy(d), x)
MeasureBase.logcsmf(d::StudentT, x) = MeasureBase.logcsmf(proxy(d), x)
MeasureBase.invsmf(d::StudentT, p) = invsmf(proxy(d), p)
MeasureBase.invcsmf(d::StudentT, q) = MeasureBase.invcsmf(proxy(d), q)

MeasureBase.smf(d::StudentT{(:ν,)}, x) = _tdist_smf(d.ν, x)
MeasureBase.csmf(d::StudentT{(:ν,)}, x) = _tdist_csmf(d.ν, x)
MeasureBase.logsmf(d::StudentT{(:ν,)}, x) = _tdist_logsmf(d.ν, x)
MeasureBase.logcsmf(d::StudentT{(:ν,)}, x) = _tdist_logcsmf(d.ν, x)
MeasureBase.invsmf(d::StudentT{(:ν,)}, p) = _tdist_invsmf(d.ν, p)
MeasureBase.invcsmf(d::StudentT{(:ν,)}, q) = _tdist_invcsmf(d.ν, q)

MeasureBase.preferred_stdmeasure(::Type{<:StudentT}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::StudentT{(:ν,)},
    x,
) = MeasureBase._nan_outside(d, x, _tdist_to_stdlogistic(d.ν, x))

@inline MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::StudentT{(:ν,)},
    l,
) = _tdist_from_stdlogistic(d.ν, l)
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::StudentT, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::StudentT, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)

MeasureBase.massof(::StudentT) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:StudentT}) = ()
MeasureBase.mspace_elsize(::StudentT) = ()
MeasureBase._symmetric_about_zero(::StudentT{(:ν,)}) = True()
MeasureBase._symmetric_about_zero(d::StudentT) = MeasureBase._symmetric_about_zero(proxy(d))
