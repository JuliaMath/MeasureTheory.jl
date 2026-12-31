
# Gamma distribution

export Gamma

@parameterized Gamma(k, σ)

@doc """
    Gamma()
    Gamma(k)
    Gamma(k, σ)
    Gamma(; kwargs...)

Gamma distribution on `(0, ∞)` supporting seven parameterizations:

- `Gamma()`: standard `Gamma(k = 1, σ = 1)` (equivalent to `Exponential()`)
- `Gamma(k)` / `Gamma(k = k)`: shape `k > 0`, unit scale (`σ = 1`)
- `Gamma(k, σ)` / `Gamma(k = k, σ = σ)`: shape `k > 0` and scale `σ > 0` (mean `k * σ`)
- `Gamma(k = k, λ = λ)`: shape `k > 0` and rate `λ = 1/σ > 0` (mean `k / λ`)
- `Gamma(k = k, logσ = logσ)`: shape `k > 0` and log-scale `logσ ∈ ℝ`
- `Gamma(k = k, logλ = logλ)`: shape `k > 0` and log-rate `logλ ∈ ℝ`
- `Gamma(μ = μ, ϕ = ϕ)`: GLM mean `μ > 0` and dispersion `ϕ = 1/k > 0`
  (variance `ϕ * μ²`)

Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` / `θ` / `theta` → `σ`, `rate` → `λ`.
There's no `β`, because it's a rate in some books and a scale in others.

Conjugate prior for [`PoissonSuffStat`](@ref), [`BetaAlphaSuffStat`](@ref),
[`BetaBetaSuffStat`](@ref), and [`StickBreakingSuffStat`](@ref) via `gamma_prior | stat`.
""" Gamma

@kwalias Gamma [
    shape => k
    α     => k
    alpha => k
    scale => σ
    θ     => σ
    theta => σ
    rate  => λ
]

function _unknown_params_hint(::Type{Gamma}, names)
    (:β in names || :beta in names) || return ""
    return " In some books β is a rate and in others a scale, so use λ for a rate or σ for a scale."
end

MeasureBase.mspace_flatsize(::Type{<:Gamma}) = ()
MeasureBase.mspace_elsize(::Gamma) = ()
MeasureBase.massof(::Gamma) = static(1.0)

@kwstruct Gamma()

MeasureBase.proxy(::Gamma{()}) = Exponential()

@inline MeasureBase.logdensity_def(::Gamma{()}, x::Real) = x == Inf ? oftype(float(x), -Inf) : -_pos(x)
@inline MeasureBase.logdensity_def(::Gamma{()}, x) = -_pos(x)
@inline MeasureBase.basemeasure(::Gamma{()}) = LebesgueBase()
Base.rand(rng::AbstractRNG, ::Type{T}, ::Gamma{()}) where {T} = rand(rng, T, Exponential())

@kwstruct Gamma(k)

Gamma(k) = Gamma((k = k,))

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:k,)}) where {T} = _rand_gamma(rng, T, d.k)

@inline function MeasureBase.logdensity_def(d::Gamma{(:k,)}, x)
    x isa Real && x == Inf && return oftype(float(d.k * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.k - 1, _x) - _x
end

function MeasureBase.basemeasure(d::Gamma{(:k,)})
    ℓ = -loggamma(d.k)
    weightedmeasure(ℓ, LebesgueBase())
end

Statistics.mean(d::Gamma) = mean(proxy(d))
Statistics.var(d::Gamma) = var(proxy(d))
Statistics.std(d::Gamma) = std(proxy(d))

Statistics.mean(d::Gamma{(:k,)}) = d.k
Statistics.var(d::Gamma{(:k,)}) = d.k
Statistics.std(d::Gamma{(:k,)}) = sqrt(d.k)

@kwstruct Gamma(k, σ)

@useproxy Gamma{(:k, :σ)}
function MeasureBase.proxy(d::Gamma{(:k, :σ)})
    affine((σ = d.σ,), Gamma((k = d.k,)))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:k, :σ)}) where {T} = rand(rng, T, proxy(d))

@kwstruct Gamma(k, λ)

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:k, :λ)}) where {T} = rand(rng, T, proxy(d))

@useproxy Gamma{(:k, :λ)}
function MeasureBase.proxy(d::Gamma{(:k, :λ)})
    affine((λ = d.λ,), Gamma((k = d.k,)))
end

@kwstruct Gamma(k, logσ)

function MeasureBase.proxy(d::Gamma{(:k, :logσ)})
    affine((σ = exp(d.logσ),), Gamma((k = d.k,)))
end

@inline function MeasureBase.basemeasure(d::Gamma{(:k, :logσ)})
    weightedmeasure(-d.k * d.logσ - loggamma(d.k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Gamma{(:k, :logσ)}, x)
    x isa Real && x == Inf && return oftype(float(d.k * d.logσ * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.k - 1, _x) - _mul_nonneg_rate(_x, exp(-d.logσ))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:k, :logσ)}) where {T} =
    rand(rng, T, Gamma((k = d.k,))) * exp(d.logσ)

@kwstruct Gamma(k, logλ)

function MeasureBase.proxy(d::Gamma{(:k, :logλ)})
    affine((λ = exp(d.logλ),), Gamma((k = d.k,)))
end

@inline function MeasureBase.basemeasure(d::Gamma{(:k, :logλ)})
    weightedmeasure(d.k * d.logλ - loggamma(d.k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Gamma{(:k, :logλ)}, x)
    x isa Real && x == Inf && return oftype(float(d.k * d.logλ * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.k - 1, _x) - _mul_nonneg_rate(_x, exp(d.logλ))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:k, :logλ)}) where {T} =
    rand(rng, T, Gamma((k = d.k,))) * exp(-d.logλ)

for M_glog in (Gamma{(:k, :logσ)}, Gamma{(:k, :logλ)})
    @eval begin
        @inline MeasureBase.smf(d::$M_glog, x) = smf(proxy(d), x)
        @inline MeasureBase.csmf(d::$M_glog, x) = MeasureBase.csmf(proxy(d), x)
        @inline MeasureBase.logsmf(d::$M_glog, x) = MeasureBase.logsmf(proxy(d), x)
        @inline MeasureBase.logcsmf(d::$M_glog, x) = MeasureBase.logcsmf(proxy(d), x)
        @inline MeasureBase.invsmf(d::$M_glog, p) = invsmf(proxy(d), p)
        @inline MeasureBase.invcsmf(d::$M_glog, q) = MeasureBase.invcsmf(proxy(d), q)
        @inline MeasureBase.invlogsmf(d::$M_glog, lp) = MeasureBase.invlogsmf(proxy(d), lp)
        @inline MeasureBase.invlogcsmf(d::$M_glog, lq) = MeasureBase.invlogcsmf(proxy(d), lq)
    end
end

MeasureBase.insupportof(::Gamma, x) = _ispos_real(x)

@kwstruct Gamma(μ, ϕ)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Gamma{(:μ, :ϕ)}) where {T}
    rand(rng, T, Gamma((k = inv(d.ϕ), σ = d.μ * d.ϕ)))
end

Statistics.mean(d::Gamma{(:μ, :ϕ)}) = d.μ
Statistics.var(d::Gamma{(:μ, :ϕ)}) = d.ϕ * d.μ^2
Statistics.std(d::Gamma{(:μ, :ϕ)}) = sqrt(d.ϕ) * d.μ

@inline function MeasureBase.logdensity_def(d::Gamma{(:μ, :ϕ)}, x)
    _x = _pos(x)
    log_x = log(_x)
    inv(d.ϕ) * (log_x - log(d.μ) - _x / d.μ) - log_x
end

function MeasureBase.basemeasure(d::Gamma{(:μ, :ϕ)})
    ϕ = d.ϕ
    ϕinv = inv(ϕ)
    ℓ = -ϕinv * log(ϕ) - first(logabsgamma(ϕinv))
    weightedmeasure(ℓ, LebesgueBase())
end

function MeasureBase.basemeasure(d::Gamma{(:μ, :ϕ),Tuple{M,StaticFloat64{ϕ}}}) where {M,ϕ}
    ϕinv = inv(ϕ)
    ℓ = static(-ϕinv * log(ϕ) - first(logabsgamma(ϕinv)))
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.smf(::Gamma{()}, x) = smf(MeasureBase.StdExponential(), x)
MeasureBase.csmf(::Gamma{()}, x) = MeasureBase.csmf(MeasureBase.StdExponential(), x)
MeasureBase.logsmf(::Gamma{()}, x) = MeasureBase.logsmf(MeasureBase.StdExponential(), x)
MeasureBase.logcsmf(::Gamma{()}, x) = MeasureBase.logcsmf(MeasureBase.StdExponential(), x)
MeasureBase.invsmf(::Gamma{()}, p) = invsmf(MeasureBase.StdExponential(), p)
MeasureBase.invcsmf(::Gamma{()}, q) = MeasureBase.invcsmf(MeasureBase.StdExponential(), q)
MeasureBase.invlogsmf(::Gamma{()}, lp) = MeasureBase.invlogsmf(MeasureBase.StdExponential(), lp)
MeasureBase.invlogcsmf(::Gamma{()}, lq) = MeasureBase.invlogcsmf(MeasureBase.StdExponential(), lq)

MeasureBase.smf(d::Gamma{(:k,)}, x::Real) = _gamma_smf(d.k, one(d.k), x)
MeasureBase.csmf(d::Gamma{(:k,)}, x::Real) = _gamma_csmf(d.k, one(d.k), x)
MeasureBase.logsmf(d::Gamma{(:k,)}, x::Real) = _gamma_logsmf(d.k, one(d.k), x)
MeasureBase.logcsmf(d::Gamma{(:k,)}, x::Real) = _gamma_logcsmf(d.k, one(d.k), x)
MeasureBase.invsmf(d::Gamma{(:k,)}, p::Real) = _gamma_invsmf(d.k, one(d.k), p)
MeasureBase.invcsmf(d::Gamma{(:k,)}, q::Real) = _gamma_invcsmf(d.k, one(d.k), q)

MeasureBase.smf(d::Gamma{(:μ, :ϕ)}, x::Real) = _gamma_smf(inv(d.ϕ), d.μ * d.ϕ, x)
MeasureBase.csmf(d::Gamma{(:μ, :ϕ)}, x::Real) = _gamma_csmf(inv(d.ϕ), d.μ * d.ϕ, x)
MeasureBase.logsmf(d::Gamma{(:μ, :ϕ)}, x::Real) = _gamma_logsmf(inv(d.ϕ), d.μ * d.ϕ, x)
MeasureBase.logcsmf(d::Gamma{(:μ, :ϕ)}, x::Real) = _gamma_logcsmf(inv(d.ϕ), d.μ * d.ϕ, x)
MeasureBase.invsmf(d::Gamma{(:μ, :ϕ)}, p::Real) = _gamma_invsmf(inv(d.ϕ), d.μ * d.ϕ, p)
MeasureBase.invcsmf(d::Gamma{(:μ, :ϕ)}, q::Real) = _gamma_invcsmf(inv(d.ϕ), d.μ * d.ϕ, q)

MeasureBase.preferred_stdmeasure(::Type{<:Gamma}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, ::Gamma{()}, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, Exponential(), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::Gamma{()}, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, Exponential(), l)

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:k,)}, x) =
    MeasureBase._nan_outside(d, x, _gamma_to_stdlogistic(d.k, one(d.k), x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:k,)}, l) =
    _gamma_from_stdlogistic(d.k, one(d.k), l)

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:μ, :ϕ)}, x) =
    MeasureBase._nan_outside(d, x, _gamma_to_stdlogistic(inv(d.ϕ), d.μ * d.ϕ, x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:μ, :ϕ)}, l) =
    _gamma_from_stdlogistic(inv(d.ϕ), d.μ * d.ϕ, l)

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Gamma, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Gamma, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
