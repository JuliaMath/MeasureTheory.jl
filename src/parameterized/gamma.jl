
# Gamma distribution

export Gamma

@parameterized Gamma(k, σ)

@kwalias Gamma [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

MeasureBase.mspace_flatsize(::Type{<:Gamma}) = ()
MeasureBase.mspace_elsize(::Gamma) = ()
MeasureBase.massof(::Gamma) = static(1.0)

@kwstruct Gamma()

MeasureBase.proxy(::Gamma{()}) = Exponential()

@inline MeasureBase.logdensity_def(::Gamma{()}, x::Real) = x == Inf ? oftype(float(x), -Inf) : -_pos(x)
@inline MeasureBase.logdensity_def(::Gamma{()}, x) = -_pos(x)
@inline MeasureBase.basemeasure(::Gamma{()}) = LebesgueBase()
Base.rand(rng::AbstractRNG, T::Type, ::Gamma{()}) = rand(rng, T, Exponential())

@kwstruct Gamma(k)

Gamma(k) = Gamma((k = k,))

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k,)}) = _dist_rand(rng, T, Dists.Gamma(d.k))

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

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :σ)}) = rand(rng, T, proxy(d))

@kwstruct Gamma(k, λ)

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :λ)}) = rand(rng, T, proxy(d))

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

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :logσ)}) =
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

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :logλ)}) =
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

function Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:μ, :ϕ)})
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
MeasureBase.invsmf(::Gamma{()}, p) = invsmf(MeasureBase.StdExponential(), p)
MeasureBase.invcsmf(::Gamma{()}, q) = MeasureBase.invcsmf(MeasureBase.StdExponential(), q)

function MeasureBase.smf(d::Gamma{(:k,)}, x::Real)
    T = float(promote_type(typeof(d.k), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    StatsFuns.gammacdf(d.k, one(d.k), x)
end
function MeasureBase.csmf(d::Gamma{(:k,)}, x::Real)
    T = float(promote_type(typeof(d.k), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    StatsFuns.gammaccdf(d.k, one(d.k), x)
end
MeasureBase.invsmf(d::Gamma{(:k,)}, p::Real) = StatsFuns.gammainvcdf(d.k, one(d.k), p)
MeasureBase.invcsmf(d::Gamma{(:k,)}, q::Real) = StatsFuns.gammainvccdf(d.k, one(d.k), q)

function MeasureBase.smf(d::Gamma{(:μ, :ϕ)}, x::Real)
    T = float(promote_type(typeof(d.μ), typeof(d.ϕ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    StatsFuns.gammacdf(inv(d.ϕ), d.μ * d.ϕ, x)
end
function MeasureBase.csmf(d::Gamma{(:μ, :ϕ)}, x::Real)
    T = float(promote_type(typeof(d.μ), typeof(d.ϕ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    StatsFuns.gammaccdf(inv(d.ϕ), d.μ * d.ϕ, x)
end
MeasureBase.invsmf(d::Gamma{(:μ, :ϕ)}, p::Real) = StatsFuns.gammainvcdf(inv(d.ϕ), d.μ * d.ϕ, p)
MeasureBase.invcsmf(d::Gamma{(:μ, :ϕ)}, q::Real) = StatsFuns.gammainvccdf(inv(d.ϕ), d.μ * d.ϕ, q)

distproxy(d::Gamma{(:k,)}) = Dists.Gamma(d.k, one(d.k))
distproxy(d::Gamma{(:k, :σ)}) = Dists.Gamma(d.k, d.σ)
distproxy(d::Gamma{(:k, :λ)}) = Dists.Gamma(d.k, inv(d.λ))
distproxy(d::Gamma{(:k, :logσ)}) = Dists.Gamma(d.k, exp(d.logσ))
distproxy(d::Gamma{(:k, :logλ)}) = Dists.Gamma(d.k, exp(-d.logλ))
distproxy(d::Gamma{(:μ, :ϕ)}) = Dists.Gamma(inv(d.ϕ), d.μ * d.ϕ)

MeasureBase.preferred_stdmeasure(::Type{<:Gamma}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, ::Gamma{()}, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, Exponential(), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::Gamma{()}, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, Exponential(), l)

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:k,)}, x)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(d.k, one(d.k); check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Gamma{(:k,)}, l)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(d.k, one(d.k); check_args = false),
        l,
    )
end

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::Gamma{(:μ, :ϕ)},
    x,
)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(inv(d.ϕ), d.μ * d.ϕ; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Gamma{(:μ, :ϕ)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.Gamma(inv(d.ϕ), d.μ * d.ϕ; check_args = false),
        l,
    )
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Gamma, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Gamma, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
