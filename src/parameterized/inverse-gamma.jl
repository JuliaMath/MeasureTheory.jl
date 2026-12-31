
# InverseGamma distribution

export InverseGamma

@parameterized InverseGamma(k, σ)

@doc """
    InverseGamma()
    InverseGamma(k)
    InverseGamma(k, σ)
    InverseGamma(; kwargs...)

Inverse-gamma distribution on `(0, ∞)` (`1 / X ~ Gamma(k = k, λ = σ)`) supporting:

- `InverseGamma()`: standard `InverseGamma(k = 1, σ = 1)`
- `InverseGamma(k)` / `InverseGamma(k = k)`: shape `k > 0`, unit scale `σ = 1`
- `InverseGamma(k, σ)` / `InverseGamma(k = k, σ = σ)`: shape `k > 0` and scale `σ > 0`
  (mean `σ / (k - 1)` for `k > 1`, log-density `k * log(σ) - loggamma(k) - (k + 1) * log(x) - σ / x`)
- `InverseGamma(k = k, λ = λ)`: shape `k > 0` and inverse-scale `λ = 1/σ > 0`
- `InverseGamma(k = k, logσ = logσ)` and `InverseGamma(k = k, logλ = logλ)`
- `InverseGamma(μ = μ, ϕ = ϕ)`: mean `μ > 0` and squared CV `ϕ = Var(X) / μ² > 0`
  (`k = 2 + 1/ϕ`, `σ = μ * (1 + 1/ϕ)`)
- Legacy `InverseGamma(shape = ...)` / `InverseGamma(shape = ..., σ = ...)`

Keyword aliases: `α` / `alpha` → `k`, `scale` / `β` / `beta` / `θ` / `theta` → `σ`, `rate` → `λ`.
""" InverseGamma

@kwstruct InverseGamma()
@kwstruct InverseGamma(k)
@kwstruct InverseGamma(k, σ)
@kwstruct InverseGamma(k, λ)
@kwstruct InverseGamma(k, logσ)
@kwstruct InverseGamma(k, logλ)
@kwstruct InverseGamma(μ, ϕ)

# Backwards-compatible `shape` parameterizations
@kwstruct InverseGamma(shape)
@kwstruct InverseGamma(shape, σ)

@kwalias InverseGamma [
    α     => k
    alpha => k
    scale => σ
    β     => σ
    beta  => σ
    θ     => σ
    theta => σ
    rate  => λ
]

InverseGamma(k) = InverseGamma((k = k,))

MeasureBase.mspace_flatsize(::Type{<:InverseGamma}) = ()
MeasureBase.mspace_elsize(::InverseGamma) = ()
MeasureBase.massof(::InverseGamma) = static(1.0)
MeasureBase.insupportof(::InverseGamma, x) = _ispos_real(x)

@inline MeasureBase.basemeasure(::InverseGamma{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(::InverseGamma{()}, x)
    x isa Real && x == Inf && return oftype(float(x), -Inf)
    _x = _pos(x)
    return -2 * log(_x) - inv(_x)
end

Base.rand(rng::AbstractRNG, ::Type{T}, ::InverseGamma{()}) where {T} = inv(randexp(rng, T))

@inline function MeasureBase.basemeasure(μ::InverseGamma{(:k,)})
    weightedmeasure(-loggamma(μ.k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(μ::InverseGamma{(:k,)}, x)
    α = μ.k
    x isa Real && x == Inf && return oftype(float(α * x), -Inf)
    _x = _pos(x)
    return -(α + 1) * log(_x) - inv(_x)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::InverseGamma{(:k,)}) where {T}
    return _rand_invgamma(rng, T, μ.k, one(μ.k))
end

MeasureBase.proxy(d::InverseGamma{(:k, :σ)}) = affine((σ = d.σ,), InverseGamma((k = d.k,)))
@useproxy InverseGamma{(:k, :σ)}

MeasureBase.proxy(d::InverseGamma{(:k, :λ)}) = affine((λ = d.λ,), InverseGamma((k = d.k,)))
@useproxy InverseGamma{(:k, :λ)}

MeasureBase.proxy(d::InverseGamma{(:k, :logσ)}) =
    affine((σ = exp(d.logσ),), InverseGamma((k = d.k,)))

@inline function MeasureBase.basemeasure(d::InverseGamma{(:k, :logσ)})
    weightedmeasure(d.k * d.logσ - loggamma(d.k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::InverseGamma{(:k, :logσ)}, x)
    x isa Real && x == Inf && return oftype(float(d.k * d.logσ * x), -Inf)
    _x = _pos(x)
    return -(d.k + 1) * log(_x) - _mul_nonneg_rate(inv(_x), exp(d.logσ))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseGamma{(:k, :logσ)}) where {T} =
    rand(rng, T, InverseGamma((k = d.k,))) * exp(d.logσ)

MeasureBase.proxy(d::InverseGamma{(:k, :logλ)}) =
    affine((λ = exp(d.logλ),), InverseGamma((k = d.k,)))

@inline function MeasureBase.basemeasure(d::InverseGamma{(:k, :logλ)})
    weightedmeasure(-d.k * d.logλ - loggamma(d.k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::InverseGamma{(:k, :logλ)}, x)
    x isa Real && x == Inf && return oftype(float(d.k * d.logλ * x), -Inf)
    _x = _pos(x)
    return -(d.k + 1) * log(_x) - _mul_nonneg_rate(inv(_x), exp(-d.logλ))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseGamma{(:k, :logλ)}) where {T} =
    rand(rng, T, InverseGamma((k = d.k,))) * exp(-d.logλ)

for M_iglog in (InverseGamma{(:k, :logσ)}, InverseGamma{(:k, :logλ)})
    @eval begin
        @inline MeasureBase.smf(d::$M_iglog, x) = smf(proxy(d), x)
        @inline MeasureBase.csmf(d::$M_iglog, x) = MeasureBase.csmf(proxy(d), x)
        @inline MeasureBase.logsmf(d::$M_iglog, x) = MeasureBase.logsmf(proxy(d), x)
        @inline MeasureBase.logcsmf(d::$M_iglog, x) = MeasureBase.logcsmf(proxy(d), x)
        @inline MeasureBase.invsmf(d::$M_iglog, p) = invsmf(proxy(d), p)
        @inline MeasureBase.invcsmf(d::$M_iglog, q) = MeasureBase.invcsmf(proxy(d), q)
        @inline MeasureBase.invlogsmf(d::$M_iglog, lp) = MeasureBase.invlogsmf(proxy(d), lp)
        @inline MeasureBase.invlogcsmf(d::$M_iglog, lq) = MeasureBase.invlogcsmf(proxy(d), lq)
    end
end

# Mean μ > 0 and squared CV ϕ = Var(X) / μ² > 0: k = 2 + 1/ϕ, σ = μ * (1 + 1/ϕ)
@inline function _invgamma_k_sigma(d::InverseGamma{(:μ, :ϕ)})
    invϕ = inv(d.ϕ)
    return (2 + invϕ, d.μ * (1 + invϕ))
end

@inline function MeasureBase.basemeasure(d::InverseGamma{(:μ, :ϕ)})
    (k, σ) = _invgamma_k_sigma(d)
    weightedmeasure(k * log(σ) - loggamma(k), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::InverseGamma{(:μ, :ϕ)}, x)
    (k, σ) = _invgamma_k_sigma(d)
    x isa Real && x == Inf && return oftype(float(k * σ * x), -Inf)
    _x = _pos(x)
    return -(k + 1) * log(_x) - σ / _x
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseGamma{(:μ, :ϕ)}) where {T}
    (k, σ) = _invgamma_k_sigma(d)
    return _rand_invgamma(rng, T, k, σ)
end

# Legacy `shape` proxy forwarding
MeasureBase.proxy(d::InverseGamma{(:shape,)}) = InverseGamma((k = d.shape,))
@useproxy InverseGamma{(:shape,)}

MeasureBase.proxy(d::InverseGamma{(:shape, :σ)}) = InverseGamma((k = d.shape, σ = d.σ))
@useproxy InverseGamma{(:shape, :σ)}

Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseGamma) where {T} = rand(rng, T, proxy(d))

@inline _invgamma_shape_scale(::InverseGamma{()}) = (1.0, 1.0)
@inline _invgamma_shape_scale(d::InverseGamma{(:k,)}) = (d.k, one(d.k))
@inline _invgamma_shape_scale(d::InverseGamma{(:k, :σ)}) = (d.k, d.σ)
@inline _invgamma_shape_scale(d::InverseGamma{(:k, :λ)}) = (d.k, inv(d.λ))
@inline _invgamma_shape_scale(d::InverseGamma{(:k, :logσ)}) = (d.k, exp(d.logσ))
@inline _invgamma_shape_scale(d::InverseGamma{(:k, :logλ)}) = (d.k, exp(-d.logλ))
@inline _invgamma_shape_scale(d::InverseGamma{(:μ, :ϕ)}) = _invgamma_k_sigma(d)
@inline _invgamma_shape_scale(d::InverseGamma{(:shape,)}) = (d.shape, one(d.shape))
@inline _invgamma_shape_scale(d::InverseGamma{(:shape, :σ)}) = (d.shape, d.σ)

function Statistics.mean(d::InverseGamma)
    (k, σ) = _invgamma_shape_scale(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    return k > one(k) ? σ / (k - one(k)) : T(Inf)
end
Statistics.mean(d::InverseGamma{(:μ, :ϕ)}) = float(d.μ)

function Statistics.var(d::InverseGamma)
    (k, σ) = _invgamma_shape_scale(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    fk, fσ = T(k), T(σ)
    return fk > 2 ? fσ^2 / ((fk - one(T))^2 * (fk - 2)) : T(Inf)
end
Statistics.var(d::InverseGamma{(:μ, :ϕ)}) = float(d.ϕ * d.μ^2)
Statistics.std(d::InverseGamma) = sqrt(var(d))

for M_ig in (InverseGamma{()}, InverseGamma{(:k,)}, InverseGamma{(:μ, :ϕ)})
    @eval begin
        function MeasureBase.smf(d::$M_ig, x::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
            isnan(x) && return T(NaN)
            _primal_val(x) <= 0 && return zero(T)
            isinf(_primal_val(x)) && return one(T)
            return convert(T, _gamma_csmf(k, one(k), σ / x))
        end

        function MeasureBase.csmf(d::$M_ig, x::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
            isnan(x) && return T(NaN)
            _primal_val(x) <= 0 && return one(T)
            isinf(_primal_val(x)) && return zero(T)
            return convert(T, _gamma_smf(k, one(k), σ / x))
        end

        function MeasureBase.logsmf(d::$M_ig, x::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
            isnan(x) && return T(NaN)
            _primal_val(x) <= 0 && return T(-Inf)
            isinf(_primal_val(x)) && return zero(T)
            return convert(T, _gamma_logcsmf(k, one(k), σ / x))
        end

        function MeasureBase.logcsmf(d::$M_ig, x::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
            isnan(x) && return T(NaN)
            _primal_val(x) <= 0 && return zero(T)
            isinf(_primal_val(x)) && return T(-Inf)
            return convert(T, _gamma_logsmf(k, one(k), σ / x))
        end

        function MeasureBase.invsmf(d::$M_ig, p::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(p)))
            (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
            iszero(_primal_val(p)) && return zero(T)
            isone(_primal_val(p)) && return T(Inf)
            return convert(T, σ / _gamma_invcsmf(k, one(k), p))
        end

        function MeasureBase.invcsmf(d::$M_ig, q::Real)
            (k, σ) = _invgamma_shape_scale(d)
            T = float(promote_type(typeof(k), typeof(σ), typeof(q)))
            (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
            iszero(_primal_val(q)) && return T(Inf)
            isone(_primal_val(q)) && return zero(T)
            return convert(T, σ / _gamma_invsmf(k, one(k), q))
        end
    end
end

MeasureBase.preferred_stdmeasure(::Type{<:InverseGamma}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::InverseGamma,
    x,
)
    (k, σ) = _invgamma_shape_scale(d)
    return MeasureBase._nan_outside(d, x, _invgamma_to_stdlogistic(k, σ, x))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::InverseGamma,
    l,
)
    (k, σ) = _invgamma_shape_scale(d)
    return _invgamma_from_stdlogistic(k, σ, l)
end
