# Sufficient statistics and conjugate posterior / predictive rules

export suffstat, iid_suffstat, insert, delete, n_obs
export BetaAlphaSuffStat, BetaBetaSuffStat, NormalSuffStat, CategoricalSuffStat
export BernoulliSuffStat, PoissonSuffStat
export vocabulary_size, logpredictive, log_dirichlet_multinomial

"""
    insert(stat::AbstractSuffStat, x)

Return an updated sufficient statistic incorporating one additional observation `x`.
"""
function insert(stat::AbstractSuffStat, x)
    throw(MethodError(insert, (stat, x)))
end

"""
    delete(stat::AbstractSuffStat, x)

Return an updated sufficient statistic after removing observation `x` (dowel /
cavity update for collapsed Gibbs sampling).
"""
function delete(stat::AbstractSuffStat, x)
    throw(MethodError(delete, (stat, x)))
end

"""
    n_obs(stat::AbstractSuffStat) -> Int

Return the number of observations summarized in `stat`.
"""
function n_obs(stat::AbstractSuffStat)
    throw(MethodError(n_obs, (stat,)))
end

"""
    suffstat(d::IID[, x])
    suffstat(sb::StickBreaking, sticks)

Construct an empty sufficient statistic for `d`, or summarize observations `x`
into a sufficient statistic compatible with `logdensityof(d, s)` and conjugate
conditioning `prior | s`.
"""
suffstat(d::IID) = iid_suffstat(d.parent)
suffstat(d::IID, x::AbstractVector) = iid_suffstat(d.parent, x)
suffstat(d::ComposedFunction{typeof(iid),F}) where {F} = iid_suffstat(d.inner)
suffstat(d::ComposedFunction{typeof(iid),F}, x::AbstractVector) where {F} =
    iid_suffstat(d.inner, x)

"""
    is_compatible_suffstat(μ::AbstractMeasure, s::AbstractSuffStat) -> Bool

Return `true` if `s` is a valid sufficient statistic for observations from `μ`.
"""
is_compatible_suffstat(::AbstractMeasure, ::AbstractSuffStat) = false

@inline function MeasureBase.insupportof(d::IID, s::AbstractSuffStat)
    return is_compatible_suffstat(d.parent, s)
end

@inline function MeasureBase.logdensity_def(
    d::IID{<:MeasureBase.WeightedMeasure},
    s::AbstractSuffStat,
)
    lw = Static.dynamic(d.parent.logweight)
    T = float(typeof(lw))
    return T(n_obs(s)) * T(lw)
end

@inline function MeasureBase.logdensity_def(
    ::IID{<:AffinePushfwd{N,<:MeasureBase.PrimitiveMeasure}},
    ::AbstractSuffStat,
) where {N}
    return 0.0
end

###############################################################################
# Beta(α = α) and Beta(β = β) sufficient statistics & Gamma conjugacy

"""
    BetaAlphaSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, ∑logx)` for `iid(Beta(α = α))` unit power-law draws.
Conjugate with `Gamma(k, λ)` and `Gamma(k, σ)` priors on `α` via `prior | stat`.
"""
struct BetaAlphaSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    ∑logx::T
end

BetaAlphaSuffStat{T}() where {T<:Real} = BetaAlphaSuffStat{T}(0, zero(T))
BetaAlphaSuffStat() = BetaAlphaSuffStat{Float64}()

Base.isempty(s::BetaAlphaSuffStat) = s.n == 0
n_obs(s::BetaAlphaSuffStat) = s.n
Base.:(==)(a::BetaAlphaSuffStat, b::BetaAlphaSuffStat) = a.n == b.n && a.∑logx == b.∑logx

function insert(s::BetaAlphaSuffStat{S}, x::X) where {S,X<:Real}
    T = float(promote_type(S, X))
    return BetaAlphaSuffStat{T}(s.n + 1, T(s.∑logx) + log(T(x)))
end

function delete(s::BetaAlphaSuffStat{S}, x::X) where {S,X<:Real}
    s.n ≥ 1 || throw(ArgumentError("Cannot delete from empty BetaAlphaSuffStat"))
    T = float(promote_type(S, X))
    s.n == 1 && return BetaAlphaSuffStat{T}()
    return BetaAlphaSuffStat{T}(s.n - 1, min(zero(T), T(s.∑logx) - log(T(x))))
end

function Base.merge(s1::BetaAlphaSuffStat{S1}, s2::BetaAlphaSuffStat{S2}) where {S1,S2}
    T = float(promote_type(S1, S2))
    return BetaAlphaSuffStat{T}(s1.n + s2.n, T(s1.∑logx) + T(s2.∑logx))
end

@inline check_suffstat(::IID{<:Beta{(:α,)}}) = HasSuffStat()
is_compatible_suffstat(::Beta{(:α,)}, s::BetaAlphaSuffStat) = s.n ≥ 0 && s.∑logx ≤ 0
is_compatible_suffstat(::MeasureBase.WeightedMeasure, ::BetaAlphaSuffStat) = true
is_compatible_suffstat(::LebesgueBase, ::BetaAlphaSuffStat) = true

"""
    iid_suffstat(μ[, x])

Return an empty sufficient statistic for i.i.d. draws from `μ`, or summarize a
vector of observations `x` for `μ`.
"""
iid_suffstat(::Beta{(:α,)}) = BetaAlphaSuffStat()
iid_suffstat(::Type{<:Beta{(:α,)}}) = BetaAlphaSuffStat()

function iid_suffstat(::Beta{(:α,)}, x::AbstractVector{<:Real})
    lp = float(logprod(x))
    return BetaAlphaSuffStat{typeof(lp)}(length(x), lp)
end

@inline function MeasureBase.logdensity_def(d::IID{<:Beta{(:α,)}}, s::BetaAlphaSuffStat)
    return _mul_logp(d.parent.α - 1, s.∑logx)
end

function MeasureBase.condition(d::Gamma{(:k, :λ)}, s::BetaAlphaSuffStat)
    return Gamma(k = d.k + s.n, λ = d.λ - s.∑logx)
end

function MeasureBase.condition(d::Gamma{(:k, :σ)}, s::BetaAlphaSuffStat)
    return Gamma(k = d.k + s.n, σ = inv(inv(d.σ) - s.∑logx))
end

"""
    BetaBetaSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, ∑log1mx)` for `iid(Beta(β = β))` draws. Conjugate with
`Gamma(k, λ)` and `Gamma(k, σ)` priors on `β` via `prior | stat`.
"""
struct BetaBetaSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    ∑log1mx::T
end

BetaBetaSuffStat{T}() where {T<:Real} = BetaBetaSuffStat{T}(0, zero(T))
BetaBetaSuffStat() = BetaBetaSuffStat{Float64}()

Base.isempty(s::BetaBetaSuffStat) = s.n == 0
n_obs(s::BetaBetaSuffStat) = s.n
Base.:(==)(a::BetaBetaSuffStat, b::BetaBetaSuffStat) = a.n == b.n && a.∑log1mx == b.∑log1mx

function insert(s::BetaBetaSuffStat{S}, x::X) where {S,X<:Real}
    T = float(promote_type(S, X))
    return BetaBetaSuffStat{T}(s.n + 1, T(s.∑log1mx) + log1p(-T(x)))
end

function delete(s::BetaBetaSuffStat{S}, x::X) where {S,X<:Real}
    s.n ≥ 1 || throw(ArgumentError("Cannot delete from empty BetaBetaSuffStat"))
    T = float(promote_type(S, X))
    s.n == 1 && return BetaBetaSuffStat{T}()
    return BetaBetaSuffStat{T}(s.n - 1, min(zero(T), T(s.∑log1mx) - log1p(-T(x))))
end

function Base.merge(s1::BetaBetaSuffStat{S1}, s2::BetaBetaSuffStat{S2}) where {S1,S2}
    T = float(promote_type(S1, S2))
    return BetaBetaSuffStat{T}(s1.n + s2.n, T(s1.∑log1mx) + T(s2.∑log1mx))
end

@inline check_suffstat(::IID{<:Beta{(:β,)}}) = HasSuffStat()
is_compatible_suffstat(::Beta{(:β,)}, s::BetaBetaSuffStat) = s.n ≥ 0 && s.∑log1mx ≤ 0
is_compatible_suffstat(::MeasureBase.WeightedMeasure, ::BetaBetaSuffStat) = true
is_compatible_suffstat(::LebesgueBase, ::BetaBetaSuffStat) = true

iid_suffstat(::Beta{(:β,)}) = BetaBetaSuffStat()
iid_suffstat(::Type{<:Beta{(:β,)}}) = BetaBetaSuffStat()

function iid_suffstat(::Beta{(:β,)}, x::AbstractVector{<:Real})
    isempty(x) && return BetaBetaSuffStat{float(eltype(x))}()
    lp = float(logprod(one(eltype(x)) - xj for xj in x))
    return BetaBetaSuffStat{typeof(lp)}(length(x), lp)
end

@inline function MeasureBase.logdensity_def(d::IID{<:Beta{(:β,)}}, s::BetaBetaSuffStat)
    return _mul_logp(d.parent.β - 1, s.∑log1mx)
end

function MeasureBase.condition(d::Gamma{(:k, :λ)}, s::BetaBetaSuffStat)
    return Gamma(k = d.k + s.n, λ = d.λ - s.∑log1mx)
end

function MeasureBase.condition(d::Gamma{(:k, :σ)}, s::BetaBetaSuffStat)
    return Gamma(k = d.k + s.n, σ = inv(inv(d.σ) - s.∑log1mx))
end

###############################################################################
# BernoulliSuffStat & Beta conjugacy

"""
    BernoulliSuffStat <: AbstractSuffStat

Sufficient statistic `(n, k)` for `iid(Bernoulli(...))`, with `k` successes in `n`
observations. Conjugate with every form of [`Beta`](@ref) via `prior | stat`, and
`post ▷ Bernoulli` is the predictive distribution.
"""
struct BernoulliSuffStat <: AbstractSuffStat
    n::Int
    k::Int
end

BernoulliSuffStat() = BernoulliSuffStat(0, 0)

Base.isempty(s::BernoulliSuffStat) = s.n == 0
n_obs(s::BernoulliSuffStat) = s.n

@inline function _bernoulli_count(x)
    insupportof(Bernoulli(), x) ||
        throw(ArgumentError("Bernoulli observations must be 0 or 1, not $x"))
    return Int(x == true)
end

insert(s::BernoulliSuffStat, x::Real) = BernoulliSuffStat(s.n + 1, s.k + _bernoulli_count(x))

function delete(s::BernoulliSuffStat, x::Real)
    t = BernoulliSuffStat(s.n - 1, s.k - _bernoulli_count(x))
    0 ≤ t.k ≤ t.n || throw(ArgumentError("Cannot delete $x, because it isn't in $s"))
    return t
end

Base.merge(s1::BernoulliSuffStat, s2::BernoulliSuffStat) =
    BernoulliSuffStat(s1.n + s2.n, s1.k + s2.k)

@inline check_suffstat(::IID{<:Bernoulli}) = HasSuffStat()
is_compatible_suffstat(::Bernoulli, s::BernoulliSuffStat) = 0 ≤ s.k ≤ s.n
is_compatible_suffstat(::CountingBase, ::BernoulliSuffStat) = true

iid_suffstat(::Union{Bernoulli,Type{<:Bernoulli}}) = BernoulliSuffStat()
iid_suffstat(::Union{Bernoulli,Type{<:Bernoulli}}, x::AbstractVector) =
    BernoulliSuffStat(length(x), sum(_bernoulli_count, x; init = 0))

# Counting is faster than adding up the terms
function _iid_logdensity_def(::HasSuffStat, d::IID{<:Bernoulli}, x::AbstractVector)
    ones = zeros = 0
    for xj in x
        ones += xj == true
        zeros += xj == false
    end
    ones + zeros == length(x) || return oftype(float(logdensity_def(d.parent, true)), -Inf)
    return logdensity_def(d, BernoulliSuffStat(length(x), ones))
end

function MeasureBase.logdensity_def(d::IID{<:Bernoulli}, s::BernoulliSuffStat)
    return _mul_logp(s.k, logdensity_def(d.parent, true)) +
           _mul_logp(s.n - s.k, logdensity_def(d.parent, false))
end

function MeasureBase.condition(prior::Beta, s::BernoulliSuffStat)
    (α, β) = _beta_ab(prior)
    return Beta(α + s.k, β + (s.n - s.k))
end

function MeasureBase.mbind(::Type{Bernoulli}, d::Beta)
    (α, β) = _beta_ab(d)
    return Bernoulli(α / (α + β))
end

###############################################################################
# PoissonSuffStat & Gamma conjugacy

"""
    PoissonSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, ∑x, ∑logx!)` for `iid(Poisson(...))`. Conjugate with every
form of [`Gamma`](@ref) via `prior | stat`, and `post ▷ Poisson` is the predictive
distribution, a [`NegativeBinomial`](@ref).
"""
struct PoissonSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    ∑x::T
    ∑logfact::T
end

PoissonSuffStat{T}() where {T<:Real} = PoissonSuffStat{T}(0, zero(T), zero(T))
PoissonSuffStat() = PoissonSuffStat{Float64}()

Base.isempty(s::PoissonSuffStat) = s.n == 0
n_obs(s::PoissonSuffStat) = s.n

@inline function _check_poisson_obs(x)
    insupportof(Poisson(), x) ||
        throw(ArgumentError("Poisson observations must be non-negative integers, not $x"))
    return x
end

function insert(s::PoissonSuffStat{S}, x::X) where {S,X<:Real}
    T = float(promote_type(S, X))
    xt = T(_check_poisson_obs(x))
    return PoissonSuffStat{T}(s.n + 1, T(s.∑x) + xt, T(s.∑logfact) + loggamma(_succ(xt)))
end

function delete(s::PoissonSuffStat{S}, x::X) where {S,X<:Real}
    T = float(promote_type(S, X))
    xt = T(_check_poisson_obs(x))
    s.n ≥ 1 && xt ≤ s.∑x || throw(ArgumentError("Cannot delete $x, because it isn't in $s"))
    s.n == 1 && return PoissonSuffStat{T}()
    return PoissonSuffStat{T}(
        s.n - 1,
        T(s.∑x) - xt,
        max(zero(T), T(s.∑logfact) - loggamma(_succ(xt))),
    )
end

function Base.merge(s1::PoissonSuffStat{S1}, s2::PoissonSuffStat{S2}) where {S1,S2}
    T = float(promote_type(S1, S2))
    return PoissonSuffStat{T}(
        s1.n + s2.n,
        T(s1.∑x) + T(s2.∑x),
        T(s1.∑logfact) + T(s2.∑logfact),
    )
end

# There's no `check_suffstat` method, because data is evaluated one by one: `∑x` and `∑logx!` are
# large and nearly cancel, so using them isn't as accurate, and it's hardly faster.
is_compatible_suffstat(::Poisson, s::PoissonSuffStat) = s.n ≥ 0 && s.∑x ≥ 0
is_compatible_suffstat(::Union{CountingBase,Counting}, ::PoissonSuffStat) = true
@inline MeasureBase.logdensity_def(::IID{<:Counting}, ::PoissonSuffStat) = 0.0

iid_suffstat(::Union{Poisson,Type{<:Poisson}}) = PoissonSuffStat()

function iid_suffstat(::Union{Poisson,Type{<:Poisson}}, x::AbstractVector{X}) where {X}
    foreach(_check_poisson_obs, x)
    # The sums can be much larger than the data
    T = isconcretetype(X) ? promote_type(Float64, X) : mapreduce(typeof, promote_type, x; init = Float64)
    return PoissonSuffStat{T}(
        length(x),
        sum(T, x; init = zero(T)),
        sum(xj -> loggamma(_succ(T(xj))), x; init = zero(T)),
    )
end

# `n` times the mean, minus `∑x` times its log
@inline _poisson_cost(::Poisson{()}, s) = s.n
@inline _poisson_cost(d::Poisson{(:λ,)}, s) = s.n * d.λ - _xlogy(s.∑x, d.λ)
@inline _poisson_cost(d::Poisson{(:logλ,)}, s) = s.n * exp(d.logλ) - _mul_logp(s.∑x, d.logλ)

function MeasureBase.logdensity_def(d::IID{<:Poisson}, s::PoissonSuffStat)
    return -_poisson_cost(d.parent, s) - s.∑logfact
end

@inline _gamma_k_rate(::Gamma{()}) = (1.0, 1.0)
@inline _gamma_k_rate(d::Gamma{(:k,)}) = (d.k, one(d.k))
@inline _gamma_k_rate(d::Gamma{(:k, :λ)}) = (d.k, d.λ)
@inline _gamma_k_rate(d::Gamma{(:k, :σ)}) = (d.k, inv(d.σ))
@inline _gamma_k_rate(d::Gamma{(:k, :logλ)}) = (d.k, exp(d.logλ))
@inline _gamma_k_rate(d::Gamma{(:k, :logσ)}) = (d.k, exp(-d.logσ))
@inline _gamma_k_rate(d::Gamma{(:μ, :ϕ)}) = (inv(d.ϕ), inv(d.μ * d.ϕ))

function MeasureBase.condition(prior::Gamma, s::PoissonSuffStat)
    (k, λ) = _gamma_k_rate(prior)
    return Gamma(k = k + s.∑x, λ = λ + s.n)
end

function MeasureBase.condition(prior::Gamma{(:k, :σ)}, s::PoissonSuffStat)
    return Gamma(k = prior.k + s.∑x, σ = prior.σ / (1 + s.n * prior.σ))
end

function MeasureBase.mbind(::Type{Poisson}, d::Gamma)
    (k, λ) = _gamma_k_rate(d)
    return NegativeBinomial(k, inv(1 + λ))
end

###############################################################################
# NormalSuffStat (Welford online algorithm) & NormalInvChiSq conjugacy

"""
    NormalSuffStat{T<:Real} <: AbstractSuffStat

Numerically stable Welford sufficient statistic `(n, x̄, ∑Δx²)` for `iid(Normal(...))`
across all `Normal` parameterizations. Supports online [`insert`](@ref),
[`delete`](@ref), `merge`, `mean`, `var`, `std`, and conjugate `|` updates on
[`NormalInvChiSq`](@ref) as well as the improper Jeffreys prior
`productmeasure((μ = Lebesgue(), σ = ScaleFree()))`.
"""
struct NormalSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    x̄::T
    ∑Δx²::T

    function NormalSuffStat{T}(n::Int, x̄::T, ∑Δx²::T) where {T<:Real}
        n ≥ 0 || throw(ArgumentError("NormalSuffStat n must be non-negative"))
        ∑Δx² ≥ zero(T) || throw(ArgumentError("NormalSuffStat ∑Δx² must be non-negative"))
        return new{T}(n, x̄, ∑Δx²)
    end
end

NormalSuffStat(n::Int, x̄::T, ∑Δx²::T) where {T<:Real} = NormalSuffStat{T}(n, x̄, ∑Δx²)
function NormalSuffStat(n::Int, x̄::Real, ∑Δx²::Real)
    a, b = promote(float(x̄), float(∑Δx²))
    return NormalSuffStat(n, a, b)
end
NormalSuffStat{T}() where {T<:Real} = NormalSuffStat{T}(0, zero(T), zero(T))
NormalSuffStat() = NormalSuffStat{Float64}()

Base.isempty(s::NormalSuffStat) = s.n == 0
n_obs(s::NormalSuffStat) = s.n
Base.:(==)(a::NormalSuffStat, b::NormalSuffStat) =
    a.n == b.n && a.x̄ == b.x̄ && a.∑Δx² == b.∑Δx²

Statistics.mean(s::NormalSuffStat) = s.x̄
function Statistics.var(s::NormalSuffStat; corrected::Bool = true, mean = nothing)
    mean_corr = isnothing(mean) ? zero(s.x̄) : (mean - s.x̄)^2
    v = (s.n > 0 ? s.∑Δx² / s.n : zero(s.∑Δx²)) + mean_corr
    return corrected ? v * (s.n / (s.n - 1)) : v
end
Statistics.std(s::NormalSuffStat; kwargs...) = sqrt(var(s; kwargs...))

function insert(s::NormalSuffStat{S}, x::X) where {S<:Real,X<:Real}
    T = float(promote_type(S, X))
    xt = convert(T, x)
    s_x̄ = convert(T, s.x̄)
    s_ss = convert(T, s.∑Δx²)
    n = s.n + 1
    δ = xt - s_x̄
    x̄ = s_x̄ + δ / n
    ∑Δx² = s_ss + δ * (xt - x̄)
    return NormalSuffStat{T}(n, x̄, ∑Δx²)
end

function delete(s::NormalSuffStat{S}, x::X) where {S<:Real,X<:Real}
    s.n ≥ 1 || throw(ArgumentError("Cannot delete from empty NormalSuffStat"))
    T = float(promote_type(S, X))
    xt = convert(T, x)
    s_x̄ = convert(T, s.x̄)
    s_ss = convert(T, s.∑Δx²)
    n = s.n - 1
    if n == 0
        return NormalSuffStat{T}()
    elseif n == 1
        rem_x = 2 * s_x̄ - xt
        return NormalSuffStat{T}(1, rem_x, zero(T))
    else
        x̄ = (s_x̄ * s.n - xt) / n
        ∑Δx² = max(s_ss - (xt - s_x̄) * (xt - x̄), zero(T))
        return NormalSuffStat{T}(n, x̄, ∑Δx²)
    end
end

function Base.merge(s1::NormalSuffStat{S1}, s2::NormalSuffStat{S2}) where {S1,S2}
    T = float(promote_type(S1, S2))
    iszero(s1.n) && return NormalSuffStat{T}(s2.n, T(s2.x̄), T(s2.∑Δx²))
    iszero(s2.n) && return NormalSuffStat{T}(s1.n, T(s1.x̄), T(s1.∑Δx²))
    n = s1.n + s2.n
    δ = T(s2.x̄) - T(s1.x̄)
    x̄ = T(s1.x̄) + (s2.n * δ) / n
    ∑Δx² = T(s1.∑Δx²) + T(s2.∑Δx²) + (δ^2 * s1.n * s2.n) / n
    return NormalSuffStat{T}(n, x̄, ∑Δx²)
end

@inline check_suffstat(::IID{<:Normal}) = HasSuffStat()
is_compatible_suffstat(::Normal, s::NormalSuffStat) =
    s.n ≥ 0 && isfinite(s.x̄) && isfinite(s.∑Δx²) && s.∑Δx² ≥ 0
is_compatible_suffstat(::AffinePushfwd, ::NormalSuffStat) = true
is_compatible_suffstat(::MeasureBase.WeightedMeasure, ::NormalSuffStat) = true
is_compatible_suffstat(::LebesgueBase, ::NormalSuffStat) = true

iid_suffstat(::Type{<:Normal}) = NormalSuffStat()
iid_suffstat(::Normal) = NormalSuffStat()

function iid_suffstat(::Type{<:Normal}, x::AbstractVector{<:Real})
    isempty(x) && return NormalSuffStat{float(eltype(x))}()
    n = length(x)
    x̄ = float(mean(x))
    ∑Δx² = sum(xⱼ -> (xⱼ - x̄)^2, x)
    return NormalSuffStat(n, x̄, ∑Δx²)
end

iid_suffstat(::Normal, x::AbstractVector{<:Real}) = iid_suffstat(Normal, x)

# Note: Normal{(:σ²,)}, Normal{(:μ, :σ²)}, Normal{(:τ,)}, Normal{(:μ, :τ)}, and
# Normal{(:μ, :logσ)} carry `-0.5 * log2π` in `basemeasure`, whereas `Normal{()}`
# and the `AFFINEPARS` parameterizations carry `-0.5 * log2π` in `logdensity_def`.
@inline _normal_log2pi_in_base(::Normal{(:σ²,)}) = true
@inline _normal_log2pi_in_base(::Normal{(:μ, :σ²)}) = true
@inline _normal_log2pi_in_base(::Normal{(:τ,)}) = true
@inline _normal_log2pi_in_base(::Normal{(:μ, :τ)}) = true
@inline _normal_log2pi_in_base(::Normal{(:μ, :logσ)}) = true
@inline _normal_log2pi_in_base(::Normal) = false

function MeasureBase.logdensity_def(d::IID{<:Normal}, s::NormalSuffStat)
    p = d.parent
    μ = mean(p)
    σ² = var(p)
    quad = (s.∑Δx² + s.n * (s.x̄ - μ)^2) / σ²
    return _normal_log2pi_in_base(p) ? -0.5 * quad : -0.5 * (s.n * log2π + quad)
end

function MeasureBase.condition(
    prior::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    s::NormalSuffStat,
)
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(prior)
    n = s.n
    iszero(n) && return NormalInvChiSq(float(μ₀), float(σ²₀), float(κ₀), float(ν₀))
    x̄ = s.x̄
    ∑Δx² = s.∑Δx²

    κ = κ₀ + n
    ν = ν₀ + n
    κ⁻¹ = inv(κ)

    μ = (κ₀ * μ₀ + n * x̄) * κ⁻¹
    σ² = (ν₀ * σ²₀ + ∑Δx² + κ₀ * n * κ⁻¹ * (x̄ - μ₀)^2) / ν
    return NormalInvChiSq(μ, σ², κ, ν)
end

# Jeffreys / scale-free improper prior conditioning: (μ = Lebesgue(), σ = ScaleFree())
function MeasureBase.condition(
    ::MeasureBase.ProductMeasure{
        <:NamedTuple{(:μ, :σ),<:Tuple{Lebesgue,ScaleFree}},
    },
    s::NormalSuffStat,
)
    s.n ≥ 2 || throw(ArgumentError("Improper Normal prior requires at least 2 observations"))
    n = s.n
    return NormalInvChiSq(s.x̄, s.∑Δx² / (n - 1), float(n), float(n - 1))
end

###############################################################################
# CategoricalSuffStat & Dirichlet-Categorical conjugacy

"""
    CategoricalSuffStat <: AbstractSuffStat

Sufficient statistic `(n, counts)` for `iid(Categorical(...))`, supporting both
mutating `insert!` / `delete!` and functional [`insert`](@ref) / [`delete`](@ref),
`merge`, and conjugate `Dirichlet(α) | stat` updates.
"""
mutable struct CategoricalSuffStat <: AbstractSuffStat
    n::Int
    const counts::Vector{Int}
end

CategoricalSuffStat(V::Int) = CategoricalSuffStat(0, zeros(Int, V))

Base.isempty(s::CategoricalSuffStat) = s.n == 0
n_obs(s::CategoricalSuffStat) = s.n
"""
    vocabulary_size(s::CategoricalSuffStat) -> Int

Return the number of categories `length(s.counts)` tracked by `s`.
"""
vocabulary_size(s::CategoricalSuffStat) = length(s.counts)
Base.:(==)(a::CategoricalSuffStat, b::CategoricalSuffStat) =
    a.n == b.n && a.counts == b.counts

function Base.insert!(s::CategoricalSuffStat, w::Int)
    @boundscheck checkbounds(s.counts, w)
    @inbounds s.counts[w] += 1
    s.n += 1
    return s
end

function Base.delete!(s::CategoricalSuffStat, w::Int)
    @boundscheck checkbounds(s.counts, w)
    @inbounds begin
        s.counts[w] > 0 || throw(ArgumentError("Cannot delete zero count for category $w"))
        s.counts[w] -= 1
    end
    s.n -= 1
    return s
end

function insert(s::CategoricalSuffStat, w::Int)
    new_s = CategoricalSuffStat(s.n, copy(s.counts))
    return insert!(new_s, w)
end

function delete(s::CategoricalSuffStat, w::Int)
    new_s = CategoricalSuffStat(s.n, copy(s.counts))
    return delete!(new_s, w)
end

function Base.merge(s1::CategoricalSuffStat, s2::CategoricalSuffStat)
    length(s1.counts) == length(s2.counts) ||
        throw(DimensionMismatch("CategoricalSuffStat vocabulary sizes must match"))
    return CategoricalSuffStat(s1.n + s2.n, s1.counts .+ s2.counts)
end

function Base.empty!(s::CategoricalSuffStat)
    fill!(s.counts, 0)
    s.n = 0
    return s
end

@inline check_suffstat(::IID{<:Categorical}) = HasSuffStat()
is_compatible_suffstat(d::Categorical, s::CategoricalSuffStat) =
    length(s.counts) == _cat_length(d) &&
    s.n == sum(s.counts) &&
    all(≥(0), s.counts)
is_compatible_suffstat(::CountingBase, ::CategoricalSuffStat) = true

iid_suffstat(d::Categorical) = CategoricalSuffStat(_cat_length(d))

function iid_suffstat(d::Categorical, x::AbstractVector{<:Integer})
    s = CategoricalSuffStat(_cat_length(d))
    for w in x
        insert!(s, Int(w))
    end
    return s
end

function MeasureBase.logdensity_def(d::IID{<:Categorical{(:p,)}}, s::CategoricalSuffStat)
    p = d.parent.p
    (ok, tot) = _cat_p_valid_and_sum(p)
    T = float(typeof(tot))
    !ok && return oftype(zero(T), -Inf)
    length(p) == length(s.counts) || return oftype(zero(T), -Inf)
    ℓ = -T(s.n) * log(tot)
    @inbounds for i in eachindex(p, s.counts)
        ci = s.counts[i]
        if ci > 0
            pi = p[i]
            _primal_val(pi) <= 0 && return oftype(zero(T), -Inf)
            ℓ += _xlogy(ci, pi)
        end
    end
    return ℓ
end

function MeasureBase.logdensity_def(d::IID{<:Categorical{(:logp,)}}, s::CategoricalSuffStat)
    lp = d.parent.logp
    if !_cat_logp_valid(lp) || length(lp) != length(s.counts)
        return oftype(zero(float(eltype(lp))), -Inf)
    end
    lse = LogExpFunctions.logsumexp(lp)
    T = float(typeof(lse))
    ℓ = -T(s.n) * lse
    @inbounds for i in eachindex(lp, s.counts)
        ci = s.counts[i]
        if ci > 0
            v = lp[i]
            isfinite(_primal_val(v)) || return oftype(zero(T), -Inf)
            ℓ += _mul_logp(ci, v)
        end
    end
    return ℓ
end

function MeasureBase.condition(d::Dirichlet, s::CategoricalSuffStat)
    α = _dirichlet_alpha(d)
    length(α) == length(s.counts) ||
        throw(DimensionMismatch("Dirichlet dimension $(length(α)) does not match CategoricalSuffStat size $(length(s.counts))"))
    return Dirichlet(α .+ s.counts)
end

function MeasureBase.mbind(::Type{Categorical}, d::Dirichlet)
    α = _dirichlet_alpha(d)
    return Categorical(α ./ sum(α))
end

function MeasureBase.pushfwd(::Type{Categorical}, d::Dirichlet)
    return MeasureBase.mbind(Categorical, d)
end

"""
    logpredictive(s::CategoricalSuffStat, w::Int, β)

Log posterior predictive probability of category `w` under a `Dirichlet` prior
with symmetric concentration scalar `β` or concentration vector `β`, after
observing counts `s`.
"""
function logpredictive(s::CategoricalSuffStat, w::Int, β::Real)
    checkbounds(s.counts, w)
    V = length(s.counts)
    return log(s.counts[w] + β) - log(s.n + V * β)
end

function logpredictive(s::CategoricalSuffStat, w::Int, β::AbstractVector)
    length(β) == length(s.counts) ||
        throw(DimensionMismatch("Concentration vector length $(length(β)) does not match CategoricalSuffStat size $(length(s.counts))"))
    checkbounds(s.counts, w)
    return log(s.counts[w] + β[w]) - log(s.n + sum(β))
end

"""
    log_dirichlet_multinomial(s::CategoricalSuffStat, [base::CategoricalSuffStat,] β::Real)

Log marginal likelihood of counts `s` under a symmetric `Dirichlet(V, β)` prior
(optionally conditioned on existing `base` counts), integrating out the category
probabilities analytically.
"""
function log_dirichlet_multinomial(
    s::CategoricalSuffStat,
    base::CategoricalSuffStat,
    β::Real,
)
    length(s.counts) == length(base.counts) ||
        throw(DimensionMismatch("CategoricalSuffStat vocabulary sizes must match, got $(length(s.counts)) and $(length(base.counts))"))
    Vβ = length(s.counts) * β
    n₀ = base.n
    n = s.n
    ℓ = loggamma(n₀ + Vβ) - loggamma(n₀ + n + Vβ)
    @inbounds for v in eachindex(s.counts)
        c = s.counts[v]
        c > 0 || continue
        c₀ = base.counts[v]
        ℓ += loggamma(c₀ + c + β) - loggamma(c₀ + β)
    end
    return ℓ
end

function log_dirichlet_multinomial(s::CategoricalSuffStat, β::Real)
    Vβ = length(s.counts) * β
    ℓ = loggamma(Vβ) - loggamma(s.n + Vβ)
    @inbounds for v in eachindex(s.counts)
        c = s.counts[v]
        c > 0 || continue
        ℓ += loggamma(c + β) - loggamma(β)
    end
    return ℓ
end
