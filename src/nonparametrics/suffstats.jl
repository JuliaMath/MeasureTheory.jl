# Sufficient statistics and conjugate posterior / predictive rules

export suffstat, iid_suffstat, insert, delete, n_obs
export BetaAlphaSuffStat, BetaBetaSuffStat, NormalSuffStat, CategoricalSuffStat
export BernoulliSuffStat, PoissonSuffStat
export vocabulary_size, logpredictive, log_dirichlet_multinomial

"""
    insert(stat::AbstractSuffStat, x)

Return an updated sufficient statistic incorporating one additional observation `x`.
"""
function insert end

"""
    delete(stat::AbstractSuffStat, x)

Return an updated sufficient statistic after removing observation `x` (dowel /
cavity update for collapsed Gibbs sampling).
"""
function delete end

"""
    n_obs(stat::AbstractSuffStat) -> Int

Return the number of observations summarized in `stat`.
"""
function n_obs end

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

"""
    iid_suffstat(μ[, x])

Return an empty sufficient statistic for i.i.d. draws from `μ`, or summarize a
vector of observations `x` for `μ`. `μ` can also be a family like `Normal`.
"""
function iid_suffstat end

###############################################################################
# Beta(α = α) and Beta(β = β)

"""
    BetaAlphaSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, ∑logx)` for `iid(Beta(α = α))` unit power-law draws.
Conjugate with every form of [`Gamma`](@ref) as a prior on `α` via `prior | stat`.
"""
struct BetaAlphaSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    ∑logx::T
end

"""
    BetaBetaSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, ∑log1mx)` for `iid(Beta(β = β))` draws. Conjugate with
every form of [`Gamma`](@ref) as a prior on `β` via `prior | stat`.
"""
struct BetaBetaSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    ∑log1mx::T
end

const BetaSuffStat = Union{BetaAlphaSuffStat,BetaBetaSuffStat}

BetaAlphaSuffStat{T}() where {T<:Real} = BetaAlphaSuffStat{T}(0, zero(T))
BetaBetaSuffStat{T}() where {T<:Real} = BetaBetaSuffStat{T}(0, zero(T))
BetaAlphaSuffStat() = BetaAlphaSuffStat{Float64}()
BetaBetaSuffStat() = BetaBetaSuffStat{Float64}()

@inline _logsum(s::BetaAlphaSuffStat) = s.∑logx
@inline _logsum(s::BetaBetaSuffStat) = s.∑log1mx
@inline _logterm(::BetaAlphaSuffStat, x) = log(x)
@inline _logterm(::BetaBetaSuffStat, x) = log1p(-x)
@inline _betastat(s::BetaSuffStat, n, logsum) = constructorof(typeof(s))(n, logsum)

Base.isempty(s::BetaSuffStat) = s.n == 0
n_obs(s::BetaSuffStat) = s.n

insert(s::BetaSuffStat, x::Real) = _betastat(s, s.n + 1, _logsum(s) + _logterm(s, x))

function delete(s::BetaSuffStat, x::Real)
    s.n ≥ 1 || throw(ArgumentError("Cannot delete from an empty $(nameof(typeof(s)))"))
    logsum = _logsum(s) - _logterm(s, x)
    # Rounding can leave a sum for no observations, or a positive one
    return _betastat(s, s.n - 1, s.n == 1 ? zero(logsum) : min(logsum, zero(logsum)))
end

Base.merge(s1::BetaAlphaSuffStat, s2::BetaAlphaSuffStat) = BetaAlphaSuffStat(s1.n + s2.n, s1.∑logx + s2.∑logx)
Base.merge(s1::BetaBetaSuffStat, s2::BetaBetaSuffStat) = BetaBetaSuffStat(s1.n + s2.n, s1.∑log1mx + s2.∑log1mx)

const AnyBetaAlpha = Beta{(:α,)}
const AnyBetaBeta = Beta{(:β,)}

@inline check_suffstat(::IID{<:Union{AnyBetaAlpha,AnyBetaBeta}}) = HasSuffStat()
is_compatible_suffstat(::AnyBetaAlpha, s::BetaAlphaSuffStat) = s.n ≥ 0 && s.∑logx ≤ 0
is_compatible_suffstat(::AnyBetaBeta, s::BetaBetaSuffStat) = s.n ≥ 0 && s.∑log1mx ≤ 0
is_compatible_suffstat(::Union{MeasureBase.WeightedMeasure,LebesgueBase}, ::BetaSuffStat) = true

iid_suffstat(::Union{AnyBetaAlpha,Type{<:AnyBetaAlpha}}) = BetaAlphaSuffStat()
iid_suffstat(::Union{AnyBetaBeta,Type{<:AnyBetaBeta}}) = BetaBetaSuffStat()
iid_suffstat(::Union{AnyBetaAlpha,Type{<:AnyBetaAlpha}}, x::AbstractVector{<:Real}) =
    BetaAlphaSuffStat(length(x), _sum_of_logs(log, identity, x))
iid_suffstat(::Union{AnyBetaBeta,Type{<:AnyBetaBeta}}, x::AbstractVector{<:Real}) =
    BetaBetaSuffStat(length(x), _sum_of_logs(log1p ∘ -, xj -> 1 - xj, x))

# `sum(logf, x)`, where `logf(x) == log(f(x))` and `f(x) ≤ 1`
_sum_of_logs(logf, f, x) = _sum_of_logs(_common_float(x), logf, f, x)
_sum_of_logs(::Type{T}, logf, f, x) where {T} = sum(xj -> logf(T(xj)), x; init = zero(T))

# It's faster to multiply first. But each factor adds a rounding error of up to `eps(T)`, which is too much if the logs
# are small.
function _sum_of_logs(::Type{T}, logf::L, f::F, x) where {T<:AbstractFloat,L,F}
    total = _logprod(T, (f(T(xj)) for xj in x))
    abs(total) < length(x) * sqrt(sqrt(eps(T))) || return total
    return sum(xj -> logf(T(xj)), x; init = zero(T))
end

# `eltype(x)` can be abstract
@inline _common_float(x) =
    float(isconcretetype(eltype(x)) ? eltype(x) : mapreduce(typeof, promote_type, x; init = Bool))

@inline MeasureBase.logdensity_def(d::IID{<:AnyBetaAlpha}, s::BetaAlphaSuffStat) = _mul_logp(d.parent.α - 1, s.∑logx)
@inline MeasureBase.logdensity_def(d::IID{<:AnyBetaBeta}, s::BetaBetaSuffStat) = _mul_logp(d.parent.β - 1, s.∑log1mx)

MeasureBase.condition(prior::AbstractMeasure, s::AbstractSuffStat) = throw(
    ArgumentError(
        "There's no formula for the posterior from a `$(nameof(typeof(s)))` if the prior is `$prior`. " *
        "You can use `mintegrate(likelihoodof(kernel, data), prior)`, which doesn't need one",
    ),
)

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

# Both are also a `Beta(a, b)`. `Arcsine()` is the Jeffreys prior for a probability.
@inline _beta_ab(::Uniform{()}) = (1.0, 1.0)
@inline _beta_ab(::Arcsine{()}) = (0.5, 0.5)
const BetaLike = Union{Beta,Uniform{()},Arcsine{()}}

function MeasureBase.condition(prior::BetaLike, s::BernoulliSuffStat)
    (α, β) = _beta_ab(prior)
    return Beta(α + s.k, β + (s.n - s.k))
end

function MeasureBase.mbind(::Type{Bernoulli}, d::BetaLike)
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

function iid_suffstat(::Union{Poisson,Type{<:Poisson}}, x::AbstractVector)
    foreach(_check_poisson_obs, x)
    # The sums can be much larger than the data
    T = promote_type(Float64, _common_float(x))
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

function MeasureBase.mbind(::Type{Poisson}, d::GammaLike)
    return NegativeBinomial(shapeof(d), prob(Odds(scalevalue(scaleof(d)))))
end

###############################################################################
# Gamma priors, for likelihoods proportional to `θ^n * exp(-r * θ)`

"The `n` and `r` of the likelihood that a statistic gives"
function gamma_exponents end

@inline gamma_exponents(s::PoissonSuffStat) = (s.∑x, s.n)
@inline gamma_exponents(s::BetaSuffStat) = (s.n, -_logsum(s))

function MeasureBase.condition(prior::GammaLike, s::Union{PoissonSuffStat,BetaSuffStat})
    return _gamma_posterior(prior, gamma_exponents(s))
end

@inline _gamma_posterior(prior, (n, r)) = with_scale(Gamma, shapeof(prior) + n, add_rate(scaleof(prior), r))

"The scale whose inverse is larger by `r`, in the same parameterization if possible"
@inline add_rate(::UnitScale, r) = Rate(1 + r)
@inline add_rate(s::Scale, r) = Scale(s.σ / (1 + r * s.σ))
@inline add_rate(s::Rate, r) = Rate(s.λ + r)
@inline add_rate(s::LogScale, r) = LogScale(s.logσ - LogExpFunctions.log1pexp(s.logσ + log(r)))
@inline add_rate(s::LogRate, r) = LogRate(LogExpFunctions.logaddexp(s.logλ, log(r)))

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

iid_suffstat(::Union{Normal,Type{<:Normal}}) = NormalSuffStat()

function iid_suffstat(::Union{Normal,Type{<:Normal}}, x::AbstractVector{<:Real})
    isempty(x) && return NormalSuffStat{float(eltype(x))}()
    n = length(x)
    x̄ = float(mean(x))
    ∑Δx² = sum(xⱼ -> (xⱼ - x̄)^2, x)
    return NormalSuffStat(n, x̄, ∑Δx²)
end

function MeasureBase.logdensity_def(d::IID{<:Normal}, s::NormalSuffStat)
    σ, μ = scaleof(d.parent), locationof(d.parent)
    # Dividing before squaring avoids overflow
    quad = abs2(unscaled(σ, sqrt(s.∑Δx²))) + s.n * abs2(unscaled(σ, s.x̄ - μ))
    return muladd(s.n, oftype(quad, log2π), quad) / (-2)
end

# Adding up the squares is as fast as computing the statistic, and more accurate
function _iid_logdensity_def(::HasSuffStat, d::IID{<:Normal}, x::AbstractVector)
    σ, μ = simplified(scaleof(d.parent)), locationof(d.parent)
    square(xj) = abs2(unscaled(σ, float(xj) - μ))
    quad = sum(square, x; init = zero(Base.promote_op(square, eltype(x))))
    isfinite(quad) || insupportof(d, x) || return oftype(quad, -Inf)
    return muladd(length(x), oftype(quad, log2π), quad) / (-2)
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
    length(s.counts) == _category_count(d) &&
    s.n == sum(s.counts) &&
    all(≥(0), s.counts)
is_compatible_suffstat(::CountingBase, ::CategoricalSuffStat) = true

iid_suffstat(d::Categorical) = CategoricalSuffStat(_category_count(d))

function iid_suffstat(d::Categorical, x::AbstractVector{<:Real})
    s = CategoricalSuffStat(_category_count(d))
    for w in x
        insert!(s, Int(w))
    end
    return s
end

function MeasureBase.logdensity_def(d::IID{<:Categorical}, s::CategoricalSuffStat)
    w, totals = _weights(d.parent), _totals(d.parent)
    ℓ = zero(_numtype(d.parent))
    length(w) == length(s.counts) || return oftype(ℓ, -Inf)
    for i in eachindex(w, s.counts)
        ℓ += _mul_logp(s.counts[i], _category_logprob(d.parent, w[i], totals))
    end
    # That's what invalid weights give
    return isnan(ℓ) ? oftype(ℓ, -Inf) : ℓ
end

function MeasureBase.condition(d::Dirichlet, s::CategoricalSuffStat)
    α = concentration(d)
    length(α) == length(s.counts) ||
        throw(DimensionMismatch("Dirichlet dimension $(length(α)) does not match CategoricalSuffStat size $(length(s.counts))"))
    return Dirichlet(α .+ s.counts)
end

function MeasureBase.mbind(::Type{Categorical}, d::Dirichlet)
    α = concentration(d)
    return Categorical(α ./ sum(α))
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
function log_dirichlet_multinomial(s::CategoricalSuffStat, base::CategoricalSuffStat, β::Real)
    length(s.counts) == length(base.counts) ||
        throw(DimensionMismatch("CategoricalSuffStat vocabulary sizes must match, got $(length(s.counts)) and $(length(base.counts))"))
    return _log_dirichlet_multinomial(s, base.counts, base.n, β)
end

log_dirichlet_multinomial(s::CategoricalSuffStat, β::Real) =
    _log_dirichlet_multinomial(s, FillArrays.Zeros{Int}(length(s.counts)), 0, β)

function _log_dirichlet_multinomial(s, base_counts, base_n, β)
    total = base_n + length(s.counts) * β
    ℓ = -_log_rising(total, log(total), s.n)
    for (c, c₀) in zip(s.counts, base_counts)
        iszero(c) || (ℓ += _log_rising(c₀ + β, log(c₀ + β), c))
    end
    return ℓ
end
