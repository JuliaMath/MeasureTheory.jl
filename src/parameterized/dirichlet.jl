# Dirichlet distribution
using MeasureBase: StdSimplex

export Dirichlet

@parameterized Dirichlet(α)

@doc """
    Dirichlet(α::AbstractVector)
    Dirichlet(k::Integer, α::Real)
    Dirichlet(logα = logα)
    Dirichlet(μ = μ, ν = ν)

Dirichlet distribution on the `(k - 1)`-dimensional unit simplex `StdSimplex(k)`
with a vector of positive concentrations: `α`, `exp.(logα)`, or `μ .* ν` with a mean vector `μ` in the simplex and a
total concentration `ν`. `Dirichlet(k, α)` has `k` equal concentrations `α`. It has the
density `∏_j x_j^(α_j - 1) / B(α)` relative to `Lebesgue(StdSimplex(k))`,
and conjugate conditioning `Dirichlet(...) | stat` with [`CategoricalSuffStat`](@ref).

Keyword aliases: `df` / `nu` / `κ` / `kappa` → `ν`.

The normalization is computed once, when the measure is made. So if you change a vector `α`, make a new measure.
""" Dirichlet

@kwstruct Dirichlet(α)
@kwstruct Dirichlet(logα)
@kwstruct Dirichlet(μ, ν)

@kwalias Dirichlet [
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

Dirichlet(k::Integer, α) = Dirichlet(Fill(α, k))

Dirichlet(par::NamedTuple{(:α,),<:Tuple{AbstractVector}}) = _from_params(Dirichlet, (α = with_lognorm(par.α),))

"""
    concentration(d)

The vector `α` of concentrations of a `Dirichlet` or a `DirichletMultinomial`
"""
@inline concentration(d) = _concentration(paramsof(d))
@inline function _concentration(par)
    haskey(par, :α) && return par.α
    haskey(par, :logα) && return exp.(par.logα)
    return par.μ .* (par.ν / sum(par.μ))
end
@inline _simplex_size(d) = (par = paramsof(d); length(haskey(par, :α) ? par.α : haskey(par, :logα) ? par.logα : par.μ))

"A vector of concentrations, with the log of the factor that normalizes the density. It's NaN if they aren't valid."
with_lognorm(α::AbstractVector) = Summarized(α, (lognorm = _dirichlet_lognorm(α),))
with_lognorm(α::Summarized) = keys(α.summary) === (:lognorm,) ? α : with_lognorm(parent(α))

function _dirichlet_lognorm(α)
    T = float(eltype(α))
    isempty(α) && return zero(T)
    all(_ispos_real ∘ _primal_val, α) || return T(NaN)
    return loggamma(sum(α)) - sum(loggamma, α)
end
_lognorm(d::Dirichlet) = with_lognorm(concentration(d)).summary.lognorm
valid_params(d::Dirichlet) = !isnan(_lognorm(d))

MeasureBase.mspace_ndims(::Type{<:Dirichlet}) = 1
MeasureBase.mspace_flatsize(d::Dirichlet) = (_simplex_size(d),)
MeasureBase.mspace_elsize(d::Dirichlet) = (_simplex_size(d),)
MeasureBase.massof(::Dirichlet) = static(1.0)
@inline MeasureBase.basemeasure(d::Dirichlet) =
    weightedmeasure(_lognorm(d), Lebesgue(StdSimplex(_simplex_size(d))))

@inline _dirichlet_logterm(α, x) = _xlogy(α - 1, _nonneg(x))

@inline function MeasureBase.logdensity_def(d::Dirichlet, x::AbstractVector)
    α = concentration(d)
    length(x) == length(α) || MeasureBase._throw_size_mismatch()
    ℓ = zero(float(promote_type(eltype(α), eltype(x))))
    for i in eachindex(α, x)
        # At a vertex, there can be both `Inf` and `-Inf`
        ℓ = MeasureBase._add_logdensities(ℓ, @inbounds _dirichlet_logterm(α[i], x[i]))
    end
    return ℓ
end

function MeasureBase.batched_logdensity_def(d::Dirichlet, X::AbstractArray)
    α = concentration(d)
    ndims(X) ≥ 1 && size(X, 1) == length(α) || MeasureBase._throw_size_mismatch()
    T = float(promote_type(eltype(α), eltype(X)))
    terms = Broadcast.instantiate(Broadcast.broadcasted(_dirichlet_logterm, α, X))
    return MeasureBase._sum_leading_logd(terms, static(1); init = zero(T))
end

function MeasureBase.batched_logdensityof_impl(d::Dirichlet, X::AbstractArray)
    ℓ = MeasureBase.batched_logdensity_def(d, X) .+ _lognorm(d)
    return ifelse.(_in_simplex(X) .& valid_params(d), ℓ, oftype.(ℓ, -Inf))
end

function _dirichlet_rand!(x::AbstractVector{T}, rng::AbstractRNG, α::AbstractVector) where {T}
    isempty(x) && return x
    # With such concentrations, it's practically impossible that all of the gamma variates underflow
    minimum(α) > 0.1 || return _dirichlet_rand_log!(x, rng, α)
    for i in eachindex(x, α)
        x[i] = _rand_gamma(rng, T, @inbounds(α[i]))
    end
    return x ./= sum(x)
end

# In log space, because the gamma variates can all underflow. Even their logs can, and then the variate is a vertex.
function _dirichlet_rand_log!(x::AbstractVector{T}, rng::AbstractRNG, α::AbstractVector) where {T}
    k, key_k = 0, Inf
    @inbounds for i in eachindex(x, α)
        a = Float64(α[i])
        if a < 1
            e = randexp(rng)
            x[i] = convert(T, log(_gamma_draw(rng, 1 + a)) - e / a)
            if x[i] == -Inf
                key = log(e) - log(a)
                key < key_k && ((k, key_k) = (i, key))
            end
        else
            x[i] = convert(T, log(_gamma_draw(rng, a)))
        end
    end
    m = maximum(x)
    if isfinite(m)
        x .= exp.(x .- m)
        x ./= sum(x)
    else
        x .= eachindex(x) .== k
    end
    return x
end

function _dirichlet_rand!(x::AbstractVector{T}, ::ConstantRNG, α::AbstractVector) where {T}
    isempty(x) && return x
    return fill!(x, inv(convert(T, length(α))))
end

function MeasureBase.rand_impl(ctx::GenContext, d::Dirichlet)
    _check_params(d)
    α = concentration(d)
    return _dirichlet_rand!(Vector{get_precision(ctx)}(undef, length(α)), get_rng(ctx), α)
end

function MeasureBase.batched_rand_impl(ctx::GenContext, d::Dirichlet, sz::MeasureBase.SizeLike)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    _check_params(d)
    α = concentration(d)
    return _rand_columns((rng, x) -> _dirichlet_rand!(x, rng, α), ctx, sz, get_precision(ctx), size(α))
end

function MeasureBase.testvalue(::Type{T}, d::Dirichlet) where {T}
    n = _simplex_size(d)
    Fill(inv(convert(T, n)), n)
end

@inline MeasureBase.insupportof(d::Dirichlet, x) = valid_params(d) && _is_simplex_point(x, _simplex_size(d))
@inline _is_simplex_point(_, _) = false
@inline _is_simplex_point(x::AbstractVector{<:Real}, k) = length(x) == k && _in_simplex(x)
@inline _in_simplex(x::AbstractVector) = all(≥(0), x) && abs(sum(x) - 1) ≤ MeasureBase._simplex_tol(x)
@inline _in_simplex(X::AbstractArray) = MeasureBase._in_stdsimplex(X)

@inline MeasureBase.getdof(d::Dirichlet) = max(_simplex_size(d) - 1, 0)
@inline MeasureBase.fast_dof(d::Dirichlet) = MeasureBase.getdof(d)
MeasureBase.preferred_stdmeasure(::Type{<:Dirichlet}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet,
    x::AbstractVector,
)
    length(x) == _simplex_size(d) || MeasureBase._throw_size_mismatch()
    return _dirichlet_to_stdlogistic(concentration(d), x)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet,
    l::AbstractVector,
)
    length(l) == MeasureBase.getdof(d) || MeasureBase._throw_std_length_mismatch()
    return _dirichlet_from_stdlogistic(concentration(d), l)
end

@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::Dirichlet,
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(X) >= 1 && size(X, 1) == _simplex_size(d) || MeasureBase._throw_size_mismatch()
    L = _dirichlet_to_stdlogistic(concentration(d), X)
    return S === MeasureBase.StdLogistic ? L :
           MeasureBase.stdconvert(S, MeasureBase.StdLogistic, L)
end

@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::Dirichlet,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(Z) >= 1 && size(Z, 1) == MeasureBase.getdof(d) ||
        MeasureBase._throw_std_length_mismatch()
    L = S === MeasureBase.StdLogistic ? Z :
        MeasureBase.stdconvert(MeasureBase.StdLogistic, S, Z)
    return _dirichlet_from_stdlogistic(concentration(d), L)
end

###############################################################################
# Transports to and from logistic variates, by breaking sticks

function _dirichlet_stick_params(α::AbstractVector)
    K = length(α)
    T = float(eltype(α))
    K <= 1 && return (T[], T[])
    αs = T[T(α[i]) for i in 1:(K - 1)]
    βs = Vector{T}(undef, K - 1)
    acc = zero(T)
    @inbounds for i in K:-1:2
        acc += T(α[i])
        βs[i - 1] = acc
    end
    return (αs, βs)
end

# These work on columns of `x`, and `sticks` has the parameters of the `Beta` for each stick
function _dirichlet_to_stdlogistic!(l::AbstractVector{T}, α, sticks, x::AbstractVector) where {T}
    K = length(α)
    x ∈ MeasureBase.StdSimplex(K) && all(_ispos_real ∘ _primal_val, α) || return fill!(l, T(NaN))
    αs, βs = sticks
    rest = zero(T)
    @inbounds for i in (K - 1):-1:1
        rest += T(x[i + 1])
        s = rest + T(x[i])
        z = _primal_iszero(s) ? zero(T) : clamp(T(x[i]) / s, zero(T), one(T))
        c = _primal_iszero(s) ? one(T) : clamp(rest / s, zero(T), one(T))
        l[i] = _logit_of_tails(_incbeta_tails(αs[i], βs[i], z, c)...)
    end
    return l
end

function _dirichlet_from_stdlogistic!(x::AbstractVector{T}, α, sticks, l::AbstractVector) where {T}
    (any(isnan, l) || !all(_ispos_real ∘ _primal_val, α)) && return fill!(x, T(NaN))
    αs, βs = sticks
    rest = one(T)
    @inbounds for i in eachindex(l)
        z, c = _incbeta_fromtails(αs[i], βs[i], logistic(T(l[i])), logistic(-T(l[i])))
        x[i] = rest * z
        rest *= c
    end
    isempty(x) || (x[end] = rest)
    return x
end

@inline _logit_of_tails(p, q) =
    log(MeasureBase._positive_prob(p)) - log(MeasureBase._positive_prob(q))

# `X` has points of dimension `length(α)` in its columns, and the result has one dimension less
_dirichlet_to_stdlogistic(α::AbstractVector, X::AbstractArray) =
    _map_dirichlet_columns(_dirichlet_to_stdlogistic!, α, X, max(length(α) - 1, 0))
_dirichlet_from_stdlogistic(α::AbstractVector, L::AbstractArray) =
    _map_dirichlet_columns(_dirichlet_from_stdlogistic!, α, L, length(α))

function _map_dirichlet_columns(f!::F, α, X::AbstractArray, n::Int) where {F}
    T = float(promote_type(eltype(α), eltype(X)))
    out = Array{T}(undef, n, Base.tail(size(X))...)
    sticks = _dirichlet_stick_params(α)
    for j in CartesianIndices(Base.tail(size(X)))
        f!(@view(out[:, j]), α, sticks, @view(X[:, j]))
    end
    return out
end
