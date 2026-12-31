export NormalInvChiSq
import MeasureBase
using MeasureTheory
using KeywordCalls

using SpecialFunctions: loggamma

# @parameterized NormalInvChiSq(μ, σ², κ, ν)

"""
    NormalInvChiSq(μ₀, σ²₀, κ, ν)
    NormalInvChiSq(; μ, σ², κ, ν)

Joint conjugate Normal-Inverse-``χ²`` distribution over `(; μ, σ)` (`μ ∈ ℝ`,
`σ > 0`) with prior location `μ₀ = d.μ`, prior scale-squared `σ²₀ = d.σ² > 0`,
pseudo-sample size `κ > 0`, and degrees of freedom `ν > 0`, defined
hierarchically by `s² ~ ScaledInvChiSq(ν, σ²₀)`, `σ = √s²`, and
`μ | σ ~ Normal(μ₀, σ / √κ)` (Gelman et al., *BDA*, §3.3).

- Conjugate conditioning with [`NormalSuffStat`](@ref): `prior | stat` returns
  the exact posterior `NormalInvChiSq`.
- Marginal predictive via `mbind`: `prior ▷ Normal` (or `mbind(Normal, prior)`)
  integrates out `(μ, σ)` analytically, yielding
  `StudentT(ν, μ₀, √(σ²₀ (1 + 1/κ)))`.
"""
struct NormalInvChiSq{N,T} <: ParameterizedMeasure{N}
    par::NamedTuple{N,T}
    function (NormalInvChiSq{N,T}(nt::NamedTuple{N,T}) where {N,T<:Tuple})
        # @assert nt.σ² > 0
        # @assert nt.κ > 0
        # @assert nt.ν > 0
        new{N,T}(nt)
    end
end

function NormalInvChiSq(μ, σ², κ, ν)
    NormalInvChiSq(NamedTuple{(:μ, :σ², :κ, :ν)}((μ, σ², κ, ν)))
end

@kwstruct NormalInvChiSq(μ, σ², κ, ν)

function KeywordCalls._call_in_default_order(::Type{NormalInvChiSq}, ::NamedTuple{N}) where {N}
    _throw_unknown_params(NormalInvChiSq, N)
end

MeasureBase.massof(::NormalInvChiSq) = static(1.0)

function Base.rand(
    ::ConstantRNG,
    ::Type{T},
    ::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
) where {T<:Real}
    (; μ = zero(T), σ = one(T))
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::NormalInvChiSq)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

function MeasureBase.insupportof(
    d::NormalInvChiSq,
    x::NamedTuple{(:μ, :σ),Tuple{M,S}},
) where {M<:Real,S<:Real}
    isfinite(x.μ) && _ispos_real(x.σ)
end
MeasureBase.insupportof(::NormalInvChiSq, ::Any) = false

# See Gelman et al BDA 2nd edition, section 3.3
function MeasureBase.logdensity_def(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    x::NamedTuple{(:μ, :σ)},
)
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)
    (μ, σ) = x
    if σ isa Real && isinf(σ)
        return oftype(float(μ₀ + σ²₀ + κ₀ + ν₀ + _finite(μ)), -Inf)
    end
    _μ = _finite(μ)
    _σ = _pos(σ)
    halfν = ν₀ / 2
    s₀ = sqrt(σ²₀)

    return halfν * (log(halfν) + log(σ²₀)) -
           loggamma(halfν) +
           logtwo +
           (log(κ₀) - log2π) / 2 -
           (ν₀ + 2) * log(_σ) -
           (ν₀ * (s₀ / _σ)^2 + κ₀ * ((_μ - μ₀) / _σ)^2) / 2
end
MeasureBase.logdensity_def(::NormalInvChiSq, ::Any) = -Inf

function MeasureBase.batched_logdensityof_impl(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    X::NamedTuple{(:μ, :σ)},
)
    broadcast((μ, σ) -> logdensityof(d, (; μ, σ)), X.μ, X.σ)
end

function MeasureBase.basemeasure(::NormalInvChiSq)
    productmeasure((μ = LebesgueBase(), σ = LebesgueBase()))
end

# See Gelman et al BDA 2nd edition, section 3.3
function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
) where {T}
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)

    σ² = rand(rng, T, ScaledInvChiSq(ν₀, σ²₀))
    σ = sqrt(σ²)
    # TODO: See about avoiding the sqrt here.
    μ = rand(rng, T, Normal(μ₀, σ / sqrt(κ₀)))
    return (; μ, σ)
end

function MeasureBase.mbind(::Type{Normal}, dist::NormalInvChiSq{(:μ, :σ², :κ, :ν)})
    (μ, σ², κ, ν) = paramsof(dist)
    σ = sqrt(σ² * (1 + inv(κ)))
    return StudentT(ν, μ, σ)
end

function MeasureBase.pushfwd(::Type{Normal}, dist::NormalInvChiSq{(:μ, :σ², :κ, :ν)})
    return MeasureBase.mbind(Normal, dist)
end

@inline MeasureBase.getdof(::NormalInvChiSq) = static(2)
@inline MeasureBase.fast_dof(::NormalInvChiSq) = static(2)
MeasureBase.preferred_stdmeasure(::Type{<:NormalInvChiSq}) = MeasureBase.StdLogistic
MeasureBase.Adapt.adapt_structure(to, d::NormalInvChiSq) = _adapt_parameterized(to, d)

@inline function _nic_to_std_pair(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    μ_val::Real,
    σ_val::Real,
)
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)
    d_σ² = ScaledInvChiSq(ν₀, σ²₀)
    inside = isfinite(μ_val) & _ispos_real(σ_val)
    σ_safe = ifelse(inside, σ_val, one(σ_val))
    μ_safe = ifelse(inside, μ_val, zero(μ_val))
    z1 = MeasureBase.transport_to_std(MeasureBase.StdLogistic, d_σ², σ_safe^2)
    z2_norm = (μ_safe - μ₀) * sqrt(κ₀) / σ_safe
    z2 = MeasureBase.stdconvert(MeasureBase.StdLogistic, MeasureBase.StdNormal, z2_norm)
    T = float(promote_type(typeof(z1), typeof(z2)))
    return ifelse(inside, T(z1), T(NaN)), ifelse(inside, T(z2), T(NaN))
end

@inline function _nic_from_std_pair(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    l1::Real,
    l2::Real,
)
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)
    d_σ² = ScaledInvChiSq(ν₀, σ²₀)
    σ² = MeasureBase.transport_from_std(MeasureBase.StdLogistic, d_σ², l1)
    σ = sqrt(σ²)
    z2_norm = MeasureBase.stdconvert(MeasureBase.StdNormal, MeasureBase.StdLogistic, l2)
    μ = muladd(σ / sqrt(κ₀), z2_norm, μ₀)
    valid = !isnan(l1) & !isnan(l2)
    T = float(promote_type(typeof(μ), typeof(σ)))
    return (; μ = ifelse(valid, T(μ), T(NaN)), σ = ifelse(valid, T(σ), T(NaN)))
end

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    x::NamedTuple{(:μ, :σ)},
)
    z1, z2 = _nic_to_std_pair(d, x.μ, x.σ)
    return SVector(z1, z2)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    l::AbstractVector,
)
    length(l) == 2 || MeasureBase._throw_std_length_mismatch()
    return _nic_from_std_pair(d, l[1], l[2])
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    X::NamedTuple{(:μ, :σ)},
) where {S<:MeasureBase.StdMeasure}
    if X.μ isa Real && X.σ isa Real
        return MeasureBase.transport_to_std(S, d, X)
    end
    size(X.μ) == size(X.σ) || MeasureBase._throw_size_mismatch()
    pairs = broadcast((m, s) -> _nic_to_std_pair(d, m, s), X.μ, X.σ)
    T = promote_type(
        float(eltype(X.μ)),
        float(eltype(X.σ)),
        float(typeof(sum(paramsof(d)))),
    )
    Z = similar(X.μ, T, (2, size(X.μ)...))
    selectdim(Z, 1, 1) .= first.(pairs)
    selectdim(Z, 1, 2) .= last.(pairs)
    return S === MeasureBase.StdLogistic ? Z :
           MeasureBase.stdconvert(S, MeasureBase.StdLogistic, Z)
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    Z isa AbstractVector && return MeasureBase.transport_from_std(S, d, Z)
    size(Z, 1) == 2 || MeasureBase._throw_std_length_mismatch()
    L = S === MeasureBase.StdLogistic ? Z :
        MeasureBase.stdconvert(MeasureBase.StdLogistic, S, Z)
    l1 = selectdim(L, 1, 1)
    l2 = selectdim(L, 1, 2)
    nts = broadcast((a, b) -> _nic_from_std_pair(d, a, b), l1, l2)
    T = promote_type(float(eltype(L)), float(typeof(sum(paramsof(d)))))
    μ_out = similar(L, T, Base.tail(size(L)))
    σ_out = similar(L, T, Base.tail(size(L)))
    μ_out .= getfield.(nts, :μ)
    σ_out .= getfield.(nts, :σ)
    return (; μ = μ_out, σ = σ_out)
end
