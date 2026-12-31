# Countable product (IID cylinder-set) measure and finite power sugar

export iid, IID
export AbstractSuffStat, HasSuffStat, NoSuffStat, check_suffstat, is_compatible_suffstat

"""
    AbstractSuffStat

Supertype for finite-dimensional sufficient statistics summarizing observations
from an exponential-family or nonparametric measure.
"""
abstract type AbstractSuffStat end

"""
    NoSuffStat()

Trait value returned by `check_suffstat` when a measure does not provide a
specialized sufficient statistic.
"""
struct NoSuffStat end

"""
    HasSuffStat()

Trait value returned by `check_suffstat` when a measure supports sufficient-statistic
summarization via [`suffstat`](@ref).
"""
struct HasSuffStat end

"""
    check_suffstat(μ::AbstractMeasure) -> Union{HasSuffStat, NoSuffStat}

Return [`HasSuffStat()`](@ref) if `μ` supports sufficient-statistic summarization
via [`suffstat`](@ref), or [`NoSuffStat()`](@ref) otherwise.
"""
check_suffstat(::AbstractMeasure) = NoSuffStat()

"""
    IID{M<:AbstractMeasure} <: AbstractMeasure

Countable product (cylinder-set) measure `iid(μ)` over infinite sequences
`(x₁, x₂, ...)` with independent marginals `xᵢ ~ μ`.

- `rand(rng, iid(μ))` returns a lazy [`IIDSample`](@ref).
- `logdensityof(iid(μ), x::AbstractVector)` evaluates the finite-dimensional
  marginal density on the prefix `x` (using sufficient statistics in `O(1)` when
  `μ` supports them, or directly evaluating at a sufficient statistic `s`).
"""
struct IID{M<:AbstractMeasure} <: AbstractMeasure
    parent::M
end

Base.:(==)(a::IID, b::IID) = a.parent == b.parent
Base.isequal(a::IID, b::IID) = isequal(a.parent, b.parent)
Base.hash(d::IID, h::UInt) = hash(d.parent, hash(:IID, h))

function Pretty.tile(μ::IID)
    return Pretty.literal("iid(") * Pretty.tile(μ.parent) * Pretty.literal(")")
end

"""
    iid(μ) -> IID
    iid(μ, n::Integer...) -> PowerMeasure
    iid(n::Integer...) -> (μ -> μ ^ n)

With a single measure argument `μ`, construct the countable product cylinder-set
measure [`IID`](@ref)`(asmeasure(μ))`.

With dimension arguments `n...`, construct the finite power measure `asmeasure(μ)^n`
(or its curried combinator `iid(n...)`, compatible with `Soss.jl` / `Tilde.jl`).
"""
iid(μ::AbstractMeasure) = IID(μ)
iid(μ) = IID(asmeasure(μ))
iid(μ::AbstractMeasure, n::Integer...) = μ^n
iid(n1::Integer, ns::Integer...) = Base.Fix2(_iid_power, (n1, ns...))
_iid_power(μ, n::Tuple{Integer,Vararg{Integer}}) =
    asmeasure(μ)^(length(n) == 1 ? only(n) : n)

@inline _iid_mass(m::Static.StaticFloat64{1.0}) = m
@inline function _iid_mass(m::Real)
    m == 1 && return 1.0
    m > 1 && return Inf
    iszero(m) && return 0.0
    return MeasureBase.UnknownMass()
end
@inline _iid_mass(::Any) = MeasureBase.UnknownMass()

MeasureBase.massof(d::IID) = _iid_mass(massof(d.parent))

@inline MeasureBase.basemeasure(μ::IID) = IID(basemeasure(μ.parent))
@inline MeasureBase.basemeasure(μ::IID{<:MeasureBase.PrimitiveMeasure}) = μ
@inline MeasureBase.basemeasure_depth(::Type{<:IID{M}}) where {M} =
    MeasureBase.basemeasure_depth(M)
@inline MeasureBase.basemeasure_depth(μ::IID) = MeasureBase.basemeasure_depth(μ.parent)

@inline MeasureBase._equal_roots(a::IID, b::IID) = MeasureBase._equal_roots(a.parent, b.parent)

function MeasureBase.insupportof(μ::IID, x::AbstractVector)
    return all(xj -> insupportof(μ.parent, xj), x)
end
MeasureBase.insupportof(::IID, ::Any) = false

function MeasureBase.testvalue(::Type{T}, d::IID) where {T}
    return [testvalue(T, d.parent)]
end

@inline function MeasureBase.logdensity_def(
    ::IID{<:MeasureBase.PrimitiveMeasure},
    x::AbstractVector,
)
    return zero(MeasureBase._logd_numtype(x))
end

@inline function MeasureBase.logdensity_def(
    ::IID{<:MeasureBase.PrimitiveMeasure},
    ::AbstractSuffStat,
)
    return 0.0
end

@inline function MeasureBase.logdensity_def(
    d::IID{<:MeasureBase.WeightedMeasure},
    x::AbstractVector,
)
    lw = Static.dynamic(d.parent.logweight)
    T = float(promote_type(typeof(lw), MeasureBase._logd_numtype(x)))
    return T(length(x)) * T(lw)
end

@inline function MeasureBase.logdensity_def(d::IID, x::AbstractVector)
    # The statistics need arrays of numbers, not for example a `Vector{Any}`
    stat = eltype(x) <: Real ? check_suffstat(d) : NoSuffStat()
    return _iid_logdensity_def(stat, d, x)
end

function _iid_logdensity_def(::NoSuffStat, d::IID, x::AbstractVector)
    T = float(MeasureBase._logd_numtype(x))
    isempty(x) && return zero(T)
    return sum(xj -> logdensity_def(d.parent, xj), x)
end

@inline function _iid_logdensity_def(::HasSuffStat, d::IID, x::AbstractVector)
    if !insupportof(d, x)
        if !isempty(x) && first(x) isa Real
            return oftype(float(logdensity_def(d.parent, first(x))), -Inf)
        end
        return oftype(float(zero(MeasureBase._logd_numtype(x))), -Inf)
    end
    return logdensity_def(d, suffstat(d, x))
end

function MeasureBase.logdensity_rel_def(a::IID, b::PowerMeasure, x::AbstractVector)
    length(MeasureBase.pwr_axes(b)) == 1 &&
        length(x) == only(MeasureBase.pwr_size(b)) || return MeasureBase._NoLogdensityRel()
    return logdensity_def(a.parent^length(x), b, x)
end

function MeasureBase.logdensity_rel_def(a::PowerMeasure, b::IID, x::AbstractVector)
    length(MeasureBase.pwr_axes(a)) == 1 &&
        length(x) == only(MeasureBase.pwr_size(a)) || return MeasureBase._NoLogdensityRel()
    return logdensity_def(a, b.parent^length(x), x)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::IID)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, d)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::IID) where {T}
    return IIDSample(rng, T, d.parent)
end

function project_finite(d::IID, indices::AbstractVector{<:Integer})
    return project_finite(InfiniteIID(d.parent), indices)
end
