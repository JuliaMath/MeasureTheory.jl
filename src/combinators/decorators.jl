# Composable distribution & measure decorators built on MeasureBase 0.15
# (`mixture`, `contaminate`, `zero_inflate`, `MissingAtRandom` / `missing_at_random`,
# `truncated`, and `CensoredMeasure` / `censor` with open interior `OpenInterval(lo, hi)`).

export mixture, contaminate, zero_inflate
export MissingAtRandom, missing_at_random
export truncated, CensoredMeasure, censor

###############################################################################
# 1. Convex mixtures, outlier contamination, and zero inflation

function _validate_mixture_weights(weights)
    !isempty(weights) || throw(ArgumentError("mixture requires at least one component"))
    all(w -> w >= zero(w), weights) ||
        throw(DomainError(weights, "mixture weights must be nonnegative"))
    tot = sum(weights)
    isapprox(tot, one(tot); rtol = 1e-4, atol = 1e-6) ||
        throw(ArgumentError("mixture weights must sum to 1, got $tot"))
    return nothing
end

@inline _primal_iszero(x::Real) = iszero(x)

"""
    mixture(weights, components)

A draw from one of the measures in `components`, where `weights` has the probability of each one. The weights must add
up to 1. For other sums of measures, use `2μ + 3ν`.

```jldoctest
julia> d = mixture((0.3, 0.7), (Normal(-2.0, 1.0), Normal(2.0, 1.0)));

julia> densityof(d, 1.0)
0.17070906168698172
```

The components can also be discrete, or single points like `Dirac(0.0)`.
"""
function mixture(weights, components)
    length(weights) == length(components) ||
        throw(DimensionMismatch("mixture weights and components must have the same length"))
    _validate_mixture_weights(weights)
    return MeasureBase.superpose(_weighted_components(weights, components))
end
@inline _weighted_component(logw, μ) = weightedmeasure(logw, MeasureBase.asmeasure(μ))
_weighted_components(ws, μs) = [_weighted_component(_safe_logweight(w), μ) for (w, μ) in zip(ws, μs)]
_weighted_components(ws, μs::NTuple{N,Any}) where {N} =
    ntuple(k -> _weighted_component(_safe_logweight(ws[begin + k - 1]), μs[k]), Val(N))

"""
    contaminate(μ::AbstractMeasure, ν::AbstractMeasure, ε::Real)
    contaminate(ν::AbstractMeasure, ε::Real)

A draw from `μ` that's replaced by one from `ν` with probability `ε`. If `ν` is wide, a few outliers in the data don't
change much. The second form returns a function, for `μ |> contaminate(ν, ε)`.

```jldoctest
julia> d = Normal(0.0, 1.0) |> contaminate(Normal(0.0, 20.0), 0.05);

julia> logdensityof(d, 10.0) > logdensityof(Normal(0.0, 1.0), 10.0)
true
```
"""
function contaminate(μ::AbstractMeasure, ν::AbstractMeasure, ε::Real)
    (zero(ε) <= ε <= one(ε)) ||
        throw(DomainError(ε, "contaminate probability ε must be in [0, 1]"))
    return MeasureBase.superpose((
        _weighted_component(_safe_log1mweight(ε), μ),
        _weighted_component(_safe_logweight(ε), ν),
    ))
end

contaminate(ν::AbstractMeasure, ε::Real) = μ -> contaminate(μ, ν, ε)

"""
    zero_inflate(μ::AbstractMeasure, p::Real)
    zero_inflate(p::Real)

A draw from `μ` that's replaced by zero with probability `p`. The second form returns a function, for
`μ |> zero_inflate(p)`.

If `μ` is continuous, the density at zero is `p`, the probability of exactly zero.

```jldoctest
julia> d = Exponential(2.0) |> zero_inflate(0.25);

julia> densityof(d, 0.0)
0.25

julia> densityof(d, 1.5) ≈ 0.75 * densityof(Exponential(2.0), 1.5)
true
```
"""
function zero_inflate(μ::AbstractMeasure, p::Real)
    z = zero(testvalue(μ))
    return contaminate(μ, Dirac(z), p)
end

zero_inflate(p::Real) = μ -> zero_inflate(μ, p)

###############################################################################
# 2. Missing-completely-at-random (`MissingAtRandom` / `missing_at_random`)

# Singleton point-mass root on `missing` using Boolean `===` / `ismissing`
# (unlike `Dirac(missing)`, where `x == missing` returns three-valued `missing`).
struct MissingPointMeasure <: MeasureBase.PrimitiveMeasure end

MeasureBase.mspace_flatsize(::Type{MissingPointMeasure}) = ()
MeasureBase.mspace_elsize(::MissingPointMeasure) = ()
MeasureBase.massof(::MissingPointMeasure) = static(1.0)
MeasureBase.insupportof(::MissingPointMeasure, ::Missing) = true
MeasureBase.insupportof(::MissingPointMeasure, _) = false
MeasureBase._root_kind(::MissingPointMeasure) = MeasureBase._AtomicRoot()
MeasureBase._atom_free(::MissingPointMeasure) = false
Pretty.tile(::MissingPointMeasure) = Pretty.literal("Dirac(missing)")

"""
    MissingAtRandom(base::AbstractMeasure, p::Real)

A draw from `base` that's replaced by `missing` with probability `p`. See [`missing_at_random`](@ref).
"""
struct MissingAtRandom{M<:AbstractMeasure,T<:Real} <: AbstractMeasure
    base::M
    p::T

    function MissingAtRandom(base::M, p::T) where {M<:AbstractMeasure,T<:Real}
        (zero(p) <= p <= one(p)) ||
            throw(DomainError(p, "missing_at_random probability p must be in [0, 1]"))
        return new{M,T}(base, p)
    end
end

# A value survives nested dropout only if it survives both stages
function MissingAtRandom(m::MissingAtRandom, p::Real)
    (zero(p) <= p <= one(p)) ||
        throw(DomainError(p, "missing_at_random probability p must be in [0, 1]"))
    return MissingAtRandom(m.base, p + (one(p) - p) * m.p)
end

Base.:(==)(a::MissingAtRandom, b::MissingAtRandom) = a.base == b.base && a.p == b.p
Base.isequal(a::MissingAtRandom, b::MissingAtRandom) = isequal(a.base, b.base) && isequal(a.p, b.p)
Base.hash(m::MissingAtRandom, h::UInt) = hash(m.p, hash(m.base, hash(:MissingAtRandom, h)))

MeasureBase.Adapt.adapt_structure(to, m::MissingAtRandom) =
    MissingAtRandom(MeasureBase.Adapt.adapt(to, m.base), m.p)

@inline function MeasureBase.mspace_flatsize(::Type{MAR}) where {M,T,MAR<:MissingAtRandom{M,T}}
    return MeasureBase.mspace_flatsize(M) === () ? () : MeasureBase.NoMSpaceElementSize{MAR}()
end
@inline function MeasureBase.mspace_ndims(::Type{MAR}) where {M,T,MAR<:MissingAtRandom{M,T}}
    return MeasureBase.mspace_ndims(M) === 0 ? 0 : MeasureBase.NoMSpaceElementSize{MAR}()
end
@inline function MeasureBase.stream_ndims(::Type{MAR}) where {M,T,MAR<:MissingAtRandom{M,T}}
    return MeasureBase.stream_ndims(M) === 0 ? 0 : MeasureBase.NoMSpaceElementSize{MAR}()
end
@inline function MeasureBase.mspace_flatsize(m::MissingAtRandom)
    return MeasureBase.mspace_flatsize(m.base) === () ? () : MeasureBase.NoMSpaceElementSize{typeof(m)}()
end
@inline function MeasureBase.mspace_elsize(m::MissingAtRandom)
    return MeasureBase.mspace_elsize(m.base) === () ? () : MeasureBase.NoMSpaceElementSize{typeof(m)}()
end

function MeasureBase.massof(m::MissingAtRandom)
    mb_raw = MeasureBase.massof(m.base)
    mb_raw isa MeasureBase.AbstractUnknownMass && return mb_raw
    if mb_raw === static(1.0) && !_is_ad_dual(m.p)
        return static(1.0)
    end
    mb = MeasureBase.asnonstatic(mb_raw)
    pf = float(m.p)
    return pf + _mul_nonneg_rate(one(pf) - pf, mb)
end

MeasureBase.basemeasure(m::MissingAtRandom) =
    MeasureBase._measure_join((MissingPointMeasure(), MeasureBase.rootmeasure(m.base)))

MeasureBase.localmeasure(m::MissingAtRandom, ::Missing) =
    weightedmeasure(_safe_logweight(m.p), MissingPointMeasure())
MeasureBase.localmeasure(m::MissingAtRandom, x) =
    weightedmeasure(_safe_log1mweight(m.p), MeasureBase.localmeasure(m.base, x))

MeasureBase.insupportof(m::MissingAtRandom, ::Missing) = m.p > zero(m.p)
MeasureBase.insupportof(m::MissingAtRandom, x) =
    (m.p < one(m.p)) && MeasureBase.insupportof(m.base, x)

MeasureBase.testvalue(::Type{T}, m::MissingAtRandom) where {T} = testvalue(T, m.base)

@inline function MeasureBase.logdensityof_impl(m::MissingAtRandom, ::Missing)
    pf = float(m.p)
    return pf > zero(pf) ? log(pf) : oftype(log(one(pf)), -Inf)
end

@inline function MeasureBase.logdensityof_impl(m::MissingAtRandom, x)
    pf = float(m.p)
    pf >= one(pf) && return oftype(log(one(pf)), -Inf)
    return log1p(-pf) + DensityInterface.logdensityof(m.base, x)
end

@inline MeasureBase.logdensity_def(m::MissingAtRandom, ::Missing) =
    MeasureBase.logdensityof_impl(m, missing)
@inline MeasureBase.logdensity_def(m::MissingAtRandom, x) =
    MeasureBase.logdensityof_impl(m, x)

function MeasureBase.batched_logdensityof_impl(m::MissingAtRandom, X::AbstractArray)
    if MeasureBase.mspace_ndims(typeof(m.base)) === 0
        return map(x -> MeasureBase.logdensityof_impl(m, x), X)
    end
    return [MeasureBase.logdensityof_impl(m, x) for x in X]
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, m::MissingAtRandom)
    rng = MeasureBase.get_rng(ctx)
    if rng isa ConstantRNG
        return m.p >= one(m.p) ? missing : MeasureBase.rand_impl(ctx, m.base)
    end
    T = MeasureBase.get_precision(ctx)
    FT = T <: AbstractFloat ? T : Float64
    rand(rng, FT) < m.p && return missing
    return MeasureBase.rand_impl(ctx, m.base)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    m::MissingAtRandom,
    sz::MeasureBase.SizeLike,
)
    sz_ns = MeasureBase.asnonstatic(sz)
    sz_ns === () && return MeasureBase.rand_impl(ctx, m)
    T = MeasureBase.get_precision(ctx)
    V = typeof(MeasureBase.testvalue(T, m.base))
    ET = Union{Missing,V}
    out = Array{ET}(undef, sz_ns...)
    for idx in eachindex(out)
        out[idx] = MeasureBase.rand_impl(ctx, m)
    end
    return out
end

function Pretty.tile(m::MissingAtRandom)
    Pretty.list_layout([Pretty.tile(m.base), Pretty.tile(m.p)]; prefix = :MissingAtRandom)
end

"""
    missing_at_random(μ::AbstractMeasure, p::Real)
    missing_at_random(p::Real)

A draw from `μ` that's replaced by `missing` with probability `p`, whatever its value is. The second form returns a
function, for `μ |> missing_at_random(p)`.

```jldoctest
julia> d = Normal() |> missing_at_random(0.25);

julia> densityof(d, missing)
0.25

julia> logdensityof(d^3, [0.4, missing, -1.2])
-4.5995355724327975
```
"""
missing_at_random(μ::AbstractMeasure, p::Real) = MissingAtRandom(μ, p)
missing_at_random(p::Real) = μ -> missing_at_random(μ, p)

###############################################################################
# 3. Interval truncation (`truncated`) vs boundary censoring (`CensoredMeasure` / `censor`)

"""
    truncated(μ::AbstractMeasure, lo::Real, hi::Real)
    truncated(lo::Real, hi::Real)

`μ` for values that are known to be in the interval from `lo` to `hi`. Values outside are impossible, and the density
inside is scaled up so that the total mass is 1. The second form returns a function, for `μ |> truncated(lo, hi)`.

This is `LinearAlgebra.normalize(truncate(μ, lo .. hi))`. `μ` must be a measure on numbers that's continuous and has an
[`smf`](@ref), so `Poisson` for example can't be truncated. To move the values outside to the ends of the interval
instead, use [`censor`](@ref).

```jldoctest
julia> d = truncated(Normal(), 0.0, Inf);

julia> densityof(d, 0.7) ≈ 2 * densityof(Normal(), 0.7)
true
```
"""
function truncated(μ::AbstractMeasure, lo::Real, hi::Real)
    lo <= hi || throw(ArgumentError("truncated requires lo <= hi, got ($lo, $hi)"))
    iv = MeasureBase.IntervalSets.:(..)(lo, hi)
    return LinearAlgebra.normalize(Base.truncate(μ, iv))
end

truncated(lo::Real, hi::Real) = μ -> truncated(μ, lo, hi)

@inline function _check_scalar_measure(μ::AbstractMeasure)
    (MeasureBase.mspace_ndims(typeof(μ)) == 0 || MeasureBase.mspace_elsize(μ) === ()) ||
        throw(ArgumentError("censor requires a scalar measure, got $(nameof(typeof(μ)))"))
    return nothing
end

# Lower tail log-mass log(μ((-∞, lo])) (right-continuous `smf` includes any atom at `lo`)
function _censor_lower_logmass_finite(d::Dirac, lo::Real)
    T = float(promote_type(typeof(d.x), typeof(lo)))
    return _primal_val(d.x) <= _primal_val(lo) ? zero(T) : oftype(zero(T), -Inf)
end

function _censor_lower_logmass_finite(w::MeasureBase.WeightedMeasure, lo::Real)
    return MeasureBase._add_logweight(w.logweight, _censor_lower_logmass_finite(w.base, lo))
end

function _censor_lower_logmass_finite(s::MeasureBase.SuperpositionMeasure{<:Tuple}, lo::Real)
    return reduce(LogExpFunctions.logaddexp, map(c -> _censor_lower_logmass_finite(c, lo), s.components))
end

function _censor_lower_logmass_finite(s::MeasureBase.SuperpositionMeasure{<:AbstractArray}, lo::Real)
    return LogExpFunctions.logsumexp(_censor_lower_logmass_finite(c, lo) for c in s.components)
end

function _censor_lower_logmass_finite(μ::AbstractMeasure, lo::Real)
    m = massof(μ)
    if !(m isa MeasureBase.AbstractUnknownMass) && isinf(MeasureBase.asnonstatic(m))
        s = smf(μ, lo)
        s isa MeasureBase.NoSMF &&
            throw(ArgumentError("Censored density evaluation requires `smf` on $(nameof(typeof(μ)))"))
        s_neg = smf(μ, -Inf)
        if !(s_neg isa MeasureBase.NoSMF)
            (isinf(s_neg) && signbit(s_neg)) && return oftype(float(s), Inf)
            diff = float(s) - float(s_neg)
            l1 = log(one(diff))
            return diff <= zero(diff) ? oftype(l1, -Inf) : oftype(l1, log(diff))
        end
    end
    ls = MeasureBase.logsmf(μ, lo)
    if !(ls isa MeasureBase.NoSMF)
        lsf = float(ls)
        return (isinf(lsf) && signbit(lsf)) ? oftype(lsf, -Inf) : lsf
    end
    s = smf(μ, lo)
    s isa MeasureBase.NoSMF &&
        throw(ArgumentError("Censored density evaluation requires `smf` on $(nameof(typeof(μ)))"))
    sf = float(s)
    l1 = log(one(sf))
    return sf <= zero(sf) ? oftype(l1, -Inf) : oftype(l1, log(sf))
end

function _censor_lower_logmass(μ::AbstractMeasure, lo::Real)
    if isinf(lo) && signbit(lo)
        R = Base.promote_op(_censor_lower_logmass_finite, typeof(μ), typeof(lo))
        return (R !== Union{} && R <: Real && isconcretetype(R)) ? oftype(zero(R), -Inf) :
               oftype(float(lo), -Inf)
    end
    return _censor_lower_logmass_finite(μ, lo)
end

# Strict upper tail log-mass log(μ((hi, ∞)))
function _censor_strict_upper_logmass_finite(μ::AbstractMeasure, hi::Real)
    lc = MeasureBase.logcsmf(μ, hi)
    if !(lc isa MeasureBase.NoSMF)
        lcf = float(lc)
        return (isinf(lcf) && signbit(lcf)) ? oftype(lcf, -Inf) : lcf
    end
    c = MeasureBase.csmf(μ, hi)
    if !(c isa MeasureBase.NoSMF)
        cf = float(c)
        l1 = log(one(cf))
        return cf <= zero(cf) ? oftype(l1, -Inf) : oftype(l1, log(cf))
    end
    m = massof(μ)
    s = smf(μ, hi)
    (m isa MeasureBase.AbstractUnknownMass || s isa MeasureBase.NoSMF) &&
        throw(ArgumentError("Censored density evaluation requires `csmf` or finite `massof` + `smf` on $(nameof(typeof(μ)))"))
    mv = MeasureBase.asnonstatic(m)
    rem = max(zero(float(mv - s)), float(mv - s))
    l1 = log(one(rem))
    return iszero(rem) ? oftype(l1, -Inf) : oftype(l1, log(rem))
end

# Linear strict upper tail mass μ((hi, ∞)) used when preserving zero-primal Dual partials at an atom
function _censor_strict_upper_linear(μ::AbstractMeasure, hi::Real)
    c = MeasureBase.csmf(μ, hi)
    !(c isa MeasureBase.NoSMF) && return float(c)
    m = massof(μ)
    s = smf(μ, hi)
    (m isa MeasureBase.AbstractUnknownMass || s isa MeasureBase.NoSMF) && return nothing
    return float(MeasureBase.asnonstatic(m) - s)
end

# Closed upper tail log-mass log(μ([hi, ∞))) = log(μ((hi, ∞)) + μ({hi}))
function _censor_upper_logmass_finite(d::Dirac, hi::Real)
    T = float(promote_type(typeof(d.x), typeof(hi)))
    return _primal_val(d.x) >= _primal_val(hi) ? zero(T) : oftype(zero(T), -Inf)
end

function _censor_upper_logmass_finite(w::MeasureBase.WeightedMeasure, hi::Real)
    return MeasureBase._add_logweight(w.logweight, _censor_upper_logmass_finite(w.base, hi))
end

function _censor_upper_logmass_finite(s::MeasureBase.SuperpositionMeasure{<:Tuple}, hi::Real)
    return reduce(LogExpFunctions.logaddexp, map(c -> _censor_upper_logmass_finite(c, hi), s.components))
end

function _censor_upper_logmass_finite(s::MeasureBase.SuperpositionMeasure{<:AbstractArray}, hi::Real)
    return LogExpFunctions.logsumexp(_censor_upper_logmass_finite(c, hi) for c in s.components)
end

function _censor_upper_logmass_finite(μ::AbstractMeasure, hi::Real)
    log_gt = _censor_strict_upper_logmass_finite(μ, hi)
    r_hi = MeasureBase.rootmeasure(MeasureBase.localmeasure(μ, hi))
    MeasureBase._atom_free(r_hi) == true && return log_gt
    lp_atom = _atom_logmass(μ, hi)
    R = float(promote_type(typeof(log_gt), typeof(lp_atom)))
    (isnan(lp_atom) || (isinf(lp_atom) && signbit(lp_atom))) && return convert(R, log_gt)
    if isinf(log_gt) && signbit(log_gt) && isfinite(lp_atom)
        gt = _censor_strict_upper_linear(μ, hi)
        if gt !== nothing && _is_ad_dual(gt) && _primal_iszero(gt)
            return convert(R, lp_atom + log1p(gt * exp(-lp_atom)))
        end
        return convert(R, lp_atom)
    end
    return convert(R, LogExpFunctions.logaddexp(log_gt, lp_atom))
end

function _censor_upper_logmass(μ::AbstractMeasure, hi::Real)
    if isinf(hi) && !signbit(hi)
        R = Base.promote_op(_censor_upper_logmass_finite, typeof(μ), typeof(hi))
        return (R !== Union{} && R <: Real && isconcretetype(R)) ? oftype(zero(R), -Inf) :
               oftype(float(hi), -Inf)
    end
    return _censor_upper_logmass_finite(μ, hi)
end

"""
    CensoredMeasure(parent::AbstractMeasure, lo::Real, hi::Real)

The measure of `clamp(x, lo, hi)`, where `x` is a draw from `parent`. See [`censor`](@ref).
"""
struct CensoredMeasure{M<:AbstractMeasure,L<:Real,H<:Real} <: AbstractMeasure
    parent::M
    lo::L
    hi::H

    function CensoredMeasure(parent::M, lo::L, hi::H) where {M<:AbstractMeasure,L<:Real,H<:Real}
        _check_scalar_measure(parent)
        (isnan(lo) || isnan(hi)) &&
            throw(ArgumentError("censor bounds cannot be NaN, got ($lo, $hi)"))
        lo < hi || throw(
            ArgumentError(
                "CensoredMeasure requires lo < hi (use `censor(μ, lo, lo)` for point collapse), got ($lo, $hi)",
            ),
        )
        return new{M,L,H}(parent, lo, hi)
    end
end

Base.:(==)(a::CensoredMeasure, b::CensoredMeasure) =
    a.parent == b.parent && a.lo == b.lo && a.hi == b.hi
Base.isequal(a::CensoredMeasure, b::CensoredMeasure) =
    isequal(a.parent, b.parent) && isequal(a.lo, b.lo) && isequal(a.hi, b.hi)
Base.hash(d::CensoredMeasure, h::UInt) =
    hash(d.hi, hash(d.lo, hash(d.parent, hash(:CensoredMeasure, h))))

MeasureBase.Adapt.adapt_structure(to, d::CensoredMeasure) =
    CensoredMeasure(MeasureBase.Adapt.adapt(to, d.parent), d.lo, d.hi)

MeasureBase.mspace_flatsize(::Type{<:CensoredMeasure}) = ()
MeasureBase.mspace_elsize(::CensoredMeasure) = ()
MeasureBase.massof(d::CensoredMeasure) = MeasureBase.massof(d.parent)

function Pretty.tile(d::CensoredMeasure)
    Pretty.list_layout([Pretty.tile(d.parent), Pretty.tile(d.lo), Pretty.tile(d.hi)]; prefix = :censor)
end

@inline function _snap_to_atom(d::CensoredMeasure, hits::F, z) where {F}
    z = _snap_to_atom(d.parent, hits, z)
    return _snap_to(d.hi, hits, _snap_to(d.lo, hits, z))
end

# Draws are clamped in their own precision, so a `Float32` draw has the bounds rounded to `Float32`
@inline _bound_for(::Type, bound::Real) = bound
@inline _bound_for(::Type{X}, bound::Real) where {X<:AbstractFloat} =
    _is_ad_dual(bound) ? bound : convert(X, bound)
@inline _bounds_for(::Type{X}, d::CensoredMeasure) where {X} = (_bound_for(X, d.lo), _bound_for(X, d.hi))

_censor_superposition(d::CensoredMeasure) = _censor_superposition(d, d.lo, d.hi)
_censor_superposition(d::CensoredMeasure, ::Type{X}) where {X} = _censor_superposition(d, _bounds_for(X, d)...)
function _censor_superposition(d::CensoredMeasure, lo::Real, hi::Real)
    log_lo = _censor_lower_logmass(d.parent, d.lo)
    log_hi = _censor_upper_logmass(d.parent, d.hi)
    open_iv = MeasureBase.IntervalSets.OpenInterval(lo, hi)
    interior = restrict(in(open_iv), d.parent)
    return MeasureBase.superpose((
        weightedmeasure(log_lo, Dirac(lo)),
        interior,
        weightedmeasure(log_hi, Dirac(hi)),
    ))
end

# This needs neither the masses of the atoms, which take time to compute, nor the restriction,
# which doesn't change the root measure and keeps Julia from inferring the type
MeasureBase.basemeasure(d::CensoredMeasure) =
    MeasureBase.basemeasure(MeasureBase.superpose((Dirac(d.lo), d.parent, Dirac(d.hi))))
MeasureBase.localmeasure(d::CensoredMeasure, x) = MeasureBase.localmeasure(_censor_superposition(d, typeof(x)), x)

function MeasureBase.insupportof(d::CensoredMeasure, x)
    x isa Real || return false
    lo, hi = _bounds_for(typeof(x), d)
    _primal_val(lo) <= _primal_val(x) <= _primal_val(hi) || return false
    (isinf(x) && !MeasureBase.insupportof(d.parent, x)) && return false
    return MeasureBase.insupportof(_censor_superposition(d, lo, hi), x)
end

MeasureBase.logdensity_def(d::CensoredMeasure, x) =
    MeasureBase.logdensity_def(_censor_superposition(d, typeof(x)), x)
MeasureBase.batched_logdensity_def(d::CensoredMeasure, X::AbstractArray) =
    MeasureBase.batched_logdensity_def(_censor_superposition(d, eltype(X)), X)
MeasureBase.logdensityof_impl(d::CensoredMeasure, x) = _checked_logdensityof(d, x)
@inline is_variate(d::CensoredMeasure, x) = _fits_space(d, x)
describe_variate(d::CensoredMeasure) = _describe_space(d)
MeasureBase.batched_logdensityof_impl(d::CensoredMeasure, X::AbstractArray) =
    MeasureBase.batched_logdensityof_impl(_censor_superposition(d, eltype(X)), X)

_censor_superposition_logd(d::CensoredMeasure, x) =
    MeasureBase.logdensityof_impl(_censor_superposition(d, typeof(x)), x)

# The three parts of the superposition are disjoint, so only the part that holds `x` counts
@inline function _censor_logd(d::CensoredMeasure, x::Real, log_lo::F, log_hi::G) where {F,G}
    return _censored_part(d, x, () -> DensityInterface.logdensityof(d.parent, x), log_lo, log_hi)
end
@inline function _censored_part(d::CensoredMeasure, x::Real, interior::I, at_lo::F, at_hi::G) where {I,F,G}
    lo, hi = map(_primal_val, _bounds_for(typeof(x), d))
    v = _primal_val(x)
    lo < v < hi && return interior()
    v == lo && return at_lo()
    v == hi && return at_hi()
    return oftype(float(x), -Inf)
end

@inline _atom_logmass(d::CensoredMeasure, x::Real) = _censored_part(
    d,
    x,
    () -> _atom_logmass(d.parent, x),
    () -> _censor_lower_logmass(d.parent, d.lo),
    () -> _censor_upper_logmass(d.parent, d.hi),
)

# The type of the superposition's density at an `X`, promoted if it varies between points,
# or `Real` if it can't be inferred
@inline function _censor_logdtype(d::CensoredMeasure, ::Type{X}) where {X}
    R = _promote_union(Base.promote_op(_censor_superposition_logd, typeof(d), X))
    return isconcretetype(R) || R === Union{} ? R : Real
end
@inline _promote_union(::Type{T}) where {T} =
    T isa Union ? promote_type(_promote_union(T.a), _promote_union(T.b)) : T

@inline _censor_convert(::Type{R}, ℓ, d::CensoredMeasure, x) where {R} = convert(R, ℓ)
@inline _censor_convert(::Type{Real}, ℓ, d::CensoredMeasure, x) =
    convert(promote_type(typeof(ℓ), typeof(x), typeof(d.lo), typeof(d.hi)), ℓ)

@inline function _logdensityof_variate(d::CensoredMeasure, x)
    R = _censor_logdtype(d, typeof(x))
    (R !== Union{} && R <: Real) || return _censor_superposition_logd(d, x)
    ℓ = _censor_logd(d, x, () -> _censor_lower_logmass(d.parent, d.lo), () -> _censor_upper_logmass(d.parent, d.hi))
    return _censor_convert(R, ℓ, d, x)
end

function MeasureBase.batched_logdensityof_impl(d::CensoredMeasure, X::AbstractArray{<:Real})
    R = _censor_logdtype(d, eltype(X))
    (MeasureBase._is_host_array(X) && R !== Union{} && R <: Real) ||
        return MeasureBase.batched_logdensityof_impl(_censor_superposition(d, eltype(X)), X)
    log_lo = _censor_lower_logmass(d.parent, d.lo)
    log_hi = _censor_upper_logmass(d.parent, d.hi)
    return map(x -> _censor_convert(R, _censor_logd(d, x, () -> log_lo, () -> log_hi), d, x), X)
end

@inline function _clamp_lower(x::Real, lo::Real)
    (!_is_ad_dual(lo) && isinf(lo) && signbit(lo)) && return x
    if x isa AbstractFloat && !_is_ad_dual(lo)
        return max(x, convert(typeof(x), lo))
    end
    T = promote_type(typeof(x), typeof(lo))
    return max(convert(T, x), convert(T, lo))
end

@inline function _clamp_upper(x::Real, hi::Real)
    (!_is_ad_dual(hi) && isinf(hi) && !signbit(hi)) && return x
    if x isa AbstractFloat && !_is_ad_dual(hi)
        return min(x, convert(typeof(x), hi))
    end
    T = promote_type(typeof(x), typeof(hi))
    return min(convert(T, x), convert(T, hi))
end

@inline _clamp_draw(x::Real, lo::Real, hi::Real) = _clamp_upper(_clamp_lower(x, lo), hi)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::CensoredMeasure)
    x = MeasureBase.rand_impl(ctx, d.parent)
    return _clamp_draw(x, d.lo, d.hi)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::CensoredMeasure,
    sz::MeasureBase.SizeLike,
)
    X = MeasureBase.batched_rand_impl(ctx, d.parent, sz)
    X isa Number && return _clamp_draw(X, d.lo, d.hi)
    return _clamp_draw.(X, d.lo, d.hi)
end

MeasureBase.testvalue(::Type{T}, d::CensoredMeasure) where {T} =
    _clamp_draw(testvalue(T, d.parent), d.lo, d.hi)

function MeasureBase.smf(d::CensoredMeasure, x::Real)
    v, lo, hi = _primal_val(x), map(_primal_val, _bounds_for(typeof(x), d))...
    s_x = smf(d.parent, x)
    s_x isa MeasureBase.NoSMF && return s_x
    T = float(promote_type(typeof(s_x), typeof(d.lo), typeof(d.hi), typeof(x)))
    isnan(x) && return convert(T, NaN)
    v < lo && return zero(T)
    s_lo_inf = smf(d.parent, convert(T, -Inf))
    if !(s_lo_inf isa MeasureBase.NoSMF) && isinf(s_lo_inf) && signbit(s_lo_inf)
        return T(Inf)
    end
    if v >= hi
        m = massof(d.parent)
        m isa MeasureBase.AbstractUnknownMass && return convert(T, smf(d.parent, convert(T, Inf)))
        return convert(T, MeasureBase.asnonstatic(m))
    end
    return convert(T, s_x)
end

# Clamping is increasing, so the quantiles are the clamped quantiles of the parent
for f in (:invsmf, :invcsmf, :invlogsmf, :invlogcsmf)
    @eval MeasureBase.$f(d::CensoredMeasure, p::Real) = _clamp_quantile(MeasureBase.$f(d.parent, p), d)
end
# At `hi`, `smf` jumps to the total mass, and rounding must not go beyond that
function MeasureBase.invsmf(d::CensoredMeasure, a::Real, Δp::Real)
    F, G = smf(d, a), MeasureBase.csmf(d, a)
    F isa MeasureBase.NoSMF && return MeasureBase.NoSMFInverse()
    G isa MeasureBase.NoSMF || G >= F || return MeasureBase.invcsmf(d, max(G - Δp, zero(G)))
    return invsmf(d, min(F + Δp, oftype(F, smf(d, d.hi))))
end
@inline _clamp_quantile(x, d::CensoredMeasure) = _clamp_draw(x, d.lo, d.hi)
@inline _clamp_quantile(x::MeasureBase.NoSMFInverse, ::CensoredMeasure) = x

function MeasureBase.csmf(d::CensoredMeasure, x::Real)
    v, lo, hi = _primal_val(x), map(_primal_val, _bounds_for(typeof(x), d))...
    c_x = MeasureBase.csmf(d.parent, x)
    c_x isa MeasureBase.NoSMF && return c_x
    T = float(promote_type(typeof(c_x), typeof(d.lo), typeof(d.hi), typeof(x)))
    isnan(x) && return convert(T, NaN)
    v >= hi && return zero(T)
    if v < lo
        m = massof(d.parent)
        m isa MeasureBase.AbstractUnknownMass && return convert(T, MeasureBase.csmf(d.parent, convert(T, -Inf)))
        return convert(T, MeasureBase.asnonstatic(m))
    end
    return convert(T, c_x)
end

function MeasureBase.logsmf(d::CensoredMeasure, x::Real)
    v, lo, hi = _primal_val(x), map(_primal_val, _bounds_for(typeof(x), d))...
    ls = MeasureBase.logsmf(d.parent, x)
    ls isa MeasureBase.NoSMF && return MeasureBase._log_smf(smf(d, x))
    T = float(promote_type(typeof(ls), typeof(d.lo), typeof(d.hi), typeof(x)))
    isnan(x) && return convert(T, NaN)
    v < lo && return oftype(zero(T), -Inf)
    if v >= hi
        m = massof(d.parent)
        m isa MeasureBase.AbstractUnknownMass && return convert(T, MeasureBase.logsmf(d.parent, convert(T, Inf)))
        return convert(T, log(float(MeasureBase.asnonstatic(m))))
    end
    return convert(T, ls)
end

function MeasureBase.logcsmf(d::CensoredMeasure, x::Real)
    v, lo, hi = _primal_val(x), map(_primal_val, _bounds_for(typeof(x), d))...
    lc = MeasureBase.logcsmf(d.parent, x)
    lc isa MeasureBase.NoSMF && return MeasureBase._log_smf(MeasureBase.csmf(d, x))
    T = float(promote_type(typeof(lc), typeof(d.lo), typeof(d.hi), typeof(x)))
    isnan(x) && return convert(T, NaN)
    v >= hi && return oftype(zero(T), -Inf)
    if v < lo
        m = massof(d.parent)
        m isa MeasureBase.AbstractUnknownMass && return convert(T, MeasureBase.logcsmf(d.parent, convert(T, -Inf)))
        return convert(T, log(float(MeasureBase.asnonstatic(m))))
    end
    return convert(T, lc)
end

"""
    censor(μ::AbstractMeasure, lo::Real, hi::Real)
    censor(lo::Real, hi::Real)

The measure of `clamp(x, lo, hi)`, where `x` is a draw from `μ`. This describes an instrument with a limited range,
which shows `lo` or `hi` for anything outside. The second form returns a function, for `μ |> censor(lo, hi)`.

The density at `lo` and `hi` is the probability of getting exactly this value. In between, it's the density of `μ`.
To exclude the values outside instead, use [`truncated`](@ref).

```jldoctest
julia> d = censor(Normal(), -1.0, 1.0);

julia> densityof(d, 1.0) ≈ csmf(Normal(), 1.0)
true

julia> densityof(d, 0.3) == densityof(Normal(), 0.3)
true
```
"""
function censor(μ::AbstractMeasure, lo::Real, hi::Real)
    _check_scalar_measure(μ)
    (isnan(lo) || isnan(hi)) &&
        throw(ArgumentError("censor bounds cannot be NaN, got ($lo, $hi)"))
    lo <= hi || throw(ArgumentError("censor requires lo <= hi, got ($lo, $hi)"))
    if lo == hi
        isfinite(lo) || throw(ArgumentError("censor collapsed bound lo == hi must be finite, got $lo"))
        m = massof(μ)
        m isa MeasureBase.AbstractUnknownMass &&
            throw(ArgumentError("censor with lo == hi requires known finite massof(μ)"))
        mv = MeasureBase.asnonstatic(m)
        if !_is_ad_dual(mv) && mv == 1
            return Dirac(lo)
        elseif mv == 0
            return weightedmeasure(oftype(log(one(float(mv))), -Inf), Dirac(lo))
        elseif isfinite(mv) && mv > 0
            return weightedmeasure(log(float(mv)), Dirac(lo))
        end
        throw(ArgumentError("censor with lo == hi requires finite nonnegative massof(μ), got $mv"))
    end
    if isinf(lo) && signbit(lo) && isinf(hi) && !signbit(hi)
        return μ
    end
    return CensoredMeasure(μ, lo, hi)
end

censor(lo::Real, hi::Real) = μ -> censor(μ, lo, hi)
