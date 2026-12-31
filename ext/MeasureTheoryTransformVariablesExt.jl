module MeasureTheoryTransformVariablesExt

using ChangesOfVariables: ChangesOfVariables
using ConstructionBase: constructorof
using InverseFunctions: InverseFunctions
using LinearAlgebra:
    Cholesky,
    Diagonal,
    Factorization,
    LowerTriangular,
    Symmetric,
    UpperTriangular,
    cholesky,
    rank
using LogExpFunctions: LogExpFunctions, logistic
using MappedArrays: MappedArrays
using MeasureBase:
    MeasureBase,
    AbstractMeasure,
    AbstractWeightedMeasure,
    Dirac,
    Half,
    Lebesgue,
    LebesgueBase,
    ParameterizedMeasure,
    PowerMeasure,
    ProductMeasure,
    asmeasure,
    insupportof,
    logdensity_def,
    logdensityof,
    logtwo,
    marginals,
    paramnames,
    proxy,
    rootmeasure,
    testvalue
using PrettyPrinting: PrettyPrinting
using Static: StaticSymbol, static
using TransformVariables: TransformVariables, asℝ, asℝ₊, as𝕀

using MeasureTheory:
    MeasureTheory,
    as,
    asConst,
    asparams,
    tvtransform,
    CorrCholesky,
    Ordered,
    PSDMatrix,
    AffinePushfwd,
    Arcsine,
    Autoregressive,
    MarkovChain,
    Bernoulli,
    Beta,
    BetaBinomial,
    BetaPrime,
    Binomial,
    Categorical,
    Cauchy,
    Chi,
    ChiSq,
    CompoundNormal,
    Dirichlet,
    DirichletMultinomial,
    DiscreteLaplace,
    Exponential,
    For,
    Frechet,
    Gamma,
    GeneralizedNormal,
    Geometric,
    Gumbel,
    InvChiSq,
    InverseGamma,
    InverseGaussian,
    InverseWishart,
    Kumaraswamy,
    LKJCholesky,
    Laplace,
    LogLogistic,
    LogNormal,
    Logistic,
    LogitNormal,
    Lomax,
    MarkovChain,
    Multinomial,
    MvNormal,
    MvStudentT,
    NegativeBinomial,
    Normal,
    NormalInvChiSq,
    OrderStatistic,
    Pareto,
    Poisson,
    Rayleigh,
    ScaleFree,
    ScaledInvChiSq,
    Skellam,
    SkewNormal,
    SnedecorF,
    Sorted,
    StudentT,
    TriangularDist,
    Uniform,
    VonMises,
    Weibull,
    Wishart

const TV = TransformVariables
const Pretty = PrettyPrinting

MeasureTheory.as(args...; kwargs...) = TV.as(args...; kwargs...)
MeasureTheory.as(μ::AbstractMeasure, _data::NamedTuple) = MeasureTheory.as(μ)

###############################################################################
# 1. AsConst (`asConst(x)`)

struct AsConst{T} <: TV.VectorTransform
    value::T
end

MeasureTheory.asConst(x) = AsConst(x)
MeasureTheory.as(d::Dirac) = AsConst(d.x)

TV.dimension(::AsConst) = 0

function TV.transform_with(::TV.NoLogJac, t::AsConst, x, index)
    return (t.value, TV.NoLogJac(), index)
end

function TV.transform_with(flag::TV.LogJac, t::AsConst, x, index)
    return (t.value, TV.logjac_zero(flag, float(eltype(x))), index)
end

TV.inverse_eltype(::AsConst, ::Type) = Union{}
TV.inverse_eltype(::AsConst, x) = Union{}

function TV.inverse_at!(x::AbstractVector, index, t::AsConst, y)
    y == t.value || throw(DomainError(y, "expected constant $(t.value)"))
    return index
end

###############################################################################
# 2. TVTransform & TVInverse (`tvtransform(t)`)

struct TVTransform{T<:TV.AbstractTransform} <: Function
    t::T
end

struct TVInverse{T<:TV.AbstractTransform} <: Function
    t::T
end

MeasureTheory.tvtransform(t::TV.AbstractTransform) = TVTransform(t)
MeasureTheory.tvtransform(f::TV.CallableTransform) = TVTransform(f.x)
MeasureTheory.tvtransform(f::TV.CallableInverse) = TVInverse(f.x)
MeasureTheory.tvtransform(f::Union{TVTransform,TVInverse}) = f

MeasureTheory._as_pushfwd_map(t::TV.AbstractTransform) = tvtransform(t)
MeasureTheory._as_pushfwd_map(f::TV.CallableTransform) = tvtransform(f.x)
MeasureTheory._as_pushfwd_map(f::TV.CallableInverse) = TVInverse(f.x)

Base.:(==)(a::TVTransform, b::TVTransform) = a.t == b.t
Base.isequal(a::TVTransform, b::TVTransform) = isequal(a.t, b.t)
Base.hash(a::TVTransform, h::UInt) = hash(a.t, hash(:TVTransform, h))

Base.:(==)(a::TVInverse, b::TVInverse) = a.t == b.t
Base.isequal(a::TVInverse, b::TVInverse) = isequal(a.t, b.t)
Base.hash(a::TVInverse, h::UInt) = hash(a.t, hash(:TVInverse, h))

Pretty.tile(f::TVTransform) = Pretty.list_layout([Pretty.tile(f.t)]; prefix = :tvtransform)
Pretty.tile(f::TVInverse) = Pretty.list_layout([Pretty.tile(TVTransform(f.t))]; prefix = :inverse)

(f::TVTransform)(x) = TV.transform(f.t, x)
(finv::TVInverse)(y) = TV.inverse(finv.t, y)

InverseFunctions.inverse(f::TVTransform) = TVInverse(f.t)
InverseFunctions.inverse(finv::TVInverse) = TVTransform(finv.t)

function ChangesOfVariables.with_logabsdet_jacobian(f::TVTransform, x)
    return TV.transform_and_logjac(f.t, x)
end

function ChangesOfVariables.with_logabsdet_jacobian(finv::TVInverse, y)
    x = TV.inverse(finv.t, y)
    _, logJ = TV.transform_and_logjac(finv.t, x)
    return (x, -logJ)
end

###############################################################################
# 3. Scalar bound algebra & domain/codomain checks

bounds(::TV.Identity) = (-TV.∞, TV.∞)
bounds(::TV.TVExp) = (0.0, TV.∞)
bounds(::TV.TVLogistic) = (0.0, 1.0)
bounds(::Union{TV.TVShift,TV.TVScale,TV.TVNeg}) = (-TV.∞, TV.∞)
@static if isdefined(TV, :TVSoftPlus)
    bounds(::TV.TVSoftPlus) = (0.0, TV.∞)
end
@static if isdefined(TV, :TVCauchy)
    bounds(::TV.TVCauchy) = (0.0, 1.0)
end
@static if isdefined(TV, :TVInterval)
    bounds(t::TV.TVInterval) = (t.left, t.right)
end

_shift_bound(s, ::TV.Infinity{pos}) where {pos} = TV.Infinity{pos}()
_shift_bound(s, x::Real) = x + s

_scale_bound(c, ::TV.Infinity{pos}) where {pos} = TV.Infinity{pos == (c > 0)}()
_scale_bound(c, x::Real) = c * x

_neg_bound(::TV.Infinity{pos}) where {pos} = TV.Infinity{!pos}()
_neg_bound(x::Real) = -x

_eval_scalar_bound(::TV.Identity, x) = x
_eval_scalar_bound(::TV.TVExp, ::TV.Infinity{false}) = 0.0
_eval_scalar_bound(::TV.TVExp, ::TV.Infinity{true}) = TV.∞
_eval_scalar_bound(::TV.TVExp, x::Real) = exp(x)
_eval_scalar_bound(::TV.TVLogistic, ::TV.Infinity{false}) = 0.0
_eval_scalar_bound(::TV.TVLogistic, ::TV.Infinity{true}) = 1.0
_eval_scalar_bound(::TV.TVLogistic, x::Real) = logistic(x)
@static if isdefined(TV, :TVSoftPlus)
    _eval_scalar_bound(::TV.TVSoftPlus, ::TV.Infinity{false}) = 0.0
    _eval_scalar_bound(::TV.TVSoftPlus, ::TV.Infinity{true}) = TV.∞
    _eval_scalar_bound(::TV.TVSoftPlus, x::Real) = LogExpFunctions.log1pexp(x)
end

_apply_bound(t::TV.TVShift, (lo, hi)) = (_shift_bound(t.shift, lo), _shift_bound(t.shift, hi))
function _apply_bound(t::TV.TVScale, (lo, hi))
    a, b = _scale_bound(t.scale, lo), _scale_bound(t.scale, hi)
    return t.scale >= 0 ? (a, b) : (b, a)
end
_apply_bound(::TV.TVNeg, (lo, hi)) = (_neg_bound(hi), _neg_bound(lo))
function _apply_bound(t::TV.ScalarTransform, (lo, hi))
    a, b = _eval_scalar_bound(t, lo), _eval_scalar_bound(t, hi)
    return (a, b)
end

function bounds(t::TV.CompositeScalarTransform)
    b = (-TV.∞, TV.∞)
    for step in reverse(t.transforms)
        b = _apply_bound(step, b)
    end
    return b
end

function _max_lo_bound(p_lo, lo::Real)
    isnan(lo) && throw(ArgumentError("Invalid lower bound NaN"))
    lo == -Inf && return p_lo
    lo == Inf && return TV.∞
    p_lo isa TV.Infinity{false} && return lo
    p_lo isa TV.Infinity{true} && return TV.∞
    return max(p_lo, lo)
end

function _min_hi_bound(p_hi, hi::Real)
    isnan(hi) && throw(ArgumentError("Invalid upper bound NaN"))
    hi == Inf && return p_hi
    hi == -Inf && return -TV.∞
    p_hi isa TV.Infinity{true} && return hi
    p_hi isa TV.Infinity{false} && return -TV.∞
    return min(p_hi, hi)
end

function _make_scalar_transform(eff_lo, eff_hi)
    if eff_lo isa TV.Infinity{true} ||
       eff_hi isa TV.Infinity{false} ||
       (eff_lo isa Real && eff_hi isa Real && !(eff_lo < eff_hi))
        throw(ArgumentError("Measure has empty interior [$eff_lo, $eff_hi] for TransformVariables.as"))
    end
    eff_lo isa TV.Infinity{false} && eff_hi isa TV.Infinity{true} && return asℝ
    eff_lo isa Real && iszero(eff_lo) && eff_hi isa TV.Infinity{true} && return asℝ₊
    eff_lo isa Real && iszero(eff_lo) && eff_hi isa Real && isone(eff_hi) && return as𝕀
    return TV.as(Real, eff_lo, eff_hi)
end

function _intersect_scalar_bounds(t_parent::TV.ScalarTransform, lo::Real, hi::Real)
    p_lo, p_hi = bounds(t_parent)
    eff_lo = _max_lo_bound(p_lo, lo)
    eff_hi = _min_hi_bound(p_hi, hi)
    return _make_scalar_transform(eff_lo, eff_hi)
end

_above_lo(y::Real, ::TV.Infinity{false}) = true
_above_lo(y::Real, ::TV.Infinity{true}) = false
_above_lo(y::Real, lo::Real) = y > lo

_below_hi(y::Real, ::TV.Infinity{true}) = true
_below_hi(y::Real, ::TV.Infinity{false}) = false
_below_hi(y::Real, hi::Real) = y < hi

function _in_tv_codomain(t::TV.ScalarTransform, y)
    MeasureTheory._isfinite_real(y) || return false
    lo, hi = bounds(t)
    return _above_lo(y, lo) && _below_hi(y, hi)
end

function _in_tv_codomain(t::TV.ArrayTransformation, y)
    y isa AbstractArray && size(y) == t.dims || return false
    return all(yi -> _in_tv_codomain(t.inner_transformation, yi), y)
end

function _in_tv_codomain(t::TV.UnitSimplex, y)
    y isa AbstractVector && length(y) == t.n || return false
    all(MeasureTheory._ispos_real, y) || return false
    s = sum(y)
    return isapprox(s, one(s); rtol = sqrt(eps(float(typeof(s)))))
end

function _in_tv_codomain(t::TV.TransformTuple{<:Tuple}, y)
    y isa Tuple && length(y) == length(t.transformations) || return false
    return all(i -> _in_tv_codomain(t.transformations[i], y[i]), eachindex(t.transformations))
end

function _in_tv_codomain(t::TV.TransformTuple{<:NamedTuple{N}}, y) where {N}
    y isa NamedTuple{N} || return false
    return all(k -> _in_tv_codomain(getfield(t.transformations, k), getfield(y, k)), N)
end

_in_tv_codomain(t::AsConst, y) = y == t.value
_in_tv_codomain(::TV.AbstractTransform, y) = true

_in_tv_domain(::TV.ScalarTransform, x) = MeasureTheory._isfinite_real(x)
function _in_tv_domain(t::TV.VectorTransform, x)
    x isa AbstractVector && length(x) == TV.dimension(t) && all(MeasureTheory._isfinite_real, x)
end
_in_tv_domain(::TV.AbstractTransform, x) = true

@inline _in_tv_image(f::TVTransform, y) = _in_tv_codomain(f.t, y)
@inline _in_tv_image(f::TVInverse, x) = _in_tv_domain(f.t, x)

###############################################################################
# TrajectoryTransform: each step has its own transform, because its support can depend on the earlier steps

struct TrajectoryTransform{D<:Union{MarkovChain,Autoregressive}} <: TV.VectorTransform
    trajectory::D
    dim1::Int  # of the first step
    dim2::Int  # of each later step
end

TrajectoryTransform(d, t1::TV.AbstractTransform, t2::TV.AbstractTransform) =
    TrajectoryTransform(d, TV.dimension(t1), TV.dimension(t2))

Base.:(==)(a::TrajectoryTransform, b::TrajectoryTransform) =
    a.trajectory == b.trajectory && a.dim1 == b.dim1 && a.dim2 == b.dim2
Base.isequal(a::TrajectoryTransform, b::TrajectoryTransform) =
    isequal(a.trajectory, b.trajectory) && a.dim1 == b.dim1 && a.dim2 == b.dim2
Base.hash(t::TrajectoryTransform, h::UInt) =
    hash(t.dim2, hash(t.dim1, hash(t.trajectory, hash(:TrajectoryTransform, h))))

TV.dimension(t::TrajectoryTransform) = t.dim1 + (t.trajectory.n - 1) * t.dim2

_prefix(::MarkovChain) = Union{}[]
_prefix(ar::Autoregressive) = collect(ar.prefix)

function _step_transform(t::TrajectoryTransform, xs, i::Int)
    ti = as(MeasureTheory._step(t.trajectory, xs, i))
    TV.dimension(ti) == (i == 1 ? t.dim1 : t.dim2) || throw(
        ArgumentError("The number of parameters of step $i depends on the earlier steps, so this trajectory has no transform"),
    )
    return ti
end

function TV.transform_with(flag::TV.LogJacFlag, t::TrajectoryTransform, x::AbstractVector, index)
    xs, n = _prefix(t.trajectory), t.trajectory.n
    k = length(xs)
    y, ℓ, index = TV.transform_with(flag, _step_transform(t, xs, 1), x, index)
    xs = copyto!(Vector{promote_type(eltype(xs), typeof(y))}(undef, k + n), xs)
    xs[k + 1] = y
    for i in 2:n
        y, Δℓ, index = TV.transform_with(flag, _step_transform(t, xs, i), x, index)
        xs = MeasureTheory._widen_push_at!(xs, k + i, y, k + n)
        ℓ = addlogjac(ℓ, Δℓ)
    end
    return (k == 0 ? xs : xs[(k + 1):end], ℓ, index)
end

# Pairs of a step's transform and its value
function _steps(t::TrajectoryTransform, y::AbstractVector)
    length(y) == t.trajectory.n ||
        throw(DimensionMismatch("expected length $(t.trajectory.n), got $(length(y))"))
    xs = vcat(_prefix(t.trajectory), y)
    return ((_step_transform(t, xs, i), yi) for (i, yi) in enumerate(y))
end

TV.inverse_eltype(::TrajectoryTransform, ::Type{T}) where {T<:AbstractVector} = _float_eltype(T)
TV.inverse_eltype(::TrajectoryTransform, y::AbstractVector) = _float_eltype(typeof(y))
_float_eltype(::Type{T}) where {T} = Float64
_float_eltype(::Type{T}) where {T<:Real} = isconcretetype(T) ? float(T) : Float64
_float_eltype(::Type{T}) where {T<:AbstractArray} = _float_eltype(eltype(T))

function TV.inverse_at!(x::AbstractVector, index, t::TrajectoryTransform, y::AbstractVector)
    for (ti, yi) in _steps(t, y)
        index = TV.inverse_at!(x, index, ti, yi)
    end
    return index
end

_in_tv_codomain(t::TrajectoryTransform, y) =
    y isa AbstractVector && length(y) == t.trajectory.n &&
    all(((ti, yi),) -> _in_tv_codomain(ti, yi), _steps(t, y))

###############################################################################
# 4. CorrCholeskyTransform (`CorrCholesky(n)`)

const CorrCholeskyUpper = TV.CorrCholeskyFactor

struct CorrCholeskyTransform <: TV.VectorTransform
    n::Int

    function CorrCholeskyTransform(n::Integer)
        (!(n isa Bool) && n >= 0) ||
            throw(ArgumentError("CorrCholesky requires a non-negative integer dimension, got $n"))
        return new(Int(n))
    end
end

MeasureTheory.CorrCholesky(n::Integer) = CorrCholeskyTransform(n)
Base.show(io::IO, t::CorrCholeskyTransform) = print(io, "CorrCholesky(", t.n, ")")

TV.dimension(t::CorrCholeskyTransform) = t.n <= 1 ? 0 : TV.dimension(CorrCholeskyUpper(t.n))

function TV.transform_with(flag::TV.LogJacFlag, t::CorrCholeskyTransform, x::AbstractVector, index)
    if t.n == 0
        FT = float(eltype(x))
        return Cholesky(UpperTriangular(Matrix{FT}(undef, 0, 0)), 'U', 0), TV.logjac_zero(flag, FT), index
    end
    U, ℓ, index = TV.transform_with(flag, CorrCholeskyUpper(t.n), x, index)
    return Cholesky(U, 'U', 0), ℓ, index
end

TV.inverse_eltype(::CorrCholeskyTransform, ::Type{T}) where {T<:AbstractMatrix} = float(eltype(T))
TV.inverse_eltype(::CorrCholeskyTransform, ::Type{T}) where {T<:Cholesky} = float(eltype(T))
TV.inverse_eltype(::CorrCholeskyTransform, x::AbstractMatrix) = float(eltype(x))
TV.inverse_eltype(::CorrCholeskyTransform, x::Cholesky) = float(eltype(x))

function TV.inverse_at!(x::AbstractVector, index, t::CorrCholeskyTransform, L::LowerTriangular)
    t.n <= 1 && return index
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), UpperTriangular(L'))
end
function TV.inverse_at!(x::AbstractVector, index, t::CorrCholeskyTransform, U::UpperTriangular)
    t.n <= 1 && return index
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), U)
end
function TV.inverse_at!(x::AbstractVector, index, t::CorrCholeskyTransform, D::Diagonal)
    t.n <= 1 && return index
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), UpperTriangular(D))
end
function TV.inverse_at!(x::AbstractVector, index, t::CorrCholeskyTransform, C::Cholesky)
    return TV.inverse_at!(x, index, t, C.UL)
end

_in_tv_codomain(t::CorrCholeskyTransform, y) = MeasureTheory._is_valid_corr_cholesky(y, t.n)
_tv_default_varsize(f::TVTransform{CorrCholeskyTransform}) = (f.t.n, f.t.n)

@inline function MeasureBase.basemeasure(
    ν::MeasureBase.PushforwardMeasure{
        <:TVTransform{CorrCholeskyTransform},
        <:TVInverse{CorrCholeskyTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    k = ν.f.t.n
    return MeasureBase.OpaqueRoot(MeasureTheory._CorrCholeskyTag(), (k, k), TV.dimension(ν.f.t))
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVTransform{CorrCholeskyTransform},
        <:TVInverse{CorrCholeskyTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(true)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{CorrCholeskyTransform},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    k = f.t.n
    expected = MeasureBase.OpaqueRoot(MeasureTheory._CorrCholeskyTag(), (k, k), TV.dimension(f.t))
    MeasureBase._equal_roots(rootmeasure(μ), expected) && return style
    r isa MeasureBase._NoAmbientVolume && return MeasureBase._style_for_root(style, r)
    return MeasureBase.PushfwdRootMeasure()
end

@inline function MeasureBase.basemeasure(
    μ::MeasureBase.PushforwardMeasure{
        <:TVInverse{CorrCholeskyTransform},
        <:TVTransform{CorrCholeskyTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    return LebesgueBase()^TV.dimension(μ.f.t)
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVInverse{CorrCholeskyTransform},
        <:TVTransform{CorrCholeskyTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(false)

###############################################################################
# 5. OrderedTransform (`Ordered(transformation, dim)` / `Ordered(dim)`)

struct OrderedTransform{T<:TV.AbstractTransform} <: TV.VectorTransform
    transformation::T
    dim::Int

    function OrderedTransform{T}(transformation::T, dim::Integer) where {T<:TV.AbstractTransform}
        TV.dimension(transformation) == 1 ||
            throw(ArgumentError("Ordered requires a 1D scalar inner transform, got dimension $(TV.dimension(transformation))"))
        (!(dim isa Bool) && dim >= 0) ||
            throw(ArgumentError("Ordered requires a non-negative integer dimension, got $dim"))
        return new{T}(transformation, Int(dim))
    end
end

MeasureTheory.Ordered(t::T, dim::Integer) where {T<:TV.AbstractTransform} =
    OrderedTransform{T}(t, dim)
MeasureTheory.Ordered(n::Integer) = MeasureTheory.Ordered(asℝ, n)

Base.show(io::IO, t::OrderedTransform) =
    print(io, "Ordered(", t.transformation, ", ", t.dim, ")")

TV.dimension(t::OrderedTransform) = t.dim

addlogjac(ℓ, Δℓ) = ℓ + Δℓ
addlogjac(::TV.NoLogJac, Δℓ) = TV.NoLogJac()

const OrderedΔx = -8.0

function _in_tv_codomain(t::OrderedTransform, y)
    y isa AbstractVector && length(y) == t.dim || return false
    for i in eachindex(y)
        _in_tv_codomain(t.transformation, y[i]) || return false
        i > firstindex(y) && !(y[i - 1] < y[i]) && return false
    end
    return true
end

function TV.transform_with(flag::TV.LogJacFlag, t::OrderedTransform, x_in, index::T) where {T}
    transformation, len = (t.transformation, t.dim)
    FT = float(eltype(x_in))
    if len == 0
        return (similar(x_in, FT, 0), TV.logjac_zero(flag, FT), index)
    end

    (lo_raw, hi_raw) = bounds(transformation)
    lo = lo_raw isa Real && !(lo_raw isa AbstractFloat) ? FT(lo_raw) :
         (lo_raw isa Float64 && FT === Float32 ? FT(lo_raw) : lo_raw)
    hi = hi_raw isa Real && !(hi_raw isa AbstractFloat) ? FT(hi_raw) :
         (hi_raw isa Float64 && FT === Float32 ? FT(hi_raw) : hi_raw)

    Δx = oftype(zero(FT), OrderedΔx)
    f_shift = Base.Fix2(+, Δx)
    Tx = typeof(zero(eltype(x_in)) + Δx)
    x = MappedArrays.ReadonlyMappedArray{Tx,ndims(x_in),typeof(x_in),typeof(f_shift)}(f_shift, x_in)

    (y1, ℓ, _) = TV.transform_with(flag, TV.as(Real, lo, hi), x, index)
    y = similar(x_in, typeof(y1), len)
    @inbounds y[1] = y1
    index += 1

    @inbounds for i in 2:len
        if hi isa Real && !(y[i - 1] < hi)
            y[i] = y[i - 1]
            Δℓ = flag isa TV.LogJac ? oftype(float(y1), -Inf) : TV.NoLogJac()
        else
            (y[i], Δℓ, _) = TV.transform_with(flag, TV.as(Real, y[i - 1], hi), x, index)
        end
        ℓ = addlogjac(ℓ, Δℓ)
        index += 1
    end

    return (y, ℓ, index)
end

TV.inverse_eltype(::OrderedTransform, ::Type{T}) where {T<:AbstractVector} = float(eltype(T))
TV.inverse_eltype(::OrderedTransform, y::AbstractVector) = float(eltype(y))

function TV.inverse_at!(x::AbstractVector, index, t::OrderedTransform, y::AbstractVector)
    length(y) == t.dim || throw(DimensionMismatch("expected length $(t.dim), got $(length(y))"))
    t.dim == 0 && return index
    (lo, hi) = bounds(t.transformation)
    Δx = convert(eltype(x), OrderedΔx)

    @inbounds x[index] = TV.inverse(TV.as(Real, lo, hi), y[1]) - Δx
    index += 1

    @inbounds for i in 2:length(y)
        x[index] = TV.inverse(TV.as(Real, y[i - 1], hi), y[i]) - Δx
        index += 1
    end
    return index
end

###############################################################################
# 6. PSDMatrixTransform (`PSDMatrix(p)`)

struct PSDMatrixTransform <: TV.VectorTransform
    dim_mat::Int

    function PSDMatrixTransform(p::Integer)
        (!(p isa Bool) && p >= 0) ||
            throw(ArgumentError("PSDMatrix requires a nonnegative integer dimension, got $p"))
        return new(Int(p))
    end
end

MeasureTheory.PSDMatrix(p::Integer) = PSDMatrixTransform(p)
Base.show(io::IO, t::PSDMatrixTransform) = print(io, "PSDMatrix(", t.dim_mat, ")")

TV.dimension(t::PSDMatrixTransform) = (t.dim_mat * (t.dim_mat + 1)) ÷ 2

_in_tv_codomain(t::PSDMatrixTransform, X) = MeasureTheory._is_spd_matrix(X, t.dim_mat)

function TV.transform_with(flag::TV.LogJacFlag, t::PSDMatrixTransform, x, index::T) where {T}
    p = t.dim_mat
    FT = float(eltype(x))
    if p == 0
        return (Matrix{FT}(undef, 0, 0), TV.logjac_zero(flag, FT), index)
    end
    L = zeros(FT, p, p)
    ℓ = flag isa TV.LogJac ? FT(p) * FT(logtwo) : TV.NoLogJac()
    idx = index
    @inbounds for j in 1:p
        z_jj = x[idx]
        idx += 1
        L[j, j] = exp(z_jj)
        if flag isa TV.LogJac
            ℓ = ℓ + (p - j + 2) * z_jj
        end
        for i in (j + 1):p
            L[i, j] = x[idx]
            idx += 1
        end
    end
    X = L * L'
    @inbounds for j in 1:p, i in 1:(j - 1)
        avg = (X[i, j] + X[j, i]) / 2
        X[i, j] = avg
        X[j, i] = avg
    end
    return (X, ℓ, idx)
end

TV.inverse_eltype(::PSDMatrixTransform, ::Type{M}) where {M<:AbstractMatrix} = float(eltype(M))
TV.inverse_eltype(::PSDMatrixTransform, X::AbstractMatrix) = float(eltype(X))
TV.inverse_eltype(::PSDMatrixTransform, ::Type{C}) where {C<:Cholesky} = float(eltype(C))
TV.inverse_eltype(::PSDMatrixTransform, C::Cholesky) = float(eltype(C))

function _psd_inverse_from_lower!(x::AbstractVector, index, p::Int, L::AbstractMatrix)
    idx = index
    @inbounds for j in 1:p
        x[idx] = log(L[j, j])
        idx += 1
        for i in (j + 1):p
            x[idx] = L[i, j]
            idx += 1
        end
    end
    return idx
end

function TV.inverse_at!(x::AbstractVector, index, t::PSDMatrixTransform, X::AbstractMatrix)
    p = t.dim_mat
    size(X) == (p, p) ||
        throw(DimensionMismatch("expected ($p, $p) matrix, got $(size(X))"))
    p == 0 && return index
    C = cholesky(Symmetric(X isa Matrix ? X : Matrix(X)))
    return _psd_inverse_from_lower!(x, index, p, MeasureTheory.getL(C))
end

function TV.inverse_at!(x::AbstractVector, index, t::PSDMatrixTransform, C::Cholesky)
    p = t.dim_mat
    size(C, 1) == p ||
        throw(DimensionMismatch("expected ($p, $p) Cholesky factor, got $(size(C))"))
    p == 0 && return index
    return _psd_inverse_from_lower!(x, index, p, MeasureTheory.getL(C))
end

@inline function MeasureBase.basemeasure(
    ν::MeasureBase.PushforwardMeasure{
        <:TVTransform{PSDMatrixTransform},
        <:TVInverse{PSDMatrixTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    p = ν.f.t.dim_mat
    return MeasureBase.OpaqueRoot(MeasureTheory._SPDMatricesTag(), (p, p), TV.dimension(ν.f.t))
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVTransform{PSDMatrixTransform},
        <:TVInverse{PSDMatrixTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(true)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{PSDMatrixTransform},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    p = f.t.dim_mat
    expected = MeasureBase.OpaqueRoot(MeasureTheory._SPDMatricesTag(), (p, p), TV.dimension(f.t))
    MeasureBase._equal_roots(rootmeasure(μ), expected) && return style
    r isa MeasureBase._NoAmbientVolume && return MeasureBase._style_for_root(style, r)
    return MeasureBase.PushfwdRootMeasure()
end

@inline function MeasureBase.basemeasure(
    μ::MeasureBase.PushforwardMeasure{
        <:TVInverse{PSDMatrixTransform},
        <:TVTransform{PSDMatrixTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    return LebesgueBase()^TV.dimension(μ.f.t)
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVInverse{PSDMatrixTransform},
        <:TVTransform{PSDMatrixTransform},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(false)

###############################################################################
# 7. PushforwardMeasure integration for TVTransform / TVInverse

_tv_default_varsize(::TVTransform{<:TV.ScalarTransform}) = ()
_tv_default_varsize(f::TVTransform{<:TV.ArrayTransformation{<:TV.ScalarTransform}}) = f.t.dims
_tv_default_varsize(f::TVTransform{<:TV.UnitSimplex}) = (f.t.n,)
_tv_default_varsize(f::TVTransform{<:OrderedTransform}) = (f.t.dim,)
_tv_default_varsize(f::TVTransform{PSDMatrixTransform}) = (f.t.dim_mat, f.t.dim_mat)
function _tv_default_varsize(f::TVTransform{<:TrajectoryTransform})
    sz = MeasureBase.mspace_flatsize(f.t.trajectory)
    return sz isa Tuple ? sz : nothing
end
_tv_default_varsize(::TVTransform) = nothing

_tv_default_varsize(::TVInverse{<:TV.ScalarTransform}) = ()
_tv_default_varsize(f::TVInverse{<:TV.VectorTransform}) = (TV.dimension(f.t),)
_tv_default_varsize(::TVInverse) = nothing

@inline function MeasureBase.pushfwd(
    f::Union{TVTransform,TVInverse},
    μ;
    varsize = _tv_default_varsize(f),
)
    MeasureBase._pushfwd_impl(
        f,
        asmeasure(μ),
        MeasureBase.AdaptRootMeasure(),
        MeasureBase._declared_varsize(varsize),
    )
end

@inline function MeasureBase.pushfwd(
    f::Union{TVTransform,TVInverse},
    μ,
    style::MeasureBase.PushFwdStyle;
    varsize = _tv_default_varsize(f),
)
    MeasureBase._pushfwd_impl(
        f,
        asmeasure(μ),
        style,
        MeasureBase._declared_varsize(varsize),
    )
end

@inline function MeasureBase.basemeasure(
    ν::MeasureBase.PushforwardMeasure{
        <:TVTransform{<:TV.UnitSimplex},
        <:TVInverse{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    return Lebesgue(MeasureBase.StdSimplex(ν.f.t.n))
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVTransform{<:TV.UnitSimplex},
        <:TVInverse{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(true)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{<:TV.UnitSimplex},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._NoAmbientVolume && return MeasureBase._style_for_root(style, r)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    expected = Lebesgue(MeasureBase.StdSimplex(f.t.n))
    return MeasureBase._equal_roots(rootmeasure(μ), expected) ?
           style :
           MeasureBase.PushfwdRootMeasure()
end

@inline function MeasureBase.basemeasure(
    μ::MeasureBase.PushforwardMeasure{
        <:TVInverse{<:TV.UnitSimplex},
        <:TVTransform{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    return LebesgueBase()^TV.dimension(μ.f.t)
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVInverse{<:TV.UnitSimplex},
        <:TVTransform{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(false)

const _TVPushfwdPair{M,S} = Union{
    MeasureBase.PushforwardMeasure{<:TVTransform,<:TVInverse,M,S},
    MeasureBase.PushforwardMeasure{<:TVInverse,<:TVTransform,M,S},
}

for S in (
    MeasureBase.AdaptRootMeasure,
    MeasureBase.PushfwdRootMeasure,
    MeasureBase._LocalRootMeasure,
)
    @eval @inline function MeasureBase.insupportof(ν::_TVPushfwdPair{M,$S}, y) where {M}
        _in_tv_image(ν.f, y) || return false
        return insupportof(ν.origin, ν.finv(y))
    end
end

@inline function MeasureBase._relative_support(
    ν::_TVPushfwdPair{M,S},
    y,
) where {M,S<:MeasureBase.PushFwdStyle}
    _in_tv_image(ν.f, y) || return false
    return MeasureBase._relative_support(ν.origin, ν.finv(y))
end

@inline function MeasureBase.localmeasure(
    ν::_TVPushfwdPair{M,S},
    y,
) where {M,S<:Union{MeasureBase.AdaptRootMeasure,MeasureBase.PushfwdRootMeasure}}
    _in_tv_image(ν.f, y) || return ν
    return MeasureBase._local_pushfwd(
        ν,
        MeasureBase.localmeasure(ν.origin, MeasureBase._pushfwd_preimage(ν, y)),
        ν.style,
    )
end

@inline function MeasureBase.localmeasure(
    ν::_TVPushfwdPair{M,MeasureBase._LocalRootMeasure},
    y,
) where {M}
    x = _in_tv_image(ν.f, y) ? MeasureBase._pushfwd_preimage(ν, y) : testvalue(ν.origin)
    return MeasureBase._local_pushfwd(ν, MeasureBase.localmeasure(ν.origin, x), ν.style)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase._LocalRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return MeasureTheory._neg_inf(y)
    return logdensityof(MeasureBase.localmeasure(ν, y), y)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase.AdaptRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return MeasureTheory._neg_inf(y)
    x, inv_ladj = ChangesOfVariables.with_logabsdet_jacobian(ν.finv, y)
    return MeasureBase._combine_logd_with_ladj(logdensityof(ν.origin, x), inv_ladj)
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{M,MeasureBase.AdaptRootMeasure},
    y,
) where {M}
    return MeasureBase.logdensityof_impl(ν, y)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase.PushfwdRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return MeasureTheory._neg_inf(y)
    return logdensityof(ν.origin, ν.finv(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{LebesgueBase,MeasureBase.PushfwdRootMeasure},
    y,
)
    return zero(MeasureBase._logd_numtype(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{<:MeasureBase.PowerMeasure{LebesgueBase},MeasureBase.PushfwdRootMeasure},
    y,
)
    return zero(MeasureBase._logd_numtype(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{M,MeasureBase.PushfwdRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return MeasureTheory._neg_inf(y)
    return logdensity_def(ν.origin, ν.finv(y))
end

@inline function _tv_nan_std(ν, y)
    T = float(MeasureBase._logd_numtype(y))
    MeasureBase.mspace_ndims(typeof(ν)) === 0 && return T(NaN)
    return fill(T(NaN), MeasureBase.getdof(ν))
end

@inline function MeasureBase.transport_to_std(
    ::Type{S},
    ν::_TVPushfwdPair{M,Style},
    y,
) where {S<:MeasureBase.StdMeasure,M,Style<:MeasureBase.PushFwdStyle}
    _in_tv_image(ν.f, y) || return _tv_nan_std(ν, y)
    return MeasureBase.transport_to_std(S, ν.origin, ν.finv(y))
end

###############################################################################
# 8. `as(μ)` Variate Support Transforms

MeasureTheory.as(::Half) = asℝ₊
MeasureTheory.as(::Lebesgue) = asℝ
MeasureTheory.as(d::Lebesgue{<:MeasureBase.IntervalSets.AbstractInterval}) =
    _intersect_scalar_bounds(asℝ, minimum(d.domain), maximum(d.domain))
MeasureTheory.as(μ::AbstractWeightedMeasure) = as(μ.base)

function MeasureTheory.as(μ::MeasureBase.SuperpositionMeasure)
    ts = map(as, μ.components)
    all(==(first(ts)), ts) ||
        throw(ArgumentError("The components of a mixture must share a domain, got transforms $ts"))
    return first(ts)
end
MeasureTheory.as(m::MeasureBase.AsMeasure) = as(m.obj)
MeasureTheory.as(s::Sorted) = Ordered(as(s.μ), s.n)
MeasureTheory.as(d::OrderStatistic) = as(d.μ)

function MeasureTheory.as(d::MeasureBase.TruncatedMeasure)
    return _intersect_scalar_bounds(as(d.parent), d.lo, d.hi)
end

function MeasureTheory.as(
    d::MeasureBase.RestrictedMeasure{
        <:Base.Fix2{typeof(in),<:MeasureBase.IntervalSets.AbstractInterval},
    },
)
    iv = d.predicate.x
    lo = MeasureBase.IntervalSets.leftendpoint(iv)
    hi = MeasureBase.IntervalSets.rightendpoint(iv)
    return _intersect_scalar_bounds(as(d.base), lo, hi)
end

function MeasureTheory.as(ν::MeasureBase.PushforwardMeasure{<:TVTransform,<:TVInverse})
    t_inner = as(ν.origin)
    if t_inner isa TV.Identity ||
       (t_inner isa TV.ArrayTransformation && t_inner.inner_transformation isa TV.Identity)
        return ν.f.t
    elseif ν.f.t isa TV.ScalarTransform && t_inner isa TV.ScalarTransform
        return TV.CompositeScalarTransform((ν.f.t, t_inner))
    end
    throw(ArgumentError("as not implemented for PushforwardMeasure with inner transform $(typeof(t_inner))"))
end

function MeasureTheory.as(μ::MeasureBase.PushforwardMeasure{<:TVInverse,<:TVTransform})
    as(μ.origin) == μ.f.t &&
        return TV.dimension(μ.f.t) == 1 ? asℝ : TV.as(Array, TV.dimension(μ.f.t))
    throw(ArgumentError("as not implemented for Pullback with target transform $(typeof(as(μ.origin)))"))
end

function MeasureTheory.as(ν::MeasureBase.PushforwardMeasure{<:TV.CallableTransform})
    t_inner = as(ν.origin)
    if t_inner isa TV.Identity ||
       (t_inner isa TV.ArrayTransformation && t_inner.inner_transformation isa TV.Identity)
        return ν.f.x
    elseif ν.f.x isa TV.ScalarTransform && t_inner isa TV.ScalarTransform
        return TV.CompositeScalarTransform((ν.f.x, t_inner))
    end
    throw(ArgumentError("as not implemented for PushforwardMeasure with inner transform $(typeof(t_inner))"))
end

MeasureTheory.as(ν::MeasureBase.PushforwardMeasure) = ν.f ∘ as(ν.origin)

function _affine_shift_scale_bounds(t_parent::TV.ScalarTransform, f::MeasureTheory.AffineTransform{N}) where {N}
    (lo, hi) = bounds(t_parent)
    if :σ in N
        c = f.σ
        MeasureTheory._isfinite_real(c) && !iszero(c) ||
            throw(ArgumentError("as(::AffinePushfwd) requires finite non-zero scalar scale σ"))
        a, b = _scale_bound(c, lo), _scale_bound(c, hi)
        lo, hi = c > 0 ? (a, b) : (b, a)
    elseif :λ in N
        lam = f.λ
        MeasureTheory._isfinite_real(lam) && !iszero(lam) ||
            throw(ArgumentError("as(::AffinePushfwd) requires finite non-zero scalar inverse-scale λ"))
        c = inv(lam)
        a, b = _scale_bound(c, lo), _scale_bound(c, hi)
        lo, hi = c > 0 ? (a, b) : (b, a)
    end
    if :μ in N
        MeasureTheory._isfinite_real(f.μ) ||
            throw(ArgumentError("as(::AffinePushfwd) requires finite scalar shift μ"))
        lo, hi = _shift_bound(f.μ, lo), _shift_bound(f.μ, hi)
    end
    return _make_scalar_transform(lo, hi)
end

function MeasureTheory.as(d::AffinePushfwd{N}) where {N}
    sz = size(d)
    if sz === ()
        return _affine_shift_scale_bounds(as(parent(d)), getfield(d, :f))
    end
    f = getfield(d, :f)
    if length(sz) == 1
        m = only(sz)
        ps = size(parent(d))
        if ps !== () && only(ps) == m && MeasureTheory.rank(f) == m
            tp = as(parent(d))
            if tp isa TV.ArrayTransformation && tp.inner_transformation isa TV.Identity
                return TV.as(Array, asℝ, m)
            end
        elseif ps === ()
            tp = as(parent(d))
            tp isa TV.Identity && return TV.as(Array, asℝ, m)
        end
        throw(ArgumentError("TransformVariables.as requires a full-rank Euclidean AffinePushfwd, got size $sz over $(typeof(parent(d)))"))
    end
    tp = as(parent(d))
    if tp isa TV.Identity ||
       (tp isa TV.ArrayTransformation && tp.inner_transformation isa TV.Identity)
        return TV.as(Array, asℝ, sz...)
    end
    throw(ArgumentError("TransformVariables.as not implemented for AffinePushfwd of size $sz over $(typeof(parent(d)))"))
end

function MeasureTheory.as(d::PowerMeasure)
    return TV.as(Array, as(d.parent), length.(d.axes)...)
end

function MeasureTheory.as(d::ProductMeasure{<:AbstractArray{<:Dirac}})
    return asConst(testvalue.(marginals(d)))
end

function MeasureTheory.as(d::ProductMeasure{A}) where {A<:AbstractArray}
    m = marginals(d)
    isempty(m) && return TV.as(Array, asℝ, size(m)...)
    ts = map(as, m)
    t1 = first(ts)
    all(==(t1), ts) ||
        throw(ArgumentError("as(::ProductMeasure) over an array requires identical marginal transforms"))
    return TV.as(Array, t1, size(ts)...)
end

function MeasureTheory.as(d::ProductMeasure{A}) where {A<:MappedArrays.ReadonlyMappedArray}
    m = marginals(d)
    isempty(m) && return TV.as(Array, asℝ, size(m)...)
    t1 = as(first(m))
    all(mi -> as(mi) == t1, m) ||
        throw(ArgumentError("as(::ProductMeasure) over a mapped array requires identical marginal transforms"))
    return TV.as(Array, t1, size(m)...)
end

MeasureTheory.as(d::ProductMeasure{T}) where {T<:Tuple} = TV.as(map(as, d.marginals))
MeasureTheory.as(d::ProductMeasure{<:NamedTuple}) = TV.as(map(as, marginals(d)))

function MeasureTheory.as(d::ProductMeasure{<:Base.Generator})
    ms = collect(marginals(d))
    isempty(ms) && return TV.as(Array, asℝ, 0)
    t1 = as(first(ms))
    all(mi -> as(mi) == t1, ms) ||
        throw(ArgumentError("as(::ProductMeasure) over a generator requires identical marginal transforms"))
    return TV.as(Array, t1, size(ms)...)
end

function MeasureTheory.as(d::For)
    ms = collect(marginals(d))
    sz = Base.IteratorSize(typeof(marginals(d))) isa Union{Base.HasShape,Base.HasLength} ?
         size(marginals(d)) : size(ms)
    isempty(ms) && return TV.as(Array, asℝ, sz...)
    t1 = as(first(ms))
    all(mi -> as(mi) == t1, ms) ||
        throw(ArgumentError("as(::For) requires identical marginal transforms across indices"))
    return TV.as(Array, t1, sz...)
end

# The transform of every step, or `nothing` if the types don't show that it's always the same
@inline _step_as(k, x) = as(k(x))
@inline _steps_as(::Type{K}, ::Type{X}) where {K,X} =
    MeasureTheory._instance(Core.Compiler.return_type(_step_as, Tuple{K,X}))

function MeasureTheory.as(mc::MarkovChain)
    t1 = as(mc.initial)
    (mc.n == 1 || _steps_as(MeasureTheory._steptypes(mc)...) === t1) && return TV.as(Array, t1, mc.n)
    return TrajectoryTransform(mc, t1, as(mc.transition(testvalue(mc.initial))))
end

function MeasureTheory.as(ar::Autoregressive)
    ctx = collect(ar.prefix)
    d1 = ar.kernel(ctx)
    t1 = as(d1)
    (ar.n <= 1 || _steps_as(MeasureTheory._steptypes(ar)...) === t1) && return TV.as(Array, t1, ar.n)
    return TrajectoryTransform(ar, t1, as(ar.kernel(vcat(ctx, [testvalue(d1)]))))
end

MeasureTheory.as(::Arcsine{()}) = as𝕀
MeasureTheory.as(d::Arcsine{(:a, :b)}) = TV.as(Real, d.a, d.b)
MeasureTheory.as(::Beta) = as𝕀
MeasureTheory.as(::BetaPrime) = asℝ₊
MeasureTheory.as(::Cauchy) = asℝ
MeasureTheory.as(::Chi) = asℝ₊
MeasureTheory.as(::ChiSq) = asℝ₊
MeasureTheory.as(d::CompoundNormal) = TV.as(Array, asℝ, Int(d.n))
MeasureTheory.as(μ::Dirichlet) = TV.UnitSimplex(MeasureTheory._dirichlet_len(μ))
MeasureTheory.as(::Exponential) = asℝ₊
MeasureTheory.as(::Frechet) = asℝ₊
MeasureTheory.as(d::Frechet{(:k, :μ, :σ)}) = TV.as(Real, d.μ, TV.∞)
MeasureTheory.as(::Gamma) = asℝ₊
MeasureTheory.as(::GeneralizedNormal) = asℝ
MeasureTheory.as(::Gumbel) = asℝ
MeasureTheory.as(::InvChiSq) = asℝ₊
MeasureTheory.as(::InverseGamma) = asℝ₊
MeasureTheory.as(::InverseGaussian) = asℝ₊
MeasureTheory.as(d::InverseWishart) = PSDMatrix(MeasureTheory._invwishart_dim(d))
MeasureTheory.as(::Kumaraswamy) = as𝕀
MeasureTheory.as(d::LKJCholesky) = CorrCholesky(d.k)
MeasureTheory.as(::Laplace) = asℝ
MeasureTheory.as(::LogLogistic) = asℝ₊
MeasureTheory.as(::LogNormal) = asℝ₊
MeasureTheory.as(::Logistic) = asℝ
MeasureTheory.as(::LogitNormal) = as𝕀
MeasureTheory.as(::Lomax) = asℝ₊

MeasureTheory.as(d::MvNormal{(:μ,)}) = TV.as(Array, length(d.μ))
MeasureTheory.as(d::MvNormal{(:Σ,),Tuple{C}}) where {C<:Cholesky} = TV.as(Array, size(d.Σ, 1))
MeasureTheory.as(d::MvNormal{(:Λ,),Tuple{C}}) where {C<:Cholesky} = TV.as(Array, size(d.Λ, 1))
MeasureTheory.as(d::MvNormal{(:μ, :Σ),<:Tuple{T,C}}) where {T,C<:Cholesky} = TV.as(Array, size(d.Σ, 1))
MeasureTheory.as(d::MvNormal{(:μ, :Λ),<:Tuple{T,C}}) where {T,C<:Cholesky} = TV.as(Array, size(d.Λ, 1))
function MeasureTheory.as(d::MvNormal)
    p = proxy(d)
    m = only(size(p))
    k = only(MeasureTheory.supportdim(d))
    if m == k && MeasureTheory.rank(getfield(p, :f)) == m
        return TV.as(Array, m)
    end
    throw(ArgumentError("TransformVariables.as requires a full-dimensional full-rank MvNormal (ambient dim $m, rank $(MeasureTheory.rank(getfield(p, :f))))"))
end

function MeasureTheory.as(d::MvStudentT)
    p = proxy(d)
    k = MeasureTheory.supportdim(d)
    m = only(size(p))
    if m == k && MeasureTheory.rank(getfield(p, :f)) == m
        return TV.as(Array, m)
    end
    throw(ArgumentError("TransformVariables.as requires a full-dimensional full-rank MvStudentT"))
end

MeasureTheory.as(::Normal) = asℝ
MeasureTheory.as(::NormalInvChiSq) = TV.as((μ = asℝ, σ = asℝ₊))
MeasureTheory.as(::Pareto{()}) = TV.as(Real, 1.0, TV.∞)
MeasureTheory.as(::Pareto{(:k,)}) = TV.as(Real, 1.0, TV.∞)
MeasureTheory.as(d::Pareto{(:k, :a)}) = TV.as(Real, d.a, TV.∞)
MeasureTheory.as(::Rayleigh) = asℝ₊
MeasureTheory.as(::ScaleFree) = asℝ₊
MeasureTheory.as(::ScaledInvChiSq) = asℝ₊
MeasureTheory.as(::SkewNormal) = asℝ
MeasureTheory.as(::SnedecorF) = asℝ₊
MeasureTheory.as(::StudentT) = asℝ
MeasureTheory.as(d::TriangularDist) = TV.as(Real, d.a, d.b)
MeasureTheory.as(::Uniform{()}) = as𝕀
function MeasureTheory.as(d::Uniform{(:a, :b)})
    d.a < d.b || throw(ArgumentError("Uniform(a, b) requires a < b for TransformVariables.as, got ($(d.a), $(d.b))"))
    return TV.as(Real, d.a, d.b)
end
MeasureTheory.as(::VonMises{()}) = TV.as(Real, -π, π)
MeasureTheory.as(::VonMises{(:κ,)}) = TV.as(Real, -π, π)
MeasureTheory.as(d::VonMises{(:μ, :κ)}) = TV.as(Real, d.μ - π, d.μ + π)
MeasureTheory.as(::Weibull) = asℝ₊
MeasureTheory.as(d::Wishart) = PSDMatrix(MeasureTheory._wishart_dim(d))

###############################################################################
# 9. `asparams` Parameter Bijections

function MeasureTheory.asparams(μ::M, v::StaticSymbol) where {M<:ParameterizedMeasure}
    return asparams(constructorof(M), v)
end

MeasureTheory.asparams(μ, s::Symbol) = asparams(μ, static(s))
MeasureTheory.asparams(M::Type{A}) where {A<:AbstractMeasure} = asparams(M, NamedTuple())

function MeasureTheory.asparams(::Type{M}, constraints::NamedTuple{N}) where {N,M<:ParameterizedMeasure}
    thekeys = Tuple(k for k in paramnames(M) if k ∉ N)
    t1 = NamedTuple{thekeys}(Tuple(asparams(M, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{N}(map(asConst, values(constraints)))
    C = constructorof(M)
    ordered_transforms = NamedTuple{paramnames(M)}(merge(t1, t2))
    return TV.as(ordered_transforms)
end

function MeasureTheory.asparams(μ::M, constraints::NamedTuple{N} = NamedTuple()) where {N,M<:ParameterizedMeasure}
    thekeys = Tuple(k for k in paramnames(M) if k ∉ N)
    t1 = NamedTuple{thekeys}(Tuple(asparams(μ, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{N}(map(asConst, values(constraints)))
    ordered_transforms = NamedTuple{paramnames(M)}(merge(t1, t2))
    return TV.as(ordered_transforms)
end

MeasureTheory.asparams(d::AffinePushfwd, ::StaticSymbol{:μ}) =
    hasproperty(d, :μ) && d.μ isa AbstractArray ? TV.as(Array, asℝ, size(d.μ)...) : asℝ
MeasureTheory.asparams(d::AffinePushfwd, ::StaticSymbol{:σ}) =
    hasproperty(d, :σ) && d.σ isa AbstractArray ? TV.as(Array, asℝ, size(d.σ)...) : asℝ₊
MeasureTheory.asparams(d::AffinePushfwd, ::StaticSymbol{:λ}) =
    hasproperty(d, :λ) && d.λ isa AbstractArray ? TV.as(Array, asℝ, size(d.λ)...) : asℝ₊
MeasureTheory.asparams(d::AffinePushfwd, s::StaticSymbol) = asparams(parent(d), s)

MeasureTheory.asparams(::Type{<:AffinePushfwd{N,M}}, ::StaticSymbol{:μ}) where {N,M} = asℝ
MeasureTheory.asparams(::Type{<:AffinePushfwd{N,M}}, ::StaticSymbol{:σ}) where {N,M} = asℝ₊
MeasureTheory.asparams(::Type{<:AffinePushfwd{N,M}}, ::StaticSymbol{:λ}) where {N,M} = asℝ₊
MeasureTheory.asparams(::Type{<:AffinePushfwd{N,M}}, s::StaticSymbol) where {N,M} =
    asparams(M, s)

function MeasureTheory.asparams(
    ::Type{A},
    constraints::NamedTuple{Nc} = NamedTuple(),
) where {N,M,A<:AffinePushfwd{N,M},Nc}
    pkeys = applicable(paramnames, M) ? paramnames(M) : ()
    allkeys = Tuple(unique((N..., pkeys...)))
    thekeys = Tuple(k for k in allkeys if k ∉ Nc)
    t1 = NamedTuple{thekeys}(Tuple(asparams(A, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{Nc}(map(asConst, values(constraints)))
    return TV.as(NamedTuple{allkeys}(merge(t1, t2)))
end

function MeasureTheory.asparams(
    d::AffinePushfwd{N},
    constraints::NamedTuple{Nc} = NamedTuple(),
) where {N,Nc}
    allkeys = propertynames(MeasureBase.paramsof(d))
    thekeys = Tuple(k for k in allkeys if k ∉ Nc)
    t1 = NamedTuple{thekeys}(Tuple(asparams(d, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{Nc}(map(asConst, values(constraints)))
    return TV.as(NamedTuple{allkeys}(merge(t1, t2)))
end

# Constrained endpoint support for Uniform(a, b) when one endpoint is pinned via `constraints`
function MeasureTheory.asparams(
    ::Type{M},
    constraints::NamedTuple{(:a,)},
) where {M<:Uniform{(:a, :b)}}
    return TV.as((a = asConst(constraints.a), b = TV.as(Real, constraints.a, TV.∞)))
end
function MeasureTheory.asparams(
    ::Type{M},
    constraints::NamedTuple{(:b,)},
) where {M<:Uniform{(:a, :b)}}
    return TV.as((a = TV.as(Real, -TV.∞, constraints.b), b = asConst(constraints.b)))
end
MeasureTheory.asparams(d::Uniform{(:a, :b)}, constraints::NamedTuple{(:a,)}) =
    asparams(typeof(d), constraints)
MeasureTheory.asparams(d::Uniform{(:a, :b)}, constraints::NamedTuple{(:b,)}) =
    asparams(typeof(d), constraints)

MeasureTheory.asparams(d::Categorical{(:p,)}, ::StaticSymbol{:p}) = TV.UnitSimplex(length(d.p))
MeasureTheory.asparams(d::Categorical{(:logp,)}, ::StaticSymbol{:logp}) = TV.as(Array, asℝ, size(d.logp)...)

MeasureTheory.asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:τ}) = asℝ₊
MeasureTheory.asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:σ}) = asℝ₊

MeasureTheory.asparams(d::Dirichlet{(:α,)}, ::StaticSymbol{:α}) = TV.as(Array, asℝ₊, size(d.α)...)
MeasureTheory.asparams(d::Dirichlet{(:μ, :ν)}, ::StaticSymbol{:μ}) = TV.UnitSimplex(length(d.μ))
MeasureTheory.asparams(::Type{<:Dirichlet}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(d::Multinomial{(:n, :p)}, ::StaticSymbol{:p}) = TV.UnitSimplex(length(d.p))
MeasureTheory.asparams(d::Multinomial{(:n, :logp)}, ::StaticSymbol{:logp}) = TV.as(Array, asℝ, size(d.logp)...)

MeasureTheory.asparams(d::MvNormal, ::StaticSymbol{:μ}) = TV.as(Array, asℝ, size(d.μ)...)
MeasureTheory.asparams(d::MvNormal, ::StaticSymbol{:σ}) = TV.as(Array, asℝ, size(d.σ)...)
MeasureTheory.asparams(d::MvNormal, ::StaticSymbol{:λ}) = TV.as(Array, asℝ, size(d.λ)...)

MeasureTheory.asparams(::Type{<:MvStudentT}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(d::MvStudentT, ::StaticSymbol{:μ}) = TV.as(Array, asℝ, size(d.μ)...)
MeasureTheory.asparams(d::MvStudentT, ::StaticSymbol{:σ}) = TV.as(Array, asℝ, size(d.σ)...)
MeasureTheory.asparams(d::MvStudentT, ::StaticSymbol{:λ}) = TV.as(Array, asℝ, size(d.λ)...)
MeasureTheory.asparams(d::MvStudentT, ::StaticSymbol{:Σ}) = PSDMatrix(size(d.Σ, 1))
MeasureTheory.asparams(d::MvStudentT, ::StaticSymbol{:Λ}) = PSDMatrix(size(d.Λ, 1))

MeasureTheory.asparams(d::DirichletMultinomial{(:n, :α)}, ::StaticSymbol{:α}) = TV.as(Array, asℝ₊, size(d.α)...)
MeasureTheory.asparams(d::DirichletMultinomial{(:n, :μ, :ν)}, ::StaticSymbol{:μ}) = TV.UnitSimplex(length(d.μ))
MeasureTheory.asparams(::Type{<:DirichletMultinomial}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:Wishart}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(d::Wishart, ::StaticSymbol{:ν}) =
    (p = MeasureTheory._wishart_dim(d); p <= 1 ? asℝ₊ : TV.as(Real, float(p - 1), TV.∞))
MeasureTheory.asparams(d::Wishart{(:ν, :Σ)}, ::StaticSymbol{:Σ}) = PSDMatrix(size(d.Σ, 1))
MeasureTheory.asparams(d::Wishart{(:ν, :σ)}, ::StaticSymbol{:σ}) = TV.as(Array, asℝ, size(d.σ)...)
MeasureTheory.asparams(d::Wishart{(:ν, :λ)}, ::StaticSymbol{:λ}) = TV.as(Array, asℝ, size(d.λ)...)

MeasureTheory.asparams(::Type{<:InverseWishart}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(d::InverseWishart, ::StaticSymbol{:ν}) =
    (p = MeasureTheory._invwishart_dim(d); p <= 1 ? asℝ₊ : TV.as(Real, float(p - 1), TV.∞))
MeasureTheory.asparams(d::InverseWishart{(:ν, :Σ)}, ::StaticSymbol{:Σ}) = PSDMatrix(size(d.Σ, 1))
MeasureTheory.asparams(d::InverseWishart{(:ν, :σ)}, ::StaticSymbol{:σ}) = TV.as(Array, asℝ, size(d.σ)...)

MeasureTheory.asparams(::Type{<:Bernoulli}, ::StaticSymbol{:p}) = as𝕀
MeasureTheory.asparams(::Type{<:Bernoulli}, ::StaticSymbol{:logitp}) = asℝ
MeasureTheory.asparams(::Type{<:Bernoulli}, ::StaticSymbol{:probitp}) = asℝ

MeasureTheory.asparams(::Type{<:Beta}, ::StaticSymbol{:α}) = asℝ₊
MeasureTheory.asparams(::Type{<:Beta}, ::StaticSymbol{:β}) = asℝ₊
MeasureTheory.asparams(::Type{<:Beta}, ::StaticSymbol{:μ}) = as𝕀
MeasureTheory.asparams(::Type{<:Beta}, ::StaticSymbol{:logitμ}) = asℝ
MeasureTheory.asparams(::Type{<:Beta}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:BetaPrime}, ::StaticSymbol{:α}) = asℝ₊
MeasureTheory.asparams(::Type{<:BetaPrime}, ::StaticSymbol{:β}) = asℝ₊
MeasureTheory.asparams(::Type{<:BetaPrime}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:BetaPrime}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:α}) = asℝ₊
MeasureTheory.asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:β}) = asℝ₊
MeasureTheory.asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:μ}) = as𝕀
MeasureTheory.asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:logitμ}) = asℝ
MeasureTheory.asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:Binomial}, ::StaticSymbol{:p}) = as𝕀
MeasureTheory.asparams(::Type{<:Binomial}, ::StaticSymbol{:logitp}) = asℝ
MeasureTheory.asparams(::Type{<:Binomial}, ::StaticSymbol{:probitp}) = asℝ

MeasureTheory.asparams(::Type{<:Cauchy}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Cauchy}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Cauchy}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Exponential}, ::StaticSymbol{:β}) = asℝ₊
MeasureTheory.asparams(::Type{<:Exponential}, ::StaticSymbol{:logβ}) = asℝ
MeasureTheory.asparams(::Type{<:Exponential}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Exponential}, ::StaticSymbol{:logλ}) = asℝ

MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:logσ}) = asℝ
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:logλ}) = asℝ
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Gamma}, ::StaticSymbol{:ϕ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Gumbel}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Gumbel}, ::StaticSymbol{:β}) = asℝ₊

MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:shape}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:logσ}) = asℝ
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:logλ}) = asℝ
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGamma}, ::StaticSymbol{:ϕ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Laplace}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Laplace}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Laplace}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:LKJCholesky}, ::StaticSymbol{:η}) = asℝ₊
MeasureTheory.asparams(::Type{<:LKJCholesky}, ::StaticSymbol{:logη}) = asℝ

MeasureTheory.asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:p}) = as𝕀
MeasureTheory.asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:logitp}) = asℝ
MeasureTheory.asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:r}) = asℝ₊
MeasureTheory.asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:logλ}) = asℝ

MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:σ²}) = asℝ₊
MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:τ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Normal}, ::StaticSymbol{:logσ}) = asℝ

MeasureTheory.asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:σ²}) = asℝ₊
MeasureTheory.asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:κ}) = asℝ₊
MeasureTheory.asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:Poisson}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Poisson}, ::StaticSymbol{:logλ}) = asℝ

MeasureTheory.asparams(::Type{<:ScaledInvChiSq}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(::Type{<:ScaledInvChiSq}, ::StaticSymbol{:s²}) = asℝ₊

MeasureTheory.asparams(::Type{<:SnedecorF}, ::StaticSymbol{:ν1}) = asℝ₊
MeasureTheory.asparams(::Type{<:SnedecorF}, ::StaticSymbol{:ν2}) = asℝ₊

MeasureTheory.asparams(::Type{<:StudentT}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(::Type{<:StudentT}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:StudentT}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:StudentT}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Logistic}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Logistic}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Logistic}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:ϕ}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:μ_log}) = asℝ
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:σ_log}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:λ_log}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:σ²_log}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:τ_log}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogNormal}, ::StaticSymbol{:logσ_log}) = asℝ

MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:μ_logit}) = asℝ
MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:σ_logit}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:λ_logit}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:σ²_logit}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:τ_logit}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogitNormal}, ::StaticSymbol{:logσ_logit}) = asℝ

MeasureTheory.asparams(::Type{<:Weibull}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:Weibull}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Weibull}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Weibull}, ::StaticSymbol{:logσ}) = asℝ
MeasureTheory.asparams(::Type{<:Weibull}, ::StaticSymbol{:logλ}) = asℝ

MeasureTheory.asparams(::Type{<:ChiSq}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(::Type{<:InvChiSq}, ::StaticSymbol{:ν}) = asℝ₊
MeasureTheory.asparams(::Type{<:Chi}, ::StaticSymbol{:ν}) = asℝ₊

MeasureTheory.asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:ϕ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Pareto}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:Pareto}, ::StaticSymbol{:a}) = asℝ₊
MeasureTheory.asparams(::Type{<:Lomax}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:Lomax}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Lomax}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:SkewNormal}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:SkewNormal}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:SkewNormal}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:SkewNormal}, ::StaticSymbol{:α}) = asℝ

MeasureTheory.asparams(::Type{<:Kumaraswamy}, ::StaticSymbol{:α}) = asℝ₊
MeasureTheory.asparams(::Type{<:Kumaraswamy}, ::StaticSymbol{:β}) = asℝ₊

MeasureTheory.asparams(::Type{<:LogLogistic}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogLogistic}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:LogLogistic}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Rayleigh}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Rayleigh}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:Frechet}, ::StaticSymbol{:k}) = asℝ₊
MeasureTheory.asparams(::Type{<:Frechet}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:Frechet}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Frechet}, ::StaticSymbol{:λ}) = asℝ₊

MeasureTheory.asparams(::Type{<:VonMises}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:VonMises}, ::StaticSymbol{:κ}) = asℝ₊

MeasureTheory.asparams(d::TriangularDist, ::StaticSymbol{:c}) = TV.as(Real, d.a, d.b)

MeasureTheory.asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:μ}) = asℝ
MeasureTheory.asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:β}) = asℝ₊

MeasureTheory.asparams(::Type{<:Geometric}, ::StaticSymbol{:p}) = as𝕀
MeasureTheory.asparams(::Type{<:Geometric}, ::StaticSymbol{:logitp}) = asℝ
MeasureTheory.asparams(::Type{<:Geometric}, ::StaticSymbol{:probitp}) = asℝ
MeasureTheory.asparams(::Type{<:Geometric}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:Geometric}, ::StaticSymbol{:logμ}) = asℝ

MeasureTheory.asparams(::Type{<:Skellam}, ::StaticSymbol{:λ1}) = asℝ₊
MeasureTheory.asparams(::Type{<:Skellam}, ::StaticSymbol{:λ2}) = asℝ₊
MeasureTheory.asparams(::Type{<:Skellam}, ::StaticSymbol{:logλ1}) = asℝ
MeasureTheory.asparams(::Type{<:Skellam}, ::StaticSymbol{:logλ2}) = asℝ

MeasureTheory.asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:σ}) = asℝ₊
MeasureTheory.asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:λ}) = asℝ₊
MeasureTheory.asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:p}) = as𝕀

end # module MeasureTheoryTransformVariablesExt
