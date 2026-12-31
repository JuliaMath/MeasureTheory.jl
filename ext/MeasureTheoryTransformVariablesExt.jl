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
    StdExponential,
    StdLogistic,
    StdNormal,
    StdUniform,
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
    Beta,
    BetaBinomial,
    BetaPrime,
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
    MvNormal,
    MvStudentT,
    Normal,
    NormalInvChiSq,
    OrderStatistic,
    Pareto,
    Rayleigh,
    ScaleFree,
    ScaledInvChiSq,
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

function _in_tv_codomain(t::OrderedTransform, y)
    y isa AbstractVector && length(y) == t.dim || return false
    for i in eachindex(y)
        _in_tv_codomain(t.transformation, y[i]) || return false
        i > firstindex(y) && !(y[i - 1] < y[i]) && return false
    end
    return true
end

function TV.transform_with(flag::TV.LogJacFlag, t::OrderedTransform, x, index::T) where {T}
    transformation, len = (t.transformation, t.dim)
    FT = float(eltype(x))
    if len == 0
        return (similar(x, FT, 0), TV.logjac_zero(flag, FT), index)
    end

    (lo_raw, hi_raw) = bounds(transformation)
    lo = lo_raw isa Real && !(lo_raw isa AbstractFloat) ? FT(lo_raw) :
         (lo_raw isa Float64 && FT === Float32 ? FT(lo_raw) : lo_raw)
    hi = hi_raw isa Real && !(hi_raw isa AbstractFloat) ? FT(hi_raw) :
         (hi_raw isa Float64 && FT === Float32 ? FT(hi_raw) : hi_raw)

    (y1, ℓ, _) = TV.transform_with(flag, TV.as(Real, lo, hi), x, index)
    y = similar(x, typeof(y1), len)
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

    @inbounds x[index] = TV.inverse(TV.as(Real, lo, hi), y[1])
    index += 1

    @inbounds for i in 2:length(y)
        x[index] = TV.inverse(TV.as(Real, y[i - 1], hi), y[i])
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

# Transforms with an image that isn't an open subset of ℝⁿ. Their densities refer to the same root
# measure as the densities of the measures on that image, like `Wishart` for positive definite matrices.
const _RootedTransform = Union{CorrCholeskyTransform,PSDMatrixTransform,TV.UnitSimplex}

_image_root(t::TV.UnitSimplex) = Lebesgue(MeasureBase.StdSimplex(t.n))
_image_root(t::CorrCholeskyTransform) =
    MeasureBase.OpaqueRoot(MeasureTheory._CorrCholeskyTag(), (t.n, t.n), TV.dimension(t))
_image_root(t::PSDMatrixTransform) =
    MeasureBase.OpaqueRoot(MeasureTheory._SPDMatricesTag(), (t.dim_mat, t.dim_mat), TV.dimension(t))

const _RootedPushfwd{M} = MeasureBase.PushforwardMeasure{
    <:TVTransform{<:_RootedTransform},
    <:TVInverse{<:_RootedTransform},
    M,
    MeasureBase.AdaptRootMeasure,
}
const _RootedPullback{M} = MeasureBase.PushforwardMeasure{
    <:TVInverse{<:_RootedTransform},
    <:TVTransform{<:_RootedTransform},
    M,
    MeasureBase.AdaptRootMeasure,
}
@inline MeasureBase.basemeasure(ν::_RootedPushfwd) = _image_root(ν.f.t)
@inline MeasureBase.basemeasure(μ::_RootedPullback) = LebesgueBase()^TV.dimension(μ.f.t)
@inline MeasureBase._pushfwd_root(::_RootedPushfwd) = static(true)
@inline MeasureBase._pushfwd_root(::_RootedPullback) = static(false)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{<:_RootedTransform},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    MeasureBase._equal_roots(rootmeasure(μ), _image_root(f.t)) && return style
    r isa MeasureBase._NoAmbientVolume && return MeasureBase._style_for_root(style, r)
    return MeasureBase.PushfwdRootMeasure()
end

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

const _OnReals = Union{
    Cauchy,
    GeneralizedNormal,
    Gumbel,
    Laplace,
    Lebesgue,
    Logistic,
    Normal,
    SkewNormal,
    StdLogistic,
    StdNormal,
    StudentT,
}
const _OnPositiveReals = Union{
    BetaPrime,
    Chi,
    ChiSq,
    Exponential,
    Frechet,
    Gamma,
    Half,
    InvChiSq,
    InverseGamma,
    InverseGaussian,
    LogLogistic,
    LogNormal,
    Lomax,
    Rayleigh,
    ScaleFree,
    ScaledInvChiSq,
    SnedecorF,
    StdExponential,
    Weibull,
}
const _OnUnitInterval = Union{Arcsine{()},Beta,Kumaraswamy,LogitNormal,StdUniform,Uniform{()}}

MeasureTheory.as(::_OnReals) = asℝ
MeasureTheory.as(::_OnPositiveReals) = asℝ₊
MeasureTheory.as(::_OnUnitInterval) = as𝕀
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

_is_euclidean(::TV.AbstractTransform) = false
_is_euclidean(::TV.Identity) = true
_is_euclidean(t::TV.ArrayTransformation) = _is_euclidean(t.inner_transformation)

MeasureTheory.as(ν::MeasureBase.PushforwardMeasure{<:TVTransform,<:TVInverse}) = _as_pushfwd(ν.f.t, as(ν.origin))
MeasureTheory.as(ν::MeasureBase.PushforwardMeasure{<:TV.CallableTransform}) = _as_pushfwd(ν.f.x, as(ν.origin))
function _as_pushfwd(t, t_inner)
    _is_euclidean(t_inner) && return t
    t isa TV.ScalarTransform && t_inner isa TV.ScalarTransform &&
        return TV.CompositeScalarTransform((t, t_inner))
    throw(ArgumentError("as not implemented for PushforwardMeasure with inner transform $(typeof(t_inner))"))
end

function MeasureTheory.as(μ::MeasureBase.PushforwardMeasure{<:TVInverse,<:TVTransform})
    as(μ.origin) == μ.f.t &&
        return TV.dimension(μ.f.t) == 1 ? asℝ : TV.as(Array, TV.dimension(μ.f.t))
    throw(ArgumentError("as not implemented for Pullback with target transform $(typeof(as(μ.origin)))"))
end

MeasureTheory.as(ν::MeasureBase.PushforwardMeasure) = ν.f ∘ as(ν.origin)

function _affine_shift_scale_bounds(t::TV.ScalarTransform, f::MeasureTheory.AffineTransform)
    c, μ = MeasureTheory._scale(f, true), MeasureTheory._shift(f, false)
    MeasureTheory._isfinite_real(c) && !iszero(c) && MeasureTheory._isfinite_real(μ) ||
        throw(ArgumentError("as(::AffinePushfwd) requires a finite shift and a finite non-zero scale"))
    ends = map(b -> _shift_bound(μ, _scale_bound(c, b)), bounds(t))
    return _make_scalar_transform((c > 0 ? ends : reverse(ends))...)
end

function MeasureTheory.as(d::AffinePushfwd)
    f, t, sz = getfield(d, :f), as(parent(d)), size(d)
    sz === () && return _affine_shift_scale_bounds(t, f)
    invertible = size(f) === () || (size(f, 1) == size(f, 2) == MeasureTheory.rank(f))
    sz isa Dims && invertible && _is_euclidean(t) && return TV.as(Array, asℝ, sz...)
    throw(ArgumentError("TransformVariables.as requires a full-rank Euclidean AffinePushfwd, got size $sz over $(typeof(parent(d)))"))
end

function MeasureTheory.as(d::PowerMeasure)
    return TV.as(Array, as(d.parent), length.(d.axes)...)
end

function MeasureTheory.as(d::ProductMeasure{<:AbstractArray{<:Dirac}})
    return asConst(testvalue.(marginals(d)))
end

MeasureTheory.as(d::ProductMeasure{<:Tuple}) = TV.as(map(as, marginals(d)))
MeasureTheory.as(d::ProductMeasure{<:NamedTuple}) = TV.as(map(as, marginals(d)))

# Products over arrays and other iterators
function MeasureTheory.as(d::Union{ProductMeasure,For})
    ms = marginals(d)
    dims = MeasureTheory._iterator_dims(ms)
    isempty(ms) && return TV.as(Array, asℝ, dims...)
    t = as(first(ms))
    all(m -> as(m) == t, ms) ||
        throw(ArgumentError("`as` for a product over an array or an iterator requires identical transforms of its marginals"))
    return TV.as(Array, t, dims...)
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

MeasureTheory.as(d::Arcsine{(:a, :b)}) = TV.as(Real, d.a, d.b)
MeasureTheory.as(d::CompoundNormal) = TV.as(Array, asℝ, Int(d.n))
MeasureTheory.as(μ::Dirichlet) = TV.UnitSimplex(MeasureTheory._dirichlet_len(μ))
MeasureTheory.as(d::Frechet{(:k, :μ, :σ)}) = TV.as(Real, d.μ, TV.∞)
MeasureTheory.as(d::InverseWishart) = PSDMatrix(MeasureTheory._invwishart_dim(d))
MeasureTheory.as(d::LKJCholesky) = CorrCholesky(d.k)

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

MeasureTheory.as(::NormalInvChiSq) = TV.as((μ = asℝ, σ = asℝ₊))
MeasureTheory.as(::Pareto{()}) = TV.as(Real, 1.0, TV.∞)
MeasureTheory.as(::Pareto{(:k,)}) = TV.as(Real, 1.0, TV.∞)
MeasureTheory.as(d::Pareto{(:k, :a)}) = TV.as(Real, d.a, TV.∞)
MeasureTheory.as(d::TriangularDist) = TV.as(Real, d.a, d.b)
function MeasureTheory.as(d::Uniform{(:a, :b)})
    d.a < d.b || throw(ArgumentError("Uniform(a, b) requires a < b for TransformVariables.as, got ($(d.a), $(d.b))"))
    return TV.as(Real, d.a, d.b)
end
MeasureTheory.as(::VonMises{()}) = TV.as(Real, -π, π)
MeasureTheory.as(::VonMises{(:κ,)}) = TV.as(Real, -π, π)
MeasureTheory.as(d::VonMises{(:μ, :κ)}) = TV.as(Real, d.μ - π, d.μ + π)
MeasureTheory.as(d::Wishart) = PSDMatrix(MeasureTheory._wishart_dim(d))

###############################################################################
# 9. `asparams`: transforms from real numbers to parameters

# A name means the same thing in every family. So the possible values of a parameter depend on its name, with the few
# exceptions below.
for (t, names) in (
    (asℝ, (:μ, :μ_log, :μ_logit, :logμ, :logitμ, :logσ, :logσ_log, :logσ_logit, :logλ, :logλ1, :logλ2, :logβ, :logη,
        :logα, :logp, :logitp, :probitp)),
    (asℝ₊, (:σ, :σ_log, :σ_logit, :λ, :λ_log, :λ_logit, :λ1, :λ2, :σ², :σ²_log, :σ²_logit, :s², :τ, :τ_log, :τ_logit,
        :ϕ, :κ, :ν, :ν1, :ν2, :k, :shape, :α, :β, :η, :r)),
    (as𝕀, (:p,)),
)
    for name in names
        @eval MeasureTheory.asparams(::Type{<:ParameterizedMeasure}, ::StaticSymbol{$(QuoteNode(name))}) = $t
    end
end

const _PositiveMean = Union{BetaPrime,Gamma,Geometric,InverseGamma,InverseGaussian,LogNormal}
const _ProportionMean = Union{Beta,BetaBinomial,Dirichlet,DirichletMultinomial}
MeasureTheory.asparams(::Type{<:_PositiveMean}, ::StaticSymbol{:μ}) = asℝ₊
MeasureTheory.asparams(::Type{<:_ProportionMean}, ::StaticSymbol{:μ}) = as𝕀
MeasureTheory.asparams(::Type{<:SkewNormal}, ::StaticSymbol{:α}) = asℝ
MeasureTheory.asparams(::Type{<:Pareto}, ::StaticSymbol{:a}) = asℝ₊

# Integers can't change continuously. Measures keep them, and types need a value.
const _Count = Union{StaticSymbol{:n},StaticSymbol{:N},StaticSymbol{:K},StaticSymbol{:ns},StaticSymbol{:nf}}
MeasureTheory.asparams(d::ParameterizedMeasure, s::_Count) = asConst(getproperty(d, _name(s)))
for (F, k) in ((LKJCholesky, :k), (DiscreteLaplace, :μ))
    @eval MeasureTheory.asparams(d::$F, ::StaticSymbol{$(QuoteNode(k))}) = asConst(d.$k)
    @eval MeasureTheory.asparams(M::Type{<:$F}, s::StaticSymbol{$(QuoteNode(k))}) = _throw_no_transform(M, s)
end

MeasureTheory.asparams(M::Type{<:ParameterizedMeasure}, s::StaticSymbol) = _throw_no_transform(M, s)
@noinline function _throw_no_transform(M, s)
    k = _name(s)
    throw(ArgumentError("there's no transform for the parameter `$k` of `$(nameof(M))`. Give it a value in the second argument, like `($k = 1,)`."))
end

_name(::StaticSymbol{s}) where {s} = s

# For a measure, the value of the parameter says how many numbers it takes
MeasureTheory.asparams(d::ParameterizedMeasure, s::StaticSymbol) =
    _transform_like(getproperty(d, _name(s)), s, asparams(constructorof(typeof(d)), s))
const _Matrix = Union{AbstractMatrix,Factorization}
_transform_like(x, s, t) = t
_transform_like(x::AbstractVector, s, t) = t === as𝕀 ? TV.UnitSimplex(length(x)) : TV.as(Array, t, length(x))
_transform_like(x::_Matrix, s, t) = TV.as(Array, asℝ, size(x)...)

MeasureTheory.asparams(d::ParameterizedMeasure, s::Union{StaticSymbol{:Σ},StaticSymbol{:Λ}}) =
    PSDMatrix(size(getproperty(d, _name(s)), 1))
MeasureTheory.asparams(d::Union{Wishart,InverseWishart}, ::StaticSymbol{:ν}) =
    (p = _matrix_dim(d); p <= 1 ? asℝ₊ : TV.as(Real, float(p - 1), TV.∞))
_matrix_dim(d::Wishart) = MeasureTheory._wishart_dim(d)
_matrix_dim(d::InverseWishart) = MeasureTheory._invwishart_dim(d)
MeasureTheory.asparams(d::TriangularDist, ::StaticSymbol{:c}) = TV.as(Real, d.a, d.b)

# All parameters: constants for the fixed ones, and the transforms for the others
MeasureTheory.asparams(μ, s::Symbol) = asparams(μ, static(s))
MeasureTheory.asparams(M::Type{<:ParameterizedMeasure}, fixed::NamedTuple = (;)) = _asparams(M, paramnames(M), fixed)
MeasureTheory.asparams(μ::ParameterizedMeasure, fixed::NamedTuple = (;)) = _asparams(μ, paramnames(typeof(μ)), fixed)

function _asparams(μ, names::Tuple, fixed::NamedTuple)
    free = Tuple(k for k in names if k ∉ keys(fixed))
    ts = NamedTuple{free}(map(k -> asparams(μ, StaticSymbol(k)), free))
    return TV.as(NamedTuple{names}(merge(ts, map(asConst, fixed))))
end

# If one end of an interval is fixed, the other one is on the right side of it
for T in (:(Uniform{(:a, :b)}), :(Type{<:Uniform{(:a, :b)}}))
    @eval begin
        MeasureTheory.asparams(::$T, fixed::NamedTuple{(:a,)}) =
            TV.as((a = asConst(fixed.a), b = TV.as(Real, fixed.a, TV.∞)))
        MeasureTheory.asparams(::$T, fixed::NamedTuple{(:b,)}) =
            TV.as((a = TV.as(Real, -TV.∞, fixed.b), b = asConst(fixed.b)))
    end
end

MeasureTheory.asparams(d::Half, s::StaticSymbol) = asparams(d.parent, s)
MeasureTheory.asparams(d::Half, fixed::NamedTuple = (;)) = asparams(d.parent, fixed)
MeasureTheory.asparams(::Type{<:Half{M}}, s::StaticSymbol) where {M} = asparams(M, s)
MeasureTheory.asparams(::Type{<:Half{M}}, fixed::NamedTuple = (;)) where {M} = asparams(M, fixed)

# An affine measure has the parameters of the function, and those of its parent
const _AffineName = Union{StaticSymbol{:μ},StaticSymbol{:σ},StaticSymbol{:λ}}
function MeasureTheory.asparams(d::AffinePushfwd{N}, s::StaticSymbol) where {N}
    _name(s) in N || return asparams(parent(d), s)
    return _transform_like(getproperty(d, _name(s)), s, asparams(Normal, s))
end
function MeasureTheory.asparams(::Type{<:AffinePushfwd{N,M}}, s::StaticSymbol) where {N,M}
    return asparams(_name(s) in N ? Normal : M, s)
end
function MeasureTheory.asparams(A::Type{<:AffinePushfwd{N,M}}, fixed::NamedTuple = (;)) where {N,M}
    inner = applicable(paramnames, M) ? paramnames(M) : ()
    return _asparams(A, Tuple(unique((N..., inner...))), fixed)
end
MeasureTheory.asparams(d::AffinePushfwd, fixed::NamedTuple = (;)) =
    _asparams(d, propertynames(MeasureBase.paramsof(d)), fixed)

end # module MeasureTheoryTransformVariablesExt
