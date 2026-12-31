export AffineTransform

const AFFINEPARS = [
    (:μ, :σ)
    (:μ, :λ)
    (:σ,)
    (:λ,)
    (:μ,)
]

@inline _normalize_affine_par(nt::NamedTuple) = nt
@inline _normalize_affine_par(nt::Union{NamedTuple{(:σ,)},NamedTuple{(:μ, :σ)}}) =
    nt.σ isa Cholesky ? merge(nt, (σ = getL(nt.σ),)) : nt
@inline _normalize_affine_par(nt::Union{NamedTuple{(:λ,)},NamedTuple{(:μ, :λ)}}) =
    nt.λ isa Cholesky ? merge(nt, (λ = getU(nt.λ),)) : nt

"""
    AffineTransform(par::NamedTuple)

The function `z -> σ * z + μ`, or `z -> λ \\ z + μ`. `par` has the parameters by name, with `μ`, and either `σ` or `λ`.
You can leave out `μ`, or the scale. For vectors, `μ` is a vector, and the scale is a matrix, a factorization, or a
number.

The inverse of a function with `σ` is one with `λ`, so it never needs the inverse of a matrix.

```jldoctest
julia> f = AffineTransform((μ = 3.0, σ = 2.0));

julia> f(1.0)
5.0

julia> inverse(f)
AffineTransform(μ = -1.5, λ = 2.0)
```
"""
struct AffineTransform{N,T}
    par::NamedTuple{N,T}

    function AffineTransform(par::NamedTuple)
        nt = _normalize_affine_par(par)
        _check_shift_size(nt)
        new{keys(nt),typeof(values(nt))}(nt)
    end
    AffineTransform{N,T}(par::NamedTuple) where {N,T} = AffineTransform(par)
end

function Pretty.tile(f::AffineTransform)
    result = Pretty.literal("AffineTransform")
    result *= Pretty.literal(sprint(show, paramsof(f); context = :compact => true))
    result
end

Base.show(io::IO, f::AffineTransform) = Pretty.pprint(io, f)

MeasureBase.paramsof(f::AffineTransform) = getfield(f, :par)

@inline Base.getproperty(d::AffineTransform, s::Symbol) = getfield(getfield(d, :par), s)

Base.propertynames(d::AffineTransform{N}) where {N} = N

function MeasureBase.Adapt.adapt_structure(to, f::AffineTransform)
    AffineTransform(MeasureBase.Adapt.adapt(to, paramsof(f)))
end

# An affine map is a linear map, given by `σ` or by its inverse `λ`, and then a shift by `μ`.
# Each of the two can be missing.
const _WithScale{T} = Union{AffineTransform{(:σ,),T},AffineTransform{(:μ, :σ),T}}
const _WithInverseScale{T} = Union{AffineTransform{(:λ,),T},AffineTransform{(:μ, :λ),T}}
const _WithShift{T} = Union{AffineTransform{(:μ,),T},AffineTransform{(:μ, :σ),T},AffineTransform{(:μ, :λ),T}}

const _MatrixOrFactorization = Union{AbstractMatrix,Factorization}
const _StaticallySquareMat = Union{LinearAlgebra.AbstractTriangular,Diagonal,Symmetric,Hermitian}

@inline (f::AffineTransform)(z) = _shift(f, _scale(f, z))
@inline _affine_pullback(f::AffineTransform, y) = _unscale(f, _unshift(f, y))

# With a scalar scale, both steps fit in one broadcast
const _ScalarScale{N} = AffineTransform{N,<:Tuple{Any,Number}}
@inline (f::_ScalarScale{(:μ, :σ)})(z) = (_check_shift(z, f.μ); f.σ .* z .+ f.μ)
@inline (f::_ScalarScale{(:μ, :λ)})(z) = (_check_shift(z, f.μ); f.λ .\ z .+ f.μ)
@inline _affine_pullback(f::_ScalarScale{(:μ, :σ)}, y) = (_check_shift(y, f.μ); f.σ .\ _centered.(y, f.μ))
@inline _affine_pullback(f::_ScalarScale{(:μ, :λ)}, y) = (_check_shift(y, f.μ); _rate_product.(f.λ, _centered.(y, f.μ)))

@inline _scale(::AffineTransform{(:μ,)}, z) = z
@inline _scale(f::_WithScale, z) = _mul(f.σ, z)
@inline _scale(f::_WithInverseScale, z) = _div(f.λ, z)

@inline _unscale(::AffineTransform{(:μ,)}, y) = y
@inline _unscale(f::_WithScale, y) = _div(f.σ, y)
@inline _unscale(f::_WithInverseScale, y) = _mul(f.λ, y)
@inline _unscale(f::AffineTransform{(:λ,),<:Tuple{Number}}, y) = _rate_product.(f.λ, y)
@inline _rate_product(λ, x) = λ * x
@inline _rate_product(λ::Integer, x::Integer) = float(λ) * x

@inline _shift(::AffineTransform, y) = y
@inline _shift(f::_WithShift, y) = _plus(y, f.μ)

@inline _unshift(::AffineTransform, y) = y
@inline _unshift(f::_WithShift, y) = _minus(y, f.μ)

# In all of these, the last dimensions of an array can be batch dimensions
@inline _mul(a::Number, z) = a .* z
@inline function _mul(A::_MatrixOrFactorization, Z::AbstractArray)
    _check_leading_dims(Z, (size(A, 2),))
    return _mv_from_columns(_lmul_mat_or_fac(A, _mv_as_columns(Z)), Z)
end

@inline _div(a::Number, y) = a .\ y
@inline function _div(A::_MatrixOrFactorization, Y::AbstractArray)
    _check_leading_dims(Y, (size(A, 1),))
    return _mv_from_columns(solve(A, _mv_as_columns(Y)), Y)
end

@inline _plus(y, μ) = (_check_shift(y, μ); y .+ μ)
@inline _minus(y, μ) = (_check_shift(y, μ); _centered.(y, μ))
# Lazy, because it's often only an intermediate result. On a device, only a broadcast can read the elements.
@inline function _minus(y::AbstractArray{<:Any,N}, μ::AbstractArray{<:Any,N}) where {N}
    _check_leading_dims(y, size(μ))
    MeasureBase._is_host_array(y) || return _centered.(y, μ)
    T = typeof(_centered(zero(eltype(y)), zero(eltype(μ))))
    data = (y, μ)
    return MappedArrays.ReadonlyMultiMappedArray{T,N,typeof(data),typeof(_centered)}(_centered, data)
end

@inline _lmul_mat_or_fac(A::Factorization, x) = Matrix(A) * x
@inline _lmul_mat_or_fac(A, x) = A * x

@inline _check_shift(y, ::Number) = nothing
@inline _check_shift(Y, μ::AbstractArray) = _check_leading_dims(Y, size(μ))

@inline _check_leading_dims(_, ::Dims) = MeasureBase._throw_size_mismatch()
@inline function _check_leading_dims(A::AbstractArray, sz::Dims{K}) where {K}
    if ndims(A) < K || ntuple(i -> size(A, i), Val(K)) != sz
        MeasureBase._throw_size_mismatch()
    end
    return nothing
end

@inline InverseFunctions.inverse(f::AffineTransform{(:σ,)}) = AffineTransform((λ = f.σ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:λ,)}) = AffineTransform((σ = f.λ,))
@inline _neg_shift(x) = -x
@inline _neg_shift(x::Base.BitInteger) = -signed(widen(x))
@inline _neg_shift(x::AbstractArray{<:Base.BitInteger}) = _neg_shift.(x)
@inline InverseFunctions.inverse(f::AffineTransform{(:μ,)}) = AffineTransform((μ = _neg_shift(f.μ),))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :σ)}) = AffineTransform((μ = _unscale(f, _neg_shift(f.μ)), λ = f.σ))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :λ)}) = AffineTransform((μ = _unscale(f, _neg_shift(f.μ)), σ = f.λ))

# `size(f) == (m, n)` means `f : ℝⁿ → ℝᵐ`, and scalar maps have size `()`
Base.size(f::AffineTransform{(:μ,)}) = _square_size(f.μ)
Base.size(f::AffineTransform{(:σ,)}) = size(f.σ)
Base.size(f::AffineTransform{(:λ,)}) = reverse(size(f.λ))
Base.size(f::AffineTransform{(:μ, :σ)}) = f.σ isa Number ? _square_size(f.μ) : size(f.σ)
Base.size(f::AffineTransform{(:μ, :λ)}) = f.λ isa Number ? _square_size(f.μ) : reverse(size(f.λ))
Base.size(f::AffineTransform, n::Int) = size(f)[n]

_square_size(::Number) = ()
_square_size(μ::AbstractArray) = (length(μ), length(μ))

@inline _check_shift_size(::NamedTuple) = nothing
@inline _check_shift_size(nt::NamedTuple{(:μ, :σ)}) = _check_shift_size(nt.μ, nt.σ, 1)
@inline _check_shift_size(nt::NamedTuple{(:μ, :λ)}) = _check_shift_size(nt.μ, nt.λ, 2)
@inline _check_shift_size(μ, A, dim) = nothing
@inline function _check_shift_size(μ::AbstractArray, A::_MatrixOrFactorization, dim)
    size(μ) == (size(A, dim),) ||
        throw(DimensionMismatch("a shift of size $(size(μ)) doesn't match an output of size $((size(A, dim),))"))
    return nothing
end

@inline _is_obviously_noninjective(f::AffineTransform) = _compare_dims(<, f)
@inline _needs_subspace_check(f::AffineTransform) = _compare_dims(!=, f)
@inline _is_square_by_type(f::AffineTransform) = !_compare_dims((m, n) -> true, f)

# Compares the numbers of rows and columns, at compile time if the type shows that they're equal
@inline _compare_dims(op, ::AffineTransform{(:μ,)}) = false
@inline _compare_dims(op, f::_WithScale) = _compare_dims(op, f.σ, size(f))
@inline _compare_dims(op, f::_WithInverseScale) = _compare_dims(op, f.λ, size(f))
@inline _compare_dims(op, ::Union{Number,_StaticallySquareMat}, _) = false
@inline _compare_dims(op, _, (m, n)) = op(m, n)

LinearAlgebra.rank(f::AffineTransform{(:μ,)}) = length(f.μ)
LinearAlgebra.rank(f::_WithScale) = _linear_rank(f.σ, f)
LinearAlgebra.rank(f::_WithInverseScale) = _linear_rank(f.λ, f)
_linear_rank(a::Number, f) = iszero(a) ? 0 : size(f) === () ? 1 : size(f, 1)
_linear_rank(A::AbstractMatrix, f) = rank(A)
_linear_rank(A::Union{Diagonal,LinearAlgebra.AbstractTriangular}, f) = all(!iszero, diag(A)) ? size(A, 1) : rank(Matrix(A))
_linear_rank(A::Factorization, f) = rank(Matrix(A))

rowsize(::Number) = ()
rowsize(x::_MatrixOrFactorization) = (size(x, 1),)
colsize(::Number) = ()
colsize(x::_MatrixOrFactorization) = (size(x, 2),)

# The size of the parent's variates
supportdim(nt::NamedTuple{(:μ,)}) = size(nt.μ)
supportdim(nt::NamedTuple{(:σ,)}) = colsize(nt.σ)
supportdim(nt::NamedTuple{(:λ,)}) = rowsize(nt.λ)
supportdim(nt::NamedTuple{(:μ, :σ)}) = nt.σ isa Number ? size(nt.μ) : colsize(nt.σ)
supportdim(nt::NamedTuple{(:μ, :λ)}) = nt.λ isa Number ? size(nt.μ) : rowsize(nt.λ)

@inline function logjac(x::AbstractMatrix)
    (m, n) = size(x)
    m == n && return first(logabsdet(x))

    # Equivalent to sum(log, svdvals(x)), but much faster
    m > n && return first(logabsdet(x' * x)) / 2
    return first(logabsdet(x * x')) / 2
end

logjac(x::Factorization) = first(logabsdet(x))
logjac(x::Number) = log(abs(x))

logjac(::AffineTransform{(:μ,)}) = static(0.0)
logjac(f::_WithScale) = logjac(f.σ)
logjac(f::_WithInverseScale) = -logjac(f.λ)

function MeasureBase.batched_apply(
    f::AffineTransform,
    X::AbstractArray{<:AbstractVector{<:Number}},
)
    X_flat = MeasureBase._flat_storage(X)
    X_flat isa AbstractArray{<:Number} && return f(X_flat)
    return MeasureBase._stack_variates(map(f, X))
end
