# Scatter matrices of multivariate families
#
# A scatter matrix can be given as `Σ`, as its inverse `Λ`, or by a factor `σ` or `λ` with `Σ == σ * σ'` or
# `Λ == λ' * λ`. `Σ` and `Λ` are matrices or `Cholesky` factorizations. Then `x ↦ σ * x` or `x ↦ λ \\ x` is a linear map
# that turns a unit scatter into `Σ`. The measures only need that map.

"""
    with_cholesky(Σ; check = true)

A symmetric matrix `Σ` with a [`Summarized`](@ref) Cholesky factorization. With `check = false`, a matrix that isn't
positive definite isn't an error.
"""
function with_cholesky(Σ::AbstractMatrix; check = true)
    issymmetric_enough = _is_nearly_symmetric(Σ)
    check && !issymmetric_enough && throw(ArgumentError("a covariance or precision matrix has to be symmetric"))
    C = cholesky(_symmetric_lower(Σ); check)
    return Summarized(Σ, (lower = _lower(C), valid = issymmetric_enough && _is_valid_factorization(C)))
end
function with_cholesky(Σ::Summarized; check = true)
    keys(Σ.summary) === (:lower, :valid) || return with_cholesky(parent(Σ); check)
    check && !Σ.summary.valid && throw(ArgumentError("a covariance or precision matrix has to be positive definite"))
    return Σ
end
with_cholesky(C::Cholesky; check = true) = C

# With the lower half in use, the type of the factor is known
_symmetric_lower(X::AbstractMatrix) = Symmetric(Matrix(X), :L)
_symmetric_lower(X::Union{StridedMatrix,StaticArraysCore.StaticMatrix}) = Symmetric(X, :L)
_lower(C::Cholesky) = LowerTriangular(getfield(C, :factors))

_is_valid_factorization(C::Cholesky) =
    LinearAlgebra.issuccess(C) && all(i -> _ispos_real(@inbounds getfield(C, :factors)[i, i]), 1:size(C, 1))

function _is_nearly_symmetric(X::AbstractMatrix{T}) where {T}
    size(X, 1) == size(X, 2) || return false
    R = float(typeof(_primal_val(zero(T))))
    largest = asymmetry = zero(R)
    finite = true
    for j in axes(X, 2), i in j:lastindex(X, 1)
        lower, upper = R(_primal_val(@inbounds X[i, j])), R(_primal_val(@inbounds X[j, i]))
        δ = abs(lower - upper)
        finite &= isfinite(δ)
        largest = ifelse(abs(lower) > largest, abs(lower), largest)
        largest = ifelse(abs(upper) > largest, abs(upper), largest)
        asymmetry = ifelse(δ > asymmetry, δ, asymmetry)
    end
    # Also false for `NaN` and `Inf`
    return finite && asymmetry ≤ 64 * eps(R) * largest
end

# The lower Cholesky factor of a variate, or `nothing` if it isn't positive definite
function _spd_lower(X::AbstractMatrix)
    _is_nearly_symmetric(X) || return nothing
    C = cholesky(_symmetric_lower(X); check = false)
    return _is_valid_factorization(C) ? _lower(C) : nothing
end

function _is_spd_matrix(X, p::Int)
    X isa AbstractMatrix{<:Real} && size(X) == (p, p) || return false
    return iszero(p) || _spd_lower(X) !== nothing
end

"""
    with_affine_params(f, par)

`f` of the parameters of the affine map that takes a standard variate to a variate of a measure with parameters `par`. The
factor of a `Cholesky` can have two types. Here, each of them has its own call of `f`.
"""
@inline function with_affine_params(f::F, par::NamedTuple) where {F}
    shift = haskey(par, :μ) ? (μ = par.μ,) : (;)
    haskey(par, :σ) && return f(merge(shift, (σ = par.σ,)))
    haskey(par, :λ) && return f(merge(shift, (λ = par.λ,)))
    haskey(par, :Σ) && return _with_lower(L -> f(merge(shift, (σ = L,))), par.Σ)
    haskey(par, :Λ) && return _with_lower(L -> f(merge(shift, (λ = L',))), par.Λ)
    return f(shift)
end
@inline affine_params(par::NamedTuple) = with_affine_params(identity, par)

@inline _with_lower(f::F, Σ::Summarized) where {F} = f(Σ.summary.lower)
@inline function _with_lower(f::F, C::Cholesky) where {F}
    factors = getfield(C, :factors)
    return _uses_lower(C) ? f(LowerTriangular(factors)) : f(LowerTriangular(factors'))
end

@inline function _variate_size(par::NamedTuple)
    haskey(par, :μ) && return size(par.μ)
    haskey(par, :λ) && return (size(par.λ, 2),)
    return (size(last(par), 1),)
end

# Draws are new arrays, so a triangular factor can overwrite them
const TriangularFactor{T} = Union{LowerTriangular{T},UpperTriangular{T}}
@inline function _apply_to_draw!(par::NamedTuple, z)
    x = haskey(par, :σ) ? _mul_draw!(par.σ, z) : haskey(par, :λ) ? _div_draw!(par.λ, z) : z
    return haskey(par, :μ) ? _shift_draw!(par.μ, x) : x
end
@inline _mul_draw!(σ, z) = σ * z
@inline _mul_draw!(σ::Factorization, z) = Matrix(σ) * z
@inline _mul_draw!(σ::TriangularFactor{T}, z::Array{T}) where {T} = lmul!(σ, z)
@inline _div_draw!(λ, z) = λ \ z
@inline _div_draw!(λ::TriangularFactor{T}, z::Array{T}) where {T} = ldiv!(λ, z)
@inline _shift_draw!(μ, x) = x .+ μ
@inline _shift_draw!(μ::AbstractArray{T}, x::Array{T}) where {T} = x .+= μ

const MatrixScatter = Union{
    NamedTuple{(:Σ,),<:Tuple{AbstractMatrix}},
    NamedTuple{(:Λ,),<:Tuple{AbstractMatrix}},
    NamedTuple{(:μ, :Σ),<:Tuple{Any,AbstractMatrix}},
    NamedTuple{(:μ, :Λ),<:Tuple{Any,AbstractMatrix}},
    NamedTuple{(:ν, :Σ),<:Tuple{Any,AbstractMatrix}},
    NamedTuple{(:ν, :Λ),<:Tuple{Any,AbstractMatrix}},
    NamedTuple{(:ν, :μ, :Σ),<:Tuple{Any,Any,AbstractMatrix}},
    NamedTuple{(:ν, :μ, :Λ),<:Tuple{Any,Any,AbstractMatrix}},
}

"The parameters, with a matrix `Σ` or `Λ` factorized. This happens once, when the measure is made."
@inline factorized(par::MatrixScatter; check = true) =
    haskey(par, :Σ) ? merge(par, (Σ = with_cholesky(par.Σ; check),)) : merge(par, (Λ = with_cholesky(par.Λ; check),))
