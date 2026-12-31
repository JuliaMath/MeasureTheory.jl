# Wishart and InverseWishart distributions on symmetric positive definite matrices
#
# The scatter matrix `Σ` is given in one of the forms of scatter.jl. Each of them has a factor `σ` with `Σ == σ * σ'`, or the
# inverse `λ` of one. By the Bartlett decomposition, a Wishart variate is `(σ * A) * (σ * A)'`, where `A` is lower
# triangular, its diagonal has chi variates and the rest has normal variates. An inverse Wishart variate has `inv(A)'` in
# place of `A`. `_from_bartlett` and `_to_bartlett` go from `A` to a factor of the variate and back.

export Wishart, InverseWishart

struct _SPDMatricesTag end

@inline function _multivariate_loggamma(p::Int, a)
    T = float(typeof(a))
    p == 0 && return zero(T)
    s = (T(p * (p - 1)) / T(4)) * T(logπ)
    @inbounds for j in 1:p
        arg = T(a) + T(1 - j) / T(2)
        s += _primal_val(arg) > 0 ? T(loggamma(arg)) : zero(T)
    end
    return convert(T, s)
end


@parameterized Wishart(ν, Σ)

@doc """
    Wishart(ν, Σ)
    Wishart(; ν, kwargs...)

Wishart distribution on `p × p` symmetric positive definite matrices with `ν > p - 1` degrees of freedom and the mean
`ν * Σ`. The scatter matrix has the same forms as for [`MvNormal`](@ref):

- `Σ`: a matrix or a `Cholesky` factorization
- `Λ`: its inverse, as a matrix or a `Cholesky` factorization
- `σ`: a square factor with `Σ == σ * σ'`
- `λ`: a square factor with `Λ == λ' * λ`

It has the same root measure as [`InverseWishart`](@ref) and [`PSDMatrix`](@ref).
Keyword aliases: `df` / `nu` → `ν`, `S` / `Ψ` / `Psi` → `Σ`.
""" Wishart

@kwstruct Wishart(ν, Σ)
@kwstruct Wishart(ν, Λ)
@kwstruct Wishart(ν, σ)
@kwstruct Wishart(ν, λ)

@kwalias Wishart [
    df  => ν
    nu  => ν
    S   => Σ
    Ψ   => Σ
    Psi => Σ
]

@parameterized InverseWishart(ν, Σ)

@doc """
    InverseWishart(ν, Σ)
    InverseWishart(; ν, kwargs...)

Inverse Wishart distribution on `p × p` symmetric positive definite matrices, with `ν > p - 1` degrees of freedom. If
`X ~ InverseWishart(ν, Σ)`, then `inv(X) ~ Wishart(ν, inv(Σ))`. The mean is `Σ / (ν - p - 1)` for `ν > p + 1`. The
scatter matrix has the same forms `Σ`, `Λ`, `σ` and `λ` as for [`Wishart`](@ref).

Keyword aliases: `df` / `nu` → `ν`, `Ψ` / `Psi` / `S` → `Σ`.
""" InverseWishart

@kwstruct InverseWishart(ν, Σ)
@kwstruct InverseWishart(ν, Λ)
@kwstruct InverseWishart(ν, σ)
@kwstruct InverseWishart(ν, λ)

@kwalias InverseWishart [
    df  => ν
    nu  => ν
    Ψ   => Σ
    Psi => Σ
    S   => Σ
]

Wishart(par::MatrixScatter) = _from_params(Wishart, factorized(par; check = false))
InverseWishart(par::MatrixScatter) = _from_params(InverseWishart, factorized(par; check = false))

const WishartLike = Union{Wishart,InverseWishart}

@inline _scatter_param(d::WishartLike) = last(paramsof(d))
@inline _matrix_size(d::WishartLike) = size(_scatter_param(d), 1)
@inline _with_factor(f::F, d::WishartLike) where {F} = with_affine_params(f, paramsof(d))

function valid_params(d::WishartLike)
    p = _matrix_size(d)
    return _isfinite_real(d.ν) && d.ν > p - 1 && _is_valid_scatter(_scatter_param(d))
end
_is_valid_scatter(Σ::Summarized) = Σ.summary.valid
_is_valid_scatter(C::Cholesky) = _is_valid_factorization(C)
_is_valid_scatter(σ::AbstractMatrix) =
    size(σ, 1) == size(σ, 2) && all(_isfinite_real, σ) && (isempty(σ) || isfinite(_primal_val(logjac(σ))))

MeasureBase.mspace_ndims(::Type{<:WishartLike}) = 2
MeasureBase.mspace_flatsize(d::WishartLike) = (p = _matrix_size(d); (p, p))
MeasureBase.mspace_elsize(d::WishartLike) = MeasureBase.mspace_flatsize(d)
MeasureBase.massof(::WishartLike) = static(1.0)
@inline MeasureBase.getdof(d::WishartLike) = (p = _matrix_size(d); (p * (p + 1)) ÷ 2)
@inline MeasureBase.fast_dof(d::WishartLike) = MeasureBase.getdof(d)

MeasureBase.insupportof(d::WishartLike, X) = valid_params(d) && _is_spd_matrix(X, _matrix_size(d))

# The log of the determinant of `σ` is half of the one of `Σ`
@inline function _scatter_logdet(d, sign)
    valid_params(d) && _matrix_size(d) > 0 || return zero(_numtype(d))
    return _to_numtype(d, sign * d.ν * _with_factor(par -> logjac(AffineTransform(par)), d))
end
@inline _lognorm(d::Wishart) = _wishart_lognorm(d, _scatter_logdet(d, -1))
@inline _lognorm(d::InverseWishart) = _wishart_lognorm(d, _scatter_logdet(d, 1))
@inline function _wishart_lognorm(d, logdetterm)
    p = _matrix_size(d)
    ν = _isfinite_real(d.ν) ? d.ν : oftype(d.ν, p + 1)
    return _to_numtype(d, logdetterm - (ν * p / 2) * logtwo - _multivariate_loggamma(p, ν / 2))
end

function MeasureBase.basemeasure(d::WishartLike)
    p = _matrix_size(d)
    return weightedmeasure(_lognorm(d), MeasureBase.OpaqueRoot(_SPDMatricesTag(), (p, p), MeasureBase.getdof(d)))
end

function MeasureBase.logdensity_def(d::WishartLike, X::AbstractMatrix{<:Real})
    p = _matrix_size(d)
    size(X) == (p, p) || MeasureBase._throw_size_mismatch()
    T = _numtype(d, X)
    valid_params(d) || return T(-Inf)
    p == 0 && return zero(T)
    L = _spd_lower(X)
    L === nothing && return T(-Inf)
    logdetX = 2 * sum(i -> log(@inbounds L[i, i]), 1:p)
    # The trace of `A * A'`
    trace = _with_factor(par -> _bartlett_trace(d, par, L), d)
    return convert(T, (_logdet_factor(d) * logdetX - trace) / 2)
end
_logdet_factor(d::Wishart) = d.ν - _matrix_size(d) - 1
_logdet_factor(d::InverseWishart) = -(d.ν + _matrix_size(d) + 1)

# For a factor `L` of a variate, a matrix `M` with `M * M' == A * A'`
_to_bartlett(::Wishart, par::NamedTuple{(:σ,)}, L) = par.σ \ Matrix(L)
_to_bartlett(::Wishart, par::NamedTuple{(:σ,),<:Tuple{LowerTriangular}}, L) = copy(_solve_right(L', par.σ)')
_to_bartlett(::Wishart, par::NamedTuple{(:λ,)}, L) = par.λ * Matrix(L)
_to_bartlett(::InverseWishart, par::NamedTuple{(:σ,)}, L) = _solve_right(par.σ', L)
_to_bartlett(::InverseWishart, par::NamedTuple{(:λ,)}, L) = copy(inv(par.λ * Matrix(L))')

# A factor of the variate
_from_bartlett(::Wishart, par::NamedTuple{(:σ,)}, A) = par.σ * Matrix(A)
_from_bartlett(::Wishart, par::NamedTuple{(:λ,)}, A) = par.λ \ Matrix(A)
_from_bartlett(::InverseWishart, par::NamedTuple{(:σ,)}, A) = _solve_right(par.σ, A)
_from_bartlett(::InverseWishart, par::NamedTuple{(:λ,)}, A) = inv(Matrix(A') * par.λ)

# `B * inv(L')`
_solve_right(B, L) = _solve_from_right(L) ? rdiv!(_promoted(B, L), L') : copy(ldiv!(L, _promoted(B', L))')
_promoted(B, L) = Matrix{promote_type(eltype(B), eltype(L))}(B)
# The BLAS functions that solve from the left are faster, but not for small matrices
_solve_from_right(L) = size(L, 1) < 25

_bartlett_trace(d, par, L) = sum(abs2, _to_bartlett(d, par, L))
_bartlett_trace(::Wishart, par::NamedTuple{(:σ,),<:Tuple{LowerTriangular}}, L) = _solved_trace(par.σ, L)
_bartlett_trace(::InverseWishart, par::NamedTuple{(:σ,)}, L) = _solved_trace(L, par.σ)
# `sum(abs2, L \ B)`
_solved_trace(L, B) =
    _solve_from_right(L) ? sum(abs2, rdiv!(_promoted(B', L), L')) : sum(abs2, ldiv!(L, _promoted(B, L)))

# `logdensity_def` has already checked the support
_logdensityof_variate(d::WishartLike, X) =
    MeasureBase.logdensity_def(d, X) + _lognorm(d)

function MeasureBase.testvalue(::Type{T}, d::WishartLike) where {T}
    FT = _float_type(T)
    p = _matrix_size(d)
    valid_params(d) || return Matrix{FT}(I, p, p)
    return Matrix{FT}(scatter_matrix(d) .* FT(_primal_val(_typical_factor(d))))
end
_typical_factor(d::Wishart) = d.ν
_typical_factor(d::InverseWishart) = (p = _matrix_size(d); d.ν > p + 1 ? inv(d.ν - p - 1) : one(float(d.ν)))

function MeasureBase.rand_impl(ctx::GenContext, d::WishartLike)
    _check_params(d)
    T = get_precision(ctx)
    p = _matrix_size(d)
    A = zeros(T, p, p)
    for j in 1:p
        A[j, j] = _rand_chi(get_rng(ctx), T, d.ν - j + 1)
        for i in (j + 1):p
            A[i, j] = randn(get_rng(ctx), T)
        end
    end
    return _variate_from(d, A)
end
_variate_from(d, A) = _with_factor(d) do par
    F = convert(typeof(A), _from_bartlett(d, par, LowerTriangular(A)))
    return F * F'
end

"The scatter matrix `Σ`"
scatter_matrix(d::WishartLike) = _scatter_matrix(paramsof(d))
function _scatter_matrix(par)
    haskey(par, :Σ) && return Matrix(par.Σ)
    f = AffineTransform(affine_params(par))
    p = size(last(par), 1)
    M = Matrix(f(Matrix{float(eltype(last(par)))}(I, p, p)))
    return M * M'
end

Statistics.mean(d::Wishart) = d.ν .* scatter_matrix(d)
function Statistics.mean(d::InverseWishart)
    p = _matrix_size(d)
    T = _numtype(d)
    d.ν > p + 1 || return fill(T(NaN), p, p)
    return Matrix{T}(scatter_matrix(d) ./ (d.ν - p - 1))
end

# With `c1` and `c2` for the squares and the products of the variances
_wishart_var(S, c1, c2) = (v = diag(S); @. c1 * S^2 + c2 * v * v')

Statistics.var(d::Wishart) = _wishart_var(scatter_matrix(d), d.ν, d.ν)
function Statistics.var(d::InverseWishart)
    p = _matrix_size(d)
    T = _numtype(d)
    r = T(d.ν - p)
    r > 1 || return fill(T(NaN), p, p)
    r > 3 || return fill(T(Inf), p, p)
    denominator = r * (r - 1)^2 * (r - 3)
    return _wishart_var(scatter_matrix(d), (r + 1) / denominator, (r - 1) / denominator)
end
Statistics.std(d::WishartLike) = sqrt.(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:WishartLike}) = StdLogistic

# The entries of the lower half of `A`, column by column. `f(row, col, k)` gets the index `k` among them.
function _foreach_lower(f::F, p) where {F}
    k = 0
    for j in 1:p, i in j:p
        f(i, j, k += 1)
    end
end

function MeasureBase.transport_to_std(::Type{StdLogistic}, d::WishartLike, X::AbstractMatrix{<:Real})
    p = _matrix_size(d)
    size(X) == (p, p) || MeasureBase._throw_size_mismatch()
    T = _numtype(d, X)
    z = fill(T(NaN), MeasureBase.getdof(d))
    L = valid_params(d) && p > 0 ? _spd_lower(X) : nothing
    L === nothing && return z
    A = _with_factor(par -> _lower_factor(_to_bartlett(d, par, L)), d)
    _foreach_lower(p) do i, j, k
        z[k] = i == j ? transport_to_std(StdLogistic, Chi(convert(eltype(z), d.ν) - (j - 1)), A[j, j]) :
               MeasureBase.stdconvert(StdLogistic, StdNormal, A[i, j])
    end
    return z
end
# The lower triangular `A` with `A * A' == M * M'` and a positive diagonal
function _lower_factor(M)
    A = istril(M) ? M : Matrix(qr(copy(M')).R)'
    return LowerTriangular(A .* sign.(diag(A))')
end

function MeasureBase.transport_from_std(::Type{StdLogistic}, d::WishartLike, z::AbstractVector)
    p = _matrix_size(d)
    length(z) == MeasureBase.getdof(d) || MeasureBase._throw_std_length_mismatch()
    T = _numtype(d, z)
    (any(isnan, z) || !valid_params(d)) && return fill(T(NaN), p, p)
    A = zeros(T, p, p)
    _foreach_lower(p) do i, j, k
        ν, l = convert.(eltype(A), (d.ν, z[k]))
        A[i, j] = i == j ? transport_from_std(StdLogistic, Chi(ν - (j - 1)), l) :
                  MeasureBase.stdconvert(StdNormal, StdLogistic, l)
    end
    return _variate_from(d, A)
end
