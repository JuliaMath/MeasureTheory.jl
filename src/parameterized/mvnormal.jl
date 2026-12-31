# Multivariate Normal distribution

export MvNormal

@parameterized MvNormal(μ, σ)

@doc """
    MvNormal(μ, σ)
    MvNormal(; μ, Σ)
    MvNormal(; kwargs...)

Multivariate normal distribution, the image of independent standard normals under an affine map. The mean `μ` is
optional, and so is the scale, which has one of these forms:

- `σ`: a factor of the covariance, `Σ == σ * σ'`. It's a number or a matrix, for example a lower Cholesky factor. For a
  tall `m × k` matrix, the measure is on a `k`-dimensional subspace, with densities relative to `SubspaceLebesgue`.
- `λ`: a factor of the precision, `Λ == λ' * λ`, for example an upper Cholesky factor
- `Σ`: the covariance, as a matrix or as a `Cholesky` factorization
- `Λ`: the precision, as a matrix or as a `Cholesky` factorization

!!! warning
    The second argument of `MvNormal(μ, σ)` is the factor `σ`, like the standard deviation in `Normal(μ, σ)`. For a
    covariance matrix, write `MvNormal(μ = μ, Σ = Σ)`. (In Distributions.jl, `MvNormal(μ, Σ)` takes the covariance.)

A scalar `σ` or `λ` requires a location vector `μ` to specify the dimension.
A matrix `Σ` or `Λ` is factorized once, when the measure is made.
""" MvNormal

@kwstruct MvNormal(μ)
@kwstruct MvNormal(σ)
@kwstruct MvNormal(λ)
@kwstruct MvNormal(Σ)
@kwstruct MvNormal(Λ)
@kwstruct MvNormal(μ, σ)
@kwstruct MvNormal(μ, λ)
@kwstruct MvNormal(μ, Σ)
@kwstruct MvNormal(μ, Λ)

@kwalias MvNormal [
    mean  => μ
    mu    => μ
    sigma => σ
    cov   => Σ
]

MvNormal(par::MatrixScatter) = _from_params(MvNormal, factorized(par))

@inline _affine_parent(::MvNormal, k) = Normal()^k
