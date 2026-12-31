# DirichletMultinomial compound count distribution

export DirichletMultinomial

@parameterized DirichletMultinomial(n, α)

@doc """
    DirichletMultinomial(n, α::AbstractVector)
    DirichletMultinomial(n::Integer, k::Integer, α::Real)
    DirichletMultinomial(n = n, logα = logα)
    DirichletMultinomial(n = n, μ = μ, ν = ν)

Dirichlet-multinomial compound count distribution over `k`-element non-negative
integer count vectors summing to `n ≥ 0`, obtained by integrating
`p ~ Dirichlet(α)` out of `Multinomial(n, p)`.

The concentrations are given like for a [`Dirichlet`](@ref): as `α`, as `logα`, as one number `α` for `k` categories,
or as `(μ, ν)`, with `α = (μ ./ sum(μ)) .* ν` (aliases `df` / `nu` / `κ` / `kappa` → `ν`).
""" DirichletMultinomial

@kwstruct DirichletMultinomial(n, α)
@kwstruct DirichletMultinomial(n, logα)
@kwstruct DirichletMultinomial(n, μ, ν)

@kwalias DirichletMultinomial [
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

function DirichletMultinomial(n::Integer, k::Integer, α::Real)
    (!(n isa Bool) && !(k isa Bool) && k >= 0) ||
        throw(ArgumentError("DirichletMultinomial(n, k, α) requires non-Bool integers with k >= 0"))
    return DirichletMultinomial((n = n, α = Fill(α, Int(k))))
end

MeasureBase.mspace_ndims(::Type{<:DirichletMultinomial}) = 1
MeasureBase.mspace_flatsize(d::DirichletMultinomial) = (_simplex_size(d),)
MeasureBase.mspace_elsize(d::DirichletMultinomial) = (_simplex_size(d),)
MeasureBase.massof(::DirichletMultinomial) = static(1.0)
MeasureBase.basemeasure(d::DirichletMultinomial) = Counting()^_simplex_size(d)

@inline _trials(d::DirichletMultinomial) = Static.dynamic(d.n)
# Without categories, the only possible number of trials is 0
valid_params(d::DirichletMultinomial) =
    _isnonneg_int(_trials(d)) && all(_ispos_real, concentration(d)) && (_simplex_size(d) > 0 || iszero(_trials(d)))

# The density is a product of rising factorials
@inline function _count_density(d::DirichletMultinomial)
    n, α = _trials(d), concentration(d)
    total = sum(α; init = zero(eltype(α)))
    return (loggamma(n + 1) - _log_rising(total, log(total), n), _dirmult_logterm, α)
end
@inline function _dirmult_logterm(α, x)
    k = _nonneg(x)
    return _log_rising(α, log(α), k) - loggamma(k + 1)
end

function _count_sampler(d::DirichletMultinomial)
    n, α = _to_int(_trials(d)), concentration(d)
    p = Vector{Float64}(undef, length(α))
    return function (rng, x)
        _dirichlet_rand!(p, rng, α)
        return _rand_multinomial!(i -> @inbounds(p[i]), rng, x, n, 1.0)
    end
end

@inline _likeliest_category(d::DirichletMultinomial) = argmax(concentration(d))
