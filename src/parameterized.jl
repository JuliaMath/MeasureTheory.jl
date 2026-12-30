export asparams

"""
`asparams` build on `TransformVariables.as` to construct bijections to the
parameter space of a given parameterized measure. Because this is only possible
for continuous parameter spaces, we allow constraints to assign values to any
subset of the parameters.

--------

    asparams(::Type{<:ParameterizedMeasure}, ::StaticSymbol)

Return a transformation for a particular parameter of a given parameterized
measure. For example,

```
julia> asparams(Normal, static(:σ))
asℝ₊
```

-----

    asparams(::Type{<: ParameterizedMeasure{N}}, constraints::NamedTuple) where {N}

Return a transformation for a given parameterized measure subject to the named tuple
`constraints`. For example,

```
julia> asparams(Binomial{(:n, :p)}, (n=10,))
TransformVariables.TransformTuple{@NamedTuple{n::MeasureTheory.AsConst{Int64}, p::TransformVariables.TVLogistic}}((n = MeasureTheory.AsConst{Int64}(10), p = as𝕀), 1)
```

------------

    asparams(::Type{<:ParameterizedMeasure})

Return a transformation with no constraints. For example,

```
julia> asparams(Normal{(:μ,:σ)})
TransformVariables.TransformTuple{@NamedTuple{μ::TransformVariables.Identity, σ::TransformVariables.TVExp}}((μ = asℝ, σ = asℝ₊), 2)
```
"""
function asparams end

function asparams(μ::M, v::StaticSymbol) where {M<:ParameterizedMeasure}
    asparams(constructorof(M), v)
end

asparams(μ, s::Symbol) = asparams(μ, static(s))

asparams(M::Type{A}) where {A<:AbstractMeasure} = asparams(M, NamedTuple())

function asparams(::Type{M}, constraints::NamedTuple{N}) where {N,M<:ParameterizedMeasure}
    thekeys = paramnames(M, constraints)
    t1 = NamedTuple{thekeys}(asparams(M, StaticSymbol(k)) for k in thekeys)
    t2 = NamedTuple{N}(map(asConst, values(constraints)))
    C = constructorof(M)
    ordered_transforms = paramsof(C(merge(t1, t2)))
    return as(ordered_transforms)
end

function asparams(μ::M, constraints::NamedTuple{N} = NamedTuple()) where {N,M<:ParameterizedMeasure}
    thekeys = paramnames(M, constraints)
    t1 = NamedTuple{thekeys}(asparams(μ, StaticSymbol(k)) for k in thekeys)
    t2 = NamedTuple{N}(map(asConst, values(constraints)))
    C = constructorof(M)
    ordered_transforms = paramsof(C(merge(t1, t2)))
    return as(ordered_transforms)
end

as(::Half) = asℝ₊

asparams(d::AffinePushfwd, ::StaticSymbol{:μ}) =
    hasproperty(d, :μ) && d.μ isa AbstractArray ? as(Array, asℝ, size(d.μ)) : asℝ
asparams(d::AffinePushfwd, ::StaticSymbol{:σ}) =
    hasproperty(d, :σ) && d.σ isa AbstractArray ? as(Array, asℝ, size(d.σ)) : asℝ₊
asparams(d::AffinePushfwd, ::StaticSymbol{:λ}) =
    hasproperty(d, :λ) && d.λ isa AbstractArray ? as(Array, asℝ, size(d.λ)) : asℝ₊
asparams(::Type{A}, ::StaticSymbol{:μ}) where {A<:AffinePushfwd} = asℝ
asparams(::Type{A}, ::StaticSymbol{:σ}) where {A<:AffinePushfwd} = asℝ₊
asparams(::Type{A}, ::StaticSymbol{:λ}) where {A<:AffinePushfwd} = asℝ₊

function asparams(
    ::Type{A},
    constraints::NamedTuple{Nc} = NamedTuple(),
) where {N,M,A<:AffinePushfwd{N,M},Nc}
    thekeys = Tuple(setdiff(N, Nc))
    t1 = NamedTuple{thekeys}(Tuple(asparams(A, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{Nc}(map(asConst, values(constraints)))
    return as(NamedTuple{N}(merge(t1, t2)))
end

function asparams(
    d::AffinePushfwd{N},
    constraints::NamedTuple{Nc} = NamedTuple(),
) where {N,Nc}
    thekeys = Tuple(setdiff(N, Nc))
    t1 = NamedTuple{thekeys}(Tuple(asparams(d, StaticSymbol(k)) for k in thekeys))
    t2 = NamedTuple{Nc}(map(asConst, values(constraints)))
    return as(NamedTuple{N}(merge(t1, t2)))
end

asparams(d::Categorical{(:p,)}, ::StaticSymbol{:p}) = TV.UnitSimplex(length(d.p))
asparams(d::Categorical{(:logp,)}, ::StaticSymbol{:logp}) = as(Array, asℝ, size(d.logp))
asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:τ}) = asℝ₊
asparams(::Type{<:CompoundNormal}, ::StaticSymbol{:σ}) = asℝ₊
asparams(d::Dirichlet{(:α,)}, ::StaticSymbol{:α}) = as(Array, asℝ₊, size(d.α))
asparams(d::Dirichlet{(:μ, :ν)}, ::StaticSymbol{:μ}) = TV.UnitSimplex(length(d.μ))
asparams(::Type{<:Dirichlet}, ::StaticSymbol{:ν}) = asℝ₊
asparams(d::Multinomial{(:n, :p)}, ::StaticSymbol{:p}) = TV.UnitSimplex(length(d.p))
asparams(d::Multinomial{(:n, :logp)}, ::StaticSymbol{:logp}) = as(Array, asℝ, size(d.logp))
asparams(d::MvNormal, ::StaticSymbol{:μ}) = as(Array, asℝ, size(d.μ))
asparams(d::MvNormal, ::StaticSymbol{:σ}) = as(Array, asℝ, size(d.σ))
asparams(d::MvNormal, ::StaticSymbol{:λ}) = as(Array, asℝ, size(d.λ))

asparams(::Type{<:MvStudentT}, ::StaticSymbol{:ν}) = asℝ₊
asparams(d::MvStudentT, ::StaticSymbol{:μ}) = as(Array, asℝ, size(d.μ))
asparams(d::MvStudentT, ::StaticSymbol{:σ}) = as(Array, asℝ, size(d.σ))
asparams(d::MvStudentT, ::StaticSymbol{:λ}) = as(Array, asℝ, size(d.λ))

asparams(d::DirichletMultinomial{(:n, :α)}, ::StaticSymbol{:α}) = as(Array, asℝ₊, size(d.α))
asparams(d::DirichletMultinomial{(:n, :μ, :ν)}, ::StaticSymbol{:μ}) = TV.UnitSimplex(length(d.μ))
asparams(::Type{<:DirichletMultinomial}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:Wishart}, ::StaticSymbol{:ν}) = asℝ₊
asparams(d::Wishart, ::StaticSymbol{:ν}) =
    (p = _wishart_dim(d); p <= 1 ? asℝ₊ : as(Real, float(p - 1), TV.∞))
asparams(d::Wishart{(:ν, :Σ)}, ::StaticSymbol{:Σ}) = PSDMatrix(size(d.Σ, 1))
asparams(d::Wishart{(:ν, :σ)}, ::StaticSymbol{:σ}) = as(Array, asℝ, size(d.σ))
asparams(d::Wishart{(:ν, :λ)}, ::StaticSymbol{:λ}) = as(Array, asℝ, size(d.λ))

asparams(::Type{<:InverseWishart}, ::StaticSymbol{:ν}) = asℝ₊
asparams(d::InverseWishart, ::StaticSymbol{:ν}) =
    (p = _invwishart_dim(d); p <= 1 ? asℝ₊ : as(Real, float(p - 1), TV.∞))
asparams(d::InverseWishart{(:ν, :Σ)}, ::StaticSymbol{:Σ}) = PSDMatrix(size(d.Σ, 1))
asparams(d::InverseWishart{(:ν, :σ)}, ::StaticSymbol{:σ}) = as(Array, asℝ, size(d.σ))

asparams(::Type{<:Bernoulli}, ::StaticSymbol{:p}) = as𝕀
asparams(::Type{<:Bernoulli}, ::StaticSymbol{:logitp}) = asℝ
asparams(::Type{<:Bernoulli}, ::StaticSymbol{:probitp}) = asℝ

asparams(::Type{<:Beta}, ::StaticSymbol{:α}) = asℝ₊
asparams(::Type{<:Beta}, ::StaticSymbol{:β}) = asℝ₊
asparams(::Type{<:Beta}, ::StaticSymbol{:μ}) = as𝕀
asparams(::Type{<:Beta}, ::StaticSymbol{:logitμ}) = asℝ
asparams(::Type{<:Beta}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:BetaPrime}, ::StaticSymbol{:α}) = asℝ₊
asparams(::Type{<:BetaPrime}, ::StaticSymbol{:β}) = asℝ₊
asparams(::Type{<:BetaPrime}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:BetaPrime}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:α}) = asℝ₊
asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:β}) = asℝ₊
asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:μ}) = as𝕀
asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:logitμ}) = asℝ
asparams(::Type{<:BetaBinomial}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:Binomial}, ::StaticSymbol{:p}) = as𝕀
asparams(::Type{<:Binomial}, ::StaticSymbol{:logitp}) = asℝ
asparams(::Type{<:Binomial}, ::StaticSymbol{:probitp}) = asℝ

asparams(::Type{<:Cauchy}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Cauchy}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Cauchy}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:Exponential}, ::StaticSymbol{:β}) = asℝ₊
asparams(::Type{<:Exponential}, ::StaticSymbol{:logβ}) = asℝ
asparams(::Type{<:Exponential}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:Exponential}, ::StaticSymbol{:logλ}) = asℝ

asparams(::Type{<:Gamma}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:Gamma}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Gamma}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:Gamma}, ::StaticSymbol{:logσ}) = asℝ
asparams(::Type{<:Gamma}, ::StaticSymbol{:logλ}) = asℝ
asparams(::Type{<:Gamma}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:Gamma}, ::StaticSymbol{:ϕ}) = asℝ₊

asparams(::Type{<:Gumbel}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Gumbel}, ::StaticSymbol{:β}) = asℝ₊

asparams(::Type{<:InverseGamma}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:shape}) = asℝ₊
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:logσ}) = asℝ
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:logλ}) = asℝ
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:InverseGamma}, ::StaticSymbol{:ϕ}) = asℝ₊

asparams(::Type{<:Laplace}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Laplace}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Laplace}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:LKJCholesky}, ::StaticSymbol{:η}) = asℝ₊
asparams(::Type{<:LKJCholesky}, ::StaticSymbol{:logη}) = asℝ

asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:p}) = as𝕀
asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:logitp}) = asℝ
asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:r}) = asℝ₊
asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:NegativeBinomial}, ::StaticSymbol{:logλ}) = asℝ

asparams(::Type{<:Normal}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Normal}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Normal}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:Normal}, ::StaticSymbol{:σ²}) = asℝ₊
asparams(::Type{<:Normal}, ::StaticSymbol{:τ}) = asℝ₊
asparams(::Type{<:Normal}, ::StaticSymbol{:logσ}) = asℝ

asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:σ²}) = asℝ₊
asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:κ}) = asℝ₊
asparams(::Type{<:NormalInvChiSq}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:Poisson}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:Poisson}, ::StaticSymbol{:logλ}) = asℝ

asparams(::Type{<:ScaledInvChiSq}, ::StaticSymbol{:ν}) = asℝ₊
asparams(::Type{<:ScaledInvChiSq}, ::StaticSymbol{:s²}) = asℝ₊

asparams(::Type{<:SnedecorF}, ::StaticSymbol{:ν1}) = asℝ₊
asparams(::Type{<:SnedecorF}, ::StaticSymbol{:ν2}) = asℝ₊

asparams(::Type{<:StudentT}, ::StaticSymbol{:ν}) = asℝ₊
asparams(::Type{<:StudentT}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:StudentT}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:StudentT}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:Logistic}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Logistic}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Logistic}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:LogNormal}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:ϕ}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:μ_log}) = asℝ
asparams(::Type{<:LogNormal}, ::StaticSymbol{:σ_log}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:λ_log}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:σ²_log}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:τ_log}) = asℝ₊
asparams(::Type{<:LogNormal}, ::StaticSymbol{:logσ_log}) = asℝ

asparams(::Type{<:LogitNormal}, ::StaticSymbol{:μ_logit}) = asℝ
asparams(::Type{<:LogitNormal}, ::StaticSymbol{:σ_logit}) = asℝ₊
asparams(::Type{<:LogitNormal}, ::StaticSymbol{:λ_logit}) = asℝ₊
asparams(::Type{<:LogitNormal}, ::StaticSymbol{:σ²_logit}) = asℝ₊
asparams(::Type{<:LogitNormal}, ::StaticSymbol{:τ_logit}) = asℝ₊
asparams(::Type{<:LogitNormal}, ::StaticSymbol{:logσ_logit}) = asℝ

asparams(::Type{<:Weibull}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:Weibull}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Weibull}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:Weibull}, ::StaticSymbol{:logσ}) = asℝ
asparams(::Type{<:Weibull}, ::StaticSymbol{:logλ}) = asℝ

asparams(::Type{<:ChiSq}, ::StaticSymbol{:ν}) = asℝ₊
asparams(::Type{<:InvChiSq}, ::StaticSymbol{:ν}) = asℝ₊
asparams(::Type{<:Chi}, ::StaticSymbol{:ν}) = asℝ₊

asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:InverseGaussian}, ::StaticSymbol{:ϕ}) = asℝ₊

asparams(::Type{<:Pareto}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:Pareto}, ::StaticSymbol{:a}) = asℝ₊
asparams(::Type{<:Lomax}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:Lomax}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Lomax}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:SkewNormal}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:SkewNormal}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:SkewNormal}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:SkewNormal}, ::StaticSymbol{:α}) = asℝ

asparams(::Type{<:Kumaraswamy}, ::StaticSymbol{:α}) = asℝ₊
asparams(::Type{<:Kumaraswamy}, ::StaticSymbol{:β}) = asℝ₊

asparams(::Type{<:LogLogistic}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:LogLogistic}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:LogLogistic}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:Rayleigh}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Rayleigh}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:Frechet}, ::StaticSymbol{:k}) = asℝ₊
asparams(::Type{<:Frechet}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:Frechet}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:Frechet}, ::StaticSymbol{:λ}) = asℝ₊

asparams(::Type{<:VonMises}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:VonMises}, ::StaticSymbol{:κ}) = asℝ₊

asparams(d::TriangularDist, ::StaticSymbol{:c}) = as(Real, d.a, d.b)

asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:μ}) = asℝ
asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:GeneralizedNormal}, ::StaticSymbol{:β}) = asℝ₊

asparams(::Type{<:Geometric}, ::StaticSymbol{:p}) = as𝕀
asparams(::Type{<:Geometric}, ::StaticSymbol{:logitp}) = asℝ
asparams(::Type{<:Geometric}, ::StaticSymbol{:probitp}) = asℝ
asparams(::Type{<:Geometric}, ::StaticSymbol{:μ}) = asℝ₊
asparams(::Type{<:Geometric}, ::StaticSymbol{:logμ}) = asℝ

asparams(::Type{<:Skellam}, ::StaticSymbol{:λ1}) = asℝ₊
asparams(::Type{<:Skellam}, ::StaticSymbol{:λ2}) = asℝ₊
asparams(::Type{<:Skellam}, ::StaticSymbol{:logλ1}) = asℝ
asparams(::Type{<:Skellam}, ::StaticSymbol{:logλ2}) = asℝ

asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:σ}) = asℝ₊
asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:λ}) = asℝ₊
asparams(::Type{<:DiscreteLaplace}, ::StaticSymbol{:p}) = as𝕀

function as(d::PowerMeasure)
    as(Array, as(d.parent), length.(d.axes)...)
end

function as(d::ProductMeasure{<:AbstractArray{<:Dirac}})
    return asConst(testvalue.(marginals(d)))
end

function as(d::ProductMeasure{A}) where {A<:AbstractArray}
    mar = marginals(d)
    ts = map(as, mar)
    if allequal(ts)
        return as(Array, first(ts), size(ts))
    else
        error("Not yet implemented")
    end
end

function as(d::ProductMeasure{A}) where {A<:MappedArrays.ReadonlyMappedArray}
    d1 = marginals(d).f(first(marginals(d).data))
    as(Array, as(d1), size(marginals(d))...)
end

function as(d::ProductMeasure{T}) where {T<:Tuple}
    as(map(as, d.marginals))
end

function as(d::ProductMeasure{<:NamedTuple})
    as(map(as, marginals(d)))
end

as(m::MeasureBase.AsMeasure) = as(m.obj)

function as(d::ProductMeasure{<:Base.Generator})
    d1 = marginals(d).f(first(marginals(d).iter))
    as(Array, as(d1), size(marginals(d))...)
end

as(::Beta) = as𝕀
as(::BetaPrime) = asℝ₊
as(::Cauchy) = asℝ
as(::Exponential) = asℝ₊
as(::Gamma) = asℝ₊
as(::Gumbel) = asℝ
as(::InverseGamma) = asℝ₊
as(::InverseGaussian) = asℝ₊
as(::Laplace) = asℝ
as(::Logistic) = asℝ
as(::LogNormal) = asℝ₊
as(::LogitNormal) = as𝕀
as(::Weibull) = asℝ₊
as(::ChiSq) = asℝ₊
as(::InvChiSq) = asℝ₊
as(::Chi) = asℝ₊
as(::Pareto{()}) = as(Real, 1.0, Inf)
as(::Pareto{(:k,)}) = as(Real, 1.0, Inf)
as(d::Pareto{(:k, :a)}) = as(Real, d.a, Inf)
as(::Lomax) = asℝ₊
as(::SkewNormal) = asℝ
as(::Kumaraswamy) = as𝕀
as(::LogLogistic) = asℝ₊
as(::Rayleigh) = asℝ₊
as(::Frechet) = asℝ₊
as(d::Frechet{(:k, :μ, :σ)}) = as(Real, d.μ, Inf)
as(::VonMises{()}) = as(Real, -π, π)
as(::VonMises{(:κ,)}) = as(Real, -π, π)
as(d::VonMises{(:μ, :κ)}) = as(Real, d.μ - π, d.μ + π)
as(::Arcsine{()}) = as𝕀
as(d::Arcsine{(:a, :b)}) = as(Real, d.a, d.b)
as(d::TriangularDist) = as(Real, d.a, d.b)
as(::GeneralizedNormal) = asℝ
as(::ScaleFree) = asℝ₊
as(::ScaledInvChiSq) = asℝ₊
as(::NormalInvChiSq) = as((μ = asℝ, σ = asℝ₊))
as(d::MvNormal{(:μ,)}) = as(Array, length(d.μ))

as(d::MvNormal{(:Σ,),Tuple{C}}) where {C<:Cholesky} = as(Array, size(d.Σ, 1))
as(d::MvNormal{(:Λ,),Tuple{C}}) where {C<:Cholesky} = as(Array, size(d.Λ, 1))
as(d::MvNormal{(:μ, :Σ),<:Tuple{T,C}}) where {T,C<:Cholesky} = as(Array, size(d.Σ, 1))
as(d::MvNormal{(:μ, :Λ),<:Tuple{T,C}}) where {T,C<:Cholesky} = as(Array, size(d.Λ, 1))

function as(d::MvNormal{(:σ,),Tuple{M}}) where {M<:Triangular}
    σ = d.σ
    @inbounds @assert all(i -> σ[i] ≠ 0, diagind(σ)) "Not implemented yet"

    as(Array, size(σ, 1))
end

function as(d::MvNormal{(:λ,),Tuple{M}}) where {M<:Triangular}
    λ = d.λ
    @inbounds @assert all(i -> λ[i] ≠ 0, diagind(λ)) "Not implemented yet"

    as(Array, size(λ, 1))
end

as(::Normal) = asℝ
as(d::CompoundNormal) = as(Array, asℝ, Int(d.n))
as(::SnedecorF) = asℝ₊
as(::StudentT) = asℝ
as(::Uniform{()}) = as𝕀
as(d::Uniform{(:a, :b)}) = as(Real, d.a, d.b)

# Adapt support for ParameterizedMeasure families (including Cholesky factors)
_adapt_param(to, x) = MeasureBase.Adapt.adapt(to, x)
function _adapt_param(to, C::Cholesky)
    return Cholesky(
        MeasureBase.Adapt.adapt(to, getfield(C, :factors)),
        getfield(C, :uplo),
        getfield(C, :info),
    )
end

function _adapt_parameterized(to, d::P) where {P<:ParameterizedMeasure}
    nt = paramsof(d)
    adapted_vals = map(v -> _adapt_param(to, v), values(nt))
    return constructorof(P)(NamedTuple{keys(nt)}(adapted_vals))
end

# Shared flat-batch column helpers for 1D array-variate measures `(k, batch_dims...)`
@inline _mv_as_columns(x::AbstractVecOrMat) = x
@inline _mv_as_columns(X::AbstractArray) =
    reshape(X, (size(X, 1), prod(Base.tail(size(X)))))

@inline _mv_from_columns(y::AbstractVector, ::AbstractVector) = y
@inline _mv_from_columns(Y::AbstractMatrix, X::AbstractMatrix) = Y
@inline _mv_from_columns(Y::AbstractMatrix, X::AbstractArray) =
    reshape(Y, (size(Y, 1), Base.tail(size(X))...))

@inline _mv_column_sums(f, z::AbstractVector) =
    sum(f, z; init = zero(float(eltype(z))))
@inline _mv_column_sums(f, Z::AbstractMatrix) =
    vec(sum(f, Z; dims = 1, init = zero(float(eltype(Z)))))

@inline _mv_column_all(f, z::AbstractVector) = all(f, z)
@inline _mv_column_all(f, Z::AbstractMatrix) = vec(all(f, Z; dims = 1))

@inline _mv_batch_results(r::Number, ::AbstractVector) = r
@inline _mv_batch_results(r::AbstractVector, ::AbstractMatrix) = r
@inline _mv_batch_results(r::AbstractVector, X::AbstractArray) =
    reshape(r, Base.tail(size(X)))

@inline _mv_masked(ℓ::Number, ins::Bool) = ifelse(ins, ℓ, oftype(ℓ, -Inf))
@inline _mv_masked(ℓ::AbstractArray, ins) = ifelse.(ins, ℓ, eltype(ℓ)(-Inf))

@inline _mv_as_row(x::Number) = x
@inline _mv_as_row(ins::AbstractVector) = reshape(ins, 1, :)
@inline _mv_nan_columns(Z::AbstractArray, ins) =
    ifelse.(_mv_as_row(ins), Z, float(eltype(Z))(NaN))
