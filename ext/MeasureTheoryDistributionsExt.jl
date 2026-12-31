module MeasureTheoryDistributionsExt

using Distributions: Distributions
using LinearAlgebra: Symmetric
using MeasureBase: MeasureBase, AbstractMeasure, asmeasure, proxy
using MeasureTheory
using MeasureTheory:
    FairCoin,
    category_probs,
    concentration,
    coprob,
    locationof,
    normalof,
    prob,
    probof,
    scalevalue,
    scaleof,
    scatter_matrix,
    shapeof
using Statistics: cov, mean

const Dists = Distributions

MeasureTheory.iid(μ::Dists.Distribution) = iid(asmeasure(μ))
MeasureTheory.iid(μ::Dists.Distribution, n::Integer, ns::Integer...) = asmeasure(μ)^(n, ns...)

function MeasureTheory.distproxy(d::AbstractMeasure)
    if applicable(proxy, d)
        p = proxy(d)
        p !== d && return distproxy(p)
    end
    throw(MethodError(distproxy, (d,)))
end

# Families that have a scale and maybe a location, in any of their forms
scaled(d) = float(scalevalue(scaleof(d)))
# A negative scale is a reflection, which these symmetric families don't notice
located(d) = float.(promote(locationof(d), abs(scalevalue(scaleof(d)))))

MeasureTheory.distproxy(d::Normal) = Dists.Normal(located(d)...)
MeasureTheory.distproxy(d::Cauchy) = Dists.Cauchy(located(d)...)
MeasureTheory.distproxy(d::Laplace) = Dists.Laplace(located(d)...)
MeasureTheory.distproxy(d::Logistic) = Dists.Logistic(located(d)...)
MeasureTheory.distproxy(d::GeneralizedNormal) = Dists.PGeneralizedGaussian(located(d)..., d.β)
MeasureTheory.distproxy(d::SkewNormal) = Dists.SkewNormal(located(d)..., copysign(float(d.α), scalevalue(scaleof(d)) * d.α))
# The other forms of these two have a `proxy`
MeasureTheory.distproxy(::Gumbel{()}) = Dists.Gumbel()
MeasureTheory.distproxy(d::StudentT{(:ν,)}) = Dists.TDist(d.ν)
MeasureTheory.distproxy(d::LogNormal) = Dists.LogNormal(located(normalof(d))...)
MeasureTheory.distproxy(d::LogitNormal) = Dists.LogitNormal(located(normalof(d))...)
MeasureTheory.distproxy(d::Exponential) = Dists.Exponential(scaled(d))
MeasureTheory.distproxy(d::Rayleigh) = Dists.Rayleigh(scaled(d))
MeasureTheory.distproxy(d::Gamma) = Dists.Gamma(shapeof(d), scaled(d))
MeasureTheory.distproxy(d::InverseGamma) = Dists.InverseGamma(shapeof(d), scaled(d))
MeasureTheory.distproxy(d::Weibull) = Dists.Weibull(shapeof(d), scaled(d))
MeasureTheory.distproxy(d::Lomax) = Dists.Pareto(shapeof(d), scaled(d)) - scaled(d)
function MeasureTheory.distproxy(d::Frechet)
    dist = Dists.Frechet(shapeof(d), scaled(d))
    return haskey(MeasureBase.paramsof(d), :μ) ? dist + d.μ : dist
end
@static if isdefined(Distributions, :LogLogistic)
    MeasureTheory.distproxy(d::LogLogistic) = Dists.LogLogistic(scaled(d), float(shapeof(d)))
end

# Other continuous families
MeasureTheory.distproxy(d::Arcsine) = Dists.Arcsine(float.(MeasureTheory.support_ends(d))...)
MeasureTheory.distproxy(d::Beta) = Dists.Beta(MeasureTheory._beta_ab(d)...)
MeasureTheory.distproxy(d::BetaPrime) = Dists.BetaPrime(MeasureTheory._betaprime_ab(d)...)
MeasureTheory.distproxy(d::Chi) = Dists.Chi(d.ν)
MeasureTheory.distproxy(d::ChiSq) = Dists.Chisq(d.ν)
MeasureTheory.distproxy(d::InverseGaussian) = Dists.InverseGaussian(MeasureTheory._invgauss_mu_lambda(d)...)
MeasureTheory.distproxy(d::Kumaraswamy) = Dists.Kumaraswamy(d.α, d.β)
MeasureTheory.distproxy(d::Pareto) = Dists.Pareto(MeasureTheory._pareto_ka(d)...)
MeasureTheory.distproxy(d::SnedecorF) = Dists.FDist(d.ν1, d.ν2)
MeasureTheory.distproxy(d::TriangularDist{(:a, :b)}) = Dists.SymTriangularDist((d.a + d.b) / 2, (d.b - d.a) / 2)
MeasureTheory.distproxy(d::TriangularDist{(:a, :b, :c)}) = Dists.TriangularDist(d.a, d.b, d.c)
MeasureTheory.distproxy(::Uniform{()}) = Dists.Uniform()
MeasureTheory.distproxy(d::Uniform{(:a, :b)}) = Dists.Uniform(d.a, d.b)
function MeasureTheory.distproxy(d::VonMises)
    (μ, κ) = MeasureTheory._vonmises_mk(d)
    return iszero(κ) ? Dists.Uniform(μ - π, μ + π) : Dists.VonMises(μ, κ)
end

# Discrete families. `Geometric` and `NegativeBinomial` count the events with probability `p`, and Distributions.jl
# counts the other ones.
chance(f, d) = (s = probof(d); s isa FairCoin ? 0.5 : float(f(s)))

MeasureTheory.distproxy(d::Bernoulli) = Dists.Bernoulli(chance(prob, d))
MeasureTheory.distproxy(d::Binomial) = Dists.Binomial(MeasureTheory._trials(d), chance(prob, d))
MeasureTheory.distproxy(d::BetaBinomial) = Dists.BetaBinomial(MeasureTheory._trials(d), MeasureTheory._betabinom_ab(d)...)
MeasureTheory.distproxy(d::Categorical) = Dists.Categorical(collect(category_probs(d)))
MeasureTheory.distproxy(d::DiscreteUniform) = Dists.DiscreteUniform(MeasureTheory.support_ends(d)...)
MeasureTheory.distproxy(d::Geometric) = Dists.Geometric(chance(coprob, d))
MeasureTheory.distproxy(d::Hypergeometric) = Dists.Hypergeometric(map(Int, MeasureTheory._hyper_params(d))...)
MeasureTheory.distproxy(d::NegativeBinomial) = Dists.NegativeBinomial(d.r, chance(coprob, d))
MeasureTheory.distproxy(d::Poisson) = Dists.Poisson(float(MeasureTheory._rate(d)))
MeasureTheory.distproxy(d::Skellam) = Dists.Skellam(MeasureTheory._skellam_rates(d)...)

# Vectors and matrices
MeasureTheory.distproxy(d::CompoundNormal) = Dists.MvNormal(collect(mean(d)), Symmetric(cov(d)))
MeasureTheory.distproxy(d::MvNormal) = Dists.MvNormal(collect(float.(mean(d))), Symmetric(Matrix(float.(cov(d)))))
function MeasureTheory.distproxy(d::MvStudentT)
    k = MeasureTheory.supportdim(d)
    MeasureBase.mspace_elsize(d) == k || throw(ArgumentError("Distributions.jl has no singular MvStudentT"))
    # With normal variates, the same function gives the same location and scale
    z = AffinePushfwd(getfield(proxy(d), :f), Normal()^k)
    return Dists.MvTDist(float(d.ν), collect(float.(mean(z))), Matrix(Symmetric(float.(cov(z)))))
end
MeasureTheory.distproxy(d::Dirichlet) = Dists.Dirichlet(collect(concentration(d)))
MeasureTheory.distproxy(d::DirichletMultinomial) =
    Dists.DirichletMultinomial(MeasureTheory._trials(d), collect(float.(concentration(d))))
MeasureTheory.distproxy(d::Multinomial) = Dists.Multinomial(MeasureTheory._trials(d), collect(category_probs(d)))
MeasureTheory.distproxy(d::LKJCholesky) = Dists.LKJCholesky(d.k, shapeof(d))
MeasureTheory.distproxy(d::Wishart) = Dists.Wishart(float(d.ν), Matrix(Symmetric(float.(scatter_matrix(d)))))
MeasureTheory.distproxy(d::InverseWishart) = Dists.InverseWishart(float(d.ν), Matrix(Symmetric(float.(scatter_matrix(d)))))

# Measures made from others
MeasureTheory.distproxy(d::MeasureBase.Half) = Dists.truncated(distproxy(MeasureBase.unhalf(d)); lower = 0)
MeasureTheory.distproxy(d::AffinePushfwd{(:μ,),<:Any,<:Tuple{Real}}) = distproxy(parent(d)) + d.μ
MeasureTheory.distproxy(d::AffinePushfwd{(:σ,),<:Any,<:Tuple{Real}}) = d.σ * distproxy(parent(d))
MeasureTheory.distproxy(d::AffinePushfwd{(:λ,),<:Any,<:Tuple{Real}}) = inv(d.λ) * distproxy(parent(d))
MeasureTheory.distproxy(d::AffinePushfwd{(:μ, :σ),<:Any,<:Tuple{Real,Real}}) = d.σ * distproxy(parent(d)) + d.μ
MeasureTheory.distproxy(d::AffinePushfwd{(:μ, :λ),<:Any,<:Tuple{Real,Real}}) = inv(d.λ) * distproxy(parent(d)) + d.μ

end # module MeasureTheoryDistributionsExt
