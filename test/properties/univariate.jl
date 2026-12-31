"""
    Family(kind, names, params, variants[, ref]; skip, point)

One univariate family. `variants(p)` returns every parameterization of the *same* measure, so each
law is checked for all of them. `ref(p)` is an independent `Distributions.jl` equivalent.
`skip` lists laws that do not apply (`:csmf` marks families without an upper-tail function), `broken`
lists laws with a known upstream defect, and `point(p, u)` overrides how a variate is placed at level `u`.
"""
struct Family{G,V,R,P}
    kind::Symbol
    names::Vector{Symbol}
    params::G
    variants::V
    ref::R
    point::P
    skip::Vector{Symbol}
    broken::Vector{Symbol}
end
Family(kind, names, params, variants, ref = nothing; point = nothing, skip = Symbol[], broken = Symbol[]) =
    Family(kind, names, params, variants, ref, point, skip, broken)

halved(d) = Dists.truncated(d, 0.0, Inf)

"Every family, with shape parameters from `shape`"
families(shape) = [
    ######## Continuous, location-scale
    Family(:continuous, [:Normal], params(μ = location, σ = scale),
        p -> (Normal(p.μ, p.σ), Normal(μ = p.μ, λ = inv(p.σ)), Normal(μ = p.μ, σ² = p.σ^2),
            Normal(μ = p.μ, τ = inv(p.σ^2)), Normal(μ = p.μ, logσ = log(p.σ))),
        p -> Dists.Normal(p.μ, p.σ)),
    Family(:continuous, [:Normal], params(σ = scale),
        p -> (Normal(σ = p.σ), Normal(λ = inv(p.σ)), Normal(σ² = p.σ^2), Normal(τ = inv(p.σ^2))),
        p -> Dists.Normal(0.0, p.σ)),
    Family(:continuous, [:Normal], params(μ = location), p -> (Normal(μ = p.μ),), p -> Dists.Normal(p.μ, 1.0)),
    Family(:continuous, [:Cauchy], params(μ = location, σ = scale),
        p -> (Cauchy(p.μ, p.σ), Cauchy(μ = p.μ, λ = inv(p.σ))), p -> Dists.Cauchy(p.μ, p.σ); skip = [:moments]),
    Family(:continuous, [:Laplace], params(μ = location, σ = scale),
        p -> (Laplace(p.μ, p.σ), Laplace(μ = p.μ, λ = inv(p.σ))), p -> Dists.Laplace(p.μ, p.σ)),
    Family(:continuous, [:StudentT], params(ν = shape, μ = location, σ = scale),
        p -> (StudentT(p.ν, p.μ, p.σ), StudentT(ν = p.ν, μ = p.μ, λ = inv(p.σ))),
        p -> p.σ * Dists.TDist(p.ν) + p.μ; skip = [:refcdf]),
    Family(:continuous, [:Logistic], params(μ = location, σ = scale),
        p -> (Logistic(p.μ, p.σ), Logistic(μ = p.μ, λ = inv(p.σ))), p -> Dists.Logistic(p.μ, p.σ)),
    Family(:continuous, [:Gumbel], params(μ = location, β = scale),
        p -> (Gumbel(p.μ, p.β),), p -> Dists.Gumbel(p.μ, p.β)),
    Family(:continuous, [:GeneralizedNormal], params(μ = location, σ = scale, β = positive(0.5, 10.0)),
        p -> (GeneralizedNormal(p.μ, p.σ, p.β), GeneralizedNormal(μ = p.μ, λ = inv(p.σ), β = p.β)),
        p -> Dists.PGeneralizedGaussian(p.μ, p.σ, p.β)),
    Family(:continuous, [:SkewNormal], params(μ = location, σ = scale, α = between(-20.0, 20.0)),
        p -> (SkewNormal(p.μ, p.σ, p.α), SkewNormal(μ = p.μ, λ = inv(p.σ), α = p.α)),
        p -> Dists.SkewNormal(p.μ, p.σ, p.α);
        point = (p, u) -> p.μ + p.σ * (10u - 5), skip = [:refcdf]),
    ######## Continuous, bounded
    Family(:continuous, [:Uniform], params(a = location, w = scale),
        p -> (Uniform(p.a, p.a + p.w),), p -> Dists.Uniform(p.a, p.a + p.w); skip = [:asparams]),
    Family(:continuous, [:Arcsine], params(a = location, w = scale),
        p -> (Arcsine(p.a, p.a + p.w),), p -> Dists.Arcsine(p.a, p.a + p.w); skip = [:asparams]),
    Family(:continuous, [:TriangularDist], params(a = location, w = scale, m = between(0.01, 0.99)),
        p -> (TriangularDist(p.a, p.a + p.w, p.a + p.m * p.w),),
        p -> Dists.TriangularDist(p.a, p.a + p.w, p.a + p.m * p.w); skip = [:asparams]),
    Family(:continuous, [:TriangularDist], params(a = location, w = scale),
        p -> (TriangularDist(p.a, p.a + p.w),), p -> Dists.SymTriangularDist(p.a + p.w / 2, p.w / 2); skip = [:asparams]),
    Family(:continuous, [:Beta], params(α = shape, β = shape),
        p -> (Beta(p.α, p.β), Beta(μ = p.α / (p.α + p.β), ν = p.α + p.β),
            Beta(logitμ = log(p.α / p.β), ν = p.α + p.β)),
        p -> Dists.Beta(p.α, p.β)),
    Family(:continuous, [:Beta], params(α = shape), p -> (Beta(α = p.α), Beta(p.α, 1.0)), p -> Dists.Beta(p.α, 1.0)),
    Family(:continuous, [:Beta], params(β = shape), p -> (Beta(β = p.β), Beta(1.0, p.β)), p -> Dists.Beta(1.0, p.β)),
    Family(:continuous, [:Kumaraswamy], params(α = shape, β = shape),
        p -> (Kumaraswamy(p.α, p.β),), p -> Dists.Kumaraswamy(p.α, p.β)),
    Family(:continuous, [:LogitNormal], params(μ = between(-3.0, 3.0), σ = positive(0.1, 3.0)),
        p -> (LogitNormal(μ_logit = p.μ, σ_logit = p.σ), LogitNormal(μ_logit = p.μ, λ_logit = inv(p.σ)),
            LogitNormal(μ_logit = p.μ, σ²_logit = p.σ^2), LogitNormal(μ_logit = p.μ, τ_logit = inv(p.σ^2)),
            LogitNormal(μ_logit = p.μ, logσ_logit = log(p.σ))),
        p -> Dists.LogitNormal(p.μ, p.σ); skip = [:moments]),
    Family(:continuous, [:VonMises], params(μ = between(-3.0, 3.0), κ = positive(0.05, 500.0)),
        p -> (VonMises(p.μ, p.κ),), p -> Dists.VonMises(p.μ, p.κ);
        point = (p, u) -> p.μ + 0.999 * π * (2u - 1), skip = [:moments, :smf, :transport, :as]),
    ######## Continuous, positive
    Family(:continuous, [:Exponential], params(β = scale),
        p -> (Exponential(p.β), Exponential(λ = inv(p.β)), Exponential(logβ = log(p.β)), Exponential(logλ = -log(p.β))),
        p -> Dists.Exponential(p.β)),
    Family(:continuous, [:Gamma], params(k = shape, σ = scale),
        p -> (Gamma(p.k, p.σ), Gamma(k = p.k, λ = inv(p.σ)), Gamma(k = p.k, logσ = log(p.σ)),
            Gamma(k = p.k, logλ = -log(p.σ)), Gamma(μ = p.k * p.σ, ϕ = inv(p.k))),
        p -> Dists.Gamma(p.k, p.σ)),
    Family(:continuous, [:InverseGamma], params(k = shape, σ = scale),
        p -> (InverseGamma(p.k, p.σ), InverseGamma(k = p.k, λ = inv(p.σ)), InverseGamma(k = p.k, logσ = log(p.σ)),
            InverseGamma(k = p.k, logλ = -log(p.σ))),
        p -> Dists.InverseGamma(p.k, p.σ)),
    Family(:continuous, [:InverseGamma], params(μ = scale, ϕ = positive(0.05, 5.0)),
        p -> (InverseGamma(μ = p.μ, ϕ = p.ϕ),),
        p -> Dists.InverseGamma(2 + inv(p.ϕ), p.μ * (1 + inv(p.ϕ)))),
    Family(:continuous, [:ScaledInvChiSq], params(ν = shape, s² = scale),
        p -> (ScaledInvChiSq(p.ν, p.s²),), p -> Dists.InverseGamma(p.ν / 2, p.ν * p.s² / 2)),
    Family(:continuous, [:SnedecorF], params(ν1 = shape, ν2 = shape),
        p -> (SnedecorF(p.ν1, p.ν2),), p -> Dists.FDist(p.ν1, p.ν2); skip = [:refcdf]),
    Family(:continuous, [:BetaPrime], params(α = shape, β = shape),
        p -> (BetaPrime(p.α, p.β),), p -> Dists.BetaPrime(p.α, p.β)),
    Family(:continuous, [:BetaPrime], params(α = shape, ν = shape),
        p -> (BetaPrime(μ = p.α / p.ν, ν = p.ν),), p -> Dists.BetaPrime(p.α, p.ν + 1)),
    Family(:continuous, [:ChiSq], params(ν = shape), p -> (ChiSq(p.ν),), p -> Dists.Chisq(p.ν)),
    Family(:continuous, [:InvChiSq], params(ν = shape), p -> (InvChiSq(p.ν),), p -> Dists.InverseGamma(p.ν / 2, 0.5)),
    Family(:continuous, [:Chi], params(ν = shape), p -> (Chi(p.ν),), p -> Dists.Chi(p.ν)),
    Family(:continuous, [:Rayleigh], params(σ = scale),
        p -> (Rayleigh(p.σ), Rayleigh(λ = inv(p.σ))), p -> Dists.Rayleigh(p.σ)),
    Family(:continuous, [:Weibull], params(k = shape, σ = scale),
        p -> (Weibull(p.k, p.σ), Weibull(k = p.k, λ = inv(p.σ)), Weibull(k = p.k, logσ = log(p.σ)),
            Weibull(k = p.k, logλ = -log(p.σ))),
        p -> Dists.Weibull(p.k, p.σ)),
    Family(:continuous, [:LogNormal], params(μ = between(-3.0, 3.0), σ = positive(0.05, 3.0)),
        p -> (LogNormal(μ_log = p.μ, σ_log = p.σ), LogNormal(μ_log = p.μ, λ_log = inv(p.σ)),
            LogNormal(μ_log = p.μ, σ²_log = p.σ^2), LogNormal(μ_log = p.μ, τ_log = inv(p.σ^2)),
            LogNormal(μ_log = p.μ, logσ_log = log(p.σ)),
            LogNormal(μ = exp(p.μ + p.σ^2 / 2), ϕ = expm1(p.σ^2))),
        p -> Dists.LogNormal(p.μ, p.σ)),
    Family(:continuous, [:InverseGaussian], params(μ = scale, λ = scale),
        p -> (InverseGaussian(p.μ, p.λ), InverseGaussian(μ = p.μ, ϕ = inv(p.λ))),
        p -> Dists.InverseGaussian(p.μ, p.λ)),
    Family(:continuous, [:InverseGaussian], params(μ = positive(5.0, 200.0), λ = positive(0.02, 0.5)),    # μ ≫ λ: extreme skew
        p -> (InverseGaussian(p.μ, p.λ),), p -> Dists.InverseGaussian(p.μ, p.λ); skip = [:refcdf]),
    Family(:continuous, [:Pareto], params(k = shape, a = scale), p -> (Pareto(p.k, p.a),), p -> Dists.Pareto(p.k, p.a)),
    Family(:continuous, [:Lomax], params(k = shape, σ = scale),
        p -> (Lomax(p.k, p.σ), Lomax(k = p.k, λ = inv(p.σ))), p -> Dists.Pareto(p.k, p.σ) - p.σ),
    Family(:continuous, [:LogLogistic], params(k = shape, σ = scale),
        p -> (LogLogistic(p.k, p.σ), LogLogistic(k = p.k, λ = inv(p.σ)))),
    Family(:continuous, [:Frechet], params(k = shape, σ = scale),
        p -> (Frechet(p.k, p.σ), Frechet(k = p.k, λ = inv(p.σ)), Frechet(p.k, 0.0, p.σ)),
        p -> Dists.Frechet(p.k, p.σ)),
    Family(:continuous, [:Frechet], params(k = shape, μ = location, σ = scale),
        p -> (Frechet(p.k, p.μ, p.σ),), p -> Dists.Frechet(p.k, p.σ) + p.μ),
    ######## Forms with defaulted parameters, which have their own density and smf methods
    (Family(:continuous, [nameof(typeof(d))], Data.Just((;)), _ -> (d,), _ -> r; skip = [:gradient, skip...]) for (d, r, skip...) in (
        (Normal(), Dists.Normal()), (Cauchy(), Dists.Cauchy(), :moments), (Laplace(), Dists.Laplace()),
        (Logistic(), Dists.Logistic()), (Gumbel(), Dists.Gumbel()), (Exponential(), Dists.Exponential()),
        (Rayleigh(), Dists.Rayleigh()), (LogNormal(), Dists.LogNormal()), (LogitNormal(), Dists.LogitNormal(), :moments),
        (Uniform(), Dists.Uniform()), (Beta(), Dists.Uniform()), (Arcsine(), Dists.Arcsine()),
    ))...,
    Family(:discrete, [:Bernoulli], Data.Just((;)), _ -> (Bernoulli(),), _ -> Dists.Bernoulli(0.5); skip = [:gradient]),
    Family(:discrete, [:Poisson], Data.Just((;)), _ -> (Poisson(),), _ -> Dists.Poisson(1.0); skip = [:gradient]),
    Family(:continuous, [:StudentT], params(ν = shape), p -> (StudentT(p.ν),), p -> Dists.TDist(p.ν); skip = [:refcdf]),
    Family(:continuous, [:Gamma], params(k = shape), p -> (Gamma(p.k),), p -> Dists.Gamma(p.k, 1.0)),
    Family(:continuous, [:InverseGamma], params(k = shape), p -> (InverseGamma(p.k),), p -> Dists.InverseGamma(p.k, 1.0)),
    Family(:continuous, [:Weibull], params(k = shape), p -> (Weibull(p.k),), p -> Dists.Weibull(p.k, 1.0)),
    Family(:continuous, [:Lomax], params(k = shape), p -> (Lomax(p.k),), p -> Dists.Pareto(p.k, 1.0) - 1.0),
    Family(:continuous, [:Pareto], params(k = shape), p -> (Pareto(p.k),), p -> Dists.Pareto(p.k, 1.0)),
    Family(:continuous, [:LogLogistic], params(k = shape), p -> (LogLogistic(p.k),)),
    Family(:continuous, [:Frechet], params(k = shape), p -> (Frechet(p.k),), p -> Dists.Frechet(p.k, 1.0)),
    Family(:continuous, [:SkewNormal], params(α = between(-20.0, 20.0)), p -> (SkewNormal(p.α),),
        p -> Dists.SkewNormal(0.0, 1.0, p.α); point = (p, u) -> 10u - 5, skip = [:refcdf]),
    Family(:continuous, [:GeneralizedNormal], params(β = positive(0.5, 10.0)), p -> (GeneralizedNormal(p.β),),
        p -> Dists.PGeneralizedGaussian(0.0, 1.0, p.β)),
    ######## Half families. `insupportof(::Half, x)` in MeasureBase compares `x ≥ 0` before checking its type,
    ######## and `invlogsmf` and the quantiles at 0 and 1 of a `Half` lose accuracy, because they go through `exp(l)`.
    Family(:continuous, [:HalfNormal], params(σ = scale), p -> (HalfNormal(p.σ),),
        p -> halved(Dists.Normal(0.0, p.σ)); skip = [:asparams, :log_tails], broken = [:wrong_types]),
    Family(:continuous, [:HalfCauchy], params(σ = scale), p -> (HalfCauchy(p.σ),),
        p -> halved(Dists.Cauchy(0.0, p.σ)); skip = [:moments, :asparams, :log_tails], broken = [:wrong_types]),
    Family(:continuous, [:HalfStudentT], params(ν = shape, σ = scale), p -> (HalfStudentT(p.ν, p.σ),),
        p -> halved(p.σ * Dists.TDist(p.ν)); skip = [:moments, :asparams, :log_tails, :refcdf], broken = [:wrong_types]),
    Family(:continuous, [:HalfLaplace], params(σ = scale), p -> (HalfLaplace(p.σ),),
        p -> Dists.Exponential(p.σ); skip = [:asparams, :log_tails], broken = [:wrong_types]),
    Family(:continuous, [:HalfLogistic], params(σ = scale), p -> (HalfLogistic(p.σ),),
        p -> halved(Dists.Logistic(0.0, p.σ)); skip = [:moments, :asparams, :log_tails], broken = [:wrong_types]),
    Family(:continuous, [:HalfGeneralizedNormal], params(β = positive(0.5, 10.0), σ = scale),
        p -> (HalfGeneralizedNormal(p.β, p.σ),),
        p -> halved(Dists.PGeneralizedGaussian(0.0, p.σ, p.β)); skip = [:moments, :asparams, :log_tails], broken = [:wrong_types]),
    ######## Discrete
    Family(:discrete, [:Bernoulli], params(p = probability),
        p -> (Bernoulli(p.p), Bernoulli(logitp = logit(p.p)), Bernoulli(probitp = norminvcdf(p.p))),
        p -> Dists.Bernoulli(p.p)),
    Family(:discrete, [:Binomial], params(n = Data.Integers(0, 60), p = probability),
        p -> (Binomial(p.n, p.p), Binomial(n = p.n, logitp = logit(p.p)), Binomial(n = p.n, probitp = norminvcdf(p.p))),
        p -> Dists.Binomial(p.n, p.p)),
    Family(:discrete, [:Poisson], params(λ = positive(0.01, 60.0)),
        p -> (Poisson(p.λ), Poisson(logλ = log(p.λ))), p -> Dists.Poisson(p.λ)),
    Family(:discrete, [:NegativeBinomial], params(r = shape, p = between(0.01, 0.95)),
        p -> (NegativeBinomial(p.r, p.p), NegativeBinomial(r = p.r, logitp = logit(p.p)),
            NegativeBinomial(r = p.r, λ = p.r * p.p / (1 - p.p)),
            NegativeBinomial(r = p.r, logλ = log(p.r * p.p / (1 - p.p)))),
        p -> Dists.NegativeBinomial(p.r, 1 - p.p)),
    Family(:discrete, [:BetaBinomial], params(n = Data.Integers(0, 40), α = shape, β = shape),
        p -> (BetaBinomial(p.n, p.α, p.β), BetaBinomial(n = p.n, μ = p.α / (p.α + p.β), ν = p.α + p.β),
            BetaBinomial(n = p.n, logitμ = log(p.α / p.β), ν = p.α + p.β)),
        p -> Dists.BetaBinomial(p.n, p.α, p.β)),
    Family(:discrete, [:Categorical], params(w = vectors(positive(1e-3, 10.0), 1, 8), c = between(-300.0, 300.0)),
        p -> (Categorical(p.w ./ sum(p.w)), Categorical(logp = log.(p.w) .+ p.c)),
        p -> Dists.Categorical(p.w ./ sum(p.w)); skip = [:moments, :gradient, :asparams]),
    Family(:discrete, [:Geometric], params(p = between(0.001, 0.95)),
        p -> (Geometric(p.p), Geometric(logitp = logit(p.p)), Geometric(probitp = norminvcdf(p.p)),
            Geometric(μ = p.p / (1 - p.p)), Geometric(logμ = logit(p.p))),
        p -> Dists.Geometric(1 - p.p)),
    Family(:discrete, [:DiscreteUniform], params(a = Data.Integers(-50, 50), w = Data.Integers(0, 60)),
        p -> (DiscreteUniform(p.a, p.a + p.w),), p -> Dists.DiscreteUniform(p.a, p.a + p.w); skip = [:gradient, :asparams]),
    Family(:discrete, [:Hypergeometric],
        params(s = Data.Integers(0, 40), f = Data.Integers(0, 40), t = between(0.0, 1.0)),
        p -> (n = floor(Int, p.t * (p.s + p.f)); (Hypergeometric(p.s, p.f, n), Hypergeometric(N = p.s + p.f, K = p.s, n = n))),
        p -> Dists.Hypergeometric(p.s, p.f, floor(Int, p.t * (p.s + p.f))); skip = [:gradient, :asparams]),
    Family(:discrete, [:Skellam], params(λ1 = positive(0.05, 40.0), λ2 = positive(0.05, 40.0)),
        p -> (Skellam(p.λ1, p.λ2), Skellam(logλ1 = log(p.λ1), logλ2 = log(p.λ2))),
        p -> Dists.Skellam(p.λ1, p.λ2);
        point = (p, u) -> round(Int, p.λ1 - p.λ2 + sqrt(p.λ1 + p.λ2) * (8u - 4)), skip = [:smf]),
    Family(:discrete, [:DiscreteLaplace], params(μ = Data.Integers(-10, 10), σ = scale),
        p -> (DiscreteLaplace(p.μ, p.σ), DiscreteLaplace(μ = p.μ, λ = inv(p.σ)), DiscreteLaplace(μ = p.μ, p = exp(-inv(p.σ))));
        skip = [:gradient, :asparams]),
    Family(:discrete, [:StickBreakingPredictive], params(α = positive(0.1, 20.0)),
        p -> (StickBreaking(p.α) ▷ StickBreakingDiscrete,); skip = [:moments, :gradient, :asparams]),
    # With a discount, some quantiles are too large for an `Int`
    Family(:discrete, [:StickBreakingPredictive], params(α = positive(0.1, 20.0), d = between(0.0, 0.8)),
        p -> (StickBreaking(p.α, p.d) ▷ StickBreakingDiscrete,); skip = [:moments, :gradient, :asparams, :smf]),
]
const FAMILIES = families(shape)

applies(fam::Family, law::Symbol) = !(law in fam.skip)

"""
Laws for both tails, for log-probabilities `l` from close to 0 to far below that of the smallest number. The tolerances
are relative, so a tail can't be lost to rounding.
"""
function tail_laws(fam::Family, label = "")
    applies(fam, :smf) && applies(fam, :log_tails) || return
    lower = ("lower", smf, invsmf, MB.logsmf, MB.invlogsmf, 1)
    upper = ("upper", MB.csmf, MB.invcsmf, MB.logcsmf, MB.invlogcsmf, -1)
    for (tail, F, invF, logF, invlogF, sign) in (lower, upper)
        check("$(label)the $tail tail and its log have accurate inverses", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                solves(x -> logF(d, x), invlogF(d, l), l; rtol = 1e-9, atol = 0.0) &&
                    (l < -700 || solves(x -> F(d, x), invF(d, exp(l)), exp(l); rtol = 1e-9, atol = 0.0))
            end
        end
        # So `logF` is right if it's right at one point
        check("$(label)the derivative of the $tail tail's log is the hazard rate", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                x = invlogF(d, l)
                # If the derivative of the tail or of `1 / x` underflows, it's no use for that of the log
                insupportof(d, x) && 1e-150 < abs(x) < 1e150 && (l < -709 || logdensityof(d, x) > -690) || return true
                hazard = logdensityof(d, x) - logF(d, x)
                slope = sign * ForwardDiff.derivative(t -> logF(d, t), x)
                !isfinite(hazard) || approx(slope, exp(hazard); rtol = 1e-6, atol = 0.0)
            end
        end
        check("$(label)the $tail tail's probability and log agree", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                x = invlogF(d, l)
                approx(F(d, x), exp(logF(d, x)); rtol = 1e-11, atol = floatmin())
            end
        end
    end
    check("$(label)quantiles agree at both ends", fam.params; examples = 20) do p
        all(fam.variants(p)) do d
            lo, hi = invsmf(d, 0.0), invsmf(d, 1.0)
            isequal(lo, MB.invcsmf(d, 1.0)) && isequal(hi, MB.invcsmf(d, 0.0)) &&
                isequal(lo, MB.invlogsmf(d, -Inf)) && isequal(hi, MB.invlogsmf(d, 0.0)) &&
                isequal(lo, MB.invlogcsmf(d, 0.0)) && isequal(hi, MB.invlogcsmf(d, -Inf)) &&
                smf(d, lo) == 0 && smf(d, hi) == 1 && !insupportof(d, prevfloat(lo)) && !insupportof(d, nextfloat(hi))
        end
    end
end

"""
The same for counts. A quantile is the first integer that reaches a level, so it can be checked without a tolerance.
"""
function discrete_tail_laws(fam::Family, label = "")
    applies(fam, :smf) || return
    lower = ("lower", smf, invsmf, MB.logsmf, MB.invlogsmf, ≥)
    upper = ("upper", MB.csmf, MB.invcsmf, MB.logcsmf, MB.invlogcsmf, ≤)
    for (tail, F, invF, logF, invlogF, reaches) in (lower, upper)
        isfirst(F, k, p) = reaches(F(k), p) && !reaches(F(k - 1), p)
        check("$(label)quantiles of the $tail tail are the first to reach their level", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                0 < exp(l) < 1 && !isfirst(k -> F(d, k), invF(d, exp(l)), exp(l)) && return false
                isfirst(k -> logF(d, k), invlogF(d, l), l)
            end
        end
        check("$(label)the $tail tail's probability and log agree", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                k = invlogF(d, l)
                approx(F(d, k), exp(logF(d, k)); rtol = 1e-11, atol = floatmin())
            end
        end
        check("$(label)the density adds up to the log of the $tail tail", fam.params, loglevel) do p, l
            all(fam.variants(p)) do d
                k = invlogF(d, l)
                (more, less) = tail == "lower" ? (k, k - 1) : (k - 1, k)
                approx(LEF.logaddexp(logF(d, less), logdensityof(d, k)), logF(d, more); rtol = 1e-10, atol = 1e-12)
            end
        end
    end
    check("$(label)both tails add up to one", fam.params, level) do p, u
        all(fam.variants(p)) do d
            k = invsmf(d, u)
            approx(smf(d, k) + MB.csmf(d, k), 1.0; atol = 1e-13)
        end
    end
    check("$(label)intervals", fam.params, level, level) do p, u, v
        all(fam.variants(p)) do d
            a, b = invsmf(d, u), invsmf(d, v)
            q = smf(d, a, b)
            approx(q, smf(d, b) - smf(d, a); atol = 1e-13) && approx(smf(d, a, invsmf(d, a, q)), q; atol = 1e-13)
        end
    end
    check("$(label)quantiles agree at both ends", fam.params; examples = 20) do p
        all(fam.variants(p)) do d
            lo, hi = invsmf(d, 0.0), invsmf(d, 1.0)
            lo == MB.invcsmf(d, 1.0) == MB.invlogsmf(d, -Inf) == MB.invlogcsmf(d, 0.0) &&
                hi == MB.invcsmf(d, 0.0) == MB.invlogsmf(d, 0.0) == MB.invlogcsmf(d, -Inf) &&
                (isinf(lo) || insupportof(d, lo)) && !insupportof(d, lo - 1) && !insupportof(d, hi + 1) && smf(d, lo - 1) == 0 && smf(d, hi) == 1
        end
    end
end

"Place a variate at quantile level `u`"
function variate(fam::Family, p, u)
    fam.point === nothing || return fam.point(p, u)
    if fam.ref !== nothing
        x = Dists.quantile(fam.ref(p), u)
        isfinite(x) && return x    # `quantile(FDist(2.0, 0.3), 0.997)` is `Inf`
    end
    return invsmf(first(fam.variants(p)), u)
end
variate(fam::Family{G,V,Nothing}, p, u) where {G,V} =
    applies(fam, :smf) ? invsmf(first(fam.variants(p)), u) : rand(Xoshiro(round(Int, u * GRID)), first(fam.variants(p)))

# Laws shared by continuous and discrete families
function common_laws(fam::Family)
    check("total on arbitrary reals; zero density off support", fam.params, any_real) do p, x
        all(d -> safe_density(d, x), fam.variants(p))
    end
    check("an Int and its Float64 value are the same point", fam.params, any_int) do p, n
        all(fam.variants(p)) do d
            approx(logdensityof(d, n), logdensityof(d, Float64(n))) &&
                (!applies(fam, :smf) || approx(smf(d, n), smf(d, Float64(n))))
        end
    end
    check("variates of a wrong type are errors, and not in the support", fam.params; examples = 20, broken = :wrong_types in fam.broken) do p
        all(wrong_types_are_errors, fam.variants(p))
    end
    check("all parameterizations are the same measure", fam.params, level) do p, u
        x = variate(fam, p, u)
        ds = fam.variants(p)
        all(d -> approx(logdensityof(d, x), logdensityof(first(ds), x)), ds)
    end
    fam.ref === nothing || check("log-density matches Distributions.jl", fam.params, level) do p, u
        x = variate(fam, p, u)
        all(d -> approx(logdensityof(d, x), Dists.logpdf(fam.ref(p), x)), fam.variants(p))
    end
    fam.ref === nothing || !applies(fam, :moments) || check("mean, var, std match Distributions.jl", fam.params) do p
        m, v = Dists.mean(fam.ref(p)), Dists.var(fam.ref(p))
        all(fam.variants(p)) do d
            (!isfinite(m) || approx(mean(d), m)) &&
                (!isfinite(v) || (approx(var(d), v; rtol = 1e-6) && approx(std(d), sqrt(v); rtol = 1e-6)))
        end
    end
    check("draws are reproducible, in support, and respect Float32 contexts", fam.params, seed) do p, s
        all(fam.variants(p)) do d
            x = rand(Xoshiro(s), d)
            y = rand(MB.GenContext{Float32}(Xoshiro(s)), d)
            insupportof(d, x) && isfinite(logdensityof(d, x)) && isequal(x, rand(Xoshiro(s), d)) &&
                (y isa Integer || y isa Float32)
        end
    end
    check("logdensities == logdensityof elementwise", fam.params, vectors(level, 0, 5)) do p, us
        xs = typeof(variate(fam, p, 0.5))[variate(fam, p, u) for u in us]
        all(d -> isapprox(logdensities(d, xs), Float64[logdensityof(d, x) for x in xs]; rtol = 1e-10, atol = 1e-10), fam.variants(p))
    end
    check("logdensity_rel is the difference of log-densities", fam.params, fam.params, level) do p, q, u
        x = variate(fam, p, u)
        a, b = first(fam.variants(p)), last(fam.variants(q))
        la, lb = logdensityof(a, x), logdensityof(b, x)
        !(isfinite(la) && isfinite(lb)) ||
            (approx(logdensity_rel(a, b, x), la - lb) && approx(logdensity_rel(b, a, x), lb - la))
    end
    applies(fam, :gradient) && for (name, F) in (("log-density", logdensityof), ("smf", smf))
        F === smf && !applies(fam, :smf) && continue
        check("ForwardDiff gradient of the $name in parameters matches finite differences", fam.params, smooth_level) do p, u
            x = variate(fam, p, u)
            names = filter(k -> p[k] isa AbstractFloat, keys(p))
            fixed = p[filter(k -> !(k in names), keys(p))]
            rebuild(v) = merge(fixed, NamedTuple{names}(Tuple(v)))
            θ = Float64[p[k] for k in names]
            all(i -> gradient_matches_fd(v -> F(fam.variants(rebuild(v))[i], x), θ), eachindex(fam.variants(p)))
        end
    end
    applies(fam, :asparams) && check("asparams is a bijection onto valid parameters", fam.params, vectors(between(-2.0, 2.0), 4)) do p, zs
        all(fam.variants(p)) do d
            fixed = haskey(p, :n) ? (n = p.n,) : (;)
            t = isempty(fixed) ? asparams(d) : asparams(d, fixed)
            z = zs[1:TV.dimension(t)]
            θ = TV.transform(t, z)
            d′ = MeasureTheory.ConstructionBase.constructorof(typeof(d))(θ)
            isapprox(TV.inverse(t, θ), z; atol = 1e-6) && insupportof(d′, testvalue(d′))
        end
    end
end

"Values that are uniform if `xs` are draws from `d`. Measures without `smf` use their density or the reference."
levels(fam::Family, p, d, xs, rng) =
    fam.kind === :discrete ? discrete_levels(d, xs, rng) :
    applies(fam, :smf) ? [smf(d, Float64(x)) for x in xs] : [Dists.cdf(fam.ref(p), Float64(x)) for x in xs]

draw_laws(fam::Family) =
    check("single draws, Float32 draws and powers have the right distribution", fam.params, seed; examples = min(EXAMPLES, 10)) do p, s
        rng = Xoshiro(s)
        all(fam.variants(p)) do d
            looks_uniform(levels(fam, p, d, [rand(rng, d) for _ in 1:DRAWS], rng)) &&
                looks_uniform(levels(fam, p, d, [rand(rng, Float32, d) for _ in 1:DRAWS], rng)) &&
                looks_uniform(levels(fam, p, d, rand(rng, d^DRAWS), rng))
        end
    end

# Parameters and variates in Float32 give results in Float32, which are close to those in Float64
function float32_laws(fam::Family)
    close(y, z; tol = 1e-3) = y isa Float32 && (isequal(y, Float32(z)) || isapprox(y, z; rtol = tol, atol = tol))
    # A measure with parameters in Float32, the same one in Float64, and a variate
    law(f, name, gens...) = check(name, fam.params, level, gens...) do p, u, args...
        p32 = map(in_float32, p)
        x = in_float32(variate(fam, map(in_float64, p32), u))
        all(d -> !in_support32(d, x) || f(d, in_float64(d), x, args...), fam.variants(p32))
    end
    # Some variants have another number type, for example `Beta(α, 1.0)`
    in_support32(d, x) = (T = numbertypes(d); T == [Float32] || (isempty(T) && x isa Float32)) && insupportof(d, x)
    law("densities of a Float32 measure are Float32, and accurate") do d, d64, x
        close(logdensityof(d, x), logdensityof(d64, in_float64(x))) && eltype(logdensities(d, [x, x])) === Float32
    end
    applies(fam, :moments) && law("moments of a Float32 measure are Float32, and accurate") do d, d64, _
        isempty(numbertypes(d)) || all(m -> close(m(d), m(d64); tol = 1e-4), (mean, var, std))
    end
    applies(fam, :smf) || return
    law("the CDF of a Float32 measure is Float32, and accurate") do d, d64, x
        x64 = in_float64(x)
        all(F -> close(F(d, x), F(d64, x64)), (smf, MB.csmf, MB.logsmf, MB.logcsmf)) &&
            close(smf(d, x, x + 1), smf(d64, x64, in_float64(x + 1)))
    end
    fam.kind === :continuous || return
    # Is `q` between the values of `F` at points of the support that are close to `y`?
    function solves32(F, d64, y, q)
        lo, hi = nextfloat(Float64(invsmf(d64, 0.0))), prevfloat(Float64(invsmf(d64, 1.0)))
        return y isa Float32 &&
               solves(x -> F(d64, clamp(x, lo, hi)), Float64(y), Float64(q); near = 32 * eps(Float32), rtol = 1e-3, atol = 1e-3)
    end
    law("quantiles of a Float32 measure are Float32, and accurate", between(0.001, 0.999)) do d, d64, _, q
        q, l = Float32(q), log(Float32(q))
        solves32(smf, d64, invsmf(d, q), q) && solves32(MB.csmf, d64, MB.invcsmf(d, q), q) &&
            solves32(MB.logsmf, d64, MB.invlogsmf(d, l), l) && solves32(MB.logcsmf, d64, MB.invlogcsmf(d, l), l)
    end
    applies(fam, :transport) && law("transports of a Float32 measure are Float32, and accurate", between(-3.0, 3.0)) do d, d64, x, z
        all((Normal(), StdUniform(), StdExponential(), StdLogistic())) do ν
            w = Float32(transport_to(ν, Normal())(z))
            y = transport_to(d, ν)(w)
            # MeasureBase replaces smaller tails by this one
            in_range = min(smf(d64, Float64(x)), MB.csmf(d64, Float64(x))) > floatmin(Float32)
            (!in_range || close(transport_to(ν, d)(x), transport_to(ν, d64)(Float64(x)))) && solves32((e, t) -> transport_to(ν, e)(t), d64, y, w)
        end
    end
end

function continuous_laws(fam::Family)
    applies(fam, :smf) && begin
        check("smf is a CDF on arbitrary reals", fam.params, any_real, any_real) do p, x, y
            all(d -> cdf_laws(t -> smf(d, t), x, y) && tails_are_total(d, x), fam.variants(p))
        end
        check("logsmf is the log of smf", fam.params, level) do p, u
            x = variate(fam, p, u)
            all(d -> (F = smf(d, x); F < floatmin() || approx(MB.logsmf(d, x), log(F))), fam.variants(p))
        end
        applies(fam, :csmf) && check("csmf and logcsmf complement smf", fam.params, level) do p, u
            x = variate(fam, p, u)
            all(fam.variants(p)) do d
                S = MB.csmf(d, x)
                approx(smf(d, x) + S, 1.0; atol = 1e-10) && (S < floatmin() || approx(MB.logcsmf(d, x), log(S)))
            end
        end
        fam.ref === nothing || !applies(fam, :refcdf) || check("smf matches Distributions.jl", fam.params, level) do p, u
            x = variate(fam, p, u)
            all(d -> approx(smf(d, x), Dists.cdf(fam.ref(p), x)), fam.variants(p))
        end
        check("invsmf inverts smf in both tails", fam.params, positive(1e-12, 0.5)) do p, q
            all(fam.variants(p)) do d
                solves(x -> smf(d, x), invsmf(d, q), q) && solves(x -> smf(d, x), invsmf(d, 1 - q), 1 - q)
            end
        end
        applies(fam, :csmf) && check("invcsmf inverts csmf in both tails", fam.params, positive(1e-12, 0.5)) do p, q
            all(fam.variants(p)) do d
                solves(x -> MB.csmf(d, x), MB.invcsmf(d, q), q) && solves(x -> MB.csmf(d, x), MB.invcsmf(d, 1 - q), 1 - q)
            end
        end
        check("density is the derivative of smf", fam.params, level) do p, u
            x = variate(fam, p, u)
            all(d -> approx(ForwardDiff.derivative(t -> smf(d, t), x), densityof(d, x); rtol = 1e-5, atol = 1e-8), fam.variants(p))
        end
    end
    applies(fam, :transport) && for (ν, νname) in ((Normal(), "Normal"), (StdUniform(), "StdUniform"), (StdExponential(), "StdExponential"))
        check("transport from $νname: inverse, Jacobian, measure preservation", fam.params, zscore) do p, z₀
            z = transport_to(ν, Normal())(z₀)
            all(fam.variants(p)) do d
                f = transport_to(d, ν)
                y, ladj = COV.with_logabsdet_jacobian(f, z)
                # near a finite endpoint of the support `y` cannot resolve `z`
                J = log(abs(ForwardDiff.derivative(f, z)))
                (invertible(y, J) && invertible(z, -J)) || return true
                z′, ladj′ = COV.with_logabsdet_jacobian(inverse(f), y)
                insupportof(d, y) && approx(z′, z; rtol = 1e-5, atol = 1e-5) && approx(ladj, J; rtol = 1e-4, atol = 1e-4) &&
                    approx(ladj, -ladj′; rtol = 1e-4, atol = 1e-4) &&
                    approx(logdensityof(ν, z), logdensityof(d, y) + ladj; rtol = 1e-4, atol = 1e-4)
            end
        end
    end
    applies(fam, :as) && check("as maps ℝ bijectively into the support", fam.params, between(-8.0, 8.0)) do p, z
        all(fam.variants(p)) do d
            t = as(d)
            y, ℓ = TV.transform_and_logjac(t, z)
            invertible(y, ℓ) || return true
            insupportof(d, y) && approx(TV.inverse(t, y), z; atol = 1e-5) &&
                approx(ℓ, log(abs(ForwardDiff.derivative(s -> TV.transform(t, s), z))); atol = 1e-6)
        end
    end
end

function discrete_laws(fam::Family)
    applies(fam, :smf) || return
    check("smf is a CDF on arbitrary reals", fam.params, any_real, any_real) do p, x, y
        all(d -> cdf_laws(t -> smf(d, t), x, y) && tails_are_total(d, x), fam.variants(p))
    end
    check("smf increments are the pmf", fam.params, level, Data.Integers(-3, 3)) do p, u, δ
        k = Int(variate(fam, p, u)) + δ
        all(d -> approx(smf(d, k) - smf(d, k - 1), densityof(d, k)), fam.variants(p))
    end
    check("invsmf is the lower Galois adjoint of smf", fam.params, between(1e-9, 1 - 1e-9)) do p, q
        all(fam.variants(p)) do d
            k = invsmf(d, q)
            smf(d, k) ≥ q - 1e-12 && smf(d, k - 1) < q + 1e-12
        end
    end
end

label(fam::Family) = string(first(fam.names), keys(Supposition.example(fam.params)))

for fam in FAMILIES
    covers!(fam.names...)
    @testset "$(label(fam))" begin
        common_laws(fam)
        draw_laws(fam)
        float32_laws(fam)
        fam.kind === :continuous ? (continuous_laws(fam); tail_laws(fam)) : (discrete_laws(fam); discrete_tail_laws(fam))
    end
end

# Shapes far from 1. With small shapes, much of the probability can be closer to an end of the support than two numbers are to
# each other, so only the tails can be checked.
const WITH_SHAPES = [
    :StudentT, :HalfStudentT, :Beta, :BetaPrime, :Kumaraswamy, :SnedecorF, :Gamma, :InverseGamma, :ChiSq, :InvChiSq, :ScaledInvChiSq,
    :Chi, :Weibull, :Pareto, :Lomax, :LogLogistic, :Frechet, :NegativeBinomial, :BetaBinomial,
]
with_shapes(shape) = filter(fam -> !isempty(intersect(fam.names, WITH_SHAPES)), families(shape))
@testset "Extreme shapes: $(label(fam))" for fam in with_shapes(positive(0.02, 1e4))
    fam.kind === :continuous ? tail_laws(fam) : discrete_tail_laws(fam)
end
@testset "Large shapes: $(label(fam))" for fam in with_shapes(positive(1.0, 1e4))
    common_laws(fam)
    draw_laws(fam)
    fam.kind === :continuous ? continuous_laws(fam) : discrete_laws(fam)
end

# For ν < 1, `cdf(TDist(ν), x)` and `cdf(FDist(ν, ν), x)` lose up to 10% in the tails (they round u = ν / (ν + x²)
# through 1 - u), so compare with them only for ν ≥ 1. The other laws above still pin these down for ν < 1.
check("StudentT, HalfStudentT and SnedecorF smf match Distributions.jl for ν ≥ 1", positive(1.0, 30.0), positive(1.0, 30.0), level) do ν1, ν2, u
    t, f = Dists.TDist(ν1), Dists.FDist(ν1, ν2)
    x, y = Dists.quantile(t, u), Dists.quantile(f, u)
    approx(smf(StudentT(ν1), x), Dists.cdf(t, x)) && approx(smf(SnedecorF(ν1, ν2), y), Dists.cdf(f, y)) &&
        approx(smf(HalfStudentT(ν1, 1.0), abs(x)), 2 * Dists.cdf(t, abs(x)) - 1)
end
# In the far tail the probability underflows but its log must not: compare with the exact ν = 2 tail, 1 / (2x²) + O(x⁻⁴)
check("StudentT log-tails do not underflow", positive(0.3, 1e4), positive(1e5, 1e300)) do ν, x
    d = StudentT(ν)
    ℓ = MB.logcsmf(d, x * sqrt(ν))
    approx(MB.logcsmf(StudentT(2.0), x), -log(2) - 2 * log(x); rtol = 1e-9) && isfinite(ℓ) && ℓ == MB.logsmf(d, -x * sqrt(ν)) &&
        approx(MB.logcsmf(d, 2 * x * sqrt(ν)) - ℓ, -ν * log(2); rtol = 1e-7, atol = 1e-7)
end
# Reference values from the continued fraction of the incomplete beta function (DLMF 8.17.22) in 500-bit arithmetic
@testset "StudentT log-tails match high-precision values" begin
    @testset "ν = $ν, x = $x" for (ν, x, ℓ) in (
        (0.3, 1.0e300, -208.2839080170067),
        (3.0, 1.0e200, -1381.4533323573828),
        (200.0, 10000.0, -1315.8058839614055),
        (1000.0, 300.0, -2259.7973056016126),
        (10000.0, 50.0, -1120.4375708550824),
        (1.0e6, 39.0, -764.5046224299493),
        (1.0e10, 39.0, -765.0830986523333),
        (1.0e15, 10000.0, -5.000000762927903e7),
        (1.0e19, 39.0, -765.0831565643775),
    )
        @test MB.logcsmf(StudentT(ν), x) ≈ ℓ rtol = 1e-13
        @test MB.logsmf(StudentT(ν), -x) ≈ ℓ rtol = 1e-13
    end
end
# To first order in 1 / ν, the log-density exceeds that of Normal by (x⁴ - 2x² - 1) / (4ν), and the tail by φ(x) (x³ + x) / (4ν)
check("StudentT approaches Normal as ν grows", positive(1e8, 1e20), between(0.0, 60.0)) do ν, x
    d, z = StudentT(ν), Normal()
    atol = (1 + x^6) / ν^2 + 1e-12 * (1 + x^2 / 10)
    hazard = exp(logdensityof(z, x) - MB.logcsmf(z, x))
    tail = MB.logcsmf(z, x) + hazard * (x^3 + x) / (4ν)
    approx(MB.logcsmf(d, x), tail; rtol = 0.0, atol) && approx(MB.logsmf(d, -x), tail; rtol = 0.0, atol) &&
        approx(logdensityof(d, x), logdensityof(z, x) + (x^4 - 2x^2 - 1) / (4ν); rtol = 0.0, atol)
end

# Starting far in the left tail, the root finder used to stop at once: `smf` was 0 at these quantiles
@testset "InverseGaussian quantiles at extreme skew" begin
    @testset "μ = $μ, λ = $λ, p = $p" for (μ, λ, p) in (
        (87.54189781536347, 0.030784047094141155, 7.100348265834396e-12),
        (122.47850895599066, 0.10844849273090562, 0.001057109410402116),
        (13.788840329884387, 0.020679615296630784, 1.0162713679566589e-8),
        (20.41849179723989, 0.037361053408632584, 2.7748626843081994e-9),
    )
        d = InverseGaussian(μ, λ)
        @test smf(d, invsmf(d, p)) ≈ p rtol = 1e-9
        @test MB.csmf(d, MB.invcsmf(d, p)) ≈ p rtol = 1e-9
    end
end
