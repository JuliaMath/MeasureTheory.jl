using Supposition
using Supposition: Data
using ForwardDiff
using LinearAlgebra

include("supposition_compat.jl")

@testset "Supposition property tests" begin
    any_f64 = Data.Floats{Float64}(; infs = true, nans = true)
    any_int = Data.Integers(-10_000, 10_000)
    loc_f64 = Data.Floats{Float64}(; minimum = -100.0, maximum = 100.0, infs = false, nans = false)
    pos_f64 = Data.Floats{Float64}(; minimum = 1e-2, maximum = 100.0, infs = false, nans = false)
    nz_f64 = Data.Floats{Float64}(; minimum = 0.05, maximum = 50.0, infs = false, nans = false)
    sign_bool = Data.Booleans()
    unit_open = Data.Floats{Float64}(; minimum = 1e-6, maximum = 1.0 - 1e-6, infs = false, nans = false)
    unit_closed = Data.Floats{Float64}(; minimum = 0.0, maximum = 1.0, infs = false, nans = false)
    small_vec_f64 = Data.Vectors(
        Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false);
        min_size = 1,
        max_size = 5,
    )

    @testset "Out-of-support safety across arbitrary IEEE Float64, Int, and mismatched types" begin
        @check max_examples = 100 db = false function positive_support_safety(
            a = pos_f64,
            b = pos_f64,
            x = any_f64,
        )
            measures = (
                Gamma(),
                Gamma(a),
                Gamma(a, b),
                Gamma(k = a, λ = b),
                Gamma(μ = a, ϕ = b),
                BetaPrime(a, b),
                InverseGamma(a),
                InverseGamma(a, b),
                SnedecorF(a, b),
                ScaledInvChiSq(a, b),
                ScaleFree(),
                HalfNormal(a),
                HalfCauchy(a),
                HalfStudentT(a, b),
                pushfwd(tvtransform(TV.asℝ₊), Normal()),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                MeasureBase.mspace_elsize(μ) == () &&
                    (insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x))))
            end &&
                logdensityof(Gamma(a, 1e-2), floatmax(Float64)) == -Inf &&
                logdensityof(InverseGamma(a, 1e-2), floatmax(Float64)) == -Inf &&
                isfinite(logdensityof(SnedecorF(4.0, 1.0), floatmax(Float64)))
        end

        @check max_examples = 100 db = false function real_and_bounded_support_safety(
            a = loc_f64,
            s = pos_f64,
            α = pos_f64,
            β = pos_f64,
            x = any_f64,
        )
            measures = (
                Normal(),
                Normal(a, s),
                Normal(μ = a, λ = s),
                Normal(σ² = s),
                Normal(τ = s),
                Normal(μ = a, logσ = clamp(a, -20.0, 20.0)),
                Cauchy(a, s),
                Cauchy(μ = a, λ = s),
                Laplace(a, s),
                Laplace(μ = a, λ = s),
                Gumbel(),
                Gumbel(μ = a),
                Gumbel(β = s),
                Gumbel(a, s),
                StudentT(s, a, β),
                StudentT(ν = s, μ = a, λ = β),
                Exponential(),
                Exponential(s),
                Exponential(λ = s),
                Exponential(logβ = clamp(a, -20.0, 20.0)),
                Exponential(logλ = clamp(a, -20.0, 20.0)),
                Beta(α, β),
                Uniform(),
                Uniform(a, a + s),
                pushfwd(tvtransform(TV.as𝕀), Normal()),
                pullbck(tvtransform(TV.asℝ), Normal()),
                IfElse.ifelse(Bernoulli(0.5), Gamma(α), Normal(a, s)),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                MeasureBase.mspace_elsize(μ) == () &&
                    (insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x))))
            end &&
                logdensityof(Gumbel(a, 1e-2), floatmax(Float64)) == -Inf &&
                logdensityof(Gumbel(a, 1e-2), -floatmax(Float64)) == -Inf &&
                isfinite(logdensityof(Normal(μ = a, logσ = 500.0), 1e160)) &&
                logdensityof(Exponential(logλ = 1000.0), 0.0) == 1000.0 &&
                logdensityof(Exponential(logβ = -1000.0), 0.0) == 1000.0
        end

        @check max_examples = 100 db = false function discrete_float_input_safety(
            n = Data.Integers(1, 30),
            p = unit_closed,
            r = pos_f64,
            α = pos_f64,
            β = pos_f64,
            x = any_f64,
        )
            p_open = clamp(p, 1e-6, 1.0 - 1e-6)
            lp = StatsFuns.logit(p_open)
            zp = StatsFuns.norminvcdf(p_open)
            measures = (
                Bernoulli(),
                Bernoulli(p),
                Bernoulli(logitp = lp),
                Poisson(),
                Poisson(r),
                Poisson(logλ = log(r)),
                Binomial(),
                Binomial(n, p),
                Binomial(n = n, logitp = lp),
                Binomial(n = n, probitp = zp),
                NegativeBinomial(r, p_open),
                NegativeBinomial(r = r, logitp = lp),
                NegativeBinomial(r = r, λ = r),
                NegativeBinomial(r = r, logλ = log(r)),
                BetaBinomial(n, α, β),
                Categorical([0.2, 0.5, 0.3]),
                Categorical(logp = [-1.0, 0.5, -0.2]),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x)))
            end &&
                logdensityof(Poisson(logλ = -Inf), 0) == 0.0 &&
                logdensityof(Poisson(logλ = -Inf), 1) == -Inf
        end

        @check max_examples = 100 db = false function discrete_int_input_safety(
            n = Data.Integers(0, 30),
            p = unit_closed,
            r = pos_f64,
            α = pos_f64,
            β = pos_f64,
            k = any_int,
        )
            p_open = clamp(p, 1e-6, 1.0 - 1e-6)
            measures = (
                Bernoulli(p),
                Poisson(r),
                Binomial(n, p),
                NegativeBinomial(r, p_open),
                BetaBinomial(max(n, 1), α, β),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, k)
                insupportof(μ, k) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, k)))
            end
        end

        @check max_examples = 100 db = false function dirichlet_lkj_and_wrong_type_insupport(
            α1 = pos_f64,
            α2 = pos_f64,
            α3 = pos_f64,
            x1 = any_f64,
            x2 = any_f64,
            x3 = any_f64,
            η = pos_f64,
        )
            d_dir = Dirichlet([α1, α2, α3])
            v = [x1, x2, x3]
            ℓ_dir = logdensityof(d_dir, v)
            dir_ok = insupportof(d_dir, v) ? !isnan(ℓ_dir) : (ℓ_dir == -Inf)
            dir_boundary_ok =
                logdensityof(Dirichlet([1.0 + α1, 1.0 + α2, 1.0 + α3]), [1.0, 0.0, 0.0]) == -Inf &&
                logdensityof(Dirichlet([0.5, 2.0, 2.0]), [0.0, 0.5, 0.5]) == Inf &&
                logdensityof(Dirichlet([0.5, 2.0, 2.0]), [0.0, 0.0, 1.0]) == -Inf &&
                isapprox(
                    logdensityof(Dirichlet([1.0, 1.0, 1.0]), [1.0, 0.0, 0.0]),
                    log(2.0);
                    rtol = 1e-12,
                    atol = 1e-12,
                )

            d_lkj = LKJCholesky(3, η)
            d_lkj_log = LKJCholesky(k = 3, logη = log(η))
            D_mat = Diagonal([x1, x2, x3])
            ℓ_lkj = logdensityof(d_lkj, D_mat)
            ℓ_lkj_log = logdensityof(d_lkj_log, D_mat)
            lkj_ok =
                (insupportof(d_lkj, D_mat) ? (isfinite(ℓ_lkj) && isapprox(ℓ_lkj, ℓ_lkj_log; rtol = 1e-10, atol = 1e-10)) : (ℓ_lkj == -Inf && ℓ_lkj_log == -Inf))

            # Universal wrong-type insupportof safety (must return false, never throw)
            all_families = (
                Normal(α1, α2),
                Cauchy(α1, α2),
                Laplace(α1, α2),
                Gumbel(α1, α2),
                StudentT(η, α1, α2),
                Exponential(α1),
                Gamma(α1, α2),
                InverseGamma(α1, α2),
                Beta(α1, α2),
                BetaPrime(α1, α2),
                Uniform(α1, α1 + α2),
                SnedecorF(α1, α2),
                ScaledInvChiSq(α1, α2),
                ScaleFree(),
                Bernoulli(0.3),
                Binomial(5, 0.3),
                BetaBinomial(5, α1, α2),
                Poisson(α1),
                NegativeBinomial(α1, 0.3),
                d_dir,
                Multinomial(5, [0.2, 0.3, 0.5]),
                MvNormal(μ = [α1, α2]),
                d_lkj,
                NormalInvChiSq(0.0, 1.0, 1.0, 2.0),
                Sorted(Normal(), 3),
                pushfwd(tvtransform(TV.as𝕀), Normal()),
                pullbck(tvtransform(TV.asℝ), Normal()),
            )
            wrong_type_ok = all(all_families) do m
                !insupportof(m, nothing) &&
                    !insupportof(m, "invalid") &&
                    !insupportof(m, (1, 2, 3, 4))
            end

            dir_ok && dir_boundary_ok && lkj_ok && wrong_type_ok
        end
    end

    @testset "@parameterized constructors, @kwalias aliases, and all parameterizations" begin
        @check max_examples = 100 db = false function positional_and_kwalias_constructors(
            μ = loc_f64,
            σ = pos_f64,
            α = pos_f64,
            β = pos_f64,
            p = unit_closed,
        )
            Normal(μ, σ) == Normal(; μ, σ) &&
                Normal(mean = μ, std = σ) == Normal(μ = μ, σ = σ) &&
                Normal(mu = μ, sigma = σ) == Normal(μ = μ, σ = σ) &&
                Normal(mean = μ, var = σ^2) == Normal(μ = μ, σ² = σ^2) &&
                Normal(μ = μ, ϕ = σ^2) == Normal(μ = μ, σ² = σ^2) &&
                Beta(a = α, b = β) == Beta(α = α, β = β) &&
                Beta(alpha = α, beta = β) == Beta(α = α, β = β) &&
                BetaPrime(a = α, b = β) == BetaPrime(α = α, β = β) &&
                BetaPrime(alpha = α, betaPrime = β) == BetaPrime(α = α, β = β) &&
                StudentT(df = α, location = μ, scale = σ) == StudentT(ν = α, μ = μ, σ = σ) &&
                StudentT(nu = α, mu = μ, sigma = σ) == StudentT(ν = α, μ = μ, σ = σ) &&
                Laplace(μ, σ) == Laplace(; μ, σ) &&
                Uniform(μ, μ + σ) == Uniform(a = μ, b = μ + σ) &&
                Gumbel(μ, σ) == Gumbel(μ = μ, β = σ) &&
                Gamma(σ, abs(μ) + 0.1) == Gamma(k = σ, σ = abs(μ) + 0.1) &&
                Poisson(σ) == Poisson(λ = σ) &&
                Bernoulli(p) == Bernoulli(p = p) &&
                mkernel(s -> HalfNormal(σ = abs(s)))(-σ) == HalfNormal(σ)
        end

        @check max_examples = 100 db = false function normal_parameterizations_and_ad(
            μ1 = loc_f64,
            σ1 = pos_f64,
            neg = sign_bool,
            μ2 = loc_f64,
            σ2 = pos_f64,
            x = loc_f64,
        )
            s_signed = neg ? -σ1 : σ1
            d_std = Normal(μ1, σ1)
            ref = Dists.logpdf(Dists.Normal(μ1, σ1), x)
            all_match =
                isapprox(logdensityof(d_std, x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ1, s_signed), x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ = μ1, λ = inv(s_signed)), x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ = μ1, σ² = σ1^2), x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ = μ1, τ = inv(σ1^2)), x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ = μ1, logσ = log(σ1)), x), ref; rtol = 1e-10, atol = 1e-10)

            d2 = Normal(μ2, σ2)
            rel_ok = isapprox(
                logdensity_rel(d_std, d2, x),
                logdensityof(d_std, x) - logdensityof(d2, x);
                rtol = 1e-10,
                atol = 1e-10,
            )
            d_same = Normal(μ2, σ1)
            ad_same = ForwardDiff.derivative(s -> logdensity_rel(Normal(μ1, s), d_same, x), σ1)
            ad_exact = ForwardDiff.derivative(
                s -> logdensityof(Normal(μ1, s), x) - logdensityof(d_same, x),
                σ1,
            )
            all_match && rel_ok && isapprox(ad_same, ad_exact; rtol = 1e-10, atol = 1e-10)
        end

        @check max_examples = 100 db = false function location_scale_families_signed_scales(
            μ = loc_f64,
            s = nz_f64,
            neg = sign_bool,
            ν = pos_f64,
            x = loc_f64,
        )
            σ = neg ? -s : s
            λ = inv(σ)

            # Cauchy all 6 parameterizations
            ref_c = Dists.logpdf(Dists.Cauchy(μ, s), x)
            ref_c0 = Dists.logpdf(Dists.Cauchy(0.0, s), x)
            ref_cm = Dists.logpdf(Dists.Cauchy(μ, 1.0), x)
            c_ok =
                isapprox(logdensityof(Cauchy(μ, σ), x), ref_c; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Cauchy(μ = μ, λ = λ), x), ref_c; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Cauchy(σ = σ), x), ref_c0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Cauchy(λ = λ), x), ref_c0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Cauchy(μ = μ), x), ref_cm; rtol = 1e-10, atol = 1e-10)

            # Laplace all 6 parameterizations
            ref_l = Dists.logpdf(Dists.Laplace(μ, s), x)
            ref_l0 = Dists.logpdf(Dists.Laplace(0.0, s), x)
            ref_lm = Dists.logpdf(Dists.Laplace(μ, 1.0), x)
            l_ok =
                isapprox(logdensityof(Laplace(μ, σ), x), ref_l; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Laplace(μ = μ, λ = λ), x), ref_l; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Laplace(σ = σ), x), ref_l0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Laplace(λ = λ), x), ref_l0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Laplace(μ = μ), x), ref_lm; rtol = 1e-10, atol = 1e-10)

            # StudentT all 6 parameterizations
            ref_t = Dists.logpdf(Dists.TDist(ν), (x - μ) / s) - log(s)
            ref_t0 = Dists.logpdf(Dists.TDist(ν), x / s) - log(s)
            ref_tm = Dists.logpdf(Dists.TDist(ν), x - μ)
            t_ok =
                isapprox(logdensityof(StudentT(ν, μ, σ), x), ref_t; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(StudentT(ν = ν, μ = μ, λ = λ), x), ref_t; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(StudentT(ν = ν, σ = σ), x), ref_t0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(StudentT(ν = ν, λ = λ), x), ref_t0; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(StudentT(ν = ν, μ = μ), x), ref_tm; rtol = 1e-10, atol = 1e-10)

            # Gumbel all 4 parameterizations
            g_ok =
                isapprox(logdensityof(Gumbel(μ = μ), x), Dists.logpdf(Dists.Gumbel(μ, 1.0), x); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Gumbel(β = s), x), Dists.logpdf(Dists.Gumbel(0.0, s), x); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Gumbel(μ, s), x), Dists.logpdf(Dists.Gumbel(μ, s), x); rtol = 1e-10, atol = 1e-10)

            # Half measures normalization (log(2) + full density on x > 0, -Inf on x < 0)
            xp = abs(x) + 1e-3
            h_ok =
                massof(HalfNormal(s)) == 1 &&
                massof(HalfCauchy(s)) == 1 &&
                massof(HalfStudentT(ν, s)) == 1 &&
                isapprox(logdensityof(HalfNormal(s), xp), log(2.0) + logdensityof(Normal(σ = s), xp); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(HalfCauchy(s), xp), log(2.0) + logdensityof(Cauchy(σ = s), xp); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(HalfStudentT(ν, s), xp), log(2.0) + logdensityof(StudentT(ν = ν, σ = s), xp); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Half(Laplace(σ = s)), xp), log(2.0) + logdensityof(Laplace(σ = s), xp); rtol = 1e-10, atol = 1e-10) &&
                logdensityof(HalfNormal(s), -xp) == -Inf &&
                logdensityof(HalfCauchy(s), -xp) == -Inf &&
                logdensityof(HalfStudentT(ν, s), -xp) == -Inf

            c_ok && l_ok && t_ok && g_ok && h_ok
        end

        @check max_examples = 100 db = false function gamma_invgamma_scaledinvchisq_scalefree(
            k = pos_f64,
            σ = pos_f64,
            x = pos_f64,
        )
            ref_g = Dists.logpdf(Dists.Gamma(k, σ), x)
            g_ok =
                isapprox(logdensityof(Gamma(k, σ), x), ref_g; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Gamma(k = k, λ = inv(σ)), x), ref_g; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Gamma(μ = k * σ, ϕ = inv(k)), x), ref_g; rtol = 1e-10, atol = 1e-10)

            ig_ok =
                isapprox(
                    logdensityof(InverseGamma(k), x),
                    Dists.logpdf(Dists.InverseGamma(k, 1.0), x);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
                isapprox(
                    logdensityof(InverseGamma(k, σ), x),
                    Dists.logpdf(Dists.InverseGamma(k, σ), x);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
                isapprox(
                    logdensityof(ScaledInvChiSq(k, σ), x),
                    Dists.logpdf(Dists.InverseGamma(k / 2, k * σ / 2), x);
                    rtol = 1e-10,
                    atol = 1e-10,
                )

            sf_ok =
                massof(ScaleFree()) == Inf &&
                isapprox(logdensityof(ScaleFree(), x), -log(x); rtol = 1e-12, atol = 1e-12)

            g_ok && ig_ok && sf_ok
        end

        @check max_examples = 100 db = false function normal_inv_chisq_conjugacy(
            μ0 = loc_f64,
            s2 = pos_f64,
            κ = pos_f64,
            ν = pos_f64,
            μ = loc_f64,
            σ = pos_f64,
        )
            d = NormalInvChiSq(μ0, s2, κ, ν)
            expected_ℓ =
                logdensityof(ScaledInvChiSq(ν, s2), σ^2) +
                log(2 * σ) +
                logdensityof(Normal(μ0, σ / sqrt(κ)), μ)
            expected_t = StudentT(ν, μ0, sqrt(s2 * (1 + inv(κ))))
            isapprox(logdensityof(d, (; μ, σ)), expected_ℓ; rtol = 1e-10, atol = 1e-10) &&
                MeasureBase.mbind(Normal, d) == expected_t &&
                (d ▷ Normal) == expected_t &&
                pushfwd(Normal, d) == expected_t
        end

        @check max_examples = 100 db = false function discrete_logexpfunctions_and_ad(
            n = Data.Integers(1, 30),
            r_int = Data.Integers(1, 20),
            λ = pos_f64,
            p = unit_open,
            logit_extreme = Data.Floats{Float64}(;
                minimum = -1000.0,
                maximum = 1000.0,
                infs = true,
                nans = false,
            ),
            y_frac = unit_closed,
        )
            k = round(Int, y_frac * n)
            nb_ok =
                all(d -> MeasureBase.mspace_elsize(d) == (), (Poisson(), Binomial(n, p), Bernoulli(p), NegativeBinomial(r_int, p), BetaBinomial(n, 2.0, 3.0))) &&
                isapprox(logdensityof(Poisson(), k), logdensityof(Poisson(1.0), k); rtol = 1e-12, atol = 1e-12) &&
                isfinite(logdensityof(NegativeBinomial(r = r_int, λ = λ), k)) &&
                !isnan(logdensityof(NegativeBinomial(r = r_int, logλ = logit_extreme), k)) &&
                !isnan(logdensityof(NegativeBinomial(r = r_int, logλ = log(λ)), floatmax(Float64))) &&
                !isnan(logdensityof(NegativeBinomial(r = r_int, logitp = logit_extreme), k)) &&
                isfinite(
                    ForwardDiff.derivative(
                        r -> logdensityof(NegativeBinomial(; r, λ), k),
                        float(r_int),
                    ),
                )
            logitp = StatsFuns.logit(p)
            probitp = StatsFuns.norminvcdf(p)
            ℓ_bin = logdensityof(Binomial(n, p), k)
            bin_ok =
                isapprox(ℓ_bin, logdensityof(Binomial(n = n, logitp = logitp), k); rtol = 1e-10, atol = 1e-10) &&
                isapprox(ℓ_bin, logdensityof(Binomial(n = n, probitp = probitp), k); rtol = 1e-10, atol = 1e-10) &&
                isfinite(ForwardDiff.derivative(z -> logdensityof(Binomial(n = n, probitp = z), k), probitp)) &&
                !isnan(logdensityof(Binomial(n = n, logitp = logit_extreme), k)) &&
                !isnan(logdensityof(Binomial(n = n, probitp = logit_extreme), k)) &&
                isapprox(logdensityof(Binomial(n, 0.0), 0), 0.0; atol = 1e-13) &&
                isapprox(logdensityof(Binomial(n, 1.0), n), 0.0; atol = 1e-13) &&
                logdensityof(Binomial(n, 0.0), n) == -Inf &&
                logdensityof(Binomial(n, 1.0), 0) == -Inf

            bern_ok =
                !isnan(logdensityof(Bernoulli(logitp = logit_extreme), true)) &&
                !isnan(logdensityof(Bernoulli(logitp = logit_extreme), false)) &&
                (!isfinite(logit_extreme) || isfinite(
                    ForwardDiff.derivative(
                        z -> logdensityof(Bernoulli(logitp = z), false),
                        logit_extreme,
                    ),
                ))

            nb_ok && bin_ok && bern_ok
        end

        @check max_examples = 100 db = false function beta_boundary_and_interior(
            α = pos_f64,
            β = pos_f64,
            x = unit_open,
        )
            isapprox(logdensityof(Beta(α, β), x), Dists.logpdf(Dists.Beta(α, β), x); rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Beta(1.0, β), 0.0), log(β); rtol = 1e-12, atol = 1e-12) &&
                isapprox(logdensityof(Beta(α, 1.0), 1.0), log(α); rtol = 1e-12, atol = 1e-12)
        end

        @check max_examples = 100 db = false function proxy_and_distproxy_contracts(
            μ = loc_f64,
            σ = pos_f64,
            neg = sign_bool,
            α = pos_f64,
            β = pos_f64,
            p = unit_open,
            x_real = loc_f64,
            x_pos = pos_f64,
            x_unit = unit_open,
            n = Data.Integers(1, 20),
            r_int = Data.Integers(1, 15),
            y_frac = unit_closed,
        )
            s_signed = neg ? -σ : σ
            k = round(Int, y_frac * n)
            logitp = StatsFuns.logit(p)
            probitp = StatsFuns.norminvcdf(p)

            proxy_measures = (
                Normal(μ, s_signed),
                Normal(μ = μ, λ = inv(s_signed)),
                Normal(μ = μ, σ² = σ^2),
                Normal(μ = μ, τ = inv(σ^2)),
                Cauchy(μ, s_signed),
                Laplace(μ, s_signed),
                Uniform(μ, μ + σ),
                Gumbel(μ = μ),
                Gumbel(β = σ),
                Gumbel(μ, σ),
                StudentT(α + 1.0, μ, s_signed),
                Gamma(),
                Gamma(α, σ),
                Gamma(k = α, λ = inv(σ)),
                InverseGamma(α, σ),
                IfElse.ifelse(Bernoulli(p), Normal(), Normal(μ, σ)),
            )
            proxy_ok =
                all(m -> MeasureBase.proxy(m) isa AbstractMeasure, proxy_measures) &&
                !applicable(MeasureBase.proxy, Normal()) &&
                !applicable(MeasureBase.proxy, Beta(α, β))

            real_pairs = (
                Normal(),
                Normal(μ, s_signed),
                Normal(μ = μ, λ = inv(s_signed)),
                Normal(σ² = σ^2),
                Normal(μ = μ, σ² = σ^2),
                Normal(τ = inv(σ^2)),
                Normal(μ = μ, τ = inv(σ^2)),
                Normal(μ = μ, logσ = log(σ)),
                Cauchy(),
                Cauchy(μ, s_signed),
                Laplace(),
                Laplace(μ, s_signed),
                Gumbel(),
                Gumbel(μ = μ),
                Gumbel(β = σ),
                Gumbel(μ, σ),
                StudentT(α + 1.0),
                StudentT(α + 1.0, μ, s_signed),
            )
            pos_pairs = (
                Exponential(),
                Exponential(β = σ),
                Exponential(logβ = log(σ)),
                Exponential(λ = inv(σ)),
                Exponential(logλ = -log(σ)),
                Gamma(),
                Gamma(α),
                Gamma(α, σ),
                Gamma(k = α, λ = inv(σ)),
                Gamma(μ = α * σ, ϕ = inv(α)),
                InverseGamma(α),
                InverseGamma(α, σ),
                BetaPrime(α, β),
                SnedecorF(α + 1.0, β + 1.0),
                ScaledInvChiSq(α + 1.0, σ),
            )
            unit_pairs = (
                Uniform(),
                Beta(α, β),
            )
            count_pairs = (
                Binomial(n, p),
                Binomial(n = n, logitp = logitp),
                Binomial(n = n, probitp = probitp),
                BetaBinomial(n, α, β),
                Poisson(),
                Poisson(σ),
                Poisson(logλ = log(σ)),
                NegativeBinomial(r_int, p),
                NegativeBinomial(r = r_int, logitp = logitp),
                NegativeBinomial(r = r_int, λ = σ),
                NegativeBinomial(r = r_int, logλ = log(σ)),
            )
            bern_pairs = (
                Bernoulli(),
                Bernoulli(p),
                Bernoulli(logitp = logitp),
            )

            check_pt(ms, pt) = all(ms) do m
                dp = distproxy(m)
                dp isa Dists.Distribution &&
                    isapprox(logdensityof(m, pt), Dists.logpdf(dp, pt); rtol = 1e-9, atol = 1e-9)
            end

            unif_ab = Uniform(μ, μ + σ)
            x_ab = μ + x_unit * σ
            dir_m = Dirichlet([α, β, σ])
            s_dir = x_pos + α + β
            x_dir = [x_pos / s_dir, α / s_dir, β / s_dir]
            mult_m = Multinomial(n, [p / 2, p / 2, 1.0 - p])
            x_mult = [k, 0, n - k]

            proxy_ok &&
                check_pt(real_pairs, x_real) &&
                check_pt(pos_pairs, x_pos) &&
                check_pt(unit_pairs, x_unit) &&
                check_pt((unif_ab,), x_ab) &&
                check_pt(count_pairs, k) &&
                check_pt((Binomial(),), Int(k > 0)) &&
                check_pt(bern_pairs, k > 0) &&
                check_pt((dir_m,), x_dir) &&
                check_pt((mult_m,), x_mult)
        end
    end

    @testset "Moments (mean, var, std, cov) across univariate and multivariate parameterizations" begin
        @check max_examples = 100 db = false function univariate_moments_consistency(
            μ = loc_f64,
            s = nz_f64,
            neg = sign_bool,
            k = pos_f64,
            p = unit_open,
        )
            σ = neg ? -s : s
            λ = inv(σ)

            # Normal all 10 parameterizations (including negative σ and negative λ!)
            normal_ms = (
                Normal(μ, σ),
                Normal(μ = μ, λ = λ),
                Normal(μ = μ, σ² = s^2),
                Normal(μ = μ, τ = inv(s^2)),
                Normal(μ = μ, logσ = log(s)),
            )
            norm_ok = all(normal_ms) do d
                isapprox(mean(d), μ; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(std(d), s; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(var(d), s^2; rtol = 1e-10, atol = 1e-10)
            end &&
                isapprox(std(Normal(σ = σ)), s; rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(Normal(λ = λ)), s; rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(Normal(σ² = s^2)), s; rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(Normal(τ = inv(s^2))), s; rtol = 1e-10, atol = 1e-10)

            # Exponential all 5 parameterizations (note std(Exponential(β=s)) == s)
            exp_ms = (
                Exponential(β = s),
                Exponential(logβ = log(s)),
                Exponential(λ = inv(s)),
                Exponential(logλ = -log(s)),
            )
            exp_ok = all(exp_ms) do d
                isapprox(mean(d), s; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(std(d), s; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(var(d), s^2; rtol = 1e-10, atol = 1e-10)
            end && mean(Exponential()) == 1.0 && var(Exponential()) == 1.0 && std(Exponential()) == 1.0

            # Gamma all 5 parameterizations
            gamma_ms = (
                Gamma(k, s),
                Gamma(k = k, λ = inv(s)),
                Gamma(μ = k * s, ϕ = inv(k)),
            )
            gamma_ok = all(gamma_ms) do d
                isapprox(mean(d), k * s; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(var(d), k * s^2; rtol = 1e-10, atol = 1e-10) &&
                    isapprox(std(d), sqrt(k) * s; rtol = 1e-10, atol = 1e-10)
            end && mean(Gamma()) == 1.0 && isapprox(mean(Gamma(k)), k; rtol = 1e-10)

            # Uniform and Bernoulli
            u_ab = Uniform(μ, μ + s)
            ub_ok =
                isapprox(mean(u_ab), μ + s / 2; rtol = 1e-10, atol = 1e-10) &&
                isapprox(var(u_ab), s^2 / 12; rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(u_ab), s / sqrt(12); rtol = 1e-10, atol = 1e-10) &&
                isapprox(mean(Bernoulli(logitp = StatsFuns.logit(p))), p; rtol = 1e-10, atol = 1e-10) &&
                isapprox(var(Bernoulli(logitp = StatsFuns.logit(p))), p * (1 - p); rtol = 1e-10, atol = 1e-10)

            norm_ok && exp_ok && gamma_ok && ub_ok
        end

        @check max_examples = 100 db = false function mvnormal_all_parameterizations(
            m1 = loc_f64,
            m2 = loc_f64,
            a11 = nz_f64,
            a21 = loc_f64,
            a22 = nz_f64,
            x1 = loc_f64,
            x2 = loc_f64,
        )
            μ = [m1, m2]
            x = [x1, x2]
            L = [a11 0.0; a21 a22]
            Σ = Symmetric(L * L')
            Λ = Symmetric(inv(Matrix(Σ)))
            C_Σ_U = cholesky(Σ)
            C_Σ_L = Cholesky(Matrix(C_Σ_U.L), 'L', 0)
            C_Λ_U = cholesky(Λ)
            C_Λ_L = Cholesky(Matrix(C_Λ_U.L), 'L', 0)

            ref_0 = Dists.logpdf(Dists.MvNormal(zeros(2), Matrix(Σ)), x)
            ref_μ = Dists.logpdf(Dists.MvNormal(μ, Matrix(Σ)), x)

            zero_mean_ms = (
                MvNormal(σ = L),
                MvNormal(σ = LowerTriangular(L)),
                MvNormal(λ = inv(L)),
                MvNormal(Σ = C_Σ_U),
                MvNormal(Σ = C_Σ_L),
                MvNormal(Λ = C_Λ_U),
                MvNormal(Λ = C_Λ_L),
            )
            shifted_ms = (
                MvNormal(μ = μ, σ = L),
                MvNormal(μ = μ, λ = inv(L)),
                MvNormal(μ = μ, Σ = C_Σ_U),
                MvNormal(μ = μ, Σ = C_Σ_L),
                MvNormal(μ = μ, Λ = C_Λ_U),
                MvNormal(μ = μ, Λ = C_Λ_L),
            )

            all(zero_mean_ms) do d
                isapprox(logdensityof(d, x), ref_0; rtol = 1e-8, atol = 1e-8) &&
                    isapprox(cov(d), Matrix(Σ); rtol = 1e-8, atol = 1e-8) &&
                    isapprox(var(d), diag(Matrix(Σ)); rtol = 1e-8, atol = 1e-8) &&
                    insupportof(d, rand(d))
            end &&
                all(shifted_ms) do d
                    isapprox(logdensityof(d, x), ref_μ; rtol = 1e-8, atol = 1e-8) &&
                        isapprox(mean(d), μ; rtol = 1e-8, atol = 1e-8) &&
                        isapprox(cov(d), Matrix(Σ); rtol = 1e-8, atol = 1e-8) &&
                        insupportof(d, rand(d))
                end &&
                isapprox(
                    logdensityof(MvNormal(μ = μ), x),
                    Dists.logpdf(Dists.MvNormal(μ, Matrix{Float64}(I, 2, 2)), x);
                    rtol = 1e-10,
                    atol = 1e-10,
                )
        end
    end

    @testset "Stieltjes measure functions (smf / invsmf / @smfAD) invariants" begin
        @check max_examples = 100 db = false function bernoulli_binomial_poisson_smf_galois(
            p = unit_closed,
            u = unit_closed,
            a = loc_f64,
            Δp = Data.Floats{Float64}(; minimum = -1.0, maximum = 1.0, infs = false, nans = false),
            n = Data.Integers(1, 15),
            λ = pos_f64,
        )
            # Bernoulli 2-arg and 3-arg Galois properties
            b = Bernoulli(p)
            q = invsmf(b, u)
            galois_bern = (q == 0 || q == 1) && smf(b, q) ≥ u - eps(Float64)

            target = smf(b, a) + Δp
            q3 = invsmf(b, a, Δp)
            valid_3arg = if iszero(Δp)
                smf(b, q3) ≥ smf(b, a) - eps(Float64)
            elseif target ≤ 0.0
                q3 == 0
            elseif target > 1.0
                q3 == 1
            else
                (q3 == 0 || q3 == 1) && smf(b, q3) ≥ target - eps(Float64)
            end

            # Binomial Galois lower adjoint: smf(d, k - 1) < u ≤ smf(d, k) for u ∈ (0, 1]
            d_bin = Binomial(n, p)
            kb = invsmf(d_bin, u)
            galois_bin =
                0 ≤ kb ≤ n &&
                smf(d_bin, kb) ≥ u - 16 * eps(Float64) &&
                (u == 0.0 || kb == 0 || smf(d_bin, kb - 1) < u + 16 * eps(Float64))

            # Poisson Galois lower adjoint for u ∈ (0, 1 - 1e-6)
            u_pois = clamp(u, 0.0, 1.0 - 1e-6)
            d_pois = Poisson(λ)
            kp = invsmf(d_pois, u_pois)
            galois_pois =
                kp ≥ 0 &&
                smf(d_pois, kp) ≥ u_pois - 16 * eps(Float64) &&
                (u_pois == 0.0 || kp == 0 || smf(d_pois, kp - 1) < u_pois + 16 * eps(Float64))

            # Categorical Galois lower adjoint
            d_cat = Categorical([p / 2, 1.0 - p, p / 2])
            kc = invsmf(d_cat, u)
            galois_cat =
                1 ≤ kc ≤ 3 &&
                smf(d_cat, kc) ≥ u - 16 * eps(Float64) &&
                (u == 0.0 || kc == 1 || smf(d_cat, kc - 1) < u + 16 * eps(Float64))

            galois_bern && valid_3arg && galois_bin && galois_pois && galois_cat
        end

        @check max_examples = 100 db = false function continuous_smf_monotonicity_roundtrip_and_ad(
            w = pos_f64,
            μ = loc_f64,
            s = nz_f64,
            neg = sign_bool,
            α = Data.Floats{Float64}(; minimum = 0.25, maximum = 20.0, infs = false, nans = false),
            β = Data.Floats{Float64}(; minimum = 0.25, maximum = 20.0, infs = false, nans = false),
            u_frac = Data.Floats{Float64}(; minimum = 1e-4, maximum = 1.0 - 1e-4, infs = false, nans = false),
            x1 = loc_f64,
            dx = pos_f64,
        )
            σ = neg ? -s : s
            d_neg = AffinePushfwd((μ = μ, σ = -s), w * Normal())
            d_pos = AffinePushfwd((μ = μ, σ = s), w * Normal())
            u = u_frac * w
            weighted_ok =
                isapprox(smf(d_neg, invsmf(d_neg, u)), u; rtol = 1e-8, atol = 1e-8) &&
                isapprox(smf(d_pos, invsmf(d_pos, u)), u; rtol = 1e-8, atol = 1e-8) &&
                isapprox(smf(d_neg, μ), w / 2; rtol = 1e-10, atol = 1e-10)

            cont_ms = (
                Normal(μ, σ),
                Normal(μ = μ, λ = inv(σ)),
                Normal(μ = μ, σ² = s^2),
                Normal(μ = μ, τ = inv(s^2)),
                Normal(μ = μ, logσ = log(s)),
                Cauchy(μ, σ),
                Laplace(μ, σ),
                Gumbel(μ, s),
                StudentT(α + 1.0, μ, σ),
                Uniform(μ, μ + s),
                Beta(α, β),
                BetaPrime(α, β),
                Exponential(),
                Exponential(β = s),
                Exponential(logβ = log(s)),
                Exponential(λ = inv(s)),
                Exponential(logλ = -log(s)),
                Gamma(),
                Gamma(α),
                Gamma(α, s),
                Gamma(k = α, λ = inv(s)),
                Gamma(μ = α * s, ϕ = inv(α)),
            )
            x2 = x1 + dx
            cont_ok = all(cont_ms) do d
                q = invsmf(d, u_frac)
                insupportof(d, q) &&
                    isapprox(smf(d, q), u_frac; rtol = 1e-6, atol = 1e-6) &&
                    smf(d, x1) ≤ smf(d, x2) + 1e-14
            end

            # @smfAD on Normal across affine and non-affine parameterizations
            ad_smf_ok = all((Normal(μ, σ), Normal(μ = μ, σ² = s^2), Normal(μ = μ, τ = inv(s^2)), Normal(μ = μ, logσ = log(s)))) do d_norm
                isapprox(
                    ForwardDiff.derivative(t -> smf(d_norm, t), x1),
                    densityof(d_norm, x1);
                    rtol = 1e-9,
                    atol = 1e-9,
                )
            end

            weighted_ok && cont_ok && ad_smf_ok
        end
    end

    @testset "Transforms: as(μ), asparams(M), transports, and Pushforward/Pullback Jacobians" begin
        @check max_examples = 100 db = false function as_measure_bijections_and_pullback_pushforward(
            μ = loc_f64,
            s = nz_f64,
            α = pos_f64,
            β = pos_f64,
            z = Data.Floats{Float64}(; minimum = -4.0, maximum = 4.0, infs = false, nans = false),
            z2 = Data.Floats{Float64}(; minimum = -4.0, maximum = 4.0, infs = false, nans = false),
        )
            scalar_ms = (
                Normal(μ, s),
                Cauchy(μ, s),
                Laplace(μ, s),
                Gumbel(μ, s),
                StudentT(α + 1.0, μ, s),
                Exponential(s),
                Gamma(α, s),
                InverseGamma(α, s),
                ScaledInvChiSq(α, s),
                SnedecorF(α, β),
                ScaleFree(),
                Beta(α, β),
                BetaPrime(α, β),
                Uniform(),
                Uniform(μ, μ + s),
                HalfNormal(s),
                HalfCauchy(s),
                HalfStudentT(α + 1.0, s),
                2.5 * Gamma(α, s),
            )
            scalar_ok = all(scalar_ms) do d
                tr = as(d)
                y, lj = TV.transform_and_logjac(tr, z)
                z_back = TV.inverse(tr, y)
                lj_ad = log(abs(ForwardDiff.derivative(t -> TV.transform(tr, t), z)))
                pb = pullbck(tvtransform(tr), d)
                pf = pushfwd(tvtransform(tr), Normal())
                insupportof(d, y) &&
                    isapprox(z_back, z; rtol = 1e-6, atol = 1e-6) &&
                    isapprox(lj, lj_ad; rtol = 1e-7, atol = 1e-7) &&
                    isapprox(logdensityof(pb, z), logdensityof(d, y) + lj; rtol = 1e-8, atol = 1e-8) &&
                    isapprox(logdensityof(pf, y), logdensityof(Normal(), z) - lj; rtol = 1e-8, atol = 1e-8)
            end

            # Multivariate as(d) round-trips: Dirichlet, NormalInvChiSq, LKJCholesky, MvNormal, Sorted, Power, For
            zv2 = [z, z2]
            d_dir = Dirichlet([α, β, s])
            tr_dir = as(d_dir)
            y_dir, lj_dir = TV.transform_and_logjac(tr_dir, zv2)
            dir_as_ok =
                insupportof(d_dir, y_dir) &&
                isapprox(TV.inverse(tr_dir, y_dir), zv2; rtol = 1e-6, atol = 1e-6)

            d_nic = NormalInvChiSq(μ, s^2, α, β)
            tr_nic = as(d_nic)
            y_nic = TV.transform(tr_nic, zv2)
            nic_as_ok =
                insupportof(d_nic, y_nic) &&
                isapprox(TV.inverse(tr_nic, y_nic), zv2; rtol = 1e-6, atol = 1e-6)

            d_lkj = LKJCholesky(3, α)
            tr_lkj = as(d_lkj)
            zv3 = [z, z2, 0.5 * (z - z2)]
            y_lkj = TV.transform(tr_lkj, zv3)
            lkj_as_ok =
                insupportof(d_lkj, y_lkj) &&
                isapprox(TV.inverse(tr_lkj, y_lkj), zv3; rtol = 1e-6, atol = 1e-6)

            d_for = For(j -> Gamma(float(j), s), 1:2)
            tr_for = as(d_for)
            y_for = TV.transform(tr_for, zv2)
            for_as_ok =
                insupportof(d_for, y_for) &&
                isapprox(TV.inverse(tr_for, y_for), zv2; rtol = 1e-6, atol = 1e-6)

            scalar_ok && dir_as_ok && nic_as_ok && lkj_as_ok && for_as_ok
        end

        @check max_examples = 100 db = false function asparams_bijections_and_measure_construction(
            z1 = Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false),
            z2 = Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false),
            z3 = Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false),
            z4 = Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false),
        )
            zpool = [z1, z2, z3, z4]
            unconstrained_types = (
                Normal{(:μ,)},
                Normal{(:σ,)},
                Normal{(:λ,)},
                Normal{(:σ²,)},
                Normal{(:τ,)},
                Normal{(:μ, :σ)},
                Normal{(:μ, :λ)},
                Normal{(:μ, :σ²)},
                Normal{(:μ, :τ)},
                Normal{(:μ, :logσ)},
                Cauchy{(:μ, :σ)},
                Cauchy{(:μ, :λ)},
                Laplace{(:μ, :σ)},
                Laplace{(:μ, :λ)},
                Gumbel{(:μ,)},
                Gumbel{(:β,)},
                Gumbel{(:μ, :β)},
                StudentT{(:ν,)},
                StudentT{(:ν, :μ, :σ)},
                StudentT{(:ν, :μ, :λ)},
                Exponential{(:β,)},
                Exponential{(:logβ,)},
                Exponential{(:λ,)},
                Exponential{(:logλ,)},
                Gamma{(:k,)},
                Gamma{(:k, :σ)},
                Gamma{(:k, :λ)},
                Gamma{(:μ, :ϕ)},
                InverseGamma{(:shape,)},
                InverseGamma{(:shape, :σ)},
                Beta{(:α, :β)},
                BetaPrime{(:α, :β)},
                Bernoulli{(:p,)},
                Bernoulli{(:logitp,)},
                Poisson{(:λ,)},
                Poisson{(:logλ,)},
                NegativeBinomial{(:r, :p)},
                NegativeBinomial{(:r, :logitp)},
                NegativeBinomial{(:r, :λ)},
                NegativeBinomial{(:r, :logλ)},
                ScaledInvChiSq{(:ν, :s²)},
                SnedecorF{(:ν1, :ν2)},
                NormalInvChiSq{(:μ, :σ², :κ, :ν)},
            )
            unconstrained_ok = all(unconstrained_types) do M
                tr = asparams(M)
                dim = TV.dimension(tr)
                z = zpool[1:dim]
                par = TV.transform(tr, z)
                z_inv = TV.inverse(tr, par)
                C = MeasureTheory.ConstructionBase.constructorof(M)
                d = C(par)
                tr_inst = asparams(d)
                par_inst = TV.transform(tr_inst, z)
                tv = testvalue(d)
                isapprox(z_inv, z; rtol = 1e-6, atol = 1e-6) &&
                    par_inst == par &&
                    insupportof(d, tv) &&
                    !isnan(logdensityof(d, tv))
            end

            constrained_specs = (
                (Binomial{(:n, :p)}, (n = 8,)),
                (Binomial{(:n, :logitp)}, (n = 8,)),
                (Binomial{(:n, :probitp)}, (n = 8,)),
                (BetaBinomial{(:n, :α, :β)}, (n = 8,)),
                (LKJCholesky{(:k, :η)}, (k = 3,)),
                (LKJCholesky{(:k, :logη)}, (k = 3,)),
            )
            constrained_ok = all(constrained_specs) do (M, c)
                tr = asparams(M, c)
                dim = TV.dimension(tr)
                z = zpool[1:dim]
                par = TV.transform(tr, z)
                z_inv = TV.inverse(tr, par)
                C = MeasureTheory.ConstructionBase.constructorof(M)
                d = C(par)
                tv = testvalue(d)
                isapprox(z_inv, z; rtol = 1e-6, atol = 1e-6) &&
                    insupportof(d, tv) &&
                    !isnan(logdensityof(d, tv))
            end

            unconstrained_ok && constrained_ok && begin
                # Vector-parameter instance asparams (Dirichlet, Multinomial, MvNormal, AffinePushfwd)
                tr_dir_p = asparams(Dirichlet([1.0, 2.0, 3.0]))
                par_dir = TV.transform(tr_dir_p, [z1, z2, z3])
                tr_mn_p = asparams(Multinomial(6, [0.2, 0.3, 0.5]), (n = 6,))
                par_mn = TV.transform(tr_mn_p, [z1, z2])
                tr_mv_p = asparams(MvNormal(μ = [0.0, 0.0]))
                par_mv = TV.transform(tr_mv_p, [z1, z2])
                tr_af_p = asparams(AffinePushfwd((μ = 1.0, σ = 2.0), Normal()))
                par_af = TV.transform(tr_af_p, [z1, z2])
                isapprox(TV.inverse(tr_dir_p, par_dir), [z1, z2, z3]; rtol = 1e-6, atol = 1e-6) &&
                    isapprox(TV.inverse(tr_mn_p, par_mn), [z1, z2]; rtol = 1e-6, atol = 1e-6) &&
                    isapprox(TV.inverse(tr_mv_p, par_mv), [z1, z2]; rtol = 1e-6, atol = 1e-6) &&
                    isapprox(TV.inverse(tr_af_p, par_af), [z1, z2]; rtol = 1e-6, atol = 1e-6) &&
                    insupportof(Dirichlet(par_dir), [0.2, 0.3, 0.5]) &&
                    insupportof(Multinomial(par_mn), [1, 2, 3]) &&
                    insupportof(MvNormal(par_mv), [z3, z4])
            end
        end

        @check max_examples = 100 db = false function standard_measure_transports(
            μ = loc_f64,
            s = nz_f64,
            x = loc_f64,
            x2 = loc_f64,
        )
            norm_ms = (
                Normal(),
                Normal(μ, s),
                Normal(μ = μ, λ = inv(s)),
                Normal(μ = μ, σ² = s^2),
                Normal(μ = μ, τ = inv(s^2)),
                Normal(μ = μ, logσ = log(s)),
            )
            norm_tr_ok = all(norm_ms) do d
                S = MeasureBase.preferred_stdmeasure(typeof(d))
                z = MeasureBase.transport_to_std(S, d, x)
                x_back = MeasureBase.transport_from_std(S, d, z)
                isapprox(x_back, x; rtol = 1e-9, atol = 1e-9) &&
                    isapprox(smf(S(), z), smf(d, x); rtol = 1e-9, atol = 1e-9)
            end

            d_for = For(j -> Normal(μ * j, s * j), 1:2)
            S_for = MeasureBase.preferred_stdmeasure(typeof(d_for))
            xv = [x, x2]
            zv = MeasureBase.transport_to_std(S_for, d_for, xv)
            for_tr_ok = isapprox(MeasureBase.transport_from_std(S_for, d_for, vec(zv)), xv; rtol = 1e-9, atol = 1e-9)

            norm_tr_ok && for_tr_ok
        end
    end

    @testset "ForwardDiff gradients wrt variates and parameters vs finite differences" begin
        @check max_examples = 60 db = false function variate_ad_matches_finite_diff(
            μ = Data.Floats{Float64}(; minimum = -10.0, maximum = 10.0, infs = false, nans = false),
            s = Data.Floats{Float64}(; minimum = 0.2, maximum = 10.0, infs = false, nans = false),
            α = Data.Floats{Float64}(; minimum = 0.5, maximum = 8.0, infs = false, nans = false),
            β = Data.Floats{Float64}(; minimum = 0.5, maximum = 8.0, infs = false, nans = false),
            x_real = Data.Floats{Float64}(; minimum = -5.0, maximum = 5.0, infs = false, nans = false),
            x_pos = Data.Floats{Float64}(; minimum = 0.1, maximum = 5.0, infs = false, nans = false),
            x_unit = Data.Floats{Float64}(; minimum = 0.05, maximum = 0.95, infs = false, nans = false),
        )
            h = 1e-6
            fd(f, t) = (f(t + h) - f(t - h)) / (2 * h)

            real_ms = (
                Normal(μ, s),
                Normal(μ = μ, logσ = log(s)),
                Normal(μ = μ, σ² = s^2),
                Normal(μ = μ, τ = inv(s^2)),
                Cauchy(μ, s),
                Gumbel(μ, s),
                StudentT(α + 1.0, μ, s),
            )
            pos_ms = (
                Exponential(s),
                Exponential(logλ = -log(s)),
                Gamma(α, s),
                Gamma(μ = α * s, ϕ = inv(α)),
                InverseGamma(α, s),
                ScaledInvChiSq(α, s),
                SnedecorF(α + 1.0, β + 1.0),
                BetaPrime(α, β),
                ScaleFree(),
                HalfNormal(s),
                HalfCauchy(s),
                HalfStudentT(α + 1.0, s),
            )
            unit_ms = (Beta(α, β),)

            check_var(ms, pt) = all(ms) do d
                f(t) = logdensityof(d, t)
                isapprox(ForwardDiff.derivative(f, pt), fd(f, pt); rtol = 1e-5, atol = 1e-5)
            end

            # Laplace away from kink x == μ
            x_lap = abs(x_real - μ) < 0.05 ? μ + 0.5 : x_real
            lap_ok = check_var((Laplace(μ, s),), x_lap)

            check_var(real_ms, x_real) && check_var(pos_ms, x_pos) && check_var(unit_ms, x_unit) && lap_ok
        end

        @check max_examples = 60 db = false function parameter_ad_matches_finite_diff(
            z1 = Data.Floats{Float64}(; minimum = -2.0, maximum = 2.0, infs = false, nans = false),
            z2 = Data.Floats{Float64}(; minimum = -2.0, maximum = 2.0, infs = false, nans = false),
            x_real = Data.Floats{Float64}(; minimum = -3.0, maximum = 3.0, infs = false, nans = false),
            x_pos = Data.Floats{Float64}(; minimum = 0.2, maximum = 4.0, infs = false, nans = false),
            x_unit = Data.Floats{Float64}(; minimum = 0.1, maximum = 0.9, infs = false, nans = false),
            k_cnt = Data.Integers(0, 6),
        )
            h = 1e-6
            fd_grad(f, z) = [
                begin
                    zp = copy(z); zp[i] += h
                    zm = copy(z); zm[i] -= h
                    (f(zp) - f(zm)) / (2 * h)
                end for i in eachindex(z)
            ]

            specs = (
                (Normal{(:μ, :σ)}, NamedTuple(), x_real),
                (Normal{(:μ, :σ²)}, NamedTuple(), x_real),
                (Normal{(:μ, :τ)}, NamedTuple(), x_real),
                (Normal{(:μ, :logσ)}, NamedTuple(), x_real),
                (Cauchy{(:μ, :σ)}, NamedTuple(), x_real),
                (Gumbel{(:μ, :β)}, NamedTuple(), x_real),
                (StudentT{(:ν, :μ)}, NamedTuple(), x_real),
                (Exponential{(:β,)}, NamedTuple(), x_pos),
                (Exponential{(:logλ,)}, NamedTuple(), x_pos),
                (Gamma{(:k, :σ)}, NamedTuple(), x_pos),
                (Gamma{(:μ, :ϕ)}, NamedTuple(), x_pos),
                (InverseGamma{(:shape, :σ)}, NamedTuple(), x_pos),
                (ScaledInvChiSq{(:ν, :s²)}, NamedTuple(), x_pos),
                (SnedecorF{(:ν1, :ν2)}, NamedTuple(), x_pos),
                (BetaPrime{(:α, :β)}, NamedTuple(), x_pos),
                (Beta{(:α, :β)}, NamedTuple(), x_unit),
                (Bernoulli{(:p,)}, NamedTuple(), k_cnt > 2),
                (Bernoulli{(:logitp,)}, NamedTuple(), k_cnt > 2),
                (Poisson{(:λ,)}, NamedTuple(), k_cnt),
                (Poisson{(:logλ,)}, NamedTuple(), k_cnt),
                (Binomial{(:n, :p)}, (n = 8,), k_cnt),
                (Binomial{(:n, :logitp)}, (n = 8,), k_cnt),
                (Binomial{(:n, :probitp)}, (n = 8,), k_cnt),
                (BetaBinomial{(:n, :α, :β)}, (n = 8,), k_cnt),
                (NegativeBinomial{(:r, :p)}, NamedTuple(), k_cnt),
                (NegativeBinomial{(:r, :logitp)}, NamedTuple(), k_cnt),
                (NegativeBinomial{(:r, :λ)}, NamedTuple(), k_cnt),
                (NegativeBinomial{(:r, :logλ)}, NamedTuple(), k_cnt),
            )
            zpool = [z1, z2]
            all(specs) do (M, c, pt)
                tr = asparams(M, c)
                z = zpool[1:TV.dimension(tr)]
                C = MeasureTheory.ConstructionBase.constructorof(M)
                f(θ) = logdensityof(C(TV.transform(tr, θ)), pt)
                g_ad = ForwardDiff.gradient(f, z)
                g_fd = fd_grad(f, z)
                isapprox(g_ad, g_fd; rtol = 1e-4, atol = 1e-5)
            end &&
                # Also verify partial parameter AD (Dual mixed with Float64) on ScaledInvChiSq & NormalInvChiSq
                isfinite(ForwardDiff.derivative(s2 -> logdensityof(ScaledInvChiSq(2.5, s2), x_pos), exp(z1))) &&
                isfinite(ForwardDiff.derivative(ν -> logdensityof(ScaledInvChiSq(ν, 1.5), x_pos), exp(z1))) &&
                isfinite(ForwardDiff.derivative(s2 -> logdensityof(NormalInvChiSq(0.0, s2, 1.0, 2.0), (μ = x_real, σ = x_pos)), exp(z1)))
        end
    end

    @testset "Multivariate moments, Multinomial, Ordered/Sorted, For, Likelihood/Kernel, and Float32 GenContext" begin
        @check max_examples = 100 db = false function multinomial_properties(
            w1 = pos_f64,
            w2 = pos_f64,
            w3 = pos_f64,
            c1 = Data.Integers(0, 10),
            c2 = Data.Integers(0, 10),
            c3 = Data.Integers(0, 10),
        )
            s = w1 + w2 + w3
            p = [w1 / s, w2 / s, w3 / s]
            x = [c1, c2, c3]
            n = c1 + c2 + c3
            d = Multinomial(n, p)
            in_ok = isapprox(
                logdensityof(d, x),
                Dists.logpdf(Dists.Multinomial(n, p), x);
                rtol = 1e-10,
                atol = 1e-10,
            )
            p_zero = [w1 / (w1 + w2), w2 / (w1 + w2), 0.0]
            d_zero = Multinomial(c1 + c2, p_zero)
            zero_ok =
                isapprox(
                    logdensityof(d_zero, [c1, c2, 0]),
                    Dists.logpdf(Dists.Multinomial(c1 + c2, p_zero), [c1, c2, 0]);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
                insupportof(d_zero, testvalue(d_zero)) &&
                isfinite(logdensityof(d_zero, testvalue(d_zero))) &&
                logdensityof(d, [c1, c2, c3 + 1]) == -Inf &&
                logdensityof(d, [c1, -1, c3 + 1]) == -Inf &&
                !insupportof(d, [c1, c2]) &&
                !insupportof(d, n)
            in_ok && zero_ok
        end
        @test_throws ArgumentError logdensityof(Multinomial(10, [0.2, 0.3, 0.5]), [5, 5])

        @check max_examples = 100 db = false function mvnormal_and_affine_moments(
            a11 = pos_f64,
            a21 = loc_f64,
            a22 = pos_f64,
            a31 = loc_f64,
            a32 = loc_f64,
        )
            L = [a11 0.0; a21 a22]
            U = Matrix(L')
            R = [a11 0.0; a21 a22; a31 a32]

            d_L = MvNormal(σ = U)
            d_λ = MvNormal(λ = U)
            d_R = MvNormal(σ = R)
            C_U = U * U'
            C_λ = inv(U) * inv(U)'
            C_R = R * R'

            buf = zeros(2)
            rand!(AffinePushfwd((σ = U,), Normal()^2), buf)
            d_chol = AffinePushfwd((σ = cholesky(Symmetric(C_U)),), Normal()^2)

            isapprox(cov(d_L), C_U; rtol = 1e-10, atol = 1e-10) &&
                isapprox(cov(d_chol), C_U; rtol = 1e-10, atol = 1e-10) &&
                isapprox(var(d_L), diag(C_U); rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(d_L), sqrt.(diag(C_U)); rtol = 1e-10, atol = 1e-10) &&
                isapprox(var(d_λ), diag(C_λ); rtol = 1e-10, atol = 1e-10) &&
                isapprox(cov(d_R), C_R; rtol = 1e-10, atol = 1e-10) &&
                isapprox(var(d_R), diag(C_R); rtol = 1e-10, atol = 1e-10) &&
                isapprox(std(d_R), sqrt.(diag(C_R)); rtol = 1e-10, atol = 1e-10) &&
                all(isfinite, buf)
        end

        @check max_examples = 100 db = false function ordered_bijection_and_sorted_discrete_and_continuous(
            z = small_vec_f64,
            lo = loc_f64,
            width = pos_f64,
            p = unit_closed,
        )
            n = length(z)
            hi = lo + width
            transforms_ok = all((TV.asℝ, TV.asℝ₊, TV.as𝕀, as(Real, lo, hi))) do tr
                ord = Ordered(tr, n)
                y, lj = TV.transform_and_logjac(ord, z)
                z_inv = TV.inverse(ord, y)
                J = ForwardDiff.jacobian(v -> TV.transform(ord, v), z)
                lj_ad = first(logabsdet(J))
                issorted(y) &&
                    isapprox(TV.transform(ord, z_inv), y; rtol = 1e-11, atol = 1e-11) &&
                    isapprox(z_inv, z; rtol = 1e-5, atol = 1e-5) &&
                    isapprox(lj, lj_ad; rtol = 1e-6, atol = 1e-6)
            end

            s = Sorted(Normal(lo, width), n)
            y_sorted = TV.transform(Ordered(TV.asℝ, n), z)
            ℓ_expected = sum(yi -> logdensityof(Normal(lo, width), yi), y_sorted) + sum(log, 1:n)
            sorted_ok = isapprox(logdensityof(s, y_sorted), ℓ_expected; rtol = 1e-10, atol = 1e-10)
            unsorted_ok =
                n < 2 || y_sorted[1] == y_sorted[end] ||
                logdensityof(s, reverse(y_sorted)) == -Inf

            # Exact normalization of discrete Sorted with arbitrary ties (Binomial(2, p), n = 3)
            sb_tie = Sorted(Binomial(2, p), 3)
            total_mass_tie = sum(
                densityof(sb_tie, [a, b, c])
                for a in 0:2 for b in a:2 for c in b:2
            )
            discrete_tie_ok = isapprox(total_mass_tie, 1.0; rtol = 1e-12, atol = 1e-12)

            transforms_ok && sorted_ok && unsorted_ok && discrete_tie_ok
        end

        @check max_examples = 100 db = false function for_combinator_lengths_generators_and_batches(
            sigmas = Data.Vectors(pos_f64; min_size = 0, max_size = 6),
            batch_cols = Data.Integers(1, 5),
            seed = Data.Integers(1, 10_000),
        )
            n = length(sigmas)
            d = For(eachindex(sigmas)) do j
                Normal(0.0, sigmas[j])
            end
            rng = Random.Xoshiro(seed)
            X = randn(rng, n, batch_cols)
            ls = logdensities(d, X)
            expected = [
                n == 0 ? 0.0 : sum(j -> logdensityof(Normal(0.0, sigmas[j]), X[j, c]), 1:n)
                for c in 1:batch_cols
            ]

            # Generator-indexed For agrees with Vector-indexed For
            d_gen = For(s -> Normal(0.0, s), (s for s in sigmas))
            x1 = X[:, 1]
            gen_ok = isapprox(logdensityof(d_gen, x1), expected[1]; rtol = 1e-10, atol = 1e-10)

            MeasureBase.basemeasure_depth(d) == 2 &&
                size(ls) == (batch_cols,) &&
                isapprox(ls, expected; rtol = 1e-10, atol = 1e-10) &&
                gen_ok
        end

        @check max_examples = 100 db = false function kernel_and_likelihood_posterior_bayes(
            μ0 = loc_f64,
            σ0 = pos_f64,
            σ_obs = pos_f64,
            θ = loc_f64,
            y = loc_f64,
        )
            prior = Normal(μ0, σ0)
            κ1 = mkernel(m -> Normal(μ = m, σ = σ_obs))
            κ2 = m -> Normal(m, σ_obs)
            lik = Likelihood(κ1, y)
            post = ∫(lik, prior)
            joint = mbind(κ2, prior, tuple)
            κ1(θ) == κ2(θ) &&
                isapprox(
                    logdensityof(post, θ),
                    logdensityof(prior, θ) + logdensityof(Normal(θ, σ_obs), y);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
                isapprox(
                    logdensityof(joint, (θ, y)),
                    logdensityof(post, θ);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
                begin
                    # Batched logdensities across NormalInvChiSq, MvNormal, IfElseMeasure
                    nic = NormalInvChiSq(μ0, σ0^2, 1.5, 2.5)
                    mus = [θ, y, 0.5 * (θ + y)]
                    sigs = [σ0, σ_obs, σ0 + σ_obs]
                    lds_nic = logdensities(nic, (μ = mus, σ = sigs))
                    lds_nic_ref = [logdensityof(nic, (μ = mus[i], σ = sigs[i])) for i in 1:3]
                    ie = IfElse.ifelse(Bernoulli(0.4), Normal(μ0, σ0), Normal(0.0, σ_obs))
                    lds_ie = logdensities(ie, mus)
                    lds_ie_ref = [logdensityof(ie, m) for m in mus]
                    isapprox(lds_nic, lds_nic_ref; rtol = 1e-10, atol = 1e-10) &&
                        isapprox(lds_ie, lds_ie_ref; rtol = 1e-10, atol = 1e-10)
                end
        end

        d_norm3 = For(j -> Normal(σ = j), 3)
        @test_throws ArgumentError logdensity_def(d_norm3, [1.0, 2.0])
        test_interface(For(j -> Dirac(j), 3))
        test_interface(For(j -> Dirichlet(Fill(float(j + 1), 3)), 2))
        test_interface(IfElse.ifelse(Bernoulli(0.4), MvNormal(μ = zeros(2)), MvNormal(μ = ones(2))))
        test_interface(IfElse.ifelse(Bernoulli(0.4), MvNormal(μ = zeros(2)), Normal()^2))
        test_interface(Sorted(Normal(), 3))

        @check max_examples = 100 db = false function float32_gencontext_and_pushforward_root(
            μ = loc_f64,
            σ = pos_f64,
            u = unit_open,
            seed = Data.Integers(1, 10_000),
        )
            ctx32 = MeasureBase.GenContext{Float32}(Random.Xoshiro(seed))
            nic32 = rand(ctx32, NormalInvChiSq(μ, σ, 1.0, 2.0))
            pf = pushfwd(tvtransform(as𝕀), Normal(μ, σ))

            all_f32_ms = (
                Normal(μ, σ),
                Cauchy(μ, σ),
                Laplace(μ, σ),
                Gumbel(μ, σ),
                StudentT(2.5, μ, σ),
                Exponential(σ),
                Gamma(σ, σ),
                InverseGamma(σ, σ),
                Beta(σ, σ),
                BetaPrime(σ, σ),
                Uniform(μ, μ + σ),
                ScaledInvChiSq(σ + 1.0, σ),
                SnedecorF(σ + 1.0, σ + 1.0),
                HalfNormal(σ),
                pf,
            )

            all(m -> rand(ctx32, m) isa Float32, all_f32_ms) &&
                eltype(rand(ctx32, Normal(μ, σ)^3)) === Float32 &&
                eltype(rand(ctx32, MvNormal(μ = [μ, σ]))) === Float32 &&
                eltype(rand(ctx32, Dirichlet([1.0, 2.0, 3.0]))) === Float32 &&
                eltype(rand(ctx32, Sorted(Normal(μ, σ), 3))) === Float32 &&
                nic32.μ isa Float32 &&
                nic32.σ isa Float32 &&
                rootmeasure(pf) == MeasureBase.LebesgueBase() &&
                isfinite(logdensity_rel(pf, Uniform(), u))
        end

        @check max_examples = 100 db = false function subspace_factorization_vec_pushforward_and_discrete_neg_smf(
            μ1 = loc_f64,
            μ2 = loc_f64,
            a11 = nz_f64,
            a21 = loc_f64,
            a22 = nz_f64,
            t_coord = loc_f64,
            off_delta = nz_f64,
            n_bin = Data.Integers(1, 12),
            p_bin = unit_closed,
            u_bin = unit_closed,
        )
            μv = [μ1, μ2]
            L = [a11 0.0; a21 a22]
            Σ = Symmetric(L * L')
            d_tri = MvNormal(μ = μv, σ = LowerTriangular(L))
            d_dense = MvNormal(μ = μv, σ = L)
            d_chol_af = AffinePushfwd((μ = μv, σ = cholesky(Σ)), Normal()^2)
            d_lu_af = AffinePushfwd((μ = μv, σ = lu(L)), Normal()^2)
            xv = [t_coord, -0.5 * t_coord]

            fullrank_ok =
                rootmeasure(d_tri) == MeasureBase.LebesgueBase()^2 &&
                rootmeasure(d_chol_af) == MeasureBase.LebesgueBase()^2 &&
                isapprox(
                    logdensity_rel(d_tri, Normal()^2, xv),
                    logdensityof(d_tri, xv) - logdensityof(Normal()^2, xv);
                    rtol = 1e-8,
                    atol = 1e-8,
                ) &&
                isapprox(
                    logdensity_rel(d_dense, Normal()^2, xv),
                    logdensityof(d_dense, xv) - logdensityof(Normal()^2, xv);
                    rtol = 1e-8,
                    atol = 1e-8,
                ) &&
                isapprox(logdensityof(d_chol_af, xv), logdensityof(d_tri, xv); rtol = 1e-8, atol = 1e-8) &&
                isapprox(logdensityof(d_lu_af, xv), logdensityof(d_tri, xv); rtol = 1e-8, atol = 1e-8) &&
                isapprox(cov(d_chol_af), Matrix(Σ); rtol = 1e-8, atol = 1e-8) &&
                isapprox(cov(d_lu_af), Matrix(Σ); rtol = 1e-8, atol = 1e-8)

            # 1D line subspace embedded in ℝ²
            dir_v = [a11, a21]
            sub1 = MvNormal(μ = μv, σ = reshape(dir_v, 2, 1))
            sub2 = MvNormal(μ = μv, σ = reshape(2.0 .* dir_v, 2, 1))
            pt_on = μv .+ t_coord .* dir_v
            pt_off = pt_on .+ off_delta .* [-a21, a11]
            sub_ok =
                insupportof(sub1, pt_on) &&
                !insupportof(sub1, pt_off) &&
                logdensityof(sub1, pt_off) == -Inf &&
                isapprox(
                    logdensity_rel(sub1, sub2, pt_on),
                    logdensityof(sub1, pt_on) - logdensityof(sub2, pt_on);
                    rtol = 1e-8,
                    atol = 1e-8,
                )

            # Vector pushfwd rootmeasure collapse
            pf_u2 = pushfwd(tvtransform(as(Array, as𝕀, 2)), Normal()^2)
            pf_o2 = pushfwd(tvtransform(Ordered(2)), Normal()^2)
            vec_pf_ok =
                rootmeasure(pf_u2) == MeasureBase.LebesgueBase()^2 &&
                rootmeasure(pf_o2) == MeasureBase.LebesgueBase()^2 &&
                isapprox(logdensity_rel(pf_u2, Uniform()^2, [0.3, 0.7]), logdensityof(pf_u2, [0.3, 0.7]); rtol = 1e-10)

            # Discrete negative-scale AffinePushfwd smf/invsmf Galois connection
            d_neg_disc = AffinePushfwd((μ = μ1, σ = -a11), Binomial(n_bin, p_bin))
            q_neg = invsmf(d_neg_disc, u_bin)
            disc_neg_ok =
                insupportof(d_neg_disc, q_neg) &&
                smf(d_neg_disc, q_neg) ≥ u_bin - 16 * eps(Float64)

            fullrank_ok && sub_ok && vec_pf_ok && disc_neg_ok
        end
    end
end
