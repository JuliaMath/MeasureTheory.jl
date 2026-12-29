using Supposition
using Supposition: Data
using ForwardDiff

@testset "Supposition property tests" begin
    any_f64 = Data.Floats{Float64}(; infs = true, nans = true)
    any_int = Data.Integers(-10_000, 10_000)
    loc_f64 = Data.Floats{Float64}(; minimum = -100.0, maximum = 100.0, infs = false, nans = false)
    pos_f64 = Data.Floats{Float64}(; minimum = 1e-2, maximum = 100.0, infs = false, nans = false)
    unit_open = Data.Floats{Float64}(; minimum = 1e-6, maximum = 1.0 - 1e-6, infs = false, nans = false)
    unit_closed = Data.Floats{Float64}(; minimum = 0.0, maximum = 1.0, infs = false, nans = false)

    @testset "Out-of-support safety across arbitrary IEEE Float64 and Int inputs" begin
        @check max_examples = 100 db = false function positive_support_safety(
            a = pos_f64,
            b = pos_f64,
            x = any_f64,
        )
            measures = (
                Gamma(),
                Gamma(a),
                Gamma(a, b),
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
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                MeasureBase.mspace_elsize(μ) == () &&
                    (insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x))))
            end &&
                logdensityof(Gamma(a, 1e-2), floatmax(Float64)) == -Inf &&
                logdensityof(InverseGamma(a, 1e-2), floatmax(Float64)) == -Inf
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
                Cauchy(a, s),
                Laplace(a, s),
                Gumbel(a, s),
                StudentT(s, a, β),
                Exponential(s),
                Beta(α, β),
                Uniform(),
                Uniform(a, a + s),
                IfElse.ifelse(Bernoulli(0.5), Gamma(α), Normal(a, s)),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                MeasureBase.mspace_elsize(μ) == () &&
                    (insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x))))
            end &&
                logdensityof(Gumbel(a, 1e-2), floatmax(Float64)) == -Inf &&
                logdensityof(Gumbel(a, 1e-2), -floatmax(Float64)) == -Inf &&
                isfinite(logdensityof(Normal(μ = a, logσ = 500.0), 1e160))
        end

        @check max_examples = 100 db = false function discrete_float_input_safety(
            n = Data.Integers(1, 30),
            p = unit_closed,
            r = pos_f64,
            α = pos_f64,
            β = pos_f64,
            x = any_f64,
        )
            measures = (
                Bernoulli(),
                Bernoulli(p),
                Poisson(r),
                Binomial(n, p),
                NegativeBinomial(r, clamp(p, 1e-6, 1.0 - 1e-6)),
                BetaBinomial(n, α, β),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, x)
                insupportof(μ, x) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, x)))
            end
        end

        @check max_examples = 100 db = false function discrete_int_input_safety(
            n = Data.Integers(0, 30),
            p = unit_closed,
            r = pos_f64,
            α = pos_f64,
            β = pos_f64,
            k = any_int,
        )
            measures = (
                Bernoulli(p),
                Poisson(r),
                Binomial(n, p),
                NegativeBinomial(r, clamp(p, 1e-6, 1.0 - 1e-6)),
                BetaBinomial(max(n, 1), α, β),
            )
            all(measures) do μ
                ℓ = logdensityof(μ, k)
                insupportof(μ, k) ? !isnan(ℓ) : (ℓ == -Inf && iszero(densityof(μ, k)))
            end
        end

        @check max_examples = 100 db = false function dirichlet_and_lkj_safety(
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
            # Simplex boundary faces (x_j == 0)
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
            D_mat = Diagonal([x1, x2, x3])
            ℓ_lkj = logdensityof(d_lkj, D_mat)
            lkj_ok = insupportof(d_lkj, D_mat) ? isfinite(ℓ_lkj) : (ℓ_lkj == -Inf)

            dir_ok && dir_boundary_ok && lkj_ok
        end
    end

    @testset "@parameterized positional constructors and parameterizations" begin
        @check max_examples = 100 db = false function positional_constructors_match_keywords(
            μ = loc_f64,
            σ = pos_f64,
            p = unit_closed,
        )
            Normal(μ, σ) == Normal(; μ, σ) &&
                Laplace(μ, σ) == Laplace(; μ, σ) &&
                Uniform(μ, μ + σ) == Uniform(a = μ, b = μ + σ) &&
                Gumbel(μ, σ) == Gumbel(μ = μ, β = σ) &&
                Gamma(σ, abs(μ) + 0.1) == Gamma(k = σ, σ = abs(μ) + 0.1) &&
                Poisson(σ) == Poisson(λ = σ) &&
                Bernoulli(p) == Bernoulli(p = p) &&
                kernel(HalfNormal; σ = abs)(-σ) == HalfNormal(σ)
        end

        @check max_examples = 100 db = false function normal_parameterizations_and_ad(
            μ1 = loc_f64,
            σ1 = pos_f64,
            μ2 = loc_f64,
            σ2 = pos_f64,
            x = loc_f64,
        )
            d_std = Normal(μ1, σ1)
            ref = Dists.logpdf(Dists.Normal(μ1, σ1), x)
            all_match =
                isapprox(logdensityof(d_std, x), ref; rtol = 1e-10, atol = 1e-10) &&
                isapprox(logdensityof(Normal(μ = μ1, λ = inv(σ1)), x), ref; rtol = 1e-10, atol = 1e-10) &&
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
            # Same-σ branch with Dual vs Float64
            d_same = Normal(μ2, σ1)
            ad_same = ForwardDiff.derivative(s -> logdensity_rel(Normal(μ1, s), d_same, x), σ1)
            ad_exact = ForwardDiff.derivative(
                s -> logdensityof(Normal(μ1, s), x) - logdensityof(d_same, x),
                σ1,
            )
            all_match && rel_ok && isapprox(ad_same, ad_exact; rtol = 1e-10, atol = 1e-10)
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
            # NegativeBinomial with integer r, ForwardDiff wrt r, extreme logλ/logitp, and Poisson() == Poisson(1.0)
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
            # Binomial parameterizations + boundary p ∈ {0, 1} + extreme logitp/probitp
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

            # Bernoulli extreme logitp stability and AD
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
            k = round(Int, y_frac * n)
            logitp = StatsFuns.logit(p)
            probitp = StatsFuns.norminvcdf(p)

            # MeasureBase.proxy must always return an AbstractMeasure (never a Distribution)
            proxy_measures = (
                Normal(μ, σ),
                Normal(μ = μ, λ = inv(σ)),
                Normal(μ = μ, σ² = σ^2),
                Normal(μ = μ, τ = inv(σ^2)),
                Cauchy(μ, σ),
                Laplace(μ, σ),
                Uniform(μ, μ + σ),
                Gumbel(μ, σ),
                StudentT(α + 1.0, μ, σ),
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

            # distproxy must return a Distributions.Distribution matching logdensityof
            real_pairs = (
                Normal(),
                Normal(μ, σ),
                Normal(μ = μ, λ = inv(σ)),
                Normal(σ² = σ^2),
                Normal(μ = μ, σ² = σ^2),
                Normal(τ = inv(σ^2)),
                Normal(μ = μ, τ = inv(σ^2)),
                Normal(μ = μ, logσ = log(σ)),
                Cauchy(),
                Cauchy(μ, σ),
                Laplace(),
                Laplace(μ, σ),
                Gumbel(),
                Gumbel(μ, σ),
                StudentT(α + 1.0),
                StudentT(α + 1.0, μ, σ),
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

    @testset "Bernoulli and AffinePushfwd smf / invsmf invariants" begin
        @check max_examples = 100 db = false function bernoulli_smf_galois_and_3arg(
            p = unit_closed,
            u = unit_closed,
            a = loc_f64,
            Δp = Data.Floats{Float64}(; minimum = -1.0, maximum = 1.0, infs = false, nans = false),
        )
            b = Bernoulli(p)
            q = invsmf(b, u)
            galois_2arg = (q == 0 || q == 1) && smf(b, q) ≥ u - eps(Float64)

            # 3-arg invsmf consistency with target probability smf(b, a) + Δp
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
            galois_2arg && valid_3arg
        end

        @check max_examples = 100 db = false function weighted_negative_scale_affine_smf(
            w = pos_f64,
            μ = loc_f64,
            σ = pos_f64,
            u_frac = unit_open,
        )
            d_neg = AffinePushfwd((μ = μ, σ = -σ), w * Normal())
            d_pos = AffinePushfwd((μ = μ, σ = σ), w * Normal())
            u = u_frac * w
            isapprox(smf(d_neg, invsmf(d_neg, u)), u; rtol = 1e-9, atol = 1e-9) &&
                isapprox(smf(d_pos, invsmf(d_pos, u)), u; rtol = 1e-9, atol = 1e-9) &&
                isapprox(smf(d_neg, μ), w / 2; rtol = 1e-10, atol = 1e-10)
        end
    end

    @testset "Multivariate moments, Multinomial, Ordered/Sorted, For, and Float32 GenContext" begin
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
            # Zero-probability category with zero count vs positive count
            p_zero = [w1 / (w1 + w2), w2 / (w1 + w2), 0.0]
            d_zero = Multinomial(c1 + c2, p_zero)
            zero_ok =
                isapprox(
                    logdensityof(d_zero, [c1, c2, 0]),
                    Dists.logpdf(Dists.Multinomial(c1 + c2, p_zero), [c1, c2, 0]);
                    rtol = 1e-10,
                    atol = 1e-10,
                ) &&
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
            # Lower-triangular 2x2 and rectangular 3x2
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

        @check max_examples = 100 db = false function ordered_bijection_and_sorted_measure(
            z = Data.Vectors(
                Data.Floats{Float64}(; minimum = -5.0, maximum = 5.0, infs = false, nans = false);
                min_size = 1,
                max_size = 6,
            ),
            lo = loc_f64,
            width = pos_f64,
        )
            n = length(z)
            hi = lo + width
            transforms_ok = all((TV.asℝ, TV.asℝ₊, TV.as𝕀, as(Real, lo, hi))) do tr
                ord = Ordered(tr, n)
                y = TV.transform(ord, z)
                z_inv = TV.inverse(ord, y)
                issorted(y) &&
                    isapprox(TV.transform(ord, z_inv), y; rtol = 1e-12, atol = 1e-12) &&
                    isapprox(z_inv, z; rtol = 1e-5, atol = 1e-5)
            end

            s = Sorted(Normal(lo, width), n)
            y_sorted = TV.transform(Ordered(TV.asℝ, n), z)
            ℓ_expected = sum(yi -> logdensityof(Normal(lo, width), yi), y_sorted) + sum(log, 1:n)
            sorted_ok = isapprox(logdensityof(s, y_sorted), ℓ_expected; rtol = 1e-10, atol = 1e-10)
            unsorted_ok =
                n < 2 || y_sorted[1] == y_sorted[end] ||
                logdensityof(s, reverse(y_sorted)) == -Inf

            transforms_ok && sorted_ok && unsorted_ok
        end

        @check max_examples = 100 db = false function for_combinator_lengths_and_batches(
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
            MeasureBase.basemeasure_depth(d) == 2 &&
                size(ls) == (batch_cols,) &&
                isapprox(ls, expected; rtol = 1e-10, atol = 1e-10)
        end

        d_norm3 = For(j -> Normal(σ = j), 3)
        @test_throws ArgumentError logdensity_def(d_norm3, [1.0, 2.0])
        test_interface(For(j -> Dirac(j), 3))
        test_interface(For(j -> Dirichlet(Fill(float(j + 1), 3)), 2))
        test_interface(IfElse.ifelse(Bernoulli(0.4), MvNormal(μ = zeros(2)), MvNormal(μ = ones(2))))
        test_interface(Sorted(Normal(), 3))

        @check max_examples = 100 db = false function float32_gencontext_and_pushforward_root(
            μ = loc_f64,
            σ = pos_f64,
            u = unit_open,
            seed = Data.Integers(1, 10_000),
        )
            ctx32 = MeasureBase.GenContext{Float32}(Random.Xoshiro(seed))
            nic32 = rand(ctx32, NormalInvChiSq(μ, σ, 1.0, 2.0))
            pf = Pushforward(as𝕀, Normal(μ, σ))

            rand(ctx32, Normal(μ, σ)) isa Float32 &&
                eltype(rand(ctx32, Normal(μ, σ)^3)) === Float32 &&
                rand(ctx32, Gamma(σ, σ)) isa Float32 &&
                nic32.μ isa Float32 &&
                nic32.σ isa Float32 &&
                rand(ctx32, pf) isa Float32 &&
                rootmeasure(pf) == MeasureBase.LebesgueBase() &&
                isfinite(logdensity_rel(pf, Uniform(), u))
        end
    end
end
