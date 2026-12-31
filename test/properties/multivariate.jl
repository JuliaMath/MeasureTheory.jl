# Vector- and matrix-variate families

chol(S) = cholesky(Symmetric(spd(S)))

"""
Draws of vectors and matrices are checked through numbers with a known distribution, such as the projection of a normal
variate on any direction.
"""
draw_law(law, name, gens...) = check(law, "$name draws have the right distribution", gens..., seed; examples = min(EXAMPLES, 10))

###############################################################################
covers!(:MvNormal, :MvStudentT)

mvnormals(μ, L) = (
    MvNormal(μ = μ, σ = L), MvNormal(μ = μ, λ = inv(L)), MvNormal(μ = μ, Σ = chol(L * L')),
    MvNormal(μ = μ, Λ = chol(inv(L * L'))),
)
mvstudents(ν, μ, L) = (
    MvStudentT(ν, μ, L), MvStudentT(ν = ν, μ = μ, λ = inv(L)), MvStudentT(ν, μ, chol(L * L')),
    MvStudentT(ν = ν, μ = μ, Λ = chol(inv(L * L'))),
)
const degrees = positive(0.5, 60.0)

for (name, variants, ref) in (
    ("MvNormal", (ν, μ, L) -> mvnormals(μ, L), (ν, μ, S) -> Dists.MvNormal(μ, S)),
    ("MvStudentT", mvstudents, (ν, μ, S) -> Dists.MvTDist(ν, μ, S)),
)
    @testset "$name" begin
        check("every parameterization matches Distributions.jl", degrees, factor, coords, coords) do ν, L, m, z
            k = size(L, 1)
            μ, y = m[1:k], m[1:k] + L * z[1:k]
            r = Dists.logpdf(ref(ν, μ, spd(L * L')), y)
            all(d -> all(ℓ -> approx(ℓ, r; rtol = 1e-6, atol = 1e-6), (logdensityof(d, y), Dists.logpdf(distproxy(d), y))), variants(ν, μ, L))
        end
        check("mean and cov match across parameterizations", positive(2.5, 60.0), factor, coords) do ν, L, m
            μ = m[1:size(L, 1)]
            S = (name == "MvNormal" ? 1.0 : ν / (ν - 2)) * L * L'
            all(d -> isapprox(mean(d), μ; atol = 1e-8) && isapprox(cov(d), S; rtol = 1e-7), variants(ν, μ, L))
        end
        check("transport from iid standard measures", degrees, factor, coords, coords) do ν, L, m, z
            k = size(L, 1)
            all(variants(ν, m[1:k], L)) do d
                transport_laws(d, Normal()^k, z[1:k]) && transport_laws(d, logistic_std^k, z[1:k])
            end
        end
        check("draws are reproducible and in support", degrees, factor, coords, seed) do ν, L, m, s
            k = size(L, 1)
            all(variants(ν, m[1:k], L)) do d
                x = rand(Xoshiro(s), d)
                length(x) == k && insupportof(d, x) && isfinite(logdensityof(d, x)) && x == rand(Xoshiro(s), d)
            end
        end
        check("logdensities == logdensityof of each column", degrees, factor, coords, Data.Integers(0, 4)) do ν, L, z, n
            k = size(L, 1)
            X = reshape(z[1:(k * min(n, 16 ÷ k))], k, :)
            all(d -> logdensities(d, X) ≈ Float64[logdensityof(d, x) for x in eachcol(X)], variants(ν, zeros(k), L))
        end
        check("wrong lengths, non-finite entries and wrong types are outside the support", degrees, factor, any_real) do ν, L, x
            k = size(L, 1)
            all(variants(ν, zeros(k), L)) do d
                v = fill(float(x), k)
                wrong_types_are_errors(d) && !insupportof(d, zeros(k + 1)) && (abs(x) > 1e300 || insupportof(d, v) == isfinite(x)) && safe_density(d, v)
            end
        end
        check("gradient in (μ, σ) matches finite differences", degrees, factor, coords, coords) do ν, L, m, z
            k = size(L, 1)
            y = L * z[1:k]
            unpack(θ) = (θ[1:k], LowerTriangular([i ≥ j ? θ[k + (j - 1) * k + i] : zero(eltype(θ)) for i in 1:k, j in 1:k]))
            f(θ) = ((μ, σ) = unpack(θ); logdensityof(first(variants(ν, μ, σ)), y))
            θ = vcat(m[1:k] ./ 4, vec(Matrix(L)))
            g = ForwardDiff.gradient(f, θ)
            all(i -> matches_fd(g[i], f, θ, i; rtol = 1e-3, atol = 1e-3), eachindex(θ))
        end
    end
end
draw_law("MvNormal", factor, coords, coords) do L, m, z, s
    μ, a = m[1:size(L, 1)], z[1:size(L, 1)] .+ 5
    all(d -> draws_follow(x -> a' * (x - μ) / norm(L' * a), d, Dists.Normal(), Xoshiro(s)), mvnormals(μ, L))
end
draw_law("MvStudentT", degrees, factor, coords, coords) do ν, L, m, z, s
    k = size(L, 1)
    μ, a = m[1:k], z[1:k] .+ 5
    all(mvstudents(ν, μ, L)) do d
        # The second one depends on all entries having the same scale
        draws_follow(x -> a' * (x - μ) / norm(L' * a), d, Dists.TDist(ν), Xoshiro(s)) &&
            draws_follow(x -> sum(abs2, L \ (x - μ)) / k, d, Dists.FDist(k, ν), Xoshiro(s))
    end
end
check("MvStudentT(∞-ish ν) approaches MvNormal", factor, coords) do L, z
    k = size(L, 1)
    y = L * z[1:k]
    approx(logdensityof(MvStudentT(1e9, zeros(k), L), y), logdensityof(MvNormal(μ = zeros(k), σ = L), y); atol = 1e-5, rtol = 1e-5)
end

###############################################################################
covers!(:CompoundNormal)
@testset "CompoundNormal" begin
    ps = params(μ = location, τ = positive(0.01, 20.0), σ = scale, n = Data.Integers(1, 6))
    dense(p) = p.σ^2 * Matrix(1.0I, p.n, p.n) .+ p.τ^2
    check("equals the dense MvNormal", ps, coords) do p, z
        y = p.μ .+ p.σ .* z[1:p.n]
        d = CompoundNormal(p.μ, p.τ, p.σ, p.n)
        r = Dists.MvNormal(fill(p.μ, p.n), Symmetric(dense(p)))
        approx(logdensityof(d, y), Dists.logpdf(r, y); rtol = 1e-6, atol = 1e-6) && mean(d) ≈ mean(r) && cov(d) ≈ cov(r) &&
            approx(Dists.logpdf(distproxy(d), y), Dists.logpdf(r, y); rtol = 1e-6, atol = 1e-6)
    end
    check("transport from iid Normal", ps, coords) do p, z
        transport_laws(CompoundNormal(p.μ, p.τ, p.σ, p.n), Normal()^p.n, z[1:p.n])
    end
    draw_law("CompoundNormal", ps, coords) do p, z, s
        a = z[1:p.n] .+ 5
        draws_follow(x -> a' * (x .- p.μ) / sqrt(a' * dense(p) * a), CompoundNormal(p.μ, p.τ, p.σ, p.n), Dists.Normal(), Xoshiro(s))
    end
end

###############################################################################
covers!(:Dirichlet, :DirichletMultinomial, :Multinomial)
@testset "Dirichlet" begin
    variants(α) = (Dirichlet(α), Dirichlet(μ = α ./ sum(α), ν = sum(α)))
    check("matches Distributions.jl", concentrations, concentrations) do α, w
        x = resize!(copy(w), length(α))
        x[(length(w) + 1):end] .= 1.0
        x ./= sum(x)
        r = Dists.Dirichlet(α)
        all(variants(α)) do d
            approx(logdensityof(d, x), Dists.logpdf(r, x)) && approx(Dists.logpdf(distproxy(d), x), Dists.logpdf(r, x)) && mean(d) ≈ mean(r) && isapprox(var(d), var(r); rtol = 1e-6)
        end
    end
    check("transport and `as` are bijections onto the simplex", concentrations, coords) do α, z
        k = length(α) - 1
        all(variants(α)) do d
            y = transport_to(d, logistic_std^k)(z[1:k])
            minimum(y) < 1e-8 || transport_laws(d, logistic_std^k, z[1:k]; flat = v -> v[1:k], rtol = 1e-3, atol = 1e-3)
        end && bijection_laws(as(Dirichlet(α)), z[1:k]; d = Dirichlet(α), flat = v -> v[1:k])
    end
    check("draws lie on the simplex", concentrations, seed) do α, s
        all(d -> (x = rand(Xoshiro(s), d); insupportof(d, x) && sum(x) ≈ 1 && all(≥(0), x)), variants(α))
    end
    draw_law("Dirichlet", concentrations) do α, s
        rest = sum(α) .- α
        all(d -> all(i -> draws_follow(x -> x[i], d, Dists.Beta(α[i], rest[i]), Xoshiro(s)), eachindex(α)), variants(α))
    end
    check("points off the simplex have zero density", concentrations, any_real) do α, x
        v = α ./ sum(α)
        v[1] = float(x)
        d = Dirichlet(α)
        wrong_types_are_errors(d) && !insupportof(d, v[1:(end - 1)]) && safe_density(d, v)
    end
end

"All count vectors of length `k` summing to `n`"
compositions(n, k) = k == 1 ? [[n]] : [vcat(i, c) for i in 0:n for c in compositions(n - i, k - 1)]

@testset "Multinomial and DirichletMultinomial" begin
    small = vectors(positive(0.05, 20.0), 1, 4)
    families = (
        ("Multinomial", (n, w) -> (Multinomial(n, w ./ sum(w)), Multinomial(n, w), Multinomial(n = n, logp = log.(w))),
            (n, w) -> Dists.Multinomial(n, w ./ sum(w))),
        ("DirichletMultinomial", (n, w) -> (DirichletMultinomial(n, w), DirichletMultinomial(n = n, μ = w ./ sum(w), ν = sum(w))),
            (n, w) -> Dists.DirichletMultinomial(n, w)),
    )
    for (name, variants, ref) in families
        check("$name is a probability measure matching Distributions.jl", Data.Integers(0, 6), small) do n, w
            xs = compositions(n, length(w))
            all(variants(n, w)) do d
                ℓ = [logdensityof(d, x) for x in xs]
                approx(sum(exp, ℓ), 1.0) && all(insupportof(d), xs) && 
                    (n == 0 || all(r -> isapprox(ℓ, [Dists.logpdf(r, x) for x in xs]; atol = 1e-6), (ref(n, w), distproxy(d))))
            end
        end
        check("$name mean and cov are the moments of its pmf", Data.Integers(0, 6), small) do n, w
            xs = compositions(n, length(w))
            all(variants(n, w)) do d
                p = [densityof(d, x) for x in xs]
                m = sum(p .* xs)
                isapprox(mean(d), m; atol = 1e-7) && isapprox(cov(d), sum(p .* [(x - m) * (x - m)' for x in xs]); atol = 1e-6)
            end
        end
        check("$name draws and support", Data.Integers(0, 40), small, seed, any_real) do n, w, s, x
            all(variants(n, w)) do d
                y = rand(Xoshiro(s), d)
                z = float.(y)
                z[1] = x
                sum(y) == n && insupportof(d, y) && isfinite(logdensityof(d, y)) && wrong_types_are_errors(d) && safe_density(d, z)
            end
        end
    end
    draw_law("Multinomial", Data.Integers(0, 100), small) do n, w, s
        p = min.(w ./ sum(w), 1.0)
        all(d -> all(i -> draws_follow(x -> x[i], d, Dists.Binomial(n, p[i]), Xoshiro(s)), eachindex(w)), families[1][2](n, w))
    end
    draw_law("DirichletMultinomial", Data.Integers(0, 100), vectors(positive(0.05, 20.0), 2, 4)) do n, w, s
        rest = sum(w) .- w
        all(families[2][2](n, w)) do d
            all(i -> draws_follow(x -> x[i], d, Dists.BetaBinomial(n, w[i], rest[i]), Xoshiro(s)), eachindex(w))
        end
    end
end

###############################################################################
covers!(:LKJCholesky)
@testset "LKJCholesky" begin
    variants(k, η) = (LKJCholesky(k, η), LKJCholesky(k = k, logη = log(η)))
    dim(k) = (k * (k - 1)) ÷ 2
    offdiag(C) = [C.L[i, j] for j in axes(C.L, 2) for i in (j + 1):size(C.L, 1)]
    check("matches Distributions.jl; transports and `as` are bijections", Data.Integers(2, 5), positive(0.3, 20.0), coords) do k, η, z
        q = dim(k)
        x = 0.4 .* z[1:q]
        all(variants(k, η)) do d
            C = TV.transform(as(d), x)
            getdof(d) == q && insupportof(d, C) &&
                all(r -> approx(logdensityof(d, C), Dists.logpdf(r, Cholesky(Matrix(C.L), 'L', 0)); atol = 1e-6), (Dists.LKJCholesky(k, η), distproxy(d))) &&
                bijection_laws(as(d), x; flat = offdiag) &&
                (f = transport_to(d, logistic_std^q); isapprox(inverse(f)(f(x)), x; rtol = 1e-4, atol = 1e-4))
        end
    end
    check("draws are correlation factors", Data.Integers(1, 6), positive(0.3, 20.0), seed) do k, η, s
        all(variants(k, η)) do d
            C = rand(Xoshiro(s), d)
            insupportof(d, C) && isfinite(logdensityof(d, C)) && diag(C.L * C.L') ≈ ones(k)
        end && wrong_types_are_errors(LKJCholesky(k, η))
    end
    draw_law("LKJCholesky", Data.Integers(2, 5), positive(0.3, 20.0)) do k, η, s
        b = η - 1 + k / 2
        all(variants(k, η)) do d
            all([(i, j) for j in 1:k for i in (j + 1):k]) do (i, j)
                draws_follow(C -> (1 + dot(view(C.L, i, :), view(C.L, j, :))) / 2, d, Dists.Beta(b, b), Xoshiro(s))
            end
        end
    end
end

###############################################################################
covers!(:Wishart, :InverseWishart)
# Draws need ν ≥ k: closer to ν = k - 1, Float64 cannot represent the near-singular matrices.
# For a vector `a`, `a' * X * a / (a' * S * a)` has the distribution `scaled(ν, k)`.
for (name, ref, scaled, variants) in (
    ("Wishart", Dists.Wishart, (ν, k) -> Dists.Chisq(ν),
        (ν, L) -> (Wishart(ν, spd(L * L')), Wishart(ν, chol(L * L')), Wishart(ν = ν, σ = L), Wishart(ν = ν, λ = inv(L)))),
    ("InverseWishart", Dists.InverseWishart, (ν, k) -> Dists.InverseGamma((ν - k + 1) / 2, 0.5),
        (ν, L) -> (InverseWishart(ν, spd(L * L')), InverseWishart(ν, chol(L * L')), InverseWishart(ν = ν, σ = L), InverseWishart(ν = ν, λ = inv(L)))),
)
    @testset "$name" begin
        excess = positive(0.05, 40.0)
        check("every parameterization matches Distributions.jl", excess, factor, vectors(unit, 10)) do δ, L, u
            k = size(L, 1)
            Q = tril_factor(k, u)
            X = spd(Q * Q')
            r = Dists.logpdf(ref(k - 1 + δ, spd(L * L')), X)
            all(variants(k - 1 + δ, L)) do d
                insupportof(d, X) && all(ℓ -> approx(ℓ, r; rtol = 1e-6, atol = 1e-6), (logdensityof(d, X), Dists.logpdf(distproxy(d), X)))
            end
        end
        check("Bartlett transport from iid StdLogistic", excess, factor, coords) do δ, L, z
            k = size(L, 1)
            q = (k * (k + 1)) ÷ 2
            all(variants(k + δ, L)) do d
                transport_laws(d, logistic_std^q, 0.7 .* z[1:q]; flat = vech, rtol = 1e-3, atol = 1e-3)
            end
        end
        check("draws are symmetric positive definite", excess, factor, seed) do δ, L, s
            all(variants(size(L, 1) + δ, L)) do d
                X = rand(Xoshiro(s), d)
                issymmetric(X) && insupportof(d, X) && isfinite(logdensityof(d, X))
            end
        end
        draw_law(name, excess, factor, coords) do δ, L, z, s
            k = size(L, 1)
            a = z[1:k] .+ 5
            all(variants(k + δ, L)) do d
                draws_follow(X -> a' * X * a / norm(L' * a)^2, d, scaled(k + δ, k), Xoshiro(s))
            end
        end
        check("mean matches Distributions.jl", excess, factor) do δ, L
            ν = size(L, 1) + 1 + δ
            all(d -> isapprox(mean(d), mean(ref(ν, spd(L * L'))); rtol = 1e-7), variants(ν, L))
        end
        check("indefinite, asymmetric and non-finite matrices are outside the support", factor, any_real) do L, x
            k = size(L, 1)
            X = Matrix(1.0I, k, k)
            X[1, end] = x
            all(variants(k + 1.5, L)) do d
                wrong_types_are_errors(d) && safe_density(d, X) && (k == 1 || abs(x) < 1e-3 || !insupportof(d, X)) &&
                    !insupportof(d, -Matrix(1.0I, k, k)) && !insupportof(d, Matrix(1.0I, k + 1, k + 1))
            end
        end
    end
end
check("Wishart and InverseWishart are inverses", positive(0.05, 40.0), factor, vectors(unit, 10)) do δ, L, u
    k = size(L, 1)
    Q = tril_factor(k, u)
    X = spd(Q * Q')
    ν = k - 1 + δ
    # |d(X⁻¹)/dX| = |X|^-(k+1)
    approx(logdensityof(InverseWishart(ν, spd(L * L')), spd(inv(X))) - (k + 1) * logdet(X),
        logdensityof(Wishart(ν, spd(inv(L * L'))), X); rtol = 1e-6, atol = 1e-6)
end
check("one-dimensional Wishart is Gamma, InverseWishart is InverseGamma", positive(0.05, 40.0), scale, scale) do ν, s, x
    approx(logdensityof(Wishart(ν, fill(s, 1, 1)), fill(x, 1, 1)), logdensityof(Gamma(ν / 2, 2s), x); atol = 1e-6) &&
        approx(logdensityof(InverseWishart(ν, fill(s, 1, 1)), fill(x, 1, 1)), logdensityof(InverseGamma(ν / 2, s / 2), x); atol = 1e-6)
end

###############################################################################
covers!(:NormalInvChiSq)
@testset "NormalInvChiSq" begin
    ps = params(μ = location, σ² = scale, κ = positive(0.1, 20.0), ν = positive(0.5, 40.0))
    build(p) = NormalInvChiSq(p.μ, p.σ², p.κ, p.ν)
    check("is ScaledInvChiSq on σ² times Normal on μ", ps, level, zscore) do p, u, z
        σ = sqrt(Dists.quantile(Dists.InverseGamma(p.ν / 2, p.ν * p.σ² / 2), u))
        μ = p.μ + z * σ / sqrt(p.κ)
        # the variate is (μ, σ), so the density of σ² picks up the Jacobian 2σ
        r = logdensityof(ScaledInvChiSq(p.ν, p.σ²), σ^2) + log(2σ) + logdensityof(Normal(p.μ, σ / sqrt(p.κ)), μ)
        approx(logdensityof(build(p), (; μ, σ)), r)
    end
    check("transport from iid Normal", ps, vectors(between(-3.0, 3.0), 2)) do p, z
        transport_laws(build(p), Normal()^2, z; flat = x -> [x.μ, x.σ])
    end
    draw_law("NormalInvChiSq", ps) do p, s
        d = build(p)
        draws_follow(x -> sqrt(p.κ) * (x.μ - p.μ) / x.σ, d, Dists.Normal(), Xoshiro(s)) &&
            draws_follow(x -> p.ν * p.σ² / x.σ^2, d, Dists.Chisq(p.ν), Xoshiro(s))
    end
    check("draws and support", ps, seed, any_real) do p, s, x
        d = build(p)
        y = rand(Xoshiro(s), d)
        insupportof(d, y) && isfinite(logdensityof(d, y)) &&
            wrong_types_are_errors(d, (WRONG_TYPES..., 1.0, (μ = 1.0,), (σ = 1.0, μ = 1.0), (μ = 1.0, σ = "a"))) &&
            safe_density(d, (μ = 0.0, σ = x)) && safe_density(d, (μ = x, σ = 1.0))
    end
end

###############################################################################
@testset "Constrained transforms" begin
    check("PSDMatrix, CorrCholesky and Ordered are bijections", Data.Integers(1, 5), coords) do k, z
        x = 0.5 .* z
        psd, corr, ord = MeasureTheory.PSDMatrix(k), MeasureTheory.CorrCholesky(k), MeasureTheory.Ordered(k)
        bijection_laws(psd, x[1:TV.dimension(psd)]; flat = vech) && issorted(TV.transform(ord, x[1:k])) &&
            bijection_laws(corr, x[1:TV.dimension(corr)]; flat = C -> [C.L[i, j] for j in 1:k for i in (j + 1):k]) &&
            bijection_laws(ord, x[1:k])
    end
end

# To first order in 1 / ν, the log-density exceeds that of MvNormal by (r⁴ - 2k r² + k (k - 2)) / (4ν) for r = |y|
check("MvStudentT approaches MvNormal as ν grows", positive(1e8, 1e20), vectors(reals, 1, 5)) do ν, y
    k, r2 = length(y), sum(abs2, y)
    normal = -(k * log(2π) + r2) / 2
    isapprox(logdensityof(MvStudentT(ν, zeros(k), 1.0), y), normal + (r2^2 - 2k * r2 + k * (k - 2)) / (4ν);
        atol = (1 + r2)^3 / ν^2 + 1e-12 * (1 + r2 / 10))
end
