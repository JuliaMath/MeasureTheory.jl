module GaussianBlockTests

using Test, LinearAlgebra, ForwardDiff
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, saturate!, addexpr!, in_same_class
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

const m = [0.3, -0.2]
const L = [1.2 0.; -0.4 0.8]
const P = L * L'
const A = [1. 2.; -0.7 0.4; 0.5 0.]
const b = [-0.2, 0.7, 0.3]
const R = [0.3 0. 0.; -0.2 1.0 0.; 0.2 0. 1.2]
const V = R * R'
const obs = [0.4, 1.1, -0.5]
const marginal_mean = A*m + b
const marginal_cov = A*P*A' + V
const reference = MvNormal(; μ = marginal_mean, Σ = marginal_cov)
const gain = (P*A') / marginal_cov
const conditional = MvNormal(; μ = m + gain*(obs - marginal_mean), Σ = P - gain*A*P)

@testset "Affine vector maps lift through ordinary Julia arithmetic" begin
    x = variable(:x)
    @test materialize(A*x + b; x = m) ≈ marginal_mean
    @test materialize(b - A*x; x = m) ≈ b - A*m
    @test materialize(m + x; x = m) ≈ 2m
end

@testset "An observed transition can use a prior exposed during saturation" begin
    prior = SymBind(MvNormal(m, 1.), @λ(x -> MvNormal(x, 0.5)))
    raw = condition_measure(Joint(prior, @λ(x -> MvNormal(x, 0.5))), 2, m)
    normalized = simplify(normalize_measure(raw))
    @test normalized isa Dist
    post = materialize(normalized)
    @test logdensityof(post, m) ≈ logdensityof(MvNormal(m, sqrt(1.25/6)), m)
    @test materialize(simplify(LogMass(raw))) ≈ logdensityof(MvNormal(m, sqrt(1.5)), m)
    for (prior, k, target) in (
        (SymBind(Normal(), @λ(z -> Normal(z, 1.))), @λ(x -> Normal(x, 1.)), Normal(2/3, sqrt(2/3))),
        (SymBind(DiracTerm(0.5), @λ(z -> Beta(2., 3.))), @λ(x -> Binomial(3, x)), Beta(3., 5.)),
    )
        observed = condition_measure(Joint(prior, k), 2, 1)
        answer = simplify(normalize_measure(observed))
        @test answer isa Dist
        @test logdensityof(materialize(answer), 0.3) ≈ logdensityof(target, 0.3)
    end
    # The observation itself must be constant in the latent variable.
    diagonal = LogWeight(@λ(x -> LogDensity(Normal(x, 1.), x)), Normal())
    @test simplify(normalize_measure(diagonal)) isa Normalize
end

@testset "Full-rank Gaussian conditioning" begin
    for prior in (MvNormal(m, L), MvNormal(; μ = m, Σ = P), MvNormal(; μ = m, Σ = cholesky(Symmetric(P))),
                  MvNormal(; μ = m, λ = L \ I), MvNormal(; μ = m, Λ = Symmetric(P \ I)))
        k = @λ x -> MvNormal(A*x + b, R)
        bind = SymBind(prior, k)
        pred = densityplan(bind)
        @test pred isa Dist
        @test alphaequiv(samplingplan(bind; collapse = false), bind)
        @test logdensityof(materialize(pred), obs) ≈ logdensityof(reference, obs)
        @test logdensityof(materialize(simplify(marginal(Joint(prior, k), 2))), obs) ≈ logdensityof(reference, obs)
        raw = condition_measure(Joint(prior, k), 2, obs)
        post = materialize(simplify(normalize_measure(raw)))
        logZ = materialize(simplify(LogMass(raw)))
        @test logZ ≈ logdensityof(reference, obs)
        for point in (m, [1., -0.7], [0., 0.])
            @test logdensityof(post, point) ≈ logdensityof(conditional, point)
            @test logdensityof(post, point) + logZ ≈ logdensityof(prior, point) + logdensityof(MvNormal(A*point + b, R), obs)
        end
    end
end

@testset "A staged multivariate marginal and its gradient" begin
    x, y, H, C, u, q = variable.((:x, :y, :H, :C, :u, :q))
    k = @λ t -> MvNormal(; μ = H*t + b, Σ = C)
    bind = SymBind(MvNormal(u, L), k)
    pred = densityplan(bind)
    @test pred isa Dist
    g = SC.term_graph(bind)
    report = saturate!(g, S.assemble_egraph_theory(), SaturationParams(timeout = 16, timer = false))
    @test report.reason === :saturated
    @test in_same_class(g, g.root, addexpr!(g, pred))
    @test freevars(pred) == Set([H, C, u])
    env = StageEnv(model_args = [H, C], conditioned = [y], eval_vars = [u])
    for optimize in (true, false)
        plan = compile_measure_logdensity(bind, y, env; optimize)
        run = bind_stages!(StagedRunner(plan); H = A, C = V, y = obs)
        score = v -> run(; u = v)
        @test score(m) ≈ logdensityof(reference, obs)
        @test ForwardDiff.gradient(score, m) ≈ A' * (marginal_cov \ (obs - marginal_mean))
    end
    # Changing the noise differentiates through the factorization itself.
    bind = SymBind(MvNormal(m, L), @λ(t -> MvNormal(A*t + b, q)))
    run = bind_stages!(StagedRunner(compile_measure_logdensity(bind, y)))
    f(q) = run(; y = obs, q)
    ref(q) = logdensityof(MvNormal(; μ = marginal_mean, Σ = A*P*A' + q^2*I), obs)
    @test f(0.7) ≈ ref(0.7)
    @test ForwardDiff.derivative(f, 0.7) ≈ (ref(0.70001) - ref(0.69999)) / 0.00002 rtol = 1e-6
end

@testset "A single projection and successive Gaussian observations" begin
    prior = MvNormal(m, L)
    w = [1., -0.4]
    k = @λ x -> Normal(dot(w, x) + 0.1, 0.3)
    j, y = Joint(prior, k), 0.2
    expected = Normal(dot(w, m) + 0.1, hypot(norm(L' * w), 0.3))
    raw = condition_measure(j, 2, y)
    @test logdensityof(materialize(simplify(SymBind(prior, k))), y) ≈ logdensityof(expected, y)
    @test materialize(simplify(LogMass(raw))) ≈ logdensityof(expected, y)
    x = [0.5, -0.3]
    post = materialize(simplify(normalize_measure(raw)))
    @test logdensityof(post, x) + logdensityof(expected, y) ≈
        logdensityof(prior, x) + logdensityof(Normal(dot(w, x) + 0.1, 0.3), y)
    chain = SymBind(SymBind(prior, @λ(t -> MvNormal(t, 0.2))), @λ(t -> MvNormal(t, 0.3)))
    @test logdensityof(materialize(simplify(chain)), x) ≈ logdensityof(MvNormal(; μ = m, Σ = P + 0.13I), x)
    # The inner factorized normal has a larger syntax tree than its original
    # bind. It must still match the next conjugacy rule in the same graph.
    g = SC.term_graph(chain)
    saturate!(g, S.assemble_egraph_theory(), SaturationParams(timeout = 16, timer = false))
    one_step = simplify(SymBind(simplify(chain.base), chain.kernel))
    @test one_step isa Dist
    @test in_same_class(g, g.root, addexpr!(g, one_step))
    last = SymBind(chain, @λ(t -> Normal(dot(w, t), 0.1)))
    target = Normal(dot(w, m), sqrt(dot(w, (P + 0.13I)*w) + 0.01))
    @test logdensityof(materialize(simplify(last)), y) ≈ logdensityof(target, y)
end

@testset "Shape, rank and dependence guards" begin
    prior = MvNormal(σ = L)
    x = variable(:x)
    @test simplify(SymBind(prior, @λ(t -> MvNormal(t, exp(dot(m, t)))))) isa SymBind
    @test simplify(SymBind(prior, @λ(t -> MvNormal(t * dot(m, t), 1.)))) isa SymBind
    @test simplify(SymBind(MvNormal(m, reshape(m, 2, 1)), @λ(t -> MvNormal(t, 1.)))) isa SymBind
    @test simplify(SymBind(prior, @λ(t -> MvNormal(t, zeros(2, 2))))) isa SymBind
    @test simplify(SymBind(prior, @λ(t -> MvNormal(t, zeros(3, 2))))) isa SymBind
    factor = variable(:factor)
    dynamic = simplify(SymBind(prior, @λ(t -> MvNormal(t, factor))))
    other = simplify(SymBind(MvNormal(m, factor), @λ(t -> MvNormal(t, 1.))))
    for bad in (zeros(2, 2), ones(2, 2), [Inf 0.; 0. 1.], 0., -1., Inf)
        @test_throws ArgumentError materialize(dynamic; factor = bad)
        @test_throws ArgumentError materialize(other; factor = bad)
    end
    @test_throws DimensionMismatch materialize(dynamic; factor = zeros(3, 2))
    @test logdensityof(materialize(dynamic; factor = L), m) ≈ logdensityof(MvNormal(; Σ = 2P), m)
    @test logdensityof(materialize(simplify(SymBind(prior, @λ(t -> MvNormal(t, 1.))))), m) ≈
        logdensityof(MvNormal(; Σ = P + I), m)
    for s in (1e-120, 1e120)
        j = Joint(MvNormal(zeros(2), s), @λ(t -> MvNormal(t, s)))
        post = materialize(simplify(normalize_measure(condition_measure(j, 2, zeros(2)))))
        @test post.σ * post.σ' ≈ (s^2 / 2) * Matrix(I, 2, 2)
    end
    # The noise-to-prior ratio underflows even though each desired
    # diagonal entry of the posterior root is representable.
    j = Joint(MvNormal(zeros(2), 1e200), @λ(t -> MvNormal(t, 1e-200)))
    post = materialize(simplify(normalize_measure(condition_measure(j, 2, m))))
    @test abs.(diag(post.σ)) ≈ fill(1e-200, 2)
    @test post.μ ≈ m
end

end # module
