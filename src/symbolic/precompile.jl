# Compile the machinery while the package is precompiled, by making plans for some common models.

using PrecompileTools: @compile_workload, @setup_workload

@setup_workload begin
    n, x, y, μ, σ, β = map(variable, (:n, :x, :y, :μ, :σ, :β))
    data = [0.5, -1.2, 0.3]
    function use(measure, given, parameters; values...)
        senv = StageEnv(model_args = Any[n, given...], conditioned = Any[y], eval_vars = collect(Any, parameters))
        plan = compile_measure_logdensity(measure, y, senv)
        values = NamedTuple(values)
        inputs, settings = values[(:n, keys(given)..., :y)], values[keys(parameters)]
        return bind_stages!(StagedRunner(plan); inputs...)(; settings...)
    end
    @compile_workload begin
        use(Normal(μ, σ)^n, (;), (; μ, σ); n = 3, y = data, μ = 0.1, σ = 1.2)
        use(IndexedProduct(1:n, @λ i -> Bernoulli(logitp = LinearAlgebra.dot(symview(x, i, :), β))), (; x), (; β);
            n = 3, x = [1.0 0.2; 1.0 -0.4; 1.0 1.1], y = [1, 0, 1], β = [0.3, -0.2])
        use(IndexedProduct(1:n, @λ i -> Normal(LinearAlgebra.dot(symview(x, i, :), β), σ)), (; x), (; β, σ);
            n = 3, x = [1.0 0.2; 1.0 -0.4; 1.0 1.1], y = data, β = [0.3, -0.2], σ = 1.2)
        simplify(marginal(Joint(Normal(μ, σ), @λ m -> Normal(m, 1.0)), 2))
    end
end
