# Log-densities of arrays that aren't in the main memory. `JLArray` behaves like an array on a GPU: reading single elements
# is an error, and functions are compiled for the device.

using JLArrays: JLArrays, JLArray

@testset "Arrays on a device" begin
    JLArrays.allowscalar(false)
    scale = LowerTriangular([2.0 0.0 0.0; 1.0 1.0 0.0; -0.5 0.3 0.7])
    censored = censor(Gamma(2.0, 1.5), 0.5, 4.0)^3
    vectors = (
        Normal(1.0, 2.0)^3,
        censored,
        AffinePushfwd((μ = 1.0, σ = 2.0), StudentT(3.0))^3,
        AffinePushfwd((μ = [1.0, 2.0, 3.0],), Normal()^3),
        AffinePushfwd((σ = Diagonal([1.0, 2.0, 3.0]),), Normal()^3),
        AffinePushfwd((μ = [1.0, 2.0, 3.0], λ = scale), Normal()^3),
        MvNormal(μ = [1.0, 2.0, 3.0], σ = scale),
        Dirichlet([1.0, 2.0, 3.0]),
        Sorted(Normal(), 3),
        Sorted(Poisson(1.0), 3),
    )
    @testset "$d" for d in vectors
        on_device = MeasureBase.Adapt.adapt(JLArray, d)
        X = reduce(hcat, [rand(Xoshiro(i), d) for i in 1:4])
        x = X[:, 1]
        # Before Julia 1.11, MeasureBase's superpositions can't be compiled for a device
        VERSION < v"1.11" && d == censored && continue
        @test logdensityof(on_device, JLArray(x)) ≈ logdensityof(d, x)
        @test Array(logdensities(on_device, eachcol(JLArray(X)))) ≈ logdensities(d, eachcol(X))
    end

    # The same device kernel must compile the direct and large-count paths.
    for d in (Poisson(10_000.), Poisson(logλ = log(10_000.)))
        counts = [1, 9_999, 10_000, 10_001]
        @test Array(logdensities(d, JLArray(counts))) ≈ logdensityof.(Ref(d), counts)
    end
end
