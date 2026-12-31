module MeasureLiftingTests

using Test
using MeasureTheory, MeasureTheory.Symbolic
import MeasureBase as MB
import TermInterface as TI

@testset "Products retain their coordinates and dependencies" begin
    x = variable(:x)
    a, b = Normal(x, 1.0), Normal(-x, 2.0)
    reference = logdensityof(Normal(2.0, 1.0), 0.5) + logdensityof(Normal(-2.0, 2.0), -1.0)
    for (factors, point, term) in (
        ((a, b), (0.5, -1.0), Product),
        ((left = a, right = b), (left = 0.5, right = -1.0), NamedProduct),
        ([a, b], [0.5, -1.0], IndexedProduct),
    )
        model = tosym(productmeasure(factors))
        @test model isa term
        @test freevars(model) == Set([x])
        @test logdensityof(materialize(model; x = 2.0), point) ≈ reference
    end
    concrete = productmeasure([Normal(1.0, 1.0), Normal(2.0, 1.0)])
    @test tosym(concrete) === concrete
end

@testset "Parameters and queries" begin
    s = variable(:s)
    normal = tosym(Normal(μ = 1.0, σ = s))
    @test normal == Dist(Normal, [kw(:σ, s), kw(:μ, 1.0)])
    @test endswith(repr(normal), "Normal(μ = 1.0, σ = $s)")
    @test all(k -> sortof(k) === SORT_POINT && !TI.isexpr(k.val), normal.kwargs)
    half = MB.Half(StudentT(ν = 3.0, σ = s))
    @test half isa HalfTerm
    @test logdensityof(materialize(half; s = 2.0), 0.5) ≈ logdensityof(MB.Half(StudentT(ν = 3.0, σ = 2.0)), 0.5)
    pair = NamedProduct((a = normal, b = half))
    @test startswith(repr(pair), "NamedProduct(a = $normal, b = ")
    @test sortof(Disintegrate(pair, :a)) === SORT_KERNEL
    @test all(q -> sortof(q) === SORT_QUERY, (Mass(pair), LogMass(pair), NormalizeAndMass(pair)))
    @test sortof(LogDensity(normal, 0.5)) === SORT_POINT
    @test sortof(LogDensityRel(normal, LebesgueTerm(), 0.5)) === SORT_POINT
    @test !TI.isexpr(ZeroMeasure())
    @test !is_finite_domain(MB.ℝ) && !is_finite_domain(CountingTerm())
    @test is_finite_domain(CountingTerm(MB.BoundedInts(-1, 1)))
end

struct Wrapped <: MB.AbstractMeasure
    payload::Vector{Any}
end

@testset "Unsupported measures cannot hide symbolic parameters" begin
    data = Vector{Any}(undef, 3)
    model = Wrapped(data)
    data[1] = [1.0, 2.0]
    @test tosym(model) === model
    data[2] = data
    @test tosym(model) === model
    data[3] = variable(:s)
    @test_throws ArgumentError tosym(model)
end

end # module
