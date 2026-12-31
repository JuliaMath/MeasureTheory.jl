# Every measure type exported by MeasureTheory needs properties: `covers!` it next to them.

@testset "Every exported measure has properties" begin
    exported = filter(names(MeasureTheory)) do name
        x = getglobal(MeasureTheory, name)
        x isa Type && x <: AbstractMeasure && parentmodule(x) === MeasureTheory && nameof(x) === name
    end
    @test setdiff(exported, COVERED) == Symbol[]
    # a renamed or removed measure must not leave a stale entry behind
    @test setdiff(COVERED, names(MeasureTheory)) == Set{Symbol}()
end

# A property test that cannot fail is worse than none, see `supposition_compat.jl`
@testset "A false property fails the suite" begin
    script = """
        using Test, Supposition
        include($(repr(joinpath(dirname(@__DIR__), "supposition_compat.jl"))))
        @testset "outer" begin
            @testset "inner" begin
                @check db = false isodd(Supposition.Data.Just(2))
            end
        end
    """
    out = IOBuffer()
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
    @test !success(pipeline(cmd; stdout = out, stderr = out))
    @test occursin("1 failed", String(take!(out)))
end
