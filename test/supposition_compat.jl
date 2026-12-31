# Supposition tells `Test` about its results only from Julia 1.11 on. Before that, `Test` ignores the outcome of a
# `@check` inside a `@testset`, so a false property is printed but does not fail the tests.
@static if VERSION < v"1.11" &&
           parentmodule(which(Test.record, Tuple{Test.DefaultTestSet,Supposition.SuppositionReport})) === Test
    function Test.record(::Test.DefaultTestSet, report::Supposition.SuppositionReport)
        (; ispass, isbroken) = Supposition.results(report)
        isbroken ? (@test_broken ispass) : (@test ispass)
    end
end
