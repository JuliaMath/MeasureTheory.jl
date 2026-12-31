# Property-based tests (Supposition.jl) for every measure and combinator exported by MeasureTheory.
#
#   properties/common.jl        generators, the `check` wrapper, numerical helpers
#   properties/univariate.jl    `Family` registry + laws every univariate family must satisfy
#   properties/multivariate.jl  vector- and matrix-variate families
#   properties/combinators.jl   decorators, products, pushforwards, sequential measures, convolutions
#   properties/nonparametric.jl partitions, stick breaking, sufficient statistics, projective processes
#   properties/constructors.jl  every form that the documentation names
#   properties/coverage.jl      fails if an exported measure type has no properties
#
# To add a univariate family, add one `Family` entry in `univariate.jl`; it then gets every law.
# Run a deeper soak with e.g. `MEASURETHEORY_PROPERTY_EXAMPLES=5000`.
module PropertyTests

using Test
using Random
using LinearAlgebra
using Supposition
using Supposition: Data
using MeasureTheory
using MeasureBase
using ForwardDiff
using StatsFuns: logit, normcdf, norminvcdf
import Distributions as Dists
import TransformVariables as TV

# This code is compiled once per measure type and hardly ever hot, so compile it quickly
Base.Experimental.@optlevel 0

include("supposition_compat.jl")

@testset "Property tests" begin
    include("properties/common.jl")
    include("properties/univariate.jl")
    include("properties/multivariate.jl")
    include("properties/combinators.jl")
    include("properties/nonparametric.jl")
    include("properties/constructors.jl")
    include("properties/coverage.jl")
end

end # module
