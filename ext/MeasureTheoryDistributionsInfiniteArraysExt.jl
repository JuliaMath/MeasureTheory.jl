module MeasureTheoryDistributionsInfiniteArraysExt

using Distributions: Distributions
using InfiniteArrays: InfiniteCardinal
using MeasureTheory: MeasureTheory, iid

MeasureTheory.iid(μ::Distributions.Distribution, ::InfiniteCardinal{0}) = iid(μ)

end # module MeasureTheoryDistributionsInfiniteArraysExt
