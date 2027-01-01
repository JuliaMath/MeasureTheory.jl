# Two measures, statistics or affine transforms are equal if they are of the same kind and have equal parameters. By default
# they would be different if a parameter is another array with the same content, or another type of number.

const ComparedByValue = Union{
    MeasureFamily,
    _StdMvStudentT,
    IID,
    StickBreaking,
    StickBreakingIIDPredictive,
    AbstractProcess,
    MixtureProcess,
    AffineTransform,
    AffinePushfwd,
    SubspaceLebesgue,
    Convolution,
    MissingAtRandom,
    CensoredMeasure,
    OrderStatistic,
    Sorted,
    For,
    MarkovChain,
    InfiniteMarkovChain,
    Autoregressive,
    InfiniteIID,
    InfiniteGaussianProcess,
    AbstractSuffStat,
}

@inline _fields(x) = ntuple(i -> getfield(x, i), Val(fieldcount(typeof(x))))
@inline _same_kind(a, b) = constructorof(typeof(a)) === constructorof(typeof(b))

Base.:(==)(a::ComparedByValue, b::ComparedByValue) = _same_kind(a, b) && _fields(a) == _fields(b)
Base.isequal(a::ComparedByValue, b::ComparedByValue) = _same_kind(a, b) && isequal(_fields(a), _fields(b))
Base.hash(d::ComparedByValue, h::UInt) = hash(_fields(d), hash(constructorof(typeof(d)), h))
