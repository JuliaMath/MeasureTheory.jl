"""
    IfElse.ifelse(b::Bernoulli, t::AbstractMeasure, f::AbstractMeasure)

Construct the two-component mixture weighting `t` by `P(b == true)` and `f` by
`P(b == false)`. Delegates density and reference-measure semantics to a
`MeasureBase.SuperpositionMeasure` (`MeasureJoin` root), supporting continuous,
discrete, and mixed continuous-atomic branches.
"""
struct IfElseMeasure{B,T,F} <: AbstractMeasure
    b::B
    t::T
    f::F
end

@inline function MeasureBase.mspace_flatsize(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    st = MeasureBase.mspace_flatsize(T)
    sf = MeasureBase.mspace_flatsize(F)
    st isa Tuple && st === sf ? st : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.mspace_ndims(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    nt = MeasureBase.mspace_ndims(T)
    nf = MeasureBase.mspace_ndims(F)
    nt isa Integer && nt === nf ? nt : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.stream_ndims(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    nt = MeasureBase.stream_ndims(T)
    nf = MeasureBase.stream_ndims(F)
    nt isa Integer && nt === nf ? nt : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.mspace_flatsize(d::IfElseMeasure)
    st = MeasureBase.mspace_flatsize(d.t)
    sf = MeasureBase.mspace_flatsize(d.f)
    st isa Tuple && st == sf ? st : MeasureBase.NoMSpaceElementSize{typeof(d)}()
end

@inline function MeasureBase.mspace_elsize(d::IfElseMeasure)
    st = MeasureBase.mspace_elsize(d.t)
    sf = MeasureBase.mspace_elsize(d.f)
    st isa Tuple && st == sf ? st : MeasureBase.NoMSpaceElementSize{typeof(d)}()
end

@inline function MeasureBase.proxy(d::IfElseMeasure)
    weightedmeasure(logdensity_def(d.b, true), d.t) +
    weightedmeasure(logdensity_def(d.b, false), d.f)
end

@useproxy IfElseMeasure

@inline function Base.rand(rng::AbstractRNG, ::Type{T}, m::IfElseMeasure) where {T}
    rand(rng, T, m.b) ? rand(rng, T, m.t) : rand(rng, T, m.f)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, m::IfElseMeasure)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, m))
end

IfElse.ifelse(b::Bernoulli, t::AbstractMeasure, f::AbstractMeasure) = IfElseMeasure(b, t, f)
