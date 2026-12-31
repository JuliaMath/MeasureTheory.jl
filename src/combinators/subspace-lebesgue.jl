export SubspaceLebesgue

"""
    SubspaceLebesgue(par::NamedTuple)

Length on a line, or area on a plane, inside of a space with more dimensions, and the same for more dimensions than
two. The points are `σ * z + μ` for a matrix `σ` with more rows than columns.

This is the root measure of [`MvNormal`](@ref), [`MvStudentT`](@ref) and [`AffinePushfwd`](@ref) with such a `σ`. Two
of these with a different `μ` or `σ` aren't equal, but if they have the same points, they're the same measure for
[`logdensity_rel`](@ref).
"""
struct SubspaceLebesgue{N,T} <: AbstractMeasure
    par::NamedTuple{N,T}

    function SubspaceLebesgue(nt::NamedTuple)
        nt_norm = _normalize_affine_par(nt)
        new{keys(nt_norm),typeof(values(nt_norm))}(nt_norm)
    end
end

Base.@deprecate_binding OrthoLebesgue SubspaceLebesgue false

function Pretty.tile(d::SubspaceLebesgue)
    result = Pretty.literal("SubspaceLebesgue")
    result *= Pretty.literal(sprint(show, paramsof(d); context = :compact => true))
    result
end

function MeasureBase.Adapt.adapt_structure(to, d::SubspaceLebesgue)
    SubspaceLebesgue(MeasureBase.Adapt.adapt(to, paramsof(d)))
end

MeasureBase.paramsof(d::SubspaceLebesgue) = getfield(d, :par)

Base.getproperty(d::SubspaceLebesgue, s::Symbol) = getproperty(paramsof(d), s)
Base.propertynames(d::SubspaceLebesgue) = propertynames(paramsof(d))

MeasureBase.mspace_ndims(::Type{<:SubspaceLebesgue}) = 1
MeasureBase.mspace_flatsize(d::SubspaceLebesgue) = size(testvalue(d))
MeasureBase.mspace_elsize(d::SubspaceLebesgue) = MeasureBase.mspace_flatsize(d)
MeasureBase.getdof(d::SubspaceLebesgue) = rank(AffineTransform(paramsof(d)))
MeasureBase.fast_dof(d::SubspaceLebesgue{(:μ,)}) = length(d.μ)
MeasureBase.massof(::SubspaceLebesgue) = static(Inf)
MeasureBase.basemeasure_depth(::SubspaceLebesgue) = static(0)

MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ, :σ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ, :λ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ,)}) where {T} = MeasureBase.convert_realtype(T, d.μ)

MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:σ,)}) where {T} = zeros(T, size(d.σ, 1))
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:λ,)}) where {T} = zeros(T, size(d.λ, 2))

_affine_par_eltype(f::AffineTransform) = promote_type(map(eltype, values(paramsof(f)))...)

_affine_shift_norm(::AffineTransform) = 0.0
_affine_shift_norm(f::_WithShift) = norm(f.μ)

function _in_affine_image(f::AffineTransform, z, x::AbstractArray)
    y = f(z)
    return _is_rounding_error(norm(y .- x), norm(x), norm(y), _affine_shift_norm(f))
end
# The same for each column. This keeps the first dimension, except for a single vector.
_columns_in_affine_image(f::AffineTransform, z::AbstractVector, x::AbstractVector) = _in_affine_image(f, z, x)
function _columns_in_affine_image(f::AffineTransform, Z::AbstractArray, X::AbstractArray)
    Y = f(Z)
    norms(A) = sqrt.(sum(abs2, A; dims = 1))
    return _is_rounding_error.(norms(Y .- X), norms(X), norms(Y), _affine_shift_norm(f))
end
# The distance `Δ` isn't finite if `x` isn't
@inline _is_rounding_error(Δ, x, y, shift) = isfinite(Δ) && Δ ≤ sqrt(eps(typeof(Δ))) * max(oneunit(Δ), x, y, shift)

# The size of the image, or `nothing` if it's up to the parent
@inline function _affine_outsize(f::AffineTransform)
    size(f) === () && return nothing
    f isa _WithShift && f.μ isa AbstractArray && return size(f.μ)
    return (size(f, 1),)
end

@inline _has_size(x, sz::Dims) = x isa AbstractArray && size(x) == sz
@inline _has_size(x, ::Tuple{}) = x isa Number
@inline _has_size(x, sz) = x isa Union{Number,AbstractArray,Tuple,Missing}

function MeasureBase.insupportof(d::SubspaceLebesgue, x)
    f = AffineTransform(paramsof(d))
    _has_size(x, _affine_outsize(f)) || return false
    z = _affine_pullback(f, x)
    return _in_affine_image(f, z, x)
end

MeasureBase.basemeasure(d::SubspaceLebesgue) = d

MeasureBase.logdensity_def(::SubspaceLebesgue, x) = static(0.0)

function MeasureBase.batched_logdensity_def(d::SubspaceLebesgue, X::AbstractArray)
    (m,) = MeasureBase.mspace_flatsize(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    T = MeasureBase._logd_numtype(X)
    ndims(X) == 1 && return zero(T)
    return fill(zero(T), Base.tail(size(X)))
end

function MeasureBase.batched_logdensityof_impl(d::SubspaceLebesgue, X::AbstractArray)
    (m,) = MeasureBase.mspace_flatsize(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    f = AffineTransform(paramsof(d))
    Z = _affine_pullback(f, X)
    ins = _drop_first_dim(_columns_in_affine_image(f, Z, X))
    T = MeasureBase._logd_numtype(X)
    return ifelse.(ins, zero(T), T(-Inf))
end

function _same_affine_subspace(a::SubspaceLebesgue, b::SubspaceLebesgue)
    a == b && return true
    size(testvalue(a)) == size(testvalue(b)) || return false
    getdof(a) == getdof(b) || return false
    fa = AffineTransform(paramsof(a))
    fb = AffineTransform(paramsof(b))
    (na,) = supportdim(paramsof(a))
    T = float(promote_type(_affine_par_eltype(fa), _affine_par_eltype(fb)))
    z0 = zeros(T, na)
    insupportof(b, fa(z0)) || return false
    ej = zeros(T, na)
    for j in 1:na
        ej[j] = one(T)
        insupportof(b, fa(ej)) || return false
        ej[j] = zero(T)
    end
    return true
end

function MeasureBase.logdensity_rel_def(a::SubspaceLebesgue, b::SubspaceLebesgue, x)
    _same_affine_subspace(a, b) && return static(0.0)
    throw(
        ArgumentError(
            "SubspaceLebesgue measures live on distinct affine subspaces and are mutually singular",
        ),
    )
end

# With a square matrix, the subspace is the whole space
function MeasureBase.logdensity_rel_def(a::SubspaceLebesgue, b::MeasureBase.PowerMeasure{LebesgueBase}, x)
    size(testvalue(a)) == size(b) && getdof(a) == length(b) && return static(0.0)
    throw(ArgumentError("a `SubspaceLebesgue` with $(getdof(a)) dimensions and Lebesgue measure with $(length(b)) dimensions are mutually singular"))
end
MeasureBase.logdensity_rel_def(a::MeasureBase.PowerMeasure{LebesgueBase}, b::SubspaceLebesgue, x) =
    -MeasureBase.logdensity_rel_def(b, a, x)
