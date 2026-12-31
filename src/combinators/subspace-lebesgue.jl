export SubspaceLebesgue

"""
    SubspaceLebesgue(par::NamedTuple)

Length on a line, or area on a plane, inside of a space with more dimensions, and the same for more dimensions than
two. The points are `σ * z + μ` for a matrix `σ` with more rows than columns.

This is the root measure of [`MvNormal`](@ref), [`MvStudentT`](@ref) and [`AffinePushfwd`](@ref) with such a `σ`. Two
of these are equal if they have the same points, even if `μ` and `σ` are different.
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

Base.:(==)(a::SubspaceLebesgue, b::SubspaceLebesgue) = getfield(a, :par) == getfield(b, :par)
function Base.isequal(a::SubspaceLebesgue, b::SubspaceLebesgue)
    isequal(getfield(a, :par), getfield(b, :par))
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
    all(isfinite, x) || return false
    y = f(z)
    T = float(promote_type(eltype(x), eltype(y), _affine_par_eltype(f)))
    R = float(MeasureBase._logd_realtype(T))
    scale = max(one(R), R(norm(x)), R(_affine_shift_norm(f)))
    rtol = sqrt(eps(R))
    return isapprox(y, x; rtol = rtol, atol = rtol * scale)
end

@inline _batched_in_affine_image(f::AffineTransform, z::AbstractVector, x::AbstractVector) =
    _in_affine_image(f, z, x)
function _batched_in_affine_image(f::AffineTransform, Z::AbstractArray, Y::AbstractArray)
    Z2 = _mv_as_columns(Z)
    Y2 = _mv_as_columns(Y)
    Y_hat = f(Z2)
    T = float(promote_type(eltype(Y2), eltype(Y_hat), _affine_par_eltype(f)))
    R = float(MeasureBase._logd_realtype(T))
    rtol = sqrt(eps(R))
    shift_norm = R(_affine_shift_norm(f))
    y_norms = sqrt.(sum(abs2, Y2; dims = 1))
    yhat_norms = sqrt.(sum(abs2, Y_hat; dims = 1))
    err_norms = sqrt.(sum(abs2, Y_hat .- Y2; dims = 1))
    atol = rtol .* max.(one(R), y_norms, shift_norm)
    tol = max.(atol, rtol .* max.(yhat_norms, y_norms))
    ins2 = all(isfinite, Y2; dims = 1) .& (err_norms .<= tol)
    return reshape(ins2, Base.tail(size(Y)))
end

# The size of the image, or `nothing` if it's up to the parent
@inline function _affine_outsize(f::AffineTransform)
    size(f) === () && return nothing
    f isa _WithShift && f.μ isa AbstractArray && return size(f.μ)
    return (size(f, 1),)
end

@inline _has_size(x, sz::Dims) = x isa AbstractArray && size(x) == sz
@inline _has_size(x, ::Tuple{}) = x isa Number
@inline _has_size(x, sz) = x isa Union{Number,AbstractArray}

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
    ins = _batched_in_affine_image(f, Z, X)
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

function MeasureBase.logdensity_rel_def(
    a::SubspaceLebesgue,
    b::MeasureBase.PowerMeasure{L},
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(testvalue(a)) == size(b) && getdof(a) == length(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "SubspaceLebesgue subspace of dimension $(getdof(a)) is mutually singular with $(length(b))-dimensional Lebesgue measure",
        ),
    )
end

function MeasureBase.logdensity_rel_def(
    a::MeasureBase.PowerMeasure{L},
    b::SubspaceLebesgue,
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(a) == size(testvalue(b)) && length(a) == getdof(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "$(length(a))-dimensional Lebesgue measure is mutually singular with SubspaceLebesgue subspace of dimension $(getdof(b))",
        ),
    )
end
