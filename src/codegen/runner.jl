# Running a plan: bind data, then evaluate for many parameters.

struct BindingInfo
    reason::Symbol
    failed_stage::Union{Nothing,Stage}
    recomputed_from::Int
end

"""
    BoundStagedCallable

A plan with data, as returned by [`bind_stages!`](@ref). Call it with the parameters as keyword
arguments, or with a `Dict` from variables to values. Any number of tasks can call it at the same
time.

It uses the arrays that it was bound to, without a copy. After changing one of them, bind the
plan again.
"""
struct BoundStagedCallable{T,Names,Accepted,IsDensity,F,V<:NamedTuple,D<:Tuple,G}
    plan::StagedPlan
    variables::Dict{Symbol,Variable}
    fast::F             # `nothing` if only the definition can be used
    frozen_env::V
    data::D
    fallback::G
    binding::BindingInfo
end

Base.show(io::IO, ::BoundStagedCallable{T,Names}) where {T,Names} =
    print(io, "BoundStagedCallable(; ", join(Names, ", "), ")")

"""
    has_summaries(b::BoundStagedCallable) -> Bool

Whether `b` evaluates from the summaries of its data. If not, it evaluates the definition as
written: the plan isn't optimized, or a check on the data failed, for example because a value
is outside the support.
"""
has_summaries(b::BoundStagedCallable) = b.fast !== nothing

"""
    prepared_values(b::BoundStagedCallable) -> Vector{Pair{Variable,Any}}

The values that `b` computed from its data and evaluates from, each with its variable. Empty if
[`has_summaries`](@ref)`(b)` is false. A value may be an input itself, if the evaluation still
needs it.
"""
prepared_values(b::BoundStagedCallable) =
    has_summaries(b) ? Pair{Variable,Any}[v => x for (v, x) in zip(b.plan.evaluate.arguments[1], b.frozen_env)] :
    Pair{Variable,Any}[]

function (b::BoundStagedCallable{T,Names,Accepted})(; parameters...) where {T,Names,Accepted}
    given = values(parameters)
    return _evaluate(b, _select(given, Val(Names), Val(Accepted)))
end
function (b::BoundStagedCallable)(env::AbstractDict{Variable,<:Any}; kwargs...)
    given = _by_variable(b.variables, env, kwargs)
    return b(; (var_name(v) => x for (v, x) in given)...)
end

# The parameters by position. It is an error to give one that the plan doesn't know.
@inline function _select(given::NamedTuple{K}, ::Val{Names}, ::Val{Accepted}) where {K,Names,Accepted}
    K === Names && return values(given)
    _check_names(Val(K), Val(Names), Val(Accepted))
    return map(k -> getfield(given, k), Names)
end
@generated function _check_names(::Val{K}, ::Val{Names}, ::Val{Accepted}) where {K,Names,Accepted}
    unknown, missing_names = setdiff(K, Accepted), setdiff(Names, K)
    isempty(unknown) || return :(throw(ArgumentError($("Unknown variable `$(first(unknown))`"))))
    isempty(missing_names) || return :(throw(ArgumentError($("No value for variable `$(first(missing_names))`"))))
    return nothing
end

# A log-density has the precision of its inputs. Other terms may return a
# predicate, an integer, or a collection with its own element types.
is_logdensity(_) = false

@inline function _evaluate(
    b::BoundStagedCallable{T,Names,Accepted,IsDensity}, parameters::Tuple, report = Val(false),
) where {T,Names,Accepted,IsDensity}
    P = result_type(T, parameters...)
    if b.fast === nothing
        reason = b.binding.reason
    elseif !fits_double(P)
        reason = :precision
    else
        value = b.fast(values(b.frozen_env), parameters)
        x = IsDensity ? _as(P, value) : value
        usable(x) && return _evaluated(report, x, :optimized)
        reason = :unusable_result
    end
    result = IsDensity ? _evaluate_definition(P, b, parameters) : b.fallback(b.data, parameters)
    return _evaluated(report, result, reason)
end
@inline _evaluated(::Val{false}, x, _) = x
_evaluated(::Val{true}, value, reason) = (; value, path = reason === :optimized ? :optimized : :definition, reason)

_as(::Type{T}, x) where {T} = convert(T, x)::T
_as(::Type{Any}, x) = x

# The log-density has a known result type, so its fallback can stay lazy.
@noinline function _evaluate_definition(::Type{R}, b, parameters) where {R}
    f = Base.inferencebarrier(compiled(b.plan.define))
    return _as(R, f(b.data, parameters))
end

###############################################################################
# Binding data

"The result of a stage: the fingerprint of its input, all values known after it, and whether all checks passed"
struct CachedStage
    fingerprint::Union{UInt,Nothing}
    env::Dict{Variable,Any}
    reason::Symbol
end

"""
    StagedRunner(plan::StagedPlan)

Runs a plan. `bind_stages!(runner; data...)` computes the summaries of the data, reusing those
from the last time if their input hasn't changed, and returns a function of the parameters.
`runner(; everything...)` does both.

Tasks can share a runner, but only one at a time can bind data to it. If each has its own data, it's
faster to give each a runner of its own. They can share the plan.
"""
struct StagedRunner
    plan::StagedPlan
    variables::Dict{Symbol,Variable}
    precision::Type                 # of the literals in the definition
    captures::Vector{Any}           # values held by the plan that may change between bindings
    lock::ReentrantLock             # for what follows
    stages::Vector{CachedStage}     # one for each stage of `plan.preparation` that is up to date
    computations::Vector{Int}       # how often each stage was computed
end

function StagedRunner(plan::StagedPlan)
    variables = Dict{Symbol,Variable}()
    for v in union(ordered_freevars(plan.definition), keys(plan.senv.stages))
        get!(variables, var_name(v), v) == v ||
            throw(ArgumentError("Two variables have the name `$(var_name(v))`, so it can't be used to give a value"))
    end
    computations = zeros(Int, length(plan.preparation))
    captures = Any[]
    for stage in plan.preparation
        foreach(t -> _captures!(captures, t), stage.checks)
        foreach(b -> _captures!(captures, last(b)), stage.bindings)
    end
    return StagedRunner(plan, variables, literal_precision(plan.definition), captures, ReentrantLock(), CachedStage[], computations)
end

# A model can close over an array instead of taking it as an argument.
# Collect the literals once and fingerprint them together with the inputs.
function _captures!(out, t::SymTerm)
    if t isa OpaqueMap
        _captures!(out, t.f)
    elseif TI.isexpr(t)
        t isa SymCall && _captures!(out, t.op)
        foreach(a -> _captures!(out, a), TI.arguments(t))
    end
end
_captures!(out, a::CapturedLiteral) = _captures!(out, a.value)
_captures!(out, xs::Union{Tuple,NamedTuple}) = foreach(x -> _captures!(out, x), xs)
function _captures!(out, x)
    isbits(x) || x isa Union{Symbol,Type,AbstractString} || any(y -> y === x, out) || push!(out, x)
end

Base.show(io::IO, r::StagedRunner) = print(io, "StagedRunner(", r.plan, ")")

"""
    preparation_counts(runner::StagedRunner) -> Vector{Int}

How often each stage of the plan's preparation has been computed, in order. A stage is
computed again only when its input or an earlier stage has changed, so this shows which
summaries [`bind_stages!`](@ref) reused.
"""
preparation_counts(r::StagedRunner) = @lock r.lock copy(r.computations)

literal_precision(x) = precision(x)
literal_precision(::Variable) = Union{}
# The precision of a captured value in an opaque function isn't known.
literal_precision(::OpaqueMap) = Any
# A monoid says how to combine values, and has none of its own. If the precision were
# unknown, the result type of an evaluation couldn't be inferred, and would be boxed.
literal_precision(::AbstractMonoid) = Union{}
literal_precision(t::SymTerm) = literal_precision(Tuple(TI.arguments(t)))
literal_precision(xs::Tuple) = mapreduce(literal_precision, promote_type, xs; init = Union{})

"""
    bind_stages!(runner::StagedRunner, env = Dict{Variable,Any}(); kwargs...) -> BoundStagedCallable

Bind the data, given by variable in `env` or by name, and compute its summaries. Data of a
shape or type for which the log-density is an error is an error here already.
"""
function bind_stages!(runner::StagedRunner, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    plan, given = runner.plan, _by_variable(runner.variables, env, kwargs)
    known, binding = @lock runner.lock _prepare!(runner, given)
    inputs, parameters = plan.define.arguments
    data = Tuple(_lookup(given, v) for v in inputs)
    names = Tuple(map(var_name, parameters))
    accepted = Tuple(name for (name, v) in runner.variables if is_parameter(plan.senv, v))
    frozen = known === nothing ? Variable[] : plan.evaluate.arguments[1]
    frozen_env = NamedTuple{Tuple(Symbol(var_name(v), :_, k) for (k, v) in enumerate(frozen))}(
        Tuple(known[v] for v in frozen),
    )
    T = promote_type(runner.precision, map(precision, data)...)
    fast = known === nothing ? nothing : compiled(plan.evaluate)
    density = is_logdensity(plan.definition)
    # Other expressions need inference to see both paths. Hiding the definition
    # behind an inference barrier would box even a successful scalar result.
    fallback = density ? nothing : compiled(plan.define)
    return BoundStagedCallable{T,names,accepted,density,typeof(fast),typeof(frozen_env),typeof(data),typeof(fallback)}(
        plan, runner.variables, fast, frozen_env, data, fallback, binding,
    )
end

function (runner::StagedRunner)(env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    given = _by_variable(runner.variables, env, kwargs)
    is_given_last((v, _)) = is_parameter(runner.plan.senv, v)
    return bind_stages!(runner, filter(!is_given_last, given))(filter(is_given_last, given))
end

# The values in `env` and `kwargs`, each for one of the `variables`
function _by_variable(variables, env, kwargs)
    given = Dict{Variable,Any}()
    for (v, x) in env
        get(variables, var_name(v), nothing) == v ||
            throw(ArgumentError("The model doesn't have this variable `$(var_name(v))`"))
        given[v] = x
    end
    for (name, x) in kwargs
        v = get(() -> throw(ArgumentError("Unknown variable `$name`")), variables, name)
        haskey(given, v) && throw(ArgumentError("Two values for variable `$name`"))
        given[v] = x
    end
    return given
end

"""
The values known before the evaluation (or `nothing`) and the decision made for this binding.
A stage is computed again if its input or an earlier stage has changed.
"""
function _prepare!(runner::StagedRunner, given)
    (; plan, stages) = runner
    env = Dict{Variable,Any}()
    reason = is_optimized(plan) ? :ready : :disabled
    failed = nothing
    recomputed_from = length(plan.preparation) + 1
    for (k, s) in enumerate(plan.preparation)
        input = filter(((v, _),) -> _input_stage(plan, v) == k, given)
        seen = fingerprint(input)
        if k == 1 && seen !== nothing
            seen = _fingerprint_each(runner.captures, seen)
        end
        if k > length(stages) || seen === nothing || seen != stages[k].fingerprint
            # First, so that nothing is left of these stages if there is an error
            resize!(stages, k - 1)
            recomputed_from = min(recomputed_from, k)
            env = merge(env, input)
            reason === :ready && (reason = _run_stage!(env, s))
            push!(stages, CachedStage(seen, env, reason))
            runner.computations[k] += 1
        end
        (; env, reason) = stages[k]
        reason !== :ready && failed === nothing && (failed = s.stage)
    end
    info = BindingInfo(reason, failed, recomputed_from)
    reason === :ready && return env, info
    _throw_data_error(plan, env)
    return nothing, info
end

# The number of the first stage at which `v` is known, or `nothing` for a parameter
_input_stage(plan, v) = findfirst(s -> stageof(plan.senv, v) <= s.stage, plan.preparation)

function fingerprint(env::Dict{Variable,Any})
    h = 0x5374674650 % UInt
    for v in sort!(collect(keys(env)); by = var_id)
        h = fingerprint(env[v], hash(var_id(v), h))
        h === nothing && return nothing
    end
    return h
end

# Add the values of a stage to `env`. Record why summaries cannot be used. They can't if
# computing them throws: the definition decides whether that is an error for the parameters at
# hand, since it may never use the value.
function _run_stage!(env, s::StagePlan)
    input = Any[_lookup(env, v) for v in s.compute.arguments]
    try
        for check in s.checks
            _eval(check, env) && continue
            return check isa SymCall && check.op === is_nonempty ? :empty_domain : :check_failed
        end
        foreach(((v, _), x) -> env[v] = x, s.bindings, compiled(s.compute)(input...))
        return all(v -> env[v], s.flags) ? :ready : :summary_rejected
    catch e
        e isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
        return :preparation_error
    end
end

"""
    data_error(check, args...) -> Union{Nothing,Exception}

The error to throw when data is bound for which `check(args...)` is false, if the log-density
is an error for such data whatever the parameters are.
"""
data_error(_, _...) = nothing

function _throw_data_error(plan, env)
    for s in plan.preparation, check in s.checks
        check isa SymCall && all(v -> haskey(env, v), ordered_freevars(check)) || continue
        args = Any[_eval(a, env) for a in check.args]
        e = data_error(check.op, args...)
        e === nothing || check.op(args...) || throw(e)
    end
    return nothing
end
