# Running a plan: bind data, then evaluate for many parameters.

"""
    BoundStagedCallable

A plan with data, as returned by [`bind_stages!`](@ref). Call it with the parameters as keyword
arguments, or with a `Dict` from variables to values.

It uses the arrays that it was bound to, without a copy. After changing one of them, bind the
plan again.
"""
struct BoundStagedCallable{T,Names,Accepted,F,V<:NamedTuple,D<:Tuple}
    plan::StagedPlan
    fast::F
    frozen_env::V
    data::D
    summarized::Bool    # otherwise only the definition can be used
end

Base.show(io::IO, ::BoundStagedCallable{T,Names}) where {T,Names} =
    print(io, "BoundStagedCallable(; ", join(Names, ", "), ")")

function (b::BoundStagedCallable{T,Names,Accepted})(; parameters...) where {T,Names,Accepted}
    given = values(parameters)
    return _evaluate(b, _select(given, Val(Names), Val(Accepted)))
end
function (b::BoundStagedCallable)(env::AbstractDict{Variable,<:Any}; kwargs...)
    return b(; (var_name(v) => x for (v, x) in env)..., kwargs...)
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

@inline function _evaluate(b::BoundStagedCallable{T}, parameters::Tuple) where {T}
    R = result_type(T, parameters...)
    if b.summarized
        x = _as(R, b.fast(values(b.frozen_env), parameters))
        usable(x) && return x
    end
    return _evaluate_definition(R, b, parameters)
end

_as(::Type{T}, x) where {T} = convert(T, x)::T
_as(::Type{Any}, x) = x

# Rarely needed, so it is only compiled when it is, and not looked into for the fast path
@noinline function _evaluate_definition(::Type{R}, b, parameters) where {R}
    f = Base.inferencebarrier(compiled(b.plan.functions.definition))
    return _as(R, f(b.data, parameters))
end

###############################################################################
# Binding data

"The values known after a stage, whether all its checks passed, and the fingerprint of its input"
struct CachedStage
    env::Dict{Variable,Any}
    ok::Bool
    fingerprint::Union{UInt,Nothing}
end

"""
    StagedRunner(plan::StagedPlan)

Runs a plan. `bind_stages!(runner; data...)` computes the summaries of the data, reusing those
from the last time if their input hasn't changed, and returns a function of the parameters.
`runner(; everything...)` does both.
"""
mutable struct StagedRunner
    const plan::StagedPlan
    const variables::Dict{Symbol,Variable}
    const precision::Type       # of the literals in the definition
    model_args::CachedStage
    condition::CachedStage
    ma_compute_count::Int
    cond_compute_count::Int
end

function StagedRunner(plan::StagedPlan)
    variables = Dict{Symbol,Variable}()
    for v in union(ordered_freevars(plan.definition), keys(plan.senv.stages))
        get!(variables, var_name(v), v) == v ||
            throw(ArgumentError("Two variables have the name `$(var_name(v))`, so it can't be used to give a value"))
    end
    empty_stage = CachedStage(Dict{Variable,Any}(), false, nothing)
    return StagedRunner(plan, variables, literal_precision(plan.definition), empty_stage, empty_stage, 0, 0)
end

Base.show(io::IO, r::StagedRunner) = print(io, "StagedRunner(", r.plan, ")")

literal_precision(x) = precision(x)
literal_precision(::Union{Variable,OpaqueMap}) = Union{}
literal_precision(t::SymTerm) = literal_precision(Tuple(TI.arguments(t)))
literal_precision(xs::Tuple) = mapreduce(literal_precision, promote_type, xs; init = Union{})

"""
    bind_stages!(runner::StagedRunner, env = Dict{Variable,Any}(); kwargs...) -> BoundStagedCallable

Bind the data, given by variable in `env` or by name, and compute its summaries. Data of a
shape or type for which the log-density is an error is an error here already.
"""
function bind_stages!(runner::StagedRunner, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    plan, given = runner.plan, _by_variable(runner, env, kwargs)
    if plan.optimized
        _update!(runner, given)
    end
    known = runner.condition
    data = Tuple(_lookup(given, v) for v in plan.functions.definition.arguments[1])
    names = Tuple(var_name(v) for v in plan.functions.definition.arguments[2])
    accepted = Tuple(name for (name, v) in runner.variables if stageof(plan.senv, v) > STAGE_CONDITION)
    frozen = known.ok ? plan.functions.eval.arguments[1] : Variable[]
    frozen_env = NamedTuple{Tuple(Symbol(var_name(v), :_, k) for (k, v) in enumerate(frozen))}(
        Tuple(known.env[v] for v in frozen),
    )
    T = promote_type(runner.precision, map(precision, data)...)
    fast = known.ok ? compiled(plan.functions.eval) : nothing
    return BoundStagedCallable{T,names,accepted,typeof(fast),typeof(frozen_env),typeof(data)}(
        plan, fast, frozen_env, data, known.ok,
    )
end

function (runner::StagedRunner)(env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    given = _by_variable(runner, env, kwargs)
    is_parameter((v, _)) = stageof(runner.plan.senv, v) > STAGE_CONDITION
    return bind_stages!(runner, filter(!is_parameter, given))(filter(is_parameter, given))
end

function _by_variable(runner, env, kwargs)
    given = Dict{Variable,Any}(env)
    for (name, x) in kwargs
        v = get(() -> throw(ArgumentError("Unknown variable `$name`")), runner.variables, name)
        given[v] = x
    end
    return given
end

# Compute what depends on data that has changed since the last time
function _update!(runner::StagedRunner, given)
    plan = runner.plan
    input(stages...) = Dict{Variable,Any}(p for p in given if stageof(plan.senv, first(p)) in stages)
    model_args, data = input(STAGE_COMPILE, STAGE_MODEL_ARGS), input(STAGE_CONDITION)

    seen = _fingerprint(model_args)
    unchanged = seen !== nothing && seen == runner.model_args.fingerprint
    if !unchanged
        ok = _run_stage!(model_args, plan.model_args_checks, plan.functions.model_args, plan.model_args_flags)
        runner.model_args = CachedStage(model_args, ok, seen)
        runner.ma_compute_count += 1
    end

    seen = _fingerprint(data)
    if !unchanged || seen === nothing || seen != runner.condition.fingerprint
        env = merge(runner.model_args.env, data)
        ok = runner.model_args.ok && _run_stage!(env, plan.condition_checks, plan.functions.condition, plan.condition_flags)
        ok || _throw_data_error(plan, env)
        runner.condition = CachedStage(env, ok, seen)
        runner.cond_compute_count += 1
    end
    return runner
end

function _fingerprint(env::Dict{Variable,Any})
    h = 0x5374674650 % UInt
    for v in sort!(collect(keys(env)); by = var_id)
        h = fingerprint(env[v], hash(var_id(v), h))
        h === nothing && return nothing
    end
    return h
end

# Add the values of a stage to `env`. Returns whether the summaries can be used. They can't if
# computing them throws: the definition decides whether that is an error for the parameters at
# hand, since it may never use the value.
function _run_stage!(env, checks, f::LazyFunction, flags)
    input = Any[_lookup(env, v) for v in f.arguments]
    try
        all(check -> _eval(check, env), checks) || return false
        outputs = f.body isa LetTerm ? f.body.vars : Variable[]
        foreach((v, x) -> env[v] = x, outputs, compiled(f)(input...))
        return all(v -> env[v], flags)
    catch e
        e isa Union{InterruptException,OutOfMemoryError} && rethrow()
        return false
    end
end

"""
    data_error(check, args...) -> Union{Nothing,Exception}

The error to throw when data is bound for which `check(args...)` is false, if the log-density
is an error for such data whatever the parameters are.
"""
data_error(_, _...) = nothing

function _throw_data_error(plan, env)
    for check in Iterators.flatten((plan.model_args_checks, plan.condition_checks))
        check isa SymCall && all(v -> haskey(env, v), ordered_freevars(check)) || continue
        args = Any[_eval(a, env) for a in check.args]
        e = data_error(check.op, args...)
        e === nothing || check.op(args...) || throw(e)
    end
    return nothing
end
