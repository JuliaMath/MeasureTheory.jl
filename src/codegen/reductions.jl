# First-class symbolic reduction expressions (`Reduction`, `Sum`, `Prod`,
# `Maximum`, `Minimum`, `LogSumExp`, `AllTrue`, `SumLog`, `WelfordSummary`,
# `WelfordCovSummary`, `GroupedSum`, `GuardedProductReduction`) and standalone
# scalar/reduction interpreter (`eval_scalar`).

"""
    Reduction(monoid::AbstractMonoid, domain, map)

First-class symbolic monoid reduction over `domain` applying `map` (`Lambda([i], body)`).
Follows multi-set / iterator gather semantics: duplicates in `domain` contribute
with multiplicity (`Sum([1, 1, 2], f) == 2*f(1) + f(2)`).
"""
struct Reduction <: SymTerm
    monoid::AbstractMonoid
    domain::Any
    map::Any

    Reduction(m::AbstractMonoid, dom, fn) = new(m, tosym(dom), tosym(fn))
end

sortof(::Reduction) = SORT_POINT


TI.operation(::Reduction) = Reduction
TI.arguments(r::Reduction) = Any[r.monoid, r.domain, r.map]
construct_term(::Type{Reduction}, args) = Reduction(args[1]::AbstractMonoid, args[2], args[3])

function Base.show(io::IO, r::Reduction)
    mname = if r.monoid isa SumMonoid
        "Sum"
    elseif r.monoid isa ProdMonoid
        "Prod"
    elseif r.monoid isa MaxMonoid
        "Maximum"
    elseif r.monoid isa MinMonoid
        "Minimum"
    elseif r.monoid isa LogSumExpMonoid
        "LogSumExp"
    elseif r.monoid isa AllTrueMonoid
        "AllTrue"
    elseif r.monoid isa SumLogMonoid
        "SumLog"
    elseif r.monoid isa WelfordMonoid
        "WelfordSummary"
    elseif r.monoid isa WelfordCovMonoid
        "WelfordCovSummary"
    else
        string("Reduction(", r.monoid)
    end
    if startswith(mname, "Reduction(")
        print(io, mname, ", ", r.domain, ", ", r.map, ")")
    else
        print(io, mname, "(", r.domain, ", ", r.map, ")")
    end
end

# Convenience constructors accepting either `(domain, @λ i -> body)` or `(i::Variable, domain, body)`
Sum(domain, fn) = Reduction(SumMonoid(), domain, fn)
Sum(iv::Variable, domain, body) = Reduction(SumMonoid(), domain, Lambda(iv, body))

Prod(domain, fn) = Reduction(ProdMonoid(), domain, fn)
Prod(iv::Variable, domain, body) = Reduction(ProdMonoid(), domain, Lambda(iv, body))

Maximum(domain, fn) = Reduction(MaxMonoid(), domain, fn)
Maximum(iv::Variable, domain, body) = Reduction(MaxMonoid(), domain, Lambda(iv, body))

Minimum(domain, fn) = Reduction(MinMonoid(), domain, fn)
Minimum(iv::Variable, domain, body) = Reduction(MinMonoid(), domain, Lambda(iv, body))

LogSumExp(domain, fn) = Reduction(LogSumExpMonoid(), domain, fn)
LogSumExp(iv::Variable, domain, body) = Reduction(LogSumExpMonoid(), domain, Lambda(iv, body))

AllTrue(domain, fn) = Reduction(AllTrueMonoid(), domain, fn)
AllTrue(iv::Variable, domain, body) = Reduction(AllTrueMonoid(), domain, Lambda(iv, body))

SumLog(domain, fn) = Reduction(SumLogMonoid(), domain, fn)
SumLog(iv::Variable, domain, body) = Reduction(SumLogMonoid(), domain, Lambda(iv, body))

WelfordSummary(domain, fn) = Reduction(WelfordMonoid(), domain, fn)
WelfordSummary(iv::Variable, domain, body) = Reduction(WelfordMonoid(), domain, Lambda(iv, body))

WelfordCovSummary(domain, fn) = Reduction(WelfordCovMonoid(), domain, fn)
WelfordCovSummary(iv::Variable, domain, body) = Reduction(WelfordCovMonoid(), domain, Lambda(iv, body))

"""
    GuardedReduction(monoids::Tuple{Vararg{AbstractMonoid}}, domain, guard_map::Lambda, body_map::Lambda)

Single-pass fused reduction checking `guard_map(i)` **before** evaluating `body_map(i)` on
each element `i ∈ domain`. Short-circuits cleanly to `(false, empty_1, …, empty_k)` on the
first `i` where `!guard_map(i)`.
"""
struct GuardedReduction <: SymTerm
    monoids::Tuple{Vararg{AbstractMonoid}}
    domain::Any
    guard_map::Any
    body_map::Any

    GuardedReduction(ms::Tuple{Vararg{AbstractMonoid}}, dom, gmap, bmap) =
        new(ms, tosym(dom), tosym(gmap), tosym(bmap))
end

sortof(::GuardedReduction) = SORT_POINT

TI.operation(::GuardedReduction) = GuardedReduction
TI.arguments(gr::GuardedReduction) = Any[gr.monoids, gr.domain, gr.guard_map, gr.body_map]
construct_term(::Type{GuardedReduction}, args) =
    GuardedReduction(args[1]::Tuple{Vararg{AbstractMonoid}}, args[2], args[3], args[4])

function Base.show(io::IO, gr::GuardedReduction)
    print(io, "GuardedReduction(", gr.monoids, ", ", gr.domain, ", ", gr.guard_map, ", ", gr.body_map, ")")
end

"""
    GroupedTable(unique_keys::Vector, counts::Vector{Int})

Precomputed stage-1 grouping of `key_map(i)` over `i ∈ domain` into `m = length(unique_keys)`
distinct patterns with multiplicities `counts`, turning `O(n)` repeated-covariate sums
into `O(m)` weighted sums `∑_{j=1}^m counts[j] * val_from_key(unique_keys[j])`.
"""
struct GroupedTable{K}
    unique_keys::Vector{K}
    counts::Vector{Int}
end

Base.:(==)(a::GroupedTable, b::GroupedTable) = a.unique_keys == b.unique_keys && a.counts == b.counts
Base.isequal(a::GroupedTable, b::GroupedTable) = a == b
Base.hash(gt::GroupedTable, h::UInt) = hash(gt.unique_keys, hash(gt.counts, xor(h, 0x47727054 % UInt)))

function build_grouped_table(domain, key_fn)
    it = iterate(domain)
    if it === nothing
        return GroupedTable(Any[], Int[])
    end
    i1, state = it
    k1 = key_fn(i1)
    K = typeof(k1)
    keys_vec = K[k1]
    counts_vec = Int[1]
    idx_map = Dict{Any,Int}(k1 => 1)
    next_it = iterate(domain, state)
    while next_it !== nothing
        idx, state = next_it
        ki = key_fn(idx)
        pos = get(idx_map, ki, 0)
        if pos == 0
            if !(ki isa K)
                keys_any = Vector{Any}(keys_vec)
                push!(keys_any, ki)
                push!(counts_vec, 1)
                idx_map[ki] = length(keys_any)
                next_it = iterate(domain, state)
                while next_it !== nothing
                    idx2, state = next_it
                    k2 = key_fn(idx2)
                    p2 = get(idx_map, k2, 0)
                    if p2 == 0
                        push!(keys_any, k2)
                        push!(counts_vec, 1)
                        idx_map[k2] = length(keys_any)
                    else
                        counts_vec[p2] += 1
                    end
                    next_it = iterate(domain, state)
                end
                return GroupedTable(keys_any, counts_vec)
            end
            push!(keys_vec, ki)
            push!(counts_vec, 1)
            idx_map[ki] = length(keys_vec)
        else
            counts_vec[pos] += 1
        end
        next_it = iterate(domain, state)
    end
    return GroupedTable(keys_vec, counts_vec)
end

"""
    GroupBuild(domain, key_map::Lambda)

Stage-1 reduction building a [`GroupedTable`](@ref) from `key_map(i)` over `i ∈ domain`.
"""
struct GroupBuild <: SymTerm
    domain::Any
    key_map::Any
    GroupBuild(dom, kmap) = new(tosym(dom), tosym(kmap))
end
sortof(::GroupBuild) = SORT_POINT
TI.operation(::GroupBuild) = GroupBuild
TI.arguments(gb::GroupBuild) = Any[gb.domain, gb.key_map]
construct_term(::Type{GroupBuild}, args) = GroupBuild(args[1], args[2])

"""
    GroupedSum(table_expr, key_kernel::Lambda)

Weighted sum `∑_{j=1}^m table.counts[j] * key_kernel(table.unique_keys[j])` over a
[`GroupedTable`](@ref).
"""
struct GroupedSum <: SymTerm
    table::Any
    key_kernel::Any
    GroupedSum(tbl, kk) = new(tosym(tbl), tosym(kk))
end
sortof(::GroupedSum) = SORT_POINT
TI.operation(::GroupedSum) = GroupedSum
TI.arguments(gs::GroupedSum) = Any[gs.table, gs.key_kernel]
construct_term(::Type{GroupedSum}, args) = GroupedSum(args[1], args[2])
Base.show(io::IO, gs::GroupedSum) = print(io, "GroupedSum(", gs.table, ", ", gs.key_kernel, ")")

"""
    ScatterWelfordBuild(domain, num_groups, group_map::Lambda, val_map::Lambda)

Single-pass stage-1 scatter reduction accumulating `(count_g, mean_g, M2_g)` per group
`g = group_map(i) ∈ 1:num_groups` over `i ∈ domain`, reducing hierarchical likelihoods
from `O(n)` observations to `O(G)` group summaries!
"""
struct ScatterWelfordBuild <: SymTerm
    domain::Any
    num_groups::Any
    group_map::Any
    val_map::Any
    ScatterWelfordBuild(dom, ng, gmap, vmap) = new(tosym(dom), tosym(ng), tosym(gmap), tosym(vmap))
end
sortof(::ScatterWelfordBuild) = SORT_POINT
TI.operation(::ScatterWelfordBuild) = ScatterWelfordBuild
TI.arguments(sw::ScatterWelfordBuild) = Any[sw.domain, sw.num_groups, sw.group_map, sw.val_map]
construct_term(::Type{ScatterWelfordBuild}, args) = ScatterWelfordBuild(args[1], args[2], args[3], args[4])

"""
    Tabulate(domains, map::Lambda)

Indexed array construction (`Map` / tensor tabulation) over `R = length(domains)` finite
domains `(J_1, …, J_R)` applying `map` (`Lambda((j_1, …, j_R), body)`), producing a
1-based `Array` of size `(length(J_1), …, length(J_R))`.
"""
struct Tabulate <: SymTerm
    domains::Vector{Any}
    map::Any

    function Tabulate(doms::AbstractVector, fn)
        isempty(doms) && throw(ArgumentError("Tabulate requires at least 1 domain"))
        return new(Any[tosym(d) for d in doms], tosym(fn))
    end
end

Tabulate(doms::Tuple, fn) = Tabulate(Any[d for d in doms], fn)
Tabulate(dom, fn) = Tabulate(Any[dom], fn)
Tabulate(iv::Variable, dom, body) = Tabulate(Any[dom], Lambda(iv, body))

sortof(::Tabulate) = SORT_POINT
TI.operation(::Tabulate) = Tabulate
TI.arguments(tb::Tabulate) = Any[tb.domains..., tb.map]
construct_term(::Type{Tabulate}, args) = Tabulate(args[1:(end - 1)], args[end])

function Base.show(io::IO, tb::Tabulate)
    print(io, "Tabulate((")
    join(io, tb.domains, ", ")
    length(tb.domains) == 1 && print(io, ",")
    print(io, "), ", tb.map, ")")
end

function execute_tabulate(doms::Tuple, fn)
    vecs = map(collect, doms)
    dims = map(length, vecs)
    if any(==(0), dims)
        return Array{Float64}(undef, dims...)
    end
    first_args = map(first, vecs)
    first_val = fn(first_args...)
    out = Array{typeof(first_val)}(undef, dims...)
    for I in CartesianIndices(dims)
        tup = ntuple(d -> @inbounds(vecs[d][I[d]]), length(dims))
        @inbounds out[I] = fn(tup...)
    end
    return out
end

# Per-group `(counts, means, M2s)`.
scatter_welford_empty(num_groups::Integer) =
    (zeros(Int, num_groups), zeros(Float64, num_groups), zeros(Float64, num_groups))

@inline function scatter_welford_step!((ns, means, m2s), group, val)
    g = Int(group)
    checkbounds(ns, g)
    x = Float64(val)
    @inbounds begin
        n1 = ns[g] + 1
        ns[g] = n1
        μ = means[g]
        δ = x - μ
        μ1 = μ + δ / n1
        means[g] = μ1
        m2s[g] += δ * (x - μ1)
    end
    return nothing
end

function execute_scatter_welford(domain, num_groups::Integer, group_fn, val_fn)
    acc = scatter_welford_empty(num_groups)
    for idx in domain
        scatter_welford_step!(acc, group_fn(idx), val_fn(idx))
    end
    return acc
end

# Forward declarations of BLAS contraction & L2 Householder QR runtime kernels
# (implemented in `algebra.jl`, cost-modeled in `stages.jl`).
function gram_xtx end
function gram_xtz end
function gram_xty end
function gram_yty end
function col_sums end
function _bilinear_form end
function l2_qr_design end
function l2_qr_project end
function l2_qr_eval_ssq end

###############################################################################
# Standalone domain-independent scalar & reduction evaluator (`eval_scalar`)

struct SymbolicCallable
    lambda::Lambda
    env::Dict{Variable,Any}
end

function (sc::SymbolicCallable)(args...)
    length(args) == length(sc.lambda.vars) ||
        throw(ArgumentError("Symbolic Lambda expected $(length(sc.lambda.vars)) arguments, got $(length(args))"))
    sub_env = copy(sc.env)
    for (v, a) in zip(sc.lambda.vars, args)
        sub_env[v] = a
    end
    return eval_scalar(sc.lambda.body, sub_env)
end

"""
    eval_scalar(term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)

Evaluate a scalar, container, binder, or reduction `SymTerm` under `env` without
importing `MeasureBase`, `MeasureTheory`, or `Metatheory`.
"""
function eval_scalar(
    raw_term,
    env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)
    t = tosym(raw_term)
    full_env = Dict{Variable,Any}(k => v for (k, v) in env)
    if !isempty(kwargs)
        fvs = freevars(t)
        by_name = Dict{Symbol,Vector{Variable}}()
        for fv in fvs
            push!(get!(Vector{Variable}, by_name, var_name(fv)), fv)
        end
        for (k, v) in kwargs
            matches = get(by_name, k, Variable[])
            length(matches) > 1 &&
                throw(ArgumentError("Ambiguous free variable name `:$k`; pass `Variable => val` in `env`"))
            length(matches) == 1 && (full_env[matches[1]] = v)
        end
    end
    return _eval_core(t, full_env)
end

function _lookup(env::Dict{Variable,Any}, v::Variable)
    haskey(env, v) || throw(ArgumentError("Unbound symbolic variable `$v`"))
    return env[v]
end

function _eval_core(t, env::Dict{Variable,Any})
    if t isa Variable
        return _lookup(env, t)
    elseif t isa Lambda
        return SymbolicCallable(t, copy(env))
    elseif t isa OpaqueMap
        return t.f
    elseif t isa Apply
        fn = _eval_core(t.fn, env)
        args = Any[_eval_core(a, env) for a in t.args]
        return fn(args...)
    elseif t isa LetTerm
        cur_env = copy(env)
        for (v, rhs) in zip(t.vars, t.rhss)
            cur_env[v] = _eval_core(rhs, cur_env)
        end
        return _eval_core(t.body, cur_env)
    elseif t isa SymCall
        args = Any[_eval_core(a, env) for a in t.args]
        return t.op(args...)
    elseif t isa GetIndex
        arr = _eval_core(t.arr, env)
        idxs = Any[_eval_core(i, env) for i in t.indices]
        return getindex(arr, idxs...)
    elseif t isa GetField
        obj = _eval_core(t.obj, env)
        return getproperty(obj, t.field)
    elseif t isa TupleTerm
        return Tuple(Any[_eval_core(e, env) for e in t.elems])
    elseif t isa NamedTupleTerm
        vals = Tuple(Any[_eval_core(v, env) for v in t.vals])
        return NamedTuple{t.names}(vals)
    elseif t isa IfTerm
        c = _eval_core(t.cond, env)
        return Bool(c) ? _eval_core(t.then_branch, env) : _eval_core(t.else_branch, env)
    elseif t isa Reduction
        dom = _eval_core(t.domain, env)
        fn = _eval_core(t.map, env)
        return execute_monoid_reduction(t.monoid, dom, fn)
    elseif t isa GuardedReduction
        dom = _eval_core(t.domain, env)
        gfn = _eval_core(t.guard_map, env)
        bfn = _eval_core(t.body_map, env)
        return execute_monoid_reduction(GuardedProductMonoid(t.monoids), dom, (gfn, bfn))
    elseif t isa GroupBuild
        dom = _eval_core(t.domain, env)
        kfn = _eval_core(t.key_map, env)
        return build_grouped_table(dom, kfn)
    elseif t isa GroupedSum
        tbl = _eval_core(t.table, env)::GroupedTable
        kfn = _eval_core(t.key_kernel, env)
        isempty(tbl.unique_keys) && return 0.0
        acc = tbl.counts[1] * kfn(tbl.unique_keys[1])
        for j in 2:length(tbl.unique_keys)
            acc = acc + tbl.counts[j] * kfn(tbl.unique_keys[j])
        end
        return acc
    elseif t isa Tabulate
        doms = Tuple(Any[_eval_core(d, env) for d in t.domains])
        fn = _eval_core(t.map, env)
        return execute_tabulate(doms, fn)
    elseif t isa ScatterWelfordBuild
        dom = _eval_core(t.domain, env)
        ng = _eval_core(t.num_groups, env)
        gfn = _eval_core(t.group_map, env)
        vfn = _eval_core(t.val_map, env)
        return execute_scatter_welford(dom, ng, gfn, vfn)
    elseif t isa SymTerm
        return eval_ext_term(t, env)
    end
    return t
end
