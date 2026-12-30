# Guarded Measure-to-Reduction Bridge (`expand_logdensity`, `compile_measure_logdensity`):
# Translates `LogDensity` and `LogDensityRel` over finite `IndexedProduct`, `Power`,
# `Product`, `NamedProduct`, `Joint`, `LogWeight`, and parametric distributions into
# `SymbolicCodegen` reductions (`Sum`, `AllTrue`) with explicit support predicates,
# axis-length checks, and finite-domain guards (refusing infinite products!).

using LogExpFunctions: log1pexp, xlogy, xlog1py
using SpecialFunctions: loggamma, logbeta

# Point checks follow `logdensityof`: a point of the right shape and element type that lies
# outside the support fails its guard (log-density `-Inf`), while a point of the wrong shape
# or element type throws an `ArgumentError`.
@noinline _throw_not_real(x) =
    throw(ArgumentError("Expected a real number, got a value of type $(typeof(x))"))
@noinline _throw_wrong_shape(n, x) = throw(
    ArgumentError(
        x isa Union{AbstractArray,Tuple} ?
        "Expected a variate of length $n, got one of length $(length(x))" :
        "Expected a variate of length $n, got a value of type $(typeof(x))",
    ),
)

@inline _real(x::Real) = x
@inline _real(x) = _throw_not_real(x)

@inline _finite_point(x) = MeasureTheory._isfinite_real(_real(x))
@inline _positive_point(x) = MeasureTheory._ispos_real(_real(x))
@inline _nonneg_point(x) = MeasureTheory._isnonneg_real(_real(x))
@inline _count_point(x) = MeasureTheory._isnonneg_int(_real(x))
@inline _unit_point(x) = MeasureTheory.in𝕀(_real(x))
@inline _bernoulli_point(x) = (y = _real(x); y == true || y == false)
@inline _binomial_point(n, k) = _count_point(n) && _count_point(k) && k <= n

@inline _has_length(x, n) = (x isa AbstractArray || x isa Tuple) && length(x) == n
@inline _check_axes(dom, x) = _has_length(x, length(dom)) || _throw_wrong_shape(length(dom), x)
@inline function _check_scan_axes(dom, x)
    n = isempty(dom) ? 1 : 1 + length(dom)
    return _has_length(x, n) || _throw_wrong_shape(n, x)
end

function _and_guard(a, b)
    a === true && return b
    b === true && return a
    (a === false || b === false) && return false
    return symand(a, b)
end

function _partition_loop_guards(gi, iv::Variable, dom)
    gi === true && return (true, true)
    preds = SymbolicCodegen._flatten_and_preds(gi)
    inv_g = true
    obs_parts = Any[]
    for p in preds
        if iv in freevars(p)
            push!(obs_parts, p)
        else
            inv_g = _and_guard(inv_g, p)
        end
    end
    obs_g = isempty(obs_parts) ? true : AllTrue(dom, Lambda(iv, foldl(_and_guard, obs_parts)))
    return (inv_g, obs_g)
end

function _wrap_guarded_logd(guard, val)
    g = fold_scalar_constants(guard)
    v = fold_scalar_constants(val)
    g === true && return v
    g === false && return -Inf
    return IfTerm(g, v, -Inf)
end

"""
    expand_dist_logdensity(d::Dist, x) -> Union{Tuple{Any,Any}, Nothing}

Return `(support_predicate, logdensity_expr)` for `d` at `x` relative to `d`'s root
reference measure (`Lebesgue(ℝ)` or `Counting`), or `nothing` when opaque/unknown.
"""
function expand_dist_logdensity(d::Dist, x)
    kws = _dist_kw_dict(d)
    ks = Tuple(sort!(collect(keys(kws))))
    c = d.ctor

    if c === MeasureTheory.Normal
        fin_x = SymCall(_finite_point, Any[x])
        μ_v = get(kws, :μ, 0.0)
        c0 = -0.5 * Float64(MeasureTheory.log2π)
        if ks == () || ks == (:μ,)
            return (fin_x, c0 - 0.5 * (x - μ_v)^2)
        elseif ks == (:σ,) || ks == (:μ, :σ)
            σ = kws[:σ]
            return (_and_guard(symgt(σ, 0), fin_x), c0 - log(σ) - 0.5 * ((x - μ_v)^2) / (σ^2))
        elseif ks == (:logσ,) || ks == (:μ, :logσ)
            s = kws[:logσ]
            return (fin_x, c0 - s - 0.5 * ((x - μ_v)^2) * exp(-2 * s))
        elseif ks == (:σ²,) || ks == (:μ, :σ²)
            v = kws[:σ²]
            return (_and_guard(symgt(v, 0), fin_x), c0 - 0.5 * log(v) - 0.5 * ((x - μ_v)^2) / v)
        elseif ks == (:τ,) || ks == (:μ, :τ)
            τ = kws[:τ]
            return (_and_guard(symgt(τ, 0), fin_x), c0 + 0.5 * log(τ) - 0.5 * τ * ((x - μ_v)^2))
        end
    elseif c === MeasureTheory.HalfNormal
        norm_d = Dist(MeasureTheory.Normal, d.kwargs, d.args)
        nd = expand_dist_logdensity(norm_d, x)
        nd === nothing && return nothing
        g_n, v_n = nd
        return (_and_guard(g_n, symge(x, 0)), Float64(MeasureTheory.logtwo) + v_n)
    elseif c === MeasureTheory.Cauchy
        fin_x = SymCall(_finite_point, Any[x])
        μ_v = get(kws, :μ, 0.0)
        c0 = -Float64(MeasureTheory.logπ)
        if ks == () || ks == (:μ,)
            return (fin_x, c0 - log1p((x - μ_v)^2))
        elseif ks == (:σ,) || ks == (:μ, :σ)
            σ = kws[:σ]
            return (_and_guard(symgt(σ, 0), fin_x), c0 - log(σ) - log1p(((x - μ_v) / σ)^2))
        end
    elseif c === MeasureTheory.Uniform
        a_u = get(kws, :a, 0.0)
        b_u = get(kws, :b, 1.0)
        if issubset(ks, (:a, :b))
            fin_x = SymCall(_finite_point, Any[x])
            g_u = _and_guard(_and_guard(_and_guard(fin_x, symlt(a_u, b_u)), symge(x, a_u)), symle(x, b_u))
            return (g_u, -log(b_u - a_u))
        end
    elseif c === MeasureTheory.Gamma
        pos_x = SymCall(_positive_point, Any[x])
        if ks == ()
            return (pos_x, -x)
        elseif ks == (:k,)
            k = kws[:k]
            return (_and_guard(symgt(k, 0), pos_x), xlogy(k - 1, x) - x - loggamma(k))
        elseif ks == (:k, :λ)
            k, λ = kws[:k], kws[:λ]
            g = _and_guard(_and_guard(symgt(k, 0), symgt(λ, 0)), pos_x)
            return (g, k * log(λ) - loggamma(k) + xlogy(k - 1, x) - λ * x)
        elseif ks == (:k, :σ)
            k, σ = kws[:k], kws[:σ]
            g = _and_guard(_and_guard(symgt(k, 0), symgt(σ, 0)), pos_x)
            return (g, -k * log(σ) - loggamma(k) + xlogy(k - 1, x) - x / σ)
        end
    elseif c === MeasureTheory.Bernoulli
        bern_y = SymCall(_bernoulli_point, Any[x])
        if ks == ()
            return (bern_y, -Float64(MeasureTheory.logtwo))
        elseif ks == (:p,)
            p = kws[:p]
            g = _and_guard(_and_guard(symge(p, 0), symle(p, 1)), bern_y)
            return (g, xlogy(x, p) + xlog1py(1 - x, -p))
        elseif ks == (:logitp,)
            η = kws[:logitp]
            return (bern_y, x * η - log1pexp(η))
        end
    elseif c === MeasureTheory.Poisson
        int_y = SymCall(_count_point, Any[x])
        if ks == ()
            return (int_y, -1.0 - loggamma(1 + x))
        elseif ks == (:λ,)
            λ = kws[:λ]
            return (_and_guard(symge(λ, 0), int_y), xlogy(x, λ) - λ - loggamma(1 + x))
        elseif ks == (:logλ,)
            η = kws[:logλ]
            return (int_y, x * η - exp(η) - loggamma(1 + x))
        end
    elseif c === MeasureTheory.Exponential
        nn_x = SymCall(_nonneg_point, Any[x])
        if ks == ()
            return (nn_x, -x)
        elseif ks == (:λ,)
            λ = kws[:λ]
            return (_and_guard(symgt(λ, 0), nn_x), log(λ) - λ * x)
        elseif ks == (:β,)
            β = kws[:β]
            return (_and_guard(symgt(β, 0), nn_x), -log(β) - x / β)
        elseif ks == (:logλ,)
            η = kws[:logλ]
            return (nn_x, η - exp(η) * x)
        elseif ks == (:logβ,)
            η = kws[:logβ]
            return (nn_x, -η - exp(-η) * x)
        end
    elseif c === MeasureTheory.Beta
        if ks == (:α, :β)
            a, b = kws[:α], kws[:β]
            g = _and_guard(_and_guard(symgt(a, 0), symgt(b, 0)), SymCall(_unit_point, Any[x]))
            return (g, xlogy(a - 1, x) + xlog1py(b - 1, -x) - logbeta(a, b))
        end
    elseif c === MeasureTheory.Binomial
        if ks == (:n, :p)
            n, p = kws[:n], kws[:p]
            g = _and_guard(_and_guard(symge(p, 0), symle(p, 1)), SymCall(_binomial_point, Any[n, x]))
            lchoose = loggamma(n + 1) - loggamma(x + 1) - loggamma(n - x + 1)
            return (g, lchoose + xlogy(x, p) + xlog1py(n - x, -p))
        elseif ks == (:logitp, :n)
            n, η = kws[:n], kws[:logitp]
            g = SymCall(_binomial_point, Any[n, x])
            lchoose = loggamma(n + 1) - loggamma(x + 1) - loggamma(n - x + 1)
            return (g, lchoose + x * η - n * log1pexp(η))
        end
    end
    return nothing
end

"""
    expand_measure_logdensity(measure, point) -> Tuple{Any,Any}

Recursively lower `(measure, point)` into `(support_predicate, logdensity_expr)` using
`SymbolicCodegen` reductions (`Sum`, `AllTrue`) for finite `IndexedProduct` and `Power`.
Refuses to rewrite infinite products (`is_finite_domain(I) !== true`).
"""
function expand_measure_logdensity(raw_m, raw_x)
    m = fold_scalar_constants(tosym(raw_m))
    x = fold_scalar_constants(tosym(raw_x))

    if m isa Dist
        ed = expand_dist_logdensity(m, x)
        ed !== nothing && return ed
        return (true, LogDensity(m, x))
    elseif m isa HalfTerm
        gb, vb = expand_measure_logdensity(m.base, x)
        return (_and_guard(gb, symge(x, 0)), Float64(MeasureTheory.logtwo) + vb)
    elseif m isa LebesgueTerm && (m.domain === MeasureBase.ℝ || m.domain isa MeasureBase.RealValues)
        return (SymCall(_finite_point, Any[x]), 0.0)
    elseif m isa CountingTerm && (m.domain === MeasureBase.ℤ || m.domain isa MeasureBase.IntegerValues)
        return (true, 0.0)
    elseif m isa Scale
        gb, vb = expand_measure_logdensity(m.base, x)
        return (_and_guard(symgt(m.factor, 0), gb), log(m.factor) + vb)
    elseif m isa LogWeight
        gb, vb = expand_measure_logdensity(m.base, x)
        w_ex = m.logpotential isa Lambda ? beta_reduce(Apply(m.logpotential, x)) : m.logpotential
        wg, wv = _split_nested_logdensity(w_ex)
        return (_and_guard(gb, wg), wv + vb)
    elseif m isa Product
        g_acc = true
        v_acc = 0.0
        for (k, f) in enumerate(m.factors)
            gk, vk = expand_measure_logdensity(f, GetIndex(x, Any[k]))
            g_acc = _and_guard(g_acc, gk)
            v_acc = v_acc + vk
        end
        return (g_acc, v_acc)
    elseif m isa NamedProduct
        g_acc = true
        v_acc = 0.0
        for (nm, f) in zip(m.names, m.factors)
            gk, vk = expand_measure_logdensity(f, GetField(x, nm))
            g_acc = _and_guard(g_acc, gk)
            v_acc = v_acc + vk
        end
        return (g_acc, v_acc)
    elseif m isa Joint && m.kernel isa Lambda && length(m.kernel.vars) == 1
        if m.combinator === :merge
            g1, v1 = expand_measure_logdensity(m.base, x)
            k_body = beta_reduce(Apply(m.kernel, x))
            g2, v2 = expand_measure_logdensity(k_body, x)
            return (_and_guard(g1, g2), v1 + v2)
        elseif m.combinator === :tuple
            x1 = GetIndex(x, Any[1])
            x2 = GetIndex(x, Any[2])
            g1, v1 = expand_measure_logdensity(m.base, x1)
            k_body = beta_reduce(Apply(m.kernel, x1))
            g2, v2 = expand_measure_logdensity(k_body, x2)
            return (_and_guard(g1, g2), v1 + v2)
        end
    elseif m isa Power
        # Only finite scalar dimensions `1:n` (never infinite!)
        if !(m.dims isa Tuple) && !(m.dims isa Real && isinf(m.dims))
            dom = 1:m.dims
            if is_finite_domain(dom) === true
                iv_g = variable(:i)
                iv_v = variable(:i)
                gi, _ = expand_measure_logdensity(m.base, GetIndex(x, Any[iv_g]))
                _, vi = expand_measure_logdensity(m.base, GetIndex(x, Any[iv_v]))
                ax_ok = SymCall(_check_axes, Any[dom, x])
                inv_g, obs_g = _partition_loop_guards(gi, iv_g, dom)
                return (_and_guard(_and_guard(ax_ok, obs_g), inv_g), Sum(dom, Lambda(iv_v, vi)))
            end
        end
    elseif m isa IndexedProduct && m.kernel isa Lambda && length(m.kernel.vars) == 1
        # Pushback F guard: STRICTLY require `is_finite_domain(m.index_set) === true`!
        if is_finite_domain(m.index_set) === true
            dom = m.index_set
            kv = m.kernel.vars[1]
            iv_g = variable(var_name(kv))
            iv_v = variable(var_name(kv))
            d_g = substitute(m.kernel.body, kv => iv_g)
            d_v = substitute(m.kernel.body, kv => iv_v)
            gi, _ = expand_measure_logdensity(d_g, GetIndex(x, Any[iv_g]))
            _, vi = expand_measure_logdensity(d_v, GetIndex(x, Any[iv_v]))
            ax_ok = SymCall(_check_axes, Any[dom, x])
            inv_g, obs_g = _partition_loop_guards(gi, iv_g, dom)
            return (_and_guard(_and_guard(ax_ok, obs_g), inv_g), Sum(dom, Lambda(iv_v, vi)))
        end
    elseif m isa Scan && is_finite_domain(m.index_set) === true &&
           m.kernel isa Lambda && (length(m.kernel.vars) == 1 || length(m.kernel.vars) == 2)
        dom = m.index_set
        g_init, v_init = expand_measure_logdensity(m.init, GetIndex(x, Any[1]))
        iv_g = variable(:t)
        iv_v = variable(:t)
        d_g = if length(m.kernel.vars) == 2
            substitute(
                m.kernel.body,
                Dict{Variable,Any}(
                    m.kernel.vars[1] => iv_g,
                    m.kernel.vars[2] => GetIndex(x, Any[iv_g - 1]),
                ),
            )
        else
            substitute(m.kernel.body, m.kernel.vars[1] => GetIndex(x, Any[iv_g - 1]))
        end
        d_v = if length(m.kernel.vars) == 2
            substitute(
                m.kernel.body,
                Dict{Variable,Any}(
                    m.kernel.vars[1] => iv_v,
                    m.kernel.vars[2] => GetIndex(x, Any[iv_v - 1]),
                ),
            )
        else
            substitute(m.kernel.body, m.kernel.vars[1] => GetIndex(x, Any[iv_v - 1]))
        end
        gi, _ = expand_measure_logdensity(d_g, GetIndex(x, Any[iv_g]))
        _, vi = expand_measure_logdensity(d_v, GetIndex(x, Any[iv_v]))
        ax_ok = SymCall(_check_scan_axes, Any[dom, x])
        inv_g, obs_g = _partition_loop_guards(gi, iv_g, dom)
        return (
            _and_guard(_and_guard(_and_guard(ax_ok, g_init), obs_g), inv_g),
            v_init + Sum(dom, Lambda(iv_v, vi)),
        )
    end

    return (true, LogDensity(m, x))
end

function expand_measure_logdensity_rel(raw_μ, raw_ν, raw_x)
    μ = tosym(raw_μ)
    ν = tosym(raw_ν)
    x = tosym(raw_x)

    alphaequiv(μ, ν) && return (true, 0.0)
    # Refuse mutually singular pairs
    reference_relation(μ, ν) === REL_SINGULAR && return (false, -Inf)

    if μ isa IndexedProduct && ν isa IndexedProduct && μ.index_set == ν.index_set &&
       is_finite_domain(μ.index_set) === true &&
       μ.kernel isa Lambda && length(μ.kernel.vars) == 1 &&
       ν.kernel isa Lambda && length(ν.kernel.vars) == 1
        dom = μ.index_set
        iv_g = variable(:i)
        iv_v = variable(:i)
        p_g = substitute(μ.kernel.body, μ.kernel.vars[1] => iv_g)
        q_g = substitute(ν.kernel.body, ν.kernel.vars[1] => iv_g)
        p_v = substitute(μ.kernel.body, μ.kernel.vars[1] => iv_v)
        q_v = substitute(ν.kernel.body, ν.kernel.vars[1] => iv_v)
        gi, _ = expand_measure_logdensity_rel(p_g, q_g, GetIndex(x, Any[iv_g]))
        _, vi = expand_measure_logdensity_rel(p_v, q_v, GetIndex(x, Any[iv_v]))
        ax_ok = SymCall(_check_axes, Any[dom, x])
        all_g = gi === true ? true : AllTrue(dom, Lambda(iv_g, gi))
        return (_and_guard(ax_ok, all_g), Sum(dom, Lambda(iv_v, vi)))
    elseif μ isa Power && ν isa Power && μ.dims == ν.dims &&
           !(μ.dims isa Tuple) && !(μ.dims isa Real && isinf(μ.dims))
        dom = 1:μ.dims
        if is_finite_domain(dom) === true
            iv_g = variable(:i)
            iv_v = variable(:i)
            gi, _ = expand_measure_logdensity_rel(μ.base, ν.base, GetIndex(x, Any[iv_g]))
            _, vi = expand_measure_logdensity_rel(μ.base, ν.base, GetIndex(x, Any[iv_v]))
            ax_ok = SymCall(_check_axes, Any[dom, x])
            all_g = gi === true ? true : AllTrue(dom, Lambda(iv_g, gi))
            return (_and_guard(ax_ok, all_g), Sum(dom, Lambda(iv_v, vi)))
        end
    end

    # Shared Lebesgue / Counting root reference fallback when both expand cleanly
    g1, v1 = expand_measure_logdensity(μ, x)
    g2, v2 = expand_measure_logdensity(ν, x)
    if !(v1 isa LogDensity) && !(v2 isa LogDensity)
        return (_and_guard(g1, g2), v1 - v2)
    end
    return (true, LogDensityRel(μ, ν, x))
end

function _split_nested_logdensity(raw_t)
    t = tosym(raw_t)
    if t isa LogDensity
        return expand_measure_logdensity(t.measure, t.point)
    elseif t isa LogDensityRel
        return expand_measure_logdensity_rel(t.target, t.base, t.point)
    elseif t isa SymCall && (t.op === (+) || t.op === (-)) && length(t.args) == 2
        g1, v1 = _split_nested_logdensity(t.args[1])
        g2, v2 = _split_nested_logdensity(t.args[2])
        return (_and_guard(g1, g2), t.op === (+) ? (v1 + v2) : (v1 - v2))
    elseif t isa Reduction && t.monoid isa SumMonoid && is_finite_domain(t.domain) === true &&
           t.map isa Lambda && length(t.map.vars) == 1
        iv = t.map.vars[1]
        gi, vi = _split_nested_logdensity(t.map.body)
        iv_g = variable(var_name(iv))
        iv_v = variable(var_name(iv))
        all_g = gi === true ? true : AllTrue(t.domain, Lambda(iv_g, substitute(gi, iv => iv_g)))
        return (all_g, Sum(t.domain, Lambda(iv_v, substitute(vi, iv => iv_v))))
    end
    return (true, t)
end

"""
    expand_logdensity(term)

Expand `LogDensity` and `LogDensityRel` queries inside `term` into guarded
`SymbolicCodegen` scalar & reduction (`Sum`, `AllTrue`, `IfTerm`) expressions.
"""
function expand_logdensity(raw_t)
    g, v = _split_nested_logdensity(beta_reduce(tosym(raw_t)))
    return _wrap_guarded_logd(g, v)
end

"""
    compile_measure_logdensity(
        measure,
        point,
        senv::StageEnv = StageEnv();
        workload::Workload = Workload(),
        optimize::Bool = true,
        stabilize::Bool = true,
        group_covariates::Bool = false,
        unroll_threshold::Int = 16,
    ) -> StagedPlan

Lower `LogDensity(measure, point)` (after measure-level link canonicalization when
`optimize = true`) into `SymbolicCodegen` reductions and compile a multi-stage
[`StagedPlan`](@ref) with automatic sufficient-statistic precomputation, single-pass
product/guarded loop fusion, centered-moment & `SumLog` stabilization, and scoped CSE/LICM.
"""
function compile_measure_logdensity(
    raw_measure,
    raw_point,
    senv::StageEnv = StageEnv();
    workload::Workload = Workload(),
    optimize::Bool = true,
    stabilize::Bool = true,
    group_covariates::Bool = false,
    unroll_threshold::Int = 16,
)::StagedPlan
    m = tosym(raw_measure)
    if optimize
        m = densityplan(m; theories = (:algebra, :cone_weight, :statistical))
    end
    ld_expr = expand_logdensity(LogDensity(m, raw_point))
    return compile_staged(
        ld_expr,
        senv;
        workload,
        optimize,
        stabilize,
        group_covariates,
        unroll_threshold,
    )
end

function SymbolicCodegen.emit_ext_julia_expr(
    t::AbstractMeasureSymTerm,
    var_syms::Dict{Variable,Any};
    unroll_threshold::Int = 16,
)
    if t isa Dist
        pos_exs = Any[emit_julia_expr(a, var_syms; unroll_threshold) for a in t.args]
        if isempty(t.kwargs)
            return Expr(:call, t.ctor, pos_exs...)
        else
            kw_exs = Any[Expr(:kw, kw.key, emit_julia_expr(kw.val, var_syms; unroll_threshold)) for kw in t.kwargs]
            return Expr(:call, t.ctor, Expr(:parameters, kw_exs...), pos_exs...)
        end
    elseif t isa Power
        return :($MeasureBase.powermeasure($(emit_julia_expr(t.base, var_syms; unroll_threshold)), $(emit_julia_expr(t.dims, var_syms; unroll_threshold))))
    elseif t isa HalfTerm
        return :($MeasureBase.half($(emit_julia_expr(t.base, var_syms; unroll_threshold))))
    elseif t isa LebesgueTerm
        return :($MeasureBase.Lebesgue($(QuoteNode(t.domain))))
    elseif t isa CountingTerm
        return t.domain === MeasureBase.ℤ ? :($MeasureBase.CountingBase()) : :($MeasureBase.Counting($(QuoteNode(t.domain))))
    elseif t isa DiracTerm
        return :($MeasureBase.Dirac($(emit_julia_expr(t.atom, var_syms; unroll_threshold))))
    elseif t isa LogDensity
        m_ex = emit_julia_expr(t.measure, var_syms; unroll_threshold)
        x_ex = emit_julia_expr(t.point, var_syms; unroll_threshold)
        return :($DensityInterface.logdensityof($m_ex, $x_ex))
    elseif t isa LogDensityRel
        μ_ex = emit_julia_expr(t.target, var_syms; unroll_threshold)
        ν_ex = emit_julia_expr(t.base, var_syms; unroll_threshold)
        x_ex = emit_julia_expr(t.point, var_syms; unroll_threshold)
        return :($MeasureBase.logdensity_rel($μ_ex, $ν_ex, $x_ex))
    end
    throw(SymbolicCodegen.UnsupportedEmission(typeof(t)))
end
