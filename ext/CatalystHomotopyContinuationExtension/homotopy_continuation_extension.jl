### Homotopy Continuation Based Steady State Finding ###

"""
    hc_steady_states(rs::ReactionSystem, ps; filter_negative = true, neg_thres = -1e-16, u0 = typeof(ps)(), kwargs...)

Uses homotopy continuation via HomotopyContinuation.jl to find the steady states of the ODE system corresponding to the provided reaction system.

Arguments:
- `rs::ReactionSystem`: The reaction system for which we want to find the steady states.
- `ps`: The parameter values for which we want to find the steady states.
- `filter_negative = true`: If set to true, solutions with any species concentration <neg_thres is removed from the output.
- `neg_thres = -1e-15`: Determine the minimum values for which a species concentration is to be considered non-negative. Species concentrations ``> neg_thres`` but `< 0.0` are set to `0.0`.
- `u0 = nothing`: Initial conditions for which we want to find the steady states. For systems with conservation laws this are required to compute conserved quantities. Initial conditions are not required for all species, only those involved in conserved quantities (if this set is unknown, it is recommended to provide initial conditions for all species).
- `kwargs...`: any additional arguments (like `show_progress= true`) are passed into HomotopyContinuation.jl's `solve` call.

Examples
```@repl
rs = @reaction_network begin
    k1, Y --> 2X
    k2, 2X --> X + Y
    k3, X + Y --> Y
    k4, X --> 0
end
ps = [:k3 => 1.0, :k2 => 2.0, :k4 => 1.5, :k1=>8.0]
hc_sol = hc_steady_states(rs, ps)
```
gives
```
[0.5000000000000002, 2.0000000000000004]
[0.0, 0.0]
[4.499999999999999, 5.999999999999999]
```

Notes:
- Homotopy-based steady state finding only works when all rates are rational polynomials (e.g. constant, linear, mm, or hill functions).
```
  """
function Catalyst.hc_steady_states(rs::ReactionSystem, ps; filter_negative = true,
        neg_thres = -1e-15, u0 = [], kwargs...)
    if !isautonomous(rs)
        error("Attempting to compute steady state for a non-autonomous system (e.g. where some rate depend on $(get_iv(rs))). This is not possible.")
    end
    ss_poly = steady_state_polynomial(rs, ps, u0)
    sols = HC.real_solutions(HC.solve(ss_poly; kwargs...))
    reorder_sols!(sols, ss_poly, rs)
    return (filter_negative ? filter_negative_f(sols; neg_thres) : sols)
end

# For a given reaction system, parameter values, and initial conditions, find the polynomial that HC solves to find steady states.
function steady_state_polynomial(rs::ReactionSystem, ps, u0)
    # Creates the appropriate nonlinear system, and converts parameters to a form that can
    # be substituted in later. U's not involved conservation laws get dummy values.
    rs = Catalyst.expand_registered_functions(rs)
    ns = complete(ss_ode_model(rs; remove_conserved = true))
    pre_varmap = merge(Dict(Catalyst.symmap_to_varmap(rs, u0)), Dict(Catalyst.symmap_to_varmap(rs, ps)))
    Catalyst.conservationlaw_errorcheck(rs, pre_varmap)
    for u in setdiff(unknowns(rs), Catalyst.conslaw_species(rs))
        haskey(pre_varmap, u) || (pre_varmap[u] = -1.0)        
    end
    nprob_dummy = NonlinearProblem(ns, pre_varmap)
    p_dict_pre = Dict(p => nprob_dummy.ps[p] for p in parameters(ns))

    # Expands vector variable stored in the dictionary so they can be substituted into the polynomial (e.g. from `Γ` to `Γ[1]` and `Γ[2]`)
    p_dict = typeof(p_dict_pre)()
    for (k,v) in p_dict_pre
        if v isa AbstractArray
            for i = 1:length(v)
                p_dict[k[i]] = v[i]
            end
        else
        p_dict[k] = v
        end
    end

    # Step by step convert the equation to something HC can work on (adds conserved equations,
    # inserts parameter values and put everything on a side, converts e.g. 2.0 to 2, remove
    # denominators to avoid rational polynomials).
    eqs = vcat(equations(ns), conservedequations(rs))
    eqs = [substitute(eq.rhs - eq.lhs, p_dict) for eq in eqs]
    eqs = make_int_exps.(eqs)
    eqs = [remove_denominators(common_denominator(eq)) for eq in eqs]
    ss_poly = Catalyst.to_multivariate_poly(eqs)
    return poly_type_convert(ss_poly)
end

# Parses and expression and return a version where any exponents that are Float64 (but an int, like 2.0) are turned into Int64s.
function make_int_exps(expr)
    wrap(Rewriters.Postwalk(Rewriters.PassThrough(___make_int_exps))(unwrap(expr))).val
end
function ___make_int_exps(expr)
    !iscall(expr) && return expr
    if (operation(expr) == ^)
        if _isinteger(sorted_arguments(expr)[2])
            return sorted_arguments(expr)[1]^Int64(Symbolics.value(sorted_arguments(expr)[2]))
        else
            error("An non integer ($(sorted_arguments(expr)[2])) was found as a variable exponent. Non-integer exponents are not supported for homotopy continuation based steady state finding.")
        end
    end
end
_isinteger(x) = SymbolicUtils.isconst(x) && isinteger(unwrap_const(x))::Bool

# Converts an expression of the form p(x)/q(x) + r(x)/s(x) to t(x)/u(x) (i.e. puts everything
# above a single denominator, which is what `remove_denominators` is able to simplify away).
function common_denominator(expr)
    iscall(expr) || return expr
    if operation(expr) == /
        num, den = arguments(expr)
        num = common_denominator(num)
        den = common_denominator(den)
        return num / den
    end
    if operation(expr) == +
        num = 0
        den = 1
        for arg in arguments(expr)
            arg = common_denominator(arg)
            if iscall(arg) && operation(arg) == /
                n, d = arguments(arg)
            else
                n = arg
                d = 1
            end
            num = num * d + den * n
            den *= d
        end
        return num / den
    end
    if operation(expr) == ^
        base, pow = arguments(expr)
        base = common_denominator(base)
        if iscall(base) && operation(base) == /
            num, den = arguments(base)
        else
            num, den = base, 1
        end
        num ^= pow
        den ^= pow
        return num / den
    end
    return maketerm(Symbolics.SymbolicT, operation(expr), map(common_denominator, arguments(expr)), metadata(expr))
end

# If the input is a fraction, removes the denominator.
function remove_denominators(expr)
    s_expr = simplify_fractions(expr)
    !iscall(expr) && return expr
    if operation(s_expr) == /
        return remove_denominators(sorted_arguments(s_expr)[1])
    end
    if operation(s_expr) == +
        return sum(remove_denominators(arg) for arg in arguments(s_expr))
    end
    return s_expr
end

# HC orders the solution vector according to the lexicographic values of the variable names. This reorders the output according to the species index in the reaction system species vector.
function reorder_sols!(sols, ss_poly, rs::ReactionSystem)
    var_names_extended = String.(Symbol.(HC.variables(ss_poly)))
    var_names = [Symbol(s[1:prevind(s, findlast('_', s))]) for s in var_names_extended]
    sort_pattern = indexin(MT.getname.(unknowns(rs)), var_names)
    foreach(sol -> permute!(sol, sort_pattern), sols)
end

# Filters away solutions with negative species concentrations (and for neg_thres < val < 0.0, sets val=0.0).
function filter_negative_f(sols; neg_thres = -1e-15)
    for sol in sols, idx in 1:length(sol)

        (neg_thres < sol[idx] < 0) && (sol[idx] = 0)
    end
    return filter(sol -> all(>=(0), sol), sols)
end

# Coupled CRN/DAE systems can mix coefficient types. HomotopyContinuation needs a
# concrete element type, with the original variable and monomial ordering.
function poly_type_convert(ss_poly)
    isconcretetype(eltype(ss_poly)) && return ss_poly
    T = DynamicPolynomials.polynomial_type(first(ss_poly), Float64)
    return convert(Vector{T}, ss_poly)
end
