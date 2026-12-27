### ODE & SDE Assembly ###

"""
    oderatelaw(rx; combinatoric_ratelaw=true, expand_catalyst_funs=true)

Given a [`Reaction`](@ref), return the symbolic reaction rate law used in
generated ODEs for the reaction. Note, for a reaction defined by

`k*X*Y, X+Z --> 2X + Y`

the expression that is returned will be `k*X(t)^2*Y(t)*Z(t)`. For a reaction of
the form

`k, 2X+3Y --> Z`

the expression that is returned will be `k * (X(t)^2/2) * (Y(t)^3/6)`.

Notes:
- Allocates
- `combinatoric_ratelaw=true` uses factorial scaling factors in calculating the
    rate law, i.e. for `2S -> 0` at rate `k` the ratelaw would be `k*S^2/2!`. If
    `combinatoric_ratelaw=false` then the ratelaw is `k*S^2`, i.e. the scaling
    factor is ignored.
- `expand_catalyst_funs=true` expands all registered Catalyst rate functions. Use
  `false` to preserve them or `nothing` to expand only `mm` and `mmr`.
"""
function oderatelaw(rx; combinatoric_ratelaw = true, expand_catalyst_funs = true)
    @unpack rate, substrates, substoich, only_use_rate = rx
    rl = expand_rate_functions(rate, expand_catalyst_funs)

    # if the stoichiometric coefficients are not integers error if asking to scale rates
    !all(s -> s isa Union{Integer, SymbolicT}, substoich) &&
        (combinatoric_ratelaw == true) &&
        error("Non-integer stoichiometric coefficients require the combinatoric_ratelaw=false keyword to oderatelaw, or passing combinatoric_ratelaws=false to convert or ODEProblem.")

    if !only_use_rate
        coef = eltype(substoich) <: Number ? one(eltype(substoich)) : 1
        for (i, stoich) in enumerate(substoich)
            combinatoric_ratelaw && (coef *= factorial(stoich))
            rl *= isequal(stoich, one(stoich)) ? substrates[i] : substrates[i]^stoich
        end
        combinatoric_ratelaw && (!isequal(coef, one(coef))) && (rl /= coef)
    end
    return rl
end

# Function returning `true` for species which shouldn't change from the reactions,
# including non-species variables.
drop_dynamics(s) = isconstant(s) || isbc(s) || (!isspecies(s))

# Compute signed stoichiometry term: stoich * expr, optimized for common cases.
# Used in both ODE RHS assembly and noise coefficient computation.
function _signed_stoich_term(stoich, expr)
    return if stoich isa SymbolicT
        stoich * expr
    else
        signed_expr = (stoich > zero(stoich)) ? expr : -expr
        isone(abs(stoich)) ? signed_expr : stoich * expr
    end
end

function assemble_oderhs(
        rs, ispcs; combinatoric_ratelaws = true, remove_conserved = false,
        physical_scales = nothing, expand_catalyst_funs = true,
        use_jump_ratelaws = false
    )
    nps = get_networkproperties(rs)
    species_to_idx = Dict(x => i for (i, x) in enumerate(ispcs))
    rhsvec = Any[0 for _ in ispcs]
    depspec_submap = if remove_conserved
        Dict{SymbolicT, SymbolicT}(eq.lhs => eq.rhs for eq in nps.conservedeqs)
    else
        Dict{SymbolicT, SymbolicT}()
    end

    for (rxidx, rx) in enumerate(get_rxs(rs))
        # check this reaction should contribute to drift (ODE and SDE reactions do)
        !(
            (physical_scales === nothing) ||
                (physical_scales[rxidx] in (PhysicalScale.ODE, PhysicalScale.SDE))
        ) && continue

        rl = if use_jump_ratelaws
            jumpratelaw(
                rx; combinatoric_ratelaw = combinatoric_ratelaws,
                expand_catalyst_funs
            )
        else
            oderatelaw(
                rx; combinatoric_ratelaw = combinatoric_ratelaws,
                expand_catalyst_funs
            )
        end
        remove_conserved && (rl = substitute(rl, depspec_submap))
        for (spec, stoich) in rx.netstoich
            # dependent species don't get an ODE, so are skipped
            remove_conserved && (spec in nps.depspecs) && continue

            # constant or BC species also do not get equations
            drop_dynamics(spec) && continue

            i = species_to_idx[spec]
            if _iszero(rhsvec[i])
                if stoich isa SymbolicT
                    rhsvec[i] = stoich * rl
                else
                    signedrl = (stoich > zero(stoich)) ? rl : -rl
                    rhsvec[i] = isone(abs(stoich)) ? signedrl : stoich * rl
                end
            else
                if stoich isa SymbolicT
                    rhsvec[i] += stoich * rl
                else
                    Δspec = isone(abs(stoich)) ? rl : abs(stoich) * rl
                    rhsvec[i] = (stoich > zero(stoich)) ? (rhsvec[i] + Δspec) :
                        (rhsvec[i] - Δspec)
                end
            end
        end
    end

    return rhsvec
end

function assemble_drift(
        rs, ispcs; combinatoric_ratelaws = true, as_odes = true,
        include_zero_odes = true, remove_conserved = false, physical_scales = nothing,
        expand_catalyst_funs = true, use_jump_ratelaws = false
    )
    rhsvec = assemble_oderhs(
        rs, ispcs; combinatoric_ratelaws, remove_conserved,
        physical_scales, expand_catalyst_funs, use_jump_ratelaws
    )
    if as_odes
        D = Differential(get_iv(rs))
        eqs = [
            Equation(D(x), rhs)
                for (x, rhs) in zip(ispcs, rhsvec) if (include_zero_odes || (!_iszero(rhs)))
        ]
    else
        eqs = [Equation(0, rhs) for rhs in rhsvec if (include_zero_odes || (!_iszero(rhs)))]
    end
    return eqs
end

"""
    foreach_noise_coeff(f, rx, species_to_idx, nps, depspec_submap; kwargs...)

Iterate over (species_idx, noise_coef) pairs for a reaction and call `f(i, coef)` for each.
The noise coefficient is `stoich * sqrt(|ratelaw|) * [noise_scaling]`.

This is a shared helper used by both `assemble_diffusion` (legacy noise matrix path) and
`add_noise_to_rhs!` (Brownian-based path) to avoid code duplication.
"""
function foreach_noise_coeff(
        f, rx, species_to_idx, nps, depspec_submap;
        combinatoric_ratelaws = true, remove_conserved = false,
        expand_catalyst_funs = true, use_jump_ratelaws = false
    )
    rl = if use_jump_ratelaws
        jumpratelaw(rx; combinatoric_ratelaw = combinatoric_ratelaws, expand_catalyst_funs)
    else
        oderatelaw(rx; combinatoric_ratelaw = combinatoric_ratelaws, expand_catalyst_funs)
    end
    rlsqrt = sqrt(abs(rl))
    hasnoisescaling(rx) && (rlsqrt *= getnoisescaling(rx))
    remove_conserved && (rlsqrt = substitute(rlsqrt, depspec_submap))

    for (spec, stoich) in rx.netstoich
        remove_conserved && (spec in nps.depspecs) && continue
        drop_dynamics(spec) && continue
        if !haskey(species_to_idx, spec)
            error(
                "Species $spec appears in reaction $rx but is not in the independent species list. " *
                    "This indicates a problem with the reaction system structure."
            )
        end
        i = species_to_idx[spec]
        coef = _signed_stoich_term(stoich, rlsqrt)
        f(i, coef)
    end
    return
end

# this doesn't work with constraint equations currently
function assemble_diffusion(
        rs, sts, ispcs; combinatoric_ratelaws = true,
        remove_conserved = false, expand_catalyst_funs = true,
        use_jump_ratelaws = false
    )
    # as BC species should ultimately get an equation, we include them in the noise matrix
    num_bcsts = count(isbc, get_unknowns(rs))

    # we make a matrix sized by the number of reactions
    eqs = Matrix{Any}(undef, length(sts) + num_bcsts, length(get_rxs(rs)))
    eqs .= 0
    species_to_idx = Dict(x => i for (i, x) in enumerate(ispcs))
    nps = get_networkproperties(rs)
    depspec_submap = if remove_conserved
        Dict{SymbolicT, SymbolicT}(eq.lhs => eq.rhs for eq in nps.conservedeqs)
    else
        Dict{SymbolicT, SymbolicT}()
    end

    for (j, rx) in enumerate(get_rxs(rs))
        foreach_noise_coeff(
            rx, species_to_idx, nps, depspec_submap;
            combinatoric_ratelaws, remove_conserved, expand_catalyst_funs,
            use_jump_ratelaws
        ) do i, coef
            eqs[i, j] = coef
        end
    end
    return eqs
end

### Brownian Noise Helpers ###

"""
    create_sde_brownians(flatrs, scales)

Create one scalar Brownian variable per SDE-scale reaction. Returns a tuple
`(brownian_vars, brownian_map)` where `brownian_vars` is a `Vector{SymbolicT}` of
the Brownian variables and `brownian_map` is a `Vector{Pair{Int, SymbolicT}}` mapping
reaction indices to their Brownian variable.
"""
function create_sde_brownians(scales)
    sde_indices = [i for (i, s) in enumerate(scales) if s == PhysicalScale.SDE]
    brownian_vars = SymbolicT[]
    brownian_map = Pair{Int, SymbolicT}[]

    for (j, rx_idx) in enumerate(sde_indices)
        B = unwrap(only(@brownians $(Symbol(:B, :_, j))))
        push!(brownian_vars, B)
        push!(brownian_map, rx_idx => B)
    end
    return brownian_vars, brownian_map
end

"""
    add_noise_to_rhs!(rhsvec, rs, ispcs, brownian_map; kwargs...)

Mutate the RHS vector `rhsvec` to add Brownian noise terms for each SDE-scale
reaction. For each such reaction, adds `stoich * sqrt(|ratelaw|) * [noise_scaling] * B_j`
to the corresponding species' RHS entry.
"""
function add_noise_to_rhs!(
        rhsvec, rs, ispcs, brownian_map;
        combinatoric_ratelaws = true, remove_conserved = false,
        expand_catalyst_funs = true, use_jump_ratelaws = false
    )
    nps = get_networkproperties(rs)
    species_to_idx = Dict(x => i for (i, x) in enumerate(ispcs))
    depspec_submap = if remove_conserved
        Dict{SymbolicT, SymbolicT}(eq.lhs => eq.rhs for eq in nps.conservedeqs)
    else
        Dict{SymbolicT, SymbolicT}()
    end

    for (rx_idx, B_j) in brownian_map
        rx = get_rxs(rs)[rx_idx]
        foreach_noise_coeff(
            rx, species_to_idx, nps, depspec_submap;
            combinatoric_ratelaws, remove_conserved, expand_catalyst_funs,
            use_jump_ratelaws
        ) do i, coef
            rhsvec[i] += coef * B_j
        end
    end
    return
end

### Jumps Assembly ###

"""
    jumpratelaw(rx; combinatoric_ratelaw=true, expand_catalyst_funs=true)

Given a [`Reaction`](@ref), return the symbolic reaction rate law used in
generated stochastic chemical kinetics model SSAs for the reaction. Note,
for a reaction defined by

`k*X*Y, X+Z --> 2X + Y`

the expression that is returned will be `k*X^2*Y*Z`. For a reaction of
the form

`k, 2X+3Y --> Z`

the expression that is returned will be `k * binomial(X,2) *
binomial(Y,3)`.

Notes:
- Allocates
- `combinatoric_ratelaw=true` uses binomials in calculating the rate law, i.e. for `2S ->
  0` at rate `k` the ratelaw would be `k*S*(S-1)/2`. If `combinatoric_ratelaw=false` then
  the ratelaw is `k*S*(S-1)`, i.e. the rate law is not normalized by the scaling
  factor.
- `expand_catalyst_funs=true` expands all registered Catalyst rate functions. Use
  `false` to preserve them or `nothing` to expand only `mm` and `mmr`.
"""
function jumpratelaw(rx; combinatoric_ratelaw = true, expand_catalyst_funs = true)
    @unpack rate, substrates, substoich, only_use_rate = rx

    rl = expand_rate_functions(rate, expand_catalyst_funs)

    if !only_use_rate
        coef = eltype(substoich) <: Number ? one(eltype(substoich)) : 1
        for (i, stoich) in enumerate(substoich)
            s = substrates[i]
            if stoich isa SymbolicT
                rl *= combinatoric_ratelaw ? binomial(s, stoich) :
                    factorial(s) / factorial(s - stoich)
            else
                rl *= s
                isone(stoich) && continue
                for i in one(stoich):(stoich - one(stoich))
                    rl *= (s - i)
                end
                combinatoric_ratelaw && (coef *= factorial(stoich))
            end
        end
        combinatoric_ratelaw && !isequal(coef, one(coef)) && (rl /= coef)
    end
    return rl
end

# if haveivdep=false then time dependent rates will still be classified as mass action
"""
```julia
ismassaction(rx, rs; rxvars = get_variables(rx.rate),
                              haveivdep = nothing,
                              unknownset = Set(unknowns(rs)),
                              ivset = nothing)
```

True if a given reaction is of mass action form, i.e. `rx.rate` does not depend
on any chemical species that correspond to unknowns of the system, and does not
depend explicitly on the independent variable (usually time).

# Arguments
- `rx`, the [`Reaction`](@ref).
- `rs`, a [`ReactionSystem`](@ref) containing the reaction.
- Optional: `rxvars`, `Variable`s which are not in `rxvars` are ignored as
  possible dependencies.
- Optional: `haveivdep`, `true` if the [`Reaction`](@ref) `rate` field
  explicitly depends on any independent variable (i.e. t or for spatial systems x,y,etc).
  If not set, will be automatically calculated.
- Optional: `unknownset`, set of unknowns which if the rxvars are within mean rx is
  non-mass action.
- Optional: `ivset`, a `Set` of the independent variables of the system. If not provided and
  the system is spatial, i.e. `isspatial(rs) == true`, it will be created with all the
  spatial variables and the time variable. If the rate expression contains any element of
  `ivset`, then `ismassaction(rx,rs) == false`. Pass a custom set to control this behavior.

Notes:
- Non-integer stoichiometry is treated as non-mass action. This includes
  symbolic variables/terms or floating point numbers for stoichiometric
  coefficients.
"""
function ismassaction(
        rx, rs; rxvars = get_variables(rx.rate),
        haveivdep::Union{Nothing, Bool} = nothing,
        unknownset = Set(get_unknowns(rs)), ivset = nothing
    )

    # we define non-integer (i.e. float or symbolic) stoich to be non-mass action
    ((eltype(rx.substoich) <: Integer) && (eltype(rx.prodstoich) <: Integer)) ||
        return false

    # if no dependencies must be zero order
    isempty(rxvars) && return true

    if (haveivdep === nothing)
        if isspatial(rs)
            if (ivset === nothing)
                ivs = Set(get_sivs(rs))
                push!(ivs, get_iv(rs))
                ivdep = any(in(ivs), rxvars)
            else
                ivdep = any(in(ivset), rxvars)
            end
        else
            ivdep = any(isequal(get_iv(rs)), rxvars)
        end
        ivdep && return false
    else
        haveivdep && return false
    end
    rx.only_use_rate && return false
    @inbounds for var in rxvars
        # not mass action if have a non-constant, variable species in the rate expression
        (var in unknownset) && return false
    end

    return true
end

@inline function makemajump(rx; combinatoric_ratelaw = true)
    @unpack rate, substrates, substoich, netstoich = rx
    zeroorder = (length(substoich) == 0)
    reactant_stoch = Vector{Pair{SymbolicT, eltype(substoich)}}()
    @inbounds for (i, spec) in enumerate(substrates)
        # move constant species into the rate
        if isconstant(spec)
            rate *= spec
            isone(substoich[i]) && continue
            for i in 1:(substoich[i] - 1)
                rate *= spec - i
            end
        else
            push!(reactant_stoch, substrates[i] => substoich[i])
        end
    end

    if (!zeroorder) && combinatoric_ratelaw
        coef = prod(factorial, substoich)
        (!isone(coef)) && (rate /= coef)
    end

    net_stoch = filter(p -> !drop_dynamics(p[1]), netstoich)
    isempty(net_stoch) &&
        error("$rx has no net stoichiometry change once accounting for constant and boundary condition species. This is not supported.")

    return MassActionJump(
        Num(rate), reactant_stoch, net_stoch, scale_rates = false,
        useiszero = false
    )
end

# recursively visit each neighbor's rooted tree and mark everything in it as vrj
function dfs_mark!(isvrjvec, visited, depgraph, i)
    visited[i] = true
    nhbrs = depgraph[i]
    for nhbr in nhbrs
        if !visited[nhbr]
            isvrjvec[nhbr] = true
            dfs_mark!(isvrjvec, visited, depgraph, nhbr)
        end
    end
    return nothing
end

# get_depgraph(rs)[i] is the list of reactions with rates depending on species changed by
# i'th reaction.
function get_depgraph(rs)
    eqs = reactions(rs)
    jdeps = asgraph(rs; eqs)
    vdeps = variable_dependencies(rs; eqs)
    return eqeq_dependencies(jdeps, vdeps).fadjlist
end

# note that reactions that are not constant rate are treated as vrjs here
function classify_vrjs(rs, physcales)
    # first we determine vrjs with an explicit time-dependent rate
    rxs = get_rxs(rs)
    isvrjvec = falses(length(rxs))
    havevrjs = false
    rxvars = Set{SymbolicT}()
    for (i, rx) in enumerate(rxs)
        if physcales[i] in NON_CONSTANT_JUMP_SCALES
            isvrjvec[i] = true
            havevrjs = true
            continue
        end

        empty!(rxvars)
        (rx.rate isa SymbolicT) && get_variables!(rxvars, rx.rate)
        @inbounds for rxvar in rxvars
            if isequal(rxvar, get_iv(rs)) || (!MT.isparameter(rxvar) && !isspecies(rxvar))
                isvrjvec[i] = true
                havevrjs = true
                break
            end
        end
    end

    # now we determine vrj's that depend on species modified by a previous vrj
    if havevrjs
        depgraph = get_depgraph(rs)
        visited = falses(length(isvrjvec))
        for (i, isvrj) in enumerate(isvrjvec)
            if isvrj && !visited[i]
                # dfs from the vrj node to propagate vrj classification
                dfs_mark!(isvrjvec, visited, depgraph, i)
            end
        end
    end

    return isvrjvec
end

function assemble_jumps(
        rs; combinatoric_ratelaws = true, physical_scales = nothing,
        expand_catalyst_funs = true, save_positions = (true, true)
    )
    meqs = MassActionJump[]
    ceqs = ConstantRateJump[]
    veqs = VariableRateJump[]
    unknownset = Set(get_unknowns(rs))
    rxs = get_rxs(rs)

    if physical_scales === nothing
        physcales = [PhysicalScale.Jump for _ in enumerate(rxs)]
    else
        physcales = physical_scales
    end

    (isempty(get_rxs(rs)) || !any(in(JUMP_SCALES), physcales)) &&
        error("Must have at least one reaction that will be represented as a jump when constructing a jump System.")

    # note isvrjvec indicates which reactions are not constant rate jumps
    # it may be that a given jump has isvrjvec[i] = true but has a physical
    isvrjvec = classify_vrjs(rs, physcales)

    rxvars = Set{SymbolicT}()
    for (i, rx) in enumerate(rxs)
        # only process reactions that should give jumps
        (physcales[i] in JUMP_SCALES) || continue

        empty!(rxvars)
        (rx.rate isa SymbolicT) && get_variables!(rxvars, rx.rate)

        isvrj = isvrjvec[i]
        if (!isvrj) && ismassaction(rx, rs; rxvars, haveivdep = false, unknownset)
            push!(meqs, makemajump(rx; combinatoric_ratelaw = combinatoric_ratelaws))
        else
            rl = jumpratelaw(
                rx; combinatoric_ratelaw = combinatoric_ratelaws,
                expand_catalyst_funs
            )
            affect = Vector{Equation}()
            for (spec, stoich) in rx.netstoich
                # don't change species that are constant or BCs
                !drop_dynamics(spec) && push!(affect, spec ~ Pre(spec) + Pre(stoich))
            end
            if isvrj
                push!(veqs, VariableRateJump(rl, affect; save_positions))
            else
                push!(ceqs, ConstantRateJump(rl, affect))
            end
        end
    end
    return reduce(vcat, (meqs, ceqs, veqs); init = JumpType[])
end

### Equation Coupling ###

# merge constraint components with the ReactionSystem components
# also handles removing BC and constant species
function addconstraints!(
        eqs, rs::ReactionSystem, ists, ispcs; remove_conserved = false,
        compute_cl_initeqs = false, include_cl_as_eqs = false
    )
    # if there are BC species, put them after the independent species
    rssts = get_unknowns(rs)
    sts = any(isbc, rssts) ? vcat(ists, filter(isbc, rssts)) : ists
    ps = get_ps(rs)
    initeqs = Equation[]
    ics = MT.initial_conditions(rs)
    obs = MT.observed(rs)

    # make dependent species observables and add conservation constants as parameters
    if remove_conserved && !isempty(conservedequations(rs))
        nps = get_networkproperties(rs)

        # add the conservation constants as parameters and set their values
        ps = copy(ps)
        push!(ps, nps.conservedconst)

        # add the dependent species as observed. If `include_cl_as_eqs = true` add them as
        # algebraic equations instead.
        if !include_cl_as_eqs
            obs = copy(obs)
            append!(obs, conservedequations(rs))
        else
            append!(eqs, [0 ~ ceq.rhs - ceq.lhs for ceq in conservedequations(rs)])
        end

        # create initialization equations (only used for nonlinear systems)
        if compute_cl_initeqs && !include_cl_as_eqs
            initialmap = Dict(u => Initial(u) for u in species(rs))
            conseqs = conservationlaw_constants(rs)
            initeqs = [Symbolics.substitute(conseq, initialmap) for conseq in conseqs]
        end
    end

    ceqs = Equation[eq for eq in get_eqs(rs) if eq isa Equation]
    if !isempty(ceqs)
        if remove_conserved
            @info """
            Be careful mixing ODEs or algebraic equations and elimination of
            conservation laws. Catalyst does not check that the conserved equations
            still hold for the final coupled system of equations. Consider using
            `remove_conserved = false` and instead calling
            ModelingToolkitBase.mtkcompile to simplify any generated system.
            """
        end
        append!(eqs, ceqs)
    end

    return eqs, sts, ps, obs, ics, initeqs
end

### Utility ###

# Throws an error when attempting to convert a spatial system to an unsupported type.
function spatial_convert_err(rs::ReactionSystem, systype)
    return isspatial(rs) && error("Conversion to $systype is not supported for spatial networks.")
end

# Finds and differentials in an expression, and sets these to 0.
function remove_diffs(expr)
    if hasnode(Symbolics.is_derivative, expr)
        return replacenode(expr, diff_2_zero)
    else
        return expr
    end
end
diff_2_zero(expr) = (Symbolics.is_derivative(expr) ? 0 : expr)

const COMPLETENESS_ERROR = "A ReactionSystem must be complete before it can be converted to other system types. A ReactionSystem can be marked as complete using the `complete` function."

### System Conversions ###

"""
    hybrid_model(rs::ReactionSystem; kwargs...)

Convert a [`ReactionSystem`](@ref) to a unified `ModelingToolkitBase.System` that can
contain ODE equations, Brownian noise terms, and/or jump processes depending on each
reaction's assigned [`PhysicalScale`](@ref).

# Keyword Arguments
- `name = nameof(rs)`: name for the returned `System`.
- `physical_scales = nothing`: overrides for per-reaction physical scales. Can be an
  iterable of `index => PhysicalScale` pairs, or a `Vector{PhysicalScale.T}` with one
  entry per reaction in the flattened system.
- `default_scale = PhysicalScale.Auto`: fallback scale for reactions with
  `PhysicalScale.Auto`. If any reaction remains `Auto` after resolution, an error is thrown.
- `combinatoric_ratelaws = get_combinatoric_ratelaws(rs)`: whether to use factorial/binomial
  scaling in rate laws.
- `include_zero_odes = true`: whether to include ODE equations with zero RHS.
- `remove_conserved = false`: whether to apply conservation law elimination. Not compatible
  with jump-scale reactions.
- `expand_catalyst_funs = true`: replace Catalyst functions (e.g. `hill`) with their
  rational form.
- `save_positions = (true, true)`: for `VariableRateJump`s, whether to save the solution
  before and/or after the jump.
- `checks = false`: whether to run `System` constructor checks.
- `initial_conditions = Dict()`: additional initial conditions to merge into the system defaults.
- `use_jump_ratelaws = false`: if `true`, both drift and diffusion use the jump/stochastic
  rate law (binomials) instead of the ODE rate law (powers). This gives the mathematically
  correct CLE derived from the CME when species populations are integers. Applies to all
  ODE-scale and SDE-scale reactions; jump-scale reactions are unaffected.

# Scale Resolution Order
1. `physical_scales` kwarg (user override per reaction index)
2. Per-reaction metadata (`get_physical_scale(rx)`)
3. `default_scale` kwarg (fallback for `Auto`)
4. If still `Auto` after all three → error
"""
function hybrid_model(
        rs::ReactionSystem;
        name = nameof(rs),
        physical_scales = nothing,
        default_scale = PhysicalScale.Auto,
        _override_all_scales = nothing,
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true,
        remove_conserved = false,
        expand_catalyst_funs = true,
        save_positions = (true, true),
        checks = false,
        initial_conditions = Dict(),
        use_jump_ratelaws = false,
        kwargs...
    )

    # Error checks.
    iscomplete(rs) || error(COMPLETENESS_ERROR)
    spatial_convert_err(rs, MT.System)

    flatrs = Catalyst.flatten(rs)

    # Resolve scales: _override_all_scales (internal) takes precedence over everything.
    if _override_all_scales !== nothing
        scales = fill(_override_all_scales, length(reactions(flatrs)))
    else
        scales = merge_physical_scales(reactions(flatrs), physical_scales, default_scale)
    end
    any(==(PhysicalScale.Auto), scales) &&
        error("Unresolved PhysicalScale.Auto scales remain. Provide `default_scale` or per-reaction `physical_scales`.")

    # Get user-provided brownians, poissonians, and jumps from the flattened ReactionSystem.
    user_brownians = MT.brownians(flatrs)
    user_poissonians = MT.poissonians(flatrs)
    user_jumps = MT.jumps(flatrs)

    # Layer 1: Reaction-based scale detection.
    # The || with _override_all_scales ensures the empty scales case is handled correctly.
    has_rxn_ode = any(==(PhysicalScale.ODE), scales) || (_override_all_scales == PhysicalScale.ODE)
    has_rxn_sde = any(==(PhysicalScale.SDE), scales) || (_override_all_scales == PhysicalScale.SDE)
    has_rxn_jump = any(in(JUMP_SCALES), scales)

    # Layer 2: User-provided elements (from ReactionSystem brownians/poissonians/jumps fields).
    has_user_sde = !isempty(user_brownians)
    has_user_poissonian = !isempty(user_poissonians)
    has_user_jump = !isempty(user_jumps)

    # Layer 3: Combined totals.
    has_ode = has_rxn_ode
    has_sde = has_rxn_sde || has_user_sde
    has_jump = has_rxn_jump || has_user_jump || has_user_poissonian
    has_continuous = has_ode || has_sde || has_nonreactions(flatrs)

    # Conservation law elimination is not compatible with jump reactions.
    remove_conserved && has_jump &&
        throw(ArgumentError("Cannot remove conserved species with Jump-scale reactions."))
    remove_conserved && conservationlaws(flatrs)

    ists, ispcs = get_indep_sts(flatrs, remove_conserved)

    # --- Build drift RHS (ODE + SDE reactions both contribute drift) ---
    eqs = Equation[]
    brownian_vars = SymbolicT[]

    if has_continuous
        rhsvec = assemble_oderhs(
            flatrs, ispcs; combinatoric_ratelaws, remove_conserved,
            physical_scales = scales, expand_catalyst_funs, use_jump_ratelaws
        )

        # Add Brownian noise terms for SDE-scale reactions.
        if has_rxn_sde
            rxn_brownian_vars, brownian_map = create_sde_brownians(scales)
            add_noise_to_rhs!(
                rhsvec, flatrs, ispcs, brownian_map;
                combinatoric_ratelaws, remove_conserved, expand_catalyst_funs,
                use_jump_ratelaws
            )
            # Merge reaction-generated brownians with user-provided brownians.
            brownian_vars = unique(vcat(rxn_brownian_vars, user_brownians))
        else
            # Only user-provided brownians (no SDE-scale reactions).
            brownian_vars = user_brownians
        end

        # Convert RHS vector to D(x) ~ rhs equations.
        D = Differential(get_iv(flatrs))
        eqs = [
            Equation(D(x), rhs)
                for (x, rhs) in zip(ispcs, rhsvec)
                if (include_zero_odes || (!_iszero(rhs)))
        ]
    end

    # --- Build jumps (Jump + VariableRateJump reactions only) ---
    rxn_jumps = JumpType[]
    if has_rxn_jump
        rxn_jumps = assemble_jumps(
            flatrs; combinatoric_ratelaws, expand_catalyst_funs,
            physical_scales = scales, save_positions
        )
    end
    # Merge reaction-generated jumps with user-provided jumps.
    jumps = vcat(rxn_jumps, user_jumps)

    # --- Add constraints (BC species, constraint equations, conserved species) ---
    if has_continuous
        eqs, us, ps, obs, ics = addconstraints!(eqs, flatrs, ists, ispcs; remove_conserved)
    else
        # Pure jump case.
        any(isbc, get_unknowns(flatrs)) &&
            (ists = vcat(ists, filter(isbc, get_unknowns(flatrs))))
        us = ists
        ps = get_ps(flatrs)
        obs = MT.observed(flatrs)
        ics = MT.initial_conditions(flatrs)
    end

    # --- Construct unified System ---
    # Note: brownians is a positional arg (5th) in the System constructor.
    return MT.System(
        eqs, get_iv(flatrs), us, ps, brownian_vars;
        poissonians = user_poissonians,
        jumps,
        observed = obs,
        name,
        bindings = MT.get_bindings(flatrs),
        initial_conditions = merge(initial_conditions, ics),
        checks,
        continuous_events = MT.get_continuous_events(flatrs),
        discrete_events = MT.get_discrete_events(flatrs),
        tstops = MT.get_tstops(flatrs),
        metadata = MT.get_metadata(rs),
        kwargs...
    )
end

"""
    ode_model(rs::ReactionSystem; kwargs...)

Convert a [`ReactionSystem`](@ref) to a `ModelingToolkitBase.System` representing an ODE
model. Errors if the system contains coupled brownians, jumps, or poissonians; use
[`hybrid_model`](@ref) or [`HybridProblem`](@ref) for mixed-scale systems.

Keyword args and default values:
- `combinatoric_ratelaws=true` uses factorial scaling factors in calculating the rate law,
  i.e. for `2S -> 0` at rate `k` the ratelaw would be `k*S^2/2!`. Set
  `combinatoric_ratelaws=false` for a ratelaw of `k*S^2`, i.e. the scaling factor is
  ignored. Defaults to the value given when the `ReactionSystem` was constructed (which
  itself defaults to true).
- `remove_conserved=false`, if set to `true` will calculate conservation laws of the
  underlying set of reactions (ignoring constraint equations), and then apply them to reduce
  the number of equations.
- `expand_catalyst_funs = true`, replaces Catalyst defined functions like `hill(A,B,C,D)`
  with their rational function representation when converting to another system type. Set to
  `false` to disable.
- `use_jump_ratelaws = false`, if set to `true` the drift uses the jump/stochastic rate law
  (binomials) instead of the ODE rate law (powers). This gives the mathematically correct
  propensities from the CME when species populations are integers.
"""
function ode_model(
        rs::ReactionSystem; name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, remove_conserved = false, checks = false,
        initial_conditions = Dict(), expand_catalyst_funs = true,
        use_jump_ratelaws = false,
        kwargs...
    )
    # Error if ReactionSystem has coupled brownians or jumps.
    flatrs = Catalyst.flatten(rs)
    if !isempty(MT.brownians(flatrs))
        error(
            """Cannot convert ReactionSystem with coupled brownian noise to a pure ODE system.
            Found brownians: $(MT.brownians(flatrs))
            Use `SDEProblem` or `HybridProblem` instead."""
        )
    end
    if !isempty(MT.jumps(flatrs))
        error(
            """Cannot convert ReactionSystem with coupled jumps to a pure ODE system.
            Found $(length(MT.jumps(flatrs))) jump(s).
            Use `JumpProblem` or `HybridProblem` instead."""
        )
    end
    if !isempty(MT.poissonians(flatrs))
        error(
            """Cannot convert ReactionSystem with poissonians to a pure ODE system.
            Found poissonians: $(MT.poissonians(flatrs))
            Use `JumpProblem` or `HybridProblem` instead."""
        )
    end

    return hybrid_model(
        rs;
        _override_all_scales = PhysicalScale.ODE,
        name, combinatoric_ratelaws, include_zero_odes,
        remove_conserved, checks, initial_conditions,
        expand_catalyst_funs, use_jump_ratelaws, kwargs...
    )
end

function is_autonomous_error(iv)
    return """
    Attempting to convert a non-autonomous `ReactionSystem` (e.g. where some rate depends \
    on $(iv)) to a nonlinear system. This is not possible. if you are intending to \
    compute system steady states, consider creating and solving a `SteadyStateProblem."""
end

# Used by `system_to_reactionsystem` to mark non-BC species as BC species inside equations.
# Returns `nothing` for non-species or already-BC nodes (no replacement by `replacenode`).
function _mark_species_bc(node)
    ((node isa SymbolicT) && isspecies(node) && !isbc(node)) || return nothing
    return MT.setmetadata(node, VariableBCSpecies, true)
end

"""
    system_to_reactionsystem(sys::MT.AbstractSystem; kwargs...)

Convert a `ModelingToolkitBase.System` to a [`ReactionSystem`](@ref) by mapping analogous
fields. The resulting system has no reactions — all equations are stored as non-reaction
`Equation` objects.

Keyword arguments override the defaults extracted from `sys`:
- `name`: defaults to `nameof(sys)`
- `combinatoric_ratelaws`: defaults to `true`
- `checks`: defaults to `false`
- `disable_forbidden_symbol_check`: defaults to `false`
"""
function system_to_reactionsystem(
        sys::MT.AbstractSystem;
        name = nameof(sys),
        combinatoric_ratelaws = true,
        checks = false,
        disable_forbidden_symbol_check = false
    )
    eqs = equations(sys)
    iv = get_iv(sys)
    us = unknowns(sys)
    ps = MT.parameters(sys)
    obs = MT.observed(sys)
    browns = MT.brownians(sys)
    poiss = MT.poissonians(sys)
    jmps = MT.jumps(sys)
    cevs = MT.get_continuous_events(sys)
    devs = MT.get_discrete_events(sys)
    tstps = MT.get_tstops(sys)
    meta = MT.get_metadata(sys)
    binds = MT.get_bindings(sys)
    ics = MT.initial_conditions(sys)

    # Mark non-BC species as BC species so D(species) is allowed in equations.
    # The ReactionSystem constructor rejects differentials of non-BC species, but ODE/SDE
    # equations naturally contain D(species). BC metadata is added to both the unknowns
    # vector and inside equation expressions (which hold separate symbolic references), in the
    # same way, so that they agree (for an element of an array species, such as `X[1]`, the
    # flag is set on the array, from which `isbc` reads it).
    us = [replacenode(u, _mark_species_bc) for u in us]
    eqs = [
        replacenode(eq.lhs, _mark_species_bc) ~ replacenode(eq.rhs, _mark_species_bc)
            for eq in eqs
    ]

    return ReactionSystem(
        eqs, iv, us, ps, browns;
        poissonians = poiss,
        jumps = jmps,
        observed = obs,
        name,
        combinatoric_ratelaws,
        bindings = binds,
        initial_conditions = ics,
        continuous_events = cevs,
        discrete_events = devs,
        tstops = tstps,
        metadata = meta,
        checks,
        disable_forbidden_symbol_check
    )
end

"""
```julia
ss_ode_model(rs::ReactionSystem)
```

Convert a [`ReactionSystem`](@ref) to a `ModelingToolkitBase.System` (nonlinear/steady-state).

Keyword args and default values:
- `combinatoric_ratelaws = true` uses factorial scaling factors in calculating the rate law,
  i.e. for `2S -> 0` at rate `k` the ratelaw would be `k*S^2/2!`. Set
  `combinatoric_ratelaws=false` for a ratelaw of `k*S^2`, i.e. the scaling factor is
  ignored. Defaults to the value given when the `ReactionSystem` was constructed (which
  itself defaults to true).
- `remove_conserved = false`, if set to `true` will calculate conservation laws of the
  underlying set of reactions (ignoring coupled ODE or algebraic equations). For each
  conservation law one steady-state equation is eliminated, and replaced with the
  conservation law. This ensures a non-singular Jacobian.
- `expand_catalyst_funs = true`, replaces Catalyst defined functions like `hill(A,B,C,D)`
  with their rational function representation when converting to another system type. Set to
  `false` to disable.
- `include_cl_as_eqs = false`, if `remove_conserved=true`, setting this to `true` will
  explicitly include the conservation laws as system equations, rather than eliminating them
  as observables. Primarily used by internal Catalyst functions.
"""
function ss_ode_model(
        rs::ReactionSystem; name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = false, checks = false, initial_conditions = Dict(),
        all_differentials_permitted = false, expand_catalyst_funs = true,
        include_cl_as_eqs = false, kwargs...
    )
    # Error checks.
    iscomplete(rs) || error(COMPLETENESS_ERROR)
    spatial_convert_err(rs::ReactionSystem, System)
    isautonomous(rs) || error(is_autonomous_error(get_iv(rs)))

    # Generates system equations.
    fullrs = Catalyst.flatten(rs)
    remove_conserved && conservationlaws(fullrs)
    ists, ispcs = get_indep_sts(fullrs, (remove_conserved && !include_cl_as_eqs))
    eqs = assemble_drift(
        fullrs, ispcs; combinatoric_ratelaws, remove_conserved,
        as_odes = false, include_zero_odes = false, expand_catalyst_funs
    )
    eqs, us, ps, obs, ics, initeqs = addconstraints!(
        eqs, fullrs, ists, ispcs;
        remove_conserved, compute_cl_initeqs = !include_cl_as_eqs, include_cl_as_eqs
    )

    # Comoutes the correct initial conditions and bindings.
    initial_conditions, bindings = MT.convert_bindings_for_time_independent_system(rs)
    initial_conditions = merge(initial_conditions, ics)

    # Throws a warning if there are differential equations in non-standard format.
    # Next, sets all differential terms to `0`.
    all_differentials_permitted || nonlinear_convert_differentials_check(rs)
    eqs = Equation[remove_diffs(eq.lhs) ~ remove_diffs(eq.rhs) for eq in eqs]
    return System(
        eqs, us, ps;
        name,
        observed = obs, initialization_eqs = initeqs,
        bindings,
        initial_conditions,
        checks,
        metadata = MT.get_metadata(rs),
        kwargs...
    )
end

# Ideally, when `ReactionSystem`s are converted to nonlinear systems, any coupled ODEs should be
# on the form D(X) ~ ..., where lhs is the time derivative w.r.t. a single variable, and the rhs
# does not contain any differentials. If this is not the case, we throw a warning to let the user
# know that they should be careful.
function nonlinear_convert_differentials_check(rs::ReactionSystem)
    for eq in filter(is_diff_equation, equations(rs))
        # For each differential equation, checks in order:
        # If there is a differential on the right hand side.
        # If the lhs is not on the form D(...).
        # If the lhs upper level function is not a differential w.r.t. time.
        # If the content of the differential is not a variable (and nothing more).
        # If either of this is a case, throws the warning.
        if hasnode(Symbolics.is_derivative, eq.rhs) ||
                !Symbolics.is_derivative(eq.lhs) ||
                !isequal(Symbolics.operation(eq.lhs), Differential(get_iv(rs))) ||
                (length(arguments(eq.lhs)) != 1) ||
                !any(isequal(arguments(eq.lhs)[1]), nonspecies(rs))
            error(
                "You are attempting to convert a `ReactionSystem` coupled with differential equations to a nonlinear system. However, some of these differentials are not of the form `D(x) ~ ...` where:
                    (1) The left-hand side is a differential of a single variable with respect to the time independent variable, and
                    (2) The right-hand side does not contain any differentials.
                This is generally not permitted.

                If you still would like to perform this conversion, please use the `all_differentials_permitted = true` option. In this case, all differentials will be set to `0`.
                However, it is recommended to proceed with caution to ensure that the produced nonlinear equation makes sense for your intended application."
            )
        end
    end
    return
end

"""
    sde_model(rs::ReactionSystem; kwargs...)

Convert a [`ReactionSystem`](@ref) to a `ModelingToolkitBase.System` representing an SDE
model (chemical Langevin equation). Errors if the system contains coupled jumps or
poissonians; use [`hybrid_model`](@ref) or [`HybridProblem`](@ref) for mixed-scale systems.

Keyword args and default values:
- `combinatoric_ratelaws=true` uses factorial scaling factors in calculating the rate law,
  i.e. for `2S -> 0` at rate `k` the ratelaw would be `k*S^2/2!`. Set
  `combinatoric_ratelaws=false` for a ratelaw of `k*S^2`, i.e. the scaling factor is
  ignored. Defaults to the value given when the `ReactionSystem` was constructed (which
  itself defaults to true).
- `remove_conserved=false`, if set to `true` will calculate conservation laws of the
  underlying set of reactions (ignoring constraint equations), and then apply them to reduce
  the number of equations.
- `expand_catalyst_funs = true`, replaces Catalyst defined functions like `hill(A,B,C,D)`
  with their rational function representation when converting to another system type. Set to
  `false` to disable.
- `use_legacy_noise = true`, for simple SDE systems without constraints (no algebraic
  equations, no BC species), use the traditional `noise_eqs` matrix approach which avoids
  the need for `mtkcompile`. Set to `false` to use the Brownian-based approach.
- `use_jump_ratelaws = false`, if set to `true` both drift and diffusion use the
  jump/stochastic rate law (binomials) instead of the ODE rate law (powers). This gives the
  mathematically correct CLE derived from the CME when species populations are integers.
"""
function sde_model(
        rs::ReactionSystem;
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, checks = false, remove_conserved = false,
        initial_conditions = Dict(), expand_catalyst_funs = true,
        use_legacy_noise = true,
        use_jump_ratelaws = false,
        kwargs...
    )

    # Flatten once upfront and check for constraints.
    flatrs = Catalyst.flatten(rs)

    # Error if ReactionSystem has coupled jumps or poissonians (SDE + jumps hybrid not supported yet).
    if !isempty(MT.jumps(flatrs))
        error(
            """Cannot convert ReactionSystem with coupled jumps to a pure SDE system.
            Found $(length(MT.jumps(flatrs))) jump(s).
            Use `HybridProblem` instead. Note: SDE+Jump hybrids require special handling."""
        )
    end
    if !isempty(MT.poissonians(flatrs))
        error(
            """Cannot convert ReactionSystem with poissonians to a pure SDE system.
            Found $(length(MT.poissonians(flatrs))) poissonian(s).
            Use `HybridProblem` instead."""
        )
    end

    has_constraints = has_alg_equations(flatrs) || any(isbc, get_unknowns(flatrs))
    has_user_brownians = !isempty(MT.brownians(flatrs))

    # For simple SDE systems without constraints and without user brownians,
    # use legacy noise_eqs matrix approach (avoids mtkcompile overhead).
    # If user brownians are present, use the new Brownian-based path.
    if use_legacy_noise && !has_constraints && !has_user_brownians
        iscomplete(rs) || error(COMPLETENESS_ERROR)
        spatial_convert_err(rs, MT.System)

        remove_conserved && conservationlaws(flatrs)
        ists, ispcs = get_indep_sts(flatrs, remove_conserved)

        eqs = assemble_drift(
            flatrs, ispcs; combinatoric_ratelaws, include_zero_odes,
            remove_conserved, expand_catalyst_funs, use_jump_ratelaws
        )
        noiseeqs = assemble_diffusion(
            flatrs, ists, ispcs; combinatoric_ratelaws,
            remove_conserved, expand_catalyst_funs, use_jump_ratelaws
        )
        eqs, us, ps, obs, ics = addconstraints!(eqs, flatrs, ists, ispcs; remove_conserved)

        return MT.System(
            eqs, get_iv(flatrs), us, ps;
            noise_eqs = noiseeqs,
            observed = obs,
            name,
            initial_conditions = merge(initial_conditions, ics),
            checks,
            continuous_events = MT.get_continuous_events(flatrs),
            discrete_events = MT.get_discrete_events(flatrs),
            tstops = MT.get_tstops(flatrs),
            metadata = MT.get_metadata(rs),
            kwargs...
        )
    else
        # New path: Brownians via hybrid_model (requires mtkcompile for SDEProblem).
        return hybrid_model(
            flatrs;
            _override_all_scales = PhysicalScale.SDE,
            name, combinatoric_ratelaws, include_zero_odes,
            remove_conserved, checks, initial_conditions,
            expand_catalyst_funs, use_jump_ratelaws, kwargs...
        )
    end
end

"""
    merge_physical_scales(rxs, physical_scales; default = PhysicalScale.Auto)

Merge physical scales for a set of reactions.

# Arguments
- `rxs`, a vector of `Reaction`s.
- `physical_scales`, an iterable of pairs mapping integer reaction indices to
  `PhysicalScale`s.
- `default`, the default physical scale to use for reactions that set PhysicalScale.Auto.
"""
function merge_physical_scales(rxs, physical_scales, default)
    scales = get_physical_scale.(rxs)

    # override metadata attached scales
    if physical_scales !== nothing
        for (key, scale) in physical_scales
            scales[key] = scale
        end
    end

    # transform any "Auto" scales to the default
    for (idx, scale) in enumerate(scales)
        if scale == PhysicalScale.Auto
            scales[idx] = default
        end
    end

    return scales
end

# Overload for when physical_scales is already a fully-resolved vector of scales.
function merge_physical_scales(rxs, physical_scales::AbstractVector{<:PhysicalScale.T}, default)
    length(physical_scales) == length(rxs) ||
        error("Length of physical_scales ($(length(physical_scales))) must match number of reactions ($(length(rxs))).")
    scales = copy(physical_scales)
    for (idx, s) in enumerate(scales)
        s == PhysicalScale.Auto && (scales[idx] = default)
    end
    return scales
end

# Returns (has_ode, has_sde, has_jump) for the resolved scales.
function detect_scale_types(scales)
    has_ode = any(==(PhysicalScale.ODE), scales)
    has_sde = any(==(PhysicalScale.SDE), scales)
    has_jump = any(s -> s in (PhysicalScale.Jump, PhysicalScale.VariableRateJump), scales)
    return (has_ode, has_sde, has_jump)
end

"""
    jump_model(rs::ReactionSystem; kwargs...)

Convert a [`ReactionSystem`](@ref) to a `ModelingToolkitBase.System` representing a pure
jump model. Forces all reactions to Jump scale (only preserving `VariableRateJump` metadata
if explicitly set). Errors if the system contains coupled brownians, poissonians, or
non-reaction equations; use [`hybrid_model`](@ref) or [`HybridProblem`](@ref) for
mixed-scale systems.

Keyword args and default values:
- `combinatoric_ratelaws=true` uses binomials in calculating the rate law, i.e. for `2S ->
  0` at rate `k` the ratelaw would be `k*S*(S-1)/2`. If `combinatoric_ratelaws=false` then
  the ratelaw is `k*S*(S-1)`, i.e. the rate law is not normalized by the scaling factor.
  Defaults to the value given when the `ReactionSystem` was constructed (which itself
  defaults to true).
- Does not currently support `ReactionSystem`s that include coupled algebraic or
  differential equations.
- `expand_catalyst_funs = true`, replaces Catalyst defined functions like `hill(A,B,C,D)`
  with their rational function representation when converting to another system type. Set to
  `false` to disable.
- `save_positions = (true, true)`, indicates whether for any reaction classified as a
  `VariableRateJump` to save the solution before and/or after the jump occurs. Defaults to
  true for both.
"""
function jump_model(
        rs::ReactionSystem; name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = nothing, checks = false, initial_conditions = Dict(),
        expand_catalyst_funs = true, save_positions = (true, true),
        physical_scales = nothing, kwargs...
    )
    (remove_conserved !== nothing) &&
        throw(ArgumentError("Catalyst does not support removing conserved species when converting to jump Systems."))

    # Force all reactions to Jump, only preserving VariableRateJump metadata.
    # ODE/SDE metadata is ignored - use HybridProblem for hybrid systems.
    flatrs = Catalyst.flatten(rs)

    # Error if ReactionSystem has unprocessed poissonians (jump_model cannot handle them).
    if !isempty(MT.poissonians(flatrs))
        error(
            """Cannot convert ReactionSystem with unprocessed poissonians to a pure Jump system via jump_model.
            Use `HybridProblem` instead, which will process poissonians via mtkcompile."""
        )
    end

    # Error on non-reaction ODE/algebraic/SDE equations (pure Jump only supports reactions).
    # This also catches brownians since they appear in SDE equations.
    non_rxn_eqs = filter(eq -> !(eq isa Reaction), equations(flatrs))
    if !isempty(non_rxn_eqs)
        error(
            """Cannot convert ReactionSystem with ODE, SDE, or algebraic equations to a pure Jump system.
            Found $(length(non_rxn_eqs)) non-reaction equation(s).
            Use `HybridProblem` instead for mixed ODE+Jump or SDE+Jump systems."""
        )
    end

    jump_scales = map(reactions(flatrs)) do rx
        get_physical_scale(rx) == PhysicalScale.VariableRateJump ?
            PhysicalScale.VariableRateJump : PhysicalScale.Jump
    end

    # Apply user overrides on top (if provided).
    if physical_scales !== nothing
        for (key, scale) in physical_scales
            jump_scales[key] = scale
        end
    end

    return hybrid_model(
        flatrs;
        physical_scales = jump_scales,
        default_scale = PhysicalScale.Jump,
        name, combinatoric_ratelaws, checks, initial_conditions,
        expand_catalyst_funs, save_positions, kwargs...
    )
end

### Problems ###

"""
    ODEProblem(rs::ReactionSystem, u0, tspan, p = NullParameters(), args...;
        check_length = false, name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, remove_conserved = false, checks = false,
        expand_catalyst_funs = nothing, mtkcompile = false,
        use_jump_ratelaws = false, kwargs...)

Create an `ODEProblem` from a [`ReactionSystem`](@ref).

The reaction system is first converted with [`ode_model`](@ref), completed or
compiled, and then passed to SciMLBase's `ODEProblem` constructor. Initial
conditions `u0` and parameters `p` may be supplied as Catalyst/SciML symbolic
maps, such as `[:S => 1.0]` and `[:k => 0.1]`.

# Arguments
- `rs`: Reaction system to simulate as ordinary differential equations.
- `u0`: Initial condition map or vector accepted by ModelingToolkit/SciMLBase.
- `tspan`: Time span for the ODE problem.
- `p`: Parameter map or vector. If omitted, only `u0` is used for problem
  conditions.

# Keyword Arguments
- `combinatoric_ratelaws`: Use combinatoric mass-action rate laws.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `include_zero_odes`: Include zero right-hand-side equations.
- `remove_conserved`: Eliminate conservation laws before problem construction.
- `mtkcompile`: Apply `ModelingToolkitBase.mtkcompile` before constructing the
  problem. This is required for algebraic equations.
- `use_jump_ratelaws`: Use stochastic jump rate laws for ODE drift terms.
- `kwargs...`: Forwarded to the underlying `ODEProblem` constructor.

# Returns
An `ODEProblem` whose states and parameters are ordered by the compiled
ModelingToolkit system.

# Examples
```julia
rn = @reaction_network begin
    k, S --> P
end
oprob = ODEProblem(rn, [:S => 1.0, :P => 0.0], (0.0, 10.0), [:k => 0.2])
```
"""
function DiffEqBase.ODEProblem(
        rs::ReactionSystem, u0, tspan,
        p = DiffEqBase.NullParameters(), args...;
        check_length = false, name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, remove_conserved = false, checks = false,
        expand_catalyst_funs = nothing, mtkcompile = false,
        use_jump_ratelaws = false, kwargs...
    )
    osys = ode_model(
        rs; name, combinatoric_ratelaws, include_zero_odes, checks,
        remove_conserved, expand_catalyst_funs, use_jump_ratelaws
    )

    # Handles potential differential algebraic equations (which requires `mtkcompile`).
    if mtkcompile
        osys = MT.mtkcompile(osys)
    elseif has_alg_equations(rs)
        error("The input ReactionSystem has algebraic equations. This requires setting `mtkcompile = true` within `ODEProblem` call.")
    else
        osys = complete(osys)
    end

    prob_cond = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))
    return ODEProblem(osys, prob_cond, tspan, args...; check_length, kwargs...)
end

"""
    NonlinearProblem(rs::ReactionSystem, u0, p = NullParameters(), args...;
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = false, checks = false, check_length = false,
        expand_catalyst_funs = nothing,
        mtkcompile = remove_conserved, all_differentials_permitted = false,
        kwargs...)

Create a `NonlinearProblem` for steady states of a [`ReactionSystem`](@ref).

The reaction system is converted with [`ss_ode_model`](@ref), completed or
compiled, and then passed to SciMLBase's nonlinear problem constructor.

# Arguments
- `rs`: Reaction system whose steady-state equations should be solved.
- `u0`: Initial nonlinear solve guess.
- `p`: Parameter map or vector.

# Keyword Arguments
- `combinatoric_ratelaws`: Use combinatoric mass-action rate laws.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `remove_conserved`: Replace one steady-state equation per conservation law by
  its conserved quantity.
- `mtkcompile`: Apply structural simplification before problem construction.
- `all_differentials_permitted`: Permit differential terms while building the
  steady-state system.
- `kwargs...`: Forwarded to the underlying `NonlinearProblem` constructor.

# Returns
A `NonlinearProblem` representing the steady-state equations of `rs`.

# Examples
```julia
rn = @reaction_network begin
    (p, d), 0 <--> X
end
nlprob = NonlinearProblem(rn, [:X => 1.0], [:p => 2.0, :d => 1.0])
```
"""
function DiffEqBase.NonlinearProblem(
        rs::ReactionSystem, u0,
        p = DiffEqBase.NullParameters(), args...;
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = false, checks = false, check_length = false, expand_catalyst_funs = nothing,
        mtkcompile = false, all_differentials_permitted = false, kwargs...
    )
    nlsys = ss_ode_model(
        rs; name, combinatoric_ratelaws, checks, all_differentials_permitted,
        remove_conserved, expand_catalyst_funs
    )
    nlsys = mtkcompile ? MT.mtkcompile(nlsys) : complete(nlsys)
    prob_cond = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))
    return NonlinearProblem(
        nlsys, prob_cond, args...; check_length,
        kwargs...
    )
end

"""
    SDEProblem(rs::ReactionSystem, u0, tspan, p = NullParameters(), args...;
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, checks = false, check_length = false,
        remove_conserved = false, mtkcompile = false,
        expand_catalyst_funs = nothing, use_legacy_noise = true,
        use_jump_ratelaws = false, kwargs...)

Create an `SDEProblem` from a [`ReactionSystem`](@ref).

The reaction system is converted with [`sde_model`](@ref). Catalyst can build
chemical Langevin noise from reactions and can also route user-declared
Brownian terms through `ModelingToolkitBase.mtkcompile`.

# Arguments
- `rs`: Reaction system to simulate as stochastic differential equations.
- `u0`: Initial condition map or vector.
- `tspan`: Time span for the SDE problem.
- `p`: Parameter map or vector.

# Keyword Arguments
- `combinatoric_ratelaws`: Use combinatoric mass-action rate laws.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `remove_conserved`: Eliminate conservation laws before problem construction.
- `mtkcompile`: Apply structural simplification. This is required for algebraic
  equations and user-declared Brownian variables.
- `use_legacy_noise`: Use Catalyst's legacy chemical Langevin noise matrix path.
- `use_jump_ratelaws`: Use stochastic jump rate laws for drift and diffusion.
- `kwargs...`: Forwarded to the underlying `SDEProblem` constructor.

# Returns
An `SDEProblem` for the stochastic dynamics encoded by `rs`.

# Examples
```julia
rn = @reaction_network begin
    (p, d), 0 <--> X
end
sprob = SDEProblem(rn, [:X => 10.0], (0.0, 1.0), [:p => 2.0, :d => 1.0])
```
"""
function DiffEqBase.SDEProblem(
        rs::ReactionSystem, u0, tspan,
        p = DiffEqBase.NullParameters(), args...;
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        include_zero_odes = true, checks = false, check_length = false,
        remove_conserved = false, mtkcompile = false,
        expand_catalyst_funs = nothing, use_legacy_noise = true,
        use_jump_ratelaws = false, kwargs...
    )

    # Flatten once upfront and pass to sde_model.
    flatrs = Catalyst.flatten(rs)
    sde_sys = sde_model(
        flatrs; name, combinatoric_ratelaws, expand_catalyst_funs,
        include_zero_odes, checks, remove_conserved, use_legacy_noise, use_jump_ratelaws
    )

    # Determine if we need mtkcompile:
    # - If user brownians are present, sde_model routes through hybrid_model which requires mtkcompile
    # - If using Brownian-based approach (not legacy), mtkcompile extracts the noise matrix
    # - If there are algebraic equations, mtkcompile handles structural simplification
    # - If mtkcompile is requested explicitly
    has_constraints = has_alg_equations(flatrs) || any(isbc, get_unknowns(flatrs))
    has_user_brownians = !isempty(MT.brownians(flatrs))
    needs_mtkcompile = mtkcompile ||
        has_alg_equations(flatrs) ||
        !use_legacy_noise ||
        has_user_brownians ||
        has_constraints

    prob_cond = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))

    if needs_mtkcompile
        if !mtkcompile && has_alg_equations(flatrs)
            error("The input ReactionSystem has algebraic equations. This requires setting `mtkcompile = true` within `SDEProblem` call.")
        end
        sde_sys = MT.mtkcompile(sde_sys)
        return SDEProblem(sde_sys, prob_cond, tspan, args...; check_length, kwargs...)
    else
        # Legacy path: complete + noise_rate_prototype
        sde_sys = complete(sde_sys)
        p_matrix = zeros(length(get_unknowns(sde_sys)), numreactions(flatrs))
        return SDEProblem(
            sde_sys, prob_cond, tspan, args...; check_length,
            noise_rate_prototype = p_matrix, kwargs...
        )
    end
end

# Detect if all u0 values are integers (for JumpProblem integer preservation).
# Returns the integer type if all values are integers, or `nothing` if any are non-integer.
# Symbolic values are skipped (they will be resolved by MTK).
function _u0_integer_eltype(u0)
    T = nothing
    for pair in u0
        val = last(pair)
        # Skip symbolic values - MTK will handle these
        (val isa Symbolics.Num || val isa SymbolicT) && continue
        # If any non-integer numeric value, return nothing
        !(val isa Integer) && return nothing
        # Track the integer type (promote if mixed integer types)
        T = (T === nothing) ? typeof(val) : promote_type(T, typeof(val))
    end
    return T
end

# Determine if integer element type should be used for JumpProblem u0.
# Returns (use_int_eltype, int_eltype) where use_int_eltype is true if integer types
# should be preserved, and int_eltype is the promoted integer type (or nothing).
# VariableRateJumps require ODEProblem underneath, which needs floats.
function _should_use_int_eltype(sys, u0)
    has_vrj = any(j -> j isa VariableRateJump, MT.jumps(sys))
    has_vrj && return (false, nothing)

    int_eltype = _u0_integer_eltype(u0)
    int_eltype === nothing && return (false, nothing)

    return (true, int_eltype)
end

"""
    JumpProblem(rs::ReactionSystem, u0, tspan, p = NullParameters();
        name = nameof(rs), combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        expand_catalyst_funs = nothing, save_positions = (true, true),
        checks = false, kwargs...)

Create a `JumpProblem` from a pure-jump [`ReactionSystem`](@ref).

Use this constructor for stochastic chemical kinetics models. For systems that
mix jump-scale reactions with ODE-scale or SDE-scale reactions, use
[`HybridProblem`](@ref) instead.

# Arguments
- `rs`: Reaction system to convert with [`jump_model`](@ref).
- `u0`: Initial condition map or vector.
- `tspan`: Time span for the jump problem.
- `p`: Parameter map or vector.

# Keyword Arguments
- `combinatoric_ratelaws`: Use combinatoric mass-action propensities.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `save_positions`: Save solution values before and after variable-rate jumps.
- `kwargs...`: Forwarded to the underlying `JumpProblem` constructor.

# Returns
A `JumpProblem` whose internal problem is generated from `rs`.

# Examples
```julia
rn = @reaction_network begin
    (p, d), 0 <--> X
end
jprob = JumpProblem(rn, [:X => 10], (0.0, 1.0), [:p => 2.0, :d => 1.0])
```
"""
function JumpProcesses.JumpProblem(
        rs::ReactionSystem, u0, tspan,
        p = DiffEqBase.NullParameters();
        name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        expand_catalyst_funs = nothing,
        save_positions = (true, true),
        checks = false,
        kwargs...
    )
    # Pure jump system - use HybridProblem for hybrid ODE+SDE+Jump systems.
    jsys = complete(
        jump_model(
            rs; name, combinatoric_ratelaws, checks,
            expand_catalyst_funs, save_positions
        )
    )
    # Use Dict{Any,Any} to prevent type promotion during merge (MTK converts to this anyway).
    op = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))

    # Auto-detect integer u0 and set u0_eltype if not already provided.
    if !haskey(kwargs, :u0_eltype)
        use_int, int_eltype = _should_use_int_eltype(jsys, u0)
        if use_int
            return JumpProblem(jsys, op, tspan; save_positions, u0_eltype = int_eltype, kwargs...)
        end
    end

    return JumpProblem(jsys, op, tspan; save_positions, kwargs...)
end

"""
    HybridProblem(rs::ReactionSystem, u0, tspan, p = nothing;
                  physical_scales = nothing, default_scale = PhysicalScale.Jump, ...)

Create a problem from a [`ReactionSystem`](@ref) with per-reaction scale control.

This function uses `hybrid_model` internally and respects per-reaction
`PhysicalScale` metadata as well as `physical_scales` kwarg overrides.

The return type depends on which reaction scales are present:
- Pure ODE (only ODE-scale reactions) → `ODEProblem`
- Pure SDE or ODE+SDE (no jumps) → `SDEProblem`
- Any jumps present (ODE+Jump, SDE+Jump, ODE+SDE+Jump) → `JumpProblem`

For SDE+Jump combinations, the returned `JumpProblem` wraps an `SDEProblem` internally.

# Arguments
- `rs`: The ReactionSystem to convert.
- `u0`: Initial conditions as a mapping (e.g., `[:S => 100.0, :P => 0.0]`).
- `tspan`: Time span as a tuple (e.g., `(0.0, 10.0)`).
- `p`: Parameters as a mapping (e.g., `[:k1 => 1.0, :k2 => 0.5]`).

# Keyword Arguments
- `physical_scales = nothing`: Per-reaction scale overrides. Can be an iterable of
  `index => PhysicalScale` pairs.
- `default_scale = PhysicalScale.Jump`: Fallback for reactions with `PhysicalScale.Auto`.
  Defaults to `Jump` so that only reactions explicitly tagged as ODE/SDE are treated as continuous.
- `combinatoric_ratelaws = get_combinatoric_ratelaws(rs)`: Use factorial/binomial scaling.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `save_positions = (true, true)`: For VariableRateJumps, save before/after jump.
- `mtkcompile = false`: Apply structural simplification (required for algebraic equations).
- `use_jump_ratelaws = false`: if `true`, both drift and diffusion use the jump/stochastic
  rate law (binomials) instead of the ODE rate law (powers). This gives the mathematically
  correct CLE derived from the CME when species populations are integers. Applies to all
  ODE-scale and SDE-scale reactions; jump-scale reactions are unaffected.
- Other kwargs passed to the underlying problem constructor.

# Returns
- `ODEProblem` if all reactions are ODE-scale
- `SDEProblem` if reactions are ODE/SDE-scale with no jumps
- `JumpProblem` if any jumps are present (wrapping `ODEProblem` for ODE+Jump, or `SDEProblem` for SDE+Jump)

# Example
```julia
# Hybrid ODE+Jump system
rn = @reaction_network begin
    k1, S --> P, [physical_scale = PhysicalScale.ODE]
    k2, P --> S, [physical_scale = PhysicalScale.Jump]
end
prob = HybridProblem(rn, [:S => 100.0, :P => 0.0], (0.0, 10.0), [:k1 => 1.0, :k2 => 0.5])
sol = solve(prob, Tsit5())

# Pure ODE via HybridProblem
prob_ode = HybridProblem(rn, [:S => 100.0, :P => 0.0], (0.0, 10.0), [:k1 => 1.0, :k2 => 0.5];
    default_scale = PhysicalScale.ODE)
sol_ode = solve(prob_ode, Tsit5())

# SDE+Jump hybrid system (requires SDE solver like SRIW1 from StochasticDiffEq)
rn_sde_jump = @reaction_network begin
    k1, S --> P, [physical_scale = PhysicalScale.SDE]
    k2, P --> S, [physical_scale = PhysicalScale.Jump]
end
prob_sde_jump = HybridProblem(rn_sde_jump, [:S => 100.0, :P => 0.0], (0.0, 10.0), [:k1 => 1.0, :k2 => 0.5])
# prob_sde_jump.prob isa SDEProblem  # true - JumpProblem wraps SDEProblem
sol = solve(prob_sde_jump, SRIW1())
```
"""
function HybridProblem(
        rs::ReactionSystem, u0, tspan,
        p = DiffEqBase.NullParameters();
        name = nameof(rs),
        physical_scales = nothing,
        default_scale = PhysicalScale.Jump,
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        expand_catalyst_funs = nothing,
        save_positions = (true, true),
        checks = false,
        mtkcompile = false,
        use_jump_ratelaws = false,
        kwargs...
    )
    # Determine which scale types are present.
    flatrs = Catalyst.flatten(rs)
    resolved_scales = merge_physical_scales(reactions(flatrs), physical_scales, default_scale)
    has_ode, has_sde, has_jump = detect_scale_types(resolved_scales)

    # Also check for user-provided brownians/poissonians/jumps in the ReactionSystem.
    user_has_sde = !isempty(MT.brownians(flatrs))
    user_has_poissonian = !isempty(MT.poissonians(flatrs))
    user_has_jump = !isempty(MT.jumps(flatrs))

    # Combine with reaction-detected scales
    has_sde = has_sde || user_has_sde
    has_jump = has_jump || user_has_jump || user_has_poissonian

    # Build the unified System from the flattened ReactionSystem.
    sys = hybrid_model(
        flatrs; name, physical_scales, default_scale,
        combinatoric_ratelaws, expand_catalyst_funs, save_positions, checks,
        use_jump_ratelaws
    )

    # Build problem conditions (u0 + p merged).
    # Use Dict{Any,Any} to prevent type promotion during merge (MTK converts to this anyway).
    prob_cond = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))

    if has_jump
        # Any jumps present → JumpProblem (wrapping ODEProblem or SDEProblem as needed)
        # For SDE+Jump: mtkcompile converts brownians → noise_eqs via extract_brownians_to_noise_eqs
        # For poissonians: mtkcompile converts poissonians → ConstantRateJump/VariableRateJump
        # For pure Jump: complete is sufficient (avoids unnecessary mtkcompile overhead)
        sys = (has_sde || user_has_poissonian) ? MT.mtkcompile(sys) : complete(sys)

        # For pure jump over DiscreteProblem, preserve integer u0 types.
        if !has_ode && !has_sde && !haskey(kwargs, :u0_eltype)
            use_int, int_eltype = _should_use_int_eltype(sys, u0)
            if use_int
                return JumpProblem(sys, prob_cond, tspan; save_positions, u0_eltype = int_eltype, kwargs...)
            end
        end

        return JumpProblem(sys, prob_cond, tspan; save_positions, kwargs...)

    elseif has_sde
        # SDE (with or without ODE) → SDEProblem
        # using Brownian variables for SDEs, so mtkcompile is always needed
        sys = MT.mtkcompile(sys)
        return SDEProblem(sys, prob_cond, tspan; kwargs...)

    else
        # Pure ODE → ODEProblem
        if mtkcompile
            sys = MT.mtkcompile(sys)
        elseif has_alg_equations(flatrs)
            error("The input ReactionSystem has algebraic equations. This requires setting `mtkcompile = true` within `HybridProblem` call.")
        else
            sys = complete(sys)
        end
        return ODEProblem(sys, prob_cond, tspan; kwargs...)
    end
end

"""
    SteadyStateProblem(rs::ReactionSystem, u0, p = NullParameters(), args...;
        check_length = false, name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = false, include_zero_odes = true, checks = false,
        expand_catalyst_funs = nothing, mtkcompile = false, kwargs...)

Create a `SteadyStateProblem` from a [`ReactionSystem`](@ref).

This constructor builds an ODE representation with [`ode_model`](@ref) and then
constructs a SciML steady-state problem from it.

# Arguments
- `rs`: Reaction system whose ODE steady states should be computed.
- `u0`: Initial condition or steady-state guess.
- `p`: Parameter map or vector.

# Keyword Arguments
- `combinatoric_ratelaws`: Use combinatoric mass-action rate laws.
- `expand_catalyst_funs`: By default (`nothing`), keep Hill calls and expand `mm` and `mmr`.
  Use `true` to expand all five functions or `false` to keep them all.
- `remove_conserved`: Eliminate conservation laws before problem construction.
- `mtkcompile`: Apply structural simplification before problem construction.
- `kwargs...`: Forwarded to the underlying `SteadyStateProblem` constructor.

# Returns
A `SteadyStateProblem` for ODE-based steady-state solving.

# Examples
```julia
rn = @reaction_network begin
    (p, d), 0 <--> X
end
ssprob = SteadyStateProblem(rn, [:X => 1.0], [:p => 2.0, :d => 1.0])
```
"""
function DiffEqBase.SteadyStateProblem(
        rs::ReactionSystem, u0,
        p = DiffEqBase.NullParameters(), args...;
        check_length = false, name = nameof(rs),
        combinatoric_ratelaws = get_combinatoric_ratelaws(rs),
        remove_conserved = false, include_zero_odes = true, checks = false,
        expand_catalyst_funs = nothing, mtkcompile = false, kwargs...
    )
    osys = ode_model(
        rs; name, combinatoric_ratelaws, include_zero_odes, checks,
        remove_conserved, expand_catalyst_funs
    )

    # Handles potential differential algebraic equations (which requires `mtkcompile`).
    if mtkcompile
        (osys = MT.mtkcompile(osys))
    elseif has_alg_equations(rs)
        error("The input ReactionSystem has algebraic equations. This requires setting `mtkcompile = true` within `ODEProblem` call.")
    else
        osys = complete(osys)
    end

    prob_cond = (p isa DiffEqBase.NullParameters) ? u0 : merge(Dict{Any, Any}(u0), Dict{Any, Any}(p))
    return SteadyStateProblem(osys, prob_cond, args...; check_length, kwargs...)
end

### Symbolic Variable/Symbol Conversions ###

# convert symbol of the form :sys.a.b.c to a symbolic a.b.c
function _symbol_to_var(sys, sym)
    if hasproperty(sys, sym)
        var = getproperty(sys, sym, namespace = false)
    else
        strs = split(String(sym), MT.NAMESPACE_SEPARATOR)   # need to check if this should be split of not!!!
        if length(strs) > 1
            var = getproperty(sys, Symbol(strs[1]), namespace = false)
            for str in view(strs, 2:length(strs))
                var = getproperty(var, Symbol(str), namespace = true)
            end
        else
            throw(ArgumentError("System $(nameof(sys)): variable $sym does not exist"))
        end
    end
    return var
end

"""
    symmap_to_varmap(sys, symmap)

Given a system and map of `Symbol`s to values, generate a map from corresponding symbolic
variables or parameters to values that can be used to pass initial conditions and parameter
mappings.

For example,
```julia
sir = @reaction_network sir begin
    β, S + I --> 2I
    ν, I --> R
end
subsys = @reaction_network subsys begin
    k, A --> B
end
@named sys = compose(sir, [subsys])
```
gives
```
Model sys with 3 equations
Unknowns (5):
  S(t)
  I(t)
  R(t)
  subsys₊A(t)
  subsys₊B(t)
Parameters (3):
  β
  ν
  subsys₊k
```
to specify initial condition and parameter mappings from *symbols* we can use
```julia
symmap = [:S => 1.0, :I => 1.0, :R => 1.0, :subsys₊A => 1.0, :subsys₊B => 1.0]
u0map  = symmap_to_varmap(sys, symmap)
pmap   = symmap_to_varmap(sys, [:β => 1.0, :ν => 1.0, :subsys₊k => 1.0])
```
`u0map` and `pmap` can then be used as input to various problem types.

Notes:
- Any `Symbol`, `sym`, within `symmap` must be a valid field of `sys`. i.e.
  `sys.sym` must be defined.
"""
function symmap_to_varmap(sys, symmap::Tuple)
    if all(p -> p isa Pair{Symbol}, symmap)
        return ((_symbol_to_var(sys, sym) => val for (sym, val) in symmap)...,)
    else  # if not all entries map a symbol to value pass through
        return symmap
    end
end

function symmap_to_varmap(sys, symmap::AbstractArray{Pair{Symbol, T}}) where {T}
    return [_symbol_to_var(sys, sym) => val for (sym, val) in symmap]
end

function symmap_to_varmap(sys, symmap::Dict{Symbol, T}) where {T}
    return Dict(_symbol_to_var(sys, sym) => val for (sym, val) in symmap)
end

# don't permute any other types and let varmap_to_vars handle erroring
symmap_to_varmap(sys, symmap) = symmap
#error("symmap_to_varmap requires a Dict, AbstractArray or Tuple to map Symbols to values.")

### Other Conversion-related Functions ###

"""
    to_multivariate_poly(polyeqs::AbstractVector{SymbolicT})

Convert the given system of polynomial equations to multivariate polynomial representation.
For example, this can be used in HomotopyContinuation.jl functions.
"""
function to_multivariate_poly(polyeqs::AbstractVector{Symbolics.SymbolicT})
    @assert length(polyeqs) >= 1 "At least one expression must be passed to `multivariate_poly`."

    poly_to_bs = Dict{SymbolicUtils.PolyVarT, Symbolics.SymbolicT}()
    bs_to_poly = Dict{Symbolics.SymbolicT, SymbolicUtils.PolyVarT}()
    ps = map(polyeqs) do x
        if iscall(x) && operation(x) == (/)
            error("We should not be able to get here, please contact the package authors.")
        else
            SymbolicUtils.to_poly!(poly_to_bs, bs_to_poly, x, false)
        end
    end

    return ps
end
