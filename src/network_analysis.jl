### Reaction Complex Handling ###

# Checks if a reaction has integer stoichiometry. Used to detect and error on
# non-integer stoichiometry in network analysis functions.
function has_integer_stoichiometry(rx::Reaction)
    return (eltype(rx.substoich) <: Integer) && (eltype(rx.prodstoich) <: Integer)
end

# Helper function to check all reactions for integer stoichiometry and throw an informative error.
function check_integer_stoichiometry(rn::ReactionSystem)
    rxs = reactions(rn)
    nonint_rxs = filter(!has_integer_stoichiometry, rxs)
    if !isempty(nonint_rxs)
        rx_strs = ["  $rx" for rx in nonint_rxs]
        error(
            "Network analysis functions require integer stoichiometric coefficients, " *
                "but the following reaction(s) have non-integer stoichiometry:\n" *
                join(rx_strs, "\n") *
                "\n\nNon-integer stoichiometry is not currently supported for " *
                "network analysis functions."
        )
    end
    return nothing
end

# get the species indices and stoichiometry while filtering out constant species.
function filter_constspecs(specs, stoich::AbstractVector{V}, smap) where {V <: Integer}
    isempty(specs) && (return Vector{Int}(), Vector{V}())

    if any(isconstant, specs)
        ids = Vector{Int}()
        filtered_stoich = Vector{V}()
        for (i, s) in enumerate(specs)
            if !isconstant(s)
                push!(ids, smap[s])
                push!(filtered_stoich, stoich[i])
            end
        end
    else
        ids = map(Base.Fix1(getindex, smap), specs)
        filtered_stoich = copy(stoich)
    end
    return ids, filtered_stoich
end

"""
    reactioncomplexmap(rn::ReactionSystem)

Find each [`ReactionComplex`](@ref) within the specified system, constructing a mapping from
the complex to vectors that indicate which reactions it appears in as substrates and
products.

Notes:
- Each [`ReactionComplex`](@ref) is mapped to a vector of pairs, with each pair having the
  form `reactionidx => ± 1`, where `-1` indicates the complex appears as a substrate and
  `+1` as a product in the reaction with integer label `reactionidx`.
- Constant species are ignored as part of a complex. i.e. if species `A` is constant then
  the reaction `A + B --> C + D` is considered to consist of the complexes `B` and `C + D`.
  Likewise `A --> B` would be treated as the same as `0 --> B`.
"""
function reactioncomplexmap(rn::ReactionSystem)
    isempty(get_systems(rn)) ||
        error("reactioncomplexmap does not currently support subsystems.")

    # check if previously calculated and hence cached
    nps = get_networkproperties(rn)
    !isempty(nps.complextorxsmap) && return nps.complextorxsmap
    complextorxsmap = nps.complextorxsmap

    # Check for non-integer stoichiometry.
    check_integer_stoichiometry(rn)

    rxs = reactions(rn)
    smap = speciesmap(rn)
    numreactions(rn) > 0 ||
        error("There must be at least one reaction to find reaction complexes.")
    for (i, rx) in enumerate(rxs)
        subids, substoich = filter_constspecs(rx.substrates, rx.substoich, smap)
        subrc = sort!(ReactionComplex(subids, substoich))
        if haskey(complextorxsmap, subrc)
            push!(complextorxsmap[subrc], i => -1)
        else
            complextorxsmap[subrc] = [i => -1]
        end

        prodids, prodstoich = filter_constspecs(rx.products, rx.prodstoich, smap)
        prodrc = sort!(ReactionComplex(prodids, prodstoich))
        if haskey(complextorxsmap, prodrc)
            push!(complextorxsmap[prodrc], i => 1)
        else
            complextorxsmap[prodrc] = [i => 1]
        end
    end
    return complextorxsmap
end

@doc raw"""
    reactioncomplexes(network::ReactionSystem; sparse=false)

Calculate the reaction complexes and complex incidence matrix for the given
[`ReactionSystem`](@ref).

Notes:
- returns a pair of a vector of [`ReactionComplex`](@ref)s and the complex incidence matrix.
- An empty [`ReactionComplex`](@ref) denotes the null (∅) state (from reactions like ∅ -> A
  or A -> ∅).
- Constant species are ignored in generating a reaction complex. i.e. if A is constant then
  A --> B consists of the complexes ∅ and B.
- The complex incidence matrix, ``B``, is number of complexes by number of reactions with
```math
B_{i j} = \begin{cases}
-1, &\text{if the i'th complex is the substrate of the j'th reaction},\\
1, &\text{if the i'th complex is the product of the j'th reaction},\\
0, &\text{otherwise.}
\end{cases}
```
- Set sparse=true for a sparse matrix representation of the incidence matrix
"""
function reactioncomplexes(rn::ReactionSystem; sparse = false)
    isempty(get_systems(rn)) ||
        error("reactioncomplexes does not currently support subsystems.")
    nps = get_networkproperties(rn)
    if isempty(nps.complexes) || (sparse != issparse(nps.complexes))
        complextorxsmap = reactioncomplexmap(rn)
        nps.complexes,
            nps.incidencemat = if sparse
            reactioncomplexes(SparseMatrixCSC{Int, Int}, rn, complextorxsmap)
        else
            reactioncomplexes(Matrix{Int}, rn, complextorxsmap)
        end
    end
    return nps.complexes, nps.incidencemat
end

function reactioncomplexes(
        ::Type{SparseMatrixCSC{Int, Int}}, rn::ReactionSystem,
        complextorxsmap
    )
    complexes = collect(keys(complextorxsmap))
    Is = Int[]
    Js = Int[]
    Vs = Int[]
    for (i, c) in enumerate(complexes)
        for (j, σ) in complextorxsmap[c]
            push!(Is, i)
            push!(Js, j)
            push!(Vs, σ)
        end
    end
    B = sparse(Is, Js, Vs, length(complexes), numreactions(rn))
    return complexes, B
end

function reactioncomplexes(::Type{Matrix{Int}}, rn::ReactionSystem, complextorxsmap)
    complexes = collect(keys(complextorxsmap))
    B = zeros(Int, length(complexes), numreactions(rn))
    for (i, c) in enumerate(complexes)
        for (j, σ) in complextorxsmap[c]
            B[i, j] = σ
        end
    end
    return complexes, B
end

"""
    incidencemat(rn::ReactionSystem; sparse=false)

Calculate the incidence matrix of `rn`, see [`reactioncomplexes`](@ref).

Notes:
- Is cached in `rn` so that future calls, assuming the same sparsity, will also be fast.
"""
incidencemat(rn::ReactionSystem; sparse = false) = reactioncomplexes(rn; sparse)[2]

"""
    complexstoichmat(network::ReactionSystem; sparse=false)

Given a [`ReactionSystem`](@ref) and vector of reaction complexes, return a
matrix with positive entries of size number of species by number of complexes,
where the non-zero positive entries in the kth column denote stoichiometric
coefficients of the species participating in the kth reaction complex.

Notes:
- Set sparse=true for a sparse matrix representation
"""
function complexstoichmat(rn::ReactionSystem; sparse = false)
    isempty(get_systems(rn)) ||
        error("complexstoichmat does not currently support subsystems.")
    nps = get_networkproperties(rn)
    if isempty(nps.complexstoichmat) || (sparse != issparse(nps.complexstoichmat))
        nps.complexstoichmat = if sparse
            complexstoichmat(SparseMatrixCSC{Int, Int}, rn, keys(reactioncomplexmap(rn)))
        else
            complexstoichmat(Matrix{Int}, rn, keys(reactioncomplexmap(rn)))
        end
    end
    return nps.complexstoichmat
end

function complexstoichmat(::Type{SparseMatrixCSC{Int, Int}}, rn::ReactionSystem, rcs)
    Is = Int[]
    Js = Int[]
    Vs = Int[]
    for (i, rc) in enumerate(rcs)
        for rcel in rc
            push!(Is, rcel.speciesid)
            push!(Js, i)
            push!(Vs, rcel.speciesstoich)
        end
    end
    return Z = sparse(Is, Js, Vs, numspecies(rn), length(rcs))
end

function complexstoichmat(::Type{Matrix{Int}}, rn::ReactionSystem, rcs)
    Z = zeros(Int, numspecies(rn), length(rcs))
    for (i, rc) in enumerate(rcs)
        for rcel in rc
            Z[rcel.speciesid, i] = rcel.speciesstoich
        end
    end
    return Z
end

@doc raw"""
    laplacianmat(rn::ReactionSystem, pmap=Dict(); sparse=false)

Return the negative of the graph Laplacian of the reaction network. The ODE system of a chemical reaction network can be factorized as ``\frac{dx}{dt} = Y A_k Φ(x)``, where ``Y`` is the [`complexstoichmat`](@ref) and ``A_k`` is the negative of the graph Laplacian, and ``Φ`` is the [`massactionvector`](@ref). ``A_k`` is an n-by-n matrix, where n is the number of complexes, where ``A_{ij} = k_{ij}`` if a reaction exists between the two complexes and 0 otherwise.

Returns a symbolic matrix by default, but will return a numerical matrix if parameter values are specified via pmap.

**Warning**: Unlike other Catalyst functions, the `laplacianmat` function will return a `Matrix{Num}` in the symbolic case. This is to allow easier computation of the matrix decomposition of the ODEs, and to ensure that multiplying the sparse form of the matrix will work.
"""
function laplacianmat(rn::ReactionSystem, pmap::Dict = Dict(); sparse = false)
    D = incidencemat(rn; sparse)
    K = fluxmat(rn, pmap; sparse)
    return D * K
end

@doc raw"""
    fluxmat(rn::ReactionSystem, pmap = Dict(); sparse=false)

Return an r×c matrix ``K`` such that, if complex ``j`` is the substrate complex of reaction ``i``, then ``K_{ij} = k``, the rate constant for this reaction. Mostly a helper function for the network Laplacian, [`laplacianmat`](@ref). Has the useful property that ``\frac{dx}{dt} = S*K*Φ(x)``, where S is the [`netstoichmat`](@ref) or net stoichiometry matrix and ``Φ(x)`` is the [`massactionvector`](@ref).
    Returns a symbolic matrix by default, but will return a numerical matrix if rate constants are specified as a `Tuple`, `Vector`, or `Dict` of symbol-value pairs via `pmap`.

**Warning**: Unlike other Catalyst functions, the `fluxmat` function will return a `Matrix{Num}` in the symbolic case. This is to allow easier computation of the matrix decomposition of the ODEs, and to ensure that multiplying the sparse form of the matrix will work.
"""
function fluxmat(rn::ReactionSystem, pmap::Dict = Dict(); sparse = false)
    deps = Set{SymbolicT}()
    for (i, rx) in enumerate(reactions(rn))
        empty!(deps)
        get_variables!(deps, rx.rate, species(rn))
        (!isempty(deps)) &&
            (error("Reaction $rx's rate constant depends on species $(join(deps, ", ")). `fluxmat` cannot support rate constants of this form."))
    end

    rates = if isempty(pmap)
        reactionrates(rn)
    else
        substitutevals(rn, pmap, parameters(rn), reactionrates(rn))
    end

    rcmap = reactioncomplexmap(rn)
    mtype = eltype(rates) <: SymbolicT ? Num : eltype(rates)
    if sparse
        return fluxmat(SparseMatrixCSC{mtype, Int}, rcmap, rates)
    else
        return fluxmat(Matrix{mtype}, rcmap, rates)
    end
end

function fluxmat(::Type{SparseMatrixCSC{T, Int}}, rcmap, rates) where {T}
    Is = Int[]
    Js = Int[]
    Vs = T[]
    for (i, (complex, rxs)) in enumerate(rcmap)
        for (rx, dir) in rxs
            dir == -1 && begin
                push!(Is, rx)
                push!(Js, i)
                push!(Vs, rates[rx])
            end
        end
    end
    return Z = sparse(Is, Js, Vs, length(rates), length(rcmap))
end

function fluxmat(::Type{Matrix{T}}, rcmap, rates) where {T}
    nr = length(rates)
    nc = length(rcmap)
    K = zeros(T, nr, nc)
    for (i, (complex, rxs)) in enumerate(rcmap)
        for (rx, dir) in rxs
            dir == -1 && (K[rx, i] = rates[rx])
        end
    end
    return K
end

function fluxmat(rn::ReactionSystem, pmap::Vector)
    pdict = Dict(pmap)
    return fluxmat(rn, pdict)
end

function fluxmat(rn::ReactionSystem, pmap::Tuple)
    pdict = Dict(pmap)
    return fluxmat(rn, pdict)
end

# Helper to substitute values into a (vector of) symbolic expressions. The syms are the symbols to substitute and the symexprs are the expressions to substitute into.
function substitutevals(rn::ReactionSystem, map::Dict, syms, symexprs)
    length(map) != length(syms) &&
        error("Incorrect number of parameter-value pairs were specified.")
    map = symmap_to_varmap(rn, map)
    map = Dict(value(k) => v for (k, v) in map)
    return vals = [value(substitute(expr, map)) for expr in symexprs]
end

"""
    massactionvector(rn::ReactionSystem, scmap = Dict(); combinatoric_ratelaws = true)

Return the vector whose entries correspond to the "mass action products" of each complex. For example, given the complex A + B, the corresponding entry of the vector would be ``A*B``, and for the complex 2X + Y, the corresponding entry would be ``X^2*Y``. The ODE system of a chemical reaction network can be factorized as ``\frac{dx}{dt} = Y A_k Φ(x)``, where ``Y`` is the [`complexstoichmat`](@ref) and ``A_k`` is the negative of the [`laplacianmat`](@ref). This utility returns ``Φ(x)``.

Returns a symbolic vector by default, but will return a numerical vector if species concentrations are specified as a tuple, vector, or dictionary via scmap.

If the `combinatoric_ratelaws` option is set, will include prefactors for that (see [introduction to Catalyst's rate laws](@ref introduction_to_catalyst_ratelaws). Will default to the default for the system.

**Warning**: Unlike other Catalyst functions, the `massactionvector` function will return a `Vector{Num}` in the symbolic case. This is to allow easier computation of the matrix decomposition of the ODEs.
"""
function massactionvector(
        rn::ReactionSystem, scmap::Dict = Dict();
        combinatoric_ratelaws = Catalyst.get_combinatoric_ratelaws(rn)
    )
    r = numreactions(rn)
    rxs = reactions(rn)
    sm = speciesmap(rn)

    for rx in rxs
        !ismassaction(rx, rn) &&
            error("The supplied ReactionSystem has non-mass action reaction $rx. The `massactionvector` can only be constructed for mass action networks.")
    end

    specs = if isempty(scmap)
        species(rn)
    else
        substitutevals(rn, scmap, species(rn), species(rn))
    end

    if !all(r -> ismassaction(r, rn), rxs)
        error("The supplied ReactionSystem has reactions that are not ismassaction. The mass action vector is only defined for pure mass action networks.")
    end

    vtype = eltype(specs) <: SymbolicT ? Num : eltype(specs)
    Φ = Vector{vtype}()
    rcmap = reactioncomplexmap(rn)
    for comp in keys(reactioncomplexmap(rn))
        subs = map(ce -> getfield(ce, :speciesid), comp)
        stoich = map(ce -> getfield(ce, :speciesstoich), comp)
        maprod = prod(vtype[specs[s]^α for (s, α) in zip(subs, stoich)])
        combinatoric_ratelaws && (maprod /= prod(map(factorial, stoich)))
        push!(Φ, maprod)
    end

    return Φ
end

function massactionvector(
        rn::ReactionSystem, scmap::Tuple;
        combinatoric_ratelaws = Catalyst.get_combinatoric_ratelaws(rn)
    )
    sdict = Dict(scmap)
    return massactionvector(rn, sdict; combinatoric_ratelaws)
end

function massactionvector(
        rn::ReactionSystem, scmap::Vector;
        combinatoric_ratelaws = Catalyst.get_combinatoric_ratelaws(rn)
    )
    sdict = Dict(scmap)
    return massactionvector(rn, sdict; combinatoric_ratelaws)
end

@doc raw"""
    complexoutgoingmat(network::ReactionSystem; sparse=false)

Given a [`ReactionSystem`](@ref) and complex incidence matrix, ``B``, return a
matrix of size num of complexes by num of reactions that identifies substrate
complexes.

Notes:
- The complex outgoing matrix, ``\Delta``, is defined by
```math
\Delta_{i j} = \begin{cases}
    = 0,    &\text{if } B_{i j} = 1, \\
    = B_{i j}, &\text{otherwise.}
\end{cases}
```
- Set sparse=true for a sparse matrix representation
"""
function complexoutgoingmat(rn::ReactionSystem; sparse = false)
    isempty(get_systems(rn)) ||
        error("complexoutgoingmat does not currently support subsystems.")
    nps = get_networkproperties(rn)
    if isempty(nps.complexoutgoingmat) || (sparse != issparse(nps.complexoutgoingmat))
        B = reactioncomplexes(rn, sparse = sparse)[2]
        nps.complexoutgoingmat = if sparse
            complexoutgoingmat(SparseMatrixCSC{Int, Int}, rn, B)
        else
            complexoutgoingmat(Matrix{Int}, rn, B)
        end
    end
    return nps.complexoutgoingmat
end

function complexoutgoingmat(::Type{SparseMatrixCSC{Int, Int}}, rn::ReactionSystem, B)
    n = size(B, 2)
    rows = rowvals(B)
    vals = nonzeros(B)
    Is = Int[]
    Js = Int[]
    Vs = Int[]
    sizehint!(Is, div(length(vals), 2))
    sizehint!(Js, div(length(vals), 2))
    sizehint!(Vs, div(length(vals), 2))
    for j in 1:n
        for i in nzrange(B, j)
            if vals[i] != one(eltype(vals))
                push!(Is, rows[i])
                push!(Js, j)
                push!(Vs, vals[i])
            end
        end
    end
    return sparse(Is, Js, Vs, size(B, 1), size(B, 2))
end

function complexoutgoingmat(::Type{Matrix{Int}}, rn::ReactionSystem, B)
    Δ = copy(B)
    for (I, b) in pairs(Δ)
        (b == 1) && (Δ[I] = 0)
    end
    return Δ
end

"""
    incidencematgraph(rn::ReactionSystem)

Construct a directed simple graph where nodes correspond to reaction complexes and directed
edges to reactions converting between two complexes.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
incidencematgraph(sir)
```
"""
function incidencematgraph(rn::ReactionSystem)
    nps = get_networkproperties(rn)
    if Graphs.nv(nps.incidencegraph) == 0
        isempty(nps.incidencemat) && reactioncomplexes(rn)
        nps.incidencegraph = incidencematgraph(nps.incidencemat)
    end
    return nps.incidencegraph
end

function incidencematgraph(incidencemat::Matrix{Int})
    @assert all(∈([-1, 0, 1]), incidencemat)
    n = size(incidencemat, 1)  # no. of nodes/complexes
    graph = Graphs.DiGraph(n)
    for col in eachcol(incidencemat)
        src = 0
        dst = 0
        for i in eachindex(col)
            (col[i] == -1) && (src = i)
            (col[i] == 1) && (dst = i)
            (src != 0) && (dst != 0) && break
        end
        Graphs.add_edge!(graph, src, dst)
    end
    return graph
end

function incidencematgraph(incidencemat::SparseMatrixCSC{Int, Int})
    @assert all(∈([-1, 0, 1]), incidencemat)
    m, n = size(incidencemat)
    graph = Graphs.DiGraph(m)
    rows = rowvals(incidencemat)
    vals = nonzeros(incidencemat)
    for j in 1:n
        inds = nzrange(incidencemat, j)
        row = rows[inds]
        val = vals[inds]
        if val[1] == -1
            Graphs.add_edge!(graph, row[1], row[2])
        else
            Graphs.add_edge!(graph, row[2], row[1])
        end
    end
    return graph
end

"""
    species_reaction_graph(rn::ReactionSystem)

Construct a directed simple graph where there are two types of nodes: species and reactions.
An edge from a species *s* to reaction *r* indicates that *s* is a reactant for *r*, and
an edge from a reaction *r* to a species *s* indicates that *s* is a product of *r*. By
default, the species vertices are listed first, so the first *n* indices correspond to
species nodes.

Notes:
- This is equivalent to the Petri net representation of a chemical reaction network.
- The graph always has `numspecies(rn) + numreactions(rn)` vertices, with vertex
  `numspecies(rn) + i` corresponding to the `i`th reaction of `reactions(rn)`.
- Constant species are not included in the graph, as their contribution is treated as part
  of the rate constant. i.e. if species `A` is constant then the reaction `A + B --> C`
  contributes the same edges as `B --> C`.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
species_reaction_graph(sir)
```
"""
function species_reaction_graph(rn::ReactionSystem)
    specs = species(rn)
    rxs = reactions(rn)
    sm = speciesmap(rn)
    s = length(specs)

    # Pre-size so that there is always a vertex for every species and reaction.
    srg = Graphs.SimpleDiGraph(s + numreactions(rn))
    for (i, rx) in enumerate(rxs)
        for spec in rx.substrates
            !isconstant(spec) && Graphs.add_edge!(srg, sm[spec], s + i)
        end
        for spec in rx.products
            !isconstant(spec) && Graphs.add_edge!(srg, s + i, sm[spec])
        end
    end
    return srg
end

### Linkage, Deficiency, Reversibility ###

"""
    linkageclasses(rn::ReactionSystem)

Given the incidence graph of a reaction network, return a vector of the
connected components of the graph (i.e. sub-groups of reaction complexes that
are connected in the incidence graph).

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
linkageclasses(sir)
```
gives
```julia
2-element Vector{Vector{Int64}}:
 [1, 2]
 [3, 4]
```
"""
function linkageclasses(rn::ReactionSystem)
    nps = get_networkproperties(rn)
    if isempty(nps.linkageclasses)
        nps.linkageclasses = linkageclasses(incidencematgraph(rn))
    end
    return nps.linkageclasses
end

linkageclasses(incidencegraph) = Graphs.connected_components(incidencegraph)

"""
    stronglinkageclasses(rn::ReactionSystem)

Return the strongly connected components of a reaction network's incidence
graph.

Each returned vector contains the indices of reaction complexes for which every
complex in the component is reachable from every other complex in that
component.

# Examples
```julia
rn = @reaction_network begin
    (k1, k2), A <--> B
    k3, B --> C
end
stronglinkageclasses(rn)
```
"""
function stronglinkageclasses(rn::ReactionSystem)
    nps = get_networkproperties(rn)
    if isempty(nps.stronglinkageclasses)
        nps.stronglinkageclasses = stronglinkageclasses(incidencematgraph(rn))
    end
    return nps.stronglinkageclasses
end

stronglinkageclasses(incidencegraph) = Graphs.strongly_connected_components(incidencegraph)

"""
    terminallinkageclasses(rn::ReactionSystem)

Return the terminal strong linkage classes of a reaction network.

A terminal linkage class is strongly connected and has no outgoing reaction to a
complex outside the class.

# Examples
```julia
rn = @reaction_network begin
    (k1, k2), A <--> B
    k3, B --> C
end
terminallinkageclasses(rn)
```
"""
function terminallinkageclasses(rn::ReactionSystem)
    nps = get_networkproperties(rn)
    if isempty(nps.terminallinkageclasses)
        slcs = stronglinkageclasses(rn)
        tslcs = filter(lc -> isterminal(lc, rn), slcs)
        nps.terminallinkageclasses = tslcs
    end
    return nps.terminallinkageclasses
end

# Helper function for terminallinkageclasses. Given a linkage class and a reaction network, say whether the linkage class is terminal,
# i.e. all outgoing reactions from complexes in the linkage class produce a complex also in the linkage class
function isterminal(lc::Vector, rn::ReactionSystem)
    imat = incidencemat(rn)

    for r in 1:size(imat, 2)
        # Find the index of the reactant complex for a given reaction
        s = findfirst(==(-1), @view imat[:, r])

        # If the reactant complex is in the linkage class, check whether the product complex is also in the linkage class. If any of them are not, return false.
        if s in Set(lc)
            p = findfirst(==(1), @view imat[:, r])
            p in Set(lc) ? continue : return false
        end
    end
    return true
end

function isforestlike(rn::ReactionSystem)
    subnets = subnetworks(rn)
    nps = get_networkproperties(rn)

    isempty(nps.incidencemat) && reactioncomplexes(rn)
    sparseig = issparse(nps.incidencemat)
    for subnet in subnets
        nps = get_networkproperties(subnet)
        isempty(nps.incidencemat) && reactioncomplexes(subnet; sparse = sparseig)
    end
    return all(Graphs.is_tree ∘ SimpleGraph ∘ incidencematgraph, subnets)
end

@doc raw"""
    deficiency(rn::ReactionSystem)

Calculate the deficiency of a reaction network.

Here the deficiency, ``\delta``, of a network with ``n`` reaction complexes,
``\ell`` linkage classes and a rank ``s`` stoichiometric matrix is

```math
\delta = n - \ell - s
```

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
δ = deficiency(sir)
```
"""
function deficiency(rn::ReactionSystem)
    nps = get_networkproperties(rn)

    # Check if deficiency has been computed already (initialized to -1)
    if nps.deficiency == -1
        ig = incidencematgraph(rn)
        lc = linkageclasses(rn)
        conservationlaws(rn)
        r = nps.rank
        nps.deficiency = Graphs.nv(ig) - length(lc) - r
    end
    return nps.deficiency
end

# Used in the subsequent function.
function subnetworkmapping(linkageclass, allrxs, complextorxsmap, p)
    rxinds = sort!(
        collect(
            Set(
                rxidx for rcidx in linkageclass
                    for rxidx in complextorxsmap[rcidx]
            )
        )
    )
    rxs = allrxs[rxinds]
    specset = Set(s for rx in rxs for s in rx.substrates if !isconstant(s))
    for rx in rxs
        for product in rx.products
            !isconstant(product) && push!(specset, product)
        end
    end
    specs = collect(specset)
    newps = Set{eltype(p)}()
    for rx in rxs
        Symbolics.get_variables!(newps, rx.rate, p)
    end
    newps_vec = collect(newps)
    return rxs, specs, newps_vec   # reactions and species involved in reactions of subnetwork
end

"""
    subnetworks(rn::ReactionSystem)

Find subnetworks corresponding to each linkage class of the reaction network.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
subnetworks(sir)
```
"""
function subnetworks(rs::ReactionSystem)
    isempty(get_systems(rs)) || error("subnetworks does not currently support subsystems.")
    lcs = linkageclasses(rs)
    rxs = reactions(rs)
    p = parameters(rs)
    t = get_iv(rs)
    spatial_ivs = get_sivs(rs)
    complextorxsmap = [map(first, rcmap) for rcmap in values(reactioncomplexmap(rs))]
    subnetworks = Vector{ReactionSystem}()
    for i in 1:length(lcs)
        reacs, specs, newps = subnetworkmapping(lcs[i], rxs, complextorxsmap, p)
        newname = Symbol(nameof(rs), "_", i)
        push!(
            subnetworks,
            ReactionSystem(reacs, t, specs, newps; name = newname, spatial_ivs)
        )
    end
    return subnetworks
end

"""
    linkagedeficiencies(network::ReactionSystem)

Calculates the deficiency of each sub-reaction network within `network`.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
linkage_deficiencies = linkagedeficiencies(sir)
```
"""
function linkagedeficiencies(rs::ReactionSystem)
    lcs = linkageclasses(rs)
    subnets = subnetworks(rs)
    δ = zeros(Int, length(lcs))
    for (i, subnet) in enumerate(subnets)
        conservationlaws(subnet)
        nps = get_networkproperties(subnet)
        δ[i] = length(lcs[i]) - 1 - nps.rank
    end
    return δ
end

"""
    isreversible(rn::ReactionSystem)

Given a reaction network, returns if the network is reversible or not.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
isreversible(sir)
```
"""
function isreversible(rn::ReactionSystem)
    ig = incidencematgraph(rn)
    return Graphs.reverse(ig) == ig
end

"""
    isweaklyreversible(rn::ReactionSystem, subnetworks)

Determine if the reaction network with the given subnetworks is weakly reversible or not.

For example,
```julia
sir = @reaction_network SIR begin
    β, S + I --> 2I
    ν, I --> R
end
subnets = subnetworks(rn)
isweaklyreversible(rn, subnets)
```
"""
function isweaklyreversible(rn::ReactionSystem, subnets)
    nps = get_networkproperties(rn)
    isempty(nps.incidencemat) && reactioncomplexes(rn)
    sparseig = issparse(nps.incidencemat)

    for subnet in subnets
        subnps = get_networkproperties(subnet)
        isempty(subnps.incidencemat) && reactioncomplexes(subnet; sparse = sparseig)
    end

    # A network is weakly reversible if all of its subnetworks are strongly connected
    return all(Graphs.is_strongly_connected ∘ incidencematgraph, subnets)
end

### Conservation Laws ###

# Implements the `conserved` parameter metadata.
struct ConservedParameter end
Symbolics.option_to_metadata_type(::Val{:conserved}) = ConservedParameter

"""
isconserved(p)

Checks if the input parameter (`p`) is a conserved quantity (i.e. have the `conserved`)
metadata.
"""
isconserved(x::Num, args...) = isconserved(unwrap(x), args...)
function isconserved(x, default = false)
    if iscall(x) && operation(x) === getindex
        x = first(arguments(x))
    end
    return Symbolics.getmetadata(x, ConservedParameter, default)
end

"""
    conservedequations(rn::ReactionSystem)

Calculate symbolic equations from conservation laws, writing dependent variables as
functions of independent variables and the conservation law constants.

Notes:
- Caches the resulting equations in `rn`, so will be fast on subsequent calls.

Examples:
```@repl
rn = @reaction_network begin
    k, A + B --> C
    k2, C --> A + B
    end
conservedequations(rn)
```
gives
```
2-element Vector{Equation}:
 B(t) ~ A(t) + Γ[1]
 C(t) ~ Γ[2] - A(t)
```
"""
function conservedequations(rn::ReactionSystem)
    conservationlaws(rn)
    nps = get_networkproperties(rn)
    return nps.conservedeqs
end

"""
    conservationlaw_constants(rn::ReactionSystem)

Calculate symbolic equations from conservation laws, writing the conservation law constants
in terms of the dependent and independent variables.

Notes:
- Caches the resulting equations in `rn`, so will be fast on subsequent calls.

Examples:
```@julia
rn = @reaction_network begin
    k, A + B --> C
    k2, C --> A + B
    end
conservationlaw_constants(rn)
```
gives
```
2-element Vector{Equation}:
 Γ[1] ~ B(t) - A(t)
 Γ[2] ~ A(t) + C(t)
```
"""
function conservationlaw_constants(rn::ReactionSystem)
    conservationlaws(rn)
    nps = get_networkproperties(rn)
    return nps.constantdefs
end

"""
    conservationlaws(netstoichmat::AbstractMatrix)::Matrix

Given the net stoichiometry matrix of a reaction system, computes a matrix of
conservation laws, each represented as a row in the output.
"""
function conservationlaws(nsm::Matrix; col_order = nothing)
    conslaws = positive_nullspace(nsm'; col_order = col_order)
    return Matrix(conslaws)
end

# Used in the subsequent function.
function cache_conservationlaw_eqs!(rn::ReactionSystem, N::AbstractMatrix, col_order)
    nullity = size(N, 1)             # number of cons laws
    r = numspecies(rn) - nullity     # rank of the netstoichmat
    sts = species(rn)
    indepidxs = col_order[begin:r]
    indepspecs = sts[indepidxs]
    depidxs = col_order[(r + 1):end]
    depspecs = sts[depidxs]

    # Compute the rhs terms for each conservation constant.
    rhs_terms = Vector{SymbolicT}(undef, nullity)
    for (i, depidx) in enumerate(depidxs)
        scaleby = (N[i, depidx] != 1) ? N[i, depidx] : one(eltype(N))
        (scaleby != 0) ||
            error("Error, found a zero in the conservation law matrix where one was not expected.")
        coefs = @view N[i, indepidxs]
        rhs_terms[i] = sum(p -> p[1] / scaleby * p[2], zip(coefs, indepspecs))
    end

    # Declare the conservation constant parameters
    #`using guesses is for consistency and possibly faster initialisation
    guesses = [Initial(depspecs[i] + rhs_terms[i]) for i in 1:nullity]
    Γs = @parameters $(CONSERVED_CONSTANT_SYMBOL)[1:nullity] = missing [conserved = true, guess = guesses]
    constants = unwrap(only(Γs))

    # Creates the conservation constant and conservation equation equations.
    conservedeqs = [depspecs[i] ~ constants[i] - rhs_terms[i] for i in 1:nullity]
    constantdefs = [constants[i] ~ depspecs[i] + rhs_terms[i] for i in 1:nullity]

    # cache in the system
    nps = get_networkproperties(rn)
    nps.rank = r
    nps.nullity = nullity
    nps.indepspecs = Set(indepspecs)
    nps.depspecs = Set(depspecs)
    nps.conservedeqs = conservedeqs
    nps.constantdefs = constantdefs
    nps.conservedconst = constants
    nps.conservedconsts = [constants]

    return nothing
end

# Fills the conservation law cache from laws set with `set_conservationlaws`.
function cache_user_conservationlaw_eqs!(rn::ReactionSystem, spec::UserConservationLaws)
    C = spec.conservationmat
    nullity = size(C, 1)
    sts = species(rn)
    smap = speciesmap(rn)
    depidxs = [smap[s] for s in spec.depspecs]
    indepidxs = setdiff(eachindex(sts), depidxs)
    depspecs = sts[depidxs]
    indepspecs = sts[indepidxs]

    # Solve `C_dep * dep = consts - C_indep * indep` for the dependent species jointly.
    # Solved exactly, then stored as `Float64`, like the automatic path.
    # `set_conservationlaws` has already checked that `C_dep` is invertible.
    Cdep_inv = inv(Rational{Int}.(C[:, depidxs]))
    indep_coefs = Cdep_inv * C[:, indepidxs]
    conservedeqs = Vector{Equation}(undef, nullity)
    for k in 1:nullity
        rhs = zero(SymbolicT)
        for (i, c) in enumerate(spec.constants)
            iszero(Cdep_inv[k, i]) || (rhs += Float64(Cdep_inv[k, i]) * c)
        end
        for (j, s) in enumerate(indepspecs)
            iszero(indep_coefs[k, j]) || (rhs -= Float64(indep_coefs[k, j]) * s)
        end
        conservedeqs[k] = depspecs[k] ~ rhs
    end

    nps = get_networkproperties(rn)
    nps.conservationmat = copy(C)
    nps.rank = numspecies(rn) - nullity
    nps.nullity = nullity
    nps.indepspecs = Set(indepspecs)
    nps.depspecs = Set(depspecs)
    nps.conservedeqs = conservedeqs
    nps.constantdefs = copy(spec.constantdefs)
    nps.conservedconsts = copy(spec.constants)

    return nothing
end

"""
    conservationlaws(rs::ReactionSystem)

Return the conservation law matrix of the given `ReactionSystem`, calculating it if it is
not already stored within the system, or returning an alias to it.

Notes:
- The first time being called it is calculated and cached in `rn`, subsequent calls should
  be fast.
"""
function conservationlaws(rs::ReactionSystem)
    nps = get_networkproperties(rs)
    !isempty(nps.conservationmat) && (return nps.conservationmat)
    if has_user_conslaws(rs)
        cache_user_conservationlaw_eqs!(rs, get_user_conslaws(rs))
        return nps.conservationmat
    end
    nsm = netstoichmat(rs)
    nps.conservationmat = conservationlaws(nsm; col_order = nps.col_order)
    cache_conservationlaw_eqs!(rs, nps.conservationmat, nps.col_order)
    return nps.conservationmat
end

# `linear_expansion` returns coefficients as symbolic constants, on which `== 0` and
# `isinteger` don't work directly. Returns the number `x` holds (or `x`, if it is already a
# number), and `nothing` if `x` isn't constant. Used in the subsequent function.
function _symbolic_const_value(x)
    x = unwrap(x)
    if x isa SymbolicT
        return SymbolicUtils.isconst(x) ? SymbolicUtils.unwrap_const(x) : nothing
    end
    return x isa Number ? x : nothing
end

"""
    set_conservationlaws(rs::ReactionSystem, laws; eliminate = nothing)

Return a copy of `rs` that uses the given conservation laws instead of the automatically
computed ones, e.g. in [`conservedequations`](@ref) and when converting with
`remove_conserved = true`. `eliminate` gives the species to eliminate, one per law.

Notes:
- `rs` must be complete, so the laws can't go stale through `compose`/`extend`.
- Each law must have the form `constant ~ linear combination of species`, with integer
  coefficients. One linearly independent law must be given per independent conservation law.
- Each constant must be a new scalar parameter without a default value. Like `Γ`, its value
  is computed from the initial conditions, or can be given in the parameter map.
- The laws are solved for the eliminated species jointly, so a law may contain several of
  them. If `eliminate` is not given, the species eliminated for the automatic laws are used.
- [`conservedequations`](@ref) may contain `Float64` coefficients, e.g. `A ~ -0.5B + 0.5T`
  for the law `T ~ 2A + B`.
- The constants are the left-hand sides of [`conservationlaw_constants`](@ref). After
  [`conservationlaws`](@ref) has been called, they are also stored in
  `Catalyst.get_networkproperties(rs).conservedconsts`; `conservedconst` is not set.
- The returned system can't be saved with [`save_reactionsystem`](@ref).
"""
function set_conservationlaws(rs::ReactionSystem, laws::AbstractVector; eliminate = nothing)
    # `complete_check` can't be used here because it errors when a system is complete
    MT.iscomplete(rs) ||
        error("`set_conservationlaws` requires a complete `ReactionSystem`. Call `complete` on $(nameof(rs)) first.")
    all(eq -> eq isa Equation, laws) ||
        error("Each conservation law must be an equation of the form `constant ~ linear combination of species`.")
    laws = collect(Equation, laws)
    m = length(laws)
    sps = species(rs)
    n = length(sps)

    consts = SymbolicT[unwrap(eq.lhs) for eq in laws]
    syms = Iterators.flatten((parameters(rs), unknowns(rs)))
    taken_names = Set{Symbol}(getname(s) for s in syms)
    push!(taken_names, getname(get_iv(rs)))
    seen_names = Set{Symbol}()
    for c in consts
        isspecies(c) &&
            error("The left-hand side of a conservation law must be a parameter, but $c is a species. Laws must have the form `constant ~ linear combination of species`.")
        (MT.isparameter(c) && !iscall(c) && symtype(c) <: Real && !isconstant(c)) ||
            error("The left-hand side of a conservation law must be a single scalar parameter declared with `@parameters`, but got $c.")
        (getname(c) in taken_names) &&
            error("The conservation law constant $c has the same name as a parameter, species or variable of the system. Use a new parameter.")
        (getname(c) in seen_names) &&
            error("The conservation law constant $c is used in more than one law. Each law needs its own constant.")
        push!(seen_names, getname(c))
        (MT.hasdefault(c) && (MT.getdefault(c) !== missing)) &&
            error("The conservation law constant $c has a default value. Remove the default, and give the value of $c in the parameter map when creating the problem instead.")
    end

    C = Matrix{Int}(undef, m, n)
    for (i, eq) in enumerate(laws)
        coefs, resid, islinear = Symbolics.linear_expansion(SymbolicT[unwrap(eq.rhs)], sps)
        islinear && (_symbolic_const_value(resid[1]) == 0) ||
            error("The right-hand side of the conservation law $eq must be a linear combination of the system's species with no other terms.")
        for j in 1:n
            v = _symbolic_const_value(coefs[1, j])
            (v isa Real && isinteger(v)) ||
                error("The coefficient of $(sps[j]) in the conservation law $eq must be an integer, but is $(coefs[1, j]).")
            C[i, j] = Int(v)
        end
    end

    nsm = netstoichmat(rs)
    CS = C * nsm
    notconserved = [laws[i] for i in 1:m if !iszero(@view CS[i, :])]
    isempty(notconserved) ||
        error("The following laws are not conserved by the system's reactions: $notconserved.")

    # `cycles` also writes `nps.col_order`, so use a local `col_order` instead.
    col_order = Int[]
    nullity = size(conservationlaws(nsm; col_order), 1)
    (m == nullity) ||
        error("The system has $nullity independent conservation laws, but $m laws were given. Give exactly one law for each independent conservation law.")
    (size(nullspace(C'), 2) == 0) ||
        error("The given conservation laws are not linearly independent.")

    # Find the species to eliminate. If not given, use those the automatic path would pick.
    depidxs = if eliminate === nothing
        col_order[(n - m + 1):end]
    else
        (length(eliminate) == m) ||
            error("`eliminate` must contain one species per conservation law ($m), but contains $(length(eliminate)).")
        smap = speciesmap(rs)
        idxs = Vector{Int}(undef, m)
        for (i, s) in enumerate(eliminate)
            idxs[i] = get(smap, unwrap(s), 0)
            (idxs[i] == 0) && 
                error("$s, given in `eliminate`, is not a species of the system.")
        end
        allunique(idxs) || error("`eliminate` contains the same species more than once.")
        idxs
    end
    # The laws are solved for the eliminated species jointly, so a law may contain several of
    # them so long as they are solvable. Uses exact arithmetic so rounding can't hide a
    # singular choice. Runs after the independence check, as dependent laws would always make
    # `C_dep` singular and this error would misreport the cause.
    iszero(det(Rational{Int}.(C[:, depidxs]))) &&
        error("The species to eliminate, $(sps[depidxs]), can't all be solved for from the given conservation laws.")

    # Tag the constants with the same metadata as the automatic `Γ`, so that plain
    # `@parameters` behave like it (e.g. in `isconserved` and during initialization).
    tagged = Vector{SymbolicT}(undef, m)
    for i in 1:m
        c = unwrap(MT.setdefault(consts[i], missing))
        c = MT.setguess(c, Initial(laws[i].rhs))
        tagged[i] = setmetadata(c, ConservedParameter, true)
    end
    constantdefs = Equation[tagged[i] ~ laws[i].rhs for i in 1:m]
    spec = UserConservationLaws(C, tagged, sps[depidxs], constantdefs)

    # `setmetadata` makes a shallow copy, which would share the mutable cache with `rs`.
    rs2 = setmetadata(rs, UserConservationLawsKey, spec)
    @set! rs2.networkproperties = NetworkProperties{Int, SymbolicT}()
    return rs2
end

"""
    conservedquantities(state, cons_laws)

Compute conserved quantities for a system with the given conservation laws.
"""
conservedquantities(state, cons_laws) = cons_laws * MT.wrap(state)

"""
    num_cons_laws(rs)

Returns the number of conservation laws in the system. If the conservation laws have not been computed yet, this will compute them.
"""
function num_cons_laws(rs::ReactionSystem)
    nps = get_networkproperties(rs)
    isempty(nps.conservationmat) && conservationlaws(rs)
    return nps.nullity
end

# If u0s are not given while conservation laws are present, throws an error.
# Used in HomotopyContinuation and BifurcationKit extensions.
# Currently only checks if any u0s are given
# (not whether these are enough for computing conserved quantities, this will yield a less informative error).
function conservationlaw_errorcheck(rs, pre_varmap)
    vars_with_vals = Set(p[1] for p in pre_varmap)
    missing_cl_vals = filter(sp -> (sp ∉ vars_with_vals) && !MT.hasdefault(sp), conslaw_species(rs))
    isempty(missing_cl_vals) && return
    error("The system has conservation laws but initial conditions were not provided for these conservation law-involved species: $(missing_cl_vals).")
end

# Returns a vector with all species that are involved in conservation laws.
# Note: uses Symbolics.get_variables! instead of MT.collect_vars! because
# the latter fails to extract variables on Julia 1.10 LTS (empty result
# despite valid input expressions).
function conslaw_species(rs::ReactionSystem)
    conservationlaws(rs)
    nps = get_networkproperties(rs)
    cl_sps = OrderedSet{SymbolicT}()
    for cons_eq in nps.constantdefs
        get_variables!(cl_sps, cons_eq.rhs)
    end
    return cl_sps
end

"""
    isdetailedbalanced(rs::ReactionSystem, parametermap; reltol=1e-9, abstol)

Constructively compute whether a kinetic system (a reaction network with a set of rate constants) will admit detailed-balanced equilibrium
solutions, using the Wegscheider conditions, [Feinberg, 1989](https://www.sciencedirect.com/science/article/pii/0009250989851243). A detailed-balanced solution is one for which the rate of every forward reaction exactly equals its reverse reaction. Accepts a dictionary, vector, or tuple of variable-to-value mappings, e.g. [k1 => 1.0, k2 => 2.0,...].
"""
function isdetailedbalanced(rs::ReactionSystem, parametermap::Dict; abstol = 0, reltol = 1.0e-9)
    if length(parametermap) != numparams(rs)
        error("Incorrect number of parameters specified.")
    elseif !isreversible(rs)
        return false
    elseif !all(r -> ismassaction(r, rs), reactions(rs))
        error("The supplied ReactionSystem has reactions that are not ismassaction. Testing for being detailed balanced is currently only supported for pure mass action networks.")
    end

    isforestlike(rs) && deficiency(rs) == 0 && return true

    pmap = symmap_to_varmap(rs, parametermap)
    pmap = Dict(value(k) => v for (k, v) in pmap)

    # Construct reaction-complex graph
    complexes, D = reactioncomplexes(rs)
    img = incidencematgraph(rs)
    undir_img = SimpleGraph(incidencematgraph(rs))
    K = adjacencymat(rs, pmap)

    spanning_forest = Graphs.kruskal_mst(undir_img)
    outofforest_edges = setdiff(collect(edges(undir_img)), spanning_forest)

    # Independent Cycle Conditions: for any cycle we create by adding in an out-of-forest
    # reaction, the product of forward reaction rates over the cycle must equal the product
    # of reverse reaction rates over the cycle.
    for edge in outofforest_edges
        g = SimpleGraph([spanning_forest..., edge])
        ic = Graphs.cycle_basis(g)[1]
        fwd = prod([K[ic[r], ic[r + 1]] for r in 1:(length(ic) - 1)]) * K[ic[end], ic[1]]
        rev = prod([K[ic[r + 1], ic[r]] for r in 1:(length(ic) - 1)]) * K[ic[1], ic[end]]
        isapprox(fwd, rev; atol = abstol, rtol = reltol) ? continue : return false
    end

    # Spanning Forest Conditions: for non-deficiency 0 networks, we get an additional δ
    # equations. Choose an orientation for each reaction pair in the spanning forest (we
    # will take the one given by default from kruskal_mst).
    if deficiency(rs) > 0
        rxn_idxs = [edgeindex(D, Graphs.src(e), Graphs.dst(e)) for e in spanning_forest]
        S_F = netstoichmat(rs)[:, rxn_idxs]
        sols = positive_nullspace(S_F)

        for i in 1:size(sols, 2)
            α = sols[:, i]
            fwd = prod(
                [
                    K[Graphs.src(e), Graphs.dst(e)]^α[i]
                        for (e, i) in zip(spanning_forest, 1:length(α))
                ]
            )
            rev = prod(
                [
                    K[Graphs.dst(e), Graphs.src(e)]^α[i]
                        for (e, i) in zip(spanning_forest, 1:length(α))
                ]
            )
            isapprox(fwd, rev; atol = abstol, rtol = reltol) ? continue : return false
        end
    end

    return true
end

# Helper to find the index of the reaction with a given reactant and product complex.
function edgeindex(imat, src::T, dst::T) where {T <: Int}
    for i in 1:size(imat, 2)
        (imat[src, i] == -1) && (imat[dst, i] == 1) && return i
    end
    error("This edge does not exist in this reaction graph.")
end

function isdetailedbalanced(rs::ReactionSystem, parametermap::Vector{<:Pair})
    pdict = Dict(parametermap)
    return isdetailedbalanced(rs, pdict)
end

function isdetailedbalanced(rs::ReactionSystem, parametermap::Tuple{<:Pair})
    pdict = Dict(parametermap)
    return isdetailedbalanced(rs, pdict)
end

function isdetailedbalanced(rs::ReactionSystem, parametermap)
    error("Parameter map must be a dictionary, tuple, or vector of symbol/value pairs.")
end

"""
    iscomplexbalanced(rs::ReactionSystem, parametermap; sparse = false)

Constructively compute whether a network will have complex-balanced equilibrium
solutions, following the method in van der Schaft et al., [2015](https://link.springer.com/article/10.1007/s10910-015-0498-2#Sec3).

Requires the specification of values for the parameters/rate constants. Accepts a dictionary, vector, or tuple of parameter-to-value mappings, e.g. [k1 => 1.0, k2 => 2.0,...].
"""
function iscomplexbalanced(rs::ReactionSystem, parametermap::Dict; sparse = false)
    rxns = reactions(rs)
    if !all(r -> ismassaction(r, rs), rxns)
        error("The supplied ReactionSystem has reactions that are not ismassaction. Testing for being complex balanced is currently only supported for pure mass action networks.")
    end

    D = incidencemat(rs; sparse)
    S = netstoichmat(rs; sparse)

    # Compute ρ using the matrix-tree theorem
    g = incidencematgraph(rs)
    R = adjacencymat(rs, parametermap; sparse)
    ρ = matrixtree(g, R)

    # Determine if 1) ρ is positive and 2) D^T Ln ρ lies in the image of S^T
    if all(>(0), ρ)
        img = D' * log.(ρ)
        if rank(S') == rank(hcat(S', img))
            return true
        else
            return false
        end
    else
        return false
    end
end

function iscomplexbalanced(rs::ReactionSystem, parametermap::Vector{<:Pair})
    pdict = Dict(parametermap)
    return iscomplexbalanced(rs, pdict)
end

function iscomplexbalanced(rs::ReactionSystem, parametermap::Tuple)
    pdict = Dict(parametermap)
    return iscomplexbalanced(rs, pdict)
end

function iscomplexbalanced(rs::ReactionSystem, parametermap)
    error("Parameter map must be a dictionary, tuple, or vector of symbol/value pairs.")
end

"""
    adjacencymat(rs::ReactionSystem, pmap = Dict(); sparse = false)

    Given a reaction system with n complexes, outputs an n-by-n matrix where R_{ij} is the rate
    constant of the reaction between complex i and complex j. Accepts a dictionary, vector, or tuple
    of variable-to-value mappings, e.g. [k1 => 1.0, k2 => 2.0,...].

    Equivalent to the adjacency matrix of the weighted graph whose weights are the
    reaction rates.
    Returns a symbolic matrix by default, but will return a numerical matrix if parameter values are specified via pmap.

    The difference between this matrix and [`fluxmat`](@ref) is quite subtle. The non-zero entries to both matrices are the rate constants. However:
        - In `fluxmat`, the rows represent complexes and columns represent reactions, and an entry (c, r) is non-zero if reaction r's source complex is c.
        - In `adjacencymat`, the rows and columns both represent complexes, and an entry (c1, c2) is non-zero if there is a reaction c1 --> c2.
"""
function adjacencymat(rn::ReactionSystem, pmap::Dict = Dict(); sparse = false)
    deps = Set{SymbolicT}()
    for (i, rx) in enumerate(reactions(rn))
        empty!(deps)
        get_variables!(deps, rx.rate, species(rn))
        (!isempty(deps)) &&
            (error("Reaction $rx's rate constant depends on species $(join(deps, ", ")). `adjacencymat` cannot support rate constants of this form."))
    end

    rates = if isempty(pmap)
        reactionrates(rn)
    else
        substitutevals(rn, pmap, parameters(rn), reactionrates(rn))
    end
    mtype = eltype(rates) <: SymbolicT ? Num : eltype(rates)

    if sparse
        return adjacencymat(SparseMatrixCSC{mtype, Int}, incidencemat(rn), rates)
    else
        return adjacencymat(Matrix{mtype}, incidencemat(rn), rates)
    end
end

function adjacencymat(::Type{SparseMatrixCSC{T, Int}}, D, rates) where {T}
    Is = Int[]
    Js = Int[]
    Vs = T[]
    nc = size(D, 1)

    for r in 1:length(rates)
        s = findfirst(==(-1), @view D[:, r])
        p = findfirst(==(1), @view D[:, r])
        push!(Is, s)
        push!(Js, p)
        push!(Vs, rates[r])
    end
    return A = sparse(Is, Js, Vs, nc, nc)
end

function adjacencymat(::Type{Matrix{T}}, D, rates) where {T}
    nc = size(D, 1)
    A = zeros(T, nc, nc)

    for r in 1:length(rates)
        s = findfirst(==(-1), @view D[:, r])
        p = findfirst(==(1), @view D[:, r])
        A[s, p] = rates[r]
    end
    return A
end

function adjacencymat(rn::ReactionSystem, pmap::Vector{<:Pair}; sparse = false)
    pdict = Dict(pmap)
    return adjacencymat(rn, pdict; sparse)
end

function adjacencymat(rn::ReactionSystem, pmap::Tuple; sparse = false)
    pdict = Dict(pmap)
    return adjacencymat(rn, pdict; sparse)
end

function adjacencymat(rn::ReactionSystem, pmap)
    error("Parameter map must be a dictionary, tuple, or vector of symbol/value pairs.")
end

### BELOW: Helper functions for iscomplexbalanced

function matrixtree(g::SimpleDiGraph, distmx::Matrix)
    n = nv(g)
    if size(distmx) != (n, n)
        error("Size of distance matrix is incorrect")
    end

    π = zeros(n)

    if !Graphs.is_connected(g)
        ccs = Graphs.connected_components(g)
        for cc in ccs
            sg, vmap = Graphs.induced_subgraph(g, cc)
            distmx_s = distmx[cc, cc]
            π_j = matrixtree(sg, distmx_s)
            π[cc] = π_j
        end
        return π
    end

    # generate all spanning trees
    ug = SimpleGraph(SimpleDiGraph(g))
    trees = collect(Combinatorics.combinations(collect(edges(ug)), n - 1))
    trees = SimpleGraph.(trees)
    trees = filter!(t -> isempty(Graphs.cycle_basis(t)), trees)

    # constructed rooted trees for every vertex, compute sum
    for v in 1:n
        rootedTrees = [reverse(Graphs.bfs_tree(t, v, dir = :in)) for t in trees]
        π[v] = convert(eltype(π), value(sum([treeweight(t, g, distmx) for t in rootedTrees])))
    end

    # sum the contributions
    return π
end

function treeweight(t::SimpleDiGraph, g::SimpleDiGraph, distmx::Matrix)
    prod = 1
    for e in edges(t)
        s = Graphs.src(e)
        t = Graphs.dst(e)
        prod *= distmx[s, t]
    end
    return prod
end

"""
    cycles(rs::ReactionSystem)

    Returns the matrix of a basis of cycles (or flux vectors), or a basis for reaction
    fluxes for which the system is at steady state. These correspond to right eigenvectors
    of the stoichiometric matrix. Equivalent to [`fluxmodebasis`](@ref).
"""
function cycles(rs::ReactionSystem)
    nps = get_networkproperties(rs)
    nsm = netstoichmat(rs)
    !isempty(nps.cyclemat) && return nps.cyclemat
    nps.cyclemat = cycles(nsm; col_order = nps.col_order)
    return nps.cyclemat
end

function cycles(nsm::Matrix; col_order = nothing)
    return positive_nullspace(nsm; col_order)
end

function positive_nullspace(M::T; col_order = nothing) where {T <: AbstractMatrix}
    # compute the left nullspace over the integers
    N = nullspace(M; col_order)

    # if all coefficients for a cycle are negative, make positive
    for Ncol in eachcol(N)
        all(r -> r <= 0, Ncol) && (Ncol .*= -1)
    end

    # check we haven't overflowed
    iszero(M * N) || error(
        "Calculation of the cycle matrix was inaccurate, "
            * "likely due to numerical overflow. Please use a larger integer "
            * "type like Int128 or BigInt for the net stoichiometry matrix."
    )

    return T(N)
end

"""
    fluxvectors(rs::ReactionSystem)

    See documentation for [`cycles`](@ref).
"""
function fluxvectors(rs::ReactionSystem)
    return cycles(rs)
end

### Deficiency one

"""
    satisfiesdeficiencyone(rn::ReactionSystem)

Check if a reaction network obeys the conditions of the deficiency one theorem, which ensures that there is only one equilibrium for every positive stoichiometric compatibility class.
"""
function satisfiesdeficiencyone(rn::ReactionSystem)
    all(r -> ismassaction(r, rn), reactions(rn)) ||
        error("The deficiency one theorem is only valid for reaction networks that are mass action.")
    complexes, D = reactioncomplexes(rn)
    δ = deficiency(rn)
    δ_l = linkagedeficiencies(rn)

    lcs = linkageclasses(rn)
    tslcs = terminallinkageclasses(rn)

    # Check the conditions for the deficiency one theorem:
    #   1) the deficiency of each individual linkage class is at most 1;
    #   2) the sum of the linkage deficiencies is the total deficiency, and
    #   3) there is only one terminal linkage class per linkage class.
    return all(<=(1), δ_l) && (sum(δ_l) == δ) && (length(lcs) == length(tslcs))
end

"""
    satisfiesdeficiencyzero(rn::ReactionSystem)

Check if a reaction network obeys the conditions of the deficiency zero theorem, which ensures that there is only one equilibrium for every positive stoichiometric compatibility class, this equilibrium is asymptotically stable, and this equilibrium is complex balanced.
"""
function satisfiesdeficiencyzero(rn::ReactionSystem)
    all(r -> ismassaction(r, rn), reactions(rn)) ||
        error("The deficiency zero theorem is only valid for reaction networks that are mass action.")
    δ = deficiency(rn)
    return δ == 0 && isweaklyreversible(rn, subnetworks(rn))
end

"""
    robustspecies(rn::ReactionSystem)

    Return a vector of indices corresponding to species that are concentration robust, i.e. for every positive equilbrium, the concentration of species s will be the same.

    Note: This function currently only works for networks of deficiency one, and is not currently guaranteed to return *all* the concentration-robust species in the network. Any species returned by the function will be robust, but this may not include all of them. Use with caution. Support for higher deficiency networks and necessary conditions for robustness will be coming in the future.
"""
function robustspecies(rn::ReactionSystem)
    complexes, D = reactioncomplexes(rn)
    nps = get_networkproperties(rn)

    if deficiency(rn) != 1
        error("This algorithm currently only checks for robust species in networks with deficiency one.")
    end

    # A species is concentration robust in a deficiency one network if there are two non-terminal complexes (i.e. complexes
    # belonging to a linkage class that is not terminal) that differ only in species s (i.e. their difference is some
    # multiple of s. (A + B, A) differ only in B. (A + 2B, B) differ in both A and B, since A + 2B - B = A + B).

    if !nps.checkedrobust
        tslcs = terminallinkageclasses(rn)
        Z = complexstoichmat(rn)

        # Find the complexes that do not belong to a terminal linkage class
        nonterminal_complexes = deleteat!([1:length(complexes);], vcat(tslcs...))
        robust_species = Int[]

        for (c_s, c_p) in Combinatorics.combinations(nonterminal_complexes, 2)
            # Check the difference of all the combinations of complexes. The support is the set of indices that are non-zero
            suppcnt = 0
            supp = 0
            for i in 1:size(Z, 1)
                (Z[i, c_s] != Z[i, c_p]) && (suppcnt += 1; supp = i)
                (suppcnt > 1) && break
            end

            # If the support has length one, then they differ in only one species, and that species is concentration robust.
            (suppcnt == 1) && (supp ∉ robust_species) && push!(robust_species, supp)
        end
        nps.checkedrobust = true
        nps.robustspecies = robust_species
    end

    return nps.robustspecies
end
