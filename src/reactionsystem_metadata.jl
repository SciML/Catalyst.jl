### System-Level Metadata Key Types and Accessors ###

# This file defines metadata key types that can be stored in a ReactionSystem's
# `metadata` field (a `Base.ImmutableDict{DataType, Any}`), along with convenience
# accessor functions. These are primarily intended for use by file parsers that
# need to attach extra mapping data to a system.

"""
    U0Map

Metadata key for storing initial condition / species value mappings on a
[`ReactionSystem`](@ref). Intended for use by file parsers that need to preserve
mappings in a format different from `initial_conditions`.

See also: [`has_u0_map`](@ref), [`get_u0_map`](@ref), [`set_u0_map`](@ref)
"""
struct U0Map end

"""
    ParameterMap

Metadata key for storing parameter value mappings on a [`ReactionSystem`](@ref).
Intended for use by file parsers that need to preserve parameter mappings in a
format different from `initial_conditions`.

See also: [`has_parameter_map`](@ref), [`get_parameter_map`](@ref), [`set_parameter_map`](@ref)
"""
struct ParameterMap end

"""
    has_u0_map(rs::ReactionSystem)

Returns `true` if the [`ReactionSystem`](@ref) has a `U0Map` metadata entry.
"""
has_u0_map(rs::ReactionSystem) = hasmetadata(rs, U0Map)

"""
    get_u0_map(rs::ReactionSystem)

Returns the `U0Map` metadata from the [`ReactionSystem`](@ref), or `nothing` if
no `U0Map` has been set.
"""
get_u0_map(rs::ReactionSystem) = getmetadata(rs, U0Map, nothing)

"""
    set_u0_map(rs::ReactionSystem, u0map)

Returns a **new** [`ReactionSystem`](@ref) with the `U0Map` metadata set to `u0map`.
The original system is not modified.
"""
set_u0_map(rs::ReactionSystem, u0map) = setmetadata(rs, U0Map, u0map)

"""
    has_parameter_map(rs::ReactionSystem)

Returns `true` if the [`ReactionSystem`](@ref) has a `ParameterMap` metadata entry.
"""
has_parameter_map(rs::ReactionSystem) = hasmetadata(rs, ParameterMap)

"""
    get_parameter_map(rs::ReactionSystem)

Returns the `ParameterMap` metadata from the [`ReactionSystem`](@ref), or `nothing` if
no `ParameterMap` has been set.
"""
get_parameter_map(rs::ReactionSystem) = getmetadata(rs, ParameterMap, nothing)

"""
    set_parameter_map(rs::ReactionSystem, pmap)

Returns a **new** [`ReactionSystem`](@ref) with the `ParameterMap` metadata set to `pmap`.
The original system is not modified.
"""
set_parameter_map(rs::ReactionSystem, pmap) = setmetadata(rs, ParameterMap, pmap)

"""
    UserConservationLawsKey

Internal metadata key for storing user-specified conservation laws on a
[`ReactionSystem`](@ref). Set by [`set_conservationlaws`](@ref) and read by
`conservationlaws`, which fills the system's network property cache from them instead of
computing the laws automatically.

See also: `Catalyst.has_user_conslaws`, `Catalyst.get_user_conslaws`
"""
struct UserConservationLawsKey end

"""
    UserConservationLaws

The validated conservation laws stored by [`set_conservationlaws`](@ref) under the
`Catalyst.UserConservationLawsKey` metadata key.
"""
struct UserConservationLaws
    """The law matrix, in the same form as `conservationlaws(rs)` returns."""
    conservationmat::Matrix{Int}
    """The conserved constants, tagged with the same metadata as the automatic `Γ`. Unlike
    the automatic path, which stores the array parameter `Γ` as a single entry, these are
    scalar parameters, one per law."""
    constants::Vector{SymbolicT}
    """The species to eliminate, in the order given by `eliminate` (or the order Catalyst
    picked if `eliminate` was not given). There is one per law, but the laws are solved for
    them jointly, so `depspecs[i]` is not tied to law `i`."""
    depspecs::Vector{SymbolicT}
    """The laws, `constant ~ linear combination of species`, using the tagged constants."""
    constantdefs::Vector{Equation}
end

"""
    has_user_conslaws(rs::ReactionSystem)

Returns `true` if the [`ReactionSystem`](@ref) has user-specified conservation laws.
"""
has_user_conslaws(rs::ReactionSystem) = hasmetadata(rs, UserConservationLawsKey)

"""
    get_user_conslaws(rs::ReactionSystem)

Returns the `Catalyst.UserConservationLaws` stored in the [`ReactionSystem`](@ref)
or `nothing` if no conservation laws have been set with [`set_conservationlaws`](@ref).
"""
function get_user_conslaws(rs::ReactionSystem)
    spec = getmetadata(rs, UserConservationLawsKey, nothing)
    return spec::Union{Nothing, UserConservationLaws}
end
