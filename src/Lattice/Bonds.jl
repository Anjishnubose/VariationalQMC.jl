module Bonds

using LinearAlgebra
using Logging
using SparseArrays
using StaticArrays

import Base.show, Base.size, Base.ndims

using ..VariationalQMC.Sites: Site
import ..VariationalQMC.Sites: issame, translate

export AbstractBond, Bond
export distance, offset, translate
export issame

##### SuperType containing all bond types.
abstract type AbstractBond end

@doc """
    `Bond{T<:AbstractArray}`

Data types representing a general bond on a lattice.

# Fields
- `base::Tuple{Vector{Int64},Int64}`: The unit-cell index and the sublattice of the initial site.
- `target::Tuple{Vector{Int64},Int64}`: The unit-cell index and the sublattice of the final site.
- `interaction::T`: An array describing this bond E.g. hopping for free fermions, or spin-exchange for spins.
    The rank of the array, is determined by the specific model being looked at. Eg. rank = 2 for a free Hamiltonian.
- `distance::Float64`: The distance b/w the two sites forming the bond.
- `label::String`: Some string label to mark the type of the bond.
"""
mutable struct Bond{T<:AbstractArray} <: AbstractBond
    origin :: Site
    target :: Site
    data :: T
    label :: String
end

function Bond(
    origin::Site,
    target::Site,
    data::T;
    label::String = "",
) where {T<:AbstractArray}
    return Bond(origin, target, data, label)
end


@doc """
    get_rank(bond::AbstractBond) -> Int64

A function to return the rank of the interaction array of the given bond.
"""
function ndims(bond::AbstractBond)
    ##### the rank of a bond is the number of indices in the interaction array. Eg. rank = 2 for a free Hamiltonian.
    return ndims(bond.data)
end


@doc """
    get_size(bond::AbstractBond)

A function to return the size of the interaction array of the given bond.
"""
function size(bond::AbstractBond)
    ##### the size of a bond is the number of elements in the interaction array per rank.
    return size(bond.data)
end

function offset(bond::AbstractBond)
    return bond.target.cell - bond.origin.cell
end

function distance(bond::AbstractBond)
    return norm(bond.target.position - bond.origin.position)
end

@doc """
    is_same_bond(bond1::AbstractBond, bond2::AbstractBond) -> Bool

A function to check whether two bonds lie on the same sites or not.
"""
function issame(bond1::AbstractBond, bond2::AbstractBond ; label::Bool = false, value::Bool=false)::Bool
    check =  issame(bond1.origin, bond2.origin) &&
            issame(bond1.target, bond2.target)

    if label
        check = check && bond1.label == bond2.label
    end

    if value
        check = check && isapprox(bond1.data, bond2.data)
    end

    return check
end


function translate(bond::AbstractBond,
    offset::SVector{3, Int64},
    position_offset::SVector{3, Float64})
    """Translate a bond by a given offset in the unit-cell and position space."""
    moved_origin = translate(bond.origin, offset, position_offset)
    moved_target = translate(bond.target, offset, position_offset)
    return Bond(moved_origin, moved_target, bond.data, bond.label)
end


function show(io::IO, bond::AbstractBond)
    printstyled(io, "label = " ; bold=true, color=:blue)
    printstyled(io, bond.label ; bold=true, color=:yellow)
    print(io, "\n")
    print(io, bond.origin)
    printstyled(io, " ---> " ; bold=true, color=:green)
    print(io, bond.target, "\n")
    printstyled(io, "Data : " ; bold=true, color=:blue)
    print(io, "$(size(bond)) $(eltype(bond.data)) ")
    return nothing
end


end
