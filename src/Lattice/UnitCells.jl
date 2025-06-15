module UnitCells

using LinearAlgebra
using Logging
using SparseArrays
using StaticArrays

using ..VariationalQMC.Sites: Site
using ..VariationalQMC.Bonds: AbstractBond, Bond
using ..VariationalQMC.Bonds: issame, translate

import Base: show, size

export AbstractUnitCell, UnitCell
export add!

##### SuperType containing all unit cell types.
abstract type AbstractUnitCell end

struct UnitCell{T<:AbstractArray} <: AbstractUnitCell
    ##### The primitive lattice vectors  of the system. Translations of the unit cell along these vectors form the lattice.
    primitives::SVector{3, SVector{3, Float64}}
    ##### The real-space position of the sublattice sites within the unit cell.
    sublattices::Dict{String, Site}
    ##### The set of all bonds defining the lattice.
    bonds::Vector{Bond{T}}

end

function UnitCell(primitives::Vector{Vector{T}} ;
        dimensions::NTuple{N, Int64}=(2, 2),
        type::Type = SArray{Tuple{dimensions...}, ComplexF64, length(dimensions), prod(dimensions)},
        ) where {T <: Real, N}

    if length(primitives) == 1
        a2 = SVector{3, Float64}(0.0, 1.0, 0.0)
        a3 = SVector{3, Float64}(0.0, 0.0, 1.0)
        primitives = [SVector{3, Float64}(primitives[1]), a2, a3]
    elseif length(primitives) == 2
        a3 = SVector{3, Float64}(0.0, 0.0, 1.0)
        primitives = [SVector{3, Float64}(primitives[1]), SVector{3, Float64}(primitives[2]), a3]
    elseif length(primitives) == 3
        primitives = [SVector{3, Float64}(primitives[1]),
                        SVector{3, Float64}(primitives[2]),
                        SVector{3, Float64}(primitives[3])]
    else
        error("UnitCell must be defined with 1, 2 or 3 primitive vectors.")
    end

    # Convert to SVector for better performance
    prims = SVector{3, SVector{3, Float64}}(primitives)

    return UnitCell(prims,
        Dict{String, Site}(),
        Bond{type}[],
        )

end


function add!(unitcell::AbstractUnitCell, site::Site, label::String)
    """Add a site to the unit cell."""
    if haskey(unitcell.sublattices, label)
        @warn "Site with label $(label) already exists in the unit cell. Overwriting..."
    end
    ##### Check if the site is already in the unit cell.
    check = issame.(Ref(site), values(unitcell.sublattices))
    check = any(check)
    if check
        error("Site with position $(site.position) and cell $(site.cell) already exists in the unit cell.")
    end

    unitcell.sublattices[label] = site
    return nothing
end

function add!(unitcell::AbstractUnitCell, position::Vector{R}, label::String) where {R<:Real}
    """Add a site to the unit cell."""
    site = Site(position)
    return add!(unitcell, site, label)
end


function add!(unitcell::UnitCell{T}, bond::Bond{T} ;
        check::Bool=true) where {T<:AbstractArray}
    """Add a bond to the unit cell."""
    if bond.origin.cell != [0, 0, 0]
        offset = -bond.origin.cell
        position_offset = sum(offset .* unitcell.primitives)
        moved_bond = translate(bond, offset, position_offset)

        if check
            ##### Check if the bond origin is in the sublattices of the unit cell.
            if !(any(issame.(Ref(moved_bond.origin), values(unitcell.sublattices))))
                error("Bond origin $(moved_bond.origin) is not in the sublattices of the unit cell.")
            end
        end

        push!(unitcell.bonds, moved_bond)
        return nothing
    end

    push!(unitcell.bonds, bond)
    return nothing
end

function add!(unitcell::UnitCell{T}, origin::Site, target::Site, data::R ;
        label::String = "", check::Bool=true) where {T<:AbstractArray, R<:AbstractArray}
    """Add a bond to the unit cell."""
    try
        data = convert(T, data)
    catch
        error("Data type $(typeof(data)) cannot be converted to $(T).")
    end
    bond = Bond(origin, target, data, label ; check=check)
    return add!(unitcell, bond)
end


function add!(unitcell::UnitCell{T}, origin::String, target::String,
        offset::AbstractVector{Int64},
        data::R ;
        label::String = "") where {T<:AbstractArray, R<:AbstractArray}
    """Add a bond to the unit cell."""
    if !haskey(unitcell.sublattices, origin)
        error("Origin site $(origin) does not exist in the unit cell.")
    end
    if !haskey(unitcell.sublattices, target)
        error("Target site $(target) does not exist in the unit cell.")
    end

    try
        data = convert(T, data)
    catch
        error("Data type $(typeof(data)) cannot be converted to $(T).")
    end

    bond = Bond(unitcell.sublattices[origin],
                translate(unitcell.sublattices[target], SVector{3, Int64}(offset), sum(offset .* unitcell.primitives)),
                data,
                label)

    return add!(unitcell, bond ; check=false)
end


function size(unitcell::UnitCell{T}) where {T<:AbstractArray}
    """Calculate the number of degrees of freedom in the unit cell."""
    return size(T)
end


function (unitcell::UnitCell{T})(label::String) where {T<:AbstractArray}
    """Get the site with the given label from the unit cell."""
    if !haskey(unitcell.sublattices, label)
        error("Site with label $(label) does not exist in the unit cell.")
    end
    return unitcell.sublattices[label]
end

function (unitcell::UnitCell{T})(site::Site) where {T<:AbstractArray}
    """ Get all bonds connected to the given site in the unit cell."""
    bonds = filter(bond -> issame(bond.origin, site) || issame(bond.target, site), unitcell.bonds)
    return bonds
end


function show(io::IO, unitcell::AbstractUnitCell)
    printstyled(io, "Primitive Vectors: " ; bold=true, color=:blue)
    print(io, unitcell.primitives, "\n")
    printstyled(io, "Sublattices: " ; bold=true, color=:blue)
    print(io, "$(length(unitcell.sublattices)) \n")
    for (label, site) in unitcell.sublattices
        printstyled(io, "$(label): " ; bold=true, color=:yellow)
        print(io, site.position, "\n")
    end
    printstyled(io, "Bonds: " ; bold=true, color=:blue)
    print(io, "$(length(unitcell.bonds)) \n")
    if length(unitcell.bonds) == 0
        print(io, "None")
        return nothing
    end

    for bond in unitcell.bonds
        show(io, bond)
        print(io, "\n")
    end
    return nothing
end


end
