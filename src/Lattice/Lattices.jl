module Lattices

using LinearAlgebra
using Logging
using SparseArrays
using StaticArrays

using ..VariationalQMC.Sites: Site, translate, issame
using ..VariationalQMC.Bonds: AbstractBond, Bond
using ..VariationalQMC.UnitCells: AbstractUnitCell, UnitCell

import Base: show, size

export AbstractLattice, Lattice

abstract type AbstractLattice end

struct Lattice{T<:AbstractArray} <: AbstractLattice
    ##### system size
    size::SVector{3, Int64}
    ##### Boundary conditions of the lattice.
    boundary_conditions::SVector{3, Int64}
    ##### Site positions in the lattice.
    sites::Vector{Site}
    ##### The set of all bonds defining the lattice.
    bonds::Vector{Bond{T}}
end


function Lattice(L::Vector{Int64},
    boundary_conditions::Vector{Int64},
    sites::Vector{Site},
    bonds::Vector{Bond{T}}) where {T<:AbstractArray}

    ##### Convert the size and boundary conditions to SVector for better performance
    if length(L) == 1
        L = SVector{3, Int64}(L[1], 1, 1)
    elseif length(L) == 2
        L = SVector{3, Int64}(L[1], L[2], 1)
    elseif length(L) == 3
        L = SVector{3, Int64}(L[1], L[2], L[3])
    else
        error("Size must be a vector of length 1, 2 or 3.")
    end

    boundary_conditions = sign.(boundary_conditions)
    if length(boundary_conditions) == 1
        boundary_conditions = SVector{3, Int64}(boundary_conditions[1], 1, 1)
    elseif length(boundary_conditions) == 2
        boundary_conditions = SVector{3, Int64}(boundary_conditions[1], boundary_conditions[2], 1)
    elseif length(boundary_conditions) == 3
        boundary_conditions = SVector{3, Int64}(boundary_conditions)
    else
        error("Boundary conditions must be a vector of length 1, 2 or 3.")
    end

    return Lattice(L,
        boundary_conditions,
        sites,
        bonds)
end


function _build_sites(unitcell::AbstractUnitCell,
    L::SVector{3, Int64},) :: Vector{Site}
    ##### Build site positions for the lattice from the unit cell and size.
    sites = Vector{Site}(undef, prod(L)* length(unitcell.sublattices))
    ##### cells to iterate over
    cells = collect.(Base.product(UnitRange.(Ref(0), L .- 1)...))
    ##### Iterate over all cells in the lattice
    i = 1
    for cell in cells
        for (label, sublattice) in unitcell.sublattices
            site = translate(sublattice, SVector{3, Int64}(cell), sum(cell .* unitcell.primitives))
            sites[i] = site
            i += 1
        end
    end

    return sites
end


function _get_boundary_conditions(site::Site,
    L::SVector{3, Int64},
    boundary_conditions::SVector{3, Int64},
    unitcell::AbstractUnitCell) :: Tuple{Site, Int64}
    ##### Check if the site is within the boundary conditions.
    phase = 1
    ##### Iterate over each dimension
    for i in 1:3
        if site.cell[i] < 0 || site.cell[i] >= L[i]
            if boundary_conditions[i] == 0
                return (site, 0) # Return the site and a flag indicating it is out of bounds
            end
            # Apply periodic boundary conditions
            new_cell = collect(site.cell)
            new_cell[i] = mod(site.cell[i], L[i])
            new_position = site.position + (new_cell[i]-site.cell[i]) * unitcell.primitives[i]
            site = Site(new_position, SVector{3, Int64}(new_cell))
            ##### Update the phase factor for the boundary condition
            phase *= boundary_conditions[i]
        end
    end

    return (site, phase)
end


function _build_bonds(unitcell::UnitCell{T},
    L::SVector{3, Int64},
    boundary_conditions::SVector{3, Int64}) :: Vector{Bond{T}} where {T<:AbstractArray}
    ##### Build bonds for the lattice from the unit cell and size.
    bonds = Vector{Bond{T}}(undef, 0)
    ##### cells to iterate over
    cells = collect.(Base.product(UnitRange.(Ref(0), L .- 1)...))
    ##### Iterate over all cells in the lattice
    for cell in cells
        ##### Iterate over all bonds in the unit cell
        for bond in unitcell.bonds
            ##### Translate the bond to the current cell
            origin = translate(bond.origin, SVector{3, Int64}(cell), sum(cell .* unitcell.primitives))
            target = translate(bond.target, SVector{3, Int64}(cell), sum(cell .* unitcell.primitives))

            ##### Check if the bond is within the boundary conditions
            (target, phase) = _get_boundary_conditions(target, L, boundary_conditions, unitcell)
            if phase == 0
                continue # Skip bonds that are out of bounds
            end
            new_bond = Bond(origin, target, phase*bond.data, bond.label)
            push!(bonds, new_bond)
        end
    end

    return bonds
end


function Lattice(unitcell::UnitCell{T},
    L::Vector{Int64},
    boundary_conditions::Vector{Int64} = [1, 1, 1],) where {T<:AbstractArray}

    """Create a lattice from a unit cell and a size."""
    ##### Convert the size and boundary conditions to SVector for better performance
    if length(L) == 1
        L = SVector{3, Int64}(L[1], 1, 1)
    elseif length(L) == 2
        L = SVector{3, Int64}(L[1], L[2], 1)
    elseif length(L) == 3
        L = SVector{3, Int64}(L[1], L[2], L[3])
    else
        error("Size must be a vector of length 1, 2 or 3.")
    end

    boundary_conditions = sign.(boundary_conditions)
    if length(boundary_conditions) == 1
        boundary_conditions = SVector{3, Int64}(boundary_conditions[1], 1, 1)
    elseif length(boundary_conditions) == 2
        boundary_conditions = SVector{3, Int64}(boundary_conditions[1], boundary_conditions[2], 1)
    elseif length(boundary_conditions) == 3
        boundary_conditions = SVector{3, Int64}(boundary_conditions)
    else
        error("Boundary conditions must be a vector of length 1, 2 or 3.")
    end

    sites = _build_sites(unitcell, L)
    bonds = _build_bonds(unitcell, L, boundary_conditions)

    return Lattice(L, boundary_conditions, sites, bonds)

end

function _sublattices(lattice::Lattice{T}) where {T<:AbstractArray}
    """Get the number of sublattices in the lattice."""
    return length(lattice.sites)÷prod(lattice.size)  ##### Number of sublattices per unit cell
end

function size(lattice::Lattice{T}) where {T<:AbstractArray}
    """Get the dof of the lattice."""
    return size(T)
end

function (lattice::Lattice{T})(site::Site)::Int64 where {T<:AbstractArray}
    """Get the site index in the lattice."""
    sublattices = _sublattices(lattice)  ##### Number of sublattices per unit cell
    cell_index = site.cell[1]+
        lattice.size[1]*(site.cell[2]+
        lattice.size[2]*site.cell[3])   ##### Calculate the cell index based on the site cell
    ##### check all sites in the cell
    for (s, cell_site) in enumerate(lattice.sites[sublattices*cell_index+1:sublattices*(cell_index+1)])
        if issame(cell_site, site)
            return sublattices*cell_index+s
        end
    end
    error("Site $(site) not found in the lattice.")
end


function show(io::IO, lattice::Lattice)
    printstyled(io, "Lattice size: " ; bold=true, color=:blue)
    print(io, lattice.size)
    printstyled(io, " | " ; bold=true, color=:red)
    printstyled(io, "Boundary conditions: " ; bold=true, color=:blue)
    print(io, lattice.boundary_conditions, "\n")
    printstyled(io, "Number of sites: " ; bold=true, color=:blue)
    println(io, length(lattice.sites))
    printstyled(io, "Number of bonds: " ; bold=true, color=:blue)
    println(io, length(lattice.bonds))
    return nothing
end
























end
