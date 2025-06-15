module Hamiltonians

using LinearAlgebra
using StaticArrays
using Logging

using ..VariationalQMC.Lattices: AbstractLattice, Lattice

import Base: size, show

export Hamiltonian

struct Hamiltonian
    matrix::Matrix{ComplexF64}
    bands::Vector{Float64}
    states::Matrix{ComplexF64}
end


function Hamiltonian(lattice::Lattice{T} ;
    default::Float64=1.0, kwargs...) where {T<:AbstractArray}
    # Initialize the Hamiltonian matrix
    dof = first(size(lattice))
    D = length(lattice.sites)*dof
    matrix = zeros(ComplexF64, D, D)
    # Fill the Hamiltonian matrix with the bond interactions
    for bond in lattice.bonds
        # Get the indices of the sites involved in the bond
        origin_index = lattice(bond.origin)
        target_index = lattice(bond.target)
        ##### Get scaling factor for the bond interaction
        scaling = get(kwargs, Symbol(bond.label), get(kwargs, Symbol(split(bond.label)[begin]), default))
        # Fill the Hamiltonian matrix with the bond interaction
        matrix[(origin_index-1)*dof+1:origin_index*dof, (target_index-1)*dof+1:target_index*dof] += scaling*bond.data
        # If the bond is not self-adjoint, add the adjoint interaction as well
        if origin_index != target_index
            matrix[(target_index-1)*dof+1:target_index*dof, (origin_index-1)*dof+1:origin_index*dof] += scaling*adjoint(bond.data)
        end
    end

    ##### Diagonalize the Hamiltonian matrix to get the bands and states
    solution = eigen(Hermitian(matrix))
    bands = solution.values
    states = solution.vectors
    @info "Hamiltonian matrix diagonalized with $(length(bands)) bands."
    return Hamiltonian(matrix, bands, states)

end


function _check_gap(hamiltonian::Hamiltonian, threshold::Float64)::Bool
    # Check if the gap is above the threshold
    if (hamiltonian.bands[(D÷2)+1]-hamiltonian.bands[(D÷2)]) < threshold
        return false
    else
        return true
    end
end


function size(hamiltonian::Hamiltonian)
    # Return the size of the Hamiltonian matrix
    return size(hamiltonian.matrix)
end

function show(io::IO, hamiltonian::Hamiltonian)
    # Show the Hamiltonian matrix
    printstyled(io, "Hamiltonian: " ; bold=true, color=:blue)
    D = size(hamiltonian)
    print(io, "$(D)")
    printstyled(io, " | " ; bold=true, color=:red)
    printstyled(io, "Bandwidth: " ; bold=true, color=:blue)
    print(io, hamiltonian.bands[end]-hamiltonian.bands[begin], "\n")
end




















end
