module configurations

using LinearAlgebra
using Logging
using Random
using StaticArrays


using ..VariationalQMC.Lattices: AbstractLattice, Lattice
using ..VariationalQMC.Hamiltonians: Hamiltonian

import Base: show, size

abstract type AbstractConfiguration end

struct Configuration{D} <: AbstractConfiguration
    occupancy ::  Vector{SVector{D, Int64}}   ##### A vector of bits of size localDim * sites, where each bit represents whether the orbital is occupied or not.
    fock ::  Vector{Int64}   ##### A vector of size sites, where each element is an integer representing the fock state of the site.
    kel ::  Vector{Int64}  ##### A dictionary mapping the filled particle index to the site * local index.
    slater ::  Matrix{ComplexF64}  ##### The Slater determinant matrix.
    W ::  Matrix{ComplexF64}  ##### The W matrix relevant for VMC updates.
end


function _sample_fixedsum(n::Int64, s::Int64, limit::Int64)::Vector{Int64}
    if s<0 || s > limit*n
        error("fixed sum must be between 0 and $(limit*n).")
    end
    ##### Initialize the occupancy vector
    x = zeros(Int64, n)
    options = Set(1:n)
    for _ in 1:s
        i = rand(options)
        x[i] += 1
        if x[i] == limit
            pop!(options, i)
        end
    end
    return x
end


function _fock(occupancy::SVector{D, Int64})::Int64 where {D}
    ##### Calculate the fock state from the occupancy vector
    return 1+Int64(BitVector(occupancy).chunks[1])
end

function _occupancy(fock::Int64, dof::Int64)::SVector{D, Int64} where {D}
    ##### Calculate the occupancy vector from the fock state
    return SVector{D, Int64}(vcat(digits(fock-1, base = 2, pad = dof)...))
end


function generate(lattice::AbstractLattice,
    filling::Int64=rand(0:length(lattice.sites)*first(size(lattice))),
    orbital_filling::Vector{Int64}=_sample_fixedsum(first(size(lattice)), filling, length(lattice.sites)) ;
    seed::Int64=0)
    ##### Set the random seed for reproducibility
    Random.seed!(seed)

    dof = first(size(lattice))
    L = length(lattice.sites)
    ##### total number of particles #####
    if filling<0 || filling > L*dof
        error("Number of particles must be between 0 and $(L*dof).")
    end
    ##### total number of particles per orbitals #####
    if length(orbital_filling) != dof
        error("Orbital filling must be a vector of length $(dof).")
    end
    if sum(orbital_filling) != filling
        error("Orbital filling must sum to the total number of particles $(filling).")
    end
    ##### Generate a random configuration of the lattice with given orbital fillings #####
    orbital_occupancies = Vector{Int64}[]
    for i in 1:dof
        orbital_occupancy = shuffle(vcat(ones(Int64, orbital_filling[i]), zeros(Int64, L - orbital_filling[i])))
        push!(orbital_occupancy, occupancy)
    end

    occupancy = Vector{SVector{dof, Int64}}[]
    for i in 1:L
        push!(occupancy, SVector{dof, Int64}(getindex.(orbital_occupancies, i)))
    end

    fock_state = _fock.(occupancy)
    occupied = findall(==(1), reduce(vcat, occupancy))
    kel = zeros(Int64, L*dof)
    kel[occupied] = 1:length(occupied)

    slater = zeros(ComplexF64, filling, filling)
    W = zeros(ComplexF64, L*dof, filling)

    return Configuration{dof}(occupancy, fock_state, kel, slater, W)
end












end
