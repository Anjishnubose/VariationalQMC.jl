module VariationalQMC

# Write your package code here.

################ Lattice Modules #####################
include("Lattice/Sites.jl")
using .Sites
export Site
export issame, translate

include("Lattice/Bonds.jl")
using .Bonds
export AbstractBond, Bond
export distance, offset, translate
export issame

include("Lattice/UnitCells.jl")
using .UnitCells
export AbstractUnitCell, UnitCell
export add!

include("Lattice/Lattices.jl")
using .Lattices
export AbstractLattice, Lattice

################ Hamiltonian Module #####################
include("Hamiltonian/Hamiltonians.jl")
using .Hamiltonians
export AbstractHamiltonian, Hamiltonian

end
