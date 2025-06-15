using VariationalQMC
using Test

@testset "VariationalQMC.jl" begin
    # Write your tests here.
    primitives = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    unitcell = UnitCell(primitives)
    a = Site()
    add!(unitcell, a, "A")
    add!(unitcell, "A", "A", [1, 0, 0], zeros(2, 2) ; label="x")
    add!(unitcell, "A", "A", [0, 1, 0], zeros(2, 2) ; label="y")
    lattice = Lattice(unitcell, [2, 2, 1])
    @test length(lattice.sites) == 4
    @test length(lattice.bonds) == 8

end
