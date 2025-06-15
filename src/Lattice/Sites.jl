module Sites

using StaticArrays
using Random
import Base.show

export Site
export translate
export issame


struct Site
    ##### The real-space lattice vector which connects a site to a reference unit-cell.
    ##### In units of the unit-cell primitive vectors
    position::SVector{3, Float64}
    cell::SVector{3, Int64}
end


function Site(
    position::Vector{Float64} = zeros(Float64, 3),
    cell::Vector{Int64} = zeros(Int64, 3),)

    return Site(SVector{3, Float64}(position), SVector{3, Int64}(cell))
end


function issame( site1::Site, site2::Site )
    return site1.cell == site2.cell &&
        isapprox(site1.position, site2.position ; atol=1e-6, rtol=1e-6)
end


function translate(site::Site,
    offset::SVector{3, Int64},
    position_offset::SVector{3, Float64})
    """Translate a site by a given offset in the unit-cell and position space."""
    return Site(site.position + position_offset, site.cell + offset)
end


function show(io::IO, site::Site)
    printstyled(io, "position = " ; bold=true, color=:blue)
    print(io, site.position)
    printstyled(io, " | " ; bold=true, color=:red)
    printstyled(io, "cell = " ; bold=true, color=:blue)
    print(io, site.cell)
    return nothing
end






end
