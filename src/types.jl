"""
    Species(number, occupancy = 1)
    Species(symbol, occupancy = 1)

An element, by its atomic number, and the share of a site it fills.
"""
struct Species
    number::UInt8
    occupancy::Float64
    function Species(number::Integer, occupancy::Real=1.0)
        1 <= number <= length(SYMBOLS) || throw(ArgumentError("no element with this atomic number"))
        new(number, occupancy)
    end
end
Species(symbol::Union{Symbol,AbstractString}, occupancy::Real=1.0) = Species(atomic_number(symbol), occupancy)

"Atomic number of an element, from its symbol; 0 if there is none."
find_element(symbol::AbstractString) = something(findfirst(==(symbol), SYMBOLS), 0)

"Atomic number of an element or a species."
atomic_number(s::Species) = Int(s.number)
function atomic_number(symbol::AbstractString)
    n = find_element(symbol)
    n == 0 ? throw(ArgumentError(string("unknown element ", symbol))) : n
end
atomic_number(symbol::Symbol) = atomic_number(String(symbol))

"Symbol of an element, as a string."
symbol(number::Integer) = SYMBOLS[number]
symbol(s::Species) = SYMBOLS[s.number]

"Standard atomic weight (atomic mass units) of an element."
atomic_mass(number::Integer) = ATOMIC_MASS[number]
atomic_mass(s::Species) = ATOMIC_MASS[s.number]

"""
    Site(position, species)

A place in the unit cell: its fractional coordinates, and the elements found there. A site shared by Al and Si has two species; where occupancies add up to less than one the site is partly empty.
"""
struct Site
    position::SVector{3,Float64}
    species::Vector{Species}
end
Site(position, species::Species) = Site(position, [species])

"The species with the largest share of a site."
function main_species(s::Site)
    best = s.species[1]
    for q in s.species; q.occupancy > best.occupancy && (best = q); end
    best
end

"""
    SymOp(rotation, translation)

A symmetry operation on fractional coordinates: `op(x) = rotation * x + translation`.
"""
struct SymOp
    rotation::SMatrix{3,3,Int,9}
    translation::SVector{3,Float64}
end
(op::SymOp)(x) = op.rotation * x + op.translation
SymOp() = SymOp(SMatrix{3,3,Int,9}(1, 0, 0, 0, 1, 0, 0, 0, 1), zeros(SVector{3,Float64}))

"""
    Crystal(name, lattice, sites, symmetry = [SymOp()])

The structure of a crystal. The columns of `lattice` are the axes a, b, c (Å) in Cartesian coordinates, `sites` are all sites of the cell and `symmetry` all its symmetry operations.

Structures read from files have y parallel to b and x to a* (the normal of (100)), so that z is in the plane of b and c. In a cell with right angles x, y, z are a, b, c.
"""
struct Crystal
    name::String
    lattice::SMatrix{3,3,Float64,9}
    sites::Vector{Site}
    symmetry::Vector{SymOp}
end
Crystal(name, lattice, sites) = Crystal(name, lattice, sites, [SymOp()])

function Base.show(io::IO, c::Crystal)
    print(io, "Crystal(", c.name, ", ")
    for (n, x) in composition(c)
        print(io, SYMBOLS[n]); x ≈ 1 || print(io, isinteger(round(x; digits=3)) ? round(Int, x) : round(x; digits=2)); print(io, ' ')
    end
    print(io, "in ", round(volume(c); digits=1), " Å³)")
end

"The axes a, b, c as columns, from their lengths and the angles between them in degrees: y along b, x along a*."
function lattice_matrix(a, b, c, α, β, γ)
    cα, cβ, cγ = cosd(α), cosd(β), cosd(γ)
    az = (cβ - cγ * cα) / sind(α)
    x² = 1 - cγ^2 - az^2
    x² > 0 && min(a, b, c) > 0 || throw(ArgumentError("these lengths and angles make no cell"))
    SMatrix{3,3,Float64,9}(a * sqrt(x²), a * cγ, a * az, 0, b, 0, 0, c * cα, c * sind(α))
end

"Lengths of the axes (Å) and the angles between them (degrees): a, b, c, α, β, γ."
function cell_parameters(c::Crystal)
    a, b, d = c.lattice[:, 1], c.lattice[:, 2], c.lattice[:, 3]
    angle(u, v) = atand(norm(cross(u, v)), dot(u, v))
    (norm(a), norm(b), norm(d), angle(b, d), angle(a, d), angle(a, b))
end

"Volume of the unit cell (Å³)."
volume(c::Crystal) = abs(det(c.lattice))

"The number of atoms of each element in the unit cell, as pairs of atomic number and number of atoms, in order of atomic number."
function composition(c::Crystal)
    n = zeros(length(SYMBOLS))
    for s in c.sites, q in s.species; n[q.number] += q.occupancy; end
    [i => n[i] for i in eachindex(n) if n[i] > 0]
end

const AMU_PER_A3 = 1660.53906892          # kg/m³ of one atomic mass unit per Å³ (CODATA 2022)

"Density of the perfect crystal (kg/m³). Atoms missing from the structure file, often hydrogen, are missing here as well."
function density(c::Crystal)
    m = 0.0
    for s in c.sites, q in s.species; m += q.occupancy * atomic_mass(q); end
    AMU_PER_A3 * m / volume(c)
end

"Distance (Å) between two places given by fractional coordinates, to the nearest periodic image (for distances that are small against the cell)."
function periodic_distance(lattice, x, y)
    δ = x - y
    norm(lattice * (δ - round.(δ)))
end
