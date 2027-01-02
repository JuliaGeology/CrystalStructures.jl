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
Species(symbol::Union{Symbol, AbstractString}, occupancy::Real=1.0) = Species(atomic_number(symbol), occupancy)

# Atomic number of an element, from its symbol; 0 if there is none.
find_element(symbol::AbstractString) = something(findfirst(==(symbol), SYMBOLS), 0)

"""
    atomic_number(symbol) -> Int
    atomic_number(species) -> Int

Return the atomic number of an element, given by its symbol (a string or a `Symbol`), or of a [`Species`](@ref). An unknown symbol is an error.

# Examples

```jldoctest
julia> atomic_number("Si")
14
```
"""
atomic_number(s::Species) = Int(s.number)
function atomic_number(symbol::AbstractString)
    n = find_element(symbol)
    n == 0 ? throw(ArgumentError(string("unknown element ", symbol))) : n
end
atomic_number(symbol::Symbol) = atomic_number(String(symbol))

"""
    symbol(number) -> String
    symbol(species) -> String

Return the symbol of an element, given by its atomic number, or of a [`Species`](@ref).

# Examples

```jldoctest
julia> symbol(14)
"Si"
```
"""
symbol(number::Integer) = SYMBOLS[number]
symbol(s::Species) = SYMBOLS[s.number]

"""
    atomic_mass(number) -> Float64
    atomic_mass(species) -> Float64

Return the standard atomic weight (atomic mass units) of an element, given by its atomic number, or of a [`Species`](@ref), whatever its occupancy.
"""
atomic_mass(number::Integer) = ATOMIC_MASS[number]
atomic_mass(s::Species) = ATOMIC_MASS[s.number]

"""
    Site(position, species, displacement = zeros)

A place in the unit cell: its fractional coordinates, and the elements found there. A site shared by Al and Si has two species; where occupancies add up to less than one the site is partly empty.

`displacement` says how far the atoms stray from the place by the motion of heat and by disorder: the mean of **u** **u**ᵀ, with **u** in fractional coordinates as the position is. Zero stands for not known. [`displacements`](@ref) gives it in Å².
"""
struct Site
    position::SVector{3, Float64}
    species::Vector{Species}
    displacement::SMatrix{3, 3, Float64, 9}
end
Site(position, species::Vector{Species}) = Site(position, species, zeros(SMatrix{3, 3, Float64, 9}))
Site(position, species::Species) = Site(position, [species])

# The same site after the change of coordinates x → W x + t, brought into the cell.
carried(s::Site, W, t) = Site(inside.(W * s.position + t), copy(s.species), W * s.displacement * W')

# The atoms on a site: less than one where it is partly empty.
function filled(s::Site)
    x = 0.0
    for q in s.species
        x += q.occupancy
    end
    x
end

"""
    main_species(site) -> Species

Return the species with the largest share of a [`Site`](@ref).
"""
function main_species(s::Site)
    best = s.species[1]
    for q in s.species
        q.occupancy > best.occupancy && (best = q)
    end
    best
end

"""
    SymOp(rotation, translation)

A symmetry operation on fractional coordinates: `op(x) = rotation * x + translation`.
"""
struct SymOp
    rotation::SMatrix{3, 3, Int, 9}
    translation::SVector{3, Float64}
end
(op::SymOp)(x) = op.rotation * x + op.translation
SymOp() = SymOp(SMatrix{3, 3, Int, 9}(1, 0, 0, 0, 1, 0, 0, 0, 1), zeros(SVector{3, Float64}))

"""
    AbstractStructure{D}

Atoms in space, repeated along `D` directions: 3 for a crystal, 2 for a slab, 0 for a grain or a molecule.
"""
abstract type AbstractStructure{D} end

"""
    AbstractCrystal

Anything made of atoms that repeats in all three directions: `AbstractStructure{3}`. A type of your own works with the functions of this package if it has the fields of [`Crystal`](@ref), or methods for [`lattice`](@ref), [`sites`](@ref), [`symmetry`](@ref), [`reference`](@ref), [`doi`](@ref), [`temperature`](@ref) and [`pressure`](@ref).
"""
const AbstractCrystal = AbstractStructure{3}

Base.broadcastable(x::AbstractStructure) = Ref(x)          # one thing, as in `spacing.(crystal, planes)`

"""
    lattice(crystal) -> SMatrix{3, 3}

Return the axes of the unit cell in Cartesian coordinates (Å), as the columns of a matrix. Those of a [`Slab`](@ref) are two, in a 3 × 2 matrix.
"""
lattice(c::AbstractCrystal) = c.lattice

"""
    sites(crystal) -> Vector{Site}

Return all sites of the unit cell, those that symmetry makes equal among them. See [`orbits`](@ref) for which these are.
"""
sites(c::AbstractCrystal) = c.sites

"""
    symmetry(crystal) -> Vector{SymOp}

Return the symmetry operations that a crystal lists, those of its file as a rule. See [`find_symmetry`](@ref) for finding them from the atoms.
"""
symmetry(c::AbstractCrystal) = c.symmetry

"""
    reference(structure) -> String

Return the paper that a structure is from, as text to cite; empty if it is not known.
"""
reference(c::AbstractCrystal) = c.reference

"""
    doi(structure) -> String

Return the digital object identifier of the paper that a structure is from; empty if it has none or it is not known.
"""
doi(c::AbstractCrystal) = c.doi

"""
    temperature(structure) -> Float64

Return the temperature (K) at which a structure was measured. One read from a file that does not say is taken to be at 293.15 K. `NaN` if it is not known, as for a crystal built by hand, or not the same for all parts of it.
"""
temperature(c::AbstractCrystal) = c.temperature

"""
    pressure(structure) -> Float64

Return the pressure (Pa) at which a structure was measured. One read from a file that does not say is taken to be at 1 bar, 1e5 Pa. `NaN` if it is not known, as for a crystal built by hand, or not the same for all parts of it. That is the pressure of the air, which many papers give as 0.
"""
pressure(c::AbstractCrystal) = c.pressure

"""
    displacements(crystal) -> Vector{SMatrix{3, 3}}

Return how far the atoms of each of the [`sites`](@ref) stray from their place, by the motion of heat and by disorder: the mean squares ⟨uᵢ uⱼ⟩ (Å²) along the Cartesian axes. A third of the trace is the U of papers, the mean square along any one direction. Zero stands for not known.
"""
displacements(c::AbstractCrystal) = [lattice(c) * s.displacement * lattice(c)' for s in sites(c)]

"""
    Crystal(name, lattice, sites, symmetry = [SymOp()]; reference = "", doi = "", temperature = NaN, pressure = NaN)
    Crystal(crystal; name, lattice, sites, symmetry, reference, doi, temperature, pressure)

The structure of a crystal. The columns of `lattice` are the axes a, b, c (Å) in Cartesian coordinates, `sites` are all sites of the cell and `symmetry` all its symmetry operations.

`reference` and `doi` say which paper the structure is from. Files give them, and they stay with the crystal when it is changed (the second form: a copy with some fields replaced), written or converted. Please cite that paper when you use the structure. `temperature` (K) and `pressure` (Pa) are those of the measurement and stay with it in the same way.

Structures read from files have y parallel to b and x to a* (the normal of (100)), so that z is in the plane of b and c. In a cell with right angles x, y, z are a, b, c.
"""
struct Crystal <: AbstractCrystal
    name::String
    lattice::SMatrix{3, 3, Float64, 9}
    sites::Vector{Site}
    symmetry::Vector{SymOp}
    reference::String
    doi::String
    temperature::Float64
    pressure::Float64
end
Crystal(name, lattice, sites, symmetry=[SymOp()]; reference="", doi="", temperature=NaN, pressure=NaN) = Crystal(name, lattice, sites, symmetry, reference, doi, temperature, pressure)
Crystal(c::Crystal; name=c.name, lattice=c.lattice, sites=c.sites, symmetry=c.symmetry, reference=c.reference, doi=c.doi, temperature=c.temperature, pressure=c.pressure) = Crystal(name, lattice, sites, symmetry, reference, doi, temperature, pressure)

Base.:(==)(a::Site, b::Site) = a.position == b.position && a.species == b.species && a.displacement == b.displacement
Base.hash(s::Site, h::UInt) = hash(s.displacement, hash(s.species, hash(s.position, hash(:Site, h))))
function Base.:(==)(a::Crystal, b::Crystal)
    a.name == b.name && a.lattice == b.lattice && a.sites == b.sites && a.symmetry == b.symmetry && a.reference == b.reference && a.doi == b.doi || return false
    isequal(a.temperature, b.temperature) && isequal(a.pressure, b.pressure)          # two that are not known are equal
end
function Base.hash(c::Crystal, h::UInt)
    h = hash(c.pressure, hash(c.temperature, hash(:Crystal, h)))
    hash(c.symmetry, hash(c.sites, hash(c.lattice, hash(c.name, hash(c.reference, hash(c.doi, h))))))
end

# What all of these have in common, or `NaN`.
common(x) = !isempty(x) && all(==(first(x)), x) ? first(x) : NaN

function Base.show(io::IO, c::Crystal)
    print(io, "Crystal(", c.name, ", ")
    for (n, x) in composition(c)
        print(io, SYMBOLS[n])
        x ≈ 1 || print(io, isinteger(round(x; digits=3)) ? round(Int, x) : round(x; digits=2))
        print(io, ' ')
    end
    print(io, "in ", round(volume(c); digits=1), " Å³)")
end
function Base.show(io::IO, ::MIME"text/plain", c::Crystal)
    show(io, c)
    a, b, d, α, β, γ = round.(cell_parameters(c); digits=4)
    print(io, "\n  a, b, c  ", a, ", ", b, ", ", d, " Å\n  α, β, γ  ", α, ", ", β, ", ", γ, "°\n  ", length(c.sites), " sites, ", length(c.symmetry), " symmetry operations")
    isnan(c.temperature) && isnan(c.pressure) || print(io, "\n  at ")
    isnan(c.temperature) || print(io, c.temperature, " K")
    isnan(c.temperature) || isnan(c.pressure) || print(io, " and ")
    isnan(c.pressure) || print(io, c.pressure, " Pa")
    isempty(c.reference) || print(io, "\n  ", c.reference)
    isempty(c.doi) || print(io, "\n  https://doi.org/", c.doi)
end

# The axes a, b, c as columns, from their lengths and the angles between them in degrees: y along b, x
# along a*.
function lattice_matrix(a, b, c, α, β, γ)
    cα, cβ, cγ = cosd(α), cosd(β), cosd(γ)
    az = (cβ - cγ * cα) / sind(α)
    x² = 1 - cγ^2 - az^2
    x² > 0 && min(a, b, c) > 0 || throw(ArgumentError("these lengths and angles make no cell"))
    SMatrix{3, 3, Float64, 9}(a * sqrt(x²), a * cγ, a * az, 0, b, 0, 0, c * cα, c * sind(α))
end

"""
    cell_parameters(crystal)

Return the lengths of the axes (Å) and the angles between them (degrees) as `(a, b, c, α, β, γ)`.

# Examples

```jldoctest
julia> round.(cell_parameters(Crystal(:quartz)); digits=2)
(4.91, 4.91, 5.41, 90.0, 90.0, 120.0)

```
"""
function cell_parameters(c::AbstractCrystal)
    A = lattice(c)
    a, b, d = A[:, 1], A[:, 2], A[:, 3]
    angle(u, v) = atand(norm(cross(u, v)), dot(u, v))
    (norm(a), norm(b), norm(d), angle(b, d), angle(a, d), angle(a, b))
end

"""
    volume(crystal) -> Float64

Return the volume of the unit cell (Å³).
"""
volume(c::AbstractCrystal) = abs(det(lattice(c)))

"""
    composition(structure) -> Vector{Pair{Int, Float64}}

Count the atoms of each element in the unit cell, or in a piece of a crystal: pairs of atomic number and number of atoms, in order of atomic number. Shared and partly filled sites count by their occupancies.

# Examples

```jldoctest
julia> composition(Crystal(:quartz))
2-element Vector{Pair{Int64, Float64}}:
  8 => 6.0
 14 => 3.0

```
"""
function composition(c::AbstractStructure)
    n = zeros(length(SYMBOLS))
    for (s, m) in zip(sites(c), counts(c)), q in s.species
        n[q.number] += m * q.occupancy
    end
    [i => n[i] for i in eachindex(n) if n[i] > 0]
end

const AMU_PER_A3 = 1660.53906892          # kg/m³ of one atomic mass unit per Å³ (CODATA 2022)

"""
    density(structure) -> Float64

Return the density of the perfect crystal (kg/m³). Atoms missing from the structure file, often hydrogen, are missing here as well.

# Examples

```jldoctest
julia> round(Int, density(Crystal(:quartz)))
2649

```
"""
function density(c::AbstractStructure)
    m = 0.0
    for (s, n) in zip(sites(c), counts(c)), q in s.species
        m += n * q.occupancy * atomic_mass(q)
    end
    AMU_PER_A3 * m / volume(c)
end

# Distance (Å) between two places given by fractional coordinates, to the nearest periodic image (for
# distances that are small against the cell).
function periodic_distance(lattice, x, y)
    δ = x - y
    norm(lattice * (δ - round.(δ)))
end
