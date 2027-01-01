# Finite pieces of crystals: a region of space, and the atoms of a crystal in it

"""
    Region

A part of space: [`Convex`](@ref), [`Ball`](@ref), or what `∩` and `∪` make of two regions. `x in region` tells whether a point (Å) is in it, `region + v` moves it and `F * region` maps it as it does a crystal.

A region of your own needs a method of `in` for an `SVector{3,Float64}` and one of `CrystalStructures.extent(region, B)`, the lowest and the highest coordinates `B * x` in it.
"""
abstract type Region end

# An atom exactly on a face has to belong to one of the two sides. Every region is moved by this much (Å), far less than atoms differ in place and far more than rounding, in a direction that is in no lattice plane: faces are then never met exactly, and regions that share one share out its atoms.
const NUDGE = SVector(1.0, 0.6180339887, 0.4142135624) * 1e-5

"""
    Convex(normals, distances)
    Convex(crystal, plane => distance, ...; center = [0, 0, 0])
    Convex(crystal)

The region within a set of planes: the points `x` with `normal ⋅ x < distance` for all (Å). With a crystal the normals are those of its planes, at the given distances from `center` (Cartesian), without those that symmetry adds: for these see [`form`](@ref). Of a crystal alone, its unit cell.

Points exactly on a face count to one side of it: regions that fill space without gaps have each atom once.
"""
struct Convex <: Region
    normals::Vector{SVector{3, Float64}}
    distances::Vector{Float64}
    corners::Vector{SVector{3, Float64}}
    closed::Bool
    function Convex(normals::Vector{SVector{3, Float64}}, distances::Vector{Float64}, ::Nothing)       # as they are, not moved
        length(normals) == length(distances) || throw(ArgumentError("each plane needs a distance"))
        N = SVector{3, Float64}[]
        D = Float64[]
        for (n, d) in zip(normals, distances)
            r = norm(n)
            r > 0 && isfinite(d) || throw(ArgumentError("a plane needs a normal and a finite distance"))
            k = findfirst(m -> norm(m - n / r) < 1e-10, N)
            if k === nothing
                push!(N, n / r)
                push!(D, d / r)
            else
                D[k] = min(D[k], d / r)
            end
        end
        new(N, D, find_corners(N, D), encloses(N))
    end
end
function Convex(normals, distances)
    N = SVector{3, Float64}[n for n in normals]
    Convex(N, Float64[d + dot(n, NUDGE) for (n, d) in zip(N, distances)], nothing)
end
Convex(c::AbstractCrystal, faces::Pair{Plane, <:Real}...; center=zeros(SVector{3,Float64})) = within(c, faces, false, SVector{3, Float64}(center))
function Convex(c::AbstractCrystal)
    A = lattice(c)
    B = inv(A)
    N = SVector{3, Float64}[]
    D = Float64[]
    for k in 1:3
        push!(N, B[k, :], -B[k, :])
        push!(D, 1.0, 0.0)
    end
    Convex(N, D)
end

"""
    form(crystal, plane => distance, ...; center = [0, 0, 0])

Return the region within the given planes and all that symmetry makes of them, each at its distance (Å) from `center`: the shape of a crystal with these faces, such as `form(quartz, Plane(1, 0, 0) => 20, Plane(1, 0, 1) => 22, Plane(0, 1, 1) => 23)`. With distances proportional to the surface energies it is the shape in equilibrium (Wulff).

A plane and its opposite are different faces, and both are there only if symmetry has both. Where it has not, as in {111} of sphalerite, give the opposite one too. Take the crystal as it comes: one that was multiplied by an uneven block of cells lists less symmetry.

The region goes with a crystal: `crystal ∩ form(crystal, ...)`.
"""
form(c::AbstractCrystal, faces::Pair{Plane, <:Real}...; center=zeros(SVector{3,Float64})) = within(c, faces, true, SVector{3, Float64}(center))

function within(c, faces, symmetric, center)
    N = SVector{3, Float64}[]
    D = Float64[]
    for (p, d) in faces
        for q in (symmetric ? equivalents(c, p; opposites=true) : [p])
            n = normalize(c, q)
            push!(N, n)
            push!(D, d + dot(n, center))
        end
    end
    Convex(N, D)
end

# The corners of the region within these planes: where three of them meet that no other cuts off.
function find_corners(N, D)
    out = SVector{3, Float64}[]
    flat = 1e-9 * (1 + maximum(abs, D; init=0.0))
    for i in eachindex(N), j in 1:i-1
        along = cross(N[i], N[j])
        for k in 1:j-1
            v = dot(along, N[k])
            abs(v) > 1e-9 || continue
            x = (D[k] * along + D[i] * cross(N[j], N[k]) + D[j] * cross(N[k], N[i])) / v
            inside = true
            for m in eachindex(N)
                inside &= m == i || m == j || m == k || dot(N[m], x) <= D[m] + flat
            end
            inside || continue
            known = false
            for y in out
                known |= norm(x - y) < 1e-6
            end
            known || push!(out, x)
        end
    end
    out
end

# Whether planes with these normals close off a region on all sides, whatever their distances: there
# is no direction in which one can go on for ever.
function encloses(N)
    flat = true
    for i in eachindex(N), j in 1:i-1
        along = cross(N[i], N[j])
        norm(along) > 1e-9 || continue
        flat = false
        up = down = true
        for n in N
            h = dot(n, along)
            up &= h <= 1e-9
            down &= h >= -1e-9
        end
        (up || down) && return false
    end
    !flat
end

"""
    Ball(radius, center = [0, 0, 0])

All points nearer than `radius` to `center` (Å).
"""
struct Ball <: Region
    radius::Float64
    center::SVector{3, Float64}
    Ball(radius::Float64, center::SVector{3, Float64}, ::Nothing) = new(radius, center)
end
Ball(radius::Real, center=zeros(SVector{3,Float64})) = Ball(Float64(radius), SVector{3, Float64}(center) + NUDGE, nothing)

struct Both{A<:Region, B<:Region} <: Region
    a::A
    b::B
end
struct Either{A<:Region, B<:Region} <: Region
    a::A
    b::B
end
Base.intersect(a::Region, b::Region) = Both(a, b)
Base.intersect(a::Convex, b::Convex) = Convex([a.normals; b.normals], [a.distances; b.distances], nothing)
Base.union(a::Region, b::Region) = Either(a, b)

function Base.in(x::SVector{3, Float64}, r::Convex)
    for i in eachindex(r.normals)
        dot(r.normals[i], x) < r.distances[i] || return false
    end
    true
end
Base.in(x::SVector{3, Float64}, r::Ball) = sum(abs2, x - r.center) < r.radius^2
Base.in(x::SVector{3, Float64}, r::Both) = x in r.a && x in r.b
Base.in(x::SVector{3, Float64}, r::Either) = x in r.a || x in r.b
Base.in(x::AbstractVector{<:Real}, r::Region) = SVector{3, Float64}(x) in r

const EVERYWHERE = SVector(Inf, Inf, Inf)
# The lowest and the highest coordinates `B * x` of the points of a region, or numbers beyond them;
# the lowest above the highest if there are none.
function extent(r::Convex, B)
    r.closed || return -EVERYWHERE, EVERYWHERE
    low, high = EVERYWHERE, -EVERYWHERE
    for x in r.corners
        y = B * x
        low = min.(low, y)
        high = max.(high, y)
    end
    low, high
end
function extent(r::Ball, B)
    x = B * r.center
    h = r.radius * SVector(norm(B[1, :]), norm(B[2, :]), norm(B[3, :]))
    (x - h, x + h)
end
function extent(r::Both, B)
    (l, h) = extent(r.a, B)
    (m, k) = extent(r.b, B)
    (max.(l, m), min.(h, k))
end
function extent(r::Either, B)
    (l, h) = extent(r.a, B)
    (m, k) = extent(r.b, B)
    (min.(l, m), max.(h, k))
end

const Map = SMatrix{3, 3, Float64, 9}
# each kind of structure and region has methods for `Map * x` and `x + v`, these make the others
const Movable = Union{AbstractStructure, Region}
Base.:*(F::AbstractMatrix{<:Real}, x::Movable) = Map(F) * x
Base.:*(F::UniformScaling, x::Movable) = Map(F) * x
Base.:-(x::Movable, v::AbstractVector{<:Real}) = x + (-v)

function Base.:+(r::Convex, v::AbstractVector{<:Real})
    w = SVector{3, Float64}(v)
    Convex(r.normals, [d + dot(n, w) for (n, d) in zip(r.normals, r.distances)], nothing)
end
Base.:+(r::Ball, v::AbstractVector{<:Real}) = Ball(r.radius, r.center + SVector{3, Float64}(v), nothing)
Base.:+(r::Both, v::AbstractVector{<:Real}) = Both(r.a + v, r.b + v)
Base.:+(r::Either, v::AbstractVector{<:Real}) = Either(r.a + v, r.b + v)
function Base.:*(F::Map, r::Convex)
    G = inv(F)'
    Convex([G * n for n in r.normals], r.distances, nothing)
end
function Base.:*(F::Map, r::Ball)
    s = cbrt(abs(det(F)))
    s > 0 && norm(F' * F / s^2 - I) < 1e-9 || throw(ArgumentError("a ball can be turned and scaled, but not strained"))
    Ball(s * r.radius, F * r.center, nothing)
end
Base.:*(F::Map, r::Both) = Both(F * r.a, F * r.b)
Base.:*(F::Map, r::Either) = Either(F * r.a, F * r.b)

# The faces of a convex region that it has corners on: each a list of these, in order around it (Å).
function faces(r::Convex)
    out = Vector{SVector{3, Float64}}[]
    flat = 1e-6
    for (n, d) in zip(r.normals, r.distances)
        q = [x for x in r.corners if abs(dot(n, x) - d) < flat]
        length(q) >= 3 && push!(out, around(q, n))
    end
    out
end

"""
    volume(region) -> Float64

Return the volume of a region (Å³), `Inf` if it is open. There is none for combinations with a ball or with `∪`.
"""
function volume(r::Convex)
    isempty(r.corners) && return r.closed ? 0.0 : Inf
    r.closed || return Inf
    middle = sum(r.corners) / length(r.corners)
    v = 0.0
    for f in faces(r), k in 2:length(f)-1
        v += abs(dot(f[1] - middle, cross(f[k] - middle, f[k + 1] - middle))) / 6
    end
    v
end
volume(r::Ball) = 4π / 3 * r.radius^3

## --- Crystals in regions

"""
    crystal ∩ region
    intersect(crystal, region; whole = [])

Cut a finite [`Piece`](@ref) from a crystal: its atoms in the region. They are not made until [`atoms`](@ref) asks for them.

A cut goes between atoms wherever it falls. With `whole = ["C"]` each C and the atoms joined to it stay together, on the side that their middle is on: carbonate groups, or with `["H"]` hydroxyl and water. This is not possible for groups that share atoms without end, as the SiO₄ of quartz do.
"""
Base.intersect(c::Crystal, r::Region; whole=String[]) = Piece(c, r, middles_or_none(c, whole))
middles_or_none(c::Crystal, whole) = isempty(whole) ? zeros(SVector{3, Float64}, length(c.sites)) : middles(c, UInt8[atomic_number(e) for e in whole])
Base.intersect(r::Region, c::Crystal; whole=String[]) = intersect(c, r; whole)

"""
    Piece

A finite piece of a crystal, made by `crystal ∩ region`; see [`atoms`](@ref). `F * piece` and `piece + v` move it, `piece ∩ region` cuts it further, `composition`, `volume` and `density` work as for crystals.
"""
struct Piece{R<:Region} <: AbstractStructure{0}
    crystal::Crystal
    region::R
    middle::Vector{SVector{3, Float64}}          # Å, from each site to the place that decides whether it is in: itself, or the middle of its group
end
Base.intersect(p::Piece, r::Region) = Piece(p.crystal, p.region ∩ r, p.middle)
Base.:+(p::Piece, v::AbstractVector{<:Real}) = Piece(p.crystal + v, p.region + v, p.middle)
Base.:*(F::Map, p::Piece) = Piece(F * p.crystal, F * p.region, [F * m for m in p.middle])
sites(p::Piece) = p.crystal.sites
reference(p::Piece) = p.crystal.reference
doi(p::Piece) = p.crystal.doi
temperature(p::Piece) = p.crystal.temperature
pressure(p::Piece) = p.crystal.pressure
volume(p::Piece) = volume(p.region)
Base.show(io::IO, p::Piece) = print(io, "Piece of ", p.crystal.name, " with ", natoms(p), " atoms")

# From each site to the middle of the group that it is in: the atoms joined to one of these elements.
function middles(c::Crystal, elements::Vector{UInt8})
    A = c.lattice
    near = contacts(c)
    holds = [main_species(s).number in elements for s in c.sites]
    links = [Tuple{Int, SVector{3, Int}}[] for _ in c.sites]
    for p in near
        if holds[p.i] || holds[p.j]
            push!(links[p.i], (p.j, p.shift))
            push!(links[p.j], (p.i, -p.shift))
        end
    end
    out = zeros(SVector{3, Float64}, length(c.sites))
    seen = falses(length(out))
    cell = zeros(SVector{3, Int}, length(out))
    group = Int[]
    for start in eachindex(out)
        seen[start] && continue
        seen[start] = true
        empty!(group)
        push!(group, start)
        k = 1
        while k <= length(group)
            i = group[k]
            k += 1
            for (j, shift) in links[i]
                if !seen[j]
                    seen[j] = true
                    cell[j] = cell[i] + shift
                    push!(group, j)
                elseif cell[j] != cell[i] + shift
                    throw(ArgumentError(string("in ", c.name, " the groups around ", symbol(main_species(c.sites[holds[i] ? i : j])), " are joined without end and cannot be kept whole")))
                end
            end
        end
        middle = zero(SVector{3, Float64})
        for i in group
            middle += A * (c.sites[i].position + cell[i])
        end
        middle /= length(group)
        for i in group
            out[i] = middle - A * (c.sites[i].position + cell[i])
        end
    end
    out
end

"""
    Atom

An atom of a structure `x`: its Cartesian `position` (Å), the number of its `site` in `sites(x)`, which has the elements, the `cell` it is in, and the number of its `piece` in an [`Aggregate`](@ref).
"""
struct Atom
    position::SVector{3, Float64}
    site::Int
    cell::SVector{3, Int}
    piece::Int
end

struct Atoms{R<:Region}
    piece::Piece{R}
    first::SVector{3, Int}             # the cells to look through
    size::SVector{3, Int}
end

"""
    atoms(piece)

Iterate over the atoms of a piece of a crystal, one after the other as [`Atom`](@ref)s: `for a in atoms(piece)`, `collect(atoms(piece))`, `count(a -> a.position[3] > 0, atoms(piece))`. None are kept, so pieces can be larger than memory.
"""
function atoms(p::Piece)
    A = p.crystal.lattice
    B = inv(A)
    low, high = extent(p.region, B)
    none = Atoms(p, zero(SVector{3, Int}), zero(SVector{3, Int}))
    (isempty(p.crystal.sites) || any(low .> high)) && return none
    all(isfinite, low) && all(isfinite, high) || throw(ArgumentError("the region has no end; its planes do not close it off"))
    from, to = EVERYWHERE, -EVERYWHERE
    for i in eachindex(p.middle)
        x = p.crystal.sites[i].position + B * p.middle[i]
        from = min.(from, x)
        to = max.(to, x)
    end
    a = floor.(Int, low - to)
    b = ceil.(Int, high - from)
    Atoms(p, a, b - a .+ 1)
end
Base.eltype(::Type{<:Atoms}) = Atom
Base.IteratorSize(::Type{<:Atoms}) = Base.SizeUnknown()
function Base.iterate(x::Atoms, state=(0, 1))
    p = x.piece
    S = p.crystal.sites
    A = p.crystal.lattice
    cell, i = state
    n = prod(x.size)
    while cell < n
        w, rest = divrem(cell, x.size[1] * x.size[2])
        v, u = divrem(rest, x.size[1])
        shift = x.first + SVector(u, v, w)
        while i <= length(S)
            at = A * (S[i].position + shift)
            i += 1
            at + p.middle[i - 1] in p.region && return Atom(at, i - 1, shift, 1), (cell, i)
        end
        cell += 1
        i = 1
    end
    nothing
end

"""
    atoms(crystal)

Return the atoms of the unit cell of a crystal.
"""
atoms(c::AbstractCrystal) = (Atom(lattice(c) * s.position, i, zero(SVector{3, Int}), 1) for (i, s) in enumerate(sites(c)))

"""
    natoms(structure) -> Int

Count the atoms of a structure: in one cell, if it repeats. Partly filled sites count as one.

# Examples

```jldoctest
julia> natoms(Crystal(:halite) * (2, 2, 2))
64

```
"""
function natoms(x::AbstractStructure)
    n = 0
    for _ in atoms(x)
        n += 1
    end
    n
end
natoms(c::AbstractCrystal) = length(sites(c))

# How many atoms there are on each site of the crystal.
counts(c::AbstractCrystal) = ones(Int, length(sites(c)))
function counts(p::AbstractStructure)
    n = zeros(Int, length(sites(p)))
    for a in atoms(p)
        n[a.site] += 1
    end
    n
end
