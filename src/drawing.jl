# What a drawing of a crystal shows, as plain coordinates: the extensions for Makie and Plots only pass it on.

# Pauling electronegativity of the elements that can be the anion of a mineral, 0 for all others
# (Allred 1961, J. Inorg. Nucl. Chem. 17:215; only their order is used).
function anion_strength(z)
    z == 1 ? 2.20 : z == 6 ? 2.55 : z == 7 ? 3.04 : z == 8 ? 3.44 : z == 9 ? 3.98 : z == 15 ? 2.19 : z == 16 ? 2.58 : z == 17 ? 3.16 :
    z == 33 ? 2.18 : z == 34 ? 2.55 : z == 35 ? 2.96 : z == 52 ? 2.10 : z == 53 ? 2.66 : 0.0
end

"""
    Contact

Two neighbouring atoms of a crystal, as found by [`contacts`](@ref).

# Fields

- `i`, `j`: the numbers of their sites
- `shift`: how many cells along each axis the cell of the second is from that of the first
- `distance`: how far they are apart (Å)
"""
struct Contact
    i::Int
    j::Int
    shift::SVector{3, Int}
    distance::Float64
end

"""
    ContactRule

Which atoms of a crystal to join: [`RadiusRule`](@ref) or [`DistanceRule`](@ref). A rule of your own needs a method of `CrystalStructures.limit(rule, a::Site, b::Site)`, the largest distance (Å) at which two sites are joined, and may have one of `CrystalStructures.prune(rule, crystal, pairs)`, which leaves out some of the pairs found.
"""
abstract type ContactRule end

"""
    RadiusRule(tolerance = 1.2)

Join atoms no further apart than `tolerance` times the sum of their covalent radii.

In a crystal with anions, one of the two has to be an anion, or both be elements that can be (S in pyrite). An element that can be an anion counts as a cation where it is joined to a stronger one: S to O in a sulphate, C to O in a carbonate.
This is a rule for drawing. It says nothing of how strong a bond is.
"""
struct RadiusRule <: ContactRule
    tolerance::Float64
end
RadiusRule() = RadiusRule(1.2)

"""
    DistanceRule(distance)

Join all atoms no further apart than `distance` (Å).
"""
struct DistanceRule <: ContactRule
    distance::Float64
end

limit(r::RadiusRule, a::Site, b::Site) = r.tolerance * (radius(a) + radius(b))
limit(r::DistanceRule, ::Site, ::Site) = r.distance

prune(::ContactRule, c, near) = near
function prune(::RadiusRule, c, near)
    anion = anions(c, near)
    any(anion) || return near
    able = [anion_strength(atomic_number(main_species(s))) > 0 for s in sites(c)]
    filter(p -> anion[p.i] || anion[p.j] || (able[p.i] && able[p.j]), near)
end

"""
    contacts(crystal, rule = RadiusRule()) -> Vector{Contact}

Find the pairs of atoms that a [`ContactRule`](@ref) joins, each once.
"""
contacts(c::AbstractCrystal, rule::ContactRule=RadiusRule()) = prune(rule, c, neighbours(c, rule))

# Which sites hold an anion: an element that can be one, and is not joined to a stronger one.
function anions(c::AbstractCrystal, near::Vector{Contact})
    χ = [anion_strength(atomic_number(main_species(s))) for s in sites(c)]
    out = χ .> 0
    for p in near
        χ[p.i] > χ[p.j] ? (out[p.j] = false) : χ[p.j] > χ[p.i] ? (out[p.i] = false) : nothing
    end
    out
end

# Covalent radius (Å) of an element, or of the main one of a site; 1.5 where the table has none.
radius(s::Site) = radius(main_species(s).number)
function radius(number::Integer)
    r = COVALENT_RADIUS[number]
    isnan(r) ? 1.5 : r
end

# All pairs of atoms within the limit of a rule, each once.
function neighbours(c::AbstractCrystal, rule::ContactRule)
    A = lattice(c)
    B = inv(A)
    S = sites(c)
    out = Contact[]
    isempty(S) && return out
    reach = maximum(limit(rule, a, b) for a in S, b in S)
    # from the nearest image, at most half a cell away along each axis, as many further cells as the reach crosses
    n = ntuple(k -> floor(Int, reach * norm(B[k, :]) + 0.5 + 1e-9), Val(3))
    for i in eachindex(S), j in i:length(S)
        near = round.(Int, S[i].position - S[j].position)
        most = limit(rule, S[i], S[j])
        for w in -n[3]:n[3], v in -n[2]:n[2], u in -n[1]:n[1]
            shift = near + SVector{3, Int}(u, v, w)
            i == j && (iszero(shift) || upright(shift) != shift) && continue        # a site and its own image: one of the two directions
            d = norm(A * (S[j].position + shift - S[i].position))
            0.1 < d <= most && push!(out, Contact(i, j, shift, d))
        end
    end
    out
end

"""
    Polyhedron

The polyhedron that the anions around a cation make, part of a [`Drawing`](@ref).

# Fields

- `atom`: the number of the cation among the drawn atoms
- `faces`: for each face its corners (Å), in order around it
"""
struct Polyhedron
    atom::Int
    faces::Vector{Vector{SVector{3, Float64}}}
end

"""
    Drawing

What to draw of a crystal, in Cartesian coordinates (Å): the `positions` of the atoms and the site of each, the `bonds` as pairs of atoms, the `edges` of the cells and the `polyhedra`. See [`drawing`](@ref).
"""
struct Drawing
    positions::Vector{SVector{3, Float64}}
    sites::Vector{Int}
    bonds::Vector{Tuple{Int, Int}}
    edges::Vector{Tuple{SVector{3, Float64}, SVector{3, Float64}}}
    polyhedra::Vector{Polyhedron}
end

"""
    drawing(crystal; cells = (1, 1, 1), rule = RadiusRule(), complete = true, polyhedra = true) -> Drawing

Work out what to draw of a crystal: the atoms in a block of `cells` along each axis, those on all its faces included, and what `rule` joins (see [`ContactRule`](@ref)). With `complete`, the anions around each cation of the block are drawn even if they lie outside. `polyhedra` are made for cations with at least four anions.
"""
function drawing(c::AbstractCrystal; cells::NTuple{3, Int}=(1, 1, 1), rule::ContactRule=RadiusRule(), complete::Bool=true, polyhedra::Bool=true)
    all(>(0), cells) || throw(ArgumentError("there has to be at least one cell along each axis"))
    chosen = Tuple{Int, SVector{3, Int}}[]
    ε = 1e-3
    for (i, s) in enumerate(sites(c))
        for w in -1:cells[3], v in -1:cells[2], u in -1:cells[1]
            y = s.position + SVector{3, Int}(u, v, w)
            all(k -> -ε <= y[k] <= cells[k] + ε, 1:3) && push!(chosen, (i, SVector{3, Int}(u, v, w)))
        end
    end
    joined_up(c, chosen, cell_edges(lattice(c), cells), rule, complete, polyhedra)
end

"""
    drawing(piece; rule = RadiusRule(), complete = false, polyhedra = false) -> Drawing

Work out what to draw of a piece: its atoms, and the edges of its region if that is a [`Convex`](@ref).
"""
drawing(p::Piece; rule::ContactRule=RadiusRule(), complete::Bool=false, polyhedra::Bool=false) =
    joined_up(p.crystal, [(a.site, a.cell) for a in atoms(p)], region_edges(p.region), rule, complete, polyhedra)

drawing(s::Slab; kw...) = drawing(Piece(s); kw...)

"""
    drawing(aggregate; ...) -> Drawing

Work out what to draw of an aggregate: its pieces, with nothing joined between them.
"""
function drawing(x::Aggregate; kw...)
    out = Drawing(SVector{3, Float64}[], Int[], Tuple{Int, Int}[], Tuple{SVector{3, Float64}, SVector{3, Float64}}[], Polyhedron[])
    before = 0
    for p in x.pieces
        d = drawing(p; kw...)
        n = length(out.sites)
        append!(out.positions, d.positions)
        append!(out.sites, d.sites .+ before)
        append!(out.edges, d.edges)
        for (i, j) in d.bonds
            push!(out.bonds, (i + n, j + n))
        end
        for q in d.polyhedra
            push!(out.polyhedra, Polyhedron(q.atom + n, q.faces))
        end
        before += length(sites(p))
    end
    out
end

region_edges(::Region) = Tuple{SVector{3, Float64}, SVector{3, Float64}}[]
region_edges(r::Convex) = [(f[k], f[k == length(f) ? 1 : k + 1]) for f in faces(r) for k in eachindex(f)]

# The drawing of the atoms `chosen`, by site and cell.
function joined_up(c::AbstractCrystal, chosen, edges, rule, complete, polyhedra)
    A = lattice(c)
    S = sites(c)
    near = neighbours(c, rule)
    anion = anions(c, near)
    joined = prune(rule, c, near)
    partners = [Tuple{Int, SVector{3, Int}}[] for _ in S]
    for p in joined
        push!(partners[p.i], (p.j, p.shift))
        push!(partners[p.j], (p.i, -p.shift))
    end
    positions = SVector{3, Float64}[]
    site = Int[]
    shifts = SVector{3, Int}[]
    index = Dict{Tuple{Int, SVector{3, Int}}, Int}()
    function add(i, shift)
        haskey(index, (i, shift)) && return
        push!(positions, A * (S[i].position + shift))
        push!(site, i)
        push!(shifts, shift)
        index[(i, shift)] = length(site)
        return
    end
    for (i, shift) in chosen
        add(i, shift)
    end
    inside = length(site)
    mixed = any(anion)
    if complete && mixed
        for k in 1:inside
            anion[site[k]] || for (j, s) in partners[site[k]]
                anion[j] && add(j, shifts[k] + s)
            end
        end
    end
    bonds = Tuple{Int, Int}[]
    shapes = Polyhedron[]
    for k in eachindex(site)
        corners = SVector{3, Float64}[]
        whole = true
        for (j, s) in partners[site[k]]
            m = get(index, (j, shifts[k] + s), 0)
            m > k && push!(bonds, (k, m))
            anion[j] && (m == 0 ? (whole = false) : push!(corners, positions[m]))
        end
        if polyhedra && whole && !anion[site[k]] && length(corners) >= 4
            faces = hull(corners)
            isempty(faces) || push!(shapes, Polyhedron(k, faces))
        end
    end
    Drawing(positions, site, bonds, edges, shapes)
end

# The edges of a block of cells.
function cell_edges(A, cells)
    out = Tuple{SVector{3, Float64}, SVector{3, Float64}}[]
    for k in 1:3
        step = SVector{3, Int}(k == 1, k == 2, k == 3)
        for w in 0:cells[3], v in 0:cells[2], u in 0:cells[1]
            x = SVector{3, Int}(u, v, w)
            x[k] < cells[k] && push!(out, (A * x, A * (x + step)))
        end
    end
    out
end

# The faces of the convex body with these corners, none if they lie in one plane. Every plane through
# three corners is tried: there are few.
function hull(p::Vector{SVector{3, Float64}})
    faces = Vector{SVector{3, Float64}}[]
    seen = SVector{3, Float64}[]
    n = length(p)
    size = 0.0
    for q in p
        size = max(size, norm(q - p[1]))
    end
    flat = 1e-2 * size
    for i in 1:n-2, j in i+1:n-1, k in j+1:n
        across = cross(p[j] - p[i], p[k] - p[i])
        norm(across) > flat * size || continue
        across = normalize(across)
        low = 0.0
        high = 0.0
        for q in p
            h = dot(across, q - p[i])
            low = min(low, h)
            high = max(high, h)
        end
        high > flat && low < -flat && continue                          # corners on both sides: not a face
        high <= flat && low >= -flat && return empty!(faces)            # all in one plane
        m = high > flat ? -across : across                              # outwards
        known = false
        for s in seen
            known |= dot(s, m) > 0.9999
        end
        known && continue                                               # this face came up with three others of its corners
        push!(seen, m)
        push!(faces, around([q for q in p if abs(dot(m, q - p[i])) <= flat], m))
    end
    faces
end

# Points of a plane with the normal `m`, in order around their middle.
function around(q::Vector{SVector{3, Float64}}, m)
    middle = sum(q) / length(q)
    x = normalize(q[1] - middle)
    y = cross(m, x)
    q[sortperm([atan(dot(v - middle, y), dot(v - middle, x)) for v in q])]
end

# Colour (red, green, blue) to draw a site in: that of its element, or the mean of its elements
# weighted by their shares.
function site_color(s::Site)
    r = g = b = 0.0
    total = 0.0
    for q in s.species
        c = COLORS[q.number]
        r += q.occupancy * c[1]
        g += q.occupancy * c[2]
        b += q.occupancy * c[3]
        total += q.occupancy
    end
    (r / total, g / total, b / total)
end

"""
    crystalplot(crystal; cells = (1, 1, 1), bonds = true, polyhedra = true, edges = true, complete = true, rule = RadiusRule(), atomscale = 0.35)
    crystalplot!(axis, crystal; ...)

Draw a crystal with Makie, which has to be loaded (`using GLMakie` or `CairoMakie`). Atoms are spheres of `atomscale` times their covalent radius. A site shared by several elements has the mean of their colours. See [`drawing`](@ref) for the other options.

A finite piece, a slab or an aggregate is drawn with the edges of its region, and without polyhedra unless you ask for them.

With Plots, use `plot(crystal)`.
"""
function crystalplot end

"""
    crystalplot!(axis, crystal; kwargs...)

Draw a crystal into an axis that is there already. The keywords are those of [`crystalplot`](@ref).
"""
function crystalplot! end
