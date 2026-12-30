# What a drawing of a crystal shows, as plain coordinates: the extensions for Makie and Plots only pass it on.

"Pauling electronegativity of the elements that can be the anion of a mineral, 0 for all others (Allred 1961, J. Inorg. Nucl. Chem. 17:215; only their order is used)."
function anion_strength(z)
    z == 1 ? 2.20 : z == 6 ? 2.55 : z == 7 ? 3.04 : z == 8 ? 3.44 : z == 9 ? 3.98 : z == 15 ? 2.19 : z == 16 ? 2.58 : z == 17 ? 3.16 :
    z == 33 ? 2.18 : z == 34 ? 2.55 : z == 35 ? 2.96 : z == 52 ? 2.10 : z == 53 ? 2.66 : 0.0
end

"Two neighbours: site `i` of one cell and site `j` of the cell `shift` away, `distance` (Å) apart."
struct Contact
    i::Int
    j::Int
    shift::SVector{3,Int}
    distance::Float64
end

"""
    contacts(crystal; tolerance = 1.15) -> Vector{Contact}

The pairs of atoms to join by a line in a drawing, each once: those no further apart than `tolerance` times the sum of their covalent radii.

In a crystal with anions, one of the two has to be an anion, or both be elements that can be (S in pyrite). An element that can be an anion counts as a cation where it is joined to a stronger one: S to O in a sulphate, C to O in a carbonate.
This is a rule for drawing. It says nothing of how strong a bond is.
"""
function contacts(c::Crystal; tolerance::Float64=1.15)
    near = neighbours(c, tolerance); anion = anions(c, near)
    any(anion) || return near
    able = [anion_strength(atomic_number(main_species(s))) > 0 for s in c.sites]
    filter(p -> anion[p.i] || anion[p.j] || (able[p.i] && able[p.j]), near)
end

"Which sites hold an anion: an element that can be one, and is not joined to a stronger one."
function anions(c::Crystal, near::Vector{Contact})
    χ = [anion_strength(atomic_number(main_species(s))) for s in c.sites]
    out = χ .> 0
    for p in near
        χ[p.i] > χ[p.j] ? (out[p.j] = false) : χ[p.j] > χ[p.i] ? (out[p.i] = false) : nothing
    end
    out
end

radius(s::Site) = (r = COVALENT_RADIUS[main_species(s).number]; isnan(r) ? 1.5 : r)

"All pairs of atoms within `tolerance` times the sum of their radii, each once."
function neighbours(c::Crystal, tolerance::Float64)
    A = c.lattice; B = inv(A); r = [radius(s) for s in c.sites]; out = Contact[]
    isempty(r) && return out
    reach = 2 * tolerance * maximum(r)
    # cells to search: those that a sphere of radius `reach` around any point of the cell can touch
    n = ntuple(k -> ceil(Int, reach * norm(B[k, :])) + 1, Val(3))
    for i in eachindex(c.sites), j in i:length(c.sites)
        near = round.(Int, c.sites[i].position - c.sites[j].position)
        for w in -n[3]:n[3], v in -n[2]:n[2], u in -n[1]:n[1]
            shift = near + SVector{3,Int}(u, v, w)
            i == j && (iszero(shift) || upright(shift) != shift) && continue        # a site and its own image: one of the two directions
            d = norm(A * (c.sites[j].position + shift - c.sites[i].position))
            0.1 < d <= tolerance * (r[i] + r[j]) && push!(out, Contact(i, j, shift, d))
        end
    end
    out
end

"The anions around a cation: the drawn atom at the middle, and the faces, each a list of corners (Å) in order around it."
struct Polyhedron
    atom::Int
    faces::Vector{Vector{SVector{3,Float64}}}
end

"""
    Drawing

What to draw of a crystal, in Cartesian coordinates (Å): the `positions` of the atoms and the site of each, the `bonds` as pairs of atoms, the `edges` of the cells and the `polyhedra`. See [`drawing`](@ref).
"""
struct Drawing
    positions::Vector{SVector{3,Float64}}
    sites::Vector{Int}
    bonds::Vector{Tuple{Int,Int}}
    edges::Vector{Tuple{SVector{3,Float64},SVector{3,Float64}}}
    polyhedra::Vector{Polyhedron}
end

"""
    drawing(crystal; cells = (1, 1, 1), tolerance = 1.15, complete = true, polyhedra = true) -> Drawing

The atoms in a block of `cells` along each axis, those on all its faces included, and what joins them. With `complete`, the anions around each cation of the block are drawn even if they lie outside. `polyhedra` are made for cations with at least four anions.
"""
function drawing(c::Crystal; cells::NTuple{3,Int}=(1, 1, 1), tolerance::Float64=1.15, complete::Bool=true, polyhedra::Bool=true)
    all(>(0), cells) || throw(ArgumentError("there has to be at least one cell along each axis"))
    A = c.lattice; near = neighbours(c, tolerance); anion = anions(c, near); joined = contacts(c; tolerance)
    partners = [Tuple{Int,SVector{3,Int}}[] for _ in c.sites]
    for p in joined; push!(partners[p.i], (p.j, p.shift)); push!(partners[p.j], (p.i, -p.shift)); end
    positions = SVector{3,Float64}[]; sites = Int[]; shifts = SVector{3,Int}[]; index = Dict{Tuple{Int,SVector{3,Int}},Int}()
    function add(i, shift)
        haskey(index, (i, shift)) && return
        push!(positions, A * (c.sites[i].position + shift)); push!(sites, i); push!(shifts, shift); index[(i, shift)] = length(sites)
        return
    end
    for i in eachindex(c.sites)
        x = c.sites[i].position; ε = 1e-3
        for w in -1:cells[3], v in -1:cells[2], u in -1:cells[1]
            y = x + SVector{3,Int}(u, v, w)
            all(k -> -ε <= y[k] <= cells[k] + ε, 1:3) && add(i, SVector{3,Int}(u, v, w))
        end
    end
    inside = length(sites); mixed = any(anion)
    if complete && mixed
        for k in 1:inside; anion[sites[k]] || for (j, s) in partners[sites[k]]; anion[j] && add(j, shifts[k] + s); end; end
    end
    bonds = Tuple{Int,Int}[]; shapes = Polyhedron[]
    for k in eachindex(sites)
        corners = SVector{3,Float64}[]; whole = true
        for (j, s) in partners[sites[k]]
            m = get(index, (j, shifts[k] + s), 0)
            m > k && push!(bonds, (k, m))
            anion[j] && (m == 0 ? (whole = false) : push!(corners, positions[m]))
        end
        polyhedra && whole && !anion[sites[k]] && length(corners) >= 4 && (faces = hull(corners); isempty(faces) || push!(shapes, Polyhedron(k, faces)))
    end
    Drawing(positions, sites, bonds, cell_edges(A, cells), shapes)
end

"The edges of a block of cells."
function cell_edges(A, cells)
    out = Tuple{SVector{3,Float64},SVector{3,Float64}}[]
    for k in 1:3
        step = SVector{3,Int}(k == 1, k == 2, k == 3)
        for w in 0:cells[3], v in 0:cells[2], u in 0:cells[1]
            x = SVector{3,Int}(u, v, w)
            x[k] < cells[k] && push!(out, (A * x, A * (x + step)))
        end
    end
    out
end

"The faces of the convex body with these corners, none if they lie in one plane. Every plane through three corners is tried: there are few."
function hull(p::Vector{SVector{3,Float64}})
    faces = Vector{SVector{3,Float64}}[]; seen = SVector{3,Float64}[]; n = length(p); size = 0.0
    for q in p; size = max(size, norm(q - p[1])); end
    flat = 1e-2 * size
    for i in 1:n-2, j in i+1:n-1, k in j+1:n
        across = cross(p[j] - p[i], p[k] - p[i]); norm(across) > flat * size || continue
        across = normalize(across); low = 0.0; high = 0.0
        for q in p; h = dot(across, q - p[i]); low = min(low, h); high = max(high, h); end
        high > flat && low < -flat && continue                          # corners on both sides: not a face
        high <= flat && low >= -flat && return empty!(faces)            # all in one plane
        m = high > flat ? -across : across                              # outwards
        known = false
        for s in seen; known |= dot(s, m) > 0.9999; end
        known && continue                                               # this face came up with three others of its corners
        push!(seen, m); push!(faces, around([q for q in p if abs(dot(m, q - p[i])) <= flat], m))
    end
    faces
end

"Points of a plane with the normal `m`, in order around their middle."
function around(q::Vector{SVector{3,Float64}}, m)
    middle = sum(q) / length(q); x = normalize(q[1] - middle); y = cross(m, x)
    q[sortperm([atan(dot(v - middle, y), dot(v - middle, x)) for v in q])]
end

"Colour (red, green, blue) to draw a site in: that of its element, or the mean of its elements weighted by their shares."
function site_color(s::Site)
    r = g = b = 0.0; total = 0.0
    for q in s.species
        c = COLORS[q.number]; r += q.occupancy * c[1]; g += q.occupancy * c[2]; b += q.occupancy * c[3]; total += q.occupancy
    end
    (r / total, g / total, b / total)
end

"""
    crystalplot(crystal; cells = (1, 1, 1), bonds = true, polyhedra = true, edges = true, complete = true, tolerance = 1.15, atomscale = 0.35)
    crystalplot!(axis, crystal; ...)

Draw a crystal with Makie, which has to be loaded (`using GLMakie` or `CairoMakie`). Atoms are spheres of `atomscale` times their covalent radius. A site shared by several elements has the mean of their colours. See [`drawing`](@ref) for the other options.

With Plots, use `plot(crystal)`.
"""
function crystalplot end

"See [`crystalplot`](@ref)."
function crystalplot! end
