# Slabs: crystals that repeat in two directions and end in the third

"""
    Slab(crystal, plane, thickness; offset = 0, whole = [])

A layer of a crystal between two planes `(h,k,l)`, from `offset` to `offset + thickness` (Å) along their normal, measured from the origin. It goes on for ever along the planes; what is kept is one cell of it, whose two axes are `lattice(slab)`, as short as they can be.

A slab as thick as a whole number of times `spacing(crystal, plane)` has just the composition and density of the crystal, wherever it starts; what differs with `offset` is which atoms are at its surfaces, see [`terminations`](@ref). With `whole = ["C"]` groups around these elements are not cut, see [`intersect`](@ref).

`slab * (m, n)` has more cells along its axes, `Crystal(slab; vacuum)` is a crystal of slabs with empty space between them, and `slab ∩ region` a finite [`Piece`](@ref). `F * slab` and `slab + v` move it. The symmetry of a slab is not worked out.
"""
struct Slab <: AbstractStructure{2}
    crystal::Crystal
    layer::Convex                               # between the two planes
    axes::SMatrix{3,2,Float64,6}
    corner::SVector{3,Float64}                  # where the cell starts
    middle::Vector{SVector{3,Float64}}          # as in `Piece`
end
function Slab(c::Crystal, p::Plane, thickness::Real; offset::Real=0, whole=String[])
    thickness > 0 || throw(ArgumentError("a slab has to have a thickness"))
    u, v, _ = in_plane(c, p); n = normalize(c, p)
    Slab(c, Convex([n, -n], [offset + thickness, -offset]), hcat(u, v), zeros(SVector{3,Float64}), middles_or_none(c, whole))
end

"Fractional coordinates, as columns, of three translations that make up all those of the crystal, the ones that centre its cell too."
function primitive_axes(c::AbstractCrystal)
    A = lattice(c); T = [op.translation for op in symmetry(c) if op.rotation == I]; n = length(T); near = SVector{3,Float64}[]
    for t in T, w in -1:1, v in -1:1, u in -1:1; x = t + SVector(u, v, w); norm(x) > 1e-6 && push!(near, x); end
    sort!(near; by=x -> round(norm(A * x); digits=6)); a = near[1]
    for b in near
        norm(cross(a, b)) > 1e-9 || continue
        for x in near; abs(abs(det(hcat(a, b, x))) * n - 1) < 1e-3 && return hcat(a, b, x); end          # a cell with one n-th of the volume has all
    end
    SMatrix{3,3,Float64,9}(I)
end

"The two shortest translations along a plane (Å) that make up all others along it, right-handed with its normal, and the distance after which the crystal repeats across it."
function in_plane(c::AbstractCrystal, p::Plane)
    all(iszero, p.indices) && throw(ArgumentError("there is no plane (0 0 0)"))
    P = primitive_axes(c); A = lattice(c) * P; n = round(1 / abs(det(P)))
    h = round.(Int, n * (P' * p.indices)); h = div.(h, gcd(h[1], h[2], h[3])); g, x, y = gcdx(h[1], h[2])
    a, b = g == 0 ? (A[:, 1], A[:, 2]) : (A * SVector(h[2] ÷ g, -h[1] ÷ g, 0), A * SVector(x * h[3], y * h[3], -g))
    while true
        a ⋅ a > b ⋅ b && ((a, b) = (b, a))
        k = round((a ⋅ b) / (a ⋅ a) * (1 - 1e-9)); k == 0 && break
        b -= k * a
    end
    dot(cross(a, b), cartesian(c, p)) > 0 || ((a, b) = (b, a))
    a, b, abs(det(A)) / norm(cross(a, b))
end

normal(s::Slab) = normalize(cross(s.axes[:, 1], s.axes[:, 2]))
"Area of the cell of a slab (Å²)."
area(s::Slab) = norm(cross(s.axes[:, 1], s.axes[:, 2]))
thickness(s::Slab) = s.layer.distances[1] + s.layer.distances[2]
lattice(s::Slab) = s.axes
sites(s::Slab) = s.crystal.sites
reference(s::Slab) = s.crystal.reference
doi(s::Slab) = s.crystal.doi
volume(s::Slab) = area(s) * thickness(s)

"One cell of a slab, as a finite piece."
function Piece(s::Slab)
    B = inv(hcat(s.axes[:, 1], s.axes[:, 2], normal(s))); x = B * s.corner
    Piece(s.crystal, s.layer ∩ Convex([B[1, :], -B[1, :], B[2, :], -B[2, :]], [x[1] + 1, -x[1], x[2] + 1, -x[2]]), s.middle)
end
"""
    atoms(slab)

The atoms of one cell of a slab.
"""
atoms(s::Slab) = atoms(Piece(s))
Base.intersect(s::Slab, r::Region) = Piece(s.crystal, s.layer ∩ r, s.middle)
Base.show(io::IO, s::Slab) = print(io, "Slab of ", s.crystal.name, ", ", round(thickness(s); digits=2), " Å thick, with ", natoms(s), " atoms in ", round(area(s); digits=2), " Å²")

Base.:*(s::Slab, n::NTuple{2,Integer}) = all(>(0), n) ? Slab(s.crystal, s.layer, hcat(s.axes[:, 1] * n[1], s.axes[:, 2] * n[2]), s.corner, s.middle) : throw(ArgumentError("there has to be at least one cell along each axis"))
Base.:+(s::Slab, v::AbstractVector{<:Real}) = Slab(s.crystal + v, s.layer + v, s.axes, s.corner + SVector{3,Float64}(v), s.middle)
Base.:-(s::Slab, v::AbstractVector{<:Real}) = s + (-v)
function Base.:*(F::Map, s::Slab)
    Slab(F * s.crystal, F * s.layer, F * s.axes, F * s.corner, [F * m for m in s.middle])
end
Base.:*(F::AbstractMatrix{<:Real}, s::Slab) = Map(F) * s

"""
    Crystal(slab; vacuum = 15)

A crystal of parallel slabs with `vacuum` (Å) between them, which programs that need a cell can work with. The third axis is along the normal. Only the identity is listed as symmetry.
"""
function Crystal(s::Slab; vacuum::Real=15.0)
    n = normal(s); A = hcat(s.axes[:, 1], s.axes[:, 2], n * (thickness(s) + vacuum)); B = inv(A); S = Site[]
    for a in atoms(s); push!(S, Site(inside.(B * a.position), copy(s.crystal.sites[a.site].species))); end
    Crystal(s.crystal.name, A, S; reference=s.crystal.reference, doi=s.crystal.doi)
end

"""
    terminations(crystal, plane; whole = [])

Where a crystal can be cut along a plane: values of `offset` for a [`Slab`](@ref) (Å), one between any two neighbouring layers of atoms within the distance after which the crystal repeats, and the distance between these layers, widest first. With `whole` the layers are those of the groups that stay together.
"""
function terminations(c::Crystal, p::Plane; whole=String[])
    n = normalize(c, p); _, _, d = in_plane(c, p); z = Float64[]
    for (s, m) in zip(c.sites, middles_or_none(c, whole)); push!(z, mod(n ⋅ (c.lattice * s.position + m), d)); end
    sort!(z); out = Tuple{Float64,Float64}[]; isempty(z) && return out
    for i in eachindex(z)
        gap = (i == length(z) ? z[1] + d : z[i+1]) - z[i]
        gap > 1e-2 && push!(out, (mod(z[i] + gap / 2, d), gap))
    end
    sort!(out; by=x -> (-round(x[2]; digits=6), x[1]))
end
