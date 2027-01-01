# Slabs: crystals that repeat in two directions and end in the third

"""
    Slab(crystal, plane, thickness; offset = 0, whole = [])

A layer of a crystal between two planes `(h,k,l)`, from `offset` to `offset + thickness` (Å) along their normal, measured from the origin. It goes on for ever along the planes; what is kept is one cell of it, see below for its axes.

A slab as thick as a whole number of times `spacing(crystal, plane)` has just the composition and density of the crystal, wherever it starts; what differs with `offset` is which atoms are at its surfaces, see [`terminations`](@ref). With `whole = ["C"]` groups around these elements are not cut, see [`intersect`](@ref).

`slab * (m, n)` has more cells along its axes, `Crystal(slab; vacuum)` is a crystal of slabs with empty space between them, and `slab ∩ region` a finite [`Piece`](@ref). `F * slab` and `slab + v` move it. The symmetry of a slab is not worked out.

# Axes

The axes `u` and `v` of a slab, the columns of `lattice(slab)`, are the two shortest translations along the plane, the shorter first and right-handed with the normal `n`; where several are equally short, a pair at 90° or more is taken (120° in a hexagonal net). In other words, they are a Gauss-reduced basis of the lattice in the plane, with fixed rules for its orientation and for ties:

| Condition | Meaning |
|:----------|:--------|
| `norm(u) ≤ norm(v)` | The shorter axis comes first |
| `2abs(u ⋅ v) ≤ u ⋅ u` | Neither axis gets shorter by adding or subtracting the other, so the angle is between 60° and 120° |
| `cross(u, v) ⋅ n > 0` | Right-handed: the normal points out of the top of the slab |
| `u ⋅ v ≤ 0`, if equally short axes allow it | The angle is 90° or more, and so 120° in a hexagonal net |
| Simplest indices, then furthest along a, b and c | Settles any choice that is left |

They span the smallest cell that repeats, never a larger centred one.

# Examples

```jldoctest
julia> quartz = Crystal(:quartz);

julia> slab = Slab(quartz, Plane(0, 0, 1), 2spacing(quartz, Plane(0, 0, 1)));

julia> natoms(slab) == 2natoms(quartz)
true

julia> natoms(slab * (3, 2)) == 6natoms(slab)
true
```
"""
struct Slab <: AbstractStructure{2}
    crystal::Crystal
    layer::Convex                               # between the two planes
    axes::SMatrix{3, 2, Float64, 6}
    corner::SVector{3, Float64}                  # where the cell starts
    middle::Vector{SVector{3, Float64}}          # as in `Piece`
end
function Slab(c::Crystal, p::Plane, thickness::Real; offset::Real=0, whole=String[])
    thickness > 0 || throw(ArgumentError("a slab has to have a thickness"))
    u, v, _ = in_plane(c, p)
    n = normalize(c, p)
    Slab(c, Convex([n, -n], [offset + thickness, -offset]), hcat(u, v), zeros(SVector{3, Float64}), middles_or_none(c, whole))
end

# The axes of a `Slab` along a plane (Å), and the distance after which the crystal repeats across it.
function in_plane(c::AbstractCrystal, p::Plane)
    all(iszero, p.indices) && throw(ArgumentError("there is no plane (0 0 0)"))
    P = primitive_axes(c)
    A = lattice(c) * P
    n = round(1 / abs(det(P)))
    h = round.(Int, n * (P' * p.indices))
    h = div.(h, gcd(h[1], h[2], h[3]))
    u, v = usual_pair(A, P, h, shortened(A, along_plane(h)...)...)
    a, b = A * u, A * v
    a, b, abs(det(A)) / norm(cross(a, b))
end

# Two vectors of integers that make up all those at right angles to `h`, which has no common factor.
function along_plane(h)
    g, x, y = gcdx(h[1], h[2])
    g == 0 && return SVector(1, 0, 0), SVector(0, 1, 0)
    SVector(h[2] ÷ g, -h[1] ÷ g, 0), SVector(x * h[3], y * h[3], -g)
end

# Two vectors, counted along the axes `A`, made as short as they get by whole steps of each other
# (Gauss).
function shortened(A, u, v)
    while true
        a, b = A * u, A * v
        if a ⋅ a > b ⋅ b
            a, b = b, a
            u, v = v, u
        end
        k = round(Int, (a ⋅ b) / (a ⋅ a) * (1 - 1e-9))
        k == 0 && return u, v
        v -= k * u
    end
end

# Of all pairs as short as `u` and `v` that make up the same lattice, right-handed with the plane `h`,
# the one described at `Slab`; `P` leads to the axes that the indices refer to.
function usual_pair(A, P, h, u, v)
    near = SVector{3, Int}[]
    for j in -1:1, i in -1:1
        push!(near, i * u + j * v)
    end
    as_short(w, x) = norm(A * w) < norm(A * x) + 1e-6
    simplest(w) = (sum(abs, P * w), -(P * w)...)
    rank(a, b) = ((A * a) ⋅ (A * b) > 1e-6, simplest(a), simplest(b))
    best = dot(cross(u, v), h) > 0 ? (u, v) : (u, -v)
    for a in near, b in near
        cross(a, b) == h && as_short(a, u) && as_short(b, v) || continue
        rank(a, b) < rank(best...) && (best = (a, b))
    end
    best
end

normal(s::Slab) = normalize(cross(s.axes[:, 1], s.axes[:, 2]))

"""
    area(slab) -> Float64

Return the area of the cell of a [`Slab`](@ref) (Å²).
"""
area(s::Slab) = norm(cross(s.axes[:, 1], s.axes[:, 2]))
thickness(s::Slab) = s.layer.distances[1] + s.layer.distances[2]
lattice(s::Slab) = s.axes
sites(s::Slab) = s.crystal.sites
reference(s::Slab) = s.crystal.reference
doi(s::Slab) = s.crystal.doi
temperature(s::Slab) = s.crystal.temperature
pressure(s::Slab) = s.crystal.pressure
volume(s::Slab) = area(s) * thickness(s)

"""
    Piece(slab)

Take one cell of a [`Slab`](@ref) as a finite piece.
"""
function Piece(s::Slab)
    B = inv(hcat(s.axes[:, 1], s.axes[:, 2], normal(s)))
    x = B * s.corner
    Piece(s.crystal, s.layer ∩ Convex([B[1, :], -B[1, :], B[2, :], -B[2, :]], [x[1] + 1, -x[1], x[2] + 1, -x[2]]), s.middle)
end

"""
    atoms(slab)

Return the atoms of one cell of a slab.
"""
atoms(s::Slab) = atoms(Piece(s))
Base.intersect(s::Slab, r::Region) = Piece(s.crystal, s.layer ∩ r, s.middle)
Base.show(io::IO, s::Slab) = print(io, "Slab of ", s.crystal.name, ", ", round(thickness(s); digits=2), " Å thick, with ", natoms(s), " atoms in ", round(area(s); digits=2), " Å²")

Base.:*(s::Slab, n::NTuple{2, Integer}) = all(>(0), n) ? Slab(s.crystal, s.layer, hcat(s.axes[:, 1] * n[1], s.axes[:, 2] * n[2]), s.corner, s.middle) : throw(ArgumentError("there has to be at least one cell along each axis"))
Base.:+(s::Slab, v::AbstractVector{<:Real}) = Slab(s.crystal + v, s.layer + v, s.axes, s.corner + SVector{3, Float64}(v), s.middle)
Base.:*(F::Map, s::Slab) = Slab(F * s.crystal, F * s.layer, F * s.axes, F * s.corner, [F * m for m in s.middle])

"""
    Crystal(slab; vacuum = 15)

Make a crystal of parallel slabs with `vacuum` (Å) between them, which programs that need a cell can work with. The third axis is along the normal. Only the identity is listed as symmetry.
"""
function Crystal(s::Slab; vacuum::Real=15.0)
    n = normal(s)
    A = hcat(s.axes[:, 1], s.axes[:, 2], n * (thickness(s) + vacuum))
    B = inv(A)
    S = Site[]
    for a in atoms(s)
        q = s.crystal.sites[a.site]
        W = B * s.crystal.lattice
        push!(S, Site(inside.(B * a.position), copy(q.species), W * q.displacement * W'))
    end
    Crystal(s.crystal; lattice=A, sites=S, symmetry=[SymOp()])
end

"""
    terminations(crystal, plane; whole = [])

Find where a crystal can be cut along a plane: values of `offset` for a [`Slab`](@ref) (Å), one between any two neighbouring layers of atoms within the distance after which the crystal repeats, and the distance between these layers, widest first. With `whole` the layers are those of the groups that stay together.
"""
function terminations(c::Crystal, p::Plane; whole=String[])
    n = normalize(c, p)
    _, _, d = in_plane(c, p)
    z = Float64[]
    for (s, m) in zip(c.sites, middles_or_none(c, whole))
        push!(z, mod(n ⋅ (c.lattice * s.position + m), d))
    end
    sort!(z)
    out = Tuple{Float64, Float64}[]
    isempty(z) && return out
    for i in eachindex(z)
        gap = (i == length(z) ? z[1] + d : z[i + 1]) - z[i]
        gap > 1e-2 && push!(out, (mod(z[i] + gap / 2, d), gap))
    end
    sort!(out; by=x -> (-round(x[2]; digits=6), x[1]))
end
