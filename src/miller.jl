"""
    Miller

Indices of something in a crystal: a [`Plane`](@ref) or a [`Direction`](@ref). The functions [`cartesian`](@ref), [`equivalents`](@ref), [`angle`](@ref) and `normalize` take either.
"""
abstract type Miller end
Base.broadcastable(m::Miller) = Ref(m)

"""
    Plane(h, k, l)

The lattice planes `(h,k,l)`, by their indices in the cell of the crystal. The four indices of hexagonal crystals are taken too: `Plane(h, k, i, l)`.
"""
struct Plane <: Miller
    indices::SVector{3, Int}
end

"""
    Direction(u, v, w)

The direction `[u,v,w]`: `u` times the axis a and so on.
"""
struct Direction <: Miller
    indices::SVector{3, Int}
end
Plane(h::Integer, k::Integer, l::Integer) = Plane(SVector{3, Int}(h, k, l))
Direction(u::Integer, v::Integer, w::Integer) = Direction(SVector{3, Int}(u, v, w))
function Plane(h::Integer, k::Integer, i::Integer, l::Integer)
    h + k + i == 0 || throw(ArgumentError("the first three of four indices add up to zero"))
    Plane(h, k, l)
end

brackets(::Plane) = ('(', ')')
brackets(::Direction) = ('[', ']')
function Base.show(io::IO, m::Miller)
    a, b = brackets(m)
    print(io, a, m.indices[1], ' ', m.indices[2], ' ', m.indices[3], b)
end

"""
    cartesian(crystal, plane)
    cartesian(crystal, direction)

Return the Cartesian vector of a direction (Å), or of a plane its reciprocal vector (1/Å), which is along the normal and has the length of one over the spacing.
"""
cartesian(c::AbstractCrystal, p::Plane) = inv(lattice(c))' * p.indices
cartesian(c::AbstractCrystal, d::Direction) = lattice(c) * d.indices

"""
    normalize(crystal, plane)
    normalize(crystal, direction)

Return the Cartesian unit vector normal to a [`Plane`](@ref) or along a [`Direction`](@ref).
"""
LinearAlgebra.normalize(c::AbstractCrystal, m::Miller) = normalize(cartesian(c, m))

"""
    spacing(crystal, plane) -> Float64

Return the distance between neighbouring lattice planes `(h,k,l)` (Å).

# Examples

```jldoctest
julia> round(spacing(Crystal(:halite), Plane(2, 0, 0)); digits=2)
2.82

```
"""
spacing(c::AbstractCrystal, p::Plane) = 1 / norm(cartesian(c, p))

"""
    angle(crystal, a, b)

Return the angle in degrees between two directions, two planes (their normals), or a direction and a plane (0 if the direction lies in it).
"""
Base.angle(c::AbstractCrystal, a::T, b::T) where {T<:Miller} = angle_between(cartesian(c, a), cartesian(c, b))
Base.angle(c::AbstractCrystal, d::Direction, p::Plane) = abs(90 - angle_between(cartesian(c, d), cartesian(c, p)))
Base.angle(c::AbstractCrystal, p::Plane, d::Direction) = angle(c, d, p)
angle_between(u, v) = atand(norm(cross(u, v)), dot(u, v))

"""
    op(plane) -> Plane
    op(direction) -> Direction

Apply a symmetry operation to a plane or a direction. The indices of a plane change by the inverse from the right, so that a direction in it stays in it.
"""
(op::SymOp)(p::Plane) = Plane(inv(op).rotation' * p.indices)
(op::SymOp)(d::Direction) = Direction(op.rotation * d.indices)

"""
    equivalents(crystal, plane)
    equivalents(crystal, direction)
    equivalents(crystal, plane; opposites = true)

Return all planes or directions that symmetry makes equal to the given one, it and its opposite counted as one. With `opposites` they are two, as the faces of a crystal are, and the opposite is there only if symmetry has it.
"""
equivalents(c::AbstractCrystal, m::Miller; opposites::Bool=false) = opposites ? unique!([op(m) for op in symmetry(c)]) : unique!([upright(op(m)) for op in symmetry(c)])

# The one of `m` and its opposite whose last index that is not zero is positive.
upright(m::T) where {T<:Miller} = T(upright(m.indices))
function upright(h::SVector{3, Int})
    for i in 3:-1:1
        h[i] == 0 || return h[i] > 0 ? h : -h
    end
    h
end

"""
    planes(crystal, nearest) -> Vector{Plane}

Find all lattice planes whose spacing is at least `nearest` (Å), one of each kind that symmetry makes equal: that with the fewest negative indices. Multiples are there too, as (2 0 0) with half the spacing of (1 0 0).
"""
function planes(c::AbstractCrystal, nearest::Real)
    nearest > 0 || throw(ArgumentError("the least spacing has to be more than nothing: there is no end of planes"))
    A = lattice(c)
    # an index is at most the length of its axis over the spacing
    H = ntuple(k -> floor(Int, norm(A[:, k]) / nearest), Val(3))
    out = Plane[]
    for l in 0:H[3], k in -H[2]:H[2], h in -H[1]:H[1]
        p = Plane(h, k, l)
        (iszero(p.indices) || p != upright(p) || spacing(c, p) < nearest) && continue
        p == argmax(q -> (count(>=(0), q.indices), Tuple(q.indices)), equivalents(c, p)) && push!(out, p)
    end
    out
end

"""
    point_group(crystal) -> Vector{SMatrix{3, 3}}

Return the point group of a crystal: the rotations and reflections of its symmetry operations as matrices in Cartesian coordinates, each once.
"""
function point_group(c::AbstractCrystal)
    A = lattice(c)
    B = inv(A)
    [A * W * B for W in unique!([op.rotation for op in symmetry(c)])]
end
