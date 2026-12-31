# Arithmetic of crystals. With the axes as the columns of A, a new choice of cell is A*M (integers, from the right) and anything done in space is F*A (from the left).

"The adjugate of a matrix of integers: `adjugate(M) * M == det(M) * I`, exactly."
function adjugate(M::SMatrix{3, 3, Int, 9})
    a, b, c = M[:, 1], M[:, 2], M[:, 3]
    hcat(cross(b, c), cross(c, a), cross(a, b))'
end

"The translations of the old lattice that lie in the new cell with the axes `M`: as many as its determinant says."
function cells_within(M::SMatrix{3, 3, Int, 9})
    N = adjugate(M)
    d = dot(M[:, 1], cross(M[:, 2], M[:, 3]))
    out = SVector{3, Int}[]
    d == 0 && throw(ArgumentError("these axes make no cell"))
    low = sum(min.(M, 0); dims=2)
    high = sum(max.(M, 0); dims=2)
    for k in low[3]:high[3], j in low[2]:high[2], i in low[1]:high[1]
        x = SVector(i, j, k)
        all(y -> 0 <= y < abs(d), sign(d) * (N * x)) && push!(out, x)
    end
    out
end

"A fractional coordinate brought into the cell; one is zero, even where rounding hides it."
function inside(x)
    y = x - floor(x)
    y > 1 - 1e-12 ? 0.0 : y
end

"""
    crystal * (na, nb, nc)
    crystal * M

A supercell of `na`, `nb` and `nc` cells along the axes, or a change of basis: the columns of the matrix of integers `M` are the new axes in terms of the old ones (the *P* of the International Tables for Crystallography). The new cell has `abs(det(M))` times the atoms.

The crystal does not change, but only the symmetry operations that fit the new axes can be listed, those that move atoms by an old cell among them: a cube of 2 × 1 × 1 cells is not listed as cubic, though the atoms are where they were.
"""
function Base.:*(c::Crystal, M::SMatrix{3, 3, Int, 9})
    n = cells_within(M)
    d = length(n)
    N = adjugate(M)
    handed = det(M) > 0 ? 1 : -1
    B = N * handed / d
    S = [Site(inside.(B * (s.position + x)), copy(s.species)) for s in c.sites for x in n]
    ops = SymOp[]
    for op in c.symmetry
        W = N * op.rotation * M * handed
        all(x -> mod(x, d) == 0, W) || continue
        for x in n
            push!(ops, SymOp(div.(W, d), inside.(B * (op.translation + x))))
        end
    end
    Crystal(c; lattice=c.lattice * M, sites=S, symmetry=ops)
end
Base.:*(c::Crystal, M::AbstractMatrix{<:Integer}) = c * SMatrix{3, 3, Int, 9}(M)
Base.:*(c::Crystal, n::NTuple{3, Integer}) = c * SMatrix{3, 3, Int, 9}(n[1], 0, 0, 0, n[2], 0, 0, 0, n[3])

"""
    F * crystal

The crystal after the linear map `F` of space: `rotation(axis, angle) * crystal` turns it, `(I + ε) * crystal` strains it by the tensor `ε`, and a reflection makes the other hand of it. The atoms move with the cell: how they would settle inside a strained one is not worked out.

A symmetry operation stays where it still moves the crystal without stretching it, so turning keeps all, and a stretch along one axis of a cube those of a square prism.
"""
function Base.:*(F::SMatrix{3, 3, Float64, 9}, c::Crystal)
    A = F * c.lattice
    G = A' * A
    abs(det(F)) > 1e-9 || throw(ArgumentError("this map makes the crystal flat"))
    Crystal(c; lattice=A, symmetry=filter(op -> norm(op.rotation' * G * op.rotation - G) < 1e-6 * norm(G), c.symmetry))
end
Base.:*(F::AbstractMatrix{<:Real}, c::Crystal) = SMatrix{3, 3, Float64, 9}(F) * c
Base.:*(F::UniformScaling, c::Crystal) = SMatrix{3, 3, Float64, 9}(F.λ, 0, 0, 0, F.λ, 0, 0, 0, F.λ) * c

"""
    crystal + v

The crystal moved by the Cartesian vector `v` (Å), such as `cartesian(crystal, Direction(1, 1, 0)) / 2`. The axes stay, so for an endless crystal this is another choice of origin.
"""
Base.:+(c::Crystal, v::AbstractVector{<:Real}) = shifted(c, inv(c.lattice) * SVector{3, Float64}(v))
Base.:-(c::Crystal, v::AbstractVector{<:Real}) = c + (-v)

"A crystal moved by a vector in fractional coordinates."
shifted(c::Crystal, v::SVector{3, Float64}) =
    Crystal(c; sites=[Site(inside.(s.position + v), s.species) for s in c.sites], symmetry=[SymOp(op.rotation, inside.(op.translation + v - op.rotation * v)) for op in c.symmetry])

"""
    rotation(axis, angle)
    rotation(crystal, direction or plane, angle)

The matrix that turns space by `angle` degrees about a Cartesian axis, or about a direction or the normal of a plane of a crystal, counterclockwise as seen with the axis pointing at you.
"""
function rotation(axis::AbstractVector{<:Real}, angle::Real)
    x, y, z = normalize(SVector{3, Float64}(axis))
    s, c = sind(Float64(angle)), cosd(Float64(angle))
    K = SMatrix{3, 3, Float64, 9}(0, z, -y, -z, 0, x, y, -x, 0)
    SMatrix{3, 3, Float64, 9}(1, 0, 0, 0, 1, 0, 0, 0, 1) + s * K + (1 - c) * K * K
end
rotation(c::AbstractCrystal, m::Miller, angle::Real) = rotation(cartesian(c, m), angle)

"""
    a * b
    inv(a)
    a^n

Symmetry operations one after the other, undone, and repeated: `(a * b)(x)` is `a(b(x))`, and `one(SymOp)` changes nothing. Whole cells in the translation are kept, so the square of a twofold screw is a move by one cell: `SymOp("-x,-y,z+1/2")^2 == SymOp("x,y,z+1")`.
"""
Base.:*(a::SymOp, b::SymOp) = SymOp(a.rotation * b.rotation, a.rotation * b.translation + a.translation)

function Base.inv(a::SymOp)
    N = adjugate(a.rotation)
    d = det3(a.rotation)
    abs(d) == 1 || throw(ArgumentError("this operation does not keep the lattice"))
    W = d * N
    SymOp(W, 0.0 .- W * a.translation)          # not -(W * t), which would make zeros negative
end

"Whether two operations have the same turn, and nearly the same translation."
Base.isapprox(a::SymOp, b::SymOp; kw...) = a.rotation == b.rotation && isapprox(a.translation, b.translation; kw...)

Base.one(::Type{SymOp}) = SymOp()
Base.one(::SymOp) = SymOp()

function Base.:^(a::SymOp, n::Integer)
    step = n < 0 ? inv(a) : a
    out = SymOp()
    for _ in 1:abs(n)
        out = out * step
    end
    out
end
