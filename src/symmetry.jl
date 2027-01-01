# Finding the symmetry of a crystal from its atoms

"""
    find_symmetry(crystal; tolerance = 0.01) -> Vector{SymOp}

Find all symmetry operations of a crystal from its cell and its atoms, whatever [`symmetry`](@ref) lists. An operation counts if it brings no corner of the primitive cell and no atom further than `tolerance` (Å) from an equal one. Elements and their shares of a site have to agree.

`Crystal(crystal; symmetry=find_symmetry(crystal))` is the same crystal with these operations listed. The atoms are not moved to fit them exactly; [`symmetrize`](@ref) does that.

Only operations that fit the axes of the cell can be listed: a cube of 2 × 1 × 1 cells has fewer than [`primitive`](@ref) or [`conventional`](@ref) ones. If the operations found within the tolerance do not make a group, as can happen to a crystal that is almost symmetric, a smaller tolerance is used until they do.
"""
function find_symmetry(c::Crystal; tolerance::Real=0.01)
    tolerance > 0 || throw(ArgumentError("the tolerance has to be more than nothing"))
    t = Float64(tolerance)
    while true
        ops = operations(c, t)
        isgroup(c, ops, t) && return tidied(c, agreed(ops), t)
        t *= 0.7
    end
end

# The operations within a tolerance, which may not make a group.
function operations(c::Crystal, tolerance::Float64)
    out = SymOp[]
    P, m = reduced_axes(c; tolerance)
    F = SMatrix{3, 3, Float64, 9}(P)
    B = inv(F)
    centring = translations(c; tolerance)
    p = Crystal(c; lattice=c.lattice * F, sites=one_cell(c, B, m, tolerance), symmetry=[SymOp()])
    for W in lattice_rotations(p.lattice, tolerance)
        R = F * W * B
        whole = round.(Int, R)
        norm(R - whole) < 1e-6 || continue          # does not fit the given axes
        for t in shifts(p, W, tolerance), v in centring
            push!(out, SymOp(whole, inside.(F * t + v)))
        end
    end
    out
end

# The sites of a primitive cell with the inverse axes `B`, one from each `m` that translations make
# equal.
function one_cell(c::Crystal, B, m, tolerance)
    m == 1 && return [Site(B * s.position, s.species) for s in c.sites]          # (how far atoms stray does not matter here)
    A = c.lattice * inv(B)
    out = Site[]
    for s in c.sites
        x = B * s.position
        known = false
        for q in out
            known |= periodic_distance(A, x, q.position) < tolerance && unlike(s, q) < 1e-3
        end
        known || push!(out, Site(inside.(x), s.species))
    end
    out
end

# All matrices of integers that turn or mirror a lattice onto itself. The axes have to be the shortest
# there are, so that their images are among the nearest points.
function lattice_rotations(A::SMatrix{3, 3, Float64, 9}, tolerance)
    G = A' * A
    size = (norm(A[:, 1]), norm(A[:, 2]), norm(A[:, 3]))
    images = ntuple(_ -> SVector{3, Int}[], Val(3))
    for k in -2:2, j in -2:2, i in -2:2
        v = SVector(i, j, k)
        len = norm(A * v)
        for a in 1:3
            abs(len - size[a]) < tolerance && push!(images[a], v)
        end
    end
    fits(v, w, i, j) = abs(dot(v, G * w) - G[i, j]) < tolerance * min(size[i], size[j])
    out = SMatrix{3, 3, Int, 9}[]
    for u in images[1], v in images[2]
        fits(u, v, 1, 2) || continue
        for w in images[3]
            fits(u, w, 1, 3) && fits(v, w, 2, 3) || continue
            W = hcat(u, v, w)
            abs(det3(W)) == 1 && push!(out, W)
        end
    end
    out
end

# The translations that make a symmetry operation of `W`, in a primitive cell at most one for each
# pair of like sites.
function shifts(p::Crystal, W, tolerance)
    out = SVector{3, Float64}[]
    if isempty(p.sites)
        push!(out, zeros(SVector{3, Float64}))
        return out
    end
    alike = [count(q -> unlike(s, q) < 1e-3, p.sites) for s in p.sites]
    first = p.sites[argmin(alike)]          # the rarest kind of site leaves the least to try
    for s in p.sites
        unlike(first, s) < 1e-3 || continue
        t, found = fitted(p, W, s.position - W * first.position, tolerance)
        found || continue
        any(q -> periodic_distance(p.lattice, q, t) < 2tolerance, out) || push!(out, t)
    end
    out
end

# A translation moved so that the atoms fit as well as they can, and whether they do within the
# tolerance.
function fitted(p::Crystal, W, t, tolerance)
    mean = zeros(SVector{3, Float64})
    for s in p.sites
        x = W * s.position + t
        near = (Inf, mean)
        for q in p.sites
            unlike(s, q) < 1e-3 || continue
            δ = q.position - x
            δ -= round.(δ)
            d = norm(p.lattice * δ)
            d < near[1] && (near = (d, δ))
        end
        near[1] < 2tolerance || return t, false          # the first site may itself be off by the tolerance
        mean += near[2] / length(p.sites)
    end
    t += mean
    t, keeps_atoms(p, SymOp(W, t), tolerance)
end

"""
    symmetrize(crystal; tolerance = 0.01)

Move the cell and the atoms of a crystal onto the symmetry that [`find_symmetry`](@ref) finds within the tolerance (Å), so that it is exact, and list those operations. Every atom goes to the average of the places where the operations put its equals, its displacements likewise (of those that are known), and the cell gets the average of its turned metric tensors, without turning. This is for crystals that are only nearly symmetric, as after relaxing them or reading rounded coordinates.
"""
function symmetrize(c::Crystal; tolerance::Real=0.01)
    ops = find_symmetry(c; tolerance)
    n = length(ops)
    moved = [zeros(SVector{3, Float64}) for _ in c.sites]
    strays = [zeros(SMatrix{3, 3, Float64, 9}) for _ in c.sites]
    known = zeros(Int, length(c.sites))          # how many of the displacements added up are known
    for op in ops, s in c.sites
        x = op(s.position)
        i = nearest(c, x, s)
        δ = x - c.sites[i].position
        moved[i] += (δ - round.(δ)) / n
        strays[i] += op.rotation * s.displacement * op.rotation'
        known[i] += !iszero(s.displacement)
    end
    placed = [Site(s.position + δ, copy(s.species), X / max(m, 1)) for (s, δ, X, m) in zip(c.sites, moved, strays, known)]
    Crystal(c; lattice=symmetric_lattice(c.lattice, ops), sites=placed, symmetry=ops)
end

# The site like `s` that is nearest to a place.
function nearest(c::Crystal, x, s::Site)
    best = 0
    least = Inf
    for (i, q) in enumerate(c.sites)
        d = periodic_distance(c.lattice, x, q.position)
        d < least && unlike(s, q) < 1e-3 || continue
        best = i
        least = d
    end
    best
end

# The lattice stretched, without turning it, so that the operations keep its lengths and angles.
function symmetric_lattice(A::SMatrix{3, 3, Float64, 9}, ops)
    G = sum(op.rotation' * (A' * A) * op.rotation for op in ops) / length(ops)
    square = inv(A)' * G * inv(A)          # of the stretch, which is close to 1
    stretch = SMatrix{3, 3, Float64, 9}(I)
    for _ in 1:6          # Newton's steps to the square root double the digits each time
        stretch = (stretch + inv(stretch) * square) / 2
    end
    stretch * A
end

# Operations whose products are each other exactly, not just within a tolerance.
#
# Each translation was fitted to the atoms by itself. If `e(a, b)` is by how much that of `a * b`
# differs from the one listed, then adding the average of `e(a, b)` over all `b` to the translation of
# each `a` makes all these differences zero.
function agreed(ops::Vector{SymOp})
    alike = Dict{SMatrix{3, 3, Int, 9}, Vector{SVector{3, Float64}}}()
    for op in ops
        push!(get!(() -> SVector{3, Float64}[], alike, op.rotation), op.translation)
    end
    [SymOp(a.rotation, inside.(a.translation + mean_difference(a, ops, alike))) for a in ops]
end

function mean_difference(a::SymOp, ops, alike)
    mean = zeros(SVector{3, Float64})
    for b in ops
        ab = a * b
        least = SVector(Inf, Inf, Inf)
        for t in alike[ab.rotation]
            δ = t - ab.translation
            δ -= round.(δ)
            norm(δ) < norm(least) && (least = δ)
        end
        mean += least / length(ops)
    end
    mean
end

# The operations with the noise of rounded coordinates taken out of their translations. This is for a
# crystal with a usual origin, where all of them are multiples of 1/24; with another some may be near
# one by chance, so then all stay as they are.
function tidied(c::Crystal, ops, tolerance)
    neat = [SymOp(op.rotation, inside.(tidy.(op.translation))) for op in ops]
    near = all(k -> all(x -> abs(24x - round(24x)) < 1e-9, neat[k].translation) && periodic_distance(c.lattice, neat[k].translation, ops[k].translation) < tolerance, eachindex(ops))
    near ? neat : ops
end

# Whether the product of any two operations is one of them.
function isgroup(c::Crystal, ops, tolerance)
    turns = unique([op.rotation for op in ops])
    n = length(ops) ÷ length(turns)
    n * length(turns) == length(ops) || return false          # as many translations with each turn
    known = Set(turns)
    all(a * b in known for a in turns, b in turns) || return false
    one = [ops[findfirst(op -> op.rotation == W, ops)] for W in turns]
    for a in one, b in one
        ab = a * b
        any(op -> op.rotation == ab.rotation && periodic_distance(c.lattice, op.translation, ab.translation) < 4tolerance, ops) || return false
    end
    true
end
