# Finding the symmetry of a crystal from its atoms

"""
    find_symmetry(crystal; tolerance = 0.01) -> Vector{SymOp}

All symmetry operations of a crystal, found from its cell and its atoms, whatever [`symmetry`](@ref) lists. An operation counts if it brings no corner of the primitive cell and no atom further than `tolerance` (Å) from an equal one. Elements and their shares of a site have to agree.

`Crystal(crystal; symmetry=find_symmetry(crystal))` is the same crystal with these operations listed. The atoms are not moved to fit them exactly.

Only operations that fit the axes of the cell can be listed: a cube of 2 × 1 × 1 cells has fewer than [`primitive`](@ref) or [`conventional`](@ref) ones. If the operations found within the tolerance do not make a group, as can happen to a crystal that is almost symmetric, a smaller tolerance is used until they do.
"""
function find_symmetry(c::Crystal; tolerance::Real=0.01)
    tolerance > 0 || throw(ArgumentError("the tolerance has to be more than nothing"))
    t = Float64(tolerance)
    while true
        ops = operations(c, t)
        isgroup(c, ops, t) && return tidied(c, ops, t)
        t *= 0.7
    end
end

"The operations within a tolerance, which may not make a group."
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

"The sites of a primitive cell with the inverse axes `B`, one from each `m` that translations make equal."
function one_cell(c::Crystal, B, m, tolerance)
    m == 1 && return [Site(B * s.position, s.species) for s in c.sites]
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

"All matrices of integers that turn or mirror a lattice onto itself. The axes have to be the shortest there are, so that their images are among the nearest points."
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

"The translations that make a symmetry operation of `W`, in a primitive cell at most one for each pair of like sites."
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

"A translation moved so that the atoms fit as well as they can, and whether they do within the tolerance."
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

"The operations with the noise of rounded coordinates taken out of their translations. This is for a crystal with a usual origin, where all of them are multiples of 1/24; with another some may be near one by chance, so then all stay as they are."
function tidied(c::Crystal, ops, tolerance)
    neat = [SymOp(op.rotation, inside.(tidy.(op.translation))) for op in ops]
    near = all(k -> all(x -> abs(24x - round(24x)) < 1e-9, neat[k].translation) && periodic_distance(c.lattice, neat[k].translation, ops[k].translation) < tolerance, eachindex(ops))
    near ? neat : ops
end

"Whether the product of any two operations is one of them."
function isgroup(c::Crystal, ops, tolerance)
    turns = unique([op.rotation for op in ops])
    n = length(ops) ÷ length(turns)
    n * length(turns) == length(ops) || return false          # as many translations with each turn
    known = Set(turns)
    all(a * b in known for a in turns, b in turns) || return false
    one = [ops[findfirst(op -> op.rotation == W, ops)] for W in turns]
    for a in one, b in one
        W = a.rotation * b.rotation
        t = a.rotation * b.translation + a.translation
        any(op -> op.rotation == W && periodic_distance(c.lattice, op.translation, t) < 4tolerance, ops) || return false
    end
    true
end
