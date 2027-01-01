# Crystals put together from different cells: polytypes, twins, mixed layers, ordered arrangements

"""
    crystal * M

With a matrix `M` of rational numbers the new axes may be any translations of the crystal, those that centre its cell too: `c * [0 1//2 1//2; 1//2 0 1//2; 1//2 1//2 0]` is the primitive cell of a face-centred one. The new cell may be smaller than the old one. A column that is no translation of the crystal is an error.
"""
function Base.:*(c::Crystal, M::SMatrix{3, 3, Rational{Int}, 9})
    d = det(M)
    d == 0 && throw(ArgumentError("these axes make no cell"))
    n = length(c.sites) * abs(d)
    F = SMatrix{3, 3, Float64, 9}(M)
    B = inv(F)
    A = c.lattice * F
    for k in 1:3
        t = F[:, k]
        all(isinteger, M[:, k]) || holds(c, SymOp(SMatrix{3, 3, Int, 9}(I), t)) || throw(ArgumentError(string("axis ", k, " is no translation of ", c.name)))
    end
    isinteger(n) || throw(ArgumentError(string("no whole number of the atoms of ", c.name, " fits this cell")))
    low = floor.(Int, sum(min.(F, 0); dims=2))
    high = ceil.(Int, sum(max.(F, 0); dims=2))
    S = Site[]
    for s in c.sites, w in low[3]-1:high[3], v in low[2]-1:high[2], u in low[1]-1:high[1]
        x = inside.(B * (s.position + SVector(u, v, w)))
        known = false
        for q in S
            known |= periodic_distance(A, x, q.position) < SAME_PLACE && unlike(s, q) < 1e-3
        end
        known || push!(S, Site(x, copy(s.species), B * s.displacement * B'))
    end
    length(S) == n || throw(ArgumentError(string("the cell should hold ", Int(n), " sites of ", c.name, ", but has ", length(S))))
    ops = SymOp[]
    for op in c.symmetry
        W = B * op.rotation * F
        R = round.(Int, W)
        norm(W - R) < 1e-6 || continue
        for w in low[3]:high[3], v in low[2]:high[2], u in low[1]:high[1]
            t = inside.(B * (op.translation + SVector(u, v, w)))
            known = false
            for o in ops
                known |= o.rotation == R && periodic_distance(A, t, o.translation) < 1e-3
            end
            known || push!(ops, SymOp(R, t))
        end
    end
    Crystal(c; lattice=A, sites=S, symmetry=ops)
end
Base.:*(c::Crystal, M::AbstractMatrix{<:Rational}) = c * SMatrix{3, 3, Rational{Int}, 9}(M)

"""
    Tiling(parts, pattern; stretch = 0)

A crystal put together from the cells of several: the cell at `(i, j, k)` along the axes a, b, c is that of `parts[pattern[i, j, k]]`, and after the last one the pattern starts again. A `pattern` that is a vector gives layers one upon the other along c:

```julia
Tiling([a, b], [1, 1, 2])                    # layers a, a, b, a, a, b, ...
Tiling([a, b], rand(1:2, 4, 4, 4))           # a random arrangement in a block of 4 × 4 × 4 cells
```

The cells have to fit together. All have the same axes a and b, as vectors in space; within one layer they also have the same c. From layer to layer c may differ, in length (mixed layers) and in direction (layers that are shifted against each other: polytypes, twins). Use `crystal * M` to choose the axes, and `rotation(...) * crystal` or a reflection to turn a part.

Crystals of different kinds seldom fit exactly. With `stretch = 0.02` parts are strained along the layers to the a and b of the first one, if no length changes by more than 2 %; their thickness and what is stacked upwards stays as it is. Without it a misfit is an error that says how large it is.

A `Tiling` works wherever a crystal does, `Crystal(tiling)` makes a plain one of it, with the identity as its only symmetry operation. It keeps all atoms; [`clashes`](@ref)`(tiling)` lists those of different cells that are too close.
"""
struct Tiling <: AbstractStructure{3}
    parts::Vector{Crystal}
    pattern::Array{Int, 3}
    levels::Vector{SVector{3, Float64}}          # where each layer starts, and the next one after the last (Å)
end
const FIT = 1e-4            # relative misfit that is taken for rounding in the published axes

Tiling(parts, pattern::AbstractVector{<:Integer}; stretch::Real=0) = Tiling(parts, reshape(pattern, 1, 1, :); stretch)
function Tiling(parts, pattern::AbstractArray{<:Integer, 3}; stretch::Real=0)
    P = Crystal[p for p in parts]
    N = Array{Int, 3}(pattern)
    isempty(N) && throw(ArgumentError("the pattern is empty"))
    all(k -> 1 <= k <= length(P), N) || throw(ArgumentError(string("the pattern asks for parts that are not there: there are ", length(P))))
    used = sort!(unique(vec(N)))
    for k in used
        P[k] = fitted(P[k], P[used[1]], Float64(stretch))
    end
    levels = [zero(SVector{3, Float64})]
    for k in axes(N, 3)
        c = P[N[1, 1, k]].lattice[:, 3]
        for m in view(N, :, :, k)
            norm(P[m].lattice[:, 3] - c) < FIT * norm(c) || throw(ArgumentError(string("in layer ", k, " the axes c of ", P[N[1, 1, k]].name, " and ", P[m].name, " differ")))
        end
        dot(c, cross(P[used[1]].lattice[:, 1], P[used[1]].lattice[:, 2])) * det(P[used[1]].lattice) > 0 || throw(ArgumentError(string("the axis c of ", P[N[1, 1, k]].name, " in layer ", k, " leads down where that of the first part leads up")))
        push!(levels, levels[end] + c)
    end
    Tiling(P, N, levels)
end

"A part with its axes a and b laid on those of the first one, strained if that is allowed; what is across the layers stays."
function fitted(p::Crystal, first::Crystal, stretch::Float64)
    a, b = first.lattice[:, 1], first.lattice[:, 2]
    u, v = p.lattice[:, 1], p.lattice[:, 2]
    norm(u - a) < 1e-12 && norm(v - b) < 1e-12 && return p
    m, n = normalize(cross(u, v)), normalize(cross(a, b))
    F = hcat(a, b, n) * inv(hcat(u, v, m))
    most = maximum(abs, sqrt.(eigvals(Symmetric(F' * F))) .- 1)
    off = max(norm(u - a) / norm(a), norm(v - b) / norm(b))
    off < max(FIT, stretch) && norm(m - n) < max(FIT, stretch) || throw(ArgumentError(string("the axes a and b of ", p.name, " are not those of ", first.name, ": they differ by ", round(100off; digits=2),
        " %. Choose other axes with `crystal * M`, turn it with `rotation`, or allow it to be strained with `stretch`")))
    most < max(2FIT, stretch) || throw(ArgumentError(string(p.name, " would have to be strained by ", round(100most; digits=2), " %")))
    F * p
end

lattice(t::Tiling) = hcat(size(t.pattern, 1) * t.parts[t.pattern[1]].lattice[:, 1], size(t.pattern, 2) * t.parts[t.pattern[1]].lattice[:, 2], t.levels[end])
function natoms(t::Tiling)
    n = 0
    for k in t.pattern
        n += length(t.parts[k].sites)
    end
    n
end
symmetry(::Tiling) = [SymOp()]
"The parts that a tiling has, each once."
used(t::Tiling) = [t.parts[k] for k in eachindex(t.parts) if k in t.pattern]
reference(t::Tiling) = join(unique!([cite(p) for p in used(t) if !isempty(cite(p))]), " / ")
function doi(t::Tiling)
    p = used(t)
    all(q -> q.doi == p[1].doi, p) ? p[1].doi : ""
end
temperature(t::Tiling) = common([p.temperature for p in used(t)])
pressure(t::Tiling) = common([p.pressure for p in used(t)])

struct TiledAtoms
    tiling::Tiling
end
"""
    atoms(tiling)

The atoms of one cell of the whole pattern, not brought back into its box: each stays with the cell it came in. `piece` is the number of that cell in the pattern, `pattern[piece]` its part.
"""
atoms(t::Tiling) = TiledAtoms(t)
Base.eltype(::Type{TiledAtoms}) = Atom
Base.length(x::TiledAtoms) = natoms(x.tiling)
function Base.iterate(x::TiledAtoms, (n, i, before)=(1, 1, 0))
    t = x.tiling
    while n <= length(t.pattern)
        p = t.parts[t.pattern[n]]
        if i <= length(p.sites)
            at = CartesianIndices(t.pattern)[n]
            v = SVector(at[1] - 1, at[2] - 1, 0)
            return Atom(t.levels[at[3]] + p.lattice * (p.sites[i].position + v), before + i, zero(SVector{3, Int}), n), (n, i + 1, before)
        end
        before += length(p.sites)
        n += 1
        i = 1
    end
    nothing
end
function sites(t::Tiling)
    B = inv(lattice(t))
    out = Site[]
    sizehint!(out, natoms(t))
    n = 0
    before = 0
    for a in atoms(t)
        if a.piece != n
            n = a.piece
            before = length(out)
        end
        p = t.parts[t.pattern[n]]
        q = p.sites[a.site - before]
        W = B * p.lattice
        push!(out, Site(inside.(B * a.position), q.species, W * q.displacement * W'))
    end
    out
end
function Crystal(t::Tiling; name=join(unique!([p.name for p in used(t)]), " + "))
    Crystal(name, lattice(t), sites(t); reference=reference(t), doi=doi(t), temperature=temperature(t), pressure=pressure(t))
end
Base.show(io::IO, t::Tiling) = print(io, "Tiling of ", join(size(t.pattern), " × "), " cells (", join(unique!([p.name for p in used(t)]), ", "), ") with ", natoms(t), " atoms")

Base.:*(t::Tiling, M::SMatrix{3, 3, Int, 9}) = Crystal(t) * M
Base.:*(t::Tiling, M::AbstractMatrix{<:Union{Integer, Rational}}) = Crystal(t) * M
Base.:*(t::Tiling, n::NTuple{3, Integer}) = Tiling(t.parts, repeat(t.pattern, n[1], n[2], n[3]))
Base.:*(F::Map, t::Tiling) = Tiling([F * p for p in t.parts], t.pattern, [F * x for x in t.levels])
Base.:*(F::AbstractMatrix{<:Real}, t::Tiling) = Map(F) * t
Base.:*(F::UniformScaling, t::Tiling) = Map(F.λ, 0, 0, 0, F.λ, 0, 0, 0, F.λ) * t
Base.:+(t::Tiling, v::AbstractVector{<:Real}) = Crystal(t) + v
Base.:-(t::Tiling, v::AbstractVector{<:Real}) = Crystal(t) - v
Base.intersect(t::Tiling, r::Region; whole=String[]) = intersect(Crystal(t), r; whole)
Base.intersect(r::Region, t::Tiling; whole=String[]) = intersect(Crystal(t), r; whole)
Slab(t::Tiling, p::Plane, thickness::Real; offset::Real=0, whole=String[]) = Slab(Crystal(t), p, thickness; offset, whole)
write_crystal(io::IO, t::Tiling, format::Union{CIF, POSCAR}) = write_crystal(io, Crystal(t), format)
title(t::Tiling) = join(unique!([p.name for p in used(t)]), " + ")

"""
    clashes(tiling; closeness = 1) -> Vector{Clash}

The pairs of atoms from different cells of the pattern that are nearer than the same two elements are inside the parts, the worst first; neighbouring blocks of the repeated pattern are looked at too. Empty if the cells fit well. Partly filled sites that hold no more than one atom together do not clash.
"""
function clashes(t::Tiling; closeness::Real=1)
    S = sites(t)
    list = collect(atoms(t))
    out = Clash[]
    isempty(list) && return out
    limits, number = nearest_allowed(used(t), S, Float64(closeness))
    A = lattice(t)
    B = inv(A)
    n = length(list)
    cell = [round.(Int, B * a.position - s.position) for (a, s) in zip(list, S)]
    filled = [sum(q -> q.occupancy, s.species) for s in S]
    # the atoms of the box, numbered as pieces, and after them their images that are near enough to matter
    margin = maximum(limits) * SVector(norm(B[1, :]), norm(B[2, :]), norm(B[3, :]))
    m = ceil.(Int, margin)
    found = Atom[]
    for (i, s) in enumerate(S)
        push!(found, Atom(A * s.position, i, zero(SVector{3, Int}), i))
    end
    for w in -m[3]:m[3], v in -m[2]:m[2], u in -m[1]:m[1]
        shift = SVector{3, Int}(u, v, w)
        iszero(shift) && continue
        for (i, s) in enumerate(S)
            x = s.position + shift
            all(-margin .<= x) && all(x .<= 1 .+ margin) && push!(found, Atom(A * x, i, shift, n + i))
        end
    end
    for q in too_near(found, number, limits)
        i, j, shift = q.a.site, q.b.site, q.b.cell
        q.a.piece <= n && (i < j || i == j && upright(shift) == shift) && filled[i] + filled[j] > 1.05 || continue       # each pair once
        # from the places in the box to those in the pattern
        a, b = list[i], list[j]
        shift += cell[i] - cell[j]
        a.piece == b.piece && iszero(shift) && continue
        push!(out, Clash(a, Atom(b.position + A * shift, j, shift, b.piece), q.distance, q.limit))
    end
    sort!(out; by=x -> x.distance / x.limit)
end
