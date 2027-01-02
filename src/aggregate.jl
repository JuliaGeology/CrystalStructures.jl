# Several pieces together: rocks, twins, intergrowths

"""
    Aggregate

Several pieces of crystals, `piece ∪ piece ∪ ...` or `union(pieces...)`: a twin, a rock. `atoms`, `composition`, `volume`, `density`, `F *`, `+ v`, `∩ region`, [`drawing`](@ref) and [`write_crystal`](@ref) work as for one piece. `sites(aggregate)` are those of all pieces, one after the other.

Every piece keeps all its atoms. Where two are too close to each other or overlap nothing is taken away; [`clashes`](@ref) says where.
"""
struct Aggregate{P<:Piece} <: AbstractStructure{0}
    pieces::Vector{P}
end
Base.union(a::P, b::P) where {P<:Piece} = Aggregate([a, b])
Base.union(a::Piece, b::Piece) = Aggregate(Piece[a, b])
Base.union(a::Piece, b::Piece, c::Piece, more::Piece...) = Aggregate([a, b, c, more...])
Base.union(a::Aggregate, b::Piece) = Aggregate([a.pieces; b])
Base.union(a::Piece, b::Aggregate) = Aggregate([a; b.pieces])
Base.union(a::Aggregate, b::Aggregate) = Aggregate([a.pieces; b.pieces])

Base.intersect(x::Aggregate, r::Region) = Aggregate([p ∩ r for p in x.pieces])
Base.:+(x::Aggregate, v::AbstractVector{<:Real}) = Aggregate([p + v for p in x.pieces])
Base.:*(F::Map, x::Aggregate) = Aggregate([F * p for p in x.pieces])
function sites(x::Aggregate)
    out = Site[]
    for p in x.pieces
        append!(out, sites(p))
    end
    out
end

"""
    volume(aggregate) -> Float64

Return the volumes of the pieces (Å³), added up: where two overlap it counts twice, as the atoms there do.
"""
function volume(x::Aggregate)
    v = 0.0
    for p in x.pieces
        v += volume(p)
    end
    v
end
reference(x::Aggregate) = join(unique!([cite(p.crystal) for p in x.pieces if !isempty(cite(p.crystal))]), " / ")
doi(::Aggregate) = ""
temperature(x::Aggregate) = common([temperature(p) for p in x.pieces])
pressure(x::Aggregate) = common([pressure(p) for p in x.pieces])
Base.show(io::IO, x::Aggregate) = print(io, "Aggregate of ", length(x.pieces), " pieces (", join(unique!([p.crystal.name for p in x.pieces]), ", "), ") with ", natoms(x), " atoms")

struct AllAtoms{P<:Piece}
    pieces::Vector{P}
end

"""
    atoms(aggregate)

Return the atoms of all pieces, one piece after the other.
"""
atoms(x::Aggregate) = AllAtoms(x.pieces)
Base.eltype(::Type{<:AllAtoms}) = Atom
Base.IteratorSize(::Type{<:AllAtoms}) = Base.SizeUnknown()
Base.iterate(x::AllAtoms) = isempty(x.pieces) ? nothing : onward(x, 1, atoms(x.pieces[1]), (0, 1), 0)
Base.iterate(x::AllAtoms, (k, from, state, before)) = onward(x, k, from, state, before)
function onward(x::AllAtoms, k, from, state, before)
    while true
        next = iterate(from, state)
        if next !== nothing
            a = next[1]
            return Atom(a.position, a.site + before, a.cell, k), (k, from, next[2], before)
        end
        k == length(x.pieces) && return nothing
        before += length(sites(x.pieces[k]))
        k += 1
        from = atoms(x.pieces[k])
        state = (0, 1)
    end
end

"""
    Clash

Two atoms of different pieces that are too near to each other, as found by [`clashes`](@ref).

# Fields

- `a`, `b`: the two [`Atom`](@ref)s
- `distance`: how far they are apart (Å)
- `limit`: how far they should be apart at least (Å)
"""
struct Clash
    a::Atom
    b::Atom
    distance::Float64
    limit::Float64
end

"""
    clashes(aggregate; closeness = 1) -> Vector{Clash}

Find the pairs of atoms of different pieces that are too near to each other, the worst first. The limit is `closeness` times the least distance between the same two elements inside the crystals themselves or, if they have no such pair within 4 Å, the sum of the covalent radii. At a boundary between crystals that has not settled some pairs a little below the limit are normal; much less than it means overlap.
"""
function clashes(x::Aggregate; closeness::Real=1)
    found = Atom[]
    for a in atoms(x)
        push!(found, a)
    end
    isempty(found) && return Clash[]
    limits, number = nearest_allowed([p.crystal for p in x.pieces], sites(x), Float64(closeness))
    sort!(too_near(found, number, limits); by=t -> t.distance / t.limit)
end

# How near atoms may come to each other, by their kinds, and the kind of each site: the least
# distances inside these crystals, or where two elements do not meet there the sum of their covalent
# radii.
function nearest_allowed(crystals::Vector{Crystal}, S::Vector{Site}, closeness::Float64)
    least = Dict{Tuple{UInt8, UInt8}, Float64}()
    reach = max(4.0, 2 * maximum(radius, S))
    done = Crystal[]
    for c in crystals
        any(b -> b.sites == c.sites && all(cell_parameters(b) .≈ cell_parameters(c)), done) && continue          # the same one, turned
        push!(done, c)
        for t in neighbours(c, DistanceRule(reach))
            filled(c.sites[t.i]) + filled(c.sites[t.j]) > 1.05 || continue               # (places of one split atom are nearer than two atoms can be)
            a, b = minmax(main_species(c.sites[t.i]).number, main_species(c.sites[t.j]).number)
            least[(a, b)] = min(get(least, (a, b), Inf), t.distance)
        end
    end
    kind = [main_species(s).number for s in S]
    kinds = sort!(unique(kind))
    number = [searchsortedfirst(kinds, z) for z in kind]
    [closeness * (1 - 1e-6) * get(least, minmax(y, z), radius(y) + radius(z)) for y in kinds, z in kinds], number
end

# Pairs of atoms of different pieces nearer than the limit for their kinds, `number[site]`. They are
# sorted into cubes as wide as the largest limit: only atoms in cubes that touch can be near.
function too_near(found::Vector{Atom}, number::Vector{Int}, limits::Matrix{Float64})
    wide = maximum(limits)
    low, high = EVERYWHERE, -EVERYWHERE
    out = Clash[]
    for a in found
        low = min.(low, a.position)
        high = max.(high, a.position)
    end
    n = floor.(Int, (high - low) / wide) .+ 3
    keys = zeros(Int, length(found))
    for (i, a) in enumerate(found)
        k = floor.(Int, (a.position - low) / wide) .+ 1
        keys[i] = k[1] + n[1] * (k[2] + n[2] * k[3])
    end
    order = sortperm(keys)
    found = found[order]
    keys = keys[order]
    for i in eachindex(found), w in -1:1, v in -1:1
        # three cubes in a row have neighbouring keys
        a = found[i]
        row = keys[i] + n[1] * (v + n[2] * w)
        for j in searchsortedfirst(keys, row - 1):searchsortedlast(keys, row + 1)
            b = found[j]
            a.piece < b.piece || continue
            d = norm(a.position - b.position)
            most = limits[number[a.site], number[b.site]]
            d < most && push!(out, Clash(a, b, d, most))
        end
    end
    out
end

"""
    voronoi(region, centers; gap = 0) -> Vector{Convex}

Share out a convex region among `centers` (Å): each gets the part that is nearer to it than to any other. The parts fill `region` without gaps or overlaps, as the grains of a rock do:

```julia
grains = voronoi(Convex(Crystal(:quartz) * (9, 9, 8)), centers)
rock = union([rotation(rng) * quartz ∩ g for g in grains]...)
```

Between two crystals that end on one plane some atoms come closer than they can be. A `gap` (Å) between the grains keeps them apart, and is empty space.
"""
function voronoi(r::Convex, centers; gap::Real=0)
    X = SVector{3, Float64}[x for x in centers]
    allunique(X) || throw(ArgumentError("two centers are in the same place"))
    out = Convex[]
    for x in X
        grain = r
        for y in sort(X; by=y -> norm(y - x))
            y == x && continue
            # those further than twice the furthest corner cannot cut anything off
            r.closed && !isempty(grain.corners) && norm(y - x) > 2maximum(q -> norm(q - x), grain.corners) + 1e-3 && break
            grain = needed(grain ∩ Convex([y - x], [(y - x) ⋅ (x + y) / 2]))
        end
        push!(out, gap == 0 ? grain : Convex(grain.normals, grain.distances .- gap / 2, nothing))
    end
    out
end

# A closed region without the planes that it has no face on.
function needed(r::Convex)
    r.closed && !isempty(r.corners) || return r
    keep = [k for k in eachindex(r.normals) if count(x -> abs(r.normals[k] ⋅ x - r.distances[k]) < 1e-6, r.corners) >= 3]
    Convex(r.normals[keep], r.distances[keep], nothing)
end

"""
    rotation([rng])

Return a random rotation matrix, all orientations equally likely.
"""
rotation() = rotation(Random.default_rng())
function rotation(rng::AbstractRNG)
    a, b, c, d = normalize(SVector(randn(rng), randn(rng), randn(rng), randn(rng)))          # a random unit quaternion
    Map(a^2 + b^2 - c^2 - d^2, 2(b * c + a * d), 2(b * d - a * c), 2(b * c - a * d), a^2 - b^2 + c^2 - d^2, 2(c * d + a * b), 2(b * d + a * c), 2(c * d - a * b), a^2 - b^2 - c^2 + d^2)
end
