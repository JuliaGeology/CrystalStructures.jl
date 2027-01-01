# Crystals with whole atoms, drawn from one whose sites are shared

const SPLIT = 1.1        # Å: partly filled places nearer than this are places of one atom (the shortest real distance is that of C and O, 1.2 Å, but for hydrogen)

# One place to fill: the sites it may be on and the element there, with the probability of each. What
# is missing to 1 is the chance that it stays empty.
struct Draw
    site::Vector{Int}
    number::Vector{UInt8}
    chance::Vector{Float64}
end

ispartial(s::Site) = length(s.species) > 1 || s.species[1].occupancy < 0.995

# The places that chance has to fill. Partly filled sites closer together than `SPLIT` count as one,
# on which at most one atom can be; hydrogen may be that near to other elements.
function draws(c::Crystal)
    open = [i for i in eachindex(c.sites) if ispartial(c.sites[i])]
    group = collect(eachindex(open))
    out = Draw[]
    function root(k)
        while group[k] != k
            k = group[k]
        end
        k
    end
    for p in eachindex(open), q in 1:p-1
        a, b = c.sites[open[p]], c.sites[open[q]]
        ishydrogen(a) == ishydrogen(b) && periodic_distance(c.lattice, a.position, b.position) < SPLIT && (group[root(p)] = root(q))
    end
    for k in eachindex(open)
        root(k) == k || continue
        fills = Tuple{UInt8, Float64, Int}[]
        total = 0.0
        for m in eachindex(open)
            root(m) == k || continue
            for q in c.sites[open[m]].species
                push!(fills, (q.number, q.occupancy, open[m]))
                total += q.occupancy
            end
        end
        sort!(fills)
        total < 1.05 || throw(ArgumentError(string("sites with ", symbol(Int(fills[1][1])), " are less than ", SPLIT, " Å apart but hold ", round(total; digits=2), " atoms together: which can be filled at the same time is not known")))
        scale = total > 0.995 ? 1 / total : 1.0                   # (published shares often add up to 0.999 or 1.001)
        push!(out, Draw([x[3] for x in fills], [x[1] for x in fills], [x[2] * scale for x in fills]))
    end
    out
end

alike(a::Draw, b::Draw) = a.number == b.number && all(i -> abs(a.chance[i] - b.chance[i]) < 1e-6, eachindex(a.chance))

"""
    rand([rng], crystal)
    rand([rng], crystal, n)

Draw one crystal, or `n`, with whole atoms: each shared or partly filled site of `crystal` gets a definite element or stays empty. On average over many the shares are those of `crystal`.

What is random is where the atoms are, not how many: among sites with the same shares, the number of each element is what the shares say, or if that is no whole number one of the two next to it. A larger cell therefore comes nearer to the composition: `rand(crystal * (4, 4, 2))`. The symmetry left is usually only the identity.

Every arrangement is equally likely. That neighbours avoid each other, as Al does Al, or that charges balance nearby, is not taken into account.
"""
function Random.rand(rng::AbstractRNG, from::Random.SamplerTrivial{Crystal})
    c = from[]
    todo = draws(c)
    isempty(todo) && return c
    keep = [ispartial(s) ? 0x00 : s.species[1].number for s in c.sites]
    done = falses(length(todo))
    same = Int[]
    fate = Int[]
    for k in eachindex(todo)
        done[k] && continue
        empty!(same)
        for m in k:length(todo)
            if !done[m] && alike(todo[k], todo[m])
                push!(same, m)
                done[m] = true
            end
        end
        # how many of each: steps of a stair that starts at a random height, so that each number is right on average and never off by one or more
        n = length(same)
        u = rand(rng)
        reached = 0.0
        before = 0
        resize!(fate, n)
        fill!(fate, 0)
        for (e, p) in enumerate(todo[k].chance)
            reached += n * p
            after = min(n, floor(Int, reached + u + 1e-9))
            for i in before+1:after
                fate[i] = e
            end
            before = max(before, after)
        end
        shuffle!(rng, fate)
        for (m, e) in zip(same, fate)
            e == 0 || (keep[todo[m].site[e]] = todo[m].number[e])
        end
    end
    b = Crystal(c; sites=[Site(c.sites[i].position, [Species(keep[i])], c.sites[i].displacement) for i in eachindex(keep) if keep[i] != 0])
    Crystal(b; symmetry=filter(op -> holds(b, op), b.symmetry))
end
Base.eltype(::Type{Crystal}) = Crystal           # what `rand` makes of one
