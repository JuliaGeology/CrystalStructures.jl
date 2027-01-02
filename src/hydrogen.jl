# Hydrogen that X-rays did not see: which oxygens carry it, and which way it points

const BOND_OH = 0.97          # length of O-H (Å) ...
const ANGLE_HOH = 107.0          # ... and the angle of water (°) as neutrons see them in hydrates
const CHARGE_H = 0.4238          # charge of the hydrogen of water in the model SPC/E (Berendsen, Grigera & Straatsma 1987, J. Phys. Chem. 91:6269)
const REACH = 12.0          # how far the electric field of an atom is followed (Å)

# A hydroxyl or a water molecule: its oxygen, and the vectors from there to its hydrogens (Å).
struct Hydride
    oxygen::Int
    arms::Vector{SVector{3, Float64}}
end

"""
    add_hydrogen(crystal; count = nothing) -> Crystal

Return the crystal with the hydrogen that its paper could not place, worked out from the other atoms, which stay where they are.

An oxygen whose bonds to cations add up to 2 has no hydrogen, one with about 1 is a hydroxyl and one with less is water (see [`bond_valence`](@ref)). The number of hydrogens has to balance the charges of the other ions, or be `count` for the whole cell where that is given; the oxygens nearest to the limits are changed if it does not. Each O–H is then $(BOND_OH) Å long, and turned to where the charges of the ions around it attract it most: away from the cations, and towards an oxygen that can take a hydrogen bond. Equivalent oxygens keep the symmetry where they can.

The new positions are an estimate, not a measurement, and the `reference` says so. In minerals whose hydrogen is known they are mostly 10 to 15° from the measured directions, but some molecules of water turn to another neighbour. They are a good start for a calculation that lets the hydrogen move; MineralMaterialProperties.jl has one.

Where oxygen shares its site with fluorine, there is hydrogen only on the part that is oxygen. Water on sites that are partly filled has no one arrangement: take one at random first, as in `add_hydrogen(rand(crystal))`. Hydrogen on other elements, as in ammonium, is not added.
"""
add_hydrogen(c::Crystal; count::Union{Nothing, Real}=nothing) = first(hydrogen_arrangements(c, 1; count))

# The crystal with its hydrogen in up to `n` different arrangements, those of lowest energy first, for
# a better calculation to choose from.
function hydrogen_arrangements(c::Crystal, n::Integer; count::Union{Nothing, Real}=nothing)
    any(ishydrogen, c.sites) && throw(ArgumentError(string(c.name, " has hydrogen already")))
    charge = charges(c)
    number = hydrogens(c, charge, count)
    for i in eachindex(number)
        number[i] > 0 && filled(c.sites[i]) < 0.98 && throw(ArgumentError(string(c.name, " has hydrogen on sites that are partly empty: take one arrangement first, with `rand(crystal)`")))
    end
    all(iszero, number) && return [c]
    [with_hydrogen(c, groups) for groups in orient(c, charge, number, n)]
end

function with_hydrogen(c::Crystal, groups::Vector{Hydride})
    B = inv(c.lattice)
    placed = copy(c.sites)
    for g in groups, arm in g.arms
        o = c.sites[g.oxygen]
        push!(placed, Site(o.position + B * arm, [Species(1, share(o, 8))]))
    end
    out = Crystal(c; sites=placed, reference=string(c.reference, " [hydrogen added by calculation]"))
    Crystal(out; symmetry=find_symmetry(out))
end

# The charge of each site, averaged over its atoms and holes. Cations have the one that suits their
# distances to oxygen best, anions that of a full shell.
function charges(c::Crystal)
    anion = anions(c, contacts(c))
    around = [Tuple{Float64, Float64}[] for _ in c.sites]
    for p in neighbours(c, DistanceRule(3.5)), (i, j) in ((p.i, p.j), (p.j, p.i))
        o = share(c.sites[j], 8)
        o > 0 && push!(around[i], (p.distance, o))
    end
    map(eachindex(c.sites)) do i
        sum(c.sites[i].species) do s
            q = anion[i] ? shell_charge(s.number) : last(nearest_charge(s.number, around[i]))
            q == 0 && throw(ArgumentError(string("the charge of ", symbol(s), " in ", c.name, " is not known")))
            s.occupancy * q
        end
    end
end

# The charge of an anion with a full shell, 0 for other elements.
function shell_charge(number::Integer)
    number in (8, 16, 34, 52) && return -2.0
    number in (9, 17, 35, 53) && return -1.0
    number in (7, 15, 33) && return -3.0
    number in (6, 14) && return -4.0
    0.0
end

# The sum of the bond valences that each site of oxygen gets from the cations.
function oxygen_sums(c::Crystal)
    S = c.sites
    anion = anions(c, contacts(c))
    near = neighbours(c, DistanceRule(3.5))
    around = [Tuple{Float64, Float64}[] for _ in S]
    for p in near, (i, j) in ((p.i, p.j), (p.j, p.i))
        o = share(S[j], 8)
        o > 0 && push!(around[i], (p.distance, o))
    end
    out = zeros(length(S))
    for p in near, (i, j) in ((p.i, p.j), (p.j, p.i))
        anion[i] && !anion[j] && share(S[i], 8) > 0 || continue
        for s in S[j].species
            q = last(nearest_charge(s.number, around[j]))
            v = bond_valence(s.number, round(Int, q), p.distance)
            isnan(v) || (out[i] += s.occupancy * v)
        end
    end
    out
end

# How many hydrogens the oxygen of each site carries.
function hydrogens(c::Crystal, charge, count)
    S = c.sites
    v = oxygen_sums(c)
    each = exp((0.918 - BOND_OH) / 0.427)          # what one hydrogen gives, by Gagné & Hawthorne 2015
    wish = [share(s, 8) > 0 ? clamp((2 - x) / each, 0.0, 2.0) : 0.0 for (s, x) in zip(S, v)]
    number = round.(Int, wish)
    target = count === nothing ? -sum(charge) : Float64(count)
    weight = [share(s, 8) for s in S]
    while true
        missing_ = target - sum(number .* weight)
        step = missing_ > 0 ? 1 : -1
        # the oxygens that are alike change together, if that does not overshoot
        best, chosen = Inf, Int[]
        for i in eachindex(S)
            weight[i] > 0 && 0 <= number[i] + step <= 2 || continue
            alike = [j for j in eachindex(S) if weight[j] > 0 && number[j] == number[i] && abs(v[j] - v[i]) < 1e-3 && main_species(S[j]) == main_species(S[i])]
            abs(missing_ - step * sum(weight[alike])) < abs(missing_) - 0.5 || continue
            cost = step * (number[i] - wish[i])
            cost < best && ((best, chosen) = (cost, alike))
        end
        isempty(chosen) && return number
        number[chosen] .+= step
    end
end

# The potential at the distance `r` from a unit charge, cut off at `REACH` with a neutralizing sphere
# around it (the reaction field of a conductor), which spares the sum over the whole lattice.
potential(r) = r < REACH ? 1 / r + r^2 / 2REACH^3 - 1.5 / REACH : 0.0

# Groups that turn together: the arms of the first, and how the others follow. `fixed` is the field
# of the ions around the first one, and `mates` are the groups near it.
struct Turning
    members::Vector{Int}
    follow::Vector{SMatrix{3, 3, Float64, 9}}
    number::Int
    fixed::Vector{Tuple{SVector{3, Float64}, Float64}}
    mates::Vector{Tuple{Int, SVector{3, Float64}}}
end

# The groups with their hydrogens turned to where the energy is lowest, in up to `n` different ways.
# First those that are equivalent by symmetry turn together, from many starts; then each on its own
# from the best of these.
function orient(c::Crystal, charge, number, n; starts=24)
    places = [i for i in eachindex(number) if number[i] > 0]
    oxygen = [share(s, 8) for s in c.sites]
    charge = charge .+ oxygen .* number .* (1 - CHARGE_H)          # what the hydrogen does not give up stays with its oxygen
    weight = CHARGE_H * oxygen[places]
    together = turnings(c, charge, number, places, equal_groups(c, places))
    turns = rotations()
    tables = [turn_table(t, turns) for t in together]
    rng = Xoshiro(1)
    found = map(1:starts) do _
        arms = [SVector{3, Float64}[] for _ in places]
        for k in shuffle(rng, eachindex(together))
            turn!(arms, together[k], weight, turns, tables[k])
        end
        for (t, table) in zip(together, tables)
            turn!(arms, t, weight, turns, table)
        end
        total_energy(arms, together, weight), arms
    end
    sort!(found; by=first)
    alone = turnings(c, charge, number, places, [[(k, one(SMatrix{3, 3, Float64}))] for k in eachindex(places)])
    best = map(found[1:min(4, end)]) do (_, arms)
        settle!(arms, together, weight, turns, tables)
        settle!(arms, alone, weight)
        total_energy(arms, alone, weight), arms
    end
    # other valleys: straight down from directions at random
    for _ in 1:(n > 1 ? 4n : 0)
        arms = [SVector{3, Float64}[] for _ in places]
        for t in together
            R = rand(rng, turns)
            place!(arms, t, [R * a for a in body(t.number)])
        end
        settle!(arms, together, weight)
        settle!(arms, alone, weight)
        push!(best, (total_energy(arms, alone, weight), arms))
    end
    sort!(best; by=first)
    different = [k for k in eachindex(best) if k == 1 || best[k][1] - best[k - 1][1] > 1e-4]
    [[Hydride(i, a) for (i, a) in zip(places, best[k][2])] for k in first(different, n)]
end

# The groups that symmetry makes equal, each with the rotation that turns the first into it.
function equal_groups(c::Crystal, places)
    A = c.lattice
    left = trues(length(places))
    out = Vector{Tuple{Int, SMatrix{3, 3, Float64, 9}}}[]
    for k in eachindex(places)
        left[k] || continue
        left[k] = false
        class = [(k, one(SMatrix{3, 3, Float64}))]
        for op in c.symmetry
            x = op(c.sites[places[k]].position)
            m = findfirst(m -> left[m] && periodic_distance(A, x, c.sites[places[m]].position) < 0.05, eachindex(places))
            m === nothing && continue
            left[m] = false
            push!(class, (m, SMatrix{3, 3, Float64, 9}(A * op.rotation * inv(A))))
        end
        push!(out, class)
    end
    out
end

function turnings(c::Crystal, charge, number, places, classes)
    X = [c.lattice * s.position for s in c.sites]
    map(classes) do class
        i = places[first(first(class))]
        fixed = [(x, charge[j]) for (j, x) in images_near(c, X[i], X, REACH + BOND_OH) if norm(x) > 0.1]
        mates = [(m, x) for (m, x) in images_near(c, X[i], X[places], REACH + 2BOND_OH) if norm(x) > 0.1]
        Turning(first.(class), last.(class), number[i], fixed, mates)
    end
end

# The field of the hydrogens of the groups that do not turn with `t`.
function hydrogen_field(arms, t::Turning, weight)
    out = Tuple{SVector{3, Float64}, Float64}[]
    for (m, x) in t.mates
        m in t.members && continue
        for a in arms[m]
            push!(out, (x + a, weight[m]))
        end
    end
    out
end

# The energy between the first group of `t`, with the arms `a`, and those that turn with it.
function own_energy(a, t::Turning, weight)
    length(t.members) == 1 && return 0.0          # its own images keep their distance
    e = 0.0
    for (m, x) in t.mates
        k = findfirst(==(m), t.members)
        k === nothing && continue
        R = t.follow[k]
        for b in a, d in a
            e += weight[m] * potential(norm(x + R * b - d)) / 2
        end
    end
    e
end

function place!(arms, t::Turning, a)
    for (m, R) in zip(t.members, t.follow)
        arms[m] = [R * x for x in a]
    end
end

# The energy of the first group of `t` in the field of the ions, for each of the turns.
turn_table(t::Turning, turns) = [energy(t.fixed, [R * a for a in body(t.number)]) for R in turns]

# Puts `t` in the best of all turns.
function turn!(arms, t::Turning, weight, turns, table)
    field = hydrogen_field(arms, t, weight)
    step = t.number == 1 ? 8 : 1          # around its own axis a hydroxyl stays the same
    best, out = Inf, body(t.number)
    for k in 1:step:length(turns)
        a = [turns[k] * x for x in body(t.number)]
        e = table[k] + energy(field, a) + own_energy(a, t, weight)
        e < best && ((best, out) = (e, a))
    end
    place!(arms, t, out)
    best
end

# Turns all groups downhill until none moves; with `turns`, each also tries those a few times.
function settle!(arms, all_turning, weight, turns=nothing, tables=nothing)
    for sweep in 1:40
        moved = 0.0
        for (k, t) in enumerate(all_turning)
            old = copy(arms[first(t.members)])
            turns === nothing || sweep > 3 || turn!(arms, t, weight, turns, tables[k])
            field = append!(hydrogen_field(arms, t, weight), t.fixed)
            a = downhill(a -> energy(field, a) + own_energy(a, t, weight), arms[first(t.members)])
            place!(arms, t, a)
            moved = max(moved, maximum(norm, a - old))
        end
        moved < 1e-4 && return
    end
end

function total_energy(arms, all_turning, weight)
    sum(all_turning) do t
        a = arms[first(t.members)]
        length(t.members) * (energy(t.fixed, a) + energy(hydrogen_field(arms, t, weight), a) / 2 + own_energy(a, t, weight))
    end
end

# The vectors from `x` to all images of the places `X` within `reach`, with their numbers.
function images_near(c::Crystal, x, X, reach)
    A = c.lattice
    B = inv(A)
    out = Tuple{Int, SVector{3, Float64}}[]
    n = ntuple(k -> ceil(Int, reach * norm(B[k, :]) + 0.5), Val(3))
    for (i, y) in enumerate(X)
        f = B * (y - x)
        d = A * (f - round.(f))
        for w in -n[3]:n[3], v in -n[2]:n[2], u in -n[1]:n[1]
            z = d + A * SVector(u, v, w)
            norm(z) < reach && push!(out, (i, z))
        end
    end
    out
end

# The arms of a hydroxyl or of water before they are turned.
function body(n)
    n == 1 && return [SVector(0.0, 0.0, BOND_OH)]
    [BOND_OH * SVector(s * sind(ANGLE_HOH / 2), 0.0, cosd(ANGLE_HOH / 2)) for s in (-1, 1)]
end

function energy(field, arms)
    e = 0.0
    for (x, q) in field, arm in arms
        e += q * potential(norm(x - arm))
    end
    e
end

# Rotation by `θ` around the unit vector `n`.
function rotation_around(n, θ)
    K = SMatrix{3, 3}(0, n[3], -n[2], -n[3], 0, n[1], n[2], -n[1], 0)
    SMatrix{3, 3, Float64, 9}(I + sin(θ) * K + (1 - cos(θ)) * K * K)
end

# Turns that bring the z axis to directions spread evenly over the sphere, each with 8 angles around it.
function rotations(n=200)
    map([(k, j) for j in 0:7, k in 1:n]) do (k, j)
        z = 1 - (2k - 1) / n
        φ = k * π * (3 - √5)
        tilt = rotation_around(SVector(-sin(φ), cos(φ), 0.0), acos(z))
        tilt * rotation_around(SVector(0.0, 0.0, 1.0), j * π / 8)
    end
end

# Downhill by ever smaller turns around the three axes.
function downhill(f, arms)
    θ = 0.15
    e = f(arms)
    while θ > 1e-5
        better = false
        for k in 1:3, s in (-1, 1)
            n = SVector{3, Float64}(ntuple(i -> i == k, Val(3)))
            R = rotation_around(n, s * θ)
            new = [R * a for a in arms]
            g = f(new)
            g < e - 1e-9 && ((e, arms, better) = (g, new, true))
        end
        better || (θ /= 2)
    end
    arms
end
