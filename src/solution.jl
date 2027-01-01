# Solid solutions: the average structure of endmembers whose sites correspond

# How two structures correspond: the cell `M` and the origin `shift` in which the second is most like
# the first, and for each site of the first that of the second (0: none), and the sites of the second
# without a partner.
struct Match
    M::SMatrix{3, 3, Int, 9}
    shift::SVector{3, Float64}
    partner::Vector{Int}
    alone::Vector{Int}
end

# Half of what two sites differ by in their elements: 0 if they hold the same, 1 if nothing is the
# same.
function unlike(a::Site, b::Site)
    d = 0.0
    for (i, q) in enumerate(a.species)          # an element may be listed twice, as Fe²⁺ and Fe³⁺
        first = true
        for j in 1:i-1
            first &= a.species[j].number != q.number
        end
        first && (d += abs(share(a, q.number) - share(b, q.number)))
    end
    for q in b.species
        share(a, q.number) == 0 && (d += q.occupancy)
    end
    d / 2
end
function share(s::Site, number)
    x = 0.0
    for q in s.species
        q.number == number && (x += q.occupancy)
    end
    x
end

# The cells of lattice `B`, with axes of at most one step along each old one, whose lengths and angles
# are near those of `A` (within 15 % and 6°), of the same hand and size, the given one first.
function like_cells(A, B)
    out = SMatrix{3, 3, Int, 9}[]
    steps = [SVector(i, j, k) for k in -1:1 for j in -1:1 for i in -1:1]
    close(k) = [v for v in steps if abs(norm(B * v) / norm(A[:, k]) - 1) < 0.15]
    fits(u, v, i, j) = abs(angle_between(B * u, B * v) - angle_between(A[:, i], A[:, j])) < 6
    second, third = close(2), close(3)
    for a in close(1), b in second
        fits(a, b, 1, 2) || continue
        for c in third
            fits(a, c, 1, 3) && fits(b, c, 2, 3) || continue
            M = hcat(a, b, c)
            det(M) * det(A) * det(B) > 0 && abs(dot(a, cross(b, c))) == 1 && (M == I ? pushfirst!(out, M) : push!(out, M))
        end
    end
    out
end

# The best correspondence of two crystals: fewest sites without a partner within `tolerance` (Å), then
# the most alike elements, then the smallest moves.
function match(a::Crystal, b::Crystal, tolerance::Float64)
    best = Match(SMatrix{3, 3, Int, 9}(1, 0, 0, 0, 1, 0, 0, 0, 1), zeros(SVector{3, Float64}), Int[], Int[])
    lowest = Inf
    # sites of the rarest element of `a` fix the origin: one of them has to be on some site of `b`
    count_of(s) = count(q -> main_species(q).number == main_species(s).number, a.sites)
    first_site = argmin(count_of, a.sites)
    partner = zeros(Int, length(a.sites))
    taken = falses(length(b.sites))
    for M in like_cells(a.lattice, b.lattice)
        B = adjugate(M) * (det(M) > 0 ? 1 : -1)
        X = [B * s.position for s in b.sites]
        for start in 0:length(X)
            shift = start == 0 ? zeros(SVector{3, Float64}) : first_site.position - X[start]      # (the same origin is tried first)
            for round in 1:3                       # again from the mean of what was left, at first with a wider net, as that one atom may be where the two differ
                within = round == 1 ? 1.5tolerance : tolerance
                fill!(partner, 0)
                fill!(taken, false)
                cost = 0.0
                mean = zeros(SVector{3, Float64})
                n = 0
                for (i, s) in enumerate(a.sites)
                    d = within
                    j = 0
                    hydrogen = ishydrogen(s)
                    for k in eachindex(X)
                        (taken[k] || ishydrogen(b.sites[k]) != hydrogen) && continue
                        e = periodic_distance(a.lattice, X[k] + shift, s.position)
                        if e < d
                            d = e
                            j = k
                        end
                    end
                    if j == 0
                        cost += 10
                    else
                        partner[i] = j
                        taken[j] = true
                        δ = s.position - X[j] - shift
                        mean += δ - Base.round.(δ)
                        n += 1
                        cost += unlike(s, b.sites[j]) + (d / tolerance)^2 / 10
                    end
                    cost > lowest + (round == 1 ? 10 : 0) && break            # no better than one found before
                end
                cost > lowest + (round == 1 ? 10 : 0) && break
                cost += 10 * (length(X) - n)
                if round > 1 && cost < lowest - 1e-9
                    lowest = cost
                    best = Match(M, shift, copy(partner), findall(!, taken))
                end
                n == 0 || (shift += mean / n)
            end
        end
    end
    best
end

"""
    solid_solution(a => x, b => y, ...; tolerance = 1.0, vacancies = false)
    solid_solution(x * a + y * b + ...; tolerance = 1.0, vacancies = false)

Return the average structure of a solid solution of endmembers in these proportions of formula units: `solid_solution(Crystal(:phlogopite) => 2, Crystal(:annite) => 1)` is a biotite, and so is `Crystal(2phlogopite + annite)`. [`rand`](@ref) makes one with whole atoms of it.

The endmembers need the same kind of structure. Their cells may be set up along different axes or from another origin; corresponding sites are found, no more than `tolerance` (Å) apart, and shared by the elements of all endmembers. Hydrogen corresponds only to hydrogen. If one endmember has sites that another lacks, `vacancies = true` leaves them partly empty; without it that is an error, since often a file only fails to list its hydrogen. Endmembers with cells of different size have to be brought to the same first: `albite * (1, 1, 2)`.

What this assumes:
- **Vegard's law**: lengths and angles of the cell and the places of the atoms change in proportion. There is no volume of mixing.
- **Random mixing**: each site has the average share of each element. Which atoms are neighbours, or prefer one of two kinds of site more than the endmembers do, is not worked out.
"""
function solid_solution(parts::Pair{Crystal, <:Real}...; tolerance::Real=1.0, vacancies::Bool=false)
    ends = Crystal[]
    x = Float64[]
    for p in parts
        push!(ends, p.first)
        push!(x, p.second)
    end
    solid_solution(ends, x, Float64(tolerance), vacancies)
end
function solid_solution(ends::Vector{Crystal}, x::Vector{Float64}, tolerance::Float64, vacancies::Bool)
    isempty(ends) && throw(ArgumentError("there are no endmembers"))
    all(>=(0), x) && sum(x) > 0 || throw(ArgumentError("the proportions have to be positive"))
    mix(ends, x ./ sum(x), tolerance, vacancies)
end

function mix(ends::Vector{Crystal}, x::Vector{Float64}, tolerance::Float64, vacancies::Bool)
    a = ends[1]
    P = x[1] .* SVector(cell_parameters(a))
    positions = [s.position for s in a.sites]
    species = [scaled(s.species, x[1]) for s in a.sites]
    filled = fill(x[1], length(a.sites))
    strays = [x[1] * s.displacement for s in a.sites]
    unknown = [iszero(s.displacement) for s in a.sites]
    moved = zeros(SVector{3, Float64}, length(a.sites))
    name = string(round(x[1]; digits=3), ' ', a.name)
    from = cite(a)
    for (b, y) in zip(ends[2:end], x[2:end])
        ratio = volume(b) / volume(a)
        2 / 3 < ratio < 1.5 || throw(ArgumentError(string("the cell of ", b.name, " is ", round(ratio; digits=2), " times that of ", a.name, ": bring them to the same size with `crystal * (na, nb, nc)`")))
        m = match(a, b, tolerance)
        missing_here = count(==(0), m.partner)
        isempty(m.partner) && throw(ArgumentError(string("the cells of ", a.name, " and ", b.name, " have different shapes")))
        framework = count(i -> m.partner[i] == 0 && !ishydrogen(a.sites[i]), eachindex(m.partner)) + count(j -> !ishydrogen(b.sites[j]), m.alone)
        2 * framework < count(!ishydrogen, a.sites) || throw(ArgumentError(string(a.name, " and ", b.name, " have different structures")))
        vacancies || missing_here + length(m.alone) == 0 ||
            throw(ArgumentError(string(a.name, " has ", missing_here, " sites that ", b.name, " has not, and lacks ", length(m.alone), " of its sites: `vacancies = true` leaves them partly empty")))
        B = adjugate(m.M) * (det(m.M) > 0 ? 1 : -1)
        P += y .* SVector(cell_parameters(Crystal(b; lattice=b.lattice * m.M)))
        pairs = Tuple{Int, Int}[]
        for (i, j) in enumerate(m.partner)
            j == 0 || push!(pairs, (i, j))
        end
        for j in m.alone          # a site that an endmember before this one has brought, or a new one
            s = b.sites[j]
            place = B * s.position + m.shift
            i = free_site(a.lattice, positions, species, length(a.sites), pairs, place, ishydrogen(s), tolerance)
            if i == 0
                push!(positions, place)
                push!(moved, zeros(SVector{3, Float64}))
                push!(filled, 0.0)
                push!(species, Species[])
                push!(strays, zeros(SMatrix{3, 3, Float64, 9}))
                push!(unknown, false)
                i = length(positions)
            end
            push!(pairs, (i, j))
        end
        for (i, j) in pairs
            δ = B * b.sites[j].position + m.shift - positions[i]
            moved[i] += y * (δ - round.(δ))
            filled[i] += y
            add!(species[i], b.sites[j].species, y)
            strays[i] += y * B * b.sites[j].displacement * B'
            unknown[i] |= iszero(b.sites[j].displacement)
        end
        name = string(name, " + ", round(y; digits=3), ' ', b.name)
        from = string(from, isempty(from) ? "" : " / ", cite(b))
    end
    turned = a.lattice * inv(lattice_matrix(cell_parameters(a)...))                       # the way the first one lies in space
    S = Site[]
    for i in eachindex(positions)
        filled[i] > 1e-9 || continue
        X = unknown[i] ? zero(strays[i]) : strays[i] / filled[i]
        push!(S, Site(inside.(positions[i] + moved[i] / filled[i]), filter(q -> q.occupancy > 1e-9, species[i]), X))
    end
    c = Crystal(name, turned * lattice_matrix(P...), S, a.symmetry; reference=isempty(from) ? "" : string("Mixture of: ", from), temperature=common([e.temperature for e in ends]), pressure=common([e.pressure for e in ends]))
    Crystal(c; symmetry=filter(op -> holds(c, op), c.symmetry))
end

# The nearest to `x` of the sites after the first `n` that no pair has yet and that hold hydrogen or
# not as asked, or 0 if none is within the tolerance.
function free_site(A, positions, species, n, pairs, x, hydrogen, tolerance)
    best = 0
    least = tolerance
    for i in n+1:length(positions)
        any(p -> p[1] == i, pairs) && continue
        (species[i][1].number == 1) == hydrogen || continue
        d = periodic_distance(A, positions[i], x)
        if d < least
            best = i
            least = d
        end
    end
    best
end

ishydrogen(s::Site) = main_species(s).number == 1
scaled(species, x) = [Species(q.number, x * q.occupancy) for q in species]
function add!(to::Vector{Species}, species::Vector{Species}, x)
    for q in species
        k = findfirst(p -> p.number == q.number, to)
        k === nothing ? push!(to, Species(q.number, x * q.occupancy)) : (to[k] = Species(q.number, to[k].occupancy + x * q.occupancy))
    end
end
cite(c::Crystal) = isempty(c.doi) ? c.reference : string(c.reference, isempty(c.reference) ? "" : " ", "doi:", c.doi)

# Whether an operation maps a crystal onto itself, elements and shape of the cell included.
function holds(c::Crystal, op::SymOp; tolerance=SAME_PLACE)
    G = c.lattice' * c.lattice
    norm(op.rotation' * G * op.rotation - G) < 1e-6 * norm(G) || return false
    keeps_atoms(c, op, tolerance)
end

# Whether an operation brings every site onto an equal one.
function keeps_atoms(c::Crystal, op::SymOp, tolerance)
    all(s -> any(q -> periodic_distance(c.lattice, op(s.position), q.position) < tolerance && unlike(s, q) < 1e-3, c.sites), c.sites)
end

"""
    Mixture

A sum of crystals, such as `2phlogopite + annite` or `0.7albite + 0.3anorthite`, not yet worked out. `Crystal(mixture)` and [`solid_solution`](@ref)`(mixture; ...)` give the average structure; only the proportions matter. (`2I * crystal` is a crystal twice as large, `crystal + v` one that is moved.)
"""
struct Mixture
    ends::Vector{Crystal}
    amounts::Vector{Float64}
end
Base.:*(x::Real, c::Crystal) = Mixture([c], [x])
Base.:*(x::Real, m::Mixture) = Mixture(m.ends, x .* m.amounts)
Base.:/(m::Mixture, x::Real) = Mixture(m.ends, m.amounts ./ x)
Base.:+(a::Mixture, b::Mixture) = Mixture([a.ends; b.ends], [a.amounts; b.amounts])
Base.:+(a::Crystal, b::Crystal) = 1a + 1b
Base.:+(a::Crystal, b::Mixture) = 1a + b
Base.:+(a::Mixture, b::Crystal) = a + 1b
Base.show(io::IO, m::Mixture) = for i in eachindex(m.ends)
    print(io, i == 1 ? "" : " + ", round(m.amounts[i]; digits=4), ' ', m.ends[i].name)
end

solid_solution(m::Mixture; tolerance::Real=1.0, vacancies::Bool=false) = solid_solution(m.ends, m.amounts, Float64(tolerance), vacancies)
Crystal(m::Mixture) = solid_solution(m)
