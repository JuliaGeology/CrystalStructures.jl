# Bond valences: whether the atoms of a structure are where their charges want them

"""
Parameters of the bond valence `exp((R0 - R) / B)` of a cation at the distance `R` (Å) from oxygen: atomic number, charge, `R0` and `B` (Å).

Table 4 of O. C. Gagné & F. C. Hawthorne 2015, Comprehensive derivation of bond-valence parameters for ion pairs involving oxygen, Acta Cryst. B71:562, https://doi.org/10.1107/S2052520615016297 (licence: CC BY 2.0 UK). All 135 ions, unchanged.
"""
const BOND_VALENCE = (
    (1, 1, 0.918, 0.427), (3, 1, 1.062, 0.642), (4, 2, 1.429, 0.297), (5, 3, 1.372, 0.357), (6, 4, 1.398, 0.399), (7, 5, 1.492, 0.482),
    (11, 1, 1.695, 0.42), (12, 2, 1.608, 0.443), (13, 3, 1.634, 0.39), (14, 4, 1.624, 0.389), (15, 3, 1.655, 0.399), (15, 5, 1.624, 0.399),
    (16, 4, 1.643, 0.399), (16, 6, 1.634, 0.399), (17, 3, 1.722, 0.37), (17, 5, 1.703, 0.428), (17, 7, 1.669, 0.428), (19, 1, 2.047, 0.398),
    (20, 2, 1.907, 0.409), (21, 3, 1.78, 0.452), (22, 3, 1.654, 0.545), (22, 4, 1.819, 0.342), (23, 3, 1.718, 0.412), (23, 4, 1.776, 0.364),
    (23, 5, 1.799, 0.388), (24, 2, 1.761, 0.35), (24, 3, 1.725, 0.361), (24, 4, 1.783, 0.41), (24, 5, 1.777, 0.375), (24, 6, 1.799, 0.375),
    (25, 2, 1.74, 0.417), (25, 3, 1.823, 0.247), (25, 4, 1.75, 0.374), (25, 5, 1.781, 0.375), (25, 6, 1.814, 0.375), (25, 7, 1.819, 0.375),
    (26, 2, 1.658, 0.447), (26, 3, 1.766, 0.36), (27, 2, 1.698, 0.376), (27, 3, 1.655, 0.364), (27, 4, 1.729, 0.358), (28, 2, 1.689, 0.347),
    (28, 4, 1.734, 0.335), (29, 1, 1.601, 0.335), (29, 2, 1.687, 0.355), (29, 3, 1.737, 0.375), (30, 2, 1.684, 0.383), (31, 3, 1.736, 0.345),
    (32, 4, 1.75, 0.363), (33, 3, 1.775, 0.423), (33, 5, 1.765, 0.352), (34, 4, 1.805, 0.401), (34, 6, 1.797, 0.399), (35, 5, 1.89, 0.571),
    (35, 7, 1.85, 0.428), (37, 1, 1.993, 0.478), (38, 2, 1.958, 0.479), (39, 3, 1.978, 0.407), (40, 4, 1.913, 0.406), (41, 4, 1.853, 0.479),
    (41, 5, 1.909, 0.369), (42, 3, 1.792, 0.436), (42, 4, 1.834, 0.404), (42, 5, 1.888, 0.314), (42, 6, 1.903, 0.349), (43, 7, 1.915, 0.375),
    (44, 3, 1.745, 0.401), (44, 4, 1.833, 0.366), (44, 5, 1.894, 0.346), (45, 3, 1.769, 0.369), (45, 4, 1.836, 0.422), (46, 2, 1.749, 0.375),
    (46, 4, 1.856, 0.352), (47, 1, 1.875, 0.359), (48, 2, 1.827, 0.43), (49, 3, 1.823, 0.459), (50, 2, 1.91, 0.451), (50, 4, 1.946, 0.274),
    (51, 3, 1.932, 0.435), (51, 5, 1.892, 0.475), (52, 4, 1.96, 0.389), (52, 6, 1.922, 0.387), (53, 5, 1.992, 0.474), (53, 7, 1.93, 0.299),
    (55, 1, 2.296, 0.411), (56, 2, 2.223, 0.406), (57, 3, 2.179, 0.359), (58, 3, 2.114, 0.389), (58, 4, 2.046, 0.416), (59, 3, 2.071, 0.411),
    (60, 3, 2.103, 0.371), (62, 3, 2.049, 0.404), (63, 2, 1.943, 0.49), (63, 3, 2.068, 0.359), (64, 3, 1.988, 0.433), (65, 3, 2.02, 0.379),
    (65, 4, 2.018, 0.395), (66, 3, 2.002, 0.389), (67, 3, 1.993, 0.387), (68, 3, 1.991, 0.373), (69, 3, 1.977, 0.381), (70, 3, 1.969, 0.373),
    (71, 3, 1.939, 0.403), (72, 4, 1.923, 0.375), (73, 5, 1.916, 0.343), (74, 5, 1.848, 0.553), (74, 6, 1.909, 0.339), (75, 5, 1.834, 0.557),
    (75, 7, 1.943, 0.406), (76, 5, 1.87, 0.485), (76, 6, 1.904, 0.375), (76, 7, 1.937, 0.349), (76, 8, 1.966, 0.405), (77, 3, 1.755, 0.414),
    (77, 4, 1.909, 0.258), (77, 5, 1.909, 0.449), (78, 2, 1.742, 0.375), (78, 4, 1.856, 0.407), (79, 3, 1.89, 0.375), (80, 2, 1.947, 0.37),
    (81, 1, 2.063, 0.422), (81, 3, 1.874, 0.504), (82, 2, 2.032, 0.442), (82, 4, 2.056, 0.28), (83, 3, 2.068, 0.389), (83, 5, 2.05, 0.318),
    (90, 4, 2.117, 0.42), (92, 4, 2.1, 0.373), (92, 5, 2.009, 0.66), (92, 6, 2.046, 0.473), (93, 5, 2.036, 0.411), (93, 6, 2.022, 0.523),
    (93, 7, 2.076, 0.477), (95, 3, 2.068, 0.392), (96, 3, 2.034, 0.412),
)

"""
    bond_valence(element, charge, R)

Valence of the bond of a cation, such as `("Fe", 3)`, to oxygen at the distance `R` (Å), in units of an electron pair shared out over the bonds of the ion; `NaN` if there are no parameters for it.
"""
function bond_valence(number::Integer, charge::Integer, R::Real)
    for (n, q, a, b) in BOND_VALENCE
        n == number && q == charge && return exp((a - R) / b)
    end
    NaN
end
bond_valence(symbol::Union{Symbol, AbstractString}, charge::Integer, R::Real) = bond_valence(atomic_number(symbol), charge, R)

"""
    Valence

The bond valence that a cation gets from the oxygen around it (`sum`), and the `charge` it should be close to, for `sites(crystal)[site]`; on a shared site both are averages over its elements.
"""
struct Valence
    site::Int
    charge::Float64
    sum::Float64
end

"""
    valences(crystal) -> Vector{Valence}

The bond-valence sums of the cations. In a sound structure each is near the charge of the ion, mostly within 0.2; sums that are all too high or all too low mean that the cell has the wrong size.

Of the charges an element can have, that nearest to its sum is taken, so Fe²⁺ and Fe³⁺ are told apart. Sites that are partly empty count as if the atom were there. Left out are cations joined to other anions than oxygen, and elements without parameters. Hydrogen is listed, but X-rays see it too near to its oxygen, which makes its sum too high.
"""
function valences(c::AbstractCrystal)
    S = sites(c)
    out = Valence[]
    isempty(S) && return out
    joined = contacts(c)
    anion = anions(c, joined)
    oxygen = [share(s, 8) for s in S]
    bare = trues(length(S))          # joined to no other anion
    for p in joined, (i, j) in ((p.i, p.j), (p.j, p.i))
        anion[j] && filled(S[j]) - oxygen[j] > 0.05 && (bare[i] = false)
    end
    around = [Tuple{Float64, Float64}[] for _ in S]          # distance and share of each oxygen
    for p in neighbours(c, DistanceRule(3.5)), (i, j) in ((p.i, p.j), (p.j, p.i))
        oxygen[j] > 0 && !anion[i] && push!(around[i], (p.distance, oxygen[j]))
    end
    for i in eachindex(S)
        (anion[i] || !bare[i] || isempty(around[i])) && continue
        charge = 0.0
        sum = 0.0
        for s in S[i].species
            v, q = nearest_charge(s.number, around[i])
            sum += s.occupancy * v
            charge += s.occupancy * q
        end
        isfinite(sum) && push!(out, Valence(i, charge / filled(S[i]), sum / filled(S[i])))
    end
    out
end

"The sum of bond valences of an element with oxygen `around` it, and its charge, for the charge that fits best; `Inf` without parameters."
function nearest_charge(number, around)
    sum, charge = Inf, 0.0
    for (n, q, a, b) in BOND_VALENCE
        n == number || continue
        v = 0.0
        for (R, share) in around
            v += share * exp((a - R) / b)
        end
        abs(v - q) < abs(sum - charge) && ((sum, charge) = (v, Float64(q)))
    end
    sum, charge
end

function filled(s::Site)
    x = 0.0
    for q in s.species
        x += q.occupancy
    end
    x
end

"""
    valence_misfit(crystal)

How far the [`valences`](@ref) of the cations are from their charges: the root of the mean square, without hydrogen; `NaN` if there are none to compare. Good structures of minerals have about 0.1. More than 0.2 is a reason to look at the structure again, unless it has sites that are partly filled: there the atoms around a site are never all present at once, and the sums say little.
"""
function valence_misfit(c::AbstractCrystal)
    S = sites(c)
    total = 0.0
    n = 0
    for v in valences(c)
        main_species(S[v.site]).number == 1 && continue
        total += (v.sum - v.charge)^2
        n += 1
    end
    sqrt(total / n)
end
