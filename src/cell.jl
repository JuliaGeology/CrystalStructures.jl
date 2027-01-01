# The smallest cell of a crystal, and the one that shows its symmetry. Vectors of integers here count along the axes of a reduced cell.

# All translations that map the crystal onto itself, in fractional coordinates of its cell: as many as
# the cell holds primitive ones. Found from the atoms, not from the listed symmetry.
function translations(c::AbstractCrystal; tolerance=SAME_PLACE)
    S = sites(c)
    T = [zeros(SVector{3, Rational{Int}})]
    isempty(S) && return T
    alike = [count(q -> unlike(s, q) < 1e-3, S) for s in S]
    n, k = findmin(alike)          # the rarest kind of site leaves the least to try
    first = S[k]
    found = [zeros(SVector{3, Float64})]
    for s in S
        unlike(s, first) < 1e-3 || continue
        t = s.position - first.position
        norm(t - round.(t)) > 1e-9 || continue
        holds(c, SymOp(SMatrix{3, 3, Int, 9}(I), t); tolerance) && push!(found, t)
    end
    m = length(found)
    n % m == 0 || throw(ArgumentError(string("the translations of ", n, " like sites make no lattice")))
    for t in found[2:end]          # a group of m translations has steps of 1/m of the cell
        steps = round.(Int, m * t)
        norm(lattice(c) * (t - steps / m)) < tolerance || throw(ArgumentError("the translations of the sites make no lattice"))
        push!(T, mod.(steps, m) .// m)
    end
    T
end

# Three translations that make up all those of the crystal, as short as they can be, in the columns of
# a right-handed matrix (if the cell is so); and how many primitive cells the given one holds.
function reduced_axes(c::AbstractCrystal; tolerance=SAME_PLACE)
    A = lattice(c)
    T = translations(c; tolerance)
    m = length(T)
    len(v) = norm(A * v) / m          # vectors count in steps of 1/m of the cell
    B = SMatrix{3, 3, Int, 9}(m, 0, 0, 0, m, 0, 0, 0, m)
    for t in T
        B = joined(B, SVector{3, Int}(m * t))
    end
    B = reduced(len, B)
    # equally short ones are many in symmetric lattices: take them in a fixed order
    near = SVector{3, Int}[]
    for k in -2:2, j in -2:2, i in -2:2
        (i, j, k) == (0, 0, 0) || push!(near, B * SVector(i, j, k))
    end
    sort!(near; by=v -> (round(len(v); digits=6), -v[1], -v[2], -v[3]))
    size = abs(det3(B))
    for k in 1:length(near), j in 1:k-1, i in 1:j-1
        M = hcat(near[i], near[j], near[k])
        d = det3(M)
        abs(d) == size && return SMatrix{3, 3, Rational{Int}, 9}((sign(d) * M) .// m), m
    end
    SMatrix{3, 3, Rational{Int}, 9}(B .// m), m
end

# The columns of `B` made as short as they get by whole steps of each other: the shortest first, and
# each by those before it (Semaev 2001).
function reduced(len, B::SMatrix{3, 3, Int, 9})
    while true
        b = [B[:, 1], B[:, 2], B[:, 3]]
        sort!(b; by=len)
        u, v, w = b[1], b[2], b[3]
        before = len(v) + len(w)
        v = shortest(len, v, u, zero(u))
        w = shortest(len, w, u, v)
        B = hcat(u, v, w)
        len(v) + len(w) < before * (1 - 1e-9) || return B
    end
end

det3(M) = dot(M[:, 1], cross(M[:, 2], M[:, 3]))

# The basis of the lattice of the columns of `B` and the vector `t`, by Euclid's algorithm on one
# coordinate after the other.
function joined(B::SMatrix{3, 3, Int, 9}, t::SVector{3, Int})
    b = [B[:, 1], B[:, 2], B[:, 3], t]
    for k in 1:3, i in k+1:4
        while b[i][k] != 0
            rest = b[k] - fld(b[k][k], b[i][k]) * b[i]
            b[k] = b[i]
            b[i] = rest
        end
    end
    hcat(b[1], b[2], b[3])
end

# The shortest of `w` plus whole multiples of `u` and `v`, found in steps.
function shortest(len, w, u, v)
    while true
        best = w
        for j in -1:1, i in -1:1
            x = w + i * u + j * v
            len(x) < len(best) * (1 - 1e-9) && (best = x)
        end
        best == w && return w
        w = best
    end
end

"""
    primitive_axes(crystal)

Return the axes of the primitive cell in terms of those of the crystal, as the columns of a matrix of fractions: `crystal * primitive_axes(crystal)` is [`primitive`](@ref)`(crystal)`, and a plane with the indices `h` has the indices `primitive_axes(crystal)' * h` there (times a common factor).
"""
function primitive_axes(c::AbstractCrystal)
    P, m = reduced_axes(c)
    m == 1 ? SMatrix{3, 3, Rational{Int}, 9}(I) : P
end

"""
    primitive(crystal)

Return the same crystal with the smallest cell that repeats, its axes as short as they can be. A crystal whose cell is that small already is returned as it is. The translations are found from the atoms, so this works for structures without listed symmetry too, and undoes a supercell.
"""
function primitive(c::Crystal)
    P = primitive_axes(c)
    P == I ? c : c * P
end

# The order of the turn in a symmetry operation (a mirror counts as 2, as its normal is what matters
# here), the turn itself, the sum of its powers, and the shortest translation along its axis.
function turn(W::SMatrix{3, 3, Int, 9})
    R = det3(W) * W
    t = tr(R)
    n = t == 3 ? 1 : t == -1 ? 2 : t == 0 ? 3 : t == 1 ? 4 : 6
    S = zero(R)
    Q = R
    for _ in 1:n          # what is not along the axis adds up to nothing
        S += Q
        Q = Q * R
    end
    a = zero(SVector{3, Int})
    for k in 1:3
        iszero(a) && (a = S[:, k])
    end
    (; n, R, S, axis=div.(a, gcd(a[1], a[2], a[3])))
end
const Turn = @NamedTuple{n::Int, R::SMatrix{3, 3, Int, 9}, S::SMatrix{3, 3, Int, 9}, axis::SVector{3, Int}}

parallel(v, w) = iszero(cross(v, w))
across(t::Turn, v) = iszero(t.S * v)

# The conventional axes for each kind of symmetry, and whether the given ones `old` fit as they are (all but for the size of the cell). `small` are short translations, the shortest first.
# Cubic and orthorhombic: along three axes at right angles.
function along_three(axes, old)
    u, v, w = axes[1], axes[2], axes[3]
    fits = true
    for k in 1:3
        x = old[:, k]
        fits &= parallel(x, u) || parallel(x, v) || parallel(x, w)
    end
    hcat(u, v, w), fits
end
# Trigonal, hexagonal and tetragonal: c along the axis, a the shortest across it, and b that turned.
function along_main(t::Turn, old, small)
    a = small[findfirst(v -> across(t, v), small)]
    x, y, z = old[:, 1], old[:, 2], old[:, 3]
    fits = parallel(z, t.axis) && across(t, x) && (t.R * x == y || t.R * y == x)
    hcat(a, t.R * a, t.axis), fits
end
# Monoclinic: b along the axis, a and c the shortest across it, with an angle that is not acute (`G`
# has the products of the axes).
function along_two(t::Turn, old, small, G)
    V = filter(v -> across(t, v), small)
    a = V[1]
    c = V[findfirst(v -> !parallel(a, v), V)]
    fits = parallel(old[:, 2], t.axis) && across(t, old[:, 1]) && across(t, old[:, 3])
    hcat(a, t.axis, dot(a, G * c) > 1e-6 ? -c : c), fits
end
# Triclinic: the axes as they are, turned round so that all angles are acute or none is.
function along_none(G)
    acute = G[1, 2] * G[1, 3] * G[2, 3] > 1e-9
    for s in (SVector(1, 1, 1), SVector(1, -1, -1), SVector(-1, 1, -1), SVector(-1, -1, 1))
        g = (s[1] * s[2] * G[1, 2], s[1] * s[3] * G[1, 3], s[2] * s[3] * G[2, 3])
        all(q -> acute ? q > 0 : q < 1e-6, g) && return SMatrix{3, 3, Int, 9}(s[1], 0, 0, 0, s[2], 0, 0, 0, s[3])
    end
    SMatrix{3, 3, Int, 9}(I)
end

"""
    conventional_axes(crystal)

Return the axes of the conventional cell in terms of those of the crystal, as the columns of a matrix of fractions, see [`conventional`](@ref).
"""
function conventional_axes(c::AbstractCrystal)
    P, _ = reduced_axes(c)
    F = SMatrix{3, 3, Float64, 9}(P)
    B = inv(F)
    A = lattice(c) * F
    G = A' * A
    old = round.(Int, B)                         # the given axes
    whole = norm(B - old) < 1e-6
    # the shortest first; equally long ones as they come along the given axes
    function order(v)
        x = F * v
        (round(norm(A * v); digits=6), -round(abs(x[1]); digits=6), -round(abs(x[2]); digits=6), -x[1], -x[2], -x[3])
    end
    function forward(v)
        x = F * v
        k = abs(x[1]) > 1e-9 ? 1 : abs(x[2]) > 1e-9 ? 2 : 3
        x[k] < 0 ? -v : v
    end
    turns = Turn[]
    for op in symmetry(c)
        t = turn(round.(Int, B * op.rotation * F))
        push!(turns, (; t.n, t.R, t.S, axis=forward(t.axis)))
    end
    axes(n) = sort!(unique!([t.axis for t in turns if t.n == n]); by=order)
    two, three, four = axes(2), axes(3), axes(4)
    small = SVector{3, Int}[]
    for k in -4:4, j in -4:4, i in -4:4
        (i, j, k) == (0, 0, 0) || push!(small, SVector(i, j, k))
    end
    sort!(small; by=order)
    M, fits = if length(three) > 1
        along_three(length(four) == 3 ? four : two, old)
    elseif !isempty(three)
        along_main(turns[findfirst(t -> t.n == 3, turns)], old, small)
    elseif !isempty(four)
        along_main(turns[findfirst(t -> t.n == 4, turns)], old, small)
    elseif length(two) > 2
        along_three(two, old)
    elseif !isempty(two)
        along_two(turns[findfirst(t -> t.n == 2, turns)], old, small, G)
    else
        along_none(G), true
    end
    whole && fits && abs(det3(old)) == abs(det3(M)) && return SMatrix{3, 3, Rational{Int}, 9}(I)
    if det3(M) < 0          # make it right-handed
        main = length(three) == 1 || length(four) == 1
        M = main ? hcat(M[:, 1], M[:, 2], -M[:, 3]) : hcat(M[:, 1], -M[:, 2], M[:, 3])
    end
    P * M
end

"""
    conventional(crystal)

Return the same crystal with the cell whose axes follow its symmetry, as books and most files give it, also where that is two, three or four times the primitive one:

- cubic and orthorhombic: along the three axes at right angles (orthorhombic: the shortest first)
- tetragonal, trigonal and hexagonal: c along the main axis; rhombohedral crystals get the hexagonal cell
- monoclinic: b along the twofold axis or across the mirror, a and c as short as they can be, β not acute
- triclinic: the primitive cell with the shortest axes

A cell that fits already is returned as it is, other choices of a and c in a monoclinic crystal and the order of the axes in an orthorhombic one among them. So are primitive triclinic cells; but centred ones, which are usual for feldspars, become primitive. The origin stays where it was.

This goes by the *listed* [`symmetry`](@ref): without any, a crystal counts as triclinic. See [`find_symmetry`](@ref) for crystals that lack it.
"""
function conventional(c::Crystal)
    M = conventional_axes(c)
    M == I ? c : c * M
end
