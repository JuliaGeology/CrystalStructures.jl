# The table of space groups: their operations from Hall symbols, their names, and which one a crystal has

include_dependency(joinpath(dirname(@__DIR__), "data", "spacegroups.tsv"))
# The table in `data/spacegroups.tsv`, one line for each setting: number, choice, Hermann–Mauguin
# symbol and Hall symbol.
const SPACE_GROUPS = read(joinpath(dirname(@__DIR__), "data", "spacegroups.tsv"), String)

"""
    SpaceGroup(number)
    SpaceGroup(name)
    SpaceGroup(crystal)

One of the 230 space groups, in one of the settings in use: `number` in the International Tables, Hermann–Mauguin symbol `name`, `choice` of axes or origin where there are several, and [Hall symbol](https://cci.lbl.gov/sginfo/hall_symbols.html) `hall`. [`symmetry`](@ref)`(group)` gives its operations.

A number stands for the usual setting: b as the axis of monoclinic groups, the origin at a centre of symmetry, hexagonal axes for rhombohedral ones. A name such as `"P 21/c"`, `"P b n m"`, `"F d -3 m :1"` or `"R -3 c :H"` may be any of the 530 in the table, with or without blanks. One that does not say which of two origins or axes it means is an error.

For a crystal it is the group of the operations that the crystal lists, see [`find_symmetry`](@ref) for one that lists none: in the setting of its own axes, if the table has that, or else of the [`conventional`](@ref) ones. The origin of the crystal may be another.
"""
struct SpaceGroup
    number::Int
    choice::String
    name::String
    hall::String
end
Base.show(io::IO, g::SpaceGroup) = print(io, "SpaceGroup(", g.number, ", ", g.name, isempty(g.choice) ? "" : string(" :", g.choice), ")")

# The 530 settings of the space groups.
function settings()
    out = SpaceGroup[]
    for line in split_lines(SPACE_GROUPS)
        isempty(line) || startswith(line, '#') || push!(out, SpaceGroup(split_tabs(line)...))
    end
    out
end

function split_tabs(line::String)
    parts = String[]
    start = 1
    bytes = codeunits(line)
    for i in 1:length(bytes)+1
        i <= length(bytes) && bytes[i] != UInt8('\t') && continue
        push!(parts, String(bytes[start:i-1]))
        start = i + 1
    end
    number = tryparse(Int, parts[1])
    number === nothing ? 0 : number, parts[2], parts[3], parts[4]
end

function SpaceGroup(number::Integer)
    1 <= number <= 230 || throw(ArgumentError("the space groups have the numbers 1 to 230"))
    usual(settings(), number)
end

# The usual setting of a group: the first in the table, or that with the origin at a centre of
# symmetry.
function usual(table, number)
    first = table[findfirst(g -> g.number == number, table)]
    first.choice == "1" || return first
    k = findfirst(g -> g.number == number && g.choice == "2", table)
    k === nothing ? first : table[k]
end

SpaceGroup(name::AbstractString) = named_group(String(name), nothing)

# The group with a name. Of a rhombohedral one that does not tell its axes, these are `hexagonal` or
# not; `nothing` if that is not known either.
function named_group(name::String, hexagonal::Union{Bool, Nothing})
    symbol, choice = split_name(name)
    table = settings()
    found = SpaceGroup[]
    for (variant, glides) in ((v, e) for v in variants(symbol) for e in (false, true))
        for g in table
            same_symbol(plain(g.name), variant, glides) && (isempty(choice) || g.choice == choice || (choice in ("1", "2") && startswith(g.choice, choice))) && push!(found, g)
        end
        isempty(found) || break
    end
    if isempty(found)
        g = centred_triclinic(symbol)
        g === nothing && throw(ArgumentError(string("no space group with the name ", name)))
        return g
    end
    length(found) == 1 && return found[1]
    axes = glide_axes(symbol)          # C m m a and C m m b are both C m m e now, with other axes
    for g in found
        g.choice == string(startswith(g.choice, choice) ? choice : "", axes) && return g
    end
    if startswith(symbol, 'r') && hexagonal !== nothing
        want = hexagonal ? "H" : "R"
        return found[findfirst(g -> g.choice == want, found)]
    end
    throw(ArgumentError(string("the name ", name, " does not say which of these is meant: ", join([string(g.name, " :", g.choice) for g in found], ", "))))
end

# A name without blanks, underscores and capitals.
function plain(name::String)
    out = UInt8[]
    for b in codeunits(name)
        b in (UInt8(' '), UInt8('_'), UInt8('('), UInt8(')')) || push!(out, UInt8('A') <= b <= UInt8('Z') ? b + 0x20 : b)
    end
    String(out)
end

# The symbol in a name, and the choice after it: `F d -3 m :2`, or with the letters of other databases
# `F d -3 m Z` and `R 3 c H`.
function split_name(name::String)
    k = findfirst(':', name)
    k === nothing || return plain(name[1:prevind(name, k)]), String(strip(name[nextind(name, k):end]))
    words = split_words(name)
    if length(words) > 1
        last = words[end]
        last in ("H", "R") && return plain(join(words[1:end-1], ' ')), last
        last == "S" && return plain(join(words[1:end-1], ' ')), "1"
        last == "Z" && return plain(join(words[1:end-1], ' ')), "2"
    end
    plain(name), ""
end

# The ways a symbol may stand in the table: as it is, with the ones of a monoclinic group, and with
# the sign of a cubic one that old papers leave out.
function variants(symbol::String)
    out = [symbol]
    length(symbol) < 2 && return out
    push!(out, string(symbol[1], '1', symbol[2:end], '1'))
    k = findlast(==(UInt8('3')), codeunits(symbol))
    k === nothing || k == 1 || push!(out, string(symbol[1:k-1], '-', symbol[k:end]))
    out
end

# The choice of axes that the old symbols of the groups 67 and 68 tell and the new ones, with an `e`,
# do not; the usual one for all others (International Tables A, table 4.3.2.1 of the editions before
# 2002).
function glide_axes(symbol::String)
    symbol in ("cmmb", "cccb") && return "ba-c"
    symbol in ("abmm", "abaa") && return "cab"
    symbol in ("acmm", "acaa") && return "-cba"
    symbol in ("bmcm", "bbcb") && return "bca"
    symbol in ("bmam", "bbab") && return "a-cb"
    ""
end

# Whether two symbols are the same. With `glides`, an `e` in that of the table may be an `a`, `b` or
# `c` in the other, as it was before 1992: C m c a is now C m c e.
function same_symbol(inside::String, given::String, glides::Bool)
    glides || return inside == given
    length(inside) == length(given) || return false
    for (a, b) in zip(codeunits(inside), codeunits(given))
        a == b || (a == UInt8('e') && b in (UInt8('a'), UInt8('b'), UInt8('c'))) || return false
    end
    true
end

# P 1 and P -1 described in a cell that is centred, as is usual for feldspars. They are not in the
# table.
function centred_triclinic(symbol::String)
    length(symbol) >= 2 && symbol[1] in ('a', 'b', 'c', 'i', 'f') || return nothing
    letter = uppercase(symbol[1])
    symbol[2:end] == "1" && return SpaceGroup(1, "", string(letter, " 1"), string(letter, " 1"))
    symbol[2:end] == "-1" && return SpaceGroup(2, "", string(letter, " -1"), string('-', letter, " 1"))
    nothing
end

"""
    symmetry(group::SpaceGroup)

Return all operations of a space group.
"""
symmetry(g::SpaceGroup) = hall_operations(g.hall)

# Operations with their translations in 1/24 of the axes, so that all is done in whole numbers
struct WholeOp
    W::SMatrix{3, 3, Int, 9}
    t::SVector{3, Int}
end
Base.:*(a::WholeOp, b::WholeOp) = WholeOp(a.W * b.W, mod.(a.W * b.t + a.t, 24))

const TURN_Z = (;
    two=SMatrix{3, 3, Int, 9}(-1, 0, 0, 0, -1, 0, 0, 0, 1),
    three=SMatrix{3, 3, Int, 9}(0, 1, 0, -1, -1, 0, 0, 0, 1),
    four=SMatrix{3, 3, Int, 9}(0, 1, 0, -1, 0, 0, 0, 0, 1),
    six=SMatrix{3, 3, Int, 9}(1, 1, 0, -1, 0, 0, 0, 0, 1),
    minus=SMatrix{3, 3, Int, 9}(0, -1, 0, -1, 0, 0, 0, 0, -1),          # twofold about a - b
    plus=SMatrix{3, 3, Int, 9}(0, 1, 0, 1, 0, 0, 0, 0, -1),             # twofold about a + b
)
const CYCLE = SMatrix{3, 3, Int, 9}(0, 1, 0, 0, 0, 1, 1, 0, 0)          # x to y to z, the threefold about a + b + c

# The operation of a turn by 1/`n` about an axis, one of `x y z ' " *`; the last two diagonals are
# those across the `main` axis.
function turn_about(n::Int, axis::Char, main::Char)
    axis == '*' && return CYCLE
    W = axis == '\'' ? TURN_Z.minus : axis == '"' ? TURN_Z.plus : n == 2 ? TURN_Z.two : n == 3 ? TURN_Z.three : n == 4 ? TURN_Z.four : n == 6 ? TURN_Z.six : one(TURN_Z.two)
    along = axis in ('\'', '"') ? main : axis
    along == 'x' && return CYCLE * W * CYCLE'
    along == 'y' && return CYCLE' * W * CYCLE
    W
end

# The translations that centre a lattice, in 1/24.
function centring(letter::Char)
    letter == 'A' && return [SVector(0, 12, 12)]
    letter == 'B' && return [SVector(12, 0, 12)]
    letter == 'C' && return [SVector(12, 12, 0)]
    letter == 'I' && return [SVector(12, 12, 12)]
    letter == 'F' && return [SVector(0, 12, 12), SVector(12, 0, 12)]
    letter == 'R' && return [SVector(16, 8, 8)]
    letter == 'P' ? SVector{3, Int}[] : throw(ArgumentError(string("unknown lattice ", letter)))
end

# The translation that a letter of a Hall symbol stands for, in 1/24.
function letter_shift(c::Char)
    c == 'a' && return SVector(12, 0, 0)
    c == 'b' && return SVector(0, 12, 0)
    c == 'c' && return SVector(0, 0, 12)
    c == 'n' && return SVector(12, 12, 12)
    c == 'u' && return SVector(6, 0, 0)
    c == 'v' && return SVector(0, 6, 0)
    c == 'w' && return SVector(0, 0, 6)
    c == 'd' ? SVector(6, 6, 6) : throw(ArgumentError(string("unknown letter ", c, " in a Hall symbol")))
end

# The operations of a Hall symbol such as `-P 2ybc`: the lattice, with a minus sign if there is a
# centre at the origin, and up to four turns that make all others (S. R. Hall 1981, Acta Cryst.
# A37:517; International Tables B, section 1.4).
function hall_operations(hall::String)
    unit = one(SMatrix{3, 3, Int, 9})
    rest, moved = split_origin(hall)
    words = split_words(rest)
    length(words) > 1 || throw(ArgumentError(string("not a Hall symbol: ", hall)))
    makers = WholeOp[]
    startswith(words[1], '-') && push!(makers, WholeOp(-unit, zeros(SVector{3, Int})))
    for t in centring(words[1][end])
        push!(makers, WholeOp(unit, t))
    end
    main = 'z'
    before = 0
    for k in 2:length(words)
        op, before, main = hall_turn(words[k], k - 1, before, main)
        push!(makers, op)
    end
    ops = [WholeOp(unit, zeros(SVector{3, Int}))]
    known = Set(ops)
    k = 1
    while k <= length(ops)          # what is found is multiplied in turn, until nothing new comes
        for m in makers
            x = m * ops[k]
            x in known && continue
            push!(known, x)
            push!(ops, x)
        end
        k += 1
        length(ops) <= 192 || throw(ArgumentError(string("this Hall symbol makes no space group: ", hall)))
    end
    [SymOp(op.W, SVector{3, Float64}(mod.(op.t + moved - op.W * moved, 24)) / 24) for op in ops]
end

# A Hall symbol without the shift of the origin at its end, as in `P 61 2 (0 0 5)`, and that in 1/24.
function split_origin(hall::String)
    k = findfirst('(', hall)
    k === nothing && return hall, zeros(SVector{3, Int})
    shift = MVector(0, 0, 0)
    words = split_words(replace(hall[k+1:end], ')' => ' '))
    length(words) == 3 || throw(ArgumentError(string("not a Hall symbol: ", hall)))
    for i in 1:3
        x = tryparse(Int, words[i])
        x === nothing && throw(ArgumentError(string("not a Hall symbol: ", hall)))
        shift[i] = 2x          # they are given in 1/12
    end
    hall[1:k-1], SVector(shift)
end

# One turn of a Hall symbol, the `place`-th; what is not written follows from the turn `before` it.
function hall_turn(word::String, place::Int, before::Int, main::Char)
    letters = collect(word)
    improper = letters[1] == '-'
    improper && popfirst!(letters)
    n = letters[1] - '0'
    n in (1, 2, 3, 4, 6) || throw(ArgumentError(string("no turn in the part ", word, " of a Hall symbol")))
    axis = place == 1 ? 'z' : place == 2 && n == 2 ? (before in (3, 6) ? '\'' : 'x') : place == 3 && n == 3 ? '*' : 'z'
    t = zeros(SVector{3, Int})
    screw = 0
    for c in letters[2:end]
        if c in ('x', 'y', 'z', '\'', '"', '*')
            axis = c
        elseif c == '='
            axis = '"'
        elseif '1' <= c <= '5'
            screw = c - '0'
        else
            t += letter_shift(c)
        end
    end
    if screw > 0
        step = 24 * screw ÷ n
        t += axis == 'x' ? SVector(step, 0, 0) : axis == 'y' ? SVector(0, step, 0) : SVector(0, 0, step)
    end
    W = turn_about(n, axis, main)
    place == 1 && axis in ('x', 'y', 'z') && (main = axis)
    WholeOp(improper ? -W : W, mod.(t, 24)), n, main
end

# The axes of a primitive cell of a centred one, as columns.
function primitive_of(letter::Char)
    letter == 'A' && return SMatrix{3, 3, Float64, 9}(1, 0, 0, 0, 0.5, 0.5, 0, -0.5, 0.5)
    letter == 'B' && return SMatrix{3, 3, Float64, 9}(0.5, 0, 0.5, 0, 1, 0, -0.5, 0, 0.5)
    letter == 'C' && return SMatrix{3, 3, Float64, 9}(0.5, 0.5, 0, -0.5, 0.5, 0, 0, 0, 1)
    letter == 'I' && return SMatrix{3, 3, Float64, 9}(-0.5, 0.5, 0.5, 0.5, -0.5, 0.5, 0.5, 0.5, -0.5)
    letter == 'F' && return SMatrix{3, 3, Float64, 9}(0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0)
    letter == 'R' && return SMatrix{3, 3, Float64, 9}(2 / 3, 1 / 3, 1 / 3, -1 / 3, 1 / 3, 1 / 3, -1 / 3, -2 / 3, 1 / 3)
    SMatrix{3, 3, Float64, 9}(1, 0, 0, 0, 1, 0, 0, 0, 1)
end

function SpaceGroup(crystal::Crystal)
    c = right_handed(crystal)          # a screw seen along left-handed axes turns the other way
    table = settings()
    g = matching(table, c)
    g === nothing || return g
    p = conventional(c)
    # other axes that the lattice allows as well: a rhombohedral one turned round, a cubic one by a quarter
    for M in ([1 0 0; 0 1 0; 0 0 1], [-1 0 0; 0 -1 0; 0 0 1], [0 -1 0; 1 0 0; 0 0 1])
        g = matching(table, p * M)
        g === nothing || return g
    end
    throw(ArgumentError(string("the symmetry operations of ", c.name, " make no space group: are all of them listed?")))
end

SpaceGroup(t::Tiling) = SpaceGroup(Crystal(t))

# The setting that has the operations of a crystal as they are, but for the origin; one with the same
# origin if there is, or else the usual one.
function matching(table, c::Crystal)
    turns = Set([op.rotation for op in c.symmetry])
    centred = Set([round.(Int, 24op.translation) for op in c.symmetry if op.rotation == I])
    found = SpaceGroup[]
    for g in table
        ops = symmetry(g)
        length(ops) == length(c.symmetry) || continue
        all(op -> op.rotation in turns, ops) || continue
        all(op -> op.rotation != I || round.(Int, 24op.translation) in centred, ops) || continue
        s = origin(c, ops, g)
        s === nothing && continue
        norm(s) < 1e-3 && return g
        push!(found, g)
    end
    isempty(found) && return nothing
    best = usual(table, found[1].number)
    best in found ? best : found[1]
end

# Where the origin of the operations `ops` of a group lies in a crystal that has the same turns, in
# fractional coordinates; `nothing` if the translations do not fit wherever it is.
function origin(c::Crystal, ops, g::SpaceGroup)
    # x -> W x + t about an origin at s is x -> W x + t + s - W s: solve (1 - W) s = difference, up to whole cells, along primitive axes
    letter = g.hall[1] == '-' ? g.hall[2] : g.hall[1]
    P = primitive_of(letter)
    B = inv(P)
    rows = SVector{3, Int}[]
    right = Float64[]
    seen = Set{SMatrix{3, 3, Int, 9}}()
    for op in c.symmetry
        op.rotation in seen && continue
        push!(seen, op.rotation)
        other = ops[findfirst(o -> o.rotation == op.rotation, ops)]
        W = round.(Int, B * op.rotation * P)
        d = B * (op.translation - other.translation)
        D = one(W) - W
        for k in 1:3
            push!(rows, D[k, :])
            push!(right, d[k])
        end
    end
    s = solve_whole(rows, right)
    s === nothing && return nothing
    s = P * s
    for op in ops
        t = op.translation + s - op.rotation * s
        any(o -> o.rotation == op.rotation && periodic_distance(c.lattice, o.translation, t) < SAME_PLACE, c.symmetry) || return nothing
    end
    s
end

# A solution of a set of equations with whole coefficients that have to hold only up to whole numbers,
# or `nothing`: the coefficients are made diagonal by whole steps from the left and the right (Smith's
# normal form).
function solve_whole(rows::Vector{SVector{3, Int}}, right::Vector{Float64})
    M = [r[k] for r in rows, k in 1:3]
    d = copy(right)
    V = [1 0 0; 0 1 0; 0 0 1]
    s = zeros(3)
    for k in 1:3
        while true
            pivot = smallest(M, k)
            pivot === nothing && break
            i, j = pivot
            for l in 1:3
                M[i, l], M[k, l] = M[k, l], M[i, l]
            end
            d[i], d[k] = d[k], d[i]
            for l in axes(M, 1)
                M[l, j], M[l, k] = M[l, k], M[l, j]
            end
            for l in 1:3
                V[l, j], V[l, k] = V[l, k], V[l, j]
            end
            clear = true
            for l in k+1:size(M, 1)
                q = fld(M[l, k], M[k, k])
                for n in 1:3
                    M[l, n] -= q * M[k, n]
                end
                d[l] -= q * d[k]
                clear &= M[l, k] == 0
            end
            for l in k+1:3
                q = fld(M[k, l], M[k, k])
                for n in axes(M, 1)
                    M[n, l] -= q * M[n, k]
                end
                for n in 1:3
                    V[n, l] -= q * V[n, k]
                end
                clear &= M[k, l] == 0
            end
            clear && break
        end
        M[k, k] == 0 || (s[k] = (d[k] - round(d[k])) / M[k, k])
    end
    for i in eachindex(d)
        (i <= 3 && M[i, i] != 0) || abs(d[i] - round(d[i])) < 0.02 || return nothing
    end
    SVector{3, Float64}(V * s)
end

# Where the smallest number other than zero is among the rows and columns from the `k`-th on.
function smallest(M, k)
    best = nothing
    for j in k:3, i in k:size(M, 1)
        M[i, j] == 0 && continue
        (best === nothing || abs(M[i, j]) < abs(M[best[1], best[2]])) && (best = (i, j))
    end
    best
end

# The operations of the space group that a CIF names but does not list: by its Hall symbol, its
# Hermann–Mauguin symbol or its number.
function named_symmetry(b::CIFBlock, A)
    hall = firstof(b, ("_space_group_name_hall", "_symmetry_space_group_name_hall"))
    # Hall symbols with another choice of axes, such as `-P 1 (1/2*x+1/2*y,1/2*x-1/2*y,-z)`, are not read: the other name has to do
    isempty(hall) || isunknown(hall[1]) || occursin('x', split(hall[1], '('; limit=2)[end]) && occursin(',', hall[1]) || return hall_operations(hall[1])
    name = firstof(b, ("_space_group_name_h-m_alt", "_space_group_name_h-m_full", "_symmetry_space_group_name_h-m"))
    lengths = (norm(A[:, 1]), norm(A[:, 2]), norm(A[:, 3]))
    hexagonal = abs(dot(A[:, 1], A[:, 2]) / (lengths[1] * lengths[2]) + 0.5) < 1e-3
    isempty(name) || isunknown(name[1]) || return symmetry(named_group(name[1], hexagonal))
    number = firstof(b, ("_space_group_it_number", "_symmetry_int_tables_number"))
    isempty(number) || isunknown(number[1]) || tryparse(Int, number[1]) === nothing || return only_setting(parse(Int, number[1]))
    throw(ArgumentError("the file has neither symmetry operations nor the name of a space group"))
end

# The operations of the group with a number, if there is only one way to set it up.
function only_setting(number::Int)
    found = filter(g -> g.number == number, settings())
    length(found) == 1 || throw(ArgumentError(string("the file gives only the number of its space group, ", number, ", which has several settings")))
    symmetry(found[1])
end
