# Crystallographic Information Files (CIF 1.1: Hall, Allen & Brown 1991, Acta Cryst. A47:655; syntax at www.iucr.org/resources/cif).
# Written over bytes, without regular expressions, so that it compiles into small programs.

"""
    CIFBlock

A data block of a CIF: its name, and the values of each item by the item's name (lower case, with its underscore). A single item has one value, a column of a loop one for each row. All values are text.
"""
struct CIFBlock
    name::String
    items::Dict{String, Vector{String}}
end
Base.haskey(b::CIFBlock, item) = haskey(b.items, item)
Base.keys(b::CIFBlock) = keys(b.items)
function Base.getindex(b::CIFBlock, item)
    haskey(b.items, item) || throw(ArgumentError(string("the file has no ", item)))
    b.items[item]
end

# A word of a CIF; one that was quoted is always a value, never a name or a keyword.
struct Token
    text::String
    quoted::Bool
end

isnewline(b) = b == UInt8('\n') || b == UInt8('\r')
isblank(b) = b == UInt8(' ') || b == UInt8('\t') || isnewline(b)

function tokenize(text::String)
    bytes = Vector{UInt8}(codeunits(text))
    n = length(bytes)
    tokens = Token[]
    i = n >= 3 && bytes[1] == 0xef && bytes[2] == 0xbb && bytes[3] == 0xbf ? 4 : 1        # after a byte-order mark
    first = i
    while i <= n
        b = bytes[i]
        if isblank(b)
            i += 1
        elseif b == UInt8('#')
            while i <= n && !isnewline(bytes[i])
                i += 1
            end
        elseif b == UInt8(';') && (i == first || isnewline(bytes[i - 1]))                 # text up to the next line that starts with a semicolon
            j = i + 1
            while j <= n && !(bytes[j] == UInt8(';') && isnewline(bytes[j - 1]))
                j += 1
            end
            j <= n || throw(ArgumentError("a text that starts with a semicolon does not end"))
            stop = j - 1
            stop > i && bytes[stop] == UInt8('\n') && (stop -= 1)
            stop > i && bytes[stop] == UInt8('\r') && (stop -= 1)
            push!(tokens, Token(String(bytes[i+1:stop]), true))
            i = j + 1
        elseif b == UInt8('\'') || b == UInt8('"')                                      # up to the same quote with a blank after it
            j = i + 1
            while j <= n && !isnewline(bytes[j]) && !(bytes[j] == b && (j == n || isblank(bytes[j + 1])))
                j += 1
            end
            j <= n && bytes[j] == b || throw(ArgumentError("a quote is not closed on its line"))
            push!(tokens, Token(String(bytes[i+1:j-1]), true))
            i = j + 1
        else
            j = i
            while j < n && !isblank(bytes[j + 1])
                j += 1
            end
            push!(tokens, Token(String(bytes[i:j]), false))
            i = j + 1
        end
    end
    tokens
end

isname(t::Token) = !t.quoted && startswith(t.text, '_')
iskeyword(t::Token, word) = !t.quoted && lowercase(t.text) == word
startsword(t::Token, word) = !t.quoted && startswith(lowercase(t.text), word)
isvalue(t::Token) = t.quoted || !(isname(t) || iskeyword(t, "loop_") || startsword(t, "data_") || startsword(t, "save_"))

"""
    parse_cif(text) -> Vector{CIFBlock}

Read the data blocks in the text of a CIF. Save frames, which only dictionaries have, are left out.
"""
function parse_cif(text::String)
    tokens = tokenize(text)
    blocks = CIFBlock[]
    i = 1
    n = length(tokens)
    inframe = false
    startswith(text, "#\\#CIF_2") && throw(ArgumentError("version 2 of CIF is not supported"))
    while i <= n
        t = tokens[i]
        if startsword(t, "data_")
            push!(blocks, CIFBlock(String(codeunits(t.text)[6:end]), Dict{String, Vector{String}}()))
            i += 1
        elseif startsword(t, "save_")
            inframe = ncodeunits(t.text) > 5
            i += 1
        elseif isempty(blocks)
            throw(ArgumentError("not a CIF: something comes before the first data block"))
        elseif iskeyword(t, "loop_")
            i += 1
            names = String[]
            while i <= n && isname(tokens[i])
                push!(names, lowercase(tokens[i].text))
                i += 1
            end
            columns = [String[] for _ in names]
            k = 0
            isempty(names) && throw(ArgumentError("a loop without names"))
            while i <= n && isvalue(tokens[i])
                push!(columns[k % length(names) + 1], tokens[i].text)
                k += 1
                i += 1
            end
            k % length(names) == 0 || throw(ArgumentError(string("the loop of ", names[1], " is incomplete")))
            inframe || for (name, column) in zip(names, columns)
                blocks[end].items[name] = column
            end
        elseif isname(t)
            i < n && isvalue(tokens[i + 1]) || throw(ArgumentError(string(t.text, " has no value")))
            inframe || (blocks[end].items[lowercase(t.text)] = [tokens[i + 1].text])
            i += 2
        else
            throw(ArgumentError(string("a value without a name: ", t.text)))
        end
    end
    blocks
end

"""
    read_cif(path) -> Vector{CIFBlock}

Read the data blocks of a CIF. See [`parse_cif`](@ref) for its text.
"""
read_cif(path::String) = parse_cif(read(path, String))

# Whether a value is one of the two CIF has for `not known` and `does not apply`.
isunknown(s) = s == "?" || s == "."

# A number of a CIF, without the uncertainty in parentheses: `5.6401(2)` is 5.6401. `NaN` if it is
# none.
function maybe_number(s::String)
    k = findfirst('(', s)
    x = tryparse(Float64, k === nothing ? s : s[1:prevind(s, k)])
    x === nothing ? NaN : x
end
function cif_number(s::String)
    x = maybe_number(s)
    isnan(x) ? throw(ArgumentError(string("not a number: ", s))) : x
end

# The nearest multiple of 1/24 if it is within rounding of a file (0.3333): the translations of all
# space groups are such multiples.
function tidy(x)
    y = round(24x) / 24
    abs(x - y) < 1e-3 ? y : x
end

"""
    SymOp(text)

Read a symmetry operation from its form in a CIF, such as `1/2+x,-y,z` or `x,2x-y,z`.

# Examples

```jldoctest
julia> SymOp("-x,-y,z+1/2")^2 == SymOp("x,y,z+1")
true
```
"""
function SymOp(s::String)
    W = zeros(MMatrix{3, 3, Int, 9})
    w = zeros(MVector{3, Float64})
    bad() = throw(ArgumentError(string("not a symmetry operation: ", s)))
    bytes = codeunits(s)
    n = length(bytes)
    row = 1
    sgn = 1          # of the next term; 0 after one, until there is a sign
    i = 1
    while i <= n
        b = bytes[i]
        if isblank(b)
            i += 1
            continue
        elseif b == UInt8(',')
            row += 1
            row <= 3 || bad()
            sgn = 1
            i += 1
            continue
        elseif b == UInt8('+') || b == UInt8('-')
            sgn = b == UInt8('-') ? -1 : 1
            i += 1
            continue
        end
        # a number, a letter, or a number of times a letter
        sgn == 0 && bad()
        start = i
        x, i, whole = read_fraction(bytes, i)
        isnan(x) && bad()
        times = i <= n && bytes[i] == UInt8('*')
        i += times
        column = i <= n ? Int(bytes[i] | 0x20) - Int(UInt8('x')) + 1 : 0
        if 1 <= column <= 3
            whole || bad()
            W[row, column] += sgn * round(Int, x)
            i += 1
        elseif times || i == start
            bad()
        else
            w[row] += sgn * x
        end
        sgn = 0
    end
    row == 3 && abs(det3(W)) == 1 || bad()
    SymOp(SMatrix{3, 3, Int, 9}(W), SVector{3, Float64}(tidy(w[1]), tidy(w[2]), tidy(w[3])))
end

# The number at the byte `i`, such as `0.5`, `1/2` or `2`, the place after it, and whether it is a
# whole one: 1 if there is none, `NaN` if it cannot be read.
function read_fraction(bytes, i)
    above, j = read_decimal(bytes, i)
    j == i && return 1.0, i, true
    j <= length(bytes) && bytes[j] == UInt8('/') || return above, j, isinteger(above)
    below, k = read_decimal(bytes, j + 1)
    below > 0 ? above / below : NaN, k, false
end

# The number without a sign at the byte `i`, and the place after it, which is `i` if there is none.
function read_decimal(bytes, i)
    x = 0.0
    scale = 1.0
    point = false
    while i <= length(bytes)
        b = bytes[i]
        if UInt8('0') <= b <= UInt8('9')
            x = 10x + (b - UInt8('0'))
            point && (scale *= 10)
        elseif b == UInt8('.') && !point
            point = true
        else
            break
        end
        i += 1
    end
    x / scale, i
end

# The atomic number of the element that a label or a type symbol of a CIF starts with: Si for `Si4+`
# and `Silo`, O for `OA1`, `Wat` (water) and `OH`.
#
# In a label the second letter counts only in lower case, since `CA1` may be the first of the carbons
# A.
function element_of(label::String)
    startswith(label, "Wat") && return 8
    b = codeunits(label)
    letter(k) = k <= length(b) && UInt8('a') <= (b[k] | 0x20) <= UInt8('z')
    letter(1) || throw(ArgumentError(string("no element in the label ", label)))
    one = String([b[1] & 0xdf])
    if letter(2) && b[2] >= UInt8('a')
        z = find_element(string(one, Char(b[2])))
        z == 0 || return z
    end
    one == "D" && return 1
    z = find_element(one)
    z == 0 ? throw(ArgumentError(string("no element in the label ", label))) : z
end

# Sites closer than this (Å) are one: the coordinates of a file are rounded.
const SAME_PLACE = 0.05

# The values of the first of these items that the block has, or an empty vector.
function firstof(b::CIFBlock, names)
    for n in names
        haskey(b, n) && return b[n]
    end
    String[]
end

# What a file that does not say otherwise was measured at
const ROOM_TEMPERATURE = 293.15   # K
const AIR_PRESSURE = 1e5          # Pa

# The first number that one of these items has, or `default` if none has one.
function condition(b::CIFBlock, names, default)
    for n in names
        haskey(b, n) && !isempty(b[n]) || continue
        x = maybe_number(b[n][1])
        isnan(x) || return x
    end
    default
end

# How far the atom in the row `i` strays, in fractional coordinates of the lattice `A`; zero if the
# file does not say.
function stray(b::CIFBlock, A, i)
    label = b[haskey(b, "_atom_site_label") ? "_atom_site_label" : "_atom_site_type_symbol"][i]
    rows = firstof(b, ("_atom_site_aniso_label",))
    k = findfirst(==(label), rows)
    X = zeros(SMatrix{3, 3, Float64, 9})
    k === nothing || (X = tensor(b, A, k))
    iszero(X) || ispositive(X) && return X
    one = mean_square(b, i)
    one > 0 && return one * inv(A' * A)          # the same in all directions
    # no atom moves less than not at all: of an impossible tensor only the mean is left
    mean = tr(A * X * A') / 3
    mean > 0 ? mean * inv(A' * A) : zero(X)
end

# U (Å²) of the atom in the row `i`, or zero.
function mean_square(b::CIFBlock, i)
    for (item, unit) in (("_atom_site_u_iso_or_equiv", 1.0), ("_atom_site_b_iso_or_equiv", 1 / 8π^2))
        haskey(b, item) || continue
        U = unit * maybe_number(b[item][i])
        isnan(U) || return U
    end
    0.0
end

# The tensor in the row `k` of those of a file, whose axes are the reciprocal ones made one long.
function tensor(b::CIFBlock, A, k)
    R = inv(A)
    n = SVector(norm(R[1, :]), norm(R[2, :]), norm(R[3, :]))
    for (item, unit) in (("_atom_site_aniso_u_", 1.0), ("_atom_site_aniso_b_", 1 / 8π^2))
        haskey(b, string(item, "11")) || continue
        part(ij) = unit * maybe_number(b[string(item, ij)][k])
        xx, yy, zz, xy, xz, yz = part("11"), part("22"), part("33"), part("12"), part("13"), part("23")
        U = SMatrix{3, 3, Float64, 9}(xx, xy, xz, xy, yy, yz, xz, yz, zz)
        any(isnan, U) || return U .* (n * n')
    end
    zeros(SMatrix{3, 3, Float64, 9})
end

# A site with one more species, whose atoms stray by `V`: the mean over all atoms there for which it
# is known.
function with(site::Site, s::Species, V)
    X = site.displacement
    if iszero(X)
        X = V
    elseif !iszero(V)
        n = sum(q -> q.occupancy, site.species)
        X = (n * X + s.occupancy * V) / (n + s.occupancy)
    end
    Site(site.position, push!(site.species, s), X)
end

# Whether a symmetric matrix gives every direction more than nothing.
ispositive(X) = X[1, 1] > 0 && X[1, 1] * X[2, 2] > X[1, 2]^2 && det(X) > 0

"""
    Crystal(block::CIFBlock)

Make the crystal in a data block of a CIF: all sites of its cell, made from those listed by the symmetry operations of the file. Atoms listed at one place become one site with several species.

How far the atoms stray from their places is read as well (U or B, along each direction or the mean of all), and made to fit the symmetry of each site. A published tensor that would be negative along some direction, which cannot be, is replaced by the mean that the file lists for the atom, or by its own.

If the file lists no symmetry operations they are those of the space group it names, see [`SpaceGroup`](@ref).
"""
function Crystal(b::CIFBlock)
    number(item) = cif_number(b[item][1])
    A = lattice_matrix(number("_cell_length_a"), number("_cell_length_b"), number("_cell_length_c"), number("_cell_angle_alpha"), number("_cell_angle_beta"), number("_cell_angle_gamma"))
    symmetry = [SymOp(s) for s in firstof(b, ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"))]
    isempty(symmetry) && (symmetry = named_symmetry(b, A))
    labels = firstof(b, ("_atom_site_label",))
    symbols = firstof(b, ("_atom_site_type_symbol",))
    isempty(labels) && (labels = symbols)
    isempty(labels) && throw(ArgumentError("the file has no atoms"))
    occupancy = firstof(b, ("_atom_site_occupancy",))
    flag = firstof(b, ("_atom_site_calc_flag",))
    X, Y, Z = b["_atom_site_fract_x"], b["_atom_site_fract_y"], b["_atom_site_fract_z"]
    sites = Site[]
    for i in eachindex(labels)
        !isempty(flag) && flag[i] == "dum" && continue                  # a dummy, not an atom
        (isunknown(X[i]) || isunknown(Y[i]) || isunknown(Z[i])) && throw(ArgumentError(string("no coordinates for the atom ", labels[i])))
        x = SVector{3, Float64}(cif_number(X[i]), cif_number(Y[i]), cif_number(Z[i]))
        z = element_of(isempty(symbols) || isunknown(symbols[i]) ? labels[i] : symbols[i])
        s = Species(z, isempty(occupancy) || isunknown(occupancy[i]) ? 1.0 : cif_number(occupancy[i]))
        add_images!(sites, A, symmetry, Site(x, [s], stray(b, A, i)))
    end
    for s in sites
        filled(s) < 1.05 || throw(ArgumentError("a site holds more than one atom"))
    end
    name = firstof(b, ("_chemical_name_mineral", "_chemical_name_common", "_chemical_name_systematic"))
    paper = firstof(b, ("_journal_paper_doi", "_citation_doi"))
    Crystal(
        isempty(name) || isunknown(name[1]) ? b.name : name[1], A, sites, symmetry;
        reference=citation(b),
        doi=isempty(paper) || isunknown(paper[1]) ? "" : paper[1],
        temperature=condition(b, ("_diffrn_ambient_temperature", "_cell_measurement_temperature"), ROOM_TEMPERATURE),
        pressure=condition(b, ("_diffrn_ambient_pressure", "_cell_measurement_pressure"), AIR_PRESSURE / 1000) * 1000,          # from kPa
    )
end

# Add what the operations make of one listed site, each place once; an atom on a place that is there
# already shares it.
function add_images!(sites::Vector{Site}, A, symmetry, site::Site)
    images = SVector{3, Float64}[]
    strays = SMatrix{3, 3, Float64, 9}[]
    for op in symmetry
        y = mod.(op(site.position), 1.0)
        turned = op.rotation * site.displacement * op.rotation'
        k = place_of(A, y, images)
        if k == 0
            push!(images, y)
            push!(strays, turned)
        else
            strays[k] += turned
        end
    end
    share = length(images) / length(symmetry)
    for (y, U) in zip(images, strays)
        V = U * share          # the mean over the operations that end here
        k = place_of(A, y, sites)
        k == 0 ? push!(sites, Site(y, copy(site.species), V)) : (sites[k] = with(sites[k], site.species[1], V))
    end
end

# The number of the first of these places that is the same as `x`, or 0.
function place_of(A, x, places)
    for (k, y) in enumerate(places)
        periodic_distance(A, x, place(y)) < SAME_PLACE && return k
    end
    0
end
place(x::SVector{3, Float64}) = x
place(s::Site) = s.position

# The paper of a data block as text: authors (year) title. Journal volume, pages.
function citation(b::CIFBlock)
    function one(item)
        v = firstof(b, (item,))
        isempty(v) || isunknown(v[1]) ? "" : join(split_words(v[1]), ' ')
    end
    authors = firstof(b, ("_publ_author_name", "_citation_author_name"))
    journal = one("_journal_name_full")
    year = one("_journal_year")
    isempty(authors) && isempty(journal) && return one("_publ_section_references")
    out = join(authors, "; ")
    isempty(year) || (out = string(out, " (", year, ")"))
    title = one("_publ_section_title")
    isempty(title) || (out = string(out, ' ', title, '.'))
    isempty(journal) || (out = string(out, ' ', journal))
    volume = one("_journal_volume")
    isempty(volume) || (out = string(out, ' ', volume))
    first = one("_journal_page_first")
    last = one("_journal_page_last")
    isempty(first) || (out = string(out, ", ", first, isempty(last) ? "" : string("-", last)))
    out
end

# A text of a CIF between semicolons at the start of a line.
print_text(io, item, text) = print(io, item, "\n;\n", replace(text, "\n;" => "\n ;"), "\n;\n")

# A symmetry operation as a CIF has it, such as `-x,y+1/2,z`.
function triplet(op::SymOp)
    out = ""
    for i in 1:3
        part = ""
        for j in 1:3
            w = op.rotation[i, j]
            w == 0 && continue
            part = string(part, w < 0 ? "-" : isempty(part) ? "" : "+", abs(w) == 1 ? "" : string(abs(w)), "xyz"[j])
        end
        t = op.translation[i]
        size = fraction(abs(t))
        size == "0" || (part = string(part, t < 0 ? "-" : "+", size))
        out = i == 1 ? part : string(out, ",", part)
    end
    out
end

# A number that is not negative, in 24ths if it is some of them, or else with nine decimals.
function fraction(t)
    n = round(Int, 24t)
    if abs(24t - n) < 1e-6
        g = gcd(n, 24)
        return g == 24 ? string(n ÷ 24) : string(n ÷ g, "/", 24 ÷ g)
    end
    whole, rest = divrem(round(Int, 1e9 * t), 10^9)
    string(whole, ".", lpad(string(rest), 9, '0'))
end
Base.print(io::IO, op::SymOp) = print(io, triplet(op))
Base.show(io::IO, op::SymOp) = print(io, "SymOp(\"", triplet(op), "\")")

"""
    orbits(crystal) -> Vector{Vector{Int}}

Sort the sites into sets that symmetry makes equal: `sites(crystal)[orbit[1]]` is one site of each set, and `length(orbit)` how many of them a cell has (the multiplicity in papers).
"""
function orbits(c::AbstractCrystal)
    S = sites(c)
    out = Vector{Int}[]
    for i in eachindex(S)
        k = findfirst(orbit -> reaches(c, S[orbit[1]], S[i]), out)
        k === nothing ? push!(out, [i]) : push!(out[k], i)
    end
    out
end

# Whether an operation brings one site onto another.
reaches(c::AbstractCrystal, a::Site, b::Site) = any(op -> periodic_distance(lattice(c), op(a.position), b.position) < SAME_PLACE, symmetry(c))

# The name of the space group, if the operations are those of one of its settings; only its number if
# the origin is another one than the name implies.
function print_group(io::IO, c::Crystal)
    g = matching(settings(), c)
    if g === nothing
        # a centred triclinic cell, as of a feldspar, is not among the settings
        all(op -> op.rotation == I || op.rotation == -I, c.symmetry) || return
        print(io, "_space_group_IT_number ", any(op -> op.rotation == -I, c.symmetry) ? 2 : 1, '\n')
        return
    end
    print(io, "_space_group_IT_number ", g.number, '\n')
    all(op -> any(o -> o.rotation == op.rotation && periodic_distance(c.lattice, o.translation, op.translation) < SAME_PLACE, c.symmetry), symmetry(g)) || return
    print(io, "_space_group_name_H-M_alt '", g.name)
    isempty(g.choice) || g.choice[1] in ('1', '2', 'H', 'R') && print(io, " :", g.choice[1])
    print(io, "'\n_space_group_name_Hall '", g.hall, "'\n")
end

function write_crystal(io::IO, crystal::Crystal, ::CIF)
    c = right_handed(crystal)          # lengths and angles do not tell the hand of the axes
    a, b, d, α, β, γ = cell_parameters(c)
    number(x) = string(round(x; digits=6))
    print(io, "data_", filter(!isspace, c.name), "\n_chemical_name_mineral '", filter(x -> x != '\'' && x != '\n' && x != '\r', c.name), "'\n")
    isempty(reference(c)) || print_text(io, "_publ_section_references", reference(c))
    isempty(doi(c)) || print(io, "_journal_paper_doi ", filter(!isspace, doi(c)), '\n')
    for (item, x) in (("_cell_length_a", a), ("_cell_length_b", b), ("_cell_length_c", d), ("_cell_angle_alpha", α), ("_cell_angle_beta", β), ("_cell_angle_gamma", γ))
        print(io, item, ' ', number(x), '\n')
    end
    isnan(c.temperature) || print(io, "_diffrn_ambient_temperature ", c.temperature, '\n')
    isnan(c.pressure) || print(io, "_diffrn_ambient_pressure ", number(c.pressure / 1000), '\n')          # kPa
    print_group(io, c)
    print(io, "loop_\n_space_group_symop_operation_xyz\n")
    for op in symmetry(c)
        print(io, '\'', op, "'\n")
    end
    print(io, "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n")
    first = [c.sites[orbit[1]] for orbit in orbits(c)]
    known = any(s -> !iszero(s.displacement), first)
    known && print(io, "_atom_site_U_iso_or_equiv\n")
    n = 0
    for s in first, q in s.species
        n += 1
        print(io, symbol(q), n, ' ', symbol(q))
        for y in s.position
            print(io, ' ', number(y))
        end
        print(io, ' ', number(q.occupancy))
        known && print(io, ' ', iszero(s.displacement) ? "?" : number(tr(c.lattice * s.displacement * c.lattice') / 3))
        print(io, '\n')
    end
    known && print_tensors(io, c, first)
end

# The tensors of the sites that do not stray by the same in all directions, along the reciprocal axes
# made one long as CIF has them.
function print_tensors(io::IO, c::Crystal, first::Vector{Site})
    R = inv(c.lattice)
    G = R * R'
    head = false
    n = 0
    for s in first
        U = s.displacement
        mean = tr(c.lattice * U * c.lattice') / 3
        even = norm(U - mean * G) < 1e-4 * norm(U)
        for q in s.species
            n += 1
            (even || iszero(U)) && continue
            head || print(io, "loop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n_atom_site_aniso_U_33\n_atom_site_aniso_U_12\n_atom_site_aniso_U_13\n_atom_site_aniso_U_23\n")
            head = true
            print(io, symbol(q), n)
            for (i, j) in ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))
                print(io, ' ', round(U[i, j] / sqrt(G[i, i] * G[j, j]); digits=6))
            end
            print(io, '\n')
        end
    end
end
