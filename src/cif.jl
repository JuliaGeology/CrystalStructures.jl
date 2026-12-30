# Crystallographic Information Files (CIF 1.1: Hall, Allen & Brown 1991, Acta Cryst. A47:655; syntax at www.iucr.org/resources/cif).
# Written over bytes, without regular expressions, so that it compiles into small programs.

"""
    CIFBlock

A data block of a CIF: its name, and the values of each item by the item's name (lower case, with its underscore). A single item has one value, a column of a loop one for each row. All values are text.
"""
struct CIFBlock
    name::String
    items::Dict{String,Vector{String}}
end
Base.haskey(b::CIFBlock, item) = haskey(b.items, item)
Base.keys(b::CIFBlock) = keys(b.items)
function Base.getindex(b::CIFBlock, item)
    haskey(b.items, item) || throw(ArgumentError(string("the file has no ", item)))
    b.items[item]
end

"A word of a CIF; one that was quoted is always a value, never a name or a keyword."
struct Token
    text::String
    quoted::Bool
end

isnewline(b) = b == UInt8('\n') || b == UInt8('\r')
isblank(b) = b == UInt8(' ') || b == UInt8('\t') || isnewline(b)

function tokenize(text::String)
    bytes = Vector{UInt8}(codeunits(text)); n = length(bytes); tokens = Token[]
    i = n >= 3 && bytes[1] == 0xef && bytes[2] == 0xbb && bytes[3] == 0xbf ? 4 : 1        # after a byte-order mark
    first = i
    while i <= n
        b = bytes[i]
        if isblank(b)
            i += 1
        elseif b == UInt8('#')
            while i <= n && !isnewline(bytes[i]); i += 1; end
        elseif b == UInt8(';') && (i == first || isnewline(bytes[i-1]))                 # text up to the next line that starts with a semicolon
            j = i + 1
            while j <= n && !(bytes[j] == UInt8(';') && isnewline(bytes[j-1])); j += 1; end
            j <= n || throw(ArgumentError("a text that starts with a semicolon does not end"))
            stop = j - 1
            stop > i && bytes[stop] == UInt8('\n') && (stop -= 1)
            stop > i && bytes[stop] == UInt8('\r') && (stop -= 1)
            push!(tokens, Token(String(bytes[i+1:stop]), true)); i = j + 1
        elseif b == UInt8('\'') || b == UInt8('"')                                      # up to the same quote with a blank after it
            j = i + 1
            while j <= n && !isnewline(bytes[j]) && !(bytes[j] == b && (j == n || isblank(bytes[j+1]))); j += 1; end
            j <= n && bytes[j] == b || throw(ArgumentError("a quote is not closed on its line"))
            push!(tokens, Token(String(bytes[i+1:j-1]), true)); i = j + 1
        else
            j = i
            while j < n && !isblank(bytes[j+1]); j += 1; end
            push!(tokens, Token(String(bytes[i:j]), false)); i = j + 1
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
    read_cif(path) -> Vector{CIFBlock}

The data blocks of a CIF. Save frames, which only dictionaries have, are left out.
"""
function parse_cif(text::String)
    tokens = tokenize(text); blocks = CIFBlock[]; i = 1; n = length(tokens); inframe = false
    startswith(text, "#\\#CIF_2") && throw(ArgumentError("version 2 of CIF is not supported"))
    while i <= n
        t = tokens[i]
        if startsword(t, "data_")
            push!(blocks, CIFBlock(String(codeunits(t.text)[6:end]), Dict{String,Vector{String}}())); i += 1
        elseif startsword(t, "save_")
            inframe = ncodeunits(t.text) > 5; i += 1
        elseif isempty(blocks)
            throw(ArgumentError("not a CIF: something comes before the first data block"))
        elseif iskeyword(t, "loop_")
            i += 1; names = String[]
            while i <= n && isname(tokens[i]); push!(names, lowercase(tokens[i].text)); i += 1; end
            columns = [String[] for _ in names]; k = 0
            isempty(names) && throw(ArgumentError("a loop without names"))
            while i <= n && isvalue(tokens[i])
                push!(columns[k % length(names) + 1], tokens[i].text); k += 1; i += 1
            end
            k % length(names) == 0 || throw(ArgumentError(string("the loop of ", names[1], " is incomplete")))
            inframe || for (name, column) in zip(names, columns); blocks[end].items[name] = column; end
        elseif isname(t)
            i < n && isvalue(tokens[i+1]) || throw(ArgumentError(string(t.text, " has no value")))
            inframe || (blocks[end].items[lowercase(t.text)] = [tokens[i+1].text])
            i += 2
        else
            throw(ArgumentError(string("a value without a name: ", t.text)))
        end
    end
    blocks
end
read_cif(path::String) = parse_cif(read(path, String))

"Whether a value is one of the two CIF has for `not known` and `does not apply`."
isunknown(s) = s == "?" || s == "."

"A number of a CIF, without the uncertainty in parentheses: `5.6401(2)` is 5.6401."
function cif_number(s::String)
    k = findfirst('(', s)
    x = tryparse(Float64, k === nothing ? s : s[1:prevind(s, k)])
    x === nothing ? throw(ArgumentError(string("not a number: ", s))) : x
end

"The nearest multiple of 1/24 if it is within rounding of a file (0.3333): the translations of all space groups are such multiples."
tidy(x) = (y = round(24x) / 24; abs(x - y) < 1e-3 ? y : x)

"A symmetry operation from its form in a CIF, such as `1/2+x,-y,z`."
function SymOp(s::String)
    W = zeros(MMatrix{3,3,Int,9}); w = zeros(MVector{3,Float64})
    row = 1; sgn = 1; bytes = codeunits(s); i = 1; n = length(bytes)
    bad() = throw(ArgumentError(string("not a symmetry operation: ", s)))
    digit(b) = UInt8('0') <= b <= UInt8('9')
    while i <= n
        b = bytes[i] | 0x20                         # lower case
        if bytes[i] == UInt8(',')
            row += 1; sgn = 1; row <= 3 || bad()
        elseif bytes[i] == UInt8('+') || bytes[i] == UInt8('-')
            sgn = bytes[i] == UInt8('-') ? -1 : 1
        elseif UInt8('x') <= b <= UInt8('z')
            W[row, b-UInt8('x')+1] += sgn; sgn = 1
        elseif digit(bytes[i]) || bytes[i] == UInt8('.')
            x = 0.0; place = 0.0; over = 0.0; slash = false
            while i <= n && (digit(bytes[i]) || bytes[i] == UInt8('.') || bytes[i] == UInt8('/'))
                if bytes[i] == UInt8('/')
                    slash && bad(); slash = true
                elseif bytes[i] == UInt8('.')
                    slash || place > 0 ? bad() : (place = 1.0)
                else
                    d = Float64(bytes[i] - UInt8('0'))
                    slash ? (over = 10over + d) : place > 0 ? (place /= 10; x += d * place) : (x = 10x + d)
                end
                i += 1
            end
            slash && over == 0 && bad()
            w[row] += sgn * (slash ? x / over : x); sgn = 1
            continue
        elseif !isblank(bytes[i])
            bad()
        end
        i += 1
    end
    row == 3 && abs(det(SMatrix{3,3,Float64,9}(W))) ≈ 1 || bad()
    SymOp(SMatrix{3,3,Int,9}(W), SVector{3,Float64}(tidy(w[1]), tidy(w[2]), tidy(w[3])))
end

"""
The atomic number of the element that a label or a type symbol of a CIF starts with: Si for `Si4+` and `Silo`, O for `OA1`, `Wat` (water) and `OH`.

In a label the second letter counts only in lower case, since `CA1` may be the first of the carbons A.
"""
function element_of(label::String)
    startswith(label, "Wat") && return 8
    b = codeunits(label)
    letter(k) = k <= length(b) && UInt8('a') <= (b[k] | 0x20) <= UInt8('z')
    letter(1) || throw(ArgumentError(string("no element in the label ", label)))
    one = String([b[1] & 0xdf])
    if letter(2) && b[2] >= UInt8('a')
        z = find_element(string(one, Char(b[2]))); z == 0 || return z
    end
    one == "D" && return 1
    z = find_element(one)
    z == 0 ? throw(ArgumentError(string("no element in the label ", label))) : z
end

"Sites closer than this (Å) are one: the coordinates of a file are rounded."
const SAME_PLACE = 0.05

"The values of the first of these items that the block has, or an empty vector."
function firstof(b::CIFBlock, names)
    for n in names; haskey(b, n) && return b[n]; end
    String[]
end

"""
    parse_crystal(text; block = 1) -> Crystal
    read_crystal(path; block = 1) -> Crystal

The structure in a data block of a CIF: all sites of its cell, made from those listed by the symmetry operations of the file. Atoms listed at one place become one site with several species.

The file must list its symmetry operations, not just name its space group (other than P 1).
"""
parse_crystal(text::String; block::Int=1) = crystal(parse_cif(text), block)
read_crystal(path::String; block::Int=1) = crystal(read_cif(path), block)

function crystal(blocks::Vector{CIFBlock}, k)
    1 <= k <= length(blocks) || throw(ArgumentError("the file has no such data block"))
    crystal(blocks[k])
end

function crystal(b::CIFBlock)
    number(item) = cif_number(b[item][1])
    A = lattice_matrix(number("_cell_length_a"), number("_cell_length_b"), number("_cell_length_c"), number("_cell_angle_alpha"), number("_cell_angle_beta"), number("_cell_angle_gamma"))
    symmetry = [SymOp(s) for s in firstof(b, ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"))]
    if isempty(symmetry)
        group = firstof(b, ("_space_group_it_number", "_symmetry_int_tables_number")); named = firstof(b, ("_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"))
        group == ["1"] || (!isempty(named) && filter(!isspace, named[1]) == "P1") || throw(ArgumentError("the file lists no symmetry operations"))
        push!(symmetry, SymOp())
    end
    labels = firstof(b, ("_atom_site_label",)); symbols = firstof(b, ("_atom_site_type_symbol",)); isempty(labels) && (labels = symbols)
    isempty(labels) && throw(ArgumentError("the file has no atoms"))
    occupancy = firstof(b, ("_atom_site_occupancy",)); flag = firstof(b, ("_atom_site_calc_flag",))
    X, Y, Z = b["_atom_site_fract_x"], b["_atom_site_fract_y"], b["_atom_site_fract_z"]
    sites = Site[]; images = SVector{3,Float64}[]
    for i in eachindex(labels)
        !isempty(flag) && flag[i] == "dum" && continue                  # a dummy, not an atom
        (isunknown(X[i]) || isunknown(Y[i]) || isunknown(Z[i])) && throw(ArgumentError(string("no coordinates for the atom ", labels[i])))
        x = SVector{3,Float64}(cif_number(X[i]), cif_number(Y[i]), cif_number(Z[i]))
        z = element_of(isempty(symbols) || isunknown(symbols[i]) ? labels[i] : symbols[i])
        s = Species(z, isempty(occupancy) || isunknown(occupancy[i]) ? 1.0 : cif_number(occupancy[i]))
        empty!(images)
        for op in symmetry
            y = mod.(op(x), 1.0); known = false
            for q in images; periodic_distance(A, y, q) < SAME_PLACE && (known = true; break); end
            known || push!(images, y)
        end
        for y in images
            j = 0
            for k in eachindex(sites); periodic_distance(A, y, sites[k].position) < SAME_PLACE && (j = k; break); end
            j == 0 ? push!(sites, Site(y, [s])) : push!(sites[j].species, s)
        end
    end
    for s in sites
        total = 0.0
        for q in s.species; total += q.occupancy; end
        total < 1.02 || throw(ArgumentError("a site holds more than one atom"))
    end
    name = firstof(b, ("_chemical_name_mineral", "_chemical_name_common", "_chemical_name_systematic"))
    Crystal(isempty(name) || isunknown(name[1]) ? b.name : name[1], A, sites, symmetry)
end
