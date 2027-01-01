# The structure file of VASP: www.vasp.at/wiki/index.php/POSCAR

# The words of a line, which has to be there.
line_at(lines, k) = k <= length(lines) ? lines[k] : throw(ArgumentError("the file ends too early"))
function decimal(word::String)
    x = tryparse(Float64, word)
    x === nothing ? throw(ArgumentError(string("not a number: ", word))) : x
end
vector3(words) = length(words) >= 3 ? SVector{3, Float64}(decimal(words[1]), decimal(words[2]), decimal(words[3])) : throw(ArgumentError("a line has fewer than three numbers"))

# The factors of the three Cartesian axes: three numbers, one for all, or minus the volume of the
# cell.
function scales(words, A)
    length(words) >= 3 && return vector3(words)
    isempty(words) && throw(ArgumentError("the second line has no scale"))
    x = decimal(words[1])
    y = x > 0 ? x : cbrt(-x / abs(det(A)))
    SVector(y, y, y)
end

function parse_crystal(text::String, ::POSCAR)
    lines = [split_words(l) for l in split_lines(text)]
    axes = hcat(vector3(line_at(lines, 3)), vector3(line_at(lines, 4)), vector3(line_at(lines, 5)))
    size = scales(line_at(lines, 2), axes)
    A = SMatrix{3, 3, Float64, 9}(size[1], 0, 0, 0, size[2], 0, 0, 0, size[3]) * axes
    abs(det(A)) > 1e-6 || throw(ArgumentError("these axes make no cell"))
    names = line_at(lines, 6)
    isempty(names) || tryparse(Int, names[1]) !== nothing ? throw(ArgumentError("the file does not name its elements")) : nothing
    counts = Int[]
    for s in line_at(lines, 7)
        n = tryparse(Int, s)
        n === nothing && break
        push!(counts, n)
    end
    length(counts) == length(names) || throw(ArgumentError("the numbers of atoms do not match the elements"))
    k = 8
    w = line_at(lines, k)
    if !isempty(w) && first(w[1]) in ('S', 's')   # selective dynamics
        k += 1
        w = line_at(lines, k)
    end
    direct = isempty(w) || !(first(w[1]) in ('C', 'c', 'K', 'k'))
    B = inv(A)
    out = Site[]
    for (name, n) in zip(names, counts)
        s = Species(element_of(name))
        for _ in 1:n
            k += 1
            x = vector3(line_at(lines, k))
            push!(out, Site(mod.(direct ? x : B * (size .* x), 1.0), s))
        end
    end
    title = [String(strip(t)) for t in split(join(lines[1], ' '), '|')]                   # as `write_crystal` has it: name | reference | doi
    c = Crystal(isempty(title[1]) ? "POSCAR" : title[1], A, out; reference=length(title) == 3 ? title[2] : "", doi=length(title) == 3 ? title[3] : "")
    Crystal(c; symmetry=find_symmetry(c))          # the file has no place for it
end

function split_lines(text::String)
    out = String[]
    bytes = codeunits(text)
    start = 1
    for i in 1:length(bytes)+1
        i <= length(bytes) && bytes[i] != UInt8('\n') && continue
        push!(out, String(bytes[start:i-1]))
        start = i + 1
    end
    out
end

function split_words(line::String)
    out = String[]
    bytes = codeunits(line)
    start = 0
    for i in 1:length(bytes)+1
        if i > length(bytes) || isblank(bytes[i])
            start > 0 && push!(out, String(bytes[start:i-1]))
            start = 0
        elseif start == 0
            start = i
        end
    end
    out
end

function write_crystal(io::IO, c::Crystal, ::POSCAR)
    all(s -> length(s.species) == 1 && s.species[1].occupancy > 0.98, sites(c)) || throw(ArgumentError("a site is shared or partly empty, which a POSCAR cannot say"))
    order = sort(collect(eachindex(sites(c))); by=i -> atomic_number(sites(c)[i].species[1]))
    number(x) = string(round(x; digits=9))
    line(s) = replace(join(split_words(s), ' '), '|' => '/')
    print(io, isempty(c.name) ? "crystal" : line(c.name))
    isempty(reference(c)) && isempty(doi(c)) || print(io, " | ", line(reference(c)), " | ", line(doi(c)))
    print(io, "\n1.0\n")
    for k in 1:3
        print(io, number(c.lattice[1, k]), ' ', number(c.lattice[2, k]), ' ', number(c.lattice[3, k]), '\n')
    end
    kinds = composition(c)
    for (z, _) in kinds
        print(io, symbol(z), ' ')
    end
    print(io, '\n')
    for (z, _) in kinds
        print(io, count(s -> atomic_number(s.species[1]) == z, sites(c)), ' ')
    end
    print(io, "\nDirect\n")
    for i in order
        x = sites(c)[i].position
        print(io, number(x[1]), ' ', number(x[2]), ' ', number(x[3]), '\n')
    end
end
