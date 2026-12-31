# The calculation behind `index.html`: reads a structure file, analyses it and works out what to draw, compiled to WebAssembly. See README.md.
using StaticRuntime: @jsimport, compile_shlib
using CrystalStructures, LinearAlgebra
using CrystalStructures: anion_strength, radius, site_color, SVector

## --- What the page is given (in ordinary Julia these print a summary)

@jsimport function failed(message::String)::Nothing
    println("failed: ", message)
end
# `numbers`: a, b, c, α, β, γ, volume [Å³], density [kg/m³], number of sites, number of symmetry operations, and the axes a, b, c. The tables have tabs between the columns
@jsimport function described(name::String, formula::String, reference::String, doi::String, numbers::Vector{Float64}, sites::String, contacts::String)::Nothing
    println(name, ": ", formula, "\n", reference, " ", doi, "\n", numbers, "\n", sites, contacts)
end
# `atoms`: x, y, z, radius, red, green, blue of each; `bonds`: pairs of atoms, from 0; `edges`: two points each; `triangles`: three points and a colour each
@jsimport function drawn(atoms::Vector{Float64}, labels::String, bonds::Vector{Int32}, edges::Vector{Float64}, triangles::Vector{Float64})::Nothing
    println(length(atoms) ÷ 7, " atoms, ", length(bonds) ÷ 2, " bonds, ", length(triangles) ÷ 12, " triangles")
end
# `polygon`: the corners of the plane through the middle of the block of cells
@jsimport function planed(spacing::Float64, equivalents::String, polygon::Vector{Float64})::Nothing
    println("spacing ", spacing, ", equivalents ", equivalents)
end
@jsimport function converted(text::String)::Nothing
    println(text)
end

## --- What the page asks for

# An error that nothing catches would stop the library, and a file can have anything in it
function attempt(f::F, text::Ptr{UInt8}, n::Int, format::Int) where {F}
    try
        s = unsafe_string(text, n)
        f(format == 1 ? parse_crystal(s, POSCAR()) : parse_crystal(s, CIF()))
    catch e
        failed(e isa ArgumentError ? string(e.msg) : "this file could not be read")
    end
    return
end

rounded(x, digits) = string(round(x; digits))
function formula(c)
    # anions last
    n = sort(composition(c); by=p -> anion_strength(p[1]))
    share = 0
    all(p -> abs(p[2] - round(p[2])) < 1e-3, n) && for p in n
        share = gcd(share, round(Int, p[2]))
    end
    out = ""
    for (z, x) in n
        y = x / max(share, 1)
        amount = abs(y - round(y)) < 1e-3 ? string(round(Int, y)) : rounded(y, 2)
        out = string(out, isempty(out) ? "" : " ", symbol(z), amount == "1" ? "" : amount)
    end
    out
end

function site_table(c)
    out = IOBuffer()
    for (i, s) in enumerate(sites(c)), q in s.species
        print(out, i, '\t', symbol(q), '\t', rounded(q.occupancy, 3))
        for x in s.position
            print(out, '\t', rounded(mod(round(x; digits=4), 1), 4))
        end
        print(out, '\n')
    end
    String(take!(out))
end

# the distances between atoms that are joined, by the elements at the two ends
function contact_table(c)
    found = Tuple{UInt8, UInt8, Float64, Float64, Float64, Int}[]
    for p in contacts(c)
        a, b = minmax(main_species(sites(c)[p.i]).number, main_species(sites(c)[p.j]).number)
        d = p.distance
        k = findfirst(q -> q[1] == a && q[2] == b, found)
        if k === nothing
            push!(found, (a, b, d, d, d, 1))
        else
            q = found[k]
            found[k] = (a, b, min(q[3], d), q[4] + d, max(q[5], d), q[6] + 1)
        end
    end
    out = IOBuffer()
    for q in found
        print(out, symbol(Int(q[1])), "–", symbol(Int(q[2])), '\t', q[6], '\t', rounded(q[3], 3), '\t', rounded(q[4] / q[6], 3))
        print(out, '\t', rounded(q[5], 3), '\n')
    end
    String(take!(out))
end

function describe(text::Ptr{UInt8}, n::Int, format::Int)
    attempt(text, n, format) do c
        described(c.name, formula(c), c.reference, c.doi, [cell_parameters(c)..., volume(c), density(c), length(sites(c)), length(symmetry(c)), lattice(c)...], site_table(c), contact_table(c))
    end
end

function draw(text::Ptr{UInt8}, n::Int, format::Int, na::Int, nb::Int, nc::Int)
    attempt(text, n, format) do c
        d = drawing(c; cells=(na, nb, nc))
        atoms = Float64[]
        edges = Float64[]
        triangles = Float64[]
        bonds = Int32[]
        labels = IOBuffer()
        for (x, i) in zip(d.positions, d.sites)
            s = sites(c)[i]
            append!(atoms, x)
            push!(atoms, radius(s))
            append!(atoms, site_color(s))
            for (k, q) in enumerate(s.species)
                print(labels, k == 1 ? "" : " + ", symbol(q))
                q.occupancy > 0.999 || print(labels, ' ', rounded(q.occupancy, 2))
            end
            print(labels, '\n')
        end
        for (i, j) in d.bonds
            push!(bonds, i - 1, j - 1)
        end
        for (p, q) in d.edges
            append!(edges, p)
            append!(edges, q)
        end
        for p in d.polyhedra, f in p.faces, k in 2:length(f)-1
            append!(triangles, f[1])
            append!(triangles, f[k])
            append!(triangles, f[k + 1])
            append!(triangles, site_color(sites(c)[d.sites[p.atom]]))
        end
        drawn(atoms, String(take!(labels)), bonds, edges, triangles)
    end
end

# where the plane `h ⋅ x = h ⋅ middle` cuts the edges of the block of cells, in order around the middle
function cut(c, h, cells)
    A = lattice(c)
    middle = SVector{3, Float64}(cells) / 2
    corners = SVector{3, Float64}[]
    for axis in 1:3, u in 0:1, v in 0:1
        h[axis] == 0 && continue
        start = axis == 1 ? SVector(0.0, u * cells[2], v * cells[3]) : axis == 2 ? SVector(u * cells[1], 0.0, v * cells[3]) : SVector(u * cells[1], v * cells[2], 0.0)
        t = dot(h, middle - start) / h[axis]
        -1e-9 <= t <= cells[axis] + 1e-9 || continue
        x = A * SVector{3, Float64}(start[1] + (axis == 1) * t, start[2] + (axis == 2) * t, start[3] + (axis == 3) * t)
        any(y -> norm(y - x) < 1e-6, corners) || push!(corners, x)
    end
    length(corners) < 3 && return corners
    o = A * middle
    e = normalize(corners[1] - o)
    f = normalize(cross(inv(A)' * h, e))
    corners[sortperm([atan(dot(x - o, f), dot(x - o, e)) for x in corners])]
end

function plane(text::Ptr{UInt8}, n::Int, format::Int, h::Int, k::Int, l::Int, na::Int, nb::Int, nc::Int)
    attempt(text, n, format) do c
        h == k == l == 0 && throw(ArgumentError("(0 0 0) is not a plane"))
        p = Plane(h, k, l)
        out = IOBuffer()
        polygon = Float64[]
        for q in equivalents(c, p)
            print(out, '(', q.indices[1], '\u00a0', q.indices[2])
            print(out, '\u00a0', q.indices[3], ")\n")
        end
        for x in cut(c, p.indices, (na, nb, nc))
            append!(polygon, x)
        end
        planed(spacing(c, p), String(take!(out)), polygon)
    end
end

function convert_file(text::Ptr{UInt8}, n::Int, format::Int, to::Int)
    attempt(text, n, format) do c
        out = IOBuffer()
        to == 1 ? write_crystal(out, c, POSCAR()) : write_crystal(out, c, CIF())
        converted(String(take!(out)))
    end
end

## --- Usage: julia --project=docs/web docs/web/build.jl [folder for the page]

if abspath(PROGRAM_FILE) == @__FILE__
    site = isempty(ARGS) ? (@__DIR__) : mkpath(abspath(only(ARGS)))
    if site != @__DIR__
        for file in ("index.html", "page.js")
            cp(joinpath(@__DIR__, file), joinpath(site, file); force=true)
        end
    end
    cp(joinpath(@__DIR__, "..", "..", "data"), joinpath(site, "data"); force=true)      # the structures of the package, as examples
    write(joinpath(site, "data", "minerals.json"), "[", join(['"' * String(m) * '"' for m in minerals()], ","), "]")
    text = (Ptr{UInt8}, Int, Int)
    wasm = compile_shlib([(describe, text), (draw, (text..., Int, Int, Int)), (plane, (text..., Int, Int, Int, Int, Int, Int)), (convert_file, (text..., Int))],
        joinpath(site, "build"), "crystals"; target="wasm64-unknown-unknown")
    rm(joinpath(site, "build", "crystals.o"); force=true)
    println(wasm, ": ", filesize(wasm), " bytes")
end
