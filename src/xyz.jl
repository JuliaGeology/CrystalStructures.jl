"""
    XYZ()

The XYZ format, extended with the axes, name, reference and doi in its second line, as ASE and OVITO read it. It is the one for finite pieces, aggregates and slabs, and can only be written.
"""
struct XYZ <: FileFormat end

parse_crystal(::String, ::XYZ) = throw(ArgumentError("XYZ files can only be written: they do not have to say what the cell is"))

function write_crystal(io::IO, x::AbstractStructure, ::XYZ)
    S = sites(x)
    for s in S
        length(s.species) == 1 && s.species[1].occupancy > 0.98 || throw(ArgumentError("a site is shared or partly empty, which an XYZ file cannot say; `rand(crystal)` puts whole atoms there"))
    end
    print(io, natoms(x), '\n')
    axes_line(io, x)
    print(io, "Properties=species:S:1:pos:R:3:piece:I:1 name=\"", quoted(title(x)), "\" reference=\"", quoted(reference(x)), "\" doi=\"", quoted(doi(x)), "\"\n")
    number(y) = string(round(y; digits=6))
    for a in atoms(x)
        print(io, symbol(S[a.site].species[1]), ' ', number(a.position[1]), ' ', number(a.position[2]))
        print(io, ' ', number(a.position[3]), ' ', a.piece, '\n')
    end
end
quoted(s::String) = replace(join(split_words(replace(s, '\n' => ' ')), ' '), '"' => '\'')
title(c::Crystal) = c.name
title(p::Piece) = p.crystal.name
title(s::Slab) = s.crystal.name
title(x::Aggregate) = join(unique!([p.crystal.name for p in x.pieces]), ", ")

function axes_line(io::IO, A::SMatrix{3, 3, Float64, 9}, periodic)
    print(io, "Lattice=\"")
    for k in 1:9
        print(io, round(A[k]; digits=9), k == 9 ? "" : " ")
    end
    print(io, "\" pbc=\"", periodic, "\" ")
end
axes_line(io::IO, ::AbstractStructure{0}) = print(io, "pbc=\"F F F\" ")
axes_line(io::IO, c::AbstractCrystal) = axes_line(io, lattice(c), "T T T")
axes_line(io::IO, s::Slab) = axes_line(io, hcat(s.axes[:, 1], s.axes[:, 2], normal(s) * thickness(s)), "T T F")
