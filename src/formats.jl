"""
    FileFormat

A format of structure files: [`CIF`](@ref), [`POSCAR`](@ref) or [`XYZ`](@ref). For another one define a type and a method of [`parse_crystal`](@ref) for it, and of [`write_crystal`](@ref) to write it:

```julia
struct MyFormat <: FileFormat end
CrystalStructures.parse_crystal(text::String, ::MyFormat) = Crystal(...)
read_crystal("file.mine", MyFormat())
```
"""
abstract type FileFormat end

"""
    CIF(block = 1)

Crystallographic Information File, version 1.1. The structure is in the data block of this number.
"""
struct CIF <: FileFormat
    block::Int
end
CIF() = CIF(1)

"""
    POSCAR()

The structure file of VASP (`POSCAR`, `CONTCAR`, `.vasp`), version 5 or later, which names the elements. It has no symmetry, so only the identity is listed.
"""
struct POSCAR <: FileFormat end

# The format that the name of a file says it has; `CIF` where it says nothing.
function file_format(path::String)
    name = lowercase(basename(path))
    endswith(name, ".xyz") && return XYZ()
    startswith(name, "poscar") || startswith(name, "contcar") || endswith(name, ".vasp") || endswith(name, ".poscar") ? POSCAR() : CIF()
end

"""
    read_crystal(path, format = file_format(path)) -> Crystal

Read the structure in a file, by default in the format that its name says. [`parse_crystal`](@ref) reads the text of one. See [`FileFormat`](@ref) for the formats there are and how to add one.
"""
read_crystal(path::String) = read_crystal(path, file_format(path))
read_crystal(path::String, format::FileFormat) = parse_crystal(read(path, String), format)

"""
    parse_crystal(text, format = CIF()) -> Crystal

Read the structure in the text of a file.
"""
parse_crystal(text::String) = parse_crystal(text, CIF())
function parse_crystal(text::String, format::CIF)
    blocks = parse_cif(text)
    1 <= format.block <= length(blocks) || throw(ArgumentError("the file has no such data block"))
    Crystal(blocks[format.block])
end

"""
    write_crystal(path, crystal, format = file_format(path))
    write_crystal(io, crystal, format)

Write a structure to a file. A CIF has the symmetry operations and one site of each kind, but not how the crystal lies in space; a POSCAR has all sites, which cannot be shared. For pieces, slabs and aggregates there is [`XYZ`](@ref). All have the reference.
"""
write_crystal(path::String, c::AbstractStructure) = write_crystal(path, c, file_format(path))
write_crystal(::IO, ::AbstractStructure, format::FileFormat) = throw(ArgumentError("this format is for crystals with a cell; write pieces, slabs and aggregates as XYZ, or a slab as `Crystal(slab)`"))
write_crystal(path::String, c::AbstractStructure, format::FileFormat) = open(io -> write_crystal(io, c, format), path, "w")

include("cif.jl")
include("poscar.jl")
