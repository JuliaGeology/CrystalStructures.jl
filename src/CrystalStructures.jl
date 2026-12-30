"""
Structures of crystals: types, reading structure files, planes, and what is needed to draw them.

The package itself needs only StaticArrays, keeps to types known when it is compiled and does nothing when it is loaded, so that programs which use it can be compiled with `juliac --trim` or StaticRuntime.jl. Drawing (Makie, Plots) and AtomsBase are extensions.
"""
module CrystalStructures

using LinearAlgebra, StaticArrays

export Species, Site, SymOp, Crystal, symbol, atomic_number, atomic_mass, main_species, volume, density, composition, cell_parameters
export CIFBlock, read_cif, parse_cif, read_crystal, parse_crystal
export reciprocal, plane_normal, plane_spacing, equivalent_planes, point_group
export Contact, contacts, Drawing, Polyhedron, drawing, crystalplot, crystalplot!

include("elements.jl")
include("types.jl")
include("cif.jl")
include("planes.jl")
include("drawing.jl")

end
