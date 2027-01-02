"""
Structures of crystals: types, reading structure files, planes, and what is needed to draw them.

The package itself needs only StaticArrays and standard libraries, keeps to types known when it is compiled and does nothing when it is loaded, so that programs which use it can be compiled with `juliac --trim` or StaticRuntime.jl. Drawing (Makie, Plots) and AtomsBase are extensions.
"""
module CrystalStructures

using LinearAlgebra, Random, StaticArrays

export AbstractStructure, AbstractCrystal, Crystal, Site, Species, SymOp, lattice, sites, symmetry, reference, doi, temperature, pressure, displacements, symbol, atomic_number, atomic_mass, main_species
export volume, density, composition, cell_parameters, point_group
export Miller, Plane, Direction, cartesian, spacing, equivalents, planes
export rotation, solid_solution, Mixture
export primitive, primitive_axes, conventional, conventional_axes, find_symmetry, symmetrize, orbits, SpaceGroup
export Region, Convex, Ball, form, Piece, Atom, atoms, natoms
export Slab, area, terminations, Aggregate, Clash, clashes, voronoi, Tiling
export minerals
export FileFormat, CIF, POSCAR, XYZ, read_crystal, parse_crystal, write_crystal, CIFBlock, read_cif, parse_cif
export ContactRule, RadiusRule, DistanceRule, Contact, contacts, Drawing, Polyhedron, drawing, crystalplot, crystalplot!
export Valence, valences, valence_misfit, bond_valence, add_hydrogen

include("elements.jl")
include("types.jl")
include("miller.jl")
include("algebra.jl")
include("solution.jl")
include("cell.jl")
include("symmetry.jl")
include("random.jl")
include("region.jl")
include("slab.jl")
include("aggregate.jl")
include("formats.jl")
include("xyz.jl")
include("drawing.jl")
include("valence.jl")
include("hydrogen.jl")
include("tiling.jl")
include("spacegroup.jl")
include("library.jl")

end
