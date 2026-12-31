module AtomsBaseExt

using CrystalStructures, Unitful, AtomsBase
import CrystalStructures: Crystal, Species, Site, atomic_mass, main_species
using CrystalStructures.StaticArrays: SVector, SMatrix

"""
    FastSystem(crystal; shared = :error)

The unit cell of a crystal as a system of AtomsBase, which has one element at each place: a shared or partly empty site is an error, or with `shared = :main` a whole atom of its main element.
"""
function AtomsBase.FastSystem(c::Crystal; shared::Symbol=:error)
    shared in (:error, :main) || throw(ArgumentError("shared has to be :error or :main"))
    whole(s) = length(s.species) == 1 && s.species[1].occupancy > 0.98
    shared === :main || all(whole, c.sites) || throw(ArgumentError("a site is shared or partly empty, which AtomsBase cannot say; use shared = :main to put its main element there"))
    z = [CrystalStructures.atomic_number(main_species(s)) for s in c.sites]
    box = ntuple(k -> SVector{3}(c.lattice[:, k]) * u"Å", 3)
    FastSystem(PeriodicCell(; cell_vectors=box, periodicity=(true, true, true)), [c.lattice * s.position * u"Å" for s in c.sites], ChemicalSpecies.(z), [atomic_mass(n) * u"u" for n in z])
end

"""
    FlexibleSystem(crystal; shared = :error)

As [`FastSystem`](@ref), with the name, reference and doi of the crystal, which a `FastSystem` has no place for.
"""
AtomsBase.FlexibleSystem(c::Crystal; shared::Symbol=:error) = FlexibleSystem(FastSystem(c; shared); name=c.name, reference=c.reference, doi=c.doi)

"""
    Crystal(system; name, reference, doi)

The crystal of a system of AtomsBase that is periodic in all directions. Its symmetry is not looked for: only the identity is listed.
"""
function CrystalStructures.Crystal(system::AbstractSystem{3}; name=get(system, :name, ""), reference=get(system, :reference, ""), doi=get(system, :doi, ""))
    all(periodicity(system)) || throw(ArgumentError("the system is not periodic in all directions"))
    A = SMatrix{3, 3, Float64}(reduce(hcat, [ustrip.(u"Å", v) for v in cell_vectors(system)]))
    B = inv(A)
    Crystal(String(name), A, [Site(mod.(B * SVector{3, Float64}(ustrip.(u"Å", position(system, i))), 1.0), Species(Int(AtomsBase.atomic_number(species(system, i))))) for i in 1:length(system)]; reference=String(reference), doi=String(doi))
end

end
