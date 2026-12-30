# CrystalStructures

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://brenhinkeller.github.io/CrystalStructures.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://brenhinkeller.github.io/CrystalStructures.jl/dev/)
[![Build Status](https://github.com/brenhinkeller/CrystalStructures.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/brenhinkeller/CrystalStructures.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/brenhinkeller/CrystalStructures.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/brenhinkeller/CrystalStructures.jl)

Structures of crystals in Julia: reading structure files, planes and symmetry, and drawing. Early days: names may still change.

```julia
using CrystalStructures
c = read_crystal("spinel.cif")          # Crystal(Spinel, O32 Mg8 Al16 in 528.4 Å³)
density(c)                              # 3576.8 kg/m³
plane_spacing(c, (1, 1, 1))             # 4.668 Å
equivalent_planes(c, (1, 1, 1))         # the four octahedral planes

using GLMakie                           # or CairoMakie
crystalplot(c; cells=(1, 1, 1))         # atoms, bonds, coordination polyhedra and the cell

using Plots
plot(c)                                 # a simpler picture
```

- **Shared sites.** A `Site` has a list of `Species`, each an element and its share, as minerals need: a third of the tetrahedral Mg of this spinel is Al.
- **Small programs.** The package needs only StaticArrays, and what it does has types known in advance, so programs that use it compile with [`juliac --trim=safe`](https://github.com/JuliaLang/JuliaC.jl) and [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). `test/compile/run.jl` checks both.
- **Other packages.** With AtomsBase loaded, `FastSystem(crystal)` and `Crystal(system)` convert. AtomsBase has one element at each place, so a shared site has to be allowed with `shared = :main`. The drawing and AtomsBase extensions are not meant for trimmed programs.

## What it does not do yet

- CIF is the only format, in version 1.1. The file has to list its symmetry operations; a space group that is only named is an error.
- Symmetry is read, not found.
- Displacements of atoms (thermal ellipsoids) are not read.
- Lines between atoms are a rule for drawing, from covalent radii, and say nothing of bond strength.

Checks against numbers from elsewhere are listed in `VALIDATION.md`.
