# CrystalStructures

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGeology.github.io/CrystalStructures.jl/dev/)
[![Build Status](https://github.com/JuliaGeology/CrystalStructures.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGeology/CrystalStructures.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGeology/CrystalStructures.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGeology/CrystalStructures.jl)

Crystal structures in Julia, with a focus on naturally occurring minerals.

Most of the package is designed to be statically compilable, including to WebAssembly, enabling a [web interface](https://JuliaGeology.github.io/CrystalStructures.jl/dev/browser/index.html) for interactive structure parsing and visualization.

## Acknowledgements and Caveats
The code and documentation in this package is produced and maintained with the use of LLM-based tools, particularly including Claude code.

## Usage
```julia
using CrystalStructures
c = Crystal(:spinel)                    # one of the 467 minerals that come with the package, see minerals()
c = read_crystal("spinel.cif")          # or a file: CIF or POSCAR

using CairoMakie                        # or GLMakie
crystalplot(c; cells=(1, 1, 1))         # atoms, bonds, coordination polyhedra and the cell
```
or
```julia
using Plots
plot(c)                                 # a simpler picture
```

#### Properties of an existing crystal
```julia
reference(c), doi(c)                    # the paper that the structure is from
temperature(c), pressure(c)             # of the measurement: 293 K, and 1e5 Pa (1 bar), taken where a file does not say
density(c)                              # 3576.8 kg/m³
spacing(c, Plane(1, 1, 1))              # 4.668 Å
equivalents(c, Plane(1, 1, 1))          # the four octahedral planes
planes(c, 1.0)                          # all planes at least 1 Å apart, one of each kind
find_symmetry(c)                        # the symmetry operations, found from the atoms; those that the file lists are symmetry(c)
symmetrize(c)                           # the atoms and the cell moved onto that symmetry exactly
orbits(c)                               # the sites sorted into sets that symmetry makes equal
displacements(c)                        # how far the atoms stray from their sites by the motion of heat, ⟨uᵢ uⱼ⟩ in Å²
valences(c), valence_misfit(c)          # bond-valence sums of the cations in oxides, and how far they are from the charges
add_hydrogen(Crystal(:pyrophyllite))    # the hydrogen that X-rays did not see, where its oxygens and charges say it should be
```

#### Transformations of an existing crystal
```julia
c * (2, 2, 1)                              # supercell
c * [1 1 0; -1 1 0; 0 0 1]                 # different axes
primitive(c), conventional(c)              # the smallest cell, and the one that shows the symmetry
rotation(c, Direction(1, 1, 1), 30) * c    # turned
(I + ε) * c                                # strained
c + v                                      # moved
```

## Notation and Advanced Usage

A crystal is a motif repeated on a lattice: *ρ*(**x**) = Σ**ₙ** Σⱼ **o**ⱼ δ(**x** − *A*(**n** + **x**ⱼ)). The columns of *A* are the axes of the cell, **n** runs over all triples of integers, **x**ⱼ are the sites, and **o**ⱼ is the share of each element on a site.

Here `c`, `a` and `b` are crystals, `M` is a 3 × 3 matrix of integers, `F` and `ε` are 3 × 3 matrices, `v` is a Cartesian vector, and `Ω` is a region of space. Lengths are in Å and angles in degrees.

| Code | Mathematics | Meaning |
|---|---|---|
| `c * (2, 2, 1)` | *A* → *A* diag(2, 2, 1) | Make a supercell: repeat the cell of `c` 2, 2 and 1 times along its axes a, b and c |
| `c * M` | *A* → *A M* | Change the basis of `c`: the columns of `M` are the new axes in terms of the old ones. If \|det `M`\| > 1, this is a supercell |
| `c * [1//2 ...]` | the same, *M* rational | The same with fractions: the new axes may be any translations of `c`, those that centre its cell too, for example to get its primitive cell |
| `primitive(c)` | *A* → *A P* | Change to the smallest cell that repeats; `P` is `primitive_axes(c)` |
| `conventional(c)` | the same | Change to the cell whose axes follow the listed symmetry of `c`; `P` is `conventional_axes(c)` |
| `F * c` | *A* → *F A* | Apply the linear map `F` to `c` |
| `rotation(axis, angle) * c` | *F* = *R* | Rotate `c` by `angle` degrees about the Cartesian vector `axis` |
| `rotation(c, Direction(u, v, w), angle) * c` | *F* = *R* | Rotate `c` by `angle` degrees about its own direction [*uvw*]; with a `Plane`, about the normal of that plane |
| `(I + ε) * c` | *F* = *I* + *ε* | Strain `c` by the tensor `ε`; the atoms move with the cell |
| `2I * c` | *F* = 2*I* | Scale `c` to twice its size in every direction |
| `c + v`, `c - v` | *ρ*(**x** ∓ **v**) | Move `c` by `v`, or by `-v` |
| `2a + b` | Σₖ *w*ₖ *ρ*ₖ | Mix `a` and `b` in the proportions 2 : 1, counted in formula units; this makes a `Mixture`, not yet a crystal |
| `Crystal(2a + b)`, `solid_solution(a => 2, b => 1)` | **o**ⱼ = Σₖ *x*ₖ **o**ⱼ⁽ᵏ⁾, *x*ₖ = *w*ₖ / Σ *w* | Make the average crystal of that mixture: the cell, positions and site shares are the averages of those of `a` and `b` |
| `rand(c)`, `rand(rng, c, n)` | a sample whose mean is **o**ⱼ | Put a definite element, or none, on each shared site of `c`; with `n`, make `n` such crystals, using the random number generator `rng` |
| `form(c, Plane(h, k, l) => d, ...)` | Ω = {**x** : **n**ᵢ · **x** < *d*ᵢ} | Make the region bounded by the faces (*hkl*) of `c`, and all faces equivalent to them by symmetry, at distance `d` from the origin |
| `Convex(c, Plane(h, k, l) => d, ...)` | the same | Make the region bounded by only the planes given, each at its distance `d` |
| `Convex(c)` | *A* [0, 1)³ | Make the region that is the unit cell of `c` |
| `Ball(r, center)` | \|**x** − **x**₀\| < *r* | Make a ball of radius `r` about `center`, by default the origin |
| `Ω₁ ∩ Ω₂`, `Ω₁ ∪ Ω₂` | Ω₁ ∩ Ω₂, Ω₁ ∪ Ω₂ | Make the region that is in both `Ω₁` and `Ω₂`, or in either |
| `F * Ω`, `Ω + v` | *F* Ω, Ω + **v** | Apply the linear map `F` to `Ω`, or move `Ω` by `v`; both work for a `Piece` as well |
| `c ∩ Ω` | 1_Ω(**x**) *ρ*(**x**) | Cut out the `Piece` of `c` that lies in `Ω` |
| `intersect(c, Ω; whole=["C"])` | | Do the same, but keep each C together with the atoms joined to it, such as a CO₃ group |
| `atoms(c ∩ Ω)` | the terms of the sum in Ω | Go through the atoms of `c` in `Ω` one by one, without storing them |
| `Slab(c, Plane(h, k, l), t; offset)` | 0 ≤ **n** · **x** − *z*₀ < *t* | Cut a layer of thickness `t` from `c` along the planes (*hkl*), starting `offset` from the origin. It repeats in two directions |
| `terminations(c, Plane(h, k, l))` | | List the values of `offset` that cut `c` between two layers of atoms, and the width of each gap |
| `s * (2, 3)`, `Crystal(s; vacuum=15)` | | Repeat the cell of the slab `s` 2 and 3 times along its axes; make a crystal of such slabs with 15 Å of empty space between them |
| `p₁ ∪ p₂`, `union(pieces...)` | *ρ*₁ + *ρ*₂ | Put pieces together to an `Aggregate`, such as a twin or a rock; every piece keeps all its atoms, so where two overlap they count twice |
| `Tiling([a, b], [1, 1, 2])` | *ρ*(**x**) = Σ**ₙ** *ρ*ₚ₍**ₙ**₎(**x** − **t**ₙ) | Stack cells of `a` and `b` along c in the order `a`, `a`, `b`, and repeat: polytypes, twins, mixed layers. The cells need the same axes a and b, or with `stretch=0.02` nearly the same |
| `Tiling([a, b], N)` | the same | Fill a block of cells: the one at `i`, `j`, `k` is `a` where `N[i, j, k]` is 1 and `b` where it is 2 |
| `clashes(p₁ ∪ p₂)` | | List the atoms of different pieces that are too close to each other |
| `rotation(rng)` | | Make a random rotation, all orientations equally likely |
| `Plane(h, k, l)` | (*hkl*) | The lattice planes with the indices `h`, `k`, `l` |
| `Direction(u, v, w)` | [*uvw*] | The direction `u` a + `v` b + `w` c along the axes |
| `equivalents(c, p)` | {*hkl*}, ⟨*uvw*⟩ | List all planes or directions that the symmetry of `c` makes equal to `p`; opposite ones count once, or twice with `opposites=true` |
| `cartesian(c, Direction(u, v, w))` | *A* **u** | The Cartesian vector of [*uvw*] in `c` (Å) |
| `cartesian(c, Plane(h, k, l))` | *A*⁻ᵀ **h** | The reciprocal vector of (*hkl*) in `c` (1/Å), along the normal of the plane |
| `SpaceGroup(c)`, `SpaceGroup("P b n m")`, `SpaceGroup(62)` | | The space group of `c`; `symmetry` lists its operations |
| `op(x)` | *W* **x** + **w** | Apply the symmetry operation `op`, one of `symmetry(c)`, to the fractional coordinates `x` |
| `op₁ * op₂`, `inv(op)`, `op^n` | (*W*₁ *W*₂, *W*₁ **w**₂ + **w**₁), … | Combine two operations, the one on the right first; undo one; repeat one `n` times |

A number times a crystal is an amount (`2a`), a matrix times a crystal acts in space (`2I * a`). Maps from the left and cells from the right can be done in either order: `(F * c) * M` is `F * (c * M)`.

## Citing structures

A structure is someone's measurement. Every `Crystal` has the `reference` and (when available) the `doi` of its source paper. These are read from the `.cif` file, stay when you change or convert the crystal, and are written with it. Please cite that paper when you use a structure.

The 467 files in `data` are from the [Crystallography Open Database](https://www.crystallography.net) (COD), generally unchanged. COD [offers its records under CC0](https://www.crystallography.net/archives/2024/talks/NOBUGS-Talk/slides2-policy.pdf) (slide 9), and the files ask for "proper attribution to the journal article". Most came to COD from the American Mineralogist Crystal Structure Database (Downs & Hall-Wallace, 2003, American Mineralogist 88, 247).
