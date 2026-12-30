using CrystalStructures, LinearAlgebra, Test
using CrystalStructures: tokenize, cif_number, element_of, hull
using StaticArrays: SVector
using AtomsBase: FastSystem
using RecipesBase: RecipesBase

RecipesBase.is_key_supported(::Symbol) = true          # Plots defines this

path(name) = joinpath(@__DIR__, "data", "$name.cif")
const MINERALS = ("anhydrite", "calcite", "halite", "microcline", "quartz", "sphalerite", "spinel")

@testset "CrystalStructures.jl" begin
    @testset "elements" begin
        @test atomic_number("Si") == atomic_number(:Si) == 14
        @test symbol(26) == "Fe" && atomic_mass(8) == 15.999
        @test_throws ArgumentError atomic_number("Xx")
        @test_throws ArgumentError Species(0)
        @test length(CrystalStructures.SYMBOLS) == length(CrystalStructures.ATOMIC_MASS) == length(CrystalStructures.COVALENT_RADIUS) == length(CrystalStructures.COLORS)
        @test [element_of(l) for l in ("Si4+", "Silo", "OA1", "Wat1", "OH", "CA1", "Ca", "D2")] == [14, 14, 8, 8, 8, 6, 20, 1]
        @test_throws ArgumentError element_of("T1")
        @test_throws ArgumentError element_of("1")
    end

    @testset "text of a CIF" begin
        t = tokenize("data_x # note\r\n_a 'it's here' \"\"\n_b\n;two\r\nlines\r\n;\n_c#d e'f")
        @test [x.text for x in t] == ["data_x", "_a", "it's here", "", "_b", "two\r\nlines", "_c#d", "e'f"]
        @test [x.quoted for x in t] == [false, false, true, true, false, true, false, false]
        @test_throws ArgumentError parse_cif("data_one\nloop_\n_a\n_b\n1 2\n3\n")
        b = parse_cif("\ufeffDATA_one\n_A 1\nloop_ _b _c 1 'loop_' 3 '_x'\ndata_two\n_a ?\nsave_f\n_a 5\nsave_\n_d 2")
        @test length(b) == 2 && b[1]["_a"] == ["1"] && b[1]["_b"] == ["1", "3"] && b[1]["_c"] == ["loop_", "_x"]
        @test b[2]["_a"] == ["?"] && b[2]["_d"] == ["2"] && !haskey(b[2], "_b")
        for bad in ("_a 1", "data_x\n_a", "data_x\n_a _b", "data_x\n5", "data_x\n_a 'open\n", "data_x\n_a\n;open\n", "data_x\nloop_\n1", "#\\#CIF_2.0\ndata_x")
            @test_throws ArgumentError parse_cif(bad)
        end
        @test cif_number("5.6401(2)") == 5.6401 && cif_number("-.5") == -0.5 && cif_number("12") == 12
        @test_throws ArgumentError cif_number("?")
    end

    @testset "symmetry operations" begin
        op = SymOp("1/2+x, -Y ,z-x+0.3333")
        @test op.rotation == [1 0 0; 0 -1 0; -1 0 1] && op.translation == [1 / 2, 0, 1 / 3]
        @test op(SVector(0.1, 0.2, 0.3)) ≈ [0.6, -0.2, 0.2 + 1 / 3]
        @test SymOp("x,y,z").rotation == SymOp().rotation == I
        for bad in ("x,y", "x,y,z,x", "x,y,w", "x,x,z", "x,y,1/0+z", "x,y,1/2/3+z", "x,y,1.2.3+z", ""); @test_throws ArgumentError SymOp(bad); end
    end

    @testset "$name" for name in MINERALS
        c = read_crystal(path(name)); b = only(read_cif(path(name)))
        # the density and the volume that the database worked out for itself
        @test density(c) / 1000 ≈ cif_number(only(b["_exptl_crystal_density_diffrn"])) rtol = 2e-3
        @test volume(c) ≈ cif_number(only(b["_cell_volume"])) rtol = 1e-4
        @test all(cell_parameters(c) .≈ [cif_number(only(b["_cell_" * k])) for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")])
        # every operation maps the crystal onto itself, and in space turns without stretching
        same(p, q) = CrystalStructures.periodic_distance(c.lattice, p, q) < 0.05
        @test all(op -> all(s -> any(q -> same(op(s.position), q.position) && q.species == s.species, c.sites), c.sites), c.symmetry)
        @test all(R -> R * R' ≈ I, point_group(c))
    end

    @testset "planes" begin
        c = read_crystal(path("halite")); a = c.lattice[1, 1]
        @test plane_spacing(c, (1, 1, 1)) ≈ a / √3
        @test plane_normal(c, (1, 1, 0)) ≈ [1, 1, 0] / √2
        @test length.(equivalent_planes.(Ref(c), [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3)])) == [3, 6, 4, 24]
        @test length(equivalent_planes(read_crystal(path("calcite")), (1, 0, 4))) == 3       # its three cleavages
        q = read_crystal(path("quartz"))
        @test length(equivalent_planes(q, (1, 0, 1))) == length(equivalent_planes(q, (0, 1, 1))) == 3 && isdisjoint(equivalent_planes(q, (1, 0, 1)), equivalent_planes(q, (0, 1, 1)))      # r and z differ
    end

    @testset "what is drawn" begin
        around(c) = (n = zeros(Int, length(c.sites)); for p in contacts(c); n[p.i] += 1; n[p.j] += 1; end; n)
        count_at(name, el) = (c = read_crystal(path(name)); n = around(c); unique(n[i] for i in eachindex(n) if symbol(main_species(c.sites[i])) == el))
        @test count_at("halite", "Na") == [6] && count_at("sphalerite", "Zn") == [4] && count_at("quartz", "Si") == [4]
        @test count_at("calcite", "Ca") == [6] && count_at("calcite", "C") == [3]
        @test count_at("anhydrite", "S") == [4] && count_at("anhydrite", "Ca") == [8]         # no line from Ca to S
        @test count_at("spinel", "Mg") == [4] && count_at("spinel", "Al") == [6]
        d = drawing(read_crystal(path("halite")); complete=false)
        @test length(d.sites) == 27 && length(d.bonds) == 54 && length(d.edges) == 12          # 3 × 3 × 3 atoms
        @test isempty(d.polyhedra)                                                             # Cl is at the middle: no Na of the block has all its neighbours in it
        d = drawing(read_crystal(path("halite")))
        @test length(d.polyhedra) == 14 && all(p -> length(p.faces) == 8 && all(==(3) ∘ length, p.faces), d.polyhedra)      # octahedra
        d = drawing(read_crystal(path("halite")); cells=(2, 1, 1), complete=false)
        @test length(d.sites) == 45 && length(d.edges) == 20
        @test_throws ArgumentError drawing(read_crystal(path("halite")); cells=(0, 1, 1))
        cube = [SVector{3,Float64}(x, y, z) for x in 0:1 for y in 0:1 for z in 0:1]
        @test length(hull(cube)) == 6 && all(==(4) ∘ length, hull(cube)) && isempty(hull(cube[1:4]))
        # a metal has no anion: all neighbours are joined
        a = 3.6; copper = Crystal("copper", [a 0 0; 0 a 0; 0 0 a], [Site(SVector(p...), Species("Cu")) for p in ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))])
        @test all(==(12), around(copper)) && isempty(drawing(copper).polyhedra)
    end

    @testset "files that lack something" begin
        text(; ops="_symmetry_equiv_pos_as_xyz 'x,y,z'", x="0", angle="90", more="") = "data_t\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n_cell_angle_alpha $angle\n_cell_angle_beta 90\n_cell_angle_gamma 90\n$ops\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nNa1 $x 0 0\n$more"
        @test length(parse_crystal(text()).sites) == 1 && parse_crystal(text()).name == "t"
        @test length(parse_crystal(text(; ops="_space_group_IT_number 1")).symmetry) == 1
        for bad in (text(; ops=""), text(; ops="_space_group_IT_number 225"), text(; x="?"), text(; angle="0"), text(; more="K1 0 0 0\n"), "data_t\n_a 1", "")
            @test_throws ArgumentError parse_crystal(bad)
        end
        @test_throws ArgumentError parse_crystal(text(); block=2)
    end

    @testset "AtomsBase" begin
        c = read_crystal(path("sphalerite")); s = FastSystem(c)
        @test length(s) == 8
        back = Crystal(s; name="Sphalerite")
        @test back.lattice ≈ c.lattice && density(back) ≈ density(c) && composition(back) == composition(c)
        @test_throws ArgumentError FastSystem(read_crystal(path("spinel")))
        @test length(FastSystem(read_crystal(path("spinel")); shared=:main)) == 56
    end
    @testset "Plots recipe" begin
        r = RecipesBase.apply_recipe(Dict{Symbol,Any}(), read_crystal(path("spinel")))
        @test length(r) == 5 && sort([x.plotattributes[:label] for x in r]) == ["", "", "Al/Mg", "Mg/Al", "O"]
    end
end
