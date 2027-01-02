using CrystalStructures, LinearAlgebra, Random, Test
using CrystalStructures: COD, tokenize, cif_number, element_of, hull
using StaticArrays: SVector, SMatrix
using AtomsBase: FastSystem, FlexibleSystem
using Downloads: Downloads
using RecipesBase: RecipesBase

RecipesBase.is_key_supported(::Symbol) = true          # Plots defines this

path(name) = joinpath(dirname(@__DIR__), "data", "$name.cif")
const MINERALS = String.(minerals())

# a format, a rule and a type of a user's own
struct Cube <: FileFormat end
CrystalStructures.parse_crystal(text::String, ::Cube) = Crystal("cube", SMatrix{3, 3}(parse(Float64, text) * I), [Site(zeros(SVector{3}), Species("Cu"))])
struct OnlyOxygen <: ContactRule end
CrystalStructures.limit(::OnlyOxygen, a::Site, b::Site) = symbol(main_species(a)) == symbol(main_species(b)) == "O" ? 3.0 : 0.0
struct Supercell <: AbstractCrystal
    of::Crystal
end
CrystalStructures.lattice(c::Supercell) = c.of.lattice * SMatrix{3, 3}(2I)
CrystalStructures.sites(c::Supercell) = [Site((s.position + SVector(i, j, k)) / 2, s.species) for s in c.of.sites for i in 0:1 for j in 0:1 for k in 0:1]
CrystalStructures.symmetry(::Supercell) = [SymOp()]

elements(formula) = Dict(String(m[1]) => isempty(m[2]) ? 1.0 : parse(Float64, m[2]) for m in eachmatch(r"([A-Z][a-z]?)([\d.]*)", formula))

@testset verbose=true "CrystalStructures.jl" begin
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
        for bad in ("x,y", "x,y,z,x", "x,y,w", "x,x,z", "x,y,1/0+z", "x,y,1/2/3+z", "x,y,1.2.3+z", "")
            @test_throws ArgumentError SymOp(bad)
        end
    end

    @testset "symmetry operations as text" begin
        @test SymOp("x,2x-y,z") == SymOp("x,2*x-y,z") == SymOp([1 0 0; 2 -1 0; 0 0 1], [0, 0, 0])
        @test all(s -> string(SymOp(s)) == s, ("x,2x-y,z", "-y+1/2,x+2/3,-z+1/24", "x-1/4,y+2,z"))
        @test repr(SymOp("x+1/2,-y,z")) == "SymOp(\"x+1/2,-y,z\")"
        @test string(SymOp([1 0 0; 0 1 0; 0 0 1], [4e-5, 0.123456789, 0])) == "x+0.000040000,y+0.123456789,z"
        @test all(s -> (@test_throws ArgumentError SymOp(s); true), ("2*,y,z", "1/2x,y,z", "x,y,z/2", "x,y", "x,y,z,x", "x,x+2y,z", "1/0+x,y,z", "x,y,w"))
        # skewed axes and an origin that is a little off, through a file
        for c in (Crystal(:halite) * [1 2 0; 0 1 0; 0 0 1], Crystal(:quartz) + [1e-4, 0, 0])
            back = parse_crystal(sprint(write_crystal, c, CIF()))
            @test length(back.sites) == length(c.sites) && Set(op.rotation for op in back.symmetry) == Set(op.rotation for op in c.symmetry)
        end
    end
    @testset "products of symmetry operations" begin
        screw = SymOp("-x,-y,z+1/2")
        @test screw^2 == SymOp("x,y,z+1") && screw^0 == one(SymOp) == one(screw) && screw^-1 == inv(screw) == SymOp("-x,-y,z-1/2")
        x = SVector(0.13, 0.29, 0.41)
        for name in (:quartz, :calcite, :spinel, :diopside)
            c = Crystal(name)
            found(op) = any(o -> o.rotation == op.rotation && CrystalStructures.periodic_distance(c.lattice, o.translation, op.translation) < 1e-6, c.symmetry)
            ops = c.symmetry[1:min(end, 48)]
            @test all((a * b)(x) ≈ a(b(x)) for a in ops, b in ops) && all(found(a * b) for a in ops, b in ops)
            @test all(a -> inv(a)(a(x)) ≈ x && found(inv(a)) && isapprox(a * inv(a), one(a); atol=1e-12), ops)
        end
        @test_throws ArgumentError inv(SymOp(SMatrix{3, 3}(2, 0, 0, 0, 1, 0, 0, 0, 1), zeros(SVector{3})))
    end

    @testset "each structure" begin
        @testset "$name" for name in MINERALS
            c = read_crystal(path(name))
            b = only(filter(b -> haskey(b, "_atom_site_fract_x"), read_cif(path(name))))
            # the volume and the density that the database worked out for itself
            # and the composition: what is missing from the sites can only be hydrogen, and is all that is missing from the density
            formula = elements(only(b["_chemical_formula_sum"]))
            found = Dict(symbol(z) => n for (z, n) in composition(c))
            heavy = setdiff(keys(formula), ("H", "D"))
            cells = sum(found[e] for e in heavy) / sum(formula[e] for e in heavy)
            @test issetequal(setdiff(keys(found), ("H", "D")), heavy) && all(e -> isapprox(found[e], cells * formula[e]; rtol=0.05, atol=0.03cells), heavy)
            heavy_h = get(formula, "D", 0.0) * cells          # deuterium of samples for neutrons, which we read as hydrogen
            missing_h = get(formula, "H", 0.0) * cells + heavy_h - get(found, "H", 0.0)
            haskey(b, "_exptl_crystal_density_diffrn") && @test isapprox(density(c) / 1000 + (missing_h * 1.008 + heavy_h * 1.006) / 0.6022141 / volume(c), cif_number(only(b["_exptl_crystal_density_diffrn"])); rtol=4e-3)
            name == "chloritoid" || @test (missing_h > 0.6 * (cells * get(formula, "H", 0.0) + heavy_h)) == (Symbol(name) in CrystalStructures.WITHOUT_HYDROGEN)     # (its formula leaves them out too)
            # no two atoms in one place: C and O are 1.2 Å apart, nothing but hydrogen is nearer
            solid = [s.position for s in c.sites if sum(q.occupancy for q in s.species) > 0.995 && !CrystalStructures.ishydrogen(s)]
            @test all(CrystalStructures.periodic_distance(c.lattice, solid[i], solid[j]) > 1.1 for i in eachindex(solid) for j in 1:i-1)
            @test volume(c) ≈ cif_number(only(b["_cell_volume"])) rtol = 2e-4 atol = 0.05          # some files round to 0.1 Å³
            @test all(cell_parameters(c) .≈ [cif_number(only(b["_cell_" * k])) for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")])
            # every operation maps the crystal onto itself, and in space turns without stretching
            same(p, q) = CrystalStructures.periodic_distance(c.lattice, p, q) < 0.05
            @test all(op -> all(s -> any(q -> same(op(s.position), q.position) && q.species == s.species, c.sites), c.sites), c.symmetry)
            @test all(R -> R * R' ≈ I, point_group(c))
        end
    end

    @testset "library" begin
        @test issorted(minerals()) && allunique(minerals()) && length(minerals()) == 467 && length(minerals(hydrogen=true)) == 431
        for name in minerals()
            c = Crystal(name)
            @test !isempty(c.reference) && c.sites == read_crystal(path(name)).sites
            @test lowercase(c.name) == string(name)
        end
        @test Crystal(:halite).doi == "10.2138/am-2004-0124" && Crystal(:quartz).doi == "10.3749/canmin.46.5.1501"
        # forms that exist only when hot or squeezed
        @test temperature(Crystal(:iron_fcc)) == 1189 && pressure(Crystal(:iron_hcp)) ≈ 61e9 && pressure(Crystal(:post_perovskite)) ≈ 116e9
        @test density(Crystal(:iron_hcp)) > density(Crystal(:iron)) > density(Crystal(:iron_fcc))
        @test_throws ArgumentError Crystal(:unobtainium)
        @test CrystalStructures.url(COD(9000107)) == "https://www.crystallography.net/cod/9000107.cif"
        @test_throws ArgumentError COD(12)
        @test hasmethod(read_crystal, Tuple{COD}) && !hasmethod(read_crystal, Tuple{Int})      # with Downloads
    end

    @testset "planes and directions" begin
        c = read_crystal(path("halite"))
        a = c.lattice[1, 1]
        @test spacing(c, Plane(1, 1, 1)) ≈ a / √3 && norm(cartesian(c, Direction(1, 1, 0))) ≈ a * √2
        @test normalize(c, Plane(1, 1, 0)) ≈ [1, 1, 0] / √2
        @test length.(equivalents.(Ref(c), [Plane(1, 0, 0), Plane(1, 1, 0), Plane(1, 1, 1), Plane(1, 2, 3)])) == [3, 6, 4, 24]
        @test angle(c, Plane(1, 0, 0), Plane(1, 1, 1)) ≈ acosd(1 / √3) && angle(c, Plane(1, 1, 1), Direction(1, 1, 1)) ≈ 90
        @test angle(c, Direction(1, -1, 0), Plane(1, 1, 1)) ≈ 0 atol = 1e-6
        @test string(Plane(1, 0, -1)) == "(1 0 -1)" && string(Direction(1, 0, 0)) == "[1 0 0]"
        k = read_crystal(path("calcite"))
        cleavage = equivalents(k, Plane(1, 0, 4))
        @test length(cleavage) == 3 && Plane(1, 0, -1, 4) == Plane(1, 0, 4)
        @test min(abs(angle(k, cleavage[1], cleavage[2]) - 74.9), abs(angle(k, cleavage[1], cleavage[2]) - 105.1)) < 0.2     # the cleavage rhombohedron
        @test_throws ArgumentError Plane(1, 0, 0, 4)
        q = read_crystal(path("quartz"))
        r, z = equivalents(q, Plane(1, 0, 1)), equivalents(q, Plane(0, 1, 1))
        @test length(r) == length(z) == 3 && isdisjoint(r, z)      # the two rhombohedra differ
        @test length(equivalents(q, Direction(1, 0, 0))) == 3
        # all planes down to a spacing: halite by hand, and none of a kind missing or there twice
        @test planes(c, a / 2) == [Plane(1, 0, 0), Plane(2, 0, 0), Plane(1, 1, 0), Plane(1, 1, 1)]
        all_planes = reduce(vcat, equivalents.(Ref(q), planes(q, 1.2)))
        every = [Plane(h, k, l) for l in -6:6 for k in -6:6 for h in -6:6 if (h, k, l) != (0, 0, 0)]
        @test allunique(all_planes) && 2length(all_planes) == count(p -> spacing(q, p) >= 1.2, every)
        @test_throws ArgumentError planes(c, 0)
    end

    @testset "arithmetic of crystals" begin
        for name in (:quartz, :albite, :spinel, :calcite, :tremolite)
            c = Crystal(name)
            holds(c) = all(op -> CrystalStructures.holds(c, op), c.symmetry)
            joined(c) = length(contacts(c)) / length(c.sites)
            for M in ([2 0 0; 0 1 0; 0 0 1], [1 1 0; -1 1 0; 0 0 1], [2 1 0; 0 1 3; 1 0 -1], [0 1 0; 1 0 0; 0 0 1])
                b = c * M
                n = abs(round(Int, det(M)))
                @test length(b.sites) == n * length(c.sites) && volume(b) ≈ n * volume(c) && density(b) ≈ density(c) && b.reference == c.reference
                @test holds(b) && length(b.symmetry) % n == 0 && allunique(b.symmetry) && joined(b) ≈ joined(c)
            end
            @test c * (1, 1, 1) == c * I(3) && (c * (1, 1, 1)).lattice == c.lattice && length((c * (2, 2, 2)).symmetry) == 8length(c.symmetry)
            R = rotation([1, 2, 3], 40)
            t = R * c
            @test holds(t) && length(t.symmetry) == length(c.symmetry) && all(cell_parameters(t) .≈ cell_parameters(c)) && t.sites == c.sites
            @test cartesian(t, Plane(1, 0, 2)) ≈ R * cartesian(c, Plane(1, 0, 2))
            N = [2 1 0; 0 1 3; 1 0 -1]
            P = [1 1 0; 0 1 0; 0 0 2]
            @test (R * c * N).lattice ≈ (R * (c * N)).lattice && ((c * N) * P).lattice ≈ (c * (N * P)).lattice && holds((c * N) * P)
            m = c + [0.3, 1.1, -0.7]
            @test holds(m) && joined(m) ≈ joined(c) && all(((p, q),) -> CrystalStructures.periodic_distance(c.lattice, p.position, q.position) < 1e-9, zip((m - [0.3, 1.1, -0.7]).sites, c.sites))
            @test volume((I + 0.01 * [1 0 0; 0 1 0; 0 0 1]) * c) ≈ 1.01^3 * volume(c)
        end
        s = Crystal(:spinel)
        @test length((Diagonal([1, 1, 1.01]) * s).symmetry) == 64 && length((Diagonal([1, 1.02, 1.01]) * s).symmetry) == 32 && length((1.01I * s).symmetry) == 192
        @test rotation([0, 0, 1], 90) * [1, 0, 0] ≈ [0, 1, 0] && rotation(s, Direction(1, 1, 1), 120) * s.lattice[:, 1] ≈ s.lattice[:, 2]
        @test_throws ArgumentError s * (0, 1, 1)
        @test_throws ArgumentError Diagonal([1, 1, 0.0]) * s
        @test Crystal <: AbstractStructure{3} && AbstractCrystal === AbstractStructure{3}
    end

    @testset "laws of the notation" begin
        # whether two structures have the same atoms in the same places
        function same(a, b)
            P, Q = [collect(atoms(x ∩ Ball(9, [0.3, 0.2, 0.1]))) for x in (a, b)]
            element(x, p) = main_species(sites(x)[p.site]).number
            length(P) == length(Q) && all(p -> any(q -> norm(p.position - q.position) < 1e-6 && element(a, p) == element(b, q), Q), P)
        end
        F, G = rotation([1, 2, 3], 35), I + [0.02 0.01 0; 0 -0.01 0; 0 0 0.03]
        M, N = [1 1 0; -1 1 0; 0 0 1], [1 0 1; 0 2 0; 0 0 1]
        v = [0.7, -0.4, 1.1]
        for c in (Crystal(:quartz), Crystal(:albite))
            @test same((F * G) * c, F * (G * c)) && same(c * (M * N), (c * M) * N) && same((F * c) * M, F * (c * M))
            @test same(F * (c + v), F * c + F * v) && same(c * M, c) && !same(F * c, c)
            @test natoms(F * (c ∩ Ball(6))) == natoms((F * c) ∩ (F * Ball(6)))
            @test cartesian(F * c, Plane(2, 1, 3)) ≈ F * cartesian(c, Plane(2, 1, 3))
        end
        for name in (:quartz, :spinel, :epidote)
            c = Crystal(name)
            ops = symmetry(c)[1:min(end, 48)]
            p, d = Plane(2, 1, 3), Direction(1, 2, 3)
            @test all((a * b)(x) == a(b(x)) for a in ops, b in ops, x in (p, d))
            @test all(dot(op(p).indices, op(d).indices) == dot(p.indices, d.indices) for op in ops)
            # as the operation does in space
            W(op) = lattice(c) * op.rotation * inv(lattice(c))
            @test all(cartesian(c, op(x)) ≈ W(op) * cartesian(c, x) for op in ops, x in (p, d))
        end
    end
    @testset "primitive and conventional cells" begin
        for name in Symbol.(MINERALS)          # every structure: there and back, with nothing lost
            c = Crystal(name)
            p, q = primitive(c), conventional(c)
            r = conventional(p)
            n = length(point_group(c))
            centred = count(op -> op.rotation == I, c.symmetry)
            @test length(p.sites) * centred == length(c.sites) && volume(p) * centred ≈ volume(c) && density(p) ≈ density(c) && p.reference == c.reference
            @test length(point_group(p)) == length(point_group(q)) == length(point_group(r)) == n && all(op -> CrystalStructures.holds(p, op), p.symmetry)
            @test volume(q) ≈ volume(r) && length(q.sites) == length(r.sites) && det(p.lattice) > 0 && det(q.lattice) > 0 && det(r.lattice) > 0
            @test primitive(p) === p && conventional(q) === q
        end
        for (name, n) in (:spinel => 4, :halite => 4, :almandine => 2, :calcite => 3, :quartz => 1, :zircon => 2, :anhydrite => 2, :albite => 2, :diopside => 2)
            @test volume(Crystal(name)) ≈ n * volume(primitive(Crystal(name)))
        end
        same(a, b) = all(isapprox.(cell_parameters(a), cell_parameters(b); rtol=1e-6))
        for name in (:halite, :spinel, :almandine, :calcite, :quartz, :zircon, :rutile, :beryl)          # cells that leave no choice come back as they were
            c = Crystal(name)
            M = [1 1 0; 0 1 0; 1 0 1]
            @test same(conventional(primitive(c)), c) && same(conventional(c * M), c) && same(conventional(rotation([1, 2, 3], 40) * primitive(c)), c)
        end
        m = conventional(primitive(Crystal(:diopside)))
        @test cell_parameters(m)[4] ≈ 90 && cell_parameters(m)[6] ≈ 90 && cell_parameters(m)[5] >= 90
        # found from the atoms: without listed symmetry, and in a supercell
        h = Crystal(:halite)
        bare = Crystal(h; symmetry=[SymOp()])
        @test length(primitive(bare).sites) == 2 && length(primitive(bare * (2, 3, 1)).sites) == 2 && conventional(h * (2, 3, 1)).lattice ≈ h.lattice
        @test natoms(Slab(bare, Plane(1, 1, 1), 10.0)) == natoms(Slab(h, Plane(1, 1, 1), 10.0))
        one = Crystal(bare * (2, 1, 1); sites=[i == 1 ? Site(s.position, Species("K")) : s for (i, s) in enumerate((bare * (2, 1, 1)).sites)])
        @test primitive(one) === one          # one other atom, and it repeats no sooner
        # the plane keeps its spacing
        c = Crystal(:spinel)
        k = primitive_axes(c)' * [1, 1, 1]
        k = Int.(k .* lcm(denominator.(k)...))
        k = k .÷ gcd(k...)
        @test abs(rem(spacing(c, Plane(1, 1, 1)) / spacing(primitive(c), Plane(k...)), 1, RoundNearest)) < 1e-9
        # an element listed twice on a site counts once
        a = Site(zeros(SVector{3}), [Species("Fe", 0.3), Species("Mg", 0.5), Species("Fe", 0.2)])
        @test CrystalStructures.unlike(a, a) == 0 && CrystalStructures.unlike(a, Site(zeros(SVector{3}), [Species("Fe", 0.5), Species("Mg", 0.5)])) < 1e-12
        for name in (:schorl, :arfvedsonite)
            c = Crystal(name)
            @test all(op -> CrystalStructures.holds(c, op), c.symmetry)
        end
    end

    @testset "finding symmetry" begin
        near(c, a, b) = a.rotation == b.rotation && CrystalStructures.periodic_distance(c.lattice, a.translation, b.translation) < 0.02
        bare(c) = Crystal(c; symmetry=[SymOp()])
        rng = Xoshiro(2)
        for name in Symbol.(MINERALS)          # just what the file lists
            c = Crystal(name)
            ops = find_symmetry(bare(c))
            @test length(ops) == length(c.symmetry) && all(a -> any(b -> near(c, a, b), c.symmetry), ops)
        end
        for name in (:quartz, :spinel, :calcite, :zircon, :albite, :diopside, :beryl, :almandine)
            c = Crystal(name)
            n = length(c.symmetry)
            centred = count(op -> op.rotation == I, c.symmetry)
            moved = rotation(randn(rng, 3), 50) * bare(c) + [1.3, 0.2, 2.1]
            @test length(find_symmetry(moved)) == n && all(op -> CrystalStructures.holds(moved, op), find_symmetry(moved))
            p = primitive(bare(c))
            @test length(find_symmetry(p)) * centred == n
            @test volume(conventional(Crystal(p; symmetry=find_symmetry(p)))) ≈ volume(conventional(c))
            # atoms that are slightly off, as after relaxing
            shaken = Crystal(p; sites=[Site(s.position + inv(p.lattice) * 0.0015normalize(randn(rng, 3)), s.species) for s in p.sites])
            @test length(find_symmetry(shaken)) * centred == n && length(find_symmetry(shaken; tolerance=1e-5)) == 1
        end
        # shaken atoms and a strained cell, moved back
        exact(c, a, b) = a.rotation == b.rotation && CrystalStructures.periodic_distance(c.lattice, a.translation, b.translation) < 1e-10
        for name in (:quartz, :spinel, :calcite, :albite, :diopside, :almandine)
            c = Crystal(name) + [0.31, 0.17, 0.23]
            strain = I + 2e-4 * Symmetric(randn(rng, 3, 3))
            off = Crystal(strain * c; sites=[Site(s.position + inv(c.lattice) * 0.003normalize(randn(rng, 3)), s.species) for s in c.sites], symmetry=[SymOp()])
            s = symmetrize(off; tolerance=0.03)
            @test length(s.symmetry) == length(c.symmetry) && all(op -> CrystalStructures.holds(s, op; tolerance=1e-10), s.symmetry)
            @test all(any(o -> exact(s, a * b, o), s.symmetry) for a in s.symmetry[1:min(end, 24)], b in s.symmetry)
            @test all(CrystalStructures.periodic_distance(s.lattice, a.position, b.position) < 0.01 for (a, b) in zip(s.sites, off.sites)) && [q.species for q in s.sites] == [q.species for q in c.sites]
            @test norm(s.lattice - off.lattice) < 1e-3 * norm(off.lattice) && issymmetric(round.(s.lattice / off.lattice; digits=10))
            @test length.(orbits(s)) == length.(orbits(c)) && SpaceGroup(s).number == SpaceGroup(c).number
            again = symmetrize(s)
            @test again.lattice ≈ s.lattice && all(a.position ≈ b.position for (a, b) in zip(again.sites, s.sites))
        end
        kinds(name) = [(symbol(Crystal(name).sites[o[1]].species[1]), length(o)) for o in orbits(Crystal(name))]
        @test sort(kinds(:quartz)) == [("O", 6), ("Si", 3)] && sort(kinds(:spinel)) == [("Al", 16), ("Mg", 8), ("O", 32)]
        @test all(n -> sort(reduce(vcat, orbits(Crystal(n)))) == eachindex(sites(Crystal(n))), (:albite, :beryl, :talc))
        # a mirror makes the other hand of quartz, which has another space group and stays through files
        q = Crystal(:quartz)
        other = Diagonal([1, 1, -1]) * q
        @test SpaceGroup(q).number == 154 && SpaceGroup(other).number == 152 && SpaceGroup(q * [1 0 0; 0 1 0; 0 0 -1]).number == 154
        @test SpaceGroup(parse_crystal(sprint(write_crystal, other, CIF()))).number == 152
        @test_throws ArgumentError solid_solution(q => 1, parse_crystal(sprint(write_crystal, other, CIF())) => 1)
        # the space group in a file
        text = sprint(write_crystal, Crystal(:spinel), CIF())
        @test occursin("_space_group_IT_number 227\n", text) && occursin("'F d -3 m :", text)
        @test length(symmetry(parse_crystal(replace(text, "_space_group_symop_operation_xyz" => "_gone")))) == 192
        @test occursin("_space_group_IT_number 2\n", sprint(write_crystal, Crystal(:albite), CIF()))          # C -1, which is not in the table
        text = sprint(write_crystal, Crystal(:quartz) + [0.3, 0.2, 0.1], CIF())
        @test occursin("_space_group_IT_number 154\n", text) && !occursin("H-M", text)
        h = Crystal(:halite)
        @test length(find_symmetry(h * (2, 1, 1))) == 192 ÷ 3 * 2          # a square prism of two cubes
        @test length(find_symmetry(Diagonal([1, 1, 1.01]) * h)) == 64
        @test length(find_symmetry(Crystal("nothing", h.lattice, Site[]))) == 48
        # a file without symmetry
        q = parse_crystal(sprint(write_crystal, Crystal(:quartz), POSCAR()), POSCAR())
        @test length(symmetry(q)) == 6 && length(equivalents(q, Plane(1, 0, 1))) == 3
        @test_throws ArgumentError find_symmetry(h; tolerance=0)
    end

    @testset verbose=true "space groups" begin
        # a cell with no more symmetry than the group asks for, and three kinds of atoms where nothing is special
        function cell(g)
            a, b, c, α, β, γ = 7.1, 8.3, 9.7, 82.0, 97.0, 104.0
            n = g.number
            n > 2 && (α = β = γ = 90.0)
            if 3 <= n <= 15
                unique = first(o for o in symmetry(g) if o.rotation != I && o.rotation != -I).rotation
                axis = findfirst(k -> count(!iszero, unique[k, :]) == 1 && unique[k, k] == tr(unique) * -1, 1:3)
                axis == 1 ? (α = 97.0) : axis == 2 ? (β = 97.0) : (γ = 97.0)
            elseif 75 <= n <= 142
                b = a
            elseif 143 <= n <= 194
                b = a
                g.choice == "R" ? (c = a; α = β = γ = 78.0) : (γ = 120.0)
            elseif n >= 195
                b = c = a
            end
            CrystalStructures.lattice_matrix(a, b, c, α, β, γ)
        end
        function example(g)
            places = (("C", [0.137, 0.291, 0.083]), ("N", [0.412, 0.063, 0.226]), ("O", [0.271, 0.189, 0.377]))
            ops = symmetry(g)
            Crystal(g.name, cell(g), [Site(mod.(op(SVector{3}(x)), 1), Species(e)) for (e, x) in places for op in ops], ops)
        end
        table = CrystalStructures.settings()
        @testset "names" begin
            @test length(table) == 530 && sort(unique(g.number for g in table)) == 1:230
            @test all(g -> SpaceGroup(isempty(g.choice) ? g.name : string(g.name, " :", g.choice)).hall == g.hall, table)
            # old names that are one now: their operations are those of the first with the axes a and b exchanged
            swap(op) = SymOp(op.rotation[SVector(2, 1, 3), SVector(2, 1, 3)], op.translation[SVector(2, 1, 3)])
            for (a, b) in (("C m m a", "C m m b"), ("C c c a :1", "C c c b :1"), ("C c c a :2", "C c c b :2"))
                @test Set(swap.(symmetry(SpaceGroup(a)))) == Set(symmetry(SpaceGroup(b)))
            end
            @test Set(symmetry(SpaceGroup("C m m a"))) != Set(symmetry(SpaceGroup("C m m b"))) && SpaceGroup("B b c b :1").choice == "1bca"
            @test_throws ArgumentError SpaceGroup("B b c b")
            @test all(n -> SpaceGroup(n).number == n, 1:230)
            for (name, n) in ("P 21/c" => 14, "P21/n" => 14, "P 1 21/a 1" => 14, "C2/m" => 12, "P b n m" => 62, "C m c a" => 64, "Fm3m" => 225, "I a 3 d" => 230, "R -3 c :H" => 167, "R 3 m R" => 160, "F d -3 m Z" => 227, "P 63/m m c" => 194, "C -1" => 2, "P 43 21 2" => 96)
                @test SpaceGroup(name).number == n
            end
            @test SpaceGroup("P 21/n").name == "P 1 21/n 1" && SpaceGroup(227).choice == "2" && SpaceGroup(167).choice == "H" && length(symmetry(SpaceGroup(225))) == 192
            for bad in ("F d -3 m", "R -3 c", "P 7", "nonsense", "")
                @test_throws ArgumentError SpaceGroup(bad)
            end
            @test_throws ArgumentError SpaceGroup(231)
        end
        for (system, numbers) in ("triclinic" => 1:2, "monoclinic" => 3:15, "orthorhombic" => 16:74, "tetragonal" => 75:142, "trigonal" => 143:167, "hexagonal" => 168:194, "cubic" => 195:230)
            @testset "$system" begin
                @testset "$n $(SpaceGroup(n).name)" for n in numbers
                    for g in filter(g -> g.number == n, table)          # every setting: a group, and found again in a crystal that has it
                        c = example(g)
                        @test all(op -> CrystalStructures.holds(c, op), c.symmetry) && CrystalStructures.isgroup(c, c.symmetry, 0.01)
                        @test SpaceGroup(c).number == n
                    end
                    # the usual setting once more, from the atoms alone, turned and with another cell and origin
                    c = example(SpaceGroup(n))
                    p = primitive(Crystal(c; symmetry=[SymOp()]))
                    m = rotation([1, 2, 3], 40) * p + [0.7, 1.9, 3.1]
                    ops = find_symmetry(m)
                    @test length(ops) * length(c.sites) == length(c.symmetry) * length(p.sites)
                    @test SpaceGroup(Crystal(m; symmetry=ops)).number == n
                end
            end
        end
        @testset "of the minerals" begin
            for (name, n) in (:quartz => 154, :calcite => 167, :halite => 225, :spinel => 227, :albite => 2, :diopside => 15, :forsterite => 62, :zircon => 141, :muscovite => 15, :beryl => 192, :almandine => 230)
                @test SpaceGroup(Crystal(name)).number == n
            end
            @test all(n -> SpaceGroup(Crystal(n)) isa SpaceGroup, Symbol.(MINERALS))
            # files that only name their group
            for name in ("quartz", "calcite", "spinel", "albite", "muscovite", "olivine", "zircon", "talc")
                isfile(path(name)) || continue
                text = replace(read(path(name), String), r"_(space_group_symop_operation_xyz|symmetry_equiv_pos_as_xyz)" => "_gone")
                b, c = parse_crystal(text), Crystal(Symbol(name))
                @test length(b.sites) == length(c.sites) && length(b.symmetry) == length(c.symmetry) && density(b) ≈ density(c)
            end
        end
    end

    @testset "displacements, temperature and pressure" begin
        c = Crystal(:periclase)
        @test temperature(c) == 297.15 && pressure(c) == 1e5 && all(d -> d ≈ 0.00431I || d ≈ 0.00469I, displacements(c))
        @test occursin("at 297.15 K and 100000.0 Pa", sprint(show, MIME"text/plain"(), c))
        @test temperature(Crystal(:ice)) == 100 && pressure(Crystal(:ice)) == 1e5 && pressure(Crystal(:siderite)) == 2e7          # given in the title only
        # room conditions where a file does not say, but not for two that are known to be colder
        @test temperature(Crystal(:quartz)) == 293.15 && pressure(Crystal(:quartz)) == 1e5
        @test temperature(Crystal(:ikaite)) == 248.15 && temperature(Crystal(:hydrohalite)) == 105
        @test all(n -> temperature(Crystal(n)) >= 0 && pressure(Crystal(n)) >= 0, minerals())
        @test all(iszero, displacements(Crystal(:halite)))
        # quartz: the tensor of Si along a, by hand
        q = Crystal(:quartz)
        k = findfirst(s -> main_species(s).number == 14 && isapprox(s.position, [0.47, 0, 0.66667]), sites(q))
        reciprocal = cartesian(q, Plane(1, 0, 0))
        @test dot(reciprocal, displacements(q)[k] * reciprocal) / dot(reciprocal, reciprocal) ≈ 0.00733 rtol=0.01
        # every tensor is possible, and turned by the symmetry as the site is
        for name in (:quartz, :calcite, :albite, :forsterite, :cinnabar, :anatase, :pyrope, :leucite)
            c = symmetrize(Crystal(name))
            @test all(d -> eigmin(Symmetric(Matrix(d))) > 0, displacements(c))
            fits = true
            for op in symmetry(c), s in sites(c)
                other = argmin(q -> CrystalStructures.periodic_distance(lattice(c), op(s.position), q.position), sites(c))
                fits &= op.rotation * s.displacement * op.rotation' ≈ other.displacement
            end
            @test fits
            # they go with the crystal: another cell, turned, moved, and through a file
            R = rotation([1, 2, 3], 40)
            @test displacements(c * (2, 1, 1))[1:2] ≈ displacements(c)[[1, 1]]
            @test displacements(R * c + [0.3, 0.1, 0.7])[1] ≈ R * displacements(c)[1] * R'
            back = parse_crystal(sprint(write_crystal, c, CIF()))
            @test all(s -> isapprox(displacements(back)[argmin([CrystalStructures.periodic_distance(lattice(c), s.position, q.position) for q in sites(back)])], lattice(c) * s.displacement * lattice(c)'; atol=1e-5), sites(c))
            @test isequal((temperature(back), pressure(back)), (temperature(c), pressure(c)))
        end
        @test sum(tr, displacements(primitive(Crystal(:calcite)))) ≈ sum(tr, displacements(Crystal(:calcite))) / 3
        # mixtures, whole atoms, slabs and tilings keep them; only what all endmembers know is known of a mixture
        fo, fa = Crystal(:forsterite), Crystal(:fayalite)
        mix = Crystal(fo + fa)
        @test tr(displacements(mix)[1]) ≈ (tr(displacements(fo)[1]) + tr(displacements(fa)[1])) / 2 rtol=0.02
        @test temperature(fo) != temperature(fa) && isnan(temperature(mix)) && temperature(Crystal(fo + fo)) == temperature(fo)
        @test all(iszero, displacements(Crystal(Crystal(:halite) + Crystal(:sylvite))))
        @test displacements(rand(Xoshiro(1), mix))[1] ≈ displacements(mix)[1]
        s = Crystal(Slab(q, Plane(0, 0, 1), 10))
        @test all(d -> any(e -> isapprox(tr(d), tr(e)), displacements(q)), displacements(s))
        t = Tiling([q], [1, 1])
        @test displacements(t)[1:9] ≈ displacements(q) && temperature(t) == temperature(q) && temperature(Tiling([Crystal(:periclase)], [1, 1])) == 297.15
        # B in place of U, the mean where a tensor cannot be, and rows without a value
        text(rows) = "data_x\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_cell_measurement_temperature '293(2) K'\n_cell_measurement_pressure 101.3(1)\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\n" * rows
        atoms = "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_B_iso_or_equiv\nSi1 0 0 0 0.8(1)\nO1 .5 .5 .5 ?\nO2 .5 0 .5 0.4\n"
        tensors = "loop_\n_atom_site_aniso_label\n_atom_site_aniso_B_11\n_atom_site_aniso_B_22\n_atom_site_aniso_B_33\n_atom_site_aniso_B_12\n_atom_site_aniso_B_13\n_atom_site_aniso_B_23\nSi1 1 2 3 0 0 0\nO1 -1 2 2 0 0 0\nO2 1 1 1 2 0 0\n"
        x = parse_crystal(text(atoms * tensors))
        @test 8 * π^2 * displacements(x) ≈ [Diagonal([1.0, 2, 3]), Diagonal([1.0, 1, 1]), Diagonal([0.4, 0.4, 0.4])]
        @test temperature(x) == 293 && temperature(parse_crystal(replace(text(atoms), "293(2) K" => "room"))) == 293.15 && pressure(x) ≈ 1.013e5
        @test 8 * π^2 * displacements(parse_crystal(text(atoms))) ≈ [0.8I(3), 0I(3), 0.4I(3)]
        @test iszero(displacements(parse_crystal(text(replace(atoms, "0.8(1)" => "fixed"))))[1])
        @test temperature(parse_crystal(replace(text(atoms), "_cell_measurement_temperature" => "_diffrn_ambient_temperature ?\n_cell_measurement_temperature"))) == 293
        # an atom for which it is not known takes that of its equals
        half = Crystal("half", 4.0I(3), [Site([0.0, 0, 0], [Species(14)], 0.01I(3) / 16), Site([0.5, 0.5, 0.5], [Species(14)])])
        @test displacements(symmetrize(half)) ≈ [0.01I(3), 0.01I(3)]
        # two elements on one site: the mean over their atoms
        both = "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\nSi1 0 0 0 0.25 0.01\nAl1 0 0 0 0.75 0.02\n"
        @test only(displacements(parse_crystal(text(both)))) ≈ 0.0175I(3)
    end

    @testset "bond valences" begin
        @test bond_valence("Si", 4, 1.624) ≈ 1 && bond_valence(:Fe, 3, 1.766) ≈ 1 && isnan(bond_valence("Fe", 9, 2.0)) && length(CrystalStructures.BOND_VALENCE) == 135
        q = Crystal(:quartz)
        v = valences(q)
        @test length(v) == 3 && all(x -> x.charge == 4 && abs(x.sum - 4) < 0.2, v) && valence_misfit(q) < 0.2
        d = [norm(q.lattice * (t.position + SVector(i, j, k) - q.sites[v[1].site].position)) for t in q.sites for i in -2:2 for j in -2:2 for k in -2:2 if symbol(main_species(t)) == "O"]
        @test v[1].sum ≈ sum(bond_valence("Si", 4, R) for R in d if R <= 3.5)
        @test valence_misfit(0.95I * q) > 0.5 && valence_misfit(1.05I * q) > 0.4 && valence_misfit(primitive(q * (2, 1, 1))) ≈ valence_misfit(q)
        m = Crystal(:magnetite)
        @test Set(round.(Int, [x.charge for x in valences(m)])) ⊆ Set((2, 3))
        @test isnan(valence_misfit(Crystal(:halite))) && isempty(valences(Crystal(:gold)))          # no oxygen
        # the library: those without partly filled sites, and not squeezed; a few are known to be rough or stretched
        full = [n for n in Symbol.(MINERALS) if all(s -> sum(q.occupancy for q in s.species) > 0.98, sites(Crystal(n))) && !(pressure(Crystal(n)) > 1e9)]
        x = [valence_misfit(Crystal(n)) for n in full]
        @test all(y -> isnan(y) || y < 0.5, x) && sort(filter(!isnan, x))[end ÷ 2] < 0.12
        @test all(n -> valence_misfit(Crystal(n)) < 0.16, (:talc, :anthophyllite, :kalsilite, :alunite, :muscovite, :albite, :calcite, :forsterite))
        t = cell_parameters(Crystal(:talc))
        @test all(isapprox.(t, (5.290, 9.173, 9.460, 90.46, 98.68, 90.09); atol=1e-3))
    end

    @testset "hydrogen" begin
        bare(c) = Crystal(c; sites=filter(!CrystalStructures.ishydrogen, c.sites))
        # the vectors from an oxygen to its hydrogens
        function arms(c, o)
            d = [h.position - o.position for h in c.sites if CrystalStructures.ishydrogen(h)]
            filter(x -> norm(x) < 1.3, [c.lattice * (x - round.(x)) for x in d])
        end
        # taken away and put back: on the right oxygens, in about the right direction, with the symmetry
        for (name, off) in (:brucite => 1, :portlandite => 1, :diaspore => 5, :muscovite => 12, :kaolinite => 12, :lawsonite => 10, :euclase => 15, :gypsum => 25, :bischofite => 10)
            c = Crystal(name)
            h = add_hydrogen(bare(c))
            @test all(o -> length(arms(h, o)) == length(arms(c, o)), filter(s -> symbol(main_species(s)) == "O", c.sites))
            @test composition(h) == composition(c) && length(symmetry(h)) == length(symmetry(c))
            @test all(bare(c).sites) do o
                a, b = arms(h, o), arms(c, o)
                all(x -> minimum(acosd(clamp(dot(x, y) / norm(x) / norm(y), -1, 1)) for y in b) < off, a)
            end
            @test all(o -> all(x -> norm(x) ≈ 0.97, arms(h, o)), bare(c).sites) && occursin("calculation", h.reference)
        end
        # minerals whose hydrogen nobody placed
        for (name, n) in (:pyrophyllite => 4, :carpholite => 32, :hydroxylherderite => 4, :nahcolite => 4)
            h = add_hydrogen(Crystal(name))
            @test count(CrystalStructures.ishydrogen, h.sites) == n && valence_misfit(h) ≈ valence_misfit(Crystal(name))
        end
        g = bare(Crystal(:gypsum))
        several = CrystalStructures.hydrogen_arrangements(g, 3)
        @test 1 <= length(several) <= 3 && several[1] == add_hydrogen(g)
        @test count(CrystalStructures.ishydrogen, add_hydrogen(g; count=8).sites) == 8
        @test add_hydrogen(bare(Crystal(:forsterite))) == Crystal(:forsterite)
        @test_throws ArgumentError add_hydrogen(Crystal(:gypsum))
        @test_throws ArgumentError add_hydrogen(Crystal(:heulandite))
    end

    @testset "solid solutions" begin
        near(a, b, tolerance) = all(isapprox.(cell_parameters(a), cell_parameters(b); rtol=tolerance))
        amount(c, e) = sum(q.occupancy for s in c.sites for q in s.species if symbol(q) == e; init=0.0)
        # endmembers of the library against minerals between them, also measured
        phl, ann, bio = Crystal.((:phlogopite, :annite, :biotite))
        b = solid_solution(phl => 2, ann => 1)
        @test near(b, bio, 0.01) && isapprox(volume(b), volume(bio); rtol=0.011)
        @test amount(b, "Fe") ≈ amount(ann, "Fe") / 3 && amount(b, "K") ≈ (2amount(phl, "K") + amount(ann, "K")) / 3 && length(b.symmetry) == 8
        @test occursin(phl.reference, b.reference) && occursin(ann.reference, b.reference) && occursin("2002", b.reference) && isempty(b.doi)
        ab, an = Crystal(:albite), Crystal(:anorthite)
        for (name, x) in ((:oligoclase, 0.18), (:labradorite, 0.65))
            @test near(solid_solution(ab * (1, 1, 2) => 1 - x, an => x), Crystal(name) * (1, 1, 2), 0.02)
        end
        @test_throws ArgumentError solid_solution(ab => 1, an => 1)
        @test near(solid_solution(Crystal(:diopside) => 1, Crystal(:jadeite) => 1), Crystal(:omphacite), 0.005)
        # one structure in other axes, from another origin and turned is the same structure
        fo, te = Crystal(:forsterite), Crystal(:tephroite)
        mixed = solid_solution(fo => 1, te => 3)
        for other in (te * [0 1 0; 0 0 1; 1 0 0], te + [1.0, 2.0, 0.3], rotation([1, 1, 0], 70) * te)
            c = solid_solution(fo => 1, other => 3)
            @test volume(c) ≈ volume(mixed) && length(c.sites) == 28 && length(c.symmetry) == 8 && density(c) ≈ density(mixed)
            @test all(CrystalStructures.periodic_distance(mixed.lattice, p.position, q.position) < 1e-3 for (p, q) in zip(c.sites, mixed.sites))
        end
        same = solid_solution(phl => 0.3, phl => 0.7)
        @test near(same, phl, 1e-9) && density(same) ≈ density(phl) && length(same.symmetry) == length(phl.symmetry)
        # each site of quartz has one element, the mixture of its two hands is not quartz
        q = Crystal(:quartz)
        @test_throws ArgumentError solid_solution(q => 1, Diagonal([1, 1, -1.0]) * q => 1)
        @test_throws ArgumentError solid_solution(q => 1, Crystal(:calcite) => 1)
        # a site that only the second and the third have is one site
        tr = Crystal(:tremolite)
        bare = Crystal(tr; sites=filter(!CrystalStructures.ishydrogen, tr.sites))
        mixed = solid_solution(bare => 1, tr => 1, tr => 2; vacancies=true)
        @test length(bare.sites) < length(mixed.sites) == length(tr.sites) && length(mixed.symmetry) == length(tr.symmetry) && amount(mixed, "H") ≈ 3amount(tr, "H") / 4
        # four H for one Si
        gr, ka = Crystal(:grossular), Crystal(:katoite)
        @test_throws ArgumentError solid_solution(gr => 1, ka => 1)
        h = solid_solution(gr => 1, ka => 1; vacancies=true)
        @test amount(h, "H") ≈ 48 && amount(h, "Si") ≈ amount(gr, "Si") / 2 && length(h.symmetry) == 96
    end

    @testset "whole atoms" begin
        amounts(c) = Dict(symbol(z) => n for (z, n) in composition(c))
        whole(c) = all(s -> length(s.species) == 1 && s.species[1].occupancy == 1, c.sites)
        rng = Xoshiro(1)
        b = solid_solution(Crystal(:phlogopite) => 2, Crystal(:annite) => 1) * (3, 2, 2)
        n = amounts(b)
        r = rand(rng, b)
        m = amounts(r)
        # Mg and Fe are on two kinds of site, so each number is less than one away for each kind
        @test whole(r) && length(r.sites) <= length(b.sites) && r.lattice == b.lattice && r.reference == b.reference && all(e -> abs(m[e] - n[e]) < 6, keys(m))
        @test rand(Xoshiro(3), b) == rand(Xoshiro(3), b) != rand(Xoshiro(4), b) && all(op -> CrystalStructures.holds(r, op), r.symmetry)
        # on average the shares are those of the crystal, site by site
        fo, fa = Crystal(:forsterite), Crystal(:fayalite)
        o = Crystal(0.7fo + 0.3fa)
        many = rand(rng, o, 4000)
        @test many isa Vector{Crystal} && all(c -> length(c.sites) == 28 && whole(c) && amounts(c)["Fe"] in (2, 3), many)
        for i in eachindex(o.sites)
            symbol(main_species(o.sites[i])) == "Mg" && @test sum(c -> symbol(c.sites[i].species[1]) == "Fe", many) / 4000 ≈ 0.3 atol = 0.03
        end
        big = rand(rng, o * (5, 2, 2))
        @test amounts(big)["Fe"] == 48 && amounts(big)["Mg"] == 112
        # half-filled places of one hydrogen: one of the two, never both
        for _ in 1:20
            i = rand(rng, Crystal(:ice))
            h = [s.position for s in i.sites if CrystalStructures.ishydrogen(s)]
            @test amounts(i) == Dict("H" => 8, "O" => 4) && minimum(CrystalStructures.periodic_distance(i.lattice, h[j], h[k]) for j in 1:8 for k in 1:j-1) > 1.1
        end
        iron = [amounts(rand(rng, Crystal(:wustite) * (4, 4, 5)))["Fe"] for _ in 1:100]      # 278.4 on one kind of site and 17.6 on the other
        @test issubset(iron, 295:297) && sum(iron) / 100 > 295.7 && sum(iron) / 100 < 296.3
        @test rand(rng, Crystal(:quartz)) == Crystal(:quartz)
        @test_throws ArgumentError rand(rng, Crystal(:nosean))
        @test length(sprint(write_crystal, r, POSCAR())) > 1000
        # sums
        x = 0.7fo + 0.3fa
        @test Crystal(x) == solid_solution(x) == solid_solution(fo => 0.7, fa => 0.3) && volume(Crystal(7fo + 3fa)) ≈ volume(Crystal(x)) && string(x) == "0.7 Forsterite + 0.3 Fayalite"
        @test volume(Crystal(fo + fa)) ≈ volume(Crystal((fo + 1fa) / 2)) && volume(Crystal(fo + (fo + 2fa))) ≈ volume(Crystal(2fa + 1fo + fo))
        @test volume(2I * fo) ≈ 8volume(fo) && 2fo isa Mixture
    end

    @testset "finite pieces" begin
        number(p) = count(Returns(true), atoms(p))
        M = [3 1 0; 0 2 1; 1 0 4]
        for name in (:quartz, :albite, :spinel, :calcite)
            c = Crystal(name)
            b = Convex(c * M)
            n = 25length(c.sites)
            # regions that fill space have each atom once, though many atoms are on faces of these
            @test number(c ∩ Convex(c)) == length(c.sites) && volume(b) ≈ 25volume(c)
            @test all(number(c ∩ (b + c.lattice * v)) == n for v in ([0, 0, 0], M * [1, 0, 0], M * [-1, 2, 1], [0.5, 0, 0], [0.31, 0.77, 0.12]))
            @test density(c ∩ b) ≈ density(c) && all(((p, q),) -> p.first == q.first && p.second ≈ 25q.second, zip(composition(c ∩ b), composition(c)))
            # a cut in two loses none and doubles none, wherever it is
            p = c ∩ Ball(12, [1, 2, 3])
            m = normalize(c, Plane(1, 0, 1))
            d = m ⋅ (c.lattice * c.sites[1].position)
            @test number(p ∩ Convex([m], [d])) + number(p ∩ Convex([-m], [-d])) == number(p) > 0
            @test isapprox(density(c ∩ Ball(40)), density(c); rtol=0.01)
            # each atom is where its site and cell say; moving and turning take it along
            R = rotation([1, 2, 3], 33)
            @test all(a -> a.position ≈ c.lattice * (c.sites[a.site].position + a.cell) && norm(a.position - [1, 2, 3]) < 12.0001, atoms(p))
            @test number(R * p) == number(p + [1.1, 2, 3]) == number(p) && number(R * (c ∩ b)) == n
            @test sort([norm(a.position - R * [1, 2, 3]) for a in atoms(R * p)]) ≈ sort([norm(a.position - [1, 2, 3]) for a in atoms(p)])
        end
        # faces: a plane and its opposite are two, and only where symmetry has both
        faces = CrystalStructures.faces
        s, q = Crystal(:spinel), Crystal(:quartz)
        o = form(s, Plane(1, 1, 1) => 20)
        @test length(o.normals) == 8 && length(o.corners) == 6 && all(f -> length(f) == 3, faces(o)) && volume(o) ≈ 4sqrt(3) * 20^3
        @test volume(form(s, Plane(1, 0, 0) => 10)) ≈ 8000 && length(faces(form(s, Plane(1, 0, 0) => 10, Plane(1, 1, 1) => 12))) == 14 && length(form(s, Plane(1, 2, 3) => 10).normals) == 48
        @test volume(form(Crystal(:sphalerite), Plane(1, 1, 1) => 10)) ≈ 8sqrt(3) * 10^3            # a tetrahedron
        f = form(q, Plane(1, 0, 0) => 12, Plane(1, 0, 1) => 14, Plane(0, 1, 1) => 15)
        @test length(faces(f)) == 18 && volume(rotation([1, 1, 0], 33) * f) ≈ volume(f) && volume(2I * f) ≈ 8volume(f) && volume(f ∩ f) ≈ volume(f)
        # by where it is centred a small piece has more or less of the crystal, on average just what its volume says
        rng = Xoshiro(2)
        @test isapprox(sum(number(s ∩ (form(s, Plane(1, 1, 1) => 9) + s.lattice * rand(rng, 3))) for _ in 1:400) / 400, 4sqrt(3) * 9^3 * 56 / volume(s); rtol=0.01)
        # groups kept whole
        k = Crystal(:calcite)
        r = form(k, Plane(1, 0, 4) => 15)
        whole = intersect(k, r; whole=["C"])
        n = Dict(composition(whole))
        @test length(faces(r)) == 6 && n[8] == 3n[6] && Dict(composition(k ∩ r))[8] != 3Dict(composition(k ∩ r))[6]
        @test number(intersect(k, Convex(k * M); whole=["C"])) == 750 && number(rotation([1, 0, 1], 20) * whole + [1, 2, 3]) == number(whole)
        fo = Crystal(:forsterite)
        n = Dict(composition(intersect(fo, Ball(15); whole=["Si"])))
        @test n[8] == 4n[14]
        @test_throws ArgumentError intersect(q, f; whole=["Si"])
        # sets
        a, b = Ball(8), Ball(7, [5, 0, 0])
        @test number(s ∩ (a ∪ b)) + number(s ∩ (a ∩ b)) == number(s ∩ a) + number(s ∩ b)
        @test number(s ∩ (a ∩ Ball(1, [30, 0, 0]))) == 0 && isempty(collect(atoms(s ∩ (o ∩ (o + [100, 0, 0]))))) && volume(o ∩ (o + [100, 0, 0])) == 0
        slab = Convex(q, Plane(0, 0, 1) => 5, Plane(0, 0, -1) => 5)
        @test volume(slab) == Inf && 0 < number(q ∩ slab ∩ Ball(20)) < number(q ∩ Ball(20))
        @test_throws ArgumentError atoms(q ∩ slab)
        @test_throws ArgumentError atoms(q ∩ Convex(q, Plane(1, 0, 0) => 5, Plane(-1, 0, 0) => 5, Plane(0, 1, 0) => 5, Plane(0, -1, 0) => 5))
        @test_throws ArgumentError Diagonal([1, 1, 2]) * a
        d = drawing(s ∩ form(s, Plane(1, 1, 1) => 9))
        @test length(d.positions) == number(s ∩ form(s, Plane(1, 1, 1) => 9)) && length(d.edges) == 24 && !isempty(d.bonds)
        @test eltype(atoms(s ∩ a)) == Atom && s ∩ a isa AbstractStructure{0} && occursin("atoms", string(s ∩ a))
        # none are kept
        count(Returns(true), atoms(s ∩ a))
        @test @allocated(count(Returns(true), atoms(s ∩ Ball(60)))) < 5000
    end

    @testset "slabs" begin
        # maps, moves and conditions are there for every kind of structure
        p = Crystal(:periclase)
        layer, ball = Slab(p, Plane(0, 0, 1), 10), p ∩ Ball(6)
        for x in (p, layer, ball, ball ∪ (ball + [20, 0, 0]), Tiling([p], [1, 1]))
            @test volume(2I * x) ≈ 8volume(x) && natoms(2I * x) == natoms(x) && natoms(x - [0.1, 0.2, 0.3] + [0.1, 0.2, 0.3]) == natoms(x)
            @test temperature(x) == 297.15 && pressure(x) == 1e5
        end
        @test spacing.(p, [Plane(1, 0, 0), Plane(2, 0, 0)]) ≈ [1, 1 / 2] * spacing(p, Plane(1, 0, 0))
        for (name, p) in ((:quartz, Plane(1, 0, 1)), (:calcite, Plane(1, 0, 4)), (:albite, Plane(0, 1, 0)), (:spinel, Plane(1, 1, 1)), (:halite, Plane(1, 0, 0)), (:forsterite, Plane(3, -2, 5)))
            c = Crystal(name)
            d = spacing(c, p)
            s = Slab(c, p, 2d)
            u, v = eachcol(lattice(s))
            n = normalize(c, p)
            # as thick as whole spacings it is just the crystal, wherever it starts
            @test density(s) ≈ density(c)
            for o in (0.37, -5.1, 11.0)
                t = Slab(c, p, 2d; offset=o)
                @test natoms(t) == natoms(s) && density(t) ≈ density(c)
            end
            @test abs(u ⋅ n) < 1e-9 && abs(v ⋅ n) < 1e-9 && cross(u, v) ⋅ n > 0 && 2abs(u ⋅ v) <= min(u ⋅ u, v ⋅ v) + 1e-9
            # its axes are translations of the crystal: each atom has another where they lead, and moving along them changes nothing
            @test all(w -> all(a -> any(b -> CrystalStructures.periodic_distance(c.lattice, inv(c.lattice) * (a.position + w), b.position) < 1e-2 && b.species == c.sites[a.site].species, c.sites), atoms(s)), (u, v))
            @test natoms(s * (2, 3)) == 6natoms(s) && area(s * (2, 3)) ≈ 6area(s) && natoms(rotation([1, 2, 0], 50) * s + [1, 2, 3]) == natoms(s)
            b = Crystal(s; vacuum=12)
            @test length(b.sites) == natoms(s) && volume(b) ≈ area(s) * (2d + 12) && b.reference == c.reference
            gaps = terminations(c, p)
            @test issorted(gaps; by=x -> -round(x[2]; digits=6)) && all(((o, g),) -> all(a -> abs(n ⋅ a.position - o) > 0.4999g - 1e-3, atoms(c ∩ Ball(9))), gaps)
        end
        # the shorter axis first, and of equally short ones those with an obtuse angle and simple indices
        axes_of(name, p) = [round.(inv(Crystal(name).lattice) * w; digits=3) for w in eachcol(lattice(Slab(Crystal(name), p, 5)))]
        @test axes_of(:quartz, Plane(1, 1, 0)) == [[0, 0, 1], [1, -1, 0]] && axes_of(:quartz, Plane(0, 0, 1)) == [[1, 0, 0], [0, 1, 0]]
        @test axes_of(:forsterite, Plane(0, 0, 1)) == [[1, 0, 0], [0, 1, 0]] && axes_of(:forsterite, Plane(1, 0, 0)) == [[0, 0, 1], [0, -1, 0]]
        angle(name, p) = acosd(dot(normalize.(eachcol(lattice(Slab(Crystal(name), p, 5))))...))
        @test all(p -> angle(:halite, p) ≈ 120, equivalents(Crystal(:halite), Plane(1, 1, 1))) && angle(:calcite, Plane(0, 0, 1)) ≈ 120
        @test all(p -> issorted(round.(norm.(eachcol(lattice(Slab(Crystal(:albite), p, 5)))); digits=6)), planes(Crystal(:albite), 2.5))
        @test area(Slab(Crystal(:spinel), Plane(1, 1, 1), 5)) ≈ sqrt(3) / 4 * cell_parameters(Crystal(:spinel))[1]^2          # with the centring of the cell
        k = Crystal(:calcite)
        p = Plane(1, 0, 4)
        cut = terminations(k, p; whole=["C"])
        s = Slab(k, p, 3spacing(k, p); offset=cut[1][1], whole=["C"])
        @test length(cut) == 1 && cut[1][2] ≈ spacing(k, p) && Dict(composition(s)) == Dict(6 => 6, 8 => 18, 20 => 6)
        @test 0 < natoms(s ∩ Ball(10)) < natoms(k ∩ Ball(10)) && s ∩ Ball(10) isa Piece && s isa AbstractStructure{2} && length(drawing(s * (2, 2)).positions) == 4natoms(s)
        @test_throws ArgumentError Slab(k, Plane(0, 0, 0), 5)
        @test_throws ArgumentError Slab(k, p, 0)
    end

    @testset "aggregates" begin
        # a strained copy has its own distances
        q = Crystal(:quartz)
        limits(crystals...) = CrystalStructures.nearest_allowed([crystals...], sites(q), 1.0)[1]
        @test limits(q, 0.9I * q) ≈ 0.9limits(q) && limits(q, rotation([1, 2, 3], 40) * q) ≈ limits(q)
        rng = Xoshiro(3)
        q = Crystal(:quartz)
        box = Convex(q * (7, 7, 6))
        grains = voronoi(box, [q.lattice * (rand(rng, 3) .* [7, 7, 6]) for _ in 1:20])
        # grains fill the box: of one crystal they have all its atoms, none twice and none too close
        @test sum(volume, grains) ≈ volume(box)
        one = union([q ∩ g for g in grains]...)
        @test natoms(one) == 7 * 7 * 6 * 9 && isempty(clashes(one)) && density(one) ≈ density(q) && allunique(round.(a.position; digits=3) for a in atoms(one))
        rock = union([rotation(rng) * q ∩ g for g in grains]...)
        near = clashes(rock)
        @test natoms(rock) == sum(natoms, rock.pieces) && isapprox(density(rock), density(q); rtol=0.03) && !isempty(near) && issorted(near; by=t -> t.distance / t.limit)
        @test all(a -> a.position in grains[a.piece] && sites(rock)[a.site] == rock.pieces[a.piece].crystal.sites[(a.site - 1) % 9 + 1], atoms(rock))
        # the same as looking at every pair
        list = collect(atoms(rock))
        kind = [symbol(main_species(s)) for s in sites(rock)]
        most = Dict(minmax(kind[t.a.site], kind[t.b.site]) => t.limit for t in near)
        @test length(most) == 3 && isapprox(most[("O", "Si")], minimum(t.distance for t in contacts(q)); rtol=1e-5)
        @test length(near) == count(norm(a.position - b.position) < most[minmax(kind[a.site], kind[b.site])] for a in list for b in list if a.piece < b.piece)
        for t in near
            @test t.distance ≈ norm(t.a.position - t.b.position) && t.a.piece < t.b.piece && t.distance < t.limit
        end
        apart = voronoi(box, [q.lattice * [1, 1, 1], q.lattice * [5, 5, 4]]; gap=3)
        @test isempty(clashes(union((rotation(rng) * q ∩ g for g in apart)...))) && sum(volume, apart) < volume(box)
        # one piece upon another, or beside it
        s = Crystal(:spinel)
        p = s ∩ Ball(8)
        @test isempty(clashes(p ∪ (p + [30, 0, 0]))) && length(clashes(p ∪ p)) >= natoms(p) && clashes(p ∪ p)[1].distance == 0
        t = p ∪ (q ∩ (Ball(7) + [15, 0, 0]))
        @test natoms(t) == natoms(p) + natoms(t.pieces[2]) && occursin("Spinel", string(t)) && occursin(s.doi, reference(t)) && occursin(q.reference, reference(t))
        F = rotation([1, 2, 3], 40)
        @test natoms(F * t + [1, 2, 3]) == natoms(t) && natoms(t ∩ Ball(5)) == natoms(p ∩ Ball(5)) && natoms((t ∪ p) ∪ t) == 2natoms(t) + natoms(p) == natoms(p ∪ (t ∪ t))
        # two halves put together again are the whole
        n = normalize(s, Plane(1, 1, 1))
        half = s ∩ (Convex([-n], [-0.0]) ∩ Ball(12))
        other = s ∩ (Convex([n], [0.0]) ∩ Ball(12))
        @test natoms(half) + natoms(other) == natoms(s ∩ Ball(12)) && isempty(clashes(half ∪ other)) && natoms(rotation(n, 180) * half) == natoms(half)
        d = drawing(t.pieces[1] ∪ t.pieces[1])
        @test length(d.positions) == 2natoms(p) && maximum(d.sites) <= length(sites(t.pieces[1] ∪ t.pieces[1])) && length(d.bonds) == 2length(drawing(p).bonds)
        R = rotation(rng)
        @test R'R ≈ I && det(R) ≈ 1 && norm(sum(rotation(rng) for _ in 1:4000) / 4000) < 0.06
        @test_throws ArgumentError voronoi(box, [[1, 2, 3], [1, 2, 3]])
    end

    @testset "tilings" begin
        # what works for a crystal works for a tiling
        q = Crystal(:quartz)
        double = Tiling([q], [1, 1])
        @test length(primitive(double).sites) == 9 && SpaceGroup(Crystal(double; name="q")).number == 1 && SpaceGroup(double).number == 1
        @test length(find_symmetry(double)) == 12 && length(symmetrize(double).symmetry) == 12 && volume(conventional(double)) ≈ volume(q)
        # translations that centre the cell as axes
        z = Crystal(:sphalerite)
        P = [1//2 0 1//2; -1//2 1//2 1//2; 0 -1//2 0]
        l = z * P
        @test length(l.sites) == 2 && density(l) ≈ density(z) && length(l.symmetry) == 24 && all(op -> CrystalStructures.holds(l, op), l.symmetry)
        for name in (:halite, :spinel, :calcite, :quartz, :albite)
            c = Crystal(name)
            M = [1 1 0; 0 1 0; 1 0 2]
            a, b = c * M, c * Rational.(M)
            @test length(a.sites) == length(b.sites) && lattice(a) ≈ lattice(b) && length(a.symmetry) == length(b.symmetry)
            @test all(s -> any(q -> CrystalStructures.periodic_distance(a.lattice, s.position, q.position) < 1e-6 && q.species == s.species, a.sites), b.sites)
        end
        @test_throws ArgumentError Crystal(:quartz) * [1//2 0 0; 0 1 0; 0 0 1]
        @test_throws ArgumentError z * [1//2 1//2 0; 1//2 1//2 0; 0 0 1]
        # one part alone is a supercell
        for name in (:quartz, :albite, :spinel)
            c = Crystal(name)
            t = Tiling([c], ones(Int, 2, 3, 2))
            d = c * (2, 3, 2)
            @test natoms(t) == length(d.sites) && lattice(t) ≈ lattice(d) && first.(composition(t)) == first.(composition(d)) && last.(composition(t)) ≈ last.(composition(d)) && density(t) ≈ density(c) && doi(t) == c.doi && isempty(clashes(t))
            @test all(s -> any(q -> CrystalStructures.periodic_distance(d.lattice, s.position, q.position) < 1e-6 && q.species == s.species, d.sites), sites(t))
        end
        # polytypes of ZnS: layers as they are, and turned by half a turn; always four neighbours at the same distance, as dense as sphalerite
        n = normalize(z, Plane(1, 1, 1))
        r = (rotation(n, 180) * l) * [-1 0 0; 0 -1 0; 0 0 1]
        bond = minimum(k.distance for k in contacts(z))
        for (pattern, hexagonal) in (([1], false), ([1, 1, 1], false), ([1, 2], true), ([1, 1, 2, 2], true), ([1, 1, 1, 2, 2, 2], true), ([1, 1, 2], false))
            t = Tiling([l, r], pattern)
            k = contacts(t)
            @test isempty(clashes(t)) && density(t) ≈ density(z) && length(k) == 2natoms(t) && all(x -> isapprox(x.distance, bond; rtol=1e-9), k)
            @test (cell_parameters(t)[4] ≈ 90) == hexagonal
        end
        # wurtzite
        h = Tiling([l, r], [1, 2])
        @test cell_parameters(h)[3] / cell_parameters(h)[1] ≈ sqrt(8 / 3)
        # atoms and mass add up, whatever the pattern; positions are those of the parts
        rng = Xoshiro(5)
        a = Crystal(:halite)
        b = Crystal(a; name="moved", sites=[Site(s.position .+ 0.17, s.species) for s in a.sites])
        N = rand(rng, 1:2, 3, 2, 4)
        t = Tiling([a, b], N)
        @test natoms(t) == 8 * 24 == length(collect(atoms(t))) == length(sites(t)) == length(Crystal(t).sites) && density(t) ≈ density(a)
        @test all(x -> CrystalStructures.periodic_distance(lattice(t), inv(lattice(t)) * x.position, sites(t)[x.site].position) < 1e-9, atoms(t))
        for x in atoms(t)
            i = Tuple(CartesianIndices(N)[x.piece]) .- 1
            y = inv(a.lattice) * x.position - SVector(i)
            @test all(-1e-9 .<= y .<= 1.17)
        end
        # clashes: the same as looking at every pair, across the ends of the box too
        k = clashes(t)
        S = sites(t)
        kind(i) = symbol(main_species(S[i]))
        most = Dict(minmax(kind(x.a.site), kind(x.b.site)) => x.limit for x in k)
        A = lattice(t)
        list = collect(atoms(t))
        every = 0
        for (i, x) in enumerate(list), (j, y) in enumerate(list), u in -1:1, v in -1:1, w in -1:1
            (i < j || i == j && (u, v, w) > (0, 0, 0)) && !(x.piece == y.piece && (u, v, w) == (0, 0, 0)) && norm(y.position + A * [u, v, w] - x.position) < get(most, minmax(kind(i), kind(j)), 0.0) && (every += 1)
        end
        @test length(k) == every > 0 && issorted(k; by=x -> x.distance / x.limit) && all(x -> norm(x.a.position - x.b.position) ≈ x.distance < x.limit, k)
        # no crystal clashes with itself, those with shared and split sites included
        @test all(name -> isempty(clashes(Tiling([Crystal(name)], [1, 1]))), minerals())
        # layers of different thickness, and parts that are strained to fit
        thin = Crystal(a; name="thin", lattice=a.lattice * Diagonal([1.01, 0.995, 0.8]))
        @test_throws ArgumentError Tiling([a, thin], [1, 2])
        m = Tiling([a, thin], [1, 2, 2]; stretch=0.02)
        @test volume(m) ≈ 2.6volume(a) && natoms(m) == 24 && composition(m) == composition(a * (1, 1, 3))
        @test_throws ArgumentError Tiling([a, thin], [1, 2]; stretch=0.005)
        @test_throws ArgumentError Tiling([a, thin], reshape([1, 2], 2, 1, 1); stretch=0.02)       # side by side they have to be as thick
        @test_throws ArgumentError Tiling([l, rotation(n, 180) * l], [1, 2])
        @test_throws ArgumentError Tiling([a, Crystal(a; lattice=a.lattice * Diagonal([1, 1, -1]))], [1, 2])
        @test_throws ArgumentError Tiling([a], [1, 2])
        @test_throws ArgumentError Tiling([a], Int[])
        # as other crystals
        F = rotation([1, 2, 3], 40)
        @test lattice(F * t) ≈ F * lattice(t) && natoms(t * (2, 1, 1)) == 2natoms(t) && natoms(h * [1 1 0; 0 1 0; 0 0 2]) == 2natoms(h)
        @test natoms(h ∩ Ball(12)) == natoms(Crystal(h) ∩ Ball(12)) > 0 && density(Slab(h, Plane(0, 0, 1), 2spacing(h, Plane(0, 0, 1)))) ≈ density(h) && length(drawing(h).positions) > 4
        @test length(parse_crystal(sprint(write_crystal, h, CIF())).sites) == 4 == length(parse_crystal(sprint(write_crystal, h, POSCAR()), POSCAR()).sites) && startswith(sprint(write_crystal, h, XYZ()), "4\n") && occursin("1 × 1 × 2", string(h))
    end

    @testset "XYZ" begin
        h = Crystal(:halite)
        text(x) = split(sprint(write_crystal, x, XYZ()), '\n')
        l = text(h ∩ Ball(3))
        @test l[1] == "7" && length(l) == 10 && occursin("pbc=\"F F F\"", l[2]) && occursin(h.doi, l[2]) && l[6] == "Na 0.0 0.0 0.0 1"
        @test occursin("pbc=\"T T T\"", text(h)[2]) && occursin("Lattice=\"5.6401 0.0 0.0", text(h)[2]) && occursin("pbc=\"T T F\"", text(Slab(h, Plane(1, 0, 0), 5))[2])
        t = (h ∩ Ball(3)) ∪ (h ∩ Ball(3) + [9, 0, 0])
        @test text(t)[1] == "14" && endswith(text(t)[end - 1], " 2")
        file = joinpath(mktempdir(), "piece.xyz")
        write_crystal(file, t)
        @test startswith(read(file, String), "14\n")
        @test_throws ArgumentError read_crystal(file)
        @test_throws ArgumentError sprint(write_crystal, Crystal(:biotite) ∩ Ball(5), XYZ())
        @test_throws ArgumentError sprint(write_crystal, t, CIF())
    end

    @testset "writing and reading back" begin
        for name in MINERALS
            c = read_crystal(path(name))
            text = sprint(write_crystal, c, CIF())
            b = parse_crystal(text)
            @test b.lattice ≈ c.lattice rtol = 1e-6
            @test b.symmetry == c.symmetry && length(b.sites) == length(c.sites) && isapprox(density(b), density(c); rtol=1e-5)
            @test !isempty(c.reference) && b.reference == c.reference && b.doi == c.doi
        end
        @test [string(SymOp(s)) for s in ("x,y,z", "1/2+x,-Y,z-x", "x-y, x, z+0.3333")] == ["x,y,z", "x+1/2,-y,-x+z", "x-y,x,z+1/3"]
        c = read_crystal(path("anhydrite"))
        b = parse_crystal(sprint(write_crystal, c, POSCAR()), POSCAR())
        @test b.lattice ≈ c.lattice && composition(b) == composition(c) && length(contacts(b)) == length(contacts(c)) && b.name == c.name
        @test b.reference == c.reference == reference(c)
        @test_throws ArgumentError sprint(write_crystal, read_crystal(path("spinel")), POSCAR())
        named = Crystal(c; name="mine", doi="10.1000/182")
        @test named.reference == c.reference && named.sites == c.sites && named != c
        @test all(f -> parse_crystal(sprint(write_crystal, named, f), f).doi == "10.1000/182", (CIF(), POSCAR()))
        @test occursin("Hawthorne", sprint(show, MIME("text/plain"), c)) && occursin("https://doi.org/10.1000/182", sprint(show, MIME("text/plain"), named))
        @test startswith(c.reference, "Hawthorne, F. C.; Ferguson, R. B. (1975) Anhydrous sulphates. II.") && endswith(c.reference, "The Canadian Mineralogist 13, 289-292")
        mktempdir() do dir
            f = joinpath(dir, "POSCAR")
            write_crystal(f, c)
            @test read_crystal(f).lattice ≈ c.lattice
        end
    end

    @testset "POSCAR" begin
        text(; scale="4", names="Na Cl", counts="1 1", mode="Direct", last="0.5 0.5 0.5") = "salt\n$scale\n1 0 0\n0 1 0\r\n0 0 1\n$names\n$counts\n$mode\n0 0 0\n$last\n"
        c = parse_crystal(text(), POSCAR())
        @test c.lattice ≈ 4I && c.sites[2].position ≈ [0.5, 0.5, 0.5] && symbol(c.sites[2].species[1]) == "Cl" && c.name == "salt"
        @test parse_crystal(text(; scale="-64"), POSCAR()).lattice ≈ 4I
        @test parse_crystal(text(; mode="Selective dynamics\nCartesian", last="0.5 0.5 0.5 T T F"), POSCAR()).sites[2].position ≈ [0.5, 0.5, 0.5]
        for bad in ("", text(; names="1 1"), text(; counts="1"), text(; counts="1 2"), text(; scale="x"), text(; last="0.5 0.5"))
            @test_throws ArgumentError parse_crystal(bad, POSCAR())
        end
        @test parse_crystal("4.2", Cube()) == Crystal("cube", SMatrix{3, 3}(4.2I), [Site(zeros(SVector{3}), Species("Cu"))])
    end

    @testset "what is drawn" begin
        # all neighbours, also across skewed and small cells: counted among the atoms in a ball
        for c in (Crystal(:quartz), Crystal(:albite), primitive(Crystal(:halite)), primitive(Crystal(:spinel)), Crystal(:halite) * [1 2 0; 0 1 0; 0 0 1]), reach in (3.0, 7.0)
            pairs = contacts(c, DistanceRule(reach))
            for i in (1, length(sites(c)))
                x = lattice(c) * sites(c)[i].position
                around = count(a -> 0.1 < norm(a.position - x) <= reach, atoms(c ∩ Ball(reach + 0.1, x)))
                @test count(p -> p.i == i, pairs) + count(p -> p.j == i, pairs) == around
            end
        end
        function around(c)
            n = zeros(Int, length(c.sites))
            for p in contacts(c)
                n[p.i] += 1
                n[p.j] += 1
            end
            n
        end
        function count_at(name, el)
            c = read_crystal(path(name))
            n = around(c)
            unique(n[i] for i in eachindex(n) if symbol(main_species(c.sites[i])) == el)
        end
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
        cube = [SVector{3, Float64}(x, y, z) for x in 0:1 for y in 0:1 for z in 0:1]
        @test length(hull(cube)) == 6 && all(==(4) ∘ length, hull(cube)) && isempty(hull(cube[1:4]))
        q = read_crystal(path("quartz"))
        all_o(p) = symbol(main_species(q.sites[p.i])) == symbol(main_species(q.sites[p.j])) == "O"
        @test all(all_o, contacts(q, OnlyOxygen())) && length(contacts(q, OnlyOxygen())) == count(all_o, contacts(q, DistanceRule(3.0))) > 0
        @test density(Supercell(q)) ≈ density(q) && length(contacts(Supercell(q))) == 8length(contacts(q))
        # a metal has no anion: all neighbours are joined
        a = 3.6
        copper = Crystal("copper", [a 0 0; 0 a 0; 0 0 a], [Site(SVector(p...), Species("Cu")) for p in ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))])
        @test all(==(12), around(copper)) && isempty(drawing(copper).polyhedra)
    end

    @testset "files that lack something" begin
        text(; ops="_symmetry_equiv_pos_as_xyz 'x,y,z'", x="0", angle="90", more="") = "data_t\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n_cell_angle_alpha $angle\n_cell_angle_beta 90\n_cell_angle_gamma 90\n$ops\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nNa1 $x 0 0\n$more"
        @test length(parse_crystal(text()).sites) == 1 && parse_crystal(text()).name == "t"
        @test length(parse_crystal(text(; ops="_space_group_IT_number 1")).symmetry) == 1
        @test length(parse_crystal(text(; ops="_space_group_IT_number 225")).sites) == 4          # its group has only one setting
        for bad in (text(; ops=""), text(; ops="_space_group_IT_number 227"), text(; x="?"), text(; angle="0"), text(; more="K1 0 0 0\n"), "data_t\n_a 1", "")
            @test_throws ArgumentError parse_crystal(bad)
        end
        @test_throws ArgumentError parse_crystal(text(), CIF(2))
    end

    @testset "AtomsBase" begin
        c = read_crystal(path("sphalerite"))
        s = FastSystem(c)
        @test length(s) == 8
        back = Crystal(s; name="Sphalerite")
        @test back.lattice ≈ c.lattice && density(back) ≈ density(c) && composition(back) == composition(c)
        @test_throws ArgumentError FastSystem(read_crystal(path("spinel")))
        @test Crystal(FlexibleSystem(c)).reference == c.reference && Crystal(FlexibleSystem(c)).name == c.name
        @test length(FastSystem(read_crystal(path("spinel")); shared=:main)) == 56
    end
    @testset "Plots recipe" begin
        @test length(RecipesBase.apply_recipe(Dict{Symbol, Any}(), Tiling([Crystal(:quartz)], [1, 1]))) == 4
        r = RecipesBase.apply_recipe(Dict{Symbol, Any}(), read_crystal(path("spinel")))
        @test length(r) == 5 && sort([x.plotattributes[:label] for x in r]) == ["", "", "Al/Mg", "Mg/Al", "O"]
    end
end
