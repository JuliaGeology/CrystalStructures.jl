# A small program to compile with `juliac --trim=safe` and StaticRuntime.jl: reads a structure file and prints numbers that `run.jl` knows.
using CrystalStructures, Random
function (@main)(args::Vector{String})
    c = read_crystal(args[1]); d = drawing(c)
    println(Core.stdout, length(c.sites)); println(Core.stdout, density(c)); println(Core.stdout, spacing(c, Plane(1, 1, 1)))
    println(Core.stdout, length(equivalents(c, Plane(1, 1, 1)))); println(Core.stdout, length(d.bonds)); println(Core.stdout, length(d.polyhedra))
    b = solid_solution(c => 1.0, (rotation([1.0, 1.0, 0.0], 30.0) * c) * (1, 1, 1) => 1.0)
    println(Core.stdout, length((b * (2, 1, 1)).symmetry)); println(Core.stdout, volume(b))
    println(Core.stdout, length(rand(Xoshiro(1), Crystal(2c + 1b)).sites))
    println(Core.stdout, count(Returns(true), atoms(intersect(c, form(c, Plane(1, 0, 0) => 12.0) ∩ Ball(14.0)))))
    s = Slab(c, Plane(1, 1, 1), 10.0; offset=terminations(c, Plane(1, 1, 1))[1][1])
    println(Core.stdout, natoms(s)); println(Core.stdout, area(s)); p = rand(Xoshiro(1), c) ∩ Ball(6.0); x = p ∪ (p + [9.0, 0.0, 0.0])
    println(Core.stdout, natoms(x)); println(Core.stdout, length(clashes(x))); println(Core.stdout, length(voronoi(Convex(c), [[1.0, 1.0, 1.0], [6.0, 5.0, 4.0]])[1].corners))
    l = c * [1//2 0 1//2; -1//2 1//2 1//2; 0 -1//2 0]; t = Tiling([l, (rotation(c, Plane(1, 1, 1), 180.0) * l) * [-1 0 0; 0 -1 0; 0 0 1]], [1, 1, 2])
    println(Core.stdout, natoms(t)); println(Core.stdout, density(t)); println(Core.stdout, length(clashes(t))); println(Core.stdout, length(Crystal(t).sites))
    p = primitive(c); println(Core.stdout, length(p.sites)); println(Core.stdout, length(conventional(p).symmetry)); println(Core.stdout, volume(conventional(p)))
    write_crystal(Core.stdout, x, XYZ())
    write_crystal(Core.stdout, c, CIF())
    return 0
end
