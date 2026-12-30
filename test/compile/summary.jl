# A small program to compile with `juliac --trim=safe` and StaticRuntime.jl: reads a structure file and prints numbers that `run.jl` knows.
using CrystalStructures
function (@main)(args::Vector{String})
    c = read_crystal(args[1]); d = drawing(c)
    println(Core.stdout, length(c.sites)); println(Core.stdout, density(c)); println(Core.stdout, plane_spacing(c, (1, 1, 1)))
    println(Core.stdout, length(equivalent_planes(c, (1, 1, 1)))); println(Core.stdout, length(d.bonds)); println(Core.stdout, length(d.polyhedra))
    return 0
end
