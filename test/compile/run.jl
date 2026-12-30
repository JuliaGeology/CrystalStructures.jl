# Compiles `summary.jl` into a program and compares what it prints with Julia. Usage: julia test/compile/run.jl trim|static
# `trim` is `juliac --trim=safe` (Julia 1.12 or later), `static` StaticRuntime.jl (Julia 1.14 or later).
using Pkg
mode = ARGS[1]; mode in ("trim", "static") || error("trim or static?")
root = dirname(dirname(@__DIR__)); script = joinpath(@__DIR__, "summary.jl"); file = joinpath(root, "test", "data", "spinel.cif"); dir = mktempdir(); env = joinpath(dir, "env")
Pkg.activate(env); Pkg.develop(path=root); Pkg.add(mode == "trim" ? "JuliaC" : "StaticRuntime")
julia = `$(Base.julia_cmd()) --startup-file=no --project=$env`
expected = read(`$julia $script $file`, String)
program = joinpath(dir, "out", mode == "trim" ? "bin" : "", "summary")
if mode == "trim"
    run(`$julia -e 'using JuliaC; JuliaC.main(ARGS)' -- --output-exe summary --project $env --bundle $(joinpath(dir, "out")) --trim=safe --experimental $script`)
else
    mkpath(joinpath(dir, "out"))
    code = "using StaticRuntime, CrystalStructures; include_string(Main, replace(read(ARGS[1], String), \"(@main)\" => \"summary\")); compile_executable(summary, (Vector{String},), ARGS[2], \"summary\")"
    run(`$julia -e $code $script $(joinpath(dir, "out"))`)
end
got = read(`$program $file`, String)
got == expected || error("the program prints\n$got\nand Julia\n$expected")
println(mode, ": the same as Julia, ", round(filesize(program) / 1e6; digits=2), " MB")
