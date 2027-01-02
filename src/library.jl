const LIBRARY_FOLDER = joinpath(dirname(@__DIR__), "data")
include_dependency(LIBRARY_FOLDER)
include_dependency(joinpath(LIBRARY_FOLDER, "doi.tsv"))
include_dependency(joinpath(LIBRARY_FOLDER, "conditions.tsv"))

const MINERALS = sort!([Symbol(f[1:end-4]) for f in readdir(LIBRARY_FOLDER) if endswith(f, ".cif")])
# the doi of papers whose files do not give one
const LIBRARY_DOI = Dict{Symbol, String}(Symbol(w[1]) => String(w[2]) for w in split.(filter(l -> !startswith(l, '#'), readlines(joinpath(LIBRARY_FOLDER, "doi.tsv"))), '\t'))

# the conditions of the measurement where the files do not give them: `NaN` leaves what the file says
function read_condition(line)
    name, temperature, pressure = split(line, '\t')
    number(s) = isempty(s) ? NaN : parse(Float64, s)
    Symbol(name) => (number(temperature), number(pressure))
end
const LIBRARY_CONDITIONS = Dict{Symbol, Tuple{Float64, Float64}}(read_condition(l) for l in readlines(joinpath(LIBRARY_FOLDER, "conditions.tsv")) if !startswith(l, '#'))

# X-rays hardly see hydrogen, and these papers do not place it
const WITHOUT_HYDROGEN = Symbol.(split("""
    allanite anthophyllite brewsterite cancrinite carpholite chabazite chloritoid clinoptilolite deerite glaucophane
    grunerite heulandite humite hydroxylherderite illite kainite lepidolite liddicoatite magnesiohastingsite mordenite
    nahcolite natron nontronite nosean palygorskite phillipsite pollucite polyhalite pyrophyllite richterite scorzalite
    sepiolite stilbite vermiculite wairakite whitlockite"""))

"""
    minerals(; hydrogen = false) -> Vector{Symbol}

Return the names of the 467 minerals that come with the package, for [`Crystal(name)`](@ref Crystal(::Symbol)): common minerals of rocks, soils and ores, of pegmatites and meteorites, and of the deep Earth. Each was measured on a sample close to the ideal composition, or to that of the natural mineral where that is a mixture.

Most were measured near room temperature and pressure, and are taken to be at 293.15 K and 1e5 Pa (1 bar) where the paper is not known to say more. The others are as follows; see [`temperature`](@ref) and [`pressure`](@ref).

| Name | Conditions |
|:-----|:-----------|
| `:kaolinite` | 1.5 K |
| `:gismondine` | 15 K |
| `:ice` | 100 K |
| `:hydrohalite` | 105 K |
| `:hexahydrite` | 120 K |
| `:ikaite` | 248 K |
| `:quartz_beta` | 891 K |
| `:cristobalite_beta` | 494 K |
| `:iron_fcc` (taenite without its nickel) | 1189 K |
| `:iron_hcp` | 6.1e10 Pa |
| `:post_perovskite` (MgSiO₃) | 1.16e11 Pa |

The papers of 36 hydrous minerals, pyrophyllite among them, do not say where the hydrogen is (or most of it, for palygorskite), so it is missing from the composition and the density of these (up to 7 % for natron, mostly under 3 %). `hydrogen = true` leaves them out, and [`add_hydrogen`](@ref) works out where it should be.

The cell of `:davemaoite` (cubic CaSiO₃) is measured, but not its atoms, which symmetry holds in place.

The files are unchanged from the Crystallography Open Database (www.crystallography.net), but for the name of the augite, which is under diopside there; most came to it from the American Mineralogist Crystal Structure Database. They ask that the paper a structure is from be cited: it is in the `reference` of each crystal.
"""
minerals(; hydrogen::Bool=false) = hydrogen ? setdiff(MINERALS, WITHOUT_HYDROGEN) : copy(MINERALS)

"""
    Crystal(name::Symbol)

Load a mineral that comes with the package, such as `Crystal(:quartz)`. See [`minerals`](@ref) for the names. The `name` of the crystal is the same one, with a capital: `"Quartz"`.
"""
function Crystal(name::Symbol)
    insorted(name, MINERALS) || throw(ArgumentError(string("no structure of ", name, "; `minerals()` lists those there are")))
    c = read_crystal(joinpath(LIBRARY_FOLDER, string(name, ".cif")), CIF())
    paper = isempty(c.doi) ? get(LIBRARY_DOI, name, "") : c.doi
    t, p = get(LIBRARY_CONDITIONS, name, (NaN, NaN))
    Crystal(c; name=uppercasefirst(string(name)), doi=paper, temperature=isnan(t) ? c.temperature : t, pressure=isnan(p) ? c.pressure : p)
end

# An entry of the Crystallography Open Database, which `ext/DownloadsExt.jl` can fetch. Neither exported nor documented on purpose, to avoid encouraging anyone to load its servers by accident.
struct COD
    number::Int
    function COD(number::Integer)
        1_000_000 <= number <= 9_999_999 || throw(ArgumentError("the numbers of COD have seven digits"))
        new(number)
    end
end
url(entry::COD) = string("https://www.crystallography.net/cod/", entry.number, ".cif")
