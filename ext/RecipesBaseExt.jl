module RecipesBaseExt

using CrystalStructures, RecipesBase
using CrystalStructures: radius, site_color

@recipe function plot(c::AbstractCrystal; cells=(1, 1, 1), complete=true, rule=RadiusRule())
    d = drawing(c; cells, complete, rule, polyhedra=false)
    S = sites(c)
    title --> CrystalStructures.title(c)
    legend --> true
    aspect_ratio --> :equal
    grid --> false
    axis --> nothing
    # segments, parted by NaN so that each kind is one series
    path(pairs) = ntuple(k -> Float64[x for (p, q) in pairs for x in (p[k], q[k], NaN)], 3)
    @series begin
        seriestype := :path3d
        linecolor --> :gray
        label := ""
        path(d.edges)
    end
    @series begin
        seriestype := :path3d
        linecolor --> :black
        label := ""
        linewidth --> 2
        path([(d.positions[i], d.positions[j]) for (i, j) in d.bonds])
    end
    for name in unique(join(symbol.(s.species), '/') for s in S)
        own = [k for k in eachindex(d.sites) if join(symbol.(S[d.sites[k]].species), '/') == name]
        s = S[d.sites[own[1]]]
        r, g, b = round.(Int, 255 .* site_color(s))
        @series begin
            seriestype := :scatter3d
            label := name
            markersize --> 6 * radius(s)
            markercolor --> Symbol(string('#', string(r, base=16, pad=2), string(g, base=16, pad=2), string(b, base=16, pad=2)))
            ntuple(k -> [d.positions[m][k] for m in own], 3)
        end
    end
end

end
