module MakieExt

using CrystalStructures, Makie
using CrystalStructures: radius, site_color, title
using Makie.GeometryBasics: GLTriangleFace
import CrystalStructures: crystalplot, crystalplot!

block(::AbstractCrystal) = (; polyhedra=true, complete=true)
block(::AbstractStructure) = (; polyhedra=false, complete=false)

function crystalplot(c::AbstractStructure; figure=(;), axis=(;), kw...)
    f = Figure(; figure...)
    ax = Axis3(f[1, 1]; aspect=:data, title=title(c), viewmode=:fit, axis...)
    hidedecorations!(ax)
    hidespines!(ax)
    crystalplot!(ax, c; kw...)
    f
end

function crystalplot!(ax, c::AbstractStructure; bonds=true, edges=true, atomscale=0.35, kw...)        # the others are for `drawing`
    d = drawing(c; block(c)..., kw...)
    S = sites(c)
    at = Point3f.(d.positions)
    color = [RGBf(site_color(S[i])...) for i in d.sites]
    if !isempty(d.polyhedra)
        points = Point3f[]
        faces = GLTriangleFace[]
        shade = RGBAf[]
        for p in d.polyhedra, f in p.faces
            n = length(points)
            append!(points, Point3f.(f))
            append!(shade, fill(RGBAf(color[p.atom], 0.35), length(f)))
            for k in 2:length(f)-1
                push!(faces, GLTriangleFace(n + 1, n + k, n + k + 1))
            end
        end
        mesh!(ax, points, faces; color=shade, transparency=true)
        linesegments!(ax, [q for p in d.polyhedra for f in p.faces for k in eachindex(f) for q in (Point3f(f[k]), Point3f(f[mod1(k + 1, end)]))]; color=(:black, 0.25), linewidth=0.75)
    end
    if bonds && !isempty(d.bonds)          # each half in the colour of its atom
        linesegments!(ax, [q for (i, j) in d.bonds for q in (at[i], (at[i] + at[j]) / 2, (at[i] + at[j]) / 2, at[j])]; color=[color[k] for (i, j) in d.bonds for k in (i, i, j, j)], linewidth=4)
    end
    edges && !isempty(d.edges) && linesegments!(ax, [Point3f(q) for e in d.edges for q in e]; color=:gray40, linewidth=1)
    meshscatter!(ax, at; color, markersize=[Float32(atomscale * radius(S[i])) for i in d.sites])
    ax
end

end
