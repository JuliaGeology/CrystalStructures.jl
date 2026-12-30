"The reciprocal vector of the plane `(h,k,l)` (1/Å): along its normal, with length one over the spacing."
reciprocal(c::Crystal, hkl) = inv(c.lattice)' * SVector{3,Float64}(hkl[1], hkl[2], hkl[3])

"Unit normal of the plane `(h,k,l)`."
plane_normal(c::Crystal, hkl) = normalize(reciprocal(c, hkl))

"Spacing of the lattice planes `(h,k,l)` (Å)."
plane_spacing(c::Crystal, hkl) = 1 / norm(reciprocal(c, hkl))

"The rotations of the crystal in Cartesian coordinates, each once: its point group."
function point_group(c::Crystal)
    A, B = c.lattice, inv(c.lattice)
    [A * W * B for W in unique!([op.rotation for op in c.symmetry])]
end

"All planes `(h,k,l)` that symmetry makes equal to the given one, the two sides of each counted as one."
function equivalent_planes(c::Crystal, hkl)
    h = SVector{3,Int}(hkl[1], hkl[2], hkl[3])
    unique!([upright(op.rotation' * h) for op in c.symmetry])
end

"The one of `h` and `-h` whose last index that is not zero is positive."
function upright(h::SVector{3,Int})
    for i in 3:-1:1; h[i] == 0 || return h[i] > 0 ? h : -h; end
    h
end
