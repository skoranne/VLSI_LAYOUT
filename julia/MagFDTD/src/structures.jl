# From MagPhotonics components + layer stack to simulation dielectric descriptions:
#   * effective-index 2.5D (`planar_eim`): in-plane map, core/slab/etch regions get their
#     vertical slab effective indices;
#   * x–z cross-section (`planar_xz`): the layout cut along y = ycut, with the full stack
#     (substrate, BOX, core, partial etches, cladding) in the (x, z) plane;
#   * full 3D (`stacked_3d`): exact vertical-sidewall stack.

using MagPhotonics
const MPh = MagPhotonics

_layer_polys(c, l::MPh.Layer) = [p for (ll, p) in MPh.flat_polygons(c) if ll == l]

"""
    planar_eim(c, stack; λ=1.55, pol=:TE) -> (Planar, neffs)

Effective-index (2.5D) description: background = cladding index, slab regions = slab
n_eff, core = core n_eff, shallow-etched core = shallow n_eff (vertical TE slab modes).
"""
function planar_eim(c::MPh.Component, st::MPh.LayerStack=MPh.SOI220(); λ=1.55, pol::Symbol=:TE)
    n = MPh.stack_neffs(st, λ; pol=pol)
    pl = Planar(n.clad^2)
    for l in st.layers
        l.name == "slab" && paint_layer!(pl, _layer_polys(c, l.layer), n.slab^2)
    end
    paint_layer!(pl, _layer_polys(c, st["core"].layer), n.core^2)
    for l in st.layers
        l.etch && paint_layer!(pl, _layer_polys(c, l.layer), n.shallow^2; only_over=n.core^2)
    end
    pl, n
end

"x-intervals where the polygons cross the line y = yc."
function cut_intervals(polys, yc)
    iv = NTuple{2,Float64}[]
    for p in polys
        xs = Float64[]
        for r in vcat([p.outer], p.holes), e in eachindex(r)
            (xa, ya) = r[e]; (xb, yb) = r[e == length(r) ? 1 : e + 1]
            if (ya <= yc < yb) || (yb <= yc < ya)
                push!(xs, xa + (yc - ya) * (xb - xa) / (yb - ya))
            end
        end
        sort!(xs)
        for q in 1:2:length(xs)-1
            push!(iv, (xs[q], xs[q+1]))
        end
    end
    iv
end

_rect(x0, x1, z0, z1) = MPh.Polygon([(x0, z0), (x1, z0), (x1, z1), (x0, z1)])

"""
    planar_xz(c, stack; ycut=0, λ=1.55, xr=(-1e3,1e3), substrate=true) -> Planar

Side view (code y = physical z) of the layout cut along y = ycut: substrate below the
BOX, BOX, drawn layers with their thicknesses, etches removing material down to their
zmin, cladding above.
"""
function planar_xz(c::MPh.Component, st::MPh.LayerStack=MPh.SOI220(); ycut=0.0, λ=1.55, xr=(-1e4, 1e4), substrate::Bool=true)
    nclad = MPh.index(st.cladding, λ)
    pl = Planar(nclad^2)
    W = 1e4
    substrate && paint_layer!(pl, [_rect(xr[1], xr[2], -W, -st.box_thickness)], MPh.index(st.substrate, λ)^2)
    paint_layer!(pl, [_rect(xr[1], xr[2], -st.box_thickness, 0.0)], MPh.index(st.box, λ)^2)
    for l in st.layers
        l.etch && continue
        iv = cut_intervals(_layer_polys(c, l.layer), ycut)
        paint_layer!(pl, [_rect(a, b, l.zmin, l.zmin + l.thickness) for (a, b) in iv], MPh.index(l.material, λ)^2)
    end
    for l in st.layers
        l.etch || continue
        target = st[l.etch_of]
        iv = cut_intervals(_layer_polys(c, l.layer), ycut)
        paint_layer!(pl, [_rect(a, b, l.zmin, l.zmin + l.thickness) for (a, b) in iv], MPh.index(l.material, λ)^2;
            only_over=MPh.index(target.material, λ)^2)
    end
    pl
end

"""
    stacked_3d(c, stack; λ=1.55, zr=(-3,3)) -> Stacked

Exact vertical-sidewall 3D description: one Planar per z-interval between layer
boundaries.
"""
function stacked_3d(c::MPh.Component, st::MPh.LayerStack=MPh.SOI220(); λ=1.55, zr=(-3.0, 3.0))
    zs = Float64[zr[1], zr[2], -st.box_thickness, 0.0]
    for l in st.layers
        push!(zs, l.zmin, l.zmin + l.thickness)
    end
    zs = sort(unique(filter(z -> zr[1] <= z <= zr[2], zs)))
    slabs = Tuple{Float64,Float64,Planar}[]
    for q in 1:length(zs)-1
        z0, z1 = zs[q], zs[q+1]; zm = (z0 + z1) / 2
        bg = zm < -st.box_thickness ? st.substrate : zm < 0 ? st.box : st.cladding
        pl = Planar(MPh.index(bg, λ)^2)
        for l in st.layers
            (l.etch || !(l.zmin <= zm <= l.zmin + l.thickness)) && continue
            paint_layer!(pl, _layer_polys(c, l.layer), MPh.index(l.material, λ)^2)
        end
        for l in st.layers
            (l.etch && l.zmin <= zm <= l.zmin + l.thickness) || continue
            paint_layer!(pl, _layer_polys(c, l.layer), MPh.index(l.material, λ)^2; only_over=MPh.index(st[l.etch_of].material, λ)^2)
        end
        push!(slabs, (z0 == zr[1] ? -1e9 : z0, z1 == zr[2] ? 1e9 : z1, pl))
    end
    Stacked(slabs)
end
