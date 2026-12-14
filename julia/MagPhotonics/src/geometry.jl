# Geometry model. It maps 1:1 onto the MAGPARSER C ABI (src/db/pic_api.h):
#   * coordinates: Float64 micrometres while a cell is being built, snapped once to Int64
#     database units (dbu, default 1 nm) when a layout is flattened / exported;
#   * a polygon is an outer ring plus hole rings, no repeated closing point,
#     outer counter-clockwise, holes clockwise (nonzero winding, as mpr_from_rings expects);
#   * a layer is (layer, datatype).

"GDS/OASIS layer number and datatype."
struct Layer
    layer::Int32
    datatype::Int32
end
Layer(l::Integer) = Layer(Int32(l), Int32(0))
Base.show(io::IO, l::Layer) = print(io, "Layer(", l.layer, "/", l.datatype, ")")
Base.isless(a::Layer, b::Layer) = (a.layer, a.datatype) < (b.layer, b.datatype)

const Pt = NTuple{2,Float64}
const IPt = NTuple{2,Int64}

"Polygon in micrometres (Float64), with optional holes."
struct Polygon
    outer::Vector{Pt}
    holes::Vector{Vector{Pt}}
end
Polygon(outer::Vector{Pt}) = Polygon(outer, Vector{Pt}[])
Polygon(outer::AbstractVector) = Polygon([(Float64(p[1]), Float64(p[2])) for p in outer])

"Polygon in integer database units, after snapping."
struct IPolygon
    outer::Vector{IPt}
    holes::Vector{Vector{IPt}}
end
IPolygon(outer::Vector{IPt}) = IPolygon(outer, Vector{IPt}[])

# ---------------------------------------------------------------- basic ring measures
"Twice the signed area of a ring (shoelace, fan about the first vertex, exact in Int128 for dbu rings)."
function area2(r::AbstractVector{IPt})
    n = length(r); n < 3 && return Int128(0)
    x0, y0 = r[1]; s = Int128(0)
    @inbounds for i in 2:n-1
        ax = Int128(r[i][1] - x0); ay = Int128(r[i][2] - y0)
        bx = Int128(r[i+1][1] - x0); by = Int128(r[i+1][2] - y0)
        s += ax * by - ay * bx
    end
    s
end
function area2(r::AbstractVector{Pt})
    n = length(r); n < 3 && return 0.0
    x0, y0 = r[1]; s = 0.0
    @inbounds for i in 2:n-1
        s += (r[i][1] - x0) * (r[i+1][2] - y0) - (r[i][2] - y0) * (r[i+1][1] - x0)
    end
    s
end
"Area of a polygon (outer minus holes); dbu^2 for IPolygon, um^2 for Polygon."
area(p::IPolygon) = (abs(area2(p.outer)) - sum((abs(area2(h)) for h in p.holes); init=Int128(0))) // 2
area(p::Polygon) = (abs(area2(p.outer)) - sum((abs(area2(h)) for h in p.holes); init=0.0)) / 2

bbox(r::AbstractVector) = (minimum(first, r), minimum(last, r), maximum(first, r), maximum(last, r))
bbox(p::Union{Polygon,IPolygon}) = bbox(p.outer)

orient_ccw(r::Vector{T}) where {T} = area2(r) < 0 ? reverse(r) : r
orient_cw(r::Vector{T}) where {T} = area2(r) > 0 ? reverse(r) : r
"Normalise ring orientation: outer CCW, holes CW."
normalize(p::Polygon) = Polygon(orient_ccw(p.outer), [orient_cw(h) for h in p.holes])
normalize(p::IPolygon) = IPolygon(orient_ccw(p.outer), [orient_cw(h) for h in p.holes])

# ---------------------------------------------------------------- snapping
"Snap a micrometre coordinate to the dbu grid (round half away from zero, deterministic)."
@inline snap1(v::Float64, dbu::Float64) = round(Int64, v / dbu, RoundNearestTiesAway)

"""
    clean_ring(r) -> ring

Remove consecutive duplicates, exact collinear vertices (int64 cross product == 0) and
zero-width spikes (collinear back-tracking). Applied after snapping so that every exported
ring is free of degenerate edges.
"""
function clean_ring(r::Vector{IPt})
    v = copy(r)
    changed = true
    while changed && length(v) >= 3
        changed = false
        out = IPt[]
        n = length(v)
        for i in 1:n
            p = v[i]
            if !isempty(out) && out[end] == p
                changed = true; continue
            end
            push!(out, p)
        end
        while length(out) > 1 && out[end] == out[1]
            pop!(out); changed = true
        end
        n = length(out)
        n < 3 && return IPt[]
        keep = trues(n)
        for i in 1:n
            a = out[mod1(i - 1, n)]; b = out[i]; c = out[mod1(i + 1, n)]
            cr = Int128(b[1] - a[1]) * Int128(c[2] - b[2]) - Int128(b[2] - a[2]) * Int128(c[1] - b[1])
            if cr == 0
                keep[i] = false; changed = true
                break   # remove one at a time to keep neighbourhoods consistent
            end
        end
        v = out[keep]
    end
    length(v) >= 3 ? v : IPt[]
end

"Snap a micrometre polygon to dbu and clean its rings. Returns `nothing` if it degenerates."
function snap(p::Polygon, dbu::Float64)
    o = clean_ring([(snap1(x, dbu), snap1(y, dbu)) for (x, y) in p.outer])
    isempty(o) && return nothing
    hs = Vector{IPt}[]
    for h in p.holes
        hr = clean_ring([(snap1(x, dbu), snap1(y, dbu)) for (x, y) in h])
        isempty(hr) || push!(hs, hr)
    end
    normalize(IPolygon(o, hs))
end

# ---------------------------------------------------------------- exact predicates
@inline function orient(a::IPt, b::IPt, c::IPt)
    v = Int128(b[1] - a[1]) * Int128(c[2] - a[2]) - Int128(b[2] - a[2]) * Int128(c[1] - a[1])
    sign(v)
end
@inline onseg(a::IPt, b::IPt, p::IPt) =
    min(a[1], b[1]) <= p[1] <= max(a[1], b[1]) && min(a[2], b[2]) <= p[2] <= max(a[2], b[2])

"Do closed segments ab and cd intersect (exact)?"
function seg_intersect(a::IPt, b::IPt, c::IPt, d::IPt)
    o1 = orient(a, b, c); o2 = orient(a, b, d); o3 = orient(c, d, a); o4 = orient(c, d, b)
    if o1 != o2 && o3 != o4
        return true
    end
    (o1 == 0 && onseg(a, b, c)) || (o2 == 0 && onseg(a, b, d)) ||
        (o3 == 0 && onseg(c, d, a)) || (o4 == 0 && onseg(c, d, b))
end

"""
    self_intersections(p::IPolygon; maxreport=10) -> Vector{Tuple}

Exact check that all rings of `p` are simple and mutually disjoint (no edge of any ring
touches a non-adjacent edge of any ring). Returns the offending edge pairs. Uses a
y-sorted sweep over edge bounding boxes, so it is fast for the 1e4-vertex rings PCells make.
"""
function self_intersections(p::IPolygon; maxreport::Int=10)
    rings = vcat([p.outer], p.holes)
    edges = Tuple{Int,Int,IPt,IPt}[]        # (ring, index, a, b)
    for (ri, r) in enumerate(rings), i in eachindex(r)
        push!(edges, (ri, i, r[i], r[mod1(i + 1, length(r))]))
    end
    ord = sortperm(edges; by=e -> min(e[3][2], e[4][2]))
    bad = Tuple{Tuple{Int,Int},Tuple{Int,Int}}[]
    active = Int[]
    for k in ord
        e = edges[k]
        ylo = min(e[3][2], e[4][2])
        filter!(j -> max(edges[j][3][2], edges[j][4][2]) >= ylo, active)
        for j in active
            f = edges[j]
            if e[1] == f[1]
                n = length(rings[e[1]])
                # adjacent edges in the same ring share exactly one vertex: allowed
                if mod1(e[2] + 1, n) == f[2] || mod1(f[2] + 1, n) == e[2]
                    # but must not overlap collinearly (spike)
                    if orient(e[3], e[4], f[3]) == 0 && orient(e[3], e[4], f[4]) == 0 && n > 3
                        push!(bad, ((e[1], e[2]), (f[1], f[2])))
                    end
                    continue
                end
            end
            (max(e[3][1], e[4][1]) < min(f[3][1], f[4][1]) || max(f[3][1], f[4][1]) < min(e[3][1], e[4][1])) && continue
            if seg_intersect(e[3], e[4], f[3], f[4])
                push!(bad, ((e[1], e[2]), (f[1], f[2])))
                length(bad) >= maxreport && return bad
            end
        end
        push!(active, k)
    end
    bad
end
is_simple(p::IPolygon) = isempty(self_intersections(p; maxreport=1))

"Minimum edge length (dbu) over all rings."
min_edge(p::IPolygon) = minimum(minimum(hypot(r[i][1] - r[mod1(i + 1, length(r))][1], r[i][2] - r[mod1(i + 1, length(r))][2]) for i in eachindex(r)) for r in vcat([p.outer], p.holes))

# ---------------------------------------------------------------- keyhole (for GDS, which has no holes)
"""
    keyhole(p::IPolygon) -> Vector{IPt}

Bridge every hole into the outer ring with a zero-width cut so the polygon can be written
as one GDS BOUNDARY. Holes are processed by decreasing max-x; each one is bridged from its
rightmost vertex to the nearest visible vertex of the ring built so far (exact visibility
test against all edges).
"""
function keyhole(p::IPolygon)
    isempty(p.holes) && return copy(p.outer)
    ring = copy(p.outer)
    holes = sort(p.holes; by=h -> -maximum(first, h))
    remaining = copy(holes)
    while !isempty(remaining)
        h = popfirst!(remaining)
        hi = argmax(first.(h))
        hv = h[hi]
        others = remaining
        cands = sortperm([(Float64(q[1] - hv[1])^2 + Float64(q[2] - hv[2])^2) for q in ring])
        best = 0
        for ci in cands
            q = ring[ci]
            ok = true
            for r in (ring, h, others...)
                n = length(r)
                for i in 1:n
                    a = r[i]; b = r[mod1(i + 1, n)]
                    (a == q || b == q || a == hv || b == hv) && continue
                    if seg_intersect(hv, q, a, b)
                        ok = false; break
                    end
                end
                ok || break
            end
            if ok
                best = ci; break
            end
        end
        best == 0 && error("keyhole: no visible bridge vertex found")
        # hole is CW; walk it starting at hv, return to hv, then back to ring vertex
        hseq = [h[mod1(hi + k, length(h))] for k in 0:length(h)]
        ring = vcat(ring[1:best], hseq, [ring[best]], ring[best+1:end])
    end
    ring
end

# ---------------------------------------------------------------- transforms
"""
Affine placement: optional mirror about the x axis, then rotation by `rot` degrees
(any angle), then translation (um).
"""
struct Transform
    dx::Float64
    dy::Float64
    rot::Float64      # degrees
    mirror::Bool
end
Transform() = Transform(0.0, 0.0, 0.0, false)
Transform(dx, dy; rot=0.0, mirror=false) = Transform(Float64(dx), Float64(dy), Float64(rot), mirror)

@inline function cosd_exact(a)
    r = mod(a, 360.0)
    r == 0 ? 1.0 : r == 90 ? 0.0 : r == 180 ? -1.0 : r == 270 ? 0.0 : cosd(r)
end
@inline function sind_exact(a)
    r = mod(a, 360.0)
    r == 0 ? 0.0 : r == 90 ? 1.0 : r == 180 ? 0.0 : r == 270 ? -1.0 : sind(r)
end

function (t::Transform)(p::Pt)
    x, y = p
    t.mirror && (y = -y)
    c = cosd_exact(t.rot); s = sind_exact(t.rot)
    (c * x - s * y + t.dx, s * x + c * y + t.dy)
end
transform_angle(t::Transform, a::Float64) = mod((t.mirror ? -a : a) + t.rot, 360.0)

"Composition: (a ∘ b)(p) = a(b(p))."
function Base.:∘(a::Transform, b::Transform)
    o = a((b.dx, b.dy))
    rot = a.mirror ? a.rot - b.rot : a.rot + b.rot
    Transform(o[1], o[2], mod(rot, 360.0), a.mirror ⊻ b.mirror)
end

function (t::Transform)(p::Polygon)
    f = r -> [t(q) for q in r]
    o = f(p.outer); hs = [f(h) for h in p.holes]
    t.mirror ? Polygon(reverse(o), [reverse(h) for h in hs]) : Polygon(o, hs)
end
