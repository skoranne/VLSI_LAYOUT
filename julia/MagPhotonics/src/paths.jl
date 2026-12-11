# Centre-line paths (straights, circular arcs, clothoid/Euler pieces, S-bends, arbitrary
# parametric curves), a width profile, and tolerance-driven discretisation of the edges.

abstract type AbstractSeg end

"""
Linear-curvature segment (clothoid). κ0 == κ1 == 0 is a straight, κ0 == κ1 ≠ 0 an arc.
Local frame: starts at the origin heading along +x.
"""
struct CurveSeg <: AbstractSeg
    L::Float64
    κ0::Float64
    κ1::Float64
end

"Arbitrary C1 curve f(u), u∈[0,1], given in a local frame; arclength tabulated."
struct ParamSeg <: AbstractSeg
    f::Function
    utab::Vector{Float64}
    stab::Vector{Float64}
    θ0::Float64          # tangent angle of f at u=0 (rad), removed when placing
end

seglen(s::CurveSeg) = s.L
seglen(s::ParamSeg) = s.stab[end]

# Gauss-Legendre 8 nodes/weights on [-1,1]
const GL8_X = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
    0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
const GL8_W = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
    0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)

@inline θ_at(c::CurveSeg, s) = c.κ0 * s + (c.κ1 - c.κ0) * s^2 / (2c.L)
@inline κ_at(c::CurveSeg, s) = c.κ0 + (c.κ1 - c.κ0) * s / c.L

"Position and tangent angle (rad) at arclength s along a CurveSeg, local frame."
function seg_eval(c::CurveSeg, s::Float64)
    θ = θ_at(c, s)
    if c.κ0 == 0 && c.κ1 == 0
        return (s, 0.0, 0.0)
    elseif c.κ0 == c.κ1
        R = 1 / c.κ0
        return (R * sin(θ), R * (1 - cos(θ)), θ)
    end
    # Fresnel-type integral by composite Gauss-Legendre
    dθmax = max(abs(c.κ0), abs(c.κ1)) * s
    n = max(2, ceil(Int, dθmax / 0.25) + 1)
    h = s / n; x = 0.0; y = 0.0
    for k in 0:n-1
        a = k * h
        for j in 1:8
            u = a + h * (GL8_X[j] + 1) / 2
            t = θ_at(c, u)
            x += GL8_W[j] * cos(t) * h / 2
            y += GL8_W[j] * sin(t) * h / 2
        end
    end
    (x, y, θ)
end

function ParamSeg(f::Function; ntab::Int=2049)
    utab = collect(range(0.0, 1.0; length=ntab))
    stab = zeros(ntab)
    for i in 2:ntab
        # 3-point Gauss on each sub-interval of the speed |f'(u)|
        a, b = utab[i-1], utab[i]; acc = 0.0
        for (xg, wg) in ((-0.7745966692414834, 5 / 9), (0.0, 8 / 9), (0.7745966692414834, 5 / 9))
            u = (a + b) / 2 + (b - a) / 2 * xg
            dx, dy = _deriv(f, u)
            acc += wg * hypot(dx, dy) * (b - a) / 2
        end
        stab[i] = stab[i-1] + acc
    end
    dx, dy = _deriv(f, 0.0)
    ParamSeg(f, utab, stab, atan(dy, dx))
end
@inline function _deriv(f, u)
    if u < 1e-5          # second-order one-sided differences at the ends
        h = 1e-5; a = f(u); b = f(u + h); c = f(u + 2h)
        return ((-3a[1] + 4b[1] - c[1]) / (2h), (-3a[2] + 4b[2] - c[2]) / (2h))
    elseif u > 1 - 1e-5
        h = 1e-5; a = f(u); b = f(u - h); c = f(u - 2h)
        return ((3a[1] - 4b[1] + c[1]) / (2h), (3a[2] - 4b[2] + c[2]) / (2h))
    end
    h = 1e-6; pa = f(u - h); pb = f(u + h)
    ((pb[1] - pa[1]) / 2h, (pb[2] - pa[2]) / 2h)
end
function _u_of_s(p::ParamSeg, s)
    s <= 0 && return 0.0
    s >= p.stab[end] && return 1.0
    i = searchsortedlast(p.stab, s)
    i = clamp(i, 1, length(p.stab) - 1)
    t = (s - p.stab[i]) / (p.stab[i+1] - p.stab[i])
    p.utab[i] + t * (p.utab[i+1] - p.utab[i])
end
function seg_eval(p::ParamSeg, s::Float64)
    u = _u_of_s(p, s)
    f0 = p.f(0.0); q = p.f(u); dx, dy = _deriv(p.f, u)
    c, sn = cos(-p.θ0), sin(-p.θ0)
    X = q[1] - f0[1]; Y = q[2] - f0[2]
    (c * X - sn * Y, sn * X + c * Y, atan(dy, dx) - p.θ0)
end

"A centre-line path: start pose plus a list of segments."
mutable struct Path
    x0::Float64
    y0::Float64
    θ0::Float64              # degrees
    segs::Vector{AbstractSeg}
end
Path(x0=0.0, y0=0.0, θ0deg=0.0) = Path(Float64(x0), Float64(y0), Float64(θ0deg), AbstractSeg[])

Base.length(p::Path) = sum(seglen, p.segs; init=0.0)

"Start pose (x, y, θ rad) of each segment and of the path end."
function poses(p::Path)
    out = Vector{NTuple{3,Float64}}(undef, length(p.segs) + 1)
    x, y, θ = p.x0, p.y0, deg2rad(p.θ0)
    out[1] = (x, y, θ)
    for (i, s) in enumerate(p.segs)
        lx, ly, lθ = seg_eval(s, seglen(s))
        c, sn = cos(θ), sin(θ)
        x, y, θ = x + c * lx - sn * ly, y + sn * lx + c * ly, θ + lθ
        out[i+1] = (x, y, θ)
    end
    out
end

"End pose of the path: (x, y, angle_deg)."
function endpose(p::Path)
    x, y, θ = poses(p)[end]
    (x, y, rad2deg(θ))
end

"Evaluate (x, y, θ) on segment k (with start pose `ps`) at local arclength s."
@inline function _eval(seg, ps, s)
    lx, ly, lθ = seg_eval(seg, s)
    c, sn = cos(ps[3]), sin(ps[3])
    (ps[1] + c * lx - sn * ly, ps[2] + sn * lx + c * ly, ps[3] + lθ)
end

# ---------------------------------------------------------------- builders
straight!(p::Path, L) = (L > 0 && push!(p.segs, CurveSeg(Float64(L), 0.0, 0.0)); p)

"Circular arc of radius R turning by `angle` degrees (positive = left/CCW)."
function arc!(p::Path, R, angle)
    R > 0 || throw(ArgumentError("arc radius must be > 0"))
    angle == 0 && return p
    κ = sign(angle) / R
    push!(p.segs, CurveSeg(abs(deg2rad(angle)) * R, κ, κ)); p
end

"Segments of an Euler bend with minimum radius Rmin, total turn `angle` (deg), Euler fraction pfrac."
function euler_segs(Rmin, angle, pfrac)
    0 < pfrac <= 1 || throw(ArgumentError("Euler fraction p must be in (0,1]"))
    Θ = abs(deg2rad(angle)); sg = sign(angle); κ = sg / Rmin
    θe = pfrac * Θ / 2; Le = 2θe * Rmin; Lc = (1 - pfrac) * Θ * Rmin
    segs = AbstractSeg[CurveSeg(Le, 0.0, κ)]
    Lc > 0 && push!(segs, CurveSeg(Lc, κ, κ))
    push!(segs, CurveSeg(Le, κ, 0.0))
    segs
end

"Endpoint (x,y) of an Euler bend in the local frame."
function euler_end(Rmin, angle, pfrac)
    q = Path(); append!(q.segs, euler_segs(Rmin, angle, pfrac)); e = endpose(q); (e[1], e[2])
end

"""
Minimum radius such that a 90° (or general `angle`) Euler bend with fraction p ends at the
same point as a circular bend of radius R (an 'effective radius' drop-in replacement).
Only defined for |angle| <= 180.
"""
function euler_rmin_effective(R, angle, pfrac)
    target = abs(angle) <= 90 ? R * sin(deg2rad(abs(angle))) : R * (1 - cos(deg2rad(abs(angle))))
    f(rm) = (e = euler_end(rm, abs(angle), pfrac); abs(angle) <= 90 ? e[1] : e[2])
    lo, hi = 1e-3 * R, 2R
    for _ in 1:100
        m = (lo + hi) / 2
        f(m) < target ? (lo = m) : (hi = m)
    end
    (lo + hi) / 2
end

"""
    euler!(p, R, angle; pfrac=0.5, effective=true)

Euler (clothoid) bend. With `effective=true` R is the effective radius (same end point as a
circular bend of radius R, as in gdsfactory/Luceda); otherwise R is the minimum radius.
"""
function euler!(p::Path, R, angle; pfrac=0.5, effective::Bool=true)
    angle == 0 && return p
    Rmin = effective ? euler_rmin_effective(R, angle, pfrac) : Float64(R)
    append!(p.segs, euler_segs(Rmin, angle, pfrac)); p
end

"Arbitrary curve given in a local frame, f(u) for u∈[0,1] (um)."
param!(p::Path, f::Function) = (push!(p.segs, ParamSeg(f)); p)

"""
    sbend!(p, L, dy; kind=:circular, R=nothing, pfrac=0.5)

S-bend that advances L along the current heading and offsets dy laterally.
`:circular` uses two opposite arcs (radius set by L and dy), `:cosine` the raised-cosine
curve, `:euler` two Euler bends of equal angle matched to (L, dy) by bisection.
"""
function sbend!(p::Path, L, dy; kind::Symbol=:circular, pfrac=0.5)
    dy == 0 && return straight!(p, L)
    if kind === :circular
        R = (L^2 + dy^2) / (4abs(dy))
        a = rad2deg(asin(L / (2R)))
        arc!(p, R, sign(dy) * a); arc!(p, R, -sign(dy) * a)
    elseif kind === :cosine
        param!(p, u -> (L * u, dy * (1 - cos(pi * u)) / 2))
    elseif kind === :euler
        # find angle a and Rmin such that two Euler bends (+a, -a) give (L, dy)
        function endxy(a)
            q = Path(); append!(q.segs, euler_segs(1.0, a, pfrac)); append!(q.segs, euler_segs(1.0, -a, pfrac))
            e = endpose(q); (e[1], e[2])
        end
        lo, hi = 1e-6, 89.9
        for _ in 1:100   # aspect ratio dy/x is monotone in a
            m = (lo + hi) / 2; e = endxy(m)
            e[2] / e[1] < abs(dy) / L ? (lo = m) : (hi = m)
        end
        a = (lo + hi) / 2; e = endxy(a); Rmin = L / e[1]
        append!(p.segs, euler_segs(Rmin, sign(dy) * a, pfrac)); append!(p.segs, euler_segs(Rmin, -sign(dy) * a, pfrac))
    else
        throw(ArgumentError("unknown sbend kind $kind"))
    end
    p
end

"""
    waypoint_path(pts; R, bend=:circular, pfrac=0.5) -> Path

Manhattan or all-angle polyline through `pts` with each corner filleted by a bend of
(effective) radius R. Errors if a fillet does not fit in the adjacent straights.
"""
function waypoint_path(pts::AbstractVector; R, bend::Symbol=:circular, pfrac=0.5)
    n = length(pts); n >= 2 || throw(ArgumentError("need >= 2 points"))
    heading(a, b) = atan(b[2] - a[2], b[1] - a[1])
    p = Path(pts[1][1], pts[1][2], rad2deg(heading(pts[1], pts[2])))
    used_prev = 0.0
    for i in 2:n
        Lseg = hypot(pts[i][1] - pts[i-1][1], pts[i][2] - pts[i-1][2])
        if i < n
            t = rad2deg(rem2pi(heading(pts[i], pts[i+1]) - heading(pts[i-1], pts[i]), RoundNearest))
            if abs(t) < 1e-12
                straight!(p, Lseg - used_prev); used_prev = 0.0; continue
            end
            bp = Path()
            bend === :euler ? euler!(bp, R, t; pfrac=pfrac) : arc!(bp, R, t)
            ex, ey, _ = endpose(bp)
            # tangent length of the bend along the incoming/outgoing directions
            ta = ex - ey / tan(deg2rad(t))       # corner to bend start, along the incoming line
            tb = abs(ey / sin(deg2rad(t)))       # corner to bend end, along the outgoing line
            straight_len = Lseg - used_prev - ta
            straight_len < -1e-9 && error("waypoint_path: bend radius $R does not fit at corner $i")
            straight!(p, max(straight_len, 0.0))
            append!(p.segs, bp.segs)
            used_prev = tb
        else
            straight!(p, Lseg - used_prev)
        end
    end
    p
end

# ---------------------------------------------------------------- discretisation
"""
    sample_path(path, offsets; tol=1e-3) -> (s, x, y, θ)

Adaptive sampling of the path so that every offset curve (functions o(s) giving the signed
normal offset, um) deviates from its chord by at most `tol` (um) between samples
(sagitta criterion, checked at the 1/4, 1/2, 3/4 points). Segment junctions are always
samples, so straight/bend joints are exact.
"""
function sample_path(path::Path, offsets::Vector; tol=1e-3, maxdepth=24)
    ps = poses(path)
    S = Float64[]; X = Float64[]; Y = Float64[]; T = Float64[]
    s0 = 0.0
    for (k, seg) in enumerate(path.segs)
        L = seglen(seg)
        ev = s -> _eval(seg, ps[k], s)
        pt(s, o) = (e = ev(s); g = o(s0 + s); (e[1] - g * sin(e[3]), e[2] + g * cos(e[3])))
        function dev(sa, sb, sm, o)
            a = pt(sa, o); b = pt(sb, o); m = pt(sm, o)
            dx, dy = b[1] - a[1], b[2] - a[2]; l = hypot(dx, dy)
            l == 0 ? hypot(m[1] - a[1], m[2] - a[2]) : abs((m[1] - a[1]) * dy - (m[2] - a[2]) * dx) / l
        end
        function refine!(acc, sa, sb, depth)
            need = false
            if depth < maxdepth
                for o in offsets, q in (0.25, 0.5, 0.75)
                    if dev(sa, sb, sa + q * (sb - sa), o) > tol
                        need = true; break
                    end
                end
            end
            if need
                sm = (sa + sb) / 2
                refine!(acc, sa, sm, depth + 1); refine!(acc, sm, sb, depth + 1)
            else
                push!(acc, sb)
            end
        end
        dθ = seg isa CurveSeg ? max(abs(seg.κ0), abs(seg.κ1)) * L : 1.0
        n0 = max(1, ceil(Int, dθ / (pi / 8)))
        acc = Float64[0.0]
        for i in 1:n0
            refine!(acc, (i - 1) * L / n0, i * L / n0, 0)
        end
        acc[end] = L
        for (j, s) in enumerate(acc)
            (k > 1 && j == 1) && continue          # junction already present
            e = ev(s)
            push!(S, s0 + s); push!(X, e[1]); push!(Y, e[2]); push!(T, e[3])
        end
        s0 += L
    end
    (S, X, Y, T)
end

"""
Check that the offsets never exceed the local radius of curvature on the concave side
(which would make the edge fold over itself).
"""
function check_offsets(path::Path, offsets::Vector)
    s0 = 0.0
    for seg in path.segs
        L = seglen(seg)
        if seg isa CurveSeg
            for s in range(0, L; length=33), o in offsets
                κ = κ_at(seg, s); g = o(s0 + s)
                κ * g >= 1 - 1e-9 && throw(ArgumentError("offset $(g) um exceeds bend radius $(1/abs(κ)) um: edge would self-intersect"))
            end
        end
        s0 += L
    end
end

"Polygon for a path section between normal offsets lo(s) < hi(s)."
function path_polygon(path::Path, lo::Function, hi::Function; tol=1e-3)
    check_offsets(path, [lo, hi])
    S, X, Y, T = sample_path(path, [lo, hi]; tol=tol)
    left = [(X[i] - hi(S[i]) * sin(T[i]), Y[i] + hi(S[i]) * cos(T[i])) for i in eachindex(S)]
    right = [(X[i] - lo(S[i]) * sin(T[i]), Y[i] + lo(S[i]) * cos(T[i])) for i in eachindex(S)]
    normalize(Polygon(vcat(right, reverse(left))))
end

"Polygon (with hole) for a closed path (start pose == end pose)."
function closed_path_polygon(path::Path, lo::Function, hi::Function; tol=1e-3)
    e = endpose(path)
    (abs(e[1] - path.x0) < 1e-9 && abs(e[2] - path.y0) < 1e-9) || throw(ArgumentError("path is not closed"))
    check_offsets(path, [lo, hi])
    S, X, Y, T = sample_path(path, [lo, hi]; tol=tol)
    n = length(S) - 1               # last sample duplicates the first
    a = [(X[i] - hi(S[i]) * sin(T[i]), Y[i] + hi(S[i]) * cos(T[i])) for i in 1:n]
    b = [(X[i] - lo(S[i]) * sin(T[i]), Y[i] + lo(S[i]) * cos(T[i])) for i in 1:n]
    # outer ring is the one with larger |area|
    abs(area2(a)) > abs(area2(b)) ? normalize(Polygon(a, [b])) : normalize(Polygon(b, [a]))
end
