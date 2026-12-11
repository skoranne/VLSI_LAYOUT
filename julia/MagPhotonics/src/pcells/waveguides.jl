# Waveguide PCells: straight, bends, S-bends, arbitrary path, tapers.

"Abstract parent of all typed PCell parameter structs."
abstract type PCellParams end

"Validate a parameter struct (throws ArgumentError); specialised per PCell."
check(p::PCellParams) = p

_req(cond, msg) = cond || throw(ArgumentError(msg))

"Generic adaptive sampling of a planar curve f(t), t∈[a,b], to chord tolerance `tol`."
function adaptive_sample(f::Function, a::Float64, b::Float64; tol=1e-3, n0::Int=8, maxdepth=24)
    out = [f(a)]
    function rec(ta, tb, pa, pb, d)
        tm = (ta + tb) / 2; pm = f(tm)
        need = false
        if d < maxdepth
            for q in (0.25, 0.5, 0.75)
                pq = q == 0.5 ? pm : f(ta + q * (tb - ta))
                dx, dy = pb[1] - pa[1], pb[2] - pa[2]; l = hypot(dx, dy)
                dev = l == 0 ? hypot(pq[1] - pa[1], pq[2] - pa[2]) : abs((pq[1] - pa[1]) * dy - (pq[2] - pa[2]) * dx) / l
                dev > tol && (need = true; break)
            end
        end
        if need
            rec(ta, tm, pa, pm, d + 1); rec(tm, tb, pm, pb, d + 1)
        else
            push!(out, pb)
        end
    end
    ts = range(a, b; length=n0 + 1)
    for i in 1:n0
        rec(ts[i], ts[i+1], f(ts[i]), f(ts[i+1]), 0)
    end
    out
end

"""
    waveguide(path; xs=strip(), width=xs.width, width_fn=nothing, tol=1e-3, name="wg")

Draw every section of cross-section `xs` along `path`. `width_fn(s)` (s = arclength, um)
overrides the constant core width (tapers, width profiles). Ports `o1` (start, facing
backwards) and `o2` (end).
"""
function waveguide(path::Path; xs::XSection=strip(), width=xs.width, width_fn=nothing, tol=1e-3,
                   name::AbstractString="wg", params=Pair{Symbol,Any}[])
    w = width_fn === nothing ? (s -> width) : width_fn
    c = Component(name; params=params, xsection=xs)
    for sec in xs.sections
        lo, hi = section_offsets(sec, w)
        add_polygon!(c, sec.layer, path_polygon(path, lo, hi; tol=tol))
    end
    L = length(path)
    push!(c.params, :path_length => L)
    x1, y1, a1 = endpose(path)
    add_port!(c, Port("o1", path.x0, path.y0, path.θ0 + 180, w(0.0); layer=xs.sections[1].layer, xs=xs.name))
    add_port!(c, Port("o2", x1, y1, a1, w(L); layer=xs.sections[1].layer, xs=xs.name))
    c
end

# ---------------------------------------------------------------- straight
Base.@kwdef struct StraightParams <: PCellParams
    length::Float64 = 10.0
    width::Float64 = 0.5
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::StraightParams) = (_req(p.length > 0, "length > 0"); _req(p.width > 0, "width > 0"); p)
function straight(p::StraightParams)
    check(p)
    path = straight!(Path(), p.length)
    waveguide(path; xs=p.xs, width=p.width, tol=p.tol,
        name=cellname("straight", [:L => p.length, :w => p.width, :xs => p.xs.name]),
        params=[:length => p.length, :width => p.width])
end
straight(; kw...) = straight(StraightParams(; kw...))

# ---------------------------------------------------------------- bends
Base.@kwdef struct BendParams <: PCellParams
    radius::Float64 = 10.0
    angle::Float64 = 90.0            # degrees, + = left (CCW)
    width::Float64 = 0.5
    kind::Symbol = :circular         # :circular | :euler
    pfrac::Float64 = 0.5             # Euler fraction (euler only)
    effective::Bool = true           # euler: radius is the effective radius
    xs::XSection = strip()
    tol::Float64 = 1e-3              # max sagitta / chord error (um)
end
function check(p::BendParams)
    _req(p.radius > p.width / 2, "radius must exceed width/2")
    _req(0 < abs(p.angle) <= 180, "|angle| in (0,180]")
    _req(p.kind in (:circular, :euler), "kind :circular or :euler")
    _req(0 < p.pfrac <= 1, "pfrac in (0,1]")
    p
end
function bend(p::BendParams)
    check(p)
    path = Path()
    p.kind === :circular ? arc!(path, p.radius, p.angle) : euler!(path, p.radius, p.angle; pfrac=p.pfrac, effective=p.effective)
    waveguide(path; xs=p.xs, width=p.width, tol=p.tol,
        name=cellname("bend_" * String(p.kind), [:R => p.radius, :a => p.angle, :w => p.width, :p => p.pfrac]),
        params=[:radius => p.radius, :angle => p.angle, :kind => p.kind, :pfrac => p.pfrac])
end
bend(; kw...) = bend(BendParams(; kw...))
euler_bend(; kw...) = bend(BendParams(; kind=:euler, kw...))

# ---------------------------------------------------------------- S-bend
Base.@kwdef struct SBendParams <: PCellParams
    length::Float64 = 20.0
    offset::Float64 = 5.0
    width::Float64 = 0.5
    kind::Symbol = :circular          # :circular | :cosine | :euler
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::SBendParams) = (_req(p.length > 0, "length > 0"); _req(p.kind in (:circular, :cosine, :euler), "bad kind"); p)
function sbend(p::SBendParams)
    check(p)
    path = sbend!(Path(), p.length, p.offset; kind=p.kind)
    waveguide(path; xs=p.xs, width=p.width, tol=p.tol,
        name=cellname("sbend_" * String(p.kind), [:L => p.length, :dy => p.offset, :w => p.width]),
        params=[:length => p.length, :offset => p.offset, :kind => p.kind])
end
sbend(; kw...) = sbend(SBendParams(; kw...))

# ---------------------------------------------------------------- tapers
"Normalised width profiles u∈[0,1] -> w."
function taper_profile(kind::Symbol, w1, w2)
    kind === :linear && return u -> w1 + (w2 - w1) * u
    kind === :parabolic && return u -> sqrt(w1^2 + (w2^2 - w1^2) * u)
    kind === :exponential && return u -> w1 * (w2 / w1)^u
    throw(ArgumentError("taper profile $kind"))
end

"""
Length of a taper whose edge half-angle never exceeds `angle` degrees (adiabatic by angle):
L = max_u |dw/du| / (2 tan α).
"""
function taper_length_for_angle(kind::Symbol, w1, w2, angle)
    f = taper_profile(kind, w1, w2)
    m = maximum(abs(f(min(u + 1e-6, 1.0)) - f(max(u - 1e-6, 0.0))) / (min(u + 1e-6, 1.0) - max(u - 1e-6, 0.0)) for u in range(0, 1; length=2001))
    m / (2tan(deg2rad(angle)))
end

Base.@kwdef struct TaperParams <: PCellParams
    width1::Float64 = 0.5
    width2::Float64 = 3.0
    length::Float64 = 0.0            # 0 => derived from `angle`
    angle::Float64 = 0.0             # max edge half-angle (deg) when length == 0
    profile::Symbol = :linear        # :linear | :parabolic | :exponential
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
function check(p::TaperParams)
    _req(p.width1 > 0 && p.width2 > 0, "widths > 0")
    _req(p.length > 0 || 0 < p.angle < 90, "give length > 0 or 0 < angle < 90")
    _req(p.profile in (:linear, :parabolic, :exponential), "profile")
    p
end
function taper(p::TaperParams)
    check(p)
    L = p.length > 0 ? p.length : taper_length_for_angle(p.profile, p.width1, p.width2, p.angle)
    f = taper_profile(p.profile, p.width1, p.width2)
    path = straight!(Path(), L)
    c = waveguide(path; xs=p.xs, width_fn=s -> f(clamp(s / L, 0.0, 1.0)), tol=p.tol,
        name=cellname("taper_" * String(p.profile), [:w1 => p.width1, :w2 => p.width2, :L => L]),
        params=[:width1 => p.width1, :width2 => p.width2, :length => L, :profile => p.profile])
    c
end
taper(; kw...) = taper(TaperParams(; kw...))

"""
    path_waveguide(path; xs, width, width_fn, tol) -> Component

Waveguide along an arbitrary path (any mix of straights, arcs, Euler pieces, S-bends and
parametric curves) with an optional width profile `width_fn(s)`.
"""
path_waveguide(path::Path; name="path_wg", kw...) = waveguide(path; name=name, kw...)
