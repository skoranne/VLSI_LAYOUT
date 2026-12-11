# Ring and racetrack resonators (all-pass / add-drop, point or pulley coupler) and
# coupled-ring chains.

Base.@kwdef struct RingParams <: PCellParams
    radius::Float64 = 10.0           # centre-line radius of the bends (um)
    width::Float64 = 0.5             # ring core width
    bus_width::Float64 = 0.5
    gap::Float64 = 0.2               # bus-ring edge gap (um)
    gap_drop::Float64 = NaN          # add-drop: gap of the second bus (NaN => gap)
    coupling_length::Float64 = 0.0   # racetrack straight length (0 => ring)
    coupler::Symbol = :point         # :point | :pulley
    pulley_angle::Float64 = 30.0     # pulley coupler wrap angle (deg)
    add_drop::Bool = false
    bus_extra::Float64 = 2.0         # straight bus beyond the coupler on each side (um)
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
function check(p::RingParams)
    _req(p.radius > p.width, "radius must exceed width")
    _req(p.gap > 0, "gap > 0")
    _req(p.coupling_length >= 0, "coupling_length >= 0")
    _req(p.coupler in (:point, :pulley), "coupler :point | :pulley")
    _req(!(p.coupler === :pulley && p.coupling_length > 0), "pulley coupler only for circular rings")
    _req(0 < p.pulley_angle < 180, "pulley_angle in (0,180)")
    p
end

"Closed racetrack centre line, bottom straight centred on x = 0 at y = -R."
function racetrack_path(R, Lc)
    p = Path(-Lc / 2, -R, 0.0)
    if Lc > 0
        straight!(p, Lc); arc!(p, R, 180); straight!(p, Lc); arc!(p, R, 180)
    else
        arc!(p, R, 360)
    end
    p
end

"Bus path below the ring (point or pulley), heading east; returns (path, x_left, x_right)."
function bus_path(p::RingParams, gap)
    R = p.radius; Lc = p.coupling_length
    yb = -(R + p.width / 2 + gap + p.bus_width / 2)
    if p.coupler === :point
        half = Lc / 2 + R + p.bus_extra
        return straight!(Path(-half, yb, 0.0), 2half)
    end
    Rp = -yb; a = p.pulley_angle / 2; Rb = Rp
    x0 = -(Rp + Rb) * sind(a); y0 = -Rp * cosd(a) + Rb * (1 - cosd(a))
    path = Path(x0 - p.bus_extra, y0, 0.0)
    straight!(path, p.bus_extra); arc!(path, Rb, -a); arc!(path, Rp, 2a); arc!(path, Rb, -a); straight!(path, p.bus_extra)
    path
end

"""
    ring(p::RingParams) -> Component

Ring or racetrack resonator. Ports: `o1` input (west, bus), `o2` through (east, bus) and,
for add-drop, `o3` add (east, top bus) and `o4` drop (west, top bus). The ring is a
single polygon with a hole.
"""
function ring(p::RingParams)
    check(p)
    c = Component(cellname(p.add_drop ? "ring_ad" : "ring_ap",
            [:R => p.radius, :Lc => p.coupling_length, :g => p.gap, :w => p.width, :cpl => p.coupler]);
        params=[:radius => p.radius, :gap => p.gap, :coupling_length => p.coupling_length,
            :coupler => p.coupler, :add_drop => p.add_drop], xsection=p.xs)
    rp = racetrack_path(p.radius, p.coupling_length)
    for sec in p.xs.sections
        lo, hi = section_offsets(sec, s -> p.width)
        add_polygon!(c, sec.layer, closed_path_polygon(rp, lo, hi; tol=p.tol))
    end
    bus = waveguide(bus_path(p, p.gap); xs=p.xs, width=p.bus_width, tol=p.tol, name=c.name * "_bus")
    ib = place!(c, bus, "bus")
    expose_port!(c, "bus", "o1", "o1"); expose_port!(c, "bus", "o2", "o2")
    if p.add_drop
        gd = isnan(p.gap_drop) ? p.gap : p.gap_drop
        bus2 = gd == p.gap ? bus : waveguide(bus_path(p, gd); xs=p.xs, width=p.bus_width, tol=p.tol, name=c.name * "_bus2")
        # mirror about the ring's horizontal symmetry axis (y = 0)
        place!(c, bus2, "bus_drop"; t=Transform(0.0, 0.0, 0.0, true))
        expose_port!(c, "bus_drop", "o2", "o3"); expose_port!(c, "bus_drop", "o1", "o4")
    end
    c
end
ring(; kw...) = ring(RingParams(; kw...))

"Round-trip length of the ring/racetrack centre line (um)."
ring_length(p::RingParams) = 2pi * p.radius + 2p.coupling_length

Base.@kwdef struct CoupledRingParams <: PCellParams
    n::Int = 3
    radius::Float64 = 10.0
    width::Float64 = 0.5
    gap_bus::Float64 = 0.2
    gap_ring::Float64 = 0.3
    coupling_length::Float64 = 0.0
    bus_extra::Float64 = 2.0
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::CoupledRingParams) = (_req(p.n >= 1, "n >= 1"); _req(p.gap_ring > 0 && p.gap_bus > 0, "gaps > 0"); p)

"""
Coupled-ring resonator (CROW): `n` identical rings stacked vertically, a bus below the
first and above the last ring. Ports o1/o2 (bottom bus in/through), o3/o4 (top bus).
"""
function coupled_rings(p::CoupledRingParams)
    check(p)
    c = Component(cellname("crow", [:n => p.n, :R => p.radius, :gb => p.gap_bus, :gr => p.gap_ring]);
        params=[:n => p.n, :radius => p.radius, :gap_bus => p.gap_bus, :gap_ring => p.gap_ring], xsection=p.xs)
    pitch = 2p.radius + p.width + p.gap_ring
    rp = racetrack_path(p.radius, p.coupling_length)
    for k in 0:p.n-1, sec in p.xs.sections
        lo, hi = section_offsets(sec, s -> p.width)
        add_polygon!(c, sec.layer, Transform(0.0, k * pitch)(closed_path_polygon(rp, lo, hi; tol=p.tol)))
    end
    rpar = RingParams(radius=p.radius, width=p.width, bus_width=p.width, gap=p.gap_bus,
        coupling_length=p.coupling_length, bus_extra=p.bus_extra, xs=p.xs, tol=p.tol)
    bus = waveguide(bus_path(rpar, p.gap_bus); xs=p.xs, width=p.width, tol=p.tol, name=c.name * "_bus")
    place!(c, bus, "bus")
    place!(c, bus, "bus_top"; t=Transform(0.0, (p.n - 1) * pitch, 0.0, true))
    expose_port!(c, "bus", "o1", "o1"); expose_port!(c, "bus", "o2", "o2")
    expose_port!(c, "bus_top", "o2", "o3"); expose_port!(c, "bus_top", "o1", "o4")
    c
end
coupled_rings(; kw...) = coupled_rings(CoupledRingParams(; kw...))
