# Directional couplers, MMIs, Y-branches, and MZIs composed from them.

Base.@kwdef struct DCParams <: PCellParams
    gap::Float64 = 0.2               # edge-to-edge gap in the coupling section
    length::Float64 = 10.0           # coupling length
    width::Float64 = 0.5
    port_pitch::Float64 = 4.0        # centre-to-centre spacing of the port pairs
    sbend_length::Float64 = 10.0
    sbend_kind::Symbol = :cosine
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::DCParams) = (_req(p.gap > 0, "gap>0"); _req(p.length >= 0, "length>=0");
    _req(p.port_pitch > p.gap + p.width, "port_pitch > gap+width"); p)

"""
Directional coupler. Ports o1 (west, bottom), o2 (west, top), o3 (east, top),
o4 (east, bottom). Each arm is one continuous path (S-bend, straight, S-bend).
"""
function directional_coupler(p::DCParams)
    check(p)
    c = Component(cellname("dc", [:g => p.gap, :L => p.length, :w => p.width, :pitch => p.port_pitch]);
        params=[:gap => p.gap, :length => p.length, :width => p.width, :port_pitch => p.port_pitch], xsection=p.xs)
    yc = (p.gap + p.width) / 2; ys = p.port_pitch / 2; dy = ys - yc
    x0 = -(p.length / 2 + p.sbend_length)
    arm = Path(x0, -ys, 0.0)
    sbend!(arm, p.sbend_length, dy; kind=p.sbend_kind); straight!(arm, p.length); sbend!(arm, p.sbend_length, -dy; kind=p.sbend_kind)
    wg = waveguide(arm; xs=p.xs, width=p.width, tol=p.tol, name=c.name * "_arm")
    place!(c, wg, "bot"); place!(c, wg, "top"; t=Transform(0.0, 0.0, 0.0, true))
    expose_port!(c, "bot", "o1", "o1"); expose_port!(c, "top", "o1", "o2")
    expose_port!(c, "top", "o2", "o3"); expose_port!(c, "bot", "o2", "o4")
    c
end
directional_coupler(; kw...) = directional_coupler(DCParams(; kw...))

Base.@kwdef struct MMIParams <: PCellParams
    n_in::Int = 1
    n_out::Int = 2
    width::Float64 = 0.5             # access waveguide width
    body_width::Float64 = 2.5
    body_length::Float64 = 5.5
    taper_width::Float64 = 1.0
    taper_length::Float64 = 5.0
    port_spacing::Float64 = 1.25     # centre spacing of the access tapers at the body
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
function check(p::MMIParams)
    _req(p.n_in in (1, 2) && p.n_out in (1, 2), "1x1, 1x2, 2x1, 2x2")
    _req(p.taper_width <= p.port_spacing || max(p.n_in, p.n_out) == 1, "tapers would overlap")
    _req(p.port_spacing + p.taper_width <= p.body_width, "tapers wider than body")
    p
end

"""
MMI with 1 or 2 inputs/outputs. Access tapers abut the body (no overlaps). Ports
o1 (west, lower/only), o2 (west upper, 2xN), then east ports numbered from the top:
for 1x2: o2 (east top), o3 (east bottom); for 2x2: o3 (east top), o4 (east bottom).
"""
function mmi(p::MMIParams)
    check(p)
    c = Component(cellname("mmi$(p.n_in)x$(p.n_out)", [:W => p.body_width, :L => p.body_length, :wt => p.taper_width, :Lt => p.taper_length, :s => p.port_spacing]);
        params=[:n_in => p.n_in, :n_out => p.n_out, :body_width => p.body_width, :body_length => p.body_length], xsection=p.xs)
    L = p.body_length; W = p.body_width
    for sec in p.xs.sections
        hw = (sec.scale * W + sec.add) / 2
        add_polygon!(c, sec.layer, Polygon([(0.0, -hw), (L, -hw), (L, hw), (0.0, hw)]))
    end
    tp = taper(width1=p.width, width2=p.taper_width, length=p.taper_length, xs=p.xs, tol=p.tol)
    ys(n) = n == 1 ? [0.0] : [-p.port_spacing / 2, p.port_spacing / 2]
    k = 0
    for (j, y) in enumerate(ys(p.n_in))
        # taper o2 (wide end, facing +x) must face the body's west edge at (0,y)
        place!(c, tp, "in$j"; t=align_transform(port(tp, "o2"), Port("t", 0.0, y, 180.0, p.taper_width)))
        k += 1; expose_port!(c, "in$j", "o1", "o$k")
    end
    for (j, y) in enumerate(reverse(ys(p.n_out)))
        place!(c, tp, "out$j"; t=align_transform(port(tp, "o2"), Port("t", L, y, 0.0, p.taper_width)))
        k += 1; expose_port!(c, "out$j", "o1", "o$k")
    end
    c
end
mmi(; kw...) = mmi(MMIParams(; kw...))

Base.@kwdef struct YBranchParams <: PCellParams
    width::Float64 = 0.5
    taper_length::Float64 = 5.0       # stem widens from width to 2*width
    arm_length::Float64 = 15.0
    arm_separation::Float64 = 2.0     # centre spacing of the output ports
    sbend_kind::Symbol = :cosine
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::YBranchParams) = (_req(p.arm_separation > p.width, "arm_separation > width"); p)

"Y-branch: input o1 (west), outputs o2 (east top), o3 (east bottom)."
function ybranch(p::YBranchParams)
    check(p)
    c = Component(cellname("ybranch", [:w => p.width, :Lt => p.taper_length, :La => p.arm_length, :sep => p.arm_separation]);
        params=[:width => p.width, :taper_length => p.taper_length, :arm_length => p.arm_length, :arm_separation => p.arm_separation], xsection=p.xs)
    tp = taper(width1=p.width, width2=2p.width, length=p.taper_length, xs=p.xs, tol=p.tol)
    place!(c, tp, "stem")
    dy = p.arm_separation / 2 - p.width / 2
    arm = waveguide(sbend!(Path(0.0, 0.0, 0.0), p.arm_length, dy; kind=p.sbend_kind); xs=p.xs, width=p.width, tol=p.tol, name=c.name * "_arm")
    place!(c, arm, "top"; t=Transform(p.taper_length, p.width / 2))
    place!(c, arm, "bot"; t=Transform(p.taper_length, -p.width / 2, rot=0.0, mirror=true))
    expose_port!(c, "stem", "o1", "o1"); expose_port!(c, "top", "o2", "o2"); expose_port!(c, "bot", "o2", "o3")
    c
end
ybranch(; kw...) = ybranch(YBranchParams(; kw...))

Base.@kwdef struct MZIParams <: PCellParams
    splitter::Symbol = :mmi           # :mmi | :ybranch
    delta_length::Float64 = 20.0      # bottom arm minus top arm path length (um)
    radius::Float64 = 10.0
    arm_height::Float64 = 2.0         # vertical straight of the shorter (top) arm detour
    width::Float64 = 0.5
    bend_kind::Symbol = :circular
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
check(p::MZIParams) = (_req(p.splitter in (:mmi, :ybranch), "splitter"); _req(p.delta_length >= 0, "delta_length >= 0"); p)

"U-shaped detour arm: right-angle up/down, `h` vertical straight, back. dir = +1 up, -1 down."
function detour_path(R, h, dir; kind=:circular)
    p = Path()
    b!(a) = kind === :euler ? euler!(p, R, a) : arc!(p, R, a)
    b!(90dir); straight!(p, h); b!(-90dir); b!(-90dir); straight!(p, h); b!(90dir)
    p
end

"""
Mach-Zehnder interferometer composed with `connect!` from a splitter, two detour arms
(the bottom one longer by `delta_length`) and a mirrored combiner. Ports o1 (in), o2 (out).
Arm path-length difference is exact by construction.
"""
function mzi(p::MZIParams)
    check(p)
    c = Component(cellname("mzi", [:dL => p.delta_length, :R => p.radius, :s => p.splitter]);
        params=[:splitter => p.splitter, :delta_length => p.delta_length, :radius => p.radius], xsection=p.xs)
    sp = p.splitter === :mmi ? mmi(width=p.width, xs=p.xs, tol=p.tol) : ybranch(width=p.width, xs=p.xs, tol=p.tol)
    place!(c, sp, "split")
    top = waveguide(detour_path(p.radius, p.arm_height, +1; kind=p.bend_kind); xs=p.xs, width=p.width, tol=p.tol, name=c.name * "_top")
    bot = waveguide(detour_path(p.radius, p.arm_height + p.delta_length / 2, -1; kind=p.bend_kind); xs=p.xs, width=p.width, tol=p.tol, name=c.name * "_bot")
    connect!(c, top, "top", "o1" => ("split", "o2"))
    connect!(c, bot, "bot", "o1" => ("split", "o3"))
    connect!(c, sp, "comb", "o2" => ("top", "o2"); mirror=true)
    connect_ports!(c, "comb" => "o3", "bot" => "o2")
    expose_port!(c, "split", "o1", "o1"); expose_port!(c, "comb", "o1", "o2")
    c
end
mzi(; kw...) = mzi(MZIParams(; kw...))
