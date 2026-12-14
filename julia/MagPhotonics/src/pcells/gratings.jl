# Grating couplers: uniform / apodized 1D gratings with a linear taper, and focusing
# gratings with confocal elliptical teeth. Teeth are defined by trenches drawn on the
# shallow-etch layer (default LAYER_FC) on top of the full-thickness core region.

"""
Bragg period for a tooth with fill factor `ff` (fraction of the period left unetched):
Λ = λ / (n_eff - n_clad sin θ), n_eff = ff n_core + (1-ff) n_shallow (effective-index estimate).
"""
function grating_period(λ, θ_deg, ff; stack::LayerStack=SOI220(), pol::Symbol=:TE)
    n = stack_neffs(stack, λ; pol=pol)
    neff = ff * n.core + (1 - ff) * n.shallow
    λ / (neff - n.clad * sind(θ_deg))
end

"""
    apodized_teeth(n; λ=1.55, θ=10, ff_start=0.9, ff_end=0.6, profile=:linear) -> (Λ, ff)

Per-tooth period and fill factor for a linearly (or quadratically) apodized grating, with
every period individually phase matched (Bragg condition per tooth).
"""
function apodized_teeth(n::Int; λ=1.55, θ=10.0, ff_start=0.9, ff_end=0.6, profile::Symbol=:linear, stack::LayerStack=SOI220())
    ffs = [begin
        u = n == 1 ? 0.0 : (i - 1) / (n - 1)
        profile === :quadratic ? ff_start + (ff_end - ff_start) * u^2 : ff_start + (ff_end - ff_start) * u
    end for i in 1:n]
    Λ = [grating_period(λ, θ, f; stack=stack) for f in ffs]
    Λ, ffs
end

Base.@kwdef struct GratingParams <: PCellParams
    periods::Vector{Float64} = fill(0.63, 25)   # per-tooth period (um)
    fill_factors::Vector{Float64} = fill(0.5, 25)  # unetched fraction of each period
    grating_width::Float64 = 12.0
    wg_width::Float64 = 0.5
    taper_length::Float64 = 20.0
    taper_profile::Symbol = :linear
    start_margin::Float64 = 0.5      # unetched core before the first trench (um)
    end_margin::Float64 = 1.0
    etch_layer::Layer = LAYER_FC
    lambda0::Float64 = 1.55
    fiber_angle::Float64 = 10.0      # degrees from vertical, toward the taper
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
function check(p::GratingParams)
    _req(length(p.periods) == length(p.fill_factors) >= 1, "periods and fill_factors same nonzero length")
    _req(all(0 .< p.fill_factors .< 1), "fill factors in (0,1)")
    _req(all(p.periods .> 0), "periods > 0")
    _req(p.grating_width >= p.wg_width, "grating wider than waveguide")
    p
end

"Uniform grating parameters."
uniform_grating(; period=0.63, ff=0.5, n=25, kw...) = GratingParams(; periods=fill(Float64(period), n), fill_factors=fill(Float64(ff), n), kw...)

"Trench x-intervals (from the grating start) for each tooth: etched part first, then tooth."
function trench_intervals(p::GratingParams)
    x = p.start_margin; out = NTuple{2,Float64}[]
    for (Λ, ff) in zip(p.periods, p.fill_factors)
        e = (1 - ff) * Λ
        push!(out, (x, x + e)); x += Λ
    end
    out, x + p.end_margin
end

"""
1D grating coupler (uniform or apodized) with a taper to the waveguide. Port `o1` is the
waveguide end (west, facing -x); `fiber` (a pseudo-port) sits at the grating centre,
angle 90 (pointing up), width = grating width.
"""
function grating_coupler(p::GratingParams)
    check(p)
    uni = all(==(p.periods[1]), p.periods) && all(==(p.fill_factors[1]), p.fill_factors)
    c = Component(cellname(uni ? "gc_uniform" : "gc_apod", [:P => p.periods[1], :ff => p.fill_factors[1], :n => length(p.periods), :W => p.grating_width, :Lt => p.taper_length]);
        params=[:periods => p.periods, :fill_factors => p.fill_factors, :grating_width => p.grating_width, :lambda0 => p.lambda0, :fiber_angle => p.fiber_angle], xsection=p.xs)
    tp = taper(width1=p.wg_width, width2=p.grating_width, length=p.taper_length, profile=p.taper_profile, xs=p.xs, tol=p.tol)
    place!(c, tp, "taper"; t=Transform(-p.taper_length, 0.0))
    tr, Lg = trench_intervals(p)
    hw = p.grating_width / 2
    for sec in p.xs.sections
        h = (sec.scale * p.grating_width + sec.add) / 2
        add_polygon!(c, sec.layer, Polygon([(0.0, -h), (Lg, -h), (Lg, h), (0.0, h)]))
    end
    for (a, b) in tr
        add_polygon!(c, p.etch_layer, Polygon([(a, -hw), (b, -hw), (b, hw), (a, hw)]))
    end
    expose_port!(c, "taper", "o1", "o1")
    xm = (tr[1][1] + tr[end][2]) / 2
    add_port!(c, Port("fiber", xm, 0.0, 90.0, p.grating_width; layer=p.etch_layer, xs="fiber"))
    c
end
grating_coupler(; kw...) = grating_coupler(GratingParams(; kw...))

Base.@kwdef struct FocusingGratingParams <: PCellParams
    periods::Vector{Float64} = fill(0.63, 25)
    fill_factors::Vector{Float64} = fill(0.5, 25)
    wg_width::Float64 = 0.5
    opening_angle::Float64 = 40.0     # full opening angle of the wedge (deg)
    start_radius::Float64 = 15.0      # radius (along the axis) of the first trench
    end_margin::Float64 = 1.0
    lambda0::Float64 = 1.55
    fiber_angle::Float64 = 10.0
    stack::LayerStack = SOI220()
    etch_layer::Layer = LAYER_FC
    xs::XSection = strip()
    tol::Float64 = 1e-3
end
function check(p::FocusingGratingParams)
    _req(length(p.periods) == length(p.fill_factors) >= 1, "periods/fill_factors")
    _req(0 < p.opening_angle < 120, "opening_angle in (0,120)")
    _req(p.start_radius > p.wg_width / (2tand(p.opening_angle / 2)), "start_radius inside the apex")
    p
end

"""
Focusing grating coupler: confocal elliptical teeth r_k(φ) = q_k / (1 - e cos φ) with
the focus at the wedge apex (the waveguide end), e = n_clad sin θ / n_eff, so every tooth
is phase matched to a point focus (Waldhäusl / Van Laere construction). The axial
positions of the trench edges follow `periods` / `fill_factors` exactly. The wedge
itself is the taper from the waveguide.
"""
function focusing_grating(p::FocusingGratingParams)
    check(p)
    c = Component(cellname("gc_focus", [:P => p.periods[1], :ff => p.fill_factors[1], :n => length(p.periods), :a => p.opening_angle, :r0 => p.start_radius]);
        params=[:periods => p.periods, :fill_factors => p.fill_factors, :opening_angle => p.opening_angle, :lambda0 => p.lambda0, :fiber_angle => p.fiber_angle], xsection=p.xs)
    n = stack_neffs(p.stack, p.lambda0)
    ffm = sum(p.fill_factors) / length(p.fill_factors)
    neff = ffm * n.core + (1 - ffm) * n.shallow
    e = n.clad * sind(p.fiber_angle) / neff
    α = deg2rad(p.opening_angle / 2)
    # axial trench edges
    edges = NTuple{2,Float64}[]; x = p.start_radius
    for (Λ, ff) in zip(p.periods, p.fill_factors)
        push!(edges, (x, x + (1 - ff) * Λ)); x += Λ
    end
    rend = x + p.end_margin
    ell(q) = φ -> (r = q / (1 - e * cos(φ)); (r * cos(φ), r * sin(φ)))
    # core region: waveguide stub + wedge bounded by the outer ellipse
    r_apex = p.wg_width / (2tan(α))
    qend = rend * (1 - e)
    outer = adaptive_sample(ell(qend), -α, α; tol=p.tol)
    # wedge apex is cut where its width equals the waveguide width
    wedge = vcat([(r_apex, -p.wg_width / 2)], outer, [(r_apex, p.wg_width / 2)])
    for sec in p.xs.sections
        add_polygon!(c, sec.layer, Polygon(wedge))
    end
    for (a, b) in edges
        qi, qo = a * (1 - e), b * (1 - e)
        inner = adaptive_sample(ell(qi), -α, α; tol=p.tol)
        outerk = adaptive_sample(ell(qo), -α, α; tol=p.tol)
        add_polygon!(c, p.etch_layer, Polygon(vcat(inner, reverse(outerk))))
    end
    add_port!(c, Port("o1", r_apex, 0.0, 180.0, p.wg_width; layer=p.xs.sections[1].layer, xs=p.xs.name))
    xm = (edges[1][1] + edges[end][2]) / 2
    add_port!(c, Port("fiber", xm, 0.0, 90.0, 2xm * tan(α); layer=p.etch_layer, xs="fiber"))
    c
end
focusing_grating(; kw...) = focusing_grating(FocusingGratingParams(; kw...))
