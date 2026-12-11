using Test
using MagPhotonics
const MP = MagPhotonics

const OUT = mktempdir()
const HAVE_KL = MP.klayout_bin() !== nothing

all_cells() = [
    "straight" => straight(length=12.5),
    "bend_circ" => bend(radius=5, angle=90),
    "bend_circ_m135" => bend(radius=7, angle=-135),
    "bend_euler" => euler_bend(radius=10, angle=90, pfrac=0.5),
    "bend_euler_full" => euler_bend(radius=10, angle=180, pfrac=1.0),
    "sbend_circ" => sbend(length=20, offset=5, kind=:circular),
    "sbend_cos" => sbend(length=20, offset=-4, kind=:cosine),
    "sbend_euler" => sbend(length=20, offset=5, kind=:euler),
    "taper_lin" => taper(width1=0.5, width2=3, length=15),
    "taper_par" => taper(width1=0.5, width2=3, angle=5, profile=:parabolic),
    "taper_exp" => taper(width1=0.5, width2=3, angle=5, profile=:exponential),
    "rib_bend" => bend(radius=25, angle=90, xs=rib()),
    "ring_ap" => ring(radius=10, gap=0.2),
    "ring_ad_pulley" => ring(radius=10, gap=0.25, coupler=:pulley, pulley_angle=40, add_drop=true),
    "racetrack_ad" => ring(radius=8, coupling_length=6, add_drop=true, gap_drop=0.3),
    "crow3" => coupled_rings(n=3),
    "dc" => directional_coupler(gap=0.2, length=8),
    "mmi1x2" => mmi(),
    "mmi2x2" => mmi(n_in=2, n_out=2, body_width=3.0, body_length=12.0, port_spacing=1.6),
    "ybranch" => ybranch(),
    "mzi_mmi" => mzi(delta_length=30),
    "mzi_y_euler" => mzi(splitter=:ybranch, bend_kind=:euler, delta_length=10),
    "gc_uniform" => grating_coupler(uniform_grating(period=0.63, ff=0.5, n=20)),
    "gc_apod" => let (Λ, ff) = apodized_teeth(20; ff_start=0.9, ff_end=0.6)
        grating_coupler(GratingParams(periods=Λ, fill_factors=ff))
    end,
    "gc_focus" => focusing_grating(),
]

@testset "MagPhotonics" begin
    @testset "geometry primitives" begin
        sq = IPolygon([(0, 0), (10, 0), (10, 10), (0, 10)], [[(2, 2), (2, 4), (4, 4), (4, 2)]])
        @test area(sq) == 96
        @test is_simple(sq)
        bow = IPolygon([(0, 0), (10, 10), (10, 0), (0, 10)])
        @test !is_simple(bow)
        k = keyhole(sq)
        @test abs(area2(k)) == 2 * 96          # keyhole preserves area exactly
        # clean_ring removes collinear points and zero-width spikes
        @test MP.clean_ring([(0, 0), (5, 0), (10, 0), (10, 10), (10, 20), (10, 10), (0, 10)]) |> length == 4
        # transforms compose
        t1 = Transform(1.0, 2.0; rot=30.0); t2 = Transform(-3.0, 0.5; rot=45.0, mirror=true)
        p = (0.7, -1.3)
        @test all(isapprox.((t1 ∘ t2)(p), t1(t2(p)); atol=1e-12))
    end

    @testset "paths and discretisation" begin
        # circular arc end point and sagitta tolerance
        p = arc!(Path(), 10.0, 90.0); e = endpose(p)
        @test e[1] ≈ 10 atol = 1e-12
        @test e[2] ≈ 10 atol = 1e-12
        @test e[3] ≈ 90
        for tol in (1e-3, 1e-2)
            S, X, Y, T = sample_path(p, [s -> 0.25, s -> -0.25]; tol=tol)
            # outer edge radius 10.25: max chord sagitta between samples must be <= tol
            θ = T
            sag = maximum(10.25 * (1 - cos((θ[i+1] - θ[i]) / 2)) for i in 1:length(θ)-1)
            @test sag <= tol * (1 + 1e-9)
            @test sag > tol / 8              # not grossly oversampled
        end
        # Euler bend: effective radius reproduces circular end point; curvature continuous at 0
        pe = euler!(Path(), 10.0, 90.0; pfrac=0.5); ee = endpose(pe)
        @test ee[1] ≈ 10 atol = 1e-6
        @test ee[2] ≈ 10 atol = 1e-6
        @test pe.segs[1].κ0 == 0 && pe.segs[end].κ1 == 0
        @test pe.segs[1].κ1 == pe.segs[2].κ0      # continuous curvature
        # S-bends reach the requested offset
        for k in (:circular, :cosine, :euler)
            q = sbend!(Path(), 20.0, 5.0; kind=k); eq = endpose(q)
            @test eq[1] ≈ 20 atol = 1e-6
            @test eq[2] ≈ 5 atol = 1e-6
            @test abs(rem(eq[3], 360, RoundNearest)) < 1e-6
        end
        # waypoint path through a Manhattan L with fillets
        wp = waypoint_path([(0.0, 0.0), (30.0, 0.0), (30.0, 20.0), (60.0, 20.0)]; R=5.0)
        ew = endpose(wp)
        @test ew[1] ≈ 60 atol = 1e-9
        @test ew[2] ≈ 20 atol = 1e-9
        @test length(wp) ≈ 30 + 20 + 30 - 4 * 5 + 2 * (pi * 5 / 2) atol = 1e-9
        # bend tighter than half the width is rejected
        @test_throws ArgumentError bend(radius=0.2, width=0.5)
        @test_throws ArgumentError path_polygon(arc!(Path(), 1.0, 90), s -> -1.2, s -> 1.2)
    end

    @testset "taper profiles" begin
        for kind in (:linear, :parabolic, :exponential)
            L = taper_length_for_angle(kind, 0.5, 3.0, 5.0)
            f = taper_profile(kind, 0.5, 3.0)
            maxslope = maximum(abs(f(u + 1e-5) - f(u)) / 1e-5 / L / 2 for u in 0:0.001:1-1e-5)
            @test maxslope <= tand(5.0) * 1.001
            @test f(0.0) ≈ 0.5 && f(1.0) ≈ 3.0
        end
        @test taper_length_for_angle(:linear, 0.5, 3.0, 5.0) ≈ 2.5 / (2tand(5))
    end

    @testset "parameter validation" begin
        @test_throws ArgumentError ring(radius=10, gap=-0.1)
        @test_throws ArgumentError ring(coupler=:pulley, coupling_length=5)
        @test_throws ArgumentError mmi(n_in=3)
        @test_throws ArgumentError grating_coupler(GratingParams(periods=[0.6], fill_factors=[1.2]))
        @test_throws ArgumentError taper(width1=0.5, width2=2.0)            # neither length nor angle
    end

    @testset "PCells: simple rings, ports, netlists, determinism" begin
        for (nm, c) in all_cells()
            v = validate(c)
            @test v.nonsimple == 0
            @test v.min_edge_dbu >= 1
            @test isempty(check_netlist(c))
            @test length(unique(p.name for p in c.ports)) == length(c.ports)
        end
        # deterministic: identical bytes for repeated generation
        a = write_gds(joinpath(OUT, "d1.gds"), ring(coupler=:pulley, add_drop=true))
        b = write_gds(joinpath(OUT, "d2.gds"), ring(coupler=:pulley, add_drop=true))
        @test read(a) == read(b)
    end

    @testset "analytic geometry" begin
        R, w = 10.0, 0.5
        c = ring(radius=R, width=w)
        fl = flatten(c)
        ringpoly = only(filter(p -> !isempty(p.holes), fl[LAYER_WG]))
        Aex = pi * ((R + w / 2)^2 - (R - w / 2)^2)
        A = Float64(area(ringpoly)) * 1e-6
        # chords cut the outer circle (inside) and the inner circle (inside): |dA| <= tol * perimeter
        @test abs(A - Aex) <= 1e-3 * 2pi * (2R)
        @test ring_length(RingParams(radius=R, coupling_length=5)) ≈ 2pi * R + 10
        # ports of the ring/bus
        p1 = port(c, "o1"); p2 = port(c, "o2")
        @test p1.angle == 180 && p2.angle == 0
        @test p1.y ≈ -(R + w / 2 + 0.2 + 0.25)
        # MZI: exact arm length difference through the composed instances
        m = mzi(delta_length=30.0)
        len(i) = Dict(instance(m, i).comp.params)[:path_length]
        @test len("bot") - len("top") ≈ 30.0 atol = 1e-9
        # grating: trench positions follow the periods exactly
        gp = uniform_grating(period=0.63, ff=0.5, n=10)
        tr, Lg = trench_intervals(gp)
        @test all(tr[k+1][1] - tr[k][1] ≈ 0.63 for k in 1:9)
        @test all(tr[k][2] - tr[k][1] ≈ 0.315 for k in 1:10)
        # Bragg period is in the expected range for SOI 220 / 10 deg
        Λ = grating_period(1.55, 10.0, 0.5)
        @test 0.55 < Λ < 0.75
        n = stack_neffs(SOI220())
        @test 2.7 < n.core < 2.9           # TE0 slab neff of 220 nm Si at 1550 nm (~2.85)
        @test n.shallow < n.core
    end

    @testset "GDS write / read-back" begin
        for (nm, c) in all_cells()
            f = write_gds(joinpath(OUT, "$nm.gds"), c)
            dbu, rd, texts = read_gds(f)
            @test dbu ≈ 0.001
            fl = flatten(c)
            for (l, ps) in fl
                @test sum(abs(area2(r)) for r in rd[l]) == sum(2 * area(p) for p in ps)
            end
            @test sort(first.(texts)) == sort([p.name for p in c.ports])
        end
    end

    if HAVE_KL
        @testset "KLayout ground truth" begin
            for (nm, c) in all_cells()
                f = joinpath(OUT, "$nm.gds")
                isfile(f) || write_gds(f, c)
                kl = klayout_check(f)
                fl = flatten(c)
                for (l, ps) in fl
                    r = kl[l]
                    @test r.raw2 == sum(2 * area(p) for p in ps)     # exact, 2*area in dbu^2
                    @test r.strange == 0
                    @test r.sliver == 0
                end
            end
        end
    else
        @info "klayout not found: skipping KLayout checks"
    end

    if has_capi(:ldb_ow_open)
        @testset "OASIS via C API (ldb_ow_*)" begin
            for nm in ("ring_ad_pulley", "gc_focus", "mzi_mmi")
                c = Dict(all_cells())[nm]
                o = write_oasis(joinpath(OUT, "$nm.oas"), c)
                @test filesize(o) > 0
                if HAVE_KL
                    kl = klayout_check(o; other=joinpath(OUT, "$nm.gds"))
                    for (k, v) in kl
                        k isa Tuple && k[1] === :xor && (@test v == 0)
                    end
                end
            end
        end
    end

    if has_capi(:mpr_from_rings)
        @testset "C API region ops (mpr_*)" begin
            fl = flatten(mzi())
            r = Region(fl[LAYER_WG])
            @test region_area(r) > 0
            g = region_size(r, 100)
            @test region_area(g) > region_area(r)
            # snap rounding of all-angle edges: identity holds to a few dbu^2 per edge
            @test abs(region_area(g - r) - (region_area(g) - region_area(r))) <= 1e-5 * region_area(g)
            # round trip through mpr_get preserves the exact area
            @test sum(area, region_polygons(r)) == region_area(r)
            # area of the merged MZI equals the (non-overlapping) polygon sum to snap precision
            @test abs(region_area(r) - sum(area, fl[LAYER_WG])) <= 1e-6 * region_area(r)
            # ring with hole survives as one polygon with one hole
            rr = region_polygons(Region(flatten(ring())[LAYER_WG]))
            @test count(p -> length(p.holes) == 1, rr) == 1
        end
    end
    if has_capi(:pic_check)
        @testset "C API width/space checks (pic_check)" begin
            fl = flatten(ring(gap=0.2))
            n, dmin = pic_check(1, fl[LAYER_WG], IPolygon[], 250.0)
            @test n > 0 && 199 <= dmin <= 201      # bus-ring gap 200 dbu
            n, dmin = pic_check(0, fl[LAYER_WG], IPolygon[], 400.0)
            @test n == 0                            # 500 dbu wide everywhere
        end
    end
end
