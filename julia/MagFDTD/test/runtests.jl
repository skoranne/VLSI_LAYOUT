using Test
using MagFDTD, MagPhotonics, KernelAbstractions
const MF = MagFDTD

const HAVE_CUDA = try
    @eval using CUDA
    CUDA.functional()
catch
    false
end

straight_planar(; L=20.0, w=0.5) = begin
    c = Component("wg"); place!(c, straight(length=L, width=w), "w"; t=Transform(-L / 2, 0.0))
    planar_eim(c)
end

small_spec(pl; res=20, until=120.0, pol=:TE, nfreq=5) = SimSpec(structure=pl, xr=(-4.0, 4.0), yr=(-2.5, 2.5),
    resolution=res, dpml=1.0, fcen=1 / 1.55, df=0.1, nfreq=nfreq, pol=pol, source_x=-2.5, mode_x=[-2.0, 2.5], until=until)

@testset "MagFDTD" begin
    @testset "rasterisation + subpixel smoothing" begin
        g = MF.Grid((-2.0, 2.0), (-2.0, 2.0), 0.05)
        pl = Planar(1.0)
        R = 1.0
        circ = MagPhotonics.Polygon([(R * cos(t), R * sin(t)) for t in range(0, 2pi; length=2001)[1:end-1]])
        paint_layer!(pl, [circ], 4.0)
        ix, iy, iz = inv_eps_2d(pl, g; s=8)
        # Ez sees the arithmetic average: ∫(ε-1) dA = 3 π R² (to the supersampling error)
        A = sum(1 ./ iz .- 1) * g.dx^2 / 3
        @test isapprox(A, pi * R^2; rtol=2e-3)
        # in-plane components are harmonic-weighted at interfaces: between harmonic and arithmetic means
        @test all(1 / 4 - 1e-9 .<= ix .<= 1 + 1e-9)
        # holes are respected (annulus)
        pl2 = Planar(1.0); paint_layer!(pl2, MagPhotonics.flat_polygons(ring(radius=1.0, width=0.4, gap=0.3)) .|> last, 4.0)
        ix2, iy2, iz2 = inv_eps_2d(pl2, g; s=8)
        @test 1 / iz2[MF.xindex(g, 0.0), MF.yindex(g, 0.0), 1] ≈ 1.0      # centre of the ring is empty
        @test 1 / iz2[MF.xindex(g, 1.0), MF.yindex(g, 0.0), 1] ≈ 4.0      # on the ring
    end

    @testset "mode solvers vs analytic slab" begin
        ncore, nclad, t = 2.85, 1.444, 0.5
        for (pol, slabpol) in ((:TM, :TE), (:TE, :TM))   # 2D TM (Ez) = slab TE; 2D TE (Hz) = slab TM
            g = MF.Grid((-0.5, 0.5), (-3.0, 3.0), 0.01)
            pl = Planar(nclad^2); paint_layer!(pl, [MagPhotonics.Polygon([(-5.0, -t / 2), (5.0, -t / 2), (5.0, t / 2), (-5.0, t / 2)])], ncore^2)
            ix, iy, iz = inv_eps_2d(pl, g)
            m = mode_1d(1 ./ ix[50, :, 1], 1 ./ iy[50, :, 1], 1 ./ iz[50, :, 1], g.dx, 1 / 1.55; pol=pol)
            @test isapprox(m.neff, slab_neff(ncore, nclad, nclad, t, 1.55; pol=slabpol); rtol=1e-3)
        end
        # 2D semi-vectorial quasi-TE of a 500x220 SOI strip: n_eff ≈ 2.4 - 2.5
        g = MF.Grid((-0.5, 0.5), (-1.5, 1.5), 0.02; zr=(-1.0, 1.22))
        c = Component("w"); place!(c, straight(length=4.0), "s"; t=Transform(-2.0, 0.0))
        ix, iy, iz = inv_eps_3d(stacked_3d(c, SOI220(); zr=(-1.0, 1.22)), g)
        m = mode_2d(1 ./ iy[25, :, :], g.dx, 1 / 1.55)
        @test 2.35 < m.neff < 2.55
    end

    @testset "2D straight waveguide (CPU): transmission, PML, power normalisation" begin
        pl, _ = straight_planar()
        r = run_fdtd(small_spec(pl); backend=CPU())
        T = transmission(r)
        @test all(abs.(T .- 1) .< 2e-3)
        @test all(abs2.(r.a_minus[1] ./ r.a_plus[1]) .< 1e-3)     # PML + source back-leak
        @test all(abs.(r.flux[2] ./ r.mode_power[1] .- 1) .< 5e-3)
        @test isapprox(r.neff, slab_neff(planar_eim(Component("x"))[2].core, 1.444, 1.444, 0.5, 1.55; pol=:TM); rtol=3e-3)
        # TM polarisation (Ez) as well
        rt = run_fdtd(small_spec(pl; pol=:TM); backend=CPU())
        @test all(abs.(transmission(rt) .- 1) .< 2e-3)
    end

    @testset "spectral analysis helpers" begin
        f = collect(range(0.6, 0.7; length=2001))
        T = [1 - 0.9 / (1 + ((x - 0.62) / 1e-4)^2) - 0.9 / (1 + ((x - 0.63) / 1e-4)^2) - 0.9 / (1 + ((x - 0.64) / 1e-4)^2) for x in f]
        d = find_dips(f, T)
        @test length(d) == 3
        @test isapprox(fsr(d), 0.01; rtol=1e-3)
    end

    if HAVE_CUDA
        @testset "CUDA backend matches CPU" begin
            pl, _ = straight_planar()
            s = small_spec(pl; until=80.0)
            rc = run_fdtd(s; backend=CPU()); rg = run_fdtd(s; backend=CUDABackend())
            @test maximum(abs.(transmission(rc) .- transmission(rg))) < 1e-4
            @test maximum(abs.(rc.a_plus[2] .- rg.a_plus[2])) / maximum(abs.(rc.a_plus[2])) < 1e-3
        end
    else
        @info "CUDA not functional: skipping GPU tests"
    end

    @testset "MEEP connector" begin
        pl, _ = straight_planar()
        s = small_spec(pl)
        py = meep_script(s; outfile="/tmp/x.txt")
        @test occursin("EigenModeSource", py) && occursin("add_mode_monitor", py) && occursin("mp.EVEN_Z", py)
        @test count("P([", py) == 1
        if has_meep()
            rm_ = run_meep(s; threads=4)
            @test all(abs.(transmission(rm_) .- 1) .< 2e-3)
            rf = run_fdtd(s; backend=CPU())
            # like-for-like: the index each FDTD propagates (phase advance between monitors);
            # MPB's own n_eff is biased at this resolution (see bench/RESULTS.md)
            Δx = s.mode_x[2] - s.mode_x[1]
            @test isapprox(neff_propagation(rm_, Δx; guess=2.5)[3], neff_propagation(rf, Δx; guess=2.5)[3]; rtol=3e-3)
            @test isapprox(rf.neff, slab_neff(planar_eim(Component("x"))[2].core, 1.444, 1.444, 0.5, 1.55; pol=:TM); rtol=3e-3)
        else
            @info "MEEP not available: skipping MEEP run"
        end
    end
end
