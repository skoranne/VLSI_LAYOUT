#!/usr/bin/env julia
# Unit tests for the EbeamWriter module (virtual multi-column multibeam mask writer).
#   julia -t 4 --project=. test_ebeamwriter.jl            # tests ./EbeamWriter.jl
#   EBW_SRC=/path/copy/EbeamWriter.jl julia ... test_ebeamwriter.jl   # a mutated copy (mutations.jl)
# Exit status 0 = all pass.  Runtime ~1 min.
using Test, Random, Statistics
const SRC = get(ENV, "EBW_SRC", joinpath(@__DIR__, "EbeamWriter.jl"))
include(SRC)
using .EbeamWriter
const EW = EbeamWriter

@testset "EbeamWriter" begin

@testset "PSF integrates to 1 + eta" begin
    for p in (EW.PSF(2.0, 550.0, 7000.0, 0.10, 0.38), EW.PSF(1.0, 50.0, 1000.0, 1.5, 0.0), EW.PSF(0.2, 600.0, 7400.0, 0.01, 0.44; etafog = 0.03, sfog = 5e5))
        @test isapprox(EW.psf_integral(p; fog = false), 1 + EW.eta(p); rtol = 1e-4)
        @test isapprox(EW.psf_integral(p), 1 + EW.eta(p) + p.etafog; rtol = 1e-4)
    end
    # discrete kernels from a tabulated Gaussian conserve its energy, and a large pad reads 1
    e = vcat(0.0, exp.(range(log(0.05), log(1e5), length = 1500)))
    g(r) = exp(-r^2 / (2 * 40.0^2)) / (2pi * 40.0^2)
    dens = [g(sqrt(e[k] * e[k+1])) for k in 1:length(e)-1]
    K = EW.tabulated_kernel(e, dens, 10.0, 0.0, 200.0)
    tgt = sum(dens[k] * pi * (min(e[k+1], 200.0)^2 - e[k]^2) for k in eachindex(dens) if e[k] < 200)
    @test isapprox(sum(K), tgt; rtol = 1e-9)
    @test isapprox(tgt, 1 - exp(-200^2 / (2 * 40^2)); rtol = 2e-3)
    # wide radial bins (several quadrature strata each) conserve their energy too
    Kw = EW.tabulated_kernel([0.0, 30.0, 120.0, 400.0], [1e-3, 2e-4, 1e-5], 10.0, 0.0, 400.0)
    @test isapprox(sum(Kw), pi * (1e-3 * 30^2 + 2e-4 * (120^2 - 30^2) + 1e-5 * (400^2 - 120^2)); rtol = 1e-9)
    A = ones(64, 64); C = EW.conv2(A, K ./ sum(K))
    @test isapprox(C[32, 32], 1.0; atol = 1e-9)
    @test isapprox(C[1, 32], 0.5 * (1 + EW.erf_(0.5 / (4sqrt(2)))); atol = 0.01)   # half-plane, pixel centre 0.5 px inside
end

@testset "MC physics sanity" begin
    rSi = EW.run_mc(EW.bulk_stack("Si"), 20.0, 3000; seed = 5)
    rAu = EW.run_mc(EW.bulk_stack("Au"), 20.0, 3000; seed = 5)
    @test 0.13 < EW.bse_stats(rSi).eta < 0.23          # experiment ~0.17-0.18 (Joy database)
    @test 0.42 < EW.bse_stats(rAu).eta < 0.62          # ~0.50
    # energy conservation: deposited + backscattered = n E0 (to the cut-off energy)
    b = EW.bse_stats(rSi)
    @test isapprox(rSi.T.eabs + rSi.T.ebse, rSi.n * rSi.E0; rtol = 0.01)
    # a 5 keV electron stops within ~0.5 um: no deposit beyond 1 um in the EUV blank
    r5 = EW.run_mc(EW.euv_stack(resist_nm = 50.0), 5.0, 2000; seed = 2)
    P = EW.radial_psf(r5)
    far = sum(P.tot[k] * P.area[k] for k in eachindex(P.tot) if P.edges[k] >= 1000)
    @test far / sum(P.tot .* P.area) < 1e-3
    # deterministic for a fixed seed whatever the thread count (per-chunk RNG)
    r2 = EW.run_mc(EW.bulk_stack("Si"), 20.0, 3000; seed = 5)
    @test r2.T.nbse == rSi.T.nbse && r2.T.eabs == rSi.T.eabs
end

@testset "Poisson statistics" begin
    rng = Xoshiro(11)
    for lam in (0.7, 3.0, 25.0, 300.0)
        x = [EW.poisson(rng, lam) for _ in 1:200000]
        @test isapprox(mean(x), lam; rtol = 0.01 + 3 / sqrt(200000 * lam))
        @test isapprox(var(x), lam; rtol = 0.03)
    end
    @test EW.electrons_per_pixel(100.0, 10.0) ≈ 1e-16 / EW.QE    # 100 uC/cm2 = 1 C/m2
    # pixel variance of the latent image of a uniform pad: realisations vs the analytic formula
    mc = EW.run_mc(EW.euv_stack(), 50.0, 3000; seed = 3)
    psf, _ = EW.fit_psf(mc)
    m = EW.exposure_model(mc, psf; p = 10.0, kind = :fit, rsplit = 300.0, rlong_max = 400.0)
    Dw = ones(96, 96); N0 = 50.0
    v = EW.latent_variance(m, Dw, N0)[48, 48]
    KF = EW.KFFT(m.Ks, 96, 96)
    s = [EW.stochastic_latent(m, Dw, N0, 2; rng = rng, KF = KF)[1][48, 48] for _ in 1:400]
    @test isapprox(var(s), v; rtol = 0.2)
end

@testset "moving heat source" begin
    s = EW.substrate_ltem(); v = 3.5e-3; P = 1e-3
    for (x, y) in ((-50e-6, 0.0), (30e-6, 10e-6), (-200e-6, 40e-6))
        @test isapprox(EW.moving_transient(P, s, v, x + v * 20, y, 20.0), EW.rosenthal(P, s, v, x, y, 0.0); rtol = 1e-3)
    end
    # v -> 0: stationary point source on an adiabatic half-space, P / (2 pi k R)
    @test isapprox(EW.rosenthal(P, s, 1e-12, 40e-6, 0.0, 0.0), P / (2pi * s.k * 40e-6); rtol = 1e-6)
    # buried source at depth 0 equals the surface source
    @test isapprox(EW.moving_point(P, s, v, -30e-6, 5e-6, 0.0, 0.0), EW.rosenthal(P, s, v, -30e-6, 5e-6, 0.0); rtol = 1e-9)
    # ahead of the source it is colder than behind at the same distance
    @test EW.rosenthal(P, s, v, 100e-6, 0.0, 0.0) < EW.rosenthal(P, s, v, -100e-6, 0.0, 0.0)
    # a field-distributed source approaches the point source far away
    ft = EW.field_temperature(P, s, v, 2e-6; nsrc = 4, ngrid = 12)
    i = argmin(abs.(ft.xs .+ 6e-6)); j = argmin(abs.(ft.ys))
    @test isapprox(ft.T[i, j], EW.rosenthal(P, s, v, ft.xs[i], ft.ys[j], 0.0); rtol = 0.02)
    # thermoelastic surface displacement: u* = (1 + nu) alpha P / (2 pi k)
    fd = EW.field_displacement(P, s, 80e-6; nsrc = 8, ngrid = 9)
    @test fd.ustar ≈ (1 + s.nu) * s.cte * P / (2pi * s.k)
    @test fd.range_x < 2fd.ustar
    # plate transient conserves energy (input = radiated + stored)
    pl = EW.Plate()
    r = EW.plate_transient(s, pl, 1, (c, t) -> (76.0, 76.0, true), (x, y) -> 0.05; dx_mm = 4.0, t_end = 600.0, sample_dt = 100.0)
    @test isapprox(r.Ein, r.Elost + r.Estored; rtol = 0.02)
    @test isapprox(EW.diffusion_length(s, 1.0), sqrt(4 * s.k / (s.rho * s.cp)); rtol = 1e-12)
end

@testset "hex columns and frames" begin
    qa = (10.2, 24.2, 132.0, 104.0)
    for ncol in (1, 7, 16, 37)
        g = EW.hex_columns(qa, ncol)
        @test length(g.ij) <= ncol
        nfx, nfy, own = EW.assign_frames(g, qa, 0.5)
        @test all(>(0), own)                                  # every frame has exactly one column
        @test all(c -> 1 <= c <= length(g.ij), own)
        @test sum(count(==(c), own) for c in 1:length(g.ij)) == nfx * nfy   # partition (no double count)
    end
    # frames that overhang the QA (132 mm / 81.92 um is not integral) still get a column
    g16 = EW.hex_columns(qa, 16)
    nfx, nfy, own = EW.assign_frames(g16, qa, 0.08192)
    @test nfx * 0.08192 > qa[3] && all(>(0), own)
    # brick cells tile the plane exactly once: every point lies in exactly one cell
    rng = Xoshiro(4); P = 3.7; x0, y0 = 1.3, -0.4; h = EW.row_pitch(P)
    for _ in 1:20000
        x = 40rand(rng) - 20; y = 40rand(rng) - 20
        i, j = EW.brick_of(x, y, P, x0, y0)
        hits = 0
        for dj in -2:2, di in -2:2
            cx, cy = EW.brick_center(i + di, j + dj, P, x0, y0)
            (cx - P / 2 <= x < cx + P / 2 && cy - h / 2 <= y < cy + h / 2) && (hits += 1)
        end
        @test hits == 1
        cx, cy = EW.brick_center(i, j, P, x0, y0)
        @test abs(x - cx) <= P / 2 + 1e-12 && abs(y - cy) <= h / 2 + 1e-12
    end
end

@testset "data-rate and write-time arithmetic" begin
    m = EW.preset_mbmw()
    @test m.beams == 262144 && EW.col_current_uA(m) ≈ 1.0
    sp = EW.stage_speed(m)
    W = 81.92e-6
    @test sp.vI ≈ m.passes * 1e-6 / (W * 1.6 * 1.0) * 1e3            # 100 uC/cm2 = 1 C/m2
    @test sp.vD ≈ 120e9 * 1e-16 / (W * 4) * 1e3
    @test sp.v == 3.5 && sp.limit === :stage
    dr = EW.data_rate_used(m, sp.v)
    @test dr.pixel_rate ≈ W * 3.5e-3 / 1e-16
    @test dr.Gbps ≈ dr.pixel_rate * 4 / 1e9
    fd = EW.frame_data(m, sp.v)
    @test fd.pixels == 8192^2 && fd.bits == 8192^2 * 4 * 2
    @test fd.t_s ≈ 2 * 0.08192 / 3.5
    @test EW.column_time_s(m, [10, 0, 5], 3.5) ≈ 2 * ((11 * 0.08192) / 3.5 + 0.5) + 2 * ((6 * 0.08192) / 3.5 + 0.5)
    mp = EW.preset_mapper()
    @test EW.col_current_uA(mp) ≈ 13260 * 40 * 0.28e-3
    spm = EW.stage_speed(mp)
    @test spm.limit === :current && spm.v ≈ EW.col_current_uA(mp) * 1e-6 / (13260 * 2e-6 * 1.6 * 0.3) * 1e3
    @test EW.vsb_time_s(1e9) ≈ 1e9 * (50e-9 + 100e-6 / 800)
end

@testset "PEC on a step edge -> 50 % edge dose" begin
    mc = EW.run_mc(EW.euv_stack(), 50.0, 3000; seed = 3)
    psf, _ = EW.fit_psf(mc)
    m = EW.exposure_model(mc, psf; p = 10.0, kind = :fit, rsplit = 200.0, rlong_max = 500.0)   # kernel radius 520 nm
    n = 256
    # long strip [1,128] x [53,204]: around line 128 the edge is straight for > kernel radius (52 px)
    # in every direction and no pattern lies within 52 px of the window border near it
    T = zeros(n, n); T[1:n÷2, 53:204] .= 1
    # uncorrected: by symmetry the edge receives half the large-pad exposure
    E, L = EW.expose(m, T)
    @test isapprox(E[n÷4, n÷2], 1.0; atol = 2e-3)            # deep inside: the pad value (coarse-grid interpolation)
    @test isapprox(0.5 * (L[n÷2, n÷2] + L[n÷2+1, n÷2]), 0.5; atol = 1e-3)
    S = filter(s -> s.dir == 1 && 105 <= s.line <= 152, EW.edge_samples(T; guard = 8))
    @test length(S) == 48
    e = EW.epe(L, S, 0.5, m.p)
    @test maximum(abs, e) < 0.1                                # prints at the drawn edge
    # iterative PEC to a different threshold moves the edge dose until L(edge) = th
    m4 = EW.ExposureModel(m.p, m.fc, m.Ks, m.Kl, m.Ktot, m.sigma_res_px, m.margin_c, 0.4, m.kind)
    r = EW.pec_iterative(m4, T; tol = 1e-3)
    _, L4 = EW.expose(m4, r.D .* T)
    e4 = EW.epe(L4, S, 0.4, m.p)
    @test maximum(abs, e4) < 0.2
    @test r.hist[end] < r.hist[1]
    @test isapprox(r.D[n÷2, n÷2], 0.8; atol = 0.03)            # 0.4 / 0.5 of the nominal at the edge
    # rule engine on the same half plane
    rt = EW.calibrate_rules(m4; calib_shapes = false)
    rr = EW.pec_rules(m4, rt, T)
    _, Lr = EW.expose(m4, rr.D .* T)
    er = EW.epe(Lr, S, 0.4, m.p)
    @test maximum(abs, er) < 1.0
    # rule engine with backscatter inside the short kernel (r < 1.5 um): the density terms matter
    mL = EW.exposure_model(mc, psf; p = 10.0, kind = :fit, rsplit = 1500.0, rlong_max = 1600.0)
    nL = 1024
    TL = zeros(nL, nL); TL[1:512, 200:824] .= 1
    rtL = EW.calibrate_rules(mL; calib_shapes = false)
    rL = EW.pec_rules(mL, rtL, TL)
    _, LL = EW.expose(mL, rL.D .* TL)
    SL = filter(s -> s.dir == 1 && 400 <= s.line <= 624, EW.edge_samples(TL; guard = 8))
    @test maximum(abs, EW.epe(LL, SL, mL.th, mL.p)) < 0.5
end

@testset "layout: coverage and union" begin
    # one rectangle [0,25) x [0,10) dbu (1 nm wafer = 4 nm mask) -> [0,100) x [0,40) mask nm
    R = EW.make_rects(Int32[0], Int32[0], Int32[25], Int32[10], (0, 0, 40, 40), 0.001; bucket_um = 0.01)
    A = EW.coverage(R, -5.0, -5.0, 16, 16, 10.0)          # window shifted by half a pixel
    @test sum(A) ≈ 100 * 40 / 100
    @test A[1, 1] ≈ 0.25 && A[2, 2] ≈ 1.0 && A[11, 2] ≈ 0.5 && A[2, 5] ≈ 0.5 && A[12, 2] == 0
    rng = Xoshiro(9)
    X0 = Int32[]; Y0 = Int32[]; X1 = Int32[]; Y1 = Int32[]
    for _ in 1:300
        x = rand(rng, 0:180); y = rand(rng, 0:180)
        push!(X0, x); push!(Y0, y); push!(X1, x + rand(rng, 1:20)); push!(Y1, y + rand(rng, 1:20))
    end
    u = EW.union_rects(X0, Y0, X1, Y1, (0, 0, 200, 200); strip = 37)
    B = falses(200, 200); C = zeros(Int, 200, 200)
    for k in eachindex(X0); B[X0[k]+1:X1[k], Y0[k]+1:Y1[k]] .= true; end
    for k in eachindex(u[1]); C[u[1][k]+1:u[3][k], u[2][k]+1:u[4][k]] .+= 1; end
    @test all(C .<= 1)                         # disjoint
    @test (C .== 1) == B                       # exact union
    # gluing across strip cuts: a single long rectangle stays one slab
    v = EW.union_rects(Int32[3], Int32[0], Int32[190], Int32[7], (0, 0, 200, 200); strip = 20)
    @test length(v[1]) == 1 && v[1][1] == 3 && v[3][1] == 190
end

@testset "throttle schedule and placement residual" begin
    dT = [2.0 4.0 1.0; 1.0 1.0 8.0]
    ts = EW.throttle_schedule(dT, 2.0)
    @test ts.factor ≈ [1.0 0.5 1.0; 1.0 1.0 0.25]
    @test ts.shared ≈ [1.0, 0.5, 0.25]
    @test ts.extra_shared ≈ (1 + 2 + 4) / 3 - 1
    @test ts.extra_revisit ≈ 4 / 3
    @test ts.disabled == 2
    # a pure similarity (translation + rotation + magnification) field is removed exactly
    rng = Xoshiro(3)
    smp = [(x = 150rand(rng), y = 150rand(rng)) for _ in 1:200]
    s2 = [(x = s.x, y = s.y, ux = 1.0 + 0.002 * (s.x - 75) - 0.001 * (s.y - 75), uy = -0.5 + 0.002 * (s.y - 75) + 0.001 * (s.x - 75)) for s in smp]
    pr = EW.placement_residual(s2)
    @test pr.res3s < 1e-9 && pr.raw3s > 0.1
end

@testset "sensor limit" begin
    s = EW.Sensor(name = "t", kind = :se1, collection = 1.0, yield = 1.0, footprint_nm = 0.0, bandwidth_Hz = 1.0, latency_s = 0.0)
    @test EW.correctable_fraction(s, 100.0) ≈ 0.5
    s3 = EW.Sensor(name = "t", kind = :se1, collection = 0.5, yield = 0.2, excess = 2.0, footprint_nm = 0.0, bandwidth_Hz = 1.0, latency_s = 0.0)
    @test EW.g_eff(s3, 1e9) ≈ 0.1 / 2.0
    # feed-forward on a uniform pad: residual dose variance -> trim + (1 - trim)/(1 + g)
    rng = Xoshiro(5); N0 = 400.0; trim = 0.25
    Dw = ones(64, 64)
    for g in (0.0, 1.0, 4.0)
        sen = g == 0 ? nothing : EW.Sensor(name = "g", kind = :se1, collection = 1.0, yield = g, footprint_nm = 0.0, bandwidth_Hz = 1.0, latency_s = 0.0)
        vv = Float64[]
        for _ in 1:6
            real, _ = EW.feed_forward(rng, Dw, N0, 2, sen; trim = trim)
            push!(vv, var(sum(real)) * N0)
        end
        th = g == 0 ? 1.0 : trim + (1 - trim) / (1 + g)
        @test isapprox(mean(vv), th; rtol = 0.08)
    end
    # a wide footprint does not bias the dose: next to unwritten area the signal is low because the
    # footprint reaches out of the pattern, not because electrons are missing
    pad = zeros(96, 96); pad[33:64, 33:64] .= 1.0
    wide = EW.Sensor(name = "w", kind = :bse, collection = 1.0, yield = 1.0, footprint_nm = 80.0, bandwidth_Hz = 1.0, latency_s = 0.0)
    tot = zeros(96, 96)
    for _ in 1:20; tot .+= sum(EW.feed_forward(rng, pad, N0, 2, wide; trim = trim)[1]) ./ 20; end
    @test isapprox(mean(tot[33:64, 33:64]), 1.0; atol = 0.01)
    @test isapprox(mean(tot[33:34, 33:34]), 1.0; atol = 0.03)
    # Lin-Joy SE1 yield falls with energy and peaks near E_m
    @test EW.se_yield(50.0).se1 < EW.se_yield(5.0).se1 < EW.se_yield(0.5).se1
end

@testset "edge metrics" begin
    # analytic erf edge: printed position at the threshold crossing
    n = 64; L = zeros(n, n); x0 = 30.3
    for j in 1:n, i in 1:n; L[i, j] = 0.5 * (1 + EW.erf_((x0 - (i - 0.5)) / 3.0)); end
    T = zeros(n, n); T[1:30, :] .= 1; T[31, :] .= 0.3
    S = EW.edge_samples(T; guard = 8)
    e = EW.epe(L, S, 0.5, 10.0)
    @test all(isapprox.(filter(!isnan, e), 0.0; atol = 0.05))
end

end
