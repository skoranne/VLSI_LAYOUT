#!/usr/bin/env julia
# regress_ebeamwriter.jl - golden regression of the virtual multibeam writer (pinned metrics).
#   julia -t 4 --project=. regress_ebeamwriter.jl [--update-golden] [--golden golden.toml]
# Deterministic pipeline on fixtures/rubik_met1_clip.rects (12 x 12 um of the SKY130 met1 used for
# the plate run): MC (fixed seed, per-chunk RNG), PSF fit, exposure model, PEC (none / rules /
# iterative), machine arithmetic, thermal field model, sensor and throttle numbers.
# Prints PASS/FAIL per metric; exit status = number of failures.
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "EbeamWriter.jl")); using .EbeamWriter
const EW = EbeamWriter

function metrics()
    M = Dict{String,Float64}()
    # layout
    R = EW.read_rects(joinpath(@__DIR__, "fixtures", "rubik_met1_clip.rects"))
    M["layout.n_rects"] = length(R.x0)
    M["layout.area_um2"] = sum(Float64(R.x1[k] - R.x0[k]) * (R.y1[k] - R.y0[k]) for k in eachindex(R.x0)) * R.dbu_um^2
    u = EW.union_rects(R.x0, R.y0, R.x1, R.y1, R.bbox; strip = 1000)
    M["layout.union_area_um2"] = sum(Float64(u[3][k] - u[1][k]) * (u[4][k] - u[2][k]) for k in eachindex(u[1])) * R.dbu_um^2
    # MC + PSF
    mach = EW.preset_mbmw()
    mc = EW.run_mc(EW.euv_stack(), 50.0, 20000; seed = 3)
    bs = EW.bse_stats(mc)
    M["mc.eta"] = bs.eta; M["mc.etaE"] = bs.etaE; M["mc.eres_keV"] = mc.T.eres / mc.n
    psf, _ = EW.fit_psf(mc)
    M["psf.ss_nm"] = psf.ss; M["psf.sl_nm"] = psf.sl; M["psf.etas"] = psf.etas; M["psf.etal"] = psf.etal
    m = EW.exposure_model(mc, psf; p = 10.0, beam_sigma_nm = EW.spot_sigma_nm(mach), acid_sigma_nm = mach.acid_sigma_nm)
    M["model.Ktot"] = m.Ktot
    # PEC on a 512 px window at the clip centre
    n = 512; ox = 24000.0 - n * 10 / 2; oy = 24000.0 - n * 10 / 2
    wc = EW.window_context(R, ox, oy, n, m)
    T = wc.T
    S = EW.edge_samples(T; guard = 96)
    fog = 0.009
    M["pec.density"] = mean(T); M["pec.n_samples"] = length(S)
    rt = EW.calibrate_rules(m)
    M["rules.b_ccv"] = rt.b_ccv; M["rules.b_cvx"] = rt.b_cvx; M["rules.b_le"] = rt.b_le
    rr = EW.pec_rules(m, rt, T; ctx = wc.ctx, fog = fog)
    ri = EW.pec_iterative(m, T; ctx = wc.ctx, fog = fog)
    N0 = EW.electrons_per_pixel(mach.dose_uC_cm2, 10.0)
    for (k, D) in (("none", fill(m.th / (m.th + fog), size(T))), ("rules", rr.D), ("iterative", ri.D))
        _, L = EW.expose(m, D .* T; ctx = wc.ctx, fog = fog)
        wm = EW.window_metrics(L, T, S, m.th, m.p; var = EW.latent_variance(m, D .* T, N0))
        M["pec.$k.epe_rms"] = wm.epe_rms; M["pec.$k.epe_max"] = wm.epe_max; M["pec.$k.pvb"] = wm.pvb_mean; M["pec.$k.ler3s"] = wm.ler3s_mean
    end
    M["pec.iterative.iters"] = length(ri.hist) - 1
    # machine arithmetic
    qa = (10.2, 24.2, 132.0, 104.0)
    g = EW.hex_columns(qa, 16)
    sp = EW.stage_speed(mach)
    nfx, nfy, own = EW.assign_frames(g, qa, mach.field_um * 1e-3)
    tcol = [EW.column_time_s(mach, [count(==(c), view(own, :, fy)) for fy in 1:nfy], sp.v) for c in eachindex(g.ij)]
    M["machine.pitch_mm"] = g.pitch_mm; M["machine.columns"] = length(g.ij); M["machine.frames"] = nfx * nfy
    M["machine.write_h"] = maximum(tcol) / 3600; M["machine.Gbps"] = EW.data_rate_used(mach, sp.v).Gbps
    M["machine.mapper_v"] = EW.stage_speed(EW.preset_mapper()).v
    # thermal
    I = mach.dose_uC_cm2 * 1e-2 / mach.passes * mach.field_um * 1e-6 * sp.v * 1e-3
    P = 50e3 * I * bs.absorbed
    s = EW.substrate_ltem(); W = mach.field_um * 1e-6
    ft = EW.field_temperature(P, s, sp.v * 1e-3, W; layers = EW.depth_layers(mc), nsrc = 12, ngrid = 24)
    M["thermal.P_mW"] = P * 1e3; M["thermal.Tmax_K"] = ft.Tmax; M["thermal.Tfield_K"] = ft.Tfield
    M["thermal.ustar_ltem_nm"] = EW.field_displacement(P, s, W; nsrc = 8, ngrid = 9).ustar * 1e9
    M["thermal.ustar_quartz_nm"] = EW.field_displacement(P, EW.substrate_quartz(), W; nsrc = 8, ngrid = 9).ustar * 1e9
    ts = EW.throttle_schedule([2.0 4.0 1.0 9.0; 1.0 1.0 8.0 3.0], 2.5)
    M["throttle.extra_shared"] = ts.extra_shared; M["throttle.extra_revisit"] = ts.extra_revisit
    # sensor
    sen = EW.Sensor(name = "g1", kind = :se1, collection = 1.0, yield = 1.0, footprint_nm = 0.0, bandwidth_Hz = 1.0, latency_s = 0.0)
    real, _ = EW.feed_forward(Xoshiro(17), ones(64, 64), 400.0, 2, sen; trim = 0.25)
    M["sensor.ff_var_ratio"] = var(sum(real)) * 400.0
    M["sensor.se1_50keV"] = EW.se_yield(50.0).se1
    return M
end

function main(args)
    upd = "--update-golden" in args
    gi = findfirst(==("--golden"), args)
    gpath = gi === nothing ? joinpath(@__DIR__, "golden.toml") : args[gi+1]
    t0 = time()
    M = metrics()
    if upd
        open(gpath, "w") do io
            println(io, "# golden metrics of regress_ebeamwriter.jl (update with --update-golden after a deliberate change)")
            TOML.print(io, Dict("metrics" => M, "rtol" => 1e-6, "atol" => 1e-9); sorted = true)
        end
        println("golden written: $gpath ($(length(M)) metrics)")
        return 0
    end
    G = TOML.parsefile(gpath)
    rtol = G["rtol"]; atol = G["atol"]
    fails = 0
    for k in sort(collect(keys(G["metrics"])))
        g = G["metrics"][k]
        if !haskey(M, k)
            println("FAIL $k missing"); fails += 1; continue
        end
        v = M[k]
        ok = (isnan(g) && isnan(v)) || isapprox(v, g; rtol = rtol, atol = atol)
        println(ok ? "PASS " : "FAIL ", rpad(k, 30), @sprintf(" %.10g", v), ok ? "" : @sprintf("  (golden %.10g)", g))
        ok || (fails += 1)
    end
    for k in keys(M)
        haskey(G["metrics"], k) || (println("FAIL $k not in golden"); fails += 1)
    end
    println(@sprintf("%d/%d checks passed (%.0f s)", length(M) - fails, length(M), time() - t0))
    return fails
end

exit(main(ARGS))
