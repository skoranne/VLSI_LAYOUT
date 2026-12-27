#!/usr/bin/env julia
# run_physics.jl - beam physics of the virtual writer:
#   1. PSF terms (forward, short-range and long-range backscatter, fog) for EUV (TaBN/Ru/MoSi/LTEM)
#      and Cr/quartz blanks at 50 keV and 5 keV, ranges, BSE yields, and the GEANT4 comparison
#      (results/physics/g4/*.tsv from g4/g4_ebeam_psf.cc, when present);
#   2. stochastic exposure: Poisson flux noise per pixel per pass, beamlet current non-uniformity,
#      stage / deflection placement noise -> LER and CD 3 sigma (realisations vs analytic);
#   3. sensors: BSE (column) and SE1 (per beam, hypothetical) signal per pixel, noise, bandwidth,
#      latency, charging; multi-pass feed-forward of the shot noise and its fundamental limit;
#      column current drift feedback; beamlet lock-in calibration time.
#   julia -t 8 --project=. run_physics.jl [--out results/physics] [--quick]
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "EbeamWriter.jl")); using .EbeamWriter
const EW = EbeamWriter

function main(args)
    quick = "--quick" in args
    out = joinpath(@__DIR__, "results", "physics")
    i = findfirst(==("--out"), args); i === nothing || (out = args[i+1])
    mkpath(out)
    lg = IOBuffer(); say(s...) = (println(s...); println(lg, s...))
    t0 = time()
    summary = Dict{String,Any}()
    nmc = quick ? 10000 : 100000
    # ---------------- 1. PSF table ----------------
    say("PSF terms (Joy-Luo single-scattering MC; 3-Gaussian fit f = K[G(sf) + eta_s G(ss) + eta_l G(sl)] on the cumulative resist energy):")
    say(@sprintf("  %-26s %5s %6s %7s %7s %7s %8s %7s %9s %7s %8s %9s %9s", "stack", "keV", "resist", "eta_BSE", "eta_E", "sf_nm", "ss_nm", "eta_s",
                 "sl_nm", "eta_l", "eres_keV", "KO_sub_um", "z90_um"))
    cases = [("euv", 50.0, 100.0), ("euv", 5.0, 50.0), ("cr", 50.0, 100.0), ("cr", 5.0, 50.0)]
    psft = Dict{String,Any}()
    mcs = Dict{String,Any}()
    for (sname, E0, rn) in cases
        st = sname == "euv" ? EW.euv_stack(resist_nm = rn) : EW.cr_stack(resist_nm = rn)
        mc = EW.run_mc(st, E0, E0 > 10 ? nmc : nmc ÷ 2; seed = 21)
        psf, info = EW.fit_psf(mc)
        bs = EW.bse_stats(mc)
        sub = st.layers[end].mat
        ko = EW.kanaya_okayama_nm(sub, E0) / 1000
        ze = EW.zedges(); cz = cumsum(mc.T.depz) ./ sum(mc.T.depz)
        z90 = ze[searchsortedfirst(cz, 0.9)+1] / 1000
        eres = mc.T.eres / mc.n
        key = @sprintf("%s_%gkeV", sname, E0)
        say(@sprintf("  %-26s %5.0f %6.0f %7.3f %7.3f %7.2f %8.1f %7.3f %9.0f %7.3f %8.4f %9.2f %9.3f", st.name, E0, rn, bs.eta, bs.etaE,
                     psf.sf, psf.ss, psf.etas, psf.sl, psf.etal, eres, ko, z90))
        P = EW.radial_psf(mc)
        # cumulative resist energy within r (fraction of the total in the resist)
        e = P.edges; E = P.tot .* P.area
        cum(r) = sum(E[k] for k in eachindex(E) if e[k+1] <= r; init = 0.0) / sum(E)
        rs = [10.0, 30, 100, 300, 1000, 3000, 10000, 30000]
        psft[key] = Dict("stack" => st.name, "E0_keV" => E0, "resist_nm" => rn, "eta_bse" => bs.eta, "etaE" => bs.etaE, "sf" => psf.sf, "ss" => psf.ss,
                         "etas" => psf.etas, "sl" => psf.sl, "etal" => psf.etal, "K" => psf.K, "eres_keV" => eres, "KO_um" => ko, "z90_um" => z90,
                         "cum_r_nm" => rs, "cum" => [cum(r) for r in rs], "runtime_s" => mc.runtime_s)
        mcs[key] = mc
        open(joinpath(out, "psf_$(key).tsv"), "w") do io
            println(io, "# r_lo_nm r_hi_nm fwd bs_s bs_l (keV/nm^2/electron, resist-averaged)")
            for k in eachindex(P.tot)
                @printf(io, "%.5g %.5g %.5g %.5g %.5g\n", e[k], e[k+1], P.fwd[k], P.bs_s[k], P.bs_l[k])
            end
        end
    end
    say("  5 keV: the electrons stop within ~0.5 um (z90), so the long-range (substrate) backscatter term vanishes (eta_l ~ 0);")
    say("  what backscatters comes from the absorber / multilayer within tens of nm, i.e. a strong short-range term instead.")
    summary["psf"] = psft
    # fog: column re-backscatter (assumed), both energies
    say("  column fog (assumed, re-backscatter from the column bottom): 50 keV eta_fog 0.03 sigma 5 mm; 5 keV eta_fog 0.02 sigma 0.5 mm (see run_plate)")
    # GEANT4 comparison
    g4dir = joinpath(out, "g4")
    if isdir(g4dir)
        say("\nGEANT4 11.2.2 comparison (g4/g4_ebeam_psf.cc; same stacks and bins; BSE E > 50 eV):")
        say(@sprintf("  %-28s %7s %7s %7s %7s %8s %8s | cumulative resist energy within r = 10 nm, 100 nm, 1 um, 10 um: G4 / Julia", "case", "eta_G4", "eta_jl",
                     "etaE_G4", "etaE_jl", "eres_G4", "eres_jl"))
        g4 = Dict{String,Any}()
        for f in sort(readdir(g4dir))
            endswith(f, ".tsv") || continue
            hd = Dict{String,String}(); rows = Vector{Float64}[]
            for ln in eachline(joinpath(g4dir, f))
                if startswith(ln, "#")
                    p = split(ln[3:end]); length(p) >= 2 && (hd[p[1]] = p[2])
                else
                    push!(rows, parse.(Float64, split(ln)))
                end
            end
            key = @sprintf("%s_%gkeV", startswith(hd["stack"], "euv") ? "euv" : "cr", parse(Float64, hd["E0_keV"]))
            haskey(psft, key) || continue
            dep = [r[3] for r in rows]; hi = [r[2] for r in rows]
            cumg(r) = sum(dep[k] for k in eachindex(dep) if hi[k] <= r; init = 0.0) / sum(dep)
            j = psft[key]
            rs = j["cum_r_nm"]
            cg = [cumg(r) for r in rs]
            say(@sprintf("  %-28s %7.3f %7.3f %7.3f %7.3f %8.4f %8.4f | %.3f/%.3f  %.3f/%.3f  %.3f/%.3f  %.3f/%.3f", f[1:end-4], parse(Float64, hd["eta"]), j["eta_bse"],
                         parse(Float64, hd["etaE"]), j["etaE"], parse(Float64, hd["eres_keV"]), j["eres_keV"], cg[1], j["cum"][1], cg[3], j["cum"][3],
                         cg[5], j["cum"][5], cg[7], j["cum"][7]))
            # the long-range share: energy beyond 1 um / within 1 um (the PSF eta_l analogue)
            g4[f[1:end-4]] = Dict("eta" => parse(Float64, hd["eta"]), "etaE" => parse(Float64, hd["etaE"]), "eres_keV" => parse(Float64, hd["eres_keV"]),
                                  "cum" => cg, "cum_r_nm" => rs, "beyond1um_over_within" => (1 - cumg(1000.0)) / cumg(1000.0),
                                  "julia_beyond1um_over_within" => (1 - j["cum"][5]) / j["cum"][5])
            say(@sprintf("      energy beyond 1 um / within 1 um: G4 %.3f, Julia %.3f", g4[f[1:end-4]]["beyond1um_over_within"], g4[f[1:end-4]]["julia_beyond1um_over_within"]))
        end
        summary["geant4"] = g4
    else
        say("\nGEANT4 comparison: no results in $g4dir (run g4/run_g4.sh on spark and copy the TSVs)")
    end
    # ---------------- 2. stochastic exposure ----------------
    say("\nstochastic exposure on a PEC-corrected line/space grating (lines 560 nm, spaces 640 nm, 10 nm grid; realisations vs analytic):")
    noise = Dict{String,Any}()
    MB = nothing
    n = quick ? 256 : 512; g = 64
    T = zeros(n, n)
    for x0 in 33:120:n-100
        T[x0:x0+55, :] .= 1           # lines along y (vertical edges at x0, x0+56)
    end
    S = EW.edge_samples(T; guard = g)
    nr = quick ? 6 : 24
    for (label, key, mname, E0, rn, beam_s, acid, dose, passes, place, nonu) in (
            ("MBMW 50 keV, 100 uC/cm2, 2 passes", "euv_50keV", "mbmw", 50.0, 100.0, 20.0 / 2.3548, 15.0, 100.0, 2, sqrt(0.3^2 + 0.2^2), 0.02),
            ("MAPPER 5 keV, 30 uC/cm2, 1 pass", "euv_5keV", "mapper", 5.0, 50.0, 25.0 / 2.3548, 10.0, 30.0, 1, sqrt(0.5^2 + 0.5^2), 0.02))
        mc = mcs[key]
        psf, _ = EW.fit_psf(mc)
        m = EW.exposure_model(mc, psf; p = 10.0, beam_sigma_nm = beam_s, acid_sigma_nm = acid, kind = :tab)
        D = EW.pec_iterative(m, T).D
        Dw = D .* T
        N0 = EW.electrons_per_pixel(dose, 10.0)
        KF = EW.KFFT(m.Ks, n, n)
        var = EW.latent_variance(m, Dw, N0)
        _, L = EW.expose(m, Dw)
        wm = EW.window_metrics(L, T, S, m.th, m.p; var = var)
        rng = Xoshiro(7)
        q = mname == "mbmw" ? 16 : 200
        res = Dict{String,Any}("analytic_ler3s" => wm.ler3s_mean, "N0" => N0, "slope" => wm.slope_mean)
        say(@sprintf("  %s: %.0f electrons per 10 nm pixel; analytic shot-noise LER 3s %.3f nm (edge slope %.4f /nm)", label, N0, wm.ler3s_mean, wm.slope_mean))
        for (case, useG, pl) in (("shot noise", 0.0, 0.0), ("+ beamlet 2 % (static)", nonu, 0.0), ("+ placement per pass", nonu, place),
                                 ("beamlet 0.5 % (calibrated) + placement", 0.005, place))
            Ls = Matrix{Float64}[]
            Gm = EW.beamlet_gains(Xoshiro(99), 64, 64, useG)
            for r in 1:nr
                Lr, _ = EW.stochastic_latent(m, Dw, N0, passes; rng = rng, G = useG > 0 ? Gm : nothing, q = q, sigma_place_px = pl / 10.0, KF = KF)
                push!(Ls, Lr)
            end
            lr = EW.ler_from_realisations(Ls, S, m.th, m.p)
            say(@sprintf("    %-40s LER 3s %.3f nm   CD 3s %.3f nm   CD mean %+.3f nm   (%d edges x %d realisations)", case, lr.ler3s, lr.cd3s,
                         lr.cd_mean, lr.n_edges, nr))
            res[case] = Dict("ler3s" => lr.ler3s, "cd3s" => lr.cd3s, "cd_mean" => lr.cd_mean)
        end
        noise[mname] = res
        if mname == "mbmw"
            # dose sweep (analytic): LER ~ 1/sqrt(dose)
            sw = [(d, EW.window_metrics(L, T, S, m.th, m.p; var = EW.latent_variance(m, Dw, EW.electrons_per_pixel(d, 10.0))).ler3s_mean) for d in (30.0, 50.0, 100.0, 200.0)]
            say("    analytic LER 3s vs dose: " * join([@sprintf("%.0f uC/cm2: %.3f nm", d, l) for (d, l) in sw], ", "))
            res["dose_sweep"] = [[d, l] for (d, l) in sw]
            MB = (m = m, D = D, Dw = Dw, N0 = N0, KF = KF, S = S, T = T)
        end
    end
    summary["noise"] = noise
    # ---------------- 3. sensors ----------------
    say("\nsensors (MBMW, 50 keV; EUV blank):")
    mc = mcs["euv_50keV"]; bs = EW.bse_stats(mc)
    re = EW.redges(); rc = [k == 1 ? 0.5re[2] : sqrt(re[k] * re[k+1]) for k in 1:length(re)-1]
    rbse = sqrt(sum(mc.T.bse_r .* rc .^ 2) / sum(mc.T.bse_r))
    rmed = rc[searchsortedfirst(cumsum(mc.T.bse_r) ./ sum(mc.T.bse_r), 0.5)]
    se50 = EW.se_yield(50.0; eta = bs.eta); se5 = EW.se_yield(5.0; eta = EW.bse_stats(mcs["euv_5keV"]).eta)
    mach = EW.preset_mbmw(); sp = EW.stage_speed(mach)
    dr = EW.data_rate_used(mach, sp.v)
    fbeam = dr.pixel_rate / mach.beams                  # pixels per second per beam
    tdwell = 1 / fbeam
    Npp = EW.electrons_per_pixel(mach.dose_uC_cm2, mach.pixel_nm) / mach.passes
    stripe_s = EW.hex_columns(((152.4 - 132) / 2, (152.4 - 104) / 2, 132.0, 104.0), 16).pitch_mm / sp.v
    say(@sprintf("  BSE: eta %.3f, rms exit radius %.2f um (median %.2f um) at 50 keV -> a BSE signal cannot be attributed to a %g nm pixel or a %g nm beam pitch",
                 bs.eta, rbse / 1000, rmed / 1000, mach.pixel_nm, mach.beam_pitch_nm))
    say(@sprintf("  SE (Lin-Joy, polymer): SE1 %.3f / primary at 50 keV (SE2 from BSE %.3f, spread like the BSE), SE1 %.3f at 5 keV", se50.se1, se50.se2, se5.se1))
    say(@sprintf("  per beam: %.3g pixels/s (dwell %.1f us), %.0f primaries per pixel per pass; a per-beam detector needs ~%.0f kHz bandwidth; passes of a stripe are %.1f s apart (feed-forward latency budget)",
                 fbeam, tdwell * 1e6, Npp, 2fbeam / 1e3, stripe_s))
    sensors = [
        EW.Sensor(name = "SE1 per beam (hypothetical array)", kind = :se1, collection = 0.3, yield = se50.se1, footprint_nm = 3.0, bandwidth_Hz = 1e5, latency_s = 1e-3, gain_drift = 0.0),
        EW.Sensor(name = "BSE column detector", kind = :bse, collection = 0.5, yield = bs.eta, footprint_nm = rbse, bandwidth_Hz = 1e8, latency_s = 1e-6, gain_drift = 0.0)]
    for s in sensors
        g = EW.g_det(s)
        say(@sprintf("  %-36s g = %.4f detected/primary; detected per pixel per pass %.1f; correctable share of a measured pass's shot-noise variance: pixel %.4f, at the resist blur (%.0f nm) %.2e",
                     s.name, g, g * Npp, EW.correctable_fraction(s, Npp), 17.2, EW.correctable_fraction_blur(s, Npp, 17.2)))
    end
    # feed-forward simulation: SE1-type sensor with gain g swept (footprint 3 nm, no read noise)
    B = MB
    m = B.m
    sens = Dict{String,Any}()
    trim = 0.25
    nrr = quick ? 4 : 16
    function ler_ff(sensor, passes; drift = nothing, seed = 1)
        rng = Xoshiro(seed); Ls = Matrix{Float64}[]
        El = EW.long_range_background(m, B.Dw, nothing)
        for r in 1:nrr
            real, _ = EW.feed_forward(rng, B.Dw, B.N0, passes, sensor; trim = trim, p_nm = 10.0, drift = drift)
            C = sum(real)
            E = EW.conv_shift(B.KF, C) ./ m.Ktot .+ El
            push!(Ls, EW.gblur(E, m.sigma_res_px))
        end
        return EW.ler_from_realisations(Ls, B.S, m.th, m.p)
    end
    say(@sprintf("  multi-pass feed-forward (passes 1..P-1 deliver %.0f %% of the dose and are measured; the last pass delivers target - estimate):", 100(1 - trim)))
    say(@sprintf("  %-10s %-6s %9s %9s %9s %12s", "g", "passes", "LER3s_nm", "CD3s_nm", "LER_ratio", "theory_ratio"))
    for passes in (2, 4)
        base = ler_ff(nothing, passes)
        say(@sprintf("  %-10s %-6d %9.3f %9.3f %9.3f %12.3f", "none", passes, base.ler3s, base.cd3s, 1.0, 1.0))
        rows = Any[]
        for g in (se50.se1 * 0.3, 0.1, 0.3, 1.0, 3.0, 10.0)
            s = EW.Sensor(name = "sweep", kind = :se1, collection = 1.0, yield = g, footprint_nm = 3.0, bandwidth_Hz = 1e5, latency_s = 1e-3)
            r = ler_ff(s, passes)
            th = sqrt(trim + (1 - trim) / (1 + g))
            say(@sprintf("  %-10.4f %-6d %9.3f %9.3f %9.3f %12.3f", g, passes, r.ler3s, r.cd3s, r.ler3s / base.ler3s, th))
            push!(rows, Dict("g" => g, "ler3s" => r.ler3s, "cd3s" => r.cd3s, "ratio" => r.ler3s / base.ler3s, "theory" => th))
        end
        sens["ff_passes$(passes)"] = Dict("base_ler3s" => base.ler3s, "base_cd3s" => base.cd3s, "rows" => rows)
    end
    say(@sprintf("  limit: with every measured pass known exactly the residual is the last pass's own shot noise, LER ratio -> sqrt(trim) = %.2f; the realistic SE1 gain (g = %.3f) gives %.1f %%",
                 sqrt(trim), se50.se1 * 0.3, 100 * (1 - sqrt(trim + (1 - trim) / (1 + se50.se1 * 0.3)))))
    # BSE (footprint um): run the same loop
    rb = ler_ff(sensors[2], 2)
    say(@sprintf("  BSE column detector in the same loop (footprint %.1f um): LER 3s %.3f nm vs %.3f nm without sensor", rbse / 1000, rb.ler3s, sens["ff_passes2"]["base_ler3s"]))
    sens["bse_loop_ler3s"] = rb.ler3s
    # charging: unknown gain error of the sensor per pass (note: random-sign error inflates cd3s!)
    sc = EW.Sensor(name = "SE1 g=1, 5 % charging gain error", kind = :se1, collection = 1.0, yield = 1.0, footprint_nm = 3.0, bandwidth_Hz = 1e5, latency_s = 1e-3, gain_drift = 0.05)
    rc_ = ler_ff(sc, 2)
    say(@sprintf("  charging: a 5 %% unknown sensor gain error per pass (g = 1) gives LER 3s %.3f nm, CD 3s %.3f nm, CD mean %+.3f nm (perfect gain: LER 3s %.3f nm, CD 3s %.3f nm)",
                 rc_.ler3s, rc_.cd3s, rc_.cd_mean, sens["ff_passes2"]["rows"][4]["ler3s"], sens["ff_passes2"]["rows"][4]["cd3s"]))
    sens["charging_g1_5pct"] = Dict("ler3s" => rc_.ler3s, "cd3s" => rc_.cd3s, "cd_mean" => rc_.cd_mean)
    # column current drift: random walk, 1 % / sqrt(hour); measured by the aggregate BSE current of the
    # column (all beams; precision from counting), corrected on the next pass after latency
    dcd = 2 * 0.475
    sig_h = 0.01
    tpass = stripe_s
    Ibse = bs.eta * 0.5 * EW.col_current_uA(mach) * 1e-6 * 0.3 / 1.602e-19     # detected BSE/s at 30 % pattern density
    prec_1ms = 1 / sqrt(Ibse * 1e-3)
    drift_unc = sig_h * sqrt(tpass * 2 / 3600)    # dose drift accumulated over a stripe (both passes)
    drift_ff = sqrt((sig_h * sqrt(tpass / 3600))^2 + prec_1ms^2)
    say(@sprintf("  column current drift (assumed random walk 1 %%/sqrt(h)): uncorrected dose error over the 2 passes of a stripe %.3f %% -> CD %.3f nm; measured by the BSE column current (%.2g detected/s: %.1e relative in 1 ms) and fed forward to pass 2: %.3f %% -> CD %.3f nm",
                 100drift_unc, 100drift_unc * dcd * 100 / 100, Ibse, prec_1ms, 100drift_ff / sqrt(2), 100drift_ff / sqrt(2) * dcd))
    sens["drift"] = Dict("uncorrected_pct" => 100drift_unc, "corrected_pct" => 100drift_ff / sqrt(2), "cd_unc_nm" => 100drift_unc * dcd, "cd_corr_nm" => 100drift_ff / sqrt(2) * dcd)
    # beamlet calibration by lock-in on the column detector
    mu = bs.eta * 0.5 * Npp
    slots = EW.lockin_slots(mach.beams, mu, 0.005)
    say(@sprintf("  beamlet current map by lock-in on the column BSE detector: %.1f detected per beam per pixel slot -> %.2g slots for 0.5 %% per beam = %.1f h at %.3g slots/s (offline Faraday-array calibration instead)",
                 mu, slots, slots / fbeam / 3600, fbeam))
    sens["lockin_hours_0p5pct"] = slots / fbeam / 3600
    summary["sensor"] = sens
    summary["sensor_numbers"] = Dict("bse_eta" => bs.eta, "bse_rms_um" => rbse / 1000, "se1_50" => se50.se1, "se1_5" => se5.se1, "pix_per_s_beam" => fbeam,
                                     "primaries_per_pixel_pass" => Npp, "stripe_s" => stripe_s)
    open(joinpath(out, "summary.toml"), "w") do io; TOML.print(io, summary; sorted = true); end
    say(@sprintf("\nrun_physics runtime %.0f s", time() - t0))
    write(joinpath(out, "summary.txt"), String(take!(lg)))
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
