# stage3_ebeam_mdp.jl - Stage 3 Multibeam eBeam MDP, Fog+Backscatter PEC,
#   Relativistic-Mott MC, CUDA GPU MC, 4-Bit Multi-Pass Dithered Blanking,
#   Real-Time Sensor Feedback, and Rosenthal Thermal Throttling on an 800 mm^2 BEOL Reticle.
#
# Usage:
#   julia -t 8 --project=~/omniopt_litho stage3_ebeam_mdp.jl OUT_DIR [gpu]
using Random, Statistics, Printf, TOML

const REPO_SRC = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(REPO_SRC, "regress", "ebeam_writer", "EbeamWriter.jl"))
const EW = EbeamWriter
const USE_GPU_CLI = ("gpu" in ARGS)
if USE_GPU_CLI
    include(joinpath(REPO_SRC, "regress", "ebeam_mc", "ebeam_mc_gpu.jl"))
end

function read_bits(path)
    open(path) do io
        n1 = Int(read(io, UInt32)); n2 = Int(read(io, UInt32))
        b = BitArray(undef, n1, n2); read!(io, b.chunks); b
    end
end

function main()
    out_dir = ARGS[1]
    use_gpu = USE_GPU_CLI
    bits_path = joinpath(out_dir, "solved_ilt.bits")
    M_wafer = BitMatrix(read_bits(bits_path))  # 720x720 at dx=0.5 nm wafer = 2.0 nm mask (1.44 um macro)
    # Resample 1.44 um solved curvilinear macro onto 4.0 nm mask pixel grid (360x360 px) as clean binary bitmap
    # and tile into a 512x512 fine window (multiple of fc=32 -> 2.048 x 2.048 um of real 4x solved ILT!)
    nx_m, ny_m = size(M_wafer)
    f_sub = 2   # 2 x 2.0 nm = 4.0 nm mask pixel (48 nm mask track = 12 px, SRAFs = 6-9 px)
    p_nm = 2.0 * f_sub
    mc_nx, mc_ny = nx_m ÷ f_sub, ny_m ÷ f_sub
    macro_bin = zeros(mc_nx, mc_ny)
    for j in 1:mc_ny, i in 1:mc_nx
        s = 0
        for dj in 1:f_sub, di in 1:f_sub
            s += M_wafer[(i-1)*f_sub + di, (j-1)*f_sub + dj] ? 1 : 0
        end
        macro_bin[i, j] = (2 * s >= f_sub * f_sub) ? 1.0 : 0.0
    end
    n = 512
    T = zeros(n, n)
    for j in 1:n, i in 1:n
        T[i, j] = macro_bin[mod1(i, mc_nx), mod1(j, mc_ny)]
    end
    rho_macro = mean(T)
    @printf("=== Stage 3: Multibeam eBeam MDP on Solved Curvilinear BEOL ILT Mask (800 mm^2 Reticle) ===\n")
    @printf("  Solved ILT macro density: %.3f (%.2f x %.2f um at 4x mask scale; 512x512 @ %.1f nm px)\n",
            rho_macro, nx_m * 0.002, ny_m * 0.002, p_nm)

    # 1. Relativistic Bethe + Browning-Czyzewski Mott MC at 50 keV on EUV blank (CAR/TaBN/Ru/40xMoSi/LTEM)
    t_mc = @elapsed mc = EW.run_mc(EW.euv_stack(), 50.0, 20000; seed = 42, physics = :rel_mott)
    bs = EW.bse_stats(mc)
    psf0, _ = EW.fit_psf(mc)
    psf = EW.PSF(psf0.sf, psf0.ss, psf0.sl, psf0.etas, psf0.etal, psf0.K, 5.0e6, 0.03)
    @printf("  50 keV EUV MC (:rel_mott, 20k e-, %.2fs): eta_BSE=%.3f eta_E=%.3f sf=%.1fnm ss=%.0fnm(%.3f) sl=%.0fnm(%.3f)\n",
            t_mc, bs.eta, bs.etaE, psf.sf, psf.ss, psf.etas, psf.sl, psf.etal)

    # 2. Optional CUDA GPU MC verification on GB10 (PCG32 + zero divergence + exact device atomic counters)
    gpu_mc_info = "skipped"
    if use_gpu
        mask_u8 = UInt8.(T .>= 0.5)
        t_g = @elapsed (dg, phg, phog, cg) = _simulate_gpu_cuda(mask_u8, 0.0, 0.0, n, n, p_nm, 100.0, 500_000, 50.0, 42)
        gpu_mc_info = @sprintf("500k e- on GB10 CUDA in %.3fs (nphonon=%d nphoton=%d nback=%d, contrast=%.1f)",
                               t_g, cg.nphonon, cg.nphoton, cg.nback,
                               mean(dg[mask_u8 .== 1]) / max(mean(dg[mask_u8 .== 0]), 1e-12))
        @printf("  GB10 CUDA GPU MC (ebeam_mc_gpu.jl): %s\n", gpu_mc_info)
    end

    # 3. 800 mm^2 Reticle (25 mm x 32 mm) Column Fog Map (sigma_fog = 5 mm, eta_fog = 0.03)
    # 1 mm grid over 60 x 60 mm padded area with 25 x 32 mm active BEOL reticle at density rho_macro
    ret_map = zeros(60, 60)
    ret_map[18:42, 15:46] .= rho_macro
    fog_conv = EW.gblur(ret_map, 5.0)
    fog_center = EW.fog_effective(psf, fog_conv[30, 30])
    fog_corner = EW.fog_effective(psf, fog_conv[18, 15])
    @printf("  800 mm^2 Reticle Fog (sigma=5mm, eta_fog=0.03): center=%.5f corner=%.5f (edge-to-center delta=%.2f%%)\n",
            fog_center, fog_corner, 100 * (fog_center - fog_corner) / max(fog_center, 1e-9))

    # 4. Fog + Backscatter PEC (smooth_voronoi=true) on the solved curvilinear ILT mask
    mach = EW.preset_mbmw(ncol = 16)
    m = EW.exposure_model(mc, psf; p = p_nm, beam_sigma_nm = EW.spot_sigma_nm(mach),
                          acid_sigma_nm = mach.acid_sigma_nm, kind = :tab)
    ctx_c = fill(rho_macro, cld(n, m.fc) + 2 * m.margin_c, cld(n, m.fc) + 2 * m.margin_c)
    S = EW.edge_samples(T; guard = 64)
    N0 = EW.electrons_per_pixel(mach.dose_uC_cm2, p_nm)

    _, L_none = EW.expose(m, T; ctx = ctx_c, fog = fog_center)
    wm_none = EW.window_metrics(L_none, T, S, m.th, m.p; var = EW.latent_variance(m, T, N0))

    pec = EW.pec_iterative(m, T; ctx = ctx_c, fog = fog_center, iters = 25, tol = 2e-3, dmax = 2.0, smooth_voronoi = true)
    _, L_pec = EW.expose(m, pec.D .* T; ctx = ctx_c, fog = fog_center)
    wm_pec = EW.window_metrics(L_pec, T, S, m.th, m.p; var = EW.latent_variance(m, pec.D .* T, N0))
    @printf("  Fog+Backscatter PEC (iters=%d, %.2fs): mask EPE rms %.3f nm -> %.3f nm (wafer %.3f -> %.3f nm), LER 3s=%.3f nm\n",
            length(pec.hist) - 1, pec.runtime, wm_none.epe_rms, wm_pec.epe_rms,
            wm_none.epe_rms / 4.0, wm_pec.epe_rms / 4.0, wm_pec.ler3s_mean)

    # 5. 4-Bit Multibeam DAC Quantization: Naive Round vs 4-Pass Sigma-Delta Floyd-Steinberg Dithering
    q_rnd = EW.pec_quantize_dither(pec.D, T; dac_bits = 4, dmax = 2.0, passes = 4, mode = :round)
    q_mp  = EW.pec_quantize_dither(pec.D, T; dac_bits = 4, dmax = 2.0, passes = 4, mode = :multipass_fs)
    _, L_rnd = EW.expose(m, q_rnd.Dw_q; ctx = ctx_c, fog = fog_center)
    _, L_mp  = EW.expose(m, q_mp.Dw_q;  ctx = ctx_c, fog = fog_center)
    wm_rnd = EW.window_metrics(L_rnd, T, S, m.th, m.p)
    wm_mp  = EW.window_metrics(L_mp,  T, S, m.th, m.p)
    @printf("  4-Bit Multibeam DAC Blanking (4 passes): round EPE=%.3f nm -> Sigma-Delta FS dither EPE=%.3f nm (wafer %.3f nm)\n",
            wm_rnd.epe_rms, wm_mp.epe_rms, wm_mp.epe_rms / 4.0)

    # 6. Real-Time Sensor-Feedback Dosage Correction under +5% Column Current Drift (4 passes, 4-bit DAC)
    sen = EW.Sensor(name = "BSE column flux", kind = :bse, collection = 0.5, yield = bs.eta,
                    footprint_nm = 5000.0, bandwidth_Hz = 1e8, latency_s = 1e-4, gain_drift = 0.002)
    drift = [1.05, 1.045, 1.04, 1.035]
    Dw = pec.D .* T
    # Open-loop (+5% drift uncorrected)
    rng = Xoshiro(2026)
    open_deliv = zeros(n, n)
    for pk in 1:4
        @inbounds for j in 1:n, i in 1:n
            t = Dw[i, j] / 4.0; t > 0 || continue
            open_deliv[i, j] += EW.poisson(rng, t * N0 * drift[pk]) / N0
        end
    end
    _, L_open = EW.expose(m, open_deliv; ctx = ctx_c, fog = fog_center)
    wm_open = EW.window_metrics(L_open, T, S, m.th, m.p)

    # Closed-loop real-time sensor feedback controller
    ctrl = EW.realtime_dose_controller(Xoshiro(2026), Dw, N0, 4, sen; drift = drift,
                                       dac_bits = 4, dmax_pass = 0.6, bse_eta = bs.eta)
    _, L_ctrl = EW.expose(m, ctrl.delivered; ctx = ctx_c, fog = fog_center)
    wm_ctrl = EW.window_metrics(L_ctrl, T, S, m.th, m.p)
    nz = Dw .> 0
    open_err_pct = 100.0 * mean((open_deliv[nz] .- Dw[nz]) ./ Dw[nz])
    @printf("  Real-Time Sensor Feedback (+5%% drift): open-loop dose_err=%+.2f%% (mask EPE=%.3f nm) -> closed-loop=%+.3f%% (mask EPE=%.3f nm, wafer %.3f nm)\n",
            open_err_pct, wm_open.epe_rms, ctrl.mean_dose_err_pct, wm_ctrl.epe_rms, wm_ctrl.epe_rms / 4.0)

    # 7. Nonlinear Rosenthal Thermal Throttling & 800 mm^2 Reticle Throughput / TB Framed Volume
    sp = EW.stage_speed(mach)
    W_m = mach.field_um * 1e-6
    I_col = mach.dose_uC_cm2 * 1e-2 / mach.passes * W_m * sp.v * 1e-3
    P_full = 50e3 * I_col * bs.absorbed
    P_frames = [P_full * (0.6 + 0.6 * ((c + k) % 3) / 2.0) * rho_macro / 0.35 for c in 1:4, k in 1:6]
    ts = EW.throttle_schedule_rosenthal(P_frames, EW.substrate_ltem(), sp.v * 1e-3, W_m, 15.0;
                                        layers = EW.depth_layers(mc))
    n_frames_800 = ceil(Int, 25000.0 / mach.field_um) * ceil(Int, 32000.0 / mach.field_um)
    raw_bits_per_frame = (round(Int, mach.field_um * 1000 / mach.pixel_nm))^2 * 4   # 4-bit dose map per 81.92 um frame
    raw_tb_800 = n_frames_800 * raw_bits_per_frame / (8.0 * 1e12)
    write_s_800 = (800.0 / (132.0 * 104.0)) * (2.51 * 3600.0) * (1.0 + ts.extra_shared)
    @printf("  800 mm^2 Reticle MDP Scale: %d frames (%.2f um), raw 4-bit raster=%.2f TB, Rosenthal Tmax=%.1f K, extra_t=%.1f%%, write=%.2f h (16 cols)\n",
            n_frames_800, mach.field_um, raw_tb_800, maximum(ts.dT_full), 100 * ts.extra_shared, write_s_800 / 3600.0)

    open(joinpath(out_dir, "stage3_ebeam_summary.toml"), "w") do io
        TOML.print(io, Dict(
            "rho_macro" => rho_macro,
            "mc_rel_mott_eta" => bs.eta,
            "mc_rel_mott_etaE" => bs.etaE,
            "gpu_mc" => gpu_mc_info,
            "fog_center" => fog_center,
            "fog_corner" => fog_corner,
            "epe_before_pec_mask_nm" => wm_none.epe_rms,
            "epe_after_pec_mask_nm" => wm_pec.epe_rms,
            "epe_4bit_round_mask_nm" => wm_rnd.epe_rms,
            "epe_4bit_dither_mask_nm" => wm_mp.epe_rms,
            "drift_open_err_pct" => open_err_pct,
            "drift_open_epe_mask_nm" => wm_open.epe_rms,
            "drift_closed_err_pct" => ctrl.mean_dose_err_pct,
            "drift_closed_epe_mask_nm" => wm_ctrl.epe_rms,
            "rosenthal_Tmax_K" => maximum(ts.dT_full),
            "rosenthal_extra_shared_pct" => 100 * ts.extra_shared,
            "reticle_800mm2_frames" => n_frames_800,
            "reticle_800mm2_raw_4bit_TB" => raw_tb_800,
            "reticle_800mm2_write_h" => write_s_800 / 3600.0
        ); sorted = true)
    end
end

main()
