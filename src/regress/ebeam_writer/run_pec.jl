#!/usr/bin/env julia
# run_pec.jl - PEC comparison on the representative met1 frames of the plate run:
#   (a) rule engine, (b) iterative correction with MC forward imaging (MC radial tables),
#   (c) U-Net surrogate trained on (b), train / val / test split by window (tile),
# with EPE, CD, corner EPE, PV band (+-5 % dose), analytic shot-noise LER, runtime, and an
# independent direct-transport MC check of the printed edges.
#   julia -t 12 --project=. run_pec.jl [--frames results/plate/frames.toml] [--out results/pec]
#         [--ntrain 30] [--epochs 40] [--no-mc-check] [--quick]
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "EbeamWriter.jl")); using .EbeamWriter
const EW = EbeamWriter
include(joinpath(@__DIR__, "surrogate.jl"))

function parse_cli(args)
    o = Dict{String,Any}("frames" => joinpath(@__DIR__, "results", "plate", "frames.toml"), "out" => joinpath(@__DIR__, "results", "pec"),
                         "rects" => joinpath(@__DIR__, "data", "rubik_met1.rects"), "ntrain" => 30, "epochs" => 40, "mccheck" => true,
                         "quick" => false, "nmc" => 100000)
    i = 1
    while i <= length(args)
        a = args[i]
        if a in ("--frames", "--out", "--rects"); i += 1; o[a[3:end]] = args[i]
        elseif a == "--ntrain"; i += 1; o["ntrain"] = parse(Int, args[i])
        elseif a == "--epochs"; i += 1; o["epochs"] = parse(Int, args[i])
        elseif a == "--no-mc-check"; o["mccheck"] = false
        elseif a == "--quick"; o["quick"] = true; o["ntrain"] = 6; o["epochs"] = 3; o["mccheck"] = false; o["nmc"] = 20000
        else error("unknown argument $a")
        end
        i += 1
    end
    return o
end

function write_tsv(path, A; header = "")
    open(path, "w") do io
        isempty(header) || println(io, "# ", header)
        for j in 1:size(A, 2)
            println(io, join((@sprintf("%.5g", A[i, j]) for i in 1:size(A, 1)), ' '))
        end
    end
end

"Evaluation mask: pattern edge samples farther than `guard` px from the window border."
evaluate(m, D, T, S, N0; ctx, fog) = begin
    E, L = EW.expose(m, D .* T; ctx = ctx, fog = fog)
    var = EW.latent_variance(m, D .* T, N0)
    (EW.window_metrics(L, T, S, m.th, m.p; var = var), L)
end

function main(args)
    o = parse_cli(args)
    out = o["out"]; mkpath(out); large = joinpath(dirname(out), "large"); mkpath(large)
    lg = IOBuffer(); say(s...) = (println(s...); println(lg, s...))
    t0 = time()
    mach = EW.preset_mbmw()
    st = EW.euv_stack(resist_nm = mach.resist_nm)
    mc = EW.run_mc(st, mach.energy_keV, o["nmc"]; seed = 3)
    psf, info = EW.fit_psf(mc)
    bs = EW.bse_stats(mc)
    p = 10.0
    m = EW.exposure_model(mc, psf; p = p, beam_sigma_nm = EW.spot_sigma_nm(mach), acid_sigma_nm = mach.acid_sigma_nm, kind = :tab)
    say(@sprintf("model: %s %.0f keV, %d electrons (%.1f s); PSF sf %.2f nm, ss %.0f nm (eta_s %.3f), sl %.0f nm (eta_l %.3f); eta_BSE %.3f",
                 st.name, mach.energy_keV, o["nmc"], mc.runtime_s, psf.sf, psf.ss, psf.etas, psf.sl, psf.etal, bs.eta))
    say(@sprintf("       kernels: short %d^2 at %.0f nm, long %d^2 at %.0f nm, resist blur %.1f nm (beam %.1f + acid %.0f), threshold %.2f",
                 size(m.Ks, 1), p, size(m.Kl, 1), p * m.fc, m.sigma_res_px * p, EW.spot_sigma_nm(mach), mach.acid_sigma_nm, m.th))
    t1 = time(); rt = EW.calibrate_rules(m); trule_cal = time() - t1
    say(@sprintf("rules: calibrated on synthetic gratings + L/line-end/T shapes in %.1f s; corner factors b_cvx %.2f b_ccv %.2f b_le %.2f",
                 trule_cal, rt.b_cvx, rt.b_ccv, rt.b_le))
    R = EW.read_rects(o["rects"])
    fr = TOML.parsefile(o["frames"])
    fog = mach.fog_eta * 0.30              # plate-scale fog: eta_fog x plate density (~0.30, run_plate)
    N0 = EW.electrons_per_pixel(mach.dose_uC_cm2, p)
    say(@sprintf("fog constant %.4f (eta_fog %.3f x plate density 0.30); %.0f electrons per %.0f nm pixel at %.0f uC/cm2", fog, mach.fog_eta, N0, p, mach.dose_uC_cm2))
    # ---------- evaluation windows (1024 px around each representative window centre) ----------
    n = o["quick"] ? 512 : 1024; guard = o["quick"] ? 96 : 192
    names = sort(collect(keys(fr)))
    W = Dict{String,Any}()
    for k in names
        v = fr[k]
        cx = v["window_ox_nm"] + v["window_px"] * v["pixel_nm"] / 2; cy = v["window_oy_nm"] + v["window_px"] * v["pixel_nm"] / 2
        if k == "edge"
            # centre on the outermost shape of the edge frame so the window holds the last pattern
            # and the empty scribe beyond it (a quarter of the window lies outside that shape)
            f = R.dbu_um * 4000
            ks = EW.query(R, R.bbox[1] + floor(Int64, v["frame_ox_nm"] / f), R.bbox[2] + floor(Int64, v["frame_oy_nm"] / f),
                          R.bbox[3], R.bbox[2] + ceil(Int64, (v["frame_oy_nm"] + 81920) / f))
            q = ks[argmax([R.x1[i] for i in ks])]
            cx = (R.x1[q] - R.bbox[1]) * f - n * p / 4; cy = (0.5 * (R.y0[q] + R.y1[q]) - R.bbox[2]) * f
        end
        ox = cx - n * p / 2; oy = cy - n * p / 2
        wc = EW.window_context(R, ox, oy, n, m)
        W[k] = (ox = ox, oy = oy, T = wc.T, ctx = wc.ctx)
    end
    # ---------- training windows (random, away from the evaluation windows), split by window ----------
    rng = Xoshiro(2024)
    dieW = (R.bbox[3] - R.bbox[1]) * R.dbu_um * 4000; dieH = (R.bbox[4] - R.bbox[2]) * R.dbu_um * 4000
    nt = 768; tile = 128; tg = 128
    pos = Tuple{Float64,Float64}[]
    while length(pos) < o["ntrain"]
        x = rand(rng) * (dieW - nt * p); y = rand(rng) * (dieH - nt * p)
        far = all(hypot(x - w.ox, y - w.oy) > 30000 for w in values(W)) && all(hypot(x - a, y - b) > nt * p for (a, b) in pos)
        far || continue
        Tq = EW.coverage(R, x, y, nt, nt, p)
        mean(Tq) > 0.02 || continue
        push!(pos, (x, y))
    end
    ntr = round(Int, 0.66length(pos)); nva = round(Int, 0.17length(pos))
    split = vcat(fill(:train, ntr), fill(:val, nva), fill(:test, length(pos) - ntr - nva))
    say(@sprintf("\nsurrogate data: %d windows of %d px (%.2f um), split by window: %d train / %d val / %d test; tiles %d px from the central %d px",
                 length(pos), nt, nt * p / 1000, ntr, nva, length(pos) - ntr - nva, tile, nt - 2tg))
    Xs = Dict(s => Array{Float32,3}[] for s in (:train, :val, :test)); Ys = Dict(s => Array{Float32,3}[] for s in (:train, :val, :test))
    Ws = Dict(s => Array{Float32,3}[] for s in (:train, :val, :test))
    testwin = []
    tlab = 0.0
    for (q, (x, y)) in enumerate(pos)
        wc = EW.window_context(R, x, y, nt, m)
        T = wc.T
        rr = EW.pec_rules(m, rt, T; ctx = wc.ctx, fog = fog)
        Bl = EW.long_range_background(m, T, wc.ctx)
        t1 = time(); ri = EW.pec_iterative(m, T; ctx = wc.ctx, fog = fog); tlab += time() - t1
        Y = zeros(Float32, nt, nt)
        for j in 1:nt, i in 1:nt
            T[i, j] > 0 && (Y[i, j] = log(ri.D[i, j] / rr.D[i, j]))
        end
        F = features(T, rr.D, Bl); Wt = loss_weight(T)
        for b in tg:tile:nt-tg-tile, a in tg:tile:nt-tg-tile
            push!(Xs[split[q]], F[a+1:a+tile, b+1:b+tile, :]); push!(Ys[split[q]], reshape(Y[a+1:a+tile, b+1:b+tile], tile, tile, 1))
            push!(Ws[split[q]], reshape(Wt[a+1:a+tile, b+1:b+tile], tile, tile, 1))
        end
        split[q] == :test && push!(testwin, (T = T, ctx = wc.ctx, Drule = rr.D, Diter = ri.D, Bl = Bl))
        @printf("  window %2d (%s) density %.3f  iterative %d iters %.1f s  residual %.4f\n", q, split[q], mean(T), length(ri.hist) - 1, time() - t1, ri.hist[end])
    end
    stack4(v) = cat(v...; dims = 4)
    Xtr, Ytr, Wtr = stack4(Xs[:train]), stack4(Ys[:train]), stack4(Ws[:train])
    Xva, Yva, Wva = stack4(Xs[:val]), stack4(Ys[:val]), stack4(Ws[:val])
    Xte, Yte, Wte = stack4(Xs[:test]), stack4(Ys[:test]), stack4(Ws[:test])
    say(@sprintf("  tiles: %d train / %d val / %d test; label generation %.1f s (iterative PEC)", size(Xtr, 4), size(Xva, 4), size(Xte, 4), tlab))
    t1 = time()
    model, hist = train_surrogate(Xtr, Ytr, Wtr, Xva, Yva, Wva; epochs = o["epochs"], c0 = 12, depth = 3)
    ttrain = time() - t1
    nparam = sum(length, Flux.trainables(model))
    wrms(X, Y, Wt) = sqrt(sum(Wt .* (model(X) .- Y) .^ 2) / sum(Wt))
    base(Y, Wt) = sqrt(sum(Wt .* Y .^ 2) / sum(Wt))
    say(@sprintf("  U-Net %d parameters, %d epochs in %.0f s; weighted log-dose rms: train %.4f val %.4f test %.4f (rules alone: test %.4f)",
                 nparam, o["epochs"], ttrain, wrms(Xtr, Ytr, Wtr), wrms(Xva, Yva, Wva), wrms(Xte, Yte, Wte), base(Yte, Wte)))
    open(joinpath(out, "train_history.tsv"), "w") do io
        println(io, "# epoch train_rms val_rms (weighted log-dose)")
        for (e, (a, b)) in enumerate(hist); @printf(io, "%d %.5f %.5f\n", e, a, b); end
    end
    # test windows: printed EPE of the surrogate vs iterative (forward model)
    tw = Dict{Symbol,Vector{Float64}}(:iter => Float64[], :cnn => Float64[], :rule => Float64[])
    for w in testwin
        S = EW.edge_samples(w.T; guard = tg)
        Dc = predict_dose(model, w.T, w.Drule, w.Bl)
        for (k, D) in ((:iter, w.Diter), (:cnn, Dc), (:rule, w.Drule))
            _, L = EW.expose(m, D .* w.T; ctx = w.ctx, fog = fog)
            e = EW.epe(L, S, m.th, p)
            append!(tw[k], [e[i] for i in eachindex(S) if !S[i].corner && !isnan(e[i])])
        end
    end
    rms(v) = sqrt(mean(abs2, v))
    say(@sprintf("  test windows (held out), EPE rms of non-corner edges: iterative %.3f nm, U-Net %.3f nm, rules %.3f nm (%d samples)",
                 rms(tw[:iter]), rms(tw[:cnn]), rms(tw[:rule]), length(tw[:iter])))
    # ---------- the comparison on the representative frames ----------
    say(@sprintf("\nPEC comparison, %d px windows (%.2f um) at %.0f nm, edges farther than %d px from the window border; EPE > 0 = printed larger:", n, n * p / 1000, p, guard))
    hdr = @sprintf("  %-9s %-10s %8s %8s %8s %8s %8s %8s %8s %8s %8s %9s", "frame", "method", "EPE_mean", "EPE_rms", "EPE_max", "CD_rms", "corner", "PVB5%", "LER3s", "slope", "clamped", "time_s")
    say(hdr)
    table = Dict{String,Any}()
    Dsave = Dict{String,Any}()
    for k in names
        w = W[k]
        T = w.T
        S = EW.edge_samples(T; guard = guard)
        res = Dict{String,Any}()
        t1 = time(); rr = EW.pec_rules(m, rt, T; ctx = w.ctx, fog = fog); trr = time() - t1
        t1 = time(); ri = EW.pec_iterative(m, T; ctx = w.ctx, fog = fog); tri = time() - t1
        t1 = time(); Bl = EW.long_range_background(m, T, w.ctx); rr2 = EW.pec_rules(m, rt, T; ctx = w.ctx, fog = fog)
        Dc = predict_dose(model, T, rr2.D, Bl); tc = time() - t1
        # uncorrected: the dose to size of a large pad (th / (1 + fog)) - the usual base dose
        D0 = fill(m.th / (m.th + fog), size(T))
        for (meth, D, tm) in (("none", D0, 0.0), ("rules", rr.D, trr), ("iterative", ri.D, tri), ("unet", Dc, tc))
            wm, L = evaluate(m, D, T, S, N0; ctx = w.ctx, fog = fog)
            Di = view(D .* (T .> 0), guard+1:n-guard, guard+1:n-guard)
            ncl = count(x -> x > 0 && (x >= 1.6 - 1e-9 || x <= 0.2 + 1e-9), Di)
            say(@sprintf("  %-9s %-10s %8.3f %8.3f %8.2f %8.3f %8.2f %8.2f %8.2f %8.4f %8d %9.2f", k, meth, wm.epe_mean, wm.epe_rms, wm.epe_max,
                         wm.cd_rms, wm.epe_corner_rms, wm.pvb_mean, wm.ler3s_mean, wm.slope_mean, ncl, tm))
            res[meth] = Dict("epe_mean" => wm.epe_mean, "epe_rms" => wm.epe_rms, "epe_max" => wm.epe_max, "cd_rms" => wm.cd_rms, "cd_mean" => wm.cd_mean,
                             "corner_rms" => wm.epe_corner_rms, "pvb" => wm.pvb_mean, "ler3s" => wm.ler3s_mean, "slope" => wm.slope_mean,
                             "runtime_s" => tm, "n_edge" => wm.n_edge, "n_corner" => wm.n_corner, "n_miss" => wm.n_miss, "clamped" => ncl)
            Dsave[k*"/"*meth] = D .* T
        end
        res["density"] = mean(T); res["iter_hist"] = ri.hist
        table[k] = res
        # dose maps (crop for the plots, full window as f32 in results/large)
        c0 = n ÷ 2 - 128
        for meth in ("rules", "iterative", "unet")
            write_tsv(joinpath(out, "dose_$(k)_$(meth)_crop256.tsv"), Dsave[k*"/"*meth][c0+1:c0+256, c0+1:c0+256]; header = "dose x coverage, central 256 px")
            open(joinpath(large, "dose_$(k)_$(meth).f32"), "w") do io; write(io, Float32.(Dsave[k*"/"*meth])); end
        end
        write_tsv(joinpath(out, "target_$(k)_crop256.tsv"), T[c0+1:c0+256, c0+1:c0+256])
        _, L0 = EW.expose(m, D0 .* T; ctx = w.ctx, fog = fog); _, L1 = EW.expose(m, ri.D .* T; ctx = w.ctx, fog = fog)
        write_tsv(joinpath(out, "latent_$(k)_none_crop256.tsv"), L0[c0+1:c0+256, c0+1:c0+256])
        write_tsv(joinpath(out, "latent_$(k)_iterative_crop256.tsv"), L1[c0+1:c0+256, c0+1:c0+256])
    end
    # aggregate table over the frames (sample-weighted)
    say("\n  all frames (sample-weighted rms over the four frames):")
    agg = Dict{String,Any}()
    for meth in ("none", "rules", "iterative", "unet")
        ok = [k for k in names if table[k][meth]["n_edge"] > 0 && !isnan(table[k][meth]["epe_rms"])]
        ne = sum(table[k][meth]["n_edge"] for k in ok)
        er = sqrt(sum(table[k][meth]["epe_rms"]^2 * table[k][meth]["n_edge"] for k in ok) / ne)
        okc = [k for k in ok if !isnan(table[k][meth]["cd_rms"])]
        cr = sqrt(mean(table[k][meth]["cd_rms"]^2 for k in okc))
        emax = maximum(table[k][meth]["epe_max"] for k in ok)
        pv = mean(table[k][meth]["pvb"] for k in ok)
        tm = sum(table[k][meth]["runtime_s"] for k in names)
        say(@sprintf("    %-10s EPE rms %.3f nm  EPE max %.2f nm  CD rms (frame mean) %.3f nm  PVB %.2f nm  runtime %.2f s", meth, er, emax, cr, pv, tm))
        agg[meth] = Dict("epe_rms" => er, "epe_max" => emax, "cd_rms" => cr, "pvb" => pv, "runtime_s" => tm)
    end
    agg["unet_speedup_vs_iterative"] = agg["iterative"]["runtime_s"] / agg["unet"]["runtime_s"]
    say(@sprintf("    U-Net runtime %.1fx faster than the iterative MC-table correction (training %.0f s once, labels %.0f s)",
                 agg["unet_speedup_vs_iterative"], ttrain, tlab))
    # ---------- independent MC check ----------
    chk = Dict{String,Any}()
    if o["mccheck"]
        say("\nindependent check: direct-transport MC of the corrected dose maps (2 electrons / pixel, beam blur at launch, acid blur after;")
        say("  context beyond the window from the long-range model).  dEPE = EPE(MC) - EPE(model) per edge sample; noise floor from two MC seeds.")
        for k in ("dense", "sparse")
            haskey(W, k) || continue
            w = W[k]; T = w.T; S = EW.edge_samples(T; guard = guard)
            Eout = EW.long_range_background(m, zeros(n, n), w.ctx)
            function mc_epe(D, seed)
                img = EW.mc_image(st, mach.energy_keV, D .* T, p; ne = 2, beam_sigma_nm = EW.spot_sigma_nm(mach), seed = seed)
                E = img ./ m.Ktot .+ Eout .+ fog
                L = EW.gblur(E, mach.acid_sigma_nm / p)
                return EW.epe(L, S, m.th, p), L
            end
            ck = Dict{String,Any}()
            for meth in ("none", "rules", "iterative", "unet")
                D = Dsave[k*"/"*meth] ./ max.(T, 1e-12) .* (T .> 0)
                t1 = time()
                e1, _ = mc_epe(D, 101)
                _, Lm = EW.expose(m, D .* T; ctx = w.ctx, fog = fog)
                em = EW.epe(Lm, S, m.th, p)
                ix = [i for i in eachindex(S) if !S[i].corner && !isnan(e1[i]) && !isnan(em[i])]
                d = e1[ix] .- em[ix]
                r = Dict("mc_epe_rms" => rms(e1[ix]), "mc_epe_mean" => mean(e1[ix]), "model_epe_rms" => rms(em[ix]),
                         "dEPE_mean" => mean(d), "dEPE_rms" => rms(d), "t_s" => time() - t1)
                if meth == "iterative"
                    e2, _ = mc_epe(D, 202)
                    nf = rms(e1[ix] .- e2[ix]) / sqrt(2)
                    r["mc_noise_rms"] = nf
                    ck["noise"] = nf
                end
                ck[meth] = r
            end
            nf = ck["noise"]
            for meth in ("none", "rules", "iterative", "unet")
                r = ck[meth]
                ex = sqrt(max(r["dEPE_rms"]^2 - nf^2, 0.0))
                r["dEPE_excess_rms"] = ex
                say(@sprintf("  %-7s %-10s MC EPE mean %+.3f rms %.3f nm | model rms %.3f | dEPE mean %+.3f rms %.3f (noise %.3f, excess %.3f) nm  [%.0f s]",
                             k, meth, r["mc_epe_mean"], r["mc_epe_rms"], r["model_epe_rms"], r["dEPE_mean"], r["dEPE_rms"], nf, ex, r["t_s"]))
            end
            chk[k] = ck
        end
    end
    summary = Dict("table" => table, "aggregate" => agg, "mc_check" => chk,
                   "model" => Dict("sf" => psf.sf, "ss" => psf.ss, "sl" => psf.sl, "etas" => psf.etas, "etal" => psf.etal, "eta_bse" => bs.eta,
                                   "fog" => fog, "N0" => N0, "window_px" => n, "guard_px" => guard),
                   "surrogate" => Dict("params" => nparam, "epochs" => o["epochs"], "train_s" => ttrain, "label_s" => tlab,
                                       "train_rms" => wrms(Xtr, Ytr, Wtr), "val_rms" => wrms(Xva, Yva, Wva), "test_rms" => wrms(Xte, Yte, Wte),
                                       "test_rules_rms" => base(Yte, Wte), "test_epe_rms_iter" => rms(tw[:iter]), "test_epe_rms_unet" => rms(tw[:cnn]),
                                       "test_epe_rms_rules" => rms(tw[:rule]), "windows" => length(pos), "tiles_train" => size(Xtr, 4)),
                   "rules" => Dict("b_cvx" => rt.b_cvx, "b_ccv" => rt.b_ccv, "b_le" => rt.b_le, "calib_s" => trule_cal))
    open(joinpath(out, "summary.toml"), "w") do io; TOML.print(io, summary; sorted = true); end
    say(@sprintf("\nrun_pec runtime %.0f s", time() - t0))
    write(joinpath(out, "summary.txt"), String(take!(lg)))
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
