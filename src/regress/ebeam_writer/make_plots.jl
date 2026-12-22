#!/usr/bin/env julia
# make_plots.jl - figures from results/{plate,pec,physics} -> results/plots/*.png
#   julia --project=. make_plots.jl
# Palette: categorical slots 1-3 (#2a78d6 blue, #eb6834 orange, #1baf7a aqua) in fixed order;
# sequential maps on one blue ramp (light -> dark); light surface #fcfcfb, ink #0b0b0b / #52514e.
using CairoMakie, TOML, Printf, Statistics

const R = joinpath(@__DIR__, "results")
const OUT = joinpath(R, "plots")
const C1, C2, C3 = colorant"#2a78d6", colorant"#eb6834", colorant"#1baf7a"
const INK, INK2, SURF = colorant"#0b0b0b", colorant"#52514e", colorant"#fcfcfb"
const SEQ = cgrad([colorant"#fcfcfb", colorant"#cde2fb", colorant"#86b6ef", colorant"#3987e5", colorant"#256abf", colorant"#104281", colorant"#0d366b"])
const DIV = cgrad([colorant"#1baf7a", colorant"#f0efec", colorant"#eb6834"])

readtsv(p) = begin
    rows = [parse.(Float64, split(l)) for l in eachline(p) if !startswith(l, "#") && !isempty(strip(l))]
    reduce(hcat, rows)          # file rows are j (columns of the stored matrix) -> transpose back
end
theme!() = set_theme!(Theme(backgroundcolor = SURF, textcolor = INK, fontsize = 13,
    Axis = (backgroundcolor = SURF, xgridcolor = (INK2, 0.12), ygridcolor = (INK2, 0.12), leftspinecolor = INK2, bottomspinecolor = INK2,
            topspinevisible = false, rightspinevisible = false, xtickcolor = INK2, ytickcolor = INK2)))

function heat(path, A, title, label; xs = nothing, ys = nothing, xl = "", yl = "", cmap = SEQ, crange = nothing, aspect = DataAspect())
    f = Figure(size = (720, 600))
    ax = Axis(f[1, 1], title = title, xlabel = xl, ylabel = yl, aspect = aspect)
    x = xs === nothing ? (1:size(A, 1)) : xs; y = ys === nothing ? (1:size(A, 2)) : ys
    hm = crange === nothing ? heatmap!(ax, x, y, A; colormap = cmap) : heatmap!(ax, x, y, A; colormap = cmap, colorrange = crange)
    Colorbar(f[1, 2], hm, label = label)
    save(path, f); println("wrote $path")
end

function main()
    mkpath(OUT); theme!()
    P = joinpath(R, "plate")
    if isdir(P)
        A = readtsv(joinpath(P, "density_die_frames.tsv"))
        heat(joinpath(OUT, "density_die.png"), A, "met1 density per 81.92 µm frame (one die, mask level)", "pattern density",
             xs = (0:size(A, 1)-1) .* 0.08192, ys = (0:size(A, 2)-1) .* 0.08192, xl = "x (mm)", yl = "y (mm)", crange = (0, 0.45))
        B = readtsv(joinpath(P, "density_plate_655um.tsv"))
        heat(joinpath(OUT, "density_plate.png"), B, "plate density, 0.655 mm bins (120 dies at 4x)", "pattern density",
             xs = (0:size(B, 1)-1) .* 0.65536, ys = (0:size(B, 2)-1) .* 0.65536, xl = "x (mm)", yl = "y (mm)", crange = (0, 0.4))
        # density distribution at several scales
        f = Figure(size = (720, 420)); ax = Axis(f[1, 1], title = "density distribution vs averaging scale", xlabel = "pattern density", ylabel = "share of bins")
        for (lab, M, c) in (("81.92 µm frames", A, C1), ("0.655 mm", B, C2))
            v = vec(M); v = v[v .> 0.005]
            hist!(ax, v; bins = 0:0.01:0.6, normalization = :probability, color = (c, 0.55), label = lab)
        end
        axislegend(ax, position = :lt); save(joinpath(OUT, "density_hist.png"), f)
        for tag in ("ltem", "quartz")
            p = joinpath(P, "thermal_plate_$(tag)_end.tsv"); isfile(p) || continue
            T = readtsv(p)
            heat(joinpath(OUT, "thermal_plate_$tag.png"), T .* 1e3, "plate temperature rise at the end of the write ($(tag == "ltem" ? "LTEM" : "fused silica"), 16 columns)",
                 "ΔT (mK)", xs = 0.5:1:size(T, 1), ys = 0.5:1:size(T, 2), xl = "x (mm)", yl = "y (mm)")
        end
        for f_ in filter(x -> startswith(x, "field_T_ltem_MBMW"), readdir(P))
            M = [parse.(Float64, replace.(split(l), "nan" => "NaN")) for l in eachline(joinpath(P, f_)) if !startswith(l, "#")]
            ys = M[1][2:end] .* 1e6; xs = [r[1] for r in M[2:end]] .* 1e6; T = reduce(vcat, [r[2:end]' for r in M[2:end]])
            heat(joinpath(OUT, "thermal_field_ltem.png"), T, "steady field heating under one column (100 % density, LTEM; stage moves +x)", "ΔT (K)",
                 xs = xs, ys = ys, xl = "x (µm, column frame)", yl = "y (µm)")
        end
        p = joinpath(P, "frame_dT_K.tsv")
        if isfile(p)
            T = readtsv(p)
            heat(joinpath(OUT, "frame_dT.png"), T, "field-mean resist heating per frame (MBMW, LTEM, nominal)", "ΔT (K)",
                 xs = (0:size(T, 1)-1) .* 0.08192, ys = (0:size(T, 2)-1) .* 0.08192, xl = "x in the QA (mm)", yl = "y (mm)")
        end
        p = joinpath(P, "throttle_factor_frames_band.tsv")
        if isfile(p)
            F = readtsv(p)
            heat(joinpath(OUT, "throttle_schedule.png"), F, "throttle schedule if the stage ran at the current limit (band-limited)", "stage speed factor",
                 xs = (0:size(F, 1)-1) .* 0.08192, ys = (0:size(F, 2)-1) .* 0.08192, xl = "x in the QA (mm)", yl = "y (mm)", crange = (minimum(F), 1.0),
                 cmap = reverse(SEQ))
        end
        for tag in ("ltem", "quartz")
            p = joinpath(P, "placement_samples_$tag.tsv"); isfile(p) || continue
            M = readtsv(p)
            f = Figure(size = (720, 640)); ax = Axis(f[1, 1], title = "thermal placement error at write time ($(tag == "ltem" ? "LTEM" : "fused silica"); arrows x2e6)",
                                                     xlabel = "x (mm)", ylabel = "y (mm)", aspect = DataAspect())
            sel = 1:max(1, size(M, 2) ÷ 1200):size(M, 2)
            arrows2d!(ax, M[3, sel], M[4, sel], M[5, sel] .* 2e-6 .* 1e6 ./ 1e3, M[6, sel] .* 2e-6 .* 1e6 ./ 1e3; color = C1)
            save(joinpath(OUT, "placement_$tag.png"), f)
        end
    end
    Q = joinpath(R, "pec")
    if isdir(Q) && isfile(joinpath(Q, "summary.toml"))
        S = TOML.parsefile(joinpath(Q, "summary.toml"))
        for fr in ("dense", "sparse", "isolated", "edge")
            p = joinpath(Q, "target_$(fr)_crop256.tsv"); isfile(p) || continue
            T = readtsv(p)
            f = Figure(size = (1300, 360))
            for (k, (meth, lab)) in enumerate((("rules", "(a) rules"), ("iterative", "(b) iterative MC"), ("unet", "(c) U-Net")))
                fl = joinpath(R, "large", "dose_$(fr)_$(meth).f32")
                if isfile(fl)      # full 1024^2 window (dose x coverage): show the 640 px inside the guard
                    W = reshape(reinterpret(Float32, read(fl)), 1024, 1024)
                    D = Float64.(W[193:832, 193:832]); D[D .<= 0] .= NaN
                else
                    D = readtsv(joinpath(Q, "dose_$(fr)_$(meth)_crop256.tsv")); D[T .<= 0] .= NaN
                end
                ax = Axis(f[1, k], title = "$lab dose, $fr frame (6.4 µm)", aspect = DataAspect()); hidedecorations!(ax)
                hm = heatmap!(ax, D; colormap = SEQ, colorrange = (0.4, 1.6), nan_color = SURF)
                k == 3 && Colorbar(f[1, 4], hm, label = "relative dose")
            end
            save(joinpath(OUT, "dose_$fr.png"), f)
            L0 = readtsv(joinpath(Q, "latent_$(fr)_none_crop256.tsv")); L1 = readtsv(joinpath(Q, "latent_$(fr)_iterative_crop256.tsv"))
            f = Figure(size = (900, 420))
            for (k, (L, lab)) in enumerate(((L0, "uncorrected"), (L1, "after iterative PEC")))
                ax = Axis(f[1, k], title = "latent image, $lab ($fr)", aspect = DataAspect()); hidedecorations!(ax)
                heatmap!(ax, L; colormap = SEQ, colorrange = (0, 1.2))
                contour!(ax, L; levels = [0.5], color = C2, linewidth = 2)
                contour!(ax, T; levels = [0.5], color = INK, linewidth = 1, linestyle = :dash)
            end
            save(joinpath(OUT, "latent_$fr.png"), f)
        end
        p = joinpath(Q, "train_history.tsv")
        if isfile(p)
            H = readtsv(p)
            f = Figure(size = (720, 400)); ax = Axis(f[1, 1], title = "U-Net training (weighted log-dose rms)", xlabel = "epoch", ylabel = "rms", yscale = log10)
            lines!(ax, H[1, :], H[2, :]; color = C1, linewidth = 2, label = "train"); lines!(ax, H[1, :], H[3, :]; color = C2, linewidth = 2, label = "validation")
            axislegend(ax); save(joinpath(OUT, "unet_training.png"), f)
        end
        # EPE comparison bars
        t = S["table"]; frs = [k for k in ("dense", "sparse", "isolated", "edge") if haskey(t, k)]
        ms = ("none", "rules", "iterative", "unet")
        f = Figure(size = (820, 420)); ax = Axis(f[1, 1], title = "EPE rms per frame and method (forward model)", ylabel = "EPE rms (nm)", yscale = log10,
                                                xticks = (1:length(frs), frs))
        cols = (INK2, C1, C2, C3)
        for (j, mth) in enumerate(ms)
            v = [max(t[k][mth]["epe_rms"], 1e-3) for k in frs]
            barplot!(ax, (1:length(frs)) .+ (j - 2.5) * 0.2, v; width = 0.18, color = cols[j], label = mth)
        end
        axislegend(ax, position = :rt); save(joinpath(OUT, "pec_epe.png"), f)
    end
    Ph = joinpath(R, "physics")
    if isdir(Ph) && isfile(joinpath(Ph, "summary.toml"))
        S = TOML.parsefile(joinpath(Ph, "summary.toml"))
        f = Figure(size = (760, 440)); ax = Axis(f[1, 1], title = "multi-pass sensor feed-forward: LER vs detector gain (2 passes, 25 % reserve)",
                                                xlabel = "detected quanta per primary g", ylabel = "LER 3σ / LER without sensor", xscale = log10)
        rows = S["sensor"]["ff_passes2"]["rows"]
        g = [r["g"] for r in rows]; gg = exp.(range(log(minimum(g)), log(maximum(g)), length = 100))
        lines!(ax, gg, sqrt.(0.25 .+ 0.75 ./ (1 .+ gg)); color = C1, linewidth = 2, label = "limit √(trim + (1-trim)/(1+g))")
        scatter!(ax, g, [r["ratio"] for r in rows]; color = C2, markersize = 10, label = "simulation (16 realisations)")
        vlines!(ax, [rows[1]["g"]]; color = INK2, linestyle = :dash)
        text!(ax, rows[1]["g"] * 1.1, 0.6; text = "SE1, 50 keV\n(g = $(round(rows[1]["g"], digits = 3)))", color = INK2, fontsize = 11)
        axislegend(ax, position = :lb); save(joinpath(OUT, "sensor_loop.png"), f)
        # PSF radial densities
        f = Figure(size = (820, 480)); ax = Axis(f[1, 1], title = "resist energy density per electron (EUV blank)", xlabel = "r (nm)", ylabel = "keV / nm² / e",
                                                xscale = log10, yscale = log10)
        for (key, c, lab) in (("euv_50keV", C1, "50 keV"), ("euv_5keV", C2, "5 keV"))
            p = joinpath(Ph, "psf_$key.tsv"); isfile(p) || continue
            M = readtsv(p); r = sqrt.(max.(M[1, :], 0.125) .* M[2, :]); tot = M[3, :] .+ M[4, :] .+ M[5, :]
            ok = tot .> 0
            lines!(ax, r[ok], tot[ok]; color = c, linewidth = 2, label = "Julia MC, $lab")
        end
        for (fn, c, lab) in (("g4_euv_50keV_opt4.tsv", C1, "GEANT4 opt4, 50 keV"), ("g4_euv50_5keV_opt4.tsv", C2, "GEANT4 opt4, 5 keV"))
            p = joinpath(Ph, "g4", fn); isfile(p) || continue
            M = readtsv(p); area = pi .* (M[2, :] .^ 2 .- M[1, :] .^ 2); d = M[3, :] ./ area
            r = sqrt.(max.(M[1, :], 0.125) .* M[2, :]); ok = d .> 0
            scatter!(ax, r[ok][1:3:end], d[ok][1:3:end]; color = c, markersize = 5, label = lab)
        end
        axislegend(ax, position = :lb); save(joinpath(OUT, "psf_radial.png"), f)
    end
end
main()
