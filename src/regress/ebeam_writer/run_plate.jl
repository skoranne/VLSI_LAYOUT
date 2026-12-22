#!/usr/bin/env julia
# run_plate.jl - the full data pipeline of the virtual multi-column writer on a 6-inch mask.
#   julia -t 8 --project=. run_plate.jl [--rects data/rubik_met1.rects] [--out results/plate]
#         [--writer ../../db/db_multibeam_writer] [--no-vsb] [--no-thermal]
# Stages:
#   1. die maps (2.56 um mask bins: density, vertical edge length, rectangle count);
#   2. step the die onto the 6025 plate quality area at 4x; plate maps at 20.48 um (= frame/4);
#   3. hex column lattice, frame assignment (each frame exactly once), stripes, write time,
#      data volume and rates for every preset;
#   4. representative frames (dense, sparse, edge-of-die, isolated lines) -> frames.toml;
#   5. VSB comparison: the existing writer's rectangle fracture (db_multibeam_writer fracture=circle,
#      report key vsb_rect_shots) on the representative frames, extrapolated to the plate;
#   6. column fog map; thermal: field heating, plate transient with all columns, crosstalk,
#      placement residual, verdict and throttle schedule.
using Printf, Statistics, Random, TOML
include(joinpath(@__DIR__, "EbeamWriter.jl")); using .EbeamWriter
const EW = EbeamWriter
include(joinpath(@__DIR__, "..", "ebeam_circle", "CircleFrac.jl"))     # write_oasis for the VSB frame clips

function parse_cli(args)
    o = Dict{String,Any}("rects" => joinpath(@__DIR__, "data", "rubik_met1.rects"), "out" => joinpath(@__DIR__, "results", "plate"),
                         "writer" => joinpath(@__DIR__, "..", "..", "db", "db_multibeam_writer"), "vsb" => true, "thermal" => true,
                         "ncol" => 16)
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--rects"; i += 1; o["rects"] = args[i]
        elseif a == "--out"; i += 1; o["out"] = args[i]
        elseif a == "--writer"; i += 1; o["writer"] = args[i]
        elseif a == "--ncol"; i += 1; o["ncol"] = parse(Int, args[i])
        elseif a == "--no-vsb"; o["vsb"] = false
        elseif a == "--no-thermal"; o["thermal"] = false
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

# ---- frame selection on the die frame grid ------------------------------------------------------------
function select_frames(R, dm, fpx::Int)
    fd = EW.pool_sum(dm.dens, fpx) ./ fpx^2
    nfx, nfy = size(fd)
    f = R.dbu_um * 1000 * 4                 # mask nm per dbu
    W = dm.b_nm * fpx
    inner = [(i, j) for i in 3:nfx-2, j in 3:nfy-2]
    dense = inner[argmax([fd[i, j] for (i, j) in inner])]
    nz = [(i, j) for i in 1:nfx, j in 1:nfy if fd[i, j] > 0.02]
    qs = quantile([fd[i, j] for (i, j) in nz], 0.02)
    sparse = nz[argmin([abs(fd[i, j] - qs) for (i, j) in nz])]
    # isolated lines: lowest nonzero density frame whose shapes are all lines (aspect >= 5)
    cand = sort([(fd[i, j], i, j) for i in 1:nfx, j in 1:nfy if 0.001 < fd[i, j] < 0.05])
    iso = nothing
    for (d, i, j) in cand
        ks = EW.query(R, R.bbox[1] + round(Int64, (i - 1) * W / f), R.bbox[2] + round(Int64, (j - 1) * W / f),
                      R.bbox[1] + round(Int64, i * W / f), R.bbox[2] + round(Int64, j * W / f))
        isempty(ks) && continue
        asp = [max(R.x1[k] - R.x0[k], R.y1[k] - R.y0[k]) / max(1, min(R.x1[k] - R.x0[k], R.y1[k] - R.y0[k])) for k in ks]
        long = count(>=(5), asp)
        if long >= 0.5 * length(ks) && long >= 3
            iso = (i, j); break
        end
    end
    iso === nothing && (iso = (cand[1][2], cand[1][3]))
    # edge of die: frame centred on the right die edge, at the densest edge row
    jrow = argmax([fd[nfx, j] for j in 3:nfy-2]) + 2
    fr = Dict(
        "dense" => (ox = (dense[1] - 1) * W, oy = (dense[2] - 1) * W, d = fd[dense...]),
        "sparse" => (ox = (sparse[1] - 1) * W, oy = (sparse[2] - 1) * W, d = fd[sparse...]),
        "isolated" => (ox = (iso[1] - 1) * W, oy = (iso[2] - 1) * W, d = fd[iso...]),
        "edge" => (ox = dm.W_nm - W / 2, oy = (jrow - 1) * W, d = NaN))
    return fr, fd
end

"Physics window (n px at p nm) inside a frame: centred on the pattern centroid of the frame."
function window_in_frame(R, ox, oy, W, n, p; edge = false)
    f = R.dbu_um * 1000 * 4
    if edge
        return (ox + W / 2 - n * p / 2, oy + W / 2 - n * p / 2)   # straddles the die edge
    end
    ks = EW.query(R, R.bbox[1] + floor(Int64, ox / f), R.bbox[2] + floor(Int64, oy / f),
                  R.bbox[1] + ceil(Int64, (ox + W) / f), R.bbox[2] + ceil(Int64, (oy + W) / f))
    isempty(ks) && return (ox + W / 2 - n * p / 2, oy + W / 2 - n * p / 2)
    a = [Float64(R.x1[k] - R.x0[k]) * (R.y1[k] - R.y0[k]) for k in ks]
    cx = sum(a .* [0.5(R.x0[k] + R.x1[k]) - R.bbox[1] for k in ks]) / sum(a) * f
    cy = sum(a .* [0.5(R.y0[k] + R.y1[k]) - R.bbox[2] for k in ks]) / sum(a) * f
    # nearest shape to the centroid (sparse frames: centroid can be empty)
    d = [hypot((0.5(R.x0[k] + R.x1[k]) - R.bbox[1]) * f - cx, (0.5(R.y0[k] + R.y1[k]) - R.bbox[2]) * f - cy) for k in ks]
    k = ks[argmin(d)]
    cx = (0.5(R.x0[k] + R.x1[k]) - R.bbox[1]) * f; cy = (0.5(R.y0[k] + R.y1[k]) - R.bbox[2]) * f
    cx = clamp(cx, ox + n * p / 2, ox + W - n * p / 2); cy = clamp(cy, oy + n * p / 2, oy + W - n * p / 2)
    return (cx - n * p / 2, cy - n * p / 2)
end

# ---- VSB shot count with the existing writer -------------------------------------------------------------
function vsb_count(R, writer, ox, oy, W, dir; p = 10.0, quads = 2)
    f = R.dbu_um * 1000 * 4
    tot = 0; runs = 0
    q = W / quads
    for b in 0:quads-1, a in 0:quads-1
        x0 = ox + a * q; y0 = oy + b * q
        wx0 = R.bbox[1] + floor(Int64, x0 / f); wy0 = R.bbox[2] + floor(Int64, y0 / f)
        wx1 = R.bbox[1] + ceil(Int64, (x0 + q) / f); wy1 = R.bbox[2] + ceil(Int64, (y0 + q) / f)
        rects = NTuple{4,Int}[]
        for k in EW.query(R, wx0, wy0, wx1, wy1)
            # clip to the quadrant, mask-level nm (dbu 1 nm in the OASIS)
            xa = max((R.x0[k] - R.bbox[1]) * f, x0); xb = min((R.x1[k] - R.bbox[1]) * f, x0 + q)
            ya = max((R.y0[k] - R.bbox[2]) * f, y0); yb = min((R.y1[k] - R.bbox[2]) * f, y0 + q)
            (xb > xa && yb > ya) || continue
            push!(rects, (round(Int, xa - x0), round(Int, ya - y0), round(Int, xb - xa), round(Int, yb - ya)))
        end
        isempty(rects) && continue
        path = joinpath(dir, @sprintf("q_%d_%d.oas", a, b))
        CircleFrac.write_oasis(path; rects = rects, layer = 1)
        out = path * ".out.oas"
        # exit status 1 only flags the circle-cover XOR check; the rectangle fracture count is in the report
        run(pipeline(ignorestatus(`$writer $path $out layer=1/0 pixel_nm=$p fracture=circle report=$out.report.txt`), stdout = devnull, stderr = devnull); wait = true)
        rep = read(out * ".report.txt", String)
        m = match(r"vsb_rect_shots=(\d+) pixel_row_runs=(\d+)", rep)
        tot += parse(Int, m[1]); runs += parse(Int, m[2])
    end
    return tot, runs
end

# ---- main ---------------------------------------------------------------------------------------------
function main(args)
    o = parse_cli(args)
    out = o["out"]; mkpath(out); large = joinpath(dirname(out), "large"); mkpath(large)
    t0 = time()
    log = IOBuffer()
    say(s...) = (println(s...); println(log, s...))
    R = EW.read_rects(o["rects"])
    f = R.dbu_um * 1000 * 4
    say(@sprintf("design: %d disjoint met1 rectangles, die %.1f x %.1f um (wafer) = %.2f x %.2f mm at 4x", length(R.x0),
                 (R.bbox[3] - R.bbox[1]) * R.dbu_um, (R.bbox[4] - R.bbox[2]) * R.dbu_um, (R.bbox[3] - R.bbox[1]) * f * 1e-6, (R.bbox[4] - R.bbox[2]) * f * 1e-6))
    b = 2560.0
    dm = EW.die_maps(R, b)
    say(@sprintf("die maps: %d x %d bins of %.2f um, mean density %.4f, vertical edge %.3f m, rects %d", size(dm.dens)..., b / 1000,
                 mean(dm.dens), sum(dm.vedge) * 1e-9, sum(dm.count)))
    # ---- plate ----
    pl = EW.Plate()
    dies, nx, ny, (qx0, qy0, qw, qh) = EW.step_dies(pl, dm.W_nm * 1e-6, dm.H_nm * 1e-6)
    qa = ((pl.size_mm - pl.qa_w_mm) / 2, (pl.size_mm - pl.qa_h_mm) / 2, pl.qa_w_mm, pl.qa_h_mm)
    say(@sprintf("plate: 6025 (%.1f mm, %.2f mm thick), quality area %.0f x %.0f mm; %d x %d = %d dies (scribe 0.32 mm), array %.2f x %.2f mm",
                 pl.size_mm, pl.thick_mm, pl.qa_w_mm, pl.qa_h_mm, nx, ny, length(dies), qw, qh))
    pm = (dens = EW.pool_sum(dm.dens, 8) ./ 64,)          # 20.48 um bins (die level: the plate is copies of the die)
    frame_um = 81.92
    fm = EW.plate_maps(dm, dies, pl.size_mm, 32)         # frame bins (81.92 um)
    cm = EW.plate_maps(dm, dies, pl.size_mm, 512)        # 1.31 mm bins (fog, thermal)
    say(@sprintf("plate maps: %d^2 at 20.48 um (one die), %d^2 frames of 81.92 um, %d^2 at 1.31 mm; plate mean density in the QA %.4f",
                 size(pm.dens, 1), size(fm.dens, 1), size(cm.dens, 1),
                 mean(fm.dens[ceil(Int, qa[1] / 0.08192):floor(Int, (qa[1] + qa[3]) / 0.08192), ceil(Int, qa[2] / 0.08192):floor(Int, (qa[2] + qa[4]) / 0.08192)])))
    # density statistics at several scales
    for (name, mp, bn) in (("2.56 um (die)", dm.dens, 2.56), ("20.48 um (die)", pm.dens, 20.48), ("81.92 um frame", fm.dens, 81.92), ("1.31 mm", cm.dens, 1310.72))
        v = vec(Float64.(mp)); vq = v[v .> 0]
        say(@sprintf("  density %-16s: max %.3f  p99 %.3f  p50(nonzero) %.3f  std(nonzero) %.3f", name, maximum(v), quantile(vq, 0.99), quantile(vq, 0.5), std(vq)))
    end
    write_tsv(joinpath(out, "density_die_frames.tsv"), EW.pool_sum(dm.dens, 32) ./ 1024; header = "die density per 81.92 um frame")
    write_tsv(joinpath(out, "density_plate_1p31mm.tsv"), cm.dens; header = "plate density, 1.31 mm bins, origin plate corner")
    write_tsv(joinpath(out, "density_plate_655um.tsv"), EW.pool_sum(fm.dens, 8) ./ 64; header = "plate density, 0.655 mm bins")
    open(joinpath(large, "density_die_2p56um.f32"), "w") do io; write(io, Float32.(dm.dens)); end
    # ---- columns, frames, write time, data ----
    summary = Dict{String,Any}()
    machines = [EW.preset_mbmw(ncol = o["ncol"]), EW.preset_mbmw(variant = :large, ncol = o["ncol"]),
                EW.preset_mapper(ncol = 1), EW.preset_mapper(variant = :large, ncol = 1)]   # MAPPER-like: one 26 mm column per tool
    rho_qa = sum(dm.dens) * b^2 * length(dies) * 1e-12 / (qa[3] * qa[4])     # pattern share of the QA
    area_cm2 = qa[3] * qa[4] / 100
    say("\nmachines (hypothetical; presets in machine.jl):")
    say(@sprintf("  %-16s %6s %8s %6s %8s %7s %7s %9s %8s %8s %9s %9s %8s %8s", "preset", "keV", "beams", "cols", "field_um", "I_uA",
                 "v_mm/s", "limit", "Gbps", "Gbps_max", "t_h", "tQ_h", "frames", "TB/plate"))
    for m in machines
        W_mm = m.field_um * 1e-3
        g = EW.hex_columns(qa, m.ncol_target)
        sp = EW.stage_speed(m)
        dr = EW.data_rate_used(m, sp.v)
        if m.field_um < 1000
            nfx, nfy, owner = EW.assign_frames(g, qa, W_mm)
            # per column: frames per stripe (stripe = frame row inside the column's cell)
            tcol = zeros(length(g.ij))
            for c in eachindex(g.ij)
                fps = Int[]
                for fy in 1:nfy
                    nfr = count(==(c), view(owner, :, fy))
                    nfr > 0 && push!(fps, nfr)
                end
                tcol[c] = EW.column_time_s(m, fps, sp.v)
            end
            nfr = nfx * nfy
            tplate = maximum(tcol)
            cover_ok = all(>(0), owner)
        else
            # MAPPER-like: the column field is a 26 mm wide stripe; stripes across each column cell
            # stripes of height W across the column's cell (clipped to the QA), array length 10 mm run-in
            nst = ceil(Int, min(EW.row_pitch(g.pitch_mm), qa[4]) / W_mm)
            tplate = m.passes * nst * ((min(g.pitch_mm, qa[3]) + 10.0) / sp.v + m.stage_turn_s)
            nfr = ceil(Int, qa[3] / W_mm) * ceil(Int, qa[4] / (W_mm))
            cover_ok = true
        end
        Q = m.dose_uC_cm2 * 1e-6 * area_cm2 * rho_qa                    # C, pattern at nominal dose
        tQ = Q / (length(g.ij) * EW.col_current_uA(m) * 1e-6)
        bits = qa[3] * qa[4] * 1e-6 / (m.pixel_nm * 1e-9)^2 * m.dac_bits * m.passes
        say(@sprintf("  %-16s %6.0f %8d %6d %8.2f %7.3f %7.3f %9s %8.1f %8.1f %9.2f %9.3f %8d %8.1f", m.name, m.energy_keV, m.beams,
                     length(g.ij), m.field_um, EW.col_current_uA(m), sp.v, string(sp.limit), dr.Gbps, m.data_rate_Gbps, tplate / 3600, tQ / 3600,
                     nfr, bits / 8e12))
        summary[m.name] = Dict("energy_keV" => m.energy_keV, "beams" => m.beams, "columns" => length(g.ij), "pitch_mm" => g.pitch_mm,
                               "field_um" => m.field_um, "col_current_uA" => EW.col_current_uA(m), "stage_v_mm_s" => sp.v,
                               "limit" => string(sp.limit), "data_rate_used_Gbps" => dr.Gbps, "pixel_rate_per_s" => dr.pixel_rate,
                               "write_time_h" => tplate / 3600, "charge_bound_h" => tQ / 3600, "frames" => nfr, "raw_TB" => bits / 8e12,
                               "frames_cover_exactly_once" => cover_ok, "charge_C" => Q)
    end
    say(@sprintf("  pattern share of the quality area %.4f, nominal charge %.3f mC (MBMW dose)", rho_qa, 100e-6 * area_cm2 * rho_qa * 1e3))
    # frame-level data and blanking for the base MBMW
    m = machines[1]; sp = EW.stage_speed(m)
    g = EW.hex_columns(qa, m.ncol_target)
    W_mm = m.field_um * 1e-3
    nfx, nfy, owner = EW.assign_frames(g, qa, W_mm)
    fdq = zeros(nfx, nfy); fve = zeros(nfx, nfy); fcnt = zeros(nfx, nfy)
    i0 = round(Int, qa[1] / W_mm); j0 = round(Int, qa[2] / W_mm)
    for j in 1:nfy, i in 1:nfx
        (i0 + i <= size(fm.dens, 1) && j0 + j <= size(fm.dens, 2)) || continue
        fdq[i, j] = fm.dens[i0+i, j0+j]; fve[i, j] = fm.vedge[i0+i, j0+j]; fcnt[i, j] = fm.count[i0+i, j0+j]
    end
    fd = EW.frame_data(m, sp.v)
    rows_per_frame = m.field_um * 1000 / m.pixel_nm
    # run-length data per frame: one run per row plus one per vertical edge crossing (x2 for gray edge pixels)
    rl_bits = (rows_per_frame .+ 2 .* fve ./ m.pixel_nm) .* (m.dac_bits + 14) .* m.passes
    say(@sprintf("\nframes (%s): %d x %d = %d frames of %.2f um, %d columns (pitch %.2f mm); each frame assigned to exactly one column: %s",
                 m.name, nfx, nfy, nfx * nfy, m.field_um, length(g.ij), g.pitch_mm, all(>(0), owner)))
    say(@sprintf("  per frame: %.3g pixels, raw %.3g bit (%d bit x %d passes), frame time %.1f ms, raw rate %.1f Gb/s per column",
                 fd.pixels, fd.bits, m.dac_bits, m.passes, fd.t_s * 1e3, fd.bits / fd.t_s / 1e9))
    say(@sprintf("  run-length coded: mean %.3g bit/frame (x%.0f compression), max %.3g bit/frame -> peak %.2f Gb/s",
                 mean(rl_bits), fd.bits / mean(rl_bits), maximum(rl_bits), maximum(rl_bits) / fd.t_s / 1e9))
    on = fdq ./ max(maximum(fdq), 1e-9)
    say(@sprintf("  blanking: beam-on fraction mean %.3f max %.3f; on/off toggles per frame and pass mean %.3g max %.3g (vertical edge length / pixel)",
                 mean(fdq), maximum(fdq), mean(fve) / m.pixel_nm, maximum(fve) / m.pixel_nm))
    # blanking schedule (large CSV) and per-column summary
    open(joinpath(large, "blanking_schedule_mbmw.csv"), "w") do io
        println(io, "column,stripe,frame_in_stripe,fx,fy,pass,t_start_s,t_dur_s,density,raw_bits,rl_bits")
        for c in eachindex(g.ij)
            t = 0.0
            for fy in 1:nfy
                fxs = [fx for fx in 1:nfx if owner[fx, fy] == c]
                isempty(fxs) && continue
                for pk in 1:m.passes
                    order = isodd(pk) ? fxs : reverse(fxs)
                    for (k, fx) in enumerate(order)
                        @printf(io, "%d,%d,%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4g,%.4g\n", c, fy, k, fx, fy, pk, t, fd.t_s / m.passes,
                                fdq[fx, fy], fd.bits / m.passes, rl_bits[fx, fy] / m.passes)
                        t += fd.t_s / m.passes
                    end
                    t += m.stage_turn_s
                end
            end
        end
    end
    # ---- representative frames ----
    frames, fdd = select_frames(R, dm, 32)
    n = 640; p = 10.0
    ft = Dict{String,Any}()
    for (name, fr) in frames
        wx, wy = window_in_frame(R, fr.ox, fr.oy, 81920.0, n, p; edge = name == "edge")
        T = EW.coverage(R, fr.ox, fr.oy, 512, 512, 160.0)
        ft[name] = Dict("frame_ox_nm" => fr.ox, "frame_oy_nm" => fr.oy, "frame_um" => 81.92, "density" => mean(T),
                        "window_ox_nm" => wx, "window_oy_nm" => wy, "window_px" => n, "pixel_nm" => p)
    end
    open(joinpath(out, "frames.toml"), "w") do io
        println(io, "# representative frames (die-local mask-level nm; the die lower-left is the origin)")
        TOML.print(io, ft; sorted = true)
    end
    say("\nrepresentative frames (mask level, die origin):")
    for k in sort(collect(keys(ft)))
        v = ft[k]
        say(@sprintf("  %-9s frame (%.1f, %.1f) um  density %.4f  window (%.2f, %.2f) um", k, v["frame_ox_nm"] / 1000, v["frame_oy_nm"] / 1000,
                     v["density"], v["window_ox_nm"] / 1000, v["window_oy_nm"] / 1000))
    end
    # ---- VSB ----
    if o["vsb"] && isfile(o["writer"])
        say("\nVSB comparison (db_multibeam_writer fracture=circle: vsb_rect_shots of the 10 nm bitmap, frame in 2x2 quadrants):")
        vdir = mktempdir()
        ratios = Float64[]
        vs = Dict{String,Any}()
        for k in sort(collect(keys(ft)))
            v = ft[k]
            shots, runs = vsb_count(R, o["writer"], v["frame_ox_nm"], v["frame_oy_nm"], 81920.0, vdir)
            # union slabs touching the frame (KLayout-style h-trapezoid count) for the extrapolation
            nsl = length(EW.query(R, R.bbox[1] + floor(Int64, v["frame_ox_nm"] / f), R.bbox[2] + floor(Int64, v["frame_oy_nm"] / f),
                                  R.bbox[1] + ceil(Int64, (v["frame_ox_nm"] + 81920) / f), R.bbox[2] + ceil(Int64, (v["frame_oy_nm"] + 81920) / f)))
            tv = EW.vsb_time_s(shots)
            say(@sprintf("  %-9s VSB shots %8d (slabs %8d)  VSB write %.3f s/frame  multibeam frame %.3f s (pattern independent)",
                         k, shots, nsl, tv, fd.t_s))
            nsl > 0 && push!(ratios, shots / nsl)
            vs[k] = Dict("vsb_shots" => shots, "row_runs" => runs, "slabs" => nsl, "vsb_s" => tv)
        end
        r = mean(ratios)
        tot_slabs = sum(fm.count)                      # rectangle (slab) count of the whole plate, by centre
        # maximum VSB shot 2 um x 2 um at the mask: long rails and pads take several shots
        smax = 2000.0
        die_shots = sum(ceil((R.x1[q] - R.x0[q]) * f / smax) * ceil((R.y1[q] - R.y0[q]) * f / smax) for q in eachindex(R.x0))
        shots_plate = r * die_shots * length(dies)
        tv = EW.vsb_time_s(shots_plate)
        tmb = summary[m.name]["write_time_h"] * 3600
        cross = tmb / EW.vsb_time_s(1.0)
        say(@sprintf("  plate: %.3g union slabs; %.3g shots with a 2 um maximum shot x %.3f (writer shots/slab) = %.3g VSB shots", tot_slabs,
                     die_shots * length(dies), r, shots_plate))
        say(@sprintf("  VSB time %.2f h per pass (%.0f ns settle + %.0f ns exposure per shot: 800 A/cm2, 100 uC/cm2), %.2f h at 2 passes; shot-rate only (no stage, subfield or calibration overhead)",
                     tv / 3600, 50.0, 100e-6 / 800 * 1e9, 2tv / 3600))
        say(@sprintf("  multibeam %s plate: %.2f h on %d columns (%.1f h on one column), independent of the shot count; VSB breaks even at %.2g shots (16 columns) / %.2g shots (one column)",
                     m.name, summary[m.name]["write_time_h"], summary[m.name]["columns"], summary[m.name]["write_time_h"] * summary[m.name]["columns"],
                     cross, cross * summary[m.name]["columns"]))
        summary["vsb"] = Dict("frames" => vs, "shots_per_slab" => r, "plate_shots" => shots_plate, "plate_time_h" => tv / 3600,
                              "breakeven_shots_16col" => cross, "breakeven_shots_1col" => cross * summary[m.name]["columns"])
    end
    # ---- fog ----
    for mm in (machines[1], machines[3])
        sig = mm.fog_sigma_mm / 1.31072
        fog = EW.map_blur(Float64.(cm.dens), sig)
        say(@sprintf("column fog %s: eta_fog %.3f sigma %.1f mm -> fog exposure (fraction of a large pad) mean %.4f max %.4f, range over the QA %.4f",
                     mm.name, mm.fog_eta, mm.fog_sigma_mm, mm.fog_eta * mean(fog[cm.dens .> 0]), mm.fog_eta * maximum(fog),
                     mm.fog_eta * (maximum(fog) - minimum(fog[cm.dens .> 0]))))
        summary["fog_" * mm.name] = Dict("eta" => mm.fog_eta, "sigma_mm" => mm.fog_sigma_mm, "max" => mm.fog_eta * maximum(fog))
        mm === machines[1] && write_tsv(joinpath(out, "fog_plate_1p31mm.tsv"), mm.fog_eta .* fog; header = "fog exposure, fraction of a large pad")
    end
    # ---- thermal ----
    if o["thermal"]
        thermal_stage!(say, summary, out, large, R, dm, cm, fm, fdq, owner, g, qa, pl, machines)
    end
    open(joinpath(out, "summary.toml"), "w") do io; TOML.print(io, summary; sorted = true); end
    say(@sprintf("\nrun_plate runtime %.1f s", time() - t0))
    write(joinpath(out, "summary.txt"), String(take!(log)))
    return 0
end

function thermal_stage!(say, summary, out, large, R, dm, cm, fm, fdq, owner, g, qa, pl, machines)
    say("\nthermal:")
    th = Dict{String,Any}()
    for (mi, m) in enumerate((machines[1], machines[3]))
        sp = EW.stage_speed(m)
        W = m.field_um * 1e-6
        v = sp.v * 1e-3
        Ifull = m.dose_uC_cm2 * 1e-2 / m.passes * W * v                 # A at 100 % density
        if m.field_um > 1000
            Ifull = m.dose_uC_cm2 * 1e-2 / m.passes * W * v
        end
        for sub in (EW.substrate_ltem(), EW.substrate_quartz())
            # absorbed power and depth profile from the MC of the matching blank (EUV on LTEM, Cr on quartz)
            st = sub.name == "fused silica" ? EW.cr_stack(resist_nm = m.resist_nm) : EW.euv_stack(resist_nm = m.resist_nm)
            mc = EW.run_mc(st, m.energy_keV, m.energy_keV > 10 ? 20000 : 40000; seed = 11)
            bs = EW.bse_stats(mc); layers = EW.depth_layers(mc)
            P1 = m.energy_keV * 1e3 * Ifull * bs.absorbed
            if m.field_um < 1000
                ftm = EW.field_temperature(P1, sub, v, W; layers = layers)
                open(joinpath(out, "field_T_$(sub.name == "fused silica" ? "quartz" : "ltem")_$(m.name).tsv"), "w") do io
                    println(io, "# steady field temperature (K) at 100 % density, surface, column frame; rows x (m), columns y (m); first row/col = coordinates")
                    println(io, "nan ", join((@sprintf("%.4g", y) for y in ftm.ys), ' '))
                    for (ix, x) in enumerate(ftm.xs)
                        println(io, @sprintf("%.4g ", x), join((@sprintf("%.4g", ftm.T[ix, jy]) for jy in eachindex(ftm.ys)), ' '))
                    end
                end
                fdp = EW.field_displacement(P1, sub, W; layers = layers)
                Tmax, Tf, ur = ftm.Tmax, ftm.Tfield, fdp.range_x
            else
                # MAPPER-like: 26.5 mm x 10 mm array footprint (assumed), high Peclet: 1-D penetration
                L = 10e-3; q = P1 / (W * L); t = L / v
                Tmax = 2q * sqrt(EW.diffusivity(sub) * t / pi) / sub.k; Tf = 0.66Tmax
                ur = (1 + sub.nu) * sub.cte * Tmax * sqrt(4EW.diffusivity(sub) * t)
            end
            key = m.name * "/" * sub.name
            ld = [EW.diffusion_length(sub, t) for t in (m.pixel_nm * 1e-9 / v, W / v, 0.1, 10.0, 3600.0)]
            say(@sprintf("  %-15s %-16s I(100%%) %.1f nA  P_abs %.2f mW (eta_E %.3f)  dT max %.2f K  field mean %.2f K  in-field placement range %.3f nm",
                         m.name, sub.name, Ifull * 1e9, P1 * 1e3, bs.etaE, Tmax, Tf, ur * 1e9))
            say(@sprintf("      diffusion length: pixel dwell %.2g um, frame dwell %.0f um, 0.1 s %.0f um, 10 s %.2f mm, 1 h %.1f mm",
                         ld[1] * 1e6, ld[2] * 1e6, ld[3] * 1e6, ld[4] * 1e3, ld[5] * 1e3))
            th[key] = Dict("I_full_nA" => Ifull * 1e9, "stack" => st.name, "P_abs_mW" => P1 * 1e3, "etaE" => bs.etaE, "dTmax_K" => Tmax, "dTfield_K" => Tf,
                           "infield_placement_nm" => ur * 1e9, "per_density" => true)
        end
    end
    # verdict: resist heating vs CD budget, placement vs 1 nm 3 sigma
    m = machines[1]
    s_T = 0.003            # assumed CAR sensitivity drift, fraction of dose per K
    dcd_ddose = 2 * 0.475  # nm CD per % dose (both edges): run_pec PV band 4.5-4.9 nm per edge for +-5 % dose on the met1 frames
    dCDdT = dcd_ddose * 100 * s_T
    k = m.name * "/LTEM (ULE-type)"
    Tf = th[k]["dTfield_K"]
    rho_max = maximum(fm.dens); rho_p99 = quantile(vec(fm.dens[fm.dens .> 0]), 0.99)
    say(@sprintf("  resist heating: assumed sensitivity %.1f %%/K -> dCD/dT = %.2f nm/K (dose latitude %.2f nm/%% CD)", 100s_T, dCDdT, dcd_ddose))
    say(@sprintf("  field-mean dT at the densest frame (density %.3f): %.2f K (absolute shift %.2f nm, absorbed by the dose-to-size calibration); frame-to-frame (p99 %.3f vs mean) %.2f nm",
                 rho_max, Tf * rho_max, Tf * rho_max * dCDdT, rho_p99, Tf * (rho_p99 - mean(fm.dens[fm.dens .> 0])) * dCDdT))
    # plate transient with all columns, LTEM and quartz
    sp = EW.stage_speed(m); v = sp.v
    Wmm = m.field_um * 1e-3; P = g.pitch_mm; Py = EW.row_pitch(P)
    nst = ceil(Int, Py / Wmm)
    tstripe = m.passes * (P / v + m.stage_turn_s)
    ttot = nst * tstripe
    cells = [(c[1] - P / 2, c[2] - Py / 2) for c in g.centers]
    Pfull = th[m.name*"/LTEM (ULE-type)"]["P_abs_mW"] * 1e-3
    Pfull_q = th[m.name*"/fused silica"]["P_abs_mW"] * 1e-3
    cmd = Float64.(cm.dens)
    function dens_at(x, y)
        i = clamp(floor(Int, x / 1.31072) + 1, 1, size(cmd, 1)); j = clamp(floor(Int, y / 1.31072) + 1, 1, size(cmd, 2))
        return cmd[i, j]
    end
    function traj(c, t)
        s = floor(Int, t / tstripe); s >= nst && return (0.0, 0.0, false)
        tau = t - s * tstripe
        tp = P / v + m.stage_turn_s
        kk = floor(Int, tau / tp); tt = tau - kk * tp
        tt > P / v && return (0.0, 0.0, false)
        x = isodd(kk) ? cells[c][1] + P - v * tt : cells[c][1] + v * tt
        y = cells[c][2] + (s + 0.5) * Wmm
        inqa = qa[1] <= x <= qa[1] + qa[3] && qa[2] <= y <= qa[2] + qa[4]
        return (x, y, inqa)
    end
    for (sub, tag) in ((EW.substrate_ltem(), "ltem"), (EW.substrate_quartz(), "quartz"))
        Pf = tag == "ltem" ? Pfull : Pfull_q
        power(x, y) = Pf * dens_at(x, y)
        t1 = time()
        r = EW.plate_transient(sub, pl, length(g.ij), traj, power; dx_mm = 1.0, t_end = ttot, sample_dt = 20.0,
                               snapshots = [ttot / 4, ttot / 2, ttot])
        pr = EW.placement_residual(r.samples)
        pa = EW.placement_residual(r.samples; affine = true)
        Tw = [s.T for s in r.samples]
        say(@sprintf("  plate transient %-6s (%d columns, %.2f h, dx 1 mm, dt %.2f s): energy in %.1f J, radiated %.1f J, stored %.1f J; dT at the writing point mean %.4f max %.4f K; final max %.4f K",
                     tag, length(g.ij), ttot / 3600, r.dt, r.Ein, r.Elost, r.Estored, mean(Tw), maximum(Tw), maximum(r.T)))
        say(@sprintf("      placement at write time: raw 3s %.3f nm; after translation+rotation+magnification 3s %.3f nm; after affine %.3f nm (%d samples, %.0f s)",
                     pr.raw3s, pr.res3s, pa.res3s, length(r.samples), time() - t1))
        th["plate_"*tag] = Dict("dT_write_mean_K" => mean(Tw), "dT_write_max_K" => maximum(Tw), "placement_raw3s_nm" => pr.raw3s,
                                "placement_sim3s_nm" => pr.res3s, "placement_affine3s_nm" => pa.res3s, "E_in_J" => r.Ein)
        write_tsv(joinpath(out, "thermal_plate_$(tag)_end.tsv"), r.T; header = "plate dT (K) at the end of the write, 1 mm grid")
        for (ts, Ts) in r.snaps
            write_tsv(joinpath(large, @sprintf("thermal_plate_%s_t%05.0f.tsv", tag, ts)), Ts)
        end
        open(joinpath(out, "placement_samples_$tag.tsv"), "w") do io
            println(io, "# t_s col x_mm y_mm ux_nm uy_nm dT_K")
            for s in r.samples; @printf(io, "%.1f %d %.3f %.3f %.5f %.5f %.5f\n", s.t, s.col, s.x, s.y, s.ux, s.uy, s.T); end
        end
        if tag == "ltem"
            # crosstalk: one column alone (the most central) vs all
            cc = argmin([hypot(c[1] - pl.size_mm / 2, c[2] - pl.size_mm / 2) for c in g.centers])
            traj1(c, t) = traj(cc, t)
            r1 = EW.plate_transient(sub, pl, 1, traj1, power; dx_mm = 1.0, t_end = ttot, sample_dt = 20.0)
            Tall = [s.T for s in r.samples if s.col == cc]; Tone = [s.T for s in r1.samples]
            nn = min(length(Tall), length(Tone))
            say(@sprintf("      crosstalk at column %d: own heating %.4f K mean; the other 15 columns add %.4f K mean / %.4f K max (global plate heating; direct neighbour field at one pitch, steady point source: %.4f K)",
                         cc, mean(Tone[1:nn]), mean(Tall[1:nn] .- Tone[1:nn]), maximum(Tall[1:nn] .- Tone[1:nn]),
                         Pfull * mean(cmd[cmd .> 0]) / (2pi * sub.k * P * 1e-3)))
            th["crosstalk_K_mean"] = mean(Tall[1:nn] .- Tone[1:nn])
        end
    end
    # throttle schedule: dT per frame, shared stage vs disable-and-revisit, for limits that bind
    ncol = length(g.ij)
    order = [Tuple{Int,Int}[] for _ in 1:ncol]
    nfx, nfy = size(owner)
    for fy in 1:nfy, fx in 1:nfx
        owner[fx, fy] > 0 && push!(order[owner[fx, fy]], (fx, fy))
    end
    nk = maximum(length.(order))
    # field temperature follows the density over ~ the diffusion length of a frame dwell: use the
    # mean of the frame and its two stripe neighbours
    dTf(fx, fy) = Tf * mean(fdq[clamp(fx + d, 1, nfx), fy] for d in -1:1)
    dT = zeros(ncol, nk)
    for c in 1:ncol, (k, (fx, fy)) in enumerate(order[c])
        dT[c, k] = dTf(fx, fy)
    end
    # The uniform part of the heating is absorbed by the dose-to-size calibration; what moves CDs is
    # the frame-to-frame (and within-frame) variation of dT about the calibration temperature dT_ref.
    pat = [(c, kq) for c in 1:ncol for kq in 1:length(order[c]) if fdq[order[c][kq]...] > 0.05]
    dTref = median([dT[c, kq] for (c, kq) in pat])
    dev = [dT[c, kq] - dTref for (c, kq) in pat]
    say(@sprintf("  frame dT (field mean, LTEM, %s): mean %.2f K  p99 %.2f K  max %.2f K; calibration reference (median of patterned frames) %.2f K",
                 m.name, mean(dT[dT .> 0]), quantile(vec(dT[dT .> 0]), 0.99), maximum(dT), dTref))
    say(@sprintf("  CD error from heating about the reference, no correction: rms %.3f nm, p99 %.3f nm, hottest frame %+.3f nm, coldest patterned frame %+.3f nm",
                 dCDdT * sqrt(mean(abs2, dev)), dCDdT * quantile(abs.(dev), 0.99), dCDdT * maximum(dev), dCDdT * minimum(dev)))
    say(@sprintf("  with a predictive per-frame dose correction (dT known from the frame density map; 80 %% effective assumed): p99 %.3f nm, max %.3f nm",
                 0.2dCDdT * quantile(abs.(dev), 0.99), 0.2dCDdT * maximum(abs.(dev))))
    budget = 0.5
    sched = Dict{String,Any}()
    gI = sp.vI / sp.v
    dTcold = minimum(dT[c, kq] for (c, kq) in pat)
    scen = (("nominal, no dose correction", 1.0, dCDdT, :median), ("nominal, 80 % dose correction", 1.0, 0.2dCDdT, :median),
            ("stage at the current limit (x$(round(gI, digits = 2)) power), 80 % correction", gI, 0.2dCDdT, :median),
            ("same, band-limited (reference set by the coldest patterned frame)", gI, 0.2dCDdT, :band))
    for (name, gain, c, mode) in scen
        # hottest allowed dT (throttling can only cool): median reference, or a band of +-budget
        # whose lower end is the coldest patterned frame (every patterned frame inside the budget)
        lim = mode === :median ? dTref * gain + budget / c : dTcold * gain + 2budget / c
        ts = EW.throttle_schedule(dT .* gain, lim)
        cold = mode === :median ? count(<(-budget / c), dev .* gain) : 0
        resmax = c * gain * maximum(abs.(dev))
        say(@sprintf("  throttle, %-62s: dT_lim %.2f K, frames throttled %d of %d, extra write time shared-stage %.1f %% / disable-and-revisit %.1f %%; max |CD error| before throttling %.2f nm, frames too cold to fix by throttling %d",
                     name, lim, ts.disabled, count(>(0), dT), 100ts.extra_shared, 100ts.extra_revisit, resmax, cold))
        sched[name] = Dict("dT_limit_K" => lim, "throttled" => ts.disabled, "extra_shared" => ts.extra_shared, "extra_revisit" => ts.extra_revisit,
                           "too_cold" => cold, "power_gain" => gain, "cd_err_max_nm" => resmax)
        if mode === :band
            F = ones(nfx, nfy)
            for cc in 1:ncol, (kq, (fx, fy)) in enumerate(order[cc]); F[fx, fy] = ts.factor[cc, kq]; end
            write_tsv(joinpath(out, "throttle_factor_frames_band.tsv"), F; header = "speed factor per frame, stage at the current limit, band-limited schedule")
            open(joinpath(large, "throttle_schedule_mbmw_band.csv"), "w") do io
                println(io, "column,frame_seq,fx,fy,dT_K_at_full_speed,speed_factor,shared_factor")
                for cc in 1:ncol, (kq, (fx, fy)) in enumerate(order[cc])
                    @printf(io, "%d,%d,%d,%d,%.3f,%.4f,%.4f\n", cc, kq, fx, fy, gain * dT[cc, kq], ts.factor[cc, kq], ts.shared[kq])
                end
            end
        end
        if name == scen[1][1]
            open(joinpath(large, "throttle_schedule_mbmw.csv"), "w") do io
                println(io, "column,frame_seq,fx,fy,dT_K,speed_factor,shared_factor")
                for cc in 1:ncol, (kq, (fx, fy)) in enumerate(order[cc])
                    @printf(io, "%d,%d,%d,%d,%.3f,%.4f,%.4f\n", cc, kq, fx, fy, dT[cc, kq], ts.factor[cc, kq], ts.shared[kq])
                end
            end
            F = ones(nfx, nfy)
            for cc in 1:ncol, (kq, (fx, fy)) in enumerate(order[cc]); F[fx, fy] = ts.factor[cc, kq]; end
            write_tsv(joinpath(out, "throttle_factor_frames.tsv"), F; header = "speed factor per frame (1 = full speed), 0.5 nm CD budget, no dose correction")
            write_tsv(joinpath(out, "frame_dT_K.tsv"), [dTf(i, j) for i in 1:nfx, j in 1:nfy]; header = "field-mean dT per frame, K")
        end
    end
    # where would throttling become necessary?  With the 80 % correction the residual of the hottest
    # frame reaches the budget when (dT_max - dT_ref) x 0.2 dCD/dT = budget; dT scales with the
    # delivered current (= dose x area rate) at fixed density.
    lim_cd = budget / (0.2dCDdT)
    Inom = th[m.name*"/LTEM (ULE-type)"]["I_full_nA"]
    gneed = lim_cd / (maximum(dev) + 1e-12)
    rho_need = (dTref + lim_cd) / Tf
    I_need = Inom * gneed
    say(@sprintf("  with the 80 %% correction a throttle is needed only when (dT_frame - dT_ref) > %.1f K: at the nominal %.0f nA per 100 %% density that is a frame density > %.2f (the densest frame is %.2f); at this pattern it is a delivered column current > %.0f nA per 100 %% density (x%.1f, i.e. stage > %.1f mm/s at %d passes; column maximum %.0f nA)",
                 lim_cd, Inom, rho_need, rho_max, I_need, gneed, sp.v * gneed, m.passes, 1000.0))
    q = th[m.name*"/fused silica"]["infield_placement_nm"]
    say(@sprintf("  placement: in-field thermal distortion %.3f nm (LTEM) / %.3f nm (fused silica) per 100 %% density at %.0f nA; fused silica reaches 1 nm at %.0f nA",
                 th[k]["infield_placement_nm"], q, th[k]["I_full_nA"], th[k]["I_full_nA"] / q))
    th["throttle"] = sched
    th["dCD_dT_nm_per_K"] = dCDdT
    th["sensitivity_per_K"] = s_T
    th["I_need_nA"] = I_need; th["dT_ref_K"] = dTref; th["cd_heat_p99_nm"] = dCDdT * quantile(abs.(dev), 0.99)
    th["cd_heat_max_nm"] = dCDdT * maximum(abs.(dev))
    th["rho_need"] = rho_need
    summary["thermal"] = th
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
