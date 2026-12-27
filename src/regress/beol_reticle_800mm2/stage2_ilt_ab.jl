# stage2_ilt_ab.jl - Coordinated MAGPARSER + OmniOpt MINSPM QUBO ILT/OPC A/B Benchmark
#
# Usage:
#   1) Export exact 360x360 nm IMEC P24 tight-pitch BEOL crop to DXF (for Stage 1 MAGPARSER):
#      julia --project=~/omniopt_litho stage2_ilt_ab.jl --export-target OUT_DIR [SRC_DIR]
#   2) Run Head-to-Head A/B on GB10 GPU (always invoke via ~/omniopt_litho/gq2.sh!):
#      ~/omniopt_litho/gq2.sh stage2_ilt_ab.jl --run-ab OUT_DIR PREBIAS_LOOPS.txt [SRC_DIR] [gpu]
#
# Compares on real IMEC P24 tight-pitch BEOL (24 nm pitch / 12 nm CD, dx = 0.5 nm, 720x720 px):
#   (A) target                    : Raw uncompensated target
#   (B) magparser_c2_prebias      : Stage 1 MAGPARSER classical morphology + C2 curvilinear pre-bias (0 GPU s!)
#   (C) minspm_from_raw           : OmniOpt MINSPM QUBO ILT/OPC + SRAF + BridgeGuard from raw target
#   (D) minspm_from_magparser_c2  : OmniOpt MINSPM QUBO ILT/OPC + SRAF + BridgeGuard warm-started from MAGPARSER C2 seed
# Exports the winning curvilinear mask as solved_ilt.bits, solved_ilt_wafer.dxf, and solved_ilt_4x.dxf (4x mask scale).
using OmniOpt, Printf, DelimitedFiles
const Li = OmniOpt.Litho
const USE_GPU_CLI = ("gpu" in ARGS)
if USE_GPU_CLI
    using CUDA
end

_log(fmt, args...) = (print(Printf.format(Printf.Format(fmt), args...)); flush(stdout))
envf(k, d) = parse(Float64, get(ENV, k, string(d)))
envi(k, d) = parse(Int, get(ENV, k, string(d)))
readkv(path) = Dict(String(split(l)[1]) => v for l in eachline(path) if length(split(l)) >= 2 for v in (tryparse(Float64, split(l)[2]),) if v !== nothing)
savebits(path, b) = (b = BitArray(Array(b) .> 0.5); open(io -> write(io, UInt32(size(b, 1)), UInt32(size(b, 2)), b.chunks), path, "w"))
reclaim() = (GC.gc(); isdefined(Main, :CUDA) && Main.CUDA.reclaim())

function load_imec_crop(src_dir::AbstractString; w::Float64 = 360.0)
    kv = readkv(joinpath(src_dir, "design.txt"))
    cd = kv["cd_nm"]
    arcs = Li.read_dxf(joinpath(src_dir, "design.dxf"))[1][2]
    full = Li.CurviLayout("imec_p24", kv["width_nm"], kv["height_nm"], [Li.flatten_arcs(a; tol = 0.02) for a in arcs])
    x0, y0 = round((full.width - w) / 2), round((full.height - w) / 2)
    lay = Li.window(full, x0, y0, w, w)
    return lay, cd, w
end

# Read flattened loops exported by db_dxf2oas --loops OUT.txt (coordinates in dbu, scaled by dbu_nm to nm)
function read_loops_txt(path::AbstractString, dbu_nm::Float64)
    loops = Vector{Tuple{Float64,Float64}}[]
    lines = readlines(path)
    i = 1
    while i <= length(lines)
        ln = strip(lines[i]); i += 1
        if startswith(ln, "LOOP ")
            toks = split(ln)
            n = parse(Int, toks[end])
            pts = Vector{Tuple{Float64,Float64}}(undef, n)
            for k in 1:n
                xy = split(strip(lines[i])); i += 1
                pts[k] = (parse(Float64, xy[1]) * dbu_nm, parse(Float64, xy[2]) * dbu_nm)
            end
            length(pts) >= 3 && push!(loops, pts)
        end
    end
    return loops
end

# Rasterize arbitrary curvilinear polygon loops onto an (n1 x n2) pixel grid at pixel size dx (nm)
function rasterize_loops_to_bitmatrix(loops, n1::Int, n2::Int, dx::Float64)
    # Use OmniOpt's own exact cover_loops when available, else scanline even-odd
    M = falses(n1, n2)
    for j in 1:n2
        yc = (j - 0.5) * dx
        xs = Float64[]
        for poly in loops
            m = length(poly)
            @inbounds for k in 1:m
                kn = k == m ? 1 : k + 1
                x1, y1 = poly[k]; x2, y2 = poly[kn]
                if (y1 <= yc) != (y2 <= yc)
                    push!(xs, x1 + (yc - y1) * (x2 - x1) / (y2 - y1))
                end
            end
        end
        sort!(xs)
        for k in 1:2:length(xs)-1
            a, b = xs[k], xs[k+1]
            i0 = max(1, floor(Int, a / dx) + 1)
            i1 = min(n1, ceil(Int, b / dx))
            for i in i0:i1
                xc = (i - 0.5) * dx
                (a <= xc <= b) && (M[i, j] = !M[i, j])
            end
        end
    end
    return BitMatrix(M)
end

function build_edge_loss(L, T, loops, keep, Jx, dx; ew_outer = 0.25)
    cw = [begin
        z = abs(L.foci[L.cfocus[c]]); d = L.dose[c]
        (0.95 - 1e-9 <= d <= 1.05 + 1e-9) ? (z > 20.0 + 1e-9 ? ew_outer : 1.0) : 0.0
    end for c in eachindex(L.cnames)]
    cnom = something(findfirst(c -> L.foci[L.cfocus[c]] == 0.0 && isapprox(L.dose[c], 1.0; atol = 1e-6), eachindex(L.cnames)), 1)
    E0 = Li.edge_loss(L, loops, keep; λ = 1.0, logit = true, corner_weights = cw)
    st0 = Li.objective(L, Li._ondev(L, Float64.(T)), Jx; grad = false)[4]
    sl = sort(Li.edge_terms(E0, Float64.(Array(st0.Re[cnom])), dx; grad = false)[4])
    s_req = 0.8 * sl[cld(length(sl), 2)]
    E1 = Li.edge_loss(L, loops, keep; λ = 1.0, s_req, μ = 1.0, logit = true, corner_weights = cw)
    t1 = Li.objective(L, Li._ondev(L, Float64.(T)), Jx; grad = false, edge = E1)[4].terms
    λe = 10.0 * (sum(values(t1)) - t1[:edge]) / max(t1[:edge], 1e-9)
    Li.edge_loss(L, loops, keep; λ = λe, s_req, μ = 1.0, logit = true, corner_weights = cw)
end

function evaluate_mask(name, m::BitMatrix, L, Jx, Lnom, Jnom, T, loops, keep, dx, cd, r, s_same, border;
                       dose_safety = 1.05, dev = identity)
    sc = Li.litho_scorecard(L, m, loops, keep; J = Jx, La = Lnom, Ja = Jnom, cd, dx, r, s_same, border, T, dev)
    mf_bin = Li.meef(Lnom, Float64.(m), Jnom, loops, keep; δ = nothing)
    mf_sub = Li.meef(Lnom, Float64.(m), Jnom, loops, keep; δ = 0.5dx, logit = true)
    sp = Li.sraf_properties(L, Jx, m, T, dx; r, s_same, dose_safety)
    pw5 = Li.process_window(L, Li._ondev(L, Float64.(m)), loops, keep; J = Jx, tol = 1.0, el = 0.05)
    inner = [border <= (i - 0.5) * dx <= size(T, 1) * dx - border && border <= (j - 0.5) * dx <= size(T, 2) * dx - border
             for i in axes(T, 1), j in axes(T, 2)]
    pd = Li.print_defects(L, Jx, m, T; inner, dev)
    vsb_n = length(Li.vsb_fracture(m, dx; tol = 0.5, demag = (4.0, 8.0)))
    (name = name, sc = sc, mf_bin = mf_bin, mf_sub = mf_sub, sp = sp, pw5 = pw5, pd = pd, vsb_shots = vsb_n, mask = m)
end

function run_minspm_ilt(L, Jx, x_seed::BitMatrix, T::BitMatrix, dx, r, s_same, E, bat, border;
                        with_sraf::Bool = true, budget::Real = 45.0, cycles::Int = 2,
                        λ_bend::Real = 20.0, σ_smooth::Real = 1.8, dose_safety::Real = 1.05,
                        β_guard::Real = 0.03, spine_nm::Real = 5.0, dev = identity, label = "ilt")
    t0 = time()
    n1, n2 = size(T)
    cache = Li.mrc_cache(n1, n2, dx; r, s_same)
    x = BitMatrix(Li.mrc_legalize(x_seed, dx; r, s_same, cache))

    in10 = [border - 10 <= (i - 0.5) * dx <= n1 * dx - border + 10 &&
            border - 10 <= (j - 0.5) * dx <= n2 * dx - border + 10 for i in 1:n1, j in 1:n2]
    f0_init = first(Li.objective(L, Li._ondev(L, x), Jx; grad = false, edge = E))
    ℓ0 = 3.0
    Li.bridge_guard!(L, T; λ = β_guard * f0_init / (2 * 15 / dx * ℓ0^2), ℓ0,
                     region = in10, far = 8.0 / dx, spine = round(Int, spine_nm / dx))

    # For raw seed, warm_basin_seed gives SRAF nucleation; for MAGPARSER pre-biased seed, preserve
    # MAGPARSER's pre-biased main features and nucleate SRAFs cleanly around them!
    if with_sraf && (x_seed == T)
        wb = Li.warm_basin_seed(L, Jx, T, dx; r, s_same, edge = E,
                                grey_iters = envi("BENCH_GREY", 4),
                                dose_safety, require_sraf = true, dev, verbose = true)
        x = wb.mask
        _log("  [%s] warm_basin_seed -> %s (%d SRAFs, clean=%s)\n", label, string(wb.name), wb.props.n_sraf, string(wb.props.all_clean))
    end

    group_k = max(8, round(Int, 16 * (n1 * dx / 360.0)^2))
    for c in 1:cycles
        st_c = Li.objective(L, Li._ondev(L, x), Jx; grad = false)[4]
        up = Li.guard_update!(L, st_c.Re; ρ = 0.5)
        _log("  [%s] cycle %d guard_update!: walls=%d spines=%d max_μ=%.3g\n",
             label, c, up.active_walls, up.active_spines, up.max_μ)

        if with_sraf && c == 1
            gs = Li.generate_srafs(L, Jx, x, T, dx; edge = E, r, s_same, group = min(group_k, 24),
                                   rounds = 6, dose_safety, prune = false, dev, verbose = true)
            x = gs.mask
            _log("  [%s] cycle %d generate_srafs -> %d SRAFs (clean=%s)\n", label, c, gs.n, string(gs.props.all_clean))
            reclaim()
        end

        rr = Li.minspm_descent(bat, L, Jx, x, dx; edge = E, r, s_same, wr = 6.0,
                               budget = budget, label = "$(label)_c$c", dev, log = true,
                               curvature = true, tangent = true, aspect = 2.5, λ_bend = λ_bend)
        x = rr.best; reclaim()

        if with_sraf
            pm = Li.prune_and_merge_srafs(L, Jx, x, T, dx; edge = E, r, s_same, dose_safety,
                                          max_ops = 40, dev, verbose = true)
            x = pm.mask
        end
        if c < cycles
            x = BitMatrix(Li.smooth_legal(x, dx; σ = σ_smooth, r, s_same))
        end
    end

    xs = BitMatrix(Li.smooth_legal(x, dx; σ = σ_smooth, r, s_same))
    rr_fin = Li.minspm_descent(bat, L, Jx, xs, dx; edge = E, r, s_same, wr = 6.0,
                               budget = 0.7 * budget, label = "$(label)_fin", dev, log = true,
                               curvature = true, tangent = true, aspect = 2.5, λ_bend = 1.5 * λ_bend)
    xf = rr_fin.best
    if with_sraf
        pmf = Li.prune_and_merge_srafs(L, Jx, xf, T, dx; edge = E, r, s_same, dose_safety,
                                       max_ops = 40, dev, verbose = true)
        xf = pmf.mask
    end
    xf = BitMatrix(Li.mrc_legalize(xf, dx; r, s_same, cache))
    Li.bridge_guard!(L, T; λ = 0)
    Li.image_bias!(L)
    return xf, time() - t0
end

function print_table(io, title, results, runtimes)
    println(io, "\n### ", title, "\n")
    names = [r.name for r in results]
    println(io, "| Metric | ", join(names, " | "), " |")
    println(io, "|---|", repeat("---:|", length(names)))
    row(lbl, fn) = println(io, "| ", lbl, " | ", join([fn(r) for r in results], " | "), " |")
    println(io, "| GPU ILT Runtime (s) | ", join([@sprintf("%.1f", runtimes[r.name]) for r in results], " | "), " |")
    row("EPE rms / p99 / max (nm)", r -> @sprintf("%.3f / %.2f / %.2f", r.sc.epe_rms, r.sc.epe_p99, r.sc.epe_max))
    row("EPE ≤ 1 nm (nom / all PW)", r -> @sprintf("%.1f%% / %.1f%%", 100r.sc.cov_nom, 100r.sc.cov_pw))
    row("PV band (nm)", r -> @sprintf("%.2f", r.sc.pvband))
    row("DOF nom / ±2% / ±5% (nm)", r -> @sprintf("%.1f / %.1f / %.1f", r.sc.DOF, r.sc.DOF_el, r.pw5.DOF_el))
    row("NILS p5 / median", r -> @sprintf("%.2f / %.2f", r.sc.nils_p5, r.sc.nils_med))
    row("MEEF all med / p95 [1-px]", r -> @sprintf("%.2f / %.2f", r.mf_bin.all.median, r.mf_bin.all.p95))
    row("MEEF all med / p95 [logit]", r -> @sprintf("%.2f / %.2f", r.mf_sub.all.median, r.mf_sub.all.p95))
    row("Bridges / Missing / Broken / Extra", r -> @sprintf("%d / %d / %d / %d", r.pd.bridges, r.pd.missing, r.pd.broken, r.pd.extra))
    row("MRC ellipse px (inner / full)", r -> @sprintf("%d / %d", r.sc.mrc_disk, r.sp.mrc_total))
    row("Facing w/s/notch (inner / full)", r -> @sprintf("%d / %d", r.sc.facing, r.sp.facing_total))
    row("Min width x / y (nm)", r -> @sprintf("%.1f / %.1f", r.sc.w_min_x, r.sc.w_min_y))
    row("Min space x / y (nm)", r -> @sprintf("%.1f / %.1f", r.sc.s_min_x, r.sc.s_min_y))
    row("Wiggles / µm (target)", r -> @sprintf("%.1f (%.1f)", r.sc.wiggles, r.sc.wiggles_target))
    row("VSB shots (0.5 nm tol)", r -> @sprintf("%d", r.vsb_shots))
    row("SRAFs count / clean", r -> @sprintf("%d / %s", r.sp.n_sraf, string(r.sp.all_clean)))
end

function main()
    mode = ARGS[1]
    out_dir = ARGS[2]
    mkpath(out_dir)
    if mode == "--export-target"
        src_dir = length(ARGS) >= 3 ? ARGS[3] : joinpath(homedir(), "omniopt_litho", "imec_src")
        lay, cd, w = load_imec_crop(src_dir; w = 360.0)
        # Export exact flattened stadium loops (bulge=0) so straight track edges keep exact 12.000 nm CD
        # without greedy arc-fitting bowing across sparse 2-vertex straight segments.
        arcs_crop = [Li.ArcLoop(Matrix{Float64}(p), zeros(size(p, 2))) for p in lay.loops]
        dxf_out = joinpath(out_dir, "target_crop_360nm.dxf")
        Li.write_dxf(dxf_out, ["M1" => arcs_crop])
        _log("EXPORTED target crop %s: %d loops, %.1fx%.1f nm (CD=%.1f nm, pitch=24 nm)\n",
             dxf_out, length(arcs_crop), w, w, cd)
        return
    end
    mode == "--run-ab" || error("usage: --export-target OUT | --run-ab OUT PREBIAS_LOOPS.txt [SRC_DIR] [gpu]")
    loops_path = ARGS[3]
    src_dir = length(ARGS) >= 4 ? ARGS[4] : joinpath(homedir(), "omniopt_litho", "imec_src")
    use_gpu = USE_GPU_CLI
    dev = use_gpu ? CUDA.CuArray : identity
    if use_gpu
        _log("GPU device: %s\n", CUDA.name(CUDA.device()))
    end

    dx = 0.5; border = 40.0; r = (3.0, 1.5); s_same = (8.0, 4.0); K = 64
    lay, cd, w = load_imec_crop(src_dir; w = 360.0)
    o0 = Li.Optics(); p0 = Li.Process(λ_TV = envf("BENCH_TV", 1.5))
    optics, process = Li.rescale_for_dx(o0, p0, dx; cd_nm = cd)
    J = vec(readdlm(joinpath(src_dir, "e3_source.txt")))
    o4, J4 = Li.refine_source(optics, J; r = 3)
    J4c = envf("BENCH_DOSE_CENTER", 1.0) .* J4

    Tw = Li.target(lay; dx)
    T = BitMatrix(Array(Tw.Z) .> 0.5)
    n1, n2 = size(T)
    _log("Target crop: %.0fx%.0f nm (%dx%d = %.2fM px), %d loops, K=%d FP32, source=%d pts\n",
         w, w, n1, n2, n1 * n2 / 1e6, length(lay.loops), K, length(J4))

    Ls = Li.LithoSetup(Li._blank_target((32, 32), dx); optics = o4, process, precision = Float32)
    loops = [Li.resample(P, 0.5) for P in lay.loops]
    keep = [[border <= P[1, k] <= w - border && border <= P[2, k] <= w - border for k in 1:size(P, 2)] for P in loops]

    t_pw = @elapsed L = Li.process_window_setup(Ls, J4c; target = Tw, focus = (-40.0, -20.0, 0.0, 20.0, 40.0),
                                                dose = (0.95, 1.0, 1.05), K, device = dev, pv_pairs = :auto, precision = Float32)
    Jx = ones(Li.nsource(L)); reclaim()
    Lnom = Li.process_window_setup(Ls, J4c; target = Tw, focus = (0.0,), dose = (1.0,), K, device = dev, precision = Float32)
    Jnom = ones(Li.nsource(Lnom)); reclaim()
    E = build_edge_loss(L, T, loops, keep, Jx, dx)
    _log("PW setup (15 corners, K=%d FP32): %.1f s\n", K, t_pw)

    # Load MAGPARSER Stage 1 pre-biased C2 curvilinear seed (loops in 0.1 nm dbu!)
    pre_loops = read_loops_txt(loops_path, 0.1)
    M_pre_raw = rasterize_loops_to_bitmatrix(pre_loops, n1, n2, dx)
    cache = Li.mrc_cache(n1, n2, dx; r, s_same)
    M_pre = BitMatrix(Li.mrc_legalize(M_pre_raw, dx; r, s_same, cache))
    _log("Loaded MAGPARSER Stage 1 C2 pre-bias seed: %d loops, fill=%.3f (target fill=%.3f)\n",
         length(pre_loops), sum(M_pre) / length(M_pre), sum(T) / length(T))
    savebits(joinpath(out_dir, "magparser_c2_prebias.bits"), M_pre)

    eng = Li.OpticsEngine(L; tol = 1e-2, L1 = ceil(Int, 2 * r[1] / dx), M = 64, cpu_fields = false)
    bat = Li.OpticsBatch(eng; dev, nb = 24, precision = Float32)
    budget = envf("FULLLOOP_BUDGET", 45.0)
    λ_bend = envf("BENCH_BEND", 25.0)

    # Head-to-Head A/B: same MINSPM QUBO budget & parameters!
    m_raw, t_raw = run_minspm_ilt(L, Jx, T, T, dx, r, s_same, E, bat, border;
                                  with_sraf = true, budget, cycles = 2, λ_bend, dev, label = "minspm_raw")
    savebits(joinpath(out_dir, "minspm_from_raw.bits"), m_raw)

    m_pre, t_pre = run_minspm_ilt(L, Jx, M_pre, T, dx, r, s_same, E, bat, border;
                                  with_sraf = true, budget, cycles = 2, λ_bend, dev, label = "minspm_magparser")
    savebits(joinpath(out_dir, "minspm_from_magparser_c2.bits"), m_pre)
    bat = nothing; eng = nothing; reclaim()

    masks = Pair{String,BitMatrix}[
        "target" => T,
        "magparser_c2_prebias" => M_pre,
        "minspm_from_raw" => m_raw,
        "minspm_from_magparser_c2" => m_pre
    ]
    runtimes = Dict("target" => 0.0, "magparser_c2_prebias" => 0.0,
                    "minspm_from_raw" => t_raw, "minspm_from_magparser_c2" => t_pre)

    results = [evaluate_mask(nm, mb, L, Jx, Lnom, Jnom, T, loops, keep, dx, cd, r, s_same, border; dev)
               for (nm, mb) in masks]
    print_table(stdout, "Coordinated Full-Loop A/B: IMEC P24 Tight-Pitch BEOL (24 nm pitch, 12 nm CD)", results, runtimes)
    open(joinpath(out_dir, "ab_scorecard.md"), "w") do io
        print_table(io, "Coordinated Full-Loop A/B: IMEC P24 Tight-Pitch BEOL (24 nm pitch, 12 nm CD)", results, runtimes)
    end

    # Pick best solved mask (prefer minspm_from_magparser_c2 if equal or better) and export 4x mask DXF + bits
    win_res = results[4].sc.epe_rms <= results[3].sc.epe_rms ? results[4] : results[3]
    _log("\nWINNING SOLVED MASK: %s (EPE rms=%.3f nm, p99=%.2f nm, DOF=%.1f nm, MRC=%d)\n",
         win_res.name, win_res.sc.epe_rms, win_res.sc.epe_p99, win_res.sc.DOF, win_res.sp.mrc_total)
    savebits(joinpath(out_dir, "solved_ilt.bits"), win_res.mask)
    # Vectorize curvilinear contour at wafer scale (nm) and 4x EUV mask scale (nm -> 1440 x 1440 nm = 1.44 x 1.44 um!)
    arcs_w = Li.vectorize(win_res.mask, dx; tol = 0.05)
    Li.write_dxf(joinpath(out_dir, "solved_ilt_wafer.dxf"), ["M1" => arcs_w])
    arcs_4x = [Li.scale_arcs(a, 4.0, 4.0) for a in arcs_w]
    Li.write_dxf(joinpath(out_dir, "solved_ilt_4x.dxf"), ["M1" => arcs_4x])
    _log("Exported %d curvilinear loops to solved_ilt_4x.dxf (4x mask scale: %.2f x %.2f um)\n",
         length(arcs_4x), 4.0 * w / 1000.0, 4.0 * w / 1000.0)
end

main()
