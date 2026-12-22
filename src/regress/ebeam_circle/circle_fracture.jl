#!/usr/bin/env julia
# circle_fracture.jl - circular-shot fracturing for the e-beam mask writer (CircleRule / CircleOpt,
# Zhang et al. DAC'24, doi:10.1145/3649329.3655926), compared with rectangular (VSB) fracturing,
# MRC-checked, write-time estimated and verified by the e-beam Monte Carlo (../ebeam_mc/ebeam_mc.jl).
#
# Usage:
#   julia --startup-file=no circle_fracture.jl --target disc|ring|sbend|sraf|li1|all --out DIR [options]
#   julia --startup-file=no circle_fracture.jl --target-tsv bitmap.tsv --out DIR [options]
#       (bitmap.tsv from `db_multibeam_writer ... fracture=circle target_tsv=bitmap.tsv`)
# Options (defaults):
#   --m-nm 48 --rmin-nm 16 --rmax-nm 200 --cover 0.9 --rule largest|paper     CircleRule
#   --alpha 8 --gamma 3 --step 0.1 --step-q 0.02 --iters 200 --polish 60      CircleOpt
#   --addr-nm 1 --combine max|sum|both --init pec|rule --no-mrc-penalty
#   --sigma-beam-nm 10 --eta 0.5 --sigma-long-um 10 --dose-delta 0.05 --blur-delta 0.10 --epe-nm 5
#   --mrc-space-nm 20 --mrc-neck-nm 20 --settle-ns 50 --dose-uC-cm2 100 --J-A-cm2 800
#   --no-mc --e-per-px 400 --no-ablation --writer path/to/db_multibeam_writer
# Writes DIR/<target>/{target.tsv,target.oas,shots_<method>.csv,shots_<method>.oas,report.txt} and
# DIR/results.md.  The forward-scatter sigma of the analytic model is calibrated from the MC point
# spread: sigma_f = sqrt(sigma_beam^2 + sigma_mc^2).
using LinearAlgebra, Printf
isdefined(Main, :CircleFrac) || include(joinpath(@__DIR__, "CircleFrac.jl"))
using .CircleFrac
isdefined(Main, :simulate_shots_cpu) || include(joinpath(@__DIR__, "..", "ebeam_mc", "ebeam_mc.jl"))

Base.@kwdef mutable struct CaseParams
    m_nm::Float64 = 48.0; rmin_nm::Float64 = 16.0; rmax_nm::Float64 = 200.0; cover::Float64 = 0.9
    rule::Symbol = :largest
    sigma_beam_nm::Float64 = 10.0; eta::Float64 = 0.5; sigma_long_um::Float64 = 10.0
    dose_delta::Float64 = 0.05; blur_delta::Float64 = 0.10; epe_nm::Float64 = 5.0
    alpha::Float64 = 8.0; gamma::Float64 = 3.0; step::Float64 = 0.1; step_q::Float64 = 0.02
    iters::Int = 200; polish::Int = 60; addr_nm::Float64 = 1.0
    combines::Vector{Symbol} = [:max, :sum]
    init::Symbol = :pec
    mrc_penalty::Bool = true
    mc::Bool = true; e_per_px::Float64 = 400.0
    ablation::Bool = true
    mrc_space_nm::Float64 = 20.0; mrc_neck_nm::Float64 = 20.0
    settle_ns::Float64 = 50.0; dose_uC_cm2::Float64 = 100.0; J_A_cm2::Float64 = 800.0
    writer::String = ""
end

pxround(x) = round(Int, x, RoundNearestTiesAway)     # = std::llround in db_multibeam_writer

optcfg(P::CaseParams; combine = :max, gamma = P.gamma) =
    OptCfg(alpha = P.alpha, gamma_nm2 = gamma, iters = P.iters, polish = P.polish, lr_xy = P.step,
           lr_r = P.step, lr_q = P.step_q, addr_nm = P.addr_nm, combine = combine,
           mrc_space_nm = P.mrc_penalty ? P.mrc_space_nm : 0.0)

const NA = NaN
row(method, combine, shots, met, mrc, tw; extra...) =
    merge((method = method, combine = combine, shots = shots, L2 = met.L2, PVB = met.PVB,
           epe_viol = met.epe_viol, epe_n = met.epe_n, epe_mean = met.epe_mean, epe_max = met.epe_max,
           mrc_pass = mrc === nothing ? missing : mrc.pass, space_viol = mrc === nothing ? missing : mrc.space_viol,
           neck_viol = mrc === nothing ? missing : mrc.neck_viol, write_us = tw * 1e6,
           mc_L2 = NA, mc_PVB = NA, mc_epe_viol = -1, mc_agree = missing, cpp = missing), (; extra...))

"""
Run every method on one target.  Returns (rows, info).  psf = mc_point_psf() result (shared).
"""
function run_case(name, g::Grid, T::AbstractMatrix{Bool}, P::CaseParams, outdir; psf)
    dir = joinpath(outdir, name); mkpath(dir)
    t0 = time()
    sigf = sqrt(P.sigma_beam_nm^2 + psf.sigma_nm^2)
    m = EModel(g, T; sigf_nm = sigf, sigb_nm = P.sigma_long_um * 1000, eta = P.eta,
               dose_delta = P.dose_delta, blur_delta = P.blur_delta)
    S = epe_samples(T)
    mpx = max(1, pxround(P.m_nm / g.p)); rmin = max(1, pxround(P.rmin_nm / g.p)); rmax = max(rmin, pxround(P.rmax_nm / g.p))
    mrc(cs) = mrc_check([to_nm(g, c) for c in cs]; rmin_nm = P.rmin_nm, space_nm = P.mrc_space_nm, neck_nm = P.mrc_neck_nm)
    tw(n, qsum) = write_time_s(n, qsum; settle_ns = P.settle_ns, dose_uC_cm2 = P.dose_uC_cm2, J_A_cm2 = P.J_A_cm2)
    rows = []
    shotsets = Dict{String,Tuple{Vector{Circle},Symbol}}()

    rects = rect_fracture(T)
    push!(rows, row("rect (VSB)", :none, length(rects), evaluate(m, T, Float64.(T); samples = S, epe_nm = P.epe_nm),
                    nothing, tw(length(rects), length(rects)); row_runs = row_runs(T)))
    if P.init === :pec
        Tp = pixel_pec(m, T)
        rp = rect_fracture(Tp)
        push!(rows, row("rect+PEC (VSB)", :none, length(rp), evaluate(m, T, Float64.(Tp); samples = S, epe_nm = P.epe_nm),
                        nothing, tw(length(rp), length(rp)); row_runs = row_runs(Tp)))
    end
    for rule in (:largest, :paper)
        cr = circle_rule(T; m = mpx, rmin = rmin, rmax = rmax, Icov = P.cover, rule = rule)
        lbl = rule === :largest ? "CircleRule" : "CircleRule (paper)"
        shotsets[lbl] = (cr, :max)
        push!(rows, row(lbl, :max, length(cr), evaluate(m, T, render_exact(g, cr); samples = S, epe_nm = P.epe_nm),
                        mrc(cr), tw(length(cr), length(cr))))
    end
    # CircleOpt stage 1 (Sec. 4.1): pixel pre-correction, then CircleRule on it; or CircleRule on the target
    rule_init = P.rule === :largest ? shotsets["CircleRule"][1] : shotsets["CircleRule (paper)"][1]
    init = P.init === :pec ? circle_rule(pixel_pec(m, T); m = mpx, rmin = rmin, rmax = rmax, Icov = P.cover, rule = P.rule) : rule_init
    function opt_row!(lbl, comb, init; gamma = P.gamma)
        co, hist, info = circle_opt(m, T, init; rmin = rmin, rmax = rmax, cfg = optcfg(P; combine = comb, gamma = gamma))
        shotsets[lbl] = (co, comb)
        qs = sum((c.q for c in co); init = 0.0)
        push!(rows, row(lbl, comb, length(co), evaluate(m, T, render_exact(g, co; combine = comb); samples = S, epe_nm = P.epe_nm),
                        mrc(co), tw(length(co), qs); loss0 = hist[1], loss_end = hist[end], n_init = info.n_init))
    end
    for comb in P.combines
        opt_row!(comb === :max ? "CircleOpt" : "CircleOpt (sum)", comb, init)
    end
    if P.ablation && :max in P.combines
        P.init === :pec && opt_row!("CircleOpt (rule init)", :max, rule_init)
        opt_row!("CircleOpt (gamma=0)", :max, init; gamma = 0.0)
    end
    # ---- Monte Carlo verification of the printed image ----
    if P.mc
        for (k, r) in enumerate(rows)
            r.method in ("CircleRule", "CircleOpt", "CircleOpt (sum)") || continue
            cs, comb = shotsets[r.method]
            v = mc_verify_shots(CircleFrac, g, T, [to_nm(g, c) for c in cs]; combine = comb, sigma_beam_nm = P.sigma_beam_nm,
                                sigma_long_um = P.sigma_long_um, eta = P.eta, dose_delta = P.dose_delta,
                                blur_delta = P.blur_delta, epe_nm = P.epe_nm, e_per_px = P.e_per_px, psf = psf)
            rows[k] = merge(r, (mc_L2 = v.mc.L2, mc_PVB = v.mc.PVB, mc_epe_viol = v.mc.epe_viol, mc_agree = v.agree,
                                mc_contrast = v.quality.contrast, mc_phonon_share = v.quality.phonon_share,
                                mc_photon_share = v.quality.photon_share, mc_electrons = v.stats.nacc))
        end
    end
    # ---- files: target, shots (CSV + OASIS) ----
    write_target_tsv(joinpath(dir, "target.tsv"), g, T)
    toi(v) = round(Int, v)
    write_oasis(joinpath(dir, "target.oas"); layer = 10,
                rects = [(toi(g.ox + (i0 - 1) * g.p), toi(g.oy + (j0 - 1) * g.p), toi((i1 - i0 + 1) * g.p), toi((j1 - j0 + 1) * g.p))
                         for (i0, j0, i1, j1) in rects])
    for (lbl, (cs, _)) in shotsets
        tag = replace(lowercase(lbl), r"[^a-z0-9]+" => "_")
        cnm = [to_nm(g, c) for c in cs]
        write_shots_csv(joinpath(dir, "shots_$tag.csv"), cnm)
        write_oasis(joinpath(dir, "shots_$tag.oas"); layer = 9000, circles = [(toi(c.x), toi(c.y), max(1, toi(c.r))) for c in cnm])
    end
    # ---- C++ writer: CircleRule must match shot for shot; CircleOpt shots through circles_in= ----
    if !isempty(P.writer) && all(isinteger, (g.ox, g.oy, g.p))
        tgt = joinpath(dir, "target.oas")
        common = ["layer=10/0", "pixel_nm=$(g.p)", "fracture=circle", "circle_m_nm=$(P.m_nm)", "circle_rmin_nm=$(P.rmin_nm)",
                  "circle_rmax_nm=$(P.rmax_nm)", "circle_cover=$(P.cover)", "mrc_space_nm=$(P.mrc_space_nm)", "mrc_neck_nm=$(P.mrc_neck_nm)"]
        for (k, r) in enumerate(rows)
            lbl = r.method
            haskey(shotsets, lbl) || continue
            tag = replace(lowercase(lbl), r"[^a-z0-9]+" => "_")
            out = joinpath(dir, "cpp_$tag.oas")
            extra = startswith(lbl, "CircleRule") ? ["circle_rule=$(lbl == "CircleRule" ? "largest" : "paper")"] :
                                                    ["circles_in=$(joinpath(dir, "shots_$tag.csv"))"]
            log = joinpath(dir, "cpp_$tag.log")
            run(pipeline(ignorestatus(`$(P.writer) $tgt $out $common $extra`), stdout = log, stderr = log))
            rep = isfile(out * ".report.txt") ? read(out * ".report.txt", String) : ""
            ok = occursin("pass=true", rep)
            if ok && startswith(lbl, "CircleRule")
                cc = read_shots_csv(out * ".circles.csv"); ref = [to_nm(g, c) for c in shotsets[lbl][1]]
                ok = length(cc) == length(ref) && all(abs(a.x - b.x) < 1e-6 && abs(a.y - b.y) < 1e-6 && abs(a.r - b.r) < 1e-6 for (a, b) in zip(cc, ref))
                mv = match(r"vsb_rect_shots=(\d+)", rep)
                ok &= mv !== nothing && parse(Int, mv[1]) == length(rects)
            elseif ok
                mv = match(r"circles=(\d+)", rep); ok = mv !== nothing && parse(Int, mv[1]) == r.shots
            end
            rows[k] = merge(rows[k], (cpp = ok,))
        end
    end
    info = (name = name, nx = g.nx, ny = g.ny, p = g.p, target_px = count(T), sigf_nm = sigf, th = m.th,
            epe_samples = length(S), m_px = mpx, rmin_px = rmin, rmax_px = rmax, runtime_s = time() - t0)
    open(joinpath(dir, "report.txt"), "w") do io
        print_case(io, info, rows, P)
    end
    return rows, info
end

fmt(x) = x isa Missing ? "-" : x isa Bool ? (x ? "yes" : "NO") : x isa AbstractFloat ? (isnan(x) ? "-" : @sprintf("%.0f", x)) : string(x)
function print_case(io, info, rows, P)
    @printf(io, "### %s  (%d x %d px of %g nm, %d target px, sigma_f %.2f nm, th %.4f, %d EPE samples, m %d px, r %d..%d px)\n\n",
            info.name, info.nx, info.ny, info.p, info.target_px, info.sigf_nm, info.th, info.epe_samples, info.m_px, info.rmin_px, info.rmax_px)
    println(io, "| method | combine | shots | L2 nm² | PVB nm² | EPE viol | mean abs EPE nm | MRC | write µs | MC L2 | MC PVB | MC EPE viol | MC agree | C++ |")
    println(io, "|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|---|")
    for r in rows
        @printf(io, "| %s | %s | %d | %.0f | %.0f | %d/%d | %.2f | %s | %.2f | %s | %s | %s | %s | %s |\n", r.method,
                r.combine === :none ? "-" : string(r.combine), r.shots, r.L2, r.PVB, r.epe_viol, r.epe_n, r.epe_mean,
                r.mrc_pass === missing ? "-" : (r.mrc_pass ? "pass" : "FAIL") * (r.neck_viol === missing ? "" : " ($(r.neck_viol) neck)"),
                r.write_us, fmt(r.mc_L2), fmt(r.mc_PVB), r.mc_epe_viol < 0 ? "-" : string(r.mc_epe_viol), fmt(r.mc_agree), fmt(r.cpp))
    end
    println(io)
end

function cf_parse(args)
    P = CaseParams(); targets = String[]; tsv = ""; out = "out_circle_fracture"
    i = 1
    nextf() = (i += 1; parse(Float64, args[i]))
    while i <= length(args)
        a = args[i]
        if a == "--target"; i += 1; targets = args[i] == "all" ? collect(TARGETS) : split(args[i], ',')
        elseif a == "--target-tsv"; i += 1; tsv = args[i]
        elseif a == "--out"; i += 1; out = args[i]
        elseif a == "--m-nm"; P.m_nm = nextf()
        elseif a == "--rmin-nm"; P.rmin_nm = nextf()
        elseif a == "--rmax-nm"; P.rmax_nm = nextf()
        elseif a == "--cover"; P.cover = nextf()
        elseif a == "--rule"; i += 1; P.rule = Symbol(args[i])
        elseif a == "--alpha"; P.alpha = nextf()
        elseif a == "--gamma"; P.gamma = nextf()
        elseif a == "--step"; P.step = nextf()
        elseif a == "--step-q"; P.step_q = nextf()
        elseif a == "--iters"; i += 1; P.iters = parse(Int, args[i])
        elseif a == "--polish"; i += 1; P.polish = parse(Int, args[i])
        elseif a == "--addr-nm"; P.addr_nm = nextf()
        elseif a == "--combine"; i += 1; P.combines = args[i] == "both" ? [:max, :sum] : [Symbol(args[i])]
        elseif a == "--init"; i += 1; P.init = Symbol(args[i])
        elseif a == "--sigma-beam-nm"; P.sigma_beam_nm = nextf()
        elseif a == "--eta"; P.eta = nextf()
        elseif a == "--sigma-long-um"; P.sigma_long_um = nextf()
        elseif a == "--dose-delta"; P.dose_delta = nextf()
        elseif a == "--blur-delta"; P.blur_delta = nextf()
        elseif a == "--epe-nm"; P.epe_nm = nextf()
        elseif a == "--mrc-space-nm"; P.mrc_space_nm = nextf()
        elseif a == "--mrc-neck-nm"; P.mrc_neck_nm = nextf()
        elseif a == "--settle-ns"; P.settle_ns = nextf()
        elseif a == "--dose-uC-cm2"; P.dose_uC_cm2 = nextf()
        elseif a == "--J-A-cm2"; P.J_A_cm2 = nextf()
        elseif a == "--e-per-px"; P.e_per_px = nextf()
        elseif a == "--no-mc"; P.mc = false
        elseif a == "--no-ablation"; P.ablation = false
        elseif a == "--no-mrc-penalty"; P.mrc_penalty = false
        elseif a == "--writer"; i += 1; P.writer = abspath(args[i])
        elseif a == "--help"; println(read(@__FILE__, String)[1:findfirst("using LinearAlgebra", read(@__FILE__, String))[1]-1]); exit(0)
        else error("unknown argument $a")
        end
        i += 1
    end
    P.rule in (:largest, :paper) || error("--rule largest|paper")
    P.init in (:rule, :pec) || error("--init rule|pec")
    all(c -> c in (:max, :sum), P.combines) || error("--combine max|sum|both")
    isempty(targets) && isempty(tsv) && (targets = collect(TARGETS))
    return P, targets, tsv, out
end

"Run cases (threaded over targets); returns Vector of (rows, info) in input order."
function run_cases(cases, P, out; psf = mc_point_psf())
    res = Vector{Any}(undef, length(cases))
    Threads.@threads for k in eachindex(cases)
        name, g, T = cases[k]
        res[k] = run_case(name, g, T, P, out; psf = psf)
    end
    return res
end

function cf_main(args)
    LinearAlgebra.BLAS.set_num_threads(1)
    P, targets, tsv, out = cf_parse(args)
    mkpath(out)
    cases = [(String(t), make_target(String(t))...) for t in targets]
    isempty(tsv) || push!(cases, (splitext(basename(tsv))[1], read_target_tsv(tsv)...))
    psf = mc_point_psf()
    res = run_cases(cases, P, out; psf = psf)
    open(joinpath(out, "results.md"), "w") do io
        @printf(io, "MC point spread: sigma_mc %.3f nm, tail beyond 3 sigma %.3f, beam blur %.1f nm\n\n", psf.sigma_nm, psf.tail_frac, P.sigma_beam_nm)
        for (rows, info) in res
            print_case(io, info, rows, P)
        end
    end
    print(read(joinpath(out, "results.md"), String))
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(cf_main(ARGS))
end
