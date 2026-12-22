#!/usr/bin/env julia
# regress_circlefrac.jl - golden regression for circular-shot fracturing (CircleRule / CircleOpt).
#   julia --startup-file=no -t 5 regress_circlefrac.jl [--out DIR] [--writer path/db_multibeam_writer]
#         [--no-mc] [--only disc,ring] [--update-golden]
# Runs circle_fracture.jl's run_case on the synthetic targets (disc, ring, sbend, sraf, li1) with the
# default parameters, then checks
#   * golden metrics (golden.toml): shots, L2, PVB, EPE violations per target and method;
#   * invariants: CircleOpt beats CircleRule (L2, EPE), MRC passes, the MC confirms the analytic
#     printed image, circles need fewer shots than VSB rectangles on curvilinear targets, and (with
#     --writer) the C++ fracture=circle mode reproduces CircleRule shot for shot and writes the
#     CircleOpt shots through circles_in=.
# Writes DIR/results.md and DIR/regression_report.txt; exit status = number of failed checks.
# Tolerances: CircleRule / rect shot counts exact (integer algorithm); CircleOpt shots +-max(1, 5%);
# L2/PVB +-max(5%, 8 px^2) analytic and +-max(15%, 16 px^2) MC; EPE violations +-max(2, 10%).
using TOML, Printf
include(joinpath(@__DIR__, "circle_fracture.jl"))

const GOLDEN = joinpath(@__DIR__, "golden.toml")
const KEYS = ("shots", "L2", "PVB", "epe_viol", "mc_L2", "mc_PVB")

function regress_main(args)
    LinearAlgebra.BLAS.set_num_threads(1)
    out = joinpath(tempdir(), "circlefrac_regress"); writer = ""; mc = true; only = String[]; update = false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--out"; i += 1; out = args[i]
        elseif a == "--writer"; i += 1; writer = abspath(args[i])
        elseif a == "--no-mc"; mc = false
        elseif a == "--only"; i += 1; only = split(args[i], ',')
        elseif a == "--update-golden"; update = true
        else error("unknown argument $a")
        end
        i += 1
    end
    P = CaseParams(mc = mc, writer = writer)
    names = isempty(only) ? collect(TARGETS) : String.(only)
    mkpath(out)
    psf = mc_point_psf()
    t0 = time()
    res = run_cases([(n, make_target(n)...) for n in names], P, out; psf = psf)
    open(joinpath(out, "results.md"), "w") do io
        @printf(io, "MC point spread: sigma_mc %.3f nm, tail beyond 3 sigma %.3f, beam blur %.1f nm\n\n", psf.sigma_nm, psf.tail_frac, P.sigma_beam_nm)
        for (rows, info) in res
            print_case(io, info, rows, P)
        end
    end
    gold = isfile(GOLDEN) ? TOML.parsefile(GOLDEN) : Dict{String,Any}()
    fails = String[]; lines = String[]
    check(ok, msg) = (push!(lines, (ok ? "PASS " : "FAIL ") * msg); ok || push!(fails, msg))
    for (rows, info) in res
        name = info.name; p2 = info.p^2
        byname = Dict(r.method => r for r in rows)
        g = get(gold, name, Dict{String,Any}())
        if update
            gold[name] = Dict(r.method => Dict(k => Float64(getfield(r, Symbol(k))) for k in KEYS
                                               if !(getfield(r, Symbol(k)) isa Missing) && !(getfield(r, Symbol(k)) isa AbstractFloat && isnan(getfield(r, Symbol(k)))))
                              for r in rows)
        end
        for r in rows
            gm = get(g, r.method, nothing)
            if gm === nothing
                update || check(false, "$name / $(r.method): no golden entry (run with --update-golden on purpose)")
                continue
            end
            exact = r.method == "rect (VSB)" || startswith(r.method, "CircleRule")
            tol = Dict("shots" => (v -> exact ? 0.0 : max(1.0, 0.05v)), "L2" => (v -> max(0.05v, 8p2)), "PVB" => (v -> max(0.05v, 8p2)),
                       "epe_viol" => (v -> max(2.0, 0.10v)), "mc_L2" => (v -> max(0.15v, 16p2)), "mc_PVB" => (v -> max(0.15v, 16p2)))
            for k in KEYS
                haskey(gm, k) || continue
                v = getfield(r, Symbol(k))
                (v isa AbstractFloat && isnan(v)) && continue        # MC not run
                ok = abs(v - gm[k]) <= tol[k](gm[k])
                check(ok, @sprintf("%s / %s %s = %g (golden %g)", name, r.method, k, v, gm[k]))
            end
        end
        cr, co = byname["CircleRule"], byname["CircleOpt"]
        check(co.L2 < cr.L2 && co.epe_viol <= cr.epe_viol, @sprintf("%s: CircleOpt beats CircleRule (L2 %g < %g, EPE viol %d <= %d)", name, co.L2, cr.L2, co.epe_viol, cr.epe_viol))
        for r in rows
            r.mrc_pass === missing || check(r.mrc_pass, "$name / $(r.method): MRC (min radius, min space)")
            r.mc_agree === missing || check(r.mc_agree, @sprintf("%s / %s: MC confirms analytic print (L2 %g vs %g)", name, r.method, r.mc_L2, r.L2))
            r.cpp === missing || check(r.cpp, "$name / $(r.method): C++ db_multibeam_writer fracture=circle agrees")
        end
        if name != "li1"     # curvilinear targets (li1 is the rectilinear SKY130 patch)
            rect = byname["rect (VSB)"].shots
            check(cr.shots < rect && co.shots < rect, "$name: circles need fewer shots than VSB rectangles ($(cr.shots), $(co.shots) < $rect)")
        end
    end
    if update
        open(GOLDEN, "w") do io
            println(io, "# Golden metrics for regress_circlefrac.jl (written with --update-golden; change only on purpose).")
            TOML.print(io, gold; sorted = true)
        end
        push!(lines, "golden updated: $GOLDEN")
    end
    rep = joinpath(out, "regression_report.txt")
    open(rep, "w") do io
        println(io, "circlefrac regression  targets=$(join(names, ",")) mc=$mc writer=$(isempty(writer) ? "-" : writer)  runtime_s=$(round(time() - t0, digits = 1))")
        foreach(l -> println(io, l), lines)
        println(io, "== circlefrac: $(length(fails)) failure(s) ==")
    end
    print(read(joinpath(out, "results.md"), String))
    foreach(println, filter(l -> startswith(l, "FAIL"), lines))
    println("== circlefrac: $(count(l -> startswith(l, "PASS"), lines)) checks passed, $(length(fails)) failure(s); report $rep ==")
    return length(fails)
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(regress_main(ARGS))
end
