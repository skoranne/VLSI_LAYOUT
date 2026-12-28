#!/usr/bin/env julia
# mutations.jl - deliberate bugs in the EbeamWriter sources that test_ebeamwriter.jl must catch.
#   julia --startup-file=no mutations.jl [--jobs 4] [--only SUBSTR]
# Each mutation replaces one exact snippet in one source file (it must occur exactly once there);
# the whole source directory is copied, the copy is mutated, and the unit tests run against it
# (EBW_SRC).  KILLED = the tests fail.  The unmutated sources must pass first.
# Exit status = number of survivors (+ snippet errors, +1 if the baseline fails).
const HERE = @__DIR__
const TEST = joinpath(HERE, "test_ebeamwriter.jl")
const FILES = ["EbeamWriter.jl", "mc.jl", "psf.jl", "layout.jl", "union_rects.jl", "machine.jl", "metrics.jl", "pec.jl",
               "noise.jl", "thermal.jl", "sensor.jl"]

const MUTATIONS = [
    # (file, name, old, new)
    ("psf.jl", "Gaussian normalisation 2 pi s^2 -> pi s^2",
     "gauss2(r, s) = exp(-r^2 / (2s^2)) / (2pi * s^2)", "gauss2(r, s) = exp(-r^2 / (2s^2)) / (pi * s^2)"),
    ("psf.jl", "fog term dropped from the PSF",
     "(fog ? p.etafog * gauss2(r, p.sfog) : 0.0)", "0.0"),
    ("psf.jl", "kernel quadrature weight ignores the radial strata",
     "w = E / (nt * nr)", "w = E / nt"),
    ("psf.jl", "long kernel left out of the normalisation Ktot",
     "Ktot = sum(Ks) + (size(Kl, 1) > 1 ? sum(Kl) : 0.0)", "Ktot = sum(Ks)"),
    ("mc.jl", "screened Rutherford cross section ~ Z instead of Z^2",
     "5.21e-21 * (Z / E)^2", "5.21e-21 * (Z / E)"),
    ("mc.jl", "backscattered electrons not recorded",
     "record_bse!(T, x - x0, y - y0, E, E0)", "nothing"),
    ("mc.jl", "per-chunk RNG not reproducible",
     "rng = Xoshiro(seed * 1000003 + k)", "rng = Xoshiro(seed * 1000003 + k + rand(1:10^6))"),
    ("noise.jl", "Poisson normal branch with the wrong width",
     "return max(0, round(Int, lam + sqrt(lam) * randn(rng)))", "return max(0, round(Int, lam + lam^0.6 * randn(rng)))"),
    ("noise.jl", "latent variance uses K instead of K^2",
     "return conv2(Dw, KL .^ 2) ./ N0", "return conv2(Dw, KL) ./ N0"),
    ("thermal.jl", "Rosenthal exponent sign (ahead/behind swapped)",
     "return P / (2pi * s.k * R) * exp(-v * (x + R) / (2a))", "return P / (2pi * s.k * R) * exp(-v * (x - R) / (2a))"),
    ("thermal.jl", "half-space Green's function missing the image factor 2",
     "T += 2P / (rc * (4pi * a * tau)^1.5)", "T += P / (rc * (4pi * a * tau)^1.5)"),
    ("thermal.jl", "plate radiates from one face only in the update",
     "- 2hr * T[i, j] + Q[i, j]", "- hr * T[i, j] + Q[i, j]"),
    ("thermal.jl", "shared stage follows the fastest column",
     "fshared = [minimum(f[:, k]) for k in 1:nk]", "fshared = [maximum(f[:, k]) for k in 1:nk]"),
    ("thermal.jl", "rotation term sign in the placement fit",
     "M[1:N, 4] .= -Y", "M[1:N, 4] .= Y"),
    ("machine.jl", "brick row index without rounding",
     "j = floor(Int, (y - y0) / h + 0.5)", "j = floor(Int, (y - y0) / h)"),
    ("machine.jl", "odd brick rows not offset",
     "off = isodd(j) ? P / 2 : 0.0", "off = 0.0"),
    ("machine.jl", "current-limited speed ignores the passes",
     "vI = m.passes * I / (W * Dmax) * 1e3", "vI = I / (W * Dmax) * 1e3"),
    ("machine.jl", "frame data volume ignores the passes",
     "bits = npx * m.dac_bits * m.passes", "bits = npx * m.dac_bits"),
    ("machine.jl", "overhanging frame centres not clamped into the QA",
     "cx = min(x0 + (fx - 0.5) * W_mm, x0 + w - 1e-9)", "cx = x0 + (fx - 0.5) * W_mm"),
    ("pec.jl", "iterative PEC update inverted",
     "f = (m.th ./ v) .^ omega", "f = (v ./ m.th) .^ omega"),
    ("pec.jl", "rule engine ignores the backscatter density",
     "d = m.th / max(a + bg[i, j] + fog, 1e-6)", "d = m.th / max(a + fog, 1e-6)"),
    ("layout.jl", "coverage y-overlap not normalised by the pixel",
     "oy = (min(d, j * p) - max(c, (j - 1) * p)) / p", "oy = (min(d, j * p) - max(c, (j - 1) * p))"),
    ("union_rects.jl", "union run ends one x cell early",
     "push!(runs, (xs[a], xs[c]))", "push!(runs, (xs[a], xs[c-1]))"),
    ("union_rects.jl", "slabs not glued across strip cuts",
     "if r[1] == cut && haskey(pending, (cut, r[2], r[4]))", "if false"),
    ("metrics.jl", "printed position ignores the sub-pixel interpolation",
     "x = (k - 0.5) + t          # centres at k - 0.5", "x = (k - 0.5) + 0.5"),
    ("sensor.jl", "correctable fraction g/(1+g) -> g/(1+g/2)",
     "correctable_fraction(s::Sensor, lambda) = (ge = g_eff(s, lambda); ge / (1 + ge))",
     "correctable_fraction(s::Sensor, lambda) = (ge = g_eff(s, lambda); ge / (1 + 0.5ge))"),
    ("sensor.jl", "feed-forward estimate without Wiener shrinkage",
     "w = ge / (1.0 + ge)", "w = 1.0"),
    ("sensor.jl", "footprint-averaged signal compared with the local command",
     "sensor.gain) - lamb[i, j])", "sensor.gain) - lam[i, j])"),
    ("sensor.jl", "excess noise factor ignored",
     "g_eff(s::Sensor, lambda) = g_det(s) / (s.excess + ", "g_eff(s::Sensor, lambda) = g_det(s) / (1.0 + "),
]

function main(args)
    jobs = 4; only = ""
    i = 1
    while i <= length(args)
        args[i] == "--jobs" && (i += 1; jobs = parse(Int, args[i]))
        args[i] == "--only" && (i += 1; only = args[i])
        i += 1
    end
    jl = Base.julia_cmd()
    tmp = mktempdir(; cleanup = false)
    proj = HERE
    function launch(dir, log)
        cmd = setenv(`sh -c 'exec "$0" "$@" > "$LOGFILE" 2>&1' $jl --startup-file=no --project=$proj -t 2 $TEST`,
                     merge(ENV, Dict("EBW_SRC" => joinpath(dir, "EbeamWriter.jl"), "LOGFILE" => log)))
        return run(ignorestatus(cmd), wait = false)
    end
    function copy_tree(dir)
        mkpath(dir)
        for f in FILES; cp(joinpath(HERE, f), joinpath(dir, f); force = true); end
    end
    bdir = joinpath(tmp, "baseline"); copy_tree(bdir)
    base = launch(bdir, joinpath(tmp, "baseline.log")); wait(base)
    if base.exitcode != 0
        println("BASELINE FAILS: unmutated sources do not pass test_ebeamwriter.jl ($(joinpath(tmp, "baseline.log")))")
        return 1
    end
    println("baseline: unmutated sources pass")
    sel = [m for m in MUTATIONS if isempty(only) || occursin(only, m[2])]
    procs = Vector{Any}(nothing, length(sel)); running = Base.Process[]
    bad = 0
    for (k, (file, name, old, new)) in enumerate(sel)
        src = read(joinpath(HERE, file), String)
        n = count(old, src)
        if n != 1
            println("ERROR: snippet for '$name' occurs $n times in $file"); bad += 1; continue
        end
        dir = joinpath(tmp, "mutant_$k"); copy_tree(dir)
        write(joinpath(dir, file), replace(src, old => new))
        while count(process_running, running) >= jobs
            sleep(0.5)
        end
        procs[k] = launch(dir, joinpath(tmp, "mutant_$k.log"))
        push!(running, procs[k])
    end
    survivors = 0
    for (k, (file, name, _, _)) in enumerate(sel)
        procs[k] === nothing && continue
        wait(procs[k])
        killed = procs[k].exitcode != 0
        log = read(joinpath(tmp, "mutant_$k.log"), String)
        mm = match(r"Some tests did not pass: (\d+) passed, (\d+) failed, (\d+) errored", log)
        why = mm === nothing ? "test run aborted" : "$(mm[2]) failed, $(mm[3]) errored"
        println(rpad(killed ? "KILLED" : "SURVIVED", 9), rpad("$file: $name", 72), killed ? " ($why)" : "")
        killed || (survivors += 1)
    end
    println("mutations: $(length(sel) - survivors - bad)/$(length(sel)) killed, $survivors survived (logs: $tmp)")
    return survivors + bad
end

exit(main(ARGS))
