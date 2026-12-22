#!/usr/bin/env julia
# mutations.jl - deliberate bugs in CircleFrac.jl that test_circlefrac.jl must catch.
#   julia --startup-file=no mutations.jl [--jobs 4] [--only SUBSTR]
# Each mutation replaces one exact snippet (it must occur exactly once), the unit tests are run
# against the mutated copy (CIRCLEFRAC_SRC), and the mutation is KILLED if they fail.  The
# unmutated source must pass first.  Exit status = number of survivors (+1 if the baseline fails).
const HERE = @__DIR__
const SRC = joinpath(HERE, "CircleFrac.jl")
const TEST = joinpath(HERE, "test_circlefrac.jl")

const MUTATIONS = [
    ("gradient sign: dM/dx' flipped (eq. 12)",
     "gx[k] += a * dx / d; gy[k] += a * dy / d", "gx[k] -= a * dx / d; gy[k] += a * dy / d"),
    ("cover-rate inequality reversed (Alg. 1 line 21)",
     "if cover_rate(lab, id, ux, uy, r) < Icov", "if cover_rate(lab, id, ux, uy, r) > Icov"),
    ("sparsity term dropped from the q gradient (eq. 17)",
     "gq[k] += gam * sign(Q[k])", "gq[k] += 0.0"),
    ("argmax restriction dropped in :max mode (eqs. 12-14)",
     "combine === :max && arg[i, j] != k && continue", "nothing"),
    ("window derivative h = f instead of f(1-f)",
     "h = f * (1 - f)", "h = f"),
    ("STE backward indicator ignored (eq. 9)",
     "ste_mask(x, lo, hi) = lo <= x <= hi", "ste_mask(x, lo, hi) = true"),
    ("Zhang-Suen neighbour-count bound 2..7",
     "(2 <= B <= 6) || continue", "(2 <= B <= 7) || continue"),
    ("dose-corner scale dropped in the adjoint",
     "Gb[idx] += gE * s * e1", "Gb[idx] += gE * e1"),
    ("DFS samples a centre at every step (m ignored)",
     "if c % m == 0", "if c % 1 == 0"),
    ("MRC space inequality reversed",
     "if gap < space_nm", "if gap > space_nm"),
    ("literal Algorithm 1 radius used by the default rule",
     "return max(rmin, r - 1)", "return r"),
    ("MRC gap bridging ignored",
     "bridged || (ns += 1)", "ns += 1"),
    ("MRC repair grows the wrong way",
     "cs[k] = Circle(c.x, c.y, c.r + up(gap), c.q)", "cs[k] = Circle(c.x, c.y, c.r - up(gap), c.q)"),
    ("MRC penalty derivative sign flipped",
     "dg = lam * (s - 2gap)", "dg = -lam * (s - 2gap)"),
]

function main(args)
    jobs = 4; only = ""
    i = 1
    while i <= length(args)
        args[i] == "--jobs" && (i += 1; jobs = parse(Int, args[i]))
        args[i] == "--only" && (i += 1; only = args[i])
        i += 1
    end
    src = read(SRC, String)
    jl = Base.julia_cmd()
    tmp = mktempdir(; cleanup = false)
    function launch(path, log)
        cmd = setenv(`sh -c 'exec "$0" "$@" > "$LOGFILE" 2>&1' $jl --startup-file=no $TEST`,
                     merge(ENV, Dict("CIRCLEFRAC_SRC" => path, "LOGFILE" => log)))
        return run(ignorestatus(cmd), wait = false)
    end
    base = launch(SRC, joinpath(tmp, "baseline.log")); wait(base)
    if base.exitcode != 0
        println("BASELINE FAILS: unmutated CircleFrac.jl does not pass test_circlefrac.jl ($(joinpath(tmp, "baseline.log")))")
        return 1
    end
    println("baseline: unmutated source passes")
    sel = [m for m in MUTATIONS if isempty(only) || occursin(only, m[1])]
    procs = Vector{Any}(nothing, length(sel)); running = Base.Process[]
    bad = 0
    for (k, (name, old, new)) in enumerate(sel)
        n = count(old, src)
        if n != 1
            println("ERROR: snippet for '$name' occurs $n times"); procs[k] = nothing; bad += 1; continue
        end
        path = joinpath(tmp, "mutant_$k.jl")
        write(path, replace(src, old => new))
        while count(process_running, running) >= jobs
            sleep(0.5)
        end
        procs[k] = launch(path, joinpath(tmp, "mutant_$k.log"))
        push!(running, procs[k])
    end
    survivors = 0
    for (k, (name, _, _)) in enumerate(sel)
        procs[k] === nothing && continue
        wait(procs[k])
        killed = procs[k].exitcode != 0
        log = read(joinpath(tmp, "mutant_$k.log"), String)
        mm = match(r"Some tests did not pass: (\d+) passed, (\d+) failed, (\d+) errored", log)
        why = mm === nothing ? "test run aborted" : "$(mm[2]) failed, $(mm[3]) errored"
        println(rpad(killed ? "KILLED" : "SURVIVED", 9), rpad(name, 56), killed ? " ($why)" : "")
        killed || (survivors += 1)
    end
    println("mutations: $(length(sel) - survivors - bad)/$(length(sel)) killed, $survivors survived (logs: $tmp)")
    return survivors + bad
end

exit(main(ARGS))
