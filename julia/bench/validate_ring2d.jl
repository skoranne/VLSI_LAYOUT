# All-pass ring (R = 5 um, 2.5D effective index) from the MagPhotonics PCell.
#  * resonances (f, Q) and FSR by harmonic inversion of Hz probed inside the ring
#    (native matrix-pencil `harminv` vs MEEP's Harminv), and vs the analytic FSR
#    1/(n_g L) with n_g from the mode solver;
#  * through-port spectra |a_thr/a_in|² from both codes, both truncated at the same time.
using MagPhotonics, MagFDTD, KernelAbstractions, CUDA, Printf, Statistics
R = 5.0; w = 0.5; gap = parse(Float64, get(ENV, "GAP", "0.15"))
c = ring(radius=R, width=w, gap=gap, bus_extra=6.0)
pl, n = planar_eim(c)
res = parse(Float64, get(ENV, "RES", "40"))
Tend = parse(Float64, get(ENV, "UNTIL", "2500"))
spec = SimSpec(structure=pl, xr=(-8.0, 8.0), yr=(-7.5, 6.5), resolution=res, dpml=1.0, fcen=0.645, df=0.05,
               nfreq=parse(Int, get(ENV, "NFREQ", "301")), pol=:TE, source_x=-6.5, mode_x=[-6.0, 6.5],
               probe=(:Hz, (0.0, R)), probe_every=10, until=Tend)
fs = freqs(spec)
# analytic FSR with the straight-waveguide group index of the same 2.5D model
straightpl, _ = planar_eim(let cc = Component("s"); place!(cc, straight(length=10.0, width=w), "w"; t=Transform(-5.0, 0.0)); cc end)
g = MagFDTD.Grid((-1.0, 1.0), (-3.0, 3.0), 1 / res); inv = inv_eps_2d(straightpl, g)
solve(f) = mode_1d(1 ./ inv[1][20, :, 1], 1 ./ inv[2][20, :, 1], 1 ./ inv[3][20, :, 1], g.dx, f; pol=:TE)
ng = group_index(solve, spec.fcen)
fsr_an = 1 / (ng * 2pi * R)
which = split(get(ENV, "WHICH", "gpu,meep"), ",")
results = Dict{String,Any}()
"gpu" in which && (results["gpu"] = run_fdtd(spec; backend=CUDABackend(), dft_every=haskey(ENV, "DFT_EVERY") ? parse(Int, ENV["DFT_EVERY"]) : :auto))
"cpu" in which && (results["cpu"] = run_fdtd(spec; backend=CPU()))
"meep" in which && (results["meep"] = run_meep(spec; threads=8, workdir=mkpath(joinpath(@__DIR__, "runs", "ring2d_res" * string(round(Int, res))))))
nm(f) = 1000 / f
"Strong ring resonances: amplitude above 5% of the largest, Q > 200."
function resonances(r)
    h = r.harminv
    isempty(h) && return NTuple{3,Float64}[]
    amax = maximum(last, h)
    merge_doublets(filter(m -> m[3] > 0.05amax && m[2] > 200, h); tol=spec.df / 50)
end
@printf("analytic (straight-wg n_g=%.4f, L=2πR): FSR = %.6f 1/um = %.3f nm @1550\n", ng, fsr_an, fsr_an * 1550^2 / 1000)
mkpath(joinpath(@__DIR__, "runs"))
open(joinpath(@__DIR__, "runs", "ring2d_spectra_" * join(sort(collect(keys(results))), "_") * ".txt"), "w") do io
    ks = sort(collect(keys(results)))
    println(io, "# f(1/um) lambda(um) ", join(("T_" * k for k in ks), " "), "   (until=$Tend, gap=$gap)")
    for (i, f) in enumerate(fs)
        println(io, f, " ", 1 / f, " ", join((transmission(results[k])[i] for k in ks), " "))
    end
end
for k in sort(collect(keys(results)))
    r = results[k]; rs = resonances(r)
    F = fsr(first.(rs))
    @printf("%-5s resonances λ(nm) [Q]: %s\n", k, join((@sprintf("%.3f [%.0f]", nm(m[1]), m[2]) for m in rs), ", "))
    @printf("%-5s FSR=%.6f 1/um (%.3f nm) err vs analytic %.2f%%; steps=%d t_run=%.1fs %.0f Mcell/s\n",
        k, F, F * 1550^2 / 1000, 100 * (F - fsr_an) / fsr_an, r.steps, r.t_run, mcells_per_s(r))
end
if haskey(results, "gpu") && haskey(results, "meep")
    a = resonances(results["gpu"]); b = resonances(results["meep"])
    pairs = [(x, argmin(abs.(first.(b) .- x[1]))) for x in a]
    dl = [nm(x[1]) - nm(b[j][1]) for (x, j) in pairs]
    @printf("resonance λ gpu - meep: mean %.3f nm, max |.| %.3f nm; FSR ratio gpu/meep = %.5f\n", mean(dl), maximum(abs.(dl)),
        fsr(first.(a)) / fsr(first.(b)))
    T1 = transmission(results["gpu"]); T2 = transmission(results["meep"])
    inner = abs.(fs .- spec.fcen) .<= spec.df / 4          # where the source spectrum is strong
    @printf("through spectrum (inner half band): RMS |T_gpu - T_meep| = %.4f; off-resonance (both T > 0.9) RMS = %.4f\n",
        sqrt(mean(abs2.(T1[inner] .- T2[inner]))), sqrt(mean(abs2.((T1 .- T2)[inner .& (T1 .> 0.9) .& (T2 .> 0.9)]))))
    # shift-compensated: align the meep spectrum by the mean resonance offset (in f)
    dfm = mean(x[1] - b[j][1] for (x, j) in pairs)
    T2s = [T2[clamp(round(Int, (f - dfm - fs[1]) / (fs[2] - fs[1])) + 1, 1, length(fs))] for f in fs]
    @printf("through spectrum after aligning resonances (Δf=%.2e): RMS = %.4f\n", dfm, sqrt(mean(abs2.(T1[inner] .- T2s[inner]))))
    @printf("speed: gpu %.1fs vs meep(8 thr) %.1fs -> %.1fx\n", results["gpu"].t_run, results["meep"].t_run, results["meep"].t_run / results["gpu"].t_run)
end
