# Uniform SOI grating coupler (220 nm Si, 70 nm etch, 2 um BOX on Si), x-z cross-section
# of the MagPhotonics PCell. Efficiency into a tilted Gaussian (MFD 10.4 um) vs wavelength:
# native FDTD (GPU) vs MEEP, same SimSpec and the same Julia post-processing.
using MagPhotonics, MagFDTD, KernelAbstractions, CUDA, Printf, Statistics
θ = 10.0; ff = 0.5; nteeth = 25
Λ = grating_period(1.55, θ, ff)
gc = grating_coupler(uniform_grating(period=Λ, ff=ff, n=nteeth, taper_length=10.0))
tr, Lg = trench_intervals(uniform_grating(period=Λ, ff=ff, n=nteeth))
st = SOI220()
pl = planar_xz(gc, st; ycut=0.0)
res = parse(Float64, get(ENV, "RES", "50"))
zline = 1.5
spec = SimSpec(structure=pl, xr=(-5.0, Lg + 4.0), yr=(-st.box_thickness - 1.5, zline + 1.5), resolution=res, dpml=1.0,
               fcen=1 / 1.55, df=0.08, nfreq=41, pol=:TM, source_x=-3.5, mode_x=[-3.0], mode_yspan=(-1.0, 1.3),
               line_y=[(zline, -3.5, Lg + 2.5)], decay_x=Lg / 2, decay_by=1e-4, max_time=2000.0)
fs = freqs(spec)
results = Dict{String,Any}()
which = split(get(ENV, "WHICH", "gpu,meep"), ",")
"gpu" in which && (results["gpu"] = run_fdtd(spec; backend=CUDABackend()))
"meep" in which && (results["meep"] = run_meep(spec; threads=8, workdir=mkpath(joinpath(@__DIR__, "runs", "grating2d"))))
nclad = 1.444; w0 = 10.4 / 2
"efficiency spectrum at Gaussian centre x0"
function eta(r, x0)
    Pg = gaussian_overlap(r.line_x[1], r.line_E[1], r.line_H[1], r.freqs; x0=x0, w0=w0, θ=θ, n=nclad)
    Pg ./ r.mode_power[1]
end
x0s = range(0.0, Lg; length=61)
best = Dict{String,Float64}()
for k in sort(collect(keys(results)))
    r = results[k]
    pk = [maximum(eta(r, x0)) for x0 in x0s]
    best[k] = x0s[argmax(pk)]
end
x0c = get(best, "gpu", first(values(best)))
open(joinpath(@__DIR__, "runs", "grating2d_eta.txt"), "w") do io
    ks = sort(collect(keys(results)))
    println(io, "# lambda(um) ", join(("eta_" * k for k in ks), " "), "   (x0 = $(x0c) um, theta = $θ deg in SiO2)")
    E = Dict(k => eta(results[k], x0c) for k in ks)
    for (i, f) in enumerate(fs)
        println(io, 1 / f, " ", join((E[k][i] for k in ks), " "))
    end
end
@printf("grating: period %.4f um, ff %.2f, %d teeth, length %.2f um\n", Λ, ff, nteeth, Lg)
"parabolic peak (η, λ) of a sampled spectrum"
function peak(fs, e)
    i = clamp(argmax(e), 2, length(e) - 1)
    y0, y1, y2 = e[i-1], e[i], e[i+1]; d = y0 - 2y1 + y2
    δ = d == 0 ? 0.0 : (y0 - y2) / (2d)
    (y1 - (y0 - y2) * δ / 4, 1 / (fs[i] + δ * (fs[i+1] - fs[i])))
end
for k in sort(collect(keys(results)))
    r = results[k]; e = eta(r, x0c); i = argmax(e); pk = peak(fs, e)
    @printf("%-5s interpolated peak η=%.4f (%.2f dB) at λ=%.2f nm\n", k, pk[1], 10log10(pk[1]), 1000pk[2])
    up = r.line_flux[1] ./ r.mode_power[1]
    @printf("%-5s best x0=%.2f; at x0=%.2f: peak η=%.4f (%.2f dB) at λ=%.4f um; 1dB BW=%.1f nm; up-flux fraction at peak=%.3f; steps=%d t_run=%.1fs %.0f Mcell/s\n",
        k, best[k], x0c, e[i], 10log10(e[i]), 1 / fs[i], 1000 * (let s = findall(e .>= e[i] / 10^0.1); 1 / fs[s[1]] - 1 / fs[s[end]] end),
        up[i], r.steps, r.t_run, mcells_per_s(r))
end
if haskey(results, "gpu") && haskey(results, "meep")
    e1 = eta(results["gpu"], x0c); e2 = eta(results["meep"], x0c)
    p1 = peak(fs, e1); p2 = peak(fs, e2)
    @printf("η(λ) gpu vs meep: max |Δη| = %.4f, peak λ shift = %.2f nm, peak ratio = %.4f\n", maximum(abs.(e1 .- e2)),
        1000 * (p1[2] - p2[2]), p1[1] / p2[1])
    @printf("speed-up gpu vs meep(8 thr): %.1fx (run %.1fs vs %.1fs)\n", results["meep"].t_run / results["gpu"].t_run, results["gpu"].t_run, results["meep"].t_run)
end
