# Straight waveguide, 2.5D effective index: native FDTD (CPU, GPU) vs MEEP.
using MagPhotonics, MagFDTD, KernelAbstractions, CUDA, Printf
c = Component("wg"); place!(c, straight(length=40.0, width=0.5), "w"; t=Transform(-20.0, 0.0))
pl, n = planar_eim(c)
res = parse(Float64, get(ENV, "RES", "25"))
spec = SimSpec(structure=pl, xr=(-8.0, 8.0), yr=(-3.0, 3.0), resolution=res, dpml=1.0, fcen=1/1.55, df=0.1, nfreq=21,
               pol=:TE, source_x=-6.0, mode_x=[-5.5, 6.0], until=200.0)
out = Dict{String,Any}()
for (nm, be) in [(b, b == "cpu" ? CPU() : CUDABackend()) for b in split(get(ENV, "BACKENDS", "cpu,gpu"), ",") if !isempty(b)]
    run_fdtd(spec; backend=be)            # warm-up (compilation)
    r = run_fdtd(spec; backend=be)
    out[nm] = r
end
r = run_meep(spec; threads=8, workdir=mkpath(joinpath(@__DIR__, "runs", "straight2d"))); out["meep"] = r
for nm in sort(collect(keys(out))); r = out[nm]
    T = transmission(r); R = abs2.(r.a_minus[1] ./ r.a_plus[1])
    np_ = neff_propagation(r, spec.mode_x[2] - spec.mode_x[1]; guess=2.49)[(length(r.freqs) + 1) ÷ 2]
    @printf("%-5s propagated n_eff(fcen)=%.5f  ", nm, np_)
    @printf("%-5s neff=%.5f  T[min,max]=[%.5f, %.5f]  R_max=%.2e  steps=%d  run=%.2fs  %.1f Mcell/s\n",
            nm, r.neff, minimum(T), maximum(T), maximum(R), r.steps, r.t_run, mcells_per_s(r))
end
