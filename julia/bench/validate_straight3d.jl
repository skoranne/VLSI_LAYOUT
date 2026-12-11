# Full 3D SOI strip waveguide (500 x 220 nm Si, SiO2 BOX/cladding): quasi-TE eigenmode
# source, transmission and n_eff. Native FDTD (GPU) vs MEEP (MPB full-vector modes).
using MagPhotonics, MagFDTD, KernelAbstractions, CUDA, Printf
c = Component("wg3d"); place!(c, straight(length=20.0, width=0.5), "w"; t=Transform(-10.0, 0.0))
st = SOI220()
res = parse(Float64, get(ENV, "RES", "30"))
zr = (-1.4, 1.62)
S = stacked_3d(c, st; zr=zr)
spec = SimSpec(structure=S, xr=(-4.5, 4.5), yr=(-1.8, 1.8), zr=zr, resolution=res, dpml=0.8, fcen=1/1.55, df=0.1, nfreq=11,
               source_x=-3.3, mode_x=[-1.5, 3.3], until=170.0)
which = split(get(ENV, "WHICH", "gpu,meep"), ",")
R = Dict{String,Any}()
if "gpu" in which
    run_fdtd(spec; backend=CUDABackend())       # warm-up
    R["gpu"] = run_fdtd(spec; backend=CUDABackend())
end
"meep" in which && (R["meep"] = run_meep(spec; threads=8, workdir=mkpath(joinpath(@__DIR__, "runs", "straight3d"))))
for k in sort(collect(keys(R)))
    r = R[k]; T = transmission(r)
    np_ = neff_propagation(r, spec.mode_x[2] - spec.mode_x[1]; guess=2.4)[6]
    @printf("%-5s propagated n_eff(fcen)=%.5f  ", k, np_)
    @printf("%-5s neff=%.4f  T(fcen)=%.4f  T[min,max]=[%.4f, %.4f]  cells=%d steps=%d run=%.2fs  %.1f Mcell/s\n",
        k, r.neff, T[6], minimum(T), maximum(T), r.cells, r.steps, r.t_run, mcells_per_s(r))
end
haskey(R, "gpu") && haskey(R, "meep") && @printf("speed-up gpu vs meep(8 thr): %.1fx\n", R["meep"].t_run / R["gpu"].t_run)
