# MEEP connector: a SimSpec is turned into a stand-alone Python script (prisms in painter
# order, EigenModeSource, mode monitors, DFT lines), run with the private MEEP env, and the
# results are read back into a SimResult. No PythonCall dependency: the script is
# self-contained and can be re-run or inspected by hand.

"Python interpreter of the MEEP env (env MEEP_PYTHON overrides)."
meep_python() = get(ENV, "MEEP_PYTHON", "/scratch1/skoranne/PNR_EXPERIMENT/pic_curvilinear/envs/meep/bin/python")
has_meep() = isfile(meep_python()) && success(pipeline(`$(meep_python()) -c "import meep"`; stdout=devnull, stderr=devnull))

_pyf(x) = repr(Float64(x))
_pyvec(v) = "[" * join((_pyf(x) for x in v), ",") * "]"

"MEEP prism list for a Planar (2D: infinite height; 3D: z-slab thickness)."
function _prisms(pl::Planar, ctr, z0=nothing, z1=nothing)
    out = String[]
    for (polys, ε, _) in pl.layers
        for p in polys
            ip = MPh.snap(p, 0.001)        # 1 nm grid; holes become keyholes
            ip === nothing && continue
            ring = MPh.keyhole(ip)
            xs = [q[1] * 0.001 - ctr[1] for q in ring]; ys = [q[2] * 0.001 - ctr[2] for q in ring]
            if z0 === nothing
                push!(out, "P($(_pyvec(xs)),$(_pyvec(ys)),$(_pyf(ε)))")
            else
                zc = (max(z0, -50) + min(z1, 50)) / 2 - ctr[3]; h = min(z1, 50) - max(z0, -50)
                push!(out, "P3($(_pyvec(xs)),$(_pyvec(ys)),$(_pyf(ε)),$(_pyf(zc)),$(_pyf(h)))")
            end
        end
    end
    out
end

"""
    meep_script(spec; outfile, threads=8) -> String

Generate the Python/MEEP script for `spec`. Coordinates are shifted so that the MEEP cell
is centred at the origin.
"""
function meep_script(spec::SimSpec; outfile::AbstractString)
    is3 = spec.zr !== nothing
    ctr = ((spec.xr[1] + spec.xr[2]) / 2, (spec.yr[1] + spec.yr[2]) / 2, is3 ? (spec.zr[1] + spec.zr[2]) / 2 : 0.0)
    sx = spec.xr[2] - spec.xr[1]; sy = spec.yr[2] - spec.yr[1]; sz = is3 ? spec.zr[2] - spec.zr[1] : 0.0
    geo = String[]; bg = 1.0
    if spec.structure isa Planar
        bg = spec.structure.background
        append!(geo, _prisms(spec.structure, ctr))
    else
        # 3D: each z-slab is a block of its background + prisms of its painter list
        for (z0, z1, pl) in spec.structure.slabs
            zc = (max(z0, -50) + min(z1, 50)) / 2 - ctr[3]; h = min(z1, 50) - max(z0, -50)
            push!(geo, "mp.Block(center=mp.Vector3(0,0,$(_pyf(zc))),size=mp.Vector3(mp.inf,mp.inf,$(_pyf(h))),material=mp.Medium(epsilon=$(_pyf(pl.background))))")
            append!(geo, _prisms(pl, ctr, z0, z1))
        end
    end
    parity = is3 ? "mp.NO_PARITY" : (spec.pol === :TE ? "mp.EVEN_Z" : "mp.ODD_Z")
    decay_comp = is3 ? "mp.Ey" : (spec.pol === :TE ? "mp.Hz" : "mp.Ez")
    ysp, zsp = mode_window(spec)
    tyc = (ysp[1] + ysp[2]) / 2 - ctr[2]; tzc = is3 ? (zsp[1] + zsp[2]) / 2 - ctr[3] : 0.0
    trans = is3 ? "mp.Vector3(0,$(_pyf(ysp[2] - ysp[1])),$(_pyf(zsp[2] - zsp[1])))" : "mp.Vector3(0,$(_pyf(ysp[2] - ysp[1])))"
    tc(x) = "mp.Vector3($(_pyf(x - ctr[1])),$(_pyf(tyc)),$(_pyf(tzc)))"
    mons = join(["sim.add_mode_monitor(fcen, df, nf, mp.ModeRegion(center=$(tc(x)), size=$trans))" for x in spec.mode_x], ", ")
    lines = join(["sim.add_dft_fields([mp.Ez, mp.Hx], fcen, df, nf, center=mp.Vector3($(_pyf((a + b) / 2 - ctr[1])),$(_pyf(y - ctr[2]))), size=mp.Vector3($(_pyf(b - a)),0))" for (y, a, b) in spec.line_y], ", ")
    lfl = join(["sim.add_flux(fcen, df, nf, mp.FluxRegion(center=mp.Vector3($(_pyf((a + b) / 2 - ctr[1])),$(_pyf(y - ctr[2]))), size=mp.Vector3($(_pyf(b - a)),0)))" for (y, a, b) in spec.line_y], ", ")
    dx = spec.decay_x === nothing ? (isempty(spec.mode_x) ? spec.source_x : spec.mode_x[end]) : spec.decay_x
    stop = spec.until !== nothing ? "until=$(_pyf(spec.until))" :
           "until_after_sources=mp.stop_when_fields_decayed(50, $decay_comp, mp.Vector3($(_pyf(dx - ctr[1]))), $(_pyf(spec.decay_by)))"
    """
import time, sys, numpy as np
t0 = time.time()
import meep as mp
mp.verbosity(0)
def P(xs, ys, e):
    return mp.Prism([mp.Vector3(x, y) for x, y in zip(xs, ys)], height=mp.inf, material=mp.Medium(epsilon=e))
def P3(xs, ys, e, zc, h):
    return mp.Prism([mp.Vector3(x, y, zc - h/2) for x, y in zip(xs, ys)], height=h, material=mp.Medium(epsilon=e))
fcen, df, nf = $(_pyf(spec.fcen)), $(_pyf(spec.df)), $(spec.nfreq)
geometry = [$(join(geo, ",\n    "))]
cell = mp.Vector3($(_pyf(sx)), $(_pyf(sy)), $(_pyf(sz)))
src = [mp.EigenModeSource(src=mp.GaussianSource(fcen, fwidth=df), center=$(tc(spec.source_x)),
       size=$trans, eig_band=1, eig_parity=$parity, eig_match_freq=True,
       direction=mp.NO_DIRECTION, eig_kpoint=mp.Vector3($(spec.source_dir)))]
sim = mp.Simulation(cell_size=cell, boundary_layers=[mp.PML($(_pyf(spec.dpml)))], geometry=geometry, sources=src,
                    resolution=$(_pyf(spec.resolution)), default_material=mp.Medium(epsilon=$(_pyf(bg))),
                    Courant=$(_pyf(spec.courant)), dimensions=$(is3 ? 3 : 2))
mons = [$mons]
lines = [$lines]
lflux = [$lfl]
$(spec.probe === nothing ? "harm = None" : "harm = mp.Harminv(mp.$(spec.probe[1]), mp.Vector3($(_pyf(spec.probe[2][1] - ctr[1])),$(_pyf(spec.probe[2][2] - ctr[2]))$(length(spec.probe[2]) > 2 ? "," * _pyf(spec.probe[2][3] - ctr[3]) : "")), fcen, df)")
sim.init_sim()
t1 = time.time()
if harm is None:
    sim.run($stop)
else:
    sim.run(mp.after_sources(harm), $stop)
t2 = time.time()
out = open("$outfile", "w")
def w(name, arr):
    arr = np.asarray(arr).ravel()
    if np.iscomplexobj(arr):
        out.write(name + "_re " + " ".join(repr(float(v)) for v in arr.real) + "\\n")
        out.write(name + "_im " + " ".join(repr(float(v)) for v in arr.imag) + "\\n")
    else:
        out.write(name + " " + " ".join(repr(float(v)) for v in arr) + "\\n")
w("freqs", mp.get_flux_freqs(mons[0]) if mons else np.linspace(fcen-df/2, fcen+df/2, nf))
for i, m in enumerate(mons):
    r = sim.get_eigenmode_coefficients(m, [1], eig_parity=$parity)
    w("ap%d" % i, r.alpha[0, :, 0]); w("am%d" % i, r.alpha[0, :, 1])
    w("flux%d" % i, mp.get_fluxes(m))
    if i == 0:
        fm = mp.get_flux_freqs(m); kc = nf // 2
        w("neff", [r.kdom[kc].x / fm[kc]])
for i, l in enumerate(lines):
    ez = np.array([sim.get_dft_array(l, mp.Ez, k) for k in range(nf)])   # [f, x]
    hx = np.array([sim.get_dft_array(l, mp.Hx, k) for k in range(nf)])
    (xs, ys, zs, ws) = sim.get_array_metadata(dft_cell=l)
    w("lx%d" % i, np.asarray(xs) + $(_pyf(ctr[1])))
    w("lez%d" % i, ez); w("lhx%d" % i, hx)   # [f, x] row-major -> x fastest
    w("lflux%d" % i, mp.get_fluxes(lflux[i]))
if harm is not None:
    w("hf", [m.freq for m in harm.modes]); w("hq", [m.Q for m in harm.modes]); w("ha", [abs(m.amp) for m in harm.modes])
w("cells", [np.prod([max(1, round(v * $(_pyf(spec.resolution)))) for v in ($(_pyf(sx)), $(_pyf(sy)), $(_pyf(sz)))])])
w("steps", [sim.timestep()])
w("t_setup", [t1 - t0]); w("t_run", [t2 - t1])
out.close()
"""
end

"""
    run_meep(spec; workdir=mktempdir(), threads=8, memguard_gb=25) -> SimResult

Write and run the MEEP script (OpenMP threads ≤ `threads`), under the repo memory guard
(julia/tools/memguard.sh) so MemAvailable stays above `memguard_gb`. With `reuse`, an
existing result in `workdir` produced by a byte-identical script is parsed instead of re-run.
"""
function run_meep(spec::SimSpec; workdir::AbstractString=mktempdir(), threads::Int=8, memguard_gb::Int=25, verbose::Bool=false,
                  reuse::Bool=true)
    out = joinpath(workdir, "meep_result.txt")
    py = joinpath(workdir, "meep_run.py")
    script = meep_script(spec; outfile=out)
    if reuse && isfile(py) && isfile(out) && read(py, String) == script && mtime(out) >= mtime(py)
        verbose && @info "run_meep: reusing $out (identical script)"
        return parse_meep(out, length(spec.mode_x), length(spec.line_y))
    end
    write(py, script)
    guard = normpath(joinpath(@__DIR__, "..", "..", "tools", "memguard.sh"))
    cmd = `$guard $memguard_gb -- $(meep_python()) $py`
    env = copy(ENV); env["OMP_NUM_THREADS"] = string(threads); env["OPENBLAS_NUM_THREADS"] = "1"
    delete!(env, "LD_LIBRARY_PATH")
    logf = joinpath(workdir, "meep.log")
    ok = success(pipeline(setenv(cmd, env); stdout=logf, stderr=logf))
    ok || error("MEEP run failed; see $logf")
    parse_meep(out, length(spec.mode_x), length(spec.line_y))
end

function parse_meep(path, nm, nl)
    d = Dict{String,Vector{Float64}}()
    for ln in eachline(path)
        parts = split(ln)
        d[parts[1]] = parse.(Float64, parts[2:end])
    end
    cx(n) = d[n*"_re"] .+ im .* d[n*"_im"]
    fs = d["freqs"]; nf = length(fs)
    r = SimResult(backend="meep", freqs=fs, cells=round(Int, d["cells"][1]), steps=round(Int, d["steps"][1]),
        t_setup=d["t_setup"][1], t_run=d["t_run"][1], neff=get(d, "neff", [NaN])[1])
    for i in 0:nm-1
        ap = cx("ap$i"); am = cx("am$i")
        # MEEP: |alpha|² and get_fluxes are Re∫E×H* (no ½); convert to ½Re∫E×H* (MagFDTD convention)
        push!(r.a_plus, ap); push!(r.a_minus, am); push!(r.mode_power, abs2.(ap) ./ 2); push!(r.flux, d["flux$i"] ./ 2)
    end
    if haskey(d, "hf")
        r.harminv = sort([(d["hf"][q], d["hq"][q], d["ha"][q]) for q in eachindex(d["hf"])]; by=first)
    end
    for i in 0:nl-1
        x = d["lx$i"]; nx = length(x)
        push!(r.line_x, x)
        push!(r.line_E, reshape(cx("lez$i"), nx, nf)); push!(r.line_H, reshape(cx("lhx$i"), nx, nf))
        push!(r.line_flux, d["lflux$i"] ./ 2)
    end
    r
end
