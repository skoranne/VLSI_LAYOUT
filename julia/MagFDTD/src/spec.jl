# A backend-neutral simulation description, consumed both by the native FDTD (`run_fdtd`)
# and by the MEEP connector (`run_meep`), so the two see the same geometry, sources,
# monitors and frequencies.

"""
    SimSpec(; structure, xr, yr, zr=nothing, resolution, dpml=1.0, fcen, df, nfreq,
              pol=:TE, source_x, source_dir=+1, mode_x=Float64[], line_y=[],
              decay_x=nothing, decay_by=1e-4, until=nothing, courant=0.5)

* `structure`: `Planar` (2D/2.5D, or x–z side view) or `Stacked` (3D)
* `xr, yr (, zr)`: domain extents (um), including the PML of thickness `dpml`
* frequencies: `nfreq` points uniformly over [fcen - df/2, fcen + df/2] (MEEP convention)
* `pol`: :TE (Hz, in-plane E) or :TM (Ez out of plane) for 2D; ignored in 3D (quasi-TE)
* `mode_x`: x positions of x-normal mode monitors (mode coefficients)
* `mode_yspan` / `mode_zspan`: transverse window (um) of the eigenmode source and of the
  monitor modes (default: the domain without PML); used e.g. to exclude substrate modes
* `line_y`: y-normal DFT lines `(y, x0, x1)` (e.g. above a grating)
* stop: `until` (time) or field decay at x-plane `decay_x` by `decay_by`
"""
Base.@kwdef struct SimSpec
    structure::Union{Planar,Stacked}
    xr::NTuple{2,Float64}
    yr::NTuple{2,Float64}
    zr::Union{Nothing,NTuple{2,Float64}} = nothing
    resolution::Float64
    dpml::Float64 = 1.0
    fcen::Float64
    df::Float64
    nfreq::Int = 51
    pol::Symbol = :TE
    source_x::Float64
    source_dir::Int = +1
    mode_x::Vector{Float64} = Float64[]
    mode_yspan::Union{Nothing,NTuple{2,Float64}} = nothing   # transverse window of source + mode monitors
    mode_zspan::Union{Nothing,NTuple{2,Float64}} = nothing
    line_y::Vector{NTuple{3,Float64}} = NTuple{3,Float64}[]
    probe::Union{Nothing,Tuple} = nothing        # (comp::Symbol, (x, y[, z])) for harmonic inversion
    probe_every::Int = 10
    decay_x::Union{Nothing,Float64} = nothing
    decay_by::Float64 = 1e-4
    until::Union{Nothing,Float64} = nothing
    max_time::Float64 = 1e5
    courant::Float64 = 0.5
end

freqs(s::SimSpec) = s.nfreq == 1 ? [s.fcen] : collect(range(s.fcen - s.df / 2, s.fcen + s.df / 2; length=s.nfreq))

"Transverse (y, z) window of sources / mode monitors: given span or the non-PML domain."
function mode_window(s::SimSpec)
    ys = s.mode_yspan === nothing ? (s.yr[1] + s.dpml, s.yr[2] - s.dpml) : s.mode_yspan
    zs = s.zr === nothing ? nothing : (s.mode_zspan === nothing ? (s.zr[1] + s.dpml, s.zr[2] - s.dpml) : s.mode_zspan)
    ys, zs
end

"Grid of a spec."
grid(s::SimSpec) = Grid(s.xr, s.yr, 1 / s.resolution; zr=s.zr)

"Common result container."
Base.@kwdef mutable struct SimResult
    backend::String
    freqs::Vector{Float64}
    a_plus::Vector{Vector{ComplexF64}} = Vector{ComplexF64}[]    # per mode monitor
    a_minus::Vector{Vector{ComplexF64}} = Vector{ComplexF64}[]
    mode_power::Vector{Vector{Float64}} = Vector{Float64}[]      # |a+|² in power units
    flux::Vector{Vector{Float64}} = Vector{Float64}[]            # per mode monitor (net +x)
    line_x::Vector{Vector{Float64}} = Vector{Float64}[]          # per line monitor: x coords
    line_E::Vector{Matrix{ComplexF64}} = Matrix{ComplexF64}[]    # out-of-plane E (Ez) [x, f]
    line_H::Vector{Matrix{ComplexF64}} = Matrix{ComplexF64}[]    # in-plane H along x (Hx) [x, f]
    line_flux::Vector{Vector{Float64}} = Vector{Float64}[]
    harminv::Vector{NTuple{3,Float64}} = NTuple{3,Float64}[]      # (f, Q, |amp|) from the probe
    neff::Float64 = NaN
    cells::Int = 0
    steps::Int = 0
    t_setup::Float64 = 0.0
    t_run::Float64 = 0.0
end
"Throughput in cell-updates per second (MEEP: Yee cells × time steps / run time)."
mcells_per_s(r::SimResult) = r.cells * r.steps / r.t_run / 1e6

"""
    run_fdtd(spec; backend=CPU(), T=Float32, s=8, dft_every=:auto, verbose=false) -> SimResult

Run the native FDTD for a spec. `backend` is any KernelAbstractions backend
(`CUDABackend()` after `using CUDA`). DFT monitors accumulate every `dft_every` steps;
`:auto` samples ≥ 20 times per period of the highest frequency (the source is band
limited, so this is exact to < 1e-4 in |T| while saving most of the FP64 DFT cost).
"""
function run_fdtd(spec::SimSpec; backend=KA.CPU(), T::Type=Float32, s::Int=8, dft_every::Union{Int,Symbol}=:auto, verbose::Bool=false, smoothing::Bool=true)
    t0 = time()
    g = grid(spec)
    npml = round(Int, spec.dpml * spec.resolution)
    inv = spec.structure isa Planar ? inv_eps_2d(spec.structure, g; s=s, smoothing=smoothing) : inv_eps_3d(spec.structure, g; s=s)
    sim = Simulation(g, inv; backend=backend, T=T, courant=spec.courant, npml=npml)
    if dft_every === :auto
        # ≥ 20 samples per period of the highest monitored frequency (band-limited signal)
        dft_every = max(1, floor(Int, 1 / (20 * (spec.fcen + spec.df / 2) * sim.dt)))
    end
    fs = freqs(spec)
    ys, zs = mode_window(spec)
    src = add_mode_source!(sim, spec.source_x, spec.fcen, spec.df; pol=spec.pol, dir=spec.source_dir, yspan=ys, zspan=zs)
    mons = [add_monitor!(sim, :x, x, fs) for x in spec.mode_x]
    lmons = [add_monitor!(sim, :y, y, fs) for (y, _, _) in spec.line_y]
    prb = spec.probe === nothing ? nothing :
          add_probe!(sim, spec.probe[1], spec.probe[2]; every=spec.probe_every,
                     nmax=ceil(Int, (spec.until === nothing ? spec.max_time : spec.until) / sim.dt / spec.probe_every) + 10)
    # modes at each monitor (per frequency), solved on the monitor plane
    modecache = [Dict{Float64,Mode}() for _ in mons]
    KA.synchronize(backend)
    t1 = time()
    if spec.until !== nothing
        run!(sim; until=spec.until, dft_every=dft_every)
    else
        dx = spec.decay_x === nothing ? spec.mode_x[end] : spec.decay_x
        run!(sim; decay_plane=xindex(g, dx), decay_by=spec.decay_by, max_time=spec.max_time, dft_every=dft_every, verbose=verbose)
    end
    t2 = time()
    res = SimResult(backend=string(typeof(backend)), freqs=fs, neff=src.mode.neff, cells=ncells(g), steps=sim.step,
        t_setup=t1 - t0, t_run=t2 - t1)
    for (mi, m) in enumerate(mons)
        mf = f -> get!(() -> solve_mode(sim, m.idx, f; pol=spec.pol, yspan=ys, zspan=zs), modecache[mi], f)
        ap, am = mode_coefficients(sim, m, mf)
        push!(res.a_plus, ap); push!(res.a_minus, am)
        push!(res.mode_power, abs2.(ap) ./ 2)
        push!(res.flux, flux(sim, m))
    end
    if prb !== nothing
        t, v = probe_series(sim, prb)
        res.harminv = harminv(t, v; fcen=spec.fcen, df=spec.df, tmin=2 * 5.0 / spec.df)   # after the source (t0 = 5/df)
    end
    for (li, m) in enumerate(lmons)
        y, xa, xb = spec.line_y[li]
        D1, D2, D3, D4 = monitor_fields(m)
        ia = xindex(g, xa); ib = xindex(g, xb)
        push!(res.line_x, [xcoord(g, i) for i in ia:ib])
        push!(res.line_E, D1[ia:ib, 1, :]); push!(res.line_H, D3[ia:ib, 1, :])
        push!(res.line_flux, flux(sim, m))
    end
    res
end

"""
    gaussian_overlap(x, Ez, Hx, f; x0, w0, θ, n) -> Vector{Float64} (power per frequency)

Power coupled into a tilted Gaussian beam travelling in +y (code) direction from DFT
fields on a y-normal line (out-of-plane Ez, in-plane Hx). The beam: Ez = exp(-(x-x0)²/w0²)
exp(i k n sinθ x), Hx = n cosθ Ez (plane-wave impedance). Coefficient a =
(∫E×Hg* + ∫Eg*×H)·ŷ / (2N), P = |a|² N / 2, with (A×B)·ŷ = A_z B_x for Ex = Hz = 0.
"""
function gaussian_overlap(x::Vector{Float64}, Ez::Matrix{ComplexF64}, Hx::Matrix{ComplexF64}, fs::Vector{Float64};
                          x0, w0, θ, n)
    dxl = x[2] - x[1]
    P = Float64[]
    for (fi, f) in enumerate(fs)
        k = 2pi * f
        Eg = exp.(-((x .- x0) ./ w0) .^ 2) .* cis.(k * n * sind(θ) .* x)
        Hg = n * cosd(θ) .* Eg
        c1 = sum(Ez[:, fi] .* conj.(Hg)) * dxl
        c2 = sum(conj.(Eg) .* Hx[:, fi]) * dxl
        N = real(sum(Eg .* conj.(Hg))) * dxl
        a = (c1 + c2) / (2N)
        push!(P, abs2(a) * N / 2)
    end
    P
end
