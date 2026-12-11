# Yee FDTD with CPML, KernelAbstractions kernels (CPU / CUDA backends), eigenmode
# sources, and DFT plane monitors.

using KernelAbstractions
const KA = KernelAbstractions

# ---------------------------------------------------------------- CPML profiles
"""
CPML coefficients along one axis, for integer-point and half-point positions.
σ(d) = σmax (d/L)^m, κ(d) = 1 + (κmax-1)(d/L)^m, α(d) = αmax (1 - d/L).
"""
function cpml_axis(n::Int, npml::Int, dx::Float64, dt::Float64; m=3, κmax=1.0, αmax=0.1, R0=1e-8, active=true)
    L = npml * dx
    σmax = -(m + 1) * log(R0) / (2L)          # impedance 1 (normalised units)
    function coef(pos)                         # pos in cells from the integer point 1 (0-based)
        d = 0.0
        if active && npml > 0
            lo = npml - pos; hi = pos - (n - 1 - npml)
            d = max(lo, hi, 0.0) * dx
        end
        d = min(d, L)
        σ = σmax * (d / max(L, eps()))^m; κ = 1 + (κmax - 1) * (d / max(L, eps()))^m
        α = αmax * (1 - d / max(L, eps()))
        b = exp(-(σ / κ + α) * dt)
        c = σ == 0 ? 0.0 : σ / (σ * κ + κ^2 * α) * (b - 1)
        (b, c, 1 / κ)
    end
    ie = [coef(i - 1.0) for i in 1:n]      # integer points (E derivatives)
    ih = [coef(i - 0.5) for i in 1:n]      # half points    (H derivatives)
    (be=first.(ie), ce=getindex.(ie, 2), ke=last.(ie), bh=first.(ih), ch=getindex.(ih, 2), kh=last.(ih))
end

# ---------------------------------------------------------------- kernels
@kernel function _update_H!(Hx, Hy, Hz, @Const(Ex), @Const(Ey), @Const(Ez),
    Pxy, Pxz, Pyz, Pyx, Pzx, Pzy,
    @Const(bx), @Const(cx), @Const(kx), @Const(by), @Const(cy), @Const(ky), @Const(bz), @Const(cz), @Const(kz),
    dtdx, nx, ny, nz)
    i, j, k = @index(Global, NTuple)
    T = eltype(Hx)
    @inbounds begin
        ex = Ex[i, j, k]; ey = Ey[i, j, k]; ez = Ez[i, j, k]
        dyEz = (j < ny ? Ez[i, j+1, k] : zero(T)) - ez
        dxEz = (i < nx ? Ez[i+1, j, k] : zero(T)) - ez
        dxEy = (i < nx ? Ey[i+1, j, k] : zero(T)) - ey
        dyEx = (j < ny ? Ex[i, j+1, k] : zero(T)) - ex
        if nz > 1
            dzEy = (k < nz ? Ey[i, j, k+1] : zero(T)) - ey
            dzEx = (k < nz ? Ex[i, j, k+1] : zero(T)) - ex
        else
            dzEy = zero(T); dzEx = zero(T)
        end
        # Hx -= dt (∂y Ez - ∂z Ey)
        p1 = zero(T); if cy[j] != 0; p1 = by[j] * Pxy[i, j, k] + cy[j] * dyEz; Pxy[i, j, k] = p1; end
        p2 = zero(T); if cz[k] != 0; p2 = bz[k] * Pxz[i, j, k] + cz[k] * dzEy; Pxz[i, j, k] = p2; end
        Hx[i, j, k] -= dtdx * (dyEz * ky[j] + p1 - dzEy * kz[k] - p2)
        # Hy -= dt (∂z Ex - ∂x Ez)
        p3 = zero(T); if cz[k] != 0; p3 = bz[k] * Pyz[i, j, k] + cz[k] * dzEx; Pyz[i, j, k] = p3; end
        p4 = zero(T); if cx[i] != 0; p4 = bx[i] * Pyx[i, j, k] + cx[i] * dxEz; Pyx[i, j, k] = p4; end
        Hy[i, j, k] -= dtdx * (dzEx * kz[k] + p3 - dxEz * kx[i] - p4)
        # Hz -= dt (∂x Ey - ∂y Ex)
        p5 = zero(T); if cx[i] != 0; p5 = bx[i] * Pzx[i, j, k] + cx[i] * dxEy; Pzx[i, j, k] = p5; end
        p6 = zero(T); if cy[j] != 0; p6 = by[j] * Pzy[i, j, k] + cy[j] * dyEx; Pzy[i, j, k] = p6; end
        Hz[i, j, k] -= dtdx * (dxEy * kx[i] + p5 - dyEx * ky[j] - p6)
    end
end

@kernel function _update_E!(Ex, Ey, Ez, @Const(Hx), @Const(Hy), @Const(Hz), @Const(ix), @Const(iy), @Const(iz),
    Pxy, Pxz, Pyz, Pyx, Pzx, Pzy,
    @Const(bx), @Const(cx), @Const(kx), @Const(by), @Const(cy), @Const(ky), @Const(bz), @Const(cz), @Const(kz),
    dtdx, nx, ny, nz)
    i, j, k = @index(Global, NTuple)
    T = eltype(Ex)
    @inbounds begin
        hx = Hx[i, j, k]; hy = Hy[i, j, k]; hz = Hz[i, j, k]
        dyHz = hz - (j > 1 ? Hz[i, j-1, k] : zero(T))
        dxHz = hz - (i > 1 ? Hz[i-1, j, k] : zero(T))
        dxHy = hy - (i > 1 ? Hy[i-1, j, k] : zero(T))
        dyHx = hx - (j > 1 ? Hx[i, j-1, k] : zero(T))
        if nz > 1
            dzHy = hy - (k > 1 ? Hy[i, j, k-1] : zero(T))
            dzHx = hx - (k > 1 ? Hx[i, j, k-1] : zero(T))
        else
            dzHy = zero(T); dzHx = zero(T)
        end
        # Ex += dt/ε (∂y Hz - ∂z Hy)
        p1 = zero(T); if cy[j] != 0; p1 = by[j] * Pxy[i, j, k] + cy[j] * dyHz; Pxy[i, j, k] = p1; end
        p2 = zero(T); if cz[k] != 0; p2 = bz[k] * Pxz[i, j, k] + cz[k] * dzHy; Pxz[i, j, k] = p2; end
        Ex[i, j, k] += dtdx * ix[i, j, k] * (dyHz * ky[j] + p1 - dzHy * kz[k] - p2)
        # Ey += dt/ε (∂z Hx - ∂x Hz)
        p3 = zero(T); if cz[k] != 0; p3 = bz[k] * Pyz[i, j, k] + cz[k] * dzHx; Pyz[i, j, k] = p3; end
        p4 = zero(T); if cx[i] != 0; p4 = bx[i] * Pyx[i, j, k] + cx[i] * dxHz; Pyx[i, j, k] = p4; end
        Ey[i, j, k] += dtdx * iy[i, j, k] * (dzHx * kz[k] + p3 - dxHz * kx[i] - p4)
        # Ez += dt/ε (∂x Hy - ∂y Hx)
        p5 = zero(T); if cx[i] != 0; p5 = bx[i] * Pzx[i, j, k] + cx[i] * dxHy; Pzx[i, j, k] = p5; end
        p6 = zero(T); if cy[j] != 0; p6 = by[j] * Pzy[i, j, k] + cy[j] * dyHx; Pzy[i, j, k] = p6; end
        Ez[i, j, k] += dtdx * iz[i, j, k] * (dxHy * kx[i] + p5 - dyHx * ky[j] - p6)
    end
end

# add amp*profile to a plane x = i0 of field F (profile is (ny,nz))
@kernel function _add_plane_x!(F, @Const(P), i0, amp)
    j, k = @index(Global, NTuple)
    @inbounds F[i0, j, k] += amp * P[j, k]
end

# DFT accumulation on an x-normal plane: E at plane i0, H averaged over planes i0-1, i0
@kernel function _dft_x!(D1, D2, D3, D4, @Const(Ey), @Const(Ez), @Const(Hy), @Const(Hz), i0, @Const(om), tE, tH, w)
    j, k, f = @index(Global, NTuple)
    @inbounds begin
        pe = cis(om[f] * tE) * w; ph = cis(om[f] * tH) * w
        D1[j, k, f] += Ey[i0, j, k] * pe
        D2[j, k, f] += Ez[i0, j, k] * pe
        D3[j, k, f] += (Hy[i0-1, j, k] + Hy[i0, j, k]) / 2 * ph
        D4[j, k, f] += (Hz[i0-1, j, k] + Hz[i0, j, k]) / 2 * ph
    end
end
# y-normal plane at E index j0: Ez, Ex at j0; Hx, Hz averaged over j0-1, j0
@kernel function _dft_y!(D1, D2, D3, D4, @Const(Ez), @Const(Ex), @Const(Hx), @Const(Hz), j0, @Const(om), tE, tH, w)
    i, k, f = @index(Global, NTuple)
    @inbounds begin
        pe = cis(om[f] * tE) * w; ph = cis(om[f] * tH) * w
        D1[i, k, f] += Ez[i, j0, k] * pe
        D2[i, k, f] += Ex[i, j0, k] * pe
        D3[i, k, f] += (Hx[i, j0-1, k] + Hx[i, j0, k]) / 2 * ph
        D4[i, k, f] += (Hz[i, j0-1, k] + Hz[i, j0, k]) / 2 * ph
    end
end

# ---------------------------------------------------------------- simulation object
"Gaussian-pulse time profile with centre frequency f0 and bandwidth df (MEEP-like)."
struct GaussianPulse
    f0::Float64
    fwidth::Float64
    cutoff::Float64
end
GaussianPulse(f0, fwidth; cutoff=5.0) = GaussianPulse(f0, fwidth, cutoff)
_width(p::GaussianPulse) = 1 / p.fwidth
_t0(p::GaussianPulse) = p.cutoff * _width(p)
"Real source amplitude at time t."
(p::GaussianPulse)(t) = (τ = _width(p); exp(-((t - _t0(p)) / τ)^2 / 2) * cos(2pi * p.f0 * (t - _t0(p))))
"Spectrum of the pulse at frequency f (complex, positive-frequency half)."
pulse_spectrum(p::GaussianPulse, f) = (τ = _width(p); τ * sqrt(2pi) / 2 * exp(-(2pi * (f - p.f0) * τ)^2 / 2) * cis(2pi * f * _t0(p)))

"Eigenmode (equivalence-principle) source on an x-normal plane."
struct ModeSource{A}
    i0::Int
    dir::Int                   # +1: launch toward +x
    pulse::GaussianPulse
    Jy::A; Jz::A               # on Ey / Ez at plane i0
    My::A; Mz::A               # on Hy / Hz, split over planes i0-1 and i0
    mode::Mode
end

"DFT plane monitor."
mutable struct PlaneMonitor{A}
    axis::Symbol               # :x or :y
    idx::Int
    freqs::Vector{Float64}
    D::NTuple{4,A}             # x: (Ey, Ez, Hy, Hz); y: (Ez, Ex, Hx, Hz)
    om::Any                    # device angular frequencies (Float64)
end

mutable struct Simulation{T,A3,A1,B}
    grid::Grid
    backend::B
    dt::Float64
    E::NTuple{3,A3}
    H::NTuple{3,A3}
    inv::NTuple{3,A3}
    PE::NTuple{6,A3}
    PH::NTuple{6,A3}
    pml_e::NTuple{9,A1}        # bx cx kx by cy ky bz cz kz (integer points)
    pml_h::NTuple{9,A1}
    sources::Vector{Any}
    monitors::Vector{Any}
    step::Int
    npml::Int
    probes::Vector{Any}
end

"""
    Simulation(grid, inv_eps; backend=CPU(), T=Float32, courant=0.5, npml=20)

Allocate fields on `backend` (KernelAbstractions backend; `CUDABackend()` with CUDA.jl
loaded). `inv_eps` = (ix, iy, iz) host arrays from `inv_eps_2d` / `inv_eps_3d`.
"""
function Simulation(g::Grid, inv_eps::NTuple{3}; backend=KA.CPU(), T::Type=Float32, courant=0.5, npml::Int=20,
                    pml_kw=(;))
    dt = courant * g.dx
    dev(a) = (b = KA.allocate(backend, T, size(a)); copyto!(b, T.(a)); b)
    zer() = KA.zeros(backend, T, g.nx, g.ny, g.nz)
    E = (zer(), zer(), zer()); H = (zer(), zer(), zer())
    inv = (dev(inv_eps[1]), dev(inv_eps[2]), dev(inv_eps[3]))
    PE = ntuple(_ -> zer(), 6); PH = ntuple(_ -> zer(), 6)
    ax = cpml_axis(g.nx, npml, g.dx, dt; pml_kw...)
    ay = cpml_axis(g.ny, npml, g.dx, dt; pml_kw...)
    az = cpml_axis(g.nz, npml, g.dx, dt; active=g.nz > 1, pml_kw...)
    pe = Tuple(dev(v) for v in (ax.be, ax.ce, ax.ke, ay.be, ay.ce, ay.ke, az.be, az.ce, az.ke))
    ph = Tuple(dev(v) for v in (ax.bh, ax.ch, ax.kh, ay.bh, ay.ch, ay.kh, az.bh, az.ch, az.kh))
    Simulation{T,typeof(E[1]),typeof(pe[1]),typeof(backend)}(g, backend, dt, E, H, inv, PE, PH, pe, ph, Any[], Any[], 0, npml, Any[])
end

"Host copies of the inverse ε arrays."
inv_host(s::Simulation) = Tuple(Array(a) for a in s.inv)

"""
    add_mode_source!(sim, x, f0, fwidth; pol=:TE, dir=+1, mode=nothing, yspan=nothing, zspan=nothing)

Eigenmode source on the x-normal plane nearest to x. The mode is solved on the plane's
ε (1D in 2D runs, semi-vectorial 2D in 3D) at f0 unless given. J = x̂×H, M = -x̂×E
(both scaled by 1/Δ as surface currents) launch a wave toward `dir`. `yspan`/`zspan`
(um) restrict the source/mode to a transverse window (e.g. to exclude substrate modes).
"""
function add_mode_source!(sim::Simulation{T}, x::Real, f0::Real, fwidth::Real; pol::Symbol=:TE, dir::Int=+1,
                          mode=nothing, cutoff=5.0, yspan=nothing, zspan=nothing) where {T}
    g = sim.grid; i0 = xindex(g, x)
    m = mode === nothing ? solve_mode(sim, i0, f0; pol=pol, yspan=yspan, zspan=zspan) : mode
    s = dir                                # backward launch flips H
    Δ = g.dx
    dev(a) = (b = KA.allocate(sim.backend, T, size(a)); copyto!(b, T.(a)); b)
    # J = x̂ × H  -> Jy = -Hz, Jz = Hy ;  M = -x̂ × E -> My = Ez, Mz = -Ey
    Jy = -s .* real.(m.Hz) ./ Δ; Jz = s .* real.(m.Hy) ./ Δ
    My = real.(m.Ez) ./ Δ; Mz = -real.(m.Ey) ./ Δ
    src = ModeSource(i0, dir, GaussianPulse(f0, fwidth; cutoff=cutoff), dev(Jy), dev(Jz), dev(My), dev(Mz), m)
    push!(sim.sources, src)
    src
end

"""
Solve the mode of the x-normal plane at E-index i0 (uses the FDTD ε there), optionally
only inside the transverse window `yspan` (× `zspan` in 3D), zero outside.
"""
function solve_mode(sim::Simulation, i0::Int, f::Real; pol::Symbol=:TE, nguess=nothing, yspan=nothing, zspan=nothing)
    g = sim.grid
    ix, iy, iz = inv_host(sim)
    jr = yspan === nothing ? (1:g.ny) : (max(1, yindex(g, yspan[1])):min(g.ny, yindex(g, yspan[2])))
    kr = (zspan === nothing || is2d(g)) ? (1:g.nz) : (max(1, zindex(g, zspan[1])):min(g.nz, zindex(g, zspan[2])))
    if is2d(g)
        ex = 1 ./ Float64.(ix[i0, jr, 1]); ey = 1 ./ Float64.(iy[i0, jr, 1]); ez = 1 ./ Float64.(iz[i0, jr, 1])
        m = mode_1d(ex, ey, ez, g.dx, f; pol=pol)
    else
        ey = 1 ./ Float64.(iy[i0, jr, kr])
        m = nguess === nothing ? mode_2d(ey, g.dx, f) : mode_2d(ey, g.dx, f; nguess=nguess)
    end
    emb(a) = (b = zeros(ComplexF64, g.ny, g.nz); b[jr, kr] .= a; b)
    Mode(m.neff, m.f, emb(m.Ey), emb(m.Ez), emb(m.Hy), emb(m.Hz))
end

"""
    add_monitor!(sim, axis, pos, freqs) -> PlaneMonitor

DFT monitor on the plane `axis` (:x or :y) nearest to coordinate `pos` (um).
"""
function add_monitor!(sim::Simulation{T}, axis::Symbol, pos::Real, freqs::AbstractVector) where {T}
    g = sim.grid; nf = length(freqs)
    idx = axis === :x ? xindex(g, pos) : yindex(g, pos)
    n1 = axis === :x ? g.ny : g.nx
    D = ntuple(_ -> KA.zeros(sim.backend, ComplexF64, n1, g.nz, nf), 4)   # FP64 accumulators
    om = KA.allocate(sim.backend, Float64, nf); copyto!(om, 2pi .* collect(Float64, freqs))
    m = PlaneMonitor(axis, idx, collect(Float64, freqs), D, om)
    push!(sim.monitors, m); m
end

"Advance `nsteps` steps. DFT monitors are accumulated every `dft_every` steps."
function step!(sim::Simulation{T}, nsteps::Int; dft_every::Int=1) where {T}
    g = sim.grid; be = sim.backend
    kH = _update_H!(be); kE = _update_E!(be); kadd = _add_plane_x!(be)
    kdx = _dft_x!(be); kdy = _dft_y!(be)
    nd = (g.nx, g.ny, g.nz)
    dtdx = T(sim.dt / g.dx)
    Ex, Ey, Ez = sim.E; Hx, Hy, Hz = sim.H
    for _ in 1:nsteps
        n = sim.step
        tE = n * sim.dt                       # E is at t = n dt
        # magnetic currents at t = n dt
        for s in sim.sources
            a = T(-sim.dt * s.pulse(tE) / 2)
            kadd(Hy, s.My, s.i0 - 1, a; ndrange=(g.ny, g.nz)); kadd(Hy, s.My, s.i0, a; ndrange=(g.ny, g.nz))
            kadd(Hz, s.Mz, s.i0 - 1, a; ndrange=(g.ny, g.nz)); kadd(Hz, s.Mz, s.i0, a; ndrange=(g.ny, g.nz))
        end
        kH(Hx, Hy, Hz, Ex, Ey, Ez, sim.PH..., sim.pml_h..., dtdx, g.nx, g.ny, g.nz; ndrange=nd)
        kE(Ex, Ey, Ez, Hx, Hy, Hz, sim.inv..., sim.PE..., sim.pml_e..., dtdx, g.nx, g.ny, g.nz; ndrange=nd)
        tJ = (n + 0.5) * sim.dt
        for s in sim.sources
            # E -= dt/ε J : multiply by the local 1/ε on the plane
            a = T(-sim.dt * s.pulse(tJ))
            _add_current!(sim, Ey, s.Jy, sim.inv[2], s.i0, a)
            _add_current!(sim, Ez, s.Jz, sim.inv[3], s.i0, a)
        end
        sim.step += 1
        for p in sim.probes
            if sim.step % p.every == 0 && p.n < length(p.buf)
                p.n += 1
                _probe!(be)(p.buf, p.field, p.i, p.j, p.k, p.n; ndrange=1)
            end
        end
        if !isempty(sim.monitors) && sim.step % dft_every == 0
            tEn = sim.step * sim.dt; tHn = (sim.step - 0.5) * sim.dt
            w = sim.dt * dft_every
            for m in sim.monitors
                if m.axis === :x
                    kdx(m.D..., Ey, Ez, Hy, Hz, m.idx, m.om, tEn, tHn, w; ndrange=(g.ny, g.nz, length(m.freqs)))
                else
                    kdy(m.D..., Ez, Ex, Hx, Hz, m.idx, m.om, tEn, tHn, w; ndrange=(g.nx, g.nz, length(m.freqs)))
                end
            end
        end
    end
    KA.synchronize(be)
    sim
end

@kernel function _add_cur!(F, @Const(P), @Const(I), i0, amp)
    j, k = @index(Global, NTuple)
    @inbounds F[i0, j, k] += amp * P[j, k] * I[i0, j, k]
end
_add_current!(sim, F, P, I, i0, a) = _add_cur!(sim.backend)(F, P, I, i0, a; ndrange=(sim.grid.ny, sim.grid.nz))

"Current simulation time."
simtime(sim::Simulation) = sim.step * sim.dt

"Maximum |field| over an x-normal plane (decay probe)."
function plane_max(sim::Simulation, i0::Int)
    m = 0.0
    for F in (sim.E..., sim.H...)
        m = max(m, Float64(maximum(abs, view(F, i0:i0, :, :))))
    end
    m
end

"""
    run!(sim; until=nothing, decay_plane=nothing, decay_by=1e-4, check_every=2000,
         min_time=0, max_time=Inf, dft_every=1, verbose=false)

Run for a fixed time (`until`) or until the peak field on x-plane `decay_plane` has
dropped below `decay_by` × its running maximum (checked every `check_every` steps, after
the sources have turned off and after `min_time`).
"""
function run!(sim::Simulation; until=nothing, decay_plane=nothing, decay_by=1e-4, check_every::Int=2000,
              min_time=0.0, max_time=Inf, dft_every::Int=1, verbose::Bool=false)
    if until !== nothing
        n = round(Int, until / sim.dt) - sim.step
        n > 0 && step!(sim, n; dft_every=dft_every)
        return sim
    end
    toff = maximum((2 * _t0(s.pulse) for s in sim.sources); init=0.0)
    peak = 0.0
    while true
        step!(sim, check_every; dft_every=dft_every)
        v = plane_max(sim, decay_plane)
        peak = max(peak, v)
        t = simtime(sim)
        verbose && @info "t=$(round(t, digits=1)) field=$(v) peak=$(peak)"
        (t > toff && t > min_time && v <= decay_by * peak) && break
        t > max_time && (@warn "run!: max_time reached before decay"; break)
    end
    sim
end

# ---------------------------------------------------------------- analysis
"Host DFT arrays of a monitor."
monitor_fields(m::PlaneMonitor) = Tuple(Array{ComplexF64}(a) for a in m.D)

"""
Net flux through an x- (or y-) monitor per frequency: Re ∫ (E × H*)·n̂ /2 (n̂ = +x / +y).
"""
function flux(sim::Simulation, m::PlaneMonitor)
    D1, D2, D3, D4 = monitor_fields(m)
    dA = is2d(sim.grid) ? sim.grid.dx : sim.grid.dx^2
    nf = length(m.freqs)
    # x: (Ey Hz* - Ez Hy*); y: (Ez Hx* - Ex Hz*)
    if m.axis === :x
        [real(sum(D1[:, :, f] .* conj.(D4[:, :, f])) - sum(D2[:, :, f] .* conj.(D3[:, :, f]))) * dA / 2 for f in 1:nf]
    else
        [real(sum(D1[:, :, f] .* conj.(D3[:, :, f])) - sum(D2[:, :, f] .* conj.(D4[:, :, f]))) * dA / 2 for f in 1:nf]
    end
end

"""
    mode_coefficients(sim, m::PlaneMonitor, mode_of_f) -> (a_plus, a_minus, P)

Forward/backward amplitudes of a mode in an x-monitor (MEEP convention):
a± = (∫E×Hm* ± ∫Em*×H)·x̂ / (2N), N = ∫Em×Hm*·x̂; `mode_of_f(f)` returns a `Mode`
(normalised N = 1). Power in the mode is |a±|² N / 2 with N = 1 → |a±|²/2.
"""
function mode_coefficients(sim::Simulation, m::PlaneMonitor, mode_of_f::Function)
    m.axis === :x || throw(ArgumentError("x monitors only"))
    D1, D2, D3, D4 = monitor_fields(m)
    dA = is2d(sim.grid) ? sim.grid.dx : sim.grid.dx^2
    ap = ComplexF64[]; am = ComplexF64[]
    for (fi, f) in enumerate(m.freqs)
        md = mode_of_f(f)
        Ey = D1[:, :, fi]; Ez = D2[:, :, fi]; Hy = D3[:, :, fi]; Hz = D4[:, :, fi]
        c1 = cross_x(Ey, Ez, conj.(md.Hy), conj.(md.Hz)) * dA          # ∫ E × Hm*
        c2 = cross_x(conj.(md.Ey), conj.(md.Ez), Hy, Hz) * dA          # ∫ Em* × H
        Nm = real(cross_x(md.Ey, md.Ez, conj.(md.Hy), conj.(md.Hz))) * dA
        push!(ap, (c1 + c2) / (2Nm)); push!(am, (c1 - c2) / (2Nm))
    end
    ap, am
end

# ---------------------------------------------------------------- point probes
@kernel function _probe!(buf, @Const(F), i, j, k, n)
    @inbounds buf[n] = F[i, j, k]
end

"Time-series probe of one field component at one grid point (device buffer)."
mutable struct Probe{A}
    comp::Symbol
    field::Any
    i::Int; j::Int; k::Int
    every::Int
    buf::A
    n::Int
end

"""
    add_probe!(sim, comp, (x, y[, z]); every=10, nmax=200_000) -> Probe

Record field `comp` (:Ex … :Hz) at the grid point nearest to the position every `every`
steps (sample times `every*dt*n`, H fields lag by dt/2).
"""
function add_probe!(sim::Simulation{T}, comp::Symbol, pos; every::Int=10, nmax::Int=200_000) where {T}
    g = sim.grid
    F = Dict(:Ex => sim.E[1], :Ey => sim.E[2], :Ez => sim.E[3], :Hx => sim.H[1], :Hy => sim.H[2], :Hz => sim.H[3])[comp]
    i = xindex(g, pos[1]); j = yindex(g, pos[2]); k = length(pos) > 2 ? zindex(g, pos[3]) : 1
    p = Probe(comp, F, i, j, k, every, KA.zeros(sim.backend, T, nmax), 0)
    push!(sim.probes, p); p
end

"Probe samples and their times."
function probe_series(sim::Simulation, p::Probe)
    v = Float64.(Array(p.buf)[1:p.n])
    off = p.comp in (:Hx, :Hy, :Hz) ? -0.5 : 0.0
    t = [(n * p.every + off) * sim.dt for n in 1:p.n]
    t, v
end

"""
    harminv(t, x; fcen, df, tmin=t[1], nmodes=30, decim=nothing) -> Vector{(f, Q, amp)}

Harmonic inversion of a ringing real time series in the band fcen ± df/2 (like MEEP's
Harminv): mix down to baseband, low-pass by block averaging, decimate, then fit damped
complex exponentials with the matrix-pencil method. Returns modes sorted by frequency
with f inside the band; Q = f / (2 decay rate) with x ∝ exp(-2π f t / (2Q)).
"""
function harminv(t::Vector{Float64}, x::Vector{Float64}; fcen::Real, df::Real, tmin::Real=t[1], nmodes::Int=30)
    sel = t .>= tmin
    t = t[sel]; x = x[sel]
    dts = t[2] - t[1]
    y = x .* cis.(-2pi * fcen .* t)                    # baseband
    # low-pass: two cascaded length-m moving averages (triangle, sinc² response) to suppress
    # the image at -2 fcen, then decimate to an interval Δ with Nyquist ≥ df
    Δ = 1 / (2.5 * df)
    m = max(1, floor(Int, Δ / dts))
    ma(v) = (c = cumsum([zero(eltype(v)); v]); [(c[i+m] - c[i]) / m for i in 1:length(v)-m+1])
    yy = ma(ma(y))
    z = yy[1:m:end]
    h = m * dts
    N = length(z); L = N ÷ 3
    Y = [z[r+c-1] for r in 1:N-L, c in 1:L+1]
    F = svd(Y)
    sv = F.S
    M = min(nmodes, count(sv .> sv[1] * 1e-6), L)
    V = conj.(F.V[:, 1:M])        # Y = U S Vᴴ: the shift-invariant rows are those of Vᴴ
    V1 = V[1:end-1, :]; V2 = V[2:end, :]
    λ = eigvals(pinv(V1) * V2)
    out = NTuple{3,Float64}[]
    # amplitudes by least squares
    A = [λi^(n - 1) for n in 1:N, λi in λ]
    a = A \ z
    for (q, λi) in enumerate(λ)
        ω = angle(λi) / h; γ = -log(abs(λi)) / h
        f = fcen + ω / (2pi)
        abs(f - fcen) > df / 2 && continue
        # block averaging attenuates by sinc; undo for the amplitude estimate
        push!(out, (f, γ > 0 ? 2pi * f / (2γ) : Inf, abs(a[q])))
    end
    sort(out; by=first)
end
