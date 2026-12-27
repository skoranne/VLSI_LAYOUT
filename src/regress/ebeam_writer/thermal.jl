# thermal.jl - resist / substrate heating under a scanning multibeam column, plate heating,
# thermal expansion and image-placement error, neighbour-column crosstalk, throttle schedule.
#
# Local (field) scale: the column's beam field (W x W, all beams on in proportion to the pattern
# density) is a heat source moving at the stage speed v over a semi-infinite substrate with an
# adiabatic top surface (vacuum; radiation is negligible at these scales).  Absorbed power
# P = V * I * (1 - eta_E) (eta_E: backscattered energy fraction from the MC), deposited with the MC
# depth profile.  Steady state in the field frame (Rosenthal 1946 for a point source; image source
# for depth):
#   T = dP/(4 pi k) [exp(-v(xi+R1)/2a)/R1 + exp(-v(xi+R2)/2a)/R2],   a = k/(rho c_p),
#   xi = coordinate along the motion (ahead > 0), R1/R2 distances to the source and its image.
# Transient: superposition of the instantaneous half-space Green's function along the path
#   dT = 2 dQ / (rho c (4 pi a tau)^1.5) exp(-r^2 / 4 a tau)   (surface source, adiabatic surface).
# Surface in-plane displacement (Mindlin & Cheng 1950 nucleus of thermoelastic strain in a half-space):
# a point source dP at depth z' in steady state gives u = (1+nu) alpha dP/(2 pi k) * rho_vec/R,
# R = sqrt(rho^2 + z'^2): a radial field of magnitude <= u* = (1+nu) alpha P / (2 pi k), independent
# of the field size.  (The motion is neglected for the displacement: Peclet ~ 0.2.)
#
# Plate scale: thickness-averaged 2-D heat equation with radiative loss from both faces,
#   rho c h dT/dt = k h lap T - 2 h_r T + q,   h_r = 4 eps sigma T0^3,
# columns moving along their serpentine; plane-stress thermoelastic displacement of a free plate
#   u = (1+nu) alpha grad(phi), lap(phi) = dT  (free-space Green's function; edge corrections ignored).

const SIGMA_SB = 5.670374419e-8

Base.@kwdef struct Substrate
    name::String
    k::Float64          # W/m/K
    rho::Float64        # kg/m^3
    cp::Float64         # J/kg/K
    cte::Float64        # 1/K
    nu::Float64 = 0.17
    emissivity::Float64 = 0.9
end
substrate_ltem() = Substrate(name = "LTEM (ULE-type)", k = 1.31, rho = 2210.0, cp = 767.0, cte = 0.03e-6)
substrate_quartz() = Substrate(name = "fused silica", k = 1.38, rho = 2200.0, cp = 740.0, cte = 0.5e-6)
diffusivity(s::Substrate) = s.k / (s.rho * s.cp)

"Rosenthal: surface point source P (W) moving along +x at v (m/s); point (x, y, z) m relative to it."
function rosenthal(P, s::Substrate, v, x, y, z)
    a = diffusivity(s); R = sqrt(x^2 + y^2 + z^2)
    return P / (2pi * s.k * R) * exp(-v * (x + R) / (2a))
end
"Buried point source at depth zs (image method), steady moving frame; observation at (x, y, z)."
function moving_point(P, s::Substrate, v, x, y, z, zs)
    a = diffusivity(s)
    R1 = sqrt(x^2 + y^2 + (z - zs)^2); R2 = sqrt(x^2 + y^2 + (z + zs)^2)
    return P / (4pi * s.k) * (exp(-v * (x + R1) / (2a)) / R1 + exp(-v * (x + R2) / (2a)) / R2)
end

"""
Transient temperature at observation point (x, y, 0) (m, plate frame) at time t (s) for a surface
point source of power P switched on at t = 0 at the origin and moving along +x at v:
log-spaced quadrature in the delay tau of the instantaneous half-space Green's function.
"""
function moving_transient(P, s::Substrate, v, x, y, t; n = 4000)
    a = diffusivity(s); rc = s.rho * s.cp
    lo = log(1e-9); hi = log(t); h = (hi - lo) / n
    T = 0.0
    for k in 1:n
        tau = exp(lo + (k - 0.5) * h)
        xs = v * (t - tau)                # source position at time t - tau
        r2 = (x - xs)^2 + y^2
        T += 2P / (rc * (4pi * a * tau)^1.5) * exp(-r2 / (4a * tau)) * tau * h
    end
    return T
end

"Diffusion length sqrt(4 a t) (m) for a dwell time t (s)."
diffusion_length(s::Substrate, t) = sqrt(4diffusivity(s) * t)

"""
Depth layers of the deposited energy from an MC result: (z_m, fraction) with fractions summing to
the absorbed energy share (all deposits; resist and films included), merged into <= nl layers.
"""
function depth_layers(mc; nl = 14)
    ze = zedges(); d = mc.T.depz; tot = sum(d)
    zc = [k == 1 ? 0.5ze[2] : sqrt(ze[k] * ze[k+1]) for k in eachindex(d)]
    # merge consecutive bins into ~equal-energy layers
    cum = cumsum(d) ./ tot
    out = Tuple{Float64,Float64}[]; a = 1
    for q in 1:nl
        b = q == nl ? length(d) : max(a, searchsortedfirst(cum, q / nl))
        e = sum(d[a:b]); e > 0 && push!(out, (sum(d[a:b] .* zc[a:b]) / e * 1e-9, e / tot))
        a = b + 1; a > length(d) && break
    end
    return out
end

"""
    field_temperature(P, s, v, W; layers, nsrc=24, grid) -> (xs, ys, T, Tmax, Tfield_mean)

Steady temperature at the surface in the column frame for power P (W) spread uniformly over the
W x W field (m) with depth layers [(z, frac)], moving at v.  Evaluation grid: x in [-3W, 1.5W],
y in [-1.5W, 1.5W] (wake behind the field).  Tfield_mean: mean over the field (what the resist sees
on average while it is being exposed).
"""
function field_temperature(P, s::Substrate, v, W; layers = [(0.0, 1.0)], nsrc = 24, ngrid = 48)
    xs = range(-3W, 1.5W, length = round(Int, 4.5ngrid / 3)); ys = range(-1.5W, 1.5W, length = ngrid)
    d = W / nsrc
    src = [((i - 0.5) * d - W / 2, (j - 0.5) * d - W / 2) for i in 1:nsrc, j in 1:nsrc]
    dP = P / nsrc^2
    reg = d / sqrt(12)               # regularise the cell self-term (mean distance inside a cell)
    T = zeros(length(xs), length(ys))
    Threads.@threads for jy in eachindex(ys)
        y = ys[jy]
        for (ix, x) in enumerate(xs)
            acc = 0.0
            for (zs, f) in layers, (sx, sy) in src
                # cell self-term regularised through the depth (mean distance inside a cell)
                acc += f * moving_point(dP, s, v, x - sx, y - sy, 0.0, sqrt(zs^2 + reg^2))
            end
            T[ix, jy] = acc
        end
    end
    infield = [(i, j) for i in eachindex(xs), j in eachindex(ys) if abs(xs[i]) <= W / 2 && abs(ys[j]) <= W / 2]
    return (xs = collect(xs), ys = collect(ys), T = T, Tmax = maximum(T), Tfield = mean(T[i, j] for (i, j) in infield))
end

"""
Surface in-plane displacement (m) at points (x, y) from the steady field source (Mindlin nucleus,
motion neglected): u = (1+nu) alpha / (2 pi k) sum dP rho_vec / R.
Returns (ux, uy) arrays over the in-field grid and the in-field range (max - min of ux).
"""
function field_displacement(P, s::Substrate, W; layers = [(0.0, 1.0)], nsrc = 24, ngrid = 33)
    xs = range(-W / 2, W / 2, length = ngrid); ys = xs
    d = W / nsrc; dP = P / nsrc^2
    src = [((i - 0.5) * d - W / 2, (j - 0.5) * d - W / 2) for i in 1:nsrc, j in 1:nsrc]
    c = (1 + s.nu) * s.cte / (2pi * s.k)
    ux = zeros(ngrid, ngrid); uy = zeros(ngrid, ngrid)
    for (jy, y) in enumerate(ys), (ix, x) in enumerate(xs)
        ax = 0.0; ay = 0.0
        for (zs, f) in layers, (sx, sy) in src
            dx = x - sx; dy = y - sy
            R = sqrt(dx^2 + dy^2 + zs^2 + (d / sqrt(12))^2)
            ax += f * dP * dx / R; ay += f * dP * dy / R
        end
        ux[ix, jy] = c * ax; uy[ix, jy] = c * ay
    end
    return (xs = collect(xs), ux = ux, uy = uy, range_x = maximum(ux) - minimum(ux), ustar = c * P)
end

# ---- plate scale ------------------------------------------------------------------------------------
"""
    plate_transient(sub, pl, cols, traj, power_at; dx_mm=1.0, t_end, dt, sample_every)

2-D thickness-averaged plate (pl.size_mm square, pl.thick_mm) with radiative loss from both faces.
`traj(c, t)` -> (x_mm, y_mm, on::Bool) column position;  `power_at(x, y)` -> W absorbed at full
on.  Returns snapshots of dT and the placement samples (t, column, x, y, ux_nm, uy_nm) of the
plane-stress thermoelastic displacement at the writing position at write time.
"""
function plate_transient(sub::Substrate, pl, ncol::Int, traj, power_at; dx_mm = 1.0, t_end = 3600.0,
                         sample_dt = 30.0, T0 = 295.0, snapshots = Float64[])
    n = ceil(Int, pl.size_mm / dx_mm)
    dx = dx_mm * 1e-3; h = pl.thick_mm * 1e-3
    a = diffusivity(sub)
    dt = min(0.2 * dx^2 / a, 1.0)
    hr = 4 * sub.emissivity * SIGMA_SB * T0^3
    rch = sub.rho * sub.cp * h
    T = zeros(n, n); Tn = similar(T); Q = zeros(n, n)
    # displacement kernel (plane stress): grad phi = (1/2pi) int dT (r - r')/|r - r'|^2 dA'
    R = n
    gx = zeros(2R + 1, 2R + 1); gy = zeros(2R + 1, 2R + 1)
    for j in -R:R, i in -R:R
        (i == 0 && j == 0) && continue
        r2 = (i^2 + j^2) * dx^2
        gx[i+R+1, j+R+1] = i * dx / (2pi * r2) * dx^2
        gy[i+R+1, j+R+1] = j * dx / (2pi * r2) * dx^2
    end
    cu = (1 + sub.nu) * sub.cte
    samples = NamedTuple[]
    snaps = Dict{Float64,Matrix{Float64}}()
    t = 0.0; next_s = 0.0; nstep = 0
    Pin = 0.0; Elost = 0.0
    sn = sort(snapshots); si = 1
    while t < t_end
        # sources (preallocated Q avoids per-step heap allocations)
        fill!(Q, 0.0)
        for c in 1:ncol
            x, y, on = traj(c, t)
            on || continue
            i = clamp(floor(Int, x / dx_mm) + 1, 1, n); j = clamp(floor(Int, y / dx_mm) + 1, 1, n)
            p = power_at(x, y)
            Q[i, j] += p / dx^2           # W/m^2
            Pin += p * dt
        end
        @inbounds for j in 1:n, i in 1:n
            l = (i > 1 ? T[i-1, j] : T[i, j]) + (i < n ? T[i+1, j] : T[i, j]) + (j > 1 ? T[i, j-1] : T[i, j]) +
                (j < n ? T[i, j+1] : T[i, j]) - 4T[i, j]
            Tn[i, j] = T[i, j] + dt / rch * (sub.k * h * l / dx^2 - 2hr * T[i, j] + Q[i, j])
        end
        T, Tn = Tn, T
        Elost += 2hr * sum(T) * dx^2 * dt
        t += dt; nstep += 1
        while si <= length(sn) && t >= sn[si]
            snaps[sn[si]] = copy(T); si += 1
        end
        if t >= next_s
            Ux = conv2(T, gx) .* cu; Uy = conv2(T, gy) .* cu
            for c in 1:ncol
                x, y, on = traj(c, t)
                on || continue
                i = clamp(floor(Int, x / dx_mm) + 1, 1, n); j = clamp(floor(Int, y / dx_mm) + 1, 1, n)
                push!(samples, (t = t, col = c, x = x, y = y, ux = Ux[i, j] * 1e9, uy = Uy[i, j] * 1e9, T = T[i, j]))
            end
            next_s += sample_dt
        end
    end
    Estored = sub.rho * sub.cp * h * sum(T) * dx^2
    return (T = T, samples = samples, snaps = snaps, dt = dt, Ein = Pin, Elost = Elost, Estored = Estored)
end

"""
Remove the correctable placement terms (translation, rotation, isotropic magnification, i.e. a
4-parameter similarity; `affine=true`: 6-parameter affine) by least squares; returns the residual
3-sigma (nm) per axis and the fitted terms.
"""
function placement_residual(samples; affine = false)
    N = length(samples)
    N < 8 && return (res3s = NaN, raw3s = NaN)
    x = [s.x for s in samples]; y = [s.y for s in samples]
    ux = [s.ux for s in samples]; uy = [s.uy for s in samples]
    xm = mean(x); ym = mean(y); X = x .- xm; Y = y .- ym
    if affine
        A = hcat(ones(N), X, Y)
        cx = A \ ux; cy = A \ uy
        rx = ux .- A * cx; ry = uy .- A * cy
    else
        # [tx, ty, s, th]: ux = tx + s X - th Y ; uy = ty + s Y + th X
        M = zeros(2N, 4); b = vcat(ux, uy)
        M[1:N, 1] .= 1; M[1:N, 3] .= X; M[1:N, 4] .= -Y
        M[N+1:end, 2] .= 1; M[N+1:end, 3] .= Y; M[N+1:end, 4] .= X
        c = M \ b; r = b .- M * c
        rx = r[1:N]; ry = r[N+1:end]
    end
    return (res3s = 3 * sqrt(mean(vcat(rx, ry) .^ 2)), res3s_x = 3std(rx), res3s_y = 3std(ry),
            raw3s = 3 * sqrt(mean(vcat(ux .- mean(ux), uy .- mean(uy)) .^ 2)), rx = rx, ry = ry)
end

# ---- throttle schedule ----------------------------------------------------------------------------------
"""
    throttle_schedule(dT_frame, dT_limit) -> (factor, extra_time_fraction)

dT_frame[c, k]: predicted local temperature rise of column c while writing its k-th frame at full
speed.  Since the absorbed power and hence dT scale with the stage speed (fixed dose), the frame
must be written at speed factor f = min(1, dT_limit / dT).  Shared stage: every column moves with
the slowest one, f_k = min_c f[c, k].  Disable-and-revisit: a hot frame is blanked (column
disabled) and rewritten in a later slow pass.  Returns both schedules and their write-time cost.
"""
function throttle_schedule(dT_frame::AbstractMatrix{Float64}, dT_limit::Float64)
    nc, nk = size(dT_frame)
    f = [min(1.0, dT_limit / max(dT_frame[c, k], 1e-30)) for c in 1:nc, k in 1:nk]
    fshared = [minimum(f[:, k]) for k in 1:nk]
    t_shared = sum(1 ./ fshared) / nk - 1                 # extra time, fraction of the nominal
    hot = [any(f[c, k] < 1 for c in 1:nc) for k in 1:nk]
    # revisit: frames with f < 1 skipped and rewritten later at speed f (per column, columns in parallel)
    t_revisit = maximum(sum(1 / f[c, k] for k in 1:nk if f[c, k] < 1; init = 0.0) for c in 1:nc) / nk
    return (factor = f, shared = fshared, extra_shared = t_shared, extra_revisit = t_revisit,
            hot_frames = count(hot), disabled = count(<(1), f))
end

"""
    throttle_schedule_rosenthal(P_frame, sub, v0, W, dT_limit; layers=[(0.0, 1.0)])

Nonlinear Rosenthal thermal throttling: at fixed dose, absorbed power scales as P(f) = f * P0,
while the Peclet number Pe = v*W/(2*a) also drops with f, increasing thermal soak per watt.
Solves T_field(f * P0, f * v0) <= dT_limit by bisection per frame (exact vs linear approximation).
"""
function throttle_schedule_rosenthal(P_frame::AbstractMatrix{Float64}, sub::Substrate, v0::Float64, W::Float64,
                                     dT_limit::Float64; layers = [(0.0, 1.0)], nsrc::Int = 8, ngrid::Int = 16)
    nc, nk = size(P_frame)
    f = ones(nc, nk)
    dT0 = zeros(nc, nk)
    for k in 1:nk, c in 1:nc
        P0 = P_frame[c, k]
        P0 <= 0 && continue
        t_full = field_temperature(P0, sub, v0, W; layers = layers, nsrc = nsrc, ngrid = ngrid).Tfield
        dT0[c, k] = t_full
        if t_full > dT_limit
            lo, hi = 0.01, 1.0
            for _ in 1:18
                mid = 0.5 * (lo + hi)
                tm = field_temperature(mid * P0, sub, mid * v0, W; layers = layers, nsrc = nsrc, ngrid = ngrid).Tfield
                if tm > dT_limit; hi = mid; else; lo = mid; end
            end
            f[c, k] = lo
        end
    end
    fshared = [minimum(f[:, k]) for k in 1:nk]
    t_shared = sum(1 ./ fshared) / nk - 1
    t_revisit = maximum(sum(1 / f[c, k] for k in 1:nk if f[c, k] < 1; init = 0.0) for c in 1:nc) / nk
    return (factor = f, shared = fshared, extra_shared = t_shared, extra_revisit = t_revisit,
            dT_full = dT0, hot_frames = count(<(1), fshared), disabled = count(<(1), f))
end
