# pec.jl - proximity / dose correction: (a) rule engine, (b) iterative MC-forward imaging.
# (c), the trained surrogate, is in surrogate.jl (it needs Flux).
#
# All methods produce a per-pixel relative dose D (D = 1: nominal) on the pattern pixels of a
# window (D = 0 outside the pattern; pixels with partial coverage carry D x coverage, as the gray
# raster does), and are scored by the same forward model and by an independent direct MC.

# ---- boundary / nearest-edge bookkeeping -----------------------------------------------------------
"Boundary pixels of the binarised target (T >= 0.5 with a 4-neighbour below 0.5) and, for each,
the latent-image sample at the drawn edge: a list of (pixel, outward neighbour, edge offset in px)."
function boundary_probes(T::AbstractMatrix{Float64})
    n, m = size(T)
    B = Tuple{Int,Int,Int,Int,Float64}[]      # (i, j, io, jo, t) : edge at t (0..1) from (i,j) to (io,jo) centre
    for j in 1:m, i in 1:n
        T[i, j] >= 0.5 || continue
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            io, jo = i + di, j + dj
            (1 <= io <= n && 1 <= jo <= m) || continue
            T[io, jo] < 0.5 || continue
            fi = T[i, j]; fo = T[io, jo]
            # straight-edge estimate of the drawn edge along the step
            t = fi < 1 ? fi - 0.5 : 0.5 + fo
            push!(B, (i, j, io, jo, clamp(t, 0.0, 1.0)))
        end
    end
    return B
end

"For every pattern pixel, the index of its nearest boundary pixel (multi-source BFS, 8-connected)."
function nearest_boundary(T::AbstractMatrix{Float64}, B)
    n, m = size(T)
    owner = zeros(Int32, n, m)
    q = Vector{Tuple{Int,Int}}()
    pix = Dict{Tuple{Int,Int},Int32}()
    for (k, b) in enumerate(B)
        key = (b[1], b[2])
        haskey(pix, key) && continue
        pix[key] = Int32(k); owner[b[1], b[2]] = Int32(k); push!(q, key)
    end
    h = 1
    while h <= length(q)
        i, j = q[h]; h += 1
        o = owner[i, j]
        for dj in -1:1, di in -1:1
            (di == 0 && dj == 0) && continue
            a, b = i + di, j + dj
            (1 <= a <= n && 1 <= b <= m) || continue
            (T[a, b] > 0 && owner[a, b] == 0) || continue
            owner[a, b] = o; push!(q, (a, b))
        end
    end
    return owner, pix
end

"Latent value at each boundary probe (linear interpolation along the step)."
probe_values(L, B) = [(1 - b[5]) * L[b[1], b[2]] + b[5] * L[b[3], b[4]] for b in B]

"""
Mean latent value at each boundary PIXEL (over its outward probes); returns a vector indexed like B
but averaged per pixel (all probes of a pixel get the same value).
"""
function pixel_edge_values(L, B)
    v = probe_values(L, B)
    acc = Dict{Tuple{Int,Int},Tuple{Float64,Int}}()
    for (k, b) in enumerate(B)
        s, c = get(acc, (b[1], b[2]), (0.0, 0)); acc[(b[1], b[2])] = (s + v[k], c + 1)
    end
    return [acc[(b[1], b[2])][1] / acc[(b[1], b[2])][2] for b in B]
end

# ---- (b) iterative MC-forward PEC -------------------------------------------------------------------
"""
    pec_iterative(m, T; ctx, fog, iters=30, tol=2e-3, dmax=1.6, dmin=0.2, omega=1.0, D0=nothing)

Edge-equalising fixed point: every pattern pixel q takes the multiplicative update of its nearest
boundary pixel b(q),  D_q <- D_q (th / L_edge(b))^omega,  with L_edge the latent image at the drawn
edge computed by the forward model m (MC tables: kind = :tab).  Converged when
max |L_edge/th - 1| <= tol.  Doses are clamped to [dmin, dmax] (the gray range).
Returns (D, history, clamped, runtime).
"""
function pec_iterative(m::ExposureModel, T::AbstractMatrix{Float64}; ctx = nothing, fog = 0.0, iters = 30,
                       tol = 2e-3, dmax = 1.6, dmin = 0.2, omega = 1.0, D0 = nothing, mask_eval = nothing,
                       smooth_voronoi::Bool = false)
    t0 = time()
    n, k = size(T)
    B = boundary_probes(T)
    owner, _ = nearest_boundary(T, B)
    cv, cc = corners(T)
    cset = Set(vcat(cv, cc))
    # residual over boundary pixels that are not within 5 px of a corner (corner rounding is not
    # dose-correctable inside the gray range; those pixels may clamp)
    near_corner = falses(size(T))
    for (i, j) in cset, dj in -5:5, di in -5:5
        checkbounds(Bool, near_corner, i + di, j + dj) && (near_corner[i+di, j+dj] = true)
    end
    C = D0 === nothing ? ones(size(T)) : copy(D0)
    plan_s = Conv2Plan(m.Ks, n, k)
    plan_l = size(m.Kl, 1) > 1 ? Conv2Plan(m.Kl, cld(n, m.fc) + 2 * m.margin_c, cld(k, m.fc) + 2 * m.margin_c) : nothing
    hist = Float64[]
    nclamp = 0
    Fbuf = smooth_voronoi ? ones(n, k) : zeros(0, 0)
    Ftmp = smooth_voronoi ? ones(n, k) : zeros(0, 0)
    for it in 0:iters
        E, L = expose(m, C .* T; ctx = ctx, fog = fog, plan_s = plan_s, plan_l = plan_l)
        v = pixel_edge_values(L, B)
        r = -1.0
        @inbounds for k2 in eachindex(B)
            if !near_corner[B[k2][1], B[k2][2]] && (mask_eval === nothing || mask_eval[B[k2][1], B[k2][2]])
                d = abs(v[k2] / m.th - 1)
                d > r && (r = d)
            end
        end
        if r < 0.0
            # Purely curvilinear mask where every boundary pixel lies within 5 px of a staircase turn:
            # use all evaluated boundary pixels rather than returning r = 0 and halting prematurely.
            r = maximum((abs(v[k2] / m.th - 1) for k2 in eachindex(B)
                         if mask_eval === nothing || mask_eval[B[k2][1], B[k2][2]]); init = 0.0)
        end
        push!(hist, r)
        stalled = length(hist) >= 3 && abs(hist[end] - hist[end-1]) < 1e-4
        (r <= tol || it == iters || stalled) && break
        f = (m.th ./ max.(v, 1e-9)) .^ omega
        nclamp = 0
        if smooth_voronoi
            fill!(Fbuf, 1.0)
            @inbounds for j in axes(T, 2), i in axes(T, 1)
                o = owner[i, j]
                o != 0 && (Fbuf[i, j] = f[o])
            end
            # 4 Jacobi diffusion sweeps inside pattern interior (keeps boundary pixels pinned)
            for _ in 1:4
                @inbounds for j in 2:k-1, i in 2:n-1
                    if owner[i, j] != 0 && T[i, j] >= 0.999 && T[i-1, j] > 0 && T[i+1, j] > 0 && T[i, j-1] > 0 && T[i, j+1] > 0
                        Ftmp[i, j] = 0.25 * (Fbuf[i-1, j] + Fbuf[i+1, j] + Fbuf[i, j-1] + Fbuf[i, j+1])
                    else
                        Ftmp[i, j] = Fbuf[i, j]
                    end
                end
                Fbuf, Ftmp = Ftmp, Fbuf
            end
            @inbounds for j in axes(T, 2), i in axes(T, 1)
                owner[i, j] == 0 && continue
                c = C[i, j] * Fbuf[i, j]
                c > dmax && (c = dmax; nclamp += 1)
                c < dmin && (c = dmin; nclamp += 1)
                C[i, j] = c
            end
        else
            @inbounds for j in axes(T, 2), i in axes(T, 1)
                o = owner[i, j]
                o == 0 && continue
                c = C[i, j] * f[o]
                c > dmax && (c = dmax; nclamp += 1)
                c < dmin && (c = dmin; nclamp += 1)
                C[i, j] = c
            end
        end
    end
    return (D = C, hist = hist, clamped = nclamp, runtime = time() - t0)
end

"""
    pec_quantize_dither(D, T; dac_bits=4, dmax=1.6, passes=4, mode=:multipass_fs)

Quantize a continuous PEC dose map `D .* T` onto a `dac_bits`-bit multibeam blanker (levels 0..2^b-1)
using either nearest rounding (`:round`), spatial Floyd-Steinberg error diffusion (`:floyd_steinberg`),
or multi-pass temporal+spatial Sigma-Delta dithering (`:multipass_fs`, distributing quantization error
across `passes` writing passes so a 4-bit DAC achieves ~6-bit effective edge-dose accuracy).
"""
function pec_quantize_dither(D::AbstractMatrix{Float64}, T::AbstractMatrix{Float64};
                             dac_bits::Int = 4, dmax::Float64 = 1.6, passes::Int = 4,
                             mode::Symbol = :multipass_fs)
    n, m = size(D)
    levels = (1 << dac_bits) - 1
    Dw = D .* T
    step_p = dmax / (levels * passes)
    pass_maps = [zeros(n, m) for _ in 1:passes]
    if mode === :round
        step = dmax / levels
        Q = clamp.(round.(Dw ./ step), 0.0, Float64(levels)) .* step
        for p in 1:passes; pass_maps[p] .= Q ./ passes; end
        return (Dw_q = Q, pass_maps = pass_maps, rms_err = sqrt(mean((Q .- Dw) .^ 2)))
    end
    # Carry temporal quantization residual across passes + spatial Floyd-Steinberg within each pass
    rem = copy(Dw)
    buf = zeros(n, m)
    for p in 1:passes
        rem_passes = passes - p + 1
        buf .= rem ./ rem_passes
        qmap = pass_maps[p]
        @inbounds for j in 1:m
            irange = isodd(j) ? (1:n) : (n:-1:1)
            dir = isodd(j) ? 1 : -1
            for i in irange
                T[i, j] > 0 || continue
                val = buf[i, j]
                q = clamp(round(val / step_p), 0.0, Float64(levels)) * step_p
                qmap[i, j] = q
                if mode === :floyd_steinberg || mode === :multipass_fs
                    err = val - q
                    in_ = i + dir
                    if 1 <= in_ <= n && T[in_, j] > 0; buf[in_, j] += err * (7.0 / 16.0); end
                    if j < m
                        ip = i - dir
                        if 1 <= ip <= n && T[ip, j+1] > 0; buf[ip, j+1] += err * (3.0 / 16.0); end
                        if T[i, j+1] > 0; buf[i, j+1] += err * (5.0 / 16.0); end
                        if 1 <= in_ <= n && T[in_, j+1] > 0; buf[in_, j+1] += err * (1.0 / 16.0); end
                    end
                end
            end
        end
        rem .-= qmap
    end
    Q = sum(pass_maps)
    return (Dw_q = Q, pass_maps = pass_maps, rms_err = sqrt(mean((Q .- Dw) .^ 2)))
end

# ---- (a) rule engine -------------------------------------------------------------------------------
"""
Rule tables, calibrated once per (machine, stack) on synthetic 1-D line/space gratings and a few
corner / line-end test shapes (NOT on the evaluation frames):

  A(w, s): the short-range (r < rsplit) edge exposure of an infinite grating of lines of width w and
           spaces s, uniform dose 1, after beam + acid blur (line-spread function of the MC table);
  rho_l:   long-range density (long kernel of the MC table on the coarse grid);
  dose     D = th (1 + eta) / (A(w, s) + eta_l' rho_l) ... written per pixel with the local w, s;
  corners: x (1 + b_cvx) within r_c of a convex corner, x (1 - b_ccv) near a concave corner,
           x (1 + b_le) where two convex corners are within r_le (line end).
"""
struct RuleTable
    lw::Vector{Float64}     # log widths (nm)
    ls::Vector{Float64}     # log spaces (nm); last = isolated (1e6 nm)
    A::Matrix{Float64}
    kl_frac::Float64        # long-range share of the kernel energy (Kl / Ktot)
    b_cvx::Float64
    b_ccv::Float64
    b_le::Float64
    r_c::Float64            # nm
    r_le::Float64           # nm
    r_rule::Float64         # nm: A(w, s) covers r < r_rule; r_rule..rsplit is treated as a density
end
RuleTable(rt::RuleTable; b_cvx = rt.b_cvx, b_ccv = rt.b_ccv, b_le = rt.b_le) =
    RuleTable(rt.lw, rt.ls, rt.A, rt.kl_frac, b_cvx, b_ccv, b_le, rt.r_c, rt.r_le, rt.r_rule)

"Split the short kernel at radius r (nm): (core r < r, mid r >= r)."
function split_kernel(m::ExposureModel, r::Float64)
    R = (size(m.Ks, 1) - 1) ÷ 2
    core = copy(m.Ks); mid = copy(m.Ks)
    for j in -R:R, i in -R:R
        if hypot(i, j) * m.p < r
            mid[i+R+1, j+R+1] = 0
        else
            core[i+R+1, j+R+1] = 0
        end
    end
    return core, mid
end

"Line-spread function of the core kernel (r < r_rule) after the resist blur (fine pixels)."
function short_lsf(m::ExposureModel, r_rule::Float64)
    K = split_kernel(m, r_rule)[1]
    lsf = vec(sum(K, dims = 2)) ./ m.Ktot
    r = (length(lsf) - 1) ÷ 2
    # Gaussian resist blur on the 1-D profile
    s = m.sigma_res_px
    if s > 1e-3
        rg = ceil(Int, 4s)
        g = [0.5 * (erf_((i + 0.5) / (sqrt(2) * s)) - erf_((i - 0.5) / (sqrt(2) * s))) for i in -rg:rg]; g ./= sum(g)
        out = zeros(length(lsf) + 2rg)
        for (a, x) in enumerate(lsf), (b, y) in enumerate(g)
            out[a+b-1] += x * y
        end
        return out, r + rg
    end
    return lsf, r
end

"Short-range edge exposure of a grating (w, s) in nm at uniform dose 1 (fine-pixel sums)."
function grating_edge_exposure(lsf, r, p, w, s)
    # exposure at x = 0 (left edge of a line occupying [0, w)), lines repeat with period w + s
    period = w + s
    tot = 0.0
    for (k, v) in enumerate(lsf)
        x = (k - 1 - r) * p          # kernel offset nm (pixel centre); integrate pixel as a point
        # pattern indicator at position -x (convolution): inside a line?
        xx = -x
        u = mod(xx, period)
        # sub-pixel: fraction of the pixel [xx - p/2, xx + p/2) inside lines
        f = 0.0
        for q in 1:8
            uu = mod(xx - p / 2 + (q - 0.5) * p / 8, period)
            f += uu < w ? 1 / 8 : 0.0
        end
        tot += v * f
    end
    return tot
end

function calibrate_rules(m::ExposureModel; ws = exp.(range(log(20.0), log(8000.0), length = 28)),
                         ss = vcat(exp.(range(log(20.0), log(8000.0), length = 28)), 1e6), calib_shapes = true,
                         r_rule = 200.0)
    lsf, r = short_lsf(m, r_rule)
    A = [grating_edge_exposure(lsf, r, m.p, w, s) for w in ws, s in ss]
    klf = size(m.Kl, 1) > 1 ? sum(m.Kl) / m.Ktot : 0.0
    rt = RuleTable(log.(ws), log.(ss), A, klf, 0.0, 0.0, 0.0, 60.0, 400.0, r_rule)
    calib_shapes || return rt
    return calibrate_corners(m, rt)
end

function interp_A(rt::RuleTable, w, s)
    lw = clamp(log(max(w, 1.0)), rt.lw[1], rt.lw[end]); ls = clamp(log(max(s, 1.0)), rt.ls[1], rt.ls[end])
    i = clamp(searchsortedlast(rt.lw, lw), 1, length(rt.lw) - 1)
    j = clamp(searchsortedlast(rt.ls, ls), 1, length(rt.ls) - 1)
    a = (lw - rt.lw[i]) / (rt.lw[i+1] - rt.lw[i]); b = (ls - rt.ls[j]) / (rt.ls[j+1] - rt.ls[j])
    return (1 - a) * (1 - b) * rt.A[i, j] + a * (1 - b) * rt.A[i+1, j] + (1 - a) * b * rt.A[i, j+1] + a * b * rt.A[i+1, j+1]
end

"Local width and space (nm) of every pattern pixel: the narrower of the x and y runs, and the gap
on the same axis (the smaller of the two neighbouring gaps; 1e6 = open)."
function width_space(T::AbstractMatrix{Float64}, p)
    n, m = size(T)
    W = fill(1e6, n, m); S = fill(1e6, n, m)
    bin = T .>= 0.5
    for axis in 1:2
        L = axis == 1 ? m : n; N = axis == 1 ? n : m
        for q in 1:L
            v(k) = axis == 1 ? bin[k, q] : bin[q, k]
            cov(k) = axis == 1 ? T[k, q] : T[q, k]
            k = 1
            runs = Tuple{Int,Int}[]
            while k <= N
                if v(k)
                    a = k; while k <= N && v(k); k += 1; end
                    push!(runs, (a, k - 1))
                else
                    k += 1
                end
            end
            for (ri, (a, b)) in enumerate(runs)
                # sub-pixel width from the coverage of the end pixels
                w = (b - a + 1 - (2 - cov(a) - cov(b)) + (a > 1 ? cov(a - 1) : 0.0) + (b < N ? cov(b + 1) : 0.0)) * p
                gl = ri > 1 ? (a - runs[ri-1][2] - 1) * p : 1e6
                gr = ri < length(runs) ? (runs[ri+1][1] - b - 1) * p : 1e6
                s = min(gl, gr)
                (a == 1 && b == N) && (w = 1e6)   # run spans the whole window line: open
                for kk in a:b
                    i, j = axis == 1 ? (kk, q) : (q, kk)
                    if w < W[i, j]
                        W[i, j] = w; S[i, j] = s
                    end
                end
            end
        end
    end
    return W, S
end

"Convex and concave corner pixel lists of the binarised target."
function corners(T::AbstractMatrix{Float64})
    b = T .>= 0.5; n, m = size(b)
    at(i, j) = (1 <= i <= n && 1 <= j <= m) ? b[i, j] : false
    cvx = Tuple{Int,Int}[]; ccv = Tuple{Int,Int}[]
    for j in 1:m, i in 1:n
        if b[i, j]
            for (di, dj) in ((1, 1), (1, -1), (-1, 1), (-1, -1))
                if !at(i + di, j) && !at(i, j + dj)
                    push!(cvx, (i, j))
                elseif at(i + di, j) && at(i, j + dj) && !at(i + di, j + dj)
                    push!(ccv, (i, j))
                end
            end
        end
    end
    return cvx, ccv
end

"Count of points of list P within radius r (pixels) of every pixel (box-free disc stamp)."
function proximity_count(P, n, m, r)
    C = zeros(n, m); R = ceil(Int, r)
    for (i, j) in P
        for dj in -R:R, di in -R:R
            di * di + dj * dj <= r * r || continue
            a, b = i + di, j + dj
            (1 <= a <= n && 1 <= b <= m) && (C[a, b] += 1)
        end
    end
    return C
end

"""
    pec_rules(m, rt, T; ctx, fog, dmax, dmin) -> (D, runtime)

Rule engine: per pixel D = th (1+eta_tot) ... expressed in the normalised model:
L_edge ~ D * (A(w,s) + rho_l * klf + fog) must equal th, so D = th / (A + klf*rho_l + fog), times
the corner / line-end factors.  rho_l is the long-range density seen by the pixel (coarse grid,
from the pattern and the context, uniform dose).
"""
function pec_rules(m::ExposureModel, rt::RuleTable, T::AbstractMatrix{Float64}; ctx = nothing, fog = 0.0, dmax = 1.6, dmin = 0.2,
                   fog_additive::Bool = false)
    t0 = time()
    n, k = size(T)
    W, S = width_space(T, m.p)
    bg = long_range_background(m, T, ctx)              # long-range density term (normalised by Ktot)
    _, kmid = split_kernel(m, rt.r_rule)
    bg .+= conv2(T, kmid) ./ m.Ktot                     # mid-range (r_rule .. rsplit) density term
    cvx, ccv = corners(T)
    rc = rt.r_c / m.p; rle = rt.r_le / m.p
    Ccv = proximity_count(cvx, n, k, rc); Ccc = proximity_count(ccv, n, k, rc); Cle = proximity_count(cvx, n, k, rle)
    D = zeros(n, k)
    @inbounds for j in 1:k, i in 1:n
        T[i, j] > 0 || continue
        a = interp_A(rt, W[i, j], S[i, j])
        d = fog_additive ? max(m.th - fog, 0.0) / max(a + bg[i, j], 1e-6) : m.th / max(a + bg[i, j] + fog, 1e-6)
        d *= (1 + rt.b_cvx * min(Ccv[i, j], 1.0)) * (1 - rt.b_ccv * min(Ccc[i, j], 1.0)) * (1 + rt.b_le * (Cle[i, j] >= 2 ? 1.0 : 0.0))
        D[i, j] = clamp(d, dmin, dmax)
    end
    return (D = D, runtime = time() - t0)
end

"Calibrate the corner / line-end factors on synthetic shapes (L, T junction, line ends) by a 1-D
search each, minimising the corner-sample EPE rms of the forward model."
function calibrate_corners(m::ExposureModel, rt::RuleTable)
    p = m.p
    n = 192
    function shapes()
        S = Matrix{Float64}[]
        # L shape and line ends (widths 400 / 800 nm at 10 nm px)
        A = zeros(n, n); A[40:150, 40:80] .= 1; A[40:80, 40:150] .= 1; push!(S, A)
        B = zeros(n, n); B[30:160, 70:110] .= 1; push!(S, B)                       # line with two ends
        C = zeros(n, n); C[30:160, 60:120] .= 1; C[60:100, 120:170] .= 1; push!(S, C)  # T / jog
        return S
    end
    SS = shapes()
    function score(b_cvx, b_ccv, b_le)
        r2 = RuleTable(rt; b_cvx = b_cvx, b_ccv = b_ccv, b_le = b_le)
        tot = 0.0; cnt = 0
        for T in SS
            D = pec_rules(m, r2, T).D
            _, L = expose(m, D .* T)
            Sm = edge_samples(T; guard = 4)
            e = epe(L, Sm, m.th, p)
            for (i, s) in enumerate(Sm)
                (s.corner && !isnan(e[i])) || continue
                tot += e[i]^2; cnt += 1
            end
        end
        return cnt > 0 ? sqrt(tot / cnt) : 0.0
    end
    best = (0.0, 0.0, 0.0); bs = score(best...)
    for _ in 1:2
        for (ix, grid) in ((1, 0.0:0.05:0.6), (2, 0.0:0.05:0.4), (3, 0.0:0.05:0.5))
            for g in grid
                c = collect(best); c[ix] = g
                s = score(c...)
                s < bs && (bs = s; best = Tuple(c))
            end
        end
    end
    return RuleTable(rt; b_cvx = best[1], b_ccv = best[2], b_le = best[3])
end

# ---- independent check: direct MC image of a dose map -------------------------------------------------
mutable struct ImageTally
    img::Matrix{Float64}     # resist deposit (keV x weight) per pixel
    ox::Float64              # window origin (nm)
    oy::Float64
    p::Float64
    w::Float64               # current electron weight
    resist_nm::Float64
    nsteps::Int
end

# image-mode deposit: same sub-segment sampling as the radial tally
@inline function deposit!(T::ImageTally, st::Stack, x0, y0, z0, x1, y1, z1, dE, origin::Int, E0)
    tr = st.resist_nm
    (tr > 0 && min(z0, z1) < tr) || return
    L = sqrt((x1 - x0)^2 + (y1 - y0)^2 + (z1 - z0)^2)
    L <= 0 && return
    nseg = max(1, ceil(Int, L / 2.0))
    de = dE / nseg * T.w
    n, m = size(T.img)
    @inbounds for k in 1:nseg
        t = (k - 0.5) / nseg
        z = z0 + t * (z1 - z0)
        (0.0 <= z < tr) || continue
        i = floor(Int, (x0 + t * (x1 - x0) - T.ox) / T.p) + 1
        j = floor(Int, (y0 + t * (y1 - y0) - T.oy) / T.p) + 1
        (1 <= i <= n && 1 <= j <= m) && (T.img[i, j] += de)
    end
end

"""
    mc_image(st, E0, Dw, p; ne=2, beam_sigma_nm, seed) -> deposit map (keV per pixel, per unit dose)

Direct transport: every pixel with dose x coverage Dw > 0 launches `ne` electrons at stratified
positions inside the pixel, displaced by the Gaussian beam blur, each with weight Dw/ne.  The result
is normalised so that a large uniform pad at Dw = 1 reads 1 (divide by the per-electron resist
energy Ktot of the exposure model before use).
"""
function mc_image(st::Stack, E0::Float64, Dw::AbstractMatrix{Float64}, p::Float64; ne::Int = 2,
                  beam_sigma_nm::Float64 = 8.5, seed::Int = 7, Ecut = 0.05)
    n, m = size(Dw)
    cols = [j for j in 1:m if any(>(0), view(Dw, :, j))]
    groups = collect(Iterators.partition(cols, max(1, cld(length(cols), 2Threads.nthreads()))))
    imgs = [zeros(n, m) for _ in groups]
    Threads.@threads for gi in eachindex(groups)
      for j in groups[gi]
        rng = Xoshiro(seed * 7919 + j)
        T = ImageTally(imgs[gi], 0.0, 0.0, p, 1.0, st.resist_nm, 0)
        for i in 1:n
            w = Dw[i, j]
            w > 0 || continue
            for e in 1:ne
                # stratified inside the pixel (ne points on a jittered diagonal pattern)
                x = (i - 1 + (mod(e - 1, 2) + rand(rng)) / 2) * p + beam_sigma_nm * randn(rng)
                y = (j - 1 + (div(e - 1, 2) % 2 + rand(rng)) / 2) * p + beam_sigma_nm * randn(rng)
                T.w = w / ne
                track!(rng, T, st, E0; Ecut = Ecut, x0 = x, y0 = y)
            end
        end
      end
    end
    return sum(imgs)
end

# ---- window context (long-range dose outside the window) ------------------------------------------------
"""
    window_context(R, ox, oy, n, m; scale=4) -> (T, ctx, rho)

Target coverage T of the n x n fine window at mask-nm origin (ox, oy), and the coarse context map
(window + m.margin_c cells on each side, cell = p*fc) of dose x coverage outside the window.  The
context dose follows the classic long-range correction  D = th / (0.5 (1 - klf) + klf rho_l)
(Eisenmann/Chang: the short-range part sees half a plane at an edge), rho_l = long-kernel-weighted
density.  `rho` is rho_l on the coarse window cells (for reports).
"""
function window_context(R, ox::Float64, oy::Float64, n::Int, m::ExposureModel; scale = 4.0)
    T = coverage(R, ox, oy, n, n, m.p; scale = scale)
    size(m.Kl, 1) > 1 || return (T = T, ctx = nothing, rho = zeros(1, 1))
    c = m.p * m.fc; mg = m.margin_c; nc = n ÷ m.fc
    # density over window + 2 margins so rho_l is right at the context border too
    big = coverage(R, ox - 2mg * c, oy - 2mg * c, nc + 4mg, nc + 4mg, c; scale = scale)
    rho = conv2(big, m.Kl) ./ sum(m.Kl)
    klf = sum(m.Kl) / m.Ktot
    D = m.th ./ (0.5 * (1 - klf) .+ klf .* rho)
    ctx = (big .* D)[mg+1:mg+nc+2mg, mg+1:mg+nc+2mg]
    return (T = T, ctx = ctx, rho = rho[2mg+1:2mg+nc, 2mg+1:2mg+nc])
end
