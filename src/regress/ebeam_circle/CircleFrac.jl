# CircleFrac.jl - circular-shot fracturing for an e-beam mask writer.
#
# Adapts "Fracturing-aware Curvilinear ILT via Circular E-beam Mask Writer"
# (Zhang, Zheng, Chen, Zhu, Xu, Yu, DAC'24, doi:10.1145/3649329.3655926) from optical
# lithography to e-beam mask writing:
#   * forward model: dose D = rendered circular shots; exposure E = (Gf*D + eta*Gb*D)/(1+eta)
#     (the 2-Gaussian PSF of src/db/db_multibeam_writer.cpp); printed image Z = [E > th].
#   * CircleRule (Algorithm 1): connected regions -> Zhang-Suen skeleton -> DFS over the
#     8-neighbour skeleton graph, a centre every m steps -> radius by cover rate.
#   * CircleOpt (Sec. 4.2): (x,y,r,q) tuples, straight-through estimator (eqs. 7-9), sigmoid
#     window (eq. 10), max combine (eq. 11), hand-written gradients (eqs. 12-14, argmax only),
#     per-circle aggregation window (eq. 16), L1 sparsity on q (eq. 17), keep q > 0.5.
# Dependency-free (LinearAlgebra, Printf, Statistics stdlibs only); gradients are written by hand
# and checked against finite differences in test_circlefrac.jl.
#
# Units: the optimiser works in pixel units; pixel (i,j) (1-based) has its centre at
# (ox + (i-0.5)p, oy + (j-0.5)p) nm.  Circles are Circle(x, y, r, q) in pixel units unless a
# function says nm.
module CircleFrac

using LinearAlgebra, Printf, Statistics

export Grid, Circle, mrc_penalty!, mrc_repair, EModel, OptCfg, make_target, TARGETS, components, zhang_suen, circle_rule,
       cover_rate, pick_radius, rect_fracture, row_runs, exposures, mask_loss_grad, render_soft,
       circle_grads!, circle_opt, render_exact, epe_samples, metrics, evaluate, mrc_check,
       write_time_s, to_nm, to_px, write_shots_csv, read_shots_csv, write_target_tsv,
       read_target_tsv, write_oasis, pixel_pec, ste, ste_mask, sig

# ================================ grid and targets ====================================
struct Grid
    nx::Int; ny::Int
    p::Float64                  # pixel size (nm)
    ox::Float64; oy::Float64    # nm coordinate of the lower-left corner of pixel (1,1)
end
x_nm(g::Grid, x) = g.ox + (x - 0.5) * g.p
y_nm(g::Grid, y) = g.oy + (y - 0.5) * g.p
x_px(g::Grid, x) = (x - g.ox) / g.p + 0.5
y_px(g::Grid, y) = (y - g.oy) / g.p + 0.5

struct Circle
    x::Float64; y::Float64; r::Float64; q::Float64
end
to_nm(g::Grid, c::Circle) = Circle(x_nm(g, c.x), y_nm(g, c.y), c.r * g.p, c.q)
to_px(g::Grid, c::Circle) = Circle(x_px(g, c.x), y_px(g, c.y), c.r / g.p, c.q)

"Boolean target from a predicate inside(x_nm, y_nm) sampled at pixel centres."
function raster(g::Grid, inside)
    T = zeros(Bool, g.nx, g.ny)
    for j in 1:g.ny, i in 1:g.nx
        T[i, j] = inside(x_nm(g, i), y_nm(g, j))
    end
    return T
end

function seg_dist(x, y, ax, ay, bx, by)
    dx, dy = bx - ax, by - ay
    t = clamp(((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy), 0.0, 1.0)
    return hypot(x - ax - t * dx, y - ay - t * dy)
end
polyline_dist(x, y, pts) = minimum(seg_dist(x, y, pts[k]..., pts[k+1]...) for k in 1:length(pts)-1)

# SKY130 LI1 generator of src/regress/ebeam_mc/{ebeam_mc,sky130_ebeam_flow}.jl (synthetic_sky130("LI1")).
function sky130_li1_boxes()
    boxes = NTuple{4,Float64}[]
    for y in 0:340:3400, x in 0:460:4600
        push!(boxes, (x, y, x + 170, y + 1000))
        ((x ÷ 460 + y ÷ 340) % 3 == 0) && push!(boxes, (x + 170, y + 420, x + 420, y + 590))
    end
    return boxes
end

const TARGETS = ("disc", "ring", "sbend", "sraf", "li1")

"""
    make_target(name; p=4.0) -> (Grid, T::Matrix{Bool})

Synthetic curvilinear mask targets (mask-scale nm):
disc (R 120), ring (120..200), sbend (80 nm line along y = 120 tanh(x/120)), sraf (40 x 160 nm
capsule + 60 x 36 nm ellipse) and li1 (a 940 x 920 nm window of the SKY130 LI1 generator used by
the existing e-beam flow; rectilinear, cut at the window edge).
"""
function make_target(name::AbstractString; p::Float64 = 4.0)
    if name == "disc"
        g = Grid(round(Int, 512 / p), round(Int, 512 / p), p, -256.0, -256.0)
        return g, raster(g, (x, y) -> x^2 + y^2 <= 120.0^2)
    elseif name == "ring"
        g = Grid(round(Int, 560 / p), round(Int, 560 / p), p, -280.0, -280.0)
        return g, raster(g, (x, y) -> 120.0^2 <= x^2 + y^2 <= 200.0^2)
    elseif name == "sbend"
        pts = [(x, 120.0 * tanh(x / 120.0)) for x in -300.0:5.0:300.0]
        g = Grid(round(Int, 800 / p), round(Int, 480 / p), p, -400.0, -240.0)
        return g, raster(g, (x, y) -> polyline_dist(x, y, pts) <= 40.0)
    elseif name == "sraf"
        g = Grid(round(Int, 400 / p), round(Int, 256 / p), p, -200.0, -128.0)
        return g, raster(g, (x, y) -> seg_dist(x, y, -130.0, 0.0, -10.0, 0.0) <= 20.0 ||
                                      ((x - 90.0) / 30.0)^2 + (y / 18.0)^2 <= 1.0)
    elseif name == "li1"
        boxes = sky130_li1_boxes()
        wx0, wy0, wx1, wy1 = -40.0, 380.0, 900.0, 1300.0
        g = Grid(round(Int, (wx1 - wx0 + 120) / p), round(Int, (wy1 - wy0 + 120) / p), p, wx0 - 60, wy0 - 60)
        inside(x, y) = wx0 <= x <= wx1 && wy0 <= y <= wy1 &&
                       any(b -> b[1] <= x <= b[3] && b[2] <= y <= b[4], boxes)
        return g, raster(g, inside)
    end
    error("unknown target $name (have $(join(TARGETS, ", ")))")
end

# ================================ connected regions ===================================
# 8-neighbour offsets; the order is part of the algorithm (DFS push order) and is mirrored in
# the C++ fracture=circle mode of db_multibeam_writer so both give the same shots.
const NB8 = ((1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1))

"8-connected labelling, ids assigned in column-major scan order."
function components(A::AbstractMatrix{Bool})
    nx, ny = size(A)
    lab = zeros(Int32, nx, ny); n = 0
    stack = Tuple{Int,Int}[]
    for j in 1:ny, i in 1:nx
        (A[i, j] && lab[i, j] == 0) || continue
        n += 1; lab[i, j] = n; push!(stack, (i, j))
        while !isempty(stack)
            a, b = pop!(stack)
            for (dx, dy) in NB8
                u, v = a + dx, b + dy
                if 1 <= u <= nx && 1 <= v <= ny && A[u, v] && lab[u, v] == 0
                    lab[u, v] = n; push!(stack, (u, v))
                end
            end
        end
    end
    return lab, n
end

"""
Zhang-Suen thinning (CACM 27(3), 1984). Neighbours P2..P9 run clockwise from north,
with y up: P2=(i,j+1), P3=(i+1,j+1), P4=(i+1,j), ..., P9=(i-1,j+1).
"""
function zhang_suen(A::AbstractMatrix{Bool})
    nx, ny = size(A)
    S = zeros(Bool, nx + 2, ny + 2); S[2:nx+1, 2:ny+1] .= A
    del = Tuple{Int,Int}[]
    while true
        changed = false
        for step in 1:2
            empty!(del)
            for j in 2:ny+1, i in 2:nx+1
                S[i, j] || continue
                p2 = S[i, j+1]; p3 = S[i+1, j+1]; p4 = S[i+1, j]; p5 = S[i+1, j-1]
                p6 = S[i, j-1]; p7 = S[i-1, j-1]; p8 = S[i-1, j]; p9 = S[i-1, j+1]
                B = p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9
                (2 <= B <= 6) || continue
                seq = (p2, p3, p4, p5, p6, p7, p8, p9, p2)
                tr = 0
                for k in 1:8
                    (!seq[k] && seq[k+1]) && (tr += 1)
                end
                tr == 1 || continue
                if step == 1
                    ((p2 & p4 & p6) || (p4 & p6 & p8)) && continue
                else
                    ((p2 & p4 & p8) || (p2 & p6 & p8)) && continue
                end
                push!(del, (i, j))
            end
            for (i, j) in del
                S[i, j] = false
            end
            changed |= !isempty(del)
        end
        changed || break
    end
    return S[2:nx+1, 2:ny+1]
end

# ================================ CircleRule (Algorithm 1) =============================
"Cover rate |C(u,r) ∩ A_id| / |C(u,r)| with C the lattice disc (pixels outside the grid count in |C|)."
function cover_rate(lab::AbstractMatrix{Int32}, id::Integer, ux::Int, uy::Int, r::Int)
    nx, ny = size(lab); tot = 0; inA = 0; r2 = r * r
    for b in -r:r, a in -r:r
        a * a + b * b <= r2 || continue
        tot += 1
        u, v = ux + a, uy + b
        (1 <= u <= nx && 1 <= v <= ny && lab[u, v] == id) && (inA += 1)
    end
    return inA / tot
end

"""
    pick_radius(lab, id, ux, uy, rmin, rmax, Icov, rule) -> r (0 = no circle)

Algorithm 1 lines 19-23 scan r = rmin..rmax and stop at the first r whose cover rate is < Icov.
* rule = :paper   - literal reading: add the circle at that first failing r (it spills more than
                    1-Icov outside the shape), and add nothing if no r fails up to rmax.
* rule = :largest - default: the largest r of the leading run with cover rate >= Icov (one step
                    before the literal radius); rmax if no r fails; rmin if even rmin fails
                    (sub-MRC feature: keep it at the minimum shot size rather than drop it).
"""
function pick_radius(lab, id, ux::Int, uy::Int, rmin::Int, rmax::Int, Icov::Float64, rule::Symbol)
    for r in rmin:rmax
        if cover_rate(lab, id, ux, uy, r) < Icov
            rule === :paper && return r
            return max(rmin, r - 1)
        end
    end
    return rule === :paper ? 0 : rmax
end

"""
    circle_rule(T; m, rmin, rmax, Icov=0.9, rule=:largest) -> Vector{Circle} (pixel units)

Algorithm 1. m, rmin, rmax in pixels. Deterministic: the paper's random start point is replaced by
the first skeleton endpoint (8-degree <= 1) in column-major order, else the first skeleton pixel; a
region whose skeleton thins to nothing uses its pixel nearest the centroid; skeleton pieces not
reached from the start (not expected, Zhang-Suen keeps connectivity) get their own DFS.
"""
function circle_rule(T::AbstractMatrix{Bool}; m::Int, rmin::Int, rmax::Int, Icov::Float64 = 0.9,
                     rule::Symbol = :largest)
    m >= 1 && 1 <= rmin <= rmax || error("need m >= 1 and 1 <= rmin <= rmax")
    lab, n = components(T)
    nx, ny = size(T)
    bb = [[typemax(Int), typemax(Int), 0, 0] for _ in 1:n]
    for j in 1:ny, i in 1:nx
        id = lab[i, j]; id == 0 && continue
        b = bb[id]; b[1] = min(b[1], i); b[2] = min(b[2], j); b[3] = max(b[3], i); b[4] = max(b[4], j)
    end
    out = Circle[]
    stack = Tuple{Int,Int,Int}[]
    for id in 1:n
        i0, j0, i1, j1 = bb[id]
        A = [lab[i, j] == id for i in i0:i1, j in j0:j1]
        S = zhang_suen(A)
        if !any(S)
            ci = 0.0; cj = 0.0; cnt = 0
            for jj in axes(A, 2), ii in axes(A, 1)
                A[ii, jj] && (ci += ii; cj += jj; cnt += 1)
            end
            ci /= cnt; cj /= cnt
            best = (Inf, 0, 0)
            for jj in axes(A, 2), ii in axes(A, 1)
                A[ii, jj] || continue
                d = (ii - ci)^2 + (jj - cj)^2
                d < best[1] && (best = (d, ii, jj))
            end
            S[best[2], best[3]] = true
        end
        sx, sy = size(S)
        V = zeros(Bool, sx, sy)
        while true
            start = (0, 0)
            for jj in 1:sy, ii in 1:sx          # first unvisited endpoint
                (S[ii, jj] && !V[ii, jj]) || continue
                deg = 0
                for (dx, dy) in NB8
                    u, v = ii + dx, jj + dy
                    (1 <= u <= sx && 1 <= v <= sy && S[u, v]) && (deg += 1)
                end
                if deg <= 1
                    start = (ii, jj); break
                end
            end
            if start == (0, 0)                  # no endpoint (closed loop): first unvisited pixel
                for jj in 1:sy, ii in 1:sx
                    if S[ii, jj] && !V[ii, jj]
                        start = (ii, jj); break
                    end
                end
            end
            start == (0, 0) && break
            push!(stack, (start[1], start[2], 0))
            while !isempty(stack)                # DFS-based point sampling (lines 10-18)
                a, b, c = pop!(stack)
                V[a, b] && continue
                V[a, b] = true
                for (dx, dy) in NB8
                    u, v = a + dx, b + dy
                    (1 <= u <= sx && 1 <= v <= sy && S[u, v] && !V[u, v]) && push!(stack, (u, v, c + 1))
                end
                if c % m == 0                    # circle radius selection (lines 19-23)
                    gx, gy = a + i0 - 1, b + j0 - 1
                    r = pick_radius(lab, id, gx, gy, rmin, rmax, Icov, rule)
                    r > 0 && push!(out, Circle(gx, gy, r, 1.0))
                end
            end
        end
    end
    return out
end

# ================================ rectangular baselines ================================
"Pixel row runs (the multibeam writer's shots for a single dose code)."
function row_runs(T::AbstractMatrix{Bool})
    nx, ny = size(T); n = 0
    for j in 1:ny
        i = 1
        while i <= nx
            if T[i, j]
                n += 1
                while i <= nx && T[i, j]; i += 1; end
            else
                i += 1
            end
        end
    end
    return n
end

"""
VSB Manhattan fracture of a bitmap: maximal horizontal runs, merged with the identical run of the
next row. Returns rectangles (i0, j0, i1, j1), inclusive pixel indices, sorted.
"""
function rect_fracture(T::AbstractMatrix{Bool})
    nx, ny = size(T)
    rects = NTuple{4,Int}[]
    open = Dict{Tuple{Int,Int},Int}()
    for j in 1:ny+1
        runs = Tuple{Int,Int}[]
        if j <= ny
            i = 1
            while i <= nx
                if T[i, j]
                    i0 = i
                    while i <= nx && T[i, j]; i += 1; end
                    push!(runs, (i0, i - 1))
                else
                    i += 1
                end
            end
        end
        rs = Set(runs)
        for (k, j0) in collect(open)
            if !(k in rs)
                push!(rects, (k[1], j0, k[2], j - 1)); delete!(open, k)
            end
        end
        for k in runs
            haskey(open, k) || (open[k] = j)
        end
    end
    return sort!(rects)
end

# ================================ e-beam forward model ================================
"n x n matrix of a sampled Gaussian (sigma in pixels), normalised over the infinite lattice: zero beyond the grid."
function gauss_matrix(n::Int, s::Float64)
    s <= 1e-9 && return Matrix{Float64}(LinearAlgebra.I, n, n)
    kmax = max(n, ceil(Int, 8s))
    Z = sum(exp(-k^2 / (2s^2)) for k in -kmax:kmax)
    w = [exp(-k^2 / (2s^2)) / Z for k in 0:n-1]
    return [w[abs(a - b)+1] for a in 1:n, b in 1:n]
end
const KPair = Tuple{Matrix{Float64},Matrix{Float64}}
conv(K::KPair, D) = K[1] * D * transpose(K[2])
conv_adj(K::KPair, G) = transpose(K[1]) * G * K[2]
sig(x) = 1 / (1 + exp(-x))

"""
E-beam exposure model on a grid.  E = s (Gf*D + eta Gb*D)/(1+eta) per process corner
(s = dose scale, Gf with sigma_f scaled by the blur corner); printed Z = [E > th].
Corner 1 is nominal; then dose 1 +/- dose_delta and blur sigma_f (1 -/+ blur_delta).
th = dose-to-size: half of the bulk exposure of a large feature in this tile's backscatter
environment, 0.5 (1 + eta rho)/(1 + eta), rho = Gb*T at the tile centre.
"""
struct EModel
    g::Grid
    sigf_nm::Float64; sigb_nm::Float64; eta::Float64; beta::Float64; th::Float64
    dose_delta::Float64; blur_delta::Float64; wpvb::Float64
    Kf::Vector{KPair}
    Kb::KPair
    corners::Vector{Tuple{Float64,Int}}
end
function EModel(g::Grid, T::AbstractMatrix{Bool}; sigf_nm = 10.0, sigb_nm = 10_000.0, eta = 0.5,
                beta = 50.0, dose_delta = 0.05, blur_delta = 0.10, wpvb = 0.5, th = nothing)
    sf, sb = sigf_nm / g.p, sigb_nm / g.p
    blurs = blur_delta > 0 ? [sf, sf * (1 - blur_delta), sf * (1 + blur_delta)] : [sf]
    Kf = [(gauss_matrix(g.nx, s), gauss_matrix(g.ny, s)) for s in blurs]
    Kb = (gauss_matrix(g.nx, sb), gauss_matrix(g.ny, sb))
    corners = [(1.0, 1)]
    dose_delta > 0 && append!(corners, [(1 + dose_delta, 1), (1 - dose_delta, 1)])
    blur_delta > 0 && append!(corners, [(1.0, 2), (1.0, 3)])
    if th === nothing
        rho = conv(Kb, Float64.(T))[cld(g.nx, 2), cld(g.ny, 2)]
        th = 0.5 * (1 + eta * rho) / (1 + eta)
    end
    return EModel(g, sigf_nm, sigb_nm, eta, beta, th, dose_delta, blur_delta, wpvb, Kf, Kb, corners)
end

"Exposure per corner (corner 1 nominal)."
function exposures(m::EModel, D::AbstractMatrix{Float64})
    L = conv(m.Kb, D)
    S = [conv(K, D) for K in m.Kf]
    return [s .* (S[b] .+ m.eta .* L) ./ (1 + m.eta) for (s, b) in m.corners]
end

"""
Mask loss  L = ||Z_nom - T||^2 + wpvb * sum_{corners != nom} ||Z_c - T||^2  (eq. 6, PVB through
the process corners), Z = sigmoid(beta (E - th)), and its gradient dL/dD (exact adjoint).
"""
function mask_loss_grad(m::EModel, T::AbstractMatrix{Float64}, D::AbstractMatrix{Float64})
    L = conv(m.Kb, D)
    S = [conv(K, D) for K in m.Kf]
    GS = [zeros(size(D)) for _ in m.Kf]; GL = zeros(size(D)); loss = 0.0
    e1 = 1 / (1 + m.eta)
    for (c, (s, b)) in enumerate(m.corners)
        w = c == 1 ? 1.0 : m.wpvb
        Sb = S[b]; Gb = GS[b]
        @inbounds for idx in eachindex(D)
            E = s * (Sb[idx] + m.eta * L[idx]) * e1
            Z = sig(m.beta * (E - m.th)); d = Z - T[idx]
            loss += w * d * d
            gE = 2w * d * m.beta * Z * (1 - Z)
            Gb[idx] += gE * s * e1
            GL[idx] += gE * s * m.eta * e1
        end
    end
    G = conv_adj(m.Kb, GL)
    for b in eachindex(m.Kf)
        G .+= conv_adj(m.Kf[b], GS[b])
    end
    return loss, G
end

# ================================ CircleOpt ===========================================
"Straight-through estimator forward (eq. 8): round(clip(x, lo, hi)) on a grid of `step` (0 = no rounding)."
ste(x, lo, hi, step) = step > 0 ? step * round(clamp(x, lo, hi) / step) : clamp(x, lo, hi)
"STE backward (eq. 9): the indicator of [lo, hi]."
ste_mask(x, lo, hi) = lo <= x <= hi

function window(k, xq, yq, rq, nx, ny, margin)
    i0 = max(1, floor(Int, xq[k] - rq[k] - margin)); i1 = min(nx, ceil(Int, xq[k] + rq[k] + margin))
    j0 = max(1, floor(Int, yq[k] - rq[k] - margin)); j1 = min(ny, ceil(Int, yq[k] + rq[k] + margin))
    return i0, i1, j0, j1
end

"""
Differentiable circle-to-pixel transform.  f_k(x,y) = 1/(1+exp(-alpha (r_k - d)))  (eq. 10);
combine = :max : M = max_k q_k f_k (eq. 11), arg = argmax;  :sum : M = sum_k q_k f_k.
Each circle only touches a square window of side 2r + 2 margin (eq. 16).
"""
function render_soft(nx, ny, xq, yq, rq, q, active, alpha, combine::Symbol, margin)
    M = zeros(nx, ny); arg = zeros(Int32, nx, ny)
    for k in eachindex(xq)
        active[k] || continue
        i0, i1, j0, j1 = window(k, xq, yq, rq, nx, ny, margin)
        @inbounds for j in j0:j1, i in i0:i1
            v = q[k] * sig(alpha * (rq[k] - hypot(i - xq[k], j - yq[k])))
            if combine === :max
                if v > M[i, j]
                    M[i, j] = v; arg[i, j] = k
                end
            else
                M[i, j] += v
            end
        end
    end
    return M, arg
end

"""
Accumulate dL/d(x', y', r', q) from G = dL/dM (eqs. 12-14 and 16): with h = f(1-f),
dM/dx' = alpha q h (x - x')/d, dM/dr' = alpha q h, dM/dq = f; in :max mode only the argmax circle
of a pixel receives its gradient.
"""
function circle_grads!(gx, gy, gr, gq, G, arg, xq, yq, rq, q, active, alpha, combine::Symbol, margin)
    nx, ny = size(G)
    for k in eachindex(xq)
        active[k] || continue
        i0, i1, j0, j1 = window(k, xq, yq, rq, nx, ny, margin)
        @inbounds for j in j0:j1, i in i0:i1
            combine === :max && arg[i, j] != k && continue
            g = G[i, j]
            g == 0 && continue
            dx = i - xq[k]; dy = j - yq[k]; d = sqrt(dx * dx + dy * dy)
            f = sig(alpha * (rq[k] - d)); h = f * (1 - f)
            a = g * alpha * q[k] * h
            if d > 0
                gx[k] += a * dx / d; gy[k] += a * dy / d
            end
            gr[k] += a
            gq[k] += g * f
        end
    end
    return nothing
end

"""
Space-rule penalty (an extension; the paper only notes that circles make MRC easy to check): a
disjoint pair with gap g in (0, s) that no third shot bridges (same test as mrc_check) costs
lam g (s - g), pushing it to touch (g <= 0) or to clear the rule (g >= s).  Pixel units.
Adds dP/d(x, y, r) to gx, gy, gr and returns P.
"""
function mrc_penalty!(gx, gy, gr, xq, yq, rq, active, s, lam)
    n = length(xq); P = 0.0
    (s > 0 && lam > 0) || return P
    for a in 1:n-1, b in a+1:n
        (active[a] && active[b]) || continue
        dx = xq[b] - xq[a]; dy = yq[b] - yq[a]; d = hypot(dx, dy)
        gap = d - rq[a] - rq[b]
        (0 < gap < s && d > 0) || continue
        ux, uy = dx / d, dy / d
        bridged = all((0.0, 0.25, 0.5, 0.75, 1.0)) do t
            px, py = xq[a] + (rq[a] + t * gap) * ux, yq[a] + (rq[a] + t * gap) * uy
            any(k -> k != a && k != b && active[k] && (px - xq[k])^2 + (py - yq[k])^2 <= rq[k]^2, 1:n)
        end
        bridged && continue
        P += lam * gap * (s - gap)
        dg = lam * (s - 2gap)                       # dP/dgap;  gap = |c_b - c_a| - r_a - r_b
        gx[a] -= dg * ux; gy[a] -= dg * uy; gx[b] += dg * ux; gy[b] += dg * uy
        gr[a] -= dg; gr[b] -= dg
    end
    return P
end

"""
Hard space-rule repair (after the soft penalty): for each disjoint pair with gap g in (0, s) not
bridged by other shots, grow the smaller shot so the two touch (r += g, rounded up to `step`);
if that exceeds rmax, shrink it to clear s; if that falls below rmin, drop it.  Repeats until clean
(at most 100 passes).  Pixel units; returns (circles, repairs).
"""
function mrc_repair(cs::Vector{Circle}, s, rmin, rmax, step)
    cs = copy(cs); repairs = 0
    up(v) = step > 0 ? step * ceil(v / step - 1e-9) : v
    for _ in 1:100
        n = length(cs); fixed = false
        for a in 1:n-1, b in a+1:n
            A, B = cs[a], cs[b]
            d = hypot(B.x - A.x, B.y - A.y); gap = d - A.r - B.r
            (0 < gap < s && d > 0) || continue
            ux, uy = (B.x - A.x) / d, (B.y - A.y) / d
            bridged = all((0.0, 0.25, 0.5, 0.75, 1.0)) do t
                px, py = A.x + (A.r + t * gap) * ux, A.y + (A.r + t * gap) * uy
                any(k -> k != a && k != b && (px - cs[k].x)^2 + (py - cs[k].y)^2 <= cs[k].r^2 + 1e-9, 1:n)
            end
            bridged && continue
            k = A.r <= B.r ? a : b; c = cs[k]
            if c.r + up(gap) <= rmax
                cs[k] = Circle(c.x, c.y, c.r + up(gap), c.q)
            elseif c.r - up(s - gap) >= rmin
                cs[k] = Circle(c.x, c.y, c.r - up(s - gap), c.q)
            else
                deleteat!(cs, k)
            end
            repairs += 1; fixed = true
            break
        end
        fixed || break
    end
    return cs, repairs
end

Base.@kwdef struct OptCfg
    alpha::Float64 = 8.0         # window steepness (1/pixel), paper: 8
    gamma_nm2::Float64 = 3.0     # sparsity weight in nm^2 per unit q (paper: 3 with 1 nm pixels)
    iters::Int = 200             # main iterations (q free)
    polish::Int = 60             # iterations after pruning (x, y, r; q too in :sum mode)
    lr_xy::Float64 = 0.1         # Adam step, pixels (paper: step size 0.1)
    lr_r::Float64 = 0.1
    lr_q::Float64 = 0.02
    addr_nm::Float64 = 1.0       # writer address grid for x, y, r (STE rounding); 0 = no rounding
    combine::Symbol = :max       # :max (eq. 11) or :sum (overlapping shots add dose)
    margin::Int = 2              # aggregation window = square of side 2r + 2 margin (eq. 16)
    qkeep::Float64 = 0.5         # keep circles with q > qkeep
    opt::Symbol = :adam          # :adam, or :gd (gradient descent with Armijo backtracking)
    mrc_space_nm::Float64 = 0.0  # > 0: add the space-rule penalty mrc_penalty! (extension)
    mrc_lambda::Float64 = 5.0
end

"""
    circle_opt(m, T, init; rmin, rmax, cfg) -> (circles_px, hist, info)

Circle-based ILT through the e-beam model, from `init` circles (pixel units).
Loss (eq. 15) L = L2 + Lpvb + gamma/p^2 sum|q| in pixel units.  Latent x, y, r are projected back
into the STE box after each step; q in [0, 1].  After `iters` steps circles with q <= qkeep are
removed; in :max mode the survivors get q = 1 (binary shots), in :sum mode q is the per-shot dose
(kept in [qkeep, 1]).  Then `polish` steps.  hist holds the loss of every evaluated iterate
(info.n_main entries before pruning; the loss jumps there because q < 1 also dims a circle and
binarising q undoes that, which the polish steps then repair).
"""
function circle_opt(m::EModel, T::AbstractMatrix{Bool}, init::Vector{Circle}; rmin::Real, rmax::Real,
                    cfg::OptCfg = OptCfg())
    g = m.g; nx, ny = g.nx, g.ny; n = length(init)
    X = [c.x for c in init]; Y = [c.y for c in init]; R = [clamp(c.r, rmin, rmax) for c in init]
    Q = [c.q for c in init]
    Tf = Float64.(T)
    step = cfg.addr_nm > 0 ? cfg.addr_nm / g.p : 0.0
    gam = cfg.gamma_nm2 / g.p^2
    active = trues(n)
    function lossgrad(X, Y, R, Q)
        xq = ste.(X, 1, nx, step); yq = ste.(Y, 1, ny, step); rq = ste.(R, rmin, rmax, step)
        M, arg = render_soft(nx, ny, xq, yq, rq, Q, active, cfg.alpha, cfg.combine, cfg.margin)
        L, G = mask_loss_grad(m, Tf, M)
        gx = zeros(n); gy = zeros(n); gr = zeros(n); gq = zeros(n)
        circle_grads!(gx, gy, gr, gq, G, arg, xq, yq, rq, Q, active, cfg.alpha, cfg.combine, cfg.margin)
        L += mrc_penalty!(gx, gy, gr, xq, yq, rq, active, cfg.mrc_space_nm / g.p, cfg.mrc_lambda)
        for k in 1:n
            active[k] || continue
            L += gam * abs(Q[k])                       # sparsity regulariser (eq. 17)
            gq[k] += gam * sign(Q[k])
            gx[k] *= ste_mask(X[k], 1, nx); gy[k] *= ste_mask(Y[k], 1, ny)   # STE backward (eq. 9)
            gr[k] *= ste_mask(R[k], rmin, rmax)
        end
        return L, gx, gy, gr, gq
    end
    project!(X, Y, R, Q, qlo) = begin
        X .= clamp.(X, 1, nx); Y .= clamp.(Y, 1, ny); R .= clamp.(R, rmin, rmax); Q .= clamp.(Q, qlo, 1.0)
    end
    hist = Float64[]
    P = (X, Y, R, Q); lrs = (cfg.lr_xy, cfg.lr_xy, cfg.lr_r, cfg.lr_q)
    mom = [zeros(n) for _ in 1:4]; vel = [zeros(n) for _ in 1:4]; t = 0
    b1, b2, eps = 0.9, 0.999, 1e-8
    function run!(iters, qfree, qlo)
        for _ in 1:iters
            L, gx, gy, gr, gq = lossgrad(X, Y, R, Q)
            push!(hist, L)
            G = (gx, gy, gr, qfree ? gq : zeros(n))
            if cfg.opt === :gd
                lr = 1.0; g2 = sum(sum(abs2, v) for v in G)
                g2 == 0 && break
                old = map(copy, P)
                accepted = false
                for _ in 1:40
                    for a in 1:4; P[a] .= old[a] .- lr .* G[a]; end
                    project!(X, Y, R, Q, qlo)
                    if lossgrad(X, Y, R, Q)[1] <= L - 1e-4 * lr * g2
                        accepted = true; break
                    end
                    lr /= 2
                end
                if !accepted
                    for a in 1:4; P[a] .= old[a]; end
                end
            else
                t += 1
                for a in 1:4
                    @. mom[a] = b1 * mom[a] + (1 - b1) * G[a]
                    @. vel[a] = b2 * vel[a] + (1 - b2) * G[a]^2
                    @. P[a] -= lrs[a] * (mom[a] / (1 - b1^t)) / (sqrt(vel[a] / (1 - b2^t)) + eps)
                end
                project!(X, Y, R, Q, qlo)
            end
        end
    end
    run!(cfg.iters, true, 0.0)
    n_main = length(hist)
    active .&= Q .> cfg.qkeep
    if cfg.combine === :max
        Q[active] .= 1.0
        cfg.polish > 0 && run!(cfg.polish, false, 0.0)
    else
        Q[active] .= clamp.(Q[active], cfg.qkeep, 1.0)
        cfg.polish > 0 && run!(cfg.polish, true, cfg.qkeep)
    end
    push!(hist, lossgrad(X, Y, R, Q)[1])
    out = [Circle(ste(X[k], 1, nx, step), ste(Y[k], 1, ny, step), ste(R[k], rmin, rmax, step), Q[k])
           for k in 1:n if active[k]]
    repairs = 0
    cfg.mrc_space_nm > 0 && ((out, repairs) = mrc_repair(out, cfg.mrc_space_nm / g.p, rmin, rmax, step))
    return out, hist, (n_init = n, n_final = length(out), n_main = n_main, mrc_repairs = repairs)
end

"""
Pixel pre-correction (CircleOpt stage 1, MOSAIC-like): a few Adam steps on a sigmoid-relaxed pixel
mask through the e-beam model, binarised at 0.5.
"""
function pixel_pec(m::EModel, T::AbstractMatrix{Bool}; iters = 30, lr = 0.5, steep = 4.0)
    Tf = Float64.(T)
    θ = steep .* (2 .* Tf .- 1)
    mo = zeros(size(θ)); ve = zeros(size(θ))
    for t in 1:iters
        M = sig.(θ)
        _, G = mask_loss_grad(m, Tf, M)
        Gθ = G .* M .* (1 .- M)
        @. mo = 0.9mo + 0.1Gθ; @. ve = 0.999ve + 0.001Gθ^2
        @. θ -= lr * (mo / (1 - 0.9^t)) / (sqrt(ve / (1 - 0.999^t)) + 1e-8)
    end
    return sig.(θ) .> 0.5
end

# ================================ evaluation ==========================================
"""
Exact shot rendering: per-pixel coverage of sharp discs from ss x ss sub-samples.
:max -> coverage of the union (each point exposed once); :sum -> sum_k q_k coverage_k.
"""
function render_exact(g::Grid, circles::Vector{Circle}; combine::Symbol = :max, ss::Int = 4)
    D = zeros(g.nx, g.ny)
    if combine === :max
        U = zeros(Bool, g.nx * ss, g.ny * ss)
        for c in circles
            I0 = max(1, floor(Int, ((c.x - c.r - 0.5) * ss))); I1 = min(g.nx * ss, ceil(Int, (c.x + c.r + 0.5) * ss))
            J0 = max(1, floor(Int, ((c.y - c.r - 0.5) * ss))); J1 = min(g.ny * ss, ceil(Int, (c.y + c.r + 0.5) * ss))
            for J in J0:J1, I in I0:I1
                x = (I - 0.5) / ss + 0.5; y = (J - 0.5) / ss + 0.5
                (x - c.x)^2 + (y - c.y)^2 <= c.r^2 && (U[I, J] = true)
            end
        end
        for j in 1:g.ny, i in 1:g.nx
            s = 0
            for b in 1:ss, a in 1:ss
                s += U[(i-1)*ss+a, (j-1)*ss+b]
            end
            D[i, j] = s / ss^2
        end
    else
        for c in circles
            i0 = max(1, floor(Int, c.x - c.r - 1)); i1 = min(g.nx, ceil(Int, c.x + c.r + 1))
            j0 = max(1, floor(Int, c.y - c.r - 1)); j1 = min(g.ny, ceil(Int, c.y + c.r + 1))
            for j in j0:j1, i in i0:i1
                s = 0
                for b in 1:ss, a in 1:ss
                    x = i - 0.5 + (a - 0.5) / ss; y = j - 0.5 + (b - 0.5) / ss
                    s += (x - c.x)^2 + (y - c.y)^2 <= c.r^2
                end
                D[i, j] += c.q * s / ss^2
            end
        end
    end
    return D
end

"""
EPE sample points on the target contour: boundary pixels with an outward normal from a smoothed
target, moved half a pixel out to the edge, thinned greedily to >= step_px apart.
Returns (x, y, nx, ny) in pixel units.
"""
function epe_samples(T::AbstractMatrix{Bool}; step_px::Float64 = 5.0)
    nx, ny = size(T)
    Tb = conv((gauss_matrix(nx, 1.5), gauss_matrix(ny, 1.5)), Float64.(T))
    pts = NTuple{4,Float64}[]
    for j in 1:ny, i in 1:nx
        T[i, j] || continue
        edge = false
        for (dx, dy) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            u, v = i + dx, j + dy
            (1 <= u <= nx && 1 <= v <= ny && T[u, v]) || (edge = true)
        end
        edge || continue
        gx = (Tb[min(i + 1, nx), j] - Tb[max(i - 1, 1), j]) / 2
        gy = (Tb[i, min(j + 1, ny)] - Tb[i, max(j - 1, 1)]) / 2
        nr = hypot(gx, gy); nr < 1e-12 && continue
        ux, uy = -gx / nr, -gy / nr
        x, y = i + 0.5ux, j + 0.5uy
        any(q -> hypot(x - q[1], y - q[2]) < step_px, pts) || push!(pts, (x, y, ux, uy))
    end
    return pts
end

function bilinear(E, x, y)
    nx, ny = size(E)
    x = clamp(x, 1.0, Float64(nx)); y = clamp(y, 1.0, Float64(ny))
    i = min(floor(Int, x), nx - 1); j = min(floor(Int, y), ny - 1)
    i = max(i, 1); j = max(j, 1)
    fx = x - i; fy = y - j
    return (1 - fx) * (1 - fy) * E[i, j] + fx * (1 - fy) * E[i+1, j] + (1 - fx) * fy * E[i, j+1] + fx * fy * E[i+1, j+1]
end

"Signed EPE (nm, + = printed edge outside the target) at each sample: nearest E = th crossing along the normal."
function epe_values(E, th, pts, p; tmax_px = 8.0, dt = 0.05)
    out = Float64[]
    for (x, y, ux, uy) in pts
        best = Inf
        t0 = -tmax_px; f0 = bilinear(E, x + t0 * ux, y + t0 * uy) - th
        t = t0
        while t < tmax_px
            t1 = t + dt
            f1 = bilinear(E, x + t1 * ux, y + t1 * uy) - th
            if (f0 > 0) != (f1 > 0)
                tc = t - f0 * dt / (f1 - f0)
                abs(tc) < abs(best) && (best = tc)
            end
            t, f0 = t1, f1
        end
        push!(out, isfinite(best) ? best * p : tmax_px * p * (bilinear(E, x, y) > th ? 1 : -1))
    end
    return out
end

"""
Metrics from the corner exposures Es (Es[1] nominal): L2 = |Z_nom xor T| p^2 (eq. 4), PVB = pixels
where the corners disagree times p^2 (eq. 5 over all corners), EPE violations |EPE| > epe_nm.
"""
function metrics(m::EModel, T::AbstractMatrix{Bool}, Es; samples, epe_nm = 5.0)
    p2 = m.g.p^2
    Z = [E .> m.th for E in Es]
    L2 = count(Z[1] .!= T) * p2
    U = reduce(.|, Z); A = reduce(.&, Z)
    PVB = count(U .& .!A) * p2
    e = epe_values(Es[1], m.th, samples, m.g.p)
    return (L2 = L2, PVB = PVB, epe_viol = count(x -> abs(x) > epe_nm, e),
            epe_mean = isempty(e) ? 0.0 : mean(abs.(e)), epe_max = isempty(e) ? 0.0 : maximum(abs.(e)),
            epe_n = length(e))
end
evaluate(m::EModel, T, D; samples, epe_nm = 5.0) = metrics(m, T, exposures(m, D); samples, epe_nm)

# ================================ MRC and write time ==================================
"""
Circle MRC (nm).  radius >= rmin_nm.  A disjoint pair closer than space_nm is a space violation
unless the gap is bridged by other shots (points along the gap segment all inside some third shot,
e.g. shots i and i+2 along a line with shot i+1 between them).  An overlapping, non-nested pair
whose intersection chord is < neck_nm is a neck unless a third shot widens it (both points at
+/- neck_nm/2 across the centre line, at the chord, are covered).  Necks are informational;
pass = no radius and no space violations.
"""
function mrc_check(cs::Vector{Circle}; rmin_nm, space_nm, neck_nm)
    n = length(cs)
    covered(x, y, a, b) = any(k -> k != a && k != b && (x - cs[k].x)^2 + (y - cs[k].y)^2 <= cs[k].r^2 + 1e-9, 1:n)
    nr = count(c -> c.r < rmin_nm - 1e-9, cs)
    ns = 0; nn = 0; mingap = Inf
    for a in 1:n-1, b in a+1:n
        A, B = cs[a], cs[b]
        d = hypot(A.x - B.x, A.y - B.y); gap = d - A.r - B.r
        ux, uy = d > 0 ? ((B.x - A.x) / d, (B.y - A.y) / d) : (1.0, 0.0)
        if gap > 0
            mingap = min(mingap, gap)
            if gap < space_nm
                bridged = all(t -> covered(A.x + (A.r + t * gap) * ux, A.y + (A.r + t * gap) * uy, a, b), (0.0, 0.25, 0.5, 0.75, 1.0))
                bridged || (ns += 1)
            end
        elseif d > abs(A.r - B.r)
            x = (d^2 + A.r^2 - B.r^2) / (2d)
            if 2sqrt(max(0.0, A.r^2 - x^2)) < neck_nm
                cx, cy = A.x + x * ux, A.y + x * uy; h = neck_nm / 2
                (covered(cx - h * uy, cy + h * ux, a, b) && covered(cx + h * uy, cy - h * ux, a, b)) || (nn += 1)
            end
        end
    end
    return (radius_viol = nr, space_viol = ns, neck_viol = nn, min_gap_nm = mingap,
            min_r_nm = n == 0 ? 0.0 : minimum(c.r for c in cs), pass = nr == 0 && ns == 0)
end

"""
Shot-based write time (VSB or circular single beam): each shot costs settle_ns plus its exposure
q dose/J (a shaped/circular beam exposes the whole shot at current density J).
"""
write_time_s(nshots, dose_sum; settle_ns = 50.0, dose_uC_cm2 = 100.0, J_A_cm2 = 800.0) =
    nshots * settle_ns * 1e-9 + dose_sum * dose_uC_cm2 / J_A_cm2 * 1e-6

# ================================ I/O ==================================================
function write_shots_csv(path, cs_nm::Vector{Circle})
    open(path, "w") do io
        println(io, "id,x_nm,y_nm,r_nm,dose_rel")
        for (k, c) in enumerate(cs_nm)
            @printf(io, "%d,%.3f,%.3f,%.3f,%.6f\n", k - 1, c.x, c.y, c.r, c.q)
        end
    end
end
function read_shots_csv(path)
    cs = Circle[]
    for (ln, line) in enumerate(eachline(path))
        s = strip(line); (isempty(s) || startswith(s, "#")) && continue
        f = split(s, ',')
        tryparse(Float64, f[2]) === nothing && continue          # header
        q = length(f) >= 5 ? parse(Float64, f[5]) : 1.0
        push!(cs, Circle(parse(Float64, f[2]), parse(Float64, f[3]), parse(Float64, f[4]), q))
    end
    return cs
end
function write_target_tsv(path, g::Grid, T)
    open(path, "w") do io
        @printf(io, "# nx=%d ny=%d pixel_nm=%.6g ox_nm=%.6g oy_nm=%.6g\n", g.nx, g.ny, g.p, g.ox, g.oy)
        for j in 1:g.ny
            println(io, join((T[i, j] ? "1" : "0" for i in 1:g.nx), " "))
        end
    end
end
function read_target_tsv(path)
    lines = readlines(path)
    h = Dict(String(k) => v for (k, v) in (split(kv, '=') for kv in split(strip(lines[1], ['#', ' ']))))
    g = Grid(parse(Int, h["nx"]), parse(Int, h["ny"]), parse(Float64, h["pixel_nm"]),
             parse(Float64, h["ox_nm"]), parse(Float64, h["oy_nm"]))
    T = zeros(Bool, g.nx, g.ny)
    for j in 1:g.ny
        v = split(lines[j+1])
        for i in 1:g.nx
            T[i, j] = v[i] == "1"
        end
    end
    return g, T
end

# minimal OASIS writer (RECTANGLE / CIRCLE records, one cell, no compression)
function oas_uint(io, v::Integer)
    v = UInt64(v)
    while true
        b = UInt8(v & 0x7f); v >>= 7
        if v != 0
            write(io, b | 0x80)
        else
            write(io, b); break
        end
    end
end
oas_sint(io, v::Integer) = oas_uint(io, (UInt64(abs(v)) << 1) | (v < 0 ? 0x1 : 0x0))
oas_str(io, s) = (oas_uint(io, sizeof(s)); write(io, s))
"""
    write_oasis(path; rects=[(x,y,w,h)], circles=[(x,y,r)], layer, datatype, dbu_per_um, cell)

Integer dbu coordinates.  Circles are OASIS CIRCLE records (record 27).
"""
function write_oasis(path; rects = NTuple{4,Int}[], circles = NTuple{3,Int}[], layer = 1, datatype = 0,
                     dbu_per_um = 1000, cell = "TOP")
    open(path, "w") do io
        write(io, "%SEMI-OASIS\r\n")
        write(io, 0x01); oas_str(io, "1.0"); write(io, 0x00); oas_uint(io, dbu_per_um)
        oas_uint(io, 0)                                   # offset-flag 0: table offsets in START
        for _ in 1:12; oas_uint(io, 0); end
        write(io, UInt8(14)); oas_str(io, cell)           # CELL by name
        for (x, y, w, h) in rects
            write(io, UInt8(20)); write(io, 0x7b)         # RECTANGLE, info 0WHXY0DL
            oas_uint(io, layer); oas_uint(io, datatype); oas_uint(io, w); oas_uint(io, h)
            oas_sint(io, x); oas_sint(io, y)
        end
        for (x, y, r) in circles
            write(io, UInt8(27)); write(io, 0x3b)         # CIRCLE, info 00rXY0DL
            oas_uint(io, layer); oas_uint(io, datatype); oas_uint(io, r)
            oas_sint(io, x); oas_sint(io, y)
        end
        write(io, UInt8(2)); oas_uint(io, 252); write(io, zeros(UInt8, 252)); oas_uint(io, 0)  # END, 256 bytes
    end
end

end # module
