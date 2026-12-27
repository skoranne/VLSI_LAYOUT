# psf.jl - point-spread functions, fitting to the MC, grid kernels and multi-scale exposure.
#
# Convention (Chang 1975, extended to three terms plus fog):
#   f(r) = K [ G(r; s_f) + eta_s G(r; s_s) + eta_l G(r; s_l) ],    G(r; s) = exp(-r^2 / 2s^2) / (2 pi s^2)
# so the forward term integrates to 1 and the PSF integrates to 1 + eta, eta = eta_s + eta_l
# (eta here is the energy ratio backscatter/forward deposited in the resist, NOT the backscattered
# electron coefficient).  Column fog adds eta_fog G(r; s_fog) with s_fog in mm.  The beam blur
# (spot FWHM) and the resist acid diffusion are Gaussians applied on top of the MC forward term.
using FFTW

struct PSF
    sf::Float64      # nm, forward scatter as transported by the MC (no beam blur, no acid)
    ss::Float64      # nm, short-range backscatter (absorber / multilayer)
    sl::Float64      # nm, long-range backscatter (substrate)
    etas::Float64
    etal::Float64
    K::Float64       # keV deposited in the resist by the forward term, per electron
    sfog::Float64    # nm, column fog
    etafog::Float64
end
PSF(sf, ss, sl, etas, etal; K = 1.0, sfog = 5e6, etafog = 0.0) = PSF(sf, ss, sl, etas, etal, K, sfog, etafog)
eta(p::PSF) = p.etas + p.etal
"Normalised additive fog exposure (consistent with Ktot = 1 + etas + etal) at local plate density rho_plate."
fog_effective(p::PSF, rho_plate) = (p.etafog / (1.0 + p.etas + p.etal)) * rho_plate
gauss2(r, s) = exp(-r^2 / (2s^2)) / (2pi * s^2)
"Unnormalised radial density (forward integrates to 1)."
psf_density(p::PSF, r; fog = true) = gauss2(r, p.sf) + p.etas * gauss2(r, p.ss) + p.etal * gauss2(r, p.sl) +
                                     (fog ? p.etafog * gauss2(r, p.sfog) : 0.0)
"Integral of the PSF over the plane, numerically (rings out to rmax): 1 + eta (+ eta_fog)."
function psf_integral(p::PSF; fog = true, n = 200000)
    rmax = 12 * max(p.sf, p.ss, p.sl, fog && p.etafog > 0 ? p.sfog : 0.0)
    # log-spaced radii resolve every scale
    lo = log(1e-3 * min(p.sf, p.ss, p.sl)); hi = log(rmax); h = (hi - lo) / n
    s = 0.0
    for k in 1:n
        r = exp(lo + (k - 0.5) * h)
        s += psf_density(p, r; fog = fog) * 2pi * r * r * h
    end
    return s
end

# ---- Nelder-Mead (small, dependency free) -----------------------------------------------------------
function nelder_mead(f, x0::Vector{Float64}; step = 0.3, iters = 4000, tol = 1e-10)
    n = length(x0)
    S = [copy(x0) for _ in 1:n+1]
    for i in 1:n; S[i+1][i] += step; end
    F = [f(s) for s in S]
    for _ in 1:iters
        o = sortperm(F); S = S[o]; F = F[o]
        abs(F[end] - F[1]) <= tol * (abs(F[1]) + tol) && break
        c = sum(S[1:n]) / n
        xr = c .+ (c .- S[end]); fr = f(xr)
        if fr < F[1]
            xe = c .+ 2 .* (c .- S[end]); fe = f(xe)
            if fe < fr; S[end] = xe; F[end] = fe; else; S[end] = xr; F[end] = fr; end
        elseif fr < F[n]
            S[end] = xr; F[end] = fr
        else
            xc = c .+ 0.5 .* (S[end] .- c); fc = f(xc)
            if fc < F[end]
                S[end] = xc; F[end] = fc
            else
                for i in 2:n+1; S[i] = S[1] .+ 0.5 .* (S[i] .- S[1]); F[i] = f(S[i]); end
            end
        end
    end
    k = argmin(F)
    return S[k], F[k]
end

"energy-weighted lateral sigma sqrt(<r^2>/2) of a tallied radial distribution"
function moment_sigma(rc, e)
    s = sum(e); s <= 0 && return NaN
    return sqrt(sum(e .* rc .^ 2) / (2s))
end

"""
    fit_psf(mc::MCResult; rmin=0.5, rmax=1e5) -> (psf, info)

Fit the three-Gaussian PSF to the MC resist deposit.  Each origin class (forward, short and long
backscatter, see mc.jl) is fitted with its own Gaussian in log density, energy-weighted; eta_s and
eta_l are the measured energy ratios (exact for the tally).  `info` has the moments, the energy
ratios and the fit residuals.
"""
function fit_psf(mc; rmin = 0.25, rmax = 2.0e5)
    P = radial_psf(mc)
    ef, es, el = sum(mc.T.fwd), sum(mc.T.bs_s), sum(mc.T.bs_l)
    K = ef / mc.n
    # each class: one Gaussian fitted to the class's cumulative energy fraction within r
    # (robust to the sparse far tail, which a log-density fit cannot reproduce with one Gaussian)
    function fit1(dens, etot)
        etot <= 0 && return (NaN, 0.0)
        m = moment_sigma(P.rc, dens .* P.area)
        e = dens .* P.area
        cum = cumsum(e) ./ sum(e)
        sel = [k for k in eachindex(P.rc) if rmin <= P.edges[k+1] <= rmax]
        obj(x) = (s = exp(x[1]); sum((1 - exp(-P.edges[k+1]^2 / (2s^2)) - cum[k])^2 for k in sel))
        best = (Inf, 0.0)
        for s0 in (0.3m, m, 3m)          # multi-start: the moment is biased by the tail
            x, f = nelder_mead(obj, [log(max(s0, 0.1))]; step = 0.7)
            f < best[1] && (best = (f, exp(x[1])))
        end
        return (best[2], m)
    end
    sf, mf = fit1(P.fwd, ef)
    ss, ms = fit1(P.bs_s, es)
    sl, ml = fit1(P.bs_l, el)
    etas = es / ef; etal = el / ef
    isnan(ss) && (ss = 50.0; etas = 0.0)
    isnan(sl) && (sl = 1000.0; etal = 0.0)
    p = PSF(sf, ss, sl, etas, etal, K, 5e6, 0.0)
    # quality: fraction of the MC energy reproduced inside radius r for r = 10 nm, 100 nm, 1 um, 10 um
    cum_mc(r) = sum((P.fwd .+ P.bs_s .+ P.bs_l)[k] * P.area[k] for k in eachindex(P.rc) if P.edges[k+1] <= r) / (K * (1 + etas + etal))
    cum_fit(r) = ((1 - exp(-r^2 / 2sf^2)) + etas * (1 - exp(-r^2 / 2ss^2)) + etal * (1 - exp(-r^2 / 2sl^2))) / (1 + etas + etal)
    rs = [10.0, 100.0, 1000.0, 1e4]
    info = (moments = (mf, ms, ml), cum_r = rs, cum_mc = cum_mc.(rs), cum_fit = cum_fit.(rs),
            eres_keV = mc.T.eres / mc.n)
    return p, info
end

# ---- grids and kernels -----------------------------------------------------------------------------
"Pixelised Gaussian kernel (exact pixel integrals via erf), radius rpx, normalised to sum 1."
function gauss_kernel2(sigma_px::Float64, rpx::Int)
    if sigma_px < 1e-3
        k = zeros(2rpx + 1, 2rpx + 1); k[rpx+1, rpx+1] = 1; return k
    end
    g1 = [0.5 * (erf_((i + 0.5) / (sqrt(2) * sigma_px)) - erf_((i - 0.5) / (sqrt(2) * sigma_px))) for i in -rpx:rpx]
    k = g1 * g1'
    return k ./ sum(k)
end
# erf without SpecialFunctions (Abramowitz-Stegun 7.1.26 is too coarse; use a series/continued fraction)
function erf_(x::Float64)
    ax = abs(x)
    if ax < 2.5
        # Taylor series
        s = 0.0; t = ax; n = 0
        while true
            term = t / (2n + 1)
            s += term
            abs(term) < 1e-17 * abs(s) && break
            n += 1; t *= -ax * ax / n
            n > 200 && break
        end
        r = 2 / sqrt(pi) * s
    else
        # complementary continued fraction (Lentz)
        z = ax
        f = z; C = z; D = 0.0
        for k in 1:200
            a = k / 2
            D = z + a * D; D = 1 / D
            C = z + a / C
            Δ = C * D; f *= Δ
            abs(Δ - 1) < 1e-16 && break
        end
        r = 1 - exp(-z * z) / (sqrt(pi) * f)
    end
    return x < 0 ? -r : r
end

"""
Pixel kernel (pixel p nm) from a tabulated radial density `dens` on bins `edges` (nm), restricted
to r in [r0, r1); each pixel integrates the density by ns x ns supersampling, and the kernel is
rescaled so that its sum equals the tallied energy in [r0, r1) (energy conservation).  Units: same
as dens x nm^2 (i.e. keV per electron).
"""
function tabulated_kernel(edges, dens, p::Float64, r0::Float64, r1::Float64; ns::Int = 6)
    # Exact placement: the energy of every radial bin (density x annulus area, clipped to [r0, r1))
    # is distributed over the pixels by area quadrature on the annulus (stratified in r^2 and angle,
    # arc spacing <= p/ns), so a forward peak narrower than a pixel lands in the centre pixel and
    # the kernel sums to the tallied energy without rescaling.  (`ns` sets the quadrature density.)
    R = ceil(Int, r1 / p)
    K = zeros(2R + 1, 2R + 1)
    nb = length(dens)
    for k in 1:nb
        a = max(edges[k], r0); b = min(edges[k+1], r1)
        (b > a && dens[k] != 0) || continue
        E = dens[k] * pi * (b^2 - a^2)
        h = b < 10p ? p / ns : p / 2                 # quadrature spacing (fine near the centre)
        nt = max(8, ceil(Int, 2pi * b / h))
        nr = max(1, ceil(Int, (b - a) / h))
        w = E / (nt * nr)
        for ir in 1:nr
            r = sqrt(a^2 + (ir - 0.5) / nr * (b^2 - a^2))
            ph0 = 2pi * (ir - 1) / (nr * nt) * 0.5            # decorrelate rings
            for it in 1:nt
                ph = ph0 + 2pi * (it - 0.5) / nt
                i = floor(Int, r * cos(ph) / p + 0.5); j = floor(Int, r * sin(ph) / p + 0.5)
                (abs(i) <= R && abs(j) <= R) && (K[i+R+1, j+R+1] += w)
            end
        end
    end
    return K
end

"Pre-planned 2-D FFT convolution (avoids recomputing fft(K) across PEC iterations)."
struct Conv2Plan
    na::Int
    ma::Int
    rk::Int
    ck::Int
    N::Int
    M::Int
    Kf::Matrix{ComplexF64}
    Ap::Matrix{Float64}
end
function Conv2Plan(K::AbstractMatrix{Float64}, na::Int, ma::Int)
    nk, mk = size(K)
    rk, ck = (nk - 1) ÷ 2, (mk - 1) ÷ 2
    N = nextprod([2, 3, 5], na + nk - 1); M = nextprod([2, 3, 5], ma + mk - 1)
    Kp = zeros(N, M); Kp[1:nk, 1:mk] .= K
    return Conv2Plan(na, ma, rk, ck, N, M, rfft(Kp), zeros(N, M))
end
function conv2_plan!(P::Conv2Plan, A::AbstractMatrix{Float64})
    fill!(P.Ap, 0.0)
    P.Ap[1:P.na, 1:P.ma] .= A
    C = irfft(rfft(P.Ap) .* P.Kf, P.N)
    return C[P.rk+1:P.rk+P.na, P.ck+1:P.ck+P.ma]
end

"Linear 2-D convolution of A with kernel K (odd size), same size as A, zero outside A (FFT)."
function conv2(A::AbstractMatrix{Float64}, K::AbstractMatrix{Float64})
    na, ma = size(A); nk, mk = size(K)
    rk, ck = (nk - 1) ÷ 2, (mk - 1) ÷ 2
    N = nextprod([2, 3, 5], na + nk - 1); M = nextprod([2, 3, 5], ma + mk - 1)
    Ap = zeros(N, M); Ap[1:na, 1:ma] .= A
    Kp = zeros(N, M); Kp[1:nk, 1:mk] .= K
    C = irfft(rfft(Ap) .* rfft(Kp), N)
    return C[rk+1:rk+na, ck+1:ck+ma]
end

"Gaussian blur (sigma in pixels), separable, zero outside; exact pixel integrals. Uses 1-D RFFT for large sigma."
function gblur(A::AbstractMatrix{Float64}, sigma_px::Float64)
    sigma_px < 1e-3 && return copy(A)
    r = max(1, ceil(Int, 4sigma_px))
    g = [0.5 * (erf_((i + 0.5) / (sqrt(2) * sigma_px)) - erf_((i - 0.5) / (sqrt(2) * sigma_px))) for i in -r:r]
    g ./= sum(g)
    n, m = size(A)
    if sigma_px > 12.0 && r > 16
        # Exact zero-padded separable 1-D RFFT (O(N log N) instead of O(N * r) for wide BSE/fog footprints)
        N1 = nextprod([2, 3, 5], n + 2r)
        g1 = zeros(N1); g1[1:2r+1] .= g; G1 = rfft(g1)
        P1 = zeros(N1, m); P1[1:n, :] .= A
        T1 = irfft(rfft(P1, 1) .* G1, N1, 1)[r+1:r+n, :]
        N2 = nextprod([2, 3, 5], m + 2r)
        g2 = zeros(N2); g2[1:2r+1] .= g; G2 = reshape(rfft(g2), 1, :)
        P2 = zeros(n, N2); P2[:, 1:m] .= T1
        return irfft(rfft(P2, 2) .* G2, N2, 2)[:, r+1:r+m]
    end
    T = zeros(n, m); O = zeros(n, m)
    @inbounds for j in 1:m, i in 1:n
        s = 0.0
        for k in max(-r, 1 - i):min(r, n - i)
            s += g[k+r+1] * A[i+k, j]
        end
        T[i, j] = s
    end
    @inbounds for j in 1:m, i in 1:n
        s = 0.0
        for k in max(-r, 1 - j):min(r, m - j)
            s += g[k+r+1] * T[i, j+k]
        end
        O[i, j] = s
    end
    return O
end

"Block-average A by an integer factor f (partial edge blocks average over the full f x f)."
function block_mean(A::AbstractMatrix, f::Int)
    n, m = size(A); nc, mc = cld(n, f), cld(m, f)
    C = zeros(nc, mc)
    @inbounds for j in 1:m, i in 1:n
        C[(i-1)÷f+1, (j-1)÷f+1] += A[i, j]
    end
    return C ./ (f * f)
end
"Bilinear sample of coarse grid C (cell size f fine pixels, cell centres at (c-0.5)f) at fine pixel centres."
function upsample_bilinear(C::AbstractMatrix{Float64}, f::Int, n::Int, m::Int; off_i::Float64 = 0.0, off_j::Float64 = 0.0)
    nc, mc = size(C)
    O = zeros(n, m)
    @inbounds for j in 1:m, i in 1:n
        fi = (i - 0.5 + off_i) / f + 0.5; fj = (j - 0.5 + off_j) / f + 0.5
        i0 = clamp(floor(Int, fi), 1, nc); j0 = clamp(floor(Int, fj), 1, mc)
        i1 = min(i0 + 1, nc); j1 = min(j0 + 1, mc)
        wi = clamp(fi - i0, 0.0, 1.0); wj = clamp(fj - j0, 0.0, 1.0)
        O[i, j] = (1 - wi) * ((1 - wj) * C[i0, j0] + wj * C[i0, j1]) + wi * ((1 - wj) * C[i1, j0] + wj * C[i1, j1])
    end
    return O
end

"""
Exposure model used by all three PEC methods and by the noise / LER analysis.

    E = [ Ks (*) D  +  Kl (*) D_ctx ] / Ktot  +  fog,      latent L = G(sigma_res) (*) E

Ks: short-range kernel (r < rsplit) on the fine grid (pixel p);  Kl: long-range kernel
(r >= rsplit) on a coarse grid of pixel p*fc over the window plus a context margin, where the dose
outside the window is the context dose map `ctx` (coarse);  Ktot: total kernel energy (so a large
uniform pad at D = 1 reads E = 1 before fog);  fog: a constant per window from the plate-scale
model (eta_fog_eff x local fog density).  sigma_res = sqrt(beam_sigma^2 + acid_sigma^2).
`kind` = :tab uses the MC tables directly (MC forward imaging), :fit uses the fitted Gaussians.
"""
struct ExposureModel
    p::Float64            # fine pixel nm
    fc::Int               # coarse factor
    Ks::Matrix{Float64}
    Kl::Matrix{Float64}   # on the coarse grid
    Ktot::Float64
    sigma_res_px::Float64
    margin_c::Int         # coarse context margin (cells) on each side
    th::Float64           # resist threshold on L (fraction of the large-pad exposure)
    kind::Symbol
end

function exposure_model(mc, psf::PSF; p = 10.0, fc = 32, rsplit = NaN, beam_sigma_nm = 8.5,
                        acid_sigma_nm = 15.0, kind::Symbol = :tab, th = 0.5, rlong_max = NaN)
    rs = isnan(rsplit) ? min(max(4psf.ss, 0.5 * psf.sl, 600.0), 3000.0) : rsplit
    rl = isnan(rlong_max) ? min(4.5psf.sl, 2.0e5) : rlong_max
    rl = max(rl, rs + p * fc)
    if kind === :tab
        P = radial_psf(mc)
        Ks = tabulated_kernel(P.edges, P.tot, p, 0.0, rs)
        Kl = rl > rs ? tabulated_kernel(P.edges, P.tot, p * fc, rs, rl; ns = 4) : zeros(1, 1)
        Ktot = sum(P.tot[k] * pi * (P.edges[k+1]^2 - P.edges[k]^2) for k in eachindex(P.tot) if P.edges[k+1] <= rl)
    else
        P = (edges = vcat(0.0, exp.(range(log(0.05), log(2.0e5), length = 2000))),)
        e = P.edges
        dens = [psf.K * psf_density(psf, sqrt(e[k] * e[k+1]); fog = false) for k in 1:length(e)-1]
        Ks = tabulated_kernel(e, dens, p, 0.0, rs)
        Kl = rl > rs ? tabulated_kernel(e, dens, p * fc, rs, rl; ns = 4) : zeros(1, 1)
        Ktot = sum(dens[k] * pi * (e[k+1]^2 - e[k]^2) for k in eachindex(dens) if e[k+1] <= rl)
    end
    # both kinds normalise by the kernel energy inside rl (the tail beyond 4.5 s_l is < 1e-3 of it);
    # Ktot is the sum of the two discrete kernels, so a large uniform pad reads exactly 1
    Ktot_bins = Ktot
    Ktot = sum(Ks) + (size(Kl, 1) > 1 ? sum(Kl) : 0.0)
    abs(Ktot / Ktot_bins - 1) > 0.05 && @warn "kernel energy differs from the binned energy" Ktot Ktot_bins
    margin = cld(size(Kl, 1) - 1, 2)
    sres = sqrt(beam_sigma_nm^2 + acid_sigma_nm^2) / p
    return ExposureModel(p, fc, Ks, Kl, Ktot, sres, margin, th, kind)
end

"""
    expose(m, D; ctx=nothing, fog=0.0, plan_s=nothing, plan_l=nothing) -> (E, L)

D: dose x coverage on the fine window (n x m, n and m multiples of m.fc).  ctx: coarse dose x density
map covering the window plus m.margin_c cells on every side (default: zero outside the window).
"""
function expose(m::ExposureModel, D::AbstractMatrix{Float64}; ctx = nothing, fog::Float64 = 0.0,
                plan_s = nothing, plan_l = nothing)
    n, k = size(D)
    Es = plan_s === nothing ? conv2(D, m.Ks) : conv2_plan!(plan_s, D)
    if size(m.Kl, 1) > 1
        Dc = block_mean(D, m.fc)
        mg = m.margin_c
        C = ctx === nothing ? zeros(size(Dc, 1) + 2mg, size(Dc, 2) + 2mg) : copy(ctx)
        @assert size(C) == (size(Dc, 1) + 2mg, size(Dc, 2) + 2mg) "context map size"
        C[mg+1:mg+size(Dc, 1), mg+1:mg+size(Dc, 2)] .= Dc
        El_full = plan_l === nothing ? conv2(C, m.Kl) : conv2_plan!(plan_l, C)
        El = El_full[mg+1:mg+size(Dc, 1), mg+1:mg+size(Dc, 2)]
        Es .+= upsample_bilinear(El, m.fc, n, k)
    end
    E = Es ./ m.Ktot .+ fog
    L = gblur(E, m.sigma_res_px)
    return E, L
end

"Long-range part only (coarse grid), as used for the context and the surrogate's input channel."
function long_range_background(m::ExposureModel, Dfine::AbstractMatrix{Float64}, ctx)
    n, k = size(Dfine)
    Dc = block_mean(Dfine, m.fc)
    mg = m.margin_c
    C = ctx === nothing ? zeros(size(Dc, 1) + 2mg, size(Dc, 2) + 2mg) : copy(ctx)
    C[mg+1:mg+size(Dc, 1), mg+1:mg+size(Dc, 2)] .= Dc
    El = size(m.Kl, 1) > 1 ? conv2(C, m.Kl)[mg+1:mg+size(Dc, 1), mg+1:mg+size(Dc, 2)] : zeros(size(Dc))
    return upsample_bilinear(El, m.fc, n, k) ./ m.Ktot
end
