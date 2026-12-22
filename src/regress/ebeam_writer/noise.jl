# noise.jl - flux (shot) noise, beamlet current non-uniformity, stage / deflection placement noise.
#
# Electrons per pixel per pass are Poisson with mean  n = (D / passes) * N0 * g_b,  where N0 is the
# number of electrons per pixel at the nominal dose (dose * p^2 / e) and g_b the relative current of
# the beamlet that writes that pixel in that pass (static, 1-sigma spread `beamlet_nonuni`).
# Beamlet assignment (MBMW-like): the beam array has pitch q = beam_pitch/p pixels; beam (bx, by)
# writes the q x q block of pixels it scans over; pass k offsets the assignment by k*q/passes pixels
# in x and y (interleaved passes), so every pixel is written by `passes` different beamlets.
# Every pass is displaced as a whole by a Gaussian stage error plus a Gaussian deflection error.

const QE = 1.602176634e-19

"Electrons per pixel at the nominal dose (dose in uC/cm^2 = 1e-2 C/m^2, pixel p nm)."
electrons_per_pixel(dose_uC_cm2, p_nm) = dose_uC_cm2 * 1e-2 * (p_nm * 1e-9)^2 / QE

"Static beamlet current map for an array of nb_x x nb_y beams (relative, mean 1)."
beamlet_gains(rng, nbx, nby, sigma) = 1 .+ sigma .* randn(rng, nbx, nby)

"Gain of the beamlet writing pixel (i, j) in pass k (0-based) for block size q and offset step."
@inline function pixel_gain(G, i, j, k, q, passes)
    off = (k * q) ÷ passes
    bx = mod(((i - 1 + off) ÷ q), size(G, 1)) + 1
    by = mod(((j - 1 + off) ÷ q), size(G, 2)) + 1
    return G[bx, by]
end

"Precomputed padded FFT of a kernel for repeated convolutions of n x m inputs."
struct KFFT
    n::Int; m::Int; N::Int; M::Int; rk::Int; ck::Int
    F::Matrix{ComplexF64}
end
function KFFT(K::AbstractMatrix{Float64}, n::Int, m::Int)
    nk, mk = size(K)
    N = nextprod([2, 3, 5], n + nk - 1); M = nextprod([2, 3, 5], m + mk - 1)
    Kp = zeros(N, M); Kp[1:nk, 1:mk] .= K
    return KFFT(n, m, N, M, (nk - 1) ÷ 2, (mk - 1) ÷ 2, fft(Kp))
end
"Convolve A with the kernel, shifting the result by (sx, sy) pixels (sub-pixel, Fourier phase)."
function conv_shift(KF::KFFT, A::AbstractMatrix{Float64}; sx::Float64 = 0.0, sy::Float64 = 0.0)
    Ap = zeros(KF.N, KF.M); Ap[1:KF.n, 1:KF.m] .= A
    F = fft(Ap) .* KF.F
    if sx != 0 || sy != 0
        for b in 1:KF.M, a in 1:KF.N
            fa = (a - 1 <= KF.N ÷ 2 ? a - 1 : a - 1 - KF.N) / KF.N
            fb = (b - 1 <= KF.M ÷ 2 ? b - 1 : b - 1 - KF.M) / KF.M
            F[a, b] *= cis(-2pi * (fa * sx + fb * sy))
        end
    end
    C = real.(ifft(F))
    return C[KF.rk+1:KF.rk+KF.n, KF.ck+1:KF.ck+KF.m]
end

"Poisson sampler (Knuth for small means, normal approximation above 60)."
@inline function poisson(rng, lam::Float64)
    lam <= 0 && return 0
    if lam < 60
        L = exp(-lam); k = 0; p = 1.0
        while true
            p *= rand(rng)
            p <= L && return k
            k += 1
        end
    else
        return max(0, round(Int, lam + sqrt(lam) * randn(rng)))
    end
end

"Latent-image pixel kernel: short kernel / Ktot blurred by the resist Gaussian (cropped)."
function latent_kernel(m::ExposureModel)
    K = m.Ks ./ m.Ktot
    r = ceil(Int, 4m.sigma_res_px)
    Kp = zeros(size(K, 1) + 2r, size(K, 2) + 2r); Kp[r+1:r+size(K, 1), r+1:r+size(K, 2)] .= K
    return gblur(Kp, m.sigma_res_px)
end

"""
Analytic latent-image variance from Poisson electrons (no beamlet / placement terms):
Var L = (K_L^2 (*) D) / N0 (full latent kernel K_L = blurred short kernel / Ktot).
"""
function latent_variance(m::ExposureModel, Dw::AbstractMatrix{Float64}, N0::Float64; KL = latent_kernel(m))
    return conv2(Dw, KL .^ 2) ./ N0
end

"""
    stochastic_latent(m, Dw, N0, passes; rng, G=nothing, q=16, sigma_place_px=0.0, ctx, fog, Dpass)

One realisation of the latent image: Poisson electrons per pixel per pass (optionally scaled by the
beamlet gain map G), each pass shifted by an independent Gaussian placement error (pixels).  The
long-range part uses the mean dose (its shot noise is negligible: each electron spreads over um).
`Dpass` (vector of per-pass target maps) overrides the even split Dw/passes (sensor loop).
Returns (L, realised per-pass dose maps, per-pass gains map product).
"""
function stochastic_latent(m::ExposureModel, Dw::AbstractMatrix{Float64}, N0::Float64, passes::Int; rng = Xoshiro(1),
                           G = nothing, q::Int = 16, sigma_place_px::Float64 = 0.0, ctx = nothing, fog = 0.0,
                           KF = nothing, Dpass = nothing, gain_drift = nothing)
    n, k = size(Dw)
    KF === nothing && (KF = KFFT(m.Ks, n, k))
    Es = zeros(n, k)
    realised = Matrix{Float64}[]
    for pk in 0:passes-1
        target = Dpass === nothing ? Dw ./ passes : Dpass[pk+1]
        gd = gain_drift === nothing ? 1.0 : gain_drift[pk+1]
        cnt = zeros(n, k)
        @inbounds for j in 1:k, i in 1:n
            t = target[i, j]
            t > 0 || continue
            g = (G === nothing ? 1.0 : pixel_gain(G, i, j, pk, q, passes)) * gd
            cnt[i, j] = poisson(rng, t * N0 * g) / N0
        end
        push!(realised, cnt)
        sx = sigma_place_px * randn(rng); sy = sigma_place_px * randn(rng)
        Es .+= conv_shift(KF, cnt; sx = sx, sy = sy)
    end
    El = size(m.Kl, 1) > 1 ? long_range_background(m, Dw, ctx) .* m.Ktot : zeros(n, k)
    E = (Es .+ El) ./ m.Ktot .+ fog
    return gblur(E, m.sigma_res_px), realised
end

"""
LER of a set of realisations: per straight edge (non-corner samples that share direction, sense and
drawn position on consecutive lines, >= minlen samples), 3 x std of the printed position along the
edge, averaged over edges and realisations.  Also the CD 3-sigma over CD pairs.
"""
function ler_from_realisations(Ls, S::Vector{EdgeSample}, th, p; minlen = 20)
    groups = Dict{Tuple{Int8,Bool,Int},Vector{Int}}()
    for (i, s) in enumerate(S)
        s.corner && continue
        push!(get!(groups, (s.dir, s.rising, round(Int, 100s.pos)), Int[]), i)
    end
    edges = Vector{Vector{Int}}()
    for (_, ix) in groups
        sort!(ix, by = i -> S[i].line)
        run = [ix[1]]
        for t in 2:length(ix)
            if S[ix[t]].line == S[run[end]].line + 1
                push!(run, ix[t])
            else
                length(run) >= minlen && push!(edges, run); run = [ix[t]]
            end
        end
        length(run) >= minlen && push!(edges, run)
    end
    lers = Float64[]
    pr = cd_pairs(S, p)
    cdv = Float64[]
    for L in Ls
        e = epe(L, S, th, p)
        for ed in edges
            v = [e[i] for i in ed if !isnan(e[i])]
            length(v) >= minlen && push!(lers, 3std(v))
        end
        for (a, b, _) in pr
            (!isnan(e[a]) && !isnan(e[b])) && push!(cdv, e[a] + e[b])
        end
    end
    return (ler3s = isempty(lers) ? NaN : mean(lers), n_edges = length(edges), cd3s = isempty(cdv) ? NaN : 3std(cdv),
            cd_mean = isempty(cdv) ? NaN : mean(cdv))
end
