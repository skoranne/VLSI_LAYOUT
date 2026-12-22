# sensor.jl - co-located backscatter / secondary electron detectors and multi-pass dose feed-forward.
#
# Signal model per pixel per pass: N primaries (Poisson, mean lambda) produce Q ~ Poisson(N g)
# detected quanta, g = collection x yield (eta for BSE, delta for SE); the detector output is
# S = G (Q + multiplication noise, excess factor F) + read noise (sigma_r electrons rms).
# Bayes / Fisher bound: the posterior variance of N given S is
#     Var(N | S) = lambda / (1 + g_eff),   g_eff = g / (F + sigma_r^2 / (lambda g G^2)),
# so at most a fraction g_eff/(1+g_eff) of the shot-noise variance of a measured pass can be removed
# by correcting later passes.  For g << 1 (every realistic e-beam detector) the gain is small.
# A detector whose footprint (BSE exit radius at 50 keV: um) is much larger than the resist blur
# only sees the footprint average: the correctable share of the blur-scale noise shrinks by
# (blur area / footprint area).  The last pass cannot be corrected at all.

"Lin-Joy universal SE yield of a polymer (delta_max 1.8 at E_m 0.3 keV), plus SE2 from backscatter."
function se_yield(E0_keV; eta = 0.0, dmax = 1.8, Em = 0.3, beta_se2 = 2.5)
    x = E0_keV / Em
    d1 = dmax * 1.28 * x^-0.67 * (1 - exp(-1.614 * x^1.67))
    return (se1 = d1, se2 = d1 * beta_se2 * eta, total = d1 * (1 + beta_se2 * eta))
end

Base.@kwdef struct Sensor
    name::String
    kind::Symbol               # :bse or :se1
    collection::Float64        # geometric collection efficiency
    yield::Float64             # quanta per primary (eta or delta_SE1)
    gain::Float64 = 1.0        # output electrons per detected quantum
    excess::Float64 = 1.0      # multiplication excess noise factor F
    read_noise::Float64 = 0.0  # output electrons rms per pixel sample
    footprint_nm::Float64      # 1-sigma spatial footprint of the attributable signal
    bandwidth_Hz::Float64
    latency_s::Float64         # detector + processing + data path to the blanker
    gain_drift::Float64 = 0.0  # 1-sigma relative gain error per pass (charging, contamination)
end
g_det(s::Sensor) = s.collection * s.yield
"Effective information gain per primary for a mean of lambda primaries per sample."
g_eff(s::Sensor, lambda) = g_det(s) / (s.excess + s.read_noise^2 / max(lambda * g_det(s) * s.gain^2, 1e-30))
"Fraction of a measured pass's shot-noise variance that later passes can remove (pixel scale)."
correctable_fraction(s::Sensor, lambda) = (ge = g_eff(s, lambda); ge / (1 + ge))
"... at the resist-blur scale sigma_b (nm), for white noise: x (sigma_b^2 / max(sigma_b^2, footprint^2))."
correctable_fraction_blur(s::Sensor, lambda, sigma_b) = correctable_fraction(s, lambda) * min(1.0, sigma_b^2 / max(s.footprint_nm^2, 1e-30))

"""
    feed_forward(rng, Dw, N0, passes, sensor; trim) -> (Dpass, realised, estimate)

Multi-pass writing with feed-forward: passes 1..P-1 deliver (1 - trim)/(P-1) of the target each;
the sensor measures every delivered pass (signal per pixel, smoothed over its footprint); the last
pass delivers  target - estimate(delivered)  (clamped at 0: dose can only be added).
`trim` = share of the dose reserved for the last pass (must cover the negative corrections).
Without a sensor (sensor === nothing) the last pass delivers its nominal share.
Returns the realised per-pass electron maps (relative dose units) and the per-pixel estimate.
"""
function feed_forward(rng, Dw::AbstractMatrix{Float64}, N0::Float64, passes::Int, sensor; trim = 0.3,
                      p_nm = 10.0, G = nothing, q = 16, drift = nothing)
    n, k = size(Dw)
    passes >= 2 || error("feed-forward needs >= 2 passes")
    share = [(1 - trim) / (passes - 1) for _ in 1:passes-1]
    realised = Matrix{Float64}[]
    est = zeros(n, k)
    for pk in 0:passes-2
        cnt = zeros(n, k)
        gd = drift === nothing ? 1.0 : drift[pk+1]
        @inbounds for j in 1:k, i in 1:n
            t = Dw[i, j] * share[pk+1]
            t > 0 || continue
            g = (G === nothing ? 1.0 : pixel_gain(G, i, j, pk, q, passes)) * gd
            cnt[i, j] = poisson(rng, t * N0 * g)
        end
        push!(realised, cnt ./ N0)
        if sensor !== nothing
            gdet = g_det(sensor)
            lam = Dw .* share[pk+1] .* N0
            # detected quanta, detector gain/excess noise and read noise
            S = zeros(n, k)
            gerr = 1 + sensor.gain_drift * randn(rng)        # unknown gain error this pass (charging)
            @inbounds for j in 1:k, i in 1:n
                c = cnt[i, j]
                c > 0 || (sensor.read_noise > 0 && (S[i, j] = sensor.read_noise * randn(rng)); continue)
                qd = poisson(rng, c * gdet * gerr)
                S[i, j] = sensor.gain * (qd + sqrt(max(sensor.excess - 1, 0.0) * qd) * randn(rng)) + sensor.read_noise * randn(rng)
            end
            # footprint: the attributable signal is the footprint average
            fp = sensor.footprint_nm / p_nm
            if fp > 0.5
                S = gblur(S, fp); lamb = gblur(lam, fp)
            else
                lamb = lam
            end
            # linear MMSE (Wiener) estimate of the delivered count:  N_hat = lam + w (S/(gG) - lam).
            # With a footprint the blurred signal estimates the footprint-mean fluctuation, which is
            # the regression of the pixel count on that mean (coefficient ~1); the information gain
            # uses the quanta collected over the footprint area.
            area = fp > 0.5 ? 4pi * fp^2 : 1.0
            ge = [g_eff(sensor, max(lamb[i, j] * area, 1e-9)) for i in 1:n, j in 1:k]
            w = ge ./ (1 .+ ge)
            Nh = lam .+ w .* (S ./ (gdet * sensor.gain) .- lamb)
            est .+= Nh ./ N0
        else
            est .+= Dw .* share[pk+1]
        end
    end
    last = max.(Dw .- est, 0.0)
    if sensor === nothing
        last = Dw .* trim
    end
    cnt = zeros(n, k)
    gd = drift === nothing ? 1.0 : drift[passes]
    @inbounds for j in 1:k, i in 1:n
        t = last[i, j]
        t > 0 || continue
        g = (G === nothing ? 1.0 : pixel_gain(G, i, j, passes - 1, q, passes)) * gd
        cnt[i, j] = poisson(rng, t * N0 * g)
    end
    push!(realised, cnt ./ N0)
    return realised, est
end

"""
Beamlet current calibration by lock-in on an aggregate (column) detector: with B beams blanked by
known random patterns (on-probability p_on), the least-squares estimate of each beam's current from
N pixel slots has relative variance  2B/(N mu)  (mu = detected quanta per beam per slot); returns
the 1-sigma relative error and the calibration time at pixel clock f_px.
"""
function lockin_calibration(B::Int, mu::Float64, N::Float64, f_px::Float64; p_on = 0.5)
    rel = sqrt(B / (N * mu * p_on * (1 - p_on)) * p_on)
    return (rel_sigma = rel, time_s = N / f_px)
end
"Slots needed for a target relative error."
lockin_slots(B, mu, target; p_on = 0.5) = B * p_on / (mu * p_on * (1 - p_on) * target^2)
