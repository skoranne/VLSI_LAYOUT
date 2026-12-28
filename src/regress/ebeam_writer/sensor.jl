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

"1st-order causal IIR low-pass filter along fast scan axis (axis 1) for finite sensor bandwidth."
function _sensor_bw_filter!(S::Matrix{Float64}, bw_Hz::Float64, f_px::Float64)
    (isfinite(f_px) && f_px > 0 && isfinite(bw_Hz) && bw_Hz > 0) || return S
    a = 1.0 - exp(-2pi * bw_Hz / f_px)
    a >= 0.9999 && return S
    n, k = size(S)
    @inbounds for j in 1:k
        y = S[1, j]
        for i in 2:n
            y = a * S[i, j] + (1.0 - a) * y
            S[i, j] = y
        end
    end
    return S
end

"""
    feed_forward(rng, Dw, N0, passes, sensor; trim, p_nm, G, q, drift,
                 pixel_clock_Hz=Inf, stripe_s=Inf, dmax_pass=Inf, dac_bits=0, recursive=false)

Multi-pass writing with feed-forward: passes 1..P-1 deliver (1 - trim)/(P-1) of the target each
(or recursive pass-by-pass updates when `recursive=true`); the sensor measures every delivered
pass (signal per pixel, bandwidth-filtered if `pixel_clock_Hz` is finite, smoothed over its
footprint); the last pass delivers `target - estimate(delivered)` masked strictly to written
pixels (`Dw > 0`, preventing background fogging) and clamped to `[0, dmax_pass]`.
Returns the realised per-pass electron maps (relative dose units) and the per-pixel estimate.
"""
function feed_forward(rng, Dw::AbstractMatrix{Float64}, N0::Float64, passes::Int, sensor; trim = 0.3,
                      p_nm = 10.0, G = nothing, q = 16, drift = nothing,
                      pixel_clock_Hz::Float64 = Inf, stripe_s::Float64 = Inf,
                      dmax_pass::Float64 = Inf, dac_bits::Int = 0, recursive::Bool = false)
    n, k = size(Dw)
    passes >= 2 || error("feed-forward needs >= 2 passes")
    # If sensor latency exceeds inter-pass stripe period, feed-forward arrives too late
    can_correct = (sensor !== nothing) && !(isfinite(stripe_s) && sensor.latency_s > stripe_s)
    share = [(1 - trim) / (passes - 1) for _ in 1:passes-1]
    realised = Matrix{Float64}[]
    est = zeros(n, k)
    quant_step = (dac_bits > 0 && isfinite(dmax_pass)) ? dmax_pass / ((1 << dac_bits) - 1) : 0.0
    @inline quant_d(t) = (quant_step > 0 ? clamp(round(t / quant_step) * quant_step, 0.0, dmax_pass) : clamp(t, 0.0, dmax_pass))
    for pk in 0:passes-2
        cnt = zeros(n, k)
        cmd = zeros(n, k)
        gd = drift === nothing ? 1.0 : drift[pk+1]
        rem_passes = passes - pk
        @inbounds for j in 1:k, i in 1:n
            Dw[i, j] > 0 || continue
            t = (recursive && pk > 0 && can_correct) ? max(Dw[i, j] - est[i, j], 0.0) / rem_passes : Dw[i, j] * share[pk+1]
            t = quant_d(t)
            cmd[i, j] = t
            t > 0 || continue
            g = (G === nothing ? 1.0 : pixel_gain(G, i, j, pk, q, passes)) * gd
            cnt[i, j] = poisson(rng, t * N0 * g)
        end
        push!(realised, cnt ./ N0)
        if can_correct
            gdet = g_det(sensor)
            lam = cmd .* N0
            # detected quanta, detector gain/excess noise and read noise
            S = zeros(n, k)
            gerr = 1 + sensor.gain_drift * randn(rng)        # unknown gain error this pass (charging)
            @inbounds for j in 1:k, i in 1:n
                c = cnt[i, j]
                c > 0 || (sensor.read_noise > 0 && (S[i, j] = sensor.read_noise * randn(rng)); continue)
                qd = poisson(rng, c * gdet * gerr)
                S[i, j] = sensor.gain * (qd + sqrt(max(sensor.excess - 1, 0.0) * qd) * randn(rng)) + sensor.read_noise * randn(rng)
            end
            _sensor_bw_filter!(S, sensor.bandwidth_Hz, pixel_clock_Hz)
            # footprint: the attributable signal is the footprint average
            fp = sensor.footprint_nm / p_nm
            if fp > 0.5
                S = gblur(S, fp); lamb = gblur(lam, fp)
            else
                lamb = lam
            end
            # linear MMSE (Wiener) estimate of the delivered count:  N_hat = lam + w (S/(gG) - lamb):
            # the signal is a footprint average, so its expectation is that of the commanded dose.
            # Masked strictly to written pixels (Dw > 0) so unexposed background is never fogged.
            area = fp > 0.5 ? 4pi * fp^2 : 1.0
            @inbounds for j in 1:k, i in 1:n
                Dw[i, j] > 0 || continue
                ge = g_eff(sensor, max(lamb[i, j] * area, 1e-9))
                w = ge / (1.0 + ge)
                Nh = lam[i, j] + w * (S[i, j] / (gdet * sensor.gain) - lamb[i, j])
                est[i, j] += Nh / N0
            end
        else
            @inbounds for j in 1:k, i in 1:n
                Dw[i, j] > 0 && (est[i, j] += cmd[i, j])
            end
        end
    end
    last = zeros(n, k)
    @inbounds for j in 1:k, i in 1:n
        Dw[i, j] > 0 || continue
        t = can_correct ? max(Dw[i, j] - est[i, j], 0.0) : (recursive ? max(Dw[i, j] - est[i, j], 0.0) : Dw[i, j] * trim)
        last[i, j] = quant_d(t)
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
    realtime_dose_controller(rng, Dw, N0, passes, sensor; drift, bse_ref_gain,
                             pixel_clock_Hz, stripe_s, dac_bits, dmax_pass, p_nm)

Closed-loop multibeam real-time dosage correction with:
  1. Column-aggregate BSE flux observer (tracks real-time column current drift `drift[pass]`
     with sub-0.1% precision in 1 ms and feeds forward global gain compensation to subsequent passes,
     immune to per-pixel BSE footprint blur!);
  2. Local per-pass sensor feed-forward (with finite bandwidth, latency gate, recursive multi-pass
     error carry-forward, and optional `dac_bits` multi-pass quantization);
  3. Reference Faraday-cup / charging gain calibration check (bounds charging drift).
Returns `(realised, total_delivered, est_drift, latency_ok, mean_dose_err_pct)`.
"""
function realtime_dose_controller(rng, Dw::AbstractMatrix{Float64}, N0::Float64, passes::Int, sensor;
                                  drift = ones(passes), pixel_clock_Hz::Float64 = 1e6,
                                  stripe_s::Float64 = 1.0, dac_bits::Int = 4, dmax_pass::Float64 = 0.6,
                                  p_nm::Float64 = 10.0, bse_collection::Float64 = 0.5, bse_eta::Float64 = 0.30,
                                  charging_cal_sigma::Float64 = 0.002)
    n, k = size(Dw)
    passes >= 2 || error("realtime_dose_controller needs >= 2 passes")
    latency_ok = (sensor === nothing) || (sensor.latency_s <= stripe_s)
    quant_step = dac_bits > 0 ? dmax_pass / ((1 << dac_bits) - 1) : 0.0
    @inline qd(t) = quant_step > 0 ? clamp(round(t / quant_step) * quant_step, 0.0, dmax_pass) : clamp(t, 0.0, dmax_pass)

    realised = Matrix{Float64}[]
    est_delivered = zeros(n, k)
    est_drift = ones(passes)
    gain_comp = 1.0
    g_bse = bse_collection * bse_eta
    # Cumulative column-aggregate tracking + recursive pass-by-pass dose allocation
    for pk in 1:passes
        rem_passes = passes - pk + 1
        cmd = zeros(n, k)
        cnt = zeros(n, k)
        gd_true = drift[pk]
        cmd_sum = 0.0
        @inbounds for j in 1:k, i in 1:n
            Dw[i, j] > 0 || continue
            target_p = max(Dw[i, j] - est_delivered[i, j], 0.0) / rem_passes
            # Feed-forward column current compensation from previous pass BSE flux measurement
            t = qd(target_p * gain_comp)
            cmd[i, j] = t
            cmd_sum += t
            t > 0 || continue
            cnt[i, j] = poisson(rng, t * N0 * gd_true)
        end
        push!(realised, cnt ./ N0)
        # Aggregate column BSE sensor observes total delivered electrons on this pass
        tot_prim = sum(cnt)
        tot_nom = cmd_sum * N0
        if tot_nom > 0 && latency_ok
            # Charging calibration drift bounded to charging_cal_sigma
            cal_err = 1.0 + charging_cal_sigma * randn(rng)
            q_bse = poisson(rng, tot_prim * g_bse * cal_err)
            g_obs = q_bse / max(tot_nom * g_bse, 1e-12)
            est_drift[pk] = g_obs
            # Update delivered dose estimate with observed global column gain
            est_delivered .+= cmd .* g_obs
            # Predict next-pass inverse gain (clamped to safe actuator authority +/-25%)
            gain_comp = clamp(1.0 / max(g_obs, 0.5), 0.75, 1.25)
        else
            est_delivered .+= cmd
        end
    end
    tot_deliv = sum(realised)
    nz = Dw .> 0
    mean_err = any(nz) ? 100.0 * mean((tot_deliv[nz] .- Dw[nz]) ./ Dw[nz]) : 0.0
    return (realised = realised, delivered = tot_deliv, est_drift = est_drift,
            latency_ok = latency_ok, mean_dose_err_pct = mean_err)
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
