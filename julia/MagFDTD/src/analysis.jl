# Spectral post-processing.

"Power transmission |a_out/a_in|² between two mode monitors of a result."
transmission(r, iin::Int=1, iout::Int=2) = abs2.(r.a_plus[iout] ./ r.a_plus[iin])

"""
    find_dips(f, T; min_depth=0.1) -> Vector{Float64}

Resonance (dip) frequencies of a through-port spectrum: local minima deeper than
`min_depth` below the neighbouring maxima, refined by a parabola through 3 points.
"""
function find_dips(f::AbstractVector, T::AbstractVector; min_depth=0.1)
    out = Float64[]
    n = length(T)
    for i in 2:n-1
        (T[i] < T[i-1] && T[i] <= T[i+1]) || continue
        lo = max(1, i - 10); hi = min(n, i + 10)
        maximum(T[lo:hi]) - T[i] < min_depth && continue
        y0, y1, y2 = T[i-1], T[i], T[i+1]
        d = y0 - 2y1 + y2
        δ = d == 0 ? 0.0 : (y0 - y2) / (2d)
        push!(out, f[i] + δ * (f[i+1] - f[i]))
    end
    out
end

"Mean spacing of consecutive resonances (free spectral range)."
fsr(dips::AbstractVector) = length(dips) < 2 ? NaN : (dips[end] - dips[1]) / (length(dips) - 1)

"""
    merge_doublets(modes; tol) -> modes

Merge harmonic-inversion modes (f, Q, amp) closer than `tol` in frequency (CW/CCW
doublets split by backscattering), keeping amplitude-weighted f and the strongest Q.
"""
function merge_doublets(modes::Vector{NTuple{3,Float64}}; tol::Real)
    out = NTuple{3,Float64}[]
    for m in sort(modes; by=first)
        if !isempty(out) && m[1] - out[end][1] < tol
            a = out[end]; w = a[3] + m[3]
            out[end] = ((a[1] * a[3] + m[1] * m[3]) / w, a[3] >= m[3] ? a[2] : m[2], w)
        else
            push!(out, m)
        end
    end
    out
end

"""
    neff_propagation(r, Δx; guess, imon=(1,2)) -> Vector{Float64}

Effective index the FDTD actually propagates, from the phase advance of the forward mode
coefficient between two monitors Δx apart: arg(a₂/a₁) = 2π f n Δx (mod 2π, branch chosen
nearest `guess`). Independent of the mode solver's own n_eff.
"""
function neff_propagation(r, Δx::Real; guess::Real, imon=(1, 2))
    out = Float64[]
    for (k, f) in enumerate(r.freqs)
        φ = angle(r.a_plus[imon[2]][k] / r.a_plus[imon[1]][k])
        m = round((2pi * f * guess * Δx - φ) / 2pi)
        push!(out, (φ + 2pi * m) / (2pi * f * Δx))
    end
    out
end
