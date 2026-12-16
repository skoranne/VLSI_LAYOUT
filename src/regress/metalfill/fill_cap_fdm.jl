#!/usr/bin/env julia
# Checks the timing model of db/metal_fill.cpp against a 2-D field solution (FDM, red-black SOR).
#   julia fill_cap_fdm.jl
# Cross-sections of minimum-width met1 and met3 wires over the grounded substrate (uniform oxide
# eps_r = 3.9, grounded box 16 x 5 um, 10 nm grid).  The added capacitance
# per um of wire when grounded fill is placed
#   lateral:  2 um wide met1 fill on both sides at spacing s (the fill keepout),
#   vertical: a 3 um wide fill plate on the layer directly above / below,
# is compared with the estimate metal_fill.cpp charges to the net:
#   lateral  eps*(t+0.1um)/s per side,   vertical  eps*(w+2h)/h (the wire grown by h under the plate).
# The estimate must not be smaller than the field solution (an upper bound, so that the dC/C
# budget is conservative).  Floating fill adds less than grounded fill.
using Printf

const EPS0 = 8.8541878128e-12
const ER = 3.9
const DX = 0.01                     # um
const X0, X1, Z1 = -8.0, 8.0, 5.0   # um

function solve(conds::Vector{NTuple{5,Float64}}; tol=1e-7, maxit=40000)
    # conds: (x1, x2, z1, z2, V)
    nx = round(Int, (X1 - X0) / DX) + 1; nz = round(Int, Z1 / DX) + 1
    V = zeros(nx, nz); fixed = falses(nx, nz)
    fixed[1, :] .= true; fixed[end, :] .= true; fixed[:, 1] .= true; fixed[:, end] .= true
    wire = falses(nx, nz)
    for (k, c) in enumerate(conds)
        i1 = round(Int, (c[1] - X0) / DX) + 1; i2 = round(Int, (c[2] - X0) / DX) + 1
        j1 = round(Int, c[3] / DX) + 1; j2 = round(Int, c[4] / DX) + 1
        V[i1:i2, j1:j2] .= c[5]; fixed[i1:i2, j1:j2] .= true
        k == 1 && (wire[i1:i2, j1:j2] .= true)
    end
    ω = 2 / (1 + sin(pi / max(nx, nz)))
    for it in 1:maxit
        md = 0.0
        for p in 0:1, j in 2:nz-1
            @inbounds for i in (2 + ((j + p) & 1)):2:nx-1
                fixed[i, j] && continue
                v = 0.25 * (V[i+1, j] + V[i-1, j] + V[i, j+1] + V[i, j-1])
                d = v - V[i, j]; V[i, j] += ω * d
                md = max(md, abs(d))
            end
        end
        md < tol && break
    end
    # charge on the wire (Gauss, outward flux), F per m of wire length
    Q = 0.0
    for j in 2:nz-1, i in 2:nx-1
        wire[i, j] || continue
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            wire[i+di, j+dj] && continue
            Q += EPS0 * ER * (V[i, j] - V[i+di, j+dj])    # E*dx with dx cancelling
        end
    end
    return Q   # C/m at 1 V
end

eps_um = EPS0 * ER * 1e9          # fF/um per (um/um)
const KFRINGE = 0.10              # metal_fill.cpp kFringe
fails = 0
# (name, w, t, zb, cpersq, edgecap, lateral spacings, (above: zb, t), (below: zb, t) or nothing)
CASES = [("met1", 0.14, 0.35, 1.3761, 2.57784e-5, 4.0567e-5, (0.3, 0.5, 0.8, 1.5), (2.0061, 0.35), (0.9361, 0.10)),
         ("met3", 0.30, 0.80, 2.7861, 1.23729e-5, 4.0989e-5, (0.4, 0.6, 1.0, 1.5), (4.0211, 0.80), (2.0061, 0.35))]
for (nm, w, t, zb, cps, edg, ss, up, dn) in CASES
    wire = (-w / 2, w / 2, zb, zb + t, 1.0)
    C0 = solve([wire]) * 1e9
    @printf("%s wire %.2f x %.2f um alone: FDM C = %.5f fF/um, model cpersq*w + 2*edgecap = %.5f fF/um\n",
            nm, w, t, C0, (cps * w + 2 * edg) * 1e3)
    for s in ss
        L = (-w / 2 - s - 2.0, -w / 2 - s, zb, zb + t, 0.0); R = (w / 2 + s, w / 2 + s + 2.0, zb, zb + t, 0.0)
        C1 = solve([wire, L, R]) * 1e9
        est = 2 * eps_um * (t + KFRINGE) / s
        ok = est >= C1 - C0
        global fails += ok ? 0 : 1
        @printf("  lateral s=%.2f um: FDM dC = %.5f, estimate 2*eps*(t+%.2f)/s = %.5f fF/um (x%.2f) %s\n",
                s, C1 - C0, KFRINGE, est, est / max(C1 - C0, 1e-12), ok ? "ok" : "FAIL (underestimate)")
    end
    for (lbl, (z2, t2)) in (("above", up), ("below", dn))
        P = (-1.5, 1.5, z2, z2 + t2, 0.0)
        C2 = solve([wire, P]) * 1e9
        h = lbl == "above" ? z2 - (zb + t) : zb - (z2 + t2)
        est = eps_um * (w + 2h) / h
        ok = est >= C2 - C0
        global fails += ok ? 0 : 1
        @printf("  vertical 3 um plate %s (h=%.3f): FDM dC = %.5f, estimate eps*(w+2h)/h = %.5f fF/um (x%.2f) %s\n",
                lbl, h, C2 - C0, est, est / max(C2 - C0, 1e-12), ok ? "ok" : "FAIL (underestimate)")
    end
end
println(fails == 0 ? "FILLCAP RESULT PASS" : "FILLCAP RESULT FAIL ($fails)")
exit(fails)
