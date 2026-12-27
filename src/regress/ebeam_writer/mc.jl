# mc.jl - electron Monte Carlo in a layered mask blank (part of EbeamWriter.jl).
#
# Physics (Joy & Luo, Scanning 11, 176 (1989); Joy, "Monte Carlo Modeling for Electron Microscopy
# and Microanalysis", OUP 1995, ch. 3-4):
#   * elastic: screened Rutherford total cross section per atom (relativistically corrected)
#       sigma = 5.21e-21 (Z/E)^2 4pi/(a(1+a)) ((E+511)/(E+1022))^2  cm^2,  a = 3.4e-3 Z^0.67 / E  (E keV)
#     and the matching angular distribution cos(theta) = 1 - 2aR/(1+a-R);
#   * inelastic: continuous slowing down, Joy-Luo modified Bethe stopping power
#       dE/ds = -78500 rho/E sum_i w_i Z_i/A_i ln(1.166 (E + 0.85 J_i)/J_i)  keV/cm,
#       J = (9.76 Z + 58.5 Z^-0.19) eV;
#   * compounds: element chosen per collision in proportion to n_i sigma_i; stopping power additive;
#   * layers: a free path that crosses an interface is cut there and resampled in the new layer
#     (exact for a memoryless process).  z points down into the blank; z < 0 is vacuum.
# What it does NOT model (stated, checked against GEANT4 where that is available): secondary-electron
# cascades (fast secondaries carry part of the energy a few nm-tens of nm sideways), Mott corrections
# for high Z at low energy, charging, bremsstrahlung.
#
# Tallies per primary (one thread-local copy each, summed at the end):
#   * resist energy deposit vs lateral radius r, split by origin:
#       :fwd  - deposited by the primary before it first leaves the resist downward,
#       :bs_s - by electrons that came back up after a maximum depth < zsplit (absorber/multilayer:
#               short-range backscatter),
#       :bs_l - by electrons that came back from deeper (substrate: long-range backscatter);
#   * deposited energy vs depth z (whole stack) and an (r, z) map for the heat source shape;
#   * backscattered electrons: number, energy, exit radius histogram.

using Random

const NA = 6.02214076e23

struct Element
    sym::String
    Z::Float64
    A::Float64
end
const ELEMENTS = Dict(
    "H" => Element("H", 1, 1.008), "B" => Element("B", 5, 10.81), "C" => Element("C", 6, 12.011),
    "N" => Element("N", 7, 14.007), "O" => Element("O", 8, 15.999), "Si" => Element("Si", 14, 28.086),
    "Ti" => Element("Ti", 22, 47.867), "Cr" => Element("Cr", 24, 51.996), "Mo" => Element("Mo", 42, 95.95),
    "Ru" => Element("Ru", 44, 101.07), "Ta" => Element("Ta", 73, 180.948), "Al" => Element("Al", 13, 26.982),
    "Cu" => Element("Cu", 29, 63.546), "Au" => Element("Au", 79, 196.967))

"Mean ionisation energy (keV), Berger-Seltzer fit as used by Joy-Luo."
mean_ionisation_keV(Z) = (9.76Z + 58.5Z^-0.19) * 1e-3

struct Material
    name::String
    rho::Float64              # g/cm^3
    Z::Vector{Float64}
    A::Vector{Float64}
    w::Vector{Float64}        # mass fractions
    n::Vector{Float64}        # atoms / nm^3
    J::Vector{Float64}        # keV
    Z067::Vector{Float64}     # precomputed Z^0.67 (avoids pow in hot elastic loop)
    wZA::Vector{Float64}      # precomputed w * Z / A (avoids div in hot stopping loop)
    k_ther::Float64           # thermal conductivity W/m/K   (thermal model)
    cp::Float64               # J/kg/K
    cte::Float64              # 1/K
end

"""
    Material(name, rho, atoms; k, cp, cte)

`atoms` = [("Si", 1.0), ("O", 2.0)]: atomic proportions (normalised internally).
"""
function Material(name::String, rho::Float64, atoms::Vector{Tuple{String,Float64}}; k = 1.0, cp = 700.0, cte = 0.0)
    els = [ELEMENTS[s] for (s, _) in atoms]
    x = [a for (_, a) in atoms]; x ./= sum(x)
    m = [x[i] * els[i].A for i in eachindex(els)]
    w = m ./ sum(m)
    Z = [e.Z for e in els]; A = [e.A for e in els]
    n = [rho * NA * w[i] / A[i] * 1e-21 for i in eachindex(els)]
    return Material(name, rho, Z, A, w, n, mean_ionisation_keV.(Z), Z .^ 0.67, w .* Z ./ A, k, cp, cte)
end

# Material library (densities and thermal data are stated assumptions; see README "Assumed numbers").
const MAT = Dict(
    # positive CAR, polyhydroxystyrene-like C8H8O
    "CAR" => Material("CAR", 1.18, [("C", 8.0), ("H", 8.0), ("O", 1.0)]; k = 0.2, cp = 1400.0, cte = 70e-6),
    "TaBN" => Material("TaBN", 13.0, [("Ta", 0.80), ("B", 0.10), ("N", 0.10)]; k = 10.0, cp = 160.0, cte = 6e-6),
    "Ru" => Material("Ru", 12.37, [("Ru", 1.0)]; k = 117.0, cp = 238.0, cte = 6.4e-6),
    "Mo" => Material("Mo", 10.22, [("Mo", 1.0)]; k = 138.0, cp = 251.0, cte = 4.8e-6),
    "Si" => Material("Si", 2.33, [("Si", 1.0)]; k = 148.0, cp = 705.0, cte = 2.6e-6),
    # ULE-type low-thermal-expansion glass: SiO2 with ~7 wt% TiO2
    "LTEM" => Material("LTEM", 2.21, [("Si", 0.925), ("Ti", 0.075), ("O", 2.0)]; k = 1.31, cp = 767.0, cte = 0.03e-6),
    "quartz" => Material("quartz", 2.20, [("Si", 1.0), ("O", 2.0)]; k = 1.38, cp = 740.0, cte = 0.5e-6),
    "Cr" => Material("Cr", 7.19, [("Cr", 1.0)]; k = 94.0, cp = 449.0, cte = 4.9e-6),
    "Al" => Material("Al", 2.70, [("Al", 1.0)]),
    "Cu" => Material("Cu", 8.96, [("Cu", 1.0)]),
    "Au" => Material("Au", 19.32, [("Au", 1.0)]),
)

struct Layer
    mat::Material
    z0::Float64   # nm, top
    z1::Float64   # nm, bottom (Inf for the substrate)
end

struct Stack
    name::String
    layers::Vector{Layer}
    resist_nm::Float64        # layer 1 is the resist
    zsplit::Float64           # short- vs long-range backscatter split depth (bottom of the dense film stack)
end

function make_stack(name::String, spec0::Vector{<:Tuple}; zsplit = NaN)
    spec = [(String(a), Float64(b)) for (a, b) in spec0]
    ls = Layer[]; z = 0.0
    for (k, (m, t)) in enumerate(spec)
        z1 = k == length(spec) ? Inf : z + t
        push!(ls, Layer(MAT[m], z, z1)); z = z1
    end
    zs = isnan(zsplit) ? ls[end].z0 : zsplit
    return Stack(name, ls, spec[1][1] == "CAR" ? spec[1][2] : 0.0, zs)
end

"""
EUV blank: CAR / TaBN absorber / Ru cap / 40 x (Si 4.1 nm, Mo 2.8 nm) / LTEM.
Cr binary: CAR / Cr / fused silica.  The resist thickness is a parameter (100 nm at 50 keV,
50 nm at 5 keV by default).  zsplit = top of the glass.
"""
function euv_stack(; resist_nm = 100.0, absorber_nm = 60.0, pairs = 40)
    spec = Tuple{String,Float64}[("CAR", resist_nm), ("TaBN", absorber_nm), ("Ru", 2.5)]
    for _ in 1:pairs
        push!(spec, ("Si", 4.1)); push!(spec, ("Mo", 2.8))
    end
    push!(spec, ("LTEM", Inf))
    return make_stack("EUV(TaBN/Ru/MoSi/LTEM)", spec)
end
cr_stack(; resist_nm = 100.0, cr_nm = 70.0) = make_stack("Cr/quartz", [("CAR", resist_nm), ("Cr", cr_nm), ("quartz", Inf)])
bulk_stack(m::String; resist_nm = 0.0) = make_stack("bulk $m", resist_nm > 0 ? [("CAR", resist_nm), (m, Inf)] : [(m, Inf)])

# ---- cross sections ------------------------------------------------------------------------------------
@inline screen_alpha(Z, E) = 3.4e-3 * Z^0.67 / E
@inline screen_alpha_pre(Z067, E) = 3.4e-3 * Z067 / E
@inline function sigma_rutherford_nm2_pre(Z, Z067, E)
    a = screen_alpha_pre(Z067, E)
    return 5.21e-21 * (Z / E)^2 * (4pi / (a * (1 + a))) * ((E + 511.0) / (E + 1022.0))^2 * 1e14
end
@inline function sigma_rutherford_nm2(Z, E)
    return sigma_rutherford_nm2_pre(Z, Z^0.67, E)
end
# Browning-Czyzewski Mott correction (for physics = :rel_mott): suppresses Rutherford high-Z/low-E overestimate
@inline function screen_alpha_mott(Z, Z067, E)
    return (3.4e-3 * Z067 / E) * (1.0 + 0.0085 * Z^1.2 / sqrt(E + 0.1))
end
@inline function sigma_mott_nm2_pre(Z, Z067, E)
    a = screen_alpha_mott(Z, Z067, E)
    rmott = 1.0 / (1.0 + 0.0032 * Z^1.35 / (E^0.75 + 0.5))
    return rmott * 5.21e-21 * (Z / E)^2 * (4pi / (a * (1 + a))) * ((E + 511.0) / (E + 1022.0))^2 * 1e14
end
"Inverse elastic mean free path (1/nm) of a material at E keV."
function inv_mfp(m::Material, E; physics::Symbol = :legacy)
    s = 0.0
    if physics === :rel_mott
        @inbounds for i in eachindex(m.Z)
            s += m.n[i] * sigma_mott_nm2_pre(m.Z[i], m.Z067[i], E)
        end
    else
        @inbounds for i in eachindex(m.Z)
            s += m.n[i] * sigma_rutherford_nm2_pre(m.Z[i], m.Z067[i], E)
        end
    end
    return s
end
"Joy-Luo stopping power, keV/nm (positive). physics=:rel_mott applies relativistic 1/beta^2 Bethe-Bloch factor."
function stopping_keV_nm(m::Material, E; physics::Symbol = :legacy)
    s = 0.0
    if physics === :rel_mott
        tau = E / 511.0
        rel_fac = 2.0 * (1.0 + tau)^2 / (2.0 + tau)
        beta2 = 1.0 - 1.0 / ((1.0 + tau)^2)
        @inbounds for i in eachindex(m.Z)
            arg = 1.166 * (E + 0.85 * m.J[i]) * (1.0 + 0.5 * tau) / m.J[i]
            s += m.wZA[i] * max(log(arg) - 0.5 * beta2, 0.05)
        end
        return 78500.0 * m.rho / E * rel_fac * s * 1e-7
    else
        @inbounds for i in eachindex(m.Z)
            s += m.wZA[i] * log(1.166 * (E + 0.85 * m.J[i]) / m.J[i])
        end
        return 78500.0 * m.rho / E * s * 1e-7
    end
end
"Kanaya-Okayama range (nm) for a material, the usual empirical check."
function kanaya_okayama_nm(m::Material, E)
    A = sum(m.w .* m.A); Z = sum(m.w .* m.Z)
    return 0.0276 * A * E^1.67 / (Z^0.889 * m.rho) * 1000.0
end
"CSDA range (nm): integral of dE / S(E) from Ecut to E0."
function csda_range_nm(m::Material, E0; Ecut = 0.05, n = 4000)
    r = 0.0; h = (log(E0) - log(Ecut)) / n
    for k in 1:n
        E = exp(log(Ecut) + (k - 0.5) * h)
        r += E * h / stopping_keV_nm(m, E)
    end
    return r
end

# ---- tallies -------------------------------------------------------------------------------------------
const RBIN_PER_DEC = 40
const R_MIN_NM = 0.25
const R_MAX_NM = 3.0e5
nrbins() = ceil(Int, RBIN_PER_DEC * log10(R_MAX_NM / R_MIN_NM)) + 1
"Radial bin edges (nm): [0, R_MIN, ..., R_MAX]."
redges() = vcat(0.0, [R_MIN_NM * 10.0^((k - 1) / RBIN_PER_DEC) for k in 1:nrbins()])
@inline function rbin(r)
    r < R_MIN_NM && return 1
    k = floor(Int, RBIN_PER_DEC * log10(r / R_MIN_NM)) + 2
    return min(k, nrbins())
end
const ZBIN_PER_DEC = 20
const Z_MIN_NM = 1.0
const Z_MAX_NM = 1.0e5
nzbins() = ceil(Int, ZBIN_PER_DEC * log10(Z_MAX_NM / Z_MIN_NM)) + 1
zedges() = vcat(0.0, [Z_MIN_NM * 10.0^((k - 1) / ZBIN_PER_DEC) for k in 1:nzbins()])
@inline function zbin(z)
    z < Z_MIN_NM && return 1
    return min(floor(Int, ZBIN_PER_DEC * log10(z / Z_MIN_NM)) + 2, nzbins())
end
const RZ_RBIN = 10   # coarser r for the (r,z) source map: 10 bins/decade
nrz_r() = ceil(Int, RZ_RBIN * log10(R_MAX_NM / 1.0)) + 1
@inline rzbin(r) = r < 1.0 ? 1 : min(floor(Int, RZ_RBIN * log10(r)) + 2, nrz_r())
rzedges() = vcat(0.0, [10.0^((k - 1) / RZ_RBIN) for k in 1:nrz_r()])

mutable struct Tally
    fwd::Vector{Float64}       # resist deposit by radial bin, keV
    bs_s::Vector{Float64}
    bs_l::Vector{Float64}
    resist_depth::Vector{Float64}   # resist deposit vs depth (1 nm bins)
    depz::Vector{Float64}      # whole-stack deposit vs depth (log bins), keV
    deprz::Matrix{Float64}     # (r, z) deposit, keV
    nbse::Int
    ebse::Float64              # keV
    bse_r::Vector{Float64}     # BSE count by exit radius bin
    bse_E::Vector{Float64}     # BSE count by energy (1/50 of E0 bins)
    nsteps::Int
    eabs::Float64              # deposited energy (all layers), keV
    eres::Float64              # deposited in resist, keV
end
Tally(nres::Int) = Tally(zeros(nrbins()), zeros(nrbins()), zeros(nrbins()), zeros(nres), zeros(nzbins()),
                         zeros(nrz_r(), nzbins()), 0, 0.0, zeros(nrbins()), zeros(50), 0, 0.0, 0.0)
function merge!(a::Tally, b::Tally)
    a.fwd .+= b.fwd; a.bs_s .+= b.bs_s; a.bs_l .+= b.bs_l; a.resist_depth .+= b.resist_depth
    a.depz .+= b.depz; a.deprz .+= b.deprz; a.nbse += b.nbse; a.ebse += b.ebse
    a.bse_r .+= b.bse_r; a.bse_E .+= b.bse_E; a.nsteps += b.nsteps; a.eabs += b.eabs; a.eres += b.eres
    return a
end

@inline function record_bse!(T::Tally, dx, dy, E, E0)
    T.nbse += 1; T.ebse += E
    T.bse_r[rbin(sqrt(dx * dx + dy * dy))] += 1
    T.bse_E[clamp(ceil(Int, 50 * E / E0), 1, 50)] += 1
end
@inline record_bse!(T, dx, dy, E, E0) = nothing

@inline function layer_of(st::Stack, z)
    ls = st.layers
    @inbounds for k in eachindex(ls)
        z < ls[k].z1 && return k
    end
    return length(ls)
end

# deposit dE spread along the segment p0 -> p1 (only the part inside the resist is radial-tallied)
@inline function deposit!(T::Tally, st::Stack, x0, y0, z0, x1, y1, z1, dE, origin::Int, E0; substep_bulk::Bool = false)
    T.eabs += dE
    L = sqrt((x1 - x0)^2 + (y1 - y0)^2 + (z1 - z0)^2)
    if substep_bulk && L > 50.0
        nb = min(32, ceil(Int, L / 50.0))
        deb = dE / nb
        @inbounds for k in 1:nb
            t = (k - 0.5) / nb
            xm = x0 + t * (x1 - x0); ym = y0 + t * (y1 - y0); zm = max(0.0, z0 + t * (z1 - z0))
            rm = sqrt(xm * xm + ym * ym)
            zb = zbin(zm)
            T.depz[zb] += deb
            T.deprz[rzbin(rm), zb] += deb
        end
    else
        zm = 0.5 * (z0 + z1); xm = 0.5 * (x0 + x1); ym = 0.5 * (y0 + y1)
        rm = sqrt(xm * xm + ym * ym)
        @inbounds T.depz[zbin(zm)] += dE
        @inbounds T.deprz[rzbin(rm), zbin(zm)] += dE
    end
    tr = st.resist_nm
    if tr > 0 && min(z0, z1) < tr
        # in-resist part of the segment, sampled every <= 2 nm
        if L <= 0
            if substep_bulk && 0.0 <= z0 < tr
                acc = origin == 0 ? T.fwd : (origin == 1 ? T.bs_s : T.bs_l)
                @inbounds acc[rbin(sqrt(x0 * x0 + y0 * y0))] += dE
                @inbounds T.resist_depth[min(length(T.resist_depth), floor(Int, z0) + 1)] += dE
                T.eres += dE
            end
            return
        end
        n = max(1, ceil(Int, L / 2.0))
        de = dE / n
        acc = origin == 0 ? T.fwd : (origin == 1 ? T.bs_s : T.bs_l)
        @inbounds for k in 1:n
            t = (k - 0.5) / n
            z = z0 + t * (z1 - z0)
            (0.0 <= z < tr) || continue
            x = x0 + t * (x1 - x0); y = y0 + t * (y1 - y0)
            acc[rbin(sqrt(x * x + y * y))] += de
            T.resist_depth[min(length(T.resist_depth), floor(Int, z) + 1)] += de
            T.eres += de
        end
    end
end

"""
    track!(rng, T, st, E0; Ecut=0.05, x0=0, y0=0, physics=:legacy)

Transport one primary from (x0, y0, 0) along +z.  Returns nothing; fills T.
`physics = :legacy` preserves the Joy-Luo screened Rutherford reference; `:rel_mott` enables
relativistic 1/beta^2 Bethe-Bloch stopping, Browning-Czyzewski Mott high-Z screening,
exact remaining-range stopping, sub-stepped bulk deposition, and direction-cosine renormalization.
"""
function track!(rng::AbstractRNG, T, st::Stack, E0::Float64; Ecut = 0.05, x0 = 0.0, y0 = 0.0, physics::Symbol = :legacy)
    x = x0; y = y0; z = 0.0; u = 0.0; v = 0.0; w = 1.0; E = E0
    li = 1; zmax = 0.0
    origin = 0           # 0 forward (primary still on its first pass through the resist)
    left_resist = false
    tr = st.resist_nm
    ls = st.layers
    nst = 0
    rel = (physics === :rel_mott)
    @inbounds while true
        nst += 1
        L = ls[li]; m = L.mat
        # Single-pass inverse MFP (avoids 3x redundant cross-section evaluations in compounds)
        tot_imfp = 0.0
        ne = length(m.Z)
        if rel
            for i in 1:ne; tot_imfp += m.n[i] * sigma_mott_nm2_pre(m.Z[i], m.Z067[i], E); end
        else
            for i in 1:ne; tot_imfp += m.n[i] * sigma_rutherford_nm2_pre(m.Z[i], m.Z067[i], E); end
        end
        lam = 1.0 / tot_imfp
        s = -lam * log(1.0 - rand(rng))
        # distance to the layer boundary along w
        hit = false
        if w > 0 && isfinite(L.z1)
            db = (L.z1 - z) / w
            db < s && (s = db; hit = true)
        elseif w < 0
            db = (L.z0 - z) / w
            db < s && (s = db; hit = true)
        end
        # energy loss along s (CSDA, midpoint estimate)
        S1 = stopping_keV_nm(m, E; physics = physics)
        dE = S1 * s
        if dE < E
            S2 = stopping_keV_nm(m, max(E - 0.5dE, 0.5Ecut); physics = physics)
            dE = S2 * s
        end
        stop = false
        if dE >= E - Ecut
            # stops inside this segment: shorten to the remaining range, deposit all
            if rel
                Sstop = 0.5 * (S1 + stopping_keV_nm(m, max(Ecut, 0.02); physics = physics))
                s = min(s, (E - Ecut) / max(Sstop, 1e-300))
            else
                frac = clamp((E - Ecut) / max(dE, 1e-300), 0.0, 1.0)
                s *= frac
            end
            dE = E; hit = false; stop = true
        end
        x1 = x + s * u; y1 = y + s * v; z1 = z + s * w
        if hit
            # snap exactly onto the boundary
            z1 = w > 0 ? L.z1 : L.z0
        end
        # origin of this deposit: forward until the electron has once been below the resist; after
        # that every resist deposit is backscatter, short or long by the deepest point reached so far
        origin = left_resist ? (zmax < st.zsplit ? 1 : 2) : 0
        if T isa Tally
            deposit!(T, st, x, y, z, x1, y1, z1, dE, origin, E0; substep_bulk = rel)
        else
            deposit!(T, st, x, y, z, x1, y1, z1, dE, origin, E0)
        end
        x = x1; y = y1; z = z1; E -= dE
        zmax = max(zmax, z)
        left_resist |= z >= tr
        stop && break
        if hit
            if w < 0 && li == 1
                # leaves the resist surface: backscattered electron
                record_bse!(T, x - x0, y - y0, E, E0)
                break
            end
            li += w > 0 ? 1 : -1
            continue
        end
        # elastic event: choose the element, sample the angle
        if ne == 1
            Zs = m.Z[1]; Z067s = m.Z067[1]
        else
            tot = 0.0
            if rel
                for i in 1:ne; tot += m.n[i] * sigma_mott_nm2_pre(m.Z[i], m.Z067[i], E); end
            else
                for i in 1:ne; tot += m.n[i] * sigma_rutherford_nm2_pre(m.Z[i], m.Z067[i], E); end
            end
            r = rand(rng) * tot; acc = 0.0; Zs = m.Z[ne]; Z067s = m.Z067[ne]
            for i in 1:ne
                acc += m.n[i] * (rel ? sigma_mott_nm2_pre(m.Z[i], m.Z067[i], E) : sigma_rutherford_nm2_pre(m.Z[i], m.Z067[i], E))
                if r <= acc; Zs = m.Z[i]; Z067s = m.Z067[i]; break; end
            end
        end
        a = rel ? screen_alpha_mott(Zs, Z067s, E) : screen_alpha_pre(Z067s, E)
        R = rand(rng)
        ct = 1.0 - 2a * R / (1 + a - R)
        ct = clamp(ct, -1.0, 1.0)
        st_ = sqrt(max(0.0, 1 - ct * ct))
        ph = 2pi * rand(rng)
        cp = cos(ph); sp = sin(ph)
        if abs(w) > 0.99999
            u = st_ * cp; v = st_ * sp; w = sign(w) * ct
        else
            sq = sqrt(1 - w * w)
            un = u * ct + st_ * (u * w * cp - v * sp) / sq
            vn = v * ct + st_ * (v * w * cp + u * sp) / sq
            wn = w * ct - st_ * cp * sq
            u = un; v = vn; w = wn
            if rel && (nst & 31) == 0
                invn = 1.0 / sqrt(u * u + v * v + w * w)
                u *= invn; v *= invn; w *= invn
            end
        end
        # zero-thickness guard: if exactly on a boundary moving up/down, stay in the current layer
    end
    T.nsteps += nst
    return nothing
end

struct MCResult
    stack::Stack
    E0::Float64
    n::Int
    T::Tally
    runtime_s::Float64
end

"""
    run_mc(st, E0, n; seed=1, nchunks=64, Ecut=0.05, physics=:legacy) -> MCResult

Point beam at the origin, `n` primaries.  Deterministic for a given (seed, n, threads chunking):
chunk k uses Xoshiro(seed + k).
"""
function run_mc(st::Stack, E0::Float64, n::Int; seed::Int = 1, nchunks::Int = 64, Ecut = 0.05, physics::Symbol = :legacy)
    t0 = time()
    nres = max(1, ceil(Int, st.resist_nm))
    chunks = [Tally(nres) for _ in 1:nchunks]
    per = [n ÷ nchunks + (k <= n % nchunks ? 1 : 0) for k in 1:nchunks]
    Threads.@threads for k in 1:nchunks
        rng = Xoshiro(seed * 1000003 + k)
        Tk = chunks[k]               # (a name not used outside the loop: no shared capture)
        for _ in 1:per[k]
            track!(rng, Tk, st, E0; Ecut = Ecut, physics = physics)
        end
    end
    Tsum = Tally(nres)
    for c in chunks; merge!(Tsum, c); end
    return MCResult(st, E0, n, Tsum, time() - t0)
end

"Backscatter coefficient, BSE energy fraction, absorbed energy fraction."
function bse_stats(r::MCResult)
    T = r.T
    eta = T.nbse / r.n
    etaE = T.ebse / (r.n * r.E0)
    return (eta = eta, etaE = etaE, absorbed = 1 - etaE, mean_bse_keV = T.nbse > 0 ? T.ebse / T.nbse : 0.0)
end

"""
Radial point-spread densities in the resist (keV / nm^2 / electron, averaged over the resist
thickness) for the three origins, at bin centres rc (nm), plus the bin areas.
"""
function radial_psf(r::MCResult)
    e = redges()
    rc = [k == 1 ? 0.5e[2] : sqrt(e[k] * e[k+1]) for k in 1:length(e)-1]
    area = [pi * (e[k+1]^2 - e[k]^2) for k in 1:length(e)-1]
    f(v) = v ./ (area .* r.n)
    return (rc = rc, area = area, edges = e, fwd = f(r.T.fwd), bs_s = f(r.T.bs_s), bs_l = f(r.T.bs_l),
            tot = f(r.T.fwd .+ r.T.bs_s .+ r.T.bs_l))
end
