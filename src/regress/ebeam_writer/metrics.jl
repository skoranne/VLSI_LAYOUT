# metrics.jl - resist threshold, edge placement, CD, PV band and analytic LER on a window.
#
# Edge samples: along every pixel row (vertical edges) and column (horizontal edges) of the target
# coverage T.  The drawn edge position is exact for straight axis-parallel edges: it is recovered
# from the partial-coverage pixel of a clean 0 -> f -> 1 transition.  Samples whose transition
# differs in the +-nc neighbouring rows are corner samples (reported separately).  The printed edge is
# the threshold crossing of the latent image L (linear interpolation between pixel centres) nearest
# the drawn edge, within +-search pixels.  EPE > 0: the printed feature is larger than drawn.

struct EdgeSample
    dir::Int8          # 1 = along x (vertical edge), 2 = along y (horizontal edge)
    line::Int32        # row (dir 1) or column (dir 2) index
    pos::Float64       # drawn edge position along the line, pixel units from 0 (pixel k spans [k-1, k])
    rising::Bool       # feature on the + side
    corner::Bool
    k::Int32           # index of the pixel just inside the feature
end

# drawn transitions along one line of coverage values c (vector), returns (pos, rising, kin)
function line_edges(c::AbstractVector{Float64})
    n = length(c); out = Tuple{Float64,Bool,Int}[]
    k = 1
    while k < n
        a = c[k] >= 0.5; b = c[k+1] >= 0.5
        if a != b
            rising = b
            # find the partial pixel around the 0.5 crossing
            if 0 < c[k] < 1 && (k == 1 || (rising ? c[k-1] <= 1e-9 : c[k-1] >= 1 - 1e-9)) && (rising ? c[k+1] >= 1 - 1e-9 : c[k+1] <= 1e-9)
                f = c[k]
                pos = rising ? k - f : (k - 1) + f
                push!(out, (pos, rising, rising ? k + 1 : k))
            elseif 0 < c[k+1] < 1 && (rising ? c[k] <= 1e-9 : c[k] >= 1 - 1e-9) && (k + 2 > n || (rising ? c[k+2] >= 1 - 1e-9 : c[k+2] <= 1e-9))
                f = c[k+1]
                pos = rising ? (k + 1) - f : k + f
                push!(out, (pos, rising, rising ? k + 1 : k))
            elseif (c[k] <= 1e-9 || c[k] >= 1 - 1e-9) && (c[k+1] <= 1e-9 || c[k+1] >= 1 - 1e-9)
                push!(out, (Float64(k), rising, rising ? k + 1 : k))
            end
        end
        k += 1
    end
    return out
end

"Edge samples of target T inside the inner window [g+1, n-g] (both axes), corner flag with +-nc lines."
function edge_samples(T::AbstractMatrix{Float64}; guard::Int = 0, nc::Int = 3)
    n, m = size(T)
    S = EdgeSample[]
    for dir in 1:2
        L = dir == 1 ? m : n
        lines = [line_edges(dir == 1 ? view(T, :, j) : view(T, i, :)) for (i, j) in ((q, q) for q in 1:L)]
        for q in guard+1:L-guard
            for (pos, ris, kin) in lines[q]
                (guard < pos < (dir == 1 ? n : m) - guard) || continue
                corner = false
                for dq in -nc:nc
                    qq = q + dq
                    (1 <= qq <= L) || (corner = true; break)
                    any(e -> e[2] == ris && abs(e[1] - pos) < 1e-6, lines[qq]) || (corner = true; break)
                end
                push!(S, EdgeSample(dir, q, pos, ris, corner, kin))
            end
        end
    end
    return S
end

"Printed edge position along the sample's line for latent L and threshold th (NaN if none in range)."
function printed_pos(L::AbstractMatrix{Float64}, s::EdgeSample, th::Float64; search::Int = 20)
    v(k) = s.dir == 1 ? L[k, s.line] : L[s.line, k]
    n = s.dir == 1 ? size(L, 1) : size(L, 2)
    best = NaN; bd = Inf
    k0 = clamp(floor(Int, s.pos + 0.5), 1, n - 1)
    for k in max(1, k0 - search):min(n - 1, k0 + search)
        a = v(k) - th; b = v(k + 1) - th
        if (a < 0) != (b < 0) || a == 0
            t = a == b ? 0.0 : a / (a - b)
            x = (k - 0.5) + t          # centres at k - 0.5
            d = abs(x - s.pos)
            d < bd && (bd = d; best = x)
        end
    end
    return best
end

"Signed EPE (nm) of each sample (NaN where no crossing)."
function epe(L, S::Vector{EdgeSample}, th, p; search = 20)
    e = Vector{Float64}(undef, length(S))
    for (i, s) in enumerate(S)
        x = printed_pos(L, s, th; search = search)
        e[i] = isnan(x) ? NaN : (s.rising ? s.pos - x : x - s.pos) * p
    end
    return e
end

"""
CD pairs: consecutive rising/falling edge samples on the same line, both non-corner, drawn width
<= wmax (nm).  Returns the index pairs and drawn widths.
"""
function cd_pairs(S::Vector{EdgeSample}, p; wmax = 3000.0)
    byline = Dict{Tuple{Int8,Int32},Vector{Int}}()
    for (i, s) in enumerate(S)
        push!(get!(byline, (s.dir, s.line), Int[]), i)
    end
    pairs = Tuple{Int,Int,Float64}[]
    for (_, ix) in byline
        sort!(ix, by = i -> S[i].pos)
        for q in 1:length(ix)-1
            a, b = S[ix[q]], S[ix[q+1]]
            if a.rising && !b.rising && !a.corner && !b.corner
                w = (b.pos - a.pos) * p
                w <= wmax && push!(pairs, (ix[q], ix[q+1], w))
            end
        end
    end
    return pairs
end

"Latent-image slope (1/nm) across the edge at the printed position."
function edge_slope(L, s::EdgeSample, x, p)
    n = s.dir == 1 ? size(L, 1) : size(L, 2)
    k = clamp(floor(Int, x + 0.5), 1, n - 1)
    a = s.dir == 1 ? L[k, s.line] : L[s.line, k]
    b = s.dir == 1 ? L[k+1, s.line] : L[s.line, k+1]
    return abs(b - a) / p
end

"""
    window_metrics(L, T, S, th, p; dose_delta=0.05, var=nothing) -> NamedTuple

EPE (edge samples and corner samples), CD error, PV band (threshold th/(1 +- dose_delta), i.e. the
same latent at +-delta dose), edge slope (NILS-like), and the analytic LER 3 sigma_L / slope if the
latent variance map `var` is given.
"""
function window_metrics(L, T, S::Vector{EdgeSample}, th, p; dose_delta = 0.05, var = nothing, search = 20)
    e0 = epe(L, S, th, p; search = search)
    ep = epe(L, S, th / (1 + dose_delta), p; search = search)
    em = epe(L, S, th / (1 - dose_delta), p; search = search)
    edge = [i for i in eachindex(S) if !S[i].corner && !isnan(e0[i])]
    corn = [i for i in eachindex(S) if S[i].corner && !isnan(e0[i])]
    nmiss = count(isnan, e0)
    pvb = [abs(ep[i] - em[i]) for i in edge if !isnan(ep[i]) && !isnan(em[i])]
    pr = cd_pairs(S, p)
    cde = [e0[a] + e0[b] for (a, b, _) in pr if !isnan(e0[a]) && !isnan(e0[b])]
    sl = Float64[]; ler = Float64[]
    for i in edge
        s = S[i]
        x = s.rising ? s.pos - e0[i] / p : s.pos + e0[i] / p
        g = edge_slope(L, s, x, p); push!(sl, g)
        if var !== nothing
            n = s.dir == 1 ? size(L, 1) : size(L, 2)
            k = clamp(floor(Int, x + 0.5), 1, n)
            vv = s.dir == 1 ? var[k, s.line] : var[s.line, k]
            push!(ler, 3sqrt(max(vv, 0.0)) / max(g, 1e-12))
        end
    end
    q(v, f) = isempty(v) ? NaN : f(v)
    rms(v) = sqrt(sum(abs2, v) / length(v))
    return (n_edge = length(edge), n_corner = length(corn), n_miss = nmiss,
            epe_mean = q(e0[edge], v -> sum(v) / length(v)), epe_rms = q(e0[edge], rms), epe_max = q(e0[edge], v -> maximum(abs, v)),
            epe_corner_rms = q(e0[corn], rms), epe_corner_max = q(e0[corn], v -> maximum(abs, v)),
            cd_n = length(cde), cd_mean = q(cde, v -> sum(v) / length(v)), cd_rms = q(cde, rms), cd_max = q(cde, v -> maximum(abs, v)),
            pvb_mean = q(pvb, v -> sum(v) / length(v)), slope_mean = q(sl, v -> sum(v) / length(v)),
            ler3s_mean = q(ler, v -> sum(v) / length(v)), epe = e0)
end
