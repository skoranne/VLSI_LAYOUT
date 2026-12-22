# union_rects.jl - union of (overlapping) axis-aligned rectangles -> disjoint horizontal slabs.
# Part of EbeamWriter (included by layout.jl users; stand-alone CLI at the bottom):
#   julia union_rects.jl in.raw out.rects [strip_um=5]
# in.raw: MBWRAW01 from tools/dump_layer_gdstk.py;  out.rects: MBWRECT1 (layout.jl read_rects).
#
# Method: vertical strips of width `strip`; inside a strip rectangles are clipped, x is
# coordinate-compressed, and a y-sweep keeps a coverage count per x cell; every y interval emits
# the maximal covered x runs, merged with the identical run of the previous interval (so a slab
# grows in y while its x run is unchanged).  Slabs that touch a strip cut on both sides with the
# same y range are glued back into one, so the only remaining cuts are where the union itself
# changes across the cut line.  The result is exact (integer dbu) and disjoint.

function read_raw(path)
    open(path) do io
        String(read(io, 8)) == "MBWRAW01" || error("$path: not MBWRAW01")
        n = read(io, Int64); bb = ntuple(_ -> read(io, Int64), 4); dbu = read(io, Float64)
        A = Vector{Int32}(undef, 4n); read!(io, A)
        A = reshape(A, 4, n)
        return A[1, :], A[2, :], A[3, :], A[4, :], bb, dbu
    end
end

"Union of rectangles inside one strip [sx0, sx1): returns slabs (x0, y0, x1, y1)."
function union_strip(ix::Vector{Int}, X0, Y0, X1, Y1, sx0::Int32, sx1::Int32)
    out = NTuple{4,Int32}[]
    isempty(ix) && return out
    xs = Int32[sx0, sx1]
    for k in ix
        push!(xs, max(X0[k], sx0)); push!(xs, min(X1[k], sx1))
    end
    xs = sort!(unique!(xs))
    nc = length(xs) - 1
    # events: (y, +1/-1, cell range)
    ev = Vector{Tuple{Int32,Int8,Int32,Int32}}()
    for k in ix
        a = searchsortedfirst(xs, max(X0[k], sx0)); b = searchsortedfirst(xs, min(X1[k], sx1)) - 1
        a > b && continue
        push!(ev, (Y0[k], Int8(1), Int32(a), Int32(b))); push!(ev, (Y1[k], Int8(-1), Int32(a), Int32(b)))
    end
    sort!(ev, by = e -> e[1])
    cnt = zeros(Int32, nc)
    open_runs = Dict{Tuple{Int32,Int32},Int32}()     # (x0, x1) -> y start
    q = 1; ne = length(ev)
    while q <= ne
        y = ev[q][1]
        while q <= ne && ev[q][1] == y
            _, s, a, b = ev[q]
            @inbounds for c in a:b; cnt[c] += s; end
            q += 1
        end
        # runs valid for [y, next y)
        runs = Set{Tuple{Int32,Int32}}()
        c = 1
        while c <= nc
            if cnt[c] > 0
                a = c; while c <= nc && cnt[c] > 0; c += 1; end
                push!(runs, (xs[a], xs[c]))
            else
                c += 1
            end
        end
        for (r, ys) in collect(open_runs)
            if !(r in runs)
                push!(out, (r[1], ys, r[2], y)); delete!(open_runs, r)
            end
        end
        for r in runs
            haskey(open_runs, r) || (open_runs[r] = y)
        end
    end
    return out
end

function union_rects(X0, Y0, X1, Y1, bb; strip = 5000)
    xmin = Int64(minimum(X0)); xmax = Int64(maximum(X1))
    ns = cld(xmax - xmin, strip)
    members = [Int[] for _ in 1:ns]
    for k in eachindex(X0)
        a = (X0[k] - xmin) ÷ strip + 1; b = (X1[k] - 1 - xmin) ÷ strip + 1
        for s in a:b; push!(members[s], k); end
    end
    res = Vector{Vector{NTuple{4,Int32}}}(undef, ns)
    Threads.@threads for s in 1:ns
        res[s] = union_strip(members[s], X0, Y0, X1, Y1, Int32(xmin + (s - 1) * strip), Int32(xmin + s * strip))
    end
    # glue across cuts: a slab ending at a cut joins the slab starting there with the same y range
    slabs = NTuple{4,Int32}[]
    pending = Dict{Tuple{Int32,Int32,Int32},NTuple{4,Int32}}()     # (x1 == cut, y0, y1) -> slab
    for s in 1:ns
        cut = Int32(xmin + (s - 1) * strip)
        newpend = Dict{Tuple{Int32,Int32,Int32},NTuple{4,Int32}}()
        for r in res[s]
            if r[1] == cut && haskey(pending, (cut, r[2], r[4]))
                p = pop!(pending, (cut, r[2], r[4]))
                r = (p[1], r[2], r[3], r[4])
            end
            if r[3] == Int32(xmin + s * strip)
                newpend[(r[3], r[2], r[4])] = r
            else
                push!(slabs, r)
            end
        end
        append!(slabs, values(pending))
        pending = newpend
    end
    append!(slabs, values(pending))
    n = length(slabs)
    return [r[1] for r in slabs], [r[2] for r in slabs], [r[3] for r in slabs], [r[4] for r in slabs]
end

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "layout.jl"))
    t0 = time()
    X0, Y0, X1, Y1, bb, dbu = read_raw(ARGS[1])
    strip = length(ARGS) >= 3 ? round(Int, parse(Float64, ARGS[3]) / dbu) : round(Int, 5.0 / dbu)
    a0 = sum(Int64.(X1 .- X0) .* Int64.(Y1 .- Y0))
    u = union_rects(X0, Y0, X1, Y1, bb; strip = strip)
    a1 = sum(Int64.(u[3] .- u[1]) .* Int64.(u[4] .- u[2]))
    write_rects(ARGS[2], u..., bb, dbu)
    println("UNION in=$(length(X0)) rects (area $(a0 * dbu^2) um^2, with overlaps) -> $(length(u[1])) disjoint slabs, union area $(a1 * dbu^2) um^2, density $(a1 / ((bb[3]-bb[1]) * (bb[4]-bb[2]))), t_s=$(round(time() - t0, digits = 1))")
end
