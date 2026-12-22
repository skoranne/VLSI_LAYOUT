# layout.jl - merged met1 rectangles, spatial index, exact-coverage rasters and density maps.
#
# Input: the MBWRECT1 file written by tools/extract_met1.rb (KLayout: flatten, merge, decompose into
# horizontal slabs), wafer-level database units.  Everything downstream works in MASK-level nm
# (wafer nm x plate scale, 4x).  Rectangles are disjoint after the merge, so coverage = sum of
# exact overlap areas (clamped to 1 only against rounding).

struct Rects
    x0::Vector{Int32}; y0::Vector{Int32}; x1::Vector{Int32}; y1::Vector{Int32}   # wafer dbu
    bbox::NTuple{4,Int64}         # die bbox (dbu, from the top cell)
    dbu_um::Float64
    # bucket index (CSR) on a square grid of `bs` dbu
    bs::Int64
    nbx::Int
    nby::Int
    start::Vector{Int32}
    idx::Vector{Int32}
end

function read_rects(path::AbstractString; bucket_um = 5.0)
    open(path) do io
        String(read(io, 8)) == "MBWRECT1" || error("$path: not an MBWRECT1 file")
        n = read(io, Int64); bb = (read(io, Int64), read(io, Int64), read(io, Int64), read(io, Int64))
        dbu = read(io, Float64)
        raw = Vector{Int32}(undef, 4n); read!(io, raw)
        R = reshape(raw, 4, n)
        return make_rects(R[1, :], R[2, :], R[3, :], R[4, :], bb, dbu; bucket_um = bucket_um)
    end
end

function write_rects(path::AbstractString, x0, y0, x1, y1, bb, dbu)
    open(path, "w") do io
        write(io, "MBWRECT1"); write(io, Int64(length(x0)))
        for v in bb; write(io, Int64(v)); end
        write(io, Float64(dbu))
        A = Matrix{Int32}(undef, 4, length(x0))
        A[1, :] .= x0; A[2, :] .= y0; A[3, :] .= x1; A[4, :] .= y1
        write(io, A)
    end
end

function make_rects(x0, y0, x1, y1, bb, dbu; bucket_um = 5.0)
    bs = max(1, round(Int64, bucket_um / dbu))
    nbx = max(1, cld(bb[3] - bb[1], bs)); nby = max(1, cld(bb[4] - bb[2], bs))
    nb = nbx * nby
    cnt = zeros(Int32, nb + 1)
    bk(x, y) = clamp((x - bb[1]) ÷ bs, 0, nbx - 1) + 1, clamp((y - bb[2]) ÷ bs, 0, nby - 1) + 1
    # a rectangle is listed in every bucket it overlaps
    for k in eachindex(x0)
        i0, j0 = bk(x0[k], y0[k]); i1, j1 = bk(x1[k] - 1, y1[k] - 1)
        for j in j0:j1, i in i0:i1
            cnt[(j-1)*nbx+i+1] += 1
        end
    end
    start = cumsum(cnt) .+ 1
    start = Int32.(start)
    fill_ = copy(start)
    idx = Vector{Int32}(undef, start[end] - 1)
    for k in eachindex(x0)
        i0, j0 = bk(x0[k], y0[k]); i1, j1 = bk(x1[k] - 1, y1[k] - 1)
        for j in j0:j1, i in i0:i1
            b = (j - 1) * nbx + i
            idx[fill_[b]] = k; fill_[b] += 1
        end
    end
    return Rects(Vector{Int32}(x0), Vector{Int32}(y0), Vector{Int32}(x1), Vector{Int32}(y1), bb, dbu, bs, nbx, nby, start, idx)
end

"Indices of rectangles intersecting the dbu window [wx0, wx1) x [wy0, wy1) (no duplicates)."
function query(R::Rects, wx0::Int64, wy0::Int64, wx1::Int64, wy1::Int64)
    bb = R.bbox
    i0 = clamp((wx0 - bb[1]) ÷ R.bs, 0, R.nbx - 1) + 1; i1 = clamp((wx1 - 1 - bb[1]) ÷ R.bs, 0, R.nbx - 1) + 1
    j0 = clamp((wy0 - bb[2]) ÷ R.bs, 0, R.nby - 1) + 1; j1 = clamp((wy1 - 1 - bb[2]) ÷ R.bs, 0, R.nby - 1) + 1
    (wx1 <= bb[1] || wy1 <= bb[2] || wx0 >= bb[3] || wy0 >= bb[4]) && return Int32[]
    out = Int32[]
    seen = Set{Int32}()
    for j in j0:j1, i in i0:i1
        b = (j - 1) * R.nbx + i
        for q in R.start[b]:R.start[b+1]-1
            k = R.idx[q]
            (R.x1[k] > wx0 && R.x0[k] < wx1 && R.y1[k] > wy0 && R.y0[k] < wy1) || continue
            k in seen && continue
            push!(seen, k); push!(out, k)
        end
    end
    return out
end

"""
    coverage(R, ox_nm, oy_nm, nx, ny, p_nm; scale=4) -> Matrix{Float64}

Exact area coverage of the mask-level window with lower-left corner (ox, oy) (mask nm, measured
from the die bbox lower-left), nx x ny pixels of p nm.  Separable overlap: each rectangle adds
(x-overlap)(y-overlap)/p^2 to every pixel it touches.
"""
function coverage(R::Rects, ox::Float64, oy::Float64, nx::Int, ny::Int, p::Float64; scale::Float64 = 4.0)
    A = zeros(nx, ny)
    f = R.dbu_um * 1000 * scale            # mask nm per dbu
    wx0 = R.bbox[1] + floor(Int64, ox / f); wy0 = R.bbox[2] + floor(Int64, oy / f)
    wx1 = R.bbox[1] + ceil(Int64, (ox + nx * p) / f); wy1 = R.bbox[2] + ceil(Int64, (oy + ny * p) / f)
    for k in query(R, wx0, wy0, wx1, wy1)
        add_rect!(A, (R.x0[k] - R.bbox[1]) * f - ox, (R.y0[k] - R.bbox[2]) * f - oy,
                  (R.x1[k] - R.bbox[1]) * f - ox, (R.y1[k] - R.bbox[2]) * f - oy, p)
    end
    @inbounds for i in eachindex(A); A[i] = min(A[i], 1.0); end
    return A
end

"Add the exact coverage of rectangle [a,b) x [c,d) (window nm) to A (pixel p)."
function add_rect!(A::AbstractMatrix{Float64}, a, c, b, d, p)
    nx, ny = size(A)
    i0 = max(1, floor(Int, a / p) + 1); i1 = min(nx, ceil(Int, b / p))
    j0 = max(1, floor(Int, c / p) + 1); j1 = min(ny, ceil(Int, d / p))
    (i0 > i1 || j0 > j1) && return A
    @inbounds for j in j0:j1
        oy = (min(d, j * p) - max(c, (j - 1) * p)) / p
        oy <= 0 && continue
        for i in i0:i1
            ox = (min(b, i * p) - max(a, (i - 1) * p)) / p
            ox > 0 && (A[i, j] += ox * oy)
        end
    end
    return A
end

"""
Die-level maps on a b_nm (mask) grid: area density, vertical edge length (nm of x-transitions,
i.e. row-run starts x p), and rectangle count (by centre).  Threaded over rows of buckets.
"""
function die_maps(R::Rects, b_nm::Float64; scale::Float64 = 4.0)
    f = R.dbu_um * 1000 * scale
    W = (R.bbox[3] - R.bbox[1]) * f; H = (R.bbox[4] - R.bbox[2]) * f
    nx = ceil(Int, W / b_nm); ny = ceil(Int, H / b_nm)
    nt = Threads.nthreads()
    dens = [zeros(Float32, nx, ny) for _ in 1:nt]
    vedge = [zeros(Float32, nx, ny) for _ in 1:nt]
    cnt = [zeros(Int32, nx, ny) for _ in 1:nt]
    n = length(R.x0)
    chunks = collect(Iterators.partition(1:n, cld(n, nt)))      # one chunk (and one set of maps) per task
    Threads.@threads for t in eachindex(chunks)
        ch = chunks[t]
        D = dens[t]; V = vedge[t]; C = cnt[t]
        for k in ch
            a = (R.x0[k] - R.bbox[1]) * f; b = (R.x1[k] - R.bbox[1]) * f
            c = (R.y0[k] - R.bbox[2]) * f; d = (R.y1[k] - R.bbox[2]) * f
            i0 = max(1, floor(Int, a / b_nm) + 1); i1 = min(nx, ceil(Int, b / b_nm))
            j0 = max(1, floor(Int, c / b_nm) + 1); j1 = min(ny, ceil(Int, d / b_nm))
            for j in j0:j1
                oy = min(d, j * b_nm) - max(c, (j - 1) * b_nm)
                oy <= 0 && continue
                for i in i0:i1
                    ox = min(b, i * b_nm) - max(a, (i - 1) * b_nm)
                    ox > 0 && (D[i, j] += ox * oy / b_nm^2)
                end
                # left and right edges of the slab are true vertical boundaries of the merged shape
                ia = clamp(floor(Int, a / b_nm) + 1, 1, nx); ib = clamp(floor(Int, (b - 1e-6) / b_nm) + 1, 1, nx)
                V[ia, j] += oy; V[ib, j] += oy
            end
            ic = clamp(floor(Int, 0.5(a + b) / b_nm) + 1, 1, nx); jc = clamp(floor(Int, 0.5(c + d) / b_nm) + 1, 1, ny)
            C[ic, jc] += 1
        end
    end
    return (dens = sum(dens), vedge = sum(vedge), count = sum(cnt), b_nm = b_nm, W_nm = W, H_nm = H)
end

"Sum-pool a matrix by integer factor f (partial blocks at the end)."
function pool_sum(A::AbstractMatrix, f::Int)
    n, m = size(A); C = zeros(Float64, cld(n, f), cld(m, f))
    @inbounds for j in 1:m, i in 1:n
        C[(i-1)÷f+1, (j-1)÷f+1] += A[i, j]
    end
    return C
end

"""
    plate_maps(dm, dies_mm, plate_mm, bin_f) -> (dens, vedge, count, bin_nm)

Place die maps (fine bin dm.b_nm) at die lower-left corners `dies_mm` (mask mm) on a plate grid of
bin = bin_f x dm.b_nm; die offsets are rounded to the fine bin.  Returns plate-level maps
(density = mean coverage of each plate bin; vedge in nm; count).
"""
function plate_maps(dm, dies_mm, plate_mm::Float64, bin_f::Int)
    b = dm.b_nm
    nf = ceil(Int, plate_mm * 1e6 / b)            # plate in fine bins
    np_ = cld(nf, bin_f)
    D = zeros(np_, np_); V = zeros(np_, np_); C = zeros(np_, np_)
    nx, ny = size(dm.dens)
    for (x, y) in dies_mm
        ox = round(Int, x * 1e6 / b); oy = round(Int, y * 1e6 / b)
        @inbounds for j in 1:ny
            pj = (oy + j - 1) ÷ bin_f + 1
            (1 <= pj <= np_) || continue
            for i in 1:nx
                pi_ = (ox + i - 1) ÷ bin_f + 1
                (1 <= pi_ <= np_) || continue
                D[pi_, pj] += dm.dens[i, j]; V[pi_, pj] += dm.vedge[i, j]; C[pi_, pj] += dm.count[i, j]
            end
        end
    end
    return (dens = D ./ bin_f^2, vedge = V, count = C, bin_nm = b * bin_f)
end

"Gaussian blur of a map with sigma in bins via FFT (zero padding)."
function map_blur(A::AbstractMatrix{Float64}, sigma_bins::Float64)
    r = ceil(Int, 4sigma_bins)
    k = [exp(-(i^2 + j^2) / (2sigma_bins^2)) for i in -r:r, j in -r:r]
    k ./= sum(k)
    return conv2(A, k)
end
