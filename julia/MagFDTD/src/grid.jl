# Yee grid, polygon rasterisation and subpixel-smoothed permittivity.
#
# Units (as in MEEP): lengths in um, c = 1, ε0 = μ0 = 1, frequency f = 1/λ (1/um),
# time in um/c.
#
# Index conventions (1-based), with the grid origin (x0,y0,z0) at the integer point i=j=k=1:
#   Ex[i,j,k] at (i-1/2, j-1,   k-1  )·Δ      Hx[i,j,k] at (i-1,   j-1/2, k-1/2)·Δ
#   Ey[i,j,k] at (i-1,   j-1/2, k-1  )·Δ      Hy[i,j,k] at (i-1/2, j-1,   k-1/2)·Δ
#   Ez[i,j,k] at (i-1,   j-1,   k-1/2)·Δ      Hz[i,j,k] at (i-1/2, j-1/2, k-1  )·Δ
# A 2D simulation is nz = 1 with ∂/∂z = 0 (both polarisations live on the same grid).

"Uniform Yee grid."
struct Grid
    nx::Int
    ny::Int
    nz::Int
    dx::Float64
    x0::Float64
    y0::Float64
    z0::Float64
end
Grid(; nx, ny, nz=1, dx, x0=0.0, y0=0.0, z0=0.0) = Grid(nx, ny, nz, dx, x0, y0, z0)

"Grid covering [xmin,xmax]×[ymin,ymax](×[zmin,zmax]) with spacing dx."
function Grid(xr::Tuple, yr::Tuple, dx::Real; zr=nothing)
    nx = round(Int, (xr[2] - xr[1]) / dx) + 1
    ny = round(Int, (yr[2] - yr[1]) / dx) + 1
    nz = zr === nothing ? 1 : round(Int, (zr[2] - zr[1]) / dx) + 1
    Grid(nx, ny, nz, Float64(dx), Float64(xr[1]), Float64(yr[1]), zr === nothing ? 0.0 : Float64(zr[1]))
end
is2d(g::Grid) = g.nz == 1
ncells(g::Grid) = g.nx * g.ny * g.nz

# component offsets (in cells) relative to the integer point
const OFFS = (Ex=(0.5, 0.0, 0.0), Ey=(0.0, 0.5, 0.0), Ez=(0.0, 0.0, 0.5),
    Hx=(0.0, 0.5, 0.5), Hy=(0.5, 0.0, 0.5), Hz=(0.5, 0.5, 0.0))

xcoord(g::Grid, i, off=0.0) = g.x0 + (i - 1 + off) * g.dx
ycoord(g::Grid, j, off=0.0) = g.y0 + (j - 1 + off) * g.dx
zcoord(g::Grid, k, off=0.0) = g.z0 + (k - 1 + off) * g.dx
"Nearest integer-point index of coordinate x."
xindex(g::Grid, x) = round(Int, (x - g.x0) / g.dx) + 1
yindex(g::Grid, y) = round(Int, (y - g.y0) / g.dx) + 1
zindex(g::Grid, z) = round(Int, (z - g.z0) / g.dx) + 1

# ---------------------------------------------------------------- rasterisation
"""
    paint!(eps, polys, value, xs, ys)

Scanline fill (even-odd over all rings of each polygon, so holes are respected) of
`value` into `eps[ix, iy]` at sample centres `xs` × `ys` (sorted, uniform).
"""
function paint!(eps::AbstractMatrix, polys, value, xs::AbstractVector, ys::AbstractVector; only_over=nothing)
    h = xs[2] - xs[1]; xa = xs[1]
    nxs = length(xs)
    cross = Float64[]
    for p in polys
        rings = vcat([p.outer], p.holes)
        ylo = minimum(minimum(last, r) for r in rings); yhi = maximum(maximum(last, r) for r in rings)
        j0 = max(1, searchsortedfirst(ys, ylo)); j1 = min(length(ys), searchsortedlast(ys, yhi))
        for j in j0:j1
            y = ys[j]; empty!(cross)
            for r in rings
                n = length(r)
                for e in 1:n
                    (xa_, ya_) = r[e]; (xb_, yb_) = r[e == n ? 1 : e + 1]
                    if (ya_ <= y < yb_) || (yb_ <= y < ya_)
                        push!(cross, xa_ + (y - ya_) * (xb_ - xa_) / (yb_ - ya_))
                    end
                end
            end
            sort!(cross)
            for q in 1:2:length(cross)-1
                i0 = max(1, ceil(Int, (cross[q] - xa) / h + 1 - 1e-12))
                i1 = min(nxs, floor(Int, (cross[q+1] - xa) / h + 1 - 1e-12))
                for i in i0:i1
                    (only_over === nothing || eps[i, j] == only_over) && (eps[i, j] = value)
                end
            end
        end
    end
    eps
end

"""
A planar dielectric description: background ε plus a painter's list of
(polygons in the simulation plane (um), ε) applied in order (later wins).
"""
struct Planar
    background::Float64
    layers::Vector{Tuple{Vector,Float64,Union{Nothing,Float64}}}   # (polys, ε, only_over)
end
Planar(bg::Real) = Planar(Float64(bg), Tuple{Vector,Float64,Union{Nothing,Float64}}[])
"Append a painter layer; `only_over` restricts painting to samples whose current ε equals it."
paint_layer!(p::Planar, polys, ε; only_over=nothing) = (push!(p.layers, (collect(polys), Float64(ε), only_over === nothing ? nothing : Float64(only_over))); p)

"Fine (supersampled) ε map of a Planar on the grid's (x,y) plane, plus sample coordinates."
function fine_eps(pl::Planar, g::Grid, s::Int)
    iseven(s) || throw(ArgumentError("supersampling factor must be even"))
    h = g.dx / s
    # covers [x0 - dx, x0 + nx*dx]: windows of integer and half-integer points align
    xs = [g.x0 - g.dx + (q - 0.5) * h for q in 1:s*(g.nx+1)]
    ys = [g.y0 - g.dx + (q - 0.5) * h for q in 1:s*(g.ny+1)]
    E = fill(pl.background, length(xs), length(ys))
    for (polys, v, oo) in pl.layers
        paint!(E, polys, v, xs, ys; only_over=oo)
    end
    E, xs, ys
end

"Box average of fine map F over Δ-windows centred on points with offsets (ox,oy) (cells)."
function box_average(F::AbstractMatrix, g::Grid, s::Int, ox, oy)
    # integral image
    S = zeros(size(F, 1) + 1, size(F, 2) + 1)
    @inbounds for j in 1:size(F, 2), i in 1:size(F, 1)
        S[i+1, j+1] = F[i, j] + S[i, j+1] + S[i+1, j] - S[i, j]
    end
    A = zeros(g.nx, g.ny)
    # point (i + ox) in cells from x0 -> window start sample index (0-based) = (i-1+ox+1-0.5)*s
    @inbounds for j in 1:g.ny, i in 1:g.nx
        a = round(Int, (i - 1 + ox + 0.5) * s); b = a + s
        c = round(Int, (j - 1 + oy + 0.5) * s); d = c + s
        a = clamp(a, 0, size(F, 1)); b = clamp(b, 0, size(F, 1)); c = clamp(c, 0, size(F, 2)); d = clamp(d, 0, size(F, 2))
        A[i, j] = (S[b+1, d+1] - S[a+1, d+1] - S[b+1, c+1] + S[a+1, c+1]) / ((b - a) * (d - c))
    end
    A
end

"""
Kottke-style anisotropic (diagonal) smoothing:
1/ε_ii = n_i² ⟨1/ε⟩ + (1 - n_i²) / ⟨ε⟩ with n the local interface normal (from ∇⟨ε⟩).
`axis` = 1,2,3 picks the diagonal entry. `gradn` = (gx, gy, gz) arrays.
"""
function kottke_inv(avg, avginv, gx, gy, gz, axis)
    out = similar(avg)
    @inbounds for I in eachindex(avg)
        g2 = gx[I]^2 + gy[I]^2 + gz[I]^2
        n2 = g2 == 0 ? 0.0 : (axis == 1 ? gx[I]^2 : axis == 2 ? gy[I]^2 : gz[I]^2) / g2
        out[I] = n2 * avginv[I] + (1 - n2) / avg[I]
    end
    out
end

function _grad2(A)
    gx = similar(A); gy = similar(A)
    nx, ny = size(A, 1), size(A, 2)
    @inbounds for j in 1:ny, i in 1:nx
        gx[i, j] = A[min(i + 1, nx), j] - A[max(i - 1, 1), j]
        gy[i, j] = A[i, min(j + 1, ny)] - A[i, max(j - 1, 1)]
    end
    gx, gy
end

"""
    inv_eps_2d(pl::Planar, g; s=8, smoothing=true) -> (ix, iy, iz)

Inverse-permittivity arrays at the Ex, Ey, Ez positions of a 2D grid (size nx×ny×1).
With `smoothing`, each entry is the Kottke diagonal average over its Yee cell (exact for
the out-of-plane Ez: arithmetic mean; harmonic-weighted by the normal for in-plane E).
"""
function inv_eps_2d(pl::Planar, g::Grid; s::Int=8, smoothing::Bool=true)
    F, _, _ = fine_eps(pl, g, s)
    Finv = 1 ./ F
    res = Array{Float64,3}[]
    for (axis, nm) in ((1, :Ex), (2, :Ey), (3, :Ez))
        o = OFFS[nm]
        if smoothing
            A = box_average(F, g, s, o[1], o[2]); Ai = box_average(Finv, g, s, o[1], o[2])
            gx, gy = _grad2(A)
            iv = kottke_inv(A, Ai, gx, gy, zeros(size(A)), axis)
        else
            # nearest sample (staircase)
            iv = [1 / F[clamp(round(Int, (i - 1 + o[1] + 1) * s), 1, size(F, 1)), clamp(round(Int, (j - 1 + o[2] + 1) * s), 1, size(F, 2))] for i in 1:g.nx, j in 1:g.ny]
        end
        push!(res, reshape(iv, g.nx, g.ny, 1))
    end
    Tuple(res)
end

"""
Vertical stack of planar slabs for 3D: `slabs[k] = (zlo, zhi, planar)` covering the
domain. Sidewalls are vertical, so the cell average factorises exactly as
⟨ε⟩ = Σ_slabs zfrac · ⟨ε_slab⟩_xy.
"""
struct Stacked
    slabs::Vector{Tuple{Float64,Float64,Planar}}
end

function inv_eps_3d(st::Stacked, g::Grid; s::Int=8)
    nx, ny, nz = g.nx, g.ny, g.nz
    res = Array{Float64,3}[]
    # per slab in-plane fine maps
    fines = [(fine_eps(p, g, s)[1]) for (_, _, p) in st.slabs]
    for (axis, nm) in ((1, :Ex), (2, :Ey), (3, :Ez))
        o = OFFS[nm]
        A = zeros(nx, ny, nz); Ai = zeros(nx, ny, nz)
        for (si, (zlo, zhi, _)) in enumerate(st.slabs)
            a2 = box_average(fines[si], g, s, o[1], o[2]); ai2 = box_average(1 ./ fines[si], g, s, o[1], o[2])
            for k in 1:nz
                zc = zcoord(g, k, o[3]); w0 = zc - g.dx / 2; w1 = zc + g.dx / 2
                f = max(0.0, min(w1, zhi) - max(w0, zlo)) / g.dx
                f == 0 && continue
                @views A[:, :, k] .+= f .* a2
                @views Ai[:, :, k] .+= f .* ai2
            end
        end
        gx = similar(A); gy = similar(A); gz = similar(A)
        @inbounds for k in 1:nz, j in 1:ny, i in 1:nx
            gx[i, j, k] = A[min(i + 1, nx), j, k] - A[max(i - 1, 1), j, k]
            gy[i, j, k] = A[i, min(j + 1, ny), k] - A[i, max(j - 1, 1), k]
            gz[i, j, k] = A[i, j, min(k + 1, nz)] - A[i, j, max(k - 1, 1)]
        end
        push!(res, kottke_inv(A, Ai, gx, gy, gz, axis))
    end
    Tuple(res)
end
