# ccall bindings to the MAGPARSER in-process C ABI (src/db/pic_api.h).
# libmagpic.so (src/) exports mpr_* region ops + pic_* + ldb_ow_*; liblayoutdb.so (src/db)
# exports pic_* and ldb_ow_*. Everything degrades gracefully when a symbol is missing.

const _LIB = Ref{Ptr{Cvoid}}(C_NULL)
const _LIBPATH = Ref{String}("")

"Candidate library paths (env MAGPIC_LIB first, then the repo build outputs)."
function _lib_candidates()
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    c = String[]
    haskey(ENV, "MAGPIC_LIB") && push!(c, ENV["MAGPIC_LIB"])
    push!(c, joinpath(root, "src", "libmagpic.so"), joinpath(root, "src", "db", "liblayoutdb.so"))
    c
end

"Open the first available MAGPARSER C library; returns its path or nothing."
function load_capi(; force::Bool=false)
    (!force && _LIB[] != C_NULL) && return _LIBPATH[]
    for p in _lib_candidates()
        isfile(p) || continue
        h = Libdl.dlopen(p, Libdl.RTLD_LAZY | Libdl.RTLD_GLOBAL; throw_error=false)
        h === nothing && continue
        _LIB[] = h; _LIBPATH[] = p
        return p
    end
    nothing
end

"Pointer to a C symbol, or C_NULL if the library/symbol is unavailable."
function capi_sym(name::Symbol)
    load_capi() === nothing && return C_NULL
    s = Libdl.dlsym(_LIB[], name; throw_error=false)
    s === nothing ? C_NULL : s
end
has_capi(name::Symbol) = capi_sym(name) != C_NULL

"""
Flatten polygons to the C ring layout: nr, off (0-based, nr+1), x, y (Int64 dbu).
Outer CCW then holes CW per polygon, exactly what mpr_from_rings / pic_* consume.
"""
function to_rings(ps::AbstractVector{IPolygon})
    off = Int64[0]; x = Int64[]; y = Int64[]
    for p in ps, r in (p.outer, p.holes...)
        for q in r
            push!(x, q[1]); push!(y, q[2])
        end
        push!(off, length(x))
    end
    (Int64(length(off) - 1), off, x, y)
end

# ---------------------------------------------------------------- region handles (mpr_*)
mutable struct Region
    h::Ptr{Cvoid}
    function Region(h::Ptr{Cvoid})
        h == C_NULL && error("C API returned a null region")
        r = new(h)
        finalizer(r) do r
            f = capi_sym(:mpr_free)
            (r.h != C_NULL && f != C_NULL) && ccall(f, Cvoid, (Ptr{Cvoid},), r.h)
            r.h = C_NULL
        end
    end
end

function Region(ps::AbstractVector{IPolygon})
    f = capi_sym(:mpr_from_rings); f == C_NULL && error("mpr_from_rings not available (build src/libmagpic.so)")
    nr, off, x, y = to_rings(ps); st = Ref{Int64}(0)
    h = ccall(f, Ptr{Cvoid}, (Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Ref{Int64}), nr, off, x, y, st)
    st[] != 0 && error("mpr_from_rings status $(st[])")
    Region(h)
end

const _BOOLOP = Dict(:or => Int32(1), :and => Int32(2), :not => Int32(3), :xor => Int32(4))
function region_bool(op::Symbol, a::Region, b::Region)
    f = capi_sym(:mpr_bool); st = Ref{Int64}(0)
    h = ccall(f, Ptr{Cvoid}, (Int32, Ptr{Cvoid}, Ptr{Cvoid}, Ref{Int64}), _BOOLOP[op], a.h, b.h, st)
    st[] != 0 && error("mpr_bool status $(st[])")
    Region(h)
end
Base.:|(a::Region, b::Region) = region_bool(:or, a, b)
Base.:&(a::Region, b::Region) = region_bool(:and, a, b)
Base.:-(a::Region, b::Region) = region_bool(:not, a, b)
Base.xor(a::Region, b::Region) = region_bool(:xor, a, b)

"Grow (d>0) / shrink (d<0) by d dbu; mode 0..5 KLayout modes, 6 round with nseg segments."
function region_size(a::Region, d::Integer; mode::Integer=2, nseg::Integer=64)
    f = capi_sym(:mpr_size); st = Ref{Int64}(0)
    h = ccall(f, Ptr{Cvoid}, (Ptr{Cvoid}, Int64, Int32, Int32, Ref{Int64}), a.h, d, mode, nseg, st)
    st[] != 0 && error("mpr_size status $(st[])")
    Region(h)
end

"Exact area of a region in dbu^2."
region_area(a::Region) = ccall(capi_sym(:mpr_area2), Int64, (Ptr{Cvoid},), a.h) // 2

"Polygons of a region (outer CCW then CW holes)."
function region_polygons(a::Region)
    nring = Ref{Int64}(0); nvert = Ref{Int64}(0)
    np = ccall(capi_sym(:mpr_count), Int64, (Ptr{Cvoid}, Ref{Int64}, Ref{Int64}), a.h, nring, nvert)
    po = zeros(Int64, np + 1); ro = zeros(Int64, nring[] + 1); x = zeros(Int64, nvert[]); y = zeros(Int64, nvert[])
    ccall(capi_sym(:mpr_get), Cvoid, (Ptr{Cvoid}, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}), a.h, po, ro, x, y)
    out = IPolygon[]
    for k in 1:np
        rings = [[(x[j], y[j]) for j in ro[r]+1:ro[r+1]] for r in po[k]+1:po[k+1]]
        push!(out, IPolygon(rings[1], rings[2:end]))
    end
    out
end

# ---------------------------------------------------------------- checks / cross-section (pic_*)
"""
    pic_check(kind, A, B, limit_dbu; cap=1024) -> (nviol, dmin)

Width (kind 0, B ignored), space (1) or separation (2) check, KLayout conventions.
"""
function pic_check(kind::Integer, A::Vector{IPolygon}, B::Vector{IPolygon}, limit; cap::Integer=1024)
    f = capi_sym(:pic_check); f == C_NULL && error("pic_check not available")
    na, oa, xa, ya = to_rings(A); nb, ob, xb, yb = to_rings(B)
    pairs = zeros(8cap); dist = zeros(cap); dmin = Ref{Float64}(Inf)
    n = ccall(f, Int64, (Int32, Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64},
            Float64, Int64, Ptr{Float64}, Ptr{Float64}, Ref{Float64}),
        kind, na, oa, xa, ya, nb, ob, xb, yb, Float64(limit), cap, pairs, dist, dmin)
    (n, dmin[])
end

"Intervals (dbu from p0) of the cut p0->p1 inside the polygons (pic_xsect)."
function pic_xsect(A::Vector{IPolygon}, p0, p1; cap::Integer=256)
    f = capi_sym(:pic_xsect); f == C_NULL && error("pic_xsect not available")
    n, o, x, y = to_rings(A); s0 = zeros(cap); s1 = zeros(cap)
    k = ccall(f, Int64, (Int64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, Float64, Float64, Float64, Float64, Int64, Ptr{Float64}, Ptr{Float64}),
        n, o, x, y, p0[1], p0[1+1], p1[1], p1[2], cap, s0, s1)
    [(s0[i], s1[i]) for i in 1:k]
end

# ---------------------------------------------------------------- OASIS output (ldb_ow_*)
"""
    write_oasis(path, layout; cellname="TOP", dbu=0.001) -> path

Write through the repo's C++ OASIS writer (ldb_ow_*). With `exact=true` and libmagpic.so
available, each layer is merged into an all-angle region and written exactly with mpr_write
(holes kept, trapezoid records); otherwise polygons are written one by one (keyholed).
"""
function write_oasis(path::AbstractString, layout::Dict{Layer,Vector{IPolygon}}; cellname="TOP", dbu=0.001, exact::Bool=true)
    fo = capi_sym(:ldb_ow_open); fo == C_NULL && error("ldb_ow_open not available (build src/db/liblayoutdb.so)")
    ow = ccall(fo, Ptr{Cvoid}, (Cstring, Float64), path, 1 / dbu)
    ow == C_NULL && error("ldb_ow_open failed for $path")
    ccall(capi_sym(:ldb_ow_begin_cell), Cvoid, (Ptr{Cvoid}, Cstring), ow, cellname)
    fpoly = capi_sym(:ldb_ow_polygon); fmw = capi_sym(:mpr_write)
    for l in sort(collect(keys(layout)))
        if exact && fmw != C_NULL
            # exact region (merged, holes kept) through the all-angle engine
            r = Region(layout[l])
            rc = ccall(fmw, Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Int32, Int32), ow, r.h, l.layer, l.datatype)
            rc != 0 && error("mpr_write returned $rc")
            continue
        end
        for p in layout[l]
            ring = keyhole(p)
            xs = first.(ring); ys = last.(ring)
            ccall(fpoly, Cvoid, (Ptr{Cvoid}, Cint, Cint, Cint, Ptr{Int64}, Ptr{Int64}), ow, l.layer, l.datatype, length(ring), xs, ys)
        end
    end
    ccall(capi_sym(:ldb_ow_end_cell), Cvoid, (Ptr{Cvoid},), ow)
    rc = ccall(capi_sym(:ldb_ow_close), Cint, (Ptr{Cvoid}, Ptr{Int64}), ow, C_NULL)
    rc != 0 && error("ldb_ow_close returned $rc")
    path
end
write_oasis(path::AbstractString, c::Component; dbu=0.001, exact::Bool=true) =
    write_oasis(path, flatten(c; dbu=dbu); cellname=replace(c.name, "=" => "", "." => "p"), dbu=dbu, exact=exact)
