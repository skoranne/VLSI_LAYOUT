# Minimal pure-Julia GDSII stream writer/reader (flat cell, BOUNDARY + TEXT).
# Polygons with holes are written as keyholed BOUNDARYs (GDS has no holes).

function _gds_real8(x::Float64)
    x == 0 && return zeros(UInt8, 8)
    s = x < 0 ? 0x80 : 0x00; x = abs(x)
    e = 64
    while x >= 1;    x /= 16; e += 1; end
    while x < 1 / 16; x *= 16; e -= 1; end
    m = round(UInt64, x * 2.0^56)
    if m >= UInt64(1) << 56
        m >>= 4; e += 1
    end
    b = Vector{UInt8}(undef, 8); b[1] = s | UInt8(e)
    for i in 2:8
        b[i] = UInt8((m >> (8 * (8 - i))) & 0xff)
    end
    b
end
function _gds_from_real8(b)
    s = (b[1] & 0x80) != 0 ? -1.0 : 1.0; e = Int(b[1] & 0x7f) - 64
    m = 0.0
    for i in 2:8
        m = m * 256 + b[i]
    end
    s * m / 2.0^56 * 16.0^e
end

function _rec(io, rtype::UInt8, dtype::UInt8, payload::Vector{UInt8})
    n = length(payload) + 4
    isodd(n) && (push!(payload, 0x00); n += 1)
    n > 65535 && error("GDS record too long")
    write(io, hton(UInt16(n)), rtype, dtype, payload)
end
_i16(v...) = reduce(vcat, [reinterpret(UInt8, [hton(Int16(x))]) for x in v])
_i32(v) = reduce(vcat, [reinterpret(UInt8, [hton(Int32(x))]) for x in v]; init=UInt8[])
_str(s) = (b = Vector{UInt8}(codeunits(s)); isodd(length(b)) && push!(b, 0x00); b)

"""
    write_gds(path, layout; cellname="TOP", dbu=0.001, ports=Port[], port_layer=LAYER_PORT)

Write a flattened, snapped layout (`Dict{Layer,Vector{IPolygon}}`, e.g. from `flatten`) as
a single GDSII cell. Port names become TEXT records on `port_layer`.
"""
function write_gds(path::AbstractString, layout::Dict{Layer,Vector{IPolygon}}; cellname="TOP", dbu=0.001,
                   ports::Vector{Port}=Port[], port_layer::Layer=LAYER_PORT)
    open(path, "w") do io
        _rec(io, 0x00, 0x02, _i16(600))                              # HEADER
        _rec(io, 0x01, 0x02, _i16(2026, 1, 1, 0, 0, 0, 2026, 1, 1, 0, 0, 0)) # BGNLIB
        _rec(io, 0x02, 0x06, _str("MAGPHOTONICS"))                    # LIBNAME
        _rec(io, 0x03, 0x05, vcat(_gds_real8(dbu), _gds_real8(dbu * 1e-6)))  # UNITS
        _rec(io, 0x05, 0x02, _i16(2026, 1, 1, 0, 0, 0, 2026, 1, 1, 0, 0, 0)) # BGNSTR
        _rec(io, 0x06, 0x06, _str(cellname))                          # STRNAME
        for l in sort(collect(keys(layout)))
            for p in layout[l]
                ring = keyhole(p)
                length(ring) > 8190 && error("polygon with $(length(ring)) vertices exceeds the GDS limit (8190)")
                xy = Int64[]
                for q in ring
                    push!(xy, q[1], q[2])
                end
                push!(xy, ring[1][1], ring[1][2])
                any(v -> abs(v) > typemax(Int32), xy) && error("coordinate exceeds int32 range")
                _rec(io, 0x08, 0x00, UInt8[])                         # BOUNDARY
                _rec(io, 0x0d, 0x02, _i16(l.layer))
                _rec(io, 0x0e, 0x02, _i16(l.datatype))
                _rec(io, 0x10, 0x03, _i32(xy))                        # XY
                _rec(io, 0x11, 0x00, UInt8[])                         # ENDEL
            end
        end
        for p in ports
            _rec(io, 0x0c, 0x00, UInt8[])                             # TEXT
            _rec(io, 0x0d, 0x02, _i16(port_layer.layer))
            _rec(io, 0x16, 0x02, _i16(port_layer.datatype))           # TEXTTYPE
            _rec(io, 0x10, 0x03, _i32([snap1(p.x, dbu), snap1(p.y, dbu)]))
            _rec(io, 0x19, 0x06, _str(p.name))                        # STRING
            _rec(io, 0x11, 0x00, UInt8[])
        end
        _rec(io, 0x07, 0x00, UInt8[])                                 # ENDSTR
        _rec(io, 0x04, 0x00, UInt8[])                                 # ENDLIB
    end
    path
end

"Write a component (flattened) to GDS."
write_gds(path::AbstractString, c::Component; dbu=0.001, kw...) =
    write_gds(path, flatten(c; dbu=dbu); cellname=c.name[1:min(end, 32)] |> s -> replace(s, "=" => "", "." => "p"), dbu=dbu, ports=c.ports, kw...)

"""
    read_gds(path) -> (dbu_um, Dict{Layer,Vector{Vector{IPt}}}, texts)

Read back BOUNDARY elements (as closed rings, closing point removed) from a GDS file.
"""
function read_gds(path::AbstractString)
    data = read(path); i = 1
    out = Dict{Layer,Vector{Vector{IPt}}}(); texts = Tuple{String,IPt}[]
    dbu = NaN; layer = 0; dt = 0; xy = IPt[]; inb = false; intext = false; str = ""
    while i + 3 <= length(data)
        n = Int(ntoh(reinterpret(UInt16, data[i:i+1])[1])); rt = data[i+2]
        pl = data[i+4:i+n-1]
        if rt == 0x03
            dbu = _gds_from_real8(pl[1:8])
        elseif rt == 0x08
            inb = true
        elseif rt == 0x0c
            intext = true
        elseif rt == 0x0d
            layer = Int(ntoh(reinterpret(Int16, pl[1:2])[1]))
        elseif rt == 0x0e || rt == 0x16
            dt = Int(ntoh(reinterpret(Int16, pl[1:2])[1]))
        elseif rt == 0x10
            v = ntoh.(reinterpret(Int32, pl))
            xy = [(Int64(v[k]), Int64(v[k+1])) for k in 1:2:length(v)]
        elseif rt == 0x19
            str = String(filter(!=(0x00), pl))
        elseif rt == 0x11
            if inb
                r = xy[end] == xy[1] ? xy[1:end-1] : xy
                push!(get!(out, Layer(layer, dt), Vector{IPt}[]), r)
            elseif intext
                push!(texts, (str, xy[1]))
            end
            inb = false; intext = false
        elseif rt == 0x04
            break
        end
        i += n
    end
    dbu, out, texts
end
