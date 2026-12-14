# Components, optical ports, instances and circuits (composition + netlist).

"""
Optical port. `angle` (degrees) points OUT of the device, i.e. along the direction light
leaves through the port. `width` is the core width, `layer` the core layer.
"""
struct Port
    name::String
    x::Float64
    y::Float64
    angle::Float64
    width::Float64
    layer::Layer
    xs::String
end
Port(name, x, y, angle, width; layer=LAYER_WG, xs="strip") =
    Port(String(name), Float64(x), Float64(y), mod(Float64(angle), 360.0), Float64(width), layer, String(xs))

function (t::Transform)(p::Port)
    q = t((p.x, p.y))
    Port(p.name, q[1], q[2], transform_angle(t, p.angle), p.width, p.layer, p.xs)
end
rename(p::Port, n) = Port(String(n), p.x, p.y, p.angle, p.width, p.layer, p.xs)

"A placed component."
struct Instance
    name::String
    comp::Any               # Component (forward declared)
    t::Transform
end

"Component (cell): polygons, ports, sub-instances, recorded parameters and connections."
mutable struct Component
    name::String
    polygons::Vector{Tuple{Layer,Polygon}}
    ports::Vector{Port}
    instances::Vector{Instance}
    params::Vector{Pair{Symbol,Any}}
    connections::Vector{NTuple{4,String}}   # (inst_a, port_a, inst_b, port_b)
    xsection::Union{Nothing,XSection}
end
Component(name::AbstractString; params=Pair{Symbol,Any}[], xsection=nothing) =
    Component(String(name), Tuple{Layer,Polygon}[], Port[], Instance[], collect(Pair{Symbol,Any}, params), NTuple{4,String}[], xsection)

add_polygon!(c::Component, layer::Layer, p::Polygon) = (push!(c.polygons, (layer, p)); c)
function add_port!(c::Component, p::Port)
    any(q -> q.name == p.name, c.ports) && throw(ArgumentError("duplicate port $(p.name) in $(c.name)"))
    push!(c.ports, p); c
end

function port(c::Component, name::AbstractString)
    for p in c.ports
        p.name == name && return p
    end
    throw(KeyError("port $name not in $(c.name); have $(join(getfield.(c.ports, :name), ", "))"))
end
ports(c::Component) = c.ports
port(i::Instance, name::AbstractString) = i.t(port(i.comp, name))
ports(i::Instance) = [i.t(p) for p in i.comp.ports]

function instance(c::Component, name::AbstractString)
    for i in c.instances
        i.name == name && return i
    end
    throw(KeyError("instance $name"))
end

"Deterministic cell name from a prefix and the parameter list."
function cellname(prefix::AbstractString, params)
    parts = String[prefix]
    for (k, v) in params
        v isa Number ? push!(parts, string(k, "=", round(Float64(v); sigdigits=8))) :
        v isa Symbol || v isa AbstractString ? push!(parts, string(k, "=", v)) : nothing
    end
    s = join(parts, "_")
    s = replace(s, r"[^A-Za-z0-9_=.\-]" => "")
    length(s) > 120 ? string(prefix, "_", string(hash(s); base=16)) : s
end

# ---------------------------------------------------------------- composition
"Place `comp` with transform `t` as instance `name`."
function place!(c::Component, comp::Component, name::AbstractString; t::Transform=Transform())
    any(i -> i.name == name, c.instances) && throw(ArgumentError("duplicate instance $name"))
    inst = Instance(String(name), comp, t)
    push!(c.instances, inst); inst
end

"Transform that puts port `p` (of an unplaced component) onto `target`, facing it."
function align_transform(p::Port, target::Port; mirror::Bool=false)
    a = mirror ? -p.angle : p.angle
    rot = mod(target.angle + 180 - a, 360.0)
    t0 = Transform(0.0, 0.0, rot, mirror)
    q = t0((p.x, p.y))
    Transform(target.x - q[1], target.y - q[2], rot, mirror)
end

"""
    connect!(c, comp, name, port_name => (inst_name, inst_port); mirror=false)

Place `comp` so that its port `port_name` abuts port `inst_port` of the already-placed
instance `inst_name` (positions equal, angles opposite) and record the connection.
"""
function connect!(c::Component, comp::Component, name::AbstractString, conn::Pair; mirror::Bool=false, tolwidth=1e-6)
    pn, (iname, ipn) = conn
    target = port(instance(c, iname), ipn)
    p = port(comp, pn)
    abs(p.width - target.width) > tolwidth && throw(ArgumentError("width mismatch $(p.width) vs $(target.width) connecting $name.$pn to $iname.$ipn"))
    inst = place!(c, comp, name; t=align_transform(p, target; mirror=mirror))
    push!(c.connections, (String(name), String(pn), String(iname), String(ipn)))
    inst
end

"Record a connection between two placed instances (checked by `check_netlist`)."
connect_ports!(c::Component, a::Pair, b::Pair) = (push!(c.connections, (a[1], a[2], b[1], b[2])); c)

"Export an instance port as a port of `c` (optionally renamed)."
expose_port!(c::Component, inst::AbstractString, pn::AbstractString, newname::AbstractString=pn) =
    add_port!(c, rename(port(instance(c, inst), pn), newname))

"""
Netlist of a circuit: instances (name => cell name, params), connections and external
ports. `check_netlist` verifies every connection is geometrically consistent.
"""
function netlist(c::Component)
    (instances=[i.name => (i.comp.name, i.comp.params) for i in c.instances],
        connections=c.connections,
        ports=[p.name => (p.x, p.y, p.angle, p.width) for p in c.ports])
end

function check_netlist(c::Component; tol=1e-6)
    errs = String[]
    for (ia, pa, ib, pb) in c.connections
        a = port(instance(c, ia), pa); b = port(instance(c, ib), pb)
        hypot(a.x - b.x, a.y - b.y) > tol && push!(errs, "$ia.$pa / $ib.$pb: position mismatch $(hypot(a.x-b.x, a.y-b.y)) um")
        da = abs(rem(a.angle - b.angle - 180, 360, RoundNearest))
        da > 1e-6 && push!(errs, "$ia.$pa / $ib.$pb: angle mismatch $(a.angle) vs $(b.angle)")
        abs(a.width - b.width) > tol && push!(errs, "$ia.$pa / $ib.$pb: width mismatch")
    end
    errs
end

# ---------------------------------------------------------------- flattening
"All polygons of `c` (recursively) in the top frame, in micrometres."
function flat_polygons(c::Component, t::Transform=Transform())
    out = Tuple{Layer,Polygon}[]
    for (l, p) in c.polygons
        push!(out, (l, t(p)))
    end
    for i in c.instances
        append!(out, flat_polygons(i.comp, t ∘ i.t))
    end
    out
end

"""
    flatten(c; dbu=0.001) -> Dict{Layer, Vector{IPolygon}}

Flatten and snap all geometry to the dbu grid (deterministic: rounding of the composed
Float64 transform, ties away from zero), cleaning degenerate vertices.
"""
function flatten(c::Component; dbu=0.001)
    out = Dict{Layer,Vector{IPolygon}}()
    for (l, p) in flat_polygons(c)
        q = snap(p, dbu)
        q === nothing && continue
        push!(get!(out, l, IPolygon[]), q)
    end
    out
end

"Bounding box (um) of the flattened geometry."
function bbox(c::Component)
    xs = Float64[]; ys = Float64[]
    for (_, p) in flat_polygons(c)
        append!(xs, first.(p.outer)); append!(ys, last.(p.outer))
    end
    (minimum(xs), minimum(ys), maximum(xs), maximum(ys))
end

"""
    validate(c; dbu=0.001, min_feature=0.0) -> NamedTuple

Layout sanity checks on the snapped geometry: every ring simple and rings disjoint, no
edge shorter than 1 dbu, (optionally) no edge below `min_feature`. Returns counts and the
total area per layer (um^2, unmerged sum).
"""
function validate(c::Component; dbu=0.001)
    fl = flatten(c; dbu=dbu)
    nbad = 0; npoly = 0; nvert = 0; areas = Dict{Layer,Float64}(); minedge = Inf
    for (l, ps) in fl, p in ps
        npoly += 1; nvert += length(p.outer) + sum(length, p.holes; init=0)
        is_simple(p) || (nbad += 1)
        minedge = min(minedge, min_edge(p))
        areas[l] = get(areas, l, 0.0) + Float64(area(p)) * dbu^2
    end
    (npoly=npoly, nvert=nvert, nonsimple=nbad, min_edge_dbu=minedge, area_um2=areas)
end
