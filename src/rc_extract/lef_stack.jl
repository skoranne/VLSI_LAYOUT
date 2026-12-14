#!/usr/bin/env julia
# Extract BEOL/FEOL layer stack from LEF/tech LEF for RC extraction.
# Usage: julia lef_stack.jl input.lef out.json

function jstr(s::AbstractString)
    t = replace(s, "\\"=>"\\\\", "\""=>"\\\"", "\n"=>"\\n")
    return "\"" * t * "\""
end
jval(x::AbstractString) = jstr(x)
jval(x::Number) = string(x)
jval(x::Bool) = x ? "true" : "false"
jval(x::Nothing) = "null"
function jval(x::AbstractDict)
    ks = collect(keys(x))
    return "{" * join([jstr(string(k))*":"*jval(x[k]) for k in ks], ",") * "}"
end
jval(x::AbstractVector) = "[" * join([jval(v) for v in x], ",") * "]"

function parse_lef_stack(path::String)
    layers = Any[]
    vias = Any[]
    cur = nothing
    curtype = nothing
    for raw in eachline(path)
        line = strip(replace(raw, r"#.*" => ""))
        isempty(line) && continue
        m = match(r"^LAYER\s+(\S+)", line)
        if m !== nothing
            cur = Dict{String,Any}("name"=>m.captures[1])
            curtype = :layer
            push!(layers, cur)
            continue
        end
        m = match(r"^VIA\s+(\S+)", line)
        if m !== nothing
            cur = Dict{String,Any}("name"=>m.captures[1])
            curtype = :via
            push!(vias, cur)
            continue
        end
        if occursin(r"^END\s+", line)
            cur = nothing; curtype = nothing; continue
        end
        cur === nothing && continue
        if curtype == :layer
            for (re,key,parsefn) in [
                (r"^TYPE\s+(\S+)\s*;", "type", identity),
                (r"^THICKNESS\s+([0-9.eE+\-]+)", "thickness_um", x->parse(Float64,x)),
                (r"^RESISTANCE\s+RPERSQ\s+([0-9.eE+\-]+)", "rpersq_ohm", x->parse(Float64,x)),
                (r"^CAPACITANCE\s+CPERSQDIST\s+([0-9.eE+\-]+)", "cpersqdist_pf_um2", x->parse(Float64,x)),
                (r"^EDGECAPACITANCE\s+([0-9.eE+\-]+)", "edgecap_pf_um", x->parse(Float64,x)),
                (r"^MINWIDTH\s+([0-9.eE+\-]+)", "minwidth_um", x->parse(Float64,x)),
                (r"^WIDTH\s+([0-9.eE+\-]+)", "width_um", x->parse(Float64,x)),
                (r"^SPACING\s+([0-9.eE+\-]+)", "spacing_um", x->parse(Float64,x)),
                (r"^DIRECTION\s+(\S+)\s*;", "direction", identity),
            ]
                mm = match(re, line)
                if mm !== nothing
                    if key == "spacing_um" && haskey(cur,key); continue; end
                    if key == "width_um" && haskey(cur,key); continue; end
                    cur[key] = parsefn(mm.captures[1])
                end
            end
        elseif curtype == :via
            mm = match(r"^RESISTANCE\s+([0-9.eE+\-]+)", line)
            if mm !== nothing; cur["resistance_ohm"] = parse(Float64, mm.captures[1]); end
        end
    end
    beol = [l for l in layers if get(l,"type","") in ("ROUTING","CUT","MASTERSLICE") || haskey(l,"thickness_um")]
    return Dict("source"=>path, "layers"=>layers, "vias"=>vias, "beol_stack"=>beol)
end

function main()
    length(ARGS) >= 2 || error("usage: lef_stack.jl input.lef out.json")
    inp = ARGS[1]; out = ARGS[2]
    d = parse_lef_stack(inp)
    open(out, "w") do io; write(io, jval(d)); end
    println("lef_stack: $(inp) -> $(out) layers=$(length(d["layers"])) vias=$(length(d["vias"])) beol=$(length(d["beol_stack"]))")
end

main()
