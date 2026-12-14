# Gate-level Verilog -> DEF via JuliaXLS.PhysicalImplementation.parse_gate_netlist
# Run: julia --project=<bsc_julia> src/db/juliaxls_vlog2def.jl <in.v> <tech.json> <out.def>
using JuliaXLS
PI = JuliaXLS.PhysicalImplementation
vpath = ARGS[1]
tech  = ARGS[2]
out   = ARGS[3]
lef = PI.load_tech_lefs(PI.load_tech_spec(tech))
# infer site from LEF rows/sites is hard; use sky130 defaults
site_w = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 0.46
site_h = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 2.72
nl = PI.parse_gate_netlist(vpath, lef; site_w=site_w, site_h=site_h)
open(out, "w") do io
    println(io, "VERSION 5.8 ;")
    println(io, "DIVIDERCHAR \"/\" ;")
    println(io, "BUSBITCHARS \"[]\" ;")
    println(io, "DESIGN $(nl.top) ;")
    println(io, "UNITS DISTANCE MICRONS 1000 ;")
    println(io, "DIEAREA ( 0 0 ) ( 100000 100000 ) ;")
    println(io, "COMPONENTS $(length(nl.cells)) ;")
    for c in nl.cells
        println(io, "   - $(c.name) $(c.master) + PLACED ( 0 0 ) N ;")
    end
    println(io, "END COMPONENTS")
    println(io, "PINS $(length(nl.ports)) ;")
    for p in nl.ports
        dir = uppercase(get(nl.port_dirs, p.name, "INOUT"))
        println(io, "   - $(p.name) + NET $(p.name) + DIRECTION $(dir) + USE SIGNAL ;")
    end
    println(io, "END PINS")
    # nets
    println(io, "NETS $(length(nl.nets)) ;")
    for n in nl.nets
        print(io, "   - $(n.name) ")
        for c in n.connections
            inst = c[1]; pin = c[2]
            print(io, "( $(inst) $(pin) ) ")
        end
        println(io, ";")
    end
    println(io, "END NETS")
    println(io, "END DESIGN")
end
println("JuliaXLS vlog2def: $(vpath) -> $(out) comps=$(length(nl.cells)) ports=$(length(nl.ports)) nets=$(length(nl.nets))")
