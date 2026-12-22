# make_fixture.jl - clip a rectangle file to a window (wafer um, die-local) for the regression fixture.
#   julia make_fixture.jl in.rects out.rects x0_um y0_um w_um h_um
include(joinpath(@__DIR__, "..", "EbeamWriter.jl")); using .EbeamWriter; const EW = EbeamWriter
R = EW.read_rects(ARGS[1])
x0, y0, w, h = parse.(Float64, ARGS[3:6])
d = R.dbu_um
a = R.bbox[1] + round(Int64, x0 / d); b = R.bbox[2] + round(Int64, y0 / d)
c = a + round(Int64, w / d); e = b + round(Int64, h / d)
ks = EW.query(R, a, b, c, e)
X0 = Int32[]; Y0 = Int32[]; X1 = Int32[]; Y1 = Int32[]
for k in ks
    push!(X0, max(R.x0[k], a) - a); push!(Y0, max(R.y0[k], b) - b); push!(X1, min(R.x1[k], c) - a); push!(Y1, min(R.y1[k], e) - b)
end
EW.write_rects(ARGS[2], X0, Y0, X1, Y1, (0, 0, c - a, e - b), d)
println("fixture: $(length(X0)) rectangles, $(w) x $(h) um at ($(x0), $(y0)) um")
