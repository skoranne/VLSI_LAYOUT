# KLayout ground-truth validation (runs `klayout -b` with the Python macro in scripts/).

"Path of the klayout binary (env KLAYOUT, else `klayout` on PATH), or nothing."
function klayout_bin()
    b = get(ENV, "KLAYOUT", "")
    isempty(b) || return b
    s = Sys.which("klayout")
    s === nothing ? nothing : s
end

"""
    klayout_check(file; other=nothing, sliver_dbu=5) -> Dict{Layer,NamedTuple}

Read `file` with KLayout and return, per layer, twice the unmerged area (`raw2`, dbu^2, exact), merged area,
polygon count, number of strange (self-overlapping) polygons, and number of sliver
violations (projection width check below `sliver_dbu`). With `other`, also the per-layer
XOR area against that file (key `:xor`).
"""
function klayout_check(file::AbstractString; other=nothing, sliver_dbu::Integer=5)
    kl = klayout_bin(); kl === nothing && error("klayout not found")
    script = joinpath(@__DIR__, "..", "scripts", "kl_check.py")
    args = [kl, "-b", "-r", script, "-rd", "file=$(abspath(file))", "-rd", "sliver=$sliver_dbu"]
    other === nothing || append!(args, ["-rd", "other=$(abspath(other))"])
    out = read(Cmd(args), String)
    res = Dict{Any,Any}()
    for ln in split(out, '\n')
        if startswith(ln, "LAYER ")
            m = match(r"LAYER (\d+)/(\d+) raw2=(\d+) merged=(\d+) npoly=(\d+) strange=(\d+) sliver=(\d+)", ln)
            l = Layer(parse(Int, m[1]), parse(Int, m[2]))
            res[l] = (raw2=parse(Int128, m[3]), merged=parse(Int128, m[4]), npoly=parse(Int, m[5]),
                strange=parse(Int, m[6]), sliver=parse(Int, m[7]))
        elseif startswith(ln, "XOR ")
            m = match(r"XOR (\d+)/(\d+) (\d+)", ln)
            res[(:xor, Layer(parse(Int, m[1]), parse(Int, m[2])))] = parse(Int128, m[3])
        end
    end
    res
end
