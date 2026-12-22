# EbeamWriter.jl - virtual multi-column multibeam e-beam mask writer (hypothetical machine).
# See README.md.  Core module: FFTW + stdlib only (Flux lives in surrogate.jl, plots in plots.jl).
module EbeamWriter
using Random, Statistics, Printf, LinearAlgebra
include("mc.jl")
include("psf.jl")
include("layout.jl")
include("union_rects.jl")
include("machine.jl")
include("metrics.jl")
include("pec.jl")
include("noise.jl")
include("thermal.jl")
include("sensor.jl")
end
