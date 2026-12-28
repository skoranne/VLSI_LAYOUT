#!/usr/bin/env julia
# Event counters of the GPU Monte Carlo beyond 2^31 events (needs CUDA.jl and a GPU).
# The events per primary of a long run must be those of a short one.
#   julia test_counters_gpu.jl      exit 0 = pass
include(joinpath(@__DIR__, "ebeam_mc_gpu.jl"))
events(n) = _simulate_gpu_cuda(trues(64, 64), 0.0, 0.0, 64, 64, 1000.0, 1.0e6, n, 50.0, 7)[4]
a = events(200_000); ra = a.nphonon / 200_000
n = ceil(Int, 1.3 * 2.0^32 / ra)          # wraps a 32-bit counter whatever its sign
b = events(n); rb = b.nphonon / n
ok = isapprox(ra, rb; rtol = 0.01) && b.nphonon > 2^32 && isapprox(b.nphoton / b.nphonon, 0.02; rtol = 0.01)
println(ok ? "PASS" : "FAIL", " counters: ", b.nphonon, " events of ", n, " primaries, ", rb, " per primary; short run ", ra)
exit(ok ? 0 : 1)
