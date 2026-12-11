# Raw FDTD throughput (Yee cell updates / s) for 2D and 3D grids, GPU and CPU backends.
using MagFDTD, KernelAbstractions, CUDA, Printf
function bench(g, be; nsteps=500)
    inv = (ones(g.nx, g.ny, g.nz) ./ 2.1, ones(g.nx, g.ny, g.nz) ./ 2.1, ones(g.nx, g.ny, g.nz) ./ 2.1)
    sim = Simulation(g, inv; backend=be, npml=10)
    add_mode_source!(sim, MagFDTD.xcoord(g, 20), 0.65, 0.1; pol=:TM)
    step!(sim, 20)                                   # compile + warm up
    t = @elapsed step!(sim, nsteps)
    MagFDTD.ncells(g) * nsteps / t / 1e6
end
which = split(get(ENV, "WHICH", "gpu,cpu"), ",")
cases = [("2D 2000x2000", MagFDTD.Grid(nx=2000, ny=2000, nz=1, dx=0.02)),
         ("3D 200x200x200", MagFDTD.Grid(nx=200, ny=200, nz=200, dx=0.04)),
         ("3D 400x300x150", MagFDTD.Grid(nx=400, ny=300, nz=150, dx=0.04))]
for (nm, g) in cases
    for b in which
        be = b == "gpu" ? CUDABackend() : CPU()
        v = bench(g, be; nsteps=b == "gpu" ? 1000 : 100)
        @printf("%-16s %-4s %8.1f Mcell/s  (%d threads)\n", nm, b, v, Threads.nthreads())
    end
end
