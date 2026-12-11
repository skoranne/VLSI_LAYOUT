"""
    MagFDTD

Native Yee FDTD (2D, 2.5D effective-index, 3D) on KernelAbstractions (CUDA or CPU),
with CPML, Kottke subpixel smoothing, eigenmode sources, DFT mode/flux monitors, and a
MEEP connector that runs the same `SimSpec` for validation. Geometry comes from
MagPhotonics PCells and layer stacks.
"""
module MagFDTD

using LinearAlgebra
using Printf
using KernelAbstractions

include("grid.jl")
include("modes.jl")
include("fdtd.jl")
include("structures.jl")
include("spec.jl")
include("meep.jl")
include("analysis.jl")

export Grid, Planar, Stacked, paint_layer!, inv_eps_2d, inv_eps_3d, is2d, xindex, yindex
export Mode, mode_1d, mode_2d, group_index
export Simulation, GaussianPulse, add_mode_source!, add_monitor!, step!, run!, flux, mode_coefficients,
    solve_mode, simtime
export planar_eim, planar_xz, stacked_3d, cut_intervals
export SimSpec, SimResult, run_fdtd, freqs, gaussian_overlap, mcells_per_s
export meep_script, run_meep, has_meep, meep_python
export find_dips, fsr, transmission, add_probe!, probe_series, harminv, merge_doublets, neff_propagation

end
