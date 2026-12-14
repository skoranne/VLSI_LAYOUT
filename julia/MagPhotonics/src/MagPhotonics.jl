"""
    MagPhotonics

Parameterised photonic layout generation (PCells) on all-angle geometry for the
MAGPARSER / VLSI_LAYOUT engine. Geometry is built in Float64 micrometres and snapped once
to the Int64 dbu grid on export; polygons (outer CCW + CW holes) map 1:1 onto the C ABI
in `src/db/pic_api.h` (`to_rings`).
"""
module MagPhotonics

using Libdl
using Printf

include("geometry.jl")
include("paths.jl")
include("xsection.jl")
include("component.jl")
include("pcells/waveguides.jl")
include("pcells/resonators.jl")
include("pcells/couplers.jl")
include("pcells/gratings.jl")
include("gds.jl")
include("capi.jl")
include("klayout.jl")

export Layer, Polygon, IPolygon, Pt, IPt, Transform, area, area2, bbox, snap, keyhole,
    self_intersections, is_simple, min_edge, normalize
export Path, straight!, arc!, euler!, sbend!, param!, waypoint_path, endpose, sample_path,
    path_polygon, closed_path_polygon, adaptive_sample
export Material, Si, SiO2, SiN, Air, StackLayer, LayerStack, SOI220, XSection, strip, rib,
    LAYER_WG, LAYER_SLAB, LAYER_FC, LAYER_DEVREC, LAYER_PORT, slab_neff, stack_neffs, index
export Port, Instance, Component, add_polygon!, add_port!, port, ports, instance, place!,
    connect!, connect_ports!, expose_port!, align_transform, netlist, check_netlist,
    flatten, flat_polygons, validate, cellname
export PCellParams, check, waveguide, path_waveguide,
    StraightParams, straight, BendParams, bend, euler_bend, SBendParams, sbend,
    TaperParams, taper, taper_profile, taper_length_for_angle,
    RingParams, ring, ring_length, racetrack_path, CoupledRingParams, coupled_rings,
    DCParams, directional_coupler, MMIParams, mmi, YBranchParams, ybranch, MZIParams, mzi,
    GratingParams, uniform_grating, grating_coupler, apodized_teeth, grating_period,
    trench_intervals, FocusingGratingParams, focusing_grating
export write_gds, read_gds, write_oasis, load_capi, has_capi, to_rings, Region,
    region_area, region_polygons, region_size, pic_check, pic_xsect, klayout_check

end
