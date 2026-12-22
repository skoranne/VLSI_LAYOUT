# machine.jl - parameterised (hypothetical) multi-column multibeam mask writer.
#
# The machine is NOT a real product.  Two presets carry public order-of-magnitude numbers of the
# MAPPER (5 keV, massively parallel) and IMS/NuFlare MBMW (50 keV) classes; every other number
# is an assumption stated in README.md ("Assumed numbers").
#
# Geometry: N columns on a hexagonal lattice (pitch P, rows offset by P/2, row spacing P*sqrt(3)/2).
# The plate moves under all columns at once, so every column scans the same relative trajectory;
# column c owns the brick cell [cx-P/2, cx+P/2) x [cy-P*sqrt(3)/4, cy+P*sqrt(3)/4), which tiles the
# plane exactly once (same lattice and cell area as the hexagonal Voronoi cell).  A column writes
# stripes (height = its beam-array field W) inside its cell, frame by frame (frame = W x W).

Base.@kwdef struct Machine
    name::String
    energy_keV::Float64
    ncol_target::Int = 16               # desired number of columns (pitch is derived from it)
    beams::Int                          # independently blanked beams per column
    beamlets_per_beam::Int = 1          # beamlets switched together (MAPPER-like grouping)
    beam_array::Tuple{Int,Int}          # beam array (nx, ny) inside the column field
    beam_pitch_nm::Float64              # beam pitch at the plate
    spot_fwhm_nm::Float64
    i_beamlet_nA::Float64               # per beamlet
    i_col_max_uA::Float64               # column current limit (Coulomb interaction / source)
    dose_uC_cm2::Float64                # nominal dose to size
    pixel_nm::Float64                   # data pixel (address grid of the bitmap)
    dac_bits::Int                       # gray bits per pixel per pass
    passes::Int                         # writing passes (offset stripes)
    data_rate_Gbps::Float64             # per column, blanking-aperture-array input
    stage_vmax_mm_s::Float64
    stage_turn_s::Float64 = 0.5         # stripe turnaround
    deflect_stroke_um::Float64          # beam deflection stroke
    deflect_freq_MHz::Float64
    scan::Symbol                        # :stripe (continuous stage, array field) or :deflect
    field_um::Float64                   # column writing field W (stripe height = frame size)
    resist_nm::Float64
    acid_sigma_nm::Float64              # CAR acid diffusion blur
    pec_headroom::Float64 = 1.6         # max correction dose / nominal (sets the gray range)
    sigma_stage_nm::Float64 = 0.3       # per pass, 1 sigma
    sigma_deflect_nm::Float64 = 0.2     # per pass, 1 sigma
    beamlet_nonuni::Float64 = 0.02      # 1-sigma relative beamlet current spread
    fog_eta::Float64                    # column fog (re-backscatter) energy ratio
    fog_sigma_mm::Float64
end

"Total column current with every beam on (uA), capped by the column limit."
col_current_uA(m::Machine) = min(m.beams * m.beamlets_per_beam * m.i_beamlet_nA * 1e-3, m.i_col_max_uA)
beam_current_nA(m::Machine) = col_current_uA(m) * 1e3 / m.beams
spot_sigma_nm(m::Machine) = m.spot_fwhm_nm / (2sqrt(2log(2)))

"MBMW-class 50 keV mask writer (512 x 512 = 262,144 beams; variant=:large gives 768 x 768 = 589,824)."
function preset_mbmw(; variant::Symbol = :base, ncol = 16)
    na = variant === :large ? 768 : 512
    return Machine(name = variant === :large ? "MBMW-50kV-590k" : "MBMW-50kV-262k", energy_keV = 50.0, ncol_target = ncol,
                   beams = na * na, beam_array = (na, na), beam_pitch_nm = 160.0, spot_fwhm_nm = 20.0,
                   i_beamlet_nA = 1000.0 / (na * na),          # 1 uA (1000 nA) spread over the array
                   i_col_max_uA = 1.0, dose_uC_cm2 = 100.0, pixel_nm = 10.0, dac_bits = 4, passes = 2,
                   data_rate_Gbps = variant === :large ? 300.0 : 120.0, stage_vmax_mm_s = 3.5,
                   deflect_stroke_um = 0.16, deflect_freq_MHz = 0.0, scan = :stripe,
                   field_um = na * 160.0 / 1000, resist_nm = 100.0, acid_sigma_nm = 15.0,
                   fog_eta = 0.03, fog_sigma_mm = 5.0)
end

"""
MAPPER-class 5 keV column: 13,260 beams (variant=:large: 65,000), each a group of beamlets at
0.28 nA, 2 um deflection scan at 6 MHz, continuous stage.  ~150 uA per column is reached with 40
beamlets per beam (13,260 x 40 x 0.28 nA = 148 uA); the 65k variant uses 8 per beam (146 uA).
"""
function preset_mapper(; variant::Symbol = :base, ncol = 16)
    B = variant === :large ? 65_000 : 13_260
    bpb = variant === :large ? 8 : 40
    return Machine(name = variant === :large ? "MAPPER-5kV-65k" : "MAPPER-5kV-13k", energy_keV = 5.0, ncol_target = ncol,
                   beams = B, beamlets_per_beam = bpb, beam_array = (B, 1), beam_pitch_nm = 2000.0, spot_fwhm_nm = 25.0,
                   i_beamlet_nA = 0.28, i_col_max_uA = 150.0, dose_uC_cm2 = 30.0, pixel_nm = 3.5, dac_bits = 1, passes = 1,
                   data_rate_Gbps = B * 3.5, stage_vmax_mm_s = 30.0, deflect_stroke_um = 2.0, deflect_freq_MHz = 6.0,
                   scan = :deflect, field_um = B * 2.0, resist_nm = 50.0, acid_sigma_nm = 10.0,
                   fog_eta = 0.02, fog_sigma_mm = 0.5, sigma_stage_nm = 0.5, sigma_deflect_nm = 0.5)
end

# ---- plate and stepping -------------------------------------------------------------------------------
Base.@kwdef struct Plate
    size_mm::Float64 = 152.4              # 6025 blank: 152.4 x 152.4 x 6.35 mm
    thick_mm::Float64 = 6.35
    qa_w_mm::Float64 = 132.0              # quality (pattern) area at 4x: 33 x 26 mm wafer field
    qa_h_mm::Float64 = 104.0
    scale::Float64 = 4.0
end

"Die placements (mask level, mm, lower-left corners, centred in the quality area)."
function step_dies(pl::Plate, die_w_mm::Float64, die_h_mm::Float64; scribe_mm::Float64 = 0.32)
    nx = floor(Int, (pl.qa_w_mm + scribe_mm) / (die_w_mm + scribe_mm))
    ny = floor(Int, (pl.qa_h_mm + scribe_mm) / (die_h_mm + scribe_mm))
    W = nx * die_w_mm + (nx - 1) * scribe_mm; H = ny * die_h_mm + (ny - 1) * scribe_mm
    x0 = (pl.size_mm - W) / 2; y0 = (pl.size_mm - H) / 2
    return [(x0 + i * (die_w_mm + scribe_mm), y0 + j * (die_h_mm + scribe_mm)) for j in 0:ny-1 for i in 0:nx-1], nx, ny, (x0, y0, W, H)
end

# ---- hex column lattice and frame assignment -------------------------------------------------------------
struct ColumnGrid
    pitch_mm::Float64
    centers::Vector{Tuple{Float64,Float64}}
    ij::Vector{Tuple{Int,Int}}
    x0::Float64
    y0::Float64
end
row_pitch(P) = P * sqrt(3) / 2

"Brick cell (i, j) containing point (x, y) for lattice origin (x0, y0) and pitch P."
function brick_of(x, y, P, x0, y0)
    h = row_pitch(P)
    j = floor(Int, (y - y0) / h + 0.5)
    off = isodd(j) ? P / 2 : 0.0
    i = floor(Int, (x - x0 - off) / P + 0.5)
    return i, j
end
brick_center(i, j, P, x0, y0) = (x0 + i * P + (isodd(j) ? P / 2 : 0.0), y0 + j * row_pitch(P))

"""
    hex_columns(qa, ncol) -> ColumnGrid

Smallest pitch P such that at most `ncol` brick cells intersect the quality area rectangle
qa = (x0, y0, w, h) (mm); columns = cells that intersect it.  Lattice origin at the qa corner +
half a cell, so cells start at the qa edge.
"""
function hex_columns(qa, ncol::Int)
    x0, y0, w, h = qa
    function cells(P)
        ox = x0 + P / 2; oy = y0 + row_pitch(P) / 2
        S = Set{Tuple{Int,Int}}()
        hh = row_pitch(P)
        for j in -1:ceil(Int, h / hh) + 1, i in -1:ceil(Int, w / P) + 1
            cx, cy = brick_center(i, j, P, ox, oy)
            (cx + P / 2 > x0 && cx - P / 2 < x0 + w && cy + hh / 2 > y0 && cy - hh / 2 < y0 + h) && push!(S, (i, j))
        end
        return S, ox, oy
    end
    # the cell count is not monotone in P, so scan instead of bisecting: the smallest pitch on a
    # 5 um grid whose cells number <= ncol (deterministic for a given qa)
    best = max(w, h) * 2
    for P in range(max(w, h) * 2, 0.7 * sqrt(w * h / ncol); step = -0.005)
        length(cells(P)[1]) <= ncol && (best = P)
    end
    S, ox, oy = cells(best); hi = best
    ij = sort(collect(S), by = t -> (t[2], t[1]))
    return ColumnGrid(hi, [brick_center(i, j, hi, ox, oy) for (i, j) in ij], ij, ox, oy)
end

"Column index (1-based in g.ij) owning point (x, y), or 0."
function column_of(g::ColumnGrid, x, y)
    ij = brick_of(x, y, g.pitch_mm, g.x0, g.y0)
    k = findfirst(==(ij), g.ij)
    return k === nothing ? 0 : k
end

"""
Frames of the quality area: a global grid of W x W frames (W = field) starting at the qa corner;
returns (nfx, nfy, owner) with owner[fx, fy] = column of the frame centre.  The last frame row and
column overhang the QA; their centres are clamped into it (the overhang carries no pattern).
"""
function assign_frames(g::ColumnGrid, qa, W_mm::Float64)
    x0, y0, w, h = qa
    nfx = ceil(Int, w / W_mm); nfy = ceil(Int, h / W_mm)
    owner = zeros(Int32, nfx, nfy)
    Threads.@threads for fy in 1:nfy
        for fx in 1:nfx
            cx = min(x0 + (fx - 0.5) * W_mm, x0 + w - 1e-9); cy = min(y0 + (fy - 0.5) * W_mm, y0 + h - 1e-9)
            owner[fx, fy] = column_of(g, cx, cy)
        end
    end
    return nfx, nfy, owner
end

# ---- data rates and write time ---------------------------------------------------------------------------
"""
Stage speed during a pass and its binding limit for a raster (pattern-independent) write.  Each of
the `passes` traverses every stripe once and delivers 1/passes of the dose:
  current: all beams on must deliver the full gray range in one pass,
           v_I = passes * I_col / (W * D_max),  D_max = pec_headroom * dose;
  data:    v_D = R * px^2 / (W * bits)  (bits per pixel per pass);
  deflect: v <= px * f_deflect (one pixel row per deflection period, MAPPER-like scan);
  stage:   v_max.
Returns (v_mm_s, limit::Symbol, v_I, v_D).
"""
function stage_speed(m::Machine)
    W = m.field_um * 1e-6                                   # m
    Dmax = m.pec_headroom * m.dose_uC_cm2 * 1e-2            # C/m^2  (1 uC/cm^2 = 1e-2 C/m^2)
    I = col_current_uA(m) * 1e-6
    vI = m.passes * I / (W * Dmax) * 1e3                    # mm/s
    px = m.pixel_nm * 1e-9
    vD = m.data_rate_Gbps * 1e9 * px^2 / (W * m.dac_bits) * 1e3
    if m.scan === :deflect
        vD = min(vD, m.pixel_nm * 1e-6 * m.deflect_freq_MHz * 1e6)
    end
    v = min(m.stage_vmax_mm_s, vI, vD)
    lim = v == m.stage_vmax_mm_s ? :stage : (v == vI ? :current : :data)
    return (v = v, limit = lim, vI = vI, vD = vD)
end

"Per-column data rate while writing at stage speed v (Gb/s) and the pixel rate (px/s)."
function data_rate_used(m::Machine, v_mm_s)
    W = m.field_um * 1e-6; px = m.pixel_nm * 1e-9
    pxr = W * v_mm_s * 1e-3 / px^2
    return (Gbps = pxr * m.dac_bits / 1e9, pixel_rate = pxr)
end

"""
Write time of one column trajectory: stripes of height W across the column's frames, each stripe
traversed `passes` times.  frames_per_stripe: number of frames in each stripe the column writes
(the stage trajectory is shared by all columns, so the plate time is the max over columns).
"""
function column_time_s(m::Machine, frames_per_stripe::Vector{Int}, v_mm_s)
    W = m.field_um * 1e-3   # mm
    t = 0.0
    for nf in frames_per_stripe
        nf == 0 && continue
        t += m.passes * ((nf * W + W) / v_mm_s + m.stage_turn_s)   # +W: array run-in/run-out
    end
    return t
end

"Bits per frame (uncompressed) and the frame time at speed v."
function frame_data(m::Machine, v_mm_s)
    npx = (m.field_um * 1000 / m.pixel_nm)^2
    bits = npx * m.dac_bits * m.passes
    tf = m.field_um * 1e-3 / v_mm_s * m.passes
    return (pixels = npx, bits = bits, t_s = tf)
end

"VSB write time: shots x (settle + exposure), exposure = dose / J (pattern-size independent)."
vsb_time_s(nshots; settle_ns = 50.0, J_A_cm2 = 800.0, dose_uC_cm2 = 100.0) =
    nshots * (settle_ns * 1e-9 + dose_uC_cm2 * 1e-6 / J_A_cm2)
