# Layout cross-sections (which layers a waveguide draws, and how wide) and the physical
# layer stack (materials and heights) used by simulators.

"Optical material: constant refractive index (dispersion can be added via `index(m, λ)`)."
struct Material
    name::String
    n::Float64
end
index(m::Material, λ=1.55) = m.n

const Si = Material("Si", 3.4777)
const SiO2 = Material("SiO2", 1.444)
const SiN = Material("SiN", 1.996)
const Air = Material("Air", 1.0)

"""
One drawn layer of a layer stack: polygons on `layer` become `material` between
`zmin` and `zmin+thickness` (um). `etch=true` means the polygons are *removed*
from the layer named by `etch_of` (down to `zmin`), as for a shallow grating etch.
"""
struct StackLayer
    name::String
    layer::Layer
    material::Material
    zmin::Float64
    thickness::Float64
    etch::Bool
    etch_of::String
end
StackLayer(name, layer, mat, zmin, t) = StackLayer(name, layer, mat, zmin, t, false, "")

"Physical stack: background (cladding/box/substrate) slabs plus drawn layers."
struct LayerStack
    name::String
    substrate::Material
    box::Material
    box_thickness::Float64
    cladding::Material
    layers::Vector{StackLayer}
end

function Base.getindex(s::LayerStack, name::String)
    for l in s.layers
        l.name == name && return l
    end
    throw(KeyError(name))
end

# Default layer map (SiEPIC/IHP-like numbers; override freely)
const LAYER_WG = Layer(1, 0)       # full-thickness Si core
const LAYER_SLAB = Layer(2, 0)     # rib slab (partial etch, 90 nm left)
const LAYER_FC = Layer(3, 0)       # shallow grating etch (70 nm removed)
const LAYER_DEVREC = Layer(68, 0)  # device recognition / bounding box
const LAYER_PORT = Layer(1, 10)    # port markers (pin text / boxes)

"SOI 220 nm stack: Si substrate, 2 um BOX, 220 nm Si, rib slab 90 nm, 70 nm shallow etch, oxide clad."
SOI220() = LayerStack("SOI220", Si, SiO2, 2.0, SiO2, [
    StackLayer("core", LAYER_WG, Si, 0.0, 0.22),
    StackLayer("slab", LAYER_SLAB, Si, 0.0, 0.09),
    StackLayer("fc_etch", LAYER_FC, SiO2, 0.15, 0.07, true, "core"),
])

"One drawn section of a waveguide cross-section: width = scale*w + add, centred at `offset`."
struct XSection_Section
    layer::Layer
    scale::Float64
    add::Float64
    offset::Float64
end

"Layout cross-section of a waveguide type."
struct XSection
    name::String
    width::Float64                 # default core width (um)
    sections::Vector{XSection_Section}
    min_radius::Float64            # recommended minimum bend radius (um)
    stack::LayerStack
end

"Strip waveguide (one section on the core layer)."
strip(; width=0.5, layer=LAYER_WG, min_radius=5.0, stack=SOI220()) =
    XSection("strip", width, [XSection_Section(layer, 1.0, 0.0, 0.0)], min_radius, stack)

"Rib waveguide: core plus a slab `slab_ext` wider on each side."
rib(; width=0.5, slab_ext=3.0, min_radius=20.0, stack=SOI220()) =
    XSection("rib", width, [XSection_Section(LAYER_WG, 1.0, 0.0, 0.0),
            XSection_Section(LAYER_SLAB, 1.0, 2slab_ext, 0.0)], min_radius, stack)

"Section half-width/centre functions (lo, hi) given the core width profile w(s)."
function section_offsets(sec::XSection_Section, w::Function)
    lo = s -> sec.offset - (sec.scale * w(s) + sec.add) / 2
    hi = s -> sec.offset + (sec.scale * w(s) + sec.add) / 2
    lo, hi
end

# ---------------------------------------------------------------- slab effective index
"""
    slab_neff(ncore, nclad_lo, nclad_hi, t, λ; mode=0, pol=:TE) -> neff

Exact guided-mode effective index of an asymmetric three-layer slab (bisection on the
transcendental dispersion relation). Used for effective-index estimates (grating periods,
2.5D simulations). Returns NaN if the mode is cut off.
"""
function slab_neff(n1::Real, n2::Real, n3::Real, t::Real, λ::Real; mode::Int=0, pol::Symbol=:TE)
    k0 = 2pi / λ
    lo = max(n2, n3) + 1e-12; hi = n1 - 1e-12
    function F(n)
        κ = k0 * sqrt(n1^2 - n^2); γ2 = k0 * sqrt(n^2 - n2^2); γ3 = k0 * sqrt(n^2 - n3^2)
        r2 = pol === :TE ? 1.0 : (n1 / n2)^2
        r3 = pol === :TE ? 1.0 : (n1 / n3)^2
        κ * t - atan(r2 * γ2 / κ) - atan(r3 * γ3 / κ) - mode * pi
    end
    F(lo) * F(hi) > 0 && return NaN
    for _ in 1:200
        m = (lo + hi) / 2
        F(m) > 0 ? (lo = m) : (hi = m)
    end
    (lo + hi) / 2
end

"""
Effective indices of the core / shallow-etched / slab regions of a stack at λ, for
2.5D (effective-index) simulation and grating design.
"""
function stack_neffs(st::LayerStack, λ=1.55; pol::Symbol=:TE)
    core = st["core"]
    ncl = index(st.cladding, λ); nbox = index(st.box, λ); nc = index(core.material, λ)
    full = slab_neff(nc, nbox, ncl, core.thickness, λ; pol=pol)
    etch = findfirst(l -> l.etch, st.layers)
    shallow = etch === nothing ? NaN : slab_neff(nc, nbox, ncl, core.thickness - st.layers[etch].thickness, λ; pol=pol)
    sl = findfirst(l -> l.name == "slab", st.layers)
    slab = sl === nothing ? NaN : slab_neff(nc, nbox, ncl, st.layers[sl].thickness, λ; pol=pol)
    (core=full, shallow=shallow, slab=slab, clad=ncl)
end
