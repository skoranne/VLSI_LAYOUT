#!/usr/bin/env julia
# ebeam_mc.jl - Julia Monte Carlo for ebeam mask writing (photon/phonon/electron)
# Purpose: check ebeam mask-writer dose/proximity on dense mask layers (e.g. SKY130 LI1/POLY).
# Usage:
#   julia --project=@. ebeam_mc.jl --input boxes.tsv --layer LI1 --out outdir [--nprimary 20000] [--gpu]
#   julia ebeam_mc.jl --synthetic-sky130 --layer LI1 --out outdir
#   julia ebeam_mc.jl --shots shots.csv --target target.tsv --out outdir [--combine max|sum] [--beam-blur-nm 10]
#       (circular shots from src/regress/ebeam_circle; see main_shots for the options)
# Notes:
# - CPU reference is default; GPU path uses CUDA.jl if available and --gpu is set.
# - Long runs belong in regressions (GPU Monte Carlo can take long runtime).

using Random
using Statistics
using Printf

struct Box
    xlo::Float64; ylo::Float64; xhi::Float64; yhi::Float64
end

struct Config
    input::String
    layer::String
    outdir::String
    nprimary::Int
    energy_keV::Float64
    pixel_nm::Float64
    thickness_nm::Float64
    seed::Int
    gpu::Bool
    synthetic_sky130::Bool
end

function parse_args(args)
    input=""; layer="LI1"; outdir="out_ebeam_mc"; nprimary=20000
    energy_keV=50.0; pixel_nm=10.0; thickness_nm=100.0; seed=130; gpu=false; synthetic_sky130=false
    i=1
    while i <= length(args)
        a=args[i]
        if a=="--input"; i+=1; input=args[i]
        elseif a=="--layer"; i+=1; layer=uppercase(args[i])
        elseif a=="--out"; i+=1; outdir=args[i]
        elseif a=="--nprimary"; i+=1; nprimary=parse(Int,args[i])
        elseif a=="--energy-keV"; i+=1; energy_keV=parse(Float64,args[i])
        elseif a=="--pixel-nm"; i+=1; pixel_nm=parse(Float64,args[i])
        elseif a=="--thickness-nm"; i+=1; thickness_nm=parse(Float64,args[i])
        elseif a=="--seed"; i+=1; seed=parse(Int,args[i])
        elseif a=="--gpu"; gpu=true
        elseif a=="--synthetic-sky130"; synthetic_sky130=true
        elseif a=="--help"
            println("usage: julia ebeam_mc.jl --input boxes.tsv --layer LI1 --out outdir [--nprimary N] [--gpu] [--synthetic-sky130]")
            exit(0)
        else
            error("unknown arg: $a")
        end
        i+=1
    end
    return Config(input,layer,outdir,nprimary,energy_keV,pixel_nm,thickness_nm,seed,gpu,synthetic_sky130)
end

function read_boxes_tsv(path::String)
    boxes=Box[]
    open(path) do io
        for line in eachline(io)
            s=strip(line)
            isempty(s) && continue
            startswith(s,"#") && continue
            parts=split(s)
            length(parts) < 4 && continue
            xlo=parse(Float64,parts[1]); ylo=parse(Float64,parts[2]); xhi=parse(Float64,parts[3]); yhi=parse(Float64,parts[4])
            push!(boxes, Box(min(xlo,xhi),min(ylo,yhi),max(xlo,xhi),max(ylo,yhi)))
        end
    end
    return boxes
end

function synthetic_sky130(layer::String)
    # Dense SKY130-like LI1/POLY pattern in nm coordinates.
    boxes=Box[]
    if layer=="LI1"
        # dense local interconnect strips + jogs
        for y in 0:340:3400
            for x in 0:460:4600
                push!(boxes, Box(x, y, x+170, y+1000))
                if (x÷460 + y÷340) % 3 == 0
                    push!(boxes, Box(x+170, y+420, x+420, y+590))
                end
            end
        end
    else # POLY default
        for x in 0:260:5200
            push!(boxes, Box(x, 0, x+90, 3600)) # gates
            if (x÷260) % 4 == 0
                push!(boxes, Box(x-40, 1600, x+130, 1760)) # tie/contact landing
            end
        end
        for y in 400:800:3200
            push!(boxes, Box(0, y, 5200, y+60)) # field poly straps
        end
    end
    return boxes
end

function bounds(boxes)
    xlo=minimum(b.xlo for b in boxes); ylo=minimum(b.ylo for b in boxes)
    xhi=maximum(b.xhi for b in boxes); yhi=maximum(b.yhi for b in boxes)
    # margin
    dx=max(1.0,xhi-xlo); dy=max(1.0,yhi-ylo)
    return xlo-0.1dx, ylo-0.1dy, xhi+0.1dx, yhi+0.1dy
end

function rasterize(boxes, x0,y0,x1,y1,pixel_nm)
    nx=max(1, Int(ceil((x1-x0)/pixel_nm)))
    ny=max(1, Int(ceil((y1-y0)/pixel_nm)))
    mask=falses(nx,ny)
    for b in boxes
        ix0=max(1, Int(floor((b.xlo-x0)/pixel_nm))+1)
        ix1=min(nx, Int(ceil((b.xhi-x0)/pixel_nm)))
        iy0=max(1, Int(floor((b.ylo-y0)/pixel_nm))+1)
        iy1=min(ny, Int(ceil((b.yhi-y0)/pixel_nm)))
        for j in iy0:iy1, i in ix0:ix1
            mask[i,j]=true
        end
    end
    return mask,x0,y0,nx,ny
end

# Simple screened-Rutherford-like elastic scattering and CSDA-like energy loss.
# Units: distances in nm, energy in keV.
function scatter_step!(rng, x,y,z,ux,uy,uz,E,thickness_nm)
    # mean free path (nm) scaled by energy (very simplified model)
    mfp = 8.0 + 0.15*E
    s = -mfp*log(max(1e-12, rand(rng)))
    x += s*ux; y += s*uy; z += s*uz
    # elastic deflection
    theta = acos(clamp(1.0 - (0.002*rand(rng))/(E/50.0 + 0.05), -1.0, 1.0))
    phi = 2pi*rand(rng)
    # rotate direction by theta,phi around uz
    ct=cos(theta); st=sin(theta); cp=cos(phi); sp=sin(phi)
    if abs(uz) < 0.999
        # orthonormal basis
        nx = -uy; ny = ux; nz = 0.0
        nl = sqrt(nx*nx+ny*ny+nz*nz); nx/=nl; ny/=nl; nz/=nl
        vx = ny*uz-nz*uy; vy = nz*ux-nx*uz; vz = nx*uy-ny*ux
        ux2 = ux*ct + (nx*cp + vx*sp)*st
        uy2 = uy*ct + (ny*cp + vy*sp)*st
        uz2 = uz*ct + (nz*cp + vz*sp)*st
        ux,uy,uz = ux2,uy2,uz2
    else
        ux = st*cp; uy = st*sp; uz = sign(uz)*ct
    end
    # inelastic loss (keV) + secondary generation probabilities
    dE = min(E, 0.02 + 0.0015*E + 0.02*rand(rng))
    E -= dE
    phonon = 0.65*dE
    photon = (rand(rng) < 0.02 ? 0.10*dE : 0.0)
    secondary = max(0.0, dE - phonon - photon)
    absorbed = (z < 0 || z > thickness_nm)
    return x,y,z,ux,uy,uz,E,dE,phonon,photon,secondary,absorbed
end

function simulate_cpu(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
    rng=MersenneTwister(seed)
    dose=zeros(Float64,nx,ny)
    phonon_map=zeros(Float64,nx,ny)
    photon_map=zeros(Float64,nx,ny)
    # precompute written pixel indices (avoids rejection sampling)
    written = Tuple{Int,Int}[]
    @inbounds for j in 1:ny, i in 1:nx
        mask[i,j] && push!(written,(i,j))
    end
    isempty(written) && return dose, phonon_map, photon_map, (nphonon=0,nphoton=0,nback=0)
    nw = length(written)
    nphonon=0; nphoton=0; nback=0
    @inbounds for _ in 1:nprimary
        ix,iy = written[rand(rng,1:nw)]
        x=x0 + (ix-0.5)*pixel_nm
        y=y0 + (iy-0.5)*pixel_nm
        z=0.0
        ux=0.0; uy=0.0; uz=1.0
        E=energy_keV
        while E > 0.5 && z >= -50.0 && z <= thickness_nm+50.0
            x,y,z,ux,uy,uz,E,dE,phonon,photon,secondary,absorbed = scatter_step!(rng,x,y,z,ux,uy,uz,E,thickness_nm)
            ixp = Int(floor((x-x0)/pixel_nm))+1
            iyp = Int(floor((y-y0)/pixel_nm))+1
            if 1<=ixp<=nx && 1<=iyp<=ny
                dose[ixp,iyp] += dE
                phonon_map[ixp,iyp] += phonon
                photon_map[ixp,iyp] += photon
            end
            if photon > 0; nphoton += 1; end
            if phonon > 0; nphonon += 1; end
            absorbed && break
        end
        if z < 0; nback += 1; end
    end
    return dose, phonon_map, photon_map, (nphonon=nphonon,nphoton=nphoton,nback=nback)
end

const _HAS_CUDA = Ref(false)
function simulate_gpu(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
    if !_HAS_CUDA[]
        try
            Base.include(Main, joinpath(@__DIR__, "ebeam_mc_gpu.jl"))
            _HAS_CUDA[] = true
        catch e
            @warn "CUDA GPU path unavailable; falling back to CPU" exception=e
            return simulate_cpu(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
        end
    end
    @info "CUDA available; running GPU Monte Carlo" nprimary
    return Base.invokelatest(_simulate_gpu_cuda, mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
end

function write_matrix(path, A)
    open(path,"w") do io
        nx,ny=size(A)
        @printf(io,"# nx=%d ny=%d\n",nx,ny)
        for j in 1:ny
            for i in 1:nx
                @printf(io, "%.6g%s", A[i,j], i==nx ? "" : " ")
            end
            println(io)
        end
    end
end

function analyze(mask,dose,phonon,photon,pixel_nm,layer)
    written = dose[mask]
    unwritten = dose[.!mask]
    mean_written = isempty(written) ? 0.0 : mean(written)
    mean_unwritten = isempty(unwritten) ? 0.0 : mean(unwritten)
    contrast = mean_written / max(1e-9, mean_unwritten)
    # proximity/error: unwritten energy above fraction of written mean
    thr = 0.15 * mean_written
    proximity_fp = isempty(unwritten) ? 0.0 : count(>(thr), unwritten) / length(unwritten)
    # missing dose on written pixels
    miss_thr = 0.05 * mean_written
    missing = isempty(written) ? 0.0 : count(<(miss_thr), written) / length(written)
    phonon_share = sum(phonon) / max(1e-9, sum(dose))
    photon_share = sum(photon) / max(1e-9, sum(dose))
    pass = (contrast >= 3.0) && (proximity_fp <= 0.10) && (missing <= 0.35)
    return (layer=layer, pixel_nm=pixel_nm, mean_written=mean_written, mean_unwritten=mean_unwritten,
            contrast=contrast, proximity_fp=proximity_fp, missing=missing,
            phonon_share=phonon_share, photon_share=photon_share, pass=pass)
end

# ======================= circular-shot mode (CircleRule / CircleOpt verification) =======================
# A circular e-beam shot is a disc of radius r written with a Gaussian beam blur sigma_beam.
# Electrons enter uniformly over the disc (density proportional to its dose q), are displaced by the
# blur and then transported with scatter_step! (the same physics as simulate_cpu).
# combine=:max exposes the union of the shots once (a proposal is accepted with probability
# 1/number-of-shots-covering-it, as when a raster writer renders the circles); combine=:sum lets
# overlapping shots add dose (a per-shot circular beam).  The deposited energy is normalised so that a
# large uniformly written area reads 1 (dose_rel), which is the scale of the analytic model in
# src/regress/ebeam_circle/CircleFrac.jl.  shots: (x_nm, y_nm, r_nm, q).
function simulate_shots_cpu(shots::Vector{NTuple{4,Float64}}, nx::Int, ny::Int, pixel_nm::Float64,
                            ox::Float64, oy::Float64; combine::Symbol=:max, sigma_beam_nm::Float64=10.0,
                            e_per_px::Float64=400.0, energy_keV::Float64=50.0, thickness_nm::Float64=100.0,
                            seed::Int=130)
    rng = MersenneTwister(seed)
    dose = zeros(Float64,nx,ny); phonon_map = zeros(Float64,nx,ny); photon_map = zeros(Float64,nx,ny)
    isempty(shots) && return dose, phonon_map, photon_map, (nprop=0,nacc=0,ebar_keV=0.0,nphonon=0,nphoton=0,nback=0)
    w = [combine === :sum ? s[4]*pi*s[3]^2 : pi*s[3]^2 for s in shots]
    W = sum(w); cw = cumsum(w)
    nprop = max(1, round(Int, e_per_px * W / pixel_nm^2))
    rho = nprop / W                                   # electrons per nm^2 at unit dose
    bs = 2.0 * maximum(s[3] for s in shots)
    buckets = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k,s) in enumerate(shots)
        for bx in floor(Int,(s[1]-s[3])/bs):floor(Int,(s[1]+s[3])/bs), by in floor(Int,(s[2]-s[3])/bs):floor(Int,(s[2]+s[3])/bs)
            push!(get!(buckets,(bx,by),Int[]), k)
        end
    end
    nacc=0; etot=0.0; nphonon=0; nphoton=0; nback=0
    @inbounds for _ in 1:nprop
        k = min(searchsortedfirst(cw, rand(rng)*W), length(shots))
        s = shots[k]
        rr = s[3]*sqrt(rand(rng)); th = 2pi*rand(rng)
        x = s[1] + rr*cos(th); y = s[2] + rr*sin(th)
        if combine === :max
            c = 0
            for kk in get(buckets, (floor(Int,x/bs), floor(Int,y/bs)), Int[])
                t = shots[kk]; ((x-t[1])^2 + (y-t[2])^2 <= t[3]^2) && (c += 1)
            end
            rand(rng)*max(c,1) < 1.0 || continue
        end
        nacc += 1
        x += sigma_beam_nm*randn(rng); y += sigma_beam_nm*randn(rng)
        z=0.0; ux=0.0; uy=0.0; uz=1.0; E=energy_keV
        while E > 0.5 && z >= -50.0 && z <= thickness_nm+50.0
            x,y,z,ux,uy,uz,E,dE,phonon,photon,secondary,absorbed = scatter_step!(rng,x,y,z,ux,uy,uz,E,thickness_nm)
            etot += dE
            ixp = Int(floor((x-ox)/pixel_nm))+1
            iyp = Int(floor((y-oy)/pixel_nm))+1
            if 1<=ixp<=nx && 1<=iyp<=ny
                dose[ixp,iyp] += dE; phonon_map[ixp,iyp] += phonon; photon_map[ixp,iyp] += photon
            end
            if photon > 0; nphoton += 1; end
            if phonon > 0; nphonon += 1; end
            absorbed && break
        end
        if z < 0; nback += 1; end
    end
    ebar = etot / max(1, nacc)
    dose .*= 1.0 / (ebar * rho * pixel_nm^2)
    return dose, phonon_map, photon_map, (nprop=nprop,nacc=nacc,ebar_keV=ebar,nphonon=nphonon,nphoton=nphoton,nback=nback)
end

"""
Point-beam PSF of the MC transport (no beam blur): energy-weighted lateral second moment
sigma_mc = sqrt(<r^2>/2) (a 2-D Gaussian has <r^2> = 2 sigma^2), the energy fraction beyond 3 sigma_mc,
and the mean deposit per electron.  Used to calibrate the forward-scatter sigma of the analytic
model: sigma_f = sqrt(sigma_beam^2 + sigma_mc^2).
"""
function mc_point_psf(; n::Int=20000, energy_keV::Float64=50.0, thickness_nm::Float64=100.0, seed::Int=131)
    rng = MersenneTwister(seed)
    rs = Float64[]; es = Float64[]
    for _ in 1:n
        x=0.0; y=0.0; z=0.0; ux=0.0; uy=0.0; uz=1.0; E=energy_keV
        while E > 0.5 && z >= -50.0 && z <= thickness_nm+50.0
            x,y,z,ux,uy,uz,E,dE,_,_,_,absorbed = scatter_step!(rng,x,y,z,ux,uy,uz,E,thickness_nm)
            push!(rs, hypot(x,y)); push!(es, dE)
            absorbed && break
        end
    end
    etot = sum(es)
    sigma = sqrt(sum(es .* rs.^2) / (2etot))
    tail = sum(es[rs .> 3sigma]) / etot
    return (sigma_nm=sigma, tail_frac=tail, ebar_keV=etot/n, n=n)
end

const CIRCLEFRAC_JL = joinpath(@__DIR__, "..", "ebeam_circle", "CircleFrac.jl")
function load_circlefrac()
    isdefined(Main, :CircleFrac) || Base.include(Main, CIRCLEFRAC_JL)
    return getfield(Main, :CircleFrac)
end

"""
MC exposure at every process corner of the CircleFrac model m (same order as m.corners): the
nominal and each blur corner are separate MC runs whose beam blur makes the total forward sigma
sqrt(sigma_beam^2 + sigma_mc^2) equal the corner's sigma_f; dose corners scale the nominal run.
The MC film has no substrate, so the long-range backscatter term eta Gb*D of the writer PSF is
added analytically (hybrid), as in the optimiser.  D = exact rendering of the shots on the grid.
All runs share the seed (common random numbers).
"""
function mc_corner_exposures(CF, m, shots::Vector{NTuple{4,Float64}}, D; combine::Symbol, sigma_mc::Float64,
                             e_per_px::Float64=400.0, energy_keV::Float64=50.0, thickness_nm::Float64=100.0, seed::Int=130)
    g = m.g
    Lfog = CF.conv(m.Kb, D)
    sf = m.sigf_nm
    blurs = m.blur_delta > 0 ? [sf, sf*(1-m.blur_delta), sf*(1+m.blur_delta)] : [sf]
    runs = Dict{Int,Any}()
    Es = Matrix{Float64}[]
    for (s,b) in m.corners
        if !haskey(runs, b)
            sb = sqrt(max(0.0, blurs[b]^2 - sigma_mc^2))
            runs[b] = simulate_shots_cpu(shots, g.nx, g.ny, g.p, g.ox, g.oy; combine=combine, sigma_beam_nm=sb,
                                         e_per_px=e_per_px, energy_keV=energy_keV, thickness_nm=thickness_nm, seed=seed)
        end
        push!(Es, s .* (runs[b][1] .+ m.eta .* Lfog) ./ (1 + m.eta))
    end
    return Es, runs[1]
end

"""
MC verification of a circular shot list against a target: MC and analytic L2/PVB/EPE, plus the
dose/phonon/photon metrics of analyze().  agree = the MC confirms the analytic printed image:
|d mean EPE| <= 1 nm, |d EPE violations| <= max(3, 10%), and
|dL2| <= max(0.3 L2_analytic, 32 px^2, 0.25 px^2 per target boundary pixel * sqrt(400/e_per_px)).
The last term is the MC shot-noise floor: noise moves threshold crossings by a fraction of a pixel,
so an optimised (edge-on-target) shot list reads a higher MC L2; it shrinks with more electrons
(li1 CircleOpt: MC L2 2080 at 400 e/px, 1024 at 1600 e/px, analytic 896).
"""
function mc_verify_shots(CF, g, T, circles_nm; combine::Symbol=:max, sigma_beam_nm::Float64=10.0,
                         sigma_long_um::Float64=10.0, eta::Float64=0.5, dose_delta::Float64=0.05,
                         blur_delta::Float64=0.10, epe_nm::Float64=5.0, e_per_px::Float64=400.0,
                         energy_keV::Float64=50.0, thickness_nm::Float64=100.0, seed::Int=130, psf=nothing)
    psf === nothing && (psf = mc_point_psf(energy_keV=energy_keV, thickness_nm=thickness_nm))
    sigf = sqrt(sigma_beam_nm^2 + psf.sigma_nm^2)
    m = CF.EModel(g, T; sigf_nm=sigf, sigb_nm=sigma_long_um*1000, eta=eta, dose_delta=dose_delta, blur_delta=blur_delta)
    samples = CF.epe_samples(T)
    cpx = [CF.to_px(g, c) for c in circles_nm]
    D = CF.render_exact(g, cpx; combine=combine)
    an = CF.evaluate(m, T, D; samples=samples, epe_nm=epe_nm)
    shots = [(c.x, c.y, c.r, c.q) for c in circles_nm]
    Es, run = mc_corner_exposures(CF, m, shots, D; combine=combine, sigma_mc=psf.sigma_nm, e_per_px=e_per_px,
                                  energy_keV=energy_keV, thickness_nm=thickness_nm, seed=seed)
    mc = CF.metrics(m, T, Es; samples=samples, epe_nm=epe_nm)
    dose, phonon, photon, st = run
    q = analyze(T, dose, phonon, photon, g.p, "shots")
    nb = count(T[i,j] && (i == 1 || j == 1 || i == g.nx || j == g.ny || !T[i-1,j] || !T[i+1,j] || !T[i,j-1] || !T[i,j+1])
               for i in 1:g.nx, j in 1:g.ny)
    l2tol = max(0.3*an.L2, 32*g.p^2, 0.25*nb*g.p^2*sqrt(400.0/e_per_px))
    agree = abs(mc.L2 - an.L2) <= l2tol && abs(mc.epe_mean - an.epe_mean) <= 1.0 &&
            abs(mc.epe_viol - an.epe_viol) <= max(3, 0.1*an.epe_n)
    return (mc=mc, analytic=an, quality=q, stats=st, psf=psf, sigf_nm=sigf, th=m.th, agree=agree)
end

function main_shots(args)
    shots=""; target=""; outdir="out_ebeam_mc_shots"; combine=:max; sb=10.0; epp=400.0; eta=0.5; sl=10.0
    dd=0.05; bd=0.10; epe=5.0; energy=50.0; thick=100.0; seed=130
    i=1
    while i <= length(args)
        a=args[i]
        if a=="--shots"; i+=1; shots=args[i]
        elseif a=="--target"; i+=1; target=args[i]
        elseif a=="--out"; i+=1; outdir=args[i]
        elseif a=="--combine"; i+=1; combine=Symbol(args[i]); combine in (:max,:sum) || error("--combine max|sum")
        elseif a=="--beam-blur-nm"; i+=1; sb=parse(Float64,args[i])
        elseif a=="--e-per-px"; i+=1; epp=parse(Float64,args[i])
        elseif a=="--eta"; i+=1; eta=parse(Float64,args[i])
        elseif a=="--sigma-long-um"; i+=1; sl=parse(Float64,args[i])
        elseif a=="--dose-delta"; i+=1; dd=parse(Float64,args[i])
        elseif a=="--blur-delta"; i+=1; bd=parse(Float64,args[i])
        elseif a=="--epe-nm"; i+=1; epe=parse(Float64,args[i])
        elseif a=="--energy-keV"; i+=1; energy=parse(Float64,args[i])
        elseif a=="--thickness-nm"; i+=1; thick=parse(Float64,args[i])
        elseif a=="--seed"; i+=1; seed=parse(Int,args[i])
        else error("unknown arg in --shots mode: $a")
        end
        i+=1
    end
    (isempty(shots) || isempty(target)) && error("--shots needs --target target.tsv (CircleFrac.write_target_tsv)")
    CF = load_circlefrac()
    return Base.invokelatest(main_shots_impl, CF, shots, target, outdir, combine, sb, epp, eta, sl, dd, bd, epe, energy, thick, seed)
end

function main_shots_impl(CF, shots, target, outdir, combine, sb, epp, eta, sl, dd, bd, epe, energy, thick, seed)
    mkpath(outdir)
    g, T = CF.read_target_tsv(target)
    cs = CF.read_shots_csv(shots)
    t0 = time()
    v = mc_verify_shots(CF, g, T, cs; combine=combine, sigma_beam_nm=sb, sigma_long_um=sl, eta=eta,
                        dose_delta=dd, blur_delta=bd, epe_nm=epe, e_per_px=epp, energy_keV=energy,
                        thickness_nm=thick, seed=seed)
    dt = time() - t0
    pass = v.agree        # the MC confirms the analytic printed image; quality_pass is informational
    report = joinpath(outdir, "report_shots.txt")
    open(report, "w") do io
        println(io, "mode=shots shots=$shots target=$target n_shots=$(length(cs)) combine=$combine")
        println(io, "grid=$(g.nx)x$(g.ny) pixel_nm=$(g.p) energy_keV=$energy thickness_nm=$thick e_per_px=$epp seed=$seed")
        @printf(io, "psf_sigma_mc_nm=%.4f psf_tail_frac=%.4g beam_blur_nm=%.3f sigma_f_nm=%.4f eta=%.3f sigma_long_um=%.3f th=%.5f\n",
                v.psf.sigma_nm, v.psf.tail_frac, sb, v.sigf_nm, eta, sl, v.th)
        println(io, "electrons_proposed=$(v.stats.nprop) electrons_written=$(v.stats.nacc) ebar_keV=$(v.stats.ebar_keV)")
        for (tag, r) in (("mc", v.mc), ("analytic", v.analytic))
            @printf(io, "%s_L2_nm2=%.1f %s_PVB_nm2=%.1f %s_EPE_viol=%d %s_EPE_mean_nm=%.3f %s_EPE_max_nm=%.3f EPE_samples=%d\n",
                    tag, r.L2, tag, r.PVB, tag, r.epe_viol, tag, r.epe_mean, tag, r.epe_max, r.epe_n)
        end
        q = v.quality
        println(io, "contrast=$(q.contrast) proximity_fp=$(q.proximity_fp) missing=$(q.missing) quality_pass=$(q.pass)")
        println(io, "phonon_share=$(q.phonon_share) photon_share=$(q.photon_share)")
        println(io, "n_phonon_events=$(v.stats.nphonon) n_photon_events=$(v.stats.nphoton) n_backscatter=$(v.stats.nback)")
        println(io, "mc_analytic_agree=$(v.agree) runtime_s=$(round(dt,digits=3))")
        println(io, "pass=$pass")
    end
    println("EBEAM_MC SHOTS REPORT")
    print(read(report, String))
    return pass ? 0 : 1
end

function main(args=ARGS)
    "--shots" in args && return main_shots(args)
    cfg=parse_args(args)
    mkpath(cfg.outdir)
    boxes = cfg.synthetic_sky130 ? synthetic_sky130(cfg.layer) : read_boxes_tsv(cfg.input)
    isempty(boxes) && error("no boxes loaded")
    x0,y0,x1,y1 = bounds(boxes)
    mask,x0,y0,nx,ny = rasterize(boxes,x0,y0,x1,y1,cfg.pixel_nm)
    @info "ebeam_mc" layer=cfg.layer nprimary=cfg.nprimary nx=nx ny=ny pixel_nm=cfg.pixel_nm gpu=cfg.gpu
    t0=time()
    dose,phonon,photon,stats = cfg.gpu ? simulate_gpu(mask,x0,y0,nx,ny,cfg.pixel_nm,cfg.thickness_nm,cfg.nprimary,cfg.energy_keV,cfg.seed) :
                                          simulate_cpu(mask,x0,y0,nx,ny,cfg.pixel_nm,cfg.thickness_nm,cfg.nprimary,cfg.energy_keV,cfg.seed)
    dt=time()-t0
    m = analyze(mask,dose,phonon,photon,cfg.pixel_nm,cfg.layer)
    report = joinpath(cfg.outdir, "report.txt")
    open(report,"w") do io
        println(io, "layer=$(m.layer)")
        println(io, "nprimary=$(cfg.nprimary)")
        println(io, "pixel_nm=$(cfg.pixel_nm)")
        println(io, "energy_keV=$(cfg.energy_keV)")
        println(io, "thickness_nm=$(cfg.thickness_nm)")
        println(io, "runtime_s=$(round(dt,digits=3))")
        println(io, "mean_written=$(m.mean_written)")
        println(io, "mean_unwritten=$(m.mean_unwritten)")
        println(io, "contrast=$(m.contrast)")
        println(io, "proximity_fp=$(m.proximity_fp)")
        println(io, "missing=$(m.missing)")
        println(io, "phonon_share=$(m.phonon_share)")
        println(io, "photon_share=$(m.photon_share)")
        println(io, "n_phonon_events=$(stats.nphonon)")
        println(io, "n_photon_events=$(stats.nphoton)")
        println(io, "n_backscatter=$(stats.nback)")
        println(io, "pass=$(m.pass)")
    end
    write_matrix(joinpath(cfg.outdir,"dose.tsv"), dose)
    write_matrix(joinpath(cfg.outdir,"phonon.tsv"), phonon)
    write_matrix(joinpath(cfg.outdir,"photon.tsv"), photon)
    println("EBEAM_MC REPORT")
    for (k,v) in pairs(m)
        println(string(k),"=",v)
    end
    println("runtime_s=",round(dt,digits=3))
    println("report=",report)
    return m.pass ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
