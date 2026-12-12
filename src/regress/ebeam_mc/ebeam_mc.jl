#!/usr/bin/env julia
# ebeam_mc.jl - Julia Monte Carlo for ebeam mask writing (photon/phonon/electron)
# Purpose: check ebeam mask-writer dose/proximity on dense mask layers (e.g. SKY130 LI1/POLY).
# Usage:
#   julia --project=@. ebeam_mc.jl --input boxes.tsv --layer LI1 --out outdir [--nprimary 20000] [--gpu]
#   julia ebeam_mc.jl --synthetic-sky130 --layer LI1 --out outdir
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
    nphonon=0; nphoton=0; nback=0
    for p in 1:nprimary
        # sample primary on written mask pixels
        # pick random written cell
        local ix,iy
        for _ in 1:1000
            ix=rand(rng,1:nx); iy=rand(rng,1:ny)
            if mask[ix,iy]; break; end
        end
        mask[ix,iy] || continue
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

function simulate_gpu(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
    # Optional CUDA path; fall back to CPU if unavailable.
    has_cuda = false
    try
        @eval using CUDA
        has_cuda = Base.invokelatest(CUDA.functional)
    catch
        has_cuda = false
    end
    if !has_cuda
        @warn "CUDA.jl not available/functional; falling back to CPU"
        return simulate_cpu(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
    end
    @info "CUDA available; running GPU Monte Carlo" nprimary
    # GPU kernel defined via eval so file parses without CUDA.jl installed.
    gpu_impl = quote
        dose_d = CUDA.zeros(Float64,$nx,$ny)
        phonon_d = CUDA.zeros(Float64,$nx,$ny)
        photon_d = CUDA.zeros(Float64,$nx,$ny)
        mask_d = CUDA.CuArray(UInt8.($mask))
        function kernel!(dose,phonon,photon,mask_d,nprimary,nx,ny,x0,y0,pixel_nm,thickness_nm,energy_keV,seed)
            tid = (CUDA.blockIdx().x-1) * CUDA.blockDim().x + CUDA.threadIdx().x
            stride = CUDA.gridDim().x * CUDA.blockDim().x
            st = UInt64(seed) ⊻ UInt64(tid)*0x9E3779B97F4A7C15
            randf() = begin
                st ⊻= st << 13; st ⊻= st >> 7; st ⊻= st << 17
                Float64(st & 0x000fffffffffffff) / Float64(0x0010000000000000)
            end
            p = Int(tid)
            while p <= nprimary
                ix = Int(floor(randf()*nx)) + 1; iy = Int(floor(randf()*ny)) + 1
                ix = max(1,min(nx,ix)); iy=max(1,min(ny,iy))
                if mask_d[ix,iy] == 0x1
                    x=x0 + (ix-0.5)*pixel_nm; y=y0 + (iy-0.5)*pixel_nm; z=0.0
                    ux=0.0; uy=0.0; uz=1.0; E=energy_keV
                    steps=0
                    while E > 0.5 && z >= -50.0 && z <= thickness_nm+50.0 && steps < 2000
                        mfp = 8.0 + 0.15*E
                        s = -mfp*log(max(1e-12, randf()))
                        x += s*ux; y += s*uy; z += s*uz
                        theta = acos(clamp(1.0 - (0.002*randf())/(E/50.0 + 0.05), -1.0, 1.0))
                        phi = 2*pi*randf()
                        ct=cos(theta); stt=sin(theta); cp=cos(phi); sp=sin(phi)
                        if abs(uz) < 0.999
                            nxv = -uy; nyv = ux; nzv = 0.0
                            nl = sqrt(nxv*nxv+nyv*nyv+nzv*nzv); nxv/=nl; nyv/=nl; nzv/=nl
                            vx = nyv*uz-nzv*uy; vy = nzv*ux-nxv*uz; vz = nxv*uy-nyv*ux
                            ux2 = ux*ct + (nxv*cp + vx*sp)*stt
                            uy2 = uy*ct + (nyv*cp + vy*sp)*stt
                            uz2 = uz*ct + (nzv*cp + vz*sp)*stt
                            ux,uy,uz = ux2,uy2,uz2
                        else
                            ux = stt*cp; uy = stt*sp; uz = sign(uz)*ct
                        end
                        dE = min(E, 0.02 + 0.0015*E + 0.02*randf())
                        E -= dE
                        phn = 0.65*dE
                        pho = (randf() < 0.02 ? 0.10*dE : 0.0)
                        ixp = Int(floor((x-x0)/pixel_nm))+1
                        iyp = Int(floor((y-y0)/pixel_nm))+1
                        if 1<=ixp<=nx && 1<=iyp<=ny
                            CUDA.@atomic dose[ixp,iyp] += dE
                            CUDA.@atomic phonon[ixp,iyp] += phn
                            CUDA.@atomic photon[ixp,iyp] += pho
                        end
                        if z < 0 || z > thickness_nm; break; end
                        steps += 1
                    end
                end
                p += stride
            end
            return
        end
        threads=256
        blocks=min(cld($nprimary,threads), 1024)
        CUDA.@cuda threads=threads blocks=blocks kernel!(dose_d,phonon_d,photon_d,mask_d,$nprimary,$nx,$ny,$x0,$y0,$pixel_nm,$thickness_nm,$energy_keV,$seed)
        CUDA.synchronize()
        (Array(dose_d), Array(phonon_d), Array(photon_d), (nphonon=Int(round(sum(Array(phonon_d) .> 0))), nphoton=Int(round(sum(Array(photon_d) .> 0))), nback=-1))
    end
    return Base.invokelatest(eval, gpu_impl)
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

function main(args=ARGS)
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
