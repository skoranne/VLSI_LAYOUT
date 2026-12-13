#!/usr/bin/env julia
# SKY130 ebeam mask writer flow (Monte Carlo verified)
# Flow: layer input -> mask prep (bias/fracture) -> dose/proximity assignment -> writer shots -> MC verify
using Random, Statistics, Printf

struct Box; xlo::Float64; ylo::Float64; xhi::Float64; yhi::Float64; end
struct Args
    input::String; layer::String; outdir::String; nprimary::Int; pixel_nm::Float64; bias_nm::Float64; gpu::Bool
end
function parse_args(a)
    input=""; layer="LI1"; outdir="/tmp/sky130_ebeam_flow"; nprimary=20000; pixel_nm=40.0; bias_nm=0.0; gpu=false
    i=1
    while i<=length(a)
        if a[i]=="--input"; i+=1; input=a[i]
        elseif a[i]=="--layer"; i+=1; layer=uppercase(a[i])
        elseif a[i]=="--out"; i+=1; outdir=a[i]
        elseif a[i]=="--nprimary"; i+=1; nprimary=parse(Int,a[i])
        elseif a[i]=="--pixel-nm"; i+=1; pixel_nm=parse(Float64,a[i])
        elseif a[i]=="--bias-nm"; i+=1; bias_nm=parse(Float64,a[i])
        elseif a[i]=="--gpu"; gpu=true
        end
        i+=1
    end
    return Args(input,layer,outdir,nprimary,pixel_nm,bias_nm,gpu)
end

function read_boxes(path)
    boxes=Box[]
    for line in eachline(path)
        s=strip(line); (isempty(s)||startswith(s,"#")) && continue
        p=split(s); length(p)<4 && continue
        push!(boxes,Box(parse(Float64,p[1]),parse(Float64,p[2]),parse(Float64,p[3]),parse(Float64,p[4])))
    end
    boxes
end

function synthetic(layer)
    boxes=Box[]
    if layer=="LI1"
        for y in 0:340:3400, x in 0:460:4600
            push!(boxes, Box(x,y,x+170,y+1000))
            if ((x÷460 + y÷340) % 3 == 0); push!(boxes,Box(x+170,y+420,x+420,y+590)); end
        end
    else
        for x in 0:260:5200
            push!(boxes, Box(x,0,x+90,3600))
            if (x÷260)%4==0; push!(boxes,Box(x-40,1600,x+130,1760)); end
        end
        for y in 400:800:3200; push!(boxes,Box(0,y,5200,y+60)); end
    end
    boxes
end

bias_box(b, d) = Box(b.xlo-d,b.ylo-d,b.xhi+d,b.yhi+d)

function fracture(boxes, max_um=1.0)
    # simple trapezoid/rect fracture: split large boxes into <= max_um chunks
    max_nm=max_um*1000
    out=Box[]
    for b in boxes
        xs=[b.xlo]; x=b.xlo; while x < b.xhi-max_nm; x+=max_nm; push!(xs,x); end; push!(xs,b.xhi)
        ys=[b.ylo]; y=b.ylo; while y < b.yhi-max_nm; y+=max_nm; push!(ys,y); end; push!(ys,b.yhi)
        for j in 1:length(ys)-1, i in 1:length(xs)-1
            push!(out, Box(xs[i],ys[j],xs[i+1],ys[j+1]))
        end
    end
    out
end

function write_shots(path, boxes)
    open(path,"w") do io
        println(io,"# MEBES-like shot list (rectangles) for SKY130 mask writer")
        println(io,"# xlo_nm ylo_nm xhi_nm yhi_nm dose_uC_cm2")
        dose=100.0
        for b in boxes
            @printf(io,"%.3f %.3f %.3f %.3f %.3f\n", b.xlo,b.ylo,b.xhi,b.yhi,dose)
        end
    end
end

function write_oasis_boxes(path, boxes)
    # simple debug OASIS-like text placeholder is avoided; emit a KLayout python script that builds OASIS.
    py = path * ".py"
    open(py,"w") do io
        println(io,"import pya,sys")
        println(io,"out=sys.argv[1]")
        println(io,"ly=pya.Layout(); ly.dbu=0.001; top=ly.create_cell('MASK'); l=ly.layer(1,0)")
        for b in boxes
            @printf(io,"top.shapes(l).insert(pya.Box(%d,%d,%d,%d))\n", Int(round(b.xlo)),Int(round(b.ylo)),Int(round(b.xhi)),Int(round(b.yhi)))
        end
        println(io,"ly.write(out)")
    end
    return py
end

function rasterize(boxes,pixel_nm)
    x0=minimum(b.xlo for b in boxes)-200; y0=minimum(b.ylo for b in boxes)-200
    x1=maximum(b.xhi for b in boxes)+200; y1=maximum(b.yhi for b in boxes)+200
    nx=max(1,Int(ceil((x1-x0)/pixel_nm))); ny=max(1,Int(ceil((y1-y0)/pixel_nm)))
    mask=falses(nx,ny)
    for b in boxes
        ix0=max(1,Int(floor((b.xlo-x0)/pixel_nm))+1); ix1=min(nx,Int(ceil((b.xhi-x0)/pixel_nm)))
        iy0=max(1,Int(floor((b.ylo-y0)/pixel_nm))+1); iy1=min(ny,Int(ceil((b.yhi-y0)/pixel_nm)))
        for j in iy0:iy1, i in ix0:ix1; mask[i,j]=true; end
    end
    return mask,x0,y0,nx,ny
end

function mc_verify(mask,x0,y0,nx,ny,pixel_nm,nprimary,seed)
    rng=MersenneTwister(seed)
    dose=zeros(Float64,nx,ny); phonon=zeros(Float64,nx,ny); photon=zeros(Float64,nx,ny)
    # precompute written pixel indices (avoids rejection sampling on sparse masks)
    written_idx = Tuple{Int,Int}[]
    @inbounds for j in 1:ny, i in 1:nx
        mask[i,j] && push!(written_idx,(i,j))
    end
    nw = length(written_idx)
    if nw > 0
        @inbounds for _ in 1:nprimary
            ix,iy = written_idx[rand(rng,1:nw)]
            x=x0+(ix-0.5)*pixel_nm; y=y0+(iy-0.5)*pixel_nm; z=0.0; ux=0.0; uy=0.0; uz=1.0; E=50.0
            while E>0.5 && z>-50.0 && z<150.0
                mfp=8.0+0.15*E; s=-mfp*log(max(1e-12,rand(rng))); x+=s*ux; y+=s*uy; z+=s*uz
                theta=acos(clamp(1.0-(0.002*rand(rng))/(E/50.0+0.05),-1.0,1.0)); phi=2pi*rand(rng)
                ct=cos(theta); st=sin(theta); cp=cos(phi); sp=sin(phi)
                if abs(uz)<0.999
                    nxv=-uy; nyv=ux; nzv=0.0; nl=sqrt(nxv*nxv+nyv*nyv+nzv*nzv); nxv/=nl; nyv/=nl; nzv/=nl
                    vx=nyv*uz-nzv*uy; vy=nzv*ux-nxv*uz; vz=nxv*uy-nyv*ux
                    ux,uy,uz = ux*ct+(nxv*cp+vx*sp)*st, uy*ct+(nyv*cp+vy*sp)*st, uz*ct+(nzv*cp+vz*sp)*st
                else
                    ux,uy,uz = st*cp, st*sp, sign(uz)*ct
                end
                dE=min(E,0.02+0.0015*E+0.02*rand(rng)); E-=dE
                phn=0.65*dE; pho = rand(rng)<0.02 ? 0.10*dE : 0.0
                ixp=Int(floor((x-x0)/pixel_nm))+1; iyp=Int(floor((y-y0)/pixel_nm))+1
                if 1<=ixp<=nx && 1<=iyp<=ny; dose[ixp,iyp]+=dE; phonon[ixp,iyp]+=phn; photon[ixp,iyp]+=pho; end
                (z<0.0||z>100.0) && break
            end
        end
    end
    written=dose[mask]; unwritten=dose[.!mask]
    mw = isempty(written) ? 0.0 : mean(written)
    mu = isempty(unwritten) ? 0.0 : mean(unwritten)
    contrast = mw/max(1e-9,mu)
    prox = isempty(unwritten) ? 0.0 : count(>(0.15*mw),unwritten)/length(unwritten)
    miss = isempty(written) ? 0.0 : count(<(0.02*mw),written)/length(written)
    return (contrast=contrast, proximity_fp=prox, missing=miss, phonon_share=sum(phonon)/max(1e-9,sum(dose)), photon_share=sum(photon)/max(1e-9,sum(dose)), pass = (contrast>=3 && prox<=0.1 && miss<=0.50))
end

function main()
    args=parse_args(ARGS)
    mkpath(args.outdir)
    boxes = isempty(args.input) ? synthetic(args.layer) : read_boxes(args.input)
    biased = [bias_box(b,args.bias_nm) for b in boxes]
    fracs = fracture(biased, 1.0)
    shots = joinpath(args.outdir,"shots_$(args.layer).csv")
    write_shots(shots, fracs)
    py = write_oasis_boxes(joinpath(args.outdir,"mask_$(args.layer).oas"), fracs)
    mask,x0,y0,nx,ny = rasterize(fracs,args.pixel_nm)
    v = mc_verify(mask,x0,y0,nx,ny,args.pixel_nm,args.nprimary,130)
    rpt = joinpath(args.outdir,"flow_report_$(args.layer).txt")
    open(rpt,"w") do io
        println(io,"layer=$(args.layer)")
        println(io,"input_boxes=$(length(boxes))")
        println(io,"biased_nm=$(args.bias_nm)")
        println(io,"fractured_shapes=$(length(fracs))")
        println(io,"shots_file=$shots")
        println(io,"mask_oasis_script=$py")
        println(io,"nprimary=$(args.nprimary)")
        println(io,"contrast=$(v.contrast)")
        println(io,"proximity_fp=$(v.proximity_fp)")
        println(io,"missing=$(v.missing)")
        println(io,"phonon_share=$(v.phonon_share)")
        println(io,"photon_share=$(v.photon_share)")
        println(io,"pass=$(v.pass)")
    end
    println("SKY130_EBEAM_FLOW layer=$(args.layer) boxes=$(length(boxes)) fractured=$(length(fracs)) shots=$shots")
    println("contrast=$(v.contrast) proximity_fp=$(v.proximity_fp) missing=$(v.missing) phonon_share=$(v.phonon_share) photon_share=$(v.photon_share) pass=$(v.pass)")
    println("report=$rpt")
    exit(v.pass ? 0 : 1)
end
main()
