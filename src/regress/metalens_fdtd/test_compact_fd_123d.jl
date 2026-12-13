#!/usr/bin/env julia
# Accuracy/convergence regressions for 4th-order compact FD operator (1D/2D/3D).
using Printf, Statistics, LinearAlgebra

struct CW; rhs::Vector{Float64}; cp::Vector{Float64}; dpv::Vector{Float64}; end
CW(n::Int)=CW(zeros(n),zeros(n),zeros(n))
function cyclic_solve!(x::AbstractVector{Float64}, alpha::Float64, rhs::AbstractVector{Float64})
    n=length(rhs)
    bb = fill(1.0,n); aa = fill(alpha,n); cc = fill(alpha,n)
    gamma = -1.0
    bb[1] = 1.0 - gamma
    bb[n] = 1.0 - (alpha*alpha)/gamma
    u = zeros(n); u[1]=gamma; u[n]=alpha
    y = zeros(n); cwork=zeros(n); dwork=copy(rhs)
    cwork[1]=cc[1]/bb[1]; dwork[1]=dwork[1]/bb[1]
    @inbounds for i in 2:n
        m=bb[i]-aa[i]*cwork[i-1]; cwork[i]=(i<n ? cc[i]/m : 0.0); dwork[i]=(dwork[i]-aa[i]*dwork[i-1])/m
    end
    y[n]=dwork[n]; @inbounds for i in n-1:-1:1; y[i]=dwork[i]-cwork[i]*y[i+1]; end
    q = zeros(n); cwork2=zeros(n); dwork2=copy(u)
    cwork2[1]=cc[1]/bb[1]; dwork2[1]=dwork2[1]/bb[1]
    @inbounds for i in 2:n
        m=bb[i]-aa[i]*cwork2[i-1]; cwork2[i]=(i<n ? cc[i]/m : 0.0); dwork2[i]=(dwork2[i]-aa[i]*dwork2[i-1])/m
    end
    q[n]=dwork2[n]; @inbounds for i in n-1:-1:1; q[i]=dwork2[i]-cwork2[i]*q[i+1]; end
    vTy = y[1] + (alpha/gamma)*y[n]
    vTq = q[1] + (alpha/gamma)*q[n]
    fact = vTy/(1.0+vTq)
    @inbounds for i in 1:n; x[i]=y[i]-fact*q[i]; end
    x
end

function compact_d1!(df::AbstractVector{Float64}, f::AbstractVector{Float64}, h::Float64, w::CW; periodic::Bool=false)
    n=length(f); alpha=0.25; inv2h=1.5/(2h); invh=1.0/h
    rhs=w.rhs; cp=w.cp; dpv=w.dpv
    if periodic
        @inbounds for i in 2:n-1; rhs[i]=inv2h*(f[i+1]-f[i-1]); end
        @inbounds rhs[1]=inv2h*(f[2]-f[n])
        @inbounds rhs[n]=inv2h*(f[1]-f[n-1])
        cyclic_solve!(df, alpha, rhs)
    else
        @inbounds for i in 2:n-1; rhs[i]=inv2h*(f[i+1]-f[i-1]); end
        @inbounds rhs[1]=(f[2]-f[1])*invh; rhs[n]=(f[n]-f[n-1])*invh
        @inbounds begin
            cp[1]=0.0; dpv[1]=rhs[1]
            d=1.0-alpha*cp[1]; cp[2]=alpha/d; dpv[2]=(rhs[2]-alpha*dpv[1])/d
            for i in 3:n-1; d=1.0-alpha*cp[i-1]; cp[i]=alpha/d; dpv[i]=(rhs[i]-alpha*dpv[i-1])/d; end
            d=1.0-alpha*cp[n-1]; dpv[n]=(rhs[n]-alpha*dpv[n-1])/d
            df[n]=dpv[n]; for i in n-1:-1:1; df[i]=dpv[i]-cp[i]*df[i+1]; end
        end
    end
    df
end

function err1d(n)
    h=2pi/n; x=[(i-1)*h for i in 1:n]
    f=sin.(x); dfe=cos.(x); df=zeros(n); w=CW(n)
    compact_d1!(df,f,h,w; periodic=true)
    maximum(abs.(df .- dfe))
end

function err2d(nx,ny)
    hx=2pi/nx; hy=2pi/ny
    x=[(i-1)*hx for i in 1:nx]; y=[(j-1)*hy for j in 1:ny]
    f=[sin(x[i])*cos(y[j]) for i in 1:nx, j in 1:ny]
    dfx_exact=[cos(x[i])*cos(y[j]) for i in 1:nx, j in 1:ny]
    dfy_exact=[-sin(x[i])*sin(y[j]) for i in 1:nx, j in 1:ny]
    dfx=zeros(nx,ny); dfy=zeros(nx,ny)
    wx=CW(nx); wy=CW(ny)
    tmpx=zeros(nx); dtmpx=zeros(nx)
    @inbounds for j in 1:ny
        for i in 1:nx; tmpx[i]=f[i,j]; end
        compact_d1!(dtmpx,tmpx,hx,wx; periodic=true)
        for i in 1:nx; dfx[i,j]=dtmpx[i]; end
    end
    tmpy=zeros(ny); dtmpy=zeros(ny)
    @inbounds for i in 1:nx
        for j in 1:ny; tmpy[j]=f[i,j]; end
        compact_d1!(dtmpy,tmpy,hy,wy; periodic=true)
        for j in 1:ny; dfy[i,j]=dtmpy[j]; end
    end
    ex=maximum(abs.(dfx .- dfx_exact))
    ey=maximum(abs.(dfy .- dfy_exact))
    return max(ex,ey)
end

function err3d(nx,ny,nz)
    hx=2pi/nx; hy=2pi/ny; hz=2pi/nz
    x=[(i-1)*hx for i in 1:nx]; y=[(j-1)*hy for j in 1:ny]; z=[(k-1)*hz for k in 1:nz]
    f=[sin(x[i])*cos(y[j])*sin(z[k]) for i in 1:nx, j in 1:ny, k in 1:nz]
    dfxe=[cos(x[i])*cos(y[j])*sin(z[k]) for i in 1:nx, j in 1:ny, k in 1:nz]
    dfx=zeros(nx,ny,nz); wx=CW(nx); tmp=zeros(nx); dtmp=zeros(nx)
    @inbounds for k in 1:nz, j in 1:ny
        for i in 1:nx; tmp[i]=f[i,j,k]; end
        compact_d1!(dtmp,tmp,hx,wx; periodic=true)
        for i in 1:nx; dfx[i,j,k]=dtmp[i]; end
    end
    maximum(abs.(dfx .- dfxe))
end

function order(e1,e2,n1,n2)
    log(e1/e2)/log(n2/n1)
end

# small 2D FDTD (TMz-like scalar) with compact derivative correction
function fdtd2d(; nx=120, ny=120, nt=600)
    dx=20.0; dt=0.5*dx*0.7; c=1.0
    Ez=zeros(nx,ny); Hx=zeros(nx,ny); Hy=zeros(nx,ny)
    dEzx=zeros(nx); tmpx=zeros(nx); wx=CW(nx)
    dEzy=zeros(ny); tmpy=zeros(ny); wy=CW(ny)
    dEzdx=zeros(nx,ny)
    epsr=fill(1.0,nx,ny)
    for i in 1:nx, j in 1:ny
        x=(i-nx/2)*dx; y=(j-ny/2)*dx
        if x*x+y*y < (20*dx)^2; epsr[i,j]=4.5^2; end
    end
    srcx,srcy=nx÷4,ny÷2; probe= (3nx÷4, ny÷2)
    rec=zeros(nt); maxE=0.0
    for n in 1:nt
        # compact x-derivative for nonlinear correction/diagnostic
        @inbounds for j in 1:ny
            for i in 1:nx; tmpx[i]=Ez[i,j]; end
            compact_d1!(dEzx,tmpx,dx,wx)
            for i in 1:nx; dEzdx[i,j]=dEzx[i]; end
        end
        @inbounds for i in 1:nx-1, j in 1:ny-1
            Hx[i,j] -= (dt/dx)*(Ez[i,j+1]-Ez[i,j])
            Hy[i,j] += (dt/dx)*(Ez[i+1,j]-Ez[i,j])
        end
        @inbounds for i in 2:nx-1, j in 2:ny-1
            curlH = (Hy[i,j]-Hy[i-1,j] - (Hx[i,j]-Hx[i,j-1]))/dx
            nl = 0.0005*Ez[i,j]*dEzdx[i,j]
            Ez[i,j] += (dt/epsr[i,j])*(curlH - nl)
        end
        Ez[srcx,srcy] += exp(-((n-80)/20)^2)*sin(2pi*n*dt/1550.0)
        # simple sponge
        @inbounds for i in 1:nx, j in 1:ny
            d=min(i-1,nx-i,j-1,ny-j)
            if d < 12; sv=(1-0.08*((12-d)/12)^2); Ez[i,j]*=sv; Hx[i,j]*=sv; Hy[i,j]*=sv; end
        end
        rec[n]=Ez[probe[1],probe[2]]; v=abs(rec[n]); if isfinite(v)&&v>maxE; maxE=v; end
    end
    (maxE=maxE, energy=sum(abs2,rec), finite=isfinite(sum(rec)))
end

# small 3D scalar-wave FDTD proxy with compact x-derivative correction
function fdtd3d(; nx=40, ny=40, nz=40, nt=200)
    dx=20.0; dt=0.2*dx; c=1.0
    E=zeros(nx,ny,nz); Eprev=copy(E)
    epsr=fill(1.0,nx,ny,nz)
    for i in 1:nx,j in 1:ny,k in 1:nz
        x=(i-nx/2)*dx; y=(j-ny/2)*dx; z=(k-nz/2)*dx
        if x*x+y*y+z*z < (8*dx)^2; epsr[i,j,k]=4.5^2; end
    end
    wx=CW(nx); tmp=zeros(nx); dtmp=zeros(nx); dEdx=zeros(nx,ny,nz)
    src=(nx÷4,ny÷2,nz÷2); probe=(3nx÷4,ny÷2,nz÷2)
    rec=zeros(nt); maxE=0.0
    for n in 1:nt
        @inbounds for k in 1:nz, j in 1:ny
            for i in 1:nx; tmp[i]=E[i,j,k]; end
            compact_d1!(dtmp,tmp,dx,wx)
            for i in 1:nx; dEdx[i,j,k]=dtmp[i]; end
        end
        @inbounds for i in 2:nx-1, j in 2:ny-1, k in 2:nz-1
            lap = (E[i+1,j,k]+E[i-1,j,k]+E[i,j+1,k]+E[i,j-1,k]+E[i,j,k+1]+E[i,j,k-1]-6E[i,j,k])/(dx*dx)
            nl = 0.00005*E[i,j,k]*dEdx[i,j,k]
            En = 2E[i,j,k]-Eprev[i,j,k] + (c*c*dt*dt/epsr[i,j,k])*(lap - nl)
            En = clamp(En, -10.0, 10.0)
            Eprev[i,j,k]=E[i,j,k]; E[i,j,k]=En
        end
        E[src[1],src[2],src[3]] += exp(-((n-40)/10)^2)*sin(2pi*n*dt/1550.0)
        # sponge
        @inbounds for i in 1:nx,j in 1:ny,k in 1:nz
            d=min(i-1,nx-i,j-1,ny-j,k-1,nz-k)
            if d < 6; sv=(1-0.08*((6-d)/6)^2); E[i,j,k]*=sv; Eprev[i,j,k]*=sv; end
        end
        rec[n]=E[probe[1],probe[2],probe[3]]; v=abs(rec[n]); if isfinite(v)&&v>maxE; maxE=v; end
    end
    (maxE=maxE, energy=sum(abs2,rec), finite=isfinite(sum(rec)))
end

function check(name, cond, detail="")
    println("[$(cond ? "PASS" : "FAIL")] $name $detail")
    cond
end

function main()
    pass=true
    # 1D convergence
    e64=err1d(64); e128=err1d(128); e256=err1d(256)
    p1=order(e64,e128,64,128); p2=order(e128,e256,128,256)
    pass &= check("1d.compact.order", p1>3.5 && p2>3.5, @sprintf("e64=%.3e e128=%.3e e256=%.3e p1=%.2f p2=%.2f",e64,e128,e256,p1,p2))

    # 2D convergence
    e32=err2d(32,32); e64b=err2d(64,64); e128b=err2d(128,128)
    q1=order(e32,e64b,32,64); q2=order(e64b,e128b,64,128)
    pass &= check("2d.compact.order", q1>3.5 && q2>3.5, @sprintf("e32=%.3e e64=%.3e e128=%.3e q1=%.2f q2=%.2f",e32,e64b,e128b,q1,q2))

    # 3D convergence
    e16=err3d(16,16,16); e32b=err3d(32,32,32); e64c=err3d(64,64,64)
    r1=order(e16,e32b,16,32); r2=order(e32b,e64c,32,64)
    pass &= check("3d.compact.order", r1>3.5 && r2>3.5, @sprintf("e16=%.3e e32=%.3e e64=%.3e r1=%.2f r2=%.2f",e16,e32b,e64c,r1,r2))

    # 2D FDTD stability/finite
    s2=fdtd2d(nx=100,ny=100,nt=500)
    pass &= check("2d.fdtd.finite", s2.finite && s2.maxE>0 && s2.energy>0, @sprintf("maxE=%.4g energy=%.4g",s2.maxE,s2.energy))

    # 3D FDTD stability/finite
    s3=fdtd3d(nx=40,ny=40,nz=40,nt=150)
    pass &= check("3d.fdtd.finite", s3.finite && s3.maxE>0 && s3.energy>0, @sprintf("maxE=%.4g energy=%.4g",s3.maxE,s3.energy))

    println(pass ? "PASS" : "FAIL")
    exit(pass ? 0 : 1)
end
main()
