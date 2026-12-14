#!/usr/bin/env julia
# 2D electrostatic capacitance extractor (FDM) for BEOL cross-sections.
# Solves Laplace/Poisson on uniform grid; computes C from field energy.
# GPU path: uses CUDA.jl when available (set USE_CUDA=1).
using Printf
using LinearAlgebra
using SparseArrays

const USE_CUDA = get(ENV,"USE_CUDA","0") == "1"
if USE_CUDA
    try
        using CUDA
        @info "CUDA available" CUDA.device()
    catch e
        @warn "CUDA requested but not available" e
    end
end

struct Mat
    name::String
    eps_r::Float64
end

function solve_laplace_fdm(eps::Matrix{Float64}, fixed::AbstractMatrix{Bool}, V::Matrix{Float64};
                           maxiter=20000, tol=1e-6, omega=1.8)
    nx, ny = size(V)
    # Red-black SOR (CPU). For GPU path, use CuArray stencil kernel.
    for it in 1:maxiter
        maxdv = 0.0
        for parity in (0,1)
            for j in 2:ny-1
                for i in 2:nx-1
                    if ((i+j) & 1) != parity; continue; end
                    fixed[i,j] && continue
                    e0 = eps[i,j]; er = eps[i+1,j]; el = eps[i-1,j]; eu = eps[i,j+1]; ed = eps[i,j-1]
                    ar = 0.5*(e0+er); al = 0.5*(e0+el); au = 0.5*(e0+eu); ad = 0.5*(e0+ed)
                    denom = ar+al+au+ad
                    denom == 0 && continue
                    vnew = (ar*V[i+1,j] + al*V[i-1,j] + au*V[i,j+1] + ad*V[i,j-1]) / denom
                    dv = vnew - V[i,j]
                    V[i,j] += omega*dv
                    maxdv = max(maxdv, abs(dv))
                end
            end
        end
        if it % 2000 == 0
            @printf("  iter=%d maxdv=%.3e\n", it, maxdv)
        end
        if maxdv < tol
            return V, it, maxdv
        end
    end
    return V, maxiter, NaN
end

function solve_laplace_gpu(eps::Matrix{Float64}, fixed::AbstractMatrix{Bool}, V::Matrix{Float64};
                           maxiter=40000, tol=1e-5, omega=1.6)
    if !(@isdefined(CUDA)) || !CUDA.functional()
        println("GPU not available, falling back to CPU")
        return solve_laplace_fdm(eps,fixed,V;maxiter=maxiter,tol=tol,omega=1.85)
    end
    nx,ny = size(V)
    eps_d = CuArray(Float32.(eps))
    fixed_d = CuArray(fixed)
    V_d = CuArray(Float32.(V))
    Vnew_d = copy(V_d)
    function jacobi_kernel!(Vnew, V, eps, fixed, nx, ny, omega)
        i = (blockIdx().x-1) * blockDim().x + threadIdx().x + 1
        j = (blockIdx().y-1) * blockDim().y + threadIdx().y + 1
        if i>=2 && i<=nx-1 && j>=2 && j<=ny-1
            if fixed[i,j]
                Vnew[i,j] = V[i,j]
            else
                e0=eps[i,j]; er=eps[i+1,j]; el=eps[i-1,j]; eu=eps[i,j+1]; ed=eps[i,j-1]
                ar=0.5f0*(e0+er); al=0.5f0*(e0+el); au=0.5f0*(e0+eu); ad=0.5f0*(e0+ed)
                denom = ar+al+au+ad
                vnew = denom==0 ? V[i,j] : (ar*V[i+1,j]+al*V[i-1,j]+au*V[i,j+1]+ad*V[i,j-1])/denom
                Vnew[i,j] = V[i,j] + Float32(omega)*(vnew - V[i,j])
            end
        end
        return nothing
    end
    threads = (16,16)
    blocks = (cld(nx,threads[1]), cld(ny,threads[2]))
    maxdv = Inf
    itdone = 0
    for it in 1:maxiter
        @cuda threads=threads blocks=blocks jacobi_kernel!(Vnew_d, V_d, eps_d, fixed_d, nx, ny, omega)
        V_d, Vnew_d = Vnew_d, V_d
        if it % 1000 == 0 || it == 1
            maxdv = maximum(abs.(V_d .- Vnew_d))
            if it % 2000 == 0
                @printf("  gpu iter=%d maxdv=%.3e\n", it, maxdv)
            end
            if maxdv < tol
                itdone = it
                break
            end
        end
        itdone = it
    end
    Vh = Float64.(Array(V_d))
    return Vh, itdone, Float64(maxdv)
end

function energy_capacitance(eps::Matrix{Float64}, V::Matrix{Float64}, dx::Float64)
    # U = 0.5 * eps0 * ∫ eps_r |E|^2 dA ; C = 2U / V^2 (V=1V)
    eps0 = 8.8541878128e-12
    nx, ny = size(V)
    U = 0.0
    for j in 2:ny-1
        for i in 2:nx-1
            ex = -(V[i+1,j]-V[i-1,j])/(2dx)
            ey = -(V[i,j+1]-V[i,j-1])/(2dx)
            U += 0.5*eps0*eps[i,j]*(ex*ex + ey*ey) * dx*dx
        end
    end
    C = 2U / 1.0^2  # F/m (per unit length in 2D)
    return C, U
end

function gauss_charge(eps::Matrix{Float64}, V::Matrix{Float64}, dx::Float64, mask::BitMatrix)
    # Q = eps0 * ∮ eps_r E·n dl around conductor mask boundary
    eps0 = 8.8541878128e-12
    nx, ny = size(V)
    Q = 0.0
    for j in 2:ny-1, i in 2:nx-1
        mask[i,j] || continue
        for (di,dj) in ((1,0),(-1,0),(0,1),(0,-1))
            ni,nj = i+di, j+dj
            if !mask[ni,nj]
                eavg = 0.5*(eps[i,j]+eps[ni,nj])
                En = -(V[ni,nj]-V[i,j])/dx # outward normal from conductor
                Q += eps0*eavg*En*dx
            end
        end
    end
    return Q
end

# SKY130-like 2D cross-section: two met1 wires over ground.
# Units: meters internally.
function demo_sky130_two_lines(; nx=401, ny=301)
    um = 1e-6
    # geometry (from SKY130 stack: met1 thickness 0.35um)
    W = 0.5*um; T = 0.35*um; S = 0.5*um; H = 0.36*um # height above ground (dielectric)
    boxW = 6.0*um; boxH = 3.0*um
    dx = boxW/(nx-1)
    eps0r = 1.0; eps_sio2 = 3.9
    eps = fill(eps_sio2, nx, ny)
    fixed = falses(nx, ny)
    V = zeros(nx, ny)
    cond1 = falses(nx, ny)
    cond2 = falses(nx, ny)

    # ground at bottom
    for i in 1:nx; fixed[i,1]=true; V[i,1]=0.0; end
    # top Neumann approximated by fixed far-field 0 for simplicity
    for i in 1:nx; fixed[i,ny]=true; V[i,ny]=0.0; end
    for j in 1:ny; fixed[1,j]=true; V[1,j]=0.0; fixed[nx,j]=true; V[nx,j]=0.0; end

    # conductor positions
    x1c = boxW/2 - S/2 - W/2; x2c = boxW/2 + S/2 + W/2
    yb = H; yt = H+T
    function in_rect(x,y,xc,w,y0,y1)
        return (x >= xc-w/2 && x <= xc+w/2 && y >= y0 && y <= y1)
    end
    for j in 1:ny, i in 1:nx
        x = (i-1)*dx; y = (j-1)*dx
        if in_rect(x,y,x1c,W,yb,yt)
            fixed[i,j]=true; V[i,j]=1.0; cond1[i,j]=true; eps[i,j]=1e6
        elseif in_rect(x,y,x2c,W,yb,yt)
            fixed[i,j]=true; V[i,j]=0.0; cond2[i,j]=true; eps[i,j]=1e6
        end
        # air above some height
        if y > H + T + 1.5*um
            eps[i,j] = eps0r
        end
    end

    println("grid nx=$nx ny=$ny dx=$(dx/um)um box=$(boxW/um)x$(boxH/um)um")
    println("cond1 V=1.0 at x=$(x1c/um)um cond2 V=0.0 at x=$(x2c/um)um W=$(W/um)um T=$(T/um)um S=$(S/um)um H=$(H/um)um eps_r=$eps_sio2")
    use_gpu = get(ENV,"USE_CUDA","0") == "1"
    if use_gpu
        println("solving on GPU (CUDA)")
        V, it, maxdv = solve_laplace_gpu(eps, fixed, V; maxiter=80000, tol=1e-5, omega=1.0)
    else
        println("solving on CPU (SOR)")
        V, it, maxdv = solve_laplace_fdm(eps, fixed, V; maxiter=40000, tol=1e-5, omega=1.85)
    end
    Cenergy, U = energy_capacitance(eps, V, dx)
    Q1 = gauss_charge(eps, V, dx, cond1)
    Q2 = gauss_charge(eps, V, dx, cond2)
    Cgauss = Q1/1.0
    # analytical parallel plate reference (very rough) Cpp = eps0*eps_r*W/H
    eps0 = 8.8541878128e-12
    Cpp = eps0*eps_sio2*W/H
    println(@sprintf("iters=%d maxdv=%.3e", it, maxdv))
    println(@sprintf("U=%.6e J/m", U))
    println(@sprintf("C_energy=%.6e F/m (%.6f fF/um)", Cenergy, Cenergy*1e15/1e6))
    println(@sprintf("Q1=%.6e C/m Q2=%.6e C/m C_gauss(Q1/V)=%.6e F/m (%.6f fF/um)", Q1, Q2, Cgauss, Cgauss*1e15/1e6))
    println(@sprintf("C_parallel_plate_ref=%.6e F/m (%.6f fF/um)", Cpp, Cpp*1e15/1e6))
    return (Cenergy=Cenergy, Cgauss=Cgauss, Cpp=Cpp, Q1=Q1, Q2=Q2, it=it, maxdv=maxdv)
end

function main()
    res = demo_sky130_two_lines()
    open("/tmp/rc_cap2d_result.txt","w") do io
        for k in propertynames(res)
            println(io, "$(k)=$(getproperty(res,k))")
        end
    end
    println("wrote /tmp/rc_cap2d_result.txt")
end

main()
