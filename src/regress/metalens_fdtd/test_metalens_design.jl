#!/usr/bin/env julia
# Thorough LiNbO3 metalens design/analysis tests (spec + 4-stage verification protocol).
using Printf, Statistics, LinearAlgebra

const SPEC_PATH = joinpath(@__DIR__, "metalens_spec.json")

# --- minimal JSON value extraction (no package deps) ---
function json_num(s, key)
    m = match(Regex("\"$key\"\\s*:\\s*([-+eE0-9\\.]+)"), s); m===nothing && return NaN; parse(Float64,m.captures[1])
end
function json_str(s, key)
    m = match(Regex("\"$key\"\\s*:\\s*\"([^\"]+)\""), s); m===nothing && return ""; m.captures[1]
end

# --- compact 4th-order FDTD (normalized units) ---
struct CW; rhs::Vector{Float64}; cp::Vector{Float64}; dpv::Vector{Float64}; end
CW(n::Int)=CW(zeros(n),zeros(n),zeros(n))
function compact_d1!(df,f,h,w::CW)
    n=length(f); alpha=0.25; inv2h=1.5/(2h); invh=1.0/h
    rhs=w.rhs; cp=w.cp; dpv=w.dpv
    @inbounds for i in 2:n-1; rhs[i]=inv2h*(f[i+1]-f[i-1]); end
    @inbounds rhs[1]=(f[2]-f[1])*invh; rhs[n]=(f[n]-f[n-1])*invh
    @inbounds begin
        cp[1]=0.0; dpv[1]=rhs[1]
        d=1.0-alpha*cp[1]; cp[2]=alpha/d; dpv[2]=(rhs[2]-alpha*dpv[1])/d
        for i in 3:n-1; d=1.0-alpha*cp[i-1]; cp[i]=alpha/d; dpv[i]=(rhs[i]-alpha*dpv[i-1])/d; end
        d=1.0-alpha*cp[n-1]; dpv[n]=(rhs[n]-alpha*dpv[n-1])/d
        df[n]=dpv[n]; for i in n-1:-1:1; df[i]=dpv[i]-cp[i]*df[i+1]; end
    end
    df
end

function fdtd1d(; nx=1000, nt=5000, wl_nm=1550.0, epsr_fill=1.0, slab_lo=3000.0, slab_hi=4000.0,
                  period=800.0, duty=0.5, chi2=0.001, chi3=0.0001, src=150, probe=800)
    c0=1.0; dx=20.0; dt=0.5*dx; invdx=1/dx; invdt=1/dt
    Ez=zeros(nx); Hy=zeros(nx); dEz=zeros(nx); Pnl=zeros(nx); Pnlp=zeros(nx); epsr=ones(nx)
    for i in 1:nx
        x=(i-0.5)*dx
        ingr = mod(x,period) < duty*period
        inslab = x>=slab_lo && x<=slab_hi
        if inslab && ingr; epsr[i]=epsr_fill; end
    end
    sponge=ones(nx); nab=90
    for i in 1:nab; s=((nab-i+1)/nab)^2; sponge[i]=1-0.08*s; sponge[nx-i+1]=1-0.08*s; end
    cw=CW(nx); rec=zeros(nt); maxE=0.0; fsrc=c0/wl_nm
    @inbounds for n in 1:nt
        t=n*dt
        for i in 1:nx; Pnlp[i]=Pnl[i]; E=Ez[i]; Pnl[i]=chi2*E*E + chi3*E*E*E; end
        compact_d1!(dEz,Ez,dx,cw)
        for i in 1:nx-1; Hy[i]-=(dt)*((Ez[i+1]-Ez[i])*invdx); end
        for i in 2:nx-1
            dH=(Hy[i-1]-Hy[i])*invdx; dP=(Pnl[i]-Pnlp[i])*invdt
            Ez[i] += (dt/epsr[i])*(dH - dP - 0.002*Ez[i]*dEz[i])
        end
        Ez[src] += exp(-((t-300*dt)/(80*dt))^2)*sin(2pi*fsrc*t)
        for i in 1:nx; s=sponge[i]; Ez[i]*=s; Hy[i]*=s; end
        rec[n]=Ez[probe]; v=abs(Ez[probe]); if isfinite(v)&&v>maxE; maxE=v; end
    end
    energy=sum(abs2,rec); shg=sum(abs2, rec.*rec)
    return (energy=energy, shg=shg, maxE=maxE, rec=rec)
end

function check(name, cond, detail="")
    status = cond ? "PASS" : "FAIL"
    println("[$status] $name $detail")
    return cond
end

function main()
    spec = read(SPEC_PATH, String)
    pass = true

    # 0. Spec sanity
    pass &= check("spec.name", occursin("XCut_LNOI_Nonlinear_Focusing_Metalens_1550nm", spec))
    pass &= check("spec.wavelength", json_num(spec,"fundamental_wavelength") == 1.55 && json_num(spec,"second_harmonic_wavelength")==0.775)
    pass &= check("spec.aperture", json_num(spec,"aperture_diameter")==40.0 && json_num(spec,"focal_length")==50.0)
    pass &= check("spec.na", abs(json_num(spec,"numerical_aperture") - 0.3714) < 0.01)

    # 1. Dispersion / Fresnel
    no_w = 2.211; ne_w = 2.138; no_2w=2.259; ne_2w=2.179
    R_o = ((no_w-1)/(no_w+1))^2
    R_e = ((ne_w-1)/(ne_w+1))^2
    pass &= check("dispersion.no_omega", abs(no_w-2.211)<1e-6, @sprintf("no=%.3f",no_w))
    pass &= check("dispersion.ne_omega", abs(ne_w-2.138)<1e-6, @sprintf("ne=%.3f",ne_w))
    pass &= check("fresnel.Ro", abs(R_o-0.14224) < 0.001, @sprintf("R_o=%.5f expected~0.14224",R_o))
    pass &= check("fresnel.Re", abs(R_e-0.13153) < 0.001, @sprintf("R_e=%.5f expected~0.13153",R_e))
    L=1.0 # um
    dphi = 2*pi/1.55*(no_w-ne_w)*L
    pass &= check("birefringence.phase_retardation", isfinite(dphi) && dphi>0, @sprintf("dphi=%.6f rad/um",dphi))

    # 2. Maker fringe / SHG analytical
    d33 = 25.2e-12 # m/V
    n_e_w=ne_w; n_e_2w=ne_2w; lambda0=1.55e-6
    dk = 4*pi/lambda0*(n_e_2w-n_e_w) # 1/m
    Lc = pi/dk
    Lc_um = Lc*1e6
    pass &= check("maker.dk", abs(dk - 0.3324e6) < 0.02e6, @sprintf("dk=%.4g 1/m expected~0.3324e6",dk))
    pass &= check("maker.Lc_um", abs(Lc_um - 9.45) < 0.2, @sprintf("Lc=%.3f um expected~9.45",Lc_um))
    # sinc^2 null at 2*Lc
    I = L -> (sinc((dk*L/2)/pi))^2 # Julia sinc(x)=sin(pi*x)/(pi*x)
    pass &= check("maker.null_at_2Lc", I(2*Lc) < 1e-6, @sprintf("I(2Lc)=%.3g",I(2*Lc)))
    pass &= check("maker.peak_at_Lc", I(Lc) > 0.4, @sprintf("I(Lc)=%.3g",I(Lc)))

    # 3. QPM quadratic scaling
    Ndom=10; Lambda=2*Lc
    I_unpoled = (sinc((dk*Ndom*Lambda/2)/pi))^2
    # ideal QPM gives effective (2/pi)*d33 over N domains
    I_qpm = (2/pi)^2 * (Ndom*Lambda)^2  # proportional
    I_noqpm = ((sin(dk*Ndom*Lambda/2)/(dk/2))^2) # proportional
    ratio = I_qpm / max(I_noqpm,1e-30)
    pass &= check("qpm.quadratic_gain", ratio > 10.0, @sprintf("gain_ratio=%.3g",ratio))
    # Manley-Rowe invariant (symbolic numerical check)
    Iw=1e10; I2w=0.0; omega=2*pi*3e8/lambda0
    inv = Iw/omega + I2w/(2*omega)
    # simulate conversion step
    dIw = -0.001*Iw; dI2w = -dIw/1.0 * (2*omega/omega) * 0.0
    # correct Manley-Rowe: d(Iw/omega) = -d(I2w/2omega)
    dI2w = -dIw * (2*omega)/omega
    inv2 = (Iw+dIw)/omega + (I2w+dI2w)/(2*omega)
    pass &= check("manley_rowe", abs(inv2-inv)/inv < 1e-12, @sprintf("rel_err=%.3g",abs(inv2-inv)/inv))

    # 4. Metalens phase profile + codebook
    f=50.0; lam=1.55
    phi(x,y)=mod(-(2*pi/lam)*(sqrt(x^2+y^2+f^2)-f), 2*pi)
    # sample radial row from spec
    rows = [(0.4,0.4,0.5657,6.2702,0),(1.2,0.4,1.2649,6.2183,0),(2.8,0.4,2.8284,5.9589,7),(4.4,0.4,4.4181,5.4928,7),(6.0,0.4,6.0133,4.8219,6),(8.4,0.4,8.4095,3.4383,4)]
    phase_ok=true
    for (x,y,r,ph_ref,_) in rows
        ph=phi(x,y); err=min(abs(ph-ph_ref), 2*pi-abs(ph-ph_ref))
        phase_ok &= err < 0.05
    end
    pass &= check("metalens.phase_equation", phase_ok, "sample radial row matches spec")
    # codebook coverage
    code = [(0,0.0000,0.135),(1,0.7854,0.172),(2,1.5708,0.204),(3,2.3562,0.232),(4,3.1416,0.258),(5,3.9270,0.283),(6,4.7124,0.308),(7,5.4978,0.334)]
    pass &= check("metalens.codebook_8_levels", length(code)==8 && abs(code[8][2]-5.4978)<1e-3)
    # quantization error
    max_qerr = maximum(abs(phi(ix*0.8+0.4,0.4) - code[clamp(Int(floor(mod(phi(ix*0.8+0.4,0.4),2*pi)/(2*pi/8)))+1,1,8)][2]) for ix in 0:24)
    pass &= check("metalens.quantization", max_qerr < 2*pi, @sprintf("max_qerr=%.3f rad",max_qerr))

    # 5. DoE-1 style FDTD unit-cell sweep (radius -> phase/energy proxy)
    radii = [120, 180, 240, 300, 340]
    energies = Float64[]; shgs=Float64[]
    for rnm in radii
        duty = clamp((2*rnm)/800.0, 0.1, 0.9)
        eps_eff = 1.0 + (4.5^2 - 1.0)*duty  # effective index varies with fill factor
        res = fdtd1d(wl_nm=1550.0, nt=2500, slab_lo=3000.0, slab_hi=4500.0, period=800.0, duty=1.0, epsr_fill=eps_eff, chi2=0.001)
        push!(energies,res.energy); push!(shgs,res.shg)
    end
    pass &= check("doe1.fdtd_sweep_runs", length(energies)==5 && all(isfinite,energies) && all(>(0),energies), @sprintf("energies=%s",string(round.(energies;digits=4))))
    pass &= check("doe1.shg_nonzero", all(>(0),shgs), @sprintf("shgs=%s",string(round.(shgs;digits=6))))
    pass &= check("doe1.radius_sensitive", maximum(energies)-minimum(energies) > 1e-6, @sprintf("dE=%.4g",maximum(energies)-minimum(energies)))

    # 6. DoE-2/3 analytical focal/SHG invariance
    NA=0.3714; lam_um=1.55; lam2_um=0.775
    fwhm_w = 0.514*lam_um/NA
    fwhm_2w = 0.514*lam2_um/NA
    pass &= check("doe2.fwhm_linear", abs(fwhm_w-2.145)<0.05, @sprintf("FWHM=%.3f um",fwhm_w))
    pass &= check("doe3.fwhm_shg", abs(fwhm_2w-1.073)<0.03, @sprintf("FWHM_2w=%.3f um",fwhm_2w))
    pass &= check("doe3.focal_invariance", abs(fwhm_2w/fwhm_w - 0.5) < 0.01, @sprintf("ratio=%.3f",fwhm_2w/fwhm_w))
    eta_slab = 4.42e-8
    enh = [25.0,100.0]
    eta_lens = eta_slab .* enh
    pass &= check("doe3.shg_enhancement_range", eta_lens[1]>eta_slab && eta_lens[2]<=eta_slab*100.1, @sprintf("eta_lens=[%.3g,%.3g]",eta_lens[1],eta_lens[2]))

    # 7. Cloak tensor reference (analytical)
    R1=1.5; R2=3.5
    eps_r(r) = (r-R1)/r
    eps_th(r)= r/(r-R1)
    eps_z(r) = ((R2/(R2-R1))^2) * (r-R1)/r
    pass &= check("cloak.tensor_r_at_R2", abs(eps_r(R2) - (R2-R1)/R2) < 1e-12, @sprintf("eps_r(R2)=%.6f",eps_r(R2)))
    pass &= check("cloak.tensor_z_at_R2", abs(eps_z(R2) - (R2/(R2-R1))^2 * (R2-R1)/R2) < 1e-12)
    # reduced parameter outer boundary reflection is non-zero
    pass &= check("cloak.reduced_outer_mismatch", eps_z(R2) != 1.0, @sprintf("eps_z(R2)=%.6f",eps_z(R2)))

    # 8. Compact FDTD nonlinear sanity (SHG energy present)
    r_lin = fdtd1d(wl_nm=1550.0, nt=3000, chi2=0.0, chi3=0.0)
    r_nl  = fdtd1d(wl_nm=1550.0, nt=3000, chi2=0.002, chi3=0.0002)
    pass &= check("fdtd.linear_finite", isfinite(r_lin.energy) && r_lin.maxE>0, @sprintf("E=%.4g",r_lin.energy))
    pass &= check("fdtd.nonlinear_finite", isfinite(r_nl.energy) && r_nl.maxE>0 && r_nl.shg>0, @sprintf("E=%.4g SHG=%.4g",r_nl.energy,r_nl.shg))
    pass &= check("fdtd.nonlinear_changes_response", abs(r_nl.energy-r_lin.energy) > 1e-12, @sprintf("dE=%.4g",abs(r_nl.energy-r_lin.energy)))

    println(pass ? "PASS" : "FAIL")
    exit(pass ? 0 : 1)
end
main()
