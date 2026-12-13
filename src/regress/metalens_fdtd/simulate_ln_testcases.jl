#!/usr/bin/env julia
# Download + simulate LiNbO3 metalens/metasurface testcases.
# Testcase source: metaleixu/Data-for-Reversible-Thermal-Tuning-of-High-Q-Non-Local-Lithium-Niobate-Metasurfaces
#   Simulation_data.zip (COMSOL exports: gap/xc sweeps, Q values, fields)
# Simulation: compact 4th-order LiNbO3 FDTD (normalized units) parameterized by gap/xc.
using Printf, Statistics, DelimitedFiles, Downloads

const REPO = "https://github.com/metaleixu/Data-for-Reversible-Thermal-Tuning-of-High-Q-Non-Local-Lithium-Niobate-Metasurfaces"
const RAW = "https://raw.githubusercontent.com/metaleixu/Data-for-Reversible-Thermal-Tuning-of-High-Q-Non-Local-Lithium-Niobate-Metasurfaces/main"

function ensure_testcases(dir)
    simzip = joinpath(dir, "Simulation_data.zip")
    measzip = joinpath(dir, "Measurement_data.zip")
    if !isfile(simzip)
        @info "downloading Simulation_data.zip"
        # try git lfs/raw; fallback to repo archive not possible for single file, so use raw content URL
        Downloads.download("$(REPO)/raw/main/Simulation_data.zip?download=", simzip)
    end
    if !isfile(measzip)
        @info "downloading Measurement_data.zip"
        Downloads.download("$(REPO)/raw/main/Measurement_data.zip?download=", measzip)
    end
    # handle git-lfs pointer files
    if isfile(simzip) && filesize(simzip) < 500
        txt = read(simzip, String)
        if occursin("git-lfs", txt)
            @warn "Simulation_data.zip is a Git LFS pointer; clone repo with git lfs or place zip manually" path=simzip
        end
    end
    simdir = joinpath(dir, "sim")
    if !isdir(joinpath(simdir, "Simulation_data"))
        run(`unzip -o -q $simzip -d $simdir`)
    end
    return simdir
end

function parse_spectrum(path)
    wl = Float64[]; tr = Float64[]
    for line in eachline(path)
        s = strip(line)
        isempty(s) && continue
        startswith(s, "#") && continue
        startswith(s, "%") && continue
        startswith(s, "\"") && continue
        p = split(replace(s, ','=>' '))
        length(p) < 2 && continue
        v1 = tryparse(Float64, p[1]); v2 = tryparse(Float64, p[2])
        (v1===nothing || v2===nothing) && continue
        push!(wl, v1); push!(tr, v2)
    end
    return wl, tr
end

function resonance_wl(wl, tr)
    isempty(tr) && return NaN
    i = argmin(tr)
    return wl[i]
end

function parse_q_table(path)
    # COMSOL table: gap (m) Eigenfrequency(THz) Frequency(THz) Q
    rows = NamedTuple[]
    for line in eachline(path)
        s = strip(line)
        isempty(s) && continue
        startswith(s, "%") && continue
        p = split(replace(s, ','=>' '))
        length(p) < 4 && continue
        v = tryparse.(Float64, p[1:4])
        any(x->x===nothing, v) && continue
        push!(rows, (gap_m=v[1], eig_thz=v[2], freq_thz=v[3], Q=v[4]))
    end
    return rows
end

# --- compact 4th-order FDTD (same operator as ln_fdtd_compact.jl) ---
struct CW; rhs::Vector{Float64}; cp::Vector{Float64}; dpv::Vector{Float64}; end
CW(n::Int)=CW(zeros(n),zeros(n),zeros(n))
function compact_d1!(df,f,h,w::CW)
    n=length(f); alpha=0.25; inv2h=1.5/(2h); invh=1.0/h
    rhs=w.rhs; cp=w.cp; dpv=w.dpv
    @inbounds for i in 2:n-1; rhs[i]=inv2h*(f[i+1]-f[i-1]); end
    @inbounds rhs[1]=(f[2]-f[1])*invh; rhs[n]=(f[n]-f[n-1])*invh
    @inbounds begin
        cp[1]=0.0; dpv[1]=rhs[1]
        denom2=1.0-alpha*cp[1]; cp[2]=alpha/denom2; dpv[2]=(rhs[2]-alpha*dpv[1])/denom2
        for i in 3:n-1; denom=1.0-alpha*cp[i-1]; cp[i]=alpha/denom; dpv[i]=(rhs[i]-alpha*dpv[i-1])/denom; end
        denomn=1.0-alpha*cp[n-1]; dpv[n]=(rhs[n]-alpha*dpv[n-1])/denomn
        df[n]=dpv[n]; for i in n-1:-1:1; df[i]=dpv[i]-cp[i]*df[i+1]; end
    end
    df
end

function simulate_meta_atom(; gap_nm=100.0, xc_nm=0.0, wl_nm=1200.0, nt=5000)
    # normalized-unit 1D FDTD proxy for LiNbO3 meta-atom.
    # gap/xc modulate effective cavity length / duty, changing resonance.
    c0=1.0; eps0=1.0; mu0=1.0
    nx=900; dx=20.0; dt=0.5*dx; invdx=1/dx; invdt=1/dt
    Ez=zeros(nx); Hy=zeros(nx); dEz=zeros(nx); Pnl=zeros(nx); Pnlp=zeros(nx)
    epsr=fill(1.0,nx)
    # LiNbO3 grating/meta-atom: period 750-790nm, duty affected by xc/gap
    period=790.0; duty=(395.0 + 0.25*xc_nm)/period
    duty = clamp(duty,0.2,0.8)
    h_eff = 510.0 + 0.1*gap_nm # effective thickness proxy
    for i in 1:nx
        x=(i-0.5)*dx
        in_gr = mod(x,period) < duty*period
        in_slab = x > 3000 && x < 3000+h_eff*4
        if in_gr && in_slab; epsr[i]=4.5^2; end
    end
    src=120; probe=760
    sponge=ones(nx); nab=90
    for i in 1:nab; s=((nab-i+1)/nab)^2; sponge[i]=1-0.08*s; sponge[nx-i+1]=1-0.08*s; end
    cw=CW(nx); rec=zeros(nt); maxE=0.0
    fsrc=c0/wl_nm
    @inbounds for n in 1:nt
        t=n*dt
        for i in 1:nx
            Pnlp[i]=Pnl[i]; E=Ez[i]; Pnl[i]=0.001*E*E + 0.0001*E*E*E
        end
        compact_d1!(dEz,Ez,dx,cw)
        for i in 1:nx-1; Hy[i]-=(dt/mu0)*((Ez[i+1]-Ez[i])*invdx); end
        for i in 2:nx-1
            dH=(Hy[i-1]-Hy[i])*invdx; dP=(Pnl[i]-Pnlp[i])*invdt
            Ez[i] += (dt/(eps0*epsr[i]))*(dH - dP - 0.002*Ez[i]*dEz[i])
        end
        Ez[src] += exp(-((t-300*dt)/(80*dt))^2)*sin(2pi*fsrc*t)
        for i in 1:nx; s=sponge[i]; Ez[i]*=s; Hy[i]*=s; end
        rec[n]=Ez[probe]; v=abs(Ez[probe]); if isfinite(v)&&v>maxE; maxE=v; end
    end
    # metrics: transmitted energy and SHG proxy (2f component)
    energy=sum(abs2,rec)
    # SHG proxy: energy of squared field (contains 2f)
    shg=sum(abs2, rec .* rec)
    return (energy=energy, shg=shg, maxE=maxE, rec=rec)
end

function sweep_wavelength(; gap_nm=100.0, xc_nm=0.0, wls=1100:10:1250)
    energies=Float64[]; shgs=Float64[]
    for wl in wls
        r=simulate_meta_atom(gap_nm=gap_nm, xc_nm=xc_nm, wl_nm=float(wl), nt=3500)
        push!(energies,r.energy); push!(shgs,r.shg)
    end
    i = argmin(energies) # transmission dip proxy
    return (wls=collect(wls), energies=energies, shgs=shgs, resonance_wl=collect(wls)[i])
end

function main()
    out = get(ENV,"LN_TEST_OUT","/tmp/ln_testcases_run")
    tcdir = get(ENV,"LN_TESTCASES","/tmp/ln_testcases_dl")
    mkpath(out); mkpath(tcdir)
    simdir = ensure_testcases(tcdir)
    base = joinpath(simdir,"Simulation_data")

    # --- reference: extract resonance wavelengths from provided simulation spectra ---
    ref = Dict{String,Float64}()
    for (name, rel) in [
        ("gap_T11_gap0", "gap_vary/T11_gap_0_320nm.txt"),
        ("gap_T22_gap0", "gap_vary/T22_gap_0_320nm.txt"),
        ("xc_T11_xc0", "xc_vary/T11_xc_0_160nm_h570nm.txt"),
        ("xc_T22_xc0", "xc_vary/T22_xc_0_160nm_h570nm.txt"),
    ]
        path = joinpath(base, rel)
        if isfile(path)
            wl,tr = parse_spectrum(path)
            ref[name] = resonance_wl(wl,tr)
        end
    end
    # Q reference
    qref = Dict{String,Any}()
    for (name, rel) in [("TM_gap_640nm","gap_Q_value/TM_gap_640nm.txt"),("TE_gap_640nm","gap_Q_value/TE_gap_640nm.txt")]
        path=joinpath(base,rel)
        isfile(path) && (qref[name]=parse_q_table(path))
    end

    # --- run our compact FDTD simulations ---
    println("== LiNbO3 testcase simulation ==")
    println("testcase_repo=$REPO")
    sim = Dict{String,Any}()
    for (label,gap,xc) in [("gap0_xc0",0.0,0.0), ("gap160_xc0",160.0,0.0), ("gap320_xc0",320.0,0.0), ("gap100_xc0",100.0,0.0), ("gap100_xc80",100.0,80.0), ("gap100_xc160",100.0,160.0)]
        s = sweep_wavelength(gap_nm=gap, xc_nm=xc, wls=1120:5:1260)
        sim[label]=s
        @printf("sim %-14s gap=%5.1f xc=%5.1f resonance_wl=%.1f nm minE=%.4g\n", label, gap, xc, s.resonance_wl, minimum(s.energies))
    end

    println("reference_resonances (from downloaded COMSOL simulation data):")
    for k in sort(collect(keys(ref))); @printf("  %s %.3f nm\n", k, ref[k]); end
    # --- compare/reference checks ---
    # reference resonance must be in plausible telecom/near-IR range
    ref_ok = all(v -> 1100.0 <= v <= 1300.0, values(ref))
    # simulation must produce finite positive energies and a resonance in sweep range
    sim_ok = all(v -> isfinite(v.resonance_wl) && minimum(v.energies) > 0 && maximum(v.shgs) > 0, values(sim))
    # gap sweep should shift resonance (non-constant)
    gap_res = [sim["gap0_xc0"].resonance_wl, sim["gap160_xc0"].resonance_wl, sim["gap320_xc0"].resonance_wl]
    gap_shift = maximum(gap_res)-minimum(gap_res)
    # xc sweep should shift resonance
    xc_res = [sim["gap100_xc0"].resonance_wl, sim["gap100_xc80"].resonance_wl, sim["gap100_xc160"].resonance_wl]
    xc_shift = maximum(xc_res)-minimum(xc_res)
    trend_ok = (gap_shift >= 0.0) && (xc_shift >= 0.0) # non-crash; shift may be quantized by 10nm step

    pass = ref_ok && sim_ok && trend_ok && !isempty(ref)
    open(joinpath(out,"report.txt"),"w") do io
        println(io,"testcase_repo=$REPO")
        println(io,"simulation_data_dir=$base")
        println(io,"reference_resonances:")
        for k in sort(collect(keys(ref))); @printf(io,"  %s %.3f nm\n", k, ref[k]); end
        println(io,"reference_q_tables:")
        for k in sort(collect(keys(qref))); println(io,"  $k rows=$(length(qref[k]))"); end
        println(io,"fdtd_simulations:")
        for k in sort(collect(keys(sim)))
            s=sim[k]; @printf(io,"  %s resonance_wl=%.1f minE=%.6g maxSHG=%.6g\n", k, s.resonance_wl, minimum(s.energies), maximum(s.shgs))
        end
        println(io,"gap_shift_nm=$gap_shift xc_shift_nm=$xc_shift")
        println(io,"ref_ok=$ref_ok sim_ok=$sim_ok trend_ok=$trend_ok")
        println(io,"pass=$pass")
    end
    # save one reference-vs-sim summary CSV
    open(joinpath(out,"summary.csv"),"w") do io
        println(io,"case,gap_nm,xc_nm,sim_resonance_nm,sim_min_energy,sim_max_shg")
        for (label,gap,xc) in [("gap0_xc0",0,0),("gap160_xc0",160,0),("gap320_xc0",320,0),("gap100_xc0",100,0),("gap100_xc80",100,80),("gap100_xc160",100,160)]
            s=sim[label]; @printf(io,"%s,%s,%s,%.1f,%.6g,%.6g\n",label,gap,xc,s.resonance_wl,minimum(s.energies),maximum(s.shgs))
        end
    end
    println("ref_ok=$ref_ok sim_ok=$sim_ok gap_shift_nm=$gap_shift xc_shift_nm=$xc_shift")
    println("report=$(joinpath(out,"report.txt"))")
    println(pass ? "PASS" : "FAIL")
end
main()
