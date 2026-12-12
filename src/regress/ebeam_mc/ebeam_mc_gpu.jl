# GPU Monte Carlo kernel for ebeam_mc.jl (requires CUDA.jl)
using CUDA

function _simulate_gpu_cuda(mask,x0,y0,nx,ny,pixel_nm,thickness_nm,nprimary,energy_keV,seed)
    nx_i=Int32(nx); ny_i=Int32(ny); nprimary_i=Int32(nprimary)
    x0f=Float32(x0); y0f=Float32(y0); pnm=Float32(pixel_nm); thick=Float32(thickness_nm); e0=Float32(energy_keV)
    seed32=UInt32(seed & 0xffffffff)
    dose_d = CUDA.zeros(Float32,nx,ny)
    phonon_d = CUDA.zeros(Float32,nx,ny)
    photon_d = CUDA.zeros(Float32,nx,ny)
    mask_d = CUDA.CuArray(UInt8.(mask))
    function kernel!(dose,phonon,photon,mask_d,nprimary,nx,ny,x0,y0,pixel_nm,thickness_nm,energy_keV,seed)
        tid = Int32((blockIdx().x-1) * blockDim().x + threadIdx().x)
        stride = Int32(gridDim().x * blockDim().x)
        st = UInt32((UInt64(seed) ⊻ (UInt64(UInt32(tid))*UInt64(0x9E3779B97F4A7C15))) & 0xffffffff)
        p = tid
        while p <= nprimary
            st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
            r1 = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
            st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
            r2 = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
            ix = Int32(floor(r1*Float32(nx))) + Int32(1)
            iy = Int32(floor(r2*Float32(ny))) + Int32(1)
            ix = ix < Int32(1) ? Int32(1) : (ix > nx ? nx : ix)
            iy = iy < Int32(1) ? Int32(1) : (iy > ny ? ny : iy)
            if mask_d[ix,iy] == UInt8(1)
                x = x0 + (Float32(ix)-0.5f0)*pixel_nm
                y = y0 + (Float32(iy)-0.5f0)*pixel_nm
                z = 0.0f0
                ux = 0.0f0; uy = 0.0f0; uz = 1.0f0; E = energy_keV
                steps = Int32(0)
                while E > 0.5f0 && z >= -50.0f0 && z <= thickness_nm + 50.0f0 && steps < Int32(2000)
                    st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
                    rr = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
                    mfp = 8.0f0 + 0.15f0*E
                    s = -mfp*log(rr < 1.0f-12 ? 1.0f-12 : rr)
                    x += s*ux; y += s*uy; z += s*uz
                    st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
                    rth = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
                    st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
                    rph = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
                    cval = 1.0f0 - (0.002f0*rth)/(E/50.0f0 + 0.05f0)
                    cval = cval < -1.0f0 ? -1.0f0 : (cval > 1.0f0 ? 1.0f0 : cval)
                    theta = acos(cval)
                    phi = 6.283185307f0*rph
                    ct = cos(theta); stt = sin(theta); cp = cos(phi); sp = sin(phi)
                    auz = abs(uz)
                    if auz < 0.999f0
                        nxv = -uy; nyv = ux; nzv = 0.0f0
                        nl = sqrt(nxv*nxv + nyv*nyv + nzv*nzv)
                        nxv /= nl; nyv /= nl; nzv /= nl
                        vx = nyv*uz - nzv*uy; vy = nzv*ux - nxv*uz; vz = nxv*uy - nyv*ux
                        ux2 = ux*ct + (nxv*cp + vx*sp)*stt
                        uy2 = uy*ct + (nyv*cp + vy*sp)*stt
                        uz2 = uz*ct + (nzv*cp + vz*sp)*stt
                        ux,uy,uz = ux2,uy2,uz2
                    else
                        ux = stt*cp; uy = stt*sp; uz = (uz < 0.0f0 ? -ct : ct)
                    end
                    st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
                    re = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
                    dE = 0.02f0 + 0.0015f0*E + 0.02f0*re
                    dE = dE > E ? E : dE
                    E -= dE
                    phn = 0.65f0*dE
                    st ⊻= st << UInt32(13); st ⊻= st >> UInt32(17); st ⊻= st << UInt32(5)
                    rp = Float32(st & UInt32(0x00ffffff)) / Float32(0x01000000)
                    pho = rp < 0.02f0 ? 0.10f0*dE : 0.0f0
                    ixp = Int32(floor((x-x0)/pixel_nm)) + Int32(1)
                    iyp = Int32(floor((y-y0)/pixel_nm)) + Int32(1)
                    if ixp >= Int32(1) && ixp <= nx && iyp >= Int32(1) && iyp <= ny
                        CUDA.@atomic dose[ixp,iyp] += dE
                        CUDA.@atomic phonon[ixp,iyp] += phn
                        CUDA.@atomic photon[ixp,iyp] += pho
                    end
                    if z < 0.0f0 || z > thickness_nm
                        break
                    end
                    steps += Int32(1)
                end
            end
            p += stride
        end
        return
    end
    threads=256
    blocks=min(cld(Int(nprimary),threads), 1024)
    @cuda threads=threads blocks=blocks kernel!(dose_d,phonon_d,photon_d,mask_d,nprimary_i,nx_i,ny_i,x0f,y0f,pnm,thick,e0,seed32)
    CUDA.synchronize()
    return Array{Float64}(dose_d), Array{Float64}(phonon_d), Array{Float64}(photon_d), (nphonon=Int(round(sum(Array(phonon_d) .> 0))), nphoton=Int(round(sum(Array(photon_d) .> 0))), nback=-1)
end
