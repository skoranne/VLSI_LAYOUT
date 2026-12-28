# GPU Monte Carlo kernel for ebeam_mc.jl (requires CUDA.jl)
# - Launches nprimary electrons directly from written pixels (zero rejection loss / warp divergence)
# - PCG32 per-thread PRNG (64-bit state, zero-state immune, full 2^64 period)
# - Exact device-side atomic counters for nphonon, nphoton, nback
using CUDA

@inline function _pcg32_next(state::UInt64, inc::UInt64)
    old = state
    state = old * UInt64(6364136223846793005) + inc
    xorshifted = (((old >> 18) ⊻ old) >> 27) % UInt32
    rot = (old >> 59) % UInt32
    val = (xorshifted >> rot) | (xorshifted << ((UInt32(32) - rot) & UInt32(31)))
    return state, Float32(val >> 8) * Float32(5.9604645e-8)   # 2^-24, in [0, 1)
end

function _simulate_gpu_cuda(mask, x0, y0, nx, ny, pixel_nm, thickness_nm, nprimary, energy_keV, seed)
    nx_i = Int32(nx); ny_i = Int32(ny); nprimary_i = Int64(nprimary)
    x0f = Float32(x0); y0f = Float32(y0); pnm = Float32(pixel_nm); thick = Float32(thickness_nm); e0 = Float32(energy_keV)
    seed64 = UInt64(seed)
    dose_d = CUDA.zeros(Float32, nx, ny)
    phonon_d = CUDA.zeros(Float32, nx, ny)
    photon_d = CUDA.zeros(Float32, nx, ny)
    counts_d = CUDA.zeros(Int64, 3)   # [nphonon, nphoton, nback]
    # Compact list of written pixel coordinates (zero rejection sampling, 100% active warps)
    written = Int32[]
    @inbounds for j in 1:ny, i in 1:nx
        mask[i, j] != 0 && push!(written, Int32((j - 1) * nx + (i - 1)))
    end
    nwritten = Int32(length(written))
    if nwritten == Int32(0) || nprimary <= 0
        return zeros(Float64, nx, ny), zeros(Float64, nx, ny), zeros(Float64, nx, ny),
               (nphonon = 0, nphoton = 0, nback = 0)
    end
    written_d = CUDA.CuArray(written)

    function kernel!(dose, phonon, photon, counts, written_d, nwritten, nprimary, nx, ny, x0, y0, pixel_nm, thickness_nm, energy_keV, seed64)
        tid = Int32((blockIdx().x - 1) * blockDim().x + threadIdx().x)
        stride = Int64(gridDim().x) * Int64(blockDim().x)
        inc = (UInt64(tid % UInt32) << 1) | UInt64(1)
        st = (seed64 ⊻ (UInt64(tid % UInt32) * UInt64(0x9E3779B97F4A7C15))) + inc
        st, _ = _pcg32_next(st, inc)
        local_phn = Int64(0); local_pho = Int64(0); local_back = Int64(0)
        p = Int64(tid)
        while p <= nprimary
            st, rpick = _pcg32_next(st, inc)
            idx = unsafe_trunc(Int32, floor(rpick * Float32(nwritten))) + Int32(1)
            idx = idx < Int32(1) ? Int32(1) : (idx > nwritten ? nwritten : idx)
            lin = written_d[idx]
            ix = (lin % nx) + Int32(1)
            iy = (lin ÷ nx) + Int32(1)
            st, rx = _pcg32_next(st, inc)
            st, ry = _pcg32_next(st, inc)
            x = x0 + (Float32(ix) - 1.0f0 + rx) * pixel_nm
            y = y0 + (Float32(iy) - 1.0f0 + ry) * pixel_nm
            z = 0.0f0
            ux = 0.0f0; uy = 0.0f0; uz = 1.0f0; E = energy_keV
            steps = Int32(0)
            while E > 0.5f0 && z >= -50.0f0 && z <= thickness_nm + 50.0f0 && steps < Int32(2000)
                st, rr = _pcg32_next(st, inc)
                mfp = 8.0f0 + 0.15f0 * E
                s = -mfp * log(rr < 1.0f-12 ? 1.0f-12 : rr)
                x += s * ux; y += s * uy; z += s * uz
                st, rth = _pcg32_next(st, inc)
                st, rph = _pcg32_next(st, inc)
                cval = 1.0f0 - (0.002f0 * rth) / (E / 50.0f0 + 0.05f0)
                cval = cval < -1.0f0 ? -1.0f0 : (cval > 1.0f0 ? 1.0f0 : cval)
                phi = 6.283185307f0 * rph
                ct = cval; stt = sqrt(max(0.0f0, 1.0f0 - ct * ct)); cp = cos(phi); sp = sin(phi)
                auz = abs(uz)
                u2xy = ux * ux + uy * uy
                if auz < 0.999f0 && u2xy > 1.0f-12
                    nxv = -uy; nyv = ux
                    nl = sqrt(u2xy)
                    nxv /= nl; nyv /= nl
                    vx = nyv * uz; vy = -nxv * uz; vz = nxv * uy - nyv * ux
                    ux2 = ux * ct + (nxv * cp + vx * sp) * stt
                    uy2 = uy * ct + (nyv * cp + vy * sp) * stt
                    uz2 = uz * ct + (vz * sp) * stt
                    ux, uy, uz = ux2, uy2, uz2
                    if (steps & Int32(31)) == Int32(0)
                        invl = 1.0f0 / sqrt(max(1.0f-12, ux * ux + uy * uy + uz * uz))
                        ux *= invl; uy *= invl; uz *= invl
                    end
                else
                    ux = stt * cp; uy = stt * sp; uz = (uz < 0.0f0 ? -ct : ct)
                end
                st, re = _pcg32_next(st, inc)
                dE = 0.02f0 + 0.0015f0 * E + 0.02f0 * re
                dE = dE > E ? E : dE
                E -= dE
                phn = 0.65f0 * dE
                local_phn += Int64(1)
                st, rp = _pcg32_next(st, inc)
                pho = rp < 0.02f0 ? 0.10f0 * dE : 0.0f0
                if pho > 0.0f0; local_pho += Int64(1); end
                if isfinite(x) && isfinite(y)
                    ixp = unsafe_trunc(Int32, floor((x - x0) / pixel_nm)) + Int32(1)
                    iyp = unsafe_trunc(Int32, floor((y - y0) / pixel_nm)) + Int32(1)
                    if ixp >= Int32(1) && ixp <= nx && iyp >= Int32(1) && iyp <= ny
                        CUDA.@atomic dose[ixp, iyp] += dE
                        CUDA.@atomic phonon[ixp, iyp] += phn
                        if pho > 0.0f0; CUDA.@atomic photon[ixp, iyp] += pho; end
                    end
                end
                if z < 0.0f0
                    local_back += Int64(1)
                    break
                elseif z > thickness_nm
                    break
                end
                steps += Int32(1)
            end
            p += stride
        end
        CUDA.@atomic counts[1] += local_phn
        CUDA.@atomic counts[2] += local_pho
        CUDA.@atomic counts[3] += local_back
        return
    end
    threads = 256
    blocks = min(cld(Int(nprimary), threads), 2048)
    @cuda threads=threads blocks=blocks kernel!(dose_d, phonon_d, photon_d, counts_d, written_d, nwritten,
                                                nprimary_i, nx_i, ny_i, x0f, y0f, pnm, thick, e0, seed64)
    CUDA.synchronize()
    ch = Array(counts_d)
    return Array{Float64}(dose_d), Array{Float64}(phonon_d), Array{Float64}(photon_d),
           (nphonon = Int(ch[1]), nphoton = Int(ch[2]), nback = Int(ch[3]))
end
