# Finite-difference mode solvers on the Yee positions of a source/monitor plane, so the
# modal fields are sampled exactly where the FDTD fields live.
#   * 1D (2D simulations, x-normal line along y):
#       :TE  (Hz, Ey in plane; E ⟂ z) — the in-plane TE of a 2.5D effective-index model
#       :TM  (Ez, Hy)                 — E out of plane (e.g. x–z grating cross-sections)
#   * 2D cross-section (3D simulations, x-normal plane): semi-vectorial quasi-TE (Ey major).
# All return `Mode` with the transverse field profiles on the plane, normalised so that
# N = ∫ (E × H*)·x̂ dA = 1 (in grid units: sum × Δ^(d-1)).

"Mode on an x-normal plane. Arrays are (ny, nz) at the Yee transverse positions."
struct Mode
    neff::Float64
    f::Float64
    Ey::Matrix{ComplexF64}   # at Ey positions (y half, z int)
    Ez::Matrix{ComplexF64}   # at Ez positions (y int, z half)
    Hy::Matrix{ComplexF64}   # at Ez positions (paired with Ez)
    Hz::Matrix{ComplexF64}   # at Ey positions (paired with Ey)
end

"Overlap ∫(a_E × b_H)·x̂ = Σ (Ey_a Hz_b - Ez_a Hy_b) over the plane (no Δ factor)."
cross_x(Ey, Ez, Hy, Hz) = sum(Ey .* Hz) - sum(Ez .* Hy)

function _normalize(m::Mode, dA)
    N = real(cross_x(m.Ey, m.Ez, conj.(m.Hy), conj.(m.Hz))) * dA
    s = 1 / sqrt(abs(N))
    Mode(m.neff, m.f, m.Ey .* s, m.Ez .* s, m.Hy .* s, m.Hz .* s)
end

using LinearAlgebra, SparseArrays

"""
    mode_1d(epsx, epsy, epsz, dx, f; pol=:TE, band=1) -> Mode

1D slab mode along y for a 2D simulation. `epsx/epsz` are at integer y points
(Ex/Ez positions), `epsy` at half points (Ey/Hz positions); these come straight from the
FDTD inverse-ε arrays, so the discrete mode matches the grid.
"""
function mode_1d(epsx::Vector, epsy::Vector, epsz::Vector, dx::Real, f::Real; pol::Symbol=:TE, band::Int=1)
    ny = length(epsy); k0 = 2pi * f; h2 = dx^2
    if pol === :TM
        # β² Ez = ∂y² Ez + k0² εz Ez   (Ez at integer points, Dirichlet outside)
        A = SymTridiagonal(-2 / h2 .+ k0^2 .* epsz, fill(1 / h2, ny - 1))
        F = eigen(A)
        order = sortperm(F.values; rev=true)
        λ = F.values[order[band]]; v = F.vectors[:, order[band]]
        β = sqrt(max(λ, 0.0))
        Ez = reshape(ComplexF64.(v), ny, 1)
        Hy = -(β / k0) .* Ez
        z = zeros(ComplexF64, ny, 1)
        return _normalize(Mode(β / k0, f, z, Ez, Hy, z), dx)
    elseif pol === :TE
        # β² Hz = εy [k0² Hz + ∂y(1/εx ∂y Hz)]  (Hz at half points j, εx at integer j and j+1)
        A = zeros(ny, ny)
        for j in 1:ny
            a_lo = 1 / epsx[j]                       # Ex[j] sits between Hz[j-1] and Hz[j]
            a_hi = j < ny ? 1 / epsx[j+1] : 1 / epsx[ny]
            A[j, j] = epsy[j] * (k0^2 - (a_lo + a_hi) / h2)
            j > 1 && (A[j, j-1] = epsy[j] * a_lo / h2)
            j < ny && (A[j, j+1] = epsy[j] * a_hi / h2)
        end
        F = eigen(A)
        vals = real.(F.values)
        order = sortperm(vals; rev=true)
        λ = vals[order[band]]; v = real.(F.vectors[:, order[band]])
        β = sqrt(max(λ, 0.0))
        Hz = reshape(ComplexF64.(v), ny, 1)
        Ey = (β / k0) .* Hz ./ epsy
        z = zeros(ComplexF64, ny, 1)
        return _normalize(Mode(β / k0, f, Ey, z, z, Hz), dx)
    end
    throw(ArgumentError("pol must be :TE or :TM"))
end

"""
    mode_2d(epsy, dx, f; nguess, iters=60) -> Mode

Semi-vectorial quasi-TE mode (Ey major) of a waveguide cross-section for 3D runs.
`epsy` is (ny, nz) at the Ey positions. Solved by shift-invert inverse iteration
(sparse LU) about (k0 nguess)², which converges to the fundamental quasi-TE mode when
nguess is the core index.
β² Ey = ∂y[(1/ε) ∂y(ε Ey)] + ∂z² Ey + k0² ε Ey.
"""
function mode_2d(epsy::Matrix, dx::Real, f::Real; nguess::Real=sqrt(maximum(epsy)), iters::Int=80)
    ny, nz = size(epsy); k0 = 2pi * f; h2 = dx^2; N = ny * nz
    id(j, k) = j + (k - 1) * ny
    I = Int[]; J = Int[]; V = Float64[]
    for k in 1:nz, j in 1:ny
        r = id(j, k); e = epsy[j, k]
        diag = k0^2 * e - 2 / h2
        # y: (1/ε_{j+1/2})(ε_{j+1}E_{j+1} - ε_j E_j) - (1/ε_{j-1/2})(ε_j E_j - ε_{j-1}E_{j-1})
        if j < ny
            em = (e + epsy[j+1, k]) / 2
            push!(I, r); push!(J, id(j + 1, k)); push!(V, epsy[j+1, k] / em / h2)
            diag -= e / em / h2
        else
            diag -= 1 / h2
        end
        if j > 1
            em = (e + epsy[j-1, k]) / 2
            push!(I, r); push!(J, id(j - 1, k)); push!(V, epsy[j-1, k] / em / h2)
            diag -= e / em / h2
        else
            diag -= 1 / h2
        end
        k < nz && (push!(I, r); push!(J, id(j, k + 1)); push!(V, 1 / h2))
        k > 1 && (push!(I, r); push!(J, id(j, k - 1)); push!(V, 1 / h2))
        push!(I, r); push!(J, r); push!(V, diag)
    end
    A = sparse(I, J, V, N, N)
    σ = (k0 * nguess)^2
    F = lu(A - σ * I_(N))
    v = ones(N) .* vec(epsy .> (minimum(epsy) + 1e-9)) .+ 1e-3
    λ = σ
    for _ in 1:iters
        w = F \ v
        v = w / norm(w)
        λ = dot(v, A * v)
    end
    β = sqrt(max(λ, 0.0))
    Ey = reshape(ComplexF64.(v), ny, nz)
    Hz = (β / k0) .* Ey
    z = zeros(ComplexF64, ny, nz)
    _normalize(Mode(β / k0, f, Ey, z, z, Hz), dx^2)
end
I_(n) = sparse(1.0I, n, n)

"Group index from two nearby frequencies: n_g = n + f dn/df."
function group_index(solve::Function, f; df=1e-3 * f)
    n1 = solve(f - df).neff; n2 = solve(f + df).neff
    (n1 + n2) / 2 + f * (n2 - n1) / (2df)
end
