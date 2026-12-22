# surrogate.jl - learned PEC: a small U-Net (Flux) that maps (target, rule dose, long-range
# background) to the iterative-MC PEC dose.  Not part of the EbeamWriter module (Flux is heavy);
# run_pec.jl includes it after the module.
#
# Inputs (3 channels, fine 10 nm grid): T (coverage), D_rule (rule-engine dose on pattern pixels),
# B_l (long-range + context background, normalised).  Output: r = log(D_iter / D_rule) on pattern
# pixels; the prediction is D = clamp(D_rule exp(r), dmin, dmax) on T > 0.  Learning the residual
# over the rule dose keeps the network small: the rules already carry the density terms, the
# network learns the 2-D short-range effects (corners, jogs, line ends, neighbour shapes).
# Loss: weighted MSE on pattern pixels, x4 within 3 px of the boundary (edges set the CD).
# Augmentation: the 8 symmetries of the square (the physics is isotropic).
using Flux

cb(ci, co) = Chain(Conv((3, 3), ci => co, leakyrelu; pad = SamePad()), Conv((3, 3), co => co, leakyrelu; pad = SamePad()))
function ulevel(c, depth)
    depth == 0 && return cb(c, c)
    return Chain(SkipConnection(Chain(MaxPool((2, 2)), cb(c, 2c), ulevel(2c, depth - 1), ConvTranspose((2, 2), 2c => c; stride = 2)),
                                (mx, x) -> cat(mx, x; dims = 3)),
                 cb(2c, c))
end
unet(; cin = 3, c0 = 16, depth = 4) = Chain(cb(cin, c0), ulevel(c0, depth), Conv((1, 1), c0 => 1))

"Per-pixel loss weight: pattern pixels 1, boundary pixels (within 3 px of the edge) 4, background 0."
function loss_weight(T::AbstractMatrix)
    b = T .> 0
    n, m = size(T)
    w = zeros(Float32, n, m)
    @inbounds for j in 1:m, i in 1:n
        b[i, j] || continue
        e = false
        for dj in -3:3, di in -3:3
            a, c = i + di, j + dj
            (1 <= a <= n && 1 <= c <= m) || continue
            b[a, c] || (e = true; break)
        end
        w[i, j] = e ? 4f0 : 1f0
    end
    return w
end

"Stack inputs (n x n x 3) for one window."
features(T, Drule, Bl) = cat(Float32.(T), Float32.(Drule), Float32.(Bl) .* 4f0; dims = 3)

"Dihedral transform k = 0..7 of an n x n (x c) array."
function dihedral(A::AbstractArray, k::Int)
    B = k >= 4 ? permutedims(A, (2, 1, (3:ndims(A))...)) : A
    r = k % 4
    for _ in 1:r
        B = reverse(permutedims(B, (2, 1, (3:ndims(B))...)), dims = 1)
    end
    return B
end

"""
    train_surrogate(Xtr, Ytr, Wtr, Xva, Yva, Wva; epochs, batch, lr, seed) -> (model, log)

X: n x n x 3 x N, Y: n x n x 1 x N (residual log-dose), W: weights.  Keeps the best validation
model.  Returns the model and per-epoch (train, val) weighted RMS of the log-dose residual.
"""
function train_surrogate(Xtr, Ytr, Wtr, Xva, Yva, Wva; epochs = 40, batch = 8, lr = 2e-3, seed = 1, c0 = 16, depth = 4)
    Random.seed!(seed)
    model = unet(; c0 = c0, depth = depth)
    opt = Flux.setup(Adam(lr), model)
    N = size(Xtr, 4)
    wl(m, x, y, w) = sum(w .* (m(x) .- y) .^ 2) / max(sum(w), 1f-6)
    hist = Tuple{Float64,Float64}[]
    best = Inf; bestm = deepcopy(model)
    for ep in 1:epochs
        ep == round(Int, 0.6epochs) && Flux.adjust!(opt, lr / 4)
        ep == round(Int, 0.85epochs) && Flux.adjust!(opt, lr / 16)
        perm = randperm(N); tl = 0.0; nb = 0
        for b in 1:batch:N
            ix = perm[b:min(b + batch - 1, N)]
            k = rand(0:7)
            x = dihedral(Xtr[:, :, :, ix], k); y = dihedral(Ytr[:, :, :, ix], k); w = dihedral(Wtr[:, :, :, ix], k)
            l, g = Flux.withgradient(m -> wl(m, x, y, w), model)
            Flux.update!(opt, model, g[1])
            tl += l; nb += 1
        end
        vl = 0.0; vw = 0.0
        for b in 1:batch:size(Xva, 4)
            ix = b:min(b + batch - 1, size(Xva, 4))
            pr = model(Xva[:, :, :, ix])
            vl += sum(Wva[:, :, :, ix] .* (pr .- Yva[:, :, :, ix]) .^ 2); vw += sum(Wva[:, :, :, ix])
        end
        v = sqrt(vl / vw)
        push!(hist, (sqrt(tl / nb), v))
        if v < best
            best = v; bestm = deepcopy(model)
        end
        @printf("  epoch %3d  train %.4f  val %.4f\n", ep, sqrt(tl / nb), v)
    end
    return bestm, hist
end

"Apply the surrogate to a full window (fully convolutional; n divisible by 2^depth)."
function predict_dose(model, T, Drule, Bl; dmin = 0.2, dmax = 1.6)
    X = reshape(features(T, Drule, Bl), size(T)..., 3, 1)
    r = model(X)[:, :, 1, 1]
    D = zeros(size(T))
    @inbounds for j in axes(T, 2), i in axes(T, 1)
        T[i, j] > 0 && (D[i, j] = clamp(Drule[i, j] * exp(Float64(r[i, j])), dmin, dmax))
    end
    return D
end
