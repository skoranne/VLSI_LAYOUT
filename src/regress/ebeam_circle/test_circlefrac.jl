#!/usr/bin/env julia
# Unit tests for CircleFrac.jl.
#   julia --startup-file=no test_circlefrac.jl            # tests ./CircleFrac.jl
#   CIRCLEFRAC_SRC=/path/mutant.jl julia ... test_circlefrac.jl   # tests a mutated copy (mutations.jl)
# Exit status 0 = all pass.
using Test, LinearAlgebra, Random
LinearAlgebra.BLAS.set_num_threads(1)
const SRC = get(ENV, "CIRCLEFRAC_SRC", joinpath(@__DIR__, "CircleFrac.jl"))
include(SRC)
using .CircleFrac
const CF = CircleFrac

box(nx, ny, i0, i1, j0, j1) = [i0 <= i <= i1 && j0 <= j <= j1 for i in 1:nx, j in 1:ny]
disc(nx, ny, cx, cy, r) = [(i - cx)^2 + (j - cy)^2 <= r^2 for i in 1:nx, j in 1:ny]
ring(nx, ny, cx, cy, r0, r1) = [r0^2 <= (i - cx)^2 + (j - cy)^2 <= r1^2 for i in 1:nx, j in 1:ny]
nbrs(S, i, j) = count(((dx, dy),) -> checkbounds(Bool, S, i + dx, j + dy) && S[i+dx, j+dy], CF.NB8)

# relaxed (no STE rounding) total loss and analytic gradient, as inside circle_opt
function relaxed(m, Tf, X, Y, R, Q, combine; alpha = 8.0, margin = 2, gam = 0.3)
    nx, ny = m.g.nx, m.g.ny; n = length(X); act = trues(n)
    M, arg = render_soft(nx, ny, X, Y, R, Q, act, alpha, combine, margin)
    L, G = mask_loss_grad(m, Tf, M)
    gx = zeros(n); gy = zeros(n); gr = zeros(n); gq = zeros(n)
    circle_grads!(gx, gy, gr, gq, G, arg, X, Y, R, Q, act, alpha, combine, margin)
    L += gam * sum(abs, Q); gq .+= gam .* sign.(Q)
    return L, gx, gy, gr, gq
end

@testset "CircleFrac" begin

@testset "skeleton (Zhang-Suen)" begin
    bar = box(50, 20, 5, 44, 5, 13)                    # 40 x 9 bar, centre row j = 9
    S = zhang_suen(bar)
    js = [j for i in 1:50, j in 1:20 if S[i, j]]
    @test !isempty(js) && all(8 .<= js .<= 10)
    @test 25 <= count(S) <= 40
    @test components(S)[2] == 1
    @test all(S .<= bar)
    D = disc(41, 41, 21, 21, 10)
    SD = zhang_suen(D)
    @test 1 <= count(SD) <= 6
    @test all(hypot(i - 21, j - 21) <= 3 for i in 1:41, j in 1:41 if SD[i, j])
    RG = ring(41, 41, 21, 21, 10, 16)
    SR = zhang_suen(RG)
    @test components(SR)[2] == 1
    @test all(nbrs(SR, i, j) >= 2 for i in 1:41, j in 1:41 if SR[i, j])     # closed loop, no ends
    @test 50 <= count(SR) <= 100
    line = box(30, 5, 3, 27, 3, 3)
    @test zhang_suen(line) == line                     # already thin: unchanged
    # exact skeletons from an independent implementation (fixtures/zs_reference.py)
    shapes = Dict("bar" => bar, "disc" => D, "ring" => [100 <= (i - 21)^2 + (j - 21)^2 <= 256 for i in 1:41, j in 1:41],
                  "L" => box(30, 30, 3, 25, 3, 9) .| box(30, 30, 3, 9, 3, 27),
                  "plus" => box(31, 31, 3, 29, 13, 19) .| box(31, 31, 13, 19, 3, 29),
                  "sraf" => make_target("sraf")[2], "sbend" => make_target("sbend")[2],
                  "ellipse" => [((i - 30) / 25)^2 + ((j - 20) / 12)^2 <= 1 for i in 1:60, j in 1:40])
    holey = box(40, 24, 3, 37, 3, 21)                  # 1-px holes: pixels with B = 7 (only E or S missing)
    for (i, j) in ((10, 8), (20, 12), (30, 16), (15, 18)); holey[i, j] = false; end
    comb = box(40, 24, 3, 37, 3, 21)
    for i in 6:4:34; comb[i, 12:21] .= false; end
    shapes["holey"] = holey; shapes["comb"] = comb
    ref = Dict{String,Matrix{Bool}}(); cur = ""
    for l in eachline(joinpath(@__DIR__, "fixtures", "zs_reference.txt"))
        startswith(l, "#") && continue
        f = split(l)
        if length(f) == 3
            cur = String(f[1]); ref[cur] = zeros(Bool, parse(Int, f[2]), parse(Int, f[3]))
        else
            ref[cur][parse(Int, f[1]), parse(Int, f[2])] = true
        end
    end
    @test sort(collect(keys(ref))) == sort(collect(keys(shapes)))
    for (k, A) in shapes
        @test zhang_suen(A) == ref[k]
    end
end

@testset "connected regions" begin
    A = box(20, 20, 2, 5, 2, 5) .| box(20, 20, 10, 15, 10, 12)
    A[7, 7] = true; A[6, 6] = true                     # diagonal bridge 5,5 -> 6,6 -> 7,7
    lab, n = components(A)
    @test n == 2
    @test lab[2, 2] == lab[7, 7] != lab[10, 10]
end

@testset "CircleRule" begin
    g, T = make_target("disc")                         # R = 120 nm = 30 px, centre (64.5, 64.5)
    cr = circle_rule(T; m = 12, rmin = 4, rmax = 50)
    @test length(cr) == 1
    @test hypot(cr[1].x - 64.5, cr[1].y - 64.5) <= 3.5
    @test 26 <= cr[1].r <= 31
    # bar 600 x 80 nm at 4 nm: about L/m circles
    p = 4.0; L = 600.0; m_nm = 48.0
    gb = Grid(200, 40, p, -400.0, -80.0)
    Tb = [abs(x_) <= L / 2 && abs(y_) <= 40 for x_ in (gb.ox .+ ((1:200) .- 0.5) .* p), y_ in (gb.oy .+ ((1:40) .- 0.5) .* p)]
    crb = circle_rule(Tb; m = round(Int, m_nm / p), rmin = 4, rmax = 50)
    @test abs(length(crb) - L / m_nm) <= 2
    lab, _ = components(Tb)
    @test all(c -> c.r == 4 || cover_rate(lab, 1, Int(c.x), Int(c.y), Int(c.r)) >= 0.9, crb)
    U = render_exact(gb, crb) .> 0.5
    @test count(U .& Tb) / count(Tb) >= 0.85
    # the two readings of Algorithm 1 line 21
    crp = circle_rule(Tb; m = 12, rmin = 4, rmax = 50, rule = :paper)
    @test [(c.x, c.y) for c in crp] == [(c.x, c.y) for c in crb]
    @test all(crp[k].r == crb[k].r + 1 for k in eachindex(crb))
    @test all(c -> cover_rate(lab, 1, Int(c.x), Int(c.y), Int(c.r)) < 0.9, crp)
    # literal reading drops a centre whose cover never falls below I (interior of a wide shape)
    big = box(200, 200, 1, 200, 1, 200); labb, _ = components(big)
    @test pick_radius(labb, 1, 100, 100, 4, 20, 0.9, :paper) == 0
    @test pick_radius(labb, 1, 100, 100, 4, 20, 0.9, :largest) == 20
    # sub-MRC feature: kept at rmin by default
    tiny = box(20, 20, 9, 11, 9, 11); labt, _ = components(tiny)
    @test pick_radius(labt, 1, 10, 10, 4, 10, 0.9, :largest) == 4
    # skeleton that thins to nothing (2 x 2) still gets one shot
    @test length(circle_rule(box(10, 10, 4, 5, 4, 5); m = 4, rmin = 1, rmax = 3)) == 1
end

@testset "rectangular baselines" begin
    Lsh = box(20, 20, 2, 10, 2, 4) .| box(20, 20, 2, 4, 5, 12)
    R = rect_fracture(Lsh)
    @test length(R) == 2
    rec = zeros(Bool, 20, 20)
    for (i0, j0, i1, j1) in R; rec[i0:i1, j0:j1] .= true; end
    @test rec == Lsh
    g, T = make_target("ring")
    rec = zeros(Bool, g.nx, g.ny)
    for (i0, j0, i1, j1) in rect_fracture(T); rec[i0:i1, j0:j1] .= true; end
    @test rec == T
    @test row_runs(Lsh) == 3 + 8
end

@testset "straight-through estimator (eqs. 8-9)" begin
    @test ste(2.4, 1, 10, 1.0) == 2.0 && ste(2.6, 1, 10, 1.0) == 3.0
    @test ste(12.0, 1, 10, 1.0) == 10.0 && ste(-3.0, 1, 10, 1.0) == 1.0
    @test ste(2.37, 1, 10, 0.25) == 2.25 && ste(2.37, 1, 10, 0.0) == 2.37
    @test ste_mask(5.0, 1, 10) && ste_mask(1.0, 1, 10) && ste_mask(10.0, 1, 10)
    @test !ste_mask(10.5, 1, 10) && !ste_mask(0.99, 1, 10)
end

@testset "window gradients vs finite differences (eqs. 10-14)" begin
    nx = ny = 40; a = 8.0; h = 1e-6
    x0, y0, r0, q0 = 20.3, 19.6, 9.4, 0.8
    M(x, y, r, q) = render_soft(nx, ny, [x], [y], [r], [q], [true], a, :max, 2)[1]
    for (i, j) in ((29, 20), (20, 29), (27, 26), (14, 13), (20, 20), (30, 22))
        G = zeros(nx, ny); G[i, j] = 1.0
        _, arg = render_soft(nx, ny, [x0], [y0], [r0], [q0], [true], a, :max, 2)
        gx = zeros(1); gy = zeros(1); gr = zeros(1); gq = zeros(1)
        circle_grads!(gx, gy, gr, gq, G, arg, [x0], [y0], [r0], [q0], [true], a, :max, 2)
        fd(f) = (f(h)[i, j] - f(-h)[i, j]) / 2h
        @test gx[1] ≈ fd(e -> M(x0 + e, y0, r0, q0)) atol = 1e-6 rtol = 1e-5
        @test gy[1] ≈ fd(e -> M(x0, y0 + e, r0, q0)) atol = 1e-6 rtol = 1e-5
        @test gr[1] ≈ fd(e -> M(x0, y0, r0 + e, q0)) atol = 1e-6 rtol = 1e-5
        @test gq[1] ≈ fd(e -> M(x0, y0, r0, q0 + e)) atol = 1e-6 rtol = 1e-5
    end
    # gradient direction (Fig. 5): pixels to the right wanting more dose push x' right, r' up
    G = zeros(nx, ny); G[30, 20] = -1.0
    _, arg = render_soft(nx, ny, [x0], [y0], [r0], [q0], [true], a, :max, 2)
    gx = zeros(1); gy = zeros(1); gr = zeros(1); gq = zeros(1)
    circle_grads!(gx, gy, gr, gq, G, arg, [x0], [y0], [r0], [q0], [true], a, :max, 2)
    @test -gx[1] > 0 && -gr[1] > 0 && -gq[1] > 0
end

@testset "mask loss adjoint vs finite differences" begin
    g = Grid(48, 40, 4.0, 0.0, 0.0)
    T = disc(48, 40, 24, 20, 9)
    m = EModel(g, T)
    rng = MersenneTwister(7)
    D = clamp.(Float64.(T) .+ 0.2 .* randn(rng, 48, 40), 0, 1)
    L, G = mask_loss_grad(m, Float64.(T), D)
    h = 1e-6
    for (i, j) in ((33, 20), (24, 29), (15, 14), (24, 20), (5, 5))
        Dp = copy(D); Dp[i, j] += h; Dm = copy(D); Dm[i, j] -= h
        fd = (mask_loss_grad(m, Float64.(T), Dp)[1] - mask_loss_grad(m, Float64.(T), Dm)[1]) / 2h
        @test G[i, j] ≈ fd atol = 1e-6 rtol = 1e-4
    end
    @test length(m.corners) == 5 && m.corners[1] == (1.0, 1)
end

@testset "full loss gradient vs finite differences ($combine)" for combine in (:max, :sum)
    g = Grid(56, 48, 4.0, 0.0, 0.0)
    T = disc(56, 48, 28, 24, 11) .| box(56, 48, 10, 44, 22, 26)
    m = EModel(g, T); Tf = Float64.(T)
    X = [27.3, 16.8, 39.6]; Y = [24.2, 23.9, 24.4]; R = [10.3, 4.6, 5.2]; Q = [0.9, 0.7, 0.8]
    L, gx, gy, gr, gq = relaxed(m, Tf, X, Y, R, Q, combine)
    h = 1e-6
    for (V, gv) in ((X, gx), (Y, gy), (R, gr), (Q, gq)), k in 1:3
        o = V[k]
        V[k] = o + h; Lp = relaxed(m, Tf, X, Y, R, Q, combine)[1]
        V[k] = o - h; Lm = relaxed(m, Tf, X, Y, R, Q, combine)[1]
        V[k] = o
        @test gv[k] ≈ (Lp - Lm) / 2h atol = 1e-5 rtol = 1e-4
    end
end

@testset "MRC penalty gradient vs finite differences" begin
    # pair 1-2 has a 2 px gap (penalised), pair 1-3 a 2 px gap bridged by shot 4 (not penalised)
    X = [20.0, 33.3, 20.2, 20.1]; Y = [20.0, 18.0, 34.0, 27.0]; R = [6.0, 5.1, 6.0, 4.5]
    act = trues(4); s = 5.0; lam = 3.0
    P(X, Y, R) = mrc_penalty!(zeros(4), zeros(4), zeros(4), X, Y, R, act, s, lam)
    gx = zeros(4); gy = zeros(4); gr = zeros(4)
    P0 = mrc_penalty!(gx, gy, gr, X, Y, R, act, s, lam)
    gap = hypot(X[2] - X[1], Y[2] - Y[1]) - R[1] - R[2]
    @test P0 ≈ lam * gap * (s - gap)
    h = 1e-6
    for (V, gv) in ((X, gx), (Y, gy), (R, gr)), k in 1:4
        o = V[k]; V[k] = o + h; Pp = P(X, Y, R); V[k] = o - h; Pm = P(X, Y, R); V[k] = o
        @test gv[k] ≈ (Pp - Pm) / 2h atol = 1e-6
    end
    @test gr[1] < 0                       # gap < s/2: descent grows r and closes the gap
end

@testset "CircleOpt" begin
    g, T = make_target("disc")
    m = EModel(g, T)
    # monotone decrease (gradient descent + Armijo, relaxed) from an off-centre, undersized shot
    init = [Circle(58.0, 69.0, 20.0, 1.0)]
    _, hist, info = circle_opt(m, T, init; rmin = 4, rmax = 50,
                               cfg = OptCfg(opt = :gd, addr_nm = 0.0, iters = 25, polish = 0))
    h = hist[1:info.n_main]
    @test length(h) == 25 && all(h[k+1] <= h[k] + 1e-9 for k in 1:length(h)-1)
    @test h[end] < 0.3 * h[1]
    # Adam with STE rounding improves on CircleRule
    S = epe_samples(T)
    cr = circle_rule(T; m = 12, rmin = 4, rmax = 50)
    co, hist2, info = circle_opt(m, T, cr; rmin = 4, rmax = 50, cfg = OptCfg(iters = 80, polish = 20))
    @test hist2[end] < hist2[1]
    mr = evaluate(m, T, render_exact(g, cr); samples = S)
    mo = evaluate(m, T, render_exact(g, co); samples = S)
    @test mo.L2 < 0.5 * mr.L2 && mo.epe_viol <= mr.epe_viol
    @test all(c -> c.x * 4 == round(c.x * 4) && c.r * 4 == round(c.r * 4), co)   # 1 nm address grid
    # sparsity (eq. 17): a shot hidden inside another one (never the argmax, so no L2 gradient in
    # :max mode) is removed with gamma > 0 and kept with gamma = 0
    dup = [cr[1], Circle(cr[1].x, cr[1].y, 10.0, 1.0)]
    c3, _, _ = circle_opt(m, T, dup; rmin = 4, rmax = 50, cfg = OptCfg(iters = 60, polish = 0, gamma_nm2 = 3.0))
    c0, _, _ = circle_opt(m, T, dup; rmin = 4, rmax = 50, cfg = OptCfg(iters = 60, polish = 0, gamma_nm2 = 0.0))
    @test length(c3) == 1 && length(c0) == 2
    # with the space-rule penalty two shots 2 px apart end MRC-clean (touching or >= 20 nm apart)
    gb = Grid(80, 40, 4.0, 0.0, 0.0)
    Tb = box(80, 40, 10, 70, 14, 26)
    mb = EModel(gb, Tb)
    pair = [Circle(28.0, 20.0, 9.0, 1.0), Circle(48.0, 20.0, 9.0, 1.0)]     # gap 2 px = 8 nm
    @test !mrc_check([to_nm(gb, c) for c in pair]; rmin_nm = 16, space_nm = 20, neck_nm = 20).pass
    cp, _, _ = circle_opt(mb, Tb, pair; rmin = 4, rmax = 30, cfg = OptCfg(iters = 60, polish = 20, mrc_space_nm = 20.0))
    @test mrc_check([to_nm(gb, c) for c in cp]; rmin_nm = 16, space_nm = 20, neck_nm = 20).pass
    # the hard repair alone (no optimisation steps) also leaves the pair clean
    cr0, _, inf0 = circle_opt(mb, Tb, pair; rmin = 4, rmax = 30, cfg = OptCfg(iters = 0, polish = 0, mrc_space_nm = 20.0))
    @test inf0.mrc_repairs >= 1 && mrc_check([to_nm(gb, c) for c in cr0]; rmin_nm = 16, space_nm = 20, neck_nm = 20).pass
    pr = [Circle(0.0, 0.0, 5.0, 1.0), Circle(12.0, 0.0, 5.0, 1.0)]          # gap 2 px, rule 5 px, rmax 5
    rr, nrep = mrc_repair(pr, 5.0, 1, 5, 0.25)                                # cannot grow: shrink to clear
    @test nrep == 1 && rr[1].r == 2.0 && rr[2].r == 5.0
    rr, nrep = mrc_repair(pr, 5.0, 4, 5, 0.25)                                # shrinking breaks rmin: drop
    @test nrep == 1 && length(rr) == 1
    rr, nrep = mrc_repair(pr, 5.0, 1, 10, 0.25)                               # grow until they touch
    @test nrep == 1 && rr[1].r == 7.0
    _, arg = render_soft(g.nx, g.ny, [64.0, 64.0], [64.0, 64.0], [28.0, 10.0], [1.0, 1.0], trues(2), 8.0, :max, 2)
    @test count(==(2), arg) == 0
end

@testset "exact rendering" begin
    g = Grid(80, 80, 4.0, 0.0, 0.0)
    D = render_exact(g, [Circle(40.0, 40.0, 15.0, 1.0)])
    @test sum(D) ≈ π * 15^2 rtol = 0.01
    two = [Circle(35.0, 40.0, 10.0, 1.0), Circle(45.0, 40.0, 10.0, 1.0)]
    Dm = render_exact(g, two; combine = :max); Ds = render_exact(g, two; combine = :sum)
    @test all(Ds .>= Dm .- 1e-12) && maximum(Ds) ≈ 2.0 && maximum(Dm) ≈ 1.0
end

@testset "MRC" begin
    r = mrc_check([Circle(0.0, 0.0, 20.0, 1.0), Circle(50.0, 0.0, 20.0, 1.0)]; rmin_nm = 16, space_nm = 20, neck_nm = 20)
    @test r.space_viol == 1 && r.min_gap_nm ≈ 10 && !r.pass
    r = mrc_check([Circle(0.0, 0.0, 20.0, 1.0), Circle(70.0, 0.0, 20.0, 1.0)]; rmin_nm = 16, space_nm = 20, neck_nm = 20)
    @test r.space_viol == 0 && r.pass
    r = mrc_check([Circle(0.0, 0.0, 10.0, 1.0)]; rmin_nm = 16, space_nm = 20, neck_nm = 20)
    @test r.radius_viol == 1 && !r.pass
    r = mrc_check([Circle(0.0, 0.0, 20.0, 1.0), Circle(39.0, 0.0, 20.0, 1.0)]; rmin_nm = 16, space_nm = 20, neck_nm = 20)
    @test r.neck_viol == 1 && r.space_viol == 0 && r.pass
    r = mrc_check([Circle(0.0, 0.0, 20.0, 1.0), Circle(5.0, 0.0, 10.0, 1.0)]; rmin_nm = 8, space_nm = 20, neck_nm = 20)
    @test r.neck_viol == 0 && r.space_viol == 0           # nested
    # shots 1 and 3 nearly touch but shot 2 fills the gap: not a space violation; without it, it is
    chain = [Circle(0.0, 0.0, 48.0, 1.0), Circle(48.0, 0.0, 48.0, 1.0), Circle(96.5, 0.0, 48.0, 1.0)]
    @test mrc_check(chain; rmin_nm = 16, space_nm = 20, neck_nm = 20).space_viol == 0
    @test mrc_check(chain[[1, 3]]; rmin_nm = 16, space_nm = 20, neck_nm = 20).space_viol == 1
    # a neck widened by a third shot across it is not a neck
    nk = [Circle(0.0, 0.0, 20.0, 1.0), Circle(39.0, 0.0, 20.0, 1.0), Circle(19.5, 0.0, 15.0, 1.0)]
    @test mrc_check(nk; rmin_nm = 8, space_nm = 20, neck_nm = 20).neck_viol == 0
end

@testset "write time, I/O" begin
    @test write_time_s(10, 10.0) ≈ 10 * 50e-9 + 10 * 125e-9
    dir = mktempdir()
    cs = [Circle(1.5, -2.25, 30.0, 1.0), Circle(100.0, 40.0, 16.0, 0.75)]
    write_shots_csv(joinpath(dir, "s.csv"), cs)
    @test [(c.x, c.y, c.r, c.q) for c in read_shots_csv(joinpath(dir, "s.csv"))] == [(c.x, c.y, c.r, c.q) for c in cs]
    g, T = make_target("sraf")
    write_target_tsv(joinpath(dir, "t.tsv"), g, T)
    g2, T2 = read_target_tsv(joinpath(dir, "t.tsv"))
    @test g2 == g && T2 == T
    write_oasis(joinpath(dir, "c.oas"); circles = [(0, 0, 30), (-100, 250, 16)], rects = [(0, 0, 4, 8)])
    b = read(joinpath(dir, "c.oas"))
    @test b[1:13] == codeunits("%SEMI-OASIS\r\n") && b[end-255] == 0x02 && b[end] == 0x00
end

end
