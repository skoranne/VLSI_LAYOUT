// test_gpu_flat_kernel.cpp -- Exact CPU-vs-GPU parity & throughput benchmark for the
// unified CUDA Manhattan geometry engine (gpu_flat_kernel.cu vs flat_kernel.cpp).
//
// Usage: ./test_gpu_flat_kernel [N_boxes] [seed]
//   Default N_boxes = 1000000 (1M boxes/layer), seed = 42.
#include "flat_kernel.hpp"
#include "gpu_flat_kernel.hpp"
#include "box_select.hpp"
#include "hier_group_rebuild.hpp"
#include "hier_topo.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <tuple>
#include <vector>

using namespace hb;

static double now_s() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static uint64_t area_b32(const flat::Boxes& v) {
    uint64_t s = 0;
    for (const auto& b : v) s += (uint64_t)((int64_t)b.x2 - b.x1) * (uint64_t)((int64_t)b.y2 - b.y1);
    return s;
}

static flat::Boxes gen_vlsi_layer(size_t n, int64_t chip, uint64_t seed, int n_straps) {
    std::mt19937_64 rng(seed);
    auto R = [&](int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); };
    flat::Boxes v;
    v.reserve(n + (size_t)n_straps * 2);
    // Standard-cell multi-box L/T/U polygons + signal routes (triggers Bucket 0, 1, 2!)
    const size_t n_shapes = n / 3;
    for (size_t i = 0; i < n_shapes; ++i) {
        const int64_t x = R(-chip, chip - 400);
        const int64_t y = R(-chip, chip - 400);
        const int64_t w = R(15, 120), h = R(15, 120);
        v.push_back(flat::B32{ (int32_t)x, (int32_t)y, (int32_t)(x + w), (int32_t)(y + h) });
        // Connect an abutting horizontal/vertical jog to form multi-box polygons
        if ((i & 3) != 0) {
            const int64_t w2 = R(15, 160), h2 = R(12, 50);
            v.push_back(flat::B32{ (int32_t)(x + w - 5), (int32_t)y, (int32_t)(x + w + w2), (int32_t)(y + h2) });
        }
        if ((i & 7) == 0) {
            const int64_t w3 = R(12, 40), h3 = R(20, 180);
            v.push_back(flat::B32{ (int32_t)x, (int32_t)(y + h - 5), (int32_t)(x + w3), (int32_t)(y + h + h3) });
        }
    }
    while (v.size() < n) {
        const int64_t x = R(-chip, chip - 100), y = R(-chip, chip - 100);
        v.push_back(flat::B32{ (int32_t)x, (int32_t)y, (int32_t)(x + R(10, 80)), (int32_t)(y + R(10, 80)) });
    }
    // Power mesh straps (horizontal + vertical rails -> giant connected component!)
    for (int i = 0; i < n_straps; ++i) {
        const int64_t y = -chip + (2 * chip * i) / std::max(1, n_straps);
        v.push_back(flat::B32{ (int32_t)(-chip), (int32_t)y, (int32_t)chip, (int32_t)(y + 40) });
        const int64_t x = -chip + (2 * chip * i) / std::max(1, n_straps);
        v.push_back(flat::B32{ (int32_t)x, (int32_t)(-chip), (int32_t)(x + 40), (int32_t)chip });
    }
    return v;
}

int main(int argc, char** argv) {
    const size_t N = argc > 1 ? strtoull(argv[1], nullptr, 10) : 1000000ull;
    const uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 42ull;
    const bool use_gpu = flat::gpu_flat_enabled(N);
    printf("== test_gpu_flat_kernel: N=%zu seed=%llu gpu_available=%d mode=%s ==\n",
           N, (unsigned long long)seed, (int)flat::gpu_flat_available(), use_gpu ? "GPU" : "CPU");

    const int64_t chip = (int64_t)(std::sqrt((double)N) * 60.0);
    flat::Boxes rawA = gen_vlsi_layer(N, chip, seed, 16);
    flat::Boxes rawB = gen_vlsi_layer(N * 3 / 4, chip, seed + 1337, 12);
    const size_t rawA_n = rawA.size(), rawB_n = rawB.size();
    int fails = 0;

    auto check = [&](bool ok, const char* name) {
        if (!ok) { printf("FAIL: %s\n", name); ++fails; }
    };

    double t0 = now_s();
    auto A = flat::merge_layer(std::move(rawA), true);
    auto B = flat::merge_layer(std::move(rawB), true);
    const double t_merge = now_s() - t0;
    printf("[%-14s] A: %zu -> %zu boxes (%zu polys), B: %zu -> %zu boxes (%zu polys)  t=%.4f s\n",
           use_gpu ? "GPU merge" : "CPU merge",
           rawA_n, A->box().size(), A->npoly(), rawB_n, B->box().size(), B->npoly(), t_merge);

    // Verify fundamental set-algebra identities on the full N-box layers!
    const uint64_t areaA = area_b32(A->box());
    const uint64_t areaB = area_b32(B->box());

    auto run_bool = [&](int op, const char* name, uint64_t& out_area, size_t& out_n) {
        double ts = now_s();
        flat::Result r = flat::bool_op(*A, *B, op);
        double dt = now_s() - ts;
        flat::Boxes bx = r.take();
        out_n = bx.size();
        out_area = area_b32(bx);
        printf("[%-14s] out=%9zu boxes  area=%15llu  t=%.4f s\n", name, out_n, (unsigned long long)out_area, dt);
    };

    uint64_t a_and = 0, a_or = 0, a_not = 0, a_xor = 0;
    size_t n_and = 0, n_or = 0, n_not = 0, n_xor = 0;
    run_bool(OP_AND, "bool AND", a_and, n_and);
    run_bool(OP_NOT, "bool NOT", a_not, n_not);
    run_bool(OP_OR,  "bool OR",  a_or,  n_or);
    run_bool(OP_XOR, "bool XOR", a_xor, n_xor);

    check(a_and + a_not == areaA, "area(AND) + area(NOT) == area(A)");
    check(a_or + a_and == areaA + areaB, "area(OR) + area(AND) == area(A) + area(B)");
    check(a_xor + a_and == a_or, "area(XOR) + area(AND) == area(OR)");

    // Morphology: GROW & SHRINK
    {
        double ts = now_s();
        flat::Result rg = flat::grow_op(*A, 5);
        double dt = now_s() - ts;
        printf("[%-14s] out=%9lld boxes  t=%.4f s\n", "morph GROW", (long long)rg.size(), dt);

        ts = now_s();
        flat::Result rs = flat::shrink_op(*A, 5);
        dt = now_s() - ts;
        flat::Boxes sb = rs.take();
        const uint64_t as = area_b32(sb);
        printf("[%-14s] out=%9zu boxes  area=%15llu  t=%.4f s\n", "morph SHRINK", sb.size(), (unsigned long long)as, dt);
        check(as > 0 && as < areaA, "0 < area(SHRINK) < area(A)");
    }

    // Polygon selectors & predicates
    TopoParam P; P.lo = 500; P.hi = 15000;
    const struct { int op; const char* nm; bool unary; } topos[] = {
        { T_INTERACT, "POLY_INTERACT", false },
        { T_INSIDE,   "POLY_INSIDE",   false },
        { T_CONTAINS, "POLY_CONTAINS", false },
        { T_OVERLAPS, "POLY_OVERLAPS", false },
        { T_AREA,     "POLY_AREA",     true  },
        { T_PERIMETER,"POLY_PERIM",    true  },
        { T_RECT,     "POLY_RECT",     true  },
        { T_INSIDE_EDGE, "INSIDE_EDGE", false },
    };
    for (const auto& tp : topos) {
        double ts = now_s();
        uint64_t np = 0;
        flat::Result r = flat::topo_op(*A, tp.unary ? nullptr : B.get(), tp.op, P, np);
        double dt = now_s() - ts;
        printf("[%-14s] out=%9lld boxes  npoly=%8llu  t=%.4f s\n",
               tp.nm, (long long)r.size(), (unsigned long long)np, dt);
    }

    // Dimensional DRC checks
    const struct { int op; const char* nm; bool need_b; } dims[] = {
        { D_WIDTH, "DIM_WIDTH", false },
        { D_SPACE, "DIM_SPACE", false },
        { D_ENCL,  "DIM_ENCL",  true  },
    };
    for (const auto& dm : dims) {
        double ts = now_s();
        flat::Result r = flat::dim_op(*A, dm.need_b ? B.get() : nullptr, dm.op, 30);
        double dt = now_s() - ts;
        printf("[%-14s] out=%9lld boxes  t=%.4f s\n", dm.nm, (long long)r.size(), dt);
    }

    // Box-by-box selectors
    {
        double ts = now_s();
        flat::Result r1, r2;
        check(flat::box_select(A->box().data(), A->box().size(), B->box().data(), B->box().size(), 101, r1), "box_select INTERACT");
        double dt1 = now_s() - ts;
        ts = now_s();
        check(flat::box_select(A->box().data(), A->box().size(), B->box().data(), B->box().size(), 102, r2), "box_select NOT_INTERACT");
        double dt2 = now_s() - ts;
        printf("[%-14s] INTERACT=%lld (%.4fs) + NOT_INTERACT=%lld (%.4fs) == %zu\n",
               "box_select", (long long)r1.size(), dt1, (long long)r2.size(), dt2, A->box().size());
        check((size_t)(r1.size() + r2.size()) == A->box().size(), "box_select partition");
    }

    // Edge selectors with rails over the whole chip among the boxes: only the rails go to the CPU,
    // the others stay on the GPU, and the result is that of the CPU alone, in the same order
    {
        flat::Boxes a; const auto& av = A->box(); const auto& h = A->hull;
        const size_t rails = 64, every = av.size() / rails + 1;
        for (size_t i = 0; i < av.size(); ++i) {
            if (i % every == 0) { const int32_t y = (int32_t)(h.y1 + (int64_t)(h.y2 - (int64_t)h.y1) * (int64_t)(i / every) / (int64_t)rails); a.push_back(flat::B32{ h.x1, y, h.x2, y + 4 }); }
            a.push_back(av[i]);
        }
        flat::Result g, c;
        double ts = now_s();
        check(flat::box_select(a.data(), a.size(), B->box().data(), B->box().size(), 115, g), "box_select COINCIDENT_INSIDE_EDGE");
        const double dtg = now_s() - ts;
        size_t handed = 0;
        flat::Result r;
        const bool on_gpu = flat::gpu_box_select(a.data(), a.size(), B->box().data(), B->box().size(), 115, r,
            [&](const uint32_t*, size_t n, uint8_t* m) { handed = n; std::fill(m, m + n, (uint8_t)0); });
        const bool want = flat::gpu_flat_enabled(a.size() + B->box().size());
        check(on_gpu == want, "edge selector stays on the GPU");
        if (want) check(handed >= 1 && handed < a.size() / 10, "only crowded boxes go to the CPU");
        flat::gpu_flat_test_fault(1, 2);          // every GPU call fails: the CPU does it
        ts = now_s();
        check(flat::box_select(a.data(), a.size(), B->box().data(), B->box().size(), 115, c), "box_select on the CPU");
        const double dtc = now_s() - ts;
        flat::gpu_flat_test_fault(0, 0);
        const flat::Boxes gb = g.take(), cb = c.take();
        check(gb.size() == cb.size() && (gb.empty() || !memcmp(gb.data(), cb.data(), gb.size() * sizeof gb[0])), "edge selector GPU == CPU");
        printf("[%-14s] COINCIDENT_INSIDE_EDGE=%zu t=%.4f s (CPU alone %.4f s), %zu of %zu boxes handed to the CPU\n", "box_select", gb.size(), dtg, dtc, handed, a.size());
    }

    // Sliding-window CMP Density
    {
        std::vector<Box> ab; ab.reserve(A->box().size());
        for (const auto& b : A->box()) ab.push_back(Box{ b.x1, b.y1, b.x2, b.y2 });
        Box chip_bb{ A->hull.x1, A->hull.y1, A->hull.x2, A->hull.y2 };
        int64_t step = std::max<int64_t>(100, (chip_bb.x2 - chip_bb.x1) / 200);
        double ts = now_s();
        DensityResult dr = flat_density(ab, chip_bb, step, step * 4, 0.2, 0.8);
        double dt = now_s() - ts;
        printf("[%-14s] %lldx%lld tiles global=%.4f min=%.4f max=%.4f viol=%llu+%llu t=%.4f s\n",
               "flat_density", (long long)dr.nx, (long long)dr.ny, dr.global_density, dr.min_density, dr.max_density,
               (unsigned long long)dr.low_violations, (unsigned long long)dr.high_violations, dt);
        const double expected_g = (double)areaA / ((double)(chip_bb.x2 - chip_bb.x1) * (double)(chip_bb.y2 - chip_bb.y1));
        check(std::fabs(dr.global_density - expected_g) < 1e-9, "density global area identity");
    }

    // Cleanup GPU caches
    flat::gpu_flat_drop_caches();
    printf("%s test_gpu_flat_kernel (fails=%d)\n", fails == 0 ? "PASS" : "FAIL", fails);
    return fails ? 1 : 0;
}
