// test_gpu_flat_fault.cpp -- a GPU step that fails must leave the answer of the CPU.
// Every operation of the flat kernels runs once with all its CUDA checks failing (the CPU answer),
// once as it is, and then once per CUDA check with that check failing, and once per check with the
// runtime refusing a kernel launch before it, which that check must report.  The region and the summed box area must be right
// each time (boxes twice, or whatever a reused buffer held, change one of them).
//
// Usage: ./test_gpu_flat_fault [N_boxes] [seed] [max_faults_per_op]     exit status 0: pass
//        ./test_gpu_flat_fault grid [clusters_per_side]   the lookup grid of a layer with 4 * clusters^2 cells of
//                                                   more than 2048 boxes each (default 133: 36 million boxes, 2 GB)
// Without a GPU only the CPU answers are compared with set identities.
#include "box_select.hpp"
#include "flat_kernel.hpp"
#include "gpu_flat_kernel.hpp"
#include "hier_topo.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <tuple>
#include <vector>

using namespace hb;

struct Sig {                                    // region, summed area, boxes
    std::vector<std::tuple<int32_t, int32_t, int32_t, int32_t>> region;
    uint64_t sum = 0, once = 0; size_t n = 0;   // once: the area of the region
};
static uint64_t area(const flat::Boxes& v) {
    uint64_t s = 0;
    for (const auto& b : v) s += (uint64_t)((int64_t)b.x2 - b.x1) * (uint64_t)((int64_t)b.y2 - b.y1);
    return s;
}
static Sig sig(flat::Boxes v) {
    flat::gpu_flat_test_fault(0, 0);
    Sig s; s.sum = area(v); s.n = v.size();
    const auto m = flat::merge_layer(std::move(v), false);
    s.once = area(m->box());
    for (const auto& b : m->box()) s.region.emplace_back(b.y1, b.x1, b.y2, b.x2);
    std::sort(s.region.begin(), s.region.end());
    return s;
}

static flat::Boxes layer(size_t n, int64_t chip, uint64_t seed) {
    std::mt19937_64 rng(seed);
    auto R = [&](int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); };
    flat::Boxes v;
    auto put = [&](int64_t x, int64_t y, int64_t w, int64_t h) {
        v.push_back(flat::B32{ (int32_t)x, (int32_t)y, (int32_t)(x + w), (int32_t)(y + h) }); };
    while (v.size() < n) {
        const int64_t x = R(0, chip), y = R(0, chip), w = R(15, 120), h = R(15, 120);
        put(x, y, w, h);
        if (R(0, 1)) put(x + w - 5, y, R(15, 160), R(12, 50));
        if (R(0, 7) == 0) for (int k = 0; k < 40; ++k) put(x + 9 * k, y + 7 * k, 12, 14);      // a polygon of many boxes
    }
    for (int i = 0; i < 6; ++i) { put(0, chip * i / 6, chip, 40); put(chip * i / 6, 0, 40, chip); }  // wide straps
    return v;
}

static flat::Boxes copy(const flat::Boxes& v) { flat::Boxes r; r.resize(v.size()); std::copy(v.begin(), v.end(), r.begin()); return r; }

// Stacks of equal boxes, each on a corner of four grid cells: the GPU's grid must be that of the CPU.
static int crowded_grid(int k) {
    const int per = 2050, side = 1 << 24;
    flat::Boxes v; v.resize((size_t)k * k * per + 2);
    size_t m = 0;
    v[m++] = flat::B32{ 0, 0, 10, 10 }; v[m++] = flat::B32{ side - 10, side - 10, side, side };      // the hull
    const int step = side / (k + 1) / 65536 * 65536;             // a multiple of every cell size that can come out
    if (step == 0) { printf("FAIL grid: at most 254 clusters per side\n"); return 1; }
    for (int j = 1; j <= k; ++j) for (int i = 1; i <= k; ++i) for (int c = 0; c < per; ++c)
        v[m++] = flat::B32{ i * step - 9, j * step - 9, i * step + 9, j * step + 9 };
    flat::Grid c, g;
    flat::gpu_flat_test_fault(1, 2); c.build(v, 1.0);
    flat::gpu_flat_test_fault(0, 0); g.build(v, 1.0);
    const long failed = flat::gpu_flat_test_failed();
    size_t huge = 0;
    for (size_t i = 0; i + 1 < c.off.size(); ++i) huge += c.off[i + 1] - c.off[i] > 2048;
    const bool same = c.nx == g.nx && c.ny == g.ny && c.shx == g.shx && c.shy == g.shy && c.off.size() == g.off.size() && c.idx.size() == g.idx.size()
                   && std::equal(c.off.begin(), c.off.end(), g.off.begin()) && std::equal(c.idx.begin(), c.idx.end(), g.idx.begin());
    const bool ok = same && huge == 4 * (size_t)k * k && failed == 0;
    printf("%s crowded grid: %zu boxes, %lld x %lld cells, %zu with more than 2048 entries, %ld GPU errors, grids %s%s\n", ok ? "PASS" : "FAIL", v.size(),
           (long long)c.nx, (long long)c.ny, huge, failed, same ? "equal" : "differ", flat::gpu_flat_enabled(v.size()) ? "" : " (no GPU: CPU only)");
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "grid") return crowded_grid(argc > 2 ? atoi(argv[2]) : 133);
    const size_t N = argc > 1 ? strtoull(argv[1], nullptr, 10) : 20000;
    const uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 7;
    const long maxf = argc > 3 ? atol(argv[3]) : 400;
    const bool gpu = flat::gpu_flat_enabled(N);
    const int64_t chip = (int64_t)(std::sqrt((double)N) * 90.0);
    const flat::Boxes ra = layer(N, chip, seed), rb = layer(N * 3 / 4, chip, seed + 1);
    auto A = flat::merge_layer(copy(ra), true), B = flat::merge_layer(copy(rb), true);
    TopoParam P; P.lo = 500; P.hi = 15000;

    std::vector<std::pair<std::string, std::function<flat::Boxes()>>> ops;
    ops.emplace_back("merge", [&] { return copy(flat::merge_layer(copy(ra), true)->box()); });
    const std::pair<const char*, int> bools[] = { { "AND", OP_AND }, { "OR", OP_OR }, { "NOT", OP_NOT }, { "XOR", OP_XOR } };
    for (const auto& o : bools) {
        const int op = o.second;
        ops.emplace_back(o.first, [&, op] { return flat::bool_op(*A, *B, op).take(); });
    }
    ops.emplace_back("OR swapped", [&] { return flat::bool_op(*B, *A, OP_OR).take(); });
    ops.emplace_back("GROW", [&] { return flat::grow_op(*A, 5).take(); });
    ops.emplace_back("SHRINK", [&] { return flat::shrink_op(*A, 5).take(); });
    for (int op : { T_INTERACT, T_INSIDE, T_CONTAINS, T_OVERLAPS, T_AREA, T_PERIMETER, T_RECT, T_INSIDE_EDGE })
        ops.emplace_back("topo " + std::to_string(op), [&, op] {
            uint64_t np = 0; const bool unary = op == T_AREA || op == T_PERIMETER || op == T_RECT;
            return flat::topo_op(*A, unary ? nullptr : B.get(), op, P, np).take(); });
    for (int op : { D_WIDTH, D_SPACE, D_ENCL })
        ops.emplace_back("dim " + std::to_string(op), [&, op] { return flat::dim_op(*A, op == D_ENCL ? B.get() : nullptr, op, 30).take(); });
    for (int op : { 101, 102, 103, 121 })
        ops.emplace_back("box_select " + std::to_string(op), [&, op] {
            flat::Result r; flat::box_select(A->box().data(), A->box().size(), B->box().data(), B->box().size(), op, r); return r.take(); });

    int fails = 0; long faults = 0;
    std::vector<Sig> ref;
    for (auto& o : ops) {
        flat::gpu_flat_test_fault(1, 2);
        const Sig cpu = sig(o.second());
        flat::gpu_flat_drop_caches();
        flat::gpu_flat_test_fault(0, 0);
        flat::Boxes b = o.second(); const long nchk = flat::gpu_flat_test_checks();
        const Sig as_is = sig(std::move(b));
        const bool disjoint = ref.size() < 6;       // merge and the Booleans: no place twice
        auto good = [&](const Sig& s) { return (!disjoint || s.sum == s.once) && s.region == cpu.region && (s.sum == cpu.sum || s.sum == as_is.sum); };
        int bad = 0;
        if (!good(cpu)) { ++bad; printf("  %s: every check failing: sum %llu, area %llu\n", o.first.c_str(), (unsigned long long)cpu.sum, (unsigned long long)cpu.once); }
        if (!good(as_is)) { ++bad; printf("  %s: GPU sum %llu, CPU %llu, regions %s\n", o.first.c_str(), (unsigned long long)as_is.sum,
                                          (unsigned long long)cpu.sum, as_is.region == cpu.region ? "equal" : "differ"); }
        const long step = std::max(1L, nchk / maxf);
        for (int mode : { 1, 3 }) for (long k = 1; k <= nchk; k += step) {
            flat::gpu_flat_drop_caches();
            flat::gpu_flat_test_fault(k, mode); ++faults;
            flat::Boxes r = o.second(); const bool unseen = flat::gpu_flat_test_failed() == 0;
            const Sig s = sig(std::move(r));
            if (unseen && ++bad <= 4) printf("  %s: mode %d, check %ld of %ld: the failure was not noticed\n", o.first.c_str(), mode, k, nchk);
            if (!good(s) && ++bad <= 4)
                printf("  %s: mode %d, check %ld of %ld: sum %llu, should be %llu, regions %s\n", o.first.c_str(), mode, k, nchk,
                       (unsigned long long)s.sum, (unsigned long long)cpu.sum, s.region == cpu.region ? "equal" : "differ");
        }
        printf("[%-4s] %-14s %8zu boxes, %4ld checks, %d wrong\n", bad ? "FAIL" : "ok", o.first.c_str(), cpu.n, nchk, bad);
        fails += bad; ref.push_back(cpu);
    }
    // 1..4: AND OR NOT XOR; merged layers and Boolean results are disjoint
    const uint64_t a = area(A->box()), b = area(B->box());
    if (ref[1].sum + ref[3].sum != a || ref[2].sum + ref[1].sum != a + b || ref[4].sum + ref[1].sum != ref[2].sum) { ++fails; printf("FAIL set identities\n"); }
    flat::gpu_flat_drop_caches();
    printf("%s test_gpu_flat_fault: %zu operations, %ld faults%s, %d wrong\n", fails ? "FAIL" : "PASS", ops.size(), faults,
           gpu ? "" : " (no GPU: CPU only)", fails);
    return fails ? 1 : 0;
}
