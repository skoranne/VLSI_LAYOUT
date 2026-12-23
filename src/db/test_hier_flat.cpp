// test_hier_flat.cpp -- large inputs, where the kernels switch to their tiled / parallel forms.
//   1. region_op, dim_flat, topo_flat_par == the sequential forms (which test_hier_topo and
//      test_hier_dim compare with pixel oracles): in_worker() keeps a call sequential
//   2. the flat pass (flat_result_wanted) == the hierarchical plan on random nested hierarchies,
//      for every selector, predicate and dimensional check
//   3. plans and layers kept between operations give the same answers as fresh ones
// Shapes: crowded small boxes, long wires that cross every tile, abutting rows, coordinates on
// both sides of zero.  Every case asserts a result that is not empty where one is expected.
// usage: test_hier_flat [seed]
#include "hier_flat.hpp"
#include "hier_topo.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace hb;
static std::mt19937_64 rng;
static int64_t R(int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); }
static long fails = 0, checks = 0, nonempty = 0;
static void check(bool ok, bool ne, const char* what, int op, int k) { ++checks; nonempty += ne; if (!ok) { ++fails; fflush(stdout); printf("FAIL %s op=%d case=%d\n", what, op, k); } }
static bool eq(const Box& a, const Box& b) { return a.x1 == b.x1 && a.y1 == b.y1 && a.x2 == b.x2 && a.y2 == b.y2; }
static bool eq(const std::vector<Box>& a, const std::vector<Box>& b) { if (a.size() != b.size()) return false; for (size_t i = 0; i < a.size(); ++i) if (!eq(a[i], b[i])) return false; return true; }

static std::vector<Box> field(size_t n, int64_t span, int64_t maxw, size_t wires) {
    std::vector<Box> v;
    for (size_t i = 0; i < n; ++i) { const int64_t x = R(-span, span), y = R(-span / 2, span); v.push_back(Box{ x, y, x + R(1, maxw), y + R(1, maxw) }); }
    for (size_t i = 0; i < wires; ++i) {
        const int64_t c = R(-span, span), a = R(-span, 0), b = R(1, span), w = R(1, 6);
        v.push_back(i & 1 ? Box{ a, c, b, c + w } : Box{ c, a, c + w, b });
    }
    for (int64_t y = -span; y < -span / 2; y += 7) for (int64_t x = -span; x < span; x += 40) v.push_back(Box{ x, y, x + 40, y + 5 });   // abutting rows
    return v;
}
static Dag random_dag(size_t leafboxes) {
    Dag g; const int nc = 5; g.cells.resize(nc);
    for (int c = 0; c < nc; ++c) {
        Cell& C = g.cells[(size_t)c]; C.name = "c" + std::to_string(c);
        const int64_t s = 60 << c / 2;
        for (size_t i = 0; i < leafboxes; ++i) {
            const int64_t x = R(-s, s), y = R(-s, s);
            (i % 3 ? C.a : C.b).push_back(Box{ x, y, x + R(1, 25), y + R(1, 25) });
        }
        if (c) for (int k = 0; k < 2; ++k) {
            Place p; p.child = (int)R(std::max(0, c - 2), c - 1);
            bool ok = false; p.t = Xf::from_ldb(90.0 * (double)R(0, 3), (int)R(0, 1), 1.0, R(-s, s), R(-s, s), ok);
            if (R(0, 1)) { p.cols = R(1, 3); p.rows = R(1, 2); p.ux = R(20, 150); p.vy = R(20, 150); }
            C.pl.push_back(p);
        }
    }
    g.roots.assign(1, nc - 1);
    return g;
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IOLBF, 0);
    setenv("HIERBOOL_THREADS", "8", 0);          // the parallel forms also on a small machine
    rng.seed(argc > 1 ? strtoull(argv[1], nullptr, 10) : 1);
    static const int SEL[] = { 30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,60,61,62,63,64,65,66,67,80,81,82,83,84,85,86,87,88,89,90,91 };
    TopoParam P; P.lo = 30; P.hi = 400;
    // ---- 1
    for (int k = 0; k < 2; ++k) {
        const int64_t span = k == 0 ? 2000 : 7000;      // crowded .. sparse
        const std::vector<Box> A = field(60000, span, 12, 24), B = field(45000, span, 12, 16);
        for (int op : { OP_AND, OP_OR, OP_NOT, OP_XOR }) {
            std::vector<Box> p = region_op(A, B, op), s; { detail::WorkerScope w; s = region_op(A, B, op); }
            check(eq(p, s), !s.empty(), "region_op", op, k);
        }
        const std::vector<int64_t> ds = { 3, 9 };
        for (int op : { D_WIDTH, D_SPACE, D_ENCL }) {
            std::vector<DimOut> p = dim_flat(op, A, B, ds), j = dim_flat(op, A, B, ds, true), s; { detail::WorkerScope w; s = dim_flat(op, A, B, ds); }
            for (size_t i = 0; i < ds.size(); ++i) {
                check(dim_same(p[i], s[i]), !s[i].h.empty() && !s[i].v.empty(), "dim_flat", op, k);
                std::vector<Box> u = s[i].h; u.insert(u.end(), s[i].v.begin(), s[i].v.end());
                check(eq(j[i].h, region_merge(u)) && j[i].v.empty() && j[i].e == s[i].e, true, "dim_flat joined", op, k);
            }
        }
        // few wires: the sequential selector scans them for every box
        const std::vector<Box> At = field(51000, span, 12, 8), Bt = field(20000, span, 12, 8);
        if (k) for (int op : { 30, 33, 36, 39, 42, 44, 50, 60, 66, 80, 83, 88, 90 }) {
            TopoOut p = topo_flat_par(At, Bt, op, P), s; { detail::WorkerScope w; s = topo_flat(At, Bt, op, P); }
            check(p.npoly == s.npoly && eq(p.region, s.region) && p.edges == s.edges, !s.region.empty() || !s.edges.empty(), "topo_flat_par", op, k);
        }
    }
    // ---- 2, 3
    uint64_t uid = 1000;
    for (int k = 0; k < 10; ++k) {
        Dag g = random_dag(k % 2 ? 12 : 60), kept = g;
        kept.uid = ++uid; kept.uid_a = ++uid; kept.uid_b = ++uid;
        bool ov = false; const int root = g.roots[0];
        auto one = [&](auto&& fn) { flat_result_wanted() = true; auto r = fn(); flat_result_wanted() = false; return r; };
        for (int op : SEL) {
            const TopoOut h = flatten_topo(hier_topo(g, op, 50000000, P), root, 50000000, ov), c = flatten_topo(hier_topo(kept, op, 50000000, P), root, 50000000, ov);
            const TopoResult fr = one([&] { return hier_topo(kept, op, 50000000, P); });
            const TopoOut f = flatten_topo(fr, root, 50000000, ov);
            check(fr.st.elements == 0 && fr.error.empty(), true, "flat pass not taken", op, k);
            check(h.npoly == f.npoly && eq(h.region, f.region) && h.edges == f.edges, h.npoly > 0 || !h.edges.empty(), "flat pass", op, k);
            check(h.npoly == c.npoly && eq(h.region, c.region) && h.edges == c.edges, true, "kept plan", op, k);
        }
        for (int op : { D_WIDTH, D_SPACE, D_ENCL }) for (int64_t d : { 9, 4, 14 }) {        // smaller, then larger than the kept halo
            const DimOut h = flatten_dim(hier_dim(g, op, { d }), root, 50000000, ov)[0], c = flatten_dim(hier_dim(kept, op, { d }), root, 50000000, ov)[0];
            const DimOut f = flatten_dim(one([&] { return hier_dim(kept, op, { d }); }), root, 50000000, ov)[0];
            std::vector<Box> u = h.h; u.insert(u.end(), h.v.begin(), h.v.end());
            check(eq(region_merge(u), f.h) && h.e == f.e, !h.h.empty(), "flat dim", op, k);
            check(dim_same(h, c), true, "kept plan dim", op, k);
        }
        plan_cache_drop(0);
    }
    printf("%s test_hier_flat: %ld checks, %ld with a result, %ld failures\n", fails || nonempty < checks / 2 ? "FAIL" : "PASS", checks, nonempty, fails);
    return fails || nonempty < checks / 2;
}
