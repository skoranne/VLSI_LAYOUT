// test_hier_flat.cpp -- large inputs, where the kernels switch to their tiled / parallel forms.
//   1. region_op, dim_flat, topo_flat_par == the sequential forms (which test_hier_topo and
//      test_hier_dim compare with pixel oracles): in_worker() keeps a call sequential
//   2. the flat pass (flat_result_wanted) == the hierarchical plan on random nested hierarchies,
//      for every selector, predicate and dimensional check
//   3. plans and layers kept between operations give the same answers as fresh ones
//   4. flat_kernel (kept merged layers) == the sequential forms, on sparse, crowded and abutting
//      layers, with corner-only contacts, duplicates and boxes without area; its Booleans, sizes
//      and merged layers are disjoint
//   5. box_select == every box of A against every box of B, edges unit by unit
//   6. boxes over many grid cells, whose work is shared between threads, give the same boxes
//   8. a polygon of very many boxes, merged in bands, has the boxes of one sweep
// Shapes: crowded small boxes, long wires that cross every tile, abutting rows, coordinates on
// both sides of zero.  Every case asserts a result that is not empty where one is expected.
// usage: test_hier_flat [seed [4]]    any second argument: sections 4 to 6 only
#include "hier_flat.hpp"
#include "hier_topo.hpp"
#include "kernel_util.hpp"
#include "box_select.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <tuple>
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

static flat::Boxes to_flat(const std::vector<Box>& v) { flat::Boxes o; for (auto& b : v) o.push_back(flat::B32{ (int32_t)b.x1, (int32_t)b.y1, (int32_t)b.x2, (int32_t)b.y2 }); return o; }
static std::vector<Box> from_flat(const flat::Boxes& v) { std::vector<Box> o; for (auto& b : v) o.push_back(Box{ b.x1, b.y1, b.x2, b.y2 }); return o; }
// same region as the canonical r; disjoint: the areas of the boxes add up to it
static bool same_region(const flat::Boxes& f, const std::vector<Box>& r, bool disjoint) {
    detail::WorkerScope w; const std::vector<Box> v = from_flat(f);
    for (auto& b : v) if (!okb(b)) return false;
    return eq(region_merge(v), r) && (!disjoint || region_area(v) == region_area(r));
}
// small shapes on a coarse grid: many abutments, corner contacts and equal polygons
static std::vector<Box> lattice(size_t n, int64_t span, int64_t maxw) {
    std::vector<Box> v;
    for (size_t i = 0; i < n; ++i) { const int64_t x = 10 * R(-span, span), y = 10 * R(-span, span); v.push_back(Box{ x, y, x + 10 * R(1, maxw), y + 10 * R(1, maxw) }); if (i % 50 == 0) { v.push_back(v.back()); v.push_back(Box{ x, y, x, y + 40 }); } }
    return v;
}
static bool same_boxes(flat::Boxes a, flat::Boxes b) {
    auto lt = [](const flat::B32& p, const flat::B32& q) { return std::tie(p.x1, p.y1, p.x2, p.y2) < std::tie(q.x1, q.y1, q.x2, q.y2); };
    std::sort(a.begin(), a.end(), lt); std::sort(b.begin(), b.end(), lt);
    return a.size() == b.size() && (a.empty() || !memcmp(a.data(), b.data(), a.size() * sizeof a[0]));
}
// ---- 5: the relations as design_topo_impl.f90 and edge_cover.f90 state them
static bool brute_box(int base, const flat::B32& a, const flat::Boxes& B) {
    bool over = false, side = false, point = false, inside = false, holds = false, same = false, covers = false, covered = false, proper = false;
    for (auto& b : B) {
        const int64_t dx = std::min(a.x2, b.x2) - (int64_t)std::max(a.x1, b.x1), dy = std::min(a.y2, b.y2) - (int64_t)std::max(a.y1, b.y1);
        if (dx < 0 || dy < 0) continue;
        const bool in = b.x1 <= a.x1 && a.x2 <= b.x2 && b.y1 <= a.y1 && a.y2 <= b.y2, ho = a.x1 <= b.x1 && b.x2 <= a.x2 && a.y1 <= b.y1 && b.y2 <= a.y2;
        const bool rim = a.x1 == b.x1 || a.x2 == b.x2 || a.y1 == b.y1 || a.y2 == b.y2, ov = dx > 0 && dy > 0, sd = !ov && (dx > 0 || dy > 0);
        inside |= in; holds |= ho; same |= in && ho; over |= ov; side |= sd; point |= !ov && !sd; proper |= ov && !in && !ho;
        covered |= in && (rim || sd); covers |= ho && (rim || sd);
    }
    switch (base) {
    case 101: return over;
    case 103: return over && !inside;
    case 105: return side && !over;
    case 107: return inside;
    case 109: case 121: return !over && !side && !point;
    case 119: return same;
    case 123: return (side || point) && !over;
    case 125: return proper;
    case 127: return covers;
    case 129: return covered;
    default: return holds;
    }
}
static bool brute_edge(int base, const flat::B32& a, int e, const flat::Boxes& B) {     // e: 0 bottom, 1 top, 2 left, 3 right
    auto cov = [&](int64_t x, int64_t y) { for (auto& b : B) if (b.x1 <= x && x < b.x2 && b.y1 <= y && y < b.y2) return true; return false; };   // the unit square at x, y
    const bool h = e < 2; const int64_t c = e == 0 ? a.y1 : e == 1 ? a.y2 : e == 2 ? a.x1 : a.x2;
    bool all = true, ci = false, co = false, touch = false;
    for (int64_t t = h ? a.x1 : a.y1; t < (h ? a.x2 : a.y2); ++t) {
        const bool up = h ? cov(t, c) : cov(c, t), dn = h ? cov(t, c - 1) : cov(c - 1, t), in = e == 0 || e == 2 ? up : dn, out = e == 0 || e == 2 ? dn : up;
        all &= up && dn; ci |= in && !out; co |= out && !in;
    }
    for (auto& b : B) touch |= h ? b.y1 <= c && c <= b.y2 && b.x1 <= a.x2 && b.x2 >= a.x1 : b.x1 <= c && c <= b.x2 && b.y1 <= a.y2 && b.y2 >= a.y1;
    return base == 111 ? all : base == 113 ? !touch : base == 115 ? ci : co;
}
static void select_case(const std::vector<Box>& A, const std::vector<Box>& B, int k) {
    const flat::Boxes a = to_flat(A), b = to_flat(B);
    for (int op = 101; op <= 132; ++op) {
        const int base = op - (op - 101) % 2; const bool neg = op != base; flat::Boxes r;
        const bool edges = base >= 111 && base <= 117;
        for (auto& x : a) {
            if (!edges) { if (brute_box(base, x, b) != neg) r.push_back(x); continue; }
            for (int e = 0; e < 4; ++e) if (brute_edge(base, x, e, b) != neg) {
                flat::B32 s = e == 0 ? flat::B32{ x.x1, x.y1, x.x2, x.y1 + 1 } : e == 1 ? flat::B32{ x.x1, x.y2, x.x2, x.y2 + 1 } : e == 2 ? flat::B32{ x.x1, x.y1, x.x1 + 1, x.y2 } : flat::B32{ x.x2, x.y1, x.x2 + 1, x.y2 };
                if (e < 2) { if (s.x2 - s.x1 > 2) { ++s.x1; --s.x2; } } else if (s.y2 - s.y1 > 2) { ++s.y1; --s.y2; }
                r.push_back(s);
            }
        }
        flat::Result f; const bool ok = flat::box_select(a.data(), a.size(), b.data(), b.size(), op, f);
        check(ok && same_boxes(f.take(), r), !r.empty(), "box select", op, k);
    }
}
// ---- 6
static void wide_case(const std::vector<Box>& A, const std::vector<Box>& B, int k) {
    const auto a = flat::merge_layer(to_flat(A)), b = flat::merge_layer(to_flat(B)); const int64_t lim = flat::wide_cells();
    for (int op : { OP_AND, OP_OR, OP_NOT, OP_XOR }) for (int64_t w : { 4, 40, 400 }) {
        const flat::Boxes one = flat::bool_op(*a, *b, op).take(); flat::wide_cells() = w; const flat::Boxes many = flat::bool_op(*a, *b, op).take(); flat::wide_cells() = lim;
        check(same_boxes(one, many), !one.empty(), "wide boxes", op, k);
    }
}
// one polygon of more than flat::kBigPolygon boxes, which is merged in bands: a mesh of nv tall and nh
// wide wires, small boxes hung on it (many end at the same y, so the cuts meet edges), and islands
static void big_case(int nv, int nh, size_t n, int64_t maxw, int k) {
    const int64_t S = 6000; std::vector<Box> v;
    for (int i = 0; i < nv; ++i) { const int64_t x = R(-S, S); v.push_back(Box{ x, -S, x + R(1, 9), S }); }
    for (int i = 0; i < nh; ++i) { const int64_t y = R(-S, S - 9); v.push_back(Box{ -S, y, S, y + R(1, 9) }); }
    v.push_back(Box{ -S, -S, S, -S + 4 }); v.push_back(Box{ -S, -S, -S + 4, S });
    while (v.size() < n) { const int64_t w = R(1, maxw), h = 5 * R(1, 1 + maxw / 5), x = R(-S, S), y = 5 * R(-S / 5, S / 5); v.push_back(Box{ x, y, x + w, y + h }); if (R(0, 3) == 0) v.push_back(Box{ x + w, y, x + 2 * w, y + h }); }
    // a solid row of abutting boxes that everything above it can connect through
    for (int64_t y = -S; y < S; y += 20) for (int64_t x = -S; x < S; x += 400) if (k == 3) v.push_back(Box{ x, y, x + 400, y + 11 });
    const auto m = flat::merge_layer(to_flat(v)); size_t most = 0;
    for (size_t q = 0; q < m->npoly(); ++q) most = std::max(most, (size_t)(m->at(q + 1) - m->at(q)));
    std::vector<Box> g; g.reserve(m->box().size()); for (auto& b : m->box()) g.push_back(Box{ b.x1, b.y1, b.x2, b.y2 });
    std::sort(g.begin(), g.end(), [](const Box& p, const Box& q) { return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1; });
    printf("big case %d: %zu boxes, %zu merged, largest polygon %zu\n", k, v.size(), g.size(), most);
    check(eq(g, region_merge(v)), most > 50000, "big polygon", 0, k);
}
static void kernel_case(const std::vector<Box>& A, const std::vector<Box>& B, int k) {
    TopoParam P; P.lo = 20; P.hi = 900;
    const auto a = flat::merge_layer(to_flat(A)), b = flat::merge_layer(to_flat(B));
    std::vector<Box> am, bm; { detail::WorkerScope w; am = region_merge(A); bm = region_merge(B); }
    check(same_region(a->box(), am, true) && same_region(b->box(), bm, true), !am.empty(), "kernel merge", 0, k);
    int np = 0; { detail::WorkerScope w; pnum_components(am, np); }
    check((size_t)np == a->npoly(), true, "kernel polygons", 0, k);
    for (int op : { OP_AND, OP_OR, OP_NOT, OP_XOR }) {
        std::vector<Box> r; { detail::WorkerScope w; r = region_op(A, B, op); }
        check(same_region(flat::bool_op(*a, *b, op).take(), r, true), !r.empty(), "kernel boolean", op, k);
    }
    for (int op = 30; op < 92; ++op) if (flat::supported_topo(op)) {
        TopoOut s; { detail::WorkerScope w; s = topo_flat(A, topo_is_pred(op) ? std::vector<Box>() : B, op, P); }
        uint64_t n = 0; const flat::Boxes f = flat::topo_op(*a, topo_is_pred(op) ? nullptr : b.get(), op, P, n).take();
        if (topo_is_edge(op)) check(same_boxes(f, to_flat(edges_to_boxes(s.edges))), !s.edges.empty(), "kernel edges", op, k);
        else check(n == s.npoly && same_region(f, s.region, true), !s.region.empty(), "kernel selector", op, k);
    }
    for (int op : { D_WIDTH, D_SPACE, D_ENCL }) for (int64_t d : { 7, 11, 21, 15 }) {              // fresh, longer than kept, shorter than kept
        DimOut s; { detail::WorkerScope w; s = dim_flat(op, A, B, { d })[0]; s.h.insert(s.h.end(), s.v.begin(), s.v.end()); s.h = region_merge(s.h); }
        check(same_region(flat::dim_op(*a, op == D_ENCL ? b.get() : nullptr, op, d).take(), s.h, true), !s.h.empty(), "kernel dim", op, k);
    }
    for (int64_t d : { 1, 3, 6 }) {      // erosion: A minus the complement grown by d
        const Box h{ -200000, -200000, 200000, 200000 };
        detail::WorkerScope w;
        std::vector<Box> c = region_op({ h }, A, OP_NOT);
        for (auto& x : c) x = Box{ x.x1 - d, x.y1 - d, x.x2 + d, x.y2 + d };
        const std::vector<Box> r = region_op(A, c, OP_NOT);
        check(same_region(flat::shrink_op(*a, d).take(), r, true), !r.empty(), "kernel shrink", (int)d, k);
        std::vector<Box> g = A; for (auto& x : g) x = okb(x) ? Box{ x.x1 - d, x.y1 - d, x.x2 + d, x.y2 + d } : x;
        check(same_region(flat::grow_op(*a, d).take(), region_merge(g), false), true, "kernel grow", (int)d, k);
    }
}

// ---- 7: long straps.  n of them, in rows of pitch p over a chip of width span, cut here and there
static std::vector<Box> straps(size_t n, int64_t p, int64_t span, bool vertical) {
    std::vector<Box> v;
    for (size_t i = 0; i < n; ++i) {
        const int64_t y = -(int64_t)n * p / 2 + (int64_t)i * p, h = p * 2 / 5, c = R(-span / 2, span / 2);
        for (Box b : { Box{ -span, y, c, y + h }, Box{ c + (i % 7 ? 0 : 5), y, span, y + h } }) v.push_back(vertical ? Box{ b.y1, b.x1, b.y2, b.x2 } : b);
    }
    return v;
}
// Every lookup reads a whole cell: over a bundle of straps the cells must stay thin across it.
static void strap_grid(bool vertical) {
    const flat::Boxes v = to_flat(straps(10000, 20, 100000, vertical));
    flat::Grid g; g.build(v, 1); uint32_t most = 0;
    for (size_t c = 0; c < (size_t)(g.nx * g.ny); ++c) most = std::max(most, g.off[c + 1] - g.off[c]);
    check(most <= 16 && g.idx.size() <= 5 * v.size() + 1024 && (size_t)(g.nx * g.ny) <= 4 * v.size() + 1024, most > 0, "strap grid", (int)most, vertical);
}

int main(int argc, char** argv) {
    setvbuf(stdout, nullptr, _IOLBF, 0);
    setenv("HIERBOOL_THREADS", "8", 0);          // the parallel forms also on a small machine
    rng.seed(argc > 1 ? strtoull(argv[1], nullptr, 10) : 1);
    static const int SEL[] = { 30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,60,61,62,63,64,65,66,67,80,81,82,83,84,85,86,87,88,89,90,91 };
    TopoParam P; P.lo = 30; P.hi = 400;
    const bool only4 = argc > 2;                 // any second argument: section 4 only
    // ---- 1
    for (int k = 0; k < 2 && !only4; ++k) {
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
    for (int k = 0; k < 10 && !only4; ++k) {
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
    // ---- 4
    int kc = 0;
    kernel_case(field(9000, 1500, 25, 6), field(7000, 1500, 25, 6), kc++);
    kernel_case(field(9000, 6000, 40, 4), field(3000, 6000, 40, 2), kc++);
    kernel_case(field(2000, 6000, 40, 2), field(9000, 6000, 40, 4), kc++);
    kernel_case(lattice(4000, 100, 4), lattice(4000, 100, 4), kc++);
    kernel_case(lattice(3000, 200, 3), lattice(9000, 200, 6), kc++);
    kernel_case({ Box{ 0, 0, 40, 40 } }, { Box{ 10, 10, 20, 20 } }, kc++);
    kernel_case(lattice(500, 60, 3), {}, kc++);
    // ---- 5
    kc = 0;
    { std::vector<Box> s = lattice(700, 12, 3), t = lattice(500, 12, 5); for (auto* v : { &s, &t }) v->erase(std::remove_if(v->begin(), v->end(), [](const Box& b) { return !okb(b); }), v->end());
      s.insert(s.end(), t.begin(), t.begin() + 40);                                  // equal boxes
      select_case(s, t, kc++); select_case(t, s, kc++); }
    select_case(field(500, 150, 25, 6), field(400, 150, 40, 6), kc++);
    select_case(field(300, 400, 9, 2), field(300, 400, 9, 8), kc++);
    select_case(field(60, 60, 9, 2), {}, kc++);
    { // rails over many boxes: more neighbours than the GPU takes for one box
      std::vector<Box> s = field(300, 400, 9, 2), t = field(900, 400, 9, 8);
      for (int i = 0; i < 8; ++i) { const int64_t y = -350 + 90 * i; s.insert(s.begin() + 37 * i, Box{ -400, y, 400, y + 4 }); t.push_back(Box{ -400 + i, y + (i & 3), 380, y + 4 }); }
      select_case(s, t, kc++); select_case(t, s, kc++); }
    // ---- 6
    wide_case(field(200, 1500, 900, 40), field(9000, 1500, 25, 6), 0);
    wide_case({ Box{ -900, -900, 900, 900 }, Box{ -900, 1000, 900, 1100 } }, lattice(3000, 100, 3), 1);
    wide_case(lattice(3000, 100, 3), { Box{ -900, -900, 900, 900 }, Box{ -900, 1000, 900, 1100 } }, 2);
    // ---- 7
    strap_grid(false); strap_grid(true);
    { const std::vector<Box> h = straps(300, 20, 6000, false), v = straps(200, 30, 6000, true); std::vector<Box> m = h, c = field(3000, 3000, 25, 2);
      m.insert(m.end(), v.begin(), v.end()); c.insert(c.end(), h.begin(), h.begin() + 40);
      kc = 100;
      kernel_case(h, straps(300, 20, 6000, false), kc++); kernel_case(h, v, kc++); kernel_case(v, h, kc++);
      kernel_case(m, c, kc++); kernel_case(c, m, kc++);
      wide_case(h, v, 3); wide_case(v, m, 4); }
    // ---- 8
    big_case(400, 300, 170000, 40, 0); big_case(3, 2000, 200000, 7, 1); big_case(2000, 3, 150000, 60, 2); big_case(1, 1, 150000, 3, 3);
    printf("%s test_hier_flat: %ld checks, %ld with a result, %ld failures\n", fails || nonempty < checks / 2 ? "FAIL" : "PASS", checks, nonempty, fails);
    return fails || nonempty < checks / 2;
}
