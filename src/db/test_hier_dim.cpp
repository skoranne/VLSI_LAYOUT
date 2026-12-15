// test_hier_dim.cpp -- property tests for the DIMENSIONAL checks (WIDTH / SPACE / ENCLOSURE).
//   1. dim_flat == pixel oracle written straight from the definition (lean/HierBoolean/DimCheck.lean)
//   2. decomposition independence and D4 x Z^2 equivariance
//   3. multi-threshold: one pass at dmax == separate single-threshold runs (WIDTH < 5 and < 6 ...)
//   4. hierarchical == flat on random nested, deep, arrayed DAGs (abutting / gapped arrays, all 8
//      orientations, magnification 2), all thresholds from one plan
//   5. exhaustive placement space (two occurrences, 8 orientations, offsets in [-9,9]^2, 2 levels)
//   6. POLYGON PREDICATES (AREA, PERIMETER, BBOX_MIN/MAX, RECT, NOT_*) and the EDGE predicate
//      EDGE_LENGTH: flat vs pixel oracle, decomposition, equivariance, hierarchical vs flat
// usage: test_hier_dim [n_dags] [seed]
#include "hier_topo.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

using namespace hb;

static std::mt19937_64 rng;
static int64_t R(int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); }

static const int OPS[] = { 30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,
                           60,61,62,63,64,65,66,67 };
static long fails = 0, checks = 0;
static int64_t g_gaps[3] = { 0, 1, 3 };

static std::vector<Box> rnd_boxes(int n, int64_t span, int64_t maxw) {
    std::vector<Box> v;
    for (int i = 0; i < n; ++i) {
        int64_t x = R(0, span), y = R(0, span);
        v.push_back(Box{ x, y, x + R(1, maxw), y + R(1, maxw) });
    }
    return v;
}
// a different decomposition of the same region: canonical, then cut every box at random lines,
// and add overlapping duplicates of random pieces
static std::vector<Box> redecompose(const std::vector<Box>& v) {
    std::vector<Box> c = region_merge(v), o;
    for (auto& b : c) {
        int64_t xm = (b.x2 - b.x1 > 1) ? R(b.x1 + 1, b.x2 - 1) : b.x2;
        int64_t ym = (b.y2 - b.y1 > 1) ? R(b.y1 + 1, b.y2 - 1) : b.y2;
        Box parts[4] = { {b.x1, b.y1, xm, ym}, {xm, b.y1, b.x2, ym}, {b.x1, ym, xm, b.y2}, {xm, ym, b.x2, b.y2} };
        for (auto& p : parts) if (okb(p)) { o.push_back(p); if (R(0, 3) == 0) o.push_back(p); }
        if (R(0, 2) == 0) o.push_back(b);
    }
    std::shuffle(o.begin(), o.end(), rng);
    return o;
}
static Xf rnd_d4(int64_t tmax, int64_t m = 1) {
    bool ok; Xf t = Xf::from_ldb(90.0 * R(0, 3), (int)R(0, 1), (double)m, R(-tmax, tmax), R(-tmax, tmax), ok);
    return t;
}
static std::vector<Box> xf_all(const Xf& t, const std::vector<Box>& v) { std::vector<Box> o; for (auto& b : v) o.push_back(t.apply(b)); return o; }

// ---- random hierarchical designs ----
// dense: random offsets and pitches (overlapping instances, I1/I2 everywhere).
// sparse: instances laid out in slots and arrays at pitch = child extent + gap, gap in
// {0 (abutting), 1, 3}: most occurrences are clean (I0), abutting ones are I2, and parent-local
// geometry dropped across some slots makes I1 occurrences.
static Box cell_bbox(const Dag& g, int c, std::vector<Box>& memo, std::vector<char>& done) {
    if (done[c]) return memo[c];
    Box h{ 0, 0, 1, 1 }; bool any = false;
    const Cell& C = g.cells[c];
    for (auto* v : { &C.a, &C.b }) for (auto& b : *v) { h = any ? hull(h, b) : b; any = true; }
    for (auto& p : C.pl) {
        Box e0 = p.t.apply(cell_bbox(g, p.child, memo, done));
        int64_t cx[2] = { 0, p.cols - 1 }, rx[2] = { 0, p.rows - 1 };
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
            int64_t dx = cx[i] * p.ux + rx[j] * p.vx, dy = cx[i] * p.uy + rx[j] * p.vy;
            Box e{ e0.x1 + dx, e0.y1 + dy, e0.x2 + dx, e0.y2 + dy };
            h = any ? hull(h, e) : e; any = true;
        }
    }
    done[c] = 1; return memo[c] = h;
}
static Dag rnd_dag(int ncells, int depth_bias, bool allow_mag, bool sparse) {
    Dag g; g.cells.resize(ncells);
    std::vector<Box> memo(ncells); std::vector<char> done(ncells, 0);
    for (int i = 0; i < ncells; ++i) {
        Cell& c = g.cells[i]; c.name = "C" + std::to_string(i);
        const bool leaf = i < 2 || R(0, 4) == 0;
        int na = leaf ? (int)R(1, 5) : (int)R(0, 2), nb = leaf ? (int)R(0, 4) : (int)R(0, 2);
        int64_t span = leaf ? 10 : 30;
        if (sparse && !leaf) { na = (int)R(0, 1); nb = (int)R(0, 1); }
        for (auto& b : rnd_boxes(na, span, leaf ? 8 : 12)) c.a.push_back(b);
        for (auto& b : rnd_boxes(nb, span, leaf ? 8 : 12)) c.b.push_back(b);
        if (leaf) continue;
        int np = (int)R(1, 3);
        int64_t slot_x = 40;
        for (int k = 0; k < np; ++k) {
            Place p;
            // deep chains: prefer the previous cell (depth), sometimes any earlier cell (DAG sharing)
            p.child = (R(0, depth_bias) > 0) ? i - 1 : (int)R(0, i - 1);
            if (!sparse) {
                p.t = rnd_d4(25, (allow_mag && R(0, 9) == 0) ? 2 : 1);
                if (R(0, 2) == 0) {   // array: abutting, overlapping or gapped pitch
                    p.cols = R(1, 4); p.rows = R(1, 3);
                    int64_t pitch = R(4, 16);
                    int kind = (int)R(0, 2);
                    if (kind == 0) { p.ux = pitch; p.vy = pitch; }
                    else if (kind == 1) { p.uy = pitch; p.vx = -pitch; }       // transposed lattice
                    else { p.ux = pitch; p.uy = R(-3, 3); p.vx = R(-3, 3); p.vy = pitch; }   // skewed
                }
            } else {
                Xf o = rnd_d4(0, (allow_mag && R(0, 9) == 0) ? 2 : 1);
                Box cb = o.apply(cell_bbox(g, p.child, memo, done));
                const int64_t* GAP = g_gaps;
                int64_t gx = GAP[R(0, 2)], gy = GAP[R(0, 2)];
                p.cols = R(1, 6); p.rows = R(1, 4);
                p.ux = (cb.x2 - cb.x1) + gx; p.vy = (cb.y2 - cb.y1) + gy;
                if (R(0, 3) == 0) { std::swap(p.cols, p.rows); p.uy = p.ux; p.vx = p.vy; p.ux = 0; p.vy = 0;   // transposed
                                    p.uy = (cb.y2 - cb.y1) + gy; p.vx = (cb.x2 - cb.x1) + gx; }
                // place the array's lower-left corner at the slot origin
                p.t = o.translated(slot_x - cb.x1, -cb.y1);
                Box ext = p.t.apply(cell_bbox(g, p.child, memo, done));
                int64_t w = ext.x2 - ext.x1 + (p.cols - 1) * std::max<int64_t>(p.ux, 0) + (p.rows - 1) * std::max<int64_t>(p.vx, 0);
                slot_x += w + R(0, 4);   // next slot: abutting (0) or gapped
                // parent-local geometry across this slot sometimes (I1)
                if (R(0, 3) == 0) c.a.push_back(Box{ slot_x - w / 2, -2, slot_x - w / 2 + 3, 2 + R(0, 20) });
                if (R(0, 3) == 0) c.b.push_back(Box{ slot_x - w, 0, slot_x - w + 2, 4 });
            }
            c.pl.push_back(p);
        }
    }
    g.compute_roots();
    return g;
}

static const int DOPS[3] = { D_WIDTH, D_SPACE, D_ENCL };
static void dreport(const char* what, int op, size_t k, const DimOut& a, const DimOut& b, const std::string& ctx) {
    if (fails < 12)
        fprintf(stderr, "FAIL %s op=%s thr#%zu %s: h %zu vs %zu, v %zu vs %zu, e %zu vs %zu\n", what, dim_name(op), k, ctx.c_str(),
                a.h.size(), b.h.size(), a.v.size(), b.v.size(), a.e.size(), b.e.size());
    ++fails;
}
static DimOut canon(DimOut o) { o.h = region_merge(o.h); o.v = region_merge(o.v); o.e = edges_canon(std::move(o.e)); return o; }
static bool cmp(const char* what, int op, const std::vector<DimOut>& a, const std::vector<DimOut>& b, const std::string& ctx) {
    bool ok = true;
    for (size_t k = 0; k < a.size(); ++k) { ++checks; if (!dim_same(a[k], b[k])) { dreport(what, op, k, a[k], b[k], ctx); ok = false; } }
    return ok;
}

static const int POPS[] = { 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91 };
static TopoParam rnd_param(int op) {
    TopoParam P;
    switch (op & ~1) {
    case 80: P.lo = R(0, 20); P.hi = P.lo + R(1, 60); break;
    case 82: P.lo = R(0, 20); P.hi = P.lo + R(1, 40); break;
    default: P.lo = R(0, 6); P.hi = P.lo + R(1, 10); break;
    }
    if (R(0, 5) == 0) P.hi = INT64_MAX;
    return P;
}
static bool tsame(const TopoOut& a, const TopoOut& b) {
    if (a.npoly != b.npoly || a.region.size() != b.region.size() || !(a.edges == b.edges)) return false;
    for (size_t i = 0; i < a.region.size(); ++i) { const Box &x = a.region[i], &y = b.region[i];
        if (x.x1 != y.x1 || x.y1 != y.y1 || x.x2 != y.x2 || x.y2 != y.y2) return false; }
    return true;
}
static void tcheck(const char* what, int op, const TopoOut& a, const TopoOut& b, const std::string& ctx) {
    ++checks;
    if (tsame(a, b)) return;
    if (fails < 12) fprintf(stderr, "FAIL %s op=%s %s: npoly %llu vs %llu boxes %zu vs %zu edges %zu vs %zu\n", what, topo_name(op), ctx.c_str(),
                            (unsigned long long)a.npoly, (unsigned long long)b.npoly, a.region.size(), b.region.size(), a.edges.size(), b.edges.size());
    ++fails;
}
static TopoOut txf(const Xf& t, const TopoOut& a) {
    TopoOut o; o.npoly = a.npoly; o.region = region_merge(xf_all(t, a.region));
    for (auto& e : a.edges) o.edges.push_back(xf_edge(t, e));
    o.edges = edges_canon(o.edges); return o;
}
static void pred_tests(int ndag) {
    long c0 = checks;
    for (int it = 0; it < 800; ++it) {
        auto A = rnd_boxes((int)R(1, 10), 22, 9), B = rnd_boxes((int)R(0, 6), 22, 7);
        auto A2 = redecompose(A);
        Xf t = rnd_d4(40);
        for (int op : POPS) {
            TopoParam P = rnd_param(op);
            std::string ctx = "it=" + std::to_string(it);
            TopoOut f = topo_flat(A, B, op, P);
            tcheck("pred flat-vs-pixel", op, f, topo_pixel_oracle(A, B, op, P), ctx);
            tcheck("pred decomposition", op, f, topo_flat(A2, {}, op, P), ctx);
            tcheck("pred equivariance", op, topo_flat(xf_all(t, A), B, op, P), txf(t, f), ctx);
        }
    }
    printf("predicates flat: %ld checks (pixel oracle, re-decomposition, D4xZ2), %ld failures so far\n", checks - c0, fails);
    long hc = 0; uint64_t refs = 0;
    for (int it = 0; it < ndag; ++it) {
        const bool sparse = it % 2 == 0;
        static const int64_t GS[3][3] = { { 0, 1, 3 }, { 0, 1, 0 }, { 2, 12, 40 } };
        for (int j = 0; j < 3; ++j) g_gaps[j] = GS[it % 3][j];
        Dag g = rnd_dag(sparse ? (int)R(3, 8) : (int)R(3, 6), (int)R(0, 4), it % 3 == 0, sparse);
        for (int op : POPS) {
            TopoParam P = rnd_param(op);
            TopoResult HR = hier_topo(g, op, 50000000, P);
            if (HR.error == "element budget exceeded") continue;   // guarded refusal on a huge random DAG, not a result
            if (!HR.error.empty()) { fprintf(stderr, "pred hier error op=%s: %s\n", topo_name(op), HR.error.c_str()); ++fails; continue; }
            refs += HR.st.clean_refs;
            for (int r : g.roots) {
                bool o1, o3;
                auto A = flatten_dag(g, r, true, 1500000, o1);
                if (o1) continue;
                TopoOut H = flatten_topo(HR, r, 6000000, o3);
                if (o3) continue;
                ++hc;
                tcheck("pred hier-vs-flat", op, H, topo_flat(A, {}, op, P), "dag=" + std::to_string(it));
            }
        }
    }
    printf("predicates hier: %ld op x root cases vs flat, clean I0 refs %llu\n", hc, (unsigned long long)refs);
}

int main(int argc, char** argv) {
    int ndag = argc > 1 ? atoi(argv[1]) : 200;
    rng.seed(argc > 2 ? strtoull(argv[2], nullptr, 10) : 4242);
    const std::vector<int64_t> DS = { 1, 2, 3, 5, 6, 8 };

    // 1-3: flat
    for (int it = 0; it < 600; ++it) {
        auto A = rnd_boxes((int)R(1, 10), 22, 9), B = rnd_boxes((int)R(0, 10), 22, 7);
        auto A2 = redecompose(A), B2 = redecompose(B);
        Xf t = rnd_d4(40);
        for (int op : DOPS) {
            auto f = dim_flat(op, A, B, DS);
            cmp("flat-vs-pixel", op, f, dim_pixel_oracle(op, A, B, DS), "it=" + std::to_string(it));
            cmp("decomposition", op, f, dim_flat(op, A2, B2, DS), "it=" + std::to_string(it));
            std::vector<DimOut> tf; for (auto& x : f) tf.push_back(canon(dim_xf(t, x)));
            cmp("equivariance", op, dim_flat(op, xf_all(t, A), xf_all(t, B), DS), tf, "it=" + std::to_string(it));
            for (size_t k = 0; k < DS.size(); ++k) {   // multi-threshold == one threshold at a time
                auto one = dim_flat(op, A, B, { DS[k] });
                ++checks; if (!dim_same(one[0], f[k])) dreport("multi-threshold", op, k, f[k], one[0], "it=" + std::to_string(it));
            }
        }
    }
    printf("flat: %ld checks (pixel oracle, re-decomposition, D4xZ2 equivariance, multi-threshold), %ld failures\n", checks, fails);

    // 4: hierarchical vs flat
    long hchecks = 0; uint64_t refs = 0, dirty = 0;
    for (int it = 0; it < ndag; ++it) {
        const bool sparse = it % 2 == 0;
        static const int64_t GS[3][3] = { { 0, 1, 3 }, { 0, 9, 20 }, { 2, 12, 40 } };
        for (int j = 0; j < 3; ++j) g_gaps[j] = GS[it % 3][j];
        Dag g = rnd_dag(sparse ? (int)R(3, 8) : (int)R(3, 6), (int)R(0, 4), it % 3 == 0, sparse);
        for (int op : DOPS) {
            DimResult HR = hier_dim(g, op, DS);
            if (HR.error == "element budget exceeded") continue;
            if (!HR.error.empty()) { fprintf(stderr, "hier error: %s\n", HR.error.c_str()); ++fails; continue; }
            refs += HR.st.clean_refs; dirty += HR.st.dirty_occurrences;
            for (int r : g.roots) {
                bool o1, o2, o3;
                auto A = flatten_dag(g, r, true, 1500000, o1), B = flatten_dag(g, r, false, 1500000, o2);
                if (o1 || o2) continue;
                auto F = dim_flat(op, A, B, DS), H = flatten_dim(HR, r, 6000000, o3);
                if (o3) continue;
                ++hchecks;
                cmp("hier-vs-flat", op, H, F, "dag=" + std::to_string(it) + " root=" + g.cells[r].name);
            }
        }
    }
    printf("hier: %ld op x root cases (6 thresholds each) vs flat, clean I0 refs %llu, dirty %llu\n", hchecks,
           (unsigned long long)refs, (unsigned long long)dirty);

    // 5: exhaustive placement space
    if (!getenv("HB_DIM_NO_EXHAUSTIVE")) {
        struct Pat { std::vector<Box> a, b; };
        const std::vector<Pat> pats = {
            { { {0,0,2,3} }, { {0,0,1,1} } },
            { { {0,0,4,1}, {0,1,1,4} }, { {0,0,1,4} } },
            { { {0,0,1,1}, {3,0,4,1} }, {} },
            { { {0,0,3,3} }, { {1,1,2,2} } },
        };
        const int orient[8][4] = { {1,0,0,1}, {0,-1,1,0}, {-1,0,0,-1}, {0,1,-1,0},
                                   {1,0,0,-1}, {0,1,1,0}, {-1,0,0,1}, {0,-1,-1,0} };
        const std::vector<int64_t> DX = { 1, 3, 5 };
        long ex = 0; uint64_t exr = 0;
        for (size_t p1 = 0; p1 < pats.size(); ++p1) for (size_t p2 = 0; p2 < pats.size(); ++p2)
        for (int o = 0; o < 8; ++o) for (int64_t dx = -9; dx <= 9; ++dx) for (int64_t dy = -9; dy <= 9; ++dy)
        for (int lev = 1; lev <= 2; ++lev) {
            if (lev == 2 && ((dx + dy) & 3)) continue;
            Dag g; g.cells.resize(lev == 2 ? 4 : 3);
            g.cells[0].name = "C1"; g.cells[0].a = pats[p1].a; g.cells[0].b = pats[p1].b;
            g.cells[1].name = "C2"; g.cells[1].a = pats[p2].a; g.cells[1].b = pats[p2].b;
            Cell& P = g.cells[2]; P.name = "P";
            if ((dx ^ dy) & 1) { P.a.push_back(Box{ 6, -2, 7, 1 }); P.b.push_back(Box{ 6, -2, 7, 0 }); }
            Place q1; q1.child = 0; P.pl.push_back(q1);
            Place q2; q2.child = 1; q2.t.a = orient[o][0]; q2.t.b = orient[o][1]; q2.t.c = orient[o][2]; q2.t.d = orient[o][3];
            q2.t.tx = dx; q2.t.ty = dy; P.pl.push_back(q2);
            if (lev == 2) { Cell& T = g.cells[3]; T.name = "TOP"; Place q; q.child = 2; q.cols = 3; q.ux = 8 + (int64_t)((p1 + o) % 6); T.pl.push_back(q); g.roots = { 3 }; }
            else g.roots = { 2 };
            const int root = g.roots[0];
            bool o1, o2, o3;
            auto A = flatten_dag(g, root, true, 100000, o1), B = flatten_dag(g, root, false, 100000, o2);
            for (int op : DOPS) {
                DimResult HR = hier_dim(g, op, DX);
                if (!HR.error.empty()) { fprintf(stderr, "dim hier error: %s\n", HR.error.c_str()); ++fails; continue; }
                exr += HR.st.clean_refs;
                ++ex;
                cmp("exhaustive hier-vs-flat", op, flatten_dim(HR, root, 100000, o3), dim_flat(op, A, B, DX),
                    "p1=" + std::to_string(p1) + " p2=" + std::to_string(p2) + " o=" + std::to_string(o) + " d=(" +
                    std::to_string(dx) + "," + std::to_string(dy) + ") lev=" + std::to_string(lev));
            }
        }
        printf("exhaustive: %ld placement x op cases (3 thresholds each) vs flat, clean I0 refs %llu\n", ex, (unsigned long long)exr);
    }
    pred_tests(ndag);
    if (fails) { printf("FAIL test_hier_dim: %ld failures\n", fails); return 1; }
    printf("PASS test_hier_dim\n");
    return 0;
}
