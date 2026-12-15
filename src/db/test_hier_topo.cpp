// test_hier_topo.cpp -- property tests for the exact polygon / edge topological selectors.
//   1. topo_flat == independent pixel oracle (every op, random A/B)
//   2. representation independence: any box decomposition of A and B gives the same result
//   3. equivariance under D4 x Z^2 (8 orientations + translation)
//   4. hierarchical == flat on random nested, deep, arrayed DAGs (abutting / overlapping /
//      gapped arrays, all 8 orientations, magnification 2), checked against topo_flat of the
//      flattened design and, when small, against the pixel oracle
// usage: test_hier_topo [n_dags] [seed]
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

static bool same(const TopoOut& a, const TopoOut& b) {
    if (a.npoly != b.npoly || a.region.size() != b.region.size() || a.edges.size() != b.edges.size()) return false;
    for (size_t i = 0; i < a.region.size(); ++i) {
        const Box &x = a.region[i], &y = b.region[i];
        if (x.x1 != y.x1 || x.y1 != y.y1 || x.x2 != y.x2 || x.y2 != y.y2) return false;
    }
    for (size_t i = 0; i < a.edges.size(); ++i) if (!(a.edges[i] == b.edges[i])) return false;
    return true;
}
static void report(const char* what, int op, const TopoOut& a, const TopoOut& b, const std::string& ctx) {
    if (fails < 12)
        fprintf(stderr, "FAIL %s op=%s %s: npoly %llu vs %llu, boxes %zu vs %zu, edges %zu vs %zu\n", what, topo_name(op),
                ctx.c_str(), (unsigned long long)a.npoly, (unsigned long long)b.npoly, a.region.size(), b.region.size(),
                a.edges.size(), b.edges.size());
    ++fails;
}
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
static TopoOut xf_out(const Xf& t, const TopoOut& a) {
    TopoOut o; o.npoly = a.npoly; o.region = region_merge(xf_all(t, a.region));
    for (auto& e : a.edges) o.edges.push_back(xf_edge(t, e));
    o.edges = edges_canon(o.edges); return o;
}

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
                static const int64_t GAP[3] = { 0, 1, 3 };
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

int main(int argc, char** argv) {
    int ndag = argc > 1 ? atoi(argv[1]) : 300;
    rng.seed(argc > 2 ? strtoull(argv[2], nullptr, 10) : 12345);

    // 1 + 2 + 3: flat selectors vs pixel oracle, decomposition independence, equivariance
    for (int it = 0; it < 400; ++it) {
        auto A = rnd_boxes((int)R(1, 12), 24, 10), B = rnd_boxes((int)R(0, 12), 24, 10);
        if (R(0, 3) == 0) B.insert(B.end(), A.begin(), A.begin() + R(0, (int64_t)A.size()));   // shared shapes (EQUAL)
        auto A2 = redecompose(A), B2 = redecompose(B);
        Xf t = rnd_d4(50);
        for (int op : OPS) {
            TopoOut f = topo_flat(A, B, op), px = topo_pixel_oracle(A, B, op);
            ++checks; if (!same(f, px)) report("flat-vs-pixel", op, f, px, "it=" + std::to_string(it));
            TopoOut f2 = topo_flat(A2, B2, op);
            ++checks; if (!same(f, f2)) report("decomposition", op, f, f2, "it=" + std::to_string(it));
            TopoOut ft = topo_flat(xf_all(t, A), xf_all(t, B), op), tf = xf_out(t, f);
            ++checks; if (!same(ft, tf)) report("equivariance", op, ft, tf, "it=" + std::to_string(it));
        }
    }
    printf("flat: %ld checks (pixel oracle, re-decomposition, D4xZ2 equivariance), %ld failures\n", checks, fails);

    // 0: pruning arithmetic vs its specification (lean/HierBoolean/Prune.lean range1_correct)
    { long b = range1_selfcheck(12, 7, 9); ++checks; if (b) { fprintf(stderr, "FAIL range1 self-check: %ld\n", b); fails += b; }
      printf("range1: exhaustive lo,hi in [-12,12], step in [-7,7], n in [0,9]: %ld violations\n", b); }
    // 4: hierarchical vs flat
    long hchecks = 0, pixchecks = 0; uint64_t refs = 0, dirty = 0, i1 = 0, i2 = 0, maxdepth = 0;
    long double flat_inst = 0;
    for (int it = 0; it < ndag; ++it) {
        const bool sparse = it % 2 == 0;
        Dag g = rnd_dag(sparse ? (int)R(3, 8) : (int)R(3, 7), (int)R(0, 4), it % 3 == 0, sparse);
        // depth
        std::vector<int> dep(g.cells.size(), 0);
        for (size_t i = 0; i < g.cells.size(); ++i) for (auto& p : g.cells[i].pl) dep[i] = std::max(dep[i], dep[p.child] + 1);
        for (int d : dep) maxdepth = std::max<uint64_t>(maxdepth, d);
        { long b = bbox_selfcheck(g); if (b) { fprintf(stderr, "FAIL bbox self-check dag=%d: %ld\n", it, b); fails += b; } }
        for (int op : OPS) {
            if (R(0, 1)) continue;   // half the ops per DAG keeps the run short
            TopoResult HR = hier_topo(g, op);
            if (!HR.error.empty()) { fprintf(stderr, "hier error: %s\n", HR.error.c_str()); ++fails; continue; }
            refs += HR.st.clean_refs; dirty += HR.st.dirty_occurrences; i1 += HR.st.i1; i2 += HR.st.i2;
            for (int r : g.roots) {
                bool o1, o2, o3;
                auto A = flatten_dag(g, r, true, 2000000, o1), B = flatten_dag(g, r, false, 2000000, o2);
                if (o1 || o2) continue;
                flat_inst += (long double)A.size();
                TopoOut F = topo_flat(A, B, op), H = flatten_topo(HR, r, 4000000, o3);
                if (o3) continue;
                ++hchecks; if (!same(F, H)) report("hier-vs-flat", op, H, F, "dag=" + std::to_string(it) + " root=" + g.cells[r].name);
                Box bb; std::vector<Box> AB = A; AB.insert(AB.end(), B.begin(), B.end());
                if (bbox_of(AB, bb) && (bb.x2 - bb.x1) * (bb.y2 - bb.y1) < 300000) {
                    TopoOut P = topo_pixel_oracle(A, B, op);
                    ++pixchecks; if (!same(F, P)) report("flat-vs-pixel(hier design)", op, F, P, "dag=" + std::to_string(it));
                }
            }
        }
    }
    printf("hier: %ld op x root cases vs flat (%ld also vs pixel oracle), max depth %llu, "
           "clean I0 refs %llu, dirty %llu (I1 %llu, I2 %llu), %.0Lf flat A boxes\n",
           hchecks, pixchecks, (unsigned long long)maxdepth, (unsigned long long)refs, (unsigned long long)dirty,
           (unsigned long long)i1, (unsigned long long)i2, flat_inst);
    // 5: exhaustive placement space.  Every relative placement of two occurrences (all 8
    // orientations x every offset in [-6,6]^2), for every pair of child patterns, with and without
    // parent-local geometry that touches the first occurrence, one and two levels deep (the
    // parent arrayed 1x2 in a top cell, pitch 0..7 = overlapping .. abutting .. separated).
    // Covers every I0 / I1 / I2 configuration whose footprints come within contact range.
    if (getenv("HB_TOPO_NO_EXHAUSTIVE") == nullptr) {
        struct Pat { std::vector<Box> a, b; };
        const std::vector<Pat> pats = {
            { { {0,0,2,2} }, { {1,1,3,3} } },                       // overlap
            { { {0,0,3,1}, {0,1,1,3} }, { {2,2,3,3} } },            // L (2 boxes) + corner-only B
            { { {0,0,1,1} }, {} },                                   // A only
            { {}, { {0,0,3,3} } },                                   // B only
            { { {0,0,3,3} }, { {1,1,2,2} } },                        // A contains B
            { { {1,0,2,3} }, { {0,0,1,3}, {2,0,3,3} } },             // B touches A on two edges
        };
        const int orient[8][4] = { {1,0,0,1}, {0,-1,1,0}, {-1,0,0,-1}, {0,1,-1,0},
                                   {1,0,0,-1}, {0,1,1,0}, {-1,0,0,1}, {0,-1,-1,0} };
        const std::vector<std::vector<Box>> locA = { {}, { {3,0,4,1} }, {} };
        const std::vector<std::vector<Box>> locB = { {}, {}, { {-1,-1,0,0} } };
        long ex = 0; uint64_t exr = 0, exd = 0;
        for (size_t p1 = 0; p1 < pats.size(); ++p1) for (size_t p2 = 0; p2 < pats.size(); ++p2)
        for (int o = 0; o < 8; ++o) for (int64_t dx = -6; dx <= 6; ++dx) for (int64_t dy = -6; dy <= 6; ++dy)
        for (size_t lc = 0; lc < locA.size(); ++lc) for (int lev = 1; lev <= 2; ++lev) {
            // keep the run short: level-2 only for a sparse lattice of offsets
            if (lev == 2 && ((dx + dy) & 3)) continue;
            Dag g;
            g.cells.resize(lev == 2 ? 4 : 3);
            g.cells[0].name = "C1"; g.cells[0].a = pats[p1].a; g.cells[0].b = pats[p1].b;
            g.cells[1].name = "C2"; g.cells[1].a = pats[p2].a; g.cells[1].b = pats[p2].b;
            Cell& P = g.cells[2]; P.name = "P"; P.a = locA[lc]; P.b = locB[lc];
            Place q1; q1.child = 0; P.pl.push_back(q1);
            Place q2; q2.child = 1; q2.t.a = orient[o][0]; q2.t.b = orient[o][1]; q2.t.c = orient[o][2]; q2.t.d = orient[o][3];
            q2.t.tx = dx; q2.t.ty = dy; P.pl.push_back(q2);
            if (lev == 2) {
                Cell& T = g.cells[3]; T.name = "TOP";
                Place q; q.child = 2; q.cols = 2; q.ux = (int64_t)((p1 + p2 + o) % 8); T.pl.push_back(q);
                g.roots = { 3 };
            } else g.roots = { 2 };
            const int root = g.roots[0];
            if (o == 0 && lc == 0) { long b = bbox_selfcheck(g); if (b) { fprintf(stderr, "FAIL bbox self-check (exhaustive)\n"); fails += b; } }
            bool o1, o2, o3;
            auto A = flatten_dag(g, root, true, 100000, o1), B = flatten_dag(g, root, false, 100000, o2);
            for (int op : OPS) {
                TopoResult HR = hier_topo(g, op);
                if (!HR.error.empty()) { fprintf(stderr, "hier error: %s\n", HR.error.c_str()); ++fails; continue; }
                exr += HR.st.clean_refs; exd += HR.st.dirty_occurrences;
                TopoOut F = topo_flat(A, B, op), H = flatten_topo(HR, root, 100000, o3);
                ++ex; if (!same(F, H)) report("exhaustive hier-vs-flat", op, H, F,
                    "p1=" + std::to_string(p1) + " p2=" + std::to_string(p2) + " o=" + std::to_string(o) +
                    " d=(" + std::to_string(dx) + "," + std::to_string(dy) + ") loc=" + std::to_string(lc) + " lev=" + std::to_string(lev));
            }
        }
        printf("exhaustive: %ld placement x op cases vs flat (clean I0 refs %llu, dirty %llu)\n",
               ex, (unsigned long long)exr, (unsigned long long)exd);
    }
    if (fails) { printf("FAIL test_hier_topo: %ld failures\n", fails); return 1; }
    printf("PASS test_hier_topo\n");
    return 0;
}
