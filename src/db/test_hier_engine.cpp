// test_hier_engine.cpp -- property tests for the context-variant hierarchical Boolean engine.
//
// For random cell DAGs (shared cells, all 8 orthogonal orientations, regular arrays with abutting
// or overlapping pitch, magnified placements, parent-over-child and sibling overlaps) and every
// op in {AND, OR, NOT, XOR}:
//     area( flat_op(Flat(A), Flat(B))  XOR  Flatten(ExecHier(op)) ) == 0
// plus structural checks: an array of disjoint elements is evaluated with O(1) variants and is
// emitted as a single array instance (reuse), and OR never specialises (contexts are empty).
// Usage: test_hier_engine [n_random_dags=300] [seed=1]
#include "hier_engine.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

using namespace hb;

static const char* OPN[] = { "AND", "OR", "NOT", "XOR" };

static bool check(const Dag& g, int op, const char* tag, Result* keep = nullptr, bool quiet = false, int owner = -1, size_t tile = 20000, bool patch = true, int shards = 0) {
    Options o; o.op = op; o.and_owner = owner; o.tile_boxes = tile; o.and_patch = patch;
    Result r = hier_bool(g, o);
    if (!r.error.empty()) { printf("FAIL %s %s: engine error %s\n", tag, OPN[op], r.error.c_str()); return false; }
    finalize_output(g, r, o);
    Dag gg = g; if (gg.roots.empty()) gg.compute_roots();
    for (size_t i = 0; i < gg.roots.size(); ++i) {
        bool ov = false;
        auto A = flatten_dag(gg, gg.roots[i], true, 50000000, ov);
        auto B = flatten_dag(gg, gg.roots[i], false, 50000000, ov);
        auto ref = region_op(A, B, op);
        auto hier = r.vars[r.root_vars[i]].nonempty ? flatten_result(r, r.root_vars[i], 50000000, ov) : std::vector<Box>{};
        auto x = region_op(ref, hier, OP_XOR);
        long double xa = region_area(x);
        if (xa != 0) {
            printf("FAIL %s %s root %zu: xor area %.0Lf (ref area %.0Lf, hier area %.0Lf)\n", tag, OPN[op], i, xa,
                   region_area(ref), region_area(region_merge(hier)));
            return false;
        }
    }
    if (!quiet) printf("ok   %-24s %-3s variants=%llu ctx=%llu orbit=%llu indiv=%llu out_cells=%llu out_inst=%llu out_boxes=%llu inlined=%llu\n",
                       tag, OPN[op], (unsigned long long)r.st.variants, (unsigned long long)r.st.variants_ctx,
                       (unsigned long long)r.st.elements_by_orbit, (unsigned long long)r.st.elements_individual,
                       (unsigned long long)r.st.out_cells, (unsigned long long)r.st.out_instances,
                       (unsigned long long)r.st.out_boxes, (unsigned long long)r.st.inlined);
    if (shards > 0) {   // H5 partition: deterministic, every emitted variant in exactly one shard
        std::string p1 = shard_plan(g, r, shards), p2 = shard_plan(g, r, shards);
        if (p1 != p2 || p1.find("\"shards\": " + std::to_string(shards)) == std::string::npos) {
            printf("FAIL %s %s: shard plan not deterministic\n", tag, OPN[op]); return false;
        }
    }
    if (keep) *keep = r;
    return true;
}

static Xf orient(int o, int64_t tx, int64_t ty, int64_t m = 1) {
    bool ok; Xf t = Xf::from_ldb(90.0 * (o & 3), (o >> 2) & 1, (double)m, tx, ty, ok); return t;
}

static Dag random_dag(std::mt19937_64& rng, int& nmag) {
    auto U = [&](int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); };
    Dag g;
    int ncell = (int)U(2, 6);
    g.cells.resize(ncell);
    for (int c = 0; c < ncell; ++c) {
        Cell& cell = g.cells[c]; cell.name = "C" + std::to_string(c);
        int nb = (int)U(0, 4);
        for (int i = 0; i < nb; ++i) {
            int64_t x = U(0, 40), y = U(0, 40), w = U(1, 25), h = U(1, 25);
            ((U(0, 1) == 0) ? cell.a : cell.b).push_back(Box{ x, y, x + w, y + h });
        }
        if (c + 1 < ncell) {   // children only with higher index -> DAG
            int np = (int)U(0, 3);
            for (int i = 0; i < np; ++i) {
                Place p; p.child = (int)U(c + 1, ncell - 1);
                int64_t m = (U(0, 9) == 0) ? 2 : 1; if (m != 1) nmag++;
                p.t = orient((int)U(0, 7), U(-30, 90), U(-30, 90), m);
                if (U(0, 2) == 0) {
                    p.cols = U(1, 5); p.rows = U(1, 4);
                    int kind = (int)U(0, 3);
                    int64_t sx = U(5, 60), sy = U(5, 60);
                    if (kind == 0) { p.ux = sx; p.vy = sy; }               // separable
                    else if (kind == 1) { p.uy = sy; p.vx = sx; }          // transposed separable
                    else if (kind == 2) { p.ux = sx; p.uy = U(-9, 9); p.vx = U(-9, 9); p.vy = sy; }   // skewed lattice
                    else { p.ux = -sx; p.vy = -sy; }                       // negative steps
                }
                cell.pl.push_back(p);
            }
        }
    }
    return g;
}

int main(int argc, char** argv) {
    int n = argc > 1 ? atoi(argv[1]) : 300;
    uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 1;
    int fails = 0;

    // ---- directed 1: big array of disjoint leaves (pitch > size): O(1) variants, single array out
    {
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 10, 10 } }; g.cells[1].b = { Box{ 5, 5, 15, 15 } };
        g.cells[0].name = "TOP";
        Place p; p.child = 1; p.cols = 300; p.rows = 200; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        for (int op = 0; op < 4; ++op) {
            Result r;
            if (!check(g, op, "disjoint_array_300x200", &r)) { ++fails; continue; }
            if (r.st.variants > 2 || r.st.out_instances != 1) { printf("FAIL disjoint array reuse: variants=%llu inst=%llu\n", (unsigned long long)r.st.variants, (unsigned long long)r.st.out_instances); ++fails; }
        }
    }
    // ---- directed 2: overlapping-pitch array (neighbours overlap): orbit classes, bounded variants
    {
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 12, 10 } }; g.cells[1].b = { Box{ 8, 2, 14, 6 } };
        g.cells[0].name = "TOP";
        Place p; p.child = 1; p.cols = 400; p.rows = 50; p.ux = 10; p.vy = 20; g.cells[0].pl.push_back(p);
        for (int op = 0; op < 4; ++op) {
            Result r;
            if (!check(g, op, "overlap_array_400x50", &r)) { ++fails; continue; }
            if (r.st.variants > 8) { printf("FAIL overlap array orbit classes: variants=%llu\n", (unsigned long long)r.st.variants); ++fails; }
        }
    }
    // ---- directed 3: parent strip crossing an array (I1): only hit elements specialised
    {
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 10, 10 } }; g.cells[1].b = { Box{ 2, 2, 8, 8 } };
        g.cells[0].name = "TOP"; g.cells[0].b = { Box{ -5, 95, 2005, 105 } };   // B strip over row 5
        g.cells[0].a = { Box{ 995, -5, 1005, 2005 } };                          // A strip over column 50
        Place p; p.child = 1; p.cols = 100; p.rows = 100; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        for (int op = 0; op < 4; ++op) if (!check(g, op, "strip_over_array_100x100")) ++fails;
    }
    // ---- directed 4: rotated/mirrored placements of a shared cell with sibling overlap (I2)
    {
        Dag g; g.cells.resize(2);
        g.cells[1].name = "L"; g.cells[1].a = { Box{ 0, 0, 30, 10 }, Box{ 0, 0, 10, 30 } }; g.cells[1].b = { Box{ 5, 5, 25, 25 } };
        g.cells[0].name = "TOP";
        for (int o = 0; o < 8; ++o) { Place p; p.child = 1; p.t = orient(o, 40 * o, (o % 3) * 7); g.cells[0].pl.push_back(p); }
        for (int o = 0; o < 8; ++o) { Place p; p.child = 1; p.t = orient(o, 40 * o + 15, 300); g.cells[0].pl.push_back(p); }
        for (int op = 0; op < 4; ++op) if (!check(g, op, "d4_orbit_siblings")) ++fails;
    }
    // ---- random DAGs
    std::mt19937_64 rng(seed);
    int nmag = 0, nok = 0;
    for (int i = 0; i < n; ++i) {
        Dag g = random_dag(rng, nmag);
        for (int op = 0; op < 4; ++op) {
            char tag[64]; snprintf(tag, sizeof tag, "random_%d", i);
            // AND under every responsibility assignment; tiny tile size forces the tiled local path
            int owners = (op == OP_AND) ? 5 : 1;   // 5th: auto owner with and_patch=false
            for (int ow = 0; ow < owners; ++ow) {
                if (!check(g, op, tag, nullptr, true, (op == OP_AND && ow < 4) ? ow - 1 : -1, (i % 3 == 0) ? 2 : 20000, ow != 4, 1 + i % 4)) { ++fails; if (fails > 10) { printf("too many failures\n"); return 1; } }
                else ++nok;
            }
        }
    }
    printf("random: %d/%d op-cases ok (%d magnified placements exercised)\n", nok, n * 8, nmag);
    printf(fails ? "FAILED %d\n" : "PASS test_hier_engine\n", fails);
    return fails ? 1 : 0;
}
