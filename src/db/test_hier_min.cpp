// test_hier_min.cpp -- tests of hierarchical evaluation by MINIMAL PROMOTION (hier_min.cpp).
//
//  1. Booleans (hier_bool_min): on random cell DAGs (shared cells, 8 orientations, arrays with
//     abutting / overlapping / skewed pitch, magnified placements) and for AND (both owners),
//     OR, NOT, XOR:   area( flat_op(Flat A, Flat B)  XOR  Flatten(hier) ) == 0.
//  2. MINIMALITY ORACLE.  On random two-level designs, the set the engine promotes is compared
//     with the conflict set of the Lean model (MinimalHier.lean: Contact for A, ConfB for B,
//     MinimalDim.lean for SPACE), computed here by brute force from the flattened boxes, for
//     every operator family.  The engine must promote exactly that many atoms: one fewer would
//     be unsound, one more would not be minimal.
//  3. Sharing.  Directed cases: an array of disjoint cells is one variant and one array
//     reference; a row of abutting cells promotes only its rails and keeps ONE variant whatever
//     the array size, and evaluates each held polygon once; two placements whose foreign
//     geometry differs but hits the same polygon share a variant; foreign B that the cell's own
//     B shadows promotes nothing.
//  4. Determinism: two runs give identical result cells.
// Parts 1 and 2 are repeated with HB_MIN_CTX_CHUNK=1: the foreign geometry of an element is then
// matched one box at a time, and the plan must not change (conflicts are additive).
// The hierarchical == flat property of the topological selectors and dimensional checks is in
// test_hier_topo / test_hier_dim (both run this engine).
// Mutations: HB_TOPO_MUTATE=1|2 (drop the A / B conflicts) must fail parts 1 and 2.
// Usage: test_hier_min [n_random=300] [seed=1]
#include "hier_topo.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

using namespace hb;

static const char* OPN[] = { "AND", "OR", "NOT", "XOR" };
static long fails = 0;
#define FAIL(...) do { if (fails < 20) { printf("FAIL "); printf(__VA_ARGS__); printf("\n"); } ++fails; } while (0)

static Xf orient(int o, int64_t tx, int64_t ty, int64_t m = 1) {
    bool ok; return Xf::from_ldb(90.0 * (o & 3), (o >> 2) & 1, (double)m, tx, ty, ok);
}
static std::vector<int> roots_of(const Dag& g) { Dag t; t.cells = g.cells; t.compute_roots(); return t.roots; }

// ---------------------------------------------------------------------------- 1. Booleans
static bool check_bool(const Dag& g, int op, int owner, const char* tag, TopoResult* keep = nullptr) {
    TopoResult r = hier_bool_min(g, op, 50000000, owner);
    if (!r.error.empty()) { FAIL("%s %s: engine error %s", tag, OPN[op], r.error.c_str()); return false; }
    for (int root : roots_of(g)) {
        bool ov = false;
        auto A = flatten_dag(g, root, true, 50000000, ov), B = flatten_dag(g, root, false, 50000000, ov);
        auto ref = region_op(A, B, op);
        TopoOut H = flatten_topo(r, root, 50000000, ov);
        long double xa = region_area(region_op(ref, H.region, OP_XOR));
        if (xa != 0) { FAIL("%s %s owner %d root %d: xor area %.0Lf (ref %.0Lf)", tag, OPN[op], owner, root, xa, region_area(ref)); return false; }
    }
    if (keep) *keep = std::move(r);
    return true;
}

static Dag random_dag(std::mt19937_64& rng, int& nmag) {
    auto U = [&](int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); };
    Dag g;
    int ncell = (int)U(2, 6);
    g.cells.resize(ncell);
    for (int c = 0; c < ncell; ++c) {
        Cell& cell = g.cells[c]; cell.name = "C" + std::to_string(c);
        int nb = (int)U(0, 5);
        for (int i = 0; i < nb; ++i) {
            int64_t x = U(0, 40), y = U(0, 40), w = U(1, 25), h = U(1, 25);
            ((U(0, 1) == 0) ? cell.a : cell.b).push_back(Box{ x, y, x + w, y + h });
        }
        if (c + 1 < ncell) {
            int np = (int)U(0, 3);
            for (int i = 0; i < np; ++i) {
                Place p; p.child = (int)U(c + 1, ncell - 1);
                int64_t m = (U(0, 9) == 0) ? 2 : 1; if (m != 1) nmag++;
                p.t = orient((int)U(0, 7), U(-30, 90), U(-30, 90), m);
                if (U(0, 2) == 0) {
                    p.cols = U(1, 5); p.rows = U(1, 4);
                    int kind = (int)U(0, 3);
                    int64_t sx = U(5, 60), sy = U(5, 60);
                    if (kind == 0) { p.ux = sx; p.vy = sy; }
                    else if (kind == 1) { p.uy = sy; p.vx = sx; }
                    else if (kind == 2) { p.ux = sx; p.uy = U(-9, 9); p.vx = U(-9, 9); p.vy = sy; }
                    else { p.ux = -sx; p.vy = -sy; }
                }
                cell.pl.push_back(p);
            }
        }
    }
    return g;
}

// ---------------------------------------------------------------------------- 2. oracle
// The operator families of the engine: what conflicts with what, and the atom.
struct Spec {
    const char* name;
    int kind;            // 0 selector / predicate, 1 dimensional, 2 Boolean
    int op;
    bool useA, useB;     // conflicts with foreign A (edge contact), with foreign B
    int lvl;             // B level: 0 area, 1 edge, 2 corner
    int64_t halo;        // SPACE
    bool boxAtoms;
};
static void cd(const Box& a, const Box& b, int64_t& dx, int64_t& dy) {
    dx = std::min(a.x2, b.x2) - std::max(a.x1, b.x1); dy = std::min(a.y2, b.y2) - std::max(a.y1, b.y1);
}
// conflict of one atom (boxes P) of an element: Lean Contact (A), MinimalDim gap (SPACE), ConfB (B)
static bool conflict(const Spec& s, const std::vector<Box>& P, const std::vector<Box>& fA, const std::vector<Box>& fB,
                     const std::vector<Box>& ownB) {
    if (s.useA) for (auto& b : P) for (auto& x : fA) {
        int64_t dx, dy; cd(b, x, dx, dy);
        if (dx >= 0 && dy >= 0 && (dx > 0 || dy > 0)) return true;                           // edge contact
        if (s.halo > 0 && ((dy > 0 && dx > -s.halo) || (dx > 0 && dy > -s.halo))) return true;   // straight gap < halo
    }
    if (s.useB) for (auto& b : P) for (auto& x : fB) {
        std::vector<Box> n;                          // the neighbourhood of b at the level
        if (s.lvl == 0) n = { b };
        else if (s.lvl == 1) n = { Box{ b.x1 - 1, b.y1, b.x2 + 1, b.y2 }, Box{ b.x1, b.y1 - 1, b.x2, b.y2 + 1 } };
        else n = { Box{ b.x1 - 1, b.y1 - 1, b.x2 + 1, b.y2 + 1 } };
        for (auto& w : n) {
            Box r = isect(w, x);
            if (!okb(r)) continue;
            if (!region_op({ r }, ownB, OP_NOT).empty()) return true;    // a foreign B point there that is not own B
        }
    }
    return false;
}
static uint64_t oracle(const Dag& g, const Spec& s, bool swap) {
    const Cell& root = g.cells[0];
    auto LA = [&](const Cell& c) -> const std::vector<Box>& { return swap ? c.b : c.a; };
    auto LB = [&](const Cell& c) -> const std::vector<Box>& { return swap ? c.a : c.b; };
    struct El { int child; Xf t; };
    std::vector<El> els;
    for (auto& p : root.pl) for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k)
        els.push_back(El{ p.child, p.t.translated(k * p.ux + r * p.vx, k * p.uy + r * p.vy) });
    uint64_t n = 0;
    for (size_t e = 0; e < els.size(); ++e) {
        std::vector<Box> oA, oB, fA, fB;
        for (auto& b : LA(g.cells[els[e].child])) if (okb(b)) oA.push_back(els[e].t.apply(b));
        for (auto& b : LB(g.cells[els[e].child])) if (okb(b)) oB.push_back(els[e].t.apply(b));
        for (auto& b : LA(root)) if (okb(b)) fA.push_back(b);
        for (auto& b : LB(root)) if (okb(b)) fB.push_back(b);
        for (size_t f = 0; f < els.size(); ++f) if (f != e) {
            for (auto& b : LA(g.cells[els[f].child])) if (okb(b)) fA.push_back(els[f].t.apply(b));
            for (auto& b : LB(g.cells[els[f].child])) if (okb(b)) fB.push_back(els[f].t.apply(b));
        }
        if (s.boxAtoms) { for (auto& b : oA) n += conflict(s, { b }, fA, fB, oB); continue; }
        std::vector<Box> m = region_merge(oA); int nc = 0;
        std::vector<int> id = pnum_components(m, nc);
        for (int c = 0; c < nc; ++c) {
            std::vector<Box> P; for (size_t i = 0; i < m.size(); ++i) if (id[i] == c) P.push_back(m[i]);
            n += conflict(s, P, fA, fB, oB);
        }
    }
    return n;
}
// a two-level design: a root with local boxes over placements (some arrays) of small leaves
static Dag two_level(std::mt19937_64& rng) {
    auto U = [&](int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); };
    Dag g; int nleaf = (int)U(1, 3);
    g.cells.resize(1 + nleaf); g.cells[0].name = "TOP";
    for (int c = 1; c <= nleaf; ++c) {
        Cell& cell = g.cells[c]; cell.name = "L" + std::to_string(c);
        int na = (int)U(1, 4), nb = (int)U(0, 3);
        for (int i = 0; i < na; ++i) { int64_t x = U(0, 12), y = U(0, 12); cell.a.push_back(Box{ x, y, x + U(1, 6), y + U(1, 6) }); }
        for (int i = 0; i < nb; ++i) { int64_t x = U(0, 12), y = U(0, 12); cell.b.push_back(Box{ x, y, x + U(1, 8), y + U(1, 8) }); }
    }
    int np = (int)U(1, 5);
    for (int i = 0; i < np; ++i) {
        Place p; p.child = (int)U(1, nleaf); p.t = orient((int)U(0, 7), U(0, 60), U(0, 60));
        if (U(0, 3) == 0) { p.cols = U(1, 4); p.rows = U(1, 3); p.ux = U(8, 22); p.vy = U(8, 22); }
        g.cells[0].pl.push_back(p);
    }
    int na = (int)U(0, 4), nb = (int)U(0, 4);
    for (int i = 0; i < na; ++i) { int64_t x = U(-5, 70), y = U(-5, 70); g.cells[0].a.push_back(Box{ x, y, x + U(1, 30), y + U(1, 6) }); }
    for (int i = 0; i < nb; ++i) { int64_t x = U(-5, 70), y = U(-5, 70); g.cells[0].b.push_back(Box{ x, y, x + U(1, 40), y + U(1, 40) }); }
    return g;
}

int main(int argc, char** argv) {
    const int n_all = argc > 1 ? atoi(argv[1]) : 300;
    const uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 1;
    std::mt19937_64 rng(seed);

    // parts 1 and 2 run twice: as shipped, and with the foreign geometry of every element matched
    // one box at a time (HB_MIN_CTX_CHUNK=1), which must give the same plan (conflicts are additive)
    for (int pass = 0; pass < 2; ++pass) {
    const int n = pass == 0 ? n_all : std::max(1, n_all / 4);
    if (pass == 1) setenv("HB_MIN_CTX_CHUNK", "1", 1);
    const char* how = pass == 0 ? "" : " [context streamed box by box]";
    // ---- 1. Booleans on random DAGs
    int nmag = 0; long nok = 0;
    for (int i = 0; i < n; ++i) {
        Dag g = random_dag(rng, nmag);
        char tag[64]; snprintf(tag, sizeof tag, "random_%d", i);
        for (int op = 0; op < 4; ++op)
            for (int ow = -1; ow < (op == OP_AND ? 2 : 0); ++ow) nok += check_bool(g, op, ow, tag);
    }
    printf("booleans: %ld op x DAG cases equal to flat (%d magnified placements)%s\n", nok, nmag, how);

    // ---- 2. minimality oracle
    const int64_t DM = 3;
    const std::vector<Spec> specs = {
        { "INTERACT",  0, T_INTERACT,  true,  true,  0, 0, false }, { "INSIDE",   0, T_INSIDE,   true, true, 0, 0, false },
        { "CUT",       0, T_CUT,       true,  true,  0, 0, false }, { "TOUCH",    0, T_TOUCH,    true, true, 1, 0, false },
        { "EQUAL",     0, T_EQUAL,     true,  true,  1, 0, false }, { "CONTAINS", 0, T_CONTAINS, true, true, 1, 0, false },
        { "OVERLAPS",  0, T_OVERLAPS,  true,  true,  1, 0, false }, { "OUTSIDE",  0, T_OUTSIDE,  true, true, 2, 0, false },
        { "MEET",      0, T_MEET,      true,  true,  2, 0, false }, { "NOT_MEET", 0, T_NOT_MEET, true, true, 2, 0, false },
        { "INSIDE_EDGE", 0, T_INSIDE_EDGE, true, true, 1, 0, false }, { "COINC_OUT_EDGE", 0, T_COINC_OUTSIDE_EDGE, true, true, 1, 0, false },
        { "AREA",      0, T_AREA,      true,  false, 0, 0, false }, { "EDGE_LENGTH", 0, T_EDGE_LENGTH, true, false, 0, 0, false },
        { "WIDTH",     1, D_WIDTH,     true,  false, 0, 0, false }, { "SPACE",    1, D_SPACE,    true, false, 0, DM, false },
        { "ENCLOSURE", 1, D_ENCL,      true,  true,  0, 0, false },
        { "AND",       2, OP_AND,      false, true,  0, 0, true },  { "NOT",      2, OP_NOT,     false, true, 0, 0, true },
        { "XOR",       2, OP_XOR,      false, true,  0, 0, true },  { "OR",       2, OP_OR,      false, false, 0, 0, true },
    };
    long ncase = 0; uint64_t nprom = 0, nkept = 0;
    for (int i = 0; i < n; ++i) {
        Dag g = two_level(rng);
        for (const Spec& s : specs) {
            uint64_t want = 0, got = 0, elems = 0; std::string err;
            if (s.kind == 0) { TopoResult r = hier_topo(g, s.op); err = r.error; got = r.st.promoted_polys; elems = r.st.clean_refs; want = oracle(g, s, false); }
            else if (s.kind == 1) { DimResult r = hier_dim(g, s.op, { DM, 2 }); err = r.error; got = r.st.promoted_polys; elems = r.st.clean_refs; want = oracle(g, s, false); }
            else {
                TopoResult r = hier_bool_min(g, s.op, 50000000, 0); err = r.error; got = r.st.promoted_polys; elems = r.st.clean_refs;
                want = oracle(g, s, false);
                if (s.op == OP_XOR || s.op == OP_OR) want += oracle(g, s, true);     // the second pass, roles exchanged
            }
            if (!err.empty()) { FAIL("oracle %s case %d: engine error %s", s.name, i, err.c_str()); continue; }
            if (got != want) FAIL("oracle %s case %d: engine promotes %llu atoms, the conflict set has %llu", s.name, i,
                                  (unsigned long long)got, (unsigned long long)want);
            ++ncase; nprom += got; nkept += elems;
        }
    }
    printf("minimality oracle: %ld family x design cases, promoted set == conflict set (%llu atoms promoted, %llu elements kept whole)%s\n",
           ncase, (unsigned long long)nprom, (unsigned long long)nkept, how);
    }
    unsetenv("HB_MIN_CTX_CHUNK");

    // ---- 3. sharing
    {   // disjoint cells: one variant, one array reference
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 10, 10 } }; g.cells[1].b = { Box{ 5, 5, 15, 15 } };
        g.cells[0].name = "TOP";
        Place p; p.child = 1; p.cols = 300; p.rows = 200; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        TopoResult r = hier_topo(g, T_INTERACT);
        if (r.st.live_variants != 2 || r.st.partial != 0 || r.cells[0].inst.size() != 1 || r.cells[0].inst[0].cols != 300 || r.st.eval_polys != 1)
            FAIL("disjoint array: live variants %llu partial %llu root refs %zu evaluated polygons %llu", (unsigned long long)r.st.live_variants,
                 (unsigned long long)r.st.partial, r.cells[0].inst.size(), (unsigned long long)r.st.eval_polys);
        for (int op = 0; op < 4; ++op) {
            TopoResult b;
            if (check_bool(g, op, -1, "disjoint_array_300x200", &b) && b.st.partial != 0) FAIL("disjoint array %s: %llu partial", OPN[op], (unsigned long long)b.st.partial);
        }
    }
    for (int W : { 20, 200 }) {   // abutting rails: ONE leaf variant, each held polygon evaluated once, whatever W
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 10, 2 }, Box{ 3, 4, 6, 8 } }; g.cells[1].b = { Box{ 4, 5, 5, 7 } };
        g.cells[0].name = "TOP";
        Place p; p.child = 1; p.cols = W; p.rows = 50; p.ux = 10; p.vy = 20; g.cells[0].pl.push_back(p);
        for (int op : { (int)T_INTERACT, (int)T_NOT_INTERACT, (int)T_AREA }) {
            TopoResult r = hier_topo(g, op, 50000000, TopoParam{ 0, 100 });
            // TOP holds 50 rails, LEAF (rail promoted) holds the inner polygon: 51 evaluations
            if (r.st.live_variants != 2 || r.st.promoted_polys != (uint64_t)W * 50 || r.st.eval_polys != 51)
                FAIL("abutting rails W=%d %s: live variants %llu promoted %llu evaluated %llu", W, topo_name(op),
                     (unsigned long long)r.st.live_variants, (unsigned long long)r.st.promoted_polys, (unsigned long long)r.st.eval_polys);
            bool ov = false; int root = 0;
            auto A = flatten_dag(g, root, true, 50000000, ov), B = flatten_dag(g, root, false, 50000000, ov);
            TopoOut F = topo_flat(A, B, op, TopoParam{ 0, 100 }), H = flatten_topo(r, root, 50000000, ov);
            if (F.npoly != H.npoly || region_area(region_op(F.region, H.region, OP_XOR)) != 0) FAIL("abutting rails W=%d %s != flat", W, topo_name(op));
        }
        DimResult d = hier_dim(g, D_WIDTH, { 3, 5 });
        if (d.st.live_variants != 2 || d.st.eval_polys != 51) FAIL("abutting rails W=%d WIDTH: live %llu evaluated %llu", W,
            (unsigned long long)d.st.live_variants, (unsigned long long)d.st.eval_polys);
    }
    {   // different foreign geometry, same promoted polygon: one shared variant
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 4, 4 }, Box{ 10, 10, 14, 14 } };
        g.cells[0].name = "TOP";
        Place p; p.child = 1; g.cells[0].pl.push_back(p);
        p.t = orient(0, 100, 0); g.cells[0].pl.push_back(p);
        p.t = orient(0, 200, 0); g.cells[0].pl.push_back(p);
        g.cells[0].a = { Box{ -7, 1, 0, 2 },         // touches polygon 1 of placement 1 from the left
                         Box{ 101, 4, 103, 9 },      // touches polygon 1 of placement 2 from above
                         Box{ 203, -30, 204, 0 }, Box{ 190, 2, 200, 3 } };   // and of placement 3 twice
        TopoResult r = hier_topo(g, T_AREA, 50000000, TopoParam{ 0, 1000 });
        if (r.st.variants != 3 || r.st.live_variants != 2 || r.st.partial != 3)
            FAIL("shared variant: variants %llu live %llu partial %llu", (unsigned long long)r.st.variants,
                 (unsigned long long)r.st.live_variants, (unsigned long long)r.st.partial);
    }
    for (int shadow = 0; shadow < 2; ++shadow) {   // foreign B under the cell's own B promotes nothing
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 2, 2, 8, 8 } };
        g.cells[1].b = { shadow ? Box{ 0, 0, 10, 10 } : Box{ 3, 3, 7, 7 } };
        g.cells[0].name = "TOP"; g.cells[0].b = { Box{ -50, -50, 400, 400 } };
        Place p; p.child = 1; p.cols = 10; p.rows = 10; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        for (int op : { (int)T_INTERACT, (int)T_INSIDE, (int)T_TOUCH, (int)T_MEET, (int)T_INSIDE_EDGE }) {
            TopoResult r = hier_topo(g, op);
            const uint64_t want = shadow ? 0 : 100;
            if (r.st.partial != want) FAIL("shadowed B (%d) %s: %llu elements promoted, expected %llu", shadow, topo_name(op),
                                           (unsigned long long)r.st.partial, (unsigned long long)want);
            bool ov = false;
            auto A = flatten_dag(g, 0, true, 50000000, ov), B = flatten_dag(g, 0, false, 50000000, ov);
            TopoOut F = topo_flat(A, B, op), H = flatten_topo(r, 0, 50000000, ov);
            if (F.npoly != H.npoly || F.edges.size() != H.edges.size() || region_area(region_op(F.region, H.region, OP_XOR)) != 0)
                FAIL("shadowed B (%d) %s != flat", shadow, topo_name(op));
        }
        for (int op : { (int)OP_AND, (int)OP_NOT }) {
            TopoResult b;
            if (check_bool(g, op, 0, "shadowed_B", &b) && b.st.partial != (shadow ? 0u : 100u))
                FAIL("shadowed B (%d) %s: %llu elements promoted", shadow, OPN[op], (unsigned long long)b.st.partial);
        }
    }
    {   // a strip over one row: only that row is specialised; the others stay one array
        Dag g; g.cells.resize(2);
        g.cells[1].name = "LEAF"; g.cells[1].a = { Box{ 0, 0, 10, 10 }, Box{ 12, 0, 14, 10 } }; g.cells[1].b = { Box{ 2, 2, 8, 8 } };
        g.cells[0].name = "TOP"; g.cells[0].b = { Box{ -5, 104, 2005, 106 } };   // B strip over both polygons of row 5
        g.cells[0].a = { Box{ 500, -40, 501, -20 } };
        Place p; p.child = 1; p.cols = 100; p.rows = 100; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        TopoResult r = hier_topo(g, T_INTERACT);
        if (r.st.partial != 100 || r.st.live_variants != 3) FAIL("strip over array: partial %llu live variants %llu",
            (unsigned long long)r.st.partial, (unsigned long long)r.st.live_variants);
        size_t refs = 0; for (auto& c : r.cells) refs += c.inst.size();
        if (refs > 6) FAIL("strip over array: %zu references, expected a few arrays", refs);
        for (int op = 0; op < 4; ++op) check_bool(g, op, -1, "strip_over_array_100x100");
    }
    {   // 100M-element reticle array (10,000 x 10,000 > old 50M maxel cliff) with sparse external B hit
        Dag g; g.cells.resize(2);
        g.cells[1].name = "TILE"; g.cells[1].a = { Box{ 0, 0, 10, 10 }, Box{ 12, 0, 16, 10 } }; g.cells[1].b = { Box{ 2, 2, 8, 8 } };
        g.cells[0].name = "RETICLE";
        g.cells[0].b = { Box{ 100000, 100000, 100060, 100060 } }; // hits a 3x3 patch out of 100M elements
        Place p; p.child = 1; p.cols = 10000; p.rows = 10000; p.ux = 20; p.vy = 20; g.cells[0].pl.push_back(p);
        TopoResult r = hier_topo(g, T_INTERACT);
        if (!r.error.empty()) FAIL("100M reticle array error: %s", r.error.c_str());
        if (r.st.elements != 100000000ull || r.st.partial == 0 || r.st.partial > 25)
            FAIL("100M reticle array: elements=%llu partial=%llu", (unsigned long long)r.st.elements, (unsigned long long)r.st.partial);
        size_t refs = 0; for (auto& c : r.cells) refs += c.inst.size();
        if (refs > 12) FAIL("100M reticle array: %zu refs, expected <= 12", refs);
        TopoResult b = hier_bool_min(g, OP_NOT);
        if (!b.error.empty()) FAIL("100M reticle array OP_NOT error: %s", b.error.c_str());
        DimResult w = hier_dim(g, D_WIDTH, { 12 });
        if (!w.error.empty()) FAIL("100M reticle array D_WIDTH error: %s", w.error.c_str());
    }
    {   // 3-level nested collapsed array with grandparent override hitting a slice of the child array
        Dag g; g.cells.resize(3);
        g.cells[2].name = "LEAF"; g.cells[2].a = { Box{ 0, 0, 8, 8 }, Box{ 10, 0, 14, 8 } }; g.cells[2].b = { Box{ 1, 1, 7, 7 } };
        g.cells[1].name = "BANK";
        Place p1; p1.child = 2; p1.cols = 16; p1.rows = 16; p1.ux = 20; p1.vy = 20; g.cells[1].pl.push_back(p1);
        g.cells[0].name = "CHIP";
        Place p0; p0.child = 1; p0.cols = 2; p0.rows = 2; p0.ux = 400; p0.vy = 400; g.cells[0].pl.push_back(p0);
        g.cells[0].b = { Box{ 40, 40, 100, 100 } }; // hits BANK(0,0)'s inner array only
        for (int op : { (int)T_INTERACT, (int)T_INSIDE, (int)T_INSIDE_EDGE }) {
            TopoResult r = hier_topo(g, op);
            if (!r.error.empty()) FAIL("3-level nested array %s error: %s", topo_name(op), r.error.c_str());
            bool ov = false;
            auto A = flatten_dag(g, 0, true, 50000000, ov), B = flatten_dag(g, 0, false, 50000000, ov);
            TopoOut F = topo_flat(A, B, op), H = flatten_topo(r, 0, 50000000, ov);
            if (F.npoly != H.npoly || F.edges.size() != H.edges.size() || region_area(region_op(F.region, H.region, OP_XOR)) != 0)
                FAIL("3-level nested array %s != flat", topo_name(op));
        }
        for (int op = 0; op < 4; ++op) check_bool(g, op, -1, "nested_collapsed_3lvl");
    }
    // ---- 4. determinism
    {
        int nm = 0; Dag g = random_dag(rng, nm);
        for (int k = 0; k < 20 && g.cells[0].pl.empty(); ++k) g = random_dag(rng, nm);
        TopoResult a = hier_topo(g, T_INTERACT), b = hier_topo(g, T_INTERACT);
        bool same = a.cells.size() == b.cells.size();
        for (size_t i = 0; same && i < a.cells.size(); ++i)
            same = a.cells[i].name == b.cells[i].name && a.cells[i].region.size() == b.cells[i].region.size() && a.cells[i].inst.size() == b.cells[i].inst.size();
        if (!same) FAIL("two runs differ");
    }
    printf(fails ? "FAILED %ld\n" : "PASS test_hier_min\n", fails);
    return fails ? 1 : 0;
}
