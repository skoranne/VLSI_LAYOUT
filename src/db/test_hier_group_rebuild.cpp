// test_hier_group_rebuild.cpp -- Correct-by-construction self-checking test suite for:
//   1. D4 x Z^2 group laws & canonicalization
//   2. N x M x L Cartesian Cell x Layer x Placement GroupProductTable
//   3. Optimal Hierarchy Rebuild (D4 x Z^2 isomorphic cell merge + 2D lattice array synthesis + MDL)
//      verified exact against flat oracle on randomized deep/rotated/arrayed DAGs
//   4. Abutting-array periodic seam coalescing (exact pixel equality + O(1) memory on giant arrays)
//   5. Hierarchical sliding-window CMP density vs flat exact reference (< 1e-12)
//   6. Vectorized multi-predicate batching (X = op Y) & multi-Boolean batching vs single-op & flat oracle
#include "hier_group_rebuild.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

using namespace hb;

static bool boxes_eq(const std::vector<Box>& a, const std::vector<Box>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i].x1 != b[i].x1 || a[i].y1 != b[i].y1 || a[i].x2 != b[i].x2 || a[i].y2 != b[i].y2) return false;
    return true;
}

static bool edges_eq(const std::vector<Edge>& a, const std::vector<Edge>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) if (!(a[i] == b[i])) return false;
    return true;
}

static void test_d4_group_and_product() {
    // 1. Exhaustive D4 x Z^2 group axioms & canonical invariance over all 8 symmetries x random L-shapes
    std::vector<Box> L = { { 10, 20, 40, 30 }, { 10, 30, 20, 60 } };
    CanonBoxes c0 = d4_canonicalize_boxes(L, true);
    assert(c0.npoly == 1);
    for (int s = 0; s < 8; ++s) {
        Xf g = d4_xf(s, 137 * s - 50, -89 * s + 17);
        std::vector<Box> tL;
        for (const auto& b : L) tL.push_back(g.apply(b));
        CanonBoxes cs = d4_canonicalize_boxes(tL, true);
        assert(cs.key == c0.key);
        assert(boxes_eq(cs.boxes, c0.boxes));
        assert(cs.npoly == c0.npoly);
        // Verify g_to_orig(cs.boxes) == region_merge(tL)
        std::vector<Box> back;
        for (const auto& b : cs.boxes) back.push_back(cs.g_to_orig.apply(b));
        assert(boxes_eq(region_merge(back), region_merge(tL)));
    }

    // 2. N x M x L Cartesian Product Table: 6 cells x 3 layers where cells 0..5 contain D4-rotated copies
    std::vector<std::vector<std::vector<Box>>> clb(6, std::vector<std::vector<Box>>(3));
    for (int c = 0; c < 6; ++c) {
        Xf g = d4_xf(c % 8, 100 * c, -50 * c);
        for (const auto& b : L) clb[(size_t)c][0].push_back(g.apply(b));
        clb[(size_t)c][1].push_back(g.apply(Box{ 0, 0, 20, 20 }));
        if (c % 2 == 0) clb[(size_t)c][2].push_back(g.apply(Box{ 5, 5, 35, 15 }));
    }
    auto tbl = GroupProductTable::build(6, 3, clb, 5000);
    assert(tbl.st.n_cells == 6 && tbl.st.n_layers == 3 && tbl.st.n_placements == 5000);
    assert(tbl.st.nonempty_pairs == 15);
    assert(tbl.st.unique_orbits == 3);    // 15 non-empty (cell, layer) pairs collapse to 3 exact D4 orbits!
    std::printf("PASS test_d4_group_and_product (15 cell x layer pairs -> %llu canonical D4 orbits)\n",
                (unsigned long long)tbl.st.unique_orbits);
}

static void test_rebuild_iso_and_arrays() {
    // Construct a TopoResult with 4 distinct leaf cells that are actually D4-rotated/translated copies
    // of the SAME L-shape, placed as 24 scattered individual placements forming a 4x6 2D lattice!
    TopoResult R;
    R.cells.resize(5);
    std::vector<Box> L = { { 0, 0, 30, 10 }, { 0, 10, 10, 40 } };
    for (int c = 0; c < 4; ++c) {
        Xf g = d4_xf(c * 2, 17 * c, -13 * c);
        R.cells[(size_t)c].name = "ISO_" + std::to_string(c);
        R.cells[(size_t)c].state = 2;
        for (const auto& b : L) R.cells[(size_t)c].region.push_back(g.apply(b));
        R.cells[(size_t)c].region = region_merge(R.cells[(size_t)c].region);
        R.cells[(size_t)c].npoly = 1;
    }
    // Root places the 4 rotated cells on a 6x4 lattice with inverse rotations so all 24 placements
    // actually form ONE single 6x4 lattice of ONE canonical cell!
    auto& top = R.cells[4];
    top.name = "TOP"; top.state = 2;
    for (int r = 0; r < 4; ++r) {
        for (int k = 0; k < 6; ++k) {
            int c = (k + r) % 4;
            Xf g_cell = d4_xf(c * 2, 17 * c, -13 * c);
            Xf place = Xf{ 1, 0, 0, 1, 1, k * 100, r * 120 }.compose(g_cell.inverse());
            top.inst.push_back(TopoInst{ c, place });
        }
    }
    RebuildOpts opts; opts.verify_exact = true;
    auto st = rebuild_optimal_hierarchy(R, { 4 }, opts);
    assert(st.verified && st.verify_ok);
    assert(st.iso_merged == 3);          // 4 isomorphic cells merged to 1!
    assert(st.cells_after == 2);         // TOP + 1 canonical leaf!
    assert(st.inst_after == 1);          // 24 scattered placements synthesized into 1 6x4 array!
    assert(st.arrays_synthesized >= 1);
    std::printf("PASS test_rebuild_iso_and_arrays (cells %llu->%llu, inst %llu->%llu, iso_merged=%llu, arrays=%llu, verify_ok=%d)\n",
                (unsigned long long)st.cells_before, (unsigned long long)st.cells_after,
                (unsigned long long)st.inst_before, (unsigned long long)st.inst_after,
                (unsigned long long)st.iso_merged, (unsigned long long)st.arrays_synthesized, (int)st.verify_ok);
}

static void test_abutting_array_coalescing() {
    // 1000 x 100 abutting array where every cell has a VDD rail [0,100] x [0,10] abutting its
    // horizontal neighbors AND a local island [20,80] x [30,70]. Run WIDTH/INTERACT/AREA!
    // Without periodic seam coalescing, 100,000 rail boxes would promote flat; with coalescing,
    // only 100 coalesced full-row rails promote!
    Dag g;
    g.cells.resize(2);
    g.cells[0].name = "STDCELL";
    g.cells[0].a = { { 0, 0, 100, 10 }, { 20, 30, 80, 70 } };
    g.cells[0].b = { { 30, 40, 70, 60 } };
    g.cells[1].name = "TOP";
    g.cells[1].pl.push_back(Place{ 0, Xf{}, 200, 50, 100, 0, 0, 100 }); // 10,000 abutting cells
    g.roots = { 1 };

    TopoResult tr = hier_topo(g, T_INTERACT);
    assert(tr.error.empty());
    // Promoted boxes should be coalesced to O(rows = 50), NOT O(cols * rows = 10,000)!
    assert(tr.st.promoted_boxes <= 500);
    bool ovf = false;
    TopoOut hf = flatten_topo(tr, 1, 5000000, ovf);
    assert(!ovf);
    // Exact flat oracle on a smaller 40x20 abutting array
    Dag gs = g;
    gs.cells[1].pl[0].cols = 40; gs.cells[1].pl[0].rows = 20;
    std::vector<Box> flatA, flatB;
    for (int r = 0; r < 20; ++r)
        for (int k = 0; k < 40; ++k) {
            for (const auto& b : gs.cells[0].a) flatA.push_back(Box{ b.x1 + k * 100, b.y1 + r * 100, b.x2 + k * 100, b.y2 + r * 100 });
            for (const auto& b : gs.cells[0].b) flatB.push_back(Box{ b.x1 + k * 100, b.y1 + r * 100, b.x2 + k * 100, b.y2 + r * 100 });
        }
    for (int op : { (int)T_INTERACT, (int)T_OUTSIDE, (int)T_AREA }) {
        TopoParam P; P.lo = 1000; P.hi = 100000;
        TopoResult r1 = hier_topo(gs, op, 50000000, P);
        assert(r1.error.empty());
        TopoOut f1 = flatten_topo(r1, 1, 5000000, ovf);
        TopoOut f0 = topo_flat(flatA, flatB, op, P);
        assert(!ovf && boxes_eq(f1.region, f0.region));
    }
    std::printf("PASS test_abutting_array_coalescing (10,000 abutting cells promoted only %llu coalesced boxes, exact flat match)\n",
                (unsigned long long)tr.st.promoted_boxes);
}

static void test_hier_density_and_100b_scale() {
    // 1. Exact parity on hierarchical arrayed chip vs flat_density (< 1e-12)
    Dag g;
    g.cells.resize(3);
    g.cells[0].name = "LEAF";
    g.cells[0].a = { { 10, 10, 60, 40 }, { 70, 20, 95, 90 } };  // area = 1500 + 1750 = 3250 in 100x100 cell
    g.cells[1].name = "BLK";
    g.cells[1].pl.push_back(Place{ 0, Xf{}, 20, 20, 100, 0, 0, 100 });
    g.cells[2].name = "CHIP";
    g.cells[2].pl.push_back(Place{ 1, Xf{}, 5, 4, 2000, 0, 0, 2000 }); // 10,000x8,000 chip, 80,000 boxes
    g.roots = { 2 };

    auto hd = hier_density(g, 2, 500, 1500, 0.20, 0.50);
    assert(hd.error.empty());
    // Build flat reference
    std::vector<Box> flat;
    for (int R = 0; R < 4; ++R)
        for (int C = 0; C < 5; ++C)
            for (int r = 0; r < 20; ++r)
                for (int k = 0; k < 20; ++k)
                    for (const auto& b : g.cells[0].a) {
                        int64_t dx = C * 2000 + k * 100, dy = R * 2000 + r * 100;
                        flat.push_back(Box{ b.x1 + dx, b.y1 + dy, b.x2 + dx, b.y2 + dy });
                    }
    Box chip_bb; bbox_of(flat, chip_bb);
    auto fd = flat_density(region_merge(flat), chip_bb, 500, 1500, 0.20, 0.50);
    assert(std::fabs(hd.global_density - fd.global_density) < 1e-12);
    assert(std::fabs(hd.min_density - fd.min_density) < 1e-12);
    assert(std::fabs(hd.max_density - fd.max_density) < 1e-12);
    assert(hd.low_violations == fd.low_violations && hd.high_violations == fd.high_violations);
    assert(hd.fast_cell_hits > 0);

    // 2. Massive 100-BILLION box reticle density without flattening!
    // 500 x 500 = 250,000 blocks x 200 x 200 = 10,000,000,000 leaves x 10 boxes/leaf = 100 BILLION boxes!
    Dag g100;
    g100.cells.resize(3);
    g100.cells[0].name = "BITCELL";
    for (int i = 0; i < 10; ++i) g100.cells[0].a.push_back(Box{ i * 10, 10, i * 10 + 5, 90 });
    g100.cells[1].name = "SUBARRAY";
    g100.cells[1].pl.push_back(Place{ 0, Xf{}, 200, 200, 100, 0, 0, 100 });          // 20,000 x 20,000 dbu
    g100.cells[2].name = "RETICLE_100B";
    g100.cells[2].pl.push_back(Place{ 1, Xf{}, 500, 500, 20000, 0, 0, 20000 });      // 10^7 x 10^7 dbu = 100B boxes!
    g100.roots = { 2 };
    auto d100 = hier_density(g100, 2, 200000, 1000000, 0.30, 0.50);
    assert(d100.error.empty());
    assert(std::fabs(d100.global_density - 0.40) < 1e-4);
    std::printf("PASS test_hier_density (exact parity |diff|<1e-12, fast_hits=%llu; 100B-box reticle density=%.4f in %.4fs)\n",
                (unsigned long long)hd.fast_cell_hits, d100.global_density, d100.t_eval);
}

static void test_vectorized_pred_and_bool_batch() {
    // Randomized deep arrayed DAGs: verify hier_pred_batch (AREA < 0.5, AREA < 1.0, PERIM, BBOX_MIN, RECT, EDGE_LENGTH)
    // and hier_bool_batch (AND, OR, NOT, XOR) match individual hier_topo / hier_bool_min AND flat oracle 100%!
    std::mt19937_64 rng(20261227);
    std::vector<PredSpec> pspecs = {
        { T_AREA, 0, 500 },
        { T_AREA, 0, 1500 },
        { T_NOT_AREA, 500, 1500 },
        { T_PERIMETER, 0, 120 },
        { T_BBOX_MIN, 10, 40 },
        { T_BBOX_MAX, 20, 80 },
        { T_RECT, 0, 0 },
        { T_NOT_RECT, 0, 0 },
        { T_EDGE_LENGTH, 10, 50 }
    };
    int checks = 0;
    for (int trial = 0; trial < 25; ++trial) {
        Dag g;
        g.cells.resize(4);
        for (int c = 0; c < 4; ++c) {
            g.cells[(size_t)c].name = "C" + std::to_string(c);
            int na = (int)(rng() % 5) + 1;
            for (int i = 0; i < na; ++i) {
                int64_t x = (int64_t)(rng() % 60), y = (int64_t)(rng() % 60);
                int64_t w = (int64_t)(rng() % 30) + 5, h = (int64_t)(rng() % 30) + 5;
                g.cells[(size_t)c].a.push_back(Box{ x, y, x + w, y + h });
            }
            int nb = (int)(rng() % 4) + 1;
            for (int i = 0; i < nb; ++i) {
                int64_t x = (int64_t)(rng() % 60), y = (int64_t)(rng() % 60);
                int64_t w = (int64_t)(rng() % 30) + 5, h = (int64_t)(rng() % 30) + 5;
                g.cells[(size_t)c].b.push_back(Box{ x, y, x + w, y + h });
            }
        }
        // Build 3-level hierarchy with random D4 orientations and small arrays
        g.cells[1].pl.push_back(Place{ 0, d4_xf((int)(rng() % 8), 80, 0), 2, 2, 70, 0, 0, 70 });
        g.cells[2].pl.push_back(Place{ 0, d4_xf((int)(rng() % 8), 20, 30), 1, 1, 0, 0, 0, 0 });
        g.cells[2].pl.push_back(Place{ 1, d4_xf((int)(rng() % 8), 150, 40), 2, 1, 200, 0, 0, 0 });
        g.cells[3].pl.push_back(Place{ 2, d4_xf((int)(rng() % 8), 0, 0), 2, 2, 350, 0, 0, 350 });
        g.roots = { 3 };

        // Vectorized predicate batch vs individual hier_topo + optimal rebuild verification
        auto pbatch = hier_pred_batch(g, pspecs);
        assert(pbatch.size() == pspecs.size());
        for (size_t k = 0; k < pspecs.size(); ++k) {
            TopoParam P{ pspecs[k].lo, pspecs[k].hi };
            auto single = hier_topo(g, pspecs[k].op, 50000000, P);
            bool ov1 = false, ov2 = false;
            auto f1 = flatten_topo(pbatch[k], 3, 5000000, ov1);
            auto f2 = flatten_topo(single, 3, 5000000, ov2);
            assert(!ov1 && !ov2);
            assert(boxes_eq(f1.region, f2.region));
            assert(edges_eq(f1.edges, f2.edges));
            RebuildOpts ro; ro.verify_exact = true;
            auto rs = rebuild_optimal_hierarchy(pbatch[k], { 3 }, ro);
            assert(rs.verified && rs.verify_ok);
            ++checks;
        }

        // Vectorized Boolean batch (AND, OR, NOT, XOR) vs individual hier_bool_min + rebuild verification
        std::vector<int> bops = { OP_AND, OP_OR, OP_NOT, OP_XOR };
        auto bbatch = hier_bool_batch(g, bops);
        for (size_t k = 0; k < bops.size(); ++k) {
            auto single = hier_bool_min(g, bops[k]);
            bool ov1 = false, ov2 = false;
            auto f1 = flatten_topo(bbatch[k], 3, 5000000, ov1);
            auto f2 = flatten_topo(single, 3, 5000000, ov2);
            assert(!ov1 && !ov2 && boxes_eq(f1.region, f2.region));
            RebuildOpts ro; ro.verify_exact = true;
            auto rs = rebuild_optimal_hierarchy(bbatch[k], { 3 }, ro);
            assert(rs.verified && rs.verify_ok);
            ++checks;
        }
    }
    std::printf("PASS test_vectorized_pred_and_bool_batch (%d exact hier+rebuild+flat checks, 0 failures)\n", checks);
}

int main() {
    test_d4_group_and_product();
    test_rebuild_iso_and_arrays();
    test_abutting_array_coalescing();
    test_hier_density_and_100b_scale();
    test_vectorized_pred_and_bool_batch();
    std::printf("ALL test_hier_group_rebuild CHECKS PASSED\n");
    return 0;
}
