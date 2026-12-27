#pragma once
// hier_group_rebuild.hpp -- Group-theoretic N x M x L (Cell x Layer x Placement) minimal geometry,
// D4 x Z^2 canonical cell quotienting, 2D lattice array synthesis, optimal hierarchy rebuild,
// hierarchical sliding-window density, and vectorized multi-op batching (X = op Y).
// Formal proofs: lean/HierBoolean/GroupRebuild.lean.
#include "hier_topo.hpp"
#include "hier_engine.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace hb {

// ---- Exact 8-element Dihedral Group D4 x Z^2 ----
// index s in [0..7]: mir = (s >> 2) != 0, rot = s & 3 (0, 90, 180, 270 deg CCW after optional mirror_x).
Xf d4_xf(int sym, int64_t tx = 0, int64_t ty = 0);
int d4_of_xf(const Xf& t);   // returns 0..7 if t.m==1 and orthogonal, else -1
Box d4_apply_box(int sym, const Box& b);
Edge d4_apply_edge(int sym, const Edge& e);

struct CanonKey {
    uint64_t h1 = 0, h2 = 0;
    uint32_t nbox = 0, nedge = 0, ninst = 0;
    bool operator==(const CanonKey& o) const {
        return h1 == o.h1 && h2 == o.h2 && nbox == o.nbox && nedge == o.nedge && ninst == o.ninst;
    }
};
struct CanonKeyHash {
    size_t operator()(const CanonKey& k) const {
        return (size_t)(k.h1 ^ (k.h2 * 0x9e3779b97f4a7c15ULL));
    }
};

// Canonicalize a sorted/canonical box set under G = D4 x Z^2:
// returns canonical boxes shifted to (0,0) and g_canon such that g_canon.apply(canon_boxes) == input_boxes.
struct CanonBoxes {
    std::vector<Box> boxes;
    Xf g_to_orig;           // maps canonical -> original coordinates
    CanonKey key;
    uint64_t npoly = 0;     // canonical 4-connected PNUM count
};
CanonBoxes d4_canonicalize_boxes(const std::vector<Box>& in_boxes, bool compute_pnum = false);

// ---- N x M x L Cartesian Product Table (Cell x Layer x Placement) ----
// Indexes N cells x M layers x L placements under G = D4 x Z^2, computing canonical PNUM and
// orbit equivalence classes across the entire (cell, layer) product.
struct GroupLayerCell {
    int cell = -1, layer = -1;
    int orbit_id = -1;      // shared canonical D4 x Z^2 orbit across all (cell, layer) entries
    Xf g_to_cell;           // transforms orbit canonical geometry -> cell local geometry
    uint64_t nboxes = 0;
    uint64_t npoly = 0;
    Box bbox{ 1, 1, 0, 0 };
};

struct GroupProductStats {
    size_t n_cells = 0, n_layers = 0;
    uint64_t n_placements = 0;
    uint64_t nonempty_pairs = 0;
    uint64_t unique_orbits = 0;
    uint64_t total_local_boxes = 0;
    uint64_t unique_orbit_boxes = 0;
    uint64_t total_local_polys = 0;
    double t_build = 0;
};

struct GroupProductTable {
    // Indexed [cell * n_layers + layer]
    size_t n_cells = 0, n_layers = 0;
    std::vector<GroupLayerCell> entries;
    std::vector<CanonBoxes> orbits;
    GroupProductStats st;

    // Build N x M x L product from per-cell, per-layer boxes and placement counts.
    static GroupProductTable build(size_t n_cells, size_t n_layers,
                                   const std::vector<std::vector<std::vector<Box>>>& cell_layer_boxes,
                                   uint64_t total_placements);
};

// ---- Optimal Hierarchy Rebuild (D4 x Z^2 Quotient + 2D Lattice Array Synthesis + MDL Inlining) ----
struct RebuildOpts {
    bool dedup_d4 = true;           // Pass 1: bottom-up D4 x Z^2 isomorphic cell quotienting
    bool synth_arrays = true;       // Pass 2: 2D arithmetic lattice array synthesis on sibling placements
    bool mdl_inline = true;         // Pass 3: MDL cost-guided singleton inlining & empty cell pruning
    bool verify_exact = false;      // Correct-by-construction flat-oracle self-check (small/medium designs)
    double w_cell = 8.0, w_inst = 2.0, w_box = 1.0;
};

struct RebuildStats {
    uint64_t cells_before = 0, cells_after = 0;
    uint64_t inst_before = 0, inst_after = 0;
    uint64_t boxes_before = 0, boxes_after = 0;
    uint64_t iso_merged = 0;        // cells merged via D4 x Z^2 canonical isomorphism
    uint64_t arrays_synthesized = 0;// 2D lattice arrays discovered from scattered placements
    uint64_t inst_collapsed = 0;    // individual placements collapsed into 2D arrays
    uint64_t cells_inlined = 0;
    bool verified = false;
    bool verify_ok = true;
    double t_rebuild = 0;
};

// Rebuilds `r` in-place into an optimal D4 x Z^2 quotiented, array-synthesized hierarchy.
// `roots` lists root cell indices (never merged away or inlined into parents).
RebuildStats rebuild_optimal_hierarchy(TopoResult& r, const std::vector<int>& roots,
                                       const RebuildOpts& opts = RebuildOpts());

// Synthesize 2D lattice arrays from a list of sibling TopoInst placements (exact partition).
// Returns number of individual placements collapsed.
uint64_t synthesize_2d_arrays(std::vector<TopoInst>& inst, uint64_t& n_arrays_out);

// ---- Hierarchical Sliding-Window CMP Density (No Flattening!) ----
struct DensityResult {
    int64_t nx = 0, ny = 0;
    int64_t origin_x = 0, origin_y = 0;
    int64_t step = 0, window = 0;
    double global_density = 0;
    double min_density = 0, max_density = 0;
    uint64_t total_windows = 0;
    uint64_t low_violations = 0, high_violations = 0;
    uint64_t fast_cell_hits = 0;    // placements accumulated in O(1) via precomputed cell area
    uint64_t clipped_boxes = 0;     // leaf boxes actually clipped across grid lines
    std::vector<Box> viol_boxes;    // violating window boxes (capped if huge)
    double t_eval = 0;
    std::string error;
};

// Exact hierarchical sliding-window density over Dag layer A (assumes disjoint/canonical cell boxes
// or falls back cleanly if cells overlap; exact clipping on straddling tiles).
// Set `overlap_safe = true` to verify/handle overlapping placements conservatively by clipping only
// overlapping subtrees while keeping disjoint subtrees O(1).
DensityResult hier_density(const Dag& g, int root, int64_t step_dbu, int64_t win_dbu,
                           double min_d = 0.0, double max_d = 1.0,
                           size_t max_viol_boxes = 100000);

// Flat reference density (exact box-to-grid clipping) for self-checking & flat fallback.
DensityResult flat_density(const std::vector<Box>& canon_boxes, const Box& chip_bbox,
                           int64_t step_dbu, int64_t win_dbu,
                           double min_d = 0.0, double max_d = 1.0,
                           size_t max_viol_boxes = 100000);

// ---- Vectorized Multi-Op Batching (X = op Y) ----
struct PredSpec {
    int op = T_AREA;        // T_AREA, T_PERIMETER, T_BBOX_MIN, T_BBOX_MAX, T_RECT, T_EDGE_LENGTH (+ NOT_*)
    int64_t lo = INT64_MIN;
    int64_t hi = INT64_MAX;
};

// Evaluate K predicates on layer A in ONE hierarchical minimal-promotion pass + ONE polygon PNUM pass!
// Returns K TopoResults (exact match to running hier_topo(g, specs[k].op, ..., P_k) individually).
std::vector<TopoResult> hier_pred_batch(const Dag& g, const std::vector<PredSpec>& specs,
                                        size_t max_elements = 50000000);

// Flat vectorized multi-predicate evaluation on canonical disjoint boxes A in ONE PNUM pass!
std::vector<TopoOut> flat_pred_batch(const std::vector<Box>& A, const std::vector<PredSpec>& specs);

// Evaluate K Booleans (OP_AND, OP_OR, OP_NOT, OP_XOR) on the SAME (A, B) sharing ONE Dag & plan!
std::vector<TopoResult> hier_bool_batch(const Dag& g, const std::vector<int>& ops,
                                        size_t max_elements = 50000000);

}  // namespace hb
