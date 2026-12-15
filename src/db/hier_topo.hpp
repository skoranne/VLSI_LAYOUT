#pragma once
// hier_topo.hpp -- exact POLYGON and EDGE topological selectors (DE-9IM on the integer grid),
// flat and hierarchical.  Proofs: lean/HierBoolean/PolyTopo.lean.
//
// Model (pixel model, exact for integer boxes).  A region is a set of unit pixels
// [x,x+1] x [y,y+1].  Two pixels are
//     area-related   iff equal                      (closed boxes meet in an area)
//     edge-related   iff equal or 4-adjacent        (meet in a segment or more)
//     corner-related iff equal or 8-adjacent        (meet at all)
// A POLYGON of A (its PNUM class) is a 4-connected component of A's pixels; corner-only contact
// does not connect.  This depends only on the point set, never on how A is cut into boxes.
// A polygon selector is a Boolean formula over these per-polygon facts about B:
//     ov   : P and B share a pixel                       (area overlap)
//     edge : some P pixel is edge-related to a B pixel   (segment contact or more)
//     touch: some P pixel is corner-related to a B pixel (any contact)
//     in   : every pixel of P is in B                    (P inside B)
//     cont : some 4-component Q of B lies inside P       (P contains Q)
//     eq   : some 4-component Q of B equals P
//     povl : some 4-component Q of B overlaps P, and neither one contains the other
// The selected polygons are output whole.
// An EDGE selector classifies each unit boundary edge (p in A, q not in A, p and q 4-adjacent).
// It looks at whether p is in B and whether q is in B:
//     (1,1) INSIDE_EDGE    (0,0) OUTSIDE_EDGE    (1,0) COINCIDENT_INSIDE    (0,1) COINCIDENT_OUTSIDE
// Each NOT_* edge selector is the complement within A's boundary.
//
// Hierarchy (HPLAN I0/I1/I2).  Take one occurrence O of a cell inside the root and call everything
// outside O "foreign".  O is CLEAN (I0) when all three of these hold:
//     (c1) O's A has no edge-relation to foreign A   (its polygons stay polygons of the root)
//     (c2) O's A has no corner-relation to foreign B (its polygons see only O's B)
//     (c3) O's B has no corner-relation to foreign A (foreign polygons do not see O's B)
// Then Sel(root) = g_O . Sel(cell) u Sel(root minus O), where g_O is O's placement transform
// (lemmas sel_decomp and edge_decomp, plus equivariance under D4 x Z^2).  If O touches its
// parent's local geometry (I1) or a sibling (I2), it is descended into; its local geometry
// becomes the parent's residual, which is evaluated flat.  Induction over the DAG (lemma
// hier_correct) makes the result exact, whatever box representation the cells use.
#include "hier_engine.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace hb {

// op codes (same numbering as hierbool_lib op_code)
enum TopoOp {
    T_INTERACT = 30, T_NOT_INTERACT, T_INSIDE, T_NOT_INSIDE, T_OUTSIDE, T_NOT_OUTSIDE, T_TOUCH, T_NOT_TOUCH,
    T_CUT, T_NOT_CUT, T_DISJOINT, T_NOT_DISJOINT, T_EQUAL, T_NOT_EQUAL, T_CONTAINS, T_NOT_CONTAINS,
    T_COVERS, T_NOT_COVERS, T_COVEREDBY, T_NOT_COVEREDBY, T_OVERLAPS, T_NOT_OVERLAPS, T_MEET, T_NOT_MEET,
    T_INSIDE_EDGE = 60, T_NOT_INSIDE_EDGE, T_OUTSIDE_EDGE, T_NOT_OUTSIDE_EDGE,
    T_COINC_INSIDE_EDGE, T_NOT_COINC_INSIDE_EDGE, T_COINC_OUTSIDE_EDGE, T_NOT_COINC_OUTSIDE_EDGE
};
inline bool topo_is_poly(int op) { return op >= 30 && op <= 53; }
inline bool topo_is_edge(int op) { return op >= 60 && op <= 67; }
int topo_code(const char* name);          // -1 if not a topological selector
const char* topo_name(int op);
// polygon selector as a function of the per-polygon facts
bool topo_poly_select(int op, bool ov, bool edge, bool touch, bool in, bool cont, bool eq, bool povl);
// edge selector as a function of (p in B, q in B)
bool topo_edge_select(int op, bool pB, bool qB);

// Directed boundary edge. side: 0 = interior above (horizontal), 1 = interior below,
// 2 = interior right (vertical), 3 = interior left.  Endpoints x1<=x2, y1<=y2.
struct Edge { int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0; int side = 0; };
inline bool operator==(const Edge& a, const Edge& b) {
    return a.x1 == b.x1 && a.y1 == b.y1 && a.x2 == b.x2 && a.y2 == b.y2 && a.side == b.side;
}
std::vector<Edge> edges_canon(std::vector<Edge> e);     // merge collinear same-side, sorted
std::vector<Box> edges_to_boxes(const std::vector<Edge>& e);   // 1-unit strips on the interior side
Edge xf_edge(const Xf& t, const Edge& e);

struct TopoOut {
    std::vector<Box> region;    // polygon ops: union of the selected polygons (canonical)
    std::vector<Edge> edges;    // edge ops: selected boundary edges (canonical)
    uint64_t npoly = 0;         // polygon ops: number of selected polygons
};
// Exact flat evaluation (any box decomposition of A and B).
TopoOut topo_flat(const std::vector<Box>& A, const std::vector<Box>& B, int op);
// Independent brute-force reference on the pixel grid (small coordinates only; tests).
TopoOut topo_pixel_oracle(const std::vector<Box>& A, const std::vector<Box>& B, int op);
// 4-connected components (PNUM) of a canonical disjoint box set: component id per box.
std::vector<int> pnum_components(const std::vector<Box>& canon, int& ncomp);

// ---- hierarchical ----
struct TopoInst { int cell = -1; Xf t; };            // clean (I0) occurrence: reference to R(cell)
struct TopoCell {
    std::vector<Box> region; std::vector<Edge> edges; uint64_t npoly = 0;   // residual result
    std::vector<TopoInst> inst;
    int state = 0;                                    // 0 pending, 1 running, 2 done
};
struct TopoStats {
    uint64_t cells_evaluated = 0, clean_refs = 0, dirty_occurrences = 0, i1 = 0, i2 = 0, mag_dirty = 0;
    uint64_t residual_a = 0, residual_b = 0, gathers = 0, out_boxes = 0, out_edges = 0;
    double t_eval = 0;
};
struct TopoResult {
    std::vector<TopoCell> cells;   // indexed like Dag::cells (R(c) for every evaluated cell)
    TopoStats st;
    std::string error;
};
TopoResult hier_topo(const Dag& g, int op, size_t max_elements = 50000000);
// Flatten R(root) (verification): region (canonical), edges (canonical), polygon count.
TopoOut flatten_topo(const TopoResult& r, int cell, size_t budget, bool& overflow);
// Self-checks of the pruning arithmetic against its specification (lean/HierBoolean/Prune.lean):
//  range1_selfcheck: range1 over all lo, hi in [-R, R], step in [-S, S], n in [0, N] vs brute force
//  bbox_selfcheck:   every cell's hull contains its local boxes and every element (all array
//                    indices, not only the corners) of every placement, transformed
// Return the number of violations.
long range1_selfcheck(int R, int S, int N);
long bbox_selfcheck(const Dag& g, size_t max_elements = 10000000);

}  // namespace hb
