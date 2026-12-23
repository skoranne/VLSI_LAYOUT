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
#include <climits>
#include <string>
#include <vector>

namespace hb {

// op codes (same numbering as hierbool_lib op_code)
enum TopoOp {
    T_INTERACT = 30, T_NOT_INTERACT, T_INSIDE, T_NOT_INSIDE, T_OUTSIDE, T_NOT_OUTSIDE, T_TOUCH, T_NOT_TOUCH,
    T_CUT, T_NOT_CUT, T_DISJOINT, T_NOT_DISJOINT, T_EQUAL, T_NOT_EQUAL, T_CONTAINS, T_NOT_CONTAINS,
    T_COVERS, T_NOT_COVERS, T_COVEREDBY, T_NOT_COVEREDBY, T_OVERLAPS, T_NOT_OVERLAPS, T_MEET, T_NOT_MEET,
    T_INSIDE_EDGE = 60, T_NOT_INSIDE_EDGE, T_OUTSIDE_EDGE, T_NOT_OUTSIDE_EDGE,
    T_COINC_INSIDE_EDGE, T_NOT_COINC_INSIDE_EDGE, T_COINC_OUTSIDE_EDGE, T_NOT_COINC_OUTSIDE_EDGE,
    // POLYGON PREDICATES: select the polygons whose value v lies in [lo, hi) (NOT_*: outside).
    // v is intrinsic to the polygon's point set and invariant under D4 x Z^2:
    T_AREA = 80, T_NOT_AREA, T_PERIMETER, T_NOT_PERIMETER, T_BBOX_MIN, T_NOT_BBOX_MIN,
    T_BBOX_MAX, T_NOT_BBOX_MAX, T_RECT, T_NOT_RECT,          // RECT: the polygon is a rectangle (no range)
    // EDGE PREDICATE: the maximal boundary edges (collinear, same interior side) of length in [lo, hi)
    T_EDGE_LENGTH = 90, T_NOT_EDGE_LENGTH
};
inline bool topo_is_pred(int op) { return (op >= 80 && op <= 89) || op == 90 || op == 91; }
inline bool topo_is_poly(int op) { return (op >= 30 && op <= 53) || (op >= 80 && op <= 89); }
inline bool topo_is_edge(int op) { return (op >= 60 && op <= 67) || op == 90 || op == 91; }
// predicate range [lo, hi) (dbu, dbu^2 for AREA); ignored by the DE-9IM selectors
struct TopoParam { int64_t lo = INT64_MIN, hi = INT64_MAX; };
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
TopoOut topo_flat(const std::vector<Box>& A, const std::vector<Box>& B, int op, const TopoParam& P = TopoParam());
// Independent brute-force reference on the pixel grid (small coordinates only; tests).
TopoOut topo_pixel_oracle(const std::vector<Box>& A, const std::vector<Box>& B, int op, const TopoParam& P = TopoParam());
// 4-connected components (PNUM) of a canonical disjoint box set: component id per box.
std::vector<int> pnum_components(const std::vector<Box>& canon, int& ncomp);

// ---- hierarchical ----
// Reference to a result cell: one placement, or a regular array of it (cols x rows, steps u and v).
struct TopoInst { int cell = -1; Xf t; int64_t cols = 1, rows = 1, ux = 0, uy = 0, vx = 0, vy = 0; };
struct TopoCell {
    std::vector<Box> region; std::vector<Edge> edges; uint64_t npoly = 0;   // result held by this cell
    std::vector<TopoInst> inst;
    int state = 0;                                    // 0 pending / not emitted, 1 running, 2 done
    std::string name;                                 // output cell name (empty: Dag::cells[index].name)
    int src = -1;                                     // the Dag cell this result cell belongs to
};
struct TopoStats {
    uint64_t cells_evaluated = 0, clean_refs = 0, dirty_occurrences = 0, i1 = 0, i2 = 0, mag_dirty = 0;
    uint64_t residual_a = 0, residual_b = 0, gathers = 0, out_boxes = 0, out_edges = 0;
    double t_eval = 0;
    // minimal-promotion engine (hier_min.cpp)
    uint64_t elements = 0;            // placement elements classified (once per cell, not per flat instance)
    uint64_t partial = 0;             // elements that keep a specialised variant (some polygons promoted)
    uint64_t inlined = 0;             // elements promoted whole (magnified placements)
    uint64_t variants = 0, live_variants = 0;   // (cell, promoted set) classes created / reachable
    uint64_t polys = 0;               // polygons held over all cells (each root polygon is held once per holder cell)
    uint64_t promoted_polys = 0, promoted_boxes = 0;   // promoted out of an element into its parent
    uint64_t eval_polys = 0, eval_tasks = 0;    // polygons evaluated (once per holder cell), in tasks
    uint64_t core_cells = 0;          // cells split into a shared core plus variants
    uint64_t inlined_cells = 0;       // once-referenced variant / core cells spliced into their parent
    double t_index = 0, t_plan = 0, t_cmp = 0, t_emit = 0;
};
struct TopoResult {
    // cells[c] for c < Dag::cells.size() is the result of Dag cell c with nothing promoted (roots are
    // always of this kind); further entries are specialised variants and shared cores (see name / src).
    std::vector<TopoCell> cells;
    TopoStats st;
    std::string error;
};
// Hierarchical evaluation by MINIMAL PROMOTION (hier_min.cpp, lean/HierBoolean/MinimalHier.lean).
// The atoms are the polygons (4-connected components) of A.  A polygon of an occurrence is promoted
// to the parent exactly when it is in CONFLICT with geometry foreign to the occurrence:
//     edge contact with foreign A (it is then only a part of a root polygon), or
//     contact with foreign B at the level the operator reads (area / edge / corner), or
//     for SPACE, foreign A within the straight distance dmax.
// Every other polygon is held by its cell and evaluated there once, against the cell's own subtree.
// An occurrence keeps a VARIANT of its cell: the cell minus the promoted polygons.  Variants are
// shared by (cell, promoted set), so equal conflict patterns share one result cell, whatever the
// foreign geometry looks like.  A cell with several variants is emitted as one shared core (the
// polygons and placements common to all of them) plus one small cell per variant.
// Predicate ops (topo_is_pred) read only A: B is ignored.
TopoResult hier_topo(const Dag& g, int op, size_t max_elements = 50000000, const TopoParam& P = TopoParam());
// Booleans (OP_AND, OP_OR, OP_NOT, OP_XOR) by minimal promotion.  op(A, B) is pointwise, so the
// atoms are the boxes of an owner layer and the only conflict is foreign B over an own box that
// the cell's own B does not cover there.  Every box is evaluated once per cell; a variant is
// (cell, promoted boxes).  The result is a region per cell (TopoCell::region), with the same
// core + variant emission; overlapping emitted boxes are allowed.  and_owner: 0 A, 1 B, -1 auto.
TopoResult hier_bool_min(const Dag& g, int op, size_t max_elements = 50000000, int and_owner = -1);
// The earlier whole-occurrence engine (an occurrence with any conflict is descended into and
// evaluated in its parent).  Kept as a reference: HB_HIER_LEGACY=1 routes hier_topo / hier_dim here.
TopoResult hier_topo_legacy(const Dag& g, int op, size_t max_elements = 50000000, const TopoParam& P = TopoParam());
// Flatten R(root) (verification): region (canonical), edges (canonical), polygon count.
TopoOut flatten_topo(const TopoResult& r, int cell, size_t budget, bool& overflow);
// Self-checks of the pruning arithmetic against its specification (lean/HierBoolean/Prune.lean):
//  range1_selfcheck: range1 over all lo, hi in [-R, R], step in [-S, S], n in [0, N] vs brute force
//  bbox_selfcheck:   every cell's hull contains its local boxes and every element (all array
//                    indices, not only the corners) of every placement, transformed
// Return the number of violations.
long range1_selfcheck(int R, int S, int N);

// ---- DIMENSIONAL checks (INTERNAL WIDTH, EXTERNAL SPACE, ENCLOSURE), flat and hierarchical ----
// Pixel model, projection metric with exact shielding (lean/HierBoolean/DimCheck.lean).  A marker
// is a straight run of pixels along a row (H) or a column (V):
//   WIDTH  A < d : a maximal run of L >= 1 pixels of A bounded by non-A pixels on both ends, L < d
//                  (the interior distance between two facing edges of A is L).
//   SPACE  A < d : a maximal run of L >= 1 non-A pixels bounded by A pixels on both ends, L < d
//                  (notches included: the two A pixels may belong to the same polygon).
//   ENCL  O, I < d: a maximal run of L >= 0 pixels of O minus I.  One end is an O-and-I pixel,
//                  the other end a non-O pixel, and L < d.  L = 0 is an inner edge on (coincident
//                  with) the outer edge; it is reported as a unit boundary edge.
// The runs of one orientation never touch each other, so the union of their pixels (canonical
// boxes) is a faithful encoding of the marker set.  Every run carries its length, so a run
// computed once for the largest threshold answers every smaller threshold by filtering on L.
// This is exact (lemma dim_threshold), so WIDTH < 0.5 and < 0.6 are one pass.
enum DimOp { D_WIDTH = 0, D_SPACE = 1, D_ENCL = 2, D_SPACE_OWN = 3 /* internal: dim_flat_own */ };
int dim_code(const char* name);     // WIDTH | SPACE | ENCLOSURE (ENCL), -1 otherwise
const char* dim_name(int op);
struct DimOut {
    std::vector<Box> h, v;          // canonical pixel sets of the horizontal / vertical runs
    std::vector<Edge> e;            // ENCL: zero-length markers (canonical boundary edges)
};
bool dim_same(const DimOut& a, const DimOut& b);
// one output per threshold (ds: thresholds in dbu, any order); A = the layer (or outer), B = inner
// joined: the runs of both orientations as one region in DimOut::h (v stays empty)
std::vector<DimOut> dim_flat(int op, const std::vector<Box>& A, const std::vector<Box>& B, const std::vector<int64_t>& ds, bool joined = false);
// SPACE runs of A with at least one of the two bounding A pixels in `own` (own is a subset of A).
// The hierarchical engine evaluates the polygons a cell holds (own) inside a view of everything
// within dmax of them (A); runs between two view pixels belong to other holders.
std::vector<DimOut> dim_flat_own(const std::vector<Box>& A, const std::vector<Box>& own, const std::vector<int64_t>& ds);
// brute force on the pixel grid, straight from the definition (small coordinates; tests)
std::vector<DimOut> dim_pixel_oracle(int op, const std::vector<Box>& A, const std::vector<Box>& B, const std::vector<int64_t>& ds);
DimOut dim_xf(const Xf& t, const DimOut& o);   // place a result (H and V swap under 90-degree rotations)
// Hierarchical evaluation.  An occurrence O is CLEAN when no foreign box of a layer the check
// reads meets the closed hull of O's geometry expanded by dmax = max(ds).  One plan (halo dmax)
// serves every threshold: a clean occurrence at dmax is clean at every d <= dmax.
struct DimCell { std::vector<DimOut> res; std::vector<TopoInst> inst; int state = 0; std::string name; int src = -1; };
struct DimResult { std::vector<DimCell> cells; TopoStats st; std::string error; std::vector<int64_t> ds; };
// Minimal promotion (see hier_topo).  WIDTH and ENCLOSURE markers lie inside one polygon of A, so
// they need no halo at all: WIDTH conflicts are edge contacts with foreign A, ENCLOSURE adds area
// overlap with foreign B.  Only SPACE reads across polygons, within the straight distance dmax.
DimResult hier_dim(const Dag& g, int op, const std::vector<int64_t>& ds, size_t max_elements = 50000000);
// Plans kept from earlier operations on Dag uid (0: all of them) are freed.
void plan_cache_drop(uint64_t uid);
DimResult hier_dim_legacy(const Dag& g, int op, const std::vector<int64_t>& ds, size_t max_elements = 50000000);
std::vector<DimOut> flatten_dim(const DimResult& r, int cell, size_t budget, bool& overflow);
long bbox_selfcheck(const Dag& g, size_t max_elements = 10000000);

}  // namespace hb
