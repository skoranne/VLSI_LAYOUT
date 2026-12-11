#pragma once
// File   : drc_checks.hpp
// Purpose: the geometric check primitives of the sky130 periphery BEOL DRC (drc_engine.cpp).
//
// CLEAN-ROOM INTERFACE. drc_engine.cpp handles input, rule dispatch and reports, and calls these
// functions once per rule with the deck's values. The bodies in drc_checks.cpp are placeholders
// that report no markers. Implement them from SPEC_edge_checks.md (behaviour only) and validate
// them black-box with src/regress/drc/run_drc.py, which compares against KLayout running
// sky130A_mr.drc.
//
// Conventions (SPEC sections 2 and 3):
//   * All coordinates and distances are integer database units (dbu). Areas are in dbu^2.
//   * A Layer holds the ORIGINAL input shapes:
//       - boxes: one entry per input rectangle;
//       - polys: one entry per non-rectangular rectilinear input polygon (a single ring, as
//         read, without the closing point).
//     Duplicates and overlaps are kept. Merging, splitting and orientation are the checks' job.
//   * Every check APPENDS Markers to `out`. The engine sorts the markers, and each check must
//     itself report a marker set (no duplicates; SPEC 2).
//   * Edge-pair marker: pair = true, e[0..3] = first edge (x1,y1,x2,y2), e[4..7] = second edge.
//     Edges are directed with the interior on the right. bb = bounding box of both edges.
//     value = the distance of the pair in um. It is informational only: it is not compared.
//   * Single-edge marker: pair = true, e[0..3] = the edge, e[4..7] = 0; bb = the edge's box.
//   * Polygon marker: pair = false, bb = the polygon's bounding box, e[0..3] = bb, e[4..7] = 0.
//     value = area in um^2 for the area and hole rules, 0 otherwise. The regression compares
//     polygon markers by bounding box.
//   * Off-grid marker: pair = true, all four points = the vertex.
//   * Symmetric checks (width, space on one input) may report the two edges in either order; the
//     regression compares them unordered. Non-symmetric checks (enclosure, separation,
//     edge-based space) must report the first input's edge first.
#include <cstdint>
#include <string>
#include <vector>

namespace drc {

struct Box { int32_t x1, y1, x2, y2; };
struct Pt { int32_t x, y; };

struct Layer {
    std::string name;
    std::vector<Box> boxes;                 // input rectangles (x1 <= x2, y1 <= y2), duplicates kept
    std::vector<std::vector<Pt>> polys;     // input rectilinear polygons (one ring each, as read)
    bool empty() const { return boxes.empty() && polys.empty(); }
};

struct Marker {
    Box bb;          // bounding box (dbu)
    double value;    // measured value (um or um^2), informational
    int32_t e[8];    // see the conventions above
    bool pair;       // true: edge pair / edge / off-grid vertex; false: polygon (bb)
};

struct CheckEnv {
    double dbu = 0.001;   // um per dbu
    int threads = 0;      // 0 = hardware concurrency (cap 16)
    bool quiet = true;
    int64_t mem_mb = 1024;  // band workspace budget: fewer bands run at once when their estimated
                            // working sets would exceed it (results do not depend on it)
};

// ---- single-layer distance checks (SPEC 3, 4, 5) -------------------------------------------------
// Euclidean width < d on the merged polygons of L (symmetric, blocked pairs dropped). Rules: li.1,
// m1.1, m2.1, m3.1, m4.1, m5.1, ct.1_a, via.1a_a, via2.1a_a, via3.1_a, via4.1_a.
void check_width(const CheckEnv& env, const Layer& L, int32_t d, std::vector<Marker>& out);

// Euclidean space < d, notches included (symmetric, blocked pairs dropped).
//   merged_then_split = false: the input shapes are checked as they are (SPEC 4.2): ct.2, via.2,
//                       via2.2, via3.2, via4.2, m5.2.
//   merged_then_split = true:  L is merged first, then large polygons are split (SPEC 4.3/4.4):
//                       li.3.
//   as_polygons = true: report the polygon spanned by each pair instead of the pair (via4.2).
void check_space(const CheckEnv& env, const Layer& L, int32_t d, bool merged_then_split, bool as_polygons,
                 std::vector<Marker>& out);

// Metal spacing with the huge-metal split (SPEC 5.2), for m1..m4:
//   huge  = (L shrunk by `half`, then grown by `half`, snapped to `grid`) AND L
//   out_nonhuge: space(non-huge edges, d_nonhuge)                         (mX.2)
//   out_huge   : separation(huge edges, non-huge edges, d_huge)
//                + space(huge edges, d_huge)                              (mX.3*)
// These are edge-collection checks: no blocking, and non-symmetric output.
void check_huge_space(const CheckEnv& env, const Layer& L, int32_t half, int32_t grid, int32_t d_nonhuge,
                      int32_t d_huge, std::vector<Marker>* out_nonhuge, std::vector<Marker>* out_huge);

// ---- two-layer checks (SPEC 6) ---------------------------------------------------------------------
// Euclidean enclosure of `inner` by `outer` < d (outer edge first, inner edge second). Rules:
// 791_m1.4, m2.4, via2.4, m3.4, via3.4, m4.3, via4.4, m5.3.
void check_enclosure(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t d, std::vector<Marker>& out);

// via.4a: outer.edges enclosing (inner edges in an exact-width-w relation), Euclidean, < d.
// An edge-collection check (SPEC 6.2).
void check_enclosure_exact_width(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t w, int32_t d,
                                 std::vector<Marker>& out);

// Two-adjacent-sides enclosure in the projection metric (SPEC 6.3). Outputs each flagged inner
// shape as a polygon marker.
//   inner_exact_width > 0: only the inner edges in an exact-width relation take part (via.5a).
//   outer_as_edges = true: the outer layer enters as an edge collection (via.5a).
// Rules: li.5, m1.5, via.5a, m2.5, via2.5, via3.5.
void check_adjacent_enclosure(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t d,
                              int32_t inner_exact_width, bool outer_as_edges, std::vector<Marker>& out);

// cut NOT cover, as polygon markers (SPEC 4.5, 6.4). Rules: ct.4, m1.4, m2.4_a, via2.4_a, m3.4_a,
// via3.4_a, m4.3_a, via4.4_a, m5.3_a.
void check_not_covered(const CheckEnv& env, const Layer& cut, const Layer& cover, std::vector<Marker>& out);

// via.4a_a: edges of the square cuts of size w that lie outside `cover`. Edges on the cover's
// boundary count as covered (SPEC 6.4).
void check_square_edges_outside(const CheckEnv& env, const Layer& cut, int32_t w, const Layer& cover,
                                std::vector<Marker>& out);

// ---- shape checks (SPEC 6.1, 7) --------------------------------------------------------------------
// Input shapes that are not rectangles (ct.1, via.1a, via2.1a, via3.1, via4.1): polygon markers.
void check_non_rectangular(const CheckEnv& env, const Layer& L, std::vector<Marker>& out);
// Edges longer than l (ct.1_b, via*.1*_b): edge markers. merged = true: edges of the merged
// region. In earlier runs, merged edges reproduced every deck rule, so the engine passes true;
// false (edges of each input shape) is kept for probing.
void check_max_length(const CheckEnv& env, const Layer& L, int32_t l, bool merged, std::vector<Marker>& out);
// Merged polygons with area < limit (dbu^2), holes subtracted: li.6, m1.6, m2.6, m3.6, m4.4a, m5.4.
void check_min_area(const CheckEnv& env, const Layer& L, int64_t limit, std::vector<Marker>& out);
// Holes of the merged polygons with area < limit (dbu^2): m1.7, m2.7, m3.7, m4.7, m5.7.
void check_min_hole(const CheckEnv& env, const Layer& L, int64_t limit, std::vector<Marker>& out);
// Merged-outline vertices off the grid (dbu): the *_OFFGRID rules.
void check_offgrid(const CheckEnv& env, const Layer& L, int32_t grid, std::vector<Marker>& out);
// Drop the cached spatial index of L (call before freeing or refilling a layer's shapes).
void release_layer_index(const Layer& L);

}  // namespace drc
