// File   : keyhole.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Keyhole hole cutting: polygons with holes -> single-contour (weakly simple)
//          polygons, as GDSII / OASIS POLYGON records require. Works for rectilinear and
//          any-angle (flattened curvilinear) integer rings.
//
// Input : closed integer rings; positive signed area = outer contour (filled, CCW),
//         negative = hole (CW). Islands inside holes are further outers. Nesting is not
//         needed: each hole is attached to the contour it sees to its west.
// Output: one ring per outer, in input order, with every hole it encloses spliced in by a
//         zero-width cut (the cut is traversed once in each direction).
//
// Algorithm (exact, integer/rational predicates in __int128):
//   holes are processed by their leftmost-lowest vertex M, west to east; a ray from M to the
//   west hits the nearest edge of the current contours (outers + holes already attached +
//   earlier cuts). The cut goes to
//     a) the hit point itself when it is an existing vertex, or an integer point inside an
//        edge (the edge is split there, exactly): the cut is horizontal, so rectilinear
//        input always gives rectilinear output;
//     b) otherwise (rational hit on a sloped edge) a visible vertex: the edge endpoint P to
//        the west, or the vertex of minimum angle inside triangle (M, hit, P) (Eberly's
//        ear-clipping bridge), so no new, rounded coordinates are introduced.
//   When the target coordinate carries several contour vertices (earlier cuts, touching
//   loops) the one whose interior wedge contains the cut direction is used.
//   Edges are found with a static segment tree over the y-slabs (non-crossing edges sorted
//   by x in every node), cuts with per-row ordered sets / row buckets, and triangle
//   candidates with a uniform vertex grid: O((n + h) log n) for n vertices and h holes.
// Coordinates must satisfy |c| <= 2^39.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace keyhole {

struct Pt {
    int64_t x, y;
    bool operator==(const Pt& o) const { return x == o.x && y == o.y; }
    bool operator!=(const Pt& o) const { return !(*this == o); }
};
using Ring = std::vector<Pt>;

struct Stats {
    size_t outers = 0, holes = 0;
    size_t axis_cuts = 0;       // horizontal cut to a vertex or to an exact point inside an edge
    size_t vertex_cuts = 0;     // visibility cut to a vertex (any angle)
    size_t touch_cuts = 0;      // zero length: the hole touches a contour at its leftmost vertex
    size_t edge_splits = 0;     // edges split at an integer cut point
    size_t orphan_holes = 0;    // no contour to the west (hole not inside any outer): dropped
    size_t wedge_fallbacks = 0; // no copy of the target vertex had the cut in its wedge
    size_t dropped_rings = 0;   // fewer than 3 distinct vertices or zero area
};

// rings -> out (one ring per outer). false when holes were orphaned or input is out of range
// (out still holds every outer); err says why.
bool cut(const std::vector<Ring>& rings, std::vector<Ring>& out, Stats* st = nullptr, std::string* err = nullptr);

// Twice the signed area (exact).
__int128 area2(const Ring& r);

// Independent check of a keyholed result: no two edges cross properly, collinear overlaps
// only between exactly reversed edges (the two sides of a cut), sum of areas == expect2.
// Returns an empty string when valid, else a description of the first violation.
std::string validate(const std::vector<Ring>& out, __int128 expect2);

}  // namespace keyhole
