// File   : multigon.hpp
// Purpose: The OASIS MULTIGON record (id 35, SEMI P49 "curvilinear multigon extension to SEMI P39"):
//          polygons whose sides are lines, cubic Bezier curves and cubic B-splines.
//
// A shape is a list of perimeters, the exterior first, then the holes; a perimeter is a list of
// sections, each starting where the one before it ends:
//   0 lines, 1 cubic Beziers, 2 cubic Beziers through the points (control points implied),
//   3 clamped uniform cubic B-spline, 4 periodic uniform cubic B-spline (the only section of its perimeter)
// All points are integers (dbu), given from the start of the section, the start itself left out.
// The only section of a perimeter closes by itself: lines and Beziers leave the last point out.
//
//   record    35 info=000XYRDL [layer] [datatype] perimeter+ [x] [y] [repetition]
//   perimeter info=CXYR0000 section+ [x-offset] [y-offset] [repetition]    C: another perimeter follows
//   section   info=CAAAR000 [ratio] point-list                             C: another section follows
//   Files that use it start with %SEMI-OASIS-CURVILINEAR instead of %SEMI-OASIS.
//
// SEMI P49 is not public.  The layout follows the open source implementation opc-studio (Apache-2.0,
// github.com/simkoon/opc-studio), no other source was at hand.  Not confirmed: the tangents of type 2,
// here along the chord of the two neighbours as there.  (An error rule cited there, edges that turn back by 180
// degrees, would fit the bisector of the two edges better.)  We copy type 2 but never make it.
#pragma once
#include "oasis_codec.hpp"
#include <string>
#include <vector>

namespace multigon {

using oasis_codec::Pt;

enum { LINES = 0, BEZIER = 1, BEZIER_IMPLICIT = 2, BSPLINE = 3, BSPLINE_PERIODIC = 4 };

struct Section { int type = LINES; double ratio = 0; std::vector<Pt> pts; };
struct Perimeter {
    int64_t dx = 0, dy = 0;                  // start, from the x, y of the record
    std::vector<Section> sections;
    oasis_codec::Repetition rep;             // holes only
};
struct Shape { std::vector<Perimeter> perimeters; };

// Modal variables of the record that no other record has.
struct Modal { bool ratio_k = false, dx_k = false, dy_k = false; double ratio = 0; int64_t dx = 0, dy = 0; };

// The perimeters of a record; the caller handles the fields before and after them.  read fails (ParseError)
// on what the format forbids; check returns the reason why a shape cannot be written, or "".
void read(oasis_codec::Reader& s, Modal& m, Shape& out);
std::string check(const Shape& g);
void write(oasis_codec::Encoder& e, Modal& m, const Shape& g);

// A cubic Bezier curve; line: straight from the first to the last point.
struct Cubic { double x[4], y[4]; bool line; };
// The closed boundary of a perimeter, from its start point (its dx, dy not added).
void cubics(const Perimeter& p, std::vector<Cubic>& out);
struct Box { double x1, y1, x2, y2; };
Box bounds(const std::vector<Cubic>& c);     // exact extremes of the curves
// Vertices on the curves, chords closer than tol to them; not rounded, the closing point left out.
void flatten(const std::vector<Cubic>& c, double tol, std::vector<double>& x, std::vector<double>& y);
double area2(const std::vector<Cubic>& c);   // twice the signed area, exact but for rounding

// The region as simple polygons (holes joined by zero-width cuts), vertices rounded to the grid, from the x, y
// of the record.  "" or the reason why it failed.
std::string polygons(const Shape& g, double tol, std::vector<std::vector<Pt>>& out);
double tolerance();                          // LDB_CURVE_TOL in dbu, default 0.5

// The shape of one closed boundary, given as curves on any coordinates: a periodic B-spline when the curves are
// one up to eps (then curvature stays continuous after rounding), otherwise lines and Beziers.
Perimeter from_cubics(const std::vector<Cubic>& c, double eps);

}  // namespace multigon
