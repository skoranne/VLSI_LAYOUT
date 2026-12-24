// File   : dxf_reader.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Rudimentary ASCII DXF reader (AutoCAD 2012 DXF Reference) for curvilinear and
//          all-angle test geometry (MEMS, photonics, ...).  The other input format with curves is
//          OASIS with MULTIGON records (multigon.hpp); multigons() below converts to it.
//
// Supported (2D, Z ignored): LINE, LWPOLYLINE (bulge, constant width), POLYLINE/VERTEX/SEQEND
// (2D, bulge), CIRCLE, ARC, ELLIPSE, SPLINE (rational, clamped/closed), HATCH (polyline and
// line/arc/ellipse/spline edge boundary paths), SOLID, TRACE, INSERT (scale, rotation,
// column/row arrays, nesting) with BLOCKS, extrusion (0,0,+-1) via the arbitrary-axis rule.
// Everything else is counted and skipped.
//
// Geometry model: every boundary piece is exact - a line, a conic arc c + u cos t + v sin t
// (circular arcs, bulges and ellipses; closed under the affine INSERT transforms), or a NURBS
// curve. Closed entities give loops directly; open pieces (LINE, ARC, open polylines/splines)
// on one layer are stitched into loops by matching endpoints on the output dbu grid.
// Region rule ("nesting rule"): a loop's depth is the number of other loops of its layer that
// contain it; depth-even loops are filled, depth-odd loops are holes. Loops are returned
// oriented CCW (even) / CW (odd), so the non-zero winding of the oriented loops is the region,
// and partially overlapping loops of equal depth are united.
#pragma once
#include "multigon.hpp"
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dxf {

struct Vec { double x = 0, y = 0; };

// 2D affine map p -> A p + t
struct Affine {
    double a = 1, b = 0, c = 0, d = 1, tx = 0, ty = 0;   // [a b; c d]
    Vec apply(Vec p) const { return {a * p.x + b * p.y + tx, c * p.x + d * p.y + ty}; }
    Vec lin(Vec p) const { return {a * p.x + b * p.y, c * p.x + d * p.y}; }
    Affine operator*(const Affine& o) const {             // this o other
        Affine r;
        r.a = a * o.a + b * o.c; r.b = a * o.b + b * o.d;
        r.c = c * o.a + d * o.c; r.d = c * o.b + d * o.d;
        r.tx = a * o.tx + b * o.ty + tx; r.ty = c * o.tx + d * o.ty + ty;
        return r;
    }
    double det() const { return a * d - b * c; }
};

struct Nurbs {
    int degree = 1;
    std::vector<double> knots;
    std::vector<Vec> cp;
    std::vector<double> w;        // empty = non-rational
    Vec eval(double t) const;
    double tmin() const { return knots[degree]; }
    double tmax() const { return knots[cp.size()]; }
};

// One exact boundary piece, traversed from its start to its end.
struct Piece {
    enum Kind { LINE, CONIC, SPLINE } kind = LINE;
    Vec p0, p1;                   // exact start and end (all kinds)
    Vec c, u, v; double t0 = 0, t1 = 0;   // CONIC: c + u cos t + v sin t, t from t0 to t1
    int spline = -1; bool rev = false;    // SPLINE: index into Drawing::splines, reversed?
    void reverse() { std::swap(p0, p1); std::swap(t0, t1); rev = !rev; }
};

struct Loop {
    std::string layer;
    std::vector<Piece> pieces;
    bool solid_add = false;       // wide-polyline outline: always filled (not a nesting container)
    int depth = 0;
    bool reversed = false;        // flattened loop was reversed to orient it by depth
    std::vector<int64_t> xs, ys;  // flattened, integer dbu, oriented by depth
    double area2 = 0;             // signed doubled area of the flattened, oriented loop (dbu^2)
};

struct Options {
    double tol_dbu = 1.0;         // max chord sagitta when flattening curves, in dbu
    double dbu_um = 0.001;        // database unit in micrometres
    double unit_um = 0;           // drawing unit in micrometres; 0 = from $INSUNITS (unitless -> 1 um)
    int max_insert_depth = 16;
};

struct Stats {
    std::map<std::string, int> entities, skipped;
    int open_chains_dropped = 0;
    int loops = 0;
    std::vector<std::string> warnings;
};

struct Drawing {
    double unit_um = 1.0;         // resolved drawing unit
    double scale = 1000.0;        // drawing unit -> dbu
    std::vector<Nurbs> splines;
    std::vector<Loop> loops;
    std::vector<std::string> layers;      // layer names that carry loops, sorted
    Stats st;
};

// Parse, expand INSERTs, assemble and flatten loops, compute nesting depths and orientation.
bool read(const std::string& path, const Options& o, Drawing& D, std::string& err);

// The same drawing with its hierarchy: one Drawing per BLOCK that is placed, and one for ENTITIES
// (last, named TOP or the first free TOP_n).  An INSERT becomes a placement when that is exact on the dbu grid: scale
// +-1, rotation a multiple of 90 degrees, origin and array steps on the grid.  Any other INSERT, and
// one whose block has shapes on layer 0 (they take the layer of the INSERT), is expanded where it is.
// The nesting rule works within a cell: give every cell its own region (keyholes), not depths.
struct Placement {
    std::string cell;
    int64_t x = 0, y = 0;         // dbu
    int quarter = 0;              // rotation in quarter turns, after the mirror
    bool mirror = false;          // y -> -y first
    int64_t cols = 1, rows = 1, dx = 0, dy = 0, rdx = 0, rdy = 0;
};
struct HierCell {
    std::string name;
    Drawing D;
    std::vector<Placement> places;
};
bool read_hier(const std::string& path, const Options& o, std::vector<HierCell>& cells, std::string& err);

// Layer and datatype per layer name: `layermap` lines "NAME L D" (or "NAME L/D"); otherwise names of
// the form L<n>_D<m>, <n>/<m> or <n> map to themselves and other names get the next free layer, dt 0.
bool layer_numbers(const std::string& layermap, const std::vector<std::string>& names,
                   std::map<std::string, std::pair<int, int>>& m, std::string& err);

// The loops of one layer as MULTIGONs (multigon.hpp) in dbu: every filled loop with the holes directly inside it.
// A uniform periodic cubic B-spline stays one, other cubic curves become Beziers, both exact but for rounding
// the control points to the grid; rational curves, higher degrees and conics are fitted to 0.1 dbu.
void multigons(const Drawing& D, const std::string& layer, std::vector<multigon::Shape>& out);

// Exact pieces as rational NURBS records (lines: degree 1; conics: degree-2 rational spans of
// at most 90 degrees; splines as given), in dbu, oriented like the loop. Text format:
//   CURVI v1 / LAYER name / LOOP npieces depth / N deg nctrl / K knots... / C x y w (nctrl)
bool write_curvi(const Drawing& D, const std::string& path, std::string& err);

// Drawing view of one entity in its own block coordinates (OCS flip applied, INSERT not
// expanded): flattened closed loops and open polylines in drawing units, chord sagitta <= tol
// (drawing units). rec = the entity's (group code, value) pairs, starting with (0, TYPE);
// POLYLINE VERTEX / SEQEND records may follow. Wide polylines give their centre line.
struct EntityView {
    std::vector<std::vector<Vec>> closed, open;
};
void view_entity(const std::vector<std::pair<int, std::string>>& rec, double tol, EntityView& v);

}  // namespace dxf
