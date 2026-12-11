/*
 * pic_api.h : in-process C ABI of the MAGPARSER photonic (PIC) layer: all-angle region
 *             Booleans/sizing, width/space checks, cross-sections, and the waveguide /
 *             electrical router.  Meant for ccall from Julia (JuliaXLS) and any other FFI.
 *
 * Library
 *   libmagpic.so  (src/libmagpic.so; build: `make -f Makefile.nvf libmagpic.so` in src/, after
 *                 `make -C src/db`).  It contains the Fortran any-angle engine (mpr_*), the C++
 *                 layout DB (ldb_*), and the PIC C++ code (pic_*).  liblayoutdb.so also exports
 *                 the pic_* and ldb_ow_* functions (no mpr_*).
 *
 * Geometry convention (inputs and outputs)
 *   - Coordinates are int64 database units (dbu).  dbu size is the caller's business (the OASIS
 *     writer takes the unit: dbu per micron, default 1000 = 1 nm).  |coord| < 2^30 for the
 *     exact engine.
 *   - A polygon set ("rings") is: nr rings, off[nr+1] 0-based start index of each ring into
 *     x[], y[] (off[0] = 0, off[nr] = total vertex count), no repeated closing vertex.
 *   - Inputs are read with the NONZERO winding rule: a CW ring inside a CCW ring is a hole, any
 *     ring orientation for plain shapes.  Self-overlapping / overlapping input is fine.
 *   - Outputs are merged, exact, oriented loops: outer rings CCW, hole rings CW, grouped by
 *     polygon: poly_off[np+1] 0-based ring index of each polygon's first ring (outer ring first,
 *     then its holes).  All vertices lie on the integer grid; the only geometric change is
 *     snap rounding of edge crossings (every output edge within half a dbu of the exact result).
 *
 * Ownership: every function returning void* allocates; release it with the matching *_free.
 * Arrays passed in are only read during the call (never retained).
 */
#ifndef MAGPARSER_PIC_API_H
#define MAGPARSER_PIC_API_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ regions (libmagpic.so) */
/* op codes for mpr_bool */
enum { MPR_OR = 1, MPR_AND = 2, MPR_NOT = 3 /* A - B */, MPR_XOR = 4 };
/* corner modes for mpr_size (KLayout Region.sized mode semantics for 0..5):
 *   0..5: miter, bevelled where the turn exceeds 0, 45, 90, 135, 168.75, 179.5 degrees
 *   (bevel line at distance d / cos(threshold/2) along the bisector); 2 = KLayout default.
 *   MPR_ROUND (6): circular joins, `nseg` segments per full circle (>= 8).               */
enum { MPR_ROUND = 6 };

/* Region from rings (merged, nonzero rule).  status: 0 ok.                                    */
void*   mpr_from_rings(int64_t nr, const int64_t* off, const int64_t* x, const int64_t* y, int64_t* status);
/* out = A op B.  A/B are region handles (not consumed).                                       */
void*   mpr_bool(int32_t op, void* a, void* b, int64_t* status);
/* out = A grown by d (d > 0) / shrunk by -d (d < 0); isotropic offset, corner mode as above.  */
void*   mpr_size(void* a, int64_t d, int32_t mode, int32_t nseg, int64_t* status);
/* out = A grown anisotropically (Minkowski sum with the box [-w,e] x [-s,n]); all >= 0.        */
void*   mpr_grow4(void* a, int64_t e, int64_t n, int64_t w, int64_t s, int64_t* status);
/* sizes of the merged loops: returns np (polygons); nring/nvert out.                          */
int64_t mpr_count(void* r, int64_t* nring, int64_t* nvert);
/* fill caller arrays: poly_off[np+1], ring_off[nring+1], x[nvert], y[nvert]                   */
void    mpr_get(void* r, int64_t* poly_off, int64_t* ring_off, int64_t* x, int64_t* y);
/* exact doubled area (2A) and trapezoid count                                                 */
int64_t mpr_area2(void* r);
int64_t mpr_ntraps(void* r);
/* order-independent content digest (identical to MAGPARSER_LAYER_DIGEST hsum of the traps)    */
int64_t mpr_digest(void* r);
/* write the region exactly (RECTANGLE/TRAPEZOID/POLYGON records) into an open OASIS writer   */
int     mpr_write(void* ow, void* r, int32_t layer, int32_t datatype);
void    mpr_free(void* r);

/* ------------------------------------------------------------------ OASIS writer (both libs) */
void*   ldb_ow_open(const char* path, double unit /* dbu per micron, <=0: 1000 */);
void    ldb_ow_begin_cell(void* ow, const char* name);   /* also registers it as a top cell   */
void    ldb_ow_end_cell(void* ow);
void    ldb_ow_rect(void* ow, int layer, int dt, int64_t x1, int64_t y1, int64_t x2, int64_t y2);
void    ldb_ow_polygon(void* ow, int layer, int dt, int n, const int64_t* xs, const int64_t* ys);
int     ldb_ow_close(void* ow, int64_t* stats /* may be NULL, else >= 8 */);
/* place `cell` (written before or after) in the open cell at (x, y) dbu, rotated by angle
   degrees counter-clockwise, mirrored about x first when mirror != 0 (OASIS PLACEMENT) */
void    ldb_ow_placement(void* ow, const char* cell, int64_t x, int64_t y, double angle, int32_t mirror);

/* ------------------------------------------------------------------ checks (both libs)       */
/* Edge-pair checks on oriented rings (outer CCW / holes CW, e.g. mpr_get output), Euclidean
 * metric, KLayout conventions: a pair is reported when its distance is < limit, edges meeting
 * at an angle >= 90 degrees are ignored, adjacent edges of one ring are ignored.
 *   kind 0 WIDTH: interior-facing pairs of A            (B ignored)
 *   kind 1 SPACE: exterior-facing pairs of A            (B ignored)
 *   kind 2 SEPARATION: exterior-facing pairs between A and B
 * pairs[8*k..]: x1 y1 x2 y2 (edge of the first ring) x3 y3 x4 y4 (edge of the second), dist[k].
 * Returns the number of violations (fills at most cap); *dmin = smallest pair distance found
 * (< limit), or limit if none.                                                               */
int64_t pic_check(int32_t kind,
                  int64_t nra, const int64_t* offa, const int64_t* xa, const int64_t* ya,
                  int64_t nrb, const int64_t* offb, const int64_t* xb, const int64_t* yb,
                  double limit, int64_t cap, double* pairs, double* dist, double* dmin);

/* Cross-section: the parts of the cut segment p0->p1 inside the (nonzero) rings.
 * Returns the number of intervals (fills at most cap); s0[k] < s1[k] are distances from p0 in
 * dbu, sorted, merged (touching intervals joined).                                            */
int64_t pic_xsect(int64_t nr, const int64_t* off, const int64_t* x, const int64_t* y,
                  double x0, double y0, double x1, double y1,
                  int64_t cap, double* s0, double* s1);

/* ------------------------------------------------------------------ router (both libs)       */
typedef struct {
    double x, y;          /* dbu                                                              */
    double angle;         /* degrees, direction pointing OUT of the device (route leaves along it) */
    double width;         /* dbu                                                              */
} pic_port;

enum { PIC_BEND_SHARP = 0, PIC_BEND_ARC = 1, PIC_BEND_EULER = 2 };
enum { PIC_ROUTE_MANHATTAN = 0, PIC_ROUTE_DIRECT = 1, PIC_ROUTE_WAYPOINTS = 2 };

typedef struct {
    int32_t layer, datatype;
    int32_t bend;         /* PIC_BEND_*; electrical routes normally SHARP                      */
    int32_t join;         /* reserved: sharp corners are square (segments extended by w/2)     */
    double  radius;       /* bend radius (dbu)                                                 */
    double  euler_p;      /* Euler bends: fraction of the bend angle in clothoid parts (0..1]  */
    double  min_straight; /* straight length kept at each port before the first bend (dbu)    */
    double  tol;          /* max chord sagitta of arcs (dbu), default 0.25                     */
    double  taper_width;  /* > 0: tapered routes: straights widened to this width ...          */
    double  taper_len;    /* ... with linear tapers of this length at each end                 */
    double  min_wide_len; /* straights shorter than 2*taper_len + this stay narrow             */
    double  pitch;        /* bundle pitch (centre to centre, dbu)                              */
    int32_t fanout;       /* reserved (not implemented): no S-bend fanout; bundles keep the    */
                          /* port spacing, `pitch` staggers the turn positions                 */
    int32_t reserved;
} pic_route_opts;

void*   pic_router_new(const pic_route_opts* o);
/* one route a -> b.  mode PIC_ROUTE_*; waypoints (dbu) for WAYPOINTS (any angle);
 * nw > 0: per-segment widths (electrical), segment k = k-th straight of the centreline.
 * Returns the route id (>= 0) or < 0 on error.                                               */
int64_t pic_route_add(void* r, const pic_port* a, const pic_port* b, int32_t mode,
                      int64_t nwp, const double* wpx, const double* wpy,
                      int64_t nw, const double* seg_width);
/* bundle of n routes a[k] -> b[k] (k paired after sorting along the port line so routes do
 * not cross); all a share one direction, all b share one direction (any angle; the two
 * differ by a multiple of 90 degrees).  Returns the first route id.                          */
int64_t pic_route_bundle(void* r, int64_t n, const pic_port* a, const pic_port* b);
/* build every route's polygons; nthreads <= 0: all cores.  Returns 0 or an error count.      */
int64_t pic_router_run(void* r, int32_t nthreads);
/* result polygons (hole-free rings, CCW): returns the polygon count; nvert out               */
int64_t pic_router_count(void* r, int64_t* nvert);
void    pic_router_get(void* r, int64_t* route_id, int64_t* off, int64_t* x, int64_t* y);
/* centreline of one route as a polyline (dbu); returns the point count (fills at most cap)   */
int64_t pic_router_centerline(void* r, int64_t route, int64_t cap, double* x, double* y, double* w);
/* write OASIS: per_route_cells = 1: every route in its own cell R<id> placed in TOP          */
int     pic_router_write_oasis(void* r, const char* path, double unit, int32_t per_route_cells);
const char* pic_router_error(void* r);
void    pic_router_free(void* r);

#ifdef __cplusplus
}
#endif
#endif
