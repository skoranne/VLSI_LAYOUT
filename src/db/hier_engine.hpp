#pragma once
// hier_engine.hpp -- context-variant hierarchical Boolean engine (HPLAN H1-H4).
//
// Model (HPLAN section 1/2): a cell DAG whose cells carry rectilinear geometry on two operand
// layers A and B (the "lifted" (cell, layer) view: a (cell, layer) node with an empty flattened
// subtree is pruned).  Placements carry exact transforms from the group
//     G = (D4 x Z_{>0}) |x Z^2     (8 orthogonal orientations, integer magnification, translation)
// plus regular-array lattices.  Non-orthogonal placements are rejected (accuracy guard).
//
// Algorithm (proof sketch, see lean/HierBoolean/Context.lean):
//   For op in {AND, OR, NOT, XOR}: op(0,0) = 0, so every point of R = op(A,B) lies in the
//   footprint (A u B) of some leaf geometry owner.  Each cell instance outputs
//         R  n  (A_loc u B_loc)            (its "responsibility" region)
//   computed from its own geometry plus a *context*: the foreign geometry that can change R
//   inside that region.  By the truth tables only foreign A inside own B, and foreign B inside
//   own A, can change R (AND, XOR); for NOT only foreign B inside own A; for OR nothing.
//   Contexts are expressed in the cell's own coordinates (pulled back through the placement
//   transform, an exact group action), canonicalised, and hashed: two placements whose contexts
//   coincide -- in particular all placements with an empty context -- share one result cell
//   (one "variant").  Regular arrays are classified by lattice orbit: elements whose window meets
//   no external geometry and that have the same set of overlapping lattice neighbours share a
//   context, so a W x H array costs O(#classes) variant evaluations, not O(W*H).
//   The union of all instance outputs is exactly R (each outputs a subset of R, and together
//   they cover R).  Output overlaps are allowed (region semantics).
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <map>
#include <set>

namespace hb {

struct Box { int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0; };
inline bool okb(const Box& b) { return b.x1 < b.x2 && b.y1 < b.y2; }
inline bool ovl(const Box& a, const Box& b) { return a.x1 < b.x2 && b.x1 < a.x2 && a.y1 < b.y2 && b.y1 < a.y2; }
inline Box isect(const Box& a, const Box& b) {
    return Box{ a.x1 > b.x1 ? a.x1 : b.x1, a.y1 > b.y1 ? a.y1 : b.y1, a.x2 < b.x2 ? a.x2 : b.x2, a.y2 < b.y2 ? a.y2 : b.y2 };
}
inline Box hull(const Box& a, const Box& b) {
    return Box{ a.x1 < b.x1 ? a.x1 : b.x1, a.y1 < b.y1 ? a.y1 : b.y1, a.x2 > b.x2 ? a.x2 : b.x2, a.y2 > b.y2 ? a.y2 : b.y2 };
}

enum Op { OP_AND = 0, OP_OR = 1, OP_NOT = 2, OP_XOR = 3 };

// Exact orthogonal transform p -> m * L p + t, L in D4 as an integer 2x2 matrix (entries -1,0,1).
struct Xf {
    int a = 1, b = 0, c = 0, d = 1;   // L = [a b; c d]
    int64_t m = 1;                    // magnification (>= 1)
    int64_t tx = 0, ty = 0;
    static Xf from_ldb(double angle_deg, int mirror_x, double mag, int64_t ox, int64_t oy, bool& ok);
    void apply(int64_t x, int64_t y, int64_t& ox, int64_t& oy) const { ox = m * (a * x + b * y) + tx; oy = m * (c * x + d * y) + ty; }
    Box apply(const Box& r) const;
    Xf compose(const Xf& in) const;   // this o in
    Xf inverse() const;               // requires m == 1
    Xf translated(int64_t dx, int64_t dy) const { Xf o = *this; o.tx += dx; o.ty += dy; return o; }
    int orient() const;               // 0..7 canonical code (rot index + 4*mirror)
    bool operator==(const Xf& o) const { return a == o.a && b == o.b && c == o.c && d == o.d && m == o.m && tx == o.tx && ty == o.ty; }
};

// ---- region algebra on rectilinear box sets (scanline; output is canonical) ----
std::vector<Box> region_op(const std::vector<Box>& A, const std::vector<Box>& B, int op);
std::vector<Box> region_merge(const std::vector<Box>& A);
std::vector<Box> region_clip(const std::vector<Box>& A, const Box& w);    // canonical
long double region_area(const std::vector<Box>& canon);                    // canonical input
uint64_t region_hash(const std::vector<Box>& canon, uint64_t seed);
bool bbox_of(const std::vector<Box>& v, Box& o);

// ---- input DAG ----
struct Place {
    int child = -1;
    Xf t;
    int64_t cols = 1, rows = 1;
    int64_t ux = 0, uy = 0, vx = 0, vy = 0;   // column step u, row step v (parent coords)
};
struct Cell {
    std::string name;
    std::vector<Box> a, b;   // local operand geometry (any decomposition; merged internally)
    std::vector<Place> pl;
};
struct Dag {
    std::vector<Cell> cells;
    std::vector<int> roots;  // filled by compute_roots() if empty
    uint64_t uid = 0;        // nonzero: the owner keeps this Dag unchanged and in place, so plans of it may be
                             // kept between operations until plan_cache_drop(uid) (hier_min.cpp)
    uint64_t uid_a = 0, uid_b = 0;   // likewise for the layer a / b alone: equal ids are equal flat layers
    void compute_roots();
};

struct Options {
    int op = OP_AND;
    std::set<std::string> preserve;      // PRESERVE_HIERARCHY cell names: never inlined
    bool inline_singletons = true;       // H4: inline specialised variants referenced once
    int64_t max_individual = 50000000;   // elements processed individually before giving up (rc)
    int64_t own_flat_limit = 200000;     // exact context clipping when a cell's flat layer has <= this many boxes
    int and_owner = -1;                  // AND responsibility: 0 = A-owners emit (needs foreign B only),
                                         // 1 = B-owners, 2 = both (symmetric), -1 = auto (layer with more
                                         // non-leaf geometry owns: routing above leaves needs no context)
    size_t tile_boxes = 20000;           // local evaluation of a cell is tiled (in parallel) above this
    bool and_patch = true;               // AND is monotone: a once-used context becomes the shared
                                         // empty-context variant + patch boxes (ctx n own) in the parent
    // H3 cost weights (J = w_cpu*box_ops + w_cells*cells + w_inst*instances + w_boxes*boxes)
    double w_cpu = 1e-3, w_cells = 50.0, w_inst = 2.0, w_boxes = 1.0;
    bool verbose = false;
    bool low_memory = false;              // free variant contexts after evaluation (no dedup; minimal RSS)
};

struct Stats {
    uint64_t cells = 0, placements = 0, array_placements = 0;
    long double flat_instances = 0;           // placements expanded (saturating, long double)
    uint64_t lifted_a = 0, lifted_b = 0;      // (cell, layer) nodes with nonempty flat subtree
    uint64_t pruned_placements = 0;           // placements of cells with no A/B geometry
    uint64_t variants = 0, variants_ctx = 0;  // variant evaluations; those with nonempty context
    uint64_t elements_individual = 0;         // array elements whose context was gathered
    uint64_t elements_by_orbit = 0;           // array elements resolved by lattice-orbit class
    uint64_t gathers = 0, gather_boxes = 0;   // region queries / boxes returned
    uint64_t box_ops = 0;                     // boxes fed into region ops (cpu cost proxy)
    uint64_t patches = 0, patch_boxes = 0;    // AND contexts emitted as parent-local patches
    uint64_t out_cells = 0, out_instances = 0, out_boxes = 0, inlined = 0;
    long double out_flat_boxes = 0;           // output boxes after flattening (what flat emits)
    double t_build = 0, t_eval = 0, t_emit = 0;
    double t_plan = 0, t_ctx = 0, t_resolve = 0, t_leaf = 0;   // eval breakdown (wall, nested-inclusive)
    double cost_J = 0;
    int and_owner = -1;                       // chosen AND responsibility (see Options)
};

// ---- result hierarchy ----
struct OutInst { int var = -1; Xf t; int64_t cols = 1, rows = 1, ux = 0, uy = 0, vx = 0, vy = 0; };
struct Variant {
    int cell = -1;
    bool ctx_empty = true;
    uint64_t key = 0;
    size_t ctx_boxes = 0;
    std::vector<Box> out;
    std::vector<OutInst> inst;
    bool nonempty = false;    // out or any instance nonempty
    int refs = 0;             // references from emitted parents
    bool inlined = false;
    int state = 0;            // 0 pending, 1 evaluating, 2 done
    std::string name;
};
struct Result {
    std::vector<Variant> vars;
    std::vector<int> root_vars;
    Stats st;
    std::string error;        // nonempty => failed (rc != 0)
};

Result hier_bool(const Dag& g, const Options& o);
// Emission post-pass (H4): inline once-used specialised variants, name cells, count output.
void finalize_output(const Dag& g, Result& r, const Options& o);

// Reference / verification helpers.
std::vector<Box> flatten_dag(const Dag& g, int root, bool layerA, size_t budget, bool& overflow);
std::vector<Box> flatten_result(const Result& r, int var, size_t budget, bool& overflow);
std::string stats_json(const Dag& g, const Result& r, const Options& o);
std::string dag_report(const Dag& g);
// H5: deterministic partition of variant evaluations into n cluster shards (JSON plan).
std::string shard_plan(const Dag& g, const Result& r, int nshards);   // H0: cells, placements, transform classes, per-cell stats

}  // namespace hb
