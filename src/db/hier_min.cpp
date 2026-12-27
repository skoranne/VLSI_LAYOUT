// hier_min.cpp -- hierarchical evaluation by MINIMAL PROMOTION: polygon / edge topological
// selectors, polygon / edge predicates and dimensional checks (hier_topo.hpp).
// Proofs: lean/HierBoolean/MinimalHier.lean (view locality, cover, promotion plan, necessity).
//
// Atoms.  The atoms are the POLYGONS of layer A: the 4-connected components of the point set.
// Every result of these operators is attached to one polygon of the flattened design:
//     polygon selector / predicate   the polygon itself, selected or not
//     edge selector / EDGE_LENGTH    the boundary edges of the polygon
//     WIDTH, ENCLOSURE               runs of pixels inside the polygon
//     SPACE                          runs of pixels that start at a pixel of the polygon
// and it depends on the polygon and on a VIEW of what lies next to it:
//     selectors, ENCLOSURE           layer B at the level the operator reads (area overlap,
//                                    4-neighbourhood or 8-neighbourhood of the polygon)
//     SPACE                          layer A within the straight distance dmax of the polygon
//     predicates, WIDTH              nothing
// (Lean: facts_view, sel_view, esel_view.)
//
// Holder.  A polygon P of an occurrence O of a cell is in CONFLICT with the geometry foreign to
// O when a foreign A box has edge contact with P (P is then only a part of a root polygon), or
// lies within the SPACE halo of P, or a foreign B box touches P at the operator's level (the
// view of P is then not the cell's own).  A polygon in conflict is PROMOTED into the parent,
// where it joins the parent's own boxes and the polygons promoted out of its siblings; nothing
// else moves.  A polygon without conflict is HELD by its cell: it is a polygon of the root, and
// its view lies inside the cell's own subtree (Lean: held_exact).  So every root polygon is held
// by exactly one cell occurrence, at the lowest level where it is complete, and is evaluated
// there against a view gathered read-only from that cell's subtree (Lean: sel_cover).
//
// Variants.  An occurrence keeps its cell minus the promoted polygons: a VARIANT.  A variant is
// (cell, removed polygons of the cell, child-element overrides), which is a function of the set
// of promoted polygons alone (Lean: plan_delta), so two occurrences with different foreign
// geometry but the same conflict pattern share one variant.  The result of a held polygon does
// not depend on the variant (its view is context free), so every polygon is evaluated ONCE per
// cell, never once per placement or per variant.
//
// Output.  A cell with one live variant is one result cell.  A cell with several is a shared
// CORE (the polygons no variant promotes, and the child placements no variant overrides) plus
// one small cell per variant that references the core.
//
// Cost.  Each placement element is classified once per cell (not once per flat instance): the
// foreign geometry inside its window is gathered through per-cell R-trees and matched against
// the child's held polygons, top down, only where the two meet.  Conflicts are additive in the
// foreign geometry (Lean contact_union), so it is matched in bounded pieces and never held whole.
#include "hier_topo.hpp"
#include "hier_prune.hpp"
#include "hier_flat.hpp"
#include "region_split.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <unordered_map>

namespace hb {
using namespace detail;
namespace {

const Box kNone{ 1, 1, 0, 0 };
const Box kAll{ INT64_MIN / 8, INT64_MIN / 8, INT64_MAX / 8, INT64_MAX / 8 };

int n_threads() { return engine_threads(); }
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

thread_local uint64_t tl_gathers = 0, tl_view = 0;

// ---------------------------------------------------------------------------- static R-tree
// Sort-tile-recursive packing over a fixed box array; closed-box queries; no mutable state, so
// concurrent queries are safe.  Unlike a uniform grid it stays logarithmic for long wires.
// The boxes are packed by SIZE CLASS, one tree per class: one tree over everything puts a power
// rail and the contacts around its centre into the same leaf, whose hull is then as long as the
// rail, and a layer with a few thousand rails made every query visit hundreds of leaves (measured
// on routing metal: 14 us per query with 2 hits).  Inside a class the tiles have the
// proportions of its average box, which minimises the leaves a query meets.
struct RT {
    static constexpr uint32_t F = 16;
    struct Group { size_t b = 0, e = 0; std::vector<std::vector<Box>> lv; };   // perm[b, e)
    const std::vector<Box>* it = nullptr;
    std::vector<uint32_t> perm;           // item indices in leaf order, group after group
    std::vector<Group> gs;                // lv[0][g]: hull of perm[b + g*F ..]; lv[k+1][g]: hull of lv[k][g*F ..]
    // strict: index only boxes with positive area; otherwise every box with x1 <= x2, y1 <= y2
    void build(const std::vector<Box>& v, bool strict) {
        it = &v; perm.clear(); gs.clear();
        for (uint32_t i = 0; i < v.size(); ++i)
            if (strict ? okb(v[i]) : (v[i].x1 <= v[i].x2 && v[i].y1 <= v[i].y2)) perm.push_back(i);
        const size_t n = perm.size();
        if (n <= F) return;
        if (n <= 256) { gs.push_back(Group()); gs[0].e = n; pack(gs[0]); return; }
        // size classes: width and height against the median of a fixed sample
        std::vector<int64_t> sw, sh;
        for (size_t k = 0, st = std::max<size_t>(1, n / 1024); k < n; k += st) { const Box& b = v[perm[k]]; sw.push_back(b.x2 - b.x1); sh.push_back(b.y2 - b.y1); }
        std::nth_element(sw.begin(), sw.begin() + sw.size() / 2, sw.end()); std::nth_element(sh.begin(), sh.begin() + sh.size() / 2, sh.end());
        const int64_t mw = std::max<int64_t>(1, sw[sw.size() / 2]), mh = std::max<int64_t>(1, sh[sh.size() / 2]);
        auto lvl = [](int64_t d, int64_t m) { return d / 8 <= m ? 0 : d / 64 <= m ? 1 : 2; };
        std::vector<uint8_t> cls(n);
        size_t cnt[10] = {};
        for (size_t k = 0; k < n; ++k) {
            const Box& b = v[perm[k]];
            cls[k] = (uint8_t)(3 * lvl(b.x2 - b.x1, mw) + lvl(b.y2 - b.y1, mh)); ++cnt[cls[k] + 1];
        }
        for (int c = 0; c < 9; ++c) cnt[c + 1] += cnt[c];
        for (int c = 0; c < 9; ++c) if (cnt[c + 1] > cnt[c]) { gs.push_back(Group()); gs.back().b = cnt[c]; gs.back().e = cnt[c + 1]; }
        if (gs.size() > 1) {
            std::vector<uint32_t> q(n);
            for (size_t k = 0; k < n; ++k) q[cnt[cls[k]]++] = perm[k];
            perm.swap(q);
        }
        for (Group& g : gs) pack(g);
    }
    void pack(Group& g) {
        const std::vector<Box>& v = *it;
        const size_t n = g.e - g.b;
        if (n <= F) return;                    // scanned
        uint32_t* const pm = perm.data() + g.b;
        double w = 0, h = 0; Box ext = v[pm[0]];
        for (size_t i = 0; i < n; ++i) { const Box& b = v[pm[i]]; w += (double)(b.x2 - b.x1); h += (double)(b.y2 - b.y1); ext = hull(ext, b); }
        const size_t nleaf = (n + F - 1) / F;
        // tiles across and up in the ratio of the extents counted in average boxes
        const double rx = (double)(ext.x2 - ext.x1) / (w / (double)n + 1) + 1, ry = (double)(ext.y2 - ext.y1) / (h / (double)n + 1) + 1;
        const size_t ns = (size_t)std::max(1.0, std::min((double)nleaf, std::ceil(std::sqrt((double)nleaf * rx / ry))));
        const size_t slab = (nleaf + ns - 1) / ns * F;
        // Keys are sorted, not indices: a sort through the box array missed the cache at every
        // comparison.  Ties are broken by index: the tree, and with it every query order, is
        // deterministic.
        typedef std::pair<int64_t, uint32_t> KI;
        std::vector<KI> key(n);
        const bool par = n >= (1u << 16) && !in_worker();
        const size_t nslab = (n + slab - 1) / slab;
        auto lt = [](const KI& p, const KI& q) { return p < q; };
        if (nslab > 1) {
            par_for(n, par, 1u << 15, [&](size_t i) { const Box& b = v[pm[i]]; key[i] = { b.x1 + b.x2, pm[i] }; });
            par_sort(key.begin(), key.end(), lt);
            par_for(n, par, 1u << 15, [&](size_t i) { pm[i] = key[i].second; });
        }
        par_for(n, par, 1u << 15, [&](size_t i) { const Box& b = v[pm[i]]; key[i] = { b.y1 + b.y2, pm[i] }; });
        if (nslab == 1) par_sort(key.begin(), key.end(), lt);
        else par_for(nslab, par, 1, [&](size_t i) { std::sort(key.begin() + (long)(i * slab), key.begin() + (long)std::min(n, (i + 1) * slab), lt); });
        par_for(n, par, 1u << 15, [&](size_t i) { pm[i] = key[i].second; });
        std::vector<Box> cur(nleaf);
        par_for(nleaf, par, 1u << 12, [&](size_t gi) {
            Box hb = v[pm[gi * F]];
            for (size_t j = gi * F + 1; j < std::min(n, (gi + 1) * F); ++j) hb = hull(hb, v[pm[j]]);
            cur[gi] = hb;
        });
        g.lv.push_back(std::move(cur));
        while (g.lv.back().size() > F) {
            const std::vector<Box>& lo = g.lv.back();
            std::vector<Box> up((lo.size() + F - 1) / F);
            for (size_t gi = 0; gi < up.size(); ++gi) {
                Box hb = lo[gi * F];
                for (size_t j = gi * F + 1; j < std::min(lo.size(), (gi + 1) * F); ++j) hb = hull(hb, lo[j]);
                up[gi] = hb;
            }
            g.lv.push_back(std::move(up));
        }
    }
    bool empty() const { return perm.empty(); }
    template <class Fn> void query(const Box& w, Fn&& f) const {
        if (perm.empty()) return;
        const std::vector<Box>& v = *it;
        if (gs.empty()) { for (uint32_t i : perm) if (covl(v[i], w)) f(i); return; }
        struct S { uint32_t l, i; };
        for (const Group& g : gs) {
            const uint32_t* const pm = perm.data() + g.b; const size_t n = g.e - g.b;
            if (g.lv.empty()) { for (size_t j = 0; j < n; ++j) if (covl(v[pm[j]], w)) f(pm[j]); continue; }
            S st[(8 + 2) * F]; int sp = 0;
            const uint32_t top = (uint32_t)g.lv.size() - 1;
            for (uint32_t i = 0; i < g.lv[top].size(); ++i) if (covl(g.lv[top][i], w)) st[sp++] = S{ top, i };
            while (sp > 0) {
                const S s = st[--sp];
                if (s.l == 0) {
                    const size_t e = std::min(n, (size_t)(s.i + 1) * F);
                    for (size_t j = (size_t)s.i * F; j < e; ++j) if (covl(v[pm[j]], w)) f(pm[j]);
                } else {
                    const std::vector<Box>& lo = g.lv[s.l - 1];
                    const size_t e = std::min(lo.size(), (size_t)(s.i + 1) * F);
                    for (size_t j = (size_t)s.i * F; j < e; ++j) if (covl(lo[j], w)) st[sp++] = S{ s.l - 1, (uint32_t)j };
                }
            }
        }
    }
};

struct ParUF {
    std::vector<uint32_t> p;
    explicit ParUF(size_t n) : p(n) {
        par_for(n, n >= (1u << 16), 1u << 15, [&](size_t i) { p[i] = (uint32_t)i; });
    }
    std::atomic<uint32_t>& at(uint32_t i) { return *reinterpret_cast<std::atomic<uint32_t>*>(&p[i]); }
    uint32_t f(uint32_t x) {
        for (;;) {
            uint32_t q = at(x).load(std::memory_order_relaxed);
            if (q == x) return x;
            const uint32_t r = at(q).load(std::memory_order_relaxed);
            if (r != q) at(x).compare_exchange_weak(q, r, std::memory_order_relaxed);
            x = r;
        }
    }
    void u(uint32_t a, uint32_t b) {
        for (;;) {
            a = f(a); b = f(b);
            if (a == b) return;
            if (a < b) std::swap(a, b);
            uint32_t expected = a;
            if (at(a).compare_exchange_strong(expected, b, std::memory_order_relaxed)) return;
        }
    }
};

// Closed 1-D interval overlap: all integer k in [lo, hi] such that [a1 + k*step, a2 + k*step]
// intersects [b1, b2] (closed). Uses __int128 to avoid overflow near kAll.
static bool range1d_closed(int64_t a1, int64_t a2, int64_t step, int64_t b1, int64_t b2,
                           int64_t lo, int64_t hi, int64_t& k0, int64_t& k1) {
    if (lo > hi) return false;
    if (step == 0) {
        if (a1 <= b2 && a2 >= b1) { k0 = lo; k1 = hi; return true; }
        return false;
    }
    auto floor_div = [](__int128 num, __int128 den) -> __int128 {
        __int128 q = num / den, r = num % den;
        if (r != 0 && (num < 0)) --q;
        return q;
    };
    auto ceil_div = [](__int128 num, __int128 den) -> __int128 {
        __int128 q = num / den, r = num % den;
        if (r != 0 && (num > 0)) ++q;
        return q;
    };
    __int128 lnum, rnum, s;
    if (step > 0) {
        lnum = (__int128)b1 - (__int128)a2;
        rnum = (__int128)b2 - (__int128)a1;
        s = (__int128)step;
    } else {
        lnum = (__int128)a1 - (__int128)b2;
        rnum = (__int128)a2 - (__int128)b1;
        s = -(__int128)step;
    }
    __int128 c0 = ceil_div(lnum, s);
    __int128 c1 = floor_div(rnum, s);
    if (c0 < (__int128)lo) c0 = lo;
    if (c1 > (__int128)hi) c1 = hi;
    if (c0 > c1) return false;
    k0 = (int64_t)c0; k1 = (int64_t)c1;
    return true;
}

// Separable orthogonal array check: 1 if ux along x & vy along y (uy==0, vx==0),
// 2 if uy along y & vx along x (ux==0, vy==0), 0 otherwise.
static int array_sep(const Place& p) {
    if (p.t.m != 1) return 0;
    if (p.cols <= 1 && p.rows <= 1) return 0;
    const bool u_x = (p.cols <= 1) || (p.uy == 0 && p.ux != 0);
    const bool v_y = (p.rows <= 1) || (p.vx == 0 && p.vy != 0);
    if (u_x && v_y) return 1;
    const bool u_y = (p.cols <= 1) || (p.ux == 0 && p.uy != 0);
    const bool v_x = (p.rows <= 1) || (p.vy == 0 && p.vx != 0);
    if (u_y && v_x) return 2;
    return 0;
}

// Compact exact variant map for a collapsed regular array placement (lattice orbit equivalence):
// unhit elements with identical boundary-clamped intra-array neighbor presence share one variant.
struct ArrPlan {
    uint32_t pi = 0;
    int64_t cols = 1, rows = 1;
    int64_t mk = 0, mr = 0;
    int32_t interior_var = -1;
    struct Seg { int64_t lo, hi; };
    struct OrbitInfo {
        uint64_t key = 0;
        int64_t k0 = 0, k1 = 0, r0 = 0, r1 = 0;
        uint64_t non_ext = 0;
        int32_t var = -1;
    };
    std::vector<OrbitInfo> orbits;                       // sorted by key; small (<= 64)
    std::vector<std::pair<uint64_t, int32_t>> ext_vars;  // sorted by local l = r*cols + k

    uint64_t pack_orbit(int64_t k, int64_t r) const {
        const uint64_t kl = (uint64_t)std::min(k, mk);
        const uint64_t kr = (uint64_t)std::min(cols - 1 - k, mk);
        const uint64_t rl = (uint64_t)std::min(r, mr);
        const uint64_t rr = (uint64_t)std::min(rows - 1 - r, mr);
        return (kl << 48) | (kr << 32) | (rl << 16) | rr;
    }
    int32_t orbit_var(int64_t k, int64_t r) const {
        if (k >= mk && k < cols - mk && r >= mr && r < rows - mr) return interior_var;
        const uint64_t key = pack_orbit(k, r);
        auto it = std::lower_bound(orbits.begin(), orbits.end(), key,
                                   [](const OrbitInfo& a, uint64_t b) { return a.key < b; });
        return (it != orbits.end() && it->key == key) ? it->var : interior_var;
    }
    int32_t lookup(uint64_t l) const {
        auto it = std::lower_bound(ext_vars.begin(), ext_vars.end(), l,
                                   [](const std::pair<uint64_t, int32_t>& a, uint64_t b) { return a.first < b; });
        if (it != ext_vars.end() && it->first == l) return it->second;
        const int64_t r = (int64_t)(l / (uint64_t)cols), k = (int64_t)(l % (uint64_t)cols);
        return orbit_var(k, r);
    }
    size_t bytes() const {
        return sizeof(ArrPlan) + orbits.capacity() * sizeof(OrbitInfo) + ext_vars.capacity() * 16;
    }
};

// ---------------------------------------------------------------------------- plan objects
// What a context removes from a variant: polygons of the variant's own cell, and (recursively)
// from the variants its child elements keep.
struct Desc {
    std::vector<uint32_t> rem;                          // sorted polygon ids of the cell
    std::vector<std::pair<uint64_t, Desc>> sub;         // (element, removal inside it), sorted by element
    bool empty() const { return rem.empty() && sub.empty(); }
};
// A variant of a cell: the cell with nothing promoted, minus `removed`, with the child elements
// in `over` keeping the given variant instead of the one they keep in the cell itself.
struct Var {
    int cell = -1;
    std::vector<uint32_t> removed;                      // sorted
    std::vector<std::pair<uint64_t, int>> over;         // sorted by element
};

struct Res {
    std::vector<Box> region; std::vector<Edge> edges; uint64_t npoly = 0;   // topological
    std::vector<DimOut> dim;                                                // dimensional, per threshold
    int parts = 0;
    bool empty() const {
        if (!region.empty() || !edges.empty()) return false;
        for (auto& d : dim) if (!d.h.empty() || !d.v.empty() || !d.e.empty()) return false;
        return true;
    }
    void add(const Res& o) {
        region.insert(region.end(), o.region.begin(), o.region.end());
        edges.insert(edges.end(), o.edges.begin(), o.edges.end());
        npoly += o.npoly;
        if (dim.size() < o.dim.size()) dim.resize(o.dim.size());
        for (size_t k = 0; k < o.dim.size(); ++k) {
            dim[k].h.insert(dim[k].h.end(), o.dim[k].h.begin(), o.dim[k].h.end());
            dim[k].v.insert(dim[k].v.end(), o.dim[k].v.begin(), o.dim[k].v.end());
            dim[k].e.insert(dim[k].e.end(), o.dim[k].e.begin(), o.dim[k].e.end());
        }
        ++parts;
    }
    // o placed by t (an orthogonal transform without magnification)
    void add_placed(const Res& o, const Xf& t) {
        for (auto& b : o.region) region.push_back(t.apply(b));
        for (auto& e : o.edges) edges.push_back(xf_edge(t, e));
        npoly += o.npoly;
        if (dim.size() < o.dim.size()) dim.resize(o.dim.size());
        for (size_t k = 0; k < o.dim.size(); ++k) {
            DimOut x = dim_xf(t, o.dim[k]);
            dim[k].h.insert(dim[k].h.end(), x.h.begin(), x.h.end());
            dim[k].v.insert(dim[k].v.end(), x.v.begin(), x.v.end());
            dim[k].e.insert(dim[k].e.end(), x.e.begin(), x.e.end());
        }
        parts += 2;
    }
    // several parts: a SPACE run between two polygons is reported by both of their tasks
    void canon() {
        if (parts <= 1) return;
        edges = edges_canon(std::move(edges));
        for (auto& d : dim) { d.h = region_merge(d.h); d.v = region_merge(d.v); d.e = edges_canon(std::move(d.e)); }
    }
};

struct MCell {
    bool hA = false, hB = false; Box fbA{}, fbB{};      // hulls of the flattened subtree
    RT ia, ib, ipa, ipb;                                // local A / B boxes, placement hulls on A / B
    std::vector<Box> phA, phB;                          // hull over all elements of each placement (kNone: empty)
    std::vector<uint64_t> eoff;                         // element index of each placement's element (0, 0)
    double wt = 1;                                      // size of one occurrence (work estimate)
    bool heavy = false;                                 // classify this cell's elements in parallel
    // the plan of the cell with nothing promoted
    std::vector<Box> rb;                                // held boxes: local A and the boxes promoted into the cell
    std::vector<uint32_t> rpoly;                        // polygon of each box
    std::vector<uint32_t> poff, pbox;                   // polygon q = rb[pbox[j]], j in [poff[q], poff[q+1])
    RT irb;
    std::vector<int32_t> evar;                          // variant each dense element keeps (-1: nothing / inlined)
    std::vector<uint64_t> dense_off;                    // offset into evar for each placement (when arr_idx[pi] < 0)
    std::vector<int32_t> arr_idx;                       // index into arrs for collapsed array placement, else -1
    std::vector<ArrPlan> arrs;                          // sparse orbit-collapsed array variant maps
    int base = -1;
    std::vector<int> live;                              // reachable variants
    int32_t base_var(uint32_t pi, uint64_t l) const {
        const int32_t ai = arr_idx[pi];
        return ai >= 0 ? arrs[(size_t)ai].lookup(l) : evar[(size_t)(dense_off[pi] + l)];
    }
    int32_t base_var_at(uint64_t e) const {
        const uint32_t pi = (uint32_t)(std::upper_bound(eoff.begin(), eoff.end(), e) - eoff.begin() - 1);
        return base_var(pi, e - eoff[pi]);
    }
};

struct OCell { std::string name; int src = -1; Res res; std::vector<TopoInst> inst; bool used = false; };

// What planning produced, for one owner layer and one conflict relation.  The plan does not depend
// on the operation: every operation with the same relation on the same Dag has the same plan.
struct PlanKey {
    uint64_t uid = 0; bool swap = false, box = false, useA = true, useB = false; int lvlB = 0; int64_t halo = 0;
    bool same_family(const PlanKey& o) const { return uid == o.uid && swap == o.swap && box == o.box && useA == o.useA && useB == o.useB; }
};
struct Plan {
    std::vector<MCell> mc; std::vector<int> topo, roots; std::vector<Var> vars; TopoStats st;
    size_t bytes() const {
        size_t n = 0;
        auto rt = [&](const RT& t) { n += t.perm.capacity() * 4; for (auto& g : t.gs) for (auto& l : g.lv) n += l.capacity() * sizeof(Box); };
        for (auto& m : mc) {
            rt(m.ia); rt(m.ib); rt(m.ipa); rt(m.ipb); rt(m.irb);
            n += (m.phA.capacity() + m.phB.capacity() + m.rb.capacity()) * sizeof(Box) +
                 (m.eoff.capacity() + m.dense_off.capacity()) * 8 +
                 (m.rpoly.capacity() + m.poff.capacity() + m.pbox.capacity() + m.evar.capacity() + m.arr_idx.capacity()) * 4 + sizeof(MCell);
            for (auto& a : m.arrs) n += a.bytes();
        }
        for (auto& v : vars) n += sizeof(Var) + v.removed.capacity() * 4 + v.over.capacity() * 16;
        return n;
    }
};
// Plans of cached Dags, most recently used last, within HIERBOOL_PLAN_CACHE_MB (default 2048, 0:
// off).  A deck runs width, spacing, area, ... on the same layer one after the other, and planning
// (which polygon is complete in which cell) was most of each of them.
// Reuse is exact for the same relation.  A plan made with a larger SPACE halo also serves a smaller
// one, and a plan that conflicts at corner contact with B one that asks for overlap only:
// promoting a polygon that is not in conflict only evaluates it higher up, where its view is
// a superset (Lean held_exact needs no minimality).  It is taken when it does not hold much more.
struct PlanCache {
    struct Ent { PlanKey k; Plan p; size_t bytes; };
    std::mutex mu; std::vector<Ent> v;
    static size_t limit() { static const size_t l = [] { const char* e = getenv("HIERBOOL_PLAN_CACHE_MB"); return (size_t)std::max(0LL, e ? atoll(e) : 2048LL) << 20; }(); return l; }
    bool take(const PlanKey& k, Plan& out, PlanKey& got, uint64_t local) {
        std::lock_guard<std::mutex> lk(mu);
        size_t best = v.size();
        for (size_t i = 0; i < v.size(); ++i) {
            if (!v[i].k.same_family(k) || v[i].k.halo < k.halo || v[i].k.lvlB < k.lvlB) continue;
            if (v[i].k.halo > k.halo && v[i].k.halo > 2 * k.halo && v[i].p.st.residual_a > 3 * local) continue;
            if (best == v.size() || v[i].k.halo < v[best].k.halo) best = i;
        }
        if (best == v.size()) return false;
        out = std::move(v[best].p); got = v[best].k;
        v.erase(v.begin() + (long)best);
        return true;
    }
    void put(const PlanKey& k, Plan&& p) {
        const size_t b = p.bytes();
        if (b > limit()) return;
        std::lock_guard<std::mutex> lk(mu);
        size_t tot = b; for (auto& e : v) tot += e.bytes;
        while (tot > limit() && !v.empty()) { tot -= v.front().bytes; v.erase(v.begin()); }
        v.push_back(Ent{ k, std::move(p), b });
    }
    void drop(uint64_t uid) {
        std::lock_guard<std::mutex> lk(mu);
        v.erase(std::remove_if(v.begin(), v.end(), [&](const Ent& e) { return uid == 0 || e.k.uid == uid; }), v.end());
    }
};
PlanCache& plan_cache() { static PlanCache c; return c; }

enum Fam { F_POLY, F_EDGE, F_PRED, F_WIDTH, F_SPACE, F_ENCL, F_BOOL };

struct ME {
    const Dag& g;
    int fam = F_POLY, op = 0; TopoParam P; std::vector<int64_t> ds;
    bool useA = true;        // foreign A conflicts (polygon identity); Booleans are pointwise and have none
    bool useB = false;
    bool boxAtoms = false;   // Booleans: the atom is the box, not the polygon
    bool swap = false;       // the roles of the Dag's layers a and b are exchanged
    int bop = -1;            // Booleans: OP_AND / OP_NOT of the owner layer against its B view, OP_OR: owner alone
    int lvlB = 2;            // contact with B the operator reads: 0 area overlap, 1 edge, 2 corner
    int64_t halo = 0;        // SPACE: straight distance at which foreign A conflicts (dmax)
    int64_t vhalo = 0;       // SPACE: reach of the A view (dmax)
    int64_t hA = 1, hB = 1;  // growth of an element's A hull that bounds the foreign A / B to gather
    int64_t hBv = 1;         // growth of a held box that bounds its B view
    bool prof = getenv("HB_MIN_PROF") != nullptr;   // per-cell plan timings on stderr
    int mutate = 0;          // tests only: HB_TOPO_MUTATE bit 1 / 2 drops the A / B conflicts, 4 shrinks the B view
    size_t maxel, chunk = 4096;
    size_t ctx_chunk = 1u << 20;   // foreign boxes matched at a time (HB_MIN_CTX_CHUNK; tests use 1)
    std::vector<MCell> mc; std::vector<int> topo, roots;
    std::vector<Var> vars; std::unordered_map<uint64_t, std::vector<int>> itab;
    TopoStats st; std::atomic<uint64_t> a_gathers{ 0 }, a_view{ 0 };

    const std::vector<Box>& LA(const Cell& C) const { return swap ? C.b : C.a; }
    const std::vector<Box>& LB(const Cell& C) const { return swap ? C.a : C.b; }

    // kind: 0 topological selector / predicate, 1 dimensional check, 2 Boolean pass (op_ = bop)
    ME(const Dag& g_, int kind, int op_, const TopoParam& P_, const std::vector<int64_t>& ds_, size_t maxel_, bool swap_ = false)
        : g(g_), op(op_), P(P_), ds(ds_), swap(swap_), maxel(maxel_) {
        const bool dim = kind == 1;
        if (const char* m = getenv("HB_TOPO_MUTATE")) mutate = atoi(m);
        if (const char* m = getenv("HB_MIN_CTX_CHUNK")) ctx_chunk = (size_t)std::max(1, atoi(m));
        if (kind == 2) {
            // Boolean pass: the owner layer's boxes are the atoms.  op(A, B) is pointwise, so only
            // foreign B over an own A box can change what that box emits; A against A never does.
            fam = F_BOOL; bop = op_; boxAtoms = true; useA = false;
            useB = bop != OP_OR; lvlB = 0;
        } else if (dim) {
            const int64_t dmax = *std::max_element(ds.begin(), ds.end());
            if (op == D_WIDTH) fam = F_WIDTH;
            else if (op == D_SPACE) {
                fam = F_SPACE; halo = vhalo = dmax;
                // tests only: HB_DIM_MUTATE=1 conflict halo dmax-1 (one short of the tight bound), =2 none
                if (const char* m = getenv("HB_DIM_MUTATE")) halo = atoi(m) == 1 ? dmax - 1 : 0;
            } else { fam = F_ENCL; useB = true; lvlB = 0; }
        } else if (topo_is_pred(op)) fam = F_PRED;
        else if (topo_is_edge(op)) { fam = F_EDGE; useB = true; lvlB = 1; }
        else {
            fam = F_POLY; useB = true;
            switch (op & ~1) {
            case 30: case 32: case 38: case 48: lvlB = 0; break;           // ov, inside
            case 36: case 42: case 44: case 46: case 50: lvlB = 1; break;  // edge, equal, contains, overlaps
            default: lvlB = 2; break;                                      // touch: OUTSIDE, DISJOINT, MEET
            }
        }
        hA = std::max<int64_t>(1, vhalo);
        hB = lvlB == 0 ? 0 : 1;
        hBv = (mutate & 4) ? 0 : hB;
    }

    // ------------------------------------------------------------------ conflict relations
    // own held box b against a foreign A box x
    bool relA(const Box& b, const Box& x) const {
        int64_t dx, dy; cdims(b, x, dx, dy);
        if (dx >= 0 && dy >= 0 && (dx > 0 || dy > 0)) return true;                 // edge contact or overlap
        return halo > 0 && ((dy > 0 && dx > -halo) || (dx > 0 && dy > -halo));    // straight gap < halo
    }
    // own held box b against a foreign B box x
    bool relB(const Box& b, const Box& x) const {
        int64_t dx, dy; cdims(b, x, dx, dy);
        if (lvlB == 0) return dx > 0 && dy > 0;
        if (lvlB == 1) return dx >= 0 && dy >= 0 && (dx > 0 || dy > 0);
        return dx >= 0 && dy >= 0;
    }

    // EFFECTIVE B conflict (Lean ConfB / view_iff): the foreign B box x lies next to the held box
    // b at the operator's level, and some of that part of x is not already B of the holder's own
    // cell.  Foreign B that the cell's own B shadows leaves the view unchanged, so it promotes
    // nothing (a well drawn again by the parent over a cell that has its own).
    bool effB(int cell, const Box& b, const Box& x) const {
        if (!relB(b, x)) return false;
        if (!mc[cell].hB) return true;
        Box n[2]; int nn = 0;
        if (lvlB == 0) n[nn++] = b;
        else if (lvlB == 1) { n[nn++] = Box{ b.x1 - 1, b.y1, b.x2 + 1, b.y2 }; n[nn++] = Box{ b.x1, b.y1 - 1, b.x2, b.y2 + 1 }; }
        else n[nn++] = grow(b, 1);
        std::vector<Box> own, one(1);
        for (int k = 0; k < nn; ++k) {
            const Box r = isect(n[k], x);
            if (!okb(r)) continue;
            own.clear();
            gather(cell, Xf{}, 1, r, own);
            if (own.empty()) return true;
            if (own.size() == 1 && own[0].x1 == r.x1 && own[0].y1 == r.y1 && own[0].x2 == r.x2 && own[0].y2 == r.y2) continue;
            one[0] = r;
            if (!region_op(one, own, OP_NOT).empty()) return true;
        }
        return false;
    }

    // ------------------------------------------------------------------ parallel loop
    void flush_tls() { a_gathers += tl_gathers; a_view += tl_view; tl_gathers = tl_view = 0; }
    template <class Fn> void pfor(size_t n, bool par, size_t grain, Fn&& f) {
        const int nt = n_threads();
        if (!par || nt <= 1 || n < 2 || in_worker()) { for (size_t j = 0; j < n; ++j) f(j); flush_tls(); return; }
        if (grain == 0) grain = std::max<size_t>(1, n / ((size_t)nt * 16));
        const int helpers = (int)std::min<size_t>((size_t)(nt - 1), (n + grain - 1) / grain - 1);
        if (helpers <= 0) { for (size_t j = 0; j < n; ++j) f(j); flush_tls(); return; }
        std::atomic<size_t> next(0); std::exception_ptr ep; std::mutex emu;
        auto work = [&] {
            WorkerScope ws;
            try {
                for (;;) { size_t j0 = next.fetch_add(grain); if (j0 >= n) break; for (size_t j = j0; j < std::min(n, j0 + grain); ++j) f(j); }
            } catch (...) { std::lock_guard<std::mutex> lk(emu); if (!ep) ep = std::current_exception(); next = n; }
            flush_tls();
        };
        Pool::get().run(helpers, [](void* w) { (*(decltype(work)*)w)(); }, &work);
        if (ep) std::rethrow_exception(ep);
    }

    // ------------------------------------------------------------------ static data
    void order() {
        roots = g.roots;
        const size_t n = g.cells.size();
        if (roots.empty()) {
            std::vector<char> ref(n, 0);
            for (auto& c : g.cells) for (auto& p : c.pl) if (p.child >= 0 && (size_t)p.child < n) ref[p.child] = 1;
            for (size_t i = 0; i < n; ++i) if (!ref[i]) roots.push_back((int)i);
        }
        std::vector<char> s(n, 0);
        std::function<void(int)> dfs = [&](int c) {
            if (s[c] == 2) return;
            if (s[c] == 1) throw std::runtime_error("cycle in cell DAG at " + g.cells[c].name);
            s[c] = 1;
            for (auto& p : g.cells[c].pl) {
                if (p.child < 0 || (size_t)p.child >= n) throw std::runtime_error("placement of an undefined cell in " + g.cells[c].name);
                if (p.cols < 1 || p.rows < 1) throw std::runtime_error("empty array placement in " + g.cells[c].name);
                dfs(p.child);
            }
            s[c] = 2; topo.push_back(c);
        };
        for (int r : roots) dfs(r);
    }
    void statics() {
        mc.resize(g.cells.size());
        const bool allow_orbit = !getenv("HB_MIN_NO_ORBIT");
        uint64_t nel = 0, nel_budget = 0;
        for (int c : topo) {
            const Cell& C = g.cells[c]; MCell& M = mc[c];
            for (auto& b : LA(C)) if (okb(b)) { M.fbA = M.hA ? hull(M.fbA, b) : b; M.hA = true; }
            if (useB) for (auto& b : LB(C)) if (okb(b)) { M.fbB = M.hB ? hull(M.fbB, b) : b; M.hB = true; }
            M.phA.assign(C.pl.size(), kNone); M.phB.assign(C.pl.size(), kNone);
            M.eoff.assign(C.pl.size() + 1, 0);
            double wt = (double)(C.a.size() + C.b.size()) + 1, cw = 0;
            uint64_t c_budget = 0;
            for (size_t pi = 0; pi < C.pl.size(); ++pi) {
                const Place& p = C.pl[pi]; const MCell& D = mc[p.child];
                for (int L = 0; L < (useB ? 2 : 1); ++L) {
                    if (!(L ? D.hB : D.hA)) continue;
                    const Box e0 = p.t.apply(L ? D.fbB : D.fbA);
                    Box t = e0;
                    const int64_t cx[2] = { 0, p.cols - 1 }, rx[2] = { 0, p.rows - 1 };
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {       // Lean array_corners
                        const int64_t dx = cx[i] * p.ux + rx[j] * p.vx, dy = cx[i] * p.uy + rx[j] * p.vy;
                        t = hull(t, Box{ e0.x1 + dx, e0.y1 + dy, e0.x2 + dx, e0.y2 + dy });
                    }
                    (L ? M.phB : M.phA)[pi] = t;
                    Box& f = L ? M.fbB : M.fbA; bool& h = L ? M.hB : M.hA;
                    f = h ? hull(f, t) : t; h = true;
                }
                const uint64_t ne = D.hA ? (uint64_t)p.cols * (uint64_t)p.rows : 0;
                M.eoff[pi + 1] = M.eoff[pi] + ne;
                wt += 1; cw += (double)ne * std::min(D.wt, 1e7);
                const bool orbit_cand = allow_orbit && ne >= 64 && array_sep(p) != 0;
                c_budget += orbit_cand ? 1 : ne;
            }
            M.wt = wt + std::min(cw, 1e12);
            M.heavy = M.eoff.back() >= 256 || cw >= 20000;
            nel += M.eoff.back();
            nel_budget += c_budget;
            if (nel_budget > maxel) throw std::runtime_error("element budget exceeded");
        }
        st.elements = nel;
        // indices: the four trees of a cell are independent, and so are the cells
        std::vector<int> big, small;
        for (int c : topo) (g.cells[c].a.size() + g.cells[c].b.size() + g.cells[c].pl.size() > 20000 ? big : small).push_back(c);
        auto build = [&](int c, int k) {
            MCell& M = mc[c]; const Cell& C = g.cells[c];
            if (k == 0) M.ia.build(LA(C), true); else if (k == 1) { if (useB) M.ib.build(LB(C), true); }
            else if (k == 2) M.ipa.build(M.phA, false); else if (useB) M.ipb.build(M.phB, false);
        };
        for (int c : big) for (int k = 0; k < 4; ++k) build(c, k);      // each in threads itself
        pfor(small.size(), small.size() > 2000, 0, [&](size_t j) { for (int k = 0; k < 4; ++k) build(small[j], k); });
    }

    // ------------------------------------------------------------------ geometry access
    // layer L of the flattened subtree of c, placed by T, inside the half-open window W; clipped to W
    // sink: when given, it is called whenever out holds ctx_chunk boxes, and must empty it (the
    // foreign geometry of an element is matched in bounded pieces: conflicts are additive)
    typedef std::function<void()> Sink;
    void gather(int c, const Xf& T, int L, const Box& W, std::vector<Box>& out, const Sink* sink = nullptr) const {
        const MCell& M = mc[c];
        if (!(L ? M.hB : M.hA)) return;
        if (!ovl(T.apply(L ? M.fbB : M.fbA), W)) return;
        ++tl_gathers;
        const Cell& C = g.cells[c];
        const std::vector<Box>& loc = L ? LB(C) : LA(C);
        const Box wc = inv_window(T, W);
        (L ? M.ib : M.ia).query(wc, [&](uint32_t i) {
            const Box t = isect(T.apply(loc[i]), W);
            if (okb(t)) { out.push_back(t); if (sink && out.size() >= ctx_chunk) (*sink)(); }
        });
        (L ? M.ipb : M.ipa).query(wc, [&](uint32_t pi) {
            const Place& p = C.pl[pi]; const MCell& D = mc[p.child];
            elems_in(p, p.t.apply(L ? D.fbB : D.fbA), wc, [&](int64_t k, int64_t r) {
                gather(p.child, T.compose(elem_xf(p, k, r)), L, W, out, sink);
            });
        });
    }
    // layer L foreign to element (pi; k, r) of cell c, inside W (coordinates of c)
    void foreign(int c, uint32_t pi, int64_t k, int64_t r, int L, const Box& W, std::vector<Box>& out, const Sink& sink) const {
        const MCell& M = mc[c]; const Cell& C = g.cells[c];
        const std::vector<Box>& loc = L ? LB(C) : LA(C);
        (L ? M.ib : M.ia).query(W, [&](uint32_t i) {
            const Box t = isect(loc[i], W);
            if (okb(t)) { out.push_back(t); if (out.size() >= ctx_chunk) sink(); }
        });
        (L ? M.ipb : M.ipa).query(W, [&](uint32_t pj) {
            const Place& q = C.pl[pj]; const MCell& D = mc[q.child];
            elems_in(q, q.t.apply(L ? D.fbB : D.fbA), W, [&](int64_t k2, int64_t r2) {
                if (pj == pi && k2 == k && r2 == r) return;
                gather(q.child, elem_xf(q, k2, r2), L, W, out, &sink);
            });
        });
    }
    void decode(const MCell& M, const Cell& C, uint64_t e, uint32_t& pi, int64_t& k, int64_t& r) const {
        pi = (uint32_t)(std::upper_bound(M.eoff.begin(), M.eoff.end(), e) - M.eoff.begin() - 1);
        const uint64_t l = e - M.eoff[pi];
        const int64_t cols = C.pl[pi].cols;
        r = (int64_t)(l / (uint64_t)cols); k = (int64_t)(l % (uint64_t)cols);
    }
    int child_var(const Var& w, const MCell& M, uint64_t e) const {
        auto it = std::lower_bound(w.over.begin(), w.over.end(), e, [](const std::pair<uint64_t, int>& a, uint64_t b) { return a.first < b; });
        if (it != w.over.end() && it->first == e) return it->second;
        return M.base_var_at(e);
    }

    // ------------------------------------------------------------------ conflicts of a variant
    // The held polygons of variant wv (deep) in conflict with the context (cA, cB; coordinates of
    // the variant's cell).  d receives what to remove.  Read-only on the plan, so elements are
    // classified in parallel.
    void hit(int wv, const std::vector<Box>& cA, const std::vector<Box>& cB, Desc& d) const {
        const Var& w = vars[wv]; const MCell& M = mc[w.cell]; const Cell& C = g.cells[w.cell];
        if (!M.rb.empty()) {
            std::vector<uint32_t> rem;
            for (auto& x : cA) M.irb.query(grow(x, halo), [&](uint32_t i) { if (relA(M.rb[i], x)) rem.push_back(M.rpoly[i]); });
            const size_t na = rem.size();
            for (auto& x : cB) M.irb.query(x, [&](uint32_t i) {
                const uint32_t q = M.rpoly[i];
                if (rem.size() > na && rem.back() == q) return;        // this polygon is already out
                if (effB(w.cell, M.rb[i], x)) rem.push_back(q);
            });
            if (!rem.empty()) {
                std::sort(rem.begin(), rem.end()); rem.erase(std::unique(rem.begin(), rem.end()), rem.end());
                std::set_difference(rem.begin(), rem.end(), w.removed.begin(), w.removed.end(), std::back_inserter(d.rem));
            }
        }
        if (M.eoff.back() == 0) return;
        // child elements whose window a context box meets
        auto descend = [&](uint64_t e, const std::vector<Box>& sA, const std::vector<Box>& sB) {
            uint32_t pi; int64_t k, r; decode(M, C, e, pi, k, r);
            const Place& p = C.pl[pi];
            const Xf Ti = elem_xf(p, k, r).inverse();
            std::vector<Box> a2, b2; a2.reserve(sA.size()); b2.reserve(sB.size());
            for (auto& x : sA) a2.push_back(Ti.apply(x));
            for (auto& x : sB) b2.push_back(Ti.apply(x));
            Desc sd;
            hit(child_var(w, M, e), a2, b2, sd);
            if (!sd.empty()) d.sub.push_back({ e, std::move(sd) });
        };
        auto win = [&](uint64_t e, Box& WA, Box& WB) -> bool {       // false: the element keeps nothing
            if (child_var(w, M, e) < 0) return false;
            uint32_t pi; int64_t k, r; decode(M, C, e, pi, k, r);
            const Place& p = C.pl[pi];
            const Box fa = elem_xf(p, k, r).apply(mc[p.child].fbA);
            WA = grow(fa, hA); WB = grow(fa, hB);
            return true;
        };
        std::vector<Box> sA, sB;
        if (cA.size() + cB.size() <= 64) {
            // few context boxes: (element, box) pairs
            std::vector<std::pair<uint64_t, uint32_t>> hits;   // box index; B boxes offset by cA.size()
            for (int L = 0; L < 2; ++L) {
                const std::vector<Box>& cx = L ? cB : cA;
                for (uint32_t i = 0; i < cx.size(); ++i) {
                    const Box wq = grow(cx[i], L ? hB : hA);
                    M.ipa.query(wq, [&](uint32_t pi) {
                        const Place& p = C.pl[pi];
                        elems_in(p, p.t.apply(mc[p.child].fbA), wq, [&](int64_t k, int64_t r) {
                            hits.push_back({ M.eoff[pi] + (uint64_t)r * (uint64_t)p.cols + (uint64_t)k, (uint32_t)(L ? cA.size() + i : i) });
                        });
                    });
                }
            }
            std::sort(hits.begin(), hits.end());
            for (size_t i = 0; i < hits.size();) {
                const uint64_t e = hits[i].first; size_t j = i;
                while (j < hits.size() && hits[j].first == e) ++j;
                Box WA, WB;
                if (win(e, WA, WB)) {
                    sA.clear(); sB.clear();
                    for (size_t t = i; t < j; ++t) {
                        const uint32_t bi = hits[t].second;
                        if (bi < cA.size()) { const Box x = isect(cA[bi], WA); if (okb(x)) sA.push_back(x); }
                        else { const Box x = isect(cB[bi - cA.size()], WB); if (okb(x)) sB.push_back(x); }
                    }
                    if (!sA.empty() || !sB.empty()) descend(e, sA, sB);
                }
                i = j;
            }
        } else {
            // many context boxes: index them, and visit the elements under their hull once each
            RT ta, tb; ta.build(cA, true); tb.build(cB, true);
            Box hc{}; bool any = false;
            for (auto& x : cA) { hc = any ? hull(hc, x) : x; any = true; }
            for (auto& x : cB) { hc = any ? hull(hc, x) : x; any = true; }
            const Box wq = grow(hc, hA);
            std::vector<uint64_t> els;
            M.ipa.query(wq, [&](uint32_t pi) {
                const Place& p = C.pl[pi];
                elems_in(p, p.t.apply(mc[p.child].fbA), wq, [&](int64_t k, int64_t r) {
                    els.push_back(M.eoff[pi] + (uint64_t)r * (uint64_t)p.cols + (uint64_t)k);
                });
            });
            std::sort(els.begin(), els.end());
            for (uint64_t e : els) {
                Box WA, WB;
                if (!win(e, WA, WB)) continue;
                sA.clear(); sB.clear();
                ta.query(WA, [&](uint32_t i) { const Box x = isect(cA[i], WA); if (okb(x)) sA.push_back(x); });
                tb.query(WB, [&](uint32_t i) { const Box x = isect(cB[i], WB); if (okb(x)) sB.push_back(x); });
                if (!sA.empty() || !sB.empty()) descend(e, sA, sB);
            }
        }
    }

    // ------------------------------------------------------------------ variants (hash-consed)
    static uint64_t mix(uint64_t z) { z += 0x9e3779b97f4a7c15ull; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
    int intern_var(Var&& nv) {
        uint64_t h = mix((uint64_t)nv.cell + 0x51ull);
        for (uint32_t q : nv.removed) h = mix(h ^ q);
        for (auto& kv : nv.over) { h = mix(h ^ kv.first); h = mix(h ^ (uint64_t)(uint32_t)kv.second); }
        std::vector<int>& bucket = itab[h];
        for (int v : bucket) if (vars[v].cell == nv.cell && vars[v].removed == nv.removed && vars[v].over == nv.over) return v;
        const int id = (int)vars.size();
        vars.push_back(std::move(nv)); bucket.push_back(id);
        return id;
    }
    // variant wv minus d
    int apply_desc(int wv, const Desc& d) {
        if (d.empty()) return wv;
        Var nv; nv.cell = vars[wv].cell;
        const MCell& M = mc[nv.cell];
        std::set_union(vars[wv].removed.begin(), vars[wv].removed.end(), d.rem.begin(), d.rem.end(), std::back_inserter(nv.removed));
        std::vector<std::pair<uint64_t, int>> ch; ch.reserve(d.sub.size());
        for (auto& s : d.sub) { const int cur = child_var(vars[wv], M, s.first); ch.push_back({ s.first, apply_desc(cur, s.second) }); }
        const std::vector<std::pair<uint64_t, int>>& ov = vars[wv].over;   // vars may have grown: re-read
        size_t i = 0, j = 0;
        while (i < ov.size() || j < ch.size()) {
            if (j == ch.size() || (i < ov.size() && ov[i].first < ch[j].first)) nv.over.push_back(ov[i++]);
            else { if (i < ov.size() && ov[i].first == ch[j].first) ++i; nv.over.push_back(ch[j++]); }
        }
        return intern_var(std::move(nv));
    }

    // ------------------------------------------------------------------ the plan of one cell
    struct Slot { Desc d; std::vector<Box> up; bool inl = false; };
    static uint64_t count_rem(const Desc& d) { uint64_t n = d.rem.size(); for (auto& s : d.sub) n += count_rem(s.second); return n; }
    // a := a u b (removals found against different pieces of the foreign geometry; Lean contact_union)
    static void merge_desc(Desc& a, Desc&& b) {
        if (b.empty()) return;
        if (a.empty()) { a = std::move(b); return; }
        std::vector<uint32_t> r; r.reserve(a.rem.size() + b.rem.size());
        std::set_union(a.rem.begin(), a.rem.end(), b.rem.begin(), b.rem.end(), std::back_inserter(r));
        a.rem.swap(r);
        std::vector<std::pair<uint64_t, Desc>> sub; sub.reserve(a.sub.size() + b.sub.size());
        size_t i = 0, j = 0;
        while (i < a.sub.size() || j < b.sub.size()) {
            if (j == b.sub.size() || (i < a.sub.size() && a.sub[i].first < b.sub[j].first)) sub.push_back(std::move(a.sub[i++]));
            else if (i == a.sub.size() || b.sub[j].first < a.sub[i].first) sub.push_back(std::move(b.sub[j++]));
            else { merge_desc(a.sub[i].second, std::move(b.sub[j].second)); sub.push_back(std::move(a.sub[i])); ++i; ++j; }
        }
        a.sub.swap(sub);
    }
    // the boxes d removes from variant wv, placed by T
    void collect_up(int wv, const Desc& d, const Xf& T, std::vector<Box>& up) const {
        const Var& w = vars[wv]; const MCell& M = mc[w.cell]; const Cell& C = g.cells[w.cell];
        for (uint32_t q : d.rem) for (uint32_t i = M.poff[q]; i < M.poff[q + 1]; ++i) up.push_back(T.apply(M.rb[M.pbox[i]]));
        for (auto& s : d.sub) {
            uint32_t pi; int64_t k, r; decode(M, C, s.first, pi, k, r);
            collect_up(child_var(w, M, s.first), s.second, T.compose(elem_xf(C.pl[pi], k, r)), up);
        }
    }
    void classify(int c, uint64_t e, Slot& s) const {
        const MCell& M = mc[c]; const Cell& C = g.cells[c];
        uint32_t pi; int64_t k, r; decode(M, C, e, pi, k, r);
        const Place& p = C.pl[pi]; const int d = p.child;
        const Xf Te = elem_xf(p, k, r);
        if (Te.m != 1) { s.inl = true; gather(d, Te, 0, kAll, s.up); return; }   // magnified: promoted whole
        const Box fa = Te.apply(mc[d].fbA);
        const Xf Ti = Te.inverse();
        std::vector<Box> cA, cB;
        // match what has been gathered so far, then forget it
        const Sink flush = [&] {
            if (cA.empty() && cB.empty()) return;
            for (auto& b : cA) b = Ti.apply(b);
            for (auto& b : cB) b = Ti.apply(b);
            Desc part;
            hit(mc[d].base, cA, cB, part);
            merge_desc(s.d, std::move(part));
            cA.clear(); cB.clear();
        };
        if (useA && !(mutate & 1)) foreign(c, pi, k, r, 0, grow(fa, hA), cA, flush);
        if (useB && !(mutate & 2)) foreign(c, pi, k, r, 1, grow(fa, hB), cB, flush);
        flush();
        if (!s.d.empty()) collect_up(mc[d].base, s.d, Te, s.up);
    }
    void polygons(std::vector<Box>& res, MCell& M) {
        const size_t n = res.size();
        M.rb = std::move(res);
        M.poff.assign(1, 0);
        if (n == 0) return;
        const std::vector<Box>& rb = M.rb;
        double tq0 = now();
        M.irb.build(rb, true);
        // the held boxes in leaf order: neighbours in the plane are then neighbours in memory, for
        // the queries below and for every later one.  Their order carries no meaning (plan_cell
        // keeps only boxes with area, so the index holds all of them)
        if (M.irb.perm.size() == n) {
            std::vector<Box> t(n);
            par_for(n, n >= (1u << 16), 1u << 15, [&](size_t i) { t[i] = rb[M.irb.perm[i]]; M.irb.perm[i] = (uint32_t)i; });
            M.rb.swap(t);
        }
        double tq1 = now();
        if (boxAtoms) {      // every box is its own atom
            M.rpoly.resize(n); M.poff.resize(n + 1); M.pbox.resize(n);
            for (size_t i = 0; i < n; ++i) { M.rpoly[i] = M.pbox[i] = (uint32_t)i; M.poff[i] = (uint32_t)i; }
            M.poff[n] = (uint32_t)n;
            return;
        }
        ParUF uf(n);
        const bool par = n > 20000;
        const size_t nb = par ? (size_t)n_threads() * 8 : 1;
        pfor(nb, par, 1, [&](size_t b) {
            for (size_t i = n * b / nb; i < n * (b + 1) / nb; ++i)
                M.irb.query(rb[i], [&](uint32_t j) {
                    if (j <= i) return;
                    int64_t dx, dy; cdims(rb[i], rb[j], dx, dy);
                    if (dx >= 0 && dy >= 0 && (dx > 0 || dy > 0)) uf.u((uint32_t)i, j);   // shared segment or area
                });
        });
        double tq2 = now();
        if (prof && n > 100000) fprintf(stderr, "[hier_min]   polygons n=%zu: tree %.2fs unite %.2fs\n", n, tq1 - tq0, tq2 - tq1);
        // canonical polygon numbering: by the least box of each polygon (independent of the order
        // the boxes arrived in, and of the thread count)
        auto less = [](const Box& a, const Box& b) {
            if (a.y1 != b.y1) return a.y1 < b.y1;
            if (a.x1 != b.x1) return a.x1 < b.x1;
            if (a.y2 != b.y2) return a.y2 < b.y2;
            return a.x2 < b.x2; };
        std::vector<uint32_t> root(n), least(n, UINT32_MAX), reps;
        par_for(n, par, 1u << 14, [&](size_t i) { root[i] = uf.f((uint32_t)i); });
        for (size_t i = 0; i < n; ++i) {
            uint32_t& m = least[root[i]];
            if (m == UINT32_MAX) { m = (uint32_t)i; reps.push_back(root[i]); }
            else if (less(rb[i], rb[m])) m = (uint32_t)i;
        }
        // two polygons never share their least box (equal boxes overlap), so this order is total
        par_sort(reps.begin(), reps.end(), [&](uint32_t a, uint32_t b) { return less(rb[least[a]], rb[least[b]]); });
        std::vector<uint32_t>& rank = least;                 // reuse: polygon number of each root
        for (uint32_t q = 0; q < reps.size(); ++q) rank[reps[q]] = q;
        M.rpoly.resize(n);
        M.poff.assign(reps.size() + 1, 0);
        for (size_t i = 0; i < n; ++i) { M.rpoly[i] = rank[root[i]]; ++M.poff[M.rpoly[i] + 1]; }
        for (size_t q = 0; q < reps.size(); ++q) M.poff[q + 1] += M.poff[q];
        M.pbox.resize(n);
        std::vector<uint32_t> fill(M.poff.begin(), M.poff.end() - 1);
        for (size_t i = 0; i < n; ++i) M.pbox[fill[M.rpoly[i]]++] = (uint32_t)i;
    }
    // Attempt exact lattice-orbit collapsing for placement pi of cell c.
    // Returns true if pi was collapsed into M.arrs (updating st and pushing any promoted boxes into res).
    bool try_collapse_array(int c, uint32_t pi, std::vector<Box>& res) {
        MCell& M = mc[c]; const Cell& C = g.cells[c]; const Place& p = C.pl[pi];
        const uint64_t ne = M.eoff[pi + 1] - M.eoff[pi];
        if (ne < 64) return false;
        const int sep = array_sep(p);
        if (sep == 0) return false;
        const int d = p.child; const MCell& D = mc[d];
        const Box fa0 = p.t.apply(D.fbA);
        const Box wA0 = grow(fa0, hA), wB0 = grow(fa0, hB);
        // 1. Intra-array neighbor reach (mk, mr)
        int64_t mk = 0, mr = 0;
        auto check_nbr = [&](const Box& e0, const Box& w0) -> bool {
            int64_t k0, k1, r0, r1; bool okk, okr;
            if (sep == 1) {
                okk = range1d_closed(e0.x1, e0.x2, p.ux, w0.x1, w0.x2, -(p.cols - 1), p.cols - 1, k0, k1);
                okr = range1d_closed(e0.y1, e0.y2, p.vy, w0.y1, w0.y2, -(p.rows - 1), p.rows - 1, r0, r1);
            } else {
                okk = range1d_closed(e0.y1, e0.y2, p.uy, w0.y1, w0.y2, -(p.cols - 1), p.cols - 1, k0, k1);
                okr = range1d_closed(e0.x1, e0.x2, p.vx, w0.x1, w0.x2, -(p.rows - 1), p.rows - 1, r0, r1);
            }
            if (!okk || !okr) return true;
            const int64_t amk = std::max(std::llabs(k0), std::llabs(k1));
            const int64_t amr = std::max(std::llabs(r0), std::llabs(r1));
            if (amk > 4 || amr > 4 || (2 * amk + 1) * (2 * amr + 1) > 49) return false;
            mk = std::max(mk, amk); mr = std::max(mr, amr);
            return true;
        };
        if (useA && !(mutate & 1)) { if (!check_nbr(fa0, wA0)) return false; }
        if (useB && !(mutate & 2) && D.hB) { if (!check_nbr(p.t.apply(D.fbB), wB0)) return false; }
        // 2. External hits (local boxes + other placements)
        const uint64_t max_ext = std::min<uint64_t>(std::max<uint64_t>(ne / 4, 4096), 2000000);
        std::vector<uint64_t> ext;
        bool overflow = false;
        auto mark_src = [&](const Box& w0, const Box& src) {
            if (overflow) return;
            int64_t k0, k1, r0, r1; bool okk, okr;
            if (sep == 1) {
                okk = range1d_closed(w0.x1, w0.x2, p.ux, src.x1, src.x2, 0, p.cols - 1, k0, k1);
                okr = range1d_closed(w0.y1, w0.y2, p.vy, src.y1, src.y2, 0, p.rows - 1, r0, r1);
            } else {
                okk = range1d_closed(w0.y1, w0.y2, p.uy, src.y1, src.y2, 0, p.cols - 1, k0, k1);
                okr = range1d_closed(w0.x1, w0.x2, p.vx, src.x1, src.x2, 0, p.rows - 1, r0, r1);
            }
            if (!okk || !okr) return;
            const uint64_t cnt = (uint64_t)(k1 - k0 + 1) * (uint64_t)(r1 - r0 + 1);
            if (ext.size() + cnt > max_ext * 2) { overflow = true; return; }
            for (int64_t r = r0; r <= r1; ++r)
                for (int64_t k = k0; k <= k1; ++k)
                    ext.push_back((uint64_t)r * (uint64_t)p.cols + (uint64_t)k);
        };
        if (useA && !(mutate & 1)) {
            const Box wt = grow(M.phA[pi], hA);
            const auto& la = LA(C);
            M.ia.query(wt, [&](uint32_t i) { mark_src(wA0, la[i]); });
            M.ipa.query(wt, [&](uint32_t pj) { if (pj != pi) mark_src(wA0, M.phA[pj]); });
        }
        if (useB && !(mutate & 2) && !overflow) {
            const Box wt = grow(M.phA[pi], hB);
            const auto& lb = LB(C);
            M.ib.query(wt, [&](uint32_t i) { mark_src(wB0, lb[i]); });
            M.ipb.query(wt, [&](uint32_t pj) { if (pj != pi) mark_src(wB0, M.phB[pj]); });
        }
        if (overflow) return false;
        std::sort(ext.begin(), ext.end());
        ext.erase(std::unique(ext.begin(), ext.end()), ext.end());
        if (ext.size() > max_ext && ne <= maxel) return false;
        // 3. Partition [0..cols) x [0..rows) into exact orbit rectangles
        auto make_segs = [](int64_t N, int64_t m) {
            std::vector<ArrPlan::Seg> s;
            if (N <= 2 * m + 1) {
                for (int64_t i = 0; i < N; ++i) s.push_back({ i, i });
            } else {
                for (int64_t i = 0; i < m; ++i) s.push_back({ i, i });
                s.push_back({ m, N - m - 1 });
                for (int64_t i = N - m; i < N; ++i) s.push_back({ i, i });
            }
            return s;
        };
        const auto ksegs = make_segs(p.cols, mk), rsegs = make_segs(p.rows, mr);
        ArrPlan AP; AP.pi = pi; AP.cols = p.cols; AP.rows = p.rows; AP.mk = mk; AP.mr = mr;
        struct OrbitJob { ArrPlan::OrbitInfo info; int64_t rep_k = -1, rep_r = -1; bool is_int = false; };
        std::vector<OrbitJob> ojobs;
        for (auto& rs : rsegs) for (auto& ks : ksegs) {
            // Count ext entries in [ks.lo..ks.hi] x [rs.lo..rs.hi] and pick first unhit (rep_k, rep_r)
            uint64_t hit_in = 0;
            for (uint64_t l : ext) {
                const int64_t r = (int64_t)(l / (uint64_t)p.cols), k = (int64_t)(l % (uint64_t)p.cols);
                if (r >= rs.lo && r <= rs.hi && k >= ks.lo && k <= ks.hi) ++hit_in;
            }
            const uint64_t area = (uint64_t)(ks.hi - ks.lo + 1) * (uint64_t)(rs.hi - rs.lo + 1);
            if (hit_in >= area) continue;
            int64_t rk = -1, rr = -1;
            for (int64_t r = rs.lo; r <= rs.hi && rk < 0; ++r)
                for (int64_t k = ks.lo; k <= ks.hi; ++k) {
                    const uint64_t l = (uint64_t)r * (uint64_t)p.cols + (uint64_t)k;
                    if (!std::binary_search(ext.begin(), ext.end(), l)) { rk = k; rr = r; break; }
                }
            OrbitJob oj;
            oj.info.key = AP.pack_orbit(rk, rr);
            oj.info.k0 = ks.lo; oj.info.k1 = ks.hi; oj.info.r0 = rs.lo; oj.info.r1 = rs.hi;
            oj.info.non_ext = area - hit_in;
            oj.rep_k = rk; oj.rep_r = rr;
            oj.is_int = (ks.lo == mk && ks.hi == p.cols - mk - 1 && rs.lo == mr && rs.hi == p.rows - mr - 1 && p.cols > 2 * mk && p.rows > 2 * mr);
            ojobs.push_back(oj);
        }
        // 4. Classify ONLY orbit representatives + external hits (in parallel)
        const size_t n_orb = ojobs.size(), n_ext = ext.size(), n_jobs = n_orb + n_ext;
        std::vector<Slot> slots(n_jobs);
        const uint64_t e0 = M.eoff[pi];
        pfor(n_jobs, n_jobs >= 32 || D.wt >= 5000, 1, [&](size_t j) {
            const uint64_t l = j < n_orb ? ((uint64_t)ojobs[j].rep_r * (uint64_t)p.cols + (uint64_t)ojobs[j].rep_k) : ext[j - n_orb];
            classify(c, e0 + l, slots[j]);
        });
        // 5. Intern variants deterministically and materialize any promoted boxes
        for (size_t j = 0; j < n_orb; ++j) {
            Slot& s = slots[j];
            const int v = apply_desc(mc[d].base, s.d);
            ojobs[j].info.var = v;
            if (ojobs[j].is_int) AP.interior_var = v;
            const uint64_t cnt = ojobs[j].info.non_ext;
            st.promoted_polys += count_rem(s.d) * cnt;
            if (v != mc[d].base) st.partial += cnt; else st.clean_refs += cnt;
            if (!s.up.empty()) {
                // Exact abutting-array periodic seam coalescing (lean/HierBoolean/GroupRebuild.lean:
                // periodic_seam_coalesce_x): when promoted boxes abut along an orthogonal array axis
                // (ux > 0, uy == 0, b.x2 - b.x1 == ux; or vx == 0, vy > 0, b.y2 - b.y1 == vy) on
                // uninterrupted runs of non-ext elements, coalesce K abutting strips into 1 box
                // before pushing into parent res. Preserves exact pixel set while avoiding O(cols*rows)
                // promoted-box blowup on abutting standard-cell/SRAM power rails.
                const int64_t rk = ojobs[j].rep_k, rr = ojobs[j].rep_r;
                const int64_t k0 = ojobs[j].info.k0, k1 = ojobs[j].info.k1;
                const int64_t r0 = ojobs[j].info.r0, r1 = ojobs[j].info.r1;
                const bool axis_k_x = (p.uy == 0 && p.ux > 0);
                const bool axis_k_y = (p.ux == 0 && p.uy > 0);
                const bool axis_r_x = (p.vy == 0 && p.vx > 0);
                const bool axis_r_y = (p.vx == 0 && p.vy > 0);
                auto is_ext = [&](int64_t k, int64_t r) -> bool {
                    if (ext.empty()) return false;
                    return std::binary_search(ext.begin(), ext.end(), (uint64_t)r * (uint64_t)p.cols + (uint64_t)k);
                };
                // Partition promoted template boxes into coalescable-along-k, coalescable-along-r, and general
                std::vector<Box> coal_k, coal_r, gen_b;
                for (const auto& b : s.up) {
                    if ((axis_k_x && (b.x2 - b.x1) == p.ux) || (axis_k_y && (b.y2 - b.y1) == p.uy))
                        coal_k.push_back(b);
                    else if ((axis_r_x && (b.x2 - b.x1) == p.vx) || (axis_r_y && (b.y2 - b.y1) == p.vy))
                        coal_r.push_back(b);
                    else
                        gen_b.push_back(b);
                }
                const uint64_t est_k = (uint64_t)coal_k.size() * (uint64_t)(r1 - r0 + 1);
                const uint64_t est_r = (uint64_t)coal_r.size() * (uint64_t)(k1 - k0 + 1);
                const uint64_t est_g = (uint64_t)gen_b.size() * cnt;
                const uint64_t est_tot = est_k + est_r + est_g;
                const uint64_t budget = (uint64_t)maxel * 4;
                if (est_tot > budget)
                    throw std::runtime_error("promoted box budget exceeded");
                const size_t res_before = res.size();
                res.reserve(res_before + (size_t)est_tot);
                auto emit_k_run = [&](int64_t r, int64_t ks, int64_t ke) {
                    if (res.size() - res_before + coal_k.size() > budget)
                        throw std::runtime_error("promoted box budget exceeded");
                    const int64_t dx0 = (ks - rk) * p.ux + (r - rr) * p.vx;
                    const int64_t dy0 = (ks - rk) * p.uy + (r - rr) * p.vy;
                    const int64_t span = ke - ks;
                    for (const auto& b : coal_k) {
                        if (axis_k_x) res.push_back(Box{ b.x1 + dx0, b.y1 + dy0, b.x2 + dx0 + span * p.ux, b.y2 + dy0 });
                        else          res.push_back(Box{ b.x1 + dx0, b.y1 + dy0, b.x2 + dx0, b.y2 + dy0 + span * p.uy });
                    }
                };
                auto emit_r_run = [&](int64_t k, int64_t rs, int64_t re) {
                    if (res.size() - res_before + coal_r.size() > budget)
                        throw std::runtime_error("promoted box budget exceeded");
                    const int64_t dx0 = (k - rk) * p.ux + (rs - rr) * p.vx;
                    const int64_t dy0 = (k - rk) * p.uy + (rs - rr) * p.vy;
                    const int64_t span = re - rs;
                    for (const auto& b : coal_r) {
                        if (axis_r_x) res.push_back(Box{ b.x1 + dx0, b.y1 + dy0, b.x2 + dx0 + span * p.vx, b.y2 + dy0 });
                        else          res.push_back(Box{ b.x1 + dx0, b.y1 + dy0, b.x2 + dx0, b.y2 + dy0 + span * p.vy });
                    }
                };
                // Coalesce contiguous non-ext k-runs for each row r in O((r1-r0+1) + |ext|)
                if (!coal_k.empty()) {
                    for (int64_t r = r0; r <= r1; ++r) {
                        if (ext.empty()) {
                            emit_k_run(r, k0, k1);
                            continue;
                        }
                        const uint64_t row_lo = (uint64_t)r * (uint64_t)p.cols + (uint64_t)k0;
                        const uint64_t row_hi = (uint64_t)r * (uint64_t)p.cols + (uint64_t)k1;
                        auto it = std::lower_bound(ext.begin(), ext.end(), row_lo);
                        int64_t cur = k0;
                        while (it != ext.end() && *it <= row_hi) {
                            const int64_t ek = (int64_t)(*it - (uint64_t)r * (uint64_t)p.cols);
                            if (ek > cur) emit_k_run(r, cur, ek - 1);
                            if (ek >= cur) cur = ek + 1;
                            ++it;
                        }
                        if (cur <= k1) emit_k_run(r, cur, k1);
                    }
                }
                // Coalesce contiguous non-ext r-runs for each col k in O((k1-k0+1) + |ext| log |ext|)
                if (!coal_r.empty()) {
                    if (ext.empty()) {
                        for (int64_t k = k0; k <= k1; ++k) emit_r_run(k, r0, r1);
                    } else {
                        std::vector<std::pair<int64_t, int64_t>> ext_kr;
                        for (uint64_t l : ext) {
                            const int64_t er = (int64_t)(l / (uint64_t)p.cols);
                            const int64_t ek = (int64_t)(l % (uint64_t)p.cols);
                            if (ek >= k0 && ek <= k1 && er >= r0 && er <= r1) ext_kr.push_back({ ek, er });
                        }
                        std::sort(ext_kr.begin(), ext_kr.end());
                        size_t ei = 0;
                        for (int64_t k = k0; k <= k1; ++k) {
                            int64_t cur = r0;
                            while (ei < ext_kr.size() && ext_kr[ei].first == k) {
                                const int64_t er = ext_kr[ei].second;
                                if (er > cur) emit_r_run(k, cur, er - 1);
                                if (er >= cur) cur = er + 1;
                                ++ei;
                            }
                            if (cur <= r1) emit_r_run(k, cur, r1);
                        }
                    }
                }
                // General non-abutting promoted boxes
                if (!gen_b.empty()) {
                    for (int64_t r = r0; r <= r1; ++r) {
                        for (int64_t k = k0; k <= k1; ++k) {
                            if (is_ext(k, r)) continue;
                            const int64_t dx = (k - rk) * p.ux + (r - rr) * p.vx;
                            const int64_t dy = (k - rk) * p.uy + (r - rr) * p.vy;
                            for (const auto& b : gen_b) res.push_back(Box{ b.x1 + dx, b.y1 + dy, b.x2 + dx, b.y2 + dy });
                        }
                    }
                }
                st.promoted_boxes += (uint64_t)(res.size() - res_before);
            }
            AP.orbits.push_back(ojobs[j].info);
            s = Slot();
        }
        std::sort(AP.orbits.begin(), AP.orbits.end(), [](const ArrPlan::OrbitInfo& a, const ArrPlan::OrbitInfo& b) { return a.key < b.key; });
        AP.ext_vars.reserve(n_ext);
        for (size_t j = 0; j < n_ext; ++j) {
            Slot& s = slots[n_orb + j];
            const int v = apply_desc(mc[d].base, s.d);
            AP.ext_vars.push_back({ ext[j], v });
            st.promoted_polys += count_rem(s.d);
            if (v != mc[d].base) ++st.partial; else ++st.clean_refs;
            if (!s.up.empty()) { st.promoted_boxes += s.up.size(); res.insert(res.end(), s.up.begin(), s.up.end()); }
            s = Slot();
        }
        M.arr_idx[pi] = (int32_t)M.arrs.size();
        M.arrs.push_back(std::move(AP));
        return true;
    }
    void plan_cell(int c) {
        MCell& M = mc[c]; const Cell& C = g.cells[c];
        const bool allow_orbit = !getenv("HB_MIN_NO_ORBIT");
        const uint64_t NE = M.eoff.back();
        M.arr_idx.assign(C.pl.size(), -1);
        M.dense_off.assign(C.pl.size() + 1, 0);
        std::vector<Box> res;
        for (auto& b : LA(C)) if (okb(b)) res.push_back(b);
        double tc = 0, ti = 0, tp = 0, t0 = now();
        // First pass: collapse eligible regular arrays by exact lattice orbit
        std::vector<uint32_t> dense_pls;
        uint64_t dense_total = 0;
        for (uint32_t pi = 0; pi < C.pl.size(); ++pi) {
            M.dense_off[pi] = dense_total;
            const uint64_t ne = M.eoff[pi + 1] - M.eoff[pi];
            if (ne == 0) continue;
            if (allow_orbit && try_collapse_array(c, pi, res)) continue;
            dense_pls.push_back(pi);
            dense_total += ne;
            if (dense_total > maxel) throw std::runtime_error("element budget exceeded");
        }
        M.dense_off[C.pl.size()] = dense_total;
        tc += now() - t0;
        M.evar.assign((size_t)dense_total, -1);
        const size_t BL = 1 << 16;
        std::vector<Slot> slot(std::min<uint64_t>(BL, dense_total));
        std::vector<uint64_t> batch_e; batch_e.reserve(std::min<uint64_t>(BL, dense_total));
        std::vector<uint64_t> batch_d; batch_d.reserve(std::min<uint64_t>(BL, dense_total));
        auto flush_batch = [&]() {
            const size_t nb = batch_e.size();
            if (nb == 0) return;
            t0 = now();
            pfor(nb, M.heavy, 0, [&](size_t j) { classify(c, batch_e[j], slot[j]); });
            tc += now() - t0; t0 = now();
            for (size_t j = 0; j < nb; ++j) {      // sequential, in element order: variant ids are deterministic
                Slot& s = slot[j];
                uint32_t pi; int64_t k, r; decode(M, C, batch_e[j], pi, k, r);
                const int d = C.pl[pi].child;
                if (s.inl) { ++st.inlined; if (elem_xf(C.pl[pi], k, r).m != 1) ++st.mag_dirty; }
                else {
                    const int v = apply_desc(mc[d].base, s.d);
                    M.evar[(size_t)batch_d[j]] = v;
                    st.promoted_polys += count_rem(s.d);
                    if (v != mc[d].base) ++st.partial; else ++st.clean_refs;
                }
                if (!s.up.empty()) { st.promoted_boxes += s.up.size(); res.insert(res.end(), s.up.begin(), s.up.end()); }
                s = Slot();
            }
            ti += now() - t0;
            batch_e.clear(); batch_d.clear();
        };
        for (uint32_t pi : dense_pls) {
            const uint64_t e0 = M.eoff[pi], ne = M.eoff[pi + 1] - e0, d0 = M.dense_off[pi];
            for (uint64_t l = 0; l < ne; ++l) {
                batch_e.push_back(e0 + l);
                batch_d.push_back(d0 + l);
                if (batch_e.size() == BL) flush_batch();
            }
        }
        flush_batch();
        st.residual_a += res.size();
        const size_t nres = res.size();
        t0 = now();
        polygons(res, M);
        tp = now() - t0;
        st.polys += M.poff.size() - 1;
        if (prof && tc + ti + tp > 0.05)
            fprintf(stderr, "[hier_min] plan %-28s elements=%llu (collapsed %zu arrays) held boxes=%zu polygons=%zu  classify %.2fs intern %.2fs polygons %.2fs\n",
                    C.name.c_str(), (unsigned long long)NE, M.arrs.size(), nres, M.poff.size() - 1, tc, ti, tp);
        Var b; b.cell = c;
        M.base = intern_var(std::move(b));
    }

    // ------------------------------------------------------------------ evaluation of held polygons
    // The view of layer L within d of the boxes `own`, through windows that each cover a run of
    // neighbouring boxes: one query per box returned the same neighbours again for every box (six
    // view boxes per held box on routing metal).  A window is let grow while it stays at most
    // twice the area its boxes ask for.  It may show more of the layer than was asked, never less.
    void view(int c, int L, const std::vector<Box>& own, int64_t d, std::vector<Box>& out) const {
        auto area = [](const Box& b) { return (double)(b.x2 - b.x1) * (double)(b.y2 - b.y1); };
        Box w{}; double asked = 0; bool any = false;
        for (auto& b : own) {
            const Box g1 = grow(b, d); const double ag = area(g1);
            if (any) {
                const Box h = hull(w, g1);
                if (area(h) <= 2 * (asked + ag)) { w = h; asked = std::min(asked + ag, area(h)); continue; }
                gather(c, Xf{}, L, w, out);
            }
            w = g1; asked = ag; any = true;
        }
        if (any) gather(c, Xf{}, L, w, out);
    }
    Res eval_polys(int c, const uint32_t* q, size_t nq) const {
        const MCell& M = mc[c];
        std::vector<Box> own, Bv;
        for (size_t i = 0; i < nq; ++i) for (uint32_t j = M.poff[q[i]]; j < M.poff[q[i] + 1]; ++j) own.push_back(M.rb[M.pbox[j]]);
        if (useB) {
            // selectors compare whole B polygons with A, so they keep the tight view
            if (fam == F_BOOL || fam == F_ENCL) view(c, 1, own, hBv, Bv);
            else for (auto& b : own) gather(c, Xf{}, 1, grow(b, hBv), Bv);
            tl_view += Bv.size();
        }
        Res r; r.parts = 1;
        switch (fam) {
        case F_BOOL:  r.region = bop == OP_OR ? region_merge(own) : region_op(own, Bv, bop); break;
        case F_WIDTH: r.dim = dim_flat(D_WIDTH, own, Bv, ds); break;
        case F_ENCL:  r.dim = dim_flat(D_ENCL, own, Bv, ds); break;
        case F_SPACE: {
            std::vector<Box> Av = own;      // everything a straight run of length < dmax from an own pixel can reach
            view(c, 0, own, vhalo, Av);
            tl_view += Av.size() - own.size();
            r.dim = dim_flat_own(Av, own, ds); break;
        }
        default: {
            TopoOut o = topo_flat(own, Bv, op, P);
            r.region = std::move(o.region); r.edges = std::move(o.edges); r.npoly = o.npoly; break;
        }
        }
        return r;
    }

    // element -> output cell (or -1) map of an array placement to instances: whole array, else
    // runs along the rows, merged across equal consecutive rows
    static void emit_array(const Place& p, const std::vector<int>& ev, std::vector<TopoInst>& out) {
        const int64_t C = p.cols, Rr = p.rows;
        bool same = true; for (int x : ev) if (x != ev[0]) { same = false; break; }
        if (same) { if (ev[0] >= 0) out.push_back(TopoInst{ ev[0], p.t, C, Rr, p.ux, p.uy, p.vx, p.vy }); return; }
        struct Run { int64_t k0, len; int var; bool operator<(const Run& o) const { return k0 != o.k0 ? k0 < o.k0 : len != o.len ? len < o.len : var < o.var; } };
        std::vector<std::pair<Run, int64_t>> open, nxt;   // sorted runs of the previous row, with their first row
        std::vector<Run> row;
        auto close = [&](const Run& u, int64_t r0, int64_t r1) {
            out.push_back(TopoInst{ u.var, p.t.translated(u.k0 * p.ux + r0 * p.vx, u.k0 * p.uy + r0 * p.vy), u.len, r1 - r0, p.ux, p.uy, p.vx, p.vy });
        };
        for (int64_t r = 0; r <= Rr; ++r) {
            row.clear();
            if (r < Rr) for (int64_t k = 0; k < C;) {
                const int var = ev[(size_t)(r * C + k)]; int64_t k1 = k;
                while (k1 < C && ev[(size_t)(r * C + k1)] == var) ++k1;
                if (var >= 0) row.push_back(Run{ k, k1 - k, var });
                k = k1;
            }
            nxt.clear(); size_t i = 0;
            for (auto& u : row) {     // both lists are sorted by k0
                while (i < open.size() && open[i].first < u) { close(open[i].first, open[i].second, r); ++i; }
                if (i < open.size() && !(u < open[i].first)) { nxt.push_back(open[i]); ++i; }
                else nxt.push_back({ u, r });
            }
            for (; i < open.size(); ++i) close(open[i].first, open[i].second, r);
            open.swap(nxt);
        }
    }

    // Order the polygons of a cell by square tiles of about `chunk` boxes (serpentine), so that a
    // task is a compact window.  In polygon-number order (by y) a task was a row as wide as the
    // chip, and the sweep of its kernel met every box of that row.  Results do not depend on it.
    void tile_order(const MCell& M, std::vector<uint32_t>& ps) const {
        const size_t nt = M.rb.size() / chunk;
        if (nt < 2 || ps.size() < 2) return;
        auto at = [&](uint32_t q) -> const Box& { return M.rb[M.pbox[M.poff[q]]]; };
        Box h = at(ps[0]);
        for (uint32_t q : ps) { const Box& b = at(q); h = hull(h, Box{ b.x1, b.y1, b.x1, b.y1 }); }
        const double side = std::max(1.0, std::sqrt(((double)(h.x2 - h.x1) + 1) * ((double)(h.y2 - h.y1) + 1) / (double)nt));
        std::vector<std::pair<uint64_t, uint32_t>> key(ps.size());
        for (size_t i = 0; i < ps.size(); ++i) {
            const Box& b = at(ps[i]);
            const uint32_t ty = (uint32_t)((double)(b.y1 - h.y1) / side), tx = (uint32_t)((double)(b.x1 - h.x1) / side);
            key[i] = { (uint64_t)ty << 32 | (ty & 1 ? 0xffffffffu - tx : tx), ps[i] };
        }
        par_sort(key.begin(), key.end(), [](const std::pair<uint64_t, uint32_t>& a, const std::pair<uint64_t, uint32_t>& b) { return a < b; });
        for (size_t i = 0; i < ps.size(); ++i) ps[i] = key[i].second;
    }

    // ------------------------------------------------------------------ liveness, evaluation, emission
    void finish(std::vector<OCell>& oc) {
        const size_t nc = g.cells.size();
        double t0 = now();
        std::vector<char> lv(vars.size(), 0);
        auto mark = [&](int v) { if (v >= 0 && !lv[v]) { lv[v] = 1; mc[vars[v].cell].live.push_back(v); } };
        for (int r : roots) mark(mc[r].base);
        std::vector<std::vector<uint64_t>> ovr(nc);      // elements some live variant overrides
        for (auto it = topo.rbegin(); it != topo.rend(); ++it) {
            const int c = *it; MCell& M = mc[c]; const Cell& C = g.cells[c];
            if (M.live.empty()) continue;
            std::sort(M.live.begin(), M.live.end());
            st.live_variants += M.live.size();
            std::vector<uint64_t>& O = ovr[c];
            for (int v : M.live) for (auto& kv : vars[v].over) O.push_back(kv.first);
            std::sort(O.begin(), O.end()); O.erase(std::unique(O.begin(), O.end()), O.end());
            for (uint32_t pi = 0; pi < C.pl.size(); ++pi) {
                const uint64_t e0 = M.eoff[pi], ne = M.eoff[pi + 1] - e0;
                if (ne == 0) continue;
                const size_t lo = std::lower_bound(O.begin(), O.end(), e0) - O.begin();
                const size_t hi = std::lower_bound(O.begin(), O.end(), e0 + ne) - O.begin();
                const int32_t ai = M.arr_idx[pi];
                if (ai < 0) {
                    const uint64_t d0 = M.dense_off[pi];
                    size_t oi = lo;
                    for (uint64_t l = 0; l < ne; ++l) {
                        if (oi < hi && O[oi] == e0 + l) { ++oi; continue; }
                        mark(M.evar[(size_t)(d0 + l)]);
                    }
                } else {
                    const ArrPlan& A = M.arrs[(size_t)ai];
                    for (auto& kv : A.ext_vars) {
                        if (!std::binary_search(O.begin() + (long)lo, O.begin() + (long)hi, e0 + kv.first))
                            mark(kv.second);
                    }
                    std::vector<uint64_t> ov_cnt(A.orbits.size(), 0);
                    for (size_t oi = lo; oi < hi; ++oi) {
                        const uint64_t l = O[oi] - e0;
                        auto eit = std::lower_bound(A.ext_vars.begin(), A.ext_vars.end(), l,
                            [](const std::pair<uint64_t, int32_t>& a, uint64_t b) { return a.first < b; });
                        if (eit != A.ext_vars.end() && eit->first == l) continue;
                        const int64_t r = (int64_t)(l / (uint64_t)A.cols), k = (int64_t)(l % (uint64_t)A.cols);
                        const uint64_t key = A.pack_orbit(k, r);
                        auto oit = std::lower_bound(A.orbits.begin(), A.orbits.end(), key,
                            [](const ArrPlan::OrbitInfo& a, uint64_t b) { return a.key < b; });
                        if (oit != A.orbits.end() && oit->key == key) ++ov_cnt[(size_t)(oit - A.orbits.begin())];
                    }
                    for (size_t qi = 0; qi < A.orbits.size(); ++qi)
                        if (ov_cnt[qi] < A.orbits[qi].non_ext) mark(A.orbits[qi].var);
                }
            }
            for (int v : M.live) for (uint64_t e : O) mark(child_var(vars[v], M, e));
        }
        // ---- tasks: polygons no live variant removes (core, in chunks) and polygons only some
        // live variants remove (one task each, so every variant can pick its own)
        struct CE { std::vector<uint32_t> corep, ncp; std::vector<Res> cres, nres; };
        std::vector<CE> ce(nc);
        struct Task { int c; uint32_t i0, i1, slot; bool core; };
        std::vector<Task> tasks;
        for (int c : topo) {
            MCell& M = mc[c];
            if (M.live.empty()) continue;
            const uint32_t np = (uint32_t)M.poff.size() - 1;
            if (np == 0) continue;
            ++st.cells_evaluated;
            const uint32_t nl = (uint32_t)M.live.size();
            std::vector<uint32_t> cnt(np, 0);
            for (int v : M.live) for (uint32_t q : vars[v].removed) ++cnt[q];
            CE& E = ce[c];
            for (uint32_t q = 0; q < np; ++q) { if (cnt[q] == 0) E.corep.push_back(q); else if (cnt[q] < nl) E.ncp.push_back(q); }
            st.eval_polys += E.corep.size() + E.ncp.size();
            tile_order(M, E.corep);
            uint32_t i0 = 0; size_t nb = 0;
            for (uint32_t i = 0; i < E.corep.size(); ++i) {
                nb += M.poff[E.corep[i] + 1] - M.poff[E.corep[i]];
                if (nb >= chunk || i + 1 == E.corep.size()) { tasks.push_back(Task{ c, i0, i + 1, (uint32_t)E.cres.size(), true }); E.cres.emplace_back(); i0 = i + 1; nb = 0; }
            }
            E.nres.resize(E.ncp.size());
            for (uint32_t i = 0; i < E.ncp.size(); ++i) tasks.push_back(Task{ c, i, i + 1, i, false });
        }
        st.eval_tasks = tasks.size();
        st.t_plan += now() - t0; t0 = now();
        pfor(tasks.size(), st.residual_a > 20000, 1, [&](size_t j) {
            const Task& t = tasks[j]; CE& E = ce[t.c];
            if (t.core) E.cres[t.slot] = eval_polys(t.c, E.corep.data() + t.i0, t.i1 - t.i0);
            else E.nres[t.slot] = eval_polys(t.c, E.ncp.data() + t.i0, 1);
        });
        st.t_cmp += now() - t0; t0 = now();
        // ---- emission, children first
        std::vector<int> vout(vars.size(), -1);
        oc.assign(nc, OCell());
        std::vector<int> ev;
        for (int c : topo) {
            MCell& M = mc[c];
            if (M.live.empty()) continue;
            const Cell& C = g.cells[c]; CE& E = ce[c];
            const std::vector<uint64_t>& O = ovr[c];
            Res core; for (auto& r : E.cres) core.add(r);
            std::vector<Res>().swap(E.cres);
            // Sparse array emission for collapsed ArrPlan without allocating a C*R array:
            // processes uniform row bands [r0, r1) in O(mk) and special rows in O(mk + hits_on_row).
            auto emit_collapsed = [&](const Place& p, const ArrPlan& A, uint64_t e0, size_t lo, size_t hi,
                                      int mode, int v, std::vector<TopoInst>& out) {
                auto outof = [&](int cv) { return cv >= 0 ? vout[cv] : -1; };
                struct Run { int64_t k0, len; int var; bool operator<(const Run& o) const { return k0 != o.k0 ? k0 < o.k0 : len != o.len ? len < o.len : var < o.var; } };
                std::vector<std::pair<Run, int64_t>> open, nxt;
                auto close_run = [&](const Run& u, int64_t r0, int64_t r1) {
                    out.push_back(TopoInst{ u.var, p.t.translated(u.k0 * p.ux + r0 * p.vx, u.k0 * p.uy + r0 * p.vy), u.len, r1 - r0, p.ux, p.uy, p.vx, p.vy });
                };
                auto push_band = [&](int64_t r0, int64_t r1, const std::vector<Run>& row) {
                    if (r0 >= r1) return;
                    nxt.clear(); size_t i = 0;
                    for (auto& u : row) {
                        while (i < open.size() && open[i].first < u) { close_run(open[i].first, open[i].second, r0); ++i; }
                        if (i < open.size() && !(u < open[i].first)) { nxt.push_back(open[i]); ++i; }
                        else nxt.push_back({ u, r0 });
                    }
                    for (; i < open.size(); ++i) close_run(open[i].first, open[i].second, r0);
                    open.swap(nxt);
                };
                auto flush_open = [&](int64_t r_end) {
                    for (auto& op : open) close_run(op.first, op.second, r_end);
                    open.clear();
                };
                if (mode == 2) {
                    std::vector<Run> row;
                    size_t i = lo;
                    int64_t prev_r = -1;
                    while (i < hi) {
                        const int64_t r = (int64_t)((O[i] - e0) / (uint64_t)A.cols);
                        if (prev_r >= 0 && r > prev_r + 1) flush_open(prev_r + 1);
                        row.clear();
                        while (i < hi && (int64_t)((O[i] - e0) / (uint64_t)A.cols) == r) {
                            const int64_t k = (int64_t)((O[i] - e0) % (uint64_t)A.cols);
                            const int xv = outof(child_var(vars[v], M, O[i]));
                            if (xv >= 0) {
                                if (!row.empty() && row.back().var == xv && row.back().k0 + row.back().len == k)
                                    ++row.back().len;
                                else row.push_back(Run{ k, 1, xv });
                            }
                            ++i;
                        }
                        push_band(r, r + 1, row);
                        prev_r = r;
                    }
                    if (prev_r >= 0) flush_open(prev_r + 1);
                    return;
                }
                // mode == 0 or mode == 1: collect special rows (border rows, ext_vars rows, O rows)
                std::vector<int64_t> srows;
                const int64_t mr = std::min(A.mr, A.rows);
                for (int64_t r = 0; r < mr; ++r) srows.push_back(r);
                for (int64_t r = std::max(mr, A.rows - mr); r < A.rows; ++r) srows.push_back(r);
                for (auto& kv : A.ext_vars) srows.push_back((int64_t)(kv.first / (uint64_t)A.cols));
                for (size_t oi = lo; oi < hi; ++oi) srows.push_back((int64_t)((O[oi] - e0) / (uint64_t)A.cols));
                std::sort(srows.begin(), srows.end());
                srows.erase(std::unique(srows.begin(), srows.end()), srows.end());
                auto add_seg = [](std::vector<Run>& row, int64_t k0, int64_t len, int xv) {
                    if (xv < 0 || len <= 0) return;
                    if (!row.empty() && row.back().var == xv && row.back().k0 + row.back().len == k0)
                        row.back().len += len;
                    else row.push_back(Run{ k0, len, xv });
                };
                // Uniform interior row template (no ext_vars, no O overrides, r in [mr, rows-mr))
                std::vector<Run> int_row;
                if (A.rows > 2 * mr) {
                    const int64_t mk = std::min(A.mk, A.cols);
                    const int64_t rm = mr;
                    for (int64_t k = 0; k < mk; ++k) add_seg(int_row, k, 1, outof(A.orbit_var(k, rm)));
                    if (A.cols > 2 * mk) add_seg(int_row, mk, A.cols - 2 * mk, outof(A.interior_var));
                    for (int64_t k = std::max(mk, A.cols - mk); k < A.cols; ++k) add_seg(int_row, k, 1, outof(A.orbit_var(k, rm)));
                }
                size_t ei = 0, oi = lo;
                std::vector<int64_t> scols;
                std::vector<Run> row;
                int64_t cur_r = 0;
                for (int64_t sr : srows) {
                    if (cur_r < sr) push_band(cur_r, sr, int_row);
                    scols.clear(); row.clear();
                    const int64_t mk = std::min(A.mk, A.cols);
                    for (int64_t k = 0; k < mk; ++k) scols.push_back(k);
                    for (int64_t k = std::max(mk, A.cols - mk); k < A.cols; ++k) scols.push_back(k);
                    const uint64_t row_lo = (uint64_t)sr * (uint64_t)A.cols, row_hi = row_lo + (uint64_t)A.cols;
                    while (ei < A.ext_vars.size() && A.ext_vars[ei].first < row_lo) ++ei;
                    const size_t ei0 = ei;
                    while (ei < A.ext_vars.size() && A.ext_vars[ei].first < row_hi) { scols.push_back((int64_t)(A.ext_vars[ei].first - row_lo)); ++ei; }
                    while (oi < hi && O[oi] < e0 + row_lo) ++oi;
                    const size_t oi0 = oi;
                    while (oi < hi && O[oi] < e0 + row_hi) { scols.push_back((int64_t)(O[oi] - e0 - row_lo)); ++oi; }
                    std::sort(scols.begin(), scols.end());
                    scols.erase(std::unique(scols.begin(), scols.end()), scols.end());
                    auto eval_col = [&](int64_t k) -> int {
                        const uint64_t l = row_lo + (uint64_t)k;
                        const bool inO = oi > oi0 && std::binary_search(O.begin() + (long)oi0, O.begin() + (long)oi, e0 + l);
                        if (mode == 1) { if (inO) return -1; }
                        else if (inO) return outof(child_var(vars[v], M, e0 + l));
                        if (ei > ei0) {
                            auto it = std::lower_bound(A.ext_vars.begin() + (long)ei0, A.ext_vars.begin() + (long)ei, l,
                                [](const std::pair<uint64_t, int32_t>& a, uint64_t b) { return a.first < b; });
                            if (it != A.ext_vars.begin() + (long)ei && it->first == l) return outof(it->second);
                        }
                        return outof(A.orbit_var(k, sr));
                    };
                    int64_t ck = 0;
                    for (int64_t sk : scols) {
                        if (ck < sk) add_seg(row, ck, sk - ck, outof(A.orbit_var(ck, sr)));
                        add_seg(row, sk, 1, eval_col(sk));
                        ck = sk + 1;
                    }
                    if (ck < A.cols) add_seg(row, ck, A.cols - ck, outof(A.orbit_var(ck, sr)));
                    push_band(sr, sr + 1, row);
                    cur_r = sr + 1;
                }
                if (cur_r < A.rows) push_band(cur_r, A.rows, int_row);
                flush_open(A.rows);
            };
            // mode 0: every element as variant v keeps it; 1: the elements no live variant
            // overrides; 2: the overridden elements as variant v keeps them
            auto place = [&](int mode, int v, std::vector<TopoInst>& out) {
                for (uint32_t pi = 0; pi < C.pl.size(); ++pi) {
                    const uint64_t e0 = M.eoff[pi], n = M.eoff[pi + 1] - e0;
                    if (n == 0) continue;
                    const Place& p = C.pl[pi];
                    const size_t lo = std::lower_bound(O.begin(), O.end(), e0) - O.begin();
                    const size_t hi = std::lower_bound(O.begin(), O.end(), e0 + n) - O.begin();
                    if (mode == 2 && lo == hi) continue;
                    auto outof = [&](int cv) { return cv >= 0 ? vout[cv] : -1; };
                    const int32_t ai = M.arr_idx[pi];
                    if (ai >= 0) {
                        emit_collapsed(p, M.arrs[(size_t)ai], e0, lo, hi, mode, v, out);
                        continue;
                    }
                    const uint64_t d0 = M.dense_off[pi];
                    if (n == 1) {
                        if (mode == 1 && lo != hi) continue;
                        const int x = outof(mode == 1 ? M.evar[(size_t)d0] : child_var(vars[v], M, e0));
                        if (x >= 0) out.push_back(TopoInst{ x, p.t });
                        continue;
                    }
                    ev.assign((size_t)n, -1);
                    if (mode == 2) { for (size_t i = lo; i < hi; ++i) ev[(size_t)(O[i] - e0)] = outof(child_var(vars[v], M, O[i])); }
                    else {
                        size_t oi = lo;
                        for (uint64_t l = 0; l < n; ++l) {
                            const bool inO = oi < hi && O[oi] == e0 + l;
                            if (inO) ++oi;
                            if (mode == 1) { if (!inO) ev[(size_t)l] = outof(M.evar[(size_t)(d0 + l)]); }
                            else ev[(size_t)l] = outof(inO ? child_var(vars[v], M, e0 + l) : M.evar[(size_t)(d0 + l)]);
                        }
                    }
                    emit_array(p, ev, out);
                }
            };
            auto put = [&](OCell&& X, int v, bool at_base) {
                X.res.canon(); X.used = true; X.src = c;
                if (at_base) { vout[v] = c; oc[c] = std::move(X); } else { vout[v] = (int)oc.size(); oc.push_back(std::move(X)); }
            };
            if (M.live.size() == 1) {
                const int v = M.live[0];
                OCell X; X.name = C.name; X.res = std::move(core);
                place(0, v, X.inst);
                if (!X.res.empty() || !X.inst.empty()) put(std::move(X), v, v == M.base);
                continue;
            }
            int kidx = -1;
            {
                OCell K; K.name = C.name + "$C"; K.res = std::move(core); K.src = c;
                place(1, -1, K.inst);
                if (!K.res.empty() || !K.inst.empty()) { K.res.canon(); K.used = true; kidx = (int)oc.size(); oc.push_back(std::move(K)); ++st.core_cells; }
            }
            int nvar = 0;
            for (int v : M.live) {
                OCell X;
                if (kidx >= 0) X.inst.push_back(TopoInst{ kidx, Xf{} });
                const std::vector<uint32_t>& rem = vars[v].removed;
                for (size_t i = 0; i < E.ncp.size(); ++i)
                    if (!std::binary_search(rem.begin(), rem.end(), E.ncp[i]) && !E.nres[i].empty()) X.res.add(E.nres[i]);
                place(2, v, X.inst);
                if (X.res.empty() && X.inst.empty()) continue;
                if (v != M.base && X.res.empty() && X.inst.size() == 1 && kidx >= 0) { vout[v] = kidx; continue; }   // the core alone
                X.name = v == M.base ? C.name : C.name + "$T" + std::to_string(++nvar);
                put(std::move(X), v, v == M.base);
            }
            std::vector<Res>().swap(E.nres);
        }
        // ---- a variant or core cell that is referenced exactly once is spliced into its parent
        // (one cell and one reference less; the Dag cells themselves, index < nc, always stay)
        if (!getenv("HB_MIN_NO_INLINE")) {
            std::vector<uint32_t> refs(oc.size(), 0);
            for (auto& x : oc) if (x.used) for (auto& in : x.inst) refs[in.cell] += in.cols * in.rows == 1 ? 1 : 2;
            std::vector<char> done(oc.size(), 0);
            std::function<void(int)> expand = [&](int i) {
                if (done[i]) return;
                done[i] = 1;
                std::vector<TopoInst> keep; bool any = false;
                for (auto& in : oc[i].inst) {
                    expand(in.cell);
                    OCell& X = oc[in.cell];
                    if ((size_t)in.cell < nc || refs[in.cell] != 1) { keep.push_back(in); continue; }
                    any = true; ++st.inlined_cells;
                    oc[i].res.add_placed(X.res, in.t);
                    for (auto& ci : X.inst) {
                        TopoInst n = ci; n.t = in.t.compose(ci.t);
                        int64_t zx, zy, ux, uy, vx, vy;
                        in.t.apply(0, 0, zx, zy); in.t.apply(ci.ux, ci.uy, ux, uy); in.t.apply(ci.vx, ci.vy, vx, vy);
                        n.ux = ux - zx; n.uy = uy - zy; n.vx = vx - zx; n.vy = vy - zy;
                        keep.push_back(n);
                    }
                    X = OCell();        // unused from here on
                }
                if (any) { oc[i].inst.swap(keep); oc[i].res.canon(); }
            };
            for (int r : roots) if (oc[r].used) expand(r);
        }
        st.t_emit += now() - t0;
    }

    void run(std::vector<OCell>& oc) {
        double t0 = now();
        PlanKey key; key.uid = g.uid; key.swap = swap; key.box = boxAtoms; key.useA = useA; key.useB = useB; key.lvlB = useB ? lvlB : 0; key.halo = halo;
        // tests (mutations, forced chunks) always plan afresh
        const bool cacheable = g.uid != 0 && mutate == 0 && !getenv("HB_DIM_MUTATE") && PlanCache::limit() > 0;
        Plan pl; uint64_t local = 0;
        if (cacheable) for (auto& c : g.cells) local += LA(c).size();
        if (cacheable && plan_cache().take(key, pl, key, local)) {
            mc = std::move(pl.mc); topo = std::move(pl.topo); roots = std::move(pl.roots); vars = std::move(pl.vars); st = pl.st;
            for (auto& m : mc) m.live.clear();
            st.t_plan = now() - t0;
        } else {
            order(); statics();
            st.t_index = now() - t0; t0 = now();
            for (int c : topo) plan_cell(c);
            st.variants = vars.size();
            st.t_plan = now() - t0;
        }
        const TopoStats planned = st;
        finish(oc);
        flush_tls();
        st.gathers = a_gathers; st.residual_b = a_view;
        st.dirty_occurrences = st.partial + st.inlined; st.i1 = st.partial;
        if (cacheable) {
            pl.mc = std::move(mc); pl.topo = std::move(topo); pl.roots = roots; pl.vars = std::move(vars); pl.st = planned;
            pl.st.t_index = pl.st.t_plan = 0;
            plan_cache().put(key, std::move(pl));
        }
    }
};

bool legacy_engine() { const char* e = getenv("HB_HIER_LEGACY"); return e && *e && *e != '0'; }

}  // namespace

namespace {
void topo_from(std::vector<OCell>& oc, ME& e, TopoResult& R) {
    R.cells.resize(oc.size());
    for (size_t i = 0; i < oc.size(); ++i) {
        OCell& o = oc[i]; TopoCell& t = R.cells[i];
        if (!o.used) continue;
        t.region = std::move(o.res.region); t.edges = std::move(o.res.edges); t.npoly = o.res.npoly;
        t.inst = std::move(o.inst); t.name = std::move(o.name); t.src = o.src; t.state = 2;
        e.st.out_boxes += t.region.size(); e.st.out_edges += t.edges.size();
    }
}
void add_stats(TopoStats& a, const TopoStats& b) {
    a.cells_evaluated += b.cells_evaluated; a.clean_refs += b.clean_refs; a.dirty_occurrences += b.dirty_occurrences;
    a.i1 += b.i1; a.mag_dirty += b.mag_dirty; a.residual_a += b.residual_a; a.residual_b += b.residual_b;
    a.gathers += b.gathers; a.out_boxes += b.out_boxes; a.out_edges += b.out_edges; a.elements += b.elements;
    a.partial += b.partial; a.inlined += b.inlined; a.variants += b.variants; a.live_variants += b.live_variants;
    a.polys += b.polys; a.promoted_polys += b.promoted_polys; a.promoted_boxes += b.promoted_boxes;
    a.eval_polys += b.eval_polys; a.eval_tasks += b.eval_tasks; a.core_cells += b.core_cells; a.inlined_cells += b.inlined_cells;
    a.t_index += b.t_index; a.t_plan += b.t_plan; a.t_cmp += b.t_cmp; a.t_emit += b.t_emit;
}
}  // namespace

void plan_cache_drop(uint64_t uid) { plan_cache().drop(uid); if (uid == 0) flat_cache_drop(); }

TopoResult hier_topo(const Dag& g, int op, size_t max_elements, const TopoParam& P) {
    if (legacy_engine()) return hier_topo_legacy(g, op, max_elements, P);
    TopoResult R;
    R.cells.resize(g.cells.size());
    if (!topo_is_poly(op) && !topo_is_edge(op)) { R.error = "not a topological selector"; return R; }
    const double t0 = now();
    try {
        const int fr = flat_root(g, !topo_is_pred(op));
        if (fr >= 0) { flat_topo(g, fr, op, P, R); R.st.t_eval = now() - t0; return R; }
        ME e(g, 0, op, P, {}, max_elements);
        std::vector<OCell> oc;
        e.run(oc);
        topo_from(oc, e, R);
        R.st = e.st;
    } catch (const std::exception& ex) { R.error = ex.what(); }
    R.st.t_eval = now() - t0;
    return R;
}

// ---------------------------------------------------------------------------- Booleans
// op(A, B) is pointwise, so a Boolean needs no polygon identity: the atoms are the BOXES of an
// owner layer, and the only conflict is foreign B over an own A box that the cell's own B does
// not already cover there.  A pass lets every A box emit itself against its B view:
//     AND  one pass, A n view(B)   (either layer may own; the one with more geometry above the
//                                   leaves does, since geometry at the root has nothing foreign)
//     NOT  one pass, A - view(B)
//     XOR  two passes: (A - B) with A as owner, then (B - A) with B as owner
//     OR   two passes without any conflict: A, then B
// The passes are separate result hierarchies under the same root (cells of the second pass carry
// the suffix $B).  Overlaps between emitted boxes are allowed (region semantics).
TopoResult hier_bool_min(const Dag& g, int op, size_t max_elements, int and_owner) {
    TopoResult R;
    const size_t nc = g.cells.size();
    R.cells.resize(nc);
    if (op != OP_AND && op != OP_OR && op != OP_NOT && op != OP_XOR) { R.error = "not a Boolean"; return R; }
    const double t0 = now();
    try {
        struct Pass { int bop; bool swap; };
        std::vector<Pass> passes;
        if (op == OP_AND) {
            int own = and_owner;
            if (own != 0 && own != 1) {
                uint64_t na = 0, nb = 0;
                for (auto& c : g.cells) if (!c.pl.empty()) { na += c.a.size(); nb += c.b.size(); }
                own = na >= nb ? 0 : 1;
            }
            passes.push_back({ OP_AND, own == 1 });
        } else if (op == OP_NOT) passes.push_back({ OP_NOT, false });
        else if (op == OP_XOR) { passes.push_back({ OP_NOT, false }); passes.push_back({ OP_NOT, true }); }
        else { passes.push_back({ OP_OR, false }); passes.push_back({ OP_OR, true }); }
        for (size_t pi = 0; pi < passes.size(); ++pi) {
            ME e(g, 2, passes[pi].bop, TopoParam(), {}, max_elements, passes[pi].swap);
            std::vector<OCell> oc;
            e.run(oc);
            TopoResult P1;
            topo_from(oc, e, P1);
            if (pi == 0) { R.cells = std::move(P1.cells); R.st = e.st; continue; }
            // second pass: its cells follow the first pass's, its roots hang under the same roots
            const int off = (int)R.cells.size();
            for (size_t i = 0; i < P1.cells.size(); ++i) {
                TopoCell& t = P1.cells[i];
                for (auto& in : t.inst) in.cell += off;
                if (t.state == 2) t.name = (t.name.empty() ? g.cells[i < nc ? i : (size_t)t.src].name : t.name) + "$B";
                R.cells.push_back(std::move(t));
            }
            for (int r : e.roots) if (R.cells[(size_t)off + r].state == 2) {
                TopoCell& t = R.cells[r];
                if (t.state != 2) { t.state = 2; t.src = r; t.name = g.cells[r].name; }
                t.inst.push_back(TopoInst{ off + r, Xf{} });
            }
            add_stats(R.st, e.st);
        }
    } catch (const std::exception& ex) { R.error = ex.what(); }
    R.st.t_eval = now() - t0;
    return R;
}

DimResult hier_dim(const Dag& g, int op, const std::vector<int64_t>& ds, size_t max_elements) {
    if (legacy_engine()) return hier_dim_legacy(g, op, ds, max_elements);
    DimResult R; R.ds = ds;
    R.cells.resize(g.cells.size());
    if (op != D_WIDTH && op != D_SPACE && op != D_ENCL) { R.error = "not a dimensional check"; return R; }
    if (ds.empty()) { R.error = "no thresholds"; return R; }
    for (auto d : ds) if (d < 1) { R.error = "thresholds must be >= 1 dbu"; return R; }
    const double t0 = now();
    try {
        const int fr = flat_root(g, op == D_ENCL);
        if (fr >= 0) { flat_dim(g, fr, op, ds, R); R.st.t_eval = now() - t0; return R; }
        ME e(g, 1, op, TopoParam(), ds, max_elements);
        std::vector<OCell> oc;
        e.run(oc);
        R.cells.resize(oc.size());
        for (size_t i = 0; i < oc.size(); ++i) {
            OCell& o = oc[i]; DimCell& t = R.cells[i];
            if (!o.used) continue;
            t.res = std::move(o.res.dim); t.res.resize(ds.size());
            t.inst = std::move(o.inst); t.name = std::move(o.name); t.src = o.src; t.state = 2;
            for (auto& x : t.res) { e.st.out_boxes += x.h.size() + x.v.size(); e.st.out_edges += x.e.size(); }
        }
        R.st = e.st;
    } catch (const std::exception& ex) { R.error = ex.what(); }
    R.st.t_eval = now() - t0;
    return R;
}

}  // namespace hb
