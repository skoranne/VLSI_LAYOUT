// hier_group_rebuild.cpp -- Group-theoretic N x M x L (Cell x Layer x Placement) minimal geometry,
// D4 x Z^2 canonical cell quotienting, 2D lattice array synthesis, optimal hierarchy rebuild,
// hierarchical sliding-window CMP density, and vectorized multi-op batching (X = op Y).
#include "hier_group_rebuild.hpp"
#include "gpu_flat_kernel.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <map>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace hb {
namespace {

inline double now_sec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

inline uint64_t mix64(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

inline void hash_combine(uint64_t& h1, uint64_t& h2, uint64_t v) {
    h1 = mix64(h1 ^ (v + 0x9e3779b97f4a7c15ULL));
    h2 = mix64(h2 * 1315423911ULL ^ v ^ (h1 >> 17));
}

inline bool box_less(const Box& a, const Box& b) {
    if (a.y1 != b.y1) return a.y1 < b.y1;
    if (a.x1 != b.x1) return a.x1 < b.x1;
    if (a.y2 != b.y2) return a.y2 < b.y2;
    return a.x2 < b.x2;
}

inline bool edge_less(const Edge& a, const Edge& b) {
    if (a.side != b.side) return a.side < b.side;
    if (a.y1 != b.y1) return a.y1 < b.y1;
    if (a.x1 != b.x1) return a.x1 < b.x1;
    if (a.y2 != b.y2) return a.y2 < b.y2;
    return a.x2 < b.x2;
}

inline bool inst_less(const TopoInst& a, const TopoInst& b) {
    auto key = [](const TopoInst& x) {
        return std::make_tuple(x.cell, x.t.orient(), x.t.m, x.t.tx, x.t.ty,
                               x.cols, x.rows, x.ux, x.uy, x.vx, x.vy);
    };
    return key(a) < key(b);
}

// Normalize an array placement so step vectors point canonically forward and u <= v when both > 1.
static TopoInst normalize_array_inst(TopoInst in) {
    if (in.cols <= 1) { in.cols = 1; in.ux = 0; in.uy = 0; }
    if (in.rows <= 1) { in.rows = 1; in.vx = 0; in.vy = 0; }
    if (in.cols > 1 && (in.ux < 0 || (in.ux == 0 && in.uy < 0))) {
        in.t.tx += (in.cols - 1) * in.ux;
        in.t.ty += (in.cols - 1) * in.uy;
        in.ux = -in.ux; in.uy = -in.uy;
    }
    if (in.rows > 1 && (in.vx < 0 || (in.vx == 0 && in.vy < 0))) {
        in.t.tx += (in.rows - 1) * in.vx;
        in.t.ty += (in.rows - 1) * in.vy;
        in.vx = -in.vx; in.vy = -in.vy;
    }
    if (in.cols > 1 && in.rows > 1) {
        if (std::make_pair(in.uy, in.ux) > std::make_pair(in.vy, in.vx)) {
            std::swap(in.cols, in.rows);
            std::swap(in.ux, in.vx);
            std::swap(in.uy, in.vy);
        }
    } else if (in.cols == 1 && in.rows > 1) {
        std::swap(in.cols, in.rows);
        std::swap(in.ux, in.vx);
        std::swap(in.uy, in.vy);
    }
    return in;
}

// Lexicographic comparison of two canonicalized cell payloads (boxes, edges, insts).
struct CellForm {
    std::vector<Box> boxes;
    std::vector<Edge> edges;
    std::vector<TopoInst> inst;
    int sym = 0;
    int64_t ox = 0, oy = 0;
    CanonKey key;

    bool operator<(const CellForm& o) const {
        if (boxes.size() != o.boxes.size()) return boxes.size() < o.boxes.size();
        for (size_t i = 0; i < boxes.size(); ++i) {
            if (boxes[i].x1 != o.boxes[i].x1 || boxes[i].y1 != o.boxes[i].y1 ||
                boxes[i].x2 != o.boxes[i].x2 || boxes[i].y2 != o.boxes[i].y2)
                return box_less(boxes[i], o.boxes[i]);
        }
        if (edges.size() != o.edges.size()) return edges.size() < o.edges.size();
        for (size_t i = 0; i < edges.size(); ++i) {
            if (!(edges[i] == o.edges[i])) return edge_less(edges[i], o.edges[i]);
        }
        if (inst.size() != o.inst.size()) return inst.size() < o.inst.size();
        for (size_t i = 0; i < inst.size(); ++i) {
            if (inst_less(inst[i], o.inst[i])) return true;
            if (inst_less(o.inst[i], inst[i])) return false;
        }
        return false;
    }
    bool exact_eq(const CellForm& o) const {
        if (boxes.size() != o.boxes.size() || edges.size() != o.edges.size() || inst.size() != o.inst.size())
            return false;
        for (size_t i = 0; i < boxes.size(); ++i)
            if (boxes[i].x1 != o.boxes[i].x1 || boxes[i].y1 != o.boxes[i].y1 ||
                boxes[i].x2 != o.boxes[i].x2 || boxes[i].y2 != o.boxes[i].y2) return false;
        for (size_t i = 0; i < edges.size(); ++i)
            if (!(edges[i] == o.edges[i])) return false;
        for (size_t i = 0; i < inst.size(); ++i) {
            const auto& a = inst[i]; const auto& b = o.inst[i];
            if (a.cell != b.cell || !(a.t == b.t) || a.cols != b.cols || a.rows != b.rows ||
                a.ux != b.ux || a.uy != b.uy || a.vx != b.vx || a.vy != b.vy) return false;
        }
        return true;
    }
};

static CanonKey compute_form_key(const std::vector<Box>& b, const std::vector<Edge>& e, const std::vector<TopoInst>& in) {
    CanonKey k;
    k.h1 = 0x243f6a8885a308d3ULL; k.h2 = 0x13198a2e03707344ULL;
    k.nbox = (uint32_t)b.size(); k.nedge = (uint32_t)e.size(); k.ninst = (uint32_t)in.size();
    hash_combine(k.h1, k.h2, k.nbox);
    hash_combine(k.h1, k.h2, k.nedge);
    hash_combine(k.h1, k.h2, k.ninst);
    for (const auto& x : b) {
        hash_combine(k.h1, k.h2, (uint64_t)x.x1);
        hash_combine(k.h1, k.h2, (uint64_t)x.y1);
        hash_combine(k.h1, k.h2, (uint64_t)x.x2);
        hash_combine(k.h1, k.h2, (uint64_t)x.y2);
    }
    for (const auto& x : e) {
        hash_combine(k.h1, k.h2, (uint64_t)x.x1);
        hash_combine(k.h1, k.h2, (uint64_t)x.y1);
        hash_combine(k.h1, k.h2, (uint64_t)x.x2);
        hash_combine(k.h1, k.h2, (uint64_t)x.y2);
        hash_combine(k.h1, k.h2, (uint64_t)x.side);
    }
    for (const auto& x : in) {
        hash_combine(k.h1, k.h2, (uint64_t)x.cell);
        hash_combine(k.h1, k.h2, (uint64_t)x.t.orient());
        hash_combine(k.h1, k.h2, (uint64_t)x.t.m);
        hash_combine(k.h1, k.h2, (uint64_t)x.t.tx);
        hash_combine(k.h1, k.h2, (uint64_t)x.t.ty);
        hash_combine(k.h1, k.h2, (uint64_t)x.cols);
        hash_combine(k.h1, k.h2, (uint64_t)x.rows);
        hash_combine(k.h1, k.h2, (uint64_t)x.ux);
        hash_combine(k.h1, k.h2, (uint64_t)x.uy);
        hash_combine(k.h1, k.h2, (uint64_t)x.vx);
        hash_combine(k.h1, k.h2, (uint64_t)x.vy);
    }
    return k;
}

static CellForm canonicalize_cell_d4(const TopoCell& C) {
    // Evaluate all 8 symmetries of D4 and pick the lexicographically minimum canonical form shifted to (0,0).
    // g_canon maps canonical -> original: g_canon = g_s^{-1} o tr(ox, oy).
    CellForm best;
    bool has_best = false;
    // Pre-merge input boxes once so symmetry transforms operate on canonical disjoint boxes.
    const std::vector<Box> base_b = C.region.empty() ? std::vector<Box>{} : region_merge(C.region);
    const std::vector<Edge> base_e = C.edges.empty() ? std::vector<Edge>{} : edges_canon(C.edges);
    for (int s = 0; s < 8; ++s) {
        const Xf gs = d4_xf(s, 0, 0);
        CellForm f;
        f.sym = s;
        if (!base_b.empty()) {
            std::vector<Box> tb; tb.reserve(base_b.size());
            for (const auto& b : base_b) tb.push_back(gs.apply(b));
            // 90/270-deg rotations change horizontal slice cuts -> re-canonicalize!
            f.boxes = ((s & 1) != 0) ? region_merge(tb) : std::move(tb);
            std::sort(f.boxes.begin(), f.boxes.end(), box_less);
        }
        if (!base_e.empty()) {
            std::vector<Edge> te; te.reserve(base_e.size());
            for (const auto& e : base_e) te.push_back(xf_edge(gs, e));
            f.edges = edges_canon(std::move(te));
            std::sort(f.edges.begin(), f.edges.end(), edge_less);
        }
        if (!C.inst.empty()) {
            f.inst.reserve(C.inst.size());
            for (const auto& in : C.inst) {
                TopoInst ni = in;
                ni.t = gs.compose(in.t);
                int64_t zx, zy, ux, uy, vx, vy;
                gs.apply(0, 0, zx, zy);
                gs.apply(in.ux, in.uy, ux, uy);
                gs.apply(in.vx, in.vy, vx, vy);
                ni.ux = ux - zx; ni.uy = uy - zy;
                ni.vx = vx - zx; ni.vy = vy - zy;
                f.inst.push_back(normalize_array_inst(ni));
            }
            std::sort(f.inst.begin(), f.inst.end(), inst_less);
        }
        // Compute translation-invariant anchor (ox, oy) = min corner across boxes, edges, and inst origins
        int64_t ox = INT64_MAX, oy = INT64_MAX;
        for (const auto& b : f.boxes) { ox = std::min(ox, b.x1); oy = std::min(oy, b.y1); }
        for (const auto& e : f.edges) { ox = std::min(ox, e.x1); oy = std::min(oy, e.y1); }
        for (const auto& in : f.inst) { ox = std::min(ox, in.t.tx); oy = std::min(oy, in.t.ty); }
        if (ox == INT64_MAX) { ox = 0; oy = 0; }
        f.ox = ox; f.oy = oy;
        for (auto& b : f.boxes) { b.x1 -= ox; b.x2 -= ox; b.y1 -= oy; b.y2 -= oy; }
        for (auto& e : f.edges) { e.x1 -= ox; e.x2 -= ox; e.y1 -= oy; e.y2 -= oy; }
        for (auto& in : f.inst) { in.t.tx -= ox; in.t.ty -= oy; }
        std::sort(f.inst.begin(), f.inst.end(), inst_less);
        if (!has_best || f < best) {
            best = std::move(f);
            has_best = true;
        }
    }
    best.key = compute_form_key(best.boxes, best.edges, best.inst);
    return best;
}

// Compute exact perimeter and maximal edges of a single 4-connected polygon's disjoint canonical boxes.
static void poly_metrics(const std::vector<Box>& pboxes, int64_t& area_out, int64_t& perim_out,
                         int64_t& bmin_out, int64_t& bmax_out, bool& is_rect_out,
                         std::vector<Edge>* edges_out) {
    int64_t area = 0;
    Box bb = pboxes[0];
    for (const auto& b : pboxes) {
        area += (b.x2 - b.x1) * (b.y2 - b.y1);
        bb = hull(bb, b);
    }
    const int64_t bw = bb.x2 - bb.x1, bh = bb.y2 - bb.y1;
    area_out = area;
    bmin_out = std::min(bw, bh);
    bmax_out = std::max(bw, bh);
    is_rect_out = (area == bw * bh);
    if (is_rect_out && !edges_out) {
        perim_out = 2 * (bw + bh);
        return;
    }
    // Extract exact boundary segments from disjoint canonical boxes by cancelling shared segments.
    // Horizontal edges per y: (x1, x2, side 0=bottom/above, 1=top/below); Vertical per x: (y1, y2, side 2=left/right, 3=right/left).
    struct Seg { int64_t a, b; int side; };
    std::map<int64_t, std::vector<Seg>> hmap, vmap;
    for (const auto& b : pboxes) {
        hmap[b.y1].push_back({ b.x1, b.x2, 0 });
        hmap[b.y2].push_back({ b.x1, b.x2, 1 });
        vmap[b.x1].push_back({ b.y1, b.y2, 2 });
        vmap[b.x2].push_back({ b.y1, b.y2, 3 });
    }
    int64_t perim = 0;
    auto sweep_1d = [&](std::map<int64_t, std::vector<Seg>>& mp, bool horiz) {
        for (auto& kv : mp) {
            const int64_t coord = kv.first;
            std::vector<std::pair<int64_t, int>> ev;
            ev.reserve(kv.second.size() * 2);
            for (const auto& s : kv.second) {
                const int d = (s.side == 0 || s.side == 2) ? +1 : -1;
                ev.push_back({ s.a, +d });
                ev.push_back({ s.b, -d });
            }
            std::sort(ev.begin(), ev.end());
            int cur = 0;
            for (size_t i = 0; i < ev.size(); ) {
                const int64_t p = ev[i].first;
                while (i < ev.size() && ev[i].first == p) { cur += ev[i].second; ++i; }
                if (i < ev.size() && cur != 0) {
                    const int64_t pn = ev[i].first;
                    if (pn > p) {
                        perim += (pn - p);
                        if (edges_out) {
                            if (horiz) edges_out->push_back(Edge{ p, coord, pn, coord, cur > 0 ? 0 : 1 });
                            else       edges_out->push_back(Edge{ coord, p, coord, pn, cur > 0 ? 2 : 3 });
                        }
                    }
                }
            }
        }
    };
    sweep_1d(hmap, true);
    sweep_1d(vmap, false);
    perim_out = perim;
    if (edges_out) *edges_out = edges_canon(std::move(*edges_out));
}

static bool eval_poly_pred(const PredSpec& sp, int64_t area, int64_t perim,
                           int64_t bmin, int64_t bmax, bool is_rect) {
    bool ok = false;
    switch (sp.op) {
        case T_AREA:          ok = (area >= sp.lo && area < sp.hi); break;
        case T_NOT_AREA:      ok = !(area >= sp.lo && area < sp.hi); break;
        case T_PERIMETER:     ok = (perim >= sp.lo && perim < sp.hi); break;
        case T_NOT_PERIMETER: ok = !(perim >= sp.lo && perim < sp.hi); break;
        case T_BBOX_MIN:      ok = (bmin >= sp.lo && bmin < sp.hi); break;
        case T_NOT_BBOX_MIN:  ok = !(bmin >= sp.lo && bmin < sp.hi); break;
        case T_BBOX_MAX:      ok = (bmax >= sp.lo && bmax < sp.hi); break;
        case T_NOT_BBOX_MAX:  ok = !(bmax >= sp.lo && bmax < sp.hi); break;
        case T_RECT:          ok = is_rect; break;
        case T_NOT_RECT:      ok = !is_rect; break;
        default: break;
    }
    return ok;
}

}  // namespace

// ---- D4 x Z^2 primitives ----
Xf d4_xf(int sym, int64_t tx, int64_t ty) {
    const int rot = sym & 3;
    const bool mir = ((sym >> 2) & 1) != 0;
    // Apply mirror_x (y -> -y) first, then CCW rot by 90*rot
    static const int R[4][4] = {
        {  1,  0,  0,  1 },  // 0
        {  0, -1,  1,  0 },  // 90
        { -1,  0,  0, -1 },  // 180
        {  0,  1, -1,  0 }   // 270
    };
    int a = R[rot][0], b = R[rot][1], c = R[rot][2], d = R[rot][3];
    if (mir) { b = -b; d = -d; }
    return Xf{ a, b, c, d, 1, tx, ty };
}

int d4_of_xf(const Xf& t) {
    if (t.m != 1) return -1;
    for (int s = 0; s < 8; ++s) {
        Xf d = d4_xf(s, 0, 0);
        if (d.a == t.a && d.b == t.b && d.c == t.c && d.d == t.d) return s;
    }
    return -1;
}

Box d4_apply_box(int sym, const Box& b) { return d4_xf(sym, 0, 0).apply(b); }
Edge d4_apply_edge(int sym, const Edge& e) { return xf_edge(d4_xf(sym, 0, 0), e); }

CanonBoxes d4_canonicalize_boxes(const std::vector<Box>& in_boxes, bool compute_pnum) {
    CanonBoxes out;
    if (in_boxes.empty()) {
        out.key = compute_form_key({}, {}, {});
        return out;
    }
    TopoCell dummy;
    dummy.region = in_boxes;
    CellForm f = canonicalize_cell_d4(dummy);
    out.boxes = std::move(f.boxes);
    // g_to_orig = g_s^{-1} o tr(ox, oy)
    out.g_to_orig = d4_xf(f.sym, 0, 0).inverse().compose(Xf{ 1, 0, 0, 1, 1, f.ox, f.oy });
    out.key = f.key;
    if (compute_pnum && !out.boxes.empty()) {
        int nc = 0;
        (void)pnum_components(out.boxes, nc);
        out.npoly = (uint64_t)nc;
    }
    return out;
}

// ---- N x M x L Cartesian Cell x Layer Product Table ----
GroupProductTable GroupProductTable::build(size_t n_cells, size_t n_layers,
                                           const std::vector<std::vector<std::vector<Box>>>& cell_layer_boxes,
                                           uint64_t total_placements) {
    const double t0 = now_sec();
    GroupProductTable tbl;
    tbl.n_cells = n_cells;
    tbl.n_layers = n_layers;
    tbl.entries.resize(n_cells * n_layers);
    tbl.st.n_cells = n_cells;
    tbl.st.n_layers = n_layers;
    tbl.st.n_placements = total_placements;

    std::unordered_map<CanonKey, std::vector<int>, CanonKeyHash> buckets;
    for (size_t c = 0; c < n_cells; ++c) {
        for (size_t l = 0; l < n_layers; ++l) {
            auto& ent = tbl.entries[c * n_layers + l];
            ent.cell = (int)c;
            ent.layer = (int)l;
            if (c >= cell_layer_boxes.size() || l >= cell_layer_boxes[c].size() || cell_layer_boxes[c][l].empty())
                continue;
            CanonBoxes cb = d4_canonicalize_boxes(cell_layer_boxes[c][l], true);
            if (cb.boxes.empty()) continue;
            tbl.st.nonempty_pairs++;
            tbl.st.total_local_boxes += cb.boxes.size();
            tbl.st.total_local_polys += cb.npoly;
            ent.nboxes = cb.boxes.size();
            ent.npoly = cb.npoly;
            ent.g_to_cell = cb.g_to_orig;
            bbox_of(cell_layer_boxes[c][l], ent.bbox);

            int oid = -1;
            auto it = buckets.find(cb.key);
            if (it != buckets.end()) {
                for (int cand : it->second) {
                    const auto& ob = tbl.orbits[(size_t)cand].boxes;
                    if (ob.size() == cb.boxes.size()) {
                        bool eq = true;
                        for (size_t i = 0; i < ob.size(); ++i) {
                            if (ob[i].x1 != cb.boxes[i].x1 || ob[i].y1 != cb.boxes[i].y1 ||
                                ob[i].x2 != cb.boxes[i].x2 || ob[i].y2 != cb.boxes[i].y2) { eq = false; break; }
                        }
                        if (eq) { oid = cand; break; }
                    }
                }
            }
            if (oid < 0) {
                oid = (int)tbl.orbits.size();
                tbl.st.unique_orbit_boxes += cb.boxes.size();
                buckets[cb.key].push_back(oid);
                tbl.orbits.push_back(std::move(cb));
            }
            ent.orbit_id = oid;
        }
    }
    tbl.st.unique_orbits = tbl.orbits.size();
    tbl.st.t_build = now_sec() - t0;
    return tbl;
}

// ---- 2D Placement Lattice Array Synthesis ----
uint64_t synthesize_2d_arrays(std::vector<TopoInst>& inst, uint64_t& n_arrays_out) {
    n_arrays_out = 0;
    if (inst.size() < 2) return 0;
    // Partition into existing arrays (kept as-is) and single placements grouped by (cell, orient, mag).
    struct GroupKey {
        int cell; int orient; int64_t m;
        bool operator<(const GroupKey& o) const {
            return std::tie(cell, orient, m) < std::tie(o.cell, o.orient, o.m);
        }
    };
    std::vector<TopoInst> out;
    out.reserve(inst.size());
    std::map<GroupKey, std::vector<TopoInst>> groups;
    for (const auto& in : inst) {
        if (in.cols * in.rows > 1) {
            out.push_back(normalize_array_inst(in));
        } else {
            groups[{ in.cell, in.t.orient(), in.t.m }].push_back(in);
        }
    }
    uint64_t collapsed = 0;
    std::vector<std::vector<TopoInst>*> gvecs;
    gvecs.reserve(groups.size());
    for (auto& kv : groups) gvecs.push_back(&kv.second);
    struct GOut { std::vector<TopoInst> out; uint64_t arrs = 0, col = 0; };
    std::vector<GOut> gouts(gvecs.size());
    detail::par_for(gvecs.size(), gvecs.size() >= 4 && inst.size() >= 8192, 1, [&](size_t gi) {
        auto& vec = *gvecs[gi];
        auto& go = gouts[gi];
        if (vec.size() < 2) {
            go.out.push_back(vec[0]);
            return;
        }
        // Sort by (ty, tx) to discover exact horizontal/general 1D runs, then stack matching runs into 2D lattices.
        std::sort(vec.begin(), vec.end(), [](const TopoInst& a, const TopoInst& b) {
            if (a.t.ty != b.t.ty) return a.t.ty < b.t.ty;
            return a.t.tx < b.t.tx;
        });
        // Preserve exact multiplicity: deduplicate only by position index in `used`.
        const size_t n = vec.size();
        // Fast map from (tx, ty) -> queue of unused indices (handles duplicate placements cleanly).
        struct PtHash {
            size_t operator()(const std::pair<int64_t, int64_t>& p) const {
                return (size_t)(mix64((uint64_t)p.first) ^ (mix64((uint64_t)p.second) * 0x9e3779b97f4a7c15ULL));
            }
        };
        std::unordered_map<std::pair<int64_t, int64_t>, std::vector<size_t>, PtHash> pos_idx;
        pos_idx.reserve(n * 2);
        for (size_t i = 0; i < n; ++i) pos_idx[{ vec[i].t.tx, vec[i].t.ty }].push_back(i);
        std::vector<char> used(n, 0);
        auto take_at = [&](int64_t x, int64_t y, size_t& idx_out) -> bool {
            auto it = pos_idx.find({ x, y });
            if (it == pos_idx.end()) return false;
            for (size_t idx : it->second) {
                if (!used[idx]) { idx_out = idx; return true; }
            }
            return false;
        };

        // Step 1: Extract maximal 1D rows along X (same ty, constant positive dx).
        struct RowRun { int64_t x0, y0, dx; int64_t cols; Xf t0; int cell; };
        std::vector<RowRun> runs;
        std::vector<size_t> leftovers;
        for (size_t i = 0; i < n; ++i) {
            if (used[i]) continue;
            int64_t best_dx = 0;
            int64_t best_len = 1;
            int checked = 0;
            for (size_t j = i + 1; j < n && vec[j].t.ty == vec[i].t.ty && checked < 8; ++j) {
                if (used[j]) continue;
                const int64_t dx = vec[j].t.tx - vec[i].t.tx;
                if (dx <= 0) continue;
                ++checked;
                int64_t len = 1;
                size_t dummy = 0;
                while (take_at(vec[i].t.tx + len * dx, vec[i].t.ty, dummy)) ++len;
                if (len > best_len) { best_len = len; best_dx = dx; }
            }
            if (best_len >= 2) {
                used[i] = 1;
                for (int64_t k = 1; k < best_len; ++k) {
                    size_t idx = 0;
                    take_at(vec[i].t.tx + k * best_dx, vec[i].t.ty, idx);
                    used[idx] = 1;
                }
                runs.push_back(RowRun{ vec[i].t.tx, vec[i].t.ty, best_dx, best_len, vec[i].t, vec[i].cell });
            } else {
                leftovers.push_back(i);
            }
        }
        // Step 2: Stack congruent 1D runs (same x0, dx, cols) into 2D lattices along constant dy!
        std::vector<char> rused(runs.size(), 0);
        std::map<std::tuple<int64_t, int64_t, int64_t>, std::vector<size_t>> rgrp;
        for (size_t i = 0; i < runs.size(); ++i)
            rgrp[{ runs[i].x0, runs[i].dx, runs[i].cols }].push_back(i);
        for (auto& rg : rgrp) {
            auto& idxs = rg.second;
            std::sort(idxs.begin(), idxs.end(), [&](size_t a, size_t b) { return runs[a].y0 < runs[b].y0; });
            std::unordered_map<int64_t, std::vector<size_t>> ym;
            for (size_t ri : idxs) ym[runs[ri].y0].push_back(ri);
            for (size_t a = 0; a < idxs.size(); ++a) {
                const size_t ri = idxs[a];
                if (rused[ri]) continue;
                int64_t best_dy = 0, best_rows = 1;
                int chk = 0;
                for (size_t b = a + 1; b < idxs.size() && chk < 8; ++b) {
                    const size_t rj = idxs[b];
                    if (rused[rj]) continue;
                    const int64_t dy = runs[rj].y0 - runs[ri].y0;
                    if (dy <= 0) continue;
                    ++chk;
                    int64_t rc = 1;
                    while (true) {
                        auto it = ym.find(runs[ri].y0 + rc * dy);
                        if (it == ym.end()) break;
                        bool found = false;
                        for (size_t cand : it->second) if (!rused[cand]) { found = true; break; }
                        if (!found) break;
                        ++rc;
                    }
                    if (rc > best_rows) { best_rows = rc; best_dy = dy; }
                }
                rused[ri] = 1;
                for (int64_t r = 1; r < best_rows; ++r) {
                    for (size_t cand : ym[runs[ri].y0 + r * best_dy]) {
                        if (!rused[cand]) { rused[cand] = 1; break; }
                    }
                }
                TopoInst arr;
                arr.cell = runs[ri].cell;
                arr.t = runs[ri].t0;
                arr.cols = runs[ri].cols;
                arr.rows = best_rows;
                arr.ux = runs[ri].dx; arr.uy = 0;
                arr.vx = 0; arr.vy = best_rows > 1 ? best_dy : 0;
                go.out.push_back(normalize_array_inst(arr));
                ++go.arrs;
                go.col += (uint64_t)(arr.cols * arr.rows - 1);
            }
        }
        // Step 3: For remaining singletons, discover vertical 1D columns (same tx, constant dy).
        if (leftovers.size() >= 2) {
            std::sort(leftovers.begin(), leftovers.end(), [&](size_t a, size_t b) {
                if (vec[a].t.tx != vec[b].t.tx) return vec[a].t.tx < vec[b].t.tx;
                return vec[a].t.ty < vec[b].t.ty;
            });
            for (size_t li = 0; li < leftovers.size(); ++li) {
                const size_t i = leftovers[li];
                if (used[i]) continue;
                int64_t best_dy = 0, best_len = 1;
                int chk = 0;
                for (size_t lj = li + 1; lj < leftovers.size() && vec[leftovers[lj]].t.tx == vec[i].t.tx && chk < 8; ++lj) {
                    const size_t j = leftovers[lj];
                    if (used[j]) continue;
                    const int64_t dy = vec[j].t.ty - vec[i].t.ty;
                    if (dy <= 0) continue;
                    ++chk;
                    int64_t len = 1;
                    size_t dummy = 0;
                    while (take_at(vec[i].t.tx, vec[i].t.ty + len * dy, dummy)) ++len;
                    if (len > best_len) { best_len = len; best_dy = dy; }
                }
                if (best_len >= 2) {
                    used[i] = 1;
                    for (int64_t k = 1; k < best_len; ++k) {
                        size_t idx = 0;
                        take_at(vec[i].t.tx, vec[i].t.ty + k * best_dy, idx);
                        used[idx] = 1;
                    }
                    TopoInst arr;
                    arr.cell = vec[i].cell;
                    arr.t = vec[i].t;
                    arr.cols = best_len; arr.rows = 1;
                    arr.ux = 0; arr.uy = best_dy;
                    go.out.push_back(normalize_array_inst(arr));
                    ++go.arrs;
                    go.col += (uint64_t)(best_len - 1);
                } else {
                    used[i] = 1;
                    go.out.push_back(vec[i]);
                }
            }
        } else {
            for (size_t i : leftovers) {
                if (!used[i]) { used[i] = 1; go.out.push_back(vec[i]); }
            }
        }
    });
    for (auto& go : gouts) {
        out.insert(out.end(), go.out.begin(), go.out.end());
        n_arrays_out += go.arrs;
        collapsed += go.col;
    }
    inst.swap(out);
    return collapsed;
}

// ---- Optimal Hierarchy Rebuild ----
RebuildStats rebuild_optimal_hierarchy(TopoResult& r, const std::vector<int>& roots, const RebuildOpts& opts) {
    const double t0 = now_sec();
    RebuildStats st;
    const size_t nc = r.cells.size();
    if (nc == 0) return st;

    // Optional pre-rebuild flat oracle snapshot for correct-by-construction verification
    std::vector<TopoOut> before_flat;
    if (opts.verify_exact) {
        before_flat.resize(roots.size());
        for (size_t ri = 0; ri < roots.size(); ++ri) {
            bool ovf = false;
            before_flat[ri] = flatten_topo(r, roots[ri], 20000000, ovf);
            if (ovf) { before_flat.clear(); break; }
        }
    }

    auto count_stats = [&](uint64_t& c_cnt, uint64_t& i_cnt, uint64_t& b_cnt) {
        c_cnt = i_cnt = b_cnt = 0;
        for (const auto& c : r.cells) {
            if (c.state != 2) continue;
            ++c_cnt; i_cnt += c.inst.size(); b_cnt += c.region.size() + c.edges.size();
        }
    };
    count_stats(st.cells_before, st.inst_before, st.boxes_before);

    std::vector<char> is_root(nc, 0);
    for (int rt : roots) if (rt >= 0 && (size_t)rt < nc) is_root[(size_t)rt] = 1;

    // Compute reachable bottom-up topological order from roots
    std::vector<char> vis(nc, 0);
    std::vector<int> topo;
    topo.reserve(nc);
    std::function<void(int)> dfs = [&](int c) {
        if (c < 0 || (size_t)c >= nc || vis[(size_t)c] || r.cells[(size_t)c].state != 2) return;
        vis[(size_t)c] = 1;
        for (const auto& in : r.cells[(size_t)c].inst) dfs(in.cell);
        topo.push_back(c);
    };
    for (int rt : roots) dfs(rt);

    // Pass 1: Bottom-up D4 x Z^2 Isomorphic Cell Quotienting + Pass 2: 2D Lattice Array Synthesis
    std::vector<int> remap(nc, -1);
    std::vector<Xf> remap_g(nc);          // maps canonical cell -> original cell c
    std::vector<CellForm> canon_forms(nc);
    std::unordered_map<CanonKey, std::vector<int>, CanonKeyHash> buckets;

    for (int c : topo) {
        TopoCell& C = r.cells[(size_t)c];
        // Rewrite child placements through already-remapped bottom-up children
        std::vector<TopoInst> new_inst;
        new_inst.reserve(C.inst.size());
        for (auto in : C.inst) {
            if (in.cell < 0 || (size_t)in.cell >= nc) continue;
            const int target = remap[(size_t)in.cell];
            if (target < 0) continue;     // empty child pruned!
            in.t = in.t.compose(remap_g[(size_t)in.cell]);
            in.cell = target;
            new_inst.push_back(in);
        }
        C.inst.swap(new_inst);
        if (opts.synth_arrays && C.inst.size() >= 2) {
            uint64_t na = 0;
            st.inst_collapsed += synthesize_2d_arrays(C.inst, na);
            st.arrays_synthesized += na;
        }
        // Empty non-root cells disappear cleanly
        if (!is_root[(size_t)c] && C.region.empty() && C.edges.empty() && C.inst.empty()) {
            C.state = 0;
            remap[(size_t)c] = -1;
            continue;
        }
        if (!opts.dedup_d4 || is_root[(size_t)c]) {
            remap[(size_t)c] = c;
            remap_g[(size_t)c] = Xf{};
            continue;
        }
        // Canonicalize cell c under D4 x Z^2 and merge if isomorphic to an existing canonical cell
        CellForm cf = canonicalize_cell_d4(C);
        const Xf g_to_orig = d4_xf(cf.sym, 0, 0).inverse().compose(Xf{ 1, 0, 0, 1, 1, cf.ox, cf.oy });
        int found = -1;
        auto it = buckets.find(cf.key);
        if (it != buckets.end()) {
            for (int rep : it->second) {
                if (canon_forms[(size_t)rep].exact_eq(cf)) { found = rep; break; }
            }
        }
        if (found >= 0) {
            // Merge cell c into canonical representative `found`!
            remap[(size_t)c] = found;
            remap_g[(size_t)c] = g_to_orig;
            C.region.clear(); C.edges.clear(); C.inst.clear(); C.state = 0;
            ++st.iso_merged;
        } else {
            // Store canonicalized geometry inside representative cell `c` itself so all references compose cleanly!
            C.region = cf.boxes;
            C.edges = cf.edges;
            C.inst = cf.inst;
            remap[(size_t)c] = c;
            remap_g[(size_t)c] = g_to_orig;
            buckets[cf.key].push_back(c);
            canon_forms[(size_t)c] = std::move(cf);
        }
    }

    // Pass 3: MDL cost-guided singleton inlining (non-root cells referenced once as a non-array placement)
    if (opts.mdl_inline) {
        std::vector<uint64_t> refs(nc, 0);
        for (const auto& c : r.cells) {
            if (c.state != 2) continue;
            for (const auto& in : c.inst) {
                if (in.cell >= 0 && (size_t)in.cell < nc)
                    refs[(size_t)in.cell] += (uint64_t)(in.cols * in.rows);
            }
        }
        for (int c : topo) {
            TopoCell& C = r.cells[(size_t)c];
            if (C.state != 2 || C.inst.empty()) continue;
            std::vector<TopoInst> keep;
            keep.reserve(C.inst.size());
            bool changed = false;
            for (const auto& in : C.inst) {
                if (in.cell < 0 || (size_t)in.cell >= nc) continue;
                TopoCell& X = r.cells[(size_t)in.cell];
                if (X.state != 2) continue;
                const bool can_inline = !is_root[(size_t)in.cell] && refs[(size_t)in.cell] == 1 &&
                                        in.cols == 1 && in.rows == 1 && in.t.m == 1;
                if (!can_inline) { keep.push_back(in); continue; }
                // MDL check: removing 1 cell + 1 inst saves w_cell + w_inst (exact same boxes/sub-insts)
                if (opts.w_cell + opts.w_inst > 0.0) {
                    changed = true;
                    ++st.cells_inlined;
                    for (const auto& b : X.region) C.region.push_back(in.t.apply(b));
                    for (const auto& e : X.edges)  C.edges.push_back(xf_edge(in.t, e));
                    C.npoly += X.npoly;
                    for (auto ci : X.inst) {
                        ci.t = in.t.compose(ci.t);
                        int64_t zx, zy, ux, uy, vx, vy;
                        in.t.apply(0, 0, zx, zy);
                        in.t.apply(ci.ux, ci.uy, ux, uy);
                        in.t.apply(ci.vx, ci.vy, vx, vy);
                        ci.ux = ux - zx; ci.uy = uy - zy;
                        ci.vx = vx - zx; ci.vy = vy - zy;
                        keep.push_back(normalize_array_inst(ci));
                    }
                    X.region.clear(); X.edges.clear(); X.inst.clear(); X.state = 0;
                } else {
                    keep.push_back(in);
                }
            }
            if (changed) {
                C.inst.swap(keep);
                if (!C.region.empty()) C.region = region_merge(C.region);
                if (!C.edges.empty())  C.edges = edges_canon(std::move(C.edges));
                if (opts.synth_arrays && C.inst.size() >= 2) {
                    uint64_t na = 0;
                    st.inst_collapsed += synthesize_2d_arrays(C.inst, na);
                    st.arrays_synthesized += na;
                }
            }
        }
    }

    count_stats(st.cells_after, st.inst_after, st.boxes_after);
    if (opts.verify_exact && !before_flat.empty()) {
        st.verified = true;
        st.verify_ok = true;
        for (size_t ri = 0; ri < roots.size(); ++ri) {
            bool ovf = false;
            TopoOut af = flatten_topo(r, roots[ri], 20000000, ovf);
            if (ovf || af.region.size() != before_flat[ri].region.size() ||
                af.edges.size() != before_flat[ri].edges.size()) {
                st.verify_ok = false; break;
            }
            for (size_t i = 0; i < af.region.size(); ++i) {
                const auto& a = af.region[i]; const auto& b = before_flat[ri].region[i];
                if (a.x1 != b.x1 || a.y1 != b.y1 || a.x2 != b.x2 || a.y2 != b.y2) { st.verify_ok = false; break; }
            }
            for (size_t i = 0; i < af.edges.size() && st.verify_ok; ++i)
                if (!(af.edges[i] == before_flat[ri].edges[i])) { st.verify_ok = false; break; }
        }
    }
    st.t_rebuild = now_sec() - t0;
    return st;
}

// ---- Hierarchical Sliding-Window CMP Density ----
static void accumulate_box_grid(const Box& b, int64_t ox, int64_t oy, int64_t step,
                                int64_t nx, int64_t ny, std::vector<int64_t>& grid) {
    if (!okb(b)) return;
    int64_t gx0 = (b.x1 - ox) / step; if (b.x1 < ox && (b.x1 - ox) % step != 0) --gx0;
    int64_t gx1 = (b.x2 - 1 - ox) / step; if (b.x2 - 1 < ox && (b.x2 - 1 - ox) % step != 0) --gx1;
    int64_t gy0 = (b.y1 - oy) / step; if (b.y1 < oy && (b.y1 - oy) % step != 0) --gy0;
    int64_t gy1 = (b.y2 - 1 - oy) / step; if (b.y2 - 1 < oy && (b.y2 - 1 - oy) % step != 0) --gy1;
    gx0 = std::max<int64_t>(0, gx0); gx1 = std::min<int64_t>(nx - 1, gx1);
    gy0 = std::max<int64_t>(0, gy0); gy1 = std::min<int64_t>(ny - 1, gy1);
    for (int64_t gy = gy0; gy <= gy1; ++gy) {
        const int64_t cy0 = oy + gy * step, cy1 = cy0 + step;
        const int64_t dy = std::min(b.y2, cy1) - std::max(b.y1, cy0);
        if (dy <= 0) continue;
        for (int64_t gx = gx0; gx <= gx1; ++gx) {
            const int64_t cx0 = ox + gx * step, cx1 = cx0 + step;
            const int64_t dx = std::min(b.x2, cx1) - std::max(b.x1, cx0);
            if (dx > 0) grid[(size_t)(gy * nx + gx)] += dx * dy;
        }
    }
}

static void finish_density_windows(const std::vector<int64_t>& grid, const Box& chip_bb,
                                   int64_t step, int64_t win, double min_d, double max_d,
                                   size_t max_viol_boxes, DensityResult& R) {
    const int64_t nx = R.nx, ny = R.ny;
    const int64_t ox = R.origin_x, oy = R.origin_y;
    const int64_t wcells = std::max<int64_t>(1, win / step);
    std::vector<int64_t> pre((size_t)((ny + 1) * (nx + 1)), 0);
    int64_t total_area = 0;
    for (int64_t gy = 0; gy < ny; ++gy) {
        int64_t row_s = 0;
        for (int64_t gx = 0; gx < nx; ++gx) {
            const int64_t a = grid[(size_t)(gy * nx + gx)];
            row_s += a;
            total_area += a;
            pre[(size_t)((gy + 1) * (nx + 1) + (gx + 1))] = pre[(size_t)(gy * (nx + 1) + (gx + 1))] + row_s;
        }
    }
    const double chip_area = (double)(chip_bb.x2 - chip_bb.x1) * (double)(chip_bb.y2 - chip_bb.y1);
    R.global_density = chip_area > 0.0 ? (double)total_area / chip_area : 0.0;
    R.min_density = 1.0; R.max_density = 0.0;
    const int64_t wy_end = std::max<int64_t>(1, ny - wcells + 1);
    const int64_t wx_end = std::max<int64_t>(1, nx - wcells + 1);
    for (int64_t gy = 0; gy < wy_end; ++gy) {
        const int64_t gy2 = std::min(ny, gy + wcells);
        const int64_t ylo = oy + gy * step;
        const int64_t yhi = std::min(chip_bb.y2, oy + gy2 * step);
        for (int64_t gx = 0; gx < wx_end; ++gx) {
            const int64_t gx2 = std::min(nx, gx + wcells);
            const int64_t xlo = ox + gx * step;
            const int64_t xhi = std::min(chip_bb.x2, ox + gx2 * step);
            const double w_area = (double)(xhi - xlo) * (double)(yhi - ylo);
            if (w_area <= 0.0) continue;
            const int64_t a = pre[(size_t)(gy2 * (nx + 1) + gx2)]
                            - pre[(size_t)(gy  * (nx + 1) + gx2)]
                            - pre[(size_t)(gy2 * (nx + 1) + gx)]
                            + pre[(size_t)(gy  * (nx + 1) + gx)];
            const double d = (double)a / w_area;
            if (d < R.min_density) R.min_density = d;
            if (d > R.max_density) R.max_density = d;
            ++R.total_windows;
            if (d < min_d - 1e-12) {
                ++R.low_violations;
                if (R.viol_boxes.size() < max_viol_boxes) R.viol_boxes.push_back(Box{ xlo, ylo, xhi, yhi });
            } else if (d > max_d + 1e-12) {
                ++R.high_violations;
                if (R.viol_boxes.size() < max_viol_boxes) R.viol_boxes.push_back(Box{ xlo, ylo, xhi, yhi });
            }
        }
    }
    if (R.total_windows == 0) R.min_density = 0.0;
}

DensityResult flat_density(const std::vector<Box>& canon_boxes, const Box& chip_bbox,
                           int64_t step_dbu, int64_t win_dbu, double min_d, double max_d,
                           size_t max_viol_boxes) {
    {
        DensityResult gr;
        if (flat::gpu_flat_density(canon_boxes.data(), canon_boxes.size(), chip_bbox,
                                   step_dbu, win_dbu, min_d, max_d, max_viol_boxes, gr))
            return gr;
    }
    const double t0 = now_sec();
    DensityResult R;
    if (step_dbu <= 0 || win_dbu <= 0 || !okb(chip_bbox)) { R.error = "invalid density parameters"; return R; }
    R.origin_x = chip_bbox.x1; R.origin_y = chip_bbox.y1;
    R.step = step_dbu; R.window = win_dbu;
    R.nx = (chip_bbox.x2 - chip_bbox.x1 + step_dbu - 1) / step_dbu;
    R.ny = (chip_bbox.y2 - chip_bbox.y1 + step_dbu - 1) / step_dbu;
    if (R.nx <= 0 || R.ny <= 0 || R.nx * R.ny > 100000000LL) { R.error = "density grid too large"; return R; }
    const size_t ncell = (size_t)(R.nx * R.ny);
    std::vector<int64_t> grid(ncell, 0);
    if (canon_boxes.size() >= 65536 && ncell <= 262144) {
        const size_t G = 65536, nb = (canon_boxes.size() + G - 1) / G;
        std::vector<std::vector<int64_t>> tgrid(nb, std::vector<int64_t>(ncell, 0));
        detail::par_for(nb, true, 1, [&](size_t bi) {
            const size_t i0 = bi * G, i1 = std::min(canon_boxes.size(), i0 + G);
            auto& lg = tgrid[bi];
            for (size_t i = i0; i < i1; ++i)
                accumulate_box_grid(canon_boxes[i], R.origin_x, R.origin_y, step_dbu, R.nx, R.ny, lg);
        });
        for (const auto& lg : tgrid)
            for (size_t c = 0; c < ncell; ++c) grid[c] += lg[c];
        R.clipped_boxes = canon_boxes.size();
    } else {
        for (const auto& b : canon_boxes) {
            accumulate_box_grid(b, R.origin_x, R.origin_y, step_dbu, R.nx, R.ny, grid);
            ++R.clipped_boxes;
        }
    }
    finish_density_windows(grid, chip_bbox, step_dbu, win_dbu, min_d, max_d, max_viol_boxes, R);
    R.t_eval = now_sec() - t0;
    return R;
}

DensityResult hier_density(const Dag& g, int root, int64_t step_dbu, int64_t win_dbu,
                           double min_d, double max_d, size_t max_viol_boxes) {
    const double t0 = now_sec();
    DensityResult R;
    if (root < 0 || (size_t)root >= g.cells.size() || step_dbu <= 0 || win_dbu <= 0) {
        R.error = "invalid hier_density arguments"; return R;
    }
    const size_t nc = g.cells.size();
    // Bottom-up exact per-cell bbox, merged local boxes, disjointness proof, and exact precomputed area!
    std::vector<char> vis(nc, 0), has_bb(nc, 0), disjoint_ok(nc, 1);
    std::vector<Box> cbb(nc);
    std::vector<int64_t> carea(nc, 0);
    std::vector<std::vector<Box>> local_merged(nc);
    std::vector<int> topo;
    std::function<void(int)> dfs = [&](int c) {
        if (vis[(size_t)c]) return;
        vis[(size_t)c] = 1;
        for (const auto& p : g.cells[(size_t)c].pl) dfs(p.child);
        topo.push_back(c);
    };
    dfs(root);

    for (int c : topo) {
        const Cell& C = g.cells[(size_t)c];
        local_merged[(size_t)c] = C.a.empty() ? std::vector<Box>{} : region_merge(C.a);
        Box bb{ 0, 0, 0, 0 }; bool hb = false;
        int64_t area = 0;
        std::vector<Box> parts;
        if (!local_merged[(size_t)c].empty()) {
            Box lb; bbox_of(local_merged[(size_t)c], lb);
            bb = hb ? hull(bb, lb) : lb; hb = true;
            for (const auto& b : local_merged[(size_t)c]) area += (b.x2 - b.x1) * (b.y2 - b.y1);
            parts.push_back(lb);
        }
        bool disj = true;
        for (const auto& p : C.pl) {
            if (!has_bb[(size_t)p.child]) continue;
            if (!disjoint_ok[(size_t)p.child]) disj = false;
            const Box b0 = p.t.apply(cbb[(size_t)p.child]);
            // Check 4 corners of array for exact hull
            Box pb = b0;
            const int64_t km = std::max<int64_t>(0, p.cols - 1), rm = std::max<int64_t>(0, p.rows - 1);
            const int64_t dx1 = km * p.ux, dy1 = km * p.uy;
            const int64_t dx2 = rm * p.vx, dy2 = rm * p.vy;
            pb = hull(pb, Box{ b0.x1 + dx1, b0.y1 + dy1, b0.x2 + dx1, b0.y2 + dy1 });
            pb = hull(pb, Box{ b0.x1 + dx2, b0.y1 + dy2, b0.x2 + dx2, b0.y2 + dy2 });
            pb = hull(pb, Box{ b0.x1 + dx1 + dx2, b0.y1 + dy1 + dy2, b0.x2 + dx1 + dx2, b0.y2 + dy1 + dy2 });
            // Check intra-array element overlap if cols*rows > 1
            if (p.cols > 1) {
                Box b1{ b0.x1 + p.ux, b0.y1 + p.uy, b0.x2 + p.ux, b0.y2 + p.uy };
                if (ovl(b0, b1)) disj = false;
            }
            if (p.rows > 1) {
                Box b2{ b0.x1 + p.vx, b0.y1 + p.vy, b0.x2 + p.vx, b0.y2 + p.vy };
                if (ovl(b0, b2)) disj = false;
            }
            if (p.cols > 1 && p.rows > 1) {
                Box b3{ b0.x1 + p.ux + p.vx, b0.y1 + p.uy + p.vy, b0.x2 + p.ux + p.vx, b0.y2 + p.uy + p.vy };
                Box b4{ b0.x1 + p.ux - p.vx, b0.y1 + p.uy - p.vy, b0.x2 + p.ux - p.vx, b0.y2 + p.uy - p.vy };
                if (ovl(b0, b3) || ovl(b0, b4)) disj = false;
            }
            // Check inter-part overlap (exact sweep if small, conservative check)
            if (disj) {
                for (const auto& q : parts) if (ovl(q, pb)) { disj = false; break; }
            }
            parts.push_back(pb);
            bb = hb ? hull(bb, pb) : pb; hb = true;
            area += (int64_t)p.t.m * (int64_t)p.t.m * carea[(size_t)p.child] * p.cols * p.rows;
        }
        has_bb[(size_t)c] = hb ? 1 : 0;
        cbb[(size_t)c] = bb;
        disjoint_ok[(size_t)c] = disj ? 1 : 0;
        carea[(size_t)c] = area;
    }

    if (!has_bb[(size_t)root]) {
        R.t_eval = now_sec() - t0;
        return R;
    }
    const Box chip_bb = cbb[(size_t)root];
    R.origin_x = chip_bb.x1; R.origin_y = chip_bb.y1;
    R.step = step_dbu; R.window = win_dbu;
    R.nx = (chip_bb.x2 - chip_bb.x1 + step_dbu - 1) / step_dbu;
    R.ny = (chip_bb.y2 - chip_bb.y1 + step_dbu - 1) / step_dbu;
    if (R.nx <= 0 || R.ny <= 0 || R.nx * R.ny > 100000000LL) { R.error = "density grid too large"; return R; }

    // If the hierarchy has overlapping placements/boxes at any level, merge via exact minimal-promotion
    // OR-union or flat merge to guarantee zero double-counting!
    if (!disjoint_ok[(size_t)root]) {
        // Exact fallback: flatten and canonicalize so overlapping placements are never double-counted
        std::vector<Box> flat;
        std::function<void(int, const Xf&)> gather = [&](int c, const Xf& T) {
            for (const auto& b : local_merged[(size_t)c]) flat.push_back(T.apply(b));
            for (const auto& p : g.cells[(size_t)c].pl) {
                for (int64_t r = 0; r < p.rows; ++r)
                    for (int64_t k = 0; k < p.cols; ++k) {
                        Xf Ti = T.compose(p.t.translated(k * p.ux + r * p.vx, k * p.uy + r * p.vy));
                        gather(p.child, Ti);
                    }
            }
        };
        gather(root, Xf{});
        auto canon = region_merge(flat);
        return flat_density(canon, chip_bb, step_dbu, win_dbu, min_d, max_d, max_viol_boxes);
    }

    // Disjoint hierarchy fast path: O(1) cell-area accumulation whenever a cell/array element lies
    // wholly inside one grid tile, descending ONLY for elements that straddle a tile boundary!
    std::vector<int64_t> grid((size_t)(R.nx * R.ny), 0);
    auto tile_of = [&](int64_t v, int64_t o) -> int64_t {
        int64_t d = v - o;
        return d >= 0 ? d / step_dbu : -((-d + step_dbu - 1) / step_dbu);
    };
    std::function<void(int, const Xf&)> walk = [&](int c, const Xf& T) {
        if (!has_bb[(size_t)c]) return;
        const Box tb = T.apply(cbb[(size_t)c]);
        const int64_t gx0 = tile_of(tb.x1, R.origin_x), gx1 = tile_of(tb.x2 - 1, R.origin_x);
        const int64_t gy0 = tile_of(tb.y1, R.origin_y), gy1 = tile_of(tb.y2 - 1, R.origin_y);
        if (gx0 == gx1 && gy0 == gy1) {
            if (gx0 >= 0 && gx0 < R.nx && gy0 >= 0 && gy0 < R.ny) {
                grid[(size_t)(gy0 * R.nx + gx0)] += (int64_t)T.m * (int64_t)T.m * carea[(size_t)c];
                ++R.fast_cell_hits;
            }
            return;
        }
        for (const auto& b : local_merged[(size_t)c]) {
            accumulate_box_grid(T.apply(b), R.origin_x, R.origin_y, step_dbu, R.nx, R.ny, grid);
            ++R.clipped_boxes;
        }
        for (const auto& p : g.cells[(size_t)c].pl) {
            if (!has_bb[(size_t)p.child]) continue;
            // Fast array tiling: if orthogonal array of a small cell (width < step && height < step),
            // process contiguous interior tile runs without per-element recursion!
            const Xf T0 = T.compose(p.t);
            int64_t zx, zy, ux, uy, vx, vy;
            T.apply(0, 0, zx, zy);
            T.apply(p.ux, p.uy, ux, uy); ux -= zx; uy -= zy;
            T.apply(p.vx, p.vy, vx, vy); vx -= zx; vy -= zy;
            const Box e0 = T0.apply(cbb[(size_t)p.child]);
            const int64_t ea = (int64_t)T0.m * (int64_t)T0.m * carea[(size_t)p.child];
            if (p.cols * p.rows >= 64 && uy == 0 && vx == 0 && ux > 0 && vy > 0 &&
                (e0.x2 - e0.x1) <= step_dbu && (e0.y2 - e0.y1) <= step_dbu) {
                // Partition k-indices by tile gx and whether straddling; same for r-indices!
                struct Run1D { int64_t tile; int64_t count; bool straddle; int64_t lo, hi; };
                auto scan1d = [&](int64_t a0, int64_t a1, int64_t pitch, int64_t N, int64_t orig,
                                  int64_t ntile, std::vector<Run1D>& interior, std::vector<int64_t>& strad) {
                    int64_t i = 0;
                    while (i < N) {
                        const int64_t lo = a0 + i * pitch, hi = a1 + i * pitch;
                        const int64_t t0 = tile_of(lo, orig), t1 = tile_of(hi - 1, orig);
                        if (t0 != t1) { strad.push_back(i); ++i; continue; }
                        // Advance maximally while staying strictly inside tile t0!
                        const int64_t tile_hi = orig + (t0 + 1) * step_dbu;
                        const int64_t max_i = std::min(N - 1, i + (tile_hi - hi) / pitch);
                        if (t0 >= 0 && t0 < ntile)
                            interior.push_back(Run1D{ t0, max_i - i + 1, false, i, max_i });
                        i = max_i + 1;
                    }
                };
                std::vector<Run1D> kint, rint;
                std::vector<int64_t> kstr, rstr;
                scan1d(e0.x1, e0.x2, ux, p.cols, R.origin_x, R.nx, kint, kstr);
                scan1d(e0.y1, e0.y2, vy, p.rows, R.origin_y, R.ny, rint, rstr);
                // 1. Interior x Interior: O(tiles) bulk accumulation!
                for (const auto& rr : rint) {
                    for (const auto& kr : kint) {
                        const int64_t cnt = rr.count * kr.count;
                        grid[(size_t)(rr.tile * R.nx + kr.tile)] += cnt * ea;
                        R.fast_cell_hits += (uint64_t)cnt;
                    }
                }
                // 2. Straddling k x all r
                for (int64_t k : kstr) {
                    for (int64_t r = 0; r < p.rows; ++r)
                        walk(p.child, T0.translated(k * ux + r * vx, k * uy + r * vy));
                }
                // 3. Interior k x straddling r
                for (int64_t r : rstr) {
                    for (const auto& kr : kint)
                        for (int64_t k = kr.lo; k <= kr.hi; ++k)
                            walk(p.child, T0.translated(k * ux + r * vx, k * uy + r * vy));
                }
                continue;
            }
            for (int64_t r = 0; r < p.rows; ++r)
                for (int64_t k = 0; k < p.cols; ++k)
                    walk(p.child, T0.translated(k * ux + r * vx, k * uy + r * vy));
        }
    };
    walk(root, Xf{});
    finish_density_windows(grid, chip_bb, step_dbu, win_dbu, min_d, max_d, max_viol_boxes, R);
    R.t_eval = now_sec() - t0;
    return R;
}

// ---- Vectorized Multi-Predicate Batching (X = op Y) ----
std::vector<TopoOut> flat_pred_batch(const std::vector<Box>& A, const std::vector<PredSpec>& specs) {
    const size_t K = specs.size();
    std::vector<TopoOut> outs(K);
    if (K == 0 || A.empty()) return outs;
    const std::vector<Box> canon = region_merge(A);
    if (canon.empty()) return outs;
    int ncomp = 0;
    const std::vector<int> cid = pnum_components(canon, ncomp);
    std::vector<std::vector<Box>> polys((size_t)ncomp);
    for (size_t i = 0; i < canon.size(); ++i) polys[(size_t)cid[i]].push_back(canon[i]);

    bool need_edges = false;
    for (const auto& sp : specs) if (topo_is_edge(sp.op)) { need_edges = true; break; }

    for (int p = 0; p < ncomp; ++p) {
        int64_t area = 0, perim = 0, bmin = 0, bmax = 0;
        bool is_rect = false;
        std::vector<Edge> pedges;
        poly_metrics(polys[(size_t)p], area, perim, bmin, bmax, is_rect, need_edges ? &pedges : nullptr);
        for (size_t k = 0; k < K; ++k) {
            const auto& sp = specs[k];
            if (topo_is_edge(sp.op)) {
                for (const auto& e : pedges) {
                    const int64_t len = (e.x2 - e.x1) + (e.y2 - e.y1);
                    const bool in_rng = (len >= sp.lo && len < sp.hi);
                    const bool sel = (sp.op == T_EDGE_LENGTH) ? in_rng : !in_rng;
                    if (sel) outs[k].edges.push_back(e);
                }
            } else {
                if (eval_poly_pred(sp, area, perim, bmin, bmax, is_rect)) {
                    outs[k].region.insert(outs[k].region.end(), polys[(size_t)p].begin(), polys[(size_t)p].end());
                    ++outs[k].npoly;
                }
            }
        }
    }
    for (size_t k = 0; k < K; ++k) {
        if (!outs[k].region.empty()) outs[k].region = region_merge(outs[k].region);
        if (!outs[k].edges.empty())  outs[k].edges = edges_canon(std::move(outs[k].edges));
    }
    return outs;
}

std::vector<TopoResult> hier_pred_batch(const Dag& g, const std::vector<PredSpec>& specs, size_t max_elements) {
    const size_t K = specs.size();
    std::vector<TopoResult> outs(K);
    if (K == 0) return outs;
    const double t0 = now_sec();
    // Single minimal-promotion plan selecting ALL complete root polygons into their holder cells
    // (proven exact by MinimalHier.lean `held_exact`: every cell's held region is a set of complete,
    // mutually edge-disjoint root polygons).
    TopoParam all_p; all_p.lo = 0; all_p.hi = INT64_MAX;
    TopoResult base = hier_topo(g, T_AREA, max_elements, all_p);
    if (!base.error.empty()) {
        for (auto& o : outs) o.error = base.error;
        return outs;
    }
    const size_t nc = base.cells.size();
    for (size_t k = 0; k < K; ++k) {
        outs[k].cells.resize(nc);
        outs[k].st = base.st;
        outs[k].st.out_boxes = 0; outs[k].st.out_edges = 0;
    }
    for (size_t c = 0; c < nc; ++c) {
        const auto& src = base.cells[c];
        if (src.state != 2) continue;
        std::vector<TopoOut> batch;
        if (!src.region.empty()) batch = flat_pred_batch(src.region, specs);
        for (size_t k = 0; k < K; ++k) {
            auto& dst = outs[k].cells[c];
            dst.name = src.name;
            dst.src = src.src;
            dst.inst = src.inst;
            dst.state = 2;
            if (!batch.empty()) {
                dst.region = std::move(batch[k].region);
                dst.edges = std::move(batch[k].edges);
                dst.npoly = batch[k].npoly;
                outs[k].st.out_boxes += dst.region.size();
                outs[k].st.out_edges += dst.edges.size();
            }
        }
    }
    const double dt = now_sec() - t0;
    for (auto& o : outs) o.st.t_eval = dt;
    return outs;
}

std::vector<TopoResult> hier_bool_batch(const Dag& g, const std::vector<int>& ops, size_t max_elements) {
    // Share the same Dag (and PlanCache when g.uid != 0!) across all K Boolean ops on (A, B).
    Dag keyed = g;
    bool temp_uid = false;
    if (keyed.uid == 0) {
        static std::atomic<uint64_t> next_uid{ 0x9000000000000001ULL };
        keyed.uid = next_uid.fetch_add(1);
        temp_uid = true;
    }
    std::vector<TopoResult> outs(ops.size());
    for (size_t k = 0; k < ops.size(); ++k) {
        outs[k] = hier_bool_min(keyed, ops[k], max_elements);
    }
    if (temp_uid) plan_cache_drop(keyed.uid);
    return outs;
}

}  // namespace hb
