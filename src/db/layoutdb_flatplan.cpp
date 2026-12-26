// Layer-major flatten plan (MAGPARSER loader, see layoutdb_hier.h: ldb_flat_plan_*).
//
// ldb_iterate_boxes_hier hands every flattened box to a callback, in depth-first order with
// the layers interleaved, so the consumer grows one array per layer box by box and cannot
// finish (compact) any layer before the whole walk is done.  The plan instead copies what the
// flatten needs out of the file model (per cell: its non-degenerate boxes grouped by layer in
// 32-bit local coordinates, and its placements as integer maps), after which the model can be
// closed.  Then, one layer at a time:
//
//   * the number of flattened boxes is known exactly (per-cell counts, a DP over the DAG), so
//     the consumer allocates the layer once at its final size;
//   * the boxes are written straight into the consumer's int32 [x1 y1 x2 y2] array, in parallel:
//     every subtree knows its output offset, so the result is bit-identical to the order of
//     ldb_iterate_boxes_hier restricted to that layer.
//
// Layers are reported in the order of their first (non-degenerate) box in the depth-first walk,
// which is the order in which the box callback used to see them.
//
// The plan covers the common case only: every placement reachable from the top(s) orthogonal
// (unit magnification, multiple of 90 degrees) and an acyclic hierarchy, with local box
// coordinates in int32.  Anything else returns NULL (ldb_last_error says why) and the caller
// uses ldb_iterate_boxes_hier, whose output this reproduces exactly when the plan exists.
#include "layoutdb_internal.hpp"
#include "thread_count.hpp"
#include "layoutdb_hier.h"
#include "ldb_guard.hpp"
#include "flat_xform.hpp"
#include "compact_boxes.hpp"
#include "cell_split.hpp"
#include "kernel_util.hpp"
#include <atomic>
#include <memory>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <thread>
#include <unordered_map>

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);   // layoutdb.cpp

namespace {

struct Unsupported : std::runtime_error { using std::runtime_error::runtime_error; };

struct Map {                       // p -> [a b; c d] p + (tx, ty), entries in {-1, 0, 1}
    int64_t a = 1, b = 0, c = 0, d = 1, tx = 0, ty = 0;
};
inline Map compose(const Map& p, const Map& ch) {    // parent o child
    Map r;
    r.a = p.a * ch.a + p.b * ch.c;  r.b = p.a * ch.b + p.b * ch.d;
    r.c = p.c * ch.a + p.d * ch.c;  r.d = p.c * ch.b + p.d * ch.d;
    r.tx = p.a * ch.tx + p.b * ch.ty + p.tx;
    r.ty = p.c * ch.tx + p.d * ch.ty + p.ty;
    return r;
}

struct PArr { int64_t cols, rows, dx, dy, rdx, rdy; };   // array of a placement (cols*rows > 1)

struct PInst {                     // 32 bytes: arrays are rare and kept aside
    int32_t child;                 // plan cell index
    int32_t arr;                   // index in ldb_flat_plan::arrs, -1 for a single placement
    int8_t a, b, c, d;             // orientation of the placement
    int64_t ox, oy;
};

struct SlotRange { int32_t slot; uint64_t begin, end; };   // own boxes [begin, end) in sboxes[slot]

struct PCell {
    std::vector<SlotRange> own;    // sorted by slot
    hb::flat::Raw<PInst> in;       // placements
    uint64_t own_count(int32_t slot) const {
        for (const auto& r : own) if (r.slot == slot) return r.end - r.begin;
        return 0;
    }
    const SlotRange* own_range(int32_t slot) const {
        for (const auto& r : own) if (r.slot == slot) return &r;
        return nullptr;
    }
};

struct Task {
    int32_t cell; Map m; uint64_t off, count;
    bool own; uint64_t i0, i1;     // emit own boxes; then placements [i0, i1) of the cell
    int64_t e0 = 0, e1 = -1;       // e1 >= 0: instead, elements [e0, e1) of the array placement i0
};

} // namespace

std::shared_ptr<CellSplit> ldb_split_cells(LdbFile* f) {
    std::vector<LdbCell*> v; for (auto& c : f->cells) v.push_back(&c);
    return ldb_split_cells(v);
}
std::shared_ptr<CellSplit> ldb_split_cells(const std::vector<LdbCell*>& cells) {
    using hb::flat::B32;
    // boxes of one piece of a cell on one layer; first: when its first box with an area came
    struct Group { int l, d; int first; uint64_t thin; std::vector<B32> v; int32_t k; uint64_t to; };
    struct Piece { size_t cell; const LdbBoxElem *b, *e; const uint8_t *p, *q; std::vector<Group> g; CellSplit::Hull h; };
    std::vector<Piece> ps; const size_t K = 1u << 16;
    for (size_t i = 0; i < cells.size(); ++i) {
        const LdbCell& c = *cells[i]; const uint8_t* p = c.boxes_compact.data();
        if (!c.boxes.empty()) for (size_t k = 0; k < c.boxes.size(); k += K) ps.push_back({ i, c.boxes.data() + k, c.boxes.data() + std::min(c.boxes.size(), k + K), nullptr, nullptr, {}, {} });
        else if (!c.boxes_compact.empty()) {
            std::vector<uint64_t> at{ 0 }; if (c.compact_chunk_bytes == c.boxes_compact.size() && !c.compact_chunk.empty()) at = c.compact_chunk;
            for (size_t k = 0; k < at.size(); ++k) ps.push_back({ i, nullptr, nullptr, p + at[k], p + (k + 1 < at.size() ? at[k + 1] : c.boxes_compact.size()), {}, {} });
        } else if (c.boxes_on_disk) ps.push_back({ i, nullptr, nullptr, nullptr, nullptr, {}, {} });
    }
    std::atomic<bool> wide(false);
    hb::detail::par_for(ps.size(), true, 1, [&](size_t j) {
        Piece& q = ps[j]; size_t at = 0; int seq = 0;
        auto fits = [](int64_t v) { return v >= INT32_MIN && v <= INT32_MAX; };
        auto add = [&](const LdbBoxElem& b) {
            CellSplit::Hull& h = q.h;
            if (!h.any) { h.x1 = b.x1; h.y1 = b.y1; h.x2 = b.x2; h.y2 = b.y2; h.any = true; }
            else { h.x1 = std::min(h.x1, b.x1); h.y1 = std::min(h.y1, b.y1); h.x2 = std::max(h.x2, b.x2); h.y2 = std::max(h.y2, b.y2); }
            if (at >= q.g.size() || q.g[at].l != b.layer || q.g[at].d != b.datatype) {
                for (at = 0; at < q.g.size() && (q.g[at].l != b.layer || q.g[at].d != b.datatype); ++at) {}
                if (at == q.g.size()) q.g.push_back({ b.layer, b.datatype, -1, 0, {}, 0, 0 });
            }
            Group& g = q.g[at];
            if (b.x1 == b.x2 || b.y1 == b.y2) { ++g.thin; return; }
            if (!fits(b.x1) || !fits(b.y1) || !fits(b.x2) || !fits(b.y2)) { wide = true; return; }
            if (g.first < 0) g.first = seq++;
            g.v.push_back(B32{ (int32_t)b.x1, (int32_t)b.y1, (int32_t)b.x2, (int32_t)b.y2 });
        };
        if (q.b) for (const LdbBoxElem* b = q.b; b < q.e; ++b) add(*b);
        else if (q.p) compact::for_boxes(q.p, q.q, [](size_t) {}, add);
        else for (auto& b : ldb_load_boxes_on_demand(*cells[q.cell])) add(b);
        std::sort(q.g.begin(), q.g.end(), [](const Group& x, const Group& y) { return x.first < y.first; });
    });
    if (wide) return nullptr;
    auto S = std::make_shared<CellSplit>();
    S->own.resize(cells.size()); S->thin.resize(cells.size()); S->hull.resize(cells.size());
    std::vector<uint64_t> n; std::vector<Group*> gs;
    for (auto& q : ps) {
        CellSplit::Hull& h = S->hull[q.cell];
        if (!h.any) h = q.h;
        else if (q.h.any) { h.x1 = std::min(h.x1, q.h.x1); h.y1 = std::min(h.y1, q.h.y1); h.x2 = std::max(h.x2, q.h.x2); h.y2 = std::max(h.y2, q.h.y2); }
        for (Group& g : q.g) {
            int k = S->find(g.l, g.d); if (k < 0) { k = (int)S->layer.size(); S->layer.push_back({ g.l, g.d }); n.push_back(0); }
            if (g.thin) { auto& t = S->thin[q.cell]; size_t i = 0; while (i < t.size() && t[i].first != k) ++i; if (i == t.size()) t.push_back({ k, 0 }); t[i].second += g.thin; }
            if (g.v.empty()) continue;
            auto& o = S->own[q.cell]; size_t i = 0; while (i < o.size() && o[i].k != k) ++i;
            g.k = k; g.to = n[(size_t)k]; n[(size_t)k] += g.v.size();
            if (i == o.size()) o.push_back({ k, g.to, g.to });
            o[i].e = n[(size_t)k]; gs.push_back(&g);
        }
    }
    std::vector<hb::flat::Boxes> box(n.size());
    for (size_t k = 0; k < n.size(); ++k) box[k].resize(n[k]);
    hb::detail::par_for(gs.size(), true, 1, [&](size_t i) { Group& g = *gs[i]; std::memcpy(box[(size_t)g.k].data() + g.to, g.v.data(), g.v.size() * sizeof(B32)); std::vector<B32>().swap(g.v); });
    for (auto& b : box) S->box.push_back(std::make_shared<const hb::flat::Boxes>(std::move(b)));
    return S;
}

struct ldb_flat_plan {
    std::vector<PCell> cells;
    std::vector<PArr> arrs;
    // own boxes of all cells, per slot (local coordinates; a layer of the CellSplit): let go once
    // the layer has been filled
    std::vector<std::shared_ptr<const hb::flat::Boxes>> sboxes;
    std::vector<uint8_t> filled;
    std::vector<int32_t> topo;                         // children before parents
    std::vector<int32_t> tops;
    std::vector<std::pair<int, int>> slots;            // (layer, datatype), first-appearance order
    std::vector<uint64_t> totals;                      // flattened boxes per slot
    std::vector<std::vector<std::pair<int32_t, uint64_t>>> kids;   // of a cell: (child, elements placed)

    void sum_kids() {
        kids.resize(cells.size());
        std::vector<uint64_t> n(cells.size(), 0); std::vector<int32_t> met;
        for (size_t c = 0; c < cells.size(); ++c) {
            met.clear();
            for (const PInst& in : cells[c].in) {
                uint64_t& x = n[(size_t)in.child]; const uint64_t m = mult(in);
                if (!x) met.push_back(in.child);
                if (!m || __builtin_add_overflow(x, m, &x)) throw Unsupported("flattened box count overflows 64 bits");
            }
            for (int32_t ch : met) { kids[c].push_back({ ch, n[(size_t)ch] }); n[(size_t)ch] = 0; }
        }
    }

    int64_t cols(const PInst& in) const { return in.arr < 0 ? 1 : arrs[(size_t)in.arr].cols; }
    int64_t rows(const PInst& in) const { return in.arr < 0 ? 1 : arrs[(size_t)in.arr].rows; }
    uint64_t mult(const PInst& in) const { return in.arr < 0 ? 1 : (uint64_t)arrs[(size_t)in.arr].cols * (uint64_t)arrs[(size_t)in.arr].rows; }
    Map element(const PInst& in, int64_t col, int64_t row) const {
        Map m; m.a = in.a; m.b = in.b; m.c = in.c; m.d = in.d;
        m.tx = in.ox; m.ty = in.oy;
        if (in.arr >= 0) {
            const PArr& r = arrs[(size_t)in.arr];
            m.tx += col * r.dx + row * r.rdx;
            m.ty += col * r.dy + row * r.rdy;
        }
        return m;
    }

    std::vector<uint64_t> counts(int32_t slot) const {  // flattened boxes of `slot` per cell
        std::vector<uint64_t> cnt(cells.size(), 0);
        for (int32_t ci : topo) {
            const PCell& c = cells[(size_t)ci];
            uint64_t n = c.own_count(slot);
            for (auto& k : kids[(size_t)ci]) {
                uint64_t p = 0;
                if (__builtin_mul_overflow(k.second, cnt[(size_t)k.first], &p) || __builtin_add_overflow(n, p, &n))
                    throw Unsupported("flattened box count overflows 64 bits");
            }
            cnt[(size_t)ci] = n;
        }
        return cnt;
    }
};

namespace {

// Orientation of a placement as an integer matrix; false when it is not orthogonal (a
// magnification other than 1 or an angle that is not a multiple of 90 degrees).
bool ortho_of(const LdbTransform& tr, int8_t m[4]) {
    const ldbflat::Affine af = ldbflat::from_placement(tr, 0, 0);
    const double e[4] = { af.a, af.b, af.c, af.d };
    for (int i = 0; i < 4; ++i) {
        if (e[i] != 0.0 && e[i] != 1.0 && e[i] != -1.0) return false;
        m[i] = (int8_t)e[i];
    }
    return true;
}

// The cells of a file and of the libraries it takes missing ones from, one after the other.
struct CellList {
    std::vector<LdbCell*> v; std::vector<std::pair<const LdbFile*, size_t>> at;
    explicit CellList(LdbFile* f) {
        std::vector<LdbFile*> fs{ f }; for (LdbFile* l : f->external_libs) if (l && std::find(fs.begin(), fs.end(), l) == fs.end()) fs.push_back(l);
        for (LdbFile* x : fs) { at.push_back({ x, v.size() }); for (auto& c : x->cells) v.push_back(&c); }
    }
    size_t index(const LdbCell* c) const {
        for (auto& a : at) if (!a.first->cells.empty() && c >= a.first->cells.data() && c < a.first->cells.data() + a.first->cells.size()) return a.second + (size_t)(c - a.first->cells.data());
        throw Unsupported("cell outside the file and its libraries");
    }
};
// Neighbouring placements mostly name the same cell and have the same orientation.
struct Resolver {
    LdbFile* f; const std::string* name = nullptr; LdbCell* cell = nullptr;
    LdbTransform t; int8_t m[4] = { 0, 0, 0, 0 }; bool known = false, ok = false;
    LdbCell* find(const std::string& n) { if (!name || *name != n) { cell = ldb_find_cell_with_libs(f, n); name = &n; } return cell; }
    bool ortho(const LdbTransform& tr, int8_t o[4]) {
        if (!known || tr.angle_deg != t.angle_deg || tr.mirror_x != t.mirror_x || tr.mag != t.mag) { ok = ortho_of(tr, m); t = tr; known = true; }
        std::memcpy(o, m, 4); return ok;
    }
};

// Non-destructive check of everything the build can reject, so that the build may then take
// the cells apart as it goes (consume). Resolves every placement once (`kids`, in instance
// order, nullptr for a missing cell) for the build to reuse.
struct Validator {
    LdbFile* f; const CellSplit* S; const CellList* L;
    std::unordered_map<const LdbCell*, uint8_t> st;          // 1 on the DFS path, 2 done
    std::unordered_map<const LdbCell*, uint64_t> bound;      // flattened boxes, upper bound
    // the placements of a cell, those of missing cells left out; child: index in `ch`, the cells
    // placed in the order of their first placement; arr: index in `arr`
    struct Kids { hb::flat::Raw<PInst> in; std::vector<PArr> arr; std::vector<LdbCell*> ch; };
    std::unordered_map<const LdbCell*, Kids> kids;
    bool can_consume = true;

    // In threads: a data lake has millions of placements in one cell.
    Kids read(const LdbCell& c, std::vector<uint64_t>& times, bool& over) const {
        struct Part { std::vector<LdbCell*> ch; std::vector<uint64_t> n; std::vector<PArr> arr; size_t used = 0; bool over = false; const LdbInstance* odd = nullptr; };
        const auto& v = c.instances; const size_t K = 1u << 14, np = (v.size() + K - 1) / K;
        Kids r; r.in.resize(v.size()); std::vector<Part> part(np);
        hb::detail::par_for(np, true, 1, [&](size_t q) {
            Part& P = part[q]; Resolver R; R.f = f; int32_t at = 0; LdbCell* last = nullptr; std::unordered_map<const LdbCell*, int32_t> id;
            PInst* o = r.in.data() + q * K;
            for (size_t k = q * K; k < std::min(v.size(), (q + 1) * K); ++k) {
                const LdbInstance& in = v[k]; LdbCell* ch = R.find(in.ref_name);
                if (!ch) continue;                                    // missing cell: skipped
                int8_t m[4]; if (!R.ortho(in.tr, m)) { P.odd = &in; return; }
                if (ch != last) { const auto x = id.emplace(ch, (int32_t)P.ch.size()); at = x.first->second; if (x.second) { P.ch.push_back(ch); P.n.push_back(0); } last = ch; }
                const int64_t cols = std::max<int64_t>(1, in.tr.cols), rows = std::max<int64_t>(1, in.tr.rows); uint64_t e = 0;
                if (__builtin_mul_overflow((uint64_t)cols, (uint64_t)rows, &e) || __builtin_add_overflow(P.n[(size_t)at], e, &P.n[(size_t)at])) P.over = true;
                PInst p{}; p.child = at; p.arr = -1; p.a = m[0]; p.b = m[1]; p.c = m[2]; p.d = m[3]; p.ox = in.tr.ox; p.oy = in.tr.oy;
                if (cols > 1 || rows > 1) { p.arr = (int32_t)P.arr.size(); P.arr.push_back({ cols, rows, in.tr.dx, in.tr.dy, in.tr.row_dx, in.tr.row_dy }); }
                o[P.used++] = p;
            }
        });
        std::unordered_map<const LdbCell*, int32_t> id; std::vector<std::vector<int32_t>> to(np); std::vector<size_t> at(np + 1, 0), ar(np + 1, 0);
        for (size_t q = 0; q < np; ++q) {
            Part& P = part[q];
            if (P.odd) throw Unsupported("non-orthogonal placement of '" + P.odd->ref_name.str() + "' in '" + c.name + "'");
            for (size_t j = 0; j < P.ch.size(); ++j) {
                const auto x = id.emplace(P.ch[j], (int32_t)r.ch.size()); if (x.second) { r.ch.push_back(P.ch[j]); times.push_back(0); }
                to[q].push_back(x.first->second);
                uint64_t& n = times[(size_t)x.first->second]; if (__builtin_add_overflow(n, P.n[j], &n)) over = true;
            }
            over = over || P.over; at[q + 1] = at[q] + P.used; ar[q + 1] = ar[q] + P.arr.size();
            r.arr.insert(r.arr.end(), P.arr.begin(), P.arr.end());
        }
        hb::detail::par_for(np, true, 1, [&](size_t q) { for (size_t k = 0; k < part[q].used; ++k) { PInst& p = r.in[q * K + k]; p.child = to[q][(size_t)p.child]; if (p.arr >= 0) p.arr += (int32_t)ar[q]; } });
        if (at[np] < v.size()) {                                      // close the gaps of the missing cells
            for (size_t q = 0; q < np; ++q) if (at[q] != q * K) std::memmove(r.in.data() + at[q], r.in.data() + q * K, part[q].used * sizeof(PInst));
            r.in.resize(at[np]);
        }
        return r;
    }

    uint64_t visit(LdbCell* cp, size_t depth) {
        auto it = st.find(cp);
        if (it != st.end()) {
            if (it->second == 1) throw Unsupported("hierarchy has a cycle through cell '" + cp->name + "'");
            return bound[cp];
        }
        ldb_limits::check_depth(depth, "flatten", cp->name);
        st[cp] = 1;
        uint64_t n = S->boxes(L->index(cp));
        std::vector<uint64_t> times;                         // elements of each child
        bool over = false;
        Kids ks = read(*cp, times, over);
        for (size_t c = 0; c < ks.ch.size(); ++c) {
            uint64_t p = 0;
            if (__builtin_mul_overflow(times[c], visit(ks.ch[c], depth + 1), &p) || __builtin_add_overflow(n, p, &n)) { over = true; n = UINT64_MAX; }
        }
        if (over) { can_consume = false; n = UINT64_MAX; }
        kids[cp] = std::move(ks);
        st[cp] = 2;
        bound[cp] = n;
        return n;
    }
};

struct Builder {
    LdbFile* f;
    ldb_flat_plan* P;
    std::unordered_map<const LdbCell*, int32_t> id;
    std::vector<uint8_t> state;                        // 1 on the DFS path, 2 done
    std::vector<int32_t> slot_of;
    Validator* V;               // placements already resolved; taken from there
    bool consume = false;       // free each cell's placements once copied

    int32_t slot(int32_t k) {                          // of a layer of the split
        if (slot_of.empty()) slot_of.assign(V->S->layer.size(), -1);
        int32_t& s = slot_of[(size_t)k];
        if (s < 0) { s = (int32_t)P->slots.size(); P->slots.push_back(V->S->layer[(size_t)k]); P->sboxes.push_back(V->S->box[(size_t)k]); }
        return s;
    }

    // Depth-first in the order of ldb_iterate_boxes_hier: own boxes, then placements in order.
    // A cell met again adds no new layer, so it is not walked twice (O(cells + placements)).
    int32_t visit(LdbCell* cp, size_t depth) {
        auto it = id.find(cp);
        if (it != id.end()) {
            if (state[(size_t)it->second] == 1) throw Unsupported("hierarchy has a cycle through cell '" + cp->name + "'");
            return it->second;
        }
        ldb_limits::check_depth(depth, "flatten", cp->name);
        const int32_t ci = (int32_t)P->cells.size();
        id.emplace(cp, ci);
        P->cells.emplace_back();
        state.push_back(1);
        {   // own boxes: non-degenerate ones; slots in the order of their first box
            std::vector<SlotRange> own;
            for (auto& o : V->S->own[V->L->index(cp)]) own.push_back({ slot(o.k), o.b, o.e });
            std::sort(own.begin(), own.end(), [](const SlotRange& x, const SlotRange& y) { return x.slot < y.slot; });
            P->cells[(size_t)ci].own = std::move(own);
        }
        Validator::Kids ks = std::move(V->kids.at(cp));               // resolved and checked
        if (consume) std::vector<LdbInstance>().swap(cp->instances);
        std::vector<int32_t> to; for (LdbCell* ch : ks.ch) to.push_back(visit(ch, depth + 1));
        const int32_t arr = (int32_t)P->arrs.size(); P->arrs.insert(P->arrs.end(), ks.arr.begin(), ks.arr.end());
        hb::flat::blocks(ks.in.size(), 1u << 14, [&](size_t k, size_t e) { for (; k < e; ++k) { PInst& p = ks.in[k]; p.child = to[(size_t)p.child]; if (p.arr >= 0) p.arr += arr; } });
        P->cells[(size_t)ci].in = std::move(ks.in);
        state[(size_t)ci] = 2;
        P->topo.push_back(ci);                                        // post-order
        return ci;
    }
};

// The same tops as ldb_iterate_boxes_hier: the named cell, else ldb_default_tops (the tops the
// file declares with S_TOP_CELL, else every cell of indegree 0 in file order).
std::vector<LdbCell*> plan_tops(LdbFile* f, const char* top_cell) {
    std::vector<LdbCell*> tops;
    if (top_cell && top_cell[0]) {
        LdbCell* t = ldb_find_cell_with_libs(f, std::string(top_cell));
        ldb_check_flat_work(f, t, "ldb_iterate_boxes_hier");
        if (t) tops.push_back(t);
        return tops;
    }
    for (auto& name : ldb_default_tops(f)) {
        LdbCell* t = ldb_find_cell_with_libs(f, name);
        ldb_check_flat_work(f, t, "ldb_iterate_boxes_hier");
        if (t) tops.push_back(t);
    }
    if (tops.empty()) throw Unsupported("no top cell");
    return tops;
}

int plan_threads() {
    if (const char* e = std::getenv("LDB_THREADS")) { const int n = std::atoi(e); if (n > 0) return std::min(n, 64); }
    return std::min(default_threads(), std::getenv("OMP_NUM_THREADS") ? 64 : 32);
}

struct Filler {
    const ldb_flat_plan* P;
    int32_t slot;
    const std::vector<uint64_t>& cnt;
    uint64_t grain;
    std::vector<Task> tasks;

    // Tasks covering the subtree of `ci` under `m`, written from `off`; returns the end offset.
    uint64_t gen(int32_t ci, const Map& m, uint64_t off) {
        const uint64_t n = cnt[(size_t)ci];
        if (n == 0) return off;
        const PCell& c = P->cells[(size_t)ci];
        if (n <= grain || c.in.empty()) {
            tasks.push_back({ ci, m, off, n, true, 0, c.in.size() });
            return off + n;
        }
        const uint64_t own = c.own_count(slot);
        if (own) { tasks.push_back({ ci, m, off, own, true, 0, 0 }); off += own; }
        uint64_t k0 = 0, acc = 0, coff = off;
        auto flush = [&](uint64_t k1) {
            if (acc) tasks.push_back({ ci, m, coff, acc, false, k0, k1 });
            acc = 0; k0 = k1; coff = off;
        };
        for (uint64_t k = 0; k < c.in.size(); ++k) {
            const PInst& in = c.in[k];
            const uint64_t tot = P->mult(in) * cnt[(size_t)in.child];   // no overflow: checked in counts()
            if (tot > grain) {
                flush(k);
                const int64_t rows = P->rows(in), cols = P->cols(in); const uint64_t cn = cnt[(size_t)in.child];
                if (cn <= grain / 2) {      // an array of a small cell: many elements per task
                    const int64_t ne = rows * cols, st = (int64_t)(grain / cn);
                    for (int64_t e = 0; e < ne; e += st) {
                        const int64_t z = std::min(e + st, ne); const uint64_t nb = (uint64_t)(z - e) * cn;
                        tasks.push_back({ ci, m, off, nb, false, k, k + 1, e, z }); off += nb;
                    }
                } else
                for (int64_t r = 0; r < rows; ++r)
                    for (int64_t col = 0; col < cols; ++col)
                        off = gen(in.child, compose(m, P->element(in, col, r)), off);
                k0 = k + 1; coff = off;
            } else {
                off += tot; acc += tot;
                if (acc >= grain) flush(k + 1);
            }
        }
        flush(c.in.size());
        return off;
    }
};

struct Sink {
    int32_t* dst;
    const ldb_flat_plan* P;
    int32_t slot;
    const std::vector<uint64_t>& cnt;
    uint64_t pos = 0;
    int64_t xmin = INT64_MAX, ymin = INT64_MAX, xmax = INT64_MIN, ymax = INT64_MIN;
    uint64_t bad = UINT64_MAX; int64_t badbox[4] = { 0, 0, 0, 0 };

    void own(int32_t ci, const Map& m) {
        const SlotRange* r = P->cells[(size_t)ci].own_range(slot);
        if (!r) return;
        const hb::flat::B32* q = P->sboxes[(size_t)slot]->data() + r->begin;
        const hb::flat::B32* qe = P->sboxes[(size_t)slot]->data() + r->end;
        for (; q < qe; ++q) {
            const int64_t x1 = q->x1, y1 = q->y1, x2 = q->x2, y2 = q->y2;
            const int64_t ax = m.a * x1 + m.b * y1, ay = m.c * x1 + m.d * y1;
            const int64_t bx = m.a * x2 + m.b * y2, by = m.c * x2 + m.d * y2;
            const int64_t X1 = m.tx + std::min(ax, bx), Y1 = m.ty + std::min(ay, by);
            const int64_t X2 = m.tx + std::max(ax, bx), Y2 = m.ty + std::max(ay, by);
            if (std::max({ std::abs(X1), std::abs(Y1), std::abs(X2), std::abs(Y2) }) > (int64_t)INT32_MAX) {
                if (pos < bad) { bad = pos; badbox[0] = X1; badbox[1] = Y1; badbox[2] = X2; badbox[3] = Y2; }
                std::memset(dst + pos * 4, 0, 16);
            } else {
                int32_t* o = dst + pos * 4;
                o[0] = (int32_t)X1; o[1] = (int32_t)Y1; o[2] = (int32_t)X2; o[3] = (int32_t)Y2;
                if (X1 < xmin) xmin = X1;
                if (Y1 < ymin) ymin = Y1;
                if (X2 > xmax) xmax = X2;
                if (Y2 > ymax) ymax = Y2;
            }
            ++pos;
        }
    }
    void subtree(int32_t ci, const Map& m) {
        if (cnt[(size_t)ci] == 0) return;
        const PCell& c = P->cells[(size_t)ci];
        own(ci, m);
        places(c, 0, c.in.size(), m);
    }
    void elements(const PCell& c, uint64_t k, int64_t e0, int64_t e1, const Map& m) {
        const PInst& in = c.in[k]; const int64_t cols = P->cols(in);
        for (int64_t e = e0; e < e1; ++e) subtree(in.child, compose(m, P->element(in, e % cols, e / cols)));
    }
    void places(const PCell& c, uint64_t k0, uint64_t k1, const Map& m) {
        for (uint64_t k = k0; k < k1; ++k) {
            const PInst& in = c.in[k];
            if (cnt[(size_t)in.child] == 0) continue;
            const int64_t rows = P->rows(in), cols = P->cols(in);
            for (int64_t r = 0; r < rows; ++r)
                for (int64_t col = 0; col < cols; ++col)
                    subtree(in.child, compose(m, P->element(in, col, r)));
        }
    }
};

} // namespace

extern "C" ldb_flat_plan_t* ldb_flat_plan_create(ldb_file_t* fh, const char* top_cell, int consume,
                                                 int* consumed) { LDB_API_TRY
    if (consumed) *consumed = 0;
    auto* f = (LdbFile*)fh;
    if (!f) return nullptr;
    std::unique_ptr<ldb_flat_plan> P(new ldb_flat_plan());
    try {
        const std::vector<LdbCell*> tops = plan_tops(f, top_cell);
        const CellList L(f);
        std::shared_ptr<CellSplit> S = ldb_split_cells(L.v);
        if (!S) throw Unsupported("a box coordinate does not fit 32 bits");
        if (!(top_cell && top_cell[0])) { bool gf = true; if (!ldb_note_hier_stats(f, &gf, S.get())) gf = ldb_geometry_is_flat(f); ldb_note_geometry_flat(f->path, gf); }
        Validator V{ f, S.get(), &L, {}, {}, {} };
        for (LdbCell* t : tops) V.visit(t, 0);
        Builder B{ f, P.get(), {}, {}, {}, &V };
        // taking the cells apart is safe only when no build step can fail any more, and when
        // no external library resolves a name by whether the local cell is empty
        B.consume = consume && V.can_consume && f->external_libs.empty();
        if (B.consume) {                                  // the boxes are in the split
            if (consumed) *consumed = 1;
            f->cells_consumed = true;
            for (auto& c : f->cells) { std::vector<LdbBoxElem>().swap(c.boxes); std::vector<uint8_t>().swap(c.boxes_compact); }
        }
        for (LdbCell* t : tops) P->tops.push_back(B.visit(t, 0));
        if (!consume && f->external_libs.empty()) f->split = S;
        P->sum_kids();
        P->totals.resize(P->slots.size());
        for (size_t s = 0; s < P->slots.size(); ++s) {
            const std::vector<uint64_t> cnt = P->counts((int32_t)s);
            uint64_t tot = 0;
            for (int32_t t : P->tops)
                if (__builtin_add_overflow(tot, cnt[(size_t)t], &tot)) throw Unsupported("flattened box count overflows 64 bits");
            P->totals[s] = tot;
        }
    } catch (const Unsupported& e) {
        ldb_set_last_error((std::string("ldb_flat_plan_create: ") + e.what()).c_str());
        return nullptr;
    }
    P->filled.assign(P->slots.size(), 0);
    return P.release();
 LDB_API_CATCH(nullptr) }

extern "C" int ldb_flat_plan_nlayers(const ldb_flat_plan_t* p) { LDB_API_TRY
    return p ? (int)p->slots.size() : 0;
 LDB_API_CATCH(0) }

extern "C" int ldb_flat_plan_layer(const ldb_flat_plan_t* p, int i, int* layer, int* datatype, int64_t* nboxes) { LDB_API_TRY
    if (!p || i < 0 || (size_t)i >= p->slots.size()) return -1;
    if (layer) *layer = p->slots[(size_t)i].first;
    if (datatype) *datatype = p->slots[(size_t)i].second;
    if (nboxes) *nboxes = (int64_t)p->totals[(size_t)i];
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_flat_plan_fill_i32(ldb_flat_plan_t* p, int i, int32_t* dst, int64_t n,
                                      int64_t ext[4], int64_t bad[5]) { LDB_API_TRY
    if (!p || !dst || i < 0 || (size_t)i >= p->slots.size()) return -1;
    if (p->filled[(size_t)i]) { ldb_set_last_error("ldb_flat_plan_fill_i32: layer already filled"); return -1; }
    if (n != (int64_t)p->totals[(size_t)i]) return -1;
    const int32_t slot = (int32_t)i;
    const std::vector<uint64_t> cnt = p->counts(slot);
    const int nth = (uint64_t)n < 262144 ? 1 : plan_threads();
    Filler F{ p, slot, cnt, std::max<uint64_t>(65536, (uint64_t)n / ((uint64_t)nth * 16)), {} };
    uint64_t off = 0;
    for (int32_t t : p->tops) off = F.gen(t, Map(), off);
    if (off != (uint64_t)n) { ldb_set_last_error("ldb_flat_plan_fill_i32: internal count mismatch"); return -1; }

    std::atomic<size_t> next{ 0 };
    std::atomic<bool> mismatch{ false };
    struct Part { int64_t xmin = INT64_MAX, ymin = INT64_MAX, xmax = INT64_MIN, ymax = INT64_MIN; uint64_t bad = UINT64_MAX; int64_t bb[4] = {0,0,0,0}; };
    std::vector<Part> parts((size_t)nth);
    auto work = [&](int w) {
        Part& pt = parts[(size_t)w];
        for (;;) {
            const size_t k = next.fetch_add(1);
            if (k >= F.tasks.size()) break;
            const Task& t = F.tasks[k];
            Sink s{ dst, p, slot, cnt };
            s.pos = t.off;
            if (t.own) s.own(t.cell, t.m);
            if (t.e1 >= 0) s.elements(p->cells[(size_t)t.cell], t.i0, t.e0, t.e1, t.m); else s.places(p->cells[(size_t)t.cell], t.i0, t.i1, t.m);
            if (s.pos - t.off != t.count) mismatch = true;
            if (s.xmin < pt.xmin) pt.xmin = s.xmin;
            if (s.ymin < pt.ymin) pt.ymin = s.ymin;
            if (s.xmax > pt.xmax) pt.xmax = s.xmax;
            if (s.ymax > pt.ymax) pt.ymax = s.ymax;
            if (s.bad < pt.bad) { pt.bad = s.bad; std::memcpy(pt.bb, s.badbox, sizeof pt.bb); }
        }
    };
    if (nth <= 1 || F.tasks.size() <= 1) work(0);
    else {
        std::vector<std::thread> th;
        const int nt = (int)std::min<size_t>((size_t)nth, F.tasks.size());
        for (int w = 1; w < nt; ++w) th.emplace_back(work, w);
        work(0);
        for (auto& t : th) t.join();
    }
    p->filled[(size_t)i] = 1;
    p->sboxes[(size_t)slot].reset();                        // this layer's own boxes are done
    if (mismatch) { ldb_set_last_error("ldb_flat_plan_fill_i32: internal count mismatch"); return -1; }
    Part all;
    for (auto& pt : parts) {
        all.xmin = std::min(all.xmin, pt.xmin); all.ymin = std::min(all.ymin, pt.ymin);
        all.xmax = std::max(all.xmax, pt.xmax); all.ymax = std::max(all.ymax, pt.ymax);
        if (pt.bad < all.bad) { all.bad = pt.bad; std::memcpy(all.bb, pt.bb, sizeof all.bb); }
    }
    if (ext) { ext[0] = all.xmin; ext[1] = all.ymin; ext[2] = all.xmax; ext[3] = all.ymax; }
    if (all.bad != UINT64_MAX) {                       // first box (in walk order) outside int32
        if (bad) { bad[0] = (int64_t)all.bad; for (int j = 0; j < 4; ++j) bad[j + 1] = all.bb[j]; }
        return 3;
    }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" void ldb_flat_plan_free(ldb_flat_plan_t* p) { LDB_API_TRY
    delete p;
 LDB_API_CATCH_VOID }

// Low-memory form of a file opened without LDB_OPEN_LOW_MEMORY (cells with at least
// `threshold` boxes compacted and spilled to disk), as ldb_open_opts with LOW_MEMORY does.
void ldb_apply_low_memory_impl(LdbFile* f, uint64_t threshold);   // layoutdb.cpp
extern "C" void ldb_apply_low_memory(ldb_file_t* fh, int64_t threshold) { LDB_API_TRY
    auto* f = (LdbFile*)fh;
    if (!f) return;
    ldb_apply_low_memory_impl(f, threshold > 0 ? (uint64_t)threshold : 0);
 LDB_API_CATCH_VOID }
