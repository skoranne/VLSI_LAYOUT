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
#include "layoutdb_hier.h"
#include "ldb_guard.hpp"
#include "flat_xform.hpp"
#include "compact_boxes.hpp"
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
    uint64_t inst_begin = 0, inst_end = 0;   // placements in Plan::insts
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
};

} // namespace

struct ldb_flat_plan {
    std::vector<PCell> cells;
    std::vector<PInst> insts;
    std::vector<PArr> arrs;
    // own boxes of all cells, per slot (4 int32 per box, local coordinates); a slot's vector is
    // released once its layer has been filled
    std::vector<std::vector<int32_t>> sboxes;
    std::vector<uint8_t> filled;
    std::vector<int32_t> topo;                         // children before parents
    std::vector<int32_t> tops;
    std::vector<std::pair<int, int>> slots;            // (layer, datatype), first-appearance order
    std::vector<uint64_t> totals;                      // flattened boxes per slot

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
            for (uint64_t k = c.inst_begin; k < c.inst_end; ++k) {
                const PInst& in = insts[k];
                uint64_t p = 0;
                if (__builtin_mul_overflow(mult(in), cnt[(size_t)in.child], &p) || __builtin_add_overflow(n, p, &n))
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

// Non-destructive check of everything the build can reject, so that the build may then take
// the cells apart as it goes (consume). Resolves every placement once (`kids`, in instance
// order, nullptr for a missing cell) for the build to reuse.
struct Validator {
    LdbFile* f;
    std::unordered_map<const LdbCell*, uint8_t> st;          // 1 on the DFS path, 2 done
    std::unordered_map<const LdbCell*, uint64_t> bound;      // flattened boxes, upper bound
    std::unordered_map<const LdbCell*, std::vector<LdbCell*>> kids;
    bool can_consume = true;

    static bool fits(int64_t v) { return v >= INT32_MIN && v <= INT32_MAX; }

    uint64_t visit(LdbCell* cp, size_t depth) {
        auto it = st.find(cp);
        if (it != st.end()) {
            if (it->second == 1) throw Unsupported("hierarchy has a cycle through cell '" + cp->name + "'");
            return bound[cp];
        }
        ldb_limits::check_depth(depth, "flatten", cp->name);
        st[cp] = 1;
        uint64_t n = 0;
        if (!cp->boxes.empty()) n = cp->boxes.size();
        else if (!cp->boxes_compact.empty()) {
            const uint8_t* q = cp->boxes_compact.data();
            n = compact::dec_uvar(q, q + cp->boxes_compact.size());
        } else if (cp->boxes_on_disk) can_consume = false;                  // count unknown here
        if (n && (!cp->cell_ext.valid || !fits(cp->cell_ext.xmin) || !fits(cp->cell_ext.ymin) ||
                  !fits(cp->cell_ext.xmax) || !fits(cp->cell_ext.ymax)))
            can_consume = false;                                             // the build decides
        std::vector<LdbCell*> ks;
        ks.reserve(cp->instances.size());
        for (const auto& in : cp->instances) {
            LdbCell* ch = ldb_find_cell_with_libs(f, in.ref_name);
            ks.push_back(ch);
            if (!ch) continue;
            int8_t m[4];
            if (!ortho_of(in.tr, m)) throw Unsupported("non-orthogonal placement of '" + in.ref_name + "' in '" + cp->name + "'");
            const uint64_t cb = visit(ch, depth + 1);
            const uint64_t mult = (uint64_t)std::max<int64_t>(1, in.tr.cols) * (uint64_t)std::max<int64_t>(1, in.tr.rows);
            uint64_t p = 0;
            if (__builtin_mul_overflow(mult, cb, &p) || __builtin_add_overflow(n, p, &n)) { can_consume = false; n = UINT64_MAX; }
        }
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
    std::unordered_map<uint64_t, int32_t> slot_of;
    Validator* V = nullptr;     // placements already resolved
    bool consume = false;       // free each cell's boxes and placements once copied

    int last_layer = 0, last_dt = 0; int32_t last_slot = -1;
    int32_t slot(int layer, int dt) {
        if (last_slot >= 0 && layer == last_layer && dt == last_dt) return last_slot;
        last_layer = layer; last_dt = dt;
        last_slot = slot_lookup(layer, dt);
        return last_slot;
    }
    int32_t slot_lookup(int layer, int dt) {
        const uint64_t k = ((uint64_t)(uint32_t)layer << 32) | (uint32_t)dt;
        auto it = slot_of.find(k);
        if (it != slot_of.end()) return it->second;
        const int32_t s = (int32_t)P->slots.size();
        P->slots.push_back({ layer, dt });
        P->sboxes.emplace_back();
        slot_of.emplace(k, s);
        return s;
    }

    static bool fits(int64_t v) { return v >= INT32_MIN && v <= INT32_MAX; }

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
        {   // own boxes: non-degenerate ones, grouped by slot (stable), slots in first-appearance order
            std::vector<LdbBoxElem> scratch;
            const std::vector<LdbBoxElem>* bs = &cp->boxes;
            if (cp->boxes.empty() && (!cp->boxes_compact.empty() || cp->boxes_on_disk)) {
                scratch = ldb_load_boxes_on_demand(*cp); bs = &scratch;
            }
            std::vector<int32_t> bslot; bslot.reserve(bs->size());
            std::vector<std::pair<int32_t, uint64_t>> cnt;   // (slot, count) in first-appearance order
            size_t cj = 0;                                    // entry of the previous box
            for (const auto& b : *bs) {
                if (b.x1 == b.x2 || b.y1 == b.y2) { bslot.push_back(-1); continue; }
                if (!fits(b.x1) || !fits(b.y1) || !fits(b.x2) || !fits(b.y2))
                    throw Unsupported("cell '" + cp->name + "' has a box coordinate outside 32 bits");
                const int32_t s = slot(b.layer, b.datatype);
                bslot.push_back(s);
                if (cj < cnt.size() && cnt[cj].first == s) { ++cnt[cj].second; continue; }
                cj = 0;
                while (cj < cnt.size() && cnt[cj].first != s) ++cj;
                if (cj == cnt.size()) cnt.push_back({ s, 0 });
                ++cnt[cj].second;
            }
            std::sort(cnt.begin(), cnt.end());
            std::vector<SlotRange> own; own.reserve(cnt.size());
            for (auto& sc : cnt) {
                std::vector<int32_t>& sb = P->sboxes[(size_t)sc.first];
                const uint64_t b0 = sb.size() / 4;
                own.push_back({ sc.first, b0, b0 + sc.second });
                sb.resize((size_t)(b0 + sc.second) * 4);
            }
            std::vector<uint64_t> fill(own.size());
            for (size_t j = 0; j < own.size(); ++j) fill[j] = own[j].begin;
            size_t j = 0;
            for (size_t i = 0; i < bs->size(); ++i) {
                const int32_t s = bslot[i];
                if (s < 0) continue;
                if (own[j].slot != s) { j = 0; while (own[j].slot != s) ++j; }
                int32_t* q = &P->sboxes[(size_t)s][(size_t)fill[j]++ * 4];
                const auto& b = (*bs)[i];
                q[0] = (int32_t)b.x1; q[1] = (int32_t)b.y1; q[2] = (int32_t)b.x2; q[3] = (int32_t)b.y2;
            }
            P->cells[(size_t)ci].own = std::move(own);
        }
        // placements: resolve and check them all before recursing (insts stay contiguous per cell)
        std::vector<std::pair<LdbCell*, PInst>> pl;
        pl.reserve(cp->instances.size());
        const std::vector<LdbCell*>* ks = nullptr;
        if (V) { auto kt = V->kids.find(cp); if (kt != V->kids.end()) ks = &kt->second; }
        for (size_t k = 0; k < cp->instances.size(); ++k) {
            const LdbInstance& in = cp->instances[k];
            LdbCell* ch = ks ? (*ks)[k] : ldb_find_cell_with_libs(f, in.ref_name);
            if (!ch) continue;                                        // missing cell: skipped
            int8_t om[4];
            if (!ortho_of(in.tr, om))
                throw Unsupported("non-orthogonal placement of '" + in.ref_name + "' in '" + cp->name + "'");
            PInst p{};
            p.child = -1; p.arr = -1;
            p.a = om[0]; p.b = om[1]; p.c = om[2]; p.d = om[3];
            p.ox = in.tr.ox; p.oy = in.tr.oy;
            const int64_t cols = std::max<int64_t>(1, in.tr.cols), rows = std::max<int64_t>(1, in.tr.rows);
            if (cols > 1 || rows > 1) {
                p.arr = (int32_t)P->arrs.size();
                P->arrs.push_back({ cols, rows, in.tr.dx, in.tr.dy, in.tr.row_dx, in.tr.row_dy });
            }
            pl.push_back({ ch, p });
        }
        if (consume) {                     // everything of this cell is in the plan now
            std::vector<LdbBoxElem>().swap(cp->boxes);
            std::vector<uint8_t>().swap(cp->boxes_compact);
            std::vector<LdbInstance>().swap(cp->instances);
        }
        for (auto& e : pl) e.second.child = visit(e.first, depth + 1);
        PCell& c = P->cells[(size_t)ci];
        c.inst_begin = P->insts.size();
        for (auto& e : pl) P->insts.push_back(e.second);
        c.inst_end = P->insts.size();
        state[(size_t)ci] = 2;
        P->topo.push_back(ci);                                        // post-order
        return ci;
    }
};

// The same tops as ldb_iterate_boxes_hier: the named cell, else every cell of indegree 0 in
// file order, else (all cells in cycles) every cell.
std::vector<LdbCell*> plan_tops(LdbFile* f, const char* top_cell) {
    std::vector<LdbCell*> tops;
    if (top_cell && top_cell[0]) {
        LdbCell* t = ldb_find_cell_with_libs(f, std::string(top_cell));
        ldb_check_flat_work(f, t, "ldb_iterate_boxes_hier");
        if (t) tops.push_back(t);
        return tops;
    }
    std::map<std::string, int> indeg;
    for (auto& c : f->cells) { indeg[c.name]; for (auto& r : c.refs) indeg[r]++; for (auto& ins : c.instances) indeg[ins.ref_name]++; }
    bool any = false;
    for (auto& c : f->cells) {
        if (indeg[c.name] != 0) continue;
        any = true;
        LdbCell* t = ldb_find_cell_with_libs(f, c.name);
        ldb_check_flat_work(f, t, "ldb_iterate_boxes_hier");
        if (t) tops.push_back(t);
    }
    if (!any) throw Unsupported("no top cell (cyclic hierarchy)");
    return tops;
}

int plan_threads() {
    for (const char* v : { "LDB_THREADS", "OMP_NUM_THREADS" }) {
        const char* e = std::getenv(v);
        if (e && *e) { const int n = std::atoi(e); if (n > 0) return std::min(n, 64); }
    }
    const unsigned h = std::thread::hardware_concurrency();
    return h ? (int)std::min(h, 32u) : 4;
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
        if (n <= grain || c.inst_begin == c.inst_end) {
            tasks.push_back({ ci, m, off, n, true, c.inst_begin, c.inst_end });
            return off + n;
        }
        const uint64_t own = c.own_count(slot);
        if (own) { tasks.push_back({ ci, m, off, own, true, 0, 0 }); off += own; }
        uint64_t k0 = c.inst_begin, acc = 0, coff = off;
        auto flush = [&](uint64_t k1) {
            if (acc) tasks.push_back({ ci, m, coff, acc, false, k0, k1 });
            acc = 0; k0 = k1; coff = off;
        };
        for (uint64_t k = c.inst_begin; k < c.inst_end; ++k) {
            const PInst& in = P->insts[k];
            const uint64_t tot = P->mult(in) * cnt[(size_t)in.child];   // no overflow: checked in counts()
            if (tot > grain) {
                flush(k);
                const int64_t rows = P->rows(in), cols = P->cols(in);
                for (int64_t r = 0; r < rows; ++r)
                    for (int64_t col = 0; col < cols; ++col)
                        off = gen(in.child, compose(m, P->element(in, col, r)), off);
                k0 = k + 1; coff = off;
            } else {
                off += tot; acc += tot;
                if (acc >= grain) flush(k + 1);
            }
        }
        flush(c.inst_end);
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
        const int32_t* q = P->sboxes[(size_t)slot].data() + r->begin * 4;
        const int32_t* qe = P->sboxes[(size_t)slot].data() + r->end * 4;
        for (; q < qe; q += 4) {
            const int64_t x1 = q[0], y1 = q[1], x2 = q[2], y2 = q[3];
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
        places(c.inst_begin, c.inst_end, m);
    }
    void places(uint64_t k0, uint64_t k1, const Map& m) {
        for (uint64_t k = k0; k < k1; ++k) {
            const PInst& in = P->insts[k];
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
        Validator V{ f, {}, {}, {} };
        for (LdbCell* t : tops) V.visit(t, 0);
        Builder B{ f, P.get(), {}, {}, {} };
        B.V = &V;
        // taking the cells apart is safe only when no build step can fail any more, and when
        // no external library resolves a name by whether the local cell is empty
        B.consume = consume && V.can_consume && f->external_libs.empty();
        if (B.consume && consumed) *consumed = 1;
        for (LdbCell* t : tops) P->tops.push_back(B.visit(t, 0));
        if (B.consume) {
            for (auto& c : f->cells) { std::vector<LdbBoxElem>().swap(c.boxes); std::vector<uint8_t>().swap(c.boxes_compact); }
            f->cells_consumed = true;
        }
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
    for (auto& sb : P->sboxes) sb.shrink_to_fit();
    P->insts.shrink_to_fit();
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
            s.places(t.i0, t.i1, t.m);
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
    std::vector<int32_t>().swap(p->sboxes[(size_t)slot]);   // this layer's own boxes are done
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
