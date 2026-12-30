// hier_connect.cpp -- polygons and nets of a layer stack by holder cells (hier_connect.hpp).
#include "hier_connect.hpp"
#include "hier_prune.hpp"
#include "region_split.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <functional>
#include <tuple>
#include <map>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <shared_mutex>
#include <stdexcept>
#include <unordered_map>

namespace hb {
namespace {
using detail::cdims;
using detail::covl;
using detail::elem_xf;
using detail::elems_in;
using detail::inv_window;
using detail::par_for;

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// closed intersection of two closed boxes that meet
inline Box cisect(const Box& a, const Box& b) {
    return Box{ std::max(a.x1, b.x1), std::max(a.y1, b.y1), std::min(a.x2, b.x2), std::min(a.y2, b.y2) };
}
// 0: unrelated, 1: one polygon (and so one net), 2: one net only (cut on routing)
// pt: only the test mutation 3 (boxes that meet in a point taken as one polygon)
inline int relate(int ka, const Box& a, int kb, const Box& b, bool pt = false) {
    if (ka == kb) {
        int64_t dx, dy; cdims(a, b, dx, dy);
        if (dx < 0 || dy < 0) return 0;
        return (pt || dx > 0 || dy > 0) ? 1 : 0;
    }
    if (ka - kb == 1 || kb - ka == 1) return ovl(a, b) ? 2 : 0;
    return 0;
}
inline uint32_t morton16(uint32_t x, uint32_t y) {
    auto sp = [](uint32_t v) { v &= 0xFFFF; v = (v | v << 8) & 0x00FF00FF; v = (v | v << 4) & 0x0F0F0F0F; v = (v | v << 2) & 0x33333333; v = (v | v << 1) & 0x55555555; return v; };
    return sp(x) | sp(y) << 1;
}

// Static tree over boxes that are read through an accessor; closed-window queries.
struct BIndex {
    static constexpr size_t F = 8;
    size_t n = 0;
    std::vector<uint32_t> id;        // leaf order
    std::vector<Box> mbr;            // level 0 (groups of F items) first, the root last
    std::vector<size_t> lv;          // start of each level; lv.back() = mbr.size()
    template <class At> void build(size_t n_, At&& at) {
        n = n_; id.clear(); mbr.clear(); lv.clear();
        if (n > UINT32_MAX) throw std::runtime_error("hier_connect: more than 2^32 boxes in one cell layer");
        if (n <= 2 * F) return;
        Box h = at(0);
        for (size_t i = 1; i < n; ++i) h = hull(h, at((uint32_t)i));
        const double sx = 65535.0 / (double)std::max<int64_t>(1, h.x2 - h.x1), sy = 65535.0 / (double)std::max<int64_t>(1, h.y2 - h.y1);
        std::vector<std::pair<uint32_t, uint32_t>> key(n);
        par_for((n + 65535) >> 16, true, 1, [&](size_t blk) {
            for (size_t i = blk << 16; i < std::min(n, (blk + 1) << 16); ++i) {
                const Box b = at((uint32_t)i);
                const double cx = ((double)b.x1 + (double)b.x2) * 0.5 - (double)h.x1, cy = ((double)b.y1 + (double)b.y2) * 0.5 - (double)h.y1;
                key[i] = { morton16((uint32_t)(cx * sx), (uint32_t)(cy * sy)), (uint32_t)i };
            }
        });
        detail::par_sort(key.begin(), key.end(), [](const std::pair<uint32_t, uint32_t>& a, const std::pair<uint32_t, uint32_t>& b) { return a < b; });
        id.resize(n);
        for (size_t i = 0; i < n; ++i) id[i] = key[i].second;
        std::vector<std::pair<uint32_t, uint32_t>>().swap(key);
        size_t cnt = (n + F - 1) / F;
        lv.push_back(0); mbr.resize(cnt);
        par_for((cnt + 4095) >> 12, true, 1, [&](size_t blk) {
            for (size_t gi = blk << 12; gi < std::min(cnt, (blk + 1) << 12); ++gi) {
                Box m = at(id[gi * F]);
                for (size_t i = gi * F + 1; i < std::min(n, (gi + 1) * F); ++i) m = hull(m, at(id[i]));
                mbr[gi] = m;
            }
        });
        size_t start = 0;
        while (cnt > 1) {
            const size_t nc = (cnt + F - 1) / F, base = mbr.size();
            lv.push_back(base); mbr.resize(base + nc);
            for (size_t gi = 0; gi < nc; ++gi) {
                Box m = mbr[start + gi * F];
                for (size_t i = gi * F + 1; i < std::min(cnt, (gi + 1) * F); ++i) m = hull(m, mbr[start + i]);
                mbr[base + gi] = m;
            }
            start = base; cnt = nc;
        }
        lv.push_back(mbr.size());
    }
    // f(i) for every item whose closed box meets w; f returns true to stop.  Returns true if stopped.
    template <class At, class Fn> bool query(const Box& w, At&& at, Fn&& f) const {
        if (n == 0) return false;
        if (lv.empty()) {
            for (uint32_t i = 0; i < n; ++i) if (covl(at(i), w)) if (f(i)) return true;
            return false;
        }
        return visit(lv.size() - 2, 0, w, at, f);
    }
private:
    template <class At, class Fn> bool visit(size_t level, size_t gi, const Box& w, At& at, Fn& f) const {
        if (!covl(mbr[lv[level] + gi], w)) return false;
        if (level == 0) {
            for (size_t i = gi * F; i < std::min(n, (gi + 1) * F); ++i) if (covl(at(id[i]), w)) if (f(id[i])) return true;
            return false;
        }
        const size_t cnt = lv[level] - lv[level - 1];
        for (size_t c = gi * F; c < std::min(cnt, (gi + 1) * F); ++c) if (visit(level - 1, c, w, at, f)) return true;
        return false;
    }
};

// Uniform grid over boxes read through an accessor; closed-window queries.  A box is entered in
// every cell its closed extent meets (long wires in many: the cells grow until that stays within
// four entries per box).  A query reports a box once, in the lowest cell of its closed intersection
// with the window.
struct GIndex {
    size_t n = 0;
    int64_t ox = 0, oy = 0, side = 1, nx = 0, ny = 0;
    std::vector<uint64_t> off;
    std::vector<uint32_t> it;
    template <class At> void build(size_t n_, At&& at) {
        n = n_; off.clear(); it.clear(); nx = ny = 0;
        if (n > UINT32_MAX) throw std::runtime_error("hier_connect: more than 2^32 boxes in one cell layer");
        if (n <= 24) return;
        const size_t G = 1u << 16, ng = (n + G - 1) / G;
        std::vector<Box> hs(ng);
        par_for(ng, true, 1, [&](size_t b) { Box h = at((uint32_t)(b * G)); for (size_t i = b * G; i < std::min(n, (b + 1) * G); ++i) h = hull(h, at((uint32_t)i)); hs[b] = h; });
        Box h = hs[0];
        for (const Box& x : hs) h = hull(h, x);
        ox = h.x1; oy = h.y1;
        const double w = (double)(h.x2 - h.x1) + 1, ht = (double)(h.y2 - h.y1) + 1;
        side = std::max<int64_t>(1, (int64_t)std::ceil(std::sqrt(w * ht / ((double)n / 4 + 1))));
        for (;; side *= 2) {
            nx = (h.x2 - h.x1) / side + 1; ny = (h.y2 - h.y1) / side + 1;
            std::atomic<uint64_t> regs(0);
            par_for(ng, true, 1, [&](size_t b) {
                uint64_t r = 0;
                for (size_t i = b * G; i < std::min(n, (b + 1) * G); ++i) { const Box q = at((uint32_t)i); r += (uint64_t)((q.x2 - ox) / side - (q.x1 - ox) / side + 1) * (uint64_t)((q.y2 - oy) / side - (q.y1 - oy) / side + 1); }
                regs += r;
            });
            if (regs.load() <= 8 * (uint64_t)n + 64 || (nx == 1 && ny == 1)) break;
        }
        off.assign((size_t)(nx * ny) + 1, 0);
        for (size_t i = 0; i < n; ++i) {
            const Box q = at((uint32_t)i);
            for (int64_t j = (q.y1 - oy) / side; j <= (q.y2 - oy) / side; ++j) for (int64_t c = (q.x1 - ox) / side; c <= (q.x2 - ox) / side; ++c) ++off[(size_t)(j * nx + c) + 1];
        }
        for (size_t c = 0; c + 1 < off.size(); ++c) off[c + 1] += off[c];
        it.resize((size_t)off.back());
        std::vector<uint64_t> at2(off.begin(), off.end() - 1);
        for (size_t i = 0; i < n; ++i) {
            const Box q = at((uint32_t)i);
            for (int64_t j = (q.y1 - oy) / side; j <= (q.y2 - oy) / side; ++j) for (int64_t c = (q.x1 - ox) / side; c <= (q.x2 - ox) / side; ++c) it[(size_t)at2[(size_t)(j * nx + c)]++] = (uint32_t)i;
        }
    }
    template <class At, class Fn> bool query(const Box& w, At&& at, Fn&& f) const {
        if (n == 0) return false;
        if (nx == 0) {
            for (uint32_t i = 0; i < n; ++i) if (covl(at(i), w)) if (f(i)) return true;
            return false;
        }
        if (w.x2 < ox || w.y2 < oy) return false;
        const int64_t i0 = std::max<int64_t>(0, w.x1 - ox) / side, i1 = std::min(nx - 1, (w.x2 - ox) / side);
        const int64_t j0 = std::max<int64_t>(0, w.y1 - oy) / side, j1 = std::min(ny - 1, (w.y2 - oy) / side);
        for (int64_t j = j0; j <= j1; ++j) for (int64_t c = i0; c <= i1; ++c) {
            const size_t cell = (size_t)(j * nx + c);
            for (uint64_t q = off[cell]; q < off[cell + 1]; ++q) {
                const uint32_t i = it[(size_t)q];
                const Box& b = at(i);
                if (!covl(b, w)) continue;
                if ((std::max(b.x1, w.x1) - ox) / side != c || (std::max(b.y1, w.y1) - oy) / side != j) continue;   // met in a lower cell
                if (f(i)) return true;
            }
        }
        return false;
    }
};

inline uint64_t rhash(uint64_t e, uint32_t n) {
    uint64_t x = e * 0x9E3779B97F4A7C15ull ^ ((uint64_t)n + 0x632BE59BD9B4E019ull) * 0xC2B2AE3D27D4EB4Full;
    x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ull; x ^= x >> 32;
    return x;
}

// References made while the plan is built: (element, node of the child) -> reference number.
struct RefShard {
    std::mutex mu;
    std::vector<uint64_t> e; std::vector<uint32_t> n, id;
    std::vector<uint32_t> slot; uint64_t mask = 0;
    void put(uint32_t r, uint64_t h) { for (h &= mask;; h = (h + 1) & mask) if (!slot[h]) { slot[h] = r + 1; return; } }
    uint32_t get(uint64_t e_, uint32_t n_, uint64_t h0, std::atomic<uint32_t>& next, uint32_t n_own) {
        std::lock_guard<std::mutex> lk(mu);
        if (!slot.empty())
            for (uint64_t h = h0 & mask;; h = (h + 1) & mask) {
                const uint32_t v = slot[h];
                if (!v) break;
                if (e[v - 1] == e_ && n[v - 1] == n_) return id[v - 1];
            }
        const uint32_t r = next.fetch_add(1);
        if ((uint64_t)n_own + r + 2 >= UINT32_MAX) throw std::runtime_error("hier_connect: more than 2^32 nodes in one cell");
        e.push_back(e_); n.push_back(n_); id.push_back(r);
        if (2 * e.size() > slot.size()) {
            size_t cap = 16;
            while (cap < 4 * e.size()) cap *= 2;
            slot.assign(cap, 0); mask = cap - 1;
            for (uint32_t q = 0; q < e.size(); ++q) put(q, rhash(e[q], n[q]));
        } else put((uint32_t)e.size() - 1, h0);
        return r;
    }
};
// One kind of class (0 polygons, 1 nets) of one cell.
struct Clu {
    uint32_t n_own = 0;
    uint32_t frozen = 0;                 // nodes below it have their final root in root[]; later ones are their own
    std::vector<uint32_t> root;          // parent while the cell is built, root afterwards
    // while the plan is built
    uint32_t nsh = 1;
    std::unique_ptr<RefShard[]> sh;
    std::atomic<uint32_t> nref{ 0 };
    // afterwards (finalize): node n_own + r is (element, node of the child), in the order of that pair
    std::vector<uint64_t> ref_elem;
    std::vector<uint32_t> ref_node;
    std::vector<uint32_t> slot;          // open addressing: reference index + 1
    uint64_t mask = 0;
    uint64_t count = 0;                  // classes of the flat subtree
    uint64_t space = 0;                  // numbers the subtree takes
    std::vector<uint64_t> poff;          // numbers before kept placement j (after the cell's own nodes)

    uint32_t nodes() const { return n_own + nref.load(std::memory_order_relaxed); }
    void shards(uint32_t k) { nsh = k; sh.reset(new RefShard[k]); }
    uint32_t get(uint64_t e, uint32_t n) {
        const uint64_t h = rhash(e, n);
        return n_own + sh[nsh == 1 ? 0 : (h >> 48) % nsh].get(e, n, h, nref, n_own);
    }
    void collect() {                     // the references by number; the shards are dropped
        const uint32_t nr = nref.load();
        ref_elem.assign(nr, 0); ref_node.assign(nr, 0);
        for (uint32_t k = 0; k < nsh; ++k) { RefShard& q = sh[k]; for (size_t i = 0; i < q.e.size(); ++i) { ref_elem[q.id[i]] = q.e[i]; ref_node[q.id[i]] = q.n[i]; } }
        sh.reset(); nsh = 0;
    }
    int64_t lookup(uint64_t e, uint32_t n) const {
        if (slot.empty()) return -1;
        for (uint64_t h = rhash(e, n) & mask;; h = (h + 1) & mask) {
            const uint32_t v = slot[h];
            if (!v) return -1;
            if (ref_elem[v - 1] == e && ref_node[v - 1] == n) return (int64_t)v - 1;
        }
    }
    void rehash(size_t want) {
        size_t cap = 16;
        while (cap < 2 * want) cap *= 2;
        slot.assign(cap, 0); mask = cap - 1;
        for (uint32_t r = 0; r < ref_elem.size(); ++r)
            for (uint64_t h = rhash(ref_elem[r], ref_node[r]) & mask;; h = (h + 1) & mask) if (!slot[h]) { slot[h] = r + 1; break; }
    }
};

struct FItem { Box b; int32_t k; uint32_t n[2]; };
struct CellX {
    bool any = false, done = false;
    int level = 0;
    uint64_t mask = 0;                   // layers with geometry in the flat subtree
    std::vector<uint32_t> base;          // own node of box i of layer k: base[k] + i
    std::vector<GIndex> own;
    std::vector<Box> sub;                // per layer: hull of the flat subtree (valid where mask has the bit)
    Box hull;                            // all layers
    std::vector<int> kq, kchild;         // kept placement j: index in NetCell::pl, child
    std::vector<uint64_t> eoff;          // element number of element 0 of kept placement j; one more entry at the end
    std::vector<Box> ehull, phull;       // hull of element 0, of all elements (all layers)
    BIndex places;
    Clu S[2];
    std::vector<uint64_t> lp, lb;        // per layer: flat polygons, flat boxes of the subtree
    std::vector<uint32_t> perm[2];       // renumbering of the references (finalize)
    bool has_flat = false;               // few boxes below: all of them, with their nodes, in the cell's frame
    std::vector<FItem> flat;
};

struct Item { Box b; int32_t k; uint32_t path; uint32_t own; };
struct PathNode { uint32_t parent; int32_t cell; uint64_t elem; };
struct Tpl {
    std::vector<std::array<uint32_t, 3>> p;   // (node of cell 1, node of cell 2, layer)
    std::vector<std::array<uint32_t, 2>> n;
};
struct PairKey {
    int c1, c2, o; int64_t m, tx, ty;
    bool operator==(const PairKey& k) const { return c1 == k.c1 && c2 == k.c2 && o == k.o && m == k.m && tx == k.tx && ty == k.ty; }
};
struct PairHash {
    size_t operator()(const PairKey& k) const {
        uint64_t h = rhash((uint64_t)k.tx, (uint32_t)k.c1) ^ rhash((uint64_t)k.ty, (uint32_t)k.c2) * 31 ^ rhash((uint64_t)k.m, (uint32_t)k.o) * 131;
        return (size_t)h;
    }
};
struct Ev { uint32_t a, b; int8_t s, k; };
struct Scratch { std::vector<PathNode> pa, pb; std::vector<Item> a, b; BIndex ix; std::vector<std::pair<Box, uint32_t>> fb; uint64_t gathers = 0, gathered = 0, classes = 0, uses = 0; };

}  // namespace

class NetPlan {
public:
    std::shared_ptr<const NetDag> g;
    NetOpts o;
    int nl = 0;
    std::vector<CellX> X;
    std::vector<int> order;              // cells below the roots, children first
    std::vector<uint64_t> root_base[2];
    // statistics
    std::atomic<uint64_t> n_elements{ 0 }, n_classes{ 0 }, n_uses{ 0 }, n_gathers{ 0 }, n_gathered{ 0 }, n_unions{ 0 };
    // contacts of two elements by relative placement
    static constexpr size_t NSH = 64;
    struct Shard { std::mutex mu; std::unordered_map<PairKey, std::shared_ptr<const Tpl>, PairHash> m; };
    std::unique_ptr<Shard[]> cache{ new Shard[NSH] };
    std::atomic<size_t> cache_n{ 0 };

    NetPlan(std::shared_ptr<const NetDag> g_, const NetOpts& o_) : g(std::move(g_)), o(o_), nl(g->nl), X(g->cells.size()) {}

    uint32_t rootf(int c, int s, uint32_t id) const { const Clu& u = X[(size_t)c].S[s]; return id < u.frozen ? u.root[id] : id; }

    // ---- order ----
    std::string topo() {
        const size_t nc = X.size();
        std::vector<char> st(nc, 0);
        std::vector<std::pair<int, size_t>> stack;
        for (int r : g->roots) {
            if (r < 0 || (size_t)r >= nc) return "root out of range";
            if (st[(size_t)r]) continue;
            stack.push_back({ r, 0 }); st[(size_t)r] = 1;
            while (!stack.empty()) {
                const int c = stack.back().first;
                const auto& pl = g->cells[(size_t)c].pl;
                if (stack.back().second < pl.size()) {
                    const int ch = pl[stack.back().second++].child;
                    if (ch < 0 || (size_t)ch >= nc) return "placement of an undefined cell in '" + g->cells[(size_t)c].name + "'";
                    if (st[(size_t)ch] == 1) return "cell '" + g->cells[(size_t)ch].name + "' is placed below itself";
                    if (!st[(size_t)ch]) { st[(size_t)ch] = 1; stack.push_back({ ch, 0 }); }
                } else { st[(size_t)c] = 2; order.push_back(c); stack.pop_back(); }
            }
        }
        return "";
    }

    // ---- per cell: hulls and indexes (children done) ----
    void index_cell(int c) {
        CellX& x = X[(size_t)c]; const NetCell& cell = g->cells[(size_t)c];
        x.base.assign((size_t)nl + 1, 0); x.own.resize((size_t)nl); x.sub.assign((size_t)nl, Box{}); x.lb.assign((size_t)nl, 0);
        uint64_t tot = 0; bool first = true;
        for (int k = 0; k < nl; ++k) {
            const auto& v = cell.L[(size_t)k];
            x.base[(size_t)k] = (uint32_t)tot; tot += v.size();
            if (tot >= UINT32_MAX) throw std::runtime_error("hier_connect: more than 2^32 own boxes in cell '" + cell.name + "'");
            x.lb[(size_t)k] = v.size();
            if (v.empty()) continue;
            for (const Box& b : v) if (!okb(b)) throw std::runtime_error("hier_connect: box without area in cell '" + cell.name + "'");
            x.own[(size_t)k].build(v.size(), [&](uint32_t i) -> const Box& { return v[i]; });
            Box h = v[0];
            for (const Box& b : v) h = hull(h, b);
            x.sub[(size_t)k] = h; x.mask |= 1ull << k;
            x.hull = first ? h : hull(x.hull, h); first = false;
        }
        x.base[(size_t)nl] = (uint32_t)tot;
        uint64_t e = 0;
        for (size_t q = 0; q < cell.pl.size(); ++q) {
            const Place& p = cell.pl[q]; const CellX& y = X[(size_t)p.child];
            if (!y.any) continue;
            if (p.cols < 1 || p.rows < 1) continue;
            x.kq.push_back((int)q); x.kchild.push_back(p.child); x.eoff.push_back(e);
            const unsigned __int128 ne = (unsigned __int128)p.cols * (unsigned __int128)p.rows;
            if (ne > (1ull << 62) || e + (uint64_t)ne < e) throw std::runtime_error("hier_connect: too many elements in cell '" + cell.name + "'");
            e += (uint64_t)ne;
            auto arr = [&](const Box& b0) {
                Box h = b0;
                for (int ck = 0; ck < 2; ++ck) for (int cr = 0; cr < 2; ++cr) {
                    const int64_t kk = ck ? p.cols - 1 : 0, r = cr ? p.rows - 1 : 0, dx = kk * p.ux + r * p.vx, dy = kk * p.uy + r * p.vy;
                    h = hull(h, Box{ b0.x1 + dx, b0.y1 + dy, b0.x2 + dx, b0.y2 + dy });
                }
                return h;
            };
            const Box e0 = p.t.apply(y.hull), ph = arr(e0);
            x.ehull.push_back(e0); x.phull.push_back(ph);
            x.hull = first ? ph : hull(x.hull, ph); first = false;
            for (int k = 0; k < nl; ++k) if (y.mask >> k & 1) {
                const Box hk = arr(p.t.apply(y.sub[(size_t)k]));
                x.sub[(size_t)k] = (x.mask >> k & 1) ? hull(x.sub[(size_t)k], hk) : hk; x.mask |= 1ull << k;
            }
            for (int k = 0; k < nl; ++k) x.lb[(size_t)k] += (uint64_t)ne * y.lb[(size_t)k];
        }
        x.eoff.push_back(e);
        x.places.build(x.kq.size(), [&](uint32_t j) -> const Box& { return x.phull[j]; });
        x.any = !first;
        for (int s = 0; s < 2; ++s) { x.S[s].n_own = (uint32_t)tot; x.S[s].shards(tot + e > 20000 ? 64 : 1); }
    }

    // ---- boxes of a subtree in a window ----
    // The boxes of the layers in `lm` below cell c that meet the closed window w of the target frame
    // (T: c -> target).  false: more than cap.
    bool gather(int c, const Xf& T, const Box& w, uint64_t lm, std::vector<PathNode>& P, uint32_t path, std::vector<Item>& out, size_t cap) const {
        const CellX& x = X[(size_t)c]; const NetCell& cell = g->cells[(size_t)c];
        const Box wc = inv_window(T, w);
        for (int k = 0; k < nl; ++k) {
            if (!(lm >> k & 1) || !(x.mask >> k & 1) || !covl(x.sub[(size_t)k], wc)) continue;
            const auto& v = cell.L[(size_t)k];
            if (v.empty()) continue;
            x.own[(size_t)k].query(wc, [&](uint32_t i) -> const Box& { return v[i]; }, [&](uint32_t i) {
                const Box b = T.apply(v[i]);
                if (covl(b, w)) out.push_back(Item{ b, k, path, x.base[(size_t)k] + i });
                return false;
            });
        }
        if (out.size() > cap) return false;
        bool ok = true;
        x.places.query(wc, [&](uint32_t j) -> const Box& { return x.phull[j]; }, [&](uint32_t j) {
            const int cc = x.kchild[j];
            if (!(X[(size_t)cc].mask & lm)) return false;
            const Place& p = cell.pl[(size_t)x.kq[j]];
            elems_in(p, x.ehull[j], wc, [&](int64_t kk, int64_t r) {
                if (!ok) return;
                const size_t mark = P.size(), before = out.size();
                if (mark >= UINT32_MAX) throw std::runtime_error("hier_connect: window path too long");
                P.push_back(PathNode{ path, cc, x.eoff[j] + (uint64_t)(kk + r * p.cols) });
                if (!gather(cc, T.compose(elem_xf(p, kk, r)), w, lm, P, (uint32_t)mark, out, cap)) ok = false;
                if (out.size() == before && P.size() == mark + 1) P.pop_back();
            });
            return !ok;
        });
        return ok;
    }
    // node of the path's root cell that stands for the item (references are made on the way up)
    uint32_t resolve(int s, const std::vector<PathNode>& P, const Item& it) {
        uint32_t id = it.own, cur = it.path;
        while (cur != 0) {
            const PathNode& pn = P[cur];
            id = X[(size_t)P[pn.parent].cell].S[s].get(pn.elem, rootf(pn.cell, s, id));
            cur = pn.parent;
        }
        return id;
    }

    // ---- contacts between the subtrees of two cells ----
    void pair_window(int c1, const Xf& T1, int c2, const Xf& T2, const Box& w, Scratch& sc, Tpl& out, int depth) {
        const uint64_t m1 = X[(size_t)c1].mask, m2 = X[(size_t)c2].mask;
        const uint64_t n1 = m1 | m1 << 1 | m1 >> 1, n2 = m2 | m2 << 1 | m2 >> 1;
        if (X[(size_t)c1].has_flat && X[(size_t)c2].has_flat) {          // two small cells: their lists
            const auto& f1 = X[(size_t)c1].flat; const auto& f2 = X[(size_t)c2].flat;
            sc.fb.clear();
            for (uint32_t j = 0; j < f2.size(); ++j) { const Box b2 = T2.apply(f2[j].b); if (covl(b2, w)) sc.fb.push_back({ b2, j }); }
            if (sc.fb.empty()) return;
            for (const FItem& i1 : f1) {
                const Box b1 = T1.apply(i1.b);
                if (!covl(b1, w)) continue;
                for (const auto& q : sc.fb) {
                    const FItem& i2 = f2[q.second];
                    const int r = relate(i1.k, b1, i2.k, q.first, o.mutate == 3);
                    if (!r) continue;
                    out.n.push_back({ i1.n[1], i2.n[1] });
                    if (r == 1) out.p.push_back({ i1.n[0], i2.n[0], (uint32_t)i1.k });
                }
            }
            return;
        }
        const bool split = (w.x2 - w.x1 > 1 || w.y2 - w.y1 > 1) && depth < 60;
        const size_t cap = split ? o.gather_cap : SIZE_MAX;
        sc.pa.assign(1, PathNode{ 0, c1, 0 }); sc.pb.assign(1, PathNode{ 0, c2, 0 }); sc.a.clear(); sc.b.clear();
        sc.gathers += 2;
        const bool ok = gather(c1, T1, w, m1 & n2, sc.pa, 0, sc.a, cap) && gather(c2, T2, w, m2 & n1, sc.pb, 0, sc.b, cap);
        if (!ok) {      // too many boxes: two closed halves that share their cut line, so no contact is lost
            Box wa = w, wb = w;
            if (w.x2 - w.x1 >= w.y2 - w.y1) { const int64_t xm = w.x1 + (w.x2 - w.x1) / 2; wa.x2 = xm; wb.x1 = xm; }
            else { const int64_t ym = w.y1 + (w.y2 - w.y1) / 2; wa.y2 = ym; wb.y1 = ym; }
            pair_window(c1, T1, c2, T2, wa, sc, out, depth + 1);
            pair_window(c1, T1, c2, T2, wb, sc, out, depth + 1);
            return;
        }
        sc.gathered += sc.a.size() + sc.b.size();
        if (sc.a.empty() || sc.b.empty()) return;
        auto hit = [&](const Item& ia, const Item& ib) {
            const int r = relate(ia.k, ia.b, ib.k, ib.b, o.mutate == 3);
            if (!r) return;
            out.n.push_back({ rootf(c1, 1, resolve(1, sc.pa, ia)), rootf(c2, 1, resolve(1, sc.pb, ib)) });
            if (r == 1) out.p.push_back({ rootf(c1, 0, resolve(0, sc.pa, ia)), rootf(c2, 0, resolve(0, sc.pb, ib)), (uint32_t)ia.k });
        };
        if (sc.a.size() * sc.b.size() <= 4096) {
            for (const Item& ia : sc.a) for (const Item& ib : sc.b) hit(ia, ib);
        } else {
            sc.ix.build(sc.b.size(), [&](uint32_t i) -> const Box& { return sc.b[i].b; });
            for (const Item& ia : sc.a)
                sc.ix.query(ia.b, [&](uint32_t i) -> const Box& { return sc.b[i].b; }, [&](uint32_t i) { hit(ia, sc.b[i]); return false; });
        }
    }
    static void tidy(Tpl& t) {
        std::sort(t.p.begin(), t.p.end()); t.p.erase(std::unique(t.p.begin(), t.p.end()), t.p.end());
        std::sort(t.n.begin(), t.n.end()); t.n.erase(std::unique(t.n.begin(), t.n.end()), t.n.end());
    }
    // T1, T2: the two elements in their parent's frame
    // A cell without boxes of its own and with few elements (an array folded into halves, a
    // block of dies): the contacts of the pair are those of its elements with the other cell,
    // each found once per relative position and lifted through a reference.  Two interleaved
    // arrays then cost their contacts, not the boxes under their common extent.
    bool pair_split(int c1, const Xf& T1, int c2, const Xf& T2, Scratch& sc, Tpl& out) {
        if (o.split_pairs == 0) return false;
        auto container = [&](int c) { const CellX& x = X[(size_t)c]; return !x.has_flat && x.base[(size_t)nl] == 0 && x.eoff.back() >= 1 && x.eoff.back() <= 64; };
        const bool k1 = container(c1), k2 = container(c2);
        if (!k1 && !k2) return false;
        auto below = [&](int c) { uint64_t v = 0; for (uint64_t q : X[(size_t)c].lb) v += q; return v; };
        const bool first = k1 && (!k2 || below(c1) >= below(c2));
        const int cs = first ? c1 : c2, co = first ? c2 : c1;
        CellX& x = X[(size_t)cs]; const NetCell& cell = g->cells[(size_t)cs];
        const Xf& Ts = first ? T1 : T2;
        const Box ho = (first ? T2 : T1).apply(X[(size_t)co].hull);
        const uint64_t mo = X[(size_t)co].mask, no = mo | mo << 1 | mo >> 1;
        for (size_t j = 0; j < x.kq.size(); ++j) {
            const Place& p = cell.pl[(size_t)x.kq[j]];
            const int ch = x.kchild[j];
            if (!(X[(size_t)ch].mask & no)) continue;
            const int64_t cols = std::max<int64_t>(1, p.cols), rows = std::max<int64_t>(1, p.rows);
            for (int64_t r = 0; r < rows; ++r) for (int64_t kk = 0; kk < cols; ++kk) {
                const Xf Te = Ts.compose(elem_xf(p, kk, r));
                if (!covl(Te.apply(X[(size_t)ch].hull), ho)) continue;
                const uint64_t E = x.eoff[j] + (uint64_t)(kk + r * p.cols);
                const auto t = first ? pair_get(ch, Te, c2, T2, sc) : pair_get(c1, T1, ch, Te, sc);
                const int w = first ? 0 : 1;
                for (auto q : t->n) { q[(size_t)w] = rootf(cs, 1, x.S[1].get(E, q[(size_t)w])); out.n.push_back(q); }
                for (auto q : t->p) { q[(size_t)w] = rootf(cs, 0, x.S[0].get(E, q[(size_t)w])); out.p.push_back(q); }
            }
        }
        return true;
    }

    std::shared_ptr<const Tpl> pair_get(int c1, const Xf& T1, int c2, const Xf& T2, Scratch& sc) {
        ++sc.uses;
        if (o.share_pairs && T1.m == 1) {
            const Xf rel = T1.inverse().compose(T2);
            const PairKey key{ c1, c2, rel.orient(), rel.m, rel.tx, o.mutate == 1 ? 0 : rel.ty };
            Shard& sh = cache[PairHash()(key) % NSH];
            {
                std::lock_guard<std::mutex> lk(sh.mu);
                auto it = sh.m.find(key);
                if (it != sh.m.end()) return it->second;
            }
            auto t = std::make_shared<Tpl>();
            const Box h1 = X[(size_t)c1].hull, h2 = rel.apply(X[(size_t)c2].hull);
            if (covl(h1, h2) && !pair_split(c1, Xf(), c2, rel, sc, *t)) pair_window(c1, Xf(), c2, rel, cisect(h1, h2), sc, *t, 0);
            tidy(*t);
            ++sc.classes;
            if (cache_n.load() < (size_t)8000000) {
                std::lock_guard<std::mutex> lk(sh.mu);
                if (sh.m.emplace(key, t).second) ++cache_n;
            }
            return t;
        }
        auto t = std::make_shared<Tpl>();
        const Box h1 = T1.apply(X[(size_t)c1].hull), h2 = T2.apply(X[(size_t)c2].hull);
        if (covl(h1, h2) && !pair_split(c1, T1, c2, T2, sc, *t)) pair_window(c1, T1, c2, T2, cisect(h1, h2), sc, *t, 0);
        tidy(*t);
        ++sc.classes;
        return t;
    }

    // ---- one cell ----
    void process(int c) {
        CellX& x = X[(size_t)c]; const NetCell& cell = g->cells[(size_t)c];
        index_cell(c);
        x.lp.assign((size_t)nl, 0);
        if (!x.any) { x.done = true; return; }
        std::mutex amu;
        uint64_t succ[2] = { 0, 0 };
        std::vector<uint64_t> succ_k((size_t)nl, 0);
        auto find = [](std::vector<uint32_t>& r, uint32_t i) { while (r[i] != i) { r[i] = r[r[i]]; i = r[i]; } return i; };
        auto apply = [&](std::vector<Ev>& buf) {
            if (buf.empty()) return;
            std::lock_guard<std::mutex> lk(amu);
            for (const Ev& e : buf) {
                std::vector<uint32_t>& r = x.S[e.s].root;
                const uint32_t top = std::max(e.a, e.b);
                while (r.size() <= top) r.push_back((uint32_t)r.size());
                uint32_t a = find(r, e.a), b = find(r, e.b);
                if (a == b) continue;
                if (a > b) std::swap(a, b);
                r[b] = a; ++succ[e.s];
                if (e.s == 0) ++succ_k[(size_t)e.k];
            }
            n_unions += buf.size();
            buf.clear();
        };
        const double t_own0 = now();
        // own box with own box
        for (int k = 0; k < nl; ++k) {
            const auto& v = cell.L[(size_t)k];
            if (v.empty()) continue;
            const bool up = k + 1 < nl && !cell.L[(size_t)k + 1].empty();
            const auto& vu = up ? cell.L[(size_t)k + 1] : v;
            par_for((v.size() + 4095) >> 12, true, 1, [&](size_t blk) {
                std::vector<Ev> buf;
                for (size_t i = blk << 12; i < std::min(v.size(), (blk + 1) << 12); ++i) {
                    const Box& b = v[i]; const uint32_t a = x.base[(size_t)k] + (uint32_t)i;
                    x.own[(size_t)k].query(b, [&](uint32_t j) -> const Box& { return v[j]; }, [&](uint32_t j) {
                        if (j > i && relate(k, b, k, v[j], o.mutate == 3)) {
                            buf.push_back(Ev{ a, x.base[(size_t)k] + j, 0, (int8_t)k });
                            buf.push_back(Ev{ a, x.base[(size_t)k] + j, 1, 0 });
                        }
                        return false;
                    });
                    if (up) x.own[(size_t)k + 1].query(b, [&](uint32_t j) -> const Box& { return vu[j]; }, [&](uint32_t j) {
                        if (ovl(b, vu[j])) buf.push_back(Ev{ a, x.base[(size_t)k + 1] + j, 1, 0 });
                        return false;
                    });
                }
                apply(buf);
            });
        }
        const double t_own = now();
        if (o.verbose && x.base[(size_t)nl] > 100000) {
            for (int k = 0; k < nl; ++k) { const GIndex& gi = x.own[(size_t)k]; fprintf(stderr, "[hierconnect]   %s member %d: own boxes %zu grid %lld x %lld side %lld entries %zu\n", cell.name.c_str(), k, gi.n, (long long)gi.nx, (long long)gi.ny, (long long)gi.side, gi.it.size()); }
            fprintf(stderr, "[hierconnect]   %s own-own %.3f s, unions so far %llu\n", cell.name.c_str(), now() - t_own0, (unsigned long long)(succ[0] + succ[1]));
        }
        // elements: with the own boxes, with later elements
        struct Task { uint32_t j0, j1; int64_t r0, r1; };
        std::vector<Task> tasks;
        {
            const size_t nk = x.kq.size();
            size_t j = 0;
            while (j < nk) {
                const Place& p = cell.pl[(size_t)x.kq[j]];
                const uint64_t ne = x.eoff[j + 1] - x.eoff[j];
                if (ne > 4096) {
                    const int64_t step = std::max<int64_t>(1, 4096 / std::max<int64_t>(1, p.cols));
                    for (int64_t r = 0; r < p.rows; r += step) tasks.push_back(Task{ (uint32_t)j, (uint32_t)j + 1, r, std::min(p.rows, r + step) });
                    ++j; continue;
                }
                size_t j1 = j; uint64_t acc = 0;
                while (j1 < nk && acc < 1024 && x.eoff[j1 + 1] - x.eoff[j1] <= 4096) { acc += x.eoff[j1 + 1] - x.eoff[j1]; ++j1; }
                tasks.push_back(Task{ (uint32_t)j, (uint32_t)j1, 0, -1 });
                j = j1;
            }
        }
        par_for(tasks.size(), true, 1, [&](size_t ti) {
            static thread_local Scratch sc;
            std::vector<Ev> buf;
            const Task& t = tasks[ti];
            uint64_t ne_done = 0;
            for (uint32_t j = t.j0; j < t.j1; ++j) {
                const Place& p = cell.pl[(size_t)x.kq[j]];
                const int cc = x.kchild[j]; const CellX& y = X[(size_t)cc];
                const int64_t r0 = t.r1 < 0 ? 0 : t.r0, r1 = t.r1 < 0 ? p.rows : t.r1;
                for (int64_t r = r0; r < r1; ++r) for (int64_t kk = 0; kk < p.cols; ++kk) {
                    ++ne_done;
                    const Xf Te = elem_xf(p, kk, r);
                    const uint64_t E = x.eoff[j] + (uint64_t)(kk + r * p.cols);
                    // own boxes of the cell against the element's subtree
                    if (y.has_flat) {
                        for (const FItem& it : y.flat) {
                            const Box b = Te.apply(it.b);
                            for (int ko = std::max(0, it.k - 1); ko <= std::min(nl - 1, it.k + 1); ++ko) {
                                const auto& v = cell.L[(size_t)ko];
                                if (v.empty()) continue;
                                x.own[(size_t)ko].query(b, [&](uint32_t i) -> const Box& { return v[i]; }, [&](uint32_t i) {
                                    const int rl = relate(ko, v[i], it.k, b, o.mutate == 3);
                                    if (!rl) return false;
                                    const uint32_t on = x.base[(size_t)ko] + i;
                                    buf.push_back(Ev{ on, x.S[1].get(E, it.n[1]), 1, 0 });
                                    if (rl == 1 && o.mutate != 2) buf.push_back(Ev{ on, x.S[0].get(E, it.n[0]), 0, (int8_t)it.k });
                                    return false;
                                });
                            }
                        }
                    } else
                    for (int kc = 0; kc < nl; ++kc) {
                        if (!(y.mask >> kc & 1)) continue;
                        const Box hb = Te.apply(y.sub[(size_t)kc]);
                        for (int ko = std::max(0, kc - 1); ko <= std::min(nl - 1, kc + 1); ++ko) {
                            const auto& v = cell.L[(size_t)ko];
                            if (v.empty()) continue;
                            x.own[(size_t)ko].query(hb, [&](uint32_t i) -> const Box& { return v[i]; }, [&](uint32_t i) {
                                const Box& b = v[i];
                                sc.pa.assign(1, PathNode{ 0, cc, 0 }); sc.a.clear();
                                ++sc.gathers;
                                gather(cc, Te, cisect(b, hb), 1ull << kc, sc.pa, 0, sc.a, SIZE_MAX);
                                sc.gathered += sc.a.size();
                                const uint32_t on = x.base[(size_t)ko] + i;
                                for (const Item& it : sc.a) {
                                    const int rl = relate(ko, b, kc, it.b, o.mutate == 3);
                                    if (!rl) continue;
                                    buf.push_back(Ev{ on, x.S[1].get(E, rootf(cc, 1, resolve(1, sc.pa, it))), 1, 0 });
                                    if (rl == 1) buf.push_back(Ev{ on, x.S[0].get(E, rootf(cc, 0, resolve(0, sc.pa, it))), 0, (int8_t)kc });
                                }
                                return false;
                            });
                        }
                    }
                    // later elements whose hull meets this one's
                    const Box he = Te.apply(y.hull);
                    const uint64_t near = y.mask | y.mask << 1 | y.mask >> 1;
                    x.places.query(he, [&](uint32_t j2) -> const Box& { return x.phull[j2]; }, [&](uint32_t j2) {
                        if (x.eoff[j2 + 1] - 1 <= E) return false;          // no later element in it
                        const int c2 = x.kchild[j2];
                        if (!(near & X[(size_t)c2].mask)) return false;
                        const Place& p2 = cell.pl[(size_t)x.kq[j2]];
                        elems_in(p2, x.ehull[j2], he, [&](int64_t k2, int64_t r2) {
                            const uint64_t E2 = x.eoff[j2] + (uint64_t)(k2 + r2 * p2.cols);
                            if (E2 <= E) return;
                            const std::shared_ptr<const Tpl> tp = pair_get(cc, Te, c2, elem_xf(p2, k2, r2), sc);
                            for (const auto& e : tp->n) buf.push_back(Ev{ x.S[1].get(E, e[0]), x.S[1].get(E2, e[1]), 1, 0 });
                            for (const auto& e : tp->p) buf.push_back(Ev{ x.S[0].get(E, e[0]), x.S[0].get(E2, e[1]), 0, (int8_t)e[2] });
                        });
                        return false;
                    });
                    if (buf.size() > (1u << 16)) apply(buf);
                }
            }
            apply(buf);
            n_elements += ne_done;
            n_gathers += sc.gathers; n_gathered += sc.gathered; n_classes += sc.classes; n_uses += sc.uses;
            sc.gathers = sc.gathered = sc.classes = sc.uses = 0;
        });
        if (o.verbose && x.base[(size_t)nl] + x.eoff.back() > 100000) fprintf(stderr, "[hierconnect]   %s elements %llu: %.3f s\n", cell.name.c_str(), (unsigned long long)x.eoff.back(), now() - t_own);
        // the cell is complete: roots, counts
        for (int s = 0; s < 2; ++s) {
            Clu& u = x.S[s];
            const uint32_t nn = u.nodes();
            while (u.root.size() < nn) u.root.push_back((uint32_t)u.root.size());
            for (uint32_t i = 0; i < nn; ++i) u.root[i] = u.root[u.root[i]];     // parents are smaller: one pass
            u.frozen = nn;
            unsigned __int128 cnt = u.n_own;
            for (size_t j = 0; j < x.kq.size(); ++j) cnt += (unsigned __int128)(x.eoff[j + 1] - x.eoff[j]) * X[(size_t)x.kchild[j]].S[s].count;
            cnt -= succ[s];
            if (cnt > (unsigned __int128)UINT64_MAX / 4) throw std::runtime_error("hier_connect: class count overflow");
            u.count = (uint64_t)cnt;
        }
        for (int k = 0; k < nl; ++k) {
            uint64_t v = cell.L[(size_t)k].size();
            for (size_t j = 0; j < x.kq.size(); ++j) v += (x.eoff[j + 1] - x.eoff[j]) * X[(size_t)x.kchild[j]].lp[(size_t)k];
            x.lp[(size_t)k] = v - succ_k[(size_t)k];
        }
        uint64_t fb = 0;
        for (int k = 0; k < nl; ++k) fb += x.lb[(size_t)k];
        if (fb <= (uint64_t)o.flat_leaf) {          // references made here come after `frozen`: classes of their own
            std::vector<PathNode> P(1, PathNode{ 0, c, 0 }); std::vector<Item> items;
            gather(c, Xf(), x.hull, x.mask, P, 0, items, SIZE_MAX);
            x.flat.reserve(items.size());
            for (const Item& it : items) x.flat.push_back(FItem{ it.b, it.k, { rootf(c, 0, resolve(0, P, it)), rootf(c, 1, resolve(1, P, it)) } });
            x.has_flat = true;
        }
        x.done = true;
    }

    // ---- numbers that do not depend on the order in which references were made ----
    void finalize_cell(int c) {
        CellX& x = X[(size_t)c];
        for (int s = 0; s < 2; ++s) {
            Clu& u = x.S[s];
            u.collect();
            const uint32_t nr = (uint32_t)u.ref_elem.size(), nn = u.n_own + nr;
            for (uint32_t r = 0; r < nr; ++r) {
                const size_t j = (size_t)(std::upper_bound(x.eoff.begin(), x.eoff.end(), u.ref_elem[r]) - x.eoff.begin()) - 1;
                const CellX& y = X[(size_t)x.kchild[j]];
                const uint32_t n = u.ref_node[r];      // a root of the child before its renumbering: its root now
                u.ref_node[r] = y.S[s].root[n < y.S[s].n_own ? n : y.S[s].n_own + y.perm[s][n - y.S[s].n_own]];
            }
            std::vector<uint32_t> ord(nr);
            for (uint32_t r = 0; r < nr; ++r) ord[r] = r;
            std::sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) {
                return u.ref_elem[a] != u.ref_elem[b] ? u.ref_elem[a] < u.ref_elem[b] : u.ref_node[a] < u.ref_node[b]; });
            x.perm[s].assign(nr, 0);
            for (uint32_t r = 0; r < nr; ++r) x.perm[s][ord[r]] = r;
            auto nid = [&](uint32_t i) { return i < u.n_own ? i : u.n_own + x.perm[s][i - u.n_own]; };
            std::vector<uint32_t> mn(nn, UINT32_MAX), nroot(nn);
            for (uint32_t i = 0; i < nn; ++i) { const uint32_t r = i < u.frozen ? u.root[i] : i; mn[r] = std::min(mn[r], nid(i)); }
            for (uint32_t i = 0; i < nn; ++i) { const uint32_t r = i < u.frozen ? u.root[i] : i; nroot[nid(i)] = mn[r]; }
            u.root.swap(nroot); u.frozen = nn;
            std::vector<uint64_t> e2(nr); std::vector<uint32_t> n2(nr);
            for (uint32_t r = 0; r < nr; ++r) { e2[r] = u.ref_elem[ord[r]]; n2[r] = u.ref_node[ord[r]]; }
            u.ref_elem.swap(e2); u.ref_node.swap(n2);
            u.slot.clear(); u.mask = 0;
            if (nr) u.rehash(nr);
            unsigned __int128 sp = nn;
            u.poff.assign(x.kq.size(), 0);
            for (size_t j = 0; j < x.kq.size(); ++j) {
                if (sp > (unsigned __int128)INT64_MAX) throw std::runtime_error("hier_connect: number space overflow");
                u.poff[j] = (uint64_t)sp - nn;
                sp += (unsigned __int128)(x.eoff[j + 1] - x.eoff[j]) * X[(size_t)x.kchild[j]].S[s].space;
            }
            if (sp > (unsigned __int128)INT64_MAX) throw std::runtime_error("hier_connect: number space overflow");
            u.space = (uint64_t)sp;
        }
    }

    // ---- the shape under a pixel ----
    struct Step { int cell; uint32_t j; uint64_t idx; };       // cell reached through kept placement j, element idx, of the cell before
    bool locate(int c, const Xf& T, int k, const Box& px, std::vector<Step>& path, uint32_t& own) const {
        const CellX& x = X[(size_t)c]; const NetCell& cell = g->cells[(size_t)c];
        if (!(x.mask >> k & 1)) return false;
        const Box wc = inv_window(T, px);
        if (!covl(x.sub[(size_t)k], wc)) return false;
        const auto& v = cell.L[(size_t)k];
        if (!v.empty() && x.own[(size_t)k].query(wc, [&](uint32_t i) -> const Box& { return v[i]; }, [&](uint32_t i) {
                const Box b = T.apply(v[i]);
                if (b.x1 <= px.x1 && px.x2 <= b.x2 && b.y1 <= px.y1 && px.y2 <= b.y2) { own = x.base[(size_t)k] + i; return true; }
                return false; })) return true;
        bool found = false;
        x.places.query(wc, [&](uint32_t j) -> const Box& { return x.phull[j]; }, [&](uint32_t j) {
            const int cc = x.kchild[j];
            if (!(X[(size_t)cc].mask >> k & 1)) return false;
            const Place& p = cell.pl[(size_t)x.kq[j]];
            elems_in(p, x.ehull[j], wc, [&](int64_t kk, int64_t r) {
                if (found) return;
                path.push_back(Step{ cc, j, (uint64_t)(kk + r * p.cols) });
                if (locate(cc, T.compose(elem_xf(p, kk, r)), k, px, path, own)) found = true; else path.pop_back();
            });
            return found;
        });
        return found;
    }
    NetId at(int root, int k, int64_t px, int64_t py) const {
        NetId out;
        if (root < 0 || (size_t)root >= g->roots.size() || k < 0 || k >= nl) return out;
        const int rc = g->roots[(size_t)root];
        std::vector<Step> path; uint32_t own = 0;
        if (!locate(rc, Xf(), k, Box{ px, py, px + 1, py + 1 }, path, own)) return out;
        for (int s = 0; s < 2; ++s) {
            const size_t m = path.size();
            uint32_t id = rootf(m ? path[m - 1].cell : rc, s, own);
            size_t d = m;                      // the holder is the cell at depth d (0: the root)
            for (; d > 0; --d) {
                const int par = d >= 2 ? path[d - 2].cell : rc;
                const CellX& xp = X[(size_t)par];
                const int64_t r = xp.S[s].lookup(xp.eoff[path[d - 1].j] + path[d - 1].idx, id);
                if (r < 0) break;
                id = rootf(par, s, xp.S[s].n_own + (uint32_t)r);
            }
            uint64_t base = root_base[s][(size_t)root];
            for (size_t t = 1; t <= d; ++t) {
                const int par = t >= 2 ? path[t - 2].cell : rc;
                const Clu& up = X[(size_t)par].S[s];
                base += up.n_own + up.ref_elem.size() + up.poff[path[t - 1].j] + path[t - 1].idx * X[(size_t)path[t - 1].cell].S[s].space;
            }
            (s ? out.net : out.poly) = (int64_t)(base + id);
        }
        return out;
    }
};

size_t net_fold_arrays(NetDag& g, int64_t min_elems) {
    const size_t n0 = g.cells.size();
    size_t done = 0;
    std::map<std::tuple<int, int64_t, int64_t, int>, int> dbl;        // (cell, step, j): 2^j copies
    std::map<std::tuple<int, int64_t, int64_t, int64_t>, int> lin;    // (cell, step, n): n copies
    std::map<std::tuple<int, int, int, int, int, int64_t>, int> unit; // the child under the linear part of a placement
    auto newcell = [&]() {
        NetCell c; c.name = "$array" + std::to_string(g.cells.size()); c.L.assign((size_t)g.nl, {});
        g.cells.push_back(std::move(c));
        return (int)g.cells.size() - 1;
    };
    auto at = [](int child, int64_t tx, int64_t ty) { Place p; p.child = child; p.t = Xf(); p.t.tx = tx; p.t.ty = ty; return p; };
    std::function<int(int, int64_t, int64_t, int)> pow2 = [&](int base, int64_t sx, int64_t sy, int j) -> int {
        if (j == 0) return base;
        const auto key = std::make_tuple(base, sx, sy, j);
        auto it = dbl.find(key);
        if (it != dbl.end()) return it->second;
        const int half = pow2(base, sx, sy, j - 1);
        const int c = newcell();
        const int64_t off = (int64_t)1 << (j - 1);
        g.cells[(size_t)c].pl.push_back(at(half, 0, 0));
        g.cells[(size_t)c].pl.push_back(at(half, off * sx, off * sy));
        dbl[key] = c;
        return c;
    };
    auto line = [&](int base, int64_t sx, int64_t sy, int64_t n) -> int {
        if (n <= 1) return base;
        const auto key = std::make_tuple(base, sx, sy, n);
        auto it = lin.find(key);
        if (it != lin.end()) return it->second;
        std::vector<Place> pl;
        int64_t pos = 0;
        for (int j = 62; j >= 0; --j) if (n >> j & 1) { pl.push_back(at(pow2(base, sx, sy, j), pos * sx, pos * sy)); pos += (int64_t)1 << j; }
        int c;
        if (pl.size() == 1) c = pl[0].child;       // a power of two: the block itself
        else { c = newcell(); g.cells[(size_t)c].pl = std::move(pl); }
        lin[key] = c;
        return c;
    };
    for (size_t ci = 0; ci < n0; ++ci)
        for (size_t pi = 0; pi < g.cells[ci].pl.size(); ++pi) {
            const Place p = g.cells[ci].pl[pi];    // a copy: the cells move when one is added
            const int64_t cols = std::max<int64_t>(1, p.cols), rows = std::max<int64_t>(1, p.rows);
            if (cols * rows < 2 || (long double)cols * (long double)rows < (long double)min_elems) continue;
            int u = p.child;
            if (!(p.t.a == 1 && p.t.b == 0 && p.t.c == 0 && p.t.d == 1 && p.t.m == 1)) {
                const auto key = std::make_tuple(p.child, p.t.a, p.t.b, p.t.c, p.t.d, p.t.m);
                auto it = unit.find(key);
                if (it != unit.end()) u = it->second;
                else {
                    u = newcell();
                    Place q; q.child = p.child; q.t = p.t; q.t.tx = 0; q.t.ty = 0;
                    g.cells[(size_t)u].pl.push_back(q);
                    unit[key] = u;
                }
            }
            if (g.has0.empty()) { g.pl0.resize(n0); g.has0.assign(n0, 0); }
            if (!g.has0[ci]) { g.pl0[ci] = g.cells[ci].pl; g.has0[ci] = 1; }
            const int row = line(u, p.ux, p.uy, cols);
            const int all = line(row, p.vx, p.vy, rows);
            g.cells[ci].pl[pi] = at(all, p.t.tx, p.t.ty);
            ++done;
        }
    return done;
}

NetResult hier_connect(std::shared_ptr<const NetDag> g, const NetOpts& o) {
    NetResult R;
    const double t0 = now();
    try {
        if (!g) { R.error = "no design"; return R; }
        if (g->nl < 1 || g->nl > 62) { R.error = "stack of " + std::to_string(g->nl) + " layers (1 to 62 are supported)"; return R; }
        for (const NetCell& c : g->cells) if ((int)c.L.size() != g->nl) { R.error = "cell '" + c.name + "' does not have every stack layer"; return R; }
        auto P = std::make_shared<NetPlan>(g, o);
        R.error = P->topo();
        if (!R.error.empty()) return R;
        // levels: a cell after all its children
        int top = 0;
        for (int c : P->order) {
            int lv = 0;
            for (const Place& p : g->cells[(size_t)c].pl) lv = std::max(lv, P->X[(size_t)p.child].level + 1);
            P->X[(size_t)c].level = lv; top = std::max(top, lv);
        }
        std::vector<std::vector<int>> by((size_t)top + 1);
        for (int c : P->order) by[(size_t)P->X[(size_t)c].level].push_back(c);
        for (auto& cells : by) {
            std::vector<int> small, large;
            for (int c : cells) {
                uint64_t w = 0;
                for (auto& v : g->cells[(size_t)c].L) w += v.size();
                for (const Place& p : g->cells[(size_t)c].pl) w += (uint64_t)std::max<int64_t>(1, p.cols) * (uint64_t)std::max<int64_t>(1, p.rows);
                (w > 20000 ? large : small).push_back(c);
            }
            par_for(small.size(), true, 1, [&](size_t i) { P->process(small[i]); });
            for (int c : large) P->process(c);
        }
        for (size_t i = 0; i < NetPlan::NSH; ++i) P->cache[i].m.clear();
        const double t1 = now();
        for (auto& cells : by) par_for(cells.size(), true, 16, [&](size_t i) { P->finalize_cell(cells[i]); });
        for (int c : P->order) { std::vector<uint32_t>().swap(P->X[(size_t)c].perm[0]); std::vector<uint32_t>().swap(P->X[(size_t)c].perm[1]); }
        NetStats& st = R.st;
        st.layer_polygons.assign((size_t)g->nl, 0); st.layer_boxes.assign((size_t)g->nl, 0);
        for (int s = 0; s < 2; ++s) {
            uint64_t base = 0;
            for (int r : g->roots) { P->root_base[s].push_back(base); base += P->X[(size_t)r].S[s].space; }
        }
        for (int r : g->roots) {
            const CellX& x = P->X[(size_t)r];
            st.nets += x.S[1].count; st.polygons += x.S[0].count;
            for (int k = 0; k < g->nl; ++k) { st.layer_polygons[(size_t)k] += x.lp[(size_t)k]; st.layer_boxes[(size_t)k] += x.lb[(size_t)k]; }
        }
        for (int c : P->order) st.refs += P->X[(size_t)c].S[0].ref_elem.size() + P->X[(size_t)c].S[1].ref_elem.size();
        st.cells = P->order.size(); st.elements = P->n_elements; st.pair_classes = P->n_classes; st.pair_uses = P->n_uses;
        st.gathers = P->n_gathers; st.gathered = P->n_gathered; st.unions = P->n_unions;
        st.t_contacts = t1 - t0; st.t_number = now() - t1; st.t_total = now() - t0;
        R.plan = P;
    } catch (const std::exception& e) {
        R.error = e.what(); R.plan.reset();
    }
    return R;
}

NetId net_at(const NetResult& r, int root, int k, int64_t x, int64_t y) {
    return r.plan ? r.plan->at(root, k, x, y) : NetId();
}
void net_at_many(const NetResult& r, int root, int k, const int64_t* xy, int64_t n, int64_t* out) {
    if (n <= 0) return;
    const size_t G = 1024;
    par_for(((size_t)n + G - 1) / G, true, 1, [&](size_t blk) {
        for (size_t i = blk * G; i < std::min((size_t)n, (blk + 1) * G); ++i) {
            const NetId q = net_at(r, root, k, xy[2 * i], xy[2 * i + 1]);
            out[2 * i] = q.poly; out[2 * i + 1] = q.net;
        }
    });
}

// ---- flat reference ----
namespace {
bool flat_rec(const NetDag& g, int c, const Xf& T, size_t budget, size_t& n, std::vector<std::vector<Box>>& L) {
    const NetCell& cell = g.cells[(size_t)c];
    for (int k = 0; k < g.nl; ++k) for (const Box& b : cell.L[(size_t)k]) {
        if (++n > budget) return false;
        L[(size_t)k].push_back(T.apply(b));
    }
    for (const Place& p : ((size_t)c < g.has0.size() && g.has0[(size_t)c]) ? g.pl0[(size_t)c] : cell.pl)
        for (int64_t r = 0; r < std::max<int64_t>(1, p.rows); ++r) for (int64_t kk = 0; kk < std::max<int64_t>(1, p.cols); ++kk)
            if (!flat_rec(g, p.child, T.compose(elem_xf(p, kk, r)), budget, n, L)) return false;
    return true;
}
}  // namespace

bool net_flatten(const NetDag& g, int root, size_t budget, std::vector<std::vector<Box>>& L) {
    L.assign((size_t)g.nl, {});
    size_t n = 0;
    return flat_rec(g, g.roots[(size_t)root], Xf(), budget, n, L);
}

FlatNets flat_connect(std::vector<std::vector<Box>> L) {
    FlatNets F;
    const int nl = (int)L.size();
    std::vector<uint32_t> base((size_t)nl + 1, 0);
    for (int k = 0; k < nl; ++k) base[(size_t)k + 1] = base[(size_t)k] + (uint32_t)L[(size_t)k].size();
    const uint32_t tot = base[(size_t)nl];
    std::vector<uint32_t> up[2];
    for (int s = 0; s < 2; ++s) { up[s].resize(tot); for (uint32_t i = 0; i < tot; ++i) up[s][i] = i; }
    auto find = [](std::vector<uint32_t>& r, uint32_t i) { while (r[i] != i) { r[i] = r[r[i]]; i = r[i]; } return i; };
    auto unite = [&](int s, uint32_t a, uint32_t b) { a = find(up[s], a); b = find(up[s], b); if (a == b) return; if (a > b) std::swap(a, b); up[s][b] = a; };
    std::vector<BIndex> ix((size_t)nl);
    for (int k = 0; k < nl; ++k) ix[(size_t)k].build(L[(size_t)k].size(), [&](uint32_t i) -> const Box& { return L[(size_t)k][i]; });
    for (int k = 0; k < nl; ++k) {
        const auto& v = L[(size_t)k];
        for (uint32_t i = 0; i < v.size(); ++i) {
            ix[(size_t)k].query(v[i], [&](uint32_t j) -> const Box& { return v[j]; }, [&](uint32_t j) {
                if (j > i && relate(k, v[i], k, v[j])) { unite(0, base[(size_t)k] + i, base[(size_t)k] + j); unite(1, base[(size_t)k] + i, base[(size_t)k] + j); }
                return false; });
            if (k + 1 < nl) {
                const auto& vu = L[(size_t)k + 1];
                ix[(size_t)k + 1].query(v[i], [&](uint32_t j) -> const Box& { return vu[j]; }, [&](uint32_t j) {
                    if (ovl(v[i], vu[j])) unite(1, base[(size_t)k] + i, base[(size_t)k + 1] + j);
                    return false; });
            }
        }
    }
    F.poly.resize((size_t)nl); F.net.resize((size_t)nl); F.layer_polygons.assign((size_t)nl, 0);
    for (int s = 0; s < 2; ++s) {
        std::vector<uint32_t> lab(tot, UINT32_MAX); uint32_t next = 0;
        for (int k = 0; k < nl; ++k) {
            auto& o = s ? F.net[(size_t)k] : F.poly[(size_t)k];
            o.resize(L[(size_t)k].size());
            for (uint32_t i = 0; i < L[(size_t)k].size(); ++i) {
                const uint32_t r = find(up[s], base[(size_t)k] + i);
                if (lab[r] == UINT32_MAX) { lab[r] = next++; if (s == 0) ++F.layer_polygons[(size_t)k]; }
                o[i] = lab[r];
            }
        }
        (s ? F.nets : F.polygons) = next;
    }
    F.L = std::move(L);
    return F;
}

}  // namespace hb
