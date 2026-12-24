// hier_flat.cpp -- one-pass evaluation of polygon / edge selectors, predicates and dimensional
// checks on the FLAT operand layers, for callers that want a flat result anyway.
//
// Minimal promotion (hier_min.cpp) pays for the geometry a cell shares.  On a routing layer, or on
// abutting standard cells, almost every placement has a conflict and most boxes are promoted to the
// top: the plan then costs several times what one flat pass costs, and shares nothing.  When the
// caller needs the flat boxes of the result, and the flat operands are not much larger than what
// the plan would visit, the operands are flattened (in parallel) and evaluated here:
//   dimensional checks    dim_flat, tile by tile (hier_topo.cpp dim_tiled)
//   everything else       polygons of A by tiled contact search and a concurrent union-find, then
//                         topo_flat on groups of whole polygons, each against its own view of B,
//                         exactly as a root cell is evaluated in hier_min.cpp
// The polygons of a layer and the index of a layer are kept between operations.
#include "hier_topo.hpp"
#include "hier_prune.hpp"
#include "region_split.hpp"
#include "hier_flat.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <memory>
#include <mutex>

namespace hb {
using namespace detail;

bool& flat_result_wanted() { static thread_local bool f = false; return f; }

namespace {
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// a flat operand layer
struct FlatLayer {
    std::vector<Box> box;                       // in tile order: neighbours in the plane are neighbours in memory
    std::vector<uint32_t> poff, pbox;           // polygon q = box[pbox[j]], j in [poff[q], poff[q+1]); empty: not computed
    bool polys = false;
    Tiles index; bool indexed = false;          // boxes by tile, for window queries
    size_t bytes() const { return box.capacity() * sizeof(Box) + (poff.capacity() + pbox.capacity() + index.idx.capacity()) * 4 + index.off.capacity() * 8; }
};
struct Store {
    struct Ent { uint64_t uid; int L; std::shared_ptr<FlatLayer> f; };
    std::mutex mu; std::vector<Ent> v;          // most recently used last
    static size_t limit() { static const size_t l = [] { const char* e = getenv("HIERBOOL_PLAN_CACHE_MB"); return (size_t)std::max(0LL, e ? atoll(e) : 2048LL) << 20; }(); return l; }
    std::shared_ptr<FlatLayer> get(uint64_t uid) {
        std::lock_guard<std::mutex> lk(mu);
        for (size_t i = 0; i < v.size(); ++i) if (v[i].uid == uid) { std::rotate(v.begin() + (long)i, v.begin() + (long)i + 1, v.end()); return v.back().f; }
        return nullptr;
    }
    // after an operation has added to its layers: trim to the limit
    void put(uint64_t uid, const std::shared_ptr<FlatLayer>& f) {
        if (!uid) return;
        std::lock_guard<std::mutex> lk(mu);
        bool in = false; for (auto& e : v) in = in || e.uid == uid;
        if (!in) v.push_back(Ent{ uid, 0, f });
        size_t tot = 0; for (auto& e : v) tot += e.f->bytes();
        while (tot > limit() && !v.empty()) { tot -= v.front().f->bytes(); v.erase(v.begin()); }
    }
    void drop() { std::lock_guard<std::mutex> lk(mu); v.clear(); }
};
Store& store() { static Store s; return s; }

struct DagSrc {
    const Dag& g; int L;
    const std::vector<Box>& boxes(int c) const { return L ? g.cells[(size_t)c].b : g.cells[(size_t)c].a; }
    size_t places(int c) const { return g.cells[(size_t)c].pl.size(); }
    Place place(int c, size_t q) const { return g.cells[(size_t)c].pl[q]; }
};
// duplicates of boxes and boxes without area carry no information
std::shared_ptr<FlatLayer> layer_of(const Dag& g, int root, int L) {
    const uint64_t uid = L ? g.uid_b : g.uid_a;
    if (uid) if (auto f = store().get(uid)) return f;
    auto f = std::make_shared<FlatLayer>();
    const DagSrc src{ g, L };
    FlatWalk<DagSrc> w(src, g.cells.size());
    std::vector<Box> v((size_t)w.count(root));
    w.run(std::vector<int>{ root }, [&](int64_t i, const Box& b) { v[(size_t)i] = b; });
    // tile order, by the lower left corner
    Tiles t; auto corner = [&](size_t i) { const Box& b = v[i]; return Box{ b.x1, b.y1, b.x1, b.y1 }; };
    if (!v.empty()) t.build(v.size(), corner, 0, 512);
    f->box.resize(v.size());
    par_for(v.size(), true, 1u << 15, [&](size_t i) { f->box[i] = v[t.idx[i]]; });
    size_t k = 0;
    for (size_t i = 0; i < f->box.size(); ++i) if (okb(f->box[i])) { if (k != i) f->box[k] = f->box[i]; ++k; }
    f->box.resize(k);
    return f;
}
void index(FlatLayer& f) {
    if (f.indexed) return;
    if (!f.box.empty()) f.index.build(f.box.size(), [&](size_t i) -> const Box& { return f.box[i]; }, 0, 64);
    f.indexed = true;
}

// union-find for concurrent unions: a root only ever points to a smaller index, so the root of a
// finished set is its least member, whatever the order of the unions was
struct CUF {
    std::unique_ptr<std::atomic<uint32_t>[]> p;
    explicit CUF(size_t n) : p(new std::atomic<uint32_t>[n]) { par_for(n, true, 1u << 16, [&](size_t i) { p[i].store((uint32_t)i, std::memory_order_relaxed); }); }
    uint32_t find(uint32_t x) {
        for (;;) {
            uint32_t q = p[x].load(std::memory_order_relaxed); if (q == x) return x;
            const uint32_t r = p[q].load(std::memory_order_relaxed);
            if (r != q) p[x].compare_exchange_weak(q, r, std::memory_order_relaxed);
            x = r;
        }
    }
    void unite(uint32_t a, uint32_t b) {
        for (;;) {
            a = find(a); b = find(b); if (a == b) return;
            if (a < b) std::swap(a, b);
            uint32_t e = a; if (p[a].compare_exchange_strong(e, b, std::memory_order_relaxed)) return;
        }
    }
};
// polygons: 4-connected components (shared segment or area).  Numbered by their least box index.
void polygons(FlatLayer& f) {
    if (f.polys) return;
    f.polys = true;
    const std::vector<Box>& v = f.box; const size_t n = v.size();
    if (n == 0) { f.poff.assign(1, 0); return; }
    CUF uf(n);
    Tiles T; T.build(n, [&](size_t i) -> const Box& { return v[i]; }, 0, 1024);
    par_for(T.count(), true, 1, [&](size_t t) {
        // boxes that meet share a point of some closed tile, and are both listed there
        static thread_local std::vector<std::pair<int64_t, uint32_t>> s; static thread_local std::vector<uint32_t> act;
        s.clear(); act.clear();
        for (uint64_t k = T.off[t]; k < T.off[t + 1]; ++k) s.push_back({ v[T.idx[k]].x1, T.idx[k] });
        std::sort(s.begin(), s.end());
        for (auto& e : s) {
            const Box& b = v[e.second]; size_t k = 0;
            for (uint32_t j : act) {
                const Box& a = v[j];
                if (a.x2 < b.x1) continue;                  // passed
                act[k++] = j;
                int64_t dx, dy; cdims(a, b, dx, dy);
                if (dx >= 0 && dy >= 0 && (dx > 0 || dy > 0)) uf.unite(j, e.second);
            }
            act.resize(k); act.push_back(e.second);
        }
    });
    std::vector<uint32_t> root(n);
    par_for(n, true, 1u << 14, [&](size_t i) { root[i] = uf.find((uint32_t)i); });
    std::vector<uint32_t> num(n); uint32_t np = 0;
    for (size_t i = 0; i < n; ++i) if (root[i] == i) num[i] = np++;
    f.poff.assign((size_t)np + 1, 0); f.pbox.resize(n);
    for (size_t i = 0; i < n; ++i) ++f.poff[(size_t)num[root[i]] + 1];
    for (size_t q = 0; q < np; ++q) f.poff[q + 1] += f.poff[q];
    std::vector<uint32_t> at(f.poff.begin(), f.poff.end() - 1);
    for (size_t i = 0; i < n; ++i) f.pbox[at[num[root[i]]]++] = (uint32_t)i;
}

// The flat box counts, and whether one flat pass is the better plan.
struct Size { double flat = 0, stored = 0; };
Size size_of(const Dag& g, int root, bool useB) {
    Size z; const size_t n = g.cells.size();
    std::vector<char> s(n, 0); std::vector<int> order;
    std::function<void(int)> dfs = [&](int c) { if (s[(size_t)c]) return; s[(size_t)c] = 1; for (auto& p : g.cells[(size_t)c].pl) dfs(p.child); order.push_back(c); };
    dfs(root);
    std::vector<double> m(n, 0); m[(size_t)root] = 1;
    for (size_t i = order.size(); i-- > 0;) {
        const Cell& C = g.cells[(size_t)order[i]]; const double k = m[(size_t)order[i]];
        const double b = (double)C.a.size() + (useB ? (double)C.b.size() : 0);
        z.flat += k * b; z.stored += b;
        for (auto& p : C.pl) { const double e = (double)p.cols * (double)p.rows; m[(size_t)p.child] += k * e; z.stored += e; }
    }
    return z;
}
}  // namespace

void flat_cache_drop() { store().drop(); }

int flat_root(const Dag& g, bool useB) {
    if (!flat_result_wanted() || g.roots.size() != 1) return -1;
    static const double cap = [] { if (getenv("HIERBOOL_FORCE")) return 0.0; const char* e = getenv("HIERBOOL_FLAT_PASS"); return e ? atof(e) : 48e6; }();
    if (cap <= 0) return -1;
    const Size z = size_of(g, g.roots[0], useB);
    // the plan visits every stored box and every placement element at least once, and costs about
    // ten times as much per visit as the flat pass per box
    return z.flat <= cap && z.flat <= 1e6 + 10 * z.stored ? g.roots[0] : -1;
}

void flat_dim(const Dag& g, int root, int op, const std::vector<int64_t>& ds, DimResult& R) {
    const double t0 = now();
    const bool useB = op == D_ENCL;
    auto A = layer_of(g, root, 0); std::shared_ptr<FlatLayer> B; if (useB) B = layer_of(g, root, 1);
    store().put(g.uid_a, A); if (useB) store().put(g.uid_b, B);
    R.st.t_plan = now() - t0;
    static const std::vector<Box> none;
    DimCell& c = R.cells[(size_t)root];
    c.res = dim_flat(op, A->box, useB ? B->box : none, ds, true);
    c.state = 2; c.src = root;
    R.st.t_cmp = now() - t0 - R.st.t_plan;
    R.st.residual_a = A->box.size(); R.st.residual_b = useB ? B->box.size() : 0;
    for (auto& x : c.res) { R.st.out_boxes += x.h.size() + x.v.size(); R.st.out_edges += x.e.size(); }
}

void flat_topo(const Dag& g, int root, int op, const TopoParam& P, TopoResult& R) {
    const double t0 = now();
    const bool useB = !topo_is_pred(op);
    auto A = layer_of(g, root, 0); polygons(*A); store().put(g.uid_a, A);
    std::shared_ptr<FlatLayer> B; if (useB) { B = layer_of(g, root, 1); index(*B); store().put(g.uid_b, B); }
    R.st.t_plan = now() - t0;
    const size_t np = A->poff.size() - 1;
    // groups of whole polygons, neighbours together (polygon numbers follow the tile order)
    std::vector<uint32_t> cut(1, 0);
    for (uint32_t q = 0, q0 = 0; q < np; ++q) if (A->poff[q + 1] - A->poff[q0] >= 2048 || q + 1 == np) { cut.push_back(q + 1); q0 = q + 1; }
    std::vector<TopoOut> part(cut.size() - 1);
    std::atomic<uint64_t> view(0);
    par_for(part.size(), true, 1, [&](size_t k) {
        std::vector<Box> own, Bv;
        for (uint32_t j = A->poff[cut[k]]; j < A->poff[cut[k + 1]]; ++j) own.push_back(A->box[A->pbox[j]]);
        if (useB && !B->box.empty()) {
            const Tiles& T = B->index;
            for (auto& b : own) {
                const Box w = grow(b, 1);
                const int64_t i0 = std::max<int64_t>(0, fdiv(w.x1 - T.ox, T.side)), i1 = std::min(T.nx - 1, fdiv(w.x2 - T.ox, T.side));
                const int64_t j0 = std::max<int64_t>(0, fdiv(w.y1 - T.oy, T.side)), j1 = std::min(T.ny - 1, fdiv(w.y2 - T.oy, T.side));
                for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) {
                    const size_t t = (size_t)(j * T.nx + i);
                    for (uint64_t x = T.off[t]; x < T.off[t + 1]; ++x) {
                        const Box c = isect(B->box[T.idx[x]], w);
                        // listed in several tiles: taken in the first one it shares with the window
                        if (okb(c) && std::max(i0, fdiv(B->box[T.idx[x]].x1 - T.ox, T.side)) == i && std::max(j0, fdiv(B->box[T.idx[x]].y1 - T.oy, T.side)) == j) Bv.push_back(c);
                    }
                }
            }
            view += Bv.size();
        }
        part[k] = topo_flat(own, Bv, op, P);
    });
    TopoCell& c = R.cells[(size_t)root];
    size_t nr = 0, ne = 0; for (auto& p : part) { nr += p.region.size(); ne += p.edges.size(); c.npoly += p.npoly; }
    c.region.reserve(nr); c.edges.reserve(ne);
    for (auto& p : part) { c.region.insert(c.region.end(), p.region.begin(), p.region.end()); c.edges.insert(c.edges.end(), p.edges.begin(), p.edges.end()); p = TopoOut(); }
    if (ne) c.edges = edges_canon(std::move(c.edges));
    c.state = 2; c.src = root;
    R.st.t_cmp = now() - t0 - R.st.t_plan;
    R.st.polys = R.st.eval_polys = np; R.st.eval_tasks = part.size(); R.st.cells_evaluated = 1;
    R.st.residual_a = A->box.size(); R.st.residual_b = view;
    R.st.out_boxes = c.region.size(); R.st.out_edges = c.edges.size();
}

TopoOut topo_flat_par(std::vector<Box> A, std::vector<Box> B, int op, const TopoParam& P) {
    if (A.size() < 50000) return topo_flat(A, B, op, P);
    Dag g; g.cells.resize(1); g.roots.assign(1, 0);
    g.cells[0].a = std::move(A); g.cells[0].b = std::move(B);
    TopoResult R; R.cells.resize(1);
    flat_topo(g, 0, op, P, R);
    TopoOut o; o.region = std::move(R.cells[0].region); o.edges = std::move(R.cells[0].edges); o.npoly = R.cells[0].npoly;
    // polygons do not touch each other, so their canonical boxes are those of the whole region
    par_sort(o.region.begin(), o.region.end(), [](const Box& p, const Box& q) { return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1; });
    return o;
}

}  // namespace hb
