// hier_engine.cpp -- context-variant hierarchical Boolean engine (see hier_engine.hpp).
#include "hier_engine.hpp"
#include "region_split.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <sstream>
#include <unordered_set>
#include <atomic>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>
#include <cstdlib>
#include <cstdint>

namespace hb {

// ============================================================================ transforms
Xf Xf::from_ldb(double angle_deg, int mirror_x, double mag, int64_t ox, int64_t oy, bool& ok) {
    Xf t; ok = true;
    double q = angle_deg / 90.0, qr = std::nearbyint(q);
    if (std::fabs(q - qr) > 1e-9) { ok = false; return t; }
    int r = (int)(((long long)qr % 4 + 4) % 4);
    double mr = std::nearbyint(mag);
    if (!(mag > 0) || std::fabs(mag - mr) > 1e-12 || mr < 1) { ok = false; return t; }
    // R(r*90) * Mx, Mx = diag(1, -1) when mirrored
    static const int C[4] = { 1, 0, -1, 0 }, S[4] = { 0, 1, 0, -1 };
    int c = C[r], s = S[r], my = mirror_x ? -1 : 1;
    t.a = c; t.b = -s * my; t.c = s; t.d = c * my;
    t.m = (int64_t)mr; t.tx = ox; t.ty = oy;
    return t;
}
Box Xf::apply(const Box& r) const {
    int64_t ax, ay, bx, by;
    apply(r.x1, r.y1, ax, ay); apply(r.x2, r.y2, bx, by);
    return Box{ std::min(ax, bx), std::min(ay, by), std::max(ax, bx), std::max(ay, by) };
}
Xf Xf::compose(const Xf& in) const {
    Xf o;
    o.a = a * in.a + b * in.c; o.b = a * in.b + b * in.d;
    o.c = c * in.a + d * in.c; o.d = c * in.b + d * in.d;
    o.m = m * in.m;
    o.tx = m * (a * in.tx + b * in.ty) + tx;
    o.ty = m * (c * in.tx + d * in.ty) + ty;
    return o;
}
Xf Xf::inverse() const {   // m == 1: L^-1 = L^T
    Xf o; o.a = a; o.b = c; o.c = b; o.d = d; o.m = 1;
    o.tx = -(o.a * tx + o.b * ty); o.ty = -(o.c * tx + o.d * ty);
    return o;
}
int Xf::orient() const {
    int det = a * d - b * c;           // +1 rotation, -1 reflection
    int r;
    if (det > 0) r = (a == 1) ? 0 : (c == 1) ? 1 : (a == -1) ? 2 : 3;
    else r = (a == 1) ? 0 : (c == 1) ? 1 : (a == -1) ? 2 : 3;
    return r + (det < 0 ? 4 : 0);
}

// ============================================================================ region algebra
static inline bool keep_op(int op, bool pa, bool pb) {
    switch (op) { case OP_AND: return pa && pb; case OP_OR: return pa || pb; case OP_NOT: return pa && !pb; default: return pa != pb; }
}

// x intervals of op(a, b) for two lists of disjoint, non-touching, sorted intervals
static void iv_op(const detail::IvList& a, const detail::IvList& b, int op, detail::IvList& cur) {
    cur.clear();
    size_t i = 0, j = 0; bool pa = false, pb = false, in = false; int64_t xs = 0;
    while (i < a.size() || j < b.size()) {
        const int64_t xa = i < a.size() ? (pa ? a[i].second : a[i].first) : INT64_MAX;
        const int64_t xb = j < b.size() ? (pb ? b[j].second : b[j].first) : INT64_MAX;
        const int64_t x = std::min(xa, xb);
        if (xa == x) { if (pa) ++i; pa = !pa; }
        if (xb == x) { if (pb) ++j; pb = !pb; }
        const bool s = keep_op(op, pa, pb);
        if (s && !in) xs = x;
        else if (!s && in) cur.push_back({ xs, x });
        in = s;
    }
}
namespace {
struct RegionSweep {
    struct Open { int64_t x1, x2, y1; };
    detail::RowSweep rows; detail::IvList cur; std::vector<Open> open, nopen;
    void close_all(int64_t y, std::vector<Box>& out) { for (auto& o : open) out.push_back(Box{ o.x1, o.y1, o.x2, y }); open.clear(); }
    void run(detail::TBox* b, detail::TBox* e, int op, std::vector<Box>& out) {
        bool has[2] = { false, false }; int64_t ytop = INT64_MIN;
        for (detail::TBox* p = b; p < e; ++p) { has[p->w] = true; ytop = std::max(ytop, p->y2); }
        if ((op == OP_AND && !(has[0] && has[1])) || (op == OP_NOT && !has[0])) return;
        if (e - b == 1) { out.push_back(Box{ b->x1, b->y1, b->x2, b->y2 }); return; }
        open.clear();
        rows.run(b, e, [&](int64_t y, int64_t, const detail::IvList& a, const detail::IvList& c) {
            iv_op(a, c, op, cur);
            // vertical coalescing with the open strips of the previous band (canonical form)
            nopen.clear();
            size_t p = 0;
            for (auto& iv : cur) {
                while (p < open.size() && (open[p].x1 < iv.first || (open[p].x1 == iv.first && open[p].x2 != iv.second))) {
                    out.push_back(Box{ open[p].x1, open[p].y1, open[p].x2, y }); ++p;
                }
                if (p < open.size() && open[p].x1 == iv.first && open[p].x2 == iv.second) { nopen.push_back(open[p]); ++p; }
                else nopen.push_back({ iv.first, iv.second, y });
            }
            for (; p < open.size(); ++p) out.push_back(Box{ open[p].x1, open[p].y1, open[p].x2, y });
            open.swap(nopen);
        });
        close_all(ytop, out);
    }
};
}  // namespace

void sweep_merge(detail::TBox* b, detail::TBox* e, std::vector<Box>& out) {
    static thread_local RegionSweep sw;
    auto leaf = [&](detail::TBox* p, detail::TBox* q) { sw.run(p, q, OP_OR, out); };
    detail::gap_split(b, e, 1, 1, true, 0, leaf);
}

std::vector<Box> region_op(const std::vector<Box>& A, const std::vector<Box>& B, int op) {
    typedef detail::TBox TBox;
    std::vector<TBox> rs; rs.reserve(A.size() + B.size());
    for (auto& b : A) if (okb(b)) rs.push_back(TBox{ b.x1, b.y1, b.x2, b.y2, 0 });
    if ((op != OP_AND && op != OP_NOT) || !rs.empty())
        for (auto& b : B) if (okb(b)) rs.push_back(TBox{ b.x1, b.y1, b.x2, b.y2, 1 });
    std::vector<Box> out;
    if (rs.empty()) return out;
    if (rs.size() < 100000 || detail::in_worker() || detail::engine_threads() < 2) {
        RegionSweep sw;
        auto leaf = [&](TBox* b, TBox* e) { sw.run(b, e, op, out); };
        detail::gap_split(rs.data(), rs.data() + rs.size(), 1, 1, true, 0, leaf);
    } else {
        // Cut along gaps until the pieces are small, sorting the large ones in threads; then the
        // pieces, in groups of a few thousand boxes, are cut further and swept in parallel.
        struct Pc { TBox *b, *e; int axis; bool fresh; };
        std::vector<Pc> todo{ Pc{ rs.data(), rs.data() + rs.size(), 1, true } }, pc;
        while (!todo.empty()) {
            const Pc c = todo.back(); todo.pop_back();
            if (c.e - c.b <= 16384) { pc.push_back(c); continue; }
            bool cut = false;
            for (int t = 0, ax = c.axis; t < (c.fresh ? 2 : 1) && !cut; ++t, ax ^= 1) {
                auto lo = [ax](const TBox& r) { return ax == 0 ? r.x1 : r.y1; }; auto hi = [ax](const TBox& r) { return ax == 0 ? r.x2 : r.y2; };
                detail::par_sort(c.b, c.e, [&](const TBox& p, const TBox& q) { return lo(p) < lo(q); });
                TBox* st = c.b; int64_t h = hi(*c.b);
                for (TBox* p = c.b + 1; p < c.e; ++p) {
                    if (lo(*p) > h) { todo.push_back(Pc{ st, p, ax ^ 1, false }); st = p; cut = true; h = hi(*p); }
                    else h = std::max(h, hi(*p));
                }
                if (cut) todo.push_back(Pc{ st, c.e, ax ^ 1, false });
            }
            if (!cut) { Pc d = c; d.axis = -1; pc.push_back(d); }        // one block
        }
        std::vector<size_t> grp(1, 0); size_t nb = 0;
        for (size_t i = 0; i < pc.size(); ++i) { nb += (size_t)(pc[i].e - pc[i].b); if (nb >= 4096 || i + 1 == pc.size()) { grp.push_back(i + 1); nb = 0; } }
        std::vector<std::vector<Box>> part(grp.size() - 1);
        detail::par_for(part.size(), true, 1, [&](size_t k) {
            RegionSweep sw;
            auto leaf = [&](TBox* b, TBox* e) { sw.run(b, e, op, part[k]); };
            for (size_t i = grp[k]; i < grp[k + 1]; ++i) {
                if (pc[i].axis < 0) leaf(pc[i].b, pc[i].e);
                else detail::gap_split(pc[i].b, pc[i].e, 1, pc[i].axis, pc[i].fresh, 0, leaf);
            }
        });
        std::vector<size_t> po(part.size() + 1, 0);
        for (size_t k = 0; k < part.size(); ++k) po[k + 1] = po[k] + part[k].size();
        out.resize(po.back());
        detail::par_for(part.size(), true, 8, [&](size_t k) { std::copy(part[k].begin(), part[k].end(), out.begin() + (long)po[k]); std::vector<Box>().swap(part[k]); });
    }
    detail::par_sort(out.begin(), out.end(), [](const Box& p, const Box& q) {
        return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1; });
    return out;
}
std::vector<Box> region_merge(const std::vector<Box>& A) { static const std::vector<Box> e; return region_op(A, e, OP_OR); }
std::vector<Box> region_clip(const std::vector<Box>& A, const Box& w) {
    std::vector<Box> t; t.reserve(A.size());
    for (auto& b : A) { Box c = isect(b, w); if (okb(c)) t.push_back(c); }
    return region_merge(t);
}
long double region_area(const std::vector<Box>& v) {
    long double s = 0; for (auto& b : v) if (okb(b)) s += (long double)(b.x2 - b.x1) * (long double)(b.y2 - b.y1); return s;
}
static inline uint64_t mix64(uint64_t z) {
    z += 0x9e3779b97f4a7c15ull; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31);
}
uint64_t region_hash(const std::vector<Box>& v, uint64_t seed) {
    uint64_t h = mix64(seed ^ v.size());
    for (auto& b : v) { h = mix64(h ^ (uint64_t)b.x1); h = mix64(h ^ (uint64_t)b.y1); h = mix64(h ^ (uint64_t)b.x2); h = mix64(h ^ (uint64_t)b.y2); }
    return h;
}
bool bbox_of(const std::vector<Box>& v, Box& o) {
    bool any = false; for (auto& b : v) { if (!okb(b)) continue; o = any ? hull(o, b) : b; any = true; } return any;
}

static std::vector<int> roots_of(const Dag& g) {
    std::vector<int> roots;
    std::vector<char> ref(g.cells.size(), 0);
    for (auto& c : g.cells) for (auto& p : c.pl) if (p.child >= 0 && (size_t)p.child < g.cells.size()) ref[p.child] = 1;
    for (size_t i = 0; i < g.cells.size(); ++i) if (!ref[i]) roots.push_back((int)i);
    return roots;
}
void Dag::compute_roots() { roots = roots_of(*this); }

// ============================================================================ spatial index
// Uniform grid over a fixed set of boxes; large boxes (> 16 grid cells) go to a scan list.
struct GridIndex {
    Box hb{}; bool any = false; int64_t cs = 1; int64_t nx = 0, ny = 0;
    std::vector<std::vector<uint32_t>> cells; std::vector<uint32_t> big;
    const std::vector<Box>* boxes = nullptr;
    void build(const std::vector<Box>& bs) {
        boxes = &bs; cells.clear(); big.clear(); any = false;
        if (bs.empty()) return;
        for (auto& b : bs) { if (!okb(b)) continue; hb = any ? hull(hb, b) : b; any = true; }   // skip placeholders
        if (!any) return;
        if (bs.size() < 32) { for (uint32_t i = 0; i < bs.size(); ++i) big.push_back(i); nx = ny = 0; return; }
        std::vector<int64_t> sz; sz.reserve(bs.size());
        for (auto& b : bs) sz.push_back(std::max(b.x2 - b.x1, b.y2 - b.y1));
        std::nth_element(sz.begin(), sz.begin() + sz.size() / 2, sz.end());
        cs = std::max<int64_t>(1, sz[sz.size() / 2] * 2);
        long double W = (long double)(hb.x2 - hb.x1), H = (long double)(hb.y2 - hb.y1);
        long double maxcells = std::max<long double>(64, 4.0L * bs.size());
        while ((W / cs + 1) * (H / cs + 1) > maxcells) cs *= 2;
        nx = (int64_t)(W / cs) + 1; ny = (int64_t)(H / cs) + 1;
        cells.assign((size_t)(nx * ny), {});
        for (uint32_t i = 0; i < bs.size(); ++i) {
            const Box& b = bs[i];
            if (!okb(b)) continue;
            int64_t gx1 = (b.x1 - hb.x1) / cs, gx2 = (b.x2 - 1 - hb.x1) / cs, gy1 = (b.y1 - hb.y1) / cs, gy2 = (b.y2 - 1 - hb.y1) / cs;
            gx2 = std::max(gx1, gx2); gy2 = std::max(gy1, gy2);
            if ((gx2 - gx1 + 1) * (gy2 - gy1 + 1) > 16) { big.push_back(i); continue; }
            for (int64_t gy = gy1; gy <= gy2; ++gy) for (int64_t gx = gx1; gx <= gx2; ++gx) cells[(size_t)(gy * nx + gx)].push_back(i);
        }
    }
    template <class F> void query(const Box& w, F&& f) const {
        if (!any || !ovl(w, hb)) return;   // thread-safe: no mutable state
        for (uint32_t i : big) if (ovl((*boxes)[i], w)) f(i);
        if (nx == 0) return;
        Box q = isect(w, hb);
        int64_t gx1 = (q.x1 - hb.x1) / cs, gx2 = (q.x2 - 1 - hb.x1) / cs, gy1 = (q.y1 - hb.y1) / cs, gy2 = (q.y2 - 1 - hb.y1) / cs;
        gx1 = std::max<int64_t>(0, gx1); gy1 = std::max<int64_t>(0, gy1); gx2 = std::min(nx - 1, gx2); gy2 = std::min(ny - 1, gy2);
        for (int64_t gy = gy1; gy <= gy2; ++gy) for (int64_t gx = gx1; gx <= gx2; ++gx)
            for (uint32_t i : cells[(size_t)(gy * nx + gx)]) {
                const Box& b = (*boxes)[i];
                if (!ovl(b, w)) continue;
                // report an item once: in the first grid cell of (item span n query span)
                if (gx != std::max(gx1, (b.x1 - hb.x1) / cs) || gy != std::max(gy1, (b.y1 - hb.y1) / cs)) continue;
                f(i);
            }
    }
};

// floor division
static inline int64_t fdiv(int64_t a, int64_t b) { int64_t q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) --q; return q; }
// indices k in [klo, khi] with (a1 + k*s, a2 + k*s) overlapping (w1, w2) (open intervals)
static bool range1d(int64_t a1, int64_t a2, int64_t s, int64_t w1, int64_t w2, int64_t klo, int64_t khi, int64_t& k0, int64_t& k1) {
    if (s == 0) { if (a1 < w2 && a2 > w1) { k0 = klo; k1 = khi; return k0 <= k1; } return false; }
    if (s < 0) {   // substitute k' = -k
        int64_t j0, j1; if (!range1d(a1, a2, -s, w1, w2, -khi, -klo, j0, j1)) return false; k0 = -j1; k1 = -j0; return true;
    }
    // a1 + k s < w2  ->  k < (w2 - a1)/s  ->  k <= ceil((w2-a1)/s) - 1 = fdiv(w2 - a1 - 1, s)
    // a2 + k s > w1  ->  k > (w1 - a2)/s  ->  k >= fdiv(w1 - a2, s) + 1
    k0 = std::max(klo, fdiv(w1 - a2, s) + 1);
    k1 = std::min(khi, fdiv(w2 - a1 - 1, s));
    return k0 <= k1;
}

// ============================================================================ engine
// No in-tree plc_signature definition; weak undefined symbols break macOS linking.
static inline void plc_signature_safe(int32_t cell,int32_t layer,int64_t ox,int64_t oy,int64_t parent,int64_t* sig){
    *sig = (int64_t)((uint64_t)cell*1469598103934665603ull ^ (uint64_t)layer*1099511628211ull ^ (uint64_t)ox ^ ((uint64_t)oy<<1) ^ (uint64_t)parent);
}
namespace {

struct LStats { uint64_t gathers = 0, gather_boxes = 0, box_ops = 0; };
static thread_local LStats tls;
static void flush_tls(Stats& st, std::mutex& mu) {
    std::lock_guard<std::mutex> lk(mu);
    st.gathers += tls.gathers; st.gather_boxes += tls.gather_boxes; st.box_ops += tls.box_ops; tls = LStats();
}
static int n_threads() {
    static int n = [] { const char* e = getenv("HIERBOOL_THREADS"); int t = e ? atoi(e) : (int)std::thread::hardware_concurrency();
                        return std::max(1, std::min(t, 64)); }();
    return n;
}

struct PInfo {
    int child = -1; Place p;
    bool hasA = false, hasB = false;
    Box e0A{}, e0B{};     // child flat bbox at element 0 (parent coords)
    Box totA{}, totB{};   // hull over all elements
    int sep = 0;          // 0 non-separable, 1: x<-k y<-r, 2: x<-r y<-k
    int64_t n() const { return p.cols * p.rows; }
    void off(int64_t k, int64_t r, int64_t& dx, int64_t& dy) const { dx = k * p.ux + r * p.vx; dy = k * p.uy + r * p.vy; }
    Xf te(int64_t k, int64_t r) const { int64_t dx, dy; off(k, r, dx, dy); return p.t.translated(dx, dy); }
};

struct CInfo {
    std::vector<Box> A, B;                 // merged local geometry
    bool hasA = false, hasB = false;       // flat subtree nonempty on A/B
    Box bbA{}, bbB{};                      // flat subtree bboxes
    Box lbA{}, lbB{}; bool lhA = false, lhB = false;   // local bboxes
    std::vector<PInfo> pl;                 // live placements (mag==1, child has A or B)
    std::vector<Box> F;                    // merged local footprint A_loc u B_loc
    GridIndex ixA, ixB;                    // local boxes
    std::vector<Box> plA, plB;             // placement total bboxes (empty box if absent)
    GridIndex ipA, ipB;
};

struct Engine {
    const Dag& g; const Options& o; Result& R;
    std::vector<CInfo> ci;
    bool needA = false, needB = false;    // which foreign layers can change the result
    std::unordered_map<uint64_t, std::vector<int>> memo;
    std::deque<std::vector<Box>> vctxA, vctxB;    // per variant context (stable references)

    // Responsibility (who emits which part of R) and the foreign geometry it needs:
    //   respA: every A_loc owner emits R n A_loc  -> needs foreign B inside own A  (needB)
    //   respB: every B_loc owner emits R n B_loc  -> needs foreign A inside own B  (needA)
    //   AND: R c A n B, so respA alone or respB alone covers R.   NOT: R c A -> respA.
    //   XOR: R c A u B -> both.   OR: R n (A_loc u B_loc) = A_loc u B_loc, no context.
    bool respA = false, respB = false;
    Engine(const Dag& gg, const Options& oo, Result& rr) : g(gg), o(oo), R(rr) {}
    void set_roles() {
        int own = o.and_owner;
        if (o.op == OP_AND && own < 0) {   // auto: the layer with more geometry above the leaves owns
            uint64_t na = 0, nb = 0;
            for (auto& I : ci) if (!I.pl.empty()) { na += I.A.size(); nb += I.B.size(); }
            own = (na >= nb) ? 0 : 1;
        }
        switch (o.op) {
            case OP_AND: respA = (own == 0 || own == 2); respB = (own == 1 || own == 2); R.st.and_owner = own; break;
            case OP_NOT: respA = true; break;
            case OP_XOR: respA = respB = true; break;
            default: break;
        }
        needB = respA; needA = respB;
    }

    // ---------------------------------------------------------------- build (lift + prune)
    std::vector<int> topo;   // children before parents
    bool build() {
        size_t n = g.cells.size(); ci.assign(n, CInfo());
        std::vector<int> st(n, 0);
        std::function<bool(int)> dfs = [&](int c) -> bool {
            if (st[c] == 2) { return true; }
            if (st[c] == 1) { R.error = "cycle in cell graph at " + g.cells[c].name; return false; }
            st[c] = 1;
            for (auto& p : g.cells[c].pl) if (p.child >= 0 && (size_t)p.child < n && !dfs(p.child)) return false;
            st[c] = 2; topo.push_back(c); return true;
        };
        for (size_t c = 0; c < n; ++c) if (!dfs((int)c)) return false;
        for (int c : topo) {
            const Cell& cell = g.cells[c]; CInfo& I = ci[c];
            std::vector<Box> la = cell.a, lb = cell.b;
            R.st.placements += cell.pl.size();
            for (auto& p : cell.pl) {
                if (p.child < 0 || (size_t)p.child >= n) continue;
                if (p.cols * p.rows > 1) R.st.array_placements++;
                const CInfo& C = ci[p.child];
                if (!C.hasA && !C.hasB) { R.st.pruned_placements++; continue; }
                if (p.t.m != 1) {   // magnified placement: inline its flattened geometry (exact, integer)
                    bool ov = false;
                    for (int L = 0; L < 2; ++L) {
                        auto fl = flatten_dag(g, p.child, L == 0, (size_t)200000000, ov);
                        if (ov) { R.error = "magnified placement subtree too large to inline"; return false; }
                        auto& dst = L == 0 ? la : lb;
                        for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k) {
                            Xf t = p.t.translated(k * p.ux + r * p.vx, k * p.uy + r * p.vy);
                            for (auto& b : fl) dst.push_back(t.apply(b));
                        }
                    }
                    continue;
                }
                PInfo q; q.child = p.child; q.p = p;
                q.p.cols = std::max<int64_t>(1, q.p.cols); q.p.rows = std::max<int64_t>(1, q.p.rows);
                q.hasA = C.hasA; q.hasB = C.hasB;
                auto corners = [&](const Box& cb, Box& e0, Box& tot) {
                    e0 = q.p.t.apply(cb); tot = e0;
                    int64_t ks[2] = { 0, q.p.cols - 1 }, rs[2] = { 0, q.p.rows - 1 };
                    for (int64_t k : ks) for (int64_t r : rs) { int64_t dx, dy; q.off(k, r, dx, dy); Box s{ e0.x1 + dx, e0.y1 + dy, e0.x2 + dx, e0.y2 + dy }; tot = hull(tot, s); }
                };
                if (q.hasA) corners(C.bbA, q.e0A, q.totA);
                if (q.hasB) corners(C.bbB, q.e0B, q.totB);
                bool kx = (q.p.cols == 1 || q.p.uy == 0) && (q.p.rows == 1 || q.p.vx == 0);
                bool ky = (q.p.cols == 1 || q.p.ux == 0) && (q.p.rows == 1 || q.p.vy == 0);
                q.sep = kx ? 1 : ky ? 2 : 0;
                I.pl.push_back(q);
            }
            R.st.box_ops += la.size() + lb.size();
            I.A = region_merge(la); I.B = region_merge(lb);
            I.lhA = bbox_of(I.A, I.lbA); I.lhB = bbox_of(I.B, I.lbB);
            I.hasA = I.lhA; I.bbA = I.lbA; I.hasB = I.lhB; I.bbB = I.lbB;
            for (auto& q : I.pl) {
                if (q.hasA) { I.bbA = I.hasA ? hull(I.bbA, q.totA) : q.totA; I.hasA = true; }
                if (q.hasB) { I.bbB = I.hasB ? hull(I.bbB, q.totB) : q.totB; I.hasB = true; }
            }
            { std::vector<Box> u = I.A; u.insert(u.end(), I.B.begin(), I.B.end()); I.F = region_merge(u); }
            I.ixA.build(I.A); I.ixB.build(I.B);
            for (auto& q : I.pl) { I.plA.push_back(q.hasA ? q.totA : Box{}); I.plB.push_back(q.hasB ? q.totB : Box{}); }
            I.ipA.build(I.plA); I.ipB.build(I.plB);
            R.st.lifted_a += I.hasA; R.st.lifted_b += I.hasB;
        }
        R.st.cells = n;
        return true;
    }

    // elements of placement q whose layer-X element bbox overlaps w (strict); calls f(k, r)
    template <class F> void elems(const PInfo& q, bool A, const Box& w, F&& f, int64_t skipk = -1, int64_t skipr = -1) const {
        const Box& e0 = A ? q.e0A : q.e0B;
        if (!(A ? q.hasA : q.hasB)) return;
        const Box& tot = A ? q.totA : q.totB;
        if (!ovl(tot, w)) return;
        int64_t k0 = 0, k1 = q.p.cols - 1, r0 = 0, r1 = q.p.rows - 1;
        if (q.sep == 1) {
            if (!range1d(e0.x1, e0.x2, q.p.ux, w.x1, w.x2, 0, q.p.cols - 1, k0, k1)) return;
            if (!range1d(e0.y1, e0.y2, q.p.vy, w.y1, w.y2, 0, q.p.rows - 1, r0, r1)) return;
        } else if (q.sep == 2) {
            if (!range1d(e0.y1, e0.y2, q.p.uy, w.y1, w.y2, 0, q.p.cols - 1, k0, k1)) return;
            if (!range1d(e0.x1, e0.x2, q.p.vx, w.x1, w.x2, 0, q.p.rows - 1, r0, r1)) return;
        }
        for (int64_t r = r0; r <= r1; ++r) for (int64_t k = k0; k <= k1; ++k) {
            if (k == skipk && r == skipr) continue;
            if (q.sep == 0) { int64_t dx, dy; q.off(k, r, dx, dy); Box s{ e0.x1 + dx, e0.y1 + dy, e0.x2 + dx, e0.y2 + dy }; if (!ovl(s, w)) continue; }
            f(k, r);
        }
    }

    // all layer-X geometry of cell c's flattened subtree inside w (cell coords), appended clipped
    // cap: stop collecting once out holds more than cap boxes (the caller discards the result)
    void gather(int c, bool A, const Box& w, std::vector<Box>& out, size_t cap = SIZE_MAX) {
        const CInfo& I = ci[c];
        if (out.size() > cap) return;
        if (!(A ? I.hasA : I.hasB) || !ovl(A ? I.bbA : I.bbB, w)) return;
        tls.gathers++;
        const auto& L = A ? I.A : I.B;
        (A ? I.ixA : I.ixB).query(w, [&](uint32_t i) { out.push_back(isect(L[i], w)); });
        gather_children(c, A, w, out, -1, -1, -1, cap);
    }
    void gather_children(int c, bool A, const Box& w, std::vector<Box>& out, int skipq, int64_t skipk, int64_t skipr,
                         size_t cap = SIZE_MAX) {
        const CInfo& I = ci[c];
        (A ? I.ipA : I.ipB).query(w, [&](uint32_t qi) {
            const PInfo& q = I.pl[qi];
            elems(q, A, w, [&](int64_t k, int64_t r) {
                if (out.size() > cap) return;
                Xf t = q.te(k, r);
                Box wc = t.inverse().apply(w);
                size_t s = out.size();
                gather(q.child, A, wc, out, cap);
                for (size_t j = s; j < out.size(); ++j) out[j] = t.apply(out[j]);
            }, (int)qi == skipq ? skipk : -1, (int)qi == skipq ? skipr : -1);
        });
    }

    // context of element (qi; k, r) of cell c (variant context cA/cB), in child coords
    void element_ctx(int c, const std::vector<Box>& cA, const std::vector<Box>& cB, int qi, int64_t k, int64_t r,
                     std::vector<Box>& oA, std::vector<Box>& oB) {
        const CInfo& I = ci[c]; const PInfo& q = I.pl[qi]; const CInfo& C = ci[q.child];
        Xf t = q.te(k, r), ti = t.inverse();
        oA.clear(); oB.clear();
        for (int L = 0; L < 2; ++L) {
            bool A = (L == 0);
            if (A ? !(needA && C.hasB) : !(needB && C.hasA)) continue;
            Box wc = A ? C.bbB : C.bbA;          // foreign A matters inside own B, foreign B inside own A
            Box w = t.apply(wc);
            std::vector<Box> tmp;
            const auto& ctx = A ? cA : cB;
            for (auto& b : ctx) if (ovl(b, w)) tmp.push_back(isect(b, w));
            const auto& Lb = A ? I.A : I.B;
            (A ? I.ixA : I.ixB).query(w, [&](uint32_t i) { tmp.push_back(isect(Lb[i], w)); });
            gather_children(c, A, w, tmp, qi, k, r);
            tls.gather_boxes += tmp.size();
            if (tmp.empty()) continue;
            for (auto& b : tmp) b = ti.apply(b);
            tls.box_ops += tmp.size();
            auto ctx2 = region_clip(tmp, wc);
            // exact relevance: foreign A only matters on own B, foreign B only on own A
            const std::vector<Box>* own = own_flat(q.child, !A);
            if (own && !ctx2.empty()) { tls.box_ops += ctx2.size() + own->size(); ctx2 = region_op(ctx2, *own, OP_AND); }
            (A ? oA : oB) = std::move(ctx2);
        }
    }

    // canonical flattened layer-X geometry of a cell subtree (cell coords), cached; nullptr if too big
    std::vector<std::vector<Box>> ownA, ownB; std::vector<char> ownStA, ownStB;   // 0 unknown 1 ok 2 too big
    const std::vector<Box>* own_flat(int c, bool A) {   // read-only once prepared (prepare_own)
        auto& st = A ? ownStA : ownStB; auto& v = A ? ownA : ownB;
        if (st[c] == 0) {
            std::vector<Box> tmp; const CInfo& I = ci[c];
            if (A ? I.hasA : I.hasB) {
                // bounded: a subtree over the limit is abandoned as soon as the limit is passed,
                // instead of being flattened completely first
                gather(c, A, A ? I.bbA : I.bbB, tmp, (size_t)o.own_flat_limit);
                if (tmp.size() > (size_t)o.own_flat_limit) { st[c] = 2; return nullptr; }
            }
            v[c] = region_merge(tmp); st[c] = 1;
        }
        return st[c] == 1 ? &v[c] : nullptr;
    }

    std::mutex mu;
    void prepare_own(int child) {   // sequential: fill the own_flat cache before a parallel phase
        if (ownStA.empty()) { ownStA.assign(ci.size(), 0); ownStB.assign(ci.size(), 0); ownA.assign(ci.size(), {}); ownB.assign(ci.size(), {}); }
        const CInfo& C = ci[child];
        if (needA && C.hasB) own_flat(child, false);
        if (needB && C.hasA) own_flat(child, true);
    }
    template <class F> void parallel_for(size_t n, F&& f) {
        int nt = n_threads();
        if (nt <= 1 || n < 64) { for (size_t j = 0; j < n; ++j) f(j); return; }
        std::atomic<size_t> next(0);
        auto work = [&] { for (;;) { size_t j0 = next.fetch_add(16); if (j0 >= n) break; for (size_t j = j0; j < std::min(n, j0 + 16); ++j) f(j); } flush_tls(R.st, mu); };
        std::vector<std::thread> th; for (int t = 1; t < nt; ++t) th.emplace_back(work);
        work(); for (auto& t : th) t.join();
    }

    // ---------------------------------------------------------------- variants
    // Constant placement-enumeration lambda: context signature (hash) + lossless compressed ctx.
    // Dedup by (cell, ctx_key, ctx bytes) => minimal hierarchy promotion (no duplicate variants).
    std::vector<std::vector<uint8_t>> vctxAc, vctxBc; // compressed ctx (low_memory mode)

    static std::vector<uint8_t> enc_ctx(const std::vector<Box>& v){
        std::vector<uint8_t> out; out.reserve(v.size()*8);
        auto putu=[&](uint64_t x){ while(x>=0x80){ out.push_back((uint8_t)(x|0x80)); x>>=7; } out.push_back((uint8_t)x); };
        auto puts=[&](int64_t x){ uint64_t zz=((uint64_t)x<<1) ^ (uint64_t)(x>>63); putu(zz); };
        putu(v.size()); int64_t px1=0,py1=0,px2=0,py2=0;
        for(auto &b: v){ puts((int64_t)b.x1-px1); puts((int64_t)b.y1-py1); puts((int64_t)b.x2-px2); puts((int64_t)b.y2-py2); px1=b.x1; py1=b.y1; px2=b.x2; py2=b.y2; }
        return out;
    }
    static bool eq_ctx_enc(const std::vector<uint8_t>& enc, const std::vector<Box>& b){
        return enc == enc_ctx(b);
    }

    static uint64_t ctx_key(int c, const std::vector<Box>& cA, const std::vector<Box>& cB) {
        uint64_t k = mix64(mix64((uint64_t)c + 0x1234567ull) ^ region_hash(cA, 0xA11CEull) ^ (region_hash(cB, 0xB0Bull) * 3));
        // Optional Fortran constant-placement-lambda f(x) (ISO_C_BINDING) for context selection key.
        static int use_f = -1;
        if (use_f < 0) { const char* e = std::getenv("HIERBOOL_FORTRAN_LAMBDA"); use_f = (e && (*e=='1'||*e=='t'||*e=='T')) ? 1 : 0; }
        if (use_f) {
            int64_t sig = 0;
            plc_signature_safe((int32_t)c, 0, (int64_t)(uint32_t)k, (int64_t)(uint32_t)(k>>32), 0, &sig);
            k ^= (uint64_t)sig;
        }
        return k;
    }
    int find_variant(int c, uint64_t key, const std::vector<Box>& cA, const std::vector<Box>& cB) const {
        auto eq = [](const std::vector<Box>& x, const std::vector<Box>& y) {
            if (x.size() != y.size()) return false;
            for (size_t i = 0; i < x.size(); ++i) if (x[i].x1 != y[i].x1 || x[i].y1 != y[i].y1 || x[i].x2 != y[i].x2 || x[i].y2 != y[i].y2) return false;
            return true; };
        auto it = memo.find(key);
        if (it != memo.end())
            for (int v : it->second) {
                if (R.vars[v].cell != c) continue;
                if (o.low_memory) {
                    // compressed ctx may be freed after eval; only match when still present
                    if (vctxAc[v].empty() && vctxBc[v].empty() && !(cA.empty() && cB.empty())) continue;
                    if (eq_ctx_enc(vctxAc[v], cA) && eq_ctx_enc(vctxBc[v], cB)) return v;
                } else {
                    if (eq(vctxA[v], cA) && eq(vctxB[v], cB)) return v;
                }
            }
        return -1;
    }
    int lookup_or_make(int c, std::vector<Box>&& cA, std::vector<Box>&& cB, bool& made) {
        made = false;
        uint64_t key = ctx_key(c, cA, cB);
        int fv = find_variant(c, key, cA, cB);
        if (fv >= 0) return fv;
        int v = (int)R.vars.size();
        R.vars.emplace_back();
        R.vars[v].cell = c; R.vars[v].key = key; R.vars[v].ctx_empty = cA.empty() && cB.empty();
        R.vars[v].ctx_boxes = cA.size() + cB.size();
        if (o.low_memory) {
            vctxAc.push_back(enc_ctx(cA)); vctxBc.push_back(enc_ctx(cB));
            vctxA.emplace_back(); vctxB.emplace_back(); // keep indices aligned
        } else {
            vctxAc.emplace_back(); vctxBc.emplace_back();
            vctxA.push_back(std::move(cA)); vctxB.push_back(std::move(cB));
        }
        memo[key].push_back(v); // keep dedup => minimal hierarchy promotion
        R.st.variants++; if (!R.vars[v].ctx_empty) R.st.variants_ctx++;
        made = true;
        return v;
    }
    int variant(int c, std::vector<Box> cA, std::vector<Box> cB) {
        bool made; int v = lookup_or_make(c, std::move(cA), std::move(cB), made);
        if (made) ensure(v);
        return v;
    }
    void ensure(int v) {
        if (R.vars[v].state != 0) return;   // state 1 cannot recur: the cell graph is acyclic
        R.vars[v].state = 1;
        if (ci[R.vars[v].cell].pl.empty()) local_out(v, true); else body(v);
        R.vars[v].state = 2;
        // keep compressed ctx in low_memory for dedup/minimal promotion; drop expanded copy if any
        if (o.low_memory) { std::vector<Box>().swap(vctxA[v]); std::vector<Box>().swap(vctxB[v]); }
    }

    // R restricted to this cell's responsibility region inside window W (cell coords), appended to out
    void local_window(int c, const std::vector<Box>& cA, const std::vector<Box>& cB, const Box& W, bool whole, std::vector<Box>& out) {
        const CInfo& I = ci[c];
        std::vector<Box> Al, Bl;
        if (whole) { Al = I.A; Bl = I.B; }
        else {
            I.ixA.query(W, [&](uint32_t i) { Al.push_back(isect(I.A[i], W)); });
            I.ixB.query(W, [&](uint32_t i) { Bl.push_back(isect(I.B[i], W)); });
        }
        if (Al.empty() && Bl.empty()) return;
        if (o.op == OP_OR) { if (whole) { out = I.F; return; } Al.insert(Al.end(), Bl.begin(), Bl.end()); auto m = region_merge(Al); out.insert(out.end(), m.begin(), m.end()); return; }
        bool useA = respA && !Al.empty(), useB = respB && !Bl.empty();
        if (!useA && !useB) return;
        std::vector<Box> At = Al, Bt = Bl;
        bool ext = false;
        Box wa{}, wb{};
        if (useA && bbox_of(Al, wb)) {     // B_tot needed on own A
            size_t s0 = Bt.size();
            for (auto& x : cB) if (ovl(x, wb)) Bt.push_back(isect(x, wb));
            gather_children(c, false, wb, Bt, -1, -1, -1);
            ext |= Bt.size() > s0;
        }
        if (useB && bbox_of(Bl, wa)) {     // A_tot needed on own B
            size_t s0 = At.size();
            for (auto& x : cA) if (ovl(x, wa)) At.push_back(isect(x, wa));
            gather_children(c, true, wa, At, -1, -1, -1);
            ext |= At.size() > s0;
        }
        tls.box_ops += At.size() + Bt.size();
        auto r = region_op(At, Bt, o.op);
        if (r.empty()) return;
        // clip to the responsibility region (only needed when foreign geometry entered)
        bool need_clip = ext && !(o.op == OP_AND && useA && !useB) && !(o.op == OP_NOT) && !(o.op == OP_AND && useB && !useA);
        if (need_clip) {
            std::vector<Box> resp; if (useA) resp = Al; if (useB) resp.insert(resp.end(), Bl.begin(), Bl.end());
            r = region_op(r, resp, OP_AND);
        } else if (o.op == OP_AND && useA && !useB && ext) {
            // r c At = Al already; nothing to do
        }
        out.insert(out.end(), r.begin(), r.end());
    }

    // local responsibility output of variant v.  Thread-safe (writes only vars[v]); large cells are
    // tiled and the tiles evaluated in parallel (only from the sequential driver).
    void local_out(int v, bool may_parallel = false) {
        const int c = R.vars[v].cell; const CInfo& I = ci[c];
        const std::vector<Box>& cA = vctxA[v]; const std::vector<Box>& cB = vctxB[v];
        std::vector<Box> lout;
        if (I.lhA || I.lhB) {
            Box hb = I.lhA ? I.lbA : I.lbB; if (I.lhA && I.lhB) hb = hull(I.lbA, I.lbB);
            size_t nloc = I.A.size() + I.B.size();
            if (!may_parallel || nloc <= o.tile_boxes) local_window(c, cA, cB, hb, true, lout);
            else {
                int64_t nt = (int64_t)std::ceil(std::sqrt((double)nloc / (double)(o.tile_boxes / 4 + 1)));
                nt = std::max<int64_t>(2, std::min<int64_t>(nt, 256));
                int64_t W = hb.x2 - hb.x1, H = hb.y2 - hb.y1;
                std::vector<Box> tiles;
                for (int64_t ty = 0; ty < nt; ++ty) for (int64_t tx = 0; tx < nt; ++tx) {
                    Box t{ hb.x1 + W * tx / nt, hb.y1 + H * ty / nt, hb.x1 + W * (tx + 1) / nt, hb.y1 + H * (ty + 1) / nt };
                    if (okb(t)) tiles.push_back(t);
                }
                std::vector<std::vector<Box>> part(tiles.size());
                parallel_for(tiles.size(), [&](size_t j) { local_window(c, cA, cB, tiles[j], false, part[j]); });
                for (auto& p : part) lout.insert(lout.end(), p.begin(), p.end());
            }
        }
        R.vars[v].out = std::move(lout);
        R.vars[v].nonempty = !R.vars[v].out.empty();
        R.vars[v].state = 2;
    }

    void body(int v) {
        const int c = R.vars[v].cell; const CInfo& I = ci[c];
        const std::vector<Box>& cA = vctxA[v]; const std::vector<Box>& cB = vctxB[v];   // deque: stable
        local_out(v, true);

        // ---- placements: (1) plan context jobs (lattice-orbit classification), (2) gather all job
        // contexts in parallel, (3) resolve variants sequentially in job order (deterministic ids).
        auto t0 = std::chrono::steady_clock::now();
        struct Job { int qi; int64_t k, r; };
        std::vector<Job> jobs;
        struct PPlan { std::vector<int64_t> ejob; };    // per element -> job index
        std::vector<PPlan> plans(I.pl.size());
        for (int qi = 0; qi < (int)I.pl.size(); ++qi) {
            const PInfo& q = I.pl[qi]; const CInfo& C = ci[q.child];
            const int64_t n = q.n();
            PPlan& P = plans[qi];
            if (n == 1) { P.ejob.assign(1, (int64_t)jobs.size()); jobs.push_back({ qi, 0, 0 }); R.st.elements_individual++; continue; }
            // windows at element 0 (parent coords): foreign A inside own B, foreign B inside own A
            bool wantA = needA && C.hasB, wantB = needB && C.hasA;
            Box wA0 = wantA ? q.p.t.apply(C.bbB) : Box{}, wB0 = wantB ? q.p.t.apply(C.bbA) : Box{};
            std::vector<uint8_t> hit((size_t)n, 0);
            bool all_individual = (q.sep == 0);
            auto mark = [&](const Box& w0, const Box& src) {   // elements whose window (w0 + off) overlaps src
                int64_t k0, k1, r0, r1;
                if (q.sep == 1) {
                    if (!range1d(w0.x1, w0.x2, q.p.ux, src.x1, src.x2, 0, q.p.cols - 1, k0, k1)) return;
                    if (!range1d(w0.y1, w0.y2, q.p.vy, src.y1, src.y2, 0, q.p.rows - 1, r0, r1)) return;
                } else {
                    if (!range1d(w0.y1, w0.y2, q.p.uy, src.y1, src.y2, 0, q.p.cols - 1, k0, k1)) return;
                    if (!range1d(w0.x1, w0.x2, q.p.vx, src.x1, src.x2, 0, q.p.rows - 1, r0, r1)) return;
                }
                for (int64_t r = r0; r <= r1; ++r) for (int64_t k = k0; k <= k1; ++k) hit[(size_t)(r * q.p.cols + k)] = 1;
            };
            // intra-array neighbour offsets D (lattice translates of own geometry entering own window)
            std::vector<std::pair<int64_t, int64_t>> D;
            if (!all_individual) {
                auto hull_w = [&](const Box& w0) { Box h = w0; int64_t ks[2] = { 0, q.p.cols - 1 }, rs[2] = { 0, q.p.rows - 1 };
                    for (int64_t k : ks) for (int64_t r : rs) { int64_t dx, dy; q.off(k, r, dx, dy); h = hull(h, Box{ w0.x1 + dx, w0.y1 + dy, w0.x2 + dx, w0.y2 + dy }); }
                    return h; };
                for (int L = 0; L < 2 && !all_individual; ++L) {
                    bool A = (L == 0);
                    if (A ? !wantA : !wantB) continue;
                    const Box& w0 = A ? wA0 : wB0;
                    Box wt = hull_w(w0);
                    // external sources: local boxes, context boxes, other placements' totals
                    const auto& Lb = A ? I.A : I.B;
                    (A ? I.ixA : I.ixB).query(wt, [&](uint32_t i) { mark(w0, Lb[i]); });
                    for (auto& b : (A ? cA : cB)) if (ovl(b, wt)) mark(w0, b);
                    (A ? I.ipA : I.ipB).query(wt, [&](uint32_t j) { if ((int)j != qi) mark(w0, (A ? I.plA : I.plB)[j]); });
                    // neighbour offsets: element (dk,dr) geometry e0X + off(dk,dr) overlapping w0
                    const Box& e0 = A ? q.e0A : q.e0B;
                    if (!(A ? q.hasA : q.hasB)) continue;
                    int64_t k0, k1, r0, r1; bool okk, okr;
                    if (q.sep == 1) {
                        okk = range1d(e0.x1, e0.x2, q.p.ux, w0.x1, w0.x2, -(q.p.cols - 1), q.p.cols - 1, k0, k1);
                        okr = range1d(e0.y1, e0.y2, q.p.vy, w0.y1, w0.y2, -(q.p.rows - 1), q.p.rows - 1, r0, r1);
                    } else {
                        okk = range1d(e0.y1, e0.y2, q.p.uy, w0.y1, w0.y2, -(q.p.cols - 1), q.p.cols - 1, k0, k1);
                        okr = range1d(e0.x1, e0.x2, q.p.vx, w0.x1, w0.x2, -(q.p.rows - 1), q.p.rows - 1, r0, r1);
                    }
                    if (!okk || !okr) continue;
                    if ((k1 - k0 + 1) * (r1 - r0 + 1) > 64) { all_individual = true; break; }
                    for (int64_t dr = r0; dr <= r1; ++dr) for (int64_t dk = k0; dk <= k1; ++dk)
                        if (dk || dr) D.push_back({ dk, dr });
                }
                std::sort(D.begin(), D.end()); D.erase(std::unique(D.begin(), D.end()), D.end());
                if (D.size() > 63) all_individual = true;
            }
            if (all_individual && n > o.max_individual) { R.error = "array too large for individual context evaluation"; return; }
            P.ejob.assign((size_t)n, -1);
            std::unordered_map<uint64_t, int64_t> cls;
            for (int64_t r = 0; r < q.p.rows; ++r) for (int64_t k = 0; k < q.p.cols; ++k) {
                size_t idx = (size_t)(r * q.p.cols + k);
                if (all_individual || hit[idx]) { P.ejob[idx] = (int64_t)jobs.size(); jobs.push_back({ qi, k, r }); R.st.elements_individual++; continue; }
                uint64_t mask = 0;
                for (size_t j = 0; j < D.size(); ++j) {
                    int64_t kk = k + D[j].first, rr = r + D[j].second;
                    if (kk >= 0 && kk < q.p.cols && rr >= 0 && rr < q.p.rows) mask |= (1ull << j);
                }
                auto f = cls.find(mask);
                if (f == cls.end()) { f = cls.emplace(mask, (int64_t)jobs.size()).first; jobs.push_back({ qi, k, r }); R.st.elements_individual++; }
                else R.st.elements_by_orbit++;
                P.ejob[idx] = f->second;
            }
        }
        // (2) contexts in parallel
        auto t1 = std::chrono::steady_clock::now();
        R.st.t_plan += std::chrono::duration<double>(t1 - t0).count();
        for (auto& q : I.pl) prepare_own(q.child);
        std::vector<std::vector<Box>> jA(jobs.size()), jB(jobs.size()), jP;
        parallel_for(jobs.size(), [&](size_t j) { element_ctx(c, cA, cB, jobs[j].qi, jobs[j].k, jobs[j].r, jA[j], jB[j]); });
        // H3/H4 emission choice for AND (monotone): R(child, ctx) = R(child, 0) u Delta, Delta = ctx n own.
        // Specialise (shared variant cell) or patch (Delta boxes local to this cell), by the cost J:
        //   patch:      m * |Delta| * w_boxes                     (m = uses of this exact context here)
        //   specialise: w_cells + (|R(child,0)| + |Delta|) * w_boxes, or 0 if the variant already exists
        const bool patch = (o.op == OP_AND && o.and_patch);
        if (patch) {
            std::vector<int> uses(jobs.size(), 0);
            for (auto& P : plans) for (auto j : P.ejob) uses[(size_t)j]++;
            std::unordered_map<uint64_t, int64_t> mult;
            std::vector<uint64_t> key(jobs.size(), 0);
            for (size_t j = 0; j < jobs.size(); ++j) {
                if (jA[j].empty() && jB[j].empty()) continue;
                key[j] = ctx_key(I.pl[jobs[j].qi].child, jA[j], jB[j]);
                mult[key[j]] += uses[j];
            }
            std::vector<size_t> sel;
            for (size_t j = 0; j < jobs.size(); ++j) {
                if (uses[j] != 1 || (jA[j].empty() && jB[j].empty())) continue;
                const int ch = I.pl[jobs[j].qi].child;
                if (find_variant(ch, key[j], jA[j], jB[j]) >= 0) continue;          // reuse is free
                int v0 = variant(ch, {}, {});
                if (!R.error.empty()) return;
                double d = (double)(jA[j].size() + jB[j].size());
                double base = (double)(R.vars[v0].out.size() + R.vars[v0].inst.size());
                double cost_patch = (double)mult[key[j]] * d * o.w_boxes;
                double cost_spec = o.w_cells + (base + d) * o.w_boxes;
                if (cost_patch < cost_spec) sel.push_back(j);
            }
            jP.resize(jobs.size());
            parallel_for(sel.size(), [&](size_t i) {
                size_t j = sel[i];
                const int ch = I.pl[jobs[j].qi].child;
                std::vector<Box> d;
                for (int L = 0; L < 2; ++L) {
                    std::vector<Box>& cx = L == 0 ? jB[j] : jA[j];    // L0: foreign B on own A
                    if (cx.empty()) continue;
                    if (own_flat(ch, L == 0)) d.insert(d.end(), cx.begin(), cx.end());   // already n own
                    else {
                        Box bb; bbox_of(cx, bb); std::vector<Box> og; gather(ch, L == 0, bb, og);
                        auto x = region_op(cx, og, OP_AND); d.insert(d.end(), x.begin(), x.end());
                    }
                    cx.clear();
                }
                Xf t = I.pl[jobs[j].qi].te(jobs[j].k, jobs[j].r);
                for (auto& b : d) b = t.apply(b);
                jP[j] = std::move(d);
            });
        }
        auto t2 = std::chrono::steady_clock::now();
        R.st.t_ctx += std::chrono::duration<double>(t2 - t1).count();
        // (3) resolve
        std::vector<int> jv(jobs.size(), -1), fresh_leaf, fresh_node;
        for (size_t j = 0; j < jobs.size(); ++j) {
            bool made;
            int child = I.pl[jobs[j].qi].child;
            jv[j] = lookup_or_make(child, std::move(jA[j]), std::move(jB[j]), made);
            std::vector<Box>().swap(jA[j]); std::vector<Box>().swap(jB[j]);
            if (made) (ci[child].pl.empty() ? fresh_leaf : fresh_node).push_back(jv[j]);
        }
        // new leaf variants are independent: evaluate in parallel; inner nodes recurse in order
        auto t3 = std::chrono::steady_clock::now();
        for (int lv : fresh_leaf) R.vars[lv].state = 1;
        parallel_for(fresh_leaf.size(), [&](size_t j) { local_out(fresh_leaf[j]); });
        auto t4 = std::chrono::steady_clock::now();
        R.st.t_leaf += std::chrono::duration<double>(t4 - t3).count();
        R.st.t_resolve += std::chrono::duration<double>(t3 - t2).count();
        for (int nv : fresh_node) { ensure(nv); if (!R.error.empty()) return; }
        for (int x : jv) ensure(x);
        if (patch) for (auto& d : jP) if (!d.empty()) {
            R.st.patches++; R.st.patch_boxes += d.size();
            R.vars[v].out.insert(R.vars[v].out.end(), d.begin(), d.end());
        }
        std::vector<OutInst> insts;
        for (int qi = 0; qi < (int)I.pl.size(); ++qi) {
            const PInfo& q = I.pl[qi]; const PPlan& P = plans[qi];
            if (q.n() == 1) { int cv = jv[(size_t)P.ejob[0]]; if (R.vars[cv].nonempty) insts.push_back(OutInst{ cv, q.p.t, 1, 1, 0, 0, 0, 0 }); continue; }
            std::vector<int> ev(P.ejob.size());
            for (size_t i = 0; i < ev.size(); ++i) ev[i] = jv[(size_t)P.ejob[i]];
            emit_array(q, ev, insts);
        }
        R.vars[v].inst = std::move(insts);
        R.vars[v].nonempty = !R.vars[v].out.empty() || !R.vars[v].inst.empty();
    }

    // element -> variant map to compact instances: whole array, else row runs merged across rows
    void emit_array(const PInfo& q, const std::vector<int>& ev, std::vector<OutInst>& insts) {
        const int64_t C = q.p.cols, Rr = q.p.rows;
        bool same = true; for (auto x : ev) if (x != ev[0]) { same = false; break; }
        if (same) {
            if (R.vars[ev[0]].nonempty) insts.push_back(OutInst{ ev[0], q.p.t, C, Rr, q.p.ux, q.p.uy, q.p.vx, q.p.vy });
            return;
        }
        struct Run { int64_t k0, len; int var; bool operator<(const Run& o) const { return k0 != o.k0 ? k0 < o.k0 : len != o.len ? len < o.len : var < o.var; } };
        std::map<Run, int64_t> open;   // run -> first row
        auto close = [&](const Run& u, int64_t r0, int64_t r1) {
            if (!R.vars[u.var].nonempty) return;
            int64_t dx, dy; q.off(u.k0, r0, dx, dy);
            insts.push_back(OutInst{ u.var, q.p.t.translated(dx, dy), u.len, r1 - r0, q.p.ux, q.p.uy, q.p.vx, q.p.vy });
        };
        for (int64_t r = 0; r <= Rr; ++r) {
            std::set<Run> rowruns;
            if (r < Rr) for (int64_t k = 0; k < C;) {
                int var = ev[(size_t)(r * C + k)]; int64_t k1 = k;
                while (k1 < C && ev[(size_t)(r * C + k1)] == var) ++k1;
                rowruns.insert(Run{ k, k1 - k, var }); k = k1;
            }
            for (auto it = open.begin(); it != open.end();) {
                if (!rowruns.count(it->first)) { close(it->first, it->second, r); it = open.erase(it); }
                else ++it;
            }
            for (auto& u : rowruns) if (!open.count(u)) open[u] = r;
        }
    }
};

}  // namespace

Result hier_bool(const Dag& g, const Options& o) {
    Result R;
    Options oo = o;
    if (const char* lm = std::getenv("HIERBOOL_LOW_MEM")) oo.low_memory = (*lm == '1' || *lm == 't' || *lm == 'T');
    // no copy of the DAG (it holds every local box): only the root list may need computing
    const std::vector<int> roots = g.roots.empty() ? roots_of(g) : g.roots;
    auto t0 = std::chrono::steady_clock::now();
    Engine E(g, oo, R);
    tls = LStats();
    if (!E.build()) return R;
    E.set_roles();
    // flat instance count (saturating in long double)
    {
        std::vector<long double> cnt(g.cells.size(), 0);
        for (int r : roots) cnt[r] += 1;
        for (auto it = E.topo.rbegin(); it != E.topo.rend(); ++it)
            for (auto& p : g.cells[*it].pl) if (p.child >= 0) cnt[p.child] += cnt[*it] * (long double)std::max<int64_t>(1, p.cols) * (long double)std::max<int64_t>(1, p.rows);
        for (auto x : cnt) R.st.flat_instances += x;
    }
    auto t1 = std::chrono::steady_clock::now();
    for (int r : roots) {
        int v = E.variant(r, {}, {});
        if (!R.error.empty()) return R;
        R.root_vars.push_back(v);
    }
    auto t2 = std::chrono::steady_clock::now();
    flush_tls(R.st, E.mu);
    R.st.t_build = std::chrono::duration<double>(t1 - t0).count();
    R.st.t_eval = std::chrono::duration<double>(t2 - t1).count();
    return R;
}

// ============================================================================ emission (H4)
void finalize_output(const Dag& g, Result& R, const Options& o) {
    auto t0 = std::chrono::steady_clock::now();
    // reference counts over reachable nonempty variants
    std::vector<char> seen(R.vars.size(), 0);
    std::vector<int> stack;
    for (int v : R.root_vars) if (R.vars[v].nonempty && !seen[v]) { seen[v] = 1; stack.push_back(v); }
    while (!stack.empty()) {
        int v = stack.back(); stack.pop_back();
        for (auto& in : R.vars[v].inst) { R.vars[in.var].refs += (int)1; if (!seen[in.var]) { seen[in.var] = 1; stack.push_back(in.var); } }
    }
    for (int v : R.root_vars) R.vars[v].refs += 1000000;   // roots are never inlined
    auto inlinable = [&](const OutInst& in) {
        const Variant& c = R.vars[in.var];
        return o.inline_singletons && !c.ctx_empty && c.refs == 1 && in.cols * in.rows == 1 && !o.preserve.count(g.cells[c.cell].name);
    };
    // splice once-used specialised variants into their parent (post-order)
    std::vector<char> done(R.vars.size(), 0);
    std::function<void(int)> expand = [&](int v) {
        if (done[v]) { return; }
        done[v] = 1;
        std::vector<OutInst> keep; std::vector<Box> add;
        for (auto& in : R.vars[v].inst) {
            if (!inlinable(in)) { expand(in.var); keep.push_back(in); continue; }
            expand(in.var);
            Variant& c = R.vars[in.var]; c.inlined = true; R.st.inlined++;
            for (auto& b : c.out) add.push_back(in.t.apply(b));
            for (auto& ci : c.inst) {
                OutInst n = ci; n.t = in.t.compose(ci.t);
                int64_t ux, uy, vx, vy, zx, zy; in.t.apply(0, 0, zx, zy);
                in.t.apply(ci.ux, ci.uy, ux, uy); in.t.apply(ci.vx, ci.vy, vx, vy);
                n.ux = ux - zx; n.uy = uy - zy; n.vx = vx - zx; n.vy = vy - zy;
                keep.push_back(n);
            }
        }
        if (!add.empty()) { auto& out = R.vars[v].out; out.insert(out.end(), add.begin(), add.end()); out = region_merge(out); }
        R.vars[v].inst.swap(keep);
    };
    for (int v : R.root_vars) if (R.vars[v].nonempty) expand(v);
    // names and counts over the final reachable set
    std::map<int, int> nvar;   // cell -> specialised count
    std::vector<char> live(R.vars.size(), 0);
    for (int v : R.root_vars) if (R.vars[v].nonempty) { live[v] = 1; stack.push_back(v); }
    while (!stack.empty()) {
        int v = stack.back(); stack.pop_back();
        for (auto& in : R.vars[v].inst) if (!live[in.var]) { live[in.var] = 1; stack.push_back(in.var); }
    }
    std::vector<long double> fb(R.vars.size(), -1);
    std::function<long double(int)> flatboxes = [&](int v) -> long double {
        if (fb[v] >= 0) return fb[v];
        long double s = (long double)R.vars[v].out.size();
        for (auto& in : R.vars[v].inst) s += (long double)in.cols * (long double)in.rows * flatboxes(in.var);
        return fb[v] = s;
    };
    R.st.out_cells = R.st.out_instances = R.st.out_boxes = 0;
    for (size_t v = 0; v < R.vars.size(); ++v) {
        if (!live[v]) continue;
        Variant& x = R.vars[v];
        const std::string& base = g.cells[x.cell].name;
        if (x.ctx_empty) x.name = base; else x.name = base + "$H" + std::to_string(++nvar[x.cell]);
        R.st.out_cells++; R.st.out_instances += x.inst.size(); R.st.out_boxes += x.out.size();
    }
    R.st.out_flat_boxes = 0;
    for (int v : R.root_vars) if (R.vars[v].nonempty) R.st.out_flat_boxes += flatboxes(v);
    R.st.cost_J = o.w_cpu * (double)R.st.box_ops + o.w_cells * (double)R.st.out_cells + o.w_inst * (double)R.st.out_instances + o.w_boxes * (double)R.st.out_boxes;
    R.st.t_emit = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// ============================================================================ flatten (reference)
static void flat_rec(const Dag& g, int c, bool A, const Xf& t, std::vector<Box>& out, size_t budget, bool& ov) {
    if (ov) return;
    const Cell& cell = g.cells[c];
    for (auto& b : (A ? cell.a : cell.b)) { if (!okb(b)) continue; out.push_back(t.apply(b)); }
    if (out.size() > budget) { ov = true; return; }
    for (auto& p : cell.pl) {
        if (p.child < 0) continue;
        for (int64_t r = 0; r < std::max<int64_t>(1, p.rows); ++r) for (int64_t k = 0; k < std::max<int64_t>(1, p.cols); ++k)
            flat_rec(g, p.child, A, t.compose(p.t.translated(k * p.ux + r * p.vx, k * p.uy + r * p.vy)), out, budget, ov);
        if (ov) return;
    }
}
std::vector<Box> flatten_dag(const Dag& g, int root, bool A, size_t budget, bool& ov) {
    std::vector<Box> out; ov = false; flat_rec(g, root, A, Xf(), out, budget, ov); if (ov) out.clear(); return out;
}
static void flat_res(const Result& R, int v, const Xf& t, std::vector<Box>& out, size_t budget, bool& ov) {
    if (ov) return;
    for (auto& b : R.vars[v].out) out.push_back(t.apply(b));
    if (out.size() > budget) { ov = true; return; }
    for (auto& in : R.vars[v].inst)
        for (int64_t r = 0; r < in.rows; ++r) for (int64_t k = 0; k < in.cols; ++k)
            flat_res(R, in.var, t.compose(in.t.translated(k * in.ux + r * in.vx, k * in.uy + r * in.vy)), out, budget, ov);
}
std::vector<Box> flatten_result(const Result& R, int v, size_t budget, bool& ov) {
    std::vector<Box> out; ov = false; flat_res(R, v, Xf(), out, budget, ov); if (ov) out.clear(); return out;
}

// ============================================================================ reports
static std::string fmtld(long double x) { char b[64]; snprintf(b, sizeof b, "%.0Lf", x); return b; }
std::string stats_json(const Dag& g, const Result& R, const Options& o) {
    const Stats& s = R.st; std::ostringstream j;
    static const char* ops[] = { "AND", "OR", "NOT", "XOR" };
    j << "{\n  \"op\": \"" << ops[o.op & 3] << "\",\n";
    j << "  \"input\": {\"cells\": " << s.cells << ", \"placements\": " << s.placements << ", \"array_placements\": " << s.array_placements
      << ", \"flat_instances\": " << fmtld(s.flat_instances) << ", \"lifted_cells_A\": " << s.lifted_a << ", \"lifted_cells_B\": " << s.lifted_b
      << ", \"pruned_placements\": " << s.pruned_placements << "},\n";
    j << "  \"eval\": {\"variants\": " << s.variants << ", \"variants_with_context\": " << s.variants_ctx
      << ", \"elements_individual\": " << s.elements_individual << ", \"elements_by_orbit\": " << s.elements_by_orbit
      << ", \"gathers\": " << s.gathers << ", \"gather_boxes\": " << s.gather_boxes << ", \"box_ops\": " << s.box_ops
      << ", \"reuse_factor\": " << (s.variants ? (double)(s.flat_instances / (long double)s.variants) : 0.0) << "},\n";
    j << "  \"output\": {\"cells\": " << s.out_cells << ", \"instances\": " << s.out_instances << ", \"boxes\": " << s.out_boxes
      << ", \"flat_equivalent_boxes\": " << fmtld(s.out_flat_boxes) << ", \"inlined_variants\": " << s.inlined << "},\n";
    j << "  \"cost\": {\"J\": " << s.cost_J << ", \"w_cpu\": " << o.w_cpu << ", \"w_cells\": " << o.w_cells << ", \"w_inst\": " << o.w_inst << ", \"w_boxes\": " << o.w_boxes << "},\n";
    j << "  \"time_s\": {\"build\": " << s.t_build << ", \"eval\": " << s.t_eval << ", \"emit\": " << s.t_emit << "},\n";
    // plan record: specialised variants per cell (deterministic order)
    std::map<std::string, std::pair<int, size_t>> spec;
    for (auto& v : R.vars) if (!v.ctx_empty && !v.name.empty()) { auto& e = spec[g.cells[v.cell].name]; e.first++; e.second += v.ctx_boxes; }
    j << "  \"specialised\": [";
    bool first = true;
    for (auto& kv : spec) { j << (first ? "" : ",") << "\n    {\"cell\": \"" << kv.first << "\", \"variants\": " << kv.second.first << ", \"context_boxes\": " << kv.second.second << "}"; first = false; }
    j << (first ? "" : "\n  ") << "],\n  \"error\": \"" << R.error << "\"\n}\n";
    return j.str();
}

// H5: deterministic cluster partition of the variant evaluations.  A task is one emitted variant
// (cell, context signature); its weight is the boxes it produces plus its own operand boxes; its
// dependencies are the variants it instantiates.  Tasks are taken heaviest first (ties: cell name,
// context key -- never pointer or thread order) and each goes to the least-loaded shard, preferring
// the shard that already holds most of its children (locality: the child result need not move).
// Only the plan is produced here; cluster/mp executes per-shard task lists.
std::string shard_plan(const Dag& g, const Result& R, int nshards) {
    if (nshards < 1) nshards = 1;
    std::vector<int> tasks;
    for (size_t i = 0; i < R.vars.size(); ++i) if (!R.vars[i].inlined && R.vars[i].nonempty && R.vars[i].state == 2) tasks.push_back((int)i);
    auto weight = [&](int v) { const Variant& x = R.vars[v]; const Cell& c = g.cells[x.cell];
        return (double)(x.out.size() + c.a.size() + c.b.size() + x.ctx_boxes) + 1.0 + 0.1 * x.inst.size(); };
    std::sort(tasks.begin(), tasks.end(), [&](int a, int b) {
        double wa = weight(a), wb = weight(b); if (wa != wb) return wa > wb;
        const std::string &na = g.cells[R.vars[a].cell].name, &nb = g.cells[R.vars[b].cell].name;
        if (na != nb) return na < nb; return R.vars[a].key < R.vars[b].key; });
    std::vector<int> shard(R.vars.size(), -1);
    std::vector<double> load(nshards, 0.0);
    double total = 0; for (int t : tasks) total += weight(t);
    const double cap = total / nshards * 1.10 + 1.0;
    for (int t : tasks) {
        std::vector<double> aff(nshards, 0.0);
        for (auto& oi : R.vars[t].inst) if (oi.var >= 0 && shard[oi.var] >= 0) aff[shard[oi.var]] += weight(oi.var);
        int best = 0;
        for (int k = 1; k < nshards; ++k) {
            bool okk = load[k] + weight(t) <= cap, okb = load[best] + weight(t) <= cap;
            if (okk != okb) { if (okk) best = k; continue; }
            if (aff[k] != aff[best]) { if (aff[k] > aff[best]) best = k; continue; }
            if (load[k] < load[best]) best = k;
        }
        shard[t] = best; load[best] += weight(t);
    }
    size_t cross = 0, edges = 0;
    for (int t : tasks) for (auto& oi : R.vars[t].inst) if (oi.var >= 0 && shard[oi.var] >= 0) { ++edges; cross += shard[oi.var] != shard[t]; }
    std::ostringstream j;
    double mx = 0; for (double l : load) mx = std::max(mx, l);
    j << "{\n  \"shards\": " << nshards << ", \"tasks\": " << tasks.size() << ", \"total_weight\": " << total
      << ", \"max_shard_weight\": " << mx << ", \"imbalance\": " << (total > 0 ? mx * nshards / total : 1.0)
      << ", \"dep_edges\": " << edges << ", \"cross_shard_edges\": " << cross << ",\n  \"assignment\": [";
    for (int k = 0; k < nshards; ++k) {
        j << (k ? "," : "") << "\n    {\"shard\": " << k << ", \"weight\": " << load[k] << ", \"tasks\": [";
        bool first = true;
        for (int t : tasks) if (shard[t] == k) {
            j << (first ? "" : ", ") << "{\"var\": " << t << ", \"cell\": \"" << g.cells[R.vars[t].cell].name << "\", \"ctx\": \""
              << std::hex << R.vars[t].key << std::dec << "\", \"deps\": [";
            bool f2 = true; std::set<int> ds; for (auto& oi : R.vars[t].inst) if (oi.var >= 0 && shard[oi.var] >= 0) ds.insert(oi.var);
            for (int d : ds) { j << (f2 ? "" : ",") << d; f2 = false; }
            j << "]}"; first = false;
        }
        j << "]}";
    }
    j << "\n  ]\n}\n";
    return j.str();
}

std::string dag_report(const Dag& g) {
    const std::vector<int> roots = g.roots.empty() ? roots_of(g) : g.roots;
    std::ostringstream r;
    size_t pl = 0, arr = 0, mag = 0; std::map<int, size_t> orient;
    long double arr_elems = 0;
    for (auto& c : g.cells) for (auto& p : c.pl) {
        ++pl; if (p.cols * p.rows > 1) { ++arr; arr_elems += (long double)p.cols * p.rows; }
        mag += (p.t.m != 1); orient[p.t.orient()]++;
    }
    // depth + flat instance counts
    std::vector<int> depth(g.cells.size(), -1);
    std::function<int(int)> dep = [&](int c) -> int { if (depth[c] >= 0) return depth[c]; depth[c] = 0; int d = 0;
        for (auto& p : g.cells[c].pl) { if (p.child >= 0) d = std::max(d, 1 + dep(p.child)); }
        return depth[c] = d; };
    int maxd = 0; for (int rt : roots) maxd = std::max(maxd, dep(rt));
    r << "HIERDAG cells=" << g.cells.size() << " roots=" << roots.size() << " placements=" << pl << " arrays=" << arr
      << " array_elements=" << fmtld(arr_elems) << " magnified=" << mag << " depth=" << maxd << "\n";
    static const char* on[] = { "R0", "R90", "R180", "R270", "MX", "MXR90", "MXR180", "MXR270" };
    r << "HIERDAG transform_classes:"; for (auto& kv : orient) r << " " << on[kv.first & 7] << "=" << kv.second; r << "\n";
    for (int rt : roots) r << "HIERDAG root " << g.cells[rt].name << "\n";
    // per-cell top 20 by local A+B boxes
    std::vector<size_t> idx(g.cells.size()); for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return g.cells[a].a.size() + g.cells[a].b.size() > g.cells[b].a.size() + g.cells[b].b.size(); });
    for (size_t i = 0; i < std::min<size_t>(20, idx.size()); ++i) {
        const Cell& c = g.cells[idx[i]];
        auto A = region_merge(c.a), B = region_merge(c.b); Box ba{}, bb{}; bool ha = bbox_of(A, ba), hbb = bbox_of(B, bb);
        r << "HIERDAG cell " << c.name << " boxesA=" << c.a.size() << " boxesB=" << c.b.size() << " areaA=" << fmtld(region_area(A))
          << " areaB=" << fmtld(region_area(B)) << " placements=" << c.pl.size();
        if (ha) r << " bboxA=(" << ba.x1 << "," << ba.y1 << "," << ba.x2 << "," << ba.y2 << ")";
        if (hbb) r << " bboxB=(" << bb.x1 << "," << bb.y1 << "," << bb.x2 << "," << bb.y2 << ")";
        r << "\n";
    }
    return r.str();
}

}  // namespace hb
