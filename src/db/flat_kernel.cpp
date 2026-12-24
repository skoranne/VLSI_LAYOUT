// flat_kernel.cpp -- see flat_kernel.hpp.  Every loop over a layer runs in threads, and no result
// depends on their number: parts are cut by content and joined in order.
#include "flat_kernel.hpp"
#include "region_split.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace hb {
namespace flat {
using namespace detail;

namespace {
template <class T> std::atomic<T>& as_atomic(T& x) { static_assert(sizeof(std::atomic<T>) == sizeof(T), "layout"); return reinterpret_cast<std::atomic<T>&>(x); }
template <class T> void par_fill(Raw<T>& v, size_t n, T x) { v.resize(n); par_for((n + 65535) >> 16, true, 1, [&](size_t k) { std::fill(v.begin() + (long)(k << 16), v.begin() + (long)std::min(n, (k + 1) << 16), x); }); }
// f(i0, i1) on pieces of [0, n)
template <class Fn> void blocks(size_t n, size_t g, Fn&& f) { par_for((n + g - 1) / g, true, 1, [&](size_t k) { f(k * g, std::min(n, (k + 1) * g)); }); }
// v[i] = sum of v[0 .. i)
template <class T> T prefix(Raw<T>& v) {
    const size_t n = v.size(), G = 1u << 16, k = (n + G - 1) / G; std::vector<T> s(k + 1, 0);
    par_for(k, true, 1, [&](size_t b) { T t = 0; for (size_t i = b * G; i < std::min(n, (b + 1) * G); ++i) t += v[i]; s[b + 1] = t; });
    for (size_t b = 0; b < k; ++b) s[b + 1] += s[b];
    par_for(k, true, 1, [&](size_t b) { T t = s[b]; for (size_t i = b * G; i < std::min(n, (b + 1) * G); ++i) { const T x = v[i]; v[i] = t; t += x; } });
    return s[k];
}
// the parts one after the other
Boxes join(std::vector<std::vector<B32>>& p) {
    std::vector<size_t> o(p.size() + 1, 0); for (size_t k = 0; k < p.size(); ++k) o[k + 1] = o[k] + p[k].size();
    Boxes r; r.resize(o.back());
    par_for(p.size(), true, 1, [&](size_t k) { if (!p[k].empty()) std::memcpy(r.data() + o[k], p[k].data(), p[k].size() * sizeof(B32)); std::vector<B32>().swap(p[k]); });
    return r;
}
B32 to32(const Box& b) { return B32{ (int32_t)b.x1, (int32_t)b.y1, (int32_t)b.x2, (int32_t)b.y2 }; }
B32 hull_of(const Boxes& v) {
    if (v.empty()) return B32{ 0, 0, 0, 0 };
    const size_t G = 1u << 16; std::vector<B32> h((v.size() + G - 1) / G);
    auto add = [](B32& a, const B32& b) { a.x1 = std::min(a.x1, b.x1); a.y1 = std::min(a.y1, b.y1); a.x2 = std::max(a.x2, b.x2); a.y2 = std::max(a.y2, b.y2); };
    blocks(v.size(), G, [&](size_t i, size_t e) { B32 x = v[i]; const size_t k = i / G; for (; i < e; ++i) add(x, v[i]); h[k] = x; });
    for (size_t k = 1; k < h.size(); ++k) add(h[0], h[k]);
    return h[0];
}

// union-find for concurrent unions: a root only ever points to a smaller index, so the root of a
// finished set is its least member, whatever the order of the unions was
struct Sets {
    Raw<uint32_t> p;
    explicit Sets(size_t n) { p.resize(n); blocks(n, 1u << 16, [&](size_t i, size_t e) { for (; i < e; ++i) p[i] = (uint32_t)i; }); }
    std::atomic<uint32_t>& at(uint32_t i) { return as_atomic(p[i]); }
    uint32_t find(uint32_t x) {
        for (;;) {
            uint32_t q = at(x).load(std::memory_order_relaxed); if (q == x) return x;
            const uint32_t r = at(q).load(std::memory_order_relaxed);
            if (r != q) at(x).compare_exchange_weak(q, r, std::memory_order_relaxed);
            x = r;
        }
    }
    void unite(uint32_t a, uint32_t b) {
        for (;;) {
            a = find(a); b = find(b); if (a == b) return;
            if (a < b) std::swap(a, b);
            uint32_t e = a; if (at(a).compare_exchange_strong(e, b, std::memory_order_relaxed)) return;
        }
    }
};

// closed boxes that share more than a point: one polygon
inline bool joined(const B32& a, const B32& b) {
    const int64_t dx = (int64_t)std::min(a.x2, b.x2) - std::max(a.x1, b.x1), dy = (int64_t)std::min(a.y2, b.y2) - std::max(a.y1, b.y1);
    return dx >= 0 && dy >= 0 && (dx > 0 || dy > 0);
}

// f(i, box i) once for every box of the layer that meets the closed window
template <class F> inline void query(const Boxes& v, const Grid& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2, F&& f) {
    if (g.nx == 0 || x2 < g.ox || y2 < g.oy) return;
    const int64_t i0 = std::max<int64_t>(0, x1 - g.ox) >> g.sh, i1 = std::min(g.nx - 1, (x2 - g.ox) >> g.sh);
    const int64_t j0 = std::max<int64_t>(0, y1 - g.oy) >> g.sh, j1 = std::min(g.ny - 1, (y2 - g.oy) >> g.sh);
    for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) {
        const size_t c = (size_t)(j * g.nx + i);
        for (uint64_t k = g.off[c]; k < g.off[c + 1]; ++k) {
            const uint32_t q = g.idx[k]; const B32& b = v[q];
            if (b.x1 > x2 || b.x2 < x1 || b.y1 > y2 || b.y2 < y1) continue;
            // listed in several cells: taken in the first one it shares with the window
            if (std::max(i0, (b.x1 - g.ox) >> g.sh) != i || std::max(j0, (b.y1 - g.oy) >> g.sh) != j) continue;
            f(q, b);
        }
    }
}

// a minus the boxes c[0 .. n) (each overlaps a), cut into maximal rows
void subtract(const B32& a, const B32* c, size_t n, std::vector<B32>& out) {
    if (n == 0) { out.push_back(a); return; }
    if (n == 1) {
        const B32 b{ std::max(a.x1, c->x1), std::max(a.y1, c->y1), std::min(a.x2, c->x2), std::min(a.y2, c->y2) };
        if (a.y1 < b.y1) out.push_back(B32{ a.x1, a.y1, a.x2, b.y1 });
        if (a.x1 < b.x1) out.push_back(B32{ a.x1, b.y1, b.x1, b.y2 });
        if (b.x2 < a.x2) out.push_back(B32{ b.x2, b.y1, a.x2, b.y2 });
        if (b.y2 < a.y2) out.push_back(B32{ a.x1, b.y2, a.x2, a.y2 });
        return;
    }
    static thread_local std::vector<int32_t> ys; static thread_local std::vector<B32> s; static thread_local std::vector<uint32_t> act;
    struct Strip { int32_t x1, x2, y1; };
    static thread_local std::vector<Strip> cur, open;
    s.assign(c, c + n); std::sort(s.begin(), s.end(), [](const B32& p, const B32& q) { return p.y1 < q.y1; });
    ys.clear(); ys.push_back(a.y1); ys.push_back(a.y2);
    for (auto& b : s) { if (b.y1 > a.y1) ys.push_back(b.y1); if (b.y2 < a.y2) ys.push_back(b.y2); }
    std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    act.clear(); open.clear(); size_t nx = 0;
    for (size_t k = 0; k + 1 < ys.size(); ++k) {
        const int32_t y = ys[k];
        size_t m = 0; for (uint32_t i : act) if (s[i].y2 > y) act[m++] = i;
        act.resize(m);
        for (; nx < s.size() && s[nx].y1 <= y; ++nx) if (s[nx].y2 > y) act.push_back((uint32_t)nx);
        std::sort(act.begin(), act.end(), [&](uint32_t p, uint32_t q) { return s[p].x1 < s[q].x1; });
        cur.clear(); int32_t x = a.x1; size_t p = 0;
        // a strip goes on upwards while its ends stay the same: a strap over many holes would
        // otherwise be cut at every row of every hole
        auto strip = [&](int32_t x1, int32_t x2) {
            for (; p < open.size() && (open[p].x1 < x1 || (open[p].x1 == x1 && open[p].x2 != x2)); ++p) out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
            if (p < open.size() && open[p].x1 == x1) cur.push_back(open[p++]); else cur.push_back(Strip{ x1, x2, y });
        };
        for (uint32_t i : act) { if (s[i].x1 > x) strip(x, s[i].x1); x = std::max(x, s[i].x2); }
        if (x < a.x2) strip(x, a.x2);
        for (; p < open.size(); ++p) out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
        open.swap(cur);
    }
    for (auto& r : open) out.push_back(B32{ r.x1, r.y1, r.x2, a.y2 });
}
// A minus B: every box of A by itself (they are disjoint)
Boxes minus(const Boxes& A, const Boxes& B, const Grid& g) {
    const size_t G = 8192, n = A.size(); std::vector<std::vector<B32>> part((n + G - 1) / G);
    blocks(n, G, [&](size_t i, size_t e) {
        std::vector<B32>& o = part[i / G]; o.reserve((e - i) * 2); std::vector<B32> hit;
        for (; i < e; ++i) {
            const B32& a = A[i]; hit.clear();
            query(B, g, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { if (b.x1 < a.x2 && a.x1 < b.x2 && b.y1 < a.y2 && a.y1 < b.y2) hit.push_back(b); });
            subtract(a, hit.data(), hit.size(), o);
        }
    });
    return join(part);
}
Boxes minus(const FlatMerged& A, const FlatMerged& B) { return minus(A.box, B.box, B.grid); }
Boxes both(const FlatMerged& A, const FlatMerged& B) {
    if (A.box.size() > B.box.size()) return both(B, A);          // look up from the smaller side
    const size_t G = 8192, n = A.box.size(); std::vector<std::vector<B32>> part((n + G - 1) / G);
    blocks(n, G, [&](size_t i, size_t e) {
        std::vector<B32>& o = part[i / G]; o.reserve((e - i) * 2);
        for (; i < e; ++i) {
            const B32& a = A.box[i];
            query(B.box, B.grid, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) {
                const B32 c{ std::max(a.x1, b.x1), std::max(a.y1, b.y1), std::min(a.x2, b.x2), std::min(a.y2, b.y2) };
                if (c.x1 < c.x2 && c.y1 < c.y2) o.push_back(c);
            });
        }
    });
    return join(part);
}
Boxes concat(const Boxes& a, const Boxes& b) {
    Boxes r; r.resize(a.size() + b.size());
    blocks(a.size(), 1u << 16, [&](size_t i, size_t e) { std::memcpy(r.data() + i, a.data() + i, (e - i) * sizeof(B32)); });
    blocks(b.size(), 1u << 16, [&](size_t i, size_t e) { std::memcpy(r.data() + a.size() + i, b.data() + i, (e - i) * sizeof(B32)); });
    return r;
}
// the boxes of the polygons with keep(q)
template <class Keep> Boxes pick(const FlatMerged& A, Keep&& keep, uint64_t& npoly) {
    const size_t G = 8192, n = A.npoly(), nb = (n + G - 1) / G; std::atomic<uint64_t> np(0);
    Raw<uint8_t> k; k.resize(n); Raw<uint64_t> at; at.resize(nb);
    blocks(n, G, [&](size_t q, size_t e) {
        uint64_t c = 0, t = 0; const size_t b = q / G;
        for (; q < e; ++q) { k[q] = keep(q); if (k[q]) { ++c; t += A.off[q + 1] - A.off[q]; } }
        np += c; at[b] = t;
    });
    npoly = np;
    Boxes r; r.resize(prefix(at));
    blocks(n, G, [&](size_t q, size_t e) {
        B32* o = r.data() + at[q / G];
        while (q < e) {                                  // whole stretches of kept polygons
            if (!k[q]) { ++q; continue; }
            const uint32_t a = A.off[q]; while (q < e && k[q]) ++q;
            std::memcpy(o, A.box.data() + a, (A.off[q] - a) * sizeof(B32)); o += A.off[q] - a;
        }
    });
    return r;
}
inline uint64_t area(const B32& b) { return (uint64_t)((int64_t)b.x2 - b.x1) * (uint64_t)((int64_t)b.y2 - b.y1); }

// Runs along x (h) and along y (v), as every part of the layer found them.
struct RunPart { std::vector<B32> h, v; };
// Their union.  The runs of one direction do not overlap each other.  A small answer is made
// canonical; for millions of markers the sort that takes costs more than finding them, and only
// what the two directions have in common is removed.
Boxes runs_union(std::vector<RunPart>& part) {
    std::vector<std::vector<B32>> ph(part.size()), pv(part.size());
    for (size_t k = 0; k < part.size(); ++k) { ph[k].swap(part[k].h); pv[k].swap(part[k].v); }
    Boxes h = join(ph), v = join(pv);
    if (h.size() + v.size() > 100000) {
        if (h.empty()) return v;
        if (v.empty()) return h;
        Grid g; g.build(h, 4);
        return concat(h, minus(v, h, g));
    }
    std::vector<Box> u; u.reserve(h.size() + v.size());
    for (const Boxes* x : { &h, &v }) for (auto& b : *x) u.push_back(Box{ b.x1, b.y1, b.x2, b.y2 });
    u = region_merge(u);
    Boxes r; r.resize(u.size()); for (size_t i = 0; i < u.size(); ++i) r[i] = to32(u[i]);
    return r;
}
// The gaps shorter than d above a (dir 1) or to its right (dir 0), up to the next box of the layer.
// The boxes are disjoint, and maximal in x: right of a box is never another one, above it may be
// one that touches (no gap in those columns).  c: what lies there; columns [lo, hi) are taken from
// `at` on.
struct Col { int64_t lo, hi, at; };
void gaps(const B32& a, int dir, std::vector<Col>& c, std::vector<B32>& out) {
    static thread_local std::vector<int64_t> cut;
    if (c.empty()) return;
    const int64_t end = dir ? a.y2 : a.x2;
    auto put = [&](int64_t l, int64_t h, int64_t at) { if (at > end) out.push_back(to32(dir ? Box{ l, end, h, at } : Box{ end, l, at, h })); };
    if (c.size() == 1) { put(c[0].lo, c[0].hi, c[0].at); return; }
    cut.clear(); for (auto& x : c) { cut.push_back(x.lo); cut.push_back(x.hi); }
    std::sort(cut.begin(), cut.end()); cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
    // nearest first: each one takes the columns that are still free (nx: the next free column at or
    // after one).  A strap has thousands of neighbours, so not every column against every one.
    static thread_local std::vector<uint32_t> nx;
    std::sort(c.begin(), c.end(), [](const Col& p, const Col& q) { return p.at != q.at ? p.at < q.at : p.lo < q.lo; });
    nx.resize(cut.size()); for (size_t k = 0; k < nx.size(); ++k) nx[k] = (uint32_t)k;
    auto free_at = [&](uint32_t k) { while (nx[k] != k) { nx[k] = nx[nx[k]]; k = nx[k]; } return k; };
    for (auto& x : c) {
        const uint32_t e = (uint32_t)(std::lower_bound(cut.begin(), cut.end(), x.hi) - cut.begin());
        uint32_t k = free_at((uint32_t)(std::lower_bound(cut.begin(), cut.end(), x.lo) - cut.begin()));
        while (k < e) { uint32_t z = k; while (z < e && nx[z] == z) { nx[z] = z + 1; ++z; } put(cut[k], cut[z], x.at); k = free_at(z); }
    }
}
// Canonical boxes of b[0 .. n), appended to out.  A polygon has a handful of boxes most of the
// time: every row against every box, without the lists of the general scanline.
void merge_boxes(B32* b, size_t n, std::vector<B32>& out) {
    if (n == 1) { out.push_back(b[0]); return; }
    if (n > 24) {
        static thread_local std::vector<TBox> t; static thread_local std::vector<Box> r; t.clear(); r.clear();
        for (size_t i = 0; i < n; ++i) t.push_back(TBox{ b[i].x1, b[i].y1, b[i].x2, b[i].y2, 0 });
        sweep_merge(t.data(), t.data() + n, r);
        for (auto& x : r) out.push_back(to32(x));
        return;
    }
    struct Strip { int32_t x1, x2, y1; };
    int32_t ys[48]; Strip s1[24], s2[24], *open = s1, *cur = s2; size_t ny = 0, no = 0;
    std::sort(b, b + n, [](const B32& p, const B32& q) { return p.x1 < q.x1; });
    for (size_t i = 0; i < n; ++i) { ys[ny++] = b[i].y1; ys[ny++] = b[i].y2; }
    std::sort(ys, ys + ny); ny = (size_t)(std::unique(ys, ys + ny) - ys);
    for (size_t k = 0; k < ny; ++k) {
        const int32_t y = ys[k]; size_t nc = 0, p = 0;
        for (size_t i = 0; i < n; ++i) {
            if (b[i].y1 > y || b[i].y2 <= y) continue;
            if (nc && b[i].x1 <= cur[nc - 1].x2) cur[nc - 1].x2 = std::max(cur[nc - 1].x2, b[i].x2); else cur[nc++] = Strip{ b[i].x1, b[i].x2, y };
        }
        for (size_t i = 0; i < nc; ++i) {        // strips with the same ends go on, the others end here
            for (; p < no && (open[p].x1 < cur[i].x1 || (open[p].x1 == cur[i].x1 && open[p].x2 != cur[i].x2)); ++p) out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
            if (p < no && open[p].x1 == cur[i].x1) cur[i].y1 = open[p++].y1;
        }
        for (; p < no; ++p) out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
        std::swap(open, cur); no = nc;
    }
}
// The runs of ENCLOSURE that start at an edge of the inner box b.  oc, ic: the boxes of the outer
// and inner layer within d + 1 of b, cut there; b is one of ic.  Such a run goes from the edge
// outwards through the outer layer to the end of it, less than d away, and meets no inner box.
void margins(const Box& b, const std::vector<Box>& oc, const std::vector<Box>& ic, int64_t d, RunPart& out) {
    static thread_local std::vector<int64_t> cut;
    for (int side = 0; side < 4; ++side) {
        // u: distance from the edge outwards, t: along the edge
        struct S { int64_t u1, u2, t1, t2; };
        auto turn = [&](const Box& x) {
            switch (side) {
            case 0: return S{ x.x1 - b.x2, x.x2 - b.x2, x.y1, x.y2 };
            case 1: return S{ b.x1 - x.x2, b.x1 - x.x1, x.y1, x.y2 };
            case 2: return S{ x.y1 - b.y2, x.y2 - b.y2, x.x1, x.x2 };
            default: return S{ b.y1 - x.y2, b.y1 - x.y1, x.x1, x.x2 };
            } };
        const S e = turn(b);
        cut.clear(); cut.push_back(e.t1); cut.push_back(e.t2);
        for (const auto* l : { &oc, &ic }) for (auto& x : *l) { const S s = turn(x); if (s.u2 >= 0) { if (s.t1 > e.t1 && s.t1 < e.t2) cut.push_back(s.t1); if (s.t2 > e.t1 && s.t2 < e.t2) cut.push_back(s.t2); } }
        std::sort(cut.begin(), cut.end()); cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
        for (size_t k = 0; k + 1 < cut.size(); ++k) {
            const int64_t t = cut[k]; bool on = false, more = true; int64_t u = 0;
            for (auto& x : oc) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 <= -1 && s.u2 >= 0) on = true; }
            if (!on) continue;                                   // the edge is not over the outer layer
            while (more && u < d) { more = false; for (auto& x : oc) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 <= u && u < s.u2) { u = s.u2; more = true; } } }
            if (u == 0 || u >= d) continue;
            bool met = false; for (auto& x : ic) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 < u && s.u2 > 0) met = true; }
            if (met) continue;
            const int64_t t2 = cut[k + 1];
            switch (side) {
            case 0: out.h.push_back(to32(Box{ b.x2, t, b.x2 + u, t2 })); break;
            case 1: out.h.push_back(to32(Box{ b.x1 - u, t, b.x1, t2 })); break;
            case 2: out.v.push_back(to32(Box{ t, b.y2, t2, b.y2 + u })); break;
            default: out.v.push_back(to32(Box{ t, b.y1 - u, t2, b.y1 })); break;
            }
        }
    }
}
}  // namespace

void Grid::build(const Boxes& v, double per_cell) {
    nx = ny = 0; if (v.empty()) return;
    const B32 h = hull_of(v); ox = h.x1; oy = h.y1;
    const int64_t w = (int64_t)h.x2 - h.x1, ht = (int64_t)h.y2 - h.y1;
    const double side = std::sqrt((double)w * (double)ht * per_cell / (double)v.size());
    sh = 0; while (sh < 40 && (double)((int64_t)1 << sh) < side) ++sh;
    // long boxes cross many cells: coarser until that is bounded
    for (;; ++sh) {
        nx = (w >> sh) + 1; ny = (ht >> sh) + 1;
        if ((double)nx * (double)ny > 4.0 * (double)v.size() + 1024) continue;
        std::atomic<uint64_t> tot(0);
        blocks(v.size(), 1u << 16, [&](size_t i, size_t e) { uint64_t t = 0; for (; i < e; ++i) t += (uint64_t)((((v[i].x2 - ox) >> sh) - ((v[i].x1 - ox) >> sh) + 1) * (((v[i].y2 - oy) >> sh) - ((v[i].y1 - oy) >> sh) + 1)); tot += t; });
        if (tot <= 5 * (uint64_t)v.size() + 1024 || (nx == 1 && ny == 1)) break;
    }
    const size_t nc = (size_t)(nx * ny);
    par_fill<uint64_t>(off, nc + 1, 0);
    auto each = [&](const B32& b, auto&& f) {
        const int64_t i0 = (b.x1 - ox) >> sh, i1 = (b.x2 - ox) >> sh, j0 = (b.y1 - oy) >> sh, j1 = (b.y2 - oy) >> sh;
        for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) f((size_t)(j * nx + i)); };
    blocks(v.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) each(v[i], [&](size_t c) { as_atomic(off[c]).fetch_add(1, std::memory_order_relaxed); }); });
    idx.resize(prefix(off));
    // filled from the front, which moves every offset to the next cell's; then sorted: the order of
    // a cell must not depend on the threads
    blocks(v.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) each(v[i], [&](size_t c) { idx[as_atomic(off[c]).fetch_add(1, std::memory_order_relaxed)] = (uint32_t)i; }); });
    std::memmove(off.data() + 1, off.data(), nc * sizeof(uint64_t)); off[0] = 0;
    blocks(nc, 1u << 12, [&](size_t c, size_t e) { for (; c < e; ++c) std::sort(idx.begin() + (long)off[c], idx.begin() + (long)off[c + 1]); });
}

size_t FlatMerged::bytes() const {
    return box.capacity() * sizeof(B32) + (off.capacity() + poly.capacity() + grid.idx.capacity()) * 4 + grid.off.capacity() * 8;
}

std::shared_ptr<FlatMerged> merge_layer(Boxes&& raw_in) {
    static const bool verbose = getenv("HIERBOOL_KERNEL_VERBOSE") != nullptr;
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) { const auto t = std::chrono::steady_clock::now(); if (verbose) fprintf(stderr, "[flatkernel]   %-9s %.3f s\n", what, std::chrono::duration<double>(t - t0).count()); t0 = t; };
    auto M = std::make_shared<FlatMerged>();
    Boxes raw = std::move(raw_in);
    {   // boxes without area carry no information
        std::atomic<bool> bad(false);
        blocks(raw.size(), 1u << 16, [&](size_t i, size_t e) { for (; i < e; ++i) if (raw[i].x1 >= raw[i].x2 || raw[i].y1 >= raw[i].y2) { bad = true; return; } });
        if (bad) raw.erase(std::remove_if(raw.begin(), raw.end(), [](const B32& b) { return b.x1 >= b.x2 || b.y1 >= b.y2; }), raw.end());
    }
    if (raw.size() >= UINT32_MAX) throw std::runtime_error("layer too large for the flat kernels");
    if (raw.empty()) { M->off.assign(1, 0); return M; }
    M->hull = hull_of(raw);
    {   // neighbours in the plane become neighbours in memory: by the cell of the lower left corner
        const int64_t w = (int64_t)M->hull.x2 - M->hull.x1, h = (int64_t)M->hull.y2 - M->hull.y1; int sh = 0;
        while (((double)((w >> sh) + 1)) * (double)((h >> sh) + 1) > (double)raw.size() / 256 + 1) ++sh;
        const int64_t nx = (w >> sh) + 1, ny = (h >> sh) + 1; const int32_t ox = M->hull.x1, oy = M->hull.y1;
        auto cell = [&](const B32& b) { return (size_t)((((int64_t)b.y1 - oy) >> sh) * nx + (((int64_t)b.x1 - ox) >> sh)); };
        Raw<uint64_t> off; par_fill<uint64_t>(off, (size_t)(nx * ny) + 1, 0);
        blocks(raw.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) as_atomic(off[cell(raw[i])]).fetch_add(1, std::memory_order_relaxed); });
        prefix(off);
        Boxes s; s.resize(raw.size());
        blocks(raw.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) s[as_atomic(off[cell(raw[i])]).fetch_add(1, std::memory_order_relaxed)] = raw[i]; });
        std::memmove(off.data() + 1, off.data(), (off.size() - 1) * sizeof(uint64_t)); off[0] = 0;
        blocks(off.size() - 1, 16, [&](size_t c, size_t e) { for (; c < e; ++c) std::sort(s.begin() + (long)off[c], s.begin() + (long)off[c + 1], [](const B32& a, const B32& b) {
            return a.y1 != b.y1 ? a.y1 < b.y1 : a.x1 != b.x1 ? a.x1 < b.x1 : a.y2 != b.y2 ? a.y2 < b.y2 : a.x2 < b.x2; }); });
        raw.swap(s);
    }
    const size_t n = raw.size();
    lap("order");
    // polygons: boxes that share an edge segment or area, found in the grid cells both are listed in
    Sets set(n);
    {
        Grid g; g.build(raw, 6);
        lap("grid");
        blocks((size_t)(g.nx * g.ny), 1024, [&](size_t c, size_t e) {
            std::vector<std::pair<int32_t, uint32_t>> s; std::vector<uint32_t> act;
            for (; c < e; ++c) {
                const uint32_t *b = g.idx.data() + g.off[c], *q = g.idx.data() + g.off[c + 1];
                if (q - b <= 24) { for (; b < q; ++b) for (const uint32_t* a = b + 1; a < q; ++a) if (joined(raw[*b], raw[*a])) set.unite(*b, *a); continue; }
                s.clear(); act.clear();                         // a crowded cell: a sweep in x
                for (; b < q; ++b) s.push_back({ raw[*b].x1, *b });
                std::sort(s.begin(), s.end());
                for (auto& x : s) {
                    size_t k = 0;
                    for (uint32_t j : act) if (raw[j].x2 >= x.first) { act[k++] = j; if (joined(raw[j], raw[x.second])) set.unite(j, x.second); }
                    act.resize(k); act.push_back(x.second);
                }
            }
        });
    }
    lap("unite");
    // number the polygons by their least box, and list their boxes
    Raw<uint32_t> num; num.resize(n);
    Raw<uint32_t> root; root.resize(n);
    blocks(n, 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) { root[i] = set.find((uint32_t)i); num[i] = root[i] == i; } });
    const size_t np = prefix(num);
    Raw<uint32_t>().swap(set.p);
    Raw<uint32_t> off, list; par_fill<uint32_t>(off, np + 1, 0); list.resize(n);
    blocks(n, 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) as_atomic(off[num[root[i]]]).fetch_add(1, std::memory_order_relaxed); });
    prefix(off);
    blocks(n, 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) list[as_atomic(off[num[root[i]]]).fetch_add(1, std::memory_order_relaxed)] = (uint32_t)i; });
    std::memmove(off.data() + 1, off.data(), np * sizeof(uint32_t)); off[0] = 0;
    Raw<uint32_t>().swap(num); Raw<uint32_t>().swap(root);
    lap("number");
    // merge every polygon
    const size_t G = 4096; const size_t nb = (np + G - 1) / G;
    std::vector<std::vector<B32>> part(nb); M->off.resize(np + 1);
    blocks(np, G, [&](size_t q, size_t e) {
        std::vector<B32>& o = part[q / G]; std::vector<B32> t;
        o.reserve(off[e] - off[q]);
        for (; q < e; ++q) {
            const size_t o0 = o.size(); const uint32_t a = off[q], z = off[q + 1];
            if (z - a == 1) o.push_back(raw[list[a]]);
            else {
                std::sort(list.begin() + a, list.begin() + z);
                t.clear(); for (uint32_t k = a; k < z; ++k) t.push_back(raw[list[k]]);
                merge_boxes(t.data(), t.size(), o);
            }
            M->off[q] = (uint32_t)(o.size() - o0);
        }
    });
    M->off[np] = 0; const size_t nm = prefix(M->off);
    Boxes().swap(raw);
    M->box = join(part);
    if (M->box.size() != nm) throw std::runtime_error("flat kernels: box count");
    lap("merge");
    M->poly.resize(nm);
    blocks(np, 1u << 14, [&](size_t q, size_t e) { for (; q < e; ++q) std::fill(M->poly.begin() + (long)M->off[q], M->poly.begin() + (long)M->off[q + 1], (uint32_t)q); });
    M->grid.build(M->box, 1);
    lap("index");
    return M;
}

bool supported_bool(int op) { return op == OP_AND || op == OP_OR || op == OP_NOT || op == OP_XOR; }
Boxes bool_op(const FlatMerged& A, const FlatMerged& B, int op) {
    switch (op) {
    case OP_AND: return both(A, B);
    case OP_NOT: return minus(A, B);
    case OP_OR: return A.box.size() >= B.box.size() ? concat(A.box, minus(B, A)) : concat(B.box, minus(A, B));
    default: return concat(minus(A, B), minus(B, A));
    }
}

// not: PERIMETER, the edge selectors, and the selectors that need the polygons of B one by one
bool supported_topo(int op) {
    switch (op & ~1) {
    case T_INTERACT: case T_INSIDE: case T_OUTSIDE: case T_TOUCH: case T_CUT: case T_DISJOINT: case T_COVEREDBY: case T_MEET:
    case T_AREA: case T_BBOX_MIN: case T_BBOX_MAX: case T_RECT: return true;
    default: return false;
    }
}
Boxes topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P, uint64_t& npoly) {
    const int base = op & ~1; const bool neg = op & 1;
    if (topo_is_pred(op)) return pick(A, [&](size_t q) {
        const uint32_t a = A.off[q], z = A.off[q + 1];
        if (base == T_RECT) return (z - a == 1) != neg;          // canonical: one box
        B32 h = A.box[a]; uint64_t s = 0;
        for (uint32_t k = a; k < z; ++k) { const B32& b = A.box[k]; s += area(b); h.x1 = std::min(h.x1, b.x1); h.y1 = std::min(h.y1, b.y1); h.x2 = std::max(h.x2, b.x2); h.y2 = std::max(h.y2, b.y2); }
        const int64_t w = (int64_t)h.x2 - h.x1, t = (int64_t)h.y2 - h.y1;
        const __int128 v = base == T_AREA ? (__int128)s : (__int128)(base == T_BBOX_MIN ? std::min(w, t) : std::max(w, t));
        return ((__int128)P.lo <= v && v < (__int128)P.hi) != neg;
    }, npoly);
    enum { TOUCH = 1, EDGE = 2, OVER = 4 };
    const bool in = base == T_INSIDE || base == T_COVEREDBY || base == T_CUT;
    // the most a contact can tell: once a polygon has it, it needs no further look
    const uint8_t full = in ? 0xff : (base == T_INTERACT) ? (TOUCH | EDGE | OVER) : (base == T_OUTSIDE || base == T_DISJOINT) ? TOUCH : (TOUCH | EDGE | OVER);
    Raw<uint8_t> fl; par_fill<uint8_t>(fl, A.npoly(), 0);
    Raw<uint64_t> cov; if (in) par_fill<uint64_t>(cov, A.npoly(), 0);   // area of A's polygon under B; exact modulo 2^64
    auto hit = [&](const B32& a, const B32& b, uint32_t q) {
        const int64_t dx = (int64_t)std::min(a.x2, b.x2) - std::max(a.x1, b.x1), dy = (int64_t)std::min(a.y2, b.y2) - std::max(a.y1, b.y1);
        const uint8_t f = (uint8_t)(TOUCH | (dx > 0 || dy > 0 ? EDGE : 0) | (dx > 0 && dy > 0 ? OVER : 0));
        std::atomic<uint8_t>& s = as_atomic(fl[q]);
        if ((s.load(std::memory_order_relaxed) & f) != f) s.fetch_or(f, std::memory_order_relaxed);
        if (in && (f & OVER)) as_atomic(cov[q]).fetch_add((uint64_t)dx * (uint64_t)dy, std::memory_order_relaxed);
    };
    if (A.box.size() <= B->box.size())
        blocks(A.box.size(), 4096, [&](size_t i, size_t e) { for (; i < e; ++i) {
            const B32& a = A.box[i]; const uint32_t q = A.poly[i];
            if (!in && (as_atomic(fl[q]).load(std::memory_order_relaxed) & full) == full) continue;
            query(B->box, B->grid, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { hit(a, b, q); }); } });
    else
        blocks(B->box.size(), 4096, [&](size_t i, size_t e) { for (; i < e; ++i) {
            const B32& b = B->box[i];
            query(A.box, A.grid, b.x1, b.y1, b.x2, b.y2, [&](uint32_t k, const B32& a) { hit(a, b, A.poly[k]); }); } });
    return pick(A, [&](size_t q) {
        const uint8_t f = fl[q]; bool inside = false;
        if (in && (f & OVER)) { uint64_t s = 0; for (uint32_t k = A.off[q]; k < A.off[q + 1]; ++k) s += area(A.box[k]); inside = s == cov[q]; }
        return topo_poly_select(op, f & OVER, f & EDGE, f & TOUCH, inside, false, false, false);
    }, npoly);
}

Boxes dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d) {
    if (d <= 0 || A.box.empty()) return Boxes();
    const size_t G = 1024;
    if (op == D_ENCL) {
        if (!B || B->box.empty()) return Boxes();
        const size_t n = B->box.size(); std::vector<RunPart> part((n + G - 1) / G);
        const int64_t w = d + 1;
        blocks(n, G, [&](size_t i, size_t e) { std::vector<Box> oc, ic; for (; i < e; ++i) {
            const Box b{ B->box[i].x1, B->box[i].y1, B->box[i].x2, B->box[i].y2 }, q{ b.x1 - w, b.y1 - w, b.x2 + w, b.y2 + w };
            oc.clear(); ic.clear();
            query(A.box, A.grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) { const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q); if (okb(x)) oc.push_back(x); });
            if (oc.empty()) continue;
            if (oc.size() == 1) {        // the usual case: every margin is 0 or long enough
                const int64_t m[4] = { b.x1 - oc[0].x1, b.y1 - oc[0].y1, oc[0].x2 - b.x2, oc[0].y2 - b.y2 };
                bool ok = true; for (int64_t x : m) ok = ok && (x == 0 || x >= d);
                if (ok) continue;
            }
            query(B->box, B->grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) { const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q); if (okb(x)) ic.push_back(x); });
            margins(b, oc, ic, d, part[i / G]);
        } });
        return runs_union(part);
    }
    if (op == D_SPACE) {
        const size_t n = A.box.size(); std::vector<RunPart> part((n + G - 1) / G);
        blocks(n, G, [&](size_t i, size_t e) { RunPart& p = part[i / G]; std::vector<Col> right, above; for (; i < e; ++i) {
            const B32& a = A.box[i]; right.clear(); above.clear();
            query(A.box, A.grid, a.x1, a.y1, a.x2 + d - 1, a.y2 + d - 1, [&](uint32_t, const B32& b) {
                const int64_t y1 = std::max(a.y1, b.y1), y2 = std::min(a.y2, b.y2), x1 = std::max(a.x1, b.x1), x2 = std::min(a.x2, b.x2);
                if (y1 < y2) { if (b.x1 >= a.x2) right.push_back(Col{ y1, y2, b.x1 }); }
                else if (x1 < x2 && b.y1 >= a.y2) above.push_back(Col{ x1, x2, b.y1 });
            });
            gaps(a, 0, right, p.h); gaps(a, 1, above, p.v);
        } });
        return runs_union(part);
    }
    // WIDTH: the maximal x intervals are the boxes; the maximal y intervals need a merge along y
    const size_t np = A.npoly(); std::vector<RunPart> part((np + G - 1) / G);
    blocks(np, G, [&](size_t q, size_t e) {
        RunPart& p = part[q / G]; std::vector<B32> t, r;
        for (; q < e; ++q) {
            const uint32_t a = A.off[q], z = A.off[q + 1];
            if (z - a == 1) { const B32& b = A.box[a]; if ((int64_t)b.x2 - b.x1 < d || (int64_t)b.y2 - b.y1 < d) p.h.push_back(b); continue; }
            t.clear(); r.clear();
            for (uint32_t k = a; k < z; ++k) { const B32& b = A.box[k]; if ((int64_t)b.x2 - b.x1 < d) p.h.push_back(b); t.push_back(B32{ b.y1, b.x1, b.y2, b.x2 }); }
            merge_boxes(t.data(), t.size(), r);
            for (auto& b : r) if ((int64_t)b.x2 - b.x1 < d) p.v.push_back(B32{ b.y1, b.x1, b.y2, b.x2 });
        }
    });
    return runs_union(part);
}

Boxes grow_op(const FlatMerged& A, int64_t d) {
    Boxes r; r.resize(A.box.size());
    blocks(r.size(), 1u << 16, [&](size_t i, size_t e) { for (; i < e; ++i) { const B32& b = A.box[i]; r[i] = B32{ (int32_t)(b.x1 - d), (int32_t)(b.y1 - d), (int32_t)(b.x2 + d), (int32_t)(b.y2 + d) }; } });
    return r;
}

Boxes shrink_op(const FlatMerged& A, int64_t d) {
    const size_t G = 4096, np = A.npoly(); std::vector<std::vector<B32>> part((np + G - 1) / G);
    // a square is a horizontal segment plus a vertical one, and so is the erosion by it: maximal x
    // intervals lose d at both ends, then the maximal y intervals of what is left do
    blocks(np, G, [&](size_t q, size_t e) {
        std::vector<B32>& o = part[q / G]; std::vector<B32> t, r;
        for (; q < e; ++q) {
            t.clear(); r.clear();
            for (uint32_t k = A.off[q]; k < A.off[q + 1]; ++k) { const B32& b = A.box[k]; if (b.x1 + d < b.x2 - d) t.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) }); }
            if (t.empty()) continue;
            merge_boxes(t.data(), t.size(), r);
            for (auto& b : r) if (b.x1 + d < b.x2 - d) o.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) });
        }
    });
    return join(part);
}

}  // namespace flat
}  // namespace hb
