// flat_kernel.cpp -- see flat_kernel.hpp.  Every loop over a layer runs in threads, and no result
// depends on their number: parts are cut by content and joined in order.
#include "flat_kernel.hpp"
#include "gpu_flat_kernel.hpp"
#include "kernel_util.hpp"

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

void Result::add(Boxes&& v) { if (!v.empty()) add(std::make_shared<const Boxes>(std::move(v))); }
void Result::add(std::shared_ptr<const Boxes> v) {
    // in parts, so that copy_to can share the work
    for (size_t i = 0; i < v->size(); i += 1u << 16) v_.push_back(Piece{ v->data() + i, std::min<size_t>(1u << 16, v->size() - i), v });
    n_ += (int64_t)v->size();
}
void Result::add(Result&& r) { n_ += r.n_; for (auto& p : r.v_) v_.push_back(std::move(p)); r.v_.clear(); r.n_ = 0; }
void Result::copy_to(B32* dst) {
    std::vector<size_t> o(v_.size() + 1, 0); for (size_t k = 0; k < v_.size(); ++k) o[k + 1] = o[k] + v_[k].n;
    par_for(v_.size(), true, std::max<size_t>(1, v_.size() / 4096), [&](size_t k) { std::memcpy(dst + o[k], v_[k].p, v_[k].n * sizeof(B32)); v_[k].hold.reset(); });
    v_.clear(); n_ = 0; cur_piece_ = 0; cur_off_ = 0;
}
size_t Result::copy_next(B32* dst, size_t max_boxes) {
    size_t copied = 0;
    while (copied < max_boxes && cur_piece_ < v_.size()) {
        Piece& pc = v_[cur_piece_];
        const size_t avail = pc.n - cur_off_;
        const size_t take = std::min(max_boxes - copied, avail);
        if (take > 0) std::memcpy(dst + copied, pc.p + cur_off_, take * sizeof(B32));
        copied += take;
        cur_off_ += take;
        if (cur_off_ >= pc.n) {
            pc.hold.reset();
            ++cur_piece_;
            cur_off_ = 0;
        }
    }
    if (cur_piece_ >= v_.size()) { v_.clear(); n_ = 0; cur_piece_ = 0; cur_off_ = 0; }
    return copied;
}
void Result::digest(detail::BoxDigest& out) const {
    out = detail::BoxDigest{};
    if (v_.empty()) return;
    std::vector<detail::BoxDigest> pd(v_.size());
    par_for(v_.size(), v_.size() > 1, 1, [&](size_t k) {
        detail::BoxDigest d;
        const B32* p = v_[k].p;
        const size_t n = v_[k].n;
        for (size_t i = 0; i < n; ++i) d.add(p[i].x1, p[i].y1, p[i].x2, p[i].y2);
        pd[k] = d;
    });
    for (const auto& d : pd) out.merge(d);
}
Boxes Result::take() { Boxes r; r.resize((size_t)n_); copy_to(r.data()); return r; }

namespace {
// Pieces of the polygons 0 .. np with about as many boxes each: the rails of a design are numbered
// one after the other and hold thousands of boxes, others one.  Piece k: [c[k], c[k+1]).
template <class Off> std::vector<size_t> even(size_t np, Off&& off) {
    const size_t G = 8192, n = np ? off(np) : 0; std::vector<size_t> c{ 0 };
    for (size_t b = G; b < n; b += G) {
        size_t lo = c.back(), hi = np; while (lo < hi) { const size_t m = (lo + hi) / 2; if (off(m) < b) lo = m + 1; else hi = m; }
        if (lo > c.back() && lo < np) c.push_back(lo);
    }
    if (np) c.push_back(np);
    return c;
}
// the parts one after the other
Boxes join(std::vector<std::vector<B32>>& p) {
    std::vector<size_t> o(p.size() + 1, 0); for (size_t k = 0; k < p.size(); ++k) o[k + 1] = o[k] + p[k].size();
    Boxes r; r.resize(o.back());
    par_for(p.size(), true, 1, [&](size_t k) { if (!p[k].empty()) std::memcpy(r.data() + o[k], p[k].data(), p[k].size() * sizeof(B32)); std::vector<B32>().swap(p[k]); });
    return r;
}
B32 to32(const Box& b) { return B32{ (int32_t)b.x1, (int32_t)b.y1, (int32_t)b.x2, (int32_t)b.y2 }; }
struct View { const B32* p; size_t n; size_t size() const { return n; } bool empty() const { return n == 0; } const B32& operator[](size_t i) const { return p[i]; } };
template <class V> B32 hull_of(const V& v) {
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
        const auto left = [&](uint32_t p, uint32_t q) { return s[p].x1 < s[q].x1; };
        std::sort(act.begin() + (long)m, act.end(), left); std::inplace_merge(act.begin(), act.begin() + (long)m, act.end(), left);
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
// a minus the boxes of B, for one box a with a very large number of them: in bands of grid rows, in
// threads.  What goes on over the edge of a band is joined again, so the answer is that of subtract.
void subtract_wide(const B32& a, const Boxes& B, const Grid& g, std::vector<B32>& out) {
    const Window w(g, a.x1, a.y1, a.x2, a.y2); const int64_t rows = std::max<int64_t>(1, wide_cells() / 4 / (w.i1 - w.i0 + 1));
    std::vector<int32_t> y{ a.y1 };
    for (int64_t j = w.j0 + rows; j <= w.j1; j += rows) { const int64_t t = g.oy + (j << g.shy); if (t > y.back() && t < a.y2) y.push_back((int32_t)t); }
    y.push_back(a.y2);
    std::vector<std::vector<B32>> part(y.size() - 1);
    par_for(part.size(), true, 1, [&](size_t k) {
        static thread_local std::vector<B32> hit; hit.clear(); const B32 s{ a.x1, y[k], a.x2, y[k + 1] };
        query(B, g, s.x1, s.y1, s.x2, s.y2, [&](uint32_t, const B32& b) { if (b.x1 < s.x2 && s.x1 < b.x2 && b.y1 < s.y2 && s.y1 < b.y2) hit.push_back(b); });
        subtract(s, hit.data(), hit.size(), part[k]);
    });
    std::vector<B32> open, low, next; const auto left = [](const B32& p, const B32& q) { return p.x1 < q.x1; };
    for (size_t k = 0; k < part.size(); ++k) {               // open: boxes that end at the lower edge of band k
        low.clear(); next.clear(); size_t p = 0;
        for (auto& b : part[k]) if (b.y1 == y[k]) low.push_back(b); else if (b.y2 == y[k + 1]) next.push_back(b); else out.push_back(b);
        std::sort(low.begin(), low.end(), left);
        for (auto& b : low) {
            for (; p < open.size() && open[p].x1 < b.x1; ++p) out.push_back(open[p]);
            if (p < open.size() && open[p].x1 == b.x1) { if (open[p].x2 == b.x2) b.y1 = open[p].y1; else out.push_back(open[p]); ++p; }
            if (b.y2 == y[k + 1]) next.push_back(b); else out.push_back(b);
        }
        for (; p < open.size(); ++p) out.push_back(open[p]);
        open.swap(next); std::sort(open.begin(), open.end(), left);
        std::vector<B32>().swap(part[k]);
    }
    out.insert(out.end(), open.begin(), open.end());
}
// A minus B: every box of A by itself (they are disjoint)
Result minus(const Boxes& A, const Boxes& B, const Grid& g) {
    const std::vector<Chunk> c = chunks(A, A.size(), g);
    Sink s(c.size());
    for (size_t k = 0; k < c.size(); ++k) if (c[k].wide) { std::vector<B32> o; subtract_wide(A[c[k].i], B, g, o); s.put(k, o); }
    par_for(c.size(), true, 1, [&](size_t k) {
        if (c[k].wide) return;
        static thread_local std::vector<B32> hit; std::vector<B32>& o = Sink::buffer();
        for (size_t i = c[k].i; i < c[k].e; ++i) {
            const B32& a = A[i]; hit.clear();
            query(B, g, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { if (b.x1 < a.x2 && a.x1 < b.x2 && b.y1 < a.y2 && a.y1 < b.y2) hit.push_back(b); });
            subtract(a, hit.data(), hit.size(), o);
        }
        s.put(k, o);
    });
    return s.done();
}
Result minus(const FlatMerged& A, const FlatMerged& B) { return minus(A.box(), B.box(), B.grid); }
Result both(const FlatMerged& A, const FlatMerged& B) {
    if (A.box().size() > B.box().size()) return both(B, A);      // look up from the smaller side
    const Boxes &va = A.box(), &vb = B.box();
    struct Task { size_t i, e; int64_t r0, r1; };
    std::vector<Task> t;
    for (auto& c : chunks(va, va.size(), B.grid)) {
        if (!c.wide) { t.push_back({ c.i, c.e, 0, INT64_MAX }); continue; }
        const B32& a = va[c.i]; const Window w(B.grid, a.x1, a.y1, a.x2, a.y2); const int64_t rows = std::max<int64_t>(1, wide_cells() / (w.i1 - w.i0 + 1));
        for (int64_t r = w.j0; r <= w.j1; r += rows) t.push_back({ c.i, c.e, r, r + rows });
    }
    return gather(t.size(), 1, [&](size_t k, size_t, std::vector<B32>& o) {
        for (size_t i = t[k].i; i < t[k].e; ++i) {
            const B32& a = va[i];
            query(vb, B.grid, a.x1, a.y1, a.x2, a.y2, t[k].r0, t[k].r1, [&](uint32_t, const B32& b) {
                const B32 c{ std::max(a.x1, b.x1), std::max(a.y1, b.y1), std::min(a.x2, b.x2), std::min(a.y2, b.y2) };
                if (c.x1 < c.x2 && c.y1 < c.y2) o.push_back(c);
            });
        }
    });
}
// the boxes of the polygons with keep(q)
template <class Keep> Result pick(const FlatMerged& A, Keep&& keep, uint64_t& npoly) {
    const size_t G = 8192, n = A.npoly(), nb = (n + G - 1) / G; std::atomic<uint64_t> np(0);
    Raw<uint8_t> k; k.resize(n); Raw<uint64_t> at; at.resize(nb);
    blocks(n, G, [&](size_t q, size_t e) {
        uint64_t c = 0, t = 0; const size_t b = q / G;
        for (; q < e; ++q) { k[q] = keep(q); if (k[q]) { ++c; t += A.at(q + 1) - A.at(q); } }
        np += c; at[b] = t;
    });
    npoly = np;
    Result res; if (np == n) { res.add(A.keep); return res; }
    Boxes r; r.resize(prefix(at));
    blocks(n, G, [&](size_t q, size_t e) {
        B32* o = r.data() + at[q / G];
        while (q < e) {                                  // whole stretches of kept polygons
            if (!k[q]) { ++q; continue; }
            const uint32_t a = A.at(q); while (q < e && k[q]) ++q;
            std::memcpy(o, A.box().data() + a, (A.at(q) - a) * sizeof(B32)); o += A.at(q) - a;
        }
    });
    res.add(std::move(r)); return res;
}
inline uint64_t area(const B32& b) { return (uint64_t)((int64_t)b.x2 - b.x1) * (uint64_t)((int64_t)b.y2 - b.y1); }

// Runs along x (h) and along y (v), as every part of the layer found them.
struct RunPart { std::vector<B32> h, v; };
// Their union.  The runs of one direction do not overlap each other.  A small answer is made
// canonical; for millions of markers the sort that takes costs more than finding them, and only
// what the two directions have in common is removed.
Result runs_union(std::vector<RunPart>& part) {
    Result res;
    std::vector<std::vector<B32>> ph(part.size()), pv(part.size());
    for (size_t k = 0; k < part.size(); ++k) { ph[k].swap(part[k].h); pv[k].swap(part[k].v); }
    Boxes h = join(ph), v = join(pv);
    if (h.size() + v.size() > 100000) {
        if (h.empty()) { res.add(std::move(v)); return res; }
        if (v.empty()) { res.add(std::move(h)); return res; }
        Grid g; g.build(h, 4);
        Result m = minus(v, h, g);
        res.add(std::move(h)); res.add(std::move(m)); return res;
    }
    std::vector<Box> u; u.reserve(h.size() + v.size());
    for (const Boxes* x : { &h, &v }) for (auto& b : *x) u.push_back(Box{ b.x1, b.y1, b.x2, b.y2 });
    u = region_merge(u);
    Boxes r; r.resize(u.size()); for (size_t i = 0; i < u.size(); ++i) r[i] = to32(u[i]);
    res.add(std::move(r)); return res;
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
// The same for one polygon of very many boxes (a supply net with everything on it), in threads: the
// plane is cut into bands of y, each is swept on its own, and a box that ends at a cut goes on in the
// box above when that has the same ends in x.  At a cut the rows on both sides are those of the
// whole polygon, so this gives the boxes of one sweep.
const size_t kBigPolygon = 1u << 17;
std::vector<B32> merge_big(const Boxes& raw, const uint32_t* id, size_t n) {
    const size_t G = 1u << 16, ng = (n + G - 1) / G;
    std::vector<int32_t> s; for (size_t i = 0; i < n; i += std::max<size_t>(1, n / 16384)) s.push_back(raw[id[i]].y1);
    std::sort(s.begin(), s.end());
    std::vector<int32_t> cut;                       // band k: cut[k-1] .. cut[k]; open at both ends
    std::vector<std::vector<size_t>> cnt;
    size_t nk = 1, tot = 0;
    for (size_t want = std::min<size_t>(256, n / 16384);; want /= 2) {
        cut.clear();
        for (size_t k = 1; k < want; ++k) { const int32_t y = s[k * s.size() / want]; if (y > s[0] && (cut.empty() || y > cut.back())) cut.push_back(y); }
        nk = cut.size() + 1; cnt.assign(ng, std::vector<size_t>(nk, 0));
        auto lo = [&](const B32& b) { return (size_t)(std::upper_bound(cut.begin(), cut.end(), b.y1) - cut.begin()); };
        auto hi = [&](const B32& b) { return (size_t)(std::lower_bound(cut.begin(), cut.end(), b.y2) - cut.begin()); };
        par_for(ng, true, 1, [&](size_t g) { for (size_t i = g * G; i < std::min(n, (g + 1) * G); ++i) { const B32& b = raw[id[i]]; for (size_t k = lo(b), e = hi(b); k <= e; ++k) ++cnt[g][k]; } });
        tot = 0; for (auto& c : cnt) for (size_t x : c) tot += x;
        if (tot <= 2 * n || want < 2) break;        // tall boxes are in many bands: fewer bands
    }
    std::vector<size_t> at(nk + 1, 0);
    { size_t o = 0; for (size_t k = 0; k < nk; ++k) { at[k] = o; for (auto& c : cnt) { const size_t x = c[k]; c[k] = o; o += x; } } at[nk] = o; }
    Boxes v; v.resize(tot);
    par_for(ng, true, 1, [&](size_t g) {
        for (size_t i = g * G; i < std::min(n, (g + 1) * G); ++i) {
            const B32& b = raw[id[i]];
            for (size_t k = (size_t)(std::upper_bound(cut.begin(), cut.end(), b.y1) - cut.begin()); k < nk && (k == 0 || cut[k - 1] < b.y2); ++k)
                v[cnt[g][k]++] = B32{ b.x1, k ? std::max(b.y1, cut[k - 1]) : b.y1, b.x2, k + 1 < nk ? std::min(b.y2, cut[k]) : b.y2 };
        }
    });
    std::vector<std::vector<B32>> part(nk);
    par_for(nk, true, 1, [&](size_t k) {
        std::vector<TBox> t; std::vector<Box> o; t.reserve(at[k + 1] - at[k]);
        for (size_t i = at[k]; i < at[k + 1]; ++i) t.push_back(TBox{ v[i].x1, v[i].y1, v[i].x2, v[i].y2, 0 });
        sweep_merge(t.data(), t.data() + t.size(), o);
        std::sort(o.begin(), o.end(), [](const Box& p, const Box& q) { return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1; });
        part[k].reserve(o.size()); for (auto& x : o) part[k].push_back(to32(x));
    });
    Boxes().swap(v);
    // the seams, upwards; `open`: the boxes that end at the last cut, by x, and where they are kept
    struct End { int32_t x1, x2; size_t k, i; };
    std::vector<End> open, next;
    for (size_t k = 0; k < nk; ++k) {
        auto& p = part[k]; next.clear(); size_t j = 0;
        const bool below = k > 0, above = k + 1 < nk;
        for (size_t i = 0; i < p.size(); ++i) {
            B32& b = p[i]; size_t kk = k, ii = i;
            if (below && b.y1 == cut[k - 1]) {      // these come first, in the order of x
                while (j < open.size() && open[j].x1 < b.x1) ++j;
                if (j < open.size() && open[j].x1 == b.x1 && open[j].x2 == b.x2) { kk = open[j].k; ii = open[j].i; part[kk][ii].y2 = b.y2; }
            }
            if (above && b.y2 == cut[k]) next.push_back(End{ b.x1, b.x2, kk, ii });
            if (kk != k) b.y2 = b.y1;               // it went into the box below
        }
        std::sort(next.begin(), next.end(), [](const End& a, const End& b) { return a.x1 < b.x1; });
        open.swap(next);
    }
    std::vector<B32> out; size_t m = 0;
    std::vector<size_t> o(nk + 1, 0);
    par_for(nk, true, 1, [&](size_t k) { auto& p = part[k]; p.erase(std::remove_if(p.begin(), p.end(), [](const B32& b) { return b.y1 == b.y2; }), p.end()); });
    for (size_t k = 0; k < nk; ++k) { o[k] = m; m += part[k].size(); }
    out.resize(m);
    par_for(nk, true, 1, [&](size_t k) { std::copy(part[k].begin(), part[k].end(), out.begin() + (long)o[k]); std::vector<B32>().swap(part[k]); });
    return out;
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

void Grid::build(const B32* p, size_t n, double per_cell) {
    if (gpu_grid_build(p, n, per_cell, *this)) return;
    const View v{ p, n };
    nx = ny = 0; if (v.empty()) return;
    const B32 h = hull_of(v); ox = h.x1; oy = h.y1;
    const int64_t w = (int64_t)h.x2 - h.x1, ht = (int64_t)h.y2 - h.y1;
    const double side = std::sqrt((double)w * (double)ht * per_cell / (double)v.size());
    int sh = 0; while (sh < 40 && (double)((int64_t)1 << sh) < side) ++sh;
    while (((double)(w >> sh) + 1) * ((double)(ht >> sh) + 1) > 4.0 * (double)v.size() + 1024) ++sh;
    // entries of all cells together
    auto entries = [&](int sx, int sy) {
        std::atomic<uint64_t> tot(0);
        blocks(v.size(), 1u << 16, [&](size_t i, size_t e) { uint64_t t = 0; for (; i < e; ++i) t += (uint64_t)((((v[i].x2 - ox) >> sx) - ((v[i].x1 - ox) >> sx) + 1) * (((v[i].y2 - oy) >> sy) - ((v[i].y1 - oy) >> sy) + 1)); tot += t; });
        return tot.load(); };
    // Long boxes cross many cells: coarser until that is bounded, in the direction that helps more.
    // Square cells would grow until a whole bundle of rails over the chip shares each of them, and
    // every lookup would then meet every rail.
    const uint64_t lim = 5 * (uint64_t)v.size() + 1024; shx = shy = sh; bool coarser = false;
    uint64_t tot = entries(shx, shy);
    while (tot > lim && ((w >> shx) || (ht >> shy))) {
        const uint64_t tx = (w >> shx) ? entries(shx + 1, shy) : UINT64_MAX, ty = (ht >> shy) ? entries(shx, shy + 1) : UINT64_MAX;
        if (tx == ty) { ++shx; ++shy; tot = entries(shx, shy); } else if (tx < ty) { ++shx; tot = tx; } else { ++shy; tot = ty; }
        coarser = true;
    }
    // the cells given up in one direction are of use in the other, while the bound holds
    while (coarser && 2.0 * ((double)(w >> shx) + 1) * ((double)(ht >> shy) + 1) * per_cell <= (double)v.size()) {
        const uint64_t tx = shx && (w >> (shx - 1)) ? entries(shx - 1, shy) : UINT64_MAX, ty = shy && (ht >> (shy - 1)) ? entries(shx, shy - 1) : UINT64_MAX;
        if (std::min(tx, ty) > lim) break;
        if (tx < ty) { --shx; tot = tx; } else { --shy; tot = ty; }
    }
    if (tot > UINT32_MAX) throw std::runtime_error("layer too large for the flat kernels");
    nx = (w >> shx) + 1; ny = (ht >> shy) + 1;
    const size_t nc = (size_t)(nx * ny);
    par_fill<uint32_t>(off, nc + 1, 0);
    auto each = [&](const B32& b, auto&& f) {
        const int64_t i0 = (b.x1 - ox) >> shx, i1 = (b.x2 - ox) >> shx, j0 = (b.y1 - oy) >> shy, j1 = (b.y2 - oy) >> shy;
        for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) f((size_t)(j * nx + i)); };
    blocks(v.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) each(v[i], [&](size_t c) { as_atomic(off[c]).fetch_add(1, std::memory_order_relaxed); }); });
    idx.resize(prefix(off));
    // filled from the front, which moves every offset to the next cell's; then sorted: the order of
    // a cell must not depend on the threads
    blocks(v.size(), 1u << 14, [&](size_t i, size_t e) { for (; i < e; ++i) each(v[i], [&](size_t c) { idx[as_atomic(off[c]).fetch_add(1, std::memory_order_relaxed)] = (uint32_t)i; }); });
    std::memmove(off.data() + 1, off.data(), nc * sizeof(uint32_t)); off[0] = 0;
    blocks(nc, 1u << 12, [&](size_t c, size_t e) { for (; c < e; ++c) std::sort(idx.begin() + (long)off[c], idx.begin() + (long)off[c + 1]); });
}

size_t FlatMerged::bytes() const {
    return box().capacity() * sizeof(B32) + (off.capacity() + mark.capacity() + grid.idx.capacity() + grid.off.capacity()) * 4;
}

std::shared_ptr<FlatMerged> merge_layer(Boxes&& raw_in, bool need_grid) {
    {
        std::shared_ptr<FlatMerged> gm;
        if (gpu_merge_layer(raw_in, need_grid, gm)) {
            Boxes().swap(raw_in);
            return gm;
        }
    }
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
    if (raw.empty()) { M->keep = std::make_shared<const Boxes>(); return M; }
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
        // a drawn box may be there many times (contacts of abutting cells): one copy of each
        const size_t nc = off.size() - 1; Raw<uint64_t> cnt; cnt.resize(nc);
        blocks(nc, 16, [&](size_t c, size_t e) { for (; c < e; ++c) {
            B32 *b = s.data() + off[c], *z = s.data() + off[c + 1];
            std::sort(b, z, [](const B32& a, const B32& b) {
                return a.y1 != b.y1 ? a.y1 < b.y1 : a.x1 != b.x1 ? a.x1 < b.x1 : a.y2 != b.y2 ? a.y2 < b.y2 : a.x2 < b.x2; });
            cnt[c] = (uint64_t)(std::unique(b, z, [](const B32& a, const B32& b) { return a.x1 == b.x1 && a.y1 == b.y1 && a.x2 == b.x2 && a.y2 == b.y2; }) - b);
        } });
        Raw<uint64_t> to(cnt); const uint64_t m = prefix(to);
        if (m == s.size()) raw.swap(s);
        else {
            raw.resize(m);
            blocks(nc, 16, [&](size_t c, size_t e) { for (; c < e; ++c) std::memcpy(raw.data() + to[c], s.data() + off[c], cnt[c] * sizeof(B32)); });
        }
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
    const std::vector<size_t> cut = even(np, [&](size_t q) { return off[q]; });
    std::vector<std::vector<B32>> part(cut.size() - 1); M->np = np; M->off.resize(np + 1);
    std::vector<std::pair<size_t, std::vector<B32>>> big;        // one after the other, each in threads
    if (n >= kBigPolygon) {
        std::vector<std::vector<size_t>> f(cut.size() - 1);
        par_for(f.size(), true, 64, [&](size_t k) { for (size_t q = cut[k]; q < cut[k + 1]; ++q) if (off[q + 1] - off[q] >= kBigPolygon) f[k].push_back(q); });
        for (auto& x : f) for (size_t q : x) {
            // in the order of the boxes, which does not depend on the threads
            detail::par_sort(list.begin() + (long)off[q], list.begin() + (long)off[q + 1], [](uint32_t a, uint32_t b) { return a < b; });
            big.push_back({ q, merge_big(raw, list.data() + off[q], off[q + 1] - off[q]) });
        }
    }
    par_for(part.size(), true, 1, [&](size_t k) {
        size_t q = cut[k]; const size_t e = cut[k + 1];
        std::vector<B32>& o = part[k]; std::vector<B32> t;
        o.reserve(off[e] - off[q]);
        for (; q < e; ++q) {
            const size_t o0 = o.size(); const uint32_t a = off[q], z = off[q + 1];
            if (z - a == 1) o.push_back(raw[list[a]]);
            else if (z - a >= kBigPolygon) {
                auto& r = std::lower_bound(big.begin(), big.end(), q, [](const std::pair<size_t, std::vector<B32>>& x, size_t y) { return x.first < y; })->second;
                if (o.empty()) o.swap(r); else { o.insert(o.end(), r.begin(), r.end()); std::vector<B32>().swap(r); }
            }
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
    M->keep = std::make_shared<const Boxes>(join(part));
    if (M->box().size() != nm) throw std::runtime_error("flat kernels: box count");
    lap("merge");
    Raw<uint32_t>().swap(list); Raw<uint32_t>().swap(off);
    if (nm == np) Raw<uint32_t>().swap(M->off);                  // one box each: at(q) is q
    else {
        M->mark.resize((nm + 15) >> 4);
        blocks(np, 1u << 14, [&](size_t q, size_t e) { for (; q < e; ++q) for (uint32_t k = (M->off[q] + 15) >> 4; k << 4 < M->off[q + 1]; ++k) M->mark[k] = (uint32_t)q; });
    }
    if (need_grid) {
        M->grid.build(M->box(), 1);
        lap("index");
    }
    if (n > 1000000) trim_heap();
    lap("trim");
    return M;
}

bool supported_bool(int op) { return op == OP_AND || op == OP_OR || op == OP_NOT || op == OP_XOR; }
Result bool_op(const FlatMerged& A, const FlatMerged& B, int op) {
    { Result gr; if (gpu_bool_op(A, B, op, gr)) return gr; }     // its own result: a GPU attempt that fails may leave boxes in it
    Result r;
    switch (op) {
    case OP_AND: return both(A, B);
    case OP_NOT: return minus(A, B);
    case OP_OR: { const bool a = A.box().size() >= B.box().size(); const FlatMerged &x = a ? A : B, &y = a ? B : A; r.add(x.keep); r.add(minus(y, x)); return r; }
    default: r = minus(A, B); r.add(minus(B, A)); return r;
    }
}

bool supported_topo(int op) { return topo_is_edge(op) || topo_is_poly(op); }

namespace {
// The selectors that compare with the polygons of B one by one: EQUAL, CONTAINS, COVERS, OVERLAPS.
// What a polygon of A shares with each polygon of B, by area.
Result pick_pairs(const FlatMerged& A, const FlatMerged& B, int op, uint64_t& npoly) {
    auto size_of = [](const FlatMerged& M, size_t q) { uint64_t s = 0; for (uint32_t k = M.at(q); k < M.at(q + 1); ++k) s += area(M.box()[k]); return s; };
    Raw<uint64_t> aq; aq.resize(B.npoly());
    blocks(B.npoly(), 1u << 14, [&](size_t q, size_t e) { for (; q < e; ++q) aq[q] = size_of(B, q); });
    Raw<uint8_t> sel; sel.resize(A.npoly());
    const std::vector<size_t> cut = even(A.npoly(), [&](size_t q) { return A.at(q); });
    par_for(cut.size() - 1, true, 1, [&](size_t c) {
        std::vector<std::pair<uint32_t, uint64_t>> v;
        for (size_t q = cut[c]; q < cut[c + 1]; ++q) {
            v.clear(); bool edge = false, touch = false; uint64_t in = 0;
            for (uint32_t k = A.at(q); k < A.at(q + 1); ++k) {
                const B32& a = A.box()[k];
                query(B.box(), B.grid, a.x1, a.y1, a.x2, a.y2, [&](uint32_t i, const B32& b) {
                    const int64_t dx = (int64_t)std::min(a.x2, b.x2) - std::max(a.x1, b.x1), dy = (int64_t)std::min(a.y2, b.y2) - std::max(a.y1, b.y1);
                    touch = true; if (dx > 0 || dy > 0) edge = true;
                    if (dx > 0 && dy > 0) { v.push_back({ B.poly(i), (uint64_t)dx * (uint64_t)dy }); in += v.back().second; } });
            }
            const uint64_t ap = size_of(A, q); bool cont = false, eq = false, part = false;
            if (v.size() > 1) std::sort(v.begin(), v.end());
            for (size_t k = 0; k < v.size();) {
                const uint32_t b = v[k].first; uint64_t s = 0; while (k < v.size() && v[k].first == b) s += v[k++].second;
                if (s == aq[b]) { cont = true; if (s == ap) eq = true; } else if (s < ap) part = true;
            }
            sel[q] = topo_poly_select(op, !v.empty(), edge, touch, in == ap, cont, eq, part);
        }
    });
    return pick(A, [&](size_t q) { return sel[q]; }, npoly);
}
// The perimeter of polygon q.  Its boxes are maximal in x, so they meet only along horizontal lines.
uint64_t perimeter(const FlatMerged& A, size_t q) {
    uint64_t s = 0; const uint32_t a = A.at(q), z = A.at(q + 1);
    for (uint32_t k = a; k < z; ++k) {
        const B32& b = A.box()[k]; s += 2 * (uint64_t)(((int64_t)b.x2 - b.x1) + ((int64_t)b.y2 - b.y1));
        if (z - a > 1) query(A.box(), A.grid, b.x1, b.y2, b.x2, b.y2, [&](uint32_t, const B32& c) { if (c.y1 == b.y2) s -= 2 * (uint64_t)std::max<int64_t>(0, (int64_t)std::min(b.x2, c.x2) - std::max(b.x1, c.x1)); });
    }
    return s;
}
// f(side, c, lo, hi) for the edges of the merged layer that start at its box k, each as long as it
// goes: side 0 bottom, 1 top (y = c, x from lo to hi), 2 left, 3 right (x = c, y from lo to hi).
template <class F> void edges_of(const FlatMerged& A, uint32_t k, std::vector<std::pair<int32_t, int32_t>>& t, F&& f) {
    const Boxes& v = A.box(); const B32 a = v[k];
    for (int side = 0; side < 2; ++side) {                   // what the boxes below / above leave free
        const int32_t y = side ? a.y2 : a.y1; t.clear();
        query(v, A.grid, a.x1, y, a.x2, y, [&](uint32_t, const B32& c) { if ((side ? c.y1 : c.y2) == y && c.x1 < a.x2 && c.x2 > a.x1) t.push_back({ c.x1, c.x2 }); });
        if (t.size() > 1) std::sort(t.begin(), t.end());
        int32_t x = a.x1; for (auto& c : t) { if (c.first > x) f(side, y, x, c.first); x = std::max(x, c.second); }
        if (x < a.x2) f(side, y, x, a.x2);
    }
    for (int side = 2; side < 4; ++side) {                   // goes on in the box above when that has the same end
        const int32_t x = side == 2 ? a.x1 : a.x2; bool first = true;
        auto end = [&](const B32& c) { return side == 2 ? c.x1 : c.x2; };
        query(v, A.grid, x, a.y1, x, a.y1, [&](uint32_t, const B32& c) { if (c.y2 == a.y1 && end(c) == x) first = false; });
        if (!first) continue;
        int32_t y = a.y2;
        for (bool more = true; more;) { more = false; int32_t n = y; query(v, A.grid, x, y, x, y, [&](uint32_t, const B32& c) { if (c.y1 == y && end(c) == x) n = c.y2; }); if (n != y) { y = n; more = true; } }
        f(side, x, a.y1, y);
    }
}
// the edge as a strip one unit wide on the side of the layer
B32 strip_of(int side, int32_t c, int32_t lo, int32_t hi) {
    switch (side) {
    case 0: return B32{ lo, c, hi, c + 1 };
    case 1: return B32{ lo, c - 1, hi, c };
    case 2: return B32{ c, lo, c + 1, hi };
    default: return B32{ c - 1, lo, c, hi };
    }
}
Result edge_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P) {
    const bool len = topo_is_pred(op), neg = op & 1;
    struct Cover { int32_t s1, s2; bool in, out; };         // B on the inner / the outer side of the edge
    return gather(A.box().size(), 4096, [&](size_t i, size_t e, std::vector<B32>& o) {
        std::vector<std::pair<int32_t, int32_t>> t; std::vector<Cover> cv;
        for (; i < e; ++i) edges_of(A, (uint32_t)i, t, [&](int side, int32_t c, int32_t lo, int32_t hi) {
            if (len) { const int64_t n = (int64_t)hi - lo; if ((P.lo <= n && n < P.hi) != neg) o.push_back(strip_of(side, c, lo, hi)); return; }
            const bool flat = side < 2, up = side == 0 || side == 2;       // the layer lies above / right of the edge
            cv.clear();
            query(B->box(), B->grid, flat ? lo : c, flat ? c : lo, flat ? hi : c, flat ? c : hi, [&](uint32_t, const B32& b) {
                const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2, c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
                if (s1 < hi && s2 > lo) cv.push_back(Cover{ s1, s2, up ? c < c2 : c > c1, up ? c > c1 : c < c2 }); });
            if (cv.size() > 1) std::sort(cv.begin(), cv.end(), [](const Cover& p, const Cover& q) { return p.s1 < q.s1; });
            int32_t p = lo, rin = lo, rout = lo, from = lo; bool on = false; size_t k = 0;
            while (p < hi) {
                for (; k < cv.size() && cv[k].s1 <= p; ++k) { if (cv[k].in) rin = std::max(rin, cv[k].s2); if (cv[k].out) rout = std::max(rout, cv[k].s2); }
                const bool in = rin > p, out = rout > p, s = topo_edge_select(op, in, out);
                if (s && !on) from = p;
                if (!s && on) o.push_back(strip_of(side, c, from, p));
                on = s;
                int32_t n = hi; if (k < cv.size()) n = std::min(n, cv[k].s1);
                if (in) n = std::min(n, rin);
                if (out) n = std::min(n, rout);
                p = n;
            }
            if (on) o.push_back(strip_of(side, c, from, hi));
        });
    });
}
}  // namespace

Result topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P, uint64_t& npoly) {
    {
        Result gr;
        if (gpu_topo_op(A, B, op, P, npoly, gr)) return gr;
    }
    const int base = op & ~1; const bool neg = op & 1;
    if (topo_is_edge(op)) { npoly = 0; return edge_op(A, B, op, P); }
    if (base == T_EQUAL || base == T_CONTAINS || base == T_COVERS || base == T_OVERLAPS) return pick_pairs(A, *B, op, npoly);
    if (topo_is_pred(op)) return pick(A, [&](size_t q) {
        const uint32_t a = A.at(q), z = A.at(q + 1);
        if (base == T_RECT) return (z - a == 1) != neg;          // canonical: one box
        if (base == T_PERIMETER) { const __int128 v = perimeter(A, q); return ((__int128)P.lo <= v && v < (__int128)P.hi) != neg; }
        B32 h = A.box()[a]; uint64_t s = 0;
        for (uint32_t k = a; k < z; ++k) { const B32& b = A.box()[k]; s += area(b); h.x1 = std::min(h.x1, b.x1); h.y1 = std::min(h.y1, b.y1); h.x2 = std::max(h.x2, b.x2); h.y2 = std::max(h.y2, b.y2); }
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
    if (A.box().size() <= B->box().size())
        blocks(A.box().size(), 4096, [&](size_t i, size_t e) { for (; i < e; ++i) {
            const B32& a = A.box()[i]; const uint32_t q = A.poly(i);
            if (!in && (as_atomic(fl[q]).load(std::memory_order_relaxed) & full) == full) continue;
            query(B->box(), B->grid, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { hit(a, b, q); }); } });
    else
        blocks(B->box().size(), 4096, [&](size_t i, size_t e) { for (; i < e; ++i) {
            const B32& b = B->box()[i];
            query(A.box(), A.grid, b.x1, b.y1, b.x2, b.y2, [&](uint32_t k, const B32& a) { hit(a, b, A.poly(k)); }); } });
    return pick(A, [&](size_t q) {
        const uint8_t f = fl[q]; bool inside = false;
        if (in && (f & OVER)) { uint64_t s = 0; for (uint32_t k = A.at(q); k < A.at(q + 1); ++k) s += area(A.box()[k]); inside = s == cov[q]; }
        return topo_poly_select(op, f & OVER, f & EDGE, f & TOUCH, inside, false, false, false);
    }, npoly);
}

Result dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d) {
    if (d <= 0 || A.box().empty()) return Result();
    {
        Result gr;
        if (gpu_dim_op(A, B, op, d, gr)) return gr;
    }
    const size_t G = 1024;
    if (op == D_ENCL) {
        if (!B || B->box().empty()) return Result();
        const size_t n = B->box().size(); std::vector<RunPart> part((n + G - 1) / G);
        const int64_t w = d + 1;
        blocks(n, G, [&](size_t i, size_t e) { std::vector<Box> oc, ic; for (; i < e; ++i) {
            const Box b{ B->box()[i].x1, B->box()[i].y1, B->box()[i].x2, B->box()[i].y2 }, q{ b.x1 - w, b.y1 - w, b.x2 + w, b.y2 + w };
            oc.clear(); ic.clear();
            query(A.box(), A.grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) { const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q); if (okb(x)) oc.push_back(x); });
            if (oc.empty()) continue;
            if (oc.size() == 1) {        // the usual case: every margin is 0 or long enough
                const int64_t m[4] = { b.x1 - oc[0].x1, b.y1 - oc[0].y1, oc[0].x2 - b.x2, oc[0].y2 - b.y2 };
                bool ok = true; for (int64_t x : m) ok = ok && (x == 0 || x >= d);
                if (ok) continue;
            }
            query(B->box(), B->grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) { const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q); if (okb(x)) ic.push_back(x); });
            margins(b, oc, ic, d, part[i / G]);
        } });
        return runs_union(part);
    }
    if (op == D_SPACE) {
        const size_t n = A.box().size(); std::vector<RunPart> part((n + G - 1) / G);
        blocks(n, G, [&](size_t i, size_t e) { RunPart& p = part[i / G]; std::vector<Col> right, above; for (; i < e; ++i) {
            const B32& a = A.box()[i]; right.clear(); above.clear();
            query(A.box(), A.grid, a.x1, a.y1, a.x2 + d - 1, a.y2 + d - 1, [&](uint32_t, const B32& b) {
                const int64_t y1 = std::max(a.y1, b.y1), y2 = std::min(a.y2, b.y2), x1 = std::max(a.x1, b.x1), x2 = std::min(a.x2, b.x2);
                if (y1 < y2) { if (b.x1 >= a.x2) right.push_back(Col{ y1, y2, b.x1 }); }
                else if (x1 < x2 && b.y1 >= a.y2) above.push_back(Col{ x1, x2, b.y1 });
            });
            gaps(a, 0, right, p.h); gaps(a, 1, above, p.v);
        } });
        return runs_union(part);
    }
    // WIDTH: the maximal x intervals are the boxes; the maximal y intervals need a merge along y.
    // Giant polygons (>= kBigPolygon boxes, e.g. a whole power mesh) are merged in parallel via
    // merge_big on the caller thread before the per-polygon parallel loop.
    const std::vector<size_t> cut = even(A.npoly(), [&](size_t q) { return A.at(q); });
    std::vector<RunPart> part(cut.size() - 1);
    std::vector<size_t> big_q;
    if (A.box().size() >= kBigPolygon) {
        for (size_t q = 0; q < A.npoly(); ++q)
            if (A.at(q + 1) - A.at(q) >= kBigPolygon) big_q.push_back(q);
    }
    RunPart big_part;
    for (size_t q : big_q) {
        const uint32_t a = A.at(q), z = A.at(q + 1), m = z - a;
        Boxes t; t.resize(m);
        Raw<uint32_t> id; id.resize(m);
        std::vector<std::vector<B32>> hparts((m + 65535u) / 65536u);
        blocks(m, 1u << 16, [&](size_t i, size_t e) {
            auto& hp = hparts[i >> 16];
            for (; i < e; ++i) {
                const B32& b = A.box()[a + i];
                if ((int64_t)b.x2 - b.x1 < d) hp.push_back(b);
                t[i] = B32{ b.y1, b.x1, b.y2, b.x2 };
                id[i] = (uint32_t)i;
            }
        });
        for (auto& hp : hparts) big_part.h.insert(big_part.h.end(), hp.begin(), hp.end());
        auto r = merge_big(t, id.data(), m);
        for (auto& b : r) if ((int64_t)b.x2 - b.x1 < d) big_part.v.push_back(B32{ b.y1, b.x1, b.y2, b.x2 });
    }
    par_for(part.size(), true, 1, [&](size_t j) {
        size_t q = cut[j]; const size_t e = cut[j + 1]; RunPart& p = part[j]; std::vector<B32> t, r;
        for (; q < e; ++q) {
            const uint32_t a = A.at(q), z = A.at(q + 1);
            if (z - a >= kBigPolygon) continue;
            if (z - a == 1) { const B32& b = A.box()[a]; if ((int64_t)b.x2 - b.x1 < d || (int64_t)b.y2 - b.y1 < d) p.h.push_back(b); continue; }
            t.clear(); r.clear();
            for (uint32_t k = a; k < z; ++k) { const B32& b = A.box()[k]; if ((int64_t)b.x2 - b.x1 < d) p.h.push_back(b); t.push_back(B32{ b.y1, b.x1, b.y2, b.x2 }); }
            merge_boxes(t.data(), t.size(), r);
            for (auto& b : r) if ((int64_t)b.x2 - b.x1 < d) p.v.push_back(B32{ b.y1, b.x1, b.y2, b.x2 });
        }
    });
    if (!big_part.h.empty() || !big_part.v.empty()) part.push_back(std::move(big_part));
    return runs_union(part);
}

Result grow_op(const FlatMerged& A, int64_t d) {
    {
        Result gr;
        if (gpu_grow_op(A, d, gr)) return gr;
    }
    Boxes r; r.resize(A.box().size());
    blocks(r.size(), 1u << 16, [&](size_t i, size_t e) { for (; i < e; ++i) { const B32& b = A.box()[i]; r[i] = B32{ (int32_t)(b.x1 - d), (int32_t)(b.y1 - d), (int32_t)(b.x2 + d), (int32_t)(b.y2 + d) }; } });
    Result res; res.add(std::move(r)); return res;
}

Result shrink_op(const FlatMerged& A, int64_t d) {
    {
        Result gr;
        if (gpu_shrink_op(A, d, gr)) return gr;
    }
    // a square is a horizontal segment plus a vertical one, and so is the erosion by it: maximal x
    // intervals lose d at both ends, then the maximal y intervals of what is left do.
    // Giant polygons (>= kBigPolygon) use parallel merge_big on the main thread.
    const std::vector<size_t> cut = even(A.npoly(), [&](size_t q) { return A.at(q); });
    std::vector<std::pair<size_t, std::vector<B32>>> big_res;
    if (A.box().size() >= kBigPolygon) {
        for (size_t q = 0; q < A.npoly(); ++q) {
            const uint32_t a = A.at(q), z = A.at(q + 1);
            if (z - a < kBigPolygon) continue;
            Boxes t; t.reserve(z - a);
            for (uint32_t k = a; k < z; ++k) {
                const B32& b = A.box()[k];
                if (b.x1 + d < b.x2 - d) t.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) });
            }
            if (t.empty()) continue;
            Raw<uint32_t> id; id.resize(t.size());
            blocks(t.size(), 1u << 16, [&](size_t i, size_t e) { for (; i < e; ++i) id[i] = (uint32_t)i; });
            auto r = merge_big(t, id.data(), t.size());
            std::vector<B32> out; out.reserve(r.size());
            for (auto& b : r) if (b.x1 + d < b.x2 - d) out.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) });
            big_res.push_back({ q, std::move(out) });
        }
    }
    Result res = gather(cut.size() - 1, 1, [&](size_t j, size_t, std::vector<B32>& o) {
        std::vector<B32> t, r; size_t q = cut[j]; const size_t e = cut[j + 1];
        for (; q < e; ++q) {
            const uint32_t a = A.at(q), z = A.at(q + 1);
            if (z - a >= kBigPolygon) continue;
            t.clear(); r.clear();
            for (uint32_t k = a; k < z; ++k) { const B32& b = A.box()[k]; if (b.x1 + d < b.x2 - d) t.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) }); }
            if (t.empty()) continue;
            merge_boxes(t.data(), t.size(), r);
            for (auto& b : r) if (b.x1 + d < b.x2 - d) o.push_back(B32{ b.y1, (int32_t)(b.x1 + d), b.y2, (int32_t)(b.x2 - d) });
        }
    });
    for (auto& br : big_res) {
        if (!br.second.empty()) {
            Boxes bx; bx.resize(br.second.size());
            std::memcpy(bx.data(), br.second.data(), br.second.size() * sizeof(B32));
            res.add(std::move(bx));
        }
    }
    return res;
}

}  // namespace flat
}  // namespace hb
