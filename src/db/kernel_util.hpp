#pragma once
// kernel_util.hpp -- what the operations on flat box lists share (flat_kernel.cpp, box_select.cpp):
// loops over blocks, the collection of the results, and lookups in a grid.
#include "flat_kernel.hpp"
#include "region_split.hpp"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cstring>
#include <mutex>

#include <sys/mman.h>

namespace hb {
namespace flat {
using namespace detail;

// Where the threads of an operation put their boxes.  A task writes to a buffer of its thread and
// hands it in when it is done; the boxes are packed into slabs, each filled by one thread.  Tasks
// are taken in order, so a slab holds neighbouring pieces and is free again soon in copy_to.
class Sink {
public:
    explicit Sink(size_t tasks) : at_(tasks) {}
    static std::vector<B32>& buffer() { static thread_local std::vector<B32> b; b.clear(); return b; }
    void put(size_t task, const std::vector<B32>& b) {
        if (b.empty()) return;
        const size_t n = b.size(); std::shared_ptr<Slab> s;
        { std::lock_guard<std::mutex> lk(mu_); for (auto& x : open_) if (x->n + n <= x->cap) { s = std::move(x); x = std::move(open_.back()); open_.pop_back(); break; } }
        if (!s) s = std::make_shared<Slab>(std::max(n, kSlab));
        B32* p = s->p + s->n; std::memcpy(p, b.data(), n * sizeof(B32)); s->n += n;
        at_[task] = Result::Piece{ p, n, s };
        if (s->cap - s->n >= kSlab / 8) { std::lock_guard<std::mutex> lk(mu_); open_.push_back(std::move(s)); }
    }
    Result done() {
        open_.clear(); Result r;
        for (auto& p : at_) if (p.n) { r.n_ += (int64_t)p.n; r.v_.push_back(std::move(p)); }
        at_.clear(); return r;
    }
private:
    static constexpr size_t kSlab = (size_t)1 << 18;            // 4 MB: two huge pages
    struct Slab {
        B32* p; size_t cap, n = 0;
        explicit Slab(size_t c) : cap(c) {
            void* m = mmap(nullptr, cap * sizeof(B32), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (m == MAP_FAILED) throw std::bad_alloc();
            p = (B32*)m;
        }
        ~Slab() { munmap(p, cap * sizeof(B32)); }               // back to the system at once
        Slab(const Slab&) = delete; Slab& operator=(const Slab&) = delete;
    };
    std::mutex mu_; std::vector<std::shared_ptr<Slab>> open_; std::vector<Result::Piece> at_;
};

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
// f(i0, i1, out) on pieces of [0, n)
template <class Fn> Result gather(size_t n, size_t g, Fn&& f) {
    Sink s((n + g - 1) / g);
    blocks(n, g, [&](size_t i, size_t e) { std::vector<B32>& o = Sink::buffer(); f(i, e, o); s.put(i / g, o); });
    return s.done();
}
// The cells of a grid that a closed window meets.
struct Window {
    int64_t i0 = 0, i1 = -1, j0 = 0, j1 = -1;
    Window(const Grid& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        if (g.nx == 0 || x2 < g.ox || y2 < g.oy) return;
        i0 = std::max<int64_t>(0, x1 - g.ox) >> g.shx; i1 = std::min(g.nx - 1, (x2 - g.ox) >> g.shx);
        j0 = std::max<int64_t>(0, y1 - g.oy) >> g.shy; j1 = std::min(g.ny - 1, (y2 - g.oy) >> g.shy);
    }
    int64_t cells() const { return i1 < i0 || j1 < j0 ? 0 : (i1 - i0 + 1) * (j1 - j0 + 1); }
};
// f(i, box i) once for every box of the layer that meets the closed window; only those whose first
// cell in the window lies in the rows [r0, r1), so a large window can be shared between threads
template <class V, class F> inline void query(const V& v, const Grid& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2, int64_t r0, int64_t r1, F&& f) {
    const Window w(g, x1, y1, x2, y2);
    for (int64_t j = std::max(w.j0, r0); j <= std::min(w.j1, r1 - 1); ++j) for (int64_t i = w.i0; i <= w.i1; ++i) {
        const size_t c = (size_t)(j * g.nx + i);
        for (uint32_t k = g.off[c], z = g.off[c + 1]; k < z; ++k) {
            const uint32_t q = g.idx[k]; const B32& b = v[q];
            if (b.x1 > x2 || b.x2 < x1 || b.y1 > y2 || b.y2 < y1) continue;
            // listed in several cells: taken in the first one it shares with the window
            if (std::max(w.i0, (b.x1 - g.ox) >> g.shx) != i || std::max(w.j0, (b.y1 - g.oy) >> g.shy) != j) continue;
            f(q, b);
        }
    }
}
template <class V, class F> inline void query(const V& v, const Grid& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2, F&& f) { query(v, g, x1, y1, x2, y2, 0, INT64_MAX, f); }
// f(first, last) for the lists of the cells the closed window meets, until it returns true.  A box
// may come more than once.
template <class F> inline void cells(const Grid& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2, F&& f) {
    const Window w(g, x1, y1, x2, y2);
    for (int64_t j = w.j0; j <= w.j1; ++j) for (int64_t i = w.i0; i <= w.i1; ++i) { const size_t c = (size_t)(j * g.nx + i); if (f(g.idx.data() + g.off[c], g.idx.data() + g.off[c + 1])) return; }
}
// Pieces of A[0 .. n) that look up about as many cells each: 300 straps of the top metal meet more
// boxes than a million contacts.  A box over more than wide_cells() cells is a piece by
// itself.
inline int64_t& wide_cells() { static int64_t v = 1 << 15; return v; }      // set by the tests only
struct Chunk { size_t i, e; bool wide; };
template <class V> std::vector<Chunk> chunks(const V& A, size_t n, const Grid& g) {
    const size_t G = 8192, k = (n + G - 1) / G; std::vector<std::vector<Chunk>> p(k); const int64_t lim = wide_cells();
    blocks(n, G, [&](size_t i, size_t e) {
        std::vector<Chunk>& o = p[i / G]; int64_t t = 0; size_t s = i;
        for (; i < e; ++i) {
            const B32& a = A[i]; const int64_t c = Window(g, a.x1, a.y1, a.x2, a.y2).cells();
            if (c > lim) { if (s < i) o.push_back({ s, i, false }); o.push_back({ i, i + 1, true }); s = i + 1; t = 0; continue; }
            if ((t += c + 1) > lim) { o.push_back({ s, i + 1, false }); s = i + 1; t = 0; }
        }
        if (s < e) o.push_back({ s, e, false });
    });
    std::vector<Chunk> r; for (auto& v : p) r.insert(r.end(), v.begin(), v.end());
    return r;
}
}  // namespace flat
}  // namespace hb
