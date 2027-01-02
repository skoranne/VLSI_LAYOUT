#pragma once
// region_split.hpp -- shared parts of the rectilinear scanlines (hier_engine.cpp region_op,
// hier_topo.cpp dimensional rows): gap decomposition, the incremental active set, parallel sort.
//
// Cost.  A scanline pays (event rows) x (boxes on the sweep line).  A task of the hierarchical
// engines holds a few thousand boxes that are spread over a wide row of the chip, so every row
// paid for all of them although only a few interact.  Boxes separated by an empty column or row
// at least `gap` wide are independent, so the set is first cut along such gaps, alternately in x
// and y, and every piece is swept alone.  The canonical form (maximal x intervals, coalesced
// upwards while they stay equal) is made of touching boxes only, hence it is the union of the
// canonical forms of the pieces: the result is identical, only the order needs a final sort.
#include "hier_engine.hpp"
#include "thread_count.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <condition_variable>
#ifdef __GLIBC__
#include <malloc.h>
#elif defined(__APPLE__)
#include <malloc/malloc.h>
#endif
#include <thread>
#include <utility>
#include <vector>

namespace hb {
namespace detail {

// a box and the operand it comes from (0: A, 1: B)
struct TBox { int64_t x1, y1, x2, y2; uint8_t w; };

}  // namespace detail
// appends the canonical boxes of [b, e) (one operand, w = 0) to out, on the calling thread
void sweep_merge(detail::TBox* b, detail::TBox* e, std::vector<Box>& out);
namespace detail {

// Calls leaf(b, e) on pieces of [b, e) such that boxes of different pieces are at least `gap`
// (>= 1) apart in x or in y.  fresh: neither axis has been tried on this set.  depth bounds the
// work of adversarial nestings that give up one box per level.
template <class Leaf> void gap_split(TBox* b, TBox* e, int64_t gap, int axis, bool fresh, int depth, Leaf& leaf) {
    for (int t = 0; t < (fresh ? 2 : 1) && e - b > 32 && depth < 24; ++t, axis ^= 1) {
        if (axis == 0) std::sort(b, e, [](const TBox& p, const TBox& q) { return p.x1 < q.x1; });
        else std::sort(b, e, [](const TBox& p, const TBox& q) { return p.y1 < q.y1; });
        TBox* s = b; bool cut = false;
        int64_t hi = axis == 0 ? b->x2 : b->y2;
        for (TBox* p = b + 1; p < e; ++p) {
            const int64_t lo = axis == 0 ? p->x1 : p->y1, h = axis == 0 ? p->x2 : p->y2;
            if (lo - hi >= gap) { gap_split(s, p, gap, axis ^ 1, false, depth + 1, leaf); s = p; cut = true; hi = h; }
            else if (h > hi) hi = h;
        }
        if (cut) { gap_split(s, e, gap, axis ^ 1, false, depth + 1, leaf); return; }
    }
    leaf(b, e);
}

typedef std::vector<std::pair<int64_t, int64_t>> IvList;
// The boxes of one operand that cross the sweep line, kept sorted by x1 between rows, and their
// merged intervals (touching intervals join), recomputed only when the set has changed.
struct ActiveSet {
    struct E { int64_t x1, x2, y2; };
    std::vector<E> v; IvList iv; bool dirty = false; int64_t ymin = INT64_MAX; size_t old = 0;
    void clear() { v.clear(); iv.clear(); dirty = false; ymin = INT64_MAX; }
    void begin(int64_t y) {                      // drop what ends at or below y
        if (ymin <= y) {
            size_t k = 0; ymin = INT64_MAX;
            for (size_t i = 0; i < v.size(); ++i) if (v[i].y2 > y) { ymin = std::min(ymin, v[i].y2); v[k++] = v[i]; }
            v.resize(k); dirty = true;
        }
        old = v.size();
    }
    void add(const TBox& b) { v.push_back(E{ b.x1, b.x2, b.y2 }); ymin = std::min(ymin, b.y2); dirty = true; }
    const IvList& end() {
        if (!dirty) return iv;
        dirty = false;
        auto lt = [](const E& p, const E& q) { return p.x1 < q.x1; };
        if (v.size() - old > 4) { std::sort(v.begin() + (long)old, v.end(), lt); std::inplace_merge(v.begin(), v.begin() + (long)old, v.end(), lt); }
        else for (size_t i = old; i < v.size(); ++i) {
            const E x = v[i]; size_t j = i;
            for (; j > 0 && v[j - 1].x1 > x.x1; --j) v[j] = v[j - 1];
            v[j] = x;
        }
        iv.clear();
        for (const E& x : v) {
            if (!iv.empty() && x.x1 <= iv.back().second) iv.back().second = std::max(iv.back().second, x.x2);
            else iv.push_back({ x.x1, x.x2 });
        }
        return iv;
    }
};
// Sweep [b, e) upwards: row(y1, y2, ivA, ivB) for every elementary band between two consecutive
// event rows (bands without any box included).  Sorts [b, e) by y1.
struct RowSweep {
    ActiveSet s[2]; std::vector<int64_t> ys;
    template <class Row> void run(TBox* b, TBox* e, Row&& row) {
        std::sort(b, e, [](const TBox& p, const TBox& q) { return p.y1 < q.y1; });
        ys.clear(); ys.reserve(2 * (size_t)(e - b));
        for (TBox* p = b; p < e; ++p) { ys.push_back(p->y1); ys.push_back(p->y2); }
        std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        s[0].clear(); s[1].clear();
        for (size_t i = 0; i + 1 < ys.size(); ++i) {
            const int64_t y = ys[i];
            s[0].begin(y); s[1].begin(y);
            for (; b < e && b->y1 <= y; ++b) s[b->w].add(*b);
            const IvList& a = s[0].end(); const IvList& c = s[1].end();
            row(y, ys[i + 1], a, c);
        }
    }
};

// Threads leave what they free in arenas of their own, which the system never sees again.
inline void trim_heap() {
#ifdef __GLIBC__
    malloc_trim(0);
#elif defined(__APPLE__)
    malloc_zone_pressure_relief(nullptr, 0);
#endif
}

// Exact per-box digest matching Fortran PrintLayerDigest (controlparser.f90).
struct BoxDigest {
    int64_t n = 0;
    int64_t area = 0;
    uint64_t hsum = 0;
    uint64_t hxor = 0;
    inline void add(int32_t x1_32, int32_t y1_32, int32_t x2_32, int32_t y2_32) {
        constexpr uint64_t M32 = 0xFFFFFFFFULL, M48 = 0xFFFFFFFFFFFFULL;
        const int64_t x1 = x1_32, y1 = y1_32, x2 = x2_32, y2 = y2_32;
        ++n;
        area += (x2 - x1) * (y2 - y1);
        uint64_t h = ((uint64_t)(x1 * 73856093LL)) & M32;
        h = ((h ^ (uint64_t)(y1 * 19349663LL)) * 83492791ULL) & M32;
        h = ((h ^ (uint64_t)(x2 * 2654435761LL)) * 40503ULL) & M32;
        h = (h ^ (uint64_t)(y2 * 2246822519LL)) & M32;
        h = ((h ^ (h >> 15)) * 668265263ULL) & M32;
        h = h ^ (h >> 13);
        hsum = (hsum + h) & M48;
        hxor ^= h;
    }
    inline void merge(const BoxDigest& o) {
        constexpr uint64_t M48 = 0xFFFFFFFFFFFFULL;
        n += o.n;
        area += o.area;
        hsum = (hsum + o.hsum) & M48;
        hxor ^= o.hxor;
    }
};

// true while the thread evaluates one of many parallel tasks: nested loops stay sequential
inline bool& in_worker() { static thread_local bool f = false; return f; }
struct WorkerScope { bool old; WorkerScope() : old(in_worker()) { in_worker() = true; } ~WorkerScope() { in_worker() = old; } };
inline int engine_threads() {
    static const int n = [] { const char* e = getenv("HIERBOOL_THREADS"); const int t = e ? atoi(e) : default_threads();
                              return std::max(1, std::min(t, 64)); }();
    return n;
}
// sort [b, e): chunks sorted in threads, then merged pairwise (large inputs only)
template <class It, class Cmp> void par_sort(It b, It e, Cmp cmp) {
    const size_t n = (size_t)(e - b);
    const size_t T = std::min<size_t>((size_t)engine_threads(), 16);
    if (n < (1u << 17) || T < 2 || in_worker()) { std::sort(b, e, cmp); return; }
    std::vector<size_t> cut(T + 1);
    for (size_t i = 0; i <= T; ++i) cut[i] = n * i / T;
    {
        std::vector<std::thread> th;
        for (size_t i = 1; i < T; ++i) th.emplace_back([&, i] { std::sort(b + (long)cut[i], b + (long)cut[i + 1], cmp); });
        std::sort(b + (long)cut[0], b + (long)cut[1], cmp);
        for (auto& t : th) t.join();
    }
    for (size_t w = 1; w < T; w *= 2) {
        std::vector<std::thread> th;
        for (size_t i = 0; i + w < T; i += 2 * w)
            th.emplace_back([&, i] { std::inplace_merge(b + (long)cut[i], b + (long)cut[i + w], b + (long)cut[std::min(T, i + 2 * w)], cmp); });
        for (auto& t : th) t.join();
    }
}

// Threads that wait for the next loop.  A deck runs hundreds of short loops, and starting two dozen
// threads costs a millisecond each time.  They are never joined: the object is left behind on exit,
// and a forked child, which has none of them, runs its loops in the caller alone.
class Pool {
public:
    static Pool& get() { static Pool* p = new Pool; return *p; }
    // fn(arg) in the caller and in up to `helpers` other threads; back when all of them are done
    void run(int helpers, void (*fn)(void*), void* arg) {
        Job j{ fn, arg, helpers, 0 };
        {
            std::lock_guard<std::mutex> lk(mu_);
            const int want = std::min(engine_threads() - 1, busy_ + helpers);
            for (; made_ < want; ++made_) std::thread([this] { loop(); }).detach();
            q_.push_back(&j);
        }
        if (helpers > 1) wake_.notify_all(); else wake_.notify_one();
        fn(arg);
        std::unique_lock<std::mutex> lk(mu_);
        q_.erase(std::find(q_.begin(), q_.end(), &j));           // who has not come yet is not needed
        done_.wait(lk, [&] { return j.running == 0; });
    }
private:
    struct Job { void (*fn)(void*); void* arg; int free, running; };
    void loop() {
        std::unique_lock<std::mutex> lk(mu_);
        for (;;) {
            Job* j = nullptr; for (Job* x : q_) if (x->free > 0) { j = x; break; }
            if (!j) { wake_.wait(lk); continue; }
            --j->free; ++j->running; ++busy_; lk.unlock();
            j->fn(j->arg);
            lk.lock(); --busy_; if (--j->running == 0) done_.notify_all();
        }
    }
    std::mutex mu_; std::condition_variable wake_, done_; std::vector<Job*> q_; int made_ = 0, busy_ = 0;
};

// f(0) .. f(n-1) in threads, `grain` at a time (sequential inside a worker, or when there is one piece)
template <class Fn> void par_for(size_t n, bool par, size_t grain, Fn&& f) {
    const int nt = (int)std::min<size_t>((size_t)engine_threads(), (n + grain - 1) / std::max<size_t>(1, grain));
    if (!par || nt <= 1 || in_worker()) { for (size_t i = 0; i < n; ++i) f(i); return; }
    std::atomic<size_t> nx(0); std::exception_ptr ep; std::mutex mu;
    auto work = [&] {
        WorkerScope ws;
        try {
            for (;;) { const size_t i0 = nx.fetch_add(grain); if (i0 >= n) break; for (size_t i = i0; i < std::min(n, i0 + grain); ++i) f(i); }
        } catch (...) { std::lock_guard<std::mutex> lk(mu); if (!ep) ep = std::current_exception(); nx = n; }
    };
    Pool::get().run(nt - 1, [](void* w) { (*(decltype(work)*)w)(); }, &work);
    if (ep) std::rethrow_exception(ep);
}

// Square tiles over a flat box set, and for every tile the boxes whose closed extent grown by
// `reach` meets it.  Used by the flat kernels whose result at a point depends on a bounded
// neighbourhood only (dimensional runs shorter than the threshold, contact of two boxes).
struct Tiles {
    int64_t ox = 0, oy = 0, side = 1, nx = 1, ny = 1;
    std::vector<uint64_t> off;          // boxes of tile t: idx[off[t] .. off[t+1])
    std::vector<uint32_t> idx;
    size_t count() const { return (size_t)(nx * ny); }
    Box tile(size_t t) const {          // half-open
        const int64_t i = (int64_t)t % nx, j = (int64_t)t / nx;
        return Box{ ox + i * side, oy + j * side, ox + (i + 1) * side, oy + (j + 1) * side };
    }
    template <class At> void build(size_t n, At&& at, int64_t reach, size_t per_tile) {
        const size_t G = 1u << 15, ng = (n + G - 1) / G;
        std::vector<Box> hs(ng);
        par_for(ng, true, 1, [&](size_t g) { Box h = at(g * G); for (size_t i = g * G; i < std::min(n, (g + 1) * G); ++i) h = hull(h, at(i)); hs[g] = h; });
        Box h = n ? hs[0] : Box{}; for (auto& x : hs) h = hull(h, x);
        ox = h.x1 - reach; oy = h.y1 - reach;
        const double w = (double)(h.x2 - h.x1) + 2.0 * (double)reach + 1, ht = (double)(h.y2 - h.y1) + 2.0 * (double)reach + 1;
        side = std::max<int64_t>(1 + 2 * reach, (int64_t)std::ceil(std::sqrt(w * ht / ((double)n / (double)per_tile + 1))));
        auto span = [&](const Box& b, int64_t& i0, int64_t& i1, int64_t& j0, int64_t& j1) {
            i0 = (b.x1 - reach - ox) / side; i1 = (b.x2 + reach - ox) / side; j0 = (b.y1 - reach - oy) / side; j1 = (b.y2 + reach - oy) / side; };
        std::vector<std::vector<uint32_t>> cnt;
        const size_t P = std::min<size_t>(ng ? ng : 1, (size_t)engine_threads());       // contiguous parts, so idx is in box order
        for (;; side *= 2) {            // long boxes cross many tiles: coarser until that is bounded
            nx = (int64_t)(w / (double)side) + 1; ny = (int64_t)(ht / (double)side) + 1;
            std::atomic<uint64_t> tot(0);
            cnt.assign(P, std::vector<uint32_t>());
            par_for(P, true, 1, [&](size_t p) {
                std::vector<uint32_t>& c = cnt[p]; c.assign(count(), 0); uint64_t k = 0;
                for (size_t i = n * p / P; i < n * (p + 1) / P; ++i) {
                    int64_t i0, i1, j0, j1; span(at(i), i0, i1, j0, j1);
                    k += (uint64_t)((i1 - i0 + 1) * (j1 - j0 + 1));
                    if (k > 16 * (uint64_t)n + 100000) break;                             // given up on this size
                    for (int64_t j = j0; j <= j1; ++j) for (int64_t x = i0; x <= i1; ++x) ++c[(size_t)(j * nx + x)];
                }
                tot += k;
            });
            if (tot <= 6 * (uint64_t)n + 100000 || nx * ny <= 1) break;
        }
        off.assign(count() + 1, 0);
        uint64_t o = 0;
        std::vector<std::vector<uint64_t>> at0(P, std::vector<uint64_t>(count()));
        for (size_t t = 0; t < count(); ++t) { off[t] = o; for (size_t p = 0; p < P; ++p) { at0[p][t] = o; o += cnt[p][t]; } }
        off[count()] = o;
        idx.resize(o);
        par_for(P, true, 1, [&](size_t p) {
            std::vector<uint64_t>& c = at0[p];
            for (size_t i = n * p / P; i < n * (p + 1) / P; ++i) {
                int64_t i0, i1, j0, j1; span(at(i), i0, i1, j0, j1);
                for (int64_t j = j0; j <= j1; ++j) for (int64_t x = i0; x <= i1; ++x) idx[c[(size_t)(j * nx + x)]++] = (uint32_t)i;
            }
        });
    }
};

}  // namespace detail
}  // namespace hb
