// File.  : gpu_morton.cu
// Author : Sandeep Koranne (C) 2026
// Purpose: NVFORTRAN OpenMP is still slower than Thrust based sort functions
//        : once you have 1B boxes, these things matter.

// ----------------------------------------------------------------------------
// Shared by the CPU-stub and the CUDA builds: the GPU sort policy and the CPU Morton sort
// that is the fallback whenever the device must not (policy) or cannot (CUDA error, OOM)
// do a sort.
//  * magparser_gpu_sort_allowed(n): 0 if OMP_TARGET_OFFLOAD=DISABLED, MAGPARSER_GPU_SORT=0,
//    no CUDA device, or n < MAGPARSER_GPU_SORT_MIN (default 65536 elements): small sorts
//    are faster on the host than an H2D/sort/D2H round trip serialised by the sort mutex.
//  * magparser_cpu_sort_boxes_morton: stable sort by the same 64-bit Morton key as the
//    Thrust radix sort_by_key (which is stable), so the CPU fallback gives the same order.
//    Parallel stable LSD radix sort with std::thread (no OpenMP runtime dependency here);
//    the CPU key sorts (thrust_sort_u64_host / _u64_i32_host fallbacks) use it too.
//  * Memory (P3): by default the CPU key sorts are in-place MSD radix sorts (sort_kv_inplace,
//    no n-element scratch) and the box Morton sort sorts (key, position) pairs in place and
//    gathers the boxes (20 B/box peak instead of 48). Same results; MAGPARSER_SORT_INPLACE=0
//    selects the LSD radix sorts with scratch buffers.
// ----------------------------------------------------------------------------
#include <algorithm>
#include <atomic>
#include <type_traits>
#include <vector>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <string>
#include <utility>
#include <memory>
#include <thread>
#include <new>
#if defined(__linux__)
#include <sched.h>
#include <unistd.h>
#endif

namespace magparser_sortpolicy
{
    struct PBox
    {
        int32_t x1, y1, x2, y2;
    };
    inline uint64_t morton_key(const PBox &b)
    {
        uint32_t cx = (uint32_t)(((int64_t)b.x1 + b.x2) / 2) ^ 0x80000000;
        uint32_t cy = (uint32_t)(((int64_t)b.y1 + b.y2) / 2) ^ 0x80000000;
        uint64_t mx = cx;
        mx = (mx | (mx << 16)) & 0x0000FFFF0000FFFFULL;
        mx = (mx | (mx << 8)) & 0x00FF00FF00FF00FFULL;
        mx = (mx | (mx << 4)) & 0x0F0F0F0F0F0F0F0FULL;
        mx = (mx | (mx << 2)) & 0x3333333333333333ULL;
        mx = (mx | (mx << 1)) & 0x5555555555555555ULL;
        uint64_t my = cy;
        my = (my | (my << 16)) & 0x0000FFFF0000FFFFULL;
        my = (my | (my << 8)) & 0x00FF00FF00FF00FFULL;
        my = (my | (my << 4)) & 0x0F0F0F0F0F0F0F0FULL;
        my = (my | (my << 2)) & 0x3333333333333333ULL;
        my = (my | (my << 1)) & 0x5555555555555555ULL;
        return (my << 1) | mx;
    }
    inline bool env_is(const char *name, const char *val)
    {
        const char *e = std::getenv(name);
        if (!e)
            return false;
        std::string a(e), b(val);
        if (a.size() != b.size())
            return false;
        for (size_t i = 0; i < a.size(); ++i)
            if (std::tolower((unsigned char)a[i]) != std::tolower((unsigned char)b[i]))
                return false;
        return true;
    }
    // Read once (thread-safe static init); the policy is fixed for the run.
    inline bool offload_disabled()
    {
        static const bool off = env_is("OMP_TARGET_OFFLOAD", "DISABLED") || env_is("MAGPARSER_GPU_SORT", "0");
        return off;
    }
    inline int64_t gpu_sort_min()
    {
        static const int64_t m = []
        {
            const char *e = std::getenv("MAGPARSER_GPU_SORT_MIN");
            if (e && *e)
                return (int64_t)std::strtoll(e, nullptr, 10);
            return (int64_t)65536;
        }();
        return m;
    }
    // Host threads for the CPU sort: OMP_NUM_THREADS if set, else the hardware count.
    inline unsigned host_threads()
    {
        static const unsigned t = []
        {
            // Not hardware_concurrency(): glibc derives it from the calling thread's affinity
            // mask, which is a single core under OMP_PROC_BIND=TRUE.
            unsigned h = std::thread::hardware_concurrency();
#if defined(__linux__)
            long on = sysconf(_SC_NPROCESSORS_ONLN);
            if (on > 0)
                h = (unsigned)on;
#endif
            if (const char *e = std::getenv("OMP_NUM_THREADS"))
            {
                long v = std::strtol(e, nullptr, 10);
                if (v > 0)
                    h = (unsigned)v;
            }
            return std::max(1u, std::min(h, 64u));
        }();
        return t;
    }
    // Worker threads inherit the creating thread's affinity: with OMP_PROC_BIND=TRUE the
    // Fortran master is pinned to one core and every sort worker would share that core
    // (widening the mask inside an already running worker does not help: short-lived threads
    // are not rebalanced in time). So the creating thread widens its own mask to all CPUs
    // while it spawns and joins the workers, and restores it afterwards.
    struct WidenAffinity
    {
#if defined(__linux__)
        cpu_set_t saved;
        bool ok = false;
        WidenAffinity()
        {
            long ncpu = sysconf(_SC_NPROCESSORS_CONF);
            if (ncpu <= 0 || ncpu > CPU_SETSIZE || sched_getaffinity(0, sizeof(saved), &saved) != 0)
                return;
            cpu_set_t all;
            CPU_ZERO(&all);
            for (long c = 0; c < ncpu; ++c)
                CPU_SET((int)c, &all);
            ok = (sched_setaffinity(0, sizeof(all), &all) == 0); // kernel intersects with the cpuset
        }
        ~WidenAffinity()
        {
            if (ok)
                sched_setaffinity(0, sizeof(saved), &saved);
        }
#endif
    };
    // Run f(lo, hi) over [0, n) split into nt contiguous parts, one std::thread each.
    template <class F>
    void parallel_ranges(int64_t n, unsigned nt, F f)
    {
        if (nt <= 1 || n < 65536)
        {
            f((int64_t)0, n);
            return;
        }
        WidenAffinity widen;
        std::vector<std::thread> th;
        for (unsigned t = 0; t < nt; ++t)
        {
            int64_t lo = n * t / nt, hi = n * (t + 1) / nt;
            th.emplace_back([=] { f(lo, hi); });
        }
        for (auto &x : th)
            x.join();
    }
    // Parallel stable LSD radix sort on 8-bit digits. digit(rec, pass) returns the digit of
    // pass `pass` (pass 0 = least significant). Passes in which every record has the same
    // digit are skipped (Morton keys of one layer share most high bits). Stable, so the
    // result equals the Thrust radix sort / any stable sort by the same key.
    template <class T, class Dig>
    void radix_sort(T *a, int64_t n, int npass, Dig digit)
    {
        if (n <= 1)
            return;
        const unsigned nt = (n < 65536) ? 1u : host_threads();
        // new T[] (not std::vector) leaves the pages untouched: the workers fault them in.
        std::unique_ptr<T[]> buf(new T[(size_t)n]);
        T *src = a, *dst = buf.get();
        std::vector<int64_t> b(nt + 1);
        for (unsigned t = 0; t <= nt; ++t)
            b[t] = n * t / nt;
        std::vector<int64_t> cnt((size_t)nt * 256);
        WidenAffinity widen; // whole sort: all passes spawn workers
        auto run = [&](auto f)
        {
            if (nt == 1)
            {
                f(0u);
                return;
            }
            std::vector<std::thread> th;
            for (unsigned t = 0; t < nt; ++t)
                th.emplace_back(f, t);
            for (auto &x : th)
                x.join();
        };
        for (int p = 0; p < npass; ++p)
        {
            run([&](unsigned t)
                {
                    int64_t *c = &cnt[(size_t)t * 256];
                    std::fill(c, c + 256, (int64_t)0);
                    for (int64_t i = b[t]; i < b[t + 1]; ++i)
                        ++c[digit(src[i], p)]; });
            bool trivial = false;
            for (int d = 0; d < 256 && !trivial; ++d)
            {
                int64_t tot = 0;
                for (unsigned t = 0; t < nt; ++t)
                    tot += cnt[(size_t)t * 256 + d];
                trivial = (tot == n);
            }
            if (trivial)
                continue;
            int64_t run_off = 0;
            for (int d = 0; d < 256; ++d)
                for (unsigned t = 0; t < nt; ++t)
                {
                    int64_t c = cnt[(size_t)t * 256 + d];
                    cnt[(size_t)t * 256 + d] = run_off;
                    run_off += c;
                }
            run([&](unsigned t)
                {
                    int64_t *o = &cnt[(size_t)t * 256];
                    for (int64_t i = b[t]; i < b[t + 1]; ++i)
                        dst[o[digit(src[i], p)]++] = src[i]; });
            std::swap(src, dst);
        }
        if (src != a)
            run([&](unsigned t)
                { std::copy(src + b[t], src + b[t + 1], a + b[t]); });
    }
    // ---------------------------------------------------------------------------------
    // In-place MSD (American flag) radix sort of keys k[0..n), optionally carrying a parallel
    // uint32 array v[0..n): the pairs end up ordered by (k, v), both unsigned. No O(n) scratch:
    // the only extra memory is one 256-entry histogram per recursion level and a bounded small-
    // range buffer, against the n-element buffer of the LSD radix_sort above. The result is a
    // total order of the pairs, so it equals any stable sort by k of pairs whose v is the input
    // position (and, for plain keys, any sort at all).
    // Parallel: large ranges are distributed by the calling thread (histogram in parallel),
    // the resulting buckets are sorted by nt workers, largest first.
    struct NoVal
    {
    };
    template <class V>
    struct KVSort
    {
        static constexpr bool kHasV = !std::is_same<V, NoVal>::value;
        static constexpr int kTop = kHasV ? 11 : 7; // highest digit index (8-bit digits)
        uint64_t *k;
        V *v;
        // digit d of element (key, val): d >= 4 (with v) / any d (without v) are key bytes
        static inline unsigned dig(uint64_t key, uint32_t val, int d)
        {
            if (kHasV)
                return d >= 4 ? (unsigned)((key >> (8 * (d - 4))) & 0xFF) : (unsigned)((val >> (8 * d)) & 0xFF);
            return (unsigned)((key >> (8 * d)) & 0xFF);
        }
        static inline uint32_t vv(const V &x)
        {
            if constexpr (kHasV)
                return (uint32_t)x;
            else
                return 0u;
        }
        inline uint32_t val(int64_t i) const
        {
            if constexpr (kHasV)
                return (uint32_t)v[i];
            else
                return 0u;
        }
        inline void small_sort(int64_t lo, int64_t hi)
        {
            const int64_t m = hi - lo;
            if (m < 2)
                return;
            if constexpr (!kHasV)
            {
                std::sort(k + lo, k + hi);
            }
            else if (m <= 24)
            {
                for (int64_t i = lo + 1; i < hi; ++i)
                {
                    uint64_t tk = k[i];
                    V tv = v[i];
                    int64_t j = i - 1;
                    while (j >= lo && (k[j] > tk || (k[j] == tk && (uint32_t)v[j] > (uint32_t)tv)))
                    {
                        k[j + 1] = k[j];
                        v[j + 1] = v[j];
                        --j;
                    }
                    k[j + 1] = tk;
                    v[j + 1] = tv;
                }
            }
            else
            {
                std::pair<uint64_t, uint32_t> t[64]; // rec() calls this for m <= 64 only
                for (int64_t i = 0; i < m; ++i)
                    t[(size_t)i] = {k[lo + i], (uint32_t)v[lo + i]};
                std::sort(t, t + m);
                for (int64_t i = 0; i < m; ++i)
                {
                    k[lo + i] = t[(size_t)i].first;
                    v[lo + i] = (V)t[(size_t)i].second;
                }
            }
        }
        // One American-flag pass on [lo, hi) by digit d (cnt = its histogram). Fills
        // bucket boundaries bnd[0..256].
        inline void distribute(int64_t lo, int64_t hi, int d, const int64_t *cnt, int64_t *bnd)
        {
            int64_t head[256], end[256];
            int64_t p = lo;
            for (int b = 0; b < 256; ++b)
            {
                bnd[b] = p;
                head[b] = p;
                p += cnt[b];
                end[b] = p;
            }
            bnd[256] = hi;
            for (int b = 0; b < 256; ++b)
            {
                while (head[b] < end[b])
                {
                    uint64_t tk = k[head[b]];
                    V tv{};
                    if constexpr (kHasV)
                        tv = v[head[b]];
                    unsigned dd = dig(tk, vv(tv), d);
                    while (dd != (unsigned)b)
                    {
                        const int64_t q = head[dd]++;
                        std::swap(tk, k[q]);
                        if constexpr (kHasV)
                            std::swap(tv, v[q]);
                        dd = dig(tk, vv(tv), d);
                    }
                    k[head[b]] = tk;
                    if constexpr (kHasV)
                        v[head[b]] = tv;
                    ++head[b];
                }
            }
        }
        // Parallel in-place distribution of [lo, hi) by digit d (cnt = its histogram) with nt
        // threads. Each bucket's slots are claimed in blocks of KB through an atomic head; a
        // thread moves elements along swap chains through slots it owns, so no slot is touched
        // by two threads. A chain that needs a slot of an exhausted bucket (all its slots owned,
        // some by other threads) parks its element in its own start slot and records it; those
        // few misplaced elements (at most nt*KB per bucket) are exchanged afterwards.
        void distribute_par(int64_t lo, int64_t hi, int d, const int64_t *cnt, int64_t *bnd, unsigned nt)
        {
            constexpr int64_t KB = 256;
            int64_t end[256];
            std::unique_ptr<std::atomic<int64_t>[]> gh(new std::atomic<int64_t>[256]);
            int64_t p = lo;
            for (int b = 0; b < 256; ++b)
            {
                bnd[b] = p;
                gh[b].store(p, std::memory_order_relaxed);
                p += cnt[b];
                end[b] = p;
            }
            bnd[256] = hi;
            std::vector<std::vector<std::pair<int64_t, int>>> bad(nt); // (slot, slot bucket)
            auto work = [&](unsigned t)
            {
                int64_t lh[256], le[256];
                for (int b = 0; b < 256; ++b)
                    lh[b] = le[b] = 0;
                auto claim = [&](int b) -> bool
                {
                    if (gh[b].load(std::memory_order_relaxed) >= end[b])
                        return false;
                    int64_t g = gh[b].fetch_add(KB, std::memory_order_relaxed);
                    if (g >= end[b])
                        return false;
                    lh[b] = g;
                    le[b] = std::min(g + KB, end[b]);
                    return true;
                };
                int scan = (int)((t * 256u) / nt);
                while (true)
                {
                    // a bucket with an unprocessed owned slot, else claim a new block
                    int b = -1;
                    for (int j = 0; j < 256 && b < 0; ++j)
                    {
                        int c = (scan + j) & 255;
                        if (lh[c] < le[c])
                            b = c;
                    }
                    if (b < 0)
                    {
                        for (int j = 0; j < 256 && b < 0; ++j)
                        {
                            int c = (scan + j) & 255;
                            if (claim(c))
                                b = c;
                        }
                        if (b < 0)
                            break; // every slot is owned and this thread's are done
                    }
                    scan = b;
                    while (lh[b] < le[b])
                    {
                        const int64_t s0 = lh[b]++;
                        uint64_t tk = k[s0];
                        V tv{};
                        if constexpr (kHasV)
                            tv = v[s0];
                        unsigned dd = dig(tk, vv(tv), d);
                        bool parked = false;
                        while (dd != (unsigned)b)
                        {
                            if (lh[dd] == le[dd] && !claim((int)dd))
                            {
                                parked = true;
                                break;
                            }
                            const int64_t q = lh[dd]++;
                            std::swap(tk, k[q]);
                            if constexpr (kHasV)
                                std::swap(tv, v[q]);
                            dd = dig(tk, vv(tv), d);
                        }
                        k[s0] = tk;
                        if constexpr (kHasV)
                            v[s0] = tv;
                        if (parked)
                            bad[t].push_back({s0, b});
                    }
                }
            };
            {
                std::vector<std::thread> th;
                for (unsigned t = 0; t < nt; ++t)
                    th.emplace_back(work, t);
                for (auto &x : th)
                    x.join();
            }
            // exchange the parked elements: their digits are exactly the buckets of their slots
            std::vector<std::pair<int64_t, int>> all;
            for (auto &x : bad)
                all.insert(all.end(), x.begin(), x.end());
            if (all.empty())
                return;
            std::vector<uint64_t> ek(all.size());
            std::vector<V> ev(kHasV ? all.size() : 0);
            std::vector<std::vector<int64_t>> slots(256);
            for (size_t i = 0; i < all.size(); ++i)
            {
                ek[i] = k[all[i].first];
                if constexpr (kHasV)
                    ev[i] = v[all[i].first];
                slots[(size_t)all[i].second].push_back(all[i].first);
            }
            std::vector<size_t> used(256, 0);
            for (size_t i = 0; i < all.size(); ++i)
            {
                unsigned dd = dig(ek[i], kHasV ? vv(ev[i]) : 0u, d);
                if (used[dd] >= slots[dd].size())
                    std::abort(); // counting invariant broken
                const int64_t q = slots[dd][used[dd]++];
                k[q] = ek[i];
                if constexpr (kHasV)
                    v[q] = ev[i];
            }
        }
        // Serial recursive sort of [lo, hi) on digits d, d-1, ..., 0.
        void rec(int64_t lo, int64_t hi, int d)
        {
            while (true)
            {
                const int64_t m = hi - lo;
                if (m <= 64 || d < 0)
                {
                    if (d >= 0)
                        small_sort(lo, hi);
                    return;
                }
                int64_t cnt[256] = {0};
                for (int64_t i = lo; i < hi; ++i)
                    ++cnt[dig(k[i], val(i), d)];
                int nz = 0;
                for (int b = 0; b < 256; ++b)
                    nz += (cnt[b] != 0);
                if (nz == 1) // trivial digit: same range, next digit
                {
                    --d;
                    continue;
                }
                int64_t bnd[257];
                distribute(lo, hi, d, cnt, bnd);
                if (d == 0)
                    return;
                for (int b = 0; b < 256; ++b)
                    if (bnd[b + 1] - bnd[b] > 1)
                        rec(bnd[b], bnd[b + 1], d - 1);
                return;
            }
        }
    };
    template <class V>
    void sort_kv_inplace(uint64_t *k, V *v, int64_t n)
    {
        if (n <= 1)
            return;
        KVSort<V> s{k, v};
        const unsigned nt = (n < 65536) ? 1u : host_threads();
        // highest digit on which the keys differ (all-equal key digits are skipped)
        uint64_t kor = 0, kand = ~(uint64_t)0;
        uint32_t vor = 0, vand = ~(uint32_t)0;
        {
            std::vector<uint64_t> ko(nt, 0), ka(nt, ~(uint64_t)0);
            std::vector<uint32_t> vo(nt, 0), va(nt, ~(uint32_t)0);
            std::vector<std::thread> th;
            WidenAffinity widen;
            auto f = [&](unsigned t)
            {
                int64_t lo = n * t / nt, hi = n * (t + 1) / nt;
                uint64_t o = 0, a = ~(uint64_t)0;
                uint32_t o2 = 0, a2 = ~(uint32_t)0;
                for (int64_t i = lo; i < hi; ++i)
                {
                    o |= k[i];
                    a &= k[i];
                    if constexpr (KVSort<V>::kHasV)
                    {
                        o2 |= (uint32_t)v[i];
                        a2 &= (uint32_t)v[i];
                    }
                }
                ko[t] = o; ka[t] = a; vo[t] = o2; va[t] = a2;
            };
            if (nt == 1)
                f(0u);
            else
            {
                for (unsigned t = 0; t < nt; ++t)
                    th.emplace_back(f, t);
                for (auto &x : th)
                    x.join();
            }
            for (unsigned t = 0; t < nt; ++t)
            {
                kor |= ko[t]; kand &= ka[t]; vor |= vo[t]; vand &= va[t];
            }
        }
        int d0 = -1;
        {
            const uint64_t kx = kor ^ kand;
            const uint32_t vx = vor ^ vand;
            for (int d = KVSort<V>::kTop; d >= 0; --d)
            {
                bool differs;
                if (KVSort<V>::kHasV)
                    differs = d >= 4 ? ((kx >> (8 * (d - 4))) & 0xFF) != 0 : ((vx >> (8 * d)) & 0xFF) != 0;
                else
                    differs = ((kx >> (8 * d)) & 0xFF) != 0;
                if (differs)
                {
                    d0 = d;
                    break;
                }
            }
        }
        if (d0 < 0)
            return; // all pairs equal
        if (nt == 1)
        {
            s.rec(0, n, d0);
            return;
        }
        // Distribute large ranges on the calling thread until every range is small enough
        // to keep the workers balanced, then sort the ranges in parallel, largest first.
        struct Task
        {
            int64_t lo, hi;
            int d;
        };
        std::vector<Task> done, todo{{0, n, d0}};
        const int64_t cap = std::max<int64_t>(1 << 20, n / (2 * (int64_t)nt));
        WidenAffinity widen;
        while (!todo.empty())
        {
            Task t = todo.back();
            todo.pop_back();
            if (t.hi - t.lo <= cap || t.d < 0)
            {
                done.push_back(t);
                continue;
            }
            // parallel histogram of digit t.d
            std::vector<int64_t> hc((size_t)nt * 256, 0);
            {
                std::vector<std::thread> th;
                const int64_t m = t.hi - t.lo;
                for (unsigned w = 0; w < nt; ++w)
                    th.emplace_back([&, w]
                                    {
                                        int64_t a = t.lo + m * w / nt, b = t.lo + m * (w + 1) / nt;
                                        int64_t *c = &hc[(size_t)w * 256];
                                        for (int64_t i = a; i < b; ++i)
                                            ++c[KVSort<V>::dig(k[i], s.val(i), t.d)]; });
                for (auto &x : th)
                    x.join();
            }
            int64_t cnt[256] = {0};
            int nz = 0;
            for (int b = 0; b < 256; ++b)
            {
                for (unsigned w = 0; w < nt; ++w)
                    cnt[b] += hc[(size_t)w * 256 + b];
                nz += (cnt[b] != 0);
            }
            if (nz == 1)
            {
                if (t.d > 0)
                    todo.push_back({t.lo, t.hi, t.d - 1});
                continue;
            }
            int64_t bnd[257];
            s.distribute_par(t.lo, t.hi, t.d, cnt, bnd, nt);
            if (t.d == 0)
                continue;
            for (int b = 0; b < 256; ++b)
                if (bnd[b + 1] - bnd[b] > 1)
                    todo.push_back({bnd[b], bnd[b + 1], t.d - 1});
        }
        std::sort(done.begin(), done.end(), [](const Task &a, const Task &b)
                  { return a.hi - a.lo > b.hi - b.lo; });
        std::atomic<size_t> next{0};
        std::vector<std::thread> th;
        for (unsigned w = 0; w < nt; ++w)
            th.emplace_back([&]
                            {
                                for (size_t i; (i = next.fetch_add(1)) < done.size();)
                                    s.rec(done[i].lo, done[i].hi, done[i].d); });
        for (auto &x : th)
            x.join();
    }
    // MAGPARSER_SORT_INPLACE=0: the LSD radix sorts with an n-element scratch buffer (the
    // pre-P3 behaviour, for A/B timing). Default: the in-place MSD sorts above. Same results.
    inline bool sort_inplace()
    {
        static const bool on = !env_is("MAGPARSER_SORT_INPLACE", "0");
        return on;
    }
    inline void sort_u64(uint64_t *k, int64_t n)
    {
        if (n < 65536)
        {
            std::sort(k, k + n);
            return;
        }
        if (sort_inplace())
        {
            sort_kv_inplace<NoVal>(k, (NoVal *)nullptr, n);
            return;
        }
        radix_sort(k, n, 8, [](uint64_t v, int p)
                   { return (unsigned)((v >> (8 * p)) & 0xFF); });
    }
    // Lexicographic (key, value) with value compared as signed int32 (std::pair order).
    inline void sort_u64_i32(uint64_t *k, int32_t *v, int64_t n)
    {
        if (sort_inplace())
        {
            // signed int32 order = unsigned order of the value with its sign bit flipped
            uint32_t *u = reinterpret_cast<uint32_t *>(v);
            const unsigned nt = host_threads();
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { for (int64_t i = lo; i < hi; ++i) u[i] ^= 0x80000000u; });
            sort_kv_inplace<uint32_t>(k, u, n);
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { for (int64_t i = lo; i < hi; ++i) u[i] ^= 0x80000000u; });
            return;
        }
        struct KV
        {
            uint64_t k;
            int32_t v;
        };
        const unsigned nt = host_threads();
        std::unique_ptr<KV[]> r(new KV[(size_t)n]);
        parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                        { for (int64_t i = lo; i < hi; ++i) r[(size_t)i] = KV{k[i], v[i]}; });
        radix_sort(r.get(), n, 12, [](const KV &x, int p)
                   {
                       if (p < 4)
                           return (unsigned)(((uint32_t)x.v ^ 0x80000000u) >> (8 * p)) & 0xFFu;
                       return (unsigned)((x.k >> (8 * (p - 4))) & 0xFF); });
        parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                        { for (int64_t i = lo; i < hi; ++i) { k[i] = r[(size_t)i].k; v[i] = r[(size_t)i].v; } });
    }
    // Stable Morton sort of boxes (or of a 1-based permutation when perm_1based is given).
    inline void sort_boxes_morton(PBox *boxes, int64_t n, int64_t *perm_1based)
    {
        if (n <= 1)
        {
            if (n == 1 && perm_1based)
                perm_1based[0] = 1;
            return;
        }
        const unsigned nt = host_threads();
        auto kdig = [](uint64_t k, int p)
        { return (unsigned)((k >> (8 * p)) & 0xFF); };
        if (perm_1based)
        {
            struct KI
            {
                uint64_t k;
                int64_t i;
            };
            std::unique_ptr<KI[]> r(new KI[(size_t)n]);
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { for (int64_t i = lo; i < hi; ++i) r[(size_t)i] = KI{morton_key(boxes[i]), i + 1}; });
            radix_sort(r.get(), n, 8, [&](const KI &x, int p)
                       { return kdig(x.k, p); });
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { for (int64_t i = lo; i < hi; ++i) perm_1based[i] = r[(size_t)i].i; });
            return;
        }
        if (sort_inplace() && n < ((int64_t)1 << 32))
        {
            // Stable by key = total order of (key, input position): sort keys + uint32
            // positions in place (12 B/box), then gather the boxes (positions + a box copy,
            // 20 B/box), against 48 B/box for the (key, box) records and their radix buffer.
            std::unique_ptr<uint32_t[]> pos(new uint32_t[(size_t)n]);
            {
                std::unique_ptr<uint64_t[]> key(new uint64_t[(size_t)n]);
                parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                                { for (int64_t i = lo; i < hi; ++i) { key[(size_t)i] = morton_key(boxes[i]); pos[(size_t)i] = (uint32_t)i; } });
                sort_kv_inplace<uint32_t>(key.get(), pos.get(), n);
            }
            std::unique_ptr<PBox[]> out(new PBox[(size_t)n]);
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { for (int64_t i = lo; i < hi; ++i) out[(size_t)i] = boxes[pos[(size_t)i]]; });
            pos.reset();
            parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                            { std::copy(out.get() + lo, out.get() + hi, boxes + lo); });
            return;
        }
        struct KB
        {
            uint64_t k;
            PBox b;
        };
        std::unique_ptr<KB[]> r(new KB[(size_t)n]);
        parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                        { for (int64_t i = lo; i < hi; ++i) r[(size_t)i] = KB{morton_key(boxes[i]), boxes[i]}; });
        radix_sort(r.get(), n, 8, [&](const KB &x, int p)
                   { return kdig(x.k, p); });
        parallel_ranges(n, nt, [&](int64_t lo, int64_t hi)
                        { for (int64_t i = lo; i < hi; ++i) boxes[i] = r[(size_t)i].b; });
    }
} // namespace magparser_sortpolicy

// No exception may cross into Fortran: 1 = out of memory, 2 = any other C++ exception.
// The scratch array is allocated before any box is written, so on failure the boxes are untouched.
extern "C" int32_t magparser_cpu_sort_boxes_morton(void *h_boxes, int64_t n)
{
    try
    {
        magparser_sortpolicy::sort_boxes_morton((magparser_sortpolicy::PBox *)h_boxes, n, nullptr);
    }
    catch (const std::bad_alloc &)
    {
        return 1;
    }
    catch (...)
    {
        return 2;
    }
    return 0;
}
extern "C" int32_t magparser_cpu_sort_boxes_morton_indirect(void *h_boxes, int64_t *h_indices, int64_t n)
{
    try
    {
        magparser_sortpolicy::sort_boxes_morton((magparser_sortpolicy::PBox *)h_boxes, n, h_indices);
    }
    catch (const std::bad_alloc &)
    {
        return 1;
    }
    catch (...)
    {
        return 2;
    }
    return 0;
}

#ifndef USE_GPU
#include <algorithm>
#include <vector>
#include <cstdint>

extern "C"
{

    struct Box
    {
        int32_t x1, y1, x2, y2;
    };

    // Helper to compute Morton Code on CPU
    inline uint64_t compute_morton(const Box &b)
    {
        uint32_t cx = (uint32_t)(((int64_t)b.x1 + b.x2) / 2) ^ 0x80000000;
        uint32_t cy = (uint32_t)(((int64_t)b.y1 + b.y2) / 2) ^ 0x80000000;

        uint64_t mx = cx;
        mx = (mx | (mx << 16)) & 0x0000FFFF0000FFFFULL;
        mx = (mx | (mx << 8)) & 0x00FF00FF00FF00FFULL;
        mx = (mx | (mx << 4)) & 0x0F0F0F0F0F0F0F0FULL;
        mx = (mx | (mx << 2)) & 0x3333333333333333ULL;
        mx = (mx | (mx << 1)) & 0x5555555555555555ULL;

        uint64_t my = cy;
        my = (my | (my << 16)) & 0x0000FFFF0000FFFFULL;
        my = (my | (my << 8)) & 0x00FF00FF00FF00FFULL;
        my = (my | (my << 4)) & 0x0F0F0F0F0F0F0F0FULL;
        my = (my | (my << 2)) & 0x3333333333333333ULL;
        my = (my | (my << 1)) & 0x5555555555555555ULL;

        return (my << 1) | mx;
    }

    // Direct Host Sort: Sorts boxes in-place using std::sort
    void thrust_sort_boxes_direct(Box *boxes, int64_t n)
    {
        if (n <= 1)
            return;

        struct BoxWithKey
        {
            uint64_t key;
            Box box;
        };

        std::vector<BoxWithKey> temp(n);
        for (int64_t i = 0; i < n; ++i)
        {
            temp[i] = {compute_morton(boxes[i]), boxes[i]};
        }

        std::sort(temp.begin(), temp.end(), [](const BoxWithKey &a, const BoxWithKey &b)
                  { return a.key < b.key; });

        for (int64_t i = 0; i < n; ++i)
        {
            boxes[i] = temp[i].box;
        }
    }

    // Indirect Host Sort: Sorts a 1-based index array
    void thrust_sort_boxes_indirect(Box *boxes, int64_t *indices, int64_t n)
    {
        if (n <= 1)
            return;

        struct IndexWithKey
        {
            uint64_t key;
            int64_t index;
        };

        std::vector<IndexWithKey> temp(n);
        for (int64_t i = 0; i < n; ++i)
        {
            temp[i] = {compute_morton(boxes[i]), i + 1};
        }

        std::sort(temp.begin(), temp.end(), [](const IndexWithKey &a, const IndexWithKey &b)
                  { return a.key < b.key; });

        for (int64_t i = 0; i < n; ++i)
        {
            indices[i] = temp[i].index;
        }
    }

    int32_t thrust_sort_boxes_direct_host(Box *h_boxes, int64_t n)
    {
        thrust_sort_boxes_direct(h_boxes, n);
        return 0;
    }

    int32_t thrust_sort_boxes_indirect_host(Box *h_boxes, int64_t *h_indices, int64_t n)
    {
        thrust_sort_boxes_indirect(h_boxes, h_indices, n);
        return 0;
    }

    int32_t thrust_exclusive_scan_i64(const int64_t *in_arr, int64_t *out_arr, int64_t n, int64_t *total_out)
    {
#if defined(MAGPARSER_NO_CUDA_SORT)
        (void)in_arr; (void)out_arr; (void)n;
        if (total_out) *total_out = 0;
        return 1; // device pointers passed from OpenMP offload without CUDA/rocThrust: fall back to CPU
#else
        int64_t acc = 0;
        for (int64_t i = 0; i < n; ++i)
        {
            out_arr[i] = acc;
            acc += in_arr[i];
        }
        if (total_out)
            *total_out = acc;
        return 0;
#endif
    }

    // CPU-stub fallbacks for GPU trap snap-rounding / curvilinear helpers (returns nonzero -> Fortran CPU path).
    int32_t trap_gpu_sort_u64_i32(uint64_t *, int32_t *, int64_t, int32_t) { return 1; }
    int32_t trap_gpu_sort_u64_f64(uint64_t *, double *, int64_t, int32_t) { return 1; }
    int32_t trap_gpu_sort_f64(double *, int64_t) { return 1; }
    int32_t trap_gpu_sort_u64(uint64_t *, int64_t, int32_t) { return 1; }
    int32_t trap_gpu_scan_i64(const int64_t *, int64_t *, int64_t, int64_t *h_total) { if (h_total) *h_total = 0; return 1; }
    int32_t trap_gpu_runs(const uint64_t *, int64_t, uint64_t *, int64_t *, int64_t *h_nu, int64_t *h_maxrun) {
        if (h_nu) *h_nu = 0; if (h_maxrun) *h_maxrun = 0; return 1;
    }
    int32_t trap_gpu_hot_unique(uint64_t *, int64_t, int32_t, int64_t, int64_t, int64_t *h_nhot) {
        if (h_nhot) *h_nhot = 0; return 1;
    }
    int32_t trap_gpu_hot_cells(const uint64_t *, int64_t, int64_t, int64_t, int64_t, int64_t, int64_t,
                               int64_t *, int64_t *, uint64_t *, int32_t *, uint64_t *, int64_t *, int64_t *h_nhu) {
        if (h_nhu) *h_nhu = 0; return 1;
    }
    int32_t trap_gpu_frag_count(int64_t, const int64_t *, const int64_t *, const uint64_t *,
                                int64_t, int64_t, int64_t, int64_t *, int64_t *, int64_t *h_nf) {
        if (h_nf) *h_nf = 0; return 1;
    }
    int32_t trap_gpu_frag_fill(int64_t, const int64_t *, const int64_t *, const int64_t *, const int64_t *,
                               const int64_t *, const uint64_t *, const int64_t *, const int64_t *,
                               int64_t, int64_t, const int64_t *, const int64_t *, int64_t,
                               int64_t *, int64_t *, int64_t *, int64_t *, int64_t *, int64_t *, int64_t *, int64_t *h_m) {
        if (h_m) *h_m = 0; return 1;
    }
    int32_t trap_gpu_compact_d2h(const int64_t *, const int64_t *, const int64_t *, int64_t, int64_t, int64_t *) { return 1; }

    // No GPU in this build: report "unavailable" so the Fortran residency layer stays off.
    int magparser_gpu_mem_info(size_t *free_b, size_t *total_b)
    {
        *free_b = 0;
        *total_b = 0;
        return 1;
    }
}

// No device in this build: every sort runs on the host.
extern "C" int32_t magparser_gpu_sort_allowed(int64_t) { return 0; }
// Sort plain uint64 keys (CompactLayerModule: Morton/shape keys). CPU build: std::sort.
extern "C" int32_t thrust_sort_u64_host(uint64_t *h_keys, int64_t n)
{
    if (n > 1)
        magparser_sortpolicy::sort_u64(h_keys, n);
    return 0;
}
// Sort (key, value) pairs lexicographically (CompactLayerModule wide layers: Morton key +
// shape id). CPU build: sort an index permutation, then apply it.
extern "C" int32_t thrust_sort_u64_i32_host(uint64_t *h_keys, int32_t *h_vals, int64_t n)
{
    if (n > 1)
        magparser_sortpolicy::sort_u64_i32(h_keys, h_vals, n);
    return 0;
}
// NVTX range shims for the Fortran phase timers (ProfilerModule); no-ops without CUDA.
extern "C" void magparser_nvtx_push(const char *) {}
extern "C" void magparser_nvtx_pop(void) {}
extern "C" void *magparser_compact_gpu_encode(const void *, int64_t, int64_t, int32_t, int64_t *, int32_t *rc) { *rc = 1; return nullptr; }
extern "C" int32_t magparser_compact_gpu_fetch(void *, int64_t *, void *, int64_t *, int64_t *, int64_t *, int8_t *, int64_t *) { return 1; }
extern "C" void *gpu_pool_alloc(int64_t bytes) { return bytes > 0 ? std::malloc((size_t)bytes) : nullptr; }
extern "C" void gpu_pool_free(void *p) { if (p) std::free(p); }
extern "C" void gpu_pool_trim(int64_t) {}
#else
// ============================================================================
// GPU implementation (nvcc -DUSE_GPU)
//
// Performance notes (DGX Spark / GB10, CUDA 13):
//  * One process-wide non-blocking stream; Thrust runs with par_nosync on it and a caching
//    allocator, so repeated sorts/scans do not cudaMalloc/cudaFree Thrust's temp storage or
//    synchronise the whole device. Each entry point synchronises only its stream before
//    returning (results are consumed by host code / the next OpenMP kernel).
//  * Key/box/index scratch buffers are cached between calls up to
//    MAGPARSER_GPU_SCRATCH_CACHE_MB (default 2048 MB). On GB10 device memory is the same
//    LPDDR5x as host memory, so very large scratch is released after each call.
//  * Every CUDA call is checked; failures return a nonzero code (Fortran falls back to CPU).
// ============================================================================
#include <thrust/sort.h>
#include <thrust/scan.h>
#include <thrust/execution_policy.h>
#include <thrust/transform.h>
#include <thrust/sequence.h>
#include <thrust/transform_reduce.h>
#include <thrust/unique.h>
#include <thrust/count.h>
#include <thrust/copy.h>
#include <thrust/iterator/counting_iterator.h>
#include <memory>
#include <algorithm>
#include <cuda_runtime.h>
#include <stdint.h>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <new>

namespace
{
    std::mutex g_mutex;
    cudaStream_t g_stream = nullptr;
    size_t g_cache_cap = 0; // bytes; 0 = not yet read

    size_t cache_cap()
    {
        if (g_cache_cap == 0)
        {
            size_t mb = 2048;
            if (const char *e = std::getenv("MAGPARSER_GPU_SCRATCH_CACHE_MB"))
                mb = (size_t)std::strtoull(e, nullptr, 10);
            g_cache_cap = mb * (size_t)1024 * 1024 + 1; // +1 keeps it nonzero for mb == 0
        }
        return g_cache_cap - 1;
    }

    cudaStream_t stream()
    {
        if (!g_stream)
        {
            if (cudaStreamCreateWithFlags(&g_stream, cudaStreamNonBlocking) != cudaSuccess)
                g_stream = 0; // legacy default stream fallback
        }
        return g_stream;
    }

    bool g_pool_init = false;
    cudaMemPool_t g_mempool = nullptr;

    void init_mempool()
    {
        if (g_pool_init)
            return;
        g_pool_init = true;
        int dev = 0, supported = 0;
        if (cudaGetDevice(&dev) == cudaSuccess &&
            cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, dev) == cudaSuccess &&
            supported &&
            cudaDeviceGetDefaultMemPool(&g_mempool, dev) == cudaSuccess && g_mempool)
        {
            uint64_t thresh = UINT64_MAX;
            cudaMemPoolSetAttribute(g_mempool, cudaMemPoolAttrReleaseThreshold, &thresh);
        }
        else
        {
            g_mempool = nullptr;
        }
    }

    cudaError_t pool_alloc_raw(void **ptr, size_t bytes)
    {
        init_mempool();
        if (g_mempool)
            return cudaMallocAsync(ptr, bytes, stream());
        return cudaMalloc(ptr, bytes);
    }

    void pool_free_raw(void *ptr)
    {
        if (!ptr)
            return;
        if (g_mempool)
            cudaFreeAsync(ptr, stream());
        else
            cudaFree(ptr);
    }

    // Grow-only device scratch buffer, backed by stream-ordered cudaMemPool_t.
    struct Scratch
    {
        void *ptr = nullptr;
        size_t cap = 0;
        void *get(size_t bytes)
        {
            if (bytes <= cap)
                return ptr;
            release();
            if (pool_alloc_raw(&ptr, bytes) != cudaSuccess)
            {
                ptr = nullptr;
                return nullptr;
            }
            cap = bytes;
            return ptr;
        }
        void trim()
        {
            if (cap > cache_cap())
                release();
        }
        void release()
        {
            if (ptr)
                pool_free_raw(ptr);
            ptr = nullptr;
            cap = 0;
        }
    };
    Scratch g_keys, g_boxes, g_idx;

    // Thrust temporary-storage allocator backed by cudaMemPool_t + local reuse.
    struct CachedAllocator
    {
        typedef char value_type;
        std::multimap<std::ptrdiff_t, char *> free_blocks;
        std::map<char *, std::ptrdiff_t> allocated_blocks;
        char *allocate(std::ptrdiff_t n)
        {
            auto it = free_blocks.lower_bound(n);
            if (it != free_blocks.end())
            {
                char *p = it->second;
                std::ptrdiff_t sz = it->first;
                free_blocks.erase(it);
                allocated_blocks.insert(std::make_pair(p, sz));
                return p;
            }
            char *p = nullptr;
            if (pool_alloc_raw((void **)&p, (size_t)n) != cudaSuccess)
            {
                // Release cached blocks and retry once before giving up.
                trim(0);
                if (g_mempool)
                    cudaMemPoolTrimTo(g_mempool, 0);
                if (pool_alloc_raw((void **)&p, (size_t)n) != cudaSuccess)
                    throw std::bad_alloc();
            }
            allocated_blocks.insert(std::make_pair(p, n));
            return p;
        }
        void deallocate(char *p, size_t)
        {
            auto it = allocated_blocks.find(p);
            if (it == allocated_blocks.end())
                return;
            free_blocks.insert(std::make_pair(it->second, it->first));
            allocated_blocks.erase(it);
        }
        // Free cached (unused) blocks larger than `keep_max` bytes.
        void trim(size_t keep_max)
        {
            for (auto it = free_blocks.begin(); it != free_blocks.end();)
            {
                if ((size_t)it->first > keep_max)
                {
                    pool_free_raw(it->second);
                    it = free_blocks.erase(it);
                }
                else
                    ++it;
            }
        }
    };
    CachedAllocator g_alloc;

    inline auto policy() -> decltype(thrust::cuda::par_nosync(g_alloc).on(stream()))
    {
        return thrust::cuda::par_nosync(g_alloc).on(stream());
    }

    void end_call()
    {
        g_keys.trim();
        g_boxes.trim();
        g_idx.trim();
        g_alloc.trim(cache_cap());
    }

    bool is_device_pointer(const void *p)
    {
        cudaPointerAttributes a;
        if (cudaPointerGetAttributes(&a, p) != cudaSuccess)
        {
            cudaGetLastError(); // clear sticky "invalid value" for plain host pointers
            return false;
        }
        return a.type == cudaMemoryTypeDevice || a.type == cudaMemoryTypeManaged;
    }
} // namespace

extern "C"
{

    // Matches the Fortran Box type (K_COORDINATE_KIND = int32)
    struct Box
    {
        int32_t x1, y1, x2, y2;
    };

    // Functor: Calculates 64-bit Morton Code directly from the Box
    struct ComputeMorton
    {
        __host__ __device__
            uint64_t
            operator()(const Box &b) const
        {
            // Center in 64-bit math (no overflow); XOR 0x80000000 maps signed to monotone unsigned.
            uint32_t cx = (uint32_t)(((int64_t)b.x1 + b.x2) / 2) ^ 0x80000000;
            uint32_t cy = (uint32_t)(((int64_t)b.y1 + b.y2) / 2) ^ 0x80000000;

            uint64_t mx = cx;
            mx = (mx | (mx << 16)) & 0x0000FFFF0000FFFFULL;
            mx = (mx | (mx << 8)) & 0x00FF00FF00FF00FFULL;
            mx = (mx | (mx << 4)) & 0x0F0F0F0F0F0F0F0FULL;
            mx = (mx | (mx << 2)) & 0x3333333333333333ULL;
            mx = (mx | (mx << 1)) & 0x5555555555555555ULL;

            uint64_t my = cy;
            my = (my | (my << 16)) & 0x0000FFFF0000FFFFULL;
            my = (my | (my << 8)) & 0x00FF00FF00FF00FFULL;
            my = (my | (my << 4)) & 0x0F0F0F0F0F0F0F0FULL;
            my = (my | (my << 2)) & 0x3333333333333333ULL;
            my = (my | (my << 1)) & 0x5555555555555555ULL;

            return (my << 1) | mx; // Y in odd bits, X in even bits
        }
    };

    // cudaMemGetInfo for the Fortran residency budget. 0 = success.
    int magparser_gpu_mem_info(size_t *free_b, size_t *total_b)
    {
        *free_b = 0;
        *total_b = 0;
        int ndev = 0;
        if (cudaGetDeviceCount(&ndev) != cudaSuccess || ndev <= 0)
        {
            cudaGetLastError();
            return 1;
        }
        return cudaMemGetInfo(free_b, total_b) == cudaSuccess ? 0 : 2;
    }

    // ------------------------------------------------------------------------
    // DIRECT SORT on device data: physically moves the boxes (device pointer).
    // ------------------------------------------------------------------------
    void thrust_sort_boxes_direct(Box *d_boxes, int64_t n)
    {
        if (n <= 1)
            return;
        std::lock_guard<std::mutex> lk(g_mutex);
        uint64_t *d_keys = (uint64_t *)g_keys.get((size_t)n * sizeof(uint64_t));
        if (!d_keys)
        {
            std::fprintf(stderr, "thrust_sort_boxes_direct: cudaMalloc(keys) failed\n");
            return;
        }
        thrust::transform(policy(), d_boxes, d_boxes + n, d_keys, ComputeMorton());
        thrust::sort_by_key(policy(), d_keys, d_keys + n, d_boxes);
        cudaStreamSynchronize(stream());
        end_call();
    }

    // ------------------------------------------------------------------------
    // INDIRECT SORT on device data: boxes untouched, sorts a 1-based index array.
    // ------------------------------------------------------------------------
    void thrust_sort_boxes_indirect(Box *d_boxes, int64_t *d_indices, int64_t n)
    {
        if (n <= 1)
            return;
        std::lock_guard<std::mutex> lk(g_mutex);
        uint64_t *d_keys = (uint64_t *)g_keys.get((size_t)n * sizeof(uint64_t));
        if (!d_keys)
        {
            std::fprintf(stderr, "thrust_sort_boxes_indirect: cudaMalloc(keys) failed\n");
            return;
        }
        thrust::transform(policy(), d_boxes, d_boxes + n, d_keys, ComputeMorton());
        thrust::sequence(policy(), d_indices, d_indices + n, 1LL);
        thrust::sort_by_key(policy(), d_keys, d_keys + n, d_indices);
        cudaStreamSynchronize(stream());
        end_call();
    }

    // ------------------------------------------------------------------------
    // HOST-POINTER DIRECT SORT (1D copies; avoids nvfortran cuMemcpy2DAsync pitch issues).
    // Returns 0 on success, nonzero on CUDA error (caller falls back to CPU sort).
    // ------------------------------------------------------------------------
    int32_t thrust_sort_boxes_direct_host(Box *h_boxes, int64_t n)
    {
        if (n <= 1)
            return 0;
        std::lock_guard<std::mutex> lk(g_mutex);
        const size_t box_bytes = (size_t)n * sizeof(Box);
        Box *d_boxes = (Box *)g_boxes.get(box_bytes);
        if (!d_boxes)
        {
            end_call();
            return 1;
        }
        uint64_t *d_keys = (uint64_t *)g_keys.get((size_t)n * sizeof(uint64_t));
        if (!d_keys)
        {
            end_call();
            return 2;
        }
        cudaStream_t s = stream();
        if (cudaMemcpyAsync(d_boxes, h_boxes, box_bytes, cudaMemcpyHostToDevice, s) != cudaSuccess)
        {
            end_call();
            return 3;
        }
        try
        {
            thrust::transform(policy(), d_boxes, d_boxes + n, d_keys, ComputeMorton());
            thrust::sort_by_key(policy(), d_keys, d_keys + n, d_boxes);
        }
        catch (...)
        {
            cudaStreamSynchronize(s);
            end_call();
            return 6;
        }
        cudaError_t err = cudaMemcpyAsync(h_boxes, d_boxes, box_bytes, cudaMemcpyDeviceToHost, s);
        cudaError_t serr = cudaStreamSynchronize(s);
        end_call();
        if (err != cudaSuccess)
            return 4;
        return (serr == cudaSuccess) ? 0 : 5;
    }

    int32_t thrust_sort_boxes_indirect_host(Box *h_boxes, int64_t *h_indices, int64_t n)
    {
        if (n <= 1)
        {
            if (n == 1)
                h_indices[0] = 1;
            return 0;
        }
        std::lock_guard<std::mutex> lk(g_mutex);
        const size_t box_bytes = (size_t)n * sizeof(Box);
        const size_t idx_bytes = (size_t)n * sizeof(int64_t);
        Box *d_boxes = (Box *)g_boxes.get(box_bytes);
        uint64_t *d_keys = (uint64_t *)g_keys.get((size_t)n * sizeof(uint64_t));
        int64_t *d_indices = (int64_t *)g_idx.get(idx_bytes);
        if (!d_boxes || !d_keys || !d_indices)
        {
            end_call();
            return 1;
        }
        cudaStream_t s = stream();
        if (cudaMemcpyAsync(d_boxes, h_boxes, box_bytes, cudaMemcpyHostToDevice, s) != cudaSuccess)
        {
            end_call();
            return 4;
        }
        try
        {
            thrust::transform(policy(), d_boxes, d_boxes + n, d_keys, ComputeMorton());
            thrust::sequence(policy(), d_indices, d_indices + n, 1LL);
            thrust::sort_by_key(policy(), d_keys, d_keys + n, d_indices);
        }
        catch (...)
        {
            cudaStreamSynchronize(s);
            end_call();
            return 7;
        }
        cudaError_t err = cudaMemcpyAsync(h_indices, d_indices, idx_bytes, cudaMemcpyDeviceToHost, s);
        cudaError_t serr = cudaStreamSynchronize(s);
        end_call();
        if (err != cudaSuccess)
            return 5;
        return (serr == cudaSuccess) ? 0 : 6;
    }

    // ------------------------------------------------------------------------
    // DEVICE EXCLUSIVE SCAN (int64) on OpenMP device arrays (use_device_addr).
    // Total = out[n-1] + in[n-1]; both scalars come back in one stream sync.
    // ------------------------------------------------------------------------
    int32_t thrust_exclusive_scan_i64(const int64_t *d_in, int64_t *d_out, int64_t n, int64_t *h_total)
    {
        if (n <= 0)
        {
            if (h_total)
                *h_total = 0;
            return 0;
        }
        std::lock_guard<std::mutex> lk(g_mutex);
        cudaStream_t s = stream();
        int64_t last[2] = {0, 0};
        // in[n-1] must be read before a possible in-place scan overwrites it.
        if (cudaMemcpyAsync(&last[0], d_in + (n - 1), sizeof(int64_t), cudaMemcpyDeviceToHost, s) != cudaSuccess)
        {
            end_call();
            return 1;
        }
        try
        {
            thrust::exclusive_scan(policy(), d_in, d_in + n, d_out, (int64_t)0);
        }
        catch (...)
        {
            cudaStreamSynchronize(s);
            end_call();
            return 4;
        }
        if (cudaMemcpyAsync(&last[1], d_out + (n - 1), sizeof(int64_t), cudaMemcpyDeviceToHost, s) != cudaSuccess)
        {
            cudaStreamSynchronize(s);
            end_call();
            return 2;
        }
        cudaError_t serr = cudaStreamSynchronize(s);
        end_call();
        if (serr != cudaSuccess)
            return 3;
        if (h_total)
            *h_total = last[0] + last[1];
        return 0;
    }

    // Used by event_sorter.cu: true if p is device/managed memory (else stage through device).
    int magparser_is_device_pointer(const void *p)
    {
        return is_device_pointer(p) ? 1 : 0;
    }
}
// GPU sort policy (see the top of the file). The device count is probed once.
extern "C" int32_t magparser_gpu_sort_allowed(int64_t n)
{
    if (magparser_sortpolicy::offload_disabled() || n < magparser_sortpolicy::gpu_sort_min())
        return 0;
    static const int ndev = []
    {
        int d = 0;
        if (cudaGetDeviceCount(&d) != cudaSuccess)
        {
            cudaGetLastError();
            d = 0;
        }
        return d;
    }();
    return ndev > 0 ? 1 : 0;
}

// Sort plain uint64 keys on the device (CompactLayerModule: Morton/shape keys). Radix sort;
// reuses the cached key scratch buffer. Returns 0 on success (caller falls back to CPU).
static int32_t thrust_sort_u64_dev(uint64_t *h_keys, int64_t n)
{
    if (n <= 1)
        return 0;
    std::lock_guard<std::mutex> lk(g_mutex);
    const size_t bytes = (size_t)n * sizeof(uint64_t);
    uint64_t *d_keys = (uint64_t *)g_keys.get(bytes);
    if (!d_keys)
    {
        end_call();
        return 1;
    }
    cudaStream_t s = stream();
    if (cudaMemcpyAsync(d_keys, h_keys, bytes, cudaMemcpyHostToDevice, s) != cudaSuccess)
    {
        end_call();
        return 2;
    }
    try
    {
        thrust::sort(policy(), d_keys, d_keys + n);
    }
    catch (...)
    {
        cudaStreamSynchronize(s);
        end_call();
        return 3;
    }
    cudaError_t err = cudaMemcpyAsync(h_keys, d_keys, bytes, cudaMemcpyDeviceToHost, s);
    cudaError_t serr = cudaStreamSynchronize(s);
    end_call();
    if (err != cudaSuccess)
        return 4;
    return (serr == cudaSuccess) ? 0 : 5;
}

// Lexicographic (key, value) sort on the device: stable sort by value, then stable sort by
// key (two-pass LSD), so equal keys stay ordered by value. Wide compact layers only.
static int32_t thrust_sort_u64_i32_dev(uint64_t *h_keys, int32_t *h_vals, int64_t n)
{
    if (n <= 1)
        return 0;
    std::lock_guard<std::mutex> lk(g_mutex);
    const size_t kb = (size_t)n * sizeof(uint64_t), vb = (size_t)n * sizeof(int32_t);
    uint64_t *d_keys = (uint64_t *)g_keys.get(kb);
    int32_t *d_vals = (int32_t *)g_idx.get(vb);
    if (!d_keys || !d_vals)
    {
        end_call();
        return 1;
    }
    cudaStream_t s = stream();
    if (cudaMemcpyAsync(d_keys, h_keys, kb, cudaMemcpyHostToDevice, s) != cudaSuccess ||
        cudaMemcpyAsync(d_vals, h_vals, vb, cudaMemcpyHostToDevice, s) != cudaSuccess)
    {
        end_call();
        return 2;
    }
    try
    {
        thrust::stable_sort_by_key(policy(), d_vals, d_vals + n, d_keys);
        thrust::stable_sort_by_key(policy(), d_keys, d_keys + n, d_vals);
    }
    catch (...)
    {
        cudaStreamSynchronize(s);
        end_call();
        return 3;
    }
    cudaError_t e1 = cudaMemcpyAsync(h_keys, d_keys, kb, cudaMemcpyDeviceToHost, s);
    cudaError_t e2 = cudaMemcpyAsync(h_vals, d_vals, vb, cudaMemcpyDeviceToHost, s);
    cudaError_t serr = cudaStreamSynchronize(s);
    end_call();
    if (e1 != cudaSuccess || e2 != cudaSuccess)
        return 4;
    return (serr == cudaSuccess) ? 0 : 5;
}

// Public sorts: device first; when the device cannot serve the call (no memory, busy, any
// CUDA/Thrust error) the same sort runs on the host, so callers never see a failure for a
// resource problem (GB10: device memory is shared with concurrent host jobs).
extern "C" int32_t thrust_sort_u64_host(uint64_t *h_keys, int64_t n)
{
    if (n <= 1)
        return 0;
    if (magparser_gpu_sort_allowed(n) && thrust_sort_u64_dev(h_keys, n) == 0)
        return 0;
    cudaGetLastError();
    magparser_sortpolicy::sort_u64(h_keys, n);
    return 0;
}
extern "C" int32_t thrust_sort_u64_i32_host(uint64_t *h_keys, int32_t *h_vals, int64_t n)
{
    if (n <= 1)
        return 0;
    if (magparser_gpu_sort_allowed(n) && thrust_sort_u64_i32_dev(h_keys, h_vals, n) == 0)
        return 0;
    cudaGetLastError();
    magparser_sortpolicy::sort_u64_i32(h_keys, h_vals, n);
    return 0;
}

// NVTX range shims for the Fortran phase timers (ProfilerModule): header-only NVTX3,
// so nsys timelines show the same phase names as the MAGPARSER_PHASE_TIMERS log lines.
#include <nvtx3/nvToolsExt.h>
extern "C" void magparser_nvtx_push(const char *name) { nvtxRangePushA(name); }
extern "C" void magparser_nvtx_pop(void) { nvtxRangePop(); }

// Stream-ordered GPU memory pool C API (Tier 3) for Fortran/C++ device allocations.
extern "C" void *gpu_pool_alloc(int64_t bytes)
{
    if (bytes <= 0)
        return nullptr;
    void *p = nullptr;
    if (pool_alloc_raw(&p, (size_t)bytes) != cudaSuccess)
        return nullptr;
    return p;
}
extern "C" void gpu_pool_free(void *p)
{
    pool_free_raw(p);
}
extern "C" void gpu_pool_trim(int64_t keep_bytes)
{
    g_alloc.trim((size_t)(keep_bytes > 0 ? keep_bytes : 0));
    if (g_mempool)
        cudaMemPoolTrimTo(g_mempool, (size_t)(keep_bytes > 0 ? keep_bytes : 0));
}

// ============================================================================
// Any-angle snap rounding (trap_merge.f90 TrapSnapRound, GPU chain, ANYANGLE_PLAN G1):
// device-pointer primitives on OpenMP-mapped arrays (use_device_addr). No host round trip:
// every routine works in place on device memory and returns only scalars (except
// trap_gpu_compact_d2h, which delivers the final fragments). Integer-only, so the results are
// bit-identical to the CPU path. The sorts are stable LSD radix sorts, so (key, value) pairs
// whose values enter in ascending order come out in lexicographic order, exactly as
// CompactSortPairs orders them. Return 0 on success; nonzero = CUDA error / out of memory
// (the Fortran caller then falls back to the CPU path).
// Keys: hot pixel / vertex (y + 2^30) * 2^31 + (x + 2^30) < 2^62; registrations: cell id.
// ============================================================================
#include <cub/cub.cuh>
namespace trapgpu
{
    const int64_t KB = 1073741824LL, K31 = 2147483648LL;
    // device temporary from the cached allocator, released on scope exit (stream ordered)
    struct Tmp
    {
        char *p = nullptr;
        size_t n = 0;
        void *get(size_t b)
        {
            if (b == 0)
                b = 1;
            if (b > n)
            {
                if (p)
                    g_alloc.deallocate(p, n);
                p = nullptr;
                n = 0;
                p = g_alloc.allocate((std::ptrdiff_t)b);
                n = b;
            }
            return p;
        }
        ~Tmp()
        {
            if (p)
                g_alloc.deallocate(p, n);
        }
    };
    inline unsigned nblk(int64_t n)
    {
        int64_t b = (n + 255) / 256;
        if (b < 1)
            b = 1;
        if (b > 65535 * 16)
            b = 65535 * 16;
        return (unsigned)b;
    }
#define TG_FOR(i, n) for (int64_t i = (int64_t)blockIdx.x * blockDim.x + threadIdx.x; i < (n); i += (int64_t)gridDim.x * blockDim.x)
#define TG_CK(x)                    \
    do                              \
    {                               \
        if ((x) != cudaSuccess)     \
            throw std::bad_alloc(); \
    } while (0)

    template <class V>
    void sort_pairs(uint64_t *k, V *v, int64_t n, int endbit, cudaStream_t s)
    {
        if (n <= 1)
            return;
        if (n > INT32_MAX)
            throw std::bad_alloc();
        Tmp tk, tv, tt;
        cub::DoubleBuffer<uint64_t> dk(k, (uint64_t *)tk.get((size_t)n * 8));
        cub::DoubleBuffer<V> dv(v, (V *)tv.get((size_t)n * sizeof(V)));
        size_t tb = 0;
        TG_CK(cub::DeviceRadixSort::SortPairs(nullptr, tb, dk, dv, (int)n, 0, endbit, s));
        TG_CK(cub::DeviceRadixSort::SortPairs(tt.get(tb), tb, dk, dv, (int)n, 0, endbit, s));
        if (dk.Current() != k)
            TG_CK(cudaMemcpyAsync(k, dk.Current(), (size_t)n * 8, cudaMemcpyDeviceToDevice, s));
        if (dv.Current() != v)
            TG_CK(cudaMemcpyAsync(v, dv.Current(), (size_t)n * sizeof(V), cudaMemcpyDeviceToDevice, s));
        TG_CK(cudaStreamSynchronize(s));
    }
    void sort_keys(uint64_t *k, int64_t n, int endbit, cudaStream_t s)
    {
        if (n <= 1)
            return;
        if (n > INT32_MAX)
            throw std::bad_alloc();
        Tmp tk, tt;
        cub::DoubleBuffer<uint64_t> dk(k, (uint64_t *)tk.get((size_t)n * 8));
        size_t tb = 0;
        TG_CK(cub::DeviceRadixSort::SortKeys(nullptr, tb, dk, (int)n, 0, endbit, s));
        TG_CK(cub::DeviceRadixSort::SortKeys(tt.get(tb), tb, dk, (int)n, 0, endbit, s));
        if (dk.Current() != k)
            TG_CK(cudaMemcpyAsync(k, dk.Current(), (size_t)n * 8, cudaMemcpyDeviceToDevice, s));
        TG_CK(cudaStreamSynchronize(s));
    }
    void sort_keys_f64(double *k, int64_t n, cudaStream_t s)
    {
        if (n <= 1)
            return;
        if (n > INT32_MAX)
            throw std::bad_alloc();
        Tmp tk, tt;
        cub::DoubleBuffer<double> dk(k, (double *)tk.get((size_t)n * sizeof(double)));
        size_t tb = 0;
        TG_CK(cub::DeviceRadixSort::SortKeys(nullptr, tb, dk, (int)n, 0, 64, s));
        TG_CK(cub::DeviceRadixSort::SortKeys(tt.get(tb), tb, dk, (int)n, 0, 64, s));
        if (dk.Current() != k)
            TG_CK(cudaMemcpyAsync(k, dk.Current(), (size_t)n * sizeof(double), cudaMemcpyDeviceToDevice, s));
        TG_CK(cudaStreamSynchronize(s));
    }
    // out[0..n) = exclusive prefix sum of in[0..n); returns the total (synchronises)
    int64_t excl_scan(const int64_t *in, int64_t *out, int64_t n, cudaStream_t s)
    {
        if (n <= 0)
            return 0;
        if (n > INT32_MAX)
            throw std::bad_alloc();
        Tmp tt;
        size_t tb = 0;
        TG_CK(cub::DeviceScan::ExclusiveSum(nullptr, tb, in, out, (int)n, s));
        int64_t last[2] = {0, 0};
        TG_CK(cudaMemcpyAsync(&last[0], in + (n - 1), 8, cudaMemcpyDeviceToHost, s));
        TG_CK(cub::DeviceScan::ExclusiveSum(tt.get(tb), tb, in, out, (int)n, s));
        TG_CK(cudaMemcpyAsync(&last[1], out + (n - 1), 8, cudaMemcpyDeviceToHost, s));
        TG_CK(cudaStreamSynchronize(s));
        return last[0] + last[1];
    }
    int bits_for(uint64_t maxkey)
    {
        int b = 1;
        while (b < 64 && (maxkey >> b) != 0)
            ++b;
        return b;
    }

    __global__ void k_head(const uint64_t *k, int64_t n, int64_t *f)
    {
        TG_FOR(i, n) { f[i] = (i == 0 || k[i] != k[i - 1]) ? 1 : 0; }
    }
    // hot pixels: first of each run of equal keys and (band mode) its row in wlo..whi
    __global__ void k_head_win(const uint64_t *k, int64_t n, int win, int64_t wlo, int64_t whi, int64_t *f)
    {
        TG_FOR(i, n)
        {
            int64_t h = (i == 0 || k[i] != k[i - 1]) ? 1 : 0;
            if (win)
            {
                int64_t row = (int64_t)k[i] / K31 - KB;
                if (row < wlo || row > whi)
                    h = 0;
            }
            f[i] = h;
        }
    }
    __global__ void k_scatter_keys(const uint64_t *k, const int64_t *f, const int64_t *pos, int64_t n, uint64_t *out)
    {
        TG_FOR(i, n)
        {
            if (f[i])
                out[pos[i]] = k[i];
        }
    }
    // run starts (1-based positions, as run_starts in trap_merge.f90)
    __global__ void k_runs(const uint64_t *k, const int64_t *f, const int64_t *pos, int64_t n, uint64_t *ukey,
                           int64_t *ustart)
    {
        TG_FOR(i, n)
        {
            if (f[i])
            {
                ukey[pos[i]] = k[i];
                ustart[pos[i]] = i + 1;
            }
        }
    }
    __global__ void k_maxrun(const int64_t *ustart, int64_t nu, unsigned long long *mx)
    {
        TG_FOR(i, nu) { atomicMax(mx, (unsigned long long)(ustart[i + 1] - ustart[i])); }
    }
    __global__ void k_hot_decode(const uint64_t *hk, int64_t n, int64_t gs, int64_t gx0, int64_t gy0, int64_t ncx,
                                 int64_t ncy, int64_t *hpx, int64_t *hpy, uint64_t *hck, int32_t *hval)
    {
        TG_FOR(i, n)
        {
            int64_t k = (int64_t)hk[i];
            int64_t y = k / K31 - KB, x = k % K31 - KB;
            int64_t cx = (x - gx0) / gs, cy = (y - gy0) / gs; // cell_x / cell_y (truncating)
            cx = cx < 0 ? 0 : (cx > ncx - 1 ? ncx - 1 : cx);
            cy = cy < 0 ? 0 : (cy > ncy - 1 ? ncy - 1 : cy);
            hpx[i] = x;
            hpy[i] = y;
            hck[i] = (uint64_t)(cy * ncx + cx);
            hval[i] = (int32_t)(i + 1);
        }
    }
    // runs of a sorted key array: ukey[0..nu), ustart[0..nu] (1-based, ustart[nu] = n+1)
    void runs(const uint64_t *k, int64_t n, uint64_t *ukey, int64_t *ustart, int64_t *nu, int64_t *maxrun,
              cudaStream_t s)
    {
        *nu = 0;
        if (maxrun)
            *maxrun = 0;
        int64_t one = 1;
        if (n <= 0)
        {
            TG_CK(cudaMemcpyAsync(ustart, &one, 8, cudaMemcpyHostToDevice, s));
            TG_CK(cudaStreamSynchronize(s));
            return;
        }
        Tmp tf, tp, tm;
        int64_t *f = (int64_t *)tf.get((size_t)n * 8), *pos = (int64_t *)tp.get((size_t)n * 8);
        k_head<<<nblk(n), 256, 0, s>>>(k, n, f);
        int64_t m = excl_scan(f, pos, n, s);
        k_runs<<<nblk(n), 256, 0, s>>>(k, f, pos, n, ukey, ustart);
        int64_t endv = n + 1;
        TG_CK(cudaMemcpyAsync(ustart + m, &endv, 8, cudaMemcpyHostToDevice, s));
        if (maxrun)
        {
            unsigned long long *mx = (unsigned long long *)tm.get(8), h = 0;
            TG_CK(cudaMemsetAsync(mx, 0, 8, s));
            k_maxrun<<<nblk(m), 256, 0, s>>>(ustart, m, mx);
            TG_CK(cudaMemcpyAsync(&h, mx, 8, cudaMemcpyDeviceToHost, s));
            TG_CK(cudaStreamSynchronize(s));
            *maxrun = (int64_t)h;
        }
        TG_CK(cudaGetLastError());
        TG_CK(cudaStreamSynchronize(s));
        *nu = m;
    }

    // ---- fragments
    __device__ inline int64_t lower_bound_u64(const uint64_t *a, int64_t n, uint64_t v)
    {
        int64_t lo = 0, hi = n;
        while (lo < hi)
        {
            int64_t mid = lo + (hi - lo) / 2;
            if (a[mid] < v)
                lo = mid + 1;
            else
                hi = mid;
        }
        return lo;
    }
    // hits sorted by edge*2^31 + pixel: hoff[i] = first hit of edge i+1 (0-based position),
    // fcnt[i] = fragment count of edge i+1 (chain points - 1; band mode drops vertices outside)
    __global__ void k_frag_count(int64_t n, const int64_t *y1, const int64_t *y2, const uint64_t *hits, int64_t nh,
                                 int64_t wlo, int64_t whi, int64_t *hoff, int64_t *fcnt)
    {
        TG_FOR(i, n)
        {
            int64_t a = lower_bound_u64(hits, nh, (uint64_t)((i + 1) * K31));
            int64_t b = lower_bound_u64(hits, nh, (uint64_t)((i + 2) * K31));
            int64_t npt = (b - a) + ((y1[i] >= wlo && y1[i] <= whi) ? 1 : 0) + ((y2[i] >= wlo && y2[i] <= whi) ? 1 : 0);
            hoff[i] = a;
            fcnt[i] = npt - 1 > 0 ? npt - 1 : 0;
            if (i == n - 1)
                hoff[n] = nh;
        }
    }
    struct FragOut
    {
        int64_t *x1, *y1, *x2, *y2, *w;
    };
    __device__ inline void emit(FragOut G, int64_t nf, int64_t px, int64_t py, int64_t qx, int64_t qy, int64_t w)
    {
        if (py == qy)
        {
            G.x1[nf] = px < qx ? px : qx;
            G.x2[nf] = px < qx ? qx : px;
            G.y1[nf] = py;
            G.y2[nf] = py;
            G.w[nf] = 0;
        }
        else
        {
            G.x1[nf] = px;
            G.y1[nf] = py;
            G.x2[nf] = qx;
            G.y2[nf] = qy;
            G.w[nf] = (qy < py) ? 0 : w;
        }
    }
    // the chain of edge i+1: [start vertex] + hit pixel centres in order along the edge (sorted
    // by (y, x); equal-y runs reversed when x2 < x1) + [end vertex]; one fragment per link
    __global__ void k_frag_fill(int64_t n, const int64_t *x1, const int64_t *y1, const int64_t *x2,
                                const int64_t *y2, const int64_t *w, const uint64_t *hits, const int64_t *hpx,
                                const int64_t *hpy, int64_t wlo, int64_t whi, const int64_t *hoff,
                                const int64_t *foff, FragOut G)
    {
        TG_FOR(i, n)
        {
            int64_t a = hoff[i], b = hoff[i + 1], base = foff[i], j = 0;
            int64_t px = 0, py = 0;
            bool have = false;
            const int64_t we = w[i];
            auto push = [&](int64_t qx, int64_t qy)
            {
                if (have)
                {
                    emit(G, base + j, px, py, qx, qy, we);
                    ++j;
                }
                px = qx;
                py = qy;
                have = true;
            };
            if (y1[i] >= wlo && y1[i] <= whi)
                push(x1[i], y1[i]);
            const bool rev = x2[i] < x1[i];
            int64_t c = a;
            while (c < b)
            {
                int64_t hc = (int64_t)(hits[c] % (uint64_t)K31) - 1;
                int64_t yc = hpy[hc], r = c;
                while (r + 1 < b && hpy[(int64_t)(hits[r + 1] % (uint64_t)K31) - 1] == yc)
                    ++r;
                if (rev)
                {
                    for (int64_t q = r; q >= c; --q)
                    {
                        int64_t h = (int64_t)(hits[q] % (uint64_t)K31) - 1;
                        push(hpx[h], hpy[h]);
                    }
                }
                else
                {
                    for (int64_t q = c; q <= r; ++q)
                    {
                        int64_t h = (int64_t)(hits[q] % (uint64_t)K31) - 1;
                        push(hpx[h], hpy[h]);
                    }
                }
                c = r + 1;
            }
            if (y2[i] >= wlo && y2[i] <= whi)
                push(x2[i], y2[i]);
        }
    }
    __device__ inline uint64_t pkey(int64_t x, int64_t y) { return (uint64_t)((y + KB) * K31 + (x + KB)); }
    __global__ void k_key2(int64_t n, FragOut G, uint64_t *k, uint32_t *idx)
    {
        TG_FOR(i, n)
        {
            k[i] = pkey(G.x2[i], G.y2[i]);
            idx[i] = (uint32_t)i;
        }
    }
    __global__ void k_key1_by(int64_t n, FragOut G, const uint32_t *idx, uint64_t *k)
    {
        TG_FOR(i, n) { k[i] = pkey(G.x1[idx[i]], G.y1[idx[i]]); }
    }
    __device__ inline uint64_t mix64(uint64_t z)
    {
        z += 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    __global__ void k_hash(int64_t n, FragOut G, uint64_t *k, uint32_t *idx)
    {
        TG_FOR(i, n)
        {
            k[i] = mix64(mix64(pkey(G.x1[i], G.y1[i])) ^ pkey(G.x2[i], G.y2[i]));
            idx[i] = (uint32_t)i;
        }
    }
    // heads of runs of equal hashes; *coll != 0 when a run holds two different fragments
    __global__ void k_hash_head(int64_t n, FragOut G, const uint32_t *idx, const uint64_t *k, int64_t *f,
                                unsigned long long *coll)
    {
        TG_FOR(i, n)
        {
            int64_t h = 1;
            if (i > 0 && k[i] == k[i - 1])
            {
                int64_t a = idx[i], b = idx[i - 1];
                h = 0;
                if (G.x1[a] != G.x1[b] || G.y1[a] != G.y1[b] || G.x2[a] != G.x2[b] || G.y2[a] != G.y2[b])
                    atomicAdd(coll, 1ULL);
            }
            f[i] = h;
        }
    }
    // head of a group of identical fragments (sorted by (start, end, index))
    __global__ void k_grp_head(int64_t n, FragOut G, const uint32_t *idx, const uint64_t *k1, int64_t *f)
    {
        TG_FOR(i, n)
        {
            int64_t h = 1;
            if (i > 0 && k1[i] == k1[i - 1])
            {
                int64_t a = idx[i], b = idx[i - 1];
                if (G.x2[a] == G.x2[b] && G.y2[a] == G.y2[b])
                    h = 0;
            }
            f[i] = h;
        }
    }
    // group id = exclusive scan of heads + head - 1; windings summed (mod 2^64, exact)
    __global__ void k_grp_sum(int64_t n, FragOut G, const uint32_t *idx, const int64_t *f, const int64_t *ex,
                              unsigned long long *wsum)
    {
        TG_FOR(i, n)
        {
            int64_t g = ex[i] + f[i] - 1;
            atomicAdd(&wsum[g], (unsigned long long)G.w[idx[i]]);
        }
    }
    // survivor = group head (lowest index), with the group sum; dropped when non-horizontal
    // with total winding 0 (merge_identical)
    __global__ void k_grp_keep(int64_t n, FragOut G, const uint32_t *idx, const int64_t *f, const int64_t *ex,
                               const unsigned long long *wsum, int64_t *keep)
    {
        TG_FOR(i, n)
        {
            int64_t a = idx[i];
            int64_t kp = 0;
            if (f[i])
            {
                int64_t s = (int64_t)wsum[ex[i]];
                G.w[a] = s;
                kp = (G.y1[a] != G.y2[a] && s == 0) ? 0 : 1;
            }
            keep[a] = kp;
        }
    }
    __global__ void k_compact(int64_t n, const int64_t *src, const int64_t *keep, const int64_t *pos, int64_t *dst)
    {
        TG_FOR(i, n)
        {
            if (keep[i])
                dst[pos[i]] = src[i];
        }
    }
    template <class F>
    int32_t guarded(F &&f)
    {
        std::lock_guard<std::mutex> lk(g_mutex);
        cudaStream_t s = stream();
        int32_t rc = 0;
        try
        {
            f(s);
            if (cudaGetLastError() != cudaSuccess)
                rc = 2;
            if (cudaStreamSynchronize(s) != cudaSuccess)
                rc = 3;
        }
        catch (...)
        {
            cudaStreamSynchronize(s);
            cudaGetLastError();
            rc = 1;
        }
        end_call();
        return rc;
    }
} // namespace trapgpu

extern "C"
{
    // In-place stable radix sort of (key, int32 value) pairs on device arrays (low endbit bits).
    int32_t trap_gpu_sort_u64_i32(uint64_t *d_k, int32_t *d_v, int64_t n, int32_t endbit)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { trapgpu::sort_pairs(d_k, d_v, n, endbit, s); });
    }
    int32_t trap_gpu_sort_u64_f64(uint64_t *d_k, double *d_v, int64_t n, int32_t endbit)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { trapgpu::sort_pairs(d_k, d_v, n, endbit, s); });
    }
    int32_t trap_gpu_sort_f64(double *d_k, int64_t n)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { trapgpu::sort_keys_f64(d_k, n, s); });
    }
    int32_t trap_gpu_sort_u64(uint64_t *d_k, int64_t n, int32_t endbit)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { trapgpu::sort_keys(d_k, n, endbit, s); });
    }
    // device exclusive scan; *h_total = sum
    int32_t trap_gpu_scan_i64(const int64_t *d_in, int64_t *d_out, int64_t n, int64_t *h_total)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { *h_total = trapgpu::excl_scan(d_in, d_out, n, s); });
    }
    // runs of the sorted d_k[0..n): ukey[0..nu), ustart[0..nu] (1-based), longest run
    int32_t trap_gpu_runs(const uint64_t *d_k, int64_t n, uint64_t *d_ukey, int64_t *d_ustart, int64_t *h_nu,
                          int64_t *h_maxrun)
    {
        return trapgpu::guarded([&](cudaStream_t s)
                                { trapgpu::runs(d_k, n, d_ukey, d_ustart, h_nu, h_maxrun, s); });
    }
    // hot pixel keys d_hk[0..n0): sort, unique, keep rows wlo..whi when windowed; the nhot
    // survivors (ascending) are left in d_hk[0..nhot)
    int32_t trap_gpu_hot_unique(uint64_t *d_hk, int64_t n0, int32_t windowed, int64_t wlo, int64_t whi,
                                int64_t *h_nhot)
    {
        using namespace trapgpu;
        return guarded([&](cudaStream_t s)
                       {
            *h_nhot = 0;
            if (n0 <= 0) return;
            sort_keys(d_hk, n0, 62, s);
            Tmp tf, tp, to;
            int64_t *f = (int64_t *)tf.get((size_t)n0 * 8), *pos = (int64_t *)tp.get((size_t)n0 * 8);
            k_head_win<<<nblk(n0), 256, 0, s>>>(d_hk, n0, windowed, wlo, whi, f);
            int64_t m = excl_scan(f, pos, n0, s);
            uint64_t *o = (uint64_t *)to.get((size_t)(m > 0 ? m : 1) * 8);
            k_scatter_keys<<<nblk(n0), 256, 0, s>>>(d_hk, f, pos, n0, o);
            if (m > 0) TG_CK(cudaMemcpyAsync(d_hk, o, (size_t)m * 8, cudaMemcpyDeviceToDevice, s));
            TG_CK(cudaStreamSynchronize(s));
            *h_nhot = m; });
    }
    // hot pixels d_hk[0..nhot) -> coordinates, cell keys sorted with the pixel index (1-based)
    // and the cell runs (hcell, hstart 1-based, nhu)
    int32_t trap_gpu_hot_cells(const uint64_t *d_hk, int64_t nhot, int64_t gs, int64_t gx0, int64_t gy0,
                               int64_t ncx, int64_t ncy, int64_t *d_hpx, int64_t *d_hpy, uint64_t *d_hck,
                               int32_t *d_hval, uint64_t *d_hcell, int64_t *d_hstart, int64_t *h_nhu)
    {
        using namespace trapgpu;
        return guarded([&](cudaStream_t s)
                       {
            *h_nhu = 0;
            if (nhot > 0) k_hot_decode<<<nblk(nhot), 256, 0, s>>>(d_hk, nhot, gs, gx0, gy0, ncx, ncy, d_hpx, d_hpy, d_hck, d_hval);
            sort_pairs(d_hck, d_hval, nhot, bits_for((uint64_t)(ncx * ncy)), s);
            runs(d_hck, nhot, d_hcell, d_hstart, h_nhu, nullptr, s); });
    }
    // fragment counts: hoff[0..n] (0-based first hit of each edge), foff[0..n] = exclusive scan
    // of the per-edge fragment counts, *h_nf = total
    int32_t trap_gpu_frag_count(int64_t n, const int64_t *d_y1, const int64_t *d_y2, const uint64_t *d_hits,
                                int64_t nh, int64_t wlo, int64_t whi, int64_t *d_hoff, int64_t *d_foff, int64_t *h_nf)
    {
        using namespace trapgpu;
        return guarded([&](cudaStream_t s)
                       {
            *h_nf = 0;
            if (n <= 0) return;
            Tmp tc;
            int64_t *fc = (int64_t *)tc.get((size_t)(n + 1) * 8);
            k_frag_count<<<nblk(n), 256, 0, s>>>(n, d_y1, d_y2, d_hits, nh, wlo, whi, d_hoff, fc);
            TG_CK(cudaMemsetAsync(fc + n, 0, 8, s));
            *h_nf = excl_scan(fc, d_foff, n + 1, s); });
    }
    // fragments G[0..nf) (written here) and the merge of identical ones (merge_identical): the
    // survivor of each group (its lowest index) gets the group's winding sum in G.w;
    // keep[0..nf] flags, pos[0..nf] their exclusive scan, *h_m = kept (original order).
    int32_t trap_gpu_frag_fill(int64_t n, const int64_t *x1, const int64_t *y1, const int64_t *x2, const int64_t *y2,
                               const int64_t *w, const uint64_t *d_hits, const int64_t *d_hpx, const int64_t *d_hpy,
                               int64_t wlo, int64_t whi, const int64_t *d_hoff, const int64_t *d_foff, int64_t nf,
                               int64_t *gx1, int64_t *gy1, int64_t *gx2, int64_t *gy2, int64_t *gw, int64_t *d_keep,
                               int64_t *d_pos, int64_t *h_m)
    {
        using namespace trapgpu;
        return guarded([&](cudaStream_t s)
                       {
            *h_m = 0;
            if (nf <= 0) return;
            if (nf > INT32_MAX) throw std::bad_alloc();
            FragOut G{gx1, gy1, gx2, gy2, gw};
            k_frag_fill<<<nblk(n), 256, 0, s>>>(n, x1, y1, x2, y2, w, d_hits, d_hpx, d_hpy, wlo, whi, d_hoff, d_foff, G);
            Tmp tk, ti, tf, te, tw;
            uint64_t *k = (uint64_t *)tk.get((size_t)nf * 8);
            uint32_t *idx = (uint32_t *)ti.get((size_t)nf * 4);
            int64_t *f = (int64_t *)tf.get((size_t)nf * 8), *ex = (int64_t *)te.get((size_t)nf * 8);
            // one sort by a 64-bit hash of the fragment; identical fragments are then adjacent
            // unless two different fragments share a hash (checked exactly: then the exact
            // two-pass lexicographic sort is used instead)
            unsigned long long *coll = (unsigned long long *)tw.get(8), hcoll = 0;
            k_hash<<<nblk(nf), 256, 0, s>>>(nf, G, k, idx);
            sort_pairs(k, idx, nf, 64, s);
            TG_CK(cudaMemsetAsync(coll, 0, 8, s));
            k_hash_head<<<nblk(nf), 256, 0, s>>>(nf, G, idx, k, f, coll);
            TG_CK(cudaMemcpyAsync(&hcoll, coll, 8, cudaMemcpyDeviceToHost, s));
            TG_CK(cudaStreamSynchronize(s));
            const char *lex = std::getenv("MAGPARSER_TRAP_GPU_LEXSORT"); // testing: force the exact path
            if (hcoll != 0 || (lex && lex[0] == '1'))
            {
                k_key2<<<nblk(nf), 256, 0, s>>>(nf, G, k, idx);
                sort_pairs(k, idx, nf, 62, s);
                k_key1_by<<<nblk(nf), 256, 0, s>>>(nf, G, idx, k);
                sort_pairs(k, idx, nf, 62, s);
                k_grp_head<<<nblk(nf), 256, 0, s>>>(nf, G, idx, k, f);
            }
            int64_t ng = excl_scan(f, ex, nf, s);
            unsigned long long *wsum = (unsigned long long *)tw.get((size_t)(ng > 0 ? ng : 1) * 8);
            TG_CK(cudaMemsetAsync(wsum, 0, (size_t)(ng > 0 ? ng : 1) * 8, s));
            k_grp_sum<<<nblk(nf), 256, 0, s>>>(nf, G, idx, f, ex, wsum);
            k_grp_keep<<<nblk(nf), 256, 0, s>>>(nf, G, idx, f, ex, wsum, d_keep);
            TG_CK(cudaMemsetAsync(d_keep + nf, 0, 8, s));
            *h_m = excl_scan(d_keep, d_pos, nf + 1, s); });
    }
    // compact d_src[0..n) by keep/pos into a device temporary and copy the m survivors to h_dst
    int32_t trap_gpu_compact_d2h(const int64_t *d_src, const int64_t *d_keep, const int64_t *d_pos, int64_t n,
                                 int64_t m, int64_t *h_dst)
    {
        using namespace trapgpu;
        return guarded([&](cudaStream_t s)
                       {
            if (m <= 0) return;
            Tmp to;
            int64_t *o = (int64_t *)to.get((size_t)m * 8);
            k_compact<<<nblk(n), 256, 0, s>>>(n, d_src, d_keep, d_pos, o);
            TG_CK(cudaMemcpyAsync(h_dst, o, (size_t)m * 8, cudaMemcpyDeviceToHost, s));
            TG_CK(cudaStreamSynchronize(s)); });
    }
}

// ============================================================================
// CompactEncode + CompactPack of compact_layer.f90 in one go on the device: the boxes go in, the
// sorted unique keys and block boxes (hot form) or the bit-packed blocks (cold form) come out.
// The arrays are those of the CPU code, bit for bit. Layers with a separate shape stream (wide),
// and anything the device cannot do, are left to the CPU. MAGPARSER_COMPACT_GPU=0: always.
// ============================================================================
namespace compactgpu
{
    using namespace trapgpu;
    typedef unsigned long long U64;
    struct Scan
    {
        int64_t ox, oy, mx, my, g;
        int32_t bad, wide;
    };
    __host__ __device__ inline int64_t gcd(int64_t a, int64_t b)
    {
        while (b)
        {
            const int64_t t = a % b;
            a = b;
            b = t;
        }
        return a;
    }
    struct ScanBox
    {
        int64_t rx, ry;
        __host__ __device__ Scan operator()(const Box &b) const
        {
            const int64_t sx = (int64_t)b.x1 + b.x2, sy = (int64_t)b.y1 + b.y2, w = (int64_t)b.x2 - b.x1, h = (int64_t)b.y2 - b.y1;
            const int64_t dx = sx < rx ? rx - sx : sx - rx, dy = sy < ry ? ry - sy : sy - ry;
            return Scan{sx, sy, sx, sy, gcd(dx, dy), w < 0 || h < 0, w > INT32_MAX || h > INT32_MAX};
        }
    };
    struct ScanJoin
    {
        __host__ __device__ Scan operator()(const Scan &a, const Scan &b) const
        {
            return Scan{a.ox < b.ox ? a.ox : b.ox, a.oy < b.oy ? a.oy : b.oy, a.mx > b.mx ? a.mx : b.mx, a.my > b.my ? a.my : b.my,
                        gcd(a.g, b.g), a.bad | b.bad, a.wide | b.wide};
        }
    };
    struct ShapeOf // w << 32 | h
    {
        __host__ __device__ uint64_t operator()(const Box &b) const { return (uint64_t)((int64_t)b.x2 - b.x1) << 32 | (uint64_t)((int64_t)b.y2 - b.y1); }
    };
    __host__ __device__ inline int64_t lower(const uint64_t *t, int64_t n, uint64_t v)
    {
        int64_t lo = 0, hi = n - 1;
        while (lo < hi)
        {
            const int64_t mid = (lo + hi) / 2;
            if (t[mid] < v)
                lo = mid + 1;
            else
                hi = mid;
        }
        return lo;
    }
    struct Every
    {
        const uint64_t *v;
        int64_t step;
        __host__ __device__ uint64_t operator()(int64_t i) const { return v[i * step]; }
    };
    struct NotIn
    {
        const uint64_t *t;
        int64_t n;
        __host__ __device__ bool operator()(uint64_t v) const { return t[lower(t, n, v)] != v; }
    };
    __host__ __device__ inline uint64_t spread(uint64_t r)
    {
        r = (r | (r << 16)) & 0x0000FFFF0000FFFFULL;
        r = (r | (r << 8)) & 0x00FF00FF00FF00FFULL;
        r = (r | (r << 4)) & 0x0F0F0F0F0F0F0F0FULL;
        r = (r | (r << 2)) & 0x3333333333333333ULL;
        return (r | (r << 1)) & 0x5555555555555555ULL;
    }
    __host__ __device__ inline int64_t squeeze(uint64_t r)
    {
        r &= 0x5555555555555555ULL;
        r = (r | (r >> 1)) & 0x3333333333333333ULL;
        r = (r | (r >> 2)) & 0x0F0F0F0F0F0F0F0FULL;
        r = (r | (r >> 4)) & 0x00FF00FF00FF00FFULL;
        r = (r | (r >> 8)) & 0x0000FFFF0000FFFFULL;
        return (int64_t)((r | (r >> 16)) & 0x00000000FFFFFFFFULL);
    }
    inline int bits(uint64_t v)
    {
        int n = 0;
        while (v)
        {
            ++n;
            v >>= 1;
        }
        return n;
    }
    struct Par
    {
        int64_t ox, oy, g, nshape;
        const uint64_t *shape;
        int sbits;
    };
    struct KeyOf
    {
        Par p;
        __host__ __device__ uint64_t operator()(const Box &b) const
        {
            const uint64_t m = spread((uint64_t)(((int64_t)b.x1 + b.x2 - p.ox) / p.g)) | spread((uint64_t)(((int64_t)b.y1 + b.y2 - p.oy) / p.g)) << 1;
            return m << p.sbits | (uint64_t)lower(p.shape, p.nshape, ShapeOf()(b));
        }
    };
    // per block: its bounding box, first key, delta width and number of payload bits
    __global__ void k_blocks(int64_t nb, int64_t B, const uint64_t *key, int64_t n, Par p, Box *mbr, int64_t *base, int8_t *width, int64_t *nbit)
    {
        TG_FOR(k, nb)
        {
            const int64_t i0 = k * B, i1 = i0 + B < n ? i0 + B : n;
            uint64_t dmax = 0;
            Box m = {INT32_MAX, INT32_MAX, INT32_MIN, INT32_MIN};
            for (int64_t i = i0; i < i1; ++i)
            {
                if (i > i0 && key[i] - key[i - 1] > dmax)
                    dmax = key[i] - key[i - 1];
                const uint64_t s = p.shape[key[i] & ((1ULL << p.sbits) - 1)], c = key[i] >> p.sbits;
                const int64_t w = (int64_t)(s >> 32), h = (int64_t)(s & 0xFFFFFFFFULL);
                const int64_t x = (squeeze(c) * p.g + p.ox - w) / 2, y = (squeeze(c >> 1) * p.g + p.oy - h) / 2;
                if (x < m.x1)
                    m.x1 = (int32_t)x;
                if (y < m.y1)
                    m.y1 = (int32_t)y;
                if (x + w > m.x2)
                    m.x2 = (int32_t)(x + w);
                if (y + h > m.y2)
                    m.y2 = (int32_t)(y + h);
            }
            mbr[k] = m;
            base[k] = (int64_t)key[i0];
            const int wd = 64 - __clzll(dmax); // __clzll(0) = 64
            width[k] = (int8_t)wd;
            nbit[k] = wd * (i1 - i0 - 1);
        }
    }
    // the deltas of each block, lowest bit first; two blocks can share a word
    __global__ void k_pack(int64_t nb, int64_t B, const uint64_t *key, int64_t n, const int8_t *width, const int64_t *off, U64 *out)
    {
        TG_FOR(k, nb)
        {
            const int wd = width[k];
            if (wd == 0)
                continue;
            const int64_t i0 = k * B, i1 = i0 + B < n ? i0 + B : n;
            int64_t word = off[k] / 64;
            int at = (int)(off[k] % 64);
            U64 acc = 0;
            for (int64_t i = i0 + 1; i < i1; ++i)
            {
                const U64 v = key[i] - key[i - 1];
                acc |= v << at;
                at += wd;
                if (at >= 64)
                {
                    atomicOr(out + word, acc);
                    ++word;
                    at -= 64;
                    acc = at ? v >> (wd - at) : 0;
                }
            }
            if (at)
                atomicOr(out + word, acc);
        }
    }
    struct Result
    {
        Tmp key, shape, mbr, base, width, off, packed;
        int64_t n = 0, nshape = 0, nb = 0, words = 0;
    };
} // namespace compactgpu

// meta: status (as CompactEncode), ox, oy, grid, cbits, sbits, shapes, unique boxes, blocks, words of
// the packed form. Returns a handle for magparser_compact_gpu_fetch, or null when status /= 0;
// *rc /= 0: not done here, use the CPU.
extern "C" void *magparser_compact_gpu_encode(const Box *h_box, int64_t n, int64_t B, int32_t pack, int64_t *meta, int32_t *rc)
{
    using namespace compactgpu;
    *rc = 1;
    static const bool off = [] { const char *e = std::getenv("MAGPARSER_COMPACT_GPU"); return e && *e == '0'; }();
    if (off || n <= 0 || n > INT32_MAX || !magparser_gpu_sort_allowed(n))
        return nullptr;
    Result *R = nullptr;
    bool wide = false;
    const int e = guarded([&](cudaStream_t s)
    {
        std::unique_ptr<Result> r(new Result);
        for (int i = 0; i < 10; ++i)
            meta[i] = 0;
        Tmp tb;
        Box *box = (Box *)tb.get((size_t)n * sizeof(Box));
        TG_CK(cudaMemcpyAsync(box, h_box, (size_t)n * sizeof(Box), cudaMemcpyHostToDevice, s));
        const ScanBox f{(int64_t)h_box[0].x1 + h_box[0].x2, (int64_t)h_box[0].y1 + h_box[0].y2};
        const Scan c = thrust::transform_reduce(policy(), box, box + n, f, f(h_box[0]), ScanJoin());
        const int64_t g = c.g ? c.g : 1, qx = (c.mx - c.ox) / g, qy = (c.my - c.oy) / g;
        const int cbits = std::max(1, bits((uint64_t)(qx > qy ? qx : qy)));
        if (c.bad || c.wide || cbits > 31)
        {
            meta[0] = c.bad ? 3 : 2;
            return;
        }
        // the shapes: those of a sample, then the ones it missed
        uint64_t *key = (uint64_t *)r->key.get((size_t)n * 8);
        thrust::transform(policy(), box, box + n, key, ShapeOf());
        const int64_t step = n / 1000000 + 1, ns = (n + step - 1) / step;
        Tmp ts;
        uint64_t *smp = (uint64_t *)ts.get((size_t)ns * 8);
        thrust::transform(policy(), thrust::counting_iterator<int64_t>(0), thrust::counting_iterator<int64_t>(ns), smp,
                          Every{key, step});
        sort_keys(smp, ns, 64, s);
        int64_t nd = thrust::unique(policy(), smp, smp + ns) - smp;
        const int64_t nm = thrust::count_if(policy(), key, key + n, NotIn{smp, nd});
        uint64_t *shape = (uint64_t *)r->shape.get((size_t)(nd + nm) * 8);
        TG_CK(cudaMemcpyAsync(shape, smp, (size_t)nd * 8, cudaMemcpyDeviceToDevice, s));
        if (nm > 0)
        {
            thrust::copy_if(policy(), key, key + n, shape + nd, NotIn{smp, nd});
            sort_keys(shape, nd + nm, 64, s);
            nd = thrust::unique(policy(), shape, shape + nd + nm) - shape;
        }
        const int sbits = bits((uint64_t)(nd - 1));
        if (2 * cbits + sbits > 62)
        {
            wide = true;
            return;
        }
        const Par p{c.ox, c.oy, g, nd, shape, sbits};
        thrust::transform(policy(), box, box + n, key, KeyOf{p});
        sort_keys(key, n, 2 * cbits + sbits, s);
        const int64_t nu = thrust::unique(policy(), key, key + n) - key, nb = (nu + B - 1) / B;
        Tmp tn;
        int64_t *nbit = (int64_t *)tn.get((size_t)(nb + 1) * 8), *off = (int64_t *)r->off.get((size_t)(nb + 1) * 8);
        Box *mbr = (Box *)r->mbr.get((size_t)nb * sizeof(Box));
        int64_t *base = (int64_t *)r->base.get((size_t)nb * 8);
        int8_t *width = (int8_t *)r->width.get((size_t)nb);
        k_blocks<<<trapgpu::nblk(nb), 256, 0, s>>>(nb, B, key, nu, p, mbr, base, width, nbit);
        int64_t words = 0;
        if (pack)
        {
            TG_CK(cudaMemsetAsync(nbit + nb, 0, 8, s));
            words = excl_scan(nbit, off, nb + 1, s) / 64 + 2;
            U64 *out = (U64 *)r->packed.get((size_t)words * 8);
            TG_CK(cudaMemsetAsync(out, 0, (size_t)words * 8, s));
            k_pack<<<trapgpu::nblk(nb), 256, 0, s>>>(nb, B, key, nu, width, off, out);
        }
        TG_CK(cudaStreamSynchronize(s));
        const int64_t v[10] = {0, c.ox, c.oy, g, cbits, sbits, nd, nu, nb, words};
        std::copy(v, v + 10, meta);
        r->n = nu;
        r->nshape = nd;
        r->nb = nb;
        r->words = words;
        R = r.release();
    });
    *rc = e || wide;
    return R;
}

// Copy out what is asked for (non-null) and release the handle. 0 = success.
extern "C" int32_t magparser_compact_gpu_fetch(void *h, int64_t *shape, Box *mbr, int64_t *key, int64_t *base, int64_t *off, int8_t *width, int64_t *packed)
{
    using namespace compactgpu;
    Result *R = (Result *)h;
    const int e = guarded([&](cudaStream_t s)
    {
        std::unique_ptr<Result> r(R);
        auto get = [&](void *to, const Tmp &t, int64_t bytes) { if (to) TG_CK(cudaMemcpyAsync(to, t.p, (size_t)bytes, cudaMemcpyDeviceToHost, s)); };
        get(shape, r->shape, r->nshape * 8);
        get(mbr, r->mbr, r->nb * (int64_t)sizeof(Box));
        get(key, r->key, r->n * 8);
        get(base, r->base, r->nb * 8);
        get(off, r->off, (r->nb + 1) * 8);
        get(width, r->width, r->nb);
        get(packed, r->packed, r->words * 8);
        TG_CK(cudaStreamSynchronize(s));
    });
    return e;
}
#endif
