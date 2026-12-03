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
// ----------------------------------------------------------------------------
#include <algorithm>
#include <vector>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <string>
#include <utility>
#include <memory>
#include <thread>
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
    inline void sort_u64(uint64_t *k, int64_t n)
    {
        if (n < 65536)
        {
            std::sort(k, k + n);
            return;
        }
        radix_sort(k, n, 8, [](uint64_t v, int p)
                   { return (unsigned)((v >> (8 * p)) & 0xFF); });
    }
    // Lexicographic (key, value) with value compared as signed int32 (std::pair order).
    inline void sort_u64_i32(uint64_t *k, int32_t *v, int64_t n)
    {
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

extern "C" int32_t magparser_cpu_sort_boxes_morton(void *h_boxes, int64_t n)
{
    magparser_sortpolicy::sort_boxes_morton((magparser_sortpolicy::PBox *)h_boxes, n, nullptr);
    return 0;
}
extern "C" int32_t magparser_cpu_sort_boxes_morton_indirect(void *h_boxes, int64_t *h_indices, int64_t n)
{
    magparser_sortpolicy::sort_boxes_morton((magparser_sortpolicy::PBox *)h_boxes, n, h_indices);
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
        int64_t acc = 0;
        for (int64_t i = 0; i < n; ++i)
        {
            out_arr[i] = acc;
            acc += in_arr[i];
        }
        if (total_out)
            *total_out = acc;
        return 0;
    }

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
#endif
