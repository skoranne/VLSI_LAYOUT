#pragma once
// gpu_flat_dev.cuh -- Device primitives, exact Manhattan micro-kernels, and reusable
// GPU memory pool / resident layer shadow for gpu_flat_kernel.cu.
#include "gpu_flat_kernel.hpp"
#include "kernel_util.hpp"

#include <cuda_runtime.h>
#include <cub/cub.cuh>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace hb {
namespace flat {
namespace gpuk {

// -----------------------------------------------------------------------------
// Error checking & runtime configuration
// -----------------------------------------------------------------------------
inline cudaStream_t stream();

struct FaultHook { long nth = 0, seen = 0, failed = 0; int mode = 0; };
inline FaultHook g_fault;                       // see gpu_flat_test_fault
cudaError_t fault_point(cudaError_t e);

// False when `e`, or an earlier kernel launch of this thread, is an error.  A launch the runtime
// refuses returns nothing and the copies after it still succeed, on whatever the pooled buffers
// held; it only leaves an error for cudaGetLastError.  Every operation ends in a copy or a
// synchronization checked here, so no result gets out after a refused launch.
inline bool cuda_ok(cudaError_t e, const char* where = nullptr) {
    e = fault_point(e);
    const cudaError_t pending = cudaGetLastError();
    if (e == cudaSuccess) e = pending;
    if (e == cudaSuccess) return true;
    ++g_fault.failed;
    cudaStreamSynchronize(stream());            // copies under way may write to locals of the caller
    cudaGetLastError();
    if (getenv("MAGPARSER_GPU_FLAT_VERBOSE")) {
        fprintf(stderr, "[gpu_flat] CUDA error at %s: %s\n",
                where ? where : "?", cudaGetErrorString(e));
    }
    return false;
}

inline bool gpu_verbose() {
    static const bool v = getenv("MAGPARSER_GPU_FLAT_VERBOSE") != nullptr ||
                          getenv("HIERBOOL_KERNEL_VERBOSE") != nullptr;
    return v;
}

struct GpuCaps {
    bool ok = false;
    bool pageable_access = false;
    int sm_count = 0;
    int device = 0;
    size_t total_mem = 0;
    GpuCaps() {
        int cnt = 0;
        if (cudaGetDeviceCount(&cnt) != cudaSuccess || cnt <= 0) return;
        device = 0;
        if (cudaSetDevice(device) != cudaSuccess) return;
        int pg = 0, sms = 0;
        cudaDeviceGetAttribute(&pg, cudaDevAttrPageableMemoryAccess, device);
        cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, device);
        size_t free_b = 0, tot_b = 0;
        cudaMemGetInfo(&free_b, &tot_b);
        ok = true;
        pageable_access = (pg != 0);
        sm_count = std::max(1, sms);
        total_mem = tot_b;
    }
};

inline const GpuCaps& caps() {
    static const GpuCaps c;
    return c;
}

inline cudaStream_t stream() {
    static cudaStream_t s = [] {
        cudaStream_t st = nullptr;
        if (caps().ok) {
            if (cudaStreamCreateWithFlags(&st, cudaStreamNonBlocking) != cudaSuccess) st = nullptr;
        }
        return st;
    }();
    return s;
}

inline std::mutex& gpu_exec_mu() {
    static std::mutex m;
    return m;
}

// -----------------------------------------------------------------------------
// Reusable size-bucketed cudaMalloc scratch pool (avoids GB10 cudaMallocAsync
// overhead and cudaFree device-sync stalls).
// -----------------------------------------------------------------------------
class DevPool {
public:
    static DevPool& instance() {
        static DevPool p;
        return p;
    }

    void* acquire(size_t bytes) {
        if (bytes == 0) return nullptr;
        const size_t bucket = round_up(bytes);
        {
            std::lock_guard<std::mutex> lk(mu_);
            auto it = free_.find(bucket);
            if (it != free_.end() && !it->second.empty()) {
                void* p = it->second.back();
                it->second.pop_back();
                cached_bytes_ -= bucket;
                return p;
            }
        }
        void* p = nullptr;
        if (!cuda_ok(cudaSuccess, "launch before malloc")) return nullptr;   // the retry below clears the error state
        cudaError_t rc = cudaMalloc(&p, bucket);
        if (rc != cudaSuccess) {
            // Reclaim pooled memory and retry once
            trim(0);
            rc = cudaMalloc(&p, bucket);
            cudaGetLastError();
            if (rc != cudaSuccess) return nullptr;
        }
        return p;
    }

    void release(void* p, size_t bytes) {
        if (!p || bytes == 0) return;
        const size_t bucket = round_up(bytes);
        const size_t lim = max_pool_bytes();
        bool do_free = false;
        {
            std::lock_guard<std::mutex> lk(mu_);
            if (bucket <= lim / 2 && cached_bytes_ + bucket <= lim) {
                free_[bucket].push_back(p);
                cached_bytes_ += bucket;
            } else {
                do_free = true;
            }
        }
        if (do_free) cudaFree(p);
    }

    void trim(size_t target_bytes) {
        std::vector<void*> to_free;
        {
            std::lock_guard<std::mutex> lk(mu_);
            for (auto it = free_.begin(); it != free_.end() && cached_bytes_ > target_bytes;) {
                while (!it->second.empty() && cached_bytes_ > target_bytes) {
                    to_free.push_back(it->second.back());
                    it->second.pop_back();
                    cached_bytes_ -= it->first;
                }
                if (it->second.empty()) it = free_.erase(it);
                else ++it;
            }
        }
        for (void* p : to_free) cudaFree(p);
    }

private:
    static size_t round_up(size_t b) {
        if (b <= 4096) return 4096;
        // Round up to next 1/4-octave step for high reuse with <= 25% slack
        size_t p = 4096;
        while (p < b && p < (size_t(1) << 38)) {
            if (p + (p >> 2) >= b) return p + (p >> 2);
            if (p + (p >> 1) >= b) return p + (p >> 1);
            if (p + (p >> 1) + (p >> 2) >= b) return p + (p >> 1) + (p >> 2);
            p <<= 1;
        }
        return p;
    }
    static size_t max_pool_bytes() {
        static const size_t lim = [] {
            const char* e = getenv("MAGPARSER_GPU_SCRATCH_MB");
            const double mb = e ? atof(e) : 4096.0;
            return (size_t)std::max(64.0, mb) * 1048576ull;
        }();
        return lim;
    }
    std::mutex mu_;
    std::unordered_map<size_t, std::vector<void*>> free_;
    size_t cached_bytes_ = 0;
};

template <class T>
struct DevBuf {
    T* ptr = nullptr;
    size_t count = 0;
    size_t alloc_bytes = 0;

    DevBuf() = default;
    ~DevBuf() { reset(); }
    DevBuf(const DevBuf&) = delete;
    DevBuf& operator=(const DevBuf&) = delete;
    DevBuf(DevBuf&& o) noexcept : ptr(o.ptr), count(o.count), alloc_bytes(o.alloc_bytes) {
        o.ptr = nullptr; o.count = 0; o.alloc_bytes = 0;
    }
    DevBuf& operator=(DevBuf&& o) noexcept {
        if (this != &o) {
            reset();
            ptr = o.ptr; count = o.count; alloc_bytes = o.alloc_bytes;
            o.ptr = nullptr; o.count = 0; o.alloc_bytes = 0;
        }
        return *this;
    }

    bool alloc(size_t n) {
        if (n == 0) { reset(); return true; }
        const size_t need = n * sizeof(T);
        if (ptr && alloc_bytes >= need) { count = n; return true; }
        reset();
        void* p = DevPool::instance().acquire(need);
        if (!p) return false;
        ptr = static_cast<T*>(p);
        count = n;
        alloc_bytes = need;
        return true;
    }

    bool upload(const T* src, size_t n, cudaStream_t st) {
        if (!alloc(n)) return false;
        if (n == 0) return true;
        return cuda_ok(cudaMemcpyAsync(ptr, src, n * sizeof(T), cudaMemcpyHostToDevice, st), "upload");
    }

    bool zero(cudaStream_t st) {
        if (!ptr || count == 0) return true;
        return cuda_ok(cudaMemsetAsync(ptr, 0, count * sizeof(T), st), "zero");
    }

    void reset() {
        if (ptr) {
            DevPool::instance().release(ptr, alloc_bytes);
            ptr = nullptr; count = 0; alloc_bytes = 0;
        }
    }

    T* release_raw(size_t& out_bytes) {
        T* p = ptr; out_bytes = alloc_bytes;
        ptr = nullptr; count = 0; alloc_bytes = 0;
        return p;
    }
};

// -----------------------------------------------------------------------------
// Fast Double-Buffered Pinned D2H Transfer (bypasses GB10 Linux lazy-page-fault
// 0.1 GB/s slow path on freshly allocated Raw<T> host buffers -> 15+ GB/s!).
// -----------------------------------------------------------------------------
class PinnedStage {
public:
    static constexpr size_t kChunk = 16ull << 20;  // 16 MB x 2 = 32 MB total
    static PinnedStage& instance() {
        static PinnedStage s;
        return s;
    }
    bool ensure() {
        for (void*& b : buf_)
            if (!b && cudaHostAlloc(&b, kChunk, cudaHostAllocDefault) != cudaSuccess) {
                b = nullptr; cudaGetLastError();        // the plain copy is used instead
                return false;
            }
        return true;
    }
    void* buf(int i) const { return buf_[i]; }
    void release() {
        for (int i = 0; i < 2; ++i) {
            if (buf_[i]) { cudaFreeHost(buf_[i]); buf_[i] = nullptr; }
        }
    }
    ~PinnedStage() { release(); }
private:
    void* buf_[2] = { nullptr, nullptr };
};

inline bool fast_d2h(void* dst, const void* d_src, size_t bytes, cudaStream_t st) {
    if (bytes == 0) return true;
    if (!cuda_ok(cudaSuccess, "launch before d2h")) return false;
    if (bytes <= 65536 || !PinnedStage::instance().ensure()) {
        if (!cuda_ok(cudaMemcpyAsync(dst, d_src, bytes, cudaMemcpyDeviceToHost, st), "d2h_sm"))
            return false;
        return cuda_ok(cudaStreamSynchronize(st), "d2h_sm_sync");
    }
    const size_t chunk = PinnedStage::kChunk;
    char* out_c = static_cast<char*>(dst);
    const char* src_c = static_cast<const char*>(d_src);
    int cur = 0;
    size_t off = 0;
    size_t prev_off = 0, prev_len = 0;
    while (off < bytes) {
        const size_t len = std::min(chunk, bytes - off);
        if (!cuda_ok(cudaMemcpyAsync(PinnedStage::instance().buf(cur), src_c + off, len,
                                     cudaMemcpyDeviceToHost, st), "d2h_pin"))
            return false;
        if (prev_len > 0) {
            const char* pbuf = static_cast<const char*>(PinnedStage::instance().buf(1 - cur));
            const size_t G = 1ull << 18;  // 256 KB stripes across CPU threads
            const size_t nb = (prev_len + G - 1) / G;
            detail::par_for(nb, true, 1, [&](size_t b) {
                const size_t s = b * G;
                const size_t e = std::min(prev_len, s + G);
                std::memcpy(out_c + prev_off + s, pbuf + s, e - s);
            });
        }
        if (!cuda_ok(cudaStreamSynchronize(st), "d2h_pin_sync")) return false;
        prev_off = off;
        prev_len = len;
        off += len;
        cur ^= 1;
    }
    if (prev_len > 0) {
        const char* pbuf = static_cast<const char*>(PinnedStage::instance().buf(1 - cur));
        const size_t G = 1ull << 18;
        const size_t nb = (prev_len + G - 1) / G;
        detail::par_for(nb, true, 1, [&](size_t b) {
            const size_t s = b * G;
            const size_t e = std::min(prev_len, s + G);
            std::memcpy(out_c + prev_off + s, pbuf + s, e - s);
        });
    }
    return true;
}

// -----------------------------------------------------------------------------
// Device-side POD views passed to CUDA kernels
// -----------------------------------------------------------------------------
struct GpuGridView {
    int64_t ox = 0, oy = 0, nx = 0, ny = 0;
    int shx = 0, shy = 0;
    const uint32_t* off = nullptr;
    const uint32_t* idx = nullptr;
};

struct GpuLayerView {
    const B32* box = nullptr;
    uint32_t nbox = 0;
    const uint32_t* off = nullptr;   // nullptr when npoly == nbox (1 box per poly)
    const uint32_t* mark = nullptr;
    uint32_t npoly = 0;
    GpuGridView grid;
};

// -----------------------------------------------------------------------------
// Persistent GPU-resident shadow attached to FlatMerged (LRU-bounded)
// -----------------------------------------------------------------------------
struct ResidentBlock {
    void* ptr = nullptr;
    size_t bytes = 0;
    ~ResidentBlock() { free(); }
    void free() {
        if (ptr) { DevPool::instance().release(ptr, bytes); ptr = nullptr; bytes = 0; }
    }
    bool alloc_copy(const void* src, size_t b, cudaStream_t st) {
        free();
        if (b == 0) return true;
        ptr = DevPool::instance().acquire(b);
        if (!ptr) return false;
        bytes = b;
        if (src && !cuda_ok(cudaMemcpyAsync(ptr, src, b, cudaMemcpyHostToDevice, st), "res_copy")) {
            free();
            return false;
        }
        return true;
    }
    void adopt(void* p, size_t b) {
        free();
        ptr = p; bytes = b;
    }
};

}  // namespace gpuk

struct GpuFlatLayer {
    gpuk::ResidentBlock box, off, mark, grid_off, grid_idx;
    uint32_t nbox = 0, npoly = 0;
    int64_t ox = 0, oy = 0, nx = 0, ny = 0;
    int shx = 0, shy = 0;
    bool has_grid = false;

    size_t total_bytes() const {
        return box.bytes + off.bytes + mark.bytes + grid_off.bytes + grid_idx.bytes;
    }

    gpuk::GpuLayerView view() const {
        gpuk::GpuLayerView v;
        v.box = static_cast<const B32*>(box.ptr);
        v.nbox = nbox;
        v.off = static_cast<const uint32_t*>(off.ptr);
        v.mark = static_cast<const uint32_t*>(mark.ptr);
        v.npoly = npoly;
        v.grid.ox = ox; v.grid.oy = oy; v.grid.nx = nx; v.grid.ny = ny;
        v.grid.shx = shx; v.grid.shy = shy;
        v.grid.off = static_cast<const uint32_t*>(grid_off.ptr);
        v.grid.idx = static_cast<const uint32_t*>(grid_idx.ptr);
        return v;
    }
};

namespace gpuk {

inline bool resident_enabled() {
    static const bool en = [] {
        const char* e = getenv("MAGPARSER_GPU_FLAT_RESIDENT");
        if (e && *e == '0') return false;
        return true;
    }();
    return en;
}

inline size_t resident_limit_bytes() {
    static const size_t lim = [] {
        const char* e = getenv("MAGPARSER_GPU_FLAT_CACHE_MB");
        const double mb = e ? atof(e) : 7168.0;
        return (size_t)std::max(0.0, mb) * 1048576ull;
    }();
    return lim;
}

inline std::atomic<size_t>& resident_used_bytes() {
    static std::atomic<size_t> u{ 0 };
    return u;
}

// Track weak handles so GPU shadow residency stays bounded (LRU eviction) and gpu_flat_drop_caches() works
struct ResidentTracker {
    std::mutex mu;
    std::vector<std::weak_ptr<GpuFlatLayer>> list;
    static ResidentTracker& instance() {
        static ResidentTracker t;
        return t;
    }
    void add(const std::shared_ptr<GpuFlatLayer>& g) {
        std::lock_guard<std::mutex> lk(mu);
        list.erase(std::remove_if(list.begin(), list.end(),
                                  [](const std::weak_ptr<GpuFlatLayer>& w) { return w.expired(); }),
                   list.end());
        list.push_back(g);
        const size_t lim = resident_limit_bytes();
        size_t tot = 0;
        for (const auto& w : list) {
            if (auto s = w.lock()) tot += s->total_bytes();
        }
        // Evict oldest inactive GPU shadow layers if over budget (caller holds gpu_exec_mu())
        for (auto it = list.begin(); tot > lim && it != list.end(); ) {
            auto s = it->lock();
            if (!s) { it = list.erase(it); continue; }
            if (s.get() == g.get() || s.use_count() > 2) { ++it; continue; }
            tot -= s->total_bytes();
            s->box.free(); s->off.free(); s->mark.free();
            s->grid_off.free(); s->grid_idx.free();
            s->has_grid = false;
            it = list.erase(it);
        }
        resident_used_bytes().store(tot);
    }
    void drop_all() {
        std::lock_guard<std::mutex> lk(mu);
        for (auto& w : list) {
            if (auto g = w.lock()) {
                g->box.free(); g->off.free(); g->mark.free();
                g->grid_off.free(); g->grid_idx.free();
                g->has_grid = false;
            }
        }
        list.clear();
        resident_used_bytes().store(0);
    }
};

// Build a GpuLayerView for a FlatMerged.
// Uses resident cudaMalloc cache when enabled and within budget (2x faster random grid lookups on GB10!),
// otherwise falls back seamlessly to zero-copy DirectHost pointers on GB10 (PageableMemoryAccess=1)
// or temporary device upload on discrete GPUs.
struct ScopedLayerView {
    GpuLayerView v;
    DevBuf<B32> tmp_box;
    DevBuf<uint32_t> tmp_off, tmp_mark, tmp_goff, tmp_gidx;
    std::shared_ptr<GpuFlatLayer> hold;

    bool init(const FlatMerged& M, bool need_grid, cudaStream_t st) {
        const size_t nb = M.keep ? M.keep->size() : 0;
        v.nbox = (uint32_t)nb;
        v.npoly = (uint32_t)M.np;
        v.grid.ox = M.grid.ox; v.grid.oy = M.grid.oy;
        v.grid.nx = M.grid.nx; v.grid.ny = M.grid.ny;
        v.grid.shx = M.grid.shx; v.grid.shy = M.grid.shy;
        if (nb == 0) return true;

        // 1. Already resident on GPU?
        if (M.gpu && M.gpu->box.ptr && (!need_grid || M.gpu->has_grid)) {
            hold = M.gpu;
            v = hold->view();
            return true;
        }

        // 2. Try attaching resident device shadow if enabled and within budget
        const size_t need_bytes =
            nb * sizeof(B32) +
            (M.off.size() + M.mark.size() +
             (need_grid ? M.grid.off.size() + M.grid.idx.size() : 0)) * sizeof(uint32_t);
        if (resident_enabled() && need_bytes <= resident_limit_bytes() / 2) {
            auto g = std::make_shared<GpuFlatLayer>();
            g->nbox = (uint32_t)nb;
            g->npoly = (uint32_t)M.np;
            g->ox = M.grid.ox; g->oy = M.grid.oy; g->nx = M.grid.nx; g->ny = M.grid.ny;
            g->shx = M.grid.shx; g->shy = M.grid.shy;
            bool ok = g->box.alloc_copy(M.box().data(), nb * sizeof(B32), st);
            if (ok && !M.off.empty()) ok = g->off.alloc_copy(M.off.data(), M.off.size() * 4, st);
            if (ok && !M.mark.empty()) ok = g->mark.alloc_copy(M.mark.data(), M.mark.size() * 4, st);
            if (ok && need_grid && !M.grid.off.empty()) {
                ok = g->grid_off.alloc_copy(M.grid.off.data(), M.grid.off.size() * 4, st) &&
                     g->grid_idx.alloc_copy(M.grid.idx.data(), M.grid.idx.size() * 4, st);
                g->has_grid = ok;
            }
            if (ok) {
                M.gpu = g;
                hold = g;
                ResidentTracker::instance().add(g);
                v = g->view();
                return true;
            }
        }

        // 3. Zero-copy coherent host pointers on GB10 APU (PageableMemoryAccess=1)
        if (caps().pageable_access) {
            v.box = M.box().data();
            v.off = M.off.empty() ? nullptr : M.off.data();
            v.mark = M.mark.empty() ? nullptr : M.mark.data();
            if (need_grid && !M.grid.off.empty()) {
                v.grid.off = M.grid.off.data();
                v.grid.idx = M.grid.idx.data();
            }
            return true;
        }

        // 4. Discrete GPU temporary upload
        if (!tmp_box.upload(M.box().data(), nb, st)) return false;
        v.box = tmp_box.ptr;
        if (!M.off.empty()) {
            if (!tmp_off.upload(M.off.data(), M.off.size(), st)) return false;
            v.off = tmp_off.ptr;
        }
        if (!M.mark.empty()) {
            if (!tmp_mark.upload(M.mark.data(), M.mark.size(), st)) return false;
            v.mark = tmp_mark.ptr;
        }
        if (need_grid && !M.grid.off.empty()) {
            if (!tmp_goff.upload(M.grid.off.data(), M.grid.off.size(), st)) return false;
            if (!tmp_gidx.upload(M.grid.idx.data(), M.grid.idx.size(), st)) return false;
            v.grid.off = tmp_goff.ptr;
            v.grid.idx = tmp_gidx.ptr;
        }
        return true;
    }
};

// -----------------------------------------------------------------------------
// Exact Device Geometry Primitives
// -----------------------------------------------------------------------------
__device__ __forceinline__ uint64_t morton64_dev(int32_t x, int32_t y) {
    uint64_t mx = (uint32_t)x ^ 0x80000000u;
    mx = (mx | (mx << 16)) & 0x0000FFFF0000FFFFULL;
    mx = (mx | (mx << 8))  & 0x00FF00FF00FF00FFULL;
    mx = (mx | (mx << 4))  & 0x0F0F0F0F0F0F0F0FULL;
    mx = (mx | (mx << 2))  & 0x3333333333333333ULL;
    mx = (mx | (mx << 1))  & 0x5555555555555555ULL;
    uint64_t my = (uint32_t)y ^ 0x80000000u;
    my = (my | (my << 16)) & 0x0000FFFF0000FFFFULL;
    my = (my | (my << 8))  & 0x00FF00FF00FF00FFULL;
    my = (my | (my << 4))  & 0x0F0F0F0F0F0F0F0FULL;
    my = (my | (my << 2))  & 0x3333333333333333ULL;
    my = (my | (my << 1))  & 0x5555555555555555ULL;
    return (my << 1) | mx;
}

__device__ __forceinline__ uint64_t pack_yx_dev(int32_t y, int32_t x) {
    return ((uint64_t)((uint32_t)y ^ 0x80000000u) << 32) | (uint64_t)((uint32_t)x ^ 0x80000000u);
}

__device__ __forceinline__ bool b32_eq_dev(const B32& a, const B32& b) {
    return a.x1 == b.x1 && a.y1 == b.y1 && a.x2 == b.x2 && a.y2 == b.y2;
}

__device__ __forceinline__ uint64_t area_dev(const B32& b) {
    return (uint64_t)((int64_t)b.x2 - (int64_t)b.x1) * (uint64_t)((int64_t)b.y2 - (int64_t)b.y1);
}

__device__ __forceinline__ bool joined_dev(const B32& a, const B32& b) {
    const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
    const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
    return dx >= 0 && dy >= 0 && (dx > 0 || dy > 0);
}

__device__ __forceinline__ uint32_t poly_of_dev(const GpuLayerView& L, uint32_t i) {
    if (!L.off) return i;
    uint32_t q = L.mark[i >> 4];
    while (L.off[q + 1] <= i) ++q;
    return q;
}

struct DevWindow {
    int64_t i0, i1, j0, j1;
    __device__ __forceinline__ DevWindow(const GpuGridView& g, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        if (g.nx == 0 || x2 < g.ox || y2 < g.oy) {
            i0 = 0; i1 = -1; j0 = 0; j1 = -1; return;
        }
        int64_t dx0 = x1 - g.ox; if (dx0 < 0) dx0 = 0;
        int64_t dy0 = y1 - g.oy; if (dy0 < 0) dy0 = 0;
        i0 = dx0 >> g.shx;
        j0 = dy0 >> g.shy;
        int64_t xi = (x2 - g.ox) >> g.shx;
        int64_t yi = (y2 - g.oy) >> g.shy;
        i1 = xi < g.nx - 1 ? xi : g.nx - 1;
        j1 = yi < g.ny - 1 ? yi : g.ny - 1;
    }
    __device__ __forceinline__ int64_t cells() const {
        return (i1 < i0 || j1 < j0) ? 0 : (i1 - i0 + 1) * (j1 - j0 + 1);
    }
};

// First-cell deduplication check for grid queries (matches kernel_util.hpp::query)
__device__ __forceinline__ bool is_first_cell_dev(const GpuGridView& g, const DevWindow& w,
                                                  const B32& b, int64_t i, int64_t j) {
    int64_t bi = ((int64_t)b.x1 - g.ox) >> g.shx;
    int64_t bj = ((int64_t)b.y1 - g.oy) >> g.shy;
    if (bi < w.i0) bi = w.i0;
    if (bj < w.j0) bj = w.j0;
    return bi == i && bj == j;
}

// Lock-free GPU Union-Find with deterministic minimum-index root (matches flat_kernel.cpp::Sets)
__device__ __forceinline__ uint32_t uf_find_dev(uint32_t* p, uint32_t x) {
    for (;;) {
        uint32_t q = p[x];
        if (q == x) return x;
        uint32_t r = p[q];
        if (r != q) atomicCAS(&p[x], q, r);
        x = r;
    }
}

__device__ __forceinline__ void uf_unite_dev(uint32_t* p, uint32_t a, uint32_t b) {
    for (;;) {
        a = uf_find_dev(p, a);
        b = uf_find_dev(p, b);
        if (a == b) return;
        if (a < b) { uint32_t t = a; a = b; b = t; }
        uint32_t old = atomicCAS(&p[a], a, b);
        if (old == a) return;
    }
}

// -----------------------------------------------------------------------------
// Exact register/local canonical horizontal-strip merge for small polygons (n <= MAXN)
// Identical semantics to flat_kernel.cpp::merge_boxes.
// -----------------------------------------------------------------------------
struct DevStrip { int32_t x1, x2, y1; };

template <int MAXN, bool EMIT>
__device__ inline int merge_boxes_small_dev(B32* b, int n, B32* out) {
    if (n <= 0) return 0;
    if (n == 1) {
        if (EMIT) out[0] = b[0];
        return 1;
    }
    // Insertion sort b[0..n) by x1 (n <= 32)
    for (int i = 1; i < n; ++i) {
        B32 key = b[i];
        int j = i - 1;
        while (j >= 0 && b[j].x1 > key.x1) { b[j + 1] = b[j]; --j; }
        b[j + 1] = key;
    }
    int32_t ys[2 * MAXN];
    int ny = 0;
    for (int i = 0; i < n; ++i) { ys[ny++] = b[i].y1; ys[ny++] = b[i].y2; }
    // Sort & unique ys
    for (int i = 1; i < ny; ++i) {
        int32_t key = ys[i];
        int j = i - 1;
        while (j >= 0 && ys[j] > key) { ys[j + 1] = ys[j]; --j; }
        ys[j + 1] = key;
    }
    int u = 1;
    for (int i = 1; i < ny; ++i) if (ys[i] != ys[u - 1]) ys[u++] = ys[i];
    ny = u;

    DevStrip s1[MAXN], s2[MAXN];
    DevStrip *open = s1, *cur = s2;
    int no = 0, out_n = 0;
    for (int k = 0; k < ny; ++k) {
        const int32_t y = ys[k];
        int nc = 0, p = 0;
        for (int i = 0; i < n; ++i) {
            if (b[i].y1 > y || b[i].y2 <= y) continue;
            if (nc && b[i].x1 <= cur[nc - 1].x2) {
                if (b[i].x2 > cur[nc - 1].x2) cur[nc - 1].x2 = b[i].x2;
            } else {
                cur[nc++] = DevStrip{ b[i].x1, b[i].x2, y };
            }
        }
        for (int i = 0; i < nc; ++i) {
            while (p < no && (open[p].x1 < cur[i].x1 || (open[p].x1 == cur[i].x1 && open[p].x2 != cur[i].x2))) {
                if (EMIT) out[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                ++out_n; ++p;
            }
            if (p < no && open[p].x1 == cur[i].x1) cur[i].y1 = open[p++].y1;
        }
        while (p < no) {
            if (EMIT) out[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
            ++out_n; ++p;
        }
        DevStrip* tmp = open; open = cur; cur = tmp; no = nc;
    }
    return out_n;
}

// -----------------------------------------------------------------------------
// Exact register/local box subtraction: a minus s[0..n) (n <= MAXH),
// identical vertical strip coalescing to flat_kernel.cpp::subtract.
// -----------------------------------------------------------------------------
template <int MAXH, bool EMIT>
__device__ inline int subtract_small_dev(const B32& a, B32* s, int n, B32* out) {
    if (n == 0) {
        if (EMIT) out[0] = a;
        return 1;
    }
    if (n == 1) {
        const B32 b{
            a.x1 > s[0].x1 ? a.x1 : s[0].x1,
            a.y1 > s[0].y1 ? a.y1 : s[0].y1,
            a.x2 < s[0].x2 ? a.x2 : s[0].x2,
            a.y2 < s[0].y2 ? a.y2 : s[0].y2
        };
        int cnt = 0;
        if (a.y1 < b.y1) { if (EMIT) out[cnt] = B32{ a.x1, a.y1, a.x2, b.y1 }; ++cnt; }
        if (a.x1 < b.x1) { if (EMIT) out[cnt] = B32{ a.x1, b.y1, b.x1, b.y2 }; ++cnt; }
        if (b.x2 < a.x2) { if (EMIT) out[cnt] = B32{ b.x2, b.y1, a.x2, b.y2 }; ++cnt; }
        if (b.y2 < a.y2) { if (EMIT) out[cnt] = B32{ a.x1, b.y2, a.x2, a.y2 }; ++cnt; }
        return cnt;
    }
    // Sort s[0..n) by x1 so active boxes in each y-slab are already sorted by x1!
    for (int i = 1; i < n; ++i) {
        B32 key = s[i];
        int j = i - 1;
        while (j >= 0 && s[j].x1 > key.x1) { s[j + 1] = s[j]; --j; }
        s[j + 1] = key;
    }
    int32_t ys[2 * MAXH + 2];
    int ny = 0;
    ys[ny++] = a.y1;
    ys[ny++] = a.y2;
    for (int i = 0; i < n; ++i) {
        if (s[i].y1 > a.y1 && s[i].y1 < a.y2) ys[ny++] = s[i].y1;
        if (s[i].y2 > a.y1 && s[i].y2 < a.y2) ys[ny++] = s[i].y2;
    }
    for (int i = 1; i < ny; ++i) {
        int32_t key = ys[i];
        int j = i - 1;
        while (j >= 0 && ys[j] > key) { ys[j + 1] = ys[j]; --j; }
        ys[j + 1] = key;
    }
    int u = 1;
    for (int i = 1; i < ny; ++i) if (ys[i] != ys[u - 1]) ys[u++] = ys[i];
    ny = u;

    DevStrip s1[MAXH + 2], s2[MAXH + 2];
    DevStrip *open = s1, *cur = s2;
    int no = 0, out_n = 0;
    for (int k = 0; k + 1 < ny; ++k) {
        const int32_t y = ys[k];
        int nc = 0, p = 0;
        int32_t x = a.x1;
        auto push_strip = [&](int32_t x1, int32_t x2) {
            while (p < no && (open[p].x1 < x1 || (open[p].x1 == x1 && open[p].x2 != x2))) {
                if (EMIT) out[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                ++out_n; ++p;
            }
            if (p < no && open[p].x1 == x1) cur[nc++] = open[p++];
            else cur[nc++] = DevStrip{ x1, x2, y };
        };
        for (int i = 0; i < n; ++i) {
            if (s[i].y1 > y || s[i].y2 <= y) continue;
            if (s[i].x1 > x) push_strip(x, s[i].x1 < a.x2 ? s[i].x1 : a.x2);
            if (s[i].x2 > x) x = s[i].x2;
            if (x >= a.x2) break;
        }
        if (x < a.x2) push_strip(x, a.x2);
        while (p < no) {
            if (EMIT) out[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
            ++out_n; ++p;
        }
        DevStrip* tmp = open; open = cur; cur = tmp; no = nc;
    }
    for (int p = 0; p < no; ++p) {
        if (EMIT) out[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, a.y2 };
        ++out_n;
    }
    return out_n;
}

// -----------------------------------------------------------------------------
// Exact DE-9IM polygon & edge selector predicates on device
// (exact 1-to-1 port of hier_topo.cpp::topo_poly_select / topo_edge_select)
// -----------------------------------------------------------------------------
__device__ __forceinline__ bool topo_poly_select_dev(int op, bool ov, bool edge, bool touch,
                                                     bool in, bool cont, bool eq, bool povl) {
    const int base = op & ~1;
    const bool neg = (op & 1) != 0;
    bool r = false;
    switch (base) {
    case T_INTERACT:  r = ov; break;
    case T_INSIDE:    r = in; break;
    case T_OUTSIDE:
    case T_DISJOINT:  r = !touch; break;
    case T_TOUCH:     r = edge && !ov; break;
    case T_MEET:      r = touch && !ov; break;
    case T_CUT:       r = ov && !in; break;
    case T_EQUAL:     r = eq; break;
    case T_CONTAINS:  r = cont; break;
    case T_COVERS:    r = cont; break;
    case T_COVEREDBY: r = in; break;
    case T_OVERLAPS:  r = povl; break;
    default:          r = false; break;
    }
    return neg ? !r : r;
}

__device__ __forceinline__ bool topo_edge_select_dev(int op, bool pB, bool qB) {
    const int base = op & ~1;
    const bool neg = (op & 1) != 0;
    bool r = false;
    switch (base) {
    case T_INSIDE_EDGE:       r = pB && qB; break;
    case T_OUTSIDE_EDGE:      r = !pB && !qB; break;
    case T_COINC_INSIDE_EDGE: r = pB && !qB; break;
    case T_COINC_OUTSIDE_EDGE:r = !pB && qB; break;
    default:                  r = false; break;
    }
    return neg ? !r : r;
}

// -----------------------------------------------------------------------------
// Box-level selector predicates (exact 1-to-1 port of box_select.cpp)
// -----------------------------------------------------------------------------
enum : unsigned {
    BS_OVER = 1, BS_SIDE = 2, BS_POINT = 4, BS_INSIDE = 8, BS_HOLDS = 16,
    BS_SAME = 32, BS_COVERS = 64, BS_COVERED = 128, BS_PROPER = 256
};
enum {
    BS_kInteract = 101, BS_kCut = 103, BS_kTouch = 105, BS_kInside = 107, BS_kOutside = 109,
    BS_kInsideEdge = 111, BS_kOutsideEdge = 113, BS_kCoincIn = 115, BS_kCoincOut = 117,
    BS_kEqual = 119, BS_kDisjoint = 121, BS_kMeet = 123, BS_kOverlaps = 125,
    BS_kCovers = 127, BS_kCoveredBy = 129, BS_kContains = 131
};

__device__ __forceinline__ unsigned bs_relate_dev(const B32& a, const B32& b) {
    const bool in = a.x1 >= b.x1 && a.y1 >= b.y1 && a.x2 <= b.x2 && a.y2 <= b.y2;
    const bool holds = b.x1 >= a.x1 && b.y1 >= a.y1 && b.x2 <= a.x2 && b.y2 <= a.y2;
    const int32_t x1 = a.x1 > b.x1 ? a.x1 : b.x1;
    const int32_t y1 = a.y1 > b.y1 ? a.y1 : b.y1;
    const int32_t x2 = a.x2 < b.x2 ? a.x2 : b.x2;
    const int32_t y2 = a.y2 < b.y2 ? a.y2 : b.y2;
    const bool rim = a.x1 == b.x1 || a.x2 == b.x2 || a.y1 == b.y1 || a.y2 == b.y2;
    unsigned f = (in ? (unsigned)BS_INSIDE : 0u) | (holds ? (unsigned)BS_HOLDS : 0u) |
                 (in && holds ? (unsigned)BS_SAME : 0u);
    bool side = false;
    if (x1 < x2 && y1 < y2) f |= BS_OVER | (!in && !holds ? (unsigned)BS_PROPER : 0u);
    else if (x1 < x2 || y1 < y2) { f |= BS_SIDE; side = true; }
    else f |= BS_POINT;
    if (in && (rim || side)) f |= BS_COVERED;
    if (holds && (rim || side)) f |= BS_COVERS;
    return f;
}

__device__ __forceinline__ bool bs_settled_dev(int base, unsigned f) {
    switch (base) {
    case BS_kInteract: case BS_kTouch: case BS_kMeet: return (f & BS_OVER) != 0;
    case BS_kInside: case BS_kCut: return (f & BS_INSIDE) != 0;
    case BS_kOutside: case BS_kDisjoint: return (f & (BS_OVER | BS_SIDE | BS_POINT)) != 0;
    case BS_kEqual: return (f & BS_SAME) != 0;
    case BS_kContains: return (f & BS_HOLDS) != 0;
    case BS_kCovers: return (f & BS_COVERS) != 0;
    case BS_kCoveredBy: return (f & BS_COVERED) != 0;
    default: return (f & BS_PROPER) != 0;
    }
}

__device__ __forceinline__ bool bs_holds_dev(int base, unsigned f) {
    switch (base) {
    case BS_kInteract: return (f & BS_OVER) != 0;
    case BS_kInside: return (f & BS_INSIDE) != 0;
    case BS_kOutside: case BS_kDisjoint: return (f & (BS_OVER | BS_SIDE | BS_POINT)) == 0;
    case BS_kTouch: return (f & BS_SIDE) && !(f & BS_OVER);
    case BS_kMeet: return (f & (BS_SIDE | BS_POINT)) && !(f & BS_OVER);
    case BS_kCut: return (f & BS_OVER) && !(f & BS_INSIDE);
    case BS_kEqual: return (f & BS_SAME) != 0;
    case BS_kContains: return (f & BS_HOLDS) != 0;
    case BS_kCovers: return (f & BS_COVERS) != 0;
    case BS_kCoveredBy: return (f & BS_COVERED) != 0;
    default: return (f & BS_PROPER) != 0;
    }
}

__device__ __forceinline__ B32 bs_edge_box_dev(const B32& a, int e) {
    B32 r;
    if (e <= 1) {
        const int32_t y = (e == 0) ? a.y1 : a.y2;
        r = B32{ a.x1 + 1, y, a.x2 - 1, y + 1 };
        if (r.x2 <= r.x1) { r.x1 = a.x1; r.x2 = a.x2; if (r.x2 <= r.x1) r.x2 = r.x1 + 1; }
    } else {
        const int32_t x = (e == 2) ? a.x1 : a.x2;
        r = B32{ x, a.y1 + 1, x + 1, a.y2 - 1 };
        if (r.y2 <= r.y1) { r.y1 = a.y1; r.y2 = a.y2; if (r.y2 <= r.y1) r.y2 = r.y1 + 1; }
    }
    return r;
}

__device__ __forceinline__ B32 strip_of_dev(int side, int32_t c, int32_t lo, int32_t hi) {
    switch (side) {
    case 0: return B32{ lo, c, hi, c + 1 };
    case 1: return B32{ lo, c - 1, hi, c };
    case 2: return B32{ c, lo, c + 1, hi };
    default: return B32{ c - 1, lo, c, hi };
    }
}

}  // namespace gpuk
}  // namespace flat
}  // namespace hb
