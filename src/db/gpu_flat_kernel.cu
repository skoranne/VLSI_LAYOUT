// gpu_flat_kernel.cu -- Full-GPU Manhattan computational geometry engine for NVIDIA GPUs
// (tuned for NVIDIA GB10 Blackwell sm_121 with coherent unified memory + reusable device pool).
//
// Implements:
//   - GPU adaptive spatial CSR grid build (gpu_grid_build)
//   - GPU canonical layer merge + lock-free Union-Find PNUM + bucketed/banded merge (gpu_merge_layer)
//   - GPU Booleans: OP_AND, OP_NOT, OP_OR, OP_XOR with wide-strap decomposition (gpu_bool_op)
//   - GPU Morphology: GROW & SHRINK (gpu_grow_op, gpu_shrink_op)
//   - GPU DE-9IM polygon selectors, unary predicates, and edge ops (gpu_topo_op)
//   - GPU Dimensional DRC checks: WIDTH, SPACE, ENCLOSURE (gpu_dim_op)
//   - GPU Box-by-box selectors & edge selectors (gpu_box_select)
//   - GPU Sliding-window CMP density accumulation & window scan (gpu_flat_density)

#include "gpu_flat_dev.cuh"

namespace hb {
namespace flat {
namespace gpuk {

// =============================================================================
// Section 1: GPU Hull Reduction & Adaptive Spatial Grid Build
// =============================================================================
struct HullAccum {
    int32_t x1, y1, x2, y2;
};

__global__ void k_hull_reduce(const B32* __restrict__ v, size_t n, HullAccum* __restrict__ out) {
    int32_t x1 = INT32_MAX, y1 = INT32_MAX, x2 = INT32_MIN, y2 = INT32_MIN;
    const size_t stride = (size_t)gridDim.x * blockDim.x;
    for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
        const B32 b = v[i];
        if (b.x1 < x1) x1 = b.x1;
        if (b.y1 < y1) y1 = b.y1;
        if (b.x2 > x2) x2 = b.x2;
        if (b.y2 > y2) y2 = b.y2;
    }
    __shared__ int32_t sx1[256], sy1[256], sx2[256], sy2[256];
    const int tid = threadIdx.x;
    sx1[tid] = x1; sy1[tid] = y1; sx2[tid] = x2; sy2[tid] = y2;
    __syncthreads();
    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) {
            if (sx1[tid + s] < sx1[tid]) sx1[tid] = sx1[tid + s];
            if (sy1[tid + s] < sy1[tid]) sy1[tid] = sy1[tid + s];
            if (sx2[tid + s] > sx2[tid]) sx2[tid] = sx2[tid + s];
            if (sy2[tid + s] > sy2[tid]) sy2[tid] = sy2[tid + s];
        }
        __syncthreads();
    }
    if (tid == 0) {
        atomicMin(&out->x1, sx1[0]);
        atomicMin(&out->y1, sy1[0]);
        atomicMax(&out->x2, sx2[0]);
        atomicMax(&out->y2, sy2[0]);
    }
}

static bool gpu_hull_of(const B32* d_v, size_t n, B32& h, cudaStream_t st) {
    if (n == 0) { h = B32{ 0, 0, 0, 0 }; return true; }
    DevBuf<HullAccum> d_h;
    if (!d_h.alloc(1)) return false;
    HullAccum init{ INT32_MAX, INT32_MAX, INT32_MIN, INT32_MIN };
    if (!cuda_ok(cudaMemcpyAsync(d_h.ptr, &init, sizeof(init), cudaMemcpyHostToDevice, st), "hull_init"))
        return false;
    const int bs = 256;
    const int gs = (int)std::min<size_t>((n + bs - 1) / bs, (size_t)caps().sm_count * 16);
    k_hull_reduce<<<gs, bs, 0, st>>>(d_v, n, d_h.ptr);
    HullAccum res{};
    if (!cuda_ok(cudaMemcpyAsync(&res, d_h.ptr, sizeof(res), cudaMemcpyDeviceToHost, st), "hull_d2h"))
        return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "hull_sync")) return false;
    h = B32{ res.x1, res.y1, res.x2, res.y2 };
    return true;
}

__global__ void k_grid_entries_sum(const B32* __restrict__ v, size_t n,
                                   int64_t ox, int64_t oy, int sx, int sy,
                                   unsigned long long* __restrict__ out) {
    unsigned long long t = 0;
    const size_t stride = (size_t)gridDim.x * blockDim.x;
    for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
        const B32 b = v[i];
        const int64_t cx = (((int64_t)b.x2 - ox) >> sx) - (((int64_t)b.x1 - ox) >> sx) + 1;
        const int64_t cy = (((int64_t)b.y2 - oy) >> sy) - (((int64_t)b.y1 - oy) >> sy) + 1;
        t += (unsigned long long)(cx * cy);
    }
    typedef cub::BlockReduce<unsigned long long, 256> BR;
    __shared__ typename BR::TempStorage tmp;
    const unsigned long long bs = BR(tmp).Sum(t);
    if (threadIdx.x == 0 && bs) atomicAdd(out, bs);
}

__global__ void k_grid_count_cells(const B32* __restrict__ v, size_t n,
                                   int64_t ox, int64_t oy, int64_t nx, int shx, int shy,
                                   uint32_t* __restrict__ off,
                                   uint32_t* __restrict__ wide_idx, uint32_t* __restrict__ wide_cnt) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const B32 b = v[i];
    const int64_t i0 = ((int64_t)b.x1 - ox) >> shx;
    const int64_t i1 = ((int64_t)b.x2 - ox) >> shx;
    const int64_t j0 = ((int64_t)b.y1 - oy) >> shy;
    const int64_t j1 = ((int64_t)b.y2 - oy) >> shy;
    const int64_t nc = (i1 - i0 + 1) * (j1 - j0 + 1);
    if (nc > 256) {
        const uint32_t pos = atomicAdd(wide_cnt, 1u);
        wide_idx[pos] = (uint32_t)i;
        return;
    }
    for (int64_t j = j0; j <= j1; ++j) {
        const size_t row = (size_t)(j * nx);
        for (int64_t x = i0; x <= i1; ++x) atomicAdd(&off[row + (size_t)x], 1u);
    }
}

__global__ void k_grid_count_wide(const B32* __restrict__ v, const uint32_t* __restrict__ wide_idx,
                                  uint32_t nwide, int64_t ox, int64_t oy, int64_t nx,
                                  int shx, int shy, uint32_t* __restrict__ off) {
    if (blockIdx.x >= nwide) return;
    const B32 b = v[wide_idx[blockIdx.x]];
    const int64_t i0 = ((int64_t)b.x1 - ox) >> shx;
    const int64_t i1 = ((int64_t)b.x2 - ox) >> shx;
    const int64_t j0 = ((int64_t)b.y1 - oy) >> shy;
    const int64_t j1 = ((int64_t)b.y2 - oy) >> shy;
    const int64_t w = i1 - i0 + 1;
    const int64_t tot = w * (j1 - j0 + 1);
    for (int64_t t = threadIdx.x; t < tot; t += blockDim.x) {
        const int64_t j = j0 + t / w;
        const int64_t x = i0 + t % w;
        atomicAdd(&off[(size_t)(j * nx + x)], 1u);
    }
}

__global__ void k_grid_scatter_cells(const B32* __restrict__ v, size_t n,
                                     int64_t ox, int64_t oy, int64_t nx, int shx, int shy,
                                     uint32_t* __restrict__ cur, uint32_t* __restrict__ idx) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const B32 b = v[i];
    const int64_t i0 = ((int64_t)b.x1 - ox) >> shx;
    const int64_t i1 = ((int64_t)b.x2 - ox) >> shx;
    const int64_t j0 = ((int64_t)b.y1 - oy) >> shy;
    const int64_t j1 = ((int64_t)b.y2 - oy) >> shy;
    if ((i1 - i0 + 1) * (j1 - j0 + 1) > 256) return;
    for (int64_t j = j0; j <= j1; ++j) {
        const size_t row = (size_t)(j * nx);
        for (int64_t x = i0; x <= i1; ++x) {
            const uint32_t pos = atomicAdd(&cur[row + (size_t)x], 1u);
            idx[pos] = (uint32_t)i;
        }
    }
}

__global__ void k_grid_scatter_wide(const B32* __restrict__ v, const uint32_t* __restrict__ wide_idx,
                                    uint32_t nwide, int64_t ox, int64_t oy, int64_t nx,
                                    int shx, int shy, uint32_t* __restrict__ cur, uint32_t* __restrict__ idx) {
    if (blockIdx.x >= nwide) return;
    const uint32_t bi = wide_idx[blockIdx.x];
    const B32 b = v[bi];
    const int64_t i0 = ((int64_t)b.x1 - ox) >> shx;
    const int64_t i1 = ((int64_t)b.x2 - ox) >> shx;
    const int64_t j0 = ((int64_t)b.y1 - oy) >> shy;
    const int64_t j1 = ((int64_t)b.y2 - oy) >> shy;
    const int64_t w = i1 - i0 + 1;
    const int64_t tot = w * (j1 - j0 + 1);
    for (int64_t t = threadIdx.x; t < tot; t += blockDim.x) {
        const int64_t j = j0 + t / w;
        const int64_t x = i0 + t % w;
        const uint32_t pos = atomicAdd(&cur[(size_t)(j * nx + x)], 1u);
        idx[pos] = bi;
    }
}

// Sort small cells (2 <= len <= 64) in registers/L1, classify medium (65..2048) & huge (>2048)
__global__ void k_sort_cells_small(const uint32_t* __restrict__ off, uint32_t* __restrict__ idx,
                                   size_t nc, uint32_t* __restrict__ med_cells, uint32_t* __restrict__ med_cnt,
                                   uint32_t* __restrict__ huge_cells, uint32_t* __restrict__ huge_cnt) {
    const size_t c = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= nc) return;
    const uint32_t a = off[c], z = off[c + 1];
    const uint32_t len = z - a;
    if (len <= 1) return;
    if (len > 2048) {
        const uint32_t p = atomicAdd(huge_cnt, 1u);
        huge_cells[p] = (uint32_t)c;
        return;
    }
    if (len > 64) {
        const uint32_t p = atomicAdd(med_cnt, 1u);
        med_cells[p] = (uint32_t)c;
        return;
    }
    // Insertion sort in place (len <= 64)
    uint32_t* p = idx + a;
    for (uint32_t i = 1; i < len; ++i) {
        uint32_t key = p[i];
        int j = (int)i - 1;
        while (j >= 0 && p[j] > key) { p[j + 1] = p[j]; --j; }
        p[j + 1] = key;
    }
}

// Parallel bitonic sort in shared memory for cells with 64 < len <= 2048
__global__ void k_sort_cells_block(const uint32_t* __restrict__ off, uint32_t* __restrict__ idx,
                                   const uint32_t* __restrict__ med_cells, uint32_t nmed) {
    if (blockIdx.x >= nmed) return;
    const uint32_t c = med_cells[blockIdx.x];
    const uint32_t a = off[c], len = off[c + 1] - a;
    __shared__ uint32_t s[2048];
    uint32_t p2 = 128;
    while (p2 < len) p2 <<= 1;
    for (uint32_t i = threadIdx.x; i < p2; i += blockDim.x)
        s[i] = (i < len) ? idx[a + i] : UINT32_MAX;
    __syncthreads();
    for (uint32_t k = 2; k <= p2; k <<= 1) {
        for (uint32_t j = k >> 1; j > 0; j >>= 1) {
            for (uint32_t i = threadIdx.x; i < p2; i += blockDim.x) {
                const uint32_t ixj = i ^ j;
                if (ixj > i) {
                    const uint32_t vi = s[i], vj = s[ixj];
                    const bool asc = ((i & k) == 0);
                    if ((asc && vi > vj) || (!asc && vi < vj)) {
                        s[i] = vj; s[ixj] = vi;
                    }
                }
            }
            __syncthreads();
        }
    }
    for (uint32_t i = threadIdx.x; i < len; i += blockDim.x) idx[a + i] = s[i];
}

__global__ void k_huge_bounds(const uint32_t* __restrict__ off, const uint32_t* __restrict__ cells, uint32_t n,
                              uint32_t* __restrict__ beg, uint32_t* __restrict__ end) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) { beg[i] = off[cells[i]]; end[i] = off[cells[i] + 1]; }
}

__global__ void k_huge_copy(const uint32_t* __restrict__ beg, const uint32_t* __restrict__ end, uint32_t n,
                            const uint32_t* __restrict__ from, uint32_t* __restrict__ to) {
    if (blockIdx.x >= n) return;
    const uint64_t z = end[blockIdx.x];
    for (uint64_t k = (uint64_t)beg[blockIdx.x] + threadIdx.x; k < z; k += blockDim.x) to[k] = from[k];
}

// Build adaptive spatial grid purely on GPU. Outputs device buffers d_off (nc+1), d_idx (nnz),
// and grid metadata (ox, oy, nx, ny, shx, shy).
struct DevGridResult {
    int64_t ox = 0, oy = 0, nx = 0, ny = 0;
    int shx = 0, shy = 0;
    size_t nnz = 0;
    DevBuf<uint32_t> off, idx;
    GpuGridView view() const { return GpuGridView{ ox, oy, nx, ny, shx, shy, off.ptr, idx.ptr }; }
};

static bool gpu_grid_build_dev(const B32* d_v, size_t n, double per_cell,
                               DevGridResult& g, cudaStream_t st, const B32* pre_hull = nullptr) {
    g.ox = g.oy = g.nx = g.ny = 0; g.shx = g.shy = 0; g.nnz = 0;
    if (n == 0) return true;
    B32 h;
    if (pre_hull) h = *pre_hull;
    else if (!gpu_hull_of(d_v, n, h, st)) return false;

    g.ox = h.x1; g.oy = h.y1;
    const int64_t w = (int64_t)h.x2 - h.x1;
    const int64_t ht = (int64_t)h.y2 - h.y1;
    const double side = std::sqrt((double)w * (double)ht * per_cell / (double)n);
    int sh = 0;
    while (sh < 40 && (double)((int64_t)1 << sh) < side) ++sh;
    while (((double)(w >> sh) + 1) * ((double)(ht >> sh) + 1) > 4.0 * (double)n + 1024) ++sh;

    DevBuf<unsigned long long> d_sum;
    if (!d_sum.alloc(1)) return false;
    const int rbs = 256;
    const int rgs = (int)std::min<size_t>((n + rbs - 1) / rbs, (size_t)caps().sm_count * 16);
    auto entries = [&](int sx, int sy) -> uint64_t {
        if (!d_sum.zero(st)) return UINT64_MAX;
        k_grid_entries_sum<<<rgs, rbs, 0, st>>>(d_v, n, g.ox, g.oy, sx, sy, d_sum.ptr);
        unsigned long long s = 0;
        if (!cuda_ok(cudaMemcpyAsync(&s, d_sum.ptr, sizeof(s), cudaMemcpyDeviceToHost, st), "ent_d2h"))
            return UINT64_MAX;
        if (!cuda_ok(cudaStreamSynchronize(st), "ent_sync")) return UINT64_MAX;
        return (uint64_t)s;
    };

    const uint64_t lim = 5 * (uint64_t)n + 1024;
    g.shx = g.shy = sh;
    bool coarser = false;
    uint64_t tot = entries(g.shx, g.shy);
    if (tot == UINT64_MAX) return false;
    while (tot > lim && ((w >> g.shx) || (ht >> g.shy))) {
        const uint64_t tx = (w >> g.shx) ? entries(g.shx + 1, g.shy) : UINT64_MAX;
        const uint64_t ty = (ht >> g.shy) ? entries(g.shx, g.shy + 1) : UINT64_MAX;
        if (tx == ty) { ++g.shx; ++g.shy; tot = entries(g.shx, g.shy); }
        else if (tx < ty) { ++g.shx; tot = tx; }
        else { ++g.shy; tot = ty; }
        coarser = true;
    }
    while (coarser && 2.0 * ((double)(w >> g.shx) + 1) * ((double)(ht >> g.shy) + 1) * per_cell <= (double)n) {
        const uint64_t tx = g.shx && (w >> (g.shx - 1)) ? entries(g.shx - 1, g.shy) : UINT64_MAX;
        const uint64_t ty = g.shy && (ht >> (g.shy - 1)) ? entries(g.shx, g.shy - 1) : UINT64_MAX;
        if (std::min(tx, ty) > lim) break;
        if (tx < ty) { --g.shx; tot = tx; } else { --g.shy; tot = ty; }
    }
    if (tot > UINT32_MAX) return false;

    g.nx = (w >> g.shx) + 1;
    g.ny = (ht >> g.shy) + 1;
    const size_t nc = (size_t)(g.nx * g.ny);
    if (!g.off.alloc(nc + 1) || !g.off.zero(st)) return false;

    DevBuf<uint32_t> d_wide, d_wcnt;
    if (!d_wide.alloc(n) || !d_wcnt.alloc(1) || !d_wcnt.zero(st)) return false;

    const int bs = 256;
    const int gs = (int)((n + bs - 1) / bs);
    k_grid_count_cells<<<gs, bs, 0, st>>>(d_v, n, g.ox, g.oy, g.nx, g.shx, g.shy,
                                          g.off.ptr, d_wide.ptr, d_wcnt.ptr);
    uint32_t h_wcnt = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_wcnt, d_wcnt.ptr, 4, cudaMemcpyDeviceToHost, st), "wcnt")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "wcnt_sync")) return false;
    if (h_wcnt > 0) {
        k_grid_count_wide<<<h_wcnt, 256, 0, st>>>(d_v, d_wide.ptr, h_wcnt, g.ox, g.oy, g.nx, g.shx, g.shy, g.off.ptr);
    }

    // Exclusive prefix sum on g.off[0..nc]
    size_t scan_bytes = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, scan_bytes, g.off.ptr, g.off.ptr, nc + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(scan_bytes, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, scan_bytes, g.off.ptr, g.off.ptr, nc + 1, st), "grid_scan"))
        return false;

    uint32_t h_nnz = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_nnz, g.off.ptr + nc, 4, cudaMemcpyDeviceToHost, st), "nnz_d2h")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "nnz_sync")) return false;
    g.nnz = h_nnz;
    if (!g.idx.alloc(g.nnz)) return false;

    DevBuf<uint32_t> d_cur;
    if (!d_cur.alloc(nc + 1)) return false;
    if (!cuda_ok(cudaMemcpyAsync(d_cur.ptr, g.off.ptr, (nc + 1) * 4, cudaMemcpyDeviceToDevice, st), "cur_copy"))
        return false;
    k_grid_scatter_cells<<<gs, bs, 0, st>>>(d_v, n, g.ox, g.oy, g.nx, g.shx, g.shy, d_cur.ptr, g.idx.ptr);
    if (h_wcnt > 0) {
        k_grid_scatter_wide<<<h_wcnt, 256, 0, st>>>(d_v, d_wide.ptr, h_wcnt, g.ox, g.oy, g.nx,
                                                    g.shx, g.shy, d_cur.ptr, g.idx.ptr);
    }
    d_cur.reset();
    d_wide.reset();

    // Sort each cell's idx list ascending for exact determinism
    DevBuf<uint32_t> d_med, d_huge, d_cnts;
    // a huge cell has more than 2048 of the nnz entries, so there are at most nnz / 2049 of them
    if (!d_med.alloc(nc) || !d_huge.alloc(std::min<size_t>(nc, g.nnz / 2049 + 1)) || !d_cnts.alloc(2) || !d_cnts.zero(st))
        return false;
    k_sort_cells_small<<<(int)((nc + bs - 1) / bs), bs, 0, st>>>(
        g.off.ptr, g.idx.ptr, nc, d_med.ptr, d_cnts.ptr, d_huge.ptr, d_cnts.ptr + 1);
    uint32_t h_cnts[2] = { 0, 0 };
    if (!cuda_ok(cudaMemcpyAsync(h_cnts, d_cnts.ptr, 8, cudaMemcpyDeviceToHost, st), "scnt")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "scnt_sync")) return false;
    if (h_cnts[0] > 0) {
        k_sort_cells_block<<<h_cnts[0], 256, 0, st>>>(g.off.ptr, g.idx.ptr, d_med.ptr, h_cnts[0]);
    }
    if (h_cnts[1] > 0) {                                         // all cells with > 2048 entries in one sort
        const uint32_t nh = h_cnts[1];
        DevBuf<uint32_t> d_beg, d_end, d_out;
        if (!d_beg.alloc(nh) || !d_end.alloc(nh) || !d_out.alloc(g.nnz)) return false;
        k_huge_bounds<<<(int)((nh + bs - 1) / bs), bs, 0, st>>>(g.off.ptr, d_huge.ptr, nh, d_beg.ptr, d_end.ptr);
        auto sort = [&](void* tmp, size_t& bytes) {
            return cub::DeviceSegmentedSort::SortKeys(tmp, bytes, (const uint32_t*)g.idx.ptr, d_out.ptr, (int64_t)g.nnz, (int64_t)nh,
                                                      (const uint32_t*)d_beg.ptr, (const uint32_t*)d_end.ptr, st);
        };
        size_t sb = 0;
        if (!cuda_ok(sort(nullptr, sb), "cub")) return false;
        if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(sort(d_tmp.ptr, sb), "cub")) return false;
        k_huge_copy<<<nh, 256, 0, st>>>(d_beg.ptr, d_end.ptr, nh, d_out.ptr, g.idx.ptr);
    }
    return cuda_ok(cudaStreamSynchronize(st), "grid_build_done");
}

// =============================================================================
// Section 2: GPU Merge Layer (Sort/Dedup + Union-Find PNUM + Bucketed/Banded Merge)
// =============================================================================
__global__ void k_flag_valid_b32(const B32* __restrict__ v, size_t n, uint8_t* __restrict__ fl) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) fl[i] = (v[i].x1 < v[i].x2 && v[i].y1 < v[i].y2) ? 1u : 0u;
}

__global__ void k_make_key_yx2(const B32* __restrict__ v, size_t n,
                               uint64_t* __restrict__ key, uint32_t* __restrict__ idx) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        key[i] = pack_yx_dev(v[i].y2, v[i].x2);
        idx[i] = (uint32_t)i;
    }
}

__global__ void k_gather_make_morton1(const B32* __restrict__ src, const uint32_t* __restrict__ perm,
                                      size_t n, B32* __restrict__ dst,
                                      uint64_t* __restrict__ key, uint32_t* __restrict__ idx) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = src[perm[i]];
        dst[i] = b;
        key[i] = morton64_dev(b.x1, b.y1);
        idx[i] = (uint32_t)i;
    }
}

__global__ void k_gather_b32(const B32* __restrict__ src, const uint32_t* __restrict__ perm,
                             size_t n, B32* __restrict__ dst) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) dst[i] = src[perm[i]];
}

__global__ void k_flag_unique_b32(const B32* __restrict__ v, size_t n, uint8_t* __restrict__ fl) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) fl[i] = (i == 0 || !b32_eq_dev(v[i], v[i - 1])) ? 1u : 0u;
}

__global__ void k_uf_init(uint32_t* __restrict__ p, size_t n) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) p[i] = (uint32_t)i;
}

__global__ void k_uf_unite_normal(const B32* __restrict__ raw, const uint32_t* __restrict__ off,
                                  const uint32_t* __restrict__ idx, size_t nc,
                                  uint32_t* __restrict__ parent,
                                  uint32_t* __restrict__ crowded, uint32_t* __restrict__ ncrowd) {
    const size_t c = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (c >= nc) return;
    const uint32_t a = off[c], z = off[c + 1];
    const uint32_t len = z - a;
    if (len <= 1) return;
    if (len > 32) {
        const uint32_t pos = atomicAdd(ncrowd, 1u);
        crowded[pos] = (uint32_t)c;
        return;
    }
    for (uint32_t i = a; i < z; ++i) {
        const uint32_t ia = idx[i];
        const B32 ba = raw[ia];
        for (uint32_t j = i + 1; j < z; ++j) {
            const uint32_t ib = idx[j];
            if (joined_dev(ba, raw[ib])) uf_unite_dev(parent, ia, ib);
        }
    }
}

// 1 block (256 threads) per crowded cell (> 32 entries).
// Uses shared memory sort by x1 when len <= 2048; parallel outer-i sweep for any size.
__global__ void k_uf_unite_crowded(const B32* __restrict__ raw, const uint32_t* __restrict__ off,
                                   const uint32_t* __restrict__ idx, const uint32_t* __restrict__ crowded,
                                   uint32_t ncrowd, uint32_t* __restrict__ parent) {
    if (blockIdx.x >= ncrowd) return;
    const uint32_t c = crowded[blockIdx.x];
    const uint32_t a = off[c], z = off[c + 1];
    const uint32_t len = z - a;
    if (len <= 2048) {
        __shared__ int32_t sx1[2048];
        __shared__ uint32_t sid[2048];
        uint32_t p2 = 64;
        while (p2 < len) p2 <<= 1;
        for (uint32_t i = threadIdx.x; i < p2; i += blockDim.x) {
            if (i < len) { const uint32_t id = idx[a + i]; sx1[i] = raw[id].x1; sid[i] = id; }
            else { sx1[i] = INT32_MAX; sid[i] = UINT32_MAX; }
        }
        __syncthreads();
        for (uint32_t k = 2; k <= p2; k <<= 1) {
            for (uint32_t j = k >> 1; j > 0; j >>= 1) {
                for (uint32_t i = threadIdx.x; i < p2; i += blockDim.x) {
                    const uint32_t ixj = i ^ j;
                    if (ixj > i) {
                        const int32_t xi = sx1[i], xj = sx1[ixj];
                        const bool asc = ((i & k) == 0);
                        if ((asc && xi > xj) || (!asc && xi < xj)) {
                            sx1[i] = xj; sx1[ixj] = xi;
                            const uint32_t ti = sid[i]; sid[i] = sid[ixj]; sid[ixj] = ti;
                        }
                    }
                }
                __syncthreads();
            }
        }
        for (uint32_t i = threadIdx.x; i < len; i += blockDim.x) {
            const uint32_t ia = sid[i];
            const B32 ba = raw[ia];
            for (uint32_t j = i + 1; j < len && sx1[j] <= ba.x2; ++j) {
                const uint32_t ib = sid[j];
                if (joined_dev(ba, raw[ib])) uf_unite_dev(parent, ia, ib);
            }
        }
    } else {
        // Ultra-crowded cell (> 2048 entries): all 256 threads divide i cooperatively
        for (uint32_t i = threadIdx.x; i < len; i += blockDim.x) {
            const uint32_t ia = idx[a + i];
            const B32 ba = raw[ia];
            for (uint32_t j = i + 1; j < len; ++j) {
                const uint32_t ib = idx[a + j];
                if (joined_dev(ba, raw[ib])) uf_unite_dev(parent, ia, ib);
            }
        }
    }
}

__global__ void k_uf_flatten_mark(uint32_t* __restrict__ parent, uint32_t* __restrict__ is_root, size_t n) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const uint32_t r = uf_find_dev(parent, (uint32_t)i);
    parent[i] = r;
    is_root[i] = (r == (uint32_t)i) ? 1u : 0u;
}

__global__ void k_count_poly_boxes(const uint32_t* __restrict__ parent, const uint32_t* __restrict__ root_pid,
                                   uint32_t* __restrict__ poly_cnt, size_t n) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) atomicAdd(&poly_cnt[root_pid[parent[i]]], 1u);
}

__global__ void k_scatter_poly_boxes(const B32* __restrict__ raw, const uint32_t* __restrict__ parent,
                                     const uint32_t* __restrict__ root_pid, uint32_t* __restrict__ poly_cur,
                                     B32* __restrict__ pbox, size_t n) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const uint32_t pos = atomicAdd(&poly_cur[root_pid[parent[i]]], 1u);
        pbox[pos] = raw[i];
    }
}

// -----------------------------------------------------------------------------
// Bucketed GPU Per-Polygon Canonical Horizontal-Strip Merge
//   Bucket 0: m == 1   (direct copy)
//   Bucket 1: 2..32    (1 thread/poly in registers/local mem)
//   Bucket 2: 33..512  (1 block of 128 threads/poly in shared mem with 512-bit active mask!)
//   Bucket 3: m > 512  (GPU Banded Y-Merge + seam stitch)
// -----------------------------------------------------------------------------
__global__ void k_classify_poly_buckets(const uint32_t* __restrict__ poff, uint32_t np,
                                        uint32_t* __restrict__ b1_ids, uint32_t* __restrict__ b2_ids,
                                        uint32_t* __restrict__ b3_ids, uint32_t* __restrict__ bcnts,
                                        uint32_t* __restrict__ out_cnt) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    const uint32_t m = poff[q + 1] - poff[q];
    if (m <= 1) {
        out_cnt[q] = m;
    } else if (m <= 32) {
        const uint32_t p = atomicAdd(&bcnts[0], 1u);
        b1_ids[p] = q;
    } else if (m <= 512) {
        const uint32_t p = atomicAdd(&bcnts[1], 1u);
        b2_ids[p] = q;
    } else {
        const uint32_t p = atomicAdd(&bcnts[2], 1u);
        b3_ids[p] = q;
    }
}

template <bool EMIT>
__global__ void k_merge_bucket1(const B32* __restrict__ pbox, const uint32_t* __restrict__ poff,
                                const uint32_t* __restrict__ b1_ids, uint32_t nb1,
                                uint32_t* __restrict__ out_cnt_or_off, B32* __restrict__ out) {
    const uint32_t tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= nb1) return;
    const uint32_t q = b1_ids[tid];
    const uint32_t a = poff[q], m = poff[q + 1] - a;
    B32 loc[32];
    for (uint32_t i = 0; i < m; ++i) loc[i] = pbox[a + i];
    if (!EMIT) {
        out_cnt_or_off[q] = (uint32_t)merge_boxes_small_dev<32, false>(loc, (int)m, nullptr);
    } else {
        merge_boxes_small_dev<32, true>(loc, (int)m, out + out_cnt_or_off[q]);
    }
}

// 1 block (128 threads = 4 warps) per polygon with 33 <= m <= 512 boxes.
// Shared memory: sb[512] (8 KB) + sys[1024] (4 KB) + open/cur[512] (12 KB) = 24 KB!
template <bool EMIT>
__global__ void k_merge_bucket2(const B32* __restrict__ pbox, const uint32_t* __restrict__ poff,
                                const uint32_t* __restrict__ b2_ids, uint32_t nb2,
                                uint32_t* __restrict__ out_cnt_or_off, B32* __restrict__ out) {
    if (blockIdx.x >= nb2) return;
    const uint32_t q = b2_ids[blockIdx.x];
    const uint32_t a = poff[q], m = poff[q + 1] - a;
    __shared__ B32 sb[512];
    __shared__ int32_t sys[1024];
    __shared__ DevStrip s1[512], s2[512];
    __shared__ uint32_t s_act[16];
    __shared__ int s_ny;

    const uint32_t tid = threadIdx.x;
    uint32_t p2 = 64;
    while (p2 < m) p2 <<= 1;
    for (uint32_t i = tid; i < p2; i += blockDim.x) {
        if (i < m) sb[i] = pbox[a + i];
        else sb[i] = B32{ INT32_MAX, INT32_MAX, INT32_MAX, INT32_MAX };
    }
    __syncthreads();
    // Parallel bitonic sort of sb[0..p2) by x1
    for (uint32_t k = 2; k <= p2; k <<= 1) {
        for (uint32_t j = k >> 1; j > 0; j >>= 1) {
            for (uint32_t i = tid; i < p2; i += blockDim.x) {
                const uint32_t ixj = i ^ j;
                if (ixj > i) {
                    const bool asc = ((i & k) == 0);
                    if ((asc && sb[i].x1 > sb[ixj].x1) || (!asc && sb[i].x1 < sb[ixj].x1)) {
                        B32 t = sb[i]; sb[i] = sb[ixj]; sb[ixj] = t;
                    }
                }
            }
            __syncthreads();
        }
    }
    // Extract 2*m Y-coordinates and parallel bitonic sort
    const uint32_t p2y = p2 << 1;
    for (uint32_t i = tid; i < p2y; i += blockDim.x) {
        if (i < m) sys[i] = sb[i].y1;
        else if (i < 2 * m) sys[i] = sb[i - m].y2;
        else sys[i] = INT32_MAX;
    }
    __syncthreads();
    for (uint32_t k = 2; k <= p2y; k <<= 1) {
        for (uint32_t j = k >> 1; j > 0; j >>= 1) {
            for (uint32_t i = tid; i < p2y; i += blockDim.x) {
                const uint32_t ixj = i ^ j;
                if (ixj > i) {
                    const bool asc = ((i & k) == 0);
                    if ((asc && sys[i] > sys[ixj]) || (!asc && sys[i] < sys[ixj])) {
                        int32_t t = sys[i]; sys[i] = sys[ixj]; sys[ixj] = t;
                    }
                }
            }
            __syncthreads();
        }
    }
    if (tid == 0) {
        int u = 1;
        for (uint32_t i = 1; i < 2 * m; ++i)
            if (sys[i] != sys[u - 1]) sys[u++] = sys[i];
        s_ny = u;
    }
    __syncthreads();

    const int ny = s_ny;
    const uint32_t nw = (m + 31) >> 5;
    const uint32_t warp = tid >> 5;
    const uint32_t lane = tid & 31;
    DevStrip *open = s1, *cur = s2;
    int no = 0, out_n = 0;
    B32* dst = EMIT ? (out + out_cnt_or_off[q]) : nullptr;

    for (int k = 0; k < ny; ++k) {
        const int32_t y = sys[k];
        // 4 warps cooperatively build 512-bit active mask in parallel!
        for (uint32_t w = warp; w < nw; w += 4) {
            const uint32_t idx = (w << 5) + lane;
            const bool act = (idx < m) && (sb[idx].y1 <= y && sb[idx].y2 > y);
            const uint32_t mask = __ballot_sync(0xffffffffu, act);
            if (lane == 0) s_act[w] = mask;
        }
        __syncthreads();
        if (tid == 0) {
            int nc = 0, p = 0;
            for (uint32_t w = 0; w < nw; ++w) {
                uint32_t mask = s_act[w];
                while (mask) {
                    const int bit = __ffs(mask) - 1;
                    mask &= mask - 1;
                    const B32 bx = sb[(w << 5) + bit];
                    if (nc && bx.x1 <= cur[nc - 1].x2) {
                        if (bx.x2 > cur[nc - 1].x2) cur[nc - 1].x2 = bx.x2;
                    } else {
                        cur[nc++] = DevStrip{ bx.x1, bx.x2, y };
                    }
                }
            }
            for (int i = 0; i < nc; ++i) {
                while (p < no && (open[p].x1 < cur[i].x1 || (open[p].x1 == cur[i].x1 && open[p].x2 != cur[i].x2))) {
                    if (EMIT) dst[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                    ++out_n; ++p;
                }
                if (p < no && open[p].x1 == cur[i].x1) cur[i].y1 = open[p++].y1;
            }
            while (p < no) {
                if (EMIT) dst[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                ++out_n; ++p;
            }
            DevStrip* tmp = open; open = cur; cur = tmp; no = nc;
        }
        __syncthreads();
    }
    if (tid == 0 && !EMIT) out_cnt_or_off[q] = (uint32_t)out_n;
}

__global__ void k_copy_bucket0(const B32* __restrict__ pbox, const uint32_t* __restrict__ poff,
                               const uint32_t* __restrict__ out_off, uint32_t np, B32* __restrict__ out) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    if (poff[q + 1] - poff[q] == 1) out[out_off[q]] = pbox[poff[q]];
}

__global__ void k_build_mark(const uint32_t* __restrict__ off, uint32_t np, uint32_t* __restrict__ mark) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    const uint32_t k0 = (off[q] + 15u) >> 4;
    const uint32_t e = off[q + 1];
    for (uint32_t k = k0; (k << 4) < e; ++k) mark[k] = q;
}

// -----------------------------------------------------------------------------
// Giant-Polygon GPU Banded Y-Merge (m > 512, e.g. power/clock meshes & MW4x4 shrink)
// Splits Y into up to 4096 bands on GPU, runs k_merge_bucket2 on every band <= 512
// (and parallel CPU sweep_merge only on any ultra-tall-wire band > 512), then stitches seams.
// -----------------------------------------------------------------------------
__global__ void k_sample_y1(const B32* __restrict__ b, uint32_t n, uint32_t step,
                            int32_t* __restrict__ ys, uint32_t ns) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < ns) {
        const uint32_t idx = (uint32_t)min((uint64_t)i * step, (uint64_t)(n - 1));
        ys[i] = b[idx].y1;
    }
}

__device__ __forceinline__ uint32_t upper_bound_i32(const int32_t* a, uint32_t n, int32_t v) {
    uint32_t lo = 0, hi = n;
    while (lo < hi) {
        uint32_t m = (lo + hi) >> 1;
        if (a[m] <= v) lo = m + 1; else hi = m;
    }
    return lo;
}

__device__ __forceinline__ uint32_t lower_bound_i32(const int32_t* a, uint32_t n, int32_t v) {
    uint32_t lo = 0, hi = n;
    while (lo < hi) {
        uint32_t m = (lo + hi) >> 1;
        if (a[m] < v) lo = m + 1; else hi = m;
    }
    return lo;
}

__global__ void k_band_count(const B32* __restrict__ b, uint32_t n,
                             const int32_t* __restrict__ cut, uint32_t ncut,
                             uint32_t* __restrict__ bcnt) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const B32 x = b[i];
    const uint32_t lo = upper_bound_i32(cut, ncut, x.y1);
    const uint32_t hi = lower_bound_i32(cut, ncut, x.y2);
    for (uint32_t k = lo; k <= hi; ++k) atomicAdd(&bcnt[k], 1u);
}

__global__ void k_band_scatter(const B32* __restrict__ b, uint32_t n,
                               const int32_t* __restrict__ cut, uint32_t ncut,
                               uint32_t* __restrict__ bcur, B32* __restrict__ dst) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const B32 x = b[i];
    const uint32_t nk = ncut + 1;
    const uint32_t lo = upper_bound_i32(cut, ncut, x.y1);
    const uint32_t hi = lower_bound_i32(cut, ncut, x.y2);
    for (uint32_t k = lo; k <= hi; ++k) {
        const int32_t y1 = (k > 0 && cut[k - 1] > x.y1) ? cut[k - 1] : x.y1;
        const int32_t y2 = (k + 1 < nk && cut[k] < x.y2) ? cut[k] : x.y2;
        const uint32_t pos = atomicAdd(&bcur[k], 1u);
        dst[pos] = B32{ x.x1, y1, x.x2, y2 };
    }
}

__global__ void k_scatter_u32(const uint32_t* __restrict__ ids, const uint32_t* __restrict__ vals,
                              uint32_t n, uint32_t* __restrict__ dst) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) dst[ids[i]] = vals[i];
}

__global__ void k_copy_spans_b32(const B32* __restrict__ src, const uint32_t* __restrict__ src_off,
                                 const uint32_t* __restrict__ dst_off, const uint32_t* __restrict__ len,
                                 uint32_t nspans, B32* __restrict__ dst) {
    const uint32_t s = blockIdx.x;
    if (s >= nspans) return;
    const uint32_t a = src_off[s], d = dst_off[s], m = len[s];
    for (uint32_t i = threadIdx.x; i < m; i += blockDim.x) dst[d + i] = src[a + i];
}

static bool gpu_merge_giant_poly(const B32* d_poly, uint32_t n, std::vector<B32>& out, cudaStream_t st) {
    out.clear();
    if (n == 0) return true;
    const uint32_t ns = std::min<uint32_t>(n, 32768u);
    const uint32_t step = std::max<uint32_t>(1u, n / ns);
    DevBuf<int32_t> d_sy;
    if (!d_sy.alloc(ns)) return false;
    k_sample_y1<<<(ns + 255) / 256, 256, 0, st>>>(d_poly, n, step, d_sy.ptr, ns);
    std::vector<int32_t> h_sy(ns);
    if (!fast_d2h(h_sy.data(), d_sy.ptr, (size_t)ns * 4, st)) return false;
    std::sort(h_sy.begin(), h_sy.end());

    // Choose band count so bands have ~256 boxes each (fitting k_merge_bucket2's 512 shared-mem limit!)
    // while keeping total clipped boxes <= 2*n (same guard as CPU merge_big).
    std::vector<int32_t> h_cut;
    DevBuf<int32_t> d_cut;
    DevBuf<uint32_t> d_bcnt;
    std::vector<uint32_t> h_bcnt;
    uint32_t nk = 1;
    uint64_t tot = n;
    for (uint32_t want = std::min<uint32_t>(8192u, std::max<uint32_t>(2u, n / 192u));; want >>= 1) {
        h_cut.clear();
        for (uint32_t k = 1; k < want; ++k) {
            const int32_t y = h_sy[(size_t)k * h_sy.size() / want];
            if (y > h_sy[0] && (h_cut.empty() || y > h_cut.back())) h_cut.push_back(y);
        }
        nk = (uint32_t)h_cut.size() + 1;
        if (!d_bcnt.alloc(nk + 1) || !d_bcnt.zero(st)) return false;
        if (!h_cut.empty() && !d_cut.upload(h_cut.data(), h_cut.size(), st)) return false;
        k_band_count<<<(n + 255) / 256, 256, 0, st>>>(
            d_poly, n, h_cut.empty() ? nullptr : d_cut.ptr, (uint32_t)h_cut.size(), d_bcnt.ptr);
        h_bcnt.resize(nk);
        if (!cuda_ok(cudaMemcpyAsync(h_bcnt.data(), d_bcnt.ptr, nk * 4, cudaMemcpyDeviceToHost, st), "bcnt"))
            return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "bcnt_sync")) return false;
        tot = 0;
        for (uint32_t c : h_bcnt) tot += c;
        if (tot <= 2ull * n || want <= 2u) break;
    }

    // Prefix sum of band offsets
    std::vector<uint32_t> h_boff(nk + 1, 0);
    for (uint32_t k = 0; k < nk; ++k) h_boff[k + 1] = h_boff[k] + h_bcnt[k];
    DevBuf<uint32_t> d_boff, d_bcur;
    DevBuf<B32> d_bbox;
    if (!d_boff.upload(h_boff.data(), nk + 1, st) ||
        !d_bcur.upload(h_boff.data(), nk + 1, st) ||
        !d_bbox.alloc((size_t)tot))
        return false;
    k_band_scatter<<<(n + 255) / 256, 256, 0, st>>>(
        d_poly, n, h_cut.empty() ? nullptr : d_cut.ptr, (uint32_t)h_cut.size(), d_bcur.ptr, d_bbox.ptr);
    d_bcur.reset();

    // Classify bands: <= 512 run on GPU via k_merge_bucket1/2; > 512 run parallel CPU sweep_merge
    std::vector<uint32_t> gpu_small, gpu_med, cpu_big;
    for (uint32_t k = 0; k < nk; ++k) {
        const uint32_t m = h_bcnt[k];
        if (m == 0) continue;
        if (m <= 32) gpu_small.push_back(k);
        else if (m <= 512) gpu_med.push_back(k);
        else cpu_big.push_back(k);
    }

    std::vector<std::vector<B32>> part(nk);
    // Run GPU bands
    if (!gpu_small.empty() || !gpu_med.empty()) {
        DevBuf<uint32_t> d_out_cnt;
        if (!d_out_cnt.alloc(nk + 1) || !d_out_cnt.zero(st)) return false;
        DevBuf<uint32_t> d_gs, d_gm;
        if (!gpu_small.empty()) {
            if (!d_gs.upload(gpu_small.data(), gpu_small.size(), st)) return false;
            k_merge_bucket1<false><<<(int)((gpu_small.size() + 255) / 256), 256, 0, st>>>(
                d_bbox.ptr, d_boff.ptr, d_gs.ptr, (uint32_t)gpu_small.size(), d_out_cnt.ptr, nullptr);
        }
        if (!gpu_med.empty()) {
            if (!d_gm.upload(gpu_med.data(), gpu_med.size(), st)) return false;
            k_merge_bucket2<false><<<(int)gpu_med.size(), 128, 0, st>>>(
                d_bbox.ptr, d_boff.ptr, d_gm.ptr, (uint32_t)gpu_med.size(), d_out_cnt.ptr, nullptr);
        }
        std::vector<uint32_t> h_ocnt(nk + 1, 0);
        if (!cuda_ok(cudaMemcpyAsync(h_ocnt.data(), d_out_cnt.ptr, nk * 4, cudaMemcpyDeviceToHost, st), "gmcnt"))
            return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "gmcnt_sync")) return false;
        std::vector<uint32_t> h_ooff(nk + 1, 0);
        for (uint32_t k = 0; k < nk; ++k) h_ooff[k + 1] = h_ooff[k] + h_ocnt[k];
        if (h_ooff[nk] > 0) {
            DevBuf<uint32_t> d_ooff;
            DevBuf<B32> d_gout;
            if (!d_ooff.upload(h_ooff.data(), nk + 1, st) || !d_gout.alloc(h_ooff[nk])) return false;
            if (!gpu_small.empty()) {
                k_merge_bucket1<true><<<(int)((gpu_small.size() + 255) / 256), 256, 0, st>>>(
                    d_bbox.ptr, d_boff.ptr, d_gs.ptr, (uint32_t)gpu_small.size(), d_ooff.ptr, d_gout.ptr);
            }
            if (!gpu_med.empty()) {
                k_merge_bucket2<true><<<(int)gpu_med.size(), 128, 0, st>>>(
                    d_bbox.ptr, d_boff.ptr, d_gm.ptr, (uint32_t)gpu_med.size(), d_ooff.ptr, d_gout.ptr);
            }
            std::vector<B32> h_gout(h_ooff[nk]);
            if (!fast_d2h(h_gout.data(), d_gout.ptr, h_ooff[nk] * sizeof(B32), st)) return false;
            auto assign_vec = [&](const std::vector<uint32_t>& ks) {
                detail::par_for(ks.size(), true, 16, [&](size_t idx) {
                    const uint32_t k = ks[idx];
                    auto& dst = part[k];
                    dst.assign(h_gout.begin() + h_ooff[k], h_gout.begin() + h_ooff[k + 1]);
                    std::sort(dst.begin(), dst.end(), [](const B32& p, const B32& q) {
                        return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1;
                    });
                });
            };
            assign_vec(gpu_small);
            assign_vec(gpu_med);
        }
    }

    // Run any ultra-dense bands (> 512 boxes) in parallel on CPU threads (batched GPU gather + fast_d2h!)
    if (!cpu_big.empty()) {
        const uint32_t ncb = (uint32_t)cpu_big.size();
        std::vector<uint32_t> cb_src(ncb), cb_dst(ncb), cb_len(ncb);
        uint32_t tot_cb = 0;
        for (uint32_t i = 0; i < ncb; ++i) {
            const uint32_t k = cpu_big[i];
            cb_src[i] = h_boff[k];
            cb_dst[i] = tot_cb;
            cb_len[i] = h_bcnt[k];
            tot_cb += h_bcnt[k];
        }
        DevBuf<uint32_t> d_cs, d_cd, d_cl;
        DevBuf<B32> d_cb_flat;
        if (!d_cs.upload(cb_src.data(), ncb, st) || !d_cd.upload(cb_dst.data(), ncb, st) ||
            !d_cl.upload(cb_len.data(), ncb, st) || !d_cb_flat.alloc(tot_cb))
            return false;
        k_copy_spans_b32<<<(int)ncb, 256, 0, st>>>(d_bbox.ptr, d_cs.ptr, d_cd.ptr, d_cl.ptr, ncb, d_cb_flat.ptr);
        std::vector<B32> h_cb_flat(tot_cb);
        if (!fast_d2h(h_cb_flat.data(), d_cb_flat.ptr, (size_t)tot_cb * sizeof(B32), st)) return false;
        detail::par_for(ncb, true, 1, [&](size_t i) {
            const uint32_t k = cpu_big[i];
            const B32* base = h_cb_flat.data() + cb_dst[i];
            const uint32_t m = cb_len[i];
            std::vector<TBox> t;
            std::vector<Box> o;
            t.reserve(m);
            for (uint32_t j = 0; j < m; ++j) t.push_back(TBox{ base[j].x1, base[j].y1, base[j].x2, base[j].y2, 0 });
            sweep_merge(t.data(), t.data() + t.size(), o);
            std::sort(o.begin(), o.end(), [](const Box& p, const Box& q) {
                return p.y1 != q.y1 ? p.y1 < q.y1 : p.x1 < q.x1;
            });
            part[k].reserve(o.size());
            for (const auto& x : o)
                part[k].push_back(B32{ (int32_t)x.x1, (int32_t)x.y1, (int32_t)x.x2, (int32_t)x.y2 });
        });
    }

    // Stitch horizontal seams upward (identical to flat_kernel.cpp::merge_big)
    struct End { int32_t x1, x2; size_t k, i; };
    std::vector<End> open, next;
    for (size_t k = 0; k < nk; ++k) {
        auto& p = part[k];
        next.clear();
        size_t j = 0;
        const bool below = k > 0, above = k + 1 < nk;
        for (size_t i = 0; i < p.size(); ++i) {
            B32& b = p[i];
            size_t kk = k, ii = i;
            if (below && b.y1 == h_cut[k - 1]) {
                while (j < open.size() && open[j].x1 < b.x1) ++j;
                if (j < open.size() && open[j].x1 == b.x1 && open[j].x2 == b.x2) {
                    kk = open[j].k; ii = open[j].i; part[kk][ii].y2 = b.y2;
                }
            }
            if (above && b.y2 == h_cut[k]) next.push_back(End{ b.x1, b.x2, kk, ii });
            if (kk != k) b.y2 = b.y1;
        }
        std::sort(next.begin(), next.end(), [](const End& a, const End& b) { return a.x1 < b.x1; });
        open.swap(next);
    }
    detail::par_for(nk, true, 16, [&](size_t k) {
        auto& p = part[k];
        p.erase(std::remove_if(p.begin(), p.end(), [](const B32& b) { return b.y1 == b.y2; }), p.end());
    });
    std::vector<size_t> o(nk + 1, 0);
    for (size_t k = 0; k < nk; ++k) o[k + 1] = o[k] + part[k].size();
    out.resize(o[nk]);
    detail::par_for(nk, true, 16, [&](size_t k) {
        if (!part[k].empty()) std::memcpy(out.data() + o[k], part[k].data(), part[k].size() * sizeof(B32));
    });
    return true;
}

// Reusable bucketed per-polygon canonical merge: takes contiguous per-polygon boxes d_pbox
// with CSR offsets d_poff[0..np], outputs merged boxes d_out[0..nm) and d_out_off[0..np].
static bool gpu_merge_polygons_bucketed(const B32* d_pbox, const uint32_t* d_poff, uint32_t np,
                                        DevBuf<B32>& d_out, DevBuf<uint32_t>& d_out_off,
                                        uint32_t& nm_out, cudaStream_t st) {
    nm_out = 0;
    if (np == 0) {
        if (!d_out_off.alloc(1) || !d_out_off.zero(st)) return false;
        return true;
    }
    DevBuf<uint32_t> d_b1, d_b2, d_b3, d_bcnts;
    if (!d_b1.alloc(np) || !d_b2.alloc(np) || !d_b3.alloc(np) ||
        !d_bcnts.alloc(3) || !d_bcnts.zero(st) ||
        !d_out_off.alloc(np + 1) || !d_out_off.zero(st))
        return false;

    const int bs = 256;
    k_classify_poly_buckets<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(
        d_poff, np, d_b1.ptr, d_b2.ptr, d_b3.ptr, d_bcnts.ptr, d_out_off.ptr);
    uint32_t h_bcnts[3] = { 0, 0, 0 };
    if (!cuda_ok(cudaMemcpyAsync(h_bcnts, d_bcnts.ptr, 12, cudaMemcpyDeviceToHost, st), "bcnts_d2h"))
        return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "bcnts_sync")) return false;

    // Pass 1: count merged boxes for Bucket 1 (2..32) and Bucket 2 (33..512)
    if (h_bcnts[0] > 0) {
        k_merge_bucket1<false><<<(int)((h_bcnts[0] + bs - 1) / bs), bs, 0, st>>>(
            d_pbox, d_poff, d_b1.ptr, h_bcnts[0], d_out_off.ptr, nullptr);
    }
    if (h_bcnts[1] > 0) {
        k_merge_bucket2<false><<<(int)h_bcnts[1], 128, 0, st>>>(
            d_pbox, d_poff, d_b2.ptr, h_bcnts[1], d_out_off.ptr, nullptr);
    }

    // Bucket 3 (> 512 boxes per polygon): batch-fetch offsets once; giant polygons (>= 16384)
    // run GPU Banded Y-Merge across all SMs, medium-large (513..16383) run in parallel threads.
    std::vector<uint32_t> b3_ids;
    std::vector<std::vector<B32>> b3_res;
    if (h_bcnts[2] > 0) {
        b3_ids.resize(h_bcnts[2]);
        if (!fast_d2h(b3_ids.data(), d_b3.ptr, (size_t)h_bcnts[2] * 4, st)) return false;
        std::vector<uint32_t> h_poff_all(np + 1);
        if (!fast_d2h(h_poff_all.data(), d_poff, (size_t)(np + 1) * 4, st)) return false;
        b3_res.resize(h_bcnts[2]);
        std::vector<size_t> mid_idx;
        for (size_t k = 0; k < b3_ids.size(); ++k) {
            const uint32_t q = b3_ids[k];
            const uint32_t a = h_poff_all[q], m = h_poff_all[q + 1] - a;
            if (m >= 16384u) {
                if (!gpu_merge_giant_poly(d_pbox + a, m, b3_res[k], st)) return false;
            } else {
                mid_idx.push_back(k);
            }
        }
        if (!mid_idx.empty()) {
            const uint32_t nm_mid = (uint32_t)mid_idx.size();
            std::vector<uint32_t> ms(nm_mid), md(nm_mid), ml(nm_mid);
            uint32_t tot_mid = 0;
            for (uint32_t i = 0; i < nm_mid; ++i) {
                const uint32_t q = b3_ids[mid_idx[i]];
                ms[i] = h_poff_all[q];
                md[i] = tot_mid;
                ml[i] = h_poff_all[q + 1] - h_poff_all[q];
                tot_mid += ml[i];
            }
            DevBuf<uint32_t> d_ms, d_md, d_ml;
            DevBuf<B32> d_mid_flat;
            if (!d_ms.upload(ms.data(), nm_mid, st) || !d_md.upload(md.data(), nm_mid, st) ||
                !d_ml.upload(ml.data(), nm_mid, st) || !d_mid_flat.alloc(tot_mid))
                return false;
            k_copy_spans_b32<<<(int)nm_mid, 256, 0, st>>>(d_pbox, d_ms.ptr, d_md.ptr, d_ml.ptr, nm_mid, d_mid_flat.ptr);
            std::vector<B32> h_mid_flat(tot_mid);
            if (!fast_d2h(h_mid_flat.data(), d_mid_flat.ptr, (size_t)tot_mid * sizeof(B32), st)) return false;
            detail::par_for(nm_mid, true, 1, [&](size_t i) {
                const B32* base = h_mid_flat.data() + md[i];
                const uint32_t m = ml[i];
                std::vector<TBox> t;
                std::vector<Box> o;
                t.reserve(m);
                for (uint32_t j = 0; j < m; ++j) t.push_back(TBox{ base[j].x1, base[j].y1, base[j].x2, base[j].y2, 0 });
                sweep_merge(t.data(), t.data() + t.size(), o);
                auto& dst = b3_res[mid_idx[i]];
                dst.resize(o.size());
                for (size_t j = 0; j < o.size(); ++j)
                    dst[j] = B32{ (int32_t)o[j].x1, (int32_t)o[j].y1, (int32_t)o[j].x2, (int32_t)o[j].y2 };
            });
        }
        const uint32_t nb3 = (uint32_t)b3_ids.size();
        std::vector<uint32_t> h_b3_cnt(nb3);
        for (uint32_t k = 0; k < nb3; ++k) h_b3_cnt[k] = (uint32_t)b3_res[k].size();
        DevBuf<uint32_t> d_b3_cnt;
        if (!d_b3_cnt.upload(h_b3_cnt.data(), nb3, st)) return false;
        k_scatter_u32<<<(int)((nb3 + bs - 1) / bs), bs, 0, st>>>(d_b3.ptr, d_b3_cnt.ptr, nb3, d_out_off.ptr);
    }

    // Exclusive scan d_out_off[0..np] -> total nm_out
    size_t sb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_out_off.ptr, d_out_off.ptr, np + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_out_off.ptr, d_out_off.ptr, np + 1, st), "moff_scan"))
        return false;
    if (!cuda_ok(cudaMemcpyAsync(&nm_out, d_out_off.ptr + np, 4, cudaMemcpyDeviceToHost, st), "nm_d2h"))
        return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "nm_sync")) return false;

    if (!d_out.alloc(nm_out)) return false;
    if (nm_out == 0) return true;

    // Pass 2: emit merged boxes for all 4 buckets
    k_copy_bucket0<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(d_pbox, d_poff, d_out_off.ptr, np, d_out.ptr);
    if (h_bcnts[0] > 0) {
        k_merge_bucket1<true><<<(int)((h_bcnts[0] + bs - 1) / bs), bs, 0, st>>>(
            d_pbox, d_poff, d_b1.ptr, h_bcnts[0], d_out_off.ptr, d_out.ptr);
    }
    if (h_bcnts[1] > 0) {
        k_merge_bucket2<true><<<(int)h_bcnts[1], 128, 0, st>>>(
            d_pbox, d_poff, d_b2.ptr, h_bcnts[1], d_out_off.ptr, d_out.ptr);
    }
    if (!b3_ids.empty()) {
        std::vector<uint32_t> h_ooff_all(np + 1);
        if (!fast_d2h(h_ooff_all.data(), d_out_off.ptr, (size_t)(np + 1) * 4, st)) return false;
        const uint32_t nb3 = (uint32_t)b3_ids.size();
        std::vector<uint32_t> bs_src(nb3), bs_dst(nb3), bs_len(nb3);
        uint32_t tot_b3 = 0;
        for (uint32_t k = 0; k < nb3; ++k) {
            bs_src[k] = tot_b3;
            bs_dst[k] = h_ooff_all[b3_ids[k]];
            bs_len[k] = (uint32_t)b3_res[k].size();
            tot_b3 += bs_len[k];
        }
        if (tot_b3 > 0) {
            std::vector<B32> h_b3_flat(tot_b3);
            detail::par_for(nb3, true, 16, [&](size_t k) {
                if (bs_len[k] > 0)
                    std::memcpy(h_b3_flat.data() + bs_src[k], b3_res[k].data(), (size_t)bs_len[k] * sizeof(B32));
            });
            DevBuf<B32> d_b3_flat;
            DevBuf<uint32_t> d_ss, d_sd, d_sl;
            if (!d_b3_flat.upload(h_b3_flat.data(), tot_b3, st) ||
                !d_ss.upload(bs_src.data(), nb3, st) || !d_sd.upload(bs_dst.data(), nb3, st) ||
                !d_sl.upload(bs_len.data(), nb3, st))
                return false;
            k_copy_spans_b32<<<(int)nb3, 256, 0, st>>>(d_b3_flat.ptr, d_ss.ptr, d_sd.ptr, d_sl.ptr, nb3, d_out.ptr);
        }
    }
    return cuda_ok(cudaStreamSynchronize(st), "merge_bucketed_done");
}

}  // namespace gpuk
}  // namespace flat
}  // namespace hb

namespace hb {
namespace flat {
namespace gpuk {

// =============================================================================
// Section 3: GPU Booleans (OP_AND, OP_NOT, OP_OR, OP_XOR)
// =============================================================================
// 2D-tiled wide-strap task: splits BOTH horizontal straps (wide in X) AND vertical straps (wide in Y)
// into <= 32-cell tiles so every chip-wide power rail saturates all SMs!
struct WideTileTask {
    uint32_t a_idx;
    int32_t i0, i1;   // [i0, i1)
    int32_t j0, j1;   // [j0, j1)
};

static void append_wide_tasks(const Boxes& drv, const std::vector<uint32_t>& widx,
                              const Grid& tgt_g, std::vector<WideTileTask>& tasks) {
    for (uint32_t wi : widx) {
        const B32& a = drv[wi];
        const Window w(tgt_g, a.x1, a.y1, a.x2, a.y2);
        if (w.cells() == 0) continue;
        const int64_t step_x = 32;
        const int64_t cols_per_tile = std::min<int64_t>(step_x, w.i1 - w.i0 + 1);
        const int64_t step_y = std::max<int64_t>(1, 32 / cols_per_tile);
        for (int64_t j = w.j0; j <= w.j1; j += step_y) {
            const int32_t je = (int32_t)std::min<int64_t>(w.j1 + 1, j + step_y);
            for (int64_t i = w.i0; i <= w.i1; i += step_x) {
                const int32_t ie = (int32_t)std::min<int64_t>(w.i1 + 1, i + step_x);
                tasks.push_back(WideTileTask{ wi, (int32_t)i, ie, (int32_t)j, je });
            }
        }
    }
}

__global__ void k_and_pass1_normal(const B32* __restrict__ va, uint32_t na,
                                   const B32* __restrict__ vb, GpuGridView gb,
                                   uint32_t* __restrict__ cnt, uint8_t* __restrict__ wide_fl) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    const int64_t nc = w.cells();
    if (nc == 0) { cnt[idx] = 0; wide_fl[idx] = 0; return; }
    if (nc > 128) { cnt[idx] = 0; wide_fl[idx] = 1; return; }
    wide_fl[idx] = 0;
    uint32_t c = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = vb[gb.idx[k]];
                if (b.x1 >= a.x2 || a.x1 >= b.x2 || b.y1 >= a.y2 || a.y1 >= b.y2) continue;
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                ++c;
            }
        }
    }
    cnt[idx] = c;
}

__global__ void k_and_pass2_normal(const B32* __restrict__ va, uint32_t na,
                                   const B32* __restrict__ vb, GpuGridView gb,
                                   const uint32_t* __restrict__ off, const uint8_t* __restrict__ wide_fl,
                                   B32* __restrict__ out) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na || wide_fl[idx]) return;
    uint32_t pos = off[idx];
    if (pos == off[idx + 1]) return;
    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = vb[gb.idx[k]];
                const int32_t x1 = a.x1 > b.x1 ? a.x1 : b.x1;
                const int32_t y1 = a.y1 > b.y1 ? a.y1 : b.y1;
                const int32_t x2 = a.x2 < b.x2 ? a.x2 : b.x2;
                const int32_t y2 = a.y2 < b.y2 ? a.y2 : b.y2;
                if (x1 >= x2 || y1 >= y2) continue;
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                out[pos++] = B32{ x1, y1, x2, y2 };
            }
        }
    }
}

template <bool EMIT>
__global__ void k_and_wide_tasks(const B32* __restrict__ va, const B32* __restrict__ vb, GpuGridView gb,
                                 const WideTileTask* __restrict__ tasks, uint32_t nt,
                                 uint32_t* __restrict__ cnt_or_off, B32* __restrict__ out) {
    const uint32_t ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti >= nt) return;
    const WideTileTask tk = tasks[ti];
    const B32 a = va[tk.a_idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    uint32_t pos = EMIT ? cnt_or_off[ti] : 0;
    if (EMIT && pos == cnt_or_off[ti + 1]) return;
    for (int64_t j = tk.j0; j < tk.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = tk.i0; i < tk.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = vb[gb.idx[k]];
                const int32_t x1 = a.x1 > b.x1 ? a.x1 : b.x1;
                const int32_t y1 = a.y1 > b.y1 ? a.y1 : b.y1;
                const int32_t x2 = a.x2 < b.x2 ? a.x2 : b.x2;
                const int32_t y2 = a.y2 < b.y2 ? a.y2 : b.y2;
                if (x1 >= x2 || y1 >= y2) continue;
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                if (EMIT) out[pos] = B32{ x1, y1, x2, y2 };
                ++pos;
            }
        }
    }
    if (!EMIT) cnt_or_off[ti] = pos;
}

__global__ void k_flag_indices(const uint8_t* __restrict__ fl, uint32_t n,
                               uint32_t* __restrict__ out_idx, uint32_t* __restrict__ out_cnt) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n && fl[i]) {
        const uint32_t pos = atomicAdd(out_cnt, 1u);
        out_idx[pos] = i;
    }
}

static bool gpu_both_impl(const FlatMerged& A_in, const FlatMerged& B_in, Result& res, cudaStream_t st) {
    const FlatMerged& A = (A_in.box().size() <= B_in.box().size()) ? A_in : B_in;
    const FlatMerged& B = (A_in.box().size() <= B_in.box().size()) ? B_in : A_in;
    const uint32_t na = (uint32_t)A.box().size();
    if (na == 0 || B.box().empty()) return true;

    ScopedLayerView va, vb;
    if (!va.init(A, false, st) || !vb.init(B, true, st)) return false;

    DevBuf<uint32_t> d_cnt, d_widx, d_wcnt;
    DevBuf<uint8_t> d_wfl;
    if (!d_cnt.alloc(na + 1) || !d_cnt.zero(st) || !d_wfl.alloc(na)) return false;

    const int bs = 256;
    const int gs = (int)((na + bs - 1) / bs);
    k_and_pass1_normal<<<gs, bs, 0, st>>>(va.v.box, na, vb.v.box, vb.v.grid, d_cnt.ptr, d_wfl.ptr);

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "and_scan"))
        return false;

    if (!d_widx.alloc(na) || !d_wcnt.alloc(1) || !d_wcnt.zero(st)) return false;
    k_flag_indices<<<gs, bs, 0, st>>>(d_wfl.ptr, na, d_widx.ptr, d_wcnt.ptr);

    uint32_t h_norm_n = 0, h_wcnt = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_norm_n, d_cnt.ptr + na, 4, cudaMemcpyDeviceToHost, st), "and_n")) return false;
    if (!cuda_ok(cudaMemcpyAsync(&h_wcnt, d_wcnt.ptr, 4, cudaMemcpyDeviceToHost, st), "and_wn")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "and_sync1")) return false;

    if (h_norm_n > 0) {
        DevBuf<B32> d_out;
        if (!d_out.alloc(h_norm_n)) return false;
        k_and_pass2_normal<<<gs, bs, 0, st>>>(va.v.box, na, vb.v.box, vb.v.grid, d_cnt.ptr, d_wfl.ptr, d_out.ptr);
        Boxes host_out;
        host_out.resize(h_norm_n);
        if (!fast_d2h(host_out.data(), d_out.ptr, (size_t)h_norm_n * sizeof(B32), st)) return false;
        res.add(std::move(host_out));
    }

    if (h_wcnt > 0) {
        std::vector<uint32_t> h_widx(h_wcnt);
        if (!fast_d2h(h_widx.data(), d_widx.ptr, h_wcnt * 4, st)) return false;
        std::vector<WideTileTask> tasks;
        append_wide_tasks(A.box(), h_widx, B.grid, tasks);
        if (!tasks.empty()) {
            const uint32_t nt = (uint32_t)tasks.size();
            DevBuf<WideTileTask> d_tk;
            DevBuf<uint32_t> d_tcnt;
            if (!d_tk.upload(tasks.data(), nt, st) || !d_tcnt.alloc(nt + 1) || !d_tcnt.zero(st)) return false;
            k_and_wide_tasks<false><<<(int)((nt + bs - 1) / bs), bs, 0, st>>>(
                va.v.box, vb.v.box, vb.v.grid, d_tk.ptr, nt, d_tcnt.ptr, nullptr);
            size_t wb = 0;
            if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, wb, d_tcnt.ptr, d_tcnt.ptr, nt + 1, st), "cub")) return false;
            if (!d_tmp.alloc(std::max<size_t>(wb, 64))) return false;
            if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, wb, d_tcnt.ptr, d_tcnt.ptr, nt + 1, st), "cub")) return false;
            uint32_t wn = 0;
            if (!cuda_ok(cudaMemcpyAsync(&wn, d_tcnt.ptr + nt, 4, cudaMemcpyDeviceToHost, st), "and_woutn")) return false;
            if (!cuda_ok(cudaStreamSynchronize(st), "and_wout_sync")) return false;
            if (wn > 0) {
                DevBuf<B32> d_wout;
                if (!d_wout.alloc(wn)) return false;
                k_and_wide_tasks<true><<<(int)((nt + bs - 1) / bs), bs, 0, st>>>(
                    va.v.box, vb.v.box, vb.v.grid, d_tk.ptr, nt, d_tcnt.ptr, d_wout.ptr);
                Boxes hw; hw.resize(wn);
                if (!fast_d2h(hw.data(), d_wout.ptr, (size_t)wn * sizeof(B32), st)) return false;
                res.add(std::move(hw));
            }
        }
    }
    return true;
}

// Host exact subtraction helper for rare wide/ultra-high-hit (> 32 hits or > 128 cells) boxes in NOT
static void host_subtract_box(const B32& a, const B32* c, size_t n, std::vector<B32>& out) {
    if (n == 0) { out.push_back(a); return; }
    if (n == 1) {
        const B32 b{ std::max(a.x1, c->x1), std::max(a.y1, c->y1), std::min(a.x2, c->x2), std::min(a.y2, c->y2) };
        if (a.y1 < b.y1) out.push_back(B32{ a.x1, a.y1, a.x2, b.y1 });
        if (a.x1 < b.x1) out.push_back(B32{ a.x1, b.y1, b.x1, b.y2 });
        if (b.x2 < a.x2) out.push_back(B32{ b.x2, b.y1, a.x2, b.y2 });
        if (b.y2 < a.y2) out.push_back(B32{ a.x1, b.y2, a.x2, a.y2 });
        return;
    }
    struct Strip { int32_t x1, x2, y1; };
    std::vector<B32> s(c, c + n);
    std::sort(s.begin(), s.end(), [](const B32& p, const B32& q) { return p.y1 < q.y1; });
    std::vector<int32_t> ys; ys.reserve(2 * n + 2);
    ys.push_back(a.y1); ys.push_back(a.y2);
    for (auto& b : s) { if (b.y1 > a.y1) ys.push_back(b.y1); if (b.y2 < a.y2) ys.push_back(b.y2); }
    std::sort(ys.begin(), ys.end());
    ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    std::vector<uint32_t> act;
    std::vector<Strip> cur, open;
    size_t nx = 0;
    for (size_t k = 0; k + 1 < ys.size(); ++k) {
        const int32_t y = ys[k];
        size_t m = 0; for (uint32_t i : act) if (s[i].y2 > y) act[m++] = i;
        act.resize(m);
        for (; nx < s.size() && s[nx].y1 <= y; ++nx) if (s[nx].y2 > y) act.push_back((uint32_t)nx);
        const auto left = [&](uint32_t p, uint32_t q) { return s[p].x1 < s[q].x1; };
        std::sort(act.begin() + (long)m, act.end(), left);
        std::inplace_merge(act.begin(), act.begin() + (long)m, act.end(), left);
        cur.clear(); int32_t x = a.x1; size_t p = 0;
        auto strip = [&](int32_t x1, int32_t x2) {
            for (; p < open.size() && (open[p].x1 < x1 || (open[p].x1 == x1 && open[p].x2 != x2)); ++p)
                out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
            if (p < open.size() && open[p].x1 == x1) cur.push_back(open[p++]);
            else cur.push_back(Strip{ x1, x2, y });
        };
        for (uint32_t i : act) { if (s[i].x1 > x) strip(x, s[i].x1); x = std::max(x, s[i].x2); }
        if (x < a.x2) strip(x, a.x2);
        for (; p < open.size(); ++p) out.push_back(B32{ open[p].x1, open[p].y1, open[p].x2, y });
        open.swap(cur);
    }
    for (auto& r : open) out.push_back(B32{ r.x1, r.y1, r.x2, a.y2 });
}

static void host_subtract_wide(const B32& a, const Boxes& B, const Grid& g, std::vector<B32>& out) {
    const Window w(g, a.x1, a.y1, a.x2, a.y2);
    if (w.cells() <= wide_cells()) {
        std::vector<B32> hit;
        query(B, g, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) {
            if (b.x1 < a.x2 && a.x1 < b.x2 && b.y1 < a.y2 && a.y1 < b.y2) hit.push_back(b);
        });
        host_subtract_box(a, hit.data(), hit.size(), out);
        return;
    }
    const int64_t rows = std::max<int64_t>(1, wide_cells() / 4 / std::max<int64_t>(1, w.i1 - w.i0 + 1));
    std::vector<int32_t> y{ a.y1 };
    for (int64_t j = w.j0 + rows; j <= w.j1; j += rows) {
        const int64_t t = g.oy + (j << g.shy);
        if (t > y.back() && t < a.y2) y.push_back((int32_t)t);
    }
    y.push_back(a.y2);
    std::vector<std::vector<B32>> part(y.size() - 1);
    detail::par_for(part.size(), true, 1, [&](size_t k) {
        std::vector<B32> hit;
        const B32 s{ a.x1, y[k], a.x2, y[k + 1] };
        query(B, g, s.x1, s.y1, s.x2, s.y2, [&](uint32_t, const B32& b) {
            if (b.x1 < s.x2 && s.x1 < b.x2 && b.y1 < s.y2 && s.y1 < b.y2) hit.push_back(b);
        });
        host_subtract_box(s, hit.data(), hit.size(), part[k]);
    });
    std::vector<B32> open, low, next;
    const auto left = [](const B32& p, const B32& q) { return p.x1 < q.x1; };
    for (size_t k = 0; k < part.size(); ++k) {
        low.clear(); next.clear(); size_t p = 0;
        for (auto& b : part[k])
            if (b.y1 == y[k]) low.push_back(b);
            else if (b.y2 == y[k + 1]) next.push_back(b);
            else out.push_back(b);
        std::sort(low.begin(), low.end(), left);
        for (auto& b : low) {
            for (; p < open.size() && open[p].x1 < b.x1; ++p) out.push_back(open[p]);
            if (p < open.size() && open[p].x1 == b.x1) {
                if (open[p].x2 == b.x2) b.y1 = open[p].y1;
                else out.push_back(open[p]);
                ++p;
            }
            if (b.y2 == y[k + 1]) next.push_back(b); else out.push_back(b);
        }
        for (; p < open.size(); ++p) out.push_back(open[p]);
        open.swap(next);
        std::sort(open.begin(), open.end(), left);
    }
    out.insert(out.end(), open.begin(), open.end());
}

// Tier-1 NOT pass1: ZERO local memory (pure registers), early exit on full cover or >= 2 hits!
// tier: 0 = done (0 hits -> emit a, or full cover -> 0 boxes), 1 = single hit in h0_idx,
//       2 = 2+ hits within <=128 cells (compacted for k_not_med), 3 = wide (>128 cells -> ovf)
__global__ void k_not_fast_pass1(const B32* __restrict__ va, uint32_t na,
                                 const B32* __restrict__ vb, GpuGridView gb,
                                 uint32_t* __restrict__ cnt, uint32_t* __restrict__ h0_idx,
                                 uint8_t* __restrict__ tier) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    const int64_t nc = w.cells();
    if (nc == 0) { cnt[idx] = 1; tier[idx] = 0; return; }
    if (nc > 128) { cnt[idx] = 0; tier[idx] = 3; return; }
    uint32_t first_bi = 0;
    B32 first_b{ 0, 0, 0, 0 };
    int nh = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const uint32_t bi = gb.idx[k];
                const B32 b = vb[bi];
                if (b.x1 >= a.x2 || a.x1 >= b.x2 || b.y1 >= a.y2 || a.y1 >= b.y2) continue;
                if (b.x1 <= a.x1 && b.y1 <= a.y1 && b.x2 >= a.x2 && b.y2 >= a.y2) {
                    cnt[idx] = 0; tier[idx] = 0; return;
                }
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                if (nh == 0) {
                    first_bi = bi;
                    first_b = b;
                    nh = 1;
                } else {
                    cnt[idx] = 0; tier[idx] = 2; return;
                }
            }
        }
    }
    if (nh == 0) {
        cnt[idx] = 1; tier[idx] = 0;
    } else {
        const int32_t x1 = a.x1 > first_b.x1 ? a.x1 : first_b.x1;
        const int32_t y1 = a.y1 > first_b.y1 ? a.y1 : first_b.y1;
        const int32_t x2 = a.x2 < first_b.x2 ? a.x2 : first_b.x2;
        const int32_t y2 = a.y2 < first_b.y2 ? a.y2 : first_b.y2;
        cnt[idx] = (uint32_t)((a.y1 < y1) + (a.x1 < x1) + (x2 < a.x2) + (y2 < a.y2));
        h0_idx[idx] = first_bi;
        tier[idx] = 1;
    }
}

__global__ void k_split_not_tiers(const uint8_t* __restrict__ tier, uint32_t n,
                                  uint32_t* __restrict__ med_idx, uint32_t* __restrict__ med_cnt,
                                  uint32_t* __restrict__ ovf_idx, uint32_t* __restrict__ ovf_cnt) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const uint8_t t = tier[i];
    if (t == 2) med_idx[atomicAdd(med_cnt, 1u)] = i;
    else if (t == 3) ovf_idx[atomicAdd(ovf_cnt, 1u)] = i;
}

// Tier-2 NOT pass1: ONLY runs on compacted multi-hit boxes (2..16 hits, small L1-friendly stack)
__global__ void k_not_med_pass1(const B32* __restrict__ va, const uint32_t* __restrict__ med_idx,
                                uint32_t nmed, const B32* __restrict__ vb, GpuGridView gb,
                                uint32_t* __restrict__ cnt, uint8_t* __restrict__ tier,
                                uint32_t* __restrict__ blk_idx, uint32_t* __restrict__ blk_cnt) {
    const uint32_t mi = blockIdx.x * blockDim.x + threadIdx.x;
    if (mi >= nmed) return;
    const uint32_t idx = med_idx[mi];
    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    B32 hits[16];
    int nh = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = vb[gb.idx[k]];
                if (b.x1 >= a.x2 || a.x1 >= b.x2 || b.y1 >= a.y2 || a.y1 >= b.y2) continue;
                if (b.x1 <= a.x1 && b.y1 <= a.y1 && b.x2 >= a.x2 && b.y2 >= a.y2) {
                    cnt[idx] = 0; tier[idx] = 0; return;
                }
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                if (nh >= 16) {
                    cnt[idx] = 0; tier[idx] = 3;
                    blk_idx[atomicAdd(blk_cnt, 1u)] = idx;
                    return;
                }
                hits[nh++] = b;
            }
        }
    }
    cnt[idx] = (uint32_t)subtract_small_dev<16, false>(a, hits, nh, nullptr);
}

// Tier-3 NOT warp kernel (1 warp = 32 threads per wide / 17..126-hit routing wire!).
// 6 KB shared memory -> up to 16 concurrent blocks/SM (768 concurrent wires on GB10!),
// ZERO __syncthreads() in the sweep loop (4 register __ballot_sync ops per slab!).
// Identical output boxes to flat_kernel.cpp::subtract; >126-hit mega-straps spill to tier=4.
template <bool EMIT>
__global__ void k_not_warp128(const B32* __restrict__ va, const uint32_t* __restrict__ blk_idx,
                              uint32_t nblk, const B32* __restrict__ vb, GpuGridView gb,
                              uint32_t* __restrict__ cnt_or_off, uint8_t* __restrict__ tier,
                              uint32_t* __restrict__ cpu_idx, uint32_t* __restrict__ cpu_cnt,
                              B32* __restrict__ out) {
    const uint32_t bi = blockIdx.x;
    if (bi >= nblk) return;
    const uint32_t idx = blk_idx[bi];
    if (EMIT && tier[idx] != 3) return;
    const uint32_t lane = threadIdx.x;  // 0..31

    __shared__ B32 sh_hits[128];
    __shared__ int32_t sh_ys[256];
    __shared__ DevStrip sh_s1[128];
    __shared__ DevStrip sh_s2[128];
    __shared__ int sh_nh, sh_full, sh_ny;

    if (lane == 0) { sh_nh = 0; sh_full = 0; sh_ny = 0; }
    __syncwarp();

    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    const int64_t nxw = w.i1 - w.i0 + 1;
    const int64_t nc = w.cells();
    for (int64_t ci = lane; ci < nc; ci += 32) {
        if (*static_cast<volatile int*>(&sh_full) || *static_cast<volatile int*>(&sh_nh) > 126) break;
        const int64_t j = w.j0 + ci / nxw;
        const int64_t i = w.i0 + ci % nxw;
        const size_t cell = (size_t)(j * gb.nx) + (size_t)i;
        for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
            const B32 b = vb[gb.idx[k]];
            if (b.x1 >= a.x2 || a.x1 >= b.x2 || b.y1 >= a.y2 || a.y1 >= b.y2) continue;
            if (b.x1 <= a.x1 && b.y1 <= a.y1 && b.x2 >= a.x2 && b.y2 >= a.y2) {
                atomicExch(&sh_full, 1);
                break;
            }
            if (!is_first_cell_dev(gb, w, b, i, j)) continue;
            const int slot = atomicAdd(&sh_nh, 1);
            if (slot < 126) sh_hits[slot] = b;
            else break;
        }
    }
    __syncwarp();

    if (!EMIT) {
        if (sh_full) {
            if (lane == 0) { cnt_or_off[idx] = 0; tier[idx] = 0; }
            return;
        }
        if (sh_nh > 126) {
            if (lane == 0) {
                cnt_or_off[idx] = 0;
                tier[idx] = 4;
                cpu_idx[atomicAdd(cpu_cnt, 1u)] = idx;
            }
            return;
        }
        if (sh_nh == 0) {
            if (lane == 0) { cnt_or_off[idx] = 1; tier[idx] = 0; }
            return;
        }
    }

    const uint32_t nh = (uint32_t)sh_nh;
    if (nh == 0 || nh > 126 || sh_full) return;
    if (EMIT && cnt_or_off[idx] == cnt_or_off[idx + 1]) return;

    // Warp bitonic sort sh_hits[0..p2) by x1
    uint32_t p2 = 1;
    while (p2 < nh) p2 <<= 1;
    for (uint32_t i = lane + nh; i < p2; i += 32)
        sh_hits[i] = B32{ INT32_MAX, INT32_MAX, INT32_MAX, INT32_MAX };
    __syncwarp();
    for (uint32_t k = 2; k <= p2; k <<= 1) {
        for (uint32_t j = k >> 1; j > 0; j >>= 1) {
            for (uint32_t i = lane; i < p2; i += 32) {
                const uint32_t ixj = i ^ j;
                if (ixj > i) {
                    const bool asc = ((i & k) == 0);
                    if ((asc && sh_hits[i].x1 > sh_hits[ixj].x1) ||
                        (!asc && sh_hits[i].x1 < sh_hits[ixj].x1)) {
                        B32 t = sh_hits[i]; sh_hits[i] = sh_hits[ixj]; sh_hits[ixj] = t;
                    }
                }
            }
            __syncwarp();
        }
    }

    // Collect & warp bitonic sort clamped Y coordinates in sh_ys[0..p2y)
    const uint32_t raw_ny = 2u + 2u * nh;
    uint32_t p2y = 2;
    while (p2y < raw_ny) p2y <<= 1;
    if (lane == 0) { sh_ys[0] = a.y1; sh_ys[1] = a.y2; }
    for (uint32_t i = lane; i < nh; i += 32) {
        const int32_t y1 = sh_hits[i].y1, y2 = sh_hits[i].y2;
        sh_ys[2u + 2u * i] = (y1 > a.y1 && y1 < a.y2) ? y1 : a.y1;
        sh_ys[2u + 2u * i + 1u] = (y2 > a.y1 && y2 < a.y2) ? y2 : a.y2;
    }
    for (uint32_t i = lane + raw_ny; i < p2y; i += 32) sh_ys[i] = INT32_MAX;
    __syncwarp();
    for (uint32_t k = 2; k <= p2y; k <<= 1) {
        for (uint32_t j = k >> 1; j > 0; j >>= 1) {
            for (uint32_t i = lane; i < p2y; i += 32) {
                const uint32_t ixj = i ^ j;
                if (ixj > i) {
                    const bool asc = ((i & k) == 0);
                    if ((asc && sh_ys[i] > sh_ys[ixj]) || (!asc && sh_ys[i] < sh_ys[ixj])) {
                        int32_t t = sh_ys[i]; sh_ys[i] = sh_ys[ixj]; sh_ys[ixj] = t;
                    }
                }
            }
            __syncwarp();
        }
    }
    if (lane == 0) {
        int u = 1;
        for (uint32_t i = 1; i < raw_ny; ++i)
            if (sh_ys[i] != sh_ys[u - 1]) sh_ys[u++] = sh_ys[i];
        sh_ny = u;
    }
    __syncwarp();

    const int ny = sh_ny;
    DevStrip *open = sh_s1, *cur = sh_s2;
    int no = 0, out_n = 0;
    B32* dst = EMIT ? (out + cnt_or_off[idx]) : nullptr;

    // Preload up to 4 hit y-intervals into each lane's registers (ZERO shared reads during ballot!)
    const int32_t h0_y1 = (lane < nh) ? sh_hits[lane].y1 : INT32_MAX;
    const int32_t h0_y2 = (lane < nh) ? sh_hits[lane].y2 : INT32_MIN;
    const int32_t h1_y1 = (lane + 32u < nh) ? sh_hits[lane + 32u].y1 : INT32_MAX;
    const int32_t h1_y2 = (lane + 32u < nh) ? sh_hits[lane + 32u].y2 : INT32_MIN;
    const int32_t h2_y1 = (lane + 64u < nh) ? sh_hits[lane + 64u].y1 : INT32_MAX;
    const int32_t h2_y2 = (lane + 64u < nh) ? sh_hits[lane + 64u].y2 : INT32_MIN;
    const int32_t h3_y1 = (lane + 96u < nh) ? sh_hits[lane + 96u].y1 : INT32_MAX;
    const int32_t h3_y2 = (lane + 96u < nh) ? sh_hits[lane + 96u].y2 : INT32_MIN;

    for (int k = 0; k + 1 < ny; ++k) {
        const int32_t y = sh_ys[k];
        uint32_t masks[4];
        masks[0] = __ballot_sync(0xffffffffu, h0_y1 <= y && h0_y2 > y);
        masks[1] = (nh > 32u) ? __ballot_sync(0xffffffffu, h1_y1 <= y && h1_y2 > y) : 0u;
        masks[2] = (nh > 64u) ? __ballot_sync(0xffffffffu, h2_y1 <= y && h2_y2 > y) : 0u;
        masks[3] = (nh > 96u) ? __ballot_sync(0xffffffffu, h3_y1 <= y && h3_y2 > y) : 0u;
        if (lane == 0) {
            int nc_s = 0, p = 0;
            int32_t x = a.x1;
            auto push_strip = [&](int32_t x1, int32_t x2) {
                while (p < no && (open[p].x1 < x1 || (open[p].x1 == x1 && open[p].x2 != x2))) {
                    if (EMIT) dst[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                    ++out_n; ++p;
                }
                if (p < no && open[p].x1 == x1) cur[nc_s++] = open[p++];
                else cur[nc_s++] = DevStrip{ x1, x2, y };
            };
            for (int widx = 0; widx < 4; ++widx) {
                uint32_t mask = masks[widx];
                while (mask) {
                    const int bit = __ffs(mask) - 1;
                    mask &= mask - 1u;
                    const B32 h = sh_hits[(widx << 5) + bit];
                    if (h.x1 > x) push_strip(x, h.x1 < a.x2 ? h.x1 : a.x2);
                    if (h.x2 > x) x = h.x2;
                    if (x >= a.x2) break;
                }
                if (x >= a.x2) break;
            }
            if (x < a.x2) push_strip(x, a.x2);
            while (p < no) {
                if (EMIT) dst[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, y };
                ++out_n; ++p;
            }
            DevStrip* tmp = open; open = cur; cur = tmp; no = nc_s;
        }
    }
    if (lane == 0) {
        for (int p = 0; p < no; ++p) {
            if (EMIT) dst[out_n] = B32{ open[p].x1, open[p].y1, open[p].x2, a.y2 };
            ++out_n;
        }
        if (!EMIT) cnt_or_off[idx] = (uint32_t)out_n;
    }
}

// Tier-1 NOT emit: ZERO grid lookups, ZERO local memory! Handles 0-hit & 1-hit boxes directly.
__global__ void k_not_emit_fast(const B32* __restrict__ va, uint32_t na,
                                const B32* __restrict__ vb,
                                const uint32_t* __restrict__ off,
                                const uint32_t* __restrict__ h0_idx,
                                const uint8_t* __restrict__ tier,
                                B32* __restrict__ out) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const uint8_t t = tier[idx];
    if (t >= 2) return;
    uint32_t pos = off[idx];
    if (pos == off[idx + 1]) return;
    const B32 a = va[idx];
    if (t == 0) {
        out[pos] = a;
        return;
    }
    const B32 s0 = vb[h0_idx[idx]];
    const int32_t x1 = a.x1 > s0.x1 ? a.x1 : s0.x1;
    const int32_t y1 = a.y1 > s0.y1 ? a.y1 : s0.y1;
    const int32_t x2 = a.x2 < s0.x2 ? a.x2 : s0.x2;
    const int32_t y2 = a.y2 < s0.y2 ? a.y2 : s0.y2;
    if (a.y1 < y1) out[pos++] = B32{ a.x1, a.y1, a.x2, y1 };
    if (a.x1 < x1) out[pos++] = B32{ a.x1, y1, x1, y2 };
    if (x2 < a.x2) out[pos++] = B32{ x2, y1, a.x2, y2 };
    if (y2 < a.y2) out[pos++] = B32{ a.x1, y2, a.x2, a.y2 };
}

// Tier-2 NOT emit: ONLY runs on compacted multi-hit boxes with tier == 2 (2..16 hits) and cnt > 0
__global__ void k_not_med_pass2(const B32* __restrict__ va, const uint32_t* __restrict__ med_idx,
                                uint32_t nmed, const B32* __restrict__ vb, GpuGridView gb,
                                const uint32_t* __restrict__ off, const uint8_t* __restrict__ tier,
                                B32* __restrict__ out) {
    const uint32_t mi = blockIdx.x * blockDim.x + threadIdx.x;
    if (mi >= nmed) return;
    const uint32_t idx = med_idx[mi];
    if (tier[idx] != 2) return;
    const uint32_t pos = off[idx];
    if (pos == off[idx + 1]) return;
    const B32 a = va[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    B32 hits[16];
    int nh = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = vb[gb.idx[k]];
                if (b.x1 >= a.x2 || a.x1 >= b.x2 || b.y1 >= a.y2 || a.y1 >= b.y2) continue;
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                hits[nh++] = b;
            }
        }
    }
    subtract_small_dev<16, true>(a, hits, nh, out + pos);
}

static bool gpu_minus_impl(const Boxes& A_boxes, const B32* d_va,
                           const Boxes& B_boxes, const Grid& B_grid,
                           const B32* d_vb, const GpuGridView& gb,
                           Result& res, cudaStream_t st) {
    const uint32_t na = (uint32_t)A_boxes.size();
    if (na == 0) return true;
    if (B_boxes.empty()) {
        Boxes cp; cp.resize(na);
        std::memcpy(cp.data(), A_boxes.data(), (size_t)na * sizeof(B32));
        res.add(std::move(cp));
        return true;
    }

    DevBuf<uint32_t> d_cnt, d_h0_idx, d_med_idx, d_med_cnt, d_blk_idx, d_blk_cnt, d_cpu_idx, d_cpu_cnt;
    DevBuf<uint8_t> d_tier;
    if (!d_cnt.alloc(na + 1) || !d_cnt.zero(st) ||
        !d_h0_idx.alloc(na) || !d_tier.alloc(na) ||
        !d_med_idx.alloc(na) || !d_med_cnt.alloc(1) || !d_med_cnt.zero(st) ||
        !d_blk_idx.alloc(na) || !d_blk_cnt.alloc(1) || !d_blk_cnt.zero(st))
        return false;

    const int bs = 256;
    const int gs = (int)((na + bs - 1) / bs);
    k_not_fast_pass1<<<gs, bs, 0, st>>>(d_va, na, d_vb, gb, d_cnt.ptr, d_h0_idx.ptr, d_tier.ptr);
    k_split_not_tiers<<<gs, bs, 0, st>>>(d_tier.ptr, na, d_med_idx.ptr, d_med_cnt.ptr,
                                         d_blk_idx.ptr, d_blk_cnt.ptr);

    uint32_t h_med_n = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_med_n, d_med_cnt.ptr, 4, cudaMemcpyDeviceToHost, st), "not_mn")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "not_sync0")) return false;

    if (h_med_n > 0) {
        k_not_med_pass1<<<(int)((h_med_n + bs - 1) / bs), bs, 0, st>>>(
            d_va, d_med_idx.ptr, h_med_n, d_vb, gb, d_cnt.ptr, d_tier.ptr, d_blk_idx.ptr, d_blk_cnt.ptr);
    }

    uint32_t h_blk_n = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_blk_n, d_blk_cnt.ptr, 4, cudaMemcpyDeviceToHost, st), "not_bn")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "not_syncb")) return false;

    uint32_t h_ovf_n = 0;
    if (h_blk_n > 0) {
        if (!d_cpu_idx.alloc(h_blk_n) || !d_cpu_cnt.alloc(1) || !d_cpu_cnt.zero(st)) return false;
        k_not_warp128<false><<<(int)h_blk_n, 32, 0, st>>>(
            d_va, d_blk_idx.ptr, h_blk_n, d_vb, gb, d_cnt.ptr, d_tier.ptr, d_cpu_idx.ptr, d_cpu_cnt.ptr, nullptr);
    }

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "not_scan"))
        return false;

    uint32_t h_norm_n = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_norm_n, d_cnt.ptr + na, 4, cudaMemcpyDeviceToHost, st), "not_n")) return false;
    if (h_blk_n > 0) {
        if (!cuda_ok(cudaMemcpyAsync(&h_ovf_n, d_cpu_cnt.ptr, 4, cudaMemcpyDeviceToHost, st), "not_on")) return false;
    }
    if (!cuda_ok(cudaStreamSynchronize(st), "not_sync1")) return false;

    if (gpu_verbose()) {
        fprintf(stderr, "[gpu_flat]   not: na=%u med=%u blk512=%u cpu_ovf=%u gpu_out=%u\n",
                na, h_med_n, h_blk_n, h_ovf_n, h_norm_n);
    }

    if (h_norm_n > 0) {
        DevBuf<B32> d_out;
        if (!d_out.alloc(h_norm_n)) return false;
        k_not_emit_fast<<<gs, bs, 0, st>>>(d_va, na, d_vb, d_cnt.ptr, d_h0_idx.ptr, d_tier.ptr, d_out.ptr);
        if (h_med_n > 0) {
            k_not_med_pass2<<<(int)((h_med_n + bs - 1) / bs), bs, 0, st>>>(
                d_va, d_med_idx.ptr, h_med_n, d_vb, gb, d_cnt.ptr, d_tier.ptr, d_out.ptr);
        }
        if (h_blk_n > 0) {
            k_not_warp128<true><<<(int)h_blk_n, 32, 0, st>>>(
                d_va, d_blk_idx.ptr, h_blk_n, d_vb, gb, d_cnt.ptr, d_tier.ptr, nullptr, nullptr, d_out.ptr);
        }
        Boxes host_out;
        host_out.resize(h_norm_n);
        if (!fast_d2h(host_out.data(), d_out.ptr, (size_t)h_norm_n * sizeof(B32), st)) return false;
        res.add(std::move(host_out));
    }

    if (h_ovf_n > 0) {
        std::vector<uint32_t> h_oidx(h_ovf_n);
        if (!fast_d2h(h_oidx.data(), d_cpu_idx.ptr, (size_t)h_ovf_n * 4, st)) return false;
        std::vector<std::vector<B32>> opart(h_ovf_n);
        detail::par_for(h_ovf_n, true, 1, [&](size_t k) {
            host_subtract_wide(A_boxes[h_oidx[k]], B_boxes, B_grid, opart[k]);
        });
        size_t tot = 0;
        for (const auto& v : opart) tot += v.size();
        if (tot > 0) {
            Boxes ho; ho.resize(tot);
            size_t pos = 0;
            for (const auto& v : opart) {
                if (!v.empty()) { std::memcpy(ho.data() + pos, v.data(), v.size() * sizeof(B32)); pos += v.size(); }
            }
            res.add(std::move(ho));
        }
    }
    return true;
}

static bool gpu_minus_layers(const FlatMerged& A, const FlatMerged& B, Result& res, cudaStream_t st) {
    if (A.box().empty()) return true;
    if (B.box().empty()) { res.add(A.keep); return true; }
    ScopedLayerView va, vb;
    if (!va.init(A, false, st) || !vb.init(B, true, st)) return false;
    return gpu_minus_impl(A.box(), va.v.box, B.box(), B.grid, vb.v.box, vb.v.grid, res, st);
}

// =============================================================================
// Section 4: GPU Morphology (GROW and SHRINK)
// =============================================================================
__global__ void k_grow_b32(const B32* __restrict__ in, uint32_t n, int64_t d, B32* __restrict__ out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = in[i];
        out[i] = B32{ (int32_t)((int64_t)b.x1 - d), (int32_t)((int64_t)b.y1 - d),
                      (int32_t)((int64_t)b.x2 + d), (int32_t)((int64_t)b.y2 + d) };
    }
}

__global__ void k_shrink_single_all_flag(const B32* __restrict__ in, uint32_t n, int64_t d,
                                         uint8_t* __restrict__ fl) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = in[i];
        fl[i] = (((int64_t)b.x1 + d < (int64_t)b.x2 - d) &&
                 ((int64_t)b.y1 + d < (int64_t)b.y2 - d)) ? 1u : 0u;
    }
}

__global__ void k_shrink_single_erode(const B32* __restrict__ in, uint32_t n, int64_t d,
                                      B32* __restrict__ out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = in[i];
        out[i] = B32{ (int32_t)((int64_t)b.x1 + d), (int32_t)((int64_t)b.y1 + d),
                      (int32_t)((int64_t)b.x2 - d), (int32_t)((int64_t)b.y2 - d) };
    }
}

// General multi-box SHRINK:
//   - Polygons with m == 1: emit directly via single_fl
//   - Polygons with m >= 2: X-erode & transpose into contiguous per-polygon slices for bucketed GPU merge
__global__ void k_shrink_poly_count(const B32* __restrict__ box, const uint32_t* __restrict__ off,
                                    uint32_t np, int64_t d,
                                    uint32_t* __restrict__ single_cnt, uint32_t* __restrict__ multi_xcnt) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    const uint32_t a = off[q], z = off[q + 1], m = z - a;
    if (m == 1) {
        const B32 b = box[a];
        single_cnt[q] = (((int64_t)b.x1 + d < (int64_t)b.x2 - d) &&
                         ((int64_t)b.y1 + d < (int64_t)b.y2 - d)) ? 1u : 0u;
        multi_xcnt[q] = 0;
        return;
    }
    single_cnt[q] = 0;
    uint32_t c = 0;
    for (uint32_t k = a; k < z; ++k) {
        const B32 b = box[k];
        if ((int64_t)b.x1 + d < (int64_t)b.x2 - d) ++c;
    }
    multi_xcnt[q] = c;
}

// Parallel per-box X-erode count for layers that may contain giant polygons (O(1) depth!)
__global__ void k_shrink_box_classify(GpuLayerView A, int64_t d,
                                      uint32_t* __restrict__ single_cnt,
                                      uint32_t* __restrict__ multi_xcnt) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= A.nbox) return;
    const uint32_t q = poly_of_dev(A, i);
    const uint32_t m = A.off ? (A.off[q + 1] - A.off[q]) : 1u;
    const B32 b = A.box[i];
    if (m == 1) {
        if (((int64_t)b.x1 + d < (int64_t)b.x2 - d) && ((int64_t)b.y1 + d < (int64_t)b.y2 - d))
            single_cnt[q] = 1u;
    } else {
        if ((int64_t)b.x1 + d < (int64_t)b.x2 - d) atomicAdd(&multi_xcnt[q], 1u);
    }
}

__global__ void k_shrink_box_scatter(GpuLayerView A, int64_t d,
                                     const uint32_t* __restrict__ single_off,
                                     uint32_t* __restrict__ multi_cur,
                                     B32* __restrict__ single_out,
                                     B32* __restrict__ xbox_out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= A.nbox) return;
    const uint32_t q = poly_of_dev(A, i);
    const uint32_t m = A.off ? (A.off[q + 1] - A.off[q]) : 1u;
    const B32 b = A.box[i];
    if (m == 1) {
        if (((int64_t)b.x1 + d < (int64_t)b.x2 - d) && ((int64_t)b.y1 + d < (int64_t)b.y2 - d)) {
            single_out[single_off[q]] = B32{
                (int32_t)((int64_t)b.x1 + d), (int32_t)((int64_t)b.y1 + d),
                (int32_t)((int64_t)b.x2 - d), (int32_t)((int64_t)b.y2 - d)
            };
        }
    } else {
        if ((int64_t)b.x1 + d < (int64_t)b.x2 - d) {
            const uint32_t pos = atomicAdd(&multi_cur[q], 1u);
            // Transposed: x' = [y1, y2], y' = [x1+d, x2-d]
            xbox_out[pos] = B32{ b.y1, (int32_t)((int64_t)b.x1 + d), b.y2, (int32_t)((int64_t)b.x2 - d) };
        }
    }
}

__global__ void k_shrink_y_flag(const B32* __restrict__ in, uint32_t n, int64_t d, uint8_t* __restrict__ fl) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) fl[i] = ((int64_t)in[i].x1 + d < (int64_t)in[i].x2 - d) ? 1u : 0u;
}

__global__ void k_shrink_y_untranspose(const B32* __restrict__ in, uint32_t n, int64_t d, B32* __restrict__ out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = in[i];
        // Untranspose & erode along original Y (stored in b.x1..b.x2)
        out[i] = B32{ b.y1, (int32_t)((int64_t)b.x1 + d), b.y2, (int32_t)((int64_t)b.x2 - d) };
    }
}

static bool gpu_shrink_impl(const FlatMerged& A, int64_t d, Result& res, cudaStream_t st) {
    const uint32_t nb = (uint32_t)A.box().size();
    const uint32_t np = (uint32_t)A.npoly();
    if (nb == 0) return true;

    ScopedLayerView va;
    if (!va.init(A, false, st)) return false;

    const int bs = 256;
    // Fast path: every polygon is a single box (e.g. contacts/vias)
    if (A.off.empty()) {
        DevBuf<uint8_t> d_fl;
        DevBuf<B32> d_sel, d_out;
        DevBuf<uint32_t> d_nsel;
        if (!d_fl.alloc(nb) || !d_sel.alloc(nb) || !d_nsel.alloc(1)) return false;
        k_shrink_single_all_flag<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v.box, nb, d, d_fl.ptr);
        size_t sb = 0;
        if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, va.v.box, d_fl.ptr, d_sel.ptr, d_nsel.ptr, nb, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp;
        if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, va.v.box, d_fl.ptr, d_sel.ptr, d_nsel.ptr, nb, st), "cub")) return false;
        uint32_t nsel = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nsel, d_nsel.ptr, 4, cudaMemcpyDeviceToHost, st), "sh_ns")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "sh_ns_sync")) return false;
        if (nsel == 0) return true;
        if (!d_out.alloc(nsel)) return false;
        k_shrink_single_erode<<<(int)((nsel + bs - 1) / bs), bs, 0, st>>>(d_sel.ptr, nsel, d, d_out.ptr);
        Boxes ho; ho.resize(nsel);
        if (!fast_d2h(ho.data(), d_out.ptr, (size_t)nsel * sizeof(B32), st)) return false;
        res.add(std::move(ho));
        return true;
    }

    // General path: O(1)-depth per-box classification & scatter (handles 100M+ boxes and giant power nets!)
    DevBuf<uint32_t> d_scnt, d_mcnt;
    if (!d_scnt.alloc(np + 1) || !d_scnt.zero(st) ||
        !d_mcnt.alloc(np + 1) || !d_mcnt.zero(st))
        return false;
    k_shrink_box_classify<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d, d_scnt.ptr, d_mcnt.ptr);

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_scnt.ptr, d_scnt.ptr, np + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_scnt.ptr, d_scnt.ptr, np + 1, st), "cub")) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_mcnt.ptr, d_mcnt.ptr, np + 1, st), "cub")) return false;

    uint32_t h_sn = 0, h_mn = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_sn, d_scnt.ptr + np, 4, cudaMemcpyDeviceToHost, st), "sh_sn")) return false;
    if (!cuda_ok(cudaMemcpyAsync(&h_mn, d_mcnt.ptr + np, 4, cudaMemcpyDeviceToHost, st), "sh_mn")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "sh_s1")) return false;

    DevBuf<B32> d_sout, d_xbox;
    DevBuf<uint32_t> d_mcur;
    if (h_sn > 0 && !d_sout.alloc(h_sn)) return false;
    if (h_mn > 0) {
        if (!d_xbox.alloc(h_mn) || !d_mcur.alloc(np + 1)) return false;
        if (!cuda_ok(cudaMemcpyAsync(d_mcur.ptr, d_mcnt.ptr, (np + 1) * 4, cudaMemcpyDeviceToDevice, st), "sh_mcur"))
            return false;
    }
    if (h_sn > 0 || h_mn > 0) {
        k_shrink_box_scatter<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(
            va.v, d, d_scnt.ptr, d_mcur.ptr, d_sout.ptr, d_xbox.ptr);
    }
    d_mcur.reset();
    d_scnt.reset();

    // Emit single-box polygon survivors immediately
    if (h_sn > 0) {
        Boxes hs; hs.resize(h_sn);
        if (!fast_d2h(hs.data(), d_sout.ptr, (size_t)h_sn * sizeof(B32), st)) return false;
        res.add(std::move(hs));
    }
    d_sout.reset();

    // Merge multi-box transposed polygons on GPU and Y-erode!
    if (h_mn > 0) {
        DevBuf<B32> d_ymerged;
        DevBuf<uint32_t> d_yoff;
        uint32_t ny_tot = 0;
        if (!gpu_merge_polygons_bucketed(d_xbox.ptr, d_mcnt.ptr, np, d_ymerged, d_yoff, ny_tot, st))
            return false;
        d_xbox.reset();
        d_mcnt.reset();
        d_yoff.reset();
        if (ny_tot > 0) {
            DevBuf<uint8_t> d_yfl;
            DevBuf<B32> d_ysel, d_yout;
            DevBuf<uint32_t> d_nysel;
            if (!d_yfl.alloc(ny_tot) || !d_ysel.alloc(ny_tot) || !d_nysel.alloc(1)) return false;
            k_shrink_y_flag<<<(int)((ny_tot + bs - 1) / bs), bs, 0, st>>>(d_ymerged.ptr, ny_tot, d, d_yfl.ptr);
            size_t fsb = 0;
            if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, fsb, d_ymerged.ptr, d_yfl.ptr, d_ysel.ptr, d_nysel.ptr, ny_tot, st), "cub")) return false;
            if (!d_tmp.alloc(std::max<size_t>(fsb, 64))) return false;
            if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, fsb, d_ymerged.ptr, d_yfl.ptr, d_ysel.ptr, d_nysel.ptr, ny_tot, st), "cub")) return false;
            uint32_t h_yn = 0;
            if (!cuda_ok(cudaMemcpyAsync(&h_yn, d_nysel.ptr, 4, cudaMemcpyDeviceToHost, st), "sh_yn")) return false;
            if (!cuda_ok(cudaStreamSynchronize(st), "sh_ysync")) return false;
            if (h_yn > 0) {
                if (!d_yout.alloc(h_yn)) return false;
                k_shrink_y_untranspose<<<(int)((h_yn + bs - 1) / bs), bs, 0, st>>>(d_ysel.ptr, h_yn, d, d_yout.ptr);
                Boxes hm; hm.resize(h_yn);
                if (!fast_d2h(hm.data(), d_yout.ptr, (size_t)h_yn * sizeof(B32), st)) return false;
                res.add(std::move(hm));
            }
        }
    }
    return true;
}

}  // namespace gpuk
}  // namespace flat
}  // namespace hb

namespace hb {
namespace flat {
namespace gpuk {

// =============================================================================
// Section 5: GPU Polygon & Edge Selectors and Predicates (gpu_topo_op)
// =============================================================================
__global__ void k_poly_area_accum(GpuLayerView L, unsigned long long* __restrict__ parea) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= L.nbox) return;
    const uint32_t q = poly_of_dev(L, i);
    atomicAdd(&parea[q], (unsigned long long)area_dev(L.box[i]));
}

__global__ void k_poly_bbox_init(uint32_t np, int32_t* __restrict__ x1, int32_t* __restrict__ y1,
                                 int32_t* __restrict__ x2, int32_t* __restrict__ y2) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q < np) { x1[q] = INT32_MAX; y1[q] = INT32_MAX; x2[q] = INT32_MIN; y2[q] = INT32_MIN; }
}

__global__ void k_poly_bbox_accum(GpuLayerView L, int32_t* __restrict__ x1, int32_t* __restrict__ y1,
                                  int32_t* __restrict__ x2, int32_t* __restrict__ y2) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= L.nbox) return;
    const uint32_t q = poly_of_dev(L, i);
    const B32 b = L.box[i];
    atomicMin(&x1[q], b.x1);
    atomicMin(&y1[q], b.y1);
    atomicMax(&x2[q], b.x2);
    atomicMax(&y2[q], b.y2);
}

__global__ void k_poly_perim_accum(GpuLayerView L, unsigned long long* __restrict__ pperim) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= L.nbox) return;
    const B32 b = L.box[i];
    const uint32_t q = poly_of_dev(L, i);
    int64_t contrib = 2 * (((int64_t)b.x2 - b.x1) + ((int64_t)b.y2 - b.y1));
    const uint32_t m = L.off ? (L.off[q + 1] - L.off[q]) : 1u;
    if (m > 1) {
        const DevWindow w(L.grid, b.x1, b.y2, b.x2, b.y2);
        for (int64_t j = w.j0; j <= w.j1; ++j) {
            const size_t row = (size_t)(j * L.grid.nx);
            for (int64_t ix = w.i0; ix <= w.i1; ++ix) {
                const size_t cell = row + (size_t)ix;
                for (uint32_t k = L.grid.off[cell], z = L.grid.off[cell + 1]; k < z; ++k) {
                    const B32 c = L.box[L.grid.idx[k]];
                    if (c.y1 != b.y2 || c.x1 >= b.x2 || c.x2 <= b.x1) continue;
                    if (!is_first_cell_dev(L.grid, w, c, ix, j)) continue;
                    const int64_t ov = (int64_t)(b.x2 < c.x2 ? b.x2 : c.x2) -
                                       (int64_t)(b.x1 > c.x1 ? b.x1 : c.x1);
                    if (ov > 0) contrib -= 2 * ov;
                }
            }
        }
    }
    atomicAdd(&pperim[q], (unsigned long long)contrib);
}

__global__ void k_eval_unary_pred(GpuLayerView L, int op, int64_t lo, int64_t hi,
                                  const unsigned long long* __restrict__ metric,
                                  const int32_t* __restrict__ x1, const int32_t* __restrict__ y1,
                                  const int32_t* __restrict__ x2, const int32_t* __restrict__ y2,
                                  uint8_t* __restrict__ sel) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= L.npoly) return;
    const int base = op & ~1;
    const bool neg = (op & 1) != 0;
    bool ok = false;
    if (base == T_RECT) {
        const uint32_t m = L.off ? (L.off[q + 1] - L.off[q]) : 1u;
        ok = (m == 1);
    } else if (base == T_AREA || base == T_PERIMETER) {
        const __int128 v = (__int128)(uint64_t)metric[q];
        ok = ((__int128)lo <= v && v < (__int128)hi);
    } else {
        const int64_t w = (int64_t)x2[q] - x1[q];
        const int64_t h = (int64_t)y2[q] - y1[q];
        const __int128 v = (base == T_BBOX_MIN) ? (__int128)(w < h ? w : h) : (__int128)(w > h ? w : h);
        ok = ((__int128)lo <= v && v < (__int128)hi);
    }
    sel[q] = (ok != neg) ? 1u : 0u;
}

__global__ void k_sel_to_box_flag(GpuLayerView L, const uint8_t* __restrict__ psel,
                                  uint8_t* __restrict__ bfl) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < L.nbox) bfl[i] = psel[poly_of_dev(L, i)];
}

__global__ void k_count_sel_polys(const uint8_t* __restrict__ psel, uint32_t np,
                                  unsigned long long* __restrict__ out) {
    unsigned long long c = 0;
    const size_t stride = (size_t)gridDim.x * blockDim.x;
    for (size_t q = (size_t)blockIdx.x * blockDim.x + threadIdx.x; q < np; q += stride)
        if (psel[q]) ++c;
    typedef cub::BlockReduce<unsigned long long, 256> BR;
    __shared__ typename BR::TempStorage tmp;
    const unsigned long long bs = BR(tmp).Sum(c);
    if (threadIdx.x == 0 && bs) atomicAdd(out, bs);
}

static bool gpu_pick_polygons(const FlatMerged& A, const GpuLayerView& va,
                              const uint8_t* d_psel, uint64_t& npoly, Result& res, cudaStream_t st) {
    const uint32_t np = va.npoly, nb = va.nbox;
    npoly = 0;
    if (np == 0 || nb == 0) return true;
    const int bs = 256;
    DevBuf<unsigned long long> d_np;
    if (!d_np.alloc(1) || !d_np.zero(st)) return false;
    const int rgs = (int)std::min<size_t>((np + bs - 1) / bs, (size_t)caps().sm_count * 16);
    k_count_sel_polys<<<rgs, bs, 0, st>>>(d_psel, np, d_np.ptr);
    unsigned long long h_np = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_np, d_np.ptr, 8, cudaMemcpyDeviceToHost, st), "pick_np")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "pick_np_sync")) return false;
    npoly = (uint64_t)h_np;
    if (npoly == 0) return true;
    if (npoly == np) { res.add(A.keep); return true; }

    DevBuf<uint8_t> d_bfl;
    DevBuf<B32> d_out;
    DevBuf<uint32_t> d_nout;
    if (!d_bfl.alloc(nb) || !d_out.alloc(nb) || !d_nout.alloc(1)) return false;
    k_sel_to_box_flag<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va, d_psel, d_bfl.ptr);

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, va.box, d_bfl.ptr, d_out.ptr, d_nout.ptr, nb, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, va.box, d_bfl.ptr, d_out.ptr, d_nout.ptr, nb, st), "cub")) return false;

    uint32_t h_nb = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_nb, d_nout.ptr, 4, cudaMemcpyDeviceToHost, st), "pick_nb")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "pick_nb_sync")) return false;
    if (h_nb > 0) {
        Boxes ho; ho.resize(h_nb);
        if (!fast_d2h(ho.data(), d_out.ptr, (size_t)h_nb * sizeof(B32), st)) return false;
        res.add(std::move(ho));
    }
    return true;
}

// Simple binary polygon selectors: drive from smaller of A and B, 32-bit atomicOr flags + 64-bit cov
enum : uint32_t {
    TF_TOUCH = 1u, TF_EDGE = 2u, TF_OVER = 4u,
    TF_CONT = 8u, TF_EQ = 16u, TF_PART = 32u
};

__global__ void k_topo_simple_drive_A(GpuLayerView A, GpuLayerView B, bool need_in, uint32_t full_mask,
                                      uint32_t* __restrict__ flags, unsigned long long* __restrict__ cov,
                                      uint8_t* __restrict__ wide_fl) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= A.nbox) return;
    const uint32_t q = poly_of_dev(A, idx);
    if (!need_in && (flags[q] & full_mask) == full_mask) { wide_fl[idx] = 0; return; }
    const B32 a = A.box[idx];
    const DevWindow w(B.grid, a.x1, a.y1, a.x2, a.y2);
    const int64_t nc = w.cells();
    if (nc == 0) { wide_fl[idx] = 0; return; }
    if (nc > 128) { wide_fl[idx] = 1; return; }
    wide_fl[idx] = 0;
    uint32_t lf = 0;
    uint64_t lcov = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * B.grid.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = B.grid.off[cell], z = B.grid.off[cell + 1]; k < z; ++k) {
                const B32 b = B.box[B.grid.idx[k]];
                if (b.x1 > a.x2 || b.x2 < a.x1 || b.y1 > a.y2 || b.y2 < a.y1) continue;
                if (!is_first_cell_dev(B.grid, w, b, i, j)) continue;
                const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                lf |= TF_TOUCH | ((dx > 0 || dy > 0) ? TF_EDGE : 0u) | ((dx > 0 && dy > 0) ? TF_OVER : 0u);
                if (need_in && dx > 0 && dy > 0) lcov += (uint64_t)dx * (uint64_t)dy;
                if (!need_in && (lf & full_mask) == full_mask) goto done_a;
            }
        }
    }
done_a:
    if (lf && (flags[q] & lf) != lf) atomicOr(&flags[q], lf);
    if (need_in && lcov) atomicAdd(&cov[q], (unsigned long long)lcov);
}

__global__ void k_topo_simple_drive_B(GpuLayerView A, GpuLayerView B, bool need_in,
                                      uint32_t* __restrict__ flags, unsigned long long* __restrict__ cov,
                                      uint8_t* __restrict__ wide_fl) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= B.nbox) return;
    const B32 b = B.box[idx];
    const DevWindow w(A.grid, b.x1, b.y1, b.x2, b.y2);
    const int64_t nc = w.cells();
    if (nc == 0) { wide_fl[idx] = 0; return; }
    if (nc > 128) { wide_fl[idx] = 1; return; }
    wide_fl[idx] = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * A.grid.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                const uint32_t ai = A.grid.idx[k];
                const B32 a = A.box[ai];
                if (a.x1 > b.x2 || a.x2 < b.x1 || a.y1 > b.y2 || a.y2 < b.y1) continue;
                if (!is_first_cell_dev(A.grid, w, a, i, j)) continue;
                const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                const uint32_t f = TF_TOUCH | ((dx > 0 || dy > 0) ? TF_EDGE : 0u) | ((dx > 0 && dy > 0) ? TF_OVER : 0u);
                const uint32_t q = poly_of_dev(A, ai);
                if ((flags[q] & f) != f) atomicOr(&flags[q], f);
                if (need_in && dx > 0 && dy > 0) atomicAdd(&cov[q], (unsigned long long)((uint64_t)dx * (uint64_t)dy));
            }
        }
    }
}

__global__ void k_topo_simple_wide(GpuLayerView A, GpuLayerView B, bool drive_a, bool need_in,
                                   const WideTileTask* __restrict__ tasks, uint32_t nt,
                                   uint32_t* __restrict__ flags, unsigned long long* __restrict__ cov) {
    const uint32_t ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti >= nt) return;
    const WideTileTask tk = tasks[ti];
    if (drive_a) {
        const B32 a = A.box[tk.a_idx];
        const uint32_t q = poly_of_dev(A, tk.a_idx);
        const DevWindow w(B.grid, a.x1, a.y1, a.x2, a.y2);
        uint32_t lf = 0; uint64_t lcov = 0;
        for (int64_t j = tk.j0; j < tk.j1; ++j) {
            const size_t row = (size_t)(j * B.grid.nx);
            for (int64_t i = tk.i0; i < tk.i1; ++i) {
                const size_t cell = row + (size_t)i;
                for (uint32_t k = B.grid.off[cell], z = B.grid.off[cell + 1]; k < z; ++k) {
                    const B32 b = B.box[B.grid.idx[k]];
                    if (b.x1 > a.x2 || b.x2 < a.x1 || b.y1 > a.y2 || b.y2 < a.y1) continue;
                    if (!is_first_cell_dev(B.grid, w, b, i, j)) continue;
                    const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                    const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                    lf |= TF_TOUCH | ((dx > 0 || dy > 0) ? TF_EDGE : 0u) | ((dx > 0 && dy > 0) ? TF_OVER : 0u);
                    if (need_in && dx > 0 && dy > 0) lcov += (uint64_t)dx * (uint64_t)dy;
                }
            }
        }
        if (lf && (flags[q] & lf) != lf) atomicOr(&flags[q], lf);
        if (need_in && lcov) atomicAdd(&cov[q], (unsigned long long)lcov);
    } else {
        const B32 b = B.box[tk.a_idx];
        const DevWindow w(A.grid, b.x1, b.y1, b.x2, b.y2);
        for (int64_t j = tk.j0; j < tk.j1; ++j) {
            const size_t row = (size_t)(j * A.grid.nx);
            for (int64_t i = tk.i0; i < tk.i1; ++i) {
                const size_t cell = row + (size_t)i;
                for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                    const uint32_t ai = A.grid.idx[k];
                    const B32 a = A.box[ai];
                    if (a.x1 > b.x2 || a.x2 < b.x1 || a.y1 > b.y2 || a.y2 < b.y1) continue;
                    if (!is_first_cell_dev(A.grid, w, a, i, j)) continue;
                    const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                    const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                    const uint32_t f = TF_TOUCH | ((dx > 0 || dy > 0) ? TF_EDGE : 0u) | ((dx > 0 && dy > 0) ? TF_OVER : 0u);
                    const uint32_t q = poly_of_dev(A, ai);
                    if ((flags[q] & f) != f) atomicOr(&flags[q], f);
                    if (need_in && dx > 0 && dy > 0) atomicAdd(&cov[q], (unsigned long long)((uint64_t)dx * (uint64_t)dy));
                }
            }
        }
    }
}

__global__ void k_eval_simple_sel(uint32_t np, int op, bool need_in,
                                  const uint32_t* __restrict__ flags,
                                  const unsigned long long* __restrict__ cov,
                                  const unsigned long long* __restrict__ area_a,
                                  uint8_t* __restrict__ sel) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    const uint32_t f = flags[q];
    const bool ov = (f & TF_OVER) != 0;
    const bool edge = (f & TF_EDGE) != 0;
    const bool touch = (f & TF_TOUCH) != 0;
    const bool in = need_in && ov && (cov[q] == area_a[q]);
    sel[q] = topo_poly_select_dev(op, ov, edge, touch, in, false, false, false) ? 1u : 0u;
}

// Pair-matching polygon selectors: EQUAL, CONTAINS, COVERS, OVERLAPS
template <bool EMIT>
__global__ void k_topo_pairs_normal(GpuLayerView drv, GpuLayerView tgt, bool drv_is_A,
                                    uint32_t* __restrict__ cnt_or_off, uint8_t* __restrict__ wide_fl,
                                    uint64_t* __restrict__ pair_key, uint64_t* __restrict__ pair_area) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= drv.nbox) return;
    if (EMIT && wide_fl[idx]) return;
    const B32 a = drv.box[idx];
    const DevWindow w(tgt.grid, a.x1, a.y1, a.x2, a.y2);
    const int64_t nc = w.cells();
    if (!EMIT) {
        if (nc == 0) { cnt_or_off[idx] = 0; wide_fl[idx] = 0; return; }
        if (nc > 128) { cnt_or_off[idx] = 0; wide_fl[idx] = 1; return; }
        wide_fl[idx] = 0;
    }
    uint32_t pos = EMIT ? cnt_or_off[idx] : 0;
    if (EMIT && pos == cnt_or_off[idx + 1]) return;
    const uint32_t qdrv = EMIT ? poly_of_dev(drv, idx) : 0u;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * tgt.grid.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = tgt.grid.off[cell], z = tgt.grid.off[cell + 1]; k < z; ++k) {
                const uint32_t ti = tgt.grid.idx[k];
                const B32 b = tgt.box[ti];
                const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                if (dx <= 0 || dy <= 0) continue;
                if (!is_first_cell_dev(tgt.grid, w, b, i, j)) continue;
                if (EMIT) {
                    const uint32_t qtgt = poly_of_dev(tgt, ti);
                    const uint32_t qa = drv_is_A ? qdrv : qtgt;
                    const uint32_t qb = drv_is_A ? qtgt : qdrv;
                    pair_key[pos] = ((uint64_t)qa << 32) | (uint64_t)qb;
                    pair_area[pos] = (uint64_t)dx * (uint64_t)dy;
                }
                ++pos;
            }
        }
    }
    if (!EMIT) cnt_or_off[idx] = pos;
}

template <bool EMIT>
__global__ void k_topo_pairs_wide(GpuLayerView drv, GpuLayerView tgt, bool drv_is_A,
                                  const WideTileTask* __restrict__ tasks, uint32_t nt,
                                  uint32_t* __restrict__ cnt_or_off,
                                  uint64_t* __restrict__ pair_key, uint64_t* __restrict__ pair_area) {
    const uint32_t ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti >= nt) return;
    const WideTileTask tk = tasks[ti];
    const B32 a = drv.box[tk.a_idx];
    const DevWindow w(tgt.grid, a.x1, a.y1, a.x2, a.y2);
    uint32_t pos = EMIT ? cnt_or_off[ti] : 0;
    if (EMIT && pos == cnt_or_off[ti + 1]) return;
    const uint32_t qdrv = EMIT ? poly_of_dev(drv, tk.a_idx) : 0u;
    for (int64_t j = tk.j0; j < tk.j1; ++j) {
        const size_t row = (size_t)(j * tgt.grid.nx);
        for (int64_t i = tk.i0; i < tk.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = tgt.grid.off[cell], z = tgt.grid.off[cell + 1]; k < z; ++k) {
                const uint32_t bi = tgt.grid.idx[k];
                const B32 b = tgt.box[bi];
                const int64_t dx = (int64_t)(a.x2 < b.x2 ? a.x2 : b.x2) - (int64_t)(a.x1 > b.x1 ? a.x1 : b.x1);
                const int64_t dy = (int64_t)(a.y2 < b.y2 ? a.y2 : b.y2) - (int64_t)(a.y1 > b.y1 ? a.y1 : b.y1);
                if (dx <= 0 || dy <= 0) continue;
                if (!is_first_cell_dev(tgt.grid, w, b, i, j)) continue;
                if (EMIT) {
                    const uint32_t qtgt = poly_of_dev(tgt, bi);
                    const uint32_t qa = drv_is_A ? qdrv : qtgt;
                    const uint32_t qb = drv_is_A ? qtgt : qdrv;
                    pair_key[pos] = ((uint64_t)qa << 32) | (uint64_t)qb;
                    pair_area[pos] = (uint64_t)dx * (uint64_t)dy;
                }
                ++pos;
            }
        }
    }
    if (!EMIT) cnt_or_off[ti] = pos;
}

__global__ void k_reduce_pair_flags(const uint64_t* __restrict__ ukey, const uint64_t* __restrict__ uarea,
                                    uint32_t nu, const unsigned long long* __restrict__ area_a,
                                    const unsigned long long* __restrict__ area_b,
                                    uint32_t* __restrict__ flags) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nu) return;
    const uint64_t k = ukey[i];
    const uint32_t qa = (uint32_t)(k >> 32);
    const uint32_t qb = (uint32_t)(k & 0xffffffffull);
    const uint64_t s = uarea[i];
    const uint64_t ap = (uint64_t)area_a[qa];
    const uint64_t bp = (uint64_t)area_b[qb];
    uint32_t f = 0;
    if (s == bp) {
        f |= TF_CONT;
        if (s == ap) f |= TF_EQ;
    } else if (s < ap) {
        f |= TF_PART;
    }
    if (f) atomicOr(&flags[qa], f);
}

__global__ void k_eval_pair_sel(uint32_t np, int op, const uint32_t* __restrict__ flags,
                                uint8_t* __restrict__ sel) {
    const uint32_t q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q >= np) return;
    const uint32_t f = flags[q];
    sel[q] = topo_poly_select_dev(op, false, false, false, false,
                                  (f & TF_CONT) != 0, (f & TF_EQ) != 0, (f & TF_PART) != 0) ? 1u : 0u;
}

struct AddU64 {
    __host__ __device__ __forceinline__ uint64_t operator()(uint64_t a, uint64_t b) const { return a + b; }
};

static bool gpu_topo_pairs_impl(const FlatMerged& A, const FlatMerged& B, int op,
                                uint64_t& npoly, Result& res, cudaStream_t st) {
    const uint32_t npa = (uint32_t)A.npoly(), npb = (uint32_t)B.npoly();
    ScopedLayerView va, vb;
    const bool drv_is_A = A.box().size() <= B.box().size();
    if (!va.init(A, !drv_is_A, st) || !vb.init(B, drv_is_A, st)) return false;

    const int bs = 256;
    DevBuf<unsigned long long> d_area_a, d_area_b;
    if (!d_area_a.alloc(npa) || !d_area_a.zero(st)) return false;
    if (va.v.nbox > 0)
        k_poly_area_accum<<<(int)((va.v.nbox + bs - 1) / bs), bs, 0, st>>>(va.v, d_area_a.ptr);
    if (!d_area_b.alloc(npb) || !d_area_b.zero(st)) return false;
    if (vb.v.nbox > 0)
        k_poly_area_accum<<<(int)((vb.v.nbox + bs - 1) / bs), bs, 0, st>>>(vb.v, d_area_b.ptr);

    DevBuf<uint32_t> d_flags;
    if (!d_flags.alloc(npa) || !d_flags.zero(st)) return false;

    if (va.v.nbox > 0 && vb.v.nbox > 0) {
        const GpuLayerView& drv = drv_is_A ? va.v : vb.v;
        const GpuLayerView& tgt = drv_is_A ? vb.v : va.v;
        const Boxes& drv_h = drv_is_A ? A.box() : B.box();
        const Grid& tgt_g = drv_is_A ? B.grid : A.grid;
        const uint32_t nd = drv.nbox;

        DevBuf<uint32_t> d_cnt, d_widx, d_wcnt;
        DevBuf<uint8_t> d_wfl;
        if (!d_cnt.alloc(nd + 1) || !d_cnt.zero(st) || !d_wfl.alloc(nd)) return false;
        const int gs = (int)((nd + bs - 1) / bs);
        k_topo_pairs_normal<false><<<gs, bs, 0, st>>>(drv, tgt, drv_is_A, d_cnt.ptr, d_wfl.ptr, nullptr, nullptr);

        size_t sb = 0;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_cnt.ptr, d_cnt.ptr, nd + 1, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp;
        if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_cnt.ptr, d_cnt.ptr, nd + 1, st), "cub")) return false;

        if (!d_widx.alloc(nd) || !d_wcnt.alloc(1) || !d_wcnt.zero(st)) return false;
        k_flag_indices<<<gs, bs, 0, st>>>(d_wfl.ptr, nd, d_widx.ptr, d_wcnt.ptr);

        uint32_t n_norm = 0, n_wide = 0;
        if (!cuda_ok(cudaMemcpyAsync(&n_norm, d_cnt.ptr + nd, 4, cudaMemcpyDeviceToHost, st), "tp_nn")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&n_wide, d_wcnt.ptr, 4, cudaMemcpyDeviceToHost, st), "tp_nw")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "tp_s1")) return false;

        std::vector<WideTileTask> wtasks;
        DevBuf<WideTileTask> d_wtk;
        DevBuf<uint32_t> d_wtcnt;
        uint32_t n_wout = 0;
        if (n_wide > 0) {
            std::vector<uint32_t> h_widx(n_wide);
            if (!fast_d2h(h_widx.data(), d_widx.ptr, (size_t)n_wide * 4, st)) return false;
            append_wide_tasks(drv_h, h_widx, tgt_g, wtasks);
            if (!wtasks.empty()) {
                const uint32_t nt = (uint32_t)wtasks.size();
                if (!d_wtk.upload(wtasks.data(), nt, st) || !d_wtcnt.alloc(nt + 1) || !d_wtcnt.zero(st)) return false;
                k_topo_pairs_wide<false><<<(int)((nt + bs - 1) / bs), bs, 0, st>>>(
                    drv, tgt, drv_is_A, d_wtk.ptr, nt, d_wtcnt.ptr, nullptr, nullptr);
                size_t wsb = 0;
                if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, wsb, d_wtcnt.ptr, d_wtcnt.ptr, nt + 1, st), "cub")) return false;
                if (!d_tmp.alloc(std::max<size_t>(wsb, 64))) return false;
                if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, wsb, d_wtcnt.ptr, d_wtcnt.ptr, nt + 1, st), "cub")) return false;
                if (!cuda_ok(cudaMemcpyAsync(&n_wout, d_wtcnt.ptr + nt, 4, cudaMemcpyDeviceToHost, st), "tp_wo"))
                    return false;
                if (!cuda_ok(cudaStreamSynchronize(st), "tp_wos")) return false;
            }
        }

        const uint64_t ntot = (uint64_t)n_norm + (uint64_t)n_wout;
        if (ntot > 0 && ntot <= (uint64_t)UINT32_MAX / 2) {
            DevBuf<uint64_t> d_k1, d_v1, d_k2, d_v2, d_uk, d_uv;
            DevBuf<uint32_t> d_nu;
            if (!d_k1.alloc((size_t)ntot) || !d_v1.alloc((size_t)ntot)) return false;
            if (n_norm > 0) {
                k_topo_pairs_normal<true><<<gs, bs, 0, st>>>(
                    drv, tgt, drv_is_A, d_cnt.ptr, d_wfl.ptr, d_k1.ptr, d_v1.ptr);
            }
            if (n_wout > 0) {
                const uint32_t nt = (uint32_t)wtasks.size();
                k_topo_pairs_wide<true><<<(int)((nt + bs - 1) / bs), bs, 0, st>>>(
                    drv, tgt, drv_is_A, d_wtk.ptr, nt, d_wtcnt.ptr, d_k1.ptr + n_norm, d_v1.ptr + n_norm);
            }
            if (!d_k2.alloc((size_t)ntot) || !d_v2.alloc((size_t)ntot)) return false;
            size_t rsb = 0;
            if (!cuda_ok(cub::DeviceRadixSort::SortPairs(nullptr, rsb, d_k1.ptr, d_k2.ptr, d_v1.ptr, d_v2.ptr, (int)ntot, 0, 64, st), "cub")) return false;
            if (!d_tmp.alloc(std::max<size_t>(rsb, 64))) return false;
            if (!cuda_ok(cub::DeviceRadixSort::SortPairs(d_tmp.ptr, rsb, d_k1.ptr, d_k2.ptr, d_v1.ptr, d_v2.ptr, (int)ntot, 0, 64, st), "cub")) return false;
            d_k1.reset(); d_v1.reset();

            if (!d_uk.alloc((size_t)ntot) || !d_uv.alloc((size_t)ntot) || !d_nu.alloc(1)) return false;
            size_t redb = 0;
            if (!cuda_ok(cub::DeviceReduce::ReduceByKey(nullptr, redb, d_k2.ptr, d_uk.ptr, d_v2.ptr, d_uv.ptr,
                                           d_nu.ptr, AddU64{}, (int)ntot, st), "cub")) return false;
            if (!d_tmp.alloc(std::max<size_t>(redb, 64))) return false;
            if (!cuda_ok(cub::DeviceReduce::ReduceByKey(d_tmp.ptr, redb, d_k2.ptr, d_uk.ptr, d_v2.ptr, d_uv.ptr,
                                           d_nu.ptr, AddU64{}, (int)ntot, st), "cub")) return false;
            uint32_t h_nu = 0;
            if (!cuda_ok(cudaMemcpyAsync(&h_nu, d_nu.ptr, 4, cudaMemcpyDeviceToHost, st), "tp_nu")) return false;
            if (!cuda_ok(cudaStreamSynchronize(st), "tp_nus")) return false;
            if (h_nu > 0) {
                k_reduce_pair_flags<<<(int)((h_nu + bs - 1) / bs), bs, 0, st>>>(
                    d_uk.ptr, d_uv.ptr, h_nu, d_area_a.ptr, d_area_b.ptr, d_flags.ptr);
            }
        } else if (ntot > (uint64_t)UINT32_MAX / 2) {
            return false;  // fallback to CPU if > 2B pairs
        }
    }

    DevBuf<uint8_t> d_sel;
    if (!d_sel.alloc(npa)) return false;
    k_eval_pair_sel<<<(int)((npa + bs - 1) / bs), bs, 0, st>>>(npa, op, d_flags.ptr, d_sel.ptr);
    return gpu_pick_polygons(A, va.v, d_sel.ptr, npoly, res, st);
}

// =============================================================================
// Section 6: GPU Dimensional DRC Checks (D_WIDTH, D_SPACE, D_ENCL)
// =============================================================================
__global__ void k_width_h_flag(const B32* __restrict__ box, uint32_t n, int64_t d, uint8_t* __restrict__ fl) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) fl[i] = (((int64_t)box[i].x2 - box[i].x1) < d) ? 1u : 0u;
}

__global__ void k_width_single_flag(const B32* __restrict__ box, uint32_t n, int64_t d, uint8_t* __restrict__ fl) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = box[i];
        fl[i] = ((((int64_t)b.x2 - b.x1) < d) || (((int64_t)b.y2 - b.y1) < d)) ? 1u : 0u;
    }
}

__global__ void k_width_prep(GpuLayerView A, int64_t d,
                             uint8_t* __restrict__ h_fl, uint32_t* __restrict__ mcnt) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= A.nbox) return;
    const uint32_t q = poly_of_dev(A, i);
    const uint32_t m = A.off ? (A.off[q + 1] - A.off[q]) : 1u;
    const B32 b = A.box[i];
    if (m == 1) {
        h_fl[i] = ((((int64_t)b.x2 - b.x1) < d) || (((int64_t)b.y2 - b.y1) < d)) ? 1u : 0u;
    } else {
        h_fl[i] = (((int64_t)b.x2 - b.x1) < d) ? 1u : 0u;
        atomicAdd(&mcnt[q], 1u);
    }
}

__global__ void k_width_scatter_trans(GpuLayerView A, uint32_t* __restrict__ mcur, B32* __restrict__ tbox) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= A.nbox) return;
    const uint32_t q = poly_of_dev(A, i);
    const uint32_t m = A.off ? (A.off[q + 1] - A.off[q]) : 1u;
    if (m > 1) {
        const B32 b = A.box[i];
        const uint32_t pos = atomicAdd(&mcur[q], 1u);
        tbox[pos] = B32{ b.y1, b.x1, b.y2, b.x2 };
    }
}

__global__ void k_untranspose_b32(const B32* __restrict__ in, uint32_t n, B32* __restrict__ out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        const B32 b = in[i];
        out[i] = B32{ b.y1, b.x1, b.y2, b.x2 };
    }
}

// GPU runs_union: identical semantics to flat_kernel.cpp::runs_union
static bool gpu_runs_union(Boxes&& h, Boxes&& v, Result& res, cudaStream_t st) {
    if (h.empty() && v.empty()) return true;
    if (h.size() + v.size() > 100000) {
        if (h.empty()) { res.add(std::move(v)); return true; }
        if (v.empty()) { res.add(std::move(h)); return true; }
        DevBuf<B32> d_h, d_v;
        if (!d_h.upload(h.data(), h.size(), st) || !d_v.upload(v.data(), v.size(), st)) return false;
        DevGridResult gh;
        if (!gpu_grid_build_dev(d_h.ptr, h.size(), 4.0, gh, st)) return false;
        // Copy small host grid only if needed by overflow fallback in gpu_minus_impl
        Grid hgrid;
        hgrid.ox = gh.ox; hgrid.oy = gh.oy; hgrid.nx = gh.nx; hgrid.ny = gh.ny;
        hgrid.shx = gh.shx; hgrid.shy = gh.shy;
        hgrid.off.resize((size_t)(gh.nx * gh.ny) + 1);
        hgrid.idx.resize(gh.nnz);
        if (!fast_d2h(hgrid.off.data(), gh.off.ptr, hgrid.off.size() * 4, st)) return false;
        if (gh.nnz > 0 && !fast_d2h(hgrid.idx.data(), gh.idx.ptr, (size_t)gh.nnz * 4, st)) return false;
        Result m;
        if (!gpu_minus_impl(v, d_v.ptr, h, hgrid, d_h.ptr, gh.view(), m, st)) return false;
        res.add(std::move(h));
        res.add(std::move(m));
        return true;
    }
    std::vector<Box> u;
    u.reserve(h.size() + v.size());
    for (const Boxes* x : { &h, &v })
        for (const auto& b : *x) u.push_back(Box{ b.x1, b.y1, b.x2, b.y2 });
    u = region_merge(u);
    Boxes r; r.resize(u.size());
    for (size_t i = 0; i < u.size(); ++i)
        r[i] = B32{ (int32_t)u[i].x1, (int32_t)u[i].y1, (int32_t)u[i].x2, (int32_t)u[i].y2 };
    res.add(std::move(r));
    return true;
}

// Device exact 1D interval gaps helper for D_SPACE (matches flat_kernel.cpp::gaps)
struct DevCol { int64_t lo, hi, at; };

template <int MAXC, bool EMIT>
__device__ inline int gaps_small_dev(const B32& a, int dir, DevCol* c, int n, B32* out) {
    if (n == 0) return 0;
    const int64_t end = dir ? (int64_t)a.y2 : (int64_t)a.x2;
    if (n == 1) {
        if (c[0].at > end) {
            if (EMIT) out[0] = dir
                ? B32{ (int32_t)c[0].lo, (int32_t)end, (int32_t)c[0].hi, (int32_t)c[0].at }
                : B32{ (int32_t)end, (int32_t)c[0].lo, (int32_t)c[0].at, (int32_t)c[0].hi };
            return 1;
        }
        return 0;
    }
    int64_t cut[2 * MAXC];
    int nc = 0;
    for (int i = 0; i < n; ++i) { cut[nc++] = c[i].lo; cut[nc++] = c[i].hi; }
    for (int i = 1; i < nc; ++i) {
        int64_t key = cut[i]; int j = i - 1;
        while (j >= 0 && cut[j] > key) { cut[j + 1] = cut[j]; --j; }
        cut[j + 1] = key;
    }
    int u = 1;
    for (int i = 1; i < nc; ++i) if (cut[i] != cut[u - 1]) cut[u++] = cut[i];
    nc = u;
    // Sort c by (at, lo)
    for (int i = 1; i < n; ++i) {
        DevCol key = c[i]; int j = i - 1;
        while (j >= 0 && (c[j].at > key.at || (c[j].at == key.at && c[j].lo > key.lo))) {
            c[j + 1] = c[j]; --j;
        }
        c[j + 1] = key;
    }
    uint8_t nx[2 * MAXC];
    for (int k = 0; k < nc; ++k) nx[k] = (uint8_t)k;
    auto free_at = [&](int k) {
        while (nx[k] != k) { nx[k] = nx[nx[k]]; k = nx[k]; }
        return k;
    };
    auto lb = [&](int64_t v) {
        int lo = 0, hi = nc;
        while (lo < hi) { int m = (lo + hi) >> 1; if (cut[m] < v) lo = m + 1; else hi = m; }
        return lo;
    };
    int out_n = 0;
    for (int i = 0; i < n; ++i) {
        const int e = lb(c[i].hi);
        int k = free_at(lb(c[i].lo));
        while (k < e) {
            int z = k;
            while (z < e && nx[z] == z) { nx[z] = (uint8_t)(z + 1); ++z; }
            if (c[i].at > end) {
                if (EMIT) out[out_n] = dir
                    ? B32{ (int32_t)cut[k], (int32_t)end, (int32_t)cut[z], (int32_t)c[i].at }
                    : B32{ (int32_t)end, (int32_t)cut[k], (int32_t)c[i].at, (int32_t)cut[z] };
                ++out_n;
            }
            k = free_at(z);
        }
    }
    return out_n;
}

template <bool EMIT>
__global__ void k_dim_space(GpuLayerView A, int64_t d,
                            uint32_t* __restrict__ hcnt, uint32_t* __restrict__ vcnt,
                            uint8_t* __restrict__ ovf_fl,
                            B32* __restrict__ hout, B32* __restrict__ vout) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= A.nbox) return;
    if (EMIT && ovf_fl[idx]) return;
    const B32 a = A.box[idx];
    const int64_t qx1 = a.x1, qy1 = a.y1;
    const int64_t qx2 = (int64_t)a.x2 + d - 1, qy2 = (int64_t)a.y2 + d - 1;
    const DevWindow w(A.grid, qx1, qy1, qx2, qy2);
    if (!EMIT) {
        if (w.cells() > 128) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; return; }
        ovf_fl[idx] = 0;
    }
    if (EMIT && hcnt[idx] == hcnt[idx + 1] && vcnt[idx] == vcnt[idx + 1]) return;

    DevCol right[32], above[32];
    int nr = 0, na_ = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * A.grid.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                const B32 b = A.box[A.grid.idx[k]];
                if ((int64_t)b.x1 > qx2 || (int64_t)b.x2 < qx1 || (int64_t)b.y1 > qy2 || (int64_t)b.y2 < qy1) continue;
                if (!is_first_cell_dev(A.grid, w, b, i, j)) continue;
                const int64_t y1 = a.y1 > b.y1 ? a.y1 : b.y1;
                const int64_t y2 = a.y2 < b.y2 ? a.y2 : b.y2;
                const int64_t x1 = a.x1 > b.x1 ? a.x1 : b.x1;
                const int64_t x2 = a.x2 < b.x2 ? a.x2 : b.x2;
                if (y1 < y2) {
                    if (b.x1 >= a.x2) {
                        if (nr >= 32) { if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; } return; }
                        right[nr++] = DevCol{ y1, y2, b.x1 };
                    }
                } else if (x1 < x2 && b.y1 >= a.y2) {
                    if (na_ >= 32) { if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; } return; }
                    above[na_++] = DevCol{ x1, x2, b.y1 };
                }
            }
        }
    }
    if (!EMIT) {
        hcnt[idx] = (uint32_t)gaps_small_dev<32, false>(a, 0, right, nr, nullptr);
        vcnt[idx] = (uint32_t)gaps_small_dev<32, false>(a, 1, above, na_, nullptr);
    } else {
        if (hcnt[idx] < hcnt[idx + 1]) gaps_small_dev<32, true>(a, 0, right, nr, hout + hcnt[idx]);
        if (vcnt[idx] < vcnt[idx + 1]) gaps_small_dev<32, true>(a, 1, above, na_, vout + vcnt[idx]);
    }
}

// Device exact ENCLOSURE margins helper (matches flat_kernel.cpp::margins)
struct DevBox64 { int64_t x1, y1, x2, y2; };

template <int MAXN, bool EMIT>
__device__ inline void margins_small_dev(const DevBox64& b, const DevBox64* oc, int noc,
                                         const DevBox64* ic, int nic, int64_t d,
                                         uint32_t& h_out, uint32_t& v_out, B32* hout, B32* vout) {
    int64_t cut[4 * MAXN + 2];
    for (int side = 0; side < 4; ++side) {
        struct S { int64_t u1, u2, t1, t2; };
        auto turn = [&](const DevBox64& x) -> S {
            switch (side) {
            case 0: return S{ x.x1 - b.x2, x.x2 - b.x2, x.y1, x.y2 };
            case 1: return S{ b.x1 - x.x2, b.x1 - x.x1, x.y1, x.y2 };
            case 2: return S{ x.y1 - b.y2, x.y2 - b.y2, x.x1, x.x2 };
            default: return S{ b.y1 - x.y2, b.y1 - x.y1, x.x1, x.x2 };
            }
        };
        const S e = turn(b);
        int nc = 0;
        cut[nc++] = e.t1; cut[nc++] = e.t2;
        for (int i = 0; i < noc; ++i) {
            const S s = turn(oc[i]);
            if (s.u2 >= 0) {
                if (s.t1 > e.t1 && s.t1 < e.t2) cut[nc++] = s.t1;
                if (s.t2 > e.t1 && s.t2 < e.t2) cut[nc++] = s.t2;
            }
        }
        for (int i = 0; i < nic; ++i) {
            const S s = turn(ic[i]);
            if (s.u2 >= 0) {
                if (s.t1 > e.t1 && s.t1 < e.t2) cut[nc++] = s.t1;
                if (s.t2 > e.t1 && s.t2 < e.t2) cut[nc++] = s.t2;
            }
        }
        for (int i = 1; i < nc; ++i) {
            int64_t key = cut[i]; int j = i - 1;
            while (j >= 0 && cut[j] > key) { cut[j + 1] = cut[j]; --j; }
            cut[j + 1] = key;
        }
        int u_cnt = 1;
        for (int i = 1; i < nc; ++i) if (cut[i] != cut[u_cnt - 1]) cut[u_cnt++] = cut[i];
        nc = u_cnt;
        for (int k = 0; k + 1 < nc; ++k) {
            const int64_t t = cut[k];
            bool on = false;
            for (int i = 0; i < noc; ++i) {
                const S s = turn(oc[i]);
                if (s.t1 <= t && t < s.t2 && s.u1 <= -1 && s.u2 >= 0) { on = true; break; }
            }
            if (!on) continue;
            int64_t u = 0;
            bool more = true;
            while (more && u < d) {
                more = false;
                for (int i = 0; i < noc; ++i) {
                    const S s = turn(oc[i]);
                    if (s.t1 <= t && t < s.t2 && s.u1 <= u && u < s.u2) { u = s.u2; more = true; }
                }
            }
            if (u == 0 || u >= d) continue;
            bool met = false;
            for (int i = 0; i < nic; ++i) {
                const S s = turn(ic[i]);
                if (s.t1 <= t && t < s.t2 && s.u1 < u && s.u2 > 0) { met = true; break; }
            }
            if (met) continue;
            const int64_t t2 = cut[k + 1];
            if (side < 2) {
                if (EMIT) hout[h_out] = (side == 0)
                    ? B32{ (int32_t)b.x2, (int32_t)t, (int32_t)(b.x2 + u), (int32_t)t2 }
                    : B32{ (int32_t)(b.x1 - u), (int32_t)t, (int32_t)b.x1, (int32_t)t2 };
                ++h_out;
            } else {
                if (EMIT) vout[v_out] = (side == 2)
                    ? B32{ (int32_t)t, (int32_t)b.y2, (int32_t)t2, (int32_t)(b.y2 + u) }
                    : B32{ (int32_t)t, (int32_t)(b.y1 - u), (int32_t)t2, (int32_t)b.y1 };
                ++v_out;
            }
        }
    }
}

template <bool EMIT>
__global__ void k_dim_encl(GpuLayerView A, GpuLayerView B, int64_t d,
                           uint32_t* __restrict__ hcnt, uint32_t* __restrict__ vcnt,
                           uint8_t* __restrict__ ovf_fl,
                           B32* __restrict__ hout, B32* __restrict__ vout) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= B.nbox) return;
    if (EMIT && ovf_fl[idx]) return;
    if (EMIT && hcnt[idx] == hcnt[idx + 1] && vcnt[idx] == vcnt[idx + 1]) return;

    const B32 bi = B.box[idx];
    const DevBox64 b{ bi.x1, bi.y1, bi.x2, bi.y2 };
    const int64_t pad = d + 1;
    const DevBox64 q{ b.x1 - pad, b.y1 - pad, b.x2 + pad, b.y2 + pad };
    const DevWindow wa(A.grid, q.x1, q.y1, q.x2, q.y2);
    if (!EMIT) {
        if (wa.cells() == 0) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 0; return; }
        if (wa.cells() > 128) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; return; }
        ovf_fl[idx] = 0;
    }

    DevBox64 oc[24], ic[24];
    int noc = 0;
    for (int64_t j = wa.j0; j <= wa.j1; ++j) {
        const size_t row = (size_t)(j * A.grid.nx);
        for (int64_t i = wa.i0; i <= wa.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                const B32 a = A.box[A.grid.idx[k]];
                if ((int64_t)a.x1 > q.x2 || (int64_t)a.x2 < q.x1 || (int64_t)a.y1 > q.y2 || (int64_t)a.y2 < q.y1) continue;
                if (!is_first_cell_dev(A.grid, wa, a, i, j)) continue;
                const DevBox64 x{
                    (int64_t)a.x1 > q.x1 ? (int64_t)a.x1 : q.x1,
                    (int64_t)a.y1 > q.y1 ? (int64_t)a.y1 : q.y1,
                    (int64_t)a.x2 < q.x2 ? (int64_t)a.x2 : q.x2,
                    (int64_t)a.y2 < q.y2 ? (int64_t)a.y2 : q.y2
                };
                if (x.x1 >= x.x2 || x.y1 >= x.y2) continue;
                if (noc >= 24) { if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; } return; }
                oc[noc++] = x;
            }
        }
    }
    if (noc == 0) { if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; } return; }
    // Fast rejection: single outer box covering all 4 sides cleanly (eliminates 95-99% of vias!)
    if (noc == 1) {
        const int64_t m0 = b.x1 - oc[0].x1, m1 = b.y1 - oc[0].y1;
        const int64_t m2 = oc[0].x2 - b.x2, m3 = oc[0].y2 - b.y2;
        if ((m0 == 0 || m0 >= d) && (m1 == 0 || m1 >= d) &&
            (m2 == 0 || m2 >= d) && (m3 == 0 || m3 >= d)) {
            if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; }
            return;
        }
    }
    const DevWindow wb(B.grid, q.x1, q.y1, q.x2, q.y2);
    if (!EMIT && wb.cells() > 128) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; return; }
    int nic = 0;
    for (int64_t j = wb.j0; j <= wb.j1; ++j) {
        const size_t row = (size_t)(j * B.grid.nx);
        for (int64_t i = wb.i0; i <= wb.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = B.grid.off[cell], z = B.grid.off[cell + 1]; k < z; ++k) {
                const B32 a = B.box[B.grid.idx[k]];
                if ((int64_t)a.x1 > q.x2 || (int64_t)a.x2 < q.x1 || (int64_t)a.y1 > q.y2 || (int64_t)a.y2 < q.y1) continue;
                if (!is_first_cell_dev(B.grid, wb, a, i, j)) continue;
                const DevBox64 x{
                    (int64_t)a.x1 > q.x1 ? (int64_t)a.x1 : q.x1,
                    (int64_t)a.y1 > q.y1 ? (int64_t)a.y1 : q.y1,
                    (int64_t)a.x2 < q.x2 ? (int64_t)a.x2 : q.x2,
                    (int64_t)a.y2 < q.y2 ? (int64_t)a.y2 : q.y2
                };
                if (x.x1 >= x.x2 || x.y1 >= x.y2) continue;
                if (nic >= 24) { if (!EMIT) { hcnt[idx] = 0; vcnt[idx] = 0; ovf_fl[idx] = 1; } return; }
                ic[nic++] = x;
            }
        }
    }
    uint32_t hn = 0, vn = 0;
    margins_small_dev<24, EMIT>(b, oc, noc, ic, nic, d, hn, vn,
                                EMIT ? (hout + hcnt[idx]) : nullptr,
                                EMIT ? (vout + vcnt[idx]) : nullptr);
    if (!EMIT) { hcnt[idx] = hn; vcnt[idx] = vn; }
}

// Host overflow helpers for rare ultra-crowded SPACE/ENCL boxes (> 32/24 neighbors or > 128 cells)
static void host_space_one(const B32& a, const FlatMerged& A, int64_t d,
                           std::vector<B32>& hout, std::vector<B32>& vout) {
    struct Col { int64_t lo, hi, at; };
    std::vector<Col> right, above;
    query(A.box(), A.grid, a.x1, a.y1, (int64_t)a.x2 + d - 1, (int64_t)a.y2 + d - 1, [&](uint32_t, const B32& b) {
        const int64_t y1 = std::max(a.y1, b.y1), y2 = std::min(a.y2, b.y2);
        const int64_t x1 = std::max(a.x1, b.x1), x2 = std::min(a.x2, b.x2);
        if (y1 < y2) { if (b.x1 >= a.x2) right.push_back(Col{ y1, y2, b.x1 }); }
        else if (x1 < x2 && b.y1 >= a.y2) above.push_back(Col{ x1, x2, b.y1 });
    });
    auto do_gaps = [&](int dir, std::vector<Col>& c, std::vector<B32>& out) {
        if (c.empty()) return;
        const int64_t end = dir ? a.y2 : a.x2;
        auto put = [&](int64_t l, int64_t h, int64_t at) {
            if (at > end) out.push_back(dir ? B32{ (int32_t)l, (int32_t)end, (int32_t)h, (int32_t)at }
                                            : B32{ (int32_t)end, (int32_t)l, (int32_t)at, (int32_t)h });
        };
        if (c.size() == 1) { put(c[0].lo, c[0].hi, c[0].at); return; }
        std::vector<int64_t> cut; cut.reserve(2 * c.size());
        for (auto& x : c) { cut.push_back(x.lo); cut.push_back(x.hi); }
        std::sort(cut.begin(), cut.end());
        cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
        std::sort(c.begin(), c.end(), [](const Col& p, const Col& q) { return p.at != q.at ? p.at < q.at : p.lo < q.lo; });
        std::vector<uint32_t> nx(cut.size());
        for (size_t k = 0; k < nx.size(); ++k) nx[k] = (uint32_t)k;
        auto free_at = [&](uint32_t k) { while (nx[k] != k) { nx[k] = nx[nx[k]]; k = nx[k]; } return k; };
        for (auto& x : c) {
            const uint32_t e = (uint32_t)(std::lower_bound(cut.begin(), cut.end(), x.hi) - cut.begin());
            uint32_t k = free_at((uint32_t)(std::lower_bound(cut.begin(), cut.end(), x.lo) - cut.begin()));
            while (k < e) { uint32_t z = k; while (z < e && nx[z] == z) { nx[z] = z + 1; ++z; } put(cut[k], cut[z], x.at); k = free_at(z); }
        }
    };
    do_gaps(0, right, hout);
    do_gaps(1, above, vout);
}

static void host_encl_one(const B32& bi, const FlatMerged& A, const FlatMerged& B, int64_t d,
                          std::vector<B32>& hout, std::vector<B32>& vout) {
    const Box b{ bi.x1, bi.y1, bi.x2, bi.y2 };
    const int64_t w = d + 1;
    const Box q{ b.x1 - w, b.y1 - w, b.x2 + w, b.y2 + w };
    std::vector<Box> oc, ic;
    query(A.box(), A.grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) {
        const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q);
        if (okb(x)) oc.push_back(x);
    });
    if (oc.empty()) return;
    if (oc.size() == 1) {
        const int64_t m[4] = { b.x1 - oc[0].x1, b.y1 - oc[0].y1, oc[0].x2 - b.x2, oc[0].y2 - b.y2 };
        if ((m[0] == 0 || m[0] >= d) && (m[1] == 0 || m[1] >= d) &&
            (m[2] == 0 || m[2] >= d) && (m[3] == 0 || m[3] >= d)) return;
    }
    query(B.box(), B.grid, q.x1, q.y1, q.x2, q.y2, [&](uint32_t, const B32& a) {
        const Box x = isect(Box{ a.x1, a.y1, a.x2, a.y2 }, q);
        if (okb(x)) ic.push_back(x);
    });
    std::vector<int64_t> cut;
    for (int side = 0; side < 4; ++side) {
        struct S { int64_t u1, u2, t1, t2; };
        auto turn = [&](const Box& x) {
            switch (side) {
            case 0: return S{ x.x1 - b.x2, x.x2 - b.x2, x.y1, x.y2 };
            case 1: return S{ b.x1 - x.x2, b.x1 - x.x1, x.y1, x.y2 };
            case 2: return S{ x.y1 - b.y2, x.y2 - b.y2, x.x1, x.x2 };
            default: return S{ b.y1 - x.y2, b.y1 - x.y1, x.x1, x.x2 };
            }
        };
        const S e = turn(b);
        cut.clear(); cut.push_back(e.t1); cut.push_back(e.t2);
        for (const auto* l : { &oc, &ic })
            for (auto& x : *l) {
                const S s = turn(x);
                if (s.u2 >= 0) {
                    if (s.t1 > e.t1 && s.t1 < e.t2) cut.push_back(s.t1);
                    if (s.t2 > e.t1 && s.t2 < e.t2) cut.push_back(s.t2);
                }
            }
        std::sort(cut.begin(), cut.end());
        cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
        for (size_t k = 0; k + 1 < cut.size(); ++k) {
            const int64_t t = cut[k]; bool on = false, more = true; int64_t u = 0;
            for (auto& x : oc) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 <= -1 && s.u2 >= 0) on = true; }
            if (!on) continue;
            while (more && u < d) {
                more = false;
                for (auto& x : oc) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 <= u && u < s.u2) { u = s.u2; more = true; } }
            }
            if (u == 0 || u >= d) continue;
            bool met = false;
            for (auto& x : ic) { const S s = turn(x); if (s.t1 <= t && t < s.t2 && s.u1 < u && s.u2 > 0) met = true; }
            if (met) continue;
            const int64_t t2 = cut[k + 1];
            switch (side) {
            case 0: hout.push_back(B32{ (int32_t)b.x2, (int32_t)t, (int32_t)(b.x2 + u), (int32_t)t2 }); break;
            case 1: hout.push_back(B32{ (int32_t)(b.x1 - u), (int32_t)t, (int32_t)b.x1, (int32_t)t2 }); break;
            case 2: vout.push_back(B32{ (int32_t)t, (int32_t)b.y2, (int32_t)t2, (int32_t)(b.y2 + u) }); break;
            default: vout.push_back(B32{ (int32_t)t, (int32_t)(b.y1 - u), (int32_t)t2, (int32_t)b.y1 }); break;
            }
        }
    }
}

}  // namespace gpuk
}  // namespace flat
}  // namespace hb

namespace hb {
namespace flat {
namespace gpuk {

// =============================================================================
// Section 7: GPU Edge Selectors / Predicates & GPU Box-by-Box Selectors
// =============================================================================
struct DevCover { int32_t s1, s2; uint8_t in_b, out_b; };
struct DevIval { int32_t a, b; };

template <bool EMIT>
__device__ inline bool edge_classify_one_dev(const GpuLayerView& B, int side, int32_t c,
                                             int32_t lo, int32_t hi, int op, int64_t plo, int64_t phi,
                                             uint32_t& out_n, B32* out) {
    const bool is_len = (op == T_EDGE_LENGTH || op == T_NOT_EDGE_LENGTH);
    const bool neg = (op & 1) != 0;
    if (is_len) {
        const int64_t len = (int64_t)hi - (int64_t)lo;
        if ((plo <= len && len < phi) != neg) {
            if (EMIT) out[out_n] = strip_of_dev(side, c, lo, hi);
            ++out_n;
        }
        return true;
    }
    const bool flat = (side < 2);
    const bool up = (side == 0 || side == 2);
    const int64_t qx1 = flat ? lo : c, qy1 = flat ? c : lo;
    const int64_t qx2 = flat ? hi : c, qy2 = flat ? c : hi;
    const DevWindow w(B.grid, qx1, qy1, qx2, qy2);
    if (w.cells() > 64) return false;

    DevCover cv[32];
    int ncv = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * B.grid.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = B.grid.off[cell], z = B.grid.off[cell + 1]; k < z; ++k) {
                const B32 b = B.box[B.grid.idx[k]];
                if ((int64_t)b.x1 > qx2 || (int64_t)b.x2 < qx1 || (int64_t)b.y1 > qy2 || (int64_t)b.y2 < qy1) continue;
                if (!is_first_cell_dev(B.grid, w, b, i, j)) continue;
                const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2;
                const int32_t c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
                if (s1 < hi && s2 > lo) {
                    if (ncv >= 32) return false;
                    cv[ncv++] = DevCover{ s1, s2, (uint8_t)(up ? (c < c2) : (c > c1)),
                                          (uint8_t)(up ? (c > c1) : (c < c2)) };
                }
            }
        }
    }
    for (int i = 1; i < ncv; ++i) {
        DevCover key = cv[i]; int j = i - 1;
        while (j >= 0 && cv[j].s1 > key.s1) { cv[j + 1] = cv[j]; --j; }
        cv[j + 1] = key;
    }
    int32_t p = lo, rin = lo, rout = lo, from = lo;
    bool on = false;
    int k = 0;
    while (p < hi) {
        for (; k < ncv && cv[k].s1 <= p; ++k) {
            if (cv[k].in_b && cv[k].s2 > rin) rin = cv[k].s2;
            if (cv[k].out_b && cv[k].s2 > rout) rout = cv[k].s2;
        }
        const bool in = rin > p, out_ = rout > p;
        const bool s = topo_edge_select_dev(op, in, out_);
        if (s && !on) from = p;
        if (!s && on) {
            if (EMIT) out[out_n] = strip_of_dev(side, c, from, p);
            ++out_n;
        }
        on = s;
        int32_t n = hi;
        if (k < ncv && cv[k].s1 < n) n = cv[k].s1;
        if (in && rin < n) n = rin;
        if (out_ && rout < n) n = rout;
        p = n;
    }
    if (on) {
        if (EMIT) out[out_n] = strip_of_dev(side, c, from, hi);
        ++out_n;
    }
    return true;
}

template <bool EMIT>
__global__ void k_topo_edge_op(GpuLayerView A, GpuLayerView B, int op, int64_t plo, int64_t phi,
                               uint32_t* __restrict__ cnt_or_off, uint8_t* __restrict__ ovf_fl,
                               B32* __restrict__ out) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= A.nbox) return;
    if (EMIT && ovf_fl[idx]) return;
    if (EMIT && cnt_or_off[idx] == cnt_or_off[idx + 1]) return;

    const B32 a = A.box[idx];
    uint32_t out_n = 0;
    B32* dst = EMIT ? (out + cnt_or_off[idx]) : nullptr;

    // Horizontal sides 0 (bottom) and 1 (top)
    for (int side = 0; side < 2; ++side) {
        const int32_t y = side ? a.y2 : a.y1;
        const DevWindow w(A.grid, a.x1, y, a.x2, y);
        if (w.cells() > 64) { if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; } return; }
        DevIval t[32];
        int nt = 0;
        for (int64_t j = w.j0; j <= w.j1; ++j) {
            const size_t row = (size_t)(j * A.grid.nx);
            for (int64_t i = w.i0; i <= w.i1; ++i) {
                const size_t cell = row + (size_t)i;
                for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                    const B32 c = A.box[A.grid.idx[k]];
                    if (c.x1 > a.x2 || c.x2 < a.x1 || c.y1 > y || c.y2 < y) continue;
                    if (!is_first_cell_dev(A.grid, w, c, i, j)) continue;
                    if ((side ? c.y1 : c.y2) == y && c.x1 < a.x2 && c.x2 > a.x1) {
                        if (nt >= 32) { if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; } return; }
                        t[nt++] = DevIval{ c.x1, c.x2 };
                    }
                }
            }
        }
        for (int i = 1; i < nt; ++i) {
            DevIval key = t[i]; int j = i - 1;
            while (j >= 0 && t[j].a > key.a) { t[j + 1] = t[j]; --j; }
            t[j + 1] = key;
        }
        int32_t x = a.x1;
        for (int i = 0; i < nt; ++i) {
            if (t[i].a > x) {
                if (!edge_classify_one_dev<EMIT>(B, side, y, x, t[i].a, op, plo, phi, out_n, dst)) {
                    if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; }
                    return;
                }
            }
            if (t[i].b > x) x = t[i].b;
        }
        if (x < a.x2) {
            if (!edge_classify_one_dev<EMIT>(B, side, y, x, a.x2, op, plo, phi, out_n, dst)) {
                if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; }
                return;
            }
        }
    }
    // Vertical sides 2 (left) and 3 (right)
    for (int side = 2; side < 4; ++side) {
        const int32_t x = (side == 2) ? a.x1 : a.x2;
        bool first = true;
        {
            const DevWindow w(A.grid, x, a.y1, x, a.y1);
            for (int64_t j = w.j0; j <= w.j1 && first; ++j) {
                const size_t row = (size_t)(j * A.grid.nx);
                for (int64_t i = w.i0; i <= w.i1 && first; ++i) {
                    const size_t cell = row + (size_t)i;
                    for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                        const B32 c = A.box[A.grid.idx[k]];
                        if (c.y2 == a.y1 && ((side == 2) ? c.x1 : c.x2) == x) { first = false; break; }
                    }
                }
            }
        }
        if (!first) continue;
        int32_t y = a.y2;
        int steps = 0;
        for (bool more = true; more;) {
            if (++steps > 256) { if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; } return; }
            more = false;
            int32_t n = y;
            const DevWindow w(A.grid, x, y, x, y);
            for (int64_t j = w.j0; j <= w.j1; ++j) {
                const size_t row = (size_t)(j * A.grid.nx);
                for (int64_t i = w.i0; i <= w.i1; ++i) {
                    const size_t cell = row + (size_t)i;
                    for (uint32_t k = A.grid.off[cell], z = A.grid.off[cell + 1]; k < z; ++k) {
                        const B32 c = A.box[A.grid.idx[k]];
                        if (c.y1 == y && ((side == 2) ? c.x1 : c.x2) == x) n = c.y2;
                    }
                }
            }
            if (n != y) { y = n; more = true; }
        }
        if (!edge_classify_one_dev<EMIT>(B, side, x, a.y1, y, op, plo, phi, out_n, dst)) {
            if (!EMIT) { cnt_or_off[idx] = 0; ovf_fl[idx] = 1; }
            return;
        }
    }
    if (!EMIT) { ovf_fl[idx] = 0; cnt_or_off[idx] = out_n; }
}

// Host fallback helper for rare overflowed edge-op boxes
static void host_edge_one(const FlatMerged& A, const FlatMerged* B, uint32_t idx,
                          int op, const TopoParam& P, std::vector<B32>& out) {
    const Boxes& v = A.box();
    const B32 a = v[idx];
    const bool len = topo_is_pred(op), neg = (op & 1) != 0;
    struct Cover { int32_t s1, s2; bool in, out; };
    std::vector<std::pair<int32_t, int32_t>> t;
    std::vector<Cover> cv;
    auto strip_of = [](int side, int32_t c, int32_t lo, int32_t hi) {
        switch (side) {
        case 0: return B32{ lo, c, hi, c + 1 };
        case 1: return B32{ lo, c - 1, hi, c };
        case 2: return B32{ c, lo, c + 1, hi };
        default: return B32{ c - 1, lo, c, hi };
        }
    };
    auto emit_edge = [&](int side, int32_t c, int32_t lo, int32_t hi) {
        if (len) {
            const int64_t n = (int64_t)hi - lo;
            if ((P.lo <= n && n < P.hi) != neg) out.push_back(strip_of(side, c, lo, hi));
            return;
        }
        const bool flat = side < 2, up = (side == 0 || side == 2);
        cv.clear();
        query(B->box(), B->grid, flat ? lo : c, flat ? c : lo, flat ? hi : c, flat ? c : hi,
              [&](uint32_t, const B32& b) {
                  const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2;
                  const int32_t c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
                  if (s1 < hi && s2 > lo)
                      cv.push_back(Cover{ s1, s2, up ? c < c2 : c > c1, up ? c > c1 : c < c2 });
              });
        if (cv.size() > 1) std::sort(cv.begin(), cv.end(), [](const Cover& p, const Cover& q) { return p.s1 < q.s1; });
        int32_t p = lo, rin = lo, rout = lo, from = lo; bool on = false; size_t k = 0;
        while (p < hi) {
            for (; k < cv.size() && cv[k].s1 <= p; ++k) {
                if (cv[k].in) rin = std::max(rin, cv[k].s2);
                if (cv[k].out) rout = std::max(rout, cv[k].s2);
            }
            const bool in = rin > p, out_ = rout > p, s = topo_edge_select(op, in, out_);
            if (s && !on) from = p;
            if (!s && on) out.push_back(strip_of(side, c, from, p));
            on = s;
            int32_t n = hi;
            if (k < cv.size()) n = std::min(n, cv[k].s1);
            if (in) n = std::min(n, rin);
            if (out_) n = std::min(n, rout);
            p = n;
        }
        if (on) out.push_back(strip_of(side, c, from, hi));
    };
    for (int side = 0; side < 2; ++side) {
        const int32_t y = side ? a.y2 : a.y1; t.clear();
        query(v, A.grid, a.x1, y, a.x2, y, [&](uint32_t, const B32& c) {
            if ((side ? c.y1 : c.y2) == y && c.x1 < a.x2 && c.x2 > a.x1) t.push_back({ c.x1, c.x2 });
        });
        if (t.size() > 1) std::sort(t.begin(), t.end());
        int32_t x = a.x1;
        for (auto& c : t) { if (c.first > x) emit_edge(side, y, x, c.first); x = std::max(x, c.second); }
        if (x < a.x2) emit_edge(side, y, x, a.x2);
    }
    for (int side = 2; side < 4; ++side) {
        const int32_t x = (side == 2) ? a.x1 : a.x2; bool first = true;
        auto end = [&](const B32& c) { return side == 2 ? c.x1 : c.x2; };
        query(v, A.grid, x, a.y1, x, a.y1, [&](uint32_t, const B32& c) { if (c.y2 == a.y1 && end(c) == x) first = false; });
        if (!first) continue;
        int32_t y = a.y2;
        for (bool more = true; more;) {
            more = false; int32_t n = y;
            query(v, A.grid, x, y, x, y, [&](uint32_t, const B32& c) { if (c.y1 == y && end(c) == x) n = c.y2; });
            if (n != y) { y = n; more = true; }
        }
        emit_edge(side, x, a.y1, y);
    }
}

// GPU Box-by-Box Selectors (box_select.cpp)
struct BsKey {
    uint64_t a = 0, b = 0, n = 0;
    bool operator==(const BsKey& o) const { return a == o.a && b == o.b && n == o.n; }
};
static BsKey bs_key_of(const B32* v, size_t n) {
    const size_t G = 1u << 16, k = (n + G - 1) / G;
    std::vector<BsKey> h(k);
    auto mix = [](uint64_t x, uint64_t y) {
        const unsigned __int128 p = (unsigned __int128)x * y;
        return (uint64_t)p ^ (uint64_t)(p >> 64);
    };
    auto step = [&](BsKey& c, uint64_t w0, uint64_t w1) {
        c.a = mix(c.a ^ w0 ^ 0x9e3779b97f4a7c15ull, w1 ^ 0xe7037ed1a0b428dbull) + w0;
        const uint64_t m = (c.b ^ w1) * 0xff51afd7ed558ccdull;
        c.b = ((m << 29) | (m >> 35)) + w0 * 0xc4ceb9fe1a85ec53ull;
    };
    blocks(n, G, [&](size_t i, size_t e) {
        BsKey c;
        for (size_t j = i; j < e; ++j) { uint64_t w[2]; std::memcpy(w, v + j, 16); step(c, w[0], w[1]); }
        h[i / G] = c;
    });
    BsKey r;
    for (auto& c : h) step(r, c.a, c.b);
    r.n = n;
    return r;
}

struct BsGpuGrid {
    BsKey key;
    ResidentBlock d_b, d_off, d_idx;
    uint32_t nb = 0;
    int64_t ox = 0, oy = 0, nx = 0, ny = 0;
    int shx = 0, shy = 0;
    size_t bytes() const { return d_b.bytes + d_off.bytes + d_idx.bytes; }
    GpuGridView grid_view() const {
        return GpuGridView{ ox, oy, nx, ny, shx, shy,
                            static_cast<const uint32_t*>(d_off.ptr),
                            static_cast<const uint32_t*>(d_idx.ptr) };
    }
};

struct BsGridCache {
    std::mutex mu;
    std::vector<std::shared_ptr<BsGpuGrid>> items;
    static BsGridCache& instance() { static BsGridCache c; return c; }
    void clear() { std::lock_guard<std::mutex> lk(mu); items.clear(); }
    std::shared_ptr<BsGpuGrid> get_or_build(const B32* B, size_t nb, cudaStream_t st) {
        static const size_t lim = [] {
            const char* e = getenv("HIERBOOL_GRID_CACHE_MB");
            return (size_t)(std::max(64.0, e ? atof(e) : 512.0) * 1048576.0);
        }();
        const BsKey c = bs_key_of(B, nb);
        {
            std::lock_guard<std::mutex> lk(mu);
            for (size_t i = 0; i < items.size(); ++i) {
                if (items[i]->key == c) {
                    std::rotate(items.begin() + (long)i, items.begin() + (long)i + 1, items.end());
                    return items.back();
                }
            }
        }
        auto g = std::make_shared<BsGpuGrid>();
        g->key = c; g->nb = (uint32_t)nb;
        if (!g->d_b.alloc_copy(B, nb * sizeof(B32), st)) return nullptr;
        DevGridResult dg;
        if (!gpu_grid_build_dev(static_cast<const B32*>(g->d_b.ptr), nb, 1.0, dg, st)) return nullptr;
        g->ox = dg.ox; g->oy = dg.oy; g->nx = dg.nx; g->ny = dg.ny;
        g->shx = dg.shx; g->shy = dg.shy;
        size_t ob = 0, ib = 0;
        g->d_off.adopt(dg.off.release_raw(ob), ob);
        g->d_idx.adopt(dg.idx.release_raw(ib), ib);
        std::lock_guard<std::mutex> lk(mu);
        size_t tot = g->bytes();
        for (const auto& x : items) tot += x->bytes();
        while (tot > lim && !items.empty()) { tot -= items.front()->bytes(); items.erase(items.begin()); }
        if (tot <= lim) items.push_back(g);
        return g;
    }
};

__global__ void k_box_select_boxes(const B32* __restrict__ A, uint32_t na,
                                   const B32* __restrict__ B, GpuGridView gb,
                                   int base, bool neg, uint8_t* __restrict__ keep) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const B32 a = A[idx];
    unsigned f = 0;
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = B[gb.idx[k]];
                if (a.x1 > b.x2 || a.x2 < b.x1 || a.y1 > b.y2 || a.y2 < b.y1) continue;
                f |= bs_relate_dev(a, b);
                if (bs_settled_dev(base, f)) goto bs_done;
            }
        }
    }
bs_done:
    keep[idx] = (bs_holds_dev(base, f) != neg) ? 1u : 0u;
}

struct DevBsRun { int32_t s1, s2; uint8_t sides; };

__device__ inline bool bs_edge_is_dev(const B32& a, int e, int base, const B32* t, int nt) {
    const bool flat = (e <= 1), up_is_in = (e == 0 || e == 2);
    const int32_t lo = flat ? a.x1 : a.y1, hi = flat ? a.x2 : a.y2;
    const int32_t c = (e == 0) ? a.y1 : (e == 1) ? a.y2 : (e == 2) ? a.x1 : a.x2;
    if (lo >= hi) return base == BS_kInsideEdge || base == BS_kOutsideEdge;
    DevBsRun run[48];
    int nr = 0;
    bool touched = false;
    for (int i = 0; i < nt; ++i) {
        const B32& b = t[i];
        const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2;
        const int32_t c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
        if (c < c1 || c > c2 || s2 < lo || s1 > hi) continue;
        touched = true;
        if (base == BS_kOutsideEdge) return false;
        const uint8_t f = (uint8_t)((c < c2 ? 1 : 0) | (c > c1 ? 2 : 0));
        if (f && s1 < hi && s2 > lo && s1 < s2) run[nr++] = DevBsRun{ s1, s2, f };
    }
    if (base == BS_kOutsideEdge) return !touched;
    if (nr == 0) return false;
    for (int i = 1; i < nr; ++i) {
        DevBsRun key = run[i]; int j = i - 1;
        while (j >= 0 && run[j].s1 > key.s1) { run[j + 1] = run[j]; --j; }
        run[j + 1] = key;
    }
    int32_t p = lo, r1 = lo, r2 = lo;
    int k = 0;
    while (p < hi) {
        for (; k < nr && run[k].s1 <= p; ++k) {
            if ((run[k].sides & 1) && run[k].s2 > r1) r1 = run[k].s2;
            if ((run[k].sides & 2) && run[k].s2 > r2) r2 = run[k].s2;
        }
        const bool up = r1 > p, down = r2 > p;
        if (base == BS_kInsideEdge) { if (!up || !down) return false; }
        else if (up != down && (up == up_is_in) == (base == BS_kCoincIn)) return true;
        int32_t n = hi;
        if (k < nr && run[k].s1 < n) n = run[k].s1;
        if (up && r1 < n) n = r1;
        if (down && r2 < n) n = r2;
        p = n;
    }
    return base == BS_kInsideEdge;
}

__global__ void k_box_select_edges_mask(const B32* __restrict__ A, uint32_t na,
                                        const B32* __restrict__ B, GpuGridView gb,
                                        int base, bool neg,
                                        uint8_t* __restrict__ mask, uint32_t* __restrict__ ecnt,
                                        uint8_t* __restrict__ ovf_fl) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const B32 a = A[idx];
    const DevWindow w(gb, a.x1, a.y1, a.x2, a.y2);
    if (w.cells() > 64) { mask[idx] = 0; ecnt[idx] = 0; ovf_fl[idx] = 1; return; }
    B32 t[48];
    int nt = 0;
    for (int64_t j = w.j0; j <= w.j1; ++j) {
        const size_t row = (size_t)(j * gb.nx);
        for (int64_t i = w.i0; i <= w.i1; ++i) {
            const size_t cell = row + (size_t)i;
            for (uint32_t k = gb.off[cell], z = gb.off[cell + 1]; k < z; ++k) {
                const B32 b = B[gb.idx[k]];
                if (b.x1 > a.x2 || b.x2 < a.x1 || b.y1 > a.y2 || b.y2 < a.y1) continue;
                if (!is_first_cell_dev(gb, w, b, i, j)) continue;
                if (nt >= 48) { mask[idx] = 0; ecnt[idx] = 0; ovf_fl[idx] = 1; return; }
                t[nt++] = b;
            }
        }
    }
    uint8_t m = 0;
    uint32_t c = 0;
    for (int s = 0; s < 4; ++s) {
        if (bs_edge_is_dev(a, s, base, t, nt) != neg) { m |= (uint8_t)(1u << s); ++c; }
    }
    ovf_fl[idx] = 0;
    mask[idx] = m;
    ecnt[idx] = c;
}

__global__ void k_box_select_edges_put(const uint32_t* __restrict__ idx, const uint8_t* __restrict__ m, uint32_t n,
                                       uint8_t* __restrict__ mask, uint32_t* __restrict__ ecnt) {
    const uint32_t k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= n) return;
    mask[idx[k]] = m[k];
    ecnt[idx[k]] = (uint32_t)__popc((unsigned)m[k]);
}

__global__ void k_box_select_edges_emit(const B32* __restrict__ A, uint32_t na,
                                        const uint8_t* __restrict__ mask, const uint32_t* __restrict__ off,
                                        B32* __restrict__ out) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= na) return;
    const uint8_t m = mask[idx];
    if (!m) return;
    uint32_t pos = off[idx];
    const B32 a = A[idx];
    for (int s = 0; s < 4; ++s) if (m & (1u << s)) out[pos++] = bs_edge_box_dev(a, s);
}

// =============================================================================
// Section 8: GPU Sliding-Window CMP Density (gpu_flat_density)
// =============================================================================
__device__ __forceinline__ int64_t floor_div_dev(int64_t a, int64_t b) {
    int64_t q = a / b;
    if (a < 0 && a % b != 0) --q;
    return q;
}

__global__ void k_density_accum(const Box* __restrict__ boxes, size_t n,
                                int64_t ox, int64_t oy, int64_t step, int64_t nx, int64_t ny,
                                unsigned long long* __restrict__ grid,
                                uint32_t* __restrict__ wide_idx, uint32_t* __restrict__ wide_cnt) {
    const size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const Box b = boxes[i];
    if (b.x1 >= b.x2 || b.y1 >= b.y2) return;
    int64_t gx0 = floor_div_dev(b.x1 - ox, step);
    int64_t gx1 = floor_div_dev(b.x2 - 1 - ox, step);
    int64_t gy0 = floor_div_dev(b.y1 - oy, step);
    int64_t gy1 = floor_div_dev(b.y2 - 1 - oy, step);
    if (gx0 < 0) gx0 = 0; if (gx1 >= nx) gx1 = nx - 1;
    if (gy0 < 0) gy0 = 0; if (gy1 >= ny) gy1 = ny - 1;
    if (gx0 > gx1 || gy0 > gy1) return;
    if ((gx1 - gx0 + 1) * (gy1 - gy0 + 1) > 256) {
        const uint32_t pos = atomicAdd(wide_cnt, 1u);
        wide_idx[pos] = (uint32_t)i;
        return;
    }
    for (int64_t gy = gy0; gy <= gy1; ++gy) {
        const int64_t cy0 = oy + gy * step, cy1 = cy0 + step;
        const int64_t dy = (b.y2 < cy1 ? b.y2 : cy1) - (b.y1 > cy0 ? b.y1 : cy0);
        if (dy <= 0) continue;
        for (int64_t gx = gx0; gx <= gx1; ++gx) {
            const int64_t cx0 = ox + gx * step, cx1 = cx0 + step;
            const int64_t dx = (b.x2 < cx1 ? b.x2 : cx1) - (b.x1 > cx0 ? b.x1 : cx0);
            if (dx > 0) atomicAdd(&grid[(size_t)(gy * nx + gx)], (unsigned long long)(dx * dy));
        }
    }
}

__global__ void k_density_accum_wide(const Box* __restrict__ boxes, const uint32_t* __restrict__ wide_idx,
                                     uint32_t nwide, int64_t ox, int64_t oy, int64_t step,
                                     int64_t nx, int64_t ny, unsigned long long* __restrict__ grid) {
    if (blockIdx.x >= nwide) return;
    const Box b = boxes[wide_idx[blockIdx.x]];
    int64_t gx0 = floor_div_dev(b.x1 - ox, step);
    int64_t gx1 = floor_div_dev(b.x2 - 1 - ox, step);
    int64_t gy0 = floor_div_dev(b.y1 - oy, step);
    int64_t gy1 = floor_div_dev(b.y2 - 1 - oy, step);
    if (gx0 < 0) gx0 = 0; if (gx1 >= nx) gx1 = nx - 1;
    if (gy0 < 0) gy0 = 0; if (gy1 >= ny) gy1 = ny - 1;
    const int64_t w = gx1 - gx0 + 1;
    const int64_t tot = w * (gy1 - gy0 + 1);
    for (int64_t t = threadIdx.x; t < tot; t += blockDim.x) {
        const int64_t gy = gy0 + t / w;
        const int64_t gx = gx0 + t % w;
        const int64_t cy0 = oy + gy * step, cy1 = cy0 + step;
        const int64_t cx0 = ox + gx * step, cx1 = cx0 + step;
        const int64_t dy = (b.y2 < cy1 ? b.y2 : cy1) - (b.y1 > cy0 ? b.y1 : cy0);
        const int64_t dx = (b.x2 < cx1 ? b.x2 : cx1) - (b.x1 > cx0 ? b.x1 : cx0);
        if (dx > 0 && dy > 0) atomicAdd(&grid[(size_t)(gy * nx + gx)], (unsigned long long)(dx * dy));
    }
}

}  // namespace gpuk

// =============================================================================
// Section 9: Public C++ Entrypoints (hb::flat::gpu_*)
// =============================================================================
using namespace gpuk;

// ---- test hook (test_gpu_flat_fault): the nth check from now fails (mode 1), every check from the
// nth on fails (mode 2), or a launch just before the nth check is refused by the runtime (mode 3)
namespace gpuk {
__global__ void k_nothing() {}
cudaError_t fault_point(cudaError_t e) {
    const long k = ++g_fault.seen;
    if (g_fault.nth <= 0 || k < g_fault.nth || (g_fault.mode != 2 && k > g_fault.nth)) return e;
    if (g_fault.mode == 3) { k_nothing<<<1, 1 << 20, 0, stream()>>>(); return e; }
    return cudaErrorUnknown;
}
}  // namespace gpuk
void gpu_flat_test_fault(long nth, int mode) { g_fault.nth = nth; g_fault.mode = mode; g_fault.seen = g_fault.failed = 0; }
long gpu_flat_test_checks() { return g_fault.seen; }
long gpu_flat_test_failed() { return g_fault.failed; }

bool gpu_flat_available() { return caps().ok; }

bool gpu_flat_enabled(size_t n_work) {
    if (!caps().ok) return false;
    static const bool enabled = [] {
        const char* e = getenv("MAGPARSER_GPU_FLAT");
        if (e && (*e == '0' || *e == 'n' || *e == 'N' || *e == 'f' || *e == 'F')) return false;
        const char* off = getenv("OMP_TARGET_OFFLOAD");
        if (off && (!strcmp(off, "DISABLED") || !strcmp(off, "disabled"))) return false;
        return true;
    }();
    if (!enabled) return false;
    static const size_t min_n = [] {
        const char* e = getenv("MAGPARSER_GPU_FLAT_MIN");
        if (e && *e) return (size_t)std::max<long long>(0, strtoll(e, nullptr, 10));
        return (size_t)4096;
    }();
    return n_work >= min_n;
}

bool gpu_flat_verify_mode() {
    static const bool v = [] {
        const char* e = getenv("MAGPARSER_GPU_FLAT_VERIFY");
        return e && (*e == '1' || *e == 'y' || *e == 'Y' || *e == 't' || *e == 'T');
    }();
    return v;
}

void gpu_flat_drop_caches() {
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    ResidentTracker::instance().drop_all();
    BsGridCache::instance().clear();
    DevPool::instance().trim(0);
    PinnedStage::instance().release();
}

void gpu_ensure_resident(const FlatMerged& M) {
    if (!caps().ok || !resident_enabled()) return;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    ScopedLayerView v;
    cudaGetLastError();
    v.init(M, !M.grid.off.empty(), stream());
    cuda_ok(cudaStreamSynchronize(stream()), "resident");
}

bool gpu_grid_build(const B32* v, size_t n, double per_cell, Grid& out_grid) {
    if (!gpu_flat_enabled(n) || n == 0 || n >= UINT32_MAX) return false;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    DevBuf<B32> d_tmp_v;
    const B32* d_v = v;
    if (!caps().pageable_access) {
        if (!d_tmp_v.upload(v, n, st)) return false;
        d_v = d_tmp_v.ptr;
    }
    DevGridResult dg;
    if (!gpu_grid_build_dev(d_v, n, per_cell, dg, st)) return false;
    out_grid.ox = dg.ox; out_grid.oy = dg.oy;
    out_grid.nx = dg.nx; out_grid.ny = dg.ny;
    out_grid.shx = dg.shx; out_grid.shy = dg.shy;
    const size_t nc = (size_t)(dg.nx * dg.ny);
    out_grid.off.resize(nc + 1);
    out_grid.idx.resize(dg.nnz);
    if (!fast_d2h(out_grid.off.data(), dg.off.ptr, (nc + 1) * 4, st)) return false;
    if (dg.nnz > 0 && !fast_d2h(out_grid.idx.data(), dg.idx.ptr, (size_t)dg.nnz * 4, st)) return false;
    return true;
}

bool gpu_merge_layer(const Boxes& raw_in, bool need_grid, std::shared_ptr<FlatMerged>& out) {
    if (!gpu_flat_enabled(raw_in.size()) || raw_in.size() >= UINT32_MAX) return false;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) {
        const auto t = std::chrono::steady_clock::now();
        if (gpu_verbose()) fprintf(stderr, "[gpu_flat]   merge:%-8s %.3f s\n", what,
                                   std::chrono::duration<double>(t - t0).count());
        t0 = t;
    };

    const size_t n0 = raw_in.size();
    auto M = std::make_shared<FlatMerged>();
    if (n0 == 0) { M->keep = std::make_shared<const Boxes>(); out = M; return true; }

    const int bs = 256;
    // 1. Filter valid boxes (x1 < x2 && y1 < y2) on GPU
    DevBuf<B32> d_in_tmp, d_valid;
    const B32* d_in = raw_in.data();
    if (!caps().pageable_access) {
        if (!d_in_tmp.upload(raw_in.data(), n0, st)) return false;
        d_in = d_in_tmp.ptr;
    }
    DevBuf<uint8_t> d_fl;
    DevBuf<uint32_t> d_nval;
    if (!d_fl.alloc(n0) || !d_valid.alloc(n0) || !d_nval.alloc(1)) return false;
    k_flag_valid_b32<<<(int)((n0 + bs - 1) / bs), bs, 0, st>>>(d_in, n0, d_fl.ptr);

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, d_in, d_fl.ptr, d_valid.ptr, d_nval.ptr, n0, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp;
    if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, d_in, d_fl.ptr, d_valid.ptr, d_nval.ptr, n0, st), "cub")) return false;

    uint32_t nv = 0;
    if (!cuda_ok(cudaMemcpyAsync(&nv, d_nval.ptr, 4, cudaMemcpyDeviceToHost, st), "ml_nv")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "ml_nvs")) return false;
    d_in_tmp.reset();
    if (nv == 0) { M->keep = std::make_shared<const Boxes>(); out = M; return true; }

    // 2. 2-pass CUB RadixSort (pack_yx(y2,x2) then morton64(x1,y1)) + exact dedup
    DevBuf<uint64_t> d_k1, d_k2;
    DevBuf<uint32_t> d_v1, d_v2;
    DevBuf<B32> d_s1, d_s2;
    if (!d_k1.alloc(nv) || !d_k2.alloc(nv) || !d_v1.alloc(nv) || !d_v2.alloc(nv)) return false;
    k_make_key_yx2<<<(int)((nv + bs - 1) / bs), bs, 0, st>>>(d_valid.ptr, nv, d_k1.ptr, d_v1.ptr);
    size_t rsb = 0;
    if (!cuda_ok(cub::DeviceRadixSort::SortPairs(nullptr, rsb, d_k1.ptr, d_k2.ptr, d_v1.ptr, d_v2.ptr, nv, 0, 64, st), "cub")) return false;
    if (!d_tmp.alloc(std::max<size_t>(rsb, 64))) return false;
    if (!cuda_ok(cub::DeviceRadixSort::SortPairs(d_tmp.ptr, rsb, d_k1.ptr, d_k2.ptr, d_v1.ptr, d_v2.ptr, nv, 0, 64, st), "cub")) return false;
    if (!d_s1.alloc(nv)) return false;
    k_gather_make_morton1<<<(int)((nv + bs - 1) / bs), bs, 0, st>>>(d_valid.ptr, d_v2.ptr, nv, d_s1.ptr, d_k1.ptr, d_v1.ptr);
    d_valid.reset();
    if (!cuda_ok(cub::DeviceRadixSort::SortPairs(d_tmp.ptr, rsb, d_k1.ptr, d_k2.ptr, d_v1.ptr, d_v2.ptr, nv, 0, 64, st), "cub")) return false;
    d_k1.reset(); d_k2.reset(); d_v1.reset();
    if (!d_s2.alloc(nv)) return false;
    k_gather_b32<<<(int)((nv + bs - 1) / bs), bs, 0, st>>>(d_s1.ptr, d_v2.ptr, nv, d_s2.ptr);
    d_v2.reset();
    // Deduplicate adjacent equal B32
    k_flag_unique_b32<<<(int)((nv + bs - 1) / bs), bs, 0, st>>>(d_s2.ptr, nv, d_fl.ptr);
    size_t usb = 0;
    if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, usb, d_s2.ptr, d_fl.ptr, d_s1.ptr, d_nval.ptr, nv, st), "cub")) return false;
    if (!d_tmp.alloc(std::max<size_t>(usb, 64))) return false;
    if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, usb, d_s2.ptr, d_fl.ptr, d_s1.ptr, d_nval.ptr, nv, st), "cub")) return false;
    uint32_t n = 0;
    if (!cuda_ok(cudaMemcpyAsync(&n, d_nval.ptr, 4, cudaMemcpyDeviceToHost, st), "ml_nu")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "ml_nus")) return false;
    d_s2.reset(); d_fl.reset();
    if (n == 0) { M->keep = std::make_shared<const Boxes>(); out = M; return true; }
    if (!gpu_hull_of(d_s1.ptr, n, M->hull, st)) return false;
    lap("order");

    // 3. Build PNUM spatial grid (per_cell = 6) on GPU
    DevGridResult pg;
    if (!gpu_grid_build_dev(d_s1.ptr, n, 6.0, pg, st, &M->hull)) return false;
    lap("grid");

    // 4. Lock-free GPU Union-Find PNUM
    DevBuf<uint32_t> d_par, d_crowd, d_ncrowd;
    const size_t pnc = (size_t)(pg.nx * pg.ny);
    if (!d_par.alloc(n) || !d_crowd.alloc(pnc) || !d_ncrowd.alloc(1) || !d_ncrowd.zero(st)) return false;
    k_uf_init<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(d_par.ptr, n);
    k_uf_unite_normal<<<(int)((pnc + bs - 1) / bs), bs, 0, st>>>(
        d_s1.ptr, pg.off.ptr, pg.idx.ptr, pnc, d_par.ptr, d_crowd.ptr, d_ncrowd.ptr);
    uint32_t h_ncrowd = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_ncrowd, d_ncrowd.ptr, 4, cudaMemcpyDeviceToHost, st), "ml_nc")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "ml_ncs")) return false;
    if (h_ncrowd > 0) {
        k_uf_unite_crowded<<<h_ncrowd, 256, 0, st>>>(
            d_s1.ptr, pg.off.ptr, pg.idx.ptr, d_crowd.ptr, h_ncrowd, d_par.ptr);
    }
    pg.off.reset(); pg.idx.reset(); d_crowd.reset();
    lap("unite");

    // 5. Number polygons & group boxes into per-polygon CSR
    DevBuf<uint32_t> d_rpid;
    if (!d_rpid.alloc(n + 1) || !d_rpid.zero(st)) return false;
    k_uf_flatten_mark<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(d_par.ptr, d_rpid.ptr, n);
    size_t psb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, psb, d_rpid.ptr, d_rpid.ptr, n + 1, st), "cub")) return false;
    if (!d_tmp.alloc(std::max<size_t>(psb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, psb, d_rpid.ptr, d_rpid.ptr, n + 1, st), "cub")) return false;
    uint32_t np = 0;
    if (!cuda_ok(cudaMemcpyAsync(&np, d_rpid.ptr + n, 4, cudaMemcpyDeviceToHost, st), "ml_np")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "ml_nps")) return false;

    DevBuf<uint32_t> d_poff, d_pcur;
    DevBuf<B32> d_pbox;
    if (!d_poff.alloc(np + 1) || !d_poff.zero(st)) return false;
    k_count_poly_boxes<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(d_par.ptr, d_rpid.ptr, d_poff.ptr, n);
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, psb, d_poff.ptr, d_poff.ptr, np + 1, st), "cub")) return false;
    if (!d_tmp.alloc(std::max<size_t>(psb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, psb, d_poff.ptr, d_poff.ptr, np + 1, st), "cub")) return false;
    if (!d_pcur.alloc(np + 1) || !d_pbox.alloc(n)) return false;
    if (!cuda_ok(cudaMemcpyAsync(d_pcur.ptr, d_poff.ptr, (np + 1) * 4, cudaMemcpyDeviceToDevice, st), "copy")) return false;
    k_scatter_poly_boxes<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(
        d_s1.ptr, d_par.ptr, d_rpid.ptr, d_pcur.ptr, d_pbox.ptr, n);
    d_s1.reset(); d_par.reset(); d_rpid.reset(); d_pcur.reset();
    lap("number");

    // 6. Bucketed GPU per-polygon canonical merge
    DevBuf<B32> d_merged;
    DevBuf<uint32_t> d_moff;
    uint32_t nm = 0;
    if (!gpu_merge_polygons_bucketed(d_pbox.ptr, d_poff.ptr, np, d_merged, d_moff, nm, st)) return false;
    d_pbox.reset(); d_poff.reset();
    lap("merge");

    // 7. Build mark table & lookup grid (per_cell = 1) directly from GPU-resident d_merged!
    M->np = np;
    DevBuf<uint32_t> d_mark;
    if (nm != np) {
        const uint32_t nmark = (nm + 15u) >> 4;
        if (!d_mark.alloc(nmark) || !d_mark.zero(st)) return false;
        k_build_mark<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(d_moff.ptr, np, d_mark.ptr);
    }

    DevGridResult lg;
    if (need_grid && nm > 0) {
        if (!gpu_grid_build_dev(d_merged.ptr, nm, 1.0, lg, st, &M->hull)) return false;
        lap("index");
    }

    // 8. Copy canonical outputs to host FlatMerged using fast double-buffered pinned D2H
    auto hb_boxes = std::make_shared<Boxes>();
    hb_boxes->resize(nm);
    if (nm > 0 && !fast_d2h(hb_boxes->data(), d_merged.ptr, (size_t)nm * sizeof(B32), st)) return false;
    if (nm != np) {
        M->off.resize(np + 1);
        M->mark.resize((nm + 15u) >> 4);
        if (!fast_d2h(M->off.data(), d_moff.ptr, (size_t)(np + 1) * 4, st)) return false;
        if (!M->mark.empty() && !fast_d2h(M->mark.data(), d_mark.ptr, M->mark.size() * 4, st)) return false;
    }
    if (need_grid && nm > 0) {
        M->grid.ox = lg.ox; M->grid.oy = lg.oy; M->grid.nx = lg.nx; M->grid.ny = lg.ny;
        M->grid.shx = lg.shx; M->grid.shy = lg.shy;
        const size_t lnc = (size_t)(lg.nx * lg.ny);
        M->grid.off.resize(lnc + 1);
        M->grid.idx.resize(lg.nnz);
        if (!fast_d2h(M->grid.off.data(), lg.off.ptr, (lnc + 1) * 4, st)) return false;
        if (lg.nnz > 0 && !fast_d2h(M->grid.idx.data(), lg.idx.ptr, (size_t)lg.nnz * 4, st)) return false;
    }
    M->keep = hb_boxes;

    // 9. Keep GPU buffers resident inside M->gpu (ZERO redundant H2D upload on all subsequent ops!)
    const size_t res_bytes = d_merged.alloc_bytes + d_moff.alloc_bytes + d_mark.alloc_bytes +
                             lg.off.alloc_bytes + lg.idx.alloc_bytes;
    if (resident_enabled() && nm > 0 && res_bytes <= resident_limit_bytes() / 2) {
        auto g = std::make_shared<GpuFlatLayer>();
        g->nbox = nm; g->npoly = np;
        size_t b0 = 0; g->box.adopt(d_merged.release_raw(b0), b0);
        if (nm != np) {
            size_t b1 = 0, b2 = 0;
            g->off.adopt(d_moff.release_raw(b1), b1);
            g->mark.adopt(d_mark.release_raw(b2), b2);
        }
        if (need_grid) {
            g->ox = lg.ox; g->oy = lg.oy; g->nx = lg.nx; g->ny = lg.ny;
            g->shx = lg.shx; g->shy = lg.shy; g->has_grid = true;
            size_t b3 = 0, b4 = 0;
            g->grid_off.adopt(lg.off.release_raw(b3), b3);
            g->grid_idx.adopt(lg.idx.release_raw(b4), b4);
        }
        M->gpu = g;
        ResidentTracker::instance().add(g);
    }
    lap("d2h");
    out = M;
    return true;
}

bool gpu_bool_op(const FlatMerged& A, const FlatMerged& B, int op, Result& out) {
    if (!gpu_flat_enabled(A.box().size() + B.box().size())) return false;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    switch (op) {
    case OP_AND: return gpu_both_impl(A, B, out, st);
    case OP_NOT: return gpu_minus_layers(A, B, out, st);
    case OP_OR: {
        const bool a_big = A.box().size() >= B.box().size();
        const FlatMerged& x = a_big ? A : B;
        const FlatMerged& y = a_big ? B : A;
        Result r;
        if (!gpu_minus_layers(y, x, r, st)) return false;       // nothing in `out` unless all of it is there
        out.add(x.keep);
        out.add(std::move(r));
        return true;
    }
    case OP_XOR: {
        Result r1, r2;
        if (!gpu_minus_layers(A, B, r1, st) || !gpu_minus_layers(B, A, r2, st)) return false;
        out.add(std::move(r1));
        out.add(std::move(r2));
        return true;
    }
    default: return false;
    }
}

bool gpu_grow_op(const FlatMerged& A, int64_t d, Result& out) {
    const size_t n = A.box().size();
    if (!gpu_flat_enabled(n)) return false;
    if (n == 0) return true;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    ScopedLayerView va;
    if (!va.init(A, false, st)) return false;
    DevBuf<B32> d_out;
    if (!d_out.alloc(n)) return false;
    const int bs = 256;
    k_grow_b32<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(va.v.box, (uint32_t)n, d, d_out.ptr);
    Boxes ho; ho.resize(n);
    if (!fast_d2h(ho.data(), d_out.ptr, n * sizeof(B32), st)) return false;
    out.add(std::move(ho));
    return true;
}

bool gpu_shrink_op(const FlatMerged& A, int64_t d, Result& out) {
    if (!gpu_flat_enabled(A.box().size())) return false;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    return gpu_shrink_impl(A, d, out, stream());
}

bool gpu_topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P,
                 uint64_t& npoly, Result& out) {
    const size_t nwork = A.box().size() + (B ? B->box().size() : 0);
    if (!gpu_flat_enabled(nwork)) return false;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    const int bs = 256;
    const int base = op & ~1;

    // 1. Edge ops
    if (topo_is_edge(op)) {
        npoly = 0;
        const uint32_t na = (uint32_t)A.box().size();
        if (na == 0) return true;
        ScopedLayerView va, vb;
        if (!va.init(A, true, st)) return false;
        GpuLayerView bv{};
        if (B) { if (!vb.init(*B, true, st)) return false; bv = vb.v; }

        DevBuf<uint32_t> d_cnt, d_oidx, d_ocnt;
        DevBuf<uint8_t> d_ofl;
        if (!d_cnt.alloc(na + 1) || !d_cnt.zero(st) || !d_ofl.alloc(na)) return false;
        const int gs = (int)((na + bs - 1) / bs);
        k_topo_edge_op<false><<<gs, bs, 0, st>>>(va.v, bv, op, P.lo, P.hi, d_cnt.ptr, d_ofl.ptr, nullptr);

        size_t sb = 0;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp;
        if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_cnt.ptr, d_cnt.ptr, na + 1, st), "cub")) return false;

        if (!d_oidx.alloc(na) || !d_ocnt.alloc(1) || !d_ocnt.zero(st)) return false;
        k_flag_indices<<<gs, bs, 0, st>>>(d_ofl.ptr, na, d_oidx.ptr, d_ocnt.ptr);
        uint32_t h_en = 0, h_on = 0;
        if (!cuda_ok(cudaMemcpyAsync(&h_en, d_cnt.ptr + na, 4, cudaMemcpyDeviceToHost, st), "te_en")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&h_on, d_ocnt.ptr, 4, cudaMemcpyDeviceToHost, st), "te_on")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "te_s1")) return false;

        if (h_en > 0) {
            DevBuf<B32> d_out;
            if (!d_out.alloc(h_en)) return false;
            k_topo_edge_op<true><<<gs, bs, 0, st>>>(va.v, bv, op, P.lo, P.hi, d_cnt.ptr, d_ofl.ptr, d_out.ptr);
            Boxes ho; ho.resize(h_en);
            if (!fast_d2h(ho.data(), d_out.ptr, (size_t)h_en * sizeof(B32), st)) return false;
            out.add(std::move(ho));
        }
        if (h_on > 0) {
            std::vector<uint32_t> h_oi(h_on);
            if (!fast_d2h(h_oi.data(), d_oidx.ptr, (size_t)h_on * 4, st)) return false;
            std::vector<std::vector<B32>> opart(h_on);
            detail::par_for(h_on, true, 1, [&](size_t k) { host_edge_one(A, B, h_oi[k], op, P, opart[k]); });
            size_t tot = 0; for (const auto& v : opart) tot += v.size();
            if (tot > 0) {
                Boxes ho; ho.resize(tot); size_t pos = 0;
                for (const auto& v : opart) if (!v.empty()) { std::memcpy(ho.data() + pos, v.data(), v.size() * sizeof(B32)); pos += v.size(); }
                out.add(std::move(ho));
            }
        }
        return true;
    }

    // 2. Pair-matching polygon selectors
    if (base == T_EQUAL || base == T_CONTAINS || base == T_COVERS || base == T_OVERLAPS) {
        return gpu_topo_pairs_impl(A, *B, op, npoly, out, st);
    }

    // 3. Unary polygon predicates
    if (topo_is_pred(op)) {
        const uint32_t np = (uint32_t)A.npoly(), nb = (uint32_t)A.box().size();
        if (np == 0) { npoly = 0; return true; }
        ScopedLayerView va;
        if (!va.init(A, base == T_PERIMETER, st)) return false;
        DevBuf<unsigned long long> d_met;
        DevBuf<int32_t> d_x1, d_y1, d_x2, d_y2;
        if (base == T_AREA) {
            if (!d_met.alloc(np) || !d_met.zero(st)) return false;
            k_poly_area_accum<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d_met.ptr);
        } else if (base == T_PERIMETER) {
            if (!d_met.alloc(np) || !d_met.zero(st)) return false;
            k_poly_perim_accum<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d_met.ptr);
        } else if (base == T_BBOX_MIN || base == T_BBOX_MAX) {
            if (!d_x1.alloc(np) || !d_y1.alloc(np) || !d_x2.alloc(np) || !d_y2.alloc(np)) return false;
            k_poly_bbox_init<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(np, d_x1.ptr, d_y1.ptr, d_x2.ptr, d_y2.ptr);
            k_poly_bbox_accum<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d_x1.ptr, d_y1.ptr, d_x2.ptr, d_y2.ptr);
        }
        DevBuf<uint8_t> d_sel;
        if (!d_sel.alloc(np)) return false;
        k_eval_unary_pred<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(
            va.v, op, P.lo, P.hi, d_met.ptr, d_x1.ptr, d_y1.ptr, d_x2.ptr, d_y2.ptr, d_sel.ptr);
        return gpu_pick_polygons(A, va.v, d_sel.ptr, npoly, out, st);
    }

    // 4. Simple binary polygon selectors
    const uint32_t np = (uint32_t)A.npoly();
    if (np == 0) { npoly = 0; return true; }
    const bool need_in = (base == T_INSIDE || base == T_COVEREDBY || base == T_CUT);
    const uint32_t full = need_in ? 0xffu : (base == T_INTERACT) ? (TF_TOUCH | TF_EDGE | TF_OVER)
                         : (base == T_OUTSIDE || base == T_DISJOINT) ? TF_TOUCH : (TF_TOUCH | TF_EDGE | TF_OVER);
    const bool drive_a = A.box().size() <= B->box().size();

    ScopedLayerView va, vb;
    if (!va.init(A, !drive_a, st) || !vb.init(*B, drive_a, st)) return false;

    DevBuf<uint32_t> d_flags;
    DevBuf<unsigned long long> d_cov, d_area_a;
    if (!d_flags.alloc(np) || !d_flags.zero(st)) return false;
    if (need_in) {
        if (!d_cov.alloc(np) || !d_cov.zero(st) || !d_area_a.alloc(np) || !d_area_a.zero(st)) return false;
        k_poly_area_accum<<<(int)((va.v.nbox + bs - 1) / bs), bs, 0, st>>>(va.v, d_area_a.ptr);
    }

    if (va.v.nbox > 0 && vb.v.nbox > 0) {
        const uint32_t nd = drive_a ? va.v.nbox : vb.v.nbox;
        DevBuf<uint8_t> d_wfl;
        DevBuf<uint32_t> d_widx, d_wcnt;
        if (!d_wfl.alloc(nd) || !d_widx.alloc(nd) || !d_wcnt.alloc(1) || !d_wcnt.zero(st)) return false;
        const int gs = (int)((nd + bs - 1) / bs);
        if (drive_a) {
            k_topo_simple_drive_A<<<gs, bs, 0, st>>>(va.v, vb.v, need_in, full, d_flags.ptr, d_cov.ptr, d_wfl.ptr);
        } else {
            k_topo_simple_drive_B<<<gs, bs, 0, st>>>(va.v, vb.v, need_in, d_flags.ptr, d_cov.ptr, d_wfl.ptr);
        }
        k_flag_indices<<<gs, bs, 0, st>>>(d_wfl.ptr, nd, d_widx.ptr, d_wcnt.ptr);
        uint32_t n_wide = 0;
        if (!cuda_ok(cudaMemcpyAsync(&n_wide, d_wcnt.ptr, 4, cudaMemcpyDeviceToHost, st), "ts_nw")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "ts_nws")) return false;
        if (n_wide > 0) {
            std::vector<uint32_t> h_widx(n_wide);
            if (!fast_d2h(h_widx.data(), d_widx.ptr, (size_t)n_wide * 4, st)) return false;
            const Boxes& drv_b = drive_a ? A.box() : B->box();
            const Grid& tgt_g = drive_a ? B->grid : A.grid;
            std::vector<WideTileTask> tasks;
            append_wide_tasks(drv_b, h_widx, tgt_g, tasks);
            if (!tasks.empty()) {
                DevBuf<WideTileTask> d_tk;
                if (!d_tk.upload(tasks.data(), tasks.size(), st)) return false;
                k_topo_simple_wide<<<(int)((tasks.size() + bs - 1) / bs), bs, 0, st>>>(
                    va.v, vb.v, drive_a, need_in, d_tk.ptr, (uint32_t)tasks.size(), d_flags.ptr, d_cov.ptr);
            }
        }
    }

    DevBuf<uint8_t> d_sel;
    if (!d_sel.alloc(np)) return false;
    k_eval_simple_sel<<<(int)((np + bs - 1) / bs), bs, 0, st>>>(
        np, op, need_in, d_flags.ptr, d_cov.ptr, d_area_a.ptr, d_sel.ptr);
    return gpu_pick_polygons(A, va.v, d_sel.ptr, npoly, out, st);
}

bool gpu_dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d, Result& out) {
    const size_t nwork = A.box().size() + (B ? B->box().size() : 0);
    if (!gpu_flat_enabled(nwork)) return false;
    if (d <= 0 || A.box().empty()) return true;
    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    const int bs = 256;

    if (op == D_WIDTH) {
        const uint32_t nb = (uint32_t)A.box().size(), np = (uint32_t)A.npoly();
        ScopedLayerView va;
        if (!va.init(A, false, st)) return false;
        // Fast path: all single-box polygons
        if (A.off.empty()) {
            DevBuf<uint8_t> d_fl; DevBuf<B32> d_sel; DevBuf<uint32_t> d_ns;
            if (!d_fl.alloc(nb) || !d_sel.alloc(nb) || !d_ns.alloc(1)) return false;
            k_width_single_flag<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v.box, nb, d, d_fl.ptr);
            size_t sb = 0;
            if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, va.v.box, d_fl.ptr, d_sel.ptr, d_ns.ptr, nb, st), "cub")) return false;
            DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
            if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, va.v.box, d_fl.ptr, d_sel.ptr, d_ns.ptr, nb, st), "cub")) return false;
            uint32_t ns = 0;
            if (!cuda_ok(cudaMemcpyAsync(&ns, d_ns.ptr, 4, cudaMemcpyDeviceToHost, st), "dw_ns")) return false;
            if (!cuda_ok(cudaStreamSynchronize(st), "dw_s")) return false;
            Boxes h; h.resize(ns);
            if (ns > 0 && !fast_d2h(h.data(), d_sel.ptr, (size_t)ns * sizeof(B32), st)) return false;
            return gpu_runs_union(std::move(h), Boxes{}, out, st);
        }
        DevBuf<uint8_t> d_hfl;
        DevBuf<uint32_t> d_mcnt, d_nh;
        if (!d_hfl.alloc(nb) || !d_mcnt.alloc(np + 1) || !d_mcnt.zero(st) || !d_nh.alloc(1)) return false;
        k_width_prep<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d, d_hfl.ptr, d_mcnt.ptr);

        DevBuf<B32> d_hsel;
        if (!d_hsel.alloc(nb)) return false;
        size_t sb = 0;
        if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, va.v.box, d_hfl.ptr, d_hsel.ptr, d_nh.ptr, nb, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, va.v.box, d_hfl.ptr, d_hsel.ptr, d_nh.ptr, nb, st), "cub")) return false;

        size_t ssb = 0;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, ssb, d_mcnt.ptr, d_mcnt.ptr, np + 1, st), "cub")) return false;
        if (!d_tmp.alloc(std::max<size_t>(ssb, 64))) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, ssb, d_mcnt.ptr, d_mcnt.ptr, np + 1, st), "cub")) return false;

        uint32_t nh = 0, nm_in = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nh, d_nh.ptr, 4, cudaMemcpyDeviceToHost, st), "dw_nh")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&nm_in, d_mcnt.ptr + np, 4, cudaMemcpyDeviceToHost, st), "dw_nm")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "dw_s1")) return false;

        Boxes h_boxes, v_boxes;
        if (nh > 0) {
            h_boxes.resize(nh);
            if (!fast_d2h(h_boxes.data(), d_hsel.ptr, (size_t)nh * sizeof(B32), st)) return false;
        }
        d_hsel.reset(); d_hfl.reset();

        if (nm_in > 0) {
            DevBuf<uint32_t> d_mcur; DevBuf<B32> d_tbox;
            if (!d_mcur.alloc(np + 1) || !d_tbox.alloc(nm_in)) return false;
            if (!cuda_ok(cudaMemcpyAsync(d_mcur.ptr, d_mcnt.ptr, (np + 1) * 4, cudaMemcpyDeviceToDevice, st), "copy")) return false;
            k_width_scatter_trans<<<(int)((nb + bs - 1) / bs), bs, 0, st>>>(va.v, d_mcur.ptr, d_tbox.ptr);
            d_mcur.reset();
            DevBuf<B32> d_ym; DevBuf<uint32_t> d_yoff; uint32_t nym = 0;
            if (!gpu_merge_polygons_bucketed(d_tbox.ptr, d_mcnt.ptr, np, d_ym, d_yoff, nym, st)) return false;
            d_tbox.reset(); d_mcnt.reset(); d_yoff.reset();
            if (nym > 0) {
                DevBuf<uint8_t> d_vfl; DevBuf<B32> d_vsel, d_vout; DevBuf<uint32_t> d_nv;
                if (!d_vfl.alloc(nym) || !d_vsel.alloc(nym) || !d_nv.alloc(1)) return false;
                k_width_h_flag<<<(int)((nym + bs - 1) / bs), bs, 0, st>>>(d_ym.ptr, nym, d, d_vfl.ptr);
                size_t vsb = 0;
                if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, vsb, d_ym.ptr, d_vfl.ptr, d_vsel.ptr, d_nv.ptr, nym, st), "cub")) return false;
                if (!d_tmp.alloc(std::max<size_t>(vsb, 64))) return false;
                if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, vsb, d_ym.ptr, d_vfl.ptr, d_vsel.ptr, d_nv.ptr, nym, st), "cub")) return false;
                uint32_t nv = 0;
                if (!cuda_ok(cudaMemcpyAsync(&nv, d_nv.ptr, 4, cudaMemcpyDeviceToHost, st), "dw_nv")) return false;
                if (!cuda_ok(cudaStreamSynchronize(st), "dw_vs")) return false;
                if (nv > 0) {
                    if (!d_vout.alloc(nv)) return false;
                    k_untranspose_b32<<<(int)((nv + bs - 1) / bs), bs, 0, st>>>(d_vsel.ptr, nv, d_vout.ptr);
                    v_boxes.resize(nv);
                    if (!fast_d2h(v_boxes.data(), d_vout.ptr, (size_t)nv * sizeof(B32), st)) return false;
                }
            }
        }
        return gpu_runs_union(std::move(h_boxes), std::move(v_boxes), out, st);
    }

    if (op == D_SPACE) {
        const uint32_t nb = (uint32_t)A.box().size();
        ScopedLayerView va;
        if (!va.init(A, true, st)) return false;
        DevBuf<uint32_t> d_hcnt, d_vcnt, d_oidx, d_ocnt;
        DevBuf<uint8_t> d_ofl;
        if (!d_hcnt.alloc(nb + 1) || !d_hcnt.zero(st) ||
            !d_vcnt.alloc(nb + 1) || !d_vcnt.zero(st) || !d_ofl.alloc(nb))
            return false;
        const int gs = (int)((nb + bs - 1) / bs);
        k_dim_space<false><<<gs, bs, 0, st>>>(va.v, d, d_hcnt.ptr, d_vcnt.ptr, d_ofl.ptr, nullptr, nullptr);
        size_t sb = 0;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_hcnt.ptr, d_hcnt.ptr, nb + 1, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_hcnt.ptr, d_hcnt.ptr, nb + 1, st), "cub")) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_vcnt.ptr, d_vcnt.ptr, nb + 1, st), "cub")) return false;
        if (!d_oidx.alloc(nb) || !d_ocnt.alloc(1) || !d_ocnt.zero(st)) return false;
        k_flag_indices<<<gs, bs, 0, st>>>(d_ofl.ptr, nb, d_oidx.ptr, d_ocnt.ptr);

        uint32_t nh = 0, nv = 0, no = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nh, d_hcnt.ptr + nb, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&nv, d_vcnt.ptr + nb, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&no, d_ocnt.ptr, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "ds_s1")) return false;

        DevBuf<B32> d_hout, d_vout;
        if (nh > 0 && !d_hout.alloc(nh)) return false;
        if (nv > 0 && !d_vout.alloc(nv)) return false;
        if (nh > 0 || nv > 0) {
            k_dim_space<true><<<gs, bs, 0, st>>>(va.v, d, d_hcnt.ptr, d_vcnt.ptr, d_ofl.ptr, d_hout.ptr, d_vout.ptr);
        }
        std::vector<B32> oh_extra, ov_extra;
        if (no > 0) {
            std::vector<uint32_t> h_oi(no);
            if (!fast_d2h(h_oi.data(), d_oidx.ptr, (size_t)no * 4, st)) return false;
            std::vector<std::vector<B32>> ph(no), pv(no);
            detail::par_for(no, true, 1, [&](size_t k) { host_space_one(A.box()[h_oi[k]], A, d, ph[k], pv[k]); });
            for (const auto& x : ph) oh_extra.insert(oh_extra.end(), x.begin(), x.end());
            for (const auto& x : pv) ov_extra.insert(ov_extra.end(), x.begin(), x.end());
        }
        Boxes h_boxes, v_boxes;
        h_boxes.resize((size_t)nh + oh_extra.size());
        v_boxes.resize((size_t)nv + ov_extra.size());
        if (nh > 0 && !fast_d2h(h_boxes.data(), d_hout.ptr, (size_t)nh * sizeof(B32), st)) return false;
        if (nv > 0 && !fast_d2h(v_boxes.data(), d_vout.ptr, (size_t)nv * sizeof(B32), st)) return false;
        if (!oh_extra.empty()) std::memcpy(h_boxes.data() + nh, oh_extra.data(), oh_extra.size() * sizeof(B32));
        if (!ov_extra.empty()) std::memcpy(v_boxes.data() + nv, ov_extra.data(), ov_extra.size() * sizeof(B32));
        return gpu_runs_union(std::move(h_boxes), std::move(v_boxes), out, st);
    }

    if (op == D_ENCL) {
        if (!B || B->box().empty()) return true;
        const uint32_t nb = (uint32_t)B->box().size();
        ScopedLayerView va, vb;
        if (!va.init(A, true, st) || !vb.init(*B, true, st)) return false;
        DevBuf<uint32_t> d_hcnt, d_vcnt, d_oidx, d_ocnt;
        DevBuf<uint8_t> d_ofl;
        if (!d_hcnt.alloc(nb + 1) || !d_hcnt.zero(st) ||
            !d_vcnt.alloc(nb + 1) || !d_vcnt.zero(st) || !d_ofl.alloc(nb))
            return false;
        const int gs = (int)((nb + bs - 1) / bs);
        k_dim_encl<false><<<gs, bs, 0, st>>>(va.v, vb.v, d, d_hcnt.ptr, d_vcnt.ptr, d_ofl.ptr, nullptr, nullptr);
        size_t sb = 0;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_hcnt.ptr, d_hcnt.ptr, nb + 1, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_hcnt.ptr, d_hcnt.ptr, nb + 1, st), "cub")) return false;
        if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_vcnt.ptr, d_vcnt.ptr, nb + 1, st), "cub")) return false;
        if (!d_oidx.alloc(nb) || !d_ocnt.alloc(1) || !d_ocnt.zero(st)) return false;
        k_flag_indices<<<gs, bs, 0, st>>>(d_ofl.ptr, nb, d_oidx.ptr, d_ocnt.ptr);

        uint32_t nh = 0, nv = 0, no = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nh, d_hcnt.ptr + nb, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&nv, d_vcnt.ptr + nb, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaMemcpyAsync(&no, d_ocnt.ptr, 4, cudaMemcpyDeviceToHost, st), "copy")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "de_s1")) return false;

        DevBuf<B32> d_hout, d_vout;
        if (nh > 0 && !d_hout.alloc(nh)) return false;
        if (nv > 0 && !d_vout.alloc(nv)) return false;
        if (nh > 0 || nv > 0) {
            k_dim_encl<true><<<gs, bs, 0, st>>>(va.v, vb.v, d, d_hcnt.ptr, d_vcnt.ptr, d_ofl.ptr, d_hout.ptr, d_vout.ptr);
        }
        std::vector<B32> oh_extra, ov_extra;
        if (no > 0) {
            std::vector<uint32_t> h_oi(no);
            if (!fast_d2h(h_oi.data(), d_oidx.ptr, (size_t)no * 4, st)) return false;
            std::vector<std::vector<B32>> ph(no), pv(no);
            detail::par_for(no, true, 1, [&](size_t k) { host_encl_one(B->box()[h_oi[k]], A, *B, d, ph[k], pv[k]); });
            for (const auto& x : ph) oh_extra.insert(oh_extra.end(), x.begin(), x.end());
            for (const auto& x : pv) ov_extra.insert(ov_extra.end(), x.begin(), x.end());
        }
        Boxes h_boxes, v_boxes;
        h_boxes.resize((size_t)nh + oh_extra.size());
        v_boxes.resize((size_t)nv + ov_extra.size());
        if (nh > 0 && !fast_d2h(h_boxes.data(), d_hout.ptr, (size_t)nh * sizeof(B32), st)) return false;
        if (nv > 0 && !fast_d2h(v_boxes.data(), d_vout.ptr, (size_t)nv * sizeof(B32), st)) return false;
        if (!oh_extra.empty()) std::memcpy(h_boxes.data() + nh, oh_extra.data(), oh_extra.size() * sizeof(B32));
        if (!ov_extra.empty()) std::memcpy(v_boxes.data() + nv, ov_extra.data(), ov_extra.size() * sizeof(B32));
        return gpu_runs_union(std::move(h_boxes), std::move(v_boxes), out, st);
    }
    return false;
}

bool gpu_box_select(const B32* A, size_t na, const B32* B, size_t nb, int op, Result& out, const CrowdedEdges& edges_of) {
    if (op < 101 || op > 132 || nb >= UINT32_MAX || na >= UINT32_MAX) return false;
    if (!gpu_flat_enabled(na + nb)) return false;
    if (na == 0) return true;
    std::unique_lock<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    const int base = op - (op - 101) % 2;
    const bool neg = (op != base);
    const bool edges = (base >= BS_kInsideEdge && base <= BS_kCoincOut);

    std::shared_ptr<BsGpuGrid> bg;
    GpuGridView gv{};
    const B32* d_b = nullptr;
    if (nb > 0) {
        bg = BsGridCache::instance().get_or_build(B, nb, st);
        if (!bg) return false;
        gv = bg->grid_view();
        d_b = static_cast<const B32*>(bg->d_b.ptr);
    }
    DevBuf<B32> d_a_tmp;
    const B32* d_a = A;
    if (!caps().pageable_access) {
        if (!d_a_tmp.upload(A, na, st)) return false;
        d_a = d_a_tmp.ptr;
    }

    const int bs = 256;
    const int gs = (int)((na + bs - 1) / bs);
    if (!edges) {
        DevBuf<uint8_t> d_keep;
        DevBuf<B32> d_out;
        DevBuf<uint32_t> d_nout;
        if (!d_keep.alloc(na) || !d_out.alloc(na) || !d_nout.alloc(1)) return false;
        k_box_select_boxes<<<gs, bs, 0, st>>>(d_a, (uint32_t)na, d_b, gv, base, neg, d_keep.ptr);
        size_t sb = 0;
        if (!cuda_ok(cub::DeviceSelect::Flagged(nullptr, sb, d_a, d_keep.ptr, d_out.ptr, d_nout.ptr, na, st), "cub")) return false;
        DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
        if (!cuda_ok(cub::DeviceSelect::Flagged(d_tmp.ptr, sb, d_a, d_keep.ptr, d_out.ptr, d_nout.ptr, na, st), "cub")) return false;
        uint32_t nout = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nout, d_nout.ptr, 4, cudaMemcpyDeviceToHost, st), "bs_no")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "bs_s")) return false;
        if (nout > 0) {
            Boxes ho; ho.resize(nout);
            if (!fast_d2h(ho.data(), d_out.ptr, (size_t)nout * sizeof(B32), st)) return false;
            out.add(std::move(ho));
        }
        return true;
    }

    // Edge box selectors: preserve exact A order; boxes over 64 cells or 48 hits are answered on the CPU
    DevBuf<uint8_t> d_mask, d_ofl;
    DevBuf<uint32_t> d_ecnt, d_ocnt, d_oidx;
    if (!d_mask.alloc(na) || !d_ofl.alloc(na) || !d_ecnt.alloc(na + 1) || !d_ecnt.zero(st) ||
        !d_oidx.alloc(na) || !d_ocnt.alloc(1) || !d_ocnt.zero(st))
        return false;
    k_box_select_edges_mask<<<gs, bs, 0, st>>>(d_a, (uint32_t)na, d_b, gv, base, neg,
                                               d_mask.ptr, d_ecnt.ptr, d_ofl.ptr);
    k_flag_indices<<<gs, bs, 0, st>>>(d_ofl.ptr, (uint32_t)na, d_oidx.ptr, d_ocnt.ptr);
    uint32_t h_ovf = 0;
    if (!cuda_ok(cudaMemcpyAsync(&h_ovf, d_ocnt.ptr, 4, cudaMemcpyDeviceToHost, st), "bse_ov")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "bse_s")) return false;
    if (h_ovf > 0) {
        std::vector<uint32_t> idx(h_ovf); std::vector<uint8_t> m(h_ovf);
        if (!cuda_ok(cudaMemcpyAsync(idx.data(), d_oidx.ptr, h_ovf * sizeof(uint32_t), cudaMemcpyDeviceToHost, st), "bse_oi")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "bse_ois")) return false;
        lk.unlock();                 // the CPU side may build its grid here on the GPU
        edges_of(idx.data(), h_ovf, m.data());
        lk.lock();
        DevBuf<uint8_t> d_m;
        if (!d_m.upload(m.data(), h_ovf, st)) return false;
        k_box_select_edges_put<<<(int)((h_ovf + bs - 1) / bs), bs, 0, st>>>(d_oidx.ptr, d_m.ptr, h_ovf, d_mask.ptr, d_ecnt.ptr);
        if (!cuda_ok(cudaStreamSynchronize(st), "bse_put")) return false;   // m is read until here
    }

    size_t sb = 0;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(nullptr, sb, d_ecnt.ptr, d_ecnt.ptr, na + 1, st), "cub")) return false;
    DevBuf<uint8_t> d_tmp; if (!d_tmp.alloc(std::max<size_t>(sb, 64))) return false;
    if (!cuda_ok(cub::DeviceScan::ExclusiveSum(d_tmp.ptr, sb, d_ecnt.ptr, d_ecnt.ptr, na + 1, st), "cub")) return false;
    uint32_t nout = 0;
    if (!cuda_ok(cudaMemcpyAsync(&nout, d_ecnt.ptr + na, 4, cudaMemcpyDeviceToHost, st), "bse_no")) return false;
    if (!cuda_ok(cudaStreamSynchronize(st), "bse_s2")) return false;
    if (nout > 0) {
        DevBuf<B32> d_out;
        if (!d_out.alloc(nout)) return false;
        k_box_select_edges_emit<<<gs, bs, 0, st>>>(d_a, (uint32_t)na, d_mask.ptr, d_ecnt.ptr, d_out.ptr);
        Boxes ho; ho.resize(nout);
        if (!fast_d2h(ho.data(), d_out.ptr, (size_t)nout * sizeof(B32), st)) return false;
        out.add(std::move(ho));
    }
    return true;
}

bool gpu_flat_density(const Box* canon_boxes, size_t n, const Box& chip_bb,
                      int64_t step_dbu, int64_t win_dbu, double min_d, double max_d,
                      size_t max_viol_boxes, DensityResult& R) {
    if (!gpu_flat_enabled(n)) return false;
    if (step_dbu <= 0 || win_dbu <= 0 || chip_bb.x1 >= chip_bb.x2 || chip_bb.y1 >= chip_bb.y2) return false;
    const auto t0 = std::chrono::steady_clock::now();
    R = DensityResult{};
    R.origin_x = chip_bb.x1; R.origin_y = chip_bb.y1;
    R.step = step_dbu; R.window = win_dbu;
    R.nx = (chip_bb.x2 - chip_bb.x1 + step_dbu - 1) / step_dbu;
    R.ny = (chip_bb.y2 - chip_bb.y1 + step_dbu - 1) / step_dbu;
    if (R.nx <= 0 || R.ny <= 0 || R.nx * R.ny > 100000000LL) return false;

    std::lock_guard<std::mutex> lk(gpu_exec_mu());
    cudaGetLastError();              // not from this operation (cuda_ok reports what is pending)
    cudaStream_t st = stream();
    const size_t ntiles = (size_t)(R.nx * R.ny);
    DevBuf<unsigned long long> d_grid;
    DevBuf<uint32_t> d_widx, d_wcnt;
    if (!d_grid.alloc(ntiles) || !d_grid.zero(st) ||
        !d_widx.alloc(std::max<size_t>(n, 1)) || !d_wcnt.alloc(1) || !d_wcnt.zero(st))
        return false;

    DevBuf<Box> d_b_tmp;
    const Box* d_b = canon_boxes;
    if (!caps().pageable_access && n > 0) {
        if (!d_b_tmp.upload(canon_boxes, n, st)) return false;
        d_b = d_b_tmp.ptr;
    }
    const int bs = 256;
    if (n > 0) {
        k_density_accum<<<(int)((n + bs - 1) / bs), bs, 0, st>>>(
            d_b, n, R.origin_x, R.origin_y, step_dbu, R.nx, R.ny, d_grid.ptr, d_widx.ptr, d_wcnt.ptr);
        uint32_t nw = 0;
        if (!cuda_ok(cudaMemcpyAsync(&nw, d_wcnt.ptr, 4, cudaMemcpyDeviceToHost, st), "fd_nw")) return false;
        if (!cuda_ok(cudaStreamSynchronize(st), "fd_nws")) return false;
        if (nw > 0) {
            k_density_accum_wide<<<nw, 256, 0, st>>>(
                d_b, d_widx.ptr, nw, R.origin_x, R.origin_y, step_dbu, R.nx, R.ny, d_grid.ptr);
        }
    }
    std::vector<int64_t> grid(ntiles);
    if (!fast_d2h(grid.data(), d_grid.ptr, ntiles * sizeof(int64_t), st)) return false;

    R.clipped_boxes = (uint64_t)n;
    const int64_t nx = R.nx, ny = R.ny, ox = R.origin_x, oy = R.origin_y;
    const int64_t wcells = std::max<int64_t>(1, win_dbu / step_dbu);
    std::vector<int64_t> pre((size_t)((ny + 1) * (nx + 1)), 0);
    int64_t total_area = 0;
    for (int64_t gy = 0; gy < ny; ++gy) {
        int64_t row_s = 0;
        for (int64_t gx = 0; gx < nx; ++gx) {
            const int64_t a = grid[(size_t)(gy * nx + gx)];
            row_s += a; total_area += a;
            pre[(size_t)((gy + 1) * (nx + 1) + (gx + 1))] = pre[(size_t)(gy * (nx + 1) + (gx + 1))] + row_s;
        }
    }
    const double chip_area = (double)(chip_bb.x2 - chip_bb.x1) * (double)(chip_bb.y2 - chip_bb.y1);
    R.global_density = chip_area > 0.0 ? (double)total_area / chip_area : 0.0;
    R.min_density = 1.0; R.max_density = 0.0;
    const int64_t wy_end = std::max<int64_t>(1, ny - wcells + 1);
    const int64_t wx_end = std::max<int64_t>(1, nx - wcells + 1);
    for (int64_t gy = 0; gy < wy_end; ++gy) {
        const int64_t gy2 = std::min(ny, gy + wcells);
        const int64_t ylo = oy + gy * step_dbu;
        const int64_t yhi = std::min(chip_bb.y2, oy + gy2 * step_dbu);
        for (int64_t gx = 0; gx < wx_end; ++gx) {
            const int64_t gx2 = std::min(nx, gx + wcells);
            const int64_t xlo = ox + gx * step_dbu;
            const int64_t xhi = std::min(chip_bb.x2, ox + gx2 * step_dbu);
            const double w_area = (double)(xhi - xlo) * (double)(yhi - ylo);
            if (w_area <= 0.0) continue;
            const int64_t a = pre[(size_t)(gy2 * (nx + 1) + gx2)]
                            - pre[(size_t)(gy  * (nx + 1) + gx2)]
                            - pre[(size_t)(gy2 * (nx + 1) + gx)]
                            + pre[(size_t)(gy  * (nx + 1) + gx)];
            const double d = (double)a / w_area;
            if (d < R.min_density) R.min_density = d;
            if (d > R.max_density) R.max_density = d;
            ++R.total_windows;
            if (d < min_d - 1e-12) {
                ++R.low_violations;
                if (R.viol_boxes.size() < max_viol_boxes) R.viol_boxes.push_back(Box{ xlo, ylo, xhi, yhi });
            } else if (d > max_d + 1e-12) {
                ++R.high_violations;
                if (R.viol_boxes.size() < max_viol_boxes) R.viol_boxes.push_back(Box{ xlo, ylo, xhi, yhi });
            }
        }
    }
    if (R.total_windows == 0) R.min_density = 0.0;
    R.t_eval = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return true;
}

}  // namespace flat
}  // namespace hb
