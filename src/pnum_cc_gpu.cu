// File    : pnum_cc_gpu.cu
// Memory  : stream-ordered pool allocation (gpuMallocAsync) so repeated calls do not pay
//           cudaMalloc/cudaFree each time (the OpenMP runtime pools device memory too).
// Purpose : Native (CUDA / HIP single-source) connected-component labelling for PNum.
//           Same algorithm as the Fortran OpenMP version in pnum_cc.f90 so the two can be
//           compared as languages, not as algorithms:
//             hook   : for every edge (u,v) with roots ru != rv, atomicMin(parent[max], min)
//                      (finds use path halving via atomicMin)
//             jump   : full pointer jumping parent[i] = root(i)
//             repeat until no edge spans two roots
//             relabel: roots (= minimum index of each component) numbered 1..R in index order
//           Result matches UnionFind%fullreduce exactly: arr(i) = 0 for indices that appear in
//           no edge, otherwise the 1-based rank of the component's minimum index.
#include "gpu_portable.h"

extern "C" int pnum_cc_native(int64_t n, int64_t ne, const int64_t* edges, int64_t* arr,
                              int64_t* iters_out);

#if !defined(USE_GPU)
extern "C" int pnum_cc_native(int64_t, int64_t, const int64_t*, int64_t*, int64_t*) {
    return GPU_NATIVE_UNAVAILABLE;
}
#else

typedef unsigned long long ull;

__global__ void k_init(int64_t n, ull* parent, uint8_t* touched) {
    for (int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; i < n;
         i += (int64_t)gridDim.x * blockDim.x) {
        parent[i] = (ull)i;
        touched[i] = 0;
    }
}

// edges are Fortran edges(2,ne), 1-based: edges[2e] = u, edges[2e+1] = v
__global__ void k_mark(int64_t ne, const int64_t* __restrict__ edges, uint8_t* touched) {
    for (int64_t e = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; e < ne;
         e += (int64_t)gridDim.x * blockDim.x) {
        touched[edges[2 * e] - 1] = 1;
        touched[edges[2 * e + 1] - 1] = 1;
    }
}

__device__ __forceinline__ ull find_root(const ull* parent, ull x) {
    ull p = parent[x];
    while (p != x) { x = p; p = parent[x]; }
    return x;
}

// find with path halving (atomicMin keeps parent[] monotone, as in the Fortran version)
__device__ __forceinline__ ull find_halve(ull* parent, ull x) {
    ull p = parent[x];
    while (p != x) {
        ull gp = parent[p];
        if (gp != p) atomicMin(&parent[x], gp);
        x = gp; p = parent[x];
    }
    return x;
}

__global__ void k_hook(int64_t ne, const int64_t* __restrict__ edges, ull* parent, int* changed) {
    int local = 0;
    for (int64_t e = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; e < ne;
         e += (int64_t)gridDim.x * blockDim.x) {
        ull ru = find_halve(parent, (ull)(edges[2 * e] - 1));
        ull rv = find_halve(parent, (ull)(edges[2 * e + 1] - 1));
        if (ru != rv) {
            ull hi = ru > rv ? ru : rv, lo = ru > rv ? rv : ru;
            atomicMin(&parent[hi], lo);
            local = 1;
        }
    }
    if (local) *changed = 1;
}

__global__ void k_jump(int64_t n, ull* parent) {
    for (int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; i < n;
         i += (int64_t)gridDim.x * blockDim.x)
        parent[i] = find_root(parent, (ull)i);
}

__global__ void k_flag(int64_t n, const ull* parent, const uint8_t* touched, int64_t* flag) {
    for (int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; i < n;
         i += (int64_t)gridDim.x * blockDim.x)
        flag[i] = (touched[i] && parent[i] == (ull)i) ? 1 : 0;
}

__global__ void k_label(int64_t n, const ull* parent, const uint8_t* touched,
                        const int64_t* rank, int64_t* out) {
    for (int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; i < n;
         i += (int64_t)gridDim.x * blockDim.x)
        out[i] = touched[i] ? rank[parent[i]] + 1 : 0;
}

extern "C" int pnum_cc_native(int64_t n, int64_t ne, const int64_t* edges, int64_t* arr,
                              int64_t* iters_out) {
    int rc = 0;
    ull* d_parent = nullptr; uint8_t* d_touched = nullptr; int64_t* d_edges = nullptr;
    int64_t* d_flag = nullptr; int64_t* d_rank = nullptr; int* d_changed = nullptr;
    int h_changed = 1; int64_t iters = 0;
    const int TPB = 256;
    int64_t gn = (n + TPB - 1) / TPB, ge = (ne + TPB - 1) / TPB;
    int bn = (int)(gn < 65535 * 16 ? (gn > 0 ? gn : 1) : 65535 * 16);
    int be = (int)(ge < 65535 * 16 ? (ge > 0 ? ge : 1) : 65535 * 16);
    *iters_out = 0;
    if (n <= 0) return 0;
    GPU_CHECK(gpuMallocAsync((void**)&d_parent, n * sizeof(ull), 0));
    GPU_CHECK(gpuMallocAsync((void**)&d_touched, n, 0));
    GPU_CHECK(gpuMallocAsync((void**)&d_flag, n * sizeof(int64_t), 0));
    GPU_CHECK(gpuMallocAsync((void**)&d_rank, n * sizeof(int64_t), 0));
    GPU_CHECK(gpuMallocAsync((void**)&d_changed, sizeof(int), 0));
    if (ne > 0) {
        GPU_CHECK(gpuMallocAsync((void**)&d_edges, 2 * ne * sizeof(int64_t), 0));
        GPU_CHECK(gpuMemcpy(d_edges, edges, 2 * ne * sizeof(int64_t), gpuMemcpyHostToDevice));
    }
    k_init<<<bn, TPB>>>(n, d_parent, d_touched);
    if (ne > 0) k_mark<<<be, TPB>>>(ne, d_edges, d_touched);
    while (ne > 0 && h_changed) {
        GPU_CHECK(gpuMemset(d_changed, 0, sizeof(int)));
        k_hook<<<be, TPB>>>(ne, d_edges, d_parent, d_changed);
        k_jump<<<bn, TPB>>>(n, d_parent);
        GPU_CHECK(gpuMemcpy(&h_changed, d_changed, sizeof(int), gpuMemcpyDeviceToHost));
        ++iters;
    }
    k_flag<<<bn, TPB>>>(n, d_parent, d_touched, d_flag);
    thrust::exclusive_scan(thrust::device, d_flag, d_flag + n, d_rank);
    k_label<<<bn, TPB>>>(n, d_parent, d_touched, d_rank, d_flag);   // reuse d_flag as output
    GPU_CHECK(gpuGetLastError());
    GPU_CHECK(gpuMemcpy(arr, d_flag, n * sizeof(int64_t), gpuMemcpyDeviceToHost));
    *iters_out = iters;
fail:
    if (d_parent) gpuFreeAsync(d_parent, 0);
    if (d_touched) gpuFreeAsync(d_touched, 0);
    if (d_flag) gpuFreeAsync(d_flag, 0);
    if (d_rank) gpuFreeAsync(d_rank, 0);
    if (d_changed) gpuFreeAsync(d_changed, 0);
    if (d_edges) gpuFreeAsync(d_edges, 0);
    return rc;
}
#endif
