// File    : box_not_gpu.cu
// Memory  : plain gpuMalloc. gpuMallocAsync (default pool) made this kernel 2-20x slower on GB10
//           (0.34-4.8 s vs 0.2-0.3 s for 11M boxes; measured 2026-11-30), unlike pnum_cc_gpu.cu.
// Purpose : Native (CUDA / HIP single-source) box NOT kernel: A \ B for every box of A against
//           B's flat R-tree.  A line-by-line port of NotKernelPass / ComputeNOTGPU in
//           interaction.f90 (thread per A box, K_GPU_NOT_FRAGS = 32 double-buffered
//           fragments, K_GPU_DFS_STACK = 160, same traversal order), so output boxes and the
//           overflow (CPU fallback) set are bit-identical to the Fortran OpenMP-target kernel.
//           Two-phase handle API so Fortran owns the output allocation:
//             h = box_not_native_count(...)  -> total fragment count, number of fallbacks
//             box_not_native_fill(h, out, fallback_flags)  -> writes and frees h
#include "gpu_portable.h"
#include <cstdlib>

struct FBox { int32_t x1, y1, x2, y2; };
// Fortran type(RTreeNode): Box mbr (16 B), int64 ChildStart, int32 NumChildren, logical IsLeaf
struct FNode { FBox mbr; int64_t child_start; int32_t num_children; int32_t is_leaf; };
static_assert(sizeof(FNode) == 32, "RTreeNode layout");

extern "C" void* box_not_native_count(const FNode* nodes, int64_t nnodes, const FBox* boxesB,
                                      int64_t nB, int64_t root, const FBox* boxesA, int64_t nA,
                                      int64_t* out_count, int64_t* n_fallback, int* status);
extern "C" int box_not_native_fill(void* h, FBox* out, int8_t* flags);

#if !defined(USE_GPU)
extern "C" void* box_not_native_count(const FNode*, int64_t, const FBox*, int64_t, int64_t,
                                      const FBox*, int64_t, int64_t* c, int64_t* f, int* status) {
    *c = 0; *f = 0; *status = GPU_NATIVE_UNAVAILABLE; return nullptr;
}
extern "C" int box_not_native_fill(void*, FBox*, int8_t*) { return GPU_NATIVE_UNAVAILABLE; }
#else

#define NFRAG 32
#define NSTACK 160

struct Ctx {
    FNode* nodes; FBox* bB; FBox* bA; int64_t* counts; int64_t* offsets; int8_t* flags;
    int64_t nnodes, nB, nA, root, total;
    bool zerocopy;
};

template <int MODE>
__global__ void k_not(const FNode* __restrict__ nodes, const FBox* __restrict__ bB, int64_t nB,
                      int64_t root, const FBox* __restrict__ bA, int64_t nA,
                      int64_t* counts, const int64_t* __restrict__ offsets, int8_t* flags,
                      FBox* out, int64_t outcap) {
    for (int64_t i = blockIdx.x * (int64_t)blockDim.x + threadIdx.x; i < nA;
         i += (int64_t)gridDim.x * blockDim.x) {
        if (MODE == 2 && (flags[i] != 0 || counts[i] == 0)) continue;
        FBox q = bA[i];
        int32_t fx1[NFRAG][2], fy1[NFRAG][2], fx2[NFRAG][2], fy2[NFRAG][2];
        int32_t stack[NSTACK];
        bool ovf = false;
        int nf = 1, sb = 0;
        fx1[0][0] = q.x1; fy1[0][0] = q.y1; fx2[0][0] = q.x2; fy2[0][0] = q.y2;
        FBox m = nodes[root - 1].mbr;
        if (!(q.x1 >= m.x2 || q.x2 <= m.x1 || q.y1 >= m.y2 || q.y2 <= m.y1)) {
            int32_t rx1 = q.x1, ry1 = q.y1, rx2 = q.x2, ry2 = q.y2;
            int sp = 1; stack[0] = (int32_t)root;
            bool done = false;
            while (sp > 0 && !done) {
                int64_t cn = stack[--sp];
                const FNode nd = nodes[cn - 1];
                if (nd.is_leaf) {
                    int64_t cend = nd.child_start + nd.num_children - 1;
                    if (cend > nB) cend = nB;
                    for (int64_t j = nd.child_start; j <= cend; ++j) {
                        FBox t = bB[j - 1];
                        if (rx1 < t.x2 && rx2 > t.x1 && ry1 < t.y2 && ry2 > t.y1) {
                            int db = 1 - sb, nn = 0;
                            for (int k = 0; k < nf; ++k) {
                                int32_t a1 = fx1[k][sb], b1 = fy1[k][sb], a2 = fx2[k][sb], b2 = fy2[k][sb];
                                if (a1 >= t.x2 || a2 <= t.x1 || b1 >= t.y2 || b2 <= t.y1) {
                                    if (nn >= NFRAG) { ovf = true; break; }
                                    fx1[nn][db] = a1; fy1[nn][db] = b1; fx2[nn][db] = a2; fy2[nn][db] = b2; ++nn;
                                } else {
                                    if (nn + 4 > NFRAG) { ovf = true; break; }
                                    int32_t ix1 = max(a1, t.x1), iy1 = max(b1, t.y1);
                                    int32_t ix2 = min(a2, t.x2), iy2 = min(b2, t.y2);
                                    if (a1 < ix1) { fx1[nn][db] = a1;  fy1[nn][db] = b1;  fx2[nn][db] = ix1; fy2[nn][db] = b2;  ++nn; }
                                    if (a2 > ix2) { fx1[nn][db] = ix2; fy1[nn][db] = b1;  fx2[nn][db] = a2;  fy2[nn][db] = b2;  ++nn; }
                                    if (b1 < iy1) { fx1[nn][db] = ix1; fy1[nn][db] = b1;  fx2[nn][db] = ix2; fy2[nn][db] = iy1; ++nn; }
                                    if (b2 > iy2) { fx1[nn][db] = ix1; fy1[nn][db] = iy2; fx2[nn][db] = ix2; fy2[nn][db] = b2;  ++nn; }
                                }
                            }
                            if (ovf) { done = true; break; }
                            nf = nn; sb = db;
                            if (nf == 0) { done = true; break; }
                            rx1 = fx1[0][sb]; ry1 = fy1[0][sb]; rx2 = fx2[0][sb]; ry2 = fy2[0][sb];
                            for (int k = 1; k < nf; ++k) {
                                rx1 = min(rx1, fx1[k][sb]); ry1 = min(ry1, fy1[k][sb]);
                                rx2 = max(rx2, fx2[k][sb]); ry2 = max(ry2, fy2[k][sb]);
                            }
                        }
                    }
                } else {
                    int64_t cend = nd.child_start + nd.num_children - 1;
                    for (int64_t c = nd.child_start; c <= cend; ++c) {
                        FBox cm = nodes[c - 1].mbr;
                        if (rx1 < cm.x2 && rx2 > cm.x1 && ry1 < cm.y2 && ry2 > cm.y1) {
                            if (sp >= NSTACK) { ovf = true; done = true; break; }
                            stack[sp++] = (int32_t)c;
                        }
                    }
                }
            }
        }
        if (MODE == 1) {
            flags[i] = ovf ? 1 : 0;
            counts[i] = ovf ? 0 : nf;
        } else {
            int64_t w = offsets[i];
            for (int k = 0; k < nf; ++k)
                if (w + k < outcap) out[w + k] = FBox{ fx1[k][sb], fy1[k][sb], fx2[k][sb], fy2[k][sb] };
        }
    }
}

static int grid_for(int64_t n) {
    int64_t g = (n + 127) / 128;
    if (g < 1) g = 1;
    if (g > 65535LL * 64) g = 65535LL * 64;
    return (int)g;
}

static void ctx_free(Ctx* c) {
    if (!c) return;
    if (!c->zerocopy) {
        if (c->nodes) gpuFree(c->nodes);
        if (c->bB) gpuFree(c->bB);
        if (c->bA) gpuFree(c->bA);
    }
    if (c->counts) gpuFree(c->counts);
    if (c->offsets) gpuFree(c->offsets);
    if (c->flags) gpuFree(c->flags);
    free(c);
}

extern "C" void* box_not_native_count(const FNode* nodes, int64_t nnodes, const FBox* boxesB,
                                      int64_t nB, int64_t root, const FBox* boxesA, int64_t nA,
                                      int64_t* out_count, int64_t* n_fallback, int* status) {
    int rc = 0;
    Ctx* c = (Ctx*)calloc(1, sizeof(Ctx));
    *out_count = 0; *n_fallback = 0; *status = 0;
    if (!c) { *status = 2; return nullptr; }
    c->nnodes = nnodes; c->nB = nB; c->nA = nA; c->root = root;
    // BOX_NOT_ZEROCOPY=1: unified-memory APU mode (GB10 ATS / MI300A): the kernel reads the
    // host arrays in place instead of copying them (no gpuMalloc + pageable gpuMemcpy).
    c->zerocopy = getenv("BOX_NOT_ZEROCOPY") && getenv("BOX_NOT_ZEROCOPY")[0] == '1';
    if (c->zerocopy) {
        c->nodes = (FNode*)nodes; c->bB = (FBox*)boxesB; c->bA = (FBox*)boxesA;
    } else {
    GPU_CHECK(gpuMalloc((void**)&c->nodes, nnodes * sizeof(FNode)));
    GPU_CHECK(gpuMalloc((void**)&c->bB, nB * sizeof(FBox)));
    GPU_CHECK(gpuMalloc((void**)&c->bA, nA * sizeof(FBox)));
    }
    GPU_CHECK(gpuMalloc((void**)&c->counts, nA * sizeof(int64_t)));
    GPU_CHECK(gpuMalloc((void**)&c->offsets, nA * sizeof(int64_t)));
    GPU_CHECK(gpuMalloc((void**)&c->flags, nA));
    if (!c->zerocopy) {
    GPU_CHECK(gpuMemcpy(c->nodes, nodes, nnodes * sizeof(FNode), gpuMemcpyHostToDevice));
    GPU_CHECK(gpuMemcpy(c->bB, boxesB, nB * sizeof(FBox), gpuMemcpyHostToDevice));
    GPU_CHECK(gpuMemcpy(c->bA, boxesA, nA * sizeof(FBox), gpuMemcpyHostToDevice));
    }
    k_not<1><<<grid_for(nA), 128>>>(c->nodes, c->bB, nB, root, c->bA, nA, c->counts, nullptr,
                                     c->flags, nullptr, 0);
    GPU_CHECK(gpuGetLastError());
    thrust::exclusive_scan(thrust::device, c->counts, c->counts + nA, c->offsets);
    {
        int64_t last_off = 0, last_cnt = 0;
        GPU_CHECK(gpuMemcpy(&last_off, c->offsets + nA - 1, sizeof(int64_t), gpuMemcpyDeviceToHost));
        GPU_CHECK(gpuMemcpy(&last_cnt, c->counts + nA - 1, sizeof(int64_t), gpuMemcpyDeviceToHost));
        c->total = last_off + last_cnt;
    }
    *n_fallback = thrust::count(thrust::device, c->flags, c->flags + nA, (int8_t)1);
    *out_count = c->total;
    return c;
fail:
    ctx_free(c);
    *status = rc ? rc : 3;
    return nullptr;
}

extern "C" int box_not_native_fill(void* h, FBox* out, int8_t* flags) {
    int rc = 0;
    Ctx* c = (Ctx*)h;
    FBox* d_out = nullptr;
    if (!c) return 1;
    if (c->total > 0 && c->zerocopy) {
        k_not<2><<<grid_for(c->nA), 128>>>(c->nodes, c->bB, c->nB, c->root, c->bA, c->nA, c->counts,
                                            c->offsets, c->flags, out, c->total);
        GPU_CHECK(gpuGetLastError());
        GPU_CHECK(gpuDeviceSynchronize());
    } else if (c->total > 0) {
        GPU_CHECK(gpuMalloc((void**)&d_out, c->total * sizeof(FBox)));
        k_not<2><<<grid_for(c->nA), 128>>>(c->nodes, c->bB, c->nB, c->root, c->bA, c->nA, c->counts,
                                            c->offsets, c->flags, d_out, c->total);
        GPU_CHECK(gpuGetLastError());
        GPU_CHECK(gpuMemcpy(out, d_out, c->total * sizeof(FBox), gpuMemcpyDeviceToHost));
    }
    GPU_CHECK(gpuMemcpy(flags, c->flags, c->nA, gpuMemcpyDeviceToHost));
fail:
    if (d_out) gpuFree(d_out);
    ctx_free(c);
    return rc;
}
#endif
