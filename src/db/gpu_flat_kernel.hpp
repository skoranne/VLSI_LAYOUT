#pragma once
// gpu_flat_kernel.hpp -- CUDA GPU-accelerated computational geometry backend for hb::flat
// and hb::flat_density (implemented in gpu_flat_kernel.cu, CPU fallback stub in
// gpu_flat_kernel_stub.cpp).
//
// Pure C++17 header (no CUDA runtime headers required by callers).
// Exploits GB10 unified coherent memory (PageableMemoryAccess=1) for zero-copy input reads
// alongside a reusable cudaMalloc device scratch arena + optional GPU-resident layer cache
// so multi-op CTR decks keep layers and grids resident in GPU memory across operations.
//
// Runtime environment controls:
//   MAGPARSER_GPU_FLAT=0|1         disable/enable GPU flat geometry (default: 1 if CUDA GPU present)
//   MAGPARSER_GPU_FLAT_MIN=<N>     minimum box count for GPU dispatch (default: 4096)
//   MAGPARSER_GPU_FLAT_RESIDENT=0|1 keep FlatMerged boxes & grid in cudaMalloc device cache (default: 1)
//   MAGPARSER_GPU_FLAT_CACHE_MB=<M> max GPU resident cache size in MB (default: 12288)
//   MAGPARSER_GPU_FLAT_VERBOSE=1   print GPU timing/dispatch diagnostics to stderr
//   MAGPARSER_GPU_FLAT_VERIFY=1    cross-check GPU outputs against CPU flat_kernel (test mode)

#include "flat_kernel.hpp"
#include "hier_group_rebuild.hpp"
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>

namespace hb {
namespace flat {

// Opaque GPU-resident shadow for a FlatMerged layer (boxes, polygon offsets, CSR grid).
struct GpuFlatLayer;

// Runtime capability & dispatch policy
bool gpu_flat_available();
bool gpu_flat_enabled(size_t n_work);
bool gpu_flat_verify_mode();
void gpu_flat_drop_caches();

// For test_gpu_flat_fault: make the nth CUDA check from now fail (mode 1: once, 2: from there on,
// 3: a refused kernel launch just before it; nth = 0: off); the checks since then, and those that failed.
void gpu_flat_test_fault(long nth, int mode);
long gpu_flat_test_checks();
long gpu_flat_test_failed();

// Attach or query GPU-resident shadow on a FlatMerged layer (no-op on CPU-only builds).
void gpu_ensure_resident(const FlatMerged& M);

// Core GPU Manhattan computational geometry kernels.
// Every function returns true if executed on GPU (output filled), or false to cleanly fall back to CPU.
bool gpu_grid_build(const B32* v, size_t n, double per_cell, Grid& out_grid);
bool gpu_merge_layer(const Boxes& raw, bool need_grid, std::shared_ptr<FlatMerged>& out);
bool gpu_bool_op(const FlatMerged& A, const FlatMerged& B, int op, Result& out);
bool gpu_topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P,
                 uint64_t& npoly, Result& out);
bool gpu_dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d, Result& out);
bool gpu_shrink_op(const FlatMerged& A, int64_t d, Result& out);
bool gpu_grow_op(const FlatMerged& A, int64_t d, Result& out);
// edges(idx, n, mask): the caller's answer for the n boxes A[idx[k]] with too many neighbours for the
// GPU, bit s of mask[k] = edge s is selected.  Called at most once, by the *_EDGE operations.
using CrowdedEdges = std::function<void(const uint32_t* idx, size_t n, uint8_t* mask)>;
bool gpu_box_select(const B32* A, size_t na, const B32* B, size_t nb, int op, Result& out, const CrowdedEdges& edges);
bool gpu_flat_density(const Box* canon_boxes, size_t n, const Box& chip_bb,
                      int64_t step_dbu, int64_t win_dbu, double min_d, double max_d,
                      size_t max_viol_boxes, DensityResult& out);

}  // namespace flat
}  // namespace hb
