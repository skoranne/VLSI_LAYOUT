// gpu_flat_kernel_stub.cpp -- CPU-only stub when CUDA/NVCC is unavailable (macOS, ifx, gfortran, GPU=0).
#include "gpu_flat_kernel.hpp"

namespace hb {
namespace flat {

struct GpuFlatLayer {};

bool gpu_flat_available() { return false; }
bool gpu_flat_enabled(size_t) { return false; }
bool gpu_flat_verify_mode() { return false; }
void gpu_flat_drop_caches() {}
void gpu_flat_test_fault(long, int) {}
long gpu_flat_test_checks() { return 0; }
long gpu_flat_test_failed() { return 0; }
void gpu_ensure_resident(const FlatMerged&) {}

bool gpu_grid_build(const B32*, size_t, double, Grid&) { return false; }
bool gpu_merge_layer(const Boxes&, bool, std::shared_ptr<FlatMerged>&) { return false; }
bool gpu_bool_op(const FlatMerged&, const FlatMerged&, int, Result&) { return false; }
bool gpu_topo_op(const FlatMerged&, const FlatMerged*, int, const TopoParam&, uint64_t&, Result&) { return false; }
bool gpu_dim_op(const FlatMerged&, const FlatMerged*, int, int64_t, Result&) { return false; }
bool gpu_shrink_op(const FlatMerged&, int64_t, Result&) { return false; }
bool gpu_grow_op(const FlatMerged&, int64_t, Result&) { return false; }
bool gpu_box_select(const B32*, size_t, const B32*, size_t, int, Result&, const CrowdedEdges&) { return false; }
bool gpu_flat_density(const Box*, size_t, const Box&, int64_t, int64_t, double, double, size_t, DensityResult&) {
    return false;
}

}  // namespace flat
}  // namespace hb
