#pragma once
// box_select.hpp -- the box-level selectors of MAGPARSER (INTERACT ... NOT_CONTAINS and the edge
// selectors) on two box lists, looked up in a grid that is kept between operations.
#include "flat_kernel.hpp"

namespace hb {
namespace flat {

// what a list of boxes holds, in its order: the name under which work on it is kept
struct Content {
    uint64_t a = 0, b = 0, n = 0;
    bool operator==(const Content& o) const { return a == o.a && b == o.b && n == o.n; }
};
Content content_of(const B32* v, size_t n);

// op: K_TOPO_* of commonmodule.f90 (101 .. 132).  A and B are taken as they are: no box is merged.
// The result keeps the order of A.  false: not such an operation.
bool box_select(const B32* A, size_t na, const B32* B, size_t nb, int op, Result& out);

// Vectorized multi-selector batch on the same (A, B) pair: builds/fetches Grid(B) once and
// evaluates all n_ops selectors (101 .. 132, box and/or *_EDGE) in a single parallel pass over A.
// When keep_flags[k] != 0, outs[k] receives the selected boxes in A's order; when keep_flags[k] == 0,
// no output boxes are allocated (zero memory footprint) and counts_out[k] (+ digests if want_digest)
// are populated directly.
bool box_select_batch(const B32* A, size_t na, const B32* B, size_t nb,
                      size_t n_ops, const int* ops, const int* keep_flags, int want_digest,
                      std::vector<Result>& outs, int64_t* counts_out,
                      int64_t* areas_out, int64_t* hsums_out, int64_t* hxors_out);

// Fast parallel positive-area disjointness check on A[0..na): true iff no two boxes overlap in area.
bool boxes_disjoint(const B32* A, size_t na);

void box_select_drop_cache();

}  // namespace flat
}  // namespace hb
