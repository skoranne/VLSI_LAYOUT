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

}  // namespace flat
}  // namespace hb
