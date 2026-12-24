#pragma once
// flat_kernel.hpp -- operations on kept, merged flat layers (flat_kernel.cpp).
//
// A deck runs many operations on the same few layers, and what an operation spends its time on is
// mostly the same each time: flattening the layer, finding its polygons, merging their boxes.  A
// FlatMerged is that work, done once and kept: disjoint canonical boxes (maximal x intervals,
// joined upwards while they stay equal), polygon by polygon, with a grid over them.  On this form
//   AND / NOT / XOR / OR   are box against box: no scanline, and the result is disjoint again
//   selectors              look boxes up from the smaller operand
//   AREA, RECT, BBOX, WIDTH  are filters, SPACE and ENCLOSURE look at the neighbours of a box
// Coordinates are 32 bit (as in a MAGPARSER layer): half the memory traffic of hb::Box.
#include "hier_engine.hpp"
#include "hier_topo.hpp"
#include <cstdint>
#include <memory>
#include <vector>

namespace hb {
namespace flat {

struct B32 { int32_t x1, y1, x2, y2; };
// a vector that does not write its elements before they are assigned (in threads)
template <class T> struct RawAlloc : std::allocator<T> {
    template <class U> struct rebind { typedef RawAlloc<U> other; };
    RawAlloc() {}
    template <class U> RawAlloc(const RawAlloc<U>&) {}
    template <class U> void construct(U*) noexcept {}
    template <class U, class V> void construct(U* p, V&& v) { ::new ((void*)p) U(std::forward<V>(v)); }
};
template <class T> using Raw = std::vector<T, RawAlloc<T>>;
typedef Raw<B32> Boxes;

// square cells of 2^sh over the layer; every box is listed in all cells its closed extent meets
struct Grid {
    int64_t ox = 0, oy = 0, nx = 0, ny = 0; int sh = 0;
    Raw<uint64_t> off; Raw<uint32_t> idx;
    void build(const Boxes& v, double per_cell);
};
struct FlatMerged {
    Boxes box;                          // polygon q: box[off[q]] .. box[off[q+1])
    Raw<uint32_t> off, poly;            // poly: the polygon of a box
    Grid grid;
    B32 hull{ 0, 0, 0, 0 };
    size_t npoly() const { return off.empty() ? 0 : off.size() - 1; }
    size_t bytes() const;
};
// merged form of a set of boxes (any overlap; boxes without area are dropped); raw is used up
std::shared_ptr<FlatMerged> merge_layer(Boxes&& raw);

// what flat_op can run: Booleans (Op), most polygon selectors and predicates (TopoOp), DimOp
bool supported_bool(int op);
bool supported_topo(int op);
Boxes bool_op(const FlatMerged& A, const FlatMerged& B, int op);
// npoly: polygons selected
Boxes topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P, uint64_t& npoly);
Boxes dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d);
// erosion by a square of half side d > 0
Boxes shrink_op(const FlatMerged& A, int64_t d);
// dilation by the same square; the boxes may overlap, and must fit 32 bits
Boxes grow_op(const FlatMerged& A, int64_t d);

}  // namespace flat
}  // namespace hb
