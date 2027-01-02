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
#include "region_split.hpp"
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

// The answer of an operation: pieces in order.  Joining them, and then copying the whole to the
// caller, held a large result three times; copy_to gives the memory back as it goes.
class Result {
public:
    int64_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    void add(Boxes&& v);                                       // takes the boxes over
    void add(std::shared_ptr<const Boxes> v);                  // boxes of a kept layer, not copied
    void add(Result&& r);
    void copy_to(B32* dst);                                    // all boxes, once: the pieces are used up
    size_t copy_next(B32* dst, size_t max_boxes);              // stream next chunk, releasing consumed slabs
    void digest(detail::BoxDigest& out) const;                 // zero-alloc parallel box digest
    Boxes take();                                              // the same as a vector
private:
    friend class Sink;
    struct Piece { const B32* p; size_t n; std::shared_ptr<const void> hold; };
    std::vector<Piece> v_; int64_t n_ = 0; size_t cur_piece_ = 0, cur_off_ = 0;
};

// cells of 2^shx by 2^shy over the layer; every box is listed in all cells its closed extent meets
struct Grid {
    int64_t ox = 0, oy = 0, nx = 0, ny = 0; int shx = 0, shy = 0;
    Raw<uint32_t> off, idx;
    void build(const B32* v, size_t n, double per_cell);
    void build(const Boxes& v, double per_cell) { build(v.data(), v.size(), per_cell); }
};
struct GpuFlatLayer;

struct FlatMerged {
    std::shared_ptr<const Boxes> keep;  // the boxes; shared with results that contain all of them
    const Boxes& box() const { return *keep; }
    // polygon q: box[at(q)] .. box[at(q+1)).  No table when every polygon is one box (contacts).
    Raw<uint32_t> off, mark;            // mark[k]: the polygon of box 16 k
    Grid grid;
    B32 hull{ 0, 0, 0, 0 };
    size_t np = 0;
    mutable std::shared_ptr<GpuFlatLayer> gpu;  // optional GPU-resident shadow (gpu_flat_kernel.cu)
    size_t npoly() const { return np; }
    uint32_t at(size_t q) const { return off.empty() ? (uint32_t)q : off[q]; }
    uint32_t poly(size_t i) const { if (off.empty()) return (uint32_t)i; uint32_t q = mark[i >> 4]; while (off[q + 1] <= i) ++q; return q; }
    size_t bytes() const;
};
// merged form of a set of boxes (any overlap; boxes without area are dropped); raw is used up.
// need_grid: false skips building the spatial lookup grid when only the merged boxes (`keep`) are wanted.
std::shared_ptr<FlatMerged> merge_layer(Boxes&& raw, bool need_grid = true);

// what flat_op can run: Booleans (Op), most polygon selectors and predicates (TopoOp), DimOp
bool supported_bool(int op);
bool supported_topo(int op);
Result bool_op(const FlatMerged& A, const FlatMerged& B, int op);
// npoly: polygons selected
Result topo_op(const FlatMerged& A, const FlatMerged* B, int op, const TopoParam& P, uint64_t& npoly);
Result dim_op(const FlatMerged& A, const FlatMerged* B, int op, int64_t d);
// erosion by a square of half side d > 0
Result shrink_op(const FlatMerged& A, int64_t d);
// dilation by the same square; the boxes may overlap, and must fit 32 bits
Result grow_op(const FlatMerged& A, int64_t d);

}  // namespace flat
}  // namespace hb
