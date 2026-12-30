#pragma once
// hier_connect.hpp -- polygons and nets of a layer stack, hierarchical: one method for both.
//
// Model.  A stack is a list of layers 0 .. nl-1; even positions are routing layers, odd positions
// the cut layers between them.  Two flat boxes are RELATED when
//     same layer        the boxes share a segment or an area (the 4-connected polygon of
//                       hier_topo.hpp and of PNUM); boxes that meet only in a point are not related
//     layers k, k + 1   the boxes overlap with positive area (a cut on the routing layer under or
//                       over it; touching does not connect)
// A POLYGON is a class of the first relation alone, a NET a class of both together.  So a polygon
// is the net of a stack of one layer, and whatever holds for nets below holds for polygons: the
// engine keeps one structure of each kind, built by the same code from the same contacts.
//
// Holder.  A class (polygon or net) is HELD by the lowest cell occurrence that contains all of it.
// A cell keeps a union-find over NODES:
//     own node    one of the cell's own boxes
//     reference   (element e of a placement of the cell, node n of the child): the class of n in
//                 that one element; made only when a contact of the cell's level reaches it
// and joins them by the contacts that are not inside one element: own box with own box, own box
// with a box below an element, a box below one element with a box below another.  Contacts inside
// an element belong to the child and are found there once, however often the child is placed.
// The class of a node that no reference of the parent names is complete in the cell: the cell's
// occurrence holds it.  The flat identity of a class is therefore
//     (occurrence of the holder cell, root node in the holder's union-find)
// and its number is offset(occurrence) + node, the offsets being sums over the placement path
// (NetPlan: space, poff).  Numbers do not depend on the thread count.
//
// Count.  Before the contacts of a cell's level are applied, its flat classes are its own boxes
// and the classes of every element, all distinct.  Each union that joins two classes removes one:
//     count(cell) = own boxes + sum over elements count(child) - successful unions
// so the number of flat nets needs no flat structure at all.
//
// Sharing.  The contacts between two elements depend only on (child 1, child 2, relative
// transform g1^-1 g2).  They are computed once per such class and applied to every pair of
// elements in it (abutting standard cells, the elements of an array against their neighbours).
#include "hier_engine.hpp"
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace hb {

struct NetCell {
    std::string name;
    std::vector<std::vector<Box>> L;      // L[k]: own boxes of stack member k (any decomposition, overlaps allowed)
    std::vector<Place> pl;
};
struct NetDag {
    int nl = 0;
    std::vector<NetCell> cells;
    std::vector<int> roots;
    // after net_fold_arrays: the placements of the cells it changed, as given (net_flatten reads these)
    std::vector<std::vector<Place>> pl0;
    std::vector<char> has0;
};
struct NetOpts {
    bool share_pairs = true;     // contacts of two elements by (child, child, relative transform)
    size_t gather_cap = 1u << 21; // boxes of one window before it is cut in two
    size_t flat_leaf = 256;      // a cell with at most this many boxes below it keeps them as one list
    int split_pairs = 1;         // a pair with a cell that only places few others: by its elements, each pair class once
    bool verbose = false;
    int mutate = 0;              // tests only: 1 = sibling pairs shared without the y offset, 2 = no polygon joins between a cell's own boxes and small children, 3 = boxes that meet in a point joined
};
struct NetStats {
    uint64_t nets = 0, polygons = 0;          // flat, all roots
    std::vector<uint64_t> layer_polygons;     // flat polygons per stack member
    std::vector<uint64_t> layer_boxes;        // flat boxes per stack member
    uint64_t cells = 0, elements = 0;         // cells below the roots, placement elements visited (once per cell)
    uint64_t pair_classes = 0, pair_uses = 0; // (child, child, relative transform) classes computed / element pairs served
    uint64_t gathers = 0, gathered = 0;       // window queries into a subtree / boxes they returned
    uint64_t refs = 0;                        // reference nodes, both kinds
    uint64_t unions = 0;                      // contacts applied
    double t_index = 0, t_contacts = 0, t_number = 0, t_total = 0;
};
class NetPlan;
struct NetResult {
    std::shared_ptr<const NetPlan> plan;
    NetStats st;
    std::string error;
};
NetResult hier_connect(std::shared_ptr<const NetDag> g, const NetOpts& o = NetOpts());

// The polygon and the net of the shape of layer k that covers the pixel [x, x+1] x [y, y+1] of
// root number `root` (index into NetDag::roots).  -1: no shape there.  Equal numbers, equal class.
struct NetId { int64_t poly = -1, net = -1; };
NetId net_at(const NetResult& r, int root, int k, int64_t x, int64_t y);
// many pixels of one layer, in threads; out[2*i] = polygon, out[2*i+1] = net
void net_at_many(const NetResult& r, int root, int k, const int64_t* xy, int64_t n, int64_t* out);

// ---- flat reference ----
struct FlatNets {
    std::vector<std::vector<Box>> L;          // flat boxes per layer
    std::vector<std::vector<uint32_t>> poly, net;   // class of each box (dense, 0 based)
    uint64_t nets = 0, polygons = 0;
    std::vector<uint64_t> layer_polygons;
};
// Arrays as a hierarchy of halves.  A placement of cols x rows >= min_elems copies becomes one
// placement of a new cell that holds the array as blocks of 2^j columns, each of two blocks of
// 2^(j-1), and likewise the rows: a cell per block size, so an N x M array costs the engine
// O(log N + log M) cells and the contacts along the seams of the halves, not N x M elements.  The
// flat geometry is unchanged; cells are only added, at the end.  Returns the number of arrays.
size_t net_fold_arrays(NetDag& g, int64_t min_elems = 8);
// boxes of root `root`, flattened, from the placements as given (not the folded arrays); false: more than `budget` boxes
bool net_flatten(const NetDag& g, int root, size_t budget, std::vector<std::vector<Box>>& L);
FlatNets flat_connect(std::vector<std::vector<Box>> L);

}  // namespace hb
