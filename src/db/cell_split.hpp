#pragma once
// cell_split.hpp -- the boxes of a file's cells, layer by layer (layoutdb_flatplan.cpp).
//
// The reader keeps the boxes of a cell as one encoded stream over all its layers.  The statistics,
// the flatten plan and the hierarchical operations each used to decode every stream and to sort the
// boxes into layers of their own.  This is that work done once, in threads, and the one copy of the
// stored boxes they all read.
#include "flat_kernel.hpp"
#include "layoutdb_internal.hpp"
#include <memory>
#include <utility>
#include <vector>

struct CellSplit {
    struct Own { int32_t k; uint64_t b, e; };            // box[k][b .. e) belong to the cell
    struct Hull { int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0; bool any = false; };
    std::vector<std::pair<int, int>> layer;              // (layer, datatype)
    std::vector<std::shared_ptr<const hb::flat::Boxes>> box;   // of a layer: cell after cell, each in file order
    std::vector<std::vector<Own>> own;                   // of a cell: layers in the order of their first box
    std::vector<std::vector<std::pair<int32_t, uint64_t>>> thin;   // of a cell: boxes without area (layer, how many), not in box
    std::vector<Hull> hull;                              // of a cell: all its boxes, thin ones too
    int find(int l, int d) const { for (size_t k = 0; k < layer.size(); ++k) if (layer[k].first == l && layer[k].second == d) return (int)k; return -1; }
    uint64_t boxes(size_t cell) const { uint64_t n = 0; for (auto& o : own[cell]) n += o.e - o.b; for (auto& t : thin[cell]) n += t.second; return n; }
};
// null: a coordinate does not fit 32 bits
std::shared_ptr<CellSplit> ldb_split_cells(const std::vector<LdbCell*>& cells);
std::shared_ptr<CellSplit> ldb_split_cells(LdbFile* f);
