#pragma once
#include "layoutdb.h"
#include "multigon.hpp"
#include "str_table.hpp"
#include <string>
#include <unordered_set>
#include <memory>
#include <vector>
#include <unordered_map>
#include <map>
#include <set>
#include <cstdio>
#include <algorithm>
#include <limits>
#include <cstdint>

struct LdbRawRecord { std::vector<uint8_t> bytes; uint8_t rtype=0, dtype=0; };

struct LdbBoxElem {
    int layer=0, datatype=0, kind=0;
    int64_t x1=0,y1=0,x2=0,y2=0;
};

struct LdbPoint { int64_t x=0, y=0; };

struct LdbPolyElem {
    int layer=0, datatype=0, kind=0; // kind: 0=boundary/polygon,1=path,2=box/rect
    std::vector<LdbPoint> pts; // vertices in DBU, may be closed or open per source
    // paths (kind 1): full width and resolved end extensions (GDSII PATHTYPE 0/2/4; 1 = round,
    // kept as pathtype and approximated by half-width extensions)
    int64_t width=0, ext_begin=0, ext_end=0; int pathtype=0;
};

// OASIS MULTIGON (only with LDB_OPEN_CURVES): at (x, y) and the offsets of rep.
struct LdbCurveElem {
    int layer=0, datatype=0;
    int64_t x=0, y=0;
    oasis_codec::Repetition rep;
    multigon::Shape shape;
};

struct LdbTextElem {
    int layer=0, texttype=0;
    int64_t x=0, y=0;
    std::string str;
};

struct LdbTransform {
    int64_t ox=0, oy=0;      // origin/translation
    double mag=1.0;
    double angle_deg=0.0;
    int mirror_x=0;          // reflect about x axis before rotation
    uint32_t inst_name_id=0; // compact RadixTrie node id in LdbFile::str_pool (0 = unnamed; sits in alignment padding)
    int64_t cols=1, rows=1;  // AREF/repetition array counts
    int64_t dx=0, dy=0;      // step vector for columns (col spacing in x,y)
    int64_t row_dx=0, row_dy=0; // step vector for rows
};

// The name of a placed cell.  A design has hundreds of cells and tens of millions of placements:
// each name is stored once, for good, and equal names are equal pointers.
class CellName {
public:
    CellName() : s_(empty()) {}
    CellName(const std::string& s) : s_(intern(s)) {}
    operator const std::string&() const { return *s_; }
    const std::string& str() const { return *s_; }
    const char* c_str() const { return s_->c_str(); }
    const std::string* ptr() const { return s_; }
    friend std::string operator+(const std::string& a, const CellName& b) { return a + *b.s_; }
    friend bool operator==(const CellName& a, const CellName& b) { return a.s_ == b.s_; }
    friend bool operator!=(const CellName& a, const CellName& b) { return a.s_ != b.s_; }
private:
    const std::string* s_;
    static const std::string* empty() { static const std::string* e = intern(std::string()); return e; }
    static const std::string* intern(const std::string& s);          // layoutdb.cpp
};

struct LdbInstance {
    CellName ref_name;
    LdbTransform tr;
    struct Props {
        std::string name;    // placement (DEF component) name from its properties, if any
        std::vector<std::pair<std::string, std::string>> props;   // (property name, values joined by ' ')
        std::vector<std::pair<std::string, std::vector<std::string>>> propv;   // (property name, each value)
    };
    // most placements have none, and geometry-only / lean cell-view reads leave Props out:
    // placement names sit in tr.inst_name_id (LdbFile::str_pool) with zero heap overhead
    const Props& info() const { static const Props none; return p_ ? *p_ : none; }
    Props& edit() { if (!p_) p_.reset(new Props); return *p_; }
    void clear_info() { p_.reset(); tr.inst_name_id = 0; }
    const char* inst_name_cstr(const ldbstr::RadixTrie& pool, std::string& scratch) const {
        if (p_ && !p_->name.empty()) return p_->name.c_str();
        if (tr.inst_name_id != 0) { pool.assign_to(tr.inst_name_id, scratch); return scratch.c_str(); }
        return "";
    }
    LdbInstance() = default;
    LdbInstance(LdbInstance&&) = default;
    LdbInstance& operator=(LdbInstance&&) = default;
    LdbInstance(const LdbInstance& o) : ref_name(o.ref_name), tr(o.tr), p_(o.p_ ? new Props(*o.p_) : nullptr) {}
    LdbInstance& operator=(const LdbInstance& o) { if (this != &o) { LdbInstance c(o); *this = std::move(c); } return *this; }
private:
    std::unique_ptr<Props> p_;
};

// Placement name carried by a property: GDS/Magic attribute 61 (OASIS S_GDS_PROPERTY "61 name")
// or an explicit DEF_COMPONENT / INST_NAME property.
inline std::string ldb_instance_name_from_property(const std::string& name, const std::vector<std::string>& vals) {
    if (vals.empty()) return std::string();
    if (name == "S_GDS_PROPERTY") return (vals.size() >= 2 && vals[0] == "61") ? vals[1] : std::string();
    if (name == "DEF_COMPONENT" || name == "INST_NAME" || name == "inst_name" || name == "instance_name") return vals[0];
    return std::string();
}

struct LdbProperty {
    int target_kind = 0; // 0=file,1=cell,2=element,3=instance
    std::string cell;
    std::string name;
    std::string value;                 // values joined by ' ' (built lazily via joined_value() for OASIS)
    std::vector<std::string> values;   // each value (numbers in decimal; OASIS reals with %.17g)
    std::vector<uint8_t> types;        // OASIS property value type of each value (0-15)
    // element properties (OASIS): the element they follow, as a range in LdbCell::boxes (0),
    // polys (1) or texts (2); -1 unknown (more than one entry when the element has a repetition)
    int elem_kind = -1; size_t elem_lo = 0, elem_hi = 0;

    const char* joined_value(std::string& scratch) const {
        if (!value.empty() || values.empty()) return value.c_str();
        if (values.size() == 1) return values[0].c_str();
        size_t total = values.size() - 1;
        for (const auto& s : values) total += s.size();
        scratch.clear();
        scratch.reserve(total);
        for (size_t i = 0; i < values.size(); ++i) {
            if (i) scratch.push_back(' ');
            scratch.append(values[i]);
        }
        return scratch.c_str();
    }
};

struct LdbCell {
    std::string name;
    std::map<std::pair<int,int>, ldb_extent_t> layer_ext;
    ldb_extent_t cell_ext{0,0,0,0,0};
    std::set<std::string> refs;
    std::vector<LdbBoxElem> boxes; // element bboxes (local), may be cleared after compaction
    std::vector<uint8_t> boxes_compact; // delta+varint entropy-encoded box stream
    std::vector<uint64_t> compact_chunk;    // where its independent chunks start ...
    uint64_t compact_chunk_bytes = 0;       // ... valid while the stream has this size
    std::string boxes_spill_path;       // low-memory mode: disk-backed compact box storage
    bool boxes_on_disk = false;
    std::vector<LdbPolyElem> polys; // polygon/path vertices (local), optional
    // false: when polys is non-empty it holds every shape of the cell (GDSII);
    // true:  polys holds the non-rectangle shapes only, and the boxes of kind 2 are the
    //        rectangles (OASIS: RECTANGLE and axis-parallel TRAPEZOID/CTRAPEZOID).
    bool polys_extra = false;
    std::vector<LdbCurveElem> curves;
    std::vector<LdbTextElem> texts;   // TEXT elements (not in low-memory mode)
    std::vector<LdbInstance> instances; // hierarchical placements (repeated layout preserved)
    std::vector<LdbProperty> properties;
};

struct LdbFile {
    int format = 0;
    double dbu_per_micron = 0;  // OASIS START unit; GDSII 1e-6 / (meters per database unit); 0 = unknown
    void* map = nullptr;
    size_t size = 0;
    int fd = -1;
    bool strict_mode = false;   // OASIS START strict flag or strict parsing requested
    uint32_t open_flags = 0;
    uint64_t large_cell_box_threshold = 0;
    std::vector<LdbCell> cells;
    std::unordered_map<std::string, size_t> cell_index;
    // (layer, datatype) pairs whose box view approximates a shape: any-angle polygons (fractured),
    // any-angle paths (bounding box), round-ended paths, circles.  Exact consumers refuse these.
    std::set<std::pair<int, int>> approx_layers;
    std::map<int, std::string> propnames;
    ldbstr::RadixTrie str_pool;                  // prefix-compressed interned instance/property strings
    std::vector<LdbRawRecord> gds_records; // lossless GDSII stream (no longer filled: see gds_raw_len)
    size_t gds_raw_len = 0;     // GDSII: bytes of the mapped file up to and including ENDLIB
                                // (lossless write-back straight from the mapping, no per-record copies)
    std::vector<uint8_t> oasis_raw; // captured/constructed for roundtrip experiments
    // The file was read from OASIS and its mapping (map/size) holds the original bytes: the
    // lossless write-back reads them from there instead of a heap copy of the whole file.
    bool oasis_raw_from_map = false;
    std::vector<LdbProperty> file_properties;
    // OASIS standard property S_TOP_CELL (file level): the cells the file declares as its tops.
    // Filled in every open mode.  A DEF2OASIS data lake declares its design cell and also holds
    // unplaced library views (<macro>$LEF): those are roots of the cell graph, not of the design.
    std::vector<std::string> declared_tops;
    std::string path;           // as given to ldb_open (key of ldb_note_geometry_flat)
    std::string error;
    size_t mem_bytes_extra = 0;
    std::vector<LdbFile*> external_libs; // non-owning; resolved most-recent-first for missing/stub cells
    // Hierarchical flatten layer filter (ldb_hier_reject_layer): (layer,datatype) pairs the
    // consumer drops. Rejected boxes are skipped before the callback, and subtrees with no
    // live layer are not visited at all (memo keyed by cell name, invalidated by generation).
    std::vector<uint8_t> hier_reject;            // (layer & 1023) << 8 | (dt & 255), lazily sized
    uint64_t hier_reject_gen = 0;
    std::unordered_map<std::string, std::pair<uint64_t, bool>> hier_live_memo;
    // ldb_flat_plan_create(consume=1) took the cells' geometry and placements apart: the model
    // can no longer be iterated (the iterators then fail instead of returning nothing).
    bool cells_consumed = false;
    std::shared_ptr<struct CellSplit> split;     // cell_split.hpp: left by the plan for ldb_hier_adopt
};

static inline bool ldb_hier_rejected(const LdbFile* f, int layer, int dt) {
    if (f->hier_reject.empty() || layer < 0 || layer > 1023 || dt < 0 || dt > 255) return false;
    return f->hier_reject[((size_t)layer << 8) | (size_t)dt] != 0;
}

static inline bool ldb_cell_nonempty(const LdbCell& c) {
    return !c.boxes.empty() || !c.boxes_compact.empty() || c.boxes_on_disk ||
           !c.instances.empty() || !c.polys.empty() || !c.curves.empty() || !c.texts.empty();
}

// Low-memory form of one cell (layoutdb.cpp; see LDB_OPEN_LOW_MEMORY): idx names its spill file.
void ldb_low_memory_cell(LdbCell& c, size_t idx, uint64_t threshold);
void ldb_append_compact(LdbCell& c, LdbCell& more);

// Takes the boxes of a streamed flat file in runs of one layer (ldb_stream_batches): x1 y1 x2 y2 each.
struct LdbBoxRuns {
    virtual ~LdbBoxRuns() = default;
    virtual void run(int layer, int dt, std::vector<int32_t>&& xyxy) = 0;   // in file order, the parser's thread
    virtual bool dropped(int layer, int dt) = 0;                             // any thread: nobody wants this layer
};

// Throws LdbLimitError when the flat expansion below `top` (placements + shapes, saturating,
// computed in O(cells + instances)) exceeds LDB_MAX_FLAT (see ldb_guard.hpp; 0 = unlimited).
void ldb_check_flat_work(struct LdbFile* f, const struct LdbCell* top, const char* who);

static inline LdbCell* ldb_find_cell_with_libs(LdbFile* f, const std::string& cname) {
    if (!f) return nullptr;
    auto it = f->cell_index.find(cname);
    if (it != f->cell_index.end()) {
        LdbCell* c = &f->cells[it->second];
        if (ldb_cell_nonempty(*c) || f->external_libs.empty()) return c;
        for (auto rit = f->external_libs.rbegin(); rit != f->external_libs.rend(); ++rit) {
            LdbFile* lib = *rit;
            if (!lib || lib == f) continue;
            auto lit = lib->cell_index.find(cname);
            if (lit != lib->cell_index.end() && ldb_cell_nonempty(lib->cells[lit->second]))
                return &lib->cells[lit->second];
        }
        return c;
    }
    for (auto rit = f->external_libs.rbegin(); rit != f->external_libs.rend(); ++rit) {
        LdbFile* lib = *rit;
        if (!lib || lib == f) continue;
        auto lit = lib->cell_index.find(cname);
        if (lit != lib->cell_index.end() && ldb_cell_nonempty(lib->cells[lit->second]))
            return &lib->cells[lit->second];
    }
    return nullptr;
}

static inline void ldb_extent_add_point(ldb_extent_t& e, int64_t x, int64_t y) {
    if (!e.valid) { e.xmin=e.xmax=x; e.ymin=e.ymax=y; e.valid=1; }
    else { if(x<e.xmin)e.xmin=x; if(x>e.xmax)e.xmax=x; if(y<e.ymin)e.ymin=y; if(y>e.ymax)e.ymax=y; }
}
static inline void ldb_extent_merge(ldb_extent_t& dst, const ldb_extent_t& src) {
    if (!src.valid) return;
    if (!dst.valid) { dst = src; return; }
    dst.xmin = std::min(dst.xmin, src.xmin); dst.ymin = std::min(dst.ymin, src.ymin);
    dst.xmax = std::max(dst.xmax, src.xmax); dst.ymax = std::max(dst.ymax, src.ymax);
}

// "Geometry-flat": below its tops the file places no cell that holds a box (a flat file, or a
// DEF2OASIS lake converted without --cells, whose placed masters are empty).  The hierarchical
// engines have nothing to share there, so the MAGPARSER hook leaves such operands to the flat
// path.  The loader records the answer per path when it flattens the file; -1 = not recorded.
bool ldb_geometry_is_flat(struct LdbFile* f);
void ldb_note_geometry_flat(const std::string& path, bool flat);
int ldb_known_geometry_flat(const std::string& path);
// Per-layer statistics of a file's hierarchy, taken when the loader reads it, so that the
// hierarchical hook can decide for the flat path without opening the file a second time:
// boxes of every layer in the top cells and in the flat design, and how much of each layer
// below the top lies under the top's own boxes (sampled).  See ldb_hier_stats_decide.
// geometry_flat (if given) receives what ldb_geometry_is_flat would return.
bool ldb_note_hier_stats(struct LdbFile* f, bool* geometry_flat = nullptr, const struct CellSplit* split = nullptr);
// op_class: 0 AND, 1 OR, 2 NOT, 3 XOR, 4 polygon / edge / dimension operation, 5 anything else.
// 1: run flat (why says so), 0: run hierarchically, -1: no statistics for this file.
int ldb_hier_stats_decide(const std::string& path, int la, int da, int lb, int db, int op_class,
                          double min_boxes, std::string& why);

// The cells a flatten / iteration / hierarchical operation starts from when the caller names no
// top: the tops the file declares (S_TOP_CELL) if it declares any that exist, else every cell no
// other cell places, in file order, else (all cells in cycles) every cell.  One rule for the
// loader (ldb_flat_plan_create, ldb_iterate_boxes_hier, ldb_iterate_boxes_flat), the extent and
// top-cell queries, and the hierarchical engines.
inline std::vector<std::string> ldb_default_tops(const LdbFile* f) {
    std::vector<std::string> tops;
    for (auto& t : f->declared_tops) if (f->cell_index.count(t)) tops.push_back(t);
    if (!tops.empty()) return tops;
    std::unordered_set<std::string> placed;
    for (auto& c : f->cells) { for (auto& r : c.refs) placed.insert(r); for (auto& in : c.instances) placed.insert(in.ref_name); }
    for (auto& c : f->cells) if (!placed.count(c.name)) tops.push_back(c.name);
    if (tops.empty()) for (auto& c : f->cells) tops.push_back(c.name);
    return tops;
}
