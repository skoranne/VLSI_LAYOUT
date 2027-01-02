#pragma once
// OASIS record decoder shared by oasis.cpp (whole-file parse / streaming) and
// oasis_sidecar.cpp (per-CBLOCK decode for the MAGVIEWER sidecar index).
// See oasis.cpp for what each record turns into.
//
// Speculative decoding (Parser::track): the sidecar builder decodes every CBLOCK in
// parallel without knowing the modal state it starts with. Each modal variable then
// starts undefined; setting one marks it defined, and the first *use* of an undefined
// one throws Parser::Dependent. Everything emitted before that point is exact. A block
// that never throws is independent of what came before it; one that throws is decoded
// again from its true start state, which the builder reconstructs in file order.
#include "region_split.hpp"
#include "layoutdb_internal.hpp"
#include "nvcomp_support.hpp"
#include "fracture.hpp"
#include "oasis_codec.hpp"
#include "multigon.hpp"
#include "ldb_guard.hpp"
#include <climits>
#include <cstring>
#include <cstdio>
#include <array>
#include <atomic>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <future>
#include <memory>

namespace oasis_parse {

using oasis_codec::ParseError; using oasis_codec::Reader; using oasis_codec::Repetition;
using oasis_codec::read_repetition; using oasis_codec::read_point_list;
using ldbgeom::Pt; using ldbgeom::Rect;
using ldbgeom::is_manhattan; using ldbgeom::fracture_manhattan; using ldbgeom::fracture_general; using ldbgeom::path_to_rects;

// ---------------------------------------------------------------------------
// Parser state
// ---------------------------------------------------------------------------
struct CellRef { bool by_number = false; uint64_t number = 0; CellName name; };
struct PInst { CellRef ref; LdbTransform tr; };
struct PText { size_t index; uint64_t ref; };                    // text string by reference, resolved at finish
struct PCell { CellRef id; LdbCell cell; std::vector<PInst> insts; std::vector<PText> text_refs;
               std::vector<std::vector<PInst>> earlier; };       // placements that come before insts

// Flat POD property value: either an OASIS PROPSTRING reference number (`by_number == 1`) or an
// interned RadixTrie node id (`str_id`, when `by_number == 0`). Zero std::string heap allocations.
struct PVal {
    uint64_t number = 0;
    uint32_t str_id = 0;
    uint8_t  by_number = 0;
    uint8_t  type = 0;
};
// Flat POD property header; values sit in `Parser::prop_vals[val_lo .. val_lo + val_cnt)`.
// kind: 0 file, 1 cell, 2 element, 3 placement (inst_lo..inst_hi: the instances that PLACEMENT made),
//       4 CELLNAME (cellname_ref: the cell it names)
struct PProp {
    long cell = -1;
    uint64_t name_number = 0;
    uint32_t name_id = 0;
    uint32_t val_lo = 0, val_cnt = 0;
    int kind = 0;
    bool name_by_number = false;
    uint64_t cellname_ref = 0;
    size_t inst_lo = 0, inst_hi = 0;
    int elem_kind = -1;
    size_t elem_lo = 0, elem_hi = 0;
};
// Lean placement instance-name record used when `!want_props && !geometry_only`: records only the
// single name value (inline trie id or PROPSTRING ref) for S_GDS_PROPERTY 61 / DEF_COMPONENT.
struct PInstName {
    uint32_t cell = 0;
    uint32_t str_id = 0;
    uint64_t str_ref = 0;
    size_t inst_lo = 0, inst_hi = 0;
    bool by_number = false;
};

// OASIS reference-number table backed by a shared prefix-compressed RadixTrie instead of
// std::map<uint64_t, std::string>. Dense reference numbers use a flat 4 B/entry vector (`id + 1`,
// 0 = absent); rare sparse explicit refs > dense.size() + 1M fall back to an unordered_map.
// `wanted_bits` is a compact bitset (1 bit/ref: 8.7 MB for 70M propstrings vs >160 MB hash set).
struct NameTable {
    ldbstr::RadixTrie* trie = nullptr;
    std::vector<uint32_t> dense;                 // ref -> trie_id + 1 (0 = missing)
    std::unordered_map<uint64_t, uint32_t> sparse;
    uint64_t next_implicit = 0;
    uint64_t max_ref = 0;
    size_t count_ = 0;
    bool has_ref_over_int_max = false;
    uint64_t bad_ref = 0;

    std::vector<uint64_t> wanted_bits;
    std::unordered_set<uint64_t> wanted_sparse;
    bool has_wanted = false;
    bool lean = false;

    void add_implicit(std::string_view sv) { add(next_implicit++, sv); }
    void add(uint64_t ref, std::string_view sv) {
        if (ref > (uint64_t)INT_MAX && !has_ref_over_int_max) {
            has_ref_over_int_max = true;
            bad_ref = ref;
        }
        const uint32_t id = trie->intern(sv);
        if (ref < dense.size() + (1ull << 20) && ref <= (1ull << 29)) {
            if (ref >= dense.size()) dense.resize((size_t)ref + 1, 0);
            if (dense[(size_t)ref] == 0) ++count_;
            dense[(size_t)ref] = id + 1;
        } else {
            if (sparse.emplace(ref, id + 1).second) ++count_;
            else sparse[ref] = id + 1;
        }
        if (ref > max_ref) max_ref = ref;
    }

    void mark_wanted(uint64_t ref) {
        has_wanted = true;
        if (ref < (1ull << 29)) { // up to 536M refs in bitset (<= 64 MB)
            const size_t w = (size_t)(ref >> 6);
            if (w >= wanted_bits.size()) wanted_bits.resize(w + 1, 0);
            wanted_bits[w] |= (1ull << (ref & 63));
        } else {
            wanted_sparse.insert(ref);
        }
    }
    bool is_wanted(uint64_t ref) const {
        if (!has_wanted) return false;
        const size_t w = (size_t)(ref >> 6);
        if (w < wanted_bits.size()) return (wanted_bits[w] & (1ull << (ref & 63))) != 0;
        return !wanted_sparse.empty() && wanted_sparse.count(ref) != 0;
    }
    bool keeps(uint64_t ref) const { return !lean || count_ < 4096 || is_wanted(ref); }
    size_t size() const { return count_; }

    bool find_id(uint64_t ref, uint32_t& id_out) const {
        if (ref < dense.size()) {
            const uint32_t v = dense[(size_t)ref];
            if (v == 0) return false;
            id_out = v - 1;
            return true;
        }
        if (!sparse.empty()) {
            auto it = sparse.find(ref);
            if (it != sparse.end()) { id_out = it->second - 1; return true; }
        }
        return false;
    }

    bool find_str(uint64_t ref, std::string& out) const {
        uint32_t id = 0;
        if (!find_id(ref, id)) return false;
        trie->assign_to(id, out);
        return true;
    }

    template <class F> void for_each(F&& fn) const {
        std::string tmp;
        for (size_t r = 0; r < dense.size(); ++r) {
            if (dense[r] != 0) { trie->assign_to(dense[r] - 1, tmp); fn((uint64_t)r, tmp); }
        }
        for (const auto& kv : sparse) {
            trie->assign_to(kv.second - 1, tmp);
            fn(kv.first, tmp);
        }
    }
};

// A modal value that can be large (a list of millions of points): the copies of a Modal, one for
// each block decoded ahead, share it, and who sets it gets a new one.
template <class T> class ModalList {
    std::shared_ptr<T> p_;
public:
    const T& get() const { static const T none; return p_ ? *p_ : none; }
    operator const T&() const { return get(); }
    T& set() { if (!p_ || p_.use_count() != 1) p_ = std::make_shared<T>(); return *p_; }   // to be overwritten
};
struct Modal {
    bool relative = false;
    int64_t place_x = 0, place_y = 0, geom_x = 0, geom_y = 0, text_x = 0, text_y = 0;
    uint64_t layer = 0, datatype = 0, textlayer = 0, texttype = 0;
    int64_t geom_w = 0, geom_h = 0;
    int64_t half_width = 0, ext_start = 0, ext_end = 0;
    uint64_t ctrap_type = 0;
    int64_t radius = 0;
    CellRef place_cell;
    ModalList<Repetition> rep;
    ModalList<std::vector<Pt>> polygon_pts, path_pts;
    multigon::Modal mg;
    bool text_by_ref = false; uint64_t text_ref = 0; std::string text_str;   // modal text-string
    bool prop_by_number = false; uint64_t prop_number = 0; uint32_t prop_name_id = 0;
    std::vector<PVal> values;
    void reset_for_cell() { relative = false; place_x = place_y = geom_x = geom_y = text_x = text_y = 0; }
};

// ---------------------------------------------------------------------------
// Batched CBLOCK decompression
//
// A scan pass (Parser with scan_only=true) records every top-level CBLOCK; CblockSource then
// inflates them in windows of LDB_CBLOCK_BATCH_MB (default 256 MB uncompressed) on the GPU
// (nvCOMP) or a CPU thread pool, prefetching window k+1 asynchronously while the parser is
// consuming window k. The real parse fetches block i by index (verifying its file position),
// so parsing order, modal state and results are identical to the serial path.
// ---------------------------------------------------------------------------
// What the records of a block (or of the gap before it) do to the modal state: def says which
// variables of m they set, delta which coordinates they moved by the value in m (relative mode).  If
// mode_used, that holds only when the mode at the start was `relative`.  lost: variables made from
// others that were not set; h_is_w: geom_h is the geom_w of the start (a square without a width).
// shapes: at least so many.  ok = false: nothing is known.
struct StateStep { Modal m; uint32_t def = 0, delta = 0, lost = 0; uint64_t shapes = 0; bool ok = true, h_is_w = false, mode_used = false, relative = false; };
struct CblockRef { const uint8_t* src; uint64_t comp_type, uncomp_len, comp_len; const uint8_t* gap; size_t gap_len; };   // gap: the records since the block before

struct Parser;
class CblockSource {
public:
    CblockSource(std::vector<CblockRef> refs, db::CblockBackend be, db::NvcompStatus& st, db::CblockStats* stats = nullptr, size_t window_mb = 256)
        : refs_(std::move(refs)), be_(be), st_(st), stats_(stats) {
        const char* e = std::getenv("LDB_CBLOCK_BATCH_MB");
        size_t mb = e && *e ? (size_t)std::strtoull(e, nullptr, 10) : window_mb;
        window_bytes_ = std::max<size_t>(mb, 1) * 1024 * 1024;
        // GPU windows need nvCOMP's output alignment; it is fetched lazily (first GPU window)
        // so CPU-only decoding never creates a CUDA context.
    }
    ~CblockSource() { if (next_.valid()) next_.wait(); }

    // Pointer/length of decompressed block i, or nullptr if i does not match the scan
    // (caller then decodes inline). Throws nothing.
    bool get(size_t i, const uint8_t* src, uint64_t comp_len, uint64_t uncomp_len, const uint8_t*& p, size_t& n, std::shared_ptr<Parser>& done) {
        if (failed_ || i >= refs_.size()) return false;
        const CblockRef& r = refs_[i];
        if (r.src != src || r.comp_len != comp_len || r.uncomp_len != uncomp_len) { failed_ = true; return false; }
        if (!cur_ || i < cur_->first || i >= cur_->last) {
            const auto t0 = std::chrono::steady_clock::now();
            if (next_.valid()) {
                std::unique_ptr<Window> w = next_.get();
                if (w && i >= w->first && i < w->last) cur_ = std::move(w);
                else cur_ = decode(i);
            } else {
                cur_ = decode(i);
            }
            const double wms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (stats_) stats_->wait_ms += wms;
            db::cblock_stats_add_wait(wms);
            if (cur_->last < refs_.size()) {
                const size_t start = cur_->last;
                next_ = std::async(std::launch::async, [this, start]() { return decode(start); });
            }
        }
        const size_t k = i - cur_->first;
        if (!cur_->jobs[k].ok) return false;
        p = cur_->buf.p + cur_->jobs[k].out_off;
        n = (size_t)r.uncomp_len;
        if (k < cur_->ahead.size()) done = std::move(cur_->ahead[k]);
        return true;
    }
    size_t count() const { return refs_.size(); }
    struct Window {
        size_t first = 0, last = 0;
        std::vector<db::CblockJob> jobs;
        db::HostBuffer buf;
        std::vector<std::shared_ptr<Parser>> ahead;   // blocks decoded ahead of their turn; null: not possible
    };
    std::function<void(Window&, const std::vector<CblockRef>&)> ahead;   // fills Window::ahead (Ahead::run)

private:
    std::unique_ptr<Window> decode(size_t first) {
        std::unique_ptr<Window> w(new Window);
        w->first = first;
        bool big_block = false;
        const db::CblockBackend be = choose_backend(refs_.size() - first);
        size_t align = 8;
        if (be == db::CblockBackend::Gpu) {
            if (gpu_align_ == 0) gpu_align_ = db::cblock_output_alignment(st_);
            align = gpu_align_;
        }
        size_t off = 0, i = first;
        for (; i < refs_.size(); ++i) {
            const CblockRef& r = refs_[i];
            if (i > first && off + r.uncomp_len > window_bytes_) break;
            db::CblockJob j;
            j.src = r.src; j.comp_len = (size_t)r.comp_len; j.uncomp_len = (size_t)r.uncomp_len;
            j.comp_type = (uint8_t)r.comp_type;
            j.out_off = off;
            off += (size_t)r.uncomp_len;
            off = (off + align - 1) / align * align;
            w->jobs.push_back(j);
        }
        w->last = i;
        // The GPU inflates the blocks of a window side by side, one block per thread; a single
        // block is decoded serially at about 40 MB/s, a tenth of one CPU core.  A window made of
        // one oversized block (the 768 MB string table of a 35M-component lake: 18.7 s on the
        // GPU, 1.7 s on the CPU) therefore goes to the CPU.  LDB_CBLOCK_GPU_MAX_BLOCK_MB sets
        // the size (default 32).
        if (be == db::CblockBackend::Gpu) {
            static const size_t max_gpu = [] { const char* e = std::getenv("LDB_CBLOCK_GPU_MAX_BLOCK_MB");
                                               return (e && *e ? (size_t)std::strtoull(e, nullptr, 10) : (size_t)32) * 1024 * 1024; }();
            for (auto& j : w->jobs) if (j.uncomp_len > max_gpu) { big_block = true; break; }
        }
        const db::CblockBackend be_run = big_block ? db::CblockBackend::Cpu : be;
        w->buf.reserve(off, be_run == db::CblockBackend::Gpu);
        const auto t0 = std::chrono::steady_clock::now();
        db::decompress_cblock_batch(w->jobs, w->buf.p, be_run, st_, stats_);
        const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (const char* v = std::getenv("LDB_CBLOCK_VERBOSE")) if (v[0] >= '2') {
            size_t comp = 0; double maxr = 0;
            for (auto& j : w->jobs) { comp += j.comp_len; maxr = std::max(maxr, (double)j.uncomp_len / (double)std::max<size_t>(j.comp_len, 1)); }
            std::fprintf(stderr, "LDB_CBLOCK_WINDOW %zu..%zu %s out=%.1fMB in=%.1fMB ratio=%.1f maxratio=%.1f %.3fs %.0fMB/s\n", first, i,
                         db::cblock_backend_name(be_run), off / 1048576.0, comp / 1048576.0, (double)off / std::max<size_t>(comp, 1), maxr, s, off / 1048576.0 / std::max(s, 1e-9));
        }
        if (be_ == db::CblockBackend::Auto && st_.available && !big_block) {
            double& rate = (be == db::CblockBackend::Gpu) ? gpu_rate_ : cpu_rate_;
            rate = (double)off / std::max(s, 1e-9);           // bytes/s of decompressed output
        }
        ++windows_done_;
        if (ahead) ahead(*w, refs_);
        return w;
    }
    // auto: calibrate on the first two windows (CPU, then GPU) and keep the faster backend.
    // On GB10 the 20 Grace cores out-run nvCOMP for typical KLayout/OpenROAD CBLOCK sizes
    // (~1-2 MB, a few hundred per file); on machines/files where the GPU wins it is chosen.
    db::CblockBackend choose_backend(size_t nblocks) {
        if (be_ != db::CblockBackend::Auto || !st_.available) return db::resolve_backend(be_, nblocks, st_);
        if (windows_done_ == 0 || refs_.size() < 2) return db::CblockBackend::Cpu;
        if (windows_done_ == 1) return db::CblockBackend::Gpu;
        return gpu_rate_ > cpu_rate_ ? db::CblockBackend::Gpu : db::CblockBackend::Cpu;
    }
    std::vector<CblockRef> refs_;
    db::CblockBackend be_;
    db::NvcompStatus& st_;
    db::CblockStats* stats_ = nullptr;       // per-file statistics (Parser::cstats)
    size_t window_bytes_ = 0, gpu_align_ = 0;
    size_t windows_done_ = 0;
    double cpu_rate_ = 0.0, gpu_rate_ = 0.0;
    bool failed_ = false;
    std::unique_ptr<Window> cur_;
    std::future<std::unique_ptr<Window>> next_;
};

struct StreamHier {};                        // streaming parse met a PLACEMENT

struct Parser {
    LdbFile* f;
    bool scan_only = false;                  // CBLOCK pre-scan: decode records, emit nothing
    std::vector<CblockRef>* scan_refs = nullptr;
    CblockSource* src = nullptr;             // pre-decoded CBLOCKs (real parse)
    size_t top_cblock = 0;                   // index of the next top-level CBLOCK
    int cblock_depth = 0;
    std::vector<PCell> cells; long cur = -1;
    ldbstr::RadixTrie str_pool;
    NameTable cellnames, textstrings, propnames, propstrings;
    std::vector<PVal> prop_vals;
    std::vector<PProp> props;
    std::vector<PVal> topprop_vals;
    std::vector<PProp> topprops;             // file-level properties that may be S_TOP_CELL
    std::vector<PInstName> inst_name_props;  // lean placement names when !want_props && !geometry_only
    bool propnames_preloaded = false;
    uint32_t id_s_top_cell = 0, id_s_gds_prop = 0, id_def_comp_name = 0;
    uint32_t id_inst_name1 = 0, id_inst_name2 = 0, id_inst_name3 = 0, id_61 = 0;

    Parser() {
        cellnames.trie = &str_pool;
        textstrings.trie = &str_pool;
        propnames.trie = &str_pool;
        propstrings.trie = &str_pool;
        id_s_top_cell    = str_pool.intern("S_TOP_CELL");
        id_s_gds_prop    = str_pool.intern("S_GDS_PROPERTY");
        id_def_comp_name = str_pool.intern("DEF_COMPONENT");
        id_inst_name1    = str_pool.intern("INST_NAME");
        id_inst_name2    = str_pool.intern("inst_name");
        id_inst_name3    = str_pool.intern("instance_name");
        id_61            = str_pool.intern("61");
    }
    bool is_alt_inst_name_prop(uint32_t pid) const {
        return pid == id_def_comp_name || pid == id_inst_name1 || pid == id_inst_name2 || pid == id_inst_name3;
    }
    // Property association (31.8, 31.9): the closest preceding record other than PROPERTY, PAD,
    // CBLOCK (and XYABSOLUTE/XYRELATIVE). 0 file, 1 cell, 2 element, 3 placement, 4 CELLNAME,
    // 5 a record without properties in the model (other <name> records, XNAME, XELEMENT).
    int ptarget = 0; uint64_t ptarget_cellname = 0, last_cellname_ref = 0;
    Modal m;
    db::NvcompStatus nvst;
    size_t cblocks = 0, approximated = 0;
    std::set<std::pair<int, int>> approx_layers;   // (layer, datatype) with approximated shapes
    void note_approx() { ++approximated; approx_layers.insert({ (int)m.layer, (int)m.datatype }); }
    bool saw_end = false, want_props = false;
    bool keep_polys = false;                 // also store exact non-rectangle shapes (LdbCell::polys)
    bool keep_curves = false;                // MULTIGONs as they are (LdbCell::curves), nothing for them in the box view
    bool keep_texts = false;                 // store TEXT elements (LdbCell::texts)
    bool geometry_only = false;              // LDB_OPEN_GEOMETRY_ONLY: no properties at all
    double unit = 0;                         // START unit: grid steps per micron
    size_t last_inst_lo = 0, last_inst_hi = 0;
    int last_elem_kind = -1; size_t last_elem_lo = 0, last_elem_hi = 0;   // element a PROPERTY refers to
    std::vector<Rect> rects;                 // scratch
    std::vector<Pt> verts;             // scratch
    // Streaming mode (ldb_stream_boxes): boxes go straight to the callback, nothing is stored.
    // Valid for flat files only; a PLACEMENT aborts with StreamHier so the caller can fall back.
    ldb_box_cb stream_cb = nullptr;
    void* stream_ud = nullptr;
    size_t streamed = 0;
    // Streaming, a block decoded ahead of its turn: the boxes wait in runs of one layer.
    struct Run { int layer, dt; bool drop; std::vector<int32_t> xyxy; };
    LdbBoxRuns* runs_to = nullptr;
    std::vector<Run> runs;
    Run& run_of(int layer, int dt) {
        if (runs.empty() || runs.back().layer != layer || runs.back().dt != dt) runs.push_back({ layer, dt, runs_to->dropped(layer, dt), {} });
        return runs.back();
    }
    size_t skip = 0;                         // drop this many boxes first (re-decode of a dependent block)
    // Shape budget (LDB_MAX_SHAPES): boxes, kept polygons and texts one load may create with
    // repetitions expanded; a repetition bomb fails here before anything is allocated.
    uint64_t shape_budget = ldb_limits::max_shapes(), shapes = 0;
    // The shapes that all blocks of a window may still create, handed out a million at a time.
    struct Common {
        const uint64_t limit; std::atomic<uint64_t> used{0};
        explicit Common(uint64_t n) : limit(n) {}
        uint64_t left() const { const uint64_t u = used; return u < limit ? limit - u : 0; }
        void grant(uint64_t need, uint64_t& to) {
            const uint64_t q = std::max<uint64_t>(need, 1u << 20);
            if (used.fetch_add(q) + q <= limit) to += q; else used -= q;
        }
    };
    Common* common = nullptr;
    db::CblockStats cstats;                  // this file's CBLOCK statistics
    void charge(Reader& s, uint64_t per_position, const Repetition& rep) {
        if (scan_only || per_position == 0) return;
        const uint64_t n = rep.count();
        if (common && n > (shape_budget - shapes) / per_position && n <= common->left() / per_position) common->grant(per_position * n, shape_budget);
        if (n > (shape_budget - shapes) / per_position)
            s.fail("shape budget exceeded: " + std::to_string(per_position) + " x " + std::to_string(n) +
                   " repeated shapes after " + std::to_string(shapes) + " (limit " + std::to_string(shape_budget) +
                   ", raise LDB_MAX_SHAPES)");
        shapes += per_position * n;
    }
    // The offsets of a repetition added to [x1,x2]x[y1,y2] must stay in int64.
    static void rep_range(Reader& s, const Repetition& rep, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        int64_t lox = 0, hix = 0, loy = 0, hiy = 0;
        if (rep.regular) {
            for (int64_t c : { (int64_t)0, rep.cols - 1 })
                for (int64_t r : { (int64_t)0, rep.rows - 1 }) {
                    const int64_t ox = c * rep.dx + r * rep.rdx, oy = c * rep.dy + r * rep.rdy;   // checked at read
                    lox = std::min(lox, ox); hix = std::max(hix, ox); loy = std::min(loy, oy); hiy = std::max(hiy, oy);
                }
        } else {
            for (auto& o : rep.offs) { lox = std::min(lox, o.x); hix = std::max(hix, o.x); loy = std::min(loy, o.y); hiy = std::max(hiy, o.y); }
        }
        (void)s.add(std::min(x1, x2), lox); (void)s.add(std::max(x1, x2), hix);
        (void)s.add(std::min(y1, y2), loy); (void)s.add(std::max(y1, y2), hiy);
    }

    // --- speculative decoding (see the header comment) ---------------------------
    struct Dependent {};
    enum : uint32_t {
        D_REL = 1u << 0, D_GX = 1u << 1, D_GY = 1u << 2, D_PX = 1u << 3, D_PY = 1u << 4,
        D_LAYER = 1u << 5, D_DT = 1u << 6, D_GW = 1u << 7, D_GH = 1u << 8, D_HW = 1u << 9,
        D_EXT = 1u << 10, D_CT = 1u << 11, D_RAD = 1u << 12, D_PCELL = 1u << 13, D_REP = 1u << 14,
        D_PPTS = 1u << 15, D_HPTS = 1u << 16,
        D_CELL_RESET = D_REL | D_GX | D_GY | D_PX | D_PY   // what a CELL record defines
    };
    bool track = false;
    uint32_t def = 0;                        // modal variables defined so far (track mode)
    void use(uint32_t b) const { if (track && (def & b) != b) throw Dependent{}; }
    void set(uint32_t b) { def |= b; lost &= ~b; if (b & D_GH) h_is_w = false; }
    // State pass (state_step): a variable that is only used does not matter, one that goes into the
    // value of another, or into how a record is read, does.
    bool state_only = false, rel_used = false, h_is_w = false; uint32_t delta = 0, lost = 0;
    void derive(uint32_t b) {
        if (state_only && (def & b) != b) throw Dependent{};
    }
    // set(b), a value made from the variables `from`
    void set_from(uint32_t b, uint32_t from) {
        if (state_only && (def & from) != from) { lost |= b; def &= ~b; h_is_w = h_is_w || b == D_GH; } else set(b);
    }

    static const Repetition& single() { static const Repetition one; return one; }

    // --- geometry sinks ----------------------------------------------------
    size_t boxes_added = 0;                  // model mode: boxes stored (before any low-memory encoding)
    long le_cell = -1; int le_layer = 0, le_dt = 0; ldb_extent_t* le_ptr = nullptr;
    static bool layer_wanted(int layer, int dt) {
        // read once, also when blocks are decoded in threads
        static const std::pair<bool, std::vector<std::pair<int,int>>> only = [] {
            bool on = false; std::vector<std::pair<int,int>> wl;
            const char* e = std::getenv("HIERBOOL_ONLY_LAYERS");
            if (e && *e) {
                on = true;
                std::string s(e);
                for (size_t p=0; p<s.size();) { size_t q=s.find(',',p); if(q==std::string::npos) q=s.size(); int l=0,d=0; if(std::sscanf(s.substr(p,q-p).c_str(),"%d:%d",&l,&d)==2) wl.push_back({l,d}); p=q+1; }
            }
            return std::make_pair(on, wl);
        }();
        if (!only.first) return true;
        for (auto &p : only.second) if (p.first==layer && p.second==dt) return true;
        return false;
    }
    void add_box(uint64_t layer, uint64_t dt, int kind, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        if (!layer_wanted((int)layer, (int)dt)) return;
        if (part && runs_to) {
            ++streamed;
            if (x1 == x2 || y1 == y2) return;                   // no area: nothing for a layer of boxes
            Run& r = run_of((int)layer, (int)dt);
            if (r.drop) return;
            const int64_t b[4] = { std::min(x1, x2), std::min(y1, y2), std::max(x1, x2), std::max(y1, y2) };
            if (std::min(b[0], b[1]) < -INT32_MAX || std::max(b[2], b[3]) > INT32_MAX) throw Dependent{};   // reported in its turn
            if (r.xyxy.size() + 4 > r.xyxy.capacity()) r.xyxy.reserve(std::max<size_t>(1024, 2 * r.xyxy.capacity()));
            for (int64_t v : b) r.xyxy.push_back((int32_t)v);
            return;
        }
        if (stream_cb) {
            if (skip) { --skip; return; }
            stream_cb(stream_ud, "", (int)layer, (int)dt, kind, std::min(x1, x2), std::min(y1, y2), std::max(x1, x2), std::max(y1, y2));
            ++streamed;
            return;
        }
        LdbCell& c = cells[(size_t)cur].cell;
        LdbBoxElem be; be.layer = (int)layer; be.datatype = (int)dt; be.kind = kind;
        be.x1 = std::min(x1, x2); be.x2 = std::max(x1, x2); be.y1 = std::min(y1, y2); be.y2 = std::max(y1, y2);
        c.boxes.push_back(be);
        ++boxes_added;
        // consecutive boxes are mostly on one layer: remember the last layer_ext entry
        // (std::map nodes are stable) instead of a map lookup per box
        if (le_cell != cur || le_layer != be.layer || le_dt != be.datatype) {
            le_ptr = &c.layer_ext[std::make_pair(be.layer, be.datatype)];
            le_cell = cur; le_layer = be.layer; le_dt = be.datatype;
        }
        ldb_extent_t& le = *le_ptr;
        ldb_extent_add_point(le, be.x1, be.y1); ldb_extent_add_point(le, be.x2, be.y2);
        ldb_extent_add_point(c.cell_ext, be.x1, be.y1); ldb_extent_add_point(c.cell_ext, be.x2, be.y2);
        if (low_memory && c.boxes.size() >= 65536) {
            ldb_low_memory_cell(c, (size_t)cur, low_memory_threshold);
            c.boxes.reserve(65536);                 // a large cell: the next ones will fill it again
        }
    }
    void emit(Reader& s, const Repetition& rep, int kind, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        if (scan_only) return;
        if (cur < 0) s.fail("geometry outside a cell");
        charge(s, 1, rep);
        rep_range(s, rep, x1, y1, x2, y2);
        rep.for_each([&](int64_t ox, int64_t oy) { add_box(m.layer, m.datatype, kind, x1 + ox, y1 + oy, x2 + ox, y2 + oy); });
    }
    void emit_rects(Reader& s, const Repetition& rep, int kind) {
        if (scan_only) return;
        if (cur < 0) s.fail("geometry outside a cell");
        charge(s, rects.size(), rep);
        if (!rects.empty()) {
            int64_t x1 = rects[0][0], y1 = rects[0][1], x2 = rects[0][2], y2 = rects[0][3];
            for (auto& r : rects) { x1 = std::min({ x1, r[0], r[2] }); x2 = std::max({ x2, r[0], r[2] }); y1 = std::min({ y1, r[1], r[3] }); y2 = std::max({ y2, r[1], r[3] }); }
            rep_range(s, rep, x1, y1, x2, y2);
        }
        rep.for_each([&](int64_t ox, int64_t oy) {
            for (auto& r : rects) add_box(m.layer, m.datatype, kind, r[0] + ox, r[1] + oy, r[2] + ox, r[3] + oy);
        });
    }
    void emit_bbox_of(Reader& s, const Repetition& rep, int kind, const std::vector<Pt>& v, int64_t grow) {
        if (v.empty()) return;
        int64_t x1 = v[0].x, x2 = v[0].x, y1 = v[0].y, y2 = v[0].y;
        for (auto& q : v) { x1 = std::min(x1, q.x); x2 = std::max(x2, q.x); y1 = std::min(y1, q.y); y2 = std::max(y2, q.y); }
        note_approx();
        emit(s, rep, kind, x1 - grow, y1 - grow, x2 + grow, y2 + grow);
    }

    // Exact shape for the model: `verts` as a polygon (kind 0) or path centreline (kind 1).
    void keep_poly(Reader& s, const Repetition& rep, int kind, int64_t hw = 0) {
        if (!keep_polys || stream_cb || scan_only || cur < 0) return;
        charge(s, 1, rep);
        if (!verts.empty()) {
            int64_t x1 = verts[0].x, y1 = verts[0].y, x2 = x1, y2 = y1;
            for (auto& q : verts) { x1 = std::min(x1, q.x); x2 = std::max(x2, q.x); y1 = std::min(y1, q.y); y2 = std::max(y2, q.y); }
            rep_range(s, rep, x1, y1, x2, y2);
        }
        LdbCell& c = cells[(size_t)cur].cell;
        c.polys_extra = true;
        rep.for_each([&](int64_t ox, int64_t oy) {
            LdbPolyElem pe; pe.layer = (int)m.layer; pe.datatype = (int)m.datatype; pe.kind = kind;
            pe.pts.reserve(verts.size());
            for (auto& q : verts) pe.pts.push_back({ q.x + ox, q.y + oy });
            if (kind == 1) { pe.width = 2 * hw; pe.pathtype = 4; pe.ext_begin = m.ext_start; pe.ext_end = m.ext_end; }
            c.polys.push_back(std::move(pe));
        });
    }

    // Fill `verts` (a closed polygon) as rectangles.
    void emit_polygon(Reader& s, const Repetition& rep) {
        if (scan_only) return;
        keep_poly(s, rep, 0);
        rects.clear();
        if (is_manhattan(verts)) fracture_manhattan(verts, rects);
        else { fracture_general(verts, rects); note_approx(); }
        emit_rects(s, rep, 0);
    }

    // --- common element fields -----------------------------------------------
    // X = bit 4, Y = bit 3. bx/by: tracking bits of x and y (0 = not tracked: text).
    void read_xy(Reader& s, uint8_t info, int64_t& x, int64_t& y, uint32_t bx = D_GX, uint32_t by = D_GY) {
        coord(s, (info & 0x10) != 0, x, bx);
        coord(s, (info & 0x08) != 0, y, by);
    }
    void coord(Reader& s, bool present, int64_t& v, uint32_t b) {
        if (!present) { if (b) use(b); return; }
        const int64_t d = s.sint();
        if (b) { use(D_REL); if (!(def & D_REL)) rel_used = true; if (m.relative) use(b);
                 if (state_only && m.relative && !(def & b)) { delta |= b; v = s.add(v, d); return; }
                 delta &= ~b; set(b); }
        v = m.relative ? s.add(v, d) : d;
    }
    void modal_u(Reader& s, bool present, uint64_t& v, uint32_t b) {
        if (present) { v = s.uint_(); set(b); } else use(b);
    }
    void modal_i(Reader& s, bool present, int64_t& v, uint32_t b) {
        if (present) { v = s.u63(); set(b); } else use(b);
    }
    void read_layer(Reader& s, uint8_t info) {                         // L = bit 0, D = bit 1
        if (info & 0x01) { m.layer = (uint64_t)s.int31(); set(D_LAYER); } else use(D_LAYER);
        if (info & 0x02) { m.datatype = (uint64_t)s.int31(); set(D_DT); } else use(D_DT);
    }
    void read_rep_into(Reader& s) {
        if (s.off < s.n && s.p[s.off] == 0) { use(D_REP); s.uint_(); return; }   // type 0: reuse the modal one
        read_repetition(s, m.rep.set()); set(D_REP);
    }
    const Repetition& read_rep(Reader& s, uint8_t info) {              // R = bit 2
        if (!(info & 0x04)) { if (state_only) ++shapes; return single(); }
        read_rep_into(s); if (state_only) shapes += std::min(m.rep.get().count(), (uint64_t)1 << 40);
        return m.rep;
    }

    // --- records -------------------------------------------------------------
    // LDB_OPEN_LOW_MEMORY: a cell is complete when the next CELL (or END) record comes, so it is
    // put into its low-memory form then (ldb_low_memory_cell), not after the whole file.
    bool low_memory = false;
    uint64_t low_memory_threshold = 0;
    void cell_done() {
        if (!low_memory || scan_only || stream_cb || runs_to || cur < 0) return;
        ldb_low_memory_cell(cells[(size_t)cur].cell, (size_t)cur, low_memory_threshold);
    }
    void start_cell(const CellRef& id) {
        cell_done();
        PCell pc; pc.id = id; cells.push_back(std::move(pc));
        cur = (long)cells.size() - 1; m.reset_for_cell(); set(D_CELL_RESET);
    }

    void placement(Reader& s, bool general) {
        if (stream_cb && !scan_only) throw StreamHier{};
        if (part && runs_to) throw Dependent{};
        if (cur < 0 && !scan_only) s.fail("PLACEMENT outside a cell");
        uint8_t info = s.u8();
        if (info & 0x80) {
            m.place_cell = CellRef();
            if (info & 0x40) { m.place_cell.by_number = true; m.place_cell.number = s.uint_(); }
            else m.place_cell.name = CellName(s.str());
            set(D_PCELL);
        } else use(D_PCELL);
        double mag = 1.0, angle;
        if (general) {
            if (info & 0x04) mag = s.real();
            angle = (info & 0x02) ? s.real() : 0.0;
            if (!(mag > 0) || !std::isfinite(mag) || !std::isfinite(angle)) s.fail("PLACEMENT with an invalid magnification or angle");
        }
        else angle = 90.0 * ((info >> 1) & 3);
        coord(s, (info & 0x20) != 0, m.place_x, D_PX);
        coord(s, (info & 0x10) != 0, m.place_y, D_PY);
        const Repetition* rep = &single();
        if (info & 0x08) { read_rep_into(s); rep = &m.rep.get(); }
        if (scan_only) return;
        if (!rep->regular) charge(s, 1, *rep);
        last_inst_lo = cells[(size_t)cur].insts.size();
        struct SetHi { Parser* p; ~SetHi() { p->last_inst_hi = p->cells[(size_t)p->cur].insts.size(); } } set_hi{ this };
        PInst pi; pi.ref = m.place_cell;
        pi.tr.mag = mag; pi.tr.angle_deg = angle; pi.tr.mirror_x = (info & 0x01) ? 1 : 0;
        auto& insts = cells[(size_t)cur].insts;
        if (rep->regular) {
            pi.tr.ox = m.place_x; pi.tr.oy = m.place_y;
            pi.tr.cols = rep->cols; pi.tr.rows = rep->rows;
            pi.tr.dx = rep->dx; pi.tr.dy = rep->dy; pi.tr.row_dx = rep->rdx; pi.tr.row_dy = rep->rdy;
            insts.push_back(pi);
        } else {
            for (auto& o : rep->offs) { pi.tr.ox = m.place_x + o.x; pi.tr.oy = m.place_y + o.y; insts.push_back(pi); }
        }
    }

    void text(Reader& s) {
        uint8_t info = s.u8();
        const bool store = keep_texts && !stream_cb && !scan_only && cur >= 0;
        if (info & 0x40) {
            if (info & 0x20) { m.text_by_ref = true; m.text_ref = s.uint_(); }
            else if (store) { m.text_by_ref = false; m.text_str = s.str(); }
            else s.skip_str();
        }
        if (info & 0x01) m.textlayer = (uint64_t)s.int31();
        if (info & 0x02) m.texttype = (uint64_t)s.int31();
        read_xy(s, info, m.text_x, m.text_y, 0, 0);        // texts carry no area: not tracked
        const Repetition* rep = &single();
        if (info & 0x04) {                                  // a new repetition is modal for shapes too
            const bool reuse = s.off < s.n && s.p[s.off] == 0;
            if (reuse) s.uint_(); else { read_repetition(s, m.rep.set()); set(D_REP); }
            rep = &m.rep.get();
        }
        if (!store) return;
        charge(s, 1, *rep);
        rep_range(s, *rep, m.text_x, m.text_y, m.text_x, m.text_y);
        PCell& pc = cells[(size_t)cur];
        rep->for_each([&](int64_t ox, int64_t oy) {
            LdbTextElem t; t.layer = (int)m.textlayer; t.texttype = (int)m.texttype; t.x = m.text_x + ox; t.y = m.text_y + oy;
            if (m.text_by_ref) pc.text_refs.push_back({ pc.cell.texts.size(), m.text_ref }); else t.str = m.text_str;
            pc.cell.texts.push_back(std::move(t));
        });
    }

    void rectangle(Reader& s) {
        uint8_t info = s.u8();
        read_layer(s, info);
        if ((info & 0x80) && (info & 0x20)) s.fail("RECTANGLE with S = 1 and H = 1");   // 25.7
        modal_i(s, (info & 0x40) != 0, m.geom_w, D_GW);
        if (info & 0x80) { m.geom_h = m.geom_w; set_from(D_GH, D_GW); }           // square
        else modal_i(s, (info & 0x20) != 0, m.geom_h, D_GH);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        emit(s, rep, 2, m.geom_x, m.geom_y, s.add(m.geom_x, m.geom_w), s.add(m.geom_y, m.geom_h));
        if (part && (state_only || runs_to) && !top_hook) like_the_last(s);
    }

    // The RECTANGLEs that follow and have nothing but a position: all else as in the one before.
    // Fill and vias come as millions of these records, 2 to 8 bytes each.  Does what rectangle()
    // does for them, and leaves to it any record that is different, near the end of the block,
    // far out, or over the shape budget.
    void like_the_last(Reader& s) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        constexpr uint32_t all = D_REL | D_GX | D_GY | D_LAYER | D_DT | D_GW | D_GH;
        constexpr int64_t far = (int64_t)1 << 60;
        if (state_only ? !((def & D_REL) || rel_used) : (track && (def & all) != all)) return;
        const int64_t w = m.geom_w, h = m.geom_h; Run* run = nullptr;
        int64_t lo = -far, hx = far, hy = far; uint64_t most = UINT64_MAX;
        if (!state_only) {
            if (w <= 0 || h <= 0 || w > INT32_MAX || h > INT32_MAX || !layer_wanted((int)m.layer, (int)m.datatype)) return;
            run = &run_of((int)m.layer, (int)m.datatype); lo = -INT32_MAX; hx = INT32_MAX - w; hy = INT32_MAX - h; most = shape_budget - shapes;
        }
        // an unsigned integer of up to 8 bytes; 0 bytes: longer
        auto number = [](const uint8_t* q, uint64_t& v) -> size_t {
            uint64_t b; std::memcpy(&b, q, 8);
            const uint64_t end = ~b & 0x8080808080808080ull; if (!end) return 0;
            b &= (end ^ (end - 1)) & 0x7f7f7f7f7f7f7f7full;            // the bytes up to the first without a high bit
            b = (b & 0x007f007f007f007full) | ((b & 0x7f007f007f007f00ull) >> 1);
            b = (b & 0x00003fff00003fffull) | ((b & 0x3fff00003fff0000ull) >> 2);
            v = (b & 0x000000000fffffffull) | ((b & 0x0fffffff00000000ull) >> 4);
            return (size_t)__builtin_ctzll(end) / 8 + 1;
        };
        const uint8_t* q = s.p + s.off; const uint8_t* const last = s.n >= 18 ? s.p + s.n - 18 : s.p;    // two octets and two numbers
        const bool rel = m.relative, keep = run && !run->drop;
        int64_t x = m.geom_x, y = m.geom_y; uint64_t n = 0; unsigned met = 0;
        int32_t buf[4 * 512]; size_t nb = 0;
        auto flush = [&] {
            auto& v = run->xyxy; if (v.capacity() - v.size() < nb) v.reserve(std::max<size_t>(v.size() + nb, 2 * v.capacity()));
            v.insert(v.end(), buf, buf + nb); nb = 0;
        };
        while (q < last && q[0] == 20 && !(q[1] & ~0x18u) && n < most) {
            const uint8_t* e = q + 2; int64_t nx = x, ny = y; uint64_t u = 0; size_t k;
            auto moved = [&](int64_t v) { const int64_t d = (int64_t)(u >> 1), t = (u & 1) ? -d : d; return rel ? v + t : t; };
            if (q[1] & 0x10) { if (!(k = number(e, u))) break; e += k; nx = moved(x); }
            if (q[1] & 0x08) { if (!(k = number(e, u))) break; e += k; ny = moved(y); }
            if (nx < lo || ny < lo || nx > hx || ny > hy) break;
            x = nx; y = ny; met |= q[1]; q = e; ++n;
            if (keep) {
                buf[nb] = (int32_t)x; buf[nb + 1] = (int32_t)y; buf[nb + 2] = (int32_t)(x + w); buf[nb + 3] = (int32_t)(y + h);
                if ((nb += 4) == sizeof buf / sizeof *buf) flush();
            }
        }
        if (!n) return;
        if (nb) flush();
        s.off = (size_t)(q - s.p); m.geom_x = x; m.geom_y = y; shapes += n;
        if (!state_only) { streamed += n; return; }
        for (const uint32_t b : { (uint32_t)D_GX, (uint32_t)D_GY }) {                     // as coord()
            if (!(met & (b == D_GX ? 0x10u : 0x08u))) continue;
            if (rel && !(def & b)) delta |= b; else { delta &= ~b; set(b); }
        }
#else
        (void)s;
#endif
    }

    void polygon(Reader& s) {
        uint8_t info = s.u8();
        read_layer(s, info);
        if (info & 0x20) { read_point_list(s, true, m.polygon_pts.set()); set(D_PPTS); } else use(D_PPTS);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        verts.clear(); verts.push_back({ m.geom_x, m.geom_y });
        for (auto& q : m.polygon_pts.get()) verts.push_back({ s.add(m.geom_x, q.x), s.add(m.geom_y, q.y) });
        emit_polygon(s, rep);
    }

    void path(Reader& s) {
        uint8_t info = s.u8();
        read_layer(s, info);
        modal_i(s, (info & 0x40) != 0, m.half_width, D_HW);
        if (!(info & 0x80)) use(D_EXT);
        if (info & 0x80) {
            uint64_t scheme = s.uint_(); uint32_t from = 0;
            if (((scheme >> 2) & 3) == 0 || (scheme & 3) == 0) { use(D_EXT); from |= D_EXT; }
            if (((scheme >> 2) & 3) == 2 || (scheme & 3) == 2) { use(D_HW); from |= D_HW; }
            set_from(D_EXT, from);
            auto ext = [&](unsigned code, int64_t& v) {
                if (code == 1) v = 0; else if (code == 2) v = m.half_width; else if (code == 3) v = s.sint();
            };
            ext((unsigned)((scheme >> 2) & 3), m.ext_start);
            ext((unsigned)(scheme & 3), m.ext_end);
        }
        if (info & 0x20) { read_point_list(s, false, m.path_pts.set()); set(D_HPTS); } else use(D_HPTS);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        const int64_t hw = m.half_width;
        if (m.path_pts.get().empty()) return;
        verts.clear(); verts.push_back({ m.geom_x, m.geom_y });
        for (auto& q : m.path_pts.get()) verts.push_back({ s.add(m.geom_x, q.x), s.add(m.geom_y, q.y) });
        keep_poly(s, rep, 1, hw);                       // exact path, zero-width centrelines included
        if (hw == 0) return;                         // no area: no boxes
        rects.clear();
        if (!path_to_rects(verts, hw, m.ext_start, m.ext_end, rects)) {             // any-angle: outline box
            int64_t x1, y1, x2, y2;
            if (ldbgeom::path_bbox(verts, hw, m.ext_start, m.ext_end, x1, y1, x2, y2)) { note_approx(); emit(s, rep, 1, x1, y1, x2, y2); }
            return;
        }
        emit_rects(s, rep, 1);
    }

    void trapezoid(Reader& s, uint8_t id) {
        uint8_t info = s.u8();
        read_layer(s, info);
        modal_i(s, (info & 0x40) != 0, m.geom_w, D_GW);
        modal_i(s, (info & 0x20) != 0, m.geom_h, D_GH);
        int64_t da = (id == 23 || id == 24) ? s.sint() : 0;
        int64_t db_ = (id == 23 || id == 25) ? s.sint() : 0;
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        const int64_t x = m.geom_x, y = m.geom_y, w = m.geom_w, h = m.geom_h;
        if (da == 0 && db_ == 0) { emit(s, rep, 2, x, y, x + w, y + h); return; }   // a rectangle
        // Horizontal: delta-a = x(top left) - x(bottom left),
        //             delta-b = x(top right) - x(bottom right).
        // Vertical:   delta-a = y(bottom left) - y(bottom right),
        //             delta-b = y(top left) - y(top right).
        verts.clear();
        if (!(info & 0x80)) {       // horizontal: parallel sides at y and y + h
            verts.push_back({ x + std::max<int64_t>(-da, 0), y });
            verts.push_back({ x + w - std::max<int64_t>(db_, 0), y });
            verts.push_back({ x + w + std::min<int64_t>(db_, 0), y + h });
            verts.push_back({ x + std::max<int64_t>(da, 0), y + h });
        } else {                    // vertical: parallel sides at x and x + w
            verts.push_back({ x, y + std::max<int64_t>(da, 0) });
            verts.push_back({ x + w, y + std::max<int64_t>(-da, 0) });
            verts.push_back({ x + w, y + h - std::max<int64_t>(db_, 0) });
            verts.push_back({ x, y + h + std::min<int64_t>(db_, 0) });
        }
        emit_polygon(s, rep);
    }

    void ctrapezoid(Reader& s) {
        uint8_t info = s.u8();
        read_layer(s, info);
        modal_u(s, (info & 0x80) != 0, m.ctrap_type, D_CT);
        derive(D_CT);
        const uint64_t t = m.ctrap_type;
        if (t > 25) s.fail("invalid CTRAPEZOID type " + std::to_string(t));
        const oasis_codec::CtrapRule cr = oasis_codec::ctrap_rule(t);      // 29.6
        const bool no_h = cr.no_h, no_w = cr.no_w;
        if (no_h && (info & 0x20)) s.fail("CTRAPEZOID type " + std::to_string(t) + " with H = 1");
        if (no_w && (info & 0x40)) s.fail("CTRAPEZOID type " + std::to_string(t) + " with W = 1");
        if (!no_w) modal_i(s, (info & 0x40) != 0, m.geom_w, D_GW);
        if (!no_h) modal_i(s, (info & 0x20) != 0, m.geom_h, D_GH);
        derive((no_w ? 0 : D_GW) | (no_h ? 0 : D_GH));
        oasis_codec::ctrap_implied_box(t, m.geom_w, m.geom_h);           // 29.7
        set(D_GW | D_GH);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        const int64_t x = m.geom_x, y = m.geom_y, w = m.geom_w, h = m.geom_h;
        // 29.8: shape constraints.
        if (!oasis_codec::ctrap_consistent(t, w, h))
            s.fail("CTRAPEZOID type " + std::to_string(t) + " with inconsistent width/height");
        if (t == 24 || t == 25) { emit(s, rep, 2, x, y, x + w, y + h); return; }    // rectangle / square
        int64_t V[4][2];
        oasis_codec::ctrap_vertices(t, w, h, V);
        verts.clear();
        for (int i = 0; i < 4; ++i) {
            const Pt q{ x + V[i][0], y + V[i][1] };
            if (verts.empty() || verts.back().x != q.x || verts.back().y != q.y) verts.push_back(q);
        }
        emit_polygon(s, rep);
    }

    void circle(Reader& s) {
        uint8_t info = s.u8();
        read_layer(s, info);
        modal_i(s, (info & 0x20) != 0, m.radius, D_RAD);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        if (scan_only || m.radius <= 0) return;
        verts.clear();
        for (int i = 0; i < 64; ++i) {
            const double a = 2.0 * M_PI * i / 64.0;
            verts.push_back({ m.geom_x + (int64_t)std::llround((double)m.radius * std::cos(a)),
                              m.geom_y + (int64_t)std::llround((double)m.radius * std::sin(a)) });
        }
        emit_polygon(s, rep);
    }

    multigon::Shape mg_shape;                // scratch
    std::vector<std::vector<Pt>> mg_polys;
    void curves(Reader& s) {                                            // MULTIGON
        const uint8_t info = s.u8();
        if (info & 0xe0) s.fail("MULTIGON info-byte with reserved bits");
        if (track || state_only) throw Dependent{};     // its modal variables are not tracked
        read_layer(s, info);
        multigon::read(s, m.mg, mg_shape);
        read_xy(s, info, m.geom_x, m.geom_y);
        const Repetition& rep = read_rep(s, info);
        if (scan_only) return;
        if (cur < 0) s.fail("geometry outside a cell");
        if (keep_curves) {
            charge(s, 1, rep);
            rep_range(s, rep, m.geom_x, m.geom_y, m.geom_x, m.geom_y);
            cells[(size_t)cur].cell.curves.push_back({ (int)m.layer, (int)m.datatype, m.geom_x, m.geom_y, rep, mg_shape });
            return;
        }
        const std::string err = multigon::polygons(mg_shape, multigon::tolerance(), mg_polys);
        if (!err.empty()) s.fail(err);
        for (auto& p : mg_polys) {
            verts.clear();
            for (auto& q : p) verts.push_back({ s.add(m.geom_x, q.x), s.add(m.geom_y, q.y) });
            emit_polygon(s, rep);
        }
    }

    void property(Reader& s) {
        uint8_t info = s.u8();
        const bool fileprop = ptarget == 0 && !scan_only;
        const bool skip_vals = (geometry_only || scan_only) && !fileprop;
        if (info & 0x04) {
            m.prop_by_number = (info & 0x02) != 0;
            if (m.prop_by_number) m.prop_number = s.uint_();
            else if (skip_vals) { s.skip_str(); m.prop_name_id = 0; }
            else m.prop_name_id = str_pool.intern(s.str_view());
        }
        // file-level properties are always read in full: S_TOP_CELL declares the tops
        if (!(info & 0x08) && skip_vals) {
            // the values are never stored: read past them (same checks, no strings built)
            uint64_t count = info >> 4; if (count == 15) count = s.uint_();
            m.values.clear();
            for (uint64_t i = 0; i < count; ++i) {
                uint64_t t = s.uint_();
                if (t <= 7) (void)s.real_of(t);
                else if (t == 8) (void)s.uint_();
                else if (t == 9) (void)s.sint();
                else if (t <= 12) s.skip_str();
                else if (t <= 15) (void)s.uint_();
                else s.fail("invalid property value type " + std::to_string(t));
            }
        } else if (!(info & 0x08)) {
            uint64_t count = info >> 4; if (count == 15) count = s.uint_();
            m.values.clear();
            // When !want_props && !fileprop, we only care about S_GDS_PROPERTY [61, name] or
            // DEF_COMPONENT / INST_NAME [name]. Avoid interning huge inline strings (e.g. DEF/LEF
            // clauses on non-placement targets or DEF_COMP) into str_pool unless needed; note that
            // OASIS modal values could theoretically be reused by record 29 on a later placement,
            // except when the property name is already known not to be an instance-name property!
            uint32_t known_pid = 0;
            const bool name_known = !m.prop_by_number ? (known_pid = m.prop_name_id, true)
                                                      : propnames.find_id(m.prop_number, known_pid);
            const bool can_drop_inline = !want_props && !fileprop && name_known &&
                                         known_pid != id_s_gds_prop && !is_alt_inst_name_prop(known_pid);
            for (uint64_t i = 0; i < count; ++i) {
                uint64_t t = s.uint_();
                uint8_t by_number = 0; uint64_t number = 0; uint32_t sid = 0;
                char buf[64];
                if (t <= 7) {
                    const double rv = s.real_of(t);
                    if (!can_drop_inline) { int n = snprintf(buf, sizeof(buf), "%.17g", rv); sid = str_pool.intern(buf, (size_t)std::max(0, n)); }
                } else if (t == 8) {
                    const uint64_t uv = s.uint_();
                    if (!can_drop_inline) { int n = snprintf(buf, sizeof(buf), "%llu", (unsigned long long)uv); sid = str_pool.intern(buf, (size_t)std::max(0, n)); }
                } else if (t == 9) {
                    const int64_t iv = s.sint();
                    if (!can_drop_inline) { int n = snprintf(buf, sizeof(buf), "%lld", (long long)iv); sid = str_pool.intern(buf, (size_t)std::max(0, n)); }
                } else if (t <= 12) {
                    if (can_drop_inline) s.skip_str();
                    else sid = str_pool.intern(s.str_view());
                } else if (t <= 15) {
                    by_number = 1; number = s.uint_();
                } else s.fail("invalid property value type " + std::to_string(t));
                if (!can_drop_inline) m.values.push_back(PVal{ number, sid, by_number, (uint8_t)t });
            }
        }
        record_property();
    }
    // PROPERTY records whose values are not stored: a data lake has several for each placement, more
    // records than all the rest.  Read in one loop; a record that is not plain
    // (a name or number of ten bytes, a real, the end of the data) is left to property().
    // Starts at the record; false: nothing read.
    bool skip_properties(Reader& s) {
        if (!(geometry_only || scan_only) || ptarget == 0 || (top_hook && cblock_depth == 0)) return false;
        const uint8_t *p = s.p + s.off, *const e = s.p + s.n;
        auto u = [e](const uint8_t*& q, uint64_t& v) {
            v = 0;
            for (unsigned sh = 0; q < e && sh < 63; sh += 7) { const uint8_t b = *q++; v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) return true; }
            return false;
        };
        for (; p < e; ) {
            if (*p == 29) { ++p; continue; }
            if (*p != 28 || e - p < 2) break;
            const uint8_t* q = p + 1; const uint8_t info = *q++; uint64_t name = 0, t, v, count = info >> 4; bool plain = true;
            if (info & 0x04) { if (!(info & 0x02) || !u(q, name)) break; }
            if (!(info & 0x08)) {
                if (count == 15 && !u(q, count)) break;
                for (; plain && count; --count) {
                    plain = u(q, t) && t >= 8 && t <= 15 && u(q, v);
                    if (plain && t >= 10 && t <= 12) { plain = v <= (uint64_t)(e - q); if (plain) q += v; }
                }
                if (!plain) break;
            }
            if (info & 0x04) { m.prop_by_number = true; m.prop_number = name; }
            p = q;
        }
        const bool any = p != s.p + s.off;
        s.off = (size_t)(p - s.p);
        return any;
    }
    // PROPSTRING records of which none is kept (70 million in a data lake), in one loop.
    bool skip_strings(Reader& s) {
        if (!state_only && (!propstrings.lean || propstrings.size() < 4096)) return false;
        const bool some = !state_only && propstrings.has_wanted;
        const uint8_t *const p0 = s.p + s.off, *p = p0, *const e = s.p + s.n;
        auto u = [e](const uint8_t*& q, uint64_t& v) {
            v = 0;
            for (unsigned sh = 0; q < e && sh < 63; sh += 7) { const uint8_t b = *q++; v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) return true; }
            return false;
        };
        for (; p < e && (*p == 9 || *p == 10); ) {
            const uint8_t* q = p + 1; uint64_t n;
            if (!u(q, n) || n > (uint64_t)(e - q)) break;
            q += n;
            if (*p == 10) { if (!u(q, n) || (some && propstrings.is_wanted(n))) break; }
            else { if (some && propstrings.is_wanted(propstrings.next_implicit)) break; ++propstrings.next_implicit; }
            p = q;
        }
        s.off = (size_t)(p - s.p);
        return p != p0;
    }
    void record_property() {
        // S_TOP_CELL (file level) in every mode; its name and value may be reference numbers
        if (ptarget == 0 && !scan_only && (m.prop_by_number || m.prop_name_id == id_s_top_cell)) {
            uint32_t known_pid = 0;
            const bool skip_top = m.prop_by_number && propnames.find_id(m.prop_number, known_pid) && known_pid != id_s_top_cell;
            if (!skip_top) {
                const uint32_t vlo = (uint32_t)topprop_vals.size(), vcnt = (uint32_t)m.values.size();
                for (const auto& v : m.values) {
                    topprop_vals.push_back(v);
                    if (v.by_number) propstrings.mark_wanted(v.number);
                }
                PProp tp{};
                tp.cell = -1; tp.name_by_number = m.prop_by_number; tp.name_number = m.prop_number;
                tp.name_id = m.prop_name_id; tp.val_lo = vlo; tp.val_cnt = vcnt; tp.kind = 0; tp.elem_kind = -1;
                topprops.push_back(tp);
            }
        }
        // placement properties (names) are always kept; file/cell/element/CELLNAME ones on request
        if ((!want_props && ptarget != 3) || ptarget == 5 || geometry_only) return;
        if (scan_only) return;
        if (!want_props && ptarget == 3) {
            uint32_t pid = 0;
            const bool known = !m.prop_by_number ? (pid = m.prop_name_id, true) : propnames.find_id(m.prop_number, pid);
            if (known) {
                if (pid == id_s_gds_prop) {
                    if (m.values.size() < 2) return;
                    if (!m.values[0].by_number && m.values[0].str_id != id_61) return;
                    if (m.values[0].by_number) {
                        // rare: attribute number stored in PROPSTRING; defer to full props
                        for (const auto& v : m.values) if (v.by_number) propstrings.mark_wanted(v.number);
                    } else {
                        const PVal& nv = m.values[1];
                        if (nv.by_number) propstrings.mark_wanted(nv.number);
                        inst_name_props.push_back(PInstName{ (uint32_t)cur, nv.str_id, nv.number, last_inst_lo, last_inst_hi, nv.by_number != 0 });
                        return;
                    }
                } else if (is_alt_inst_name_prop(pid)) {
                    if (m.values.empty()) return;
                    const PVal& nv = m.values[0];
                    if (nv.by_number) propstrings.mark_wanted(nv.number);
                    inst_name_props.push_back(PInstName{ (uint32_t)cur, nv.str_id, nv.number, last_inst_lo, last_inst_hi, nv.by_number != 0 });
                    return;
                } else {
                    return; // non-name placement property (e.g. DEF_COMP): drop in lean mode
                }
            } else {
                for (const auto& v : m.values) if (v.by_number) propstrings.mark_wanted(v.number);
            }
        }
        const uint32_t vlo = (uint32_t)prop_vals.size(), vcnt = (uint32_t)m.values.size();
        prop_vals.insert(prop_vals.end(), m.values.begin(), m.values.end());
        PProp pp{};
        pp.cell = ptarget == 0 ? -1 : cur;
        pp.name_by_number = m.prop_by_number; pp.name_number = m.prop_number; pp.name_id = m.prop_name_id;
        pp.val_lo = vlo; pp.val_cnt = vcnt; pp.kind = ptarget; pp.cellname_ref = ptarget_cellname;
        pp.inst_lo = last_inst_lo; pp.inst_hi = last_inst_hi;
        pp.elem_kind = ptarget == 2 ? last_elem_kind : -1; pp.elem_lo = last_elem_lo; pp.elem_hi = last_elem_hi;
        props.push_back(pp);
    }

    static void skip_interval(Reader& s) { oasis_codec::skip_interval(s); }

    size_t gap = 0;                          // scan: where the block before ended
    void cblock(Reader& s) {
        const size_t at = s.off - 1;         // of the record
        uint64_t comp_type = s.uint_(), uncomp_len = s.uint_(), comp_len = s.uint_();
        if (cblock_depth > 0) s.fail("CBLOCK nested in a CBLOCK");                       // 11.4
        if (comp_type != 0) s.fail("CBLOCK comp-type " + std::to_string(comp_type) + " (only 0 = DEFLATE is defined)");
        s.need(comp_len);
        if (!oasis_codec::cblock_sizes_ok(uncomp_len, comp_len))
            s.fail("CBLOCK uncomp-byte-count " + std::to_string(uncomp_len) + " impossible for " +
                   std::to_string(comp_len) + " compressed bytes");
        if (scan_only) {                     // record and skip: payload is self-contained
            if (scan_refs) {
                scan_refs->push_back(CblockRef{ s.p + s.off, comp_type, uncomp_len, comp_len, s.p + gap, at - gap });
                gap = s.off + (size_t)comp_len;
            }
            s.off += (size_t)comp_len;
            return;
        }
        if (src && cblock_depth == 0) {
            const uint8_t* bp = nullptr; size_t bn = 0;
            const size_t idx = top_cblock++;
            std::shared_ptr<Parser> done;
            if (src->get(idx, s.p + s.off, comp_len, uncomp_len, bp, bn, done)) {
                s.off += (size_t)comp_len;
                ++cblocks;
                if (done && take(*done)) { ++taken; return; }
                std::string where = "CBLOCK ending at file offset " + std::to_string(s.off) + ", uncompressed";
                Reader inner(bp, bn, where.c_str());
                ++cblock_depth;
                parse(inner);
                --cblock_depth;
                return;
            }
            // mismatch with the scan or undecodable in batch: decode this block inline below
        }
        std::vector<uint8_t> out;
        bool ok = db::decompress_cblock((uint8_t)comp_type, s.p + s.off, (size_t)comp_len, out, (size_t)uncomp_len, nvst, &cstats);
        if (!ok || out.size() != uncomp_len) s.fail("CBLOCK decompression failed");
        s.off += (size_t)comp_len;
        ++cblocks;
        std::string where = "CBLOCK ending at file offset " + std::to_string(s.off) + ", uncompressed";
        Reader inner(out.data(), out.size(), where.c_str());
        ++cblock_depth;
        parse(inner);
        --cblock_depth;
    }

    // --- blocks decoded ahead of their turn (geometry-only model reads) ----------
    // The modal state a block starts with is what the blocks before it left, but which values a block
    // leaves can be told without knowing where it started.  So the threads that inflated a window read
    // each block twice: once for the state it leaves (state_step), then, with the states put together
    // in file order, for its shapes and placements (decode_ahead).  The parser takes the blocks in
    // order, after checking the state they were given (take).  What does not work out -- name tables,
    // MULTIGONs, an error, a state that is not known -- is decoded in its turn as before.
    static constexpr uint64_t kAheadShapes = 1u << 29, kAheadRuns = 1u << 26;   // of a window: 2 to 4 GB when encoded; 1 GB as boxes
    size_t taken = 0;
    void as_part(const Parser& of) {
        f = of.f; geometry_only = low_memory = propstrings.lean = part = true; low_memory_threshold = of.low_memory_threshold; runs_to = of.runs_to;
        ptarget = 5; cblock_depth = 1;
    }
    static StateStep state_step(const Parser& of, const uint8_t* p, size_t n, bool relative, const Modal* from = nullptr, uint32_t known = 0) {
        StateStep r; Parser q; q.as_part(of); q.scan_only = q.state_only = true;
        if (from) { q.m = *from; q.def = known; } else q.m.relative = relative;
        try { Reader s(p, n, "CBLOCK"); q.parse(s); } catch (const Dependent&) { r.ok = false; } catch (const ParseError&) { r.ok = false; }
        r.m = std::move(q.m); r.shapes = q.shapes; r.def = q.def; r.delta = q.delta; r.lost = q.lost; r.h_is_w = q.h_is_w; r.mode_used = q.rel_used; r.relative = relative;
        return r;
    }
    static std::shared_ptr<Parser> decode_ahead(const Parser& of, const uint8_t* p, size_t n, const Modal& start, uint32_t known, Common& common) {
        std::shared_ptr<Parser> q = std::make_shared<Parser>();
        q->as_part(of); q->shape_budget = 0; q->common = &common; q->track = true; q->m = start; q->def = q->start_def = known; q->start = std::make_shared<Modal>(start);
        q->cells.emplace_back(); q->cur = 0;                       // what belongs to the cell of the block before
        try { Reader s(p, n, "CBLOCK"); q->parse(s); q->cell_done(); q->common = nullptr; }
        catch (const Dependent&) { return nullptr; }
        catch (const ParseError&) { return nullptr; }
        return q;
    }
    std::shared_ptr<Modal> start; uint32_t start_def = 0;          // the state this block was given
    static bool same_state(const Modal& a, const Modal& b, uint32_t d) {
        auto is = [d](uint32_t bit) { return (d & bit) != 0; };
        auto pts = [](const std::vector<Pt>& x, const std::vector<Pt>& y) { return x.size() == y.size() && std::equal(x.begin(), x.end(), y.begin(), [](const Pt& p, const Pt& q) { return p.x == q.x && p.y == q.y; }); };
        const Repetition &r = a.rep, &t = b.rep;
        return !(is(D_REL) && a.relative != b.relative) && !(is(D_GX) && a.geom_x != b.geom_x) && !(is(D_GY) && a.geom_y != b.geom_y) &&
               !(is(D_PX) && a.place_x != b.place_x) && !(is(D_PY) && a.place_y != b.place_y) && !(is(D_LAYER) && a.layer != b.layer) &&
               !(is(D_DT) && a.datatype != b.datatype) && !(is(D_GW) && a.geom_w != b.geom_w) && !(is(D_GH) && a.geom_h != b.geom_h) &&
               !(is(D_HW) && a.half_width != b.half_width) && !(is(D_EXT) && (a.ext_start != b.ext_start || a.ext_end != b.ext_end)) &&
               !(is(D_CT) && a.ctrap_type != b.ctrap_type) && !(is(D_RAD) && a.radius != b.radius) &&
               !(is(D_PCELL) && (a.place_cell.by_number != b.place_cell.by_number || a.place_cell.number != b.place_cell.number || a.place_cell.name != b.place_cell.name)) &&
               !(is(D_REP) && (r.regular != t.regular || r.cols != t.cols || r.rows != t.rows || r.dx != t.dx || r.dy != t.dy || r.rdx != t.rdx || r.rdy != t.rdy || !pts(r.offs, t.offs))) &&
               !(is(D_PPTS) && !pts(a.polygon_pts, b.polygon_pts)) && !(is(D_HPTS) && !pts(a.path_pts, b.path_pts));
    }
    bool part = false;                       // this parser decodes one block ahead
    // Append a block; false: nothing done, decode it here.
    bool take(Parser& q) {
        PCell& head = q.cells[0];
        const bool some = !head.insts.empty() || !head.cell.boxes_compact.empty() || !q.runs.empty();
        if (ptarget == 0 || (cur < 0 && some) || q.shapes > shape_budget - shapes || !same_state(m, *q.start, q.start_def)) return false;
        shapes += q.shapes; streamed += q.streamed; boxes_added += q.boxes_added; approximated += q.approximated;
        approx_layers.insert(q.approx_layers.begin(), q.approx_layers.end());
        if (some) {
            PCell& c = cells[(size_t)cur];
            cell_done();                                           // boxes of its own first
            if (!head.insts.empty()) {
                if (!c.insts.empty()) { c.earlier.push_back(std::move(c.insts)); c.insts.clear(); }
                c.earlier.push_back(std::move(head.insts));
            }
            ldb_append_compact(c.cell, head.cell);
        }
        if (q.cells.size() > 1) cell_done();
        for (size_t i = 1; i < q.cells.size(); ++i) cells.push_back(std::move(q.cells[i]));
        if (q.cells.size() > 1) cur = (long)cells.size() - 1;
        for (Run& r : q.runs) if (!r.xyxy.empty()) runs_to->run(r.layer, r.dt, std::move(r.xyxy));
        le_cell = -1; last_elem_kind = -1; last_inst_lo = last_inst_hi = 0;
        overlay(m, q.m, q.def);
        ptarget = q.ptarget;
        return true;
    }
    // The true state after a unit that never read an undefined variable: its own definitions
    // over the state it started from.
    static void overlay(Modal& st, const Modal& e, uint32_t def) {
        if (def & D_REL) st.relative = e.relative;
        if (def & D_GX) st.geom_x = e.geom_x;
        if (def & D_GY) st.geom_y = e.geom_y;
        if (def & D_PX) st.place_x = e.place_x;
        if (def & D_PY) st.place_y = e.place_y;
        if (def & D_LAYER) st.layer = e.layer;
        if (def & D_DT) st.datatype = e.datatype;
        if (def & D_GW) st.geom_w = e.geom_w;
        if (def & D_GH) st.geom_h = e.geom_h;
        if (def & D_HW) st.half_width = e.half_width;
        if (def & D_EXT) { st.ext_start = e.ext_start; st.ext_end = e.ext_end; }
        if (def & D_CT) st.ctrap_type = e.ctrap_type;
        if (def & D_RAD) st.radius = e.radius;
        if (def & D_PCELL) st.place_cell = e.place_cell;
        if (def & D_REP) st.rep = e.rep;
        if (def & D_PPTS) st.polygon_pts = e.polygon_pts;
        if (def & D_HPTS) st.path_pts = e.path_pts;
        // texts are not tracked (no geometry): take the latest values
        st.text_x = e.text_x; st.text_y = e.text_y; st.textlayer = e.textlayer; st.texttype = e.texttype;
    }

    // Called before each record outside CBLOCKs (sidecar builder: unit boundaries).
    void (*top_hook)(void* ud, size_t off, uint8_t id) = nullptr;
    void* top_hook_ud = nullptr;

    void parse(Reader& s) {
        while (!s.eof() && !saw_end) {
            if (top_hook && cblock_depth == 0) top_hook(top_hook_ud, s.off, s.p[s.off]);
            uint8_t id = s.u8();
            const bool element = (id >= 19 && id <= 27) || id == 33 || id == 35;
            size_t nb = 0, np = 0, nt = 0;
            if (element && cur >= 0 && !scan_only && !stream_cb) {
                const LdbCell& c0 = cells[(size_t)cur].cell; nb = c0.boxes.size(); np = c0.polys.size(); nt = c0.texts.size();
            }
            if (part && ((id >= 1 && id <= 10) || id == 34)) {
                if (!state_only || id == 2 || id == 34) throw Dependent{};
                if (id == 1) { s.skip_str(); (void)s.real(); if (s.uint_() == 0) for (int i = 0; i < 12; ++i) s.uint_(); continue; }
                if (id == 9 || id == 10) { --s.off; if (skip_strings(s)) continue; ++s.off; }
                s.skip_str(); if (id % 2 == 0) s.uint_();               // names do not touch the state
                continue;
            }
            switch (id) {
            case 0: break;                                              // PAD
            case 1: {                                                   // START
                s.skip_str(); unit = s.real();
                if (!(unit > 0) || !std::isfinite(unit)) s.fail("START unit is not a positive number");   // 13.10
                if (s.uint_() == 0) for (int i = 0; i < 12; ++i) s.uint_();
            } break;
            case 2: saw_end = true; break;                              // END
            case 3: if (scan_only) { s.skip_str(); ++cellnames.next_implicit; } else cellnames.add_implicit(s.str_view()); break;
            case 4: { if (scan_only) { s.skip_str(); last_cellname_ref = s.uint_(); } else { std::string_view nm = s.str_view(); last_cellname_ref = s.uint_(); cellnames.add(last_cellname_ref, nm); } } break;
            case 5: if (scan_only || !keep_texts) { s.skip_str(); ++textstrings.next_implicit; } else textstrings.add_implicit(s.str_view()); break;
            case 6: { if (scan_only || !keep_texts) { s.skip_str(); (void)s.uint_(); } else { std::string_view nm = s.str_view(); textstrings.add(s.uint_(), nm); } } break;
            case 7: if (scan_only) { s.skip_str(); ++propnames.next_implicit; } else propnames.add_implicit(s.str_view()); break;
            case 8: { if (scan_only) { s.skip_str(); (void)s.uint_(); } else { std::string_view nm = s.str_view(); propnames.add(s.uint_(), nm); } } break;
            case 9: {
                if (scan_only) { s.skip_str(); ++propstrings.next_implicit; break; }
                --s.off; if (skip_strings(s)) break;
                ++s.off;
                const uint64_t ref = propstrings.next_implicit;
                if (propstrings.keeps(ref)) propstrings.add_implicit(s.str_view()); else { s.skip_str(); ++propstrings.next_implicit; }
            } break;
            case 10: {
                if (scan_only) { s.skip_str(); (void)s.uint_(); break; }
                --s.off; if (skip_strings(s)) break;
                ++s.off;
                if (!propstrings.lean) { std::string_view nm = s.str_view(); propstrings.add(s.uint_(), nm); }
                else { const size_t at = s.off; s.skip_str(); const uint64_t ref = s.uint_();
                       if (propstrings.keeps(ref)) { const size_t end = s.off; s.off = at; std::string_view nm = s.str_view(); s.off = end; propstrings.add(ref, nm); } }
            } break;
            case 11: case 12: s.skip_str(); skip_interval(s); skip_interval(s); break;   // LAYERNAME
            case 13: { CellRef id_; id_.by_number = true; id_.number = s.uint_(); start_cell(id_); } break;
            case 14: { CellRef id_; id_.name = CellName(s.str()); start_cell(id_); } break;
            case 15: m.relative = false; set(D_REL); break;
            case 16: m.relative = true; set(D_REL); break;
            case 17: placement(s, false); break;
            case 18: placement(s, true); break;
            case 19: text(s); break;
            case 20: rectangle(s); break;
            case 21: polygon(s); break;
            case 22: path(s); break;
            case 23: case 24: case 25: trapezoid(s, id); break;
            case 26: ctrapezoid(s); break;
            case 27: circle(s); break;
            case 28: --s.off; if (skip_properties(s)) break; ++s.off; property(s); break;
            case 29: record_property(); break;                          // repeat last property
            case 30: s.uint_(); s.skip_str(); break;                    // XNAME
            case 31: s.uint_(); s.skip_str(); s.uint_(); break;
            case 32: s.uint_(); s.skip_str(); break;                    // XELEMENT
            case 33: {                                                  // XGEOMETRY
                uint8_t info = s.u8(); s.uint_();
                read_layer(s, info); s.skip_str();
                read_xy(s, info, m.geom_x, m.geom_y); (void)read_rep(s, info);
            } break;
            case 34: cblock(s); break;
            case 35: curves(s); break;
            default: --s.off; s.fail("unknown OASIS record " + std::to_string((int)id));
            }
            if (element && cur >= 0 && !scan_only && !stream_cb) {
                // the element's entries: exact shape (polys) first, then texts, then boxes
                const LdbCell& c1 = cells[(size_t)cur].cell;
                if (c1.polys.size() > np) { last_elem_kind = 1; last_elem_lo = np; last_elem_hi = c1.polys.size(); }
                else if (c1.texts.size() > nt) { last_elem_kind = 2; last_elem_lo = nt; last_elem_hi = c1.texts.size(); }
                else if (c1.boxes.size() > nb) { last_elem_kind = 0; last_elem_lo = nb; last_elem_hi = c1.boxes.size(); }
                else last_elem_kind = -1;
            }
            switch (id) {                                               // property target
            case 1: ptarget = 0; break;
            case 3: ptarget = 4; ptarget_cellname = cellnames.next_implicit - 1; break;
            case 4: ptarget = 4; ptarget_cellname = last_cellname_ref; break;
            case 13: case 14: ptarget = 1; break;
            case 17: case 18: ptarget = 3; break;
            case 19: case 20: case 21: case 22: case 23: case 24: case 25: case 26: case 27: case 33: case 35: ptarget = 2; break;
            case 0: case 15: case 16: case 28: case 29: case 34: break;
            default: ptarget = 5; break;
            }
        }
    }

    // --- hand the result over to the format-neutral model ---------------------
    std::string cell_name(const CellRef& r) const {
        if (!r.by_number) return r.name;
        std::string nm;
        if (cellnames.find_str(r.number, nm)) return nm;
        return "__cell_" + std::to_string(r.number);
    }

    void finish() {
        cell_done();
        f->dbu_per_micron = unit;
        std::string tmp_s;
        for (auto& pc : cells) {
            std::string name = cell_name(pc.id);
            LdbCell& c = pc.cell; c.name = name;
            for (auto& tr : pc.text_refs) {
                // a dangling reference degrades to a placeholder, like '__cell_N' and 'propstring#N'
                if (textstrings.find_str(tr.ref, tmp_s)) c.texts[tr.index].str = tmp_s;
                else c.texts[tr.index].str = "textstring#" + std::to_string(tr.ref);
            }
            pc.earlier.push_back(std::move(pc.insts)); pc.insts.clear();
            struct Piece { std::vector<PInst>* v; size_t b, e, to; std::set<std::string> refs; };
            std::vector<Piece> ps; const size_t K = 1u << 14; size_t n0 = c.instances.size();
            for (auto& v : pc.earlier) for (size_t b = 0; b < v.size(); b += K) { const size_t e = std::min(v.size(), b + K); ps.push_back({ &v, b, e, n0, {} }); n0 += e - b; }
            c.instances.reserve(n0);
            {   // the system hands out the pages (3 GB for 35M placements) to all threads, not to one
                volatile char* const raw = (volatile char*)(void*)c.instances.data(); const size_t from = c.instances.size() * sizeof(LdbInstance), M = 1u << 22;
                hb::detail::par_for((n0 * sizeof(LdbInstance) + M - 1) / M, true, 1, [&](size_t i) { for (size_t b = i * M; b < std::min(n0 * sizeof(LdbInstance), (i + 1) * M); b += 4096) if (b >= from) raw[b] = 0; });
            }
            c.instances.resize(n0);
            hb::detail::par_for(ps.size(), true, 1, [&](size_t p) {
                Piece& P = ps[p]; const CellRef* last = nullptr; CellName nm;
                for (size_t k = P.b; k < P.e; ++k) {
                    const PInst& in = (*P.v)[k]; LdbInstance& inst = c.instances[P.to + k - P.b];
                    if (!last || last->by_number != in.ref.by_number || last->number != in.ref.number || last->name != in.ref.name) { nm = CellName(cell_name(in.ref)); P.refs.insert(nm.str()); }
                    last = &in.ref; inst.ref_name = nm; inst.tr = in.tr;
                }
            });
            for (auto& P : ps) c.refs.insert(P.refs.begin(), P.refs.end());
            std::vector<std::vector<PInst>>().swap(pc.earlier);
            if (f->cell_index.count(name)) throw ParseError{ "cell '" + name + "' is defined twice" };
            f->cell_index[name] = f->cells.size();
            f->cells.push_back(std::move(c));
        }
        for (const NameTable* t : { &propnames, &propstrings }) {
            if (t->has_ref_over_int_max)
                throw ParseError{ "reference number " + std::to_string(t->bad_ref) + " out of int range" };
        }
        propnames.for_each([&](uint64_t r, const std::string& s) { f->propnames[(int)r] = s; });

        for (const auto& tp : topprops) {
            uint32_t pn_id = tp.name_id;
            if (tp.name_by_number && !propnames.find_id(tp.name_number, pn_id)) continue;
            if (pn_id != id_s_top_cell) continue;
            for (uint32_t vi = 0; vi < tp.val_cnt; ++vi) {
                const PVal& v = topprop_vals[tp.val_lo + vi];
                if (v.type < 10 || v.type > 15) continue;
                uint32_t sid = v.str_id;
                if (v.by_number && !propstrings.find_id(v.number, sid)) continue;
                str_pool.assign_to(sid, tmp_s);
                if (std::find(f->declared_tops.begin(), f->declared_tops.end(), tmp_s) == f->declared_tops.end())
                    f->declared_tops.push_back(tmp_s);
            }
        }
        // Fast path: lean placement instance names (zero LdbProperty / Props heap allocations)
        for (const auto& inp : inst_name_props) {
            uint32_t sid = inp.str_id;
            if (inp.by_number) {
                if (!propstrings.find_id(inp.str_ref, sid))
                    sid = str_pool.intern("propstring#" + std::to_string(inp.str_ref));
            }
            if (sid == 0 || inp.cell >= f->cells.size()) continue;
            LdbCell& c = f->cells[inp.cell];
            for (size_t k = inp.inst_lo; k < inp.inst_hi && k < c.instances.size(); ++k) {
                if (c.instances[k].tr.inst_name_id == 0) c.instances[k].tr.inst_name_id = sid;
            }
        }
        std::vector<PInstName>().swap(inst_name_props);

        for (const auto& pp : props) {
            LdbProperty lp;
            if (pp.name_by_number) {
                if (!propnames.find_str(pp.name_number, lp.name))
                    lp.name = "prop#" + std::to_string(pp.name_number);
            } else str_pool.assign_to(pp.name_id, lp.name);

            std::vector<std::string> vals;
            vals.reserve(pp.val_cnt);
            lp.types.reserve(pp.val_cnt);
            for (uint32_t vi = 0; vi < pp.val_cnt; ++vi) {
                const PVal& v = prop_vals[pp.val_lo + vi];
                if (v.by_number) {
                    if (propstrings.find_str(v.number, tmp_s)) vals.push_back(tmp_s);
                    else vals.push_back("propstring#" + std::to_string(v.number));
                } else {
                    str_pool.assign_to(v.str_id, tmp_s);
                    vals.push_back(tmp_s);
                }
                lp.types.push_back(v.type);
            }
            lp.elem_kind = pp.elem_kind; lp.elem_lo = pp.elem_lo; lp.elem_hi = pp.elem_hi;
            if (pp.kind == 4) {                                        // CELLNAME property: the named cell
                if (!cellnames.find_str(pp.cellname_ref, tmp_s)) continue;
                auto it = f->cell_index.find(tmp_s);
                if (it == f->cell_index.end()) continue;               // external or unnamed cell
                lp.values = std::move(vals);
                lp.target_kind = 1; f->cells[it->second].properties.push_back(std::move(lp));
            } else if (pp.kind == 0 || pp.cell < 0) {
                lp.values = std::move(vals);
                lp.target_kind = 0; f->file_properties.push_back(std::move(lp));
            } else if (pp.kind == 3) {
                LdbCell& c = f->cells[(size_t)pp.cell];
                const std::string nm = ldb_instance_name_from_property(lp.name, vals);
                const uint32_t nm_id = nm.empty() ? 0 : str_pool.intern(nm);
                for (size_t k = pp.inst_lo; k < pp.inst_hi && k < c.instances.size(); ++k) {
                    if (nm_id != 0 && c.instances[k].tr.inst_name_id == 0) c.instances[k].tr.inst_name_id = nm_id;
                    if (want_props) {
                        if (!nm.empty() && c.instances[k].info().name.empty()) c.instances[k].edit().name = nm;
                        c.instances[k].edit().propv.push_back({ lp.name, vals });
                    }
                }
                if (want_props) {
                    lp.values = std::move(vals);
                    lp.target_kind = 3; c.properties.push_back(std::move(lp));
                }
            } else {
                lp.values = std::move(vals);
                lp.target_kind = pp.kind; f->cells[(size_t)pp.cell].properties.push_back(std::move(lp));
            }
        }
        std::vector<PProp>().swap(props);
        std::vector<PVal>().swap(prop_vals);
        f->str_pool = std::move(str_pool);
    }
};

// Decodes the blocks of a window ahead of their turn, window after window.
struct Ahead {
    const Parser& of; Modal st; uint32_t known = 0x1ffff;          // the state so far, and what of it is known
    explicit Ahead(const Parser& p) : of(p) {}
    void run(CblockSource::Window& w, const std::vector<CblockRef>& refs) {
        const size_t n = w.jobs.size();
        std::vector<StateStep> step(n), at(n);
        hb::detail::par_for(n, true, 1, [&](size_t k) { step[k].ok = false; if (w.jobs[k].ok) step[k] = Parser::state_step(of, w.buf.p + w.jobs[k].out_off, w.jobs[k].uncomp_len, st.relative); });
        auto fits = [&](const StateStep& s) { return s.ok && !(s.mode_used && (!(known & Parser::D_REL) || st.relative != s.relative)); };
        auto lost = [&](const StateStep& s) { return s.lost & ~(s.h_is_w && (known & Parser::D_GW) ? (uint32_t)Parser::D_GH : 0u); };
        auto go = [&](const StateStep& s) {
            if (!fits(s)) known = 0;
            if (!s.ok) return;
            auto move = [&](uint32_t bit, int64_t& v, int64_t d) { if ((s.delta & bit) && __builtin_add_overflow(v, d, &v)) known &= ~bit; };
            move(Parser::D_GX, st.geom_x, s.m.geom_x); move(Parser::D_GY, st.geom_y, s.m.geom_y);
            move(Parser::D_PX, st.place_x, s.m.place_x); move(Parser::D_PY, st.place_y, s.m.place_y);
            const int64_t w0 = st.geom_w; const uint32_t gone = lost(s);
            Parser::overlay(st, s.m, s.def); known = (known | s.def | s.lost) & ~gone;
            if (s.h_is_w) st.geom_h = w0;
        };
        for (size_t k = 0; k < n; ++k) {
            const CblockRef& r = refs[w.first + k];
            if (r.gap_len) go(Parser::state_step(of, r.gap, r.gap_len, st.relative, &st, known));
            at[k].m = st; at[k].def = known;
            // another mode than guessed, or a value it derives from one it did not set (a square as wide as
            // the last box): with the state that is known by now
            if ((lost(step[k]) || !fits(step[k])) && known && w.jobs[k].ok) step[k] = Parser::state_step(of, w.buf.p + w.jobs[k].out_off, w.jobs[k].uncomp_len, st.relative, &st, known);
            go(step[k]);
        }
        // a few blocks can hold most shapes of a file: one that is over the limit costs its time twice
        Parser::Common common(std::min(ldb_limits::max_shapes(), of.runs_to ? Parser::kAheadRuns : Parser::kAheadShapes)); uint64_t sum = 0;
        for (size_t k = 0; k < n; ++k) if (step[k].shapes > common.limit - sum) at[k].ok = false; else sum += step[k].shapes;
        w.ahead.resize(n);
        hb::detail::par_for(n, true, 1, [&](size_t k) { if (w.jobs[k].ok && at[k].ok) w.ahead[k] = Parser::decode_ahead(of, w.buf.p + w.jobs[k].out_off, w.jobs[k].uncomp_len, at[k].m, at[k].def, common); });
    }
};

} // namespace oasis_parse
