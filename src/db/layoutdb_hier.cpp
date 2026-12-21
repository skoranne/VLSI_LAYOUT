#include "layoutdb_internal.hpp"
#include <mutex>
#include "ldb_guard.hpp"
#include "layoutdb_hier.h"
#include "flat_xform.hpp"
#include <cstdio>
#include <cmath>
#include <functional>
#include <set>
#include <algorithm>
#include <unordered_map>

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);   // layoutdb.cpp

// Local boxes of a cell, decoded from the compact/on-disk form when the
// low-memory mode has dropped the expanded copy.
static const std::vector<LdbBoxElem>& cell_boxes(LdbCell& c, std::vector<LdbBoxElem>& scratch){
    if(!c.boxes.empty() || (c.boxes_compact.empty() && !c.boxes_on_disk)) return c.boxes;
    scratch = ldb_load_boxes_on_demand(c);
    return scratch;
}

// p -> R(angle) * Mirror_x * mag * p + origin
static void transform_point(const LdbTransform& t, int64_t ix, int64_t iy, int64_t& ox, int64_t& oy){
    double x = (double)ix * t.mag;
    double y = (double)iy * t.mag;
    if(t.mirror_x) y = -y;
    double a = t.angle_deg * M_PI / 180.0;
    double ca = cos(a), sa = sin(a);
    // rotate
    double rx = x*ca - y*sa;
    double ry = x*sa + y*ca;
    ox = t.ox + (int64_t)llround(rx);
    oy = t.oy + (int64_t)llround(ry);
}

static void transform_bbox(const LdbTransform& t, int64_t x1,int64_t y1,int64_t x2,int64_t y2,
                           int64_t& ox1,int64_t& oy1,int64_t& ox2,int64_t& oy2){
    int64_t px[4], py[4];
    transform_point(t, x1,y1, px[0],py[0]);
    transform_point(t, x2,y1, px[1],py[1]);
    transform_point(t, x2,y2, px[2],py[2]);
    transform_point(t, x1,y2, px[3],py[3]);
    ox1=ox2=px[0]; oy1=oy2=py[0];
    for(int i=1;i<4;i++){ if(px[i]<ox1)ox1=px[i]; if(px[i]>ox2)ox2=px[i]; if(py[i]<oy1)oy1=py[i]; if(py[i]>oy2)oy2=py[i]; }
}

// Compute bbox of an axis-aligned repetition array given one element's bbox and repetition params.
// For general rotation/mirror this is approximate via corners; for orthogonal (common) it's exact.
static void repetition_array_bbox(const LdbTransform& rep, int64_t x1,int64_t y1,int64_t x2,int64_t y2,
                                  int64_t& ax1,int64_t& ay1,int64_t& ax2,int64_t& ay2){
    int64_t cols = rep.cols < 1 ? 1 : rep.cols;
    int64_t rows = rep.rows < 1 ? 1 : rep.rows;
    if(cols==1 && rows==1){ ax1=x1; ay1=y1; ax2=x2; ay2=y2; return; }
    // compute bbox over all 4 corners of the array grid of element bboxes
    ax1=ax2=0; ay1=ay2=0; bool first=true;
    int64_t lastc = cols-1, lastr = rows-1;
    auto add_pt=[&](int64_t px,int64_t py){
        if(first){ ax1=ax2=px; ay1=ay2=py; first=false; }
        else { if(px<ax1)ax1=px; if(px>ax2)ax2=px; if(py<ay1)ay1=py; if(py>ay2)ay2=py; }
    };
    // corners of element bbox translated by array offsets at (0,0),(lastc,0),(0,lastr),(lastc,lastr)
    int64_t corners_c[2] = {0, lastc};
    int64_t corners_r[2] = {0, lastr};
    for(int ir=0; ir<2; ++ir){
        for(int ic=0; ic<2; ++ic){
            int64_t c=corners_c[ic], r=corners_r[ir];
            int64_t ox = c*rep.dx + r*rep.row_dx;
            int64_t oy = c*rep.dy + r*rep.row_dy;
            add_pt(x1+ox, y1+oy); add_pt(x2+ox, y1+oy);
            add_pt(x2+ox, y2+oy); add_pt(x1+ox, y2+oy);
        }
    }
}

// Repetition-aware hierarchical extent with memoization: computes flattened bbox of a cell once.
static bool cell_extent_flat(LdbFile* f, const std::string& cname,
                             std::unordered_map<std::string, ldb_extent_t>& memo,
                             std::set<std::string>& visiting,
                             ldb_extent_t& out){
    auto mit = memo.find(cname);
    if(mit != memo.end()){ out = mit->second; return out.valid; }
    LdbCell* cp = ldb_find_cell_with_libs(f, cname);
    if(!cp){ out.valid=0; memo[cname]=out; return false; }
    // cycle guard
    if(visiting.count(cname)){ out.valid=0; return false; }
    ldb_limits::check_depth(visiting.size(), "cell extent", cname);
    visiting.insert(cname);
    auto& cell = *cp;
    ldb_extent_t ext{0,0,0,0,0};
    // local geometry bbox
    {
        std::vector<LdbBoxElem> scratch;
        for(auto& b : cell_boxes(cell, scratch)){
            ldb_extent_add_point(ext, b.x1,b.y1); ldb_extent_add_point(ext, b.x2,b.y2);
        }
    }
    // instances
    for(auto& inst : cell.instances){
        ldb_extent_t child_ext{0,0,0,0,0};
        if(!cell_extent_flat(f, inst.ref_name, memo, visiting, child_ext)) continue;
        // transform child bbox by instance transform (single)
        LdbTransform tr = inst.tr; tr.cols=1; tr.rows=1;
        int64_t x1,y1,x2,y2;
        transform_bbox(tr, child_ext.xmin, child_ext.ymin, child_ext.xmax, child_ext.ymax, x1,y1,x2,y2);
        // apply repetition array analytically (compressed/repeated layout)
        int64_t ax1,ay1,ax2,ay2;
        repetition_array_bbox(inst.tr, x1,y1,x2,y2, ax1,ay1,ax2,ay2);
        ldb_extent_t aext{ax1,ay1,ax2,ay2,1};
        ldb_extent_merge(ext, aext);
    }
    visiting.erase(cname);
    out = ext; memo[cname]=ext;
    return ext.valid;
}

// For hierarchical iteration, emit boxes. `cur_tr` is the composed map of the cell into the
// top cell (ldbflat::Affine, rounded once per emitted point). Orthogonal maps are exact; a
// non-orthogonal map (any-angle placement) turns each box into rectangle strips of the
// rotated rectangle, an approximation counted in `approx` (exact shapes: polygon iterator).
// True if the cell or any cell below it holds a (layer,datatype) the consumer still wants.
static bool hier_subtree_live(LdbFile* f, const std::string& cname, std::set<std::string>& visiting){
    if(f->hier_reject.empty()) return true;
    auto it = f->hier_live_memo.find(cname);
    if(it != f->hier_live_memo.end() && it->second.first == f->hier_reject_gen) return it->second.second;
    LdbCell* cp = ldb_find_cell_with_libs(f, cname);
    if(!cp) return false;
    if(visiting.count(cname)) return true;           // cycle: be conservative
    bool live = false;
    for(auto& kv : cp->layer_ext)
        if(!ldb_hier_rejected(f, kv.first.first, kv.first.second)) { live = true; break; }
    if(!live && cp->layer_ext.empty() && (!cp->boxes.empty() || !cp->boxes_compact.empty() || cp->boxes_on_disk))
        live = true;                                  // no per-layer extents recorded: cannot prune
    if(!live){
        ldb_limits::check_depth(visiting.size(), "layer filter", cname);
        visiting.insert(cname);
        for(auto& inst : cp->instances)
            if(hier_subtree_live(f, inst.ref_name, visiting)) { live = true; break; }
        visiting.erase(cname);
    }
    f->hier_live_memo[cname] = {f->hier_reject_gen, live};
    return live;
}

// `visiting`: the cells on the current path (cycle guard; pointer compare, no string set churn
// per repetition element). The depth is capped by LDB_MAX_DEPTH.
static void hier_iter_cell(LdbFile* f, LdbCell* cp, const std::string& cname, const ldbflat::Affine& cur_tr,
                           int depth, int max_depth, ldb_box_cb cb, void* ud,
                           std::vector<const LdbCell*>& visiting, int64_t& approx){
    if(!cp) return;
    for(const LdbCell* v : visiting) if(v == cp) return;   // cycle guard
    ldb_limits::check_depth(visiting.size(), "hierarchical iteration", cname);
    if(!f->hier_reject.empty()){
        std::set<std::string> v2;
        if(!hier_subtree_live(f, cname, v2)) return;  // nothing the consumer wants below here
    }
    visiting.push_back(cp);
    auto& cell = *cp;
    const bool filt = !f->hier_reject.empty();
    // emit local geometry transformed
    {
        std::vector<LdbBoxElem> scratch;
        const std::vector<LdbBoxElem>& boxes = cell_boxes(cell, scratch);
        int64_t m[4], tx, ty;
        if(cur_tr.orthogonal(m, tx, ty)){
            for(auto& b : boxes){
                if(filt && ldb_hier_rejected(f, b.layer, b.datatype)) continue;
                int64_t ax = m[0]*b.x1 + m[1]*b.y1, ay = m[2]*b.x1 + m[3]*b.y1;
                int64_t bx = m[0]*b.x2 + m[1]*b.y2, by = m[2]*b.x2 + m[3]*b.y2;
                cb(ud, cname.c_str(), b.layer, b.datatype, b.kind,
                   tx + std::min(ax,bx), ty + std::min(ay,by),
                   tx + std::max(ax,bx), ty + std::max(ay,by));
            }
        } else {
            std::vector<ldbgeom::Rect> strips;
            for(auto& b : boxes){
                if(filt && ldb_hier_rejected(f, b.layer, b.datatype)) continue;
                ldbflat::rotated_box_strips(cur_tr, b.x1,b.y1,b.x2,b.y2, strips);
                ++approx;
                for(auto& r : strips) cb(ud, cname.c_str(), b.layer, b.datatype, b.kind, r[0],r[1],r[2],r[3]);
            }
        }
    }
    // recurse into instances if depth allows
    if(max_depth < 0 || depth < max_depth){
        for(auto& inst : cell.instances){
            LdbCell* child_cp = ldb_find_cell_with_libs(f, inst.ref_name);   // once per instance
            if(!child_cp) continue;
            // expand array/repetition (OASIS repetition-aware)
            int64_t cols = inst.tr.cols < 1 ? 1 : inst.tr.cols;
            int64_t rows = inst.tr.rows < 1 ? 1 : inst.tr.rows;
            for(int64_t r=0; r<rows; ++r){
                for(int64_t c=0; c<cols; ++c){
                    ldbflat::Affine child = ldbflat::compose(cur_tr, ldbflat::from_placement(inst.tr, c, r));
                    hier_iter_cell(f, child_cp, inst.ref_name, child, depth+1, max_depth, cb, ud, visiting, approx);
                }
            }
        }
    }
    visiting.pop_back();
}

// Consumer-side layer filter: boxes of (layer, dt) are no longer emitted by the hierarchical
// iterators, and cells whose whole subtree holds only rejected layers are skipped.
extern "C" void ldb_hier_reject_layer(ldb_file_t* fh, int layer, int dt){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f) return;
    if(layer < 0 || layer > 1023 || dt < 0 || dt > 255) return;
    if(f->hier_reject.empty()) f->hier_reject.assign(1024u * 256u, 0);
    uint8_t& r = f->hier_reject[((size_t)layer << 8) | (size_t)dt];
    if(!r){ r = 1; ++f->hier_reject_gen; }
 LDB_API_CATCH_VOID }

static void report_approx(const char* who, int64_t approx){
    if(approx > 0)
        fprintf(stderr, "WARNING: %s: %lld boxes under non-orthogonal placements approximated by "
                "rectangle strips (LDB_SLANT_STRIPS); use the polygon iterator for exact shapes\n",
                who, (long long)approx);
}

// ---------------------------------------------------------------- geometry-flat files
bool ldb_geometry_is_flat(LdbFile* f){
    if(!f) return true;
    std::unordered_map<std::string,char> has;      // the subtree of the cell holds a box
    std::function<bool(const std::string&, int)> geo=[&](const std::string& name, int depth)->bool{
        auto m=has.find(name); if(m!=has.end()) return m->second;
        if(depth>256) return true;                 // a cycle or absurd depth: do not call it flat
        has[name]=0;
        LdbCell* c=ldb_find_cell_with_libs(f, name);
        if(!c) return false;
        bool r=!c->boxes.empty() || !c->boxes_compact.empty() || c->boxes_on_disk || !c->polys.empty();
        for(auto& in: c->instances){ if(r) break; r = geo(in.ref_name, depth+1); }
        return has[name]=r;
    };
    for(auto& t: ldb_default_tops(f)){
        LdbCell* c=ldb_find_cell_with_libs(f, t);
        if(!c) continue;
        for(auto& in: c->instances) if(geo(in.ref_name, 1)) return false;
    }
    return true;
}
namespace { std::mutex g_flat_mu; std::unordered_map<std::string,bool> g_flat; }
void ldb_note_geometry_flat(const std::string& path, bool flat){
    if(path.empty()) return;
    std::lock_guard<std::mutex> lk(g_flat_mu); g_flat[path]=flat;
}
int ldb_known_geometry_flat(const std::string& path){
    std::lock_guard<std::mutex> lk(g_flat_mu);
    auto it=g_flat.find(path); return it==g_flat.end()? -1 : (it->second? 1 : 0);
}

extern "C" int ldb_iterate_boxes_hier(ldb_file_t* fh, const char* top_cell, int max_depth, ldb_box_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    if(f->cells_consumed){ ldb_set_last_error("ldb_iterate_boxes_hier: model consumed by ldb_flat_plan_create"); return -1; }
    std::string top = (top_cell && top_cell[0]) ? std::string(top_cell) : std::string();
    ldbflat::Affine idtr; int64_t approx = 0;
    std::vector<const LdbCell*> visiting;
    if(top.empty()) ldb_note_geometry_flat(f->path, ldb_geometry_is_flat(f));
    if(!top.empty()){
        ldb_check_flat_work(f, ldb_find_cell_with_libs(f, top), "ldb_iterate_boxes_hier");
        hier_iter_cell(f, ldb_find_cell_with_libs(f, top), top, idtr, 0, max_depth, cb, ud, visiting, approx);
        report_approx("ldb_iterate_boxes_hier", approx);
        return 0;
    }
    // no top named: the file's declared tops (S_TOP_CELL), else every cell of indegree 0
    for(auto& t: ldb_default_tops(f)){
        visiting.clear();
        ldb_check_flat_work(f, ldb_find_cell_with_libs(f, t), "ldb_iterate_boxes_hier");
        hier_iter_cell(f, ldb_find_cell_with_libs(f, t), t, idtr, 0, max_depth, cb, ud, visiting, approx);
    }
    report_approx("ldb_iterate_boxes_hier", approx);
    return 0;
 LDB_API_CATCH(-1) }

struct ExtHierCtx { ldb_extent_t ext{0,0,0,0,0}; };
static void ext_hier_cb(void* ud, const char*, int, int, int, int64_t x1,int64_t y1,int64_t x2,int64_t y2){
    auto* c=(ExtHierCtx*)ud;
    ldb_extent_add_point(c->ext,x1,y1); ldb_extent_add_point(c->ext,x2,y2);
}

extern "C" int ldb_extent_whole_hier(ldb_file_t* fh, const char* top_cell, ldb_extent_t* out){ LDB_API_TRY
    if(!fh||!out) return -1;
    auto* f=(LdbFile*)fh;
    std::string top = (top_cell && top_cell[0]) ? std::string(top_cell) : std::string();
    std::unordered_map<std::string, ldb_extent_t> memo;
    memo.reserve(f->cells.size()*2);
    ldb_extent_t result{0,0,0,0,0};
    auto compute_one=[&](const std::string& cname){
        std::set<std::string> visiting;
        ldb_extent_t e{0,0,0,0,0};
        if(cell_extent_flat(f, cname, memo, visiting, e)) ldb_extent_merge(result, e);
    };
    if(!top.empty()){
        compute_one(top);
    } else {
        for(auto& t: ldb_default_tops(f)) compute_one(t);
    }
    if(result.valid){ *out = result; return 0; }
    // fallback to box iteration if memoized extent unavailable
    ExtHierCtx ctx;
    if(ldb_iterate_boxes_hier(fh, top_cell, -1, ext_hier_cb, &ctx) != 0) return -1;
    *out = ctx.ext; return ctx.ext.valid?0:1;
 LDB_API_CATCH(-1) }

extern "C" int ldb_top_cell_count(ldb_file_t* fh){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f) return 0;
    return (int)ldb_default_tops(f).size();
 LDB_API_CATCH(0) }

extern "C" const char* ldb_top_cell_name(ldb_file_t* fh, int i){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f) return nullptr;
    const std::vector<std::string> tops = ldb_default_tops(f);
    if(i<0 || i>=(int)tops.size()) return nullptr;
    auto it = f->cell_index.find(tops[(size_t)i]);        // a pointer that outlives this call
    return it==f->cell_index.end() ? nullptr : f->cells[it->second].name.c_str();
 LDB_API_CATCH(nullptr) }

// ---------------------------------------------------------------- cell view / layer summary
extern "C" int ldb_is_hierarchical(ldb_file_t* fh){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f) return 0;
    for(auto& c: f->cells) if(!c.instances.empty()) return 1;
    return 0;
 LDB_API_CATCH(0) }

static std::string resolve_cell(ldb_file_t* fh, const char* cell){
    if(cell && cell[0]) return std::string(cell);
    const char* t = ldb_top_cell_name(fh, 0);
    return t ? std::string(t) : std::string();
}

extern "C" int64_t ldb_cell_placements(ldb_file_t* fh, const char* cell){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f) return 0;
    auto it = f->cell_index.find(resolve_cell(fh, cell));
    if(it == f->cell_index.end()) return 0;
    int64_t n = 0;
    for(auto& in: f->cells[it->second].instances) n += std::max<int64_t>(1,in.tr.cols) * std::max<int64_t>(1,in.tr.rows);
    return n;
 LDB_API_CATCH(0) }

extern "C" int ldb_iterate_cell_view(ldb_file_t* fh, const char* cell, ldb_box_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    std::string name = resolve_cell(fh, cell);
    LdbCell* cp = ldb_find_cell_with_libs(f, name);
    if(!cp) return -2;
    auto& c = *cp;
    {
        std::vector<LdbBoxElem> scratch;
        for(auto& b : cell_boxes(c, scratch)) if(b.kind <= 2) cb(ud, name.c_str(), b.layer, b.datatype, b.kind, b.x1,b.y1,b.x2,b.y2);
    }
    std::unordered_map<std::string, ldb_extent_t> memo;
    for(auto& in : c.instances){
        ldb_extent_t e{0,0,0,0,0};
        std::set<std::string> visiting;
        if(!cell_extent_flat(f, in.ref_name, memo, visiting, e)) continue;
        int64_t cols = std::max<int64_t>(1,in.tr.cols), rows = std::max<int64_t>(1,in.tr.rows);
        for(int64_t r=0; r<rows; ++r) for(int64_t k=0; k<cols; ++k){
            LdbTransform tr = in.tr; tr.cols=1; tr.rows=1;
            tr.ox = in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
            tr.oy = in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
            int64_t x1,y1,x2,y2;
            transform_bbox(tr, e.xmin,e.ymin,e.xmax,e.ymax, x1,y1,x2,y2);
            cb(ud, in.ref_name.c_str(), LDB_INSTANCE_LAYER, 0, 3, x1,y1,x2,y2);
        }
    }
    return 0;
 LDB_API_CATCH(-1) }

typedef std::map<std::pair<int,int>, int64_t> LayerCount;
static const LayerCount& flat_counts(LdbFile* f, const std::string& cname,
                                     std::unordered_map<std::string, LayerCount>& memo,
                                     std::set<std::string>& visiting){
    static const LayerCount empty;
    auto m = memo.find(cname);
    if(m != memo.end()) return m->second;
    LdbCell* cp = ldb_find_cell_with_libs(f, cname);
    if(!cp || visiting.count(cname)) return empty;
    ldb_limits::check_depth(visiting.size(), "layer summary", cname);
    visiting.insert(cname);
    LayerCount cnt;
    auto& c = *cp;
    {
        std::vector<LdbBoxElem> scratch;
        for(auto& b : cell_boxes(c, scratch)) if(b.kind <= 2) ++cnt[{b.layer,b.datatype}];
    }
    for(auto& in : c.instances){
        int64_t mult = std::max<int64_t>(1,in.tr.cols) * std::max<int64_t>(1,in.tr.rows);
        const LayerCount& ch = flat_counts(f, in.ref_name, memo, visiting);
        for(auto& kv : ch) cnt[kv.first] += mult * kv.second;
    }
    visiting.erase(cname);
    return memo[cname] = std::move(cnt);
}

extern "C" int ldb_layer_summary_hier(ldb_file_t* fh, const char* cell, ldb_layer_summary_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    std::string name = resolve_cell(fh, cell);
    LdbCell* root_cp = ldb_find_cell_with_libs(f, name);
    if(!root_cp) return -2;
    std::unordered_map<std::string, LayerCount> memo;
    std::set<std::string> visiting;
    LayerCount flat = flat_counts(f, name, memo, visiting);
    // own counts and the set of cells below `name`
    LayerCount own;
    {
        std::vector<LdbBoxElem> scratch;
        for(auto& b : cell_boxes(*root_cp, scratch)) if(b.kind <= 2) ++own[{b.layer,b.datatype}];
    }
    std::set<std::string> below; std::vector<std::string> stack{name};
    while(!stack.empty()){
        std::string n = stack.back(); stack.pop_back();
        if(!below.insert(n).second) continue;
        LdbCell* cp = ldb_find_cell_with_libs(f, n);
        if(!cp) continue;
        for(auto& in : cp->instances) stack.push_back(in.ref_name);
    }
    LayerCount ncells;
    for(auto& n : below){
        LdbCell* cp = ldb_find_cell_with_libs(f, n);
        if(!cp) continue;
        for(auto& kv : cp->layer_ext) if(kv.second.valid) ++ncells[kv.first];
    }
    for(auto& kv : flat){
        auto o = own.find(kv.first); auto nc = ncells.find(kv.first);
        cb(ud, kv.first.first, kv.first.second, o==own.end()?0:o->second, kv.second, nc==ncells.end()?0:nc->second);
    }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_iterate_placements(ldb_file_t* fh, const char* cell, ldb_placement_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    std::string name = resolve_cell(fh, cell);
    LdbCell* cp = ldb_find_cell_with_libs(f, name);
    if(!cp) return -2;
    auto& c = *cp;
    std::unordered_map<std::string, ldb_extent_t> memo;
    for(auto& in : c.instances){
        ldb_extent_t e{0,0,0,0,0};
        std::set<std::string> visiting;
        if(!cell_extent_flat(f, in.ref_name, memo, visiting, e)) e = ldb_extent_t{0,0,0,0,1};
        int64_t cols = std::max<int64_t>(1,in.tr.cols), rows = std::max<int64_t>(1,in.tr.rows);
        for(int64_t r=0; r<rows; ++r) for(int64_t k=0; k<cols; ++k){
            LdbTransform tr = in.tr; tr.cols=1; tr.rows=1;
            tr.ox = in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
            tr.oy = in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
            int64_t x1,y1,x2,y2;
            transform_bbox(tr, e.xmin,e.ymin,e.xmax,e.ymax, x1,y1,x2,y2);
            cb(ud, in.ref_name.c_str(), in.name.c_str(), tr.ox, tr.oy, tr.angle_deg, tr.mirror_x, tr.mag,
               e.xmin,e.ymin,e.xmax,e.ymax, x1,y1,x2,y2);
        }
    }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_placement_properties(ldb_file_t* fh, const char* cell, int64_t index, ldb_kv_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    auto it = f->cell_index.find(resolve_cell(fh, cell));
    if(it == f->cell_index.end()) return -2;
    auto& c = f->cells[it->second];
    if(index < 0 || index >= (int64_t)c.instances.size()) return -3;
    for(auto& kv : c.instances[(size_t)index].props) cb(ud, kv.first.c_str(), kv.second.c_str());
    return 0;
 LDB_API_CATCH(-1) }
