#include "cell_split.hpp"
#include "kernel_util.hpp"
#include "region_split.hpp"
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
#include <unordered_set>
#include <chrono>
#include <map>
#include <memory>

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
    if (std::fabs(t.mag - 1.0) < 1e-12) {
        const double qa = t.angle_deg / 90.0;
        const double rqa = std::round(qa);
        if (std::fabs(qa - rqa) < 1e-9) {
            const int q = (((int)std::lround(rqa)) % 4 + 4) % 4;
            const int64_t my1 = t.mirror_x ? -y2 : y1;
            const int64_t my2 = t.mirror_x ? -y1 : y2;
            switch (q) {
            case 0: ox1 = t.ox + x1;  oy1 = t.oy + my1; ox2 = t.ox + x2;  oy2 = t.oy + my2; return;
            case 1: ox1 = t.ox - my2; oy1 = t.oy + x1;  ox2 = t.ox - my1; oy2 = t.oy + x2;  return;
            case 2: ox1 = t.ox - x2;  oy1 = t.oy - my2; ox2 = t.ox - x1;  oy2 = t.oy - my1; return;
            default:ox1 = t.ox + my1; oy1 = t.oy - x2;  ox2 = t.ox + my2; oy2 = t.oy - x1;  return;
            }
        }
    }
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

// ---------------------------------------------------------------- hierarchy statistics
namespace {
struct HierStats {
    std::map<std::pair<int,int>, int> lidx;
    std::vector<double> root_own, flat;                       // per layer: boxes in the tops / in the flat design
    std::vector<double> stored, elems;                        // per layer: boxes as stored (each cell once) / boxes the plan may promote
    struct RP { double weight; std::vector<float> cov; std::vector<double> sub; };
    std::vector<RP> rp;                                       // placements of the tops over geometry
};
std::mutex g_hs_mu; std::unordered_map<std::string, std::shared_ptr<HierStats>> g_hs;
struct HBB { int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0; bool any = false;
    void add(int64_t a, int64_t b, int64_t c, int64_t d){ if(!any){ x1=a; y1=b; x2=c; y2=d; any=true; } else { x1=std::min(x1,a); y1=std::min(y1,b); x2=std::max(x2,c); y2=std::max(y2,d); } } };
// box of a child hull under element (col, row) of a placement
HBB placed_hull(const LdbTransform& tr, int64_t col, int64_t row, const HBB& h){
    HBB o; if(!h.any) return o;
    const ldbflat::Affine a = ldbflat::from_placement(tr, col, row);
    int64_t m[4], tx, ty;
    if(a.orthogonal(m, tx, ty)){                              // nearly always: two corners, no rounding
        const int64_t x1 = m[0]*h.x1 + m[1]*h.y1 + tx, y1 = m[2]*h.x1 + m[3]*h.y1 + ty, x2 = m[0]*h.x2 + m[1]*h.y2 + tx, y2 = m[2]*h.x2 + m[3]*h.y2 + ty;
        o.add(std::min(x1, x2), std::min(y1, y2), std::max(x1, x2), std::max(y1, y2)); return o;
    }
    const int64_t xs[2] = { h.x1, h.x2 }, ys[2] = { h.y1, h.y2 };
    for(int i=0;i<2;++i) for(int j=0;j<2;++j){ int64_t x, y; a.apply(xs[i], ys[j], x, y); o.add(x, y, x, y); }
    return o;
}
}
bool ldb_note_hier_stats(LdbFile* f, bool* geometry_flat, const CellSplit* split){
    if(!f || f->path.empty() || !f->external_libs.empty() || f->cells_consumed) return false;
    const size_t nc = f->cells.size();
    const auto t_start = std::chrono::steady_clock::now();
    auto lap = [&](const char* what){ if(const char* v = std::getenv("LDB_HIER_STATS_VERBOSE")) if(*v && *v != '0')
        fprintf(stderr, "LDB_HIER_STATS %-10s %.2f s\n", what, std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()); };
    std::shared_ptr<CellSplit> mine;
    if(!split){ mine = ldb_split_cells(f); split = mine.get(); }
    if(!split) return false;                                  // a coordinate beyond 32 bits
    auto S = std::make_shared<HierStats>();
    for(size_t k=0;k<split->layer.size();++k) S->lidx[split->layer[k]] = (int)k;
    std::unordered_map<std::string,int> id; id.reserve(nc * 2);
    for(size_t i=0;i<nc;++i) id[f->cells[i].name] = (int)i;
    // own boxes per layer, own bounding box, child ids
    std::vector<std::vector<double>> own(nc, std::vector<double>(S->lidx.size(), 0.0));
    std::vector<HBB> hull(nc);
    std::vector<std::vector<int>> cid(nc);
    for(size_t i=0;i<nc;++i){
        for(auto& o : split->own[i]) own[i][(size_t)o.k] += (double)(o.e - o.b);
        for(auto& t : split->thin[i]) own[i][(size_t)t.first] += (double)t.second;
        const CellSplit::Hull& h = split->hull[i]; if(h.any) hull[i].add(h.x1, h.y1, h.x2, h.y2);
        const auto& in = f->cells[i].instances; cid[i].resize(in.size());
        const size_t K = 1u << 14;
        hb::detail::par_for((in.size() + K - 1) / K, true, 1, [&](size_t p){
            const std::string* last = nullptr; int last_id = -1;
            for(size_t k=p*K;k<std::min(in.size(), (p+1)*K);++k){
                if(last != &in[k].ref_name.str()){ auto it = id.find(in[k].ref_name); last = &in[k].ref_name.str(); last_id = it == id.end() ? -1 : it->second; }
                cid[i][k] = last_id;
            } });
    }
    const size_t nl = S->lidx.size();
    lap("cells");
    // flat boxes per layer and hull of every subtree (children first)
    std::vector<std::vector<double>> sub(nc);
    std::vector<double> below(nc, 0.0);                       // flat boxes of the subtree, all layers
    std::vector<char> state(nc, 0), shapes(nc, 0);            // shapes: the subtree holds a box or a polygon
    for(size_t i=0;i<nc;++i) shapes[i] = hull[i].any || !f->cells[i].polys.empty();
    std::function<void(int,int)> visit = [&](int c, int depth){
        if(state[c]) return;
        state[c] = 1; sub[c] = own[c];
        if(depth < 256){
            LdbCell& cell = f->cells[(size_t)c];
            // The children first, then the placements in threads: a data lake has millions in one cell.
            const auto& id_of = cid[c]; std::map<int,double> times;       // elements per child
            const size_t K = 1u << 14, np = (id_of.size() + K - 1) / K;
            { int last = -1; std::unordered_set<int> met;
              for(int ch : id_of) if(ch >= 0 && ch != last){ last = ch; if(met.insert(ch).second){ visit(ch, depth + 1); if(shapes[ch]) shapes[c] = 1; } } }
            struct Part { HBB h; std::unordered_map<int,double> n; }; std::vector<Part> part(np);
            hb::detail::par_for(np, true, 1, [&](size_t p){
                int last = -1; double* mult = nullptr;
                for(size_t k=p*K;k<std::min(id_of.size(), (p+1)*K);++k){
                    const int ch = id_of[k]; if(ch < 0 || state[ch] != 2 || below[ch] == 0) continue;
                    if(ch != last){ last = ch; mult = &part[p].n[ch]; }
                    const LdbTransform& tr = cell.instances[k].tr;
                    const int64_t cols = std::max<int64_t>(1, tr.cols), rows = std::max<int64_t>(1, tr.rows);
                    *mult += (double)cols * (double)rows;
                    for(int64_t kc=0; kc<cols; kc+=std::max<int64_t>(1, cols - 1)) for(int64_t kr=0; kr<rows; kr+=std::max<int64_t>(1, rows - 1)){
                        const HBB e = placed_hull(tr, kc, kr, hull[ch]); if(e.any) part[p].h.add(e.x1, e.y1, e.x2, e.y2); }
                } });
            for(auto& p : part){ if(p.h.any) hull[c].add(p.h.x1, p.h.y1, p.h.x2, p.h.y2); for(auto& t : p.n) times[t.first] += t.second; }
            for(auto& t : times) if(t.second > 0) for(size_t l=0;l<nl;++l) sub[c][l] += t.second * sub[t.first][l];
        }
        for(size_t l=0;l<nl;++l) below[c] += sub[c][l];
        state[c] = 2;
    };
    std::vector<int> tops;
    for(auto& t : ldb_default_tops(f)){ auto it = id.find(t); if(it != id.end()){ visit(it->second, 0); tops.push_back(it->second); } }
    S->root_own.assign(nl, 0.0); S->flat.assign(nl, 0.0);
    S->stored.assign(nl, 0.0); S->elems.assign(nl, 0.0);
    for(size_t c=0;c<nc;++c){
        if(state[c] != 2) continue;                           // not below a top
        for(size_t l=0;l<nl;++l) S->stored[l] += own[c][l];
        std::map<int,double> w;                               // per child: what its placements weigh
        const size_t K = 1u << 14, np = (cid[c].size() + K - 1) / K; std::vector<std::unordered_map<int,double>> part(np);
        hb::detail::par_for(np, true, 1, [&](size_t p){
            int last = -1; double* x = nullptr;
            for(size_t k=p*K;k<std::min(cid[c].size(), (p+1)*K);++k){
                const int ch = cid[c][k]; if(ch < 0 || state[ch] != 2 || below[ch] == 0) continue;
                if(ch != last){ last = ch; x = &part[p][ch]; }
                const LdbTransform& tr = f->cells[c].instances[k].tr;
                *x += 0.9 + 0.1 * (double)std::max<int64_t>(1, tr.cols) * (double)std::max<int64_t>(1, tr.rows);
            } });
        for(auto& p : part) for(auto& t : p) w[t.first] += t.second;
        for(auto& t : w) for(size_t l=0;l<nl;++l) if(sub[t.first][l] > 0) S->elems[l] += t.second * std::min(sub[t.first][l], 32.0);
    }
    struct Ref { int top; size_t k; };
    std::vector<Ref> refs;
    if(geometry_flat){            // as ldb_geometry_is_flat: nothing drawn below the placements of the tops
        *geometry_flat = true;
        for(int t : tops) for(int ch : cid[t]) if(ch >= 0 && shapes[ch]){ *geometry_flat = false; break; }
    }
    for(int t : tops){
        for(size_t l=0;l<nl;++l){ S->root_own[l] += own[t][l]; S->flat[l] += sub[t][l]; }
        for(size_t k=0;k<cid[t].size();++k){ const int ch = cid[t][k]; if(ch >= 0 && state[ch] == 2 && below[ch] > 0) refs.push_back({t, k}); }
    }
    lap("subtrees");
    // at most 20000 placements are looked at; each stands for `stride` of them
    const size_t stride = std::max<size_t>(1, refs.size() / 20000);
    struct Smp { HBB h; };
    std::vector<std::vector<Smp>> samples;
    for(size_t r=0;r<refs.size();r+=stride){
        const LdbCell& cell = f->cells[(size_t)refs[r].top]; const LdbTransform& tr = cell.instances[refs[r].k].tr;
        const int ch = cid[refs[r].top][refs[r].k];
        const int64_t cols = std::max<int64_t>(1, tr.cols), rows = std::max<int64_t>(1, tr.rows);
        HierStats::RP p; p.weight = (double)cols * (double)rows * (double)stride; p.sub = sub[ch]; p.cov.assign(nl, 0.f);
        S->rp.push_back(std::move(p));
        std::vector<Smp> sm;
        const int64_t nx = std::min<int64_t>(cols, 16), ny = std::min<int64_t>(rows, 16);
        for(int64_t j=0;j<ny;++j) for(int64_t i=0;i<nx;++i)
            sm.push_back({ placed_hull(tr, (2*i + 1) * cols / (2*nx), (2*j + 1) * rows / (2*ny), hull[ch]) });
        samples.push_back(std::move(sm));
    }
    // how much of each sampled element lies under the tops' own boxes of a layer: bucket grid per layer
    if(!S->rp.empty()){
        HBB rb; for(int t : tops) if(hull[t].any) rb.add(hull[t].x1, hull[t].y1, hull[t].x2, hull[t].y2);
        const int G = 512;
        const double cw = std::max<double>(1.0, (double)(rb.x2 - rb.x1) / G), chh = std::max<double>(1.0, (double)(rb.y2 - rb.y1) / G);
        auto cx = [&](int64_t x){ return (int)std::min<double>(G - 1, std::max<double>(0, std::floor((double)(x - rb.x1) / cw))); };
        auto cy = [&](int64_t y){ return (int)std::min<double>(G - 1, std::max<double>(0, std::floor((double)(y - rb.y1) / chh))); };
        struct RB { int64_t x1, y1, x2, y2; };
        struct Grid { hb::flat::Raw<RB> bx; std::vector<uint32_t> start; hb::flat::Raw<uint32_t> item; std::vector<uint32_t> big; }; std::vector<Grid> grid(nl);
        for(size_t l=0;l<nl;++l){
            if(S->root_own[l] == 0) continue;
            struct From { const hb::flat::B32* p; size_t n, to; }; std::vector<From> from; size_t nb = 0;
            const size_t KB = std::max<size_t>(1u << 18, (size_t)S->root_own[l] / 32 + 1);
            for(int t : tops) for(auto& o : split->own[(size_t)t]) if((size_t)o.k == l)
                for(uint64_t i=o.b;i<o.e;i+=KB){ const size_t n = (size_t)std::min<uint64_t>(KB, o.e - i); from.push_back({ split->box[l]->data() + i, n, nb }); nb += n; }
            auto& bx = grid[l].bx; bx.resize(nb);
            auto span = [&](const RB& b, int& x0, int& x1, int& y0, int& y1){ x0 = cx(b.x1); x1 = cx(b.x2 - 1); y0 = cy(b.y1); y1 = cy(b.y2 - 1);
                                                                              return (int64_t)(x1 - x0 + 1) * (y1 - y0 + 1); };
            // in parts, each with its own counts: the items of a cell stay in the order of the boxes
            const size_t np = from.size(); std::vector<std::vector<uint32_t>> cnt(np), big(np);      // big: over many cells, tested against every sample
            hb::detail::par_for(np, true, 1, [&](size_t p){
                cnt[p].assign((size_t)G * G, 0);
                for(size_t j=0;j<from[p].n;++j){ const auto& b = from[p].p[j]; const size_t i = from[p].to + j; bx[i] = RB{b.x1, b.y1, b.x2, b.y2};
                    int x0,x1,y0,y1; if(span(bx[i],x0,x1,y0,y1) > 1024){ big[p].push_back((uint32_t)i); continue; }
                    for(int y=y0;y<=y1;++y) for(int x=x0;x<=x1;++x) ++cnt[p][(size_t)y * G + x]; } });
            auto& start = grid[l].start; start.assign((size_t)G * G + 1, 0);
            uint32_t at = 0; for(size_t c=0;c<(size_t)G * G;++c){ start[c] = at; for(size_t p=0;p<np;++p){ const uint32_t n = cnt[p][c]; cnt[p][c] = at; at += n; } } start.back() = at;
            for(auto& v : big) grid[l].big.insert(grid[l].big.end(), v.begin(), v.end());
            auto& item = grid[l].item; item.resize(at);
            hb::detail::par_for(np, true, 1, [&](size_t p){
                for(size_t i=from[p].to;i<from[p].to + from[p].n;++i){ int x0,x1,y0,y1; if(span(bx[i],x0,x1,y0,y1) > 1024) continue;
                    for(int y=y0;y<=y1;++y) for(int x=x0;x<=x1;++x) item[cnt[p][(size_t)y * G + x]++] = (uint32_t)i; } });
        }
        const size_t K = 256, nr = (S->rp.size() + K - 1) / K;
        hb::detail::par_for(nl * nr, true, 1, [&](size_t job){
            const size_t l = job / nr; if(S->root_own[l] == 0) return;
            const auto& bx = grid[l].bx; const auto& start = grid[l].start; const auto& item = grid[l].item; const auto& big = grid[l].big;
            for(size_t r=(job % nr)*K;r<std::min(S->rp.size(), (job % nr + 1)*K);++r){
                double acc = 0; size_t n = 0;
                for(auto& sm : samples[r]){
                    const HBB& h = sm.h; if(!h.any) continue;
                    ++n;
                    const double ha = (double)(h.x2 - h.x1) * (double)(h.y2 - h.y1); if(ha <= 0) continue;
                    double a = 0;
                    auto clip = [&](const RB& b, bool dedupe, int gx, int gy){
                        const int64_t ix1 = std::max(b.x1, h.x1), iy1 = std::max(b.y1, h.y1), ix2 = std::min(b.x2, h.x2), iy2 = std::min(b.y2, h.y2);
                        if(ix2 <= ix1 || iy2 <= iy1) return;
                        if(dedupe && (cx(ix1) != gx || cy(iy1) != gy)) return;   // counted in the cell of its lower left corner
                        a += (double)(ix2 - ix1) * (double)(iy2 - iy1);
                    };
                    for(int y=cy(h.y1); y<=cy(h.y2 - 1) && a < ha; ++y) for(int x=cx(h.x1); x<=cx(h.x2 - 1) && a < ha; ++x)
                        for(uint32_t q=start[(size_t)y * G + x]; q<start[(size_t)y * G + x + 1]; ++q) clip(bx[item[q]], true, x, y);
                    for(uint32_t q : big){ if(a >= ha) break; clip(bx[q], false, 0, 0); }
                    acc += std::min(1.0, a / ha);
                }
                S->rp[r].cov[l] = n ? (float)(acc / (double)n) : 0.f;
            }
        });
    }
    lap("coverage");
    std::lock_guard<std::mutex> lk(g_hs_mu); g_hs[f->path] = S;
    return true;
}
// The boxes of a layer as the loader counted them: in the flat design, and as a plan would handle
// them (stored ones, and what the placements may promote).  false: file or layer not known.
bool ldb_hier_stats_layer(const std::string& path, int l, int d, double& flat, double& handled){
    std::shared_ptr<HierStats> S;
    { std::lock_guard<std::mutex> lk(g_hs_mu); auto it = g_hs.find(path); if(it == g_hs.end()) return false; S = it->second; }
    auto it = S->lidx.find({l,d}); if(it == S->lidx.end()) return false;
    flat = S->flat[(size_t)it->second]; handled = S->stored[(size_t)it->second] + S->elems[(size_t)it->second];
    return true;
}
int ldb_hier_stats_decide(const std::string& path, int la, int da, int lb, int db, int op_class, double min_boxes, std::string& why){
    std::shared_ptr<HierStats> S;
    { std::lock_guard<std::mutex> lk(g_hs_mu); auto it = g_hs.find(path); if(it == g_hs.end()) return -1; S = it->second; }
    if(min_boxes <= 0) return 0;
    auto idx = [&](int l, int d){ auto it = S->lidx.find({l,d}); return it == S->lidx.end() ? -1 : it->second; };
    const int A = idx(la, da), B = idx(lb, db);
    auto ro = [&](int k){ return k < 0 ? 0.0 : S->root_own[(size_t)k]; };
    auto fl = [&](int k){ return k < 0 ? 0.0 : S->flat[(size_t)k]; };
    char b[240];
    // 1: most of the operand geometry is drawn in the top cell itself
    const double root = ro(A) + ro(B), total = fl(A) + fl(B);
    if(root >= min_boxes && 2 * root >= total){
        snprintf(b, sizeof b, "the top cell itself holds %.0f of %.0f operand boxes (%.0f%%), nothing to share: flat path", root, total, total > 0 ? 100 * root / total : 100.0);
        why = b; return 1;
    }
    // 2: the top's own boxes of the owner layer X lie over most of layer Y below it, so the top's
    //    evaluation needs the flat Y anyway
    auto under = [&](int X, int Y){ double v = 0; if(X < 0 || Y < 0 || ro(X) == 0) return v;
                                    for(auto& p : S->rp) v += (double)p.cov[(size_t)X] * p.weight * p.sub[(size_t)Y]; return v; };
    std::vector<std::pair<int,int>> passes;
    if(op_class == 2) passes = { {A, B} };
    else if(op_class == 3 || op_class == 1) passes = { {A, B}, {B, A} };   // OR: its result would be the flat boxes
    else if(op_class == 0) passes = { ro(A) >= ro(B) ? std::make_pair(A, B) : std::make_pair(B, A) };
    else if(op_class == 4) passes = { {A, B}, {A, A} };
    for(auto& ps : passes){
        const double v = under(ps.first, ps.second), below = fl(ps.second) - ro(ps.second);
        if(v >= min_boxes && 2 * v >= below){
            int l = 0, d = 0, l2 = 0, d2 = 0;
            for(auto& kv : S->lidx){ if(kv.second == ps.first){ l = kv.first.first; d = kv.first.second; } if(kv.second == ps.second){ l2 = kv.first.first; d2 = kv.first.second; } }
            snprintf(b, sizeof b, "the top cell's own %d/%d boxes lie over %.0f of the %.0f boxes of %d/%d in the cells below (%.0f%%), its evaluation is the flat one: flat path",
                     l, d, v, below, l2, d2, below > 0 ? 100 * v / below : 100.0);
            why = b; return 1;
        }
    }
    // 3: a Boolean of layers that are hardly shared.  The caller holds both layers flat and compact
    //    and wants the result flat, so the plan pays only when it handles far fewer boxes than the
    //    banded flat operation.  It handles every stored box once, and for every placement the boxes
    //    in conflict with foreign geometry: of a small cell (a standard cell) that is most of them,
    //    of a large one its rim, hence at most 32 per placement here;
    //    the elements of a regular array share their variants and count a tenth.  Counting a placement as one
    //    box made li1 look shared seven times where the plan was no faster than flat.  Below about
    //    three flat boxes per handled one the flat operations won on every layer pair measured
    //    (docs/hierarchical/README.md).  One limit for all four operations: each path has a one-time
    //    cost per layer (healing it / indexing and planning it), and a limit per operation made a
    //    deck pay both.  HIERBOOL_FLAT_GAIN sets the limit, 0: never.  Under 500,000 boxes the flat
    //    OR and XOR are one serial Boost sweep (design_impl.f90), slower than the plan.
    if(op_class >= 0 && op_class <= 3){
        const char* e = std::getenv("HIERBOOL_FLAT_GAIN");
        const double gain = e ? std::atof(e) : 3.0;
        auto at = [&](const std::vector<double>& v, int k){ return k < 0 ? 0.0 : v[(size_t)k]; };
        const double visit = at(S->stored, A) + at(S->stored, B) + at(S->elems, A) + (B == A ? 0.0 : at(S->elems, B));
        if(total >= 500000 && total < gain * visit){
            snprintf(b, sizeof b, "%.0f flat operand boxes against %.0f stored or promoted ones, too little shared: flat path", total, visit);
            why = b; return 1;
        }
    }
    return 0;
}

extern "C" int ldb_iterate_boxes_hier(ldb_file_t* fh, const char* top_cell, int max_depth, ldb_box_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    if(f->cells_consumed){ ldb_set_last_error("ldb_iterate_boxes_hier: model consumed by ldb_flat_plan_create"); return -1; }
    std::string top = (top_cell && top_cell[0]) ? std::string(top_cell) : std::string();
    ldbflat::Affine idtr; int64_t approx = 0;
    std::vector<const LdbCell*> visiting;
    if(top.empty()){ bool gf = true; if(!ldb_note_hier_stats(f, &gf)) gf = ldb_geometry_is_flat(f); ldb_note_geometry_flat(f->path, gf); }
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

extern "C" int ldb_cell_count(ldb_file_t* fh){
    auto* f=(LdbFile*)fh; if(!f) return 0;
    return (int)f->cells.size();
}

extern "C" const char* ldb_cell_name(ldb_file_t* fh, int i){
    auto* f=(LdbFile*)fh; if(!f) return nullptr;
    if(i < 0 || i >= (int)f->cells.size()) return nullptr;
    return f->cells[i].name.c_str();
}

extern "C" int ldb_cell_ref_count(ldb_file_t* fh, int cell_index){
    auto* f=(LdbFile*)fh; if(!f || cell_index < 0 || cell_index >= (int)f->cells.size()) return 0;
    return (int)f->cells[cell_index].refs.size();
}

extern "C" const char* ldb_cell_ref_name(ldb_file_t* fh, int cell_index, int ref_index){
    auto* f=(LdbFile*)fh; if(!f || cell_index < 0 || cell_index >= (int)f->cells.size()) return nullptr;
    auto& s = f->cells[cell_index].refs;
    if(ref_index < 0 || ref_index >= (int)s.size()) return nullptr;
    auto it = s.begin();
    std::advance(it, ref_index);
    return it->c_str();
}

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
    std::unordered_map<const std::string*, ldb_extent_t> ptr_memo;
    const std::string* last_ref = nullptr;
    ldb_extent_t last_ext{0,0,0,0,0};
    for(auto& in : c.instances){
        ldb_extent_t e{0,0,0,0,0};
        const std::string* rp = in.ref_name.ptr();
        if (rp == last_ref) {
            e = last_ext;
        } else {
            auto pit = ptr_memo.find(rp);
            if (pit != ptr_memo.end()) {
                e = pit->second;
            } else {
                std::set<std::string> visiting;
                cell_extent_flat(f, in.ref_name, memo, visiting, e);
                ptr_memo.emplace(rp, e);
            }
            last_ref = rp; last_ext = e;
        }
        if(!e.valid) continue;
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
    // Aggregate multiplicity per unique child cell first: 10M placements of ~500 cells do ~500
    // child LayerCount merges instead of 10M x 12 red-black tree lookups.
    std::unordered_map<const std::string*, int64_t> child_mult;
    for(auto& in : c.instances){
        int64_t mult = std::max<int64_t>(1,in.tr.cols) * std::max<int64_t>(1,in.tr.rows);
        child_mult[in.ref_name.ptr()] += mult;
    }
    for(auto& cm : child_mult){
        const LayerCount& ch = flat_counts(f, *cm.first, memo, visiting);
        for(auto& kv : ch) cnt[kv.first] += cm.second * kv.second;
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
        if(!cp->refs.empty()){
            for(auto& r : cp->refs) stack.push_back(r);
        } else {
            for(auto& in : cp->instances) stack.push_back(in.ref_name);
        }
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
    std::unordered_map<const std::string*, ldb_extent_t> ptr_memo;
    const std::string* last_ref = nullptr;
    ldb_extent_t last_ext{0,0,0,0,0};
    std::string inst_scratch;
    for(auto& in : c.instances){
        ldb_extent_t e{0,0,0,0,0};
        const std::string* rp = in.ref_name.ptr();
        if (rp == last_ref) {
            e = last_ext;
        } else {
            auto pit = ptr_memo.find(rp);
            if (pit != ptr_memo.end()) {
                e = pit->second;
            } else {
                std::set<std::string> visiting;
                if(!cell_extent_flat(f, in.ref_name, memo, visiting, e)) e = ldb_extent_t{0,0,0,0,1};
                ptr_memo.emplace(rp, e);
            }
            last_ref = rp; last_ext = e;
        }
        const char* iname = in.inst_name_cstr(f->str_pool, inst_scratch);
        int64_t cols = std::max<int64_t>(1,in.tr.cols), rows = std::max<int64_t>(1,in.tr.rows);
        for(int64_t r=0; r<rows; ++r) for(int64_t k=0; k<cols; ++k){
            LdbTransform tr = in.tr; tr.cols=1; tr.rows=1;
            tr.ox = in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
            tr.oy = in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
            int64_t x1,y1,x2,y2;
            transform_bbox(tr, e.xmin,e.ymin,e.xmax,e.ymax, x1,y1,x2,y2);
            cb(ud, in.ref_name.c_str(), iname, tr.ox, tr.oy, tr.angle_deg, tr.mirror_x, tr.mag,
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
    const auto& inf = c.instances[(size_t)index].info();
    if (!inf.props.empty()) {
        for(auto& kv : inf.props) cb(ud, kv.first.c_str(), kv.second.c_str());
    } else if (!inf.propv.empty()) {
        std::string scratch;
        for(auto& kv : inf.propv) {
            scratch.clear();
            for(size_t i = 0; i < kv.second.size(); ++i) { if (i) scratch.push_back(' '); scratch.append(kv.second[i]); }
            cb(ud, kv.first.c_str(), scratch.c_str());
        }
    } else {
        std::string scratch;
        const char* nm = c.instances[(size_t)index].inst_name_cstr(f->str_pool, scratch);
        if (nm && nm[0]) {
            std::string v = std::string("61 ") + nm;
            cb(ud, "S_GDS_PROPERTY", v.c_str());
        }
    }
    return 0;
 LDB_API_CATCH(-1) }
