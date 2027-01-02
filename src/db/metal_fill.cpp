// metal_fill.cpp -- density-driven, DRC-, LVS- and timing-aware dummy metal fill (SKY130 BEOL).
//
// Inserts floating fill shapes into the empty space of li1/met1..met5 so that the CMP pattern
// density of every window approaches a target, while
//   DRC    every fill shape meets the layer's width / area / spacing / huge-metal spacing / hole /
//          5 nm grid rules, keeps `keepout` from every conductor and cut of its layer (Chebyshev,
//          hence also Euclidean) and `gap` from other fill; the drawn layout is never modified;
//   LVS    fill touches no conductor of its layer and no cut landing on it, so connectivity is
//          unchanged (each fill shape is an isolated, floating island);
//   IR     the drawn geometry of every net, power grid included, is byte-for-byte untouched, so
//          the resistive network (hence the static IR drop) is unchanged;
//   timing every fill tile's coupling to the nets around it is estimated (lateral, same layer,
//          and vertical, the layers above and below), the fill treated as grounded (an upper
//          bound for floating fill), and a tile is only accepted when no net's added capacitance
//          exceeds dc_max of that net's own wire capacitance (C from the sky130 stack: area +
//          fringe per routing layer, src/rc_extract/data/sky130_stack.json).
//
// Patterns (one or more passes per layer, each pass sees the earlier passes' fill):
//   square:S:G:K           S x S tiles, gap G, keepout K, aligned lattice ("waffle")
//   stagger:S:G:K          as square, odd rows shifted by half a pitch
//   bar:L:W:G:K            L x W bars along the layer's preferred direction
//   brick:L:W:G:K          bars, odd rows shifted by half a pitch
//   slot:S:G:K:BW:SW       S x S slotted tile: BW-wide bars between SW-wide slots, BW end strips
//   track:W:G:K[:E[:LMAX]] wires of width W centred on every E-th routing track (LEF pitch/offset),
//                          cut into segments <= LMAX with end gap G, broken around obstacles
// (all values in um).  The defaults are coarse-to-fine multi-pass square/stagger fill.
//
// Options (space separated key=value; a key may be prefixed by a layer, e.g. met3.passes=...):
//   layers=met1,met2,met3,met4,met5   passes=<pass>[,<pass>...]
//   target=<0..1> (per 70 um cell, default = gmax)  max=<0..1> per cell/window (1.0)
//   gmax=<0..1> global density cap (SKY130 *.pd.1d clear-area rules: 0.60, met5 0.76)
//   window=700 step=70 (um)   die=x0,y0,x1,y1 (um; default prBoundary 235/4, else bbox)
//   margin=<um> (die edge margin, default = the pass keepout)   block=L:D:halo[,...] (76:20:2.5)
//   timing=1|0  dc_max=0.05  s_cut=1.5 (um)  eps_r=3.9  c_scale=0.85  power_nets=auto|labels|none
//   out=fill.oas (fill only, cell <top>_FILL, fill layers L/28)  fill_cell=NAME
//   merged=filled.oas (flat copy of the input + fill)  merged_drawn=1 (fill on the drawn L/20,
//          for DRC/density sign-off runs of the merged file)
//   report=file  csv=prefix (per-layer window densities)  threads=N  quiet=1
#include "oasis_codec.hpp"
#include "thread_count.hpp"
#include "metal_fill.hpp"
#include "fracture.hpp"
#include "layoutdb.h"
#include "layoutdb_hier.h"
#include "layoutdb_internal.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unordered_map>
#include <vector>

namespace mfill {

using i64 = int64_t;
struct R {
    int32_t x1, y1, x2, y2;
    constexpr R() : x1(0), y1(0), x2(0), y2(0) {}
    constexpr R(i64 a, i64 b, i64 c, i64 d)
        : x1((int32_t)a), y1((int32_t)b), x2((int32_t)c), y2((int32_t)d) {}
};
static_assert(sizeof(R) == 16, "R must be 16 bytes for direct i32 flatten");
static inline i64 W(const R& r) { return (i64)r.x2 - (i64)r.x1; }
static inline i64 H(const R& r) { return (i64)r.y2 - (i64)r.y1; }
static inline R grow(const R& r, i64 d) { return R{(i64)r.x1 - d, (i64)r.y1 - d, (i64)r.x2 + d, (i64)r.y2 + d}; }
static inline bool open_ov(const R& a, const R& b) { return a.x1 < b.x2 && b.x1 < a.x2 && a.y1 < b.y2 && b.y1 < a.y2; }

// ------------------------------------------------------------------------------------------------
// SKY130 rules.  Widths, spacings, areas: src/db/DRC_SKY130.md (sky130A_mr.drc); tracks: the
// sky130_fd_sc_hd tech LEF; C per area / fringe and thickness: src/rc_extract/data/sky130_stack.json;
// bottom heights: the sky130 metal stack (used only for the vertical coupling estimate).
struct Rule {
    const char* name; int gds; int fill_l, fill_d;
    double w, s, huge_w, huge_s, area, hole;
    char dir; double pitch, off;
    double t, zb, cpersq, edgecap;   // um, um, pF/um^2, pF/um
    double gmax;
    const char* passes;
};
static const Rule kRules[] = {
    {"li1", 67, 56, 28, 0.17, 0.17, 0, 0, 0.0561, 0, 'V', 0.46, 0.23, 0.10, 0.9361, 3.69866e-5, 4.0697e-5, 0.60,
     "square:1.0:0.5:0.6,square:0.6:0.3:0.4"},
    {"met1", 68, 36, 28, 0.14, 0.14, 3.0, 0.28, 0.083, 0.14, 'H', 0.34, 0.17, 0.35, 1.3761, 2.57784e-5, 4.0567e-5, 0.60,
     "stagger:2.0:0.8:1.5,square:1.0:0.4:0.8,square:0.6:0.3:0.5"},
    {"met2", 69, 41, 28, 0.14, 0.14, 3.0, 0.28, 0.0676, 0.14, 'V', 0.46, 0.23, 0.35, 2.0061, 1.69423e-5, 3.7759e-5, 0.60,
     "stagger:2.0:0.8:1.5,square:1.0:0.4:0.8,square:0.6:0.3:0.5"},
    {"met3", 70, 34, 28, 0.30, 0.30, 3.0, 0.40, 0.24, 0.20, 'H', 0.68, 0.34, 0.80, 2.7861, 1.23729e-5, 4.0989e-5, 0.60,
     "stagger:2.0:0.8:1.5,square:1.0:0.5:0.8,square:0.8:0.4:0.6"},
    {"met4", 71, 51, 28, 0.30, 0.30, 3.0, 0.40, 0.24, 0.20, 'V', 0.92, 0.46, 0.80, 4.0211, 8.41537e-6, 3.6676e-5, 0.60,
     "stagger:2.0:0.8:1.5,square:1.0:0.5:0.8,square:0.8:0.4:0.6"},
    {"met5", 72, 59, 28, 1.60, 1.60, 0, 0, 4.0, 0.14, 'H', 3.40, 1.70, 1.20, 5.3711, 6.32063e-6, 3.8851e-5, 0.76,
     "square:3.0:1.6:3.0,square:2.0:1.6:1.6"},
};
static const int kNR = (int)(sizeof kRules / sizeof kRules[0]);
static const double kEps0 = 8.854187817e-6;   // pF/um
static const double kFringe = 0.10;           // um, lateral fringe allowance (fill_cap_fdm.jl)

// ------------------------------------------------------------------------------------------------
struct Opts {
    std::map<std::string, std::string> kv;
    std::string get(const std::string& k, const std::string& def = "") const {
        auto it = kv.find(k); return it == kv.end() ? def : it->second;
    }
    std::string lget(const std::string& layer, const std::string& k, const std::string& def = "") const {
        auto it = kv.find(layer + "." + k);
        if (it != kv.end()) return it->second;
        return get(k, def);
    }
};
static std::vector<std::string> split(const std::string& s, char c) {
    std::vector<std::string> v; std::string cur;
    for (char ch : s) { if (ch == c) { v.push_back(cur); cur.clear(); } else cur += ch; }
    if (!cur.empty() || !s.empty()) v.push_back(cur);
    return v;
}

static FILE* g_rep = nullptr;
static bool g_quiet = false;
static void say(const char* fmt, ...) {
    char buf[4096];
    va_list ap; va_start(ap, fmt); vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    fputs(buf, stdout); fflush(stdout);
    if (g_rep) fputs(buf, g_rep);
}

// ------------------------------------------------------------------------------------------------
// Static bucket grid (CSR) over a set of boxes; query reports every box whose bucket meets q.
struct Grid {
    i64 x0 = 0, y0 = 0, B = 4000; int nx = 1, ny = 1;
    std::vector<uint32_t> start, items;
    const std::vector<R>* bx = nullptr;
    void build(const std::vector<R>& b, const R& world, i64 bucket) {
        bx = &b; B = bucket; x0 = world.x1; y0 = world.y1;
        nx = (int)std::max<i64>(1, (world.x2 - world.x1 + B - 1) / B);
        ny = (int)std::max<i64>(1, (world.y2 - world.y1 + B - 1) / B);
        std::vector<uint32_t> cnt((size_t)nx * ny + 1, 0);
        for (auto& r : b) { int a0, a1, c0, c1; span(r, a0, a1, c0, c1); for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) cnt[(size_t)j * nx + i]++; }
        start.assign((size_t)nx * ny + 1, 0);
        for (size_t k = 0; k < (size_t)nx * ny; ++k) start[k + 1] = start[k] + cnt[k];
        items.assign(start.back(), 0);
        std::vector<uint32_t> pos(start.begin(), start.end() - 1);
        for (uint32_t id = 0; id < (uint32_t)b.size(); ++id) {
            int a0, a1, c0, c1; span(b[id], a0, a1, c0, c1);
            for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) items[pos[(size_t)j * nx + i]++] = id;
        }
    }
    void span(const R& r, int& a0, int& a1, int& c0, int& c1) const {
        a0 = (int)std::clamp<i64>((r.x1 - x0) / B, 0, nx - 1); a1 = (int)std::clamp<i64>((r.x2 - x0) / B, 0, nx - 1);
        c0 = (int)std::clamp<i64>((r.y1 - y0) / B, 0, ny - 1); c1 = (int)std::clamp<i64>((r.y2 - y0) / B, 0, ny - 1);
    }
    template <class F> bool any(const R& q, F pred) const {   // stop at the first pred()==true
        if (!bx || bx->empty()) return false;
        int a0, a1, c0, c1; span(q, a0, a1, c0, c1);
        for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) {
            size_t k = (size_t)j * nx + i;
            for (uint32_t p = start[k]; p < start[k + 1]; ++p) if (pred(items[p])) return true;
        }
        return false;
    }
};

// Dynamic bucket grid for the fill placed so far.
struct DynGrid {
    i64 x0 = 0, y0 = 0, B = 8000; int nx = 1, ny = 1;
    std::vector<std::vector<uint32_t>> b;
    std::vector<R> r;
    void init(const R& world, i64 bucket) {
        B = bucket; x0 = world.x1; y0 = world.y1;
        nx = (int)std::max<i64>(1, (world.x2 - world.x1 + B - 1) / B);
        ny = (int)std::max<i64>(1, (world.y2 - world.y1 + B - 1) / B);
        b.assign((size_t)nx * ny, {}); r.clear();
    }
    void span(const R& q, int& a0, int& a1, int& c0, int& c1) const {
        a0 = (int)std::clamp<i64>((q.x1 - x0) / B, 0, nx - 1); a1 = (int)std::clamp<i64>((q.x2 - x0) / B, 0, nx - 1);
        c0 = (int)std::clamp<i64>((q.y1 - y0) / B, 0, ny - 1); c1 = (int)std::clamp<i64>((q.y2 - y0) / B, 0, ny - 1);
    }
    void add(const R& q) {
        uint32_t id = (uint32_t)r.size(); r.push_back(q);
        int a0, a1, c0, c1; span(q, a0, a1, c0, c1);
        for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) b[(size_t)j * nx + i].push_back(id);
    }
    bool hits(const R& q) const {   // open overlap with any stored box
        if (r.empty()) return false;
        int a0, a1, c0, c1; span(q, a0, a1, c0, c1);
        for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i)
            for (uint32_t id : b[(size_t)j * nx + i]) if (open_ov(q, r[id])) return true;
        return false;
    }
};

// ------------------------------------------------------------------------------------------------
// Union area and perimeter of a set of boxes (sweep over x, segment tree over compressed y).
struct Measure { double area = 0, perim = 0; };
static Measure union_measure_1(std::vector<R>& bs, bool want_perim, double& vert_perim) {
    vert_perim = 0;
    Measure m;
    if (bs.empty()) return m;
    if (bs.size() == 1) {
        i64 w = W(bs[0]), h = H(bs[0]);
        if (w > 0 && h > 0) {
            m.area = (double)w * (double)h;
            if (want_perim) { m.perim = 2.0 * (double)h; vert_perim = 2.0 * (double)w; }
        }
        return m;
    }
    std::vector<i64> ys; ys.reserve(bs.size() * 2);
    for (auto& b : bs) { ys.push_back(b.y1); ys.push_back(b.y2); }
    std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    int n = (int)ys.size() - 1;
    if (n <= 0) return m;
    std::vector<int> cnt(4 * n, 0); std::vector<i64> len(4 * n, 0); std::vector<int> segs(4 * n, 0);
    std::vector<char> lc(4 * n, 0), rc(4 * n, 0);
    struct Ev { i64 x; int d; int lo, hi; };
    std::vector<Ev> ev; ev.reserve(bs.size() * 2);
    for (auto& b : bs) {
        int lo = (int)(std::lower_bound(ys.begin(), ys.end(), b.y1) - ys.begin());
        int hi = (int)(std::lower_bound(ys.begin(), ys.end(), b.y2) - ys.begin());
        if (lo >= hi || b.x1 >= b.x2) continue;
        ev.push_back({b.x1, +1, lo, hi}); ev.push_back({b.x2, -1, lo, hi});
    }
    std::sort(ev.begin(), ev.end(), [](const Ev& a, const Ev& b) { return a.x < b.x || (a.x == b.x && a.d > b.d); });
    // node covers [l, r) of the compressed intervals
    std::function<void(int, int, int, int, int, int)> upd = [&](int node, int l, int r, int lo, int hi, int d) {
        if (hi <= l || r <= lo) return;
        if (lo <= l && r <= hi) cnt[node] += d;
        else { int mid = (l + r) / 2; upd(2 * node, l, mid, lo, hi, d); upd(2 * node + 1, mid, r, lo, hi, d); }
        if (cnt[node] > 0) { len[node] = ys[r] - ys[l]; segs[node] = 1; lc[node] = rc[node] = 1; }
        else if (r - l == 1) { len[node] = 0; segs[node] = 0; lc[node] = rc[node] = 0; }
        else {
            len[node] = len[2 * node] + len[2 * node + 1];
            segs[node] = segs[2 * node] + segs[2 * node + 1] - ((rc[2 * node] && lc[2 * node + 1]) ? 1 : 0);
            lc[node] = lc[2 * node]; rc[node] = rc[2 * node + 1];
        }
    };
    i64 prevlen = 0; int prevsegs = 0; i64 px = ev[0].x;
    for (size_t i = 0; i < ev.size();) {
        i64 x = ev[i].x;
        m.area += (double)prevlen * (double)(x - px);
        if (want_perim) vert_perim += 2.0 * prevsegs * (double)(x - px);   // horizontal edges
        while (i < ev.size() && ev[i].x == x) { upd(1, 0, n, ev[i].lo, ev[i].hi, ev[i].d); ++i; }
        if (want_perim) m.perim += (double)std::llabs(len[1] - prevlen);   // vertical edges
        prevlen = len[1]; prevsegs = segs[1]; px = x;
    }
    return m;
}
static Measure union_measure(std::vector<R>& bs, bool want_perim) {
    double hp = 0;
    Measure m = union_measure_1(bs, want_perim, hp);
    m.perim += hp;
    return m;
}

// ------------------------------------------------------------------------------------------------
// Input
struct Input {
    double dbu = 0.001;             // um per dbu
    std::string top;
    std::map<std::pair<int, int>, std::vector<R>> shapes;   // (gds layer, datatype) -> boxes
    R bbox{0, 0, 0, 0}; bool have_bbox = false;
    long long nonrect = 0, nonman = 0;
    struct Text { int l, d; i64 x, y; std::string s; };
    std::vector<Text> texts;   // only when the layout model was opened (not on the streaming path)
};
static bool want_layer(int l) {
    if (l == 235 || l == 76 || (l >= 66 && l <= 72)) return true;
    for (int i = 0; i < kNR; ++i) if (kRules[i].fill_l == l) return true;
    return false;
}
struct StreamCtx { Input* in; bool need_full = false; };
static void stream_cb(void* ud, const char*, int layer, int dt, int kind, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    auto* c = (StreamCtx*)ud;
    if (c->need_full || !want_layer(layer)) return;
    if (kind != 2) { c->need_full = true; return; }
    if (x2 <= x1 || y2 <= y1) return;
    c->in->shapes[{layer, dt}].push_back(R{x1, y1, x2, y2});
}
struct PolyCtx { Input* in; };
static void poly_cb(void* ud, const char*, int layer, int dt, int, int npts, const int64_t* xs, const int64_t* ys) {
    auto* c = (PolyCtx*)ud;
    if (!want_layer(layer) || npts < 3) return;
    std::vector<ldbgeom::Pt> v;
    for (int i = 0; i < npts; ++i) v.push_back({xs[i], ys[i]});
    if (v.size() > 1 && v.front().x == v.back().x && v.front().y == v.back().y) v.pop_back();
    std::vector<ldbgeom::Rect> out;
    auto& dst = c->in->shapes[{layer, dt}];
    if (ldbgeom::is_manhattan(v)) {
        ldbgeom::fracture_manhattan(v, out);
        if (v.size() != 4) c->in->nonrect++;
        for (auto& r : out) if (r[2] > r[0] && r[3] > r[1]) dst.push_back(R{r[0], r[1], r[2], r[3]});
    } else {
        // any-angle: the bounding box (conservative as an obstruction)
        c->in->nonman++;
        i64 x1 = v[0].x, x2 = v[0].x, y1 = v[0].y, y2 = v[0].y;
        for (auto& p : v) { x1 = std::min(x1, p.x); x2 = std::max(x2, p.x); y1 = std::min(y1, p.y); y2 = std::max(y2, p.y); }
        dst.push_back(R{x1, y1, x2, y2});
    }
}
static int rule_by_gds_early(int g) { for (int i = 0; i < kNR; ++i) if (kRules[i].gds == g) return i; return -1; }

static bool load_input(const char* path, Input& in, const std::string& pnmode, std::string& err) {
    char eb[512] = {0};
    bool is_oas = false;
    uint64_t file_sz = 0;
    {
        struct stat st;
        if (stat(path, &st) == 0 && st.st_size > 0) file_sz = (uint64_t)st.st_size;
        FILE* fp = fopen(path, "rb");
        if (!fp) { err = std::string("cannot open ") + path; return false; }
        char m[32] = {0}; size_t n = fread(m, 1, sizeof m, fp); fclose(fp);
        is_oas = oasis_codec::magic_length(m, n) != 0;
    }
    if (is_oas) {
        int ncells = 0;
        ldb_oas_info_t* info = ldb_oas_info_open(path, eb, sizeof eb);
        if (info) {
            double u = ldb_oas_info_unit(info);
            if (u > 0) in.dbu = 1.0 / u;
            char tn[1024] = {0};
            if (ldb_oas_info_top(info, tn, sizeof tn) == 0 || tn[0]) in.top = tn;
            ncells = ldb_oas_info_n_cells(info);
            ldb_oas_info_close(info);
        }
        if (ncells <= 1) {
            StreamCtx c{&in};
            int rc = ldb_stream_boxes(path, stream_cb, &c, eb, sizeof eb);
            if (rc == 0 && !c.need_full) return true;
            in.shapes.clear();
        }
    }
    // Fast parallel layer-selective flatten path for Manhattan hierarchical or path-bearing layouts:
    // oasis.cpp / gdsii.cpp already fracture rectangles, Manhattan polygons, and Manhattan paths
    // into LdbCell::boxes and record any non-Manhattan / round approximations in approx_layers.
    {
        ldb_open_opts_t oo; memset(&oo, 0, sizeof oo);
        if (pnmode == "none" || (pnmode != "labels" && file_sz >= (16ULL << 20))) {
            oo.flags = LDB_OPEN_LOW_MEMORY | LDB_OPEN_GEOMETRY_ONLY;
            oo.large_cell_box_threshold = UINT64_MAX;
        } else {
            oo.flags = LDB_OPEN_DEFAULT;
        }
        ldb_file_t* f = ldb_open_opts(path, &oo, eb, sizeof eb);
        if (!f) { err = std::string("cannot read ") + path + ": " + eb; return false; }
        double dpm = ldb_dbu_per_micron(f);
        if (dpm > 0) in.dbu = 1.0 / dpm;
        if (in.top.empty() && ldb_top_cell_count(f) > 0) {
            const char* tn = ldb_top_cell_name(f, 0);
            if (tn && tn[0]) in.top = tn;
        }
        const LdbFile* fi = (const LdbFile*)f;
        bool want_approx = false;
        for (const auto& ld : fi->approx_layers) {
            if (want_layer(ld.first)) { want_approx = true; break; }
        }
        if (!want_approx) {
            if (!(fi->open_flags & LDB_OPEN_GEOMETRY_ONLY) && pnmode != "none") {
                bool has_beol_text = false;
                for (const auto& cell : fi->cells) {
                    for (const auto& tx : cell.texts) {
                        if (rule_by_gds_early(tx.layer) >= 0) { has_beol_text = true; break; }
                    }
                    if (has_beol_text) break;
                }
                if (has_beol_text) {
                    ldb_iterate_texts_flat(f, [](void* ud, const char*, int l, int t, int64_t x, int64_t y, const char* str) {
                        if (rule_by_gds_early(l) >= 0)
                            ((Input*)ud)->texts.push_back({l, t, x, y, str ? str : ""});
                    }, &in);
                }
            }
            int consumed = 0;
            ldb_flat_plan_t* plan = ldb_flat_plan_create(f, in.top.empty() ? nullptr : in.top.c_str(), 1, &consumed);
            ldb_close(f);
            if (plan) {
                bool plan_ok = true;
                int nl = ldb_flat_plan_nlayers(plan);
                for (int i = 0; i < nl; ++i) {
                    int l = 0, dt = 0; int64_t nb = 0;
                    if (ldb_flat_plan_layer(plan, i, &l, &dt, &nb) != 0 || !want_layer(l) || nb <= 0) continue;
                    auto& dst = in.shapes[{l, dt}];
                    size_t old = dst.size();
                    dst.resize(old + (size_t)nb);
                    int64_t ext[4] = {0}, bad[5] = {0};
                    if (ldb_flat_plan_fill_i32(plan, i, (int32_t*)(dst.data() + old), nb, ext, bad) != 0) {
                        plan_ok = false; break;
                    }
                }
                ldb_flat_plan_free(plan);
                if (plan_ok) return true;
                in.shapes.clear();
            }
            in.texts.clear();
        } else {
            ldb_close(f);
        }
    }
    ldb_open_opts_t oo; memset(&oo, 0, sizeof oo); oo.flags = LDB_OPEN_SHAPES;
    ldb_file_t* f = ldb_open_opts(path, &oo, eb, sizeof eb);
    if (!f) { err = std::string("cannot read ") + path + ": " + eb; return false; }
    double dpm = ldb_dbu_per_micron(f);
    if (dpm > 0) in.dbu = 1.0 / dpm;
    PolyCtx c{&in};
    if (in.top.empty()) {   // first unindented line of the hierarchy print = a top cell
        char* buf = nullptr; size_t len = 0;
        FILE* ms = open_memstream(&buf, &len);
        if (ms) {
            ldb_print_hierarchy(f, ms); fclose(ms);
            std::string h(buf ? buf : "", len); free(buf);
            size_t e = h.find('\n');
            std::string first = h.substr(0, e);
            if (!first.empty() && first[0] != ' ') in.top = first;
        }
    }
    ldb_iterate_polygons_flat(f, poly_cb, &c);
    ldb_iterate_texts_flat(f, [](void* ud, const char*, int l, int t, int64_t x, int64_t y, const char* str) {
        ((Input*)ud)->texts.push_back({l, t, x, y, str ? str : ""});
    }, &in);
    ldb_close(f);
    return true;
}

// ------------------------------------------------------------------------------------------------
// Patterns
struct Pass {
    std::string kind;              // square stagger bar brick slot track
    i64 sx = 0, sy = 0;            // tile footprint
    i64 px = 0, py = 0;            // lattice pitch
    i64 shift = 0;                 // odd-row x (H) / y (V) shift
    i64 keep = 0, gap = 0;         // keepout to conductors, gap to other fill
    std::vector<R> rects;          // tile geometry relative to its lower-left corner
    // track
    i64 tw = 0, every = 1, lmax = 0, lmin = 0;
    std::string spec;
};

struct LayerCfg {
    const Rule* r; int idx;
    std::vector<Pass> passes;
    double target, maxd, gmax;
};

static i64 snap_up(i64 v, i64 g) { return ((v + g - 1) / g) * g; }
static i64 snap_dn(i64 v, i64 g) { i64 q = v / g; if (v < 0 && q * g != v) --q; return q * g; }

static bool make_pass(const std::string& spec, const Rule& r, double dbu, i64 grid, Pass& p, std::string& err) {
    auto f = split(spec, ':');
    p.spec = spec; p.kind = f[0];
    auto U = [&](size_t i, double def) -> i64 {
        double v = i < f.size() && !f[i].empty() ? atof(f[i].c_str()) : def;
        return snap_up((i64)llround(v / dbu), grid);
    };
    i64 wmin = snap_up((i64)llround(r.w / dbu), grid), smin = snap_up((i64)llround(r.s / dbu), grid);
    i64 hugew = r.huge_w > 0 ? (i64)llround(r.huge_w / dbu) : 0, huges = r.huge_s > 0 ? snap_up((i64)llround(r.huge_s / dbu), grid) : 0;
    double amin = r.area / (dbu * dbu), hmin = r.hole / (dbu * dbu);
    bool horiz = r.dir == 'H';
    if (p.kind == "square" || p.kind == "stagger") {
        i64 S = U(1, 1.0), G = U(2, 0.5); p.keep = U(3, 0.5);
        p.sx = p.sy = S; p.px = p.py = S + G; p.gap = G;
        p.shift = p.kind == "stagger" ? snap_dn((S + G) / 2, grid) : 0;
        p.rects = {R{0, 0, S, S}};
    } else if (p.kind == "bar" || p.kind == "brick") {
        i64 L = U(1, 4.0), Wd = U(2, 0.5), G = U(3, 0.5); p.keep = U(4, 0.5);
        p.sx = horiz ? L : Wd; p.sy = horiz ? Wd : L; p.px = p.sx + G; p.py = p.sy + G; p.gap = G;
        p.shift = p.kind == "brick" ? snap_dn((L + G) / 2, grid) : 0;
        p.rects = {R{0, 0, p.sx, p.sy}};
    } else if (p.kind == "slot") {
        i64 S = U(1, 5.0), G = U(2, 0.6); p.keep = U(3, 0.8);
        i64 BW = U(4, 0.8), SW = U(5, 0.4);
        p.sx = p.sy = S; p.px = p.py = S + G; p.gap = G;
        // slots run along the preferred direction: end strips BW, then bars BW / slots SW alternate
        i64 inner = S - 2 * BW;
        if (inner <= 0) { err = "slot: S must exceed 2*BW"; return false; }
        (void)horiz;
        int k = (int)((S - BW) / (BW + SW));    // number of slots
        if (k < 1) { err = "slot: no room for a slot"; return false; }
        i64 used = (i64)k * SW + (i64)(k + 1) * BW;
        i64 extra = snap_dn((S - used) / 2, grid);   // widen the outer bars
        std::vector<R> rr;
        // in tile-local coordinates for a horizontal layer: slots horizontal (long in x)
        i64 pos = 0;
        std::vector<std::pair<i64, i64>> bars;   // across-direction bar intervals
        for (int i = 0; i <= k; ++i) {
            i64 bw = BW + ((i == 0 || i == k) ? extra : 0);
            if (i == k) bw = S - pos;
            bars.push_back({pos, pos + bw});
            pos += bw + SW;
        }
        for (auto& b : bars) {
            if (horiz) rr.push_back(R{0, b.first, S, b.second});     // horizontal bars, full length
            else rr.push_back(R{b.first, 0, b.second, S});
        }
        // end strips connect the bars: the slots are holes of length S - 2*BW
        for (size_t i = 0; i + 1 < bars.size(); ++i) {
            i64 a = bars[i].second, b = bars[i + 1].first;
            if (horiz) { rr.push_back(R{0, a, BW, b}); rr.push_back(R{S - BW, a, S, b}); }
            else { rr.push_back(R{a, 0, b, BW}); rr.push_back(R{a, S - BW, b, S}); }
        }
        p.rects = rr;
        if ((double)SW * (double)inner < hmin) { err = "slot: slot (hole) area below the hole-area rule"; return false; }
        if (SW < smin) { err = "slot: slot width below the spacing rule"; return false; }
        if (BW < wmin) { err = "slot: bar width below the width rule"; return false; }
    } else if (p.kind == "track") {
        p.tw = U(1, std::max(r.w * 2, r.w)); p.gap = U(2, r.s * 2); p.keep = U(3, 0.5);
        p.every = f.size() > 4 && !f[4].empty() ? std::max(1, atoi(f[4].c_str())) : 2;
        p.lmax = U(5, 10.0);
        i64 pitch = (i64)llround(r.pitch / dbu) * p.every;
        if (pitch - p.tw < smin || (p.tw >= hugew && hugew > 0 && pitch - p.tw < huges)) {
            err = "track: width too large for the track pitch x every (spacing rule)"; return false;
        }
        p.lmin = snap_up((i64)std::ceil(std::max(amin / (double)p.tw, 2.0 * (double)p.tw)), grid);
        if (p.lmax < p.lmin) p.lmax = p.lmin;
        p.sx = p.sy = 0;
    } else { err = "unknown pattern " + p.kind; return false; }
    if (p.kind != "track") {
        for (auto& x : p.rects) if (std::min(W(x), H(x)) < wmin) { err = p.spec + ": shape narrower than the width rule"; return false; }
        double a = 0; for (auto& x : p.rects) a += (double)W(x) * (double)H(x);
        if (a < amin) { err = p.spec + ": tile area below the area rule"; return false; }
        if (p.gap < smin) { err = p.spec + ": gap below the spacing rule"; return false; }
        bool huge = hugew > 0 && std::min(p.sx, p.sy) >= hugew && p.kind != "slot";
        if (huge && p.gap < huges) { err = p.spec + ": huge tiles need the huge-metal spacing"; return false; }
    }
    i64 kmin = std::max(smin, huges);
    if (p.keep < kmin) { err = p.spec + ": keepout below the (huge) spacing rule"; return false; }
    // fill of different passes must keep the larger of the two gaps; use at least kmin
    p.gap = std::max(p.gap, kmin);
    // mutation testing only (regress/metalfill): MF_MUTATE=keep puts fill one grid step from the
    // conductors, MF_MUTATE=gap one grid step from each other; the DRC decks must then fail
    if (const char* m = getenv("MF_MUTATE")) {
        if (!strcmp(m, "keep")) p.keep = grid;
        if (!strcmp(m, "touch")) p.keep = 0;   // fill may abut conductors: LVS must fail
        if (!strcmp(m, "gap") && p.kind != "track") { p.gap = grid; p.px = p.sx + grid; p.py = p.sy + grid; p.shift = 0; }
    }
    return true;
}

// ------------------------------------------------------------------------------------------------
// Nets: lock-free atomic union-find over li1/met1..met5 (datatypes 20, 16) and their cuts.
struct AtomicNets {
    std::unique_ptr<std::atomic<uint32_t>[]> par;
    size_t sz = 0;
    void init(size_t n, int threads) {
        sz = n;
        par.reset(new std::atomic<uint32_t>[n]);
        int T = (n >= 100000) ? std::max(1, threads) : 1;
        if (T <= 1) {
            for (size_t i = 0; i < n; ++i) par[i].store((uint32_t)i, std::memory_order_relaxed);
        } else {
            std::vector<std::thread> th;
            for (int t = 0; t < T; ++t) th.emplace_back([&, t]() {
                size_t s = (n * (size_t)t) / (size_t)T, e = (n * (size_t)(t + 1)) / (size_t)T;
                for (size_t i = s; i < e; ++i) par[i].store((uint32_t)i, std::memory_order_relaxed);
            });
            for (auto& x : th) x.join();
        }
    }
    uint32_t find(uint32_t x) {
        while (true) {
            uint32_t p = par[x].load(std::memory_order_relaxed);
            if (p == x) return x;
            uint32_t gp = par[p].load(std::memory_order_relaxed);
            if (p != gp) par[x].compare_exchange_weak(p, gp, std::memory_order_relaxed);
            x = p;
        }
    }
    void unite(uint32_t a, uint32_t b) {
        while (true) {
            a = find(a); b = find(b);
            if (a == b) return;
            if (a < b) std::swap(a, b);
            if (par[a].compare_exchange_weak(a, b, std::memory_order_relaxed)) return;
        }
    }
};
struct RouteLayer {            // one routing layer's conductors with net ids
    std::vector<R> b; std::vector<uint32_t> net; Grid g;
};
struct Conn {
    bool on = false;
    RouteLayer rl[kNR];        // indexed like kRules
    std::vector<double> C;     // pF per net (wire area + fringe)
    std::vector<double> used;  // pF of fill coupling assigned so far
    size_t nnets = 0;
    std::vector<char> supply;  // power / ground nets: static, exempt from the timing budget
};

static int rule_by_gds(int g) { for (int i = 0; i < kNR; ++i) if (kRules[i].gds == g) return i; return -1; }

// c_scale: the LEF area + fringe model scaled so that it does not exceed the isolated-wire field
// solution (fill_cap_fdm.jl: met1 0.0847 vs 0.0744 fF/um, met3 0.0857 vs 0.0988), i.e. C(net) is
// not overestimated and dC/C is not underestimated
static void build_nets(Input& in, const R& world, Conn& cn, int threads, const std::string& pnmode, double c_scale) {
    auto t0 = std::chrono::steady_clock::now();
    int T = std::max(1, threads);
    // routing boxes
    std::vector<size_t> base(kNR + 6, 0);
    size_t tot = 0;
    for (int i = 0; i < kNR; ++i) {
        auto& L = cn.rl[i];
        for (int dt : {20, 16}) {
            auto it = in.shapes.find({kRules[i].gds, dt});
            if (it != in.shapes.end()) L.b.insert(L.b.end(), it->second.begin(), it->second.end());
        }
        base[i] = tot; tot += L.b.size();
    }
    // cuts: mcon 67:44 (li1-met1), via 68:44 ... via4 71:44
    const std::vector<R>* cuts[5] = {nullptr, nullptr, nullptr, nullptr, nullptr};
    size_t cut_sz[5] = {0, 0, 0, 0, 0}, cbase[5] = {0, 0, 0, 0, 0};
    for (int k = 0; k < 5; ++k) {
        auto it = in.shapes.find({67 + k, 44});
        if (it != in.shapes.end()) { cuts[k] = &it->second; cut_sz[k] = it->second.size(); }
        cbase[k] = tot; tot += cut_sz[k];
    }
    AtomicNets uf; uf.init(tot, T);
    // Build all 6 routing layer grids in parallel
    {
        int Tg = std::min(T, kNR);
        std::vector<std::thread> th;
        for (int t = 0; t < Tg; ++t) th.emplace_back([&, t]() {
            for (int i = t; i < kNR; i += Tg) cn.rl[i].g.build(cn.rl[i].b, world, 2000);
        });
        for (auto& x : th) x.join();
    }
    // Same-layer contact (edge or overlap; corner-only contact does not connect), parallelized per layer
    for (int i = 0; i < kNR; ++i) {
        auto& L = cn.rl[i];
        uint32_t nb = (uint32_t)L.b.size();
        if (nb == 0) continue;
        int Tl = (nb >= 4096) ? T : 1;
        std::vector<std::thread> th;
        for (int t = 0; t < Tl; ++t) th.emplace_back([&, t]() {
            uint32_t a0 = (uint32_t)(((uint64_t)nb * (uint64_t)t) / (uint64_t)Tl);
            uint32_t a1 = (uint32_t)(((uint64_t)nb * (uint64_t)(t + 1)) / (uint64_t)Tl);
            for (uint32_t a = a0; a < a1; ++a) {
                const R& ra = L.b[a];
                L.g.any(ra, [&](uint32_t c) {
                    if (c <= a) return false;
                    const R& rb = L.b[c];
                    i64 xo = (i64)std::min(ra.x2, rb.x2) - (i64)std::max(ra.x1, rb.x1);
                    i64 yo = (i64)std::min(ra.y2, rb.y2) - (i64)std::max(ra.y1, rb.y1);
                    if (xo >= 0 && yo >= 0 && (xo > 0 || yo > 0)) uf.unite((uint32_t)(base[i] + a), (uint32_t)(base[i] + c));
                    return false;
                });
            }
        });
        for (auto& x : th) x.join();
    }
    // Cut-to-routing contact, parallelized across cuts
    for (int k = 0; k < 5; ++k) {
        if (!cuts[k] || cut_sz[k] == 0) continue;
        const auto& cv = *cuts[k];
        int lo = rule_by_gds(67 + k), hi = rule_by_gds(68 + k);
        uint32_t nc = (uint32_t)cv.size();
        int Tl = (nc >= 4096) ? T : 1;
        std::vector<std::thread> th;
        for (int t = 0; t < Tl; ++t) th.emplace_back([&, t]() {
            uint32_t a0 = (uint32_t)(((uint64_t)nc * (uint64_t)t) / (uint64_t)Tl);
            uint32_t a1 = (uint32_t)(((uint64_t)nc * (uint64_t)(t + 1)) / (uint64_t)Tl);
            for (uint32_t a = a0; a < a1; ++a) {
                const R& ca = cv[a];
                for (int li : {lo, hi}) {
                    if (li < 0) continue;
                    auto& L = cn.rl[li];
                    L.g.any(ca, [&](uint32_t c) {
                        if (open_ov(ca, L.b[c])) uf.unite((uint32_t)(cbase[k] + a), (uint32_t)(base[li] + c));
                        return false;
                    });
                }
            }
        });
        for (auto& x : th) x.join();
    }
    // compact net ids (deterministic sequential assignment)
    std::vector<uint32_t> id(tot, UINT32_MAX); uint32_t n = 0;
    for (int i = 0; i < kNR; ++i) {
        auto& L = cn.rl[i]; L.net.resize(L.b.size());
        for (size_t a = 0; a < L.b.size(); ++a) {
            uint32_t r = uf.find((uint32_t)(base[i] + a));
            if (id[r] == UINT32_MAX) id[r] = n++;
            L.net[a] = id[r];
        }
    }
    std::vector<uint32_t>().swap(id);
    uf.par.reset();
    cn.nnets = n; cn.C.assign(n, 0.0); cn.used.assign(n, 0.0);
    // C per net: per routing layer, O(N) counting-sort grouping by net id + parallel union_measure
    double dbu = in.dbu;
    std::vector<uint32_t> cnt, off, active_nets;
    for (int i = 0; i < kNR; ++i) {
        auto& L = cn.rl[i];
        if (L.b.empty()) continue;
        cnt.assign(n, 0);
        for (uint32_t nn : L.net) cnt[nn]++;
        active_nets.clear();
        off.resize(n + 1);
        uint32_t cur = 0;
        for (uint32_t nn = 0; nn < n; ++nn) {
            off[nn] = cur;
            if (cnt[nn] > 0) { active_nets.push_back(nn); cur += cnt[nn]; }
        }
        off[n] = cur;
        std::vector<uint32_t> pos(off.begin(), off.begin() + n);
        std::vector<R> sorted_boxes(L.b.size());
        for (size_t a = 0; a < L.b.size(); ++a) {
            sorted_boxes[pos[L.net[a]]++] = L.b[a];
        }
        size_t ng = active_nets.size();
        int Tl = (ng >= 1024) ? T : 1;
        std::vector<std::thread> th;
        for (int t = 0; t < Tl; ++t) th.emplace_back([&, t]() {
            size_t g0 = (ng * (size_t)t) / (size_t)Tl, g1 = (ng * (size_t)(t + 1)) / (size_t)Tl;
            std::vector<R> grp;
            for (size_t gi = g0; gi < g1; ++gi) {
                uint32_t nn = active_nets[gi];
                uint32_t s = off[nn], e = off[nn] + cnt[nn];
                Measure m;
                if (e - s == 1) {
                    const R& b0 = sorted_boxes[s];
                    i64 w = W(b0), h = H(b0);
                    if (w > 0 && h > 0) { m.area = (double)w * (double)h; m.perim = 2.0 * (double)(w + h); }
                } else {
                    grp.assign(sorted_boxes.begin() + s, sorted_boxes.begin() + e);
                    m = union_measure(grp, true);
                }
                // Each nn appears at most once in active_nets on layer i, so cn.C[nn] has no cross-thread sharing.
                cn.C[nn] += c_scale * (kRules[i].cpersq * m.area * dbu * dbu + kRules[i].edgecap * m.perim * dbu);
            }
        });
        for (auto& x : th) x.join();
    }
    cn.on = true;
    // supply nets: labelled VPWR/VGND/VDD/VSS/vccd*/vssd*/VPB/VNB (when texts were read), else
    // (power_nets=auto) the nets whose wire C is at least 20x that of the largest other net --
    // a std-cell power grid is orders of magnitude larger than any signal net
    cn.supply.assign(n, 0);
    {
        auto is_pwr = [](std::string t) {
            for (auto& ch : t) ch = (char)toupper((unsigned char)ch);
            for (const char* k : {"VPWR", "VGND", "VDD", "VSS", "VCCD", "VSSD", "VCCA", "VSSA", "VPB", "VNB", "GND"})
                if (t.rfind(k, 0) == 0) return true;
            return false;
        };
        size_t lab = 0;
        if (pnmode != "none") for (auto& tx : in.texts) {
            if (!is_pwr(tx.s)) continue;
            int li = rule_by_gds(tx.l);
            if (li < 0) continue;
            auto& L = cn.rl[li];
            R q{tx.x, tx.y, tx.x + 1, tx.y + 1};
            L.g.any(q, [&](uint32_t c) {
                const R& b = L.b[c];
                if (b.x1 <= tx.x && tx.x <= b.x2 && b.y1 <= tx.y && tx.y <= b.y2) { if (!cn.supply[L.net[c]]) lab++; cn.supply[L.net[c]] = 1; }
                return false;
            });
        }
        if (lab == 0 && pnmode == "auto" && n > 1) {
            std::vector<uint32_t> o(n); std::iota(o.begin(), o.end(), 0u);
            std::sort(o.begin(), o.end(), [&](uint32_t a, uint32_t b) { return cn.C[a] > cn.C[b]; });
            for (size_t k = 0; k + 1 < o.size() && k < 4; ++k)
                if (cn.C[o[k]] >= 20.0 * cn.C[o[k + 1]]) { for (size_t j = 0; j <= k; ++j) cn.supply[o[j]] = 1; break; }
        }
        std::vector<uint32_t> o(n); std::iota(o.begin(), o.end(), 0u);
        std::sort(o.begin(), o.end(), [&](uint32_t a, uint32_t b) { return cn.C[a] > cn.C[b]; });
        std::string top;
        for (size_t k = 0; k < std::min<size_t>(4, n); ++k) {
            char b[96]; snprintf(b, sizeof b, " #%u:%.3fpF%s", o[k], cn.C[o[k]], cn.supply[o[k]] ? "(supply)" : ""); top += b;
        }
        size_t ns = 0; for (char c : cn.supply) ns += c;
        say("METALFILL supply nets: %zu (%s); largest nets by C:%s\n", ns, lab ? "labels" : (pnmode == "auto" ? "auto: C >= 20x the next net" : "none"), top.c_str());
    }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    size_t ncuts_all = cut_sz[0] + cut_sz[1] + cut_sz[2] + cut_sz[3] + cut_sz[4];
    say("METALFILL nets: %zu conductor boxes, %zu cuts, %u nets (union-find li1..met5 + mcon/via..via4), %.2f s\n",
        tot - ncuts_all, ncuts_all, n, dt);
}

// ------------------------------------------------------------------------------------------------
// Density cells (step x step, clipped to the die), windows as in MAGPARSER `exec density`.
struct Cells {
    i64 ex0, ey0, ex1, ey1, s; int nx, ny;
    std::vector<double> A;     // cell area (clipped)
    std::vector<double> m;     // metal area
    int idx(i64 x, i64 y) const {
        int i = (int)std::clamp<i64>((x - ex0) / s, 0, nx - 1), j = (int)std::clamp<i64>((y - ey0) / s, 0, ny - 1);
        return j * nx + i;
    }
    void init(const R& die, i64 step) {
        ex0 = die.x1; ey0 = die.y1; ex1 = die.x2; ey1 = die.y2; s = step;
        nx = (int)((ex1 - ex0 + s - 1) / s); ny = (int)((ey1 - ey0 + s - 1) / s);
        A.assign((size_t)nx * ny, 0); m.assign((size_t)nx * ny, 0);
        for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i)
            A[(size_t)j * nx + i] = (double)(std::min(ex0 + (i + 1) * s, ex1) - (ex0 + i * s)) * (double)(std::min(ey0 + (j + 1) * s, ey1) - (ey0 + j * s));
    }
    template <class F> void clip(const R& r, F f) const {   // f(cell, area)
        i64 bx0 = std::max<i64>(r.x1, ex0), by0 = std::max<i64>(r.y1, ey0), bx1 = std::min<i64>(r.x2, ex1), by1 = std::min<i64>(r.y2, ey1);
        if (bx1 <= bx0 || by1 <= by0) return;
        int cx0 = (int)((bx0 - ex0) / s), cx1 = (int)((bx1 - 1 - ex0) / s), cy0 = (int)((by0 - ey0) / s), cy1 = (int)((by1 - 1 - ey0) / s);
        for (int j = cy0; j <= cy1; ++j) {
            i64 oy0 = std::max(by0, ey0 + j * s), oy1 = std::min(by1, ey0 + (j + 1) * s);
            for (int i = cx0; i <= cx1; ++i) {
                i64 ox0 = std::max(bx0, ex0 + i * s), ox1 = std::min(bx1, ex0 + (i + 1) * s);
                f(j * nx + i, (double)(ox1 - ox0) * (double)(oy1 - oy0));
            }
        }
    }
    // exact union area per cell of possibly overlapping boxes (flat CSR + multi-threaded sweep)
    void add_union(const std::vector<R>& bs, int threads = 1) {
        size_t nc = (size_t)nx * (size_t)ny;
        if (bs.empty() || nc == 0) return;
        std::vector<size_t> cnt(nc, 0);
        for (auto& r : bs) {
            i64 bx0 = std::max<i64>(r.x1, ex0), by0 = std::max<i64>(r.y1, ey0), bx1 = std::min<i64>(r.x2, ex1), by1 = std::min<i64>(r.y2, ey1);
            if (bx1 <= bx0 || by1 <= by0) continue;
            int cx0 = (int)((bx0 - ex0) / s), cx1 = (int)((bx1 - 1 - ex0) / s), cy0 = (int)((by0 - ey0) / s), cy1 = (int)((by1 - 1 - ey0) / s);
            for (int j = cy0; j <= cy1; ++j) for (int i = cx0; i <= cx1; ++i) cnt[(size_t)j * nx + i]++;
        }
        std::vector<size_t> off(nc + 1, 0);
        for (size_t k = 0; k < nc; ++k) off[k + 1] = off[k] + cnt[k];
        if (off[nc] == 0) return;
        std::vector<R> flat(off[nc]);
        std::vector<size_t> pos(off.begin(), off.begin() + nc);
        for (auto& r : bs) {
            i64 bx0 = std::max<i64>(r.x1, ex0), by0 = std::max<i64>(r.y1, ey0), bx1 = std::min<i64>(r.x2, ex1), by1 = std::min<i64>(r.y2, ey1);
            if (bx1 <= bx0 || by1 <= by0) continue;
            int cx0 = (int)((bx0 - ex0) / s), cx1 = (int)((bx1 - 1 - ex0) / s), cy0 = (int)((by0 - ey0) / s), cy1 = (int)((by1 - 1 - ey0) / s);
            for (int j = cy0; j <= cy1; ++j) for (int i = cx0; i <= cx1; ++i)
                flat[pos[(size_t)j * nx + i]++] = R{std::max(bx0, ex0 + i * s), std::max(by0, ey0 + j * s),
                                                    std::min(bx1, ex0 + (i + 1) * s), std::min(by1, ey0 + (j + 1) * s)};
        }
        int T = (nc >= 64) ? std::max(1, threads) : 1;
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) th.emplace_back([&, t]() {
            size_t k0 = (nc * (size_t)t) / (size_t)T, k1 = (nc * (size_t)(t + 1)) / (size_t)T;
            std::vector<R> sub;
            for (size_t k = k0; k < k1; ++k) {
                if (off[k] == off[k + 1]) continue;
                sub.assign(flat.begin() + off[k], flat.begin() + off[k + 1]);
                m[k] += union_measure(sub, false).area;
            }
        });
        for (auto& x : th) x.join();
    }
    struct Stat { double gl, lo, hi; i64 lox, loy, hix, hiy; int nwin, nbad; };
    Stat windows(int mw, double dmin, double dmax, double dbu, FILE* csv) const {
        std::vector<double> pre((size_t)(nx + 1) * (ny + 1), 0.0);
        auto P = [&](int i, int j) -> double& { return pre[(size_t)j * (nx + 1) + i]; };
        double tot = 0;
        for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            double v = m[(size_t)j * nx + i]; tot += v;
            P(i + 1, j + 1) = v + P(i, j + 1) + P(i + 1, j) - P(i, j);
        }
        int mx = std::min(mw, nx), my = std::min(mw, ny);
        Stat st{tot / ((double)(ex1 - ex0) * (double)(ey1 - ey0)), 1e300, -1, 0, 0, 0, 0, 0, 0};
        if (csv) fprintf(csv, "x0_um,y0_um,x1_um,y1_um,density\n");
        for (int j = 0; j <= ny - my; ++j) for (int i = 0; i <= nx - mx; ++i) {
            i64 wx1 = std::min(ex0 + (i64)(i + mx) * s, ex1), wy1 = std::min(ey0 + (i64)(j + my) * s, ey1);
            double wa = (double)(wx1 - (ex0 + (i64)i * s)) * (double)(wy1 - (ey0 + (i64)j * s));
            if (wa <= 0) continue;
            double d = (P(i + mx, j + my) - P(i, j + my) - P(i + mx, j) + P(i, j)) / wa;
            st.nwin++;
            if (d < dmin || d > dmax) st.nbad++;
            if (d < st.lo) { st.lo = d; st.lox = ex0 + (i64)i * s; st.loy = ey0 + (i64)j * s; }
            if (d > st.hi) { st.hi = d; st.hix = ex0 + (i64)i * s; st.hiy = ey0 + (i64)j * s; }
            if (csv) fprintf(csv, "%.4f,%.4f,%.4f,%.4f,%.6f\n", (ex0 + (i64)i * s) * dbu, (ey0 + (i64)j * s) * dbu, wx1 * dbu, wy1 * dbu, d);
        }
        return st;
    }
};

// ------------------------------------------------------------------------------------------------
struct Cand {
    R bb;                   // footprint (bbox)
    float score;            // sum of dC/C over the nets it couples to (timing cost)
    uint32_t coff; uint16_t cn; uint8_t pass; uint8_t pad;
};
struct CostE { uint32_t net; float dc; };   // pF

struct Placed { R bb; uint8_t pass; };

struct LayerResult {
    std::vector<Placed> fill;
    double area_added = 0, dc_total = 0, dc_ratio_max = 0;
    size_t nets_touched = 0;
    int fails = 0;
};

struct Engine {
    Opts o; Input in; R die{0, 0, 0, 0}; R world{0, 0, 0, 0};
    double dbu = 0.001; i64 grid = 5;
    int threads = 8;
    bool timing = true; double dc_max = 0.05, s_cut_um = 1.5, eps_r = 3.9;
    std::vector<std::pair<std::pair<int, int>, i64>> blocks;   // (gds, dt) -> halo
    Conn cn;
    std::vector<LayerCfg> cfg;
    std::vector<LayerResult> res;

    // timing cost of a footprint on layer ri: (net, dC) list
    void coupling(int ri, const R& t, std::vector<CostE>& out) const {
        const Rule& r = kRules[ri];
        double eps = kEps0 * eps_r;
        i64 scut = (i64)llround(s_cut_um / dbu);
        // lateral, same layer
        {
            const RouteLayer& L = cn.rl[ri];
            R q = grow(t, scut);
            int a0, a1, c0, c1; L.g.span(q, a0, a1, c0, c1);
            for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) {
                size_t k = (size_t)j * L.g.nx + i;
                for (uint32_t p = L.g.start[k]; p < L.g.start[k + 1]; ++p) {
                    uint32_t c = L.g.items[p];
                    const R& b = L.b[c];
                    if (!open_ov(q, b)) continue;
                    // dedupe: a box spanning several buckets is reported once (first bucket it meets)
                    int ba0, ba1, bc0, bc1; L.g.span(b, ba0, ba1, bc0, bc1);
                    if (i != std::max(a0, ba0) || j != std::max(c0, bc0)) continue;
                    i64 dx = std::max<i64>({(i64)b.x1 - (i64)t.x2, (i64)t.x1 - (i64)b.x2, (i64)0});
                    i64 dy = std::max<i64>({(i64)b.y1 - (i64)t.y2, (i64)t.y1 - (i64)b.y2, (i64)0});
                    double face, s;
                    if (dx > 0 && dy > 0) continue;               // diagonal: no facing edges
                    if (dx > 0) { face = (double)((i64)std::min(b.y2, t.y2) - (i64)std::max(b.y1, t.y1)); s = (double)dx; }
                    else if (dy > 0) { face = (double)((i64)std::min(b.x2, t.x2) - (i64)std::max(b.x1, t.x1)); s = (double)dy; }
                    else continue;                                // overlap: impossible after the keepout
                    if (face <= 0 || s >= (double)scut) continue;
                    // parallel plate over the wire thickness plus a fringe allowance kFringe (um),
                    // calibrated with the 2-D field solver (regress/metalfill/fill_cap_fdm.jl) so
                    // that the estimate bounds the solved coupling for s >= 0.3 um
                    double dc = eps * (r.t + kFringe) * face / s;
                    out.push_back({L.net[c], (float)dc});
                }
            }
        }
        // vertical, the routing layers below and above
        for (int d : {-1, +1}) {
            int rj = ri + d;
            if (rj < 0 || rj >= kNR) continue;
            const RouteLayer& L = cn.rl[rj];
            if (L.b.empty()) continue;
            const Rule& lo = kRules[std::min(ri, rj)];
            const Rule& hi = kRules[std::max(ri, rj)];
            double h = hi.zb - (lo.zb + lo.t);
            if (h <= 0) continue;
            // plate over the wire grown by h on every side (the wire's side fringe to a fill plate
            // above / below reaches about h; calibrated with fill_cap_fdm.jl)
            i64 hd = (i64)llround(h / dbu);
            R q = grow(t, hd);
            int a0, a1, c0, c1; L.g.span(q, a0, a1, c0, c1);
            for (int j = c0; j <= c1; ++j) for (int i = a0; i <= a1; ++i) {
                size_t k = (size_t)j * L.g.nx + i;
                for (uint32_t p = L.g.start[k]; p < L.g.start[k + 1]; ++p) {
                    uint32_t c = L.g.items[p];
                    const R& b0 = L.b[c];
                    if (!open_ov(q, b0)) continue;
                    int ba0, ba1, bc0, bc1; L.g.span(b0, ba0, ba1, bc0, bc1);
                    if (i != std::max(a0, ba0) || j != std::max(c0, bc0)) continue;
                    R b = grow(b0, hd);
                    double A = (double)((i64)std::min(b.x2, t.x2) - (i64)std::max(b.x1, t.x1)) * (double)((i64)std::min(b.y2, t.y2) - (i64)std::max(b.y1, t.y1)) * dbu * dbu;
                    if (A <= 0) continue;
                    out.push_back({L.net[c], (float)(eps * A / h)});
                }
            }
        }
        // merge duplicates (same net)
        if (out.size() > 1) {
            std::sort(out.begin(), out.end(), [](const CostE& a, const CostE& b) { return a.net < b.net; });
            size_t w = 0;
            for (size_t i = 0; i < out.size(); ++i) {
                if (w > 0 && out[w - 1].net == out[i].net) out[w - 1].dc += out[i].dc;
                else out[w++] = out[i];
            }
            out.resize(w);
        }
    }
};

static void parse_opts(const char* s, Opts& o) {
    std::string str = s ? s : "";
    size_t i = 0;
    while (i < str.size()) {
        while (i < str.size() && isspace((unsigned char)str[i])) ++i;
        size_t j = i;
        while (j < str.size() && !isspace((unsigned char)str[j])) ++j;
        if (j > i) {
            std::string tok = str.substr(i, j - i);
            size_t e = tok.find('=');
            if (e == std::string::npos) o.kv[tok] = "1";
            else o.kv[tok.substr(0, e)] = tok.substr(e + 1);
        }
        i = j;
    }
}

// ------------------------------------------------------------------------------------------------
// one layer: candidates per pass, timing-aware selection, self-check
static void fill_layer(Engine& E, LayerCfg& lc, LayerResult& out, const std::string& csvp, double win_um, double step_um) {
    const Rule& r = *lc.r;
    const int ri = lc.idx;
    const double dbu = E.dbu;
    auto t0 = std::chrono::steady_clock::now();
    // obstruction: every shape of the layer, the cut below (L-1/44), existing fill, blocks
    std::vector<R> O; std::vector<i64> Ohalo;
    for (auto& kv : E.in.shapes) {
        int l = kv.first.first, d = kv.first.second;
        bool take = l == r.gds || l == r.fill_l || (l == r.gds - 1 && d == 44);
        i64 halo = 0;
        for (auto& b : E.blocks) if (b.first.first == l && b.first.second == d) { take = true; halo = std::max(halo, b.second); }
        if (!take) continue;
        for (auto& b : kv.second) { O.push_back(halo ? grow(b, halo) : b); }
    }
    Grid OG; OG.build(O, E.world, 4000);
    // density cells
    Cells cells; cells.init(E.die, (i64)llround(step_um / dbu));
    {
        std::vector<R> dens;
        for (int dt : {20}) { auto it = E.in.shapes.find({r.gds, dt}); if (it != E.in.shapes.end()) dens.insert(dens.end(), it->second.begin(), it->second.end()); }
        for (auto& kv : E.in.shapes) if (kv.first.first == r.fill_l) dens.insert(dens.end(), kv.second.begin(), kv.second.end());
        cells.add_union(dens, E.threads);
    }
    int mw = (int)llround(win_um / step_um);
    FILE* csv = nullptr;
    if (!csvp.empty()) csv = fopen((csvp + "_" + r.name + "_before.csv").c_str(), "w");
    auto before = cells.windows(mw, 0, 1, dbu, csv);
    if (csv) fclose(csv);
    double dieA = (double)W(E.die) * (double)H(E.die);
    double total = 0; for (double v : cells.m) total += v;
    say("METALFILL %s: drawn density global=%.4f window min=%.4f max=%.4f (%d windows of %.0f um / %.0f um)\n",
        r.name, before.gl, before.lo, before.hi, before.nwin, win_um, step_um);

    DynGrid FG; FG.init(E.world, 8000);    // placed fill, grown by its gap
    std::vector<Cand> cands; std::vector<CostE> pool;
    long long rej_need = 0, rej_cap = 0, rej_g = 0, rej_t = 0, ncand_tot = 0;
    for (size_t pi = 0; pi < lc.passes.size(); ++pi) {
        const Pass& P = lc.passes[pi];
        i64 margin = E.o.lget(r.name, "margin").empty() ? P.keep : snap_up((i64)llround(atof(E.o.lget(r.name, "margin").c_str()) / dbu), E.grid);
        R area{snap_up(E.die.x1 + margin, E.grid), snap_up(E.die.y1 + margin, E.grid), E.die.x2 - margin, E.die.y2 - margin};
        cands.clear(); pool.clear();
        // candidate footprints, generated in parallel bands
        int T = std::max(1, E.threads);
        std::vector<std::vector<Cand>> tc(T); std::vector<std::vector<CostE>> tp(T);
        auto legal = [&](const R& bb) {
            if (bb.x1 < area.x1 || bb.y1 < area.y1 || bb.x2 > area.x2 || bb.y2 > area.y2) return false;
            R q = grow(bb, P.keep);
            if (OG.any(q, [&](uint32_t c) { return open_ov(q, O[c]); })) return false;
            if (FG.hits(grow(bb, P.gap))) return false;   // FG holds the raw fill boxes
            return true;
        };
        auto emit = [&](int t, const R& bb, std::vector<CostE>& tmp) {
            tmp.clear();
            if (E.timing) E.coupling(ri, bb, tmp);
            float score = 0;
            for (auto& c : tmp) { double C = E.cn.C[c.net]; score += (float)(C > 0 ? c.dc / C : 1e9); }
            Cand cd{bb, score, (uint32_t)tp[t].size(), (uint16_t)std::min<size_t>(tmp.size(), 65535), (uint8_t)pi, 0};
            tp[t].insert(tp[t].end(), tmp.begin(), tmp.begin() + cd.cn);
            tc[t].push_back(cd);
        };
        std::vector<std::thread> th;
        if (P.kind != "track") {
            i64 rows = (area.y2 - area.y1 - P.sy) / P.py + 1;
            bool horiz = r.dir == 'H';
            // bars/bricks shift along their length; squares/stagger shift in x
            for (int t = 0; t < T; ++t) th.emplace_back([&, t]() {
                std::vector<CostE> tmp;
                if (P.kind == "brick" && !horiz) {
                    i64 cols = (area.x2 - area.x1 - P.sx) / P.px + 1;
                    for (i64 c = t; c < cols; c += T) {
                        i64 x = area.x1 + c * P.px, ys = (c & 1) ? P.shift : 0;
                        for (i64 y = area.y1 + ys; y + P.sy <= area.y2; y += P.py) {
                            R bb{x, y, x + P.sx, y + P.sy};
                            if (legal(bb)) emit(t, bb, tmp);
                        }
                    }
                    return;
                }
                for (i64 rw = t; rw < rows; rw += T) {
                    i64 y = area.y1 + rw * P.py, xs = (rw & 1) ? P.shift : 0;
                    for (i64 x = area.x1 + xs; x + P.sx <= area.x2; x += P.px) {
                        R bb{x, y, x + P.sx, y + P.sy};
                        if (legal(bb)) emit(t, bb, tmp);
                    }
                }
            });
        } else {
            bool horiz = r.dir == 'H';
            i64 pitch = (i64)llround(r.pitch / dbu), off = (i64)llround(r.off / dbu);
            i64 lo = horiz ? E.die.y1 : E.die.x1;
            i64 a1 = horiz ? area.y1 : area.x1, a2 = horiz ? area.y2 : area.x2;     // across
            i64 l1 = horiz ? area.x1 : area.y1, l2 = horiz ? area.x2 : area.y2;     // along
            i64 k0 = (a1 - lo - off + pitch - 1) / pitch; if (k0 < 0) k0 = 0;
            k0 = ((k0 + P.every - 1) / P.every) * P.every;
            std::vector<i64> tracks;
            for (i64 k = k0;; k += P.every) {
                i64 c = lo + off + k * pitch;
                i64 w1 = snap_dn(c - P.tw / 2, E.grid), w2 = w1 + P.tw;
                if (w2 > a2) break;
                if (w1 >= a1) tracks.push_back(w1);
            }
            for (int t = 0; t < T; ++t) th.emplace_back([&, t]() {
                std::vector<CostE> tmp;
                std::vector<std::pair<i64, i64>> blk;
                for (size_t ti = t; ti < tracks.size(); ti += T) {
                    i64 w1 = tracks[ti], w2 = w1 + P.tw;
                    R strip = horiz ? R{l1, w1, l2, w2} : R{w1, l1, w2, l2};
                    blk.clear();
                    R q = grow(strip, P.keep);
                    OG.any(q, [&](uint32_t c) {
                        const R& b = O[c];
                        if (open_ov(q, b)) blk.push_back(horiz ? std::make_pair(b.x1 - P.keep, b.x2 + P.keep) : std::make_pair(b.y1 - P.keep, b.y2 + P.keep));
                        return false;
                    });
                    {   // fill of earlier passes
                        R qf = grow(strip, P.gap);
                        int a0, aa1, c0, c1; FG.span(qf, a0, aa1, c0, c1);
                        for (int j = c0; j <= c1; ++j) for (int i = a0; i <= aa1; ++i)
                            for (uint32_t id : FG.b[(size_t)j * FG.nx + i]) {
                                const R& b = FG.r[id];   // raw fill box
                                if (open_ov(qf, b)) blk.push_back(horiz ? std::make_pair(b.x1 - P.gap, b.x2 + P.gap) : std::make_pair(b.y1 - P.gap, b.y2 + P.gap));
                            }
                    }
                    std::sort(blk.begin(), blk.end());
                    i64 cur = l1;
                    auto seg = [&](i64 s, i64 e) {   // free [s, e): segments <= lmax, end gap P.gap
                        s = snap_up(s, E.grid); e = snap_dn(e, E.grid);
                        while (e - s >= P.lmin) {
                            i64 len = std::min(P.lmax, e - s);
                            if (e - s - len > 0 && e - s - len < P.lmin + P.gap) len = std::max(P.lmin, snap_dn((e - s - P.gap) / 2, E.grid));
                            R bb = horiz ? R{s, w1, s + len, w2} : R{w1, s, w2, s + len};
                            emit(t, bb, tmp);
                            s += len + P.gap;
                        }
                    };
                    for (auto& b : blk) {
                        if (b.first > cur) seg(cur, std::min(b.first, l2));
                        cur = std::max(cur, b.second);
                        if (cur >= l2) break;
                    }
                    if (cur < l2) seg(cur, l2);
                }
            });
            for (auto& x : th) x.join();   // the threads use this block's locals (tracks, pitch, ...)
            th.clear();
        }
        for (auto& x : th) x.join();
        for (int t = 0; t < T; ++t) {
            uint32_t offp = (uint32_t)pool.size();
            for (auto& c : tc[t]) { Cand d = c; d.coff += offp; cands.push_back(d); }
            pool.insert(pool.end(), tp[t].begin(), tp[t].end());
        }
        ncand_tot += (long long)cands.size();
        // selection: cheapest (timing) first, per-cell target, per-cell max, global cap, net budgets
        std::vector<uint32_t> ord(cands.size()); std::iota(ord.begin(), ord.end(), 0u);
        std::stable_sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) { return cands[a].score < cands[b].score; });
        double tileA = 0;
        for (auto& x : P.rects) tileA += (double)W(x) * (double)H(x);
        size_t acc0 = out.fill.size();
        std::vector<std::pair<int, double>> con;
        for (uint32_t ci : ord) {
            const Cand& c = cands[ci];
            int home = cells.idx(((i64)c.bb.x1 + (i64)c.bb.x2) / 2, ((i64)c.bb.y1 + (i64)c.bb.y2) / 2);
            if (cells.m[home] >= lc.target * cells.A[home]) { rej_need++; continue; }
            con.clear();
            if (P.kind == "track") cells.clip(c.bb, [&](int k, double a) { con.push_back({k, a}); });
            else for (auto& x : P.rects) cells.clip(R{(i64)c.bb.x1 + x.x1, (i64)c.bb.y1 + x.y1, (i64)c.bb.x1 + x.x2, (i64)c.bb.y1 + x.y2}, [&](int k, double a) { con.push_back({k, a}); });
            double a = 0; bool ok = true;
            for (auto& q : con) { a += q.second; if (cells.m[q.first] + q.second > lc.maxd * cells.A[q.first]) ok = false; }
            if (!ok) { rej_cap++; continue; }
            if (total + a > lc.gmax * dieA) { rej_g++; continue; }
            if (E.timing) {
                for (uint32_t k = 0; k < c.cn; ++k) {
                    const CostE& e = pool[c.coff + k];
                    if (!E.cn.supply[e.net] && E.cn.used[e.net] + e.dc > E.dc_max * E.cn.C[e.net]) { ok = false; break; }
                }
                if (!ok) { rej_t++; continue; }
                for (uint32_t k = 0; k < c.cn; ++k) { const CostE& e = pool[c.coff + k]; E.cn.used[e.net] += e.dc; out.dc_total += e.dc; }
            }
            for (auto& q : con) cells.m[q.first] += q.second;
            total += a; out.area_added += a;
            out.fill.push_back({c.bb, (uint8_t)pi});
            FG.add(c.bb);
        }
        (void)tileA;
        say("METALFILL %s pass %zu %-28s candidates=%zu placed=%zu\n", r.name, pi + 1, P.spec.c_str(), cands.size(), out.fill.size() - acc0);
    }
    std::vector<Cand>().swap(cands); std::vector<CostE>().swap(pool);
    csv = nullptr;
    if (!csvp.empty()) csv = fopen((csvp + "_" + r.name + "_after.csv").c_str(), "w");
    auto after = cells.windows(mw, 0, 1, dbu, csv);
    if (csv) fclose(csv);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    say("METALFILL %s: placed %zu fill shapes, %.1f um2; density global %.4f -> %.4f, window min %.4f -> %.4f, max %.4f -> %.4f; "
        "rejected: target met %lld, cell max %lld, global cap %lld, timing budget %lld (%.2f s)\n",
        r.name, out.fill.size(), out.area_added * dbu * dbu, before.gl, after.gl, before.lo, after.lo, before.hi, after.hi,
        rej_need, rej_cap, rej_g, rej_t, secs);
    out.fails = 0;
    // ---- self-check: DRC (clearance, fill-fill gap, width, area, grid, die), LVS isolation (multi-threaded)
    {
        i64 wmin = (i64)llround(r.w / dbu), smin = (i64)llround(r.s / dbu);
        i64 hugew = r.huge_w > 0 ? (i64)llround(r.huge_w / dbu) : 0, huges = (i64)llround(r.huge_s / dbu);
        i64 kmin = std::max((i64)llround(r.s / dbu), r.huge_s > 0 ? (i64)llround(r.huge_s / dbu) : (i64)0);
        double amin = r.area / (dbu * dbu);
        std::vector<R> frs; std::vector<uint32_t> owner;
        frs.reserve(out.fill.size()); owner.reserve(out.fill.size());
        for (uint32_t i = 0; i < out.fill.size(); ++i) {
            const Placed& f = out.fill[i]; const Pass& P = lc.passes[f.pass];
            if (P.kind == "track") { frs.push_back(f.bb); owner.push_back(i); }
            else for (auto& x : P.rects) { frs.push_back(R{(i64)f.bb.x1 + x.x1, (i64)f.bb.y1 + x.y1, (i64)f.bb.x1 + x.x2, (i64)f.bb.y1 + x.y2}); owner.push_back(i); }
        }
        Grid FG2; FG2.build(frs, E.world, 8000);
        int T = std::max(1, E.threads);
        struct ChkCnt { long long keep = 0, gap = 0, w = 0, area = 0, grid = 0, die = 0, touch = 0; };
        std::vector<ChkCnt> tc(T);
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) th.emplace_back([&, t]() {
            ChkCnt& c = tc[t];
            size_t n1 = out.fill.size();
            size_t s1 = (n1 * (size_t)t) / (size_t)T, e1 = (n1 * (size_t)(t + 1)) / (size_t)T;
            for (size_t i = s1; i < e1; ++i) {
                const Placed& f = out.fill[i]; const Pass& P = lc.passes[f.pass];
                R q = grow(f.bb, std::max(P.keep, kmin));
                if (OG.any(q, [&](uint32_t id) { return open_ov(q, O[id]); })) c.keep++;
                R t1 = grow(f.bb, 1);
                if (OG.any(t1, [&](uint32_t id) { return open_ov(t1, O[id]); })) c.touch++;
                if (f.bb.x1 < E.die.x1 || f.bb.y1 < E.die.y1 || f.bb.x2 > E.die.x2 || f.bb.y2 > E.die.y2) c.die++;
                double a = P.kind == "track" ? (double)W(f.bb) * H(f.bb) : 0;
                if (P.kind != "track") for (auto& x : P.rects) a += (double)W(x) * H(x);
                if (a < amin) c.area++;
            }
            size_t n2 = frs.size();
            size_t s2 = (n2 * (size_t)t) / (size_t)T, e2 = (n2 * (size_t)(t + 1)) / (size_t)T;
            for (size_t k = s2; k < e2; ++k) {
                const R& x = frs[k];
                if (std::min(W(x), H(x)) < wmin) c.w++;
                if ((i64)x.x1 % E.grid || (i64)x.y1 % E.grid || (i64)x.x2 % E.grid || (i64)x.y2 % E.grid) c.grid++;
                bool hx = hugew > 0 && std::min(W(x), H(x)) >= hugew;
                R q = grow(x, hx ? std::max(smin, huges) : smin);
                if (FG2.any(q, [&](uint32_t id) { return owner[id] != owner[k] && open_ov(q, frs[id]); })) c.gap++;
            }
        });
        for (auto& x : th) x.join();
        long long bad_keep = 0, bad_gap = 0, bad_w = 0, bad_area = 0, bad_grid = 0, bad_die = 0, touch = 0;
        for (auto& c : tc) {
            bad_keep += c.keep; bad_gap += c.gap; bad_w += c.w; bad_area += c.area;
            bad_grid += c.grid; bad_die += c.die; touch += c.touch;
        }
        long long f = bad_keep + bad_gap + bad_w + bad_area + bad_grid + bad_die + touch;
        say("METALFILL %s check: keepout=%lld fill-fill<space=%lld width=%lld area=%lld offgrid=%lld outside-die=%lld "
            "touching-conductors(LVS)=%lld -> %s\n", r.name, bad_keep, bad_gap, bad_w, bad_area, bad_grid, bad_die, touch, f ? "FAIL" : "PASS");
        out.fails += f ? 1 : 0;
    }
}

// ------------------------------------------------------------------------------------------------
static int run(const char* path, const char* opts) {
    Engine E;
    parse_opts(opts, E.o);
    std::string rep = E.o.get("report");
    g_rep = rep.empty() ? nullptr : fopen(rep.c_str(), "w");
    g_quiet = E.o.get("quiet") == "1";
    auto t0 = std::chrono::steady_clock::now();
    std::string err;
    if (!load_input(path, E.in, E.o.get("power_nets", "auto"), err)) { say("METALFILL ERROR: %s\n", err.c_str()); if (g_rep) fclose(g_rep); return -1; }
    E.dbu = E.in.dbu;
    E.grid = std::max<i64>(1, (i64)llround(atof(E.o.get("grid", "0.005").c_str()) / E.dbu));
    E.threads = atoi(E.o.get("threads", "0").c_str());
    if (E.threads <= 0) E.threads = std::min(16, default_threads());
    E.timing = E.o.get("timing", "1") != "0";
    E.dc_max = atof(E.o.get("dc_max", "0.05").c_str());
    E.s_cut_um = atof(E.o.get("s_cut", "1.5").c_str());
    E.eps_r = atof(E.o.get("eps_r", "3.9").c_str());
    // die
    bool have = false;
    for (auto& kv : E.in.shapes) for (auto& b : kv.second) {
        if (!have) { E.world = b; have = true; }
        E.world.x1 = std::min(E.world.x1, b.x1); E.world.y1 = std::min(E.world.y1, b.y1);
        E.world.x2 = std::max(E.world.x2, b.x2); E.world.y2 = std::max(E.world.y2, b.y2);
    }
    std::string ds = E.o.get("die");
    if (!ds.empty()) {
        auto v = split(ds, ',');
        if (v.size() != 4) { say("METALFILL ERROR: die=x0,y0,x1,y1\n"); return -1; }
        E.die = R{(i64)llround(atof(v[0].c_str()) / E.dbu), (i64)llround(atof(v[1].c_str()) / E.dbu),
                  (i64)llround(atof(v[2].c_str()) / E.dbu), (i64)llround(atof(v[3].c_str()) / E.dbu)};
    } else {
        auto it = E.in.shapes.find({235, 4});
        if (it != E.in.shapes.end() && !it->second.empty()) {
            E.die = it->second[0];
            for (auto& b : it->second) { E.die.x1 = std::min(E.die.x1, b.x1); E.die.y1 = std::min(E.die.y1, b.y1); E.die.x2 = std::max(E.die.x2, b.x2); E.die.y2 = std::max(E.die.y2, b.y2); }
        } else if (have) { E.die = E.world; say("METALFILL WARNING: no prBoundary (235/4) and no die=: the layout bbox is the die\n"); }
        else { say("METALFILL ERROR: empty layout\n"); return -1; }
    }
    if (!have) E.world = E.die;
    E.world.x1 = std::min(E.world.x1, E.die.x1) - 10000; E.world.y1 = std::min(E.world.y1, E.die.y1) - 10000;
    E.world.x2 = std::max(E.world.x2, E.die.x2) + 10000; E.world.y2 = std::max(E.world.y2, E.die.y2) + 10000;
    // blocks
    std::string bs = E.o.get("block", "76:20:2.5");
    if (bs != "none") for (auto& t : split(bs, ',')) {
        auto v = split(t, ':');
        if (v.size() < 2) continue;
        E.blocks.push_back({{atoi(v[0].c_str()), atoi(v[1].c_str())}, v.size() > 2 ? (i64)llround(atof(v[2].c_str()) / E.dbu) : 0});
    }
    size_t nshapes = 0; for (auto& kv : E.in.shapes) nshapes += kv.second.size();
    say("METALFILL input %s: top=%s dbu=%g um, %zu boxes on BEOL layers%s, die=(%.3f,%.3f)-(%.3f,%.3f) um\n", path, E.in.top.c_str(),
        E.dbu, nshapes, E.in.nonman ? " (any-angle shapes as bboxes)" : "", E.die.x1 * E.dbu, E.die.y1 * E.dbu, E.die.x2 * E.dbu, E.die.y2 * E.dbu);
    // layers
    std::string ls = E.o.get("layers", "met1,met2,met3,met4,met5");
    for (auto& n : split(ls, ',')) {
        int ri = -1;
        for (int i = 0; i < kNR; ++i) if (n == kRules[i].name) ri = i;
        if (ri < 0) { say("METALFILL ERROR: unknown layer %s (li1 met1..met5)\n", n.c_str()); return -1; }
        LayerCfg lc; lc.r = &kRules[ri]; lc.idx = ri;
        lc.gmax = atof(E.o.lget(n, "gmax", std::to_string(kRules[ri].gmax)).c_str());
        lc.target = atof(E.o.lget(n, "target", std::to_string(lc.gmax)).c_str());
        lc.maxd = atof(E.o.lget(n, "max", "1.0").c_str());
        for (auto& ps : split(E.o.lget(n, "passes", kRules[ri].passes), ',')) {
            Pass p;
            if (!make_pass(ps, kRules[ri], E.dbu, E.grid, p, err)) { say("METALFILL ERROR: %s %s\n", n.c_str(), err.c_str()); return -1; }
            lc.passes.push_back(p);
        }
        if (lc.passes.size() > 250) { say("METALFILL ERROR: too many passes\n"); return -1; }
        E.cfg.push_back(lc);
    }
    if (E.timing) {
        build_nets(E.in, E.world, E.cn, E.threads, E.o.get("power_nets", "auto"), atof(E.o.get("c_scale", "0.85").c_str()));
        say("METALFILL timing model: fill grounded (upper bound for floating fill), lateral eps*(t+%.2f)*len/s for s < %.2f um, "
            "vertical eps*A(wire grown by h)/h to the layers above/below, eps_r=%.2f; budget dC <= %.3f * C(net)\n", kFringe, E.s_cut_um, E.eps_r, E.dc_max);
    } else {
        say("METALFILL timing: off\n");
    }
    double win = atof(E.o.get("window", "700").c_str()), step = atof(E.o.get("step", "70").c_str());
    E.res.resize(E.cfg.size());
    int fails = 0;
    for (size_t i = 0; i < E.cfg.size(); ++i) { fill_layer(E, E.cfg[i], E.res[i], E.o.get("csv"), win, step); fails += E.res[i].fails; }
    // timing summary + consistency check of the budgets
    if (E.timing) {
        double worst = 0, tot = 0; size_t touched = 0, over = 0; uint32_t wn = 0;
        for (size_t n = 0; n < E.cn.nnets; ++n) {
            if (E.cn.used[n] <= 0) continue;
            touched++; tot += E.cn.used[n];
            double q = E.cn.C[n] > 0 ? E.cn.used[n] / E.cn.C[n] : 1e9;
            if (!E.cn.supply[n] && q > worst) { worst = q; wn = (uint32_t)n; }
            if (!E.cn.supply[n] && q > E.dc_max * (1 + 1e-6)) over++;
        }
        say("METALFILL timing: %zu of %zu nets couple to fill, added C total %.3f pF, worst dC/C=%.4f (net #%u, C=%.4f pF), "
            "budget %.3f, nets over budget=%zu -> %s\n", touched, E.cn.nnets, tot, worst, wn, wn < E.cn.C.size() ? E.cn.C[wn] : 0.0,
            E.dc_max, over, over ? "FAIL" : "PASS");
        if (over) fails++;
    }
    // outputs
    std::string outp = E.o.get("out"), mp = E.o.get("merged");
    std::string fcell = E.o.get("fill_cell", (E.in.top.empty() ? std::string("TOP") : E.in.top) + "_FILL");
    auto write_fill = [&](oasis_writer::Writer& w, bool drawn) {
        for (size_t i = 0; i < E.cfg.size(); ++i) {
            const Rule& r = *E.cfg[i].r;
            uint64_t L = drawn ? r.gds : r.fill_l, D = drawn ? 20 : r.fill_d;
            std::vector<R> rs;
            for (auto& f : E.res[i].fill) {
                const Pass& P = E.cfg[i].passes[f.pass];
                if (P.kind == "track") rs.push_back(f.bb);
                else for (auto& x : P.rects) rs.push_back(R{(i64)f.bb.x1 + x.x1, (i64)f.bb.y1 + x.y1, (i64)f.bb.x1 + x.x2, (i64)f.bb.y1 + x.y2});
            }
            std::sort(rs.begin(), rs.end(), [](const R& a, const R& b) {
                if (W(a) != W(b)) return W(a) < W(b);
                if (H(a) != H(b)) return H(a) < H(b);
                if (a.y1 != b.y1) return a.y1 < b.y1;
                return a.x1 < b.x1; });
            oasis_writer::RectArrays ra(w, L, D);
            for (auto& x : rs) ra.add(x.x1, x.y1, W(x), H(x));
            ra.finish();
        }
    };
    if (!outp.empty()) {
        oasis_writer::Writer w; oasis_writer::Options wo; wo.unit = 1.0 / E.dbu;
        if (!w.open(outp, wo)) { say("METALFILL ERROR: cannot write %s\n", outp.c_str()); fails++; }
        else {
            for (auto& lc : E.cfg) w.layer_name(std::string(lc.r->name) + "fill", lc.r->fill_l, lc.r->fill_d);
            w.add_top_cell(fcell);
            w.file_property("METALFILL", {oasis_writer::PropValue::str(opts ? opts : "")});
            w.begin_cell(fcell);
            write_fill(w, false);
            w.end_cell();
            if (!w.close()) { say("METALFILL ERROR: writing %s: %s\n", outp.c_str(), w.error().c_str()); fails++; }
            else say("METALFILL wrote %s (cell %s, fill on L/28)\n", outp.c_str(), fcell.c_str());
        }
    }
    if (!mp.empty()) {
        bool drawn = E.o.get("merged_drawn", "0") == "1";
        char eb[512] = {0};
        ldb_open_opts_t oo; memset(&oo, 0, sizeof oo); oo.flags = LDB_OPEN_SHAPES;
        ldb_file_t* f = ldb_open_opts(path, &oo, eb, sizeof eb);
        oasis_writer::Writer w; oasis_writer::Options wo; wo.unit = 1.0 / E.dbu;
        if (!f || !w.open(mp, wo)) { say("METALFILL ERROR: merged output %s: %s\n", mp.c_str(), eb); fails++; if (f) ldb_close(f); }
        else {
            std::string top = E.in.top.empty() ? "TOP" : E.in.top;
            w.add_top_cell(top);
            w.begin_cell(top);
            struct WC { oasis_writer::Writer* w; long long n = 0; };
            WC wc{&w};
            ldb_iterate_polygons_flat(f, [](void* ud, const char*, int l, int d, int, int n, const int64_t* xs, const int64_t* ys) {
                auto* c = (WC*)ud;
                std::vector<ldbgeom::Pt> v; v.reserve(n);
                for (int i = 0; i < n; ++i) v.push_back({xs[i], ys[i]});
                c->w->polygon((uint64_t)l, (uint64_t)d, v.data(), v.size()); c->n++;
            }, &wc);
            ldb_iterate_texts_flat(f, [](void* ud, const char*, int l, int t, int64_t x, int64_t y, const char* s) {
                ((WC*)ud)->w->text((uint64_t)l, (uint64_t)t, x, y, s ? s : "");
            }, &wc);
            write_fill(w, drawn);
            w.end_cell();
            ldb_close(f);
            if (!w.close()) { say("METALFILL ERROR: writing %s: %s\n", mp.c_str(), w.error().c_str()); fails++; }
            else say("METALFILL wrote %s (flat copy of %lld shapes + fill on %s)\n", mp.c_str(), wc.n, drawn ? "the drawn L/20" : "L/28");
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    size_t nf = 0; for (auto& r : E.res) nf += r.fill.size();
    say("METALFILL total: %zu fill shapes on %zu layer(s), self-check failures=%d, %.2f s -> %s\n", nf, E.cfg.size(), fails, secs, fails ? "FAIL" : "PASS");
    if (g_rep) { fclose(g_rep); g_rep = nullptr; }
    return fails;
}

}  // namespace mfill

extern "C" int mfill_run(const char* in_path, const char* opts) {
    try { return mfill::run(in_path, opts); }
    catch (const std::exception& e) { printf("METALFILL ERROR: %s\n", e.what()); return -1; }
}
extern "C" int fmfill_run(const char* in_path, const char* opts) { return mfill_run(in_path, opts); }
