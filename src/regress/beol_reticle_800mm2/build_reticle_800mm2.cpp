// build_reticle_800mm2.cpp
// Assemble a genuine 800 mm^2 (25 mm x 32 mm) hierarchical EUV reticle OASIS from a solved
// 4x mask-scale curvilinear ILT macro cell, plus a C2 MULTIGON hierarchical reticle and a
// 4-frame (163.84 um x 163.84 um) multibeam writer swath for tiled eBeam MDP & MAGVIEWER.
//
// Usage:
//   build_reticle_800mm2 MACRO_POLY.oas MACRO_MG.oas OUT_DIR [macro_um=1.44]
#include "../../db/layoutdb.h"
#include "../../db/layoutdb_internal.hpp"
#include "../../db/oasis_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

struct Poly2 {
    int layer = 1, dt = 0;
    std::vector<oasis_writer::Pt> pts;
};

struct Box2 {
    int layer = 1, dt = 0;
    int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

struct MacroGeom {
    double dbu_per_um = 1000.0;
    int64_t xmin = INT64_MAX, ymin = INT64_MAX, xmax = INT64_MIN, ymax = INT64_MIN;
    std::vector<Poly2> polys;
    std::vector<Box2> boxes;
};

static void cb_poly(void* ud, const char*, int layer, int dt, int /*kind*/, int n, const int64_t* xs, const int64_t* ys) {
    if (n < 3) return;
    auto* g = (MacroGeom*)ud;
    Poly2 p; p.layer = layer; p.dt = dt; p.pts.reserve((size_t)n);
    int64_t bx1 = INT64_MAX, by1 = INT64_MAX, bx2 = INT64_MIN, by2 = INT64_MIN;
    for (int i = 0; i < n; ++i) {
        p.pts.push_back({ xs[i], ys[i] });
        bx1 = std::min(bx1, xs[i]); bx2 = std::max(bx2, xs[i]);
        by1 = std::min(by1, ys[i]); by2 = std::max(by2, ys[i]);
        g->xmin = std::min(g->xmin, xs[i]); g->xmax = std::max(g->xmax, xs[i]);
        g->ymin = std::min(g->ymin, ys[i]); g->ymax = std::max(g->ymax, ys[i]);
    }
    g->polys.push_back(std::move(p));
}

static bool load_macro_polys(const std::string& path, MacroGeom& g) {
    char err[512] = "";
    ldb_open_opts_t oo{};
    oo.flags = LDB_OPEN_SHAPES;
    ldb_file_t* lf = ldb_open_opts(path.c_str(), &oo, err, sizeof err);
    if (!lf) { std::fprintf(stderr, "ERROR open %s: %s\n", path.c_str(), err); return false; }
    g.dbu_per_um = ldb_dbu_per_micron(lf);
    int rc = ldb_iterate_polygons_flat(lf, cb_poly, &g);
    ldb_close(lf);
    if (rc != 0 || g.polys.empty()) { std::fprintf(stderr, "ERROR empty/failed macro %s\n", path.c_str()); return false; }
    // Also open default (fractured boxes) so hierarchical MRC / flat kernels have exact boxes
    ldb_open_opts_t ob{};
    ldb_file_t* lb = ldb_open_opts(path.c_str(), &ob, err, sizeof err);
    if (lb) {
        auto* f = (LdbFile*)lb;
        for (const auto& cell : f->cells) {
            for (const auto& b : cell.boxes) {
                g.boxes.push_back({ b.layer, b.datatype, b.x1, b.y1, b.x2, b.y2 });
            }
        }
        ldb_close(lb);
    }
    return true;
}

static void write_hier_reticle_polys(const std::string& out_oas, const MacroGeom& g,
                                     double macro_um, bool boxes_only) {
    const int64_t pitch_dbu = (int64_t)std::llround(macro_um * g.dbu_per_um);
    const int64_t sub_n = 10;                    // 10 x 10 = 14.4 um sub-die
    const int64_t sub_pitch = sub_n * pitch_dbu;
    const int64_t die_n = 69;                    // 69 x 69 = 993.6 um (~1 mm die)
    const int64_t die_pitch = (int64_t)std::llround(1000.0 * g.dbu_per_um); // 1.000 mm die pitch (6.4 um scribe)
    const int64_t ret_nx = 25, ret_ny = 32;      // 25 mm x 32 mm = 800 mm^2 reticle!
    const int64_t ret_w = ret_nx * die_pitch, ret_h = ret_ny * die_pitch;

    oasis_writer::Writer w;
    oasis_writer::Options wo;
    wo.unit = g.dbu_per_um;
    wo.threads = std::max(1, (int)std::thread::hardware_concurrency());
    if (!w.open(out_oas, wo)) { std::fprintf(stderr, "ERROR write %s\n", out_oas.c_str()); std::exit(1); }

    // Leaf cell: solved 4x curvilinear ILT macro (normalized to origin 0,0)
    w.begin_cell("ILT_BEOL_MACRO");
    if (boxes_only && !g.boxes.empty()) {
        for (const auto& b : g.boxes) {
            int64_t x = b.x1 - g.xmin, y = b.y1 - g.ymin, bw = b.x2 - b.x1, bh = b.y2 - b.y1;
            if (bw > 0 && bh > 0) w.rectangle(1, 0, x, y, bw, bh);
        }
    } else {
        for (const auto& p : g.polys) {
            std::vector<oasis_writer::Pt> shifted; shifted.reserve(p.pts.size());
            for (const auto& pt : p.pts) shifted.push_back({ pt.x - g.xmin, pt.y - g.ymin });
            w.polygon(1, 0, shifted.data(), shifted.size());
        }
    }
    w.end_cell();

    // Level 1: 10 x 10 array -> 14.4 um x 14.4 um sub-die
    oasis_writer::Transform id_tr{};
    w.begin_cell("BEOL_SUBDIE_10x10");
    oasis_writer::Repetition r1; r1.regular = true; r1.cols = sub_n; r1.rows = sub_n; r1.dx = pitch_dbu; r1.rdy = pitch_dbu;
    w.placement("ILT_BEOL_MACRO", id_tr, &r1);
    w.end_cell();

    // Level 2: 69 x 69 array -> 1 mm x 1 mm die (plus scribe alignment target on layer 2/0)
    w.begin_cell("BEOL_DIE_1x1mm");
    oasis_writer::Repetition r2; r2.regular = true; r2.cols = die_n; r2.rows = die_n; r2.dx = sub_pitch; r2.rdy = sub_pitch;
    w.placement("BEOL_SUBDIE_10x10", id_tr, &r2);
    // Scribe metrology box in the 6.4 um scribe lane (disjoint from active BEOL array)
    int64_t sb = die_n * sub_pitch + (int64_t)std::llround(1.0 * g.dbu_per_um);
    int64_t sw = (int64_t)std::llround(4.0 * g.dbu_per_um);
    w.rectangle(2, 0, sb, 0, sw, sw);
    w.end_cell();

    // Level 3 (TOP): 25 x 32 array of 1 mm dies = 25 mm x 32 mm = 800 mm^2 reticle!
    w.begin_cell("RETICLE_800MM2");
    oasis_writer::Repetition r3; r3.regular = true; r3.cols = ret_nx; r3.rows = ret_ny; r3.dx = die_pitch; r3.rdy = die_pitch;
    w.placement("BEOL_DIE_1x1mm", id_tr, &r3);
    // Top-level alignment fiducials + pellicle keepout ring (layer 2/0, touches border dies to exercise minimal promotion!)
    int64_t fid = (int64_t)std::llround(50.0 * g.dbu_per_um);
    int64_t pad = (int64_t)std::llround(20.0 * g.dbu_per_um);
    w.rectangle(2, 0, -pad, -pad, ret_w + 2 * pad, pad);
    w.rectangle(2, 0, -pad, ret_h, ret_w + 2 * pad, pad);
    w.rectangle(2, 0, -pad, 0, pad, ret_h);
    w.rectangle(2, 0, ret_w, 0, pad, ret_h);
    // Corner cross fiducials overlapping corner macro instances (real top-level foreign conflict!)
    w.rectangle(2, 0, 0, 0, fid, fid / 4);
    w.rectangle(2, 0, 0, 0, fid / 4, fid);
    w.rectangle(2, 0, ret_w - fid, ret_h - fid / 4, fid, fid / 4);
    w.end_cell();

    if (!w.close()) { std::fprintf(stderr, "ERROR close %s\n", out_oas.c_str()); std::exit(1); }
    const uint64_t n_macros = (uint64_t)ret_nx * ret_ny * die_n * die_n * sub_n * sub_n;
    const uint64_t n_shapes = n_macros * (uint64_t)(boxes_only ? g.boxes.size() : g.polys.size());
    std::printf("RETICLE_BUILT %s area_mm2=800.0 (25x32 mm) macro_instances=%llu leaf_shapes=%zu flat_shapes=%llu\n",
                out_oas.c_str(), (unsigned long long)n_macros,
                boxes_only ? g.boxes.size() : g.polys.size(), (unsigned long long)n_shapes);
}

static void write_hier_reticle_multigon(const std::string& mg_in, const std::string& out_oas, double macro_um) {
    char err[512] = "";
    ldb_open_opts_t oo{}; oo.flags = LDB_OPEN_SHAPES | LDB_OPEN_CURVES;
    ldb_file_t* lf = ldb_open_opts(mg_in.c_str(), &oo, err, sizeof err);
    if (!lf) { std::fprintf(stderr, "WARNING cannot open MULTIGON %s: %s\n", mg_in.c_str(), err); return; }
    auto* f = (LdbFile*)lf;
    double dbu_per_um = ldb_dbu_per_micron(lf);
    std::vector<LdbCurveElem> curves;
    int64_t xmin = INT64_MAX, ymin = INT64_MAX;
    for (const auto& c : f->cells) {
        for (const auto& e : c.curves) {
            curves.push_back(e);
            xmin = std::min(xmin, e.x); ymin = std::min(ymin, e.y);
        }
    }
    ldb_close(lf);
    if (curves.empty()) return;

    const int64_t pitch_dbu = (int64_t)std::llround(macro_um * dbu_per_um);
    const int64_t sub_n = 10, die_n = 69, ret_nx = 25, ret_ny = 32;
    const int64_t sub_pitch = sub_n * pitch_dbu;
    const int64_t die_pitch = (int64_t)std::llround(1000.0 * dbu_per_um);

    oasis_writer::Writer w;
    oasis_writer::Options wo;
    wo.unit = dbu_per_um;
    wo.curves = true;
    wo.threads = std::max(1, (int)std::thread::hardware_concurrency());
    if (!w.open(out_oas, wo)) return;

    w.begin_cell("ILT_BEOL_MACRO_C2");
    for (const auto& e : curves) {
        w.multigon(1, 0, e.x - xmin, e.y - ymin, e.shape);
    }
    w.end_cell();

    oasis_writer::Transform id_tr{};
    w.begin_cell("BEOL_SUBDIE_10x10");
    oasis_writer::Repetition r1; r1.regular = true; r1.cols = sub_n; r1.rows = sub_n; r1.dx = pitch_dbu; r1.rdy = pitch_dbu;
    w.placement("ILT_BEOL_MACRO_C2", id_tr, &r1);
    w.end_cell();

    w.begin_cell("BEOL_DIE_1x1mm");
    oasis_writer::Repetition r2; r2.regular = true; r2.cols = die_n; r2.rows = die_n; r2.dx = sub_pitch; r2.rdy = sub_pitch;
    w.placement("BEOL_SUBDIE_10x10", id_tr, &r2);
    w.end_cell();

    w.begin_cell("RETICLE_800MM2_C2");
    oasis_writer::Repetition r3; r3.regular = true; r3.cols = ret_nx; r3.rows = ret_ny; r3.dx = die_pitch; r3.rdy = die_pitch;
    w.placement("BEOL_DIE_1x1mm", id_tr, &r3);
    w.end_cell();

    w.close();
    const uint64_t n_macros = (uint64_t)ret_nx * ret_ny * die_n * die_n * sub_n * sub_n;
    std::printf("RETICLE_C2_MULTIGON_BUILT %s area_mm2=800.0 macro_instances=%llu leaf_multigons=%zu flat_curves=%llu\n",
                out_oas.c_str(), (unsigned long long)n_macros, curves.size(),
                (unsigned long long)(n_macros * curves.size()));
}

static void write_mbw_swath(const std::string& out_oas, const MacroGeom& g, double macro_um, int tiles_per_side) {
    // Tiled multi-frame swath (e.g. 28 x 28 macros = 40.32 um x 40.32 um, 2x2 fields of 20.16 um) for db_multibeam_writer
    const int64_t pitch_dbu = (int64_t)std::llround(macro_um * g.dbu_per_um);
    oasis_writer::Writer w;
    oasis_writer::Options wo;
    wo.unit = g.dbu_per_um;
    wo.threads = std::max(1, (int)std::thread::hardware_concurrency());
    if (!w.open(out_oas, wo)) return;
    w.begin_cell("ILT_BEOL_MACRO");
    for (const auto& p : g.polys) {
        std::vector<oasis_writer::Pt> shifted; shifted.reserve(p.pts.size());
        for (const auto& pt : p.pts) shifted.push_back({ pt.x - g.xmin, pt.y - g.ymin });
        w.polygon(1, 0, shifted.data(), shifted.size());
    }
    w.end_cell();
    oasis_writer::Transform id_tr{};
    w.begin_cell("MBW_SWATH");
    oasis_writer::Repetition r; r.regular = true; r.cols = tiles_per_side; r.rows = tiles_per_side; r.dx = pitch_dbu; r.rdy = pitch_dbu;
    w.placement("ILT_BEOL_MACRO", id_tr, &r);
    w.end_cell();
    w.close();
    std::printf("MBW_SWATH_BUILT %s grid=%dx%d extent_um=%.2fx%.2f\n",
                out_oas.c_str(), tiles_per_side, tiles_per_side, tiles_per_side * macro_um, tiles_per_side * macro_um);
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "usage: build_reticle_800mm2 MACRO_POLY.oas MACRO_MG.oas OUT_DIR [macro_um=1.44]\n");
        return 2;
    }
    std::string macro_poly = argv[1], macro_mg = argv[2], out_dir = argv[3];
    double macro_um = argc >= 5 ? std::atof(argv[4]) : 1.44;
    MacroGeom g;
    if (!load_macro_polys(macro_poly, g)) return 1;
    write_hier_reticle_polys(out_dir + "/reticle_800mm2_boxes.oas", g, macro_um, true);
    write_hier_reticle_polys(out_dir + "/reticle_800mm2_poly.oas", g, macro_um, false);
    if (macro_mg != "none") write_hier_reticle_multigon(macro_mg, out_dir + "/reticle_800mm2_c2_multigon.oas", macro_um);
    write_mbw_swath(out_dir + "/mbw_swath_4frame.oas", g, macro_um, 28);
    return 0;
}
