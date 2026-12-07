// File   : array_synth.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: CTR `decl arraydesign` support: write a small wrapper OASIS whose top cell places
//          one library cell COLS x ROWS times, optionally rotated by an arbitrary angle.
//
// Semantics (ARRAY ... ROT theta):
//   * lattice point p_ij = org + (i*step_x, j*step_y) is laid out in the array frame and the
//     whole array is rotated about the origin: offset o_ij = round(R(theta) * p_ij), an integer;
//   * every instance is the library cell under the transform (theta, mirror) displaced by o_ij.
//   Because o_ij is an integer, a flattened vertex is round(R*v + t_inner) + o_ij for every
//   reader that rounds once (KLayout, ldbflat::Affine::apply): all instances are exact integer
//   translates of one another, which compact/replicated storage and band checks rely on.
//   The offsets are written as an explicit-point repetition (OASIS repetition type 10/11), so
//   the file states the integer offsets instead of a lattice that readers would re-round.
#include "layoutdb.h"
#include "ldb_guard.hpp"
#include "layoutdb_internal.hpp"
#include "flat_xform.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

extern "C" int ldb_extent_whole_hier(ldb_file_t* fh, const char* top_cell, ldb_extent_t* out);

namespace {
std::string root_cell(LdbFile* f) {
    std::map<std::string, int> indeg;
    for (auto& c : f->cells) {
        indeg[c.name];
        for (auto& r : c.refs) indeg[r]++;
        for (auto& ins : c.instances) indeg[ins.ref_name]++;
    }
    std::string best;
    int nroot = 0;
    for (auto& c : f->cells)
        if (indeg[c.name] == 0 && (!c.boxes.empty() || !c.instances.empty() || !c.refs.empty() ||
                                   !c.polys.empty() || c.boxes_on_disk || !c.boxes_compact.empty())) {
            best = c.name; ++nroot;
        }
    return nroot == 1 ? best : std::string();
}
}

// Returns 0 on success. ext_out = {xmin, ymin, xmax, ymax} of the arrayed design (bbox of the
// rotated cell bbox over all instances); info_out = {cell_w, cell_h, step_x, step_y, n_inst}.
extern "C" int ldb_array_write(const char* lib_path, const char* cell_in, const char* out_path,
                               const char* top_name, int64_t cols, int64_t rows,
                               int64_t step_x, int64_t step_y, int64_t gap, double angle_deg,
                               int64_t org_x, int64_t org_y, int mirror,
                               int64_t* ext_out, int64_t* info_out, char* err, size_t errsz) { LDB_API_TRY
    auto fail = [&](const std::string& m) {
        if (err && errsz) std::snprintf(err, errsz, "%s", m.c_str());
        return 1;
    };
    if (cols < 1 || rows < 1) return fail("arraydesign: COLS and ROWS must be >= 1");
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_LOW_MEMORY;
    ldb_file_t* fh = ldb_open_opts(lib_path, &o, err, errsz);
    if (!fh) return 1;
    auto* f = (LdbFile*)fh;
    std::string cell = (cell_in && cell_in[0] && std::strcmp(cell_in, "-") != 0) ? std::string(cell_in) : root_cell(f);
    if (cell.empty()) { ldb_close(fh); return fail("arraydesign: library has no unique top cell; name the cell"); }
    if (!ldb_find_cell_with_libs(f, cell)) { ldb_close(fh); return fail("arraydesign: cell '" + cell + "' not in " + lib_path); }
    ldb_extent_t e{};
    if (ldb_extent_whole_hier(fh, cell.c_str(), &e) != 0 || !e.valid) { ldb_close(fh); return fail("arraydesign: cell '" + cell + "' is empty"); }
    const double unit = ldb_dbu_per_micron(fh);
    ldb_close(fh);

    const int64_t w = e.xmax - e.xmin, h = e.ymax - e.ymin;
    const int64_t sx = step_x > 0 ? step_x : w + gap, sy = step_y > 0 ? step_y : h + gap;
    double cs, sn;
    ldbflat::cos_sin_deg(angle_deg, cs, sn);

    // rotated (and mirrored) cell bbox about the cell origin
    ldbflat::Affine cellx;
    { LdbTransform t; t.mag = 1.0; t.angle_deg = angle_deg; t.mirror_x = mirror; t.cols = t.rows = 1;
      cellx = ldbflat::from_placement(t, 0, 0); }
    int64_t cx0 = INT64_MAX, cy0 = INT64_MAX, cx1 = INT64_MIN, cy1 = INT64_MIN;
    const int64_t px[4] = { e.xmin, e.xmax, e.xmax, e.xmin }, py[4] = { e.ymin, e.ymin, e.ymax, e.ymax };
    for (int k = 0; k < 4; ++k) {
        int64_t X, Y; cellx.apply(px[k], py[k], X, Y);
        cx0 = std::min(cx0, X); cx1 = std::max(cx1, X); cy0 = std::min(cy0, Y); cy1 = std::max(cy1, Y);
    }
    oasis_writer::Repetition rep;
    rep.regular = false;
    rep.offs.reserve((size_t)(cols * rows));
    int64_t ox0 = INT64_MAX, oy0 = INT64_MAX, ox1 = INT64_MIN, oy1 = INT64_MIN;
    for (int64_t j = 0; j < rows; ++j)
        for (int64_t i = 0; i < cols; ++i) {
            const double x = (double)org_x + (double)i * (double)sx, y = (double)org_y + (double)j * (double)sy;
            const int64_t X = (int64_t)std::llround(cs * x - sn * y), Y = (int64_t)std::llround(sn * x + cs * y);
            rep.offs.push_back({ X, Y });
            ox0 = std::min(ox0, X); ox1 = std::max(ox1, X); oy0 = std::min(oy0, Y); oy1 = std::max(oy1, Y);
        }
    ext_out[0] = ox0 + cx0; ext_out[1] = oy0 + cy0; ext_out[2] = ox1 + cx1; ext_out[3] = oy1 + cy1;
    info_out[0] = w; info_out[1] = h; info_out[2] = sx; info_out[3] = sy; info_out[4] = cols * rows;

    oasis_writer::Writer wr;
    oasis_writer::Options wo;
    if (unit > 0) wo.unit = unit;
    if (!wr.open(out_path, wo)) return fail("arraydesign: " + wr.error());
    const std::string top = (top_name && top_name[0]) ? std::string(top_name) : cell + "_ARRAY";
    wr.add_top_cell(top);
    wr.begin_cell(top);
    oasis_writer::Transform t;
    t.angle = angle_deg; t.mirror = mirror != 0;
    if (cols * rows == 1) { t.x = rep.offs[0].x; t.y = rep.offs[0].y; wr.placement(cell, t, nullptr); }
    else wr.placement(cell, t, &rep);
    wr.end_cell();
    if (!wr.close()) return fail("arraydesign: " + wr.error());
    return 0;
 LDB_API_CATCH_EB(-1, err, errsz) }

// Instance offsets of `decl arraydesign` (same arithmetic as ldb_array_write): offs[2k], offs[2k+1]
// = o_ij for k = j*cols + i; info_out as in ldb_array_write; ext_out = {xmin, ymin, xmax, ymax} of
// the unrotated cell. Used by the replicated (compact) trapezoid band runner, which flattens the
// cell once under (angle, mirror) about the origin and translates it by o_ij.
extern "C" int ldb_array_offsets(const char* lib_path, const char* cell_in,
                                 int64_t cols, int64_t rows, int64_t step_x, int64_t step_y, int64_t gap,
                                 double angle_deg, int64_t org_x, int64_t org_y,
                                 int64_t* offs, int64_t* ext_out, int64_t* info_out, char* err, size_t errsz) { LDB_API_TRY
    auto fail = [&](const std::string& m) {
        if (err && errsz) std::snprintf(err, errsz, "%s", m.c_str());
        return 1;
    };
    if (cols < 1 || rows < 1) return fail("array offsets: COLS and ROWS must be >= 1");
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_LOW_MEMORY;
    ldb_file_t* fh = ldb_open_opts(lib_path, &o, err, errsz);
    if (!fh) return 1;
    auto* f = (LdbFile*)fh;
    std::string cell = (cell_in && cell_in[0] && std::strcmp(cell_in, "-") != 0) ? std::string(cell_in) : root_cell(f);
    if (cell.empty() || !ldb_find_cell_with_libs(f, cell)) { ldb_close(fh); return fail("array offsets: no cell"); }
    ldb_extent_t e{};
    if (ldb_extent_whole_hier(fh, cell.c_str(), &e) != 0 || !e.valid) { ldb_close(fh); return fail("array offsets: empty cell"); }
    ldb_close(fh);
    const int64_t w = e.xmax - e.xmin, h = e.ymax - e.ymin;
    const int64_t sx = step_x > 0 ? step_x : w + gap, sy = step_y > 0 ? step_y : h + gap;
    double cs, sn;
    ldbflat::cos_sin_deg(angle_deg, cs, sn);
    for (int64_t j = 0; j < rows; ++j)
        for (int64_t i = 0; i < cols; ++i) {
            const double x = (double)org_x + (double)i * (double)sx, y = (double)org_y + (double)j * (double)sy;
            offs[2 * (j * cols + i)] = (int64_t)std::llround(cs * x - sn * y);
            offs[2 * (j * cols + i) + 1] = (int64_t)std::llround(sn * x + cs * y);
        }
    ext_out[0] = e.xmin; ext_out[1] = e.ymin; ext_out[2] = e.xmax; ext_out[3] = e.ymax;
    info_out[0] = w; info_out[1] = h; info_out[2] = sx; info_out[3] = sy; info_out[4] = cols * rows;
    return 0;
 LDB_API_CATCH_EB(-1, err, errsz) }
