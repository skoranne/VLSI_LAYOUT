// File   : anyangle_capi.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: C API for the any-angle engine (Fortran, trap_merge.f90):
//   * ldb_polys_*: exact flattened polygons of selected layers (paths as outlines, boxes as
//     4-point polygons), as CSR arrays (1-based offsets for Fortran);
//   * ldb_ow_*:    streaming OASIS output of rectangles, horizontal trapezoids (RECTANGLE /
//     CTRAPEZOID / TRAPEZOID records chosen per shape) and polygons (oasis_writer::Writer).
#include "layoutdb.h"
#include "oasis_writer.hpp"
#include "dxf_reader.hpp"
#include <fstream>
#include <regex>
#include <set>
#include <sstream>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <map>
#include <string>
#include <vector>

namespace {
struct LayerPolys { std::vector<int64_t> off{1}; std::vector<int64_t> xs, ys; };
struct PolySet {
    std::map<std::pair<int, int>, int> sel;
    std::vector<LayerPolys> L;
    double unit = 0;
    std::vector<std::string> names;              // DXF: source layer name per selection
    std::vector<std::pair<int, int>> ld;         // DXF: assigned (layer, datatype)
};
}

// ldb_polys_load2: like ldb_polys_load, but resolves cells through library files (the CTR
// `decl hierdesign d = LIB... TOP` form; without the libraries a wrapper top file flattens
// to nothing) and optionally keeps only polygons whose bbox meets win = {x0,y0,x1,y1}.
// ldb_polys_load3: ldb_polys_load2 flattened from `cell` only (NULL/"": all top cells).
extern "C" void* ldb_polys_load3(const char* path, int nlibs, const char* const* libs,
                                 int nsel, const int* layers, const int* dts,
                                 const int64_t* win, const char* cell, char* err, size_t errsz);
extern "C" void* ldb_polys_load2(const char* path, int nlibs, const char* const* libs,
                                 int nsel, const int* layers, const int* dts,
                                 const int64_t* win, char* err, size_t errsz) {
    return ldb_polys_load3(path, nlibs, libs, nsel, layers, dts, win, nullptr, err, errsz);
}

extern "C" void* ldb_polys_load3(const char* path, int nlibs, const char* const* libs,
                                 int nsel, const int* layers, const int* dts,
                                 const int64_t* win, const char* cell, char* err, size_t errsz) {
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_SHAPES;
    ldb_file_t* f = ldb_open_opts(path, &o, err, errsz);
    if (!f) return nullptr;
    std::vector<ldb_file_t*> lf;
    for (int i = 0; i < nlibs; ++i) {
        ldb_file_t* l = ldb_open_opts(libs[i], &o, err, errsz);
        if (!l || ldb_attach_library(f, l) != 0) {
            if (l) ldb_close(l);
            for (auto* x : lf) ldb_close(x);
            ldb_close(f);
            if (err && errsz) std::snprintf(err, errsz, "ldb_polys_load2: cannot attach library %s", libs[i]);
            return nullptr;
        }
        lf.push_back(l);
    }
    auto* P = new PolySet();
    P->L.resize((size_t)nsel);
    for (int i = 0; i < nsel; ++i) P->sel[{layers[i], dts[i]}] = i;
    P->unit = ldb_dbu_per_micron(f);
    struct Ctx { PolySet* P; const int64_t* win; };
    Ctx ctx{P, win};
    const int rc = ldb_iterate_polygons_flat_cell(f, cell, [](void* ud, const char*, int layer, int dt, int, int n,
                                    const int64_t* xs, const int64_t* ys) {
        auto* c = (Ctx*)ud;
        auto it = c->P->sel.find({layer, dt});
        if (it == c->P->sel.end() || n < 3) return;
        if (c->win) {
            int64_t x0 = xs[0], x1 = xs[0], y0 = ys[0], y1 = ys[0];
            for (int i = 1; i < n; ++i) {
                x0 = std::min(x0, xs[i]); x1 = std::max(x1, xs[i]);
                y0 = std::min(y0, ys[i]); y1 = std::max(y1, ys[i]);
            }
            if (x1 < c->win[0] || x0 > c->win[2] || y1 < c->win[1] || y0 > c->win[3]) return;
        }
        LayerPolys& L = c->P->L[(size_t)it->second];
        L.xs.insert(L.xs.end(), xs, xs + n);
        L.ys.insert(L.ys.end(), ys, ys + n);
        L.off.push_back((int64_t)L.xs.size() + 1);
    }, &ctx);
    ldb_close(f);                       // libraries are closed after the primary file
    for (auto* x : lf) ldb_close(x);
    if (rc == -2) {
        if (err && errsz) std::snprintf(err, errsz, "ldb_polys_load3: no cell %s", cell);
        delete P;
        return nullptr;
    }
    return P;
}

extern "C" void* ldb_polys_load(const char* path, int nsel, const int* layers, const int* dts,
                                char* err, size_t errsz) {
    return ldb_polys_load2(path, 0, nullptr, nsel, layers, dts, nullptr, err, errsz);
}

extern "C" int64_t ldb_polys_count(void* h, int k, int64_t* nvert) {
    auto* P = (PolySet*)h;
    const LayerPolys& L = P->L[(size_t)k];
    *nvert = (int64_t)L.xs.size();
    return (int64_t)L.off.size() - 1;
}

extern "C" void ldb_polys_get(void* h, int k, int64_t* poff, int64_t* xs, int64_t* ys) {
    auto* P = (PolySet*)h;
    LayerPolys& L = P->L[(size_t)k];
    std::memcpy(poff, L.off.data(), L.off.size() * sizeof(int64_t));
    if (!L.xs.empty()) {
        std::memcpy(xs, L.xs.data(), L.xs.size() * sizeof(int64_t));
        std::memcpy(ys, L.ys.data(), L.ys.size() * sizeof(int64_t));
    }
    L = LayerPolys();                 // release
}

// ldb_dxf_load: rudimentary DXF (db/dxf_reader.hpp) as a PolySet, one selection per DXF layer
// that carries loops. Loops are flattened to chord sagitta <= tol_dbu and oriented by the
// nesting rule (CCW filled, CW holes): use the oriented (non-normalised) winding when merging.
// Layer numbers: `layermap` lines "NAME L D" (or "NAME L/D"); otherwise names of the form
// L<n>_D<m>, <n>/<m> or <n> map to themselves and other names get the next free layer, dt 0.
extern "C" void* ldb_dxf_load(const char* path, double tol_dbu, double dbu_um, double unit_um,
                              const char* layermap, char* err, size_t errsz) {
    dxf::Options o;
    o.tol_dbu = tol_dbu > 0 ? tol_dbu : 1.0;
    o.dbu_um = dbu_um > 0 ? dbu_um : 0.001;
    o.unit_um = unit_um;
    dxf::Drawing D;
    std::string e;
    if (!dxf::read(path, o, D, e)) {
        if (err && errsz) std::snprintf(err, errsz, "ldb_dxf_load: %s", e.c_str());
        return nullptr;
    }
    for (auto& w : D.st.warnings) std::fprintf(stderr, "DXF warning: %s\n", w.c_str());
    std::map<std::string, std::pair<int, int>> m;
    if (layermap && *layermap) {
        std::ifstream f(layermap);
        if (!f) {
            if (err && errsz) std::snprintf(err, errsz, "ldb_dxf_load: cannot open layer map %s", layermap);
            return nullptr;
        }
        std::string line;
        while (std::getline(f, line)) {
            for (auto& ch : line) if (ch == '/') ch = ' ';
            std::istringstream is(line);
            std::string nm; int l, d = 0;
            if (is >> nm >> l) { if (!(is >> d)) d = 0; m[nm] = {l, d}; }
        }
    }
    std::set<int> taken;
    std::regex r1("^L([0-9]+)_D([0-9]+)$"), r2("^([0-9]+)/([0-9]+)$"), r3("^([0-9]+)$");
    for (auto& nm : D.layers) {
        std::smatch sm;
        if (m.count(nm)) continue;
        if (std::regex_match(nm, sm, r1) || std::regex_match(nm, sm, r2)) m[nm] = {std::stoi(sm[1]), std::stoi(sm[2])};
        else if (std::regex_match(nm, sm, r3)) m[nm] = {std::stoi(sm[1]), 0};
    }
    for (auto& kv : m) taken.insert(kv.second.first);
    int next = 1;
    for (auto& nm : D.layers) {
        if (m.count(nm)) continue;
        while (taken.count(next)) ++next;
        m[nm] = {next, 0}; taken.insert(next);
    }
    auto* P = new PolySet();
    P->unit = 1.0 / o.dbu_um;
    std::map<std::string, int> idx;
    for (auto& nm : D.layers) {
        idx[nm] = (int)P->names.size();
        P->names.push_back(nm);
        P->ld.push_back(m[nm]);
        P->sel[m[nm]] = idx[nm];
    }
    P->L.resize(P->names.size());
    for (auto& lp : D.loops) {
        LayerPolys& L = P->L[(size_t)idx[lp.layer]];
        L.xs.insert(L.xs.end(), lp.xs.begin(), lp.xs.end());
        L.ys.insert(L.ys.end(), lp.ys.begin(), lp.ys.end());
        L.off.push_back((int64_t)L.xs.size() + 1);
    }
    return P;
}

extern "C" int ldb_dxf_nlayers(void* h) { return (int)((PolySet*)h)->names.size(); }

extern "C" void ldb_dxf_layer(void* h, int k, int* layer, int* dt, char* name, size_t namesz) {
    auto* P = (PolySet*)h;
    *layer = P->ld[(size_t)k].first; *dt = P->ld[(size_t)k].second;
    if (name && namesz) std::snprintf(name, namesz, "%s", P->names[(size_t)k].c_str());
}

extern "C" double ldb_polys_unit(void* h) { return ((PolySet*)h)->unit; }
extern "C" void ldb_polys_free(void* h) { delete (PolySet*)h; }

extern "C" void* ldb_ow_open(const char* path, double unit) {
    auto* w = new oasis_writer::Writer();
    oasis_writer::Options o;
    if (unit > 0) o.unit = unit;
    if (!w->open(path, o)) { std::fprintf(stderr, "ldb_ow_open: %s\n", w->error().c_str()); delete w; return nullptr; }
    return w;
}
extern "C" void ldb_ow_begin_cell(void* h, const char* name) {
    auto* w = (oasis_writer::Writer*)h; w->add_top_cell(name); w->begin_cell(name);
}
extern "C" void ldb_ow_end_cell(void* h) { ((oasis_writer::Writer*)h)->end_cell(); }
extern "C" void ldb_ow_rect(void* h, int l, int d, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    ((oasis_writer::Writer*)h)->rectangle((uint64_t)l, (uint64_t)d, x1, y1, x2 - x1, y2 - y1);
}
extern "C" void ldb_ow_trap(void* h, int l, int d, int64_t y1, int64_t y2, int64_t xbl, int64_t xbr,
                            int64_t xtl, int64_t xtr) {
    ((oasis_writer::Writer*)h)->trapezoid_h((uint64_t)l, (uint64_t)d, y1, y2, xbl, xbr, xtl, xtr);
}
extern "C" void ldb_ow_polygon(void* h, int l, int d, int n, const int64_t* xs, const int64_t* ys) {
    std::vector<ldbgeom::Pt> p((size_t)n);
    for (int i = 0; i < n; ++i) { p[(size_t)i].x = xs[i]; p[(size_t)i].y = ys[i]; }
    ((oasis_writer::Writer*)h)->polygon((uint64_t)l, (uint64_t)d, p.data(), p.size());
}
// stats: rectangles, trapezoids, ctrapezoids, polygons, degenerate, bytes. Returns 0 on success.
extern "C" int ldb_ow_close(void* h, int64_t* stats) {
    auto* w = (oasis_writer::Writer*)h;
    const bool ok = w->close();
    const auto& s = w->stats();
    if (stats) {
        stats[0] = (int64_t)s.rectangles; stats[1] = (int64_t)s.trapezoids; stats[2] = (int64_t)s.ctrapezoids;
        stats[3] = (int64_t)s.polygons; stats[4] = (int64_t)s.degenerate; stats[5] = (int64_t)s.bytes;
    }
    if (!ok) std::fprintf(stderr, "ldb_ow_close: %s\n", w->error().c_str());
    delete w;
    return ok ? 0 : 1;
}
