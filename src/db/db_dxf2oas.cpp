// File   : db_dxf2oas.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Rudimentary DXF -> OASIS converter and inspector (db/dxf_reader.hpp).
//
//   db_dxf2oas IN.dxf [OUT.oas] [--tol dbu] [--dbu um] [--unit um] [--layermap file]
//              [--curvi OUT.curvi] [--loops OUT.txt] [--keyhole] [--hier] [--multigon]
//
// OUT.oas: one POLYGON per flattened loop, in cell TOP, on the mapped layer with
// datatype = base datatype + nesting depth (depth 0 filled, 1 hole, 2 island, ...). OASIS
// polygons cannot carry the hole semantics, so a reader recovers the region as
//   R = D0 - (D1 - (D2 - ...)), per depth the union of its loops.
// --keyhole instead writes the region itself: every filled loop (even depth) with the holes
// it encloses joined by zero-width keyhole cuts (keyhole.hpp), all on the base datatype.
// --hier keeps the hierarchy: a cell per BLOCK (its region, as --keyhole), a placement or array per INSERT
// (dxf::read_hier says which INSERTs are expanded instead). --unit 4 on a drawing in um magnifies 4 x.
// --multigon writes the curves themselves as OASIS MULTIGON records (multigon.hpp), holes included; with --hier
// too.  --tol then has no effect on the shapes.  Only readers of that extension can open the file.
// --curvi writes the exact boundary pieces as rational NURBS records for the curvilinear
// kernel (curvi_main.f90). --loops writes the flattened oriented loops as text
// ("LOOP layer depth n" + n "x y" lines) for test scripts.
// stdout: per-layer summary with the nesting-rule area (sum of signed loop areas, exact).
#include "dxf_reader.hpp"
#include "keyhole.hpp"
#include "oasis_writer.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>

extern "C" void* ldb_dxf_load(const char*, double, double, double, const char*, char*, size_t);
extern "C" int ldb_dxf_nlayers(void*);
extern "C" void ldb_dxf_layer(void*, int, int*, int*, char*, size_t);
extern "C" void ldb_polys_free(void*);

namespace {
typedef std::map<std::string, std::pair<int, int>> LayerMap;

// The region of a drawing as keyholed polygons in the open cell.
void write_region(oasis_writer::Writer& w, const dxf::Drawing& D, LayerMap& ld) {
    std::vector<oasis_writer::Pt> pts;
    for (auto& nm : D.layers) {
        auto p = ld[nm];
        std::vector<keyhole::Ring> rings, wide, out;
        for (auto& L : D.loops) {
            if (L.layer != nm) continue;
            keyhole::Ring r;
            for (size_t k = 0; k < L.xs.size(); ++k) r.push_back({L.xs[k], L.ys[k]});
            (L.solid_add ? wide : rings).push_back(std::move(r));   // wide-polyline outline: no holes
        }
        keyhole::Stats ks;
        std::string kerr;
        if (!keyhole::cut(rings, out, &ks, &kerr)) std::printf("WARNING layer %s: %s\n", nm.c_str(), kerr.c_str());
        std::printf("KEYHOLE %s outers=%zu holes=%zu axis_cuts=%zu vertex_cuts=%zu touch_cuts=%zu splits=%zu\n",
                    nm.c_str(), ks.outers, ks.holes, ks.axis_cuts, ks.vertex_cuts, ks.touch_cuts, ks.edge_splits);
        for (auto* v : {&wide, &out})
            for (auto& r : *v) {
                pts.clear();
                for (auto& q : r) pts.push_back({q.x, q.y});
                w.polygon((uint64_t)p.first, (uint64_t)p.second, pts.data(), pts.size());
            }
    }
}

// The same region as MULTIGONs.
void write_curves(oasis_writer::Writer& w, const dxf::Drawing& D, LayerMap& ld) {
    std::vector<multigon::Shape> g;
    for (auto& nm : D.layers) {
        size_t holes = 0, points = 0, n[5] = {0, 0, 0, 0, 0};
        dxf::multigons(D, nm, g);
        for (auto& s : g) {
            holes += s.perimeters.size() - 1;
            for (auto& p : s.perimeters) for (auto& c : p.sections) { n[c.type]++; points += c.pts.size(); }
            w.multigon((uint64_t)ld[nm].first, (uint64_t)ld[nm].second, 0, 0, s);
        }
        std::printf("MULTIGON %s shapes=%zu holes=%zu points=%zu lines=%zu bezier=%zu periodic=%zu\n", nm.c_str(), g.size(), holes, points,
                    n[multigon::LINES], n[multigon::BEZIER], n[multigon::BSPLINE_PERIODIC]);
    }
}

int convert_hier(const std::string& in, const std::string& out, const std::string& lmap, const dxf::Options& o, bool curves) {
    std::vector<dxf::HierCell> cells;
    std::string err;
    LayerMap ld;
    auto fail = [&](const std::string& m) { std::fprintf(stderr, "db_dxf2oas: %s\n", m.c_str()); return 1; };
    if (!dxf::read_hier(in, o, cells, err)) return fail(err);
    std::set<std::string> names;
    for (auto& c : cells) names.insert(c.D.layers.begin(), c.D.layers.end());
    if (!dxf::layer_numbers(lmap, std::vector<std::string>(names.begin(), names.end()), ld, err)) return fail(err);
    oasis_writer::Writer w;
    oasis_writer::Options wo; wo.unit = 1.0 / o.dbu_um; wo.curves = curves;
    if (!w.open(out, wo)) return fail(w.error());
    w.add_top_cell(cells.back().name);
    for (auto& c : cells) {
        size_t nv = 0; long double a2 = 0; int64_t np = 0;
        for (auto& L : c.D.loops) { nv += L.xs.size(); a2 += L.area2; }
        std::printf("CELL %s loops=%zu vertices=%zu area2=%.0Lf", c.name.c_str(), c.D.loops.size(), nv, a2);
        w.begin_cell(c.name);
        for (auto& p : c.places) {
            oasis_writer::Transform t; t.x = p.x; t.y = p.y; t.angle = 90.0 * p.quarter; t.mirror = p.mirror;
            auto rep = oasis_writer::Repetition::lattice(p.cols, p.dx, p.dy, p.rows, p.rdx, p.rdy);
            w.placement(p.cell, t, p.cols * p.rows > 1 ? &rep : nullptr);
            np += p.cols * p.rows;
        }
        std::printf(" inserts=%zu placements=%lld\n", c.places.size(), (long long)np);
        for (auto& m : c.D.st.warnings) std::printf("WARNING %s: %s\n", c.name.c_str(), m.c_str());
        if (curves) write_curves(w, c.D, ld); else write_region(w, c.D, ld);
        w.end_cell();
    }
    if (!w.close()) return fail(w.error());
    for (auto& n : names) std::printf("LAYER %s -> %d/%d\n", n.c_str(), ld[n].first, ld[n].second);
    return 0;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: db_dxf2oas IN.dxf [OUT.oas] [--tol dbu] [--dbu um] [--unit um] "
                             "[--layermap f] [--curvi OUT] [--loops OUT] [--keyhole] [--hier] [--multigon]\n");
        return 2;
    }
    std::string in = argv[1], out, curvi, loops, lmap;
    dxf::Options o;
    bool kh = false, hier = false, curves = false;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() { if (i + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", a.c_str()); std::exit(2); } return std::string(argv[++i]); };
        if (a == "--tol") o.tol_dbu = std::atof(val().c_str());
        else if (a == "--dbu") o.dbu_um = std::atof(val().c_str());
        else if (a == "--unit") o.unit_um = std::atof(val().c_str());
        else if (a == "--layermap") lmap = val();
        else if (a == "--curvi") curvi = val();
        else if (a == "--loops") loops = val();
        else if (a == "--keyhole") kh = true;
        else if (a == "--hier") hier = true;
        else if (a == "--multigon") curves = true;
        else if (out.empty()) out = a;
        else { std::fprintf(stderr, "unknown argument %s\n", a.c_str()); return 2; }
    }
    if (hier) {
        if (out.empty() || !curvi.empty() || !loops.empty()) { std::fprintf(stderr, "db_dxf2oas: --hier needs OUT.oas and takes no --curvi / --loops\n"); return 2; }
        return convert_hier(in, out, lmap, o, curves);
    }
    dxf::Drawing D;
    std::string err;
    if (!dxf::read(in, o, D, err)) { std::fprintf(stderr, "db_dxf2oas: %s\n", err.c_str()); return 1; }
    // layer numbers: the same assignment as the CTR path (ldb_dxf_load)
    char e[512] = {0};
    void* h = ldb_dxf_load(in.c_str(), o.tol_dbu, o.dbu_um, o.unit_um, lmap.c_str(), e, sizeof e);
    if (!h) { std::fprintf(stderr, "db_dxf2oas: %s\n", e); return 1; }
    std::map<std::string, std::pair<int, int>> ld;
    for (int k = 0; k < ldb_dxf_nlayers(h); ++k) {
        int l, d; char nm[256];
        ldb_dxf_layer(h, k, &l, &d, nm, sizeof nm);
        ld[nm] = {l, d};
    }
    ldb_polys_free(h);

    std::printf("DXF %s unit=%.9g um dbu=%.9g um tol=%.4g dbu loops=%d open_dropped=%d\n", in.c_str(), D.unit_um,
                o.dbu_um, o.tol_dbu, D.st.loops, D.st.open_chains_dropped);
    for (auto& kv : D.st.entities) std::printf("ENTITY %s %d\n", kv.first.c_str(), kv.second);
    for (auto& kv : D.st.skipped) std::printf("SKIPPED %s %d\n", kv.first.c_str(), kv.second);
    for (auto& w : D.st.warnings) std::printf("WARNING %s\n", w.c_str());
    for (auto& nm : D.layers) {
        long double a2 = 0; int n = 0, maxd = 0; size_t nv = 0;
        for (auto& L : D.loops)
            if (L.layer == nm) { a2 += L.area2; ++n; maxd = std::max(maxd, L.depth); nv += L.xs.size(); }
        std::printf("LAYER %s -> %d/%d loops=%d vertices=%zu maxdepth=%d area2=%.0Lf\n", nm.c_str(), ld[nm].first,
                    ld[nm].second, n, nv, maxd, a2);
    }
    if (!out.empty()) {
        oasis_writer::Writer w;
        oasis_writer::Options wo; wo.unit = 1.0 / o.dbu_um; wo.curves = curves;
        if (!w.open(out, wo)) { std::fprintf(stderr, "db_dxf2oas: %s\n", w.error().c_str()); return 1; }
        w.begin_cell("TOP");
        std::vector<oasis_writer::Pt> pts;
        if (curves) {
            write_curves(w, D, ld);
        } else if (kh) {
            write_region(w, D, ld);
        } else {
            for (auto& L : D.loops) {
                pts.clear();
                for (size_t k = 0; k < L.xs.size(); ++k) pts.push_back({L.xs[k], L.ys[k]});
                auto p = ld[L.layer];
                w.polygon((uint64_t)p.first, (uint64_t)(p.second + L.depth), pts.data(), pts.size());
            }
        }
        w.end_cell();
        if (!w.close()) { std::fprintf(stderr, "db_dxf2oas: %s\n", w.error().c_str()); return 1; }
    }
    if (!curvi.empty() && !dxf::write_curvi(D, curvi, err)) { std::fprintf(stderr, "db_dxf2oas: %s\n", err.c_str()); return 1; }
    if (!loops.empty()) {
        FILE* f = std::fopen(loops.c_str(), "w");
        if (!f) { std::fprintf(stderr, "db_dxf2oas: cannot write %s\n", loops.c_str()); return 1; }
        for (auto& L : D.loops) {
            std::fprintf(f, "LOOP %s %d %zu\n", L.layer.c_str(), L.depth, L.xs.size());
            for (size_t k = 0; k < L.xs.size(); ++k) std::fprintf(f, "%lld %lld\n", (long long)L.xs[k], (long long)L.ys[k]);
        }
        std::fclose(f);
    }
    return 0;
}
