// File   : db_dxf2oas.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Rudimentary DXF -> OASIS converter and inspector (db/dxf_reader.hpp).
//
//   db_dxf2oas IN.dxf [OUT.oas] [--tol dbu] [--dbu um] [--unit um] [--layermap file]
//              [--curvi OUT.curvi] [--loops OUT.txt]
//
// OUT.oas: one POLYGON per flattened loop, in cell TOP, on the mapped layer with
// datatype = base datatype + nesting depth (depth 0 filled, 1 hole, 2 island, ...). OASIS
// polygons cannot carry the hole semantics, so a reader recovers the region as
//   R = D0 - (D1 - (D2 - ...)), per depth the union of its loops.
// --curvi writes the exact boundary pieces as rational NURBS records for the curvilinear
// kernel (curvi_main.f90). --loops writes the flattened oriented loops as text
// ("LOOP layer depth n" + n "x y" lines) for test scripts.
// stdout: per-layer summary with the nesting-rule area (sum of signed loop areas, exact).
#include "dxf_reader.hpp"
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

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: db_dxf2oas IN.dxf [OUT.oas] [--tol dbu] [--dbu um] [--unit um] "
                             "[--layermap f] [--curvi OUT] [--loops OUT]\n");
        return 2;
    }
    std::string in = argv[1], out, curvi, loops, lmap;
    dxf::Options o;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() { if (i + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", a.c_str()); std::exit(2); } return std::string(argv[++i]); };
        if (a == "--tol") o.tol_dbu = std::atof(val().c_str());
        else if (a == "--dbu") o.dbu_um = std::atof(val().c_str());
        else if (a == "--unit") o.unit_um = std::atof(val().c_str());
        else if (a == "--layermap") lmap = val();
        else if (a == "--curvi") curvi = val();
        else if (a == "--loops") loops = val();
        else if (out.empty()) out = a;
        else { std::fprintf(stderr, "unknown argument %s\n", a.c_str()); return 2; }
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
        oasis_writer::Options wo; wo.unit = 1.0 / o.dbu_um;
        if (!w.open(out, wo)) { std::fprintf(stderr, "db_dxf2oas: %s\n", w.error().c_str()); return 1; }
        w.begin_cell("TOP");
        std::vector<oasis_writer::Pt> pts;
        for (auto& L : D.loops) {
            pts.clear();
            for (size_t k = 0; k < L.xs.size(); ++k) pts.push_back({L.xs[k], L.ys[k]});
            auto p = ld[L.layer];
            w.polygon((uint64_t)p.first, (uint64_t)(p.second + L.depth), pts.data(), pts.size());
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
