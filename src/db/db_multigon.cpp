// File   : db_multigon.cpp
// Purpose: OASIS files with MULTIGON records (multigon.hpp).
//   db_multigon IN.oas                    per layer: shapes, sections by type, points, area
//   db_multigon IN.oas --dump             the shapes as text, one line per perimeter
//   db_multigon IN.oas OUT.oas            write it again, curves as curves
//   db_multigon IN.oas OUT.oas --flatten  polygons instead of curves, for readers without MULTIGON; --tol dbu (0.5)
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>

int main(int argc, char** argv) {
    std::string in, out;
    bool dump = false, flat = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--dump") dump = true;
        else if (a == "--flatten") flat = true;
        else if (a == "--tol" && i + 1 < argc) setenv("LDB_CURVE_TOL", argv[++i], 1);
        else if (a[0] == '-') { in.clear(); break; }
        else if (in.empty()) in = a;
        else out = a;
    }
    if (in.empty() || (flat && out.empty())) {
        std::fprintf(stderr, "usage: db_multigon IN.oas [--dump] [OUT.oas [--flatten [--tol dbu]]]\n");
        return 2;
    }
    char err[512] = "";
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_SHAPES | (flat ? 0u : LDB_OPEN_CURVES);
    ldb_file_t* h = ldb_open_opts(in.c_str(), &o, err, sizeof err);
    if (!h) { std::fprintf(stderr, "db_multigon: %s\n", err); return 1; }
    if (!out.empty()) {
        ldb_oasis_write_opts_t wo;
        ldb_oasis_write_opts_default(&wo);
        wo.reencode = 1;
        if (ldb_write_oasis_opts(h, out.c_str(), &wo, err, sizeof err) != 0) { std::fprintf(stderr, "db_multigon: %s\n", err); return 1; }
    }
    struct Sum { size_t shapes = 0, copies = 0, holes = 0, points = 0, sections[5] = {0, 0, 0, 0, 0}; double area = 0; };
    std::map<std::pair<int, int>, Sum> sum;
    std::vector<multigon::Cubic> cs;
    for (auto& c : ((LdbFile*)h)->cells) {
        if (dump) std::printf("CELL %s\n", c.name.c_str());
        for (auto& e : c.curves) {
            Sum& s = sum[{e.layer, e.datatype}];
            const size_t n = (size_t)e.rep.count();
            double area = 0;
            s.shapes++; s.copies += n; s.holes += e.shape.perimeters.size() - 1;
            if (dump) {
                std::printf("MULTIGON %d %d %lld %lld AT", e.layer, e.datatype, (long long)e.x, (long long)e.y);
                e.rep.for_each([](int64_t x, int64_t y) { std::printf(" %lld %lld", (long long)x, (long long)y); });
                std::printf("\n");
            }
            for (size_t i = 0; i < e.shape.perimeters.size(); ++i) {
                auto& p = e.shape.perimeters[i];
                multigon::cubics(p, cs);
                area += (i ? -0.5 : 0.5) * std::fabs(multigon::area2(cs)) * (double)p.rep.count();
                if (dump) {
                    std::printf(" PERIMETER %lld %lld AT", (long long)p.dx, (long long)p.dy);
                    p.rep.for_each([](int64_t x, int64_t y) { std::printf(" %lld %lld", (long long)x, (long long)y); });
                }
                for (auto& q : p.sections) {
                    s.sections[q.type]++; s.points += q.pts.size();
                    if (!dump) continue;
                    std::printf(" SECTION %d %.17g", q.type, q.ratio);
                    for (auto& v : q.pts) std::printf(" %lld %lld", (long long)v.x, (long long)v.y);
                }
                if (dump) std::printf("\n");
            }
            s.area += area * (double)n;
        }
    }
    if (!dump)
        for (auto& kv : sum) {
            const Sum& s = kv.second;
            std::printf("LAYER %d/%d multigons=%zu copies=%zu holes=%zu points=%zu lines=%zu bezier=%zu implicit=%zu bspline=%zu periodic=%zu area=%.6g\n",
                        kv.first.first, kv.first.second, s.shapes, s.copies, s.holes, s.points, s.sections[0], s.sections[1], s.sections[2], s.sections[3], s.sections[4], s.area);
        }
    ldb_close(h);
    return 0;
}
