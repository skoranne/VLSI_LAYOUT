// db_picroute: command-line front end of the PIC router (pic_route.cpp, pic_api.h).
//
//   db_picroute SPEC [-o OUT.oas] [-threads N] [-cells] [-bench] [-repeat K] [-digest]
//
// SPEC (whitespace separated, '#' comments, lengths in dbu, angles in degrees):
//   opts KEY VALUE ...   layer dt bend(sharp|arc|euler) radius euler_p min_straight tol
//                        taper_width taper_len min_wide_len pitch unit(dbu per um)
//   route MODE ax ay aang aw bx by bang bw [wp N x y ...] [widths N w ...]
//                        MODE: manhattan | direct | waypoints
//   bundle N             followed by N lines: ax ay aang aw bx by bang bw
// -digest prints an order-independent digest of the polygons (n, vertices, hsum) used for the
// before/after identical-output check of optimisations.
#include "pic_api.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static std::string strip(const std::string& l) {
    const auto p = l.find('#');
    return p == std::string::npos ? l : l.substr(0, p);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: db_picroute SPEC [-o OUT.oas] [-threads N] [-cells] [-bench] [-repeat K] [-digest]\n");
        return 2;
    }
    std::string spec = argv[1], out;
    int nth = 0, repeat = 1;
    bool cells = false, bench = false, digest = false;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-o" && i + 1 < argc) out = argv[++i];
        else if (a == "-threads" && i + 1 < argc) nth = std::atoi(argv[++i]);
        else if (a == "-repeat" && i + 1 < argc) repeat = std::atoi(argv[++i]);
        else if (a == "-cells") cells = true;
        else if (a == "-bench") bench = true;
        else if (a == "-digest") digest = true;
        else { std::fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
    }
    std::ifstream in(spec);
    if (!in) { std::fprintf(stderr, "cannot open %s\n", spec.c_str()); return 2; }
    std::stringstream all;
    std::string line;
    while (std::getline(in, line)) all << strip(line) << '\n';
    pic_route_opts o{};
    o.layer = 1; o.bend = PIC_BEND_ARC; o.radius = 5000; o.euler_p = 0.25; o.tol = 0.25; o.pitch = 0;
    double unit = 1000;
    struct R { pic_port a, b; int mode; std::vector<double> wx, wy, w; };
    std::vector<R> routes;
    std::vector<std::vector<pic_port>> ba, bb;
    std::vector<int> order;   // 0 route, 1 bundle (index into the arrays)
    std::vector<size_t> oidx;
    std::string tok;
    auto port = [&](pic_port& p) { all >> p.x >> p.y >> p.angle >> p.width; };
    while (all >> tok) {
        if (tok == "opts") {
            std::string rest;
            std::getline(all, rest);
            std::istringstream ss(rest);
            std::string k;
            while (ss >> k) {
                std::string v; ss >> v;
                if (k == "layer") o.layer = std::atoi(v.c_str());
                else if (k == "dt") o.datatype = std::atoi(v.c_str());
                else if (k == "bend") o.bend = v == "sharp" ? PIC_BEND_SHARP : v == "euler" ? PIC_BEND_EULER : PIC_BEND_ARC;
                else if (k == "radius") o.radius = std::atof(v.c_str());
                else if (k == "euler_p") o.euler_p = std::atof(v.c_str());
                else if (k == "min_straight") o.min_straight = std::atof(v.c_str());
                else if (k == "tol") o.tol = std::atof(v.c_str());
                else if (k == "taper_width") o.taper_width = std::atof(v.c_str());
                else if (k == "taper_len") o.taper_len = std::atof(v.c_str());
                else if (k == "min_wide_len") o.min_wide_len = std::atof(v.c_str());
                else if (k == "pitch") o.pitch = std::atof(v.c_str());
                else if (k == "unit") unit = std::atof(v.c_str());
                else { std::fprintf(stderr, "unknown opt %s\n", k.c_str()); return 2; }
            }
        } else if (tok == "route") {
            R r{};
            std::string m; all >> m;
            r.mode = m == "direct" ? PIC_ROUTE_DIRECT : m == "waypoints" ? PIC_ROUTE_WAYPOINTS : PIC_ROUTE_MANHATTAN;
            port(r.a); port(r.b);
            // optional wp / widths blocks
            for (;;) {
                const auto pos = all.tellg();
                std::string k;
                if (!(all >> k)) break;
                if (k == "wp") { int n; all >> n; r.wx.resize(n); r.wy.resize(n); for (int i = 0; i < n; ++i) all >> r.wx[i] >> r.wy[i]; }
                else if (k == "widths") { int n; all >> n; r.w.resize(n); for (int i = 0; i < n; ++i) all >> r.w[i]; }
                else { all.clear(); all.seekg(pos); break; }
            }
            order.push_back(0); oidx.push_back(routes.size()); routes.push_back(r);
        } else if (tok == "bundle") {
            int n; all >> n;
            std::vector<pic_port> a(n), b(n);
            for (int i = 0; i < n; ++i) { port(a[i]); port(b[i]); }
            order.push_back(1); oidx.push_back(ba.size()); ba.push_back(a); bb.push_back(b);
        } else { std::fprintf(stderr, "unknown statement %s\n", tok.c_str()); return 2; }
    }
    double best = 1e300;
    void* rt = nullptr;
    int64_t nerr = 0;
    for (int rep = 0; rep < repeat; ++rep) {
        if (rt) pic_router_free(rt);
        const auto t0 = std::chrono::steady_clock::now();
        rt = pic_router_new(&o);
        for (size_t k = 0; k < order.size(); ++k) {
            if (order[k] == 0) {
                const R& r = routes[oidx[k]];
                pic_route_add(rt, &r.a, &r.b, r.mode, (int64_t)r.wx.size(), r.wx.data(), r.wy.data(),
                              (int64_t)r.w.size(), r.w.data());
            } else {
                auto& a = ba[oidx[k]]; auto& b = bb[oidx[k]];
                if (pic_route_bundle(rt, (int64_t)a.size(), a.data(), b.data()) < 0) {
                    std::fprintf(stderr, "bundle error: %s\n", pic_router_error(rt)); return 1;
                }
            }
        }
        nerr = pic_router_run(rt, nth);
        const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        best = std::min(best, dt);
    }
    int64_t nv = 0;
    const int64_t np = pic_router_count(rt, &nv);
    std::printf("PICROUTE routes=%zu polygons=%lld vertices=%lld errors=%lld\n",
                routes.size() + [&] { size_t s = 0; for (auto& a : ba) s += a.size(); return s; }(),
                (long long)np, (long long)nv, (long long)nerr);
    if (nerr) std::printf("PICROUTE first error: %s\n", pic_router_error(rt));
    if (bench) std::printf("PICROUTE time_s=%.6f threads=%d (best of %d)\n", best, nth, repeat);
    if (digest) {
        std::vector<int64_t> rid(np), off(np + 1), x(nv), y(nv);
        pic_router_get(rt, rid.data(), off.data(), x.data(), y.data());
        uint64_t hs = 0, hx = 0;
        for (int64_t p = 0; p < np; ++p) {
            uint64_t h = 1469598103934665603ull ^ (uint64_t)rid[p];
            for (int64_t i = off[p]; i < off[p + 1]; ++i) {
                h = (h ^ (uint64_t)x[i]) * 1099511628211ull;
                h = (h ^ (uint64_t)y[i]) * 1099511628211ull;
            }
            h ^= h >> 31; h *= 0x9e3779b97f4a7c15ull; h ^= h >> 29;
            hs += h; hx ^= h;
        }
        std::printf("PICROUTE digest n=%lld v=%lld hsum=%016llx hxor=%016llx\n", (long long)np, (long long)nv,
                    (unsigned long long)hs, (unsigned long long)hx);
    }
    if (!out.empty()) {
        if (pic_router_write_oasis(rt, out.c_str(), unit, cells ? 1 : 0) != 0) {
            std::fprintf(stderr, "write failed: %s\n", pic_router_error(rt)); return 1;
        }
        std::printf("PICROUTE wrote %s\n", out.c_str());
    }
    pic_router_free(rt);
    return nerr ? 1 : 0;
}
