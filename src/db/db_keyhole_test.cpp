// File   : db_keyhole_test.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Self-test and benchmark of keyhole hole cutting (keyhole.hpp) on rectilinear and
//          curvilinear (flattened, any-angle) polygons with holes, islands and touching loops.
//
//   db_keyhole_test [--oas DIR] [--perf] [--seed N] [--only NAME]
//
// Per case: the generator's rings (outer CCW, hole CW, nesting depth known) are keyholed and
// checked independently (keyhole::validate: no proper crossings, collinear overlaps only
// between the two sides of a cut, exact area equality), rectilinear input must stay
// rectilinear, and every outer must come back as one ring. --oas DIR writes DIR/NAME.oas with
//   1/0   keyholed polygons (one per outer)
//   2/d   the input rings, datatype = nesting depth
// for kl_keyhole_check.py (KLayout: region(1/0) XOR (D0 - (D1 - (D2 - ...))) must be empty).
// Exit status: number of failing cases.
#include "keyhole.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <vector>

using keyhole::Pt;
using keyhole::Ring;

struct Case {
    std::string name;
    std::vector<Ring> rings;
    std::vector<int> depth;
    void add(Ring r, int d) {   // r given counter-clockwise; holes (odd depth) are reversed
        if (keyhole::area2(r) < 0) std::reverse(r.begin(), r.end());
        if (d % 2) std::reverse(r.begin(), r.end());
        rings.push_back(std::move(r));
        depth.push_back(d);
    }
};

static Ring rect(int64_t x0, int64_t y0, int64_t x1, int64_t y1) { return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}; }

static Ring circle(double cx, double cy, double r, int n, double ph = 0) {
    Ring o;
    for (int i = 0; i < n; ++i) {
        double t = ph + 2 * M_PI * i / n;
        Pt p{(int64_t)std::llround(cx + r * std::cos(t)), (int64_t)std::llround(cy + r * std::sin(t))};
        if (o.empty() || o.back() != p) o.push_back(p);
    }
    while (o.size() > 1 && o.front() == o.back()) o.pop_back();
    return o;
}

static Ring rotrect(double cx, double cy, double w, double h, double ang) {
    Ring o;
    double c = std::cos(ang), s = std::sin(ang);
    double xs[4] = {-w / 2, w / 2, w / 2, -w / 2}, ys[4] = {-h / 2, -h / 2, h / 2, h / 2};
    for (int i = 0; i < 4; ++i) o.push_back({(int64_t)std::llround(cx + c * xs[i] - s * ys[i]), (int64_t)std::llround(cy + s * xs[i] + c * ys[i])});
    return o;
}

static Ring star(double cx, double cy, double r0, double r1, int k, double ph) {
    Ring o;
    for (int i = 0; i < 2 * k; ++i) {
        double t = ph + M_PI * i / k, r = (i % 2) ? r0 : r1;
        o.push_back({(int64_t)std::llround(cx + r * std::cos(t)), (int64_t)std::llround(cy + r * std::sin(t))});
    }
    return o;
}

// ---------------------------------------------------------------- rectilinear cases
static Case mesh(const char* nm, int nx, int ny, int64_t pitch, int64_t hole, int island_every) {
    Case c; c.name = nm;
    c.add(rect(0, 0, nx * pitch + pitch, ny * pitch + pitch), 0);
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            int64_t x = pitch / 2 + i * pitch + (pitch - hole) / 2, y = pitch / 2 + j * pitch + (pitch - hole) / 2;
            c.add(rect(x, y, x + hole, y + hole), 1);
            if (island_every && (i * ny + j) % island_every == 0 && hole >= 12) {
                int64_t q = hole / 6;
                c.add(rect(x + q, y + q, x + hole - q, y + hole - q), 2);
                c.add(rect(x + 2 * q, y + 2 * q, x + hole - 2 * q, y + hole - 2 * q), 3);
            }
        }
    return c;
}

static Case rect_random(const char* nm, int n, uint32_t seed) {
    // random L / U / T / staircase holes in a jittered grid of cells, some touching at corners
    Case c; c.name = nm;
    std::mt19937 g(seed);
    int k = (int)std::ceil(std::sqrt((double)n));
    int64_t cell = 100;
    c.add(rect(-10, -10, k * cell + 10, k * cell + 10), 0);
    std::uniform_int_distribution<int> sh(0, 5), jit(0, 8);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            int64_t x = i * cell + jit(g), y = j * cell + jit(g);
            int s = sh(g);
            Ring r;
            if (s == 0) r = rect(x, y, x + 80, y + 80);
            else if (s == 1) r = {{x, y}, {x + 80, y}, {x + 80, y + 30}, {x + 30, y + 30}, {x + 30, y + 80}, {x, y + 80}};   // L
            else if (s == 2) r = {{x, y}, {x + 80, y}, {x + 80, y + 80}, {x + 60, y + 80}, {x + 60, y + 20}, {x + 20, y + 20}, {x + 20, y + 80}, {x, y + 80}};   // U
            else if (s == 3) r = {{x + 30, y}, {x + 50, y}, {x + 50, y + 60}, {x + 80, y + 60}, {x + 80, y + 80}, {x, y + 80}, {x, y + 60}, {x + 30, y + 60}};   // T
            else if (s == 4) r = {{x, y}, {x + 20, y}, {x + 20, y + 20}, {x + 40, y + 20}, {x + 40, y + 40}, {x + 60, y + 40}, {x + 60, y + 60}, {x + 80, y + 60}, {x + 80, y + 80}, {x, y + 80}};   // stairs
            else {   // C opening west: the westward ray enters the C's mouth
                r = {{x, y}, {x + 80, y}, {x + 80, y + 80}, {x, y + 80}, {x, y + 60}, {x + 60, y + 60}, {x + 60, y + 20}, {x, y + 20}};
            }
            c.add(r, 1);
        }
    return c;
}

static Case checker(const char* nm, int k) {
    // holes touching each other at corners (checkerboard) and the outer at single points
    Case c; c.name = nm;
    int64_t s = 10;
    c.add({{0, 0}, {(k + 2) * s, 0}, {(k + 2) * s, (k + 2) * s}, {0, (k + 2) * s}}, 0);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j)
            if ((i + j) % 2 == 0) c.add(rect(s + i * s, s + j * s, 2 * s + i * s, 2 * s + j * s), 1);
    return c;
}

static Case touching(const char* nm) {
    Case c; c.name = nm;
    c.add(rect(0, 0, 200, 100), 0);
    c.add({{0, 50}, {20, 40}, {20, 60}}, 1);                 // leftmost vertex on the outer's west edge
    c.add({{60, 0}, {80, 20}, {40, 20}}, 1);                 // vertex on the south edge
    c.add(rect(100, 40, 120, 60), 1);                        // two holes sharing a corner
    c.add(rect(120, 60, 140, 80), 1);
    c.add(rect(120, 20, 140, 40), 1);                        // shares (120,40) with the first
    c.add({{150, 50}, {170, 30}, {170, 70}}, 1);             // leftmost touches nothing
    c.add({{170, 50}, {190, 40}, {190, 60}}, 1);             // leftmost touches the previous hole's edge
    return c;
}

static Case collinear_rows(const char* nm, int n) {
    // one long row of holes at the same y (all cuts collinear) plus a row offset by a half
    Case c; c.name = nm;
    c.add(rect(0, 0, 20 * n + 20, 100), 0);
    for (int i = 0; i < n; ++i) {
        c.add(rect(10 + 20 * i, 20, 20 + 20 * i, 40), 1);
        c.add(rect(15 + 20 * i, 60, 25 + 20 * i, 80), 1);
    }
    return c;
}

// ---------------------------------------------------------------- curvilinear cases
static Case perforated(const char* nm, int n, uint32_t seed, double R, int seg) {
    Case c; c.name = nm;
    std::mt19937 g(seed);
    c.add(circle(0, 0, R, seg), 0);
    std::uniform_real_distribution<double> u(-R, R), ur(R / 200, R / 25);
    std::vector<std::array<double, 3>> placed;
    int tries = 0;
    while ((int)placed.size() < n && tries < 200 * n) {
        ++tries;
        double x = u(g), y = u(g), r = ur(g);
        if (std::hypot(x, y) + r > R - 6) continue;
        bool ok = true;
        for (auto& p : placed) if (std::hypot(x - p[0], y - p[1]) < r + p[2] + 6) { ok = false; break; }
        if (!ok) continue;
        placed.push_back({x, y, r});
        c.add(circle(x, y, r, std::min(512, std::max(12, (int)(r / 2))), u(g)), 1);
        if (r > R / 40) {   // island with its own hole: depth 2 and 3
            c.add(circle(x, y, r * 0.6, std::min(256, std::max(12, (int)(r / 3)))), 2);
            c.add(circle(x + r * 0.1, y, r * 0.3, 16), 3);
        }
    }
    return c;
}

static Case perforated_grid(const char* nm, int k, double pitch, double r) {
    // aligned circle holes: westward rays hit vertices of the neighbour exactly
    Case c; c.name = nm;
    c.add(rect(0, 0, (int64_t)(k * pitch + pitch), (int64_t)(k * pitch + pitch)), 0);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) c.add(circle(pitch * (i + 1), pitch * (j + 1), r, 24), 1);
    return c;
}

static Case anyangle(const char* nm, int n, uint32_t seed) {
    Case c; c.name = nm;
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> ua(0, M_PI);
    int k = (int)std::ceil(std::sqrt((double)n));
    double sc = std::max(1.0, k / 18.0);   // keep every hole >= ~55 dbu so rounding stays simple
    c.add(rotrect(0, 0, 4000 * sc, 3000 * sc, 0.3), 0);
    double c3 = std::cos(0.3), s3 = std::sin(0.3);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            double lx = sc * (-1600 + 3200.0 * (i + 0.5) / k), ly = sc * (-1100 + 2200.0 * (j + 0.5) / k);
            double x = c3 * lx - s3 * ly, y = s3 * lx + c3 * ly;
            double sz = sc * 1000.0 / k;
            if ((i + j) % 3 == 0) c.add(rotrect(x, y, sz, sz * 0.4, ua(g)), 1);
            else if ((i + j) % 3 == 1) c.add(star(x, y, sz * 0.15, sz * 0.4, 5 + (i % 4), ua(g)), 1);
            else c.add(circle(x, y, sz * 0.35, 7 + (j % 9), ua(g)), 1);
        }
    return c;
}

static Case multi(const char* nm) {
    // several outers; holes with islands with holes (depth 0..5), annuli
    Case c; c.name = nm;
    for (int b = 0; b < 3; ++b) {
        double cx = b * 3000;
        for (int d = 0; d < 6; ++d) c.add(circle(cx, 0, 1300 - 200 * d, 96 - 8 * d, 0.01 * d), d);
        c.add(circle(cx + 1200, 0, 60, 20), 1);
        c.add(circle(cx - 1200, 0, 60, 20), 1);
    }
    return c;
}

// ---------------------------------------------------------------- driver
static bool rectilinear(const std::vector<Ring>& rs) {
    for (auto& r : rs)
        for (size_t i = 0; i < r.size(); ++i) {
            const Pt& a = r[i];
            const Pt& b = r[(i + 1) % r.size()];
            if (a.x != b.x && a.y != b.y) return false;
        }
    return true;
}

int main(int argc, char** argv) {
    std::string oas, only;
    bool perf = false;
    uint32_t seed = 1;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--oas" && i + 1 < argc) oas = argv[++i];
        else if (a == "--perf") perf = true;
        else if (a == "--seed" && i + 1 < argc) seed = (uint32_t)std::atoi(argv[++i]);
        else if (a == "--only" && i + 1 < argc) only = argv[++i];
        else { std::fprintf(stderr, "usage: db_keyhole_test [--oas DIR] [--perf] [--seed N] [--only NAME]\n"); return 2; }
    }
    std::vector<std::function<Case()>> gens = {
        [] { return mesh("rect_mesh", 12, 9, 40, 20, 5); },
        [] { return touching("rect_touch"); },
        [] { return checker("rect_checker", 9); },
        [] { return collinear_rows("rect_rows", 60); },
        [&] { return rect_random("rect_shapes", 400, seed); },
        [&] { return perforated("curvi_perforated", 300, seed, 20000, 720); },
        [] { return perforated_grid("curvi_grid", 15, 100, 30); },
        [&] { return anyangle("anyangle_holes", 300, seed); },
        [] { return multi("curvi_nested"); },
    };
    if (perf) {
        gens.push_back([] { return mesh("perf_rect_mesh_100k", 316, 316, 40, 20, 0); });
        gens.push_back([&] { return perforated("perf_curvi_20k", 20000, seed, 2000000, 20000); });
        gens.push_back([&] { return anyangle("perf_anyangle_40k", 40000, seed); });
    }
    int fails = 0;
    for (auto& gen : gens) {
        Case c = gen();
        if (!only.empty() && c.name.find(only) == std::string::npos) continue;
        __int128 expect = 0;
        size_t nv = 0;
        for (auto& r : c.rings) { expect += keyhole::area2(r); nv += r.size(); }
        std::string inbad = keyhole::validate(c.rings, expect);
        if (!inbad.empty()) {
            std::printf("%-22s INVALID INPUT (%s): generator bug\n", c.name.c_str(), inbad.c_str());
            ++fails;
            continue;
        }
        std::vector<Ring> out;
        keyhole::Stats st;
        std::string err;
        auto t0 = std::chrono::steady_clock::now();
        bool ok = keyhole::cut(c.rings, out, &st, &err);
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::string why = ok ? keyhole::validate(out, expect) : err;
        if (why.empty() && out.size() != st.outers) why = "outer count";
        if (why.empty() && rectilinear(c.rings) && !rectilinear(out)) why = "rectilinear input gave a non-rectilinear cut";
        size_t nout = 0;
        for (auto& r : out) nout += r.size();
        std::printf("%-22s rings=%zu verts=%zu outers=%zu holes=%zu -> polys=%zu verts=%zu axis=%zu vertex=%zu touch=%zu "
                    "splits=%zu wedge_fb=%zu t=%.3fs %s%s\n",
                    c.name.c_str(), c.rings.size(), nv, st.outers, st.holes, out.size(), nout, st.axis_cuts, st.vertex_cuts,
                    st.touch_cuts, st.edge_splits, st.wedge_fallbacks, t, why.empty() ? "PASS" : "FAIL: ", why.c_str());
        if (!why.empty()) ++fails;
        if (!oas.empty()) {
            oasis_writer::Writer w;
            oasis_writer::Options wo;
            if (!w.open(oas + "/" + c.name + ".oas", wo)) { std::fprintf(stderr, "%s\n", w.error().c_str()); return 125; }
            w.begin_cell("TOP");
            std::vector<oasis_writer::Pt> pts;
            for (auto& r : out) {
                pts.clear();
                for (auto& p : r) pts.push_back({p.x, p.y});
                w.polygon(1, 0, pts.data(), pts.size());
            }
            for (size_t k = 0; k < c.rings.size(); ++k) {
                pts.clear();
                for (auto& p : c.rings[k]) pts.push_back({p.x, p.y});
                w.polygon(2, (uint64_t)c.depth[k], pts.data(), pts.size());
            }
            w.end_cell();
            if (!w.close()) { std::fprintf(stderr, "%s\n", w.error().c_str()); return 125; }
        }
    }
    std::printf("== keyhole: %d failing case(s) ==\n", fails);
    return fails;
}
