// test_stream_codecs.cpp -- the parts that let the engine work on masks far larger than the memory:
//   * ldb_stream_shapes gives the polygons of ldb_iterate_polygons_flat (as a set), on random files: one cell or
//     a hierarchy (eight orientations, slanted placements, arrays), rectangles, trapezoids, polygons, paths, circles,
//     repetitions, small and large CBLOCKs
//   * ldb_stream_batches with ldb_stream_exact(1) names the layers with slanted shapes, and the boxes of the other
//     layers are complete
//   * contour_encode / trap_encode: what is decoded is what was encoded, and damaged bytes are refused
// usage: test_stream_codecs [seed] [files]
#include "contour_codec.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <unistd.h>
extern "C" { int64_t trap_encode(int64_t n, const void* t, void* dst, int64_t cap); int trap_decode(const void* b, int64_t len, int64_t n, void* t); int trap_check(const void* b, int64_t n, const void* t); }
static std::mt19937_64 rng;
static int64_t R(int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); }
static long fails = 0, checks = 0; static uint64_t streamed = 0; static int now = 0;
static void check(bool ok, const char* what) { ++checks; if (!ok && ++fails <= 20) printf("FAIL %s case=%d\n", what, now); }
using ldbgeom::Pt; typedef std::pair<int, int> LD;

static std::vector<Pt> contour(int64_t cx, int64_t cy, double r, int n) {
    const double p = (double)R(0, 628) / 100, q = (double)R(0, 30) / 100; std::vector<Pt> v;
    for (int i = 0; i < n; ++i) { const double a = 2 * M_PI * i / n, s = r * (1 + q * std::cos(3 * a + p)); v.push_back({ cx + std::llround(s * std::cos(a)), cy + std::llround(s * std::sin(a)) }); }
    return v;
}
static void shape(oasis_writer::Writer& w, bool rep_ok) {
    const uint64_t l = (uint64_t)R(1, 5), d = (uint64_t)R(0, 1); const int64_t x = R(-90000, 90000), y = R(-90000, 90000);
    oasis_writer::Repetition r, *rp = nullptr;
    if (rep_ok && R(0, 3) == 0) { r = oasis_writer::Repetition::lattice(R(2, 5), R(900, 5000), R(-9, 9), R(1, 4), R(-9, 9), R(900, 5000)); rp = &r; }
    switch (l == 5 ? 0 : R(0, 6)) {                                                     // layer 5: rectangles only
    case 0: case 1: w.rectangle(l, d, x, y, R(1, 900), R(1, 900), rp); break;
    case 2: { const int64_t a = R(1, 400), h = R(1, 400); w.trapezoid_h(l, d, y, y + h, x, x + a + h, x + R(0, h), x + a + h - R(0, h), rp); break; }
    case 3: { auto v = contour(x, y, (double)R(20, 3000), (int)R(3, 300)); w.polygon(l, d, v.data(), v.size(), rp); break; }
    case 4: { std::vector<Pt> v{ { x, y }, { x + 900, y }, { x + 900, y + 300 }, { x + 200, y + 300 }, { x + 200, y + 700 }, { x, y + 700 } }; w.polygon(l, d, v.data(), v.size(), rp); break; }
    case 5: { std::vector<Pt> v{ { x, y } }; const bool man = R(0, 1); for (int i = 0, n = (int)R(1, 6); i < n; ++i) { Pt q = v.back(); if (!man || i % 2) q.y += R(1, 900); if (!man || !(i % 2)) q.x += R(1, 900); v.push_back(q); } w.path(l, d, v.data(), v.size(), R(0, 40), R(0, 30), R(0, 30), rp); break; }
    default: w.circle(l, d, x, y, R(1, 500), rp);
    }
}
static std::string write_file(int k) {
    const std::string name = "test_stream_codecs_" + std::to_string((long)getpid()) + "_" + std::to_string(k) + ".oas"; oasis_writer::Writer w; oasis_writer::Options o;
    o.cblock_bytes = k % 3 == 0 ? 0 : k % 3 == 1 ? 3000 : 200000; const bool hier = k % 2; const int n = (int)R(1, k % 5 == 0 ? 20000 : 900);
    w.open(name, o); w.add_top_cell("TOP");
    if (hier) for (int c = 0; c < 4; ++c) {
        w.begin_cell("C" + std::to_string(c)); for (int i = 0; i < n / 8 + 1; ++i) shape(w, true);
        if (c) { oasis_writer::Transform t; t.x = R(-9000, 9000); t.y = R(-9000, 9000); t.angle = 90.0 * (double)R(0, 3); t.mirror = R(0, 1) != 0; w.placement("C" + std::to_string(c - 1), t); }
        w.end_cell();
    }
    w.begin_cell("TOP"); for (int i = 0; i < n; ++i) shape(w, true);
    if (hier) for (int i = 0; i < 6; ++i) {
        oasis_writer::Transform t; t.x = R(-90000, 90000); t.y = R(-90000, 90000); t.angle = k % 4 == 3 && i == 0 ? 30.0 : 90.0 * (double)R(0, 3); t.mirror = R(0, 1) != 0;
        const auto r = oasis_writer::Repetition::lattice(R(2, 4), 300000, 0, R(1, 3), 0, 300000); w.placement("C" + std::to_string(R(0, 3)), t, R(0, 1) ? &r : nullptr);
    }
    w.end_cell(); check(w.close(), "write"); return name;
}
struct Sum { uint64_t n = 0, v = 0, s = 0; bool operator==(const Sum& o) const { return n == o.n && v == o.v && s == o.s; } };
template <class T> static void add(Sum& q, const T* x, const T* y, int n, int step) {
    uint64_t h = (uint64_t)n; for (int i = 0; i < n; ++i) { h = (h ^ (uint64_t)(int64_t)x[i * step]) * 0x9E3779B97F4A7C15ull; h ^= h >> 29; h = (h ^ (uint64_t)(int64_t)y[i * step]) * 0xBF58476D1CE4E5B9ull; h ^= h >> 31; }
    ++q.n; q.v += (uint64_t)n; q.s += h;
}
static bool slanted(const int64_t* x, const int64_t* y, int n) { for (int i = 0; i < n; ++i) { const int j = i + 1 < n ? i + 1 : 0; if (x[i] != x[j] && y[i] != y[j]) return true; } return false; }
struct Ref { std::map<LD, Sum> m; std::map<LD, bool> sl; };
struct Got { std::vector<Sum> s; };
static void stream_case(int k) {
    const std::string f = write_file(k); char e[1024] = ""; Ref ref; ldb_open_opts_t o{}; o.flags = LDB_OPEN_SHAPES;
    ldb_file_t* h = ldb_open_opts(f.c_str(), &o, e, sizeof e); check(h != nullptr, "open"); if (!h) return;
    ldb_iterate_polygons_flat(h, [](void* u, const char*, int l, int d, int, int n, const int64_t* x, const int64_t* y) { if (n < 3) return; Ref& r = *(Ref*)u; add(r.m[{ l, d }], x, y, n, 1); if (slanted(x, y, n)) r.sl[{ l, d }] = true; }, &ref);
    ldb_close(h);
    std::vector<int> l, d; for (int i = 1; i <= 5; ++i) for (int j = 0; j < 2; ++j) if (R(0, 9)) { l.push_back(i); d.push_back(j); }
    Got g; g.s.resize(l.size()); int64_t ns = 0;
    const int rc = ldb_stream_shapes(f.c_str(), nullptr, (int)l.size(), l.data(), d.data(), [](void* u, int q, int64_t np, const int32_t* n, int64_t, const int32_t* xy) {
        Got& G = *(Got*)u; if (q < 0) { for (auto& s : G.s) s = Sum(); return 0; }
        for (int64_t i = 0; i < np; ++i) { add(G.s[(size_t)q], xy, xy + 1, n[i], 2); xy += 2 * n[i]; } return 0; }, &g, &ns, e, sizeof e);
    check(rc == 0, "stream"); if (rc) printf("  rc=%d %s\n", rc, e);
    for (size_t i = 0; i < l.size(); ++i) { const LD ld{ l[i], d[i] }; const bool given = g.s[i].n > 0; streamed += g.s[i].n;
        check(given ? g.s[i] == ref.m[ld] : !ref.sl[ld], "streamed shapes"); }
    // the box stream that goes with it
    ldb_stream_exact(1); std::map<LD, Sum> b[2];
    auto cb = [](void* u, int L, int D, const int32_t* xy, int64_t n) { Sum& s = (*(std::map<LD, Sum>*)u)[{ L, D }]; for (int64_t i = 0; i < n; ++i) add(s, xy + 4 * i, xy + 4 * i + 1, 2, 2); return 0; };
    const int r1 = ldb_stream_batches(f.c_str(), cb, &b[0], e, sizeof e); std::map<LD, int> says; for (int i = 1; i <= 5; ++i) for (int j = 0; j < 2; ++j) says[{ i, j }] = ldb_stream_slanted(i, j);
    ldb_stream_exact(0); const int r2 = ldb_stream_batches(f.c_str(), cb, &b[1], e, sizeof e); check(r1 == r2, "box stream");
    for (auto& s : says) {
        if (r1 != 0) { check(s.second == -1, "no answer without a stream"); continue; }
        check(s.second == (int)ref.sl[s.first], "slanted layers"); if (!s.second) check(b[0][s.first] == b[1][s.first], "boxes of the other layers");
    }
    remove(f.c_str());
}
static void damage(std::vector<uint8_t> b, const std::function<bool(const std::vector<uint8_t>&)>& refused, const char* what) {
    for (int i = 0; i < 40; ++i) { auto c = b; const int kind = (int)R(0, 2);
        if (kind == 0) { c[(size_t)R(0, (int64_t)c.size() - 1)] ^= (uint8_t)(1u << R(0, 7)); }
        else if (kind == 1) { c.resize((size_t)R(0, (int64_t)c.size() - 1)); }
        else for (int j = 0; j < 9; ++j) c[(size_t)R(0, (int64_t)c.size() - 1)] = (uint8_t)R(0, 255);
        if (c == b) continue;
        check(refused(c), what); }
}
static void contour_case() {
    std::vector<int32_t> n, xy; const int np = (int)R(1, 60), kind = (int)R(0, 2);
    for (int i = 0; i < np; ++i) {
        std::vector<Pt> v; const int64_t lim = kind == 2 ? 1000000000 : 50000, cx = R(-lim, lim), cy = R(-lim, lim);
        if (kind == 0) v = contour(cx, cy, (double)R(5, 5000), (int)R(3, 600)); else for (int j = 0, m = (int)R(0, 40); j < m; ++j) v.push_back({ R(-lim, lim), R(-lim, lim) });
        n.push_back((int32_t)v.size()); for (auto& q : v) { xy.push_back((int32_t)q.x); xy.push_back((int32_t)q.y); }
    }
    const int64_t nv = (int64_t)xy.size() / 2; std::vector<uint8_t> b(64 + 24 * n.size() + 24 * (size_t)nv); xy.push_back(0);
    const int64_t nb = contour_encode(np, n.data(), xy.data(), b.data(), (int64_t)b.size()); check(nb > 0, "contour_encode"); if (nb <= 0) return;
    b.resize((size_t)nb); check(contour_encode(np, n.data(), xy.data(), b.data(), nb - 1) == -1, "contour_encode: room");
    auto back = [&](const std::vector<uint8_t>& c, std::vector<int32_t>& m, std::vector<int32_t>& q) { m.assign(n.size(), 0); q.assign(xy.size(), 0); return contour_decode(c.data(), (int64_t)c.size(), np, nv, m.data(), q.data()); };
    std::vector<int32_t> m, q; check(back(b, m, q) == 0 && m == n && q == xy, "contour round trip");
    damage(b, [&](const std::vector<uint8_t>& c) { return back(c, m, q) != 0; }, "damaged contours are refused");
}
struct Side { int32_t ax, k, dx, dy; }; struct Trap { int32_t y1, y2; Side l, r; };
static bool operator<(const Trap& a, const Trap& b) { return memcmp(&a, &b, sizeof a) < 0; }
static bool operator==(const Trap& a, const Trap& b) { return memcmp(&a, &b, sizeof a) == 0; }
// the side through p and q (p below q), from row y on
static Side side(Pt p, Pt q, int64_t y) { const int64_t g = std::gcd(std::llabs(q.x - p.x), q.y - p.y), dx = (q.x - p.x) / g, dy = (q.y - p.y) / g, s = (y - p.y) / dy; return { (int32_t)(p.x + s * dx), (int32_t)(y - p.y - s * dy), (int32_t)dx, (int32_t)dy }; }
static void trap_case() {
    std::vector<Trap> t; const int np = (int)R(1, 40);
    for (int i = 0; i < np; ++i) {                                       // a convex contour, cut at the rows of its vertices
        std::vector<Pt> v; const int64_t cx = i * 20000, cy = R(-9000, 9000); const int m = (int)R(3, 200); const double r = (double)R(30, 9000);
        for (int j = 0; j < m; ++j) { const double a = 2 * M_PI * j / m; v.push_back({ cx + std::llround(r * std::cos(a)), cy + std::llround(r * std::sin(a)) }); }
        std::vector<int64_t> ys; for (auto& p : v) ys.push_back(p.y); std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        for (size_t j = 0; j + 1 < ys.size(); ++j) { Trap q{ (int32_t)ys[j], (int32_t)ys[j + 1], {}, {} }; int sides = 0;
            for (int e = 0; e < m; ++e) { const Pt p = v[(size_t)e], o = v[(size_t)((e + 1) % m)]; if (std::min(p.y, o.y) > ys[j] || std::max(p.y, o.y) < ys[j + 1]) continue; ++sides; if (o.y > p.y) q.r = side(p, o, ys[j]); else q.l = side(o, p, ys[j]); }
            if (sides == 2) t.push_back(q); }
    }
    if (t.empty()) return;
    std::sort(t.begin(), t.end(), [](const Trap& a, const Trap& b) { return a.y1 != b.y1 ? a.y1 < b.y1 : a.l.ax < b.l.ax; });
    const int64_t n = (int64_t)t.size(); std::vector<uint8_t> b(1024 + 60 * t.size()); const int64_t nb = trap_encode(n, t.data(), b.data(), (int64_t)b.size());
    check(nb > 0, "trap_encode"); if (nb <= 0) return; b.resize((size_t)nb);
    check(trap_check(b.data(), n, t.data()) == 0, "trap_check of the set"); std::vector<Trap> u(t.size());
    auto sorted = [](std::vector<Trap> w) { std::sort(w.begin(), w.end()); return w; };
    check(trap_decode(b.data(), nb, n, u.data()) == 0 && sorted(u) == sorted(t), "trapezoid round trip");
    damage(b, [&](const std::vector<uint8_t>& c) { return trap_decode(c.data(), (int64_t)c.size(), n, u.data()) != 0 || (sorted(u) == sorted(t) && trap_check(c.data(), n, t.data()) != 0); }, "damaged trapezoids are refused");
}
int main(int argc, char** argv) {
    rng.seed(argc > 1 ? strtoull(argv[1], nullptr, 10) : 7); const int files = argc > 2 ? atoi(argv[2]) : 40;
    for (now = 0; now < files; ++now) stream_case(now);
    for (now = 0; now < 300; ++now) { contour_case(); trap_case(); }
    printf("test_stream_codecs: %ld checks, %llu polygons streamed, %ld failures\n", checks, (unsigned long long)streamed, fails);
    return fails != 0 || (files >= 40 && streamed < 100000);
}
