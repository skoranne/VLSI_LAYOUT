// pic_geom.cpp : all-angle photonic geometry queries on plain ring arrays (pic_api.h):
//   pic_xsect  cross-section of a region along a cut segment (nonzero rule, exact topology
//              under a symbolic perturbation of the cut line, so vertices and collinear edges on
//              the cut are handled consistently)
//   pic_check  KLayout-style edge-pair WIDTH / SPACE / SEPARATION checks (Euclidean metric,
//              pairs at >= 90 degrees ignored), on oriented loops (outer CCW, holes CW)
// Both are pure functions of their inputs (no state), thread-safe, C ABI for Julia / Fortran.
#include "pic_api.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <vector>

namespace {

struct Seg { double x1, y1, x2, y2; int64_t ring; int64_t idx; int64_t ring_n; };

// ---------------------------------------------------------------- cross-section
struct XEv { double t; int d; };

}  // namespace

extern "C" int64_t pic_xsect(int64_t nr, const int64_t* off, const int64_t* x, const int64_t* y,
                             double x0, double y0, double x1, double y1,
                             int64_t cap, double* s0, double* s1) {
    const double dx = x1 - x0, dy = y1 - y0;
    const double L = std::hypot(dx, dy);
    if (L <= 0 || nr <= 0) return 0;
    std::vector<XEv> ev;
    // side(v) = sign of cross(d, v - p0); 0 is treated as + (perturbation of the line)
    auto side = [&](double vx, double vy) { return (dx * (vy - y0) - dy * (vx - x0)) >= 0.0 ? 1 : -1; };
    for (int64_t r = 0; r < nr; ++r) {
        const int64_t a = off[r], b = off[r + 1], n = b - a;
        if (n < 3) continue;
        for (int64_t k = 0; k < n; ++k) {
            const double ax = (double)x[a + k], ay = (double)y[a + k];
            const double bx = (double)x[a + (k + 1) % n], by = (double)y[a + (k + 1) % n];
            const int sa = side(ax, ay), sb = side(bx, by);
            if (sa == sb) continue;
            // intersection parameter along the cut (in units of the cut length)
            const double ca = dx * (ay - y0) - dy * (ax - x0);
            const double cb = dx * (by - y0) - dy * (bx - x0);
            const double u = ca / (ca - cb);
            const double px = ax + u * (bx - ax), py = ay + u * (by - ay);
            const double t = ((px - x0) * dx + (py - y0) * dy) / (L * L);
            ev.push_back({t, sa > 0 ? +1 : -1});
        }
    }
    if (ev.empty()) return 0;
    std::sort(ev.begin(), ev.end(), [](const XEv& p, const XEv& q) { return p.t < q.t || (p.t == q.t && p.d > q.d); });
    std::vector<std::pair<double, double>> iv;
    int w = 0;
    double start = 0;
    for (const auto& e : ev) {
        const int w2 = w + e.d;
        if (w == 0 && w2 != 0) start = e.t;
        else if (w != 0 && w2 == 0) {
            double a = std::max(0.0, start), b = std::min(1.0, e.t);
            if (b > a) {
                if (!iv.empty() && iv.back().second >= a) iv.back().second = std::max(iv.back().second, b);
                else iv.push_back({a, b});
            }
        }
        w = w2;
    }
    const int64_t n = (int64_t)iv.size();
    for (int64_t k = 0; k < std::min(n, cap); ++k) { s0[k] = iv[(size_t)k].first * L; s1[k] = iv[(size_t)k].second * L; }
    return n;
}

namespace {

// ---------------------------------------------------------------- edge-pair checks
void load_edges(int64_t nr, const int64_t* off, const int64_t* x, const int64_t* y, int64_t ring0,
                std::vector<Seg>& E) {
    for (int64_t r = 0; r < nr; ++r) {
        const int64_t a = off[r], b = off[r + 1], n = b - a;
        if (n < 3) continue;
        for (int64_t k = 0; k < n; ++k) {
            const int64_t j = a + (k + 1) % n;
            if (x[a + k] == x[j] && y[a + k] == y[j]) continue;
            E.push_back({(double)x[a + k], (double)y[a + k], (double)x[j], (double)y[j], ring0 + r, k, n});
        }
    }
}

// clip segment (px1,py1)-(px2,py2) to the open half-plane side(s) > 0 of the line through e
// (want_left: left of e's direction).  Returns false when nothing is left.
bool clip_half(const Seg& e, bool want_left, double& px1, double& py1, double& px2, double& py2) {
    const double ex = e.x2 - e.x1, ey = e.y2 - e.y1;
    const double sgn = want_left ? 1.0 : -1.0;
    const double c1 = sgn * (ex * (py1 - e.y1) - ey * (px1 - e.x1));
    const double c2 = sgn * (ex * (py2 - e.y1) - ey * (px2 - e.x1));
    if (c1 <= 0 && c2 <= 0) return false;
    if (c1 < 0) { const double u = c1 / (c1 - c2); px1 += u * (px2 - px1); py1 += u * (py2 - py1); }
    else if (c2 < 0) { const double u = c2 / (c2 - c1); px2 += u * (px1 - px2); py2 += u * (py1 - py2); }
    return true;
}

double pt_seg(double px, double py, double ax, double ay, double bx, double by) {
    const double vx = bx - ax, vy = by - ay, l2 = vx * vx + vy * vy;
    double u = l2 > 0 ? ((px - ax) * vx + (py - ay) * vy) / l2 : 0.0;
    u = std::min(1.0, std::max(0.0, u));
    return std::hypot(px - (ax + u * vx), py - (ay + u * vy));
}

double seg_seg(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
    // proper crossing -> 0
    auto orient = [](double px, double py, double qx, double qy, double rx, double ry) {
        const double v = (qx - px) * (ry - py) - (qy - py) * (rx - px);
        return (v > 0) - (v < 0);
    };
    const int o1 = orient(ax, ay, bx, by, cx, cy), o2 = orient(ax, ay, bx, by, dx, dy);
    const int o3 = orient(cx, cy, dx, dy, ax, ay), o4 = orient(cx, cy, dx, dy, bx, by);
    if (o1 * o2 < 0 && o3 * o4 < 0) return 0.0;
    return std::min(std::min(pt_seg(ax, ay, cx, cy, dx, dy), pt_seg(bx, by, cx, cy, dx, dy)),
                    std::min(pt_seg(cx, cy, ax, ay, bx, by), pt_seg(dx, dy, ax, ay, bx, by)));
}

}  // namespace

extern "C" int64_t pic_check(int32_t kind,
                             int64_t nra, const int64_t* offa, const int64_t* xa, const int64_t* ya,
                             int64_t nrb, const int64_t* offb, const int64_t* xb, const int64_t* yb,
                             double limit, int64_t cap, double* pairs, double* dist, double* dmin) {
    if (dmin) *dmin = limit;
    if (limit <= 0) return 0;
    std::vector<Seg> A, B;
    load_edges(nra, offa, xa, ya, 0, A);
    const bool two = (kind == 2);
    if (two) load_edges(nrb, offb, xb, yb, nra, B);
    const bool interior = (kind == 0);
    // grid hash over the edges expanded by limit/2
    std::vector<Seg> E = A;
    const size_t nA = A.size();
    E.insert(E.end(), B.begin(), B.end());
    if (E.empty()) return 0;
    double tot = 0;
    for (const auto& e : E) tot += std::hypot(e.x2 - e.x1, e.y2 - e.y1);
    const double cell = std::max(limit, tot / (double)E.size());
    const double h = 0.5 * limit;
    struct Box { int64_t i0, j0, i1, j1; };
    std::vector<Box> bb(E.size());
    std::unordered_map<uint64_t, std::vector<uint32_t>> grid;
    grid.reserve(E.size() * 2);
    auto key = [](int64_t i, int64_t j) { return ((uint64_t)(uint32_t)(int32_t)i << 32) | (uint32_t)(int32_t)j; };
    for (size_t k = 0; k < E.size(); ++k) {
        const auto& e = E[k];
        Box b{(int64_t)std::floor((std::min(e.x1, e.x2) - h) / cell), (int64_t)std::floor((std::min(e.y1, e.y2) - h) / cell),
              (int64_t)std::floor((std::max(e.x1, e.x2) + h) / cell), (int64_t)std::floor((std::max(e.y1, e.y2) + h) / cell)};
        bb[k] = b;
        for (int64_t i = b.i0; i <= b.i1; ++i)
            for (int64_t j = b.j0; j <= b.j1; ++j) grid[key(i, j)].push_back((uint32_t)k);
    }
    int64_t nviol = 0;
    double best = limit;
    for (auto& kv : grid) {
        const auto& v = kv.second;
        const int64_t ci = (int64_t)(int32_t)(uint32_t)(kv.first >> 32), cj = (int64_t)(int32_t)(uint32_t)(kv.first & 0xffffffffu);
        for (size_t p = 0; p < v.size(); ++p) {
            for (size_t q = p + 1; q < v.size(); ++q) {
                uint32_t i = v[p], j = v[q];
                if (i > j) std::swap(i, j);
                const bool ia = i < nA, ja = j < nA;
                if (two) { if (ia == ja) continue; }
                // process the pair once: in the lowest common cell
                const int64_t mi = std::max(bb[i].i0, bb[j].i0), mj = std::max(bb[i].j0, bb[j].j0);
                if (mi != ci || mj != cj) continue;
                const Seg& e1 = E[i];
                const Seg& e2 = E[j];
                const double d1x = e1.x2 - e1.x1, d1y = e1.y2 - e1.y1, d2x = e2.x2 - e2.x1, d2y = e2.y2 - e2.y1;
                // edges at >= 90 degrees (measured against the facing direction) are ignored
                if (d1x * d2x + d1y * d2y >= 0) continue;
                // the same edge / adjacent edges of a ring sharing the vertex: only acute corners
                double a1 = e1.x1, b1 = e1.y1, a2 = e1.x2, b2 = e1.y2;
                double c1 = e2.x1, f1 = e2.y1, c2 = e2.x2, f2 = e2.y2;
                if (!clip_half(e1, interior, c1, f1, c2, f2)) continue;
                if (!clip_half(e2, interior, a1, b1, a2, b2)) continue;
                const double d = seg_seg(a1, b1, a2, b2, c1, f1, c2, f2);
                if (!(d < limit)) continue;
                if (nviol < cap) {
                    double* o = pairs + 8 * nviol;
                    o[0] = a1; o[1] = b1; o[2] = a2; o[3] = b2; o[4] = c1; o[5] = f1; o[6] = c2; o[7] = f2;
                    dist[nviol] = d;
                }
                ++nviol;
                best = std::min(best, d);
            }
        }
    }
    if (dmin) *dmin = best;
    return nviol;
}
