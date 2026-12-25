// File   : multigon.cpp
// Purpose: see multigon.hpp
#include "multigon.hpp"
#include "keyhole.hpp"
#include <cstdlib>

namespace multigon {
namespace {

using oasis_codec::Encoder;
using oasis_codec::ParseError;
using oasis_codec::Reader;
constexpr size_t kMaxHoles = 10000000;       // of one record, repetitions expanded
constexpr size_t kMaxVertices = 200000000;   // of one record as polygons
constexpr int64_t kMaxCoord = int64_t(1) << 40;   // within a record: doubles and keyhole.hpp stay exact

struct P2 { double x, y; };
P2 operator+(P2 a, P2 b) { return {a.x + b.x, a.y + b.y}; }
P2 operator-(P2 a, P2 b) { return {a.x - b.x, a.y - b.y}; }
P2 operator*(double f, P2 a) { return {f * a.x, f * a.y}; }
P2 mix(P2 a, P2 b, double t) { return {a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)}; }

Cubic make(P2 a, P2 b, P2 c, P2 d, bool line = false) { return {{a.x, b.x, c.x, d.x}, {a.y, b.y, c.y, d.y}, line}; }
P2 at(const Cubic& c, int i) { return {c.x[i], c.y[i]}; }

// Uniform cubic B-spline with clamped ends: the Beziers of its spans.
void clamped(const std::vector<P2>& cp, std::vector<Cubic>& out) {
    const int n = (int)cp.size();
    if (n == 3) {                            // too few for a cubic: a parabola
        out.push_back(make(cp[0], mix(cp[0], cp[1], 2.0 / 3), mix(cp[2], cp[1], 2.0 / 3), cp[2]));
        return;
    }
    auto knot = [n](int i) { return (double)std::min(std::max(i - 3, 0), n - 3); };
    for (int k = 3; k < n; ++k) {
        P2 b[4];
        for (int j = 0; j < 4; ++j) {        // blossom at 3 - j times the start of the span and j times its end
            P2 d[4] = {cp[(size_t)k - 3], cp[(size_t)k - 2], cp[(size_t)k - 1], cp[(size_t)k]};
            for (int r = 1; r <= 3; ++r) {
                const double t = r <= 3 - j ? knot(k) : knot(k + 1);
                for (int i = 3; i >= r; --i) {
                    const double lo = knot(k - 3 + i), hi = knot(k + i - r + 1);
                    d[i] = mix(d[i - 1], d[i], (t - lo) / (hi - lo));
                }
            }
            b[j] = d[3];
        }
        out.push_back(make(b[0], b[1], b[2], b[3]));
    }
}

void periodic(const std::vector<P2>& cp, std::vector<Cubic>& out) {
    const size_t n = cp.size();
    for (size_t i = 0; i < n; ++i) {
        const P2 a = cp[(i + n - 1) % n], b = cp[i], c = cp[(i + 1) % n], d = cp[(i + 2) % n];
        out.push_back(make((1.0 / 6) * (a + 4 * b + c), (1.0 / 3) * (2 * b + c), (1.0 / 3) * (b + 2 * c), (1.0 / 6) * (b + 4 * c + d)));
    }
}

P2 unit(P2 v) {
    const double l = std::hypot(v.x, v.y);
    if (!(l > 0)) throw ParseError{"MULTIGON: an implicit Bezier curve without a tangent"};
    return (1.0 / l) * v;
}

int64_t num(double v) { return (int64_t)std::floor(v + 0.5); }

// Points a sole section leaves out of its count (it closes by itself).
bool count_ok(int type, size_t n, bool sole) {
    switch (type) {
    case LINES: return n >= 2;
    case BEZIER: return n > 0 && n % 3 == (sole ? 2u : 0u);
    case BEZIER_IMPLICIT: return n >= 2;
    case BSPLINE: return n >= 2;             // and the start point
    default: return n >= 2;
    }
}

std::string check_perimeter(const Perimeter& p, bool exterior) {
    const bool sole = p.sections.size() == 1;
    if (p.sections.empty()) return "perimeter without a section";
    if (exterior && (p.dx || p.dy || p.rep.count() != 1)) return "exterior perimeter with an offset or a repetition";
    auto far = [](int64_t v) { return v > kMaxCoord || v < -kMaxCoord; };
    if (far(p.dx) || far(p.dy)) return "coordinate beyond 2^40";
    if (p.rep.regular) {
        const __int128 c = p.rep.cols - 1, r = p.rep.rows - 1;
        for (__int128 v : {c * p.rep.dx, c * p.rep.dy, r * p.rep.rdx, r * p.rep.rdy}) if (v > kMaxCoord || v < -kMaxCoord) return "coordinate beyond 2^40";
    } else for (auto& q : p.rep.offs) if (far(q.x) || far(q.y)) return "coordinate beyond 2^40";
    int64_t x = 0, y = 0;
    for (auto& s : p.sections) {
        if (s.type < 0 || s.type > 4) return "section type " + std::to_string(s.type);
        if (s.type == BSPLINE_PERIODIC && !sole) return "periodic B-spline beside other sections";
        if (s.type == BEZIER_IMPLICIT && !(s.ratio > 0 && std::isfinite(s.ratio))) return "ratio of an implicit Bezier curve is not positive";
        if (!count_ok(s.type, s.pts.size(), sole))
            return "section type " + std::to_string(s.type) + " with " + std::to_string(s.pts.size()) + " points";
        for (auto& q : s.pts) if (far(q.x) || far(q.y)) return "coordinate beyond 2^40";
        x += s.pts.back().x; y += s.pts.back().y;
        if (far(x) || far(y)) return "coordinate beyond 2^40";
    }
    if (!sole && (x || y)) return "perimeter is not closed";
    return "";
}

}  // namespace

std::string check(const Shape& g) {
    if (g.perimeters.empty()) return "no perimeter";
    size_t holes = 0;
    for (size_t i = 0; i < g.perimeters.size(); ++i) {
        const std::string e = check_perimeter(g.perimeters[i], i == 0);
        if (!e.empty()) return e;
        for (auto& s : g.perimeters[i].sections)
            if (s.type == BEZIER_IMPLICIT) {     // its tangents exist
                std::vector<Cubic> c;
                try { cubics(g.perimeters[i], c); } catch (const ParseError& x) { return x.msg; }
                break;
            }
        const uint64_t n = g.perimeters[i].rep.count();
        if (n > kMaxHoles - holes) return "too many holes";
        holes += (size_t)n;
    }
    return "";
}

void read(Reader& s, Modal& m, Shape& g) {
    g.perimeters.clear();
    for (bool more = true; more;) {
        const uint8_t info = s.u8();
        const bool first = g.perimeters.empty();
        if (info & 0x0f) s.fail("MULTIGON perimeter-info-byte with reserved bits");
        if (first && (info & 0x70)) s.fail("MULTIGON: exterior perimeter with an offset or a repetition");
        more = (info & 0x80) != 0;
        g.perimeters.emplace_back();
        Perimeter& p = g.perimeters.back();
        for (bool next = true; next;) {
            const uint8_t si = s.u8();
            if (si & 0x07) s.fail("MULTIGON section-info-byte with reserved bits");
            next = (si & 0x80) != 0;
            p.sections.emplace_back();
            Section& c = p.sections.back();
            c.type = (si >> 4) & 7;
            if (c.type > 4) s.fail("MULTIGON section type " + std::to_string(c.type));
            if (si & 0x08) {
                if (c.type != BEZIER_IMPLICIT) s.fail("MULTIGON: ratio for section type " + std::to_string(c.type));
                m.ratio = s.real(); m.ratio_k = true;
            }
            if (c.type == BEZIER_IMPLICIT) {
                if (!m.ratio_k) s.fail("MULTIGON: modal ratio is undefined");
                c.ratio = m.ratio;
            }
            // the implied last vertex of a Manhattan list belongs to a polygon, not to control points
            oasis_codec::read_point_list(s, c.type == LINES && !next && p.sections.size() == 1, c.pts);
        }
        if (!first) {
            if (info & 0x40) { m.dx = s.sint(); m.dx_k = true; } else if (!m.dx_k) s.fail("MULTIGON: modal x-offset is undefined");
            if (info & 0x20) { m.dy = s.sint(); m.dy_k = true; } else if (!m.dy_k) s.fail("MULTIGON: modal y-offset is undefined");
            p.dx = m.dx; p.dy = m.dy;
            if (info & 0x10) {
                if (s.off < s.n && s.p[s.off] == 0) s.fail("MULTIGON: perimeter repetition of type 0");
                oasis_codec::read_repetition(s, p.rep);
            }
        }
    }
    const std::string e = check(g);
    if (!e.empty()) s.fail("MULTIGON: " + e);
}

void write(Encoder& e, Modal& m, const Shape& g) {
    for (size_t i = 0; i < g.perimeters.size(); ++i) {
        const Perimeter& p = g.perimeters[i];
        const bool X = i > 0 && !(m.dx_k && m.dx == p.dx), Y = i > 0 && !(m.dy_k && m.dy == p.dy), R = p.rep.count() > 1;
        e.u8((uint8_t)((i + 1 < g.perimeters.size() ? 0x80 : 0) | (X ? 0x40 : 0) | (Y ? 0x20 : 0) | (R ? 0x10 : 0)));
        for (size_t k = 0; k < p.sections.size(); ++k) {
            const Section& s = p.sections[k];
            const bool ratio = s.type == BEZIER_IMPLICIT && !(m.ratio_k && m.ratio == s.ratio);
            e.u8((uint8_t)((k + 1 < p.sections.size() ? 0x80 : 0) | (s.type << 4) | (ratio ? 0x08 : 0)));
            if (ratio) { e.real(s.ratio); m.ratio = s.ratio; m.ratio_k = true; }
            e.uint_(4); e.uint_(s.pts.size());                      // any-angle list
            Pt o{0, 0};
            for (auto& q : s.pts) { e.gdelta(q.x - o.x, q.y - o.y); o = q; }
        }
        if (X) { e.sint(p.dx); m.dx = p.dx; m.dx_k = true; }
        if (Y) { e.sint(p.dy); m.dy = p.dy; m.dy_k = true; }
        if (!R) continue;
        const auto& r = p.rep;
        if (r.regular && (r.cols == 1 || r.rows == 1)) {
            const bool c = r.rows == 1;
            e.uint_(9); e.uint_((uint64_t)(c ? r.cols : r.rows) - 2); e.gdelta(c ? r.dx : r.rdx, c ? r.dy : r.rdy);
        } else if (r.regular) {
            e.uint_(8); e.uint_((uint64_t)r.cols - 2); e.uint_((uint64_t)r.rows - 2);
            e.gdelta(r.dx, r.dy); e.gdelta(r.rdx, r.rdy);
        } else {
            e.uint_(10); e.uint_(r.offs.size() - 2);
            for (size_t k = 1; k < r.offs.size(); ++k) e.gdelta(r.offs[k].x - r.offs[k - 1].x, r.offs[k].y - r.offs[k - 1].y);
        }
    }
}

void cubics(const Perimeter& p, std::vector<Cubic>& out) {
    out.clear();
    const size_t ns = p.sections.size();
    const bool sole = ns == 1;
    std::vector<std::vector<P2>> pt(ns);     // each with its start
    P2 o{0, 0};
    for (size_t i = 0; i < ns; ++i) {
        pt[i].push_back(o);
        for (auto& q : p.sections[i].pts) pt[i].push_back({o.x + (double)q.x, o.y + (double)q.y});
        if (sole && p.sections[i].type != BSPLINE_PERIODIC) pt[i].push_back(o);
        o = pt[i].back();
    }
    // direction in which section i leaves its start (end = false) or reaches its end
    auto tangent = [&](size_t i, bool end) {
        const auto& v = pt[i];
        return end ? v[v.size() - 1] - v[v.size() - 2] : v[1] - v[0];
    };
    for (size_t i = 0; i < ns; ++i) {
        const Section& s = p.sections[i];
        const auto& v = pt[i];
        switch (s.type) {
        case LINES:
            for (size_t k = 0; k + 1 < v.size(); ++k) out.push_back(make(v[k], v[k], v[k + 1], v[k + 1], true));
            break;
        case BEZIER:
            for (size_t k = 0; k + 3 < v.size(); k += 3) out.push_back(make(v[k], v[k + 1], v[k + 2], v[k + 3]));
            break;
        case BEZIER_IMPLICIT: {
            const size_t n = v.size(), before = (i + ns - 1) % ns, after = (i + 1) % ns;
            std::vector<P2> t(n);
            for (size_t k = 1; k < n; ++k) {
                const P2 a = v[k] - v[k - 1], b = k + 1 < n ? v[k + 1] - v[k] : a;
                if ((a.x == 0 && a.y == 0) || (a.x * b.y == a.y * b.x && a.x * b.x + a.y * b.y < 0))
                    throw ParseError{"MULTIGON: an implicit Bezier curve with equal points or that turns back"};
            }
            for (size_t k = 1; k + 1 < n; ++k) t[k] = unit(v[k + 1] - v[k - 1]);
            if (sole) t[0] = t[n - 1] = unit(v[1] - v[n - 2]);
            else {
                const auto &a = pt[before], &b = pt[after];
                t[0] = p.sections[before].type == BEZIER_IMPLICIT ? unit(v[1] - a[a.size() - 2]) : unit(tangent(before, true));
                t[n - 1] = p.sections[after].type == BEZIER_IMPLICIT ? unit(b[1] - v[n - 2]) : unit(tangent(after, false));
            }
            for (size_t k = 0; k + 1 < n; ++k) {
                const double d = s.ratio * std::hypot(v[k + 1].x - v[k].x, v[k + 1].y - v[k].y);
                const P2 a = v[k] + d * t[k], b = v[k + 1] - d * t[k + 1];
                out.push_back(make(v[k], {(double)num(a.x), (double)num(a.y)}, {(double)num(b.x), (double)num(b.y)}, v[k + 1]));
            }
        } break;
        case BSPLINE: clamped(v, out); break;
        default: periodic(v, out);
        }
    }
}

Box bounds(const std::vector<Cubic>& cs) {
    Box b{1e300, 1e300, -1e300, -1e300};
    auto axis = [](const double* p, double& lo, double& hi) {
        auto add = [&](double v) { lo = std::min(lo, v); hi = std::max(hi, v); };
        add(p[0]); add(p[3]);
        if (std::min(p[1], p[2]) >= lo && std::max(p[1], p[2]) <= hi) return;
        const double a = p[3] - 3 * p[2] + 3 * p[1] - p[0], h = p[2] - 2 * p[1] + p[0], c = p[1] - p[0];   // a t^2 + 2 h t + c
        auto root = [&](double t) {
            if (t > 0 && t < 1) { const double u = 1 - t; add(u * u * u * p[0] + 3 * u * u * t * p[1] + 3 * u * t * t * p[2] + t * t * t * p[3]); }
        };
        const double q = h * h - a * c;
        if (q < 0) return;
        const double r = -(h + (h >= 0 ? std::sqrt(q) : -std::sqrt(q)));
        if (a != 0) root(r / a);
        if (r != 0) root(c / r);
    };
    for (auto& c : cs) { axis(c.x, b.x1, b.x2); axis(c.y, b.y1, b.y2); }
    return b;
}

void flatten(const std::vector<Cubic>& cs, double tol, std::vector<double>& x, std::vector<double>& y) {
    x.clear(); y.clear();
    for (auto& c : cs) {
        x.push_back(c.x[0]); y.push_back(c.y[0]);
        if (c.line) continue;
        // sagitta <= step^2 / 8 max |C''|, and C'' runs from 6 d0 to 6 d1
        const double d0 = std::hypot(c.x[0] - 2 * c.x[1] + c.x[2], c.y[0] - 2 * c.y[1] + c.y[2]);
        const double d1 = std::hypot(c.x[1] - 2 * c.x[2] + c.x[3], c.y[1] - 2 * c.y[2] + c.y[3]);
        const int n = (int)std::min(1.0e6, std::max(1.0, std::ceil(std::sqrt(0.75 * std::max(d0, d1) / tol))));
        for (int k = 1; k < n; ++k) {
            const double t = (double)k / n, u = 1 - t, b0 = u * u * u, b1 = 3 * u * u * t, b2 = 3 * u * t * t, b3 = t * t * t;
            x.push_back(b0 * c.x[0] + b1 * c.x[1] + b2 * c.x[2] + b3 * c.x[3]);
            y.push_back(b0 * c.y[0] + b1 * c.y[1] + b2 * c.y[2] + b3 * c.y[3]);
        }
    }
}

double area2(const std::vector<Cubic>& cs) {
    // 2 * integral of x dy - y dx over one Bezier: cross products of its control points
    static const double w[6] = {0.6, 0.3, 0.1, 0.3, 0.3, 0.6};
    static const int I[6] = {0, 0, 0, 1, 1, 2}, J[6] = {1, 2, 3, 2, 3, 3};
    double a = 0;
    for (auto& c : cs) {
        if (c.line) { a += c.x[0] * c.y[3] - c.x[3] * c.y[0]; continue; }
        for (int k = 0; k < 6; ++k) a += w[k] * (c.x[I[k]] * c.y[J[k]] - c.x[J[k]] * c.y[I[k]]);
    }
    return a;
}

double tolerance() {
    static const double t = [] {
        const char* e = std::getenv("LDB_CURVE_TOL");
        const double v = e ? std::atof(e) : 0;
        return v > 0 ? std::max(v, 1e-3) : 0.5;
    }();
    return t;
}

std::string polygons(const Shape& g, double tol, std::vector<std::vector<Pt>>& out) {
    std::vector<keyhole::Ring> rings, cut;
    std::vector<Cubic> c;
    std::vector<double> x, y;
    out.clear();
    size_t total = 0;
    for (size_t i = 0; i < g.perimeters.size(); ++i) {
        const Perimeter& p = g.perimeters[i];
        cubics(p, c);
        flatten(c, tol, x, y);
        keyhole::Ring r;
        for (size_t k = 0; k < x.size(); ++k) {
            const keyhole::Pt q{num(x[k]), num(y[k])};
            if (r.empty() || r.back() != q) r.push_back(q);
        }
        while (r.size() > 1 && r.back() == r.front()) r.pop_back();
        const __int128 a = keyhole::area2(r);
        if (r.size() < 3 || a == 0) { if (i == 0) return ""; continue; }      // thinner than the grid
        if ((a > 0) != (i == 0)) std::reverse(r.begin(), r.end());
        total += r.size() * (size_t)p.rep.count();
        if (total > kMaxVertices) return "MULTIGON with too many vertices";
        p.rep.for_each([&](int64_t ox, int64_t oy) {
            rings.push_back(r);
            for (auto& q : rings.back()) { q.x += p.dx + ox; q.y += p.dy + oy; }
        });
    }
    if (rings.size() == 1) cut.swap(rings);
    else {
        std::string err;
        if (!keyhole::cut(rings, cut, nullptr, &err)) return "MULTIGON holes: " + err;
    }
    for (auto& r : cut) {
        out.emplace_back();
        for (auto& q : r) out.back().push_back({q.x, q.y});
    }
    return "";
}

Perimeter from_cubics(const std::vector<Cubic>& c, double eps) {
    Perimeter p;
    const size_t n = c.size();
    // Bezier points b1 = (2 d0 + d1) / 3 and b2 = (d0 + 2 d1) / 3 of a uniform B-spline give its control points d
    bool uniform = n >= 3;
    for (size_t i = 0; uniform && i < n; ++i) {
        const Cubic &a = c[i], &b = c[(i + 1) % n], &z = c[(i + 2) % n];
        const P2 d1 = 2 * at(a, 2) - at(a, 1), e = d1 - (2 * at(b, 1) - at(b, 2));
        const P2 d0 = 2 * at(a, 1) - at(a, 2), d2 = 2 * at(z, 1) - at(z, 2);
        const P2 j = at(a, 3) - (1.0 / 6) * (d0 + 4 * d1 + d2);
        uniform = !a.line && std::max(std::hypot(e.x, e.y), std::hypot(j.x, j.y)) <= eps;
    }
    if (uniform) {
        Section s;
        s.type = BSPLINE_PERIODIC;
        for (size_t i = 0; i < n; ++i) {
            const P2 d = 2 * at(c[i], 1) - at(c[i], 2);
            const Pt q{num(d.x), num(d.y)};
            if (i == 0) { p.dx = q.x; p.dy = q.y; } else s.pts.push_back({q.x - p.dx, q.y - p.dy});
        }
        p.sections.push_back(std::move(s));
        return p;
    }
    // Runs of lines and of curves.  A single line becomes a Bezier: a section of lines has two points or more.
    struct Q { Pt p[4]; bool line; };
    std::vector<Q> v;
    for (auto& a : c) {
        Q q; q.line = a.line;
        for (int k = 0; k < 4; ++k) q.p[k] = {num(a.x[k]), num(a.y[k])};
        const bool still = q.p[0].x == q.p[3].x && q.p[0].y == q.p[3].y;
        if (still && (a.line || (std::hypot(a.x[1] - a.x[0], a.y[1] - a.y[0]) < 1 && std::hypot(a.x[2] - a.x[0], a.y[2] - a.y[0]) < 1))) continue;
        v.push_back(q);
    }
    if (v.size() < 2) return p;
    size_t start = 0;                        // where the kind changes, so that no run is cut in two
    for (size_t i = 1; i < v.size(); ++i) if (v[i].line != v[i - 1].line) { start = i; break; }
    std::rotate(v.begin(), v.begin() + (long)start, v.end());
    std::vector<char> line;
    for (auto& q : v) line.push_back(q.line);
    for (size_t i = 0, e; i < v.size(); i = e) {
        for (e = i; e < v.size() && line[e] == line[i]; ++e) {}
        if (line[i] && e - i == 1) { v[i].line = false; v[i].p[1] = v[i].p[0]; v[i].p[2] = v[i].p[3]; }
    }
    p.dx = v[0].p[0].x; p.dy = v[0].p[0].y;
    for (size_t i = 0, e; i < v.size(); i = e) {
        Section s;
        s.type = v[i].line ? LINES : BEZIER;
        const Pt o = v[i].p[0];
        for (e = i; e < v.size() && v[e].line == v[i].line; ++e)
            for (int k = v[i].line ? 3 : 1; k < 4; ++k) s.pts.push_back({v[e].p[k].x - o.x, v[e].p[k].y - o.y});
        p.sections.push_back(std::move(s));
    }
    if (p.sections.size() == 1) p.sections[0].pts.pop_back();   // it closes by itself
    return p;
}

}  // namespace multigon
