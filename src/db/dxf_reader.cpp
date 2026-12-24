// File   : dxf_reader.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Rudimentary ASCII DXF reader; see dxf_reader.hpp for scope and the region rule.
#include "dxf_reader.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <regex>
#include <set>
#include <sstream>
#include <unordered_map>

namespace dxf {
namespace {

constexpr double PI = 3.14159265358979323846;
using GV = std::vector<std::pair<int, std::string>>;

struct Ent {
    std::string type;
    GV g;
    std::vector<Ent> sub;          // POLYLINE vertices
};
struct Block { Vec base; std::vector<Ent> ents; };

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' || s[a] == '\n')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r' || s[b - 1] == '\n')) --b;
    return s.substr(a, b - a);
}
double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
int inum(const std::string& s) { return (int)std::strtol(s.c_str(), nullptr, 10); }

// first value of a group code in an entity (or default)
double gd(const GV& g, int code, double def) {
    for (auto& p : g) if (p.first == code) return num(p.second);
    return def;
}
std::string gs(const GV& g, int code, const std::string& def) {
    for (auto& p : g) if (p.first == code) return p.second;
    return def;
}

double unit_from_insunits(int u) {
    switch (u) {
        case 1: return 25400.0;            // inch
        case 2: return 304800.0;           // foot
        case 4: return 1000.0;             // mm
        case 5: return 10000.0;            // cm
        case 6: return 1e6;                // m
        case 8: return 0.0254;             // microinch
        case 9: return 25.4;               // mil
        case 11: return 1e-4;              // angstrom
        case 12: return 1e-3;              // nm
        case 13: return 1.0;               // micron
        case 14: return 1e5;               // dm
        default: return 0.0;               // unitless / unsupported
    }
}

Affine rot_deg(double deg) {
    double r = deg * PI / 180.0, c = std::cos(r), s = std::sin(r);
    Affine A; A.a = c; A.b = -s; A.c = s; A.d = c; return A;
}
Affine translate(double x, double y) { Affine A; A.tx = x; A.ty = y; return A; }
Affine scale(double sx, double sy) { Affine A; A.a = sx; A.d = sy; return A; }

}  // namespace

Vec Nurbs::eval(double t) const {
    // de Boor in homogeneous coordinates
    const int p = degree, n = (int)cp.size();
    t = std::min(std::max(t, tmin()), tmax());
    // the last span that starts at or before t; a curve can have very many
    const int k = std::max(p, (int)(std::upper_bound(knots.begin() + p + 1, knots.begin() + n, t) - knots.begin()) - 1);
    double small[3 * 8];
    std::vector<double> large;
    if (p >= 8) large.resize(3 * ((size_t)p + 1));
    double *X = p < 8 ? small : large.data(), *Y = X + p + 1, *W = Y + p + 1;
    for (int j = 0; j <= p; ++j) {
        int i = k - p + j;
        double wi = w.empty() ? 1.0 : w[i];
        X[j] = cp[i].x * wi; Y[j] = cp[i].y * wi; W[j] = wi;
    }
    for (int r = 1; r <= p; ++r)
        for (int j = p; j >= r; --j) {
            int i = k - p + j;
            double den = knots[i + p - r + 1] - knots[i];
            double a = den > 0 ? (t - knots[i]) / den : 0.0;
            X[j] = (1 - a) * X[j - 1] + a * X[j];
            Y[j] = (1 - a) * Y[j - 1] + a * Y[j];
            W[j] = (1 - a) * W[j - 1] + a * W[j];
        }
    return {X[p] / W[p], Y[p] / W[p]};
}

namespace {

struct Builder {
    const Options& o;
    Drawing& D;
    std::map<std::string, Block> blocks;
    struct Chain { std::string layer; std::vector<Piece> p; };
    std::vector<Chain> open;
    struct Wide { std::string layer; std::vector<Piece> p; double width; bool closed; };
    std::vector<Wide> wide;

    Builder(const Options& o_, Drawing& D_) : o(o_), D(D_) {}

    void warn(const std::string& s) {
        if (D.st.warnings.size() < 200) D.st.warnings.push_back(s);
    }

    static Piece line(Vec a, Vec b) { Piece p; p.kind = Piece::LINE; p.p0 = a; p.p1 = b; return p; }
    static Piece conic(Vec c, Vec u, Vec v, double t0, double t1) {
        Piece p; p.kind = Piece::CONIC; p.c = c; p.u = u; p.v = v; p.t0 = t0; p.t1 = t1;
        p.p0 = {c.x + u.x * std::cos(t0) + v.x * std::sin(t0), c.y + u.y * std::cos(t0) + v.y * std::sin(t0)};
        p.p1 = {c.x + u.x * std::cos(t1) + v.x * std::sin(t1), c.y + u.y * std::cos(t1) + v.y * std::sin(t1)};
        return p;
    }
    // arc from a to b with DXF bulge (tan of a quarter of the included angle, + = CCW)
    static Piece bulge_arc(Vec a, Vec b, double bulge) {
        double th = 4.0 * std::atan(bulge);
        double dx = b.x - a.x, dy = b.y - a.y, d = std::hypot(dx, dy);
        double h = (d / 2) / std::tan(th / 2);
        Vec m{(a.x + b.x) / 2, (a.y + b.y) / 2};
        Vec c{m.x - dy / d * h, m.y + dx / d * h};
        double R = std::hypot(a.x - c.x, a.y - c.y);
        double a0 = std::atan2(a.y - c.y, a.x - c.x);
        Piece p = conic(c, {R, 0}, {0, R}, a0, a0 + th);
        p.p0 = a; p.p1 = b;
        return p;
    }

    Piece xform(const Piece& q, const Affine& M) {
        Piece p = q;
        p.p0 = M.apply(q.p0); p.p1 = M.apply(q.p1);
        if (q.kind == Piece::CONIC) { p.c = M.apply(q.c); p.u = M.lin(q.u); p.v = M.lin(q.v); }
        if (q.kind == Piece::SPLINE) {
            Nurbs n = D.splines[(size_t)q.spline];
            for (auto& c : n.cp) c = M.apply(c);
            D.splines.push_back(n);
            p.spline = (int)D.splines.size() - 1;
        }
        return p;
    }

    void emit(const std::string& layer, std::vector<Piece> ps, bool closed, const Affine& M) {
        if (ps.empty()) return;
        for (auto& p : ps) p = xform(p, M);
        if (closed) {
            Loop L; L.layer = layer; L.pieces = std::move(ps);
            D.loops.push_back(std::move(L));
        } else {
            open.push_back({layer, std::move(ps)});
        }
    }

    // polyline vertices with bulges -> pieces
    std::vector<Piece> poly_pieces(const std::vector<Vec>& v, const std::vector<double>& b, bool closed) {
        std::vector<Piece> ps;
        size_t n = v.size();
        size_t m = closed ? n : (n ? n - 1 : 0);
        for (size_t i = 0; i < m; ++i) {
            Vec a = v[i], c = v[(i + 1) % n];
            if (a.x == c.x && a.y == c.y) continue;
            if (std::fabs(b[i]) > 1e-12) ps.push_back(bulge_arc(a, c, b[i]));
            else ps.push_back(line(a, c));
        }
        return ps;
    }

    int add_spline(int deg, std::vector<double> knots, std::vector<Vec> cp, std::vector<double> w) {
        Nurbs n; n.degree = deg; n.knots = std::move(knots); n.cp = std::move(cp); n.w = std::move(w);
        bool allone = true;
        for (double x : n.w) if (std::fabs(x - 1.0) > 1e-15) allone = false;
        if (allone) n.w.clear();
        D.splines.push_back(std::move(n));
        return (int)D.splines.size() - 1;
    }

    // NURBS pieces (with a closing line if needed) or a fit-point polyline
    std::vector<Piece> spline_pieces(int deg, const std::vector<double>& knots, const std::vector<Vec>& cp,
                                     const std::vector<double>& w, const std::vector<Vec>& fit,
                                     bool closed, const char* what) {
        std::vector<Piece> ps;
        if (cp.empty()) {
            if (fit.size() >= 2) {
                warn(std::string(what) + ": fit-point-only spline approximated by its fit polyline");
                for (size_t i = 0; i + 1 < fit.size(); ++i) ps.push_back(line(fit[i], fit[i + 1]));
                if (closed) ps.push_back(line(fit.back(), fit.front()));
            }
            return ps;
        }
        if (deg < 1 || knots.size() != cp.size() + (size_t)deg + 1 || (!w.empty() && w.size() != cp.size())) {
            warn(std::string(what) + ": inconsistent spline (degree/knots/weights), control polygon used");
            for (size_t i = 0; i + 1 < cp.size(); ++i) ps.push_back(line(cp[i], cp[i + 1]));
            if (closed) ps.push_back(line(cp.back(), cp.front()));
            return ps;
        }
        Piece p; p.kind = Piece::SPLINE;
        p.spline = add_spline(deg, knots, cp, w);
        const Nurbs& n = D.splines[(size_t)p.spline];
        p.p0 = n.eval(n.tmin()); p.p1 = n.eval(n.tmax());
        ps.push_back(p);
        if (closed && std::hypot(p.p1.x - p.p0.x, p.p1.y - p.p0.y) > 0)
            ps.push_back(line(p.p1, p.p0));
        return ps;
    }

    // ---- HATCH boundary paths: sequential group-code reader
    struct Seq {
        const GV& g; size_t i = 0;
        explicit Seq(const GV& g_) : g(g_) {}
        bool next(int code, std::string& v) {          // skip forward to the next `code`
            while (i < g.size()) {
                if (g[i].first == code) { v = g[i].second; ++i; return true; }
                ++i;
            }
            return false;
        }
        double d(int code) { std::string v; return next(code, v) ? num(v) : 0.0; }
        int n(int code) { std::string v; return next(code, v) ? inum(v) : 0; }
        bool peek(int code) const { return i < g.size() && g[i].first == code; }
    };

    void hatch(const Ent& e, const std::string& layer, const Affine& M) {
        Seq s(e.g);
        int nloops = s.n(91);
        for (int L = 0; L < nloops; ++L) {
            int flags = s.n(92);
            std::vector<Piece> ps;
            if (flags & 2) {
                int hasb = s.n(72); s.n(73); int nv = s.n(93);
                std::vector<Vec> v; std::vector<double> b;
                for (int k = 0; k < nv; ++k) {
                    Vec p; p.x = s.d(10); p.y = s.d(20);
                    double bb = 0;
                    if (hasb && s.peek(42)) bb = s.d(42);
                    v.push_back(p); b.push_back(bb);
                }
                ps = poly_pieces(v, b, true);
            } else {
                int ne = s.n(93);
                for (int k = 0; k < ne; ++k) {
                    int t = s.n(72);
                    if (t == 1) {
                        Vec a{s.d(10), s.d(20)}; Vec c{s.d(11), s.d(21)};
                        ps.push_back(line(a, c));
                    } else if (t == 2 || t == 3) {
                        Vec c{s.d(10), s.d(20)};
                        Vec u{0, 0}; double ratio = 1, r = 0;
                        if (t == 3) { u = {s.d(11), s.d(21)}; ratio = s.d(40); }
                        else { r = s.d(40); u = {r, 0}; }
                        double a0 = s.d(50) * PI / 180, a1 = s.d(51) * PI / 180;
                        int ccw = s.n(73);
                        Vec v{-u.y * ratio, u.x * ratio};
                        if (!ccw) { a0 = -a0; a1 = -a1; while (a1 >= a0) a1 -= 2 * PI; }
                        else { while (a1 <= a0) a1 += 2 * PI; }
                        ps.push_back(conic(c, u, v, a0, a1));
                    } else if (t == 4) {
                        int deg = s.n(94); int rat = s.n(73); s.n(74);
                        int nk = s.n(95), nc = s.n(96);
                        std::vector<double> kn, w; std::vector<Vec> cp, fit;
                        for (int j = 0; j < nk; ++j) kn.push_back(s.d(40));
                        for (int j = 0; j < nc; ++j) {
                            Vec p{s.d(10), s.d(20)}; cp.push_back(p);
                            if (rat) w.push_back(s.peek(42) ? s.d(42) : 1.0);
                        }
                        auto sp = spline_pieces(deg, kn, cp, w, fit, false, "HATCH spline edge");
                        ps.insert(ps.end(), sp.begin(), sp.end());
                    } else {
                        warn("HATCH: unknown edge type " + std::to_string(t));
                    }
                }
                if (!ps.empty()) {
                    Vec a = ps.back().p1, b = ps.front().p0;
                    if (std::hypot(a.x - b.x, a.y - b.y) > 1e-9 * (1 + std::fabs(a.x) + std::fabs(a.y)))
                        ps.push_back(line(a, b));
                }
            }
            emit(layer, ps, true, M);
        }
    }

    void entity(const Ent& e, const Affine& M0, const std::string& parent_layer, int depth) {
        std::string layer = gs(e.g, 8, "0");
        if (layer == "0" && !parent_layer.empty()) layer = parent_layer;
        D.st.entities[e.type]++;
        // extrusion: OCS of (0,0,-1) mirrors x (arbitrary-axis rule); others are unsupported
        double nx = gd(e.g, 210, 0), ny = gd(e.g, 220, 0), nz = gd(e.g, 230, 1);
        bool flip = false;
        if (std::fabs(nx) > 1e-12 || std::fabs(ny) > 1e-12) {
            warn(e.type + ": non-planar extrusion direction, skipped");
            D.st.skipped[e.type]++; return;
        }
        if (nz < 0) flip = true;
        Affine Mocs = M0;
        if (flip) Mocs = M0 * scale(-1, 1);
        const std::string& t = e.type;
        if (t == "LINE") {
            emit(layer, {line({gd(e.g, 10, 0), gd(e.g, 20, 0)}, {gd(e.g, 11, 0), gd(e.g, 21, 0)})}, false, M0);
        } else if (t == "CIRCLE") {
            double r = gd(e.g, 40, 0);
            if (r <= 0) return;
            emit(layer, {conic({gd(e.g, 10, 0), gd(e.g, 20, 0)}, {r, 0}, {0, r}, 0, 2 * PI)}, true, Mocs);
        } else if (t == "ARC") {
            double r = gd(e.g, 40, 0);
            double a0 = gd(e.g, 50, 0) * PI / 180, a1 = gd(e.g, 51, 0) * PI / 180;
            while (a1 <= a0) a1 += 2 * PI;
            emit(layer, {conic({gd(e.g, 10, 0), gd(e.g, 20, 0)}, {r, 0}, {0, r}, a0, a1)}, false, Mocs);
        } else if (t == "ELLIPSE") {
            Vec c{gd(e.g, 10, 0), gd(e.g, 20, 0)}, u{gd(e.g, 11, 0), gd(e.g, 21, 0)};
            double ratio = gd(e.g, 40, 1), t0 = gd(e.g, 41, 0), t1 = gd(e.g, 42, 2 * PI);
            Vec v = flip ? Vec{u.y * ratio, -u.x * ratio} : Vec{-u.y * ratio, u.x * ratio};   // N x M
            while (t1 <= t0) t1 += 2 * PI;
            bool full = std::fabs(t1 - t0 - 2 * PI) < 1e-9;
            emit(layer, {conic(c, u, v, t0, t1)}, full, M0);
        } else if (t == "LWPOLYLINE") {
            int flags = (int)gd(e.g, 70, 0);
            double cw = gd(e.g, 43, 0);
            std::vector<Vec> v; std::vector<double> b; double wmax = 0;
            for (auto& p : e.g) {
                if (p.first == 10) { v.push_back({num(p.second), 0}); b.push_back(0); }
                else if (p.first == 20 && !v.empty()) v.back().y = num(p.second);
                else if (p.first == 42 && !b.empty()) b.back() = num(p.second);
                else if ((p.first == 40 || p.first == 41) && !v.empty()) wmax = std::max(wmax, num(p.second));
            }
            bool closed = flags & 1;
            if (closed && v.size() > 1 && v.front().x == v.back().x && v.front().y == v.back().y) {
                v.pop_back(); b.pop_back();
            }
            auto ps = poly_pieces(v, b, closed);
            double w = cw > 0 ? cw : wmax;
            if (w > 0) {
                if (cw <= 0) warn("LWPOLYLINE: variable width approximated by its maximum");
                for (auto& p : ps) p = xform(p, Mocs);
                wide.push_back({layer, std::move(ps), w * std::sqrt(std::fabs(Mocs.det())), closed});
            } else {
                emit(layer, std::move(ps), closed, Mocs);
            }
        } else if (t == "POLYLINE") {
            int flags = (int)gd(e.g, 70, 0);
            if (flags & (16 | 64)) { D.st.skipped["POLYLINE(mesh)"]++; return; }
            std::vector<Vec> v; std::vector<double> b;
            for (auto& x : e.sub) {
                int vf = (int)gd(x.g, 70, 0);
                if (vf & 16) continue;                 // spline frame control point
                v.push_back({gd(x.g, 10, 0), gd(x.g, 20, 0)});
                b.push_back(gd(x.g, 42, 0));
            }
            bool closed = flags & 1;
            if (closed && v.size() > 1 && v.front().x == v.back().x && v.front().y == v.back().y) {
                v.pop_back(); b.pop_back();
            }
            emit(layer, poly_pieces(v, b, closed), closed, (flags & 8) ? M0 : Mocs);
        } else if (t == "SOLID" || t == "TRACE") {
            Vec p1{gd(e.g, 10, 0), gd(e.g, 20, 0)}, p2{gd(e.g, 11, 0), gd(e.g, 21, 0)};
            Vec p3{gd(e.g, 12, 0), gd(e.g, 22, 0)}, p4{gd(e.g, 13, p3.x), gd(e.g, 23, p3.y)};
            std::vector<Vec> v{p1, p2, p4, p3};
            if (p4.x == p3.x && p4.y == p3.y) v.pop_back();
            emit(layer, poly_pieces(v, std::vector<double>(v.size(), 0), true), true, Mocs);
        } else if (t == "SPLINE") {
            int flags = (int)gd(e.g, 70, 0), deg = (int)gd(e.g, 71, 3);
            std::vector<double> kn, w; std::vector<Vec> cp, fit;
            for (auto& p : e.g) {
                if (p.first == 40) kn.push_back(num(p.second));
                else if (p.first == 41) w.push_back(num(p.second));
                else if (p.first == 10) cp.push_back({num(p.second), 0});
                else if (p.first == 20 && !cp.empty()) cp.back().y = num(p.second);
                else if (p.first == 11) fit.push_back({num(p.second), 0});
                else if (p.first == 21 && !fit.empty()) fit.back().y = num(p.second);
            }
            bool closed = flags & 3;
            auto ps = spline_pieces(deg, kn, cp, w, fit, closed, "SPLINE");
            if (!closed && !ps.empty()) {                // clamped curve that ends where it starts
                Vec a = ps.front().p0, z = ps.back().p1;
                if (a.x == z.x && a.y == z.y) closed = true;
            }
            emit(layer, std::move(ps), closed, M0);
        } else if (t == "HATCH") {
            hatch(e, layer, Mocs);
        } else if (t == "INSERT") {
            std::string name = gs(e.g, 2, "");
            auto it = blocks.find(name);
            if (it == blocks.end()) { warn("INSERT of unknown block " + name); return; }
            if (depth >= o.max_insert_depth) { warn("INSERT nesting too deep: " + name); return; }
            double sx = gd(e.g, 41, 1), sy = gd(e.g, 42, 1), rot = gd(e.g, 50, 0);
            int nc = std::max(1, (int)gd(e.g, 70, 1)), nr = std::max(1, (int)gd(e.g, 71, 1));
            double cs = gd(e.g, 44, 0), rs = gd(e.g, 45, 0);
            Vec ins{gd(e.g, 10, 0), gd(e.g, 20, 0)};
            Affine R = rot_deg(rot);
            for (int j = 0; j < nr; ++j)
                for (int i = 0; i < nc; ++i) {
                    Vec off = R.lin({i * cs, j * rs});
                    Affine Mi = Mocs * translate(ins.x + off.x, ins.y + off.y) * R * scale(sx, sy) *
                                translate(-it->second.base.x, -it->second.base.y);
                    for (auto& x : it->second.ents) entity(x, Mi, layer, depth + 1);
                }
        } else {
            D.st.skipped[t]++;
        }
    }
};

// ---- flattening
int64_t q(double v) { return (int64_t)std::llround(v); }

// Polygon of a spline: interior vertices only.  A chord over a parameter step dt is off by about
// dt^2 |C' x C''| / (8 |C'|).  The largest step that keeps tol is continuous over smooth knots, so the
// vertices are spread evenly over the whole curve instead of being rounded up span by span (the rule
// of c2_flatten in c2_nurbs.f90).  Every chord is then checked, and halved where the rule was too
// optimistic.  Knots of full multiplicity, where the curve may have a corner, are vertices.
struct SplineSpans {
    struct H { double x, y, w; };
    int p; bool rational;
    std::vector<double> u;                               // distinct knots
    std::vector<char> hard;                              // corner possible at u[i]
    std::vector<H> b;                                    // p + 1 homogeneous Bezier points per span
    SplineSpans(const Nurbs& N, double scale) : p(N.degree), rational(!N.w.empty()) {
        const size_t n = N.cp.size();
        std::vector<H> d((size_t)p + 1);
        for (size_t k = (size_t)p; k < n; ++k) {
            const double a = N.knots[k], z = N.knots[k + 1];
            if (!(z > a)) continue;
            if (u.empty()) { u.push_back(a); hard.push_back(1); }
            for (int j = 0; j <= p; ++j) {               // blossom at a (p - j times) and z (j times)
                for (int i = 0; i <= p; ++i) {
                    const Vec& c = N.cp[k - (size_t)p + (size_t)i]; const double w = rational ? N.w[k - (size_t)p + (size_t)i] : 1.0;
                    d[(size_t)i] = H{c.x * scale * w, c.y * scale * w, w};
                }
                for (int r = 1; r <= p; ++r) {
                    const double t = r <= p - j ? a : z;
                    for (int i = p; i >= r; --i) {
                        const double lo = N.knots[k - (size_t)p + (size_t)i], hi = N.knots[k + (size_t)(i - r) + 1];
                        const double f = hi > lo ? (t - lo) / (hi - lo) : 0.0;
                        H &q = d[(size_t)i]; const H& o = d[(size_t)i - 1];
                        q.x = (1 - f) * o.x + f * q.x; q.y = (1 - f) * o.y + f * q.y; q.w = (1 - f) * o.w + f * q.w;
                    }
                }
                b.push_back(d[(size_t)p]);
            }
            size_t e = k + 1, m = 0;
            while (e < N.knots.size() && N.knots[e] == z) { ++e; ++m; }
            u.push_back(z); hard.push_back((int)m >= p);
        }
        if (!hard.empty()) hard.back() = 1;
    }
    size_t spans() const { return u.empty() ? 0 : u.size() - 1; }
    // point at fraction f of span s; step2: 8 |C'| / |C' x C''|, whose product with tol is the largest dt^2
    Vec at(size_t s, double f, double* step2 = nullptr) const {
        H q[16]; std::vector<H> big; H* c = q;
        if (p > 15) { big.resize((size_t)p + 1); c = big.data(); }
        std::copy_n(&b[s * ((size_t)p + 1)], (size_t)p + 1, c);
        H d1{0, 0, 0}, d2{0, 0, 0};
        for (int r = p; r >= 1; --r) {
            if (r == 2) d2 = H{c[2].x - 2 * c[1].x + c[0].x, c[2].y - 2 * c[1].y + c[0].y, c[2].w - 2 * c[1].w + c[0].w};
            if (r == 1) d1 = H{c[1].x - c[0].x, c[1].y - c[0].y, c[1].w - c[0].w};
            for (int i = 0; i < r; ++i)
                c[i] = H{(1 - f) * c[i].x + f * c[i + 1].x, (1 - f) * c[i].y + f * c[i + 1].y, (1 - f) * c[i].w + f * c[i + 1].w};
        }
        const Vec P{c[0].x / c[0].w, c[0].y / c[0].w};
        if (step2) {
            const double h = u[s + 1] - u[s], m1 = p / h, m2 = p * (p - 1) / (h * h);
            const double dx = m1 * (d1.x - d1.w * P.x) / c[0].w, dy = m1 * (d1.y - d1.w * P.y) / c[0].w;
            const double ex = (m2 * (d2.x - d2.w * P.x) - 2 * m1 * d1.w * dx) / c[0].w, ey = (m2 * (d2.y - d2.w * P.y) - 2 * m1 * d1.w * dy) / c[0].w;
            const double cr = std::fabs(dx * ey - dy * ex);
            *step2 = cr > 0 ? 8 * std::hypot(dx, dy) / cr : 1e300;
        }
        return P;
    }
    // near is any span; vertices come in order, so it is usually the right one or the next
    Vec at_knot(double t, size_t& near) const {
        while (near + 1 < spans() && t >= u[near + 1]) ++near;
        while (near > 0 && t < u[near]) --near;
        return at(near, (t - u[near]) / (u[near + 1] - u[near]));
    }
};

void flat_spline(const Nurbs& N, double scale, double tol, std::vector<Vec>& out) {
    const SplineSpans S(N, scale);
    const int M = 4;                                     // nodes per span
    size_t near = 0;
    std::vector<double> st, t;
    std::function<void(double, Vec, double, Vec, int)> chord = [&](double a, Vec A, double b, Vec B, int depth) {
        const double dx = B.x - A.x, dy = B.y - A.y, L2 = dx * dx + dy * dy;
        double e = 0, longest = 0, total = 0; Vec Mid{};
        auto sample = [&](int m) {
          Vec O = A;
          for (int k = 1; k <= m; ++k) {
            const Vec P = k < m ? S.at_knot(a + (b - a) * k / m, near) : B;
            if (2 * k == m) Mid = P;
            const double g = std::hypot(P.x - O.x, P.y - O.y);
            longest = std::max(longest, g); total += g; O = P;
            const double f = L2 > 0 ? std::min(1.0, std::max(0.0, ((P.x - A.x) * dx + (P.y - A.y) * dy) / L2)) : 0.0;
            const double ex = P.x - A.x - f * dx, ey = P.y - A.y - f * dy;
            e = std::max(e, ex * ex + ey * ey);
          }
        };
        sample(8);
        // unevenly spaced samples: the largest distance could lie between two of them
        if (e <= 0.9 * tol * tol && 8 * longest > 1.5 * total) sample(64);
        if (e > 0.9 * tol * tol && depth < 40) {
            chord(a, A, (a + b) / 2, Mid, depth + 1);
            chord((a + b) / 2, Mid, b, B, depth + 1);
        } else {
            out.push_back(B);
        }
    };
    for (size_t s0 = 0; s0 < S.spans();) {               // from corner to corner
        size_t s1 = s0 + 1;
        while (!S.hard[s1]) ++s1;
        const double len = S.u[s1] - S.u[s0];
        st.assign((s1 - s0) * M + 1, len);
        for (size_t i = 0; i < st.size(); ++i) {
            const size_t s = std::min(s0 + i / M, s1 - 1);
            double d2; S.at(s, (double)(i - (s - s0) * M) / M, &d2);
            st[i] = std::max(1e-9 * len, std::min(len, std::sqrt(0.93 * tol * d2)));
        }
        auto dt = [&](size_t i) { const size_t s = s0 + (i - 1) / M; return (S.u[s + 1] - S.u[s]) / M; };   // node i-1 to i
        for (size_t i = 1; i < st.size(); ++i) st[i] = std::min(st[i], st[i - 1] + dt(i));
        for (size_t i = st.size() - 1; i > 0; --i) st[i - 1] = std::min(st[i - 1], st[i] + dt(i));
        double total = 0;
        for (size_t i = 1; i < st.size(); ++i) total += 0.5 * dt(i) * (1 / st[i - 1] + 1 / st[i]);
        const double n = std::max(1.0, std::ceil(total - 1e-9)), step = total / n;
        t.assign(1, S.u[s0]);
        double acc = 0, x = S.u[s0];
        for (size_t i = 1; i < st.size(); ++i) {
            const double r0 = 1 / st[i - 1], r1 = 1 / st[i], d = dt(i), area = 0.5 * d * (r0 + r1);
            for (double goal; (double)t.size() < n && (goal = (double)t.size() * step) < acc + area;) {
                const double z = goal - acc;
                t.push_back(x + std::min(d, 2 * z / (r0 + std::sqrt(std::max(0.0, r0 * r0 + 2 * z * (r1 - r0) / d)))));
            }
            acc += area; x = i % M == 0 ? S.u[s0 + i / M] : x + d;
        }
        Vec A = S.at(s0, 0.0);
        const Vec E = S.at(s1 - 1, 1.0);
        for (size_t k = 0; k < t.size(); ++k) {
            const bool last = k + 1 == t.size();
            const double b = last ? S.u[s1] : t[k + 1];
            const Vec B = last ? E : S.at_knot(b, near);
            chord(t[k], A, b, B, 0);
            A = B;
        }
        s0 = s1;
    }
    if (!out.empty()) out.pop_back();                    // the end point is the next piece's start
}

void flat_piece(const Drawing& D, const Piece& p, double scale, double tol, std::vector<Vec>& out) {
    out.push_back({p.p0.x * scale, p.p0.y * scale});
    if (p.kind == Piece::LINE) return;
    if (p.kind == Piece::CONIC) {
        double uu = p.u.x * p.u.x + p.u.y * p.u.y, vv = p.v.x * p.v.x + p.v.y * p.v.y;
        double uv = p.u.x * p.v.x + p.u.y * p.v.y;
        double tr = uu + vv, det = uu * vv - uv * uv;
        double R = std::sqrt(std::max(0.0, tr / 2 + std::sqrt(std::max(0.0, tr * tr / 4 - det)))) * scale;
        double dt = (tol >= R) ? PI / 2 : 2 * std::acos(1 - tol / R);
        double span = std::fabs(p.t1 - p.t0);
        int n = std::max(1, (int)std::ceil(span / dt - 1e-12));
        if (span > 2 * PI - 1e-9) n = std::max(n, 4);
        n = std::min(n, 1 << 22);
        for (int k = 1; k < n; ++k) {
            double t = p.t0 + (p.t1 - p.t0) * k / n;
            out.push_back({(p.c.x + p.u.x * std::cos(t) + p.v.x * std::sin(t)) * scale,
                           (p.c.y + p.u.y * std::cos(t) + p.v.y * std::sin(t)) * scale});
        }
        return;
    }
    std::vector<Vec> pts;                                // interior vertices from tmin to tmax
    flat_spline(D.splines[(size_t)p.spline], scale, tol, pts);
    if (p.rev) {
        std::reverse(pts.begin(), pts.end());
    }
    out.insert(out.end(), pts.begin(), pts.end());
}

double area2_of(const std::vector<int64_t>& xs, const std::vector<int64_t>& ys) {
    __int128 a = 0;
    size_t n = xs.size();
    for (size_t i = 0; i < n; ++i) {
        size_t j = (i + 1) % n;
        a += (__int128)xs[i] * ys[j] - (__int128)xs[j] * ys[i];
    }
    return (double)a;
}

// point-in-polygon: 1 inside, 0 outside, -1 on the boundary (exact integer arithmetic)
int pip(int64_t px, int64_t py, const std::vector<int64_t>& xs, const std::vector<int64_t>& ys) {
    bool in = false;
    size_t n = xs.size();
    for (size_t i = 0, j = n - 1; i < n; j = i++) {
        int64_t xi = xs[i], yi = ys[i], xj = xs[j], yj = ys[j];
        __int128 cr = (__int128)(xj - xi) * (py - yi) - (__int128)(yj - yi) * (px - xi);
        if (cr == 0 && std::min(xi, xj) <= px && px <= std::max(xi, xj) && std::min(yi, yj) <= py &&
            py <= std::max(yi, yj))
            return -1;
        if ((yi > py) != (yj > py)) {
            // x of edge at py compared with px, exactly: px < xi + (py-yi)(xj-xi)/(yj-yi)
            __int128 lhs = (__int128)(px - xi) * (yj - yi), rhs = (__int128)(py - yi) * (xj - xi);
            bool left = (yj - yi) > 0 ? lhs < rhs : lhs > rhs;
            if (left) in = !in;
        }
    }
    return in ? 1 : 0;
}

}  // namespace

namespace {
struct Parsed { std::map<std::string, Block> blocks; std::vector<Ent> ents; double unit_um = 1.0; };

bool parse(const std::string& path, const Options& o, Parsed& P, std::string& err) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { err = "cannot open " + path; return false; }
    {
        char head[22] = {0};
        f.read(head, 21);
        if (std::strncmp(head, "AutoCAD Binary DXF", 18) == 0) { err = "binary DXF is not supported"; return false; }
        f.clear(); f.seekg(0);
    }
    GV all;
    std::string a, b;
    while (std::getline(f, a)) {
        if (!std::getline(f, b)) break;
        all.push_back({inum(trim(a)), trim(b)});
    }
    // ---- sections
    int insunits = 0;
    std::vector<Ent>& ents = P.ents;
    size_t i = 0;
    auto read_entities = [&](size_t& k, std::vector<Ent>& out, const char* stop) {
        // k points at a (0, TYPE) record; read until (0, stop)
        while (k < all.size()) {
            if (all[k].first != 0) { ++k; continue; }
            if (all[k].second == stop || all[k].second == "ENDSEC") return;
            Ent e; e.type = all[k].second; ++k;
            while (k < all.size() && all[k].first != 0) e.g.push_back(all[k++]);
            if (e.type == "POLYLINE") {
                while (k < all.size() && all[k].first == 0 && all[k].second == "VERTEX") {
                    Ent v; v.type = "VERTEX"; ++k;
                    while (k < all.size() && all[k].first != 0) v.g.push_back(all[k++]);
                    e.sub.push_back(std::move(v));
                }
                if (k < all.size() && all[k].first == 0 && all[k].second == "SEQEND") {
                    ++k;
                    while (k < all.size() && all[k].first != 0) ++k;
                }
            }
            out.push_back(std::move(e));
        }
    };
    while (i < all.size()) {
        if (!(all[i].first == 0 && all[i].second == "SECTION")) { ++i; continue; }
        ++i;
        std::string name = (i < all.size() && all[i].first == 2) ? all[i].second : "";
        ++i;
        if (name == "HEADER") {
            for (; i < all.size() && !(all[i].first == 0 && all[i].second == "ENDSEC"); ++i)
                if (all[i].first == 9 && all[i].second == "$INSUNITS" && i + 1 < all.size()) insunits = inum(all[i + 1].second);
        } else if (name == "BLOCKS") {
            while (i < all.size() && !(all[i].first == 0 && all[i].second == "ENDSEC")) {
                if (all[i].first == 0 && all[i].second == "BLOCK") {
                    GV hdr; ++i;
                    while (i < all.size() && all[i].first != 0) hdr.push_back(all[i++]);
                    Block blk; blk.base = {gd(hdr, 10, 0), gd(hdr, 20, 0)};
                    std::string bname = gs(hdr, 2, gs(hdr, 3, ""));
                    read_entities(i, blk.ents, "ENDBLK");
                    if (i < all.size() && all[i].second == "ENDBLK") {
                        ++i;
                        while (i < all.size() && all[i].first != 0) ++i;
                    }
                    P.blocks[bname] = std::move(blk);
                } else {
                    ++i;
                }
            }
        } else if (name == "ENTITIES") {
            read_entities(i, ents, "ENDSEC");
        } else {
            while (i < all.size() && !(all[i].first == 0 && all[i].second == "ENDSEC")) ++i;
        }
    }
    P.unit_um = o.unit_um > 0 ? o.unit_um : unit_from_insunits(insunits);
    if (P.unit_um <= 0) P.unit_um = 1.0;
    return true;
}

// The loops of the pieces in B: stitched, flattened, nested and oriented.
void assemble(Builder& B) {
    const Options& o = B.o;
    Drawing& D = B.D;
    // ---- stitch open pieces into loops, per layer, on the dbu grid
    {
        auto key = [&](Vec p) { return std::make_pair(q(p.x * D.scale), q(p.y * D.scale)); };
        std::map<std::pair<int64_t, int64_t>, std::vector<std::pair<int, int>>> at;   // -> (chain, end 0/1)
        auto& C = B.open;
        for (int c = 0; c < (int)C.size(); ++c) {
            at[key(C[c].p.front().p0)].push_back({c, 0});
            at[key(C[c].p.back().p1)].push_back({c, 1});
        }
        std::vector<char> used(C.size(), 0);
        auto take = [&](std::pair<int64_t, int64_t> k, const std::string& layer, int& c, int& end) {
            auto it = at.find(k);
            if (it == at.end()) return false;
            for (auto& ce : it->second)
                if (!used[(size_t)ce.first] && C[(size_t)ce.first].layer == layer) { c = ce.first; end = ce.second; return true; }
            return false;
        };
        for (int s = 0; s < (int)C.size(); ++s) {
            if (used[(size_t)s]) continue;
            used[(size_t)s] = 1;
            std::vector<Piece> path = C[(size_t)s].p;
            const std::string& layer = C[(size_t)s].layer;
            int c, end;
            // extend forward, then backward
            while (key(path.back().p1) != key(path.front().p0) && take(key(path.back().p1), layer, c, end)) {
                used[(size_t)c] = 1;
                std::vector<Piece> add = C[(size_t)c].p;
                if (end == 1) { std::reverse(add.begin(), add.end()); for (auto& p : add) p.reverse(); }
                path.insert(path.end(), add.begin(), add.end());
            }
            while (key(path.back().p1) != key(path.front().p0) && take(key(path.front().p0), layer, c, end)) {
                used[(size_t)c] = 1;
                std::vector<Piece> add = C[(size_t)c].p;
                if (end == 0) { std::reverse(add.begin(), add.end()); for (auto& p : add) p.reverse(); }
                path.insert(path.begin(), add.begin(), add.end());
            }
            if (key(path.back().p1) == key(path.front().p0)) {
                Loop L; L.layer = layer; L.pieces = std::move(path);
                D.loops.push_back(std::move(L));
            } else {
                D.st.open_chains_dropped++;
            }
        }
        if (D.st.open_chains_dropped) B.warn(std::to_string(D.st.open_chains_dropped) + " open chain(s) could not be closed and were dropped");
    }

    // ---- flatten
    double tol = std::max(o.tol_dbu, 1e-3);
    auto finish = [&](Loop& L, const std::vector<Vec>& pts) {
        for (auto& p : pts) {
            int64_t x = q(p.x), y = q(p.y);
            if (!L.xs.empty() && L.xs.back() == x && L.ys.back() == y) continue;
            L.xs.push_back(x); L.ys.push_back(y);
        }
        while (L.xs.size() > 1 && L.xs.front() == L.xs.back() && L.ys.front() == L.ys.back()) { L.xs.pop_back(); L.ys.pop_back(); }
        L.area2 = L.xs.size() >= 3 ? area2_of(L.xs, L.ys) : 0;
    };
    for (auto& L : D.loops) {
        std::vector<Vec> pts;
        for (auto& p : L.pieces) flat_piece(D, p, D.scale, tol, pts);
        finish(L, pts);
    }
    // wide polylines: one rectangle per flattened segment, always filled. DXF ends are butt
    // ends; interior joints are extended by w/2 on both sides so that the union fills the
    // corner (exactly the mitre for right angles, a close fill otherwise)
    for (auto& W : B.wide) {
        std::vector<Vec> pts;
        for (auto& p : W.p) flat_piece(D, p, D.scale, tol, pts);
        if (!W.p.empty() && !W.closed) pts.push_back({W.p.back().p1.x * D.scale, W.p.back().p1.y * D.scale});
        if (W.closed && !pts.empty()) pts.push_back(pts.front());
        double h = W.width * D.scale / 2;
        for (size_t k = 0; k + 1 < pts.size(); ++k) {
            Vec a = pts[k], c = pts[k + 1];
            double dx = c.x - a.x, dy = c.y - a.y, L = std::hypot(dx, dy);
            if (L == 0) continue;
            double ux = dx / L * h, uy = dy / L * h;
            double ea = (k == 0 && !W.closed) ? 0.0 : 1.0;            // butt at the path ends
            double ec = (k + 2 == pts.size() && !W.closed) ? 0.0 : 1.0;
            Loop Q; Q.layer = W.layer; Q.solid_add = true;
            std::vector<Vec> qv{{a.x - ea * ux + uy, a.y - ea * uy - ux}, {c.x + ec * ux + uy, c.y + ec * uy - ux},
                                {c.x + ec * ux - uy, c.y + ec * uy + ux}, {a.x - ea * ux - uy, a.y - ea * uy + ux}};
            finish(Q, qv);
            D.loops.push_back(std::move(Q));
        }
    }
    // drop degenerate loops
    {
        std::vector<Loop> keep;
        int bad = 0;
        for (auto& L : D.loops) {
            if (L.xs.size() >= 3 && L.area2 != 0) keep.push_back(std::move(L));
            else ++bad;
        }
        if (bad) B.warn(std::to_string(bad) + " degenerate loop(s) (fewer than 3 points or zero area) dropped");
        D.loops.swap(keep);
    }
    // ---- nesting depth per layer, then orientation
    {
        std::map<std::string, std::vector<int>> by;
        for (int k = 0; k < (int)D.loops.size(); ++k) if (!D.loops[(size_t)k].solid_add) by[D.loops[(size_t)k].layer].push_back(k);
        for (auto& kv : by) {
            auto& ids = kv.second;
            struct BB { int64_t x0, y0, x1, y1; };
            std::vector<BB> bb(ids.size());
            for (size_t a2 = 0; a2 < ids.size(); ++a2) {
                auto& L = D.loops[(size_t)ids[a2]];
                BB r{L.xs[0], L.ys[0], L.xs[0], L.ys[0]};
                for (size_t m = 1; m < L.xs.size(); ++m) {
                    r.x0 = std::min(r.x0, L.xs[m]); r.x1 = std::max(r.x1, L.xs[m]);
                    r.y0 = std::min(r.y0, L.ys[m]); r.y1 = std::max(r.y1, L.ys[m]);
                }
                bb[a2] = r;
            }
            // candidates sorted by x0 so the inner loop can stop early
            std::vector<size_t> ord(ids.size());
            for (size_t k = 0; k < ord.size(); ++k) ord[k] = k;
            std::sort(ord.begin(), ord.end(), [&](size_t u, size_t v) { return bb[u].x0 < bb[v].x0; });
            for (size_t a2 = 0; a2 < ids.size(); ++a2) {
                auto& L = D.loops[(size_t)ids[a2]];
                int depth = 0;
                for (size_t oi = 0; oi < ord.size(); ++oi) {
                    size_t b2 = ord[oi];
                    if (bb[b2].x0 > bb[a2].x0) break;
                    if (b2 == a2) continue;
                    if (bb[b2].x1 < bb[a2].x1 || bb[b2].y0 > bb[a2].y0 || bb[b2].y1 < bb[a2].y1) continue;
                    auto& O = D.loops[(size_t)ids[b2]];
                    int r = -1;
                    for (size_t m = 0; m < L.xs.size() && r == -1; ++m) r = pip(L.xs[m], L.ys[m], O.xs, O.ys);
                    if (r == 1) ++depth;
                }
                L.depth = depth;
            }
        }
        for (auto& L : D.loops) {
            bool want_ccw = (L.depth % 2) == 0;
            if ((L.area2 > 0) != want_ccw) {
                std::reverse(L.xs.begin(), L.xs.end());
                std::reverse(L.ys.begin(), L.ys.end());
                L.area2 = -L.area2;
                L.reversed = true;
            }
        }
    }
    std::map<std::string, int> names;
    for (auto& L : D.loops) names[L.layer]++;
    for (auto& kv : names) D.layers.push_back(kv.first);
    D.st.loops = (int)D.loops.size();
}
}  // namespace

bool read(const std::string& path, const Options& o, Drawing& D, std::string& err) {
    Parsed P;
    if (!parse(path, o, P, err)) return false;
    D.unit_um = P.unit_um; D.scale = P.unit_um / o.dbu_um;
    Builder B(o, D);
    B.blocks.swap(P.blocks);
    Affine I;
    for (auto& e : P.ents) B.entity(e, I, "", 0);
    assemble(B);
    return true;
}

namespace {
// does a block have shapes on layer 0, itself or below?
bool on_layer0(const std::map<std::string, Block>& blocks, const std::string& name, std::map<std::string, bool>& memo) {
    auto m = memo.find(name);
    if (m != memo.end()) return m->second;
    memo[name] = false;
    auto it = blocks.find(name);
    bool r = false;
    if (it != blocks.end())
        for (auto& e : it->second.ents)
            r = r || (e.type == "INSERT" ? on_layer0(blocks, gs(e.g, 2, ""), memo) : gs(e.g, 8, "0") == "0");
    return memo[name] = r;
}

// the INSERT as a placement, when that is exact
bool as_placement(const Ent& e, const Block& b, double scale, Placement& p) {
    const double sx = gd(e.g, 41, 1), sy = gd(e.g, 42, 1), rot = gd(e.g, 50, 0) / 90.0;
    if (std::fabs(sx) != 1 || std::fabs(sy) != 1 || rot != std::floor(rot) || gd(e.g, 230, 1) != 1) return false;
    const int turn = (int)(((long long)rot % 4 + 4) % 4);
    const double c[4] = {1, 0, -1, 0}, s[4] = {0, 1, 0, -1};
    auto grid = [&](double v, int64_t& out) { v *= scale; out = q(v); return std::fabs(v - (double)out) < 1e-4; };
    const double bx = sx * b.base.x, by = sy * b.base.y;
    p.cols = std::max(1, (int)gd(e.g, 70, 1)); p.rows = std::max(1, (int)gd(e.g, 71, 1));
    const double cs = p.cols > 1 ? gd(e.g, 44, 0) : 0, rs = p.rows > 1 ? gd(e.g, 45, 0) : 0;
    p.cell = gs(e.g, 2, "");
    p.mirror = sx * sy < 0;
    p.quarter = (turn + (sx < 0 ? 2 : 0)) % 4;
    return grid(gd(e.g, 10, 0) - (c[turn] * bx - s[turn] * by), p.x) && grid(gd(e.g, 20, 0) - (s[turn] * bx + c[turn] * by), p.y) &&
           grid(c[turn] * cs, p.dx) && grid(s[turn] * cs, p.dy) && grid(-s[turn] * rs, p.rdx) && grid(c[turn] * rs, p.rdy);
}
}  // namespace

bool read_hier(const std::string& path, const Options& o, std::vector<HierCell>& cells, std::string& err) {
    Parsed P;
    if (!parse(path, o, P, err)) return false;
    std::map<std::string, bool> memo;
    cells.clear();
    std::set<std::string> known;
    std::vector<std::string> todo;
    auto cell = [&](const std::string& name, const std::vector<Ent>& ents) {
        cells.emplace_back();
        HierCell& H = cells.back();
        H.name = name; H.D.unit_um = P.unit_um; H.D.scale = P.unit_um / o.dbu_um;
        Builder B(o, H.D);
        B.blocks.swap(P.blocks);
        Affine I;
        for (auto& e : ents) {
            Placement p;
            if (e.type == "INSERT") {
                auto it = B.blocks.find(gs(e.g, 2, ""));
                if (it != B.blocks.end() && !on_layer0(B.blocks, it->first, memo) && as_placement(e, it->second, H.D.scale, p)) {
                    H.D.st.entities["INSERT"]++;
                    if (known.insert(p.cell).second) todo.push_back(p.cell);
                    H.places.push_back(p);
                    continue;
                }
            }
            B.entity(e, I, "", 0);
        }
        B.blocks.swap(P.blocks);
        assemble(B);
    };
    std::string top = "TOP";
    for (int k = 1; P.blocks.count(top); ++k) top = "TOP_" + std::to_string(k);
    cell(top, P.ents);
    for (size_t k = 0; k < todo.size(); ++k) cell(todo[k], P.blocks[todo[k]].ents);
    std::rotate(cells.begin(), cells.begin() + 1, cells.end());
    // a block that places itself has no layout
    std::map<std::string, int> state;                    // 1 open, 2 done
    std::map<std::string, const HierCell*> by;
    for (auto& c : cells) by[c.name] = &c;
    std::function<bool(const std::string&)> ok = [&](const std::string& n) {
        int& s = state[n];
        if (s) return s == 2;
        s = 1;
        for (auto& p : by[n]->places) if (!ok(p.cell)) return false;
        state[n] = 2;
        return true;
    };
    for (auto& c : cells) if (!ok(c.name)) { err = "BLOCK " + c.name + " contains itself"; return false; }
    return true;
}

bool layer_numbers(const std::string& layermap, const std::vector<std::string>& names,
                   std::map<std::string, std::pair<int, int>>& m, std::string& err) {
    if (!layermap.empty()) {
        std::ifstream f(layermap);
        if (!f) { err = "cannot open layer map " + layermap; return false; }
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
    for (auto& nm : names) {
        std::smatch sm;
        if (m.count(nm)) continue;
        if (std::regex_match(nm, sm, r1) || std::regex_match(nm, sm, r2)) m[nm] = {std::stoi(sm[1]), std::stoi(sm[2])};
        else if (std::regex_match(nm, sm, r3)) m[nm] = {std::stoi(sm[1]), 0};
    }
    for (auto& kv : m) taken.insert(kv.second.first);
    int next = 1;
    for (auto& nm : names) {
        if (m.count(nm)) continue;
        while (taken.count(next)) ++next;
        m[nm] = {next, 0}; taken.insert(next);
    }
    return true;
}

void view_entity(const std::vector<std::pair<int, std::string>>& rec, double tol, EntityView& v) {
    v.closed.clear(); v.open.clear();
    if (rec.empty() || rec[0].first != 0) return;
    Ent e; e.type = trim(rec[0].second);
    size_t k = 1;
    while (k < rec.size() && rec[k].first != 0) { e.g.push_back({rec[k].first, trim(rec[k].second)}); ++k; }
    while (k < rec.size()) {   // VERTEX sub-records (SEQEND and anything else ignored)
        std::string t = trim(rec[k].second);
        ++k;
        Ent x; x.type = t;
        while (k < rec.size() && rec[k].first != 0) { x.g.push_back({rec[k].first, trim(rec[k].second)}); ++k; }
        if (t == "VERTEX") e.sub.push_back(std::move(x));
    }
    Options o;
    Drawing D;
    Builder B(o, D);
    Affine I;
    B.entity(e, I, "", 0);
    tol = std::max(tol, 1e-12);
    for (auto& L : D.loops) {
        std::vector<Vec> pts;
        for (auto& p : L.pieces) flat_piece(D, p, 1.0, tol, pts);
        v.closed.push_back(std::move(pts));
    }
    auto open_path = [&](const std::vector<Piece>& ps, bool closed) {
        std::vector<Vec> pts;
        for (auto& p : ps) flat_piece(D, p, 1.0, tol, pts);
        if (ps.empty()) return;
        if (closed) v.closed.push_back(std::move(pts));
        else { pts.push_back(ps.back().p1); v.open.push_back(std::move(pts)); }
    };
    for (auto& c : B.open) open_path(c.p, false);
    for (auto& w : B.wide) open_path(w.p, w.closed);
}

namespace {
// Hermite fit of a smooth curve: ev gives point and derivative at t.  Halved until 7 points agree to tol.
typedef std::function<Vec(double, Vec*)> Curve;
void fit_cubics(const Curve& ev, double a, double b, double tol, int depth, std::vector<multigon::Cubic>& out) {
    Vec da, db;
    const Vec A = ev(a, &da), B = ev(b, &db);
    const double h = (b - a) / 3;
    const multigon::Cubic c{{A.x, A.x + h * da.x, B.x - h * db.x, B.x}, {A.y, A.y + h * da.y, B.y - h * db.y, B.y}, false};
    double e = 0;
    for (int k = 1; k < 8; ++k) {
        const double t = k / 8.0, u = 1 - t, w[4] = {u * u * u, 3 * u * u * t, 3 * u * t * t, t * t * t};
        const Vec P = ev(a + t * (b - a), nullptr);
        double x = -P.x, y = -P.y;
        for (int i = 0; i < 4; ++i) { x += w[i] * c.x[i]; y += w[i] * c.y[i]; }
        e = std::max(e, std::hypot(x, y));
    }
    if (e <= tol || depth >= 24) { out.push_back(c); return; }
    fit_cubics(ev, a, (a + b) / 2, tol, depth + 1, out);
    fit_cubics(ev, (a + b) / 2, b, tol, depth + 1, out);
}

void piece_cubics(const Drawing& D, const Piece& p, std::vector<multigon::Cubic>& out) {
    const double s = D.scale, tol = 0.1;
    const size_t first = out.size();
    if (p.kind == Piece::LINE) {
        out.push_back({{p.p0.x * s, p.p0.x * s, p.p1.x * s, p.p1.x * s}, {p.p0.y * s, p.p0.y * s, p.p1.y * s, p.p1.y * s}, true});
        return;
    }
    if (p.kind == Piece::CONIC) {
        const int n = std::max(1, (int)std::ceil(std::fabs(p.t1 - p.t0) / (PI / 2) - 1e-12));
        const Curve ev = [&](double t, Vec* d) {
            const double c = std::cos(t), q = std::sin(t);
            if (d) *d = Vec{s * (p.v.x * c - p.u.x * q), s * (p.v.y * c - p.u.y * q)};
            return Vec{s * (p.c.x + p.u.x * c + p.v.x * q), s * (p.c.y + p.u.y * c + p.v.y * q)};
        };
        for (int k = 0; k < n; ++k) fit_cubics(ev, p.t0 + (p.t1 - p.t0) * k / n, p.t0 + (p.t1 - p.t0) * (k + 1) / n, tol, 0, out);
    } else {
        const SplineSpans S(D.splines[(size_t)p.spline], s);
        const int n = S.p;
        bool plain = n <= 3;
        for (auto& h : S.b) plain = plain && std::fabs(h.w - S.b[0].w) <= 1e-12 * std::fabs(S.b[0].w);
        for (size_t k = 0; k < S.spans(); ++k) {
            const SplineSpans::H* b = &S.b[k * ((size_t)n + 1)];
            auto P = [&](int i) { return Vec{b[i].x / b[i].w, b[i].y / b[i].w}; };
            auto mix = [](Vec u, Vec v, double t) { return Vec{u.x + t * (v.x - u.x), u.y + t * (v.y - u.y)}; };
            if (plain) {
                const Vec A = P(0), B = P(n);
                const Vec C1 = n == 1 ? A : n == 2 ? mix(A, P(1), 2.0 / 3) : P(1), C2 = n == 1 ? B : n == 2 ? mix(B, P(1), 2.0 / 3) : P(2);
                out.push_back({{A.x, C1.x, C2.x, B.x}, {A.y, C1.y, C2.y, B.y}, n == 1});
                continue;
            }
            const Curve ev = [&](double t, Vec* d) {
                std::vector<SplineSpans::H> q(b, b + n + 1);
                SplineSpans::H e{0, 0, 0};
                for (int r = n; r >= 1; --r) {
                    if (r == 1) e = {n * (q[1].x - q[0].x), n * (q[1].y - q[0].y), n * (q[1].w - q[0].w)};
                    for (int i = 0; i < r; ++i)
                        q[(size_t)i] = {(1 - t) * q[(size_t)i].x + t * q[(size_t)i + 1].x, (1 - t) * q[(size_t)i].y + t * q[(size_t)i + 1].y,
                                        (1 - t) * q[(size_t)i].w + t * q[(size_t)i + 1].w};
                }
                const Vec R{q[0].x / q[0].w, q[0].y / q[0].w};
                if (d) *d = Vec{(e.x - e.w * R.x) / q[0].w, (e.y - e.w * R.y) / q[0].w};
                return R;
            };
            fit_cubics(ev, 0, 1, tol, 0, out);
        }
    }
    if (p.rev && p.kind == Piece::SPLINE) {
        std::reverse(out.begin() + (long)first, out.end());
        for (size_t k = first; k < out.size(); ++k) { std::reverse(out[k].x, out[k].x + 4); std::reverse(out[k].y, out[k].y + 4); }
    }
}
}  // namespace

void multigons(const Drawing& D, const std::string& layer, std::vector<multigon::Shape>& out) {
    struct Item { const Loop* L; int64_t x1, y1, x2, y2; size_t shape; };
    std::vector<Item> fill, holes;
    out.clear();
    auto perimeter = [&](const Loop& L) {
        std::vector<multigon::Cubic> c;
        if (L.solid_add || L.pieces.empty()) {
            for (size_t k = 0; k < L.xs.size(); ++k) {
                const size_t j = (k + 1) % L.xs.size();
                const double a = (double)L.xs[k], b = (double)L.ys[k], u = (double)L.xs[j], v = (double)L.ys[j];
                c.push_back({{a, a, u, u}, {b, b, v, v}, true});
            }
        } else {
            std::vector<Piece> ps = L.pieces;
            if (L.reversed) { std::reverse(ps.begin(), ps.end()); for (auto& p : ps) p.reverse(); }
            for (auto& p : ps) piece_cubics(D, p, c);
        }
        return multigon::from_cubics(c, 1e-3 + 1e-5 * D.scale);   // drawings have six decimals
    };
    for (auto& L : D.loops) {
        if (L.layer != layer || L.xs.size() < 3) continue;
        Item it{&L, L.xs[0], L.ys[0], L.xs[0], L.ys[0], 0};
        for (size_t k = 0; k < L.xs.size(); ++k) {
            it.x1 = std::min(it.x1, L.xs[k]); it.x2 = std::max(it.x2, L.xs[k]);
            it.y1 = std::min(it.y1, L.ys[k]); it.y2 = std::max(it.y2, L.ys[k]);
        }
        if (!L.solid_add && L.depth % 2) { holes.push_back(it); continue; }
        multigon::Perimeter p = perimeter(L);
        if (p.sections.empty()) continue;            // smaller than the grid
        it.shape = out.size();
        out.emplace_back();
        out.back().perimeters.push_back(std::move(p));
        if (!L.solid_add) fill.push_back(it);
    }
    std::sort(fill.begin(), fill.end(), [](const Item& a, const Item& b) { return a.x1 < b.x1; });
    for (auto& h : holes) {
        multigon::Perimeter p = perimeter(*h.L);
        if (p.sections.empty()) continue;
        for (auto& f : fill) {
            if (f.x1 > h.x1) break;
            if (f.L->depth != h.L->depth - 1 || f.x2 < h.x2 || f.y1 > h.y1 || f.y2 < h.y2) continue;
            int in = 0;                              // the first vertex that is not on the boundary decides
            for (size_t k = 0; !in && k < h.L->xs.size(); ++k) in = pip(h.L->xs[k], h.L->ys[k], f.L->xs, f.L->ys);
            if (in > 0) { out[f.shape].perimeters.push_back(p); break; }
        }
    }
}

bool write_curvi(const Drawing& D, const std::string& path, std::string& err) {
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { err = "cannot write " + path; return false; }
    const double s = D.scale;
    std::fprintf(f, "CURVI v1\n");
    auto rec = [&](int deg, const std::vector<double>& kn, const std::vector<Vec>& cp, const std::vector<double>& w) {
        std::fprintf(f, "N %d %zu\nK", deg, cp.size());
        for (double k : kn) std::fprintf(f, " %.17g", k);
        std::fprintf(f, "\n");
        for (size_t i = 0; i < cp.size(); ++i)
            std::fprintf(f, "C %.17g %.17g %.17g\n", cp[i].x * s, cp[i].y * s, w.empty() ? 1.0 : w[i]);
    };
    auto pieces_of = [&](const Piece& p, std::vector<std::function<void()>>& out) {
        if (p.kind == Piece::LINE) {
            Vec a = p.p0, b = p.p1;
            out.push_back([=, &rec]() { rec(1, {0, 0, 1, 1}, {a, b}, {}); });
        } else if (p.kind == Piece::CONIC) {
            double span = p.t1 - p.t0;
            int n = std::max(1, (int)std::ceil(std::fabs(span) / (PI / 2) - 1e-12));
            for (int k = 0; k < n; ++k) {
                double a = p.t0 + span * k / n, b = p.t0 + span * (k + 1) / n, m = (a + b) / 2, h = (b - a) / 2;
                auto E = [&](double t) { return Vec{p.c.x + p.u.x * std::cos(t) + p.v.x * std::sin(t),
                                                    p.c.y + p.u.y * std::cos(t) + p.v.y * std::sin(t)}; };
                Vec P0 = k == 0 ? p.p0 : E(a), P2 = k == n - 1 ? p.p1 : E(b);
                Vec P1{p.c.x + (p.u.x * std::cos(m) + p.v.x * std::sin(m)) / std::cos(h),
                       p.c.y + (p.u.y * std::cos(m) + p.v.y * std::sin(m)) / std::cos(h)};
                double w1 = std::cos(h);
                out.push_back([=, &rec]() { rec(2, {0, 0, 0, 1, 1, 1}, {P0, P1, P2}, {1.0, w1, 1.0}); });
            }
        } else {
            Nurbs N = D.splines[(size_t)p.spline];
            if (p.rev) {
                std::reverse(N.cp.begin(), N.cp.end());
                std::reverse(N.w.begin(), N.w.end());
                double lo = N.knots.front(), hi = N.knots.back();
                std::vector<double> k2(N.knots.rbegin(), N.knots.rend());
                for (auto& x : k2) x = lo + hi - x;
                N.knots = k2;
            }
            out.push_back([=, &rec]() { rec(N.degree, N.knots, N.cp, N.w); });
        }
    };
    for (auto& L : D.layers) {
        std::fprintf(f, "LAYER %s\n", L.c_str());
        for (auto& lp : D.loops) {
            if (lp.layer != L) continue;
            std::vector<std::function<void()>> recs;
            if (lp.solid_add || lp.pieces.empty()) {
                // straight outline: degree-1 records of the flattened loop
                for (size_t k = 0; k < lp.xs.size(); ++k) {
                    size_t j = (k + 1) % lp.xs.size();
                    Vec a{lp.xs[k] / s, lp.ys[k] / s}, b{lp.xs[j] / s, lp.ys[j] / s};
                    recs.push_back([=, &rec]() { rec(1, {0, 0, 1, 1}, {a, b}, {}); });
                }
            } else {
                std::vector<Piece> ps = lp.pieces;
                if (lp.reversed) { std::reverse(ps.begin(), ps.end()); for (auto& p : ps) p.reverse(); }
                for (auto& p : ps) pieces_of(p, recs);
            }
            std::fprintf(f, "LOOP %zu %d\n", recs.size(), lp.depth);
            for (auto& r : recs) r();
        }
    }
    std::fclose(f);
    return true;
}

}  // namespace dxf
