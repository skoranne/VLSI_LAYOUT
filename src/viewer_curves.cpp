// File   : viewer_curves.cpp
// Purpose: MAGVIEWER draws polygons and MULTIGONs as they are.  The box index of the viewer holds slanted shapes
//          as stacks of thin boxes, which show as stripes and are many; layers with such shapes are drawn from
//          here instead.  Shapes stay in their cells, a view picks what it shows, curves become chords within a
//          quarter of a pixel.  Filling is left to the stencil buffer (viewer_gfx_fill_winding), so no polygon
//          is ever cut into triangles.
#include "db/layoutdb.h"
#include "db/layoutdb_internal.hpp"
#include "db/flat_xform.hpp"
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cstring>
#include <map>
#include <memory>
#include <sys/stat.h>

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);

extern "C" {
void viewer_gfx_set_color(float r, float g, float b, float a);
void viewer_gfx_fill_winding(const double* xy, int ntri, double x1, double y1, double x2, double y2);
void viewer_gfx_draw_segments(const double* xy, int nseg);
}

namespace {
using ldbflat::Affine;
struct P2 { double x, y; };
struct Box {
    double x1 = DBL_MAX, y1 = DBL_MAX, x2 = -DBL_MAX, y2 = -DBL_MAX;
    void add(double x, double y) { x1 = std::min(x1, x); y1 = std::min(y1, y); x2 = std::max(x2, x); y2 = std::max(y2, y); }
    void add(const Box& b) { if (b.ok()) { add(b.x1, b.y1); add(b.x2, b.y2); } }
    bool ok() const { return x1 <= x2; }
    bool hits(const Box& b) const { return x1 <= b.x2 && b.x1 <= x2 && y1 <= b.y2 && b.y1 <= y2; }
    double size() const { return std::max(x2 - x1, y2 - y1); }
};
Box map_box(const Affine& t, const Box& b) {
    Box r;
    for (double x : {b.x1, b.x2}) for (double y : {b.y1, b.y2}) r.add(t.a * x + t.b * y + t.tx, t.c * x + t.d * y + t.ty);
    return r;
}
Affine inverse(const Affine& t) {
    const double det = t.a * t.d - t.b * t.c;
    Affine r;
    r.a = t.d / det; r.b = -t.b / det; r.c = -t.c / det; r.d = t.a / det;
    r.tx = -(r.a * t.tx + r.b * t.ty); r.ty = -(r.c * t.tx + r.d * t.ty);
    return r;
}

typedef std::vector<P2> Ring;
struct Shape {
    std::vector<std::vector<multigon::Cubic>> rings;     // the exterior first; empty: the box itself
    Box box;
    std::vector<Ring> chords;                            // of level `level`
    int level = INT_MIN;
};
struct Lattice {                                         // cols x rows copies
    int64_t cols = 1, rows = 1; double dx = 0, dy = 0, rdx = 0, rdy = 0;
};
struct Item { Box box; int what; double ox, oy; Lattice l; };   // a shape and where its copies are
struct Ref { int cell; Affine t; Lattice l; };

struct Tree {                                            // items in a balanced tree of boxes
    std::vector<int> id;
    std::vector<Box> node;
    template <class F> void build(int n, F box) {
        id.resize((size_t)n);
        for (int i = 0; i < n; ++i) id[(size_t)i] = i;
        int leaves = 1; while (leaves * 8 < n) leaves *= 2;
        node.assign((size_t)(2 * leaves), Box());
        split(1, 0, n, leaves, box);
    }
    template <class F> void split(size_t k, int a, int b, int leaves, F& box) {
        for (int i = a; i < b; ++i) node[k].add(box(id[(size_t)i]));
        if ((int)k >= leaves) return;
        const bool x = node[k].x2 - node[k].x1 > node[k].y2 - node[k].y1;
        auto key = [&](int i) { const Box q = box(i); return x ? q.x1 + q.x2 : q.y1 + q.y2; };
        const int m = middle(a, b);
        std::nth_element(id.begin() + a, id.begin() + m, id.begin() + b, [&](int i, int j) { return key(i) < key(j); });
        split(2 * k, a, m, leaves, box); split(2 * k + 1, m, b, leaves, box);
    }
    static int middle(int a, int b) { return a + (b - a) / 2; }
    template <class F> void find(const Box& w, F&& f, size_t k = 1, int a = 0, int b = -1) const {
        if (id.empty()) return;
        if (b < 0) b = (int)id.size();
        if (a >= b || !node[k].hits(w)) return;
        if (2 * k >= node.size()) { for (int i = a; i < b; ++i) f(id[(size_t)i]); return; }
        find(w, f, 2 * k, a, middle(a, b)); find(w, f, 2 * k + 1, middle(a, b), b);
    }
};
struct Part {                                            // one layer of one cell
    std::vector<Shape> shapes; std::vector<Item> items; Tree tree;
    Box own, all;                                        // without and with the cells below
};
struct Cell { std::map<int, Part> part; std::vector<Ref> refs; int state = 0; };

struct Layer {
    int layer, dt;
    std::vector<double> tri, seg;
    Box view;
    bool full = false;
};
struct Model { std::vector<Cell> cells; std::map<std::string, int> name; std::vector<Layer> layers; };
Model* M = nullptr;
std::vector<int> roots;
int max_depth = 1 << 20;

double steps(double v) { return std::isfinite(v) ? v : 0; }

// f(col0, col1, row0, row1) for the copies of `b` that can touch w.
template <class F> void copies(const Lattice& l, const Box& b, const Box& w, F f) {
    double ux = l.dx, uy = l.dy, vx = l.rdx, vy = l.rdy;
    if (l.cols == 1 && l.rows == 1) { if (b.hits(w)) f(0, 0, 0, 0); return; }
    if (l.cols == 1) { ux = -vy; uy = vx; }
    if (l.rows == 1) { vx = -uy; vy = ux; }
    const double det = ux * vy - uy * vx;
    int64_t c0 = 0, c1 = l.cols - 1, r0 = 0, r1 = l.rows - 1;
    if (det != 0) {
        Box q;
        for (double x : {w.x1 - b.x2, w.x2 - b.x1}) for (double y : {w.y1 - b.y2, w.y2 - b.y1}) q.add(steps((x * vy - y * vx) / det), steps((y * ux - x * uy) / det));
        auto lo = [](double v) { return (int64_t)std::max(0.0, std::ceil(std::min(v, 1e15) - 1e-6)); };
        auto hi = [](double v, int64_t n) { return (int64_t)std::min((double)(n - 1), std::floor(std::max(v, -1.0) + 1e-6)); };
        c0 = lo(q.x1); c1 = hi(q.x2, l.cols); r0 = lo(q.y1); r1 = hi(q.y2, l.rows);
    }
    if (c0 <= c1 && r0 <= r1) f(c0, c1, r0, r1);
}

void simplify(Ring& r, double tol) {                     // Douglas-Peucker, both halves of a ring
    const size_t n = r.size();
    if (n < 5) return;
    std::vector<char> keep(n + 1, 0);
    size_t far = 0; double d = -1;
    for (size_t i = 1; i < n; ++i) { const double e = std::hypot(r[i].x - r[0].x, r[i].y - r[0].y); if (e > d) { d = e; far = i; } }
    keep[0] = keep[far] = 1;
    std::vector<std::pair<size_t, size_t>> st{{0, far}, {far, n}};
    while (!st.empty()) {
        const auto [a, b] = st.back(); st.pop_back();
        const P2 A = r[a], B = r[b % n];
        const double dx = B.x - A.x, dy = B.y - A.y, L2 = dx * dx + dy * dy;
        double worst = 0; size_t at = a;
        for (size_t i = a + 1; i < b; ++i) {
            const double t = L2 > 0 ? std::min(1.0, std::max(0.0, ((r[i].x - A.x) * dx + (r[i].y - A.y) * dy) / L2)) : 0;
            const double e = std::hypot(r[i].x - A.x - t * dx, r[i].y - A.y - t * dy);
            if (e > worst) { worst = e; at = i; }
        }
        if (worst > tol) { keep[at] = 1; st.push_back({a, at}); st.push_back({at, b}); }
    }
    size_t k = 0;
    for (size_t i = 0; i < n; ++i) if (keep[i]) r[k++] = r[i];
    r.resize(k);
}

struct Query {
    Layer& out; const int key; const double px; const Box view; const double cell_px; const size_t budget;
    Box clip;                                            // the view and a margin
    std::vector<multigon::Cubic> part;
    std::vector<double> xs, ys;
    Ring ring, tmp;

    bool over() const { return out.tri.size() + out.seg.size() > budget; }
    void triangle(P2 a, P2 b, P2 c) { for (P2 q : {a, b, c}) { out.tri.push_back(q.x); out.tri.push_back(q.y); } }
    void rect(Box b) {
        if (!b.hits(view)) return;
        b.x1 = std::max(b.x1, clip.x1); b.y1 = std::max(b.y1, clip.y1); b.x2 = std::min(b.x2, clip.x2); b.y2 = std::min(b.y2, clip.y2);
        triangle({b.x1, b.y1}, {b.x2, b.y1}, {b.x2, b.y2}); triangle({b.x1, b.y1}, {b.x2, b.y2}, {b.x1, b.y2});
    }
    // One ring in world coordinates, exterior anticlockwise and holes clockwise before `flip`.  `cut`: some of it
    // is far outside.
    void emit(Ring& r, bool flip, bool cut, bool line) {
        if (cut) {                                       // Sutherland-Hodgman: single precision cannot hold far points
            for (int s = 0; s < 4 && r.size() > 2; ++s) {
                const double lim = s == 0 ? clip.x1 : s == 1 ? clip.x2 : s == 2 ? clip.y1 : clip.y2;
                auto in = [&](P2 p) { const double v = (s < 2 ? p.x : p.y) - lim; return s % 2 ? -v : v; };
                tmp.clear();
                for (size_t i = 0; i < r.size(); ++i) {
                    const P2 a = r[i], b = r[(i + 1) % r.size()];
                    const double u = in(a), v = in(b);
                    if (u >= 0) tmp.push_back(a);
                    if ((u >= 0) != (v >= 0)) {
                        P2 q{a.x + u / (u - v) * (b.x - a.x), a.y + u / (u - v) * (b.y - a.y)};
                        (s < 2 ? q.x : q.y) = lim;
                        tmp.push_back(q);
                    }
                }
                r.swap(tmp);
            }
        }
        if (r.size() < 3) return;
        for (size_t i = 1; i + 1 < r.size(); ++i) flip ? triangle(r[0], r[i + 1], r[i]) : triangle(r[0], r[i], r[i + 1]);
        if (line) for (size_t i = 0; i < r.size(); ++i) {
            const P2 a = r[i], b = r[(i + 1) % r.size()];
            for (double v : {a.x, a.y, b.x, b.y}) out.seg.push_back(v);
        }
    }
    void shape(Shape& s, const Affine& t, const Box& w) {
        const double size = w.size();
        if (s.rings.empty() && t.b == 0 && t.c == 0) {
            rect(w);
            if (size > 4 * px) {
                const P2 c[4] = {{w.x1, w.y1}, {w.x2, w.y1}, {w.x2, w.y2}, {w.x1, w.y2}};
                for (int i = 0; i < 4; ++i) {            // inside the clip box, for the same reason
                    const P2 a = c[i], b = c[(i + 1) % 4];
                    auto X = [&](double v) { return std::min(std::max(v, clip.x1), clip.x2); };
                    auto Y = [&](double v) { return std::min(std::max(v, clip.y1), clip.y2); };
                    for (double v : {X(a.x), Y(a.y), X(b.x), Y(b.y)}) out.seg.push_back(v);
                }
            }
            return;
        }
        if (size < 3 * px) { rect(w); return; }
        const double scale = std::sqrt(std::fabs(t.a * t.d - t.b * t.c));
        const int level = (int)std::floor(std::log2(0.25 * px / scale));
        const bool cut = w.x1 < clip.x1 || w.x2 > clip.x2 || w.y1 < clip.y1 || w.y2 > clip.y2;
        const bool mirror = t.a * t.d - t.b * t.c < 0;
        auto put = [&](bool line) { emit(ring, mirror, cut, line); };
        auto add = [&](double x, double y) { ring.push_back({t.a * x + t.b * y + t.tx, t.c * x + t.d * y + t.ty}); };
        if (s.rings.empty()) {
            ring.clear();
            add(s.box.x1, s.box.y1); add(s.box.x2, s.box.y1); add(s.box.x2, s.box.y2); add(s.box.x1, s.box.y2);
            put(true);
            return;
        }
        if (level < -1) {                                // finer than half a dbu: only the curves in view
            const Box v = map_box(inverse(t), clip);
            for (size_t i = 0; i < s.rings.size(); ++i) {
                part = s.rings[i];
                for (auto& c : part) {
                    const auto X = std::minmax({c.x[0], c.x[1], c.x[2], c.x[3]}), Y = std::minmax({c.y[0], c.y[1], c.y[2], c.y[3]});
                    c.line = c.line || X.second < v.x1 || X.first > v.x2 || Y.second < v.y1 || Y.first > v.y2;
                }
                multigon::flatten(part, 0.25 * px / scale, xs, ys);
                ring.clear();
                for (size_t k = 0; k < xs.size(); ++k) add(xs[k], ys[k]);
                put(true);
            }
            return;
        }
        if (s.level != level) {
            const double tol = std::ldexp(1.0, level);
            s.chords.resize(s.rings.size());
            for (size_t i = 0; i < s.rings.size(); ++i) {
                multigon::flatten(s.rings[i], 0.5 * tol, xs, ys);
                s.chords[i].clear();
                for (size_t k = 0; k < xs.size(); ++k) s.chords[i].push_back({xs[k], ys[k]});
                simplify(s.chords[i], 0.5 * tol);
            }
            s.level = level;
        }
        for (size_t i = 0; i < s.chords.size(); ++i) {
            ring.clear();
            for (auto& q : s.chords[i]) add(q.x, q.y);
            put(size > 6 * px);
        }
    }
    void cell(int c, const Affine& t, int depth) {
        Cell& C = M->cells[(size_t)c];
        auto it = C.part.find(key);
        if (it == C.part.end() || over()) return;
        Part& p = it->second;
        const Box w = map_box(inverse(t), view);
        p.tree.find(w, [&](int i) {
            Item& m = p.items[(size_t)i];
            Shape& s = p.shapes[(size_t)m.what];
            Box b = s.box; b.x1 += m.ox; b.x2 += m.ox; b.y1 += m.oy; b.y2 += m.oy;
            Affine q = t; q.tx += t.a * m.ox + t.b * m.oy; q.ty += t.c * m.ox + t.d * m.oy;
            walk(m.l, b, w, t, 1.5 * px, [&](double x, double y, const Box& r, bool merged) {
                if (merged) { rect(r); return; }
                Affine u = q; u.tx += t.a * x + t.b * y; u.ty += t.c * x + t.d * y;
                shape(s, u, r);
            });
        });
        if (depth <= 0) return;
        for (auto& r : C.refs) {
            Cell& D = M->cells[(size_t)r.cell];
            auto jt = D.part.find(key);
            if (jt == D.part.end()) continue;
            const Box own = depth == 1 ? jt->second.own : jt->second.all;
            if (!own.ok()) continue;
            walk(r.l, map_box(r.t, own), w, t, cell_px * px, [&](double x, double y, const Box& b, bool merged) {
                if (merged) { rect(b); return; }
                Affine u = r.t; u.tx += x; u.ty += y;
                cell(r.cell, ldbflat::compose(t, u), depth - 1);
            });
        }
    }
    // The copies of a box in the window w of its cell: f(offset, box in the world, whether it is smaller than
    // `small`).  Small copies closer than `small` are given as one box.
    template <class F> void walk(const Lattice& l, const Box& b, const Box& w, const Affine& t, double small, F f) {
        copies(l, b, w, [&](int64_t c0, int64_t c1, int64_t r0, int64_t r1) {
            const Box o = map_box(t, b);
            const double k = std::sqrt(std::fabs(t.a * t.d - t.b * t.c));
            const bool tiny = o.size() < small;
            const int64_t cs = tiny && k * std::hypot(l.dx, l.dy) < small ? c1 - c0 : 0, rs = tiny && k * std::hypot(l.rdx, l.rdy) < small ? r1 - r0 : 0;
            for (int64_t r = r0; r <= r1; r += rs + 1)
                for (int64_t c = c0; c <= c1; c += cs + 1) {
                    if (over()) return;
                    const double x = (double)c * l.dx + (double)r * l.rdx, y = (double)c * l.dy + (double)r * l.rdy;
                    Box q;
                    for (double i : {0.0, (double)cs}) for (double j : {0.0, (double)rs}) {
                        const double X = x + i * l.dx + j * l.rdx, Y = y + i * l.dy + j * l.rdy;
                        const double ux = t.a * X + t.b * Y, uy = t.c * X + t.d * Y;
                        q.add(o.x1 + ux, o.y1 + uy); q.add(o.x2 + ux, o.y2 + uy);
                    }
                    if (q.hits(view)) f(x, y, q, tiny);
                }
        });
    }
};

int layer_key(int l, int d) {
    for (size_t i = 0; i < M->layers.size(); ++i) if (M->layers[i].layer == l && M->layers[i].dt == d) return (int)i;
    return -1;
}

void add_item(Part& p, Shape&& s, double ox, double oy, const oasis_codec::Repetition* rep) {
    Item m; m.what = (int)p.shapes.size(); m.ox = ox; m.oy = oy;
    auto push = [&]() {
        m.box = Box();
        for (double c : {0.0, (double)(m.l.cols - 1)}) for (double r : {0.0, (double)(m.l.rows - 1)}) {
            const double x = m.ox + c * m.l.dx + r * m.l.rdx, y = m.oy + c * m.l.dy + r * m.l.rdy;
            m.box.add(s.box.x1 + x, s.box.y1 + y); m.box.add(s.box.x2 + x, s.box.y2 + y);
        }
        p.own.add(m.box);
        p.items.push_back(m);
    };
    if (rep && !rep->regular) for (auto& q : rep->offs) { m.ox = ox + (double)q.x; m.oy = oy + (double)q.y; push(); }
    else {
        if (rep) m.l = {rep->cols, rep->rows, (double)rep->dx, (double)rep->dy, (double)rep->rdx, (double)rep->rdy};
        push();
    }
    p.shapes.push_back(std::move(s));
}

void orient(std::vector<std::vector<multigon::Cubic>>& rings) {   // exterior +, holes -
    for (size_t i = 0; i < rings.size(); ++i) {
        auto& r = rings[i];
        if ((multigon::area2(r) >= 0) == (i == 0)) continue;
        std::reverse(r.begin(), r.end());
        for (auto& c : r) { std::reverse(c.x, c.x + 4); std::reverse(c.y, c.y + 4); }
    }
}

Shape polygon(const std::vector<LdbPoint>& v) {
    Shape s;
    std::vector<multigon::Cubic> r;
    for (size_t i = 0; i < v.size(); ++i) {
        const LdbPoint a = v[i], b = v[(i + 1) % v.size()];
        s.box.add((double)a.x, (double)a.y);
        if (a.x == b.x && a.y == b.y) continue;
        const double x = (double)a.x, y = (double)a.y, u = (double)b.x, w = (double)b.y;
        r.push_back({{x, x, u, u}, {y, y, w, w}, true});
    }
    s.rings.push_back(std::move(r));
    orient(s.rings);
    return s;
}

Shape rectangle(double x1, double y1, double x2, double y2) { Shape s; s.box.add(x1, y1); s.box.add(x2, y2); return s; }

void read_cell(LdbCell& c, Cell& C) {
    for (auto& e : c.curves) {
        const int k = layer_key(e.layer, e.datatype);
        Shape s;
        for (auto& p : e.shape.perimeters) {
            std::vector<multigon::Cubic> r;
            multigon::cubics(p, r);
            if (s.rings.empty()) { const multigon::Box b = multigon::bounds(r); s.box.add(b.x1, b.y1); s.box.add(b.x2, b.y2); }
            p.rep.for_each([&](int64_t x, int64_t y) {
                s.rings.push_back(r);
                for (auto& q : s.rings.back()) for (int i = 0; i < 4; ++i) { q.x[i] += (double)(p.dx + x); q.y[i] += (double)(p.dy + y); }
            });
        }
        orient(s.rings);
        add_item(C.part[k], std::move(s), (double)e.x, (double)e.y, &e.rep);
    }
    std::vector<std::vector<LdbPoint>> outl;
    for (auto& p : c.polys) {
        const int k = layer_key(p.layer, p.datatype);
        if (k < 0 || p.pts.empty()) continue;
        outl.clear();
        if (p.kind == 1) ldbflat::path_outline(p, outl); else outl.push_back(p.pts);
        for (auto& o : outl) add_item(C.part[k], polygon(o), 0, 0, nullptr);
    }
    if (c.polys.empty() || c.polys_extra) {
        std::vector<LdbBoxElem> decoded;
        const std::vector<LdbBoxElem>* boxes = &c.boxes;
        if (c.boxes.empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)) { decoded = ldb_load_boxes_on_demand(c); boxes = &decoded; }
        for (auto& b : *boxes) {
            const int k = layer_key(b.layer, b.datatype);
            if (k >= 0 && (b.kind == 2 || c.polys.empty()))
                add_item(C.part[k], rectangle((double)b.x1, (double)b.y1, (double)b.x2, (double)b.y2), 0, 0, nullptr);
        }
    }
}

void bounds_of(int c) {
    Cell& C = M->cells[(size_t)c];
    if (C.state) return;                                 // done, or a loop
    C.state = 1;
    for (auto& kv : C.part) kv.second.all.add(kv.second.own);
    for (auto& r : C.refs) {
        bounds_of(r.cell);
        for (auto& kv : M->cells[(size_t)r.cell].part) {
            const Box b = map_box(r.t, kv.second.all);
            Box& a = C.part[kv.first].all;
            if (!kv.second.all.ok()) continue;
            for (double i : {0.0, (double)(r.l.cols - 1)}) for (double j : {0.0, (double)(r.l.rows - 1)}) {
                const double x = i * r.l.dx + j * r.l.rdx, y = i * r.l.dy + j * r.l.rdy;
                a.add(b.x1 + x, b.y1 + y); a.add(b.x2 + x, b.y2 + y);
            }
        }
    }
}
}  // namespace

// Read a layout for its polygons.  Returns the number of layers to draw from here (those with a shape that is not
// a set of rectangles), 0 when there is none, -1 with a message in err when the file was not read.
extern "C" int viewer_curves_open(const char* path, char* err, int errn) {
    err[0] = 0;
    const char* e = std::getenv("MAGVIEWER_POLYGONS");
    if (e && *e == '0') return 0;
    FILE* fp = std::fopen(path, "rb");
    if (!fp) return 0;
    unsigned char head[32];
    const size_t n = std::fread(head, 1, sizeof head, fp);
    std::fclose(fp);
    const bool curves = oasis_codec::magic_length(head, n) > sizeof oasis_codec::kMagic - 1;
    struct stat st;
    if (!(e && *e) && !curves && ::stat(path, &st) == 0 && st.st_size > (32 << 20)) {
        std::snprintf(err, (size_t)errn, "file above 32 MB: slanted shapes are drawn as thin boxes (MAGVIEWER_POLYGONS=1 for polygons)");
        return -1;
    }
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_SHAPES | LDB_OPEN_CURVES;
    char msg[400] = "";
    ldb_file_t* h = ldb_open_opts(path, &o, msg, sizeof msg);
    if (!h) { std::snprintf(err, (size_t)errn, "%s", msg); return -1; }
    LdbFile* f = (LdbFile*)h;
    std::set<std::pair<int, int>> use = f->approx_layers;
    for (auto& c : f->cells) for (auto& q : c.curves) use.insert({q.layer, q.datatype});
    delete M; M = nullptr;
    if (!use.empty()) {
        M = new Model();
        for (auto& q : use) { M->layers.emplace_back(); M->layers.back().layer = q.first; M->layers.back().dt = q.second; }
        M->cells.resize(f->cells.size());
        for (size_t i = 0; i < f->cells.size(); ++i) M->name[f->cells[i].name] = (int)i;
        for (size_t i = 0; i < f->cells.size(); ++i) {
            read_cell(f->cells[i], M->cells[i]);
            for (auto& r : f->cells[i].instances) {
                auto it = M->name.find(r.ref_name);
                if (it == M->name.end()) continue;
                Ref q; q.cell = it->second; q.t = ldbflat::from_placement(r.tr);
                q.l = {std::max<int64_t>(1, r.tr.cols), std::max<int64_t>(1, r.tr.rows), (double)r.tr.dx, (double)r.tr.dy, (double)r.tr.row_dx, (double)r.tr.row_dy};
                M->cells[i].refs.push_back(q);
            }
        }
        for (size_t i = 0; i < M->cells.size(); ++i) bounds_of((int)i);
        for (auto& c : M->cells) for (auto& kv : c.part) {
            Part& p = kv.second;
            p.tree.build((int)p.items.size(), [&](int i) { return p.items[(size_t)i].box; });
        }
    }
    ldb_close(h);
    return M ? (int)M->layers.size() : 0;
}

// What to show: a cell, or "" for all cells that nobody places; depth of the hierarchy below it, < 0: all.
extern "C" void viewer_curves_root(const char* cell, int depth) {
    roots.clear();
    if (!M) return;
    max_depth = depth < 0 ? 1 << 20 : depth;
    auto it = M->name.find(cell);
    if (it != M->name.end()) { roots.push_back(it->second); return; }
    std::vector<char> placed(M->cells.size(), 0);
    for (auto& c : M->cells) for (auto& r : c.refs) placed[(size_t)r.cell] = 1;
    for (size_t i = 0; i < placed.size(); ++i) if (!placed[i]) roots.push_back((int)i);
}

extern "C" int viewer_curves_slot(int layer, int dt) { return M ? layer_key(layer, dt) : -1; }

// Prepare a layer for a view, px: dbu per pixel.  Returns its triangles.  Different layers at the same time are fine.
extern "C" int viewer_curves_query(int slot, double x1, double y1, double x2, double y2, double px) {
    if (!M || slot < 0 || slot >= (int)M->layers.size()) return 0;
    Layer& L = M->layers[(size_t)slot];
    Box v; v.add(x1, y1); v.add(x2, y2);
    L.view = v;
    const size_t budget = 40000000;                      // coordinates; cells become boxes earlier when it is exceeded
    for (double cell_px = 2; ; cell_px *= 2) {
        L.tri.clear(); L.seg.clear();
        Query q{L, slot, px, v, cell_px, budget, v, {}, {}, {}, {}, {}};
        const double m = std::max(v.size(), 16 * px);
        q.clip.x1 -= m; q.clip.y1 -= m; q.clip.x2 += m; q.clip.y2 += m;
        for (int r : roots) q.cell(r, Affine(), max_depth);
        L.full = q.over();
        if (!L.full || cell_px > 1000) break;
    }
    return (int)(L.tri.size() / 6);
}

extern "C" void viewer_curves_draw(int slot, float r, float g, float b, float a, int outline) {
    if (!M || slot < 0 || slot >= (int)M->layers.size()) return;
    Layer& L = M->layers[(size_t)slot];
    viewer_gfx_set_color(r, g, b, a);
    viewer_gfx_fill_winding(L.tri.data(), (int)(L.tri.size() / 6), L.view.x1, L.view.y1, L.view.x2, L.view.y2);
    if (!outline) return;
    viewer_gfx_set_color(0.6f * r, 0.6f * g, 0.6f * b, 1.0f);
    viewer_gfx_draw_segments(L.seg.data(), (int)(L.seg.size() / 4));
}

extern "C" int viewer_curves_full(int slot) { return M && slot >= 0 && slot < (int)M->layers.size() && M->layers[(size_t)slot].full; }
