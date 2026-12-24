// File   : iso_cells.cpp
// Purpose: `decl isodesign d = REACH file`: a hierarchical layout reduced to one copy of everything
//          that is repeated in isolation, and results on it expanded to the whole layout again.
//
// Leaf placements (cells without placements of their own) and the shapes of the other cells are
// looked at in top coordinates.  A leaf placement is isolated when, grown by REACH, its bounding box
// touches no other leaf placement and no other shape, and no shape covers it.  All isolated placements
// of one cell in one orientation (a class) then have the same surroundings, nothing, so an
// operation that looks no further than REACH gives the same result in each, up to an integer
// translation; Booleans, sizing and snap rounding commute with those.  The reduced file has the
// first placement of every class at its place in the chip, every placement that is not isolated, and
// the other shapes.  It is a subset of the layout, in the same coordinates.
//
// Expanding a result: what lies within REACH/2 of a class representative belongs to the class and is
// written as a cell placed wherever the class is; the rest is written as it is.  A result that
// crosses that line, or comes that close to any repeated cell, may differ between copies: an error.
#include "layoutdb.h"
#include "layoutdb_hier.h"
#include "layoutdb_internal.hpp"
#include "ldb_guard.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

using oasis_writer::Pt;

struct Box { int64_t x1, y1, x2, y2; };
struct Turn {                                            // p -> R^q M^m p + (x, y)
    int q = 0; bool m = false; int64_t x = 0, y = 0;
    Pt at(int64_t px, int64_t py) const {
        if (m) py = -py;
        switch (q) {
            case 0: return {px + x, py + y};
            case 1: return {-py + x, px + y};
            case 2: return {-px + x, -py + y};
            default: return {py + x, -px + y};
        }
    }
    Turn operator*(const Turn& o) const {                // this after o
        const Pt t = at(o.x, o.y);
        return Turn{(q + (m ? 4 - o.q : o.q)) % 4, m != o.m, t.x, t.y};
    }
    Box box(const Box& b) const {
        const Pt a = at(b.x1, b.y1), c = at(b.x2, b.y2);
        return {std::min(a.x, c.x), std::min(a.y, c.y), std::max(a.x, c.x), std::max(a.y, c.y)};
    }
};
struct Poly { int layer, dt; std::vector<Pt> p; };
struct Leaf { int cell; Turn t; Box b; };
struct Class { int cell; Turn t; Box rep; std::vector<Pt> at; };   // t of the first placement; origins

struct Iso {
    double unit = 1000.0;
    int64_t reach = 0;
    std::vector<std::string> cells;                      // leaf cells
    std::vector<Class> classes;
    int64_t leaves = 0, isolated = 0, shapes = 0;
    std::vector<Leaf> all;                               // the isolated placements, for ldb_iso_expand
};

[[noreturn]] void fail(const std::string& m) { throw std::runtime_error(m); }

// ---- the layout as leaf placements and shapes
struct Walk {
    LdbFile* f;
    std::map<std::string, int> leaf_id;
    std::vector<std::string> leaf_name;
    std::vector<Box> leaf_box;                           // empty: x1 > x2
    std::unordered_map<std::string, std::vector<Poly>> own;   // shapes of cells with placements
    std::vector<Leaf> leaves;
    std::vector<Poly> shapes;
    int depth = 0;

    int leaf(const std::string& n) {
        auto it = leaf_id.find(n);
        if (it != leaf_id.end()) return it->second;
        ldb_extent_t e{};
        Box b{1, 1, 0, 0};
        if (ldb_extent_whole_hier((ldb_file_t*)f, n.c_str(), &e) == 0 && e.valid) b = {e.xmin, e.ymin, e.xmax, e.ymax};
        leaf_name.push_back(n); leaf_box.push_back(b);
        return leaf_id[n] = (int)leaf_name.size() - 1;
    }
    void cell(const std::string& name, const Turn& T) {
        const LdbCell* c = ldb_find_cell_with_libs(f, name);
        if (!c) fail("cell " + name + " is not in the file");
        if (++depth > 64) fail("placements nested deeper than 64, or cyclic, at " + name);
        for (auto& p : own[name]) {
            Poly q{p.layer, p.dt, {}};
            for (auto& v : p.p) q.p.push_back(T.at(v.x, v.y));
            shapes.push_back(std::move(q));
        }
        for (auto& in : c->instances) {
            const LdbTransform& r = in.tr;
            const double a = r.angle_deg / 90.0;
            if (r.mag != 1.0 || a != std::floor(a)) fail("placement of " + in.ref_name + " in " + name + " is magnified or not orthogonal");
            const LdbCell* k = ldb_find_cell_with_libs(f, in.ref_name);
            if (!k) fail("cell " + in.ref_name + " is not in the file");
            const int id = k->instances.empty() ? leaf(in.ref_name) : -1;
            if (id >= 0 && leaf_box[(size_t)id].x1 > leaf_box[(size_t)id].x2) continue;
            Turn t; t.q = (int)(((long long)a % 4 + 4) % 4); t.m = r.mirror_x != 0;
            for (int64_t j = 0; j < std::max<int64_t>(1, r.rows); ++j)
                for (int64_t i = 0; i < std::max<int64_t>(1, r.cols); ++i) {
                    t.x = r.ox + i * r.dx + j * r.row_dx; t.y = r.oy + i * r.dy + j * r.row_dy;
                    const Turn w = T * t;
                    if (id >= 0) leaves.push_back({id, w, w.box(leaf_box[(size_t)id])});
                    else cell(in.ref_name, w);
                }
        }
        --depth;
    }
};

// ---- which placements are not isolated
struct Buckets {
    int64_t x0, y0, size, nx, ny;
    std::vector<int64_t> off;
    std::vector<int32_t> ids;                            // of placements touching the bucket
    int64_t ix(int64_t x) const { return std::min(nx - 1, std::max<int64_t>(0, (x - x0) / size)); }
    int64_t iy(int64_t y) const { return std::min(ny - 1, std::max<int64_t>(0, (y - y0) / size)); }
    explicit Buckets(const std::vector<Leaf>& L) {
        Box b = L[0].b; long double ext = 0;
        for (auto& l : L) {
            b.x1 = std::min(b.x1, l.b.x1); b.y1 = std::min(b.y1, l.b.y1); b.x2 = std::max(b.x2, l.b.x2); b.y2 = std::max(b.y2, l.b.y2);
            ext += (long double)std::max(l.b.x2 - l.b.x1, l.b.y2 - l.b.y1);
        }
        x0 = b.x1; y0 = b.y1;
        size = std::max<int64_t>(1, (int64_t)(ext / (long double)L.size()));
        const long double most = 4.0L * (long double)L.size() + 1024;
        while ((long double)((b.x2 - x0) / size + 1) * (long double)((b.y2 - y0) / size + 1) > most) size += size / 4 + 1;
        nx = (b.x2 - x0) / size + 1; ny = (b.y2 - y0) / size + 1;
        off.assign((size_t)(nx * ny) + 1, 0);
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t i = 0; i < L.size(); ++i)
                over(L[i].b, [&](size_t k) { if (pass) ids[(size_t)off[k]++] = (int32_t)i; else ++off[k + 1]; });
            if (pass) { for (size_t k = off.size() - 1; k > 0; --k) off[k] = off[k - 1]; off[0] = 0; }
            else { for (size_t k = 1; k < off.size(); ++k) off[k] += off[k - 1]; ids.resize((size_t)off.back()); }
        }
    }
    template <class F> void over(const Box& b, F&& fn) const {
        for (int64_t j = iy(b.y1); j <= iy(b.y2); ++j)
            for (int64_t i = ix(b.x1); i <= ix(b.x2); ++i) fn((size_t)(j * nx + i));
    }
    // every placement whose box touches b
    template <class F> void touching(const std::vector<Leaf>& L, const Box& b, F&& fn) const {
        over(b, [&](size_t k) {
            for (int64_t m = off[k]; m < off[k + 1]; ++m) {
                const Box& o = L[(size_t)ids[(size_t)m]].b;
                if (o.x1 <= b.x2 && o.x2 >= b.x1 && o.y1 <= b.y2 && o.y2 >= b.y1) fn(ids[(size_t)m]);
            }
        });
    }
};

Box grown(const Box& b, int64_t d) { return {b.x1 - d, b.y1 - d, b.x2 + d, b.y2 + d}; }

// Does segment a-b meet box o?
bool meets(const Pt& a, const Pt& b, const Box& o) {
    double t0 = 0, t1 = 1;
    auto clip = [&](double d, double lo, double hi) {
        if (d == 0) { if (lo > 0 || hi < 0) t1 = -1; return; }
        t0 = std::max(t0, std::min(lo / d, hi / d)); t1 = std::min(t1, std::max(lo / d, hi / d));
    };
    clip((double)(b.x - a.x), (double)(o.x1 - a.x), (double)(o.x2 - a.x));
    clip((double)(b.y - a.y), (double)(o.y1 - a.y), (double)(o.y2 - a.y));
    return t0 <= t1 + 1e-9;                              // in doubt, yes
}

// Mark the placements that come within `reach` of a shape or are covered by one.
void near_shapes(const std::vector<Leaf>& L, const Buckets& B, const std::vector<Poly>& shapes, int64_t reach, std::vector<char>& bad) {
    if (shapes.empty()) return;
    // placements by the row of their centre, for the covered test
    std::vector<int32_t> order(L.size());
    for (size_t i = 0; i < L.size(); ++i) order[i] = (int32_t)i;
    auto cy = [&](int32_t i) { return L[(size_t)i].b.y1 + L[(size_t)i].b.y2; };   // doubled
    auto cx = [&](int32_t i) { return L[(size_t)i].b.x1 + L[(size_t)i].b.x2; };
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return cy(a) != cy(b) ? cy(a) < cy(b) : cx(a) < cx(b); });
    std::vector<size_t> row;                             // first of each distinct centre row
    for (size_t i = 0; i < order.size(); ++i) if (i == 0 || cy(order[i]) != cy(order[i - 1])) row.push_back(i);
    row.push_back(order.size());
    for (auto& s : shapes) {
        const size_t n = s.p.size();
        std::vector<std::vector<std::pair<double, int>>> cross;      // per row the edges that pass it
        size_t r0 = row.size(), r1 = 0;
        int64_t lo = INT64_MAX, hi = INT64_MIN;
        for (auto& v : s.p) { lo = std::min(lo, 2 * v.y); hi = std::max(hi, 2 * v.y); }
        auto first_row = [&](int64_t y2) {               // first row with centre >= y2
            size_t a = 0, b = row.size() - 1;
            while (a < b) { const size_t m = (a + b) / 2; if (cy(order[row[m]]) >= y2) b = m; else a = m + 1; }
            return a;
        };
        r0 = first_row(lo); r1 = first_row(hi);
        cross.resize(r1 > r0 ? r1 - r0 : 0);
        for (size_t i = 0; i < n; ++i) {
            const Pt a = s.p[i], b = s.p[(i + 1) % n];
            const int64_t span = std::max(std::llabs(b.x - a.x), std::llabs(b.y - a.y));
            const int64_t parts = a.x == b.x || a.y == b.y ? 1 : span / B.size + 1;   // a long diagonal in pieces
            for (int64_t k = 0; k < parts; ++k) {
                const double f0 = (double)k / (double)parts, f1 = (double)(k + 1) / (double)parts;
                const double x0 = (double)a.x + (double)(b.x - a.x) * f0, x1 = (double)a.x + (double)(b.x - a.x) * f1;
                const double y0 = (double)a.y + (double)(b.y - a.y) * f0, y1 = (double)a.y + (double)(b.y - a.y) * f1;
                const Box e{(int64_t)std::floor(std::min(x0, x1)), (int64_t)std::floor(std::min(y0, y1)),
                            (int64_t)std::ceil(std::max(x0, x1)), (int64_t)std::ceil(std::max(y0, y1))};
                B.touching(L, grown(e, reach), [&](int32_t j) { if (!bad[(size_t)j] && meets(a, b, grown(L[(size_t)j].b, reach))) bad[(size_t)j] = 1; });
            }
            if (a.y == b.y) continue;
            const Pt &d = a.y < b.y ? a : b, &u = a.y < b.y ? b : a;
            for (size_t r = std::max(r0, first_row(2 * d.y)); r < r1 && cy(order[row[r]]) < 2 * u.y; ++r)
                cross[r - r0].push_back({(double)(2 * d.x) + (double)(u.x - d.x) * (double)(cy(order[row[r]]) - 2 * d.y) / (double)(u.y - d.y),
                                         a.y < b.y ? 1 : -1});
        }
        // a placement no edge comes near is covered as a whole or not at all: its centre decides
        for (size_t r = r0; r < r1; ++r) {
            auto& c = cross[r - r0];
            std::sort(c.begin(), c.end());
            int w = 0;
            for (size_t k = 0; k + 1 < c.size(); ++k) {
                w += c[k].second;
                if (w == 0) continue;
                auto a = std::lower_bound(order.begin() + (ptrdiff_t)row[r], order.begin() + (ptrdiff_t)row[r + 1], c[k].first,
                                          [&](int32_t i, double x) { return (double)cx(i) < x; });
                for (; a != order.begin() + (ptrdiff_t)row[r + 1] && (double)cx(*a) <= c[k + 1].first; ++a) bad[(size_t)*a] = 1;
            }
        }
    }
}

void place(oasis_writer::Writer& w, const std::string& cell, Turn t, const std::vector<Pt>& at) {
    oasis_writer::Transform T;
    T.angle = 90.0 * t.q; T.mirror = t.m;
    if (at.size() == 1) { T.x = at[0].x; T.y = at[0].y; w.placement(cell, T, nullptr); return; }
    oasis_writer::Repetition rep;
    rep.regular = false; rep.offs = at;
    w.placement(cell, T, &rep);
}

void copy_error(char* err, size_t n, const std::string& m) { if (err && n) std::snprintf(err, n, "%s", m.c_str()); }

}  // namespace

// Reduce `path` to `out`.  info: leaf placements, isolated ones, classes, other shapes.
extern "C" void* ldb_iso_open(const char* path, const char* out, double reach_um, int64_t* info, char* err, size_t errsz) { LDB_API_TRY
    ldb_open_opts_t o{};
    o.flags = LDB_OPEN_SHAPES;                           // exact polygons, not their boxes
    ldb_file_t* fh = ldb_open_opts(path, &o, err, errsz);
    if (!fh) return nullptr;
    std::unique_ptr<ldb_file_t, void (*)(ldb_file_t*)> guard(fh, ldb_close);
    std::unique_ptr<Iso> I(new Iso);
    try {
        Walk W; W.f = (LdbFile*)fh;
        if (!(reach_um >= 0)) fail("the reach is negative");
        I->unit = ldb_dbu_per_micron(fh); if (!(I->unit > 0)) I->unit = 1000.0;
        const int64_t reach = (int64_t)std::ceil(reach_um * I->unit - 1e-6);
        if (ldb_top_cell_count(fh) != 1) fail("the file has " + std::to_string(ldb_top_cell_count(fh)) + " top cells; one is needed");
        std::unordered_map<std::string, bool> inner;
        for (auto& c : W.f->cells) inner[c.name] = !c.instances.empty();
        const std::string top = ldb_top_cell_name(fh, 0);
        inner[top] = true;
        struct Ctx { Walk* W; std::unordered_map<std::string, bool>* inner; } ctx{&W, &inner};
        ldb_iterate_polygons(fh, [](void* ud, const char* cell, int l, int d, int kind, int n, const int64_t* xs, const int64_t* ys) {
            auto* c = (Ctx*)ud;
            if (!(*c->inner)[cell]) return;
            if (kind == 1) fail(std::string("PATH in cell ") + cell + ", which has placements: not supported");
            Poly p{l, d, {}};
            for (int i = 0; i < n; ++i) p.p.push_back({xs[i], ys[i]});
            c->W->own[cell].push_back(std::move(p));
        }, &ctx);
        W.cell(top, Turn());
        if (W.leaves.size() > (size_t)INT32_MAX) fail("more than 2^31 placements");
        std::vector<char> bad(W.leaves.size(), 0);
        if (!W.leaves.empty()) {
            const Buckets B(W.leaves);
            for (size_t i = 0; i < W.leaves.size(); ++i)
                B.touching(W.leaves, grown(W.leaves[i].b, reach), [&](int32_t j) { if ((size_t)j != i) bad[i] = 1; });
            near_shapes(W.leaves, B, W.shapes, reach, bad);
        }
        I->reach = reach; I->cells = W.leaf_name; I->leaves = (int64_t)W.leaves.size(); I->shapes = (int64_t)W.shapes.size();
        std::map<std::pair<int, int>, size_t> id;        // cell, orientation
        std::map<std::pair<int, int>, std::pair<Turn, std::vector<Pt>>> rest;
        for (size_t i = 0; i < W.leaves.size(); ++i) {
            const Leaf& l = W.leaves[i];
            const std::pair<int, int> key{l.cell, l.t.q * 2 + l.t.m};
            if (bad[i]) { auto& r = rest[key]; r.first = l.t; r.second.push_back({l.t.x, l.t.y}); continue; }
            auto it = id.find(key);
            if (it == id.end()) { it = id.emplace(key, I->classes.size()).first; I->classes.push_back({l.cell, l.t, l.b, {}}); }
            I->classes[it->second].at.push_back({l.t.x, l.t.y});
            I->all.push_back(l);
            ++I->isolated;
        }
        oasis_writer::Writer w;
        oasis_writer::Options wo; wo.unit = I->unit;
        if (!w.open(out, wo)) fail(w.error());
        std::string name = "ISO_TOP";
        while (W.leaf_id.count(name)) name += "_";
        w.add_top_cell(name);
        for (size_t c = 0; c < W.leaf_name.size(); ++c) {
            w.begin_cell(W.leaf_name[c]);
            ldb_iterate_polygons_flat_cell(fh, W.leaf_name[c].c_str(), [](void* ud, const char*, int l, int d, int, int n, const int64_t* xs, const int64_t* ys) {
                std::vector<Pt> p;
                for (int i = 0; i < n; ++i) p.push_back({xs[i], ys[i]});
                ((oasis_writer::Writer*)ud)->polygon((uint64_t)l, (uint64_t)d, p.data(), p.size());
            }, &w);
            w.end_cell();
        }
        w.begin_cell(name);
        for (auto& s : W.shapes) w.polygon((uint64_t)s.layer, (uint64_t)s.dt, s.p.data(), s.p.size());
        for (auto& c : I->classes) place(w, W.leaf_name[(size_t)c.cell], c.t, {c.at[0]});
        for (auto& r : rest) place(w, W.leaf_name[(size_t)r.first.first], r.second.first, r.second.second);
        w.end_cell();
        if (!w.close()) fail(w.error());
        info[0] = I->leaves; info[1] = I->isolated; info[2] = (int64_t)I->classes.size(); info[3] = I->shapes;
    } catch (const std::exception& e) {
        copy_error(err, errsz, e.what());
        return nullptr;
    }
    return I.release();
 LDB_API_CATCH_EB(nullptr, err, errsz) }

extern "C" void ldb_iso_free(void* h) { delete (Iso*)h; }

// Expand the result of a layer.  Its geometry: np interior-disjoint pieces (vertices poff[i]..poff[i+1]-1,
// from 1); its connected polygons: nc boxes (x1, y1, x2, y2) with doubled areas.  out: OASIS file, or ""
// for the counts only.  counts: polygons in the reduced layout, polygons in the chip; area2 likewise.
extern "C" int ldb_iso_expand(void* h, int64_t np, const int64_t* poff, const int64_t* xs, const int64_t* ys,
                              int64_t nc, const int64_t* cbox, const int64_t* carea2, const char* out,
                              int layer, int dt, int64_t* counts, double* area2, char* err, size_t errsz) { LDB_API_TRY
    const Iso& I = *(const Iso*)h;
    const int64_t half = I.reach / 2;
    auto too_far = [&](int64_t x, int64_t y) {
        copy_error(err, errsz, "a polygon at (" + std::to_string(x) + ", " + std::to_string(y) + ") reaches further than half the "
                   "reach (" + std::to_string(half) + " dbu) out of a repeated cell, or into one; use a larger REACH, or `decl design`");
        return 2;
    };
    std::vector<int32_t> by(I.classes.size());           // by x1, to stop early
    for (size_t k = 0; k < by.size(); ++k) by[k] = (int32_t)k;
    std::sort(by.begin(), by.end(), [&](int32_t a, int32_t b) { return I.classes[(size_t)a].rep.x1 < I.classes[(size_t)b].rep.x1; });
    auto class_of = [&](const Box& b) {                  // the class whose representative has box b, or -1
        for (int32_t c : by) {
            const Box o = grown(I.classes[(size_t)c].rep, half);
            if (o.x1 > b.x1) break;
            if (b.x2 <= o.x2 && b.y1 >= o.y1 && b.y2 <= o.y2) return (int)c;
        }
        return -1;
    };
    std::vector<int32_t> own((size_t)np, -1);
    std::vector<Poly> other;
    for (int64_t i = 0; i < np; ++i) {
        const int64_t a = poff[i] - 1, z = poff[i + 1] - 1;
        Box b{xs[a], ys[a], xs[a], ys[a]};
        for (int64_t k = a; k < z; ++k) { b.x1 = std::min(b.x1, xs[k]); b.x2 = std::max(b.x2, xs[k]); b.y1 = std::min(b.y1, ys[k]); b.y2 = std::max(b.y2, ys[k]); }
        own[(size_t)i] = class_of(b);
        if (own[(size_t)i] >= 0) continue;
        other.push_back({0, 0, {}});
        for (int64_t k = a; k < z; ++k) other.back().p.push_back({xs[k], ys[k]});
    }
    if (!other.empty() && !I.all.empty()) {
        std::vector<char> hit(I.all.size(), 0);
        const Buckets B(I.all);
        near_shapes(I.all, B, other, half, hit);
        for (size_t k = 0; k < hit.size(); ++k) if (hit[k]) return too_far(I.all[k].t.x, I.all[k].t.y);
    }
    counts[0] = nc; counts[1] = 0; area2[0] = area2[1] = 0;
    std::vector<std::vector<int64_t>> list(I.classes.size() + 1);
    for (int64_t i = 0; i < np; ++i) {
        const size_t c = own[(size_t)i] < 0 ? I.classes.size() : (size_t)own[(size_t)i];
        list[c].push_back(i);
    }
    for (int64_t i = 0; i < nc; ++i) {
        const int64_t* q = cbox + 4 * i;
        const int c = class_of({q[0], q[1], q[2], q[3]});
        const int64_t n = c < 0 ? 1 : (int64_t)I.classes[(size_t)c].at.size();
        counts[1] += n; area2[0] += (double)carea2[i]; area2[1] += (double)carea2[i] * (double)n;
    }
    if (!out || !*out) return 0;
    oasis_writer::Writer w;
    oasis_writer::Options wo; wo.unit = I.unit;
    if (!w.open(out, wo)) { copy_error(err, errsz, w.error()); return 1; }
    w.add_top_cell("TOP");
    auto put = [&](const std::vector<int64_t>& l, Pt o) {
        std::vector<Pt> p;
        for (int64_t i : l) {
            p.clear();
            for (int64_t k = poff[i] - 1; k < poff[i + 1] - 1; ++k) p.push_back({xs[k] - o.x, ys[k] - o.y});
            w.polygon((uint64_t)layer, (uint64_t)dt, p.data(), p.size());
        }
    };
    auto name = [&](const Class& c) { return "R" + std::to_string(2 * c.t.q + c.t.m) + "_" + I.cells[(size_t)c.cell]; };
    for (size_t c = 0; c < I.classes.size(); ++c)        // in the orientation of the class: only moved
        if (!list[c].empty()) { w.begin_cell(name(I.classes[c])); put(list[c], I.classes[c].at[0]); w.end_cell(); }
    w.begin_cell("TOP");
    put(list.back(), {0, 0});
    for (size_t c = 0; c < I.classes.size(); ++c) if (!list[c].empty()) place(w, name(I.classes[c]), Turn(), I.classes[c].at);
    w.end_cell();
    if (!w.close()) { copy_error(err, errsz, w.error()); return 1; }
    return 0;
 LDB_API_CATCH_EB(-1, err, errsz) }
