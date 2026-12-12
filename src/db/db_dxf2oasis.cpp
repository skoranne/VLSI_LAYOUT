// File   : db_dxf2oasis.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Lossless DXF -> OASIS data lake (schema: DXF_OASIS_SCHEMA.md, dxf_oasis_schema.hpp).
//          db_oasis2dxf gives back the DXF byte for byte; ordinary OASIS tools see
//            L/D (layer map, as `decl design d = f.dxf`)  the region of each DXF layer
//                 (nesting rule, flattened through INSERTs, holes keyholed), in the model cell;
//            10000+k / 0..3                              the drawing of DXF layer k: entity
//                 outlines (zero-width paths), texts, points, other entities, per BLOCK cell,
//                 with INSERT / DIMENSION as OASIS placements (any angle, magnification,
//                 mirror, arrays).
//
//   db_dxf2oasis IN.dxf OUT.oas [--tol dbu] [--dbu um] [--unit um] [--layermap f] [--no-region]
//                [--cblock-mb N]
// stdout: summary plus "LAYER name -> L/D" lines (as db_dxf2oas, for kl_dxf_check.py).
#include "dxf_model.hpp"
#include "dxf_oasis_schema.hpp"
#include "dxf_reader.hpp"
#include "keyhole.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <vector>

extern "C" void* ldb_dxf_load(const char*, double, double, double, const char*, char*, size_t);
extern "C" int ldb_dxf_nlayers(void*);
extern "C" void ldb_dxf_layer(void*, int, int*, int*, char*, size_t);
extern "C" void ldb_polys_free(void*);

using oasis_writer::PropValue;
typedef std::vector<PropValue> PV;

namespace {

constexpr double PI = 3.14159265358979323846;

PropValue U(uint64_t v) { return PropValue::uint_(v); }
PropValue R(double v) { return PropValue::real(v); }
// string values, long ones split into "@C " continuations
void S(PV& v, const std::string& s) { for (auto& c : dos::split_long(s)) v.push_back(PropValue::str(c)); }

std::string upper(std::string s) { for (auto& c : s) c = (char)std::toupper((unsigned char)c); return s; }

// OASIS n-string cell name: bytes outside 0x21..0x7E and '%' as %XX
std::string mangle(const std::string& s) {
    std::string o;
    for (unsigned char c : s) {
        if (c > 0x20 && c < 0x7F && c != '%') o += (char)c;
        else { char b[4]; std::snprintf(b, sizeof b, "%%%02X", c); o += b; }
    }
    return o.empty() ? "%00" : o;
}
std::string printable(const std::string& s) {
    std::string o;
    for (unsigned char c : s) o += (c >= 0x20 && c < 0x7F) ? (char)c : '?';
    return o;
}
double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

struct Rec {   // first values of the entity's own record
    std::map<int, std::string> g;
    double d(int c, double def) const { auto it = g.find(c); return it == g.end() ? def : num(it->second); }
    std::string s(int c, const std::string& def = "") const { auto it = g.find(c); return it == g.end() ? def : dxfm::trim(it->second); }
    bool has(int c) const { return g.count(c) != 0; }
};

struct CellInfo {
    std::string name;            // mangled, unique
    int item = -1, block = -1;   // DXF_BLOCK (item < 0: synthetic)
    double bx = 0, by = 0;       // base point (drawing units)
    std::string role;            // synthetic: "MODEL" / "PAPER"
    // entities: (item, block#, entity index, pointer to entity)
    std::vector<std::tuple<int, int, int, const dxfm::Entity*>> ents;
};

}  // namespace

int main(int argc, char** argv) {
    std::string in, out, lmap;
    double tol = 1.0, dbu = 0.001, unit = 0;
    bool region = true;
    size_t cblock = 4u << 20;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() { if (i + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", a.c_str()); std::exit(2); } return std::string(argv[++i]); };
        if (a == "--tol") tol = std::atof(val().c_str());
        else if (a == "--dbu") dbu = std::atof(val().c_str());
        else if (a == "--unit") unit = std::atof(val().c_str());
        else if (a == "--layermap") lmap = val();
        else if (a == "--no-region") region = false;
        else if (a == "--cblock-mb") cblock = (size_t)(std::atof(val().c_str()) * 1048576.0);
        else if (in.empty()) in = a;
        else if (out.empty()) out = a;
        else { std::fprintf(stderr, "unknown argument %s\n", a.c_str()); return 2; }
    }
    if (in.empty() || out.empty()) {
        std::fprintf(stderr, "usage: db_dxf2oasis IN.dxf OUT.oas [--tol dbu] [--dbu um] [--unit um] [--layermap f] "
                             "[--no-region] [--cblock-mb N]\n");
        return 2;
    }
    dxfm::File F;
    std::string err;
    if (!dxfm::load(in, F, err)) { std::fprintf(stderr, "db_dxf2oasis: %s: %s\n", in.c_str(), err.c_str()); return 1; }

    // ---- units and the region view (the reader the CTR path uses)
    dxf::Options o;
    o.tol_dbu = tol; o.dbu_um = dbu; o.unit_um = unit;
    dxf::Drawing D;
    bool have_region = region && dxf::read(in, o, D, err);
    if (region && !have_region) std::printf("WARNING region view skipped: %s\n", err.c_str());
    double scale = have_region ? D.scale : (unit > 0 ? unit : 1.0) / dbu;
    double unit_um = have_region ? D.unit_um : (unit > 0 ? unit : 1.0);
    if (!have_region && unit <= 0) {   // units still come from $INSUNITS
        dxf::Drawing D0; dxf::Options o0 = o; std::string e0;
        if (dxf::read(in, o0, D0, e0)) { scale = D0.scale; unit_um = D0.unit_um; }
    }

    // ---- layers: region numbers as ldb_dxf_load, drawing layers 10000+k for every name
    std::map<std::string, std::pair<int, int>> rl;
    if (have_region) {
        char e[512] = {0};
        void* h = ldb_dxf_load(in.c_str(), tol, dbu, unit, lmap.c_str(), e, sizeof e);
        if (!h) { std::fprintf(stderr, "db_dxf2oasis: %s\n", e); return 1; }
        for (int k = 0; k < ldb_dxf_nlayers(h); ++k) {
            int l, d; char nm[4096];
            ldb_dxf_layer(h, k, &l, &d, nm, sizeof nm);
            rl[nm] = {l, d};
        }
        ldb_polys_free(h);
    }
    std::set<std::string> names;
    for (auto& kv : rl) names.insert(kv.first);
    auto ent_layer = [&](const dxfm::Entity& e) {
        for (size_t k = e.lo + 1; k < e.hi && F.p[k].code != 0; ++k)
            if (F.p[k].code == 8) return dxfm::trim(F.p[k].val);
        return std::string("0");
    };
    for (auto& S0 : F.secs) {
        for (auto& b : S0.blocks) for (auto& e : b.ents) names.insert(ent_layer(e));
        for (auto& e : S0.ents) names.insert(ent_layer(e));
    }
    std::map<std::string, int> dl;
    { int k = 0; for (auto& nm : names) dl[nm] = dxos::kDrawBase + k++; }

    // ---- cells: one per BLOCK; ENTITIES go to the model / paper space block
    std::vector<CellInfo> cells;
    std::map<std::string, int> by_name, by_upper;
    std::set<std::string> used;
    auto unique = [&](std::string m) {
        std::string b = m;
        for (int k = 2; used.count(m); ++k) m = b + "$" + std::to_string(k);
        used.insert(m);
        return m;
    };
    size_t nents = 0, nblocks = 0;
    for (size_t it = 0; it < F.items.size(); ++it) {
        if (F.items[it].kind != dxfm::Item::SECTION) continue;
        const dxfm::Section& S0 = F.secs[(size_t)F.items[it].sec];
        if (S0.kind != dxfm::Section::BLOCKS) continue;
        for (size_t b = 0; b < S0.blocks.size(); ++b) {
            const dxfm::Block& B = S0.blocks[b];
            CellInfo c;
            c.name = unique(mangle(B.name));
            c.item = (int)it; c.block = (int)b; c.bx = B.bx; c.by = B.by;
            for (size_t k = 0; k < B.ents.size(); ++k) c.ents.emplace_back((int)it, (int)b, (int)k, &B.ents[k]);
            nents += B.ents.size();
            ++nblocks;
            int id = (int)cells.size();
            by_name.emplace(B.name, id);
            by_upper.emplace(upper(B.name), id);
            cells.push_back(std::move(c));
        }
    }
    auto space = [&](bool paper) {
        const char* a = paper ? "*PAPER_SPACE" : "*MODEL_SPACE";
        const char* b = paper ? "$PAPER_SPACE" : "$MODEL_SPACE";
        auto f = by_upper.find(a);
        if (f == by_upper.end()) f = by_upper.find(b);
        if (f != by_upper.end()) return f->second;
        CellInfo c;
        c.name = unique(paper ? "*Paper_Space" : "*Model_Space");
        c.role = paper ? "PAPER" : "MODEL";
        cells.push_back(std::move(c));
        int id = (int)cells.size() - 1;
        by_upper.emplace(a, id);
        return id;
    };
    int model = -1;
    for (size_t it = 0; it < F.items.size(); ++it) {
        if (F.items[it].kind != dxfm::Item::SECTION) continue;
        const dxfm::Section& S0 = F.secs[(size_t)F.items[it].sec];
        if (S0.kind != dxfm::Section::ENTITIES) continue;
        for (size_t k = 0; k < S0.ents.size(); ++k) {
            int c = space(S0.ents[k].paper);
            cells[(size_t)c].ents.emplace_back((int)it, 0, (int)k, &S0.ents[k]);
        }
        nents += S0.ents.size();
    }
    if (have_region) model = space(false);
    auto find_block = [&](const std::string& nm) {
        auto f = by_name.find(nm);
        if (f != by_name.end()) return f->second;
        auto g = by_upper.find(upper(nm));
        return g == by_upper.end() ? -1 : g->second;
    };
    // placement edges allowed only where they keep the cell graph acyclic
    std::vector<std::vector<int>> kids(cells.size());
    for (size_t c = 0; c < cells.size(); ++c)
        for (auto& t : cells[c].ents) {
            const dxfm::Entity* e = std::get<3>(t);
            if (e->type != "INSERT" && e->type != "DIMENSION") continue;
            for (size_t k = e->lo + 1; k < e->hi && F.p[k].code != 0; ++k)
                if (F.p[k].code == 2) { int b = find_block(dxfm::trim(F.p[k].val)); if (b >= 0) kids[c].push_back(b); break; }
        }
    std::set<std::pair<int, int>> back;
    {
        std::vector<int> color(cells.size(), 0);
        for (size_t r = 0; r < cells.size(); ++r) {
            if (color[r]) continue;
            std::vector<std::pair<int, size_t>> st{{(int)r, 0}};
            color[r] = 1;
            while (!st.empty()) {
                auto& [u, k] = st.back();
                if (k < kids[(size_t)u].size()) {
                    int v = kids[(size_t)u][k++];
                    if (color[(size_t)v] == 1) back.insert({u, v});
                    else if (color[(size_t)v] == 0) { color[(size_t)v] = 1; st.push_back({v, 0}); }
                } else { color[(size_t)u] = 2; st.pop_back(); }
            }
        }
    }

    // ---- write
    oasis_writer::Writer w;
    oasis_writer::Options wo;
    wo.unit = 1.0 / dbu;
    wo.cblock_bytes = cblock;
    if (!w.open(out, wo)) { std::fprintf(stderr, "db_dxf2oasis: %s\n", w.error().c_str()); return 1; }
    {
        PV g{U(dxos::kSchemaVersion), PropValue::str(dxos::kWriter), PropValue::str(dxos::kWriterVersion), R(unit_um), R(dbu),
             R(tol), U(F.items.size()), U(nents), U(nblocks)};
        w.file_property(dxos::P_GLOBAL, g);
        std::string lm;
        for (auto& nm : names) {
            auto r = rl.find(nm);
            lm += nm + "\t" + (r == rl.end() ? std::string("-") : std::to_string(r->second.first) + " " + std::to_string(r->second.second)) +
                  "\t" + std::to_string(dl[nm]) + "\n";
        }
        PV v; S(v, lm);
        w.file_property(dxos::P_LAYERS, v);
        for (size_t it = 0; it < F.items.size(); ++it) {
            const dxfm::Item& I = F.items[it];
            PV p{U(it)};
            if (I.kind == dxfm::Item::RAW) { p.push_back(PropValue::str("RAW")); S(p, F.slice(I.lo, I.hi)); }
            else {
                const dxfm::Section& S0 = F.secs[(size_t)I.sec];
                if (S0.kind == dxfm::Section::GENERIC) {
                    p.push_back(PropValue::str("SECTION")); p.push_back(PropValue::str(S0.name)); S(p, F.slice(S0.lo, S0.hi));
                } else {
                    p.push_back(PropValue::str(S0.kind == dxfm::Section::BLOCKS ? "BLOCKS" : "ENTITIES"));
                    p.push_back(PropValue::str(S0.name));
                    S(p, F.slice(S0.lo, S0.head_hi));
                    S(p, F.slice(S0.foot_lo, S0.hi));
                    p.push_back(U(S0.kind == dxfm::Section::BLOCKS ? S0.blocks.size() : S0.ents.size()));
                }
            }
            w.file_property(dxos::P_ITEM, p);
        }
        if (F.end < F.bytes.size()) { PV t; S(t, "T" + F.tail()); w.file_property(dxos::P_TAIL, t); }
    }
    for (auto& nm : names) {
        auto r = rl.find(nm);
        std::string n = printable(nm);
        for (auto& ch : n) if (ch == ' ') ch = '_';
        if (r != rl.end()) w.layer_name(n, (uint64_t)r->second.first, (uint64_t)r->second.second);
        int L = dl[nm];
        w.layer_name(n + ".OUTLINE", (uint64_t)L, dxos::DT_OUTLINE);
        w.layer_name(n + ".TEXT", (uint64_t)L, dxos::DT_TEXT, true);
        w.layer_name(n + ".POINT", (uint64_t)L, dxos::DT_POINT, true);
        w.layer_name(n + ".OTHER", (uint64_t)L, dxos::DT_OTHER, true);
    }

    auto count = [&]() {
        const auto& s = w.stats();
        return s.rectangles + s.polygons + s.trapezoids + s.ctrapezoids + s.paths + s.circles + s.texts + s.placements;
    };
    uint64_t views = 0, carriers_text = 0, placements = 0;
    std::vector<oasis_writer::Pt> pts;
    for (size_t c = 0; c < cells.size(); ++c) {
        CellInfo& C = cells[c];
        w.begin_cell(C.name);
        if (C.item >= 0) {
            const dxfm::Block& B = F.secs[(size_t)F.items[(size_t)C.item].sec].blocks[(size_t)C.block];
            PV p{U((uint64_t)C.item), U((uint64_t)C.block)};
            S(p, F.slice(B.hlo, B.hhi));
            S(p, F.slice(B.elo, B.ehi));
            w.property(dxos::P_BLOCK, p);
        } else {
            w.property(dxos::P_SYNTH, {PropValue::str(C.role)});
        }
        auto X = [&](double x) { return (int64_t)std::llround((x - C.bx) * scale); };
        auto Y = [&](double y) { return (int64_t)std::llround((y - C.by) * scale); };
        for (auto& t : C.ents) {
            const dxfm::Entity& e = *std::get<3>(t);
            Rec r;
            for (size_t k = e.lo + 1; k < e.hi && F.p[k].code != 0; ++k) r.g.emplace(F.p[k].code, F.p[k].val);
            std::string layer = r.s(8, "0");
            int L = dl[layer];
            bool flip = r.d(230, 1) < 0;
            bool planar = std::fabs(r.d(210, 0)) < 1e-12 && std::fabs(r.d(220, 0)) < 1e-12;
            double fx = flip ? -1 : 1;
            uint64_t before = count();
            bool carried = false;
            auto carry = [&]() {   // DXF_ENT on the first element written for the entity
                if (carried) return;
                if (count() == before) {
                    std::string ty = printable(e.type);
                    w.text((uint64_t)L, dxos::DT_OTHER, X(fx * r.d(10, 0)), Y(r.d(20, 0)), ty.empty() ? "?" : ty);
                    ++carriers_text;
                }
                PV p{U((uint64_t)std::get<0>(t)), U((uint64_t)std::get<1>(t)), U((uint64_t)std::get<2>(t))};
                S(p, F.slice(e.lo, e.hi));
                w.property(dxos::P_ENT, p);
                carried = true;
            };
            auto path = [&](const std::vector<dxf::Vec>& v, bool closed) {
                pts.clear();
                for (auto& q : v) {
                    oasis_writer::Pt P{X(q.x), Y(q.y)};
                    if (pts.empty() || pts.back().x != P.x || pts.back().y != P.y) pts.push_back(P);
                }
                if (closed && pts.size() > 1 && !(pts.front().x == pts.back().x && pts.front().y == pts.back().y)) pts.push_back(pts.front());
                if (pts.size() < 2) return;
                uint64_t b0 = count();
                w.path((uint64_t)L, dxos::DT_OUTLINE, pts.data(), pts.size(), 0, 0, 0);
                if (count() > b0) { ++views; if (!carried) carry(); }
            };
            const std::string& ty = e.type;
            if ((ty == "INSERT" || ty == "DIMENSION") && planar) {
                int b = find_block(r.s(2));
                if (b >= 0 && !back.count({(int)c, b})) {
                    const CellInfo& K = cells[(size_t)b];
                    oasis_writer::Transform T;
                    oasis_writer::Repetition rep;
                    bool ok = true, arr = false;
                    if (ty == "DIMENSION") {   // anonymous block drawn in WCS
                        T.x = X(K.bx); T.y = Y(K.by);
                    } else {
                        double px = fx * r.d(10, 0), py = r.d(20, 0), rot = fx * r.d(50, 0);
                        double sx = fx * r.d(41, 1), sy = r.d(42, 1);
                        double m = std::fabs(sx);
                        if (m == 0 || std::fabs(std::fabs(sy) - m) > 1e-12 * m) ok = false;
                        double ang = rot + (sx < 0 ? 180.0 : 0.0);
                        T.mirror = (sx < 0) != (sy < 0);
                        ang = std::fmod(ang, 360.0);
                        if (ang < 0) ang += 360.0;
                        T.angle = ang; T.mag = m; T.x = X(px); T.y = Y(py);
                        int nc = std::max(1, (int)r.d(70, 1)), nr = std::max(1, (int)r.d(71, 1));
                        if (nc * (int64_t)nr > 1) {
                            double cs = r.d(44, 0), rs = r.d(45, 0), a = r.d(50, 0) * PI / 180;
                            auto vec = [&](double ux, double uy, int64_t& ox, int64_t& oy) {
                                double vx = std::cos(a) * ux - std::sin(a) * uy, vy = std::sin(a) * ux + std::cos(a) * uy;
                                ox = (int64_t)std::llround(fx * vx * scale); oy = (int64_t)std::llround(vy * scale);
                            };
                            rep.regular = true; rep.cols = nc; rep.rows = nr;
                            vec(cs, 0, rep.dx, rep.dy);
                            vec(0, rs, rep.rdx, rep.rdy);
                            arr = true;
                        }
                    }
                    if (ok) {
                        w.placement(K.name, T, arr ? &rep : nullptr);
                        ++placements; ++views;
                        carry();
                    }
                }
                // attribute texts of an INSERT
                for (size_t k = e.lo; k < e.hi; ++k) {
                    if (k == e.lo || F.p[k].code != 0 || dxfm::trim(F.p[k].val) != "ATTRIB") continue;
                    Rec a;
                    for (size_t j = k + 1; j < e.hi && F.p[j].code != 0; ++j) a.g.emplace(F.p[j].code, F.p[j].val);
                    std::string s = printable(a.s(1));
                    double ax = (a.d(230, 1) < 0 ? -1 : 1) * a.d(10, 0);
                    w.text((uint64_t)dl[a.s(8, layer)], dxos::DT_TEXT, X(ax), Y(a.d(20, 0)), s.empty() ? "ATTRIB" : s);
                    ++views;
                    carry();
                }
            } else if (ty == "TEXT" || ty == "MTEXT" || ty == "ATTDEF" || ty == "ATTRIB") {
                std::string s;
                if (ty == "MTEXT") {
                    for (size_t k = e.lo + 1; k < e.hi && F.p[k].code != 0; ++k)
                        if (F.p[k].code == 3) s += F.p[k].val;
                    s += r.s(1);
                } else {
                    s = r.s(1);
                }
                double x = r.d(10, 0), y = r.d(20, 0);
                if (ty != "MTEXT" && (r.d(72, 0) != 0 || r.d(74, 0) != 0 || r.d(73, 0) != 0) && r.has(11)) { x = r.d(11, 0); y = r.d(21, 0); }
                if (ty != "MTEXT") x *= fx;
                s = printable(s);
                w.text((uint64_t)L, dxos::DT_TEXT, X(x), Y(y), s.empty() ? ty : s);
                ++views;
                carry();
            } else if (ty == "POINT") {
                w.text((uint64_t)L, dxos::DT_POINT, X(fx * r.d(10, 0)), Y(r.d(20, 0)), ".");
                ++views;
                carry();
            } else if (ty == "3DFACE") {
                std::vector<dxf::Vec> v;
                for (int k = 0; k < 4; ++k) v.push_back({r.d(10 + k, 0), r.d(20 + k, 0)});
                path(v, true);
            } else {
                dxf::EntityView V;
                dxf::view_entity(F.pairs(e.lo, e.hi), tol / scale, V);
                for (auto& v : V.closed) path(v, true);
                for (auto& v : V.open) path(v, false);
            }
            carry();
        }
        if ((int)c == model && have_region) {   // the region, as the CTR path sees it
            for (auto& nm : D.layers) {
                auto p = rl[nm];
                std::vector<keyhole::Ring> rings, done;
                for (auto& Lp : D.loops) {
                    if (Lp.layer != nm) continue;
                    keyhole::Ring q;
                    for (size_t k = 0; k < Lp.xs.size(); ++k)
                        q.push_back({Lp.xs[k] - (int64_t)std::llround(C.bx * scale), Lp.ys[k] - (int64_t)std::llround(C.by * scale)});
                    if (Lp.solid_add) done.push_back(std::move(q)); else rings.push_back(std::move(q));
                }
                std::vector<keyhole::Ring> kh;
                std::string ke;
                if (!keyhole::cut(rings, kh, nullptr, &ke)) std::printf("WARNING layer %s: %s\n", nm.c_str(), ke.c_str());
                for (auto& q : kh) done.push_back(std::move(q));
                for (auto& q : done) {
                    pts.clear();
                    for (auto& z : q) pts.push_back({z.x, z.y});
                    w.polygon((uint64_t)p.first, (uint64_t)p.second, pts.data(), pts.size());
                }
            }
        }
        w.end_cell();
    }
    if (!w.close()) { std::fprintf(stderr, "db_dxf2oasis: %s\n", w.error().c_str()); return 1; }
    std::printf("DXF2OASIS %s -> %s items=%zu sections=%zu blocks=%zu entities=%zu cells=%zu placements=%llu views=%llu "
                "text_carriers=%llu bytes_in=%zu unit=%.9g um dbu=%.9g um\n",
                in.c_str(), out.c_str(), F.items.size(), F.secs.size(), nblocks, nents, cells.size(),
                (unsigned long long)placements, (unsigned long long)views, (unsigned long long)carriers_text, F.bytes.size(),
                unit_um, dbu);
    for (auto& kv : rl) std::printf("LAYER %s -> %d/%d\n", kv.first.c_str(), kv.second.first, kv.second.second);
    return 0;
}
