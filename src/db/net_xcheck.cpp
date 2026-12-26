// File   : net_xcheck.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: property cross-check of a DEF2OASIS data lake; see net_xcheck.hpp.
//
// Steps
//  1. Conductors: the LEF ROUTING and CUT layers (from the LEF_ITEM file properties) in stack
//     order; each cut joins the routing layer below and above it. The layer map kept in the
//     file (LEFDEF_LAYERMAP) gives the OASIS layers of each conductor (purposes NET, SPNET, VIA,
//     PIN, FILL); other layers (labels, LEF abstracts, die area, device layers) are not
//     conductors.
//  2. Shapes: every box of the top cell and of everything placed in it (library cells, via
//     cells) on a conductor layer, flattened. A shape gets a net label straight from its
//     properties: DEF_NET (wires, vias, RECT, POLYGON), DEF_DERIVED NET/COPY (the same wire on
//     another map layer, or kept as text), DEF_PIN (pin shapes and pin vias, through the pin's
//     + NET). Library-cell geometry has no label.
//  3. Probes: the LEF PIN shapes of each component (cell <macro>$LEF), placed like the
//     component, labelled with the net the DEF connects that pin to ("( inst pin )", or
//     "( * pin )"). A probe labels the unlabelled cell metal under it. A component whose cell
//     has no geometry (missing GDS) gets its LEF pins as shapes instead.
//  4. Geometric nets (no properties): union-find over shapes that overlap or touch on one
//     conductor, and cuts that overlap (positive area) the metal below or above. Pairs come from
//     a band sweep (horizontal bands, x-sorted active list; a pair is tested in the band where
//     its overlap starts).
//  5. Cross-check:
//       SHORT  a geometric net with labels of two or more nets. A multi-source BFS from the
//              labelled shapes spreads labels over the unlabelled ones; each contact between
//              shapes whose labels differ is reported at the overlap of the two shapes
//              (DIRECT when both carry a net property, THROUGH_UNLABELED otherwise).
//       OPEN   a net whose labels fall into two or more geometric nets: one marker per piece
//              (bounding box of the net's shapes in it) and a GAP marker between the closest
//              points of each piece and the others.
//       PIN_CONFLICT  probes of two nets on one cell shape.
//       UNCONNECTED_PIN  a LEF pin the DEF connects to nothing whose metal touches a net (one
//              marker per pin and net). A cell's metal that no LEF pin reaches inside the cell
//              is an internal node with a label of its own: routing touching it is a SHORT.
#include "net_xcheck.hpp"
#include "ldb_guard.hpp"
#include "def_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <deque>
#include <functional>
#include <memory>
#include <set>
#include <sstream>
#include <unordered_map>

namespace nx {
namespace {

using oasis_writer::PropValue;

int64_t I64(const std::string& s) { return (int64_t)strtoll(s.c_str(), nullptr, 10); }

std::vector<std::string> toks(const std::string& s) {
    std::vector<std::string> v;
    std::istringstream is(s);
    std::string t;
    while (is >> t) v.push_back(t);
    return v;
}

int64_t floordiv(int64_t a, int64_t b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }

// ---- the loaded file ---------------------------------------------------------------------------
struct File {
    LdbFile* f = nullptr;
    ldb_file_t* h = nullptr;
    ~File() { if (h) ldb_close(h); }
};

bool open_lake(const std::string& path, File& F, std::string& err) {
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_PROPERTY;
    F.h = ldb_open_opts(path.c_str(), &o, eb, sizeof eb);
    if (!F.h) { err = std::string("cannot open ") + path + ": " + eb; return false; }
    F.f = (LdbFile*)F.h;
    for (auto& p : F.f->file_properties) dos::join_continuations(p.values);
    for (auto& c : F.f->cells) {
        for (auto& p : c.properties) dos::join_continuations(p.values);
        for (auto& in : c.instances) if (!in.info().propv.empty()) for (auto& pv : in.edit().propv) dos::join_continuations(pv.second);
    }
    return true;
}

// ---- conductors --------------------------------------------------------------------------------
struct Tech {
    std::vector<std::string> name;
    std::vector<char> cut;
    std::vector<int> below, above;                 // cuts: routing conductor below / above (-1 none)
    std::map<std::pair<int, int>, int> ld2c;       // OASIS layer/datatype -> conductor
    std::map<std::string, int> by_name;
    dos::LayerMap map;
};

bool load_tech(LdbFile* f, Tech& T, std::string& err) {
    std::map<std::pair<uint64_t, uint64_t>, const std::string*> items;
    const std::string* maptext = nullptr;
    for (auto& p : f->file_properties) {
        if (p.name == dos::P_LEF_ITEM && p.values.size() >= 3) items[{strtoull(p.values[0].c_str(), nullptr, 10), strtoull(p.values[1].c_str(), nullptr, 10)}] = &p.values[2];
        else if (p.name == "LEFDEF_LAYERMAP" && !p.values.empty()) maptext = &p.values[0];
    }
    if (!maptext) { err = "no LEFDEF_LAYERMAP file property (not a DEF2OASIS file?)"; return false; }
    T.map.parse(*maptext);
    for (auto& kv : items) {
        const std::string& s = *kv.second;
        if (s.compare(0, 6, "LAYER ") != 0) continue;
        auto t = toks(s.substr(0, std::min<size_t>(s.size(), 4096)));
        if (t.size() < 2) continue;
        std::string type;
        for (size_t i = 2; i + 1 < t.size(); ++i) if (t[i] == "TYPE") { type = t[i + 1]; break; }
        if (type != "ROUTING" && type != "CUT") continue;
        if (T.by_name.count(t[1])) continue;
        T.by_name[t[1]] = (int)T.name.size();
        T.name.push_back(t[1]);
        T.cut.push_back(type == "CUT");
    }
    if (T.name.empty()) { err = "no LEF ROUTING / CUT layers in the LEF_ITEM properties"; return false; }
    const int n = (int)T.name.size();
    T.below.assign(n, -1); T.above.assign(n, -1);
    for (int i = 0; i < n; ++i) {
        if (!T.cut[i]) continue;
        for (int j = i - 1; j >= 0; --j) if (!T.cut[j]) { T.below[i] = j; break; }
        for (int j = i + 1; j < n; ++j) if (!T.cut[j]) { T.above[i] = j; break; }
    }
    static const char* purposes[] = {"NET", "SPNET", "VIA", "PIN", "FILL"};
    for (int c = 0; c < n; ++c)
        for (auto pu : purposes) {
            auto* v = T.map.find(T.name[c], pu);
            if (!v) continue;
            for (auto& ld : *v) T.ld2c.emplace(std::make_pair(ld.l, ld.d), c);   // first conductor wins
        }
    return true;
}

// ---- transforms --------------------------------------------------------------------------------
struct FB { int64_t x1, y1, x2, y2; int32_t c; };

bool xf_ok(const LdbTransform& t) {
    double a = t.angle_deg / 90.0;
    return std::fabs(a - std::round(a)) < 1e-9 && std::fabs(t.mag - 1.0) < 1e-12;
}
inline void xf_pt(const LdbTransform& t, int64_t x, int64_t y, int64_t& ox, int64_t& oy) {
    if (t.mirror_x) y = -y;
    int a = (((int)std::lround(t.angle_deg / 90.0)) % 4 + 4) % 4;
    int64_t rx, ry;
    switch (a) { case 0: rx = x; ry = y; break; case 1: rx = -y; ry = x; break; case 2: rx = -x; ry = -y; break; default: rx = y; ry = -x; }
    ox = rx + t.ox; oy = ry + t.oy;
}
inline FB xf_box(const LdbTransform& t, const FB& b, int64_t dx, int64_t dy) {
    int64_t ax, ay, bx, by;
    xf_pt(t, b.x1, b.y1, ax, ay); xf_pt(t, b.x2, b.y2, bx, by);
    return FB{std::min(ax, bx) + dx, std::min(ay, by) + dy, std::max(ax, bx) + dx, std::max(ay, by) + dy, b.c};
}
template <class F> void for_rep(const LdbTransform& t, F fn) {
    const int64_t nc = std::max<int64_t>(1, t.cols), nr = std::max<int64_t>(1, t.rows);
    for (int64_t j = 0; j < nr; ++j)
        for (int64_t i = 0; i < nc; ++i) fn(i * t.dx + j * t.row_dx, i * t.dy + j * t.row_dy);
}

// ---- the design ----------------------------------------------------------------------------------
enum SrcKind : uint8_t { SK_WIRE = 1, SK_VIA = 2, SK_PIN = 3, SK_CELL = 4, SK_OTHER = 5, SK_ABSTRACT = 6, SK_TOP = 7 };

struct Shape { int64_t x1, y1, x2, y2; int32_t c; int32_t src; uint8_t kind; };
struct PrB { int64_t x1, y1, x2, y2; int32_t c; int32_t net; int32_t inst; int32_t pin; };

struct Design {
    Tech T;
    LdbCell* top = nullptr;
    std::string design;
    double units = 1000;
    std::vector<std::string> net_name;
    std::vector<uint8_t> net_special;
    std::vector<std::string> pin_net_name;          // DEF pin# -> net name
    std::unordered_map<std::string, int32_t> net_by_name;
    std::vector<std::string> pin_names;             // interned LEF pin names
    std::unordered_map<std::string, int32_t> pin_id;
    std::vector<std::string> inst_name;             // top instance -> component name ("" for others)
    std::vector<Shape> S;
    std::vector<int32_t> lab;                       // net label (-1 none)
    std::vector<uint8_t> lab_probe;                 // label came from a probe
    std::vector<PrB> P;
    std::vector<int32_t> probe_shape;               // first shape a probe labelled or met (-1 none)
    int64_t warn_rot = 0;
};

int32_t intern_pin(Design& D, const std::string& s) {
    auto it = D.pin_id.find(s);
    if (it != D.pin_id.end()) return it->second;
    int32_t id = (int32_t)D.pin_names.size();
    D.pin_names.push_back(s);
    D.pin_id.emplace(s, id);
    return id;
}

bool build(LdbFile* f, Design& D, std::string& err) {
    if (!load_tech(f, D.T, err)) return false;
    D.units = f->dbu_per_micron > 0 ? f->dbu_per_micron : 1000.0;
    for (auto& p : f->file_properties)
        if (p.name == dos::P_GLOBAL && p.values.size() >= 4) D.design = p.values[3];
    for (auto& c : f->cells) {
        if (!D.design.empty() ? c.name == D.design : false) { D.top = &c; break; }
        for (auto& p : c.properties) if (p.target_kind == 1 && p.name == dos::P_DEF_ITEM) { D.top = &c; break; }
        if (D.top) break;
    }
    if (!D.top) { err = "no top cell with DEF_ITEM properties"; return false; }
    D.design = D.top->name;
    LdbCell& top = *D.top;
    const Tech& T = D.T;

    // nets and their connections
    struct Conn { std::string inst, pin; int32_t net; };
    std::vector<Conn> conns;
    for (auto& p : top.properties) {
        if (p.target_kind != 1) continue;
        if (p.name == dos::P_NETREC && p.values.size() >= 4) {
            const size_t ni = (size_t)I64(p.values[0]);
            if (D.net_name.size() <= ni) { D.net_name.resize(ni + 1); D.net_special.resize(ni + 1, 0); }
            D.net_name[ni] = p.values[1];
            D.net_special[ni] = p.values[2] == "1";
            const size_t nc = (size_t)I64(p.values[3]);
            for (size_t k = 0; k < nc && 4 + k < p.values.size(); ++k) {
                auto t = toks(p.values[4 + k]);
                if (t.size() >= 4 && t[0] == "(") conns.push_back({t[1], t[2], (int32_t)ni});
            }
        } else if (p.name == dos::P_PINREC && p.values.size() >= 2) {
            const size_t pi = (size_t)I64(p.values[0]);
            if (D.pin_net_name.size() <= pi) D.pin_net_name.resize(pi + 1);
            for (size_t k = 2; k < p.values.size(); ++k) {
                auto t = toks(p.values[k]);
                if (t.size() >= 3 && t[0] == "+" && t[1] == "NET") { D.pin_net_name[pi] = t[2]; break; }
            }
        }
    }
    for (size_t i = 0; i < D.net_name.size(); ++i) D.net_by_name.emplace(D.net_name[i], (int32_t)i);
    auto pin_net = [&](uint64_t pi) -> int32_t {
        if (pi >= D.pin_net_name.size() || D.pin_net_name[pi].empty()) return -1;
        auto it = D.net_by_name.find(D.pin_net_name[pi]);
        return it == D.net_by_name.end() ? -1 : it->second;
    };

    // library cells, flattened once each
    std::vector<std::vector<FB>> memo(f->cells.size());
    std::vector<char> state(f->cells.size(), 0);
    std::function<const std::vector<FB>&(size_t)> flat = [&](size_t ci) -> const std::vector<FB>& {
        if (state[ci]) return memo[ci];
        state[ci] = 1;
        LdbCell& c = f->cells[ci];
        std::vector<FB> out;
        for (auto& b : c.boxes) {
            auto it = T.ld2c.find({b.layer, b.datatype});
            if (it != T.ld2c.end()) out.push_back(FB{b.x1, b.y1, b.x2, b.y2, it->second});
        }
        for (auto& in : c.instances) {
            auto ic = f->cell_index.find(in.ref_name);
            if (ic == f->cell_index.end() || ic->second == ci) continue;
            if (!xf_ok(in.tr)) { ++D.warn_rot; continue; }
            const std::vector<FB>& sub = flat(ic->second);
            for_rep(in.tr, [&](int64_t dx, int64_t dy) { for (auto& b : sub) out.push_back(xf_box(in.tr, b, dx, dy)); });
        }
        memo[ci] = std::move(out);
        return memo[ci];
    };

    // LEF abstracts: macro -> pin shapes (local)
    struct AbsShape { FB b; int32_t pin; };
    std::unordered_map<std::string, std::vector<AbsShape>> abstracts;
    for (auto& c : f->cells) {
        if (c.name.size() < 5 || c.name.compare(c.name.size() - 4, 4, "$LEF") != 0) continue;
        std::vector<AbsShape> v;
        for (auto& p : c.properties) {
            if (p.target_kind != 2 || p.name != dos::P_LEF_SHAPE || p.values.size() < 2 || p.elem_kind != 0) continue;
            if (p.values[0] == "OBS") continue;
            auto ic = T.by_name.find(p.values[1]);
            if (ic == T.by_name.end()) continue;                 // nwell / pwell ... not a conductor
            const int32_t pid = intern_pin(D, p.values[0]);
            for (size_t k = p.elem_lo; k < p.elem_hi && k < c.boxes.size(); ++k) {
                const auto& b = c.boxes[k];
                v.push_back({FB{b.x1, b.y1, b.x2, b.y2, ic->second}, pid});
            }
        }
        abstracts[c.name.substr(0, c.name.size() - 4)] = std::move(v);
    }

    // top-cell boxes and their labels (element properties: ranges in boxes)
    std::vector<int32_t> box_net(top.boxes.size(), -1);
    std::vector<uint8_t> box_kind(top.boxes.size(), SK_TOP);
    for (auto& p : top.properties) {
        if (p.target_kind != 2 || p.elem_kind != 0 || p.values.empty()) continue;
        int32_t net = -1; uint8_t kind = SK_TOP;
        if (p.name == dos::P_NET && p.values.size() >= 2) { net = (int32_t)I64(p.values[1]); kind = SK_WIRE; }
        else if (p.name == dos::P_DERIVED && p.values.size() >= 2 && (p.values[0] == "NET" || p.values[0] == "COPY")) { net = (int32_t)I64(p.values[1]); kind = SK_WIRE; }
        else if (p.name == dos::P_PIN) { net = pin_net((uint64_t)I64(p.values[0])); kind = SK_PIN; }
        else continue;
        for (size_t k = p.elem_lo; k < p.elem_hi && k < top.boxes.size(); ++k) {
            if (net >= 0) box_net[k] = net;
            box_kind[k] = kind;
        }
    }
    for (size_t k = 0; k < top.boxes.size(); ++k) {
        const auto& b = top.boxes[k];
        auto it = T.ld2c.find({b.layer, b.datatype});
        if (it == T.ld2c.end()) continue;
        D.S.push_back(Shape{b.x1, b.y1, b.x2, b.y2, it->second, box_net[k] >= 0 ? box_net[k] : (int32_t)k, box_kind[k]});
        D.lab.push_back(box_net[k]);
    }

    // component name -> index; connections -> (component, pin) -> net
    D.inst_name.assign(top.instances.size(), std::string());
    std::unordered_map<std::string, int32_t> comp_of;
    for (size_t k = 0; k < top.instances.size(); ++k)
        for (auto& pv : top.instances[k].info().propv)
            if (pv.first == dos::P_COMP && pv.second.size() >= 2) { D.inst_name[k] = pv.second[1]; comp_of[pv.second[1]] = (int32_t)k; }
    std::unordered_map<uint64_t, int32_t> conn_net;       // (instance << 24 | pin) -> net
    std::unordered_map<int32_t, int32_t> wild_net;        // pin -> net for "( * pin )"
    for (auto& c : conns) {
        if (c.inst == "PIN") continue;
        const int32_t pid = intern_pin(D, c.pin);
        if (c.inst == "*") { wild_net.emplace(pid, c.net); continue; }
        auto ic = comp_of.find(c.inst);
        if (ic == comp_of.end()) continue;
        conn_net.emplace(((uint64_t)ic->second << 24) | (uint64_t)pid, c.net);
    }

    // placements
    for (size_t k = 0; k < top.instances.size(); ++k) {
        const LdbInstance& in = top.instances[k];
        auto ic = f->cell_index.find(in.ref_name);
        if (ic == f->cell_index.end()) continue;
        if (!xf_ok(in.tr)) { ++D.warn_rot; continue; }
        int32_t net = -1; uint8_t kind = SK_OTHER;
        for (auto& pv : in.info().propv) {
            if (pv.first == dos::P_NET && pv.second.size() >= 2) { net = (int32_t)I64(pv.second[1]); kind = SK_VIA; }
            else if (pv.first == dos::P_PIN && !pv.second.empty()) { net = pin_net((uint64_t)I64(pv.second[0])); kind = SK_PIN; }
            else if (pv.first == dos::P_COMP) kind = SK_CELL;
        }
        const std::vector<FB>& sub = flat(ic->second);
        for_rep(in.tr, [&](int64_t dx, int64_t dy) {
            for (auto& b : sub) {
                FB g = xf_box(in.tr, b, dx, dy);
                D.S.push_back(Shape{g.x1, g.y1, g.x2, g.y2, g.c, (int32_t)k, kind});
                D.lab.push_back(net);
            }
        });
        if (kind != SK_CELL) continue;
        auto ia = abstracts.find(in.ref_name);
        if (ia == abstracts.end()) continue;
        const bool as_shapes = sub.empty();                    // no cell geometry: the LEF pins are the metal
        for (auto& as : ia->second) {
            int32_t pn = -1;
            auto cn = conn_net.find(((uint64_t)k << 24) | (uint64_t)as.pin);
            if (cn != conn_net.end()) pn = cn->second;
            else { auto w = wild_net.find(as.pin); if (w != wild_net.end()) pn = w->second; }
            FB g = xf_box(in.tr, as.b, 0, 0);
            if (as_shapes) {
                D.S.push_back(Shape{g.x1, g.y1, g.x2, g.y2, g.c, (int32_t)k, SK_ABSTRACT});
                D.lab.push_back(pn);
            } else {
                D.P.push_back(PrB{g.x1, g.y1, g.x2, g.y2, g.c, pn, (int32_t)k, as.pin});   // pn < 0: pin not connected in the DEF
            }
        }
    }
    D.lab_probe.assign(D.S.size(), 0);
    D.probe_shape.assign(D.P.size(), -1);
    return true;
}

// ---- band sweep ----------------------------------------------------------------------------------
// items: indices; box(i) gives the bounds. cb(a, b) for every pair that overlaps (strict) or
// overlaps/touches (inclusive), reported once (in the band where the overlap starts).
template <class BoxF, class PairF>
void band_sweep(const std::vector<uint32_t>& items, int64_t H, bool strict, BoxF box, PairF cb) {
    struct E { int64_t band, x1; uint32_t i; };
    std::vector<E> es;
    es.reserve(items.size() + items.size() / 4);
    for (uint32_t i : items) {
        int64_t x1, y1, x2, y2; box(i, x1, y1, x2, y2);
        const int64_t b0 = floordiv(y1, H), b1 = floordiv(y2, H);
        for (int64_t b = b0; b <= b1; ++b) es.push_back({b, x1, i});
    }
    std::sort(es.begin(), es.end(), [](const E& a, const E& b) { return a.band != b.band ? a.band < b.band : (a.x1 != b.x1 ? a.x1 < b.x1 : a.i < b.i); });
    std::vector<uint32_t> act;
    size_t k = 0;
    while (k < es.size()) {
        const int64_t band = es[k].band;
        act.clear();
        for (; k < es.size() && es[k].band == band; ++k) {
            const uint32_t s = es[k].i;
            int64_t sx1, sy1, sx2, sy2; box(s, sx1, sy1, sx2, sy2);
            size_t w = 0;
            for (size_t q = 0; q < act.size(); ++q) {
                const uint32_t a = act[q];
                int64_t ax1, ay1, ax2, ay2; box(a, ax1, ay1, ax2, ay2);
                if (strict ? ax2 <= sx1 : ax2 < sx1) continue;     // left behind: drop
                act[w++] = a;
                const int64_t ylo = std::max(ay1, sy1), yhi = std::min(ay2, sy2);
                if (strict ? ylo >= yhi : ylo > yhi) continue;
                if (floordiv(ylo, H) != band) continue;
                const int64_t xhi = std::min(ax2, sx2);
                if (strict ? sx1 >= xhi : sx1 > xhi) continue;
                cb(a, s);
            }
            act.resize(w);
            act.push_back(s);
        }
    }
}

struct DSU {
    std::vector<int32_t> p;
    explicit DSU(size_t n) : p(n) { for (size_t i = 0; i < n; ++i) p[i] = (int32_t)i; }
    int32_t f(int32_t x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void u(int32_t a, int32_t b) { a = f(a); b = f(b); if (a != b) { if (a < b) std::swap(a, b); p[a] = b; } }
};

struct Err {
    int kind; std::string na, nb, la, lb, wa, wb; int64_t x1, y1, x2, y2; std::string detail;
    int64_t mx1, my1, mx2, my2;     // marker box (grown when degenerate)
};

// ---- the check -----------------------------------------------------------------------------------
struct Checker {
    Design& D;
    const Options& o;
    Stats& st;
    int64_t H = 2000;
    std::vector<std::vector<uint32_t>> by_c;      // conductor -> shapes
    std::vector<Err> errs;
    std::vector<std::pair<uint32_t, uint32_t>> pin_metal;   // (probe, cell shape under it)
    std::vector<std::pair<uint32_t, uint32_t>> term_edges;  // cell shapes joined as one LEF pin
    std::set<std::pair<int32_t, int32_t>> unconn_pairs;      // (unconnected pin, net) reported

    Checker(Design& d, const Options& op, Stats& s) : D(d), o(op), st(s) {}

    void shape_box(uint32_t i, int64_t& x1, int64_t& y1, int64_t& x2, int64_t& y2) const {
        const Shape& s = D.S[i]; x1 = s.x1; y1 = s.y1; x2 = s.x2; y2 = s.y2;
    }
    // all touching pairs: same conductor (inclusive) and cut / metal (strict)
    template <class PairF> void pairs(const std::vector<char>* only, PairF cb) {
        const int n = (int)D.T.name.size();
        auto sel = [&](const std::vector<uint32_t>& v) {
            if (!only) return v;
            std::vector<uint32_t> r;
            for (uint32_t i : v) if ((*only)[i]) r.push_back(i);
            return r;
        };
        auto bx = [&](uint32_t i, int64_t& a, int64_t& b, int64_t& c, int64_t& d) { shape_box(i, a, b, c, d); };
        for (int c = 0; c < n; ++c) {
            std::vector<uint32_t> v = sel(by_c[c]);
            band_sweep(v, H, false, bx, [&](uint32_t a, uint32_t b) { cb(a, b, false); });
        }
        for (int c = 0; c < n; ++c) {
            if (!D.T.cut[c]) continue;
            for (int m : {D.T.below[c], D.T.above[c]}) {
                if (m < 0) continue;
                std::vector<uint32_t> v = sel(by_c[c]), w = sel(by_c[m]);
                v.insert(v.end(), w.begin(), w.end());
                band_sweep(v, H, true, bx, [&](uint32_t a, uint32_t b) { if (D.S[a].c != D.S[b].c) cb(a, b, true); });
            }
        }
    }

    std::string what(uint32_t i) const {
        const Shape& s = D.S[i];
        const LdbCell& top = *D.top;
        switch (s.kind) {
        case SK_WIRE: return "wire";
        case SK_VIA: return "via " + top.instances[(size_t)s.src].ref_name;
        case SK_PIN: return "pin shape";
        case SK_CELL: return "cell " + D.inst_name[(size_t)s.src] + " (" + top.instances[(size_t)s.src].ref_name + ")";
        case SK_ABSTRACT: return "LEF pin of " + D.inst_name[(size_t)s.src] + " (" + top.instances[(size_t)s.src].ref_name + ")";
        case SK_OTHER: return "placement of " + top.instances[(size_t)s.src].ref_name;
        default: return "top-cell shape";
        }
    }
    // labels past the DEF nets: a cell's internal node (pin -1) or a LEF pin the DEF leaves unconnected
    struct Pseudo { int32_t inst, pin; };
    std::vector<Pseudo> pseudo;
    bool is_unconn(int32_t l) const {
        const int32_t n = (int32_t)D.net_name.size();
        return l >= n && (size_t)(l - n) < pseudo.size() && pseudo[(size_t)(l - n)].pin >= 0;
    }
    int32_t new_pseudo(int32_t inst, int32_t pin) { pseudo.push_back({inst, pin}); return (int32_t)(D.net_name.size() + pseudo.size() - 1); }
    std::string nname(int32_t n) const {
        if (n >= 0 && n < (int32_t)D.net_name.size()) return D.net_name[(size_t)n];
        const size_t k = (size_t)(n - (int32_t)D.net_name.size());
        if (n >= 0 && k < pseudo.size()) {
            const size_t in = (size_t)pseudo[k].inst;
            const std::string cell = " (" + D.top->instances[in].ref_name + ")";
            if (pseudo[k].pin < 0) return "internal node of " + D.inst_name[in] + cell;
            return "unconnected pin " + D.inst_name[in] + "/" + D.pin_names[(size_t)pseudo[k].pin] + cell;
        }
        return "?";
    }
    void marker(Err& e) {
        const int64_t g = std::max<int64_t>(1, (int64_t)std::llround(D.units / 200.0));   // 5 nm at 1000/um
        e.mx1 = e.x1; e.my1 = e.y1; e.mx2 = e.x2; e.my2 = e.y2;
        if (e.mx2 - e.mx1 < 2 * g) { e.mx1 -= g; e.mx2 += g; }
        if (e.my2 - e.my1 < 2 * g) { e.my1 -= g; e.my2 += g; }
    }
    std::set<std::string> seen;                    // the same contact found twice (a shape on two map layers)
    void add_err(Err e) {
        if (e.kind == E_SHORT || e.kind == E_SHORT_SHAPE || e.kind == E_PIN_CONFLICT || e.kind == E_UNCONNECTED) {
            std::string a = e.na, b = e.nb;
            if (e.kind != E_SHORT_SHAPE && b < a) std::swap(a, b);
            char k[160]; snprintf(k, sizeof k, "%d %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " ", e.kind, e.x1, e.y1, e.x2, e.y2);
            if (!seen.insert(k + a + "\x01" + b + "\x01" + e.la + "\x01" + e.lb).second) return;
        }
        if (errs.size() < o.max_markers) { marker(e); errs.push_back(std::move(e)); }
    }

    void run() {
        const int n = (int)D.T.name.size();
        st.conductors = n;
        st.shapes = (int64_t)D.S.size();
        st.probes = (int64_t)D.P.size();
        H = std::max<int64_t>(1, (int64_t)std::llround(2.0 * D.units));      // 2 um bands
        by_c.assign(n, {});
        for (uint32_t i = 0; i < D.S.size(); ++i) by_c[(size_t)D.S[i].c].push_back(i);

        // probes of pins the DEF leaves unconnected: one label per instance pin
        {
            std::unordered_map<uint64_t, int32_t> un;
            for (auto& p : D.P) {
                if (p.net >= 0) continue;
                auto it = un.find(((uint64_t)(uint32_t)p.inst << 24) | (uint32_t)p.pin);
                if (it == un.end()) it = un.emplace(((uint64_t)(uint32_t)p.inst << 24) | (uint32_t)p.pin, new_pseudo(p.inst, p.pin)).first;
                p.net = it->second;
            }
        }
        // probes label the unlabelled shapes under them
        {
            std::vector<std::vector<uint32_t>> pc(n);
            for (uint32_t i = 0; i < D.P.size(); ++i) pc[(size_t)D.P[i].c].push_back(i);
            const uint32_t PB = 0x80000000u;
            for (int c = 0; c < n; ++c) {
                if (pc[c].empty()) continue;
                std::vector<uint32_t> v = by_c[c];
                for (uint32_t i : pc[c]) v.push_back(i | PB);
                auto bx = [&](uint32_t i, int64_t& a, int64_t& b, int64_t& cc, int64_t& d) {
                    if (i & PB) { const PrB& p = D.P[i & ~PB]; a = p.x1; b = p.y1; cc = p.x2; d = p.y2; }
                    else shape_box(i, a, b, cc, d);
                };
                band_sweep(v, H, true, bx, [&](uint32_t a, uint32_t b) {
                    if (((a & PB) != 0) == ((b & PB) != 0)) return;
                    const uint32_t pi = (a & PB) ? (a & ~PB) : (b & ~PB), si = (a & PB) ? b : a;
                    const PrB& p = D.P[pi];
                    if (D.S[si].kind == SK_CELL || D.S[si].kind == SK_ABSTRACT) pin_metal.push_back({pi, si});
                    if (D.probe_shape[pi] < 0) D.probe_shape[pi] = (int32_t)si;
                    if (D.lab[si] < 0) { D.lab[si] = p.net; D.lab_probe[si] = 1; D.probe_shape[pi] = (int32_t)si; return; }
                    if (D.lab[si] != p.net && (is_unconn(D.lab[si]) != is_unconn(p.net))) {   // a pin the DEF leaves open, on a net's metal
                        const int32_t un = is_unconn(p.net) ? p.net : D.lab[si], other = un == p.net ? D.lab[si] : p.net;
                        if (unconn_pairs.insert(std::make_pair(std::min(un, other), std::max(un, other))).second) {
                            const Shape& s = D.S[si];
                            Err e{E_UNCONNECTED, nname(un), nname(other), D.T.name[(size_t)p.c], D.T.name[(size_t)s.c],
                                  "LEF pin " + D.inst_name[(size_t)p.inst] + "/" + D.pin_names[(size_t)p.pin], what(si),
                                  std::max(s.x1, p.x1), std::max(s.y1, p.y1), std::min(s.x2, p.x2), std::min(s.y2, p.y2),
                                  "the DEF connects this pin to no net, its metal touches " + nname(other), 0, 0, 0, 0};
                            add_err(e);
                        }
                        return;
                    }
                    if (D.lab_probe[si] && D.lab[si] != p.net && !is_unconn(D.lab[si]) && !is_unconn(p.net)) {
                        ++st.pin_conflicts;
                        const Shape& s = D.S[si];
                        Err e{E_PIN_CONFLICT, nname(D.lab[si]), nname(p.net), D.T.name[(size_t)s.c], D.T.name[(size_t)p.c], what(si),
                              "LEF pin " + D.inst_name[(size_t)p.inst] + "/" + D.pin_names[(size_t)p.pin],
                              std::max(s.x1, p.x1), std::max(s.y1, p.y1), std::min(s.x2, p.x2), std::min(s.y2, p.y2), "", 0, 0, 0, 0};
                        add_err(e);
                    }
                });
            }
            for (auto ps : D.probe_shape) if (ps < 0) ++st.probes_unmatched;
        }
        for (auto l : D.lab) if (l >= 0) ++st.labeled;

        // geometric nets; at the same time the metal of each cell instance on its own
        DSU u(D.S.size());
        {
            DSU lu(D.S.size());
            pairs(nullptr, [&](uint32_t a, uint32_t b, bool) {
                u.u((int32_t)a, (int32_t)b);
                const Shape& A = D.S[a]; const Shape& B = D.S[b];
                if (A.kind == SK_CELL && B.kind == SK_CELL && A.src == B.src) lu.u((int32_t)a, (int32_t)b);
            });
            // cell metal joined inside its own cell to metal under a LEF pin carries that pin's net;
            // the rest are the cells' internal nodes, each with a label of its own, so that routing
            // (or another cell) touching one is a short as well
            std::unordered_map<int32_t, int32_t> glab;            // local root -> label
            for (size_t i = 0; i < D.S.size(); ++i)
                if (D.S[i].kind == SK_CELL && D.lab[i] >= 0) glab.emplace(lu.f((int32_t)i), D.lab[i]);
            for (size_t i = 0; i < D.S.size(); ++i) {
                if (D.S[i].kind != SK_CELL || D.lab[i] >= 0) continue;
                const int32_t lr = lu.f((int32_t)i);
                auto it = glab.find(lr);
                if (it == glab.end()) it = glab.emplace(lr, new_pseudo(D.S[i].src, -1)).first;
                D.lab[i] = it->second; D.lab_probe[i] = 2;
            }
        }
        const int32_t nnets = (int32_t)D.net_name.size();
        // one LEF pin is one terminal: the cell metal under all shapes of an instance's pin is
        // joined (cells connect a pin's separate metal below the routing stack, e.g. through poly)
        {
            std::unordered_map<uint64_t, uint32_t> term;
            for (auto& pm : pin_metal) {
                const PrB& p = D.P[pm.first];
                auto it = term.emplace(((uint64_t)(uint32_t)p.inst << 24) | (uint32_t)p.pin, pm.second).first;
                if (it->second != pm.second) { u.u((int32_t)it->second, (int32_t)pm.second); term_edges.push_back({it->second, pm.second}); }
            }
        }
        std::vector<int32_t> root(D.S.size());
        for (size_t i = 0; i < D.S.size(); ++i) root[i] = u.f((int32_t)i);
        { std::vector<int32_t> r = root; std::sort(r.begin(), r.end()); st.components = (int64_t)(std::unique(r.begin(), r.end()) - r.begin()); }

        // nets per geometric net, geometric nets per net
        std::unordered_map<int32_t, int32_t> first_net;          // root -> a net in it
        std::vector<char> bad(D.S.size(), 0);                     // root has 2+ nets
        struct Agg { int64_t x1, y1, x2, y2; int64_t count; };
        std::unordered_map<uint64_t, Agg> frag;                  // (net, root) -> its shapes there
        auto add_frag = [&](int32_t net, int32_t r, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
            auto& a = frag.emplace(((uint64_t)(uint32_t)net << 32) | (uint32_t)r, Agg{x1, y1, x2, y2, 0}).first->second;
            a.x1 = std::min(a.x1, x1); a.y1 = std::min(a.y1, y1); a.x2 = std::max(a.x2, x2); a.y2 = std::max(a.y2, y2); ++a.count;
        };
        for (size_t i = 0; i < D.S.size(); ++i) {
            if (D.lab[i] < 0) continue;
            const int32_t r = root[i];
            auto it = first_net.emplace(r, D.lab[i]).first;
            if (it->second != D.lab[i]) bad[(size_t)r] = 1;
            const Shape& s = D.S[i];
            if (D.lab[i] < nnets) add_frag(D.lab[i], r, s.x1, s.y1, s.x2, s.y2);
        }
        for (size_t pi = 0; pi < D.P.size(); ++pi) {             // a probe joins its net to the shape under it
            if (D.probe_shape[pi] < 0) continue;
            const int32_t r = root[(size_t)D.probe_shape[pi]];
            const PrB& p = D.P[pi];
            auto it = first_net.emplace(r, p.net).first;
            if (it->second != p.net) bad[(size_t)r] = 1;
            if (p.net < nnets) add_frag(p.net, r, p.x1, p.y1, p.x2, p.y2);
        }

        // ---- shorts: BFS inside each bad geometric net
        std::vector<char> in_bad(D.S.size(), 0);
        size_t nbad = 0;
        for (size_t i = 0; i < D.S.size(); ++i) if (bad[(size_t)root[i]]) { in_bad[i] = 1; ++nbad; }
        std::map<std::pair<int32_t, int32_t>, size_t> pair_count;
        if (nbad) {
            std::vector<std::pair<uint32_t, uint32_t>> edges;
            std::vector<uint8_t> estrict;
            pairs(&in_bad, [&](uint32_t a, uint32_t b, bool strict) { edges.push_back({a, b}); estrict.push_back(strict); });
            for (auto& te : term_edges) if (in_bad[te.first]) { edges.push_back(te); estrict.push_back(2); }
            std::vector<int32_t> loc(D.S.size(), -1);
            std::vector<uint32_t> nodes;
            for (size_t i = 0; i < D.S.size(); ++i) if (in_bad[i]) { loc[i] = (int32_t)nodes.size(); nodes.push_back((uint32_t)i); }
            std::vector<int32_t> deg(nodes.size() + 1, 0);
            for (auto& e : edges) { ++deg[(size_t)loc[e.first] + 1]; ++deg[(size_t)loc[e.second] + 1]; }
            for (size_t i = 1; i < deg.size(); ++i) deg[i] += deg[i - 1];
            std::vector<uint32_t> adj((size_t)deg.back());
            std::vector<int32_t> fill(deg.begin(), deg.end() - 1);
            for (auto& e : edges) { adj[(size_t)fill[(size_t)loc[e.first]]++] = (uint32_t)loc[e.second]; adj[(size_t)fill[(size_t)loc[e.second]]++] = (uint32_t)loc[e.first]; }
            std::vector<int32_t> bl(nodes.size(), -1);
            std::deque<uint32_t> q;
            for (size_t k = 0; k < nodes.size(); ++k) if (D.lab[nodes[k]] >= 0) { bl[k] = D.lab[nodes[k]]; q.push_back((uint32_t)k); }
            while (!q.empty()) {
                uint32_t k = q.front(); q.pop_front();
                for (int32_t e = deg[k]; e < deg[k + 1]; ++e) {
                    uint32_t m = adj[(size_t)e];
                    if (bl[m] < 0) { bl[m] = bl[k]; q.push_back(m); }
                }
            }
            for (size_t ei = 0; ei < edges.size(); ++ei) {
                const uint32_t a = edges[ei].first, b = edges[ei].second;
                const int32_t la = bl[(size_t)loc[a]], lb = bl[(size_t)loc[b]];
                if (la < 0 || lb < 0 || la == lb) continue;
                const Shape& A = D.S[a]; const Shape& B = D.S[b];
                const int64_t x1 = std::max(A.x1, B.x1), y1 = std::max(A.y1, B.y1), x2 = std::min(A.x2, B.x2), y2 = std::min(A.y2, B.y2);
                const auto key = std::make_pair(std::min(la, lb), std::max(la, lb));
                if (is_unconn(la) || is_unconn(lb)) {                 // the DEF, not the layout, is short of a connection
                    if (unconn_pairs.insert(key).second) {
                        const int32_t u = is_unconn(la) ? la : lb, other = u == la ? lb : la;
                        const uint32_t su = u == la ? a : b, so = u == la ? b : a;
                        Err e{E_UNCONNECTED, nname(u), nname(other), D.T.name[(size_t)D.S[su].c], D.T.name[(size_t)D.S[so].c], what(su), what(so), x1, y1, x2, y2,
                              "the DEF connects this pin to no net, its metal touches " + nname(other), 0, 0, 0, 0};
                        add_err(e);
                    }
                    continue;
                }
                ++st.short_contacts;
                size_t& cnt = pair_count[key];
                ++cnt;
                if (cnt > o.max_per_pair) continue;
                std::string det = (D.lab[a] >= 0 && D.lab[b] >= 0) ? "DIRECT" : "THROUGH_UNLABELED";
                if (la >= nnets || lb >= nnets) det = (pseudo[(size_t)(std::max(la, lb) - nnets)].pin < 0) ? "CELL_INTERNAL_NODE" : "UNCONNECTED_PIN";
                if (estrict[ei] == 2) det += " INSIDE_LEF_PIN";
                else if (!estrict[ei] && (x1 == x2 || y1 == y2)) det += (x1 == x2 && y1 == y2) ? " CORNER" : " TOUCH";
                Err e{E_SHORT, nname(la), nname(lb), D.T.name[(size_t)A.c], D.T.name[(size_t)B.c], what(a), what(b), x1, y1, x2, y2, det, 0, 0, 0, 0};
                add_err(e);
                Err ea{E_SHORT_SHAPE, nname(la), nname(lb), D.T.name[(size_t)A.c], "", what(a), "", A.x1, A.y1, A.x2, A.y2, "shape of " + nname(la), 0, 0, 0, 0};
                Err eb{E_SHORT_SHAPE, nname(lb), nname(la), D.T.name[(size_t)B.c], "", what(b), "", B.x1, B.y1, B.x2, B.y2, "shape of " + nname(lb), 0, 0, 0, 0};
                add_err(ea); add_err(eb);
            }
            st.short_pairs = (int64_t)pair_count.size();

        }

        // ---- opens
        std::map<int32_t, std::vector<std::pair<int32_t, Agg>>> by_net;
        for (auto& kv : frag) by_net[(int32_t)(kv.first >> 32)].push_back({(int32_t)(uint32_t)kv.first, kv.second});
        st.nets = (int64_t)D.net_name.size();
        st.nets_routed = (int64_t)by_net.size();
        std::vector<char> open_net(D.net_name.size() + 1, 0);
        for (auto& kv : by_net) if (kv.second.size() > 1 && kv.first >= 0 && kv.first < (int32_t)open_net.size()) open_net[(size_t)kv.first] = 1;
        // shapes of the open nets per piece, for the closest points
        std::unordered_map<uint64_t, std::vector<uint32_t>> piece_shapes;
        for (size_t i = 0; i < D.S.size(); ++i)
            if (D.lab[i] >= 0 && D.lab[i] < nnets && open_net[(size_t)D.lab[i]]) piece_shapes[((uint64_t)(uint32_t)D.lab[i] << 32) | (uint32_t)root[i]].push_back((uint32_t)i);
        for (auto& kv : by_net) {
            auto& fr = kv.second;
            if (fr.size() < 2) continue;
            ++st.nets_open;
            st.open_fragments += (int64_t)fr.size();
            std::sort(fr.begin(), fr.end(), [](const std::pair<int32_t, Agg>& a, const std::pair<int32_t, Agg>& b) {
                return a.second.count != b.second.count ? a.second.count > b.second.count : a.first < b.first; });
            const std::string nm = nname(kv.first);
            for (size_t k = 0; k < fr.size(); ++k) {
                const Agg& a = fr[k].second;
                std::string w = "piece " + std::to_string(k + 1) + " of " + std::to_string(fr.size()) + " (" + std::to_string(a.count) + " shapes)";
                Err e{E_OPEN, nm, "", "", "", w, "", a.x1, a.y1, a.x2, a.y2, k == 0 ? "largest piece" : "", 0, 0, 0, 0};
                add_err(e);
            }
            // closest points between each smaller piece and the rest
            for (size_t k = 1; k < fr.size(); ++k) {
                auto& A = piece_shapes[((uint64_t)(uint32_t)kv.first << 32) | (uint32_t)fr[k].first];
                if (A.empty()) continue;      // a piece made of LEF pins only (probe on cell metal)
                std::vector<uint32_t> B;
                for (size_t j = 0; j < fr.size(); ++j) {
                    if (j == k) continue;
                    auto& v = piece_shapes[((uint64_t)(uint32_t)kv.first << 32) | (uint32_t)fr[j].first];
                    B.insert(B.end(), v.begin(), v.end());
                }
                if (B.empty()) continue;
                const size_t sa = std::max<size_t>(1, A.size() / 1500), sb = std::max<size_t>(1, B.size() / 1500);
                double best = -1; uint32_t ba = A[0], bb = B[0];
                for (size_t i = 0; i < A.size(); i += sa)
                    for (size_t j = 0; j < B.size(); j += sb) {
                        const Shape& p = D.S[A[i]]; const Shape& q = D.S[B[j]];
                        const double dx = (double)std::max<int64_t>(0, std::max(p.x1, q.x1) - std::min(p.x2, q.x2));
                        const double dy = (double)std::max<int64_t>(0, std::max(p.y1, q.y1) - std::min(p.y2, q.y2));
                        const double d = dx * dx + dy * dy + (p.c == q.c ? 0.0 : 0.5);   // same layer first on ties
                        if (best < 0 || d < best) { best = d; ba = A[i]; bb = B[j]; }
                    }
                const Shape& p = D.S[ba]; const Shape& q = D.S[bb];
                auto close = [](int64_t a1, int64_t a2, int64_t b1, int64_t b2, int64_t& pa, int64_t& pb) {
                    if (a2 < b1) { pa = a2; pb = b1; }
                    else if (b2 < a1) { pa = a1; pb = b2; }
                    else { pa = pb = (std::max(a1, b1) + std::min(a2, b2)) / 2; }
                };
                int64_t ax, bx, ay, by;
                close(p.x1, p.x2, q.x1, q.x2, ax, bx);
                close(p.y1, p.y2, q.y1, q.y2, ay, by);
                char buf[96];
                snprintf(buf, sizeof buf, "distance %.4f um", std::sqrt((double)(ax - bx) * (ax - bx) + (double)(ay - by) * (ay - by)) / D.units);
                std::string det = buf;
                if (p.c != q.c) det += " (different layers: missing via?)";
                Err e{E_GAP, nm, "", D.T.name[(size_t)p.c], D.T.name[(size_t)q.c], "piece " + std::to_string(k + 1) + " " + what(ba), "other piece " + what(bb),
                      std::min(ax, bx), std::min(ay, by), std::max(ax, bx), std::max(ay, by), det, 0, 0, 0, 0};
                add_err(e);
            }
        }
        // report order: shorts (each followed by its shapes), pin conflicts, opens with their
        // gaps, then the pins the DEF leaves unconnected
        std::stable_sort(errs.begin(), errs.end(), [](const Err& a, const Err& b) {
            auto pr = [](int k) { return k == E_SHORT || k == E_SHORT_SHAPE ? 0 : k == E_PIN_CONFLICT ? 1 : k == E_UNCONNECTED ? 3 : 2; };
            return pr(a.kind) < pr(b.kind);
        });
        st.unconnected_pins = (int64_t)unconn_pairs.size();
        st.markers = (int64_t)errs.size();
    }
};

const char* kind_name(int k) {
    switch (k) { case E_SHORT: return "SHORT"; case E_OPEN: return "OPEN"; case E_GAP: return "GAP";
                 case E_PIN_CONFLICT: return "PIN_CONFLICT"; case E_UNCONNECTED: return "UNCONNECTED_PIN"; default: return "SHORT_SHAPE"; }
}

std::string csvq(const std::string& s) {
    if (s.find_first_of(",\"") == std::string::npos) return s;
    std::string r = "\"";
    for (char c : s) { if (c == '"') r += '"'; r += c; }
    return r + "\"";
}

} // namespace

bool file_info(const std::string& path, Info& info, std::string& err) {
    info = Info();
    char eb[512] = {0};
    ldb_oas_info_t* I = ldb_oas_info_open(path.c_str(), eb, sizeof eb);
    if (!I) { err = eb; return false; }
    const int n = ldb_oas_info_n_fileprops(I);
    std::vector<char> name(256), vals(1 << 16);
    for (int i = 0; i < n; ++i) {
        if (ldb_oas_info_fileprop(I, i, name.data(), (int)name.size(), vals.data(), (int)vals.size()) < 0) continue;
        std::string nm(name.data());
        std::vector<std::string> v;
        { std::string s(vals.data()), cur; for (char c : s) { if (c == '\t') { v.push_back(cur); cur.clear(); } else cur += c; } v.push_back(cur); }
        if (nm == dos::P_GLOBAL && v.size() >= 5) {
            info.def2oasis = true; info.schema = (int)I64(v[0]); info.writer = v[1]; info.version = v[2]; info.design = v[3];
            info.units = I64(v[4]);
            if (v.size() >= 8) { info.nets = I64(v[5]); info.comps = I64(v[6]); info.pins = I64(v[7]); }
        } else if (nm == dos::P_SCHEMA && !v.empty() && !info.def2oasis) {
            info.def2oasis = true; info.schema = (int)I64(v[0]); info.writer = "db_def2oasis"; info.version = "1";
        }
    }
    if (info.design.empty()) {
        char top[512] = {0};
        if (ldb_oas_info_top(I, top, (int)sizeof top) > 0) info.design = top;
    }
    ldb_oas_info_close(I);
    return true;
}

int check(const std::string& path, const Options& o, Stats& st, std::string& report, std::string& err) {
    auto t0 = std::chrono::steady_clock::now();
    st = Stats();
    File F;
    if (!open_lake(path, F, err)) return 1;
    Design D;
    if (!build(F.f, D, err)) return 1;
    auto t1 = std::chrono::steady_clock::now();
    Checker C(D, o, st);
    C.run();
    st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double u = D.units;

    // error OASIS
    if (!o.out_oas.empty()) {
        oasis_writer::Writer w;
        oasis_writer::Options wo; wo.unit = u; wo.strict = true;
        if (!w.open(o.out_oas, wo)) { err = "cannot write " + o.out_oas + ": " + w.error(); return 1; }
        w.add_top_cell(D.design);
        w.file_property(kFileProp, {PropValue::uint_(1), PropValue::str(path), PropValue::str(D.design), PropValue::uint_((uint64_t)st.short_pairs),
                                    PropValue::uint_((uint64_t)st.nets_open), PropValue::uint_((uint64_t)st.pin_conflicts), PropValue::uint_((uint64_t)st.unconnected_pins)});
        static const char* lnames[] = {"NETX_SHORT", "NETX_OPEN", "NETX_GAP", "NETX_PIN_CONFLICT", "NETX_SHORT_SHAPE", "NETX_UNCONNECTED_PIN"};
        for (int k = 0; k < 6; ++k) w.layer_name(lnames[k], (uint64_t)kErrLayer, (uint64_t)k);
        w.begin_cell(D.design);
        for (size_t i = 0; i < C.errs.size(); ++i) {
            const Err& e = C.errs[i];
            w.rectangle((uint64_t)kErrLayer, (uint64_t)e.kind, e.mx1, e.my1, e.mx2 - e.mx1, e.my2 - e.my1);
            std::vector<PropValue> v{PropValue::str(kind_name(e.kind)), PropValue::str(e.na), PropValue::str(e.nb), PropValue::str(e.la), PropValue::str(e.lb),
                                     PropValue::str(e.wa), PropValue::str(e.wb), PropValue::sint(e.x1), PropValue::sint(e.y1), PropValue::sint(e.x2),
                                     PropValue::sint(e.y2), PropValue::str(e.detail), PropValue::uint_(i + 1)};
            for (auto& x : v) if (x.kind == PropValue::STRING && x.s.size() > dos::kMaxStr) x.s.resize(dos::kMaxStr);
            w.property(kErrProp, v);
        }
        w.end_cell();
        if (!w.close()) { err = "writing " + o.out_oas + ": " + w.error(); return 1; }
    }
    if (!o.csv.empty()) {
        FILE* fo = fopen(o.csv.c_str(), "w");
        if (!fo) { err = "cannot write " + o.csv; return 1; }
        fprintf(fo, "id,kind,net_a,net_b,layer_a,layer_b,what_a,what_b,x1_um,y1_um,x2_um,y2_um,detail\n");
        for (size_t i = 0; i < C.errs.size(); ++i) {
            const Err& e = C.errs[i];
            fprintf(fo, "%zu,%s,%s,%s,%s,%s,%s,%s,%.4f,%.4f,%.4f,%.4f,%s\n", i + 1, kind_name(e.kind), csvq(e.na).c_str(), csvq(e.nb).c_str(),
                    e.la.c_str(), e.lb.c_str(), csvq(e.wa).c_str(), csvq(e.wb).c_str(), e.x1 / u, e.y1 / u, e.x2 / u, e.y2 / u, csvq(e.detail).c_str());
        }
        fclose(fo);
    }

    // report
    char b[1024];
    std::string r;
    snprintf(b, sizeof b, "NETXCHECK %s (design %s): %" PRId64 " conductor layers, %" PRId64 " shapes (%" PRId64 " with a net property or under a LEF pin), %" PRId64 " LEF pin probes (%" PRId64 " on no metal)\n",
             path.c_str(), D.design.c_str(), st.conductors, st.shapes, st.labeled, st.probes, st.probes_unmatched);
    r += b;
    snprintf(b, sizeof b, "  geometric nets %" PRId64 "; DEF nets %" PRId64 " (%" PRId64 " with geometry); load %.2fs, check %.2fs\n",
             st.components, st.nets, st.nets_routed, std::chrono::duration<double>(t1 - t0).count(), st.seconds - std::chrono::duration<double>(t1 - t0).count());
    r += b;
    if (D.warn_rot) { snprintf(b, sizeof b, "  WARNING %" PRId64 " placements with a non-orthogonal or scaled transform skipped\n", D.warn_rot); r += b; }
    size_t shown = 0;
    for (size_t i = 0; i < C.errs.size() && shown < o.report_lines; ++i) {
        const Err& e = C.errs[i];
        if (e.kind == E_SHORT_SHAPE) continue;
        ++shown;
        if (e.kind == E_SHORT || e.kind == E_PIN_CONFLICT || e.kind == E_UNCONNECTED)
            snprintf(b, sizeof b, "  %s #%zu  %s <-> %s  at (%.4f %.4f)-(%.4f %.4f) um  %s [%s] / %s [%s]  %s\n", kind_name(e.kind), i + 1, e.na.c_str(), e.nb.c_str(),
                     e.x1 / u, e.y1 / u, e.x2 / u, e.y2 / u, e.wa.c_str(), e.la.c_str(), e.wb.c_str(), e.lb.c_str(), e.detail.c_str());
        else if (e.kind == E_OPEN)
            snprintf(b, sizeof b, "  OPEN #%zu  %s  %s  bbox (%.4f %.4f)-(%.4f %.4f) um\n", i + 1, e.na.c_str(), e.wa.c_str(), e.x1 / u, e.y1 / u, e.x2 / u, e.y2 / u);
        else
            snprintf(b, sizeof b, "  GAP  #%zu  %s  (%.4f %.4f) [%s] -> (%.4f %.4f) [%s]  %s\n", i + 1, e.na.c_str(), e.x1 / u, e.y1 / u, e.la.c_str(),
                     e.x2 / u, e.y2 / u, e.lb.c_str(), e.detail.c_str());
        r += b;
    }
    snprintf(b, sizeof b, "NETXCHECK RESULT: shorts=%" PRId64 " (net pairs; %" PRId64 " contacts) opens=%" PRId64 " (%" PRId64 " pieces) pin_conflicts=%" PRId64 " unconnected_pins=%" PRId64 "  markers=%" PRId64 "%s%s  %.2fs\n",
             st.short_pairs, st.short_contacts, st.nets_open, st.open_fragments, st.pin_conflicts, st.unconnected_pins, st.markers,
             o.out_oas.empty() ? "" : " -> ", o.out_oas.c_str(), st.seconds);
    r += b;
    report = r;
    return 0;
}

bool def_probes(const std::string& path, const std::vector<std::string>& routing, std::vector<Probe>& probes,
                std::vector<std::string>& net_names, std::vector<uint8_t>& special, int32_t& units,
                std::map<std::string, int64_t>& skipped, std::string& err) {
    File F;
    if (!open_lake(path, F, err)) return false;
    Design D;
    if (!build(F.f, D, err)) return false;
    std::map<int, int32_t> c2r;                       // conductor -> routing index (1-based)
    for (size_t i = 0; i < routing.size(); ++i) {
        auto it = D.T.by_name.find(routing[i]);
        if (it != D.T.by_name.end()) c2r[it->second] = (int32_t)(i + 1);
    }
    net_names = D.net_name;
    special = D.net_special;
    units = (int32_t)std::llround(D.units);
    for (size_t i = 0; i < D.S.size(); ++i) {
        const Shape& s = D.S[i];
        if (D.lab[i] < 0 || (s.kind != SK_WIRE && s.kind != SK_VIA)) continue;
        auto it = c2r.find(s.c);
        if (it == c2r.end()) { if (!D.T.cut[(size_t)s.c]) ++skipped[D.T.name[(size_t)s.c]]; continue; }
        probes.push_back(Probe{(int64_t)D.lab[i] + 1, it->second, s.kind == SK_VIA ? 1 : 0, (s.x1 + s.x2) / 2, (s.y1 + s.y2) / 2});
    }
    return true;
}

bool read_markers(const std::string& path, std::vector<Marker>& out, double& unit, std::string& err) {
    File F;
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_PROPERTY;
    F.h = ldb_open_opts(path.c_str(), &o, eb, sizeof eb);
    if (!F.h) { err = std::string("cannot open ") + path + ": " + eb; return false; }
    F.f = (LdbFile*)F.h;
    unit = F.f->dbu_per_micron > 0 ? F.f->dbu_per_micron : 1000.0;
    for (auto& c : F.f->cells) {
        std::vector<std::string> text(c.boxes.size());
        for (auto& p : c.properties) {
            if (p.target_kind != 2 || p.elem_kind != 0) continue;
            std::string t;
            if (p.name == kErrProp && p.values.size() >= 12) {
                const auto& v = p.values;
                char b[160];
                const double u = unit;
                if (v[0] == "OPEN") snprintf(b, sizeof b, "  bbox (%.3f %.3f)-(%.3f %.3f) um", I64(v[7]) / u, I64(v[8]) / u, I64(v[9]) / u, I64(v[10]) / u);
                else snprintf(b, sizeof b, "  at (%.3f %.3f)-(%.3f %.3f) um", I64(v[7]) / u, I64(v[8]) / u, I64(v[9]) / u, I64(v[10]) / u);
                t = (v.size() > 12 ? "#" + v[12] + " " : std::string()) + v[0] + "  " + v[1] + (v[2].empty() ? "" : " <-> " + v[2]) + "  " + v[3] +
                    (v[4].empty() || v[4] == v[3] ? "" : "/" + v[4]) + "  " + v[5] + (v[6].empty() ? "" : " | " + v[6]) + b + (v[11].empty() ? "" : "  " + v[11]);
            } else {
                t = p.name;
                for (auto& x : p.values) t += " " + x;
            }
            for (size_t k = p.elem_lo; k < p.elem_hi && k < text.size(); ++k) text[k] = text[k].empty() ? t : text[k] + " | " + t;
        }
        for (size_t k = 0; k < c.boxes.size(); ++k) {
            const auto& b = c.boxes[k];
            out.push_back(Marker{b.x1, b.y1, b.x2, b.y2, b.layer, b.datatype, text[k]});
        }
    }
    return true;
}

} // namespace nx

// ---- C API ---------------------------------------------------------------------------------------
namespace {
std::string g_nx_err;
std::vector<nx::Marker> g_markers;
void cpy(const std::string& s, char* b, int32_t n) {
    if (!b || n <= 0) return;
    size_t k = std::min<size_t>(s.size(), (size_t)n - 1);
    memcpy(b, s.data(), k);
    b[k] = 0;
}
}

extern "C" {

int32_t fnx_info(const char* path, int32_t* schema, char* design, int32_t dlen, char* writer, int32_t wlen) { LDB_API_TRY
    nx::Info info;
    if (!nx::file_info(path, info, g_nx_err)) return -1;
    if (schema) *schema = info.schema;
    cpy(info.design, design, dlen);
    cpy(info.writer.empty() ? std::string() : info.writer + " " + info.version, writer, wlen);
    return info.def2oasis ? 1 : 0;
 LDB_API_CATCH(-1) }

int32_t fnx_check(const char* path, const char* out_oas, const char* csv, int64_t* stats, char* report, int32_t rlen) { LDB_API_TRY
    nx::Options o;
    o.out_oas = out_oas ? out_oas : "";
    o.csv = csv ? csv : "";
    nx::Stats st;
    std::string rep;
    if (nx::check(path, o, st, rep, g_nx_err) != 0) return 1;
    if (stats) {
        int64_t v[16] = {st.conductors, st.shapes, st.labeled, st.probes, st.probes_unmatched, st.components, st.nets, st.nets_routed,
                         st.nets_open, st.open_fragments, st.short_pairs, st.short_contacts, st.pin_conflicts, st.markers,
                         (int64_t)std::llround(st.seconds * 1000.0), st.unconnected_pins};
        memcpy(stats, v, sizeof v);
    }
    cpy(rep, report, rlen);
    return 0;
 LDB_API_CATCH(1) }

int32_t fnx_error(char* buf, int32_t n) { LDB_API_TRY cpy(g_nx_err, buf, n); return (int32_t)std::min<size_t>(g_nx_err.size(), n > 0 ? (size_t)n - 1 : 0);  LDB_API_CATCH(0) }

int32_t fnx_markers_open(const char* path, double* unit) { LDB_API_TRY
    g_markers.clear();
    double u = 1000;
    if (!nx::read_markers(path, g_markers, u, g_nx_err)) return -1;
    if (unit) *unit = u;
    return (int32_t)g_markers.size();
 LDB_API_CATCH(-1) }

int32_t fnx_marker(int32_t i, int64_t* box, int32_t* layer, int32_t* datatype, char* text, int32_t tlen) { LDB_API_TRY
    if (i < 0 || i >= (int32_t)g_markers.size()) return -1;
    const nx::Marker& m = g_markers[(size_t)i];
    box[0] = m.x1; box[1] = m.y1; box[2] = m.x2; box[3] = m.y2;
    *layer = m.layer; *datatype = m.datatype;
    cpy(m.text, text, tlen);
    return (int32_t)std::min<size_t>(m.text.size(), tlen > 0 ? (size_t)tlen - 1 : 0);
 LDB_API_CATCH(-1) }

void fnx_markers_close(void) { LDB_API_TRY g_markers.clear(); g_markers.shrink_to_fit();  LDB_API_CATCH_VOID }

} // extern "C"
