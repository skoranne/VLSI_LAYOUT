// File   : db_def2oasis.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: DEF + LEF (+ library GDS/OASIS) -> OASIS data lake that keeps the whole LEF/DEF data
//          model (schema in def_oasis_schema.hpp / DEF_OASIS_SCHEMA.md), so that db_oasis2def
//          can write the DEF and LEF back.
//
//   db_def2oasis in.def[.gz] out.oas --lef tech.lef [--lef cells.lef ...] [--cells lib.gds ...]
//                [--map layers.map] [--no-abstracts] [--check-connectivity] [--cblock-mb N]
//                [--no-strict] [--rewrite-def out.def] [--rewrite-lef DIR]
//
// Geometry: every routed wire segment is an OASIS PATH (centre line, half width, end
// extensions as DEF defines them), every via a PLACEMENT of a cell VIA_<name> (as KLayout's
// LEF/DEF reader names them), components are PLACEMENTs of the library cells (copied in full
// from --cells), pins are shapes on the map's PIN layers plus a text label.
#include "def_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "lefdef_model.hpp"
#include "oasis_writer.hpp"
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <numeric>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include "str_table.hpp"

using namespace ldm;
using dos::LD;
using oasis_writer::PropValue;
using oasis_writer::Transform;
using oasis_writer::Repetition;

namespace {

using PV = std::vector<PropValue>;
PropValue S(const std::string& s) { return PropValue::str(s); }
PropValue U(uint64_t v) { return PropValue::uint_(v); }
PropValue I(int64_t v) { return PropValue::sint(v); }
// every property goes through these: long strings are split (dos::split_long, KLayout CBLOCK limit)
PV chunked(const PV& v) {
    bool any = false;
    for (auto& x : v) if (x.kind == PropValue::STRING && x.s.size() > dos::kMaxStr) any = true;
    if (!any) return v;
    PV r;
    for (auto& x : v) {
        if (x.kind != PropValue::STRING || x.s.size() <= dos::kMaxStr) { r.push_back(x); continue; }
        for (auto& c : dos::split_long(x.s)) r.push_back(PropValue::str(c));
    }
    return r;
}
bool needs_chunks(const PV& v) {
    for (auto& x : v) if (x.kind == PropValue::STRING && x.s.size() > dos::kMaxStr) return true;
    return false;
}
void wprop(oasis_writer::Writer& w, const std::string& n, const PV& v, bool standard = false) {
    if (needs_chunks(v)) w.property(n, chunked(v), standard); else w.property(n, v, standard);
}
// warnings of the code that runs on the parsing threads (DefScan::net_prep / comp_prep) are collected
// per record and counted when the record is written
thread_local std::vector<std::string>* tl_warn = nullptr;
void wfprop(oasis_writer::Writer& w, const std::string& n, const PV& v) { w.file_property(n, chunked(v)); }

std::string basename_of(const std::string& p) { size_t s = p.find_last_of('/'); return s == std::string::npos ? p : p.substr(s + 1); }

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// resident set size in MB (Linux; 0 elsewhere).  DEF2OASIS_MEM=1 prints it at the stage boundaries.
double rss_mb() {
    FILE* f = fopen("/proc/self/statm", "r"); if (!f) return 0;
    long a = 0, b = 0; int n = fscanf(f, "%ld %ld", &a, &b); fclose(f);
    return n == 2 ? (double)b * 4096.0 / 1048576.0 : 0;
}
void mem_note(const char* what) {
    static const double t0 = now_s();
    if (getenv("DEF2OASIS_MEM")) fprintf(stderr, "[def2oasis] %-28s rss %.0f MB  %.2f s\n", what, rss_mb(), now_s() - t0);
}

// ------------------------------------------------------------------ context
struct Ctx {
    DefFile def;
    Lef lef;
    dos::LayerMap map;
    int64_t units = 1000;
    std::map<std::string, dos::ViaGeom> vias;          // by via name (DEF first, then LEF)
    std::map<std::string, std::map<std::string, int64_t>> def_ndr;   // DEF NONDEFAULTRULES widths (DEF units)
    std::unordered_map<std::string, std::string> layer_type;         // LEF layer -> TYPE
    std::map<std::string, size_t> warn;
    void w(const std::string& s) { if (tl_warn) tl_warn->push_back(s); else ++warn[s]; }

    bool is_cut(const std::string& l) const { auto it = layer_type.find(l); return it != layer_type.end() && it->second == "CUT"; }
    int64_t lef_width(const std::string& layer) const {
        auto it = lef.layers.find(layer);
        return it == lef.layers.end() ? 0 : dos::um(it->second.width, (double)units);
    }
    int64_t wire_width(const Net& n, const WireSeg& s, const std::string& layer) const {
        if (n.special) return s.width < 0 ? 0 : s.width;
        if (!n.ndr.empty() && s.taper.empty()) {
            auto d = def_ndr.find(n.ndr);
            if (d != def_ndr.end()) { auto l = d->second.find(layer); if (l != d->second.end()) return l->second; }
            auto e = lef.ndr_width.find(n.ndr);
            if (e != lef.ndr_width.end()) { auto l = e->second.find(layer); if (l != e->second.end()) return dos::um(l->second, (double)units); }
        }
        return lef_width(layer);
    }
    int64_t default_ext(const Net& n, const std::string& layer, int64_t width) const {
        if (n.special) return 0;
        auto it = lef.layers.find(layer);
        if (it != lef.layers.end() && it->second.wireext > 0) return dos::um(it->second.wireext, (double)units);
        return width / 2;
    }
    // routing layer after a via placed while on `cur`
    std::string via_other(const std::string& via, const std::string& cur) {
        auto it = vias.find(via);
        if (it == vias.end()) { w("via without definition: " + via); return cur; }
        for (auto& m : it->second.metals) if (m != cur) return m;
        return cur;
    }
};

// ------------------------------------------------------------------ net element records
struct Rec {
    uint8_t kind = 0;                  // 0 PATH, 1 via PLACEMENT, 2 RECTANGLE, 3 POLYGON
    std::string layer;                 // DEF layer (kinds 0, 2, 3)
    std::vector<Pt> pts;               // PATH centre line / POLYGON / RECTANGLE (2 corners)
    int64_t hw = 0, e0 = 0, e1 = 0;
    std::string via; int orient = -1; Pt at;
    bool rep = false; int64_t cols = 1, rows = 1, sx = 0, sy = 0;
    uint32_t elo = 0, ehi = 0; uint64_t flags = 0; std::vector<int64_t> extra;
};

// Builds the records of one wire segment. Returns false when some element would not be
// carried by any record (the segment is then also stored as text).
bool seg_records(Ctx& cx, const Net& n, const WireSeg& s, std::vector<Rec>& out) {
    out.clear();
    if (s.geo) {
        if (s.geo == 1 || s.geo == 2) {
            Rec r; r.kind = (s.geo == 1) ? 3 : 2; r.layer = s.layer; r.pts = s.gpts; r.flags = dos::F_GEO;
            r.elo = r.ehi = 0;
            if (s.geo == 1 && s.gpts.size() >= 2) { r.extra = {s.gpts[0].x, s.gpts[0].y, s.gpts[1].x, s.gpts[1].y}; }
            if (s.geo == 2 && s.gpts.size() != 2) return false;
            out.push_back(r);
        } else {
            for (size_t k = 0; k < s.gpts.size(); ++k) {
                Rec r; r.kind = 1; r.via = s.gvia; r.orient = s.gorient; r.at = s.gpts[k];
                r.flags = dos::F_GEO | (s.gorient >= 0 ? (uint64_t)dos::F_ORIENT : (uint64_t)0);
                r.elo = r.ehi = (uint32_t)k;
                out.push_back(r);
            }
        }
        return !out.empty();
    }
    std::string layer = s.layer;
    int64_t width = cx.wire_width(n, s, layer);
    std::vector<char> intro(s.el.size(), 0);
    bool have_loc = false; Pt loc; int loc_idx = -1;
    auto lead = [&](Rec& r, size_t i) {
        // the location element (loc_idx) is introduced by this record if nobody did before
        if (loc_idx >= 0 && !intro[(size_t)loc_idx]) {
            const RElem& le = s.el[(size_t)loc_idx];
            r.flags |= dos::F_LEAD;
            if (le.k == EK::VIRTUAL) r.flags |= dos::F_LEAD_VIRTUAL;
            if (le.star_x) r.flags |= dos::F_LEAD_STARX;
            if (le.star_y) r.flags |= dos::F_LEAD_STARY;
            if (le.mask >= 0) { r.flags |= dos::F_LEAD_MASK; r.extra.push_back(le.mask); }
            intro[(size_t)loc_idx] = 1;
            r.elo = (uint32_t)loc_idx;
        } else r.elo = (uint32_t)i;
        r.ehi = (uint32_t)i;
        intro[i] = 1;
    };
    for (size_t i = 0; i < s.el.size(); ++i) {
        const RElem& e = s.el[i];
        switch (e.k) {
        case EK::POINT:
            if (have_loc) {
                Rec r; r.kind = 0; r.layer = layer; r.pts = {loc, {e.x, e.y}}; r.hw = width / 2;
                if (width & 1) cx.w("odd wire width on " + layer + " (half width rounded)");
                const int64_t dext = cx.default_ext(n, layer, width);
                const RElem* le = (loc_idx >= 0) ? &s.el[(size_t)loc_idx] : nullptr;
                const bool lead_here = loc_idx >= 0 && !intro[(size_t)loc_idx];
                r.e0 = (le && le->k == EK::POINT && le->has_ext) ? le->ext : dext;
                r.e1 = e.has_ext ? e.ext : dext;
                lead(r, i);
                if (lead_here && le && le->has_ext) r.flags |= dos::F_LEAD_EXT;
                if (e.has_ext) r.flags |= dos::F_END_EXT;
                if (e.star_x) r.flags |= dos::F_STARX;
                if (e.star_y) r.flags |= dos::F_STARY;
                if (e.mask >= 0) { r.flags |= dos::F_MASK; r.extra.push_back(e.mask); }
                if (loc.x == e.x && loc.y == e.y) {
                    // a wire of zero length (a routing point).  An OASIS point list may not be empty
                    // (KLayout: "Invalid point list: length is zero"), so the footprint goes out as
                    // a rectangle, flagged, with the point itself in the extra values
                    r.kind = 2; r.flags |= dos::F_POINT;
                    r.pts = {{e.x - r.e0, e.y - r.hw}, {e.x + r.e1, e.y + r.hw}};
                    r.extra.push_back(e.x); r.extra.push_back(e.y);
                }
                out.push_back(std::move(r));
            }
            loc = {e.x, e.y}; loc_idx = (int)i; have_loc = true;
            break;
        case EK::VIRTUAL:
            loc = {e.x, e.y}; loc_idx = (int)i; have_loc = true;
            break;
        case EK::VIA: {
            if (!have_loc) return false;
            Rec r; r.kind = 1; r.via = e.via; r.orient = e.orient; r.at = loc;
            if (e.orient >= 0) r.flags |= dos::F_ORIENT;
            lead(r, i);
            if (e.mask >= 0) { r.flags |= dos::F_MASK; r.extra.push_back(e.mask); }
            if (e.has_do) {
                r.rep = true; r.cols = e.do_x; r.rows = e.do_y; r.sx = e.step_x; r.sy = e.step_y;
                r.flags |= dos::F_DO; r.extra.push_back(e.do_x); r.extra.push_back(e.do_y); r.extra.push_back(e.step_x); r.extra.push_back(e.step_y);
            }
            out.push_back(std::move(r));
            layer = cx.via_other(e.via, layer);
            width = cx.wire_width(n, s, layer);
        } break;
        case EK::RECT: {
            if (!have_loc) return false;
            Rec r; r.kind = 2; r.layer = layer;
            r.pts = {{loc.x + std::min(e.r[0], e.r[2]), loc.y + std::min(e.r[1], e.r[3])},
                     {loc.x + std::max(e.r[0], e.r[2]), loc.y + std::max(e.r[1], e.r[3])}};
            lead(r, i);
            if (e.mask >= 0) { r.flags |= dos::F_MASK; r.extra.push_back(e.mask); }
            // anchor (the RECT is relative to it); deltas in the order written
            r.extra.push_back(loc.x); r.extra.push_back(loc.y);
            if (!(e.r[0] <= e.r[2] && e.r[1] <= e.r[3])) return false;   // reversed corners: keep as text
            out.push_back(std::move(r));
        } break;
        }
    }
    for (size_t i = 0; i < s.el.size(); ++i) if (!intro[i]) return false;
    return !out.empty();
}

// What a parsing thread prepares of a record (DefScan::net_prep / comp_prep), so that the writing
// thread only makes the writer calls, in the order and with the values of the serial code.
struct WireOp {
    uint8_t kind = 0;                  // 0 PATH, 1 via PLACEMENT, 2 RECTANGLE, 3 POLYGON
    uint64_t l = 0, d = 0;
    ldbgeom::Pt a{0, 0}, b{0, 0};      // PATH ends; RECTANGLE corner and size
    std::vector<ldbgeom::Pt> poly;
    int64_t hw = 0, e0 = 0, e1 = 0;
    std::string cell; Transform t; bool rep = false; Repetition rp;
    int np = 0; const char* pn[2] = {nullptr, nullptr}; PV pv[2];
};
struct NetPrep {
    PV header;                         // header pass
    std::vector<WireOp> ops;           // wire pass
    size_t fallback = 0;
    std::vector<std::string> warns;
};
struct CompPrep { Transform t; PV gds, rec; std::vector<std::string> warns; };

// ------------------------------------------------------------------ library cells
struct LibCell { std::string name; LdbCell* src = nullptr; int64_t scale = 1; };

void write_lib_cell(oasis_writer::Writer& w, const LibCell& lc) {
    const LdbCell& c = *lc.src;
    const int64_t k = lc.scale;
    w.begin_cell(lc.name);
    if (c.polys_extra) {
        for (auto& b : c.boxes) if (b.kind == 2) w.rectangle((uint64_t)b.layer, (uint64_t)b.datatype, b.x1 * k, b.y1 * k, (b.x2 - b.x1) * k, (b.y2 - b.y1) * k);
    }
    std::vector<ldbgeom::Pt> pts;
    for (auto& p : c.polys) {
        pts.clear();
        for (auto& q : p.pts) pts.push_back({q.x * k, q.y * k});
        if (p.kind == 1) {
            if (pts.size() < 1) continue;
            w.path((uint64_t)p.layer, (uint64_t)p.datatype, pts.data(), pts.size(), p.width * k / 2, p.ext_begin * k, p.ext_end * k);
        } else if (pts.size() >= 3 || (p.kind == 2 && pts.size() >= 2)) {
            if (p.kind == 2 && pts.size() == 2) {
                int64_t x1 = std::min(pts[0].x, pts[1].x), y1 = std::min(pts[0].y, pts[1].y);
                w.rectangle((uint64_t)p.layer, (uint64_t)p.datatype, x1, y1, std::abs(pts[1].x - pts[0].x), std::abs(pts[1].y - pts[0].y));
            } else w.polygon((uint64_t)p.layer, (uint64_t)p.datatype, pts.data(), pts.size());
        }
    }
    for (auto& t : c.texts) w.text((uint64_t)t.layer, (uint64_t)t.texttype, t.x * k, t.y * k, t.str);
    for (auto& in : c.instances) {
        Transform t; t.x = in.tr.ox * k; t.y = in.tr.oy * k; t.mag = in.tr.mag; t.angle = in.tr.angle_deg; t.mirror = in.tr.mirror_x != 0;
        if (in.tr.cols > 1 || in.tr.rows > 1) {
            Repetition rp = Repetition::lattice(std::max<int64_t>(1, in.tr.cols), in.tr.dx * k, in.tr.dy * k, std::max<int64_t>(1, in.tr.rows), in.tr.row_dx * k, in.tr.row_dy * k);
            w.placement(in.ref_name, t, &rp);
        } else w.placement(in.ref_name, t);
    }
    w.end_cell();
}

// ------------------------------------------------------------------ connectivity check
struct DSU {
    std::vector<int> p;
    int add() { p.push_back((int)p.size()); return (int)p.size() - 1; }
    int f(int x) { while (p[(size_t)x] != x) { p[(size_t)x] = p[(size_t)p[(size_t)x]]; x = p[(size_t)x]; } return x; }
    void u(int a, int b) { a = f(a); b = f(b); if (a != b) p[(size_t)a] = b; }
};
struct Box { int64_t x1, y1, x2, y2; };
bool touch(const Box& a, const Box& b) { return a.x1 <= b.x2 && b.x1 <= a.x2 && a.y1 <= b.y2 && b.y1 <= a.y2; }

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string> pos, lefs, libs;
    std::string map_path, rewrite_def, rewrite_lef, tmp_dir;
    bool abstracts = true, check_conn = false, strict = true;
    double cblock_mb = 4, spill_mb = 4096, table_mb = 256;
    // worker threads that parse the DEF records and deflate the CBLOCKs (the output does not depend
    // on their number): --threads N, else DEF2OASIS_THREADS, else the cores of the host, 16 at most
    int threads = 0;
    if (const char* e = getenv("DEF2OASIS_THREADS")) threads = atoi(e);
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&]() -> std::string { if (i + 1 >= argc) { fprintf(stderr, "ERROR %s needs a value\n", a.c_str()); exit(2); } return argv[++i]; };
        if (a == "--lef") lefs.push_back(val());
        else if (a == "--cells") libs.push_back(val());
        else if (a == "--map") map_path = val();
        else if (a == "--no-abstracts") abstracts = false;
        else if (a == "--check-connectivity") check_conn = true;
        else if (a == "--no-strict") strict = false;
        else if (a == "--cblock-mb") cblock_mb = atof(val().c_str());
        else if (a == "--spill-mb") spill_mb = atof(val().c_str());
        else if (a == "--table-mb") table_mb = atof(val().c_str());
        else if (a == "--tmp") tmp_dir = val();
        else if (a == "--threads") threads = atoi(val().c_str());
        else if (a == "--rewrite-def") rewrite_def = val();
        else if (a == "--rewrite-lef") rewrite_lef = val();
        else if (a == "-h" || a == "--help") { pos.clear(); break; }
        else pos.push_back(a);
    }
    if (pos.size() != 2) {
        fprintf(stderr, "usage: db_def2oasis in.def[.gz] out.oas --lef tech.lef [--lef cells.lef ...] [--cells lib.gds ...]\n"
                        "       [--map layers.map] [--no-abstracts] [--check-connectivity] [--cblock-mb N] [--no-strict]\n"
                        "       [--rewrite-def out.def] [--rewrite-lef DIR] [--spill-mb N] [--table-mb N] [--tmp DIR]\n"
                        "       [--threads N]\n"
                        "  --threads N    worker threads for the DEF records and the CBLOCKs (default: the cores of\n"
                        "                 the host, at most 16; 1: none; the output is the same for any N)\n"
                        "  --spill-mb N   property-string table kept in memory up to N MiB, the rest mapped from a\n"
                        "                 temporary file (default 4096)\n"
                        "  --table-mb N   the PROPSTRING table is cut into CBLOCKs of N MiB uncompressed (default 256)\n"
                        "  --tmp DIR      directory of the temporary file (default: that of out.oas)\n");
        return 2;
    }
    if (tmp_dir.empty()) { const size_t sl = pos[1].find_last_of('/'); tmp_dir = sl == std::string::npos ? "." : sl == 0 ? "/" : pos[1].substr(0, sl); }
    if (threads <= 0) threads = (int)std::min<unsigned>(16, std::max<unsigned>(1, std::thread::hardware_concurrency()));
    const double t0 = now_s();
    Ctx cx;
    std::string err;
    for (auto& l : lefs) if (!parse_lef(l, cx.lef, err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }
    // The whole DEF model in memory costs about 1.6 kB per component + net (55 GB for 35M of each).
    // Unless an option needs the model (--rewrite-def), the DEF is therefore
    // converted in several scans: this first one keeps the statements, the generic sections, the
    // pins, the components without a location, and what the components and nets refer to; the
    // records themselves are visited again when they are written.  The output is byte-identical
    // to the in-memory conversion (DEF2OASIS_INMEM=1 forces that one).
    // What the DEF holds, tallied as the records go by, so that a DEF which is not a routed design
    // (no pin connections, layers never joined by a via, routing points instead of wires, fewer
    // supply rails than rows) is called out before anybody trusts the geometry made from it.
    struct Tally {
        size_t nets = 0, special = 0, no_conn = 0, vias = 0, net_vias = 0;
        struct LW { size_t wires = 0, zero = 0, rails = 0; long double len = 0; };
        std::map<std::string, LW> reg, sp;
        void net(const Net& n) {
            if (n.special) ++special; else { ++nets; if (n.conns.empty()) ++no_conn; }
            auto& M = n.special ? sp : reg;
            for (auto& sg : n.segs) {
                if (sg.geo == 3) { vias += sg.gpts.size(); if (!n.special) net_vias += sg.gpts.size(); continue; }
                if (sg.geo) { ++M[sg.layer].wires; continue; }
                bool have = false; int64_t lx = 0, ly = 0;
                for (auto& e : sg.el) {
                    if (e.k == EK::VIA) { const size_t k = e.has_do ? (size_t)(e.do_x * e.do_y) : 1; vias += k; if (!n.special) net_vias += k; continue; }
                    if (e.k == EK::RECT) continue;
                    if (e.k == EK::POINT && have) {
                        LW& w = M[sg.layer]; ++w.wires;
                        if (e.x == lx && e.y == ly) ++w.zero;
                        else { w.len += (long double)(std::llabs(e.x - lx) + std::llabs(e.y - ly)); if (e.y == ly) ++w.rails; }
                    }
                    lx = e.x; ly = e.y; have = true;
                }
            }
        }
    } tally;
    const bool stream = rewrite_def.empty() && !getenv("DEF2OASIS_INMEM");
    // streaming --check-connectivity: where every component is, 24 bytes and its name each
    struct CompLoc { int64_t x, y; uint32_t macro; uint8_t orient, has_loc; };
    ldbstr::StrTable comp_names;
    std::vector<CompLoc> comp_loc;
    std::vector<std::string> macro_order;                 // component masters, in order of first use
    std::set<std::string> used_vias;
    std::vector<std::pair<size_t, Comp>> unplaced;        // streaming: components without a location
    if (!stream) {
        if (!parse_def(pos[0], cx.def, err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }
        for (auto& n : cx.def.nets) tally.net(n);
    } else {
        std::unordered_map<std::string, uint32_t> seen;
        DefScan sc; sc.threads = threads;
        sc.comp = [&](Comp& c, size_t ci) {
            auto is = seen.insert({c.macro, (uint32_t)macro_order.size()});
            if (is.second) macro_order.push_back(c.macro);
            if (check_conn) {
                const uint64_t r = comp_names.intern(c.name);      // a repeated name: the last record counts
                if (r >= comp_loc.size()) comp_loc.resize((size_t)r + 1);
                comp_loc[(size_t)r] = CompLoc{c.at.x, c.at.y, is.first->second, (uint8_t)c.orient, (uint8_t)(c.has_loc ? 1 : 0)};
            }
            if (!c.has_loc) unplaced.push_back({ci, c});
        };
        sc.pin = [&](Pin& p, size_t) { cx.def.pins.push_back(std::move(p)); };
        sc.net = [&](Net& n, size_t) {
            tally.net(n);
            for (auto& s : n.segs) { if (s.geo == 3) used_vias.insert(s.gvia); for (auto& e : s.el) if (e.k == EK::VIA) used_vias.insert(e.via); }
        };
        if (!scan_def(pos[0], cx.def, sc, err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }
    }
    const size_t n_comps_all = cx.def.n_comps, n_nets_all = cx.def.n_nets;
    // every component / net record, in file order: from memory, or by another scan of the file
    // prep (may be empty) runs first, streaming on the parsing threads: see DefScan::net_prep
    auto each_comp = [&](const std::function<void(Comp&, size_t)>& prep, const std::function<void(const Comp&, size_t)>& fn) {
        if (!stream) {
            for (size_t i = 0; i < cx.def.comps.size(); ++i) { Comp& c = cx.def.comps[i]; if (prep) prep(c, i); fn(c, i); c.user.reset(); }
            return;
        }
        DefFile tmp; DefScan sc; std::string e; sc.threads = threads;
        sc.comp_prep = prep;
        sc.comp = [&](Comp& c, size_t i) { fn(c, i); };
        sc.stop_after_components = true;
        if (!scan_def(pos[0], tmp, sc, e)) { fprintf(stderr, "ERROR %s\n", e.c_str()); exit(2); }
    };
    auto each_net = [&](const std::function<void(Net&, size_t)>& prep, const std::function<void(const Net&, size_t)>& fn) {
        if (!stream) {
            for (size_t i = 0; i < cx.def.nets.size(); ++i) { Net& n = cx.def.nets[i]; if (prep) prep(n, i); fn(n, i); n.user.reset(); }
            return;
        }
        DefFile tmp; DefScan sc; std::string e; sc.threads = threads;
        sc.net_prep = prep;
        sc.net = [&](Net& n, size_t i) { fn(n, i); };
        if (!scan_def(pos[0], tmp, sc, e)) { fprintf(stderr, "ERROR %s\n", e.c_str()); exit(2); }
    };
    for (auto& w : cx.def.warnings) cx.w(w);
    cx.units = cx.def.units;
    const double t_parse = now_s();
    mem_note("after parse");
    printf("DEF %s: design %s, units %" PRId64 ", %zu components, %zu pins, %zu nets; LEF: %zu layers, %zu vias, %zu macros (%.2fs)\n",
           pos[0].c_str(), cx.def.design.c_str(), cx.units, n_comps_all, cx.def.pins.size(), n_nets_all,
           cx.lef.layers.size(), cx.lef.vias.size(), cx.lef.macros.size(), t_parse - t0);
    {   // ---- DEF content summary
        size_t rows = 0;
        for (auto& it : cx.def.items) if (it.kind == DefItem::STMT && it.text.compare(0, 4, "ROW ") == 0) ++rows;
        const double upm = cx.units > 0 ? (double)cx.units : 1000.0;
        printf("DEF content: %zu rows; %zu nets, %zu without pin connections; %zu vias (%zu on nets, %zu on special nets)\n", rows, tally.nets, tally.no_conn,
               tally.vias, tally.net_vias, tally.vias - tally.net_vias);
        size_t reg_layers = 0, rails = 0;
        for (auto& kv : tally.reg) {
            if (kv.second.wires) ++reg_layers;
            printf("  net wires on %-6s %zu (%zu of zero length), total %.1Lf um\n", kv.first.c_str(), kv.second.wires, kv.second.zero, kv.second.len / upm);
        }
        for (auto& kv : tally.sp) {
            rails += kv.second.rails;
            printf("  special-net wires on %-6s %zu (%zu horizontal), total %.1Lf um\n", kv.first.c_str(), kv.second.wires, kv.second.rails, kv.second.len / upm);
        }
        if (tally.nets && tally.no_conn * 10 >= tally.nets * 9)
            cx.w(std::to_string(tally.no_conn) + " of " + std::to_string(tally.nets) + " nets have no pin connections: the wires are not tied to a netlist (CONNECT / netxcheck cannot confirm them)");
        if (reg_layers >= 2 && tally.net_vias == 0)
            cx.w("net wires on " + std::to_string(reg_layers) + " layers but no via on any net: the layers are not connected");
        for (auto& kv : tally.reg)
            if (kv.second.wires >= 100 && kv.second.zero * 2 >= kv.second.wires)
                cx.w(std::to_string(kv.second.zero) + " of " + std::to_string(kv.second.wires) + " net wires on " + kv.first + " have zero length (routing points, not wires)");
        if (rows >= 4 && tally.special && rails < rows)
            cx.w("special nets hold " + std::to_string(rails) + " horizontal rail segments for " + std::to_string(rows) +
                 " rows (a row-following supply needs " + std::to_string(rows + 1) + "), on " + std::to_string(tally.sp.size()) + " layer(s)");
    }
    if (!rewrite_def.empty()) { if (!write_def(cx.def, rewrite_def, err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; } }
    if (!rewrite_lef.empty())
        for (auto& f : cx.lef.files) if (!write_lef(f, rewrite_lef + "/" + basename_of(f.path), err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }

    // ---- layer map
    if (!map_path.empty()) {
        std::ifstream is(map_path);
        if (!is) { fprintf(stderr, "ERROR cannot read map %s\n", map_path.c_str()); return 2; }
        std::stringstream ss; ss << is.rdbuf();
        if (!cx.map.parse(ss.str())) { fprintf(stderr, "ERROR empty layer map %s\n", map_path.c_str()); return 2; }
    } else cx.map.parse(dos::kSky130Map);
    for (auto& kv : cx.lef.layers) cx.layer_type[kv.first] = kv.second.type;

    // ---- DEF NONDEFAULTRULES widths, VIAS
    for (auto& it : cx.def.items) {
        if (it.kind != DefItem::SECTION) continue;
        if (it.sec == "NONDEFAULTRULES")
            for (auto& rec : it.recs) {
                Tokens r = tokenize(rec);
                if (r.size() < 2) continue;
                for (size_t i = 2; i + 3 < r.size(); ++i)
                    if (r[i] == "+" && r[i + 1] == "LAYER")
                        for (size_t j = i + 3; j + 1 < r.size() && r[j] != "+"; ++j)
                            if (r[j] == "WIDTH") { cx.def_ndr[r[1]][r[i + 2]] = strtoll(r[j + 1].c_str(), nullptr, 10); break; }
            }
        if (it.sec == "VIAS")
            for (auto& rec : it.recs) { dos::ViaGeom g; if (dos::def_via_geometry(rec, g)) cx.vias[g.name] = g; }
    }
    for (auto& kv : cx.lef.vias) {
        if (cx.vias.count(kv.first)) continue;
        dos::ViaGeom g; if (dos::lef_via_geometry(kv.second, (double)cx.units, g)) cx.vias[kv.first] = g;
    }
    for (auto& kv : cx.vias) {
        std::set<std::string> seen;
        for (auto& s : kv.second.shapes) if (!cx.is_cut(s.layer) && !seen.count(s.layer)) { seen.insert(s.layer); kv.second.metals.push_back(s.layer); }
    }

    // ---- which vias / macros are used
    for (auto& n : cx.def.nets) for (auto& s : n.segs) { if (s.geo == 3) used_vias.insert(s.gvia); for (auto& e : s.el) if (e.k == EK::VIA) used_vias.insert(e.via); }
    for (auto& p : cx.def.pins) for (auto& pp : p.ports) for (auto& sh : pp.shapes) if (sh.kind == 2) used_vias.insert(sh.name);

    // ---- library cells
    std::vector<ldb_file_t*> lib_fh;
    for (auto& l : libs) {
        char e[512] = {0};
        ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_SHAPES;
        ldb_file_t* f = ldb_open_opts(l.c_str(), &o, e, sizeof e);
        if (!f) { fprintf(stderr, "ERROR cannot open %s: %s\n", l.c_str(), e); return 2; }
        lib_fh.push_back(f);
    }
    std::vector<LibCell> lib_cells;
    std::unordered_map<std::string, size_t> lib_index;
    std::set<std::string> missing;
    std::function<void(const std::string&)> want = [&](const std::string& name) {
        if (lib_index.count(name) || missing.count(name)) return;
        for (auto* fh : lib_fh) {
            LdbFile* lf = (LdbFile*)fh;
            auto it = lf->cell_index.find(name);
            if (it == lf->cell_index.end()) continue;
            LibCell lc; lc.name = name; lc.src = &lf->cells[it->second];
            double upm = lf->dbu_per_micron > 0 ? lf->dbu_per_micron : 1000.0;
            double sc = (double)cx.units / upm;
            lc.scale = (int64_t)std::llround(sc);
            if (std::fabs(sc - (double)lc.scale) > 1e-9 || lc.scale < 1) { fprintf(stderr, "ERROR library %s unit %g does not divide DEF units %" PRId64 "\n", name.c_str(), upm, cx.units); exit(2); }
            lib_index[name] = lib_cells.size();
            lib_cells.push_back(lc);
            for (auto& in : lc.src->instances) want(in.ref_name);
            return;
        }
        missing.insert(name);
    };
    for (auto& c : cx.def.comps) want(c.macro);
    for (auto& m : macro_order) want(m);
    for (auto& m : missing) if (!cx.lef.macros.count(m)) cx.w("component master " + m + " neither in --cells nor in LEF (empty cell)");
        else cx.w("component master " + m + " not in --cells: written as an empty cell (LEF abstract in " + m + "$LEF)");

    // ---- writer
    oasis_writer::Writer w;
    oasis_writer::Options opt;
    opt.unit = (double)cx.units; opt.strict = strict; opt.cblock_bytes = (size_t)(cblock_mb * (1 << 20));
    opt.string_ram_bytes = (size_t)(spill_mb * 1048576.0); opt.spill_dir = tmp_dir;
    opt.table_block_bytes = (size_t)(table_mb * 1048576.0);
    opt.threads = threads;
    if (!w.open(pos[1], opt)) { fprintf(stderr, "ERROR %s\n", w.error().c_str()); return 2; }
    w.add_top_cell(cx.def.design);
    wfprop(w, dos::P_GLOBAL, {U(dos::kSchemaVersion), S(dos::kWriterName), S(dos::kWriterVersion), S(cx.def.design),
                              U((uint64_t)cx.units), U(n_nets_all), U(n_comps_all), U(cx.def.pins.size())});
    wfprop(w, dos::P_SCHEMA, {U(dos::kSchemaVersion), S("DEF2OASIS")});
    wfprop(w, "LEFDEF_LAYERMAP", {S(cx.map.text)});
    for (size_t f = 0; f < cx.lef.files.size(); ++f) {
        wfprop(w, dos::P_LEF_FILE, {U(f), S(basename_of(cx.lef.files[f].path))});
        for (size_t k = 0; k < cx.lef.files[f].items.size(); ++k)
            wfprop(w, dos::P_LEF_ITEM, {U(f), U(k), S(cx.lef.files[f].items[k])});
    }
    for (auto& kv : cx.map.names) w.layer_name(kv.second, (uint64_t)kv.first.l, (uint64_t)kv.first.d);

    // library cells
    for (auto& lc : lib_cells) write_lib_cell(w, lc);
    for (auto& m : missing) { w.begin_cell(m); w.end_cell(); }
    // via cells
    size_t n_via_cells = 0;
    for (auto& v : used_vias) {
        auto it = cx.vias.find(v);
        w.begin_cell(dos::via_cell_name(v));
        if (it == cx.vias.end()) { cx.w("via " + v + " has no definition (empty via cell)"); w.end_cell(); continue; }
        wprop(w, dos::P_VIA, {S(v), S(it->second.source), S(it->second.text)});
        for (auto& s : it->second.shapes) {
            auto* t = cx.map.find(s.layer, "VIA");
            if (!t) { cx.w("no VIA mapping for layer " + s.layer); continue; }
            for (auto& ld : *t) {
                if (s.pts.size() == 2) w.rectangle((uint64_t)ld.l, (uint64_t)ld.d, std::min(s.pts[0].x, s.pts[1].x), std::min(s.pts[0].y, s.pts[1].y),
                                                   std::abs(s.pts[1].x - s.pts[0].x), std::abs(s.pts[1].y - s.pts[0].y));
                else { std::vector<ldbgeom::Pt> q; for (auto& p : s.pts) q.push_back({p.x, p.y}); w.polygon((uint64_t)ld.l, (uint64_t)ld.d, q.data(), q.size()); }
            }
        }
        w.end_cell();
        ++n_via_cells;
    }
    // LEF abstracts: every macro, unplaced, with LEF PIN/OBS geometry
    size_t n_abs = 0;
    if (abstracts) {
        for (size_t f = 0; f < cx.lef.files.size(); ++f) {
            const LefFile& lf = cx.lef.files[f];
            for (size_t k = 0; k < lf.items.size(); ++k) {
                if (lf.kinds[k] != "MACRO") continue;
                Tokens hdr = tokenize(lf.items[k].substr(0, std::min<size_t>(lf.items[k].size(), 512)));
                if (hdr.size() < 2) continue;
                auto im = cx.lef.macros.find(hdr[1]);
                if (im == cx.lef.macros.end()) continue;
                const LefMacro& m = im->second;
                w.begin_cell(m.name + "$LEF");
                wprop(w, dos::P_LEF_MACRO, {S(m.name), U(f), U(k)});
                const double upm = (double)cx.units;
                for (auto& sh : m.shapes) {
                    LD ld;
                    const std::string pu = sh.pin >= 0 ? "LEFPIN" : "LEFOBS";
                    if (!cx.map.first(sh.layer, pu, ld)) continue;
                    if (sh.kind == 0 && sh.v.size() >= 4) {
                        int64_t x1 = dos::um(std::min(sh.v[0], sh.v[2]), upm), y1 = dos::um(std::min(sh.v[1], sh.v[3]), upm);
                        int64_t x2 = dos::um(std::max(sh.v[0], sh.v[2]), upm), y2 = dos::um(std::max(sh.v[1], sh.v[3]), upm);
                        w.rectangle((uint64_t)ld.l, (uint64_t)ld.d, x1, y1, x2 - x1, y2 - y1);
                    } else if (sh.kind == 1) {
                        std::vector<ldbgeom::Pt> q;
                        for (size_t i = 0; i + 1 < sh.v.size(); i += 2) q.push_back({dos::um(sh.v[i], upm), dos::um(sh.v[i + 1], upm)});
                        if (q.size() < 3) continue;
                        w.polygon((uint64_t)ld.l, (uint64_t)ld.d, q.data(), q.size());
                    } else continue;
                    wprop(w, dos::P_LEF_SHAPE, {S(sh.pin >= 0 ? m.pins[(size_t)sh.pin] : std::string("OBS")), S(sh.layer)});
                }
                for (size_t p = 0; p < m.pins.size(); ++p) {
                    // pin label at the first pin shape
                    for (auto& sh : m.shapes) {
                        if (sh.pin != (int)p || sh.kind != 0 || sh.v.size() < 4) continue;
                        LD ld; if (!cx.map.first(sh.layer, "LEFLABEL", ld)) break;
                        w.text((uint64_t)ld.l, (uint64_t)ld.d, dos::um((sh.v[0] + sh.v[2]) / 2, upm), dos::um((sh.v[1] + sh.v[3]) / 2, upm), m.pins[p]);
                        break;
                    }
                }
                w.end_cell();
                ++n_abs;
            }
        }
    }

    // ---- top cell
    // pre-pass: which segments need the text fallback
    mem_note("before segment records");
    std::vector<Rec> recs;
    size_t n_fallback = 0;
    mem_note("before top cell");
    w.begin_cell(cx.def.design);
    // DEF items
    for (size_t i = 0; i < cx.def.items.size(); ++i) {
        const DefItem& it = cx.def.items[i];
        if (it.kind == DefItem::STMT) { wprop(w, dos::P_DEF_ITEM, {U(i), S("STMT"), S(it.text)}); continue; }
        const bool modelled = it.sec == "COMPONENTS" || it.sec == "PINS" || it.sec == "NETS" || it.sec == "SPECIALNETS";
        wprop(w, dos::P_DEF_ITEM, {U(i), S(modelled ? "MSECTION" : "SECTION"), S(it.sec), S(it.header)});
        for (size_t r = 0; r < it.recs.size(); ++r) wprop(w, dos::P_DEF_ITEM, {U(i), S("REC"), S(it.sec), U(r), S(it.recs[r])});
    }
    // net headers
    each_net([&](Net& n, size_t ni) {
        auto P = std::make_shared<NetPrep>();
        static thread_local std::vector<Rec> trecs;
        tl_warn = &P->warns;
        PV v{U(ni), S(n.name), U(n.special ? 1 : 0), U(n.conns.size())};
        for (auto& c : n.conns) v.push_back(S(c));
        size_t seg = 0;
        for (auto& it : n.items) {
            if (it != "@R") { v.push_back(S(it)); continue; }
            v.push_back(S("@R"));
            size_t cl = seg < n.segs.size() ? (size_t)n.segs[seg].clause : 0;
            while (seg < n.segs.size() && (size_t)n.segs[seg].clause == cl) {
                if (!seg_records(cx, n, n.segs[seg], trecs)) v.push_back(S("@SEG " + std::to_string(seg) + " " + routing_text(n, seg, 1)));
                ++seg;
            }
        }
        tl_warn = nullptr;
        if (needs_chunks(v)) P->header = chunked(v); else P->header = std::move(v);
        n.user = std::move(P);
    }, [&](const Net& n, size_t) {
        const NetPrep& P = *static_cast<const NetPrep*>(n.user.get());
        for (auto& s : P.warns) cx.w(s);
        w.property(dos::P_NETREC, P.header);
    });
    // pin headers
    for (size_t pi = 0; pi < cx.def.pins.size(); ++pi) {
        const Pin& p = cx.def.pins[pi];
        PV v{U(pi), S(p.name)};
        int cur = -1; size_t shape = 0;
        for (auto& it : p.items) {
            if (it == "@PORT") { ++cur; shape = 0; v.push_back(S(it)); continue; }
            if (it == "@S" || it == "@P") {
                if (cur < 0) cur = 0;
                const PinPort& pp = p.ports[(size_t)cur];
                if (it == "@P") { v.push_back(S("@P " + pp.status + " " + std::to_string(pp.at.x) + " " + std::to_string(pp.at.y) + " " + orient_name(pp.orient))); continue; }
                const PinShape& sh = pp.shapes[shape++];
                if (pp.placed) { v.push_back(S("@S")); continue; }
                std::string t = sh.kind == 0 ? "+ LAYER " : sh.kind == 1 ? "+ POLYGON " : "+ VIA ";
                t += sh.name; if (!sh.mods.empty()) t += " " + sh.mods;
                for (auto& q : sh.pts) t += " ( " + std::to_string(q.x) + " " + std::to_string(q.y) + " )";
                v.push_back(S("@ST " + t));
                continue;
            }
            v.push_back(S(it));
        }
        wprop(w, dos::P_PINREC, v);
    }
    mem_note("after net/pin headers");
    // components without a location
    auto comprec = [&](const Comp& c, size_t ci) {
        if (c.has_loc) return;
        PV v{U(ci), S(c.name), S(c.macro)};
        for (auto& it : c.items) v.push_back(S(it == "@PLACE" ? "+ " + c.status : it));
        wprop(w, dos::P_COMPREC, v);
    };
    for (size_t ci = 0; ci < cx.def.comps.size(); ++ci) comprec(cx.def.comps[ci], ci);
    for (auto& u : unplaced) comprec(u.second, u.first);

    // die area (derived)
    if (cx.def.has_die) {
        LD ld = cx.map.die;
        if (cx.def.die.size() == 2) {
            int64_t x1 = std::min(cx.def.die[0].x, cx.def.die[1].x), y1 = std::min(cx.def.die[0].y, cx.def.die[1].y);
            w.rectangle((uint64_t)ld.l, (uint64_t)ld.d, x1, y1, std::abs(cx.def.die[1].x - cx.def.die[0].x), std::abs(cx.def.die[1].y - cx.def.die[0].y));
        } else { std::vector<ldbgeom::Pt> q; for (auto& p : cx.def.die) q.push_back({p.x, p.y}); w.polygon((uint64_t)ld.l, (uint64_t)ld.d, q.data(), q.size()); }
        wprop(w, dos::P_DERIVED, {S("DIEAREA")});
    }

    // components
    auto refbox = [&](const std::string& macro, int64_t& x1, int64_t& y1, int64_t& x2, int64_t& y2) {
        x1 = y1 = x2 = y2 = 0;
        auto im = cx.lef.macros.find(macro);
        const double upm = (double)cx.units;
        if (im != cx.lef.macros.end() && im->second.has_size) {
            x1 = dos::um(-im->second.ox, upm); y1 = dos::um(-im->second.oy, upm);
            x2 = dos::um(im->second.w - im->second.ox, upm); y2 = dos::um(im->second.h - im->second.oy, upm);
            return;
        }
        auto il = lib_index.find(macro);
        if (il != lib_index.end()) {
            const LdbCell* c = lib_cells[il->second].src; const int64_t k = lib_cells[il->second].scale;
            auto ib = c->layer_ext.find({235, 4});
            if (ib != c->layer_ext.end() && ib->second.valid) { x1 = ib->second.xmin * k; y1 = ib->second.ymin * k; x2 = ib->second.xmax * k; y2 = ib->second.ymax * k; return; }
            if (c->cell_ext.valid) { x1 = c->cell_ext.xmin * k; y1 = c->cell_ext.ymin * k; x2 = c->cell_ext.xmax * k; y2 = c->cell_ext.ymax * k; }
        }
        cx.w("no LEF SIZE for " + macro + ": placement reference from the cell extent");
    };
    auto comp_transform = [&](const Comp& c, Transform& t) {
        int64_t bx1, by1, bx2, by2;
        refbox(c.macro, bx1, by1, bx2, by2);
        int64_t ax, ay, bx, by;
        orient_apply(c.orient, bx1, by1, ax, ay); orient_apply(c.orient, bx2, by2, bx, by);
        t.x = c.at.x - std::min(ax, bx); t.y = c.at.y - std::min(ay, by);
        t.angle = 90.0 * (c.orient & 3); t.mirror = c.orient >= 4;
    };
    size_t n_place = 0;
    const std::string kGdsProp = "S_GDS_PROPERTY", kCompProp = dos::P_COMP;
    each_comp([&](Comp& c, size_t ci) {
        if (!c.has_loc) return;
        auto P = std::make_shared<CompPrep>();
        tl_warn = &P->warns;
        comp_transform(c, P->t);
        tl_warn = nullptr;
        PV g{U(61), S(c.name)};
        if (needs_chunks(g)) P->gds = chunked(g); else P->gds = std::move(g);
        PV v{U(ci), S(c.name)};
        for (auto& it : c.items) v.push_back(S(it == "@PLACE" ? "@PLACE " + c.status : it));
        if (needs_chunks(v)) P->rec = chunked(v); else P->rec = std::move(v);
        c.user = std::move(P);
    }, [&](const Comp& c, size_t) {
        if (!c.has_loc) return;
        const CompPrep& P = *static_cast<const CompPrep*>(c.user.get());
        for (auto& s : P.warns) cx.w(s);
        w.placement(c.macro, P.t);
        w.property(kGdsProp, P.gds, true);
        w.property(kCompProp, P.rec);
        ++n_place;
    });

    mem_note("after components");
    // pins
    size_t n_pin_shapes = 0, n_labels = 0;
    for (size_t pi = 0; pi < cx.def.pins.size(); ++pi) {
        const Pin& p = cx.def.pins[pi];
        std::map<std::string, std::pair<int64_t, int64_t>> label_at;   // layer -> centre of its last shape
        std::vector<std::string> label_order;
        for (size_t po = 0; po < p.ports.size(); ++po) {
            const PinPort& pp = p.ports[po];
            if (!pp.placed) continue;
            for (size_t si = 0; si < pp.shapes.size(); ++si) {
                const PinShape& sh = pp.shapes[si];
                if (sh.kind == 2) {
                    if (sh.pts.empty()) continue;
                    Pt at = dos::xf(pp.orient, sh.pts[0], pp.at);
                    Transform t; t.x = at.x; t.y = at.y; t.angle = 90.0 * (pp.orient & 3); t.mirror = pp.orient >= 4;
                    w.placement(dos::via_cell_name(sh.name), t);
                    wprop(w, dos::P_PIN, {U(pi), U(po), U(si), U(0), U(2), S(sh.name), S(sh.mods)});
                    ++n_pin_shapes;
                    continue;
                }
                auto* tg = cx.map.find(sh.name, "PIN");
                if (!tg) { cx.w("no PIN mapping for layer " + sh.name); continue; }
                std::vector<ldbgeom::Pt> q;
                for (auto& s0 : sh.pts) { Pt g = dos::xf(pp.orient, s0, pp.at); q.push_back({g.x, g.y}); }
                int64_t x1 = q[0].x, y1 = q[0].y, x2 = x1, y2 = y1;
                for (auto& g : q) { x1 = std::min(x1, g.x); y1 = std::min(y1, g.y); x2 = std::max(x2, g.x); y2 = std::max(y2, g.y); }
                for (size_t k = 0; k < tg->size(); ++k) {
                    const LD& ld = (*tg)[k];
                    if (sh.kind == 0) w.rectangle((uint64_t)ld.l, (uint64_t)ld.d, x1, y1, x2 - x1, y2 - y1);
                    else w.polygon((uint64_t)ld.l, (uint64_t)ld.d, q.data(), q.size());
                    PV pv{U(pi), U(po), U(si), U(k), U((uint64_t)sh.kind), S(sh.name), S(sh.mods)};
                    if (sh.kind == 1 && q.size() >= 2) { pv.push_back(I(q[0].x)); pv.push_back(I(q[0].y)); pv.push_back(I(q[1].x)); pv.push_back(I(q[1].y)); }
                    wprop(w, dos::P_PIN, pv);
                    ++n_pin_shapes;
                }
                if (!label_at.count(sh.name)) label_order.push_back(sh.name);
                label_at[sh.name] = {(x1 + x2) / 2, (y1 + y2) / 2};
            }
        }
        for (auto& ln : label_order) {
            LD ld; if (!cx.map.first(ln, "LABEL", ld)) continue;
            w.text((uint64_t)ld.l, (uint64_t)ld.d, label_at[ln].first, label_at[ln].second, unescape_name(p.name));
            wprop(w, dos::P_DERIVED, {S("LABEL"), U(pi)});
            ++n_labels;
        }
    }

    // nets
    size_t n_paths = 0, n_vias = 0, n_rects = 0, n_polys = 0;
    const std::string kNetProp = dos::P_NET, kWsegProp = dos::P_WSEG, kDerivedProp = dos::P_DERIVED;
    const char* const kPN[3] = {dos::P_NET, dos::P_WSEG, dos::P_DERIVED};
    each_net([&](Net& n, size_t ni) {
        auto P = std::make_shared<NetPrep>();
        static thread_local std::vector<Rec> trecs;
        tl_warn = &P->warns;
        auto fit = [](PV&& v) -> PV { if (needs_chunks(v)) return chunked(v); return std::move(v); };
        for (size_t si = 0; si < n.segs.size(); ++si) {
            const WireSeg& s = n.segs[si];
            const bool ok = seg_records(cx, n, s, trecs);
            if (!ok) ++P->fallback;
            bool first = true;
            const std::string purpose = n.special ? "SPNET" : "NET";
            for (auto& r : trecs) {
                auto emit_props = [&](WireOp& op) {
                    if (!ok) { op.np = 1; op.pn[0] = kPN[2]; op.pv[0] = fit({S("NET"), U(ni), U(si)}); return; }
                    PV props{S(n.name), U(ni), U(si), U(r.elo), U(r.ehi), U(r.flags)};
                    for (auto x : r.extra) props.push_back(I(x));
                    op.np = 1; op.pn[0] = kPN[0]; op.pv[0] = fit(std::move(props));
                    if (first) {
                        op.np = 2; op.pn[1] = kPN[1];
                        op.pv[1] = fit({U(ni), U(si), U((uint64_t)s.clause), S(s.status), S(s.shield_net), U(s.is_new ? 1 : 0),
                                        S(s.layer), I(s.width), S(s.shape), I(s.style), S(s.taper), I(s.mask), U((uint64_t)s.geo),
                                        S(s.gvia), I(s.gorient)});
                        first = false;
                    }
                };
                if (r.kind == 1) {
                    P->ops.emplace_back();
                    WireOp& op = P->ops.back();
                    op.kind = 1; op.t.x = r.at.x; op.t.y = r.at.y;
                    int o = r.orient < 0 ? 0 : r.orient;
                    op.t.angle = 90.0 * (o & 3); op.t.mirror = o >= 4;
                    op.cell = dos::via_cell_name(r.via);
                    if (r.rep && (r.cols > 1 || r.rows > 1)) {
                        op.rep = true;
                        op.rp = Repetition::lattice(std::max<int64_t>(1, r.cols), r.sx, 0, std::max<int64_t>(1, r.rows), 0, r.sy);
                    }
                    emit_props(op);
                    continue;
                }
                auto* tg = cx.map.find(r.layer, purpose);
                if (!tg || tg->empty()) { cx.w("no " + purpose + " mapping for layer " + r.layer); continue; }
                for (size_t k = 0; k < tg->size(); ++k) {
                    const LD& ld = (*tg)[k];
                    P->ops.emplace_back();
                    WireOp& op = P->ops.back();
                    op.l = (uint64_t)ld.l; op.d = (uint64_t)ld.d;
                    if (r.kind == 0) {
                        op.kind = 0; op.a = {r.pts[0].x, r.pts[0].y}; op.b = {r.pts[1].x, r.pts[1].y};
                        op.hw = r.hw; op.e0 = r.e0; op.e1 = r.e1;
                    } else if (r.kind == 2) {
                        op.kind = 2; op.a = {r.pts[0].x, r.pts[0].y}; op.b = {r.pts[1].x - r.pts[0].x, r.pts[1].y - r.pts[0].y};
                    } else {
                        op.kind = 3; for (auto& p : r.pts) op.poly.push_back({p.x, p.y});
                    }
                    if (k == 0) emit_props(op);
                    else { op.np = 1; op.pn[0] = kPN[2]; op.pv[0] = fit({S("COPY"), U(ni), U(si)}); }
                }
            }
        }
        tl_warn = nullptr;
        n.user = std::move(P);
    }, [&](const Net& n, size_t) {
        const NetPrep& P = *static_cast<const NetPrep*>(n.user.get());
        for (auto& s : P.warns) cx.w(s);
        n_fallback += P.fallback;
        for (const WireOp& op : P.ops) {
            switch (op.kind) {
            case 0: { const ldbgeom::Pt q[2] = {op.a, op.b}; w.path(op.l, op.d, q, 2, op.hw, op.e0, op.e1); ++n_paths; } break;
            case 1: if (op.rep) w.placement(op.cell, op.t, &op.rp); else w.placement(op.cell, op.t); ++n_vias; break;
            case 2: w.rectangle(op.l, op.d, op.a.x, op.a.y, op.b.x, op.b.y); ++n_rects; break;
            default: w.polygon(op.l, op.d, op.poly.data(), op.poly.size()); ++n_polys; break;
            }
            for (int k = 0; k < op.np; ++k)
                w.property(op.pn[k] == kPN[0] ? kNetProp : op.pn[k] == kPN[1] ? kWsegProp : kDerivedProp, op.pv[k]);
        }
    });
    mem_note("after wires");
    w.end_cell();
    if (!w.close()) { fprintf(stderr, "ERROR writing %s: %s\n", pos[1].c_str(), w.error().c_str()); return 2; }
    mem_note("after close");
    const double t_write = now_s();
    printf("OASIS %s: %zu library cells, %zu missing, %zu via cells, %zu LEF abstracts; top: %zu placements, %zu pin shapes, %zu labels,\n"
           "  %zu paths, %zu vias, %zu rects, %zu polygons, %zu segments as text; %" PRIu64 " bytes (%.2fs)\n",
           pos[1].c_str(), lib_cells.size(), missing.size(), n_via_cells, n_abs, n_place, n_pin_shapes, n_labels,
           n_paths, n_vias, n_rects, n_polys, n_fallback, w.stats().bytes, t_write - t_parse);
    for (auto& kv : cx.warn) printf("WARNING (%zux) %s\n", kv.second, kv.first.c_str());

    int rc = 0;
    // ---- connectivity check: per net, union of its wires, vias and pins touching
    if (check_conn) {
        size_t n_open = 0, n_checked = 0;
        if (comp_names.failed()) { fprintf(stderr, "ERROR %s\n", comp_names.error().c_str()); return 2; }
        std::unordered_map<std::string, size_t> comp_index;       // in memory; streaming: comp_names / comp_loc
        for (size_t ci = 0; ci < cx.def.comps.size(); ++ci) comp_index[cx.def.comps[ci].name] = ci;
        std::map<std::string, std::vector<std::pair<std::string, Box>>> pin_boxes;   // net -> (layer, box) of DEF pins
        for (auto& p : cx.def.pins)
            for (auto& pp : p.ports) {
                if (!pp.placed) continue;
                for (auto& sh : pp.shapes) {
                    if (sh.kind != 0 || sh.pts.size() < 2) continue;
                    Pt a = dos::xf(pp.orient, sh.pts[0], pp.at), b = dos::xf(pp.orient, sh.pts[1], pp.at);
                    pin_boxes[p.net].push_back({sh.name, {std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)}});
                }
            }
        each_net(nullptr, [&](const Net& n, size_t) {
            std::vector<std::pair<std::string, Box>> sh;
            std::vector<std::pair<size_t, size_t>> joins;   // shapes of one via instance
            for (size_t si = 0; si < n.segs.size(); ++si) {
                seg_records(cx, n, n.segs[si], recs);
                for (auto& r : recs) {
                    if (r.kind == 0) {
                        int64_t x1 = std::min(r.pts[0].x, r.pts[1].x), x2 = std::max(r.pts[0].x, r.pts[1].x);
                        int64_t y1 = std::min(r.pts[0].y, r.pts[1].y), y2 = std::max(r.pts[0].y, r.pts[1].y);
                        if (y1 == y2) sh.push_back({r.layer, {x1 - r.e0, y1 - r.hw, x2 + r.e1, y1 + r.hw}});
                        else sh.push_back({r.layer, {x1 - r.hw, y1 - r.e0, x1 + r.hw, y2 + r.e1}});
                    } else if (r.kind == 2 || r.kind == 3) {
                        Box b{r.pts[0].x, r.pts[0].y, r.pts[0].x, r.pts[0].y};
                        for (auto& p : r.pts) { b.x1 = std::min(b.x1, p.x); b.y1 = std::min(b.y1, p.y); b.x2 = std::max(b.x2, p.x); b.y2 = std::max(b.y2, p.y); }
                        sh.push_back({r.layer, b});
                    } else {
                        auto it = cx.vias.find(r.via);
                        if (it == cx.vias.end()) continue;
                        int nx = r.rep ? (int)r.cols : 1, ny = r.rep ? (int)r.rows : 1;
                        for (int ix = 0; ix < nx; ++ix) for (int iy = 0; iy < ny; ++iy) {
                            const size_t first = sh.size();
                            for (auto& vs : it->second.shapes) {
                                if (cx.is_cut(vs.layer) || vs.pts.empty()) continue;
                                Pt at{r.at.x + ix * r.sx, r.at.y + iy * r.sy};
                                Box b{INT64_MAX, INT64_MAX, INT64_MIN, INT64_MIN};
                                for (auto& p : vs.pts) { Pt g = dos::xf(r.orient, p, at); b.x1 = std::min(b.x1, g.x); b.y1 = std::min(b.y1, g.y); b.x2 = std::max(b.x2, g.x); b.y2 = std::max(b.y2, g.y); }
                                sh.push_back({vs.layer, b});
                            }
                            for (size_t q = first + 1; q < sh.size(); ++q) joins.push_back({first, q});
                        }
                    }
                }
            }
            auto ip = pin_boxes.find(n.name);
            if (ip != pin_boxes.end()) sh.insert(sh.end(), ip->second.begin(), ip->second.end());
            // component pins (LEF PIN geometry of the placed masters); all ports of a pin are one node
            for (auto& cs : n.conns) {
                Tokens ct = tokenize(cs);
                if (ct.size() < 4 || ct[0] != "(") continue;
                Comp lite; const Comp* cp = nullptr;
                if (!stream) { auto ic = comp_index.find(ct[1]); if (ic != comp_index.end()) cp = &cx.def.comps[ic->second]; }
                else {
                    const uint64_t before = comp_names.size();
                    const uint64_t r = comp_names.intern(ct[1]);
                    if (comp_names.size() == before && r < comp_loc.size()) {   // else: not a component (PIN, or unknown)
                        const CompLoc& l = comp_loc[(size_t)r];
                        lite.macro = macro_order[l.macro]; lite.at = Pt{l.x, l.y}; lite.orient = l.orient; lite.has_loc = l.has_loc != 0;
                        cp = &lite;
                    }
                }
                if (!cp) continue;
                const Comp& c = *cp;
                auto im = cx.lef.macros.find(c.macro);
                if (im == cx.lef.macros.end() || !c.has_loc) continue;
                Transform t; comp_transform(c, t);
                const size_t first = sh.size();
                for (auto& ls : im->second.shapes) {
                    if (ls.pin < 0 || im->second.pins[(size_t)ls.pin] != ct[2] || ls.kind != 0 || ls.v.size() < 4) continue;
                    const double upm = (double)cx.units;
                    int64_t ax, ay, bx, by;
                    orient_apply(c.orient, dos::um(ls.v[0], upm), dos::um(ls.v[1], upm), ax, ay);
                    orient_apply(c.orient, dos::um(ls.v[2], upm), dos::um(ls.v[3], upm), bx, by);
                    sh.push_back({ls.layer, {std::min(ax, bx) + t.x, std::min(ay, by) + t.y, std::max(ax, bx) + t.x, std::max(ay, by) + t.y}});
                }
                for (size_t q = first + 1; q < sh.size(); ++q) joins.push_back({first, q});
            }
            if (sh.size() < 2) return;
            ++n_checked;
            DSU d; for (size_t k = 0; k < sh.size(); ++k) d.add();
            for (auto& j : joins) d.u((int)j.first, (int)j.second);
            // sweep by x within each layer
            std::map<std::string, std::vector<size_t>> by_layer;
            for (size_t k = 0; k < sh.size(); ++k) by_layer[sh[k].first].push_back(k);
            for (auto& kv : by_layer) {
                auto& v = kv.second;
                std::sort(v.begin(), v.end(), [&](size_t a, size_t b) { return sh[a].second.x1 < sh[b].second.x1; });
                for (size_t a = 0; a < v.size(); ++a)
                    for (size_t b = a + 1; b < v.size() && sh[v[b]].second.x1 <= sh[v[a]].second.x2; ++b)
                        if (touch(sh[v[a]].second, sh[v[b]].second)) d.u((int)v[a], (int)v[b]);
            }
            std::set<int> roots; for (size_t k = 0; k < sh.size(); ++k) roots.insert(d.f((int)k));
            if (roots.size() > 1) {
                if (n_open < 10) printf("  open: net %s has %zu connected components\n", n.name.c_str(), roots.size());
                ++n_open;
            }
        });
        printf("connectivity: %zu nets checked (wires, vias, DEF pins, LEF pins of the connected instances), %zu not connected\n", n_checked, n_open);
    }
    for (auto* f : lib_fh) ldb_close(f);
    printf("total %.2fs\n", now_s() - t0);
    return rc;
}
