// File   : def_oasis_schema.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: The LEF/DEF -> OASIS data-lake schema shared by db_def2oasis and db_oasis2def:
//          property names and value layouts, flag bits, the KLayout-format layer map, and the
//          geometry of DEF/LEF via definitions. See DEF_OASIS_SCHEMA.md for the full description.
#pragma once
#include "lefdef_model.hpp"
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace dos {

// Schema version. 1: first release. 2: adds the global file property DEF2OASIS (written first),
// which tools (MAGPARSER CONNECT / defcheck / netxcheck, MAGVIEWER) use to recognise the file.
constexpr int kSchemaVersion = 3;
constexpr const char* kWriterName = "db_def2oasis";
constexpr const char* kWriterVersion = "2.1";

// ---- property names -------------------------------------------------------------------------
// file:      DEF2OASIS     [schema version, writer, writer version, design, DEF units/um,
//                           #nets (regular + special), #components, #pins]     the global property, first
//            LEFDEF_SCHEMA [version, "DEF2OASIS"]
//            LEF_FILE      [file#, path]
//            LEF_ITEM      [file#, item#, text]                     every top-level LEF statement/block
// top cell:  DEF_ITEM      [item#, "STMT", text] | [item#, "SECTION", sec, header]
//                          | [item#, "REC", sec, rec#, text] | [item#, "MSECTION", sec, header]
//            DEF_NETREC    [net#, name, special, nconns, conn..., item...]      items: clause text | "@R" | "@SEG <seg#> <text>"
//            DEF_PINREC    [pin#, name, item...]       items: clause text | "@PORT" | "@S" | "@ST <shape text>" | "@P STATUS x y ORIENT"
//            DEF_COMPREC   [comp#, name, macro, item...]   components without a placement (UNPLACED without location)
// placement: S_GDS_PROPERTY [61, instance name]  (standard property, as KLayout and Magic write it)
//            DEF_COMP      [comp#, name, item...]       items: clause text | "@PLACE STATUS"
// net shape: DEF_NET       [net name, net#, seg#, elo, ehi, flags, extra...]
//            DEF_WSEG      [net#, seg#, clause#, status, shield, is_new, layer, width, shape, style, taper, mask, geo, via, orient]
// pin shape: DEF_PIN       [pin#, port#, shape#, copy#, kind (0 LAYER, 1 POLYGON, 2 VIA), layer|via, mods
//                           (POLYGON: , x0, y0, x1, y1 first two placed vertices)]
// derived:   DEF_DERIVED   [what]       geometry that is a view of token data (DIEAREA, LABEL, NET text fallback ...)
// via cell:  DEF_VIA       [name, "DEF"|"LEF", text]
// abstract:  LEF_MACRO     [name, file#, item#]   (cell <macro>$LEF), LEF_SHAPE [pin name | "OBS", layer]
// Long strings. KLayout's OASIS reader takes each string inside a CBLOCK from a 64 KiB inflate
// ring and asserts it is shorter than 32 KiB, so a long LEF MACRO block or DEF record would make the
// file unreadable there. A writer splits every string value longer than kMaxStr into a first chunk
// followed by continuation values "@C <rest>"; a reader joins them (join_continuations).
constexpr size_t kMaxStr = 8000;
constexpr const char* kCont = "@C ";
inline void join_continuations(std::vector<std::string>& v) {
    size_t o = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        if (o > 0 && v[i].compare(0, 3, kCont) == 0) { v[o - 1] += v[i].substr(3); continue; }
        if (o != i) v[o] = std::move(v[i]);
        ++o;
    }
    v.resize(o);
}
inline std::vector<std::string> split_long(const std::string& s) {
    std::vector<std::string> r;
    if (s.size() <= kMaxStr) { r.push_back(s); return r; }
    r.push_back(s.substr(0, kMaxStr));
    for (size_t k = kMaxStr; k < s.size(); k += kMaxStr - 3) r.push_back(kCont + s.substr(k, kMaxStr - 3));
    return r;
}

constexpr const char* P_GLOBAL = "DEF2OASIS";
constexpr const char* P_SCHEMA = "LEFDEF_SCHEMA";
constexpr const char* P_LEF_FILE = "LEF_FILE";
constexpr const char* P_LEF_ITEM = "LEF_ITEM";
constexpr const char* P_DEF_ITEM = "DEF_ITEM";
constexpr const char* P_NETREC = "DEF_NETREC";
constexpr const char* P_PINREC = "DEF_PINREC";
constexpr const char* P_COMPREC = "DEF_COMPREC";
constexpr const char* P_COMP = "DEF_COMP";
constexpr const char* P_NET = "DEF_NET";
constexpr const char* P_WSEG = "DEF_WSEG";
constexpr const char* P_PIN = "DEF_PIN";
constexpr const char* P_DERIVED = "DEF_DERIVED";
constexpr const char* P_VIA = "DEF_VIA";
constexpr const char* P_LEF_MACRO = "LEF_MACRO";
constexpr const char* P_LEF_SHAPE = "LEF_SHAPE";

// DEF_NET record kinds (value "extra" layout) are told by the record itself: PATH, PLACEMENT
// (via), RECTANGLE (RECT patch, or special RECT form), POLYGON (special POLYGON form).
// flags:
enum : uint64_t {
    F_LEAD = 1u << 0,          // the record introduces the point element before it (elo = that element)
    F_LEAD_VIRTUAL = 1u << 1,  // ... and that element is VIRTUAL ( x y )
    F_LEAD_EXT = 1u << 2,      // PATH: the start point has an explicit extension (value = path start ext)
    F_END_EXT = 1u << 3,       // PATH: the end point has an explicit extension (value = path end ext)
    F_LEAD_MASK = 1u << 4,     // extra value: MASK of the lead element
    F_MASK = 1u << 5,          // extra value: MASK of the element itself
    F_ORIENT = 1u << 6,        // VIA: an orientation was written
    F_LEAD_STARX = 1u << 7,    // the lead point was written with '*' for x / y
    F_LEAD_STARY = 1u << 8,
    F_STARX = 1u << 9,         // the end point (PATH) was written with '*'
    F_STARY = 1u << 10,
    F_GEO = 1u << 11,          // special-net geometry form (+ POLYGON / + RECT / + VIA)
    F_DO = 1u << 12,           // VIA: DO numX BY numY STEP stepX stepY (extra values)
    F_POINT = 1u << 13,        // zero-length wire "( x y ) ( x y )": an OASIS PATH needs a non-empty point
                               // list, so the piece is a RECTANGLE [x - ext0, y - w/2, x + ext1, y + w/2]
                               // (schema 3); extra values: x, y.  The PATH flags (F_LEAD_EXT, ...) apply.
};
// extra values after flags, in this order when present:
//   [lead mask] [mask] [DO: numX, numY, stepX, stepY] [RECT: anchor x, anchor y] [F_POINT: x, y]
//   [POLYGON (special geometry form): first vertex x, y, second vertex x, y]
// DEF_PIN of a POLYGON pin shape carries the placed first and second vertex the same way (values 7..10).
// A reader rotates the polygon read from the OASIS (writers may start it elsewhere, or reverse it)
// so that it starts at the first vertex and continues with the second, as the DEF wrote it.
inline void restore_vertex_order(std::vector<ldm::Pt>& v, int64_t x0, int64_t y0, int64_t x1, int64_t y1) {
    if (v.size() > 1 && v.front().x == v.back().x && v.front().y == v.back().y) v.pop_back();
    const size_t n = v.size();
    for (size_t k = 0; k < n; ++k) {
        if (v[k].x != x0 || v[k].y != y0) continue;
        std::vector<ldm::Pt> r(n);
        const ldm::Pt& nx = v[(k + 1) % n];
        const bool fwd = (nx.x == x1 && nx.y == y1);
        for (size_t i = 0; i < n; ++i) r[i] = fwd ? v[(k + i) % n] : v[(k + n - i) % n];
        v.swap(r);
        return;
    }
}

// ---- layer map (KLayout LEF/DEF .map format) --------------------------------------------------
//   <lefname> <PURPOSE[,PURPOSE...]> <layer> <datatype>
//   NAME <lefname>/<PURPOSE>[,...] <layer> <datatype>     text labels
//   DIEAREA ALL <layer> <datatype>
struct LD { int l = 0, d = 0; bool operator<(const LD& o) const { return l != o.l ? l < o.l : d < o.d; }
            bool operator==(const LD& o) const { return l == o.l && d == o.d; } };

[[maybe_unused]] static const char* kSky130Map =
    "li1 NET,SPNET,VIA 67 20\n li1 LEFPIN,PIN 67 16\n li1 LEFOBS 67 5\n NAME li1/LABEL,li1/LEFPIN 67 5\n"
    "mcon LEFOBS 67 44\n mcon LEFPIN 67 48\n NAME mcon/LABEL,mcon/LEFPIN 67 48\n"
    "nwell LEFPIN 64 16\n NAME nwell/LABEL,nwell/LEFPIN 64 5\n pwell LEFPIN 122 16\n NAME pwell/LABEL,pwell/LEFPIN 122 5\n"
    "mcon VIA,LEFPIN,PIN 67 44\n via VIA,LEFPIN,PIN 68 44\n via2 VIA,LEFPIN,PIN 69 44\n via3 VIA,LEFPIN,PIN 70 44\n via4 VIA,LEFPIN,PIN 71 44\n"
    "mcon LEFPIN,PIN 67 48\n via LEFPIN,PIN 68 48\n via2 LEFPIN,PIN 69 48\n via3 LEFPIN,PIN 70 48\n via4 LEFPIN,PIN 71 48\n"
    "met1 LEFPIN,NET,SPNET,PIN,VIA 68 20\n met1 LEFPIN,PIN 68 16\n met1 LEFOBS 68 4\n NAME met1/LABEL,met1/LEFPIN 68 5\n"
    "met2 LEFPIN,NET,SPNET,PIN,VIA 69 20\n met2 LEFPIN,PIN 69 16\n met2 LEFOBS 69 4\n NAME met2/LABEL,met2/LEFPIN 69 5\n"
    "met3 LEFPIN,NET,SPNET,PIN,VIA 70 20\n met3 LEFPIN,PIN 70 16\n met3 LEFOBS 70 4\n NAME met3/LABEL,met3/LEFPIN 70 5\n"
    "met4 LEFPIN,NET,SPNET,PIN,VIA 71 20\n met4 LEFPIN,PIN 71 16\n met4 LEFOBS 71 4\n NAME met4/LABEL,met4/LEFPIN 71 5\n"
    "met5 LEFPIN,NET,SPNET,PIN,VIA 72 20\n met5 LEFPIN,PIN 72 16\n met5 LEFOBS 72 4\n NAME met5/LABEL,met5/LEFPIN 72 5\n"
    "DIEAREA ALL 235 4\n";

struct LayerMap {
    std::map<std::pair<std::string, std::string>, std::vector<LD>> m;   // (layer, purpose) -> targets in file order
    std::map<LD, std::string> names;                                    // first (layer.purpose) naming each target
    LD die{235, 4}; bool has_die = false;
    std::string text;                                                   // the map as read (kept in the OASIS)

    bool parse(const std::string& src) {
        text = src;
        std::istringstream is(src);
        std::string line;
        while (std::getline(is, line)) {
            size_t h = line.find('#'); if (h != std::string::npos) line.resize(h);
            std::istringstream ls(line);
            std::string a, b; int l, d;
            if (!(ls >> a >> b >> l >> d)) continue;
            if (a == "DIEAREA") { die = {l, d}; has_die = true; add_name({l, d}, "DIEAREA"); continue; }
            if (a == "NAME") {
                std::istringstream ps(b); std::string item;
                while (std::getline(ps, item, ',')) {
                    size_t s = item.find('/'); if (s == std::string::npos) continue;
                    std::string ln = item.substr(0, s), pu = item.substr(s + 1);
                    add(ln, pu == "LABEL" ? "LABEL" : pu == "LEFPIN" ? "LEFLABEL" : pu + "LABEL", {l, d});
                }
                continue;
            }
            std::istringstream ps(b); std::string pu;
            while (std::getline(ps, pu, ',')) add(a, pu, {l, d});
        }
        return !m.empty();
    }
    void add(const std::string& layer, const std::string& purpose, LD t) {
        auto& v = m[{layer, purpose}];
        for (auto& x : v) if (x == t) return;
        v.push_back(t);
        add_name(t, layer + "." + purpose);
    }
    void add_name(LD t, const std::string& n) { if (!names.count(t)) names[t] = n; }
    const std::vector<LD>* find(const std::string& layer, const std::string& purpose) const {
        auto it = m.find({layer, purpose});
        if (it != m.end()) return &it->second;
        return nullptr;
    }
    // the first target (or none)
    bool first(const std::string& layer, const std::string& purpose, LD& out) const {
        auto* v = find(layer, purpose);
        if (!v || v->empty()) return false;
        out = (*v)[0]; return true;
    }
};

// ---- via geometry ------------------------------------------------------------------------------
struct ViaShape { std::string layer; std::vector<ldm::Pt> pts; };   // 2 points = rect, else polygon
struct ViaGeom {
    std::string name, source, text;   // source "DEF" | "LEF"; text: the defining record / statement
    std::vector<ViaShape> shapes;
    std::vector<std::string> metals;  // non-cut layers, in shape order
};

inline void generated_via(std::vector<ViaShape>& out, const std::string& bot, const std::string& cut, const std::string& top,
                          int64_t csx, int64_t csy, int64_t spx, int64_t spy, int64_t ebx, int64_t eby, int64_t etx, int64_t ety,
                          int64_t rows, int64_t cols, int64_t ox, int64_t oy, int64_t obx, int64_t oby, int64_t otx, int64_t oty,
                          const std::string& pattern) {
    int64_t w = cols * csx + (cols - 1) * spx, h = rows * csy + (rows - 1) * spy;
    int64_t ax = -w / 2, ay = -h / 2;
    out.push_back({bot, {{ax - ebx + ox + obx, ay - eby + oy + oby}, {ax + w + ebx + ox + obx, ay + h + eby + oy + oby}}});
    // PATTERN: rows of hex digits over the cut array (cut omitted where the bit is 0); format
    // "<numRows>_<hex>[_<numRows>_<hex>...]" per LEF/DEF 5.8 (repeat count, hex row pattern).
    std::vector<std::string> prow;
    if (!pattern.empty()) {
        std::vector<std::string> parts; std::string cur;
        for (char c : pattern) { if (c == '_') { parts.push_back(cur); cur.clear(); } else cur.push_back(c); }
        parts.push_back(cur);
        for (size_t i = 0; i + 1 < parts.size(); i += 2) {
            int rep = atoi(parts[i].c_str());
            for (int k = 0; k < rep; ++k) prow.push_back(parts[i + 1]);
        }
    }
    for (int64_t r = 0; r < rows; ++r)
        for (int64_t c = 0; c < cols; ++c) {
            if (!prow.empty() && (size_t)r < prow.size()) {
                const std::string& hx = prow[(size_t)r];
                size_t digit = (size_t)c / 4; int bit = 3 - (int)(c % 4);
                if (digit < hx.size()) {
                    int v = isdigit((unsigned char)hx[digit]) ? hx[digit] - '0' : (toupper((unsigned char)hx[digit]) - 'A' + 10);
                    if (!((v >> bit) & 1)) continue;
                }
            }
            int64_t x1 = ax + c * (csx + spx) + ox, y1 = ay + r * (csy + spy) + oy;
            out.push_back({cut, {{x1, y1}, {x1 + csx, y1 + csy}}});
        }
    out.push_back({top, {{ax - etx + ox + otx, ay - ety + oy + oty}, {ax + w + etx + ox + otx, ay + h + ety + oy + oty}}});
}

// DEF VIAS record "- name + ... ;" (text) -> shapes in DEF units
inline bool def_via_geometry(const std::string& rec, ViaGeom& g) {
    ldm::Tokens r = ldm::tokenize(rec);
    if (r.size() < 2 || r[0] != "-") return false;
    g.name = r[1]; g.source = "DEF"; g.text = rec;
    std::string rule, bot, cut, top, pattern;
    int64_t csx = 0, csy = 0, spx = 0, spy = 0, ebx = 0, eby = 0, etx = 0, ety = 0, rows = 1, cols = 1, ox = 0, oy = 0, obx = 0, oby = 0, otx = 0, oty = 0;
    auto num = [&](size_t i) { return i < r.size() ? (int64_t)strtoll(r[i].c_str(), nullptr, 10) : (int64_t)0; };
    for (size_t i = 2; i < r.size(); ++i) {
        if (r[i] != "+" || i + 1 >= r.size()) continue;
        const std::string& k = r[i + 1];
        size_t a = i + 2;
        if (k == "RECT" || k == "POLYGON") {
            ViaShape s; s.layer = r[a++];
            if (a + 2 < r.size() && r[a] == "+" && r[a + 1] == "MASK") a += 3;
            while (a + 3 < r.size() && r[a] == "(") { s.pts.push_back({num(a + 1), num(a + 2)}); a += 4; }
            g.shapes.push_back(s);
        } else if (k == "VIARULE") rule = r[a];
        else if (k == "CUTSIZE") { csx = num(a); csy = num(a + 1); }
        else if (k == "LAYERS") { bot = r[a]; cut = r[a + 1]; top = r[a + 2]; }
        else if (k == "CUTSPACING") { spx = num(a); spy = num(a + 1); }
        else if (k == "ENCLOSURE") { ebx = num(a); eby = num(a + 1); etx = num(a + 2); ety = num(a + 3); }
        else if (k == "ROWCOL") { rows = num(a); cols = num(a + 1); }
        else if (k == "ORIGIN") { ox = num(a); oy = num(a + 1); }
        else if (k == "OFFSET") { obx = num(a); oby = num(a + 1); otx = num(a + 2); oty = num(a + 3); }
        else if (k == "PATTERN") pattern = r[a];
    }
    if (!rule.empty() || !cut.empty())
        generated_via(g.shapes, bot, cut, top, csx, csy, spx, spy, ebx, eby, etx, ety, rows, cols, ox, oy, obx, oby, otx, oty, pattern);
    return true;
}

inline int64_t um(double v, double upm) { return (int64_t)std::llround(v * upm); }

inline bool lef_via_geometry(const ldm::LefVia& v, double upm, ViaGeom& g) {
    g.name = v.name; g.source = "LEF";
    for (auto& s : v.shapes) {
        ViaShape o; o.layer = s.layer;
        if (s.kind == 0 && s.v.size() >= 4) { o.pts = {{um(std::min(s.v[0], s.v[2]), upm), um(std::min(s.v[1], s.v[3]), upm)}, {um(std::max(s.v[0], s.v[2]), upm), um(std::max(s.v[1], s.v[3]), upm)}}; }
        else for (size_t i = 0; i + 1 < s.v.size(); i += 2) o.pts.push_back({um(s.v[i], upm), um(s.v[i + 1], upm)});
        g.shapes.push_back(o);
    }
    if (v.generated)
        generated_via(g.shapes, v.bot, v.cut, v.top, um(v.csx, upm), um(v.csy, upm), um(v.spx, upm), um(v.spy, upm),
                      um(v.ebx, upm), um(v.eby, upm), um(v.etx, upm), um(v.ety, upm), v.rows, v.cols,
                      um(v.ox, upm), um(v.oy, upm), um(v.obx, upm), um(v.oby, upm), um(v.otx, upm), um(v.oty, upm), "");
    return !g.shapes.empty();
}

inline std::string via_cell_name(const std::string& via) { return "VIA_" + via; }

// transform a point by DEF orientation then translate
inline ldm::Pt xf(int orient, ldm::Pt p, ldm::Pt at) {
    int64_t x, y; ldm::orient_apply(orient < 0 ? 0 : orient, p.x, p.y, x, y);
    return {x + at.x, y + at.y};
}

} // namespace dos
