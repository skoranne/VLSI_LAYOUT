// File   : lefdef_model.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Lossless in-memory model of LEF/DEF 5.8 files, used by db_def2oasis (DEF+LEF -> OASIS
//          data lake) and db_oasis2def (OASIS -> DEF + LEF).
//
// Fidelity rule: every token of the input is kept, in order. The parts that carry geometry or
// connectivity are modelled field by field:
//   COMPONENTS (placement), PINS (ports, shapes, placement), NETS / SPECIALNETS (connections,
//   routing as wire segments with points, extensions, vias, RECT patches, VIRTUAL, MASK,
//   SHAPE, STYLE, TAPER, DO arrays, and the special POLYGON / RECT / VIA forms).
// Everything else is kept as the exact token list of each statement (for sections: of each
// "- ... ;" record), which is what the DEF/LEF writer prints back. Clause order inside a
// record is kept: a record is a sequence of items, either the text of a "+ KEYWORD ..." clause
// or a placeholder ("@R" routing clause, "@G" special geometry clause, "@PLACE" component
// placement, "@PORT" / "@S" / "@P" pin port, shape and placement) whose content comes from the
// modelled fields.
#pragma once
#include <cstdint>
#include <map>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace ldm {

using Tokens = std::vector<std::string>;

struct Pt { int64_t x = 0, y = 0; };

// DEF orientation codes 0..7: N W S E FS FW FN FE (mirror about x first, then rotate ccw)
int orient_code(const std::string& o);
const char* orient_name(int c);
void orient_apply(int code, int64_t x, int64_t y, int64_t& ox, int64_t& oy);
// code of (a after b): first apply b, then a
int orient_compose(int a, int b);
int orient_inverse(int c);

// ------------------------------------------------------------------ routing
enum class EK : uint8_t { POINT, VIA, RECT, VIRTUAL };
struct RElem {
    EK k = EK::POINT;
    bool has_ext = false;
    bool star_x = false, star_y = false;
    bool has_do = false;
    int16_t mask = -1;                 // MASK n before this element (-1: none)
    int16_t orient = -1;               // VIA (orient -1: not given)
    int64_t x = 0, y = 0;              // POINT / VIRTUAL coordinates (resolved '*'); VIA: location
    int64_t ext = 0;
    int64_t do_x = 0, do_y = 0, step_x = 0, step_y = 0;
    int64_t r[4] = {0, 0, 0, 0};       // RECT deltas
    std::string via;                   // VIA name
};

// One wire segment: the part of a routing clause from its start (or a NEW) to the next NEW.
// Special nets also have the "geometry" forms + POLYGON / + RECT / + VIA (geo != 0).
struct WireSeg {
    std::string status;          // first segment of a clause: ROUTED FIXED COVER NOSHIELD SHIELD; NEW: ""
    std::string shield_net;      // SHIELD <net>
    bool is_new = false;
    std::string layer;
    int64_t width = -1;          // special nets: route width (-1: none)
    std::string shape;           // + SHAPE
    int style = -1;              // STYLE n / + STYLE n
    std::string taper;           // "" | "TAPER" | "TAPERRULE <rule>"
    int mask = -1;               // geometry forms: + MASK n
    int geo = 0;                 // 0 path form, 1 + POLYGON, 2 + RECT, 3 + VIA
    std::vector<Pt> gpts;        // geometry form points
    std::string gvia; int gorient = -1;
    std::vector<RElem> el;       // path form elements
    int clause = 0;              // index of the routing clause in the net
};

struct Net {
    std::string name;
    bool special = false;
    std::vector<std::string> conns;   // "( comp pin [+ SYNTHESIZED] )" texts, or "MUSTJOIN ( c p )"
    std::vector<std::string> items;   // clause texts and "@R" placeholders, in order
    std::vector<WireSeg> segs;
    std::string ndr;                  // + NONDEFAULTRULE (for widths)
    std::shared_ptr<void> user;       // scan_def: whatever DefScan::net_prep attached
};

// ------------------------------------------------------------------ components and pins
struct Comp {
    std::string name, macro;
    std::vector<std::string> items;   // clause texts; "@PLACE" where the placement clause was
    std::string status;               // PLACED FIXED COVER UNPLACED ("" none)
    Pt at; int orient = 0;
    bool has_loc = false;             // UNPLACED may carry ( x y ) orient as well
    std::shared_ptr<void> user;       // scan_def: whatever DefScan::comp_prep attached
};

struct PinShape {
    int kind = 0;                     // 0 LAYER rect, 1 POLYGON, 2 VIA
    std::string name;                 // layer or via name
    std::string mods;                 // MASK n / SPACING s / DESIGNRULEWIDTH w, as text
    std::vector<Pt> pts;              // rect: 2 points; polygon: n; via: 1
};
struct PinPort {
    std::vector<PinShape> shapes;
    bool placed = false;
    std::string status; Pt at; int orient = 0;
};
struct Pin {
    std::string name;
    std::vector<std::string> items;   // clause texts, "@PORT", "@S", "@P"
    std::vector<PinPort> ports;
    // convenience copies of attributes (also in items)
    std::string net, direction, use;
    bool special = false;
};

// ------------------------------------------------------------------ the DEF file
// Top-level item: a statement, a generic section (header + records + END) or a modelled section.
struct DefItem {
    enum Kind : uint8_t { STMT, SECTION } kind = STMT;
    std::string text;                 // STMT: the statement text (ends with ';' unless END DESIGN)
    std::string sec;                  // SECTION: keyword (VIAS, COMPONENTS, ..., PROPERTYDEFINITIONS)
    std::string header;               // SECTION: header statement text, e.g. "COMPONENTS 221737 ;"
    std::vector<std::string> recs;    // generic SECTION: record texts
    int first = 0, count = 0;         // modelled SECTION: range in comps / pins / nets
};

struct DefFile {
    std::vector<DefItem> items;
    std::vector<Comp> comps;
    std::vector<Pin> pins;
    std::vector<Net> nets;            // NETS and SPECIALNETS records, in file order
    std::string design;
    int64_t units = 0;                // UNITS DISTANCE MICRONS
    bool has_die = false; std::vector<Pt> die;   // DIEAREA (2 points = rect)
    std::vector<std::string> warnings;
    size_t n_comps = 0, n_pins = 0, n_nets = 0;  // records seen by the last parse / scan
};

bool parse_def(const std::string& path, DefFile& d, std::string& err);
// One pass over a DEF (plain or gzip), read through a sliding window: the file is never held
// whole.  Statements and generic sections go to d.items as in parse_def.  The records of the
// modelled sections go to the callbacks, with their index in file order (nets: NETS and
// SPECIALNETS together), and are not stored; a section whose callback is empty is skipped
// without building its records (they are still counted: d.n_comps / n_pins / n_nets, and
// DefItem::first / count).  parse_def is scan_def with callbacks that store everything.
// A DEF too large for memory is processed in several scans (db_def2oasis).
struct DefScan {
    std::function<void(Comp&, size_t)> comp;
    std::function<void(Pin&, size_t)> pin;
    std::function<void(Net&, size_t)> net;
    // Called right after a record is parsed and before its callback, on the thread that parsed it:
    // with threads > 1 concurrently and in any order, so they must only read shared data.  What
    // they leave in Comp::user / Net::user reaches the callback (work moved off the scanning thread).
    std::function<void(Comp&, size_t)> comp_prep;
    std::function<void(Net&, size_t)> net_prep;
    bool stop_after_components = false;   // return at the end of the COMPONENTS section (the counts and
                                          // items of what follows are then not set)
    int threads = 1;      // > 1: the records are parsed by this many worker threads (about 1 MB of DEF
                          // text each, up to 2 * threads + 3 batches in memory); the callbacks are still
                          // called from the scanning thread, in file order
};
bool scan_def(const std::string& path, DefFile& d, const DefScan& sc, std::string& err);
bool write_def(const DefFile& d, const std::string& path, std::string& err);

// ------------------------------------------------------------------ LEF
struct LefRect { std::string layer; int kind = 0; std::vector<double> v; int pin = -1; };   // kind 0 rect, 1 polygon
struct LefMacro {
    std::string name;
    double w = 0, h = 0, ox = 0, oy = 0; bool has_size = false;
    std::vector<std::string> pins;    // pin names in order
    std::vector<std::string> pin_dir, pin_use;
    std::vector<LefRect> shapes;      // PIN port (pin >= 0) and OBS (pin = -1) geometry, microns
    int item = -1;                    // index in LefFile::items
};
struct LefViaShape { std::string layer; int kind = 0; std::vector<double> v; };   // microns
struct LefVia {
    std::string name;
    std::vector<LefViaShape> shapes;  // fixed vias
    // generated vias (VIARULE ...) in a LEF VIA
    bool generated = false;
    std::string rule, bot, cut, top;
    double csx = 0, csy = 0, spx = 0, spy = 0, ebx = 0, eby = 0, etx = 0, ety = 0;
    int rows = 1, cols = 1; double ox = 0, oy = 0, obx = 0, oby = 0, otx = 0, oty = 0;
};
struct LefLayer { std::string name, type; double width = 0, wireext = 0; };
struct LefFile {
    std::string path;
    std::vector<std::string> items;   // every top-level statement / block as one token text
    std::vector<std::string> kinds;   // its first keyword
};
struct Lef {
    std::vector<LefFile> files;
    std::map<std::string, LefLayer> layers;
    std::vector<std::string> layer_order;
    std::unordered_map<std::string, LefVia> vias;
    std::unordered_map<std::string, LefMacro> macros;
    std::map<std::string, std::map<std::string, double>> ndr_width;   // rule -> layer -> width (um)
    double dbu = 0;                   // UNITS DATABASE MICRONS
};

bool parse_lef(const std::string& path, Lef& lef, std::string& err);
// Re-parse the token texts of a LefFile (used by db_oasis2def to rebuild the model)
bool parse_lef_items(const std::vector<std::string>& items, Lef& lef, std::string& err);
bool write_lef(const LefFile& f, const std::string& path, std::string& err);

// ------------------------------------------------------------------ helpers
// Split a text back into tokens (quotes kept, '(' ')' ';' separate)
Tokens tokenize(const std::string& text);
std::string join(const Tokens& t, size_t from = 0, size_t to = (size_t)-1);
// Text of one routing clause (segments [first, first+n) of the net), as DEF prints it
std::string routing_text(const Net& n, size_t first, size_t count);
// Parse single records given as text ("- name ... ;", the trailing ';' optional)
bool parse_comp_text(const std::string& text, Comp& c);
bool parse_pin_text(const std::string& text, Pin& p);
bool parse_net_text(const std::string& text, bool special, Net& n);
// Parse one wire segment written as routing_text() writes a single segment
// ("+ ROUTED layer ..." or "NEW layer ..."; special nets with the width)
bool parse_seg_text(const std::string& text, bool special, WireSeg& s);
// Pin label as KLayout writes it: DEF escapes removed
std::string unescape_name(const std::string& s);

} // namespace ldm
