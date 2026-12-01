// File   : net_xcheck.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Property cross-check of a DEF2OASIS data lake (db_def2oasis, schema in
//          def_oasis_schema.hpp). The geometry of the whole design (routing, vias, pins and the
//          library cells' own metal, flattened) is connected without looking at any property:
//          shapes that overlap or touch on a conductor layer, and cuts that overlap the metal
//          below or above, are one geometric net. The result is then checked against the net
//          properties the file carries (DEF_NET, DEF_PIN, and the LEF pins of each component
//          through the DEF connections):
//            SHORT  two shapes of different nets touch or overlap (directly, or through geometry
//                   that has no net property, such as cell metal): reported at the exact
//                   overlap of the two shapes where the nets meet
//            OPEN   the shapes of one net fall into more than one geometric net: every piece is
//                   reported, with the closest points between the pieces (GAP)
//            PIN_CONFLICT  one shape under the LEF pins of two different nets
//            UNCONNECTED_PIN  metal of a LEF pin that the DEF connects to nothing touches a net
//                   (e.g. power pins of buffers added after the power connections were made)
//          A cell's metal that no LEF pin reaches inside the cell is an internal node: routing
//          or another cell touching it is a SHORT (net name "internal node of <inst>").
//          Each error is a shape in an error OASIS (top cell = DESIGN, layer 1000) carrying a
//          NETX_ERROR property with both net names, so it can be overlaid on the original
//          layout (MAGVIEWER --errors, KLayout).
//
//   CLI: db_netxcheck in.oas [errors.oas] [--csv report.csv] [--max-per-pair N] [--max N]
//   C API (MAGPARSER CONNECT / exec netxcheck / exec defcheck, MAGVIEWER --errors): fnx_* below
//   and fdef_open of def_probe.cpp, which takes a DEF2OASIS file in place of a DEF.
#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace nx {

// error OASIS layers (datatype = kind)
constexpr int kErrLayer = 1000;
enum ErrKind { E_SHORT = 0, E_OPEN = 1, E_GAP = 2, E_PIN_CONFLICT = 3, E_SHORT_SHAPE = 4, E_UNCONNECTED = 5 };
constexpr const char* kErrProp = "NETX_ERROR";     // [kind, net a, net b, layer a, layer b, what a, what b, x1, y1, x2, y2, detail, id]
constexpr const char* kFileProp = "NETXCHECK";     // [version, source file, design, shorts, opens, pin conflicts, unconnected pins]

struct Info {
    bool def2oasis = false;   // global property DEF2OASIS (schema 2+) or LEFDEF_SCHEMA (schema 1)
    int schema = 0;
    std::string writer, version, design;
    int64_t units = 0, nets = 0, comps = 0, pins = 0;
};
// From the file properties only (oasis_tables: fast at any file size).
bool file_info(const std::string& path, Info& info, std::string& err);

struct Options {
    std::string out_oas;               // error OASIS ("" = none)
    std::string csv;                   // CSV of the errors ("" = none)
    size_t max_per_pair = 20;          // SHORT markers per pair of nets
    size_t max_markers = 20000;        // all markers
    size_t report_lines = 20;          // errors listed in the text report
};

struct Stats {
    int64_t conductors = 0, shapes = 0, labeled = 0, probes = 0, probes_unmatched = 0;
    int64_t components = 0, nets = 0, nets_routed = 0, nets_open = 0, open_fragments = 0;
    int64_t short_pairs = 0, short_contacts = 0, pin_conflicts = 0, markers = 0, unconnected_pins = 0;
    double seconds = 0;
};

// 0 = done (errors may have been found: see stats), else failure (err).
int check(const std::string& path, const Options& o, Stats& st, std::string& report, std::string& err);

// Point probes of the routing of every net (as def_probe.cpp makes them from a DEF), from the
// geometry and net properties of a DEF2OASIS file. Layers are indices (1-based) into `routing`.
struct Probe { int64_t net; int32_t layer; int32_t kind; int64_t x, y; };   // net 1-based, kind 0 wire 1 via 2 rect
bool def_probes(const std::string& path, const std::vector<std::string>& routing, std::vector<Probe>& probes,
                std::vector<std::string>& net_names, std::vector<uint8_t>& special, int32_t& units,
                std::map<std::string, int64_t>& skipped, std::string& err);

// Shapes of an error OASIS (or of any OASIS: every box), with their properties as one line.
struct Marker { int64_t x1, y1, x2, y2; int layer, datatype; std::string text; };
bool read_markers(const std::string& path, std::vector<Marker>& out, double& unit, std::string& err);

} // namespace nx

extern "C" {
// 1: DEF2OASIS file (schema, design, writer filled), 0: an OASIS file without it, -1: error (fnx_error)
int32_t fnx_info(const char* path, int32_t* schema, char* design, int32_t dlen, char* writer, int32_t wlen);
// stats (int64[16]): 0 conductors 1 shapes 2 labeled 3 probes 4 probes unmatched 5 components
//   6 nets 7 nets routed 8 open nets 9 open fragments 10 short pairs 11 short contacts
//   12 pin conflicts 13 markers 14 milliseconds 15 unconnected pins touching a net
// out_oas / csv may be "" (none). The text report goes to report (truncated to rlen).
int32_t fnx_check(const char* path, const char* out_oas, const char* csv, int64_t* stats, char* report, int32_t rlen);
int32_t fnx_error(char* buf, int32_t n);
// error markers for a viewer: returns the count (-1 error); unit = database steps per micron
int32_t fnx_markers_open(const char* path, double* unit);
int32_t fnx_marker(int32_t i, int64_t* box, int32_t* layer, int32_t* datatype, char* text, int32_t tlen);
void    fnx_markers_close(void);
}
