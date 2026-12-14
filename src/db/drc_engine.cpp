// File   : drc_engine.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: sky130 periphery BEOL DRC (li1, licon, mcon, met1, via, met2, via2, met3, via3, met4,
//          via4, met5). This file holds the C API, the GDSII/OASIS loader, the rule table, the
//          per-rule dispatch with the sky130A_mr.drc values, and the reports (console, CSV,
//          marker OASIS). The geometric checks live in drc_checks.cpp, behind the interface in
//          drc_checks.hpp; see SPEC_edge_checks.md and DRC_SKY130.md.
#include "drc_engine.hpp"
#include "drc_checks.hpp"
#include "layoutdb.h"
#include "oasis_writer.hpp"
#include <cstring>
#include <cstdlib>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace drc {

static double now_s() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// ------------------------------------------------------------------------------------------------
// rule table: id, description, source (SkyWater periphery rule page/value; sky130A_mr.drc line)
struct RuleDef { const char* id; const char* desc; const char* source; };
static const RuleDef kRules[] = {
    {"li.1", "li width < 0.17 (euclidian)", "pdk p035 li.1 0.170; deck 893"},
    {"li.3", "li spacing < 0.17 (euclidian, incl. notch)", "pdk p035 li.3 0.170; deck 897"},
    {"li.5", "li enclosure of licon < 0.08 on two adjacent sides (projection)", "pdk p035 li.5 0.080; deck 902-908"},
    {"li.6", "li area < 0.0561 um2", "pdk p035 li.6 0.0561; deck 911"},
    {"ct.1", "mcon not rectangular", "pdk p035 ct.1; deck 948"},
    {"ct.1_a", "mcon width < 0.17", "pdk p035 ct.1 0.170; deck 953"},
    {"ct.1_b", "mcon edge length > 0.17", "pdk p035 ct.1 0.170; deck 957"},
    {"ct.2", "mcon spacing < 0.19", "pdk p035 ct.2 0.190; deck 961"},
    {"ct.4", "mcon not covered by li", "pdk p035 ct.4 0.000; deck 975"},
    {"m1.1", "met1 width < 0.14", "pdk p038 m1.1 0.140; deck 981"},
    {"m1.2", "met1 spacing < 0.14 (non-huge edges)", "pdk p038 m1.2 0.140; deck 986"},
    {"m1.3ab", "huge met1 (>= 3 um) spacing < 0.28", "pdk p038 m1.3a/b 0.280; deck 991-994"},
    {"791_m1.4", "met1 enclosure of mcon < 0.03 (euclidian)", "pdk p038 m1.4 0.030; deck 1007"},
    {"m1.4", "mcon not covered by met1", "pdk p038 m1.4; deck 1011"},
    {"m1.5", "met1 enclosure of mcon < 0.06 on two adjacent sides (projection)", "pdk p038 m1.5 0.060; deck 1049-1058"},
    {"m1.6", "met1 area < 0.083 um2", "pdk p038 m1.6 0.083; deck 1033"},
    {"m1.7", "met1 hole area < 0.14 um2", "pdk p038 m1.7 0.140; deck 1035"},
    {"via.1a", "via not rectangular", "pdk p039 via.1a; deck 1077"},
    {"via.1a_a", "via width < 0.15", "pdk p039 via.1a 0.150; deck 1081"},
    {"via.1a_b", "via edge length > 0.15", "pdk p039 via.1a 0.150; deck 1086"},
    {"via.2", "via spacing < 0.17", "pdk p039 via.2 0.170; deck 1091"},
    {"via.4a", "met1 enclosure of 0.15 via < 0.055 (euclidian)", "pdk p039 via.4a 0.055; deck 1111"},
    {"via.4a_a", "0.15 via edges not covered by met1", "pdk p039 via.4a; deck 1115"},
    {"via.5a", "met1 enclosure of 0.15 via < 0.085 on two adjacent sides", "pdk p039 via.5a 0.085; deck 1121-1131"},
    {"m2.1", "met2 width < 0.14", "pdk p040 m2.1 0.140; deck 1137"},
    {"m2.2", "met2 spacing < 0.14 (non-huge edges)", "pdk p040 m2.2 0.140; deck 1144"},
    {"m2.3ab", "huge met2 spacing < 0.28", "pdk p040 m2.3a/b 0.280; deck 1149-1152"},
    {"m2.4", "met2 enclosure of via < 0.055 (euclidian)", "pdk p040 m2.4 0.055; deck 1166"},
    {"m2.4_a", "via not covered by met2", "pdk p040 m2.4; deck 1170"},
    {"m2.5", "met2 enclosure of via < 0.085 on two adjacent sides", "pdk p040 m2.5 0.085; deck 1178-1186"},
    {"m2.6", "met2 area < 0.0676 um2", "pdk p040 m2.6 0.0676; deck 1154"},
    {"m2.7", "met2 hole area < 0.14 um2", "pdk p040 m2.7 0.140; deck 1155"},
    {"via2.1a", "via2 not rectangular", "pdk p041 via2.1a; deck 1203"},
    {"via2.1a_a", "via2 width < 0.2", "pdk p041 via2.1a 0.200; deck 1207"},
    {"via2.1a_b", "via2 edge length > 0.2", "pdk p041 via2.1a 0.200; deck 1211"},
    {"via2.2", "via2 spacing < 0.2", "pdk p041 via2.2 0.200; deck 1215"},
    {"via2.4", "met2 enclosure of via2 < 0.04 (euclidian)", "pdk p041 via2.4 0.040; deck 1236"},
    {"via2.4_a", "via2 not covered by met2", "pdk p041 via2.4; deck 1240"},
    {"via2.5", "met2 enclosure of via2 < 0.085 on two adjacent sides", "pdk p041 via2.5 0.085; deck 1242-1248"},
    {"m3.1", "met3 width < 0.3", "pdk p042 m3.1 0.300; deck 1254"},
    {"m3.2", "met3 spacing < 0.3 (non-huge edges)", "pdk p042 m3.2 0.300; deck 1260"},
    {"m3.3cd", "huge met3 spacing < 0.4", "pdk p042 m3.3c/d 0.400; deck 1265-1268"},
    {"m3.4", "met3 enclosure of via2 < 0.065 (euclidian)", "pdk p042 m3.4 0.065; deck 1276"},
    {"m3.4_a", "via2 not covered by met3", "pdk p042 m3.4; deck 1280"},
    {"m3.6", "met3 area < 0.24 um2", "pdk p042 m3.6 0.240; deck 1282"},
    {"m3.7", "met3 hole area < 0.2 um2", "deck 1283 (0.2)"},
    {"via3.1", "via3 not rectangular", "pdk p042 via3.1; deck 1300"},
    {"via3.1_a", "via3 width < 0.2", "pdk p042 via3.1 0.200; deck 1304"},
    {"via3.1_b", "via3 edge length > 0.2", "pdk p042 via3.1 0.200; deck 1308"},
    {"via3.2", "via3 spacing < 0.2", "pdk p042 via3.2 0.200; deck 1313"},
    {"via3.4", "met3 enclosure of via3 < 0.06 (euclidian)", "pdk p042 via3.4 0.060; deck 1317"},
    {"via3.4_a", "via3 not covered by met3", "pdk p042 via3.4; deck 1321"},
    {"via3.5", "met3 enclosure of via3 < 0.09 on two adjacent sides", "pdk p042 via3.5 0.090; deck 1326-1333"},
    {"m4.1", "met4 width < 0.3", "pdk p044 m4.1 0.300; deck 1340"},
    {"m4.2", "met4 spacing < 0.3 (non-huge edges)", "pdk p044 m4.2 0.300; deck 1346"},
    {"m4.5ab", "huge met4 spacing < 0.4", "pdk p044 m4.5a/b 0.400; deck 1353-1356"},
    {"m4.3", "met4 enclosure of via3 < 0.065 (euclidian)", "pdk p044 m4.3 0.065; deck 1364"},
    {"m4.3_a", "via3 not covered by met4", "pdk p044 m4.3; deck 1368"},
    {"m4.4a", "met4 area < 0.24 um2", "pdk p044 m4.4a 0.240; deck 1351"},
    {"m4.7", "met4 hole area < 0.2 um2", "deck 1370 (0.2)"},
    {"via4.1", "via4 not rectangular", "pdk p044 via4.1; deck 1387"},
    {"via4.1_a", "via4 width < 0.8", "pdk p044 via4.1 0.800; deck 1391"},
    {"via4.1_b", "via4 edge length > 0.8", "pdk p044 via4.1 0.800; deck 1395"},
    {"via4.2", "via4 spacing < 0.8", "pdk p044 via4.2 0.800; deck 1400"},
    {"via4.4", "met4 enclosure of via4 < 0.19 (euclidian)", "pdk p044 via4.4 0.190; deck 1419"},
    {"via4.4_a", "via4 not covered by met4", "pdk p044 via4.4; deck 1422"},
    {"m5.1", "met5 width < 1.6", "pdk p044 m5.1 1.600; deck 1428"},
    {"m5.2", "met5 spacing < 1.6", "pdk p044 m5.2 1.600; deck 1430"},
    {"m5.3", "met5 enclosure of via4 < 0.31 (euclidian)", "pdk p044 m5.3 0.310; deck 1432"},
    {"m5.3_a", "via4 not covered by met5", "pdk p044 m5.3; deck 1436"},
    {"m5.4", "met5 area < 4.0 um2", "pdk p044 m5.4 4.000; deck 1443"},
    {"m5.7", "met5 hole area < 0.14 um2", "deck 1444 (0.14)"},
    {"licon_OFFGRID", "licon vertex off the 0.005 um grid", "pdk x.1b; deck 1553"},
    {"li_OFFGRID", "li vertex off the 0.005 um grid", "pdk x.1b; deck 1557"},
    {"ct_OFFGRID", "mcon vertex off grid", "pdk x.1b; deck 1559"},
    {"m1_OFFGRID", "met1 vertex off grid", "pdk x.1b; deck 1563"},
    {"via_OFFGRID", "via vertex off grid", "pdk x.1b; deck 1565"},
    {"m2_OFFGRID", "met2 vertex off grid", "pdk x.1b; deck 1567"},
    {"via2_OFFGRID", "via2 vertex off grid", "pdk x.1b; deck 1569"},
    {"m3_OFFGRID", "met3 vertex off grid", "pdk x.1b; deck 1571"},
    {"via3_OFFGRID", "via3 vertex off grid", "pdk x.1b; deck 1573"},
    {"m4_OFFGRID", "met4 vertex off grid", "pdk x.1b; deck 1577"},
    {"via4_OFFGRID", "via4 vertex off grid", "pdk x.1b; deck 1579"},
    {"m5_OFFGRID", "met5 vertex off grid", "pdk x.1b; deck 1581"},
};


// GDS layer/datatype of the DRC layers
struct DrcLayerMap { int l, d; const char* name; };
static const DrcLayerMap kDrcLayers[] = {
    {67, 20, "li1"}, {66, 44, "licon"}, {67, 44, "mcon"}, {68, 20, "met1"}, {68, 44, "via"}, {69, 20, "met2"},
    {69, 44, "via2"}, {70, 20, "met3"}, {70, 44, "via3"}, {71, 20, "met4"}, {71, 44, "via4"}, {72, 20, "met5"},
    {81, 2, "areaid_ce"}};
static const int kNL = (int)(sizeof(kDrcLayers) / sizeof(kDrcLayers[0]));
static int slot_of(const std::string& n) {
    for (int i = 0; i < kNL; ++i) if (n == kDrcLayers[i].name) return i;
    return -1;
}

struct Engine {
    double dbu = 0.001;   // um per dbu
    std::map<std::string, Layer> layers;
    Layer& L(const std::string& n) { Layer& x = layers[n]; x.name = n; return x; }
    // A flat OASIS file made only of rectangles is read on demand: run() streams the layers of
    // each rule group just before the group and frees them after their last use, so only a few
    // layers are in memory at a time. lazy_path is empty when everything is already loaded.
    std::string lazy_path;
    long long count[kNL] = {};      // boxes per DRC layer in the file
    bool loaded[kNL] = {};
    int passes = 0;
};

// One streaming pass over a flat OASIS file: rectangles on the DRC layers are counted, and those
// on the layers with a non-null dst are appended there. A non-rectangle element on a DRC layer
// sets need_full (its exact outline is needed: the caller falls back to the layout model).
struct StreamPass {
    std::vector<Box>* dst[kNL] = {};
    long long count[kNL] = {};
    bool need_full = false;
    signed char idx[256 * 64];
    StreamPass() {
        memset(idx, -1, sizeof idx);
        for (int i = 0; i < kNL; ++i) idx[kDrcLayers[i].l * 64 + kDrcLayers[i].d] = (signed char)i;
    }
};
static void stream_cb(void* ud, const char*, int layer, int dt, int kind, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    auto* c = (StreamPass*)ud;
    if (c->need_full || layer < 0 || layer >= 256 || dt < 0 || dt >= 64) return;
    int k = c->idx[layer * 64 + dt];
    if (k < 0) return;
    if (kind != 2) { c->need_full = true; return; }
    if (x2 <= x1 || y2 <= y1) return;   // zero-area boxes carry no geometry
    c->count[k]++;
    if (c->dst[k]) c->dst[k]->push_back(Box{(int32_t)x1, (int32_t)y1, (int32_t)x2, (int32_t)y2});
}
// stream the given layers of E.lazy_path into E (exact reserve from the counting pass)
static bool stream_layers(Engine& E, const std::vector<int>& slots) {
    if (slots.empty()) return true;
    StreamPass sp;
    for (int k : slots) {
        std::vector<Box>& v = E.L(kDrcLayers[k].name).boxes;
        release_layer_index(E.L(kDrcLayers[k].name));
        v.reserve(v.size() + (size_t)E.count[k]);
        sp.dst[k] = &v;
    }
    char err[512] = {0};
    int rc = ldb_stream_boxes(E.lazy_path.c_str(), stream_cb, &sp, err, sizeof err);
    E.passes++;
    if (rc != 0 || sp.need_full) { printf("DRC ERROR: re-reading %s failed: %s\n", E.lazy_path.c_str(), err); return false; }
    for (int k : slots) E.loaded[k] = true;
    return true;
}
// hand freed heap pages (band workspaces of the worker threads, freed layers) back to the OS so
// that later rule groups do not inherit them
static void trim_heap() {
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}
static void free_layer(Engine& E, int k) {
    if (E.lazy_path.empty()) return;   // layers given through the API stay (drc_run may run again)
    Layer& L = E.L(kDrcLayers[k].name);
    release_layer_index(L);
    std::vector<Box>().swap(L.boxes);
    std::vector<std::vector<Pt>>().swap(L.polys);
    E.loaded[k] = false;
    trim_heap();
}
// boxes kept in memory at once when the layers are read on demand (16 bytes each)
static const long long kLoadBudget = 24000000;

static int32_t um(double dbu, double v) { return (int32_t)std::llround(v / dbu); }

struct Opts {
    std::string markers, csv, only;
    bool quiet = false;
    int threads = 0;
    long long mem_mb = 1024;
    std::set<std::string> want;
    bool on(const std::string& id) const { return want.empty() || want.count(id); }
};

static Opts parse_opts(const char* s) {
    Opts o;
    std::istringstream is(s ? s : "");
    std::string w;
    while (is >> w) {
        auto p = w.find('=');
        if (p == std::string::npos) continue;
        std::string k = w.substr(0, p), v = w.substr(p + 1);
        if (k == "markers") o.markers = v;
        else if (k == "csv") o.csv = v;
        else if (k == "only" || k == "rules_only") o.only = v;
        else if (k == "quiet") o.quiet = (v != "0");
        else if (k == "threads") o.threads = atoi(v.c_str());
        else if (k == "mem_mb") o.mem_mb = atoll(v.c_str());
    }
    if (!o.only.empty()) {
        std::stringstream ss(o.only); std::string t;
        while (std::getline(ss, t, ',')) if (!t.empty()) o.want.insert(t);
    }
    return o;
}

static int64_t run(Engine& E, const Opts& O) {
    const double dbu = E.dbu;
    CheckEnv env; env.dbu = dbu; env.threads = O.threads; env.quiet = O.quiet; env.mem_mb = O.mem_mb;
    std::map<std::string, std::vector<Marker>> res;
    std::map<std::string, double> secs;
    double t0 = now_s();
    if ((E.layers.count("areaid_ce") && !E.layers["areaid_ce"].empty()) || E.count[slot_of("areaid_ce")] > 0)
        printf("DRC WARNING: areaid:ce (81/2) present: core-area rule variants (li.7/li.8, m2.4_b, ...) are not modelled; "
               "the periphery values are applied everywhere\n");
    Layer &li = E.L("li1"), &licon = E.L("licon"), &mcon = E.L("mcon"), &m1 = E.L("met1"), &v1 = E.L("via"),
          &m2 = E.L("met2"), &v2 = E.L("via2"), &m3 = E.L("met3"), &v3 = E.L("via3"), &m4 = E.L("met4"),
          &v4 = E.L("via4"), &m5 = E.L("met5");
    const int32_t grid = std::max<int32_t>(1, um(dbu, 0.005));
    // run one rule: f(out) appends the markers of rule `id`
    const bool memdbg = getenv("DRC_MEMDEBUG") != nullptr;
    auto hwm_reset = [&]() { if (FILE* q = fopen("/proc/self/clear_refs", "w")) { fputs("5", q); fclose(q); } };
    auto hwm_mb = [&]() -> long {
        long v = -1; char line[256];
        if (FILE* q = fopen("/proc/self/status", "r")) { while (fgets(line, sizeof line, q)) if (!strncmp(line, "VmHWM:", 6)) v = atol(line + 6) / 1024; fclose(q); }
        return v;
    };
    auto rule = [&](const char* id, auto f) {
        if (!O.on(id)) return;
        double t = now_s();
        long base = memdbg ? (hwm_reset(), hwm_mb()) : 0;
        f(res[id]);
        trim_heap();
        if (memdbg) fprintf(stderr, "  mem %-10s base %ld peak %ld MB\n", id, base, hwm_mb());
        secs[id] += now_s() - t;
    };
    auto width = [&](const char* id, Layer& X, double v) { rule(id, [&](std::vector<Marker>& o) { check_width(env, X, um(dbu, v), o); }); };
    auto space = [&](const char* id, Layer& X, double v, bool merged_split, bool as_poly) {
        rule(id, [&](std::vector<Marker>& o) { check_space(env, X, um(dbu, v), merged_split, as_poly, o); });
    };
    auto huge = [&](const char* id_n, const char* id_h, Layer& X, double vn, double vh) {
        if (!O.on(id_n) && !O.on(id_h)) return;
        double t = now_s();
        check_huge_space(env, X, um(dbu, 1.5), grid, um(dbu, vn), um(dbu, vh), O.on(id_n) ? &res[id_n] : nullptr,
                         O.on(id_h) ? &res[id_h] : nullptr);
        secs[id_n] += now_s() - t;
    };
    auto encl = [&](const char* id, Layer& out_, Layer& in, double v) {
        rule(id, [&](std::vector<Marker>& o) { check_enclosure(env, out_, in, um(dbu, v), o); });
    };
    auto adj = [&](const char* id, Layer& out_, Layer& in, double v, double exact_w, bool outer_edges) {
        rule(id, [&](std::vector<Marker>& o) {
            check_adjacent_enclosure(env, out_, in, um(dbu, v), exact_w > 0 ? um(dbu, exact_w) : 0, outer_edges, o);
        });
    };
    auto notcov = [&](const char* id, Layer& cut, Layer& cover) {
        rule(id, [&](std::vector<Marker>& o) { check_not_covered(env, cut, cover, o); });
    };
    auto area = [&](const char* id, Layer& X, double a) {
        rule(id, [&](std::vector<Marker>& o) { check_min_area(env, X, std::llround(a / (dbu * dbu)), o); });
    };
    auto hole = [&](const char* id, Layer& X, double a) {
        rule(id, [&](std::vector<Marker>& o) { check_min_hole(env, X, std::llround(a / (dbu * dbu)), o); });
    };
    auto nonrect = [&](const char* id, Layer& X) { rule(id, [&](std::vector<Marker>& o) { check_non_rectangular(env, X, o); }); };
    auto maxlen = [&](const char* id, Layer& X, double v) {
        rule(id, [&](std::vector<Marker>& o) { check_max_length(env, X, um(dbu, v), true, o); });
    };
    auto offgrid = [&](const char* id, Layer& X) { rule(id, [&](std::vector<Marker>& o) { check_offgrid(env, X, grid, o); }); };

    // rule groups in run order and the layers each reads; on-demand layers are streamed in
    // before a group (with the next groups' layers while they fit the budget) and freed after
    // their last group, together with their off-grid check
    static const char* kStage[][2] = {{"li1", "licon"}, {"mcon", "li1"}, {"met1", "mcon"}, {"via", "met1"},
                                      {"met2", "via"}, {"via2", "met2"}, {"met3", "via2"}, {"via3", "met3"},
                                      {"met4", "via3"}, {"via4", "met4"}, {"met5", "via4"}};
    const int nst = (int)(sizeof(kStage) / sizeof(kStage[0]));
    bool ok_load = true;
    auto stage = [&](int i) {
        if (E.lazy_path.empty() || !ok_load) return;
        std::vector<int> want;
        auto add = [&](int k) { if (k >= 0 && !E.loaded[k] && std::find(want.begin(), want.end(), k) == want.end()) want.push_back(k); };
        for (auto* n : kStage[i]) add(slot_of(n));
        if (want.empty()) return;
        long long live = 0;
        for (int k = 0; k < kNL; ++k) if (E.loaded[k]) live += E.count[k];
        for (int k : want) live += E.count[k];
        for (int j = i + 1; j < nst; ++j)
            for (auto* n : kStage[j]) {
                int k = slot_of(n);
                if (E.loaded[k] || std::find(want.begin(), want.end(), k) != want.end()) continue;
                if (live + E.count[k] > kLoadBudget) { j = nst; break; }
                live += E.count[k];
                want.push_back(k);
            }
        if (!stream_layers(E, want)) ok_load = false;
    };
    auto done = [&](const char* name, const char* og_id) {
        int k = slot_of(name);
        offgrid(og_id, E.L(name));
        free_layer(E, k);
    };

    // li (deck 888-924)
    stage(0);
    width("li.1", li, 0.17);
    space("li.3", li, 0.17, true, false);
    adj("li.5", li, licon, 0.08, 0, false);
    area("li.6", li, 0.0561);
    done("licon", "licon_OFFGRID");
    // mcon (deck 935-976)
    stage(1);
    nonrect("ct.1", mcon);
    width("ct.1_a", mcon, 0.17);
    maxlen("ct.1_b", mcon, 0.17);
    space("ct.2", mcon, 0.19, false, false);
    notcov("ct.4", mcon, li);
    done("li1", "li_OFFGRID");
    // met1 (deck 979-1061)
    stage(2);
    width("m1.1", m1, 0.14);
    huge("m1.2", "m1.3ab", m1, 0.14, 0.28);
    encl("791_m1.4", m1, mcon, 0.03);
    notcov("m1.4", mcon, m1);
    area("m1.6", m1, 0.083);
    hole("m1.7", m1, 0.14);
    adj("m1.5", m1, mcon, 0.06, 0, false);
    done("mcon", "ct_OFFGRID");
    // via (deck 1064-1132)
    stage(3);
    nonrect("via.1a", v1);
    width("via.1a_a", v1, 0.15);
    maxlen("via.1a_b", v1, 0.15);
    space("via.2", v1, 0.17, false, false);
    rule("via.4a", [&](std::vector<Marker>& o) { check_enclosure_exact_width(env, m1, v1, um(dbu, 0.15), um(dbu, 0.055), o); });
    rule("via.4a_a", [&](std::vector<Marker>& o) { check_square_edges_outside(env, v1, um(dbu, 0.15), m1, o); });
    adj("via.5a", m1, v1, 0.085, 0.15, true);
    done("met1", "m1_OFFGRID");
    // met2 (deck 1135-1188)
    stage(4);
    width("m2.1", m2, 0.14);
    huge("m2.2", "m2.3ab", m2, 0.14, 0.28);
    area("m2.6", m2, 0.0676);
    hole("m2.7", m2, 0.14);
    encl("m2.4", m2, v1, 0.055);
    notcov("m2.4_a", v1, m2);
    adj("m2.5", m2, v1, 0.085, 0, false);
    done("via", "via_OFFGRID");
    // via2 (deck 1191-1249)
    stage(5);
    nonrect("via2.1a", v2);
    width("via2.1a_a", v2, 0.2);
    maxlen("via2.1a_b", v2, 0.2);
    space("via2.2", v2, 0.2, false, false);
    encl("via2.4", m2, v2, 0.04);
    notcov("via2.4_a", v2, m2);
    adj("via2.5", m2, v2, 0.085, 0, false);
    done("met2", "m2_OFFGRID");
    // met3 (deck 1252-1286)
    stage(6);
    width("m3.1", m3, 0.3);
    huge("m3.2", "m3.3cd", m3, 0.3, 0.4);
    encl("m3.4", m3, v2, 0.065);
    notcov("m3.4_a", v2, m3);
    area("m3.6", m3, 0.240);
    hole("m3.7", m3, 0.2);
    done("via2", "via2_OFFGRID");
    // via3 (deck 1289-1335)
    stage(7);
    nonrect("via3.1", v3);
    width("via3.1_a", v3, 0.2);
    maxlen("via3.1_b", v3, 0.2);
    space("via3.2", v3, 0.2, false, false);
    encl("via3.4", m3, v3, 0.06);
    notcov("via3.4_a", v3, m3);
    adj("via3.5", m3, v3, 0.09, 0, false);
    done("met3", "m3_OFFGRID");
    // met4 (deck 1338-1373)
    stage(8);
    width("m4.1", m4, 0.3);
    huge("m4.2", "m4.5ab", m4, 0.3, 0.4);
    area("m4.4a", m4, 0.240);
    encl("m4.3", m4, v3, 0.065);
    notcov("m4.3_a", v3, m4);
    hole("m4.7", m4, 0.2);
    done("via3", "via3_OFFGRID");
    // via4 (deck 1376-1423)
    stage(9);
    nonrect("via4.1", v4);
    width("via4.1_a", v4, 0.8);
    maxlen("via4.1_b", v4, 0.8);
    space("via4.2", v4, 0.8, false, true);
    encl("via4.4", m4, v4, 0.19);
    notcov("via4.4_a", v4, m4);
    done("met4", "m4_OFFGRID");
    // met5 (deck 1426-1447)
    stage(10);
    width("m5.1", m5, 1.6);
    space("m5.2", m5, 1.6, false, false);
    encl("m5.3", m5, v4, 0.31);
    notcov("m5.3_a", v4, m5);
    area("m5.4", m5, 4.0);
    hole("m5.7", m5, 0.14);
    done("via4", "via4_OFFGRID");
    done("met5", "m5_OFFGRID");
    // (off-grid vertices, deck 1495-1590: run with each layer's last group above)
    if (!ok_load) { printf("DRC ERROR: layout re-read failed, results incomplete\n"); fflush(stdout); return -1; }
    if (!E.lazy_path.empty() && !O.quiet) printf("DRC layers read on demand: %d pass(es) over %s\n", E.passes, E.lazy_path.c_str());

    // report
    int64_t total = 0;
    for (auto& r : kRules) {
        std::vector<Marker>& m = res[r.id];
        std::sort(m.begin(), m.end(), [](const Marker& a, const Marker& b) {
            return std::tie(a.bb.x1, a.bb.y1, a.bb.x2, a.bb.y2) < std::tie(b.bb.x1, b.bb.y1, b.bb.x2, b.bb.y2); });
        total += (int64_t)m.size();
        if (!O.on(r.id)) continue;
        if (!O.quiet || !m.empty()) {
            if (m.empty()) printf("DRC rule=%-12s count=0\n", r.id);
            else {
                double vmin = 1e300; for (auto& x : m) vmin = std::min(vmin, x.value);
                printf("DRC rule=%-12s count=%zu min_value=%.4f first=(%.3f,%.3f) desc=\"%s\"\n", r.id, m.size(), vmin,
                       m[0].bb.x1 * dbu, m[0].bb.y1 * dbu, r.desc);
            }
        }
    }
    printf("DRC total=%lld time=%.2f s\n", (long long)total, now_s() - t0);
    fflush(stdout);
    if (!O.csv.empty()) {
        FILE* f = fopen(O.csv.c_str(), "w");
        if (!f) { printf("DRC ERROR: cannot write %s\n", O.csv.c_str()); }
        else {
            fprintf(f, "rule,x1,y1,x2,y2,value,e1x1,e1y1,e1x2,e1y2,e2x1,e2y1,e2x2,e2y2\n");
            for (auto& r : kRules)
                for (auto& m : res[r.id]) {
                    fprintf(f, "%s,%.3f,%.3f,%.3f,%.3f,%.5f", r.id, m.bb.x1 * dbu, m.bb.y1 * dbu, m.bb.x2 * dbu, m.bb.y2 * dbu, m.value);
                    for (int k = 0; k < 8; ++k) fprintf(f, ",%.3f", m.e[k] * dbu);
                    fprintf(f, "\n");
                }
            fclose(f);
        }
    }
    if (!O.markers.empty()) {
        // one OASIS layer per rule (1000 + rule index), markers as their bounding boxes
        oasis_writer::Writer w;
        oasis_writer::Options wo; wo.unit = 1.0 / dbu;
        if (!w.open(O.markers, wo)) { printf("DRC ERROR: cannot write %s\n", O.markers.c_str()); }
        else {
            int li_ = 0;
            for (auto& r : kRules) w.layer_name(r.id, 1000 + (li_++), 0);
            w.begin_cell("DRC_MARKERS");
            li_ = 0;
            for (auto& r : kRules) {
                uint64_t lay = 1000 + (li_++);
                for (auto& m : res[r.id]) {
                    int64_t x1 = m.bb.x1, y1 = m.bb.y1, x2 = m.bb.x2, y2 = m.bb.y2;
                    if (x2 - x1 < 2) { x1 -= 1; x2 += 1; }
                    if (y2 - y1 < 2) { y1 -= 1; y2 += 1; }
                    w.rectangle(lay, 0, x1, y1, x2 - x1, y2 - y1);
                }
            }
            w.end_cell();
            if (!w.close()) printf("DRC ERROR: writing %s failed\n", O.markers.c_str());
        }
    }
    return total;
}

}  // namespace drc

// ------------------------------------------------------------------------------------------------
// C API
extern "C" {
void* drc_create(double dbu_um) {
    auto* e = new drc::Engine;
    if (dbu_um > 0) e->dbu = dbu_um;
    return e;
}
void drc_add_boxes(void* h, const char* layer, const int32_t* xyxy, int64_t n) {
    auto* e = (drc::Engine*)h;
    drc::Layer& L = e->L(layer);
    // grow geometrically: the file loader adds one box per call
    if (L.boxes.size() + n > L.boxes.capacity())
        L.boxes.reserve(std::max<size_t>(L.boxes.size() + n, 2 * L.boxes.capacity()));
    for (int64_t i = 0; i < n; ++i) {
        drc::Box b{xyxy[4 * i], xyxy[4 * i + 1], xyxy[4 * i + 2], xyxy[4 * i + 3]};
        if (b.x1 > b.x2) std::swap(b.x1, b.x2);
        if (b.y1 > b.y2) std::swap(b.y1, b.y2);
        if (b.x2 > b.x1 && b.y2 > b.y1) L.boxes.push_back(b);   // zero-area boxes carry no geometry
    }
}
void drc_add_polygon(void* h, const char* layer, const int32_t* xy, int64_t npts) {
    auto* e = (drc::Engine*)h;
    drc::Layer& L = e->L(layer);
    std::vector<drc::Pt> ring;
    ring.reserve(npts);
    for (int64_t i = 0; i < npts; ++i) ring.push_back(drc::Pt{xy[2 * i], xy[2 * i + 1]});
    if (ring.size() > 1 && ring.front().x == ring.back().x && ring.front().y == ring.back().y) ring.pop_back();
    if (ring.size() < 3) return;
    L.polys.push_back(std::move(ring));
}
}

struct DrcLoadCtx { void* h; long long nonman = 0, polys = 0, boxes = 0; };
// one flattened shape: rectangles go to drc_add_boxes, other Manhattan rings to drc_add_polygon
static void drc_load_cb(void* ud, const char*, int layer, int dt, int, int npts, const int64_t* xs, const int64_t* ys) {
    auto* c = (DrcLoadCtx*)ud;
    const char* name = nullptr;
    for (auto& m : drc::kDrcLayers) if (m.l == layer && m.d == dt) name = m.name;
    if (!name || npts < 3) return;
    int n = npts;
    if (n > 1 && xs[0] == xs[n - 1] && ys[0] == ys[n - 1]) --n;
    int64_t x1 = xs[0], x2 = xs[0], y1 = ys[0], y2 = ys[0];
    bool manh = true;
    for (int i = 0; i < n; ++i) {
        x1 = std::min(x1, xs[i]); x2 = std::max(x2, xs[i]); y1 = std::min(y1, ys[i]); y2 = std::max(y2, ys[i]);
        int j = (i + 1) % n;
        if (xs[i] != xs[j] && ys[i] != ys[j]) manh = false;
    }
    if (!manh) { c->nonman++; return; }
    if (n == 4) {
        bool rect = true;
        for (int i = 0; i < 4; ++i) if ((xs[i] != x1 && xs[i] != x2) || (ys[i] != y1 && ys[i] != y2)) rect = false;
        if (rect) { int32_t b[4] = {(int32_t)x1, (int32_t)y1, (int32_t)x2, (int32_t)y2}; drc_add_boxes(c->h, name, b, 1); c->boxes++; return; }
    }
    std::vector<int32_t> xy;
    for (int i = 0; i < n; ++i) { xy.push_back((int32_t)xs[i]); xy.push_back((int32_t)ys[i]); }
    drc_add_polygon(c->h, name, xy.data(), n);
    c->polys++;
}

// OASIS START record: magic, record id 1, version a-string, unit (OASIS real, grid steps per um).
// Returns 0 when it cannot be read.
static double oasis_start_unit(const char* path) {
    FILE* fp = fopen(path, "rb");
    if (!fp) return 0;
    unsigned char b[256];
    size_t n = fread(b, 1, sizeof b, fp);
    fclose(fp);
    static const char magic[] = "%SEMI-OASIS\r\n";
    if (n < 16 || memcmp(b, magic, 13) != 0) return 0;
    size_t p = 13;
    auto uv = [&](uint64_t& v) {
        v = 0; int sh = 0;
        while (p < n) { unsigned char c = b[p++]; v |= (uint64_t)(c & 0x7f) << sh; sh += 7; if (!(c & 0x80)) return true; if (sh > 63) return false; }
        return false;
    };
    uint64_t rec, len, t, a, d;
    if (!uv(rec) || rec != 1 || !uv(len) || p + len > n) return 0;
    p += len;
    if (!uv(t)) return 0;
    switch (t) {
        case 0: return uv(a) ? (double)a : 0;
        case 2: return uv(a) && a ? 1.0 / (double)a : 0;
        case 4: return uv(a) && uv(d) && d ? (double)a / (double)d : 0;
        case 6: { if (p + 4 > n) return 0; float f; memcpy(&f, b + p, 4); return f; }
        case 7: { if (p + 8 > n) return 0; double g; memcpy(&g, b + p, 8); return g; }
        default: return 0;   // negative units are invalid
    }
}

extern "C" {
int64_t drc_load_file(void* h, const char* path) {
    auto* e = (drc::Engine*)h;
    char err[512] = {0};
    if (!getenv("DRC_NO_STREAM")) {
        // flat rectangle-only OASIS: stream it. Files over 64 MB are only counted here; run()
        // reads their layers group by group.
        FILE* fp = fopen(path, "rb");
        long long fsz = 0;
        if (fp) { fseek(fp, 0, SEEK_END); fsz = ftell(fp); fclose(fp); }
        // DRC_LAZY=1 / DRC_NO_LAZY=1 force either mode (testing)
        const bool now = (fsz < (64ll << 20) && !getenv("DRC_LAZY")) || getenv("DRC_NO_LAZY");
        drc::StreamPass sp;
        size_t before[drc::kNL];
        for (int k = 0; k < drc::kNL; ++k) {
            before[k] = e->L(drc::kDrcLayers[k].name).boxes.size();
            if (now) sp.dst[k] = &e->L(drc::kDrcLayers[k].name).boxes;
        }
        int rc = ldb_stream_boxes(path, drc::stream_cb, &sp, err, sizeof err);
        if (rc == 0 && !sp.need_full) {
            long long tot = 0;
            for (int k = 0; k < drc::kNL; ++k) {
                tot += sp.count[k];
                e->count[k] += sp.count[k];
                if (now) e->L(drc::kDrcLayers[k].name).boxes.shrink_to_fit();
            }
            e->passes = 1;
            if (!now) e->lazy_path = path;
            double upm = oasis_start_unit(path);   // the stream reports no unit
            if (upm > 0) e->dbu = 1.0 / upm;
            printf("DRC input %s: %lld box(es), 0 rectilinear polygon(s) (raw shapes, streamed%s), dbu=%g um\n", path, tot,
                   now ? "" : "; layers read on demand", e->dbu);
            fflush(stdout);
            return tot;
        }
        for (int k = 0; k < drc::kNL; ++k) {   // undo a partial load, then read the layout model
            std::vector<drc::Box>& v = e->L(drc::kDrcLayers[k].name).boxes;
            v.resize(before[k]);
            v.shrink_to_fit();
        }
        err[0] = 0;
    }
    ldb_file_t* f = ldb_open(path, err, sizeof err);
    if (!f) { printf("DRC ERROR: %s\n", err); return -1; }
    double upm = ldb_dbu_per_micron(f);
    if (upm > 0) e->dbu = 1.0 / upm;
    DrcLoadCtx c; c.h = h;
    ldb_iterate_polygons_flat(f, drc_load_cb, &c);
    ldb_close(f);
    if (c.nonman) printf("DRC WARNING: %lld non-Manhattan polygon(s) skipped\n", c.nonman);
    printf("DRC input %s: %lld box(es), %lld rectilinear polygon(s) (raw shapes), dbu=%g um\n", path, c.boxes, c.polys, e->dbu);
    fflush(stdout);
    return c.boxes + c.polys;
}
int64_t drc_run(void* h, const char* opts) {
    auto* e = (drc::Engine*)h;
    drc::Opts o = drc::parse_opts(opts);
    return drc::run(*e, o);
}
void drc_destroy(void* h) { delete (drc::Engine*)h; }
int64_t fdrc_create(double dbu_um) { return (int64_t)(intptr_t)drc_create(dbu_um); }
void fdrc_add_boxes(int64_t h, const char* layer, const int32_t* xyxy, int64_t n) { drc_add_boxes((void*)(intptr_t)h, layer, xyxy, n); }
void fdrc_add_polygon(int64_t h, const char* layer, const int32_t* xy, int64_t npts) { drc_add_polygon((void*)(intptr_t)h, layer, xy, npts); }
int64_t fdrc_load_file(int64_t h, const char* path) { return drc_load_file((void*)(intptr_t)h, path); }
int64_t fdrc_run(int64_t h, const char* opts) { return drc_run((void*)(intptr_t)h, opts); }
void fdrc_destroy(int64_t h) { drc_destroy((void*)(intptr_t)h); }
}
