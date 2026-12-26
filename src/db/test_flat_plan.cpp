// test_flat_plan.cpp -- the layer-major flatten plan (layoutdb_flatplan.cpp) == the box iterator.
// Random files are built in memory: cells with hundreds of thousands of placements (read in
// parts), arrays of very small cells (many elements per task) and of large ones, placements of
// cells that do not exist, all eight orientations, boxes without area.  For every layer the plan
// must give the boxes of ldb_iterate_boxes_hier in the same order, the same extent and count; the
// layers must come in the order of their first box; the statistics taken on the way must know the
// same number of flat boxes.  Refused: a slanted placement, a cycle.
// usage: test_flat_plan [seed]
#include "layoutdb_internal.hpp"
#include "layoutdb_hier.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <random>
bool ldb_hier_stats_layer(const std::string& path, int l, int d, double& flat, double& handled);
static std::mt19937_64 rng;
static int64_t R(int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); }
static long fails = 0, checks = 0; static size_t total = 0;
static void check(bool ok, const char* what, int k) { ++checks; if (!ok) { ++fails; printf("FAIL %s case=%d\n", what, k); } }

static void add(LdbFile& f, const std::string& name) { f.cell_index[name] = f.cells.size(); f.cells.emplace_back(); f.cells.back().name = name; }
static void box(LdbCell& c, int l, int64_t x, int64_t y, int64_t w, int64_t h) { LdbBoxElem b{}; b.layer = l; b.datatype = l % 3; b.x1 = x; b.y1 = y; b.x2 = x + w; b.y2 = y + h; c.boxes.push_back(b); }
static void place(LdbCell& c, const std::string& name, int64_t cols, int64_t rows) {
    LdbInstance in; in.ref_name = name; in.tr.ox = R(-5000, 5000); in.tr.oy = R(-5000, 5000); in.tr.angle_deg = 90.0 * (double)R(0, 3); in.tr.mirror_x = (int)R(0, 1);
    in.tr.cols = cols; in.tr.rows = rows; if (cols > 1 || rows > 1) { in.tr.dx = R(1, 40); in.tr.dy = R(-3, 3); in.tr.row_dx = R(-3, 3); in.tr.row_dy = R(1, 40); }
    c.instances.push_back(std::move(in));
}
// leaves (one box; a few; many) below middle cells below one or two tops
static void fill(LdbFile& f, int k) {
    f.path = "test_flat_plan_" + std::to_string(k); f.cells.reserve(32);
    const int nl = 6, nm = 3, nt = 1 + (k % 2);
    for (int i = 0; i < nl; ++i) { add(f, "leaf" + std::to_string(i)); LdbCell& c = f.cells.back(); const int64_t n = i == 0 ? 1 : i == 1 ? 3 : i == 2 ? 0 : R(1, i == 3 ? 90000 : 200);
        for (int64_t j = 0; j < n; ++j) box(c, (int)R(1, i == 0 ? 1 : 4), R(-300, 300), R(-300, 300), R(0, 9), R(1, 9)); }
    for (int i = 0; i < nm; ++i) { add(f, "mid" + std::to_string(i)); LdbCell& c = f.cells.back();
        for (int j = 0; j < 5; ++j) box(c, (int)R(2, 6), R(-300, 300), R(-300, 300), R(1, 90), R(1, 90));
        for (int j = 0; j < 20; ++j) { const int64_t q = R(0, 9); place(c, "leaf" + std::to_string(q == 3 ? 4 : q), R(1, 3), R(1, 3)); }   // leaf6..9 do not exist
        if (i) place(c, "mid" + std::to_string(i - 1), R(1, 3), 1); }
    for (int i = 0; i < nt; ++i) { add(f, "top" + std::to_string(i)); LdbCell& c = f.cells.back();
        for (int j = 0; j < 1000; ++j) box(c, (int)R(3, 7), R(-9000, 9000), R(-9000, 9000), R(0, 90), R(1, 90));
        const int n = k % 3 == 0 ? 60000 : 50;               // several parts of 16384
        for (int j = 0; j < n; ++j) { const int64_t w = R(0, 99); place(c, w < 40 ? "leaf0" : w < 70 ? "leaf1" : w < 80 ? "leaf7" : w < 90 ? "leaf2" : "leaf" + std::to_string(R(4, 5)), R(0, 9) ? 1 : R(1, 3), 1); }
        place(c, "leaf0", R(300, 500), R(300, 500)); place(c, "leaf1", R(100, 400), R(100, 400));   // many elements per task
        place(c, "leaf3", R(1, 3), R(1, 4));                                                      // a task or more per element
        place(c, "mid2", R(1, 4), R(1, 4)); place(c, "leaf4", 1, R(1, 900)); }
}
typedef std::map<std::pair<int, int>, std::vector<std::array<int64_t, 4>>> Flat;
struct Walk { Flat m; std::vector<std::pair<int, int>> order; std::map<std::pair<int, int>, double> n; };
static void walk_cb(void* ud, const char*, int l, int d, int, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    Walk& w = *(Walk*)ud; w.n[{ l, d }] += 1; if (x1 == x2 || y1 == y2) return;
    auto& v = w.m[{ l, d }]; if (v.empty()) w.order.push_back({ l, d }); v.push_back({ { x1, y1, x2, y2 } });
}
static void compare(LdbFile& f, int k, int consume) {
    Walk w; check(ldb_iterate_boxes_hier((ldb_file_t*)&f, "", -1, walk_cb, &w) == 0, "iterator", k);
    int used = -1; ldb_flat_plan_t* p = ldb_flat_plan_create((ldb_file_t*)&f, "", consume, &used);
    check(p != nullptr, "plan", k); if (!p) { printf("  %s\n", ldb_last_error()); return; }
    check(used == consume, "consume", k); check(ldb_flat_plan_nlayers(p) == (int)w.order.size() && w.order.size() >= 6, "layers", k);
    for (int i = 0; i < ldb_flat_plan_nlayers(p) && i < (int)w.order.size(); ++i) {
        int l, d; int64_t n; ldb_flat_plan_layer(p, i, &l, &d, &n); check(w.order[(size_t)i] == std::make_pair(l, d), "layer order", k);
        const auto& v = w.m[{ l, d }]; check(n == (int64_t)v.size(), "count", k); total += v.size(); if (n != (int64_t)v.size()) continue;
        std::vector<int32_t> b((size_t)n * 4); int64_t ext[4], bad[5]; check(ldb_flat_plan_fill_i32(p, i, b.data(), n, ext, bad) == 0, "fill", k);
        bool same = true; int64_t e[4] = { INT64_MAX, INT64_MAX, INT64_MIN, INT64_MIN };
        for (size_t j = 0; j < v.size(); ++j) for (size_t c = 0; c < 4; ++c) { same = same && b[4 * j + c] == v[j][c]; e[c] = c < 2 ? std::min(e[c], v[j][c]) : std::max(e[c], v[j][c]); }
        check(same, "boxes", k); check(!memcmp(e, ext, sizeof e), "extent", k);
        double flat = -1, handled = -1; check(ldb_hier_stats_layer(f.path, l, d, flat, handled) && flat == w.n[{ l, d }] && handled > 0, "statistics", k);
    }
    ldb_flat_plan_free(p);
}
int main(int argc, char** argv) {
    rng.seed(argc > 1 ? strtoull(argv[1], nullptr, 10) : 7);
    for (int k = 0; k < 8; ++k) { LdbFile f; fill(f, k); compare(f, k, 0); compare(f, k, 1); }
    for (int k = 0; k < 2; ++k) {
        LdbFile f; fill(f, 3); LdbCell& t = f.cells.back(); int used = -1;
        if (k) place(f.cells[0], "mid1", 1, 1); else t.instances[t.instances.size() / 2].tr.angle_deg = 30;
        const size_t n = t.instances.size();
        ldb_flat_plan_t* p = ldb_flat_plan_create((ldb_file_t*)&f, "", 1, &used);
        check(!p && used == 0 && strstr(ldb_last_error(), k ? "cycle" : "non-orthogonal") && t.instances.size() == n, k ? "a cycle is refused" : "a slant is refused", k);
        if (p) ldb_flat_plan_free(p);
    }
    printf("test_flat_plan: %ld checks, %zu boxes, %ld failures\n", checks, total, fails);
    return fails || total < 1000000;
}
