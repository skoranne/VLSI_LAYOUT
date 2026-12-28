// test_hier_oasout.cpp -- `exec oasout` of a hierarchical Boolean (ldb_hier_write_oasis): the file
// must hold the region of the result, in boxes that do not overlap, so that box areas add up.
// Random hierarchies: arrays, turned and mirrored placements, boxes of a cell over its children,
// twin placements, overlapping placements.  Usage: test_hier_oasout [cases] [seed] [workdir]
#include "layoutdb.h"
#include "hier_engine.hpp"
#include "oasis_writer.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

struct ldb_hier_result; typedef struct ldb_hier_result ldb_hier_result_t;
extern "C" int ldb_hierop_mem(const char*, const char*, int, int, int, int, int64_t, int64_t, ldb_hier_result_t**, char*, size_t);
extern "C" int ldb_hier_keep_result(int, int, ldb_hier_result_t*);
extern "C" int64_t ldb_hier_result_count(const ldb_hier_result_t*);
extern "C" int ldb_hier_result_fill(ldb_hier_result_t*, int32_t*, int64_t);
extern "C" void ldb_hier_result_free(ldb_hier_result_t*);
extern "C" int ldb_hier_write_oasis(int, int, const char*, int64_t, int64_t, int64_t, const char*, char*, size_t);

static std::mt19937_64 rng;
static int64_t R(int64_t a, int64_t b) { return std::uniform_int_distribution<int64_t>(a, b)(rng); }

static void design(const std::string& path, int k) {
    oasis_writer::Writer w; oasis_writer::Options o; o.unit = 1000; w.open(path, o);
    const int nc = (int)R(1, 4); const bool apart = k % 3 != 0;         // apart: placements that keep clear of each other
    auto draw = [&](int n, int64_t s) { for (int i = 0; i < n; ++i) w.rectangle((uint64_t)R(1, 2), 0, R(0, s - 40), R(0, s - 40), R(1, 40), R(1, 40)); };
    std::vector<int64_t> size;
    for (int c = 0; c <= nc; ++c) {
        const bool top = c == nc; const int64_t sub = c ? size.back() : 0;
        w.begin_cell(top ? "TOP" : "C" + std::to_string(c));
        if (!c) { draw((int)R(4, 14), 200); size.push_back(200); w.end_cell(); continue; }
        const int64_t n = top ? 6 : R(2, 3), pitch = apart ? sub + R(0, 20) : sub * 3 / 4;
        oasis_writer::Transform t; t.angle = 90.0 * (double)R(0, 3); t.mirror = R(0, 1) != 0;
        t.x = 4 * sub; t.y = 4 * sub;
        oasis_writer::Repetition rep = oasis_writer::Repetition::lattice(n, pitch, 0, n, 0, pitch);
        w.placement("C" + std::to_string(c - 1), t, &rep);
        if (R(0, 2) == 0) w.placement("C" + std::to_string(c - 1), t, &rep);          // the same again
        const int64_t s = 5 * sub + n * pitch;
        for (int64_t i = R(0, 3); i > 0; --i) w.rectangle((uint64_t)R(1, 2), 0, 3 * sub, 3 * sub + R(0, 3 * sub), 3 * sub, R(1, 30));      // straps
        draw((int)R(0, 3), s); size.push_back(s); w.end_cell();
    }
    w.close();
}
static void take(void* ud, const char*, int, int, int, int64_t x1, int64_t y1, int64_t x2, int64_t y2) { ((std::vector<hb::Box>*)ud)->push_back(hb::Box{ x1, y1, x2, y2 }); }

int main(int argc, char** argv) {
    const int cases = argc > 1 ? atoi(argv[1]) : 150; rng.seed(argc > 2 ? strtoull(argv[2], nullptr, 10) : 1);
    const std::string dir = argc > 3 ? argv[3] : "/tmp", in = dir + "/hier_oasout_in", out = dir + "/hier_oasout_out.oas";
    int fails = 0, hier = 0, flat = 0, none = 0;
    const char* ops[4] = { "OR", "AND", "NOT", "XOR" };
    for (int k = 0; k < cases; ++k) {
        const std::string f = in + std::to_string(k) + ".oas"; design(f, k);
        const char* op = ops[k % 8 < 5 ? 0 : k % 8 - 4]; char eb[256] = "";
        ldb_hier_result_t* r = nullptr;
        if (ldb_hierop_mem(f.c_str(), op, 1, 0, 2, 0, 0, 0, &r, eb, sizeof eb) || !r) { printf("FAIL case %d %s: %s\n", k, op, eb); ++fails; std::remove(f.c_str()); continue; }
        const int kept = ldb_hier_keep_result(1, 1, r);
        const int64_t n = ldb_hier_result_count(r); std::vector<int32_t> q((size_t)(4 * n)); std::vector<hb::Box> want;
        if (ldb_hier_result_fill(r, q.data(), n)) { printf("FAIL case %d fill\n", k); ++fails; }
        for (int64_t i = 0; i < n; ++i) want.push_back(hb::Box{ q[(size_t)(4 * i)], q[(size_t)(4 * i + 1)], q[(size_t)(4 * i + 2)], q[(size_t)(4 * i + 3)] });
        ldb_hier_result_free(r); std::remove(f.c_str());
        if (!kept) { ++none; continue; }
        const int rc = ldb_hier_write_oasis(1, 1, out.c_str(), 7, 0, 1000, "x", eb, sizeof eb);
        if (rc == 1) { ++flat; continue; }                  // the caller writes the flat boxes
        std::vector<hb::Box> got; ldb_file_t* lf = rc ? nullptr : ldb_open(out.c_str(), eb, sizeof eb);
        if (!lf) { printf("FAIL case %d %s: rc=%d %s\n", k, op, rc, eb); ++fails; continue; }
        ldb_iterate_boxes_flat(lf, take, &got); ldb_close(lf); ++hier;
        long double sum = 0; for (auto& b : got) sum += (long double)(b.x2 - b.x1) * (long double)(b.y2 - b.y1);
        const auto m = hb::region_merge(want), g = hb::region_merge(got);
        const bool same = hb::region_op(m, g, hb::OP_XOR).empty();
        if (!same || sum != hb::region_area(m)) { printf("FAIL case %d %s: %s, box areas %.0Lf, region %.0Lf\n", k, op, same ? "same region" : "another region", sum, hb::region_area(m)); ++fails; }
    }
    std::remove(out.c_str());
    printf("%s test_hier_oasout: %d cases, %d written as cells, %d as flat boxes, %d not kept, %d failures\n", fails || !hier ? "FAIL" : "PASS", cases, hier, flat, none, fails);
    return fails || !hier;
}
