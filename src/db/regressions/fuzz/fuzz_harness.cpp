// Fuzz / bomb harness for the layout DB readers (regressions/fuzz/run_fuzz.sh).
//
//   fuzz_harness FILE MODE
//     MODE 0 open only, 1 flat boxes, 2 whole extent, 3 print hierarchy, 4 hierarchical extent,
//          5 hierarchical boxes, 6 flat polygons, 7 stream boxes, 8 layer summary, 9 write OASIS + GDS,
//          10 MAGPARSER loader: geometry-only low-memory open, layer-major flatten plan (consuming),
//             every layer filled; hierarchical boxes when the plan does not apply
//
// LDB_FUZZ_CAP (default 2e7) caps the callbacks; LDB_MAX_FLAT defaults to 4 * LDB_FUZZ_CAP.
// Exit status: 0 ok, 1 clean error (message printed as "ERR ..."), 3 callback cap reached (the
// file flattens to more than LDB_FUZZ_CAP shapes: bounded time, not a failure). Anything else
// (a signal, std::terminate, a sanitizer report) is a failure of the reader.
#include "layoutdb.h"
#include "layoutdb_hier.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

static long long g_cnt = 0, g_cap = 20000000;
static void hit() { if (++g_cnt > g_cap) { printf("cap hit\n"); fflush(stdout); std::_Exit(3); } }
static void box_cb(void*, const char*, int, int, int, int64_t, int64_t, int64_t, int64_t) { hit(); }
static void poly_cb(void*, const char*, int, int, int, int, const int64_t*, const int64_t*) { hit(); }
static void sum_cb(void*, int, int, int64_t, int64_t, int64_t) { hit(); }

// weak: the harness also links against older libraries (before/after comparisons)
extern "C" const char* ldb_last_error(void) __attribute__((weak));

static int report(int rc, const char* what) {
    if (rc < 0) { printf("ERR %s: %s\n", what, ldb_last_error ? ldb_last_error() : "(no message)"); return 1; }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: fuzz_harness FILE MODE [OUTDIR]\n"); return 2; }
    if (const char* c = getenv("LDB_FUZZ_CAP")) g_cap = atoll(c);
    // Flat-expansion budget of the library (LDB_MAX_FLAT, unlimited by default): 4x the callback
    // cap, so a small DAG that flattens to 2^40 shapes is rejected before the walk (rc 1)
    // instead of being walked up to the cap.
    if (!getenv("LDB_MAX_FLAT")) setenv("LDB_MAX_FLAT", std::to_string(4 * g_cap).c_str(), 1);
    const int mode = atoi(argv[2]);
    char e[512];
    if (mode == 7) {
        int rc = ldb_stream_boxes(argv[1], box_cb, nullptr, e, sizeof e);
        const bool bad = rc < 0; long long n = 0;
        if (bad) printf("ERR %s\n", e);
        // the same through the parser thread: it must end, and agree
        auto batch = [](void* ud, int, int, const int32_t*, int64_t k) { *(long long*)ud += k; return 0; };
        const int rb = ldb_stream_batches(argv[1], batch, &n, e, sizeof e);
        if ((rb < 0) != bad && rb != 4) { printf("ERR batches rc=%d boxes rc=%d: %s\n", rb, rc, e); std::abort(); }
        if (bad) return 1;
        printf("ok stream rc=%d boxes=%lld batches rc=%d boxes=%lld\n", rc, g_cnt, rb, n);
        return 0;
    }
    if (mode == 10) {
        ldb_open_opts_t o; memset(&o, 0, sizeof o);
        o.flags = LDB_OPEN_GEOMETRY_ONLY | LDB_OPEN_LOW_MEMORY; o.large_cell_box_threshold = UINT64_MAX / 2;
        ldb_file_t* f = ldb_open_opts(argv[1], &o, e, sizeof e);
        if (!f) { printf("ERR %s\n", e); return 1; }
        int consumed = 0, bad = 0;
        ldb_flat_plan_t* p = ldb_flat_plan_create(f, nullptr, 1, &consumed);
        if (!p) {
            if (consumed) { printf("ERR plan (model consumed): %s\n", ldb_last_error ? ldb_last_error() : ""); ldb_close(f); return 1; }
            bad = report(ldb_iterate_boxes_hier(f, nullptr, -1, box_cb, nullptr), "boxes_hier (no plan)");
            ldb_close(f);
            printf("ok mode=10 (no plan) callbacks=%lld\n", g_cnt);
            return bad;
        }
        ldb_close(f);
        for (int i = 0; i < ldb_flat_plan_nlayers(p) && !bad; ++i) {
            int l = 0, d = 0; int64_t n = 0;
            if (ldb_flat_plan_layer(p, i, &l, &d, &n) != 0) { printf("ERR plan layer\n"); bad = 1; break; }
            if (g_cnt + n > g_cap) { printf("cap hit\n"); fflush(stdout); std::_Exit(3); }
            g_cnt += n;
            std::vector<int32_t> buf((size_t)n * 4);
            int64_t ext[4], bb[5];
            const int rc = ldb_flat_plan_fill_i32(p, i, buf.data(), n, ext, bb);
            if (rc == 3) { printf("ERR coordinate outside int32 at box %lld\n", (long long)bb[0]); bad = 1; }
            else if (rc != 0) bad = report(-1, "plan fill");
        }
        ldb_flat_plan_free(p);
        printf("ok mode=10 boxes=%lld\n", g_cnt);
        return bad;
    }
    ldb_file_t* f = ldb_open(argv[1], e, sizeof e);
    if (!f) { printf("ERR %s\n", e); return 1; }
    int bad = 0;
    switch (mode) {
    case 0: break;
    case 1: bad = report(ldb_iterate_boxes_flat(f, box_cb, nullptr), "flat"); break;
    case 2: { ldb_extent_t x; bad = report(ldb_extent_whole(f, &x), "extent"); } break;
    case 3: { FILE* nul = fopen("/dev/null", "w"); bad = report(ldb_print_hierarchy(f, nul), "hierarchy"); fclose(nul); } break;
    case 4: { ldb_extent_t x; bad = report(ldb_extent_whole_hier(f, nullptr, &x), "extent_hier"); } break;
    case 5: bad = report(ldb_iterate_boxes_hier(f, nullptr, -1, box_cb, nullptr), "boxes_hier"); break;
    case 6: bad = report(ldb_iterate_polygons_flat(f, poly_cb, nullptr), "polys_flat"); break;
    case 8: bad = report(ldb_layer_summary_hier(f, nullptr, sum_cb, nullptr), "summary"); break;
    case 9: {
        std::string out = argc > 3 ? argv[3] : "/tmp";
        if (ldb_write_oasis(f, (out + "/fz_out.oas").c_str(), e, sizeof e) != 0) { printf("ERR write_oasis %s\n", e); bad = 1; }
        if (ldb_write_gdsii(f, (out + "/fz_out.gds").c_str(), e, sizeof e) != 0) { printf("ERR write_gdsii %s\n", e); bad = 1; }
    } break;
    default: fprintf(stderr, "bad mode\n"); ldb_close(f); return 2;
    }
    printf("ok mode=%d callbacks=%lld\n", mode, g_cnt);
    ldb_close(f);
    return bad;
}
