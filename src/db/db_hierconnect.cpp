// db_hierconnect -- polygons and nets of a layer stack of a GDSII / OASIS file, without flattening.
//   db_hierconnect FILE L:D L:D L:D [L:D L:D ...] [--verify [MAXBOXES]] [--at K X Y]
// The members are routing, cut, routing, ...: a cut joins the routing polygons under and over it
// that it overlaps with positive area.  One member alone gives the polygons of that layer.
// Boxes of one layer that meet only in a point are separate polygons, and so separate nets.
//   --verify     flatten (at most MAXBOXES boxes, default 20,000,000), flat union-find, and compare
//                counts and both partitions; exit 1 on a difference
//   --at K X Y   polygon and net number of the shape of member K over the pixel (X, Y) in dbu
#include "layoutdb.h"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: db_hierconnect FILE L:D [L:D L:D ...] [--verify [MAXBOXES]] [--at K X Y]\n"); return 2; }
    std::vector<int> ls, ds; bool verify = false; long long maxb = 20000000;
    std::vector<long long> at;
    for (int i = 2; i < argc; ++i) {
        int l, d;
        if (!strcmp(argv[i], "--verify")) { verify = true; if (i + 1 < argc && argv[i + 1][0] != '-' && !strchr(argv[i + 1], ':')) maxb = atoll(argv[++i]); }
        else if (!strcmp(argv[i], "--at") && i + 3 < argc) { at.push_back(atoll(argv[i + 1])); at.push_back(atoll(argv[i + 2])); at.push_back(atoll(argv[i + 3])); i += 3; }
        else if (sscanf(argv[i], "%d:%d", &l, &d) == 2) { ls.push_back(l); ds.push_back(d); }
        else { fprintf(stderr, "db_hierconnect: unknown argument '%s'\n", argv[i]); return 2; }
    }
    const int n = (int)ls.size();
    if (n < 1 || (n > 1 && n % 2 == 0)) { fprintf(stderr, "db_hierconnect: give one layer, or routing cut routing [cut routing ...]\n"); return 2; }
    char eb[512] = ""; ldb_hiernet_t* h = nullptr; std::vector<int64_t> st((size_t)(8 + 2 * n), 0);
    const auto t0 = std::chrono::steady_clock::now();
    const int rc = ldb_hierconnect(argv[1], ls.data(), ds.data(), n, &h, st.data(), eb, sizeof eb);
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (rc != 0) { fprintf(stderr, "db_hierconnect: rc=%d %s\n", rc, eb); return rc == 3 ? 3 : 1; }
    printf("nets=%lld polygons=%lld cells=%lld elements=%lld references=%lld pair_classes=%lld pair_uses=%lld unions=%lld seconds=%.3f\n",
           (long long)st[0], (long long)st[1], (long long)st[2], (long long)st[3], (long long)st[4], (long long)st[5], (long long)st[6], (long long)st[7], t);
    for (int k = 0; k < n; ++k)
        printf("member %d %d:%d polygons=%lld boxes=%lld\n", k, ls[(size_t)k], ds[(size_t)k], (long long)st[(size_t)(8 + k)], (long long)st[(size_t)(8 + n + k)]);
    int ex = 0;
    for (size_t i = 0; i + 2 < at.size(); i += 3) {
        int64_t xy[2] = { at[i + 1], at[i + 2] }, out[2] = { -1, -1 };
        ldb_hiernet_at(h, (int)at[i], xy, 1, out);
        printf("at member %lld (%lld,%lld): polygon=%lld net=%lld\n", at[i], at[i + 1], at[i + 2], (long long)out[0], (long long)out[1]);
    }
    if (verify) {
        const int v = ldb_hiernet_verify(h, maxb, eb, sizeof eb);
        printf("verify: %s%s%s\n", v == 0 ? "PASS" : v == 2 ? "SKIPPED" : "FAIL", eb[0] ? " " : "", eb);
        if (v != 0 && v != 2) ex = 1;
    }
    ldb_hiernet_free(h);
    return ex;
}
