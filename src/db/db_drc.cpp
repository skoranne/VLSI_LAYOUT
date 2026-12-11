// db_drc: sky130 periphery BEOL DRC (drc_engine, rules of the sky130A_mr.drc deck) on a
// GDSII/OASIS file, flattened.
//   db_drc in.{oas,gds} [markers=out.oas] [csv=out.csv] [only=m1.2,m1.6] [threads=N] [quiet=1]
// Layers: li1 67/20, licon 66/44, mcon 67/44, met1 68/20, via 68/44, met2 69/20, via2 69/44,
// met3 70/20, via3 70/44, met4 71/20, via4 71/44, met5 72/20, areaid_ce 81/2. Rectilinear polygons
// are kept as raw input shapes; non-Manhattan polygons are skipped (counted).
// Exit status: 0 clean, 1 violations, 2 error.
#include "drc_engine.hpp"

#include <cstdio>
#include <string>

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: db_drc in.{oas,gds} [markers=out.oas] [csv=out.csv] [only=ids] [threads=N] [quiet=1]\n");
        return 2;
    }
    void* h = drc_create(0.001);
    if (drc_load_file(h, argv[1]) < 0) { drc_destroy(h); return 2; }
    std::string opts;
    for (int i = 2; i < argc; ++i) { opts += argv[i]; opts += ' '; }
    int64_t t = drc_run(h, opts.c_str());
    drc_destroy(h);
    return t < 0 ? 2 : (t > 0 ? 1 : 0);
}
