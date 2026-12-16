// db_metalfill -- stand-alone SKY130 dummy metal fill (metal_fill.cpp; MAGPARSER `exec metalfill`).
//   db_metalfill in.oas|gds [key=value ...]     (options: metal_fill.cpp header, docs/metalfill)
#include "metal_fill.hpp"
#include <cstdio>
#include <string>
int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s in.oas|in.gds [layers=met1,..] [passes=..] [target=] [gmax=] [timing=1] [dc_max=0.05]\n"
                        "       [out=fill.oas] [merged=filled.oas] [merged_drawn=1] [report=] [csv=] [threads=N]\n", argv[0]);
        return 2;
    }
    std::string o;
    for (int i = 2; i < argc; ++i) { o += argv[i]; o += ' '; }
    int rc = mfill_run(argv[1], o.c_str());
    return rc < 0 ? 2 : (rc > 0 ? 1 : 0);
}
