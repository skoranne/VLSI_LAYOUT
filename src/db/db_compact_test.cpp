#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "compact_boxes.hpp"
#include <cstdio>
#include <cinttypes>
#include <cstdlib>

int main(int argc, char** argv){
    if(argc < 2){ fprintf(stderr, "usage: %s <file>\n", argv[0]); return 2; }
    char err[512];
    ldb_file_t* f = ldb_open(argv[1], err, sizeof(err));
    if(!f){ fprintf(stderr, "open failed: %s\n", err); return 1; }
    auto* lf = (LdbFile*)f;
    long total = 0, total_dec = 0, bad = 0;
    long cells_big = 0;
    for(auto& c : lf->cells){
        if(c.boxes.size() >= 1024){
            cells_big++;
            auto enc = compact::encode_boxes(c.boxes);
            auto dec = compact::decode_boxes(enc);
            total_dec += (long)dec.size();
            if(dec.size() != c.boxes.size()){
                bad++;
                fprintf(stderr, "CELL %s: n=%zu dec=%zu MISMATCH\n", c.name.c_str(), c.boxes.size(), dec.size());
                if(bad < 3){
                    for(size_t i = 0; i < 4 && i < c.boxes.size(); i++)
                        fprintf(stderr, "  in  [%ld] l=%d d=%d k=%d x=%" PRId64 " y=%" PRId64 "\n", i, c.boxes[i].layer, c.boxes[i].datatype, c.boxes[i].kind, c.boxes[i].x1, c.boxes[i].y1);
                    for(size_t i = 0; i < 4 && i < dec.size(); i++)
                        fprintf(stderr, "  out [%ld] l=%d d=%d k=%d x=%" PRId64 " y=%" PRId64 "\n", i, dec[i].layer, dec[i].datatype, dec[i].kind, dec[i].x1, dec[i].y1);
                }
            }
        }
        total += (long)c.boxes.size();
    }
    fprintf(stderr, "total boxes=%ld, cells>=1024=%ld, decode total=%ld, mismatched cells=%ld\n", total, cells_big, total_dec, bad);
    ldb_close(f);
    return 0;
}
