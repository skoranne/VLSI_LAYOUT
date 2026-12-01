// Probe: dump LAYERNAME (11/12) raw payloads and shape (layer,datatype) counts.
#include "oasis_rec.hpp"
#include <cstdio>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <map>

static uint64_t uvar_at(const uint8_t* p, const uint8_t* end, size_t& q){
    uint64_t v=0; int sh=0;
    while(p+q < end){ uint8_t b=p[q++]; v |= uint64_t(b&0x7f)<<sh; if(!(b&0x80)) return v; sh+=7; if(sh>63) break; }
    return v;
}

int main(int argc, char** argv){
    if(argc < 2){ fprintf(stderr, "usage: %s <file.oas>\n", argv[0]); return 2; }
    int fd = open(argv[1], O_RDONLY);
    struct stat st{}; if(fstat(fd, &st) != 0) return 1;
    void* m = mmap(nullptr, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
    if(m == MAP_FAILED) return 1;
    const uint8_t* data = (const uint8_t*)m;
    oasis_rec::FileInfo info;
    std::map<std::pair<uint64_t,uint64_t>, long> shapes;
    long nshape = 0, nl = 0;
    std::map<uint8_t, long> idcounts;
    auto cb = [&](const oasis_rec::Record& r){
        idcounts[r.id]++;
        if(r.id == 11 || r.id == 12){
            nl++;
            const uint8_t* p = r.data + 1; const uint8_t* end = r.data + r.len;
            size_t q = 0;
            uint64_t l = uvar_at(p, end, q);
            std::string name((const char*)p + q, (size_t)l);
            printf("rec%u payload=%zu name=%s\n", r.id, r.len, name.c_str());
        }
        if(r.is_shape){
            nshape++;
            shapes[{r.layer, r.datatype}]++;
        }
    };
    try {
        oasis_rec::scan(data, st.st_size, true, cb, info);
    } catch (const oasis_codec::ParseError& e){
        fprintf(stderr, "scan error: %s\n", e.msg.c_str());
        return 3;
    }
    printf("--- shapes=%ld layernames=%ld\n", nshape, nl);
    for(auto& kv : idcounts) printf("id %u: %ld\n", kv.first, kv.second);
    int n = 0;
    for(auto& kv : shapes){ printf("L%llu_D%llu %ld\n", (unsigned long long)kv.first.first, (unsigned long long)kv.first.second, kv.second); if(++n > 60) break; }
    return 0;
}
