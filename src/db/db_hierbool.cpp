#include "layoutdb.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
extern "C" int ldb_hierop_file(const char* in, const char* outp, const char* op_s,
                                 int la,int da,int lb,int db,int outl,int outd, int64_t dist,
                                 char* errbuf, size_t errbuf_sz);
static bool parse_ld(const char* s,int &l,int &d){ return std::sscanf(s,"%d:%d",&l,&d)==2; }
int main(int argc,char** argv){
    if(argc!=7 && argc!=8){ fprintf(stderr,"usage: db_hierbool <in.oas> <out.oas> <op:AND|OR|NOT|XOR|COPY|EXTENT|GROW|SHRINK|SIZE> <A.layer:A.dt> <B.layer:B.dt> <OUT.layer:OUT.dt> [dist_db]\n"); return 2; }
    int la,da,lb,db,outl,outd; int64_t dist = (argc==8)? atoll(argv[7]) : 0;
    if(!parse_ld(argv[4],la,da) || !parse_ld(argv[5],lb,db) || !parse_ld(argv[6],outl,outd)){ fprintf(stderr,"bad layer spec\n"); return 2; }
    char err[512]={0};
    int rc = ldb_hierop_file(argv[1],argv[2],argv[3],la,da,lb,db,outl,outd,dist,err,sizeof(err));
    if(rc!=0){ fprintf(stderr,"db_hierbool failed rc=%d: %s\n",rc,err); return rc; }
    fprintf(stdout,"HIERBOOL ok op=%s in=%s out=%s dist=%lld\n", argv[3], argv[1], argv[2], (long long)dist);
    return 0;
}
