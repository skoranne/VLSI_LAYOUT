// db_hierbool: hierarchical Boolean / topological op on one OASIS/GDSII file (HPLAN).
//   AND/OR/NOT/XOR use the context-variant engine (hier_engine.hpp); other ops the legacy engine.
#include "layoutdb.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
static bool parse_ld(const char* s,int &l,int &d){ return std::sscanf(s,"%d:%d",&l,&d)==2; }
static int usage(){
    fprintf(stderr,"usage: db_hierbool [--verify] [--json plan.json] [--shards N --shard-json shards.json] [--preserve C1,C2] [--no-inline] [--report]\n"
                   "                   <in.oas> <out.oas> <op> <A.layer:dt> <B.layer:dt> <OUT.layer:dt> [dist_db]\n"
                   "  op: AND|OR|NOT|XOR (hierarchical, exact); INTERACT|INSIDE|OUTSIDE|TOUCH|CUT|MEET|EQUAL|CONTAINS|\n"
                   "      OVERLAPS|COVERS|COVEREDBY|DISJOINT (+NOT_*) polygon selectors and INSIDE_EDGE|OUTSIDE_EDGE|\n"
                   "      COINCIDENT_INSIDE_EDGE|COINCIDENT_OUTSIDE_EDGE (+NOT_*) edge selectors (hierarchical, exact);\n"
                   "      COPY|EXTENT|GROW|SHRINK|SIZE|MERGE (legacy engine)\n");
    return 2;
}
int main(int argc,char** argv){
    std::string opts; int i=1;
    for(; i<argc && argv[i][0]=='-' && argv[i][1]=='-'; ++i){
        std::string a=argv[i];
        if(a=="--verify") opts+="verify=1;";
        else if(a=="--no-inline") opts+="inline=0;";
        else if(a=="--report") opts+="report=1;";
        else if(a=="--json" && i+1<argc) opts+="json="+std::string(argv[++i])+";";
        else if(a=="--shards" && i+1<argc) opts+="shards="+std::string(argv[++i])+";";
        else if(a=="--shard-json" && i+1<argc) opts+="shard_json="+std::string(argv[++i])+";";
        else if(a=="--preserve" && i+1<argc) opts+="preserve="+std::string(argv[++i])+";";
        else return usage();
    }
    int na=argc-i; if(na!=6 && na!=7) return usage();
    char** v=argv+i;
    int la,da,lb,db,outl,outd; int64_t dist=(na==7)? atoll(v[6]) : 0;
    if(!parse_ld(v[3],la,da) || !parse_ld(v[4],lb,db) || !parse_ld(v[5],outl,outd)){ fprintf(stderr,"bad layer spec\n"); return 2; }
    char err[512]={0};
    std::string op=v[2]; int rc;
    bool boolean = op=="AND"||op=="and"||op=="*"||op=="OR"||op=="or"||op=="+"||op=="NOT"||op=="not"||op=="@"||op=="XOR"||op=="xor"||op=="^";
    if(!boolean && ldb_is_topo_op(v[2])) rc=ldb_hiertopo_ex(v[0],v[1],v[2],la,da,lb,db,outl,outd,opts.c_str(),err,sizeof(err));
    else if(boolean) rc=ldb_hierbool_ex(v[0],v[1],v[2],la,da,lb,db,outl,outd,opts.c_str(),err,sizeof(err));
    else rc=ldb_hierop_file(v[0],v[1],v[2],la,da,lb,db,outl,outd,dist,err,sizeof(err));
    if(rc!=0){ fprintf(stderr,"db_hierbool failed rc=%d: %s\n",rc,err); return rc; }
    fprintf(stdout,"HIERBOOL ok op=%s in=%s out=%s dist=%lld\n", v[2], v[0], v[1], (long long)dist);
    return 0;
}
