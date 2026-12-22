// File   : coset_census.cpp
// Purpose: Coset / pattern-group census of a placed DEF against pdngen's SKY130HD power grid
//          (HPLAN H11, lean/HierBoolean/CosetQuant.lean).  For every component it takes the coset of
//          the grid's period lattice H = 27.14 um x 27.2 um (59 sites x 10 rows) that the placement
//          falls in, and counts
//            - the cosets of the site lattice occupied (placement error),
//            - (master, orient, coset of H) classes and the classes of the strap geometry clipped
//              to the cell's footprint, as placed and after rounding to the site lattice,
//            - distinct contents of the 27.14 x 27.2 um supercells, distinct runs of k cells in a row,
//            - the cosets met by masters placed once per tile copy, the best translations of the
//              placement, and for the routed wires the (length, coset) classes.
// Build  : g++ -O2 -std=c++17 coset_census.cpp -o coset_census
// Run    : zcat design.def.gz | ./coset_census sky130_fd_sc_hd_merged.lef
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
typedef uint64_t u64; typedef int64_t i64;
static inline u64 mix(u64 x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31); }
static inline u64 h2(u64 a,u64 b){ return mix(a*0x100000001b3ULL ^ mix(b)); }
static size_t uniq(vector<u64>& v){ sort(v.begin(),v.end()); return unique(v.begin(),v.end())-v.begin(); }
static inline i64 pmod(i64 a,i64 m){ i64 r=a%m; return r<0?r+m:r; }

static const i64 SITE=460, ROW=2720, PX=27140, PY=27200, HPX=13570, HPY=13600, SW=800; // strap half width
struct Comp{ int32_t x,y; uint16_t m; uint8_t o; };
static vector<Comp> C; static vector<string> mname; static unordered_map<string,int> mid; static vector<i64> mw;
static map<string,i64> lefw;

static void census(const char* tag, bool snap){
    size_t n=C.size();
    vector<u64> kc,k4,k5,k45; kc.reserve(n);k4.reserve(n);k5.reserve(n);k45.reserve(n);
    unordered_map<u64,u64> sc; sc.reserve(1500000);
    size_t hit4=0,hit5=0;
    for(const Comp& c: C){
        i64 x=c.x,y=c.y;
        if(snap){ x=((x+SITE/2)/SITE)*SITE; y=((y+ROW/2)/ROW)*ROW; }
        u64 mo=(u64)c.m*8+c.o;
        kc.push_back(h2(mo, (u64)pmod(x,PX)*100000+(u64)pmod(y,PY)));
        // met4 straps: centres HPX*(k+1); geometry only.
        i64 w=mw[c.m]; u64 a4=0;
        { i64 k0=(x-SW)/HPX-1; if(k0<0)k0=0;
          for(i64 k=k0;;++k){ i64 cx=HPX*(k+1); if(cx-SW>=x+w) break; if(cx+SW>x) a4=h2(a4+1,(u64)(cx-x+100000)); } }
        u64 a5=0;
        { i64 k0=(y-SW)/HPY-1; if(k0<0)k0=0;
          for(i64 k=k0;;++k){ i64 cy=HPY*(k+1); if(cy-SW>=y+ROW) break; if(cy+SW>y) a5=h2(a5+1,(u64)(cy-y+100000)); } }
        if(a4)++hit4; if(a5)++hit5;
        k4.push_back(h2(mo,a4)); k5.push_back(h2(mo,a5)); k45.push_back(h2(h2(mo,a4),a5));
        u64 cell=(u64)(x/PX)*100000+(u64)(y/PY);
        sc[cell]+=mix(h2(mo,(u64)pmod(x,PX)*100000+(u64)pmod(y,PY)));
    }
    vector<u64> sv; sv.reserve(sc.size()); for(auto&kv:sc) sv.push_back(kv.second);
    size_t nsc=sv.size();
    printf("[%s] components %zu  masters %zu\n",tag,n,mname.size());
    printf("[%s]   cosets of H=(27140,27200) occupied, per (master,orient): %zu   (bound masters*2*590 = %zu)\n",tag,uniq(kc),mname.size()*2*590);
    printf("[%s]   windowed classes: met4 only %zu (placements under a strap %zu = %.2f%%), met5 only %zu (%zu = %.2f%%), met4+met5 %zu\n",
           tag,uniq(k4),hit4,100.0*hit4/n,uniq(k5),hit5,100.0*hit5/n,uniq(k45));
    printf("[%s]   PG supercells (27.14 x 27.2 um) with components %zu, distinct contents %zu\n",tag,nsc,uniq(sv));
}

int main(int argc,char**argv){
    { FILE* f=fopen(argv[1],"r"); char b[4096]; string cur;
      while(f&&fgets(b,sizeof b,f)){ char a[256],c[256]; double w,h;
        if(sscanf(b," MACRO %255s",a)==1) cur=a;
        else if(sscanf(b," SIZE %lf BY %lf",&w,&h)==2 && !cur.empty()){ lefw[cur]=(i64)(w*1000+0.5); cur.clear(); } (void)c; }
      if(f)fclose(f); fprintf(stderr,"LEF macros %zu\n",lefw.size()); }
    static char buf[1<<20]; int sect=0; // 1 comps, 2 nets
    C.reserve(36000000);
    map<i64,u64> rx,ry; map<pair<i64,i64>,u64> rxy;
    struct WL{ u64 n=0,zero=0,h=0,v=0,inrail=0; i64 len=0; vector<u64> klen,kcos,k4; map<i64,u64> ra,rb; };
    map<string,WL> W; string layer; vector<i64> px,py; WL* wl=nullptr;
    auto flush=[&](){
        if(!wl||px.size()<2){ px.clear();py.clear(); return; }
        for(size_t i=0;i+1<px.size();++i){
            i64 x1=px[i],y1=py[i],x2=px[i+1],y2=py[i+1]; WL& w=*wl; ++w.n;
            if(x1==x2&&y1==y2){ ++w.zero; continue; }
            bool hz=(y1==y2); if(hz){ if(x1>x2)swap(x1,x2);} else { if(y1>y2)swap(y1,y2);}
            i64 L=hz?x2-x1:y2-y1; w.len+=L; if(hz)++w.h; else ++w.v;
            if(w.ra.size()<64||w.ra.count(pmod(x1,SITE))) ++w.ra[pmod(x1,SITE)];
            if(w.rb.size()<64||w.rb.count(pmod(y1,ROW))) ++w.rb[pmod(y1,ROW)];
            u64 kl=h2((u64)hz,(u64)L); w.klen.push_back(kl);
            w.kcos.push_back(h2(kl,(u64)pmod(x1,PX)*100000+(u64)pmod(y1,PY)));
            if(hz){ i64 r=pmod(y1,ROW); if(r<=170||r>=ROW-170) ++w.inrail; // 140 nm wire centred within 240 of a rail centre
                    u64 a=0; i64 k0=(x1-SW)/HPX-1; if(k0<0)k0=0;
                    for(i64 k=k0;;++k){ i64 cx=HPX*(k+1); if(cx-SW>=x2) break; if(cx+SW>x1){ a=h2(a+1,(u64)(cx-x1+100000)); } }
                    w.k4.push_back(h2(kl,a)); }
        }
        px.clear();py.clear();
    };
    u64 lines=0;
    while(fgets(buf,sizeof buf,stdin)){
        ++lines; char* p=buf; while(*p==' ')++p;
        if(sect==0){ if(!strncmp(p,"COMPONENTS ",11)) sect=1; else if(!strncmp(p,"NETS ",5)) sect=2; continue; }
        if(sect==1){
            if(!strncmp(p,"END COMPONENTS",14)){ sect=0; fprintf(stderr,"components %zu\n",C.size()); continue; }
            if(*p!='-') continue;
            char nm[512],ms[256],orient[8]; long x,y;
            if(sscanf(p,"- %511s %255s + %*s ( %ld %ld ) %7s",nm,ms,&x,&y,orient)!=5) continue;
            auto it=mid.find(ms); int m;
            if(it==mid.end()){ m=mname.size(); mid[ms]=m; mname.push_back(ms); auto l=lefw.find(ms); mw.push_back(l==lefw.end()?SITE:l->second); if(l==lefw.end()) fprintf(stderr,"no LEF size for %s\n",ms); }
            else m=it->second;
            uint8_t o= !strcmp(orient,"N")?0: !strcmp(orient,"FS")?1: !strcmp(orient,"S")?2: !strcmp(orient,"FN")?3:4;
            C.push_back({(int32_t)x,(int32_t)y,(uint16_t)m,o}); ++rx[pmod(x,SITE)]; ++ry[pmod(y,ROW)]; ++rxy[{pmod(x,SITE),pmod(y,ROW)}];
            continue;
        }
        // NETS
        if(!strncmp(p,"END NETS",8)){ flush(); break; }
        char* q=p;
        if(*q=='-'){ flush(); wl=nullptr; continue; }
        if(*q=='+'){ flush(); wl=nullptr; ++q; while(*q==' ')++q; if(!strncmp(q,"ROUTED ",7)) q+=7; else continue; }
        else if(!strncmp(q,"NEW ",4)){ flush(); q+=4; }
        else continue;
        while(*q==' ')++q; char ln[64]; int k=0; while(*q&&*q!=' '&&*q!='\n'&&k<63) ln[k++]=*q++; ln[k]=0;
        wl=&W[ln];
        while(*q){
            if(*q=='('){ ++q; i64 v[2]; for(int j=0;j<2;++j){ while(*q==' ')++q;
                    if(*q=='*'){ v[j]= j==0?(px.empty()?0:px.back()):(py.empty()?0:py.back()); ++q; }
                    else v[j]=strtoll(q,&q,10); }
                while(*q&&*q!=')')++q; px.push_back(v[0]); py.push_back(v[1]); }
            else if(*q==';'){ flush(); wl=nullptr; break; }
            if(*q)++q;
        }
    }
    fprintf(stderr,"lines %llu\n",(unsigned long long)lines);
    // ---- components
    printf("x mod 460 residues:"); for(auto&kv:rx) printf(" %lld:%llu",(long long)kv.first,(unsigned long long)kv.second); printf("\n");
    printf("y mod 2720 residues:"); { int k=0; for(auto&kv:ry){ if(k++<12) printf(" %lld:%llu",(long long)kv.first,(unsigned long long)kv.second);} printf(" (%zu distinct)\n",ry.size()); }
    { vector<pair<u64,int>> hc(mname.size()); for(size_t i=0;i<hc.size();++i)hc[i]={0,(int)i}; for(auto&c:C)++hc[c.m].first; sort(hc.rbegin(),hc.rend());
      printf("masters:"); for(auto&h:hc) printf(" %s(w=%lld):%llu",(mname[h.second].compare(0,18,"sky130_fd_sc_hd__")==0?mname[h.second].c_str()+18:mname[h.second].c_str()),(long long)mw[h.second],(unsigned long long)h.first); printf("\n"); }
    printf("cosets of the site lattice (x mod 460, y mod 2720) occupied: %zu:",rxy.size()); for(auto&kv:rxy) printf(" (%lld,%lld):%llu",(long long)kv.first.first,(long long)kv.first.second,(unsigned long long)kv.second); printf("\n");
    census("raw",false);
    census("snapped",true);
    // ---- row k-grams on snapped placement
    for(auto&c:C){ c.x=(int32_t)(((i64)c.x+SITE/2)/SITE*SITE); c.y=(int32_t)(((i64)c.y+ROW/2)/ROW*ROW); }
    sort(C.begin(),C.end(),[](const Comp&a,const Comp&b){ return a.y!=b.y? a.y<b.y : a.x<b.x; });
    { size_t n=C.size(); u64 overlaps=0; for(size_t i=0;i+1<n;++i) if(C[i].y==C[i+1].y && C[i].x+mw[C[i].m]>C[i+1].x) ++overlaps;
      printf("row-sorted: overlapping neighbours %llu\n",(unsigned long long)overlaps);
      int ks[]={1,2,3,4,6,8,12,16,24,32};
      for(int k: ks){ vector<u64> g; g.reserve(n);
        for(size_t i=0;i+k<=n;++i){ if(C[i].y!=C[i+k-1].y) continue; u64 h=0; for(int j=0;j<k;++j) h=h2(h,((u64)C[i+j].m*8+C[i+j].o)*10000000ULL+(u64)(C[i+j].x-C[i].x)); g.push_back(h); }
        size_t tot=g.size(); size_t u=uniq(g); printf("row %d-grams: %zu windows, %zu distinct (%.4f%%)\n",k,tot,u,100.0*u/tot); }
      // distinct whole rows, and row period
      vector<u64> rowh; { u64 h=0; int32_t y=C[0].y; for(size_t i=0;i<n;++i){ if(C[i].y!=y){ rowh.push_back(h); h=0; y=C[i].y; } h=h2(h,((u64)C[i].m*8+C[i].o)*100000000ULL+(u64)C[i].x); } rowh.push_back(h); }
      vector<u64> t=rowh; size_t nr=t.size(); printf("rows %zu, distinct row contents %zu\n",nr,uniq(t)); }
    // ---- tile anchors: masters placed once per tile copy; how many cosets of H do the copies fall in
    { vector<u64> cnt(mname.size()); for(auto&c:C)++cnt[c.m];
      for(size_t m=0;m<cnt.size();++m){ if(cnt[m]<100||cnt[m]>400) continue; vector<u64> k,kx; for(auto&c:C) if(c.m==m){ k.push_back((u64)pmod(c.x,PX)*100000+(u64)pmod(c.y,PY)); kx.push_back(pmod(c.x,PX)); }
        size_t n0=k.size(); size_t u=uniq(k), ux=uniq(kx); printf("tile anchor %s: %zu copies in %zu cosets of H (%zu x-phases of 59)\n",mname[m].c_str(),n0,u,ux); }
      // ---- translations: votes from evenly sampled instances of mid-frequency masters, then tested on the design
      vector<u64> all; all.reserve(C.size()); for(auto&c:C) all.push_back(h2(((u64)c.m*8+c.o),(u64)c.x*100000000ULL+(u64)c.y)); sort(all.begin(),all.end());
      unordered_map<u64,u64> vote;
      for(size_t m=0;m<cnt.size();++m){ if(cnt[m]<1000||cnt[m]>60000) continue; vector<Comp> s; size_t step=max<size_t>(1,cnt[m]/1500),k=0; for(auto&c:C) if(c.m==m && (k++%step)==0) s.push_back(c);
        for(size_t i=0;i<s.size();++i) for(size_t j=0;j<s.size();++j){ if(i==j||s[i].o!=s[j].o) continue; i64 dx=s[j].x-s[i].x, dy=s[j].y-s[i].y; if(dx<0||(dx==0&&dy<=0)) continue; if(dx>3000000||dy>3000000||dy<-3000000) continue; ++vote[(u64)(dx)*100000000ULL+(u64)(dy+40000000)]; } }
      vector<pair<u64,u64>> v; for(auto&kv:vote) v.push_back({kv.second,kv.first}); sort(v.rbegin(),v.rend());
      struct R{ double inv; i64 dx,dy; }; vector<R> rs;
      for(size_t i=0;i<v.size()&&i<60;++i){ i64 dx=(i64)(v[i].second/100000000ULL), dy=(i64)(v[i].second%100000000ULL)-40000000; u64 ok=0,tot=0;
        for(size_t j=0;j<C.size();j+=211){ const Comp&c=C[j]; i64 x=c.x+dx,y=c.y+dy; if(x<0||y<0||x>28005019||y>28005019) continue; ++tot; if(binary_search(all.begin(),all.end(),h2(((u64)c.m*8+c.o),(u64)x*100000000ULL+(u64)y))) ++ok; }
        rs.push_back({tot?100.0*ok/tot:0,dx,dy}); }
      sort(rs.begin(),rs.end(),[](const R&a,const R&b){return a.inv>b.inv;});
      printf("translations of the placement, best of %zu candidates:",rs.size()); for(size_t i=0;i<rs.size()&&i<4;++i) printf(" (%lld,%lld) keeps %.2f%%",(long long)rs[i].dx,(long long)rs[i].dy,rs[i].inv); printf("\n"); }
    // ---- wires
    for(auto&kv:W){ WL&w=kv.second; size_t nl=w.klen.size();
        printf("wires %s: %llu segments, %llu zero-length, %llu H, %llu V, total length %.1f um\n",kv.first.c_str(),(unsigned long long)w.n,(unsigned long long)w.zero,(unsigned long long)w.h,(unsigned long long)w.v,w.len/1000.0);
        printf("   start x mod 460:"); { int k=0; for(auto&r:w.ra) if(k++<8) printf(" %lld:%llu",(long long)r.first,(unsigned long long)r.second); printf(" (%zu%s)\n",w.ra.size(),w.ra.size()>=64?"+":""); }
        printf("   start y mod 2720:"); { int k=0; for(auto&r:w.rb) if(k++<8) printf(" %lld:%llu",(long long)r.first,(unsigned long long)r.second); printf(" (%zu%s)\n",w.rb.size(),w.rb.size()>=64?"+":""); }
        size_t ul=uniq(w.klen), uc=uniq(w.kcos); size_t n4=w.k4.size(); size_t u4=uniq(w.k4);
        printf("   distinct (dir,length) %zu of %zu; distinct (dir,length,coset of H) %zu; H wires on a rail centre line %llu of %llu; H wire x met4 windowed classes %zu of %zu\n",
               ul,nl,uc,(unsigned long long)w.inrail,(unsigned long long)w.h,u4,n4); }
    return 0;
}
