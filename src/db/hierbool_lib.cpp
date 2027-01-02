#include "layoutdb.h"
#include "layoutdb_hier.h"
#include "cell_split.hpp"
#include "layoutdb_internal.hpp"
#include "ldb_guard.hpp"
#include "hier_engine.hpp"
#include "hier_topo.hpp"
#include "hier_prune.hpp"
#include "hier_flat.hpp"
#include "hier_connect.hpp"
#include "hier_group_rebuild.hpp"
#include "flat_kernel.hpp"
#include "gpu_flat_kernel.hpp"
#include "box_select.hpp"
#include "region_split.hpp"
#include "oasis_writer.hpp"
#include "thread_count.hpp"
#if defined(__APPLE__)
#include <mach/mach.h>
#endif
#include <atomic>
#include <memory>
#include <thread>
#include <functional>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cinttypes>
#include <cstdlib>
#include <cstring>
#include <array>
#include <map>
#include <mutex>
#include <future>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <sys/stat.h>
#include <strings.h>

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);

struct RBox { int64_t x1,y1,x2,y2; };
static inline bool okb(const RBox& b){ return b.x1<b.x2 && b.y1<b.y2; }
static std::vector<RBox> norm(std::vector<RBox> v){ std::vector<RBox> o; o.reserve(v.size()); for(auto &b:v) if(okb(b)) o.push_back(b); return o; }

static std::vector<int64_t> uniqv(std::vector<int64_t> v){ std::sort(v.begin(),v.end()); v.erase(std::unique(v.begin(),v.end()),v.end()); return v; }
static bool covered(const std::vector<RBox>& r, int64_t x, int64_t y){
    for(auto &b:r) if(b.x1<=x && x<b.x2 && b.y1<=y && y<b.y2) return true; return false;
}
static std::vector<RBox> extent_of(const std::vector<RBox>& a){
    bool any=false; RBox o{};
    for(auto &b:a){ if(!okb(b)) continue; if(!any){o=b;any=true;} else {o.x1=std::min(o.x1,b.x1); o.y1=std::min(o.y1,b.y1); o.x2=std::max(o.x2,b.x2); o.y2=std::max(o.y2,b.y2);} }
    std::vector<RBox> r; if(any) r.push_back(o); return r;
}
static std::vector<RBox> grow_boxes(const std::vector<RBox>& a,int64_t d){
    std::vector<RBox> out; out.reserve(a.size());
    for(auto &b:a){ RBox r{b.x1-d,b.y1-d,b.x2+d,b.y2+d}; if(okb(r)) out.push_back(r); }
    return norm(out);
}
static bool boxes_touch_or_overlap(const RBox& a,const RBox& b){
    return !(a.x2 < b.x1 || b.x2 < a.x1 || a.y2 < b.y1 || b.y2 < a.y1);
}
static bool boxes_overlap_area(const RBox& a,const RBox& b){
    return (a.x1 < b.x2 && b.x1 < a.x2 && a.y1 < b.y2 && b.y1 < a.y2);
}
static bool box_inside_box(const RBox& a,const RBox& b){ // a inside b
    return (a.x1>=b.x1 && a.y1>=b.y1 && a.x2<=b.x2 && a.y2<=b.y2);
}
static bool box_touch_only(const RBox& a,const RBox& b){
    if(boxes_overlap_area(a,b)) return false;
    // edge or point touch: intervals meet but no area
    int64_t ix1=std::max(a.x1,b.x1), ix2=std::min(a.x2,b.x2);
    int64_t iy1=std::max(a.y1,b.y1), iy2=std::min(a.y2,b.y2);
    return (ix1 < ix2 && iy1 == iy2) || (ix1 == ix2 && iy1 < iy2) || (ix1==ix2 && iy1==iy2 && boxes_touch_or_overlap(a,b));
}
static bool point_inside_any(int64_t x,int64_t y,const std::vector<RBox>& b){
    for(auto &r:b) if(r.x1 <= x && x < r.x2 && r.y1 <= y && y < r.y2) return true;
    return false;
}
static bool point_on_boundary_any(int64_t x,int64_t y,const std::vector<RBox>& b){
    for(auto &r:b){
        bool onv = (x==r.x1 || x==r.x2) && (y>=r.y1 && y<=r.y2);
        bool onh = (y==r.y1 || y==r.y2) && (x>=r.x1 && x<=r.x2);
        if(onv || onh) return true;
    }
    return false;
}
static std::vector<RBox> edgeop(const std::vector<RBox>& a,const std::vector<RBox>& b,int op){
    std::vector<RBox> out; out.reserve(a.size()*4);
    for(const auto& ab: a){
        // 4 edge segments as thin boxes (1 unit thick) for hierarchical edge-topological output
        RBox edges[4] = {
            {ab.x1, ab.y1, ab.x2, ab.y1+1}, // bottom
            {ab.x1, ab.y2-1, ab.x2, ab.y2}, // top
            {ab.x1, ab.y1, ab.x1+1, ab.y2}, // left
            {ab.x2-1, ab.y1, ab.x2, ab.y2}  // right
        };
        for(int ei=0; ei<4; ++ei){
            RBox e = edges[ei]; if(!okb(e)) continue;
            int64_t mx = (e.x1+e.x2)/2; int64_t my=(e.y1+e.y2)/2;
            bool inside = point_inside_any(mx,my,b);
            bool onb = point_on_boundary_any(e.x1,e.y1,b) || point_on_boundary_any(e.x2,e.y2,b);
            bool sel=false;
            switch(op){
                case 60: sel = inside; break; // INSIDE_EDGE (approx: edge midpoint inside B)
                case 61: sel = !inside; break;
                case 62: sel = !inside && !onb; break; // OUTSIDE_EDGE
                case 63: sel = !(!inside && !onb); break;
                case 64: sel = onb && inside; break; // COINCIDENT_INSIDE_EDGE approx
                case 65: sel = !(onb && inside); break;
                case 66: sel = onb && !inside; break; // COINCIDENT_OUTSIDE_EDGE approx
                case 67: sel = !(onb && !inside); break;
                default: sel=false; break;
            }
            if(sel) out.push_back(e);
        }
    }
    return norm(out);
}
static std::vector<RBox> topoop(const std::vector<RBox>& a,const std::vector<RBox>& b,int op){
    std::vector<RBox> out; out.reserve(a.size());
    for(const auto& ab: a){
        bool overlap_any=false,touch_any=false,inside_any=false,outside_all=true;
        bool contains_any=false,covers_any=false,coveredby_any=false,equal_any=false,proper_overlap_any=false;
        for(const auto& bb: b){
            if(!boxes_touch_or_overlap(ab,bb)) continue;
            bool b_contains_a = box_inside_box(ab,bb);
            bool a_contains_b = box_inside_box(bb,ab);
            if(b_contains_a) inside_any=true;
            if(a_contains_b) contains_any=true;
            if(ab.x1==bb.x1&&ab.x2==bb.x2&&ab.y1==bb.y1&&ab.y2==bb.y2) equal_any=true;
            int64_t ix1=std::max(ab.x1,bb.x1), iy1=std::max(ab.y1,bb.y1);
            int64_t ix2=std::min(ab.x2,bb.x2), iy2=std::min(ab.y2,bb.y2);
            bool has_1d = (ix1 < ix2 && iy1 == iy2) || (ix1 == ix2 && iy1 < iy2);
            if(ix1 < ix2 && iy1 < iy2){
                overlap_any=true; outside_all=false;
                if(!b_contains_a && !a_contains_b) proper_overlap_any=true;
            } else if(has_1d){
                touch_any=true; outside_all=false;
                if(b_contains_a) coveredby_any=true;
                if(a_contains_b) covers_any=true;
            } else if(ix1==ix2 && iy1==iy2){
                touch_any=true; outside_all=false; /* point-touch counts as contact */
            }
            if(b_contains_a && (ab.x1==bb.x1||ab.x2==bb.x2||ab.y1==bb.y1||ab.y2==bb.y2)) coveredby_any=true;
            if(a_contains_b && (ab.x1==bb.x1||ab.x2==bb.x2||ab.y1==bb.y1||ab.y2==bb.y2)) covers_any=true;
        }
        bool sel=false;
        switch(op){
            case 30: sel=overlap_any; break; // INTERACT
            case 31: sel=!overlap_any; break;
            case 32: sel=inside_any; break;
            case 33: sel=!inside_any; break;
            case 34: sel=outside_all; break; // OUTSIDE
            case 35: sel=!outside_all; break;
            case 36: sel=touch_any && !overlap_any; break; // TOUCH
            case 37: sel=!(touch_any && !overlap_any); break;
            case 38: sel=overlap_any && !inside_any; break; // CUT
            case 39: sel=!(overlap_any && !inside_any); break;
            case 40: sel=outside_all; break; // DISJOINT
            case 41: sel=!outside_all; break;
            case 42: sel=equal_any; break;
            case 43: sel=!equal_any; break;
            case 44: sel=contains_any; break;
            case 45: sel=!contains_any; break;
            case 46: sel=covers_any; break;
            case 47: sel=!covers_any; break;
            case 48: sel=coveredby_any; break;
            case 49: sel=!coveredby_any; break;
            case 50: sel=proper_overlap_any; break;
            case 51: sel=!proper_overlap_any; break;
            default: sel=false; break;
        }
        if(sel) out.push_back(ab);
    }
    return norm(out);
}
static std::vector<RBox> boolop(const std::vector<RBox>& a,const std::vector<RBox>& b,int op/*0 AND 1 OR 2 NOT 3 XOR 10 COPY 11 EXTENT 20 GROW 21 SHRINK 22 SIZE 30.. topo 60.. edge*/, int64_t dist=0){
    if(op>=60 && op<=67) return edgeop(a,b,op);
    if(op>=30 && op<=51) return topoop(a,b,op);
    if(op==10) return norm(a);
    if(op==11) return extent_of(a);
    if(op==23) { // MERGE/self-union
        std::vector<int64_t> xv,yv; xv.reserve(a.size()*2); yv.reserve(a.size()*2);
        for(auto &r:a){xv.push_back(r.x1);xv.push_back(r.x2);yv.push_back(r.y1);yv.push_back(r.y2);} 
        xv=uniqv(std::move(xv)); yv=uniqv(std::move(yv)); std::vector<RBox> out;
        if(xv.size()<2||yv.size()<2) return out;
        for(size_t i=0;i+1<xv.size();++i) for(size_t j=0;j+1<yv.size();++j){
            if(covered(a,xv[i],yv[j])){ int64_t x1=xv[i],x2=xv[i+1],y1=yv[j],y2=yv[j+1];
                if(!out.empty()){ auto &l=out.back(); if(l.x1==x1&&l.x2==x2&&l.y2==y1){ l.y2=y2; continue; } }
                out.push_back({x1,y1,x2,y2}); }
        }
        return norm(out);
    }
    if(op==20 || op==22){ // GROW / SIZE(positive)
        auto g=grow_boxes(a,dist);
        // canonicalize via OR with empty
        op=1; /* fallthrough to OR */ 
        std::vector<int64_t> xv, yv; xv.reserve(g.size()*2); yv.reserve(g.size()*2);
        for(auto &r:g){xv.push_back(r.x1);xv.push_back(r.x2);yv.push_back(r.y1);yv.push_back(r.y2);} 
        xv=uniqv(std::move(xv)); yv=uniqv(std::move(yv)); std::vector<RBox> out;
        if(xv.size()<2||yv.size()<2) return out;
        for(size_t i=0;i+1<xv.size();++i) for(size_t j=0;j+1<yv.size();++j){
            if(covered(g,xv[i],yv[j])){ int64_t x1=xv[i],x2=xv[i+1],y1=yv[j],y2=yv[j+1];
                if(!out.empty()){ auto &l=out.back(); if(l.x1==x1&&l.x2==x2&&l.y2==y1){ l.y2=y2; continue; } }
                out.push_back({x1,y1,x2,y2}); }
        }
        return norm(out);
    }
    if(op==21){ // SHRINK
        auto g=grow_boxes(a,-dist);
        std::vector<int64_t> xv, yv; xv.reserve(g.size()*2); yv.reserve(g.size()*2);
        for(auto &r:g){xv.push_back(r.x1);xv.push_back(r.x2);yv.push_back(r.y1);yv.push_back(r.y2);} 
        xv=uniqv(std::move(xv)); yv=uniqv(std::move(yv)); std::vector<RBox> out;
        if(xv.size()<2||yv.size()<2) return out;
        for(size_t i=0;i+1<xv.size();++i) for(size_t j=0;j+1<yv.size();++j){
            if(covered(g,xv[i],yv[j])){ int64_t x1=xv[i],x2=xv[i+1],y1=yv[j],y2=yv[j+1];
                if(!out.empty()){ auto &l=out.back(); if(l.x1==x1&&l.x2==x2&&l.y2==y1){ l.y2=y2; continue; } }
                out.push_back({x1,y1,x2,y2}); }
        }
        return norm(out);
    }
    std::vector<int64_t> xv, yv; xv.reserve((a.size()+b.size())*2); yv.reserve((a.size()+b.size())*2);
    for(auto &r:a){xv.push_back(r.x1);xv.push_back(r.x2);yv.push_back(r.y1);yv.push_back(r.y2);} 
    for(auto &r:b){xv.push_back(r.x1);xv.push_back(r.x2);yv.push_back(r.y1);yv.push_back(r.y2);} 
    xv=uniqv(std::move(xv)); yv=uniqv(std::move(yv)); std::vector<RBox> out;
    if(xv.size()<2||yv.size()<2) return out;
    for(size_t i=0;i+1<xv.size();++i){
        for(size_t j=0;j+1<yv.size();++j){
            bool pa=covered(a,xv[i],yv[j]), pb=covered(b,xv[i],yv[j]), keep=false;
            switch(op){case 0: keep=pa&&pb; break; case 1: keep=pa||pb; break; case 2: keep=pa&&!pb; break; default: keep=(pa!=pb); break;}
            if(!keep) continue;
            int64_t x1=xv[i],x2=xv[i+1],y1=yv[j],y2=yv[j+1];
            if(!out.empty()){ auto &l=out.back(); if(l.x1==x1&&l.x2==x2&&l.y2==y1){ l.y2=y2; continue; } }
            out.push_back({x1,y1,x2,y2});
        }
    }
    return norm(out);
}
static int64_t area_sum(const std::vector<RBox>& r){ int64_t s=0; for(auto &b:r) if(okb(b)) s+=(b.x2-b.x1)*(b.y2-b.y1); return s; }
static int op_code(const char* s){
    if(!s) return -1;
    if(!strcmp(s,"AND")||!strcmp(s,"and")||!strcmp(s,"*")||!strcmp(s,"AND2")||!strcmp(s,"and2")) return 0;
    if(!strcmp(s,"OR")||!strcmp(s,"or")||!strcmp(s,"+")||!strcmp(s,"PLUS")||!strcmp(s,"plus")||!strcmp(s,"JOIN")||!strcmp(s,"join")||!strcmp(s,"|")||!strcmp(s,"OR2")||!strcmp(s,"or2")) return 1;
    if(!strcmp(s,"NOT")||!strcmp(s,"not")||!strcmp(s,"@")||!strcmp(s,"!")||!strcmp(s,"~")||!strcmp(s,"BOOSTNOT")||!strcmp(s,"FRAMENOT")||!strcmp(s,"SUBTRACT")||!strcmp(s,"-")||!strcmp(s,"MINUS")||!strcmp(s,"minus")||!strcmp(s,"ANDNOT")||!strcmp(s,"andnot")) return 2;
    if(!strcmp(s,"XOR")||!strcmp(s,"xor")||!strcmp(s,"^")) return 3;
    if(!strcmp(s,"COPY")||!strcmp(s,"copy")) return 10;
    if(!strcmp(s,"EXTENT")||!strcmp(s,"extent")) return 11;
    if(!strcmp(s,"GROW")||!strcmp(s,"grow")) return 20;
    if(!strcmp(s,"SHRINK")||!strcmp(s,"shrink")) return 21;
    if(!strcmp(s,"SIZE")||!strcmp(s,"size")) return 22;
    if(!strcmp(s,"MERGE")||!strcmp(s,"merge")||!strcmp(s,"SELFOR")||!strcmp(s,"selfor")) return 23;
    if(!strcmp(s,"INTERACT")||!strcmp(s,"interact")) return 30;
    if(!strcmp(s,"NOT_INTERACT")||!strcmp(s,"not_interact")) return 31;
    if(!strcmp(s,"INSIDE")||!strcmp(s,"inside")) return 32;
    if(!strcmp(s,"NOT_INSIDE")||!strcmp(s,"not_inside")) return 33;
    if(!strcmp(s,"OUTSIDE")||!strcmp(s,"outside")) return 34;
    if(!strcmp(s,"NOT_OUTSIDE")||!strcmp(s,"not_outside")) return 35;
    if(!strcmp(s,"TOUCH")||!strcmp(s,"touch")) return 36;
    if(!strcmp(s,"NOT_TOUCH")||!strcmp(s,"not_touch")) return 37;
    if(!strcmp(s,"CUT")||!strcmp(s,"cut")) return 38;
    if(!strcmp(s,"NOT_CUT")||!strcmp(s,"not_cut")) return 39;
    if(!strcmp(s,"DISJOINT")||!strcmp(s,"disjoint")) return 40;
    if(!strcmp(s,"NOT_DISJOINT")||!strcmp(s,"not_disjoint")) return 41;
    if(!strcmp(s,"EQUAL")||!strcmp(s,"equal")) return 42;
    if(!strcmp(s,"NOT_EQUAL")||!strcmp(s,"not_equal")) return 43;
    if(!strcmp(s,"CONTAINS")||!strcmp(s,"contains")) return 44;
    if(!strcmp(s,"NOT_CONTAINS")||!strcmp(s,"not_contains")) return 45;
    if(!strcmp(s,"COVERS")||!strcmp(s,"covers")) return 46;
    if(!strcmp(s,"NOT_COVERS")||!strcmp(s,"not_covers")) return 47;
    if(!strcmp(s,"COVEREDBY")||!strcmp(s,"coveredby")) return 48;
    if(!strcmp(s,"NOT_COVEREDBY")||!strcmp(s,"not_coveredby")) return 49;
    if(!strcmp(s,"OVERLAPS")||!strcmp(s,"overlaps")) return 50;
    if(!strcmp(s,"NOT_OVERLAPS")||!strcmp(s,"not_overlaps")) return 51;
    if(!strcmp(s,"INSIDE_EDGE")||!strcmp(s,"inside_edge")) return 60;
    if(!strcmp(s,"NOT_INSIDE_EDGE")||!strcmp(s,"not_inside_edge")) return 61;
    if(!strcmp(s,"OUTSIDE_EDGE")||!strcmp(s,"outside_edge")) return 62;
    if(!strcmp(s,"NOT_OUTSIDE_EDGE")||!strcmp(s,"not_outside_edge")) return 63;
    if(!strcmp(s,"COINCIDENT_INSIDE_EDGE")||!strcmp(s,"coincident_inside_edge")) return 64;
    if(!strcmp(s,"NOT_COINCIDENT_INSIDE_EDGE")||!strcmp(s,"not_coincident_inside_edge")) return 65;
    if(!strcmp(s,"COINCIDENT_OUTSIDE_EDGE")||!strcmp(s,"coincident_outside_edge")) return 66;
    if(!strcmp(s,"NOT_COINCIDENT_OUTSIDE_EDGE")||!strcmp(s,"not_coincident_outside_edge")) return 67;
    return -1;
}
static const char* op_name(int op){ return op==0?"AND":op==1?"OR":op==2?"NOT":"XOR"; }

struct Engine {
    LdbFile* f=nullptr; int la=0,da=0,lb=0,db=0,op=0,outl=0,outd=0;
    int64_t dist=0;
    std::map<std::string,std::vector<RBox>> locA, locB;
    std::map<std::string,std::vector<LdbInstance>> inst;
    std::set<std::string> hasPoly; // cells with non-rectilinear/unsupported polys on target layers

    static std::vector<RBox> collect_local(LdbCell& c,int layer,int dt){
        std::vector<RBox> out;
        const std::vector<LdbBoxElem>* boxes = &c.boxes;
        std::vector<LdbBoxElem> decoded;
        if(boxes->empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)){ decoded = ldb_load_boxes_on_demand(c); boxes = &decoded; }
        for(auto &b: *boxes) if(b.kind<=2 && b.layer==layer && b.datatype==dt) out.push_back(RBox{b.x1,b.y1,b.x2,b.y2});
        for(auto &p: c.polys) if(p.layer==layer && p.datatype==dt && p.kind==0 && (p.pts.size()==4||p.pts.size()==5)){
            // axis-aligned rectangle polygon
            int64_t mnx=p.pts[0].x,mxx=p.pts[0].x,mny=p.pts[0].y,mxy=p.pts[0].y;
            for(auto &pt:p.pts){mnx=std::min(mnx,pt.x);mxx=std::max(mxx,pt.x);mny=std::min(mny,pt.y);mxy=std::max(mxy,pt.y);} 
            bool axis=true; for(auto &pt:p.pts){ if(!(pt.x==mnx||pt.x==mxx) || !(pt.y==mny||pt.y==mxy)) {axis=false; break;} }
            if(axis) out.push_back(RBox{mnx,mny,mxx,mxy});
        }
        return norm(out);
    }
    static bool cell_has_nonrect_poly(LdbCell& c,int layer,int dt){
        for(auto &p: c.polys) if(p.layer==layer && p.datatype==dt){
            if(p.kind==1) return true; // path
            if(p.pts.size()<4) return true;
            int64_t mnx=p.pts[0].x,mxx=p.pts[0].x,mny=p.pts[0].y,mxy=p.pts[0].y;
            for(auto &pt:p.pts){mnx=std::min(mnx,pt.x);mxx=std::max(mxx,pt.x);mny=std::min(mny,pt.y);mxy=std::max(mxy,pt.y);} 
            bool axis=true; for(auto &pt:p.pts){ if(!(pt.x==mnx||pt.x==mxx) || !(pt.y==mny||pt.y==mxy)) {axis=false; break;} }
            if(!axis) return true;
        }
        return false;
    }
    void build(){
        for(auto &c: f->cells){
            locA[c.name]=collect_local(c,la,da); locB[c.name]=collect_local(c,lb,db); inst[c.name]=c.instances;
            if(cell_has_nonrect_poly(c,la,da) || cell_has_nonrect_poly(c,lb,db)) hasPoly.insert(c.name);
        }
    }
    std::vector<RBox> xform(const std::vector<RBox>& in, const LdbTransform& tr, int64_t ox,int64_t oy){
        std::vector<RBox> out; out.reserve(in.size());
        for(auto &b:in){
            double ptsx[4]={(double)b.x1,(double)b.x2,(double)b.x2,(double)b.x1};
            double ptsy[4]={(double)b.y1,(double)b.y1,(double)b.y2,(double)b.y2};
            for(int i=0;i<4;i++){
                double px=ptsx[i]*tr.mag, py=ptsy[i]*tr.mag;
                if(tr.mirror_x) py = -py;
                double a = tr.angle_deg*M_PI/180.0;
                double rx = px*std::cos(a) - py*std::sin(a);
                double ry = px*std::sin(a) + py*std::cos(a);
                ptsx[i]=rx+ox; ptsy[i]=ry+oy;
            }
            double mnx=ptsx[0],mxx=ptsx[0],mny=ptsy[0],mxy=ptsy[0];
            for(int i=1;i<4;i++){mnx=std::min(mnx,ptsx[i]);mxx=std::max(mxx,ptsx[i]);mny=std::min(mny,ptsy[i]);mxy=std::max(mxy,ptsy[i]);}
            out.push_back(RBox{(int64_t)std::llround(mnx),(int64_t)std::llround(mny),(int64_t)std::llround(mxx),(int64_t)std::llround(mxy)});
        }
        return norm(out);
    }
    std::map<std::string,std::vector<RBox>> flatMemoA, flatMemoB;
    size_t flatBoxBudget = 2000000; // safety: avoid runaway flatten on huge hierarchies
    bool flattenOverflow=false;
    std::vector<RBox> flatten(const std::string& cname,bool A,std::set<std::string>& visiting){
        auto &memo = A?flatMemoA:flatMemoB;
        auto im=memo.find(cname); if(im!=memo.end()) return im->second;
        std::vector<RBox> out; auto itc=f->cell_index.find(cname); if(itc==f->cell_index.end()) return out;
        if(visiting.count(cname)) return out; visiting.insert(cname);
        auto &loc = A?locA[cname]:locB[cname]; out.insert(out.end(),loc.begin(),loc.end());
        auto iti=inst.find(cname);
        if(iti!=inst.end()) for(auto &in: iti->second){
            std::set<std::string> v2=visiting; auto child=flatten(in.ref_name,A,v2);
            int64_t cols=std::max<int64_t>(1,in.tr.cols), rows=std::max<int64_t>(1,in.tr.rows);
            for(int64_t r=0;r<rows;++r) for(int64_t k=0;k<cols;++k){
                int64_t ox=in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
                int64_t oy=in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
                auto tb=xform(child,in.tr,ox,oy); out.insert(out.end(),tb.begin(),tb.end());
                if(out.size() > flatBoxBudget) { flattenOverflow=true; visiting.erase(cname); out.clear(); memo[cname]=out; return out; }
            }
        }
        visiting.erase(cname);
        if(out.size() <= flatBoxBudget) out = norm(out);
        memo[cname]=out;
        return out;
    }

    std::map<std::string,std::pair<RBox,bool>> bboxMemoA, bboxMemoB;
    // Cheap bbox-only flatten (no box materialization) for I0/I1/I2 placement decision.
    bool bbox_flat(const std::string& cname,bool A,std::set<std::string>& visiting, RBox &out, bool &has){
        has=false;
        auto &memo = A?bboxMemoA:bboxMemoB;
        auto im=memo.find(cname);
        if(im!=memo.end()){ out=im->second.first; has=im->second.second; return has; }
        auto itc=f->cell_index.find(cname); if(itc==f->cell_index.end()) { memo[cname]={out,false}; return false; }
        if(visiting.count(cname)) return false; visiting.insert(cname);
        auto &loc = A?locA[cname]:locB[cname];
        RBox b; if(bbox_of(loc,b)){ if(!has){out=b;has=true;} else {out.x1=std::min(out.x1,b.x1); out.y1=std::min(out.y1,b.y1); out.x2=std::max(out.x2,b.x2); out.y2=std::max(out.y2,b.y2);} }
        auto iti=inst.find(cname);
        if(iti!=inst.end()) for(auto &in: iti->second){
            std::set<std::string> v2=visiting; RBox cb; bool ch=false; bbox_flat(in.ref_name,A,v2,cb,ch);
            if(!ch) continue;
            int64_t cols=std::max<int64_t>(1,in.tr.cols), rows=std::max<int64_t>(1,in.tr.rows);
            auto add_corner=[&](int64_t k,int64_t r){
                int64_t ox=in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
                int64_t oy=in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
                auto tb=xform(std::vector<RBox>{cb}, in.tr, ox, oy);
                if(!tb.empty()){ auto &bb=tb[0]; if(!has){out=bb;has=true;} else {out.x1=std::min(out.x1,bb.x1); out.y1=std::min(out.y1,bb.y1); out.x2=std::max(out.x2,bb.x2); out.y2=std::max(out.y2,bb.y2);} }
            };
            add_corner(0,0); if(cols>1) add_corner(cols-1,0); if(rows>1) add_corner(0,rows-1); if(cols>1&&rows>1) add_corner(cols-1,rows-1);
        }
        visiting.erase(cname);
        memo[cname]={out,has};
        return has;
    }

    static bool bbox_of(const std::vector<RBox>& r, RBox &o){
        bool any=false; for(auto &b:r){ if(!okb(b)) continue; if(!any){o=b;any=true;} else {o.x1=std::min(o.x1,b.x1); o.y1=std::min(o.y1,b.y1); o.x2=std::max(o.x2,b.x2); o.y2=std::max(o.y2,b.y2);} } return any;
    }
    static bool overlap(const RBox& a,const RBox& b){ return a.x1<b.x2 && b.x1<a.x2 && a.y1<b.y2 && b.y1<a.y2; }



    // Conservative I0 test: can we compose R(c)=Rloc(c) union/compose placed R(child)?
    // Safe when no transformed child contribution bbox overlaps any other child contribution bbox
    // and none overlaps the local contribution bbox (for the given op).
    bool can_compose(const std::string& cname, std::map<std::string,bool>& memo){
        auto im=memo.find(cname); if(im!=memo.end()) return im->second;
        if(op==11){ memo[cname]=false; return false; } // EXTENT is global
        if(op==20||op==21||op==22){ memo[cname]=false; return false; } // GROW/SHRINK/SIZE need clearance proof
        auto iti=inst.find(cname);
        if(iti==inst.end() || iti->second.empty()){ memo[cname]=true; return true; }
        if(op==10){ memo[cname]=true; return true; } // COPY distributes over union/placement
        if(op==1){ memo[cname]=true; return true; } // OR/UNION distributes in cell coord (NxM), I0/I1/I2 not needed
        std::vector<RBox> bbs;
        RBox ba,bb,bl;
        bool hasL=false;
        bool ha=bbox_of(locA[cname],ba), hb=bbox_of(locB[cname],bb);
        if(ha&&hb){ bl=RBox{std::min(ba.x1,bb.x1),std::min(ba.y1,bb.y1),std::max(ba.x2,bb.x2),std::max(ba.y2,bb.y2)}; hasL=true; }
        else if(ha){ bl=ba; hasL=true; } else if(hb){ bl=bb; hasL=true; }
        if(hasL) bbs.push_back(bl);
        for(auto &in: iti->second){
            RBox bba,bbb,bbj; bool ha2=false,hb2=false;
            { std::set<std::string> v1,v2; bbox_flat(in.ref_name,true,v1,bba,ha2); bbox_flat(in.ref_name,false,v2,bbb,hb2); }
            bool hasJ=false;
            if(ha2&&hb2){ bbj=RBox{std::min(bba.x1,bbb.x1),std::min(bba.y1,bbb.y1),std::max(bba.x2,bbb.x2),std::max(bba.y2,bbb.y2)}; hasJ=true; }
            else if(ha2){ bbj=bba; hasJ=true; } else if(hb2){ bbj=bbb; hasJ=true; }
            if(hasJ){
                int64_t cols=std::max<int64_t>(1,in.tr.cols), rows=std::max<int64_t>(1,in.tr.rows);
                for(int64_t r=0;r<rows;++r) for(int64_t k=0;k<cols;++k){
                    int64_t ox=in.tr.ox + k*in.tr.dx + r*in.tr.row_dx;
                    int64_t oy=in.tr.oy + k*in.tr.dy + r*in.tr.row_dy;
                    auto tb=xform(std::vector<RBox>{bbj}, in.tr, ox, oy);
                    if(!tb.empty()) bbs.push_back(tb[0]);
                }
            }
            if(!can_compose(in.ref_name,memo)) { memo[cname]=false; return false; }
        }
        {
            std::vector<size_t> ord(bbs.size()); for(size_t i=0;i<bbs.size();++i) ord[i]=i;
            std::sort(ord.begin(), ord.end(), [&](size_t a,size_t b){ return bbs[a].x1 < bbs[b].x1; });
            bool anyOv=false;
            for(size_t ii=0; ii<ord.size() && !anyOv; ++ii){
                size_t i=ord[ii];
                for(size_t jj=ii+1; jj<ord.size(); ++jj){
                    size_t j=ord[jj];
                    if(bbs[j].x1 >= bbs[i].x2) break;
                    if(overlap(bbs[i], bbs[j])){ anyOv=true; break; }
                }
            }
            if(anyOv){ memo[cname]=false; return false; }
        }
        memo[cname]=true; return true;
    }

    // Build hierarchical result: returns cell name in output model.
    // Minimal promotion (HPLAN §3.4 / objective): keep I0 child placements as
    // references; materialize only I1/I2 interacting placements into local geometry.
    std::string emit_cell(const std::string& cname, LdbFile& out, std::map<std::string,std::string>& nameMap,
                          std::map<std::string,bool>& compMemo, uint64_t &cellsOut, uint64_t &cellsFlat){
        auto itn=nameMap.find(cname); if(itn!=nameMap.end()) return itn->second;
        std::string outName = "R_" + cname;
        nameMap[cname]=outName;
        bool compose = can_compose(cname, compMemo);
        LdbCell oc; oc.name = outName;

        auto push_boxe = [&](const RBox& b){
            LdbBoxElem e; e.layer=outl; e.datatype=outd; e.kind=2; e.x1=b.x1; e.y1=b.y1; e.x2=b.x2; e.y2=b.y2; oc.boxes.push_back(e);
        };

        if(compose){
            auto rloc = boolop(locA[cname], locB[cname], op, dist);
            for(auto &b:rloc) push_boxe(b);
            auto iti=inst.find(cname);
            if(iti!=inst.end()) for(auto &in: iti->second){
                std::string childOut = emit_cell(in.ref_name, out, nameMap, compMemo, cellsOut, cellsFlat);
                LdbInstance oi = in; oi.ref_name = childOut; oi.clear_info();
                oc.instances.push_back(std::move(oi));
            }
            cellsOut++;
            out.cell_index[oc.name]=out.cells.size();
            out.cells.push_back(std::move(oc));
            return outName;
        }

        // Not fully composable: minimal promotion (layerwise MxN).
        // Pass 1: bbox-only I0/I1/I2 classification (no box flatten).
        auto rloc = boolop(locA[cname], locB[cname], op, dist);
        RBox lbb; bool hasL=bbox_of(rloc,lbb);
        auto iti=inst.find(cname);
        if(iti!=inst.end() && !iti->second.empty()){
            struct P2 { RBox bb; bool hasBB=false; bool disjointAll=true; std::vector<RBox> r; };
            std::vector<P2> ps; ps.resize(iti->second.size());
            for(size_t i=0;i<iti->second.size();++i){
                auto &in = iti->second[i];
                RBox bba,bbb,bbj; bool ha2=false,hb2=false,hasJ=false;
                { std::set<std::string> v1,v2; bbox_flat(in.ref_name,true,v1,bba,ha2); bbox_flat(in.ref_name,false,v2,bbb,hb2); }
                if(ha2&&hb2){ bbj=RBox{std::min(bba.x1,bbb.x1),std::min(bba.y1,bbb.y1),std::max(bba.x2,bbb.x2),std::max(bba.y2,bbb.y2)}; hasJ=true; }
                else if(ha2){ bbj=bba; hasJ=true; } else if(hb2){ bbj=bbb; hasJ=true; }
                if(hasJ){
                    int64_t cols=std::max<int64_t>(1,in.tr.cols), rows=std::max<int64_t>(1,in.tr.rows);
                    RBox ubb; bool uhas=false;
                    auto add_corner=[&](int64_t kk,int64_t rr){
                        int64_t ox=in.tr.ox + kk*in.tr.dx + rr*in.tr.row_dx;
                        int64_t oy=in.tr.oy + kk*in.tr.dy + rr*in.tr.row_dy;
                        auto tb=xform(std::vector<RBox>{bbj}, in.tr, ox, oy);
                        if(!tb.empty()){ auto &bbt=tb[0]; if(!uhas){ubb=bbt;uhas=true;} else {ubb.x1=std::min(ubb.x1,bbt.x1); ubb.y1=std::min(ubb.y1,bbt.y1); ubb.x2=std::max(ubb.x2,bbt.x2); ubb.y2=std::max(ubb.y2,bbt.y2);} }
                    };
                    add_corner(0,0); if(cols>1) add_corner(cols-1,0); if(rows>1) add_corner(0,rows-1); if(cols>1&&rows>1) add_corner(cols-1,rows-1);
                    if(uhas){ ps[i].bb=ubb; ps[i].hasBB=true; }
                }
                if(hasL && ps[i].hasBB && overlap(lbb,ps[i].bb)) ps[i].disjointAll=false;
            }
            {
            std::vector<size_t> ord(ps.size()); for(size_t i=0;i<ps.size();++i) ord[i]=i;
            std::sort(ord.begin(), ord.end(), [&](size_t a,size_t b){ return ps[a].hasBB && (!ps[b].hasBB || ps[a].bb.x1 < ps[b].bb.x1); });
            for(size_t ii=0; ii<ord.size(); ++ii){
                size_t i=ord[ii]; if(!ps[i].hasBB) continue;
                for(size_t jj=ii+1; jj<ord.size(); ++jj){
                    size_t j=ord[jj]; if(!ps[j].hasBB) continue;
                    if(ps[j].bb.x1 >= ps[i].bb.x2) break;
                    if(overlap(ps[i].bb, ps[j].bb)){ ps[i].disjointAll=false; ps[j].disjointAll=false; }
                }
            }
        }
            bool anyI0=false, anyPromoted=false;
            for(size_t i=0;i<ps.size();++i){ if(ps[i].disjointAll) anyI0=true; else anyPromoted=true; }

            auto compute_pi = [&](size_t i){
                auto &in = iti->second[i];
                std::set<std::string> v1,v2; auto cA=flatten(in.ref_name,true,v1); auto cB=flatten(in.ref_name,false,v2);
                int64_t cols=std::max<int64_t>(1,in.tr.cols), rows=std::max<int64_t>(1,in.tr.rows);
                std::vector<RBox> aT,bT;
                for(int64_t rr=0;rr<rows;++rr) for(int64_t kk=0;kk<cols;++kk){
                    int64_t ox=in.tr.ox + kk*in.tr.dx + rr*in.tr.row_dx;
                    int64_t oy=in.tr.oy + kk*in.tr.dy + rr*in.tr.row_dy;
                    auto aa=xform(cA,in.tr,ox,oy); auto bb2=xform(cB,in.tr,ox,oy);
                    aT.insert(aT.end(),aa.begin(),aa.end()); bT.insert(bT.end(),bb2.begin(),bb2.end());
                }
                ps[i].r = boolop(aT,bT,op,dist);
            };

            if(anyI0){
                // Keep I0 refs (disjoint, layerwise). Promote only I1/I2.
                for(auto &b:rloc) push_boxe(b);
                for(size_t i=0;i<iti->second.size();++i){
                    auto &in = iti->second[i];
                    if(ps[i].disjointAll){
                        std::string childOut = emit_cell(in.ref_name, out, nameMap, compMemo, cellsOut, cellsFlat);
                        LdbInstance oi = in; oi.ref_name = childOut; oi.clear_info();
                        oc.instances.push_back(std::move(oi));
                    } else {
                        compute_pi(i);
                        for(auto &b:ps[i].r) push_boxe(b);
                        cellsFlat++;
                    }
                }
                cellsOut++;
                out.cell_index[oc.name]=out.cells.size();
                out.cells.push_back(std::move(oc));
                return outName;
            }
            // no I0 refs possible (all promoted) - fall through to full flatten for correctness
        }

        // Fallback: full flatten of this subtree (correctness)
        std::set<std::string> v1,v2; auto A=flatten(cname,true,v1); auto B=flatten(cname,false,v2);
        auto Rfull=boolop(A,B,op,dist);
        for(auto &b:Rfull) push_boxe(b);
        cellsOut++; cellsFlat++;
        out.cell_index[oc.name]=out.cells.size();
        out.cells.push_back(std::move(oc));
        return outName;
    }
};

static void usage(){
    fprintf(stderr,"usage: db_hierbool <in.oas> <out.oas> <op:AND|OR|NOT|XOR> <A.layer:A.dt> <B.layer:B.dt> <OUT.layer:OUT.dt>\n");
    fprintf(stderr,"  Correctness-first hierarchical boolean. Emits flat-correct result OASIS; reports hierarchy stats.\n");
    fprintf(stderr,"  ALL-ANGLE non-rectilinear polygons/paths on target layers are rejected (accuracy guard).\n");
}

static bool parse_ld(const char* s,int &l,int &d){ return std::sscanf(s,"%d:%d",&l,&d)==2; }



// ============================================================================
// HPLAN H1-H4: AND/OR/NOT/XOR through the context-variant engine (hier_engine.hpp).
// ============================================================================
namespace {
struct HierOpts { int and_owner=-1; bool and_patch=true; bool verify=false, inline_=true, report=false; std::string json, shard_json; int shards=0; std::set<std::string> preserve; size_t verify_budget=50000000; };
static HierOpts parse_hier_opts(const char* kv){
    HierOpts o; std::string s = kv? kv : "";
    if(const char* e=getenv("HIERBOOL_OPTS")){ if(!s.empty()) s+=";"; s+=e; }
    std::stringstream ss(s); std::string item;
    while(std::getline(ss,item,';')){
        auto eq=item.find('='); std::string k=item.substr(0,eq), v= eq==std::string::npos? "1" : item.substr(eq+1);
        if(k=="verify") o.verify = (v!="0");
        else if(k=="inline") o.inline_ = (v!="0");
        else if(k=="report") o.report = (v!="0");
        else if(k=="json") o.json = v;
        else if(k=="shards") o.shards = atoi(v.c_str());
        else if(k=="shard_json") o.shard_json = v;
        else if(k=="and_patch") o.and_patch = (v!="0");
        else if(k=="and_owner") o.and_owner = atoi(v.c_str());
        else if(k=="verify_budget") o.verify_budget = (size_t)strtoull(v.c_str(),nullptr,10);
        else if(k=="preserve"){ std::stringstream p(v); std::string c; while(std::getline(p,c,',')) if(!c.empty()) o.preserve.insert(c); }
    }
    return o;
}
// LdbFile (layers A=la:da, B=lb:db) -> hb::Dag.  Returns "" or an error message.
static std::string build_dag(LdbFile* f,int la,int da,int lb,int db, hb::Dag& g){
    g.cells.clear(); g.roots.clear();
    std::map<std::string,int> id;
    for(size_t i=0;i<f->cells.size();++i) id[f->cells[i].name]=(int)i;
    for(auto& ld: { std::make_pair(la,da), std::make_pair(lb,db) })
        if(f->approx_layers.count(ld))
            return "operand layer "+std::to_string(ld.first)+":"+std::to_string(ld.second)+
                   " has any-angle or round shapes that the box view approximates (accuracy guard)";
    g.cells.resize(f->cells.size());
    // the operand boxes of every cell, in file order, in threads (a flat top cell alone has millions)
    {
        auto on_demand=[](const LdbCell& c){ return c.boxes.empty() && (!c.boxes_compact.empty() || c.boxes_on_disk); };
        struct Part { size_t cell,i0,i1; std::vector<hb::Box> a,b; };
        std::vector<Part> ps; const size_t K=1u<<17;
        for(size_t i=0;i<f->cells.size();++i) if(!on_demand(f->cells[i])) for(size_t k=0;k<f->cells[i].boxes.size();k+=K){ Part q; q.cell=i; q.i0=k; q.i1=std::min(k+K,f->cells[i].boxes.size()); ps.push_back(std::move(q)); }
        hb::detail::par_for(ps.size(),true,1,[&](size_t j){
            Part& q=ps[j]; const LdbBoxElem* b=f->cells[q.cell].boxes.data();
            for(size_t k=q.i0;k<q.i1;++k){
                if(b[k].layer==la && b[k].datatype==da) q.a.push_back(hb::Box{b[k].x1,b[k].y1,b[k].x2,b[k].y2});
                if(b[k].layer==lb && b[k].datatype==db) q.b.push_back(hb::Box{b[k].x1,b[k].y1,b[k].x2,b[k].y2});
            }
        });
        for(size_t j=0;j<ps.size();){
            size_t e=j, na=0, nb=0; for(;e<ps.size() && ps[e].cell==ps[j].cell;++e){ na+=ps[e].a.size(); nb+=ps[e].b.size(); }
            hb::Cell& h=g.cells[ps[j].cell];
            if(e==j+1){ h.a=std::move(ps[j].a); h.b=std::move(ps[j].b); }
            else { h.a.reserve(na); h.b.reserve(nb); for(size_t t=j;t<e;++t){ h.a.insert(h.a.end(),ps[t].a.begin(),ps[t].a.end()); h.b.insert(h.b.end(),ps[t].b.begin(),ps[t].b.end()); } }
            j=e;
        }
    }
    for(size_t i=0;i<f->cells.size();++i){
        LdbCell& c=f->cells[i]; hb::Cell& h=g.cells[i]; h.name=c.name;
        if(c.boxes.empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)) for(auto& b:ldb_load_boxes_on_demand(c)){
            if(b.layer==la && b.datatype==da) h.a.push_back(hb::Box{b.x1,b.y1,b.x2,b.y2});
            if(b.layer==lb && b.datatype==db) h.b.push_back(hb::Box{b.x1,b.y1,b.x2,b.y2});
        }
        // accuracy guard: the box view of a cell is exact only for Manhattan polygons and
        // axis-parallel paths with flush/square ends; any-angle shapes are stored as fractured or
        // bounding-box approximations, so refuse them (the caller falls back to the flat path)
        for(auto& p:c.polys){
            const bool onA = p.layer==la && p.datatype==da, onB = p.layer==lb && p.datatype==db;
            if(!onA && !onB) continue;
            bool exact = p.pts.size()>=2;
            for(size_t k=0; exact && k<p.pts.size(); ++k){
                size_t k1 = k+1;
                if(k1==p.pts.size()){ if(p.kind==1) break; k1 = 0; }   // polygons close, paths do not
                exact = p.pts[k].x==p.pts[k1].x || p.pts[k].y==p.pts[k1].y;
            }
            if(p.kind==1 && p.pathtype==1) exact=false;                  // round ends
            if(!exact) return "any-angle polygon/path on an operand layer in cell '"+c.name+"' (accuracy guard)";
        }
    }
    // Placements.  A cell whose subtree has no operand geometry contributes nothing to the operation,
    // so its placements are left out: a data lake places every component (35 million of them in one
    // top cell) on masters that are empty unless a cell library was given, and the grid's via cells
    // may be the only ones that carry boxes.  The roots are those of the full cell graph.
    const size_t nc=f->cells.size();
    std::vector<std::vector<int>> cid(nc);
    std::vector<char> ref(nc,0);
    for(size_t i=0;i<nc;++i){
        LdbCell& c=f->cells[i]; cid[i].reserve(c.instances.size());
        const std::string* last=nullptr; int last_id=-1;
        for(auto& in:c.instances){
            if(last!=&in.ref_name.str()){
                auto it=id.find(in.ref_name);
                if(it==id.end()) return "placement of undefined cell '"+in.ref_name+"' in '"+c.name+"' (library not loaded)";
                last=&in.ref_name.str(); last_id=it->second;
            }
            cid[i].push_back(last_id); ref[(size_t)last_id]=1;
        }
    }
    std::vector<int> has(nc,-1);
    std::function<bool(int)> geo=[&](int c)->bool{ if(has[c]>=0) return has[c]; has[c]=0; bool r=!g.cells[c].a.empty()||!g.cells[c].b.empty();
        for(int ch:cid[c]){ if(r) break; r = geo(ch); } return has[c]=r; };
    for(size_t i=0;i<nc;++i) geo((int)i);
    for(size_t i=0;i<nc;++i){
        LdbCell& c=f->cells[i]; hb::Cell& h=g.cells[i];
        for(size_t k=0;k<c.instances.size();++k){
            const int ch=cid[i][k];
            if(!has[ch]) continue;
            auto& in=c.instances[k];
            bool ok=false; hb::Place p; p.child=ch;
            p.t=hb::Xf::from_ldb(in.tr.angle_deg,in.tr.mirror_x,in.tr.mag,in.tr.ox,in.tr.oy,ok);
            p.cols=std::max<int64_t>(1,in.tr.cols); p.rows=std::max<int64_t>(1,in.tr.rows);
            p.ux=in.tr.dx; p.uy=in.tr.dy; p.vx=in.tr.row_dx; p.vy=in.tr.row_dy;
            // accuracy guard: a non-orthogonal / non-integer-magnification placement over operand geometry
            if(!ok) return "non-orthogonal or non-integer-magnification placement of '"+g.cells[(size_t)ch].name+"' in '"+c.name+"' carries operand geometry (accuracy guard)";
            h.pl.push_back(p);
        }
        std::vector<int>().swap(cid[i]);
    }
    for(size_t i=0;i<nc;++i) if(!ref[i]) g.roots.push_back((int)i);
    // the file's own tops when it declares them (S_TOP_CELL): a data lake also holds unplaced
    // library views (<macro>$LEF), which are roots of the cell graph but not of the design
    { std::vector<int> r;
      for(auto& t: ldb_default_tops(f)){ auto it=id.find(t); if(it!=id.end()) r.push_back(it->second); }
      if(!r.empty()) g.roots = r; }
    return "";
}
// MAGPARSER's hook may hand an operation back to the flat path (rc 3).  A design whose top cell
// itself draws most of the operand geometry has nothing to share there: the root has no context,
// so the engine would evaluate those boxes flat and in memory, where the flat path works in bands.
// Rule: the roots hold at least HIERBOOL_ROOT_FLAT boxes (default 4,000,000; 0: never) of the two
// operand layers and at least half of their flat total.  The stand-alone tools (no flat path)
// and HIERBOOL_FORCE always run hierarchically.
static thread_local bool g_flat_fallback=false;
// one: a one-layer operation, whose caller names the layer as both operands; it counts twice as before
static bool dag_root_heavy(const hb::Dag& g, bool one, std::string& why){
    if(!g_flat_fallback || getenv("HIERBOOL_FORCE")) return false;
    long long minroot=4000000; if(const char* e=getenv("HIERBOOL_ROOT_FLAT")) minroot=atoll(e);
    if(minroot<=0) return false;
    const size_t n=g.cells.size();
    const long double w = one? 2 : 1;
    long double root=0;
    for(int r: g.roots) root += w*(long double)(g.cells[(size_t)r].a.size()+g.cells[(size_t)r].b.size());
    if(root < (long double)minroot) return false;
    std::vector<int> order; std::vector<char> seen(n,0);           // post-order: children first
    std::function<void(int)> dfs=[&](int c){ if(seen[(size_t)c]) return; seen[(size_t)c]=1; for(auto& p:g.cells[(size_t)c].pl) dfs(p.child); order.push_back(c); };
    for(int r: g.roots) dfs(r);
    std::vector<long double> mult(n,0);
    for(int r: g.roots) mult[(size_t)r]=1;
    long double total=0;
    for(size_t k=order.size(); k-- > 0;){
        const int c=order[k]; const hb::Cell& h=g.cells[(size_t)c];
        total += w*mult[(size_t)c]*(long double)(h.a.size()+h.b.size());
        for(auto& p:h.pl) mult[(size_t)p.child] += mult[(size_t)c]*(long double)p.cols*(long double)p.rows;
    }
    if(2*root < total) return false;
    char b[200]; snprintf(b,sizeof b,"the top cell itself holds %.0Lf of %.0Lf operand boxes (%.0Lf%%), nothing to share: flat path",root,total,total>0?100*root/total:100.0L);
    why=b; return true;
}
// The input file of the hierarchical operations, kept open between calls.  A MAGPARSER deck runs
// hundreds of operations on the layers of one design; reading and decoding the file each time
// costs more than the operation.  One file is cached (path, size, mtime, inode, open flags);
// HIERBOOL_FILE_CACHE=0 disables it, ldb_hier_cache_clear() frees it.  Not used in low-memory mode.
struct HierFileCache { std::mutex mu; std::string path; uint32_t flags=0; long long size=-1, mtime=-1, mnsec=-1, ino=-1; ldb_file_t* fh=nullptr; bool busy=false, encoded=false; };
static HierFileCache g_hfc;
static void dag_cache_clear();
// The hierarchical operations read boxes and placements only.  An OASIS file is therefore opened
// geometry-only: a strict-mode file would otherwise have every property parsed and kept, and a
// DEF2OASIS data lake carries several per component and per wire (tens of GB for 35M components).
// The accuracy guard does not need the exact shapes of an OASIS file (approx_layers); a GDSII
// file keeps them, so it is opened as before.
static uint32_t hier_open_flags(const char* in){
    const std::string p = in ? in : "";
    auto ends=[&](const char* e){ const size_t n=strlen(e); return p.size()>=n && strcasecmp(p.c_str()+p.size()-n,e)==0; };
    return (ends(".oas") || ends(".oasis")) ? (uint32_t)LDB_OPEN_GEOMETRY_ONLY : 0u;
}
static struct timespec file_time(const struct stat& st){
#if defined(__APPLE__)
    return st.st_mtimespec;                             // macOS name of st_mtim
#else
    return st.st_mtim;
#endif
}
static void prefetch_wait(); static void prefetch_start(LdbFile* f);
static ldb_file_t* hier_file_open(const char* in, const ldb_open_opts_t* o, char* eb, size_t n){
    prefetch_wait();
    const char* e=getenv("HIERBOOL_FILE_CACHE");
    struct stat st;
    if((e && *e=='0') || (o->flags & LDB_OPEN_LOW_MEMORY) || !in || stat(in,&st)!=0) return ldb_open_opts(in,o,eb,n);
    const long long st_msec=(long long)file_time(st).tv_sec, st_mnsec=(long long)file_time(st).tv_nsec;
    std::lock_guard<std::mutex> lk(g_hfc.mu);
    if(g_hfc.busy) return ldb_open_opts(in,o,eb,n);        // in use by another call: a private handle
    if(g_hfc.fh && g_hfc.path==in && g_hfc.flags==o->flags && g_hfc.size==(long long)st.st_size &&
       g_hfc.mtime==(long long)file_time(st).tv_sec && g_hfc.mnsec==(long long)file_time(st).tv_nsec && g_hfc.ino==(long long)st.st_ino){
        g_hfc.busy=true; return g_hfc.fh;
    }
    dag_cache_clear();
    if(g_hfc.fh){ ldb_close(g_hfc.fh); g_hfc.fh=nullptr; }
    ldb_file_t* fh=ldb_open_opts(in,o,eb,n);
    if(!fh) return nullptr;
    g_hfc.encoded=false; g_hfc.path=in; g_hfc.flags=o->flags; g_hfc.size=(long long)st.st_size; g_hfc.mtime=st_msec;
    g_hfc.mnsec=st_mnsec; g_hfc.ino=(long long)st.st_ino; g_hfc.fh=fh; g_hfc.busy=true;
    return fh;
}
// The loader has the file open and is done with it once its flatten plan exists.  Handing the model
// over instead of closing it saves the first hierarchical operation from parsing the file again.
// Off unless the caller asks (ldb_hier_adopt_want): a program without hierarchical operations
// would only hold the memory.
static std::atomic<int> g_adopt_want{0};
// bytes, or def where the system does not tell
static double mem_available(double def=0){
    double a=def;
#if defined(__APPLE__)
    vm_size_t psz=4096;
    host_page_size(mach_host_self(), &psz);
    vm_statistics64_data_t vm{};
    mach_msg_type_number_t cnt=HOST_VM_INFO64_COUNT;
    if(host_statistics64(mach_host_self(), HOST_VM_INFO64, (host_info64_t)&vm, &cnt)==KERN_SUCCESS)
        a=(double)(vm.free_count + vm.inactive_count) * (double)psz;
#else
    if(FILE* f=fopen("/proc/meminfo","r")){ char ln[160]; long long k; while(fgets(ln,sizeof ln,f)) if(sscanf(ln,"MemAvailable: %lld",&k)==1) a=1024.0*(double)k; fclose(f); }
#endif
    return a;
}
extern "C" void ldb_hier_adopt_want(int on){ g_adopt_want = on; }
// 1: the loader should keep the model whole and give it to ldb_hier_adopt.  Only OASIS files (a
// GDSII file is opened with other flags here) with something placed below the tops, up to
// HIERBOOL_KEEP_MB of boxes and placements.  Default: half of what is available beside it, but at
// least 1024.  Keeping a model is the cheap way: the first operation would parse the file again,
// with the layers the deck does not use, and hold the same model beside what was loaded meanwhile.
extern "C" int ldb_hier_adopt_ok(ldb_file_t* fh){ LDB_API_TRY
    auto* f=(LdbFile*)fh; const char* e=getenv("HIERBOOL_FILE_CACHE"); const char* lm=getenv("HIERBOOL_LOW_MEM");
    if(!f || !g_adopt_want || (e && *e=='0') || (lm && (*lm=='1'||*lm=='t'||*lm=='T'))) return 0;
    if(f->path.empty() || hier_open_flags(f->path.c_str())==0 || !f->external_libs.empty() || f->cells_consumed) return 0;
    const char* k=getenv("HIERBOOL_KEEP_MB"); const double lim=k ? atof(k)*1048576.0 : std::max(1024*1048576.0, mem_available()/2);
    double m=0; size_t inst=0;
    for(auto& c:f->cells){ if(c.boxes_on_disk) return 0; inst+=c.instances.size(); m+=(double)(c.boxes.capacity()*sizeof(LdbBoxElem)+c.boxes_compact.capacity()+c.instances.capacity()*sizeof(LdbInstance)); }
    return inst>0 && m<=lim ? 1 : 0;
 LDB_API_CATCH(0) }
// Takes fh over (the caller must not use or close it any more); closes it when it cannot be kept.
extern "C" void ldb_hier_adopt(ldb_file_t* fh){
    if(!fh) return;
    prefetch_wait();
    auto* f=(LdbFile*)fh; struct stat st;
    std::unique_lock<std::mutex> lk(g_hfc.mu);
    if(g_hfc.busy || f->cells_consumed || stat(f->path.c_str(),&st)!=0){ lk.unlock(); ldb_close(fh); return; }
    dag_cache_clear();
    if(g_hfc.fh) ldb_close(g_hfc.fh);
    g_hfc.path=f->path; g_hfc.flags=hier_open_flags(f->path.c_str()); g_hfc.size=(long long)st.st_size; g_hfc.mtime=(long long)file_time(st).tv_sec;
    g_hfc.mnsec=(long long)file_time(st).tv_nsec; g_hfc.ino=(long long)st.st_ino; g_hfc.fh=fh; g_hfc.encoded=true;
    lk.unlock(); prefetch_start(f);
}
static void hier_file_close(ldb_file_t* fh){
    { std::lock_guard<std::mutex> lk(g_hfc.mu); if(fh && fh==g_hfc.fh){ g_hfc.busy=false; return; } }
    ldb_close(fh);
}
// The operand layers of the cached file as a Dag, kept between operations (most recently used
// last, HIERBOOL_DAG_CACHE_MB, default 1024, 0: off): extracting two layers walks every box of the
// file.  A kept Dag has a uid, under which hier_min.cpp keeps its plans.
struct DagEnt { int la, da, lb, db; std::shared_ptr<hb::Dag> g; size_t bytes; bool checked; };
static std::mutex g_dag_mu;
static std::vector<DagEnt> g_dags;
static std::map<std::pair<int,int>,uint64_t> g_layer_ids;      // of the cached file
// its layers in merged flat form (flat_kernel.hpp), most recently used last
struct FlatEnt { int l, d; std::shared_ptr<hb::flat::FlatMerged> m; hb::flat::Content c; };
static std::vector<FlatEnt> g_flats;
// What the operations need of the kept file: boxes by layer (cell_split.hpp), placements, names.  A
// placement takes 32 bytes here against 200 in the reader's model, so a model taken over from the
// loader is emptied once its parts exist (strip).
struct FileParts {
    struct Small { int32_t child, arr; int8_t a,b,c,d; int32_t m; int64_t tx,ty; };      // arr: index in array, -1 for one element
    struct Array { int64_t cols,rows,ux,uy,vx,vy; };
    std::shared_ptr<const CellSplit> boxes;
    std::vector<std::vector<Small>> pl; std::vector<std::vector<Array>> array;           // per cell
    std::vector<std::string> name; std::vector<int> roots;
    std::vector<int> bad;                                        // children of placements that are not orthogonal
    bool ok=false;                                               // false: undefined cells, wide coordinates
    hb::Place place(size_t c,size_t q) const {
        const Small& s=pl[c][q]; hb::Place p; p.child=s.child; p.t.a=s.a; p.t.b=s.b; p.t.c=s.c; p.t.d=s.d; p.t.m=s.m; p.t.tx=s.tx; p.t.ty=s.ty;
        if(s.arr>=0){ const Array& r=array[c][(size_t)s.arr]; p.cols=r.cols; p.rows=r.rows; p.ux=r.ux; p.uy=r.uy; p.vx=r.vx; p.vy=r.vy; }
        return p;
    }
};
static std::shared_ptr<FileParts> g_parts;
static void dag_cache_clear(){
    std::lock_guard<std::mutex> lk(g_dag_mu);
    hb::plan_cache_drop(0);
    hb::flat_cache_drop();
    hb::flat::box_select_drop_cache();
    g_dags.clear(); g_layer_ids.clear(); g_flats.clear(); g_parts.reset();
    hb::detail::trim_heap();
}
// A model taken over from the loader has its cells encoded: decoded once, when the first operation
// needs a Dag, not at every extraction of a layer.  The caller has the file open (busy).
static void hier_file_decode(ldb_file_t* fh){
    if(((LdbFile*)fh)->cells_consumed) return;               // stripped: read from its parts
    { std::lock_guard<std::mutex> lk(g_hfc.mu); if(fh!=g_hfc.fh || !g_hfc.encoded) return; g_hfc.encoded=false; }
    auto& C=((LdbFile*)fh)->cells;
    hb::detail::par_for(C.size(),true,1,[&](size_t i){ LdbCell& c=C[i];
        if(c.boxes.empty() && !c.boxes_compact.empty()){ c.boxes=ldb_load_boxes_on_demand(c); std::vector<uint8_t>().swap(c.boxes_compact); } });
}
constexpr int kNoLayer = INT32_MIN;      // operand b of a one-layer operation
// build_dag for a stripped file
static std::string build_dag_parts(const LdbFile& f,const FileParts& P,int la,int da,int lb,int db, hb::Dag& g){
    g.cells.clear(); g.roots.clear();
    for(auto& ld: { std::make_pair(la,da), std::make_pair(lb,db) })
        if(f.approx_layers.count(ld))
            return "operand layer "+std::to_string(ld.first)+":"+std::to_string(ld.second)+
                   " has any-angle or round shapes that the box view approximates (accuracy guard)";
    const size_t nc=P.pl.size(); g.cells.resize(nc);
    const int ka=P.boxes->find(la,da), kb=P.boxes->find(lb,db);
    hb::detail::par_for(nc,true,1,[&](size_t i){
        hb::Cell& h=g.cells[i]; h.name=P.name[i];
        for(auto& o:P.boxes->own[i]) for(int s=0;s<2;++s){
            if(o.k!=(s?kb:ka)) continue;
            auto& v= s? h.b : h.a; v.reserve(o.e-o.b); const auto& b=*P.boxes->box[(size_t)o.k];
            for(uint64_t k=o.b;k<o.e;++k) v.push_back(hb::Box{b[k].x1,b[k].y1,b[k].x2,b[k].y2});
        }
    });
    std::vector<int> has(nc,-1);
    std::function<bool(int)> geo=[&](int c)->bool{ if(has[(size_t)c]>=0) return has[(size_t)c]; has[(size_t)c]=0; bool r=!g.cells[(size_t)c].a.empty()||!g.cells[(size_t)c].b.empty();
        int last=-1; for(auto& p:P.pl[(size_t)c]){ if(r) break; if(p.child!=last){ last=p.child; r=geo(last); } } has[(size_t)c]=r; return r; };
    for(size_t i=0;i<nc;++i) geo((int)i);
    for(int c:P.bad) if(has[(size_t)c]) return "non-orthogonal or non-integer-magnification placement of '"+P.name[(size_t)c]+"' carries operand geometry (accuracy guard)";
    hb::detail::par_for(nc,true,1,[&](size_t i){ auto& v=g.cells[i].pl; for(size_t k=0;k<P.pl[i].size();++k) if(has[(size_t)P.pl[i][k].child]) v.push_back(P.place(i,k)); });
    g.roots=P.roots;
    return "";
}
static std::shared_ptr<hb::Dag> dag_open(ldb_file_t* fh,int la,int da,int lb,int db, std::string& err){
    static const long long mb=[]{ const char* e=getenv("HIERBOOL_DAG_CACHE_MB"); return e?atoll(e):1024LL; }();
    bool keep; { std::lock_guard<std::mutex> lk(g_hfc.mu); keep = mb>0 && fh==g_hfc.fh; }
    if(keep){
        std::lock_guard<std::mutex> lk(g_dag_mu);
        for(size_t i=0;i<g_dags.size();++i) if(g_dags[i].la==la && g_dags[i].da==da && g_dags[i].lb==lb && g_dags[i].db==db){
            std::rotate(g_dags.begin()+(long)i, g_dags.begin()+(long)i+1, g_dags.end());
            return g_dags.back().g;
        }
    }
    hier_file_decode(fh);
    auto g=std::make_shared<hb::Dag>();
    err= ((LdbFile*)fh)->cells_consumed ? build_dag_parts(*(LdbFile*)fh,*g_parts,la,da,lb,db,*g) : build_dag((LdbFile*)fh,la,da,lb,db,*g);
    if(!err.empty() || !keep) return g;
    for(auto& c:g->cells){ c.a.shrink_to_fit(); c.b.shrink_to_fit(); c.pl.shrink_to_fit(); }
    size_t bytes=0; for(auto& c:g->cells) bytes += sizeof(hb::Cell) + (c.a.capacity()+c.b.capacity())*sizeof(hb::Box) + c.pl.capacity()*sizeof(hb::Place);
    const size_t lim=(size_t)mb<<20;
    if(bytes>lim) return g;
    static std::atomic<uint64_t> next(0); g->uid=++next;
    std::lock_guard<std::mutex> lk(g_dag_mu);
    auto layer_id=[&](int l,int d){ uint64_t& u=g_layer_ids[{l,d}]; if(!u) u=++next; return u; };
    g->uid_a=layer_id(la,da); g->uid_b=layer_id(lb,db);
    size_t tot=bytes; for(auto& e:g_dags) tot+=e.bytes;
    while(tot>lim && !g_dags.empty()){ tot-=g_dags.front().bytes; hb::plan_cache_drop(g_dags.front().g->uid); g_dags.erase(g_dags.begin()); }
    g_dags.push_back(DagEnt{la,da,lb,db,g,bytes,false});
    return g;
}
// runtime certificate of the bbox() hulls the pruning relies on (all array elements, up to 1e7);
// once per kept Dag
static long dag_selfcheck(const hb::Dag& g){
    if(g.uid){ std::lock_guard<std::mutex> lk(g_dag_mu); for(auto& e:g_dags) if(e.g->uid==g.uid && e.checked) return 0; }
    const long nb=hb::bbox_selfcheck(g,10000000);
    if(g.uid && nb==0){ std::lock_guard<std::mutex> lk(g_dag_mu); for(auto& e:g_dags) if(e.g->uid==g.uid) e.checked=true; }
    return nb;
}
}  // namespace
// ---------------------------------------------------------------------------------------------
// The result of a hierarchical operation in memory, for a caller that wants its flat boxes: the
// result cells as the engine made them.  Writing them as an OASIS file and reading that back was
// nine tenths of a Boolean on a large design (array detection sorts the boxes of every cell).
// ---------------------------------------------------------------------------------------------
struct ldb_hier_result {
    bool disjoint=false;                           // flat, and no two boxes overlap
    hb::flat::Result flat; bool is_flat=false;     // the flat boxes themselves (flat_kernel_op), no cells
    struct C { std::vector<hb::Box> box; std::vector<hb::TopoInst> inst; std::string name; int64_t n=-1; bool has=false; hb::Box bb; };
    std::vector<C> cells; std::vector<int> roots; int64_t n=0;
    int64_t merged_n=0; long double area=-1;       // boxes kept flat; area of the region, when known: cells kept beside the flat boxes
    // flat box count and hull of cell c, children first
    void measure(int c){
        C& x=cells[(size_t)c]; if(x.n>=0) return;
        x.n=0; int64_t n=(int64_t)x.box.size();
        auto grow=[&](const hb::Box& b){ x.bb = x.has? hb::hull(x.bb,b) : b; x.has=true; };
        for(auto& b:x.box) grow(b);
        for(auto& in:x.inst){
            measure(in.cell); const C& d=cells[(size_t)in.cell]; if(!d.n) continue;
            int64_t m=0;
            if(__builtin_mul_overflow(in.cols,in.rows,&m) || __builtin_mul_overflow(m,d.n,&m) || __builtin_add_overflow(n,m,&n)) throw std::runtime_error("result too large");
            const hb::Box b0=in.t.apply(d.bb);
            for(int i=0;i<4;++i){ const int64_t k=(i&1)?in.cols-1:0, r=(i&2)?in.rows-1:0, dx=k*in.ux+r*in.vx, dy=k*in.uy+r*in.vy;
                grow(hb::Box{b0.x1+dx,b0.y1+dy,b0.x2+dx,b0.y2+dy}); }
        }
        cells[(size_t)c].n=n;
    }
    const std::vector<hb::Box>& boxes(int c) const { return cells[(size_t)c].box; }
    size_t places(int c) const { return cells[(size_t)c].inst.size(); }
    hb::Place place(int c,size_t q) const { const hb::TopoInst& in=cells[(size_t)c].inst[q]; hb::Place p; p.child=in.cell; p.t=in.t; p.cols=in.cols; p.rows=in.rows; p.ux=in.ux; p.uy=in.uy; p.vx=in.vx; p.vy=in.vy; return p; }
};
namespace {
// Set by ldb_hierop_mem around an operation: the *_ex entry points hand their result cells over
// here instead of writing out_path.
static thread_local ldb_hier_result* g_mem=nullptr;
// 0: taken; otherwise the return code of the operation
static int mem_take(const hb::Dag& g, std::vector<ldb_hier_result::C>&& cells, char* eb, size_t n){
    g_mem->cells=std::move(cells); g_mem->roots=g.roots;
    g_mem->n=0;
    for(int r:g_mem->roots){
        g_mem->measure(r);
        const auto& c=g_mem->cells[(size_t)r];
        if(__builtin_add_overflow(g_mem->n,c.n,&g_mem->n)) throw std::runtime_error("result too large");
        if(c.has && (c.bb.x1<INT32_MIN || c.bb.y1<INT32_MIN || c.bb.x2>INT32_MAX || c.bb.y2>INT32_MAX)){
            if(eb) snprintf(eb,n,"result coordinates exceed 32 bits"); return 3; }
    }
    return 0;
}
static std::vector<ldb_hier_result::C> mem_cells(const hb::Dag& g, hb::TopoResult& R, bool edges){
    std::vector<ldb_hier_result::C> v(R.cells.size());
    for(size_t i=0;i<v.size();++i){
        auto& t=R.cells[i];
        v[i].box = edges? hb::edges_to_boxes(t.edges) : std::move(t.region);
        v[i].inst=std::move(t.inst);
        v[i].name = !t.name.empty() ? t.name : (i < g.cells.size() ? g.cells[i].name : ("C" + std::to_string(i)));
    }
    return v;
}
// one line of plan statistics for the minimal-promotion engine (hier_min.cpp)
static void hier_min_report(const char* tag, const char* what, const hb::Dag& g, const hb::TopoStats& s, size_t out_cells, uint64_t out_inst){
    fprintf(stderr,"[%s] op=%s cells=%zu roots=%zu elements=%llu kept_refs=%llu partial=%llu inlined=%llu (mag %llu) "
            "variants=%llu (live %llu) polygons=%llu promoted_boxes=%llu evaluated: cells=%llu polys=%llu tasks=%llu "
            "held/view boxes=%llu/%llu out_cells=%zu (cores %llu, spliced %llu) out_inst=%llu out_boxes=%llu out_edges=%llu "
            "t=%.3fs [index %.2f plan %.2f eval %.2f emit %.2f]\n",
            tag, what, g.cells.size(), g.roots.size(), (unsigned long long)s.elements, (unsigned long long)s.clean_refs,
            (unsigned long long)s.partial, (unsigned long long)s.inlined, (unsigned long long)s.mag_dirty,
            (unsigned long long)s.variants, (unsigned long long)s.live_variants, (unsigned long long)s.polys,
            (unsigned long long)s.promoted_boxes, (unsigned long long)s.cells_evaluated, (unsigned long long)s.eval_polys,
            (unsigned long long)s.eval_tasks, (unsigned long long)s.residual_a, (unsigned long long)s.residual_b,
            out_cells, (unsigned long long)s.core_cells, (unsigned long long)s.inlined_cells, (unsigned long long)out_inst, (unsigned long long)s.out_boxes,
            (unsigned long long)s.out_edges, s.t_eval, s.t_index, s.t_plan, s.t_cmp, s.t_emit);
}
static void xf_to_ldb(const hb::Xf& t, LdbTransform& tr){
    int det=t.a*t.d-t.b*t.c; tr.mirror_x = det<0;
    int r = (t.a==1)?0:(t.c==1)?1:(t.a==-1)?2:3; tr.angle_deg = 90.0*r; tr.mag=(double)t.m; tr.ox=t.tx; tr.oy=t.ty;
}
// Result cells of the minimal-promotion engine -> output cells, children first.  Result cells
// [0, Dag cells) are the Dag cells with nothing promoted; the rest are variants and shared cores.
// A cell is emitted only if its flattened result is nonempty.
static void emit_topo_cells(const hb::Dag& g, const hb::TopoResult& R, bool edges, int outl, int outd, LdbFile& out, uint64_t& n_inst){
    auto rname=[&](int c)->std::string{ return !R.cells[c].name.empty()? R.cells[c].name : g.cells[c].name; };
    std::vector<char> done(R.cells.size(),0), nonempty(R.cells.size(),0), emitted(R.cells.size(),0);
    std::function<bool(int)> ne=[&](int c)->bool{
        if(done[c]) return nonempty[c]; done[c]=1;
        bool r=!R.cells[c].region.empty() || !R.cells[c].edges.empty();
        for(auto& in:R.cells[c].inst) r = ne(in.cell) || r;
        return nonempty[c]=r; };
    std::function<void(int)> emit=[&](int c){
        if(emitted[c]) return; emitted[c]=1;
        for(auto& in:R.cells[c].inst) if(ne(in.cell)) emit(in.cell);
        LdbCell oc; oc.name=rname(c);
        std::vector<hb::Box> eb; if(edges) eb=hb::edges_to_boxes(R.cells[c].edges);
        for(auto& b: edges? eb : R.cells[c].region){ LdbBoxElem be; be.layer=outl; be.datatype=outd; be.kind=2; be.x1=b.x1; be.y1=b.y1; be.x2=b.x2; be.y2=b.y2; oc.boxes.push_back(be); }
        for(auto& in:R.cells[c].inst){
            if(!ne(in.cell)) continue;
            LdbInstance li; li.ref_name=rname(in.cell); xf_to_ldb(in.t,li.tr);
            li.tr.cols=in.cols; li.tr.rows=in.rows; li.tr.dx=in.ux; li.tr.dy=in.uy; li.tr.row_dx=in.vx; li.tr.row_dy=in.vy;
            oc.refs.insert(li.ref_name); oc.instances.push_back(std::move(li)); ++n_inst;
        }
        out.cell_index[oc.name]=out.cells.size(); out.cells.push_back(std::move(oc));
    };
    for(int r:g.roots) emit(r);
    if(out.cells.empty()){ LdbCell oc; oc.name = g.roots.empty()? "TOP" : g.cells[g.roots.back()].name; out.cell_index[oc.name]=0; out.cells.push_back(oc); }
}
}  // namespace

extern "C" void ldb_hier_cache_clear(void){
    std::lock_guard<std::mutex> lk(g_hfc.mu);
    if(!g_hfc.busy){ dag_cache_clear(); hb::flat::gpu_flat_drop_caches(); }
    if(g_hfc.fh && !g_hfc.busy){ ldb_close(g_hfc.fh); g_hfc.fh=nullptr; g_hfc.path.clear(); }
}

extern "C" int ldb_hierbool_ex(const char* in, const char* outp, const char* op_s,
                               int la,int da,int lb,int db,int outl,int outd, const char* opts_kv,
                               char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    int op=op_code(op_s); if(op<0 || op>3){ if(errbuf) snprintf(errbuf,errbuf_sz,"ldb_hierbool_ex: op must be AND/OR/NOT/XOR"); return -2; }
    HierOpts ho=parse_hier_opts(opts_kv);
    ldb_open_opts_t oopts{0}; const char* lm=std::getenv("HIERBOOL_LOW_MEM"); bool lowmem = lm && (*lm=='1'||*lm=='t'||*lm=='T');
    oopts.flags = hier_open_flags(in);
    if(lowmem) oopts.flags = LDB_OPEN_LOW_MEMORY | LDB_OPEN_GEOMETRY_ONLY;
    ldb_file_t* fh=hier_file_open(in,&oopts,errbuf,errbuf_sz); if(!fh) return -1;
    if(lowmem) ldb_apply_low_memory(fh,1);
    auto* f=(LdbFile*)fh;
    std::string e; const bool one=false;
    const std::shared_ptr<hb::Dag> gp=dag_open(fh,la,da,one?kNoLayer:lb,one?kNoLayer:db,e); const hb::Dag& g=*gp;
    if(!e.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(dag_root_heavy(g,one,e)){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(ho.report) fputs(hb::dag_report(g).c_str(), stderr);
    // Default: minimal promotion (hier_min.cpp), every box evaluated once per cell, variants shared
    // by promoted set.  The context-variant engine (one result cell per distinct context geometry)
    // stays for what only it has: PRESERVE_HIERARCHY, the JSON plan and the shard plan; or
    // HIERBOOL_ENGINE=context.
    { const char* en=getenv("HIERBOOL_ENGINE");
      const bool ctx_engine = (en && !strcmp(en,"context")) || !ho.preserve.empty() || !ho.json.empty() || ho.shards>0 || !ho.inline_;
      if(!ctx_engine){
        hb::TopoResult R=hb::hier_bool_min(g,op,50000000,ho.and_owner);
        if(!R.error.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier engine: %s",R.error.c_str()); hier_file_close(fh); return 5; }
        if(g_mem){
            hier_min_report("hierbool", op_name(op), g, R.st, R.cells.size(), 0);
            const int mrc=mem_take(g,mem_cells(g,R,false),errbuf,errbuf_sz); hier_file_close(fh); return mrc;
        }
        LdbFile out; out.format=2; out.dbu_per_micron = f->dbu_per_micron>0? f->dbu_per_micron : 1000.0;
        uint64_t n_inst=0;
        emit_topo_cells(g,R,false,outl,outd,out,n_inst);
        hier_min_report("hierbool", op_name(op), g, R.st, out.cells.size(), n_inst);
        ldb_oasis_write_opts_t wo; ldb_oasis_write_opts_default(&wo);
        int rc=ldb_write_oasis_opts((ldb_file_t*)&out,outp,&wo,errbuf,errbuf_sz);
        if(rc!=0){ hier_file_close(fh); return -1; }
        if(ho.verify){
            size_t vchecked=0; long double varea=0;
            for(int r:g.roots){
                bool ov1=false,ov2=false,ov3=false;
                auto A=hb::flatten_dag(g,r,true,ho.verify_budget,ov1);
                auto B=hb::flatten_dag(g,r,false,ho.verify_budget,ov2);
                hb::TopoOut H=hb::flatten_topo(R,r,ho.verify_budget,ov3);
                if(ov1||ov2||ov3){ fprintf(stderr,"[hierbool] verify skipped for root %s: flat budget %zu exceeded\n",g.cells[r].name.c_str(),ho.verify_budget); continue; }
                auto ref=hb::region_op(A,B,op); auto x=hb::region_op(ref,H.region,hb::OP_XOR);
                long double xa=hb::region_area(x);
                vchecked++; varea+=hb::region_area(ref);
                if(xa!=0){ fprintf(stderr,"[hierbool] verify root=%s flat_area=%.0Lf xor_area=%.0Lf MISMATCH\n",g.cells[r].name.c_str(),hb::region_area(ref),xa);
                    if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool xor_vs_flat nonzero (area %.0Lf)",xa); hier_file_close(fh); return 4; }
            }
            fprintf(stderr,"[hierbool] verify OK: %zu/%zu roots flat-vs-hier XOR area 0 (total flat area %.0Lf)\n",vchecked,g.roots.size(),varea);
        }
        hier_file_close(fh); return 0;
      }
    }
    hb::Options o; o.op=op; o.preserve=ho.preserve; o.inline_singletons=ho.inline_; o.and_owner=ho.and_owner; o.and_patch=ho.and_patch;
    hb::Result R=hb::hier_bool(g,o);
    if(!R.error.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier engine: %s",R.error.c_str()); hier_file_close(fh); return 5; }
    hb::finalize_output(g,R,o);
    // emit: post-order from roots so children precede parents
    LdbFile out; out.format=2; out.dbu_per_micron = f->dbu_per_micron>0? f->dbu_per_micron : 1000.0;
    std::vector<char> done(R.vars.size(),0);
    std::function<void(int)> emit=[&](int v){
        if(done[v]) return; done[v]=1;
        for(auto& in:R.vars[v].inst) emit(in.var);
        LdbCell oc; oc.name=R.vars[v].name;
        for(auto& b:R.vars[v].out){ LdbBoxElem be; be.layer=outl; be.datatype=outd; be.kind=2; be.x1=b.x1; be.y1=b.y1; be.x2=b.x2; be.y2=b.y2; oc.boxes.push_back(be); }
        for(auto& in:R.vars[v].inst){
            LdbInstance li; li.ref_name=R.vars[in.var].name; xf_to_ldb(in.t,li.tr);
            li.tr.cols=in.cols; li.tr.rows=in.rows; li.tr.dx=in.ux; li.tr.dy=in.uy; li.tr.row_dx=in.vx; li.tr.row_dy=in.vy;
            oc.refs.insert(li.ref_name); oc.instances.push_back(std::move(li));
        }
        out.cell_index[oc.name]=out.cells.size(); out.cells.push_back(std::move(oc));
    };
    for(int v:R.root_vars) if(R.vars[v].nonempty) emit(v);
    if(out.cells.empty()){ LdbCell oc; oc.name = g.roots.empty()? "TOP" : g.cells[g.roots.back()].name; out.cell_index[oc.name]=0; out.cells.push_back(oc); }
    fprintf(stderr,"[hierbool] op=%s cells=%llu placements=%llu flat_inst=%.0Lf variants=%llu (ctx %llu) patches=%llu orbit_elems=%llu indiv_elems=%llu out_cells=%llu out_inst=%llu out_boxes=%llu flat_equiv_boxes=%.0Lf J=%.1f t=%.3f/%.3f/%.3fs [plan %.2f ctx %.2f resolve %.2f leaf %.2f]\n",
        op_name(op),(unsigned long long)R.st.cells,(unsigned long long)R.st.placements,R.st.flat_instances,(unsigned long long)R.st.variants,(unsigned long long)R.st.variants_ctx,(unsigned long long)R.st.patches,
        (unsigned long long)R.st.elements_by_orbit,(unsigned long long)R.st.elements_individual,(unsigned long long)R.st.out_cells,(unsigned long long)R.st.out_instances,
        (unsigned long long)R.st.out_boxes,R.st.out_flat_boxes,R.st.cost_J,R.st.t_build,R.st.t_eval,R.st.t_emit,R.st.t_plan,R.st.t_ctx,R.st.t_resolve,R.st.t_leaf);
    ldb_oasis_write_opts_t wo; ldb_oasis_write_opts_default(&wo);
    int rc=ldb_write_oasis_opts((ldb_file_t*)&out,outp,&wo,errbuf,errbuf_sz);
    if(rc!=0){ hier_file_close(fh); return -1; }
    if(!ho.json.empty()){ FILE* jf=fopen(ho.json.c_str(),"w"); if(jf){ fputs(hb::stats_json(g,R,o).c_str(),jf); fclose(jf); } }
    if(ho.shards>0 && !ho.shard_json.empty()){ FILE* jf=fopen(ho.shard_json.c_str(),"w"); if(jf){ fputs(hb::shard_plan(g,R,ho.shards).c_str(),jf); fclose(jf); } }
    if(ho.verify){
        size_t vchecked=0; long double varea=0;
        for(size_t i=0;i<g.roots.size();++i){
            bool ov1=false,ov2=false,ov3=false;
            auto A=hb::flatten_dag(g,g.roots[i],true,ho.verify_budget,ov1);
            auto B=hb::flatten_dag(g,g.roots[i],false,ho.verify_budget,ov2);
            int rv=R.root_vars[i];
            auto H= R.vars[rv].nonempty? hb::flatten_result(R,rv,ho.verify_budget,ov3) : std::vector<hb::Box>{};
            if(ov1||ov2||ov3){ fprintf(stderr,"[hierbool] verify skipped for root %s: flat budget %zu exceeded\n",g.cells[g.roots[i]].name.c_str(),ho.verify_budget); continue; }
            auto ref=hb::region_op(A,B,op); auto x=hb::region_op(ref,H,hb::OP_XOR);
            long double xa=hb::region_area(x);
            vchecked++; varea+=hb::region_area(ref);
            if(xa!=0) fprintf(stderr,"[hierbool] verify root=%s flat_area=%.0Lf xor_area=%.0Lf MISMATCH\n",g.cells[g.roots[i]].name.c_str(),hb::region_area(ref),xa);
            if(xa!=0){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool xor_vs_flat nonzero (area %.0Lf)",xa); hier_file_close(fh); return 4; }
        }
        fprintf(stderr,"[hierbool] verify OK: %zu/%zu roots flat-vs-hier XOR area 0 (total flat area %.0Lf)\n",vchecked,g.roots.size(),varea);
    }
    hier_file_close(fh); return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// ============================================================================
// Exact POLYGON / EDGE topological selectors through the hierarchical engine (hier_topo.hpp,
// lean/HierBoolean/PolyTopo.lean).  Polygons are 4-connected components of the point set (PNUM),
// so the result does not depend on how any cell cuts its geometry into boxes.  Edge ops emit
// 1-unit strips on the interior side of each selected boundary edge.
// ============================================================================
extern "C" int ldb_hiertopo_ex(const char* in, const char* outp, const char* op_s,
                               int la,int da,int lb,int db,int outl,int outd, const char* opts_kv,
                               char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    const int op=hb::topo_code(op_s);
    if(op<0){ if(errbuf) snprintf(errbuf,errbuf_sz,"ldb_hiertopo_ex: '%s' is not a topological selector",op_s?op_s:""); return -2; }
    HierOpts ho=parse_hier_opts(opts_kv);
    hb::TopoParam TP;   // predicate range lo=..;hi=.. (polygon / edge predicates, dbu or dbu^2)
    { std::stringstream ss(opts_kv?opts_kv:""); std::string it;
      while(std::getline(ss,it,';')){ auto q=it.find('='); if(q==std::string::npos) continue;
        if(it.substr(0,q)=="lo") TP.lo=std::atoll(it.c_str()+q+1); else if(it.substr(0,q)=="hi") TP.hi=std::atoll(it.c_str()+q+1); } }
    ldb_open_opts_t oopts{0}; const char* lm=std::getenv("HIERBOOL_LOW_MEM"); bool lowmem = lm && (*lm=='1'||*lm=='t'||*lm=='T');
    oopts.flags = hier_open_flags(in);
    if(lowmem) oopts.flags = LDB_OPEN_LOW_MEMORY | LDB_OPEN_GEOMETRY_ONLY;
    ldb_file_t* fh=hier_file_open(in,&oopts,errbuf,errbuf_sz); if(!fh) return -1;
    if(lowmem) ldb_apply_low_memory(fh,1);
    auto* f=(LdbFile*)fh;
    std::string e; const bool one=hb::topo_is_pred(op);
    const std::shared_ptr<hb::Dag> gp=dag_open(fh,la,da,one?kNoLayer:lb,one?kNoLayer:db,e); const hb::Dag& g=*gp;
    if(!e.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(dag_root_heavy(g,one,e)){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(long nb=hb::flat_root(g,!hb::topo_is_pred(op))>=0 ? 0 : dag_selfcheck(g)){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier topo: bbox self-check failed (%ld)",nb); hier_file_close(fh); return 5; }
    hb::TopoResult R=hb::hier_topo(g,op,50000000,TP);
    if(!R.error.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier topo: %s",R.error.c_str()); hier_file_close(fh); return 5; }
    if(g_mem){
        hier_min_report("hiertopo", hb::topo_name(op), g, R.st, R.cells.size(), 0);
        const int mrc=mem_take(g,mem_cells(g,R,hb::topo_is_edge(op)),errbuf,errbuf_sz); hier_file_close(fh); return mrc;
    }
    LdbFile out; out.format=2; out.dbu_per_micron = f->dbu_per_micron>0? f->dbu_per_micron : 1000.0;
    uint64_t n_inst=0;
    emit_topo_cells(g,R,hb::topo_is_edge(op),outl,outd,out,n_inst);
    hier_min_report("hiertopo", hb::topo_name(op), g, R.st, out.cells.size(), n_inst);
    ldb_oasis_write_opts_t wo; ldb_oasis_write_opts_default(&wo);
    int rc=ldb_write_oasis_opts((ldb_file_t*)&out,outp,&wo,errbuf,errbuf_sz);
    if(rc!=0){ hier_file_close(fh); return -1; }
    if(ho.verify){
        size_t checked=0;
        for(int r:g.roots){
            bool o1=false,o2=false,o3=false;
            auto A=hb::flatten_dag(g,r,true,ho.verify_budget,o1), B=hb::flatten_dag(g,r,false,ho.verify_budget,o2);
            hb::TopoOut H=hb::flatten_topo(R,r,ho.verify_budget,o3);
            if(o1||o2||o3){ fprintf(stderr,"[hiertopo] verify skipped for root %s: flat budget exceeded\n",g.cells[r].name.c_str()); continue; }
            hb::TopoOut F=hb::topo_flat(A,B,op,TP);
            bool same = F.npoly==H.npoly && F.region.size()==H.region.size() && F.edges.size()==H.edges.size();
            for(size_t i=0; same && i<F.region.size(); ++i){ auto&x=F.region[i]; auto&y=H.region[i]; same = x.x1==y.x1&&x.y1==y.y1&&x.x2==y.x2&&x.y2==y.y2; }
            for(size_t i=0; same && i<F.edges.size(); ++i) same = F.edges[i]==H.edges[i];
            if(!same){
                fprintf(stderr,"[hiertopo] verify root=%s MISMATCH flat npoly=%llu boxes=%zu edges=%zu hier npoly=%llu boxes=%zu edges=%zu\n",
                        g.cells[r].name.c_str(),(unsigned long long)F.npoly,F.region.size(),F.edges.size(),(unsigned long long)H.npoly,H.region.size(),H.edges.size());
                if(errbuf) snprintf(errbuf,errbuf_sz,"hiertopo flat-vs-hier mismatch"); hier_file_close(fh); return 4;
            }
            ++checked;
            fprintf(stderr,"[hiertopo] verify root=%s OK: polygons=%llu boxes=%zu edges=%zu identical to flat\n",
                    g.cells[r].name.c_str(),(unsigned long long)F.npoly,F.region.size(),F.edges.size());
        }
        fprintf(stderr,"[hiertopo] verify OK: %zu/%zu roots\n",checked,g.roots.size());
    }
    hier_file_close(fh); return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// ============================================================================
// DIMENSIONAL checks (WIDTH / SPACE / ENCLOSURE) through the hierarchical engine
// (hier_topo.hpp hier_dim, lean/HierBoolean/DimCheck.lean).  All thresholds ds[0..nds) are
// answered by one hierarchical plan (halo = max ds) and one run search per cell.
// Output: threshold k -> layer out_layer / datatype out_dt+k (union of the violating runs);
// ENCLOSURE zero-length markers (inner edge on the outer edge) -> datatype out_dt+100+k as
// 1-unit strips on the inner side.
// ============================================================================
extern "C" int ldb_hierdim_ex(const char* in, const char* outp, const char* op_s,
                              int la,int da,int lb,int db,int outl,int outd, const int64_t* ds, int nds,
                              const char* opts_kv, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    const int op=hb::dim_code(op_s);
    if(op<0){ if(errbuf) snprintf(errbuf,errbuf_sz,"ldb_hierdim_ex: '%s' is not WIDTH|SPACE|ENCLOSURE",op_s?op_s:""); return -2; }
    if(nds<1||!ds){ if(errbuf) snprintf(errbuf,errbuf_sz,"ldb_hierdim_ex: no thresholds"); return -2; }
    std::vector<int64_t> D(ds,ds+nds);
    HierOpts ho=parse_hier_opts(opts_kv);
    ldb_open_opts_t oopts{0}; const char* lm=std::getenv("HIERBOOL_LOW_MEM"); bool lowmem = lm && (*lm=='1'||*lm=='t'||*lm=='T');
    oopts.flags = hier_open_flags(in);
    if(lowmem) oopts.flags = LDB_OPEN_LOW_MEMORY | LDB_OPEN_GEOMETRY_ONLY;
    ldb_file_t* fh=hier_file_open(in,&oopts,errbuf,errbuf_sz); if(!fh) return -1;
    if(lowmem) ldb_apply_low_memory(fh,1);
    auto* f=(LdbFile*)fh;
    std::string e; const bool one=op!=hb::D_ENCL;
    const std::shared_ptr<hb::Dag> gp=dag_open(fh,la,da,one?kNoLayer:lb,one?kNoLayer:db,e); const hb::Dag& g=*gp;
    if(!e.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(dag_root_heavy(g,one,e)){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); hier_file_close(fh); return 3; }
    if(long nb=hb::flat_root(g,op==hb::D_ENCL)>=0 ? 0 : dag_selfcheck(g)){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier dim: bbox self-check failed (%ld)",nb); hier_file_close(fh); return 5; }
    hb::DimResult R=hb::hier_dim(g,op,D);
    if(!R.error.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier dim: %s",R.error.c_str()); hier_file_close(fh); return 5; }
    std::string dl; for(auto d:D) dl+=(dl.empty()?"":",")+std::to_string(d);
    if(g_mem){        // the runs of the first threshold, as on out_layer/out_dt of the file
        hier_min_report("hierdim", (std::string(hb::dim_name(op))+" thresholds="+dl).c_str(), g, R.st, R.cells.size(), 0);
        std::vector<ldb_hier_result::C> v(R.cells.size());
        for(size_t i=0;i<v.size();++i){
            auto& t=R.cells[i]; v[i].inst=std::move(t.inst);
            v[i].name = !t.name.empty() ? t.name : (i < g.cells.size() ? g.cells[i].name : ("C" + std::to_string(i)));
            if(t.res.empty()) continue;
            std::vector<hb::Box> u=std::move(t.res[0].h);
            if(t.res[0].v.empty()){ v[i].box=std::move(u); continue; }      // canonical already
            u.insert(u.end(),t.res[0].v.begin(),t.res[0].v.end());
            v[i].box=hb::region_merge(u);
        }
        const int mrc=mem_take(g,std::move(v),errbuf,errbuf_sz); hier_file_close(fh); return mrc;
    }
    LdbFile out; out.format=2; out.dbu_per_micron = f->dbu_per_micron>0? f->dbu_per_micron : 1000.0;
    auto rname=[&](int c)->std::string{ return !R.cells[c].name.empty()? R.cells[c].name : g.cells[c].name; };
    std::vector<char> done(R.cells.size(),0), nonempty(R.cells.size(),0), emitted(R.cells.size(),0);
    std::function<bool(int)> ne=[&](int c)->bool{
        if(done[c]) return nonempty[c]; done[c]=1;
        bool r=false; for(auto& x:R.cells[c].res) r = r || !x.h.empty() || !x.v.empty() || !x.e.empty();
        for(auto& in:R.cells[c].inst) r = ne(in.cell) || r;
        return nonempty[c]=r; };
    uint64_t n_inst=0, n_box=0;
    std::function<void(int)> emit=[&](int c){
        if(emitted[c]) return; emitted[c]=1;
        for(auto& in:R.cells[c].inst) if(ne(in.cell)) emit(in.cell);
        LdbCell oc; oc.name=rname(c);
        for(size_t k=0;k<R.cells[c].res.size();++k){
            const hb::DimOut& x=R.cells[c].res[k];
            std::vector<hb::Box> u=x.h; u.insert(u.end(),x.v.begin(),x.v.end()); u=hb::region_merge(u);
            for(auto& b:u){ LdbBoxElem be; be.layer=outl; be.datatype=outd+(int)k; be.kind=2; be.x1=b.x1; be.y1=b.y1; be.x2=b.x2; be.y2=b.y2; oc.boxes.push_back(be); ++n_box; }
            for(auto& b:hb::edges_to_boxes(x.e)){ LdbBoxElem be; be.layer=outl; be.datatype=outd+100+(int)k; be.kind=2; be.x1=b.x1; be.y1=b.y1; be.x2=b.x2; be.y2=b.y2; oc.boxes.push_back(be); ++n_box; }
        }
        for(auto& in:R.cells[c].inst){
            if(!ne(in.cell)) continue;
            LdbInstance li; li.ref_name=rname(in.cell); xf_to_ldb(in.t,li.tr);
            li.tr.cols=in.cols; li.tr.rows=in.rows; li.tr.dx=in.ux; li.tr.dy=in.uy; li.tr.row_dx=in.vx; li.tr.row_dy=in.vy;
            oc.refs.insert(li.ref_name); oc.instances.push_back(std::move(li)); ++n_inst;
        }
        out.cell_index[oc.name]=out.cells.size(); out.cells.push_back(std::move(oc));
    };
    for(int r:g.roots) emit(r);
    if(out.cells.empty()){ LdbCell oc; oc.name = g.roots.empty()? "TOP" : g.cells[g.roots.back()].name; out.cell_index[oc.name]=0; out.cells.push_back(oc); }
    hier_min_report("hierdim", (std::string(hb::dim_name(op))+" thresholds="+dl).c_str(), g, R.st, out.cells.size(), n_inst);
    (void)n_box;
    ldb_oasis_write_opts_t wo; ldb_oasis_write_opts_default(&wo);
    int rc=ldb_write_oasis_opts((ldb_file_t*)&out,outp,&wo,errbuf,errbuf_sz);
    if(rc!=0){ hier_file_close(fh); return -1; }
    if(ho.verify){
        size_t checked=0;
        for(int r:g.roots){
            bool o1=false,o2=false,o3=false;
            auto A=hb::flatten_dag(g,r,true,ho.verify_budget,o1), B=hb::flatten_dag(g,r,false,ho.verify_budget,o2);
            auto H=hb::flatten_dim(R,r,ho.verify_budget,o3);
            if(o1||o2||o3){ fprintf(stderr,"[hierdim] verify skipped for root %s: flat budget exceeded\n",g.cells[r].name.c_str()); continue; }
            auto F=hb::dim_flat(op,A,B,D);
            for(size_t k=0;k<D.size();++k){
                if(!hb::dim_same(F[k],H[k])){
                    fprintf(stderr,"[hierdim] verify root=%s threshold=%lld MISMATCH\n",g.cells[r].name.c_str(),(long long)D[k]);
                    if(errbuf) snprintf(errbuf,errbuf_sz,"hierdim flat-vs-hier mismatch"); hier_file_close(fh); return 4;
                }
            }
            // the multi-threshold pass equals one pass per threshold
            for(size_t k=0;k<D.size();++k){
                auto one=hb::dim_flat(op,A,B,{D[k]});
                if(!hb::dim_same(one[0],F[k])){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierdim multi-threshold mismatch"); hier_file_close(fh); return 4; }
            }
            ++checked;
            fprintf(stderr,"[hierdim] verify root=%s OK: %zu thresholds identical to flat (and to single-threshold runs)\n",g.cells[r].name.c_str(),D.size());
        }
        fprintf(stderr,"[hierdim] verify OK: %zu/%zu roots\n",checked,g.roots.size());
    }
    hier_file_close(fh); return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// Flat DIMENSIONAL check on box lists (MAGPARSER), threshold k -> cb with layer = k (union of the
// violating runs; ENCLOSURE zero-length edges as strips with layer = 100 + k).
extern "C" int ldb_dim_flat(const char* op_s, const int64_t* a, int64_t na, const int64_t* b, int64_t nb,
                            const int64_t* ds, int nds, ldb_box_cb cb, void* ud){ LDB_API_TRY
    const int op=hb::dim_code(op_s); if(op<0||!cb||nds<1) return -2;
    std::vector<hb::Box> A((size_t)std::max<int64_t>(na,0)), B((size_t)std::max<int64_t>(nb,0));
    for(int64_t i=0;i<na;++i) A[i]=hb::Box{a[4*i],a[4*i+1],a[4*i+2],a[4*i+3]};
    for(int64_t i=0;i<nb;++i) B[i]=hb::Box{b[4*i],b[4*i+1],b[4*i+2],b[4*i+3]};
    auto o=hb::dim_flat(op,A,B,std::vector<int64_t>(ds,ds+nds));
    for(size_t k=0;k<o.size();++k){
        std::vector<hb::Box> u=o[k].h; u.insert(u.end(),o[k].v.begin(),o[k].v.end());
        for(auto& x:hb::region_merge(u)) cb(ud,"",(int)k,0,2,x.x1,x.y1,x.x2,x.y2);
        for(auto& x:hb::edges_to_boxes(o[k].e)) cb(ud,"",100+(int)k,0,2,x.x1,x.y1,x.x2,x.y2);
    }
    return 0;
 LDB_API_CATCH(-1) }
extern "C" int ldb_is_dim_op(const char* op){ return hb::dim_code(op)>=0 ? 1 : 0; }

// MAGPARSER hierarchical hook with a value range: DIMENSIONAL checks use lo as the threshold,
// polygon / edge predicates select [lo, hi), everything else is ldb_hierop_file(dist = lo).
extern "C" int ldb_hierop_file2(const char* in, const char* outp, const char* op_s,
                                int la,int da,int lb,int db,int outl,int outd, int64_t lo, int64_t hi,
                                char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    // The loader has seen this file and found no placed geometry below its tops (a flat file, or a
    // data lake with empty masters): nothing to share, and reading it again costs as much as the
    // operation.  rc 3: the caller runs the flat operation.
    if(in && ldb_known_geometry_flat(in)==1 && !getenv("HIERBOOL_FORCE")){
        if(errbuf) snprintf(errbuf,errbuf_sz,"no placed geometry below the top cell (flat design): flat path");
        return 3;
    }
    struct Scope { Scope(){ g_flat_fallback=true; } ~Scope(){ g_flat_fallback=false; } } scope;
    const int tc=hb::topo_code(op_s);
    // The same decision from the statistics the loader took of this file, before it is opened again
    // (reading a 35M-component lake takes about a minute): top-heavy operands, or an owner layer
    // whose top-level boxes lie over most of the other layer below.
    if(in && !getenv("HIERBOOL_FORCE")){
        long long minroot=4000000; if(const char* e=getenv("HIERBOOL_ROOT_FLAT")) minroot=atoll(e);
        const int oc=op_code(op_s);
        const int cls = (tc>=0 || hb::dim_code(op_s)>=0) ? 4 : (oc>=0 && oc<=3 ? oc : 5);
        std::string why;
        if(ldb_hier_stats_decide(in,la,da,lb,db,cls,(double)minroot,why)==1){
            if(errbuf) snprintf(errbuf,errbuf_sz,"%s",why.c_str());
            return 3;
        }
    }
    if(tc>=0 && hb::topo_is_pred(tc)){
        std::string kv="lo="+std::to_string((long long)lo)+";hi="+std::to_string((long long)hi);
        return ldb_hiertopo_ex(in,outp,op_s,la,da,lb,db,outl,outd,kv.c_str(),errbuf,errbuf_sz);
    }
    return ldb_hierop_file(in,outp,op_s,la,da,lb,db,outl,outd,lo,errbuf,errbuf_sz);
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

bool ldb_hier_stats_layer(const std::string& path, int l, int d, double& flat, double& handled);    // layoutdb_hier.cpp
namespace {
double env_num(const char* name, double def){ const char* e=getenv(name); return e? atof(e) : def; }
std::shared_ptr<FileParts> file_parts(LdbFile* f){
    { std::lock_guard<std::mutex> lk(g_dag_mu); if(g_parts) return g_parts; }
    auto P=std::make_shared<FileParts>(); const size_t nc=f->cells.size();
    std::atomic<bool> bad(false);
    static const bool verbose=getenv("HIERBOOL_KERNEL_VERBOSE")!=nullptr;
    auto t0=std::chrono::steady_clock::now(); auto lap=[&](const char* w){ const auto t=std::chrono::steady_clock::now(); if(verbose) fprintf(stderr,"[flatkernel]   %-9s %.3f s\n",w,std::chrono::duration<double>(t-t0).count()); t0=t; };
    P->boxes = f->split ? f->split : ldb_split_cells(f);
    lap("split");
    // placements, as build_dag reads them
    std::unordered_map<std::string,int> id; id.reserve(2*nc); for(size_t i=0;i<nc;++i) id[f->cells[i].name]=(int)i;
    if(!P->boxes) bad=true;
    P->pl.resize(nc); P->array.resize(nc); P->name.resize(nc); for(size_t i=0;i<nc;++i) P->name[i]=f->cells[i].name;
    std::vector<char> ref(nc,0); std::vector<std::vector<int>> odd(nc); std::mutex mu;
    for(size_t i=0;i<nc;++i){
        const LdbCell& c=f->cells[i]; auto& v=P->pl[i]; v.resize(c.instances.size()); const size_t K=1u<<14;
        hb::detail::par_for((v.size()+K-1)/K,true,1,[&](size_t q){
            const std::string* last=nullptr; int last_id=-1; std::vector<int> o;
            for(size_t k=q*K;k<std::min(v.size(),(q+1)*K);++k){
                const auto& in=c.instances[k];
                if(last!=&in.ref_name.str()){ auto it=id.find(in.ref_name); last=&in.ref_name.str(); last_id= it==id.end()? -1 : it->second; if(last_id<0) bad=true; }
                bool ok=false; const hb::Xf t=hb::Xf::from_ldb(in.tr.angle_deg,in.tr.mirror_x,in.tr.mag,in.tr.ox,in.tr.oy,ok);
                if(t.m>INT32_MAX) bad=true;
                v[k]=FileParts::Small{last_id,-1,(int8_t)t.a,(int8_t)t.b,(int8_t)t.c,(int8_t)t.d,(int32_t)t.m,t.tx,t.ty};
                if(!ok) o.push_back(last_id);
            }
            if(!o.empty()){ std::lock_guard<std::mutex> lk(mu); odd[i].insert(odd[i].end(),o.begin(),o.end()); }
        });
        for(size_t k=0;k<v.size();++k){ const LdbTransform& t=c.instances[k].tr; if(t.cols<=1 && t.rows<=1) continue;
            v[k].arr=(int32_t)P->array[i].size(); P->array[i].push_back({std::max<int64_t>(1,t.cols),std::max<int64_t>(1,t.rows),t.dx,t.dy,t.row_dx,t.row_dy}); }
    }
    if(!bad) for(auto& v:P->pl) for(auto& p:v) ref[(size_t)p.child]=1;
    for(size_t i=0;i<nc;++i) if(!ref[i]) P->roots.push_back((int)i);
    // the file's own tops when it declares them (S_TOP_CELL): a data lake also holds unplaced
    // library views (<macro>$LEF), which are roots of the cell graph but not of the design
    { std::vector<int> r;
      for(auto& t: ldb_default_tops(f)){ auto it=id.find(t); if(it!=id.end()) r.push_back(it->second); }
      if(!r.empty()) P->roots = r; }
    for(size_t i=0;i<nc;++i) P->bad.insert(P->bad.end(),odd[i].begin(),odd[i].end());
    std::sort(P->bad.begin(),P->bad.end()); P->bad.erase(std::unique(P->bad.begin(),P->bad.end()),P->bad.end());
    if(!bad){   // a cell below itself: left to the operations that report it
        std::vector<char> st(nc,0); std::function<void(int)> dfs=[&](int c){ st[(size_t)c]=1; int last=-1;
            for(auto& p:P->pl[(size_t)c]){ if(p.child==last) continue; last=p.child; if(st[(size_t)last]==1) bad=true; else if(!st[(size_t)last]) dfs(last); } st[(size_t)c]=2; };
        for(size_t i=0;i<nc;++i) if(!st[i]) dfs((int)i);
    }
    // Optimal hierarchy 2D lattice array synthesis on scattered placement lists (e.g., DEF2OASIS rows,
    // filler/tap cells, and via arrays): exact multiset partition into (cols x rows) lattice placements.
    if(!bad){
        const char* se = getenv("HIERBOOL_SYNTH_ARRAYS");
        const bool do_synth = !(se && *se == '0');
        const size_t min_pl = (size_t)std::max(2.0, env_num("HIERBOOL_SYNTH_MIN", 8192.0));
        if(do_synth){
            uint64_t tot_col = 0, tot_arr = 0;
            for(size_t i=0;i<nc;++i){
                if(P->pl[i].size() < min_pl) continue;
                std::vector<hb::TopoInst> ti; ti.reserve(P->pl[i].size());
                for(size_t k=0;k<P->pl[i].size();++k){
                    const hb::Place pl = P->place(i,k);
                    hb::TopoInst t; t.cell=pl.child; t.t=pl.t; t.cols=pl.cols; t.rows=pl.rows;
                    t.ux=pl.ux; t.uy=pl.uy; t.vx=pl.vx; t.vy=pl.vy;
                    ti.push_back(t);
                }
                uint64_t na_c = 0;
                const uint64_t col = hb::synthesize_2d_arrays(ti, na_c);
                if(col > 0){
                    tot_col += col; tot_arr += na_c;
                    P->pl[i].clear(); P->pl[i].reserve(ti.size());
                    P->array[i].clear();
                    for(const auto& t : ti){
                        int32_t arr_idx = -1;
                        if(t.cols > 1 || t.rows > 1){
                            arr_idx = (int32_t)P->array[i].size();
                            P->array[i].push_back({std::max<int64_t>(1,t.cols),std::max<int64_t>(1,t.rows),t.ux,t.uy,t.vx,t.vy});
                        }
                        P->pl[i].push_back(FileParts::Small{t.cell,arr_idx,(int8_t)t.t.a,(int8_t)t.t.b,(int8_t)t.t.c,(int8_t)t.t.d,(int32_t)t.t.m,t.t.tx,t.t.ty});
                    }
                    P->pl[i].shrink_to_fit(); P->array[i].shrink_to_fit();
                }
            }
            if(verbose && tot_col > 0)
                fprintf(stderr,"[flatkernel]   synth2d   collapsed %llu placements into %llu 2D arrays\n",
                        (unsigned long long)tot_col, (unsigned long long)tot_arr);
        }
    }
    P->ok=!bad;
    lap("places");
    std::lock_guard<std::mutex> lk(g_dag_mu);
    { std::lock_guard<std::mutex> lf(g_hfc.mu); if((ldb_file_t*)f==g_hfc.fh) g_parts=P; }
    return P;
}
// Splitting the file into its layers takes about half a second on a large design and needs nothing
// the loader still works on, so it starts when the loader hands the file over (HIERBOOL_PREFETCH=0:
// at the first operation; 1: for small files too).  Every use of the file waits for it.  The future is destroyed before
// the caches above, and waits then too.
std::future<void> g_prefetch;
struct OneLayer {        // a layer of the file, for FlatWalk
    struct Span {
        const hb::flat::B32* p; size_t n;
        struct It { const hb::flat::B32* p; hb::Box operator*() const { return hb::Box{p->x1,p->y1,p->x2,p->y2}; } It& operator++(){ ++p; return *this; } bool operator!=(const It& o) const { return p!=o.p; } };
        size_t size() const { return n; } It begin() const { return {p}; } It end() const { return {p+n}; } hb::Box operator[](size_t i) const { return *It{p+i}; }
    };
    const FileParts& f; std::vector<Span> b;
    OneLayer(const FileParts& P,int k) : f(P), b(P.pl.size(),Span{nullptr,0}) {
        if(k>=0) for(size_t c=0;c<b.size();++c) for(auto& o:P.boxes->own[c]) if(o.k==k) b[c]=Span{P.boxes->box[(size_t)k]->data()+o.b,(size_t)(o.e-o.b)}; }
    Span boxes(int c) const { return b[(size_t)c]; }
    size_t places(int c) const { return f.pl[(size_t)c].size(); }
    hb::Place place(int c,size_t q) const { return f.place((size_t)c,q); }
};
// a layer of the open file in merged flat form, kept (HIERBOOL_FLAT_CACHE_MB, default 3072..7168 by RAM); null: not possible
const int kBoxList=INT_MIN;                     // FlatEnt::l of a list of boxes, known by its content
void flat_keep(FlatEnt&& e){                     // with g_dag_mu held
    static const double def_mb=std::min(4096.0,std::max(2048.0,mem_available(0)/(16.0*1048576.0)));
    const double lim=env_num("HIERBOOL_FLAT_CACHE_MB",env_num("HIERBOOL_CACHE_BUDGET_MB",def_mb))*1048576.0;
    double tot=(double)e.m->bytes(); for(auto& x:g_flats) tot+=(double)x.m->bytes();
    bool dropped=false;
    while(tot>lim && !g_flats.empty()){ tot-=(double)g_flats.front().m->bytes(); g_flats.erase(g_flats.begin()); dropped=true; }
    if(tot<=lim) g_flats.push_back(std::move(e));
    if(dropped) hb::detail::trim_heap();
}
// The same for a list of boxes: the result of an earlier operation, or a layer that did not come
// from the open file.  keep: false when nothing will use it again.
std::shared_ptr<hb::flat::FlatMerged> flat_boxes(const hb::flat::B32* p,int64_t n,bool keep){
    const hb::flat::Content c=hb::flat::content_of(p,(size_t)n);
    { std::lock_guard<std::mutex> lk(g_dag_mu);
      for(size_t i=0;i<g_flats.size();++i) if(g_flats[i].l==kBoxList && g_flats[i].c==c){
          auto m=g_flats[i].m; if(keep) std::rotate(g_flats.begin()+(long)i,g_flats.begin()+(long)i+1,g_flats.end()); else g_flats.erase(g_flats.begin()+(long)i);
          return m; } }
    hb::flat::Boxes raw; raw.resize((size_t)n); const size_t G=1u<<16;
    hb::detail::par_for(((size_t)n+G-1)/G,true,1,[&](size_t k){ memcpy(raw.data()+k*G,p+k*G,std::min(G,(size_t)n-k*G)*sizeof(*p)); });
    auto m=hb::flat::merge_layer(std::move(raw));
    if(keep){ std::lock_guard<std::mutex> lk(g_dag_mu); flat_keep(FlatEnt{kBoxList,0,m,c}); }
    return m;
}
std::shared_ptr<hb::flat::FlatMerged> flat_layer(ldb_file_t* fh,int l,int d){
    { std::lock_guard<std::mutex> lk(g_dag_mu);
      for(size_t i=0;i<g_flats.size();++i) if(g_flats[i].l==l && g_flats[i].d==d){ std::rotate(g_flats.begin()+(long)i,g_flats.begin()+(long)i+1,g_flats.end()); return g_flats.back().m; } }
    static const bool verbose=getenv("HIERBOOL_KERNEL_VERBOSE")!=nullptr;
    const auto t0=std::chrono::steady_clock::now(); auto sec=[&]{ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
    const auto P=file_parts((LdbFile*)fh); if(!P->ok) return nullptr;
    const double t_parts=sec();
    hb::flat::Boxes raw;
    {
        const OneLayer src(*P,P->boxes->find(l,d));
        hb::detail::FlatWalk<OneLayer> w(src,P->pl.size());
        int64_t n=0; for(int r:P->roots) n+=w.count(r);
        // accuracy guard, as in build_dag: such a placement matters if there is something of the layer below it
        for(int c:P->bad) if(w.count(c)>0) return nullptr;
        raw.resize((size_t)n); std::atomic<bool> wide(false);
        w.run(P->roots,[&](int64_t i,const hb::Box& b){
            if(b.x1<INT32_MIN || b.y1<INT32_MIN || b.x2>INT32_MAX || b.y2>INT32_MAX) wide=true;
            raw[(size_t)i]=hb::flat::B32{(int32_t)b.x1,(int32_t)b.y1,(int32_t)b.x2,(int32_t)b.y2}; });
        if(verbose) fprintf(stderr,"[flatkernel] layer %d:%d raw boxes=%lld parts %.3f flatten %.3f s\n",l,d,(long long)n,t_parts,sec()-t_parts);
        if(wide) return nullptr;
    }
    auto m=hb::flat::merge_layer(std::move(raw));
    std::lock_guard<std::mutex> lk(g_dag_mu);
    { std::lock_guard<std::mutex> lf(g_hfc.mu); if(fh!=g_hfc.fh) return m; }       // a private handle
    flat_keep(FlatEnt{l,d,m,{}});
    return m;
}
// The operation on the kept merged flat layers, for a caller that wants a flat result.  Used for
// large operands (HIERBOOL_KERNEL_MIN flat boxes, default 200,000) whose cells repeat too little
// for the plan to win: fewer than 8 (Booleans) or 20 (selectors, checks) flat boxes per box the plan
// would handle; HIERBOOL_KERNEL_GAIN replaces both.  SIZE has no plan.
// a, b: operands given as boxes instead of layers of the file.  There is no plan for those, and the
// other way is the flat operation of the caller, so sharing does not matter then.
// 0: done; 1: not for this operation.
struct BoxList { const int32_t* p; int64_t n; bool keep; };
bool flat_kernel_size(double n,bool no_plan=false){
    static const double fmin=env_num("HIERBOOL_KERNEL_MIN",200000);
    static const double fmax=env_num("HIERBOOL_KERNEL_MAX",150e6);
    static const double fmax_np=env_num("HIERBOOL_KERNEL_MAX",250e6);
    return n>=(no_plan?std::min(fmin,1000.0):fmin) && n<=(no_plan?fmax_np:fmax);
}
int flat_kernel_op(const char* in,const char* op_s,int la,int da,int lb,int db,int64_t lo,int64_t hi,ldb_hier_result& R,const BoxList* a=nullptr,const BoxList* b=nullptr){
    const bool shrink=!strcmp(op_s,"SIZE");              // by lo: > 0 smaller, < 0 larger
    const int bc=op_code(op_s), tc=hb::topo_code(op_s), dc=hb::dim_code(op_s);
    const bool boolean=!shrink && tc<0 && dc<0 && bc>=0 && bc<=3 && hb::flat::supported_bool(bc);
    if((!in && !(a && b)) || (!shrink && !boolean && !(tc>=0 && hb::flat::supported_topo(tc)) && dc<0)) return 1;
    if((shrink || dc>=0) && ((lo<=0 && !shrink) || lo==0 || lo>INT32_MAX/4 || lo<-INT32_MAX/4)) return 1;
    const bool plan=!a && !b;
    if(plan && getenv("HIERBOOL_FORCE")) return 1;
    const bool two = boolean || (tc>=0 && !hb::topo_is_pred(tc)) || dc==hb::D_ENCL;
    double fa=0,ha=0,fb=0,hb_=0;
    if(a) fa=ha=(double)a->n; else if(!ldb_hier_stats_layer(in,la,da,fa,ha)) return 1;
    if(two){ if(b) fb=hb_=(double)b->n; else if(!ldb_hier_stats_layer(in,lb,db,fb,hb_)) return 1; }
    static const double gain_env=env_num("HIERBOOL_KERNEL_GAIN",-1);
    const double gain= gain_env>=0? gain_env : shrink? 1e30 : boolean? 8 : 20;
    static const bool verbose=getenv("HIERBOOL_KERNEL_VERBOSE")!=nullptr;
    if(verbose) fprintf(stderr,"[flatkernel] %s %d:%d %d:%d flat boxes %.0f, %.1f per box handled by a plan\n",op_s,la,da,lb,db,fa+fb,(fa+fb)/std::max(1.0,ha+hb_));
    if(!flat_kernel_size(fa+fb, shrink || !plan) || (plan && fa+fb>=gain*(ha+hb_))) return 1;
    {   // the layers and their merge take up to 100 bytes per flat box
        const double avail=mem_available(1e30);
        if(100*(fa+fb)>avail/2) return 1;
    }
    const auto t0=std::chrono::steady_clock::now(); auto lap=[&]{ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
    ldb_open_opts_t oo{0}; oo.flags=hier_open_flags(in); char eb[256];
    const bool file=!a || (two && !b);
    ldb_file_t* fh=file? hier_file_open(in,&oo,eb,sizeof eb) : nullptr; if(file && !fh) return 1;
    struct Close { ldb_file_t* f; ~Close(){ if(f) hier_file_close(f); } } close_{fh};
    const double t_open=lap();
    auto* f=(LdbFile*)fh;
    if((!a && f->approx_layers.count({la,da})) || (two && !b && f->approx_layers.count({lb,db}))) return 1;
    const auto A= a? flat_boxes((const hb::flat::B32*)a->p,a->n,a->keep) : flat_layer(fh,la,da); if(!A) return 1;
    const auto B= !two? nullptr : b? flat_boxes((const hb::flat::B32*)b->p,b->n,b->keep) : flat_layer(fh,lb,db); if(two && !B) return 1;
    const double t_layers=lap();
    if(shrink && lo<0 && (A->hull.x1+lo<INT32_MIN || A->hull.y1+lo<INT32_MIN || A->hull.x2-lo>INT32_MAX || A->hull.y2-lo>INT32_MAX)) return 1;
    uint64_t np=0; hb::TopoParam P; P.lo=lo; P.hi=hi;
    R.flat = shrink ? (lo>0 ? hb::flat::shrink_op(*A,lo) : hb::flat::grow_op(*A,-lo)) : boolean ? hb::flat::bool_op(*A,*B,bc) : tc>=0 ? hb::flat::topo_op(*A,B.get(),tc,P,np) : hb::flat::dim_op(*A,B.get(),dc,lo);
    R.is_flat=true; R.n=(int64_t)R.flat.size(); R.disjoint=boolean || (tc>=0 && hb::topo_is_poly(tc));
    const bool gpu_used = hb::flat::gpu_flat_enabled(A->box().size() + (B ? B->box().size() : 0));
    fprintf(stderr,"[flatkernel%s] op=%s boxes=%zu/%zu polygons=%zu out=%zu t=%.3fs [open %.3f layers %.3f op %.3f]\n",
            gpu_used ? "-gpu" : "", op_s, A->box().size(), B?B->box().size():0, A->npoly(), (size_t)R.n,
            lap(), t_open, t_layers-t_open, lap()-t_layers);
    return 0;
}
}  // namespace

namespace {
static void prefetch_wait(){ if(g_prefetch.valid()) g_prefetch.wait(); }
static void prefetch_start(LdbFile* f){
    const char* e=getenv("HIERBOOL_PREFETCH"); if(e && *e=='0') return;
    double m=0; for(auto& c:f->cells) m+=(double)c.boxes_compact.size(); if(m<1e6 && !(e && *e)) return;       // small: at the first use
    g_prefetch=std::async(std::launch::async,[f]{ try{
        const auto P=file_parts(f); if(!P->ok) return;
        // strip: from here on the operations read the parts
        f->cells_consumed=true; f->split.reset();
        for(auto& c:f->cells){ std::vector<LdbBoxElem>().swap(c.boxes); std::vector<uint8_t>().swap(c.boxes_compact); std::vector<LdbInstance>().swap(c.instances); }
        hb::detail::trim_heap();
    } catch(...){} });         // tried again at the first use
}
}  // namespace

namespace {
// Fast bottom-up cell-level disjointness check & per-cell canonical merge on a hierarchical Boolean
// result.  Returns true when every cell's own boxes are canonicalized and no sibling/array placements
// overlap in area, so the flattened boxes are already interior-disjoint without flattening 150M boxes!
static bool try_hier_disjoint(ldb_hier_result& R){
    const size_t nc = R.cells.size();
    if(nc == 0 || R.roots.empty()) return true;
    std::vector<char> vis(nc,0), has_bb(nc,0);
    std::vector<hb::Box> cbb(nc);
    std::vector<int> topo; topo.reserve(nc);
    std::function<void(int)> dfs=[&](int c){
        if(c<0 || (size_t)c>=nc || vis[(size_t)c]) return;
        vis[(size_t)c]=1;
        for(const auto& in:R.cells[(size_t)c].inst) dfs(in.cell);
        topo.push_back(c);
    };
    for(int r:R.roots) dfs(r);
    for(int c:topo){
        auto& C = R.cells[(size_t)c];
        if(C.box.size() >= 2) C.box = hb::region_merge(C.box);
        C.n = -1; C.has = false;
        hb::Box bb{0,0,0,0}; bool hb_any=false;
        std::vector<hb::Box> parts;
        if(!C.box.empty()){
            hb::Box lb; hb::bbox_of(C.box, lb);
            bb = lb; hb_any = true;
            parts.push_back(lb);
        }
        for(const auto& in : C.inst){
            if(in.cell<0 || (size_t)in.cell>=nc || !has_bb[(size_t)in.cell]) continue;
            const hb::Box b0 = in.t.apply(cbb[(size_t)in.cell]);
            hb::Box pb = b0;
            const int64_t km = std::max<int64_t>(0, in.cols-1), rm = std::max<int64_t>(0, in.rows-1);
            const int64_t dx1 = km*in.ux, dy1 = km*in.uy, dx2 = rm*in.vx, dy2 = rm*in.vy;
            pb = hb::hull(pb, hb::Box{b0.x1+dx1, b0.y1+dy1, b0.x2+dx1, b0.y2+dy1});
            pb = hb::hull(pb, hb::Box{b0.x1+dx2, b0.y1+dy2, b0.x2+dx2, b0.y2+dy2});
            pb = hb::hull(pb, hb::Box{b0.x1+dx1+dx2, b0.y1+dy1+dy2, b0.x2+dx1+dx2, b0.y2+dy1+dy2});
            if(in.cols > 1 && hb::ovl(b0, hb::Box{b0.x1+in.ux, b0.y1+in.uy, b0.x2+in.ux, b0.y2+in.uy})) return false;
            if(in.rows > 1 && hb::ovl(b0, hb::Box{b0.x1+in.vx, b0.y1+in.vy, b0.x2+in.vx, b0.y2+in.vy})) return false;
            if(in.cols > 1 && in.rows > 1){
                if(hb::ovl(b0, hb::Box{b0.x1+in.ux+in.vx, b0.y1+in.uy+in.vy, b0.x2+in.ux+in.vx, b0.y2+in.uy+in.vy})) return false;
                if(hb::ovl(b0, hb::Box{b0.x1+in.ux-in.vx, b0.y1+in.uy-in.vy, b0.x2+in.ux-in.vx, b0.y2+in.uy-in.vy})) return false;
            }
            parts.push_back(pb);
            bb = hb_any ? hb::hull(bb, pb) : pb; hb_any = true;
        }
        if(parts.size() > 1){
            if(parts.size() > 500000) return false;
            std::vector<size_t> ord(parts.size());
            for(size_t i=0;i<parts.size();++i) ord[i]=i;
            std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b){ return parts[a].x1 < parts[b].x1; });
            for(size_t i=0;i<ord.size();++i){
                const hb::Box& pi = parts[ord[i]];
                for(size_t j=i+1;j<ord.size();++j){
                    const hb::Box& pj = parts[ord[j]];
                    if(pj.x1 >= pi.x2) break;
                    if(hb::ovl(pi, pj)) return false;
                }
            }
        }
        has_bb[(size_t)c] = hb_any ? 1 : 0;
        cbb[(size_t)c] = bb;
    }
    // Check roots don't overlap each other if multiple roots exist
    for(size_t i=0;i<R.roots.size();++i){
        if(!has_bb[(size_t)R.roots[i]]) continue;
        for(size_t j=i+1;j<R.roots.size();++j)
            if(has_bb[(size_t)R.roots[j]] && hb::ovl(cbb[(size_t)R.roots[i]], cbb[(size_t)R.roots[j]])) return false;
    }
    R.n = 0;
    for(int r:R.roots){ R.measure(r); R.n += R.cells[(size_t)r].n; }
    R.disjoint = true;
    return true;
}

static void compute_hier_result_digest(const ldb_hier_result& R, hb::detail::BoxDigest& out){
    out = hb::detail::BoxDigest{};
    if(R.n <= 0) return;
    if(R.is_flat){ R.flat.digest(out); return; }
    hb::detail::FlatWalk<ldb_hier_result> w(R, R.cells.size());
    const int64_t n = R.n;
    const size_t nslots = (size_t)std::max(1, std::min<int>(hb::detail::engine_threads() * 4, 128));
    std::vector<hb::detail::BoxDigest> td(nslots);
    std::vector<std::mutex> mus(nslots);
    w.run(R.roots, [&](int64_t idx, const hb::Box& b){
        // Group consecutive indices into coarse stripes to avoid lock contention
        const size_t s = (size_t)((uint64_t)(idx >> 12) % nslots);
        std::lock_guard<std::mutex> lk(mus[s]);
        td[s].add((int32_t)b.x1, (int32_t)b.y1, (int32_t)b.x2, (int32_t)b.y2);
    });
    for(const auto& d : td) out.merge(d);
    (void)n;
}
}  // namespace

// Extended ldb_hierop_mem: when keep_lhs == 0 (dead CTR result layer), skips materializing/copying
// flat box arrays back to Fortran and optionally computes exact LAYER_DIGEST in zero extra memory.
extern "C" int ldb_hierop_mem_ex(const char* in, const char* op_s, int la,int da,int lb,int db, int64_t lo, int64_t hi,
                                 int keep_lhs, int want_digest, int64_t* digest4,
                                 ldb_hier_result_t** res, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(!res) return -2;
    *res=nullptr;
    if(digest4){ digest4[0]=0; digest4[1]=0; digest4[2]=0; digest4[3]=0; }
    const int oc=op_code(op_s);
    const char* en=getenv("HIERBOOL_ENGINE"); const HierOpts ho=parse_hier_opts(nullptr);
    if((hb::topo_code(op_s)<0 && hb::dim_code(op_s)<0 && !(oc>=0 && oc<=3) && strcmp(op_s,"SIZE")) || getenv("HIERBOOL_LEGACY") || (en && !strcmp(en,"context")) ||
       ho.verify || !ho.inline_ || !ho.json.empty() || ho.shards>0 || !ho.preserve.empty()){
        if(errbuf) snprintf(errbuf,errbuf_sz,"needs the file form"); return 6; }
    std::unique_ptr<ldb_hier_result> R(new ldb_hier_result);
    struct MemScope { MemScope(ldb_hier_result* r){ g_mem=r; hb::flat_result_wanted()=true; } ~MemScope(){ g_mem=nullptr; hb::flat_result_wanted()=false; } };
    if(flat_kernel_op(in,op_s,la,da,lb,db,lo,hi,*R)==0){
        if(!keep_lhs){
            if(digest4){
                if(want_digest){ hb::detail::BoxDigest dg; compute_hier_result_digest(*R, dg); digest4[0]=dg.n; digest4[1]=dg.area; digest4[2]=(int64_t)dg.hsum; digest4[3]=(int64_t)dg.hxor; }
                else digest4[0]=R->n;
            }
            R.reset();
            return 0;
        }
        *res=R.release(); return 0;
    }
    if(!strcmp(op_s,"SIZE")){ if(errbuf) snprintf(errbuf,errbuf_sz,"not for the kept flat layers"); return 6; }
    int rc; { MemScope ms(R.get()); rc=ldb_hierop_file2(in,"",op_s,la,da,lb,db,la,da,lo,hi,errbuf,errbuf_sz); }
    // Fast cell-level disjointness proof first; fall back to flat merge_layer only if result cells overlap.
    if(rc==0 && oc>=0 && oc<=3 && !R->is_flat && R->n>0){
        if(!try_hier_disjoint(*R) && (double)R->n<=env_num("HIERBOOL_KERNEL_MAX",150e6)){
            hb::flat::Boxes b; b.resize((size_t)R->n);
            if(ldb_hier_result_fill(R.get(),(int32_t*)b.data(),R->n)==0){
                uint64_t hboxes=0; for(auto& c:R->cells) hboxes+=c.box.size();
                std::vector<ldb_hier_result::C> saved_cells; std::vector<int> saved_roots;
                if(keep_lhs && R->cells.size()>1 && hboxes>0 && hboxes*2 < (uint64_t)R->n){
                    saved_cells=std::move(R->cells); saved_roots=std::move(R->roots);
                }
                R.reset(new ldb_hier_result);
                const auto M=hb::flat::merge_layer(std::move(b), false);
                long double region=0;
                if(!saved_cells.empty()) for(auto& q:M->box()) region+=(long double)((int64_t)q.x2-q.x1)*(long double)((int64_t)q.y2-q.y1);
                R->flat.add(M->keep);
                R->is_flat=true; R->n=(int64_t)R->flat.size(); R->disjoint=true;
                if(!saved_cells.empty()){ R->cells=std::move(saved_cells); R->roots=std::move(saved_roots); R->area=region; R->merged_n=R->n; }
            }
        }
    }
    if(rc==0){
        if(!keep_lhs){
            if(digest4){
                if(want_digest){ hb::detail::BoxDigest dg; compute_hier_result_digest(*R, dg); digest4[0]=dg.n; digest4[1]=dg.area; digest4[2]=(int64_t)dg.hsum; digest4[3]=(int64_t)dg.hxor; }
                else digest4[0]=R->n;
            }
            R.reset();
            return 0;
        }
        *res=R.release();
    }
    return rc;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

extern "C" int ldb_hierop_mem(const char* in, const char* op_s, int la,int da,int lb,int db, int64_t lo, int64_t hi,
                              ldb_hier_result_t** res, char* errbuf, size_t errbuf_sz){
    return ldb_hierop_mem_ex(in, op_s, la, da, lb, db, lo, hi, 1, 0, nullptr, res, errbuf, errbuf_sz);
}

// ---------------------------------------------------------------------------------------------
// Kept hierarchical outputs for direct hierarchical `exec oasout` without flattening.
// Bounded by HIERBOOL_OUT_CACHE_MB (default 512 MB); invalidated when a layer is overwritten/freed.
// ---------------------------------------------------------------------------------------------
namespace {
struct KeptHierOut {
    std::vector<ldb_hier_result::C> cells;
    std::vector<int> roots;
    int64_t flat_n = 0;
    size_t bytes = 0;
    int64_t merged_n = 0;       // boxes of the flat layer
    long double area = -1;      // of the region; -1: not known, and the cells do not overlap
};
// The union of two layers comes as two trees of cells, one a layer: LEAF and LEAF$B placed alike.
// Cells placed alike in a cell become one that holds what both hold.  false: too many new cells.
static bool fold_cells(ldb_hier_result& T){
    const size_t lim=4*T.cells.size()+16;
    std::vector<int64_t> uses(T.cells.size(),0); for(auto& c:T.cells) for(auto& in:c.inst) ++uses[(size_t)in.cell];
    std::map<std::pair<int,int>,int> made; std::vector<char> done(T.cells.size(),0); bool ok=true;
    auto both=[&](int a,int b){
        const auto k=std::minmax(a,b); auto it=made.find(k); if(it!=made.end()) return it->second;
        if(T.cells.size()>=lim){ ok=false; return a; }
        ldb_hier_result::C c; c.name=T.cells[(size_t)a].name; c.box=T.cells[(size_t)a].box; c.inst=T.cells[(size_t)a].inst;
        const auto& d=T.cells[(size_t)b]; c.box.insert(c.box.end(),d.box.begin(),d.box.end()); c.inst.insert(c.inst.end(),d.inst.begin(),d.inst.end());
        const int z=(int)T.cells.size(); for(auto& in:c.inst) ++uses[(size_t)in.cell];
        T.cells.push_back(std::move(c)); uses.push_back(0); done.push_back(0);
        made[k]=z; return z; };
    std::function<void(int)> norm=[&](int c){
        if(done[(size_t)c] || !ok) return;
        done[(size_t)c]=1;
        std::vector<hb::Box> box=std::move(T.cells[(size_t)c].box); std::vector<hb::TopoInst> in=std::move(T.cells[(size_t)c].inst), out;
        for(size_t i=0;i<in.size();++i){                          // a cell placed here only, and not moved: part of this one
            const hb::TopoInst q=in[i]; if(!(q.cols*q.rows==1 && q.t==hb::Xf{} && uses[(size_t)q.cell]==1)){ out.push_back(q); continue; }
            const auto& d=T.cells[(size_t)q.cell]; box.insert(box.end(),d.box.begin(),d.box.end()); in.insert(in.end(),d.inst.begin(),d.inst.end());
        }
        std::map<std::array<int64_t,13>,size_t> at; in.clear();
        for(auto& q:out){
            auto r=at.emplace(std::array<int64_t,13>{q.t.a,q.t.b,q.t.c,q.t.d,q.t.m,q.t.tx,q.t.ty,q.cols,q.rows,q.ux,q.uy,q.vx,q.vy},in.size());
            if(r.second){ in.push_back(q); continue; }
            int& have=in[r.first->second].cell; if(have!=q.cell){ have=both(have,q.cell); ++uses[(size_t)have]; }
        }
        T.cells[(size_t)c].box=std::move(box); T.cells[(size_t)c].inst=in;
        for(auto& q:in) norm(q.cell); };
    for(int r:T.roots) norm(r);
    return ok;
}
// Make the boxes of the flattened cells disjoint, so that the areas of a file add up: cells placed
// alike are joined, the boxes of one cell are merged, and what a cell draws over the cells placed in
// it is cut away.  The region stays the same.  false: placements still overlap each other (or it is
// too much work); only the flat boxes will do.
static bool make_disjoint(KeptHierOut& kh){
    if(kh.area<0) return true;
    ldb_hier_result T; T.cells=std::move(kh.cells); T.roots=kh.roots;
    struct Back { ldb_hier_result& t; KeptHierOut& k; ~Back(){ k.cells=std::move(t.cells); } } back{T,kh};
    size_t nc=T.cells.size();
    auto sum=[](const std::vector<hb::Box>& v){ long double a=0; for(auto& b:v) if(b.x2>b.x1 && b.y2>b.y1) a+=(long double)(b.x2-b.x1)*(long double)(b.y2-b.y1); return a; };
    std::vector<int> order; std::vector<char> seen(nc,0);          // children first
    std::function<void(int)> visit=[&](int c){ if(seen[(size_t)c]) return; seen[(size_t)c]=1; for(auto& in:T.cells[(size_t)c].inst) visit(in.cell); order.push_back(c); };
    for(int r:T.roots) visit(r);
    auto total=[&]{
        std::vector<long double> a(nc,0);
        for(int c:order){ long double t=sum(T.cells[(size_t)c].box);
            for(auto& in:T.cells[(size_t)c].inst) t+=(long double)in.cols*(long double)in.rows*(long double)in.t.m*(long double)in.t.m*a[(size_t)in.cell];
            a[(size_t)c]=t; }
        long double t=0; for(int r:T.roots) t+=a[(size_t)r];
        return t; };
    if(total()==kh.area) return true;
    if(!fold_cells(T)) return false;
    nc=T.cells.size(); order.clear(); seen.assign(nc,0); for(int r:T.roots) visit(r);
    for(size_t i=0;i<nc;++i) if(!seen[i]) T.cells[i].name.clear();      // not written: its name is free
    // the merged boxes of a, or those of a without b
    auto part=[](const std::vector<hb::Box>& a, const std::vector<hb::Box>* b, bool& ok){
        if(a.size()+(b?b->size():0)<20000) return b? hb::region_op(a,*b,hb::OP_NOT) : hb::region_merge(a);
        auto narrow=[&](const std::vector<hb::Box>& v){ hb::flat::Boxes o; o.resize(v.size());
            for(size_t i=0;i<v.size();++i){ const auto& q=v[i]; if(q.x1<INT32_MIN || q.y1<INT32_MIN || q.x2>INT32_MAX || q.y2>INT32_MAX) ok=false;
                o[i]=hb::flat::B32{(int32_t)q.x1,(int32_t)q.y1,(int32_t)q.x2,(int32_t)q.y2}; }
            return o; };
        std::vector<hb::Box> out; auto wide=[&](const hb::flat::Boxes& v){ out.reserve(v.size()); for(auto& q:v) out.push_back(hb::Box{q.x1,q.y1,q.x2,q.y2}); };
        hb::flat::Boxes na=narrow(a), nb; if(b) nb=narrow(*b); if(!ok) return out;
        const auto A=hb::flat::merge_layer(std::move(na));
        if(!b) wide(A->box()); else { const auto B=hb::flat::merge_layer(std::move(nb)); wide(hb::flat::bool_op(*A,*B,hb::OP_NOT).take()); }
        return out; };
    for(int c:order){ auto& v=T.cells[(size_t)c].box; if(v.size()<2) continue;
        bool ok=true; auto m=part(v,nullptr,ok); if(!ok) return false;
        if(sum(m)<sum(v)) v=std::move(m); }
    if(total()==kh.area) return true;
    int64_t work=4*std::max<int64_t>(kh.flat_n,1000000); size_t mixed=0;
    for(int c:order) if(!T.cells[(size_t)c].box.empty() && !T.cells[(size_t)c].inst.empty()) ++mixed;
    if((double)mixed*(double)nc>1e9) return false;
    for(int c:order){
        auto& C=T.cells[(size_t)c]; if(C.box.empty() || C.inst.empty()) continue;
        std::vector<hb::Box> own; own.swap(C.box);
        hb::Box h; hb::bbox_of(own,h);
        hb::detail::FlatWalk<ldb_hier_result> w(T,nc); const int64_t n=w.count(c);
        std::vector<hb::Box> below((size_t)n); if((work-=n)>=0) w.run(std::vector<int>{c},[&](int64_t i,const hb::Box& b){ below[(size_t)i]=b; });
        own.swap(C.box); if(work<0) return false;
        below.erase(std::remove_if(below.begin(),below.end(),[&](const hb::Box& b){ return b.x1>=h.x2 || b.x2<=h.x1 || b.y1>=h.y2 || b.y2<=h.y1; }),below.end());
        if(below.empty()) continue;
        bool ok=true; auto m=part(C.box,&below,ok); if(!ok) return false;
        if(sum(m)<sum(C.box)) C.box=std::move(m);
    }
    if(total()!=kh.area) return false;
    int64_t n=0; for(int c:order) n+=(int64_t)T.cells[(size_t)c].box.size();
    return n<=kh.merged_n;                                         // cut into more pieces than the flat layer has: that one then
}
static std::mutex g_kept_hier_mu;
static std::map<std::pair<int,int>, KeptHierOut> g_kept_hier;
static size_t g_kept_hier_bytes = 0;
}

extern "C" int ldb_hier_keep_result(int db_id, int layer_id, ldb_hier_result_t* r){ LDB_API_TRY
    if(db_id<=0 || layer_id<=0 || !r || r->cells.size()<=1 || r->roots.empty()) return 0;
    const size_t lim = (size_t)std::max(0.0, env_num("HIERBOOL_OUT_CACHE_MB", 2048.0)) << 20;
    if(lim == 0) return 0;
    uint64_t hboxes=0; size_t bytes=0;
    for(auto& c: r->cells){ hboxes += c.box.size(); bytes += c.box.size()*sizeof(hb::Box) + c.inst.size()*sizeof(hb::TopoInst) + c.name.size() + sizeof(c); }
    if(hboxes==0 || (r->n > 0 && hboxes*2 >= (uint64_t)r->n) || bytes > lim) return 0;
    KeptHierOut kh;
    kh.cells = std::move(r->cells);
    kh.roots = std::move(r->roots);
    kh.flat_n = r->n;
    kh.area = r->area; kh.merged_n = r->merged_n;
    kh.bytes = bytes;
    std::lock_guard<std::mutex> lk(g_kept_hier_mu);
    auto key = std::make_pair(db_id, layer_id);
    auto it = g_kept_hier.find(key);
    if(it != g_kept_hier.end()){ g_kept_hier_bytes -= it->second.bytes; g_kept_hier.erase(it); }
    while(g_kept_hier_bytes + bytes > lim && !g_kept_hier.empty()){
        g_kept_hier_bytes -= g_kept_hier.begin()->second.bytes;
        g_kept_hier.erase(g_kept_hier.begin());
    }
    g_kept_hier_bytes += bytes;
    g_kept_hier.emplace(key, std::move(kh));
    return 1;
 LDB_API_CATCH(0) }

extern "C" void ldb_hier_drop_result(int db_id, int layer_id){ LDB_API_TRY
    std::lock_guard<std::mutex> lk(g_kept_hier_mu);
    if(db_id<=0){ g_kept_hier.clear(); g_kept_hier_bytes=0; return; }
    if(layer_id<=0){
        for(auto it=g_kept_hier.begin(); it!=g_kept_hier.end(); ){
            if(it->first.first == db_id){ g_kept_hier_bytes -= it->second.bytes; it = g_kept_hier.erase(it); }
            else ++it;
        }
        return;
    }
    auto it = g_kept_hier.find({db_id, layer_id});
    if(it != g_kept_hier.end()){ g_kept_hier_bytes -= it->second.bytes; g_kept_hier.erase(it); }
 LDB_API_CATCH_VOID }

extern "C" int ldb_hier_has_result(int db_id, int layer_id){ LDB_API_TRY
    std::lock_guard<std::mutex> lk(g_kept_hier_mu);
    return g_kept_hier.count({db_id, layer_id}) ? 1 : 0;
 LDB_API_CATCH(0) }

// 1: nothing hierarchical to write, the caller writes the flat layer
extern "C" int ldb_hier_write_oasis(int db_id, int layer_id, const char* path, int64_t layer_no, int64_t datatype,
                                    int64_t grid_per_micron, const char* lname, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    if(!path || !*path){ if(errbuf) snprintf(errbuf,errbuf_sz,"empty path"); return -1; }
    KeptHierOut kh;
    {
        std::lock_guard<std::mutex> lk(g_kept_hier_mu);
        auto it = g_kept_hier.find({db_id, layer_id});
        if(it == g_kept_hier.end()){ if(errbuf) snprintf(errbuf,errbuf_sz,"no hierarchical result kept"); return 1; }
        kh = it->second;
    }
    if(!make_disjoint(kh)){ if(errbuf) snprintf(errbuf,errbuf_sz,"placements of the result overlap"); return 1; }
    const size_t nc = kh.cells.size();
    std::vector<char> done(nc, 0), nonempty(nc, 0), emitted(nc, 0);
    std::function<bool(int)> ne = [&](int c) -> bool {
        if(c < 0 || (size_t)c >= nc) return false;
        if(done[(size_t)c]) return nonempty[(size_t)c];
        done[(size_t)c] = 1;
        bool r = !kh.cells[(size_t)c].box.empty();
        for(auto& in : kh.cells[(size_t)c].inst) r = ne(in.cell) || r;
        return nonempty[(size_t)c] = r;
    };
    // Ensure unique valid cell names
    std::vector<std::string> cname(nc);
    std::set<std::string> used_names;
    for(size_t i=0;i<nc;++i){
        std::string nm = !kh.cells[i].name.empty() ? kh.cells[i].name : ("C" + std::to_string(i));
        for(char& ch : nm) if((unsigned char)ch < 0x21 || (unsigned char)ch > 0x7e) ch = '_';
        if(used_names.count(nm)){
            size_t sfx = 1;
            while(used_names.count(nm + "$" + std::to_string(sfx))) ++sfx;
            nm += "$" + std::to_string(sfx);
        }
        used_names.insert(nm);
        cname[i] = std::move(nm);
    }
    oasis_writer::Options wo;
    wo.unit = grid_per_micron > 0 ? (double)grid_per_micron : 1000.0;
    wo.strict = true;
    wo.cblock_bytes = 4u << 20;
    wo.deflate_level = 6;
    wo.threads = default_threads();
    wo.validation = 1;
    oasis_writer::Writer w;
    if(!w.open(path, wo)){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",w.error().c_str()); return -1; }
    if(lname && *lname){
        std::string ln = lname;
        for(char& ch : ln) if((unsigned char)ch < 0x21 || (unsigned char)ch > 0x7e) ch = '_';
        if(!ln.empty()) w.layer_name(ln, (uint64_t)layer_no, (uint64_t)datatype);
    }
    uint64_t n_cells=0, n_boxes=0, n_inst=0;
    std::function<void(int)> emit = [&](int c){
        if(emitted[(size_t)c]) return;
        emitted[(size_t)c] = 1;
        for(auto& in : kh.cells[(size_t)c].inst) if(ne(in.cell)) emit(in.cell);
        auto& C = kh.cells[(size_t)c];
        w.begin_cell(cname[(size_t)c]);
        for(auto& in : C.inst){
            if(!ne(in.cell)) continue;
            LdbTransform tr; xf_to_ldb(in.t, tr);
            oasis_writer::Transform t;
            t.x = tr.ox; t.y = tr.oy; t.mag = tr.mag; t.angle = tr.angle_deg; t.mirror = tr.mirror_x != 0;
            if(in.cols * in.rows > 1){
                oasis_writer::Repetition rep = oasis_writer::Repetition::lattice(in.cols, in.ux, in.uy, in.rows, in.vx, in.vy);
                w.placement(cname[(size_t)in.cell], t, &rep);
            } else {
                w.placement(cname[(size_t)in.cell], t);
            }
            ++n_inst;
        }
        if(!C.box.empty()){
            std::vector<hb::Box>& bx = C.box;
            std::sort(bx.begin(), bx.end(), [](const hb::Box& a, const hb::Box& b){
                const int64_t aw=a.x2-a.x1, bw=b.x2-b.x1, ah=a.y2-a.y1, bh=b.y2-b.y1;
                if(aw!=bw) return aw<bw;
                if(ah!=bh) return ah<bh;
                if(a.y1!=b.y1) return a.y1<b.y1;
                return a.x1<b.x1;
            });
            oasis_writer::RectArrays ra(w, (uint64_t)layer_no, (uint64_t)datatype);
            for(auto& b : bx) if(b.x2 > b.x1 && b.y2 > b.y1){ ra.add(b.x1, b.y1, b.x2 - b.x1, b.y2 - b.y1); ++n_boxes; }
            ra.finish();
        }
        w.end_cell();
        ++n_cells;
    };
    for(int r : kh.roots) if(ne(r)) emit(r);
    if(n_cells == 0){
        std::string tn = (!kh.roots.empty() && (size_t)kh.roots.back() < nc) ? cname[(size_t)kh.roots.back()] : "TOP";
        w.begin_cell(tn); w.end_cell(); ++n_cells;
    }
    if(!w.close()){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",w.error().c_str()); return -1; }
    fprintf(stdout, "INFO: OASIS hierarchical layer %s -> %lld/%lld : %llu cells, %llu boxes (vs %lld flat), %llu placements\n",
            lname ? lname : "", (long long)layer_no, (long long)datatype,
            (unsigned long long)n_cells, (unsigned long long)n_boxes, (long long)kh.flat_n, (unsigned long long)n_inst);
    return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }
// ---- the same on boxes the caller has (results of earlier operations, layers of other files) ----
extern "C" int ldb_flat_op_wanted(const char* op_s,int64_t n){
    const int bc=op_code(op_s), tc=hb::topo_code(op_s);
    const bool ok= !strcmp(op_s,"SIZE") || hb::dim_code(op_s)>=0 || (tc>=0 ? hb::flat::supported_topo(tc) : bc>=0 && bc<=3 && hb::flat::supported_bool(bc));
    return ok && flat_kernel_size((double)n);
}
// 1: this file is open for the hierarchical operations, so its layers need not be passed as boxes
extern "C" int ldb_hier_file_kept(const char* in){ prefetch_wait(); std::lock_guard<std::mutex> lk(g_hfc.mu); return in && g_hfc.fh && g_hfc.path==in; }
// a: na boxes of four int32, or null for layer la:da of the file.  A unary operation ignores B.
extern "C" int ldb_flat_op_mem_ex(const char* in,const char* op_s,int la,int da,const int32_t* a,int64_t na,int keep_a,int lb,int db,const int32_t* b,int64_t nb,int keep_b,
                                  int64_t lo,int64_t hi,int keep_lhs,int want_digest,int64_t* digest4,ldb_hier_result_t** res){ LDB_API_TRY
    if(!res || !op_s) return -2;
    *res=nullptr;
    if(digest4){ digest4[0]=0; digest4[1]=0; digest4[2]=0; digest4[3]=0; }
    std::unique_ptr<ldb_hier_result> R(new ldb_hier_result); const BoxList A{a,na,keep_a!=0}, B{b,nb,keep_b!=0};
    if(flat_kernel_op(in,op_s,la,da,lb,db,lo,hi,*R,a?&A:nullptr,b?&B:nullptr)) return 6;
    if(!keep_lhs){
        if(digest4){
            if(want_digest){ hb::detail::BoxDigest dg; compute_hier_result_digest(*R, dg); digest4[0]=dg.n; digest4[1]=dg.area; digest4[2]=(int64_t)dg.hsum; digest4[3]=(int64_t)dg.hxor; }
            else digest4[0]=R->n;
        }
        R.reset();
        return 0;
    }
    *res=R.release(); return 0;
 LDB_API_CATCH(-1) }
extern "C" int ldb_flat_op_mem(const char* in,const char* op_s,int la,int da,const int32_t* a,int64_t na,int keep_a,int lb,int db,const int32_t* b,int64_t nb,int keep_b,
                               int64_t lo,int64_t hi,ldb_hier_result_t** res){
    return ldb_flat_op_mem_ex(in,op_s,la,da,a,na,keep_a,lb,db,b,nb,keep_b,lo,hi,1,0,nullptr,res);
}
// Nothing will use this layer of the file again: its merged form can go.
extern "C" void ldb_flat_forget(int l,int d){
    bool dropped=false;
    { std::lock_guard<std::mutex> lk(g_dag_mu);
      for(size_t i=0;i<g_flats.size();++i) if(g_flats[i].l==l && g_flats[i].d==d){ g_flats.erase(g_flats.begin()+(long)i); dropped=true; break; } }
    if(dropped) hb::detail::trim_heap();
}
extern "C" void ldb_trim_heap(void){ hb::detail::trim_heap(); }
extern "C" int ldb_boxes_disjoint(const int32_t* a, int64_t na){ LDB_API_TRY
    if(na <= 1) return 1;
    if(!a || na >= (int64_t)UINT32_MAX) return 0;
    return hb::flat::boxes_disjoint((const hb::flat::B32*)a, (size_t)na) ? 1 : 0;
 LDB_API_CATCH(0) }
// The box-level selectors (box_select.hpp); op is a K_TOPO_* code.
extern "C" int ldb_box_select(const int32_t* a,int64_t na,const int32_t* b,int64_t nb,int op,ldb_hier_result_t** res){ LDB_API_TRY
    if(!res) return -2;
    *res=nullptr; std::unique_ptr<ldb_hier_result> R(new ldb_hier_result);
    if(!hb::flat::box_select((const hb::flat::B32*)a,(size_t)na,(const hb::flat::B32*)b,(size_t)nb,op,R->flat)) return 6;
    R->is_flat=true; R->n=(int64_t)R->flat.size(); *res=R.release(); return 0;
 LDB_API_CATCH(-1) }
// Vectorized multi-selector batch on the same (A, B) pair.
extern "C" int ldb_box_select_batch(const int32_t* a, int64_t na, const int32_t* b, int64_t nb,
                                    int n_ops, const int* ops, const int* keep_flags, int want_digest,
                                    ldb_hier_result_t** res_out, int64_t* counts_out,
                                    int64_t* areas_out, int64_t* hsums_out, int64_t* hxors_out){ LDB_API_TRY
    if(n_ops <= 0 || !ops || !keep_flags || !res_out || na < 0 || nb < 0) return -2;
    for(int k=0;k<n_ops;++k) res_out[k]=nullptr;
    std::vector<hb::flat::Result> outs;
    if(!hb::flat::box_select_batch((const hb::flat::B32*)a, (size_t)na, (const hb::flat::B32*)b, (size_t)nb,
                                   (size_t)n_ops, ops, keep_flags, want_digest,
                                   outs, counts_out, areas_out, hsums_out, hxors_out)) return 6;
    for(int k=0;k<n_ops;++k){
        if(keep_flags[k]){
            std::unique_ptr<ldb_hier_result> R(new ldb_hier_result);
            R->is_flat = true;
            R->disjoint = true;
            R->n = outs[(size_t)k].size();
            R->flat = std::move(outs[(size_t)k]);
            res_out[k] = R.release();
        }
    }
    return 0;
 LDB_API_CATCH(-1) }
extern "C" int ldb_hier_result_is_flat(const ldb_hier_result_t* r){ return r && r->is_flat ? 1 : 0; }
extern "C" int ldb_hier_result_disjoint(const ldb_hier_result_t* r){ return r && (r->disjoint) ? 1 : 0; }
extern "C" int64_t ldb_hier_result_count(const ldb_hier_result_t* r){ return r? r->n : 0; }
// Stream next chunk of up to max_boxes boxes from a flat result (releasing slabs as consumed).
// Returns number of boxes copied (< 0 on error).
extern "C" int64_t ldb_hier_result_next_chunk(ldb_hier_result_t* r, int32_t* xyxy, int64_t max_boxes){ LDB_API_TRY
    if(!r || !r->is_flat || max_boxes <= 0 || !xyxy) return -1;
    return (int64_t)r->flat.copy_next((hb::flat::B32*)xyxy, (size_t)max_boxes);
 LDB_API_CATCH(-1) }
// x1,y1,x2,y2 of every flat box, in parallel; cap in boxes
extern "C" int ldb_hier_result_fill(ldb_hier_result_t* r, int32_t* xyxy, int64_t cap){ LDB_API_TRY
    if(!r || cap<r->n || (r->n && !xyxy)) return -1;
    if(r->is_flat){ if(r->flat.size()!=r->n) return -1; r->flat.copy_to((hb::flat::B32*)xyxy); return 0; }      // uses the boxes up
    hb::detail::FlatWalk<ldb_hier_result> w(*r,r->cells.size());
    int64_t n=0; for(int c:r->roots) n+=w.count(c);
    if(n!=r->n) return -1;
    w.run(r->roots,[&](int64_t i,const hb::Box& b){ int32_t* o=xyxy+4*i; o[0]=(int32_t)b.x1; o[1]=(int32_t)b.y1; o[2]=(int32_t)b.x2; o[3]=(int32_t)b.y2; });
    return 0;
 LDB_API_CATCH(-1) }
extern "C" void ldb_hier_result_free(ldb_hier_result_t* r){ delete r; }

// Multi-threaded CMP pattern-density evaluation (exact match to DensityLayerRef in controlparser.f90):
//   - If in_path != "" and boxes == nullptr, loads/reuses canonical merged layer (la, da) via flat_layer(fh, la, da).
//   - Otherwise uses boxes[0..nboxes) (healing via merge_layer if !is_healed).
//   - out_ints[0..8]: tot_area, nwin, nbad, lox, loy, hix, hiy, ex0, ey0 (and out_ints[9..10] = ex1, ey1)
//   - out_dbls[0..1]: dlo, dhi
extern "C" int ldb_density_mem(const char* in_path, int la, int da,
                               const int32_t* boxes, int64_t nboxes, int is_healed, int keep_merged,
                               int has_ext, const int64_t* ext4,
                               int64_t step_dbu, int64_t win_dbu, double dmin, double dmax,
                               double dbu_um, const char* csv_path,
                               int64_t* out_ints, double* out_dbls){ LDB_API_TRY
    if(step_dbu <= 0 || win_dbu <= 0 || (win_dbu % step_dbu) != 0 || !out_ints || !out_dbls) return -2;
    std::shared_ptr<hb::flat::FlatMerged> M;
    const hb::flat::B32* ptr = nullptr;
    size_t nb = 0;
    if(in_path && *in_path && !boxes){
        ldb_open_opts_t oo{0,0}; oo.flags = hier_open_flags(in_path); char eb[256];
        ldb_file_t* fh = hier_file_open(in_path, &oo, eb, sizeof eb);
        if(!fh) return -1;
        struct Close { ldb_file_t* f; ~Close(){ if(f) hier_file_close(f); } } close_{fh};
        if(((LdbFile*)fh)->approx_layers.count({la, da})) return 3;
        M = flat_layer(fh, la, da);
        if(!M) return 3;
        ptr = M->box().data();
        nb = M->box().size();
    } else if(boxes && nboxes > 0){
        if(is_healed){
            ptr = (const hb::flat::B32*)boxes;
            nb = (size_t)nboxes;
        } else {
            M = flat_boxes((const hb::flat::B32*)boxes, nboxes, keep_merged != 0);
            if(!M) return -1;
            ptr = M->box().data();
            nb = M->box().size();
        }
    }
    int64_t ex0 = 0, ey0 = 0, ex1 = 0, ey1 = 0;
    if(has_ext && ext4){
        ex0 = ext4[0]; ey0 = ext4[1]; ex1 = ext4[2]; ey1 = ext4[3];
    } else {
        if(nb == 0) return 4;   // empty layer and no extent=
        if(M && nb > 0){
            ex0 = M->hull.x1; ey0 = M->hull.y1; ex1 = M->hull.x2; ey1 = M->hull.y2;
        } else {
            ex0 = INT64_MAX; ey0 = INT64_MAX; ex1 = INT64_MIN; ey1 = INT64_MIN;
            for(size_t i=0;i<nb;++i){
                ex0 = std::min<int64_t>(ex0, ptr[i].x1); ey0 = std::min<int64_t>(ey0, ptr[i].y1);
                ex1 = std::max<int64_t>(ex1, ptr[i].x2); ey1 = std::max<int64_t>(ey1, ptr[i].y2);
            }
        }
    }
    if(ex1 <= ex0 || ey1 <= ey0) return 5;
    const int64_t nx = (ex1 - ex0 + step_dbu - 1) / step_dbu;
    const int64_t ny = (ey1 - ey0 + step_dbu - 1) / step_dbu;
    if(nx <= 0 || ny <= 0 || nx * ny > 100000000LL) return 6;
    const size_t ncell = (size_t)(nx * ny);
    std::vector<int64_t> cellA(ncell, 0);
    int64_t tot = 0;

    auto accum_range = [&](size_t i0, size_t i1, int64_t* grid, int64_t& ltot){
        for(size_t i=i0;i<i1;++i){
            const int64_t bx0 = std::max<int64_t>(ptr[i].x1, ex0), by0 = std::max<int64_t>(ptr[i].y1, ey0);
            const int64_t bx1 = std::min<int64_t>(ptr[i].x2, ex1), by1 = std::min<int64_t>(ptr[i].y2, ey1);
            if(bx1 <= bx0 || by1 <= by0) continue;
            ltot += (bx1 - bx0) * (by1 - by0);
            const int64_t cx0 = (bx0 - ex0) / step_dbu, cx1 = (bx1 - 1 - ex0) / step_dbu;
            const int64_t cy0 = (by0 - ey0) / step_dbu, cy1 = (by1 - 1 - ey0) / step_dbu;
            for(int64_t iy = cy0; iy <= cy1; ++iy){
                const int64_t oy0 = std::max<int64_t>(by0, ey0 + iy * step_dbu);
                const int64_t oy1 = std::min<int64_t>(by1, ey0 + (iy + 1) * step_dbu);
                const int64_t dy = oy1 - oy0;
                for(int64_t ix = cx0; ix <= cx1; ++ix){
                    const int64_t ox0 = std::max<int64_t>(bx0, ex0 + ix * step_dbu);
                    const int64_t ox1 = std::min<int64_t>(bx1, ex0 + (ix + 1) * step_dbu);
                    grid[(size_t)(iy * nx + ix)] += (ox1 - ox0) * dy;
                }
            }
        }
    };

    if(nb >= 32768 && ncell <= 262144){
        const size_t nsl = (size_t)std::max(1, std::min<int>(hb::detail::engine_threads() * 2, 64));
        const size_t chunk = (nb + nsl - 1) / nsl;
        const size_t nb_eff = (nb + chunk - 1) / chunk;
        std::vector<std::vector<int64_t>> tg(nb_eff, std::vector<int64_t>(ncell, 0));
        std::vector<int64_t> tt(nb_eff, 0);
        hb::detail::par_for(nb_eff, true, 1, [&](size_t b){
            accum_range(b * chunk, std::min(nb, (b + 1) * chunk), tg[b].data(), tt[b]);
        });
        for(size_t b=0;b<nb_eff;++b){
            tot += tt[b];
            for(size_t c=0;c<ncell;++c) cellA[c] += tg[b][c];
        }
    } else if(nb >= 65536){
        // Large grid (> 262k cells): atomic accumulation
        std::atomic<int64_t> atot(0);
        const size_t G = 65536, nb_eff = (nb + G - 1) / G;
        hb::detail::par_for(nb_eff, true, 1, [&](size_t b){
            const size_t i0 = b * G, i1 = std::min(nb, i0 + G);
            int64_t lt = 0;
            for(size_t i=i0;i<i1;++i){
                const int64_t bx0 = std::max<int64_t>(ptr[i].x1, ex0), by0 = std::max<int64_t>(ptr[i].y1, ey0);
                const int64_t bx1 = std::min<int64_t>(ptr[i].x2, ex1), by1 = std::min<int64_t>(ptr[i].y2, ey1);
                if(bx1 <= bx0 || by1 <= by0) continue;
                lt += (bx1 - bx0) * (by1 - by0);
                const int64_t cx0 = (bx0 - ex0) / step_dbu, cx1 = (bx1 - 1 - ex0) / step_dbu;
                const int64_t cy0 = (by0 - ey0) / step_dbu, cy1 = (by1 - 1 - ey0) / step_dbu;
                for(int64_t iy = cy0; iy <= cy1; ++iy){
                    const int64_t dy = std::min<int64_t>(by1, ey0 + (iy + 1) * step_dbu) - std::max<int64_t>(by0, ey0 + iy * step_dbu);
                    for(int64_t ix = cx0; ix <= cx1; ++ix){
                        const int64_t dx = std::min<int64_t>(bx1, ex0 + (ix + 1) * step_dbu) - std::max<int64_t>(bx0, ex0 + ix * step_dbu);
                        reinterpret_cast<std::atomic<int64_t>&>(cellA[(size_t)(iy * nx + ix)]).fetch_add(dx * dy, std::memory_order_relaxed);
                    }
                }
            }
            atot.fetch_add(lt, std::memory_order_relaxed);
        });
        tot = atot.load();
    } else if(nb > 0){
        accum_range(0, nb, cellA.data(), tot);
    }

    std::vector<int64_t> pre((size_t)((nx + 1) * (ny + 1)), 0);
    auto P = [&](int64_t i, int64_t j) -> int64_t& { return pre[(size_t)(j * (nx + 1) + i)]; };
    for(int64_t iy = 0; iy < ny; ++iy)
        for(int64_t ix = 0; ix < nx; ++ix)
            P(ix + 1, iy + 1) = cellA[(size_t)(iy * nx + ix)] + P(ix, iy + 1) + P(ix + 1, iy) - P(ix, iy);
    std::vector<int64_t>().swap(cellA);

    const int64_t m = win_dbu / step_dbu;
    const int64_t mx = std::min(m, nx), my = std::min(m, ny);
    FILE* csv = (csv_path && *csv_path) ? fopen(csv_path, "w") : nullptr;
    if(csv_path && *csv_path && !csv) return 7;
    if(csv) fprintf(csv, "x0_um,y0_um,x1_um,y1_um,density\n");

    int64_t nbad = 0, nwin = 0, lox = 0, loy = 0, hix = 0, hiy = 0;
    double dlo = 1e300, dhi = -1.0;
    for(int64_t j = 0; j <= ny - my; ++j){
        for(int64_t i = 0; i <= nx - mx; ++i){
            const int64_t wx1 = std::min(ex0 + (i + mx) * step_dbu, ex1);
            const int64_t wy1 = std::min(ey0 + (j + my) * step_dbu, ey1);
            const int64_t wa = (wx1 - (ex0 + i * step_dbu)) * (wy1 - (ey0 + j * step_dbu));
            if(wa <= 0) continue;
            const double d = (double)(P(i + mx, j + my) - P(i, j + my) - P(i + mx, j) + P(i, j)) / (double)wa;
            ++nwin;
            if(d < dmin || d > dmax) ++nbad;
            if(d < dlo){ dlo = d; lox = ex0 + i * step_dbu; loy = ey0 + j * step_dbu; }
            if(d > dhi){ dhi = d; hix = ex0 + i * step_dbu; hiy = ey0 + j * step_dbu; }
            if(csv) fprintf(csv, "%.4f,%.4f,%.4f,%.4f,%.6f\n",
                            (double)(ex0 + i * step_dbu) * dbu_um, (double)(ey0 + j * step_dbu) * dbu_um,
                            (double)wx1 * dbu_um, (double)wy1 * dbu_um, d);
        }
    }
    if(csv) fclose(csv);
    out_ints[0] = tot; out_ints[1] = nwin; out_ints[2] = nbad;
    out_ints[3] = lox; out_ints[4] = loy;  out_ints[5] = hix; out_ints[6] = hiy;
    out_ints[7] = ex0; out_ints[8] = ey0;  out_ints[9] = ex1; out_ints[10] = ey1;
    out_dbls[0] = dlo; out_dbls[1] = dhi;
    return 0;
 LDB_API_CATCH(-1) }

// Flat polygon / edge predicate with range [lo, hi) (MAGPARSER POLY_AREA ...)
extern "C" int ldb_poly_pred_flat(const char* op_s, const int64_t* a, int64_t na, int64_t lo, int64_t hi,
                                  ldb_box_cb cb, void* ud, int64_t* npoly){ LDB_API_TRY
    const int op=hb::topo_code(op_s); if(op<0||!hb::topo_is_pred(op)||!cb) return -2;
    std::vector<hb::Box> A((size_t)std::max<int64_t>(na,0));
    for(int64_t i=0;i<na;++i) A[i]=hb::Box{a[4*i],a[4*i+1],a[4*i+2],a[4*i+3]};
    hb::TopoParam P; P.lo=lo; P.hi=hi;
    hb::TopoOut o=hb::topo_flat_par(std::move(A),{},op,P);
    std::vector<hb::Box> bx = hb::topo_is_edge(op) ? hb::edges_to_boxes(o.edges) : o.region;
    for(auto& x:bx) cb(ud,"",0,0,2,x.x1,x.y1,x.x2,x.y2);
    if(npoly) *npoly=(int64_t)o.npoly;
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_is_topo_op(const char* op){ return hb::topo_code(op)>=0 ? 1 : 0; }

// Flat exact selector on two box lists (MAGPARSER POLY_* operators).  a/b: 4*n int64 (x1,y1,x2,y2).
// Output boxes go to cb (polygon ops: selected polygons; edge ops: interior-side edge strips).
extern "C" int ldb_poly_topo_flat(const char* op_s, const int64_t* a, int64_t na, const int64_t* b, int64_t nb,
                                  ldb_box_cb cb, void* ud, int64_t* npoly){ LDB_API_TRY
    const int op=hb::topo_code(op_s); if(op<0||!cb) return -2;
    std::vector<hb::Box> A((size_t)std::max<int64_t>(na,0)), B((size_t)std::max<int64_t>(nb,0));
    for(int64_t i=0;i<na;++i) A[i]=hb::Box{a[4*i],a[4*i+1],a[4*i+2],a[4*i+3]};
    for(int64_t i=0;i<nb;++i) B[i]=hb::Box{b[4*i],b[4*i+1],b[4*i+2],b[4*i+3]};
    hb::TopoOut o=hb::topo_flat_par(std::move(A),std::move(B),op,hb::TopoParam());
    std::vector<hb::Box> bx = hb::topo_is_edge(op) ? hb::edges_to_boxes(o.edges) : o.region;
    for(auto& x:bx) cb(ud,"",-1,-1,2,x.x1,x.y1,x.x2,x.y2);
    if(npoly) *npoly=(int64_t)o.npoly;
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_hierop_file(const char* in, const char* outp, const char* op_s,
                                 int la,int da,int lb,int db,int outl,int outd, int64_t dist,
                                 char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    // topological selectors: exact polygon / edge semantics (the legacy engine below was box-level,
    // i.e. dependent on how each cell cut its geometry into boxes)
    if(hb::topo_code(op_s)>=0) return ldb_hiertopo_ex(in,outp,op_s,la,da,lb,db,outl,outd,nullptr,errbuf,errbuf_sz);
    if(hb::dim_code(op_s)>=0) return ldb_hierdim_ex(in,outp,op_s,la,da,lb,db,outl,outd,&dist,1,nullptr,errbuf,errbuf_sz);
    int op=op_code(op_s); if(op<0){ if(errbuf) snprintf(errbuf,errbuf_sz,"bad op"); return -2; }
    if(op<=3 && !getenv("HIERBOOL_LEGACY")) return ldb_hierbool_ex(in,outp,op_s,la,da,lb,db,outl,outd,nullptr,errbuf,errbuf_sz);
    ldb_open_opts_t oopts{0}; const char* lm=std::getenv("HIERBOOL_LOW_MEM"); bool lowmem = lm && (*lm=='1'||*lm=='t'||*lm=='T');
    if(lowmem) oopts.flags = LDB_OPEN_LOW_MEMORY | LDB_OPEN_GEOMETRY_ONLY;
    ldb_file_t* fh=ldb_open_opts(in,&oopts,errbuf,errbuf_sz); if(!fh) return -1;
    if(lowmem) ldb_apply_low_memory(fh,1);
    auto* f=(LdbFile*)fh;
    Engine E; E.f=f; E.la=la; E.da=da; E.lb=lb; E.db=db; E.op=op; E.outl=outl; E.outd=outd; E.dist=dist; E.build();
    fprintf(stderr,"[hierbool] build done cells=%zu\n", f->cells.size());
    if(f->approx_layers.count({la,da}) || f->approx_layers.count({lb,db})) E.hasPoly.insert("(approximated shapes)");
    if(!E.hasPoly.empty()){
        if(errbuf) snprintf(errbuf,errbuf_sz,"non-rectilinear/all-angle polygon/path geometry present on target layers in %zu cells; refusing to approximate (accuracy guard)", E.hasPoly.size());
        ldb_close(fh); return 3;
    }
    std::string top = f->cells.empty()?"TOP":f->cells.back().name;
    {   // the top is an unreferenced cell (OASIS writers often emit it first, not last)
        std::set<std::string> refd; for(auto& c: f->cells) for(auto& in: c.instances) refd.insert(in.ref_name);
        for(auto it=f->cells.rbegin(); it!=f->cells.rend(); ++it) if(!refd.count(it->name)){ top=it->name; break; }
    }
    LdbFile out; out.format=2; out.dbu_per_micron = f->dbu_per_micron>0?f->dbu_per_micron:1000.0;
    std::map<std::string,std::string> nameMap; std::map<std::string,bool> compMemo;
    uint64_t cellsOut=0,cellsFlat=0;
    fprintf(stderr,"[hierbool] emit start top=%s\n", top.c_str());
    std::string outTop = E.emit_cell(top, out, nameMap, compMemo, cellsOut, cellsFlat);
    fprintf(stderr,"[hierbool] emit done cellsOut=%llu cellsFlat=%llu overflow=%d\n", (unsigned long long)cellsOut,(unsigned long long)cellsFlat,(int)E.flattenOverflow);
    fprintf(stderr,"[hierbool] write %s\n", outp);
    if(!out.cells.empty() && out.cells.back().name != outTop){
        for(size_t i=0;i<out.cells.size();++i) if(out.cells[i].name==outTop){ auto tmp=out.cells[i]; out.cells.erase(out.cells.begin()+i); out.cells.push_back(tmp); break; }
        out.cell_index.clear(); for(size_t i=0;i<out.cells.size();++i) out.cell_index[out.cells[i].name]=i;
    }
    ldb_oasis_write_opts_t wo; ldb_oasis_write_opts_default(&wo);
    int rc = ldb_write_oasis_opts((ldb_file_t*)&out, outp, &wo, errbuf, errbuf_sz);
    if(rc!=0){ ldb_close(fh); return -1; }
    // XOR verification: skip full flatten when hierarchical emission was fully composed
    // (I0 keep-ref / disjoint-union construction is exact by bbox-disjointness proof).
    // When fallback flattening was used (cellsFlat>0), verify by flattening both sides.
    if(E.flattenOverflow){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool flatten overflow (design too large for fallback flatten); hierarchical compose required"); ldb_close(fh); return 5; }
    if(cellsFlat>0){
        std::set<std::string> v1,v2; auto A=E.flatten(top,true,v1); auto B=E.flatten(top,false,v2);
        if(E.flattenOverflow){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool flatten overflow during XOR check"); ldb_close(fh); return 5; }
        auto Rflat=boolop(A,B,op,E.dist);
        std::set<std::string> v3; Engine Eo; Eo.f=&out; Eo.la=outl; Eo.da=outd; Eo.lb=outl; Eo.db=outd; Eo.op=1; Eo.outl=outl; Eo.outd=outd; Eo.dist=0; Eo.build();
        auto Rout = Eo.flatten(outTop,true,v3);
        if(Eo.flattenOverflow){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool flatten overflow during XOR check (out)"); ldb_close(fh); return 5; }
        auto xorv = boolop(Rflat,Rout,3,0);
        if(area_sum(xorv)!=0){ if(errbuf) snprintf(errbuf,errbuf_sz,"hierbool xor_vs_flat nonzero"); ldb_close(fh); return 4; }
    }
    ldb_close(fh); return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

extern "C" int ldb_hierbool_file(const char* in, const char* outp, const char* op_s,
                                 int la,int da,int lb,int db,int outl,int outd,
                                 char* errbuf, size_t errbuf_sz){
    return ldb_hierop_file(in,outp,op_s,la,da,lb,db,outl,outd,0,errbuf,errbuf_sz);
}
// ---------------------------------------------------------------------------------------------
// Polygons and nets of a layer stack, hierarchical (hier_connect.hpp)
// ---------------------------------------------------------------------------------------------
struct ldb_hiernet { hb::NetResult R; std::shared_ptr<hb::NetDag> g; int root = 0; };
namespace {
// The stack members of every cell from the file's parts.  Several top cells are flattened together
// by the loader, so they stand under one root here.
static std::string build_netdag(const LdbFile& f,const FileParts& P,const int* ls,const int* ds,int n, hb::NetDag& g){
    g.nl=n; g.cells.clear(); g.roots.clear();
    std::vector<int> kk((size_t)n);
    for(int k=0;k<n;++k){
        if(f.approx_layers.count({ls[k],ds[k]}))
            return "stack layer "+std::to_string(ls[k])+":"+std::to_string(ds[k])+" has any-angle or round shapes that the box view approximates (accuracy guard)";
        for(int j=0;j<k;++j) if(ls[j]==ls[k] && ds[j]==ds[k]) return "stack layer "+std::to_string(ls[k])+":"+std::to_string(ds[k])+" is listed twice";
        kk[(size_t)k]=P.boxes->find(ls[k],ds[k]);
    }
    if(!f.cells_consumed) for(auto& c:f.cells) for(auto& p:c.polys){     // as build_dag
        bool on=false; for(int k=0;k<n;++k) on = on || (p.layer==ls[k] && p.datatype==ds[k]);
        if(!on) continue;
        bool exact = p.pts.size()>=2;
        for(size_t k=0; exact && k<p.pts.size(); ++k){
            size_t k1=k+1;
            if(k1==p.pts.size()){ if(p.kind==1) break; k1=0; }
            exact = p.pts[k].x==p.pts[k1].x || p.pts[k].y==p.pts[k1].y;
        }
        if(p.kind==1 && p.pathtype==1) exact=false;
        if(!exact) return "any-angle polygon/path on a stack layer in cell '"+c.name+"' (accuracy guard)";
    }
    const size_t nc=P.pl.size(); g.cells.resize(nc);
    hb::detail::par_for(nc,true,1,[&](size_t i){
        hb::NetCell& h=g.cells[i]; h.name=P.name[i]; h.L.assign((size_t)n,{});
        for(auto& o:P.boxes->own[i]) for(int k=0;k<n;++k){
            if(o.k!=kk[(size_t)k]) continue;
            auto& v=h.L[(size_t)k]; v.reserve(o.e-o.b); const auto& b=*P.boxes->box[(size_t)o.k];
            for(uint64_t q=o.b;q<o.e;++q) v.push_back(hb::Box{b[q].x1,b[q].y1,b[q].x2,b[q].y2});
        }
    });
    std::vector<int> has(nc,-1);
    std::function<bool(int)> geo=[&](int c)->bool{ if(has[(size_t)c]>=0) return has[(size_t)c]; has[(size_t)c]=0; bool r=false; for(auto& v:g.cells[(size_t)c].L) r = r || !v.empty();
        int last=-1; for(auto& p:P.pl[(size_t)c]){ if(r) break; if(p.child!=last){ last=p.child; r=geo(last); } } has[(size_t)c]=r; return r; };
    for(size_t i=0;i<nc;++i) geo((int)i);
    for(int c:P.bad) if(has[(size_t)c]) return "non-orthogonal or non-integer-magnification placement of '"+P.name[(size_t)c]+"' carries stack geometry (accuracy guard)";
    hb::detail::par_for(nc,true,1,[&](size_t i){ auto& v=g.cells[i].pl; for(size_t k=0;k<P.pl[i].size();++k) if(has[(size_t)P.pl[i][k].child]) v.push_back(P.place(i,k)); });
    std::vector<int> tops; for(int r:P.roots) if(has[(size_t)r]) tops.push_back(r);
    if(tops.size()==1) g.roots=tops;
    else {
        hb::NetCell t; t.name="$TOPS"; t.L.assign((size_t)n,{});
        for(int r:tops){ hb::Place p; p.child=r; t.pl.push_back(p); }
        g.cells.push_back(std::move(t)); g.roots={ (int)nc };
    }
    return "";
}
}  // namespace

/* stats: nets, polygons, cells, elements, references, pair classes, pair uses, unions, then per
   member its flat polygons and its flat boxes (8 + 2 n numbers). */
extern "C" int ldb_hierconnect(const char* in, const int* layers, const int* datatypes, int n,
                               ldb_hiernet_t** res, int64_t* stats, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    if(!res || !in || !layers || !datatypes || n<1) return -2;
    *res=nullptr;
    ldb_open_opts_t oo{0}; oo.flags=hier_open_flags(in);
    ldb_file_t* fh=hier_file_open(in,&oo,errbuf,errbuf_sz); if(!fh) return -1;
    struct Close { ldb_file_t* f; ~Close(){ if(f) hier_file_close(f); } } close_{fh};
    const auto t0=std::chrono::steady_clock::now(); auto lap=[&]{ return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); };
    const auto P=file_parts((LdbFile*)fh);
    if(!P->ok){ if(errbuf) snprintf(errbuf,errbuf_sz,"undefined cells, a cell below itself or coordinates beyond 32 bits"); return 3; }
    std::unique_ptr<ldb_hiernet> H(new ldb_hiernet);
    H->g=std::make_shared<hb::NetDag>();
    const std::string e=build_netdag(*(LdbFile*)fh,*P,layers,datatypes,n,*H->g);
    if(!e.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",e.c_str()); return 3; }
    {   // arrays as halves (hier_connect.hpp); HIERNET_FOLD = least number of elements, 0 = off
        long long fm=8; if(const char* s=getenv("HIERNET_FOLD")) fm=atoll(s);
        if(fm>0) hb::net_fold_arrays(*H->g,(int64_t)fm);
    }
    const double t_dag=lap();
    hb::NetOpts o;
    if(const char* s=getenv("HIERNET_SHARE")) o.share_pairs = atoi(s)!=0;
    if(const char* s=getenv("HIERNET_SPLIT")) o.split_pairs = atoi(s);
    if(const char* s=getenv("HIERNET_VERBOSE")) o.verbose = atoi(s)>1;
    H->R=hb::hier_connect(H->g,o);
    if(!H->R.error.empty()){ if(errbuf) snprintf(errbuf,errbuf_sz,"hier connect: %s",H->R.error.c_str()); return 5; }
    const hb::NetStats& s=H->R.st;
    if(stats){
        stats[0]=(int64_t)s.nets; stats[1]=(int64_t)s.polygons; stats[2]=(int64_t)s.cells; stats[3]=(int64_t)s.elements;
        stats[4]=(int64_t)s.refs; stats[5]=(int64_t)s.pair_classes; stats[6]=(int64_t)s.pair_uses; stats[7]=(int64_t)s.unions;
        for(int k=0;k<n;++k){ stats[8+k]=(int64_t)s.layer_polygons[(size_t)k]; stats[8+n+k]=(int64_t)s.layer_boxes[(size_t)k]; }
    }
    if(getenv("HIERBOOL_KERNEL_VERBOSE") || getenv("HIERNET_VERBOSE"))
        fprintf(stderr,"[hierconnect] layers=%d cells=%llu elements=%llu nets=%llu polygons=%llu refs=%llu pair classes=%llu for %llu pairs, windows=%llu (%llu boxes), unions=%llu, t=%.3fs [dag %.3f contacts %.3f numbers %.3f]\n",
                n,(unsigned long long)s.cells,(unsigned long long)s.elements,(unsigned long long)s.nets,(unsigned long long)s.polygons,(unsigned long long)s.refs,
                (unsigned long long)s.pair_classes,(unsigned long long)s.pair_uses,(unsigned long long)s.gathers,(unsigned long long)s.gathered,(unsigned long long)s.unions,
                lap(),t_dag,s.t_contacts,s.t_number);
    *res=H.release();
    return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }
/* out[2i], out[2i+1]: polygon and net number of the shape of member k over the pixel
   (xy[2i], xy[2i+1]) .. +1; -1: no shape there */
extern "C" int ldb_hiernet_at(const ldb_hiernet_t* h, int k, const int64_t* xy, int64_t n, int64_t* out){ LDB_API_TRY
    if(!h || !xy || !out || n<0) return -2;
    hb::net_at_many(h->R,h->root,k,xy,n,out);
    return 0;
 LDB_API_CATCH(-1) }
extern "C" void ldb_hiernet_free(ldb_hiernet_t* h){ delete h; }
/* Check against the flat reference: the stack flattened (at most max_boxes boxes, else rc 2),
   flat union-find, and the polygon / net number of every flat box looked up through the hierarchy.
   0: counts and both partitions agree; 1: they differ (errbuf says where). */
extern "C" int ldb_hiernet_verify(const ldb_hiernet_t* h, int64_t max_boxes, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    if(errbuf && errbuf_sz) errbuf[0]='\0';
    if(!h || !h->R.plan) return -2;
    std::vector<std::vector<hb::Box>> L;
    if(!hb::net_flatten(*h->g,h->root,(size_t)std::max<int64_t>(0,max_boxes),L)){ if(errbuf) snprintf(errbuf,errbuf_sz,"more than %lld flat boxes",(long long)max_boxes); return 2; }
    const hb::FlatNets F=hb::flat_connect(std::move(L));
    const hb::NetStats& s=h->R.st;
    if(F.nets!=s.nets || F.polygons!=s.polygons || F.layer_polygons!=s.layer_polygons){
        if(errbuf) snprintf(errbuf,errbuf_sz,"counts: hierarchical nets=%llu polygons=%llu, flat nets=%llu polygons=%llu",
                            (unsigned long long)s.nets,(unsigned long long)s.polygons,(unsigned long long)F.nets,(unsigned long long)F.polygons);
        return 1; }
    uint64_t idsum=0xcbf29ce484222325ULL;
    for(int kind=0;kind<2;++kind){
        std::unordered_map<int64_t,uint32_t> hf; std::vector<int64_t> fh(kind? F.nets : F.polygons, -2);
        for(size_t k=0;k<F.L.size();++k){
            const auto& v=F.L[k]; std::vector<int64_t> xy(2*v.size()), out(2*v.size());
            for(size_t i=0;i<v.size();++i){ xy[2*i]=v[i].x1; xy[2*i+1]=v[i].y1; }
            hb::net_at_many(h->R,h->root,(int)k,xy.data(),(int64_t)v.size(),out.data());
            for(size_t i=0;i<v.size();++i){
                const int64_t a=out[2*i+kind]; const uint32_t b= kind? F.net[k][i] : F.poly[k][i];
                idsum=(idsum^(uint64_t)a)*0x100000001b3ULL;
                bool ok = a>=0;
                if(ok){ auto it=hf.emplace(a,b); ok = it.first->second==b; }
                if(ok){ if(fh[b]==-2) fh[b]=a; ok = fh[b]==a; }
                if(!ok){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s partition differs at member %zu box (%lld,%lld)-(%lld,%lld)",kind?"net":"polygon",k,
                                             (long long)v[i].x1,(long long)v[i].y1,(long long)v[i].x2,(long long)v[i].y2); return 1; }
            }
        }
    }
    if(errbuf) snprintf(errbuf,errbuf_sz,"ids %016llx",(unsigned long long)idsum);   // every number: the same for any thread count
    return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }
