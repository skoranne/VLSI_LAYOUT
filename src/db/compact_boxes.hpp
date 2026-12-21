#pragma once
#include <cstdint>
#include <vector>
#include <cstring>
#include <algorithm>
#include "layoutdb_internal.hpp"

// Compact/entropy-style encoding for box streams:
// - Delta-encode coordinates (sorted-ish by emission order, locality helps)
// - Variable-byte (LEB128-like unsigned, zigzag for signed) encoding
// - Repeated layout: store (base boxes + repetition params) conceptually; here we compress the materialized stream compactly.

namespace compact {

inline void enc_uvar(std::vector<uint8_t>& out, uint64_t v){
    while(v >= 0x80){ out.push_back((uint8_t)(v | 0x80)); v >>= 7; }
    out.push_back((uint8_t)v);
}
// zigzag with unsigned shifts (a left shift of a negative value is undefined behaviour)
inline uint64_t zigzag(int64_t v){ return ((uint64_t)v << 1) ^ (uint64_t)(v >> 63); }
// a - b and a + b with wraparound (hostile coordinates must not overflow a signed type); the
// round trip encode -> decode is exact either way
inline int64_t wsub(int64_t a, int64_t b){ return (int64_t)((uint64_t)a - (uint64_t)b); }
inline int64_t wadd(int64_t a, int64_t b){ return (int64_t)((uint64_t)a + (uint64_t)b); }
inline void enc_svar(std::vector<uint8_t>& out, int64_t v){
    uint64_t zz = zigzag(v);
    enc_uvar(out, zz);
}
inline uint64_t dec_uvar(const uint8_t*& p, const uint8_t* end){
    uint64_t v=0; int sh=0;
    while(p<end){ uint8_t b=*p++; v |= uint64_t(b&0x7f)<<sh; if(!(b&0x80)) return v; sh+=7; if(sh>63) break; }
    return v;
}
inline int64_t dec_svar(const uint8_t*& p, const uint8_t* end){
    uint64_t zz = dec_uvar(p,end);
    return (int64_t)((zz >> 1) ^ (0 - (zz & 1)));
}

// Writes into a byte buffer through a cursor (the buffer grows geometrically with room for a
// whole box, at most 7 varints of 10 bytes), then trims it to the encoding.
inline uint8_t* enc_uvar_raw(uint8_t* o, uint64_t v){
    while(v >= 0x80){ *o++ = (uint8_t)(v | 0x80); v >>= 7; }
    *o++ = (uint8_t)v;
    return o;
}
inline uint8_t* enc_svar_raw(uint8_t* o, int64_t v){
    return enc_uvar_raw(o, zigzag(v));
}
inline std::vector<uint8_t> encode_boxes(const std::vector<LdbBoxElem>& boxes){
    std::vector<uint8_t> out(16 + boxes.size() * 6);
    size_t pos = (size_t)(enc_uvar_raw(out.data(), (uint64_t)boxes.size()) - out.data());
    int64_t px1=0, py1=0, px2=0, py2=0;
    int pl=0, pd=0, pk=0;
    for(const auto& b : boxes){
        if(out.size() - pos < 80) out.resize(std::max(out.size() * 2, pos + 80));
        uint8_t* o = out.data() + pos;
        o = enc_svar_raw(o, (int64_t)b.layer - pl); pl = b.layer;
        o = enc_svar_raw(o, (int64_t)b.datatype - pd); pd = b.datatype;
        o = enc_svar_raw(o, (int64_t)b.kind - pk); pk = b.kind;
        o = enc_svar_raw(o, wsub(b.x1, px1)); px1 = b.x1;
        o = enc_svar_raw(o, wsub(b.y1, py1)); py1 = b.y1;
        o = enc_svar_raw(o, wsub(b.x2, px2)); px2 = b.x2;
        o = enc_svar_raw(o, wsub(b.y2, py2)); py2 = b.y2;
        pos = (size_t)(o - out.data());
    }
    out.resize(pos);
    out.shrink_to_fit();
    return out;
}

inline std::vector<LdbBoxElem> decode_boxes(const std::vector<uint8_t>& in){
    std::vector<LdbBoxElem> boxes;
    if(in.empty()) return boxes;
    const uint8_t* p = in.data();
    const uint8_t* end = p + in.size();
    while(p < end){
        uint64_t n = dec_uvar(p,end);
        size_t base = boxes.size();
        boxes.resize(base + (size_t)n);
        int64_t px1=0, py1=0, px2=0, py2=0;
        int pl=0, pd=0, pk=0;
        for(size_t i=0;i<(size_t)n && p<end;i++){
            pl = (int)((uint32_t)pl + (uint32_t)dec_svar(p,end));
            pd = (int)((uint32_t)pd + (uint32_t)dec_svar(p,end));
            pk = (int)((uint32_t)pk + (uint32_t)dec_svar(p,end));
            px1 = wadd(px1, dec_svar(p,end));
            py1 = wadd(py1, dec_svar(p,end));
            px2 = wadd(px2, dec_svar(p,end));
            py2 = wadd(py2, dec_svar(p,end));
            auto& b = boxes[base+i];
            b.layer=pl; b.datatype=pd; b.kind=pk;
            b.x1=px1; b.y1=py1; b.x2=px2; b.y2=py2;
        }
    }
    return boxes;
}

inline size_t encoded_size(const std::vector<uint8_t>& in){ return in.size(); }

} // namespace compact
