// File   : contour_codec.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: see contour_codec.hpp.
#include "contour_codec.hpp"
#include "contour_model.hpp"
#include <unordered_map>
#include <zlib.h>

namespace {
using namespace contour_model;

u64 shape_hash(const std::vector<V>& d) {
    u64 h = d.size();
    for (const V& v : d) { h = (h ^ (u64)v.x * 0x9E3779B97F4A7C15ull) * 0xBF58476D1CE4E5B9ull + (u64)v.y * 0x94D049BB133111EBull; h ^= h >> 29; }
    return h;
}

// Shapes seen, most recently used last. Only the kRecent last ones are referred to.
constexpr size_t kRecent = 16384;
template <class C> bool outlines(C& c, i64 np, i64 nv, i32* n, i32* xy) {
    auto M = std::make_unique<Model>();
    std::vector<std::vector<V>> shapes; std::unordered_map<u64, u32> at; std::vector<u32> recent;
    std::vector<V> d; i32 px = 0, py = 0, pn = 0; int rep = 0; i64 v = 0;
    for (i64 i = 0; i < np; ++i) {
        size_t pos = 0; bool known = false; u64 h = 0; i32* q = xy + 2 * v;
        if (C::enc) {
            if (n[i] == 0) d.clear(); else d.resize((size_t)n[i] - 1);
            for (size_t k = 0; k < d.size(); ++k) d[k] = { (i64)q[2 * k + 2] - q[2 * k], (i64)q[2 * k + 3] - q[2 * k + 1] };
            h = shape_hash(d); auto f = at.find(h);
            if (n[i] > 0 && f != at.end() && shapes[f->second] == d)
                for (; pos < std::min(kRecent, recent.size()); ++pos) if (recent[recent.size() - 1 - pos] == f->second) { known = true; break; }
        }
        rep = c.bit(M->repeat[rep], known);
        const std::vector<V>* e = &d;
        if (rep) {
            pos = M->shape.code(c, (u32)pos);
            if (pos >= recent.size()) return false;
            const size_t j = recent.size() - 1 - pos; const u32 id = recent[j];
            recent.erase(recent.begin() + (std::ptrdiff_t)j); recent.push_back(id);
            e = &shapes[id]; if (!C::enc) n[i] = (i32)e->size() + 1;
        } else {
            if (c.bit(M->same_n, C::enc && n[i] == pn)) { if (!C::enc) n[i] = pn; }
            else { const u32 k = M->count.code(c, (u32)n[i]); if (!C::enc) { if (k > (u32)INT32_MAX) return false; n[i] = (i32)k; } }
            if (n[i] > nv - v) return false;
            pn = n[i];
            if (n[i] == 0) continue;
            if (!C::enc) d.resize((size_t)n[i] - 1);
            M->edges(c, n[i], d.data());
            if (C::enc) at[h] = (u32)shapes.size();
            recent.push_back((u32)shapes.size()); shapes.push_back(d);
        }
        if (n[i] > nv - v) return false;
        const i64 x = (i64)M->px.code(c, C::enc ? q[0] - px : 0) + px, y = (i64)M->py.code(c, C::enc ? q[1] - py : 0) + py;
        px = (i32)x; py = (i32)y;
        if (!C::enc) {
            i64 a = x, b = y; q[0] = px; q[1] = py;
            for (size_t k = 0; k < e->size(); ++k) { a += (*e)[k].x; b += (*e)[k].y; q[2 * k + 2] = (i32)a; q[2 * k + 3] = (i32)b; }
        }
        v += n[i];
    }
    return v == nv;
}
}  // namespace

namespace contour_codec {
void encode(int64_t np, const int32_t* n, const int32_t* xy, std::vector<uint8_t>& out) {
    out.assign(4, 0); i64 nv = 0;
    for (i64 i = 0; i < np; ++i) nv += n[i];
    Enc c(out);
    outlines(c, np, nv, const_cast<i32*>(n), const_cast<i32*>(xy));     // only read
    c.done();
    const u32 crc = (u32)crc32_z(0, out.data() + 4, out.size() - 4);
    std::memcpy(out.data(), &crc, 4);
}
bool decode(const uint8_t* b, size_t len, int64_t np, int64_t nv, int32_t* n, int32_t* xy) {
    u32 crc; if (len < 9 || np < 0 || nv < 0) return false;
    std::memcpy(&crc, b, 4);
    if (crc != (u32)crc32_z(0, b + 4, len - 4)) return false;
    Dec c(b + 4, len - 4);
    return outlines(c, np, nv, n, xy);
}
}
extern "C" int64_t contour_encode(int64_t np, const int32_t* n, const int32_t* xy, uint8_t* dst, int64_t cap) {
    std::vector<uint8_t> o; contour_codec::encode(np, n, xy, o);
    if ((int64_t)o.size() > cap) return -1;
    std::memcpy(dst, o.data(), o.size()); return (int64_t)o.size();
}
extern "C" int contour_decode(const uint8_t* b, int64_t len, int64_t np, int64_t nv, int32_t* n, int32_t* xy) {
    return contour_codec::decode(b, (size_t)len, np, nv, n, xy) ? 0 : 1;
}
