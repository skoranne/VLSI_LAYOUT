// File   : contour_model.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: range coder and edge predictor shared by contour_codec.cpp and trap_codec.cpp (internal; the
//          model is described in contour_codec.hpp). Every routine is written once for both directions:
//          C is Enc or Dec, a coded value goes in and comes back, and the decoder ignores what goes in.
#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

namespace contour_model {
using i64 = int64_t; using i32 = int32_t; using u32 = uint32_t; using u64 = uint64_t;

// P(0), the mean of a fast and a slow estimate
struct Bit {
    uint16_t a = 32768, b = 32768;
    u32 p() const { const u32 q = ((u32)a + b) >> 5; return q < 16 ? 16 : q > 4080 ? 4080 : q; }
    void up(int bit) { if (bit) { a -= a >> 4; b -= b >> 7; } else { a += (65535 - a) >> 4; b += (65535 - b) >> 7; } }
};
struct Enc {
    static constexpr bool enc = true;
    std::vector<uint8_t>& out; u64 low = 0, waiting = 1; u32 range = 0xFFFFFFFFu; uint8_t cache = 0;
    explicit Enc(std::vector<uint8_t>& o) : out(o) {}
    void shift() {
        if ((u32)low < 0xFF000000u || (low >> 32)) {
            const uint8_t c = (uint8_t)(low >> 32); uint8_t t = cache;
            do { out.push_back((uint8_t)(t + c)); t = 0xFF; } while (--waiting);
            cache = (uint8_t)(low >> 24);
        }
        ++waiting; low = (u64)((u32)low << 8);
    }
    void norm() { while (range < (1u << 24)) { range <<= 8; shift(); } }
    int bit(Bit& m, int b) { const u32 r = (range >> 12) * m.p(); if (!b) range = r; else { low += r; range -= r; } m.up(b); norm(); return b; }
    u32 raw(u32 v, int n) { for (int i = n - 1; i >= 0; --i) { range >>= 1; if ((v >> i) & 1) low += range; norm(); } return v; }
    void done() { for (int i = 0; i < 5; ++i) shift(); }
};
struct Dec {
    static constexpr bool enc = false;
    const uint8_t *p, *e; u32 range = 0xFFFFFFFFu, code = 0;
    uint8_t next() { return p < e ? *p++ : 0; }
    Dec(const uint8_t* b, size_t n) : p(b), e(b + n) { next(); for (int i = 0; i < 4; ++i) code = code << 8 | next(); }
    void norm() { while (range < (1u << 24)) { range <<= 8; code = code << 8 | next(); } }
    int bit(Bit& m, int) { const u32 r = (range >> 12) * m.p(); int b = 0; if (code < r) range = r; else { code -= r; range -= r; b = 1; } m.up(b); norm(); return b; }
    u32 raw(u32, int n) { u32 v = 0; while (n--) { range >>= 1; const int b = code >= range; if (b) code -= range; v = v << 1 | (u32)b; norm(); } return v; }
};
inline int nbits(u64 v) { return v ? 64 - __builtin_clzll(v) : 0; }
inline i64 mag(i64 v) { return v < 0 ? -v : v; }

// unsigned number: its length in bits by a tree, the three bits after the first modelled, the rest as they are
struct Num {
    Bit len[64], man[33][8];
    template <class C> u32 code(C& c, u32 v) {
        const int n0 = nbits(v); int k = 1;
        for (int i = 5; i >= 0; --i) k = k << 1 | c.bit(len[k & 63], (n0 >> i) & 1);
        const int n = std::min(k & 63, 32);
        if (n <= 1) return (u32)n;
        int r = n - 1, q = 1; u32 x = 1;
        for (int i = std::min(r, 3); i > 0; --i) { --r; const int b = c.bit(man[n][q], (v >> r) & 1); q = q << 1 | b; x = x << 1 | (u32)b; }
        return r > 0 ? x << r | c.raw(v & ((1u << r) - 1), r) : x;
    }
};
struct SNum {
    Bit z, s; Num u;
    template <class C> i32 code(C& c, i32 v) {
        if (!c.bit(z, v != 0)) return 0;
        const int g = c.bit(s, v < 0); const u32 m = u.code(c, (u32)mag(v) - 1) + 1;
        return g ? (i32)(0u - m) : (i32)m;
    }
};

struct V { i64 x, y; bool operator==(const V& o) const { return x == o.x && y == o.y; } };
inline i64 major(const V& a) { return std::max(mag(a.x), mag(a.y)); }
// a direction, its larger part 15 bits
inline V unit(V a) {
    const int s = nbits((u64)major(a)) - 15;
    if (s > 0) { const i64 h = (i64)1 << (s - 1); a.x = (a.x + h) >> s; a.y = (a.y + h) >> s; }
    else if (s < 0) { a.x *= (i64)1 << -s; a.y *= (i64)1 << -s; }
    return a;
}
inline V mul(V a, V b) { return unit({ (a.x * b.x - a.y * b.y) >> 4, (a.x * b.y + a.y * b.x) >> 4 }); }
// the vector along u whose larger part is L
inline V along(V u, i64 L) {
    const i64 ax = mag(u.x), ay = mag(u.y);
    if (ax >= ay) { const i64 q = ax ? (2 * L * ay + ax) / (2 * ax) : 0; return { u.x < 0 ? -L : L, u.y < 0 ? -q : q }; }
    const i64 q = (2 * L * ax + ay) / (2 * ay); return { u.x < 0 ? -q : q, u.y < 0 ? -L : L };
}
// length predictors from the last three lengths
inline i64 length_guess(int j, i64 a, i64 b, i64 c) { const i64 v = j == 0 ? a : j == 1 ? 2 * a - b : j == 2 ? (a + b) / 2 : 3 * a - 3 * b + c; return v < 1 ? 1 : v; }

constexpr V kEast{ 1 << 14, 0 };
enum { CURVE = 0, FREE = 5, MATCH = 7 };         // how an edge was coded; 1 .. 4: along an axis

struct Model {
    static constexpr u32 kTable = 1u << 14;
    struct Seen { V d{ 0, 0 }; u32 h = 0; uint8_t n = 0; };
    std::vector<Seen> two{ kTable }, one{ kTable };
    Bit hit_two[8], hit_one[8], mode[8][8], repeat[2], same_n, same_len[6];
    Num shape, count, axis_len[6][18];
    SNum curve_len[18], curve_off[18][6], axis_off[6], dx, dy, px, py;
    V axis = kEast;

    static u32 hash(V a, V b, u32 s) {
        u64 h = ((u64)a.x * 0x9E3779B97F4A7C15ull ^ (u64)a.y * 0xC2B2AE3D27D4EB4Full) + s;
        h = (h ^ h >> 31) * 0xBF58476D1CE4E5B9ull;
        h ^= (u64)b.x * 0x94D049BB133111EBull + (u64)b.y * 0xD6E8FEB86659FD93ull;
        h = (h ^ h >> 29) * 0xBF58476D1CE4E5B9ull;
        return (u32)(h >> 32);
    }
    template <class C> static bool guess(C& c, const Seen& s, Bit* f, u32 h, V& d) {
        if (!s.n || s.h != h) return false;
        if (!c.bit(f[s.n], C::enc && s.d == d)) return false;
        d = s.d; return true;
    }
    static void learn(Seen& s, u32 h, V d) {
        if (s.n && s.h == h) {
            if (s.d == d) { if (s.n < 7) ++s.n; return; }
            if (s.n > 1) { s.n >>= 1; return; }
        }
        s.d = d; s.h = h; s.n = 1;
    }

    // What an edge is predicted from: the edges before it on the same boundary line.
    struct Chain {
        V p1{ 0, 0 }, p2{ 0, 0 }, turn = kEast; int last = 6; i64 k = 0, L1 = 0, L2 = 0, L3 = 0, off = 0, miss = 0, err[4] = { 0, 0, 0, 0 };
    };
    // the next edge d of chain s
    template <class C> void edge(C& c, Chain& s, V& d) {
        const u32 h2 = hash(s.p1, s.p2, s.k > 3 ? 4 : (u32)s.k), h1 = hash(s.p1, V{ 0, 0 }, 77);
        Seen &s2 = two[h2 & (kTable - 1)], &s1 = one[h1 & (kTable - 1)];
        const V u1 = unit(s.p1); int m; i64 L;
        if (guess(c, s2, hit_two, h2, d) || (s.k > 0 && guess(c, s1, hit_one, h1, d))) { m = MATCH; L = major(d); s.off = 0; s.miss = 0; }
        else {
            const V u[5] = { s.L1 > 0 ? (s.k >= 2 ? mul(u1, s.turn) : u1) : axis, { -axis.y, axis.x }, { axis.y, -axis.x }, axis, { -axis.x, -axis.y } };
            auto flat = [](const V& a) { return mag(a.x) >= mag(a.y); };
            m = FREE; L = 0;
            if (C::enc && (L = major(d)) > 0) {
                i64 best = std::min<i64>(L / 4 + 8, (i64)1 << 20) + 1;
                for (int j = 0; j < 5; ++j) {
                    const V a = along(u[j], L); const bool f = flat(u[j]);
                    if (f ? a.x != d.x : a.y != d.y) continue;
                    const i64 cost = 2 * (f ? mag(a.y - d.y) : mag(a.x - d.x)) + (j != 0);
                    if (cost < best) { best = cost; m = j; }
                }
            }
            int q = 1; for (int i = 2; i >= 0; --i) q = q << 1 | c.bit(mode[s.last][q], (m >> i) & 1);
            m = std::min(q & 7, (int)FREE);
            if (m == FREE) { d.x = dx.code(c, (i32)d.x); d.y = dy.code(c, (i32)d.y); L = major(d); s.off = 63; }
            else {
                if (c.bit(same_len[m], C::enc && L == s.L2)) L = s.L2;
                else if (m == CURVE) {
                    int j = 0; for (int i = 1; i < 4; ++i) if (s.err[i] < s.err[j]) j = i;
                    const i64 g = s.L1 > 0 ? std::min<i64>(length_guess(j, s.L1, s.L2, s.L3), INT32_MAX) : 1;
                    const i64 r = curve_len[std::min(17, nbits((u64)s.miss))].code(c, (i32)(L - g)); L = g + r; s.miss = (s.miss + 2 * mag(r)) / 2;
                } else L = (i64)axis_len[m][std::min(17, nbits((u64)s.L2))].code(c, (u32)L);
                if (!C::enc) L = std::min<i64>(std::max<i64>(L, 0), UINT32_MAX);      // damaged data
                V a = along(u[m], L); i64& part = flat(u[m]) ? a.y : a.x;
                SNum& t = m == CURVE ? curve_off[std::min(17, nbits((u64)L))][std::min(5, nbits((u64)s.off))] : axis_off[m];
                const i64 e = t.code(c, (i32)((flat(u[m]) ? d.y : d.x) - part));
                part += e; d = a; s.off = mag(e);
            }
        }
        learn(s2, h2, d); if (s.k > 0) learn(s1, h1, d);
        if (s.L1 > 0 && L > 0) { const V t = mul(unit(d), V{ u1.x, -u1.y }); s.turn = t.x > 0 && t.x > 2 * mag(t.y) ? t : kEast; }
        if (m == FREE && L >= 64) axis = unit(d);
        for (int j = 0; j < 4; ++j) s.err[j] = 3 * s.err[j] / 4 + 4 * mag(L - length_guess(j, s.L1, s.L2, s.L3));
        s.p2 = s.p1; s.p1 = d; s.L3 = s.L2; s.L2 = s.L1; s.L1 = L; s.last = m; ++s.k;
    }
    // the n - 1 edges d of an outline of n vertices
    template <class C> void edges(C& c, i64 n, V* d) { Chain s; for (i64 k = 0; k < n - 1; ++k) edge(c, s, d[k]); }
};

}  // namespace contour_model
