// File   : trap_codec.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: lossless entropy coder for canonical trapezoid sets (trapezoid.f90, trap_merge.f90).
//
// The trapezoids of a merged layer are its outlines cut at every row that has a vertex: about one
// trapezoid per vertex, ten numbers each, nearly all of which follow from the trapezoid below. The coder
// walks the set upwards as a sweep would. Open are the trapezoids whose top has not been passed; the
// lowest top is next, and what is coded is what stands on it:
//
//   * a side goes on along the same line, or a new edge starts at the point where the old one ended.
//     That edge is a full edge of the outline, up to its last row, and is predicted from the edges before
//     it like an edge of a contour (contour_model.hpp);
//   * the trapezoid ends where the first of its two sides ends;
//   * all else (the lowest point of a polygon, holes, splits, trapezoids cut by the border of the set)
//     is coded with explicit positions.
//
// 1.2 to 1.5 bytes per trapezoid for ILT masks, 2.3 for rotated layouts; byte planes and zstd take 10. About
// one million trapezoids a second and thread.
// The order within a row is not kept. Sets are in the canonical order of trap_merge.f90 (row, hash of the
// left side), so the caller sorts after decoding, and trap_check tells whether that gave the set back.
#include "contour_model.hpp"
#include <queue>
#include <zlib.h>

namespace {
using namespace contour_model;

struct Side { i32 ax, k, dx, dy; bool operator==(const Side& o) const { return ax == o.ax && k == o.k && dx == o.dx && dy == o.dy; } };
struct Trap { i32 y1, y2; Side l, r; };
static_assert(sizeof(Trap) == 40, "Trap must match type(Trapezoid)");
constexpr i64 kUnknown = INT64_MAX;

// a side anchored at row y1, seen from row y >= y1
inline Side go_on(const Side& s, i64 y1, i64 y) {
    const i64 ay = y1 - s.k, q = (y - ay) / s.dy;
    return { (i32)(s.ax + q * s.dx), (i32)(y - (ay + q * s.dy)), s.dx, s.dy };
}
inline i64 x_floor(const Side& s, i64 y1, i64 y) {
    const __int128 n = (__int128)s.ax * s.dy + (__int128)(y - (y1 - s.k)) * s.dx; const i64 d = s.dy;
    __int128 q = n / d; if (n % d < 0) --q; return (i64)q;
}
inline bool trap_less(const Trap& a, const Trap& b) {
    const i32 p[10] = { a.y1, a.l.ax, a.l.k, a.l.dx, a.l.dy, a.y2, a.r.ax, a.r.k, a.r.dx, a.r.dy };
    const i32 q[10] = { b.y1, b.l.ax, b.l.k, b.l.dx, b.l.dy, b.y2, b.r.ax, b.r.k, b.r.dx, b.r.dy };
    return std::lexicographical_compare(p, p + 10, q, q + 10);
}
struct Line { Model::Chain chain; i64 end = kUnknown; };      // of a side: the edges so far, the last row of the edge
struct Open { Trap t; Line l, r; };
enum { GOES_ON = 0, VERTEX = 1, POINT = 2, ANY = 3, NEXT = 4 };

struct TrapModel : Model {
    Bit start, sym[2][4][8], full[2], first_end[3], count_one, end_known;
    Num row, kids, height, k, dyn, mult;
    SNum at[2][2], any_x[2], dxn;
    i64 start_x = 0; V start_edge{ 0, 0 };

    template <class C> bool new_edge(C& c, int right, i64 x, i64 y, i64 run_end, Side& s, Line& e) {
        V d{ 0, 0 }; bool whole = false;
        if (C::enc) {
            whole = run_end != kUnknown && (run_end - y) % s.dy == 0;
            const i64 j = whole ? (run_end - y) / s.dy : 1; d = { j * s.dx, j * s.dy };
        }
        whole = c.bit(full[right], whole);
        edge(c, e.chain, d);
        if (C::enc) { e.end = whole ? y + d.y : kUnknown; return true; }
        if (d.y <= 0 || d.y > INT32_MAX || mag(d.x) > INT32_MAX) return false;
        i64 a = mag(d.x), b = d.y; while (a) { const i64 t = b % a; b = a; a = t; }
        s = { (i32)x, 0, (i32)(d.x / b), (i32)(d.y / b) };
        e.end = whole ? y + d.y : kUnknown; return true;
    }
    // One side of t. p: the trapezoid below (or null), q: the next one of the same row (or null).
    template <class C> bool side(C& c, int right, const Open* p, const Open* q, Trap& t, int how, i64 run_end, Line& e, const Line* left) {
        Side& s = right ? t.r : t.l; const i64 y = t.y1;
        const Line* o = p ? (right ? &p->r : &p->l) : nullptr; const Side* os = p ? (right ? &p->t.r : &p->t.l) : nullptr;
        const int cx = !o ? 3 : o->end == y ? 1 : o->end == kUnknown ? 2 : 0;
        int b = 1; for (int i = 2; i >= 0; --i) b = b << 1 | c.bit(sym[right][cx][b], (how >> i) & 1);
        how = b & 7;
        if (how == GOES_ON || how == VERTEX) {
            if (!p) return false;
            const Side g = go_on(*os, p->t.y1, y); e = *o;
            if (how == GOES_ON) { s = g; if (e.end <= y) e.end = kUnknown; return true; }
            if (g.k != 0) return false;
            return new_edge(c, right, g.ax, y, run_end, s, e);
        }
        if (how == NEXT) { if (!q || !right) return false; s = go_on(q->t.r, q->t.y1, y); e = q->r; if (e.end <= y) e.end = kUnknown; return true; }
        const i64 from = right ? x_floor(t.l, y, y) : p ? x_floor(p->t.l, p->t.y1, y) : start_x;
        e = Line(); e.chain.p1 = right ? left->chain.p1 : start_edge;
        if (how == POINT) {
            const i64 x = from + at[right][p != nullptr].code(c, (i32)(s.ax - from));
            if (!new_edge(c, right, x, y, run_end, s, e)) return false;
        } else if (how == ANY) {
            const i64 x = from + any_x[right].code(c, (i32)(s.ax - from));
            const u32 kk = k.code(c, (u32)s.k); const i32 dx1 = dxn.code(c, s.dx); const u32 dy1 = dyn.code(c, (u32)s.dy);
            if (dy1 == 0 || dy1 > (u32)INT32_MAX || kk >= dy1) return false;
            s = { (i32)x, (i32)kk, dx1, (i32)dy1 };
            const bool known = c.bit(end_known, C::enc && run_end != kUnknown && (run_end - (y - s.k)) % s.dy == 0);
            e.end = known ? (y - s.k) + (i64)mult.code(c, C::enc ? (u32)((run_end - (y - s.k)) / s.dy) : 0) * s.dy : kUnknown;
            if (known && e.end <= y) return false;
        } else return false;
        if (!right && !p) { start_x = s.ax; start_edge = e.chain.p1; }
        return true;
    }
    // t%y1 is known. how, run: of the encoder.
    template <class C> bool trap(C& c, const Open* p, const Open* q, Open& o, const uint8_t* how, const i64* run) {
        Trap& t = o.t; const i64 y = t.y1;
        if (!side(c, 0, p, q, t, how[0], run[0], o.l, nullptr) || !side(c, 1, p, q, t, how[1], run[1], o.r, &o.l)) return false;
        const i64 m = std::min(o.l.end, o.r.end);
        if (m != kUnknown && c.bit(first_end[o.l.end == o.r.end ? 2 : o.l.end < o.r.end], C::enc && t.y2 == m)) t.y2 = (i32)m;
        else { const i64 h = (i64)height.code(c, (u32)((i64)t.y2 - y - 1)) + 1; if (y + h > INT32_MAX) return false; t.y2 = (i32)(y + h); }
        return true;
    }
};

struct Top { i64 y, x; i32 seq, slot; bool operator<(const Top& o) const { return y != o.y ? y > o.y : x != o.x ? x > o.x : seq > o.seq; } };   // smallest first

// What the encoder finds out before it codes: the order, what every trapezoid stands on, where edges end.
struct Plan {
    struct Item { i32 t, on, kids; uint8_t how[2]; i32 run[2]; };       // on: item it stands on, -1: starts here
    std::vector<Item> item;                                            // in coding order
    std::vector<i32> event;                                            // >= 0: item starts; ~i: the top of item i
    std::vector<i32> next;                                             // of an event ~i: the next top of the row, -1 none
    std::vector<i64> end;                                              // of the runs
};
void make_plan(const Trap* t, i64 n, Plan& P) {
    std::vector<i32> ord((size_t)n); std::vector<i64> xl((size_t)n), xr((size_t)n);
    for (i64 i = 0; i < n; ++i) { ord[(size_t)i] = (i32)i; xl[(size_t)i] = x_floor(t[i].l, t[i].y1, t[i].y1); xr[(size_t)i] = x_floor(t[i].r, t[i].y1, t[i].y1); }
    std::sort(ord.begin(), ord.end(), [&](i32 a, i32 b) { return t[a].y1 != t[b].y1 ? t[a].y1 < t[b].y1 : xl[a] != xl[b] ? xl[a] < xl[b] : trap_less(t[a], t[b]); });
    P.item.reserve((size_t)n); P.event.reserve(2 * (size_t)n); P.next.reserve(2 * (size_t)n); P.end.reserve((size_t)n);
    std::priority_queue<Top> heap; std::vector<Top> tops; std::vector<std::pair<i32, i32>> kids;   // (place in tops, trapezoid)
    auto put = [&](i32 id, i32 on, i32 next_on) {
        const Trap& a = t[id]; Plan::Item it; it.t = id; it.on = on; it.kids = 0;
        for (int s = 0; s < 2; ++s) {
            const Side& w = s ? a.r : a.l; it.how[s] = w.k == 0 ? POINT : ANY; it.run[s] = -1;
            if (on >= 0) {
                const Plan::Item& b = P.item[(size_t)on]; const Trap& u = t[b.t]; const Side g = go_on(s ? u.r : u.l, u.y1, a.y1);
                if (g == w) { it.how[s] = GOES_ON; it.run[s] = b.run[s]; }
                else if (g.k == 0 && w.k == 0 && g.ax == w.ax) it.how[s] = VERTEX;
                else if (s && next_on >= 0) {
                    const Plan::Item& d = P.item[(size_t)next_on]; const Trap& v = t[d.t];
                    if (go_on(v.r, v.y1, a.y1) == w) { it.how[s] = NEXT; it.run[s] = d.run[1]; }
                }
            }
            if (it.run[s] < 0) { it.run[s] = (i32)P.end.size(); P.end.push_back(0); }
            P.end[(size_t)it.run[s]] = a.y2;
        }
        heap.push({ a.y2, x_floor(a.l, a.y1, a.y2), (i32)P.item.size(), 0 });
        P.item.push_back(it);
    };
    for (i64 p = 0; p < n;) {
        i64 y = t[ord[(size_t)p]].y1; if (!heap.empty()) y = std::min(y, heap.top().y);
        tops.clear(); while (!heap.empty() && heap.top().y == y) { tops.push_back(heap.top()); heap.pop(); }
        kids.clear(); size_t i = 0;
        for (; p < n && t[ord[(size_t)p]].y1 == y; ++p) {
            const i32 id = ord[(size_t)p];
            auto right = [&](size_t j) { const Trap& u = t[P.item[(size_t)tops[j].seq].t]; return x_floor(u.r, u.y1, y); };
            while (i < tops.size() && (right(i) < xl[(size_t)id] || (i + 1 < tops.size() && tops[i + 1].x <= xl[(size_t)id]))) ++i;
            if (i < tops.size() && tops[i].x <= xr[(size_t)id]) kids.push_back({ (i32)i, id });
            else { P.event.push_back((i32)P.item.size()); P.next.push_back(-1); put(id, -1, -1); }
        }
        size_t k = 0;
        for (size_t j = 0; j < tops.size(); ++j) {
            const i32 on = tops[j].seq, nx = j + 1 < tops.size() ? tops[j + 1].seq : -1;
            P.event.push_back(~on); P.next.push_back(nx);
            for (; k < kids.size() && kids[k].first == (i32)j; ++k) { ++P.item[(size_t)on].kids; put(kids[k].second, on, nx); }
        }
    }
}

struct Pool {
    std::vector<std::unique_ptr<Open>> o; std::vector<i32> spare;
    i32 take() { if (!spare.empty()) { const i32 s = spare.back(); spare.pop_back(); return s; } o.emplace_back(new Open); return (i32)o.size() - 1; }
    Open& operator[](i32 i) { return *o[(size_t)i]; }
};

void encode(const Trap* t, i64 n, std::vector<uint8_t>& out) {
    Plan P; make_plan(t, n, P);
    Enc c(out); auto M = std::make_unique<TrapModel>(); Pool pool; std::vector<i32> slot((size_t)n);
    i64 y = 0, at = 0;
    auto put = [&](i64 i, const Open* p, const Open* q) {
        const Plan::Item& it = P.item[(size_t)i]; const i32 s = pool.take(); slot[(size_t)i] = s;
        Open& o = pool[s]; o.t = t[it.t]; const i64 run[2] = { P.end[(size_t)it.run[0]], P.end[(size_t)it.run[1]] };
        M->trap(c, p, q, o, it.how, run);
    };
    for (size_t e = 0; e < P.event.size() && at < n; ++e) {
        const i32 v = P.event[e];
        c.bit(M->start, v >= 0);
        if (v >= 0) { const i64 y1 = t[P.item[(size_t)v].t].y1; M->row.code(c, (u32)(y1 - y + (e == 0 ? (i64)1 << 31 : 0))); y = y1; put(v, nullptr, nullptr); ++at; continue; }
        const i32 i = ~v; y = t[P.item[(size_t)i].t].y2; const i32 k = P.item[(size_t)i].kids;
        if (!c.bit(M->count_one, k == 1)) M->kids.code(c, (u32)k);
        const Open* q = P.next[e] >= 0 ? &pool[slot[(size_t)P.next[e]]] : nullptr;
        for (i32 j = 0; j < k; ++j) put(at++, &pool[slot[(size_t)i]], q);
        pool.spare.push_back(slot[(size_t)i]);
    }
    c.done();
}

bool decode(const uint8_t* b, size_t len, i64 n, Trap* t) {
    Dec c(b, len); auto M = std::make_unique<TrapModel>(); Pool pool; std::priority_queue<Top> heap;
    static const uint8_t how[2] = { 0, 0 }; static const i64 run[2] = { 0, 0 };
    i64 y = 0, at = 0;
    auto get = [&](const Open* p, const Open* q) {
        const i32 s = pool.take(); Open& o = pool[s]; o.t = Trap(); o.t.y1 = (i32)y; o.t.l.dy = o.t.r.dy = 1;
        if (!M->trap(c, p, q, o, how, run)) return false;
        heap.push({ o.t.y2, x_floor(o.t.l, y, o.t.y2), (i32)at, s }); t[at++] = o.t; return true;
    };
    for (bool first = true; at < n; first = false) {
        if (c.bit(M->start, 0)) {
            y += (i64)M->row.code(c, 0) - (first ? (i64)1 << 31 : 0);
            if (y > INT32_MAX || !get(nullptr, nullptr)) return false;
            continue;
        }
        if (heap.empty()) return false;
        const Top a = heap.top(); heap.pop(); y = a.y;
        const u32 k = c.bit(M->count_one, 0) ? 1 : M->kids.code(c, 0);
        if ((i64)k > n - at) return false;
        const i32 q = !heap.empty() && heap.top().y == y ? heap.top().slot : -1;
        for (u32 j = 0; j < k; ++j) if (!get(&pool[a.slot], q >= 0 ? &pool[q] : nullptr)) return false;
        pool.spare.push_back(a.slot);
    }
    return true;
}
bool well_formed(const Trap* t, i64 n) {
    for (i64 i = 0; i < n; ++i) {
        if (t[i].y2 <= t[i].y1 || t[i].l.dy <= 0 || t[i].r.dy <= 0 || t[i].l.k < 0 || t[i].r.k < 0 || t[i].l.k >= t[i].l.dy || t[i].r.k >= t[i].r.dy) return false;
    }
    return true;
}
}  // namespace

// rec: n x 10 int32 (type(Trapezoid)). Bytes written to dst; 0: not trapezoids; -1: cap is too small.
extern "C" int64_t trap_encode(int64_t n, const int32_t* rec, uint8_t* dst, int64_t cap) {
    const Trap* t = reinterpret_cast<const Trap*>(rec);
    if (n <= 0 || n > INT32_MAX || !well_formed(t, n)) return 0;
    std::vector<uint8_t> o(8); encode(t, n, o);
    if ((int64_t)o.size() > cap) return -1;
    const u32 crc[2] = { (u32)crc32_z(0, o.data() + 8, o.size() - 8), (u32)crc32_z(0, reinterpret_cast<const uint8_t*>(rec), 40 * (size_t)n) };
    std::memcpy(o.data(), crc, 8); std::memcpy(dst, o.data(), o.size());
    return (int64_t)o.size();
}
// The trapezoids, by rows, in the order of the coder within a row. 0 ok, 1 damaged
extern "C" int trap_decode(const uint8_t* b, int64_t len, int64_t n, int32_t* rec) {
    u32 crc; if (len < 9 || n <= 0) return 1;
    std::memcpy(&crc, b, 4);
    if (crc != (u32)crc32_z(0, b + 8, (size_t)len - 8)) return 1;
    return decode(b + 8, (size_t)len - 8, n, reinterpret_cast<Trap*>(rec)) ? 0 : 1;
}
// 0: rec is, in this order, what was encoded
extern "C" int trap_check(const uint8_t* b, int64_t n, const int32_t* rec) {
    u32 crc; std::memcpy(&crc, b + 4, 4);
    return crc == (u32)crc32_z(0, reinterpret_cast<const uint8_t*>(rec), 40 * (size_t)n) ? 0 : 1;
}
