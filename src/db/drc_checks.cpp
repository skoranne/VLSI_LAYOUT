// File   : drc_checks.cpp
// Purpose: geometric check primitives of the sky130 periphery BEOL DRC. See drc_checks.hpp for
//          the interface and SPEC_edge_checks.md for the required behaviour.
//
// Clean-room implementation, written from the behavioural specification (SPEC_edge_checks.md) and
// black-box probing of the reference deck only.
//
// Structure
//   * Every check runs over horizontal bands of the layer. A band [Y0,Y1) is processed in a
//     window [Y0-h, Y1+h]: the input shapes meeting the window are gathered, the merged outline of
//     the window is built with a sweep line (segment tree over x), and the markers whose bounding
//     box starts inside the band are kept. A marker that reaches too close to the window border
//     (or depends on a merged polygon that is cut by the window) makes the band "unresolved"; the
//     band is then redone with a doubled halo. Bands run in parallel (std::thread); a memory gate
//     (CheckEnv::mem_mb) holds bands back while the estimated working sets in flight exceed it.
//   * Edges are axis-parallel and directed with the interior on the right. Merged outlines are
//     made of maximal edges; rings are traced from them (corner-touching material is joined, i.e.
//     one polygon, for merged layers; separated for Boolean NOT results).
//   * The two-edge relation (width / space / enclosure, Euclidean or projection), near parts and
//     shielding follow SPEC section 3.
#include "drc_checks.hpp"
#include "thread_count.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <condition_variable>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <tuple>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace drc {
namespace {

typedef int64_t i64;
typedef int32_t i32;

struct Seg { i32 x1, y1, x2, y2; };

static bool g_debug = false;
static double g_tm[8];
static double now_s() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// ------------------------------------------------------------------------------------------------
// axis-parallel directed edge in "along/perpendicular" form
struct AE {
    i32 c;        // perpendicular coordinate (y of a horizontal edge, x of a vertical edge)
    i32 lo, hi;   // extent along the edge axis
    int8_t dir;   // +1: runs towards increasing coordinate, -1: decreasing
    int8_t nrm;   // side of the interior along the perpendicular axis (+1 / -1)
    bool h;       // horizontal
};

static inline AE toAE(const Seg& s) {
    AE a;
    if (s.y1 == s.y2 && s.x1 != s.x2) {
        a.h = true; a.c = s.y1;
        a.lo = std::min(s.x1, s.x2); a.hi = std::max(s.x1, s.x2);
        a.dir = s.x2 > s.x1 ? 1 : -1;
        a.nrm = a.dir > 0 ? -1 : 1;     // heading east: interior below
    } else {
        a.h = false; a.c = s.x1;
        a.lo = std::min(s.y1, s.y2); a.hi = std::max(s.y1, s.y2);
        a.dir = s.y2 > s.y1 ? 1 : -1;
        a.nrm = a.dir > 0 ? 1 : -1;     // heading north: interior east
    }
    return a;
}

static inline Seg toSeg(bool h, i32 c, i32 lo, i32 hi, int dir) {
    if (h) return dir > 0 ? Seg{lo, c, hi, c} : Seg{hi, c, lo, c};
    return dir > 0 ? Seg{c, lo, c, hi} : Seg{c, hi, c, lo};
}
static inline Seg toSeg(const AE& a) { return toSeg(a.h, a.c, a.lo, a.hi, a.dir); }
static inline Seg toSeg(const AE& a, i32 lo, i32 hi) { return toSeg(a.h, a.c, lo, hi, a.dir); }

static inline bool box_touch(const Box& a, const Box& b) { return a.x1 <= b.x2 && b.x1 <= a.x2 && a.y1 <= b.y2 && b.y1 <= a.y2; }
static inline bool box_overlap(const Box& a, const Box& b) { return a.x1 < b.x2 && b.x1 < a.x2 && a.y1 < b.y2 && b.y1 < a.y2; }
static inline i64 rnd(double v) { return (i64)std::llround(v); }

enum Mode { M_WIDTH, M_SPACE, M_ENCL };

// The two-edge relation (SPEC 3). On success the near parts [alo,ahi] of A and [blo,bhi] of B.
static bool relate(const AE& A, const AE& B, i64 d, Mode m, bool proj, i32& alo, i32& ahi, i32& blo, i32& bhi, i64* gout = nullptr) {
    if (A.h != B.h) return false;               // perpendicular edges are never paired
    i64 dc = (i64)B.c - A.c;
    if (m == M_ENCL) {
        if (A.dir != B.dir) return false;
        if (dc * A.nrm < 0) return false;       // B on A's interior side (or on its line)
    } else {
        if (A.dir == B.dir) return false;
        if (m == M_WIDTH) { if (dc * A.nrm < 0) return false; }
        else { if (dc * A.nrm > 0) return false; }
    }
    i64 g = dc < 0 ? -dc : dc;
    if (g >= d) return false;
    if (gout) *gout = g;
    // collinear pairs need touching or overlapping projections (fuzz-settled)
    if (g == 0 && std::max(A.lo, B.lo) > std::min(A.hi, B.hi)) return false;
    if (proj) {
        i32 lo = std::max(A.lo, B.lo), hi = std::min(A.hi, B.hi);
        if (lo > hi) return false;
        alo = blo = lo; ahi = bhi = hi;
        return true;
    }
    i64 gap = std::max<i64>(0, std::max<i64>((i64)B.lo - A.hi, (i64)A.lo - B.hi));
    if (gap * gap + g * g >= d * d) return false;
    double r = std::sqrt((double)(d * d - g * g));
    alo = (i32)std::max<i64>(A.lo, rnd(B.lo - r)); ahi = (i32)std::min<i64>(A.hi, rnd(B.hi + r));
    blo = (i32)std::max<i64>(B.lo, rnd(A.lo - r)); bhi = (i32)std::min<i64>(B.hi, rnd(A.hi + r));
    return alo <= ahi && blo <= bhi;
}

// Where does the axis-parallel segment E meet the closed segment P-Q?
// 0: nowhere, 1: only at P, 2: only at Q, 3: elsewhere
static int seg_meet(const Seg& E, i64 px, i64 py, i64 qx, i64 qy) {
    bool eh = E.y1 == E.y2;
    i64 ec, elo, ehi, pu, pv, qu, qv;   // frame with E horizontal: u along E, v across
    if (eh) { ec = E.y1; elo = std::min(E.x1, E.x2); ehi = std::max(E.x1, E.x2); pu = px; pv = py; qu = qx; qv = qy; }
    else { ec = E.x1; elo = std::min(E.y1, E.y2); ehi = std::max(E.y1, E.y2); pu = py; pv = px; qu = qy; qv = qx; }
    if (pv == qv) {
        if (pv != ec) return 0;
        i64 a = std::max(elo, std::min(pu, qu)), b = std::min(ehi, std::max(pu, qu));
        if (a > b) return 0;
        if (a < b) return 3;
        if (a == pu) return 1;
        if (a == qu) return 2;
        return 3;
    }
    i64 vmin = std::min(pv, qv), vmax = std::max(pv, qv);
    if (ec < vmin || ec > vmax) return 0;
    if (ec == pv) return (pu >= elo && pu <= ehi) ? 1 : 0;
    if (ec == qv) return (qu >= elo && qu <= ehi) ? 2 : 0;
    i64 num = (qu - pu) * (ec - pv), den = qv - pv;
    if (den < 0) { num = -num; den = -den; }
    __int128 U = (__int128)pu * den + num;
    return (U >= (__int128)elo * den && U <= (__int128)ehi * den) ? 3 : 0;
}

// Shielding (SPEC 3.4): a third edge meeting both side lines (closed) blocks the pair, except
// when it meets them only in one common point (corner-touching material).
static bool blocks(const Seg& e, i64 p1x, i64 p1y, i64 q1x, i64 q1y, i64 p2x, i64 p2y, i64 q2x, i64 q2y) {
    int m1 = seg_meet(e, p1x, p1y, q1x, q1y);
    if (!m1) return false;
    int m2 = seg_meet(e, p2x, p2y, q2x, q2y);
    if (!m2) return false;
    if (m1 == 3 || m2 == 3) return true;
    i64 x1 = m1 == 1 ? p1x : q1x, y1 = m1 == 1 ? p1y : q1y;
    i64 x2 = m2 == 1 ? p2x : q2x, y2 = m2 == 1 ? p2y : q2y;
    return !(x1 == x2 && y1 == y2);
}

// ------------------------------------------------------------------------------------------------
// markers
static Marker make_pair(const Seg& a, const Seg& b, double value) {
    Marker m;
    m.pair = true;
    m.e[0] = a.x1; m.e[1] = a.y1; m.e[2] = a.x2; m.e[3] = a.y2;
    m.e[4] = b.x1; m.e[5] = b.y1; m.e[6] = b.x2; m.e[7] = b.y2;
    m.bb.x1 = std::min(std::min(a.x1, a.x2), std::min(b.x1, b.x2));
    m.bb.y1 = std::min(std::min(a.y1, a.y2), std::min(b.y1, b.y2));
    m.bb.x2 = std::max(std::max(a.x1, a.x2), std::max(b.x1, b.x2));
    m.bb.y2 = std::max(std::max(a.y1, a.y2), std::max(b.y1, b.y2));
    m.value = value;
    return m;
}
static Marker make_edge(const Seg& a) {
    Marker m;
    m.pair = true;
    m.e[0] = a.x1; m.e[1] = a.y1; m.e[2] = a.x2; m.e[3] = a.y2;
    m.e[4] = m.e[5] = m.e[6] = m.e[7] = 0;
    m.bb = Box{std::min(a.x1, a.x2), std::min(a.y1, a.y2), std::max(a.x1, a.x2), std::max(a.y1, a.y2)};
    m.value = 0;
    return m;
}
static Marker make_poly(const Box& b, double value) {
    Marker m;
    m.pair = false;
    m.bb = b;
    m.e[0] = b.x1; m.e[1] = b.y1; m.e[2] = b.x2; m.e[3] = b.y2;
    m.e[4] = m.e[5] = m.e[6] = m.e[7] = 0;
    m.value = value;
    return m;
}

// canonical key: unordered pair of directed edges
struct MKey { i32 k[8]; bool operator==(const MKey& o) const { return memcmp(k, o.k, sizeof k) == 0; } };
static MKey mkey(const Marker& m) {
    MKey K;
    if (!m.pair) { K.k[0] = m.bb.x1; K.k[1] = m.bb.y1; K.k[2] = m.bb.x2; K.k[3] = m.bb.y2; for (int i = 4; i < 8; ++i) K.k[i] = 0; return K; }
    bool sw = std::lexicographical_compare(m.e + 4, m.e + 8, m.e, m.e + 4);
    for (int i = 0; i < 4; ++i) { K.k[i] = sw ? m.e[4 + i] : m.e[i]; K.k[4 + i] = sw ? m.e[i] : m.e[4 + i]; }
    return K;
}
static void dedupe_pairs(std::vector<Marker>& v) {
    std::vector<std::pair<MKey, size_t>> ks(v.size());
    for (size_t i = 0; i < v.size(); ++i) ks[i] = {mkey(v[i]), i};
    std::sort(ks.begin(), ks.end(), [](const std::pair<MKey, size_t>& a, const std::pair<MKey, size_t>& b) {
        return std::lexicographical_compare(a.first.k, a.first.k + 8, b.first.k, b.first.k + 8); });
    std::vector<Marker> o; o.reserve(v.size());
    for (size_t i = 0; i < ks.size(); ++i) {
        if (i && ks[i].first == ks[i - 1].first) continue;
        o.push_back(v[ks[i].second]);
    }
    v.swap(o);
}

// ------------------------------------------------------------------------------------------------
// rectilinear rings and boxes
static i64 ring_area2(const std::vector<Pt>& r) {   // twice the signed area (CCW positive)
    __int128 s = 0;
    size_t n = r.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = r[i]; const Pt& b = r[(i + 1) % n];
        s += (__int128)a.x * b.y - (__int128)b.x * a.y;
    }
    return (i64)s;
}

// remove duplicate and collinear points
static void ring_compress(std::vector<Pt>& r) {
    bool changed = true;
    while (changed && r.size() >= 3) {
        changed = false;
        std::vector<Pt> o;
        size_t n = r.size();
        for (size_t i = 0; i < n; ++i) {
            const Pt& p = r[(i + n - 1) % n]; const Pt& c = r[i]; const Pt& q = r[(i + 1) % n];
            if (c.x == p.x && c.y == p.y) { changed = true; continue; }
            i64 cr = (i64)(c.x - p.x) * (q.y - c.y) - (i64)(c.y - p.y) * (q.x - c.x);
            if (cr == 0) { changed = true; continue; }
            o.push_back(c);
        }
        r.swap(o);
    }
}

static Box ring_bbox(const std::vector<Pt>& r) {
    Box b{r[0].x, r[0].y, r[0].x, r[0].y};
    for (auto& p : r) { b.x1 = std::min(b.x1, p.x); b.y1 = std::min(b.y1, p.y); b.x2 = std::max(b.x2, p.x); b.y2 = std::max(b.y2, p.y); }
    return b;
}

// slab decomposition of a set of rings (even-odd over all vertical edges) into boxes
static void rings_to_boxes(const std::vector<const std::vector<Pt>*>& rings, std::vector<Box>& out) {
    struct VE { i32 x, ylo, yhi; };
    std::vector<VE> ve;
    std::vector<i32> ys;
    for (auto* rp : rings) {
        const auto& r = *rp;
        size_t n = r.size();
        for (size_t i = 0; i < n; ++i) {
            const Pt& a = r[i]; const Pt& b = r[(i + 1) % n];
            if (a.x == b.x && a.y != b.y) ve.push_back({a.x, std::min(a.y, b.y), std::max(a.y, b.y)});
            ys.push_back(a.y);
        }
    }
    std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    std::sort(ve.begin(), ve.end(), [](const VE& a, const VE& b) { return a.x < b.x; });
    std::vector<i32> xs;
    for (size_t k = 0; k + 1 < ys.size(); ++k) {
        i32 ya = ys[k], yb = ys[k + 1];
        xs.clear();
        for (auto& e : ve) if (e.ylo <= ya && e.yhi >= yb) xs.push_back(e.x);
        for (size_t i = 0; i + 1 < xs.size(); i += 2)
            if (xs[i + 1] > xs[i]) out.push_back(Box{xs[i], ya, xs[i + 1], yb});
    }
}

// ------------------------------------------------------------------------------------------------
// sweep line union: maximal boundary edges of the union of boxes
struct ZTree {
    int n = 0;
    std::vector<int> mn, mx, ad;
    void init(int n_) { n = n_; mn.assign(4 * n + 4, 0); mx.assign(4 * n + 4, 0); ad.assign(4 * n + 4, 0); }
    void upd(int o, int l, int r, int ql, int qr, int v) {
        if (qr <= l || r <= ql) return;
        if (ql <= l && r <= qr) { ad[o] += v; mn[o] += v; mx[o] += v; return; }
        int m = (l + r) >> 1;
        upd(2 * o, l, m, ql, qr, v); upd(2 * o + 1, m, r, ql, qr, v);
        mn[o] = ad[o] + std::min(mn[2 * o], mn[2 * o + 1]);
        mx[o] = ad[o] + std::max(mx[2 * o], mx[2 * o + 1]);
    }
    void zeros(int o, int l, int r, int ql, int qr, int acc, std::vector<std::pair<int, int>>& out) const {
        if (qr <= l || r <= ql) return;
        if (mn[o] + acc > 0) return;
        if (mx[o] + acc == 0 || r - l == 1) {
            int a = std::max(l, ql), b = std::min(r, qr);
            if (!out.empty() && out.back().second == a) out.back().second = b; else out.push_back({a, b});
            return;
        }
        int m = (l + r) >> 1;
        acc += ad[o];
        zeros(2 * o, l, m, ql, qr, acc, out); zeros(2 * o + 1, m, r, ql, qr, acc, out);
    }
    void add(int l, int r, int v) { if (l < r) upd(1, 0, n, l, r, v); }
    void zero_runs(int l, int r, std::vector<std::pair<int, int>>& out) const { if (l < r) zeros(1, 0, n, l, r, 0, out); }
};

struct SweepOut { i32 c, lo, hi; int type; };   // type +1: material on the greater side of c

// boxes given as (c1, a1, c2, a2): sweep along c, intervals along a
static void sweep_axis(const std::vector<std::array<i32, 4>>& bx, std::vector<SweepOut>& out) {
    if (bx.empty()) return;
    std::vector<i32> xs; xs.reserve(bx.size() * 2);
    for (auto& b : bx) { xs.push_back(b[1]); xs.push_back(b[3]); }
    std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    struct Ev { i32 c; int l, r; int v; };
    std::vector<Ev> ev; ev.reserve(bx.size() * 2);
    for (auto& b : bx) {
        int l = (int)(std::lower_bound(xs.begin(), xs.end(), b[1]) - xs.begin());
        int r = (int)(std::lower_bound(xs.begin(), xs.end(), b[3]) - xs.begin());
        if (l >= r || b[0] >= b[2]) continue;
        ev.push_back({b[0], l, r, +1});
        ev.push_back({b[2], l, r, -1});
    }
    std::sort(ev.begin(), ev.end(), [](const Ev& a, const Ev& b) { return a.c < b.c || (a.c == b.c && a.l < b.l); });
    ZTree T; T.init((int)xs.size() - 1 > 0 ? (int)xs.size() - 1 : 1);
    std::vector<std::pair<int, int>> R, Z0, Z1;
    size_t i = 0;
    while (i < ev.size()) {
        size_t j = i;
        while (j < ev.size() && ev[j].c == ev[i].c) ++j;
        i32 c = ev[i].c;
        R.clear();
        for (size_t k = i; k < j; ++k) {
            if (!R.empty() && ev[k].l <= R.back().second) R.back().second = std::max(R.back().second, ev[k].r);
            else R.push_back({ev[k].l, ev[k].r});
        }
        Z0.clear(); Z1.clear();
        for (auto& r : R) T.zero_runs(r.first, r.second, Z0);
        for (size_t k = i; k < j; ++k) T.add(ev[k].l, ev[k].r, ev[k].v);
        for (auto& r : R) T.zero_runs(r.first, r.second, Z1);
        // differences within R: +1 where in Z0 and not Z1 (newly covered), -1 where in Z1 and not Z0
        std::vector<int> bp;
        bp.reserve(2 * (R.size() + Z0.size() + Z1.size()));
        for (auto& r : R) { bp.push_back(r.first); bp.push_back(r.second); }
        for (auto& z : Z0) { bp.push_back(z.first); bp.push_back(z.second); }
        for (auto& z : Z1) { bp.push_back(z.first); bp.push_back(z.second); }
        std::sort(bp.begin(), bp.end()); bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
        size_t p0 = 0, p1 = 0, pr = 0;
        int curType = 0; int curLo = 0, curHi = 0;
        for (size_t k = 0; k + 1 < bp.size(); ++k) {
            int a = bp[k], b = bp[k + 1];
            while (pr < R.size() && R[pr].second <= a) ++pr;
            bool inR = pr < R.size() && R[pr].first <= a && a < R[pr].second;
            while (p0 < Z0.size() && Z0[p0].second <= a) ++p0;
            while (p1 < Z1.size() && Z1[p1].second <= a) ++p1;
            bool z0 = p0 < Z0.size() && Z0[p0].first <= a && a < Z0[p0].second;
            bool z1 = p1 < Z1.size() && Z1[p1].first <= a && a < Z1[p1].second;
            int t = 0;
            if (inR) { if (z0 && !z1) t = 1; else if (z1 && !z0) t = -1; }
            if (t != 0 && t == curType && curHi == a) { curHi = b; continue; }
            if (curType != 0) out.push_back({c, xs[curLo], xs[curHi], curType});
            curType = t; curLo = a; curHi = b;
        }
        if (curType != 0) out.push_back({c, xs[curLo], xs[curHi], curType});
        i = j;
    }
}

// maximal boundary edges of the union, directed with the interior on the right
static void union_edges(const std::vector<Box>& B, std::vector<Seg>& E) {
    std::vector<std::array<i32, 4>> t; t.reserve(B.size());
    std::vector<SweepOut> so;
    for (auto& b : B) t.push_back({b.y1, b.x1, b.y2, b.x2});
    sweep_axis(t, so);
    for (auto& s : so) {
        if (s.type > 0) E.push_back(Seg{s.hi, s.c, s.lo, s.c});    // bottom edge, heading west
        else E.push_back(Seg{s.lo, s.c, s.hi, s.c});               // top edge, heading east
    }
    t.clear(); so.clear();
    for (auto& b : B) t.push_back({b.x1, b.y1, b.x2, b.y2});
    sweep_axis(t, so);
    for (auto& s : so) {
        if (s.type > 0) E.push_back(Seg{s.c, s.lo, s.c, s.hi});    // left edge, heading north
        else E.push_back(Seg{s.c, s.hi, s.c, s.lo});               // right edge, heading south
    }
}

static inline uint64_t pkey(i32 x, i32 y) { return ((uint64_t)(uint32_t)x << 32) | (uint32_t)y; }

// trace rings from maximal edges. join: at a self-touching vertex take the left turn (corner-
// touching material forms one polygon); otherwise the right turn.
static void trace_rings(const std::vector<Seg>& E, bool join, std::vector<std::vector<Pt>>& rings, std::vector<int>* edgeRing, std::vector<int>* nextOut = nullptr) {
    size_t n = E.size();
    std::vector<std::pair<uint64_t, int>> st(n);
    for (size_t i = 0; i < n; ++i) st[i] = {pkey(E[i].x1, E[i].y1), (int)i};
    std::sort(st.begin(), st.end());
    std::vector<int> nxt(n, -1);
    for (size_t i = 0; i < n; ++i) {
        uint64_t k = pkey(E[i].x2, E[i].y2);
        auto it = std::lower_bound(st.begin(), st.end(), std::make_pair(k, -1));
        int c1 = -1, c2 = -1;
        for (; it != st.end() && it->first == k; ++it) { if (c1 < 0) c1 = it->second; else c2 = it->second; }
        if (c2 < 0) { nxt[i] = c1; continue; }
        i64 dx = E[i].x2 - E[i].x1, dy = E[i].y2 - E[i].y1;
        auto cross = [&](int j) { i64 ex = E[j].x2 - E[j].x1, ey = E[j].y2 - E[j].y1; return dx * ey - dy * ex; };
        i64 a = cross(c1), b = cross(c2);
        // left turn has positive cross product
        if (join) nxt[i] = a > b ? c1 : c2;
        else nxt[i] = a < b ? c1 : c2;
    }
    // with two in and two out at a vertex, each outgoing edge must be taken by exactly one incoming
    // edge; the turn rule above guarantees it (the two incoming edges are opposite).
    if (nextOut) *nextOut = nxt;
    std::vector<char> used(n, 0);
    if (edgeRing) edgeRing->assign(n, -1);
    for (size_t s = 0; s < n; ++s) {
        if (used[s]) continue;
        std::vector<Pt> r;
        int k = (int)s;
        int guard = 0;
        while (k >= 0 && !used[k]) {
            used[k] = 1;
            if (edgeRing) (*edgeRing)[k] = (int)rings.size();
            r.push_back(Pt{E[k].x1, E[k].y1});
            k = nxt[k];
            if (++guard > (int)n + 2) break;
        }
        rings.push_back(std::move(r));
    }
}

// rotate a ring: outer rings (clockwise) start at the lowest-left vertex; holes start at the
// top-left vertex.
static void ring_normalize(std::vector<Pt>& r, bool hole) {
    if (r.empty()) return;
    size_t best = 0;
    for (size_t i = 1; i < r.size(); ++i) {
        const Pt& a = r[i]; const Pt& b = r[best];
        if (!hole) { if (a.x < b.x || (a.x == b.x && a.y < b.y)) best = i; }
        else { if (a.x < b.x || (a.x == b.x && a.y > b.y)) best = i; }
    }
    std::rotate(r.begin(), r.begin() + best, r.end());
}

// ------------------------------------------------------------------------------------------------
// uniform grid over segments
struct Grid {
    i64 x0 = 0, y0 = 0; i64 G = 1; int nx = 1, ny = 1;
    std::vector<int> start, items;
    void build(const std::vector<Seg>& E, i64 cell) {
        if (E.empty()) { nx = ny = 1; start.assign(2, 0); items.clear(); return; }
        i64 xa = INT64_MAX, ya = INT64_MAX, xb = INT64_MIN, yb = INT64_MIN;
        for (auto& e : E) {
            xa = std::min<i64>(xa, std::min(e.x1, e.x2)); xb = std::max<i64>(xb, std::max(e.x1, e.x2));
            ya = std::min<i64>(ya, std::min(e.y1, e.y2)); yb = std::max<i64>(yb, std::max(e.y1, e.y2));
        }
        G = std::max<i64>(cell, 1);
        // keep the cell count bounded
        while (((xb - xa) / G + 1) * ((yb - ya) / G + 1) > (i64)8 * (i64)E.size() + 1024) G *= 2;
        x0 = xa; y0 = ya;
        nx = (int)((xb - xa) / G + 1); ny = (int)((yb - ya) / G + 1);
        start.assign((size_t)nx * ny + 1, 0);
        for (auto& e : E) {
            int cx1, cy1, cx2, cy2; cells(e, cx1, cy1, cx2, cy2);
            for (int cy = cy1; cy <= cy2; ++cy) for (int cx = cx1; cx <= cx2; ++cx) start[(size_t)cy * nx + cx + 1]++;
        }
        for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
        items.assign(start.back(), 0);
        std::vector<int> fill(start.begin(), start.end() - 1);
        for (size_t k = 0; k < E.size(); ++k) {
            int cx1, cy1, cx2, cy2; cells(E[k], cx1, cy1, cx2, cy2);
            for (int cy = cy1; cy <= cy2; ++cy) for (int cx = cx1; cx <= cx2; ++cx) items[fill[(size_t)cy * nx + cx]++] = (int)k;
        }
    }
    void cells(const Seg& e, int& cx1, int& cy1, int& cx2, int& cy2) const {
        cx1 = cl((std::min(e.x1, e.x2) - x0) / G, nx); cx2 = cl((std::max(e.x1, e.x2) - x0) / G, nx);
        cy1 = cl((std::min(e.y1, e.y2) - y0) / G, ny); cy2 = cl((std::max(e.y1, e.y2) - y0) / G, ny);
    }
    static int cl(i64 v, int n) { return v < 0 ? 0 : (v >= n ? n - 1 : (int)v); }
    template <class F> void query(i64 xa, i64 ya, i64 xb, i64 yb, F f) const {
        if (xb < x0 || yb < y0) return;
        int cx1 = cl(fl(xa - x0), nx), cx2 = cl(fl(xb - x0), nx), cy1 = cl(fl(ya - y0), ny), cy2 = cl(fl(yb - y0), ny);
        if ((xa - x0) / G >= nx && xa > x0) return;
        if ((ya - y0) / G >= ny && ya > y0) return;
        for (int cy = cy1; cy <= cy2; ++cy)
            for (int cx = cx1; cx <= cx2; ++cx) {
                size_t c = (size_t)cy * nx + cx;
                for (int k = start[c]; k < start[c + 1]; ++k) f(items[k]);
            }
    }
    i64 fl(i64 v) const { return v >= 0 ? v / G : -((-v + G - 1) / G); }
};

// stamp-based "seen" set
struct Stamp {
    std::vector<unsigned> s; unsigned cur = 0;
    void init(size_t n) { s.assign(n, 0); cur = 0; }
    void next() { if (++cur == 0) { std::fill(s.begin(), s.end(), 0); cur = 1; } }
    bool test_set(int i) { if (s[i] == cur) return false; s[i] = cur; return true; }
};

// ------------------------------------------------------------------------------------------------
// layer index: shapes sorted by their lower y
struct Shape { Box bb; int poly; };   // poly < 0: box

struct LayerIndex {
    const Layer* L = nullptr;
    size_t nb = 0, np = 0;
    std::vector<uint32_t> order;   // shape ids sorted by bb.y1 (non-tall)
    std::vector<i32> y1s;
    std::vector<uint32_t> tall;    // shapes taller than T
    i32 T = 0;
    i64 ymin = 0, ymax = 0, xmin = 0, xmax = 0;
    // normalized polygon data
    std::vector<std::vector<Pt>> ring;     // clockwise, compressed
    std::vector<std::vector<Box>> pboxes;  // slab decomposition
    std::vector<char> prect;               // polygon is a rectangle after compression
    std::vector<Box> pbb;

    Box bbox(uint32_t id) const { return id < nb ? L->boxes[id] : pbb[id - nb]; }
    bool empty() const { return nb + np == 0; }

    void build(const Layer& l) {
        L = &l; nb = l.boxes.size(); np = l.polys.size();
        ring.resize(np); pboxes.resize(np); prect.assign(np, 0); pbb.resize(np);
        for (size_t i = 0; i < np; ++i) {
            ring[i] = l.polys[i];
            ring_compress(ring[i]);
            if (ring[i].size() < 3) { ring[i].clear(); pbb[i] = Box{0, 0, 0, 0}; continue; }
            if (ring_area2(ring[i]) > 0) std::reverse(ring[i].begin(), ring[i].end());
            ring_normalize(ring[i], false);
            pbb[i] = ring_bbox(ring[i]);
            std::vector<const std::vector<Pt>*> rr{&ring[i]};
            rings_to_boxes(rr, pboxes[i]);
            if (ring[i].size() == 4) prect[i] = 1;
        }
        size_t n = nb + np;
        if (n == 0) return;
        // tall threshold: 99th percentile of heights, at least 2 um
        std::vector<i32> hs; hs.reserve(std::min<size_t>(n, 200000));
        size_t step = std::max<size_t>(1, n / 200000);
        for (size_t i = 0; i < n; i += step) { Box b = bbox((uint32_t)i); hs.push_back(b.y2 - b.y1); }
        std::sort(hs.begin(), hs.end());
        T = std::max<i32>(2000, hs[(size_t)(hs.size() * 0.99)]);
        ymin = INT64_MAX; ymax = INT64_MIN; xmin = INT64_MAX; xmax = INT64_MIN;
        order.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            Box b = bbox((uint32_t)i);
            if (i >= nb && ring[i - nb].empty()) continue;
            ymin = std::min<i64>(ymin, b.y1); ymax = std::max<i64>(ymax, b.y2);
            xmin = std::min<i64>(xmin, b.x1); xmax = std::max<i64>(xmax, b.x2);
            if (b.y2 - b.y1 > T) tall.push_back((uint32_t)i); else order.push_back((uint32_t)i);
        }
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return bbox(a).y1 < bbox(b).y1; });
        y1s.resize(order.size());
        for (size_t i = 0; i < order.size(); ++i) y1s[i] = bbox(order[i]).y1;
    }
    // shapes whose bbox meets the closed y-interval [a,b]
    void gather(i64 a, i64 b, std::vector<uint32_t>& ids) const {
        ids.clear();
        auto lo = std::lower_bound(y1s.begin(), y1s.end(), (i64)a - T > INT32_MIN ? (i32)std::max<i64>(INT32_MIN, a - T) : INT32_MIN);
        auto hi = std::upper_bound(y1s.begin(), y1s.end(), (i32)std::min<i64>(INT32_MAX, b));
        for (auto it = lo; it != hi; ++it) {
            uint32_t id = order[it - y1s.begin()];
            if (bbox(id).y2 >= a) ids.push_back(id);
        }
        for (uint32_t id : tall) { Box bb = bbox(id); if (bb.y2 >= a && bb.y1 <= b) ids.push_back(id); }
    }
    // number of shapes gather(a, b) would return, at most (bbox y1 <= b and y1 >= a - T, plus tall)
    size_t count_upto(i64 a, i64 b) const {
        auto lo = std::lower_bound(y1s.begin(), y1s.end(), (i32)std::max<i64>(INT32_MIN, a - T));
        auto hi = std::upper_bound(y1s.begin(), y1s.end(), (i32)std::min<i64>(INT32_MAX, b));
        return (size_t)(hi - lo) + tall.size();
    }
    // material boxes of a shape
    template <class F> void boxes_of(uint32_t id, F f) const {
        if (id < nb) f(L->boxes[id]);
        else for (auto& b : pboxes[id - nb]) f(b);
    }
};

static std::mutex g_idx_mu;
struct IdxKey { const Layer* L; size_t nb, np; uint64_t h; bool operator==(const IdxKey& o) const { return L == o.L && nb == o.nb && np == o.np && h == o.h; } };
static std::vector<std::pair<IdxKey, std::shared_ptr<LayerIndex>>> g_idx;

// content hash: layers are often temporaries that reuse an address
static uint64_t layer_hash(const Layer& L) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](uint64_t v) { h ^= v + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2); };
    for (auto& b : L.boxes) { mix(((uint64_t)(uint32_t)b.x1 << 32) | (uint32_t)b.y1); mix(((uint64_t)(uint32_t)b.x2 << 32) | (uint32_t)b.y2); }
    for (auto& r : L.polys) { mix(r.size()); for (auto& p : r) mix(((uint64_t)(uint32_t)p.x << 32) | (uint32_t)p.y); }
    return h;
}

static std::shared_ptr<LayerIndex> index_of(const Layer& L) {
    IdxKey key{&L, L.boxes.size(), L.polys.size(), layer_hash(L)};
    std::lock_guard<std::mutex> lk(g_idx_mu);
    for (auto& e : g_idx) if (e.first == key) return e.second;
    auto p = std::make_shared<LayerIndex>();
    p->build(L);
    g_idx.push_back({key, p});
    if (g_idx.size() > 4) g_idx.erase(g_idx.begin());
    return p;
}

}  // namespace

void release_layer_index(const Layer& L) {
    std::lock_guard<std::mutex> lk(g_idx_mu);
    g_idx.erase(std::remove_if(g_idx.begin(), g_idx.end(), [&](const std::pair<IdxKey, std::shared_ptr<LayerIndex>>& e) { return e.first.L == &L; }),
                g_idx.end());
}

namespace {
// ------------------------------------------------------------------------------------------------
// bands
struct Window { i64 Y0, Y1, W0, W1; };

static int nthreads(const CheckEnv& env) {
    int t = env.threads > 0 ? env.threads : default_threads();
    if (t <= 0) t = 4;
    return std::min(t, 16);
}

template <class F> static void parallel_for(int n, int nt, F f) {
    if (n <= 0) return;
    nt = std::max(1, std::min(nt, n));
    if (nt == 1) { for (int i = 0; i < n; ++i) f(i); return; }
    std::atomic<int> next(0);
    std::vector<std::thread> th;
    for (int t = 0; t < nt; ++t) th.emplace_back([&]() { for (;;) { int i = next++; if (i >= n) break; f(i); } });
    for (auto& x : th) x.join();
}

// f(Window, std::vector<Marker>& out) -> bool resolved. Markers must be owned (bb.y1 in [Y0,Y1)).
// Bands whose estimated working set (shapes of X in the window times bytes_per_shape) would push
// the total of the bands in flight over env.mem_mb wait; one band always runs. malloc_trim is
// called only between checks, from the calling thread: called from the workers, MAGPARSER
// segfaulted in 6 of 300 runs of a small layout, and in none of 300 without it).
static void trim_heap() {
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}

struct MemGate {
    std::mutex mu; std::condition_variable cv;
    int64_t inflight = 0, budget = 0;
    void acquire(int64_t b) {
        std::unique_lock<std::mutex> lk(mu);
        cv.wait(lk, [&] { return inflight == 0 || inflight + b <= budget; });
        inflight += b;
    }
    void release(int64_t b) { { std::lock_guard<std::mutex> lk(mu); inflight -= b; } cv.notify_all(); }
};

template <class F>
static void run_bands(const CheckEnv& env, const LayerIndex& X, i64 halo, F f, std::vector<Marker>& out, const char* what,
                      int64_t bytes_per_shape = 400) {
    if (X.empty()) return;
    i64 ylo = X.ymin, yhi = X.ymax + 1;
    size_t n = X.nb + X.np;
    // band height: at least 2 halos and 8 um, about 4 bands per thread or 40k shapes per band
    i64 H = std::max<i64>(2 * halo, 8000);
    i64 target = std::max<i64>((i64)(n / 40000), 4 * (i64)nthreads(env));
    H = std::max<i64>(H, (yhi - ylo) / std::max<i64>(1, target) + 1);
    int nb = (int)((yhi - ylo + H - 1) / H);
    if (nb < 1) nb = 1;
    std::vector<std::vector<Marker>> res(nb);
    std::atomic<int> retries(0);
    double t0 = now_s();
    // estimated working set of each band; the worker count is capped so that the average band
    // fits the budget (every worker's malloc arena keeps the pages of its largest band until the
    // heap is trimmed after the check), and the gate keeps the bands in flight within it
    MemGate gate; gate.budget = std::max<int64_t>(1, env.mem_mb) << 20;
    std::vector<int64_t> est(nb);
    int64_t est_sum = 0;
    for (int b = 0; b < nb; ++b) {
        i64 y0 = ylo + (i64)b * H, y1 = b == nb - 1 ? yhi : std::min(yhi, y0 + H);
        est[b] = (int64_t)X.count_upto(y0 - halo, y1 + halo) * bytes_per_shape;
        est_sum += est[b];
    }
    const int64_t est_avg = std::max<int64_t>(1, est_sum / nb);
    const int workers = (int)std::max<int64_t>(1, std::min<int64_t>(nthreads(env), gate.budget / est_avg));
    parallel_for(nb, workers, [&](int b) {
        Window w; w.Y0 = ylo + (i64)b * H; w.Y1 = std::min(yhi, w.Y0 + H);
        if (b == nb - 1) w.Y1 = std::max(w.Y1, yhi);
        gate.acquire(est[b]);
        struct Rel { MemGate& g; int64_t e; ~Rel() { g.release(e); } } rel{gate, est[b]};
        i64 h = halo;
        const i64 gY0 = w.Y0, gY1 = w.Y1;
        for (;;) {
            w.W0 = gY0 - h; w.W1 = gY1 + h;
            w.Y0 = b == 0 ? INT64_MIN / 4 : gY0;          // the end bands own everything beyond
            w.Y1 = b == nb - 1 ? INT64_MAX / 4 : gY1;
            std::vector<Marker> m;
            bool ok = f(w, m);
            bool full = w.W0 <= ylo - 1 && w.W1 >= yhi + 1;
            if (ok || full) { res[b].swap(m); break; }
            retries++;
            h *= 2;
        }
    });
    trim_heap();   // on the calling thread, after the workers are done
    size_t tot = 0;
    for (auto& r : res) tot += r.size();
    out.reserve(out.size() + tot);
    for (auto& r : res) out.insert(out.end(), r.begin(), r.end());
    if (g_debug) fprintf(stderr, "  [%s %s] shapes=%zu bands=%d H=%lld retries=%d markers=%zu %.2fs\n", what, X.L->name.c_str(), n, nb,
                         (long long)H, retries.load(), tot, now_s() - t0);
}

// gather the material boxes of the window: shapes meeting [W0,W1], clipped to [W0-1, W1+1]
static void window_material(const LayerIndex& X, const Window& w, std::vector<uint32_t>& ids, std::vector<Box>& bx) {
    X.gather(w.W0, w.W1, ids);
    bx.clear();
    for (uint32_t id : ids)
        X.boxes_of(id, [&](const Box& b) {
            Box c = b;
            c.y1 = (i32)std::max<i64>(c.y1, w.W0 - 1); c.y2 = (i32)std::min<i64>(c.y2, w.W1 + 1);
            if (c.y2 > c.y1 && c.x2 > c.x1) bx.push_back(c);
        });
}

// ------------------------------------------------------------------------------------------------
// merged region of a window: edges, rings, components
struct Merged {
    std::vector<Seg> E;
    std::vector<int> ering;                // ring of each edge
    std::vector<int> enext;                // next edge along the ring
    std::vector<std::vector<Pt>> rings;
    std::vector<i64> rarea2;               // twice signed area (CW outer < 0)
    std::vector<int> rcomp;                // component of each ring
    std::vector<Box> rbb;
    int ncomp = 0;
    std::vector<char> ccomplete;           // component lies within [W0,W1]
    std::vector<Box> cbb;
    std::vector<i64> carea2;               // twice the area of the component (positive)
    std::vector<int> couter;               // outer ring of each component
    Grid grid;
};

struct UF {
    std::vector<int> p;
    void init(int n) { p.resize(n); for (int i = 0; i < n; ++i) p[i] = i; }
    int f(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void u(int a, int b) { a = f(a); b = f(b); if (a != b) p[std::max(a, b)] = std::min(a, b); }
};

static void build_merged(const std::vector<Box>& bx, i64 W0, i64 W1, bool join, bool comps, i64 cell, Merged& M) {
    union_edges(bx, M.E);
    M.grid.build(M.E, cell);
    if (!comps) return;
    trace_rings(M.E, join, M.rings, &M.ering, &M.enext);
    size_t nr = M.rings.size();
    M.rarea2.resize(nr); M.rbb.resize(nr);
    for (size_t r = 0; r < nr; ++r) { M.rarea2[r] = ring_area2(M.rings[r]); M.rbb[r] = ring_bbox(M.rings[r]); }
    // holes: attach to the ring met by a ray going west from the hole's leftmost vertical edge
    UF uf; uf.init((int)nr);
    std::vector<int> leftE(nr, -1);
    for (size_t k = 0; k < M.E.size(); ++k) {
        const Seg& e = M.E[k];
        if (e.x1 != e.x2) continue;
        int r = M.ering[k];
        if (M.rarea2[r] <= 0) continue;
        if (leftE[r] < 0 || e.x1 < M.E[leftE[r]].x1) leftE[r] = (int)k;
    }
    for (size_t r = 0; r < nr; ++r) {
        if (M.rarea2[r] <= 0) continue;
        const Seg& e = M.E[leftE[r]];
        i64 x = e.x1;
        i64 y2 = 2 * (i64)std::min(e.y1, e.y2) + 1;    // ray at y + 0.5 (doubled)
        i64 bestx = INT64_MIN; int best = -1;
        // scan cells westwards
        i64 G = M.grid.G;
        for (i64 xa = x; xa >= M.grid.x0 - G; xa -= G) {
            M.grid.query(xa - G, y2 / 2, xa, y2 / 2 + 1, [&](int k) {
                const Seg& f = M.E[k];
                if (f.x1 != f.x2 || f.x1 >= x) return;
                i64 lo = 2 * (i64)std::min(f.y1, f.y2), hi = 2 * (i64)std::max(f.y1, f.y2);
                if (!(lo < y2 && y2 < hi)) return;
                if (f.x1 > bestx) { bestx = f.x1; best = k; }
            });
            if (best >= 0 && bestx >= xa - G) break;
        }
        if (best >= 0) uf.u((int)r, M.ering[best]);
    }
    M.rcomp.resize(nr);
    std::vector<int> cid(nr, -1);
    M.ncomp = 0;
    for (size_t r = 0; r < nr; ++r) {
        int root = uf.f((int)r);
        if (cid[root] < 0) cid[root] = M.ncomp++;
        M.rcomp[r] = cid[root];
    }
    M.ccomplete.assign(M.ncomp, 1); M.cbb.assign(M.ncomp, Box{INT32_MAX, INT32_MAX, INT32_MIN, INT32_MIN});
    M.carea2.assign(M.ncomp, 0); M.couter.assign(M.ncomp, -1);
    for (size_t r = 0; r < nr; ++r) {
        int c = M.rcomp[r];
        Box& b = M.cbb[c]; const Box& q = M.rbb[r];
        b.x1 = std::min(b.x1, q.x1); b.y1 = std::min(b.y1, q.y1); b.x2 = std::max(b.x2, q.x2); b.y2 = std::max(b.y2, q.y2);
        M.carea2[c] -= M.rarea2[r];
        if (M.rarea2[r] < 0) M.couter[c] = (int)r;
    }
    for (int c = 0; c < M.ncomp; ++c)
        if (M.cbb[c].y1 < W0 || M.cbb[c].y2 > W1) M.ccomplete[c] = 0;
}

// ------------------------------------------------------------------------------------------------
// pair search over one edge set (symmetric) or between two edge sets

static bool shielded(const std::vector<Seg>& E, const Grid& G, int ia, int ib, const Seg& a, const Seg& b, bool same_dir) {
    // side lines: antiparallel: a.end-b.start and b.end-a.start; parallel: a.start-b.start and a.end-b.end
    i64 p1x, p1y, q1x, q1y, p2x, p2y, q2x, q2y;
    if (!same_dir) { p1x = a.x2; p1y = a.y2; q1x = b.x1; q1y = b.y1; p2x = b.x2; p2y = b.y2; q2x = a.x1; q2y = a.y1; }
    else { p1x = a.x1; p1y = a.y1; q1x = b.x1; q1y = b.y1; p2x = a.x2; p2y = a.y2; q2x = b.x2; q2y = b.y2; }
    i64 xa = std::min(std::min(a.x1, a.x2), std::min(b.x1, b.x2)), xb = std::max(std::max(a.x1, a.x2), std::max(b.x1, b.x2));
    i64 ya = std::min(std::min(a.y1, a.y2), std::min(b.y1, b.y2)), yb = std::max(std::max(a.y1, a.y2), std::max(b.y1, b.y2));
    bool hit = false;
    const bool ah = a.y1 == a.y2 && a.x1 != a.x2, bh = b.y1 == b.y2 && b.x1 != b.x2;
    G.query(xa, ya, xb, yb, [&](int k) {
        if (hit || k == ia || k == ib) return;
        const Seg& e = E[k];
        {   // edges on the line of A or B never block
            bool eh = e.y1 == e.y2;
            if (eh == ah && (eh ? e.y1 == a.y1 : e.x1 == a.x1)) return;
            if (eh == bh && (eh ? e.y1 == b.y1 : e.x1 == b.x1)) return;
        }
        if (blocks(e, p1x, p1y, q1x, q1y, p2x, p2y, q2x, q2y)) hit = true;
    });
    return hit;
}

// ------------------------------------------------------------------------------------------------
// polygon splitting (SPEC 4.4; cut selection settled by probing, see SPEC "Clean-room findings")
struct Poly {
    std::vector<std::vector<Pt>> rings;   // [0] = outer (clockwise), others holes
    std::vector<Box> boxes;               // disjoint slab boxes
    Box bb;
    i64 area = 0;
    size_t nverts() const { size_t n = 0; for (auto& r : rings) n += r.size(); return n; }
};

static bool needs_split(const Poly& P) {
    if (P.rings.size() == 1 && P.rings[0].size() == 4) return false;
    if (P.nverts() > 16) return true;
    __int128 bba = (__int128)(P.bb.x2 - P.bb.x1) * (P.bb.y2 - P.bb.y1);
    return bba > (__int128)3 * P.area;
}

// polygons of a union of boxes
static void polys_of(const std::vector<Box>& bx, bool join, std::vector<Poly>& out) {
    if (bx.empty()) return;
    Merged M;
    build_merged(bx, INT64_MIN / 4, INT64_MAX / 4, join, true, 4096, M);
    std::vector<int> first(M.ncomp, -1);
    std::vector<Poly> ps(M.ncomp);
    for (size_t r = 0; r < M.rings.size(); ++r) {
        int c = M.rcomp[r];
        std::vector<Pt> ring = M.rings[r];
        bool hole = M.rarea2[r] > 0;
        ring_normalize(ring, hole);
        if (!hole) ps[c].rings.insert(ps[c].rings.begin(), std::move(ring));
        else ps[c].rings.push_back(std::move(ring));
    }
    for (int c = 0; c < M.ncomp; ++c) {
        Poly& P = ps[c];
        if (P.rings.empty() || ring_area2(P.rings[0]) >= 0) continue;
        P.bb = M.cbb[c];
        P.area = M.carea2[c] / 2;
        // holes sorted by their start point for a stable order
        if (P.rings.size() > 2)
            std::sort(P.rings.begin() + 1, P.rings.end(), [](const std::vector<Pt>& a, const std::vector<Pt>& b) {
                return a[0].x < b[0].x || (a[0].x == b[0].x && a[0].y > b[0].y); });
        std::vector<const std::vector<Pt>*> rr;
        for (auto& r : P.rings) rr.push_back(&r);
        rings_to_boxes(rr, P.boxes);
        out.push_back(std::move(P));
    }
}

// Cut selection, fitted to black-box observation of the reference splitter (SPEC "Clean-room
// findings"):
//  * candidates: per direction, the hull vertex coordinate strictly inside the bbox that is
//    closest to the bbox centre (first one in ring order on ties); hole vertices only when the hull
//    offers none;
//  * a bbox more than 3x wider than tall is cut vertically, more than 3x taller than wide
//    horizontally;
//  * otherwise the cut whose pieces have fewer vertices in total wins; ties cut horizontally.
static void split_rec(Poly&& P, bool join, std::vector<Poly>& out, int depth) {
    if (!needs_split(P) || depth > 80) { out.push_back(std::move(P)); return; }
    i64 sx = (i64)P.bb.x1 + P.bb.x2, sy = (i64)P.bb.y1 + P.bb.y2;
    bool hx = false, hy = false; i32 cx = 0, cy = 0; i64 bdx = INT64_MAX, bdy = INT64_MAX;
    for (size_t ri = 0; ri < P.rings.size() && !(ri > 0 && (hx || hy)); ++ri)
        for (auto& p : P.rings[ri]) {
            if (p.x > P.bb.x1 && p.x < P.bb.x2) { i64 dd = std::llabs(2 * (i64)p.x - sx); if (dd < bdx) { bdx = dd; cx = p.x; hx = true; } }
            if (p.y > P.bb.y1 && p.y < P.bb.y2) { i64 dd = std::llabs(2 * (i64)p.y - sy); if (dd < bdy) { bdy = dd; cy = p.y; hy = true; } }
        }
    if (!hx && !hy) { out.push_back(std::move(P)); return; }
    auto cut = [&](bool vert, i32 c, std::vector<Box>& A, std::vector<Box>& B) {
        for (auto& b : P.boxes) {
            if (vert) {
                if (b.x1 < c) A.push_back(Box{b.x1, b.y1, std::min(b.x2, c), b.y2});
                if (b.x2 > c) B.push_back(Box{std::max(b.x1, c), b.y1, b.x2, b.y2});
            } else {
                if (b.y1 < c) A.push_back(Box{b.x1, b.y1, b.x2, std::min(b.y2, c)});
                if (b.y2 > c) B.push_back(Box{b.x1, std::max(b.y1, c), b.x2, b.y2});
            }
        }
    };
    i64 W = (i64)P.bb.x2 - P.bb.x1, H = (i64)P.bb.y2 - P.bb.y1;
    bool vert;
    std::vector<Box> A, B;
    if (!hy) vert = true;
    else if (!hx) vert = false;
    else if (W > 3 * H) vert = true;
    else if (H > 3 * W) vert = false;
    else {
        // vertex count of each side = number of maximal boundary edges of its material
        std::vector<Box> vA, vB, hA, hB;
        cut(true, cx, vA, vB); cut(false, cy, hA, hB);
        std::vector<Seg> e;
        union_edges(vA, e); union_edges(vB, e);
        size_t nv = e.size(); e.clear();
        union_edges(hA, e); union_edges(hB, e);
        size_t nh = e.size();
        vert = nv < nh;
        if (vert) { A.swap(vA); B.swap(vB); } else { A.swap(hA); B.swap(hB); }
    }
    if (A.empty() && B.empty()) cut(vert, vert ? cx : cy, A, B);
    std::vector<Poly> parts;
    if (!A.empty()) polys_of(A, join, parts);
    if (!B.empty()) polys_of(B, join, parts);
    for (auto& q : parts) split_rec(std::move(q), join, out, depth + 1);
}

// ------------------------------------------------------------------------------------------------
// coverage helpers: subtract from [lo,hi] the intervals in cov (closed or open semantics)
static void subtract_intervals(i32 lo, i32 hi, std::vector<std::pair<i32, i32>>& cov, std::vector<std::pair<i32, i32>>& out) {
    out.clear();
    std::sort(cov.begin(), cov.end());
    i32 cur = lo;
    for (auto& c : cov) {
        if (c.second <= cur) continue;
        if (c.first >= hi) break;
        if (c.first > cur) out.push_back({cur, c.first});
        cur = std::max(cur, c.second);
        if (cur >= hi) break;
    }
    if (cur < hi) out.push_back({cur, hi});
}

// parts of edge a whose exterior side (just outside) is not covered by any of the boxes
template <class BoxIter>
static void exterior_uncovered(const AE& a, BoxIter begin, BoxIter end, std::vector<std::pair<i32, i32>>& out) {
    std::vector<std::pair<i32, i32>> cov;
    // exterior is at c - nrm * eps
    for (auto it = begin; it != end; ++it) {
        const Box& b = *it;
        if (a.h) {
            bool in = a.nrm > 0 ? (b.y1 < a.c && b.y2 >= a.c) : (b.y1 <= a.c && b.y2 > a.c);
            if (in && b.x2 > a.lo && b.x1 < a.hi) cov.push_back({b.x1, b.x2});
        } else {
            bool in = a.nrm > 0 ? (b.x1 < a.c && b.x2 >= a.c) : (b.x1 <= a.c && b.x2 > a.c);
            if (in && b.y2 > a.lo && b.y1 < a.hi) cov.push_back({b.y1, b.y2});
        }
    }
    subtract_intervals(a.lo, a.hi, cov, out);
}
// parts of edge a whose interior side is covered by the boxes
template <class BoxIter>
static void interior_covered(const AE& a, BoxIter begin, BoxIter end, std::vector<std::pair<i32, i32>>& cov) {
    cov.clear();
    for (auto it = begin; it != end; ++it) {
        const Box& b = *it;
        if (a.h) {
            bool in = a.nrm > 0 ? (b.y1 <= a.c && b.y2 > a.c) : (b.y1 < a.c && b.y2 >= a.c);
            if (in && b.x2 > a.lo && b.x1 < a.hi) cov.push_back({std::max(b.x1, a.lo), std::min(b.x2, a.hi)});
        } else {
            bool in = a.nrm > 0 ? (b.x1 <= a.c && b.x2 > a.c) : (b.x1 < a.c && b.x2 >= a.c);
            if (in && b.y2 > a.lo && b.y1 < a.hi) cov.push_back({std::max(b.y1, a.lo), std::min(b.y2, a.hi)});
        }
    }
    std::sort(cov.begin(), cov.end());
    std::vector<std::pair<i32, i32>> m;
    for (auto& c : cov) { if (!m.empty() && c.first <= m.back().second) m.back().second = std::max(m.back().second, c.second); else m.push_back(c); }
    cov.swap(m);
}

static void ring_edges(const std::vector<Pt>& r, std::vector<Seg>& out) {
    size_t n = r.size();
    for (size_t i = 0; i < n; ++i) out.push_back(Seg{r[i].x, r[i].y, r[(i + 1) % n].x, r[(i + 1) % n].y});
}


// ------------------------------------------------------------------------------------------------
// raw-shape space (SPEC 4.2). A "shape" is a polygon given by edges and material boxes.
struct RShape { std::vector<Seg> edges; std::vector<Box> boxes; Box bb; int owner = -1; bool owner_complete = true; };

static void space_shapes(const std::vector<RShape>& S, const Merged& MW, const Window& w, i64 d, bool as_poly, double dbu,
                         std::vector<Marker>& out, bool& unresolved) {
    size_t n = S.size();
    // grid over shape bboxes
    std::vector<Seg> bbsegs(n);
    for (size_t i = 0; i < n; ++i) bbsegs[i] = Seg{S[i].bb.x1, S[i].bb.y1, S[i].bb.x2, S[i].bb.y2};
    Grid SG; SG.build(bbsegs, std::max<i64>(4 * d, 2000));
    std::vector<char> iso(n, 1);
    Stamp st; st.init(n);
    for (size_t i = 0; i < n; ++i) {
        st.next();
        SG.query(S[i].bb.x1, S[i].bb.y1, S[i].bb.x2, S[i].bb.y2, [&](int j) {
            if (!st.test_set(j) || (size_t)j == i || !iso[i]) return;
            if (!box_touch(S[i].bb, S[j].bb)) return;
            for (auto& a : S[i].boxes) for (auto& b : S[j].boxes) if (box_touch(a, b)) { iso[i] = 0; return; }
        });
    }
    auto emit = [&](const Seg& a, const Seg& b, i64 g, bool piece_of_incomplete) {
        Marker m = make_pair(a, b, g * dbu);
        if (as_poly) {
            Marker p = make_poly(m.bb, 0);
            // keep the quadrilateral in e[] for de-duplication
            p.e[0] = a.x1; p.e[1] = a.y1; p.e[2] = a.x2; p.e[3] = a.y2; p.e[4] = b.x1; p.e[5] = b.y1; p.e[6] = b.x2; p.e[7] = b.y2;
            m = p;
        }
        if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) return;
        if (m.bb.y2 > w.W1 - d - 2 || piece_of_incomplete) unresolved = true;
        out.push_back(m);
    };
    // fast path: edges of isolated shapes are merged edges. A shape that crosses the window border
    // is clipped there, so a merged edge belongs to an isolated shape when it lies on one of its
    // edges (same line and interior side), not only when it equals it.
    {
        auto ek = [](const AE& a) { return ((uint64_t)(uint32_t)a.c << 3) | ((uint64_t)a.h << 1) | (uint64_t)(a.nrm > 0); };
        std::unordered_map<uint64_t, std::vector<std::pair<i32, i32>>> onLine;
        for (size_t i = 0; i < n; ++i) {
            if (!iso[i]) continue;
            for (auto& e : S[i].edges) { AE a = toAE(e); onLine[ek(a)].push_back({a.lo, a.hi}); }
        }
        auto isIso = [&](const Seg& e) {
            AE a = toAE(e);
            auto it = onLine.find(ek(a));
            if (it == onLine.end()) return false;
            for (auto& f : it->second) if (f.first <= a.lo && a.hi <= f.second) return true;
            return false;
        };
        const std::vector<Seg>& E = MW.E;
        std::vector<char> mark(E.size(), 0);
        for (size_t k = 0; k < E.size(); ++k) mark[k] = isIso(E[k]);
        Stamp s2; s2.init(E.size());
        for (size_t i = 0; i < E.size(); ++i) {
            AE A = toAE(E[i]);
            s2.next();
            Seg a0 = E[i];
            MW.grid.query(std::min(a0.x1, a0.x2) - d, std::min(a0.y1, a0.y2) - d, std::max(a0.x1, a0.x2) + d, std::max(a0.y1, a0.y2) + d, [&](int j) {
                if ((size_t)j <= i || !s2.test_set(j)) return;
                if (!mark[i] && !mark[j]) return;
                AE B = toAE(E[j]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, d, M_SPACE, false, alo, ahi, blo, bhi, &g)) return;
                Seg sa = toSeg(A, alo, ahi), sb = toSeg(B, blo, bhi);
                if (shielded(E, MW.grid, (int)i, j, sa, sb, false)) return;
                emit(sa, sb, g, false);
            });
        }
    }
    // cluster path
    std::vector<int> nb;
    for (size_t i = 0; i < n; ++i) {
        if (iso[i]) continue;
        const RShape& s = S[i];
        nb.clear();
        st.next();
        SG.query((i64)s.bb.x1 - d, (i64)s.bb.y1 - d, (i64)s.bb.x2 + d, (i64)s.bb.y2 + d, [&](int j) {
            if ((size_t)j == i || !st.test_set(j)) return;
            const Box& b = S[j].bb;
            if ((i64)b.x2 < (i64)s.bb.x1 - d || (i64)b.x1 > (i64)s.bb.x2 + d || (i64)b.y2 < (i64)s.bb.y1 - d || (i64)b.y1 > (i64)s.bb.y2 + d) return;
            nb.push_back(j);
        });
        std::vector<Box> nbx;
        for (int j : nb) nbx.insert(nbx.end(), S[j].boxes.begin(), S[j].boxes.end());
        std::vector<Seg> OE;
        union_edges(nbx, OE);
        // S pieces and O pieces (on the outline of S u N)
        std::vector<Seg> P;      // all pieces
        std::vector<char> own;   // piece belongs to S
        std::vector<std::pair<i32, i32>> parts;
        for (auto& e : s.edges) {
            AE a = toAE(e);
            exterior_uncovered(a, nbx.begin(), nbx.end(), parts);
            for (auto& p : parts) { P.push_back(toSeg(a, p.first, p.second)); own.push_back(1); }
        }
        size_t nS = P.size();
        if (nS == 0) continue;
        for (auto& e : OE) {
            AE a = toAE(e);
            // only edges near S matter
            i64 ex1 = std::min(e.x1, e.x2), ex2 = std::max(e.x1, e.x2), ey1 = std::min(e.y1, e.y2), ey2 = std::max(e.y1, e.y2);
            if (ex2 < (i64)s.bb.x1 - d || ex1 > (i64)s.bb.x2 + d || ey2 < (i64)s.bb.y1 - d || ey1 > (i64)s.bb.y2 + d) continue;
            exterior_uncovered(a, s.boxes.begin(), s.boxes.end(), parts);
            for (auto& p : parts) { P.push_back(toSeg(a, p.first, p.second)); own.push_back(0); }
        }
        Grid PG; PG.build(P, std::max<i64>(2 * d, 1000));
        Stamp ps; ps.init(P.size());
        for (size_t a = 0; a < nS; ++a) {
            AE A = toAE(P[a]);
            const Seg& a0 = P[a];
            ps.next();
            PG.query(std::min(a0.x1, a0.x2) - d, std::min(a0.y1, a0.y2) - d, std::max(a0.x1, a0.x2) + d, std::max(a0.y1, a0.y2) + d, [&](int bi) {
                size_t b = (size_t)bi;
                if (!ps.test_set(bi)) return;
                if (b == a || (b < nS && b < a)) return;
                AE B = toAE(P[b]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, d, M_SPACE, false, alo, ahi, blo, bhi, &g)) return;
                Seg sa = toSeg(A, alo, ahi), sb = toSeg(B, blo, bhi);
                if (shielded(P, PG, (int)a, (int)b, sa, sb, false)) return;
                emit(sa, sb, g, !s.owner_complete);
            });
        }
    }
}

// ------------------------------------------------------------------------------------------------
// shapes of a layer meeting a window, as RShapes (raw)
static void raw_shapes(const LayerIndex& X, const std::vector<uint32_t>& ids, std::vector<RShape>& S) {
    S.clear();
    S.reserve(ids.size());
    for (uint32_t id : ids) {
        RShape r;
        if (id < X.nb) {
            const Box& b = X.L->boxes[id];
            r.bb = b; r.boxes.push_back(b);
            std::vector<Pt> ring{{b.x1, b.y1}, {b.x1, b.y2}, {b.x2, b.y2}, {b.x2, b.y1}};
            ring_edges(ring, r.edges);
        } else {
            const auto& ring = X.ring[id - X.nb];
            if (ring.empty()) continue;
            r.bb = X.pbb[id - X.nb]; r.boxes = X.pboxes[id - X.nb];
            ring_edges(ring, r.edges);
        }
        S.push_back(std::move(r));
    }
}

// base halo: a window is redone with a doubled halo while it has unresolved geometry, so this only
// sets the first try (2 um resolves every band of the test designs; 8 um cost 1.6x in time and memory)
static const i64 kHalo = 2000;

}  // namespace

// =================================================================================================
// checks

void check_width(const CheckEnv& env, const Layer& L, int32_t d, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo + 2 * d, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        Merged M;
        build_merged(bx, w.W0, w.W1, true, true, std::max<i64>(4 * d, 2000), M);
        bool ok = true;
        const auto& E = M.E;
        Stamp s; s.init(E.size());
        for (size_t i = 0; i < E.size(); ++i) {
            AE A = toAE(E[i]);
            s.next();
            const Seg& a0 = E[i];
            M.grid.query(std::min(a0.x1, a0.x2) - d, std::min(a0.y1, a0.y2) - d, std::max(a0.x1, a0.x2) + d, std::max(a0.y1, a0.y2) + d, [&](int j) {
                if ((size_t)j <= i || !s.test_set(j)) return;
                AE B = toAE(E[j]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, d, M_WIDTH, false, alo, ahi, blo, bhi, &g)) return;
                int ca = M.rcomp[M.ering[i]], cb = M.rcomp[M.ering[j]];
                Seg sa = toSeg(A, alo, ahi), sb = toSeg(B, blo, bhi);
                Marker m = make_pair(sa, sb, g * env.dbu);
                if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) return;
                if (ca != cb) {
                    if (!M.ccomplete[ca] && !M.ccomplete[cb]) ok = false;
                    return;
                }
                if (shielded(E, M.grid, (int)i, j, sa, sb, false)) return;
                if (m.bb.y2 > w.W1 - d - 2) ok = false;
                o.push_back(m);
            });
        }
        dedupe_pairs(o);
        return ok;
    }, res, "width");
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

void check_space(const CheckEnv& env, const Layer& L, int32_t d, bool merged_then_split, bool as_polygons, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo + 2 * d, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        Merged M;
        double tq0 = now_s();
        build_merged(bx, w.W0, w.W1, true, merged_then_split, std::max<i64>(4 * d, 2000), M);
        double tq1 = now_s();
        std::vector<RShape> S;
        bool unresolved = false;
        if (!merged_then_split) {
            raw_shapes(*X, ids, S);
        } else {
            // merged polygons; split the ones that need it
            std::vector<Poly> polys;
            std::vector<std::vector<int>> cr(M.ncomp);
            for (size_t r = 0; r < M.rings.size(); ++r) cr[M.rcomp[r]].push_back((int)r);
            for (int c = 0; c < M.ncomp; ++c) {
                Poly P;
                for (int r : cr[c]) {
                    std::vector<Pt> ring = M.rings[r];
                    bool hole = M.rarea2[r] > 0;
                    ring_normalize(ring, hole);
                    if (!hole) P.rings.insert(P.rings.begin(), std::move(ring)); else P.rings.push_back(std::move(ring));
                }
                if (P.rings.empty() || ring_area2(P.rings[0]) >= 0) continue;
                if (P.rings.size() > 2)
                    std::sort(P.rings.begin() + 1, P.rings.end(), [](const std::vector<Pt>& a, const std::vector<Pt>& b) {
                        return a[0].x < b[0].x || (a[0].x == b[0].x && a[0].y > b[0].y); });
                P.bb = M.cbb[c]; P.area = M.carea2[c] / 2;
                std::vector<const std::vector<Pt>*> rr;
                for (auto& r : P.rings) rr.push_back(&r);
                rings_to_boxes(rr, P.boxes);
                bool complete = M.ccomplete[c];
                if (needs_split(P)) {
                    std::vector<Poly> parts;
                    if (g_debug) { std::lock_guard<std::mutex> lk(g_idx_mu); g_tm[4] += 1; g_tm[5] += P.nverts(); }
                    split_rec(std::move(P), true, parts, 0);
                    for (auto& q : parts) {
                        RShape r; r.bb = q.bb; r.boxes = q.boxes; r.owner = c; r.owner_complete = complete;
                        for (auto& ring : q.rings) ring_edges(ring, r.edges);
                        S.push_back(std::move(r));
                    }
                } else {
                    RShape r; r.bb = P.bb; r.boxes = P.boxes; r.owner = c; r.owner_complete = complete;
                    for (auto& ring : P.rings) ring_edges(ring, r.edges);
                    S.push_back(std::move(r));
                }
            }
        }
        double tq2 = now_s();
        space_shapes(S, M, w, d, as_polygons, env.dbu, o, unresolved);
        if (g_debug) { std::lock_guard<std::mutex> lk(g_idx_mu); g_tm[0] += tq1 - tq0; g_tm[1] += tq2 - tq1; g_tm[2] += now_s() - tq2; g_tm[3] += S.size(); }
        dedupe_pairs(o);
        return !unresolved;
    }, res, merged_then_split ? "space_split" : "space_raw");
    if (g_debug) { fprintf(stderr, "  space phases: merge %.2f split %.2f pairs %.2f shapes %.0f (thread-sum) nsplit %.0f verts %.0f\n", g_tm[0], g_tm[1], g_tm[2], g_tm[3], g_tm[4], g_tm[5]); memset(g_tm, 0, sizeof g_tm); }
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

void check_huge_space(const CheckEnv& env, const Layer& L, int32_t half, int32_t grid, int32_t d_nonhuge, int32_t d_huge,
                      std::vector<Marker>* out_nonhuge, std::vector<Marker>* out_huge) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> rn, rh;
    i64 dmax = std::max(d_nonhuge, d_huge);
    i64 margin = 2 * (i64)half + dmax + 4;
    std::mutex mu;
    run_bands(env, *X, kHalo + 2 * (i64)half + 2 * dmax, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        Merged M;
        build_merged(bx, w.W0, w.W1, true, true, std::max<i64>(4 * dmax, 2000), M);
        bool ok = true;
        // components that may contain a (2 half) x (2 half) square
        std::vector<Box> opened;
        {
            std::vector<Seg> cbs;
            for (int c = 0; c < M.ncomp; ++c) {
                const Box& b = M.cbb[c];
                if ((i64)b.x2 - b.x1 > 2 * (i64)half && (i64)b.y2 - b.y1 > 2 * (i64)half) cbs.push_back(Seg{b.x1, b.y1, b.x2, b.y2});
            }
            if (!cbs.empty()) {
                std::vector<Seg> bsegs(bx.size());
                for (size_t i = 0; i < bx.size(); ++i) bsegs[i] = Seg{bx[i].x1, bx[i].y1, bx[i].x2, bx[i].y2};
                Grid BG; BG.build(bsegs, 8000);
                for (auto& cb : cbs) {
                    std::vector<Box> sub;
                    BG.query(cb.x1, cb.y1, cb.x2, cb.y2, [&](int k) {
                        const Box& b = bx[k];
                        if (b.x2 > cb.x1 && b.x1 < cb.x2 && b.y2 > cb.y1 && b.y1 < cb.y2) sub.push_back(b);
                    });
                    std::sort(sub.begin(), sub.end(), [](const Box& a, const Box& b) { return std::tie(a.x1, a.y1, a.x2, a.y2) < std::tie(b.x1, b.y1, b.x2, b.y2); });
                    sub.erase(std::unique(sub.begin(), sub.end(), [](const Box& a, const Box& b) { return a.x1 == b.x1 && a.y1 == b.y1 && a.x2 == b.x2 && a.y2 == b.y2; }), sub.end());
                    // erosion along x: horizontal slabs, maximal runs shrunk by half
                    std::vector<Box> ex;
                    {
                        std::vector<i32> ys;
                        for (auto& b : sub) { ys.push_back(b.y1); ys.push_back(b.y2); }
                        std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
                        std::vector<std::pair<i32, i32>> iv;
                        // active list by sweep
                        std::vector<int> byy1(sub.size());
                        for (size_t i = 0; i < sub.size(); ++i) byy1[i] = (int)i;
                        std::sort(byy1.begin(), byy1.end(), [&](int a, int b) { return sub[a].y1 < sub[b].y1; });
                        std::vector<int> act; size_t pi = 0;
                        for (size_t k = 0; k + 1 < ys.size(); ++k) {
                            i32 ya = ys[k], yb = ys[k + 1];
                            while (pi < byy1.size() && sub[byy1[pi]].y1 <= ya) act.push_back(byy1[pi++]);
                            iv.clear();
                            std::vector<int> keep;
                            for (int a : act) if (sub[a].y2 > ya) { keep.push_back(a); if (sub[a].y1 <= ya && sub[a].y2 >= yb) iv.push_back({sub[a].x1, sub[a].x2}); }
                            act.swap(keep);
                            std::sort(iv.begin(), iv.end());
                            i32 s0 = 0, s1 = 0; bool have = false;
                            auto flush = [&]() { if (have && (i64)s1 - s0 > 2 * (i64)half) ex.push_back(Box{s0 + half, ya, s1 - half, yb}); };
                            for (auto& v : iv) {
                                if (have && v.first <= s1) s1 = std::max(s1, v.second);
                                else { flush(); s0 = v.first; s1 = v.second; have = true; }
                            }
                            flush();
                        }
                    }
                    // erosion along y: vertical slabs of ex, maximal runs shrunk by half
                    std::vector<Box> ey;
                    {
                        std::vector<i32> xs;
                        for (auto& b : ex) { xs.push_back(b.x1); xs.push_back(b.x2); }
                        std::sort(xs.begin(), xs.end()); xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
                        std::vector<int> byx1(ex.size());
                        for (size_t i = 0; i < ex.size(); ++i) byx1[i] = (int)i;
                        std::sort(byx1.begin(), byx1.end(), [&](int a, int b) { return ex[a].x1 < ex[b].x1; });
                        std::vector<int> act; size_t pi = 0;
                        std::vector<std::pair<i32, i32>> iv;
                        for (size_t k = 0; k + 1 < xs.size(); ++k) {
                            i32 xa = xs[k], xb = xs[k + 1];
                            while (pi < byx1.size() && ex[byx1[pi]].x1 <= xa) act.push_back(byx1[pi++]);
                            iv.clear();
                            std::vector<int> keep;
                            for (int a : act) if (ex[a].x2 > xa) { keep.push_back(a); if (ex[a].x1 <= xa && ex[a].x2 >= xb) iv.push_back({ex[a].y1, ex[a].y2}); }
                            act.swap(keep);
                            std::sort(iv.begin(), iv.end());
                            i32 s0 = 0, s1 = 0; bool have = false;
                            auto flush = [&]() { if (have && (i64)s1 - s0 > 2 * (i64)half) ey.push_back(Box{xa, s0 + half, xb, s1 - half}); };
                            for (auto& v : iv) {
                                if (have && v.first <= s1) s1 = std::max(s1, v.second);
                                else { flush(); s0 = v.first; s1 = v.second; have = true; }
                            }
                            flush();
                        }
                    }
                    for (auto& b : ey) {
                        auto snap = [&](i64 v) -> i32 {
                            if (grid <= 1) return (i32)v;
                            i64 q = v >= 0 ? (v + grid / 2) / grid : -((-v + grid / 2) / grid);
                            return (i32)(q * grid);
                        };
                        Box o2{snap((i64)b.x1 - half), snap((i64)b.y1 - half), snap((i64)b.x2 + half), snap((i64)b.y2 + half)};
                        if (o2.x2 > o2.x1 && o2.y2 > o2.y1) opened.push_back(o2);
                    }
                }
            }
        }
        // classify the merged edges into huge and non-huge pieces
        std::vector<Seg> pieces; std::vector<char> isHuge;
        {
            std::vector<Seg> osegs(opened.size());
            for (size_t i = 0; i < opened.size(); ++i) osegs[i] = Seg{opened[i].x1, opened[i].y1, opened[i].x2, opened[i].y2};
            Grid OG; OG.build(osegs, 8000);
            std::vector<Box> near;
            std::vector<std::pair<i32, i32>> cov;
            for (auto& e : M.E) {
                AE a = toAE(e);
                near.clear();
                if (!opened.empty())
                    OG.query(std::min(e.x1, e.x2) - 1, std::min(e.y1, e.y2) - 1, std::max(e.x1, e.x2) + 1, std::max(e.y1, e.y2) + 1,
                             [&](int k) { near.push_back(opened[k]); });
                std::sort(near.begin(), near.end(), [](const Box& p, const Box& q) { return std::tie(p.x1, p.y1, p.x2, p.y2) < std::tie(q.x1, q.y1, q.x2, q.y2); });
                near.erase(std::unique(near.begin(), near.end(), [](const Box& p, const Box& q) { return p.x1 == q.x1 && p.y1 == q.y1 && p.x2 == q.x2 && p.y2 == q.y2; }), near.end());
                interior_covered(a, near.begin(), near.end(), cov);
                i32 cur = a.lo;
                for (auto& c : cov) {
                    if (c.first > cur) { pieces.push_back(toSeg(a, cur, c.first)); isHuge.push_back(0); }
                    pieces.push_back(toSeg(a, c.first, c.second)); isHuge.push_back(1);
                    cur = c.second;
                }
                if (cur < a.hi) { pieces.push_back(toSeg(a, cur, a.hi)); isHuge.push_back(0); }
            }
        }
        Grid PG; PG.build(pieces, std::max<i64>(4 * dmax, 2000));
        Stamp s; s.init(pieces.size());
        std::vector<Marker> on, oh;
        for (size_t i = 0; i < pieces.size(); ++i) {
            AE A = toAE(pieces[i]);
            s.next();
            const Seg& a0 = pieces[i];
            PG.query(std::min(a0.x1, a0.x2) - dmax, std::min(a0.y1, a0.y2) - dmax, std::max(a0.x1, a0.x2) + dmax, std::max(a0.y1, a0.y2) + dmax, [&](int j) {
                if ((size_t)j <= i || !s.test_set(j)) return;
                bool hh = isHuge[i] || isHuge[j];
                i64 dd = hh ? d_huge : d_nonhuge;
                if (hh && !out_huge) return;
                if (!hh && !out_nonhuge) return;
                AE B = toAE(pieces[j]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, dd, M_SPACE, false, alo, ahi, blo, bhi, &g)) return;
                Seg sa = toSeg(A, alo, ahi), sb = toSeg(B, blo, bhi);
                // huge edge first
                Marker m = (isHuge[j] && !isHuge[i]) ? make_pair(sb, sa, g * env.dbu) : make_pair(sa, sb, g * env.dbu);
                if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) return;
                if (m.bb.y2 > w.W1 - margin) ok = false;
                (hh ? oh : on).push_back(m);
            });
        }
        dedupe_pairs(on); dedupe_pairs(oh);
        {
            std::lock_guard<std::mutex> lk(mu);
            (void)o;
        }
        // pack: tag huge markers by value sign (restored below)
        for (auto& m : on) o.push_back(m);
        for (auto& m : oh) { Marker q = m; q.value = -1.0 - q.value; o.push_back(q); }
        return ok;
    }, rn, "huge_space");
    for (auto& m : rn) {
        if (m.value < 0) { Marker q = m; q.value = -1.0 - q.value; rh.push_back(q); }
    }
    std::vector<Marker> nn;
    for (auto& m : rn) if (m.value >= 0) nn.push_back(m);
    dedupe_pairs(nn); dedupe_pairs(rh);
    if (out_nonhuge) out_nonhuge->insert(out_nonhuge->end(), nn.begin(), nn.end());
    if (out_huge) out_huge->insert(out_huge->end(), rh.begin(), rh.end());
}

// ------------------------------------------------------------------------------------------------
// two-layer checks: the inner layer drives the bands; the outer layer is gathered per window
namespace {
// outer material of a window around the inner shapes
static void outer_window(const LayerIndex& O, const Window& w, i64 d, std::vector<Box>& bx) {
    Window w2 = w; w2.W0 = w.W0 - d - 2; w2.W1 = w.W1 + d + 2;
    std::vector<uint32_t> ids;
    window_material(O, w2, ids, bx);
}
}  // namespace

namespace {
// Enclosure geometry of a window (settled by probing, see SPEC "Clean-room findings"):
//  * inner (cut) layer: merged; its edges IE carry the merged component they bound;
//  * outer layer: every shape contributes its own edges minus the parts whose exterior side is
//    covered by another outer shape (collinear edges of different shapes are not joined);
//  * a pair is checked only when the inner polygon touches or overlaps the merged outer polygon
//    of the outer piece.
struct EnclGeom {
    std::vector<Box> ibx; std::vector<int> ibc;          // inner material boxes, component
    std::vector<Seg> IE; std::vector<int> iec;           // inner merged edges, component
    Grid IG;
    std::vector<Seg> P; std::vector<int> pc;             // outer pieces, outer component
    std::unordered_set<uint64_t> inter;                  // (inner comp, outer comp)
    bool interacts(int ic, int oc) const { return inter.count(((uint64_t)(uint32_t)ic << 32) | (uint32_t)oc) > 0; }
};

static void touch_components(const std::vector<Box>& B, std::vector<int>& comp) {
    UF uf; uf.init((int)B.size());
    std::vector<Seg> bs(B.size());
    for (size_t i = 0; i < B.size(); ++i) bs[i] = Seg{B[i].x1, B[i].y1, B[i].x2, B[i].y2};
    Grid G; G.build(bs, 4000);
    for (size_t i = 0; i < B.size(); ++i)
        G.query(B[i].x1, B[i].y1, B[i].x2, B[i].y2, [&](int j) { if ((size_t)j > i && box_touch(B[i], B[j])) uf.u((int)i, j); });
    comp.resize(B.size());
    for (size_t i = 0; i < B.size(); ++i) comp[i] = uf.f((int)i);
}

static bool build_encl(const LayerIndex& XI, const LayerIndex& O, const Window& w, i64 d, EnclGeom& G) {
    std::vector<uint32_t> ids;
    window_material(XI, w, ids, G.ibx);
    if (G.ibx.empty()) return false;
    touch_components(G.ibx, G.ibc);
    union_edges(G.ibx, G.IE);
    {
        std::vector<Seg> bs(G.ibx.size());
        for (size_t i = 0; i < G.ibx.size(); ++i) bs[i] = Seg{G.ibx[i].x1, G.ibx[i].y1, G.ibx[i].x2, G.ibx[i].y2};
        Grid BG; BG.build(bs, 4000);
        G.iec.assign(G.IE.size(), -1);
        for (size_t k = 0; k < G.IE.size(); ++k) {
            AE a = toAE(G.IE[k]);
            // a point just inside the first unit of the edge (doubled coordinates)
            i64 u2 = 2 * (i64)a.lo + 1, v2 = 2 * (i64)a.c + a.nrm;
            i64 px2 = a.h ? u2 : v2, py2 = a.h ? v2 : u2;
            BG.query(px2 / 2 - 1, py2 / 2 - 1, px2 / 2 + 1, py2 / 2 + 1, [&](int j) {
                const Box& b = G.ibx[j];
                if (2 * (i64)b.x1 < px2 && px2 < 2 * (i64)b.x2 && 2 * (i64)b.y1 < py2 && py2 < 2 * (i64)b.y2) G.iec[k] = G.ibc[j];
            });
        }
    }
    G.IG.build(G.IE, std::max<i64>(4 * d, 2000));
    // outer shapes
    O.gather(w.W0 - d - 2, w.W1 + d + 2, ids);
    std::vector<RShape> S;
    raw_shapes(O, ids, S);
    size_t n = S.size();
    std::vector<Seg> bbs(n);
    for (size_t i = 0; i < n; ++i) bbs[i] = Seg{S[i].bb.x1, S[i].bb.y1, S[i].bb.x2, S[i].bb.y2};
    Grid SG; SG.build(bbs, std::max<i64>(4 * d, 4000));
    UF uf; uf.init((int)n);
    for (size_t i = 0; i < n; ++i)
        SG.query(S[i].bb.x1, S[i].bb.y1, S[i].bb.x2, S[i].bb.y2, [&](int j) {
            if ((size_t)j <= i || uf.f((int)i) == uf.f(j) || !box_touch(S[i].bb, S[j].bb)) return;
            for (auto& a : S[i].boxes) for (auto& b : S[j].boxes) if (box_touch(a, b)) { uf.u((int)i, j); return; }
        });
    // interactions: inner material box overlapping an outer shape
    for (size_t k = 0; k < G.ibx.size(); ++k) {
        const Box& ib = G.ibx[k];
        SG.query(ib.x1, ib.y1, ib.x2, ib.y2, [&](int j) {
            if (!box_touch(S[j].bb, ib)) return;
            for (auto& b : S[j].boxes) if (box_touch(b, ib)) { G.inter.insert(((uint64_t)(uint32_t)G.ibc[k] << 32) | (uint32_t)uf.f(j)); return; }
        });
    }
    Stamp st; st.init(n);
    std::vector<Box> nbx;
    std::vector<std::pair<i32, i32>> parts;
    for (size_t i = 0; i < n; ++i) {
        const RShape& sh = S[i];
        bool nearInner = false;
        G.IG.query((i64)sh.bb.x1 - d, (i64)sh.bb.y1 - d, (i64)sh.bb.x2 + d, (i64)sh.bb.y2 + d, [&](int) { nearInner = true; });
        if (!nearInner) continue;
        int oc = uf.f((int)i);
        nbx.clear();
        st.next();
        SG.query(sh.bb.x1, sh.bb.y1, sh.bb.x2, sh.bb.y2, [&](int j) {
            if ((size_t)j == i || !st.test_set(j)) return;
            if (!box_touch(S[j].bb, sh.bb)) return;
            nbx.insert(nbx.end(), S[j].boxes.begin(), S[j].boxes.end());
        });
        for (auto& e : sh.edges) {
            AE a = toAE(e);
            if (nbx.empty()) { G.P.push_back(e); G.pc.push_back(oc); continue; }
            exterior_uncovered(a, nbx.begin(), nbx.end(), parts);
            for (auto& q : parts) { G.P.push_back(toSeg(a, q.first, q.second)); G.pc.push_back(oc); }
        }
    }
    return true;
}
}  // namespace

void check_enclosure(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t d, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto XI = index_of(inner);
    auto XO = index_of(outer);
    if (XO->empty()) return;
    std::vector<Marker> res;
    run_bands(env, *XI, kHalo + 2 * d, [&](const Window& w, std::vector<Marker>& o) {
        EnclGeom G;
        if (!build_encl(*XI, *XO, w, d, G)) return true;
        bool ok = true;
        // blockers for shielding: outer pieces then inner edges
        std::vector<Seg> CE(G.P);
        CE.insert(CE.end(), G.IE.begin(), G.IE.end());
        Grid CG; CG.build(CE, std::max<i64>(4 * d, 2000));
        const int nP = (int)G.P.size();
        Stamp s; s.init(G.IE.size());
        for (size_t pi = 0; pi < G.P.size(); ++pi) {
            const Seg& e = G.P[pi];
            AE A = toAE(e);
            s.next();
            G.IG.query(std::min(e.x1, e.x2) - d, std::min(e.y1, e.y2) - d, std::max(e.x1, e.x2) + d, std::max(e.y1, e.y2) + d, [&](int k) {
                if (!s.test_set(k)) return;
                AE B = toAE(G.IE[k]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, d, M_ENCL, false, alo, ahi, blo, bhi, &g)) return;
                if (!G.interacts(G.iec[k], G.pc[pi])) return;
                Seg sa = toSeg(A, alo, ahi), sb = toSeg(B, blo, bhi);
                if (shielded(CE, CG, (int)pi, nP + k, sa, sb, true)) return;
                Marker m = make_pair(sa, sb, g * env.dbu);
                if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) return;
                if (m.bb.y2 > w.W1 - d - 2 || m.bb.y1 < w.W0 + d + 2) ok = false;
                o.push_back(m);
            });
        }
        dedupe_pairs(o);
        return ok;
    }, res, "enclosure", 1200);
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

namespace {
// Exact-width parts of the merged edges (deck "drc(width == w)"): the parts of an edge in a width
// relation at w + 1 dbu, minus the parts in a width relation at w (fuzz-settled).
// out: (merged edge index, lo, hi)
struct EPart { int k; i32 lo, hi; };
static void exact_width_parts(const Merged& M, i64 w, std::vector<EPart>& out) {
    const auto& E = M.E;
    std::vector<std::vector<std::pair<i32, i32>>> P1(E.size()), P0(E.size());
    Stamp s; s.init(E.size());
    i64 d1 = w + 1;
    for (size_t i = 0; i < E.size(); ++i) {
        AE A = toAE(E[i]);
        s.next();
        const Seg& a0 = E[i];
        M.grid.query(std::min(a0.x1, a0.x2) - d1, std::min(a0.y1, a0.y2) - d1, std::max(a0.x1, a0.x2) + d1, std::max(a0.y1, a0.y2) + d1, [&](int j) {
            if ((size_t)j <= i || !s.test_set(j)) return;
            if (M.rcomp[M.ering[i]] != M.rcomp[M.ering[j]]) return;
            AE B = toAE(E[j]);
            for (int pass = 0; pass < 2; ++pass) {
                i64 d = pass ? w : d1;
                i32 alo, ahi, blo, bhi;
                if (!relate(A, B, d, M_WIDTH, false, alo, ahi, blo, bhi)) continue;
                if (shielded(E, M.grid, (int)i, j, toSeg(A, alo, ahi), toSeg(B, blo, bhi), false)) continue;
                auto& T = pass ? P0 : P1;
                T[i].push_back({alo, ahi}); T[j].push_back({blo, bhi});
            }
        });
    }
    std::vector<std::pair<i32, i32>> rem;
    for (size_t i = 0; i < E.size(); ++i) {
        if (P1[i].empty()) continue;
        std::sort(P1[i].begin(), P1[i].end());
        std::vector<std::pair<i32, i32>> m;
        for (auto& c : P1[i]) { if (!m.empty() && c.first <= m.back().second) m.back().second = std::max(m.back().second, c.second); else m.push_back(c); }
        for (auto& iv : m) {
            if (P0[i].empty()) { out.push_back({(int)i, iv.first, iv.second}); continue; }
            std::vector<std::pair<i32, i32>> cov = P0[i];
            subtract_intervals(iv.first, iv.second, cov, rem);
            for (auto& r : rem) out.push_back({(int)i, r.first, r.second});
        }
    }
}
}  // namespace

void check_enclosure_exact_width(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t w_, int32_t d,
                                 std::vector<Marker>& out) {
    // m1.edges.enclosing(rectVIA.drc(width == w), d, euclidian): merged outer edges, no shielding
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto XI = index_of(inner);
    auto XO = index_of(outer);
    if (XO->empty()) return;
    std::vector<Marker> res;
    run_bands(env, *XI, kHalo + 2 * d, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> ibx;
        window_material(*XI, w, ids, ibx);
        if (ibx.empty()) return true;
        Merged MI;
        build_merged(ibx, w.W0, w.W1, true, true, std::max<i64>(4 * (i64)w_, 2000), MI);
        std::vector<EPart> parts;
        exact_width_parts(MI, w_, parts);
        if (parts.empty()) return true;
        std::vector<Seg> IP;
        for (auto& p : parts) IP.push_back(toSeg(toAE(MI.E[p.k]), p.lo, p.hi));
        Grid IG; IG.build(IP, std::max<i64>(4 * d, 2000));
        std::vector<Box> obx;
        outer_window(*XO, w, d, obx);
        std::vector<Seg> OE;
        union_edges(obx, OE);
        bool ok = true;
        Stamp s; s.init(IP.size());
        for (auto& e : OE) {
            AE A = toAE(e);
            s.next();
            IG.query(std::min(e.x1, e.x2) - d, std::min(e.y1, e.y2) - d, std::max(e.x1, e.x2) + d, std::max(e.y1, e.y2) + d, [&](int k) {
                if (!s.test_set(k)) return;
                AE B = toAE(IP[k]);
                i32 alo, ahi, blo, bhi; i64 g;
                if (!relate(A, B, d, M_ENCL, false, alo, ahi, blo, bhi, &g)) return;
                Marker m = make_pair(toSeg(A, alo, ahi), toSeg(B, blo, bhi), g * env.dbu);
                if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) return;
                if (m.bb.y2 > w.W1 - d - 2 || m.bb.y1 < w.W0 + d + 2) ok = false;
                o.push_back(m);
            });
        }
        dedupe_pairs(o);
        return ok;
    }, res, "enclosure_exact_width", 1200);
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

void check_adjacent_enclosure(const CheckEnv& env, const Layer& outer, const Layer& inner, int32_t d, int32_t inner_exact_width,
                              bool outer_as_edges, std::vector<Marker>& out) {
    // e = outer.enclosing(cut, d, projection).second_edges; corners of e (perpendicular pieces
    // meeting at a convex vertex of the merged cut); output the merged cut polygons with a corner.
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto XI = index_of(inner);
    auto XO = index_of(outer);
    if (XO->empty()) return;
    std::vector<Marker> res;
    run_bands(env, *XI, kHalo + 2 * d, [&](const Window& w, std::vector<Marker>& o) {
        EnclGeom G;
        if (!build_encl(*XI, *XO, w, d, G)) return true;
        Merged MI;
        build_merged(G.ibx, w.W0, w.W1, true, true, std::max<i64>(4 * d, 2000), MI);
        // candidate inner edges (parts of merged edges)
        std::vector<EPart> parts;
        if (inner_exact_width > 0) exact_width_parts(MI, inner_exact_width, parts);
        else for (size_t k = 0; k < MI.E.size(); ++k) { AE a = toAE(MI.E[k]); parts.push_back({(int)k, a.lo, a.hi}); }
        std::vector<Seg> IP;
        for (auto& p : parts) IP.push_back(toSeg(toAE(MI.E[p.k]), p.lo, p.hi));
        Grid IG; IG.build(IP, std::max<i64>(4 * d, 2000));
        // outer edges
        std::vector<Seg> OE; std::vector<int> oc;
        if (outer_as_edges) {
            std::vector<Box> obx;
            outer_window(*XO, w, d, obx);
            union_edges(obx, OE);
            oc.assign(OE.size(), -1);
        } else { OE = G.P; oc = G.pc; }
        std::vector<Seg> CE;
        Grid CG;
        if (!outer_as_edges) {
            CE = OE; CE.insert(CE.end(), MI.E.begin(), MI.E.end());
            CG.build(CE, std::max<i64>(4 * d, 2000));
        }
        const int nO = (int)OE.size();
        // violating pieces per merged inner edge
        std::vector<std::vector<std::pair<i32, i32>>> vp(MI.E.size());
        Stamp s; s.init(IP.size());
        for (size_t oi = 0; oi < OE.size(); ++oi) {
            const Seg& e = OE[oi];
            AE A = toAE(e);
            s.next();
            IG.query(std::min(e.x1, e.x2) - d, std::min(e.y1, e.y2) - d, std::max(e.x1, e.x2) + d, std::max(e.y1, e.y2) + d, [&](int k) {
                if (!s.test_set(k)) return;
                AE B = toAE(IP[k]);
                i32 alo, ahi, blo, bhi;
                if (!relate(A, B, d, M_ENCL, true, alo, ahi, blo, bhi)) return;
                if (blo == bhi) return;   // a single-point projection never forms a corner (fuzz-settled)
                int pk = parts[k].k;
                if (!outer_as_edges) {
                    if (!G.interacts(G.iec[pk], oc[oi])) return;   // G.IE == MI.E (same sweep)
                    if (shielded(CE, CG, (int)oi, nO + pk, toSeg(A, alo, ahi), toSeg(B, blo, bhi), true)) return;
                }
                vp[pk].push_back({blo, bhi});
            });
        }
        // corners
        std::vector<char> flag(MI.ncomp, 0);
        auto covers = [&](int k, i32 x, i32 y) {
            AE a = toAE(MI.E[k]);
            i32 u = a.h ? x : y;
            for (auto& iv : vp[k]) if (iv.first <= u && u <= iv.second) return true;
            return false;
        };
        for (size_t k = 0; k < MI.E.size(); ++k) {
            if (vp[k].empty()) continue;
            int k2 = MI.enext[k];
            if (k2 < 0 || vp[k2].empty()) continue;
            const Seg &e1 = MI.E[k], &e2 = MI.E[k2];
            i64 cr = (i64)(e1.x2 - e1.x1) * (e2.y2 - e2.y1) - (i64)(e1.y2 - e1.y1) * (e2.x2 - e2.x1);
            if (cr >= 0) continue;   // convex vertices only (right turn on a clockwise ring)
            if (covers((int)k, e1.x2, e1.y2) && covers(k2, e1.x2, e1.y2)) flag[MI.rcomp[MI.ering[k]]] = 1;
        }
        bool ok = true;
        for (int c = 0; c < MI.ncomp; ++c) {
            if (!flag[c]) continue;
            const Box& b = MI.cbb[c];
            if (b.y1 < w.Y0 || b.y1 >= w.Y1) continue;
            if (!MI.ccomplete[c] || b.y2 > w.W1 - d - 2) ok = false;
            o.push_back(make_poly(b, 0));
        }
        return ok;
    }, res, "adjacent_enclosure", 1200);
    out.insert(out.end(), res.begin(), res.end());
}

void check_not_covered(const CheckEnv& env, const Layer& cut, const Layer& cover, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto XI = index_of(cut);
    auto XO = index_of(cover);
    std::vector<Marker> res;
    run_bands(env, *XI, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids;
        XI->gather(w.W0, w.W1, ids);
        if (ids.empty()) return true;
        bool ok = true;
        std::set<std::vector<i32>> seen;
        auto emit_poly = [&](const Poly& P) {
            if (P.bb.y1 < w.Y0 || P.bb.y1 >= w.Y1) return;
            std::vector<i32> key;
            for (auto& r : P.rings) { for (auto& p : r) { key.push_back(p.x); key.push_back(p.y); } key.push_back(INT32_MIN); }
            if (!seen.insert(key).second) return;
            o.push_back(make_poly(P.bb, 0));
        };
        auto shape_poly = [&](uint32_t id, Poly& P) {
            P.rings.clear(); P.boxes.clear();
            if (id < XI->nb) {
                const Box& b = XI->L->boxes[id];
                P.rings.push_back({{b.x1, b.y1}, {b.x1, b.y2}, {b.x2, b.y2}, {b.x2, b.y1}});
                P.boxes.push_back(b); P.bb = b; P.area = (i64)(b.x2 - b.x1) * (b.y2 - b.y1);
            } else {
                P.rings.push_back(XI->ring[id - XI->nb]);
                P.boxes = XI->pboxes[id - XI->nb]; P.bb = XI->pbb[id - XI->nb];
                P.area = -ring_area2(P.rings[0]) / 2;
            }
        };
        if (XO->empty()) {
            for (uint32_t id : ids) {
                if (id >= XI->nb && XI->ring[id - XI->nb].empty()) continue;
                Poly P; shape_poly(id, P); emit_poly(P);
            }
            return true;
        }
        std::vector<Box> cov;
        {
            std::vector<uint32_t> cids;
            Window w2 = w; w2.W0 = w.W0 - 2; w2.W1 = w.W1 + 2;
            XO->gather(w2.W0, w2.W1, cids);
            for (uint32_t id : cids) XO->boxes_of(id, [&](const Box& b) { cov.push_back(b); });
        }
        std::vector<Seg> csegs(cov.size());
        for (size_t i = 0; i < cov.size(); ++i) csegs[i] = Seg{cov[i].x1, cov[i].y1, cov[i].x2, cov[i].y2};
        Grid CG; CG.build(csegs, 4000);
        std::vector<uint32_t> over;
        for (uint32_t id : ids) {
            if (id >= XI->nb && XI->ring[id - XI->nb].empty()) continue;
            bool ov = false;
            Box bb = XI->bbox(id);
            CG.query(bb.x1, bb.y1, bb.x2, bb.y2, [&](int k) {
                if (ov) return;
                XI->boxes_of(id, [&](const Box& b) { if (box_overlap(b, cov[k])) ov = true; });
            });
            if (!ov) {
                Poly P; shape_poly(id, P);
                std::vector<Poly> parts;
                split_rec(std::move(P), false, parts, 0);
                for (auto& q : parts) emit_poly(q);
            } else over.push_back(id);
        }
        if (over.empty()) return true;
        // clusters of overlapping-cover cuts (touching), merged, minus the cover
        UF uf; uf.init((int)over.size());
        std::vector<Seg> osegs(over.size());
        for (size_t i = 0; i < over.size(); ++i) { Box b = XI->bbox(over[i]); osegs[i] = Seg{b.x1, b.y1, b.x2, b.y2}; }
        Grid OG; OG.build(osegs, 4000);
        for (size_t i = 0; i < over.size(); ++i) {
            Box b = XI->bbox(over[i]);
            OG.query(b.x1, b.y1, b.x2, b.y2, [&](int j) {
                if (j <= (int)i) return;
                Box c = XI->bbox(over[j]);
                if (box_touch(b, c)) uf.u((int)i, j);
            });
        }
        std::map<int, std::vector<int>> cl;
        for (size_t i = 0; i < over.size(); ++i) cl[uf.f((int)i)].push_back((int)i);
        for (auto& kv : cl) {
            std::vector<Box> A;
            Box cb{INT32_MAX, INT32_MAX, INT32_MIN, INT32_MIN};
            for (int i : kv.second) XI->boxes_of(over[i], [&](const Box& b) {
                A.push_back(b);
                cb.x1 = std::min(cb.x1, b.x1); cb.y1 = std::min(cb.y1, b.y1); cb.x2 = std::max(cb.x2, b.x2); cb.y2 = std::max(cb.y2, b.y2);
            });
            if (cb.y1 < w.W0 || cb.y2 > w.W1) { if (cb.y1 >= w.Y0 && cb.y1 < w.Y1) ok = false; }
            // A minus cover via slabs
            std::vector<Box> C;
            CG.query(cb.x1, cb.y1, cb.x2, cb.y2, [&](int k) { if (box_overlap(cov[k], cb)) C.push_back(cov[k]); });
            std::vector<i32> ys;
            for (auto& b : A) { ys.push_back(b.y1); ys.push_back(b.y2); }
            for (auto& b : C) { ys.push_back(std::max(b.y1, cb.y1)); ys.push_back(std::min(b.y2, cb.y2)); }
            std::sort(ys.begin(), ys.end()); ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
            std::vector<Box> D;
            std::vector<std::pair<i32, i32>> ia, ic, rem;
            for (size_t k = 0; k + 1 < ys.size(); ++k) {
                i32 ya = ys[k], yb = ys[k + 1];
                ia.clear(); ic.clear();
                for (auto& b : A) if (b.y1 <= ya && b.y2 >= yb) ia.push_back({b.x1, b.x2});
                if (ia.empty()) continue;
                for (auto& b : C) if (b.y1 <= ya && b.y2 >= yb) ic.push_back({b.x1, b.x2});
                std::sort(ia.begin(), ia.end());
                std::vector<std::pair<i32, i32>> ma;
                for (auto& v : ia) { if (!ma.empty() && v.first <= ma.back().second) ma.back().second = std::max(ma.back().second, v.second); else ma.push_back(v); }
                for (auto& v : ma) {
                    std::vector<std::pair<i32, i32>> icc = ic;
                    subtract_intervals(v.first, v.second, icc, rem);
                    for (auto& r : rem) if (r.second > r.first) D.push_back(Box{r.first, ya, r.second, yb});
                }
            }
            std::vector<Poly> ps;
            polys_of(D, false, ps);
            for (auto& P : ps) {
                std::vector<Poly> parts;
                split_rec(std::move(P), false, parts, 0);
                for (auto& q : parts) emit_poly(q);
            }
        }
        return ok;
    }, res, "not_covered");
    out.insert(out.end(), res.begin(), res.end());
}

void check_square_edges_outside(const CheckEnv& env, const Layer& cut, int32_t wsz, const Layer& cover, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto XI = index_of(cut);
    auto XO = index_of(cover);
    std::vector<Marker> res;
    run_bands(env, *XI, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids;
        XI->gather(w.W0, w.W1, ids);
        std::vector<Box> cov;
        if (!XO->empty()) {
            std::vector<uint32_t> cids;
            XO->gather(w.W0 - 2, w.W1 + 2, cids);
            for (uint32_t id : cids) XO->boxes_of(id, [&](const Box& b) { cov.push_back(b); });
        }
        std::vector<Seg> csegs(cov.size());
        for (size_t i = 0; i < cov.size(); ++i) csegs[i] = Seg{cov[i].x1, cov[i].y1, cov[i].x2, cov[i].y2};
        Grid CG; CG.build(csegs, 4000);
        std::vector<std::pair<i32, i32>> c, rem;
        // squares of the merged cut layer
        std::vector<Box> bx;
        window_material(*XI, w, ids, bx);
        Merged M;
        build_merged(bx, w.W0, w.W1, true, true, 4000, M);
        bool ok = true;
        for (int ci = 0; ci < M.ncomp; ++ci) {
            const Box b = M.cbb[ci];
            if (b.x2 - b.x1 != wsz || b.y2 - b.y1 != wsz) continue;
            if ((__int128)M.carea2[ci] != 2 * (__int128)wsz * wsz) continue;
            if (!M.ccomplete[ci]) { if (b.y1 >= w.Y0 && b.y1 < w.Y1) ok = false; continue; }
            std::vector<Pt> ring{{b.x1, b.y1}, {b.x1, b.y2}, {b.x2, b.y2}, {b.x2, b.y1}};
            std::vector<Seg> es; ring_edges(ring, es);
            for (auto& e : es) {
                AE a = toAE(e);
                c.clear();
                CG.query(std::min(e.x1, e.x2), std::min(e.y1, e.y2), std::max(e.x1, e.x2), std::max(e.y1, e.y2), [&](int k) {
                    const Box& q = cov[k];
                    if (a.h) { if (q.y1 <= a.c && a.c <= q.y2 && q.x2 >= a.lo && q.x1 <= a.hi) c.push_back({q.x1, q.x2}); }
                    else { if (q.x1 <= a.c && a.c <= q.x2 && q.y2 >= a.lo && q.y1 <= a.hi) c.push_back({q.y1, q.y2}); }
                });
                subtract_intervals(a.lo, a.hi, c, rem);
                for (auto& r : rem) {
                    Marker m = make_edge(toSeg(a, r.first, r.second));
                    if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) continue;
                    o.push_back(m);
                }
            }
        }
        dedupe_pairs(o);
        return ok;
    }, res, "square_edges_outside");
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

void check_non_rectangular(const CheckEnv& env, const Layer& L, std::vector<Marker>& out) {
    // merged polygons (corner-touching joined) that are not rectangles
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        Merged M;
        build_merged(bx, w.W0, w.W1, true, true, 4000, M);
        bool ok = true;
        for (int c = 0; c < M.ncomp; ++c) {
            const Box& b = M.cbb[c];
            if (b.y1 < w.Y0 || b.y1 >= w.Y1) continue;
            if (!M.ccomplete[c]) { ok = false; continue; }
            __int128 bba = (__int128)(b.x2 - b.x1) * (b.y2 - b.y1);
            if ((__int128)M.carea2[c] != 2 * bba) o.push_back(make_poly(b, 0));
        }
        return ok;
    }, res, "non_rectangular");
    out.insert(out.end(), res.begin(), res.end());
}

void check_max_length(const CheckEnv& env, const Layer& L, int32_t l, bool merged, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        std::vector<Seg> E;
        if (merged) union_edges(bx, E);
        else {
            for (uint32_t id : ids) {
                if (id < X->nb) { const Box& b = X->L->boxes[id]; ring_edges({{b.x1, b.y1}, {b.x1, b.y2}, {b.x2, b.y2}, {b.x2, b.y1}}, E); }
                else if (!X->ring[id - X->nb].empty()) ring_edges(X->ring[id - X->nb], E);
            }
        }
        bool ok = true;
        for (auto& e : E) {
            i64 len = std::llabs((i64)e.x2 - e.x1) + std::llabs((i64)e.y2 - e.y1);
            // an edge that reaches the top of the window may be longer than it looks here
            const bool cut = std::max(e.y1, e.y2) > w.W1;
            if (len <= l && !cut) continue;
            Marker m = make_edge(e);
            if (m.bb.y1 < w.Y0 || m.bb.y1 >= w.Y1) continue;
            if (cut) ok = false;
            if (len > l) o.push_back(m);
        }
        dedupe_pairs(o);
        return ok;
    }, res, "max_length");
    dedupe_pairs(res);
    out.insert(out.end(), res.begin(), res.end());
}

void check_min_area(const CheckEnv& env, const Layer& L, int64_t limit, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        Merged M;
        build_merged(bx, w.W0, w.W1, true, true, 4000, M);
        bool ok = true;
        for (int c = 0; c < M.ncomp; ++c) {
            i64 a = M.carea2[c] / 2;
            const Box& b = M.cbb[c];
            if (M.ccomplete[c]) {
                if (b.y1 < w.Y0 || b.y1 >= w.Y1) continue;
                if (a < limit) o.push_back(make_poly(b, a * env.dbu * env.dbu));
            } else {
                // cut by the window: the true area is at least the in-window area
                if (b.y1 < w.W0 || a >= limit) continue;
                if (b.y1 >= w.Y0 && b.y1 < w.Y1) ok = false;
            }
        }
        return ok;
    }, res, "min_area");
    out.insert(out.end(), res.begin(), res.end());
}

void check_min_hole(const CheckEnv& env, const Layer& L, int64_t limit, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    std::vector<Marker> res;
    run_bands(env, *X, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        if (bx.empty()) return true;
        // A hole that starts in the band but reaches above the window is open at the clipped top
        // edge. Capping the window with a strip of material turns such pockets into holes: a pocket
        // that touches the cap is either a true hole cut by the window or no hole at all, so the band
        // is redone with a larger halo when its in-window area is still below the limit.
        i32 cx1 = INT32_MAX, cx2 = INT32_MIN, ytop = INT32_MIN;
        for (auto& b : bx) { cx1 = std::min(cx1, b.x1); cx2 = std::max(cx2, b.x2); ytop = std::max(ytop, b.y2); }
        const bool capped = ytop > w.W1;   // material reaches the clipped top
        const i32 capY = ytop;
        if (capped) bx.push_back(Box{cx1 - 1, capY, cx2 + 1, capY + 1});
        Merged M;
        build_merged(bx, w.W0, (i64)capY + 1, true, true, 4000, M);
        bool ok = true;
        for (size_t r = 0; r < M.rings.size(); ++r) {
            if (M.rarea2[r] <= 0) continue;
            i64 a = M.rarea2[r] / 2;
            const Box& b = M.rbb[r];
            if (b.y1 < w.Y0 || b.y1 >= w.Y1) continue;
            if (capped && b.y2 >= capY) { if (a < limit) ok = false; continue; }   // pocket under the cap
            if (a < limit) o.push_back(make_poly(b, a * env.dbu * env.dbu));
        }
        return ok;
    }, res, "min_hole");
    out.insert(out.end(), res.begin(), res.end());
}

void check_offgrid(const CheckEnv& env, const Layer& L, int32_t grid, std::vector<Marker>& out) {
    g_debug = getenv("DRC_DEBUG") != nullptr;
    auto X = index_of(L);
    if (grid <= 1) return;
    std::vector<Marker> res;
    run_bands(env, *X, kHalo, [&](const Window& w, std::vector<Marker>& o) {
        std::vector<uint32_t> ids; std::vector<Box> bx;
        window_material(*X, w, ids, bx);
        // quick reject: every coordinate on grid
        bool any = false;
        for (auto& b : bx) if (b.x1 % grid || b.x2 % grid || b.y1 % grid || b.y2 % grid) { any = true; break; }
        if (!any) return true;
        std::vector<Seg> E;
        union_edges(bx, E);
        std::vector<std::pair<i32, i32>> v;
        for (auto& e : E) {
            if (e.y1 != e.y2) continue;
            v.push_back({e.x1, e.y1}); v.push_back({e.x2, e.y2});
        }
        std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end());
        for (auto& p : v) {
            if (p.second < w.Y0 || p.second >= w.Y1) continue;
            if (p.first % grid == 0 && p.second % grid == 0) continue;
            Marker m = make_pair(Seg{p.first, p.second, p.first, p.second}, Seg{p.first, p.second, p.first, p.second}, 0);
            o.push_back(m);
        }
        return true;
    }, res, "offgrid");
    out.insert(out.end(), res.begin(), res.end());
}

}  // namespace drc
