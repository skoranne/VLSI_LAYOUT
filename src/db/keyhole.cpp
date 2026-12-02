// File   : keyhole.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Keyhole hole cutting for rectilinear and any-angle integer polygons (keyhole.hpp).
#include "keyhole.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <unordered_map>

namespace keyhole {
namespace {

typedef __int128 i128;
const int64_t KMAX = (int64_t)1 << 39;

struct PH {
    size_t operator()(const Pt& p) const {
        uint64_t h = (uint64_t)p.x * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)p.y + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
        return (size_t)(h ^ (h >> 29));
    }
};

struct Fr { i128 n, d; };   // n / d, d > 0
inline int cmpff(const Fr& a, const Fr& b) { i128 l = a.n * b.d, r = b.n * a.d; return l < r ? -1 : (l > r ? 1 : 0); }
inline int cmpfi(const Fr& a, int64_t v) { i128 r = (i128)v * a.d; return a.n < r ? -1 : (a.n > r ? 1 : 0); }
inline int sgn(i128 v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }
inline i128 cross(i128 ax, i128 ay, i128 bx, i128 by) { return ax * by - ay * bx; }
inline i128 orient(const Pt& a, const Pt& b, const Pt& c) { return cross(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y); }

struct Node { Pt p; int next, prev, edge, ring; };

class Cutter {
public:
    std::vector<Node> nd;
    std::vector<int> onext;             // static edge e = original node e -> original node onext[e]
    std::vector<int> ring_first;
    std::vector<char> merged;           // ring is part of a contour (outers from the start)
    // segment tree over y slots (2i: y = ys[i], 2i+1: open (ys[i], ys[i+1]))
    std::vector<int64_t> ys;
    int S = 1, tsz = 1;
    std::vector<int64_t> toff;
    std::vector<int> tent;
    std::unordered_map<int, std::map<int64_t, int>> splits;   // static edge -> progress -> node
    std::unordered_map<Pt, std::vector<int>, PH> at;          // every node by coordinate
    std::unordered_map<int64_t, std::map<int64_t, int64_t>> hcuts;   // y -> (x right -> x left)
    struct SCut { Pt a, b; };
    std::vector<SCut> scuts;
    std::vector<std::vector<int>> srows;
    int64_t ylo = 0, yhi = 0, xlo = 0, xhi = 0;
    // uniform vertex grid (original nodes, CSR) + split nodes (sparse)
    int64_t gcw = 1, gch = 1;
    int64_t gnx = 1, gny = 1;
    std::vector<int64_t> goff;
    std::vector<int> gent;
    std::unordered_map<int64_t, std::vector<int>> gdyn;
    Stats st;

    Pt A(int e) const { return nd[(size_t)e].p; }
    Pt B(int e) const { return nd[(size_t)onext[(size_t)e]].p; }

    // x interval of static edge e at slot s
    void key(int e, int s, Fr& l, Fr& r) const {
        Pt a = A(e), b = B(e);
        if (a.y == b.y) {
            l = {std::min(a.x, b.x), 1}; r = {std::max(a.x, b.x), 1};
            return;
        }
        if (a.y > b.y) std::swap(a, b);
        i128 Y, Yd;
        if ((s & 1) == 0) { Y = ys[(size_t)s / 2]; Yd = 1; }
        else { Y = (i128)ys[(size_t)s / 2] + ys[(size_t)s / 2 + 1]; Yd = 2; }
        i128 dy = (i128)b.y - a.y;
        l.n = (i128)a.x * dy * Yd + (Y - (i128)a.y * Yd) * ((i128)b.x - a.x);
        l.d = dy * Yd;
        r = l;
    }
    int slot_of(int64_t y) const { return 2 * (int)(std::lower_bound(ys.begin(), ys.end(), y) - ys.begin()); }
    int row_of(int64_t y) const {
        int64_t n = (int64_t)srows.size();
        if (yhi <= ylo) return 0;
        int64_t r = (int64_t)(((i128)(y - ylo) * n) / ((i128)(yhi - ylo) + 1));
        return (int)std::max<int64_t>(0, std::min<int64_t>(n - 1, r));
    }
    int64_t cell_of(int64_t x, int64_t y) const {
        int64_t cx = std::max<int64_t>(0, std::min<int64_t>(gnx - 1, (x - xlo) / gcw));
        int64_t cy = std::max<int64_t>(0, std::min<int64_t>(gny - 1, (y - ylo) / gch));
        return cy * gnx + cx;
    }

    void build_tree() {
        size_t n = onext.size();
        ys.clear();
        ys.reserve(n);
        for (size_t i = 0; i < n; ++i) ys.push_back(nd[i].p.y);
        std::sort(ys.begin(), ys.end());
        ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
        S = std::max<int>(1, 2 * (int)ys.size() - 1);
        tsz = 1;
        while (tsz < S) tsz <<= 1;
        toff.assign((size_t)2 * tsz + 1, 0);
        auto each = [&](int e, auto&& f) {
            int a = slot_of(std::min(A(e).y, B(e).y)), b = slot_of(std::max(A(e).y, B(e).y));
            for (int l = a + tsz, r = b + tsz + 1; l < r; l >>= 1, r >>= 1) {
                if (l & 1) f(l++);
                if (r & 1) f(--r);
            }
        };
        for (size_t e = 0; e < n; ++e) each((int)e, [&](int v) { toff[(size_t)v + 1]++; });
        for (size_t v = 1; v < toff.size(); ++v) toff[v] += toff[v - 1];
        tent.assign((size_t)toff.back(), 0);
        std::vector<int64_t> fill(toff.begin(), toff.end() - 1);
        for (size_t e = 0; e < n; ++e) each((int)e, [&](int v) { tent[(size_t)fill[(size_t)v]++] = (int)e; });
        // sort every node's list by x at a representative slot of its range
        struct K { Fr l, r; double dl; int e; };
        std::vector<K> tmp;
        for (int v = 1; v < 2 * tsz; ++v) {
            int64_t lo = toff[(size_t)v], hi = toff[(size_t)v + 1];
            if (hi - lo < 2) continue;
            int d = 31 - __builtin_clz((unsigned)v);
            int span = tsz >> d;
            int a = (v - (1 << d)) * span, b = std::min(a + span - 1, S - 1);
            int rep = (a < b) ? (a | 1) : a;
            tmp.resize((size_t)(hi - lo));
            for (int64_t j = lo; j < hi; ++j) {
                K& k = tmp[(size_t)(j - lo)];
                k.e = tent[(size_t)j];
                key(k.e, rep, k.l, k.r);
                k.dl = (double)k.l.n / (double)k.l.d;
            }
            std::sort(tmp.begin(), tmp.end(), [](const K& x, const K& y) {
                if (std::fabs(x.dl - y.dl) > 0.5) return x.dl < y.dl;
                int c = cmpff(x.l, y.l);
                if (c) return c < 0;
                c = cmpff(x.r, y.r);
                if (c) return c < 0;
                return x.e < y.e;
            });
            for (int64_t j = lo; j < hi; ++j) tent[(size_t)j] = tmp[(size_t)(j - lo)].e;
        }
    }

    void build_grid() {
        size_t n = onext.size();
        double side = std::sqrt((double)std::max<size_t>(n, 1));
        gnx = std::max<int64_t>(1, std::min<int64_t>(8192, (int64_t)side));
        gny = gnx;
        gcw = std::max<int64_t>(1, (xhi - xlo) / gnx + 1);
        gch = std::max<int64_t>(1, (yhi - ylo) / gny + 1);
        goff.assign((size_t)(gnx * gny + 1), 0);
        for (size_t i = 0; i < n; ++i) goff[(size_t)cell_of(nd[i].p.x, nd[i].p.y) + 1]++;
        for (size_t c = 1; c < goff.size(); ++c) goff[c] += goff[c - 1];
        gent.assign(n, 0);
        std::vector<int64_t> fill(goff.begin(), goff.end() - 1);
        for (size_t i = 0; i < n; ++i) gent[(size_t)fill[(size_t)cell_of(nd[i].p.x, nd[i].p.y)]++] = (int)i;
    }

    // nearest distinct coordinate before / after node q
    Pt prev_distinct(int q) const {
        int k = nd[(size_t)q].prev;
        for (size_t g = 0; g < nd.size() && nd[(size_t)k].p == nd[(size_t)q].p && k != q; ++g) k = nd[(size_t)k].prev;
        return nd[(size_t)k].p;
    }
    Pt next_distinct(int q) const {
        int k = nd[(size_t)q].next;
        for (size_t g = 0; g < nd.size() && nd[(size_t)k].p == nd[(size_t)q].p && k != q; ++g) k = nd[(size_t)k].next;
        return nd[(size_t)k].p;
    }
    // is direction (dx,dy) strictly inside the interior wedge at node q (interior on the left)
    bool in_wedge(int q, i128 dx, i128 dy) const {
        Pt p = nd[(size_t)q].p, pa = prev_distinct(q), pb = next_distinct(q);
        i128 ax = pa.x - p.x, ay = pa.y - p.y, bx = pb.x - p.x, by = pb.y - p.y;
        i128 c = cross(bx, by, ax, ay);
        if (c > 0) return cross(bx, by, dx, dy) > 0 && cross(dx, dy, ax, ay) > 0;
        if (c < 0) return !(cross(ax, ay, dx, dy) >= 0 && cross(dx, dy, bx, by) >= 0);
        if (ax * bx + ay * by < 0) return cross(bx, by, dx, dy) > 0;          // straight
        return !(cross(bx, by, dx, dy) == 0 && bx * dx + by * dy > 0);       // spike tip
    }
    int choose(const Pt& v, i128 dx, i128 dy, int want_ring = -1) {
        auto it = at.find(v);
        if (it == at.end()) return -1;
        int first = -1;
        for (int q : it->second) {
            int r = nd[(size_t)q].ring;
            if (want_ring >= 0 ? r != want_ring : !merged[(size_t)r]) continue;
            if (first < 0) first = q;
            if (in_wedge(q, dx, dy)) return q;
        }
        if (first >= 0) st.wedge_fallbacks++;
        return first;
    }

    int new_node(const Pt& p, int edge, int ring) {
        nd.push_back({p, -1, -1, edge, ring});
        int q = (int)nd.size() - 1;
        at[p].push_back(q);
        return q;
    }

    int64_t progress(int e, const Pt& h) const {
        Pt a = A(e), b = B(e);
        return a.y != b.y ? std::llabs(h.y - a.y) : std::llabs(h.x - a.x);
    }
    int piece_start(int e, int64_t prog) {
        auto f = splits.find(e);
        if (f == splits.end()) return e;
        auto it = f->second.lower_bound(prog);
        if (it == f->second.begin()) return e;
        return std::prev(it)->second;
    }
    int split(int e, const Pt& h) {
        int64_t prog = progress(e, h);
        int s = piece_start(e, prog);
        int q = new_node(h, e, nd[(size_t)s].ring);
        int t = nd[(size_t)s].next;
        nd[(size_t)q].next = t; nd[(size_t)q].prev = s;
        nd[(size_t)t].prev = q; nd[(size_t)s].next = q;
        splits[e][prog] = q;
        gdyn[cell_of(h.x, h.y)].push_back(q);
        st.edge_splits++;
        return q;
    }

    // X: contour node, m: hole node. X -> M ... M' -> X  (copies take the in-edges)
    void splice(int x, int m) {
        Pt xp = nd[(size_t)x].p, mp = nd[(size_t)m].p;
        int xn = new_node(xp, -1, nd[(size_t)x].ring);
        int mn = new_node(mp, -1, nd[(size_t)x].ring);
        int a = nd[(size_t)x].prev, hk = nd[(size_t)m].prev;
        nd[(size_t)a].next = xn; nd[(size_t)xn].prev = a;
        nd[(size_t)xn].next = m; nd[(size_t)m].prev = xn;
        nd[(size_t)hk].next = mn; nd[(size_t)mn].prev = hk;
        nd[(size_t)mn].next = x; nd[(size_t)x].prev = mn;
        if (xp == mp) { st.touch_cuts++; return; }
        if (xp.y == mp.y) {
            hcuts[xp.y][std::max(xp.x, mp.x)] = std::min(xp.x, mp.x);
            st.axis_cuts++;
            return;
        }
        st.vertex_cuts++;
        scuts.push_back({xp, mp});
        int r0 = row_of(std::min(xp.y, mp.y)), r1 = row_of(std::max(xp.y, mp.y));
        for (int r = r0; r <= r1; ++r) srows[(size_t)r].push_back((int)scuts.size() - 1);
    }

    bool attach(int h) {
        // leftmost-lowest vertex of the hole
        int f = ring_first[(size_t)h], m = f;
        for (int q = nd[(size_t)f].next; q != f; q = nd[(size_t)q].next) {
            const Pt &p = nd[(size_t)q].p, &b = nd[(size_t)m].p;
            if (p.x < b.x || (p.x == b.x && p.y < b.y)) m = q;
        }
        Pt M = nd[(size_t)m].p;
        {   // the hole copy (self-touching hole) whose material wedge contains west
            int c = choose(M, -1, 0, h);
            if (c >= 0) m = c;
        }
        // ---- nearest contour to the west
        bool have = false;
        Fr best{0, 1};
        int kind = -1, id = -1;   // 0 static edge, 1 horizontal cut, 2 sloped cut
        auto offer = [&](const Fr& x, int k, int i) {
            if (!have || cmpff(x, best) > 0) { best = x; kind = k; id = i; have = true; }
        };
        int s = slot_of(M.y);
        for (int v = s + tsz; v >= 1; v >>= 1) {
            int64_t lo = toff[(size_t)v], hi = toff[(size_t)v + 1];
            if (lo == hi) continue;
            int64_t a = lo, b = hi;   // first entry with xl > M.x
            while (a < b) {
                int64_t c = (a + b) / 2;
                Fr l, r;
                key(tent[(size_t)c], s, l, r);
                if (cmpfi(l, M.x) <= 0) a = c + 1; else b = c;
            }
            for (int64_t j = a - 1; j >= lo; --j) {
                int e = tent[(size_t)j];
                if (!merged[(size_t)nd[(size_t)e].ring]) continue;
                Fr l, r;
                key(e, s, l, r);
                if (cmpfi(r, M.x) > 0) r = {M.x, 1};
                offer(r, 0, e);
                break;
            }
        }
        auto hc = hcuts.find(M.y);
        if (hc != hcuts.end()) {
            auto it = hc->second.upper_bound(M.x);
            if (it != hc->second.begin()) { --it; offer({it->first, 1}, 1, 0); }
        }
        if (!srows.empty()) {
            for (int c : srows[(size_t)row_of(M.y)]) {
                Pt a = scuts[(size_t)c].a, b = scuts[(size_t)c].b;
                if (a.y > b.y) std::swap(a, b);
                if (M.y < a.y || M.y > b.y) continue;
                i128 dy = (i128)b.y - a.y;
                Fr x{(i128)a.x * dy + ((i128)M.y - a.y) * ((i128)b.x - a.x), dy};
                if (cmpfi(x, M.x) <= 0) offer(x, 2, c);
            }
        }
        if (!have) { st.orphan_holes++; return false; }

        int target = -1;
        bool integer = best.n % best.d == 0;
        if (integer) {
            Pt H{(int64_t)(best.n / best.d), M.y};
            if (H == M) {   // touch: the contour copy whose wedge holds the hole
                Pt pa = prev_distinct(m), pb = next_distinct(m);
                i128 dx = (i128)(pa.x - M.x) + (pb.x - M.x), dy = (i128)(pa.y - M.y) + (pb.y - M.y);
                target = choose(H, dx, dy);
                if (target < 0 && kind == 0) target = split(id, H);
            } else {
                target = choose(H, (i128)M.x - H.x, 0);
                if (target < 0 && kind == 0) target = split(id, H);
            }
        }
        if (target < 0) {   // visibility cut (Eberly): P = west end of the hit segment
            Pt P, Q;
            if (kind == 0) {
                int s0 = piece_start(id, std::llabs(M.y - A(id).y));   // sloped edge: progress = |dy|
                P = nd[(size_t)s0].p; Q = nd[(size_t)nd[(size_t)s0].next].p;
            } else if (kind == 2) {
                P = scuts[(size_t)id].a; Q = scuts[(size_t)id].b;
            } else {
                st.orphan_holes++;
                return false;
            }
            if (Q.x < P.x) std::swap(P, Q);
            const i128 In = best.n, Id = best.d;
            int sP = sgn((i128)P.y - M.y);
            i128 oM = -((i128)P.y - M.y) * ((i128)M.x * Id - In);
            i128 oI = -((i128)P.y - M.y) * (In - (i128)M.x * Id);
            auto inside = [&](const Pt& R) {
                if (R.x >= M.x) return false;
                if (sgn((i128)R.y - M.y) * sP < 0) return false;
                i128 oR = ((i128)P.x * Id - In) * ((i128)R.y - M.y) - ((i128)P.y - M.y) * ((i128)R.x * Id - In);
                if (sgn(oR) * sgn(oM) < 0) return false;
                if (sgn(orient(M, P, R)) * sgn(oI) < 0) return false;
                return true;
            };
            Pt bestR = P;
            auto better = [&](const Pt& R) {   // smaller angle to the westward ray, then closer
                i128 dy1 = std::llabs(R.y - M.y), dx1 = M.x - R.x, dy2 = std::llabs(bestR.y - M.y), dx2 = M.x - bestR.x;
                i128 l = dy1 * dx2, r = dy2 * dx1;
                return l < r || (l == r && dx1 < dx2);
            };
            auto consider = [&](int q) {
                if (!merged[(size_t)nd[(size_t)q].ring]) return;
                const Pt& R = nd[(size_t)q].p;
                if (R != bestR && inside(R) && better(R)) bestR = R;
            };
            int64_t x0 = P.x, x1 = M.x - 1, y0 = std::min(P.y, M.y), y1 = std::max(P.y, M.y);
            int64_t c0 = cell_of(x0, y0), c1 = cell_of(x1, y1);
            int64_t cx0 = c0 % gnx, cy0 = c0 / gnx, cx1 = c1 % gnx, cy1 = c1 / gnx;
            for (int64_t cy = cy0; cy <= cy1; ++cy)
                for (int64_t cx = cx0; cx <= cx1; ++cx) {
                    int64_t c = cy * gnx + cx;
                    for (int64_t j = goff[(size_t)c]; j < goff[(size_t)c + 1]; ++j) consider(gent[(size_t)j]);
                    auto g = gdyn.find(c);
                    if (g != gdyn.end()) for (int q : g->second) consider(q);
                }
            target = choose(bestR, (i128)M.x - bestR.x, (i128)M.y - bestR.y);
        }
        if (target < 0) { st.orphan_holes++; return false; }
        splice(target, m);
        merged[(size_t)h] = 1;
        return true;
    }
};

}  // namespace

__int128 area2(const Ring& r) {
    i128 s = 0;
    for (size_t i = 0, n = r.size(); i < n; ++i) {
        const Pt& a = r[i];
        const Pt& b = r[(i + 1) % n];
        s += (i128)a.x * b.y - (i128)b.x * a.y;
    }
    return s;
}

bool cut(const std::vector<Ring>& rings, std::vector<Ring>& out, Stats* stp, std::string* err) {
    out.clear();
    Cutter C;
    std::vector<int> outer_ids, hole_ids;
    bool first = true;
    for (const Ring& r0 : rings) {
        Ring r;
        r.reserve(r0.size());
        for (const Pt& p : r0) {
            if (std::llabs(p.x) > KMAX || std::llabs(p.y) > KMAX) {
                if (err) *err = "keyhole: coordinate out of range (|c| > 2^39)";
                return false;
            }
            if (r.empty() || r.back() != p) r.push_back(p);
        }
        while (r.size() > 1 && r.front() == r.back()) r.pop_back();
        i128 a2 = r.size() >= 3 ? area2(r) : 0;
        if (a2 == 0) { C.st.dropped_rings++; continue; }
        int rid = (int)C.ring_first.size(), base = (int)C.nd.size(), n = (int)r.size();
        C.ring_first.push_back(base);
        C.merged.push_back(a2 > 0);
        (a2 > 0 ? outer_ids : hole_ids).push_back(rid);
        for (int i = 0; i < n; ++i) {
            const Pt& p = r[(size_t)i];
            C.nd.push_back({p, base + (i + 1) % n, base + (i + n - 1) % n, base + i, rid});
            C.onext.push_back(base + (i + 1) % n);
            if (first) { C.xlo = C.xhi = p.x; C.ylo = C.yhi = p.y; first = false; }
            C.xlo = std::min(C.xlo, p.x); C.xhi = std::max(C.xhi, p.x);
            C.ylo = std::min(C.ylo, p.y); C.yhi = std::max(C.yhi, p.y);
        }
    }
    C.st.outers = outer_ids.size();
    C.st.holes = hole_ids.size();
    if (!hole_ids.empty() && !outer_ids.empty()) {
        for (size_t i = 0; i < C.nd.size(); ++i) C.at[C.nd[i].p].push_back((int)i);
        C.build_tree();
        C.build_grid();
        C.srows.assign((size_t)std::max<size_t>(1, std::min<size_t>(hole_ids.size(), (size_t)1 << 16)), {});
        // holes west to east by leftmost-lowest vertex
        std::vector<std::pair<Pt, int>> order;
        order.reserve(hole_ids.size());
        for (int h : hole_ids) {
            int f = C.ring_first[(size_t)h];
            Pt b = C.nd[(size_t)f].p;
            for (int q = C.nd[(size_t)f].next; q != f; q = C.nd[(size_t)q].next) {
                const Pt& p = C.nd[(size_t)q].p;
                if (p.x < b.x || (p.x == b.x && p.y < b.y)) b = p;
            }
            order.push_back({b, h});
        }
        std::stable_sort(order.begin(), order.end(), [](const std::pair<Pt, int>& u, const std::pair<Pt, int>& v) {
            return u.first.x != v.first.x ? u.first.x < v.first.x : u.first.y < v.first.y;
        });
        for (auto& o : order) C.attach(o.second);
    } else if (!hole_ids.empty()) {
        C.st.orphan_holes = hole_ids.size();
    }
    out.reserve(outer_ids.size());
    for (int r : outer_ids) {
        Ring o;
        int f = C.ring_first[(size_t)r], q = f;
        size_t guard = 0;
        do {
            const Pt& p = C.nd[(size_t)q].p;
            if (o.empty() || o.back() != p) o.push_back(p);
            q = C.nd[(size_t)q].next;
        } while (q != f && ++guard <= C.nd.size());
        while (o.size() > 1 && o.front() == o.back()) o.pop_back();
        out.push_back(std::move(o));
    }
    if (stp) *stp = C.st;
    if (C.st.orphan_holes) {
        if (err) *err = "keyhole: " + std::to_string(C.st.orphan_holes) + " hole(s) not inside any outer contour (dropped)";
        return false;
    }
    return true;
}

std::string validate(const std::vector<Ring>& out, __int128 expect2) {
    i128 sum = 0;
    for (const Ring& r : out) sum += area2(r);
    if (sum != expect2) return "area mismatch";
    struct E { Pt a, b; int64_t x0, y0, x1, y1; };
    std::vector<E> es;
    int64_t X0 = INT64_MAX, Y0 = INT64_MAX, X1 = INT64_MIN, Y1 = INT64_MIN;
    for (const Ring& r : out)
        for (size_t i = 0, n = r.size(); i < n; ++i) {
            Pt a = r[i], b = r[(i + 1) % n];
            if (a == b) continue;
            E e{a, b, std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)};
            X0 = std::min(X0, e.x0); Y0 = std::min(Y0, e.y0); X1 = std::max(X1, e.x1); Y1 = std::max(Y1, e.y1);
            es.push_back(e);
        }
    if (es.empty()) return "";
    int64_t G = std::max<int64_t>(1, std::min<int64_t>(4096, (int64_t)std::sqrt((double)es.size())));
    int64_t cw = std::max<int64_t>(1, (X1 - X0) / G + 1), ch = std::max<int64_t>(1, (Y1 - Y0) / G + 1);
    std::unordered_map<int64_t, std::vector<int>> cells;
    for (size_t i = 0; i < es.size(); ++i) {
        const E& e = es[i];
        for (int64_t cy = (e.y0 - Y0) / ch; cy <= (e.y1 - Y0) / ch; ++cy)
            for (int64_t cx = (e.x0 - X0) / cw; cx <= (e.x1 - X0) / cw; ++cx) cells[cy * G + cx].push_back((int)i);
    }
    for (auto& kv : cells) {
        const std::vector<int>& v = kv.second;
        int64_t cx = kv.first % G, cy = kv.first / G;
        for (size_t i = 0; i < v.size(); ++i)
            for (size_t j = i + 1; j < v.size(); ++j) {
                const E& p = es[(size_t)v[i]];
                const E& q = es[(size_t)v[j]];
                int64_t ix0 = std::max(p.x0, q.x0), iy0 = std::max(p.y0, q.y0);
                if (ix0 > std::min(p.x1, q.x1) || iy0 > std::min(p.y1, q.y1)) continue;
                if ((ix0 - X0) / cw != cx || (iy0 - Y0) / ch != cy) continue;   // test each pair once
                int o1 = sgn(orient(p.a, p.b, q.a)), o2 = sgn(orient(p.a, p.b, q.b));
                int o3 = sgn(orient(q.a, q.b, p.a)), o4 = sgn(orient(q.a, q.b, p.b));
                if (o1 * o2 < 0 && o3 * o4 < 0) return "proper crossing";
                if (o1 == 0 && o2 == 0) {
                    // collinear: positive-length overlap only between exactly reversed edges
                    int64_t pl, ph, ql, qh;
                    if (p.a.x != p.b.x) {
                        pl = p.x0; ph = p.x1; ql = q.x0; qh = q.x1;
                    } else {
                        pl = p.y0; ph = p.y1; ql = q.y0; qh = q.y1;
                    }
                    if (std::min(ph, qh) > std::max(pl, ql) && !(p.a == q.b && p.b == q.a)) return "collinear overlap";
                }
            }
    }
    return "";
}

}  // namespace keyhole
