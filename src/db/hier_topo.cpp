// hier_topo.cpp -- exact polygon / edge topological selectors, flat and hierarchical.
// See hier_topo.hpp for the model and lean/HierBoolean/PolyTopo.lean for the proofs.
#include "hier_topo.hpp"
#include "hier_prune.hpp"
#include "region_split.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <functional>
#include <map>
#include <stdexcept>
#include <unordered_map>

namespace hb {
using namespace detail;   // covl, cdims, elem_xf, fdiv, cdiv, inv_window, range1 (hier_prune.hpp)

typedef __int128 i128;

// ============================================================================ names / tables
static const struct { const char* n; int c; } kTopoNames[] = {
    {"INTERACT",30},{"NOT_INTERACT",31},{"INSIDE",32},{"NOT_INSIDE",33},{"OUTSIDE",34},{"NOT_OUTSIDE",35},
    {"TOUCH",36},{"NOT_TOUCH",37},{"CUT",38},{"NOT_CUT",39},{"DISJOINT",40},{"NOT_DISJOINT",41},
    {"EQUAL",42},{"NOT_EQUAL",43},{"CONTAINS",44},{"NOT_CONTAINS",45},{"COVERS",46},{"NOT_COVERS",47},
    {"COVEREDBY",48},{"NOT_COVEREDBY",49},{"OVERLAPS",50},{"NOT_OVERLAPS",51},{"MEET",52},{"NOT_MEET",53},
    {"INSIDE_EDGE",60},{"NOT_INSIDE_EDGE",61},{"OUTSIDE_EDGE",62},{"NOT_OUTSIDE_EDGE",63},
    {"COINCIDENT_INSIDE_EDGE",64},{"NOT_COINCIDENT_INSIDE_EDGE",65},
    {"COINCIDENT_OUTSIDE_EDGE",66},{"NOT_COINCIDENT_OUTSIDE_EDGE",67},
    {"AREA",80},{"NOT_AREA",81},{"PERIMETER",82},{"NOT_PERIMETER",83},{"BBOX_MIN",84},{"NOT_BBOX_MIN",85},
    {"BBOX_MAX",86},{"NOT_BBOX_MAX",87},{"RECT",88},{"NOT_RECT",89},{"EDGE_LENGTH",90},{"NOT_EDGE_LENGTH",91},
};
int topo_code(const char* name) {
    if (!name) return -1;
    std::string s(name);
    for (auto& ch : s) ch = (char)toupper((unsigned char)ch);
    if (s.rfind("POLY_", 0) == 0) s = s.substr(5);          // POLY_INTERACT etc. (MAGPARSER keywords)
    for (auto& e : kTopoNames) if (s == e.n) return e.c;
    return -1;
}
const char* topo_name(int op) {
    for (auto& e : kTopoNames) if (e.c == op) return e.n;
    return "?";
}
// The polygon selectors.  COVERS == CONTAINS and COVEREDBY == INSIDE for regular closed sets
// on the grid (a 4-connected P inside B lies inside one 4-component of B; Lean inside_one_comp).
bool topo_poly_select(int op, bool ov, bool edge, bool touch, bool in, bool cont, bool eq, bool povl) {
    bool s;
    switch (op & ~1) {
    case 30: s = ov; break;                       // INTERACT: area overlap
    case 32: s = in; break;                       // INSIDE
    case 34: s = !touch; break;                   // OUTSIDE: no contact at all
    case 36: s = edge && !ov; break;              // TOUCH: segment contact, no area overlap
    case 38: s = ov && !in; break;                // CUT
    case 40: s = !touch; break;                   // DISJOINT == OUTSIDE
    case 42: s = eq; break;                       // EQUAL: P is a polygon of B
    case 44: s = cont; break;                     // CONTAINS: a polygon of B lies inside P
    case 46: s = cont; break;                     // COVERS
    case 48: s = in; break;                       // COVEREDBY
    case 50: s = povl; break;                     // OVERLAPS (component-wise proper overlap)
    case 52: s = touch && !ov; break;             // MEET: contact (incl. corner), no area overlap
    default: return false;
    }
    return (op & 1) ? !s : s;
}
bool topo_edge_select(int op, bool pB, bool qB) {
    bool s;
    switch (op & ~1) {
    case 60: s = pB && qB; break;                 // INSIDE_EDGE
    case 62: s = !pB && !qB; break;               // OUTSIDE_EDGE
    case 64: s = pB && !qB; break;                // COINCIDENT_INSIDE (B interior on A's side)
    case 66: s = !pB && qB; break;                // COINCIDENT_OUTSIDE
    case 90: return true;                         // EDGE_LENGTH: every boundary edge, filtered later
    default: return false;
    }
    return (op & 1) ? !s : s;
}

// ============================================================================ edges
static inline bool horiz(const Edge& e) { return e.side < 2; }
std::vector<Edge> edges_canon(std::vector<Edge> e) {
    e.erase(std::remove_if(e.begin(), e.end(), [](const Edge& x) {
        return horiz(x) ? x.x2 <= x.x1 : x.y2 <= x.y1; }), e.end());
    std::sort(e.begin(), e.end(), [](const Edge& a, const Edge& b) {
        if (a.side != b.side) return a.side < b.side;
        int64_t la = horiz(a) ? a.y1 : a.x1, lb = horiz(b) ? b.y1 : b.x1;
        if (la != lb) return la < lb;
        int64_t sa = horiz(a) ? a.x1 : a.y1, sb = horiz(b) ? b.x1 : b.y1;
        return sa < sb;
    });
    std::vector<Edge> o;
    for (auto& x : e) {
        if (!o.empty()) {
            Edge& p = o.back();
            if (p.side == x.side) {
                if (horiz(x) && p.y1 == x.y1 && x.x1 <= p.x2) { p.x2 = std::max(p.x2, x.x2); continue; }
                if (!horiz(x) && p.x1 == x.x1 && x.y1 <= p.y2) { p.y2 = std::max(p.y2, x.y2); continue; }
            }
        }
        o.push_back(x);
    }
    return o;
}
std::vector<Box> edges_to_boxes(const std::vector<Edge>& e) {
    std::vector<Box> o; o.reserve(e.size());
    for (auto& x : e) {
        switch (x.side) {
        case 0: o.push_back(Box{ x.x1, x.y1, x.x2, x.y1 + 1 }); break;
        case 1: o.push_back(Box{ x.x1, x.y1 - 1, x.x2, x.y1 }); break;
        case 2: o.push_back(Box{ x.x1, x.y1, x.x1 + 1, x.y2 }); break;
        default: o.push_back(Box{ x.x1 - 1, x.y1, x.x1, x.y2 }); break;
        }
    }
    return o;
}
Edge xf_edge(const Xf& t, const Edge& e) {
    static const int NX[4] = { 0, 0, 1, -1 }, NY[4] = { 1, -1, 0, 0 };
    int64_t ax, ay, bx, by; t.apply(e.x1, e.y1, ax, ay); t.apply(e.x2, e.y2, bx, by);
    int nx = t.a * NX[e.side] + t.b * NY[e.side], ny = t.c * NX[e.side] + t.d * NY[e.side];
    Edge o; o.x1 = std::min(ax, bx); o.x2 = std::max(ax, bx); o.y1 = std::min(ay, by); o.y2 = std::max(ay, by);
    o.side = (ny > 0) ? 0 : (ny < 0) ? 1 : (nx > 0) ? 2 : 3;
    return o;
}

// ============================================================================ closed-box index
static inline Box clipc(const Box& a, const Box& w) { return isect(a, w); }   // may be degenerate
namespace {
struct CGrid {
    const std::vector<Box>* bs = nullptr;
    int64_t ox = 0, oy = 0, cs = 1; int64_t nx = 1, ny = 1;
    std::vector<std::vector<uint32_t>> cell;
    std::vector<uint32_t> big;
    mutable std::vector<uint32_t> stamp; mutable uint32_t cur = 0;
    void build(const std::vector<Box>& v) {
        bs = &v; cell.clear(); big.clear(); stamp.assign(v.size(), 0); cur = 0;
        if (v.empty()) return;
        Box h = v[0]; long double sw = 0;
        for (auto& b : v) { h = hull(h, b); sw += (long double)std::max(b.x2 - b.x1, b.y2 - b.y1); }
        cs = std::max<int64_t>(1, (int64_t)(sw / v.size()) * 2);
        ox = h.x1; oy = h.y1;
        for (;;) {
            nx = (h.x2 - h.x1) / cs + 1; ny = (h.y2 - h.y1) / cs + 1;
            if ((long double)nx * ny <= 4.0L * v.size() + 64) break;
            cs *= 2;
        }
        cell.assign((size_t)(nx * ny), {});
        for (uint32_t i = 0; i < v.size(); ++i) {
            const Box& b = v[i];
            int64_t i0 = (b.x1 - ox) / cs, i1 = (b.x2 - ox) / cs, j0 = (b.y1 - oy) / cs, j1 = (b.y2 - oy) / cs;
            if ((i1 - i0 + 1) * (j1 - j0 + 1) > 64) { big.push_back(i); continue; }
            for (int64_t j = j0; j <= j1; ++j) for (int64_t k = i0; k <= i1; ++k) cell[(size_t)(j * nx + k)].push_back(i);
        }
    }
    template <class F> void query(const Box& w, F f) const {
        if (!bs || bs->empty()) return;
        if (++cur == 0) { std::fill(stamp.begin(), stamp.end(), 0); cur = 1; }
        for (uint32_t i : big) if (covl((*bs)[i], w)) f(i);
        int64_t i0 = std::max<int64_t>(0, (w.x1 - ox) >= 0 ? (w.x1 - ox) / cs : -1);
        int64_t i1 = std::min<int64_t>(nx - 1, (w.x2 - ox) >= 0 ? (w.x2 - ox) / cs : -1);
        int64_t j0 = std::max<int64_t>(0, (w.y1 - oy) >= 0 ? (w.y1 - oy) / cs : -1);
        int64_t j1 = std::min<int64_t>(ny - 1, (w.y2 - oy) >= 0 ? (w.y2 - oy) / cs : -1);
        if (i0 < 0) i0 = 0;
        if (j0 < 0) j0 = 0;
        for (int64_t j = j0; j <= j1; ++j) for (int64_t k = i0; k <= i1; ++k)
            for (uint32_t i : cell[(size_t)(j * nx + k)]) {
                if (stamp[i] == cur) continue;
                stamp[i] = cur;
                if (covl((*bs)[i], w)) f(i);
            }
    }
};
struct UF {
    std::vector<int> p;
    explicit UF(size_t n) : p(n) { for (size_t i = 0; i < n; ++i) p[i] = (int)i; }
    int f(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void u(int a, int b) { a = f(a); b = f(b); if (a != b) p[std::max(a, b)] = std::min(a, b); }
};
}  // namespace

// ============================================================================ PNUM
std::vector<int> pnum_components(const std::vector<Box>& v, int& ncomp) {
    UF uf(v.size());
    CGrid gi; gi.build(v);
    for (uint32_t i = 0; i < v.size(); ++i)
        gi.query(v[i], [&](uint32_t j) {
            if (j <= i) return;
            int64_t dx, dy; cdims(v[i], v[j], dx, dy);
            if (dx >= 0 && dy >= 0 && (dx > 0 || dy > 0)) uf.u((int)i, (int)j);   // shared segment or area
        });
    std::vector<int> id(v.size(), -1), map(v.size(), -1);
    ncomp = 0;
    for (size_t i = 0; i < v.size(); ++i) { int r = uf.f((int)i); if (map[r] < 0) map[r] = ncomp++; id[i] = map[r]; }
    return id;
}

// ============================================================================ flat evaluation
static std::vector<std::pair<int64_t, int64_t>> iv_merge(std::vector<std::pair<int64_t, int64_t>> v) {
    std::sort(v.begin(), v.end());
    std::vector<std::pair<int64_t, int64_t>> o;
    for (auto& x : v) {
        if (x.second <= x.first) continue;
        if (!o.empty() && x.first <= o.back().second) o.back().second = std::max(o.back().second, x.second);
        else o.push_back(x);
    }
    return o;
}
static std::vector<std::pair<int64_t, int64_t>> iv_minus(const std::vector<std::pair<int64_t, int64_t>>& a,
                                                         const std::vector<std::pair<int64_t, int64_t>>& b) {
    std::vector<std::pair<int64_t, int64_t>> o;
    size_t j = 0;
    for (auto x : a) {
        int64_t s = x.first;
        while (j < b.size() && b[j].second <= s) ++j;
        size_t k = j;
        while (k < b.size() && b[k].first < x.second) {
            if (b[k].first > s) o.push_back({ s, b[k].first });
            s = std::max(s, b[k].second);
            ++k;
        }
        if (s < x.second) o.push_back({ s, x.second });
    }
    return o;
}
static inline bool iv_cov(const std::vector<std::pair<int64_t, int64_t>>& m, int64_t u) {   // u in [s,e)
    auto it = std::upper_bound(m.begin(), m.end(), std::make_pair(u, INT64_MAX));
    if (it == m.begin()) return false;
    --it;
    return it->first <= u && u < it->second;
}

static void flat_edges(const std::vector<Box>& Am, const std::vector<Box>& Bm, const CGrid& gB, int op,
                       std::vector<Edge>& out) {
    typedef std::vector<std::pair<int64_t, int64_t>> IV;
    for (int dir = 0; dir < 2; ++dir) {          // 0 horizontal edges (lines y), 1 vertical (lines x)
        std::map<int64_t, IV> lo, hi;            // lo: interior on the + side, hi: interior on the - side
        for (auto& a : Am) {
            if (dir == 0) { lo[a.y1].push_back({ a.x1, a.x2 }); hi[a.y2].push_back({ a.x1, a.x2 }); }
            else { lo[a.x1].push_back({ a.y1, a.y2 }); hi[a.x2].push_back({ a.y1, a.y2 }); }
        }
        std::map<int64_t, char> lines;
        for (auto& kv : lo) lines[kv.first] = 1;
        for (auto& kv : hi) lines[kv.first] = 1;
        for (auto& ln : lines) {
            const int64_t c = ln.first;
            IV L = iv_merge(lo.count(c) ? lo[c] : IV{}), H = iv_merge(hi.count(c) ? hi[c] : IV{});
            for (int pos = 0; pos < 2; ++pos) {  // pos 0: interior on + side (side 0 / 2)
                IV segs = pos == 0 ? iv_minus(L, H) : iv_minus(H, L);
                for (auto& sg : segs) {
                    Box q = dir == 0 ? Box{ sg.first, c, sg.second, c } : Box{ c, sg.first, c, sg.second };
                    IV plus, minus;              // B coverage just on the + and - side of the line
                    gB.query(q, [&](uint32_t j) {
                        const Box& b = Bm[j];
                        int64_t l1 = dir == 0 ? b.y1 : b.x1, l2 = dir == 0 ? b.y2 : b.x2;
                        int64_t s1 = dir == 0 ? b.x1 : b.y1, s2 = dir == 0 ? b.x2 : b.y2;
                        if (l1 <= c && c < l2) plus.push_back({ s1, s2 });
                        if (l1 < c && c <= l2) minus.push_back({ s1, s2 });
                    });
                    plus = iv_merge(plus); minus = iv_merge(minus);
                    std::vector<int64_t> bp{ sg.first, sg.second };
                    for (auto& x : plus) { bp.push_back(x.first); bp.push_back(x.second); }
                    for (auto& x : minus) { bp.push_back(x.first); bp.push_back(x.second); }
                    std::sort(bp.begin(), bp.end()); bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
                    for (size_t k = 0; k + 1 < bp.size(); ++k) {
                        int64_t u = bp[k], v = bp[k + 1];
                        if (u < sg.first || v > sg.second) continue;
                        bool cp = iv_cov(plus, u), cm = iv_cov(minus, u);
                        bool pB = pos == 0 ? cp : cm, qB = pos == 0 ? cm : cp;   // p = interior side
                        if (!topo_edge_select(op, pB, qB)) continue;
                        Edge e; e.side = dir * 2 + pos;
                        if (dir == 0) { e.x1 = u; e.x2 = v; e.y1 = e.y2 = c; } else { e.y1 = u; e.y2 = v; e.x1 = e.x2 = c; }
                        out.push_back(e);
                    }
                }
            }
        }
    }
}

static bool in_range(int op, i128 v, const TopoParam& P) {
    bool s = (op & ~1) == 88 ? v == 1 : ((i128)P.lo <= v && v < (i128)P.hi);   // RECT ignores the range
    return (op & 1) ? !s : s;
}
// polygon predicate value from area, perimeter, bbox
static i128 pred_value(int op, i128 area, i128 perim, int64_t bw, int64_t bh) {
    switch (op & ~1) {
    case 80: return area;
    case 82: return perim;
    case 84: return std::min(bw, bh);
    case 86: return std::max(bw, bh);
    case 88: return area == (i128)bw * bh ? 1 : 0;
    }
    return 0;
}
static void edge_len_filter(int op, std::vector<Edge>& e, const TopoParam& P) {
    std::vector<Edge> o;
    for (auto& x : e) { int64_t L = (x.x2 - x.x1) + (x.y2 - x.y1); if (in_range(op, L, P)) o.push_back(x); }
    e.swap(o);
}

TopoOut topo_flat(const std::vector<Box>& A, const std::vector<Box>& B, int op, const TopoParam& P) {
    TopoOut o;
    const bool pred = topo_is_pred(op);
    std::vector<Box> Am = region_merge(A), Bm = pred ? std::vector<Box>() : region_merge(B);
    CGrid gB; gB.build(Bm);
    if (topo_is_edge(op)) {
        flat_edges(Am, Bm, gB, pred ? 90 : op, o.edges); o.edges = edges_canon(std::move(o.edges));
        if (pred) edge_len_filter(op, o.edges, P);
        return o;
    }
    if (!topo_is_poly(op) || Am.empty()) return o;
    int nP = 0, nQ = 0;
    std::vector<int> pid = pnum_components(Am, nP);
    if (pred) {   // polygon predicates: area, perimeter (box perimeters minus shared segments), bbox
        std::vector<i128> ar(nP, 0), pe(nP, 0); std::vector<Box> bb(nP); std::vector<char> hb_(nP, 0);
        CGrid gA; gA.build(Am);
        for (size_t i = 0; i < Am.size(); ++i) {
            const Box& a = Am[i]; const int c = pid[i];
            ar[c] += (i128)(a.x2 - a.x1) * (a.y2 - a.y1);
            pe[c] += 2 * (i128)((a.x2 - a.x1) + (a.y2 - a.y1));
            bb[c] = hb_[c] ? hull(bb[c], a) : a; hb_[c] = 1;
            gA.query(a, [&](uint32_t j) {
                if (j == i) return;
                int64_t dx, dy; cdims(a, Am[j], dx, dy);
                if (dx > 0 && dy == 0) pe[c] -= dx;          // shared horizontal segment
                else if (dy > 0 && dx == 0) pe[c] -= dy;     // shared vertical segment
            });
        }
        std::vector<char> sel(nP, 0);
        for (int c = 0; c < nP; ++c) {
            sel[c] = in_range(op, pred_value(op, ar[c], pe[c], bb[c].x2 - bb[c].x1, bb[c].y2 - bb[c].y1), P);
            if (sel[c]) ++o.npoly;
        }
        std::vector<Box> r;
        for (size_t i = 0; i < Am.size(); ++i) if (sel[pid[i]]) r.push_back(Am[i]);
        o.region = region_merge(r);
        return o;
    }
    const int base = op & ~1;
    const bool needQ = base == 42 || base == 44 || base == 46 || base == 50;
    std::vector<int> qid; std::vector<i128> aQ;
    if (needQ) {
        qid = pnum_components(Bm, nQ); aQ.assign(nQ, 0);
        for (size_t j = 0; j < Bm.size(); ++j) aQ[qid[j]] += (i128)(Bm[j].x2 - Bm[j].x1) * (Bm[j].y2 - Bm[j].y1);
    }
    std::vector<i128> aP(nP, 0), ia(nP, 0);
    std::vector<char> ov(nP, 0), ed(nP, 0), to(nP, 0);
    std::vector<std::vector<std::pair<int, i128>>> pq(needQ ? nP : 0);
    for (size_t i = 0; i < Am.size(); ++i) {
        const Box& a = Am[i]; const int c = pid[i];
        aP[c] += (i128)(a.x2 - a.x1) * (a.y2 - a.y1);
        gB.query(a, [&](uint32_t j) {
            int64_t dx, dy; cdims(a, Bm[j], dx, dy);
            to[c] = 1;
            if (dx > 0 || dy > 0) ed[c] = 1;
            if (dx > 0 && dy > 0) {
                ov[c] = 1; ia[c] += (i128)dx * dy;
                if (needQ) pq[c].push_back({ qid[j], (i128)dx * dy });
            }
        });
    }
    std::vector<char> sel(nP, 0);
    for (int c = 0; c < nP; ++c) {
        bool cont = false, eq = false, povl = false;
        if (needQ) {
            auto& v = pq[c];
            std::sort(v.begin(), v.end(), [](const std::pair<int, i128>& x, const std::pair<int, i128>& y) { return x.first < y.first; });
            for (size_t k = 0; k < v.size();) {
                int q = v[k].first; i128 s = 0;
                while (k < v.size() && v[k].first == q) s += v[k++].second;
                if (s == aQ[q]) cont = true;
                if (s == aQ[q] && s == aP[c]) eq = true;
                if (s > 0 && s < aQ[q] && s < aP[c]) povl = true;
            }
        }
        sel[c] = topo_poly_select(op, ov[c], ed[c], to[c], ia[c] == aP[c], cont, eq, povl);
        if (sel[c]) ++o.npoly;
    }
    std::vector<Box> r;
    for (size_t i = 0; i < Am.size(); ++i) if (sel[pid[i]]) r.push_back(Am[i]);
    o.region = region_merge(r);
    return o;
}

// ============================================================================ pixel oracle
TopoOut topo_pixel_oracle(const std::vector<Box>& A, const std::vector<Box>& B, int op, const TopoParam& P) {
    TopoOut o;
    const bool pred = topo_is_pred(op);
    Box h{ 0, 0, 0, 0 }; bool any = false;
    for (auto* v : { &A, &B }) for (auto& b : *v) if (okb(b)) { h = any ? hull(h, b) : b; any = true; }
    if (!any) return o;
    const int64_t X0 = h.x1 - 1, Y0 = h.y1 - 1, W = h.x2 - h.x1 + 2, H = h.y2 - h.y1 + 2;
    if (W * H > 4000000) return o;
    std::vector<char> a(W * H, 0), b(W * H, 0);
    auto fill = [&](const std::vector<Box>& v, std::vector<char>& m) {
        for (auto& r : v) if (okb(r)) for (int64_t y = r.y1; y < r.y2; ++y) for (int64_t x = r.x1; x < r.x2; ++x) m[(y - Y0) * W + (x - X0)] = 1;
    };
    fill(A, a); if (!pred) fill(B, b);
    auto at = [&](const std::vector<char>& m, int64_t x, int64_t y) -> bool {
        if (x < 0 || y < 0 || x >= W || y >= H) return false;
        return m[y * W + x] != 0;
    };
    auto comps = [&](const std::vector<char>& m, std::vector<int>& id) {
        id.assign(W * H, -1); int n = 0;
        for (int64_t s = 0; s < W * H; ++s) {
            if (!m[s] || id[s] >= 0) continue;
            std::deque<int64_t> qu{ s }; id[s] = n;
            while (!qu.empty()) {
                int64_t p = qu.front(); qu.pop_front();
                int64_t x = p % W, y = p / W;
                const int64_t nb[4][2] = { {x + 1, y}, {x - 1, y}, {x, y + 1}, {x, y - 1} };
                for (auto& q : nb) if (at(m, q[0], q[1]) && id[q[1] * W + q[0]] < 0) { id[q[1] * W + q[0]] = n; qu.push_back(q[1] * W + q[0]); }
            }
            ++n;
        }
        return n;
    };
    if (topo_is_edge(op)) {
        for (int64_t y = 0; y < H; ++y) for (int64_t x = 0; x < W; ++x) {
            if (!at(a, x, y)) continue;
            const int64_t gx = x + X0, gy = y + Y0;
            struct { int dx, dy; } nb[4] = { {0, 1}, {0, -1}, {1, 0}, {-1, 0} };
            for (int k = 0; k < 4; ++k) {
                int64_t qx = x + nb[k].dx, qy = y + nb[k].dy;
                if (at(a, qx, qy)) continue;
                if (!topo_edge_select(pred ? 90 : op, at(b, x, y), at(b, qx, qy))) continue;
                Edge e;
                if (k == 0) { e.x1 = gx; e.x2 = gx + 1; e.y1 = e.y2 = gy + 1; e.side = 1; }
                else if (k == 1) { e.x1 = gx; e.x2 = gx + 1; e.y1 = e.y2 = gy; e.side = 0; }
                else if (k == 2) { e.y1 = gy; e.y2 = gy + 1; e.x1 = e.x2 = gx + 1; e.side = 3; }
                else { e.y1 = gy; e.y2 = gy + 1; e.x1 = e.x2 = gx; e.side = 2; }
                o.edges.push_back(e);
            }
        }
        o.edges = edges_canon(std::move(o.edges));
        if (pred) edge_len_filter(op, o.edges, P);
        return o;
    }
    std::vector<int> pa, qb;
    int nP = comps(a, pa), nQ = comps(b, qb);
    if (pred) {   // count pixels, unit boundary edges and the bbox of every 4-component
        std::vector<int64_t> ar(nP, 0), pe(nP, 0), X1(nP, INT64_MAX), Y1(nP, INT64_MAX), X2(nP, INT64_MIN), Y2(nP, INT64_MIN);
        for (int64_t y = 0; y < H; ++y) for (int64_t x = 0; x < W; ++x) {
            if (!at(a, x, y)) continue;
            int c = pa[y * W + x]; ar[c]++;
            pe[c] += !at(a, x + 1, y) + !at(a, x - 1, y) + !at(a, x, y + 1) + !at(a, x, y - 1);
            X1[c] = std::min(X1[c], x); Y1[c] = std::min(Y1[c], y); X2[c] = std::max(X2[c], x + 1); Y2[c] = std::max(Y2[c], y + 1);
        }
        std::vector<char> sel(nP, 0);
        for (int c = 0; c < nP; ++c) { sel[c] = in_range(op, pred_value(op, ar[c], pe[c], X2[c] - X1[c], Y2[c] - Y1[c]), P); if (sel[c]) ++o.npoly; }
        std::vector<Box> r;
        for (int64_t y = 0; y < H; ++y) for (int64_t x = 0; x < W; ++x)
            if (at(a, x, y) && sel[pa[y * W + x]]) r.push_back(Box{ x + X0, y + Y0, x + X0 + 1, y + Y0 + 1 });
        o.region = region_merge(r);
        return o;
    }
    std::vector<int64_t> szP(nP, 0), szQ(nQ, 0), inP(nP, 0);
    std::vector<char> ov(nP, 0), ed(nP, 0), to(nP, 0);
    std::vector<std::map<int, int64_t>> sh(nP);
    for (int64_t y = 0; y < H; ++y) for (int64_t x = 0; x < W; ++x) {
        if (at(b, x, y)) szQ[qb[y * W + x]]++;
        if (!at(a, x, y)) continue;
        int c = pa[y * W + x]; szP[c]++;
        if (at(b, x, y)) { ov[c] = 1; inP[c]++; sh[c][qb[y * W + x]]++; }
        for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            if (!at(b, x + dx, y + dy)) continue;
            to[c] = 1;
            if (dx == 0 || dy == 0) ed[c] = 1;
        }
    }
    std::vector<char> sel(nP, 0);
    for (int c = 0; c < nP; ++c) {
        bool cont = false, eq = false, povl = false;
        for (auto& kv : sh[c]) {
            if (kv.second == szQ[kv.first]) cont = true;
            if (kv.second == szQ[kv.first] && kv.second == szP[c]) eq = true;
            if (kv.second > 0 && kv.second < szQ[kv.first] && kv.second < szP[c]) povl = true;
        }
        sel[c] = topo_poly_select(op, ov[c], ed[c], to[c], inP[c] == szP[c], cont, eq, povl);
        if (sel[c]) ++o.npoly;
    }
    std::vector<Box> r;
    for (int64_t y = 0; y < H; ++y) for (int64_t x = 0; x < W; ++x)
        if (at(a, x, y) && sel[pa[y * W + x]]) r.push_back(Box{ x + X0, y + Y0, x + X0 + 1, y + Y0 + 1 });
    o.region = region_merge(r);
    return o;
}

// ============================================================================ hierarchical
namespace {
struct HT {
    const Dag& g; int op; TopoResult& R; size_t maxel; size_t nel = 0;
    DimResult* D = nullptr; int64_t halo = -1; std::vector<int64_t> ds;   // dimensional mode (D != nullptr)
    TopoParam P;                                                          // predicate range
    std::vector<Box> fbA, fbB; std::vector<char> hA, hB, bst;
    // mutation testing only (test_hier_topo): HB_TOPO_MUTATE bit 1/2/4 drops condition c1/c2/c3
    int mutate = getenv("HB_TOPO_MUTATE") ? atoi(getenv("HB_TOPO_MUTATE")) : 0;
    HT(const Dag& g_, int op_, TopoResult& R_, size_t m) : g(g_), op(op_), R(R_), maxel(m) {
        size_t n = g.cells.size(); fbA.resize(n); fbB.resize(n); hA.assign(n, 0); hB.assign(n, 0); bst.assign(n, 0);
    }
    void bbox(int c) {
        if (bst[c] == 2) return;
        if (bst[c] == 1) throw std::runtime_error("cycle in cell DAG at " + g.cells[c].name);
        bst[c] = 1;
        const Cell& C = g.cells[c];
        for (auto& b : C.a) if (okb(b)) { fbA[c] = hA[c] ? hull(fbA[c], b) : b; hA[c] = 1; }
        for (auto& b : C.b) if (okb(b)) { fbB[c] = hB[c] ? hull(fbB[c], b) : b; hB[c] = 1; }
        for (auto& p : C.pl) {
            bbox(p.child);
            for (int L = 0; L < 2; ++L) {
                if (!(L ? hB : hA)[p.child]) continue;
                Box e0 = p.t.apply((L ? fbB : fbA)[p.child]);
                int64_t cx[2] = { 0, p.cols - 1 }, rx[2] = { 0, p.rows - 1 };
                for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                    int64_t dx = cx[i] * p.ux + rx[j] * p.vx, dy = cx[i] * p.uy + rx[j] * p.vy;
                    Box e{ e0.x1 + dx, e0.y1 + dy, e0.x2 + dx, e0.y2 + dy };
                    Box& t = L ? fbB[c] : fbA[c]; char& h = L ? hB[c] : hA[c];
                    t = h ? hull(t, e) : e; h = 1;
                }
            }
        }
        bst[c] = 2;
    }
    bool has(int c) const { return hA[c] || hB[c]; }
    Box fbU(int c) const { return hA[c] && hB[c] ? hull(fbA[c], fbB[c]) : hA[c] ? fbA[c] : fbB[c]; }
    // elements (k, r) of p whose bbox (child footprint) meets the closed window wc (parent coords)
    template <class F> void elems(const Place& p, const Box& wc, F f) {
        Box b0 = p.t.apply(fbU(p.child));
        auto test = [&](int64_t k, int64_t r) {
            int64_t dx = k * p.ux + r * p.vx, dy = k * p.uy + r * p.vy;
            return covl(Box{ b0.x1 + dx, b0.y1 + dy, b0.x2 + dx, b0.y2 + dy }, wc);
        };
        int64_t k0, k1, r0, r1;
        if (p.cols * p.rows <= 16) {
            for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k) if (test(k, r)) f(k, r);
            return;
        }
        if (p.uy == 0 && p.vx == 0) {        // k moves x, r moves y
            if (!range1(wc.x1 - b0.x2, wc.x2 - b0.x1, p.ux, p.cols, k0, k1)) return;
            if (!range1(wc.y1 - b0.y2, wc.y2 - b0.y1, p.vy, p.rows, r0, r1)) return;
        } else if (p.ux == 0 && p.vy == 0) { // k moves y, r moves x
            if (!range1(wc.y1 - b0.y2, wc.y2 - b0.y1, p.uy, p.cols, k0, k1)) return;
            if (!range1(wc.x1 - b0.x2, wc.x2 - b0.x1, p.vx, p.rows, r0, r1)) return;
        } else { k0 = 0; k1 = p.cols - 1; r0 = 0; r1 = p.rows - 1; }
        for (int64_t r = r0; r <= r1; ++r) for (int64_t k = k0; k <= k1; ++k) if (test(k, r)) f(k, r);
    }
    // flat geometry of layer L of cell c placed by T, meeting closed window w (root coords),
    // clipped to w (closed; may be degenerate -- contact on the window border is kept)
    void gather(int c, const Xf& T, int L, const Box& w, std::vector<Box>& out) {
        if (!(L ? hB : hA)[c] || !covl(T.apply((L ? fbB : fbA)[c]), w)) return;
        R.st.gathers++;
        for (auto& b : (L ? g.cells[c].b : g.cells[c].a)) { if (!okb(b)) continue; Box tb = T.apply(b); if (covl(tb, w)) out.push_back(clipc(tb, w)); }
        Box wc = inv_window(T, w);
        for (auto& p : g.cells[c].pl) {
            if (!(L ? hB : hA)[p.child]) continue;
            elems(p, wc, [&](int64_t k, int64_t r) { gather(p.child, T.compose(elem_xf(p, k, r)), L, w, out); });
        }
    }
    struct Work { std::vector<Box> resA, resB; std::vector<TopoInst> inst; };
    void expand(int c, const Xf& T, const std::vector<Box>& ctxA, const std::vector<Box>& ctxB, Work& W) {
        const Cell& C = g.cells[c];
        for (auto& b : C.a) if (okb(b)) W.resA.push_back(T.apply(b));
        for (auto& b : C.b) if (okb(b)) W.resB.push_back(T.apply(b));
        std::vector<Box> fA, fB;
        for (size_t pi = 0; pi < C.pl.size(); ++pi) {
            const Place& p = C.pl[pi];
            const int d = p.child;
            if (!has(d)) continue;
            for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k) {
                if (++nel > maxel) throw std::runtime_error("element budget exceeded");
                const Xf Te = T.compose(elem_xf(p, k, r));
                // dimensional mode: the window is the occurrence hull expanded by the halo (dmax)
                const Box fp0 = Te.apply(D && D_needs_b() ? fbU(d) : (D ? fbA[d] : fbU(d)));
                const Box fp = D ? Box{ fp0.x1 - halo, fp0.y1 - halo, fp0.x2 + halo, fp0.y2 + halo } : fp0;
                if (D && !(D_needs_b() ? (hA[d] || hB[d]) : hA[d])) continue;   // reads nothing
                fA.clear(); fB.clear();
                for (auto& x : ctxA) if (covl(x, fp)) fA.push_back(clipc(x, fp));
                for (auto& x : ctxB) if (covl(x, fp)) fB.push_back(clipc(x, fp));
                size_t nctx = fA.size() + fB.size();
                for (auto& b : C.a) if (okb(b)) { Box tb = T.apply(b); if (covl(tb, fp)) fA.push_back(clipc(tb, fp)); }
                for (auto& b : C.b) if (okb(b)) { Box tb = T.apply(b); if (covl(tb, fp)) fB.push_back(clipc(tb, fp)); }
                size_t nloc = fA.size() + fB.size() - nctx;
                const Box wc = inv_window(T, fp);
                for (size_t pj = 0; pj < C.pl.size(); ++pj) {
                    const Place& q = C.pl[pj];
                    if (!has(q.child)) continue;
                    elems(q, wc, [&](int64_t k2, int64_t r2) {
                        if (pj == pi && k2 == k && r2 == r) return;
                        const Xf T2 = T.compose(elem_xf(q, k2, r2));
                        gather(q.child, T2, 0, fp, fA); gather(q.child, T2, 1, fp, fB);
                    });
                }
                // I0 test: (c1)+(c2) nothing foreign meets O's A footprint, (c3) no foreign A meets O's B
                bool clean = Te.m == 1;
                if (!clean) R.st.mag_dirty++;
                if (D) {
                    // I0 for a distance check: no foreign geometry of a layer the check reads within
                    // the halo (the gather window is exactly that region)
                    if (clean) for (auto& x : fA) { (void)x; clean = false; break; }
                    if (clean && D_needs_b()) for (auto& x : fB) { (void)x; clean = false; break; }
                } else
                if (clean && hA[d]) {
                    const Box a = Te.apply(fbA[d]);
                    if (!(mutate & 1)) for (auto& x : fA) if (covl(x, a)) { clean = false; break; }
                    if (clean && !(mutate & 2)) for (auto& x : fB) if (covl(x, a)) { clean = false; break; }
                }
                if (clean && hB[d] && !(mutate & 4)) {
                    const Box b = Te.apply(fbB[d]);
                    for (auto& x : fA) if (covl(x, b)) { clean = false; break; }
                }
                if (clean) {
                    if (D) { if (hA[d] && (!D_needs_b() || hB[d])) { compute(d); W.inst.push_back(TopoInst{ d, Te }); R.st.clean_refs++; } continue; }
                    if (hA[d]) { compute(d); W.inst.push_back(TopoInst{ d, Te }); R.st.clean_refs++; }
                    continue;   // a clean B-only occurrence meets no A at all: contributes nothing
                }
                R.st.dirty_occurrences++;
                if (nloc > 0) R.st.i1++; else R.st.i2++;
                std::vector<Box> cA = fA, cB = fB;   // the foreign geometry inside O's footprint
                expand(d, Te, cA, cB, W);
            }
        }
    }
    bool D_needs_b() const { return op == D_ENCL; }
    void compute_dim(int c) {
        DimCell& dc = D->cells[c];
        if (dc.state == 2) return;
        if (dc.state == 1) throw std::runtime_error("cycle in cell DAG at " + g.cells[c].name);
        dc.state = 1;
        Work W;
        expand(c, Xf{}, {}, {}, W);
        R.st.residual_a += W.resA.size(); R.st.residual_b += W.resB.size();
        std::vector<DimOut> o = dim_flat(op, W.resA, W.resB, ds);
        DimCell& d2 = D->cells[c];
        d2.res = std::move(o); d2.inst = std::move(W.inst); d2.state = 2;
        R.st.cells_evaluated++;
        for (auto& x : d2.res) R.st.out_boxes += x.h.size() + x.v.size(), R.st.out_edges += x.e.size();
    }
    void compute(int c) {
        if (D) { compute_dim(c); return; }
        TopoCell& tc = R.cells[c];
        if (tc.state == 2) return;
        if (tc.state == 1) throw std::runtime_error("cycle in cell DAG at " + g.cells[c].name);
        tc.state = 1;
        Work W;
        expand(c, Xf{}, {}, {}, W);
        R.st.residual_a += W.resA.size(); R.st.residual_b += W.resB.size();
        TopoOut o = topo_flat(W.resA, W.resB, op, P);
        TopoCell& t2 = R.cells[c];   // R.cells is not resized, the reference stays valid
        t2.region = std::move(o.region); t2.edges = std::move(o.edges); t2.npoly = o.npoly; t2.inst = std::move(W.inst);
        t2.state = 2;
        R.st.cells_evaluated++; R.st.out_boxes += t2.region.size(); R.st.out_edges += t2.edges.size();
    }
};
}  // namespace

TopoResult hier_topo_legacy(const Dag& g0, int op, size_t max_elements, const TopoParam& P) {
    TopoResult R;
    R.cells.resize(g0.cells.size());
    if (!topo_is_poly(op) && !topo_is_edge(op)) { R.error = "not a topological selector"; return R; }
    // predicates read only A: drop B, so c2 / c3 hold vacuously and only c1 (no edge contact with
    // foreign A) decides cleanliness (lean/HierBoolean/DimCheck.lean pred_* / edge_run_*)
    Dag gp; if (topo_is_pred(op)) { gp = g0; for (auto& c : gp.cells) c.b.clear(); }
    const Dag& g = topo_is_pred(op) ? gp : g0;
    auto t0 = std::chrono::steady_clock::now();
    try {
        HT h(g, op, R, max_elements);
        h.P = P;
        for (size_t c = 0; c < g.cells.size(); ++c) h.bbox((int)c);
        std::vector<int> roots = g.roots;
        if (roots.empty()) { Dag t; (void)t; std::vector<char> ref(g.cells.size(), 0);
            for (auto& c : g.cells) for (auto& p : c.pl) ref[p.child] = 1;
            for (size_t i = 0; i < g.cells.size(); ++i) if (!ref[i]) roots.push_back((int)i); }
        for (int r : roots) h.compute(r);
    } catch (const std::exception& e) { R.error = e.what(); }
    R.st.t_eval = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return R;
}

long range1_selfcheck(int Rr, int S, int N) {
    long bad = 0;
    for (int64_t lo = -Rr; lo <= Rr; ++lo) for (int64_t hi = -Rr; hi <= Rr; ++hi)
    for (int64_t st = -S; st <= S; ++st) for (int64_t n = 0; n <= N; ++n) {
        int64_t k0 = 0, k1 = -1;
        bool ok = range1(lo, hi, st, n, k0, k1);
        for (int64_t k = 0; k < n; ++k) {
            bool want = lo <= k * st && k * st <= hi;
            bool got = ok && k0 <= k && k <= k1;
            if (want != got) ++bad;
        }
    }
    return bad;
}

long bbox_selfcheck(const Dag& g, size_t max_elements) {
    TopoResult R; R.cells.resize(g.cells.size());
    HT h(g, T_INTERACT, R, max_elements);
    long bad = 0; size_t nel = 0;
    auto inside = [](const Box& b, const Box& H) { return H.x1 <= b.x1 && b.x2 <= H.x2 && H.y1 <= b.y1 && b.y2 <= H.y2; };
    for (size_t c = 0; c < g.cells.size(); ++c) h.bbox((int)c);
    for (size_t c = 0; c < g.cells.size(); ++c) {
        const Cell& C = g.cells[c];
        for (int L = 0; L < 2; ++L) {
            const auto& loc = L ? C.b : C.a;
            const bool has = L ? h.hB[c] : h.hA[c];
            const Box& H = L ? h.fbB[c] : h.fbA[c];
            for (auto& b : loc) if (okb(b) && (!has || !inside(b, H))) ++bad;
            for (auto& p : C.pl) {
                if (!(L ? h.hB : h.hA)[p.child]) continue;
                const Box& Hc = L ? h.fbB[p.child] : h.fbA[p.child];
                for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k) {
                    if (++nel > max_elements) return bad;
                    if (!has || !inside(elem_xf(p, k, r).apply(Hc), H)) ++bad;
                }
            }
        }
    }
    return bad;
}

TopoOut flatten_topo(const TopoResult& r, int cell, size_t budget, bool& overflow) {
    TopoOut o; overflow = false;
    std::function<void(int, const Xf&)> rec = [&](int c, const Xf& T) {
        if (overflow) return;
        const TopoCell& t = r.cells[c];
        for (auto& b : t.region) o.region.push_back(T.apply(b));
        for (auto& e : t.edges) o.edges.push_back(xf_edge(T, e));
        o.npoly += t.npoly;
        if (o.region.size() + o.edges.size() > budget) { overflow = true; return; }
        for (auto& in : t.inst)
            for (int64_t r = 0; r < in.rows; ++r) for (int64_t k = 0; k < in.cols; ++k)
                rec(in.cell, T.compose(in.t.translated(k * in.ux + r * in.vx, k * in.uy + r * in.vy)));
    };
    rec(cell, Xf{});
    o.region = region_merge(o.region);
    o.edges = edges_canon(std::move(o.edges));
    return o;
}


// ============================================================================ DIMENSIONAL checks
static const struct { const char* n; int c; } kDimNames[] = {
    { "WIDTH", D_WIDTH }, { "INTERNAL", D_WIDTH }, { "INTERNAL_WIDTH", D_WIDTH },
    { "SPACE", D_SPACE }, { "EXTERNAL", D_SPACE }, { "EXTERNAL_SPACE", D_SPACE },
    { "ENCLOSURE", D_ENCL }, { "ENCL", D_ENCL }, { "ENC", D_ENCL }, { "ENCLOSED", D_ENCL } };
int dim_code(const char* name) {
    if (!name) return -1;
    std::string u(name); for (auto& ch : u) ch = (char)toupper((unsigned char)ch);
    if (u.rfind("DIM_", 0) == 0) u = u.substr(4);
    for (auto& k : kDimNames) if (u == k.n) return k.c;
    return -1;
}
const char* dim_name(int op) { return op == D_WIDTH ? "WIDTH" : op == D_SPACE ? "SPACE" : op == D_ENCL ? "ENCLOSURE" : "?"; }
bool dim_same(const DimOut& a, const DimOut& b) {
    auto eqb = [](const std::vector<Box>& x, const std::vector<Box>& y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); ++i) if (x[i].x1 != y[i].x1 || x[i].y1 != y[i].y1 || x[i].x2 != y[i].x2 || x[i].y2 != y[i].y2) return false;
        return true; };
    return eqb(a.h, b.h) && eqb(a.v, b.v) && a.e == b.e;
}

namespace {
typedef detail::IvList Ivs;
static bool iv_has(const Ivs& v, int64_t x) {   // pixel x in the union?
    auto it = std::upper_bound(v.begin(), v.end(), std::make_pair(x, INT64_MAX));
    if (it == v.begin()) return false;
    --it; return it->first <= x && x < it->second;
}
struct Run { Box b; int64_t L; };
// runs along rows (horizontal) that start in [x0, x1).  transposed: coordinates are (y, x) and the
// caller swaps back.
static void row_runs(int op, detail::RowSweep& sweep, detail::TBox* b, detail::TBox* e, int64_t dmax,
                     int64_t x0, int64_t x1, std::vector<Run>& runs, std::vector<Edge>& zero) {
    auto mine = [&](int64_t x) { return x0 <= x && x < x1; };          // the row position of a run is its first pixel
    struct BandRef { int64_t y1, y2; const Ivs &a, &b; };
    sweep.run(b, e, [&](int64_t y1, int64_t y2, const Ivs& ia, const Ivs& ib) {
        const BandRef bd{ y1, y2, ia, ib };
        if (op == D_WIDTH) {
            for (auto& iv : bd.a) { int64_t L = iv.second - iv.first; if (L < dmax && mine(iv.first)) runs.push_back({ Box{ iv.first, bd.y1, iv.second, bd.y2 }, L }); }
        } else if (op == D_SPACE || op == D_SPACE_OWN) {
            for (size_t i = 0; i + 1 < bd.a.size(); ++i) {
                int64_t g0 = bd.a[i].second, g1 = bd.a[i + 1].first, L = g1 - g0;
                if (!(L >= 1 && L < dmax) || !mine(g0)) continue;
                // ownership (b = the owned part of a): one of the two A pixels that bound the run is owned
                if (op == D_SPACE_OWN && !iv_has(bd.b, g0 - 1) && !iv_has(bd.b, g1)) continue;
                runs.push_back({ Box{ g0, bd.y1, g1, bd.y2 }, L });
            }
        } else {   // ENCL: O = a, I = b
            // M = O minus I on this row
            Ivs m;
            for (auto& o : bd.a) {
                int64_t x = o.first;
                auto it = std::lower_bound(bd.b.begin(), bd.b.end(), std::make_pair(o.first, INT64_MIN));
                if (it != bd.b.begin()) --it;
                for (; it != bd.b.end() && it->first < o.second; ++it) {
                    if (it->second <= x) continue;
                    if (it->first > x) m.push_back({ x, it->first });
                    x = std::max(x, it->second);
                }
                if (x < o.second) m.push_back({ x, o.second });
            }
            auto cls = [&](int64_t px) {   // 1: O and I, 2: not O, 0: other (O minus I cannot happen)
                bool o = iv_has(bd.a, px), i = iv_has(bd.b, px);
                return (o && i) ? 1 : (!o ? 2 : 0);
            };
            for (auto& r : m) {
                int cl = cls(r.first - 1), cr = cls(r.second);
                int64_t L = r.second - r.first;
                if (((cl == 1 && cr == 2) || (cl == 2 && cr == 1)) && L < dmax && mine(r.first)) runs.push_back({ Box{ r.first, bd.y1, r.second, bd.y2 }, L });
            }
            // zero-length: an O boundary unit edge with I on the inner side
            for (auto& o : bd.a) {
                if (mine(o.first) && iv_has(bd.b, o.first)) zero.push_back(Edge{ o.first, bd.y1, o.first, bd.y2, 2 });
                if (mine(o.second) && iv_has(bd.b, o.second - 1)) zero.push_back(Edge{ o.second, bd.y1, o.second, bd.y2, 3 });
            }
        }
    });
}
}  // namespace

// A marker is found once per band of the sweep: join the equal runs of consecutive bands (equal
// ends, so equal length).  Fewer boxes for every merge that follows.
static void stack_runs(std::vector<Run>& r) {
    std::sort(r.begin(), r.end(), [](const Run& p, const Run& q) {
        return p.b.x1 != q.b.x1 ? p.b.x1 < q.b.x1 : p.b.x2 != q.b.x2 ? p.b.x2 < q.b.x2 : p.b.y1 < q.b.y1; });
    size_t k = 0;
    for (size_t i = 0; i < r.size(); ++i) {
        if (k > 0 && r[k - 1].b.x1 == r[i].b.x1 && r[k - 1].b.x2 == r[i].b.x2 && r[k - 1].b.y2 == r[i].b.y1) r[k - 1].b.y2 = r[i].b.y2;
        else r[k++] = r[i];
    }
    r.resize(k);
}
// The runs of a large flat box set, tile by tile.  A run shorter than dmax is decided by the
// pixels from one before its first to dmax after it, so the tile that holds the first pixel finds
// it in a window that reaches 1 to the left and dmax to the right:
//   a run cut by the left edge of the window starts outside the tile, and is another tile's;
//   one cut by the right edge is longer than dmax there already, or (SPACE) has no far end at all.
// Rows are cut at the tile border; dim_flat joins the pieces when it merges the runs.
static void dim_tiled(int op, const std::vector<Box>& A, const std::vector<Box>& B, int64_t dmax,
                      std::vector<Run>& hr, std::vector<Run>& vr, std::vector<Edge>& hz, std::vector<Edge>& vz) {
    const size_t na = A.size(), n = na + (op == D_ENCL ? B.size() : 0);
    auto at = [&](size_t i) -> const Box& { return i < na ? A[i] : B[i - na]; };
    detail::Tiles T; T.build(n, at, dmax + 1, 2048);
    struct Out { std::vector<Run> r[2]; std::vector<Edge> z[2]; };
    std::vector<Out> part(T.count());
    detail::par_for(T.count(), true, 1, [&](size_t t) {
        if (T.off[t] == T.off[t + 1]) return;
        static thread_local detail::RowSweep sweep; static thread_local std::vector<detail::TBox> rs;
        const Box q = T.tile(t);
        for (int dir = 0; dir < 2; ++dir) {
            const Box w = dir == 0 ? Box{ q.x1 - 1, q.y1, q.x2 + dmax + 1, q.y2 } : Box{ q.x1, q.y1 - 1, q.x2, q.y2 + dmax + 1 };
            rs.clear(); bool has[2] = { false, false };
            for (uint64_t k = T.off[t]; k < T.off[t + 1]; ++k) {
                const uint32_t i = T.idx[k]; const Box& b = at(i);
                if (!okb(b)) continue;
                const Box c = isect(b, w);
                if (!okb(c)) continue;
                const uint8_t l = i < na ? 0 : 1; has[l] = true;
                rs.push_back(dir == 0 ? detail::TBox{ c.x1, c.y1, c.x2, c.y2, l } : detail::TBox{ c.y1, c.x1, c.y2, c.x2, l });
            }
            if (!has[0] || (op == D_ENCL && !has[1])) continue;
            const int64_t x0 = dir == 0 ? q.x1 : q.y1, x1 = dir == 0 ? q.x2 : q.y2;
            auto leaf = [&](detail::TBox* b, detail::TBox* e) { row_runs(op, sweep, b, e, dmax, x0, x1, part[t].r[dir], part[t].z[dir]); };
            detail::gap_split(rs.data(), rs.data() + rs.size(), op == D_SPACE ? std::max<int64_t>(1, dmax) : 1, 1, true, 0, leaf);
            stack_runs(part[t].r[dir]);
        }
    });
    for (auto& o : part) {
        hr.insert(hr.end(), o.r[0].begin(), o.r[0].end()); vr.insert(vr.end(), o.r[1].begin(), o.r[1].end());
        hz.insert(hz.end(), o.z[0].begin(), o.z[0].end()); vz.insert(vz.end(), o.z[1].begin(), o.z[1].end());
        o = Out();
    }
}

std::vector<DimOut> dim_flat(int op, const std::vector<Box>& A, const std::vector<Box>& B, const std::vector<int64_t>& ds, bool joined) {
    std::vector<DimOut> out(ds.size());
    if (ds.empty()) return out;
    const int64_t dmax = *std::max_element(ds.begin(), ds.end());
    std::vector<Run> hr, vr; std::vector<Edge> hz, vz;
    const bool useB = op == D_ENCL || op == D_SPACE_OWN;
    if (A.size() + (useB ? B.size() : 0) >= 50000 && op != D_SPACE_OWN && !detail::in_worker()) dim_tiled(op, A, B, dmax, hr, vr, hz, vz);
    else {
        // one pass at dmax, piece by piece: a WIDTH or ENCLOSURE run lies inside one connected
        // piece of A, and a SPACE run shorter than dmax never crosses a gap of dmax or more
        std::vector<detail::TBox> rs; rs.reserve(A.size() + B.size());
        for (auto& b : A) if (okb(b)) rs.push_back({ b.x1, b.y1, b.x2, b.y2, 0 });
        if (useB) for (auto& b : B) if (okb(b)) rs.push_back({ b.x1, b.y1, b.x2, b.y2, 1 });
        detail::RowSweep sweep;
        auto leaf = [&](detail::TBox* b, detail::TBox* e) {
            bool ha = false, hb_ = false;
            for (auto* p = b; p < e; ++p) (p->w ? hb_ : ha) = true;
            if (!ha || (op != D_WIDTH && op != D_SPACE && !hb_)) return;      // nothing to report here
            row_runs(op, sweep, b, e, dmax, INT64_MIN, INT64_MAX, hr, hz);
            for (auto* p = b; p < e; ++p) { std::swap(p->x1, p->y1); std::swap(p->x2, p->y2); }
            row_runs(op, sweep, b, e, dmax, INT64_MIN, INT64_MAX, vr, vz);
        };
        if (!rs.empty()) detail::gap_split(rs.data(), rs.data() + rs.size(), (op == D_SPACE || op == D_SPACE_OWN) ? std::max<int64_t>(1, dmax) : 1, 1, true, 0, leaf);
        stack_runs(hr); stack_runs(vr);
    }
    for (auto& r : vr) r.b = Box{ r.b.y1, r.b.x1, r.b.y2, r.b.x2 };
    for (auto& e : vz) e = Edge{ e.y1, e.x1, e.y2, e.x2, e.side == 2 ? 0 : 1 };
    std::vector<Edge> zall = hz; zall.insert(zall.end(), vz.begin(), vz.end());
    std::vector<Edge> zc = edges_canon(std::move(zall));
    for (size_t k = 0; k < ds.size(); ++k) {                    // ... every threshold by filtering
        std::vector<Box> h, v;
        for (auto& r : hr) if (r.L < ds[k]) h.push_back(r.b);
        for (auto& r : vr) if (r.L < ds[k]) v.push_back(r.b);
        if (joined) { h.insert(h.end(), v.begin(), v.end()); v.clear(); }
        out[k].h = region_merge(h); out[k].v = region_merge(v);
        if (op == D_ENCL && ds[k] >= 1) out[k].e = zc;
    }
    return out;
}

std::vector<DimOut> dim_flat_own(const std::vector<Box>& A, const std::vector<Box>& own, const std::vector<int64_t>& ds) {
    return dim_flat(D_SPACE_OWN, A, own, ds);
}

std::vector<DimOut> dim_pixel_oracle(int op, const std::vector<Box>& A, const std::vector<Box>& B, const std::vector<int64_t>& ds) {
    std::vector<DimOut> out(ds.size());
    Box bb; std::vector<Box> AB = A; if (op == D_ENCL) AB.insert(AB.end(), B.begin(), B.end());
    if (!bbox_of(AB, bb) || ds.empty()) return out;
    const int64_t dmax = *std::max_element(ds.begin(), ds.end()), m = dmax + 2;
    const int64_t X0 = bb.x1 - m, Y0 = bb.y1 - m, W = bb.x2 - bb.x1 + 2 * m, H = bb.y2 - bb.y1 + 2 * m;
    std::vector<char> ga((size_t)(W * H), 0), gb((size_t)(W * H), 0);
    for (auto& r : A) if (okb(r)) for (int64_t y = r.y1; y < r.y2; ++y) for (int64_t x = r.x1; x < r.x2; ++x) ga[(y - Y0) * W + (x - X0)] = 1;
    if (op == D_ENCL) for (auto& r : B) if (okb(r)) for (int64_t y = r.y1; y < r.y2; ++y) for (int64_t x = r.x1; x < r.x2; ++x) gb[(y - Y0) * W + (x - X0)] = 1;
    auto inA = [&](int64_t x, int64_t y) { return x >= X0 && y >= Y0 && x < X0 + W && y < Y0 + H && ga[(y - Y0) * W + (x - X0)]; };
    auto inB = [&](int64_t x, int64_t y) { return x >= X0 && y >= Y0 && x < X0 + W && y < Y0 + H && gb[(y - Y0) * W + (x - X0)]; };
    static const int DX[4] = { 1, 0, -1, 0 }, DY[4] = { 0, 1, 0, -1 };
    for (size_t k = 0; k < ds.size(); ++k) {
        const int64_t d = ds[k];
        std::vector<Box> h, v; std::vector<Edge> e;
        for (int64_t y = Y0; y < Y0 + H; ++y) for (int64_t x = X0; x < X0 + W; ++x) {
            for (int dir = 0; dir < 4; ++dir) {
                if (op != D_ENCL && dir >= 2) break;   // symmetric checks: one direction per axis
                for (int64_t s = 1; s <= d; ++s) {     // marker (p, q = p + s*e), dist s <= d
                    const int64_t qx = x + s * DX[dir], qy = y + s * DY[dir];
                    bool ok;
                    auto between = [&](auto pred) { for (int64_t t = 1; t < s; ++t) if (!pred(x + t * DX[dir], y + t * DY[dir])) return false; return true; };
                    if (op == D_WIDTH) ok = s >= 2 && !inA(x, y) && !inA(qx, qy) && between([&](int64_t u, int64_t w) { return inA(u, w); });
                    else if (op == D_SPACE) ok = s >= 2 && inA(x, y) && inA(qx, qy) && between([&](int64_t u, int64_t w) { return !inA(u, w); });
                    else ok = inB(x, y) && inA(x, y) && !inA(qx, qy) && between([&](int64_t u, int64_t w) { return inA(u, w) && !inB(u, w); });
                    if (!ok) continue;
                    if (s == 1) {   // ENCL zero-length: unit edge between p and q, interior at p
                        if (dir == 0) e.push_back(Edge{ x + 1, y, x + 1, y + 1, 3 });
                        else if (dir == 2) e.push_back(Edge{ x, y, x, y + 1, 2 });
                        else if (dir == 1) e.push_back(Edge{ x, y + 1, x + 1, y + 1, 1 });
                        else e.push_back(Edge{ x, y, x + 1, y, 0 });
                        continue;
                    }
                    for (int64_t t = 1; t < s; ++t) {
                        int64_t u = x + t * DX[dir], w = y + t * DY[dir];
                        (dir % 2 == 0 ? h : v).push_back(Box{ u, w, u + 1, w + 1 });
                    }
                }
            }
        }
        out[k].h = region_merge(h); out[k].v = region_merge(v); out[k].e = edges_canon(std::move(e));
    }
    return out;
}

DimOut dim_xf(const Xf& t, const DimOut& o) {
    DimOut r;
    const bool swap = t.a == 0;   // 90 / 270 degrees (with or without mirror): rows <-> columns
    for (auto& b : o.h) (swap ? r.v : r.h).push_back(t.apply(b));
    for (auto& b : o.v) (swap ? r.h : r.v).push_back(t.apply(b));
    for (auto& e : o.e) r.e.push_back(xf_edge(t, e));
    return r;
}

DimResult hier_dim_legacy(const Dag& g, int op, const std::vector<int64_t>& ds, size_t max_elements) {
    DimResult R; R.ds = ds;
    R.cells.resize(g.cells.size());
    if (op != D_WIDTH && op != D_SPACE && op != D_ENCL) { R.error = "not a dimensional check"; return R; }
    if (ds.empty()) { R.error = "no thresholds"; return R; }
    for (auto d : ds) if (d < 1) { R.error = "thresholds must be >= 1 dbu"; return R; }
    auto t0 = std::chrono::steady_clock::now();
    TopoResult T; T.cells.resize(g.cells.size());
    try {
        HT h(g, op, T, max_elements);
        h.D = &R; h.ds = ds; h.halo = *std::max_element(ds.begin(), ds.end());
        // mutation testing only (test_hier_dim): HB_DIM_MUTATE=1 halo dmax-2 (dmax-1 is the tight bound for the closed test), =2 halo 0
        if (const char* mu = getenv("HB_DIM_MUTATE")) h.halo = atoi(mu) == 1 ? h.halo - 2 : 0;
        for (size_t c = 0; c < g.cells.size(); ++c) h.bbox((int)c);
        std::vector<int> roots = g.roots;
        if (roots.empty()) { std::vector<char> ref(g.cells.size(), 0);
            for (auto& c : g.cells) for (auto& p : c.pl) ref[p.child] = 1;
            for (size_t i = 0; i < g.cells.size(); ++i) if (!ref[i]) roots.push_back((int)i); }
        for (int r : roots) h.compute(r);
    } catch (const std::exception& e) { R.error = e.what(); }
    R.st = T.st;
    R.st.t_eval = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return R;
}

std::vector<DimOut> flatten_dim(const DimResult& r, int cell, size_t budget, bool& overflow) {
    std::vector<DimOut> o(r.ds.size()); overflow = false; size_t n = 0;
    std::function<void(int, const Xf&)> rec = [&](int c, const Xf& T) {
        if (overflow) return;
        const DimCell& t = r.cells[c];
        for (size_t k = 0; k < t.res.size(); ++k) {
            DimOut x = dim_xf(T, t.res[k]);
            n += x.h.size() + x.v.size() + x.e.size();
            o[k].h.insert(o[k].h.end(), x.h.begin(), x.h.end());
            o[k].v.insert(o[k].v.end(), x.v.begin(), x.v.end());
            o[k].e.insert(o[k].e.end(), x.e.begin(), x.e.end());
        }
        if (n > budget) { overflow = true; return; }
        for (auto& in : t.inst)
            for (int64_t r = 0; r < in.rows; ++r) for (int64_t k = 0; k < in.cols; ++k)
                rec(in.cell, T.compose(in.t.translated(k * in.ux + r * in.vx, k * in.uy + r * in.vy)));
    };
    rec(cell, Xf{});
    for (auto& x : o) { x.h = region_merge(x.h); x.v = region_merge(x.v); x.e = edges_canon(std::move(x.e)); }
    return o;
}

}  // namespace hb
