// box_select.cpp -- see box_select.hpp.  The relations are those of topo_select_body and
// classify_edge (design_topo_impl.f90, edge_cover.f90), box against box: how a layer is cut into
// boxes matters, so the lists come from the caller and are never merged here.
#include "box_select.hpp"
#include "gpu_flat_kernel.hpp"
#include "kernel_util.hpp"

namespace hb {
namespace flat {
using namespace detail;

Content content_of(const B32* v, size_t n) {
    const size_t G = 1u << 16, k = (n + G - 1) / G; std::vector<Content> h(k);
    auto mix = [](uint64_t x, uint64_t y) { const unsigned __int128 p = (unsigned __int128)x * y; return (uint64_t)p ^ (uint64_t)(p >> 64); };
    auto step = [&](Content& c, uint64_t w0, uint64_t w1) {
        c.a = mix(c.a ^ w0 ^ 0x9e3779b97f4a7c15ull, w1 ^ 0xe7037ed1a0b428dbull) + w0;
        c.b = (((c.b ^ w1) * 0xff51afd7ed558ccdull) << 29 | ((c.b ^ w1) * 0xff51afd7ed558ccdull) >> 35) + w0 * 0xc4ceb9fe1a85ec53ull; };
    blocks(n, G, [&](size_t i, size_t e) {
        Content c; for (size_t j = i; j < e; ++j) { uint64_t w[2]; std::memcpy(w, v + j, 16); step(c, w[0], w[1]); }
        h[i / G] = c; });
    Content r; for (auto& c : h) step(r, c.a, c.b);
    r.n = n; return r;
}

namespace {
// The grids of the last operands looked up in.  A selector deck asks many questions about the same
// few layers.  Bounded by HIERBOOL_GRID_CACHE_MB (default 512).
struct KeptGrid { Content c; std::shared_ptr<const Grid> g; };
std::mutex g_mu; std::vector<KeptGrid> g_grids;
size_t bytes_of(const Grid& g) { return 4 * (g.idx.capacity() + g.off.capacity()); }
std::shared_ptr<const Grid> grid_of(const B32* v, size_t n) {
    static const double lim = [] { const char* e = getenv("HIERBOOL_GRID_CACHE_MB"); return (e ? atof(e) : 512.0) * 1048576.0; }();
    const Content c = content_of(v, n);
    {
        std::lock_guard<std::mutex> lk(g_mu);
        for (size_t i = 0; i < g_grids.size(); ++i) if (g_grids[i].c == c) { std::rotate(g_grids.begin() + (long)i, g_grids.begin() + (long)i + 1, g_grids.end()); return g_grids.back().g; }
    }
    auto g = std::make_shared<Grid>(); g->build(v, n, 1);
    std::lock_guard<std::mutex> lk(g_mu);
    double tot = (double)bytes_of(*g); for (auto& k : g_grids) tot += (double)bytes_of(*k.g);
    while (tot > lim && !g_grids.empty()) { tot -= (double)bytes_of(*g_grids.front().g); g_grids.erase(g_grids.begin()); }
    if (tot <= lim) g_grids.push_back(KeptGrid{ c, g });
    return g;
}

enum { kInteract = 101, kCut = 103, kTouch = 105, kInside = 107, kOutside = 109, kInsideEdge = 111, kOutsideEdge = 113, kCoincIn = 115, kCoincOut = 117,
       kEqual = 119, kDisjoint = 121, kMeet = 123, kOverlaps = 125, kCovers = 127, kCoveredBy = 129, kContains = 131 };
enum : unsigned { OVER = 1, SIDE = 2, POINT = 4, INSIDE = 8, HOLDS = 16, SAME = 32, COVERS = 64, COVERED = 128, PROPER = 256 };

// how a and b (which meet) are related
inline unsigned relate(const B32& a, const B32& b) {
    const bool in = a.x1 >= b.x1 && a.y1 >= b.y1 && a.x2 <= b.x2 && a.y2 <= b.y2, holds = b.x1 >= a.x1 && b.y1 >= a.y1 && b.x2 <= a.x2 && b.y2 <= a.y2;
    const int32_t x1 = std::max(a.x1, b.x1), y1 = std::max(a.y1, b.y1), x2 = std::min(a.x2, b.x2), y2 = std::min(a.y2, b.y2);
    const bool rim = a.x1 == b.x1 || a.x2 == b.x2 || a.y1 == b.y1 || a.y2 == b.y2;
    unsigned f = (in ? (unsigned)INSIDE : 0u) | (holds ? (unsigned)HOLDS : 0u) | (in && holds ? (unsigned)SAME : 0u);
    bool side = false;
    if (x1 < x2 && y1 < y2) f |= OVER | (!in && !holds ? (unsigned)PROPER : 0u);
    else if (x1 < x2 || y1 < y2) { f |= SIDE; side = true; }
    else f |= POINT;
    if (in && (rim || side)) f |= COVERED;
    if (holds && (rim || side)) f |= COVERS;
    return f;
}
// is the answer of the operation settled by these relations?
inline bool settled(int base, unsigned f) {
    switch (base) {
    case kInteract: case kTouch: case kMeet: return f & OVER;
    case kInside: case kCut: return f & INSIDE;
    case kOutside: case kDisjoint: return f & (OVER | SIDE | POINT);
    case kEqual: return f & SAME;
    case kContains: return f & HOLDS;
    case kCovers: return f & COVERS;
    case kCoveredBy: return f & COVERED;
    default: return f & PROPER;
    }
}
inline bool holds(int base, unsigned f) {
    switch (base) {
    case kInteract: return f & OVER;
    case kInside: return f & INSIDE;
    case kOutside: case kDisjoint: return !(f & (OVER | SIDE | POINT));
    case kTouch: return (f & SIDE) && !(f & OVER);
    case kMeet: return (f & (SIDE | POINT)) && !(f & OVER);
    case kCut: return (f & OVER) && !(f & INSIDE);
    case kEqual: return f & SAME;
    case kContains: return f & HOLDS;
    case kCovers: return f & COVERS;
    case kCoveredBy: return f & COVERED;
    default: return f & PROPER;
    }
}

struct Run { int32_t s1, s2; uint8_t sides; };           // what covers an edge: 1 above / right of it, 2 below / left
// The answer for one edge.  t: the boxes of B that meet the box of the edge.
bool edge_is(const B32& a, int e, int base, const std::vector<B32>& t, std::vector<Run>& run) {
    const bool flat = e <= 1, up_is_in = e == 0 || e == 2;   // 0 bottom, 1 top, 2 left, 3 right
    const int32_t lo = flat ? a.x1 : a.y1, hi = flat ? a.x2 : a.y2, c = e == 0 ? a.y1 : e == 1 ? a.y2 : e == 2 ? a.x1 : a.x2;
    if (lo >= hi) return base == kInsideEdge || base == kOutsideEdge;
    run.clear(); bool touched = false;
    for (auto& b : t) {
        const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2, c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
        if (c < c1 || c > c2 || s2 < lo || s1 > hi) continue;
        touched = true; if (base == kOutsideEdge) return false;
        const uint8_t f = (uint8_t)((c < c2 ? 1 : 0) | (c > c1 ? 2 : 0));
        if (f && s1 < hi && s2 > lo && s1 < s2) run.push_back(Run{ s1, s2, f });
    }
    if (base == kOutsideEdge) return !touched;
    if (run.empty()) return false;
    if (run.size() > 1) std::sort(run.begin(), run.end(), [](const Run& p, const Run& q) { return p.s1 < q.s1; });
    int32_t p = lo, r1 = lo, r2 = lo; size_t k = 0;           // covered up to r1 on the one side, to r2 on the other
    while (p < hi) {
        for (; k < run.size() && run[k].s1 <= p; ++k) { if (run[k].sides & 1) r1 = std::max(r1, run[k].s2); if (run[k].sides & 2) r2 = std::max(r2, run[k].s2); }
        const bool up = r1 > p, down = r2 > p;
        if (base == kInsideEdge) { if (!up || !down) return false; }
        else if (up != down && (up == up_is_in) == (base == kCoincIn)) return true;
        int32_t n = hi; if (k < run.size()) n = std::min(n, run[k].s1);
        if (up) n = std::min(n, r1);
        if (down) n = std::min(n, r2);
        p = n;
    }
    return base == kInsideEdge;
}
// an edge as a box one unit thick, a unit shorter at both ends where it is long enough
B32 edge_box(const B32& a, int e) {
    B32 r;
    if (e <= 1) {
        const int32_t y = e == 0 ? a.y1 : a.y2; r = B32{ a.x1 + 1, y, a.x2 - 1, y + 1 };
        if (r.x2 <= r.x1) { r.x1 = a.x1; r.x2 = a.x2; if (r.x2 <= r.x1) r.x2 = r.x1 + 1; }
    } else {
        const int32_t x = e == 2 ? a.x1 : a.x2; r = B32{ x, a.y1 + 1, x + 1, a.y2 - 1 };
        if (r.y2 <= r.y1) { r.y1 = a.y1; r.y2 = a.y2; if (r.y2 <= r.y1) r.y2 = r.y1 + 1; }
    }
    return r;
}
}  // namespace

bool box_select(const B32* A, size_t na, const B32* B, size_t nb, int op, Result& out) {
    if (op < 101 || op > 132 || nb >= UINT32_MAX) return false;
    const int base = op - (op - 101) % 2; const bool neg = op != base;
    // which edges of a are selected, bit by bit
    auto edges_of = [&](const Grid& g, const B32& a) {
        static thread_local std::vector<B32> t; static thread_local std::vector<Run> run;
        t.clear(); query(B, g, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { t.push_back(b); });
        unsigned m = 0;
        for (int s = 0; s < 4; ++s) if (edge_is(a, s, base, t, run) != neg) m |= 1u << s;
        return (uint8_t)m;
    };
    if (gpu_box_select(A, na, B, nb, op, out, [&](const uint32_t* idx, size_t n, uint8_t* mask) {
            const std::shared_ptr<const Grid> g = nb ? grid_of(B, nb) : std::make_shared<const Grid>();
            blocks(n, 16, [&](size_t i, size_t e) { for (; i < e; ++i) mask[i] = edges_of(*g, A[idx[i]]); });
        })) return true;
    const std::shared_ptr<const Grid> gp = nb ? grid_of(B, nb) : std::make_shared<const Grid>(); const Grid& g = *gp;
    const bool edges = base >= kInsideEdge && base <= kCoincOut;
    const std::vector<Chunk> c = chunks(A, na, g);
    out = gather(c.size(), 1, [&](size_t k, size_t, std::vector<B32>& o) {
        for (size_t i = c[k].i; i < c[k].e; ++i) {
            const B32& a = A[i];
            if (!edges) {
                unsigned f = 0;
                cells(g, a.x1, a.y1, a.x2, a.y2, [&](const uint32_t* k, const uint32_t* z) {
                    for (; k < z; ++k) {
                        const B32& b = B[*k];
                        if (a.x1 > b.x2 || a.x2 < b.x1 || a.y1 > b.y2 || a.y2 < b.y1) continue;
                        f |= relate(a, b); if (settled(base, f)) return true;
                    }
                    return false; });
                if (holds(base, f) != neg) o.push_back(a);
                continue;
            }
            const unsigned m = edges_of(g, a);
            for (int s = 0; s < 4; ++s) if (m & (1u << s)) o.push_back(edge_box(a, s));
        }
    });
    return true;
}

namespace {
// Classify one edge s of box a simultaneously for all 4 base edge relations:
// bit 0: kInsideEdge, bit 1: kOutsideEdge, bit 2: kCoincIn, bit 3: kCoincOut
inline uint8_t edge_classify4(const B32& a, int e, const std::vector<B32>& t, std::vector<Run>& run) {
    const bool flat = e <= 1, up_is_in = e == 0 || e == 2;
    const int32_t lo = flat ? a.x1 : a.y1, hi = flat ? a.x2 : a.y2;
    const int32_t c = e == 0 ? a.y1 : e == 1 ? a.y2 : e == 2 ? a.x1 : a.x2;
    if (lo >= hi) return (1u << 0) | (1u << 1);
    run.clear();
    bool touched = false;
    for (const auto& b : t) {
        const int32_t s1 = flat ? b.x1 : b.y1, s2 = flat ? b.x2 : b.y2;
        const int32_t c1 = flat ? b.y1 : b.x1, c2 = flat ? b.y2 : b.x2;
        if (c < c1 || c > c2 || s2 < lo || s1 > hi) continue;
        touched = true;
        const uint8_t f = (uint8_t)((c < c2 ? 1 : 0) | (c > c1 ? 2 : 0));
        if (f && s1 < hi && s2 > lo && s1 < s2) run.push_back(Run{ s1, s2, f });
    }
    if (!touched) return (1u << 1);   // kOutsideEdge only
    if (run.empty()) return 0;
    if (run.size() > 1) std::sort(run.begin(), run.end(), [](const Run& p, const Run& q) { return p.s1 < q.s1; });
    bool all_in = true, any_cin = false, any_cout = false;
    int32_t p = lo, r1 = lo, r2 = lo;
    size_t k = 0;
    while (p < hi) {
        for (; k < run.size() && run[k].s1 <= p; ++k) {
            if (run[k].sides & 1) r1 = std::max(r1, run[k].s2);
            if (run[k].sides & 2) r2 = std::max(r2, run[k].s2);
        }
        const bool up = r1 > p, down = r2 > p;
        if (!up || !down) all_in = false;
        if (up != down) {
            if (up == up_is_in) any_cin = true;
            else any_cout = true;
        }
        int32_t n = hi;
        if (k < run.size()) n = std::min(n, run[k].s1);
        if (up) n = std::min(n, r1);
        if (down) n = std::min(n, r2);
        p = n;
    }
    return (uint8_t)((all_in ? 1u : 0u) | (any_cin ? 4u : 0u) | (any_cout ? 8u : 0u));
}

inline bool edge_bit_holds(int base, uint8_t cls4) {
    switch (base) {
    case kInsideEdge:  return (cls4 & 1u) != 0;
    case kOutsideEdge: return (cls4 & 2u) != 0;
    case kCoincIn:     return (cls4 & 4u) != 0;
    case kCoincOut:    return (cls4 & 8u) != 0;
    default:           return false;
    }
}
}  // namespace

bool box_select_batch(const B32* A, size_t na, const B32* B, size_t nb,
                      size_t n_ops, const int* ops, const int* keep_flags, int want_digest,
                      std::vector<Result>& outs, int64_t* counts_out,
                      int64_t* areas_out, int64_t* hsums_out, int64_t* hxors_out) {
    if (n_ops == 0 || !ops || !keep_flags || nb >= UINT32_MAX) return false;
    outs.assign(n_ops, Result{});
    bool any_box = false, any_edge = false;
    std::vector<int> bases(n_ops);
    std::vector<uint8_t> negs(n_ops), is_edges(n_ops);
    for (size_t k = 0; k < n_ops; ++k) {
        if (ops[k] < 101 || ops[k] > 132) return false;
        const int base = ops[k] - (ops[k] - 101) % 2;
        bases[k] = base;
        negs[k] = (ops[k] != base) ? 1 : 0;
        const bool ed = (base >= kInsideEdge && base <= kCoincOut);
        is_edges[k] = ed ? 1 : 0;
        if (ed) any_edge = true;
        else any_box = true;
        if (counts_out) counts_out[k] = 0;
        if (areas_out) areas_out[k] = 0;
        if (hsums_out) hsums_out[k] = 0;
        if (hxors_out) hxors_out[k] = 0;
    }
    if (na == 0) return true;

    const std::shared_ptr<const Grid> gp = nb ? grid_of(B, nb) : std::make_shared<const Grid>();
    const Grid& g = *gp;
    const std::vector<Chunk> c = chunks(A, na, g);
    const size_t nc = c.size();

    std::vector<std::unique_ptr<Sink>> sinks(n_ops);
    for (size_t k = 0; k < n_ops; ++k) {
        if (keep_flags[k]) sinks[k].reset(new Sink(nc));
    }
    std::vector<BoxDigest> chunk_dig(nc * n_ops);

    par_for(nc, true, 1, [&](size_t ci) {
        std::vector<std::vector<B32>> bufs(n_ops);
        for (size_t k = 0; k < n_ops; ++k) {
            if (keep_flags[k]) bufs[k].reserve(std::min<size_t>(4096, (c[ci].e - c[ci].i) * (is_edges[k] ? 2 : 1)));
        }
        std::vector<B32> t;
        std::vector<Run> run;
        BoxDigest* dg = &chunk_dig[ci * n_ops];

        for (size_t i = c[ci].i; i < c[ci].e; ++i) {
            const B32& a = A[i];
            unsigned f = 0;
            if (any_box && nb > 0) {
                cells(g, a.x1, a.y1, a.x2, a.y2, [&](const uint32_t* p, const uint32_t* z) {
                    for (; p < z; ++p) {
                        const B32& b = B[*p];
                        if (a.x1 > b.x2 || a.x2 < b.x1 || a.y1 > b.y2 || a.y2 < b.y1) continue;
                        f |= relate(a, b);
                        // Early-exit only when every requested box op is already settled
                        bool all_set = true;
                        for (size_t k = 0; k < n_ops; ++k) {
                            if (!is_edges[k] && !settled(bases[k], f)) { all_set = false; break; }
                        }
                        if (all_set) return true;
                    }
                    return false;
                });
            }
            uint8_t cls4[4] = { 2u, 2u, 2u, 2u };
            B32 eb[4];
            if (any_edge) {
                t.clear();
                if (nb > 0) query(B, g, a.x1, a.y1, a.x2, a.y2, [&](uint32_t, const B32& b) { t.push_back(b); });
                for (int s = 0; s < 4; ++s) {
                    cls4[s] = edge_classify4(a, s, t, run);
                    eb[s] = edge_box(a, s);
                }
            }
            for (size_t k = 0; k < n_ops; ++k) {
                if (!is_edges[k]) {
                    if (holds(bases[k], f) != (negs[k] != 0)) {
                        if (keep_flags[k]) bufs[k].push_back(a);
                        if (want_digest) dg[k].add(a.x1, a.y1, a.x2, a.y2);
                        else ++dg[k].n;
                    }
                } else {
                    for (int s = 0; s < 4; ++s) {
                        if (edge_bit_holds(bases[k], cls4[s]) != (negs[k] != 0)) {
                            const B32& e = eb[s];
                            if (keep_flags[k]) bufs[k].push_back(e);
                            if (want_digest) dg[k].add(e.x1, e.y1, e.x2, e.y2);
                            else ++dg[k].n;
                        }
                    }
                }
            }
        }
        for (size_t k = 0; k < n_ops; ++k) {
            if (keep_flags[k] && !bufs[k].empty()) sinks[k]->put(ci, bufs[k]);
        }
    });

    for (size_t k = 0; k < n_ops; ++k) {
        if (keep_flags[k]) outs[k] = sinks[k]->done();
        BoxDigest tot;
        for (size_t ci = 0; ci < nc; ++ci) tot.merge(chunk_dig[ci * n_ops + k]);
        if (counts_out) counts_out[k] = tot.n;
        if (areas_out)  areas_out[k]  = tot.area;
        if (hsums_out)  hsums_out[k]  = (int64_t)tot.hsum;
        if (hxors_out)  hxors_out[k]  = (int64_t)tot.hxor;
    }
    return true;
}

bool boxes_disjoint(const B32* A, size_t na) {
    if (na <= 1) return true;
    if (na >= UINT32_MAX) return false;
    Grid g;
    g.build(A, na, 6);
    std::atomic<bool> ov(false);
    const size_t ncell = (size_t)g.nx * (size_t)g.ny;
    blocks(ncell, 1024, [&](size_t c0, size_t c1) {
        if (ov.load(std::memory_order_relaxed)) return;
        std::vector<std::pair<int32_t, uint32_t>> s;
        std::vector<uint32_t> act;
        for (size_t c = c0; c < c1; ++c) {
            const uint32_t *b = g.idx.data() + g.off[c], *q = g.idx.data() + g.off[c + 1];
            const ptrdiff_t m = q - b;
            if (m <= 1) continue;
            if (m <= 24) {
                for (const uint32_t* p = b; p < q; ++p) {
                    const B32& ra = A[*p];
                    for (const uint32_t* r = p + 1; r < q; ++r) {
                        const B32& rb = A[*r];
                        if (ra.x1 < rb.x2 && rb.x1 < ra.x2 && ra.y1 < rb.y2 && rb.y1 < ra.y2) {
                            ov.store(true, std::memory_order_relaxed);
                            return;
                        }
                    }
                }
                continue;
            }
            s.clear(); act.clear();
            for (const uint32_t* p = b; p < q; ++p) s.push_back({ A[*p].x1, *p });
            std::sort(s.begin(), s.end());
            for (const auto& x : s) {
                const B32& rb = A[x.second];
                size_t k = 0;
                for (uint32_t j : act) {
                    const B32& ra = A[j];
                    if (ra.x2 <= x.first) continue;   // positive-area overlap requires ra.x2 > rb.x1
                    act[k++] = j;
                    if (ra.y1 < rb.y2 && rb.y1 < ra.y2) {
                        ov.store(true, std::memory_order_relaxed);
                        return;
                    }
                }
                act.resize(k);
                act.push_back(x.second);
            }
        }
    });
    return !ov.load(std::memory_order_relaxed);
}

void box_select_drop_cache() {
    std::lock_guard<std::mutex> lk(g_mu);
    g_grids.clear();
}

}  // namespace flat
}  // namespace hb
