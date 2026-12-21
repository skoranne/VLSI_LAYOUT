#pragma once
// hier_prune.hpp -- the pruning arithmetic shared by the hierarchical engines (hier_topo.cpp,
// hier_min.cpp).  Specification and proofs: lean/HierBoolean/Prune.lean (fdiv_spec, cdiv_spec,
// range1_correct, elems_complete, array_corners, covl_iso).  One copy only, so the transcription
// checks (range1_selfcheck, bbox_selfcheck) cover every user.
#include "hier_engine.hpp"
#include <algorithm>
#include <cstdint>

namespace hb {
namespace detail {

// closed boxes meet (corner contact included)
inline bool covl(const Box& a, const Box& b) {
    return a.x1 <= b.x2 && b.x1 <= a.x2 && a.y1 <= b.y2 && b.y1 <= a.y2;
}
// closed intersection dimensions: dx, dy >= 0 iff the closed boxes meet; > 0 iff they share length
inline void cdims(const Box& a, const Box& b, int64_t& dx, int64_t& dy) {
    dx = std::min(a.x2, b.x2) - std::max(a.x1, b.x1);
    dy = std::min(a.y2, b.y2) - std::max(a.y1, b.y1);
}
inline Xf elem_xf(const Place& p, int64_t k, int64_t r) { return p.t.translated(k * p.ux + r * p.vx, k * p.uy + r * p.vy); }
// floor / ceil division (d > 0)
inline int64_t fdiv(int64_t a, int64_t d) { return a >= 0 ? a / d : -((-a + d - 1) / d); }
inline int64_t cdiv(int64_t a, int64_t d) { return a >= 0 ? (a + d - 1) / d : -((-a) / d); }
// integer closed box containing T^-1(w)
inline Box inv_window(const Xf& T, const Box& w) {
    Box s{ w.x1 - T.tx, w.y1 - T.ty, w.x2 - T.tx, w.y2 - T.ty };
    if (T.m != 1) s = Box{ fdiv(s.x1, T.m), fdiv(s.y1, T.m), cdiv(s.x2, T.m), cdiv(s.y2, T.m) };
    Xf L; L.a = T.a; L.b = T.c; L.c = T.b; L.d = T.d;   // L^-1 = L^T
    return L.apply(s);
}
// k with k*step in [lo, hi], clamped to [0, n-1]; returns false if empty
inline bool range1(int64_t lo, int64_t hi, int64_t step, int64_t n, int64_t& k0, int64_t& k1) {
    if (step == 0) { if (lo <= 0 && 0 <= hi) { k0 = 0; k1 = n - 1; return n > 0; } return false; }
    if (step > 0) { k0 = cdiv(lo, step); k1 = fdiv(hi, step); }
    else { k0 = cdiv(-hi, -step); k1 = fdiv(-lo, -step); }
    k0 = std::max<int64_t>(k0, 0); k1 = std::min<int64_t>(k1, n - 1);
    return k0 <= k1;
}
// elements (k, r) of placement p whose box b0 + offset(k, r) meets the closed window wc, where
// b0 is the child's hull at element 0 in parent coordinates
template <class F> inline void elems_in(const Place& p, const Box& b0, const Box& wc, F&& f) {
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

}  // namespace detail
}  // namespace hb
