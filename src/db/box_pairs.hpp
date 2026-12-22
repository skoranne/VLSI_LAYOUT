// box_pairs.hpp -- pairs of touching boxes of two sets without testing all pairs.
// k-d recursion on the box coordinates; O(n log n + k) unless many boxes cross each other.
#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
namespace boxpairs {
struct B { int64_t x1, y1, x2, y2; int id; };

namespace detail {
constexpr int64_t INF = INT64_MAX;
// region: the pairs whose intersection has its lower left corner in [x0,x1) x [y0,y1)
template <class F>
void rec(std::vector<B>& a, std::vector<B>& b, int64_t x0, int64_t y0, int64_t x1, int64_t y1, int depth, F& f) {
    if (a.empty() || b.empty()) return;
    const size_t n = a.size() + b.size();
    if (a.size() * b.size() > 1024 && depth < 60) {
        // cut each axis at the median lower edge; keep the cut that copies fewer boxes
        size_t best = SIZE_MAX; int axis = -1; int64_t cut = 0;
        for (int ax = 0; ax < 2; ++ax) {
            std::vector<int64_t> c; c.reserve(n);
            for (const auto* v : {&a, &b}) for (const B& r : *v) {
                int64_t lo = ax ? r.y1 : r.x1;
                if (lo > (ax ? y0 : x0)) c.push_back(lo);
            }
            if (c.empty()) continue;
            std::nth_element(c.begin(), c.begin() + c.size() / 2, c.end());
            int64_t m = c[c.size() / 2];
            size_t l = 0, h = 0;
            for (const auto* v : {&a, &b}) for (const B& r : *v) {
                l += (ax ? r.y1 : r.x1) < m; h += (ax ? r.y2 : r.x2) >= m;
            }
            if (std::max(l, h) < n && l + h < best) { best = l + h; axis = ax; cut = m; }
        }
        if (axis >= 0) {
            for (int side = 0; side < 2; ++side) {
                std::vector<B> sa, sb;
                auto pick = [&](const std::vector<B>& v, std::vector<B>& o) {
                    for (const B& r : v)
                        if (side == 0 ? (axis ? r.y1 : r.x1) < cut : (axis ? r.y2 : r.x2) >= cut) o.push_back(r);
                };
                pick(a, sa); pick(b, sb);
                rec(sa, sb, side && !axis ? cut : x0, side && axis ? cut : y0,
                    !side && !axis ? cut : x1, !side && axis ? cut : y1, depth + 1, f);
            }
            return;
        }
    }
    for (const B& p : a) for (const B& q : b) {
        int64_t lx = std::max(p.x1, q.x1), ly = std::max(p.y1, q.y1);
        if (lx > std::min(p.x2, q.x2) || ly > std::min(p.y2, q.y2)) continue;
        if (lx >= x0 && lx < x1 && ly >= y0 && ly < y1) f(p.id, q.id);
    }
}
}  // namespace detail

// f(ida, idb) once for every pair (a, b) of closed boxes that have a common point
template <class F>
void for_each_touching(std::vector<B> a, std::vector<B> b, F f) {
    detail::rec(a, b, -detail::INF, -detail::INF, detail::INF, detail::INF, 0, f);
}
}  // namespace boxpairs
