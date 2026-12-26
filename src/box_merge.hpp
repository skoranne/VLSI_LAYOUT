// File    : box_merge.hpp
// Purpose : Union of boxes as the same rectangles Boost.Polygon's get_rectangles makes, without
//           its global sort and tree. Boxes that touch are grouped first; on real layers nearly all
//           groups are a few boxes, and the slabs of such a group are found directly. The slabs of
//           a union depend only on the shape they belong to, so groups can be done one by one.
//           Groups that are too large are left to the caller.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstddef>
#include <vector>

namespace boxmerge {

struct B { int32_t x1, y1, x2, y2; };   // same layout as c_box

inline int32_t root(std::vector<int32_t>& p, int32_t i) {
  while (p[i] != i) { p[i] = p[p[i]]; i = p[i]; }
  return i;
}

// Slabs of one group: cut at every y where the union changes; the runs in x are maximal.
// `g` is overwritten.
template <class Out> void small_group(B* g, size_t k, std::vector<int32_t>& cuts,
                                      std::vector<B>& open, std::vector<B>& now, Out&& out) {
  cuts.clear(); open.clear();
  for (size_t i = 0; i < k; ++i) { cuts.push_back(g[i].y1); cuts.push_back(g[i].y2); }
  std::sort(cuts.begin(), cuts.end());
  cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
  std::sort(g, g + k, [](const B& a, const B& b) { return a.x1 < b.x1; });
  for (size_t c = 0; c + 1 < cuts.size(); ++c) {
    const int32_t ya = cuts[c], yb = cuts[c + 1];
    now.clear();
    for (size_t i = 0; i < k; ++i) {
      if (g[i].y1 > ya || g[i].y2 < yb) continue;
      if (!now.empty() && g[i].x1 <= now.back().x2) now.back().x2 = std::max(now.back().x2, g[i].x2);
      else now.push_back(B{g[i].x1, ya, g[i].x2, yb});
    }
    // both lists are sorted by x1: a slab with the same run goes on, any other ends here
    size_t j = 0;
    for (B& r : now) {
      while (j < open.size() && open[j].x1 < r.x1) out(open[j++]);
      if (j < open.size() && open[j].x1 == r.x1) {
        if (open[j].x2 == r.x2) r.y1 = open[j].y1; else out(open[j]);
        ++j;
      }
    }
    while (j < open.size()) out(open[j++]);
    open.swap(now);
  }
  for (const B& r : open) out(r);
}

// Merges boxes a[0..n) into `res`. Boxes of groups with more than kSmall members go to `rest`
// unchanged. Returns false, with nothing done, when the boxes do not suit this method.
constexpr size_t kSmall = 64;
template <class Rect> bool merge(const B* a, size_t n, std::vector<Rect>& res, std::vector<B>& rest) {
  if (n < 2 || n > (size_t(1) << 30)) return false;
  int64_t x0 = a[0].x1, y0 = a[0].y1, x1 = a[0].x2, y1 = a[0].y2;
  for (size_t i = 0; i < n; ++i) {
    if (a[i].x2 <= a[i].x1 || a[i].y2 <= a[i].y1) return false;
    x0 = std::min<int64_t>(x0, a[i].x1); x1 = std::max<int64_t>(x1, a[i].x2);
    y0 = std::min<int64_t>(y0, a[i].y1); y1 = std::max<int64_t>(y1, a[i].y2);
  }
  // a grid of about n cells; a box is entered in every cell it touches
  int64_t side = 1;
  while (side * side < int64_t(n)) ++side;
  const int64_t cw = (x1 - x0) / side + 1, ch = (y1 - y0) / side + 1;
  const auto cx = [&](int32_t v) { return (v - x0) / cw; };
  const auto cy = [&](int32_t v) { return (v - y0) / ch; };
  std::vector<uint32_t> start(size_t(side * side) + 1, 0);
  size_t entries = 0;
  for (size_t i = 0; i < n; ++i) {
    const int64_t a0 = cx(a[i].x1), a1 = cx(a[i].x2), b0 = cy(a[i].y1), b1 = cy(a[i].y2);
    entries += size_t((a1 - a0 + 1) * (b1 - b0 + 1));
    if (entries > 16 * n + 1024) return false;
    for (int64_t y = b0; y <= b1; ++y) for (int64_t x = a0; x <= a1; ++x) ++start[size_t(y * side + x) + 1];
  }
  uint64_t pairs = 0;
  for (size_t c = 1; c < start.size(); ++c) { pairs += uint64_t(start[c]) * start[c]; start[c] += start[c - 1]; }
  if (pairs > 256 * uint64_t(n) + 65536) return false;
  std::vector<int32_t> cell(entries), parent(n);
  std::vector<uint32_t> at(start.begin(), start.end() - 1);
  for (size_t i = 0; i < n; ++i) {
    parent[i] = int32_t(i);
    const int64_t a0 = cx(a[i].x1), a1 = cx(a[i].x2), b0 = cy(a[i].y1), b1 = cy(a[i].y2);
    for (int64_t y = b0; y <= b1; ++y) for (int64_t x = a0; x <= a1; ++x) {
      const size_t c = size_t(y * side + x);
      for (uint32_t e = start[c]; e < at[c]; ++e) {
        const B& b = a[cell[e]];
        if (b.x1 > a[i].x2 || b.x2 < a[i].x1 || b.y1 > a[i].y2 || b.y2 < a[i].y1) continue;
        const int32_t p = root(parent, int32_t(i)), q = root(parent, cell[e]);
        if (p != q) parent[std::max(p, q)] = std::min(p, q);
      }
      cell[at[c]++] = int32_t(i);
    }
  }
  // members of each group side by side (counting sort on the root)
  std::vector<uint32_t> first(n + 1, 0);
  for (size_t i = 0; i < n; ++i) { parent[i] = root(parent, int32_t(i)); ++first[size_t(parent[i]) + 1]; }
  for (size_t i = 0; i < n; ++i) first[i + 1] += first[i];
  std::vector<B> g(n);
  { std::vector<uint32_t> put(first.begin(), first.end() - 1);
    for (size_t i = 0; i < n; ++i) g[put[parent[i]]++] = a[i]; }
  std::vector<int32_t> cuts; std::vector<B> open, now;
  res.reserve(n);
  const auto out = [&](const B& r) { res.emplace_back(r.x1, r.y1, r.x2, r.y2); };
  for (size_t i = 0; i < n; ++i) {
    const size_t k = first[i + 1] - first[i];
    if (k == 0) continue;
    if (k == 1) out(g[first[i]]);
    else if (k <= kSmall) small_group(&g[first[i]], k, cuts, open, now, out);
    else rest.insert(rest.end(), g.begin() + first[i], g.begin() + first[i + 1]);
  }
  return true;
}
}  // namespace boxmerge
