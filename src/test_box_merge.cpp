// Compares boxmerge::merge with Boost.Polygon: the same rectangles, for random sets of boxes.
#include <boost/polygon/polygon.hpp>
#include <chrono>
#include <cstdio>
#include <random>
#include <tuple>
#include "box_merge.hpp"
namespace bp = boost::polygon;
using R = bp::rectangle_data<int32_t>;
using T = std::tuple<int, int, int, int>;
static std::vector<R> boost_merge(const std::vector<boxmerge::B>& v) {
  bp::polygon_90_set_data<int32_t> s; std::vector<R> r;
  for (const auto& b : v) s.insert(R(b.x1, b.y1, b.x2, b.y2));
  s.get_rectangles(r); return r;
}
static std::vector<T> sorted(const std::vector<R>& v) {
  std::vector<T> t; for (const auto& r : v) t.emplace_back(bp::xl(r), bp::yl(r), bp::xh(r), bp::yh(r));
  std::sort(t.begin(), t.end()); return t;
}
int main() {
  using clk = std::chrono::steady_clock;
  int bad = 0, taken = 0, refused = 0, with_rest = 0; double tb = 0, tn = 0;
  for (int seed = 0; seed < 3000; ++seed) {
    std::mt19937 g(seed);
    const auto u = [&](int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(g); };
    const int n = seed % 100 == 0 ? 20000 : u(2, 400), step = u(1, 3) * 5, big = u(1, 12);
    // from sparse to crowded; coordinates on a coarse grid so that edges and corners meet often
    const int span = std::max(4, int(std::sqrt(double(n)) * big * (0.3 + 0.1 * u(0, 40))));
    const int off = seed % 7 == 0 ? 2147483647 - (span + big + 2) * step : seed % 7 == 1 ? -2147483647 : -span * step / 2;
    std::vector<boxmerge::B> v;
    for (int i = 0; i < n; ++i) {
      if (i && u(0, 9) == 0) { v.push_back(v[u(0, i - 1)]); continue; }
      const int x = u(0, span), y = u(0, span), w = u(1, big), h = u(1, big);
      v.push_back({off + x * step, off + y * step, off + (x + w) * step, off + (y + h) * step});
    }
    std::vector<R> r; std::vector<boxmerge::B> rest;
    auto t0 = clk::now();
    const bool ok = boxmerge::merge(v.data(), v.size(), r, rest);
    if (ok && !rest.empty()) { ++with_rest; auto q = boost_merge(rest); r.insert(r.end(), q.begin(), q.end()); }
    auto t1 = clk::now();
    auto ref = boost_merge(v);
    auto t2 = clk::now();
    if (!ok) { ++refused; continue; }
    ++taken; tn += std::chrono::duration<double>(t1 - t0).count(); tb += std::chrono::duration<double>(t2 - t1).count();
    if (sorted(r) != sorted(ref)) { if (++bad < 5) printf("seed %d: %zu rectangles, Boost %zu\n", seed, r.size(), ref.size()); }
  }
  std::vector<R> r; std::vector<boxmerge::B> rest, z{{0, 0, 5, 5}, {3, 3, 3, 9}};
  if (boxmerge::merge(z.data(), 2, r, rest) || !r.empty()) { printf("a box without area was accepted\n"); ++bad; }
  printf("test_box_merge: %d sets, %d with large groups, %d refused, failures %d (%.3f s, Boost %.3f s)\n",
         taken, with_rest, refused, bad, tn, tb);
  return bad != 0 || taken < 2000 || with_rest == 0;
}
