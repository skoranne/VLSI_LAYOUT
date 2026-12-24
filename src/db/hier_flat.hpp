#pragma once
// hier_flat.hpp -- flat evaluation behind hier_topo / hier_dim (hier_flat.cpp), and the parallel
// walk that writes the flat boxes of a cell hierarchy.
#include "hier_topo.hpp"
#include "hier_prune.hpp"
#include "region_split.hpp"
#include <stdexcept>

namespace hb {

// Set (per thread) by a caller that only wants the flat boxes of the result: the operation may then
// return them all in the root cell instead of a hierarchy.
bool& flat_result_wanted();
// the root to evaluate flat, or -1 when the hierarchical plan is the better one (or is asked for)
int flat_root(const Dag& g, bool useB);
void flat_dim(const Dag& g, int root, int op, const std::vector<int64_t>& ds, DimResult& R);
void flat_topo(const Dag& g, int root, int op, const TopoParam& P, TopoResult& R);
void flat_cache_drop();
// topo_flat of large box lists, in parallel; the same result
TopoOut topo_flat_par(std::vector<Box> A, std::vector<Box> B, int op, const TopoParam& P);

namespace detail {
inline Box grow(const Box& b, int64_t d) { return Box{ b.x1 - d, b.y1 - d, b.x2 + d, b.y2 + d }; }

// Src: const std::vector<Box>& boxes(int cell), size_t places(int cell), Place place(int cell, size_t q)
template <class Src> struct FlatWalk {
    const Src& s; std::vector<int64_t> n;       // flat boxes of every cell; -1: not counted yet
    FlatWalk(const Src& src, size_t cells) : s(src), n(cells, -1) {}
    int64_t count(int c) {
        if (n[(size_t)c] >= 0) return n[(size_t)c];
        int64_t t = (int64_t)s.boxes(c).size();
        for (size_t q = 0; q < s.places(c); ++q) {
            const Place p = s.place(c, q); int64_t m = 0; const int64_t k = count(p.child);
            if (__builtin_mul_overflow(p.cols, p.rows, &m) || __builtin_mul_overflow(m, k, &m) || __builtin_add_overflow(t, m, &t)) throw std::runtime_error("result too large");
        }
        return n[(size_t)c] = t;
    }
    // a piece of the output: own boxes [i0, i1) of a cell (in == -1), its placements [i0, i1) (-2), or
    // elements [i0, i1) of one placement
    struct Job { int cell; Xf t; int64_t in, i0, i1, off; };
    static constexpr int64_t kJob = 65536;
    void jobs(int c, const Xf& t, int64_t& off, std::vector<Job>& js) const {
        const int64_t nb = (int64_t)s.boxes(c).size();
        for (int64_t i = 0; i < nb; i += kJob) { const int64_t j = std::min(i + kJob, nb); js.push_back(Job{ c, t, -1, i, j, off }); off += j - i; }
        int64_t q0 = 0, o0 = off;                    // small placements go together
        auto flush = [&](size_t q) { if (off > o0) js.push_back(Job{ c, t, -2, q0, (int64_t)q, o0 }); q0 = (int64_t)q; o0 = off; };
        for (size_t q = 0; q < s.places(c); ++q) {
            const Place p = s.place(c, q); const int64_t cn = n[(size_t)p.child], ne = p.cols * p.rows;
            if (!cn) continue;
            if (cn <= kJob / ne) { off += cn * ne; if (off - o0 >= kJob) flush(q + 1); continue; }
            flush(q); q0 = (int64_t)q + 1;
            if (cn > kJob) { for (int64_t e = 0; e < ne; ++e) jobs(p.child, t.compose(elem_xf(p, e % p.cols, e / p.cols)), off, js); o0 = off; continue; }
            const int64_t st = std::max<int64_t>(1, kJob / cn);
            for (int64_t e = 0; e < ne; e += st) { const int64_t f = std::min(e + st, ne); js.push_back(Job{ c, t, (int64_t)q, e, f, off }); off += (f - e) * cn; }
            o0 = off;
        }
        flush(s.places(c));
    }
    template <class Put> int64_t walk(int c, const Xf& t, int64_t o, Put& put) const {
        for (const auto& b : s.boxes(c)) put(o++, t.apply(b));
        for (size_t q = 0; q < s.places(c); ++q) o = placed(c, q, t, o, put);
        return o;
    }
    template <class Put> int64_t placed(int c, size_t q, const Xf& t, int64_t o, Put& put) const {
        const Place p = s.place(c, q);
        if (n[(size_t)p.child]) for (int64_t r = 0; r < p.rows; ++r) for (int64_t k = 0; k < p.cols; ++k) o = walk(p.child, t.compose(elem_xf(p, k, r)), o, put);
        return o;
    }
    // put(i, box) for every flat box i of the roots, in parallel; count() of the roots first
    template <class Put> void run(const std::vector<int>& roots, Put&& put) const {
        std::vector<Job> js; int64_t off = 0;
        for (int r : roots) jobs(r, Xf{}, off, js);
        par_for(js.size(), true, 1, [&](size_t i) {
            const Job& j = js[i]; int64_t o = j.off;
            if (j.in == -1) { const auto& v = s.boxes(j.cell); for (int64_t k = j.i0; k < j.i1; ++k) put(o++, j.t.apply(v[(size_t)k])); return; }
            if (j.in == -2) { for (int64_t q = j.i0; q < j.i1; ++q) o = placed(j.cell, (size_t)q, j.t, o, put); return; }
            const Place p = s.place(j.cell, (size_t)j.in);
            for (int64_t e = j.i0; e < j.i1; ++e) o = walk(p.child, j.t.compose(elem_xf(p, e % p.cols, e / p.cols)), o, put);
        });
    }
};
}  // namespace detail
}  // namespace hb
