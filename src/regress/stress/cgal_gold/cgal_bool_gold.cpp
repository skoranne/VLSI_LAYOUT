// File   : cgal_bool_gold.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: exact CGAL (Epeck, Polygon_set_2) golden reference for the any-angle Booleans.
//
//   cgal_bool_gold clip.json [--cand ours|kl] [--bound H] [--assert]
//
// clip.json (regress/anyangle/gold format): "A", "B": lists of rings (raw input shapes, union
// = covered by any shape); "<cand>": {"OR"|"AND"|"NOT"|"XOR"|"BNOTA": [rings]} candidate results
// (interior-disjoint pieces or polygons-with-holes rings, membership by even-odd over all rings).
// Per op: E = A op B exactly; C = candidate (even-odd region of its rings). Reports
//   area(E), dA = area(C xor E) (exact rationals), and the tube check
//   C  subset  E (+) S_H      and      E (-) S_H  subset  C       (S_H = [-H,H]^2, exact)
// i.e. every point of C xor E lies within Linf distance H of the boundary of E, slivers thinner
// than 2H may vanish. One snap rounding of A u B gives H = 1/2 dbu; a depth-k chain k/2.
// --assert: exit 1 if a tube check fails.
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Boolean_set_operations_2.h>
#include <CGAL/Polygon_set_2.h>
#include <CGAL/minkowski_sum_2.h>
#include <CGAL/convex_hull_2.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef K::FT FT;
typedef K::Point_2 P2;
typedef CGAL::Polygon_2<K> Poly;
typedef CGAL::Polygon_with_holes_2<K> PWH;
typedef CGAL::Polygon_set_2<K> PSet;
typedef std::vector<std::pair<long long, long long>> Ring;

// ---- minimal JSON reader for this format (objects, arrays, integers)
struct J {
    enum T { NUM, ARR, OBJ } t = NUM;
    long long v = 0;
    std::vector<J> a;
    std::vector<std::pair<std::string, J>> o;
    const J* get(const std::string& k) const { for (auto& p : o) if (p.first == k) return &p.second; return nullptr; }
};
static void ws(const char*& s) { while (*s && std::strchr(" \t\r\n", *s)) ++s; }
static J parse(const char*& s) {
    ws(s); J j;
    if (*s == '[') {
        j.t = J::ARR; ++s; ws(s);
        if (*s == ']') { ++s; return j; }
        for (;;) { j.a.push_back(parse(s)); ws(s); if (*s == ',') { ++s; continue; } if (*s == ']') { ++s; break; } throw std::runtime_error("json ["); }
    } else if (*s == '{') {
        j.t = J::OBJ; ++s; ws(s);
        if (*s == '}') { ++s; return j; }
        for (;;) {
            ws(s); if (*s != '"') throw std::runtime_error("json key");
            const char* e = std::strchr(s + 1, '"'); std::string k(s + 1, e); s = e + 1; ws(s);
            if (*s != ':') throw std::runtime_error("json :"); ++s;
            j.o.push_back({ k, parse(s) }); ws(s);
            if (*s == ',') { ++s; continue; } if (*s == '}') { ++s; break; } throw std::runtime_error("json {");
        }
    } else {
        char* e; j.v = std::strtoll(s, &e, 10);
        if (e == s) throw std::runtime_error("json number"); s = e;
    }
    return j;
}
static std::vector<Ring> rings(const J* j) {
    std::vector<Ring> R;
    if (!j) return R;
    for (auto& r : j->a) { Ring q; for (auto& p : r.a) q.push_back({ p.a[0].v, p.a[1].v }); if (q.size() >= 3) R.push_back(q); }
    return R;
}
static Poly to_poly(const Ring& r) {
    Poly p;
    for (auto& v : r) if (p.is_empty() || *(p.vertices_end() - 1) != P2(v.first, v.second)) p.push_back(P2(v.first, v.second));
    if (p.size() > 1 && p[0] == p[p.size() - 1]) p.erase(p.vertices_end() - 1);
    return p;
}
// split a ring at repeated vertices (pinch points, e.g. two pieces touching at a corner) into
// sub-rings; each closed sub-loop is popped from the stack when its start vertex recurs
static std::vector<Ring> split_pinches(const Ring& r) {
    std::vector<Ring> out;
    Ring st;
    for (auto& v : r) {
        if (!st.empty() && st.back() == v) continue;
        size_t k = st.size();
        for (size_t i = 0; i < st.size(); ++i) if (st[i] == v) { k = i; break; }
        if (k < st.size()) {
            Ring loop(st.begin() + (long)k, st.end());
            if (loop.size() >= 3) out.push_back(loop);
            st.resize(k + 1);
        } else st.push_back(v);
    }
    if (st.size() >= 3) out.push_back(st);
    return out;
}
static std::vector<Ring> simple_rings(const std::vector<Ring>& R) {
    std::vector<Ring> out;
    for (auto& r : R) for (auto& q : split_pinches(r)) out.push_back(q);
    return out;
}
// even-odd region of a non-simple ring = XOR of its fan triangles (v0, vi, vi+1)
static PSet fan_evenodd(const Poly& p) {
    PSet S;
    for (size_t i = 1; i + 1 < p.size(); ++i) {
        Poly t; t.push_back(p[0]); t.push_back(p[i]); t.push_back(p[i + 1]);
        if (t.area() == 0) continue;
        if (t.orientation() == CGAL::CLOCKWISE) t.reverse_orientation();
        S.symmetric_difference(t);
    }
    return S;
}
// all-fan mode: every ring enters as XOR of its fan triangles (always simple polygons). The
// retry path when CGAL's arrangement throws on a degenerate ring (pinch/antenna/hole touching the
// outer ring: Arrangement_on_surface_2 "number_of_outer_ccbs() == 1"). Even-odd semantics only.
static bool g_fan = false;
// union of shapes (input semantics: covered by any ring); self-intersecting rings are split
// into simple pieces by the even-odd rule through a symmetric-difference fold
static PSet union_of(const std::vector<Ring>& R0) {
    PSet S;
    for (auto& r : simple_rings(R0)) {
        Poly p = to_poly(r);
        if (p.size() < 3 || p.area() == 0) continue;
        if (g_fan || !p.is_simple()) { S.join(fan_evenodd(p)); continue; }     // self-intersecting shape
        if (p.orientation() == CGAL::CLOCKWISE) p.reverse_orientation();
        S.join(p);
    }
    return S;
}
static PSet evenodd_of(const std::vector<Ring>& R0) {
    PSet S;
    for (auto& r : simple_rings(R0)) {
        Poly p = to_poly(r);
        if (p.size() < 3 || p.area() == 0) continue;
        if (g_fan || !p.is_simple()) { S.symmetric_difference(fan_evenodd(p)); continue; }
        if (p.orientation() == CGAL::CLOCKWISE) p.reverse_orientation();
        S.symmetric_difference(p);
    }
    return S;
}
// Boundary of a set straight from its arrangement: the halfedges with the set on their left
// (contained face) and the complement on their right. Extracting polygons_with_holes instead
// trips CGAL's "number_of_outer_ccbs() == 1" precondition when pieces touch at a point (XOR
// results are full of such pinches), so neither area nor dilation goes through PWH.
template <class F> static void each_boundary_edge(const PSet& S, F f) {
    const auto& arr = S.arrangement();
    for (auto he = arr.halfedges_begin(); he != arr.halfedges_end(); ++he)
        if (he->face()->contained() && !he->twin()->face()->contained()) f(he->source()->point(), he->target()->point());
}
// exact value rounded once (to_double of a lazy number is only interval-accurate)
static double dbl(const FT& x) { return CGAL::to_double(CGAL::exact(x)); }
static FT area(const PSet& S) {
    FT a2 = 0;
    each_boundary_edge(S, [&](const P2& p, const P2& q) { a2 += p.x() * q.y() - q.x() * p.y(); });
    return a2 / 2;
}
// S (+) [-h,h]^2 = S  u  (e (+) square) over the boundary edges e; each is the convex hexagon
// hull{p +- h, q +- h}
static PSet dilate(const PSet& S, const FT& h) {
    std::vector<Poly> hex;
    each_boundary_edge(S, [&](const P2& p, const P2& q) {
        std::vector<P2> c, hull;
        for (const P2& v : { p, q })
            for (int sx : { -1, 1 }) for (int sy : { -1, 1 }) c.push_back(P2(v.x() + sx * h, v.y() + sy * h));
        CGAL::convex_hull_2(c.begin(), c.end(), std::back_inserter(hull));
        hex.push_back(Poly(hull.begin(), hull.end()));
    });
    PSet R = S;
    if (!hex.empty()) R.join(hex.begin(), hex.end());
    return R;
}
static PSet erode(const PSet& S, const FT& h, const CGAL::Bbox_2& bb) {
    // E (-) S_H = frame \ ((frame \ E) (+) S_H), frame enlarged by 4H
    const FT m = 4 * h + 4;
    Poly fr;
    fr.push_back(P2(FT(bb.xmin()) - m, FT(bb.ymin()) - m)); fr.push_back(P2(FT(bb.xmax()) + m, FT(bb.ymin()) - m));
    fr.push_back(P2(FT(bb.xmax()) + m, FT(bb.ymax()) + m)); fr.push_back(P2(FT(bb.xmin()) - m, FT(bb.ymax()) + m));
    PSet F(fr), C(fr);
    C.difference(S);
    F.difference(dilate(C, h));
    return F;
}
static CGAL::Bbox_2 bbox_of(const std::vector<Ring>& a, const std::vector<Ring>& b) {
    CGAL::Bbox_2 bb(1e300, 1e300, -1e300, -1e300);
    for (auto* R : { &a, &b }) for (auto& r : *R) for (auto& v : r) bb += CGAL::Bbox_2((double)v.first, (double)v.second, (double)v.first, (double)v.second);
    return bb;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: cgal_bool_gold clip.json [--cand ours|kl] [--bound H] [--assert]\n"); return 2; }
    std::string cand = "ours"; double H = 0.5; bool do_assert = false;
    for (int i = 2; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--cand") && i + 1 < argc) cand = argv[++i];
        else if (!std::strcmp(argv[i], "--bound") && i + 1 < argc) H = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--assert")) do_assert = true;
    }
    std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf(); std::string txt = ss.str();
    const char* s = txt.c_str();
    J root = parse(s);
    auto Ar = rings(root.get("A")), Br = rings(root.get("B"));
    PSet A, B;
    bool built = false;
    for (int attempt = 0; attempt < 2 && !built; ++attempt) {
        g_fan = attempt == 1;
        try { A = union_of(Ar); B = union_of(Br); built = true; }
        catch (const std::exception& ex) {
            std::fprintf(stderr, "cgal_bool_gold: %s: CGAL exception on inputs A/B%s: %s\n", argv[1], g_fan ? " (fan retry)" : "", ex.what());
        }
    }
    if (g_fan && built) std::printf("(inputs A/B built from fan triangles)\n");
    g_fan = false;
    if (!built) {
        std::printf("== cgal_bool_gold %s cand=%s: input ERROR (CGAL exception building A/B)\n", argv[1], cand.c_str());
        return 3;
    }
    const CGAL::Bbox_2 bb = bbox_of(Ar, Br);
    const J* C = root.get(cand);
    const FT h = FT(H);   // H is k/2 in practice: exact in binary
    int fails = 0, errors = 0;
    for (const char* op : { "OR", "AND", "NOT", "XOR", "BNOTA" }) {
        PSet E;
        try {
            if (!std::strcmp(op, "OR")) { E = A; E.join(B); }
            else if (!std::strcmp(op, "AND")) { E = A; E.intersection(B); }
            else if (!std::strcmp(op, "NOT")) { E = A; E.difference(B); }
            else if (!std::strcmp(op, "XOR")) { E = A; E.symmetric_difference(B); }
            else { E = B; E.difference(A); }
        } catch (const std::exception& ex) {
            std::fprintf(stderr, "cgal_bool_gold: %s op=%s: CGAL exception computing the reference: %s\n", argv[1], op, ex.what());
            ++errors; std::printf("%-5s ERROR (CGAL exception computing the reference)\n", op); continue;
        }
        const J* cj = C ? C->get(op) : nullptr;
        if (!cj) { std::printf("%-5s area(E)=%.6f  (no candidate)\n", op, dbl(area(E))); continue; }
        // CGAL can throw on degenerate rings: retry the candidate in all-fan mode, then report a
        // tool error for this op (never a silent abort of the whole clip)
        bool ok = false, done = false;
        for (int attempt = 0; attempt < 2 && !done; ++attempt) {
            g_fan = attempt == 1;
            const char* stage = "candidate";
            try {
                PSet Cs = evenodd_of(rings(cj));
                stage = "C xor E";
                PSet D = Cs; D.symmetric_difference(E);
                stage = "C minus dilate(E)";
                PSet out = Cs; out.difference(dilate(E, h));          // C outside the H tube of E
                stage = "erode(E) minus C";
                PSet in = erode(E, h, bb); in.difference(Cs);         // core of E missing from C
                stage = "report";
                ok = out.is_empty() && in.is_empty();
                std::printf("%-5s area(E)=%.6f area(C)=%.6f dA=%.6f tube(H=%g): %s  [out=%.6f in=%.6f]%s\n", op,
                            dbl(area(E)), dbl(area(Cs)), dbl(area(D)), H,
                            ok ? "PASS" : "FAIL", dbl(area(out)), dbl(area(in)),
                            g_fan ? "  (candidate as fan triangles)" : "");
                done = true;
            } catch (const std::exception& ex) {
                std::fprintf(stderr, "cgal_bool_gold: %s cand=%s op=%s%s stage=%s: CGAL exception: %s\n", argv[1], cand.c_str(), op,
                             g_fan ? " (fan retry)" : "", stage, ex.what());
            }
        }
        g_fan = false;
        if (!done) { ++errors; std::printf("%-5s ERROR (CGAL exception in the tube check, also with the candidate as fan triangles)\n", op); continue; }
        if (!ok) ++fails;
    }
    std::printf("== cgal_bool_gold %s cand=%s: %d tube failure(s), %d tool error(s)\n", argv[1], cand.c_str(), fails, errors);
    return (do_assert && fails) ? 1 : (errors ? 3 : 0);
}
