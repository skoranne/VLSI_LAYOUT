// File   : cgal_morph_gold.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: exact rational golden for any-angle GROW / SHRINK / OVERUNDER / UNDEROVER.
//
//   cgal_morph_gold case.json [--dump gold.json] [--h1 1] [--h2 2] [--assert]
//
// The sizing rule is the usual chamfered offset (KLayout Region.sized mode 2, also what the
// MAGPARSER collar method builds), evaluated without any rounding:
//   GROW(X, d) = X  u  edge quads  u  corner pieces          (CGAL Epeck = exact rationals)
//     edge quad      a, b, b + d n, a + d n                  (n = outward unit normal of a->b)
//     convex corner, turn <= 90 deg     miter   v, q1, m, q2      m  = v + d (n1 + n2) / (1 + n1.n2)
//     convex corner, turn  > 90 deg     chamfer v, q1, p1, p2, q2 p1 = v + d (n1 + t1), p2 = v + d (n2 - t2)
//     convex corner, |sin turn| < 1/100 nothing (near reversal: no extension, as KLayout)
//     concave corner                    nothing (the edge quads overlap)
//   SHRINK(X, d) = F \ GROW(F \ X, d), F = a frame well outside X.
//   OVERUNDER = SHRINK(GROW(A)), UNDEROVER = GROW(SHRINK(A)), both from the *exact* intermediate.
// Everything stays rational as long as every boundary edge has a rational length (its unit
// direction is then rational). The test inputs are built so that this holds for every edge of
// every intermediate (Pythagorean directions; lens chords between "squared" circle points, see
// gen_cases.py); an edge with irrational length is reported and the case aborts (exit 4).
//
// case.json: {"A": [rings], "d": [num, den], "cands": {"ours": {"g": [rings], "s": ..., "ou": ..., "uo": ...},
//                                                      "kl": {...}}}
//   A: integer lattice rings (union of the shapes). Candidate rings: even-odd membership over all
//   rings (MAGPARSER's exact loop export, or KLayout's polygons, hull and holes).
// Per op and candidate: exact areas, dA = area(C xor E), and the tube check
//   C subset E (+) S_H  and  E (-) S_H subset C,   S_H = [-H, H]^2
// with H = 1 for one step (g, s): the collar vertices are rounded to the grid (1/2) and the union
// is snap rounded (another 1/2); where two offset edges meet at a small angle, rounding their end
// points moves their crossing by much more than 1/2, but every rounded piece stays inside the
// 1/2 tube of its exact piece. H = 2 for a chain of two (ou, uo). --h1 / --h2 override.
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Boolean_set_operations_2.h>
#include <CGAL/Polygon_set_2.h>
#include <CGAL/minkowski_sum_2.h>
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

typedef CGAL::Exact_predicates_exact_constructions_kernel K;
typedef K::FT FT;
typedef K::Point_2 P2;
typedef K::Vector_2 V2;
typedef CGAL::Polygon_2<K> Poly;
typedef CGAL::Polygon_with_holes_2<K> PWH;
typedef CGAL::Polygon_set_2<K> PSet;
typedef std::vector<std::pair<long long, long long>> Ring;

// ---- minimal JSON reader (objects, arrays, integers)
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
    } else if (*s == '"') {                         // strings are skipped (value 0)
        const char* e = std::strchr(s + 1, '"'); if (!e) throw std::runtime_error("json string"); s = e + 1;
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
// even-odd region of a ring as the XOR of its fan triangles (any ring, simple or not)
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
static PSet union_of(const std::vector<Ring>& R) {
    std::vector<Poly> v;
    PSet S;
    for (auto& r : R) {
        Poly p = to_poly(r);
        if (p.size() < 3 || p.area() == 0) continue;
        if (!p.is_simple()) { S.join(fan_evenodd(p)); continue; }
        if (p.orientation() == CGAL::CLOCKWISE) p.reverse_orientation();
        v.push_back(p);
    }
    if (!v.empty()) S.join(v.begin(), v.end());
    return S;
}
static PSet evenodd_of(const std::vector<Ring>& R) {
    PSet S;
    for (auto& r : R) {
        Poly p = to_poly(r);
        if (p.size() < 3 || p.area() == 0) continue;
        if (!p.is_simple()) { S.symmetric_difference(fan_evenodd(p)); continue; }
        if (p.orientation() == CGAL::CLOCKWISE) p.reverse_orientation();
        S.symmetric_difference(p);
    }
    return S;
}
static FT area(const PSet& S) {
    std::vector<PWH> v; S.polygons_with_holes(std::back_inserter(v));
    FT a = 0;
    for (auto& p : v) { a += p.outer_boundary().area(); for (auto h = p.holes_begin(); h != p.holes_end(); ++h) a += h->area(); }
    return a;
}

// ---- exact square root of a rational (throws if it is not a rational square)
static std::string str(const FT& x) { std::ostringstream o; o << CGAL::exact(x); return o.str(); }
static FT rsqrt(const FT& x2, const P2& at) {
    mpq_class q(str(x2)); q.canonicalize();
    mpz_class n = q.get_num(), d = q.get_den();
    if (!mpz_perfect_square_p(n.get_mpz_t()) || !mpz_perfect_square_p(d.get_mpz_t())) {
        std::ostringstream o;
        o << "IRRATIONAL edge length: |e|^2 = " << q.get_str() << " at (" << CGAL::to_double(at.x()) << ", " << CGAL::to_double(at.y()) << ")";
        throw std::domain_error(o.str());
    }
    mpz_class rn, rd; mpz_sqrt(rn.get_mpz_t(), n.get_mpz_t()); mpz_sqrt(rd.get_mpz_t(), d.get_mpz_t());
    return FT(CGAL::Exact_rational((rn.get_str() + "/" + rd.get_str()).c_str()));
}

static long g_miter = 0, g_chamfer = 0, g_reversal = 0;
static void add_piece(std::vector<Poly>& out, std::initializer_list<P2> pts) {
    Poly p; for (auto& q : pts) if (p.is_empty() || *(p.vertices_end() - 1) != q) p.push_back(q);
    if (p.size() > 1 && p[0] == p[p.size() - 1]) p.erase(p.vertices_end() - 1);
    if (p.size() < 3 || p.area() == 0) return;
    if (p.orientation() == CGAL::CLOCKWISE) p.reverse_orientation();
    if (!p.is_simple()) throw std::runtime_error("non-simple collar piece");
    out.push_back(p);
}
// collar of one boundary ring whose interior is on the left (outer CCW, holes CW)
static void collar(const Poly& r, const FT& d, std::vector<Poly>& out) {
    const size_t n = r.size();
    std::vector<V2> t(n), nn(n);
    for (size_t i = 0; i < n; ++i) {
        V2 e = r[(i + 1) % n] - r[i];
        FT L = rsqrt(e.squared_length(), r[i]);
        t[i] = e / L; nn[i] = V2(t[i].y(), -t[i].x());          // right of travel = outside
        add_piece(out, { r[i], r[(i + 1) % n], r[(i + 1) % n] + d * nn[i], r[i] + d * nn[i] });
    }
    for (size_t i = 0; i < n; ++i) {               // corner at vertex i+1: edge i in, edge i+1 out
        const size_t j = (i + 1) % n;
        const P2 v = r[j];
        const V2 &t1 = t[i], &t2 = t[j], &n1 = nn[i], &n2 = nn[j];
        FT sn = t1.x() * t2.y() - t1.y() * t2.x(), cs = t1 * t2;
        if (sn <= 0) continue;                     // concave (or straight): edge quads overlap
        const P2 q1 = v + d * n1, q2 = v + d * n2;
        if (cs >= 0) { ++g_miter; add_piece(out, { v, q1, v + (d / (1 + cs)) * (n1 + n2), q2 }); }
        else if (sn < FT(1) / 100) ++g_reversal;   // near reversal: no extension (KLayout)
        else { ++g_chamfer; add_piece(out, { v, q1, v + d * (n1 + t1), v + d * (n2 - t2), q2 }); }
    }
}
static PSet grow(const PSet& X, const FT& d) {
    std::vector<PWH> v; X.polygons_with_holes(std::back_inserter(v));
    std::vector<Poly> pieces;
    for (auto& p : v) {
        collar(p.outer_boundary(), d, pieces);
        for (auto h = p.holes_begin(); h != p.holes_end(); ++h) collar(*h, d, pieces);
    }
    PSet R = X;
    if (!pieces.empty()) R.join(pieces.begin(), pieces.end());
    return R;
}
static Poly frame_of(const PSet& X, const FT& m) {
    std::vector<PWH> v; X.polygons_with_holes(std::back_inserter(v));
    CGAL::Bbox_2 bb;
    for (auto& p : v) bb += p.outer_boundary().bbox();
    FT x0 = FT(std::floor(bb.xmin())) - m, y0 = FT(std::floor(bb.ymin())) - m, x1 = FT(std::ceil(bb.xmax())) + m, y1 = FT(std::ceil(bb.ymax())) + m;
    Poly f; f.push_back(P2(x0, y0)); f.push_back(P2(x1, y0)); f.push_back(P2(x1, y1)); f.push_back(P2(x0, y1));
    return f;
}
static PSet shrink(const PSet& X, const FT& d) {
    Poly f = frame_of(X, 4 * d + 16);
    PSet C(f); C.difference(X);
    PSet G = grow(C, d);
    PSet R(f); R.difference(G);
    return R;
}
// ---- tube check (as cgal_bool_gold)
static PSet dilate(const PSet& S, const FT& h) {
    Poly sq; sq.push_back(P2(-h, -h)); sq.push_back(P2(h, -h)); sq.push_back(P2(h, h)); sq.push_back(P2(-h, h));
    std::vector<PWH> v; S.polygons_with_holes(std::back_inserter(v));
    PSet R;
    for (auto& p : v) R.join(CGAL::minkowski_sum_2(p, sq));
    return R;
}
static PSet erode(const PSet& S, const FT& h, const PSet& ref) {
    Poly f = frame_of(ref, 4 * h + 64);
    PSet C(f); C.difference(S);
    PSet F(f); F.difference(dilate(C, h));
    return F;
}
static void dump_set(std::ostream& o, const PSet& S) {
    std::vector<PWH> v; S.polygons_with_holes(std::back_inserter(v));
    o << "[";
    bool first = true;
    auto ring = [&](const Poly& r) {
        if (!first) o << ","; first = false;
        o << "[";
        for (size_t i = 0; i < r.size(); ++i) o << (i ? "," : "") << "[" << CGAL::to_double(r[i].x()) << "," << CGAL::to_double(r[i].y()) << "]";
        o << "]";
    };
    for (auto& p : v) { ring(p.outer_boundary()); for (auto h = p.holes_begin(); h != p.holes_end(); ++h) ring(*h); }
    o << "]";
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: cgal_morph_gold case.json [--dump gold.json] [--h1 H] [--h2 H] [--assert]\n"); return 2; }
    std::string dump; bool do_assert = false; double h1 = 1.0, h2 = 2.0;
    for (int i = 2; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--dump") && i + 1 < argc) dump = argv[++i];
        else if (!std::strcmp(argv[i], "--assert")) do_assert = true;
        else if (!std::strcmp(argv[i], "--h1") && i + 1 < argc) h1 = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--h2") && i + 1 < argc) h2 = std::atof(argv[++i]);
    }
    std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf(); std::string txt = ss.str();
    const char* s = txt.c_str();
    J root = parse(s);
    const J* dj = root.get("d");
    const FT d = FT(dj->a[0].v) / FT(dj->a[1].v);
    PSet A = union_of(rings(root.get("A")));
    PSet G, S, OU, UO;
    try {
        G = grow(A, d); S = shrink(A, d); OU = shrink(G, d); UO = grow(S, d);
    } catch (const std::domain_error& e) {
        std::printf("== cgal_morph_gold %s: %s\n", argv[1], e.what());
        return 4;
    }
    std::printf("exact pieces: miter %ld chamfer %ld near-reversal %ld\n", g_miter, g_chamfer, g_reversal);
    struct Op { const char* name; const PSet* E; double H; };
    const Op ops[] = { { "g", &G, h1 }, { "s", &S, h1 }, { "ou", &OU, h2 }, { "uo", &UO, h2 } };
    FT aA = area(A);
    std::printf("area(A) = %.6f\n", CGAL::to_double(aA));
    if (!dump.empty()) {
        std::ofstream o(dump); o.precision(17);
        o << "{\"A\":"; dump_set(o, A);
        for (auto& op : ops) { o << ",\"" << op.name << "\":"; dump_set(o, *op.E); }
        o << "}\n";
    }
    const J* cands = root.get("cands");
    // counted: MAGPARSER's GROW/SHRINK ("ours" g, s) and its fused OVERUNDER/UNDEROVER ("fused" ou, uo);
    // the plain chain SHRINK(GROW) / GROW(SHRINK) ("ours" ou, uo) is reported separately
    int fails = 0, chain_fails = 0;
    for (auto& op : ops) {
        PSet clo = *op.E; clo.difference(A); PSet chi = A; chi.difference(*op.E);
        std::printf("GOLD %-2s area(E)=%.6f  E-A=%.6f  A-E=%.6f\n", op.name, CGAL::to_double(area(*op.E)),
                    CGAL::to_double(area(clo)), CGAL::to_double(area(chi)));
        if (!cands) continue;
        for (auto& c : cands->o) {
            const J* cj = c.second.get(op.name);
            if (!cj) continue;
            PSet Cs = evenodd_of(rings(cj));
            PSet D = Cs; D.symmetric_difference(*op.E);
            const FT h = FT(op.H);
            PSet out = Cs; out.difference(dilate(*op.E, h));
            PSet in = erode(*op.E, h, A); in.difference(Cs);
            bool ok = out.is_empty() && in.is_empty();
            const bool composite = std::string(op.name) == "ou" || std::string(op.name) == "uo";
            if (!ok && c.first == "fused") ++fails;
            if (!ok && c.first == "ours") ++(composite ? chain_fails : fails);
            std::printf("  %-4s %-2s area(C)=%.3f dA=%.3f tube(H=%g): %s [out=%.3f in=%.3f]\n", c.first.c_str(), op.name,
                        CGAL::to_double(area(Cs)), CGAL::to_double(area(D)), op.H, ok ? "PASS" : "FAIL",
                        CGAL::to_double(area(out)), CGAL::to_double(area(in)));
            for (const PSet* w : { &out, &in }) {           // where: the largest violating pieces
                std::vector<PWH> v; w->polygons_with_holes(std::back_inserter(v));
                int k = 0;
                for (auto& p : v) {
                    if (++k > 3) break;
                    CGAL::Bbox_2 b = p.outer_boundary().bbox();
                    std::printf("       %s piece area=%.3f bbox=(%.1f,%.1f;%.1f,%.1f)\n", w == &out ? "out" : "in ",
                                CGAL::to_double(p.outer_boundary().area()), b.xmin(), b.ymin(), b.xmax(), b.ymax());
                }
            }
        }
    }
    std::printf("== cgal_morph_gold %s: %d tube failure(s) of MAGPARSER (GROW, SHRINK, fused OU/UO); "
                "plain chain OU/UO: %d\n", argv[1], fails, chain_fails);
    return (do_assert && fails) ? 1 : 0;
}
