// test_hier_connect.cpp -- hier_connect against a flat union-find and a pixel oracle.
//   ./test_hier_connect [n_random] [seed]
// Every random design: D4 orientations, magnification, arrays that abut and overlap, three or four
// levels, 1 / 3 / 5 stack layers, pair sharing on and off.  Checks:
//   1. flat_connect == pixel oracle (the reference itself)
//   2. counts of nets, polygons and polygons per layer: hierarchical == flat
//   3. partition: the (polygon, net) number of every flat box, looked up through the hierarchy,
//      defines the same classes as the flat labels
//   4. numbers are the same with and without pair sharing (they do not depend on the route)
#include "hier_connect.hpp"
#include "hier_prune.hpp"
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>

using namespace hb;

static std::mt19937_64 rng;
static int64_t ri(int64_t a, int64_t b) { return a + (int64_t)(rng() % (uint64_t)(b - a + 1)); }

static Xf rxf(int64_t span, bool mag) {
    static const int L[8][4] = { {1,0,0,1}, {0,-1,1,0}, {-1,0,0,-1}, {0,1,-1,0}, {1,0,0,-1}, {0,1,1,0}, {-1,0,0,1}, {0,-1,-1,0} };
    Xf t; const int o = (int)ri(0, 7);
    t.a = L[o][0]; t.b = L[o][1]; t.c = L[o][2]; t.d = L[o][3];
    t.m = mag && ri(0, 5) == 0 ? 2 : 1; t.tx = ri(-span, span); t.ty = ri(-span, span);
    return t;
}
static void rboxes(NetCell& c, int nl, int n, int64_t span) {
    c.L.assign((size_t)nl, {});
    for (int i = 0; i < n; ++i) {
        const int k = (int)ri(0, nl - 1);
        const bool cut = k & 1;
        const int64_t w = cut ? ri(1, 2) : ri(1, 9), h = cut ? ri(1, 2) : (ri(0, 1) ? ri(1, 2) : ri(1, 9));
        const int64_t x = ri(0, span), y = ri(0, span);
        c.L[(size_t)k].push_back(Box{ x, y, x + w, y + h });
    }
}
static void rplace(NetCell& c, int child, int64_t span, bool mag) {
    Place p; p.child = child; p.t = rxf(span, mag);
    if (ri(0, 2) == 0) {
        p.cols = ri(1, 5); p.rows = ri(1, 4);
        const int64_t s = ri(2, 14);
        if (ri(0, 3) == 0) { p.ux = 0; p.uy = s; p.vx = ri(2, 14); p.vy = 0; }
        else if (ri(0, 5) == 0) { p.ux = s; p.uy = ri(-3, 3); p.vx = ri(-3, 3); p.vy = ri(2, 14); }
        else { p.ux = s; p.uy = 0; p.vx = 0; p.vy = ri(2, 14); }
    }
    c.pl.push_back(p);
}
static std::shared_ptr<NetDag> rdag(int nl) {
    auto g = std::make_shared<NetDag>(); g->nl = nl;
    const int nleaf = (int)ri(2, 5), nmid = (int)ri(1, 4), nhi = (int)ri(0, 2);
    for (int i = 0; i < nleaf; ++i) { NetCell c; c.name = "L" + std::to_string(i); rboxes(c, nl, (int)ri(1, 10), 12); g->cells.push_back(c); }
    for (int i = 0; i < nmid; ++i) {
        NetCell c; c.name = "M" + std::to_string(i); rboxes(c, nl, (int)ri(0, 6), 30);
        for (int q = (int)ri(1, 5); q > 0; --q) rplace(c, (int)ri(0, nleaf - 1), 24, true);
        g->cells.push_back(c);
    }
    for (int i = 0; i < nhi; ++i) {
        NetCell c; c.name = "H" + std::to_string(i); rboxes(c, nl, (int)ri(0, 5), 50);
        for (int q = (int)ri(1, 4); q > 0; --q) rplace(c, (int)ri(0, nleaf + nmid - 1), 40, false);
        g->cells.push_back(c);
    }
    NetCell top; top.name = "TOP"; rboxes(top, nl, (int)ri(0, 8), 80);
    const int below = (int)g->cells.size();
    for (int q = (int)ri(1, 6); q > 0; --q) rplace(top, (int)ri(0, below - 1), 60, false);
    g->cells.push_back(top);
    g->roots = { below };
    if (ri(0, 6) == 0) {       // a second root
        NetCell t2; t2.name = "TOP2"; rboxes(t2, nl, 3, 20); rplace(t2, (int)ri(0, below - 1), 10, false);
        g->cells.push_back(t2); g->roots.push_back(below + 1);
    }
    return g;
}

// classes of the boxes by pixels: 0 polygons (4-connected: a common corner is no contact), 1 nets
static void oracle(const std::vector<std::vector<Box>>& L, std::vector<std::vector<uint32_t>> lab[2]) {
    const int nl = (int)L.size();
    Box h{ 0, 0, 1, 1 }; bool first = true;
    for (auto& v : L) for (auto& b : v) { h = first ? b : hull(h, b); first = false; }
    const int64_t W = h.x2 - h.x1 + 2, H = h.y2 - h.y1 + 2;
    const size_t np = (size_t)(W * H);
    std::vector<char> on((size_t)nl * np, 0);
    auto at = [&](int k, int64_t x, int64_t y) { return (size_t)k * np + (size_t)((y - h.y1 + 1) * W + (x - h.x1 + 1)); };
    for (int k = 0; k < nl; ++k) for (auto& b : L[(size_t)k]) for (int64_t y = b.y1; y < b.y2; ++y) for (int64_t x = b.x1; x < b.x2; ++x) on[at(k, x, y)] = 1;
    for (int s = 0; s < 2; ++s) {
        std::vector<uint32_t> up((size_t)nl * np);
        for (size_t i = 0; i < up.size(); ++i) up[i] = (uint32_t)i;
        auto find = [&](uint32_t i) { while (up[i] != i) { up[i] = up[up[i]]; i = up[i]; } return i; };
        auto uni = [&](size_t a, size_t b) { uint32_t x = find((uint32_t)a), y = find((uint32_t)b); if (x != y) up[std::max(x, y)] = std::min(x, y); };
        for (int k = 0; k < nl; ++k) for (int64_t y = h.y1; y < h.y2; ++y) for (int64_t x = h.x1; x < h.x2; ++x) {
            if (!on[at(k, x, y)]) continue;
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                if (dx && dy) continue;
                if (x + dx < h.x1 - 1 || x + dx > h.x2 || y + dy < h.y1 - 1 || y + dy > h.y2) continue;
                if (on[at(k, x + dx, y + dy)]) uni(at(k, x, y), at(k, x + dx, y + dy));
            }
            if (s == 1 && k + 1 < nl && on[at(k + 1, x, y)]) uni(at(k, x, y), at(k + 1, x, y));
        }
        lab[s].assign((size_t)nl, {});
        for (int k = 0; k < nl; ++k) for (auto& b : L[(size_t)k]) lab[s][(size_t)k].push_back(find((uint32_t)at(k, b.x1, b.y1)));
    }
}
template <class A, class B> static bool same_partition(const std::vector<A>& a, const std::vector<B>& b) {
    std::map<A, B> ab; std::map<B, A> ba;
    for (size_t i = 0; i < a.size(); ++i) {
        auto x = ab.emplace(a[i], b[i]); if (x.first->second != b[i]) return false;
        auto y = ba.emplace(b[i], a[i]); if (y.first->second != a[i]) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    const int n = argc > 1 ? atoi(argv[1]) : 2000;
    const uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 1;
    rng.seed(seed);
    long fails = 0, checks = 0; uint64_t tot_folds = 0, tot_nets = 0, tot_boxes = 0, tot_refs = 0, tot_classes = 0, tot_uses = 0;
    uint64_t idsum = 0xcbf29ce484222325ULL;   // every number handed out: must not depend on the thread count
    auto bad = [&](int it, const char* what) { if (fails < 20) printf("FAIL design %d: %s\n", it, what); ++fails; };
    for (int it = 0; it < n; ++it) {
        const int nl = it % 3 == 0 ? 1 : it % 3 == 1 ? 3 : 5;
        auto g = rdag(nl);
        NetOpts o; o.gather_cap = it % 7 == 0 ? 3 : (1u << 21);   // a tiny cap exercises the window cuts
        if (const char* e = getenv("HIERNET_MUTATE")) o.mutate = atoi(e);
        // every other design: its arrays folded into halves (the flat reference is of the design as given)
        std::shared_ptr<const NetDag> gu = g;
        if (it % 2 == 1) { auto gf = std::make_shared<NetDag>(*g); tot_folds += net_fold_arrays(*gf, it % 4 == 1 ? 2 : 6); gu = gf; }
        NetResult R = hier_connect(gu, o);
        NetOpts o2 = o; o2.share_pairs = false; o2.split_pairs = 0;
        NetResult R2 = hier_connect(gu, o2);
        ++checks;
        if (!R.error.empty() || !R2.error.empty()) { bad(it, (R.error + R2.error).c_str()); continue; }
        uint64_t nets = 0, polys = 0; std::vector<uint64_t> lp((size_t)nl, 0);
        bool part = true, ora = true, same = true;
        std::vector<int64_t> all_p, all_n; std::vector<uint64_t> fl_p, fl_n;
        for (size_t r = 0; r < g->roots.size(); ++r) {
            std::vector<std::vector<Box>> L;
            if (!net_flatten(*g, (int)r, 4000000, L)) { bad(it, "flatten budget"); continue; }
            FlatNets F = flat_connect(L);
            nets += F.nets; polys += F.polygons;
            for (int k = 0; k < nl; ++k) lp[(size_t)k] += F.layer_polygons[(size_t)k];
            std::vector<std::vector<uint32_t>> lab[2];
            oracle(F.L, lab);
            for (int k = 0; k < nl; ++k) {
                if (!same_partition(F.poly[(size_t)k], lab[0][(size_t)k])) ora = false;
                for (size_t i = 0; i < F.L[(size_t)k].size(); ++i) {
                    const Box& b = F.L[(size_t)k][i];
                    const NetId a = net_at(R, (int)r, k, b.x1, b.y1), c = net_at(R2, (int)r, k, b.x2 - 1, b.y2 - 1);
                    if (a.poly < 0 || a.net < 0) part = false;
                    if (a.poly != c.poly || a.net != c.net) same = false;
                    all_p.push_back(a.poly); all_n.push_back(a.net);
                    fl_p.push_back((uint64_t)r << 40 | F.poly[(size_t)k][i]); fl_n.push_back((uint64_t)r << 40 | F.net[(size_t)k][i]);
                    tot_boxes++;
                }
            }
            {   // nets of the oracle over all layers at once
                std::vector<uint32_t> a, b;
                for (int k = 0; k < nl; ++k) { a.insert(a.end(), F.net[(size_t)k].begin(), F.net[(size_t)k].end()); b.insert(b.end(), lab[1][(size_t)k].begin(), lab[1][(size_t)k].end()); }
                if (!same_partition(a, b)) ora = false;
            }
        }
        if (!ora) bad(it, "flat reference differs from the pixel oracle");
        if (!part || !same_partition(all_p, fl_p)) bad(it, "polygon partition");
        if (!same_partition(all_n, fl_n)) bad(it, "net partition");
        if (!same) bad(it, "numbers depend on pair sharing or on the pixel asked");
        if (R.st.nets != nets) { char m[128]; snprintf(m, sizeof m, "nets %llu, flat %llu", (unsigned long long)R.st.nets, (unsigned long long)nets); bad(it, m); }
        if (R.st.polygons != polys || R.st.layer_polygons != lp) bad(it, "polygon counts");
        if (R2.st.nets != nets || R2.st.polygons != polys) bad(it, "counts without pair sharing");
        for (size_t i = 0; i < all_p.size(); ++i) { idsum = (idsum ^ (uint64_t)all_p[i]) * 0x100000001b3ULL; idsum = (idsum ^ (uint64_t)all_n[i]) * 0x100000001b3ULL; }
        tot_nets += nets; tot_refs += R.st.refs; tot_classes += R.st.pair_classes; tot_uses += R.st.pair_uses;
    }
    printf("test_hier_connect: %ld designs, %llu flat boxes, %llu nets, %llu references, %llu pair classes for %llu element pairs, %llu arrays folded, ids %016llx, %ld failure(s)\n",
           checks, (unsigned long long)tot_boxes, (unsigned long long)tot_nets, (unsigned long long)tot_refs,
           (unsigned long long)tot_classes, (unsigned long long)tot_uses, (unsigned long long)tot_folds, (unsigned long long)idsum, fails);
    return fails ? 1 : 0;
}
