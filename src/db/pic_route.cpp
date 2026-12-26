// pic_route.cpp : photonic / electrical connector and bundle router (pic_api.h).
//
// A route is a centre-line polyline (waypoints) from port a to port b whose interior corners are
// filleted with circular arcs or Euler (clothoid-circle-clothoid) bends, or kept sharp
// (electrical).  Straights may be any angle.  The centre line is swept with a width profile
// (port width, tapered straights, per-segment electrical widths) into lattice polygons.
//
//   MANHATTAN  waypoints in the frame of port a (any angle: the frame is rotated), the classic
//              Z / S / U / L / loop-around patterns, staggered turn positions for bundles
//   DIRECT     a -> a + L da -> b + L db -> b: arbitrary-angle middle straight
//   WAYPOINTS  a -> user points (any angle) -> b
//
// Bundles pair the ports so the routes do not cross and stagger the turns by the pitch.
// Polygon generation runs in parallel over routes; the output is independent of the thread
// count (each route is computed by one thread into its own slot).
#include "pic_api.h"
#include "thread_count.hpp"
#include "oasis_writer.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

struct P2 { double x, y; };
inline P2 operator+(P2 a, P2 b) { return {a.x + b.x, a.y + b.y}; }
inline P2 operator-(P2 a, P2 b) { return {a.x - b.x, a.y - b.y}; }
inline P2 operator*(double s, P2 a) { return {s * a.x, s * a.y}; }
inline double dot(P2 a, P2 b) { return a.x * b.x + a.y * b.y; }
inline double cross(P2 a, P2 b) { return a.x * b.y - a.y * b.x; }
inline double norm(P2 a) { return std::hypot(a.x, a.y); }
inline P2 unit(P2 a) { const double l = norm(a); return l > 0 ? P2{a.x / l, a.y / l} : P2{1, 0}; }
inline P2 lnormal(P2 u) { return {-u.y, u.x}; }
inline P2 dir_deg(double a) {
    // exact for multiples of 90 degrees
    const double r = std::fmod(std::fmod(a, 360.0) + 360.0, 360.0);
    if (r == 0) return {1, 0};
    if (r == 90) return {0, 1};
    if (r == 180) return {-1, 0};
    if (r == 270) return {0, -1};
    return {std::cos(a * kPi / 180), std::sin(a * kPi / 180)};
}
inline P2 rot(P2 p, P2 c) { return {p.x * c.x - p.y * c.y, p.x * c.y + p.y * c.x}; }      // rotate by dir c
inline P2 rotinv(P2 p, P2 c) { return {p.x * c.x + p.y * c.y, -p.x * c.y + p.y * c.x}; }   // rotate by -c

struct Sample { double x, y, nx, ny, w; bool brk; };   // brk: start a new polygon here

struct Spec {
    pic_port a{}, b{};
    int mode = PIC_ROUTE_MANHATTAN;
    std::vector<P2> wp;
    std::vector<double> segw;
    bool has_turn = false;
    double turn = 0;     // canonical-frame turn coordinate relative to port a (bundles)
};

struct Result {
    std::vector<int64_t> off;          // 0-based ring offsets, off.size() = npoly + 1
    std::vector<int64_t> x, y;
    std::vector<P2> cl;                // centre line
    std::vector<double> clw;
    int err = 0;
    std::string msg;
};

// ---------------------------------------------------------------- bends
// Tangent length of a bend turning by phi (0 < phi < pi).
struct BendModel {
    int kind = PIC_BEND_ARC;
    double R = 0, p = 0.25, tol = 0.25;
    // Euler: local curve starting at the origin heading +x turning left by phi
    void euler_curve(double phi, double step, std::vector<P2>& pts, std::vector<double>& th) const {
        const double k0 = 1.0 / R;
        const double pp = std::min(1.0, std::max(1e-6, p));
        const double sc = pp * phi * R;              // each clothoid
        const double sa = (1.0 - pp) * phi * R;      // circular part
        const double S = 2 * sc + sa;
        auto theta = [&](double s) {
            if (s <= sc) return 0.5 * k0 * s * s / sc;
            if (s <= sc + sa) return 0.5 * k0 * sc + k0 * (s - sc);
            const double u = S - s;
            return phi - 0.5 * k0 * u * u / sc;
        };
        const int64_t ns = std::max<int64_t>(2, (int64_t)std::ceil(S / step));
        const int sub = 32;
        pts.clear(); th.clear();
        P2 p0{0, 0};
        pts.push_back(p0); th.push_back(0);
        double s = 0;
        const double ds = S / (double)ns, h = ds / sub;
        for (int64_t i = 0; i < ns; ++i) {
            for (int k = 0; k < sub; ++k) {     // Simpson on each sub-step
                const double t0 = theta(s), t1 = theta(s + 0.5 * h), t2 = theta(s + h);
                p0.x += h / 6 * (std::cos(t0) + 4 * std::cos(t1) + std::cos(t2));
                p0.y += h / 6 * (std::sin(t0) + 4 * std::sin(t1) + std::sin(t2));
                s += h;
            }
            pts.push_back(p0); th.push_back(theta(s));
        }
    }
    // Euler curves depend only on (phi, step): bundles repeat the same few turn angles, so the
    // integrated curves are memoised (the cached curve is bit-identical to a recomputation,
    // PIC_ROUTE_NOCACHE=1 disables the cache for the before/after identity check).
    struct Curve { std::vector<P2> pts; std::vector<double> th; };
    mutable std::mutex mu;
    mutable std::map<std::pair<double, double>, std::shared_ptr<const Curve>> cache;
    bool use_cache = true;
    std::shared_ptr<const Curve> curve(double phi, double step) const {
        if (!use_cache) {
            auto c = std::make_shared<Curve>();
            euler_curve(phi, step, c->pts, c->th);
            return c;
        }
        const auto key = std::make_pair(phi, step);
        {
            std::lock_guard<std::mutex> g(mu);
            auto it = cache.find(key);
            if (it != cache.end()) return it->second;
        }
        auto c = std::make_shared<Curve>();
        euler_curve(phi, step, c->pts, c->th);
        std::lock_guard<std::mutex> g(mu);
        return cache.emplace(key, c).first->second;
    }
    double tangent(double phi) const {
        if (kind == PIC_BEND_SHARP || phi <= 1e-12) return 0;
        if (kind == PIC_BEND_ARC || p <= 0) return R * std::tan(0.5 * phi);
        if (std::sin(phi) < 1e-9) return 1e300;
        auto c = curve(phi, std::max(1.0, 0.002 * R));
        return c->pts.back().y / std::sin(phi);
    }
};

// ---------------------------------------------------------------- the router
struct Router {
    pic_route_opts o{};
    BendModel bm;
    std::vector<Spec> specs;
    std::vector<Result> res;
    std::string error;
    double T90 = 0;
    bool use_cache = true;     // Euler curve memo (BendModel::curve)

    void init() {
        bm.kind = o.bend; bm.R = o.radius; bm.p = o.euler_p > 0 ? o.euler_p : 0.25;
        bm.tol = o.tol > 0 ? o.tol : 0.25;
        if (bm.kind != PIC_BEND_SHARP && bm.R <= 0) bm.kind = PIC_BEND_SHARP;
        T90 = bm.tangent(0.5 * kPi);
        if (const char* e = std::getenv("PIC_ROUTE_NOCACHE")) use_cache = (e[0] == '0');
        bm.use_cache = use_cache;
    }

    // ---------------- waypoints
    bool manhattan(const Spec& s, std::vector<P2>& W, std::string& msg) const {
        const P2 da = dir_deg(s.a.angle), db = dir_deg(s.b.angle);
        const P2 A{s.a.x, s.a.y};
        P2 b = rotinv(P2{s.b.x, s.b.y} - A, da);
        P2 v = rotinv(P2{-db.x, -db.y}, da);        // arrival direction in the canonical frame
        if (std::fabs(v.x) > 1e-9 && std::fabs(v.y) > 1e-9) { msg = "ports not at multiples of 90 degrees"; return false; }
        v = {std::round(v.x), std::round(v.y)};
        const double ms = std::max(0.0, o.min_straight);
        const double L = T90 + ms;
        std::vector<P2> C;   // canonical waypoints, from (0,0) to b
        C.push_back({0, 0});
        bool mirror = false;
        if (v.y < 0) { mirror = true; b.y = -b.y; v.y = 1; }
        const double eps = 0.5;
        if (v.x > 0) {                                    // Z / S / loop
            if (std::fabs(b.y) < eps && b.x > 0) {
            } else if (b.x >= 2 * L && std::fabs(b.y) >= 2 * T90) {
                double xm = s.has_turn ? s.turn : 0.5 * b.x;
                xm = std::min(std::max(xm, L), b.x - L);
                C.push_back({xm, 0}); C.push_back({xm, b.y});
            } else if (b.x >= 2 * L || (b.x > 2 * ms && std::fabs(b.y) < 2 * T90 && b.x > 0)) {
                // S-bend with a slanted middle straight: smallest footprint that fits
                const double half = 0.5 * b.x - ms;
                bool ok = false;
                for (int k = 1; k <= 256 && !ok; ++k) {
                    const double D = half * k / 256.0;
                    const double phi = std::atan2(std::fabs(b.y), 2 * D);
                    const double T = bm.tangent(phi);
                    if (T <= 0.5 * b.x - D - ms + 1e-9 && 2 * T <= std::hypot(b.y, 2 * D) + 1e-9) {
                        C.push_back({0.5 * b.x - D, 0}); C.push_back({0.5 * b.x + D, b.y}); ok = true;
                    }
                }
                if (!ok) { msg = "S-bend does not fit"; return false; }
            } else {
                double ym;
                if (std::fabs(b.y) >= 4 * T90) ym = 0.5 * b.y;
                else ym = (b.y >= 0 ? std::max(0.0, b.y) + 2 * T90 + ms : std::min(0.0, b.y) - 2 * T90 - ms);
                const double xl = b.x - L, xr = std::max(L, xl + 2 * T90);
                C.push_back({xr, 0}); C.push_back({xr, ym}); C.push_back({xl, ym}); C.push_back({xl, b.y});
            }
        } else if (v.x < 0) {                             // U
            double xr = std::max(L, b.x + L);
            if (s.has_turn) xr = std::max(xr, s.turn);
            if (std::fabs(b.y) < 2 * T90) { msg = "U-turn ports closer than two bends"; return false; }
            C.push_back({xr, 0}); C.push_back({xr, b.y});
        } else {                                          // L (arrive moving +y)
            if (b.x >= L && b.y >= L) {
                C.push_back({b.x, 0});
            } else if (b.y >= L + 2 * T90 + ms && std::fabs(b.x - L) >= 2 * T90) {
                const double ym = b.y - L;
                C.push_back({L, 0}); C.push_back({L, ym}); C.push_back({b.x, ym});
            } else {
                const double ym = std::min(0.0, b.y) - L;
                double xm = (b.x - L >= 2 * T90 + L) ? L : std::max(L, b.x + 2 * T90 + L);
                if (std::fabs(b.x - xm) < 2 * T90) xm = b.x + 2 * T90 + L;
                C.push_back({xm, 0}); C.push_back({xm, ym}); C.push_back({b.x, ym});
            }
        }
        C.push_back(b);
        W.clear();
        for (auto c : C) { if (mirror) c.y = -c.y; W.push_back(A + rot(c, da)); }
        return true;
    }

    static void clean(std::vector<P2>& W) {
        std::vector<P2> o;
        for (const auto& p : W) {
            if (!o.empty() && norm(p - o.back()) < 1e-6) continue;
            while (o.size() >= 2) {
                const P2 u = o.back() - o[o.size() - 2], v = p - o.back();
                if (std::fabs(cross(unit(u), unit(v))) < 1e-12 && dot(u, v) > 0) o.pop_back();
                else break;
            }
            o.push_back(p);
        }
        W.swap(o);
    }

    // ---------------- sweeping
    double seg_width(const Spec& s, size_t k) const {
        if (!s.segw.empty()) return s.segw[std::min(k, s.segw.size() - 1)];
        return s.a.width;
    }

    void straight(std::vector<Sample>& S, P2 P, P2 Q, double w0, double w1, bool tapered) const {
        const P2 u = unit(Q - P), n = lnormal(u);
        const double len = norm(Q - P);
        auto push = [&](P2 p, double w) {
            if (!S.empty() && !S.back().brk && norm(p - P2{S.back().x, S.back().y}) < 1e-9 && S.back().w == w) return;
            S.push_back({p.x, p.y, n.x, n.y, w, false});
        };
        push(P, w0);
        if (tapered && o.taper_width > 0 && len >= 2 * o.taper_len + o.min_wide_len) {
            push(P + o.taper_len * u, o.taper_width);
            push(Q - o.taper_len * u, o.taper_width);
        }
        push(Q, w1);
    }

    // arc / euler bend from P1 (heading u_in) to P2 (heading u_out), turning by phi
    void bend(std::vector<Sample>& S, P2 P1, P2 P2_, P2 uin, P2 uout, double phi, bool left, double w) const {
        const P2 n1 = lnormal(uin), n2 = lnormal(uout);
        S.push_back({P1.x, P1.y, n1.x, n1.y, w, false});
        if (bm.kind == PIC_BEND_ARC || bm.p <= 0) {
            const double Rout = bm.R + 0.5 * w;
            const double dth = 2 * std::acos(std::max(-1.0, 1 - bm.tol / Rout));
            const int64_t nst = std::max<int64_t>(1, (int64_t)std::ceil(phi / dth));
            const P2 C = P1 + (left ? bm.R : -bm.R) * n1;
            const double th0 = std::atan2(P1.y - C.y, P1.x - C.x);
            for (int64_t i = 1; i < nst; ++i) {
                const double th = th0 + (left ? 1 : -1) * phi * (double)i / (double)nst;
                const double c = std::cos(th), sn = std::sin(th);
                const P2 p{C.x + bm.R * c, C.y + bm.R * sn};
                const P2 nl = left ? P2{-c, -sn} : P2{c, sn};
                S.push_back({p.x, p.y, nl.x, nl.y, w, false});
            }
        } else {
            const double step = std::sqrt(8 * bm.tol * bm.R);
            auto cv = bm.curve(phi, step);
            const auto& pts = cv->pts;
            const auto& th = cv->th;
            for (size_t i = 1; i + 1 < pts.size(); ++i) {
                P2 lp = pts[i];
                double t = th[i];
                if (!left) { lp.y = -lp.y; t = -t; }
                const P2 p = P1 + rot(lp, uin);
                const P2 tg = rot(P2{std::cos(t), std::sin(t)}, uin);
                const P2 nl = lnormal(tg);
                S.push_back({p.x, p.y, nl.x, nl.y, w, false});
            }
        }
        S.push_back({P2_.x, P2_.y, n2.x, n2.y, w, false});
    }

    void emit(Result& R, const std::vector<Sample>& S) const {
        size_t i = 0;
        while (i < S.size()) {
            size_t j = i + 1;
            while (j < S.size() && !S[j].brk) ++j;
            if (j - i >= 2) {
                std::vector<int64_t> px, py;
                px.reserve(2 * (j - i)); py.reserve(2 * (j - i));
                auto add = [&](double x, double y) {
                    const int64_t ix = (int64_t)std::llround(x), iy = (int64_t)std::llround(y);
                    if (!px.empty() && px.back() == ix && py.back() == iy) return;
                    px.push_back(ix); py.push_back(iy);
                };
                for (size_t k = i; k < j; ++k) add(S[k].x - 0.5 * S[k].w * S[k].nx, S[k].y - 0.5 * S[k].w * S[k].ny);
                for (size_t k = j; k-- > i;) add(S[k].x + 0.5 * S[k].w * S[k].nx, S[k].y + 0.5 * S[k].w * S[k].ny);
                while (px.size() > 1 && px.front() == px.back() && py.front() == py.back()) { px.pop_back(); py.pop_back(); }
                if (px.size() >= 3) {
                    R.off.push_back((int64_t)R.x.size());
                    R.x.insert(R.x.end(), px.begin(), px.end());
                    R.y.insert(R.y.end(), py.begin(), py.end());
                }
            }
            i = j;
        }
    }

    void rect_seg(Result& R, P2 P, P2 Q, double w, double e0, double e1) const {
        const P2 u = unit(Q - P), n = lnormal(u);
        const P2 a = P - e0 * u, b = Q + e1 * u;
        const P2 c[4] = {a - 0.5 * w * n, b - 0.5 * w * n, b + 0.5 * w * n, a + 0.5 * w * n};
        R.off.push_back((int64_t)R.x.size());
        for (const auto& p : c) { R.x.push_back(std::llround(p.x)); R.y.push_back(std::llround(p.y)); }
    }

    void build(size_t id) {
        const Spec& s = specs[id];
        Result& R = res[id];
        R = Result();
        std::vector<P2> W;
        const P2 A{s.a.x, s.a.y}, B{s.b.x, s.b.y};
        const P2 da = dir_deg(s.a.angle), db = dir_deg(s.b.angle);
        if (s.mode == PIC_ROUTE_MANHATTAN) {
            if (!manhattan(s, W, R.msg)) { R.err = 1; W = {A, B}; }
        } else if (s.mode == PIC_ROUTE_DIRECT) {
            const double L = std::max(0.0, o.min_straight) + std::max(T90, 0.0);
            W = {A, A + L * da, B + L * db, B};
        } else {
            W.push_back(A);
            W.insert(W.end(), s.wp.begin(), s.wp.end());
            W.push_back(B);
        }
        clean(W);
        if (W.size() < 2) { R.err = 1; R.msg = "degenerate route"; R.off.push_back(0); return; }
        R.cl = W;
        const size_t ns = W.size() - 1;
        if (bm.kind == PIC_BEND_SHARP) {
            for (size_t k = 0; k < ns; ++k) {
                const double w = seg_width(s, k);
                const double e0 = (k == 0) ? 0 : 0.5 * seg_width(s, k - 1);
                const double e1 = (k + 1 == ns) ? 0 : 0.5 * seg_width(s, k + 1);
                rect_seg(R, W[k], W[k + 1], w, e0, e1);
            }
            for (size_t k = 0; k <= ns; ++k) R.clw.push_back(seg_width(s, std::min(k, ns - 1)));
            R.off.push_back((int64_t)R.x.size());
            return;
        }
        // tangent lengths
        std::vector<double> T(W.size(), 0.0), phi(W.size(), 0.0);
        std::vector<char> left(W.size(), 0);
        for (size_t k = 1; k + 1 < W.size(); ++k) {
            const P2 u = unit(W[k] - W[k - 1]), v = unit(W[k + 1] - W[k]);
            phi[k] = std::atan2(std::fabs(cross(u, v)), dot(u, v));
            left[k] = cross(u, v) > 0;
            T[k] = bm.tangent(phi[k]);
        }
        for (size_t k = 0; k < ns; ++k) {
            if (T[k] + T[k + 1] > norm(W[k + 1] - W[k]) + 1e-6) {
                R.err = 2; R.msg = "bend does not fit between waypoints " + std::to_string(k) + "," + std::to_string(k + 1);
            }
        }
        std::vector<Sample> S;
        S.reserve(256);
        const double wb = s.b.width > 0 ? s.b.width : s.a.width;
        P2 cur = W[0];
        for (size_t k = 0; k < ns; ++k) {
            const P2 u = unit(W[k + 1] - W[k]);
            const P2 end = W[k + 1] - T[k + 1] * u;
            double w0 = seg_width(s, k), w1 = (k + 1 == ns) ? (s.segw.empty() ? wb : w0) : w0;
            if (!S.empty() && S.back().w != w0) {       // width step (electrical per-segment widths)
                Sample c = S.back(); c.w = w0; c.brk = true; S.push_back(c);
            }
            straight(S, cur, end, w0, w1, true);
            if (k + 1 < ns) {
                const P2 v = unit(W[k + 2] - W[k + 1]);
                const P2 nxt = W[k + 1] + T[k + 1] * v;
                bend(S, end, nxt, u, v, phi[k + 1], left[k + 1] != 0, w0);
                cur = nxt;
            }
        }
        R.cl.clear();
        for (const auto& q : S) { R.cl.push_back({q.x, q.y}); R.clw.push_back(q.w); }
        emit(R, S);
        R.off.push_back((int64_t)R.x.size());
    }

    int64_t run(int nthreads) {
        res.assign(specs.size(), Result());
        int nth = nthreads > 0 ? nthreads : default_threads();
        nth = std::max(1, std::min<int>(nth, (int)std::max<size_t>(1, specs.size() / 4)));
        std::atomic<size_t> next{0};
        auto worker = [&]() {
            for (;;) {
                const size_t i0 = next.fetch_add(16);
                if (i0 >= specs.size()) break;
                for (size_t i = i0; i < std::min(specs.size(), i0 + 16); ++i) build(i);
            }
        };
        std::vector<std::thread> th;
        for (int t = 1; t < nth; ++t) th.emplace_back(worker);
        worker();
        for (auto& t : th) t.join();
        int64_t nerr = 0;
        for (const auto& r : res) nerr += r.err != 0;
        return nerr;
    }
};

}  // namespace

// ---------------------------------------------------------------- C ABI
extern "C" void* pic_router_new(const pic_route_opts* o) {
    auto* r = new Router();
    if (o) r->o = *o;
    r->init();
    return r;
}

extern "C" void pic_router_free(void* h) { delete (Router*)h; }

extern "C" const char* pic_router_error(void* h) {
    auto* r = (Router*)h;
    if (!r->error.empty()) return r->error.c_str();
    for (size_t i = 0; i < r->res.size(); ++i)
        if (r->res[i].err) { r->error = "route " + std::to_string(i) + ": " + r->res[i].msg; return r->error.c_str(); }
    return "";
}

extern "C" int64_t pic_route_add(void* h, const pic_port* a, const pic_port* b, int32_t mode,
                                 int64_t nwp, const double* wpx, const double* wpy,
                                 int64_t nw, const double* seg_width) {
    auto* r = (Router*)h;
    if (!a || !b) return -1;
    Spec s;
    s.a = *a; s.b = *b; s.mode = mode;
    for (int64_t k = 0; k < nwp; ++k) s.wp.push_back({wpx[k], wpy[k]});
    for (int64_t k = 0; k < nw; ++k) s.segw.push_back(seg_width[k]);
    r->specs.push_back(std::move(s));
    return (int64_t)r->specs.size() - 1;
}

extern "C" int64_t pic_route_bundle(void* h, int64_t n, const pic_port* a, const pic_port* b) {
    auto* r = (Router*)h;
    if (n <= 0) return -1;
    const P2 da = dir_deg(a[0].angle), db = dir_deg(b[0].angle);
    for (int64_t k = 1; k < n; ++k) {
        if (a[k].angle != a[0].angle || b[k].angle != b[0].angle) { r->error = "bundle ports must share directions"; return -1; }
    }
    const P2 O{a[0].x, a[0].y};
    auto canon = [&](const pic_port& p) { return rotinv(P2{p.x, p.y} - O, da); };
    P2 v = rotinv(P2{-db.x, -db.y}, da);
    v = {std::round(v.x), std::round(v.y)};
    std::vector<int64_t> ia(n), ib(n);
    for (int64_t k = 0; k < n; ++k) { ia[k] = k; ib[k] = k; }
    std::sort(ia.begin(), ia.end(), [&](int64_t p, int64_t q) { return canon(a[p]).y < canon(a[q]).y; });
    const double L = r->T90 + std::max(0.0, r->o.min_straight);
    const double pitch = r->o.pitch > 0 ? r->o.pitch : 2 * std::max(a[0].width, 1.0);
    std::vector<double> turn(n, 0.0);
    std::vector<char> has(n, 0);
    if (v.x > 0) {
        std::sort(ib.begin(), ib.end(), [&](int64_t p, int64_t q) { return canon(b[p]).y < canon(b[q]).y; });
        double xa = -1e300, xb = 1e300;
        for (int64_t k = 0; k < n; ++k) { xa = std::max(xa, canon(a[k]).x); xb = std::min(xb, canon(b[k]).x); }
        // groups going up / down: staggered turns, the outermost turns first
        std::vector<int64_t> up, dn;
        for (int64_t k = 0; k < n; ++k) (canon(b[ib[k]]).y > canon(a[ia[k]]).y ? up : dn).push_back(k);
        auto place = [&](const std::vector<int64_t>& g, bool upg) {
            const int64_t m = (int64_t)g.size();
            if (!m) return;
            const double mid = 0.5 * (xa + L + xb - L);
            const double x0 = mid - 0.5 * (double)(m - 1) * pitch;
            for (int64_t j = 0; j < m; ++j) {
                const int64_t k = g[(size_t)j];
                const double xt = x0 + (double)(upg ? (m - 1 - j) : j) * pitch;
                turn[k] = xt - canon(a[ia[k]]).x; has[k] = 1;
            }
        };
        place(up, true); place(dn, false);
    } else if (v.x < 0) {
        std::sort(ib.begin(), ib.end(), [&](int64_t p, int64_t q) { return canon(b[p]).y < canon(b[q]).y; });
        double yamax = -1e300, ybmin = 1e300;
        for (int64_t k = 0; k < n; ++k) { yamax = std::max(yamax, canon(a[k]).y); ybmin = std::min(ybmin, canon(b[k]).y); }
        const bool above = ybmin > yamax;
        if (above) std::reverse(ib.begin(), ib.end());     // lowest a <-> highest b (outermost)
        double xr = -1e300;
        for (int64_t k = 0; k < n; ++k) xr = std::max(xr, std::max(canon(a[k]).x + L, canon(b[k]).x + L));
        for (int64_t k = 0; k < n; ++k) {
            const int64_t rank = above ? (n - 1 - k) : k;  // outermost wire gets the largest x
            turn[k] = xr + (double)rank * pitch - canon(a[ia[k]]).x; has[k] = 1;
        }
    } else {
        // L: arriving moving +y: larger a.y pairs with smaller b.x; moving -y: same order
        const bool upw = v.y > 0;
        std::sort(ib.begin(), ib.end(), [&](int64_t p, int64_t q) {
            return upw ? canon(b[p]).x > canon(b[q]).x : canon(b[p]).x < canon(b[q]).x; });
    }
    const int64_t first = (int64_t)r->specs.size();
    for (int64_t k = 0; k < n; ++k) {
        Spec s;
        s.a = a[ia[k]]; s.b = b[ib[k]]; s.mode = PIC_ROUTE_MANHATTAN;
        s.has_turn = has[k] != 0; s.turn = turn[k];
        r->specs.push_back(std::move(s));
    }
    return first;
}

extern "C" int64_t pic_router_run(void* h, int32_t nthreads) { return ((Router*)h)->run(nthreads); }

extern "C" int64_t pic_router_count(void* h, int64_t* nvert) {
    auto* r = (Router*)h;
    int64_t np = 0, nv = 0;
    for (const auto& x : r->res) { np += (int64_t)x.off.size() - 1; nv += (int64_t)x.x.size(); }
    if (nvert) *nvert = nv;
    return np;
}

extern "C" void pic_router_get(void* h, int64_t* route_id, int64_t* off, int64_t* x, int64_t* y) {
    auto* r = (Router*)h;
    int64_t p = 0, v = 0;
    for (size_t i = 0; i < r->res.size(); ++i) {
        const auto& R = r->res[i];
        for (size_t k = 0; k + 1 < R.off.size(); ++k) {
            if (route_id) route_id[p] = (int64_t)i;
            off[p++] = v + R.off[k];
        }
        std::memcpy(x + v, R.x.data(), R.x.size() * sizeof(int64_t));
        std::memcpy(y + v, R.y.data(), R.y.size() * sizeof(int64_t));
        v += (int64_t)R.x.size();
    }
    off[p] = v;
}

extern "C" int64_t pic_router_centerline(void* h, int64_t route, int64_t cap, double* x, double* y, double* w) {
    auto* r = (Router*)h;
    if (route < 0 || route >= (int64_t)r->res.size()) return 0;
    const auto& R = r->res[(size_t)route];
    const int64_t n = (int64_t)R.cl.size();
    for (int64_t k = 0; k < std::min(n, cap); ++k) {
        x[k] = R.cl[(size_t)k].x; y[k] = R.cl[(size_t)k].y;
        if (w) w[k] = k < (int64_t)R.clw.size() ? R.clw[(size_t)k] : 0;
    }
    return n;
}

extern "C" int pic_router_write_oasis(void* h, const char* path, double unit, int32_t per_route_cells) {
    auto* r = (Router*)h;
    oasis_writer::Writer w;
    oasis_writer::Options opt;
    if (unit > 0) opt.unit = unit;
    if (!w.open(path, opt)) { r->error = w.error(); return 1; }
    const uint64_t L = (uint64_t)r->o.layer, D = (uint64_t)r->o.datatype;
    auto put = [&](const Result& R) {
        for (size_t k = 0; k + 1 < R.off.size(); ++k) {
            std::vector<ldbgeom::Pt> p;
            for (int64_t i = R.off[k]; i < R.off[k + 1]; ++i) p.push_back({R.x[(size_t)i], R.y[(size_t)i]});
            w.polygon(L, D, p.data(), p.size());
        }
    };
    w.add_top_cell("TOP");
    if (per_route_cells) {
        for (size_t i = 0; i < r->res.size(); ++i) {
            w.begin_cell("R" + std::to_string(i));
            put(r->res[i]);
            w.end_cell();
        }
        w.begin_cell("TOP");
        oasis_writer::Transform t;
        for (size_t i = 0; i < r->res.size(); ++i) w.placement("R" + std::to_string(i), t);
        w.end_cell();
    } else {
        w.begin_cell("TOP");
        for (const auto& R : r->res) put(R);
        w.end_cell();
    }
    if (!w.close()) { r->error = w.error(); return 1; }
    return 0;
}

// placement of a cell in the open cell of an ldb_ow_* writer (angle: degrees, multiples of 90
// are exact)
extern "C" void ldb_ow_placement(void* h, const char* cell, int64_t x, int64_t y, double angle, int32_t mirror) {
    oasis_writer::Transform t;
    t.x = x; t.y = y; t.angle = angle; t.mirror = mirror != 0;
    ((oasis_writer::Writer*)h)->placement(cell, t);
}
