// db_multibeam_writer.cpp - raster multibeam mask writer data prep:
//   one layer of a GDSII/OASIS file -> gray-level pixel coverage -> proximity (2-Gaussian PSF)
//   dose correction -> quantised per-pixel dose -> row-run shots, frame/stripe schedule -> OASIS.
// Refs: Chang, J. Vac. Sci. Technol. 12(6) 1975 (double-Gaussian proximity PSF).
//
// Model and its limits (stated, not hidden):
//  * Coverage: exact in x, 4 sub-rows per pixel in y (rectilinear and any-angle polygons, flattened
//    hierarchy).  Overlapping polygons are clamped to coverage 1 (exact for full overlaps).
//  * Exposure E = (S*D + eta * L*D) / (1+eta) with Gaussian S (sigma_short) and L (sigma_long);
//    the long kernel is applied on a block-averaged coarse grid (pixel ~ sigma_long/8) and
//    bilinearly upsampled.  Outside the pattern is zero (no clamp padding).
//  * Correction: fixed-point iteration C <- C * P / E on pattern pixels (D = P * C), so a fully
//    covered pixel converges to E = 1 (large pads, isolated lines alike).  The report gives the
//    residual max |E-1| over fully covered pixels; pass requires it <= tol and no clamped pixels.
//  * Dose codes: q = round(D/Dmax * (2^bits - 1)), bits in [1,16]; 0 means no exposure.
//  * Shots: maximal runs of equal code along a pixel row; OASIS output puts them on layer
//    out_layer with datatype = top 8 bits of the code (dose class); the CSV carries full codes.
//  * Schedule: frame (field) major, then row, serpentine in meander mode; beam = row mod beams
//    (a beam column spans `beams` rows of a stripe).  dwell per pass = Q / (I_beam * passes).
//  * fracture=circle (opt-in; the default fracture=pixel path above is unchanged): CircleRule of
//    Zhang et al., "Fracturing-aware Curvilinear ILT via Circular E-beam Mask Writer", DAC'24,
//    doi:10.1145/3649329.3655926 (Algorithm 1) on the binarised coverage (>= 0.5): 8-connected
//    regions -> Zhang-Suen skeleton -> DFS over the skeleton, a centre every m steps -> radius by
//    cover rate |C n A|/|C|, taking the largest radius whose cover rate is >= I (circle_rule=paper:
//    the first radius below I, as printed).  circles_in=file.csv writes a given shot list instead
//    (e.g. CircleOpt from src/regress/ebeam_circle).  Output: CIRCLE records (datatype = dose class
//    round(255 q)), a circles CSV, MRC (min radius, min space, necks), shot counts and write-time
//    estimates for circles vs a VSB Manhattan fracture of the same bitmap.  Mirrors circle_rule in
//    src/regress/ebeam_circle/CircleFrac.jl shot for shot (same neighbour order and tie rules).
#include "layoutdb.h"
#include "oasis_writer.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

static void usage() {
    std::fprintf(stderr,
        "db_multibeam_writer in.oas|gds out.oas [layer=L[/D]] [pixel_nm=20] [field_um=200] [dac_bits=16]\n"
        "  [beams=256] [current_nA=1.0] [dwell_ns=100] [dose_uC_cm2=100] [sigma_short_nm=10] [fog_sigma_um=10]\n"
        "  [eta=0.5] [passes=1] [iters=12] [tol=0.02] [mode=meander|raster] [out_layer=9000] [report=file]\n"
        "  [fracture=pixel|circle] circle mode: [circle_m_nm=48] [circle_rmin_nm=16] [circle_rmax_nm=200]\n"
        "  [circle_cover=0.9] [circle_rule=largest|paper] [circles_in=shots.csv] [mrc_space_nm=20] [mrc_neck_nm=20]\n"
        "  [shot_settle_ns=50] [current_density_A_cm2=800] [target_tsv=bitmap.tsv]\n");
}

struct Cfg {
    std::string in, out, report;
    int32_t layer = -1, dtype = 0; bool has_layer = false;
    double pixel_nm = 20.0, field_um = 200.0, current_nA = 1.0, dwell_ns = 100.0;
    double base_dose_uC_cm2 = 100.0;
    double sigma_short_nm = 10.0;   // forward scattering + beam blur
    double sigma_long_um = 10.0;    // backscatter range
    double eta = 0.5;               // backscatter ratio
    double tol = 0.02;
    int beams = 256, dac_bits = 16, passes = 1, iters = 12, out_layer = 9000;
    std::string mode = "meander";
    // fracture=circle (CircleRule); none of these are used by the default fracture=pixel path
    std::string fracture = "pixel", circle_rule = "largest", circles_in, target_tsv;
    double circle_m_nm = 48, circle_rmin_nm = 16, circle_rmax_nm = 200, circle_cover = 0.9;
    double mrc_space_nm = 20, mrc_neck_nm = 20, shot_settle_ns = 50, current_density_A_cm2 = 800;
};

static bool parse_layer(const std::string& s, int32_t& l, int32_t& d) {   // L or L/D, nothing else
    char* end = nullptr; long a = strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || a < 0) return false;
    l = (int32_t)a; d = 0;
    if (*end == '/' || *end == ':') {
        const char* p = end + 1; long b = strtol(p, &end, 10);
        if (end == p || b < 0) return false;
        d = (int32_t)b;
    }
    return *end == 0;
}

static bool num(const std::string& v, double& o) { char* e; o = strtod(v.c_str(), &e); return e != v.c_str() && *e == 0; }
static bool inum(const std::string& v, int& o) { char* e; long x = strtol(v.c_str(), &e, 10); o = (int)x; return e != v.c_str() && *e == 0; }

static bool parse_args(int argc, char** argv, Cfg& c) {
    if (argc < 3) { usage(); return false; }
    c.in = argv[1]; c.out = argv[2]; c.report = c.out + ".report.txt";
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i]; auto eq = a.find('=');
        if (eq == std::string::npos) { std::fprintf(stderr, "bad argument %s\n", a.c_str()); return false; }
        std::string k = a.substr(0, eq), v = a.substr(eq + 1);
        bool ok = true;
        if (k == "layer") ok = c.has_layer = parse_layer(v, c.layer, c.dtype);
        else if (k == "pixel_nm") ok = num(v, c.pixel_nm);
        else if (k == "field_um") ok = num(v, c.field_um);
        else if (k == "dac_bits") ok = inum(v, c.dac_bits);
        else if (k == "beams") ok = inum(v, c.beams);
        else if (k == "current_nA") ok = num(v, c.current_nA);
        else if (k == "dwell_ns") ok = num(v, c.dwell_ns);
        else if (k == "dose_uC_cm2") ok = num(v, c.base_dose_uC_cm2);
        else if (k == "sigma_short_nm") ok = num(v, c.sigma_short_nm);
        else if (k == "fog_sigma_um" || k == "sigma_long_um") ok = num(v, c.sigma_long_um);
        else if (k == "eta") ok = num(v, c.eta);
        else if (k == "passes") ok = inum(v, c.passes);
        else if (k == "iters") ok = inum(v, c.iters);
        else if (k == "tol") ok = num(v, c.tol);
        else if (k == "out_layer") ok = inum(v, c.out_layer);
        else if (k == "mode") { c.mode = v; ok = (v == "meander" || v == "raster"); }
        else if (k == "report") c.report = v;
        else if (k == "fracture") { c.fracture = v; ok = (v == "pixel" || v == "circle"); }
        else if (k == "circle_rule") { c.circle_rule = v; ok = (v == "largest" || v == "paper"); }
        else if (k == "circles_in") { c.circles_in = v; ok = !v.empty(); }
        else if (k == "target_tsv") { c.target_tsv = v; ok = !v.empty(); }
        else if (k == "circle_m_nm") ok = num(v, c.circle_m_nm) && c.circle_m_nm > 0;
        else if (k == "circle_rmin_nm") ok = num(v, c.circle_rmin_nm) && c.circle_rmin_nm > 0;
        else if (k == "circle_rmax_nm") ok = num(v, c.circle_rmax_nm) && c.circle_rmax_nm > 0;
        else if (k == "circle_cover") ok = num(v, c.circle_cover) && c.circle_cover > 0 && c.circle_cover <= 1;
        else if (k == "mrc_space_nm") ok = num(v, c.mrc_space_nm) && c.mrc_space_nm >= 0;
        else if (k == "mrc_neck_nm") ok = num(v, c.mrc_neck_nm) && c.mrc_neck_nm >= 0;
        else if (k == "shot_settle_ns") ok = num(v, c.shot_settle_ns) && c.shot_settle_ns >= 0;
        else if (k == "current_density_A_cm2") ok = num(v, c.current_density_A_cm2) && c.current_density_A_cm2 > 0;
        else ok = false;
        if (!ok) { std::fprintf(stderr, "bad argument %s\n", a.c_str()); return false; }
    }
    if (!(c.pixel_nm > 0 && c.field_um > 0 && c.current_nA > 0 && c.dwell_ns > 0 && c.base_dose_uC_cm2 > 0 &&
          c.sigma_short_nm > 0 && c.sigma_long_um > 0 && c.eta >= 0 && c.tol > 0 &&
          c.beams >= 1 && c.passes >= 1 && c.iters >= 0 && c.dac_bits >= 1 && c.dac_bits <= 16 && c.out_layer >= 0)) {
        std::fprintf(stderr, "argument out of range (need positive sizes/currents, dac_bits 1..16, beams/passes >= 1)\n");
        return false;
    }
    return true;
}

struct Poly { std::vector<int64_t> x, y; };
struct Collector {
    const Cfg* cfg; std::vector<Poly> polys; std::set<std::pair<int, int>> layers;
    int64_t xmin = INT64_MAX, ymin = INT64_MAX, xmax = INT64_MIN, ymax = INT64_MIN;
    uint64_t paths = 0;
};
static void on_poly(void* ud, const char*, int layer, int datatype, int kind, int n, const int64_t* xs, const int64_t* ys) {
    auto* c = (Collector*)ud;
    c->layers.insert({ layer, datatype });
    if (c->cfg->has_layer && (layer != c->cfg->layer || datatype != c->cfg->dtype)) return;
    if (n < 3) return;
    if (kind == 1) c->paths++;
    Poly p; p.x.assign(xs, xs + n); p.y.assign(ys, ys + n);
    for (int i = 0; i < n; i++) {
        c->xmin = std::min(c->xmin, xs[i]); c->xmax = std::max(c->xmax, xs[i]);
        c->ymin = std::min(c->ymin, ys[i]); c->ymax = std::max(c->ymax, ys[i]);
    }
    c->polys.push_back(std::move(p));
}

// ---- grid helpers -----------------------------------------------------------------------------
struct Grid { int64_t nx = 0, ny = 0; std::vector<double> v; double& at(int64_t x, int64_t y) { return v[(size_t)y * nx + x]; } };

static std::vector<double> gauss_kernel(double sigma_px, int& r) {
    r = std::max(1, (int)std::ceil(3.0 * sigma_px));
    std::vector<double> k(2 * r + 1); double s = 0;
    for (int i = -r; i <= r; i++) { k[i + r] = std::exp(-0.5 * i * i / (sigma_px * sigma_px)); s += k[i + r]; }
    for (auto& x : k) x /= s;
    return k;
}
// separable Gaussian, zero outside the grid (no pattern there)
static std::vector<double> blur(const std::vector<double>& in, int64_t nx, int64_t ny, double sigma_px) {
    if (sigma_px < 0.05) return in;
    int r; auto k = gauss_kernel(sigma_px, r);
    std::vector<double> t(in.size(), 0.0), o(in.size(), 0.0);
    for (int64_t y = 0; y < ny; y++) for (int64_t x = 0; x < nx; x++) {
        double s = 0; int64_t lo = std::max<int64_t>(-r, -x), hi = std::min<int64_t>(r, nx - 1 - x);
        const double* row = &in[(size_t)y * nx + x];
        for (int64_t j = lo; j <= hi; j++) s += k[j + r] * row[j];
        t[(size_t)y * nx + x] = s;
    }
    for (int64_t y = 0; y < ny; y++) {
        int64_t lo = std::max<int64_t>(-r, -y), hi = std::min<int64_t>(r, ny - 1 - y);
        for (int64_t x = 0; x < nx; x++) {
            double s = 0;
            for (int64_t j = lo; j <= hi; j++) s += k[j + r] * t[(size_t)(y + j) * nx + x];
            o[(size_t)y * nx + x] = s;
        }
    }
    return o;
}
// long-range blur on an f x f block-averaged grid, bilinear upsample
static std::vector<double> blur_long(const std::vector<double>& in, int64_t nx, int64_t ny, double sigma_px) {
    int64_t f = std::max<int64_t>(1, (int64_t)std::floor(sigma_px / 8.0));
    if (f == 1) return blur(in, nx, ny, sigma_px);
    int64_t cx = (nx + f - 1) / f, cy = (ny + f - 1) / f;
    std::vector<double> c((size_t)(cx * cy), 0.0);
    for (int64_t y = 0; y < ny; y++) for (int64_t x = 0; x < nx; x++) c[(size_t)(y / f) * cx + x / f] += in[(size_t)y * nx + x];
    for (auto& v : c) v /= (double)(f * f);   // edge blocks: zero beyond the grid is the true value
    auto b = blur(c, cx, cy, sigma_px / (double)f);
    std::vector<double> o(in.size());
    for (int64_t y = 0; y < ny; y++) {
        double fy = (y + 0.5) / f - 0.5; int64_t y0 = (int64_t)std::floor(fy); double wy = fy - y0;
        int64_t ya = std::clamp<int64_t>(y0, 0, cy - 1), yb = std::clamp<int64_t>(y0 + 1, 0, cy - 1);
        for (int64_t x = 0; x < nx; x++) {
            double fx = (x + 0.5) / f - 0.5; int64_t x0 = (int64_t)std::floor(fx); double wx = fx - x0;
            int64_t xa = std::clamp<int64_t>(x0, 0, cx - 1), xb = std::clamp<int64_t>(x0 + 1, 0, cx - 1);
            o[(size_t)y * nx + x] = (1 - wy) * ((1 - wx) * b[ya * cx + xa] + wx * b[ya * cx + xb]) +
                                    wy * ((1 - wx) * b[yb * cx + xa] + wx * b[yb * cx + xb]);
        }
    }
    return o;
}

// coverage: exact horizontal overlap on 4 sub-rows per pixel row (even-odd fill)
static void rasterize(const Poly& p, Grid& g, double ox, double oy, double px) {
    const int SUB = 4;
    size_t n = p.x.size();
    double ylo = 1e300, yhi = -1e300;
    for (size_t i = 0; i < n; i++) { ylo = std::min(ylo, (double)p.y[i]); yhi = std::max(yhi, (double)p.y[i]); }
    int64_t r0 = std::max<int64_t>(0, (int64_t)std::floor((ylo - oy) / px)), r1 = std::min<int64_t>(g.ny - 1, (int64_t)std::floor((yhi - oy) / px));
    std::vector<double> xs;
    for (int64_t r = r0; r <= r1; r++) for (int s = 0; s < SUB; s++) {
        double yc = oy + (r + (s + 0.5) / SUB) * px;
        xs.clear();
        for (size_t i = 0; i < n; i++) {
            size_t j = (i + 1) % n;
            double ya = (double)p.y[i], yb = (double)p.y[j];
            if ((ya <= yc) != (yb <= yc)) xs.push_back(p.x[i] + (yc - ya) * (double)(p.x[j] - p.x[i]) / (yb - ya));
        }
        std::sort(xs.begin(), xs.end());
        for (size_t k = 0; k + 1 < xs.size(); k += 2) {
            double a = (xs[k] - ox) / px, b = (xs[k + 1] - ox) / px;
            int64_t c0 = std::max<int64_t>(0, (int64_t)std::floor(a)), c1 = std::min<int64_t>(g.nx - 1, (int64_t)std::floor(b));
            for (int64_t c = c0; c <= c1; c++) {
                double ov = std::min(b, (double)(c + 1)) - std::max(a, (double)c);
                if (ov > 0) g.at(c, r) += ov / SUB;
            }
        }
    }
}

struct Shot { int64_t x, y, w, h; double dose; uint32_t q; int frame; int beam; int64_t row; };

// ---- fracture=circle: CircleRule (Algorithm 1, Zhang et al. DAC'24) ------------------------------
// Grid index k = j*nx + i (0-based); scans run j outer, i inner, which is the column-major order of
// the Julia reference (CircleFrac.jl), so labels, skeleton start points and DFS order agree.
static const int NB8[8][2] = { {1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1} };
struct CShot { double x, y, r, q; };     // circle rule: pixel units (0-based centres); output: dbu

static int32_t label8(const std::vector<uint8_t>& A, int64_t nx, int64_t ny, std::vector<int32_t>& lab) {
    lab.assign(A.size(), 0); int32_t n = 0; std::vector<int64_t> st;
    for (int64_t j = 0; j < ny; j++) for (int64_t i = 0; i < nx; i++) {
        size_t k0 = (size_t)(j * nx + i);
        if (!A[k0] || lab[k0]) continue;
        lab[k0] = ++n; st.push_back((int64_t)k0);
        while (!st.empty()) {
            int64_t c = st.back(); st.pop_back();
            int64_t a = c % nx, b = c / nx;
            for (const auto& d : NB8) {
                int64_t u = a + d[0], v = b + d[1];
                if (u < 0 || v < 0 || u >= nx || v >= ny) continue;
                size_t k = (size_t)(v * nx + u);
                if (A[k] && !lab[k]) { lab[k] = n; st.push_back((int64_t)k); }
            }
        }
    }
    return n;
}

// Zhang-Suen thinning; P2..P9 clockwise from north with y up (P2=(i,j+1), P4=(i+1,j), ...).
static std::vector<uint8_t> zhang_suen(const std::vector<uint8_t>& A, int64_t sx, int64_t sy) {
    const int64_t W = sx + 2, H = sy + 2;
    std::vector<uint8_t> S((size_t)(W * H), 0);
    for (int64_t j = 0; j < sy; j++) for (int64_t i = 0; i < sx; i++) S[(size_t)((j + 1) * W + i + 1)] = A[(size_t)(j * sx + i)];
    auto at = [&](int64_t i, int64_t j) { return (int)S[(size_t)(j * W + i)]; };
    std::vector<size_t> del;
    for (;;) {
        bool changed = false;
        for (int step = 0; step < 2; step++) {
            del.clear();
            for (int64_t j = 1; j <= sy; j++) for (int64_t i = 1; i <= sx; i++) {
                if (!at(i, j)) continue;
                int p2 = at(i, j + 1), p3 = at(i + 1, j + 1), p4 = at(i + 1, j), p5 = at(i + 1, j - 1);
                int p6 = at(i, j - 1), p7 = at(i - 1, j - 1), p8 = at(i - 1, j), p9 = at(i - 1, j + 1);
                int B = p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9;
                if (B < 2 || B > 6) continue;
                int seq[9] = { p2, p3, p4, p5, p6, p7, p8, p9, p2 }, tr = 0;
                for (int k = 0; k < 8; k++) if (!seq[k] && seq[k + 1]) tr++;
                if (tr != 1) continue;
                if (step == 0) { if ((p2 && p4 && p6) || (p4 && p6 && p8)) continue; }
                else { if ((p2 && p4 && p8) || (p2 && p6 && p8)) continue; }
                del.push_back((size_t)(j * W + i));
            }
            for (size_t d : del) S[d] = 0;
            if (!del.empty()) changed = true;
        }
        if (!changed) break;
    }
    std::vector<uint8_t> out((size_t)(sx * sy));
    for (int64_t j = 0; j < sy; j++) for (int64_t i = 0; i < sx; i++) out[(size_t)(j * sx + i)] = S[(size_t)((j + 1) * W + i + 1)];
    return out;
}

// |C(u,r) n A_id| / |C(u,r)|, lattice disc; pixels off the grid count in |C| only
static double cover_rate(const std::vector<int32_t>& lab, int64_t nx, int64_t ny, int32_t id, int64_t ux, int64_t uy, int64_t r) {
    int64_t tot = 0, in = 0;
    for (int64_t b = -r; b <= r; b++) for (int64_t a = -r; a <= r; a++) {
        if (a * a + b * b > r * r) continue;
        tot++;
        int64_t u = ux + a, v = uy + b;
        if (u >= 0 && v >= 0 && u < nx && v < ny && lab[(size_t)(v * nx + u)] == id) in++;
    }
    return (double)in / (double)tot;
}
// Algorithm 1 lines 19-23; rule "largest": largest r of the leading run with cover >= I (rmax if none
// fails, rmin if rmin already fails); rule "paper": the first r with cover < I, none if no r fails.
static int64_t pick_radius(const std::vector<int32_t>& lab, int64_t nx, int64_t ny, int32_t id, int64_t ux, int64_t uy,
                           int64_t rmin, int64_t rmax, double I, bool paper) {
    for (int64_t r = rmin; r <= rmax; r++)
        if (cover_rate(lab, nx, ny, id, ux, uy, r) < I) return paper ? r : std::max(rmin, r - 1);
    return paper ? 0 : rmax;
}

static std::vector<CShot> circle_rule(const std::vector<uint8_t>& T, int64_t nx, int64_t ny, int64_t m, int64_t rmin,
                                      int64_t rmax, double I, bool paper) {
    std::vector<int32_t> lab; int32_t n = label8(T, nx, ny, lab);
    std::vector<std::array<int64_t, 4>> bb((size_t)n, { INT64_MAX, INT64_MAX, -1, -1 });
    for (int64_t j = 0; j < ny; j++) for (int64_t i = 0; i < nx; i++) {
        int32_t id = lab[(size_t)(j * nx + i)]; if (!id) continue;
        auto& b = bb[(size_t)id - 1];
        b[0] = std::min(b[0], i); b[1] = std::min(b[1], j); b[2] = std::max(b[2], i); b[3] = std::max(b[3], j);
    }
    std::vector<CShot> out;
    struct Item { int64_t a, b, c; };
    std::vector<Item> st;
    for (int32_t id = 1; id <= n; id++) {
        const auto& b = bb[(size_t)id - 1];
        const int64_t i0 = b[0], j0 = b[1], sx = b[2] - b[0] + 1, sy = b[3] - b[1] + 1;
        std::vector<uint8_t> A((size_t)(sx * sy));
        for (int64_t j = 0; j < sy; j++) for (int64_t i = 0; i < sx; i++) A[(size_t)(j * sx + i)] = lab[(size_t)((j + j0) * nx + i + i0)] == id;
        std::vector<uint8_t> S = zhang_suen(A, sx, sy);
        if (std::find(S.begin(), S.end(), 1) == S.end()) {      // thinned away: pixel nearest the centroid
            double ci = 0, cj = 0; int64_t cnt = 0;
            for (int64_t j = 0; j < sy; j++) for (int64_t i = 0; i < sx; i++) if (A[(size_t)(j * sx + i)]) { ci += (double)(i + 1); cj += (double)(j + 1); cnt++; }
            ci /= (double)cnt; cj /= (double)cnt;
            double best = 1e300; size_t bk = 0;
            for (int64_t j = 0; j < sy; j++) for (int64_t i = 0; i < sx; i++) if (A[(size_t)(j * sx + i)]) {
                double d = ((double)(i + 1) - ci) * ((double)(i + 1) - ci) + ((double)(j + 1) - cj) * ((double)(j + 1) - cj);
                if (d < best) { best = d; bk = (size_t)(j * sx + i); }
            }
            S[bk] = 1;
        }
        std::vector<uint8_t> V(S.size(), 0);
        for (;;) {
            int64_t start = -1;
            for (int64_t j = 0; j < sy && start < 0; j++) for (int64_t i = 0; i < sx; i++) {
                if (!S[(size_t)(j * sx + i)] || V[(size_t)(j * sx + i)]) continue;
                int deg = 0;
                for (const auto& d : NB8) {
                    int64_t u = i + d[0], v = j + d[1];
                    if (u >= 0 && v >= 0 && u < sx && v < sy && S[(size_t)(v * sx + u)]) deg++;
                }
                if (deg <= 1) { start = j * sx + i; break; }
            }
            if (start < 0)
                for (size_t k = 0; k < S.size(); k++) if (S[k] && !V[k]) { start = (int64_t)k; break; }
            if (start < 0) break;
            st.push_back({ start % sx, start / sx, 0 });
            while (!st.empty()) {
                Item it = st.back(); st.pop_back();
                size_t k = (size_t)(it.b * sx + it.a);
                if (V[k]) continue;
                V[k] = 1;
                for (const auto& d : NB8) {
                    int64_t u = it.a + d[0], v = it.b + d[1];
                    if (u >= 0 && v >= 0 && u < sx && v < sy && S[(size_t)(v * sx + u)] && !V[(size_t)(v * sx + u)]) st.push_back({ u, v, it.c + 1 });
                }
                if (it.c % m == 0) {
                    int64_t gx = it.a + i0, gy = it.b + j0;
                    int64_t r = pick_radius(lab, nx, ny, id, gx, gy, rmin, rmax, I, paper);
                    if (r > 0) out.push_back({ (double)gx, (double)gy, (double)r, 1.0 });
                }
            }
        }
    }
    return out;
}

// VSB Manhattan fracture count: maximal row runs merged with the identical run of the next row
static uint64_t rect_fracture_count(const std::vector<uint8_t>& T, int64_t nx, int64_t ny, uint64_t& row_runs) {
    std::map<std::pair<int64_t, int64_t>, int64_t> open;
    uint64_t rects = 0; row_runs = 0;
    for (int64_t j = 0; j <= ny; j++) {
        std::set<std::pair<int64_t, int64_t>> runs;
        if (j < ny) for (int64_t i = 0; i < nx;) {
            if (T[(size_t)(j * nx + i)]) { int64_t a = i; while (i < nx && T[(size_t)(j * nx + i)]) i++; runs.insert({ a, i - 1 }); row_runs++; }
            else i++;
        }
        for (auto it = open.begin(); it != open.end();) {
            if (!runs.count(it->first)) { rects++; it = open.erase(it); } else ++it;
        }
        for (const auto& r : runs) open.emplace(r, j);
    }
    return rects;
}

struct MrcResult { uint64_t radius = 0, space = 0, neck = 0; double min_gap = 1e300, min_r = 1e300; };
// nm.  Space: disjoint pair closer than `space`, unless other shots bridge the gap (5 points along the
// gap segment all covered).  Neck (informational): overlapping non-nested pair with chord < `neck`,
// unless other shots cover both points +/- neck/2 across the centre line at the chord.
static MrcResult mrc_circles(const std::vector<CShot>& c, double rmin, double space, double neck) {
    MrcResult m;
    std::vector<size_t> o(c.size());
    for (size_t k = 0; k < c.size(); k++) { o[k] = k; m.min_r = std::min(m.min_r, c[k].r); if (c[k].r < rmin - 1e-9) m.radius++; }
    std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return c[a].x < c[b].x; });
    std::vector<double> xs(o.size()); for (size_t k = 0; k < o.size(); k++) xs[k] = c[o[k]].x;
    double rmax = 0; for (const auto& s : c) rmax = std::max(rmax, s.r);
    auto covered = [&](double x, double y, size_t a, size_t b) {
        for (size_t k = (size_t)(std::lower_bound(xs.begin(), xs.end(), x - rmax) - xs.begin()); k < xs.size() && xs[k] <= x + rmax; k++) {
            size_t q = o[k]; if (q == a || q == b) continue;
            if ((x - c[q].x) * (x - c[q].x) + (y - c[q].y) * (y - c[q].y) <= c[q].r * c[q].r + 1e-9) return true;
        }
        return false;
    };
    for (size_t a = 0; a < o.size(); a++) for (size_t b = a + 1; b < o.size(); b++) {
        const size_t ia = o[a], ib = o[b];
        const CShot &A = c[ia], &B = c[ib];
        if (B.x - A.x > A.r + rmax + space) break;
        double d = std::hypot(A.x - B.x, A.y - B.y), gap = d - A.r - B.r;
        double ux = d > 0 ? (B.x - A.x) / d : 1.0, uy = d > 0 ? (B.y - A.y) / d : 0.0;
        if (gap > 0) {
            m.min_gap = std::min(m.min_gap, gap);
            if (gap < space) {
                bool bridged = true;
                for (double t : { 0.0, 0.25, 0.5, 0.75, 1.0 })
                    if (!covered(A.x + (A.r + t * gap) * ux, A.y + (A.r + t * gap) * uy, ia, ib)) { bridged = false; break; }
                if (!bridged) m.space++;
            }
        } else if (d > std::fabs(A.r - B.r)) {
            double x = (d * d + A.r * A.r - B.r * B.r) / (2 * d);
            if (2 * std::sqrt(std::max(0.0, A.r * A.r - x * x)) < neck) {
                double cx = A.x + x * ux, cy = A.y + x * uy, h = neck / 2;
                if (!(covered(cx - h * uy, cy + h * ux, ia, ib) && covered(cx + h * uy, cy - h * ux, ia, ib))) m.neck++;
            }
        }
    }
    return m;
}

static bool read_circles_csv(const std::string& path, std::vector<CShot>& out) {   // id,x_nm,y_nm,r_nm[,dose_rel]
    std::ifstream in(path); if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        double v[5] = { 0, 0, 0, 0, 1.0 }; int nf = 0; size_t p = 0;
        bool numeric = true;
        while (nf < 5 && p <= line.size()) {
            size_t e = line.find(',', p); if (e == std::string::npos) e = line.size();
            std::string f = line.substr(p, e - p);
            if (!num(f, v[nf])) { numeric = false; break; }
            nf++; p = e + 1;
        }
        if (!numeric) { if (nf == 0) continue; return false; }    // header line, or a malformed row
        if (nf < 4 || !(v[3] > 0) || v[4] < 0) return false;
        out.push_back({ v[1], v[2], v[3], v[4] });
    }
    return true;
}

static int run_circle_mode(const Cfg& cfg, const Collector& col, const Grid& P, double ox, double oy, double px,
                           double dbu_nm, double dbu_per_um) {
    const int64_t nx = P.nx, ny = P.ny;
    std::vector<uint8_t> T((size_t)(nx * ny));
    for (size_t k = 0; k < T.size(); k++) T[k] = P.v[k] >= 0.5;
    const int64_t m = std::max<int64_t>(1, std::llround(cfg.circle_m_nm / cfg.pixel_nm));
    const int64_t rmin = std::max<int64_t>(1, std::llround(cfg.circle_rmin_nm / cfg.pixel_nm));
    const int64_t rmax = std::max<int64_t>(rmin, std::llround(cfg.circle_rmax_nm / cfg.pixel_nm));
    if (!cfg.target_tsv.empty()) {    // binarised layer for CircleOpt (CircleFrac.read_target_tsv)
        std::ofstream ot(cfg.target_tsv);
        char hb[256];
        std::snprintf(hb, sizeof hb, "# nx=%lld ny=%lld pixel_nm=%.6g ox_nm=%.6g oy_nm=%.6g\n", (long long)nx, (long long)ny,
                      cfg.pixel_nm, ox * dbu_nm, oy * dbu_nm);
        ot << hb;
        for (int64_t j = 0; j < ny; j++) {
            std::string row((size_t)(2 * nx - 1), ' ');
            for (int64_t i = 0; i < nx; i++) row[(size_t)(2 * i)] = T[(size_t)(j * nx + i)] ? '1' : '0';
            ot << row << "\n";
        }
        if (!ot) { std::fprintf(stderr, "cannot write target_tsv=%s\n", cfg.target_tsv.c_str()); return 2; }
    }
    std::vector<CShot> nm;     // shots in nm, absolute
    std::string source;
    if (!cfg.circles_in.empty()) {
        if (!read_circles_csv(cfg.circles_in, nm)) { std::fprintf(stderr, "cannot read circles_in=%s\n", cfg.circles_in.c_str()); return 2; }
        source = cfg.circles_in;
    } else {
        for (const auto& c : circle_rule(T, nx, ny, m, rmin, rmax, cfg.circle_cover, cfg.circle_rule == "paper"))
            nm.push_back({ (ox + (c.x + 0.5) * px) * dbu_nm, (oy + (c.y + 0.5) * px) * dbu_nm, c.r * px * dbu_nm, 1.0 });
        source = "circle_rule";
    }
    // union of the shots at pixel centres vs the binarised layer
    std::vector<uint8_t> U(T.size(), 0);
    for (const auto& c : nm) {
        double cx = (c.x / dbu_nm - ox) / px - 0.5, cy = (c.y / dbu_nm - oy) / px - 0.5, r = c.r / dbu_nm / px;
        for (int64_t j = std::max<int64_t>(0, (int64_t)std::floor(cy - r)); j <= std::min<int64_t>(ny - 1, (int64_t)std::ceil(cy + r)); j++)
            for (int64_t i = std::max<int64_t>(0, (int64_t)std::floor(cx - r)); i <= std::min<int64_t>(nx - 1, (int64_t)std::ceil(cx + r)); i++)
                if ((i - cx) * (i - cx) + (j - cy) * (j - cy) <= r * r) U[(size_t)(j * nx + i)] = 1;
    }
    uint64_t tpx = 0, upx = 0, xpx = 0;
    for (size_t k = 0; k < T.size(); k++) { tpx += T[k]; upx += U[k]; xpx += T[k] != U[k]; }
    uint64_t runs = 0, rects = rect_fracture_count(T, nx, ny, runs);
    MrcResult mr = mrc_circles(nm, cfg.circle_rmin_nm, cfg.mrc_space_nm, cfg.mrc_neck_nm);
    double qsum = 0; for (const auto& c : nm) qsum += c.q;
    const double texp = cfg.base_dose_uC_cm2 / cfg.current_density_A_cm2 * 1e-6;    // s per shot at dose 1
    const double t_circ = (double)nm.size() * cfg.shot_settle_ns * 1e-9 + qsum * texp;
    const double t_vsb = (double)rects * (cfg.shot_settle_ns * 1e-9 + texp);
    std::string csv = cfg.out + ".circles.csv";
    {
        std::ofstream oc(csv);
        oc << "id,x_nm,y_nm,r_nm,dose_rel,x_dbu,y_dbu,r_dbu\n";
        char buf[256];
        for (size_t k = 0; k < nm.size(); k++) {
            const auto& c = nm[k];
            std::snprintf(buf, sizeof buf, "%zu,%.3f,%.3f,%.3f,%.6f,%lld,%lld,%lld\n", k, c.x, c.y, c.r, c.q,
                          (long long)std::llround(c.x / dbu_nm), (long long)std::llround(c.y / dbu_nm), (long long)std::llround(c.r / dbu_nm));
            oc << buf;
        }
    }
    bool oas_ok;
    {
        oasis_writer::Writer w; oasis_writer::Options wo; wo.unit = dbu_per_um;
        oas_ok = w.open(cfg.out, wo);
        if (oas_ok) {
            w.begin_cell("MBW_CIRCLES");
            for (const auto& c : nm)
                w.circle((uint64_t)cfg.out_layer, (uint64_t)std::min(255L, std::lround(c.q * 255.0)),
                         std::llround(c.x / dbu_nm), std::llround(c.y / dbu_nm), std::max<int64_t>(1, std::llround(c.r / dbu_nm)));
            w.end_cell();
            oas_ok = w.close();
        }
        if (!oas_ok) std::fprintf(stderr, "failed to write %s\n", cfg.out.c_str());
    }
    const bool mrc_ok = mr.radius == 0 && mr.space == 0;
    const bool pass = oas_ok && mrc_ok && !nm.empty();
    std::ofstream r(cfg.report);
    r << "multibeam_writer_report\n";
    r << "mode=circle\ninput=" << cfg.in << "\noutput=" << cfg.out << "\n";
    r << "dbu_nm=" << dbu_nm << "\n";
    r << "layer=" << (cfg.has_layer ? std::to_string(cfg.layer) + "/" + std::to_string(cfg.dtype) : std::string("(single)")) << "\n";
    r << "bbox_dbu=" << col.xmin << "," << col.ymin << "," << col.xmax << "," << col.ymax << "\n";
    r << "input_polygons=" << col.polys.size() << "\n";
    r << "grid_nx=" << nx << " grid_ny=" << ny << " pixel_nm=" << cfg.pixel_nm << "\n";
    r << "circle_source=" << source << " circle_rule=" << cfg.circle_rule << " m_px=" << m << " rmin_px=" << rmin
      << " rmax_px=" << rmax << " cover=" << cfg.circle_cover << "\n";
    r << "circles=" << nm.size() << " dose_sum=" << qsum << "\n";
    r << "target_px=" << tpx << " union_px=" << upx << " xor_px=" << xpx << "\n";
    r << "vsb_rect_shots=" << rects << " pixel_row_runs=" << runs << "\n";
    r << "shot_settle_ns=" << cfg.shot_settle_ns << " current_density_A_cm2=" << cfg.current_density_A_cm2
      << " dose_uC_cm2=" << cfg.base_dose_uC_cm2 << "\n";
    r << "write_time_circle_s=" << t_circ << " write_time_vsb_s=" << t_vsb << "\n";
    r << "mrc_rmin_nm=" << cfg.circle_rmin_nm << " mrc_space_nm=" << cfg.mrc_space_nm << " mrc_neck_nm=" << cfg.mrc_neck_nm << "\n";
    r << "mrc_radius_viol=" << mr.radius << " mrc_space_viol=" << mr.space << " mrc_neck_viol=" << mr.neck
      << " mrc_min_gap_nm=" << (mr.min_gap < 1e299 ? mr.min_gap : -1) << " mrc_min_r_nm=" << (mr.min_r < 1e299 ? mr.min_r : -1) << "\n";
    r << "circles_csv=" << csv << "\n";
    r << "pass=" << (pass ? "true" : "false") << "\n";
    r.close();
    std::printf("multibeam_writer: mode=circle in=%s out=%s circles=%zu vsb_rects=%llu xor_px=%llu mrc_space=%llu mrc_radius=%llu "
                "t_circle_s=%.3g t_vsb_s=%.3g pass=%s report=%s\n", cfg.in.c_str(), cfg.out.c_str(), nm.size(),
                (unsigned long long)rects, (unsigned long long)xpx, (unsigned long long)mr.space, (unsigned long long)mr.radius,
                t_circ, t_vsb, pass ? "true" : "false", cfg.report.c_str());
    return pass ? 0 : 1;
}

int main(int argc, char** argv) {
    Cfg cfg; if (!parse_args(argc, argv, cfg)) return 2;
    char errbuf[512] = { 0 };
    ldb_open_opts_t oo{}; oo.flags = LDB_OPEN_SHAPES;   // exact polygons (default OASIS open staircases them)
    ldb_file_t* lf = ldb_open_opts(cfg.in.c_str(), &oo, errbuf, sizeof(errbuf));
    if (!lf) { std::fprintf(stderr, "open failed: %s\n", errbuf); return 2; }
    double dbu_per_um = ldb_dbu_per_micron(lf);
    if (!(dbu_per_um > 0)) { std::fprintf(stderr, "input has no valid database unit\n"); ldb_close(lf); return 2; }
    const double dbu_nm = 1000.0 / dbu_per_um;
    Collector col; col.cfg = &cfg;
    int pr = ldb_iterate_polygons_flat(lf, on_poly, &col);
    ldb_close(lf);
    if (pr != 0) { std::fprintf(stderr, "iterate failed %d\n", pr); return 2; }
    if (!cfg.has_layer && col.layers.size() > 1) {
        std::fprintf(stderr, "input has %zu layers; choose one with layer=L/D\n", col.layers.size()); return 2;
    }
    if (col.polys.empty()) { std::fprintf(stderr, "no shapes found on the requested layer\n"); return 2; }

    const double px = cfg.pixel_nm / dbu_nm;    // pixel in dbu (may be fractional)
    const double ox = (double)col.xmin, oy = (double)col.ymin;
    Grid P; P.nx = (int64_t)std::ceil((col.xmax - col.xmin) / px); P.ny = (int64_t)std::ceil((col.ymax - col.ymin) / px);
    P.nx = std::max<int64_t>(1, P.nx); P.ny = std::max<int64_t>(1, P.ny);
    const int64_t maxcells = 20000000;
    if (P.nx * P.ny > maxcells) {
        std::fprintf(stderr, "grid %lld x %lld exceeds %lld pixels: raise pixel_nm or split the layout into fields\n",
                     (long long)P.nx, (long long)P.ny, (long long)maxcells);
        return 3;
    }
    P.v.assign((size_t)(P.nx * P.ny), 0.0);
    for (const auto& p : col.polys) rasterize(p, P, ox, oy, px);
    for (auto& v : P.v) v = std::min(1.0, v);
    if (cfg.fracture == "circle") return run_circle_mode(cfg, col, P, ox, oy, px, dbu_nm, dbu_per_um);

    // ---- proximity correction ----------------------------------------------------------------
    const double ss = cfg.sigma_short_nm / cfg.pixel_nm, sl = cfg.sigma_long_um * 1000.0 / cfg.pixel_nm;
    std::vector<double> C(P.v.size(), 1.0), D(P.v.size()), E;
    auto exposure = [&]() {
        for (size_t i = 0; i < D.size(); i++) D[i] = P.v[i] * C[i];
        auto S = blur(D, P.nx, P.ny, ss); auto L = blur_long(D, P.nx, P.ny, sl);
        E.resize(D.size());
        for (size_t i = 0; i < D.size(); i++) E[i] = (S[i] + cfg.eta * L[i]) / (1.0 + cfg.eta);
    };
    const double CMIN = 0.1, CMAX = 10.0;
    double resid = 0;
    std::vector<double> hist;
    exposure();
    for (int it = 0; it <= cfg.iters; it++) {
        resid = 0;
        for (size_t i = 0; i < P.v.size(); i++) if (P.v[i] >= 0.999) resid = std::max(resid, std::fabs(E[i] - 1.0));
        hist.push_back(resid);
        if (it == cfg.iters || resid <= cfg.tol * 0.1) break;
        for (size_t i = 0; i < P.v.size(); i++) if (P.v[i] > 0) {
            double target = P.v[i], e = std::max(1e-6, E[i]);
            // partial pixels: drive E toward its covered fraction (edge placement by gray level)
            C[i] = std::clamp(C[i] * std::clamp(target / e, 0.5, 2.0), CMIN, CMAX);
        }
        exposure();
    }
    uint64_t clamped = 0; double dmax = 0;
    for (size_t i = 0; i < P.v.size(); i++) if (P.v[i] > 0) {
        if (C[i] <= CMIN * 1.0001 || C[i] >= CMAX * 0.9999) clamped++;
        dmax = std::max(dmax, D[i]);
    }

    // ---- quantise, shots, schedule ----------------------------------------------------------------
    const uint32_t levels = (1u << cfg.dac_bits) - 1u;
    const int64_t fpx = std::max<int64_t>(1, (int64_t)std::llround(cfg.field_um * 1000.0 / cfg.pixel_nm));  // field in pixels
    const int64_t nfx = (P.nx + fpx - 1) / fpx, nfy = (P.ny + fpx - 1) / fpx;
    auto xe = [&](int64_t c) { return (int64_t)std::llround(ox + c * px); };   // shared pixel edges: no gaps/overlaps
    auto ye = [&](int64_t r) { return (int64_t)std::llround(oy + r * px); };
    std::vector<Shot> shots;
    double charge_uC = 0, pixel_cm2 = (cfg.pixel_nm * 1e-7) * (cfg.pixel_nm * 1e-7), qmax_pix = 0;
    for (int64_t r = 0; r < P.ny; r++) for (int64_t fx = 0; fx < nfx; fx++) {
        int64_t c = fx * fpx, cend = std::min(P.nx, c + fpx);
        while (c < cend) {
            double d = D[(size_t)r * P.nx + c];
            uint32_t q = dmax > 0 ? (uint32_t)std::lround(d / dmax * levels) : 0;
            if (q == 0) { c++; continue; }
            int64_t c2 = c + 1;
            while (c2 < cend) {
                double d2 = D[(size_t)r * P.nx + c2];
                if ((uint32_t)std::lround(d2 / dmax * levels) != q) break;
                c2++;
            }
            double dose = (double)q / levels * dmax * cfg.base_dose_uC_cm2;   // what the DAC delivers
            Shot s{ xe(c), ye(r), xe(c2) - xe(c), ye(r + 1) - ye(r), dose, q, (int)((r / fpx) * nfx + fx),
                    (int)(r % fpx % cfg.beams), r };
            charge_uC += dose * pixel_cm2 * (double)(c2 - c);
            qmax_pix = std::max(qmax_pix, dose * pixel_cm2);
            if (s.w > 0 && s.h > 0) shots.push_back(s);
            c = c2;
        }
    }
    const bool meander = (cfg.mode == "meander");
    std::stable_sort(shots.begin(), shots.end(), [&](const Shot& a, const Shot& b) {
        if (a.frame != b.frame) return a.frame < b.frame;
        if (a.row != b.row) return a.row < b.row;
        return (meander && (a.row & 1)) ? a.x > b.x : a.x < b.x;
    });

    // timing: per-pixel dwell = Q_pixel / I_beam split over passes; total = charge / total current
    const double i_beam_uA = cfg.current_nA * 1e-3, i_tot_uA = i_beam_uA * cfg.beams;
    const double time_s = charge_uC / i_tot_uA;
    const double dwell_ns_max = qmax_pix / i_beam_uA / cfg.passes * 1e9;
    const bool dwell_ok = dwell_ns_max <= cfg.dwell_ns;

    // ---- outputs --------------------------------------------------------------------------------
    std::string csv = cfg.out + ".shots.csv";
    {
        std::ofstream oc(csv);
        oc << "seq,frame,beam,x_dbu,y_dbu,w_dbu,h_dbu,dose_uC_cm2,dose_q\n";
        for (size_t i = 0; i < shots.size(); i++) { const auto& s = shots[i]; oc << i << "," << s.frame << "," << s.beam << "," << s.x << "," << s.y << "," << s.w << "," << s.h << "," << s.dose << "," << s.q << "\n"; }
    }
    bool oas_ok;
    {
        oasis_writer::Writer w; oasis_writer::Options wo; wo.unit = dbu_per_um;
        oas_ok = w.open(cfg.out, wo);
        if (oas_ok) {
            w.begin_cell("MBW_SHOTS");
            const int sh = cfg.dac_bits > 8 ? cfg.dac_bits - 8 : 0;
            for (const auto& s : shots) w.rectangle((uint64_t)cfg.out_layer, (uint64_t)(s.q >> sh), s.x, s.y, s.w, s.h);
            w.end_cell();
            oas_ok = w.close();
        }
        if (!oas_ok) std::fprintf(stderr, "failed to write %s\n", cfg.out.c_str());
    }
    const bool converged = resid <= cfg.tol;
    const bool pass = converged && clamped == 0 && dwell_ok && oas_ok;

    std::ofstream r(cfg.report);
    r << "multibeam_writer_report\n";
    r << "input=" << cfg.in << "\noutput=" << cfg.out << "\n";
    r << "dbu_nm=" << dbu_nm << "\n";
    r << "layer=" << (cfg.has_layer ? std::to_string(cfg.layer) + "/" + std::to_string(cfg.dtype) : std::string("(single)")) << "\n";
    r << "bbox_dbu=" << col.xmin << "," << col.ymin << "," << col.xmax << "," << col.ymax << "\n";
    r << "input_polygons=" << col.polys.size() << " paths_as_outline=" << col.paths << "\n";
    r << "grid_nx=" << P.nx << " grid_ny=" << P.ny << " pixel_nm=" << cfg.pixel_nm << "\n";
    r << "field_um=" << cfg.field_um << " frames=" << nfx * nfy << " dac_bits=" << cfg.dac_bits << "\n";
    r << "beams=" << cfg.beams << " passes=" << cfg.passes << " mode=" << cfg.mode << "\n";
    r << "psf_sigma_short_nm=" << cfg.sigma_short_nm << " psf_sigma_long_um=" << cfg.sigma_long_um << " eta=" << cfg.eta << "\n";
    r << "pec_iterations=" << hist.size() - 1 << " residual_history=";
    for (size_t i = 0; i < hist.size(); i++) r << (i ? "," : "") << hist[i];
    r << "\npec_residual_max=" << resid << " tol=" << cfg.tol << " clamped_pixels=" << clamped << "\n";
    r << "dose_uC_cm2_base=" << cfg.base_dose_uC_cm2 << " dose_rel_max=" << dmax << "\n";
    r << "shots=" << shots.size() << " total_charge_uC=" << charge_uC << "\n";
    r << "beam_current_total_uA=" << i_tot_uA << " est_time_s=" << time_s << " est_time_days=" << time_s / 86400.0 << "\n";
    r << "dwell_ns_max_per_pass=" << dwell_ns_max << " dwell_ns_limit=" << cfg.dwell_ns << "\n";
    r << "schedule=frame-major," << (meander ? "row-serpentine" : "row-raster") << ",beam=row_mod_beams\n";
    r << "shots_csv=" << csv << "\n";
    r << "pass=" << (pass ? "true" : "false") << "\n";
    r.close();

    std::printf("multibeam_writer: in=%s out=%s shots=%zu frames=%lld pec_resid=%.4g clamped=%llu dwell_max_ns=%.3g time_s=%.3g pass=%s report=%s\n",
                cfg.in.c_str(), cfg.out.c_str(), shots.size(), (long long)(nfx * nfy), resid, (unsigned long long)clamped,
                dwell_ns_max, time_s, pass ? "true" : "false", cfg.report.c_str());
    return pass ? 0 : 1;
}
