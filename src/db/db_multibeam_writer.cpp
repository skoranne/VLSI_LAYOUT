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
#include "layoutdb.h"
#include "oasis_writer.hpp"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <set>
#include <string>
#include <vector>

static void usage() {
    std::fprintf(stderr,
        "db_multibeam_writer in.oas|gds out.oas [layer=L[/D]] [pixel_nm=20] [field_um=200] [dac_bits=16]\n"
        "  [beams=256] [current_nA=1.0] [dwell_ns=100] [dose_uC_cm2=100] [sigma_short_nm=10] [fog_sigma_um=10]\n"
        "  [eta=0.5] [passes=1] [iters=12] [tol=0.02] [mode=meander|raster] [out_layer=9000] [report=file]\n");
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
