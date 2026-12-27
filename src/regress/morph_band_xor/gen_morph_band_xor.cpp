// gen_morph_band_xor.cpp -- Generates an OASIS test layout for the morphological identity:
//   ((GROW X BY a) - (SHRINK X BY a)) XOR RENDER_BAND(dX, a) == 0
// Each testcase writes a pair of layers (Lk_D0 = polygon X, Lk_D1 = independently rendered
// boundary band of halfwidth a):
//   L1 (a = 1.0 um, square pen): rectilinear L-shape + hollow ring + narrow-tooth comb
//   L2 (a = 1.5 um, round pen):  30-degree rotated square
//   L3 (a = 3.0 um, round pen):  5-petal Persian rose r(th) = 50 + 18*cos(5*th) um
//   L4 (a = 6.0 um, round pen):  8-petal deep Persian rose r(th) = 50 + 25*cos(8*th) um
//                                (deep valleys < 2a bridged by GROW; tight necks pinched by SHRINK)
//   L5 (a = 2.5 um, round pen):  6-petal curvilinear Persian rose with concentric inner hole
//                                (rendered round-pen band on BOTH outer and inner boundaries)
#include "../../db/oasis_writer.hpp"
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

using oasis_writer::Pt;
using oasis_writer::Writer;

static constexpr double PI = 3.14159265358979323846;

static void emit_square_pen_band(Writer& w, uint64_t layer, uint64_t dt,
                                 const std::vector<Pt>& loop, int64_t a) {
    const size_t n = loop.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt& p0 = loop[i];
        const Pt& p1 = loop[(i + 1) % n];
        int64_t x1 = std::min(p0.x, p1.x) - a;
        int64_t x2 = std::max(p0.x, p1.x) + a;
        int64_t y1 = std::min(p0.y, p1.y) - a;
        int64_t y2 = std::max(p0.y, p1.y) + a;
        w.rectangle(layer, dt, x1, y1, x2 - x1, y2 - y1);
    }
}

static void emit_round_pen_band(Writer& w, uint64_t layer, uint64_t dt,
                                const std::vector<Pt>& loop, int64_t a, int npen = 64) {
    const size_t n = loop.size();
    std::vector<Pt> disk((size_t)npen);
    std::vector<Pt> dOff((size_t)npen);
    for (int k = 0; k < npen; ++k) {
        double ang = 2.0 * PI * (double)k / (double)npen;
        dOff[(size_t)k] = Pt{ (int64_t)std::llround((double)a * std::cos(ang)),
                              (int64_t)std::llround((double)a * std::sin(ang)) };
    }
    Pt quad[4];
    for (size_t i = 0; i < n; ++i) {
        const Pt& p0 = loop[i];
        const Pt& p1 = loop[(i + 1) % n];
        double dx = (double)(p1.x - p0.x), dy = (double)(p1.y - p0.y);
        double len = std::hypot(dx, dy);
        if (len > 0.0) {
            int64_t ox = (int64_t)std::llround((double)a * (dy / len));
            int64_t oy = (int64_t)std::llround((double)a * (-dx / len));
            quad[0] = Pt{ p0.x - ox, p0.y - oy };
            quad[1] = Pt{ p1.x - ox, p1.y - oy };
            quad[2] = Pt{ p1.x + ox, p1.y + oy };
            quad[3] = Pt{ p0.x + ox, p0.y + oy };
            w.polygon(layer, dt, quad, 4);
        }
        for (int k = 0; k < npen; ++k)
            disk[(size_t)k] = Pt{ p0.x + dOff[(size_t)k].x, p0.y + dOff[(size_t)k].y };
        w.polygon(layer, dt, disk.data(), disk.size());
    }
}

static std::vector<Pt> make_rose(double cx, double cy, double r0, double amp, int petals, int nverts) {
    std::vector<Pt> pts((size_t)nverts);
    for (int k = 0; k < nverts; ++k) {
        double th = 2.0 * PI * (double)k / (double)nverts;
        double r = r0 + amp * std::cos((double)petals * th);
        pts[(size_t)k] = Pt{ (int64_t)std::llround(cx + r * std::cos(th)),
                             (int64_t)std::llround(cy + r * std::sin(th)) };
    }
    return pts;
}

int main(int argc, char** argv) {
    const char* out = (argc > 1) ? argv[1] : "morph_band_xor.oas";
    oasis_writer::Options opt;
    opt.unit = 1000.0; // 1000 dbu = 1 um
    Writer w;
    if (!w.open(out, opt)) {
        std::fprintf(stderr, "ERROR: open %s: %s\n", out, w.error().c_str());
        return 1;
    }
    w.add_top_cell("TOP");
    w.begin_cell("TOP");

    // L1: Rectilinear L-shape + hollow ring (placed far apart so they don't interact at a=1 um)
    //     + narrow-tooth comb (tooth width 1.6 um < 2*1.0 um -> teeth vanish under SHRINK!)
    {
        const int64_t a = 1000;
        std::vector<Pt> lshape = {
            {0, 0}, {12000, 0}, {12000, 5000}, {5000, 5000}, {5000, 12000}, {0, 12000}
        };
        w.polygon(1, 0, lshape.data(), lshape.size());
        emit_square_pen_band(w, 1, 1, lshape, a);

        // Narrow-tooth comb at x in [30000, 44000]
        std::vector<Pt> comb = {
            {30000, 0}, {44000, 0}, {44000, 8000},
            {42000, 8000}, {42000, 15000}, {40400, 15000}, {40400, 8000},
            {38800, 8000}, {38800, 15000}, {37200, 15000}, {37200, 8000},
            {35600, 8000}, {35600, 15000}, {34000, 15000}, {34000, 8000},
            {30000, 8000}
        };
        w.polygon(1, 0, comb.data(), comb.size());
        emit_square_pen_band(w, 1, 1, comb, a);
    }

    // L2: 30-degree rotated square (side 20 um, a = 1.5 um, round pen)
    {
        const int64_t a = 1500;
        const double th = 30.0 * PI / 180.0;
        const double c = std::cos(th), s = std::sin(th);
        const double rx[4] = {-10000, 10000, 10000, -10000};
        const double ry[4] = {-10000, -10000, 10000, 10000};
        std::vector<Pt> sq(4);
        for (int i = 0; i < 4; ++i)
            sq[(size_t)i] = Pt{ (int64_t)std::llround(c * rx[i] - s * ry[i]),
                                (int64_t)std::llround(s * rx[i] + c * ry[i]) };
        w.polygon(2, 0, sq.data(), sq.size());
        emit_round_pen_band(w, 2, 1, sq, a, 64);
    }

    // L3: 5-petal Persian rose r(th) = 50 + 18*cos(5*th) um, a = 3.0 um
    {
        auto rose5 = make_rose(0.0, 0.0, 50000.0, 18000.0, 5, 360);
        w.polygon(3, 0, rose5.data(), rose5.size());
        emit_round_pen_band(w, 3, 1, rose5, 3000, 64);
    }

    // L4: 8-petal deep Persian rose r(th) = 50 + 25*cos(8*th) um, a = 6.0 um
    {
        auto rose8 = make_rose(0.0, 0.0, 50000.0, 25000.0, 8, 480);
        w.polygon(4, 0, rose8.data(), rose8.size());
        emit_round_pen_band(w, 4, 1, rose8, 6000, 64);
    }

    // L5: 6-petal Persian rose (L5_D0) minus inner hole (L5_D2), with round-pen band on BOTH
    //     outer rose and inner circle written to L5_D1 (a = 2.5 um).
    {
        auto rose6 = make_rose(0.0, 0.0, 55000.0, 16000.0, 6, 360);
        auto hole  = make_rose(0.0, 0.0, 20000.0, 0.0, 1, 180);
        w.polygon(5, 0, rose6.data(), rose6.size());
        w.polygon(5, 2, hole.data(), hole.size());
        emit_round_pen_band(w, 5, 1, rose6, 2500, 64);
        emit_round_pen_band(w, 5, 1, hole,  2500, 64);
    }

    w.end_cell();
    if (!w.close()) {
        std::fprintf(stderr, "ERROR: close %s: %s\n", out, w.error().c_str());
        return 1;
    }
    std::printf("Wrote %s\n", out);
    return 0;
}
