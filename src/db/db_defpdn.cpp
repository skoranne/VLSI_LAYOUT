// db_defpdn: put a SKY130HD power grid into a DEF.
//
//   db_defpdn in.def[.gz] out.def[.gz] [options]
//
// The supply wiring of the DEF's power and ground special nets is replaced by the grid that
// OpenROAD's pdngen builds from test/sky130hd/sky130hd.pdn.tcl:
//
//   met1  follow-pin rails, 0.48 um, on every row boundary (ground under an N row)
//   met4  vertical straps,  1.6 um, 27.14 um apart per net, the first 13.57 um into the core
//   met5  horizontal straps, 1.6 um, 27.2 um apart per net, the first 13.6 um into the core
//   via1 + via2 + via3 stacks where a rail crosses a met4 strap of its net (with the met2 / met3
//   minimum-area patches), via4 where a met4 strap crosses a met5 strap of its net
//
// Everything else in the DEF is copied byte for byte; the file is read once, line by line, so a
// design of any size goes through in constant memory (the supply section apart).  The generator is
// checked against pdngen's own output (regressions/defpdn).
//
// Options
//   --power NAME[:PIN,...]   power net  (default: the special net with + USE POWER, else VDD:VPWR)
//   --ground NAME[:PIN,...]  ground net (default: the special net with + USE GROUND, else VSS:VGND)
//   --vpitch UM --voffset UM --hpitch UM --hoffset UM    strap pitch / offset (defaults above)
//   --arrays       write each regular block of vias as one "DO nx BY ny STEP dx dy" (DEF 5.8).  A wire
//                  cannot be repeated, so the met2 / met3 patch of a stack is then drawn inside its via
//                  (fixed vias "<name>_fill" with the same rectangles): same geometry, and a grid of
//                  ten million stacks is a dozen statements instead of fifty million
//   --no-drcfill   leave out the met2 / met3 patches under the via stacks
#include <zlib.h>

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {

typedef int64_t i64;

// ---- the grid of sky130hd.pdn.tcl, in DEF units of 1000 per micron
// A via as pdngen generates it from the technology's VIARULE for a 1.6 x 0.48 (rail) or 1.6 x 1.6 crossing.
struct ViaDef {
    const char* name; const char* rule; const char* bot; const char* cut; const char* top;
    i64 cw, ch, sx, sy, ebx, eby, etx, ety; int rows, cols;
    i64 fill_w, fill_half;             // the patch pdngen draws on the bottom layer with this via (0: none)
};
const ViaDef VIAS[4] = {
    {"via2_3_1600_480_1_5_320_320", "M1M2_PR", "met1", "via", "met2", 150, 150, 170, 170, 85, 165, 55, 85, 1, 5, 0, 0},
    {"via3_4_1600_480_1_4_400_400", "M2M3_PR", "met2", "via2", "met3", 200, 200, 200, 200, 40, 85, 65, 65, 1, 4, 370, 770},
    {"via4_5_1600_480_1_4_400_400", "M3M4_PR", "met3", "via3", "met4", 200, 200, 200, 200, 90, 60, 100, 65, 1, 4, 330, 790},
    {"via5_6_1600_1600_1_1_1600_1600", "M4M5_PR", "met4", "via4", "met5", 800, 800, 800, 800, 400, 190, 310, 400, 1, 1, 0, 0}};
struct Grid {
    i64 site_h = 2720;
    const char* rail_layer = "met1"; i64 rail_w = 480;
    const char* v_layer = "met4";    i64 v_w = 1600, v_pitch = 27140, v_off = 13570;
    const char* h_layer = "met5";    i64 h_w = 1600, h_pitch = 27200, h_off = 13600;
};
std::string num(i64 v) { return std::to_string(v); }
// the VIAS entry: the generated form pdngen writes, or (fill) the same rectangles with the patch as a fixed via
std::string via_name(const ViaDef& d, bool fill) { return std::string(d.name) + (fill && d.fill_w ? "_fill" : ""); }
std::string via_text(const ViaDef& d, bool fill) {
    if (!(fill && d.fill_w)) {
        std::string t = std::string("+ VIARULE ") + d.rule + " + CUTSIZE " + num(d.cw) + " " + num(d.ch) + " + LAYERS " + d.bot + " " + d.cut + " " + d.top +
                        " + CUTSPACING " + num(d.sx) + " " + num(d.sy) + " + ENCLOSURE " + num(d.ebx) + " " + num(d.eby) + " " + num(d.etx) + " " + num(d.ety);
        if (d.rows > 1 || d.cols > 1) t += " + ROWCOL " + num(d.rows) + " " + num(d.cols);
        return t + " ;";
    }
    const i64 W = d.cols * d.cw + (d.cols - 1) * d.sx, Ht = d.rows * d.ch + (d.rows - 1) * d.sy;
    auto rect = [](const char* l, i64 x0, i64 y0, i64 x1, i64 y1) {
        return std::string(" + RECT ") + l + " ( " + num(x0) + " " + num(y0) + " ) ( " + num(x1) + " " + num(y1) + " )";
    };
    std::string t = rect(d.bot, -d.fill_half, -d.fill_w / 2, d.fill_half, d.fill_w - d.fill_w / 2).substr(1);
    t += rect(d.bot, -W / 2 - d.ebx, -Ht / 2 - d.eby, W - W / 2 + d.ebx, Ht - Ht / 2 + d.eby);
    for (int r = 0; r < d.rows; ++r) for (int c = 0; c < d.cols; ++c)
        t += rect(d.cut, -W / 2 + c * (d.cw + d.sx), -Ht / 2 + r * (d.ch + d.sy), -W / 2 + c * (d.cw + d.sx) + d.cw, -Ht / 2 + r * (d.ch + d.sy) + d.ch);
    t += rect(d.top, -W / 2 - d.etx, -Ht / 2 - d.ety, W - W / 2 + d.etx, Ht - Ht / 2 + d.ety);
    return t + " ;";
}

struct In {
    gzFile g = nullptr;
    std::vector<char> buf = std::vector<char>(1 << 20);
    bool open(const std::string& p) { g = gzopen(p.c_str(), "rb"); if (g) gzbuffer(g, 1 << 20); return g != nullptr; }
    // one line with its newline; false at the end of the file
    bool line(std::string& s) {
        s.clear();
        for (;;) {
            if (!gzgets(g, buf.data(), (int)buf.size())) return !s.empty();
            s += buf.data();
            if (!s.empty() && s.back() == '\n') return true;
            if (gzeof(g)) return true;
        }
    }
};
struct Out {
    gzFile g = nullptr; FILE* f = nullptr; bool bad = false;
    bool open(const std::string& p) {
        if (p.size() > 3 && p.compare(p.size() - 3, 3, ".gz") == 0) { g = gzopen(p.c_str(), "wb6"); if (g) gzbuffer(g, 1 << 20); return g != nullptr; }
        f = fopen(p.c_str(), "wb"); return f != nullptr;
    }
    void put(const char* s, size_t n) {
        if (!n) return;
        if (g) { if (gzwrite(g, s, (unsigned)n) != (int)n) bad = true; }
        else if (fwrite(s, 1, n, f) != n) bad = true;
    }
    void put(const std::string& s) { put(s.data(), s.size()); }
    bool close() { if (g) { if (gzclose(g) != Z_OK) bad = true; } else if (f) { if (fclose(f) != 0) bad = true; } return !bad; }
};

std::vector<std::string> split(const std::string& s) {
    std::vector<std::string> t; size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && isspace((unsigned char)s[i])) ++i;
        size_t j = i;
        while (j < s.size() && !isspace((unsigned char)s[j])) ++j;
        if (j > i) t.emplace_back(s, i, j - i);
        i = j;
    }
    return t;
}
// first word of a line ("END X" gives "END X")
std::string keyword(const std::string& s) {
    size_t i = 0;
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t')) ++i;
    if (i >= s.size() || !isupper((unsigned char)s[i])) return std::string();
    size_t j = i;
    while (j < s.size() && !isspace((unsigned char)s[j])) ++j;
    std::string k(s, i, j - i);
    if (k == "END") {
        size_t a = j;
        while (a < s.size() && (s[a] == ' ' || s[a] == '\t')) ++a;
        size_t b = a;
        while (b < s.size() && !isspace((unsigned char)s[b])) ++b;
        if (b > a) k += " " + s.substr(a, b - a);
    }
    return k;
}

struct Iv { i64 a, b; };
void merge(std::vector<Iv>& v) {
    std::sort(v.begin(), v.end(), [](const Iv& p, const Iv& q) { return p.a < q.a; });
    std::vector<Iv> o;
    for (auto& x : v) { if (!o.empty() && x.a <= o.back().b) o.back().b = std::max(o.back().b, x.b); else o.push_back(x); }
    v.swap(o);
}
struct Strap { int net; i64 c, lo, hi; };          // centre across, extent along
struct SNet {                                       // a special net as it stood in the DEF
    std::string name; std::vector<std::string> head; std::vector<std::vector<std::string>> attrs; std::string use; bool wiring = false;
};

struct Pdn {
    Grid G;
    bool arrays = false, drcfill = true;
    bool have_die = false; i64 dx0 = 0, dy0 = 0, dx1 = 0, dy1 = 0;
    size_t rows = 0; i64 cx0 = 0, cy0 = 0, cx1 = 0, cy1 = 0;
    std::map<std::pair<i64, int>, std::vector<Iv>> rails;      // (y, net) -> x intervals; net 0 power, 1 ground
    std::vector<Strap> V, H;
    size_t n_rails[2] = {0, 0}, n_sites[2] = {0, 0}, n_top[2] = {0, 0}, n_lines = 0, partial = 0;

    void row(i64 x, i64 y, const std::string& orient, i64 nx, i64 ny, i64 sx, i64 sy, i64 site_w) {
        for (i64 r = 0; r < std::max<i64>(ny, 1); ++r) {
            const i64 yy = y + r * sy, x1 = x + (std::max<i64>(nx, 1) - 1) * sx + site_w;
            const bool flipped = orient == "FS" || orient == "S";
            const int bottom = flipped ? 0 : 1;                // an N row has ground at the bottom
            rails[{yy, bottom}].push_back({x, x1});
            rails[{yy + G.site_h, 1 - bottom}].push_back({x, x1});
            if (!rows) { cx0 = x; cx1 = x1; cy0 = yy; cy1 = yy + G.site_h; }
            cx0 = std::min(cx0, x); cx1 = std::max(cx1, x1); cy0 = std::min(cy0, yy); cy1 = std::max(cy1, yy + G.site_h);
            ++rows;
        }
    }
    // pdngen's Straps::makeStraps: a group (power, ground) every pitch from origin + offset, the nets half a
    // pitch apart; a strap whose centre is past the core ends the sweep, one that leaves the die is skipped
    void sweep(std::vector<Strap>& out, i64 origin, i64 limit, i64 off, i64 pitch, i64 w, i64 abs0, i64 abs1, i64 lo, i64 hi) {
        for (i64 pos = origin + off; pos <= limit; pos += pitch) {
            i64 g = pos;
            for (int net = 0; net < 2; ++net, g += pitch / 2) {
                const i64 s = g - w / 2, e = s + w;
                if (s >= limit || g > limit) return;
                if (have_die && (s < abs0 || e > abs1)) continue;
                out.push_back({net, g, lo, hi});
            }
        }
    }
    bool build(std::string& err) {
        if (!rows) { err = "the DEF has no ROW statements"; return false; }
        for (auto& kv : rails) merge(kv.second);
        for (auto& kv : rails) if (kv.first.second == 0) {
            auto o = rails.find({kv.first.first, 1});
            if (o == rails.end()) continue;
            for (auto& a : kv.second) for (auto& b : o->second) if (a.a < b.b && b.a < a.b) {
                err = "rows at y=" + std::to_string(kv.first.first) + " put power and ground on the same boundary (rows not flipped alternately)";
                return false;
            }
        }
        sweep(V, cx0, cx1, G.v_off, G.v_pitch, G.v_w, dx0, dx1, cy0 - G.rail_w / 2, cy1 + G.rail_w / 2);
        sweep(H, cy0, cy1, G.h_off, G.h_pitch, G.h_w, dy0, dy1, cx0, cx1);
        // a strap is lengthened to cover the whole width of the straps of its net that it crosses
        std::vector<Strap> V0 = V, H0 = H;
        for (size_t i = 0; i < V.size(); ++i) for (size_t j = 0; j < H.size(); ++j) {
            const Strap& v = V0[i]; const Strap& h = H0[j];
            if (v.net != h.net) continue;
            const i64 vx0 = v.c - G.v_w / 2, vx1 = v.c + G.v_w / 2, hy0 = h.c - G.h_w / 2, hy1 = h.c + G.h_w / 2;
            if (!(vx0 < h.hi && h.lo < vx1 && hy0 < v.hi && v.lo < hy1)) continue;
            V[i].lo = std::min(V[i].lo, hy0); V[i].hi = std::max(V[i].hi, hy1);
            H[j].lo = std::min(H[j].lo, vx0); H[j].hi = std::max(H[j].hi, vx1);
        }
        for (auto& kv : rails) {
            const i64 y = kv.first.first;
            for (auto& iv : kv.second) for (auto& v : V) {
                if (v.net != kv.first.second || !(y - G.rail_w / 2 < v.hi && v.lo < y + G.rail_w / 2)) continue;
                const i64 vx0 = v.c - G.v_w / 2, vx1 = v.c + G.v_w / 2;
                if (vx0 < iv.b && iv.a < vx1) { iv.a = std::min(iv.a, vx0); iv.b = std::max(iv.b, vx1); }
            }
            merge(kv.second);
            n_rails[kv.first.second] += kv.second.size();
        }
        return true;
    }
    // the y of every rail (or met5 strap) of the net that this met4 strap crosses over its whole width
    std::vector<i64> rail_ys(const Strap& v) {
        std::vector<i64> ys;
        const i64 vx0 = v.c - G.v_w / 2, vx1 = v.c + G.v_w / 2;
        for (auto it = rails.lower_bound({v.lo - G.rail_w, -1}); it != rails.end() && it->first.first - G.rail_w / 2 < v.hi; ++it) {
            if (it->first.second != v.net || !(v.lo < it->first.first + G.rail_w / 2)) continue;
            bool full = false, some = false;
            for (auto& iv : it->second) { if (iv.a <= vx0 && vx1 <= iv.b) full = true; else if (vx0 < iv.b && iv.a < vx1) some = true; }
            if (full) ys.push_back(it->first.first); else if (some) ++partial;
        }
        return ys;
    }
    std::vector<i64> strap_ys(const Strap& v) {
        std::vector<i64> ys;
        const i64 vx0 = v.c - G.v_w / 2, vx1 = v.c + G.v_w / 2;
        for (auto& h : H) if (h.net == v.net && h.lo <= vx0 && vx1 <= h.hi && v.lo <= h.c - G.h_w / 2 && h.c + G.h_w / 2 <= v.hi) ys.push_back(h.c);
        std::sort(ys.begin(), ys.end());
        return ys;
    }

    // ---- writing
    std::string ob; Out* out = nullptr; bool first = true;
    void flush(bool force) { if (force || ob.size() > (1u << 20)) { out->put(ob); ob.clear(); } }
    void wire_open() { ob += first ? "\n      + ROUTED " : "\n      NEW "; first = false; ++n_lines; }
    void seg(const char* layer, i64 w, const char* shape, i64 x0, i64 y0, i64 x1, i64 y1) {
        char b[256]; wire_open();
        snprintf(b, sizeof b, "%s %" PRId64 " + SHAPE %s ( %" PRId64 " %" PRId64 " ) ( %" PRId64 " %" PRId64 " )", layer, w, shape, x0, y0, x1, y1);
        ob += b; flush(false);
    }
    void via(const char* layer, const char* name, i64 x, i64 y, i64 nx = 1, i64 ny = 1, i64 sx = 0, i64 sy = 0) {
        char b[320]; wire_open();
        if (nx == 1 && ny == 1) snprintf(b, sizeof b, "%s 0 + SHAPE STRIPE ( %" PRId64 " %" PRId64 " ) %s", layer, x, y, name);
        else snprintf(b, sizeof b, "%s 0 + SHAPE STRIPE ( %" PRId64 " %" PRId64 " ) %s DO %" PRId64 " BY %" PRId64 " STEP %" PRId64 " %" PRId64, layer, x, y, name, nx, ny, sx, sy);
        ob += b; flush(false);
    }
    // vias of one kind at (xs[i], ys[i][*]): one by one, or as arrays over runs of equal columns
    void vias(const char* layer, const char* name, const std::vector<i64>& xs, const std::vector<std::vector<i64>>& ys) {
        if (!arrays) { for (size_t i = 0; i < xs.size(); ++i) for (i64 y : ys[i]) via(layer, name, xs[i], y); return; }
        for (size_t i = 0; i < xs.size();) {
            size_t j = i + 1;
            const i64 dx = j < xs.size() ? xs[j] - xs[i] : 0;
            while (j < xs.size() && ys[j] == ys[i] && xs[j] - xs[j - 1] == dx) ++j;
            const std::vector<i64>& y = ys[i];
            for (size_t a = 0; a < y.size();) {
                size_t b = a + 1;
                const i64 dy = b < y.size() ? y[b] - y[a] : 0;
                while (b < y.size() && y[b] - y[b - 1] == dy) ++b;
                via(layer, name, xs[i], y[a], (i64)(j - i), (i64)(b - a), j - i > 1 ? dx : 0, b - a > 1 ? dy : 0);
                a = b;
            }
            i = j;
        }
    }
    void write_net(Out& o, int net, const SNet& sn) {
        out = &o; first = true;
        ob += "    - " + sn.name;
        for (auto& t : sn.head) ob += " " + t;
        ob += std::string(" + USE ") + (net == 0 ? "POWER" : "GROUND");
        for (auto& a : sn.attrs) { ob += "\n      +"; for (auto& t : a) ob += " " + t; }
        for (auto& v : V) if (v.net == net) seg(G.v_layer, G.v_w, "STRIPE", v.c, v.lo, v.c, v.hi);
        for (auto& h : H) if (h.net == net) seg(G.h_layer, G.h_w, "STRIPE", h.lo, h.c, h.hi, h.c);
        for (auto& kv : rails) if (kv.first.second == net) for (auto& iv : kv.second) seg(G.rail_layer, G.rail_w, "FOLLOWPIN", iv.a, kv.first.first, iv.b, kv.first.first);
        std::vector<i64> xs; std::vector<std::vector<i64>> ry, sy;
        for (auto& v : V) if (v.net == net) { xs.push_back(v.c); ry.push_back(rail_ys(v)); sy.push_back(strap_ys(v)); }
        for (auto& y : ry) n_sites[net] += y.size();
        for (auto& y : sy) n_top[net] += y.size();
        vias(G.v_layer, VIAS[3].name, xs, sy);
        for (int k = 2; k >= 0; --k) {
            const ViaDef& d = VIAS[k];
            if (drcfill && d.fill_w && !arrays)
                for (size_t i = 0; i < xs.size(); ++i) for (i64 y : ry[i]) seg(d.bot, d.fill_w, "DRCFILL", xs[i] - d.fill_half, y, xs[i] + d.fill_half, y);
            vias(d.bot, via_name(d, drcfill && arrays).c_str(), xs, ry);
        }
        ob += " ;\n"; flush(true);
    }
};

bool parse_um(const char* s, i64& v) {
    char* e = nullptr; const double d = strtod(s, &e);
    if (!e || *e || d <= 0) return false;
    v = (i64)llround(d * 1000.0);
    return std::fabs(d * 1000.0 - (double)v) < 1e-6;
}
void net_arg(const std::string& a, SNet& n) {
    const size_t c = a.find(':');
    n.name = a.substr(0, c); n.head.clear();
    if (c == std::string::npos) return;
    std::string p;
    for (size_t i = c + 1; i <= a.size(); ++i) {
        if (i == a.size() || a[i] == ',') { if (!p.empty()) { n.head.insert(n.head.end(), {"(", "*", p, ")"}); p.clear(); } }
        else p += a[i];
    }
}
int usage() {
    fprintf(stderr, "usage: db_defpdn in.def[.gz] out.def[.gz] [--power NAME[:PIN,...]] [--ground NAME[:PIN,...]]\n"
                    "                 [--vpitch um] [--voffset um] [--hpitch um] [--hoffset um] [--arrays] [--no-drcfill]\n");
    return 1;
}

}   // namespace

int main(int argc, char** argv) {
    std::vector<std::string> pos; Pdn P;
    SNet arg[2]; bool have_arg[2] = {false, false};
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto um = [&](i64& v) { if (i + 1 >= argc || !parse_um(argv[++i], v)) { fprintf(stderr, "ERROR %s needs a positive length in um on the 1 nm grid\n", a.c_str()); exit(1); } };
        if (a == "--arrays") P.arrays = true;
        else if (a == "--no-drcfill") P.drcfill = false;
        else if (a == "--vpitch") um(P.G.v_pitch);
        else if (a == "--voffset") um(P.G.v_off);
        else if (a == "--hpitch") um(P.G.h_pitch);
        else if (a == "--hoffset") um(P.G.h_off);
        else if ((a == "--power" || a == "--ground") && i + 1 < argc) { const int k = a == "--power" ? 0 : 1; net_arg(argv[++i], arg[k]); have_arg[k] = true; }
        else if (a.size() > 1 && a[0] == '-') return usage();
        else pos.push_back(a);
    }
    if (pos.size() != 2) return usage();
    if (P.G.v_pitch % 2 || P.G.h_pitch % 2 || P.G.v_pitch / 2 < P.G.v_w || P.G.h_pitch / 2 < P.G.h_w) { fprintf(stderr, "ERROR strap pitch must be even in nm and at least twice the strap width\n"); return 1; }
    In in; Out out;
    if (!in.open(pos[0])) { fprintf(stderr, "ERROR cannot read %s\n", pos[0].c_str()); return 2; }
    if (!out.open(pos[1])) { fprintf(stderr, "ERROR cannot write %s\n", pos[1].c_str()); return 2; }

    static const std::set<std::string> after_vias = {"STYLES", "NONDEFAULTRULES", "REGIONS", "COMPONENTMASKSHIFT", "COMPONENTS", "PINS", "PINPROPERTIES",
                                                     "BLOCKAGES", "SLOTS", "FILLS", "SPECIALNETS", "NETS", "SCANCHAINS", "GROUPS", "END DESIGN"};
    static const std::set<std::string> after_special = {"NETS", "SCANCHAINS", "GROUPS", "END DESIGN"};
    static const std::set<std::string> bulk = {"COMPONENTS", "PINS", "PINPROPERTIES", "BLOCKAGES", "SLOTS", "FILLS", "NETS", "SCANCHAINS", "GROUPS",
                                               "REGIONS", "NONDEFAULTRULES", "STYLES"};
    bool vias_done = false, special_done = false, built = false;
    size_t old_wires = 0, vias_added = 0;
    std::string L, err;

    auto fail = [&](const std::string& m) { fprintf(stderr, "ERROR %s\n", m.c_str()); out.close(); remove(pos[1].c_str()); return 2; };
    auto write_vias = [&](const std::vector<std::string>& have_lines, size_t declared) {
        std::set<std::string> names;
        for (auto& l : have_lines) { auto t = split(l); if (t.size() > 1 && t[0] == "-") names.insert(t[1]); }
        std::string add;
        for (auto& d : VIAS) {
            const bool fill = P.drcfill && P.arrays;
            if (!names.count(via_name(d, fill))) { add += "    - " + via_name(d, fill) + " " + via_text(d, fill) + "\n"; ++vias_added; }
        }
        out.put("VIAS " + std::to_string(declared + vias_added) + " ;\n");
        for (auto& l : have_lines) out.put(l);
        out.put(add);
        out.put("END VIAS\n");
        vias_done = true;
    };
    auto write_special = [&](std::vector<SNet>& nets) -> bool {
        if (!built) { if (!P.build(err)) return false; built = true; }
        int idx[2] = {-1, -1};
        for (int k = 0; k < 2; ++k) {
            for (size_t i = 0; i < nets.size(); ++i) {
                const bool match = have_arg[k] ? nets[i].name == arg[k].name : nets[i].use == (k == 0 ? "POWER" : "GROUND");
                if (!match) continue;
                if (idx[k] >= 0) { err = std::string("more than one ") + (k == 0 ? "power" : "ground") + " special net (" + nets[idx[k]].name + ", " + nets[i].name + "): name one with --" + (k == 0 ? "power" : "ground"); return false; }
                idx[k] = (int)i;
            }
            if (idx[k] < 0) {
                SNet n = arg[k];
                if (!have_arg[k]) { n.name = k == 0 ? "VDD" : "VSS"; n.head = {"(", "*", k == 0 ? "VPWR" : "VGND", ")"}; }
                nets.push_back(n); idx[k] = (int)nets.size() - 1;
            } else if (have_arg[k] && !arg[k].head.empty()) nets[idx[k]].head = arg[k].head;
        }
        if (idx[0] == idx[1]) { err = "power and ground are the same net"; return false; }
        out.put("SPECIALNETS " + std::to_string(nets.size()) + " ;\n");
        for (size_t i = 0; i < nets.size(); ++i) {
            if ((int)i == idx[0]) P.write_net(out, 0, nets[i]);
            else if ((int)i == idx[1]) P.write_net(out, 1, nets[i]);
            else {   // not a supply of this grid: kept as it was
                std::string s = "    - " + nets[i].name;
                for (auto& t : nets[i].head) s += " " + t;
                for (auto& a : nets[i].attrs) { s += "\n      +"; for (auto& t : a) s += (t == "NEW" ? "\n      " : " ") + t; }
                out.put(s + " ;\n");
            }
        }
        out.put("END SPECIALNETS\n");
        special_done = true;
        return true;
    };

    while (in.line(L)) {
        const std::string k = keyword(L);
        if (k.empty()) { out.put(L); continue; }
        if (k == "UNITS") {
            auto t = split(L);
            if (t.size() < 4 || t[3] != "1000") return fail("the SKY130HD grid is defined for UNITS DISTANCE MICRONS 1000");
        } else if (k == "DIEAREA") {
            auto t = split(L); std::vector<i64> v;
            for (auto& s : t) { char* e = nullptr; const i64 x = strtoll(s.c_str(), &e, 10); if (e && !*e && !s.empty()) v.push_back(x); }
            for (size_t i = 0; i + 1 < v.size(); i += 2) {
                if (!P.have_die) { P.dx0 = P.dx1 = v[i]; P.dy0 = P.dy1 = v[i + 1]; P.have_die = true; }
                P.dx0 = std::min(P.dx0, v[i]); P.dx1 = std::max(P.dx1, v[i]); P.dy0 = std::min(P.dy0, v[i + 1]); P.dy1 = std::max(P.dy1, v[i + 1]);
            }
        } else if (k == "ROW") {
            auto t = split(L);          // ROW name site x y orient [DO nx BY ny STEP sx sy] ;
            if (t.size() < 6) return fail("cannot read " + L);
            i64 nx = 1, ny = 1, sx = 0, sy = 0;
            for (size_t i = 6; i + 3 < t.size(); ++i) {
                if (t[i] == "DO") { nx = atoll(t[i + 1].c_str()); ny = atoll(t[i + 3].c_str()); }
                if (t[i] == "STEP") { sx = atoll(t[i + 1].c_str()); sy = atoll(t[i + 2].c_str()); }
            }
            if (t.back() != ";") return fail("ROW statement over several lines: " + L);
            if (t[2] != "unithd") return fail("row site " + t[2] + ": the SKY130HD grid needs rows of unithd");
            P.row(atoll(t[3].c_str()), atoll(t[4].c_str()), t[5], nx, ny, sx, sy, 460);
        }
        if (!vias_done && k == "VIAS") {
            auto t = split(L); std::vector<std::string> have;
            while (in.line(L) && keyword(L) != "END VIAS") have.push_back(L);
            write_vias(have, t.size() > 1 ? (size_t)atoll(t[1].c_str()) : 0);
            continue;
        }
        if (!vias_done && after_vias.count(k)) write_vias({}, 0);
        if (!special_done && k == "SPECIALNETS") {
            std::string body;
            while (in.line(L) && keyword(L) != "END SPECIALNETS") body += L;
            std::vector<SNet> nets;
            const auto t = split(body);
            for (size_t i = 0; i < t.size();) {
                if (t[i] != "-" || i + 1 >= t.size()) return fail("cannot read the SPECIALNETS section near '" + t[i] + "'");
                SNet n; n.name = t[i + 1]; i += 2;
                while (i < t.size() && t[i] != "+" && t[i] != ";") n.head.push_back(t[i++]);
                while (i < t.size() && t[i] == "+") {
                    std::vector<std::string> a; ++i;
                    while (i < t.size() && t[i] != ";" && !(t[i] == "+" && !(i + 1 < t.size() && (t[i + 1] == "SHAPE" || t[i + 1] == "STYLE" || t[i + 1] == "MASK")))) a.push_back(t[i++]);
                    if (a.empty()) continue;
                    if (a[0] == "USE" && a.size() > 1) { n.use = a[1]; continue; }
                    n.attrs.push_back(a);
                }
                if (i >= t.size() || t[i] != ";") return fail("special net " + n.name + " has no end");
                ++i;
                nets.push_back(std::move(n));
            }
            static const std::set<std::string> wiring = {"ROUTED", "FIXED", "COVER", "SHIELD", "POLYGON", "RECT", "VIA"};
            for (auto& n : nets) {
                const bool supply = n.use == "POWER" || n.use == "GROUND" || (have_arg[0] && n.name == arg[0].name) || (have_arg[1] && n.name == arg[1].name);
                if (!supply) { if (!n.use.empty()) n.attrs.insert(n.attrs.begin(), {"USE", n.use}); continue; }
                std::vector<std::vector<std::string>> keep;
                for (auto& a : n.attrs) {
                    if (!wiring.count(a[0])) { keep.push_back(a); continue; }
                    ++old_wires;
                    for (auto& s : a) if (s == "NEW") ++old_wires;
                }
                n.attrs.swap(keep);
            }
            if (!write_special(nets)) return fail(err);
            continue;
        }
        if (!special_done && after_special.count(k)) { std::vector<SNet> none; if (!write_special(none)) return fail(err); }
        out.put(L);
        if (bulk.count(k)) {            // the long sections go straight through
            const std::string end = "END " + k;
            while (in.line(L)) {
                out.put(L);
                const size_t c = L.find_first_not_of(" \t");
                if (c != std::string::npos && L[c] == 'E' && keyword(L) == end) break;
            }
        }
    }
    gzclose(in.g);
    if (!special_done) return fail("no place for the SPECIALNETS section (the DEF has no NETS and no END DESIGN)");
    if (!out.close()) { fprintf(stderr, "ERROR writing %s\n", pos[1].c_str()); return 2; }

    printf("db_defpdn: %zu rows, core ( %" PRId64 " %" PRId64 " ) ( %" PRId64 " %" PRId64 " )\n", P.rows, P.cx0, P.cy0, P.cx1, P.cy1);
    printf("  removed %zu supply wires, added %zu via definitions\n", old_wires, vias_added);
    size_t nv[2] = {0, 0}, nh[2] = {0, 0};
    for (auto& v : P.V) ++nv[v.net];
    for (auto& h : P.H) ++nh[h.net];
    for (int k = 0; k < 2; ++k)
        printf("  %-6s %zu %s rails, %zu %s straps, %zu %s straps, %zu rail-to-%s via stacks, %zu %s-to-%s vias\n", k == 0 ? "power" : "ground",
               P.n_rails[k], P.G.rail_layer, nv[k], P.G.v_layer, nh[k], P.G.h_layer, P.n_sites[k], P.G.v_layer, P.n_top[k], P.G.v_layer, P.G.h_layer);
    printf("  %zu wiring statements%s\n", P.n_lines, P.arrays ? " (via arrays)" : "");
    if (P.partial) printf("WARNING %zu crossings where a rail ends under a strap were left without a via stack\n", P.partial);
    return 0;
}
