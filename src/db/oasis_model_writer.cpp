// C API over the streaming OASIS writer: write the in-memory model (ldb_write_oasis,
// ldb_write_oasis_opts) and the synthetic gear test layout.
#include "oasis_writer.hpp"
#include "thread_count.hpp"
#include "ldb_guard.hpp"
#include "layoutdb_internal.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);   // layoutdb.cpp

// ===========================================================================
// C API
// ===========================================================================
using namespace oasis_writer;

// Synthetic gear with circular cut-outs (sampled curves written as POLYGON
// records) carrying cell properties: the 3DIC test layout.
extern "C" int ldb_write_oasis_gear_multigon(const char* out_path, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    if (errbuf && errbuf_sz) errbuf[0] = '\0';
    Writer w;
    Options o; o.unit = 1000;
    if (!w.open(out_path, o)) { if (errbuf) snprintf(errbuf, errbuf_sz, "%s", w.error().c_str()); return -1; }
    w.add_top_cell("GEAR3DIC");
    w.begin_cell("GEAR3DIC");
    w.property("GEAR_TYPE", { PropValue::str("3DIC_cutout") });
    w.property("MATERIAL", { PropValue::str("3DIC_CUTOUT") });
    auto ring = [](double cx, double cy, double radius, int n) {
        std::vector<Pt> pts;
        for (int i = 0; i < n; ++i) {
            const double a = 2 * M_PI * i / n;
            pts.push_back({ (int64_t)llround(cx + radius * cos(a)), (int64_t)llround(cy + radius * sin(a)) });
        }
        return pts;
    };
    const int teeth = 8; const double R = 2000, r = 1500, tooth = 400;
    std::vector<Pt> gear;
    for (int i = 0; i < teeth * 4; ++i) {
        const double a = (2 * M_PI * i) / (teeth * 4), rad = (i % 4 < 2) ? (R + tooth) : r;
        gear.push_back({ (int64_t)llround(rad * cos(a)), (int64_t)llround(rad * sin(a)) });
    }
    w.polygon(10, 0, gear.data(), gear.size());
    auto c0 = ring(0, 0, 600, 64);
    w.polygon(11, 0, c0.data(), c0.size());
    for (int k = 0; k < 4; ++k) {
        const double a0 = 2 * M_PI * k / 4;
        auto ck = ring(1100 * cos(a0), 1100 * sin(a0), 180, 32);
        w.polygon(11, 0, ck.data(), ck.size());
    }
    w.end_cell();
    if (!w.close()) { if (errbuf) snprintf(errbuf, errbuf_sz, "%s", w.error().c_str()); return -1; }
    return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

extern "C" void ldb_oasis_write_opts_default(ldb_oasis_write_opts_t* o) { LDB_API_TRY
    if (!o) return;
    o->strict = 1; o->cblock_kb = 4096; o->repetitions = 1; o->validation = 1;
    o->reencode = 0; o->independent_cblocks = 0; o->deflate_level = 6;
 LDB_API_CATCH_VOID }

// Write the in-memory model. A file read from OASIS is written back byte for byte unless
// reencode is set; otherwise the model is encoded with the streaming writer: placements
// (arrays as repetitions), exact polygons/paths when the source kept them (GDSII), else the
// boxes, grouped per layer with rectangle arrays found by RectArrays; cell and file
// properties (standard S_* ones are regenerated, not copied).
extern "C" int ldb_write_oasis_opts(const ldb_file_t* fh, const char* out_path, const ldb_oasis_write_opts_t* po,
                                    char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    auto* f = (const LdbFile*)fh; if (errbuf && errbuf_sz) errbuf[0] = '\0';
    if (!f) { if (errbuf) snprintf(errbuf, errbuf_sz, "null"); return -1; }
    ldb_oasis_write_opts_t def; ldb_oasis_write_opts_default(&def);
    const ldb_oasis_write_opts_t& o = po ? *po : def;
    const uint8_t* raw = !f->oasis_raw.empty() ? f->oasis_raw.data()
                       : (f->oasis_raw_from_map && f->map) ? (const uint8_t*)f->map : nullptr;
    const size_t raw_n = !f->oasis_raw.empty() ? f->oasis_raw.size() : f->size;
    if (f->format == 2 && raw && !o.reencode) {
        FILE* fp = fopen(out_path, "wb");
        if (!fp) { if (errbuf) snprintf(errbuf, errbuf_sz, "open for write failed"); return -1; }
        const bool ok = fwrite(raw, 1, raw_n, fp) == raw_n;
        fclose(fp);
        if (!ok) { if (errbuf) snprintf(errbuf, errbuf_sz, "write failed"); return -1; }
        return 0;
    }
    Options wo;
    wo.unit = f->dbu_per_micron > 0 ? f->dbu_per_micron : 1000.0;
    wo.strict = o.strict != 0;
    wo.cblock_bytes = o.cblock_kb > 0 ? (size_t)o.cblock_kb * 1024 : 0;
    wo.validation = o.validation;
    wo.independent_cblocks = o.independent_cblocks != 0;
    wo.deflate_level = o.deflate_level > 0 ? o.deflate_level : 6;
    wo.threads = default_threads();
    for (auto& c : f->cells) wo.curves = wo.curves || !c.curves.empty();
    Writer w;
    auto fail = [&]() { if (errbuf) snprintf(errbuf, errbuf_sz, "%s", w.error().c_str()); return -1; };
    if (!w.open(out_path, wo)) return fail();
    auto user_prop = [](const LdbProperty& p) { return !p.name.empty() && p.name.compare(0, 2, "S_") != 0 && oasis_codec::is_nstring(p.name); };
    std::string jscratch;
    for (auto& p : f->file_properties) if (user_prop(p)) w.file_property(p.name, { PropValue::str(p.joined_value(jscratch)) });
    for (auto& c : f->cells) {
        w.begin_cell(c.name);
        for (auto& p : c.properties) if (p.target_kind == 1 && user_prop(p)) w.property(p.name, { PropValue::str(p.joined_value(jscratch)) });
        for (auto& inst : c.instances) {
            Transform t; t.x = inst.tr.ox; t.y = inst.tr.oy; t.mag = inst.tr.mag; t.angle = inst.tr.angle_deg; t.mirror = inst.tr.mirror_x != 0;
            if (inst.tr.cols * inst.tr.rows > 1) {
                Repetition r = Repetition::lattice(inst.tr.cols, inst.tr.dx, inst.tr.dy, inst.tr.rows, inst.tr.row_dx, inst.tr.row_dy);
                w.placement(inst.ref_name, t, &r);
            } else w.placement(inst.ref_name, t);
        }
        for (auto& e : c.curves) {
            Repetition r = Repetition::lattice(e.rep.cols, e.rep.dx, e.rep.dy, e.rep.rows, e.rep.rdx, e.rep.rdy);
            r.regular = e.rep.regular; r.offs = e.rep.offs;
            w.multigon((uint64_t)e.layer, (uint64_t)e.datatype, e.x, e.y, e.shape, r.count() > 1 ? &r : nullptr);
        }
        if (!c.polys.empty()) {                                  // exact source shapes
            std::vector<Pt> pts;
            for (auto& p : c.polys) {
                pts.clear();
                for (auto& q : p.pts) pts.push_back({ q.x, q.y });
                if (p.kind == 1) w.path((uint64_t)p.layer, (uint64_t)p.datatype, pts.data(), pts.size(), p.width / 2, p.ext_begin, p.ext_end);
                else w.polygon((uint64_t)p.layer, (uint64_t)p.datatype, pts.data(), pts.size());
            }
        }
        if (c.polys.empty() || c.polys_extra) {                  // rectangles (all boxes, or kind 2)
            std::vector<LdbBoxElem> decoded;
            const std::vector<LdbBoxElem>* boxes = &c.boxes;
            if (boxes->empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)) {
                decoded = ldb_load_boxes_on_demand(const_cast<LdbCell&>(c)); boxes = &decoded;
            }
            if (c.polys_extra) {
                std::vector<LdbBoxElem> r;
                for (auto& b : *boxes) if (b.kind == 2) r.push_back(b);
                decoded.swap(r); boxes = &decoded;
            }
            std::vector<uint32_t> idx(boxes->size());
            for (uint32_t i = 0; i < idx.size(); ++i) idx[i] = i;
            const auto& B = *boxes;
            std::sort(idx.begin(), idx.end(), [&](uint32_t a, uint32_t b) {
                const LdbBoxElem& p = B[a]; const LdbBoxElem& q = B[b];
                if (p.layer != q.layer) return p.layer < q.layer;
                if (p.datatype != q.datatype) return p.datatype < q.datatype;
                const int64_t pw = p.x2 - p.x1, qw = q.x2 - q.x1, ph = p.y2 - p.y1, qh = q.y2 - q.y1;
                if (pw != qw) return pw < qw;
                if (ph != qh) return ph < qh;
                if (p.y1 != q.y1) return p.y1 < q.y1;
                return p.x1 < q.x1;
            });
            for (size_t i = 0; i < idx.size();) {
                const int L = B[idx[i]].layer, D = B[idx[i]].datatype;
                size_t j = i;
                if (o.repetitions) {
                    RectArrays ra(w, (uint64_t)L, (uint64_t)D);
                    for (; j < idx.size() && B[idx[j]].layer == L && B[idx[j]].datatype == D; ++j) {
                        const LdbBoxElem& b = B[idx[j]];
                        ra.add(b.x1, b.y1, b.x2 - b.x1, b.y2 - b.y1);
                    }
                    ra.finish();
                } else {
                    for (; j < idx.size() && B[idx[j]].layer == L && B[idx[j]].datatype == D; ++j) {
                        const LdbBoxElem& b = B[idx[j]];
                        w.rectangle((uint64_t)L, (uint64_t)D, b.x1, b.y1, b.x2 - b.x1, b.y2 - b.y1);
                    }
                }
                i = j;
            }
        }
        for (auto& t : c.texts) w.text((uint64_t)t.layer, (uint64_t)t.texttype, t.x, t.y, t.str);
        w.end_cell();
        if (!w.ok()) return fail();
    }
    if (!w.close()) return fail();
    return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

extern "C" int ldb_write_oasis(const ldb_file_t* fh, const char* out_path, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    return ldb_write_oasis_opts(fh, out_path, nullptr, errbuf, errbuf_sz);
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// ---------------------------------------------------------------------------
// Change of database unit
// ---------------------------------------------------------------------------
namespace {
struct OffGrid { std::string what; int64_t v; bool half; };

// v database units of 1/from um in units of 1/to um: v * num / den, exact or OffGrid.
struct Rescale {
    int64_t num = 1, den = 1;
    int64_t operator()(int64_t v, const char* what) const {
        if (v % den) throw OffGrid{ what, v, false };
        v /= den;
        if (v > (INT64_MAX >> 2) / num || v < -((INT64_MAX >> 2) / num)) throw std::overflow_error("coordinate overflow");
        return v * num;
    }
    int64_t width(int64_t w) const {                             // the edges lie w / 2 off the centre line
        const __int128 p = (__int128)w * num;
        if (p % ((__int128)2 * den)) throw OffGrid{ "half path width of", w, true };
        return (int64_t)(p / den);
    }
};
}  // namespace

// `in_path` (GDSII or OASIS) written to `out_path` as OASIS with to_dbu database units per micron: the same
// geometry and hierarchy in microns, other coordinates.  Exact: when a coordinate has no place on the new
// grid nothing is written, 2 is returned and *fit is a unit on which all of them have one.  Left out:
// properties, layer names, cells outside the declared top cells.  0 done, -1 error (errbuf).
extern "C" int ldb_rescale_to_oasis(const char* in_path, const char* out_path, int64_t to_dbu, int64_t* fit,
                                    char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    auto fail = [&](const std::string& m) { if (errbuf && errbuf_sz) snprintf(errbuf, errbuf_sz, "%s", m.c_str()); return -1; };
    if (errbuf && errbuf_sz) errbuf[0] = '\0';
    if (fit) *fit = 0;
    ldb_open_opts_t oo{ LDB_OPEN_SHAPES | LDB_OPEN_CURVES, 0 };
    std::unique_ptr<ldb_file_t, void (*)(ldb_file_t*)> h(ldb_open_opts(in_path, &oo, errbuf, errbuf_sz), ldb_close);
    if (!h) return -1;
    LdbFile& f = *(LdbFile*)h.get();
    const double from_r = f.dbu_per_micron, from_n = std::round(from_r);
    if (to_dbu < 1 || from_n < 1 || from_n > 1e9 || std::fabs(from_r - from_n) > 1e-6 * from_r)
        return fail("the unit of the file is not a whole number per micron");
    const int64_t from = (int64_t)from_n;
    int64_t a = to_dbu, b = from;
    while (b) { const int64_t t = a % b; a = b; b = t; }
    const Rescale S{ to_dbu / a, from / a };

    if (!f.declared_tops.empty()) {                              // the writer declares every root: keep the design's cells only
        std::set<std::string> keep;
        std::vector<std::string> todo(f.declared_tops.begin(), f.declared_tops.end());
        while (!todo.empty()) {
            const std::string n = todo.back(); todo.pop_back();
            auto it = f.cell_index.find(n);
            if (it == f.cell_index.end() || !keep.insert(n).second) continue;
            for (auto& i : f.cells[it->second].instances) todo.push_back(i.ref_name.str());
        }
        if (!keep.empty()) {
            f.cells.erase(std::remove_if(f.cells.begin(), f.cells.end(), [&](const LdbCell& c) { return !keep.count(c.name); }), f.cells.end());
            f.cell_index.clear();
            for (size_t i = 0; i < f.cells.size(); ++i) f.cell_index[f.cells[i].name] = i;
        }
    }
    try {
        for (auto& c : f.cells) {
            if (c.boxes.empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)) {
                c.boxes = ldb_load_boxes_on_demand(c);
                c.boxes_compact.clear(); c.boxes_on_disk = false;
            }
            const bool all = c.polys.empty();                    // else only rectangles are written from the boxes
            for (auto& e : c.boxes) {
                if (!all && !(c.polys_extra && e.kind == 2)) continue;
                e.x1 = S(e.x1, "x"); e.y1 = S(e.y1, "y"); e.x2 = S(e.x2, "x"); e.y2 = S(e.y2, "y");
            }
            for (auto& p : c.polys) {
                for (auto& q : p.pts) { q.x = S(q.x, "x"); q.y = S(q.y, "y"); }
                if (p.kind == 1) {
                    p.width = S.width(p.width);
                    p.ext_begin = S(p.ext_begin, "path end"); p.ext_end = S(p.ext_end, "path end");
                }
            }
            auto rep = [&](oasis_codec::Repetition& r) {
                r.dx = S(r.dx, "step"); r.dy = S(r.dy, "step"); r.rdx = S(r.rdx, "step"); r.rdy = S(r.rdy, "step");
                for (auto& o : r.offs) { o.x = S(o.x, "step"); o.y = S(o.y, "step"); }
            };
            for (auto& e : c.curves) {
                e.x = S(e.x, "x"); e.y = S(e.y, "y"); rep(e.rep);
                for (auto& p : e.shape.perimeters) {
                    p.dx = S(p.dx, "x"); p.dy = S(p.dy, "y"); rep(p.rep);
                    for (auto& s : p.sections) for (auto& q : s.pts) { q.x = S(q.x, "x"); q.y = S(q.y, "y"); }
                }
            }
            for (auto& i : c.instances) {
                auto& t = i.tr;
                t.ox = S(t.ox, "placement x"); t.oy = S(t.oy, "placement y");
                if (t.cols > 1) { t.dx = S(t.dx, "step"); t.dy = S(t.dy, "step"); }
                if (t.rows > 1) { t.row_dx = S(t.row_dx, "step"); t.row_dy = S(t.row_dy, "step"); }
            }
            for (auto& t : c.texts) {                            // labels: the nearest grid point will do
                t.x = (int64_t)std::llround((long double)t.x * S.num / S.den); t.y = (int64_t)std::llround((long double)t.y * S.num / S.den);
            }
        }
    } catch (const OffGrid& g) {
        if (fit) *fit = from * S.num * (g.half ? 2 : 1);         // lcm of the two units
        fail(g.what + " " + std::to_string(g.v) + " is not on the grid of the run");
        return 2;
    }
    f.dbu_per_micron = (double)to_dbu;
    f.file_properties.clear(); for (auto& c : f.cells) c.properties.clear();
    ldb_oasis_write_opts_t o; ldb_oasis_write_opts_default(&o); o.reencode = 1; o.deflate_level = 1;
    return ldb_write_oasis_opts(h.get(), out_path, &o, errbuf, errbuf_sz);
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }
