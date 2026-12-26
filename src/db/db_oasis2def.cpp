// File   : db_oasis2def.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: OASIS data lake (written by db_def2oasis, schema in def_oasis_schema.hpp) -> DEF and
//          LEF. Geometry is authoritative: component locations come from the placements, wire
//          points, extensions, via positions and orientations from the PATH and PLACEMENT records,
//          pin shapes from the pin layers; the rest of the DEF/LEF text comes from the properties.
//
//   db_oasis2def in.oas out.def [--lef-dir DIR] [--top CELL]
#include "def_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "lefdef_model.hpp"
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <unordered_map>

using namespace ldm;

namespace {

int64_t I(const std::string& s) { return (int64_t)strtoll(s.c_str(), nullptr, 10); }
uint64_t U(const std::string& s) { return (uint64_t)strtoull(s.c_str(), nullptr, 10); }
std::string basename_of(const std::string& p) { size_t s = p.find_last_of('/'); return s == std::string::npos ? p : p.substr(s + 1); }

int orient_of(const LdbTransform& t) {
    int a = (int)std::lround(t.angle_deg / 90.0);
    a = ((a % 4) + 4) % 4;
    return a + (t.mirror_x ? 4 : 0);
}

// element reference: (kind, index) in boxes (0) / polys (1) / texts (2), or instance (3)
struct ERef { int kind = -1; size_t idx = 0; };

struct NetElem {                      // one DEF_NET record
    ERef e; uint64_t seg = 0, elo = 0, ehi = 0, flags = 0;
    std::vector<int64_t> extra;
};

} // namespace

int main(int argc, char** argv) {
    std::vector<std::string> pos;
    std::string lef_dir, top_name;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--lef-dir" && i + 1 < argc) lef_dir = argv[++i];
        else if (a == "--top" && i + 1 < argc) top_name = argv[++i];
        else pos.push_back(a);
    }
    if (pos.size() != 2) { fprintf(stderr, "usage: db_oasis2def in.oas out.def [--lef-dir DIR] [--top CELL]\n"); return 2; }
    auto t0 = std::chrono::steady_clock::now();
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_PROPERTY | LDB_OPEN_SHAPES;
    ldb_file_t* fh = ldb_open_opts(pos[0].c_str(), &o, eb, sizeof eb);
    if (!fh) { fprintf(stderr, "ERROR cannot open %s: %s\n", pos[0].c_str(), eb); return 2; }
    LdbFile* f = (LdbFile*)fh;
    // long strings were split by the writer: join the "@C " continuation values first
    for (auto& p : f->file_properties) dos::join_continuations(p.values);
    for (auto& c : f->cells) {
        for (auto& p : c.properties) dos::join_continuations(p.values);
        for (auto& in : c.instances) if (!in.info().propv.empty()) for (auto& pv : in.edit().propv) dos::join_continuations(pv.second);
    }
    int errors = 0;
    auto err = [&](const std::string& s) { if (errors < 20) fprintf(stderr, "ERROR %s\n", s.c_str()); ++errors; };

    // ---- file properties: schema, LEF
    std::map<uint64_t, std::string> lef_names;
    std::map<uint64_t, std::map<uint64_t, std::string>> lef_items;
    bool schema = false;
    for (auto& p : f->file_properties) {
        if (p.name == dos::P_GLOBAL && !p.values.empty()) {
            schema = true;
            const uint64_t v = U(p.values[0]);
            if (v > (uint64_t)dos::kSchemaVersion)
                fprintf(stderr, "WARNING %s has schema version %" PRIu64 ", newer than this reader (%d)\n", pos[0].c_str(), v, dos::kSchemaVersion);
        } else if (p.name == dos::P_SCHEMA) schema = true;
        else if (p.name == dos::P_LEF_FILE && p.values.size() >= 2) lef_names[U(p.values[0])] = p.values[1];
        else if (p.name == dos::P_LEF_ITEM && p.values.size() >= 3) lef_items[U(p.values[0])][U(p.values[1])] = p.values[2];
    }
    if (!schema) fprintf(stderr, "WARNING %s has no %s property (not written by db_def2oasis?)\n", pos[0].c_str(), dos::P_GLOBAL);
    Lef lef;
    std::string e;
    for (auto& kv : lef_items) {
        std::vector<std::string> items;
        for (auto& it : kv.second) items.push_back(it.second);
        parse_lef_items(items, lef, e);
        lef.files.back().path = lef_names.count(kv.first) ? lef_names[kv.first] : "lef" + std::to_string(kv.first) + ".lef";
    }
    if (!lef_dir.empty())
        for (auto& lf : lef.files)
            if (!write_lef(lf, lef_dir + "/" + basename_of(lf.path), e)) { err(e); }
    const double upm = f->dbu_per_micron > 0 ? f->dbu_per_micron : 1000.0;

    // ---- top cell
    LdbCell* top = nullptr;
    for (auto& c : f->cells) {
        if (!top_name.empty() ? c.name == top_name : false) { top = &c; break; }
        if (top_name.empty()) for (auto& p : c.properties) if (p.target_kind == 1 && p.name == dos::P_DEF_ITEM) { top = &c; break; }
        if (top) break;
    }
    if (!top) { fprintf(stderr, "ERROR no cell with %s properties\n", dos::P_DEF_ITEM); return 2; }

    // ---- cell properties of the top cell; element properties by element
    struct Item { uint64_t idx; std::vector<std::string> v; };
    std::vector<Item> items, netrecs, pinrecs, comprecs;
    std::vector<std::pair<ERef, const LdbProperty*>> elem_props;
    for (auto& p : top->properties) {
        if (p.target_kind == 1) {
            if (p.values.empty()) continue;
            Item it{U(p.values[0]), p.values};
            if (p.name == dos::P_DEF_ITEM) items.push_back(it);
            else if (p.name == dos::P_NETREC) netrecs.push_back(it);
            else if (p.name == dos::P_PINREC) pinrecs.push_back(it);
            else if (p.name == dos::P_COMPREC) comprecs.push_back(it);
        } else if (p.target_kind == 2 && p.elem_kind >= 0 && p.elem_hi > p.elem_lo) {
            elem_props.push_back({ERef{p.elem_kind, p.elem_lo}, &p});
        }
    }
    auto by_idx = [](std::vector<Item>& v) { std::stable_sort(v.begin(), v.end(), [](const Item& a, const Item& b) { return a.idx < b.idx; }); };
    by_idx(items); by_idx(netrecs); by_idx(pinrecs); by_idx(comprecs);

    // ---- collect net and pin elements
    std::unordered_map<uint64_t, std::vector<NetElem>> net_elems;          // net# -> records
    std::map<std::pair<uint64_t, uint64_t>, std::vector<std::string>> wseg; // (net#, seg#) -> DEF_WSEG values
    std::map<std::tuple<uint64_t, uint64_t, uint64_t>, std::pair<ERef, std::vector<std::string>>> pin_shapes;   // (pin, port, shape), copy 0
    auto take_net = [&](const ERef& r, const std::vector<std::string>& v) {
        if (v.size() < 6) { err("short DEF_NET"); return; }
        NetElem ne; ne.e = r; ne.seg = U(v[2]); ne.elo = U(v[3]); ne.ehi = U(v[4]); ne.flags = U(v[5]);
        for (size_t k = 6; k < v.size(); ++k) ne.extra.push_back(I(v[k]));
        net_elems[U(v[1])].push_back(ne);
    };
    for (auto& ep : elem_props) {
        const LdbProperty& p = *ep.second;
        if (p.name == dos::P_NET) take_net(ep.first, p.values);
        else if (p.name == dos::P_WSEG && p.values.size() >= 15) wseg[{U(p.values[0]), U(p.values[1])}] = p.values;
        else if (p.name == dos::P_PIN && p.values.size() >= 7 && U(p.values[3]) == 0)
            pin_shapes[{U(p.values[0]), U(p.values[1]), U(p.values[2])}] = {ep.first, p.values};
    }
    std::vector<std::pair<uint64_t, std::pair<const LdbInstance*, std::vector<std::string>>>> comps_found;   // comp# -> (inst, DEF_COMP)
    for (size_t k = 0; k < top->instances.size(); ++k) {
        const LdbInstance& in = top->instances[k];
        for (auto& pv : in.info().propv) {
            if (pv.first == dos::P_NET) take_net(ERef{3, k}, pv.second);
            else if (pv.first == dos::P_WSEG && pv.second.size() >= 15) wseg[{U(pv.second[0]), U(pv.second[1])}] = pv.second;
            else if (pv.first == dos::P_PIN && pv.second.size() >= 7 && U(pv.second[3]) == 0)
                pin_shapes[{U(pv.second[0]), U(pv.second[1]), U(pv.second[2])}] = {ERef{3, k}, pv.second};
            else if (pv.first == dos::P_COMP && pv.second.size() >= 2) comps_found.push_back({U(pv.second[0]), {&in, pv.second}});
        }
    }

    DefFile d;
    // ---- components
    std::unordered_map<std::string, const LdbCell*> cell_by_name;
    for (auto& c : f->cells) cell_by_name[c.name] = &c;
    auto refbox = [&](const std::string& macro, int64_t& x1, int64_t& y1, int64_t& x2, int64_t& y2) {
        x1 = y1 = x2 = y2 = 0;
        auto im = lef.macros.find(macro);
        if (im != lef.macros.end() && im->second.has_size) {
            x1 = dos::um(-im->second.ox, upm); y1 = dos::um(-im->second.oy, upm);
            x2 = dos::um(im->second.w - im->second.ox, upm); y2 = dos::um(im->second.h - im->second.oy, upm);
            return;
        }
        auto ic = cell_by_name.find(macro);
        if (ic == cell_by_name.end()) return;
        auto ib = ic->second->layer_ext.find({235, 4});
        if (ib != ic->second->layer_ext.end() && ib->second.valid) { x1 = ib->second.xmin; y1 = ib->second.ymin; x2 = ib->second.xmax; y2 = ib->second.ymax; return; }
        if (ic->second->cell_ext.valid) { x1 = ic->second->cell_ext.xmin; y1 = ic->second->cell_ext.ymin; x2 = ic->second->cell_ext.xmax; y2 = ic->second->cell_ext.ymax; }
    };
    std::map<uint64_t, Comp> comps;
    for (auto& cf : comps_found) {
        const LdbInstance& in = *cf.second.first;
        const auto& v = cf.second.second;
        Comp c; c.name = v[1]; c.macro = in.ref_name;
        c.orient = orient_of(in.tr);
        int64_t bx1, by1, bx2, by2, ax, ay, bx, by;
        refbox(c.macro, bx1, by1, bx2, by2);
        orient_apply(c.orient, bx1, by1, ax, ay); orient_apply(c.orient, bx2, by2, bx, by);
        c.at = {in.tr.ox + std::min(ax, bx), in.tr.oy + std::min(ay, by)};
        c.has_loc = true;
        for (size_t k = 2; k < v.size(); ++k) {
            if (v[k].rfind("@PLACE", 0) == 0) { c.status = v[k].size() > 7 ? v[k].substr(7) : "PLACED"; c.items.push_back("@PLACE"); }
            else c.items.push_back(v[k]);
        }
        comps[cf.first] = std::move(c);
    }
    for (auto& cr : comprecs) {
        const auto& v = cr.v;
        if (v.size() < 3) continue;
        std::string text = "- " + v[1] + " " + v[2];
        for (size_t k = 3; k < v.size(); ++k) text += " " + v[k];
        Comp c; parse_comp_text(text, c);
        comps[cr.idx] = std::move(c);
    }

    // ---- pins
    std::vector<Pin> pins;
    for (auto& pr : pinrecs) {
        const auto& v = pr.v;
        Pin p; p.name = v.size() > 1 ? v[1] : "";
        int cur = -1; size_t shape = 0;
        auto port = [&]() -> PinPort& { if (cur < 0) { p.ports.emplace_back(); cur = 0; } return p.ports[(size_t)cur]; };
        // placement first (needed for the inverse transform of the shapes): two passes
        std::vector<std::string> its(v.begin() + 2, v.end());
        // pass 1: ports and placements
        {
            int c2 = -1;
            std::vector<PinPort> ports;
            auto pt = [&]() -> PinPort& { if (c2 < 0) { ports.emplace_back(); c2 = 0; } return ports[(size_t)c2]; };
            for (auto& it : its) {
                if (it == "@PORT") { ports.emplace_back(); c2 = (int)ports.size() - 1; continue; }
                if (it.rfind("@P ", 0) == 0) {
                    Tokens t = tokenize(it);
                    PinPort& pp = pt();
                    pp.placed = true; pp.status = t.size() > 1 ? t[1] : "PLACED";
                    pp.at = {t.size() > 2 ? I(t[2]) : 0, t.size() > 3 ? I(t[3]) : 0};
                    pp.orient = t.size() > 4 ? std::max(0, orient_code(t[4])) : 0;
                } else if (it == "@S" || it.rfind("@ST ", 0) == 0) pt();
            }
            p.ports = ports;
        }
        cur = -1;
        for (auto& it : its) {
            if (it == "@PORT") { ++cur; shape = 0; p.items.push_back(it); continue; }
            if (it.rfind("@P ", 0) == 0) { port(); p.items.push_back("@P"); continue; }
            if (it == "@S") {
                PinPort& pp = port();
                auto ps = pin_shapes.find({pr.idx, (uint64_t)(cur < 0 ? 0 : cur), shape});
                PinShape sh;
                if (ps == pin_shapes.end()) { err("pin " + p.name + ": shape " + std::to_string(shape) + " not found"); }
                else {
                    const ERef& r = ps->second.first; const auto& pv = ps->second.second;
                    sh.kind = (int)U(pv[4]); sh.name = pv[5]; sh.mods = pv[6];
                    const int inv = orient_inverse(pp.orient);
                    auto local = [&](int64_t x, int64_t y) { int64_t lx, ly; orient_apply(inv, x - pp.at.x, y - pp.at.y, lx, ly); return Pt{lx, ly}; };
                    if (r.kind == 0) {
                        const LdbBoxElem& b = top->boxes[r.idx];
                        Pt a = local(b.x1, b.y1), c = local(b.x2, b.y2);
                        sh.pts = {{std::min(a.x, c.x), std::min(a.y, c.y)}, {std::max(a.x, c.x), std::max(a.y, c.y)}};
                    } else if (r.kind == 1) {
                        std::vector<Pt> g;
                        for (auto& q : top->polys[r.idx].pts) g.push_back({q.x, q.y});
                        if (pv.size() >= 11) dos::restore_vertex_order(g, I(pv[7]), I(pv[8]), I(pv[9]), I(pv[10]));
                        else if (g.size() > 1 && g.front().x == g.back().x && g.front().y == g.back().y) g.pop_back();
                        for (auto& q : g) sh.pts.push_back(local(q.x, q.y));
                    } else if (r.kind == 3) {
                        const LdbInstance& in = top->instances[r.idx];
                        sh.pts = {local(in.tr.ox, in.tr.oy)};
                    }
                }
                pp.shapes.push_back(sh); ++shape;
                p.items.push_back("@S");
                continue;
            }
            if (it.rfind("@ST ", 0) == 0) {
                Pin tmp; parse_pin_text("- x " + it.substr(4), tmp);
                PinPort& pp = port();
                if (!tmp.ports.empty() && !tmp.ports[0].shapes.empty()) pp.shapes.push_back(tmp.ports[0].shapes[0]);
                ++shape;
                p.items.push_back("@S");
                continue;
            }
            p.items.push_back(it);
        }
        pins.push_back(std::move(p));
    }

    // ---- nets
    std::vector<Net> nets_sp, nets_reg;
    size_t n_seg = 0, n_text_seg = 0;
    for (auto& nr : netrecs) {
        const auto& v = nr.v;
        if (v.size() < 4) { err("short DEF_NETREC"); continue; }
        Net n; n.name = v[1]; n.special = U(v[2]) != 0;
        size_t nc = (size_t)U(v[3]);
        size_t k = 4;
        for (size_t c = 0; c < nc && k < v.size(); ++c) n.conns.push_back(v[k++]);
        std::map<uint64_t, WireSeg> segs;
        int clause = -1;
        for (; k < v.size(); ++k) {
            if (v[k] == "@R") { n.items.push_back("@R"); ++clause; continue; }
            if (v[k].rfind("@SEG ", 0) == 0) {
                size_t sp = v[k].find(' ', 5);
                uint64_t si = U(v[k].substr(5, sp - 5));
                WireSeg s; parse_seg_text(v[k].substr(sp + 1), n.special, s);
                s.clause = clause;
                segs[si] = s; ++n_text_seg;
                continue;
            }
            if (v[k].rfind("+ NONDEFAULTRULE ", 0) == 0) n.ndr = v[k].substr(17);
            n.items.push_back(v[k]);
        }
        // geometry segments
        auto ie = net_elems.find(nr.idx);
        if (ie != net_elems.end()) {
            auto& recs = ie->second;
            std::stable_sort(recs.begin(), recs.end(), [](const NetElem& a, const NetElem& b) { return a.seg != b.seg ? a.seg < b.seg : a.elo < b.elo; });
            for (size_t a = 0; a < recs.size();) {
                size_t b = a; while (b < recs.size() && recs[b].seg == recs[a].seg) ++b;
                const uint64_t si = recs[a].seg;
                auto iw = wseg.find({nr.idx, si});
                if (iw == wseg.end()) { err("net " + n.name + " segment " + std::to_string(si) + ": no DEF_WSEG"); a = b; continue; }
                const auto& h = iw->second;
                WireSeg s;
                s.clause = (int)U(h[2]); s.status = h[3]; s.shield_net = h[4]; s.is_new = U(h[5]) != 0; s.layer = h[6];
                s.width = I(h[7]); s.shape = h[8]; s.style = (int)I(h[9]); s.taper = h[10]; s.mask = (int)I(h[11]);
                s.geo = (int)U(h[12]); s.gvia = h[13]; s.gorient = (int)I(h[14]);
                for (size_t q = a; q < b; ++q) {
                    const NetElem& ne = recs[q];
                    size_t x = 0;
                    auto next_extra = [&]() -> int64_t { return x < ne.extra.size() ? ne.extra[x++] : 0; };
                    const int64_t lead_mask = (ne.flags & dos::F_LEAD_MASK) ? next_extra() : -1;
                    const int64_t mask = (ne.flags & dos::F_MASK) ? next_extra() : -1;
                    int64_t dox = 0, doy = 0, dsx = 0, dsy = 0;
                    if (ne.flags & dos::F_DO) { dox = next_extra(); doy = next_extra(); dsx = next_extra(); dsy = next_extra(); }
                    auto push_lead = [&](int64_t px, int64_t py, int64_t ext, bool has_ext) {
                        if (!(ne.flags & dos::F_LEAD)) return;
                        RElem le; le.k = (ne.flags & dos::F_LEAD_VIRTUAL) ? EK::VIRTUAL : EK::POINT;
                        le.x = px; le.y = py; le.ext = ext; le.has_ext = has_ext; le.mask = (int)lead_mask;
                        le.star_x = (ne.flags & dos::F_LEAD_STARX) != 0; le.star_y = (ne.flags & dos::F_LEAD_STARY) != 0;
                        s.el.push_back(le);
                    };
                    if (s.geo) {
                        if (ne.e.kind == 3) s.gpts.push_back({top->instances[ne.e.idx].tr.ox, top->instances[ne.e.idx].tr.oy});
                        else if (ne.e.kind == 0) { const LdbBoxElem& bx = top->boxes[ne.e.idx]; s.gpts = {{bx.x1, bx.y1}, {bx.x2, bx.y2}}; }
                        else if (ne.e.kind == 1) {
                            s.gpts.clear();
                            for (auto& p2 : top->polys[ne.e.idx].pts) s.gpts.push_back({p2.x, p2.y});
                            const int64_t v0x = next_extra(), v0y = next_extra(), v1x = next_extra(), v1y = next_extra();
                            dos::restore_vertex_order(s.gpts, v0x, v0y, v1x, v1y);
                        }
                        continue;
                    }
                    if (ne.e.kind == 1) {                             // PATH
                        const LdbPolyElem& pe = top->polys[ne.e.idx];
                        if (pe.kind != 1 || pe.pts.size() < 2) { err("net " + n.name + ": DEF_NET on a non-path"); continue; }
                        push_lead(pe.pts[0].x, pe.pts[0].y, pe.ext_begin, (ne.flags & dos::F_LEAD_EXT) != 0);
                        RElem en; en.k = EK::POINT; en.x = pe.pts.back().x; en.y = pe.pts.back().y;
                        en.has_ext = (ne.flags & dos::F_END_EXT) != 0; en.ext = pe.ext_end; en.mask = (int)mask;
                        en.star_x = (ne.flags & dos::F_STARX) != 0; en.star_y = (ne.flags & dos::F_STARY) != 0;
                        s.el.push_back(en);
                    } else if (ne.e.kind == 3) {                      // via
                        const LdbInstance& in = top->instances[ne.e.idx];
                        push_lead(in.tr.ox, in.tr.oy, 0, false);
                        RElem ev; ev.k = EK::VIA; ev.x = in.tr.ox; ev.y = in.tr.oy;
                        ev.via = in.ref_name.str().rfind("VIA_", 0) == 0 ? in.ref_name.str().substr(4) : in.ref_name.str();
                        ev.orient = (ne.flags & dos::F_ORIENT) ? orient_of(in.tr) : -1;
                        ev.mask = (int)mask;
                        if (ne.flags & dos::F_DO) { ev.has_do = true; ev.do_x = dox; ev.do_y = doy; ev.step_x = dsx; ev.step_y = dsy; }
                        s.el.push_back(ev);
                    } else if (ne.e.kind == 0 && (ne.flags & dos::F_POINT)) {   // zero-length wire
                        const LdbBoxElem& bx = top->boxes[ne.e.idx];
                        const int64_t ax = next_extra(), ay = next_extra();
                        push_lead(ax, ay, ax - bx.x1, (ne.flags & dos::F_LEAD_EXT) != 0);
                        RElem en; en.k = EK::POINT; en.x = ax; en.y = ay;
                        en.has_ext = (ne.flags & dos::F_END_EXT) != 0; en.ext = bx.x2 - ax; en.mask = (int)mask;
                        en.star_x = (ne.flags & dos::F_STARX) != 0; en.star_y = (ne.flags & dos::F_STARY) != 0;
                        s.el.push_back(en);
                    } else if (ne.e.kind == 0) {                      // RECT patch
                        const LdbBoxElem& bx = top->boxes[ne.e.idx];
                        const int64_t ax = next_extra(), ay = next_extra();
                        push_lead(ax, ay, 0, false);
                        RElem er; er.k = EK::RECT; er.x = ax; er.y = ay; er.mask = (int)mask;
                        er.r[0] = bx.x1 - ax; er.r[1] = bx.y1 - ay; er.r[2] = bx.x2 - ax; er.r[3] = bx.y2 - ay;
                        s.el.push_back(er);
                    }
                }
                if (segs.count(si)) err("net " + n.name + ": segment " + std::to_string(si) + " both as text and geometry");
                segs[si] = std::move(s);
                a = b;
            }
        }
        for (auto& kv : segs) { n.segs.push_back(std::move(kv.second)); ++n_seg; }
        // segments sorted by seg#; clauses follow the order of the "@R" items
        (n.special ? nets_sp : nets_reg).push_back(std::move(n));
    }

    // ---- assemble the DEF in item order
    size_t comp_i = 0, pin_i = 0, sp_i = 0, reg_i = 0;
    std::vector<Comp> comp_list; for (auto& kv : comps) comp_list.push_back(std::move(kv.second));
    std::map<uint64_t, std::vector<std::pair<uint64_t, std::string>>> recs_of;   // item# -> (rec#, text)
    std::map<uint64_t, const Item*> heads;
    for (auto& it : items) {
        if (it.v.size() >= 5 && it.v[1] == "REC") recs_of[it.idx].push_back({U(it.v[3]), it.v[4]});
        else if (!heads.count(it.idx)) heads[it.idx] = &it;
    }
    auto count_of = [](const std::string& header) -> size_t { Tokens t = tokenize(header); return t.size() >= 2 ? (size_t)U(t[1]) : 0; };
    for (auto& kv : heads) {
        const auto& v = kv.second->v;
        DefItem di;
        if (v.size() >= 3 && v[1] == "STMT") {
            di.kind = DefItem::STMT; di.text = v[2];
            Tokens t = tokenize(v[2]);
            if (t.size() >= 2 && t[0] == "DESIGN") d.design = t[1];
            if (t.size() >= 4 && t[0] == "UNITS") d.units = I(t[3]);
        } else if (v.size() >= 4 && v[1] == "SECTION") {
            di.kind = DefItem::SECTION; di.sec = v[2]; di.header = v[3];
            auto& rv = recs_of[kv.first];
            std::stable_sort(rv.begin(), rv.end());
            for (auto& r : rv) di.recs.push_back(r.second);
        } else if (v.size() >= 4 && v[1] == "MSECTION") {
            di.kind = DefItem::SECTION; di.sec = v[2]; di.header = v[3];
            size_t want = count_of(v[3]);
            if (di.sec == "COMPONENTS") { di.first = (int)d.comps.size(); for (size_t c = 0; c < want && comp_i < comp_list.size(); ++c) d.comps.push_back(std::move(comp_list[comp_i++])); di.count = (int)d.comps.size() - di.first; }
            else if (di.sec == "PINS") { di.first = (int)d.pins.size(); for (size_t c = 0; c < want && pin_i < pins.size(); ++c) d.pins.push_back(std::move(pins[pin_i++])); di.count = (int)d.pins.size() - di.first; }
            else {
                auto& src = di.sec == "SPECIALNETS" ? nets_sp : nets_reg;
                size_t& si = di.sec == "SPECIALNETS" ? sp_i : reg_i;
                di.first = (int)d.nets.size();
                for (size_t c = 0; c < want && si < src.size(); ++c) d.nets.push_back(std::move(src[si++]));
                di.count = (int)d.nets.size() - di.first;
            }
            if ((size_t)di.count != want) fprintf(stderr, "WARNING %s: header says %zu, the OASIS holds %d\n", di.sec.c_str(), want, di.count);
        } else continue;
        d.items.push_back(std::move(di));
    }
    if (comp_i < comp_list.size() || pin_i < pins.size() || sp_i < nets_sp.size() || reg_i < nets_reg.size())
        fprintf(stderr, "WARNING records beyond the section counts were dropped (%zu comps, %zu pins, %zu special, %zu nets)\n",
                comp_list.size() - comp_i, pins.size() - pin_i, nets_sp.size() - sp_i, nets_reg.size() - reg_i);
    if (!write_def(d, pos[1], e)) { fprintf(stderr, "ERROR %s\n", e.c_str()); return 2; }
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("DEF %s: design %s, %zu components, %zu pins, %zu nets (%zu wire segments, %zu from text); %zu LEF file(s)%s (%.2fs)\n",
           pos[1].c_str(), d.design.c_str(), d.comps.size(), d.pins.size(), d.nets.size(), n_seg, n_text_seg, lef.files.size(),
           lef_dir.empty() ? "" : (" written to " + lef_dir).c_str(), s);
    ldb_close(fh);
    if (errors) { fprintf(stderr, "%d error(s)\n", errors); return 1; }
    return 0;
}
