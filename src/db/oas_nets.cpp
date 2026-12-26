// File   : oas_nets.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Net list from a DEF2OASIS data lake; see oas_nets.hpp.
#include "oas_nets.hpp"
#include "ldb_guard.hpp"
#include "def_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

struct Net {
    std::string name, use;
    int32_t flags = 0;   // 1 special,2 clock,4 power,8 ground,16 critical
    int64_t id = -1;
    int32_t nconn = 0;
    bool special = false;
};

struct Store {
    std::vector<Net> nets;
    std::unordered_map<std::string, size_t> by_name; // upper name -> index
    std::string err;
};

Store G;

static std::string up(std::string s) {
    for (char& c : s) c = (char)std::toupper((unsigned char)c);
    return s;
}

static std::string trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}

static std::vector<std::string> toks(const std::string& s) {
    std::vector<std::string> v; std::istringstream is(s); std::string t; while (is >> t) v.push_back(t); return v;
}

static void classify(Net& n, const std::vector<std::string>& items) {
    for (auto& it : items) {
        auto t = toks(it);
        for (size_t i = 0; i + 2 < t.size(); ++i) {
            if (t[i] == "+" && up(t[i + 1]) == "USE") {
                n.use = up(t[i + 2]);
            }
        }
        // also handle plain "USE X" tokenization
        for (size_t i = 0; i + 1 < t.size(); ++i) {
            if (up(t[i]) == "USE") n.use = up(t[i + 1]);
        }
    }
    if (n.special) n.flags |= 1;
    const std::string u = up(n.use);
    if (u == "CLOCK")  n.flags |= 2;
    if (u == "POWER")  n.flags |= 4;
    if (u == "GROUND") n.flags |= 8;
    if (n.special && u.empty()) { /* keep as special/unknown */ }
}

static std::string first_value(const LdbProperty& p) {
    if (!p.values.empty()) return p.values[0];
    return p.value;
}

static int64_t as_i64(const std::string& s) { return (int64_t)strtoll(s.c_str(), nullptr, 10); }

static bool open_lake(const std::string& path, LdbFile*& f, ldb_file_t*& h, std::string& err) {
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_PROPERTY;
    h = ldb_open_opts(path.c_str(), &o, eb, sizeof eb);
    if (!h) { err = std::string("cannot open ") + path + ": " + eb; return false; }
    f = (LdbFile*)h;
    for (auto& p : f->file_properties) dos::join_continuations(p.values);
    for (auto& c : f->cells) {
        for (auto& p : c.properties) dos::join_continuations(p.values);
        for (auto& in : c.instances) if (!in.info().propv.empty()) for (auto& pv : in.edit().propv) dos::join_continuations(pv.second);
    }
    return true;
}

static std::string top_cell_name(LdbFile* f) {
    for (auto& p : f->file_properties) {
        if (p.name == "S_TOP_CELL" && !p.values.empty()) return p.values[0];
        if (p.name == "DEF2OASIS") {
            // [schema, writer, version, design, ...]
            if (p.values.size() >= 4) return p.values[3];
        }
    }
    // fallback: first cell that has DEF_NETREC
    for (auto& c : f->cells)
        for (auto& p : c.properties) if (p.name == dos::P_NETREC) return c.name;
    return f->cells.empty() ? std::string() : f->cells.back().name;
}

static void add_net(Net n) {
    if (n.name.empty()) return;
    std::string k = up(n.name);
    auto it = G.by_name.find(k);
    if (it != G.by_name.end()) {
        Net& o = G.nets[it->second];
        o.flags |= n.flags;
        if (o.use.empty()) o.use = n.use;
        if (o.nconn == 0) o.nconn = n.nconn;
        return;
    }
    G.by_name[k] = G.nets.size();
    G.nets.push_back(std::move(n));
}

static void parse_netrec(const LdbProperty& p) {
    // [net#, name, special, nconns, conn..., item...]
    if (p.values.size() < 4) return;
    Net n;
    n.id = as_i64(p.values[0]);
    n.name = p.values[1];
    const bool special = as_i64(p.values[2]) != 0;
    n.special = special;
    n.nconn = (int32_t)std::max<int64_t>(0, as_i64(p.values[3]));
    std::vector<std::string> items;
    // conn strings follow (nconn entries), then items
    size_t idx = 4 + (size_t)std::max<int32_t>(0, n.nconn);
    if (idx > p.values.size()) idx = 4; // be tolerant
    for (size_t i = idx; i < p.values.size(); ++i) items.push_back(p.values[i]);
    // also scan all trailing strings for USE (some encodings differ)
    if (items.empty()) for (size_t i = 4; i < p.values.size(); ++i) items.push_back(p.values[i]);
    classify(n, items);
    add_net(std::move(n));
}

static void parse_net_shape_prop(const LdbProperty& p) {
    // DEF_NET [net name, net#, seg#, ...]  (per-shape)
    if (p.values.empty()) return;
    Net n; n.name = p.values[0];
    if (p.values.size() > 1) n.id = as_i64(p.values[1]);
    classify(n, {});
    add_net(std::move(n));
}

static void mark_from_text(const std::string& text) {
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::string s = trim(line);
        if (s.empty() || s[0] == '#') continue;
        // CSV: net,slack,...
        auto comma = s.find(',');
        std::string name = trim(comma == std::string::npos ? s : s.substr(0, comma));
        if (name.empty()) continue;
        // skip header
        std::string un = up(name);
        if (un == "NET" || un == "NET_NAME" || un == "NAME") continue;
        auto it = G.by_name.find(un);
        if (it != G.by_name.end()) G.nets[it->second].flags |= 16;
    }
}

} // namespace

extern "C" {

int32_t oas_nets_open(const char* path) { LDB_API_TRY
    G = Store{};
    if (!path || !*path) { G.err = "empty path"; return -1; }
    LdbFile* f = nullptr; ldb_file_t* h = nullptr;
    if (!open_lake(path, f, h, G.err)) return -1;

    const std::string top = top_cell_name(f);
    const LdbCell* topc = nullptr;
    for (auto& c : f->cells) if (c.name == top) { topc = &c; break; }
    if (!topc && !f->cells.empty()) topc = &f->cells.back();

    // Primary: DEF_NETREC on top cell
    if (topc) {
        for (auto& p : topc->properties) if (p.name == dos::P_NETREC) parse_netrec(p);
        // Also check file-level-ish? no, NETREC is on top cell.
    }
    // Fallback: scan all cells for DEF_NET shape properties / DEF_NETREC
    if (G.nets.empty()) {
        for (auto& c : f->cells)
            for (auto& p : c.properties) {
                if (p.name == dos::P_NETREC) parse_netrec(p);
                else if (p.name == "DEF_NET") parse_net_shape_prop(p);
            }
    }

    // Critical-net marks from properties
    auto mark_prop = [&](const LdbProperty& p) {
        for (auto& v : p.values) mark_from_text(v + "\n");
    };
    for (auto& p : f->file_properties) {
        if (p.name == "STA_CRITICAL_NET" || p.name == "CRITICAL_NET" || p.name == "DEF_CRITICAL_NET") mark_prop(p);
    }
    if (topc) for (auto& p : topc->properties) {
        if (p.name == "STA_CRITICAL_NET" || p.name == "CRITICAL_NET" || p.name == "DEF_CRITICAL_NET") mark_prop(p);
    }

    ldb_close(h);

    // Sidecar critical net files
    std::string base(path);
    const char* suffixes[] = {".critical_nets", ".critical_nets.txt", ".sta_critical.csv", ".critical.csv"};
    for (const char* suf : suffixes) {
        std::string fn = base + suf;
        FILE* fp = std::fopen(fn.c_str(), "r");
        if (!fp) continue;
        std::string txt; char buf[4096];
        while (size_t n = std::fread(buf, 1, sizeof buf, fp)) txt.append(buf, n);
        std::fclose(fp);
        mark_from_text(txt);
    }

    // Stable sort: special/power/ground first by class then name? keep file order but it's fine.
    return (int32_t)G.nets.size();
 LDB_API_CATCH(-1) }

int32_t oas_nets_count(void) { LDB_API_TRY return (int32_t)G.nets.size();  LDB_API_CATCH(0) }
const char* oas_nets_name(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].name.c_str() : "";  LDB_API_CATCH("") }
const char* oas_nets_use(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].use.c_str() : "";  LDB_API_CATCH("") }
int32_t oas_nets_flags(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].flags : 0;  LDB_API_CATCH(0) }
int64_t oas_nets_id(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].id : -1;  LDB_API_CATCH(-1) }
int32_t oas_nets_nconn(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].nconn : 0;  LDB_API_CATCH(0) }
void oas_nets_close(void) { LDB_API_TRY G = Store{};  LDB_API_CATCH_VOID }

int32_t oas_nets_error(char* buf, int32_t n) { LDB_API_TRY
    if (!buf || n <= 0) return (int32_t)G.err.size();
    int32_t m = (int32_t)std::min<size_t>(G.err.size(), (size_t)n - 1);
    memcpy(buf, G.err.data(), (size_t)m); buf[m] = 0; return m;
 LDB_API_CATCH(0) }

int32_t oas_nets_mark_critical_file(const char* path) { LDB_API_TRY
    if (!path || !*path) return 0;
    FILE* fp = std::fopen(path, "r");
    if (!fp) { G.err = std::string("cannot open ") + path; return -1; }
    std::string txt; char buf[4096];
    while (size_t n = std::fread(buf, 1, sizeof buf, fp)) txt.append(buf, n);
    std::fclose(fp);
    size_t before = 0; for (auto& n : G.nets) if (n.flags & 16) ++before;
    mark_from_text(txt);
    size_t after = 0; for (auto& n : G.nets) if (n.flags & 16) ++after;
    return (int32_t)(after - before);
 LDB_API_CATCH(-1) }

int32_t oas_nets_mark_critical_cmd(const char* cmd, const char* oas_path) { LDB_API_TRY
    if (!cmd || !*cmd) { G.err = "empty STA command"; return -1; }
    std::string c(cmd);
    std::string p = oas_path ? oas_path : "";
    auto pos = c.find("%s");
    if (pos != std::string::npos) c.replace(pos, 2, p);
    else { c += " "; c += p; }
    FILE* pp = popen(c.c_str(), "r");
    if (!pp) { G.err = std::string("popen failed: ") + c; return -1; }
    std::string txt; char buf[4096];
    while (size_t n = std::fread(buf, 1, sizeof buf, pp)) txt.append(buf, n);
    int rc = pclose(pp);
    (void)rc;
    size_t before = 0; for (auto& n : G.nets) if (n.flags & 16) ++before;
    mark_from_text(txt);
    size_t after = 0; for (auto& n : G.nets) if (n.flags & 16) ++after;
    return (int32_t)(after - before);
 LDB_API_CATCH(-1) }

static int32_t shape_boxes_impl(const char* path, const std::unordered_set<std::string>& want, int64_t* out4, int32_t maxn) {
    LdbFile* f = nullptr; ldb_file_t* h = nullptr;
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o); o.flags = LDB_OPEN_PROPERTY;
    h = ldb_open_opts(path, &o, eb, sizeof eb);
    if (!h) { G.err = std::string("cannot open ") + path + ": " + eb; return -1; }
    f = (LdbFile*)h;
    const std::string top = top_cell_name(f);
    const LdbCell* topc = nullptr;
    for (auto& c : f->cells) if (c.name == top) { topc = &c; break; }
    if (!topc && !f->cells.empty()) topc = &f->cells.back();
    if (!topc) { ldb_close(h); return 0; }
    int32_t total = 0;
    auto emit = [&](int64_t x1,int64_t y1,int64_t x2,int64_t y2) {
        if (out4 && total < maxn) { out4[4*total+0]=x1; out4[4*total+1]=y1; out4[4*total+2]=x2; out4[4*total+3]=y2; }
        ++total;
    };
    auto emit_box = [&](size_t idx) {
        if (idx >= topc->boxes.size()) return;
        const auto& b = topc->boxes[idx];
        emit(b.x1,b.y1,b.x2,b.y2);
    };
    auto emit_poly = [&](size_t idx) {
        if (idx >= topc->polys.size()) return;
        const auto& p = topc->polys[idx];
        if (p.pts.empty()) return;
        int64_t x1=p.pts[0].x, y1=p.pts[0].y, x2=x1, y2=y1;
        for (auto& q : p.pts) { if(q.x<x1)x1=q.x; if(q.y<y1)y1=q.y; if(q.x>x2)x2=q.x; if(q.y>y2)y2=q.y; }
        if (p.kind == 1 && p.width > 0) { int64_t hw = p.width/2; x1-=hw; y1-=hw; x2+=hw; y2+=hw; }
        emit(x1,y1,x2,y2);
    };
    for (auto& pr : topc->properties) {
        if (pr.name != dos::P_NET) continue;
        if (pr.values.empty() || !want.count(pr.values[0])) continue;
        if (pr.elem_kind == 0) {
            size_t hi = pr.elem_hi ? pr.elem_hi : (pr.elem_lo + 1);
            for (size_t i = pr.elem_lo; i < hi && i < topc->boxes.size(); ++i) emit_box(i);
        } else if (pr.elem_kind == 1) {
            size_t hi = pr.elem_hi ? pr.elem_hi : (pr.elem_lo + 1);
            for (size_t i = pr.elem_lo; i < hi && i < topc->polys.size(); ++i) emit_poly(i);
        } else if (pr.elem_kind == 2) {
            size_t hi = pr.elem_hi ? pr.elem_hi : (pr.elem_lo + 1);
            for (size_t i = pr.elem_lo; i < hi && i < topc->texts.size(); ++i) {
                const auto& t = topc->texts[i]; emit(t.x,t.y,t.x,t.y);
            }
        }
    }
    ldb_close(h);
    return total;
}

int32_t oas_nets_shape_boxes(const char* path, const char* net_name, int64_t* out4, int32_t maxn) { LDB_API_TRY
    if (!path || !*path || !net_name || !*net_name) return 0;
    std::unordered_set<std::string> want; want.insert(net_name);
    return shape_boxes_impl(path, want, out4, maxn);
 LDB_API_CATCH(-1) }

int32_t oas_nets_shape_boxes_mask(const char* path, const int32_t* sel_mask, int32_t nmask, int64_t* out4, int32_t maxn) { LDB_API_TRY
    if (!path || !*path || !sel_mask || nmask <= 0) return 0;
    std::unordered_set<std::string> want;
    const int32_t n = (int32_t)std::min<size_t>((size_t)nmask, G.nets.size());
    for (int32_t i = 0; i < n; ++i) if (sel_mask[i]) want.insert(G.nets[i].name);
    if (want.empty()) return 0;
    return shape_boxes_impl(path, want, out4, maxn);
 LDB_API_CATCH(-1) }

} // extern "C"
