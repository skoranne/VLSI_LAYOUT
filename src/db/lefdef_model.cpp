// File   : lefdef_model.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Lossless LEF/DEF 5.8 parser and writer (see lefdef_model.hpp).
#include "lefdef_model.hpp"
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <zlib.h>
#include <algorithm>
#include <cctype>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#include <thread>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>

namespace ldm {

// ------------------------------------------------------------------ orientations
static const char* kOrient[8] = {"N", "W", "S", "E", "FS", "FW", "FN", "FE"};
int orient_code(const std::string& o) {
    for (int i = 0; i < 8; ++i) if (o == kOrient[i]) return i;
    return -1;
}
const char* orient_name(int c) { return (c >= 0 && c < 8) ? kOrient[c] : "N"; }
void orient_apply(int code, int64_t x, int64_t y, int64_t& ox, int64_t& oy) {
    if (code >= 4) y = -y;
    switch (code & 3) {
        case 0: ox = x;  oy = y;  break;
        case 1: ox = -y; oy = x;  break;
        case 2: ox = -x; oy = -y; break;
        default: ox = y; oy = -x; break;
    }
}
int orient_compose(int a, int b) {
    // find c with apply(c, p) == apply(a, apply(b, p)) for two probe points
    int64_t x1, y1, x2, y2, t1, t2;
    orient_apply(b, 1, 0, t1, t2); orient_apply(a, t1, t2, x1, y1);
    orient_apply(b, 0, 1, t1, t2); orient_apply(a, t1, t2, x2, y2);
    for (int c = 0; c < 8; ++c) {
        int64_t p, q, r, s;
        orient_apply(c, 1, 0, p, q); orient_apply(c, 0, 1, r, s);
        if (p == x1 && q == y1 && r == x2 && s == y2) return c;
    }
    return 0;
}
int orient_inverse(int c) {
    for (int k = 0; k < 8; ++k) if (orient_compose(k, c) == 0) return k;
    return 0;
}

// ------------------------------------------------------------------ lexer
// Tokens: '(' ')' ';' alone, "..." with quotes and escapes kept verbatim, '#' to end of line is
// a comment (outside quotes, at a token start).  A lexer reads either a text held in memory (LEF
// files, single records) or a file (plain or gzip) through a sliding window: a DEF of several
// gigabytes is never held whole.
namespace {
// File source of a streaming lexer: a window of the decompressed text, refilled on demand.
struct Src {
    gzFile g = nullptr;
    std::vector<char> buf;
    bool eof = false;
    static constexpr size_t kChunk = 8u << 20;     // bytes read at a time
    static constexpr size_t kMargin = 1u << 20;    // a token (or comment) is shorter than this
    bool open(const std::string& path) {
        g = gzopen(path.c_str(), "rb");
        if (!g) return false;
        gzbuffer(g, 1 << 20);
        return true;
    }
    ~Src() { if (g) gzclose(g); }
    // keep [p, e), append the next chunk; p and e are updated to the new window
    void refill(const char*& p, const char*& e) {
        const size_t keep = (size_t)(e - p);
        if (keep && p != buf.data()) memmove(buf.data(), p, keep);
        if (buf.size() < keep + kChunk) buf.resize(keep + kChunk);
        const int n = gzread(g, buf.data() + keep, (unsigned)kChunk);
        if (n <= 0) eof = true;
        p = buf.data(); e = buf.data() + keep + (n > 0 ? (size_t)n : 0);
    }
};
bool read_all(const std::string& path, std::string& out) {
    gzFile g = gzopen(path.c_str(), "rb");
    if (!g) return false;
    gzbuffer(g, 1 << 20);
    std::vector<char> buf(1 << 22);
    out.clear();
    for (;;) {
        int n = gzread(g, buf.data(), (unsigned)buf.size());
        if (n <= 0) break;
        out.append(buf.data(), (size_t)n);
    }
    gzclose(g);
    return true;
}

// character classes of the lexer: white space (isspace), and what ends an unquoted token
struct CharClass {
    bool sp[256], brk[256];
    CharClass() {
        for (int c = 0; c < 256; ++c) { sp[c] = isspace(c) != 0; brk[c] = sp[c] || c == '(' || c == ')' || c == ';'; }
    }
};
const CharClass kCC;

struct Lexer {
    const char* p; const char* e;
    std::vector<std::string> pend;
    Src* src = nullptr;
    explicit Lexer(const std::string& s) : p(s.data()), e(s.data() + s.size()) {}
    Lexer(const char* b, const char* en) : p(b), e(en) {}
    // Append the raw text from here through the ';' that ends the record (token rules of next(),
    // no tokens built) to out.  false at end of file (what was read is appended all the same).
    // Not to be mixed with peek()/unget().
    bool scan_record(std::string& out) {
        const char* s = p;
        for (;;) {
            if (src && !src->eof && (size_t)(e - p) < Src::kMargin) { out.append(s, (size_t)(p - s)); fill(); s = p; }
            while (p < e && kCC.sp[(unsigned char)*p]) ++p;
            if (p >= e) { if (src && !src->eof) continue; out.append(s, (size_t)(p - s)); return false; }
            const char c = *p;
            if (c == '#') { while (p < e && *p != '\n') ++p; continue; }
            if (c == ';') { ++p; out.append(s, (size_t)(p - s)); return true; }
            if (c == '(' || c == ')') { ++p; continue; }
            if (c == '"') {
                ++p;
                while (p < e) { const char d = *p++; if (d == '\\' && p < e) { ++p; continue; } if (d == '"') break; }
                continue;
            }
            while (p < e && !kCC.brk[(unsigned char)*p]) ++p;
        }
    }
    explicit Lexer(Src& sr) : p(nullptr), e(nullptr), src(&sr) { src->refill(p, e); }
    // streaming: at least kMargin bytes ahead, or the rest of the file
    void fill() { while (src && !src->eof && (size_t)(e - p) < Src::kMargin) src->refill(p, e); }
    // Skip the rest of a record or statement: up to and including the next ';' outside quotes
    // and comments.  Same token rules as next(), without building tokens.  false at end of file.
    bool skip_stmt() {
        while (!pend.empty()) { const bool semi = pend.back() == ";"; pend.pop_back(); if (semi) return true; }
        bool at_start = true;      // a '#' starts a comment only at a token start
        for (;;) {
            fill();
            if (p >= e) return false;
            const char* stop = src ? p + std::min<size_t>((size_t)(e - p), Src::kMargin / 2) : e;
            while (p < stop) {
                const char c = *p;
                if (c == ';') { ++p; return true; }
                if (c == '"') {
                    ++p;
                    while (p < e) { const char d = *p++; if (d == '\\' && p < e) { ++p; continue; } if (d == '"') break; }
                    at_start = false; continue;
                }
                if (c == '#' && at_start) { while (p < e && *p != '\n') ++p; continue; }
                at_start = kCC.sp[(unsigned char)c] || c == '(' || c == ')';
                ++p;
            }
        }
    }
    bool next(std::string& t) {
        if (!pend.empty()) { t.swap(pend.back()); pend.pop_back(); return true; }
        t.clear();
        fill();
        for (;;) {
            while (p < e && kCC.sp[(unsigned char)*p]) ++p;
            if (p >= e) { if (src && !src->eof) { fill(); continue; } return false; }
            if (*p == '#') { while (p < e && *p != '\n') ++p; continue; }
            break;
        }
        fill();                    // the token itself lies inside the window
        const char* const s = p;
        const char c = *p;
        if (c == '(' || c == ')' || c == ';') { t.assign(1, c); ++p; return true; }
        if (c == '"') {
            ++p;
            while (p < e) {
                const char d = *p++;
                if (d == '\\' && p < e) { ++p; continue; }
                if (d == '"') break;
            }
            t.assign(s, (size_t)(p - s));
            return true;
        }
        while (p < e && !kCC.brk[(unsigned char)*p]) ++p;
        t.assign(s, (size_t)(p - s));
        return true;
    }
    bool peek(std::string& t) {
        if (pend.empty()) { std::string u; if (!next(u)) return false; pend.push_back(std::move(u)); }
        t = pend.back(); return true;
    }
    void unget(const std::string& t) { pend.push_back(t); }
};

bool is_int(const std::string& s) {
    if (s.empty()) return false;
    size_t i = (s[0] == '-' || s[0] == '+') ? 1 : 0;
    if (i >= s.size()) return false;
    for (; i < s.size(); ++i) if (!isdigit((unsigned char)s[i])) return false;
    return true;
}
int64_t to_i(const std::string& s) { return (int64_t)strtoll(s.c_str(), nullptr, 10); }
} // namespace

Tokens tokenize(const std::string& text) {
    Lexer lx(text);
    Tokens out; std::string t;
    while (lx.next(t)) out.push_back(t);
    return out;
}
std::string join(const Tokens& t, size_t from, size_t to) {
    std::string s;
    if (to > t.size()) to = t.size();
    for (size_t i = from; i < to; ++i) { if (i > from) s += ' '; s += t[i]; }
    return s;
}
std::string unescape_name(const std::string& s) {
    std::string o; o.reserve(s.size());
    for (size_t i = 0; i < s.size(); ++i) { if (s[i] == '\\' && i + 1 < s.size()) { o.push_back(s[++i]); continue; } o.push_back(s[i]); }
    return o;
}

// ------------------------------------------------------------------ DEF records
namespace {
// clause text from r[i] ('+') up to the next top-level '+' (exclusive); advances i
std::string take_clause(const Tokens& r, size_t& i) {
    size_t j = i + 1;
    while (j < r.size() && r[j] != "+") ++j;
    std::string s = join(r, i, j);
    i = j;
    return s;
}

// "( x y )" at r[i] == "(": reads x y, advances past ')'. star: previous value.
bool read_pt(const Tokens& r, size_t& i, int64_t& x, int64_t& y, bool* sx = nullptr, bool* sy = nullptr,
             int64_t* ext = nullptr, bool* has_ext = nullptr) {
    if (i + 3 >= r.size() + 0 || r[i] != "(") return false;
    const std::string& a = r[i + 1]; const std::string& b = r[i + 2];
    if (a != "*") x = to_i(a);
    if (b != "*") y = to_i(b);
    if (sx) *sx = (a == "*");
    if (sy) *sy = (b == "*");
    size_t j = i + 3;
    if (has_ext) *has_ext = false;
    if (j < r.size() && r[j] != ")") {
        if (ext) *ext = to_i(r[j]);
        if (has_ext) *has_ext = true;
        ++j;
    }
    if (j >= r.size() || r[j] != ")") return false;
    i = j + 1;
    return true;
}

bool is_route_status(const std::string& k, bool special) {
    return k == "ROUTED" || k == "FIXED" || k == "COVER" || (!special && k == "NOSHIELD") || (special && k == "SHIELD");
}

// Routing clause at r[i] = status keyword (after '+'). Appends segments; i ends at the next
// '+' that is not part of the clause, or at r.size().
// no_status: r[i] is the '+' of a special-net geometry form written without a status keyword.
void parse_routing(const Tokens& r, size_t& i, Net& net, int clause, DefFile& d, bool no_status = false) {
    const bool special = net.special;
    WireSeg seg;
    if (!no_status) seg.status = r[i++];
    seg.clause = clause;
    if (seg.status == "SHIELD" && i < r.size()) seg.shield_net = r[i++];
    // geometry forms (special nets): + SHAPE / + MASK / + POLYGON / + RECT / + VIA
    if (special && i + 1 < r.size() && r[i] == "+" &&
        (r[i + 1] == "SHAPE" || r[i + 1] == "MASK" || r[i + 1] == "POLYGON" || r[i + 1] == "RECT" || r[i + 1] == "VIA")) {
        while (i + 1 < r.size() && r[i] == "+") {
            const std::string& k = r[i + 1];
            if (k == "SHAPE" && i + 2 < r.size()) { seg.shape = r[i + 2]; i += 3; continue; }
            if (k == "MASK" && i + 2 < r.size()) { seg.mask = (int)to_i(r[i + 2]); i += 3; continue; }
            if (k == "POLYGON" || k == "RECT") {
                seg.geo = (k == "POLYGON") ? 1 : 2;
                seg.layer = r[i + 2]; i += 3;
                if (i + 1 < r.size() && r[i] == "+" && r[i + 1] == "MASK") { seg.mask = (int)to_i(r[i + 2]); i += 3; }
                int64_t x = 0, y = 0;
                while (i < r.size() && r[i] == "(") { if (!read_pt(r, i, x, y)) break; seg.gpts.push_back({x, y}); }
                break;
            }
            if (k == "VIA") {
                seg.geo = 3; seg.gvia = r[i + 2]; i += 3;
                if (i + 1 < r.size() && r[i] == "+" && r[i + 1] == "MASK") { seg.mask = (int)to_i(r[i + 2]); i += 3; }
                if (i < r.size() && orient_code(r[i]) >= 0) seg.gorient = orient_code(r[i++]);
                int64_t x = 0, y = 0;
                while (i < r.size() && r[i] == "(") { if (!read_pt(r, i, x, y)) break; seg.gpts.push_back({x, y}); }
                break;
            }
            break;
        }
        net.segs.push_back(std::move(seg));
        return;
    }
    auto start_layer = [&](WireSeg& s) {
        if (i < r.size()) s.layer = r[i++];
        if (special && i < r.size() && is_int(r[i])) s.width = to_i(r[i++]);
    };
    start_layer(seg);
    int64_t px = 0, py = 0;
    int pend_mask = -1;
    while (i < r.size()) {
        const std::string& t = r[i];
        if (t == "+") {
            if (seg.el.empty() && i + 2 < r.size() && (r[i + 1] == "SHAPE" || r[i + 1] == "STYLE")) {
                if (r[i + 1] == "SHAPE") seg.shape = r[i + 2]; else seg.style = (int)to_i(r[i + 2]);
                i += 3; continue;
            }
            break;
        }
        if (t == "NEW") {
            net.segs.push_back(std::move(seg));
            seg = WireSeg(); seg.is_new = true; seg.clause = clause;
            ++i; start_layer(seg); pend_mask = -1;
            continue;
        }
        if (t == "TAPER") { seg.taper = "TAPER"; ++i; continue; }
        if (t == "TAPERRULE" && i + 1 < r.size()) { seg.taper = "TAPERRULE " + r[i + 1]; i += 2; continue; }
        if (t == "STYLE" && i + 1 < r.size()) { seg.style = (int)to_i(r[i + 1]); i += 2; continue; }
        if (t == "MASK" && i + 1 < r.size()) { pend_mask = (int)to_i(r[i + 1]); i += 2; continue; }
        if (t == "(") {
            RElem e; e.k = EK::POINT; e.x = px; e.y = py;
            if (!read_pt(r, i, e.x, e.y, &e.star_x, &e.star_y, &e.ext, &e.has_ext)) {
                d.warnings.push_back("bad point in net " + net.name); ++i; continue;
            }
            e.mask = pend_mask; pend_mask = -1;
            px = e.x; py = e.y;
            seg.el.push_back(e);
            continue;
        }
        if (t == "RECT" && i + 6 < r.size() && r[i + 1] == "(") {
            RElem e; e.k = EK::RECT; e.x = px; e.y = py;
            for (int k = 0; k < 4; ++k) e.r[k] = to_i(r[i + 2 + k]);
            i += 7;   // RECT ( a b c d )
            e.mask = pend_mask; pend_mask = -1;
            seg.el.push_back(e);
            continue;
        }
        if (t == "VIRTUAL" && i + 1 < r.size()) {
            ++i;
            RElem e; e.k = EK::VIRTUAL; e.x = px; e.y = py;
            if (!read_pt(r, i, e.x, e.y, &e.star_x, &e.star_y)) { d.warnings.push_back("bad VIRTUAL in net " + net.name); continue; }
            px = e.x; py = e.y;
            seg.el.push_back(e);
            continue;
        }
        if (t == "DO" && i + 6 < r.size()) {   // DO n BY m STEP dx dy: on the last via (seven tokens, which may end the statement)
            if (!seg.el.empty() && seg.el.back().k == EK::VIA) {
                RElem& e = seg.el.back();
                e.has_do = true; e.do_x = to_i(r[i + 1]); e.do_y = to_i(r[i + 3]); e.step_x = to_i(r[i + 5]); e.step_y = to_i(r[i + 6]);
            }
            i += 7; continue;
        }
        // via name [orient]
        RElem e; e.k = EK::VIA; e.x = px; e.y = py; e.via = t; ++i;
        if (i < r.size() && orient_code(r[i]) >= 0) e.orient = orient_code(r[i++]);
        e.mask = pend_mask; pend_mask = -1;
        seg.el.push_back(e);
    }
    net.segs.push_back(std::move(seg));
}

void parse_net(const Tokens& r, Net& n, DefFile& d) {
    size_t i = 1;
    if (i < r.size()) n.name = r[i++];
    while (i < r.size() && (r[i] == "(" || r[i] == "MUSTJOIN")) {
        size_t j = i;
        if (r[j] == "MUSTJOIN") ++j;
        int depth = 0;
        for (; j < r.size(); ++j) { if (r[j] == "(") ++depth; else if (r[j] == ")") { if (--depth == 0) { ++j; break; } } }
        // "( comp pin ) + SYNTHESIZED" belongs to the connection (it follows the closing paren in practice: "( c p + SYNTHESIZED )")
        n.conns.push_back(join(r, i, j));
        i = j;
    }
    int clause = 0;
    while (i < r.size()) {
        if (r[i] != "+") { d.warnings.push_back("net " + n.name + ": stray token " + r[i]); ++i; continue; }
        if (i + 1 >= r.size()) break;
        const std::string& k = r[i + 1];
        if (is_route_status(k, n.special)) {
            ++i;
            parse_routing(r, i, n, clause++, d);
            n.items.push_back("@R");
            continue;
        }
        if (n.special && (k == "SHAPE" || k == "MASK" || k == "POLYGON" || k == "RECT" || k == "VIA")) {
            // geometry form without a status keyword: same parser, empty status. (A copy of the rest of the
            // record per clause made a power net of n clauses cost n^2.)
            parse_routing(r, i, n, clause++, d, true);
            n.items.push_back("@R");
            continue;
        }
        if (k == "NONDEFAULTRULE" && i + 2 < r.size()) n.ndr = r[i + 2];
        if (k == "SUBNET" || k == "VPIN")
            d.warnings.push_back("net " + n.name + ": + " + k + " kept as text (its wiring is not converted to geometry)");
        n.items.push_back(take_clause(r, i));
    }
}

void parse_comp(const Tokens& r, Comp& c, DefFile& d) {
    size_t i = 1;
    if (i < r.size()) c.name = r[i++];
    if (i < r.size()) c.macro = r[i++];
    while (i < r.size()) {
        if (r[i] != "+") { d.warnings.push_back("component " + c.name + ": stray token " + r[i]); ++i; continue; }
        if (i + 1 >= r.size()) break;
        const std::string& k = r[i + 1];
        if (k == "PLACED" || k == "FIXED" || k == "COVER" || k == "UNPLACED") {
            c.status = k; i += 2;
            if (i < r.size() && r[i] == "(") {
                read_pt(r, i, c.at.x, c.at.y);
                c.has_loc = true;
                if (i < r.size() && orient_code(r[i]) >= 0) c.orient = orient_code(r[i++]);
            }
            c.items.push_back("@PLACE");
            continue;
        }
        c.items.push_back(take_clause(r, i));
    }
}

void parse_pin(const Tokens& r, Pin& p, DefFile& d) {
    size_t i = 1;
    if (i < r.size()) p.name = r[i++];
    int cur = -1;
    auto port = [&]() -> PinPort& { if (cur < 0) { p.ports.emplace_back(); cur = 0; } return p.ports[(size_t)cur]; };
    while (i < r.size()) {
        if (r[i] != "+") { d.warnings.push_back("pin " + p.name + ": stray token " + r[i]); ++i; continue; }
        if (i + 1 >= r.size()) break;
        const std::string& k = r[i + 1];
        if (k == "PORT") { p.ports.emplace_back(); cur = (int)p.ports.size() - 1; p.items.push_back("@PORT"); i += 2; continue; }
        if (k == "LAYER" || k == "POLYGON" || k == "VIA") {
            PinShape s; s.kind = (k == "LAYER") ? 0 : (k == "POLYGON") ? 1 : 2;
            i += 2;
            if (i < r.size()) s.name = r[i++];
            Tokens mods;
            while (i < r.size() && r[i] != "(" && r[i] != "+") mods.push_back(r[i++]);
            s.mods = join(mods);
            int64_t x = 0, y = 0;
            while (i < r.size() && r[i] == "(") { if (!read_pt(r, i, x, y)) { ++i; break; } s.pts.push_back({x, y}); }
            port().shapes.push_back(std::move(s));
            p.items.push_back("@S");
            continue;
        }
        if (k == "PLACED" || k == "FIXED" || k == "COVER") {
            PinPort& pp = port();
            pp.placed = true; pp.status = k; i += 2;
            if (i < r.size() && r[i] == "(") read_pt(r, i, pp.at.x, pp.at.y);
            if (i < r.size() && orient_code(r[i]) >= 0) pp.orient = orient_code(r[i++]);
            p.items.push_back("@P");
            continue;
        }
        if (k == "NET" && i + 2 < r.size()) p.net = r[i + 2];
        if (k == "DIRECTION" && i + 2 < r.size()) p.direction = r[i + 2];
        if (k == "USE" && i + 2 < r.size()) p.use = r[i + 2];
        if (k == "SPECIAL") p.special = true;
        p.items.push_back(take_clause(r, i));
    }
}

// tokens of one record: from '-' (current) to ';' (consumed, not included)
bool read_record(Lexer& lx, const std::string& first, Tokens& r) {
    r.clear(); r.push_back(first);
    std::string t;
    while (lx.next(t)) { if (t == ";") return true; r.push_back(t); }
    return false;
}
bool read_stmt(Lexer& lx, const std::string& first, Tokens& r) {
    r.clear(); r.push_back(first);
    std::string t;
    while (lx.next(t)) { r.push_back(t); if (t == ";") return true; }
    return false;
}

// ---- records parsed by worker threads (DefScan::threads > 1)
// The scanning thread only finds where each record ends (Lexer::scan_record) and collects the
// raw text of about kBatchBytes of records; a worker builds the Comp / Pin / Net objects of the
// batch; the scanning thread hands them to the callbacks in file order.
struct RecBatch {
    int kind = 0; bool special = false;
    size_t first = 0;                              // index of its first record
    std::string text;                              // the records, each from after its '-' through its ';'
    std::vector<size_t> ends;                      // end of each record in text
    std::vector<Comp> comps; std::vector<Pin> pins; std::vector<Net> nets;
    std::vector<std::pair<size_t, std::string>> warns;   // (record, warning), in order
    const DefScan* sc = nullptr;
    bool done = false;
};
constexpr size_t kBatchBytes = (size_t)1 << 18;

void parse_batch(RecBatch& b) {
    const size_t n = b.ends.size();
    if (b.kind == 0) b.comps.resize(n); else if (b.kind == 1) b.pins.resize(n); else b.nets.resize(n);
    Tokens r; std::string t;
    DefFile dl;
    const std::string dash = "-";
    size_t from = 0;
    for (size_t k = 0; k < n; ++k) {
        Lexer lx(b.text.data() + from, b.text.data() + b.ends[k]);
        from = b.ends[k];
        read_record(lx, dash, r);
        if (b.kind == 0) { parse_comp(r, b.comps[k], dl); if (b.sc->comp_prep) b.sc->comp_prep(b.comps[k], b.first + k); }
        else if (b.kind == 1) parse_pin(r, b.pins[k], dl);
        else { b.nets[k].special = b.special; parse_net(r, b.nets[k], dl); if (b.sc->net_prep) b.sc->net_prep(b.nets[k], b.first + k); }
        for (auto& w : dl.warnings) b.warns.emplace_back(k, std::move(w));
        dl.warnings.clear();
        if (r.size() > ((size_t)1 << 22)) Tokens().swap(r);
    }
    std::string().swap(b.text);
}

struct ParsePool {
    std::mutex m; std::condition_variable cv_work, cv_done;
    std::deque<std::pair<RecBatch*, bool>> work;   // (batch, true: delivered, to be destroyed)
    std::vector<std::thread> th;
    bool quit = false;
    explicit ParsePool(int n) {
        for (int i = 0; i < n; ++i) th.emplace_back([this] {
            for (;;) {
                RecBatch* b; bool destroy;
                { std::unique_lock<std::mutex> lk(m); cv_work.wait(lk, [&] { return quit || !work.empty(); });
                  if (work.empty()) return;
                  b = work.front().first; destroy = work.front().second; work.pop_front(); }
                if (destroy) { delete b; continue; }
                parse_batch(*b);
                { std::lock_guard<std::mutex> lk(m); b->done = true; }
                cv_done.notify_all();
            }
        });
    }
    ~ParsePool() {
        { std::lock_guard<std::mutex> lk(m); quit = true; }
        cv_work.notify_all();
        for (auto& t : th) t.join();
    }
    void submit(RecBatch* b) { { std::lock_guard<std::mutex> lk(m); work.push_back({b, false}); } cv_work.notify_one(); }
    // a delivered batch: its objects were allocated by a worker, a worker frees them
    void dispose(std::unique_ptr<RecBatch> b) { { std::lock_guard<std::mutex> lk(m); work.push_front({b.release(), true}); } cv_work.notify_one(); }
    // true when b is parsed; wait: block until it is
    bool ready(RecBatch* b, bool wait) {
        std::unique_lock<std::mutex> lk(m);
        if (!b->done && wait) cv_done.wait(lk, [&] { return b->done; });
        return b->done;
    }
};
} // namespace

bool scan_def(const std::string& path, DefFile& d, const DefScan& sc, std::string& err) {
    Src src;
    if (!src.open(path)) { err = "cannot open DEF " + path; return false; }
    Lexer lx(src);
    size_t n_comp = 0, n_pin = 0, n_net = 0;
    std::unique_ptr<ParsePool> pool;
    if (sc.threads > 1) pool.reset(new ParsePool(sc.threads));
    std::deque<std::unique_ptr<RecBatch>> inflight;
    std::unique_ptr<RecBatch> cur;
    const size_t max_inflight = 2 * (size_t)(sc.threads > 1 ? sc.threads : 1) + 2;
    // callbacks of the parsed batches at the head of the queue; wait: 0 none, 1 the head, 2 all
    auto deliver = [&](int wait) {
        while (!inflight.empty()) {
            RecBatch& b = *inflight.front();
            if (!pool->ready(&b, wait != 0)) return;
            if (wait == 1) wait = 0;
            size_t wi = 0;
            const size_t n = b.ends.size();
            for (size_t k = 0; k < n; ++k) {
                while (wi < b.warns.size() && b.warns[wi].first == k) d.warnings.push_back(std::move(b.warns[wi++].second));
                if (b.kind == 0) sc.comp(b.comps[k], b.first + k);
                else if (b.kind == 1) sc.pin(b.pins[k], b.first + k);
                else sc.net(b.nets[k], b.first + k);
            }
            pool->dispose(std::move(inflight.front()));
            inflight.pop_front();
        }
    };
    auto submit = [&]() {
        if (!cur) return;
        pool->submit(cur.get());
        inflight.push_back(std::move(cur));
        deliver(inflight.size() >= max_inflight ? 1 : 0);
    };
    static const std::set<std::string> generic = {"VIAS", "REGIONS", "GROUPS", "SCANCHAINS", "NONDEFAULTRULES", "STYLES",
                                                  "PINPROPERTIES", "BLOCKAGES", "FILLS", "SLOTS", "PROPERTYDEFINITIONS"};
    std::string t;
    Tokens r;
    while (lx.next(t)) {
        if (t == "COMPONENTS" || t == "PINS" || t == "NETS" || t == "SPECIALNETS") {
            DefItem it; it.kind = DefItem::SECTION; it.sec = t;
            read_stmt(lx, t, r); it.header = join(r);
            const bool special = (t == "SPECIALNETS");
            const int kind = (t == "COMPONENTS") ? 0 : (t == "PINS") ? 1 : 2;
            it.first = (int)(kind == 0 ? n_comp : kind == 1 ? n_pin : n_net);
            const bool want = kind == 0 ? (bool)sc.comp : kind == 1 ? (bool)sc.pin : (bool)sc.net;
            while (lx.next(t)) {
                if (t == "END") { lx.next(t); break; }
                if (t != "-") {
                    if (pool) { submit(); deliver(2); }          // warnings stay in file order
                    d.warnings.push_back(it.sec + ": stray token " + t); continue;
                }
                if (!want) {      // not asked for: counted, not built
                    if (!lx.skip_stmt()) break;
                } else if (pool) {
                    if (!cur) { cur.reset(new RecBatch); cur->sc = &sc; cur->kind = kind; cur->special = special; cur->first = kind == 0 ? n_comp : kind == 1 ? n_pin : n_net; }
                    lx.scan_record(cur->text);
                    cur->ends.push_back(cur->text.size());
                    if (cur->text.size() >= kBatchBytes) submit();
                } else {
                    read_record(lx, t, r);
                    if (kind == 0) { Comp c; parse_comp(r, c, d); if (sc.comp_prep) sc.comp_prep(c, n_comp); sc.comp(c, n_comp); }
                    else if (kind == 1) { Pin p; parse_pin(r, p, d); sc.pin(p, n_pin); }
                    else { Net n; n.special = special; parse_net(r, n, d); if (sc.net_prep) sc.net_prep(n, n_net); sc.net(n, n_net); }
                    if (r.size() > ((size_t)1 << 22)) {      // a power net of millions of tokens: give its memory back
                        Tokens().swap(r);
#ifdef __GLIBC__
                        malloc_trim(0);
#endif
                    }
                }
                ++(kind == 0 ? n_comp : kind == 1 ? n_pin : n_net);
                ++it.count;
            }
            if (pool) { submit(); deliver(2); }
            d.items.push_back(std::move(it));
            if (kind == 0 && sc.stop_after_components) { d.n_comps = n_comp; d.n_pins = n_pin; d.n_nets = n_net; return true; }
            continue;
        }
        if (generic.count(t)) {
            DefItem it; it.kind = DefItem::SECTION; it.sec = t;
            if (t == "PROPERTYDEFINITIONS") it.header = t;
            else { read_stmt(lx, t, r); it.header = join(r); }
            while (lx.next(t)) {
                if (t == "END") { std::string u; lx.peek(u); if (u == it.sec) { lx.next(u); break; } }
                if (it.sec == "PROPERTYDEFINITIONS") { read_stmt(lx, t, r); it.recs.push_back(join(r)); }
                else { read_record(lx, t, r); it.recs.push_back(join(r) + " ;"); }
            }
            d.items.push_back(std::move(it));
            continue;
        }
        DefItem it; it.kind = DefItem::STMT;
        if (t == "END") { std::string u; lx.next(u); it.text = "END " + u; d.items.push_back(std::move(it)); continue; }
        if (t == "BEGINEXT") {
            r.clear(); r.push_back(t);
            while (lx.next(t)) { r.push_back(t); if (t == "ENDEXT") break; }
            it.text = join(r); d.items.push_back(std::move(it)); continue;
        }
        read_stmt(lx, t, r);
        it.text = join(r);
        if (r[0] == "DESIGN" && r.size() >= 2) d.design = r[1];
        if (r[0] == "UNITS" && r.size() >= 4) d.units = to_i(r[3]);
        if (r[0] == "DIEAREA") {
            size_t i = 1; int64_t x = 0, y = 0;
            while (i < r.size() && r[i] == "(") { if (!read_pt(r, i, x, y)) break; d.die.push_back({x, y}); }
            d.has_die = d.die.size() >= 2;
        }
        d.items.push_back(std::move(it));
    }
    if (d.units <= 0) d.units = 100;   // DEF default when UNITS is absent
    d.n_comps = n_comp; d.n_pins = n_pin; d.n_nets = n_net;
    return true;
}

bool parse_def(const std::string& path, DefFile& d, std::string& err) {
    DefScan sc;
    sc.comp = [&](Comp& c, size_t) { d.comps.push_back(std::move(c)); };
    sc.pin = [&](Pin& p, size_t) { d.pins.push_back(std::move(p)); };
    sc.net = [&](Net& n, size_t) { d.nets.push_back(std::move(n)); };
    return scan_def(path, d, sc, err);
}

static Tokens record_tokens(const std::string& text) {
    Tokens r = tokenize(text);
    if (!r.empty() && r.back() == ";") r.pop_back();
    return r;
}
bool parse_comp_text(const std::string& text, Comp& c) { DefFile d; parse_comp(record_tokens(text), c, d); return d.warnings.empty(); }
bool parse_pin_text(const std::string& text, Pin& p) { DefFile d; parse_pin(record_tokens(text), p, d); return d.warnings.empty(); }
bool parse_net_text(const std::string& text, bool special, Net& n) { DefFile d; n.special = special; parse_net(record_tokens(text), n, d); return d.warnings.empty(); }
bool parse_seg_text(const std::string& text, bool special, WireSeg& s) {
    Tokens r = tokenize(text);
    bool is_new = !r.empty() && r[0] == "NEW";
    Tokens rr;
    if (is_new) { rr.push_back("ROUTED"); rr.insert(rr.end(), r.begin() + 1, r.end()); }
    else if (r.size() > 1 && r[0] == "+" && is_route_status(r[1], special)) rr.assign(r.begin() + 1, r.end());
    else { rr.push_back(""); rr.insert(rr.end(), r.begin(), r.end()); }
    Net n; n.special = special; DefFile d;
    size_t i = 0;
    if (rr.empty()) return false;
    parse_routing(rr, i, n, 0, d);
    if (n.segs.size() != 1) return false;
    s = n.segs[0];
    if (is_new) { s.is_new = true; s.status.clear(); }
    return d.warnings.empty();
}

// ------------------------------------------------------------------ DEF writer
namespace {
std::string pt_text(int64_t x, int64_t y) { return "( " + std::to_string(x) + " " + std::to_string(y) + " )"; }
std::string seg_body(const Net& n, const WireSeg& s) {
    std::string o;
    if (s.geo) {
        if (!s.shape.empty()) o += " + SHAPE " + s.shape;
        if (s.mask >= 0) o += " + MASK " + std::to_string(s.mask);   // 5.8: [+ SHAPE] [+ MASK] + POLYGON|RECT|VIA
        if (s.geo == 3) {
            o += " + VIA " + s.gvia;
            if (s.gorient >= 0) { o += ' '; o += orient_name(s.gorient); }
        } else {
            o += (s.geo == 1 ? " + POLYGON " : " + RECT ") + s.layer;
        }
        for (auto& q : s.gpts) o += " " + pt_text(q.x, q.y);
        return o;
    }
    o += " " + s.layer;
    if (n.special && s.width >= 0) o += " " + std::to_string(s.width);
    if (n.special) {
        if (!s.shape.empty()) o += " + SHAPE " + s.shape;
        if (s.style >= 0) o += " + STYLE " + std::to_string(s.style);
    } else {
        if (!s.taper.empty()) o += " " + s.taper;
        if (s.style >= 0) o += " STYLE " + std::to_string(s.style);
    }
    for (auto& e : s.el) {
        if (e.mask >= 0) o += " MASK " + std::to_string(e.mask);
        switch (e.k) {
        case EK::POINT:
        case EK::VIRTUAL:
            if (e.k == EK::VIRTUAL) o += " VIRTUAL";
            o += " ( ";
            o += e.star_x ? std::string("*") : std::to_string(e.x);
            o += ' ';
            o += e.star_y ? std::string("*") : std::to_string(e.y);
            if (e.has_ext) o += " " + std::to_string(e.ext);
            o += " )";
            break;
        case EK::RECT:
            o += " RECT ( " + std::to_string(e.r[0]) + " " + std::to_string(e.r[1]) + " " + std::to_string(e.r[2]) + " " + std::to_string(e.r[3]) + " )";
            break;
        case EK::VIA:
            o += " " + e.via;
            if (e.orient >= 0) { o += ' '; o += orient_name(e.orient); }
            if (e.has_do) o += " DO " + std::to_string(e.do_x) + " BY " + std::to_string(e.do_y) + " STEP " + std::to_string(e.step_x) + " " + std::to_string(e.step_y);
            break;
        }
    }
    return o;
}
} // namespace

std::string routing_text(const Net& n, size_t first, size_t count) {
    std::string o;
    for (size_t k = first; k < first + count && k < n.segs.size(); ++k) {
        const WireSeg& s = n.segs[k];
        if (k == first) {
            if (!s.status.empty()) { o += "+ " + s.status; if (!s.shield_net.empty()) o += " " + s.shield_net; }
            std::string b = seg_body(n, s);
            if (s.status.empty() && !b.empty() && b[0] == ' ') b.erase(0, 1);
            o += b;
        } else {
            o += "\n      NEW" + seg_body(n, s);
        }
    }
    return o;
}

bool write_def(const DefFile& d, const std::string& path, std::string& err) {
    FILE* fp = fopen(path.c_str(), "wb");
    if (!fp) { err = "cannot write " + path; return false; }
    std::string o;
    auto flush = [&]() { fwrite(o.data(), 1, o.size(), fp); o.clear(); };
    for (const DefItem& it : d.items) {
        if (it.kind == DefItem::STMT) { o += it.text; o += '\n'; continue; }
        if (!it.recs.empty() || (it.sec != "COMPONENTS" && it.sec != "PINS" && it.sec != "NETS" && it.sec != "SPECIALNETS")) {
            o += it.header; o += '\n';
            for (auto& rr : it.recs) { o += "    "; o += rr; o += '\n'; }
            o += "END " + it.sec + "\n";
            continue;
        }
        o += it.sec + " " + std::to_string(it.count) + " ;\n";
        for (int k = it.first; k < it.first + it.count; ++k) {
            if (it.sec == "COMPONENTS") {
                const Comp& c = d.comps[(size_t)k];
                o += "    - " + c.name + " " + c.macro;
                for (auto& s : c.items) {
                    if (s == "@PLACE") {
                        o += " + " + c.status;
                        if (c.has_loc) { o += " " + pt_text(c.at.x, c.at.y); o += ' '; o += orient_name(c.orient); }
                    } else { o += ' '; o += s; }
                }
                o += " ;\n";
            } else if (it.sec == "PINS") {
                const Pin& p = d.pins[(size_t)k];
                o += "    - " + p.name;
                int cur = -1; size_t shape = 0;
                for (auto& s : p.items) {
                    if (s == "@PORT") { ++cur; shape = 0; o += "\n      + PORT"; continue; }
                    if (s == "@S" || s == "@P") {
                        if (cur < 0) cur = 0;
                        const PinPort& pp = p.ports[(size_t)cur];
                        if (s == "@P") { o += "\n        + " + pp.status + " " + pt_text(pp.at.x, pp.at.y) + " " + orient_name(pp.orient); continue; }
                        const PinShape& sh = pp.shapes[shape++];
                        o += sh.kind == 0 ? "\n        + LAYER " : sh.kind == 1 ? "\n        + POLYGON " : "\n        + VIA ";
                        o += sh.name;
                        if (!sh.mods.empty()) { o += ' '; o += sh.mods; }
                        for (auto& q : sh.pts) o += " " + pt_text(q.x, q.y);
                        continue;
                    }
                    o += " "; o += s;
                }
                o += " ;\n";
            } else {
                const Net& n = d.nets[(size_t)k];
                o += "    - " + n.name;
                for (auto& c : n.conns) { o += ' '; o += c; }
                // routing clauses in order
                size_t seg = 0;
                for (auto& s : n.items) {
                    if (s == "@R") {
                        size_t cl = seg < n.segs.size() ? (size_t)n.segs[seg].clause : 0, cnt = 0;
                        while (seg + cnt < n.segs.size() && (size_t)n.segs[seg + cnt].clause == cl) ++cnt;
                        o += "\n      " + routing_text(n, seg, cnt);
                        seg += cnt;
                    } else { o += "\n      "; o += s; }
                }
                o += " ;\n";
            }
            if (o.size() > (1u << 20)) flush();
        }
        o += "END " + it.sec + "\n";
    }
    flush();
    if (fclose(fp) != 0) { err = "write error on " + path; return false; }
    return true;
}

// ------------------------------------------------------------------ LEF
namespace {
// Top-level LEF statements; blocks end at "END <name>". MACRO blocks track nested PIN / PORT /
// OBS / DENSITY so that a pin named like its macro does not end the macro.
bool split_lef(Lexer& lx, std::vector<std::string>& items, std::vector<std::string>& kinds) {
    static const std::set<std::string> named_blocks = {"LAYER", "VIA", "VIARULE", "NONDEFAULTRULE", "SITE", "MACRO", "ARRAY", "IRDROP", "NOISETABLE", "CORRECTIONTABLE"};
    static const std::set<std::string> kw_blocks = {"UNITS", "PROPERTYDEFINITIONS", "SPACING", "DIELECTRIC", "MINFEATURE"};
    std::string t, u;
    Tokens r;
    while (lx.next(t)) {
        r.clear(); r.push_back(t);
        if (t == "END") { if (lx.next(u)) r.push_back(u); items.push_back(join(r)); kinds.push_back("END"); continue; }
        if (t == "BEGINEXT") { while (lx.next(u)) { r.push_back(u); if (u == "ENDEXT") break; } items.push_back(join(r)); kinds.push_back(t); continue; }
        if (named_blocks.count(t)) {
            std::string name; lx.next(name); r.push_back(name);
            if (t == "MACRO") {
                std::vector<std::string> st;
                while (lx.next(u)) {
                    r.push_back(u);
                    if (u == "PIN") { std::string pn; lx.next(pn); r.push_back(pn); st.push_back("PIN:" + pn); continue; }
                    if (u == "PORT" || u == "OBS" || u == "DENSITY" || u == "TIMING") {
                        // PORT/OBS/DENSITY start a block only when followed by a statement, not ';'
                        std::string nx; lx.peek(nx);
                        if (nx != ";") st.push_back(u);
                        continue;
                    }
                    if (u == "END") {
                        std::string nx; lx.peek(nx);
                        if (!st.empty() && (st.back() == "PORT" || st.back() == "OBS" || st.back() == "DENSITY")) { st.pop_back(); continue; }
                        if (!st.empty() && st.back() == "TIMING") { if (nx == "TIMING") { lx.next(nx); r.push_back(nx); } st.pop_back(); continue; }
                        if (!st.empty() && st.back() == "PIN:" + nx) { lx.next(nx); r.push_back(nx); st.pop_back(); continue; }
                        if (nx == name) { lx.next(nx); r.push_back(nx); break; }
                        continue;
                    }
                }
            } else {
                while (lx.next(u)) {
                    r.push_back(u);
                    if (u == "END") { std::string nx; lx.peek(nx); if (nx == name) { lx.next(nx); r.push_back(nx); break; } }
                }
            }
            items.push_back(join(r)); kinds.push_back(t);
            continue;
        }
        if (kw_blocks.count(t)) {
            // SPACING as a block (old LEF) vs a statement: a statement would end with ';' early
            while (lx.next(u)) {
                r.push_back(u);
                if (u == "END") { std::string nx; lx.peek(nx); if (nx == t) { lx.next(nx); r.push_back(nx); break; } }
            }
            items.push_back(join(r)); kinds.push_back(t);
            continue;
        }
        while (lx.next(u)) { r.push_back(u); if (u == ";") break; }
        items.push_back(join(r)); kinds.push_back(t);
    }
    return true;
}

double to_d(const std::string& s) { return strtod(s.c_str(), nullptr); }

// statements of a block body: token ranges ending at ';' (sub-block headers are separate)
void extract_lef(const std::string& kind, const Tokens& r, Lef& lef) {
    if (kind == "UNITS") {
        for (size_t i = 0; i + 2 < r.size(); ++i) if (r[i] == "DATABASE" && r[i + 1] == "MICRONS") lef.dbu = to_d(r[i + 2]);
        return;
    }
    if (kind == "LAYER" && r.size() >= 2) {
        LefLayer L; L.name = r[1];
        // statement starts: token after ';' or the header
        size_t i = 2;
        while (i < r.size()) {
            size_t j = i; while (j < r.size() && r[j] != ";") ++j;
            if (j > i) {
                const std::string& k = r[i];
                if (k == "TYPE" && i + 1 < j) L.type = r[i + 1];
                else if (k == "WIDTH" && i + 1 < j && L.width == 0) L.width = to_d(r[i + 1]);
                else if (k == "WIREEXTENSION" && i + 1 < j) L.wireext = to_d(r[i + 1]);
            }
            i = j + 1;
        }
        if (!lef.layers.count(L.name)) lef.layer_order.push_back(L.name);
        lef.layers[L.name] = L;
        return;
    }
    if (kind == "VIA" && r.size() >= 2) {
        LefVia v; v.name = r[1];
        std::string cur;
        size_t i = 2;
        while (i < r.size()) {
            size_t j = i; while (j < r.size() && r[j] != ";") ++j;
            if (j > i) {
                const std::string& k = r[i];
                size_t a = i + 1;
                if (k == "DEFAULT" || k == "GENERATED") { ++i; continue; }
                if (k == "LAYER" && a < j) cur = r[a];
                else if (k == "RECT" || k == "POLYGON") {
                    if (a + 1 < j && r[a] == "MASK") a += 2;
                    LefViaShape s; s.layer = cur; s.kind = (k == "RECT") ? 0 : 1;
                    for (size_t q = a; q < j; ++q) if (r[q] != "(" && r[q] != ")") s.v.push_back(to_d(r[q]));
                    v.shapes.push_back(s);
                } else if (k == "VIARULE" && a < j) { v.generated = true; v.rule = r[a]; }
                else if (k == "CUTSIZE" && a + 1 < j) { v.csx = to_d(r[a]); v.csy = to_d(r[a + 1]); }
                else if (k == "LAYERS" && a + 2 < j) { v.bot = r[a]; v.cut = r[a + 1]; v.top = r[a + 2]; }
                else if (k == "CUTSPACING" && a + 1 < j) { v.spx = to_d(r[a]); v.spy = to_d(r[a + 1]); }
                else if (k == "ENCLOSURE" && a + 3 < j) { v.ebx = to_d(r[a]); v.eby = to_d(r[a + 1]); v.etx = to_d(r[a + 2]); v.ety = to_d(r[a + 3]); }
                else if (k == "ROWCOL" && a + 1 < j) { v.rows = (int)to_d(r[a]); v.cols = (int)to_d(r[a + 1]); }
                else if (k == "ORIGIN" && a + 1 < j) { v.ox = to_d(r[a]); v.oy = to_d(r[a + 1]); }
                else if (k == "OFFSET" && a + 3 < j) { v.obx = to_d(r[a]); v.oby = to_d(r[a + 1]); v.otx = to_d(r[a + 2]); v.oty = to_d(r[a + 3]); }
            }
            i = j + 1;
        }
        lef.vias[v.name] = v;
        return;
    }
    if (kind == "NONDEFAULTRULE" && r.size() >= 2) {
        auto& m = lef.ndr_width[r[1]];
        for (size_t i = 2; i + 3 < r.size(); ++i)
            if (r[i] == "LAYER") {
                std::string ln = r[i + 1];
                for (size_t j = i + 2; j + 1 < r.size() && !(r[j] == "END" && r[j + 1] == ln); ++j)
                    if (r[j] == "WIDTH") { m[ln] = to_d(r[j + 1]); break; }
            }
        return;
    }
    if (kind == "MACRO" && r.size() >= 2) {
        LefMacro m; m.name = r[1];
        std::string cur;
        int pin = -1;
        bool obs = false;
        size_t i = 2;
        while (i < r.size()) {
            const std::string& k = r[i];
            if (k == "PIN" && i + 1 < r.size()) { m.pins.push_back(r[i + 1]); m.pin_dir.push_back(""); m.pin_use.push_back(""); pin = (int)m.pins.size() - 1; obs = false; i += 2; continue; }
            if (k == "OBS") { obs = true; pin = -1; i += 1; continue; }
            if (k == "PORT") { i += 1; continue; }
            if (k == "END") {
                if (i + 1 < r.size() && pin >= 0 && r[i + 1] == m.pins[(size_t)pin]) { pin = -1; i += 2; continue; }
                if (obs) obs = false;
                i += 1; continue;
            }
            size_t j = i; while (j < r.size() && r[j] != ";") ++j;
            size_t a = i + 1;
            if (k == "SIZE" && a + 2 < j) { m.w = to_d(r[a]); m.h = to_d(r[a + 2]); m.has_size = true; }
            else if (k == "ORIGIN" && a + 1 < j) { m.ox = to_d(r[a]); m.oy = to_d(r[a + 1]); }
            else if (k == "DIRECTION" && pin >= 0 && a < j) m.pin_dir[(size_t)pin] = r[a];
            else if (k == "USE" && pin >= 0 && a < j) m.pin_use[(size_t)pin] = r[a];
            else if (k == "LAYER" && a < j) cur = r[a];
            else if ((k == "RECT" || k == "POLYGON") && (pin >= 0 || obs)) {
                if (a + 1 < j && r[a] == "MASK") a += 2;
                if (a < j && r[a] == "ITERATE") { i = j + 1; continue; }
                LefRect s; s.layer = cur; s.kind = (k == "RECT") ? 0 : 1; s.pin = pin;
                for (size_t q = a; q < j; ++q) if (r[q] != "(" && r[q] != ")") s.v.push_back(to_d(r[q]));
                m.shapes.push_back(s);
            }
            i = j + 1;
        }
        lef.macros[m.name] = std::move(m);
        return;
    }
}
} // namespace

bool parse_lef_items(const std::vector<std::string>& items, Lef& lef, std::string& err) {
    (void)err;
    LefFile lf;
    for (auto& s : items) {
        Tokens r = tokenize(s);
        if (r.empty()) continue;
        lf.items.push_back(s); lf.kinds.push_back(r[0]);
        extract_lef(r[0], r, lef);
        if (r[0] == "MACRO" && r.size() >= 2) lef.macros[r[1]].item = (int)lf.items.size() - 1;
    }
    lef.files.push_back(std::move(lf));
    return true;
}

bool parse_lef(const std::string& path, Lef& lef, std::string& err) {
    std::string buf;
    if (!read_all(path, buf)) { err = "cannot open LEF " + path; return false; }
    Lexer lx(buf);
    LefFile lf; lf.path = path;
    split_lef(lx, lf.items, lf.kinds);
    for (size_t k = 0; k < lf.items.size(); ++k) {
        Tokens r = tokenize(lf.items[k]);
        extract_lef(lf.kinds[k], r, lef);
        if (lf.kinds[k] == "MACRO" && r.size() >= 2) lef.macros[r[1]].item = (int)k;
    }
    lef.files.push_back(std::move(lf));
    return true;
}

bool write_lef(const LefFile& f, const std::string& path, std::string& err) {
    FILE* fp = fopen(path.c_str(), "wb");
    if (!fp) { err = "cannot write " + path; return false; }
    std::string o;
    for (size_t k = 0; k < f.items.size(); ++k) {
        Tokens r = tokenize(f.items[k]);
        if (r.empty()) continue;
        std::vector<std::string> st;          // names expected after END ("" = bare END)
        bool bol = true;
        auto nl = [&]() { if (!bol) { o += '\n'; bol = true; } };
        auto put = [&](const std::string& t) {
            if (bol) { o.append(2 * st.size(), ' '); bol = false; } else o += ' ';
            o += t;
        };
        const std::string kind = r[0];
        const bool named = kind == "LAYER" || kind == "VIA" || kind == "VIARULE" || kind == "NONDEFAULTRULE" || kind == "SITE" ||
                           kind == "MACRO" || kind == "ARRAY" || kind == "IRDROP" || kind == "NOISETABLE" || kind == "CORRECTIONTABLE";
        const bool kwblock = kind == "UNITS" || kind == "PROPERTYDEFINITIONS" || kind == "SPACING" || kind == "DIELECTRIC" || kind == "MINFEATURE";
        size_t i = 0;
        if (named && r.size() >= 2) {
            put(r[0]); put(r[1]); i = 2;
            while (i < r.size() && (r[i] == "DEFAULT" || r[i] == "GENERATE")) put(r[i++]);
            nl(); st.push_back(r[1]);
        } else if (kwblock && (r.size() < 2 || r[1] != ";") && r.back() == kind) {
            put(r[0]); i = 1; nl(); st.push_back(kind);
        }
        for (; i < r.size(); ++i) {
            const std::string& t = r[i];
            if (t == "END" && !st.empty()) {
                nl();
                std::string want = st.back(); st.pop_back();
                put(t);
                if (!want.empty() && i + 1 < r.size() && r[i + 1] == want) put(r[++i]);
                nl();
                continue;
            }
            put(t);
            if (t == ";") { nl(); continue; }
            if (kind == "MACRO" && st.size() == 1 && t == "PIN" && i + 1 < r.size()) { put(r[++i]); nl(); st.push_back(r[i]); continue; }
            if (kind == "MACRO" && (t == "PORT" || t == "OBS" || t == "DENSITY") && i + 1 < r.size() && r[i + 1] != ";" &&
                (i == 0 || r[i - 1] == ";" || r[i - 1] == "END" || st.size() >= 1)) {
                if (i > 0 && r[i - 1] != ";" && r[i - 1] != r[i - 1]) {}
                nl(); st.push_back(""); continue;
            }
            if (kind == "NONDEFAULTRULE" && t == "LAYER" && i + 2 < r.size() && r[i + 2] != ";") { put(r[++i]); nl(); st.push_back(r[i]); continue; }
        }
        nl();
        if (named || kwblock) o += '\n';
    }
    fwrite(o.data(), 1, o.size(), fp);
    if (fclose(fp) != 0) { err = "write error on " + path; return false; }
    return true;
}

} // namespace ldm
