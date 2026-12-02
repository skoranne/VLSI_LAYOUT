// File   : dxf_model.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Lossless ASCII DXF model (dxf_model.hpp).
#include "dxf_model.hpp"
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace dxfm {

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' || s[a] == '\n')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r' || s[b - 1] == '\n')) --b;
    return s.substr(a, b - a);
}

std::vector<std::pair<int, std::string>> File::pairs(size_t lo, size_t hi) const {
    std::vector<std::pair<int, std::string>> v;
    v.reserve(hi > lo ? hi - lo : 0);
    for (size_t i = lo; i < hi && i < p.size(); ++i) v.push_back({p[i].code, p[i].val});
    return v;
}

namespace {

bool is0(const File& F, size_t i, const char* v) { return i < F.p.size() && F.p[i].code == 0 && trim(F.p[i].val) == v; }
// end of the record starting at i: the next pair with code 0
size_t rec_end(const File& F, size_t i, size_t hi) {
    ++i;
    while (i < hi && F.p[i].code != 0) ++i;
    return i;
}

// entities of [i, hi) until a (0, stop) record; i is left at that record
void entities(const File& F, size_t& i, size_t hi, const char* stop, std::vector<Entity>& out) {
    while (i < hi && !is0(F, i, stop)) {
        Entity e;
        e.lo = i;
        e.type = trim(F.p[i].val);
        size_t j = rec_end(F, i, hi);
        for (size_t k = i + 1; k < j; ++k)
            if (F.p[k].code == 67 && trim(F.p[k].val) == "1") e.paper = true;
        auto follow = [&](const char* sub) {
            bool any = false;
            while (j < hi && is0(F, j, sub)) { j = rec_end(F, j, hi); any = true; }
            return any;
        };
        if (e.type == "POLYLINE") {
            follow("VERTEX");
            if (is0(F, j, "SEQEND")) j = rec_end(F, j, hi);
        } else if (e.type == "INSERT") {
            bool a = follow("ATTRIB");
            if (a && is0(F, j, "SEQEND")) j = rec_end(F, j, hi);
        }
        e.hi = j;
        out.push_back(std::move(e));
        i = j;
    }
}

bool parse_blocks(const File& F, Section& S) {
    size_t i = S.head_hi, hi = S.foot_lo;
    while (i < hi) {
        if (!is0(F, i, "BLOCK")) return false;
        Block b;
        b.hlo = i; b.hhi = rec_end(F, i, hi);
        for (size_t k = b.hlo + 1; k < b.hhi; ++k) {
            const Pair& q = F.p[k];
            if (q.code == 2 || (q.code == 3 && b.name.empty())) b.name = trim(q.val);
            else if (q.code == 10) b.bx = std::strtod(q.val.c_str(), nullptr);
            else if (q.code == 20) b.by = std::strtod(q.val.c_str(), nullptr);
        }
        i = b.hhi;
        entities(F, i, hi, "ENDBLK", b.ents);
        b.elo = b.ehi = i;
        if (is0(F, i, "ENDBLK")) { b.ehi = rec_end(F, i, hi); i = b.ehi; }
        S.blocks.push_back(std::move(b));
    }
    return true;
}

}  // namespace

bool load_bytes(std::string bytes, File& F, std::string& err) {
    F = File();
    F.bytes = std::move(bytes);
    const std::string& s = F.bytes;
    if (s.compare(0, 18, "AutoCAD Binary DXF") == 0) {
        F.binary = true;
        err = "binary DXF is not supported (save as ASCII DXF)";
        return false;
    }
    // ---- pairs: (code line, value line), byte ranges kept
    size_t pos = 0, n = s.size(), line = 1;
    while (pos < n) {
        size_t e1 = s.find('\n', pos);
        if (e1 == std::string::npos) break;          // incomplete pair: tail
        size_t e2 = s.find('\n', e1 + 1);
        if (e2 == std::string::npos && e1 + 1 >= n) break;
        std::string c = s.substr(pos, e1 - pos);
        if (F.p.empty() && c.compare(0, 3, "\xEF\xBB\xBF") == 0) c = c.substr(3);   // UTF-8 BOM
        c = trim(c);
        char* endp = nullptr;
        long code = std::strtol(c.c_str(), &endp, 10);
        if (c.empty() || *endp != 0) {
            err = "line " + std::to_string(line) + ": group code expected, found '" + c.substr(0, 40) + "'";
            return false;
        }
        Pair q;
        q.code = (int)code;
        q.off = pos;
        size_t vend = (e2 == std::string::npos) ? n : e2;
        q.val = s.substr(e1 + 1, vend - e1 - 1);
        if (!q.val.empty() && q.val.back() == '\r') q.val.pop_back();
        F.p.push_back(std::move(q));
        pos = (e2 == std::string::npos) ? n : e2 + 1;
        line += 2;
        if (F.p.back().code == 0 && trim(F.p.back().val) == "EOF") break;   // anything after EOF is tail
    }
    F.end = pos;
    // ---- top-level items
    size_t i = 0, np = F.p.size();
    while (i < np) {
        if (is0(F, i, "SECTION")) {
            Section S;
            S.lo = i;
            S.head_hi = rec_end(F, i, np);
            for (size_t k = i + 1; k < S.head_hi; ++k)
                if (F.p[k].code == 2) { S.name = trim(F.p[k].val); break; }
            size_t j = S.head_hi;
            while (j < np && !is0(F, j, "ENDSEC") && !is0(F, j, "SECTION") && !is0(F, j, "EOF")) j = rec_end(F, j, np);
            S.foot_lo = j;
            S.hi = is0(F, j, "ENDSEC") ? rec_end(F, j, np) : j;
            if (S.name == "BLOCKS") {
                S.kind = Section::BLOCKS;
                if (!parse_blocks(F, S)) { S.kind = Section::GENERIC; S.blocks.clear(); }
            } else if (S.name == "ENTITIES") {
                S.kind = Section::ENTITIES;
                size_t k = S.head_hi;
                entities(F, k, S.foot_lo, "ENDSEC", S.ents);
            }
            Item it;
            it.kind = Item::SECTION; it.lo = S.lo; it.hi = S.hi; it.sec = (int)F.secs.size();
            F.secs.push_back(std::move(S));
            F.items.push_back(it);
            i = it.hi;
        } else {
            if (F.items.empty() || F.items.back().kind != Item::RAW) {
                Item it;
                it.kind = Item::RAW; it.lo = i; it.hi = i;
                F.items.push_back(it);
            }
            F.items.back().hi = rec_end(F, i, np);
            // a loose run stops at the next SECTION
            i = F.items.back().hi;
        }
    }
    return true;
}

bool load(const std::string& path, File& F, std::string& err) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { err = "cannot open " + path; return false; }
    std::ostringstream ss;
    ss << f.rdbuf();
    return load_bytes(ss.str(), F, err);
}

}  // namespace dxfm
