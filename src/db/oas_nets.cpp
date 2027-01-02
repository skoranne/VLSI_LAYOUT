// File   : oas_nets.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Fast, low-memory net list and net-shape extraction from a DEF2OASIS data lake.
//          Uses a prefix-compressed RadixTrie (str_table.hpp) for net names (eliminating duplicate
//          std::string / std::unordered_map allocations across hundreds of thousands of nets) and
//          streams only the top cell via strict S_CELL_OFFSET when available (constant ~8 MB CBLOCK
//          scratch instead of full-file LDB_OPEN_PROPERTY loads).
#include "oas_nets.hpp"
#include "ldb_guard.hpp"
#include "def_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include "oasis_codec.hpp"
#include "fracture.hpp"
#include "multigon.hpp"
#include "str_table.hpp"

#include <zlib.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

using oasis_codec::Reader;
using oasis_codec::ParseError;
using oasis_codec::Repetition;
using oasis_codec::read_repetition;
using oasis_codec::read_point_list;
using ldbgeom::Pt;
using ldbgeom::Rect;

struct CellBBox {
    int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0;
    bool valid = false;
};

struct ViaLocalBox {
    int32_t layer = 0, dt = 0;
    int64_t x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

struct CachedOwnBox {
    int32_t net_idx = -1;
    int32_t layer = 0, dt = 0;
    int32_t x1 = 0, y1 = 0, x2 = 0, y2 = 0;
};

struct CachedViaInst {
    int32_t  net_idx = -1;
    uint32_t cell_ref = UINT32_MAX;
    int32_t  px = 0, py = 0;
    int8_t   rot90 = 0;
    uint8_t  mir = 0;
};

struct NetRec {
    uint32_t name_id = 0;   // node id in G.str_trie
    uint32_t use_id = 0;    // node id in G.str_trie (0 = "")
    uint32_t ps_ref = UINT32_MAX; // PROPSTRING refnum in strict OASIS (UINT32_MAX = inline/unknown)
    int32_t  id = -1;       // DEF net#
    int32_t  nconn = 0;
    int32_t  flags = 0;     // 1 special, 2 clock, 4 power, 8 ground, 16 critical
};

struct Store {
    ldbstr::RadixTrie str_trie;         // prefix-compressed net names and use strings
    ldbstr::RadixTrie upper_trie;       // prefix-compressed upper-cased net names for case-insensitive dedup/lookup
    std::vector<int32_t> upper_to_idx;  // upper_trie node id -> index in nets (-1 = none)
    std::vector<NetRec> nets;
    int32_t cat_counts[6] = {0, 0, 0, 0, 0, 0}; // [signal, clock, power, ground, special_other, critical]

    // Fast single-pass geometry stream state cached from strict oas_nets_open
    std::string open_path;
    std::string top_name;
    int64_t top_offset = -1;
    uint64_t first_geom_off = 0;
    bool first_geom_relative = false;
    uint64_t pn_defnet = UINT64_MAX;
    uint64_t pn_defpin = UINT64_MAX;
    std::unordered_map<int64_t, int32_t> pin_to_net_idx; // DEF pin# -> index in nets
    std::vector<CellBBox> cell_bboxes;
    std::vector<std::vector<ViaLocalBox>> via_cell_boxes; // per-cell local layer boxes for VIA_* cells

    // Cached non-signal shapes ((flags & 31) != 0: power, ground, clock, special, critical)
    bool nonsig_loaded = false;
    std::string nonsig_path;
    std::vector<CachedOwnBox> nonsig_own;
    std::vector<CachedViaInst> nonsig_vias;

    // Per-viewer-layer filtered boxes (packed x1, y1, x2, y2 int32 quadruples per slot)
    std::vector<std::vector<int32_t>> layer_boxes;

    // 5 GPU highlight quad buckets (8 int32 coords per box): 0=sig/spec, 1=clk, 2=pwr, 3=gnd, 4=crit
    std::vector<int32_t> hl_quads[5];

    std::string err;

    void clear_highlights() {
        for (int b = 0; b < 5; ++b) std::vector<int32_t>().swap(hl_quads[b]);
    }

    void clear_layer_boxes() {
        std::vector<std::vector<int32_t>>().swap(layer_boxes);
    }

    void clear_nonsig_cache() {
        nonsig_loaded = false;
        nonsig_path.clear();
        std::vector<CachedOwnBox>().swap(nonsig_own);
        std::vector<CachedViaInst>().swap(nonsig_vias);
    }

    size_t extra_cache_bytes() const {
        size_t b = nonsig_own.capacity() * sizeof(CachedOwnBox) +
                   nonsig_vias.capacity() * sizeof(CachedViaInst);
        for (const auto& lb : layer_boxes) b += lb.capacity() * sizeof(int32_t);
        for (const auto& vb : via_cell_boxes) b += vb.capacity() * sizeof(ViaLocalBox);
        return b;
    }

    void recompute_categories() {
        for (int k = 0; k < 6; ++k) cat_counts[k] = 0;
        for (const auto& r : nets) {
            const int32_t f = r.flags;
            if (f & 16) ++cat_counts[5];
            if (f & 4) ++cat_counts[2];
            else if (f & 8) ++cat_counts[3];
            else if (f & 2) ++cat_counts[1];
            else if (f & 1) ++cat_counts[4];
            else ++cat_counts[0];
        }
    }

    void clear() {
        str_trie.clear();
        upper_trie.clear();
        std::vector<int32_t>().swap(upper_to_idx);
        std::vector<NetRec>().swap(nets);
        for (int k = 0; k < 6; ++k) cat_counts[k] = 0;
        open_path.clear();
        top_name.clear();
        top_offset = -1;
        first_geom_off = 0;
        first_geom_relative = false;
        pn_defnet = UINT64_MAX;
        pn_defpin = UINT64_MAX;
        pin_to_net_idx.clear();
        std::vector<CellBBox>().swap(cell_bboxes);
        std::vector<std::vector<ViaLocalBox>>().swap(via_cell_boxes);
        clear_nonsig_cache();
        clear_layer_boxes();
        clear_highlights();
        err.clear();
    }
};

Store G;

static inline bool eq_ci(std::string_view a, std::string_view b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (std::toupper((unsigned char)a[i]) != std::toupper((unsigned char)b[i])) return false;
    return true;
}
static inline bool starts_ci(std::string_view s, std::string_view pfx) {
    return s.size() >= pfx.size() && eq_ci(s.substr(0, pfx.size()), pfx);
}
static inline bool ends_ci(std::string_view s, std::string_view sfx) {
    return s.size() >= sfx.size() && eq_ci(s.substr(s.size() - sfx.size()), sfx);
}

// Zero-allocation check on a DEF connection string "( <inst> <pin> )" for clock pins / CTS buffers.
static bool is_clock_conn_sv(std::string_view sv) {
    while (!sv.empty() && (unsigned char)sv.front() <= ' ') sv.remove_prefix(1);
    while (!sv.empty() && (unsigned char)sv.back()  <= ' ') sv.remove_suffix(1);
    if (sv.size() < 7 || sv.front() != '(' || sv.back() != ')') return false;
    sv.remove_prefix(1);
    sv.remove_suffix(1);
    while (!sv.empty() && (unsigned char)sv.front() <= ' ') sv.remove_prefix(1);
    size_t sp1 = 0;
    while (sp1 < sv.size() && (unsigned char)sv[sp1] > ' ') ++sp1;
    if (sp1 == 0 || sp1 >= sv.size()) return false;
    std::string_view inst = sv.substr(0, sp1);
    sv.remove_prefix(sp1);
    while (!sv.empty() && (unsigned char)sv.front() <= ' ') sv.remove_prefix(1);
    size_t sp2 = 0;
    while (sp2 < sv.size() && (unsigned char)sv[sp2] > ' ') ++sp2;
    if (sp2 == 0) return false;
    std::string_view pin = sv.substr(0, sp2);

    if (eq_ci(inst, "PIN")) {
        return eq_ci(pin, "CLK") || eq_ci(pin, "CLOCK") || eq_ci(pin, "GCLK") ||
               eq_ci(pin, "HCLK") || eq_ci(pin, "PCLK") || eq_ci(pin, "ACLK") ||
               eq_ci(pin, "SCLK") || eq_ci(pin, "MCLK") || starts_ci(pin, "CLK_") || ends_ci(pin, "_CLK");
    }
    if (eq_ci(pin, "CLK") || eq_ci(pin, "CLK_N") || eq_ci(pin, "CLKN") ||
        eq_ci(pin, "GCLK") || eq_ci(pin, "CK") || eq_ci(pin, "CKN") ||
        eq_ci(pin, "CP") || eq_ci(pin, "CPN") || eq_ci(pin, "CLK0") || eq_ci(pin, "CLK1"))
        return true;
    if (starts_ci(inst, "CTS_CLK") || starts_ci(inst, "CLKBUF_") || starts_ci(inst, "CLKINV_"))
        return true;
    return false;
}

static void refine_inferred_use(bool special, std::string_view net_name, bool has_clk_conn,
                                std::string& use_io, int32_t& flags_io) {
    // Never override explicit non-SIGNAL USE (POWER, GROUND, CLOCK, RESET, SCAN, TIEOFF, ANALOG)
    if (!use_io.empty() && use_io != "SIGNAL") return;
    if (special && !(flags_io & (4 | 8))) {
        if (starts_ci(net_name, "VDD") || starts_ci(net_name, "VPWR") || starts_ci(net_name, "VCC")) {
            use_io = "POWER"; flags_io |= 4; return;
        }
        if (starts_ci(net_name, "VSS") || starts_ci(net_name, "VGND") || eq_ci(net_name, "GND")) {
            use_io = "GROUND"; flags_io |= 8; return;
        }
    }
    if (!(flags_io & (4 | 8))) {
        if (has_clk_conn || eq_ci(net_name, "CLK") || eq_ci(net_name, "CLOCK") || eq_ci(net_name, "GCLK") ||
            starts_ci(net_name, "CLK_CTS_") || starts_ci(net_name, "CTS_CLK") || ends_ci(net_name, "_CLK_NET")) {
            use_io = "CLOCK";
            flags_io |= 2;
        }
    }
}

static void to_upper_buf(std::string_view s, std::string& out) {
    out.resize(s.size());
    for (size_t i = 0; i < s.size(); ++i) out[i] = (char)std::toupper((unsigned char)s[i]);
}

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

static void classify_items(bool special, const std::vector<std::string>& items, std::string& use_out, int32_t& flags_out) {
    use_out.clear();
    for (const auto& it : items) {
        if (it.find("USE") == std::string::npos && it.find("use") == std::string::npos &&
            it.find("Use") == std::string::npos) continue;
        auto t = toks(it);
        for (size_t i = 0; i + 2 < t.size(); ++i) {
            if (t[i] == "+" && up(t[i + 1]) == "USE") use_out = up(t[i + 2]);
        }
        for (size_t i = 0; i + 1 < t.size(); ++i) {
            if (up(t[i]) == "USE") use_out = up(t[i + 1]);
        }
    }
    flags_out = special ? 1 : 0;
    if (use_out == "CLOCK")  flags_out |= 2;
    if (use_out == "POWER")  flags_out |= 4;
    if (use_out == "GROUND") flags_out |= 8;
}

static int64_t as_i64(const std::string& s) { return (int64_t)strtoll(s.c_str(), nullptr, 10); }

static void add_net_rec(std::string_view name_sv, std::string_view use_sv, int32_t flags, int64_t id,
                        int32_t nconn, std::string& up_scratch, uint32_t ps_ref = UINT32_MAX) {
    if (name_sv.empty()) return;
    to_upper_buf(name_sv, up_scratch);
    const uint32_t uid = G.upper_trie.intern(up_scratch);
    if (uid < G.upper_to_idx.size() && G.upper_to_idx[uid] >= 0) {
        NetRec& o = G.nets[(size_t)G.upper_to_idx[uid]];
        o.flags |= flags;
        if ((o.use_id == 0 || (flags & (2 | 4 | 8))) && !use_sv.empty())
            o.use_id = G.str_trie.intern(use_sv);
        if (o.nconn == 0) o.nconn = nconn;
        if (o.ps_ref == UINT32_MAX && ps_ref != UINT32_MAX) o.ps_ref = ps_ref;
        return;
    }
    if (uid >= G.upper_to_idx.size()) G.upper_to_idx.resize((size_t)uid + 1, -1);
    G.upper_to_idx[uid] = (int32_t)G.nets.size();
    NetRec r;
    r.name_id = G.str_trie.intern(name_sv);
    r.use_id  = use_sv.empty() ? 0 : G.str_trie.intern(use_sv);
    r.ps_ref  = ps_ref;
    r.id      = (int32_t)id;
    r.nconn   = nconn;
    r.flags   = flags;
    G.nets.push_back(r);
}

static void mark_from_text(const std::string& text) {
    std::istringstream is(text);
    std::string line, up_s;
    while (std::getline(is, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::string s = trim(line);
        if (s.empty() || s[0] == '#') continue;
        auto comma = s.find(',');
        std::string name = trim(comma == std::string::npos ? s : s.substr(0, comma));
        if (name.empty()) continue;
        to_upper_buf(name, up_s);
        if (up_s == "NET" || up_s == "NET_NAME" || up_s == "NAME") continue;
        const int64_t uid = G.upper_trie.find_id(up_s);
        if (uid >= 0 && (size_t)uid < G.upper_to_idx.size() && G.upper_to_idx[(size_t)uid] >= 0) {
            G.nets[(size_t)G.upper_to_idx[(size_t)uid]].flags |= 16;
        }
    }
}

// ---------------------------------------------------------------------------
// Fast streaming reader for strict OASIS data lakes (no full LdbFile needed)
// ---------------------------------------------------------------------------
struct MappedOas {
    const uint8_t* p = nullptr;
    size_t n = 0;
    bool open(const char* path, std::string& err) {
        int fd = ::open(path, O_RDONLY);
        if (fd < 0) { err = std::string("cannot open ") + path; return false; }
        struct stat st{};
        if (fstat(fd, &st) != 0 || st.st_size < 13 + 256) { ::close(fd); err = "not a strict OASIS file"; return false; }
        n = (size_t)st.st_size;
        void* m = ::mmap(nullptr, n, PROT_READ, MAP_PRIVATE, fd, 0);
        ::close(fd);
        if (m == MAP_FAILED) { n = 0; err = "mmap failed"; return false; }
        p = (const uint8_t*)m;
        return true;
    }
    ~MappedOas() { if (p) ::munmap((void*)p, n); }
};

static bool inflate_raw(const uint8_t* in, uint64_t clen, std::vector<uint8_t>& out, uint64_t ulen) {
    out.resize((size_t)ulen);
    if (ulen == 0) return clen == 0;
    z_stream zs{};
    if (inflateInit2(&zs, -15) != Z_OK) return false;
    uint64_t ip = 0, op = 0;
    int rc = Z_OK;
    while (rc != Z_STREAM_END) {
        if (zs.avail_in == 0 && ip < clen) { const uint64_t k = std::min<uint64_t>(clen - ip, 1u << 30); zs.next_in = const_cast<uint8_t*>(in + ip); zs.avail_in = (uInt)k; ip += k; }
        if (zs.avail_out == 0 && op < ulen) { const uint64_t k = std::min<uint64_t>(ulen - op, 1u << 30); zs.next_out = out.data() + op; zs.avail_out = (uInt)k; op += k; }
        rc = inflate(&zs, Z_NO_FLUSH);
        if (rc != Z_OK && rc != Z_STREAM_END) break;
        if (rc == Z_OK && zs.avail_in == 0 && ip >= clen && zs.avail_out == 0 && op >= ulen) break;
    }
    const bool ok = (rc == Z_STREAM_END && zs.total_out == ulen);
    inflateEnd(&zs);
    return ok;
}

static int peek_cblock_id(const uint8_t* in, uint64_t clen) {
    z_stream zs{};
    if (inflateInit2(&zs, -15) != Z_OK) return -1;
    uint8_t one = 0;
    zs.next_in = const_cast<uint8_t*>(in); zs.avail_in = (uInt)std::min<uint64_t>(clen, 1u << 20);
    zs.next_out = &one; zs.avail_out = 1;
    const int rc = inflate(&zs, Z_NO_FLUSH);
    const bool got = (zs.avail_out == 0 && (rc == Z_OK || rc == Z_STREAM_END));
    inflateEnd(&zs);
    return got ? (int)one : -1;
}

struct CompactBitset {
    std::vector<uint64_t> bits;
    std::unordered_set<uint64_t> hi;
    size_t count_set = 0;

    void set(uint64_t r) {
        if (r < (1ull << 29)) {
            const size_t w = (size_t)(r >> 6);
            if (w >= bits.size()) bits.resize(w + 1, 0);
            const uint64_t mask = 1ull << (r & 63);
            if (!(bits[w] & mask)) { bits[w] |= mask; ++count_set; }
        } else {
            if (hi.insert(r).second) ++count_set;
        }
    }
    bool test(uint64_t r) const {
        const size_t w = (size_t)(r >> 6);
        if (w < bits.size()) return (bits[w] & (1ull << (r & 63))) != 0;
        return !hi.empty() && hi.count(r) != 0;
    }
    bool empty() const { return count_set == 0; }
};

struct StreamVal {
    uint64_t u = 0;
    int64_t  i = 0;
    uint32_t inline_id = 0;
    uint8_t  type = 0; // 8 uint, 9 sint, 10..12 inline str, 13..15 propstring ref
};

struct RawNetRec {
    int64_t id = -1;
    int32_t nconn = 0;
    bool special = false;
    bool inline_clk_conn = false;
    StreamVal name;
    uint32_t conn_lo = 0, conn_cnt = 0;
    uint32_t item_lo = 0, item_cnt = 0;
};

struct ViaCellOff {
    uint32_t cell_idx = 0;
    uint64_t off = 0;
};

struct StrictTables {
    uint64_t table_flag[6] = {}, table_off[6] = {};
    std::unordered_map<uint64_t, std::string> propnames;
    int64_t top_offset = -1;
    std::string top_name;
    std::vector<std::string> file_crit_texts;
    std::vector<CellBBox> cell_bboxes;
    std::vector<ViaCellOff> via_offs;
};

static bool load_strict_header(const char* path, const MappedOas& M, StrictTables& T) {
    const size_t magic = oasis_codec::magic_length(M.p, M.n);
    if (!magic) return false;
    Reader s(M.p + magic, M.n - magic, "START");
    if (s.u8() != 1) return false;
    s.skip_str();
    (void)s.real();
    const uint64_t offset_flag = s.uint_();
    if (offset_flag == 0) {
        for (int i = 0; i < 6; ++i) { T.table_flag[i] = s.uint_(); T.table_off[i] = s.uint_(); }
    } else {
        if (M.p[M.n - 256] != 2) return false;
        Reader e(M.p + M.n - 255, 255, "END");
        for (int i = 0; i < 6; ++i) { T.table_flag[i] = e.uint_(); T.table_off[i] = e.uint_(); }
    }
    if (T.table_flag[0] != 1 || T.table_off[0] == 0 || T.table_flag[2] != 1) return false;

    char eb[256] = {0};
    ldb_oas_info_t* info = ldb_oas_info_open(path, eb, sizeof eb);
    if (!info) return false;
    if (!ldb_oas_info_strict(info) || ldb_oas_info_offsets_ok(info) != 1) {
        ldb_oas_info_close(info);
        return false;
    }
    const int nfp = ldb_oas_info_n_fileprops(info);
    std::vector<char> pnm(256), pvals(1 << 16);
    for (int i = 0; i < nfp; ++i) {
        if (ldb_oas_info_fileprop(info, i, pnm.data(), (int)pnm.size(), pvals.data(), (int)pvals.size()) < 0) continue;
        std::string nm(pnm.data());
        if (nm == "S_TOP_CELL" && T.top_name.empty()) {
            std::string vs(pvals.data());
            auto tab = vs.find('\t');
            T.top_name = (tab == std::string::npos) ? vs : vs.substr(0, tab);
        } else if (nm == "DEF2OASIS" && T.top_name.empty()) {
            std::vector<std::string> v;
            std::string vs(pvals.data()), cur;
            for (char c : vs) { if (c == '\t') { v.push_back(cur); cur.clear(); } else cur += c; }
            v.push_back(cur);
            if (v.size() >= 4) T.top_name = v[3];
        } else if (nm == "STA_CRITICAL_NET" || nm == "CRITICAL_NET" || nm == "DEF_CRITICAL_NET") {
            T.file_crit_texts.emplace_back(pvals.data());
        }
    }
    if (T.top_name.empty()) {
        char top[512] = {0};
        if (ldb_oas_info_top(info, top, sizeof top) > 0) T.top_name = top;
    }
    const int nc = ldb_oas_info_n_cells(info);
    T.cell_bboxes.resize((size_t)std::max(0, nc));
    for (int i = 0; i < nc; ++i) {
        char cn[512]; int64_t off = -1, bb[4]; int fl = -1;
        ldb_oas_info_cell(info, i, cn, sizeof cn, &off, &fl, bb);
        if (fl >= 0) {
            T.cell_bboxes[(size_t)i] = CellBBox{ bb[0], bb[1], bb[2], bb[3], true };
        }
        if (off > 0 && (size_t)off < M.n && starts_ci(cn, "VIA_")) {
            T.via_offs.push_back(ViaCellOff{ (uint32_t)i, (uint64_t)off });
        }
        if ((!T.top_name.empty() && T.top_name == cn) || (T.top_name.empty() && i == nc - 1)) {
            T.top_offset = off;
            if (T.top_name.empty()) T.top_name = cn;
        }
    }
    ldb_oas_info_close(info);
    if (T.top_offset <= 0 || (size_t)T.top_offset >= M.n) return false;

    // Parse tiny strict PROPNAME table
    if (T.table_off[2] > 0 && T.table_off[2] < M.n) {
        uint64_t implicit = 0;
        auto rec = [&](Reader& r, uint8_t id) -> bool {
            if (id == 7) { T.propnames[implicit++] = r.str(); return true; }
            if (id == 8) { std::string s2 = r.str(); T.propnames[r.uint_()] = std::move(s2); return true; }
            return false;
        };
        uint64_t off = T.table_off[2];
        if (M.p[off] != 34) {
            Reader r(M.p + off, M.n - (size_t)off, "PROPNAME");
            while (!r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; if (!rec(r, id)) break; }
        } else {
            std::vector<uint8_t> buf;
            bool first = true;
            while (off < M.n && M.p[off] == 34) {
                Reader h(M.p + off + 1, M.n - (size_t)off - 1, "PROPNAME CBLOCK");
                const uint64_t ct = h.uint_(), ulen = h.uint_(), clen = h.uint_();
                if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) break;
                h.need(clen);
                if (!first) { int id0 = peek_cblock_id(h.p + h.off, clen); if (id0 != 0 && id0 != 7 && id0 != 8) break; }
                if (!inflate_raw(h.p + h.off, clen, buf, ulen)) break;
                Reader r(buf.data(), buf.size(), "PROPNAME");
                bool more = true;
                while (more && !r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; more = rec(r, id); }
                if (!more) break;
                off += 1 + h.off + clen;
                first = false;
            }
        }
    }
    return true;
}

// Resolve `wanted` PROPSTRING refs into `trie` -> `resolved`, and optionally mark every PROPSTRING
// ref representing a clock connection "( <inst> CLK )" / "( CTS_clk... )" in `clock_conn_ps` on the fly
// with zero string allocations!
static bool resolve_wanted_propstrings(const MappedOas& M, uint64_t table_off, const CompactBitset& wanted,
                                       ldbstr::RadixTrie& trie, std::unordered_map<uint64_t, uint32_t>& resolved,
                                       CompactBitset* clock_conn_ps = nullptr,
                                       const CompactBitset* check_conn_ps = nullptr) {
    if ((wanted.empty() && !clock_conn_ps) || table_off == 0 || table_off >= M.n) return true;
    size_t left_wanted = wanted.count_set;
    size_t left_conns  = (clock_conn_ps && check_conn_ps) ? check_conn_ps->count_set : 0;
    uint64_t implicit = 0;

    auto scan_buf = [&](const uint8_t* base, size_t len) -> bool {
        Reader s(base, len, "PROPSTRING");
        auto u = [&](const uint8_t*& q, const uint8_t* e, uint64_t& v) {
            v = 0;
            for (unsigned sh = 0; q < e && sh < 63; sh += 7) { const uint8_t b = *q++; v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) return true; }
            return false;
        };
        while (!s.eof()) {
            // Fast inner loop skipping unselected PROPSTRING records
            const uint8_t* p = s.p + s.off;
            const uint8_t* const e = s.p + s.n;
            while (p < e && (*p == 9 || *p == 10)) {
                const uint8_t* q = p + 1; uint64_t slen = 0;
                if (!u(q, e, slen) || slen > (uint64_t)(e - q)) break;
                q += slen;
                if (*p == 10) {
                    uint64_t ref = 0;
                    if (!u(q, e, ref) || wanted.test(ref) || (check_conn_ps && check_conn_ps->test(ref))) break;
                } else {
                    if (wanted.test(implicit) || (check_conn_ps && check_conn_ps->test(implicit))) break;
                    ++implicit;
                }
                p = q;
            }
            s.off = (size_t)(p - s.p);
            if (s.eof()) break;

            const uint8_t id = s.u8();
            if (id == 0) continue;
            if (id == 9) {
                const uint64_t ref = implicit++;
                const bool w = wanted.test(ref);
                const bool c = (clock_conn_ps && check_conn_ps && check_conn_ps->test(ref));
                if (w || c) {
                    std::string_view sv = s.str_view();
                    if (w) { resolved[ref] = trie.intern(sv); if (left_wanted > 0) --left_wanted; }
                    if (c) { if (is_clock_conn_sv(sv)) clock_conn_ps->set(ref); if (left_conns > 0) --left_conns; }
                    if (left_wanted == 0 && left_conns == 0) return false;
                } else s.skip_str();
            } else if (id == 10) {
                std::string_view sv = s.str_view();
                const uint64_t ref = s.uint_();
                const bool w = wanted.test(ref);
                const bool c = (clock_conn_ps && check_conn_ps && check_conn_ps->test(ref));
                if (w) { resolved[ref] = trie.intern(sv); if (left_wanted > 0) --left_wanted; }
                if (c) { if (is_clock_conn_sv(sv)) clock_conn_ps->set(ref); if (left_conns > 0) --left_conns; }
                if (left_wanted == 0 && left_conns == 0) return false;
            } else {
                return false;
            }
        }
        return true;
    };

    uint64_t off = table_off;
    if (M.p[off] != 34) {
        scan_buf(M.p + off, M.n - (size_t)off);
        return true;
    }
    std::vector<uint8_t> buf;
    bool first = true;
    while (off < M.n && M.p[off] == 34 && (left_wanted > 0 || left_conns > 0)) {
        Reader h(M.p + off + 1, M.n - (size_t)off - 1, "PROPSTRING CBLOCK");
        const uint64_t ct = h.uint_(), ulen = h.uint_(), clen = h.uint_();
        if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) return false;
        h.need(clen);
        if (!first) { int id0 = peek_cblock_id(h.p + h.off, clen); if (id0 != 0 && id0 != 9 && id0 != 10) break; }
        if (!inflate_raw(h.p + h.off, clen, buf, ulen)) return false;
        if (!scan_buf(buf.data(), buf.size())) break;
        off += 1 + h.off + clen;
        first = false;
    }
    return true;
}

// Single-cell streaming walker starting at `top_offset`: parses only the top cell's records,
// inflating one CBLOCK at a time in constant memory. Calls `on_prop(ptarget, prop_num, prop_inline_id, vals)`
// on desired properties and tracks the most recent element's boxes when `track_boxes` is true.
struct TopCellStreamer {
    ldbstr::RadixTrie inline_trie;
    const std::vector<CellBBox>* cell_bboxes = nullptr;
    std::vector<ViaLocalBox>* collect_own = nullptr;
    bool track_boxes = false;
    bool defer_boxes = false;
    bool stop_at_first_elem = false;
    bool seen_first_cell = false;
    bool stop = false;
    int cblock_depth = 0;
    int ptarget = 0;

    size_t cur_top_cblock_rel_off = 0;
    bool   cur_top_cblock_entry_rel = false;
    size_t first_elem_rel_off = 0;
    bool   first_elem_relative = false;
    bool   recorded_first_elem = false;

    // Modal state for cell
    bool relative = false;
    int32_t m_layer = 0, m_datatype = 0;
    int64_t geom_x = 0, geom_y = 0, text_x = 0, text_y = 0, place_x = 0, place_y = 0;
    uint64_t place_cell_ref = UINT64_MAX;
    int64_t geom_w = 0, geom_h = 0, half_width = 0, ext_start = 0, ext_end = 0, radius = 0;
    unsigned ext_start_code = 1, ext_end_code = 1; // 1=0, 2=half_width, 3=explicit
    uint64_t ctrap_type = 0;
    Repetition m_rep;
    std::vector<Pt> m_poly_pts, m_path_pts, verts;
    std::vector<Rect> rects;
    multigon::Modal m_mg;
    multigon::Shape mg_shape;
    std::vector<std::vector<Pt>> mg_polys;

    // Deferred-box state for most recent element (materialized only when property matches!)
    uint8_t last_elem_id = 0;
    bool    last_has_rep = false;
    bool    boxes_ready  = false;
    int     last_rot90   = 0;
    bool    last_mir     = false;
    int64_t last_da      = 0, last_db = 0;

    bool m_prop_by_num = false;
    uint64_t m_prop_num = 0;
    uint32_t m_prop_name_id = 0;
    std::vector<StreamVal> m_vals;

    std::vector<std::array<int64_t, 4>> last_boxes;
    std::vector<uint8_t> cblock_buf;

    // Filter: which propname numbers are interesting (-1 = check inline name)
    std::unordered_set<uint64_t> wanted_prop_nums;

    static const Repetition& single_rep() { static const Repetition one; return one; }
    const Repetition& last_rep() const { return last_has_rep ? m_rep : single_rep(); }
    const Repetition& read_elem_rep(Reader& s, uint8_t info, uint8_t mask = 0x04) {
        last_has_rep = (info & mask) != 0;
        if (!last_has_rep) return single_rep();
        if (s.off < s.n && s.p[s.off] == 0) { s.uint_(); return m_rep; }
        read_repetition(s, m_rep);
        return m_rep;
    }
    void read_coord(Reader& s, bool present, int64_t& v) {
        if (!present) return;
        const int64_t d = s.sint();
        v = relative ? s.add(v, d) : d;
    }
    void add_elem_box(const Repetition& rep, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        if (!track_boxes) return;
        const int64_t bx1 = std::min(x1, x2), by1 = std::min(y1, y2), bx2 = std::max(x1, x2), by2 = std::max(y1, y2);
        rep.for_each([&](int64_t ox, int64_t oy) {
            last_boxes.push_back({ bx1 + ox, by1 + oy, bx2 + ox, by2 + oy });
        });
    }
    void emit_poly_boxes(const Repetition& rep) {
        if (!track_boxes || verts.empty()) return;
        int64_t x1 = verts[0].x, y1 = verts[0].y, x2 = x1, y2 = y1;
        for (const auto& q : verts) { x1 = std::min(x1, q.x); y1 = std::min(y1, q.y); x2 = std::max(x2, q.x); y2 = std::max(y2, q.y); }
        rects.clear();
        if (ldbgeom::is_manhattan(verts)) {
            ldbgeom::fracture_manhattan(verts, rects);
            rep.for_each([&](int64_t ox, int64_t oy) {
                for (const auto& r : rects)
                    last_boxes.push_back({ std::min(r[0], r[2]) + ox, std::min(r[1], r[3]) + oy, std::max(r[0], r[2]) + ox, std::max(r[1], r[3]) + oy });
            });
        } else {
            add_elem_box(rep, x1, y1, x2, y2);
        }
    }

    void ensure_last_boxes() {
        if (!track_boxes || boxes_ready) return;
        boxes_ready = true;
        last_boxes.clear();
        const Repetition& rep = last_rep();
        switch (last_elem_id) {
        case 17: case 18: {
            if (cell_bboxes && place_cell_ref < cell_bboxes->size() &&
                (*cell_bboxes)[(size_t)place_cell_ref].valid && last_rot90 >= 0) {
                const CellBBox& cb = (*cell_bboxes)[(size_t)place_cell_ref];
                int64_t ly1 = last_mir ? -cb.y2 : cb.y1;
                int64_t ly2 = last_mir ? -cb.y1 : cb.y2;
                int64_t rx1 = cb.x1, ry1 = ly1, rx2 = cb.x2, ry2 = ly2;
                if (last_rot90 == 1)      { rx1 = -ly2;   ry1 =  cb.x1; rx2 = -ly1;   ry2 =  cb.x2; }
                else if (last_rot90 == 2) { rx1 = -cb.x2; ry1 = -ly2;   rx2 = -cb.x1; ry2 = -ly1;   }
                else if (last_rot90 == 3) { rx1 =  ly1;   ry1 = -cb.x2; rx2 =  ly2;   ry2 = -cb.x1; }
                add_elem_box(rep, place_x + rx1, place_y + ry1, place_x + rx2, place_y + ry2);
            }
        } break;
        case 19:
            add_elem_box(rep, text_x, text_y, text_x, text_y);
            break;
        case 20:
            add_elem_box(rep, geom_x, geom_y, geom_x + geom_w, geom_y + geom_h);
            break;
        case 21:
            verts.clear(); verts.push_back({ geom_x, geom_y });
            for (const auto& q : m_poly_pts) verts.push_back({ geom_x + q.x, geom_y + q.y });
            emit_poly_boxes(rep);
            break;
        case 22:
            if (!m_path_pts.empty() && half_width > 0) {
                verts.clear(); verts.push_back({ geom_x, geom_y });
                for (const auto& q : m_path_pts) verts.push_back({ geom_x + q.x, geom_y + q.y });
                rects.clear();
                if (ldbgeom::path_to_rects(verts, half_width, ext_start, ext_end, rects)) {
                    rep.for_each([&](int64_t ox, int64_t oy) {
                        for (const auto& r : rects)
                            last_boxes.push_back({ std::min(r[0], r[2]) + ox, std::min(r[1], r[3]) + oy, std::max(r[0], r[2]) + ox, std::max(r[1], r[3]) + oy });
                    });
                } else {
                    int64_t bx1, by1, bx2, by2;
                    if (ldbgeom::path_bbox(verts, half_width, ext_start, ext_end, bx1, by1, bx2, by2))
                        add_elem_box(rep, bx1, by1, bx2, by2);
                }
            }
            break;
        case 23: case 24: case 25: case 26:
            add_elem_box(rep, geom_x, geom_y, geom_x + geom_w, geom_y + geom_h);
            break;
        case 27:
            add_elem_box(rep, geom_x - radius, geom_y - radius, geom_x + radius, geom_y + radius);
            break;
        default: break;
        }
    }

    template <class PropFn>
    void parse(Reader& s, PropFn&& on_prop) {
        auto u_var = [](const uint8_t*& q, const uint8_t* e, uint64_t& v) {
            v = 0;
            for (unsigned sh = 0; q < e && sh < 63; sh += 7) { const uint8_t b = *q++; v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) return true; }
            return false;
        };

        while (!s.eof() && !stop) {
            const size_t rec_start_off = s.off;
            const uint8_t id = s.u8();
            if (id == 13 || id == 14) {
                if (seen_first_cell) { stop = true; break; }
                seen_first_cell = true;
                if (id == 13) s.uint_(); else s.skip_str();
                relative = false; geom_x = geom_y = text_x = text_y = place_x = place_y = 0;
                m_layer = 0; m_datatype = 0;
                place_cell_ref = UINT64_MAX;
                last_elem_id = 0; boxes_ready = false;
                ptarget = 1;
                continue;
            }
            if (id == 2 || (id >= 3 && id <= 12)) { stop = true; break; } // end of cell stream / tables

            const bool is_geom_or_place = (id >= 17 && id <= 27) || id == 33 || id == 35;
            if (is_geom_or_place && !recorded_first_elem) {
                recorded_first_elem = true;
                if (cblock_depth > 0) {
                    first_elem_rel_off  = cur_top_cblock_rel_off;
                    first_elem_relative = cur_top_cblock_entry_rel;
                } else {
                    first_elem_rel_off  = rec_start_off;
                    first_elem_relative = relative;
                }
                if (stop_at_first_elem) { stop = true; break; }
            }
            if (is_geom_or_place) {
                last_elem_id = id;
                boxes_ready  = false;
                if (track_boxes && !defer_boxes) last_boxes.clear();
            }

            switch (id) {
            case 0: break;
            case 15: relative = false; break;
            case 16: relative = true; break;
            case 17: case 18: {
                uint8_t info = s.u8();
                if (info & 0x80) {
                    if (info & 0x40) place_cell_ref = s.uint_();
                    else { s.skip_str(); place_cell_ref = UINT64_MAX; }
                }
                double mag = 1.0, ang = 0.0;
                int rot90 = 0;
                bool mir = (info & 1) != 0;
                if (id == 17) {
                    rot90 = (int)((info >> 1) & 3);
                } else {
                    if (info & 0x04) mag = s.real();
                    if (info & 0x02) ang = s.real();
                    int q = (int)std::llround(ang / 90.0);
                    if (std::fabs(mag - 1.0) < 1e-9 && std::fabs(ang - 90.0 * q) < 1e-6) rot90 = ((q % 4) + 4) % 4;
                    else rot90 = -1;
                }
                read_coord(s, (info & 0x20) != 0, place_x);
                read_coord(s, (info & 0x10) != 0, place_y);
                (void)read_elem_rep(s, info, 0x08);
                last_rot90 = rot90;
                last_mir   = mir;
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 3;
            } break;
            case 19: {
                uint8_t info = s.u8();
                if (info & 0x40) { if (info & 0x20) s.uint_(); else s.skip_str(); }
                if (info & 0x01) (void)s.int31(); // textlayer (separate modal from m_layer)
                if (info & 0x02) (void)s.int31(); // texttype
                read_coord(s, (info & 0x10) != 0, text_x);
                read_coord(s, (info & 0x08) != 0, text_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 20: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x40) geom_w = s.u63();
                if (info & 0x80) geom_h = geom_w; else if (info & 0x20) geom_h = s.u63();
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 21: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x20) read_point_list(s, true, m_poly_pts);
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 22: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x40) {
                    half_width = s.u63();
                    if (ext_start_code == 2) ext_start = half_width;
                    if (ext_end_code == 2)   ext_end   = half_width;
                }
                if (info & 0x80) {
                    uint64_t scheme = s.uint_();
                    auto ext = [&](unsigned code, unsigned& cur_code, int64_t& v) {
                        if (code == 1) { cur_code = 1; v = 0; }
                        else if (code == 2) { cur_code = 2; v = half_width; }
                        else if (code == 3) { cur_code = 3; v = s.sint(); }
                    };
                    ext((unsigned)((scheme >> 2) & 3), ext_start_code, ext_start);
                    ext((unsigned)(scheme & 3),        ext_end_code,   ext_end);
                }
                if (info & 0x20) read_point_list(s, false, m_path_pts);
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 23: case 24: case 25: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x40) geom_w = s.u63();
                if (info & 0x20) geom_h = s.u63();
                last_da = (id == 23 || id == 24) ? s.sint() : 0;
                last_db = (id == 23 || id == 25) ? s.sint() : 0;
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 26: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x80) ctrap_type = s.uint_();
                const oasis_codec::CtrapRule cr = oasis_codec::ctrap_rule(ctrap_type);
                if (!cr.no_w && (info & 0x40)) geom_w = s.u63();
                if (!cr.no_h && (info & 0x20)) geom_h = s.u63();
                oasis_codec::ctrap_implied_box(ctrap_type, geom_w, geom_h);
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 27: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                if (info & 0x20) radius = s.u63();
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                if (track_boxes && !defer_boxes) ensure_last_boxes();
                ptarget = 2;
            } break;
            case 28: {
                // Fast skip if this property has an explicit propname number that is not wanted
                const uint8_t* p = s.p + s.off;
                const uint8_t* const e = s.p + s.n;
                if (p < e) {
                    const uint8_t info = *p;
                    if ((info & 0x06) == 0x06) { // explicit propname by reference number
                        const uint8_t* q = p + 1;
                        uint64_t pnum = 0;
                        if (u_var(q, e, pnum) && !wanted_prop_nums.count(pnum)) {
                            uint64_t count = info >> 4;
                            bool plain = true;
                            if (!(info & 0x08)) {
                                if (count == 15 && !u_var(q, e, count)) plain = false;
                                for (; plain && count; --count) {
                                    uint64_t vt = 0, vv = 0;
                                    plain = u_var(q, e, vt) && vt >= 8 && vt <= 15 && u_var(q, e, vv);
                                    if (plain && vt >= 10 && vt <= 12) { plain = vv <= (uint64_t)(e - q); if (plain) q += vv; }
                                }
                            }
                            if (plain) {
                                m_prop_by_num = true;
                                m_prop_num = pnum;
                                s.off = (size_t)(q - s.p);
                                break;
                            }
                        }
                    }
                }
                uint8_t info = s.u8();
                if (info & 0x04) {
                    m_prop_by_num = (info & 0x02) != 0;
                    if (m_prop_by_num) m_prop_num = s.uint_();
                    else m_prop_name_id = inline_trie.intern(s.str_view());
                }
                const bool want_this = m_prop_by_num ? (wanted_prop_nums.count(m_prop_num) != 0) : true;
                if (!(info & 0x08)) {
                    uint64_t count = info >> 4; if (count == 15) count = s.uint_();
                    m_vals.clear();
                    for (uint64_t i = 0; i < count; ++i) {
                        uint64_t vt = s.uint_();
                        StreamVal sv{}; sv.type = (uint8_t)vt;
                        if (vt <= 7) (void)s.real_of(vt);
                        else if (vt == 8) sv.u = s.uint_();
                        else if (vt == 9) sv.i = s.sint();
                        else if (vt <= 12) {
                            if (want_this) sv.inline_id = inline_trie.intern(s.str_view());
                            else s.skip_str();
                        } else if (vt <= 15) sv.u = s.uint_();
                        else s.fail("invalid property value type");
                        if (want_this) m_vals.push_back(sv);
                    }
                }
                if (want_this) on_prop(ptarget, m_prop_by_num, m_prop_num, m_prop_name_id, m_vals);
            } break;
            case 29: {
                const bool want_this = m_prop_by_num ? (wanted_prop_nums.count(m_prop_num) != 0) : true;
                if (want_this) on_prop(ptarget, m_prop_by_num, m_prop_num, m_prop_name_id, m_vals);
            } break;
            case 30: s.uint_(); s.skip_str(); ptarget = 5; break;
            case 31: s.uint_(); s.skip_str(); s.uint_(); ptarget = 5; break;
            case 32: s.uint_(); s.skip_str(); ptarget = 5; break;
            case 33: {
                uint8_t info = s.u8(); s.uint_();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                s.skip_str();
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                ptarget = 2;
            } break;
            case 34: {
                if (cblock_depth > 0) s.fail("nested CBLOCK");
                cur_top_cblock_rel_off   = rec_start_off;
                cur_top_cblock_entry_rel = relative;
                uint64_t ct = s.uint_(), ulen = s.uint_(), clen = s.uint_();
                if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) s.fail("bad CBLOCK");
                s.need(clen);
                if (!inflate_raw(s.p + s.off, clen, cblock_buf, ulen)) s.fail("CBLOCK inflate failed");
                s.off += (size_t)clen;
                Reader inner(cblock_buf.data(), cblock_buf.size(), "CBLOCK");
                ++cblock_depth;
                parse(inner, on_prop);
                --cblock_depth;
            } break;
            case 35: {
                uint8_t info = s.u8();
                if (info & 0x01) m_layer    = s.int31();
                if (info & 0x02) m_datatype = s.int31();
                multigon::read(s, m_mg, mg_shape);
                read_coord(s, (info & 0x10) != 0, geom_x);
                read_coord(s, (info & 0x08) != 0, geom_y);
                (void)read_elem_rep(s, info);
                ptarget = 2;
            } break;
            default: s.fail("unknown OASIS record");
            }
            if (collect_own && id >= 20 && id <= 27) {
                ensure_last_boxes();
                for (const auto& b : last_boxes)
                    collect_own->push_back(ViaLocalBox{ m_layer, m_datatype, b[0], b[1], b[2], b[3] });
            }
        }
    }
};

static bool try_fast_strict_nets_open(const char* path) {
    MappedOas M;
    std::string merr;
    if (!M.open(path, merr)) return false;
    StrictTables T;
    if (!load_strict_header(path, M, T)) return false;

    uint64_t pn_netrec = UINT64_MAX, pn_pinrec = UINT64_MAX, pn_defnet = UINT64_MAX, pn_defpin = UINT64_MAX;
    std::unordered_set<uint64_t> pn_crit;
    for (const auto& kv : T.propnames) {
        if (kv.second == dos::P_NETREC) pn_netrec = kv.first;
        else if (kv.second == dos::P_PINREC) pn_pinrec = kv.first;
        else if (kv.second == "DEF_NET") pn_defnet = kv.first;
        else if (kv.second == dos::P_PIN) pn_defpin = kv.first;
        else if (kv.second == "STA_CRITICAL_NET" || kv.second == "CRITICAL_NET" || kv.second == "DEF_CRITICAL_NET")
            pn_crit.insert(kv.first);
    }
    // Strict PROPNAME table (`table_flag[2] == 1`) lists every property name in the file:
    // if neither DEF_NETREC nor DEF_NET exists, the file has 0 nets!
    if (pn_netrec == UINT64_MAX && pn_defnet == UINT64_MAX) return true;

    TopCellStreamer st;
    if (pn_netrec != UINT64_MAX) {
        st.wanted_prop_nums.insert(pn_netrec);
        st.stop_at_first_elem = true; // DEF_NETREC/DEF_PINREC are cell properties emitted before all geometry!
        if (pn_pinrec != UINT64_MAX) st.wanted_prop_nums.insert(pn_pinrec);
    } else if (pn_defnet != UINT64_MAX) {
        st.wanted_prop_nums.insert(pn_defnet);
    }
    for (uint64_t c : pn_crit) st.wanted_prop_nums.insert(c);

    CompactBitset wanted_ps;
    CompactBitset conn_ps_candidates;
    std::vector<RawNetRec> raw_nets;
    std::vector<uint32_t> raw_conn_refs;
    std::vector<StreamVal> raw_items;
    std::vector<StreamVal> raw_crit;
    struct RawPinRec { int64_t pin_id = -1; uint32_t item_lo = 0, item_cnt = 0; };
    std::vector<RawPinRec> raw_pins;

    auto val_as_i64 = [&](const StreamVal& v) -> int64_t {
        if (v.type == 8) return (int64_t)v.u;
        if (v.type == 9) return v.i;
        if (v.type >= 10 && v.type <= 12) return as_i64(st.inline_trie.get(v.inline_id));
        return 0;
    };

    try {
        Reader r(M.p + T.top_offset, M.n - (size_t)T.top_offset, "top cell");
        st.parse(r, [&](int ptarget, bool by_num, uint64_t pnum, uint32_t pname_id, const std::vector<StreamVal>& vals) {
            std::string inline_nm;
            const bool is_netrec = by_num ? (pnum == pn_netrec) : (st.inline_trie.assign_to(pname_id, inline_nm), inline_nm == dos::P_NETREC);
            const bool is_pinrec = !is_netrec && (by_num ? (pnum == pn_pinrec) : (inline_nm == dos::P_PINREC));
            const bool is_defnet = !is_netrec && !is_pinrec && (by_num ? (pnum == pn_defnet) : (inline_nm == "DEF_NET"));
            const bool is_crit   = !is_netrec && !is_pinrec && !is_defnet && (by_num ? (pn_crit.count(pnum) != 0) :
                                   (inline_nm == "STA_CRITICAL_NET" || inline_nm == "CRITICAL_NET" || inline_nm == "DEF_CRITICAL_NET"));
            if (is_netrec && ptarget == 1 && vals.size() >= 4) {
                RawNetRec rn;
                rn.id = val_as_i64(vals[0]);
                rn.name = vals[1];
                if (rn.name.type >= 13 && rn.name.type <= 15) wanted_ps.set(rn.name.u);
                rn.special = val_as_i64(vals[2]) != 0;
                rn.nconn = (int32_t)std::max<int64_t>(0, val_as_i64(vals[3]));
                size_t idx = 4 + (size_t)rn.nconn;
                if (idx > vals.size()) idx = vals.size();
                // Sample up to first 6 connections per net (driver + first sinks) for clock-pin / CTS detection!
                rn.conn_lo = (uint32_t)raw_conn_refs.size();
                const size_t cend = std::min<size_t>(idx, 4 + 6);
                for (size_t i = 4; i < cend; ++i) {
                    if (vals[i].type >= 13 && vals[i].type <= 15 && vals[i].u <= UINT32_MAX) {
                        raw_conn_refs.push_back((uint32_t)vals[i].u);
                        conn_ps_candidates.set(vals[i].u);
                    } else if (vals[i].type >= 10 && vals[i].type <= 12) {
                        if (is_clock_conn_sv(st.inline_trie.get(vals[i].inline_id))) rn.inline_clk_conn = true;
                    }
                }
                rn.conn_cnt = (uint32_t)(raw_conn_refs.size() - rn.conn_lo);

                rn.item_lo = (uint32_t)raw_items.size();
                for (size_t i = idx; i < vals.size(); ++i) {
                    raw_items.push_back(vals[i]);
                    if (vals[i].type >= 13 && vals[i].type <= 15) wanted_ps.set(vals[i].u);
                }
                rn.item_cnt = (uint32_t)(raw_items.size() - rn.item_lo);
                raw_nets.push_back(rn);
            } else if (is_pinrec && ptarget == 1 && vals.size() >= 3) {
                RawPinRec rp;
                rp.pin_id  = val_as_i64(vals[0]);
                rp.item_lo = (uint32_t)raw_items.size();
                for (size_t i = 1; i < vals.size(); ++i) {
                    raw_items.push_back(vals[i]);
                    if (vals[i].type >= 13 && vals[i].type <= 15) wanted_ps.set(vals[i].u);
                }
                rp.item_cnt = (uint32_t)(raw_items.size() - rp.item_lo);
                raw_pins.push_back(rp);
            } else if (is_defnet && pn_netrec == UINT64_MAX && !vals.empty()) {
                RawNetRec rn;
                rn.name = vals[0];
                if (rn.name.type >= 13 && rn.name.type <= 15) wanted_ps.set(rn.name.u);
                if (vals.size() > 1) rn.id = val_as_i64(vals[1]);
                raw_nets.push_back(rn);
            } else if (is_crit && ptarget == 1) {
                for (const auto& v : vals) {
                    raw_crit.push_back(v);
                    if (v.type >= 13 && v.type <= 15) wanted_ps.set(v.u);
                }
            }
        });
    } catch (...) {
        return false;
    }

    ldbstr::RadixTrie ps_trie;
    std::unordered_map<uint64_t, uint32_t> resolved_ps;
    CompactBitset clock_conn_ps;
    if (!resolve_wanted_propstrings(M, T.table_off[3], wanted_ps, ps_trie, resolved_ps,
                                    &clock_conn_ps, &conn_ps_candidates)) return false;

    auto get_val_str = [&](const StreamVal& v, std::string& out) {
        if (v.type >= 13 && v.type <= 15) {
            auto it = resolved_ps.find(v.u);
            if (it != resolved_ps.end()) ps_trie.assign_to(it->second, out);
            else out.clear();
        } else if (v.type >= 10 && v.type <= 12) {
            st.inline_trie.assign_to(v.inline_id, out);
        } else if (v.type == 8) {
            out = std::to_string(v.u);
        } else if (v.type == 9) {
            out = std::to_string(v.i);
        } else out.clear();
    };

    // Map top-level DEF_PINREC "+ NET <net>" + "+ USE <use>" (or pin named clk/clock), and pin# -> net name
    std::unordered_map<std::string, std::string> pin_net_use;
    std::vector<std::pair<int64_t, std::string>> pin_id_nets;
    std::string nm_s, use_s, up_s, item_s;
    std::vector<std::string> items;
    for (const auto& rp : raw_pins) {
        items.clear();
        for (uint32_t k = 0; k < rp.item_cnt; ++k) {
            get_val_str(raw_items[rp.item_lo + k], item_s);
            items.push_back(std::move(item_s));
        }
        if (items.size() > 1) dos::join_continuations(items);
        if (items.empty()) continue;
        const std::string pin_nm = items[0];
        std::string pnet, puse;
        for (size_t k = 1; k < items.size(); ++k) {
            auto t = toks(items[k]);
            for (size_t j = 0; j + 2 < t.size(); ++j) {
                if (t[j] == "+" && up(t[j + 1]) == "NET") pnet = t[j + 2];
                else if (t[j] == "+" && up(t[j + 1]) == "USE") puse = up(t[j + 2]);
            }
        }
        if (!pnet.empty()) {
            if (rp.pin_id >= 0) pin_id_nets.emplace_back(rp.pin_id, pnet);
            if ((puse.empty() || puse == "SIGNAL") &&
                (eq_ci(pin_nm, "CLK") || eq_ci(pin_nm, "CLOCK") || eq_ci(pin_nm, "GCLK")))
                puse = "CLOCK";
            if (!puse.empty() && puse != "SIGNAL") pin_net_use[pnet] = puse;
        }
    }

    G.nets.reserve(raw_nets.size());
    for (const auto& rn : raw_nets) {
        get_val_str(rn.name, nm_s);
        if (nm_s.empty()) continue;
        items.clear();
        for (uint32_t k = 0; k < rn.item_cnt; ++k) {
            get_val_str(raw_items[rn.item_lo + k], item_s);
            items.push_back(std::move(item_s));
        }
        if (items.size() > 1) dos::join_continuations(items);
        int32_t fl = 0;
        classify_items(rn.special, items, use_s, fl);
        auto pit = pin_net_use.find(nm_s);
        if ((use_s.empty() || use_s == "SIGNAL") && pit != pin_net_use.end()) {
            use_s = pit->second;
            if (use_s == "CLOCK") fl |= 2;
            else if (use_s == "POWER") fl |= 4;
            else if (use_s == "GROUND") fl |= 8;
        }
        bool has_clk_conn = rn.inline_clk_conn;
        for (uint32_t k = 0; !has_clk_conn && k < rn.conn_cnt; ++k)
            if (clock_conn_ps.test(raw_conn_refs[rn.conn_lo + k])) has_clk_conn = true;
        refine_inferred_use(rn.special, nm_s, has_clk_conn, use_s, fl);
        const uint32_t ps_ref = (rn.name.type >= 13 && rn.name.type <= 15 && rn.name.u <= UINT32_MAX)
                                ? (uint32_t)rn.name.u : UINT32_MAX;
        add_net_rec(nm_s, use_s, fl, rn.id, rn.nconn, up_s, ps_ref);
    }
    for (const auto& t : T.file_crit_texts) mark_from_text(t + "\n");
    for (const auto& cv : raw_crit) {
        get_val_str(cv, item_s);
        if (!item_s.empty()) mark_from_text(item_s + "\n");
    }

    for (const auto& kv : pin_id_nets) {
        to_upper_buf(kv.second, up_s);
        const int64_t uid = G.upper_trie.find_id(up_s);
        if (uid >= 0 && (size_t)uid < G.upper_to_idx.size() && G.upper_to_idx[(size_t)uid] >= 0)
            G.pin_to_net_idx[kv.first] = G.upper_to_idx[(size_t)uid];
    }

    // Parse VIA_* master cells (~40 tiny cells) into G.via_cell_boxes for exact per-layer via expansion
    G.via_cell_boxes.assign(T.cell_bboxes.size(), {});
    for (const auto& vc : T.via_offs) {
        if (vc.cell_idx >= G.via_cell_boxes.size() || vc.off == 0 || vc.off >= M.n) continue;
        try {
            TopCellStreamer vst;
            vst.track_boxes = true;
            vst.defer_boxes = true;
            vst.collect_own = &G.via_cell_boxes[vc.cell_idx];
            Reader vr(M.p + vc.off, M.n - (size_t)vc.off, "via cell");
            vst.parse(vr, [](int, bool, uint64_t, uint32_t, const std::vector<StreamVal>&) {});
        } catch (...) {
            G.via_cell_boxes[vc.cell_idx].clear();
        }
    }

    G.open_path   = path;
    G.top_name    = T.top_name;
    G.top_offset  = T.top_offset;
    G.pn_defnet   = pn_defnet;
    G.pn_defpin   = pn_defpin;
    G.cell_bboxes = std::move(T.cell_bboxes);
    if (st.recorded_first_elem) {
        G.first_geom_off      = (uint64_t)T.top_offset + st.first_elem_rel_off;
        G.first_geom_relative = st.first_elem_relative;
    } else {
        G.first_geom_off      = 0;
        G.first_geom_relative = false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Fallback model-based reader (non-strict files without S_CELL_OFFSET)
// ---------------------------------------------------------------------------
static bool open_lake_fallback(const std::string& path, LdbFile*& f, ldb_file_t*& h, std::string& err) {
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o);
    o.flags = LDB_OPEN_PROPERTY | LDB_OPEN_LOW_MEMORY;
    o.large_cell_box_threshold = 100000;
    h = ldb_open_opts(path.c_str(), &o, eb, sizeof eb);
    if (!h) { err = std::string("cannot open ") + path + ": " + eb; return false; }
    f = (LdbFile*)h;
    for (auto& p : f->file_properties) dos::join_continuations(p.values);
    for (auto& c : f->cells) {
        for (auto& p : c.properties) dos::join_continuations(p.values);
    }
    return true;
}

static std::string top_cell_name(LdbFile* f) {
    for (auto& p : f->file_properties) {
        if (p.name == "S_TOP_CELL" && !p.values.empty()) return p.values[0];
        if (p.name == "DEF2OASIS" && p.values.size() >= 4) return p.values[3];
    }
    for (auto& c : f->cells)
        for (auto& p : c.properties) if (p.name == dos::P_NETREC) return c.name;
    return f->cells.empty() ? std::string() : f->cells.back().name;
}

static void parse_netrec_prop(const LdbProperty& p, std::string& use_s, std::string& up_s) {
    if (p.values.size() < 4) return;
    const int64_t id = as_i64(p.values[0]);
    const std::string& name = p.values[1];
    const bool special = as_i64(p.values[2]) != 0;
    const int32_t nconn = (int32_t)std::max<int64_t>(0, as_i64(p.values[3]));
    std::vector<std::string> items;
    size_t idx = 4 + (size_t)nconn;
    if (idx > p.values.size()) idx = p.values.size();
    bool has_clk_conn = false;
    const size_t cend = std::min<size_t>(idx, 4 + 6);
    for (size_t i = 4; !has_clk_conn && i < cend; ++i)
        if (is_clock_conn_sv(p.values[i])) has_clk_conn = true;
    for (size_t i = idx; i < p.values.size(); ++i) items.push_back(p.values[i]);
    int32_t flags = 0;
    classify_items(special, items, use_s, flags);
    refine_inferred_use(special, name, has_clk_conn, use_s, flags);
    add_net_rec(name, use_s, flags, id, nconn, up_s);
}

static inline int32_t clamp_i32(int64_t v) {
    if (v < -2147483647LL) return -2147483647;
    if (v >  2147483647LL) return  2147483647;
    return (int32_t)v;
}
static inline int bucket_of_flags(int32_t fl) {
    if (fl & 16) return 4; // critical
    if (fl & 4)  return 2; // power
    if (fl & 8)  return 3; // ground
    if (fl & 2)  return 1; // clock
    return 0;              // signal / special_other
}
static inline void push_quad(std::vector<int32_t>& q, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    const int32_t a = clamp_i32(x1), b = clamp_i32(y1), c = clamp_i32(x2), d = clamp_i32(y2);
    q.push_back(a); q.push_back(b);
    q.push_back(c); q.push_back(b);
    q.push_back(c); q.push_back(d);
    q.push_back(a); q.push_back(d);
}

// Fast single-pass streaming highlight builder using cached NetRec::ps_ref & first_geom_off (ZERO PROPSTRING scan!).
static bool try_fast_strict_highlight_mask(const char* path, const int32_t* sel_mask, int32_t nmask, int32_t& total_out) {
    MappedOas M;
    std::string merr;
    if (!M.open(path, merr)) return false;

    const bool cached = (!G.open_path.empty() && G.open_path == path && G.top_offset > 0 && (size_t)G.top_offset < M.n);
    StrictTables T;
    uint64_t pn_defnet = UINT64_MAX;
    uint64_t start_off = 0;
    bool start_rel = false;
    bool start_seen_cell = false;
    const std::vector<CellBBox>* bboxes = nullptr;

    if (cached) {
        pn_defnet = G.pn_defnet;
        bboxes    = &G.cell_bboxes;
        if (G.first_geom_off > 0 && G.first_geom_off < M.n) {
            start_off       = G.first_geom_off;
            start_rel       = G.first_geom_relative;
            start_seen_cell = true;
        } else {
            start_off = (uint64_t)G.top_offset;
        }
    } else {
        if (!load_strict_header(path, M, T)) return false;
        for (const auto& kv : T.propnames) if (kv.second == dos::P_NET) { pn_defnet = kv.first; break; }
        start_off = (uint64_t)T.top_offset;
        bboxes    = &T.cell_bboxes;
    }
    if (pn_defnet == UINT64_MAX) { total_out = 0; return true; }

    // Build O(1) lookup from PROPSTRING ref -> color bucket (and fallback string -> bucket when ps_ref unknown)
    std::unordered_map<uint64_t, int> ps_to_bucket;
    std::unordered_map<std::string, int> name_to_bucket;
    bool need_ps_scan = false;
    const int32_t n = (int32_t)std::min<size_t>((size_t)nmask, G.nets.size());
    std::string nm;
    for (int32_t i = 0; i < n; ++i) {
        if (!sel_mask[i]) continue;
        const NetRec& nr = G.nets[(size_t)i];
        const int b = bucket_of_flags(nr.flags);
        if (cached && nr.ps_ref != UINT32_MAX) {
            ps_to_bucket[(uint64_t)nr.ps_ref] = b;
        } else {
            G.str_trie.assign_to(nr.name_id, nm);
            name_to_bucket[nm] = b;
            need_ps_scan = true;
        }
    }
    if (ps_to_bucket.empty() && name_to_bucket.empty()) { total_out = 0; return true; }

    if (need_ps_scan) {
        if (cached && !load_strict_header(path, M, T)) return false;
        if (T.table_off[3] > 0 && T.table_off[3] < M.n) {
            uint64_t implicit = 0;
            size_t found = 0;
            auto rec = [&](Reader& r, uint8_t id) -> bool {
                if (id == 9) {
                    const uint64_t ref = implicit++;
                    std::string_view sv = r.str_view();
                    auto it = name_to_bucket.find(std::string(sv));
                    if (it != name_to_bucket.end()) { ps_to_bucket[ref] = it->second; if (++found == name_to_bucket.size()) return false; }
                    return true;
                }
                if (id == 10) {
                    std::string_view sv = r.str_view();
                    const uint64_t ref = r.uint_();
                    auto it = name_to_bucket.find(std::string(sv));
                    if (it != name_to_bucket.end()) { ps_to_bucket[ref] = it->second; if (++found == name_to_bucket.size()) return false; }
                    return true;
                }
                return false;
            };
            uint64_t off = T.table_off[3];
            if (M.p[off] != 34) {
                Reader r(M.p + off, M.n - (size_t)off, "PROPSTRING");
                while (!r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; if (!rec(r, id)) break; }
            } else {
                std::vector<uint8_t> buf;
                bool first = true;
                while (off < M.n && M.p[off] == 34 && found < name_to_bucket.size()) {
                    Reader h(M.p + off + 1, M.n - (size_t)off - 1, "PROPSTRING CBLOCK");
                    const uint64_t ct = h.uint_(), ulen = h.uint_(), clen = h.uint_();
                    if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) return false;
                    h.need(clen);
                    if (!first) { int id0 = peek_cblock_id(h.p + h.off, clen); if (id0 != 0 && id0 != 9 && id0 != 10) break; }
                    if (!inflate_raw(h.p + h.off, clen, buf, ulen)) return false;
                    Reader r(buf.data(), buf.size(), "PROPSTRING");
                    bool more = true;
                    while (more && !r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; more = rec(r, id); }
                    if (!more) break;
                    off += 1 + h.off + clen;
                    first = false;
                }
            }
        }
    }

    TopCellStreamer st;
    st.track_boxes = true;
    st.defer_boxes = true;
    st.cell_bboxes = bboxes;
    st.seen_first_cell = start_seen_cell;
    st.relative = start_rel;
    st.wanted_prop_nums.insert(pn_defnet);
    int32_t total = 0;
    try {
        Reader r(M.p + start_off, M.n - (size_t)start_off, "top cell");
        st.parse(r, [&](int ptarget, bool by_num, uint64_t pnum, uint32_t pname_id, const std::vector<StreamVal>& vals) {
            if ((ptarget != 2 && ptarget != 3) || vals.empty()) return;
            if (by_num ? (pnum != pn_defnet) : (st.inline_trie.get(pname_id) != dos::P_NET)) return;
            int bucket = -1;
            if (vals[0].type >= 13 && vals[0].type <= 15) {
                auto it = ps_to_bucket.find(vals[0].u);
                if (it != ps_to_bucket.end()) bucket = it->second;
            } else if (vals[0].type >= 10 && vals[0].type <= 12 && !name_to_bucket.empty()) {
                auto it = name_to_bucket.find(st.inline_trie.get(vals[0].inline_id));
                if (it != name_to_bucket.end()) bucket = it->second;
            }
            if (bucket < 0) return;
            st.ensure_last_boxes();
            auto& q = G.hl_quads[bucket];
            for (const auto& b : st.last_boxes) {
                if ((int32_t)(q.size() / 8) < 4000000) push_quad(q, b[0], b[1], b[2], b[3]);
                ++total;
            }
        });
    } catch (...) {
        return false;
    }
    total_out = total;
    return true;
}

// Fast streaming net-shape box extraction on strict OASIS files (constant memory, no LdbFile).
static bool try_fast_strict_shape_boxes(const char* path, const std::unordered_set<std::string>& want,
                                        int64_t* out4, int32_t maxn, int32_t& total_out) {
    MappedOas M;
    std::string merr;
    if (!M.open(path, merr)) return false;
    StrictTables T;
    if (!load_strict_header(path, M, T)) return false;

    uint64_t pn_defnet = UINT64_MAX;
    for (const auto& kv : T.propnames) if (kv.second == dos::P_NET) { pn_defnet = kv.first; break; }
    if (pn_defnet == UINT64_MAX) { total_out = 0; return true; }

    // Find which PROPSTRING reference IDs correspond to the requested net names (single streaming scan).
    std::unordered_set<uint64_t> want_ps_refs;
    size_t unresolved = 0;
    if (!G.open_path.empty() && G.open_path == path) {
        std::string up_s;
        for (const auto& nm : want) {
            to_upper_buf(nm, up_s);
            const int64_t uid = G.upper_trie.find_id(up_s);
            if (uid >= 0 && (size_t)uid < G.upper_to_idx.size() && G.upper_to_idx[(size_t)uid] >= 0) {
                const uint32_t pr = G.nets[(size_t)G.upper_to_idx[(size_t)uid]].ps_ref;
                if (pr != UINT32_MAX) { want_ps_refs.insert(pr); continue; }
            }
            ++unresolved;
        }
    } else {
        unresolved = want.size();
    }
    if (unresolved > 0 && T.table_off[3] > 0 && T.table_off[3] < M.n) {
        uint64_t implicit = 0;
        size_t found_names = 0;
        auto rec = [&](Reader& r, uint8_t id) -> bool {
            if (id == 9) {
                const uint64_t ref = implicit++;
                std::string_view sv = r.str_view();
                if (want.count(std::string(sv))) {
                    want_ps_refs.insert(ref);
                    if (++found_names == want.size()) return false;
                }
                return true;
            }
            if (id == 10) {
                std::string_view sv = r.str_view();
                const uint64_t ref = r.uint_();
                if (want.count(std::string(sv))) {
                    want_ps_refs.insert(ref);
                    if (++found_names == want.size()) return false;
                }
                return true;
            }
            return false;
        };
        uint64_t off = T.table_off[3];
        if (M.p[off] != 34) {
            Reader r(M.p + off, M.n - (size_t)off, "PROPSTRING");
            while (!r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; if (!rec(r, id)) break; }
        } else {
            std::vector<uint8_t> buf;
            bool first = true;
            while (off < M.n && M.p[off] == 34 && found_names < want.size()) {
                Reader h(M.p + off + 1, M.n - (size_t)off - 1, "PROPSTRING CBLOCK");
                const uint64_t ct = h.uint_(), ulen = h.uint_(), clen = h.uint_();
                if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) return false;
                h.need(clen);
                if (!first) { int id0 = peek_cblock_id(h.p + h.off, clen); if (id0 != 0 && id0 != 9 && id0 != 10) break; }
                if (!inflate_raw(h.p + h.off, clen, buf, ulen)) return false;
                Reader r(buf.data(), buf.size(), "PROPSTRING");
                bool more = true;
                while (more && !r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; more = rec(r, id); }
                if (!more) break;
                off += 1 + h.off + clen;
                first = false;
            }
        }
    }

    TopCellStreamer st;
    st.track_boxes = true;
    st.defer_boxes = true;
    st.cell_bboxes = &T.cell_bboxes;
    uint64_t start_off = (uint64_t)T.top_offset;
    if (!G.open_path.empty() && G.open_path == path && G.first_geom_off > 0 && G.first_geom_off < M.n) {
        start_off          = G.first_geom_off;
        st.relative        = G.first_geom_relative;
        st.seen_first_cell = true;
    }
    st.wanted_prop_nums.insert(pn_defnet);
    int32_t total = 0;
    try {
        Reader r(M.p + start_off, M.n - (size_t)start_off, "top cell");
        st.parse(r, [&](int ptarget, bool by_num, uint64_t pnum, uint32_t pname_id, const std::vector<StreamVal>& vals) {
            if ((ptarget != 2 && ptarget != 3) || vals.empty()) return;
            if (by_num ? (pnum != pn_defnet) : (st.inline_trie.get(pname_id) != dos::P_NET)) return;
            bool match = false;
            if (vals[0].type >= 13 && vals[0].type <= 15) match = want_ps_refs.count(vals[0].u) != 0;
            else if (vals[0].type >= 10 && vals[0].type <= 12) match = want.count(st.inline_trie.get(vals[0].inline_id)) != 0;
            if (!match) return;
            st.ensure_last_boxes();
            for (const auto& b : st.last_boxes) {
                if (out4 && total < maxn) {
                    out4[4 * total + 0] = b[0]; out4[4 * total + 1] = b[1];
                    out4[4 * total + 2] = b[2]; out4[4 * total + 3] = b[3];
                }
                ++total;
            }
        });
    } catch (...) {
        return false;
    }
    total_out = total;
    return true;
}

static inline void push_box_i32(std::vector<int32_t>& v, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
    v.push_back(clamp_i32(std::min(x1, x2)));
    v.push_back(clamp_i32(std::min(y1, y2)));
    v.push_back(clamp_i32(std::max(x1, x2)));
    v.push_back(clamp_i32(std::max(y1, y2)));
}

struct LayerSlotMap {
    std::unordered_map<uint64_t, int32_t> map;
    int32_t last_l = INT32_MIN, last_d = INT32_MIN, last_slot = -1;

    static uint64_t pack(int32_t l, int32_t d) {
        return ((uint64_t)(uint32_t)l << 32) | (uint64_t)(uint32_t)d;
    }
    void init(const int32_t* layer_pairs, int32_t n_layers) {
        map.clear();
        map.reserve((size_t)std::max(1, n_layers) * 2);
        for (int32_t k = 0; k < n_layers; ++k) {
            const uint64_t key = pack(layer_pairs[2 * k + 0], layer_pairs[2 * k + 1]);
            if (map.find(key) == map.end()) map[key] = k;
        }
        last_l = INT32_MIN; last_d = INT32_MIN; last_slot = -1;
    }
    inline int32_t find(int32_t l, int32_t d) {
        if (l == last_l && d == last_d) return last_slot;
        last_l = l; last_d = d;
        auto it = map.find(pack(l, d));
        last_slot = (it != map.end()) ? it->second : -1;
        return last_slot;
    }
};

static inline void transform_box_ortho(int64_t bx1, int64_t by1, int64_t bx2, int64_t by2,
                                       bool mir, int rot90, int64_t px, int64_t py,
                                       int64_t& ox1, int64_t& oy1, int64_t& ox2, int64_t& oy2) {
    const int64_t ly1 = mir ? -by2 : by1;
    const int64_t ly2 = mir ? -by1 : by2;
    int64_t rx1 = bx1, ry1 = ly1, rx2 = bx2, ry2 = ly2;
    if (rot90 == 1)      { rx1 = -ly2; ry1 =  bx1; rx2 = -ly1; ry2 =  bx2; }
    else if (rot90 == 2) { rx1 = -bx2; ry1 = -ly2; rx2 = -bx1; ry2 = -ly1; }
    else if (rot90 == 3) { rx1 =  ly1; ry1 = -bx2; rx2 =  ly2; ry2 = -bx1; }
    ox1 = px + rx1; oy1 = py + ry1;
    ox2 = px + rx2; oy2 = py + ry2;
}

// Build in-memory non-signal shape cache once for strict OASIS data lakes (~14 MB on 688K-net lake).
static bool ensure_strict_nonsig_cache(const char* path) {
    if (G.nonsig_loaded && G.nonsig_path == path) return true;
    if (G.open_path.empty() || G.open_path != path || G.top_offset <= 0) return false;

    MappedOas M;
    std::string merr;
    if (!M.open(path, merr) || (size_t)G.top_offset >= M.n) return false;
    if (G.pn_defnet == UINT64_MAX && G.pn_defpin == UINT64_MAX) {
        G.clear_nonsig_cache();
        G.nonsig_loaded = true;
        G.nonsig_path   = path;
        return true;
    }

    std::unordered_map<uint64_t, int32_t> ps_to_net;
    std::unordered_map<std::string, int32_t> name_to_net;
    std::string nm;
    for (size_t i = 0; i < G.nets.size(); ++i) {
        const NetRec& nr = G.nets[i];
        if ((nr.flags & 31) == 0) continue; // skip plain SIGNAL nets
        if (nr.ps_ref != UINT32_MAX) ps_to_net[(uint64_t)nr.ps_ref] = (int32_t)i;
        else { G.str_trie.assign_to(nr.name_id, nm); name_to_net[nm] = (int32_t)i; }
    }

    G.clear_nonsig_cache();
    if (ps_to_net.empty() && name_to_net.empty() && G.pin_to_net_idx.empty()) {
        G.nonsig_loaded = true;
        G.nonsig_path   = path;
        return true;
    }

    TopCellStreamer st;
    st.track_boxes = true;
    st.defer_boxes = true;
    st.cell_bboxes = &G.cell_bboxes;
    uint64_t start_off = (uint64_t)G.top_offset;
    if (G.first_geom_off > 0 && G.first_geom_off < M.n) {
        start_off          = G.first_geom_off;
        st.relative        = G.first_geom_relative;
        st.seen_first_cell = true;
    }
    if (G.pn_defnet != UINT64_MAX) st.wanted_prop_nums.insert(G.pn_defnet);
    if (G.pn_defpin != UINT64_MAX) st.wanted_prop_nums.insert(G.pn_defpin);

    auto val_i64 = [&](const StreamVal& v) -> int64_t {
        if (v.type == 8) return (int64_t)v.u;
        if (v.type == 9) return v.i;
        if (v.type >= 10 && v.type <= 12) return as_i64(st.inline_trie.get(v.inline_id));
        return -1;
    };

    try {
        Reader r(M.p + start_off, M.n - (size_t)start_off, "top cell");
        st.parse(r, [&](int ptarget, bool by_num, uint64_t pnum, uint32_t pname_id, const std::vector<StreamVal>& vals) {
            if ((ptarget != 2 && ptarget != 3) || vals.empty()) return;
            const bool is_net = by_num ? (pnum == G.pn_defnet) : (st.inline_trie.get(pname_id) == dos::P_NET);
            const bool is_pin = !is_net && (by_num ? (pnum == G.pn_defpin) : (st.inline_trie.get(pname_id) == dos::P_PIN));
            if (!is_net && !is_pin) return;

            int32_t net_idx = -1;
            if (is_net) {
                if (vals[0].type >= 13 && vals[0].type <= 15) {
                    auto it = ps_to_net.find(vals[0].u);
                    if (it != ps_to_net.end()) net_idx = it->second;
                } else if (vals[0].type >= 10 && vals[0].type <= 12 && !name_to_net.empty()) {
                    auto it = name_to_net.find(st.inline_trie.get(vals[0].inline_id));
                    if (it != name_to_net.end()) net_idx = it->second;
                }
            } else {
                const int64_t pid = val_i64(vals[0]);
                auto pit = G.pin_to_net_idx.find(pid);
                if (pit != G.pin_to_net_idx.end() && (G.nets[(size_t)pit->second].flags & 31) != 0)
                    net_idx = pit->second;
            }
            if (net_idx < 0) return;

            if (ptarget == 2) {
                st.ensure_last_boxes();
                for (const auto& b : st.last_boxes) {
                    G.nonsig_own.push_back(CachedOwnBox{
                        net_idx, st.m_layer, st.m_datatype,
                        clamp_i32(std::min(b[0], b[2])), clamp_i32(std::min(b[1], b[3])),
                        clamp_i32(std::max(b[0], b[2])), clamp_i32(std::max(b[1], b[3]))
                    });
                }
            } else if (ptarget == 3 && st.place_cell_ref < G.cell_bboxes.size() && st.last_rot90 >= 0) {
                const uint32_t cref = (uint32_t)st.place_cell_ref;
                const int8_t r90 = (int8_t)st.last_rot90;
                const uint8_t mr = st.last_mir ? 1 : 0;
                st.last_rep().for_each([&](int64_t ox, int64_t oy) {
                    G.nonsig_vias.push_back(CachedViaInst{
                        net_idx, cref, clamp_i32(st.place_x + ox), clamp_i32(st.place_y + oy), r90, mr
                    });
                });
            }
        });
    } catch (...) {
        G.clear_nonsig_cache();
        return false;
    }

    G.nonsig_loaded = true;
    G.nonsig_path   = path;
    return true;
}

static bool try_fast_strict_layer_boxes(const char* path, const int32_t* sel_mask, int32_t nmask,
                                        int32_t hier_mode, const int32_t* layer_pairs, int32_t n_layers,
                                        bool non_signal_only, int32_t& total_out) {
    LayerSlotMap lmap;
    lmap.init(layer_pairs, n_layers);
    const int32_t inst_slot = lmap.find(-1, -1);
    const int32_t n = (int32_t)std::min<size_t>((size_t)nmask, G.nets.size());

    // Fast path 1: non-signal filter (Hide Signal Nets, VDD, VSS, CLOCK, Critical) -> < 3 ms from RAM cache!
    if (non_signal_only && ensure_strict_nonsig_cache(path)) {
        int32_t total = 0;
        for (const auto& b : G.nonsig_own) {
            if (b.net_idx < 0 || b.net_idx >= n || !sel_mask[b.net_idx]) continue;
            const int32_t sl = lmap.find(b.layer, b.dt);
            if (sl >= 0) {
                auto& out = G.layer_boxes[(size_t)sl];
                out.push_back(b.x1); out.push_back(b.y1); out.push_back(b.x2); out.push_back(b.y2);
                ++total;
            }
        }
        if (hier_mode == 0 && inst_slot >= 0) {
            auto& out = G.layer_boxes[(size_t)inst_slot];
            for (const auto& v : G.nonsig_vias) {
                if (v.net_idx < 0 || v.net_idx >= n || !sel_mask[v.net_idx]) continue;
                if (v.cell_ref >= G.cell_bboxes.size() || !G.cell_bboxes[v.cell_ref].valid) continue;
                const CellBBox& cb = G.cell_bboxes[v.cell_ref];
                int64_t x1, y1, x2, y2;
                transform_box_ortho(cb.x1, cb.y1, cb.x2, cb.y2, v.mir != 0, v.rot90, v.px, v.py, x1, y1, x2, y2);
                push_box_i32(out, x1, y1, x2, y2);
                ++total;
            }
        } else if (hier_mode == 2) {
            for (const auto& v : G.nonsig_vias) {
                if (v.net_idx < 0 || v.net_idx >= n || !sel_mask[v.net_idx]) continue;
                if (v.cell_ref >= G.via_cell_boxes.size()) continue;
                for (const auto& vb : G.via_cell_boxes[v.cell_ref]) {
                    const int32_t sl = lmap.find(vb.layer, vb.dt);
                    if (sl < 0) continue;
                    int64_t x1, y1, x2, y2;
                    transform_box_ortho(vb.x1, vb.y1, vb.x2, vb.y2, v.mir != 0, v.rot90, v.px, v.py, x1, y1, x2, y2);
                    push_box_i32(G.layer_boxes[(size_t)sl], x1, y1, x2, y2);
                    ++total;
                }
            }
        }
        total_out = total;
        return true;
    }

    // Fast path 2: general single-pass deferred-geometry stream (when arbitrary signal nets are selected)
    MappedOas M;
    std::string merr;
    if (!M.open(path, merr)) return false;

    const bool cached = (!G.open_path.empty() && G.open_path == path && G.top_offset > 0 && (size_t)G.top_offset < M.n);
    StrictTables T;
    uint64_t pn_defnet = UINT64_MAX, pn_defpin = UINT64_MAX;
    uint64_t start_off = 0;
    bool start_rel = false, start_seen = false;
    const std::vector<CellBBox>* bboxes = nullptr;
    if (cached) {
        pn_defnet = G.pn_defnet;
        pn_defpin = G.pn_defpin;
        bboxes    = &G.cell_bboxes;
        if (G.first_geom_off > 0 && G.first_geom_off < M.n) {
            start_off = G.first_geom_off; start_rel = G.first_geom_relative; start_seen = true;
        } else start_off = (uint64_t)G.top_offset;
    } else {
        if (!load_strict_header(path, M, T)) return false;
        for (const auto& kv : T.propnames) {
            if (kv.second == dos::P_NET) pn_defnet = kv.first;
            else if (kv.second == dos::P_PIN) pn_defpin = kv.first;
        }
        start_off = (uint64_t)T.top_offset;
        bboxes    = &T.cell_bboxes;
    }
    if (pn_defnet == UINT64_MAX && pn_defpin == UINT64_MAX) { total_out = 0; return true; }

    std::unordered_set<uint64_t> want_ps;
    std::unordered_set<std::string> want_names;
    bool need_ps_scan = false;
    std::string nm;
    for (int32_t i = 0; i < n; ++i) {
        if (!sel_mask[i]) continue;
        const NetRec& nr = G.nets[(size_t)i];
        if (cached && nr.ps_ref != UINT32_MAX) want_ps.insert((uint64_t)nr.ps_ref);
        else { G.str_trie.assign_to(nr.name_id, nm); want_names.insert(nm); need_ps_scan = true; }
    }
    if (want_ps.empty() && want_names.empty()) { total_out = 0; return true; }

    if (need_ps_scan) {
        if (cached && !load_strict_header(path, M, T)) return false;
        if (T.table_off[3] > 0 && T.table_off[3] < M.n) {
            uint64_t implicit = 0;
            size_t found = 0;
            auto rec = [&](Reader& r, uint8_t id) -> bool {
                if (id == 9) {
                    const uint64_t ref = implicit++;
                    std::string_view sv = r.str_view();
                    if (want_names.count(std::string(sv))) { want_ps.insert(ref); if (++found == want_names.size()) return false; }
                    return true;
                }
                if (id == 10) {
                    std::string_view sv = r.str_view();
                    const uint64_t ref = r.uint_();
                    if (want_names.count(std::string(sv))) { want_ps.insert(ref); if (++found == want_names.size()) return false; }
                    return true;
                }
                return false;
            };
            uint64_t off = T.table_off[3];
            if (M.p[off] != 34) {
                Reader r(M.p + off, M.n - (size_t)off, "PROPSTRING");
                while (!r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; if (!rec(r, id)) break; }
            } else {
                std::vector<uint8_t> buf;
                bool first = true;
                while (off < M.n && M.p[off] == 34 && found < want_names.size()) {
                    Reader h(M.p + off + 1, M.n - (size_t)off - 1, "PROPSTRING CBLOCK");
                    const uint64_t ct = h.uint_(), ulen = h.uint_(), clen = h.uint_();
                    if (ct != 0 || !oasis_codec::cblock_sizes_ok(ulen, clen)) return false;
                    h.need(clen);
                    if (!first) { int id0 = peek_cblock_id(h.p + h.off, clen); if (id0 != 0 && id0 != 9 && id0 != 10) break; }
                    if (!inflate_raw(h.p + h.off, clen, buf, ulen)) return false;
                    Reader r(buf.data(), buf.size(), "PROPSTRING");
                    bool more = true;
                    while (more && !r.eof()) { uint8_t id = r.u8(); if (id == 0) continue; more = rec(r, id); }
                    if (!more) break;
                    off += 1 + h.off + clen;
                    first = false;
                }
            }
        }
    }

    TopCellStreamer st;
    st.track_boxes = true;
    st.defer_boxes = true;
    st.cell_bboxes = bboxes;
    st.seen_first_cell = start_seen;
    st.relative = start_rel;
    if (pn_defnet != UINT64_MAX) st.wanted_prop_nums.insert(pn_defnet);
    if (pn_defpin != UINT64_MAX) st.wanted_prop_nums.insert(pn_defpin);

    auto val_i64 = [&](const StreamVal& v) -> int64_t {
        if (v.type == 8) return (int64_t)v.u;
        if (v.type == 9) return v.i;
        if (v.type >= 10 && v.type <= 12) return as_i64(st.inline_trie.get(v.inline_id));
        return -1;
    };

    int32_t total = 0;
    try {
        Reader r(M.p + start_off, M.n - (size_t)start_off, "top cell");
        st.parse(r, [&](int ptarget, bool by_num, uint64_t pnum, uint32_t pname_id, const std::vector<StreamVal>& vals) {
            if ((ptarget != 2 && ptarget != 3) || vals.empty()) return;
            const bool is_net = by_num ? (pnum == pn_defnet) : (st.inline_trie.get(pname_id) == dos::P_NET);
            const bool is_pin = !is_net && (by_num ? (pnum == pn_defpin) : (st.inline_trie.get(pname_id) == dos::P_PIN));
            if (!is_net && !is_pin) return;

            bool match = false;
            if (is_net) {
                if (vals[0].type >= 13 && vals[0].type <= 15) match = want_ps.count(vals[0].u) != 0;
                else if (vals[0].type >= 10 && vals[0].type <= 12 && !want_names.empty())
                    match = want_names.count(st.inline_trie.get(vals[0].inline_id)) != 0;
            } else if (cached) {
                auto pit = G.pin_to_net_idx.find(val_i64(vals[0]));
                if (pit != G.pin_to_net_idx.end() && pit->second < n && sel_mask[pit->second]) match = true;
            }
            if (!match) return;

            if (ptarget == 2) {
                const int32_t sl = lmap.find(st.m_layer, st.m_datatype);
                if (sl < 0) return;
                st.ensure_last_boxes();
                auto& out = G.layer_boxes[(size_t)sl];
                for (const auto& b : st.last_boxes) { push_box_i32(out, b[0], b[1], b[2], b[3]); ++total; }
            } else if (ptarget == 3) {
                if (hier_mode == 0 && inst_slot >= 0) {
                    st.ensure_last_boxes();
                    auto& out = G.layer_boxes[(size_t)inst_slot];
                    for (const auto& b : st.last_boxes) { push_box_i32(out, b[0], b[1], b[2], b[3]); ++total; }
                } else if (hier_mode == 2 && cached && st.place_cell_ref < G.via_cell_boxes.size() && st.last_rot90 >= 0) {
                    const auto& vbs = G.via_cell_boxes[(size_t)st.place_cell_ref];
                    if (vbs.empty()) return;
                    const bool mr = st.last_mir;
                    const int r90 = st.last_rot90;
                    st.last_rep().for_each([&](int64_t ox, int64_t oy) {
                        for (const auto& vb : vbs) {
                            const int32_t sl = lmap.find(vb.layer, vb.dt);
                            if (sl < 0) continue;
                            int64_t x1, y1, x2, y2;
                            transform_box_ortho(vb.x1, vb.y1, vb.x2, vb.y2, mr, r90, st.place_x + ox, st.place_y + oy, x1, y1, x2, y2);
                            push_box_i32(G.layer_boxes[(size_t)sl], x1, y1, x2, y2);
                            ++total;
                        }
                    });
                }
            }
        });
    } catch (...) {
        return false;
    }
    total_out = total;
    return true;
}

} // namespace

std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c);

extern "C" {

int32_t oas_nets_open(const char* path) { LDB_API_TRY
    G.clear();
    if (!path || !*path) { G.err = "empty path"; return -1; }

    if (!try_fast_strict_nets_open(path)) {
        G.clear();
        LdbFile* f = nullptr; ldb_file_t* h = nullptr;
        if (!open_lake_fallback(path, f, h, G.err)) return -1;

        const std::string top = top_cell_name(f);
        G.top_name = top;
        const LdbCell* topc = nullptr;
        for (auto& c : f->cells) if (c.name == top) { topc = &c; break; }
        if (!topc && !f->cells.empty()) topc = &f->cells.back();

        std::string use_s, up_s;
        if (topc) {
            for (auto& p : topc->properties) if (p.name == dos::P_NETREC) parse_netrec_prop(p, use_s, up_s);
        }
        if (G.nets.empty()) {
            for (auto& c : f->cells)
                for (auto& p : c.properties) {
                    if (p.name == dos::P_NETREC) parse_netrec_prop(p, use_s, up_s);
                    else if (p.name == "DEF_NET" && !p.values.empty())
                        add_net_rec(p.values[0], "", 0, p.values.size() > 1 ? as_i64(p.values[1]) : -1, 0, up_s);
                }
        }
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
    }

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

    G.recompute_categories();
    return (int32_t)G.nets.size();
 LDB_API_CATCH(-1) }

int32_t oas_nets_count(void) { LDB_API_TRY return (int32_t)G.nets.size();  LDB_API_CATCH(0) }
const char* oas_nets_name(int32_t i) { LDB_API_TRY
    static thread_local std::string tls_name;
    if (i < 0 || (size_t)i >= G.nets.size()) return "";
    G.str_trie.assign_to(G.nets[(size_t)i].name_id, tls_name);
    return tls_name.c_str();
 LDB_API_CATCH("") }
const char* oas_nets_use(int32_t i) { LDB_API_TRY
    static thread_local std::string tls_use;
    if (i < 0 || (size_t)i >= G.nets.size() || G.nets[(size_t)i].use_id == 0) return "";
    G.str_trie.assign_to(G.nets[(size_t)i].use_id, tls_use);
    return tls_use.c_str();
 LDB_API_CATCH("") }
int32_t oas_nets_flags(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].flags : 0;  LDB_API_CATCH(0) }
int64_t oas_nets_id(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].id : -1;  LDB_API_CATCH(-1) }
int32_t oas_nets_nconn(int32_t i) { LDB_API_TRY return (i >= 0 && (size_t)i < G.nets.size()) ? G.nets[(size_t)i].nconn : 0;  LDB_API_CATCH(0) }
void oas_nets_category_counts(int32_t* out6) { LDB_API_TRY
    if (!out6) return;
    for (int k = 0; k < 6; ++k) out6[k] = G.cat_counts[k];
 LDB_API_CATCH_VOID }
int64_t oas_nets_memory_bytes(int64_t* out_trie_bytes, int64_t* out_trie_nodes) { LDB_API_TRY
    const size_t tb = G.str_trie.memory_bytes() + G.upper_trie.memory_bytes();
    const size_t tn = G.str_trie.num_nodes() + G.upper_trie.num_nodes();
    if (out_trie_bytes) *out_trie_bytes = (int64_t)tb;
    if (out_trie_nodes) *out_trie_nodes = (int64_t)tn;
    size_t hb = G.extra_cache_bytes();
    for (int b = 0; b < 5; ++b) hb += G.hl_quads[b].capacity() * sizeof(int32_t);
    return (int64_t)(tb + G.upper_to_idx.capacity() * sizeof(int32_t) + G.nets.capacity() * sizeof(NetRec) + hb);
 LDB_API_CATCH(0) }
void oas_nets_close(void) { LDB_API_TRY G.clear();  LDB_API_CATCH_VOID }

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
    G.recompute_categories();
    size_t after = 0; for (auto& n : G.nets) if (n.flags & 16) ++after;
    if (after != before) G.clear_nonsig_cache();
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
    G.recompute_categories();
    size_t after = 0; for (auto& n : G.nets) if (n.flags & 16) ++after;
    if (after != before) G.clear_nonsig_cache();
    return (int32_t)(after - before);
 LDB_API_CATCH(-1) }

static int32_t shape_boxes_impl(const char* path, const std::unordered_set<std::string>& want, int64_t* out4, int32_t maxn) {
    int32_t fast_total = 0;
    if (try_fast_strict_shape_boxes(path, want, out4, maxn, fast_total)) return fast_total;

    LdbFile* f = nullptr; ldb_file_t* h = nullptr;
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o);
    o.flags = LDB_OPEN_PROPERTY | LDB_OPEN_LOW_MEMORY;
    o.large_cell_box_threshold = 100000;
    h = ldb_open_opts(path, &o, eb, sizeof eb);
    if (!h) { G.err = std::string("cannot open ") + path + ": " + eb; return -1; }
    f = (LdbFile*)h;
    const std::string top = top_cell_name(f);
    LdbCell* topc = nullptr;
    for (auto& c : f->cells) if (c.name == top) { topc = &c; break; }
    if (!topc && !f->cells.empty()) topc = &f->cells.back();
    if (!topc) { ldb_close(h); return 0; }
    std::vector<LdbBoxElem> decoded;
    const std::vector<LdbBoxElem>* boxes = &topc->boxes;
    if (boxes->empty() && (!topc->boxes_compact.empty() || topc->boxes_on_disk)) {
        decoded = ldb_load_boxes_on_demand(*topc);
        boxes = &decoded;
    }
    int32_t total = 0;
    auto emit = [&](int64_t x1,int64_t y1,int64_t x2,int64_t y2) {
        if (out4 && total < maxn) { out4[4*total+0]=x1; out4[4*total+1]=y1; out4[4*total+2]=x2; out4[4*total+3]=y2; }
        ++total;
    };
    auto emit_box = [&](size_t idx) {
        if (idx >= boxes->size()) return;
        const auto& b = (*boxes)[idx];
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
            for (size_t i = pr.elem_lo; i < hi && i < boxes->size(); ++i) emit_box(i);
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
    std::string nm;
    for (int32_t i = 0; i < n; ++i) {
        if (sel_mask[i]) {
            G.str_trie.assign_to(G.nets[(size_t)i].name_id, nm);
            want.insert(nm);
        }
    }
    if (want.empty()) return 0;
    return shape_boxes_impl(path, want, out4, maxn);
 LDB_API_CATCH(-1) }

int32_t oas_nets_build_highlight_mask(const char* path, const int32_t* sel_mask, int32_t nmask) { LDB_API_TRY
    G.clear_highlights();
    if (!path || !*path || !sel_mask || nmask <= 0) return 0;
    int32_t fast_total = 0;
    if (try_fast_strict_highlight_mask(path, sel_mask, nmask, fast_total)) return fast_total;

    // Fallback for non-strict files
    std::unordered_map<std::string, int> name_to_bucket;
    const int32_t n = (int32_t)std::min<size_t>((size_t)nmask, G.nets.size());
    std::string nm;
    for (int32_t i = 0; i < n; ++i) {
        if (sel_mask[i]) {
            G.str_trie.assign_to(G.nets[(size_t)i].name_id, nm);
            name_to_bucket[nm] = bucket_of_flags(G.nets[(size_t)i].flags);
        }
    }
    if (name_to_bucket.empty()) return 0;
    std::unordered_set<std::string> want;
    for (const auto& kv : name_to_bucket) want.insert(kv.first);
    const int32_t cnt = shape_boxes_impl(path, want, nullptr, 0);
    if (cnt <= 0) return cnt;
    std::vector<int64_t> tmp((size_t)cnt * 4);
    const int32_t got = shape_boxes_impl(path, want, tmp.data(), cnt);
    int def_bucket = name_to_bucket.begin()->second;
    for (int32_t i = 0; i < got; ++i)
        push_quad(G.hl_quads[def_bucket], tmp[4*i+0], tmp[4*i+1], tmp[4*i+2], tmp[4*i+3]);
    return got;
 LDB_API_CATCH(-1) }

int32_t oas_nets_highlight_bucket_count(int32_t bucket) { LDB_API_TRY
    if (bucket < 0 || bucket >= 5) return 0;
    return (int32_t)(G.hl_quads[bucket].size() / 8);
 LDB_API_CATCH(0) }

int32_t oas_nets_copy_highlight_bucket_quads(int32_t bucket, int32_t* out8, int32_t max_boxes) { LDB_API_TRY
    if (bucket < 0 || bucket >= 5 || !out8 || max_boxes <= 0) return 0;
    const int32_t avail = (int32_t)(G.hl_quads[bucket].size() / 8);
    const int32_t m = std::min(avail, max_boxes);
    if (m > 0) std::memcpy(out8, G.hl_quads[bucket].data(), (size_t)m * 8 * sizeof(int32_t));
    return m;
 LDB_API_CATCH(0) }

const char* oas_nets_top_cell(void) { LDB_API_TRY
    return G.top_name.c_str();
 LDB_API_CATCH("") }

int32_t oas_nets_build_layer_boxes(const char* path,
                                   const int32_t* sel_mask, int32_t nmask,
                                   int32_t hier_mode,
                                   const int32_t* layer_pairs, int32_t n_layers,
                                   int32_t non_signal_only) { LDB_API_TRY
    G.clear_layer_boxes();
    if (!path || !*path || !sel_mask || nmask <= 0 || !layer_pairs || n_layers <= 0) return 0;
    G.layer_boxes.resize((size_t)n_layers);

    int32_t fast_total = 0;
    if (try_fast_strict_layer_boxes(path, sel_mask, nmask, hier_mode, layer_pairs, n_layers,
                                    non_signal_only != 0, fast_total))
        return fast_total;

    // Fallback for non-strict files
    LayerSlotMap lmap;
    lmap.init(layer_pairs, n_layers);
    const int32_t inst_slot = lmap.find(-1, -1);

    std::unordered_set<std::string> want;
    const int32_t n = (int32_t)std::min<size_t>((size_t)nmask, G.nets.size());
    std::string nm;
    for (int32_t i = 0; i < n; ++i) {
        if (sel_mask[i]) { G.str_trie.assign_to(G.nets[(size_t)i].name_id, nm); want.insert(nm); }
    }
    if (want.empty()) return 0;

    LdbFile* f = nullptr; ldb_file_t* h = nullptr;
    char eb[512] = {0};
    ldb_open_opts_t o; memset(&o, 0, sizeof o);
    o.flags = LDB_OPEN_PROPERTY | LDB_OPEN_LOW_MEMORY;
    o.large_cell_box_threshold = 100000;
    h = ldb_open_opts(path, &o, eb, sizeof eb);
    if (!h) { G.err = std::string("cannot open ") + path + ": " + eb; return -1; }
    f = (LdbFile*)h;
    const std::string top = top_cell_name(f);
    LdbCell* topc = nullptr;
    std::unordered_map<std::string, LdbCell*> cell_by_name;
    for (auto& c : f->cells) {
        cell_by_name[c.name] = &c;
        if (c.name == top) topc = &c;
    }
    if (!topc && !f->cells.empty()) topc = &f->cells.back();
    if (!topc) { ldb_close(h); return 0; }

    std::vector<LdbBoxElem> decoded;
    const std::vector<LdbBoxElem>* boxes = &topc->boxes;
    if (boxes->empty() && (!topc->boxes_compact.empty() || topc->boxes_on_disk)) {
        decoded = ldb_load_boxes_on_demand(*topc);
        boxes = &decoded;
    }
    int32_t total = 0;
    for (const auto& pr : topc->properties) {
        if (pr.name != dos::P_NET || pr.values.empty() || !want.count(pr.values[0])) continue;
        if (pr.elem_kind == 0) {
            const size_t hi = pr.elem_hi ? pr.elem_hi : (pr.elem_lo + 1);
            for (size_t i = pr.elem_lo; i < hi && i < boxes->size(); ++i) {
                const auto& b = (*boxes)[i];
                const int32_t sl = lmap.find(b.layer, b.datatype);
                if (sl >= 0) { push_box_i32(G.layer_boxes[(size_t)sl], b.x1, b.y1, b.x2, b.y2); ++total; }
            }
        } else if (pr.elem_kind == 1) {
            const size_t hi = pr.elem_hi ? pr.elem_hi : (pr.elem_lo + 1);
            for (size_t i = pr.elem_lo; i < hi && i < topc->polys.size(); ++i) {
                const auto& p = topc->polys[i];
                const int32_t sl = lmap.find(p.layer, p.datatype);
                if (sl < 0 || p.pts.empty()) continue;
                std::vector<Pt> vpts; vpts.reserve(p.pts.size());
                for (const auto& q : p.pts) vpts.push_back({ q.x, q.y });
                std::vector<Rect> prs;
                if (p.kind == 1 && p.width > 0 && ldbgeom::path_to_rects(vpts, p.width / 2, p.ext_begin, p.ext_end, prs)) {
                    for (const auto& r : prs) { push_box_i32(G.layer_boxes[(size_t)sl], r[0], r[1], r[2], r[3]); ++total; }
                } else {
                    int64_t x1 = p.pts[0].x, y1 = p.pts[0].y, x2 = x1, y2 = y1;
                    for (const auto& q : p.pts) { x1 = std::min(x1, q.x); y1 = std::min(y1, q.y); x2 = std::max(x2, q.x); y2 = std::max(y2, q.y); }
                    if (p.kind == 1 && p.width > 0) { int64_t hw = p.width / 2; x1 -= hw; y1 -= hw; x2 += hw; y2 += hw; }
                    push_box_i32(G.layer_boxes[(size_t)sl], x1, y1, x2, y2); ++total;
                }
            }
        }
    }
    if (hier_mode == 0 || hier_mode == 2) {
        for (const auto& inst : topc->instances) {
            bool match = false;
            for (const auto& kv : inst.info().propv) {
                if (kv.first == dos::P_NET && !kv.second.empty() && want.count(kv.second[0])) { match = true; break; }
            }
            if (!match) continue;
            auto cit = cell_by_name.find(inst.ref_name.str());
            if (cit == cell_by_name.end()) continue;
            LdbCell* vc = cit->second;
            int q = (int)std::llround(inst.tr.angle_deg / 90.0);
            if (std::fabs(inst.tr.mag - 1.0) >= 1e-9 || std::fabs(inst.tr.angle_deg - 90.0 * q) >= 1e-6) continue;
            const int r90 = ((q % 4) + 4) % 4;
            const bool mr = inst.tr.mirror_x != 0;
            std::vector<LdbBoxElem> vdec;
            const std::vector<LdbBoxElem>* vboxes = &vc->boxes;
            if (vboxes->empty() && (!vc->boxes_compact.empty() || vc->boxes_on_disk)) {
                vdec = ldb_load_boxes_on_demand(*vc);
                vboxes = &vdec;
            }
            if (vboxes->empty()) continue;
            const int64_t cols = std::max<int64_t>(1, inst.tr.cols);
            const int64_t rows = std::max<int64_t>(1, inst.tr.rows);
            if (hier_mode == 0 && inst_slot >= 0) {
                int64_t bx1 = (*vboxes)[0].x1, by1 = (*vboxes)[0].y1, bx2 = (*vboxes)[0].x2, by2 = (*vboxes)[0].y2;
                for (const auto& vb : *vboxes) { bx1 = std::min(bx1, vb.x1); by1 = std::min(by1, vb.y1); bx2 = std::max(bx2, vb.x2); by2 = std::max(by2, vb.y2); }
                for (int64_t rr = 0; rr < rows; ++rr) for (int64_t cc = 0; cc < cols; ++cc) {
                    const int64_t px = inst.tr.ox + cc * inst.tr.dx + rr * inst.tr.row_dx;
                    const int64_t py = inst.tr.oy + cc * inst.tr.dy + rr * inst.tr.row_dy;
                    int64_t x1, y1, x2, y2;
                    transform_box_ortho(bx1, by1, bx2, by2, mr, r90, px, py, x1, y1, x2, y2);
                    push_box_i32(G.layer_boxes[(size_t)inst_slot], x1, y1, x2, y2); ++total;
                }
            } else if (hier_mode == 2) {
                for (int64_t rr = 0; rr < rows; ++rr) for (int64_t cc = 0; cc < cols; ++cc) {
                    const int64_t px = inst.tr.ox + cc * inst.tr.dx + rr * inst.tr.row_dx;
                    const int64_t py = inst.tr.oy + cc * inst.tr.dy + rr * inst.tr.row_dy;
                    for (const auto& vb : *vboxes) {
                        const int32_t sl = lmap.find(vb.layer, vb.datatype);
                        if (sl < 0) continue;
                        int64_t x1, y1, x2, y2;
                        transform_box_ortho(vb.x1, vb.y1, vb.x2, vb.y2, mr, r90, px, py, x1, y1, x2, y2);
                        push_box_i32(G.layer_boxes[(size_t)sl], x1, y1, x2, y2); ++total;
                    }
                }
            }
        }
    }
    ldb_close(h);
    return total;
 LDB_API_CATCH(-1) }

int32_t oas_nets_layer_box_count(int32_t layer_slot) { LDB_API_TRY
    if (layer_slot < 0 || (size_t)layer_slot >= G.layer_boxes.size()) return 0;
    return (int32_t)(G.layer_boxes[(size_t)layer_slot].size() / 4);
 LDB_API_CATCH(0) }

int32_t oas_nets_copy_layer_boxes_i32(int32_t layer_slot, int32_t* out_xyxy4, int32_t max_boxes) { LDB_API_TRY
    if (layer_slot < 0 || (size_t)layer_slot >= G.layer_boxes.size() || !out_xyxy4 || max_boxes <= 0) return 0;
    const auto& v = G.layer_boxes[(size_t)layer_slot];
    const int32_t avail = (int32_t)(v.size() / 4);
    const int32_t m = std::min(avail, max_boxes);
    if (m > 0) std::memcpy(out_xyxy4, v.data(), (size_t)m * 4 * sizeof(int32_t));
    return m;
 LDB_API_CATCH(0) }

} // extern "C"
