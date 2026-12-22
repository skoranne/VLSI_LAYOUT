// db_oascheck: integrity check of an OASIS file of any size in constant memory.
//
//   db_oascheck file.oas          exit 0 consistent, 1 inconsistent, 2 unreadable
//
// The file is mapped, not loaded; CBLOCKs are inflated one at a time (oasis_rec scanner, which is
// independent of the writer). Checked:
//   * the END validation signature (CRC32 or CHECKSUM32) against the file's bytes;
//   * every record decodes (any malformed record or CBLOCK stops the scan);
//   * every cell, text-string, property-name and property-string reference number used by a record
//     is below the number of entries of its name table (implicit numbering), i.e. no dangling
//     reference;
//   * a DEF2OASIS data lake (file property DEF2OASIS): the net / component / pin counts of the
//     global property against the DEF_NETREC, DEF_COMP + DEF_COMPREC and DEF_PINREC records found.
// Prints the record counts by type.
#include "oasis_rec.hpp"
#include <zlib.h>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

// The unsigned-integer values (type 8) of a PROPERTY record that carries its own name and values.
static bool prop_uints(const uint8_t* p, size_t len, uint64_t& name_ref, std::vector<uint64_t>& u) {
    size_t q = 1;
    auto uv = [&]() -> uint64_t { uint64_t v = 0; for (int sh = 0; q < len && sh < 64; sh += 7) { const uint8_t b = p[q++]; v |= (uint64_t)(b & 0x7f) << sh; if (!(b & 0x80)) break; } return v; };
    if (len < 2 || p[0] != 28) return false;
    const uint8_t info = p[q++];
    if ((info & 0x06) != 0x06 || (info & 0x08)) return false;      // name by reference number, own values
    name_ref = uv();
    uint64_t n = info >> 4; if (n == 15) n = uv();
    u.clear();
    for (uint64_t k = 0; k < n && q < len; ++k) {
        const uint64_t t = uv();
        if (t == 8) u.push_back(uv());
        else if (t == 9 || (t >= 13 && t <= 15)) uv();
        else if (t >= 10 && t <= 12) { const uint64_t l = uv(); q += (size_t)l; }
        else if (t <= 1) uv();
        else if (t <= 3) uv();
        else if (t <= 5) { uv(); uv(); }
        else if (t == 6) q += 4;
        else if (t == 7) q += 8;
        else return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc != 2) { fprintf(stderr, "usage: db_oascheck file.oas\n"); return 2; }
    int fd = open(argv[1], O_RDONLY);
    struct stat st {};
    if (fd < 0 || fstat(fd, &st) != 0 || st.st_size < 13 + 256) { fprintf(stderr, "db_oascheck: cannot read %s\n", argv[1]); return 2; }
    const size_t n = (size_t)st.st_size;
    void* m = mmap(nullptr, n, PROT_READ, MAP_PRIVATE, fd, 0);
    if (m == MAP_FAILED) { fprintf(stderr, "db_oascheck: cannot map %s\n", argv[1]); return 2; }
    const uint8_t* d = (const uint8_t*)m;
    madvise(m, n, MADV_SEQUENTIAL);
    int bad = 0;

    // ---- validation signature (14.4, 14.5): scheme byte and signature are the last bytes of END
    const uint8_t* end = d + n - 256;
    if (end[0] != 2) { printf("FAIL  no END record 256 bytes before the end of the file\n"); return 1; }
    int scheme = -1; size_t sig_at = 0;
    if (d[n - 5] == 1 || d[n - 5] == 2) { scheme = d[n - 5]; sig_at = n - 4; }
    else if (d[n - 1] == 0) scheme = 0;
    if (scheme > 0) {
        uint32_t want; memcpy(&want, d + sig_at, 4);
        uint32_t got = 0;
        if (scheme == 1) {
            got = (uint32_t)crc32(0L, Z_NULL, 0);
            for (size_t o = 0; o < sig_at;) { const size_t k = std::min<size_t>(sig_at - o, (size_t)1 << 30); got = (uint32_t)crc32(got, d + o, (uInt)k); o += k; }
        } else for (size_t o = 0; o < sig_at; ++o) got += d[o];
        if (got == want) printf("PASS  %s 0x%08x over %zu bytes\n", scheme == 1 ? "CRC32" : "CHECKSUM32", got, sig_at);
        else { printf("FAIL  %s: file says 0x%08x, bytes give 0x%08x\n", scheme == 1 ? "CRC32" : "CHECKSUM32", want, got); ++bad; }
    } else printf("NOTE  no validation signature (scheme %d)\n", scheme);

    // ---- records
    std::map<uint8_t, uint64_t> ids;
    uint64_t n_cellname = 0, n_text = 0, n_pname = 0, n_pstr = 0;
    uint64_t max_ref[5] = {0, 0, 0, 0, 0}; bool has_ref[5] = {false, false, false, false, false};
    bool explicit_names = false;
    std::vector<std::string> pnames;
    std::map<uint64_t, uint64_t> by_pname;       // property-name reference number -> PROPERTY records
    uint64_t last_pn = 0; bool have_pn = false;
    uint64_t shapes = 0, placements = 0;
    std::vector<std::pair<uint64_t, std::vector<uint64_t>>> file_props;   // before the first cell
    bool seen_cell = false;
    oasis_rec::FileInfo info;
    try {
        oasis_rec::scan(d, n, false, [&](const oasis_rec::Record& r) {
            ++ids[r.id];
            if (r.id == 13 || r.id == 14) seen_cell = true;
            if (r.id == 28 && !seen_cell && file_props.size() < 64) {
                uint64_t nr; std::vector<uint64_t> u;
                if (prop_uints(r.data, r.len, nr, u)) file_props.push_back({nr, u});
            }
            switch (r.id) {
            case 3: case 4: ++n_cellname; explicit_names |= r.id == 4; break;
            case 5: case 6: ++n_text; explicit_names |= r.id == 6; break;
            case 7: case 8: ++n_pname; explicit_names |= r.id == 8; if (r.id == 7) pnames.push_back(r.name); break;
            case 9: case 10: ++n_pstr; explicit_names |= r.id == 10; break;
            case 17: case 18: ++placements; break;
            case 20: case 21: case 22: case 23: case 24: case 25: case 26: case 27: ++shapes; break;
            default: break;
            }
            for (auto& f : r.refs) {
                int k = -1;
                switch (f.kind) {
                case oasis_rec::REF_CELL_NUM: k = 0; break;
                case oasis_rec::REF_TEXT_NUM: k = 1; break;
                case oasis_rec::REF_PROPNAME_NUM: k = 2; last_pn = f.num; have_pn = true; break;
                case oasis_rec::REF_PROPSTR_NUM: k = 3; break;
                default: break;
                }
                if (k >= 0) { if (!has_ref[k] || f.num > max_ref[k]) max_ref[k] = f.num; has_ref[k] = true; }
            }
            if ((r.id == 28 || r.id == 29) && have_pn) ++by_pname[last_pn];
        }, info);
    } catch (const oasis_codec::ParseError& e) {
        printf("FAIL  record scan: %s\n", e.msg.c_str());
        return 1;
    }
    printf("PASS  %zu records decode; %zu CBLOCKs, %zu -> %zu bytes (%.2fx)\n", info.records, info.cblocks, info.cblock_comp_bytes,
           info.cblock_uncomp_bytes, info.cblock_comp_bytes ? (double)info.cblock_uncomp_bytes / (double)info.cblock_comp_bytes : 0.0);
    printf("      cells %" PRIu64 ", placements %" PRIu64 ", shapes %" PRIu64 ", properties %" PRIu64 " (+%" PRIu64 " repeats)\n",
           ids[13] + ids[14], placements, shapes, ids[28], ids[29]);
    const char* tn[4] = {"CELLNAME", "TEXTSTRING", "PROPNAME", "PROPSTRING"};
    const uint64_t cnt[4] = {n_cellname, n_text, n_pname, n_pstr};
    if (explicit_names) printf("NOTE  explicit reference numbers in a name table: reference ranges not checked\n");
    else for (int k = 0; k < 4; ++k) {
        if (!has_ref[k]) { printf("PASS  %s: %" PRIu64 " entries, no references\n", tn[k], cnt[k]); continue; }
        if (max_ref[k] < cnt[k]) printf("PASS  %s: %" PRIu64 " entries, highest reference %" PRIu64 "\n", tn[k], cnt[k], max_ref[k]);
        else { printf("FAIL  %s: %" PRIu64 " entries, but reference %" PRIu64 " is used\n", tn[k], cnt[k], max_ref[k]); ++bad; }
    }
    // ---- data-lake counts
    auto count_of = [&](const char* nm) -> uint64_t {
        for (size_t i = 0; i < pnames.size(); ++i) if (pnames[i] == nm) { auto it = by_pname.find(i); return it == by_pname.end() ? 0 : it->second; }
        return 0;
    };
    bool lake = false;
    for (auto& s : pnames) if (s == "DEF2OASIS") lake = true;
    if (lake && !explicit_names) {
        printf("LAKE  DEF_NETREC %" PRIu64 ", DEF_COMP %" PRIu64 ", DEF_COMPREC %" PRIu64 ", DEF_PINREC %" PRIu64 ", DEF_NET %" PRIu64 ", DEF_WSEG %" PRIu64 ", DEF_PIN %" PRIu64 "\n",
               count_of("DEF_NETREC"), count_of("DEF_COMP"), count_of("DEF_COMPREC"), count_of("DEF_PINREC"), count_of("DEF_NET"), count_of("DEF_WSEG"), count_of("DEF_PIN"));
        // DEF2OASIS [schema, writer, version, design, units, nets, components, pins]: its integers
        for (auto& fp : file_props) {
            if (fp.first >= pnames.size() || pnames[fp.first] != "DEF2OASIS" || fp.second.size() < 5) continue;
            const uint64_t nn = fp.second[2], nc = fp.second[3], np = fp.second[4];
            const bool ok = nn == count_of("DEF_NETREC") && nc == count_of("DEF_COMP") + count_of("DEF_COMPREC") && np == count_of("DEF_PINREC");
            printf("%s  DEF2OASIS property: %" PRIu64 " nets, %" PRIu64 " components, %" PRIu64 " pins%s\n", ok ? "PASS" : "FAIL", nn, nc, np,
                   ok ? " = the records found" : " differ from the records found");
            if (!ok) ++bad;
        }
    }
    printf("%s  %s\n", bad ? "FAIL" : "PASS", argv[1]);
    return bad ? 1 : 0;
}
