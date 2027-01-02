#pragma once
// Append-only string table with exact de-duplication, for name tables of 10^8 and more strings.
//
//   * The strings live in an arena of 64 MiB blocks, each entry a 4-byte length and the bytes. The
//     first ram_bytes of the arena are anonymous memory; the blocks after that are mapped from a
//     temporary file (created in spill_dir and unlinked at once), so the kernel can write them out
//     and drop them under memory pressure: the table "spills over" to disk without a second code path.
//   * The index is open addressing with 12 bytes a slot: 40 bits of arena position, a 24-bit hash tag
//     and a 32-bit reference number. A lookup compares the stored string only when the tag matches, so
//     a new string touches the arena about once in 2^24 probes and the result is exact (no string is
//     ever identified by its hash alone).
//   * Reference numbers are 0, 1, 2, ... in order of first appearance; for_each walks them in that order.
//
// Memory for n strings of mean length L: n * (L + 4) arena bytes (RAM up to ram_bytes) + 12 bytes *
// slots, slots = the power of two with load <= 3/4 (16 .. 32 bytes a string).
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <sys/mman.h>
#include <unistd.h>

namespace ldbstr {

// Compact prefix-compressed Patricia Radix Trie for VLSI layout/property/net/instance strings.
//
//   * Common prefixes (e.g. hierarchical instance/net paths, `_0000001_`..`_3936358_`,
//     `( _123456_ A1 )`, standard-cell prefixes) are stored once in 4 MiB anonymous-mmap arena
//     slabs; splitting an existing edge re-slices existing arena bytes with zero copying.
//   * Each trie node is 12 bytes (`parent`, 39-bit arena offset, 16-bit edge length with overflow
//     map for >= 65535 B strings, `first_byte`, `terminal` bit). Node 0 is root ("").
//   * Transitions `(parent, first_byte) -> child` live in a flat 8-byte/slot open-addressed table
//     with zero tombstones (edge splits overwrite target in place and add two fresh child edges).
//   * Interned IDs are stable 32-bit node indices (`0` = empty string `""`).
class RadixTrie {
public:
    RadixTrie() = default;
    ~RadixTrie() { clear(); }
    RadixTrie(const RadixTrie&) = delete;
    RadixTrie& operator=(const RadixTrie&) = delete;
    RadixTrie(RadixTrie&& o) noexcept { move_from(std::move(o)); }
    RadixTrie& operator=(RadixTrie&& o) noexcept {
        if (this != &o) { clear(); move_from(std::move(o)); }
        return *this;
    }

    uint32_t intern(std::string_view sv) { return intern(sv.data(), sv.size()); }
    uint32_t intern(const char* s, size_t n) {
        ensure_root();
        if (n == 0) {
            if (!(nodes_[0].flags & 1u)) { nodes_[0].flags |= 1u; ++n_strings_; }
            return 0;
        }
        uint32_t cur = 0;
        size_t pos = 0;
        while (pos < n) {
            if (edge_cap_ == 0) rehash_edges(1024);
            else if ((n_edges_ + 2) * 4 > edge_cap_ * 3) rehash_edges(edge_cap_ * 2);

            const uint8_t fb = (uint8_t)s[pos];
            size_t eslot = 0;
            const uint32_t child = find_edge(cur, fb, eslot);
            if (child == 0) {
                const size_t rem = n - pos;
                const uint64_t off = append_bytes(s + pos, rem);
                const uint32_t leaf = add_node(cur, off, rem, fb, true);
                edges_[eslot] = pack_edge(cur, fb, leaf);
                ++n_edges_;
                ++n_strings_;
                return leaf;
            }
            const uint64_t child_off = node_off(nodes_[child]);
            const size_t elen = node_len(child);
            const char* ep = arena_at(child_off);
            const size_t rem = n - pos;
            const size_t lim = elen < rem ? elen : rem;
            size_t k = 1; // first_byte already matched
            while (k < lim && ep[k] == s[pos + k]) ++k;
            if (k == elen) {
                pos += elen;
                cur = child;
                continue;
            }
            // Split child edge at k: [0..k) becomes mid, [k..elen) stays on child (zero arena copy).
            const bool mid_term = (pos + k == n);
            const uint32_t mid = add_node(cur, child_off, k, (uint8_t)ep[0], mid_term);
            edges_[eslot] = pack_edge(cur, fb, mid);

            const uint8_t child_fb = (uint8_t)ep[k];
            set_node(child, mid, child_off + k, elen - k, child_fb, (nodes_[child].flags & 1u) != 0);
            insert_fresh_edge(mid, child_fb, child);

            if (mid_term) {
                ++n_strings_;
                return mid;
            }
            const size_t tail_len = n - (pos + k);
            const uint8_t leaf_fb = (uint8_t)s[pos + k];
            const uint64_t leaf_off = append_bytes(s + pos + k, tail_len);
            const uint32_t leaf = add_node(mid, leaf_off, tail_len, leaf_fb, true);
            insert_fresh_edge(mid, leaf_fb, leaf);
            ++n_strings_;
            return leaf;
        }
        if (!(nodes_[cur].flags & 1u)) { nodes_[cur].flags |= 1u; ++n_strings_; }
        return cur;
    }

    // Lookup without inserting; returns -1 if absent or non-terminal, >= 0 node id otherwise.
    int64_t find_id(std::string_view sv) const { return find_id(sv.data(), sv.size()); }
    int64_t find_id(const char* s, size_t n) const {
        if (nodes_.empty()) return -1;
        if (n == 0) return (nodes_[0].flags & 1u) ? 0 : -1;
        if (edge_cap_ == 0) return -1;
        uint32_t cur = 0;
        size_t pos = 0;
        while (pos < n) {
            size_t eslot = 0;
            const uint32_t child = find_edge(cur, (uint8_t)s[pos], eslot);
            if (child == 0) return -1;
            const size_t elen = node_len(child);
            if (elen > n - pos) return -1;
            if (elen > 1 && std::memcmp(arena_at(node_off(nodes_[child])) + 1, s + pos + 1, elen - 1) != 0) return -1;
            pos += elen;
            cur = child;
        }
        return (nodes_[cur].flags & 1u) ? (int64_t)cur : -1;
    }

    size_t length(uint32_t id) const {
        if (id == 0 || id >= nodes_.size()) return 0;
        size_t total = 0;
        for (uint32_t u = id; u != 0; u = nodes_[u].parent) total += node_len(u);
        return total;
    }

    bool equals(uint32_t id, std::string_view sv) const {
        if (id == 0) return sv.empty();
        if (id >= nodes_.size()) return false;
        size_t pos = sv.size();
        for (uint32_t u = id; u != 0; u = nodes_[u].parent) {
            const size_t el = node_len(u);
            if (el > pos) return false;
            pos -= el;
            if (std::memcmp(sv.data() + pos, arena_at(node_off(nodes_[u])), el) != 0) return false;
        }
        return pos == 0;
    }

    void assign_to(uint32_t id, std::string& out) const {
        if (id == 0 || id >= nodes_.size()) { out.clear(); return; }
        size_t pos = length(id);
        out.resize(pos);
        char* dst = &out[0];
        for (uint32_t u = id; u != 0; u = nodes_[u].parent) {
            const size_t el = node_len(u);
            pos -= el;
            std::memcpy(dst + pos, arena_at(node_off(nodes_[u])), el);
        }
    }

    std::string get(uint32_t id) const {
        std::string s;
        assign_to(id, s);
        return s;
    }

    size_t num_strings() const { return n_strings_; }
    size_t num_nodes() const { return nodes_.size(); }
    size_t arena_bytes() const { return bytes_; }
    size_t memory_bytes() const {
        return bytes_ + nodes_.capacity() * sizeof(Node) + edges_.capacity() * sizeof(uint64_t) +
               base_.capacity() * sizeof(char*) + huge_len_.size() * 32;
    }

    void clear() {
        for (auto& b : blocks_) if (b.p) munmap(b.p, b.len);
        blocks_.clear();
        base_.clear();
        std::vector<Node>().swap(nodes_);
        std::vector<uint64_t>().swap(edges_);
        huge_len_.clear();
        end_ = cur_end_ = bytes_ = 0;
        n_strings_ = n_edges_ = edge_cap_ = 0;
    }

private:
    static constexpr uint64_t kBlockShift = 22;
    static constexpr uint64_t kBlock = 1ull << kBlockShift;   // 4 MiB slabs
    static constexpr uint64_t kChildMask = 0xFFFFFFFull;      // up to 268M nodes

    struct Block { char* p; size_t len; };
    struct Node {
        uint32_t parent;
        uint32_t off_lo;
        uint16_t len16;
        uint8_t  first_byte;
        uint8_t  flags; // bit 0: terminal, bits 1..7: arena offset bits 32..38 (512 GiB)
    };
    static_assert(sizeof(Node) == 12, "RadixTrie::Node must be 12 bytes");

    void move_from(RadixTrie&& o) noexcept {
        blocks_ = std::move(o.blocks_);
        base_ = std::move(o.base_);
        nodes_ = std::move(o.nodes_);
        edges_ = std::move(o.edges_);
        huge_len_ = std::move(o.huge_len_);
        end_ = o.end_; cur_end_ = o.cur_end_; bytes_ = o.bytes_;
        n_strings_ = o.n_strings_; n_edges_ = o.n_edges_; edge_cap_ = o.edge_cap_;
        o.end_ = o.cur_end_ = o.bytes_ = 0;
        o.n_strings_ = o.n_edges_ = o.edge_cap_ = 0;
    }

    void ensure_root() {
        if (nodes_.empty()) nodes_.push_back(Node{ 0, 0, 0, 0, 0 });
    }

    static uint64_t mix64(uint64_t x) {
        x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ull;
        x ^= x >> 27; x *= 0x94d049bb133111ebull;
        return x ^ (x >> 31);
    }
    static uint64_t pack_hi(uint32_t parent, uint8_t fb) {
        return (((uint64_t)(parent + 1) << 8) | (uint64_t)fb) << 28;
    }
    static uint64_t pack_edge(uint32_t parent, uint8_t fb, uint32_t child) {
        return pack_hi(parent, fb) | ((uint64_t)child & kChildMask);
    }

    uint32_t find_edge(uint32_t parent, uint8_t fb, size_t& slot_out) const {
        const uint64_t hi = pack_hi(parent, fb);
        const size_t mask = edge_cap_ - 1;
        size_t i = (size_t)mix64(hi >> 28) & mask;
        for (;;) {
            const uint64_t v = edges_[i];
            if (v == 0) { slot_out = i; return 0; }
            if ((v & ~kChildMask) == hi) { slot_out = i; return (uint32_t)(v & kChildMask); }
            i = (i + 1) & mask;
        }
    }

    void insert_fresh_edge(uint32_t parent, uint8_t fb, uint32_t child) {
        size_t slot = 0;
        find_edge(parent, fb, slot);
        edges_[slot] = pack_edge(parent, fb, child);
        ++n_edges_;
    }

    void rehash_edges(size_t new_cap) {
        std::vector<uint64_t> old;
        old.swap(edges_);
        edges_.assign(new_cap, 0);
        edge_cap_ = new_cap;
        const size_t mask = new_cap - 1;
        for (uint64_t v : old) {
            if (v == 0) continue;
            size_t i = (size_t)mix64(v >> 28) & mask;
            while (edges_[i] != 0) i = (i + 1) & mask;
            edges_[i] = v;
        }
    }

    static uint64_t node_off(const Node& nd) {
        return (uint64_t)nd.off_lo | ((uint64_t)(nd.flags >> 1) << 32);
    }
    size_t node_len(uint32_t id) const {
        const uint16_t l = nodes_[id].len16;
        if (l != 0xFFFFu) return l;
        auto it = huge_len_.find(id);
        return it == huge_len_.end() ? 0 : it->second;
    }
    const char* arena_at(uint64_t pos) const {
        return base_[(size_t)(pos >> kBlockShift)] + (pos & (kBlock - 1));
    }

    void set_node(uint32_t id, uint32_t parent, uint64_t off, size_t len, uint8_t fb, bool term) {
        Node& nd = nodes_[id];
        nd.parent = parent;
        nd.off_lo = (uint32_t)(off & 0xFFFFFFFFull);
        nd.first_byte = fb;
        nd.flags = (uint8_t)((term ? 1u : 0u) | (((off >> 32) & 0x7Full) << 1));
        if (len < 0xFFFFu) {
            nd.len16 = (uint16_t)len;
            if (!huge_len_.empty()) huge_len_.erase(id);
        } else {
            nd.len16 = 0xFFFFu;
            huge_len_[id] = len;
        }
    }

    uint32_t add_node(uint32_t parent, uint64_t off, size_t len, uint8_t fb, bool term) {
        const uint32_t id = (uint32_t)nodes_.size();
        nodes_.push_back(Node{ 0, 0, 0, 0, 0 });
        set_node(id, parent, off, len, fb, term);
        return id;
    }

    uint64_t append_bytes(const char* s, size_t n) {
        const uint64_t need = (uint64_t)n;
        if (blocks_.empty() || end_ + need > cur_end_) {
            const uint64_t len = ((need + kBlock - 1) / kBlock) * kBlock;
            void* p = mmap(nullptr, (size_t)len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (p == MAP_FAILED) throw std::bad_alloc();
            const uint64_t first = (uint64_t)base_.size() * kBlock;
            for (uint64_t o = 0; o < len; o += kBlock) base_.push_back((char*)p + o);
            blocks_.push_back({ (char*)p, (size_t)len });
            end_ = first;
            cur_end_ = first + len;
        }
        const uint64_t pos = end_;
        std::memcpy(const_cast<char*>(arena_at(pos)), s, n);
        end_ += need;
        bytes_ += need;
        return pos;
    }

    std::vector<Block> blocks_;
    std::vector<char*> base_;
    std::vector<Node> nodes_;
    std::vector<uint64_t> edges_;
    std::unordered_map<uint32_t, size_t> huge_len_;
    uint64_t end_ = 0, cur_end_ = 0, bytes_ = 0;
    size_t n_strings_ = 0, n_edges_ = 0, edge_cap_ = 0;
};

class StrTable {
public:
    StrTable() {}
    ~StrTable() { clear(); }
    StrTable(const StrTable&) = delete;
    StrTable& operator=(const StrTable&) = delete;

    // Before the first intern. spill_dir empty: everything stays in anonymous memory.
    void configure(uint64_t ram_bytes, const std::string& spill_dir) { ram_ = ram_bytes; dir_ = spill_dir; }

    uint64_t size() const { return n_; }
    uint64_t bytes() const { return bytes_; }                 // arena bytes used
    uint64_t spilled_bytes() const { return spill_len_; }      // arena bytes mapped from the file
    bool failed() const { return failed_; }                    // allocation / temporary file / 2^32 strings
    const std::string& error() const { return err_; }

    uint64_t intern(const std::string& s) { return intern(s.data(), s.size()); }
    uint64_t intern(const char* s, size_t n) {
        if (cap_ == 0) rehash(1u << 12);
        const uint64_t h = hash(s, n);
        const uint64_t tag = h >> 40;
        size_t i = (size_t)(h & (cap_ - 1));
        for (;;) {
            const uint64_t v = slot_[i];
            if (v == 0) break;
            if ((v & 0xFFFFFF) == tag) {
                const char* e = at((v >> 24) - 1);
                uint32_t len; memcpy(&len, e, 4);
                if (len == n && memcmp(e + 4, s, n) == 0) return ref_[i];
            }
            i = (i + 1) & (cap_ - 1);
        }
        if (n_ >= 0xFFFFFFFFull || n > 0xFFFFFFF0ull) { fail("string table: more than 2^32 strings, or a string over 4 GiB"); return 0; }
        const uint64_t pos = append(s, n);
        if (failed_) return 0;
        slot_[i] = ((pos + 1) << 24) | tag;
        ref_[i] = (uint32_t)n_;
        const uint64_t r = n_++;
        if (n_ * 4 > cap_ * 3) rehash(cap_ * 2);
        return r;
    }

    // f(const char* s, size_t n) for every string, in reference-number order.
    template <class F> void for_each(F f) const {
        uint64_t pos = 0;
        for (uint64_t k = 0; k < n_; ++k) {
            const char* e = entry(pos);
            uint32_t len; memcpy(&len, e, 4);
            f(e + 4, (size_t)len);
            pos += 4 + (uint64_t)len;
        }
    }

    void clear() {
        for (auto& b : blocks_) munmap(b.p, b.len);
        blocks_.clear(); base_.clear();
        if (fd_ >= 0) close(fd_);
        fd_ = -1;
        std::vector<uint64_t>().swap(slot_); std::vector<uint32_t>().swap(ref_);
        cap_ = 0; n_ = 0; bytes_ = 0; end_ = 0; spill_len_ = 0;
    }

private:
    static constexpr uint64_t kBlock = 1ull << 26;             // 64 MiB
    struct Block { char* p; size_t len; };

    static uint64_t mix(uint64_t x) { x ^= x >> 32; x *= 0xD6E8FEB86659FD93ull; x ^= x >> 32; x *= 0xD6E8FEB86659FD93ull; x ^= x >> 32; return x; }
    static uint64_t hash(const char* s, size_t n) {
        uint64_t h = 0x9E3779B97F4A7C15ull ^ (uint64_t)n * 0xC2B2AE3D27D4EB4Full;
        while (n >= 8) { uint64_t w; memcpy(&w, s, 8); h = mix(h ^ w) + 0x165667B19E3779F9ull; s += 8; n -= 8; }
        if (n) { uint64_t w = 0; memcpy(&w, s, n); h = mix(h ^ w) + 0x27D4EB2F165667C5ull; }
        return mix(h);
    }
    void fail(const std::string& m) { if (!failed_) { failed_ = true; err_ = m; } }

    const char* at(uint64_t pos) const { return base_[(size_t)(pos >> 26)] + (pos & (kBlock - 1)); }
    // entry starting at or after pos: an entry never straddles two allocations; the tail of one that
    // could not take the next entry holds the length 0xFFFFFFFF (or is shorter than 4 bytes)
    const char* entry(uint64_t& pos) const {
        for (;;) {
            const uint64_t room = alloc_end(pos) - pos;
            if (room >= 4) {
                uint32_t len; memcpy(&len, at(pos), 4);
                if (len != 0xFFFFFFFFu) return at(pos);
            }
            pos = alloc_end(pos);
        }
    }
    uint64_t alloc_end(uint64_t pos) const { return end_of_[(size_t)(pos >> 26)]; }

    uint64_t append(const char* s, size_t n) {
        const uint64_t need = 4 + (uint64_t)n;
        if (blocks_.empty() || end_ + need > cur_end_) {
            if (!blocks_.empty() && cur_end_ - end_ >= 4) { const uint32_t skip = 0xFFFFFFFFu; memcpy(wr(end_), &skip, 4); }
            const uint64_t len = ((need + kBlock - 1) / kBlock) * kBlock;
            char* p = map_block(len);
            if (!p) return 0;
            const uint64_t first = (uint64_t)base_.size() * kBlock;
            for (uint64_t o = 0; o < len; o += kBlock) { base_.push_back(p + o); end_of_.push_back(first + len); }
            blocks_.push_back({ p, (size_t)len });
            end_ = first; cur_end_ = first + len;
            if (cur_end_ >= (1ull << 40)) { fail("string table: arena over 1 TiB"); return 0; }
        }
        const uint64_t pos = end_;
        const uint32_t len32 = (uint32_t)n;
        char* w = wr(pos);
        memcpy(w, &len32, 4); memcpy(w + 4, s, n);
        end_ += need; bytes_ += need;
        return pos;
    }
    char* wr(uint64_t pos) { return const_cast<char*>(at(pos)); }

    char* map_block(uint64_t len) {
        void* p = MAP_FAILED;
        if (!dir_.empty() && mapped_ + len > ram_) {
            if (fd_ < 0) {
                std::string path = dir_ + "/.strtable.XXXXXX";
                std::vector<char> t(path.begin(), path.end()); t.push_back(0);
                fd_ = mkstemp(t.data());
                if (fd_ >= 0) unlink(t.data());
            }
            if (fd_ >= 0 && ftruncate(fd_, (off_t)(spill_len_ + len)) == 0)
                p = mmap(nullptr, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd_, (off_t)spill_len_);
            if (p != MAP_FAILED) spill_len_ += len;
        }
        if (p == MAP_FAILED) p = mmap(nullptr, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED) { fail("string table: cannot map " + std::to_string(len) + " bytes"); return nullptr; }
        mapped_ += len;
        return (char*)p;
    }

    void rehash(uint64_t cap) {
        std::vector<uint64_t>().swap(slot_); std::vector<uint32_t>().swap(ref_);
        slot_.assign((size_t)cap, 0); ref_.assign((size_t)cap, 0);
        cap_ = cap;
        uint64_t pos = 0;
        for (uint64_t k = 0; k < n_; ++k) {
            const char* e = entry(pos);
            uint32_t len; memcpy(&len, e, 4);
            const uint64_t h = hash(e + 4, len);
            size_t i = (size_t)(h & (cap_ - 1));
            while (slot_[i]) i = (i + 1) & (cap_ - 1);
            slot_[i] = ((pos + 1) << 24) | (h >> 40);
            ref_[i] = (uint32_t)k;
            pos += 4 + (uint64_t)len;
        }
    }

    uint64_t ram_ = ~0ull; std::string dir_;
    std::vector<Block> blocks_;
    std::vector<char*> base_;            // per 64 MiB of position: its address
    std::vector<uint64_t> end_of_;       // per 64 MiB of position: end position of its allocation
    uint64_t end_ = 0, cur_end_ = 0, mapped_ = 0, spill_len_ = 0, bytes_ = 0, n_ = 0, cap_ = 0;
    int fd_ = -1;
    std::vector<uint64_t> slot_;
    std::vector<uint32_t> ref_;
    bool failed_ = false; std::string err_;
};

} // namespace ldbstr
