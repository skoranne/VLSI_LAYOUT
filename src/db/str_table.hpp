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
#include <vector>
#include <sys/mman.h>
#include <unistd.h>

namespace ldbstr {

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
