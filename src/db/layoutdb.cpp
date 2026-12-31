#include "flat_xform.hpp"
#include "ldb_guard.hpp"
#include <unordered_set>
#include <unordered_map>
#include "layoutdb_internal.hpp"
#include "compact_boxes.hpp"
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <cstring>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <functional>
#include <string>
#include <vector>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
#include <spawn.h>
#include <sys/wait.h>

extern char** environ;

// ---------------------------------------------------------------- last error (C API barrier)
static thread_local std::string g_last_error;
void ldb_set_last_error(const char* msg) { try { g_last_error = msg ? msg : ""; } catch (...) {} }
extern "C" const char* ldb_last_error(void) { return g_last_error.c_str(); }

const std::string* CellName::intern(const std::string& s) {
    static thread_local std::unordered_map<std::string, const std::string*> mine;   // no lock for a known name
    auto it = mine.find(s);
    if (it != mine.end()) return it->second;
    static std::mutex* mu = new std::mutex; static auto* all = new std::unordered_set<std::string>;   // left behind on exit
    const std::string* p;
    { std::lock_guard<std::mutex> lk(*mu); p = &*all->insert(s).first; }
    if (mine.size() > 65536) mine.clear();
    return mine[s] = p;
}

// Directory for temporary files: $TMPDIR, else /tmp.
static std::string ldb_tmpdir() {
    const char* t = getenv("TMPDIR");
    std::string d = (t && *t) ? t : "/tmp";
    while (d.size() > 1 && d.back() == '/') d.pop_back();
    return d;
}
// Create a unique temporary file (mkstemps) "<tmpdir>/<stem>XXXXXX<suffix>"; returns its fd
// (open for writing, mode 0600) and the path, or -1.
static int ldb_mktemp(const char* stem, const char* suffix, std::string& path) {
    std::string t = ldb_tmpdir() + "/" + stem + "XXXXXX" + suffix;
    std::vector<char> buf(t.begin(), t.end()); buf.push_back('\0');
    int fd = ::mkstemps(buf.data(), (int)strlen(suffix));
    if (fd < 0) return -1;
    path.assign(buf.data());
    return fd;
}

static bool map_file(LdbFile* f, const char* path, char* errbuf, size_t errbuf_sz) {
    f->fd = ::open(path, O_RDONLY);
    if (f->fd < 0) { snprintf(errbuf, errbuf_sz, "open: %s", strerror(errno)); return false; }
    struct stat st{};
    if (::fstat(f->fd, &st) != 0) { snprintf(errbuf, errbuf_sz, "fstat: %s", strerror(errno)); ::close(f->fd); f->fd=-1; return false; }
    f->size = (size_t)st.st_size;
    if (f->size == 0) { f->map = nullptr; return true; }
    f->map = ::mmap(nullptr, f->size, PROT_READ, MAP_PRIVATE, f->fd, 0);
    if (f->map == MAP_FAILED) { snprintf(errbuf, errbuf_sz, "mmap: %s", strerror(errno)); f->map=nullptr; ::close(f->fd); f->fd=-1; return false; }
    return true;
}

static int detect_format(const uint8_t* p, size_t n) {
    if (n >= 4 && p[0]==0x00 && p[1]==0x06 && p[2]==0x00 && p[3]==0x02) return 1; // GDSII HEADER
    if (oasis_codec::magic_length(p, n)) return 2;
    return 0;
}

// Forward decl parsers
bool parse_gdsii(LdbFile* f);
int parse_oasis_stream(LdbFile* f, ldb_box_cb cb, void* ud, LdbBoxRuns* runs = nullptr);
int parse_oasis_shapes(LdbFile* f, LdbShapeSink* sink);
bool parse_oasis(LdbFile* f);

static bool spill_compact_to_disk(LdbCell& c, size_t idx){
    if(c.boxes_compact.empty()) return false;
    // unique, unpredictable name (mkstemps) under $TMPDIR; the sequence number is atomic so
    // concurrent opens in one process never share a stem either
    static std::atomic<unsigned> seq{0};
    char stem[96];
    snprintf(stem, sizeof stem, "ldb_boxes_%d_%u_%zu_", (int)getpid(), seq.fetch_add(1), idx);
    std::string path;
    int fd = ldb_mktemp(stem, ".bin", path);
    if(fd < 0) return false;
    FILE* fp = fdopen(fd, "wb");
    if(!fp){ ::close(fd); ::unlink(path.c_str()); return false; }
    size_t n = fwrite(c.boxes_compact.data(), 1, c.boxes_compact.size(), fp);
    fclose(fp);
    if(n != c.boxes_compact.size()){ ::unlink(path.c_str()); return false; }
    c.boxes_spill_path = path;
    c.boxes_on_disk = true;
    // free in-memory copy of compact bytes (geometry kept on disk)
    std::vector<uint8_t>().swap(c.boxes_compact);
    return true;
}

// No in-tree plc_* definition; weak undefined symbols break macOS linking, so use fallback.
static inline void plc_signature_safe(int32_t cell,int32_t layer,int64_t ox,int64_t oy,int64_t parent,int64_t* sig){
    *sig = (int64_t)((uint64_t)cell*1469598103934665603ull ^ (uint64_t)layer*1099511628211ull ^ (uint64_t)ox ^ ((uint64_t)oy<<1) ^ (uint64_t)parent);
}
static std::vector<LdbBoxElem> decode_fortran(const std::vector<uint8_t>& in){
    // plc_decode_boxes_ccompat is not linked in this tree; keep deterministic fallback.
    return compact::decode_boxes(in);
}
std::vector<LdbBoxElem> ldb_load_boxes_on_demand(LdbCell& c){
    static int use_f = -1; if(use_f<0){ const char* e=std::getenv("HIERBOOL_FORTRAN_DECODE"); use_f=(e&&(*e=='1'||*e=='t'||*e=='T'))?1:0; }
    if(!c.boxes.empty()) return c.boxes;
    if(use_f && (!c.boxes_compact.empty() || c.boxes_on_disk)){
        int64_t sig=0; plc_signature_safe((int32_t)0,(int32_t)0,(int64_t)c.boxes_compact.size(),(int64_t)c.boxes_spill_path.size(),0,&sig);
        (void)sig; // f(x) lambda gate: context-selected on-demand decode
    }
    auto decode=[&](const std::vector<uint8_t>& b)->std::vector<LdbBoxElem>{ return use_f ? decode_fortran(b) : compact::decode_boxes(b); };
    if(!c.boxes_compact.empty()) return decode(c.boxes_compact);
    if(c.boxes_on_disk && !c.boxes_spill_path.empty()){
        FILE* fp = fopen(c.boxes_spill_path.c_str(), "rb");
        if(!fp) return {};
        fseek(fp, 0, SEEK_END);
        long sz = ftell(fp);
        fseek(fp, 0, SEEK_SET);
        if(sz <= 0){ fclose(fp); return {}; }
        std::vector<uint8_t> buf((size_t)sz);
        size_t n = fread(buf.data(), 1, buf.size(), fp);
        fclose(fp);
        if(n != buf.size()) return {};
        return decode(buf);
    }
    return {};
}

// Low-memory form of one cell: compact (delta+varint, lossless) and drop expanded boxes.
// Supports chunked incremental compaction during parse: each call appends a compact chunk.
void ldb_low_memory_cell(LdbCell& c, size_t i, uint64_t thr){
    (void)i; (void)thr;
    if(c.boxes.empty()) return;
    // encode current expanded boxes as a chunk and append (lossless)
    std::vector<uint8_t> chunk = compact::encode_boxes(c.boxes);
    if(c.boxes_compact.empty()){ c.compact_chunk.clear(); c.compact_chunk_bytes=0; }
    if(c.compact_chunk_bytes==c.boxes_compact.size()){ c.compact_chunk.push_back(c.boxes_compact.size()); c.compact_chunk_bytes+=chunk.size(); }
    if(c.boxes_compact.empty()) c.boxes_compact.swap(chunk);
    else { c.boxes_compact.insert(c.boxes_compact.end(), chunk.begin(), chunk.end()); }
    std::vector<LdbBoxElem>().swap(c.boxes);
    // keep compact in memory (entropy/delta compressed). spilling mid-parse would lose prior chunks.
}

// Append the encoded boxes and the extents of a later part of the same cell.
void ldb_append_compact(LdbCell& c, LdbCell& more){
    for(auto& e : more.layer_ext) ldb_extent_merge(c.layer_ext[e.first], e.second);
    ldb_extent_merge(c.cell_ext, more.cell_ext);
    if(more.boxes_compact.empty()) return;
    const uint64_t at = c.boxes_compact.size();
    if(!at){ c.boxes_compact.swap(more.boxes_compact); c.compact_chunk.swap(more.compact_chunk); c.compact_chunk_bytes = more.compact_chunk_bytes; return; }
    if(c.compact_chunk_bytes==at && more.compact_chunk_bytes==more.boxes_compact.size()){
        for(uint64_t k : more.compact_chunk) c.compact_chunk.push_back(at + k);
        c.compact_chunk_bytes += more.compact_chunk_bytes;
    }
    c.boxes_compact.insert(c.boxes_compact.end(), more.boxes_compact.begin(), more.boxes_compact.end());
}

void ldb_apply_low_memory_impl(LdbFile* f, uint64_t thr){
    if(!f) return;
    for(size_t i=0;i<f->cells.size();++i) ldb_low_memory_cell(f->cells[i], i, thr);
}

static void apply_low_memory(LdbFile* f){
    if(!f || (f->open_flags & LDB_OPEN_LOW_MEMORY) == 0) return;
    ldb_apply_low_memory_impl(f, f->large_cell_box_threshold);
}

static bool file_exists(const char* p){ struct stat st; return ::stat(p,&st)==0; }

static std::string find_klayout(){
    const char* env = getenv("KLAYOUT_BIN");
    if(env && env[0] && file_exists(env)) return env;
    const char* cands[] = {
        "/Applications/KLayout/klayout.app/Contents/MacOS/klayout",
        "/usr/bin/klayout",
        "/usr/local/bin/klayout",
        "klayout",
        nullptr
    };
    for(int i=0;cands[i];++i){
        if(i < 3){ if(file_exists(cands[i])) return cands[i]; }
        else return cands[i]; // let PATH resolve
    }
    return "";
}

// Run KLayout in batch mode to convert `in` to `out`. No shell is involved: the program and
// its arguments go to posix_spawnp as an argv vector, so paths with quotes, blanks or `$(...)`
// are passed verbatim. The Ruby script is a mkstemps file under $TMPDIR; KLayout's output
// goes to /dev/null.
static bool run_klayout_convert(const std::string& kl, const char* in, const std::string& out){
    std::string rbpath;
    int fd = ldb_mktemp("ldb_kl_", ".rb", rbpath);
    if(fd < 0) return false;
    static const char script[] = "layout = RBA::Layout.new\nlayout.read($in)\nlayout.write($out)\n";
    const bool wrote = ::write(fd, script, sizeof(script) - 1) == (ssize_t)(sizeof(script) - 1);
    ::close(fd);
    if(!wrote){ ::unlink(rbpath.c_str()); return false; }
    const std::string a_in = std::string("in=") + in, a_out = "out=" + out;
    std::vector<char*> argv = { (char*)kl.c_str(), (char*)"-zz", (char*)"-rd", (char*)a_in.c_str(),
                                (char*)"-rd", (char*)a_out.c_str(), (char*)"-r", (char*)rbpath.c_str(), nullptr };
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, 1, "/dev/null", O_WRONLY, 0);
    posix_spawn_file_actions_adddup2(&fa, 1, 2);
    pid_t pid = 0;
    const int rc = posix_spawnp(&pid, kl.c_str(), &fa, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&fa);
    int status = -1;
    if(rc == 0){ while(::waitpid(pid, &status, 0) < 0 && errno == EINTR) {} }
    ::unlink(rbpath.c_str());
    return rc == 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0 && file_exists(out.c_str());
}

static ldb_file_t* do_open_native(const char* path, const ldb_open_opts_t* opts, char* errbuf, size_t errbuf_sz) {
    if (errbuf && errbuf_sz) errbuf[0]='\0';
    auto* f = new LdbFile();
    if(opts){
        f->open_flags = opts->flags;
        f->large_cell_box_threshold = opts->large_cell_box_threshold;
        if(opts->flags & LDB_OPEN_STRICT) f->strict_mode = true;
    }
    if (!map_file(f, path, errbuf, errbuf_sz)) { delete f; return nullptr; }
    auto* p = (const uint8_t*)f->map;
    f->format = detect_format(p, f->size);
    bool ok = false;
    if (f->format == 1) ok = parse_gdsii(f);
    else if (f->format == 2) ok = parse_oasis(f);
    else { snprintf(errbuf, errbuf_sz, "unknown layout format"); ok = false; }
    if (!ok) {
        if (errbuf && errbuf_sz && errbuf[0]=='\0') snprintf(errbuf, errbuf_sz, "%s", f->error.empty()?"parse error":f->error.c_str());
        ldb_close((ldb_file_t*)f); return nullptr;
    }
    apply_low_memory(f);
    return (ldb_file_t*)f;
}

static ldb_file_t* do_open(const char* path, const ldb_open_opts_t* opts, char* errbuf, size_t errbuf_sz) {
    if (errbuf && errbuf_sz) errbuf[0]='\0';
    // Native readers are the default for all formats (GDSII/OASIS).
    // Optional KLayout-assisted conversion path for OASIS can be enabled with LDB_OASIS_KLAYOUT=1.
    int fd = ::open(path, O_RDONLY);
    int fmt = 0;
    if(fd >= 0){
        uint8_t hdr[16] = {0};
        ssize_t n = ::read(fd, hdr, sizeof(hdr));
        fmt = detect_format(hdr, (size_t)(n>0?n:0));
        ::close(fd);
    }
    const char* use_kl = getenv("LDB_OASIS_KLAYOUT");
    if(fmt == 2 && use_kl && use_kl[0] && use_kl[0] != '0'){
        std::string kl = find_klayout();
        if(!kl.empty()){
            std::string outgds_s;
            const int ofd0 = ldb_mktemp("ldb_conv_", ".gds", outgds_s);
            if(ofd0 >= 0) ::close(ofd0);
            const char* outgds = outgds_s.c_str();
            // try conversion (works when klayout executable resolves)
            bool conv = ofd0 >= 0 && run_klayout_convert(kl, path, outgds);
            if(!conv && kl.find('/') == std::string::npos){
                // try common absolute paths if PATH lookup failed
                const char* abs = "/Applications/KLayout/klayout.app/Contents/MacOS/klayout";
                if(file_exists(abs)) conv = run_klayout_convert(abs, path, outgds);
            }
            if(conv){
                // Parse converted GDS for correct geometry/hierarchy; preserve format as OASIS-origin in usage
                auto* f = (LdbFile*)do_open_native(outgds, opts, errbuf, errbuf_sz);
                ::unlink(outgds);
                if(f){
                    // Mark as OASIS source; strict flag from original if requested/detected is best-effort
                    f->format = 2; // report as OASIS (original)
                    // Try to detect strict flag from original header quickly
                    int ofd = ::open(path, O_RDONLY);
                    if(ofd>=0){
                        uint8_t buf2[64]={0}; ssize_t rn=::read(ofd,buf2,sizeof(buf2)); ::close(ofd);
                        // parse minimal START: magic(13)+recid(1)+ver(a-str)+unit(real)+offsetflag
                        if(rn>20 && buf2[13]==1){
                            size_t ii=14;
                            // ver a-string
                            uint64_t vlen=0; int sh=0; while(ii<(size_t)rn){ uint8_t b=buf2[ii++]; vlen|=(uint64_t)(b&0x7f)<<sh; if(!(b&0x80)) break; sh+=7; }
                            ii += (size_t)vlen;
                            if(ii < (size_t)rn){
                                // unit real: skip based on type
                                uint8_t rt=buf2[ii++];
                                if(rt<=1){ while(ii<(size_t)rn && (buf2[ii++]&0x80)); }
                                else if(rt<=5){ while(ii<(size_t)rn && (buf2[ii++]&0x80)); while(ii<(size_t)rn && (buf2[ii++]&0x80)); }
                                else if(rt==6){ ii+=4; }
                                else if(rt==7){ ii+=8; }
                                else { while(ii<(size_t)rn && (buf2[ii++]&0x80)); }
                                if(ii < (size_t)rn){ uint8_t oflags=buf2[ii]; if(oflags & 0x40) f->strict_mode = true; }
                            }
                        }
                    }
                    if(opts && (opts->flags & LDB_OPEN_STRICT)) f->strict_mode = true;
                    return (ldb_file_t*)f;
                }
                // fall through to native on parse failure
            }
            if(ofd0 >= 0) ::unlink(outgds);
            // fall through to native if conversion unavailable/failed
        }
    }
    return do_open_native(path, opts, errbuf, errbuf_sz);
}

extern "C" ldb_file_t* ldb_open(const char* path, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    ldb_file_t* r = do_open(path, nullptr, errbuf, errbuf_sz);
    if (!r) ldb_set_last_error(errbuf && errbuf_sz ? errbuf : "open failed");
    return r;
 LDB_API_CATCH_EB(nullptr, errbuf, errbuf_sz) }

extern "C" ldb_file_t* ldb_open_opts(const char* path, const ldb_open_opts_t* opts, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    ldb_file_t* r = do_open(path, opts, errbuf, errbuf_sz);
    if (!r) ldb_set_last_error(errbuf && errbuf_sz ? errbuf : "open failed");
    else if (path) ((LdbFile*)r)->path = path;
    return r;
 LDB_API_CATCH_EB(nullptr, errbuf, errbuf_sz) }

extern "C" int ldb_attach_library(ldb_file_t* fh, ldb_file_t* libh) { LDB_API_TRY
    auto* f = (LdbFile*)fh;
    auto* lib = (LdbFile*)libh;
    if (!f || !lib || f == lib) return -1;
    for (auto* existing : f->external_libs) {
        if (existing == lib) return 0;
    }
    if (f->dbu_per_micron > 0.0 && lib->dbu_per_micron > 0.0 &&
        std::fabs(f->dbu_per_micron - lib->dbu_per_micron) > 1e-6 * std::max(f->dbu_per_micron, lib->dbu_per_micron)) {
        fprintf(stderr, "WARNING: ldb_attach_library: DBU mismatch (%.6g vs %.6g steps/um)\n",
                f->dbu_per_micron, lib->dbu_per_micron);
    }
    f->external_libs.push_back(lib);
    return 0;
 LDB_API_CATCH(-1) }

extern "C" void ldb_close(ldb_file_t* fh) { LDB_API_TRY
    auto* f = (LdbFile*)fh; if(!f) return;
    if (f->map && f->map!=MAP_FAILED) ::munmap(f->map, f->size);
    if (f->fd >= 0) ::close(f->fd);
    for(auto& c : f->cells){
        if(c.boxes_on_disk && !c.boxes_spill_path.empty()){
            ::unlink(c.boxes_spill_path.c_str());
        }
    }
    delete f;
 LDB_API_CATCH_VOID }
extern "C" int ldb_format(const ldb_file_t* fh){ LDB_API_TRY return ((const LdbFile*)fh)->format;  LDB_API_CATCH(0) }
extern "C" int ldb_is_strict(const ldb_file_t* fh){ LDB_API_TRY return (fh && ((const LdbFile*)fh)->strict_mode) ? 1 : 0;  LDB_API_CATCH(0) }

extern "C" int ldb_extent_whole(ldb_file_t* fh, ldb_extent_t* out) { LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!out) return -1;
    ldb_extent_t e{0,0,0,0,0};
    for (auto& c: f->cells) ldb_extent_merge(e, c.cell_ext);
    *out = e; return e.valid?0:1;
 LDB_API_CATCH(-1) }

extern "C" int ldb_extent_by_cell_layer(ldb_file_t* fh, ldb_cell_layer_cb cb, void* ud) { LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    for (auto& c: f->cells) {
        for (auto& kv: c.layer_ext) cb(ud, c.name.c_str(), kv.first.first, kv.first.second, kv.second);
    }
    return 0;
 LDB_API_CATCH(-1) }

static void print_tree(LdbFile* f, const std::string& name, FILE* out, std::set<std::string>& visiting, int depth) {
    for(int i=0;i<depth;i++) fprintf(out,"  ");
    fprintf(out, "%s\n", name.c_str());
    auto it=f->cell_index.find(name); if(it==f->cell_index.end()) return;
    if (visiting.count(name)) return;
    ldb_limits::check_depth(visiting.size(), "ldb_print_hierarchy", name);
    visiting.insert(name);
    for (auto& ch: f->cells[it->second].refs) print_tree(f,ch,out,visiting,depth+1);
    visiting.erase(name);
}

extern "C" int ldb_print_hierarchy(ldb_file_t* fh, void* out_fp) { LDB_API_TRY
    auto* f=(LdbFile*)fh; FILE* out=(FILE*)out_fp; if(!f||!out) return -1;
    std::map<std::string,int> indeg;
    for(auto& c:f->cells) { indeg[c.name]; for(auto&r:c.refs) indeg[r]++; }
    std::set<std::string> visiting;
    bool any=false;
    for(auto& c:f->cells) if(indeg[c.name]==0){ print_tree(f,c.name,out,visiting,0); any=true; }
    if(!any) for(auto& c:f->cells){ print_tree(f,c.name,out,visiting,0); }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_print_propnames(ldb_file_t* fh, void* out_fp) { LDB_API_TRY
    auto* f=(LdbFile*)fh; FILE* out=(FILE*)out_fp; if(!f||!out) return -1;
    for (auto& kv: f->propnames) fprintf(out, "%d\t%s\n", kv.first, kv.second.c_str());
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_iterate_properties(ldb_file_t* fh, ldb_property_cb cb, void* ud) { LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    for(auto& p : f->file_properties) cb(ud, p.target_kind, p.cell.c_str(), p.name.c_str(), p.value.c_str());
    for(auto& c : f->cells){
        for(auto& p : c.properties) cb(ud, p.target_kind, p.cell.empty()?c.name.c_str():p.cell.c_str(), p.name.c_str(), p.value.c_str());
    }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" size_t ldb_memory_bytes(const ldb_file_t* fh){ LDB_API_TRY
    auto* f=(const LdbFile*)fh; if(!f) return 0;
    size_t s = sizeof(LdbFile) + f->mem_bytes_extra;
    for(auto& c: f->cells){
        s += c.name.size() + c.layer_ext.size()*64 + c.refs.size()*32;
        s += c.boxes.size()*sizeof(LdbBoxElem);
        s += c.boxes_compact.size();
        s += c.instances.size()*sizeof(LdbInstance);
        s += c.properties.size()*sizeof(LdbProperty);
    }
    return s;
 LDB_API_CATCH(0) }

bool write_gdsii_model(const LdbFile* f, const char* path, std::string& err);   // gdsii.cpp

extern "C" double ldb_dbu_per_micron(const ldb_file_t* fh){ LDB_API_TRY return fh ? ((const LdbFile*)fh)->dbu_per_micron : 0.0;  LDB_API_CATCH(0.0) }

extern "C" int ldb_write_gdsii(const ldb_file_t* fh, const char* out_path, char* errbuf, size_t errbuf_sz){ LDB_API_TRY
    auto* f=(const LdbFile*)fh; if(errbuf&&errbuf_sz) errbuf[0]='\0';
    if(!f){ if(errbuf) snprintf(errbuf,errbuf_sz,"null"); return -1; }
    if(f->format!=1 || (f->gds_records.empty() && (f->gds_raw_len == 0 || !f->map))){
        std::string err;
        if(!write_gdsii_model(f, out_path, err)){ if(errbuf) snprintf(errbuf,errbuf_sz,"%s",err.c_str()); return -1; }
        return 0;
    }
    FILE* fp=fopen(out_path,"wb"); if(!fp){ if(errbuf) snprintf(errbuf,errbuf_sz,"open for write failed"); return -1; }
    if(f->gds_records.empty()){
        // lossless: the original bytes up to ENDLIB, straight from the file mapping
        if(fwrite(f->map,1,f->gds_raw_len,fp)!=f->gds_raw_len){ fclose(fp); if(errbuf) snprintf(errbuf,errbuf_sz,"write failed"); return -1; }
    }
    for(auto& r: f->gds_records){ if(fwrite(r.bytes.data(),1,r.bytes.size(),fp)!=r.bytes.size()){ fclose(fp); if(errbuf) snprintf(errbuf,errbuf_sz,"write failed"); return -1; } }
    fclose(fp); return 0;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

extern "C" int ldb_iterate_boxes(ldb_file_t* fh, ldb_box_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    for(auto& c: f->cells){
        if(!c.boxes.empty()){
            for(auto& b: c.boxes){ cb(ud, c.name.c_str(), b.layer, b.datatype, b.kind, b.x1,b.y1,b.x2,b.y2); }
        } else if(!c.boxes_compact.empty() || c.boxes_on_disk){
            // low-memory/compressed view: disk-access/on-demand decode
            auto decoded = ldb_load_boxes_on_demand(c);
            for(auto& b: decoded){ cb(ud, c.name.c_str(), b.layer, b.datatype, b.kind, b.x1,b.y1,b.x2,b.y2); }
        }
    }
    return 0;
 LDB_API_CATCH(-1) }

// Top cells of the file (ldb_default_tops: the declared S_TOP_CELL cells, else indegree 0, else all).
static std::vector<size_t> ldb_flat_roots(LdbFile* f){
    std::vector<size_t> roots;
    for(auto& t: ldb_default_tops(f)){ auto it=f->cell_index.find(t); if(it!=f->cell_index.end()) roots.push_back(it->second); }
    return roots;
}

// Walk the hierarchy below `cname` with the composed map `acc` (see flat_xform.hpp): `leaf` is
// called for every cell reached, with the map of that cell into the root.
// The cells on the current path (cycle guard and depth); a linear scan is cheaper than a
// string set for real hierarchies (a few dozen levels) and the depth is capped (LDB_MAX_DEPTH).
typedef std::vector<const LdbCell*> LdbWalkStack;

template <class Leaf>
static void ldb_flat_walk_cell(LdbFile* f, LdbCell* cp, const ldbflat::Affine& acc,
                               LdbWalkStack& on_stack, Leaf& leaf){
    if(!cp) return;                                                   // missing cell
    for(const LdbCell* s: on_stack) if(s == cp) return;               // cycle guard
    ldb_limits::check_depth(on_stack.size(), "flatten", cp->name);
    on_stack.push_back(cp);
    leaf(*cp, acc);
    for(const auto& inst: cp->instances){
        LdbCell* child = ldb_find_cell_with_libs(f, inst.ref_name);   // resolved once per instance
        if(!child) continue;
        for(int64_t row=0; row<std::max<int64_t>(1,inst.tr.rows); row++)
            for(int64_t col=0; col<std::max<int64_t>(1,inst.tr.cols); col++)
                ldb_flat_walk_cell(f, child, ldbflat::compose(acc, ldbflat::from_placement(inst.tr, col, row)), on_stack, leaf);
    }
    on_stack.pop_back();
}

// Saturating flat work below a cell: 1 per placement + its own shapes, children multiplied by
// their array counts. Memoized per cell, so O(cells + instances) for any DAG.
static uint64_t ldb_flat_work_cell(LdbFile* f, const LdbCell* cp,
                                   std::unordered_map<const LdbCell*, uint64_t>& memo, size_t depth){
    if(!cp) return 0;
    auto it = memo.find(cp);
    if(it != memo.end()) return it->second;                          // done, or on the path (0)
    ldb_limits::check_depth(depth, "flatten", cp->name);
    memo[cp] = 0;
    const uint64_t SAT = UINT64_MAX;
    uint64_t w = 1 + cp->boxes.size() + cp->polys.size() + cp->texts.size() + cp->boxes_compact.size() / 2;
    for(const auto& inst: cp->instances){
        const uint64_t cw = ldb_flat_work_cell(f, ldb_find_cell_with_libs(f, inst.ref_name), memo, depth + 1);
        uint64_t n = 0, p = 0;
        if(__builtin_mul_overflow((uint64_t)std::max<int64_t>(1, inst.tr.rows),
                                  (uint64_t)std::max<int64_t>(1, inst.tr.cols), &n) ||
           __builtin_mul_overflow(n, cw, &p) || __builtin_add_overflow(w, p, &w)) { w = SAT; break; }
    }
    memo[cp] = w;
    return w;
}

void ldb_check_flat_work(LdbFile* f, const LdbCell* top, const char* who){
    const uint64_t cap = ldb_limits::max_flat();
    if(!cap || !top) return;
    std::unordered_map<const LdbCell*, uint64_t> memo;
    const uint64_t w = ldb_flat_work_cell(f, top, memo, 0);
    if(w > cap)
        throw LdbLimitError(std::string(who) + ": cell '" + top->name + "' flattens to " +
                            (w == UINT64_MAX ? std::string("more than 2^64") : std::to_string(w)) +
                            " placements+shapes, above LDB_MAX_FLAT=" + std::to_string(cap));
}

template <class Leaf>
static void ldb_flat_walk(LdbFile* f, const std::string& cname, const ldbflat::Affine& acc,
                          LdbWalkStack& on_stack, Leaf& leaf){
    LdbCell* top = ldb_find_cell_with_libs(f, cname);
    ldb_check_flat_work(f, top, "flatten");
    ldb_flat_walk_cell(f, top, acc, on_stack, leaf);
}

// Flattened boxes from the top cell(s), labelled with the top cell name. Orthogonal
// placements are exact; under a non-orthogonal one a box becomes rectangle strips of the
// rotated rectangle (approximation; ldb_iterate_polygons_flat gives the exact outline).
extern "C" int ldb_iterate_boxes_flat(ldb_file_t* fh, ldb_box_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    int64_t approx = 0;
    LdbWalkStack on_stack;
    std::vector<ldbgeom::Rect> strips;
    for(size_t root: ldb_flat_roots(f)){
        const char* top_cell = f->cells[root].name.c_str();
        auto leaf = [&](LdbCell& c, const ldbflat::Affine& acc){
            std::vector<LdbBoxElem> decoded;
            const std::vector<LdbBoxElem>* bs = &c.boxes;
            if(c.boxes.empty() && (!c.boxes_compact.empty() || c.boxes_on_disk)){ decoded = ldb_load_boxes_on_demand(c); bs = &decoded; }
            int64_t m[4], tx, ty;
            const bool ortho = acc.orthogonal(m, tx, ty);
            for(const auto& b: *bs){
                if(ortho){
                    const int64_t ax = m[0]*b.x1 + m[1]*b.y1, ay = m[2]*b.x1 + m[3]*b.y1;
                    const int64_t bx = m[0]*b.x2 + m[1]*b.y2, by = m[2]*b.x2 + m[3]*b.y2;
                    cb(ud, top_cell, b.layer, b.datatype, b.kind, tx + std::min(ax,bx), ty + std::min(ay,by),
                       tx + std::max(ax,bx), ty + std::max(ay,by));
                } else {
                    ldbflat::rotated_box_strips(acc, b.x1,b.y1,b.x2,b.y2, strips); ++approx;
                    for(auto& r: strips) cb(ud, top_cell, b.layer, b.datatype, b.kind, r[0],r[1],r[2],r[3]);
                }
            }
        };
        ldb_flat_walk(f, f->cells[root].name, ldbflat::Affine(), on_stack, leaf);
    }
    if(approx > 0)
        fprintf(stderr, "WARNING: ldb_iterate_boxes_flat: %lld boxes under non-orthogonal placements "
                "approximated by rectangle strips\n", (long long)approx);
    return 0;
 LDB_API_CATCH(-1) }

static void ldb_emit_poly_as_rect(ldb_poly_cb cb, void* ud, const char* cell,
                                  int layer,int datatype,int kind,
                                  int64_t x1,int64_t y1,int64_t x2,int64_t y2){
    int64_t xs[4]={x1,x2,x2,x1};
    int64_t ys[4]={y1,y1,y2,y2};
    cb(ud, cell, layer, datatype, kind, 4, xs, ys);
}

extern "C" int ldb_iterate_polygons(ldb_file_t* fh, ldb_poly_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    for(auto& c: f->cells){
        if(!c.polys.empty()){
            for(auto& p: c.polys){
                if(p.pts.empty()) continue;
                std::vector<int64_t> xs, ys;
                xs.reserve(p.pts.size()); ys.reserve(p.pts.size());
                for(auto& pt: p.pts){ xs.push_back(pt.x); ys.push_back(pt.y); }
                cb(ud, c.name.c_str(), p.layer, p.datatype, p.kind, (int)xs.size(), xs.data(), ys.data());
            }
            if(c.polys_extra)
                for(auto& b: c.boxes) if(b.kind==2) ldb_emit_poly_as_rect(cb,ud,c.name.c_str(),b.layer,b.datatype,b.kind,b.x1,b.y1,b.x2,b.y2);
        } else if(!c.boxes.empty()){
            for(auto& b: c.boxes){ ldb_emit_poly_as_rect(cb,ud,c.name.c_str(),b.layer,b.datatype,b.kind,b.x1,b.y1,b.x2,b.y2); }
        } else if(!c.boxes_compact.empty() || c.boxes_on_disk){
            auto decoded = ldb_load_boxes_on_demand(c);
            for(auto& b: decoded){ ldb_emit_poly_as_rect(cb,ud,c.name.c_str(),b.layer,b.datatype,b.kind,b.x1,b.y1,b.x2,b.y2); }
        }
    }
    return 0;
 LDB_API_CATCH(-1) }

// Flattened exact shapes from the top cell(s), labelled with the top cell name. Every vertex
// is mapped by the composed placement map and rounded once (flat_xform.hpp), so rotated,
// mirrored and magnified placements give the exact transformed outline. Paths (kind 1) are
// emitted as their outline polygons (ldbflat::path_outline), not as centrelines.
static int ldb_iterate_polygons_flat_roots(LdbFile* f, const std::vector<std::string>& roots, ldb_poly_cb cb, void* ud){ LDB_API_TRY
    LdbWalkStack on_stack;
    std::vector<int64_t> xs, ys;
    std::vector<std::vector<LdbPoint>> outl;
    for(const std::string& root_name: roots){
        const char* top_cell = root_name.c_str();
        auto emit_pts = [&](const ldbflat::Affine& acc, int layer, int datatype, int kind, const std::vector<LdbPoint>& pts){
            xs.resize(pts.size()); ys.resize(pts.size());
            for(size_t i=0;i<pts.size();i++) acc.apply(pts[i].x, pts[i].y, xs[i], ys[i]);
            cb(ud, top_cell, layer, datatype, kind, (int)xs.size(), xs.data(), ys.data());
        };
        auto emit_box = [&](const ldbflat::Affine& acc, const LdbBoxElem& b){
            const std::vector<LdbPoint> pts = { {b.x1,b.y1}, {b.x2,b.y1}, {b.x2,b.y2}, {b.x1,b.y2} };
            emit_pts(acc, b.layer, b.datatype, b.kind, pts);
        };
        auto leaf = [&](LdbCell& c, const ldbflat::Affine& acc){
            if(!c.polys.empty()){
                for(auto& p: c.polys){
                    if(p.pts.empty()) continue;
                    if(p.kind == 1){
                        outl.clear(); ldbflat::path_outline(p, outl);
                        for(auto& o: outl) emit_pts(acc, p.layer, p.datatype, 1, o);
                    } else emit_pts(acc, p.layer, p.datatype, p.kind, p.pts);
                }
                if(c.polys_extra) for(auto& b: c.boxes) if(b.kind==2) emit_box(acc, b);
            } else if(!c.boxes.empty()){
                for(auto& b: c.boxes) emit_box(acc, b);
            } else if(!c.boxes_compact.empty() || c.boxes_on_disk){
                for(auto& b: ldb_load_boxes_on_demand(c)) emit_box(acc, b);
            }
        };
        ldb_flat_walk(f, root_name, ldbflat::Affine(), on_stack, leaf);
    }
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_iterate_polygons_flat(ldb_file_t* fh, ldb_poly_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    std::vector<std::string> roots;
    for(size_t r: ldb_flat_roots(f)) roots.push_back(f->cells[r].name);
    return ldb_iterate_polygons_flat_roots(f, roots, cb, ud);
 LDB_API_CATCH(-1) }

// Cell-scoped flat polygons: the hierarchy below `cell` only (cell-scoped extraction, CTR
// `decl celldesign`). Returns -2 when the cell exists neither in f nor in its libraries.
extern "C" int ldb_iterate_polygons_flat_cell(ldb_file_t* fh, const char* cell, ldb_poly_cb cb, void* ud){ LDB_API_TRY
    auto* f=(LdbFile*)fh; if(!f||!cb) return -1;
    if(!cell || !*cell) return ldb_iterate_polygons_flat(fh, cb, ud);
    if(!ldb_find_cell_with_libs(f, cell)) return -2;
    return ldb_iterate_polygons_flat_roots(f, {std::string(cell)}, cb, ud);
 LDB_API_CATCH(-1) }

extern "C" int ldb_iterate_texts(ldb_file_t* fh, ldb_text_cb cb, void* ud) { LDB_API_TRY
    auto* f = (LdbFile*)fh; if (!f || !cb) return -1;
    for (auto& c : f->cells)
        for (auto& t : c.texts)
            cb(ud, c.name.c_str(), t.layer, t.texttype, t.x, t.y, t.str.c_str());
    return 0;
 LDB_API_CATCH(-1) }

extern "C" int ldb_iterate_texts_flat(ldb_file_t* fh, ldb_text_cb cb, void* ud) { LDB_API_TRY
    auto* f = (LdbFile*)fh; if (!f || !cb) return -1;
    LdbWalkStack on_stack;
    for (size_t root : ldb_flat_roots(f)) {
        const char* top_cell = f->cells[root].name.c_str();
        auto leaf = [&](LdbCell& c, const ldbflat::Affine& acc) {
            for (auto& t : c.texts) {
                int64_t x, y;
                acc.apply(t.x, t.y, x, y);
                cb(ud, top_cell, t.layer, t.texttype, x, y, t.str.c_str());
            }
        };
        ldb_flat_walk(f, f->cells[root].name, ldbflat::Affine(), on_stack, leaf);
    }
    return 0;
 LDB_API_CATCH(-1) }

// ldb_stream_batches: the parser fills batches of one layer each, and the caller's thread takes them.
// One call per box cost a third of a load of a billion boxes, and the parser stood still while the
// caller packed a layer.
// With ldb_stream_exact(1) the slanted shapes of a streamed file come as their bounding boxes, one batch at
// most for each layer that has any: the caller reads those layers again, exactly (ldb_stream_shapes).
static std::mutex g_exact_mu; static bool g_exact = false, g_exact_ok = false; static std::set<std::pair<int, int>> g_slanted;
extern "C" void ldb_stream_exact(int on) { std::lock_guard<std::mutex> lk(g_exact_mu); g_exact = on != 0; g_exact_ok = false; g_slanted.clear(); }
// 1: layer/datatype had a slanted shape in the last ldb_stream_batches; -1: that did not run, or not to its end
extern "C" int ldb_stream_slanted(int layer, int datatype) { std::lock_guard<std::mutex> lk(g_exact_mu); return !g_exact_ok ? -1 : g_slanted.count({ layer, datatype }) != 0; }
namespace {
struct StreamBatch { int layer = 0, dt = 0; std::vector<int32_t> xyxy; };
struct BatchStream : LdbBoxRuns {
    static constexpr size_t kBoxes = 1u << 18, kQueue = 24;     // 4 MB a batch
    struct Open { StreamBatch b; bool seen = false, dropped = false; };
    ldb_batch_cb cb = nullptr; void* ud = nullptr; bool threaded = false;
    // parser side
    std::map<std::pair<int, int>, Open> open; Open* cur = nullptr; size_t switches = 0;
    // between the two
    std::mutex mu; std::condition_variable not_full, not_empty;
    std::deque<StreamBatch> queue; std::vector<std::vector<int32_t>> spare; std::set<std::pair<int, int>> reject; bool done = false, stop = false;
    struct Stopped {};
    BatchStream() { std::lock_guard<std::mutex> lk(g_exact_mu); exact_slanted = g_exact; g_exact_ok = false; g_slanted.clear(); }
    void slanted(int l, int d) override { std::lock_guard<std::mutex> lk(g_exact_mu); g_slanted.insert({ l, d }); }
    int give(int l, int d, const std::vector<int32_t>& v) {
        const int drop = cb(ud, l, d, v.data(), (int64_t)(v.size() / 4));
        if (drop || !exact_slanted) return drop;
        std::lock_guard<std::mutex> lk(g_exact_mu); return g_slanted.count({ l, d }) != 0;
    }

    void flush(Open& o) {
        if (o.b.xyxy.empty()) return;
        o.seen = true;
        if (!threaded) { if (give(o.b.layer, o.b.dt, o.b.xyxy)) { o.dropped = true; std::lock_guard<std::mutex> lk(mu); reject.insert({ o.b.layer, o.b.dt }); } o.b.xyxy.clear(); return; }
        StreamBatch full; full.layer = o.b.layer; full.dt = o.b.dt; full.xyxy.swap(o.b.xyxy);
        std::unique_lock<std::mutex> lk(mu);
        not_full.wait(lk, [&] { return queue.size() < kQueue || stop; });
        if (stop) throw Stopped{};
        if (reject.count({ full.layer, full.dt })) o.dropped = true; else queue.push_back(std::move(full));
        if (!spare.empty()) { o.b.xyxy = std::move(spare.back()); spare.pop_back(); }
        lk.unlock(); not_empty.notify_one();
    }
    void to_layer(int l, int d) {
        // The caller packs a layer when the stream leaves it, so what is open goes first.  Not in a
        // file that keeps changing layers (shapes net by net), where it would be batches of a few boxes.
        if (cur && (++switches < 4096 || !cur->seen)) flush(*cur);
        cur = &open[{ l, d }]; cur->b.layer = l; cur->b.dt = d;
    }
    static void box(void* self, const char*, int l, int d, int, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        BatchStream& S = *(BatchStream*)self;
        if (x1 == x2 || y1 == y2) return;                       // no area: nothing for a layer of boxes
        if (!S.cur || S.cur->b.layer != l || S.cur->b.dt != d) S.to_layer(l, d);
        if (S.cur->dropped) return;
        if (std::min(x1, y1) < -INT32_MAX || std::max(x2, y2) > INT32_MAX) throw too_wide(l, d, x1, y1, x2, y2);
        std::vector<int32_t>& v = S.cur->b.xyxy;
        const int32_t b[4] = { (int32_t)x1, (int32_t)y1, (int32_t)x2, (int32_t)y2 };
        v.insert(v.end(), b, b + 4);
        if (v.size() >= 4 * kBoxes) S.flush(*S.cur);
    }
    // boxes of blocks decoded ahead of their turn
    bool dropped(int l, int d) override { std::lock_guard<std::mutex> lk(mu); return reject.count({ l, d }) != 0; }
    void run(int l, int d, std::vector<int32_t>&& v) override {
        if (!cur || cur->b.layer != l || cur->b.dt != d) to_layer(l, d);
        if (cur->dropped) return;
        std::vector<int32_t>& o = cur->b.xyxy;
        if (v.size() >= 4 * kBoxes) { flush(*cur); if (cur->dropped) return; o.swap(v); flush(*cur); return; }
        o.insert(o.end(), v.begin(), v.end());
        if (o.size() >= 4 * kBoxes) flush(*cur);
    }
    static std::overflow_error too_wide(int l, int d, int64_t x1, int64_t y1, int64_t x2, int64_t y2) {
        char t[200]; snprintf(t, sizeof t, "layer %d/%d: box coordinate exceeds the 32-bit coordinate range: %lld %lld %lld %lld", l, d, (long long)x1, (long long)y1, (long long)x2, (long long)y2);
        return std::overflow_error(t);
    }
    void rest() { if (cur) flush(*cur); for (auto& o : open) flush(o.second); }
    int parse(LdbFile* f) {
        try { const int rc = parse_oasis_stream(f, &BatchStream::box, this, this); if (rc == 0) rest(); return rc; }
        catch (const std::overflow_error& e) { f->error = e.what(); return 4; }
    }
    // the caller's thread, while the parser runs
    void drain() {
        for (;;) {
            StreamBatch b;
            {
                std::unique_lock<std::mutex> lk(mu);
                not_empty.wait(lk, [&] { return !queue.empty() || done; });
                if (queue.empty()) return;
                b = std::move(queue.front()); queue.pop_front();
            }
            not_full.notify_one();
            const bool drop = give(b.layer, b.dt, b.xyxy) != 0;
            b.xyxy.clear();
            std::lock_guard<std::mutex> lk(mu);
            if (drop) reject.insert({ b.layer, b.dt });
            if (spare.size() < kQueue) spare.push_back(std::move(b.xyxy));
        }
    }
    int run(LdbFile* f) {
        const char *n = std::getenv("OMP_NUM_THREADS"), *e = std::getenv("LDB_STREAM_THREAD");
        threaded = !(n && std::atoi(n) == 1) && !(e && *e == '0');
        if (!threaded) return parse(f);
        int rc = -1; std::exception_ptr err;
        std::thread t([&] {
            try { rc = parse(f); } catch (const Stopped&) {} catch (...) { err = std::current_exception(); }
            { std::lock_guard<std::mutex> lk(mu); done = true; }
            not_empty.notify_one(); });
        struct Join { BatchStream& s; std::thread& t; ~Join() { { std::lock_guard<std::mutex> lk(s.mu); s.stop = true; } s.not_full.notify_one(); t.join(); } };
        { Join j{ *this, t }; drain(); }
        if (err) std::rethrow_exception(err);
        return rc;
    }
};
template <class Run> int stream_file(const char* path, char* errbuf, size_t errbuf_sz, Run&& run) {
    if (errbuf && errbuf_sz) errbuf[0] = '\0';
    std::unique_ptr<LdbFile, void (*)(LdbFile*)> f(new LdbFile(), [](LdbFile* p) { ldb_close((ldb_file_t*)p); });
    if (!map_file(f.get(), path, errbuf, errbuf_sz)) return -1;
    if (detect_format((const uint8_t*)f->map, f->size) != 2) return 3;
    const int rc = run(f.get());
    if (errbuf && errbuf_sz) snprintf(errbuf, errbuf_sz, "%s", f->error.c_str());
    return rc;
}
}  // namespace
extern "C" int ldb_stream_batches(const char* path, ldb_batch_cb cb, void* ud, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    if (!cb) return -1;
    return stream_file(path, errbuf, errbuf_sz, [&](LdbFile* f) { BatchStream s; s.cb = cb; s.ud = ud; const int rc = s.run(f);
        if (rc == 0 && s.exact_slanted) { std::lock_guard<std::mutex> lk(g_exact_mu); g_exact_ok = true; } return rc; });
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// Flat streaming load: OASIS boxes go straight to cb while parsing, no in-memory copy of the
// geometry. Returns 0 ok, 2 hierarchical file (use ldb_open + ldb_iterate_boxes*),
// 3 format not supported for streaming (GDSII), -1 error (errbuf).
extern "C" int ldb_stream_boxes(const char* path, ldb_box_cb cb, void* ud, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    return stream_file(path, errbuf, errbuf_sz, [&](LdbFile* f) { return parse_oasis_stream(f, cb, ud); });
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }

// ldb_stream_shapes: the exact flattened shapes of some layers of an OASIS file, straight from the parser.
// Nothing of the size of the file is held in memory: the file is decoded a window of CBLOCKs at a time,
// in threads, and the shapes go to the caller in batches. A file with a hierarchy is read twice, first for
// its placements; then every cell's shapes are given for all its places when the cell comes by.
namespace {
struct Structure : LdbShapeSink {
    const std::map<std::pair<int, int>, int>& sel; int64_t seen = 0; std::vector<char> has;   // has: cells with such shapes
    explicit Structure(const std::map<std::pair<int, int>, int>& s) : sel(s) { placements = true; }
    bool wanted(int l, int d) override { return sel.count({ l, d }) != 0; }
    void run(LdbShapeRun&& r) override { seen += (int64_t)r.n.size(); if (has.size() <= (size_t)r.cell) has.resize((size_t)r.cell + 1, 0); has[(size_t)r.cell] = 1; }
};
struct ShapeStream : LdbShapeSink {
    static constexpr size_t kVertices = 1u << 23;
    struct Batch { std::vector<int32_t> n, xy; };
    const std::map<std::pair<int, int>, int>& sel; std::vector<char> skip; std::vector<Batch> batch;
    ldb_shape_cb cb; void* ud; int64_t given = 0;
    const std::vector<std::vector<ldbflat::Affine>>* places = nullptr;       // by cell; null: one cell, as it is
    struct Stopped {};
    ShapeStream(const std::map<std::pair<int, int>, int>& s, size_t nsel, ldb_shape_cb c, void* u) : sel(s), skip(nsel, 0), batch(nsel), cb(c), ud(u) {}
    bool wanted(int l, int d) override { auto it = sel.find({ l, d }); return it != sel.end() && !skip[(size_t)it->second]; }
    void flush(size_t k) {
        Batch& b = batch[k]; if (b.n.empty()) return;
        given += (int64_t)b.n.size();
        if (cb(ud, (int)k, (int64_t)b.n.size(), b.n.data(), (int64_t)(b.xy.size() / 2), b.xy.data())) throw Stopped{};
        b.n.clear(); b.xy.clear();
    }
    void run(LdbShapeRun&& r) override {
        const size_t k = (size_t)sel.at({ r.layer, r.dt }); Batch& b = batch[k];
        auto full = [&] { if (b.xy.size() >= 2 * kVertices) flush(k); };
        if (!places) {
            if (b.n.empty()) { b.n.swap(r.n); b.xy.swap(r.xy); }
            else { b.n.insert(b.n.end(), r.n.begin(), r.n.end()); b.xy.insert(b.xy.end(), r.xy.begin(), r.xy.end()); }
            full(); return;
        }
        if ((size_t)r.cell >= places->size()) return;
        for (const ldbflat::Affine& a : (*places)[(size_t)r.cell]) {
            b.n.insert(b.n.end(), r.n.begin(), r.n.end());
            const size_t at = b.xy.size(); b.xy.resize(at + r.xy.size());
            for (size_t i = 0; i < r.xy.size(); i += 2) {
                int64_t x, y; a.apply(r.xy[i], r.xy[i + 1], x, y);
                if (x < -INT32_MAX || y < -INT32_MAX || x > INT32_MAX || y > INT32_MAX)
                    throw std::overflow_error("layer " + std::to_string(r.layer) + "/" + std::to_string(r.dt) + ": shape outside the 32-bit coordinate range");
                b.xy[at + i] = (int32_t)x; b.xy[at + i + 1] = (int32_t)y;
            }
            full();
        }
    }
    void rest() { for (size_t k = 0; k < batch.size(); ++k) flush(k); }
};
}  // namespace
extern "C" int ldb_stream_shapes(const char* path, const char* cell, int nsel, const int* layers, const int* dts,
                                 ldb_shape_cb cb, void* ud, int64_t* nshapes, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    if (!path || !cb || nsel < 1 || !nshapes) return -1;
    std::map<std::pair<int, int>, int> sel; *nshapes = 0;
    for (int i = 0; i < nsel; ++i) sel[{ layers[i], dts[i] }] = i;
    auto pass = [&](ShapeStream& S) {
        try { const int rc = stream_file(path, errbuf, errbuf_sz, [&](LdbFile* f) { return parse_oasis_shapes(f, &S); }); if (rc == 0) S.rest(); *nshapes = S.given; return rc; }
        catch (const ShapeStream::Stopped&) { return 1; }
    };
    if (!cell || !*cell) {
        ShapeStream S(sel, (size_t)nsel, cb, ud); S.flat_only = true;
        const int rc = pass(S);
        if (rc != 2) return rc;
        if (S.given && cb(ud, -1, 0, nullptr, 0, nullptr)) return 1;         // forget what was given
    }
    std::vector<std::vector<ldbflat::Affine>> places; Structure T(sel); std::set<std::pair<int, int>> slanted; bool turned = false, missing = false;
    int rc = stream_file(path, errbuf, errbuf_sz, [&](LdbFile* f) {
        const int r = parse_oasis_shapes(f, &T); if (r) return r;
        places.resize(f->cells.size()); slanted = f->approx_layers;
        std::vector<std::string> roots;
        if (cell && *cell) { if (!ldb_find_cell_with_libs(f, cell)) { missing = true; return 0; } roots.push_back(cell); }
        else for (size_t k : ldb_flat_roots(f)) roots.push_back(f->cells[k].name);
        for (auto& n : roots) ldb_check_flat_work(f, ldb_find_cell_with_libs(f, n), "ldb_stream_shapes");
        LdbWalkStack st;
        auto leaf = [&](LdbCell& c, const ldbflat::Affine& a) {
            const size_t i = (size_t)(&c - f->cells.data()); if (i >= T.has.size() || !T.has[i]) return;
            int64_t m[4], tx, ty; if (!a.orthogonal(m, tx, ty)) turned = true;
            places[i].push_back(a);
        };
        for (auto& n : roots) ldb_flat_walk(f, n, ldbflat::Affine(), st, leaf);
        return 0; });
    if (rc) return rc;
    if (missing) { if (errbuf && errbuf_sz) snprintf(errbuf, errbuf_sz, "no cell %s", cell); return -2; }
    ShapeStream S(sel, (size_t)nsel, cb, ud); S.places = &places; bool any = turned;
    if (!turned) for (auto& k : sel) { S.skip[(size_t)k.second] = !slanted.count(k.first); any = any || slanted.count(k.first); }
    if (any) rc = pass(S);
    *nshapes = std::max<int64_t>(*nshapes, T.seen);
    return rc;
 LDB_API_CATCH_EB(-1, errbuf, errbuf_sz) }
