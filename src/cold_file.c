/* File   : cold_file.c
 * Author : Sandeep Koranne (C) 2026. All rights reserved.
 * Purpose: packed geometry on disk, for layers larger than memory.
 *
 * The packed forms of the any-angle engine (outline_store.f90, trap_compact.f90) are blocks of bytes,
 * written once and read many times. When the process holds more memory than its budget, new blocks go
 * to a file instead of the heap; what stays in memory is the index and the blocks that a band is
 * working on. The file has no name (it goes away with the process, however that ends), and the space of
 * a dropped block is given back to the file system at once.
 *
 * A block is known by a number that is never used again, with a count of its owners: a layer copy
 * shares the blocks of its source. Reading a block that was dropped is an error, never other data.
 *
 *   MAGPARSER_COLD_RAM_GB   resident memory from which on new blocks go to disk. Default: half of the
 *                           machine's memory; also when less than a tenth of it is available. 0: always,
 *                           negative: never.
 *   MAGPARSER_COLD_DIR      folder of the file. Default: `var temp_folder`, TMPDIR, /tmp.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach/mach.h>
#endif

typedef struct { int64_t off, len; int32_t owners; } Block;

static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static Block *blk;                       /* blk[id - 1] */
static int64_t nblk, cap, tail, size, live, peak;
static int fd = -1, broken;
static char dir[4096];

/* the folder from the control file; without effect once the file is open */
void cold_file_dir(const char *path)
{
    pthread_mutex_lock(&mu);
    if (path) snprintf(dir, sizeof dir, "%s", path);
    pthread_mutex_unlock(&mu);
}

static int open_in(const char *d)
{
    char p[4200]; int f = -1;
    if (!d || !*d) return -1;
#ifdef O_TMPFILE
    f = open(d, O_TMPFILE | O_RDWR | O_CLOEXEC, 0600);
#endif
    if (f < 0) {
        snprintf(p, sizeof p, "%s/magparser_cold_XXXXXX", d);
        f = mkstemp(p);
        if (f >= 0) unlink(p);
    }
    return f;
}

static int open_file(void)               /* mu held */
{
    if (fd >= 0) return 0;
    if (broken) return -1;
    if ((fd = open_in(getenv("MAGPARSER_COLD_DIR"))) < 0 && (fd = open_in(dir)) < 0 &&
        (fd = open_in(getenv("TMPDIR"))) < 0) fd = open_in("/tmp");
    if (fd < 0) {
        broken = 1;
        fprintf(stderr, "WARNING: cold file: no folder to write to (%s); packed layers stay in memory\n", strerror(errno));
        return -1;
    }
    return 0;
}

static void punch(int64_t off, int64_t len)
{
#if defined(FALLOC_FL_PUNCH_HOLE)
    (void)!fallocate(fd, FALLOC_FL_PUNCH_HOLE | FALLOC_FL_KEEP_SIZE, off, (len + 4095) & ~(int64_t)4095);
#elif defined(F_PUNCHHOLE)
    fpunchhole_t h; memset(&h, 0, sizeof h);
    h.fp_offset = off; h.fp_length = (len + 4095) & ~(int64_t)4095;
    (void)fcntl(fd, F_PUNCHHOLE, &h);
#else
    (void)off; (void)len;
#endif
}

/* n bytes to disk. The number of the block (> 0), or 0: it could not be written, keep it in memory. */
int64_t cold_put(const void *b, int64_t n)
{
    int64_t off, id, done = 0;
    pthread_mutex_lock(&mu);
    if (n <= 0 || broken || open_file()) { pthread_mutex_unlock(&mu); return 0; }
    off = tail; tail += (n + 4095) & ~(int64_t)4095;
    /* the length goes ahead of the data: a file system that sees a file grow reserves far more than it needs */
    if (tail > size && ftruncate(fd, tail + ((int64_t)1 << 30)) == 0) size = tail + ((int64_t)1 << 30);
    pthread_mutex_unlock(&mu);
    while (done < n) {
        const ssize_t w = pwrite(fd, (const char *)b + done, (size_t)(n - done), off + done);
        if (w < 0 && errno == EINTR) continue;
        if (w <= 0) {
            const int e = w < 0 ? errno : ENOSPC;
            punch(off, n);
            pthread_mutex_lock(&mu);
            if (!broken) fprintf(stderr, "WARNING: cold file: write failed (%s); packed layers stay in memory from here on\n", strerror(e));
            broken = 1;
            pthread_mutex_unlock(&mu);
            return 0;
        }
        done += w;
    }
    pthread_mutex_lock(&mu);
    if (nblk == cap) {
        const int64_t c = cap ? 2 * cap : 1024; Block *g = realloc(blk, (size_t)c * sizeof *g);
        if (!g) { pthread_mutex_unlock(&mu); punch(off, n); return 0; }
        blk = g; cap = c;
    }
    blk[nblk].off = off; blk[nblk].len = n; blk[nblk].owners = 1;
    id = ++nblk;
    live += n; if (live > peak) peak = live;
    pthread_mutex_unlock(&mu);
    return id;
}

/* 0 ok, 1: no such block (any more), or another length, 2: read error */
int cold_get(int64_t id, void *b, int64_t n)
{
    int64_t off = 0, done = 0; int bad;
    pthread_mutex_lock(&mu);
    bad = id < 1 || id > nblk || blk[id - 1].owners <= 0 || blk[id - 1].len != n;
    if (!bad) off = blk[id - 1].off;
    pthread_mutex_unlock(&mu);
    if (bad) return 1;
    while (done < n) {
        const ssize_t r = pread(fd, (char *)b + done, (size_t)(n - done), off + done);
        if (r < 0 && errno == EINTR) continue;
        if (r <= 0) return 2;
        done += r;
    }
    return 0;
}

int64_t cold_size(int64_t id)
{
    int64_t n;
    pthread_mutex_lock(&mu);
    n = id < 1 || id > nblk || blk[id - 1].owners <= 0 ? 0 : blk[id - 1].len;
    pthread_mutex_unlock(&mu);
    return n;
}

void cold_share(int64_t id)              /* one owner more */
{
    pthread_mutex_lock(&mu);
    if (id >= 1 && id <= nblk && blk[id - 1].owners > 0) ++blk[id - 1].owners;
    pthread_mutex_unlock(&mu);
}

void cold_drop(int64_t id)               /* one owner less; the last one frees the space */
{
    int64_t off = 0, len = 0; int gone = 0;
    pthread_mutex_lock(&mu);
    if (id >= 1 && id <= nblk && blk[id - 1].owners > 0 && --blk[id - 1].owners == 0) {
        gone = 1; off = blk[id - 1].off; len = blk[id - 1].len; live -= len;
    }
    pthread_mutex_unlock(&mu);
    if (gone) punch(off, len);
}

/* bytes on disk now, and at most so far */
void cold_file_bytes(int64_t *now, int64_t *most)
{
    pthread_mutex_lock(&mu);
    *now = live; *most = peak;
    pthread_mutex_unlock(&mu);
}

static int64_t resident(void)            /* without the pages of mapped files, which cost nothing to drop */
{
#ifdef __APPLE__
    mach_task_basic_info_data_t t; mach_msg_type_number_t k = MACH_TASK_BASIC_INFO_COUNT;
    return task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&t, &k) == KERN_SUCCESS ? (int64_t)t.resident_size : 0;
#else
    long long size = 0, rss = 0, mapped = 0; FILE *f = fopen("/proc/self/statm", "r");
    if (!f) return 0;
    if (fscanf(f, "%lld %lld %lld", &size, &rss, &mapped) != 3) rss = mapped = 0;
    fclose(f);
    return (int64_t)(rss - mapped) * (int64_t)sysconf(_SC_PAGESIZE);
#endif
}

static int64_t available(int64_t total)  /* memory the system can still give without swapping */
{
    char l[256]; long long kb = -1; FILE *f = fopen("/proc/meminfo", "r");
    if (!f) return total;
    while (fgets(l, sizeof l, f)) if (sscanf(l, "MemAvailable: %lld", &kb) == 1) break;
    fclose(f);
    return kb < 0 ? total : (int64_t)kb * 1024;
}

int64_t cold_free_memory(void) { return available((int64_t)sysconf(_SC_PHYS_PAGES) * (int64_t)sysconf(_SC_PAGESIZE)); }

/* 1: new blocks belong on disk now */
int cold_wanted(void)
{
    static int64_t limit = -2, total; static double next; static int answer;
    struct timespec t; double now; int a;
    pthread_mutex_lock(&mu);
    if (limit == -2) {
        const char *e = getenv("MAGPARSER_COLD_RAM_GB"); char *end = 0; const double g = e ? strtod(e, &end) : 0;
        total = (int64_t)sysconf(_SC_PHYS_PAGES) * (int64_t)sysconf(_SC_PAGESIZE);
        limit = e && end != e ? (g < 0 ? -1 : (int64_t)(g * 1e9)) : total / 2;
    }
    if (limit < 0 || broken) { pthread_mutex_unlock(&mu); return 0; }
    clock_gettime(CLOCK_MONOTONIC, &t); now = (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
    if (now >= next) { answer = resident() >= limit || available(total) < total / 10; next = now + 0.02; }
    a = answer;
    pthread_mutex_unlock(&mu);
    return a;
}
