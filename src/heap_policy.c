/* File   : heap_policy.c
 * Author : Sandeep Koranne (C) 2026. All rights reserved.
 * Purpose: give freed memory back to the system.
 *
 * Two allocators kept what the engine had freed (measured on the any-angle stress case: 0.4 GB resident
 * with no layer in memory, twice the live data during the run):
 *
 *   - glibc raises its mmap threshold to the size of the largest block ever freed (up to 32 MB), so
 *     later large arrays come from the heap and leave holes there. A fixed threshold keeps every
 *     large array in its own mapping, which free() returns at once.
 *   - the ifx runtime allocates through kmp_aligned_malloc of libiomp5 (weak reference) in every
 *     -qopenmp program. That allocator has pools per thread, and a block freed by another thread is
 *     only recovered at the owner's next allocation. The definitions below resolve the references of
 *     the Fortran runtime to malloc / free. libiomp5's own data is not affected (it uses
 *     ___kmp_allocate).
 *   - nvfortran links libnvmalloc, a jemalloc. It keeps freed pages of an arena until a thread of that
 *     arena allocates again, and gives them back with MADV_FREE, which leaves them resident until the
 *     system is short of memory. malloc_conf makes it return them at once (MALLOC_CONF in the
 *     environment wins).
 *
 * mainmagparser.f90 calls magparser_heap_policy(), which also makes the linker take this object from
 * the library. MALLOC_MMAP_THRESHOLD_ in the environment wins over the value set here. */
#include <stdlib.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

/* read by jemalloc when it starts; unused by other allocators */
const char *malloc_conf = "dirty_decay_ms:0,muzzy_decay_ms:0";

void magparser_heap_policy(void)
{
#if defined(__GLIBC__)
    if (!getenv("MALLOC_MMAP_THRESHOLD_")) mallopt(M_MMAP_THRESHOLD, 4 << 20);
#endif
}

#if defined(MAGPARSER_IFX) && defined(__GLIBC__)
/* all five, so that no block is freed by the other allocator */
void *kmp_malloc(size_t n) { return malloc(n); }
void *kmp_calloc(size_t n, size_t size) { return calloc(n, size); }
void *kmp_aligned_malloc(size_t n, size_t align) { return align <= 16 ? malloc(n) : memalign(align, n); }
void *kmp_realloc(void *p, size_t n) { return realloc(p, n); }
void kmp_free(void *p) { free(p); }
#endif
