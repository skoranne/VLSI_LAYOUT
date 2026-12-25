// thread_count.hpp -- how many threads a loop may use when nobody said: OMP_NUM_THREADS, as the
// Fortran side does, else one per processor.  Without it a run held to a few threads (a shared
// machine, several runs side by side) still filled the whole machine from the C++ side.
#pragma once
#include <cstdlib>
#include <thread>

inline int default_threads() {
    static const int n = [] {
        const char* e = std::getenv("OMP_NUM_THREADS");              // a list gives the outermost level first
        const int t = e ? std::atoi(e) : 0;
        if (t > 0) return t;
        const int h = (int)std::thread::hardware_concurrency();
        return h > 0 ? h : 1;
    }();
    return n;
}
