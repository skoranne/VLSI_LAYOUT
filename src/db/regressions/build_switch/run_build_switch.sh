#!/bin/bash
# db/Makefile: a build with another configuration (GPU engine on or off, other flags) must leave the
# library with the objects of that configuration, and one with the same must do nothing.
# Compilers that only write empty objects stand in for g++ and nvcc: no toolkit needed, takes a second.
# Usage: run_build_switch.sh     exit 0 = pass
DB="$(cd "$(dirname "$0")/../.." && pwd)"; W="$(mktemp -d "${TMPDIR:-/tmp}/build_switch.XXXXXX")"; fails=0
mkdir -p "$W/cuda/bin" "$W/cuda/include/cub" "$W/db"
touch "$W/cuda/include/cuda_runtime.h" "$W/cuda/include/cub/cub.cuh"
cp "$DB"/*.cpp "$DB"/*.hpp "$DB"/*.h "$DB"/*.cu "$DB"/*.cuh "$DB"/*.mk "$DB/Makefile" "$W/db/"
printf '%s\n' '#!/bin/bash' 'echo "$@" >> "$0.log"' 'while [ $# -gt 0 ]; do [ "$1" = -o ] && { : > "$2"; exit 0; }; shift; done' > "$W/cxx"
chmod +x "$W/cxx"; cp "$W/cxx" "$W/cuda/bin/nvcc"
build() { make -C "$W/db" CXX="$W/cxx" CUDA_HOME="$W/cuda" NVCOMP=0 "$@" liblayoutdb.a > "$W/log" 2>&1; }
t() {        # t <name> <engine object in the library> <compilations: some|none> <make arguments>
    local name=$1 want=$2 work=$3 got n; shift 3; rm -f "$W/cxx.log"; build "$@"
    got="$(ar t "$W/db/liblayoutdb.a" | /usr/bin/grep '^gpu_flat')"; n=none; [ -s "$W/cxx.log" ] && n=some
    if [ "$got" = "$want" ] && [ $n = "$work" ]; then echo "PASS $name"; else echo "FAIL $name ($got, compiled $n)"; fails=$((fails+1)); fi
}
t cpu           gpu_flat_kernel_stub.o some GPU_FLAT=0
t cpu_again     gpu_flat_kernel_stub.o none GPU_FLAT=0
t gpu           gpu_flat_kernel_cu.o   some GPU_FLAT=1
t gpu_again     gpu_flat_kernel_cu.o   none GPU_FLAT=1
t back_to_cpu   gpu_flat_kernel_stub.o some GPU_FLAT=0
t other_flags   gpu_flat_kernel_stub.o some GPU_FLAT=0 CXXFLAGS=-O0
[ $fails = 0 ] && rm -rf "$W"
exit $fails
