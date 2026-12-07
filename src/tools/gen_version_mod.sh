#!/bin/sh
# Write version_mod.f90 (commit_hash = `git describe --always --dirty`) only when its content
# changes, so make does not recompile its users after unrelated git index updates.
#   usage: tools/gen_version_mod.sh [OUT]   (default: version_mod.f90 in the current directory)
out="${1:-version_mod.f90}"
desc=$(git describe --always --dirty 2>/dev/null || echo unknown)
tmp="$out.tmp.$$"
{
    echo "module version_mod"
    echo "  implicit none"
    echo "  character(len=*), parameter :: commit_hash = '$desc'"
    echo "end module version_mod"
} > "$tmp"
if [ -f "$out" ] && cmp -s "$tmp" "$out"; then
    rm -f "$tmp"
else
    mv -f "$tmp" "$out"
fi
