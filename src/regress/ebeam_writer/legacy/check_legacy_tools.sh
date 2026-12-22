#!/usr/bin/env bash
# Byte identity of the pre-existing tools after the ebeam_writer branch (they are reused, not changed):
#   1. db_multibeam_writer default (fracture=pixel) mode: master build vs this tree's build, through
#      src/regress/ebeam_circle/legacy/check_legacy_identity.sh (4 configurations per input);
#   2. src/regress/ebeam_mc/ebeam_mc.jl legacy CPU mode (--synthetic-sky130): master copy vs this
#      tree, every output file compared with cmp.
# The master sources are taken with `git archive` / `git show` into WORKDIR; no checkout is touched.
# Usage: check_legacy_tools.sh [WORKDIR] [REF=master]     exit 0 = identical
set -u
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../../../.." && pwd)
WD=${1:-$(mktemp -d -t ebwlegacy.XXXXXX)}; REF=${2:-master}; mkdir -p "$WD"
JULIA=${JULIA:-julia}
LDF="-lz -pthread"; [ "$(uname)" = Darwin ] && LDF="$LDF -Wl,-U,_plc_signature -Wl,-U,_plc_decode_boxes_ccompat"
fail=0
# 1. writer
NEW=$ROOT/src/db/db_multibeam_writer
if [ ! -x "$NEW" ]; then (cd "$ROOT/src/db" && make db_multibeam_writer LDFLAGS="$LDF" > "$WD/build_new.log" 2>&1) || { echo "FAIL build (this tree)"; exit 2; }; fi
mkdir -p "$WD/ref"
git -C "$ROOT" archive "$REF" src/db | tar -x -C "$WD/ref" || { echo "FAIL git archive $REF"; exit 2; }
(cd "$WD/ref/src/db" && make -j4 db_multibeam_writer LDFLAGS="$LDF" > "$WD/build_ref.log" 2>&1) || { echo "FAIL build ($REF)"; exit 2; }
"$ROOT/src/regress/ebeam_circle/legacy/check_legacy_identity.sh" "$WD/ref/src/db/db_multibeam_writer" "$NEW" "$WD/writer" || fail=1
# 2. ebeam_mc legacy mode
git -C "$ROOT" show "$REF:src/regress/ebeam_mc/ebeam_mc.jl" > "$WD/ebeam_mc_ref.jl" || { echo "FAIL git show"; exit 2; }
for side in ref new; do
  S=$WD/ebeam_mc_ref.jl; [ $side = new ] && S=$ROOT/src/regress/ebeam_mc/ebeam_mc.jl
  mkdir -p "$WD/mc_$side"
  (cd "$WD/mc_$side" && "$JULIA" --startup-file=no "$S" --synthetic-sky130 --layer LI1 --out out --nprimary 3000 > stdout.txt 2>&1; echo "rc=$?" >> stdout.txt)
  # wall-clock lines are not part of the result
  grep -v -i "time\|elapsed\| s$" "$WD/mc_$side/stdout.txt" > "$WD/mc_$side/stdout.filtered"
done
for f in $(cd "$WD/mc_ref/out" && ls); do
  if cmp -s "$WD/mc_ref/out/$f" "$WD/mc_new/out/$f"; then echo "identical ebeam_mc/$f"; else echo "DIFFERENT ebeam_mc/$f"; fail=1; fi
done
cmp -s "$WD/mc_ref/stdout.filtered" "$WD/mc_new/stdout.filtered" && echo "identical ebeam_mc/stdout" || { echo "DIFFERENT ebeam_mc/stdout"; fail=1; }
[ $fail = 0 ] && echo "PASS legacy tools byte identity vs $REF ($WD)" || echo "FAIL legacy tools byte identity vs $REF ($WD)"
exit $fail
