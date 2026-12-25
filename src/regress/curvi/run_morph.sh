#!/bin/bash
# run_morph.sh OUT DESIGN.oas... : any-angle morphology + BBOX NOT curve on every layer of each design.
#   MAGPARSER (var anyangle 1, LAYER_DIGEST, ASSERT_ZERO / ASSERT_THIN self checks), then a KLayout >= 0.30
#   comparison in the IIC-OSIC-TOOLS image under rootless podman (host KLayout 0.27 is too old).
# env: MAGPARSER_EXE  (default ../../MAGPARSER.exe)
#      DISTS          distances in um (default "0.25 1.0 4.0")
#      SEL            "66/20,65/20,..." renumber the chosen layers to 1/0, 2/0, ... (designs with datatypes)
#      KL_MOUNT       host directory bind-mounted into the container; must contain OUT, the designs and
#                     this directory (default /scratch1)
#      KL_IMAGE       default docker.io/hpretl/iic-osic-tools:2026.08
# Output per design OUT/<name>/: run.ctr mag.log mag.err kl.log (KLMORPH lines) idw.log (IDW lines),
# and a one-line verdict summary per design on stdout.
command -v timeout >/dev/null 2>&1 || timeout() { perl -e 'alarm shift; exec @ARGV or exit 127' "$@"; }   # macOS: no coreutils timeout
H=$(cd "$(dirname "$0")" && pwd)
MP=$(readlink -f "${MAGPARSER_EXE:-$H/../../MAGPARSER.exe}")
mkdir -p "$1"
OUT=$(readlink -f "$1")
shift
DISTS=${DISTS:-"0.25 1.0 4.0"}
KL_MOUNT=${KL_MOUNT:-/scratch1}
KL_IMAGE=${KL_IMAGE:-docker.io/hpretl/iic-osic-tools:2026.08}
export OMP_STACKSIZE=1G
ulimit -s unlimited

kl() {
  podman run --rm -i --user 0:0 --security-opt label=disable -v "$KL_MOUNT:$KL_MOUNT" --entrypoint /bin/bash \
    "$KL_IMAGE" -lc "$1" 2>&1 | /usr/bin/grep -v '^\[INFO\]'
}

DES=""
for f in "$@"; do
  f=$(readlink -f "$f")
  DES="$DES $f"
  n=$(basename "$f" .oas)
  d=$OUT/$n
  mkdir -p "$d/tmp"
  if [ -n "$SEL" ]; then
    kl "klayout -b -r $H/kl_aug2.py -rd src=$f -rd out=$d/aug.oas -rd margin=12000 -rd sel=$SEL" > "$d/aug.log"
  else
    kl "klayout -b -r $H/kl_aug.py -rd src=$f -rd out=$d/aug.oas -rd margin=12000" > "$d/aug.log"
  fi
  L=$(sed -n 's/^AUG layer \([0-9]*\)\/0 .*/\1/p' "$d/aug.log" | tr '\n' ' ')
  echo "$n layers: $L" > "$d/layers.txt"
  python3 "$H/gen_ctr.py" "$d/aug.oas" "$d" "$L" "$DISTS" > "$d/run.ctr"
  ( cd "$(dirname "$MP")" && MAGPARSER_OAS_LOOPS=1 MAGPARSER_LAYER_DIGEST=1 /usr/bin/time -f "TIME %e s MAXRSS %M KB" \
      timeout 3600 "$MP" "$d/run.ctr" 64 > "$d/mag.log" 2> "$d/mag.err"; echo "RC $?" >> "$d/mag.log" )
  rm -rf "$d/tmp"
done

kl "for f in $DES; do n=\$(basename \$f .oas); d=$OUT/\$n; L=\$(cut -d: -f2 \$d/layers.txt); \
  klayout -b -r $H/kl_morph_check.py -rd here=$H -rd aug=\$d/aug.oas -rd res=\$d -rd layers=\"\$L\" -rd dists=\"$DISTS\" > \$d/kl.log 2>&1 & \
  klayout -b -r $H/kl_idwidth.py -rd here=$H -rd res=\$d > \$d/idw.log 2>&1 & wait; done"

for f in $DES; do
  d=$OUT/$(basename "$f" .oas)
  na=$(/usr/bin/grep -c 'ASSERT_ZERO fail' "$d/mag.log")
  rc=$(tail -1 "$d/mag.log")
  v=$(/usr/bin/grep KLMORPH "$d/kl.log" | /usr/bin/grep -v INFO | awk '{print $3"="$NF}' | sort | uniq -c | awk '{printf "%s:%s ",$2,$1}')
  echo "$(basename "$d") assert_fail=$na $rc | $v"
done
