#!/bin/bash
# Build and run the GEANT4 reference cases (GEANT4 11.2.2 at ~/opt/geant4-g4cmp on spark).
#   run_g4.sh [WORKDIR]   -> WORKDIR/g4_<stack>_<E>keV_<physics>.tsv ; copy them to results/physics/g4/
# Single-threaded, ~1-2 min each at 200k electrons (50 keV) / 100k (5 keV), < 70 MB RSS.  On the
# shared host run it niced; GPU or heavy jobs go under flock /tmp/metafd_gpu.lock (this one is neither).
set -eu
HERE=$(cd "$(dirname "$0")" && pwd); WD=${1:-$PWD}; mkdir -p "$WD"; cd "$WD"
source ~/opt/geant4-g4cmp/geant4/bin/geant4.sh > /dev/null
G=~/opt/geant4-g4cmp/geant4/bin/geant4-config
g++ -O2 -std=c++17 $($G --cflags) "$HERE/g4_ebeam_psf.cc" -o g4_ebeam_psf $($G --libs)
for c in "euv 50 200000 11 opt4" "euv50 5 100000 12 opt4" "cr 50 200000 13 opt4" "cr50 5 100000 14 opt4" "euv 50 200000 15 livermore"; do
  set -- $c
  /usr/bin/time -f "$1 $2 $5 t=%e s rss=%M kB" nice -n 10 ./g4_ebeam_psf $1 $2 $3 $4 g4_$1_$2keV_$5.tsv $5 > log_$1_$2_$5.txt 2>&1
  tail -1 log_$1_$2_$5.txt
done
