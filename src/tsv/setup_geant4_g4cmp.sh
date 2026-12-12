#!/usr/bin/env bash
set -euo pipefail
# Setup GEANT4 + G4CMP for MAGPARSER TSV photon/phonon simulation.
# Refs:
#   Brandt et al., "Semiconductor phonon and charge transport Monte Carlo simulation using Geant4",
#   arXiv:1403.4984v1 (2014). https://arxiv.org/abs/1403.4984
#   G4CMP: https://github.com/kelseymh/G4CMP (canonical) / https://github.com/G4CMP/G4CMP.git (mirror)

PREFIX="${PREFIX:-$HOME/opt/geant4-g4cmp}"
SRC="${SRC:-$PREFIX/src}"
BUILD="${BUILD:-$PREFIX/build}"
JOBS="${JOBS:-$(nproc)}"
GEANT4_TAG="${GEANT4_TAG:-v11.2.2}"
G4CMP_REPO="${G4CMP_REPO:-https://github.com/G4CMP/G4CMP.git}"
G4CMP_TAG="${G4CMP_TAG:-master}"

mkdir -p "$SRC" "$BUILD"

if [ ! -d "$SRC/geant4/.git" ]; then
  git clone --depth 1 --branch "$GEANT4_TAG" https://github.com/Geant4/geant4.git "$SRC/geant4"
else
  git -C "$SRC/geant4" fetch --depth 1 origin "$GEANT4_TAG" && git -C "$SRC/geant4" checkout "$GEANT4_TAG"
fi

cmake -S "$SRC/geant4" -B "$BUILD/geant4" \
  -DCMAKE_INSTALL_PREFIX="$PREFIX/geant4" \
  -DCMAKE_BUILD_TYPE=Release \
  -DGEANT4_INSTALL_DATA=ON \
  -DGEANT4_USE_GDML=OFF \
  -DGEANT4_USE_OPENGL_X11=OFF \
  -DGEANT4_USE_QT=OFF \
  -DGEANT4_USE_SYSTEM_EXPAT=ON \
  -DGEANT4_BUILD_MULTITHREADED=ON
cmake --build "$BUILD/geant4" -j "$JOBS"
cmake --install "$BUILD/geant4"

# shellcheck disable=SC1091
source "$PREFIX/geant4/bin/geant4.sh"

if [ ! -d "$SRC/G4CMP/.git" ]; then
  git clone --depth 1 --branch "$G4CMP_TAG" "$G4CMP_REPO" "$SRC/G4CMP"
else
  git -C "$SRC/G4CMP" fetch --depth 1 origin "$G4CMP_TAG" && git -C "$SRC/G4CMP" checkout "$G4CMP_TAG"
fi

cmake -S "$SRC/G4CMP" -B "$BUILD/G4CMP" \
  -DCMAKE_INSTALL_PREFIX="$PREFIX/G4CMP" \
  -DCMAKE_BUILD_TYPE=Release \
  -DGeant4_DIR="$PREFIX/geant4/lib/cmake/Geant4"
cmake --build "$BUILD/G4CMP" -j "$JOBS"
cmake --install "$BUILD/G4CMP"

cat > "$PREFIX/env.sh" <<ENV
# source this before building MAGPARSER with USE_GEANT4=1
source "$PREFIX/geant4/bin/geant4.sh"
export G4CMP_HOME="$PREFIX/G4CMP"
source "\$G4CMP_HOME/share/G4CMP/g4cmp_env.sh" 2>/dev/null || true
export G4LATTICEDATA="\${G4LATTICEDATA:-\$G4CMP_HOME/share/G4CMP/CrystalMaps}"
export CMAKE_PREFIX_PATH="$PREFIX/G4CMP:\${CMAKE_PREFIX_PATH:-}"
export LD_LIBRARY_PATH="$PREFIX/G4CMP/lib:$PREFIX/G4CMP/lib64:\${LD_LIBRARY_PATH:-}"
ENV

echo "GEANT4+G4CMP installed under $PREFIX"
