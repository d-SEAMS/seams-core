#!/usr/bin/env bash
# Build a LAMMPS that contains compute dseams and run extras/lammps/in.dseams.
# The style is the source of the plugin, engines/lammps/compute_dseams.cpp.
# Usage: extras/lammps/build_compute.sh /path/to/seams-core-prefix [lammps-src]
# BUILD_MPI=on links LAMMPS with MPI, and JOBS sets the number of compilers.
set -euo pipefail
PREFIX="${1:?prefix that contains include/seams.h and seams.pc}"
HERE="$(cd "$(dirname "$0")" && pwd)"
STYLE="$HERE/../../engines/lammps"
SRC="${2:-$HERE/../../.lammps-src}"
for dir in "$PREFIX/lib" "$PREFIX/lib64" "$PREFIX/lib/$(uname -m)-linux-gnu"; do
  PKG_CONFIG_PATH="$dir/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
done
export PKG_CONFIG_PATH
LIBDIR=$(pkg-config --variable=libdir seams)
if [[ ! -d "$SRC/.git" ]]; then
  git clone --depth 1 --branch stable_22Jul2025_update5 \
    https://github.com/lammps/lammps.git "$SRC"
fi
cp -f "$STYLE/compute_dseams.cpp" "$STYLE/compute_dseams.h" "$SRC/src/"
cmake -S "$SRC/cmake" -B "$SRC/build-dseams" \
  -D CMAKE_BUILD_TYPE=Release \
  -D BUILD_MPI="${BUILD_MPI:-off}" \
  -D BUILD_SHARED_LIBS=off \
  -D PKG_MOLECULE=on \
  -D CMAKE_CXX_FLAGS="$(pkg-config --cflags seams)" \
  -D CMAKE_CXX_STANDARD_LIBRARIES="$(pkg-config --libs seams) -Wl,-rpath,$LIBDIR"
cmake --build "$SRC/build-dseams" -j"${JOBS:-$(nproc)}" --target lmp
LMP="$SRC/build-dseams/lmp"
test -x "$LMP"
cd "$HERE"
"$LMP" -in in.dseams
test -s dump.chill
# four atoms, last column is the CHILL+ integer
awk 'BEGIN{n=0} $1+0==$1 && NF>=6 {n++; if($NF+0<0 || $NF+0>8) bad=1} END{if(n<4 || bad) exit 1}' dump.chill
echo "compute dseams wrote dump.chill"
