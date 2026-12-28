#!/bin/bash
# Copyright (c) d-SEAMS developers
set -euxo pipefail

# conda-forge's compiler activation sets MESON_ARGS (prefix, libdir,
# buildtype, and the cross file when cross-compiling).
if [[ -z "${MESON_ARGS:-}" ]]; then
  MESON_ARGS="-Dbuildtype=release --prefix=${PREFIX} -Dlibdir=lib"
fi

# Every optional backend that is not a conda-forge package is off, and
# nodownload makes a missing subproject an error instead of a fetch.
# chemfiles stays off until conda-forge ships one that passes the
# mmCIF probe (cmake/chemfiles_mmcif_probe.cpp); the build would
# otherwise download and patch 0.10.4.
# The linux archive script sets SEAMS_WITH_READCON=enabled, because the
# source archive it builds carries the readcon wraps. Every other build,
# including conda-forge and a checkout where the wrap directory is
# already present, leaves the reader off.
if [[ ${SEAMS_WITH_READCON:-} == enabled ]]; then
  readcon_opt=-Dwith_readcon=enabled
else
  readcon_opt=-Dwith_readcon=disabled
fi
#
# with_backward stays enabled: conda-forge's backward-cpp installs only
# a build-time BackwardConfig.cmake meant for add_subdirectory()/
# add_backward(), not a find_package()-able target, so Meson's
# dependency() cannot locate it, and nodownload rules out a wrap fetch
# during this network-free script. The release source archive
# provides the patched backward-cpp wrap and the LinkCell source.
# LinkCell's src/error.cpp is the key
# function, built by linkcell's own meson as the shared library
# linkcell_eh, so this script does not patch that tree.

# Compiler activation's -O2 is a whole token in CFLAGS, CXXFLAGS,
# FFLAGS, and CPPFLAGS. Meson appends those after its own -O flag.
# conda-forge runs this script from RECIPE_DIR, which is not inside the
# source tree, so the helper is found through SRC_DIR, the working
# directory, rather than next to this file. SEAMS_STRIP_SCRIPT_DIR
# overrides both.
SEAMS_STRIP_SCRIPT_DIR="${SEAMS_STRIP_SCRIPT_DIR:-${SRC_DIR:-$PWD}/scripts}"
export SEAMS_STRIP_SCRIPT_DIR
. "$SEAMS_STRIP_SCRIPT_DIR/strip_compiler_opt_flags.sh"

meson setup _build_lib ${MESON_ARGS} \
  --wrap-mode=nodownload \
  -Dwith_tests=false \
  -Dwith_cli=true \
  -Dwith_blas=disabled \
  -Dwith_chemfiles=disabled \
  "$readcon_opt" \
  -Dwith_minimage=disabled \
  -Dwith_gpulite=disabled \
  -Dwith_openmp_offload=disabled \
  -Dwith_mpi=disabled \
  -Dwith_lammps=disabled \
  -Dwith_gromacs=disabled \
  -Dwith_openmm=disabled \
  -Dwith_plumed=disabled \
  -Dwith_ira=disabled \
  -Dwith_sphericart=disabled \
  -Dwith_csm=disabled \
  -Dwith_spglib=disabled \
  -Dwith_nauty=disabled \
  -Dwith_backward=enabled

meson compile -C _build_lib -j "${CPU_COUNT:-2}"
# The command-line tools compile their own crash handler against backward.hpp.
# Only linkcell_eh and the engine libraries belong in the public prefix.
meson install -C _build_lib --no-rebuild --skip-subprojects=backward-cpp
