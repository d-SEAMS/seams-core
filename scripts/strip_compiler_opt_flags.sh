#!/bin/sh
# Copyright (c) d-SEAMS developers
# Drop whole-token compiler -O flags from the language variables.
# Pixi executes this file and keeps the variables it exports. A recipe
# or shell entry point sources it before meson setup. -Wl,-O2 is not a
# compiler -O token and is left alone.

_seams_strip_self=$0
if [ -n "${BASH_SOURCE:-}" ]; then
  _seams_strip_self=$BASH_SOURCE
fi
_seams_strip_dir=$(CDPATH= cd -- "$(dirname -- "$_seams_strip_self")" && pwd)
_seams_strip_py=$_seams_strip_dir/strip_compiler_opt_flags.py

_seams_strip_one() {
  _seams_value=$(python3 "$_seams_strip_py" --strip-value "$1") || exit 1
  printf '%s' "$_seams_value"
}

if [ -n "${CFLAGS+x}" ]; then
  CFLAGS=$(_seams_strip_one "$CFLAGS") || exit 1
  export CFLAGS
fi
if [ -n "${CXXFLAGS+x}" ]; then
  CXXFLAGS=$(_seams_strip_one "$CXXFLAGS") || exit 1
  export CXXFLAGS
fi
if [ -n "${OBJCFLAGS+x}" ]; then
  OBJCFLAGS=$(_seams_strip_one "$OBJCFLAGS") || exit 1
  export OBJCFLAGS
fi
if [ -n "${OBJCXXFLAGS+x}" ]; then
  OBJCXXFLAGS=$(_seams_strip_one "$OBJCXXFLAGS") || exit 1
  export OBJCXXFLAGS
fi
if [ -n "${FFLAGS+x}" ]; then
  FFLAGS=$(_seams_strip_one "$FFLAGS") || exit 1
  export FFLAGS
fi
if [ -n "${FCFLAGS+x}" ]; then
  FCFLAGS=$(_seams_strip_one "$FCFLAGS") || exit 1
  export FCFLAGS
fi
if [ -n "${FORTRANFLAGS+x}" ]; then
  FORTRANFLAGS=$(_seams_strip_one "$FORTRANFLAGS") || exit 1
  export FORTRANFLAGS
fi
if [ -n "${CPPFLAGS+x}" ]; then
  CPPFLAGS=$(_seams_strip_one "$CPPFLAGS") || exit 1
  export CPPFLAGS
fi
if [ -n "${DEBUG_CFLAGS+x}" ]; then
  DEBUG_CFLAGS=$(_seams_strip_one "$DEBUG_CFLAGS") || exit 1
  export DEBUG_CFLAGS
fi
if [ -n "${DEBUG_CXXFLAGS+x}" ]; then
  DEBUG_CXXFLAGS=$(_seams_strip_one "$DEBUG_CXXFLAGS") || exit 1
  export DEBUG_CXXFLAGS
fi
if [ -n "${DEBUG_OBJCFLAGS+x}" ]; then
  DEBUG_OBJCFLAGS=$(_seams_strip_one "$DEBUG_OBJCFLAGS") || exit 1
  export DEBUG_OBJCFLAGS
fi
if [ -n "${DEBUG_OBJCXXFLAGS+x}" ]; then
  DEBUG_OBJCXXFLAGS=$(_seams_strip_one "$DEBUG_OBJCXXFLAGS") || exit 1
  export DEBUG_OBJCXXFLAGS
fi
if [ -n "${DEBUG_FFLAGS+x}" ]; then
  DEBUG_FFLAGS=$(_seams_strip_one "$DEBUG_FFLAGS") || exit 1
  export DEBUG_FFLAGS
fi
if [ -n "${DEBUG_FCFLAGS+x}" ]; then
  DEBUG_FCFLAGS=$(_seams_strip_one "$DEBUG_FCFLAGS") || exit 1
  export DEBUG_FCFLAGS
fi
if [ -n "${DEBUG_FORTRANFLAGS+x}" ]; then
  DEBUG_FORTRANFLAGS=$(_seams_strip_one "$DEBUG_FORTRANFLAGS") || exit 1
  export DEBUG_FORTRANFLAGS
fi
if [ -n "${DEBUG_CPPFLAGS+x}" ]; then
  DEBUG_CPPFLAGS=$(_seams_strip_one "$DEBUG_CPPFLAGS") || exit 1
  export DEBUG_CPPFLAGS
fi
