#!/bin/sh
# Copyright (c) d-SEAMS developers
# Drop whole-token compiler -O flags from the language variables.
# Pixi executes this file and keeps the variables it exports. A recipe
# or shell entry point sources it before meson setup. -Wl,-O2 is not a
# compiler -O token and is left alone.
#
# The work is done by strip_compiler_opt_flags.py, which also records the
# FORTIFY level that came with the removed -O flags in
# SEAMS_FORTIFY_SOURCE, so meson.build can restore it for an optimized
# build. Evaluating its output keeps this file to one place that knows
# the variable list.

# The helper's path has to survive both uses, and no single variable
# covers them: bash sets BASH_SOURCE for a sourced file, POSIX sh leaves
# $0 as the caller's name, and conda-forge keeps the recipe outside the
# source tree (RECIPE_DIR is not next to scripts/). Try the caller's view
# first, then SEAMS_STRIP_SCRIPT_DIR, then the working directory, which
# is the source tree for every in-tree caller.

if [ -n "${BASH_SOURCE:-}" ]; then
  _seams_strip_self=$BASH_SOURCE
else
  _seams_strip_self=$0
fi
_seams_strip_dir=$(CDPATH= cd -- "$(dirname -- "$_seams_strip_self")" 2>/dev/null && pwd)
if [ -n "$_seams_strip_dir" ] && [ -f "$_seams_strip_dir/strip_compiler_opt_flags.py" ]; then
  _seams_strip_py=$_seams_strip_dir/strip_compiler_opt_flags.py
elif [ -f "${SEAMS_STRIP_SCRIPT_DIR:-/nonexistent}/strip_compiler_opt_flags.py" ]; then
  _seams_strip_py=$SEAMS_STRIP_SCRIPT_DIR/strip_compiler_opt_flags.py
elif [ -f "$PWD/scripts/strip_compiler_opt_flags.py" ]; then
  _seams_strip_py=$PWD/scripts/strip_compiler_opt_flags.py
else
  printf '%s\n' \
    "strip_compiler_opt_flags.sh: cannot find strip_compiler_opt_flags.py" \
    "looked next to $_seams_strip_self, in \$SEAMS_STRIP_SCRIPT_DIR, and in \$PWD/scripts" >&2
  exit 1
fi

_seams_strip_assignments=$(python3 "$_seams_strip_py" --print-exports) || exit 1
if [ -n "$_seams_strip_assignments" ]; then
  eval "$_seams_strip_assignments" || exit 1
fi
