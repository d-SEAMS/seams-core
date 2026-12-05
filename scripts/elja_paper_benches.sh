#!/usr/bin/env bash
# Exclusive-node remeasure of every d-SEAMS 2.0 paper timing row.
#
# Runs as an sbatch body on one exclusive node. Builds the tip tree, gates on
# a green test suite, builds the baseline tree in a git worktree, compiles the
# two baseline drivers directly against the baseline library, then runs the
# repo benches with pinned single-thread OpenMP (plus the named 1/2/4 sweep)
# and assembles one JSON object next to the logs.
#
# Environment:
#   SEAMS_ROOT  repo checkout to run from (default: directory of this script's
#               parent)
#   BASE_SHA    baseline commit (default: merge-base with main is NOT computed
#               here; the audited baseline is pinned)
#   OUT_DIR     output directory (default: $SEAMS_ROOT/bench-elja-$SLURM_JOB_ID)
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SEAMS_ROOT=${SEAMS_ROOT:-$(dirname "$SCRIPT_DIR")}
# Published d-SEAMS 1 is v1.0.1 (6e51956f), built by scripts/baseline_dseams1.sh.
# 1c8efa38 is a 2026 surrogate and is not the default.
BASE_SHA=${BASE_SHA:-6e51956f3b9059729f36bcc208f6b6d18c3fec22}
JOB_ID=${SLURM_JOB_ID:-nojob}
OUT_DIR=${OUT_DIR:-$SEAMS_ROOT/bench-elja-$JOB_ID}
BASE_TREE=${BASE_TREE:-$SEAMS_ROOT/../seams-base}

# Compute nodes have no git; the prep phase runs on the login node and leaves
# the baseline worktree plus the recorded tip SHA behind for the job body.
if [ "${1:-}" = "prep" ]; then
  cd "$SEAMS_ROOT"
  python3 input/fetch.py mW_cubic.lammpstrj
  if [[ -d ${SEAMS_PIXI_BIN:-$HOME/.pixi/bin} ]]; then
    export PATH=${SEAMS_PIXI_BIN:-$HOME/.pixi/bin}:$PATH
  fi
  if command -v pixi >/dev/null; then
    pixi install
    pixi run -- meson subprojects download || true
  fi
  git rev-parse HEAD > .tip_sha
  if [ ! -d "$BASE_TREE" ]; then
    git worktree add --detach "$BASE_TREE" "$BASE_SHA"
  fi
  if [[ -f $BASE_TREE/meson.build ]] && command -v pixi >/dev/null; then
    (cd "$BASE_TREE" &&
     pixi run --manifest-path "$SEAMS_ROOT/pixi.toml" -- \
       meson subprojects download || true)
  fi
  echo "prep done: tip $(cat .tip_sha), base tree $BASE_TREE"
  exit 0
fi

mkdir -p "$OUT_DIR"
cd "$SEAMS_ROOT"
if [[ ! -f input/traj/mW_cubic.lammpstrj ]]; then
  echo "input/traj/mW_cubic.lammpstrj is missing; run the prep stage" >&2
  exit 1
fi

log() { printf '%s %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$OUT_DIR/driver.log"; }

# ---------------------------------------------------------------- conditions
TIP_SHA=$(cat "$SEAMS_ROOT/.tip_sha" 2>/dev/null || echo unknown)
if [ ! -d "$BASE_TREE" ]; then
  log "baseline tree $BASE_TREE missing -- run 'elja_paper_benches.sh prep' on the login node first"
  exit 1
fi
log "tip $TIP_SHA base $BASE_SHA job $JOB_ID node $(hostname)"
{
  echo "hostname: $(hostname)"
  echo "jobid: $JOB_ID"
  echo "partition: ${SLURM_JOB_PARTITION:-unknown}"
  echo "tip_sha: $TIP_SHA"
  echo "base_sha: $BASE_SHA"
  lscpu | grep -E 'Model name|Socket|Core|Thread' || true
  echo "loadavg_at_start: $(cut -d' ' -f1 /proc/loadavg)"
} > "$OUT_DIR/conditions.txt"

# ------------------------------------------------------------------ tip build
if [[ -d ${SEAMS_PIXI_BIN:-$HOME/.pixi/bin} ]]; then
  export PATH=${SEAMS_PIXI_BIN:-$HOME/.pixi/bin}:$PATH
fi
if command -v pixi >/dev/null; then
  run() { pixi run --manifest-path "$SEAMS_ROOT/pixi.toml" -- "$@"; }
else
  run() { "$@"; }
fi

# The conda activation's -O2 must not outrank this release setup.
. "$SEAMS_ROOT/scripts/strip_compiler_opt_flags.sh"

log "configuring tip"
run meson setup build-tip --buildtype=release \
  -Dwith_tests=true \
  > "$OUT_DIR/tip-setup.log" 2>&1
run meson compile -C build-tip >> "$OUT_DIR/tip-setup.log" 2>&1
run meson configure build-tip > "$OUT_DIR/tip-config.txt" 2>&1 || true
grep -A40 'Optional' "$OUT_DIR/tip-setup.log" | tail -30 \
  > "$OUT_DIR/tip-backends.txt" || true

# Identity gate: a red suite aborts; it does not emit a paper table
log "identity gate: meson test on tip"
if ! run meson test -C build-tip > "$OUT_DIR/tip-test.log" 2>&1; then
  log "TIP SUITE RED -- aborting without a table"
  tail -30 "$OUT_DIR/tip-test.log"
  exit 1
fi
log "tip suite green"

# ----------------------------------------------------------------- base build
log "configuring base at $BASE_SHA"
BASE_KIND=meson
if [[ -f $BASE_TREE/meson.build ]]; then
  (
    cd "$BASE_TREE"
    run meson setup build-base --buildtype=release \
      -Dwith_tests=false \
      > "$OUT_DIR/base-setup.log" 2>&1
    run meson compile -C build-base >> "$OUT_DIR/base-setup.log" 2>&1
  )
  EIGEN_INC=$(run bash -c 'echo $CONDA_PREFIX/include/eigen3')
  BASE_INC="-I$BASE_TREE/src/include/internal -I$EIGEN_INC"
  BASE_LINK="-L$BASE_TREE/build-base/src -lyodaLib -Wl,-rpath,$BASE_TREE/build-base/src -Wl,--enable-new-dtags -Wl,--allow-shlib-undefined"
  log "compiling baseline drivers"
  run g++ -std=c++20 -O2 -o "$OUT_DIR/base_bench_scaling" \
    tests/bench_scaling.cpp $BASE_INC $BASE_LINK \
    >> "$OUT_DIR/driver.log" 2>&1
  run g++ -std=c++20 -O2 -o "$OUT_DIR/base_bench_cages" \
    tests/bench_cages_base.cpp $BASE_INC $BASE_LINK \
    >> "$OUT_DIR/driver.log" 2>&1
else
  BASE_KIND=release
  log "baseline $BASE_SHA is the published d-SEAMS 1 tree"
  SEAMS_ROOT="$SEAMS_ROOT" SEAMS_BASELINE="$BASE_TREE" \
    SEAMS_BASELINE_COMMIT="$BASE_SHA" SEAMS_REPS=5 \
    SEAMS_TRAJ="$SEAMS_ROOT/input/traj/mW_cubic.lammpstrj" \
    SEAMS_OUT="$OUT_DIR/base-cages.json" \
    bash "$SCRIPT_DIR/baseline_dseams1.sh" >> "$OUT_DIR/driver.log" 2>&1
fi

# ------------------------------------------------------------------ run gates
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
LOAD=$(cut -d' ' -f1 /proc/loadavg)
echo "loadavg_before_timing: $LOAD" >> "$OUT_DIR/conditions.txt"
if python3 -c "import sys; sys.exit(0 if float('$LOAD') < 2.0 else 1)"; then
  log "load $LOAD ok"
else
  log "LOAD $LOAD >= 2.0 -- refusing to emit rows"
  exit 1
fi

# ---------------------------------------------------------------- tip benches
cd "$SEAMS_ROOT/input"
TIPB=$SEAMS_ROOT/build-tip/tests
log "tip bench_scaling"
"$TIPB/bench_scaling" 1000 2000 4000 8000 16000 32000 \
  > "$OUT_DIR/tip-scaling.txt" 2>&1
log "tip bench_cages"
"$TIPB/bench_cages" traj/mW_cubic.lammpstrj 1 5 \
  > "$OUT_DIR/tip-cages.txt" 2>&1
log "tip bench_overhead"
"$TIPB/bench_overhead" 4096 16000 > "$OUT_DIR/tip-overhead.txt" 2>&1
log "tip bench_strong sweep"
for t in 1 2 4; do
  OMP_NUM_THREADS=$t "$TIPB/bench_strong" 65536 \
    > "$OUT_DIR/tip-strong-t$t.txt" 2>&1
done

# --------------------------------------------------------------- base benches
if [[ $BASE_KIND == meson ]]; then
  log "base bench_scaling"
  "$OUT_DIR/base_bench_scaling" 1000 2000 4000 8000 16000 32000 \
    > "$OUT_DIR/base-scaling.txt" 2>&1
  log "base bench_cages"
  "$OUT_DIR/base_bench_cages" traj/mW_cubic.lammpstrj 1 5 \
    > "$OUT_DIR/base-cages.txt" 2>&1
else
  log "published baseline JSON is $OUT_DIR/base-cages.json"
fi

# ------------------------------------------------------------ identity checks
if ! grep -q 'six-rings  8192' "$OUT_DIR/tip-cages.txt"; then
  log "WARNING: tip-cages does not report 8192 six-rings"
fi
if [[ $BASE_KIND == meson ]] && ! grep -q 'six-rings  8192' "$OUT_DIR/base-cages.txt"; then
  log "WARNING: base-cages does not report 8192 six-rings"
fi

echo "loadavg_at_end: $(cut -d' ' -f1 /proc/loadavg)" >> "$OUT_DIR/conditions.txt"
log "assembling bench.json"
python3 "$SCRIPT_DIR/elja_bench_json.py" "$OUT_DIR" > "$OUT_DIR/bench.json"
log "done: $OUT_DIR/bench.json"
