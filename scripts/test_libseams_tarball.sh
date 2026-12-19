#!/bin/bash
# Copyright (c) d-SEAMS developers
# Install the Linux archive the way a user would, on a machine that
# does not have the build tree. CHECK selects one of three runs:
#   c        compile docs/examples/quickstart.c with pkg-config,
#            then again with the archive rpath and no library path
#   rust     cargo add dseams, without the bundled feature
#   fortran  dseams-fortran `fpm test`
set -euo pipefail

if [[ -z ${VERSION:-} || -z ${CHECK:-} || -z ${CONSUMERS:-} ]]; then
  printf '%s\n' "VERSION, CHECK and CONSUMERS are required" >&2
  exit 1
fi
if [[ ! -f $CONSUMERS ]]; then
  printf '%s\n' "CONSUMERS file is missing" >&2
  exit 1
fi
dseams_version=$(awk -F= '$1 == "dseams" { print $2 }' "$CONSUMERS")
dseams_fortran=$(awk -F= '$1 == "dseams_fortran" { print $2 }' "$CONSUMERS")
if [[ -z $dseams_version || -z $dseams_fortran ]]; then
  printf '%s\n' "CONSUMERS file has no dseams or dseams_fortran version" >&2
  exit 1
fi
printf '%s\n' "tarball ${VERSION} is tested against dseams ${dseams_version} and dseams-fortran ${dseams_fortran}"

case $CHECK in
  c|rust)
    if command -v apt-get; then
      export DEBIAN_FRONTEND=noninteractive
      apt-get update
      apt-get install -y --no-install-recommends build-essential pkg-config ca-certificates
    elif command -v dnf; then
      dnf install -y gcc pkgconf-pkg-config binutils ca-certificates
    else
      printf '%s\n' "no supported package manager" >&2
      exit 1
    fi
    ;;
  fortran)
    export DEBIAN_FRONTEND=noninteractive
    apt-get update
    apt-get install -y --no-install-recommends gfortran pkg-config ca-certificates curl git
    ;;
  cpp-core)
    export DEBIAN_FRONTEND=noninteractive
    apt-get update
    apt-get install -y --no-install-recommends build-essential libeigen3-dev pkg-config ca-certificates
    ;;
  *)
    printf '%s\n' "unknown CHECK=$CHECK" >&2
    exit 1
    ;;
esac

compiler=$(command -v cc || command -v gcc)
printf '%s\n' "compiler: $compiler"
libc_ver=$(ldd --version)
printf '%s\n' "libc: ${libc_ver%%$'\n'*}"

test -f dist/SHA256SUMS
(cd dist && sha256sum -c SHA256SUMS)

archive=dist/libseams-${VERSION}-linux-x86_64.tar.gz
test -f "$archive"
stage=$(mktemp -d)
tar -C "$stage" -xzf "$archive"
prefix=$stage/libseams-${VERSION}
test -d "$prefix"
test -f "$prefix/LICENSE"
test -f "$prefix/licenses/eigen/COPYING.MPL2"
test -f "$prefix/licenses/eigen/COPYING.BSD"
test -f "$prefix/licenses/argum/LICENSE"
test -f "$prefix/licenses/backward-cpp/LICENSE"
test -f "$prefix/licenses/gcc-runtime/COPYING3"
test -f "$prefix/licenses/gcc-runtime/COPYING.RUNTIME"
test -f "$prefix/licenses/readcon-core/LICENSE"
test -f "$prefix/licenses/readcon-db/LICENSE"
test -f "$prefix/lib/libreadcon_core.so"
test -f "$prefix/lib/libreadcon_db.so"
test -f "$prefix/lib/libyodaLib.so"
test -f "$prefix/lib/libseams.so"
test -f "$prefix/lib/libseams_lang.so"
test -f "$prefix/include/seams.h"
test -f "$prefix/include/seams_version.h"
test -f "$prefix/include/seams.hpp"
test -f "$prefix/include/seams/seams_lang.h"
test -f "$prefix/lib/cmake/seams/seams-config.cmake"
test -f "$prefix/lib/cmake/seams/seams-config-version.cmake"

for name in seams.pc seams-core.pc seams-lang.pc readcon-core.pc readcon-db.pc; do
  pc=$prefix/lib/pkgconfig/$name
  test -f "$pc"
  line=$(grep '^prefix=' "$pc")
  if [[ $line != 'prefix=${pcfiledir}/../..' ]]; then
    printf '%s\n' "$name prefix is $line" >&2
    exit 1
  fi
done

moved=$(mktemp -d)
mv "$prefix" "$moved/"
prefix=$moved/libseams-${VERSION}

got=$(env -u LD_LIBRARY_PATH "$prefix/bin/seams" --version)
printf '%s\n' "$got"
if [[ $got != "seams $VERSION" ]]; then
  printf '%s\n' "version line is '$got'" >&2
  exit 1
fi

unset SEAMS_LIBDIR
unset SEAMS_LIB_DIR
unset SEAMS_SOURCE_DIR
unset CARGO_FEATURE_BUNDLED
export PKG_CONFIG_PATH=$prefix/lib/pkgconfig
export LD_LIBRARY_PATH=$prefix/lib
pkg-config --exists --print-errors seams
if [[ $(pkg-config --modversion seams) != "$VERSION" ]]; then
  printf '%s\n' "pkg-config modversion is not $VERSION" >&2
  exit 1
fi
flags=$(pkg-config --cflags --libs seams)
printf '%s\n' "$flags"
resolved=$(realpath -- "$(pkg-config --variable=libdir seams)")
if [[ $resolved != "$(realpath -- "$prefix/lib")" ]]; then
  printf '%s\n' "pkg-config libdir resolved to $resolved" >&2
  exit 1
fi

case $CHECK in
  cpp-core)
    test "$(pkg-config --modversion seams-core)" = "$VERSION"
    cdir=$(mktemp -d)
    cat > "$cdir/consumer.cpp" <<'EOF'
#include <absOrientation.hpp>
#include <bond.hpp>
#include <neighbours.hpp>
#include <cassert>

int main() {
  const Eigen::MatrixXd points = Eigen::MatrixXd::Identity(3, 3);
  const Eigen::MatrixXd moment = absor::calcMatrixS(points, points, 3, 3);
  assert(moment.isIdentity());
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.box = {20.0, 20.0, 20.0};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.nop = 3;
  cloud.pts.resize(3);
  const double x[] = {5.0, 7.8, 6.0};
  const int types[] = {8, 8, 1};
  const int mols[] = {1, 2, 1};
  for (int i = 0; i < cloud.nop; ++i) {
    auto &p = cloud.pts[i];
    p.x = x[i];
    p.y = p.z = 5.0;
    p.type = types[i];
    p.molID = mols[i];
    p.atomID = i + 1;
    cloud.idIndexMap.emplace(p.atomID, i);
  }
  const auto edges = bond::directedHydrogenBonds(cloud, 3.5, 2.42, 30.0, {8}, {8}, 1);
  assert(edges.size() == 1);
  assert(edges[0].donor == 0 && edges[0].hydrogen == 2 && edges[0].acceptor == 1);
}
EOF
    c++ -std=c++20 "$cdir/consumer.cpp" -o "$cdir/consumer" $(pkg-config --cflags --libs seams-core)
    "$cdir/consumer"
    printf '%s\n' 'C++ core development consumer ok'
    ;;
  c)
    if [[ -z ${QUICKSTART:-} || ! -f $QUICKSTART ]]; then
      printf '%s\n' "QUICKSTART must name quickstart.c" >&2
      exit 1
    fi
    cdir=$(mktemp -d)
    # sqrt comes from libm. The seams include and link flags come from pkg-config.
    "$compiler" "$QUICKSTART" -o "$cdir/quickstart" $(pkg-config --cflags --libs seams) -lm
    "$cdir/quickstart"
    printf '%s\n' "c quickstart ok"
    libdir=$(pkg-config --variable=libdir seams)
    "$compiler" "$QUICKSTART" -o "$cdir/quickstart-rpath" \
      $(pkg-config --cflags --libs seams) -lm -Wl,-rpath,"$libdir"
    dyn=$(readelf -d "$cdir/quickstart-rpath")
    printf '%s\n' "$dyn"
    case $dyn in
      *"$libdir"*) ;;
      *)
        printf '%s\n' "quickstart rpath does not name $libdir" >&2
        exit 1
        ;;
    esac
    env -u LD_LIBRARY_PATH "$cdir/quickstart-rpath"
    printf '%s\n' "c quickstart rpath ok"
    ;;
  rust)
    rdir=$(mktemp -d)
    (
      cd "$rdir"
      cargo new readme_example
      cd readme_example
      cargo add "dseams@${dseams_version}"
      if grep -q bundled Cargo.toml; then
        printf '%s\n' "dseams was added with the bundled feature" >&2
        exit 1
      fi
    )
    cat > "$rdir/readme_example/src/main.rs" <<'EOF'
fn main() -> Result<(), seams::Error> {
    let a = 2.75 * 4.0 / 3.0_f64.sqrt();
    let sites = [
        (0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5),
        (0.25, 0.25, 0.25), (0.75, 0.75, 0.25), (0.75, 0.25, 0.75), (0.25, 0.75, 0.75),
    ];
    let mut xyz = Vec::new();
    for (x, y, z) in sites {
        xyz.extend([x * a, y * a, z * a]);
    }
    let mut sys = seams::System::new()?;
    sys.set_ortho(&xyz, a, a, a)?;
    let ice = sys.chill_plus(&seams::ChillOptions::default())?;
    assert_eq!(ice.labels.len(), 8);
    Ok(())
}
EOF
    (
      cd "$rdir/readme_example"
      cargo build
    )
    example=$rdir/readme_example/target/debug/readme_example
    ldd_out=$(ldd "$example")
    printf '%s\n' "$ldd_out"
    case $ldd_out in
      *"$prefix/lib/libseams.so"*) ;;
      *)
        printf '%s\n' "the example is not linked to the archive libseams" >&2
        exit 1
        ;;
    esac
    "$example"
    printf '%s\n' "dseams readme example ok"
    ;;
  fortran)
    # fpm 0.13.0 single-file source.
    fpm_version=0.13.0
    fpm_sha256=001cff6cf1145f215baa0888ba27acc06cea30a89b79d1a8be97db3fffbc8cd2
    curl -fsSL -o "$stage/fpm.F90" \
      "https://github.com/fortran-lang/fpm/releases/download/v${fpm_version}/fpm-${fpm_version}.F90"
    echo "${fpm_sha256}  $stage/fpm.F90" | sha256sum -c -
    gfortran -o "$stage/fpm" "$stage/fpm.F90"
    git clone --depth 1 --branch "$dseams_fortran" \
      https://github.com/d-SEAMS/dseams-fortran.git \
      "$stage/dseams-fortran"
    export FPM_LDFLAGS="$(pkg-config --libs-only-L seams) -Wl,-rpath,$(pkg-config --variable=libdir seams)"
    export OMP_NUM_THREADS=1
    (
      cd "$stage/dseams-fortran"
      "$stage/fpm" test
    )
    printf '%s\n' "dseams-fortran fpm test ok"
    ;;
esac
