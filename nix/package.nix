{
  lib,
  stdenv,
  meson,
  ninja,
  pkg-config,
  eigen,
  blas,
  lapack,
  catch2_3,
  libhwy,
  gmp,
  mpfr,
  cxxopts,
  rang,
  llvmPackages,
  git,
  python3,
  cmake,
  util-linux,
  findutils,
  fetchurl,
  fetchzip,
  rustPlatform,
  rustc,
  cargo,
  unzip,
  libglvnd,
  glib,
  brotli,
  libxkbcommon,
  krb5,
  xorg,
  fontconfig,
  freetype,
  vulkanLoader,
  dbus,
  zlib,
  zstd,
  spglib,
  nauty,
  openbabel,
  lammps,
  gromacs,
  openmm,
  plumed,
  openmpi,
  sqlite,
  fftwFloat,
  runCommand,
  symlinkJoin,
  gnutar,
  gzip,
  unixtools,
}:

let
  available = lib.meta.availableOn stdenv.hostPlatform;
  withLammps = available lammps;
  withGromacs = available gromacs;
  withOpenmm = available openmm;
  withPlumed = available plumed;
  lammpsWithPlugin = lammps.override {
    packages = lammps.packages // { PLUGIN = true; };
    extraCmakeFlags = lammps.extraCmakeFlags // {
      BUILD_MPI = "ON";
      MPI_CXX_COMPILER = "${lib.getDev openmpi}/bin/mpicxx";
    };
    extraBuildInputs = lammps.extraBuildInputs ++ [ openmpi ];
  };
  engineInputs = lib.optional withLammps lammpsWithPlugin
    ++ lib.optional withGromacs gromacs
    ++ lib.optional withPlumed plumed;
  # The InChI code in OpenBabel expects a signed char. Plain char has no sign
  # on 64-bit Arm Linux, and some of its searches never end there. The test
  # program of the engine links the C++ library, so the Python binding stays
  # out of this build.
  openbabelCxx =
    if stdenv.hostPlatform.isLinux && stdenv.hostPlatform.isAarch64 then
      openbabel.overrideAttrs (_: {
        cmakeFlags = [ ];
        env.NIX_CFLAGS_COMPILE = "-fsigned-char";
      })
    else
      openbabel;
  # The engine calls the C library only. One test of the Fortran interface
  # fails at random on macOS, so the library is built without it there.
  spglibC =
    if stdenv.hostPlatform.isDarwin then
      spglib.overrideAttrs (_: { cmakeFlags = [ "-DSPGLIB_WITH_Fortran=OFF" ]; })
    else
      spglib;
  # On macOS linkcell looks for omp.h and libomp under one prefix. nixpkgs
  # keeps them in two outputs.
  libompPrefix = symlinkJoin {
    name = "libomp-prefix";
    paths = [
      (lib.getLib llvmPackages.openmp)
      (lib.getDev llvmPackages.openmp)
    ];
  };
  testWheels = import ./test-wheels.nix {
    inherit fetchurl;
    system = stdenv.hostPlatform.system;
  };
  # The source archive of one revision. The store name carries the revision,
  # so a stale hash fails the fetch. Under a fixed name it would resolve to
  # the previous tree as long as the store holds one.
  sourceArchive =
    { name, url, rev, hash }:
    fetchzip {
      name = "${name}-${rev}";
      url = "${lib.removeSuffix ".git" url}/archive/${rev}.tar.gz";
      inherit hash;
    };
  # A subproject as its wrap describes it: address, revision, overlay and
  # patches. Only the content hash is recorded here.
  wrapSource =
    name: hash:
    let
      lines = lib.splitString "\n" (builtins.readFile (../subprojects + "/${name}.wrap"));
      field =
        key:
        builtins.head (
          lib.findFirst (m: m != null) [ "" ] (map (builtins.match "${key} = (.+)") lines)
        );
    in
    {
      src = sourceArchive {
        inherit name hash;
        url = field "url";
        rev = field "revision";
      };
      overlay = field "patch_directory";
      patches = lib.filter (patch: patch != "") (lib.splitString ", " (field "diff_files"));
    };
  wraps = lib.mapAttrs wrapSource {
    linkcell = "sha256-PbE29gKSPFCef9B/1F34lL0GmHBv1gQkyn3ypdwVmGA=";
    minimage = "sha256-vr9AK4GIX1wqSxk3pUKpvJ8O6lO+/uA7guXsxvE1y6g=";
    rgsafemath = "sha256-VqfPZPhmEIroWrFsLAuFgjkP8GcwV7kQt0qQr643rZI=";
    vesin = "sha256-JsU+tDyATW6wmix7Tjwa5RnLRjB6b+sYSkMJIt5M5Yo=";
  };
  bindingSources = {
    PydSEAMSlib = bindingSource "PydSEAMSlib" "23b5f1dced85a56de8fff7331936d3c1252ceb98"
      "sha256-qNX9pI/eBacK3ejJGAA8T6DS1/JQBQ1WyyVHSwws6KA=";
    "Dseams.jl" = bindingSource "Dseams.jl" "24bd4e4d28956fc69a0bf69a86e36145505e7ffe"
      "sha256-ZbwL/Qd00IZ1PJ9PrC9vkwRzjg2PaSXPamd5TfbqgtY=";
    dseams-r = bindingSource "dseams-r" "25dfa13e1b1542d88ac768ecd053ebcfe10c72da"
      "sha256-3KF4IwNGnHCEfGOfCvyMTj2KvdRYk4k4V4ITZ1b7kRk=";
    dseams-rs = bindingSource "dseams-rs" "c462541512940a3101485a0f731cd1b3e6883fcd"
      "sha256-Iedu4qlFRDMX0roxTwBxoaX5cLotkIpkaVThLidee+o=";
    dseams-fortran = bindingSource "dseams-fortran" "aafd4b85440c616338e2831ba3bdcdf64e16b2d2"
      "sha256-RwV+wyDaKDcQYIXeG1YRUNomcU8LrjBFgvYNvvIm8v0=";
    yodaStruct = bindingSource "yodaStruct" "79b6daa1ec74f37451765f537a0d0c37407380fe"
      "sha256-TlC4TAI3LQB95G1+oZRdChp7L+hHWjRWi9mBonnqdg0=";
  };
  # freud needs parsnip. The wheel's distribution name is parsnip_cif.
  py = python3.override {
    packageOverrides = self: super: {
      parsnip = super.parsnip.overridePythonAttrs (_: {
        # The wheel is named parsnip_cif, so the metadata hook looks up
        # the wrong distribution. The import check still runs.
        dontCheckPythonMetadata = true;
      });
      freud = super.freud.overridePythonAttrs (_: {
        dontCheckPythonMetadata = true;
      });
    };
  };
  pydseamslibSrc = fetchgit {
    url = "https://github.com/d-SEAMS/PydSEAMSlib.git";
    rev = "23b5f1dced85a56de8fff7331936d3c1252ceb98";
    hash = "sha256-qNX9pI/eBacK3ejJGAA8T6DS1/JQBQ1WyyVHSwws6KA=";
  };
  solvisWheel = fetchurl {
    url = "https://files.pythonhosted.org/packages/6c/b4/6664afb3c9aa2747fe2c491adc2b9efbe555d0824f86836711f8b3c9752c/solvis_tools-0.1.5-py3-none-any.whl";
    sha256 = "1s80abs8pz9n9zz9yh04clmyfsnmcxva86q59i6zh2f0rji5cwyx";
  };
  # Use the same Towncrier release as the pixi lock so the draft preserves
  # the Markdown spacing in the checked-in changelog.
  towncrierWheel = fetchurl {
    url = "https://files.pythonhosted.org/packages/36/5a/6546c8ea2bee64c9e9552e06fdb31118a4f23a12aa161581b5fefd070152/towncrier-23.11.0-py3-none-any.whl";
    hash = "sha256-LlGcphlCbRiePJjJlVj+i+UMnO0T6h/CCko1OpXS3tc=";
  };
  nucleationTrajectory = fetchurl {
    url = "https://ndownloader.figshare.com/files/20418309";
    hash = "sha256-w8dQULt3Ys8NNBfi+6syZCLyPqBKZLb2nq8zM05NFAM=";
  };
  brineFrameEarly = fetchurl {
    url = "https://huggingface.co/datasets/d-SEAMS/brine-front-230K/resolve/4828e33ecf419c70643b2d466bfa4f283b4138dc/data/frames/T230_m20_r0_t0.xyz";
    hash = "sha256-3FWDL8rmZKpeUoKDs76Idi798dq/TbFSC7HIBkAbYSg=";
  };
  brineFrameLate = fetchurl {
    url = "https://huggingface.co/datasets/d-SEAMS/brine-front-230K/resolve/4828e33ecf419c70643b2d466bfa4f283b4138dc/data/frames/T230_m20_r0_tend.xyz";
    hash = "sha256-3LwF+B8yG0UZXSWc1MIuaTQPnBrlfZPEenTJlcWN0F0=";
  };
  gromacsLegacyHeaders = runCommand "gromacs-${gromacs.version}-source" {
    nativeBuildInputs = [
      gnutar
      gzip
    ];
  } ''
    mkdir -p "$out"
    tar -xzf ${gromacs.src} --strip-components=1 -C "$out"
  '';
  chemfilesArchive = fetchurl {
    url = "https://github.com/chemfiles/chemfiles/archive/refs/tags/0.10.4.tar.gz";
    hash = "sha256-uCMt2q4pU1OCdJgoOKpsLfh9MA9+L4DpLBcVgeBjJbo=";
  };
  minimageSrc = fetchzip {
    url = "https://github.com/lode-org/minimage/archive/refs/tags/v0.3.7.tar.gz";
    hash = "sha256-vr9AK4GIX1wqSxk3pUKpvJ8O6lO+/uA7guXsxvE1y6g=";
  };
  linkcellSrc = fetchzip {
    url = "https://github.com/d-SEAMS/linkcell/archive/refs/tags/v0.8.10.tar.gz";
    hash = "sha256-PbE29gKSPFCef9B/1F34lL0GmHBv1gQkyn3ypdwVmGA=";
  };
  vesinSrc = fetchzip {
    url = "https://github.com/Luthaf/vesin/archive/refs/tags/v0.5.7.tar.gz";
    hash = "sha256-JsU+tDyATW6wmix7Tjwa5RnLRjB6b+sYSkMJIt5M5Yo=";
  };
  rgsafemathSrc = fetchzip {
    url = "https://github.com/OmniPotentRPC/rgsafemath/archive/refs/tags/v0.13.0.tar.gz";
    hash = "sha256-VqfPZPhmEIroWrFsLAuFgjkP8GcwV7kQt0qQr643rZI=";
  };
  rgsafemathCargoVendor = rustPlatform.fetchCargoVendor {
    src = wraps.rgsafemath.src;
    hash = "sha256-0L/luWWcS2Ko+FD10yNNDp5FawkTXJIqjyXZ8Ycy4/k=";
  };
  linkcellCargoVendor = rustPlatform.fetchCargoVendor {
    src = wraps.linkcell.src;
    hash = "sha256-X6MejqYNXNGkyBgoIEcqDi8opq1j5p7blBTDC2dXR2w=";
  };
  minimageCargoVendor = rustPlatform.fetchCargoVendor {
    src = wraps.minimage.src;
    hash = "sha256-W3fRIY0uHafIuWX9xNTVVFHsm7MR+a7v7HNRWS4nZjI=";
  };
  cargoHome = runCommand "seams-cargo-home" { } ''
    mkdir -p "$out/source-registry-0"
    cp -R ${linkcellCargoVendor}/source-registry-0/. "$out/source-registry-0/"
    chmod -R u+w "$out/source-registry-0"
    cp -R --no-clobber ${minimageCargoVendor}/source-registry-0/. "$out/source-registry-0/"
    cp -R --no-clobber ${rgsafemathCargoVendor}/source-registry-0/. "$out/source-registry-0/"
    cat > "$out/config.toml" <<EOF
[source.vendored-source-registry-0]
directory = "$out/source-registry-0"

[source.crates-io]
replace-with = "vendored-source-registry-0"
EOF
  '';
  backwardCppSrc = fetchurl {
    url = "https://github.com/bombela/backward-cpp/archive/refs/tags/v1.6.tar.gz";
    sha256 = "c654d0923d43f1cea23d086729673498e4741fb2457e806cfaeaea7b20c97c10";
  };
in
stdenv.mkDerivation (finalAttrs: {
  pname = "seams";
  version =
    let
      afterProject = builtins.elemAt (lib.splitString "\nproject(" ("\n" + builtins.readFile ../meson.build)) 1;
      projectBlock = builtins.head (lib.splitString ")" afterProject);
      lines = lib.splitString "\n" projectBlock;
      matchLine =
        line:
        builtins.match "[ \t]*version[ \t]*:[ \t]*'([0-9]+\\.[0-9]+\\.[0-9]+)',?[ \t]*" line;
      matches = lib.filter (m: m != null) (map matchLine lines);
    in
    if matches == [ ] then
      throw "Could not extract project version from project() block in ../meson.build"
    else
      builtins.head (builtins.head matches);

  src = lib.cleanSource ../.;

  postPatch = ''
    mkdir -p docs/.cache
    find ${finalAttrs.src} \( -type f -o -type l \) -printf '%P\0' | LC_ALL=C sort -z > docs/.cache/tracked-files.zlist
    mkdir -p cmake/vendor
    cp ${chemfilesArchive} cmake/vendor/chemfiles-0.10.4.tar.gz
    mkdir -p subprojects/backward-cpp-1.6
    tar -xzf ${backwardCppSrc} --strip-components=1 -C subprojects/backward-cpp-1.6
    cp subprojects/packagefiles/backward-cpp/* subprojects/backward-cpp-1.6/
    patchShebangs --build scripts
    mkdir -p docs/.cache/bindings
    ${lib.concatStringsSep "\n" (lib.mapAttrsToList (name: source: ''
      mkdir -p docs/.cache/bindings/${name}
      cp -R ${source.src}/. docs/.cache/bindings/${name}/
      printf '%s\n' '${source.rev}' > docs/.cache/bindings/${name}/.seams-vendored-rev
    '') bindingSources)}
    cp -R ${wraps.minimage.src} subprojects/minimage
    cp -R ${wraps.linkcell.src} subprojects/linkcell
    cp -R ${wraps.rgsafemath.src} subprojects/rgsafemath
    chmod -R u+w subprojects/rgsafemath
    cp -R ${wraps.vesin.src} subprojects/vesin
    chmod -R u+w subprojects/minimage subprojects/linkcell subprojects/vesin
    uvShebangs=docs/.cache/uv-shebangs
    mkdir -p "$uvShebangs"
    while IFS= read -r -d "" uvScript; do
      IFS= read -r uvShebang < "$uvScript" || true
      case "$uvShebang" in
        '#!/usr/bin/env -S '*)
          mkdir -p "$uvShebangs/$(dirname "$uvScript")"
          cp "$uvScript" "$uvShebangs/$uvScript"
          ;;
      esac
    done < <(find subprojects/minimage/scripts subprojects/linkcell/scripts \
      subprojects/rgsafemath/scripts -type f -print0)
    patchShebangs --build subprojects/minimage/scripts subprojects/linkcell/scripts subprojects/rgsafemath/scripts
    # patchShebangs drops the uv interpreter from an env -S shebang.
    cp -R "$uvShebangs/." .
    cp -R subprojects/packagefiles/vesin/. subprojects/vesin/
    patch -d subprojects/vesin -p1 < subprojects/packagefiles/vesin-null-reset.patch
    mkdir -p docs/.cache/figshare-11448702
    cp ${nucleationTrajectory} docs/.cache/figshare-11448702/nucleation.lammpstrj
    mkdir -p docs/.cache/brine-front-230K/4828e33ecf419c70643b2d466bfa4f283b4138dc
    cp ${brineFrameEarly} docs/.cache/brine-front-230K/4828e33ecf419c70643b2d466bfa4f283b4138dc/T230_m20_r0_t0.xyz
    cp ${brineFrameLate} docs/.cache/brine-front-230K/4828e33ecf419c70643b2d466bfa4f283b4138dc/T230_m20_r0_tend.xyz
  '';

  nativeBuildInputs = [
    meson
    ninja
    pkg-config
    git
    cmake
    util-linux
    findutils
    # Meson treats the interpreter it is running as python3. A Python
    # on PATH is the one the test suite actually executes.
    unzip
    (py.withPackages (ps: with ps; [
      numpy
      pillow
      matplotlib
      scipy
      ase
      pytest
      nanobind
      freud
      pyvista
      traits
      towncrier
    ] ++ lib.optional withOpenmm ps.openmm))
    rustc
    cargo
  ] ++ lib.optional (available openmpi) openmpi ++ engineInputs;

  # The test of the source tree looks up the test run that started it. It
  # reads /proc, and asks ps on a system without that directory.
  nativeCheckInputs = lib.optional stdenv.hostPlatform.isDarwin unixtools.ps;

  buildInputs = [
    eigen
    blas
    lapack
    catch2_3
    libhwy
    gmp
    mpfr
    spglibC
    nauty
    openbabelCxx
    fftwFloat
    cxxopts
    rang
    sqlite
  ]
  ++ engineInputs
  ++ lib.optional withOpenmm openmm
  ++ lib.optional stdenv.cc.isClang llvmPackages.openmp;

  # The meson setup hook already sets -Dwrap_mode=nodownload.
  # Engine integrations use the packages available for the host platform.
  # The sandbox cannot use networked fallbacks for missing dependencies.
  mesonFlags = [
    (lib.mesonBool "with_tests" true)
    (lib.mesonBool "with_cli" true)
    (lib.mesonEnable "with_mpi" false)
    (lib.mesonEnable "with_openmp_offload" false)
    (lib.mesonEnable "with_backward" true)
    (lib.mesonEnable "with_spglib" true)
    (lib.mesonEnable "with_nauty" true)
    (lib.mesonEnable "with_csm" true)
    (lib.mesonEnable "with_lammps" withLammps)
    (lib.mesonEnable "with_gromacs" withGromacs)
    (lib.mesonEnable "with_openmm" withOpenmm)
    (lib.mesonEnable "with_plumed" withPlumed)
    (lib.mesonEnable "with_chemfiles" true)
    (lib.mesonEnable "use_vendored_chemfiles" true)
    (lib.mesonEnable "with_readcon" false)
    (lib.mesonEnable "with_ira" false)
    (lib.mesonEnable "with_sphericart" false)
    (lib.mesonEnable "with_gpulite" false)
    (lib.mesonEnable "with_minimage" true)
  ]
  ++ lib.optional withLammps (lib.mesonOption "lammps_src_include" "${lammpsWithPlugin.src}/src")
  ++ lib.optional withGromacs (lib.mesonOption "gromacs_legacy_include" "${gromacsLegacyHeaders}/api/legacy/include");

  preConfigure = ''
    export CARGO_HOME=${cargoHome}
    export CARGO_NET_OFFLINE=true
    ${lib.optionalString stdenv.hostPlatform.isDarwin "export LIBOMP_PREFIX=${libompPrefix}"}
  '';

  # Catch2, bindings, command-line examples and available engine backends.
  doCheck = true;
  preCheck = ''
    export SEAMS_NO_NETWORK=1
    # Open MPI tests run within one sandbox, which has no host network
    # interfaces for UCX discovery.
    export OMPI_MCA_pml=ob1
    ${lib.optionalString (stdenv.hostPlatform.isLinux && !stdenv.hostPlatform.isx86) ''
      # The sandbox has no /sys. On x86 hwloc asks the processor for its
      # layout. Elsewhere it finds no packages and no cores, and Open MPI and
      # GROMACS refuse to start. So it gets a description: one core for every
      # processor that this build may use.
      HWLOC_SYNTHETIC=$(python3 -c '
      import os
      cpus = sorted(os.sched_getaffinity(0))
      indexes = ",".join(map(str, cpus))
      print(f"package:1 core:{len(cpus)} pu:1(indexes={indexes})")')
      export HWLOC_SYNTHETIC HWLOC_THISSYSTEM=1
    ''}
    # Scene tests need the absolute compiler wrappers for this platform.
    export CC=${stdenv.cc}/bin/cc
    export CXX=${stdenv.cc}/bin/c++
    ${lib.optionalString withOpenmm "export OPENMM_DIR=${openmm}"}
    # The documentation tests import pydseams. Its own meson.build compiles it
    # against the engine in this build tree, through meson-uninstalled. The
    # native file names the Python of the tests, because Meson would take the
    # interpreter it runs on.
    front=$PWD/pyfront
    rm -rf "$front"
    mkdir -p "$front/pydseams"
    cp -a ${pydseamslibSrc}/src/pydseams/. "$front/pydseams/"
    chmod -R u+w "$front"
    unzip -q -o ${testWheels.ovito} -d "$front"
    unzip -q -o ${solvisWheel} -d "$front"
    unzip -q -o ${testWheels.pyside} -d "$front"
    unzip -q -o ${testWheels.shiboken} -d "$front"
    unzip -q -o ${towncrierWheel} -d "$front"
    ${lib.optionalString stdenv.hostPlatform.isLinux ''
      export LD_LIBRARY_PATH=${lib.makeLibraryPath [
      libglvnd
      glib
      brotli
      libxkbcommon
      krb5
      stdenv.cc.cc.lib
      xorg.libX11
      fontconfig
      freetype
      vulkanLoader
      dbus
      zlib
      zstd
      ]}:$LD_LIBRARY_PATH
    ''}
    export QT_QPA_PLATFORM=offscreen
    "$CXX" -shared -fPIC -std=c++20 -O2 ${lib.optionalString stdenv.hostPlatform.isDarwin "-Wl,-undefined,dynamic_lookup"} \
      -I${py}/include/python${py.pythonVersion} \
      -I${nanobindRoot}/include \
      -I${robinMap}/include \
      -I../include -Isrc \
      ${pydseamslibSrc}/src/pydseams/_native/_core.cpp \
      ${nanobindRoot}/src/nb_combined.cpp \
      -Lsrc -lseams -Wl,-rpath,"$PWD/src" \
      -o "$front/pydseams/_native/_core.so"
    "$CXX" -shared -fPIC -std=c++20 -O2 ${lib.optionalString stdenv.hostPlatform.isDarwin "-Wl,-undefined,dynamic_lookup"} \
      -I${py}/include/python${py.pythonVersion} \
      -I${nanobindRoot}/include \
      -I${robinMap}/include \
      -I../include -I../bindings/cxx -Isrc \
      ${pydseamslibSrc}/src/pydseams/_native/_lang.cpp \
      ${nanobindRoot}/src/nb_combined.cpp \
      -Lsrc -Lbindings -lseams_lang -lseams -Wl,-rpath,"$PWD/src" -Wl,-rpath,"$PWD/bindings" \
      -o "$front/pydseams/_native/_lang.so"
    "$CXX" -shared -fPIC -std=c++20 -O2 -fopenmp ${lib.optionalString stdenv.hostPlatform.isDarwin "-Wl,-undefined,dynamic_lookup"} \
      -DSEAMS_HAS_OPENMP=1 -DSEAMS_HAS_HWY=1 \
      -I${py}/include/python${py.pythonVersion} \
      -I${nanobindRoot}/include \
      -I${robinMap}/include \
      -I../include -I../src/include/internal -I../third_party/argum \
      -I../subprojects/linkcell/include \
      -I${libhwy}/include \
      -isystem ${eigen}/include/eigen3 \
      -Isrc \
      ${pydseamslibSrc}/src/bindings.cpp \
      ${nanobindRoot}/src/nb_combined.cpp \
      -Lsrc -lyodaLib -lseams -Wl,-rpath,"$PWD/src" \
      -o "$front/pydseams/_yoda.so"
    export PYTHONPATH="$front''${PYTHONPATH:+:}$PYTHONPATH"
  '';

  meta = {
    description = "d-SEAMS C++ engine and seams CLI";
    homepage = "https://dseams.info";
    # The CLI links third_party/argum (BSD-3-Clause). The tests run csm_shape
    # (GPL-2.0), which no library links and no output contains.
    license = with lib.licenses; [ mit bsd3 ];
    mainProgram = "seams";
    platforms = lib.platforms.linux ++ lib.platforms.darwin;
  };

  passthru = {
    inherit (finalAttrs) version;
  };
})
