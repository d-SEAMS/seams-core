# d-SEAMS

**Deferred Structural Elucidation Analysis for Molecular Simulations.**
d-SEAMS reads a molecular-dynamics trajectory and names the ice in it:
CHILL+, topological cages, primitive rings, and Steinhardt q_l, on one
shared neighbour list.

This repository is the C++ engine (`libyodaLib`), the C API `libseams`
(`include/seams.h`), the C ABI `libseams_lang` (`bindings/cxx/seams_lang.h`),
the `seams` command, and the LAMMPS, GROMACS, OpenMM, PLUMED, and in-situ
drivers. Python, Lua, Fennel, R, Julia, Rust, and Fortran are separate
repositories, released in the same minor series.

[![CI](https://github.com/d-SEAMS/seams-core/actions/workflows/ci_test.yml/badge.svg)](https://github.com/d-SEAMS/seams-core/actions/workflows/ci_test.yml)
[![pydseamslib](https://img.shields.io/pypi/v/pydseamslib?label=pydseamslib)](https://pypi.org/project/pydseamslib/)
[![docs](https://img.shields.io/badge/docs-docs.dseams.info-0c5c56)](https://docs.dseams.info)
[![DOI](https://img.shields.io/badge/DOI-10.1021%2Facs.jcim.0c00031-blue)](https://doi.org/10.1021/acs.jcim.0c00031)
[![Uses rgsafemath (SciMap)](https://scimap.rgoswami.me/badges/uses-rgsafemath.svg)](https://scimap.rgoswami.me/#repo=rgsafemath)
[![Uses linkcell (SciMap)](https://scimap.rgoswami.me/badges/uses-linkcell.svg)](https://scimap.rgoswami.me/#repo=linkcell)

Manual: [docs.dseams.info](https://docs.dseams.info).
Project site: [dseams.info](https://dseams.info).
Datasets: [figshare](https://figshare.com/projects/d-SEAMS_Datasets/73545).
Zenodo: [d-seams](https://zenodo.org/communities/d-seams/).
Wiki: [wiki.dseams.info](https://wiki.dseams.info).

The large example trajectories are in the public Hugging Face dataset
`d-SEAMS/seams-core-inputs`. Download and SHA-256-verify them with
`python3 input/fetch.py`.

```bash
seams read water.lammpstrj
seams chill-plus water.lammpstrj --cutoff 3.5
seams cages water.lammpstrj
```

C and C++ are documented here, as are the GROMACS, LAMMPS, OpenMM, PLUMED
and in-situ engine drivers. Each other language binding is its own
repository.

The d-SEAMS PLUMED plugin v0.4.1 has a
[PLUMED-NEST egg](https://www.plumed-nest.org/eggs/26/018/)
(plumID:26.018) and a
[companion repository](https://github.com/d-SEAMS/dseams-plumed). It is
tested with PLUMED v2.10 and master. v0.4.1 counts correctly only in
orthorhombic boxes. A tilted box needs v0.5.6 or later.

| Language | Repository | Package |
|----------|------------|---------|
| Python | [d-SEAMS/PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib) | `pydseamslib` on PyPI (`import pydseams`) |
| Lua, Fennel | [d-SEAMS/yodaStruct](https://github.com/d-SEAMS/yodaStruct) | `dseams` on LuaRocks (`require("dseams")`) |
| R | [d-SEAMS/dseams-r](https://github.com/d-SEAMS/dseams-r) | `dseams` |
| Julia | [d-SEAMS/Dseams.jl](https://github.com/d-SEAMS/Dseams.jl) | `Dseams` |
| Rust | [d-SEAMS/dseams-rs](https://github.com/d-SEAMS/dseams-rs) | crates `dseams-sys`, `dseams` |
| Fortran | [d-SEAMS/dseams-fortran](https://github.com/d-SEAMS/dseams-fortran) | fpm Git dependency `dseams` |

Periodic k-nearest neighbour search is
[linkcell](https://github.com/d-SEAMS/linkcell).

Build with `pixi run setup && pixi run build && pixi run test`, or with
the Nix flake: `nix build` and `nix develop`.

Released versions live in [CHANGELOG.md](CHANGELOG.md) (Keep a Changelog).

# Runtime configuration

Knobs that change between machines and jobs are twelve-factor: they
are not compiled in. Defaults live in the binary. An optional dotenv
file (`SEAMS_CONFIG` or `./seams.env`) fills unset variables. The
process environment wins over the file. CLI flags win over the
environment. `seams --print-config` prints the resolved table.

| Variable | Meaning | Default |
| --- | --- | --- |
| `SEAMS_FRAME` / `SEAMS_LAST` | Frame range (1-based) | `1` / unset |
| `SEAMS_JOBS` | OpenMP frame workers | `1` |
| `SEAMS_TYPE` | Atom type (`0` guesses) | `0` |
| `SEAMS_CUTOFF` | Neighbour cutoff (Å) | `3.5` |
| `SEAMS_CAGE_EDGE` | Face-edge window for a cage signature, in the file's coordinate units. `none` leaves the bound to the face census | `2.65,3.15` |
| `SEAMS_K` | *k* for k-NN / seeded cages | `4` |
| `SEAMS_GRAPH` | `cutoff` / `knn` / `knn-union` / `seeded` | `seeded` |
| `SEAMS_RESIDENT` | Fraction of free GPU memory for a TUM batch | `0.80` |
| `SEAMS_CELL` | Link-cell hint so NPT frames share a grid (Å) | `3.0` |
| `SEAMS_OFFLOAD` | OpenMP target Steinhardt and TUM cages (`0` disables) | on if devices exist |
| `LINKCELL_TPP` | Threads per particle on the device k-NN | occupancy picker |
| `LINKCELL_BLOCK` | CUDA block size | occupancy picker |
| `YODA_FENNEL_PATH` / `YODA_LUA_PATH` | Installed Lua/Fennel search roots | build paths |

`OMP_NUM_THREADS` and `CUDA_VISIBLE_DEVICES` keep their usual meaning.
A commented template is `seams.env.example`. Analysis choice (which
command, which Lua script, which Python call) is not this table.

\note The <a href="https://docs.dseams.info/user/tutorials/index.html">related pages</a>
(<a href="docs/orgmode/user/index.org">docs/orgmode/user/index.org</a>) describe the examples and how to obtain
the data-sets (trajectories) <a
href="https://figshare.com/projects/d-SEAMS_Datasets/73545">from figshare</a>.

\warning The live builds are `pixi` + meson, or the Nix flake. The
CMake-era `yodaStruct` derivation is gone. Manage compiler and library
versions yourself if you do not use `pixi`, `nix`, or the `conda`
environment.

# Citation

- This has been published at the [Journal of Chemical Information and Modeling
  (JCIM)](https://doi.org/10.1021/acs.jcim.0c00031)

- You may also read [the preprint on arXiv](https://arxiv.org/abs/1909.09830)

If you use this software please cite the following:

    Goswami, R., Goswami, A., & Singh, J. K. (2020). d-SEAMS: Deferred Structural Elucidation Analysis for Molecular Simulations. Journal of Chemical Information and Modeling. https://doi.org/10.1021/acs.jcim.0c00031

The corresponding `bibtex` entry is:

    @Article{Goswami2020,
    author={Goswami, Rohit and Goswami, Amrita and Singh, Jayant K.},
    title={d-SEAMS: Deferred Structural Elucidation Analysis for Molecular Simulations},
    journal={Journal of Chemical Information and Modeling},
    year={2020},
    month={Mar},
    day={20},
    publisher={American Chemical Society},
    issn={1549-9596},
    doi={10.1021/acs.jcim.0c00031},
    url={https://doi.org/10.1021/acs.jcim.0c00031}
    }

# Compilation

The live builds are `pixi` + meson, or the Nix flake. This repository
builds `libyodaLib`, `libseams`, `libseams_lang`, and the `seams` CLI.
The language packages
(`pydseamslib`, the crates, the fpm package, the R and
Julia packages) are built and released by their own repositories, listed
above. `docs/orgmode/getting-started/install.org` has every install line.

```bash
pixi run setup && pixi run build && pixi run test
./bbdir/seams read input/traj/exampleTraj.lammpstrj
```

`environment.yml` is a micromamba fallback (meson, Eigen, BLAS,
Catch2). It does not install Lua or yaml-cpp.

### Nix

The flake builds `libyodaLib` and the `seams` CLI with meson. It links
linkcell, minimage, vesin and chemfiles from pinned source archives and
leaves readcon-core out. `docs/orgmode/reference/nix.org` lists what is on
and what is off.

```bash
nix build                  # ./result/bin/seams
nix run . -- read input/traj/exampleTraj.lammpstrj
nix develop                # compiler, Eigen, BLAS, Catch2, gdb
nix flake update           # refresh the nixpkgs pins
nix fmt
```

`nix build` runs the whole test suite. The Lua library is
[yodaStruct](https://github.com/d-SEAMS/yodaStruct); Python is
[PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib). Those
repositories have matching flakes.

### Usage

```bash
seams read input/traj/exampleTraj.lammpstrj
seams chill-plus input/traj/exampleTraj.lammpstrj --cutoff 3.5
seams cages input/traj/exampleTraj.lammpstrj
seams cages input/traj/exampleTraj.lammpstrj --signature sodalite --graph cutoff
seams cages input/traj/genice_sI.lammpstrj --graph cutoff --signature 512 --guest-types 2
seams fingerprint input/traj/genice_sI.lammpstrj --graph knn --hops 3 --emit-library sI > si.keys
seams fingerprint input/traj/genice_sII.lammpstrj --graph knn --hops 3 --library si.keys
seams ions brine.lammpstrj --ion-types 3,4 --complete
```

`fingerprint` keys every molecule's rooted bonded neighbourhood (nauty
certificate when linked, Weisfeiler-Leman hash otherwise), builds key
libraries from reference lattices and names molecules by them, with multiple
libraries at different hop counts falling back to the deepest that knows
a molecule; `ions` classes ions by their first water shell against the
seeded cage assignment; `cages --signature` enumerates polyhedra by
ring-size census and, with `--guest-types`, places guests in them.

Lua scripts live in the [yodaStruct](https://github.com/d-SEAMS/yodaStruct)
checkout (`require("dseams")`). Paths in those examples are relative to
the directory you invoke them from.

### Language Server Support

```bash
nix develop
meson setup bbdir -Dwith_tests=true
ln -s bbdir/compile_commands.json .
```

**Do Not** commit `compile_commands.json`.

## Development

```bash
nix develop
meson setup bbdir -Dbuildtype=debugoptimized -Dwith_tests=true
meson compile -C bbdir
meson test -C bbdir --no-suite docs --no-suite python
```

Tests in these two suites import `pydseams` or OVITO, and the developer shell
has neither. `nix build` and `pixi run test` run the whole suite. The build type
is the one that `pixi run setup` configures: without optimization, some tests
can reach their time limits.

# Running

```bash
nix build
./result/bin/seams --help
./result/bin/seams --frame 1 --last 100 --jobs 8 --type 1 --graph seeded cages dump.lammpstrj
./result/bin/seams --graph cutoff cages dump.lammpstrj
./result/bin/seams --graph knn cages dump.lammpstrj
./result/bin/seams --graph cutoff cages dump.lammpstrj --signature 4:6,6:8
```

To run the sample inputs, stay in the repository root so `input/` is a
child directory.

An OpenMM trajectory can call the same classifiers in process. The
reporter, the TIP4P/Ice field, and the 4096-molecule driver are
described in `docs/openmm.md`.

## Reproducing the paper

The benchmark campaign, the public-trajectory walks and the tool comparison
behind the d-SEAMS 2.0 paper live in
[dseams2_repro](https://github.com/d-SEAMS/dseams2_repro), which builds
this engine at a locked revision alongside its baseline and both front
ends.

## Tests

```bash
nix build          # builds the engine and runs the whole suite
pixi run test      # runs it in the pixi environment
```

# Developer Documentation

The flake pins two nixpkgs revisions. To move them:

```bash
nix flake update
```

Then `nix build` from the project root. Outputs land in `./result`.

## Leaks and performance

`scripts/sanitize_suite.sh` compiles the engine in `build-san` with
[AddressSanitizer](https://github.com/google/sanitizers/wiki/AddressSanitizer),
[LeakSanitizer](https://github.com/google/sanitizers/wiki/AddressSanitizerLeakSanitizer)
and UndefinedBehaviorSanitizer, and runs the test suite:

```bash
pixi run install-pydseamslib
pixi run scripts/sanitize_suite.sh
```

# Overview

As of Mon Jan 20 15:57:18 2020, the lines of code calculated by
[cloc](http://cloc.sourceforge.net/) are as follows:

![Cloc Lines](images/cloc-2020-01-20_15-56.png)

# Contributing

Please ensure that all contributions are formatted according to the
[clang-format](./.clang-format) configuration file.

Specifically, consider using the following:

- [Sublime Plugin](https://github.com/rosshemsley/SublimeClangFormat) for users
  of Sublime Text

- [format-all](https://github.com/lassik/emacs-format-all-the-code) for Emacs
- [vim-clang-format](https://github.com/rhysd/vim-clang-format) for Vim
- Visual Studio: http://llvm.org/builds/, or use the [integrated support in Visual Studio 2017](https://blogs.msdn.microsoft.com/vcblog/2018/03/13/clangformat-support-in-visual-studio-2017-15-7-preview-1/)
- Xcode: https://github.com/travisjeffery/ClangFormat-Xcode

Where some of the above suggestions are derived from [this depreciated githook](https://github.com/andrewseidl/githook-clang-format).

Also, do note that we have a `CONTRIBUTING` file you **need to read** to
contribute, for certain reasons, like, common sense.

## Commit Hook
Note that we expect compliance with the `clang-format` as mentioned above, and this may be enforced by using the provided scripts for a pre-commit hook:
```bash
./scripts/git-pre-commit-format install
```

That hook ensures new commits follow the `clang-format` configuration.

## Development Builds

```bash
nix develop
meson setup bbdir -Dwith_tests=true
meson compile -C bbdir
./bbdir/seams read input/traj/exampleTraj.lammpstrj
gdb --args ./bbdir/seams read input/traj/exampleTraj.lammpstrj
```

To load debugging symbols from the shared library inside `gdb`:

```bash
add-symbol-file bbdir/src/libyodaLib.so
```

Set breakpoints in the C++ code; for instance:

```bash
b seams_input.cpp:408
```

# Acknowledgements

The following tools are used in this project:

- [Meson](https://mesonbuild.com/) for compilation
- [Clang](https://clang.llvm.org/) because it is more descriptive with better tools
- [Doxygen](https://www.doxygen.org) for the developer API
- [clang-format](https://clang.llvm.org/docs/ClangFormat.html) for code formatting
  - [clang-format-hooks](https://github.com/barisione/clang-format-hooks) for `git` hooks to enforce formatting
- environment variables and `seams.env` for runtime knobs

## Third Party Libraries

[SciMap shows how the engine and its dependencies fit together](https://scimap.rgoswami.me/#stack=seams-core,linkcell,minimage,readcon-core,readcon-db,rgdesc,rgsafemath).
For example, linkcell builds the neighbour list and rgsafemath resolves
distances too close to a cutoff for a rounded comparison. The engine
decides which bonds count towards each ice label.

Every build uses:

- [Eigen](https://gitlab.com/libeigen/eigen) for matrices and eigensolvers
- [LinkCell](https://linkcell.dseams.info) for neighbour lists
- [rgsafemath](https://github.com/OmniPotentRPC/rgsafemath) for periodic geometry, exact and compensated arithmetic, rotations and assignment
- [Argum](https://github.com/gershnik/argum) for the `seams` CLI (same parser as eonclient; colors, `NO_COLOR`)

`meson_options.txt` switches these on and off:

- [Chemfiles](https://github.com/chemfiles/chemfiles) for PDB, GRO, DCD, XTC and other trajectories
- [readcon-core](https://github.com/lode-org/readcon-core) and [readcon-db](https://github.com/lode-org/readcon-db) for CON files
- [minimage](https://github.com/lode-org/minimage) for minimum images in a triclinic cell
- [rgdesc](https://github.com/OmniPotentRPC/rgdesc) for SOAP spectra and their coordinate derivatives
- [gpulite](https://github.com/rubber-duck-debug/gpu-lite) for CUDA at run time
- [spglib](https://github.com/spglib/spglib), [nauty](https://pallini.di.uniroma1.it/), [IRA](https://github.com/mammasmias/IterativeRotationsAssignments) and [sphericart](https://github.com/lab-cosmo/sphericart) for symmetry and harmonics
- [backward-cpp](https://github.com/bombela/backward-cpp) for better stacktraces without `gdb`

The tests also use [Catch2](https://github.com/catchorg/Catch2), [cxxopts](https://github.com/jarro2783/cxxopts), [rang](https://github.com/agauniyal/rang) and [vesin](https://github.com/Luthaf/vesin).

# docs/videos

Picture tracks for the bindings and the tutorials are in `docs/videos`.
The channel page is [d-SEAMS on Odysee](https://odysee.com/@d-SEAMS:0b23224c14d44b2a90deee60b7cc8c54e2331e9d).
The [videos page](https://docs.dseams.info/videos/index.html) embeds the
published recordings.

# Language bindings

`libseams_lang` is built with the engine. The Python, R and Julia
`Dseams` bindings link it; the Lua, Rust, Fortran and Julia `Seams`
bindings link `libseams`. The bindings themselves live in the
repositories in the table at the top. The how-to is
`docs/orgmode/user/howto/bindings.org`.
