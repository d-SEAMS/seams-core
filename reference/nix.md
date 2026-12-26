<!-- https://docs.dseams.info/reference/nix.md -->

# Nix flake {#nix-flake}

The flake builds `libyodaLib` and the `seams` CLI with Meson. It does
not install the Python or the Lua binding, and it exports no overlay.

```bash
nix build                  # ./result/bin/seams
nix run . -- read input/traj/exampleTraj.lammpstrj
nix develop                # inputsFrom seams, plus gdb, ccache, clang-tools
nix flake update           # refresh the nixpkgs pins
nix fmt
```

`nix build` sets `doCheck`, so the build runs the Meson suite.
That suite includes the CLI tests `seams_read`, `seams_help`,
`seams_version`, `seams_features`, and `seams_print_config`. It also
runs the Python examples of this manual, for which the build compiles
the released binding against the engine in its build tree.

Every change to the engine passes `nix flake check` on `x86_64-linux`,
`aarch64-linux`, and `aarch64-darwin` before it is released.
`x86_64-darwin` is not part of that check: the binary cache of nixpkgs
has no VTK for it, so a build on an Intel Mac compiles VTK first.

## Flake outputs {#flake-outputs}

From `flake.nix`. Supported systems: `x86_64-linux`,
`aarch64-linux`, `x86_64-darwin`, `aarch64-darwin`.

| output | value |
| --- | --- |
| packages.<system>.seams | nix/package.nix derivation |
| packages.<system>.default | same as seams |
| apps.<system>.default | ${packages.default}/bin/seams |
| checks.<system>.seams | the seams package |
| checks.<system>.default | same as seams |
| devShells.<system>.default | inputsFrom the package; extra packages gdb, ccache, clang-tools |
| formatter.<system> | nixfmt |

The flake has two inputs. `nixpkgs`
(`github:NixOS/nixpkgs/nixos-unstable`) serves every system except
`x86_64-darwin`. `nixpkgsIntelDarwin`
(`github:NixOS/nixpkgs/nixpkgs-26.05-darwin`) serves `x86_64-darwin`
and gives `x86_64-linux` its Rust 1.95 compiler.

## What the package enables {#what-the-package-enables}

From `nix/package.nix` (`pname = "seams"`, version set to the project version):

| on | Eigen, BLAS, LAPACK, Catch2 3, Highway, spglib, and nauty |
| --- | --- |
| engines | GROMACS and PLUMED from nixpkgs; on Linux also LAMMPS and OpenMM, which nixpkgs does not build for macOS |
| neighbour geometry | vesin, linkcell, and minimage from fixed source archives |
| exact sums and products | rgsafemath from a fixed source archive |
| trajectory reader | Chemfiles from a fixed source archive |
| tests only | the OpenBabel CSM program csm_shape |
| OpenMP | dependency('openmp') probe; Clang also gets llvmPackages.openmp |
| Meson flags | tests, CLI, packaged analysis and engine backends enabled; unavailable backends disabled |
| wrap mode | nodownload (Meson setup hook) |

The flake changes how nixpkgs builds two of these packages. On
`aarch64-linux` it compiles OpenBabel with `-fsigned-char`, because the
InChI code in OpenBabel expects a signed `char`, and leaves out its Python
binding. On macOS it builds spglib without the Fortran interface, which the
engine does not call.

The package uses the clean flake source. The repository names each
revision once, and Nix fetches that revision:

- `subprojects/linkcell.wrap`, `minimage.wrap`, `rgsafemath.wrap`, and
  `vesin.wrap` name the address, the revision, the overlay, and the
  patches of a subproject. `nix/package.nix` adds the content hash.
- `docs/binding_pins.json` names the address, the released revision, and
  the content hash of every binding.

When a revision moves and its hash does not, `nix build` stops and
prints the new hash. The package also stages checksum-pinned trajectory
data for the sandboxed checks.

The backward-cpp wrap uses a pinned source archive with its Meson overlay.

## What stays off {#what-stays-off}

| with_mpi | false |
| --- | --- |
| with_openmp_offload | false |
| with_gpulite | false |
| readcon-core, readcon-db | no package on this nixpkgs pin |
| IRA, sphericart | no package on this nixpkgs pin |

`seams --features` on a flake build therefore reports Highway (and
OpenMP when it linked), chemfiles, spglib, nauty, linkcell, and
rgsafemath as enabled. It has no line for vesin and minimage.
readcon-core, readcon-db, IRA/SOFI, sphericart, rgdesc, and MPI stay
disabled because this nixpkgs pin has no package for them or the option
is intentionally off.

## Front-end flakes {#front-end-flakes}

[yodaStruct](https://github.com/d-SEAMS/yodaStruct) and
[PydSEAMSlib](https://github.com/d-SEAMS/PydSEAMSlib) each take this
repository as a source input (`flake = false`) and pass that tree
into their package. The yodaStruct flake builds it as a Meson
subproject.
