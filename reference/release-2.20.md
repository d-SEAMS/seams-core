<!-- https://docs.dseams.info/reference/release-2.20.md -->

# 2.20.4 release notes {#release-notes}

These notes describe the user-visible changes in this release.

## 2.20.4 {#id1}

### Fixed {#fixed}

- The reference pages of the Python, Julia, R, Rust, Fortran and Lua bindings
  describe the current releases. They had stayed at 2.16.3. The pages, the source
  archive and the Nix flake read the binding revisions from one list,
  `docs/binding_pins.json`, and a daily check compares it with the releases.
- A dry run of `scripts/h2h_campaign.py` accepts every CPU of the machine for
  `--core`, also where the process may run on a few of them only. Recording
  timed samples still needs a CPU of that set.
- `-Dwith_csm=enabled` compiles the shape program with the compiler of the
  environment when OpenBabel comes from there, and its sources compile on macOS.
- `gmx-seams` compiles with Clang against GROMACS 2023 and later. The headers that
  `gromacs_legacy_include` names are a system include, so the conversion errors of
  a Clang build apply to the code of this project only.
- `nix build` passes the test suite on 64-bit x86 and Arm Linux and on macOS with
  Apple silicon. The flake takes the revision, the overlay and the patches of each
  subproject from its wrap, and compiles `pydseams` with the `meson.build` of the
  released Python binding. On 64-bit Arm Linux it compiles OpenBabel with a signed
  `char`, and on macOS it builds spglib without the Fortran interface.

## 2.20.3 {#id2}

### Changed {#changed}

- The conda recipe stays on Eigen 3.4, the version the engine is tested with,
  and does not ask for Highway at run time, because the engine only compiles
  its headers.
- The manual uses Snapper’s WebAssembly sentence splitter when readers choose one sentence per line.
- The Yggdrasil recipe needs no patches, names every optional backend and
  installs the licenses of Chemfiles and of the libraries inside it. The install
  page names GCC 11.3 as the oldest compiler, and CI builds the recipe’s
  configuration with GCC 11.

### Fixed {#id3}

- The release archive builds where `CARGO_BUILD_TARGET` is set, as in a cross
  build and under the conda-forge compilers. The wraps of minimage,
  readcon-core, readcon-db and rgsafemath look for the Rust library in the
  directory of that target, and take the linker flags from the library’s suffix.
- The macOS build reports a function that is newer than its deployment target.
  It had switched that check off for one call, the `std::to_chars` for `double`,
  which the system library has only from macOS 13.3. The engine writes those
  numbers through a stream in the C locale, with the same digits. The sources
  compile with the macOS 12.3 SDK for macOS 11.0; the 11.3 SDK lacks parts of
  the C++20 library they use. The Meson dependency and the pkg-config files no
  longer hand that setting to other builds, so a program built against the
  engine gets the same check.
- LinkCell places its worker threads on musl as well. musl has no
  `pthread_attr_setaffinity_np`, so each thread takes its place once it exists.
- The build of the bundled Chemfiles honours `CMAKE_BUILD_PARALLEL_LEVEL`, and
  it installs into the build directory when a CMake toolchain file sets a
  prefix of its own.
- The README, the manual and `context7.json` name only packages that can be
  installed. The conda-forge badge is gone until `libseams` is on that channel,
  Lua and Fennel install with `luarocks install dseams`, and the Python hints
  name `pydseamslib` without a patch version. The live registry check reads
  badges, links and `context7.json` as well. No result and no interface of the
  engine changes.
- `libyodaLib` on Linux keeps the symbols of the Rust archives it links to
  itself and drops the parts of Rust’s standard library that nothing uses. One
  of them names a function that musl 1.1 lacks. The functions of LinkCell and
  rgsafemath stay exported.

## 2.20.2 {#id4}

### Changed {#id5}

- pydseamslib 2.20.2 builds this release and reads the tilted cells of
  readcon-chemfiles 0.27.3 correctly. The troubleshooting page names the older
  versions that do not. No result and no interface of the engine changes.

## 2.20.1 {#id6}

### Changed {#id7}

- The pinned linkcell is 0.8.8. It also compiles for targets other than x86-64
  and AArch64, such as RISC-V, POWER and WebAssembly, where every search takes
  the scalar path. No result changes.

### Fixed {#id8}

- `src/smooth_cv.cpp` compiles without a warning on Apple clang 16. The
  loop over the two directions of a bond copied each pair.

## 2.20.0 {#id9}

### Changed {#id10}

- The cutoff graph of `seams_neighbours_build` is exact for very long cells
  and for atoms far outside the box. Two atoms 1 angstrom apart in a cell
  1e160 angstrom long are no longer neighbours at a cutoff of 0.5. Tilted
  cells of that length return a graph instead of `SEAMS_ERR_RANGE`, with
  the exceptions listed in `seams.h`. The mutual graph keeps its limits.
- Two atoms are cutoff neighbours when their nearest images are strictly
  closer than the cutoff. A pair within rounding of the cutoff is settled
  exactly from the stored coordinates, box edges and tilts. In a tilted
  cell the edges are the ones `seams_system_box` returns. The cell lists,
  the slab window, the skin lists and the linkcell search return the same
  pairs for any box origin, atom order and thread count, as long as the
  atoms are less than about 1e154 angstrom apart. In a tilted cell with
  65536 or more rows of images inside the cutoff, or with two atoms more
  than about 2^200 edges apart, the nearest image in double precision
  decides instead. The list of a perfect crystal with a shell exactly at
  the cutoff takes several times longer to build. Shell tests inside single
  descriptors, such as the donor-acceptor distance of a hydrogen bond, are
  unchanged.
- `seams_frame_chill_rings` keeps its skin list when the box changes, as
  long as the strain and the motion of the atoms fit in the skin. It used
  to build the list again after every change of the box.
- Every build requires rgsafemath 0.7.0 or newer. Meson uses an installed
  copy or builds the pinned 0.9.0 source. All `SEAMS_PRODUCT` and
  `SEAMS_SUM` modes are available in every build.
- The C++ classes `nneigh::CutoffSkin` and `nneigh::SkinNeighborList` have
  different private members. Code that uses them must be compiled again.

### Deprecated {#deprecated}

- The Meson option `with_rgsafemath` is deprecated. The library is always
  used, so `enabled` changes nothing and `disabled` stops the setup.

### Removed {#removed}

- `-Dwith_rgsafemath=disabled` is a configure error. The separate sums and
  products that such a build used are removed.

### Fixed {#id11}

- The calls of `seams.h` that build a neighbour list return `SEAMS_ERR_RANGE`
  when it has more than 2^31 - 1 entries. They had returned
  `SEAMS_ERR_INTERNAL`, and `seams_coverage` had returned `SEAMS_ERR_BOX`.
- `nneigh::cellListRowsThreaded` leaves out a pair at exactly the cutoff,
  like every other cutoff list.
- A crash found by `capi_fuzzer`, `capi_array_fuzzer` or
  `capi_reload_fuzzer` fails the test. libFuzzer ends with exit code 77 on
  a finding, which the test runner reported as a skipped test. The three
  tests set the exit code to 1.
- `SEAMS_CV_GYRATION_VOLUME` and its gradient are accurate for thin
  clusters. For a needle of eight atoms whose two small gyration
  eigenvalues are 1e-8 of the large one, the relative error of the volume
  falls from 4e-3 to 4e-9. At 1e-9 the volume was 0, although the
  documented limit for a flat cluster is 1e-10. The volume, the flatness
  test and the gradient now use the principal axes of the gyration tensor
  from Jacobi rotations.
- Spherical harmonics of degrees other than 3, 4, 6 and 8 keep their
  nonzero orders for bonds close to the z axis. Their polar sine was
  rebuilt from a cosine that rounds to one within about 1e-8 rad of the
  axis.
- `seams_frame_chill_rings`, `seams_frame_neighbours`, `seams_frame_wl`,
  `seams_frame_q4_q6` and `seams_frame_q4_q6_chill` use only the atoms picked
  by `seams_frame_select`. They had used every atom of the type, and
  `seams_frame_q4_q6_chill` had refused a frame of more than one type.
- The skin list of `seams_frame_chill_rings` gives the labels and rings of
  a call without a skin. In a tilted cell it keeps a pair whose fractional
  wrap is not its nearest image, and so do the mutual and union
  nearest-neighbour graphs of the bindings. With a type of 0 it bonds the
  same atoms. An atom with a non-finite coordinate has no bonds and no
  longer fails the call.
- `site::ionEnvironment` leaves a water with a non-finite coordinate out
  of every ion shell, and an ion with one has an empty shell. In an
  orthorhombic box narrower than three cutoffs, a water with a NaN
  coordinate used to be in every shell.
- An atom with a non-finite coordinate has no neighbours in
  `nneigh::orthoFullCsr`, `nneigh::blockWindowRows` and
  `nneigh::cellListRowsThreaded`. The first placed it at the origin, the
  second at the end of its window, and the third could write outside its
  arrays. `nneigh::SkinNeighborList` throws for such an atom in every
  frame. A list kept from an older frame had hidden the error.
- The OpenMP target kernel of CHILL+ gives no correlation to a bond whose
  shell cancels, as the host code does. On a square lattice, rounding noise
  had decided the label.
- The OpenMP target kernel of CHILL+ takes the polar sine of a bond from
  its distance to the z axis. Small tilts away from that axis are kept.
- The solid-bond score of a nucleation pathway takes the polar sine of a
  bond from its distance to the z axis. The sine came from a cosine that
  rounds to one within about 1e-8 rad of the axis.
- The linkcell lists refuse a periodic axis with a negative edge, as they do
  one with an edge of zero.
- The quickstart configures without `--wrap-mode=nofallback`, so Meson
  builds the pinned rgsafemath and any other library that is not
  installed. The old command stopped at the first one missing.
- `rdf::partialRdf`, `rdf::runningCN` and `rdf::coordinationNumber` get the
  volume of a distance bin without subtracting two cubes, which lost digits
  for thin bins at long range.
- `science::labelAtoms` and `iface::studyCloud` read past the end of an
  empty list when the neighbour list of a frame could not be built, for
  example with more than 2^31 - 1 pairs within the cutoff. That step now
  takes the frame as one without neighbours.
- `nneigh::reusedShellList` returns the partners of an atom by ascending
  atom ID for a slab as well. They had come in the order of the cloud.
- `nneigh::SkinNeighborList` builds its list again when an atom changes its
  type, and `nneigh::CutoffSkin` when the subset vector holds other
  indices. Both do so after a build that failed. They had returned the
  rows of the old atoms, or no rows. After an exception `bonds()` is empty,
  where it had kept the bonds of an older frame.
- `CutoffSkin` and `SkinNeighborList` charge a change of the cell and the
  motion of the atoms to one skin. Each used to get half the skin to
  itself, so a reused list could miss a pair that had come inside the
  cutoff.
- The nearest-neighbour graphs of `nneigh::SkinNeighborList` match those of
  a new list in every frame. A list kept from an older frame could miss an
  atom that had moved in from outside the skin and become one of the
  nearest. The list is now built again when that is possible. With fewer
  than `k` atoms within the skin of some atom, that is every frame with
  motion.
- `nneigh::CutoffSkin` and `nneigh::SkinNeighborList` match a new list for
  atoms far outside the box, for very small cells and for neighbours at
  equal distances. Those are ranked by their index. A vectorized loop had
  measured the same distance differently depending on its place in the list.
  A negative skin counts as none, and a cutoff that is not positive is
  refused, as a new list refuses it.
- The built-in SOAP calculation takes the polar angle of a bond from its
  distance to the z axis. An arccosine lost the angle of bonds close to
  that axis.
- `nneigh::orthoFullCsr` lists a few atoms of a large cloud at a cutoff
  larger than half the cell diagonal. It had counted the pairs of the whole
  cloud against the limit of 2^31 - 1 entries and returned false.
- `nneigh::blockWindowRows` builds lists of more than 2^31 - 1 entries, such
  as that of a 600 by 600 by 100 angstrom slab with 0.1 atoms per cubic
  angstrom at a cutoff of 12. The sum of the row lengths wrapped around and
  ended in an exception or in writes outside the array.
- `nneigh::blockWindowRows` folds atoms into the box along an axis that
  wraps. Pairs across the periodic face are found for coordinates outside
  the box and for a box whose lower bound is not zero.
- `nneigh::blockWindowRows` compares each pair of atoms once when fewer
  than three cutoffs fit along a periodic axis. It compared a pair up to
  three times for each such axis. The rows are the same.
