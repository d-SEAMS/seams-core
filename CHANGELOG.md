# Changelog

All notable changes to this project are documented in this file.

The format is [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Unreleased notes live in [`changelog.d/`](https://github.com/d-SEAMS/seams-core/tree/develop/changelog.d) and are assembled
by [towncrier](https://towncrier.readthedocs.io/).

<!-- towncrier release notes start -->

## [2.21.1] - 2027-01-02

### Changed

- An installed sphericart gives the harmonics of degree 8 and 12 only. The
  orders of degree 3, 4 and 6 no longer depend on it.
- Neighbour lists from linkcell, bond orders, CHILL and CHILL+ time how long
  the calling thread waits for a thread without a cpu, as beside another busy
  process. When these waits add more than half to the time of the calls, the
  next ones leave the OpenMP team alone for a while: one thread does small
  frames, and larger ones run on linkcell's pool. On eight cpus with other
  jobs on them, CHILL+ over the cutoff list of 4,096 to 13,824 atoms took 21
  to 40 ms and takes 1 to 3 ms.
- The bond correlations of CHILL and CHILL+, the labels from them and
  `getq6` use the thread team from 128 atoms for each thread in FP64, up to
  eight threads, in place of 16,384 atoms. With eight threads, CHILL+ by
  OVITO's rule over rows by atom ID takes 0.35 of the time for 4,096 atoms
  and 0.30 for 13,824.
- The density of a Willard-Chandler surface takes 0.87 to 0.90 of the time on
  one thread. It compares up to eight distances at once. The radial distribution
  functions, the cage of a guest, the cluster of an ion and the distance to the
  ice front use the same search.
- The local structure index, the tetrahedral order, the shell separation, the
  nearest unlike site, the contacts of a guest and the local density look at the
  partners near an atom first. A cutoff list names them in a large frame, and one
  pass over every partner finds them in a small one. The calls share the caller's
  threads. The times that follow are shares of those of 2.21.0, for ice of 216 to
  13,824 molecules, and fall as the frame grows. The index, the order and the
  separation take 0.68 to 0.03 on one thread and 0.18 to 0.01 on eight. The
  density takes 0.65 to 0.04 and 0.72 to 0.01. The unlike site and the contacts
  take 0.65 to 0.41 and 0.87 to 0.14.
- The same neighbour list gives the same q3, q4 and q6 in every call, bit
  for bit. A call for q3, for third order invariants or for q4, q6 and
  CHILL+ together could differ from the others in the last bits.
- q3, q4 and q6 sum the harmonics of up to eight atoms side by side, for a
  shell of any size. On one thread, for ice of 216 to 13,824 molecules,
  averaged orders within a cutoff take 0.62 to 0.78 of the time, orders
  over rows by atom ID 0.28 to 0.37, q4, q6 and CHILL+ in one call 0.41 to
  0.45, and q6 over the four nearest neighbours (`getq6`) 0.22 to 0.25. On
  eight threads averaged orders take 0.67 to 0.98 and `getq6` 0.06 to 0.26.

### Removed

- The C++ header `ozaki.hpp` has no matrix product. `gemm`, `int8Gemm` and
  the processor checks behind them are gone. No analysis called them. The
  functions `rgsafemath_gemm_plain`, `rgsafemath_gemm_dot2`,
  `rgsafemath_ozaki2_gemm` and `rgsafemath_exact_gemm` take their place.

### Fixed

- An install of the runtime files has the readcon libraries on macOS. Meson gives
  a `.dylib` that Cargo builds no install tag, so `meson install --tags runtime`
  left them out, and a `pydseamslib` wheel built from the source could not load.
- Orders over rows by atom ID stay inside their table when a frame has an
  ID below zero.
- The local density decides a pair at the cutoff on the stored coordinates, as
  the cutoff lists do. Rounding could count an atom for one of the two sites and
  not for the other.
- The tetrahedral order and the local structure index take the nearest image of a
  partner in a tilted cell. Past half the narrowest width of the cell they took
  another image, which can be farther away.
- Two calls that promise the same bits keep that promise on ARM and in a build
  with `-march`. GCC and Clang fused products into sums there, and not alike in
  every call, so a harmonic order could differ in the last bit between them.


## [2.21.0] - 2027-01-01

### Added

- The Meson suite `python` holds the tests outside the documentation checks that
  fail without `pydseams` or OVITO. `meson test --no-suite docs --no-suite python`
  runs without either package.
- The README and architecture guide link to the engine's dependencies
  on SciMap and describe how they contribute to a bond order.
- The operation benchmarks include brine pockets on straight and sheared
  cells, a front velocity, its bootstrap interval and a lagged ring signal.
- The operations benchmark measures atom labeling and the full
  nucleation census on straight and sheared ice cells.
- The test suite refuses a source revision written into `nix/package.nix`. The
  wraps and `docs/binding_pins.json` name every one of them.
- `SEAMS_SOAP` selects the route of the built-in SOAP spectra.
  `component` is the default, and `angle` is the route of earlier releases.
  The two agree to rounding.
  `seams_soap_spectrum_route` and the `route` field of `SoapOptions` select it for
  one call.
- `bench/voronoi_cellhash.py` times `seams_voronoi_find` on one thread.
  It hashes each cell and adds the site volumes in order.
  A later round must repeat that volume hash.
- `bench/voronoi_h2h.py` times `seams_voronoi_find` and
  `voronoiFacetWeights`.
  It compares a base build, freud and the Open Visualization Tool (OVITO).
  Every arm runs in its own process on one pinned core with one thread.
  The arm order reverses every other round, and the raw logs stay.
  The Snakemake rules `voronoi_h2h`, `voronoi_asv`, `voronoi_summary` and
  `voronoi_campaign` run it on eight systems and cross-check it with asv.
  `input/fetch.py` fetches the figshare trajectories by name.
- `seams soap` prints the mean SOAP power spectrum of a frame.
  `--soap-n`, `--soap-l`, `--soap-sigma` and `--cutoff` set its size, and
  `--soap-route` takes `component` or `angle`.
- `seams.hpp` adds `System::soap`, which takes `SoapOptions` (`n_max`,
  `l_max`, `cutoff`, `sigma`, and `jacobian`) and returns the SOAP power
  spectrum of every atom as a `Soap` with `width` (entries per atom),
  `values` (one row per atom), and `jacobian`. With `jacobian = true`,
  the result also holds the derivatives with respect to the coordinates.
  Only a call with `jacobian = true` throws `seams::Error` in an engine
  built without rgdesc. A call without the Jacobian works in every build.
- `seams_voronoi_find_radical` in the C API and `seams::System::radical_voronoi`
  in C++ build periodic radical (power) Voronoi cells from one finite,
  nonnegative radius per site in angstroms. Both return the same `seams_voronoi`
  handle and `seams_voronoi_view` arrays as ordinary cells, with zero volume and
  no faces for a site covered by a larger neighbour. Cell volumes, surface areas,
  and face areas agree with Voro++ within 1e-10 cubic or square angstroms.

### Changed

- A Voronoi reset leaves the polygon cube unloaded.
  The edge clipper owns that cell until the polygon mesh takes it.
- A Voronoi retry on an orthorhombic box walks the new shell in place.
  The C API sizes its Voronoi buffers once.
  A closed round cell keeps its mesh for the next pass.
  A Voronoi retry grid is built at the radius of that pass.
  A retry row reuses the squared distance stored on the row.
- A build with rgdesc (`-Dwith_rgdesc=enabled`, off by default) requires
  rgdesc 0.4.5 or later, up from 0.1.0. The pixi environment `rgdesc` has the
  Rust compiler and the Cap'n Proto compiler that a build of rgdesc from its
  wrap needs.
- A round seed hull skips the Voronoi box test.
  The cap starts from the first outside vertex.
  One pack drops those vertices and refreshes the hull.
  The serial benchmark also times water of 9000 atoms and the monolayer.
- A short plane list is ordered by insertion.
- A vacuum copy is tested against the kept-cell hull inside the bin scan.
  The retry shell again skips a bin whose box misses that hull.
- A vacuum image past the closed cell stays unbuilt.
  A fallback cell replays every plane after a vacuum image is added.
- A vacuum slab clips nearer images before the rest of the gap.
- An exported Voronoi face copies only its live vertices.
- An installed readcon-core has to be 0.19.0 or newer. That version names the
  frame and the line at which a CON file breaks.
- An orthorhombic shell visits bins the search ball can touch.
- Bond harmonics, displacements, switching functions and ring areas run on the
  lanes of rgsafemath and give the same bits with SSE2, AVX2 and AVX-512.
  CHILL, CHILL+, Steinhardt parameters, minimum images and four-nearest lists run
  faster.
  The harmonics of degree 12 are within 5 units of 2^-52 of the exact value.
  They were off by up to 850 for bonds near the z direction.
- Bond order and the direct CHILL classifier share the same batched periodic
  displacements for atom-ID rows. The four-site rule keeps only the nearest
  four sites in order and breaks distance ties by cloud index.
- Brine pockets and open channels share the cluster search with
  nucleus analysis. An ion looks up its pocket from the nearest
  water. Tied reservoirs still favour the first listed water.
- CHILL and both forms of CHILL+ label a cutoff list with one kernel. It
  sorts, sums and correlates the shells of several molecules side by side
  on the lanes of rgsafemath, and takes 0.25 to 0.7 of the time on one
  thread. Every label and every bond keeps its bits.
- Crystal fits and SOAP reuse one buffer for the sites, displacements
  and squared distances of a neighbour list. Shorter rows reuse the
  space reserved for the longest row.
  Steinhardt order and smooth collective variables wrap both endpoints
  of an edge in a tilted cell with the same rounding as a single pair.
- Crystal matching skips rows with too few neighbours for any requested
  shell. If all rows are short, it returns `other` for each atom without
  starting a parallel region.
- Cutoff and lattice comparisons use the rgsafemath exact accumulator.
  They inspect the sign before rounding, including when the difference
  is smaller than the least positive double.
- Dense searches of degree above 64 count rings before storing a list.
  Above 60 million rings the search stops before that list.
  A count past the `int` range stops the same way.
  The 432-atom bcc frame at 2.75 A has 51332472 rings.
  A signature of that frame still receives the list.
- Dot products, lengths and minimum images of single pairs use the inline
  rgsafemath kernels.
  The angle between two quaternions uses the certified rgsafemath arctangent.
  The installed C++ headers include the rgsafemath headers, and `seams-core.pc`
  names their directory.
- EdgeCell packs its vertex neighbour links into byte slots.
  Each vertex shrinks from 32 bytes to 24 bytes.
- Filled orthorhombic Voronoi retries clip bins from the inside out.
  A long plane list is cut in distance bands.
  Neighbor coordinates sit in bin order.
- Filled orthorhombic cells walk the neighbour list on the first pass.
- Gyration with unit weights skips the bond switches, including in
  states that use only those values. A query for hexagon pairs still
  counts them at the last frame.
- Horn fits now use the same column products and residuals as the
  standalone routines without allocating temporary matrices for the
  covariance, quaternion or rotation. The centered coordinates of up
  to 32 point pairs fit on the stack.
- Ice classification keeps bonds relative to the central oxygen in both
  passes. This avoids rounding the bonds at the scale of the box and
  keeps nearest-neighbour sorting confined to the recovery pass.
- Ice classification shares the ideal positions across threads and computes
  each pair distance once per arm. Wide sheared cells can identify an
  image by atom index when the shortest face separation exceeds three
  bond cutoffs.
- Ice shell and template matches fit their rotations with rgsafemath instead of
  Eigen and run faster.
  Layer cubicity, density and pore profiles, water orientations, dipoles,
  reorientation, partial RDFs and the ring and gyration collective variables also
  run faster.
- Joined Voronoi columns are appended and are not zeroed first.
- Mean and slope bootstraps share a sampler that computes the divisor
  once per interval. Each seed selects the same observations in the same
  order, including repeated values and draws with no spread in time.
- Meson checks that an installed rgsafemath supplies exact products,
  the sigmoid and the assignment solver before accepting it.
- Nearest unlike atoms, shell separations, ion environments and host and guest
  counts take their distances in rows and run faster.
  Hydrogen bonds, water selections and template matches build the periodic cell
  once per call.
  Cell angles use certified cosines, so a right angle gives exactly zero.
- Neighbour lists, bond orders, CHILL, CHILL+ and primitive rings of a
  small frame run on the calling thread instead of starting a multi-thread
  team. The configured thread width stays unchanged for later calls, and
  every result matches a multi-thread run. The page on signature-search
  thread controls lists the size for each kernel.
- Neighbour searches size their linkcell cells from the cost of a visited cell and
  of a checked atom, and run faster in sparse frames.
- Nucleus and front analyses reuse the CHILL+ cutoff rows for q6 when
  the species filter selects every atom. Mixed frames keep a separate
  list for the selected species.
- Nucleus counts and atom labels share one cluster search. The labels
  reuse the members of the largest extended CHILL+ cluster without
  walking the graph a second time.
- OrthoGrid skips slices and rows of bins outside the kept-cell hull.
- Partial RDFs, local densities and the Willard-Chandler density field take rows
  of distances and run faster.
  The RDF histogram of cell pairs measures its pairs in blocks and takes about two
  thirds of the time.
- Point fits use the rgsafemath frame solver for the largest eigenpair
  of Horn's matrix. They retain fractional centroids far from the origin
  and rescale extreme coordinates before multiplying them.
- Pore centres, profiles and wall angles use certified rgsafemath slices and run
  faster.
- Reproducible matrix products use the exact rgsafemath matrix kernel.
  The Ozaki-II and reproducible paths share storage for padded rows.
  Every mode clears the output and its bounds for an empty inner dimension.
- Ring, ice and cage overlays reuse both centered point sets. An ice
  overlay fits the inner tetrahedron once and checks all 24 orderings
  against the complete shell.
- Rings, coverage, monolayers and cutoff orders of a frame with one type
  build their list without a subset, which takes less time.
- Saved CHILL bonds, CHILL+ on rows by atom ID and the joint labels of
  both CHILL+ rules take the same kernel as the labels of a list, and 0.25
  to 0.7 of the time on one thread.
- Single-distance rational switches broadcast one distance to the
  same arithmetic that evaluates a full row of bonds.
- Slope and mean intervals select the two ranks for each percentile
  without sorting every draw. Each report keeps its seeded sequence.
- Switches with denominator exponent `2n + 1` reuse the first `n` terms
  when computing the second geometric sum and its derivative.
- Tetrahedral order and the local structure index measure all partners of a
  molecule at once and run faster.
  F4 no longer computes an angle and takes about half the time.
- The C API and the nucleation census share a compensated q6-bar mean
  and select the median in the working row. The front analysis also
  compensates the order parameter sums in each layer and nucleus.
- The C API fills its Voronoi columns from one flat mesh.
- The C API stores certified Voronoi faces in one column block per worker.
- The C and frame interfaces share the cutoff search for q4 and q6
  even when only one order needs a neighbour average. Local orders
  can share the same bond vectors without storing harmonic rows.
- The C order parameters, neighbour searches, partial RDF and graph
  fingerprint read the frame in place for an explicit species or a single
  positive species. An all-species request on a mixed frame still combines
  the types on a private copy.
- The C++ header `domain.hpp` no longer has `markInterior`. Nothing in the engine
  called it, and it took the atoms of a rank for a box at right angles, which the
  cells of a rank and the block of a tilted cell are not.
- The Kabsch matcher uses the rgsafemath assignment and rotation routines.
  It reuses the ideal coordinates and cost buffers and ends a trial once
  the same pairing recurs. Nonfinite costs return no match.
- The Meson and Nix builds use the same pinned sources and locked
  crates for arithmetic, neighbour searches and minimum images.
- The Nix package records the minimage archive hash for the new pin.
- The Smooth Overlap of Atomic Positions (SOAP) angle route uses `rgsafemath::exp_certified` for radial weights so both SOAP routes produce identical bits across hosts.
- The Voronoi campaign accepts `voronoi_systems`.
  That value is a comma-separated subset of the eight systems.
  The default remains every system.
  An unknown name is an error.
- The Voronoi edge clip tests four plane sides at a time on AVX2.
- The `domains` and `cluster` commands and `seams_domains` count each
  selected contact once. They share the cluster search with nucleus
  analysis and avoid copying contacts into atom ID lists.
- The averaged q6, the q6 bond score and the Voronoi order parameters no longer
  compute angles and run faster.
  SOAP spectra take the harmonics of several neighbours at a time from the
  components of their bonds.
  Voronoi cells take their products and lengths from rgsafemath, and radical cells
  their roots.
- The bonds of CHILL and CHILL+ go to the thread team from 8,192 atoms with the
  `dot2` and `repro` products, from 2,048 with `ozaki-ii` and from 1,024 with
  `ozaki-i`. FP64 keeps 16,384 atoms, and 8,192 with a sum other than `left`.
- The dense ring count multiplies its matrices with the dense product of
  rgsafemath and runs faster.
  It no longer links a BLAS library.
  The last bits of an inexact product depend on the processor, and the ring counts
  do not.
- The diamond classifier reuses each block of second-neighbour coordinates
  for the radii and all twelve rows of pair distances.
  The classifier counts bonds among four common neighbours from three rows
  and reuses the radius check when selecting shells for a fit.
- The double-diamond test drops a ring that meets the equator in a fourth atom before it combines the triplets.
  A ring list that holds each ring several times no longer pairs the copies of the equator.
- The edge cell computes the plane tolerance only near a side.
  The orthorhombic retry grid waits for a retry on a filled box.
- The edge clip keeps the farthest survivor and measures the box once.
- The edge clip lists the slots a plane removed and packs those slots.
- The edge clip skips a plane when the vertex box lies inside the loose band.
  An orthorhombic neighbour row wraps eight images in one register.
- The edge clipper remembers a closed Voronoi seeding box.
  A later marginal plane skips the search for that box.
- The ice classifier projects each bond once per angle test and uses
  the same azimuthal cosine comparison for the template and both
  passes over the shell.
- The interface and ice template fits share one tetrahedron. Each fit
  selects the best rotation or reflection and measures its residual directly.
- The interface census and the Willard-Chandler surface reuse bond
  geometry and harmonic rows across the published and OVITO CHILL+
  rules. The census keeps the two intermediate labels for every site.
- The linkcell wrap pins a commit after the v0.12.0 release. It locks
  minimage 0.6.1 and rgsafemath-core 0.27.1, and ends the builds of its
  tests before their time limit starts.
  A search whose threads cannot start gives an error and the process goes on.
  Neighbour lists of small frames and of long cutoffs take less time.
  The k-nearest team reads the OpenMP runtime the process loaded first.
  The local musl affinity patch is gone.
  A retry grid whose rows do not fit in memory still falls back.
  A cutoff search of a slanted cell uses the short vectors of that lattice.
  Every shift is reported in the vectors the caller gave.
  A replica list measures its bead spread with the Euclidean nearest image.
  A flat lattice that still needs many images keeps the caller's refusal.
  A long compressed row is put in order without comparing its columns.
  A slab or a rod keeps its bins as wide as the cutoff allows.
- The linkcell, minimage and rgsafemath pins take the newer batch distance and
  wrap kernels.
- The minimage wrap follows the commit that splits the symbol check by host.
- The minimage wrap follows the commit that uses Apple nm on macOS.
- The neighbour sources no longer carry a pair walker that no list used.
  It compared rounded distances, unlike the cutoff test of every list.
- The nucleus report and its self-test use rgsafemath 0.28.1.
- The nucleus reports evaluate both CHILL+ rules together, sharing the
  cutoff rows and harmonic values. Core and extended populations reuse
  the same work arrays for both labels.
- The optional rgdesc wrap uses 0.6.0. Its alignment routines check
  the engine's rotations, residuals, scales and translations. Installed
  rgdesc 0.4.5 and later still support SOAP.
- The orthorhombic Voronoi bin walk tabulates x, y and z once per site.
- The orthorhombic bin walk is a separate call.
  A bulk clip stays fast.
  A vacuum slice still skips bins outside the kept hull.
- The packed Voronoi offset columns are appended without a zeroing pass.
- The patched chemfiles is installed as `libseams-chemfiles.so.1`, on macOS as
  `libseams-chemfiles.1.dylib`, because the functions that the engine calls in it
  have changed. The Python package of an earlier release loads the copy it
  brought, also where `LD_LIBRARY_PATH` names this engine.
- The pinned linkcell walks the rows of short periodic cells faster.
  The rows, their order, and the bits of every distance stay the same.
- The pixi environment asks for lcov 2.5 or newer for the coverage task.
- The prism and cage indexes store one byte per bond to record which
  weights are zero. They use the same test as the hexagon pairs.
- The pydseams installer reuses a subproject checkout already on disk.
  Meson uses that checkout instead of fetching the wrap revision.
- The readcon-core wrap follows the mimalloc 3 stats commit.
- The readcon-core wrap follows the mimalloc 3.7.3 commit.
- The readcon-core wrap follows the v0.27.4 release commit.
- The readcon-core wrap revision is the tagged v0.27.4 commit.
- The readcon-db wrap uses readcon-db v0.4.0.
  Both minimage and readcon-db find Cargo's library under the target directory.
  The downstream cargo-target patches for the upstream wraps are gone.
- The retry shell stops at the vertex ball while a seeding face remains.
- The retry shell tests the kept-cell hull four planes at a time.
- The rgsafemath wrap uses release 0.28.1.
  Its minimum images have the same bits with and without fused multiply-add, and its certified inverse sine and inverse cosine kernels stay within 0.501 units in the last place across the unit interval.
  An installed rgsafemath that lacks the required interface is not used.
  It finds the Cargo library under `CARGO_BUILD_TARGET`.
  The local cargo-target patch is gone.
  A compensated sum returns the finite result when only its running sum overflows.
  Under `SEAMS_PRODUCT=repro`, the matrix engine guards against wrong sums on kernels that drop per-thread Advanced Matrix Extensions tile state across context switches.
- The second plane-band scan computes the band again.
- The shell matcher chooses the orientation and solves one rgsafemath
  rotation per trial. RMSD and maximum distance retain the local displacement even
  when the shell lies far from the origin. The ice classifier uses the same
  solver and checks the tetrahedron with one Jacobi sweep.
- The skin guarantee of `seams_cv_rebuild()` names three values.
  `SEAMS_CV_PRISM_STACKS` counts prism stacks.
  `SEAMS_CV_CAGE_LABEL` labels cages.
  `SEAMS_CV_EQUATOR_COUNT` counts equatorial atoms.
  Those three values match a fresh rebuild inside half the skin.
  The cell and the atom types stay unchanged across that span.
  The fixed candidates supply them.
- The switching function and gyration tensor of the smooth collective variables
  use certified rgsafemath kernels.
- The worker reuses one Voronoi clipper across the sites it owns.
  A list of 25 to 63 planes sorts its nearest 24 planes first.
  Each cut already refreshes the cell hull.
- Thirty-seven C++ functions whose status is always 0 are no longer
  `[[nodiscard]]`, among them thirteen `sout::write` functions. A caller of the
  installed headers gets no warning when it drops that status; a file that could
  not be written is an exception.
- Two threads can classify different frames with the published cutoff
  CHILL+ at the same time. The second call no longer waits for the first
  to release shared work arrays.
- Under MPI the rings of a tilted cell are searched among the atoms of a rank and
  their halo, as in an orthorhombic cell. Every rank built the neighbour list of
  the whole frame for them.
- Unwrapping, mean squared displacements, reorientation and dipole vectors run
  faster and use rgsafemath sums and logarithms.
- Vacuum copies are checked only against images of the same neighbour.
  A retry bin whose box misses the kept-cell hull is not scanned.
- Voronoi and radical cells clip on the lanes of rgsafemath and run faster.
- Voronoi edge clips and orthorhombic retry shells use AVX-512 kernels.
- When more than 256 triples of rings surround the equator of a double-diamond
  cage on one parity, `ring::cageAffiliation` and `ring::findDDC` put triples
  with the same atoms into one group, and one pair of triples decides for two
  groups. With 24 further rings on each triplet of an equator and 8 atoms
  beside it, every ring of every cage is found in 1.5 ms, where a test of every
  pair takes 1170 ms (one thread of a Ryzen 9 9950X, least of five rounds).
  With 7 atoms beside it no cage is possible, and the search ends after 1.2 ms
  instead of 2.1 s. The cages and the flags are those of a test of every pair.
  Such equators occur in dense or strongly disordered ring networks; for the
  ice and water frames of the repository the time does not change (ratios 0.88
  to 1.05).
- `chill::chillPlusPublishedCutoff` and `chill::chillPlusSymbolicPrefilter`
  return false for a box of four or five numbers, which describes neither an
  orthorhombic nor a tilted cell. They searched such a frame in cells of their
  own, with distances rounded unlike those of every list.
- `seams_chill` and `seams_chill_plus` give every thread an even share of
  the molecules. Of eight threads, two had all the work on a frame of 4096.
  The C++ calls on a list place their threads, and use the calling thread
  for up to 4096 molecules while another process keeps a core busy. Such a
  call could wait 10 to 20 ms for that core.
- seams-core asks for minimage 0.2.2 or newer.
  minimage 0.2.2 prefixes its C entry points with `minimage_`.
- seams-core asks for rgsafemath 0.20.6 or newer, up from 0.7.0.
  Release 0.8.0 repairs compensated sums, Ozaki products and reproducible sums.

### Deprecated

- `seams_path_nframes` and `seams_last_error` of the language interface
  (`libseams_lang`) are deprecated. Use `seams_lang_path_nframes` and
  `seams_lang_last_error`. `libseams` exports the former names too, and its
  `seams_path_nframes` takes other arguments. A file that includes both headers
  defines `SEAMS_LANG_DISABLE_DEPRECATED` before `seams_lang.h`.
- `with_highway` is accepted and has no effect, because the lanes of rgsafemath
  took the place of the Highway kernels.

### Fixed

- A DCD file of CHARMM 26 or later, and any TRR, XTC, TNG or compressed XYZ file,
  can hold a cell that is turned against the axes. Such a frame is turned upright
  as a whole. Its atoms stayed where they were in an upright cell, which gave
  wrong distances without an error.
- A LAMMPS dump of `dump_modify triclinic/general yes`, with the header `ITEM: BOX
  BOUNDS abc origin`, is turned into the frame that LAMMPS runs in. Its edges were
  taken for bounds, which gave another cell without an error.
- A LAMMPS dump read frame after frame passes over lines that stand between two
  frames, such as the blank lines of a file joined from two runs. The read
  stopped at the first of them and reported that the next frame does not exist.
- A LAMMPS dump read without an atom type gives the atoms that its `element`
  column names as oxygen, and without such a name type 2, else type 1. The C API,
  the language interface and the command share this rule, and named oxygens of
  several types are refused with a request for one type. The guess depended on
  the atom IDs and on the cell: the same water came back whole or as its hydrogens
  alone, and a dump of the bare types 1 and 8 as its type 1 or empty.
- A bias on `seams.q6` in PLUMED gives the right virial in a periodic cell. The sum
  of positions times forces left out every bond that crosses a face, so the pressure
  that a barostat saw depended on the images in which the host keeps its atoms, and
  the trace was not zero although q6 depends on angles alone. The virial now is the
  change of q6 when the cell and the atoms are strained together.
- A broken CON or XYZ frame read by its number reports "cannot read frame N of
  PATH: REASON". A CON frame that did not parse counted as missing: the C API
  said "frame has no atoms", and the Python, R and Julia packages returned an
  empty frame. An XYZ frame behind the first one that chemfiles refused was
  reported as past the last frame.
- A build without OpenMP links the fuzzers and the C thread-scaling test without it too. With clang and no `libomp`, `ninja` stopped at the fuzzers.
- A chemfiles trajectory stays open between the reads of its frames. 2000 reads
  by number of a 28 MB XYZ file read 56 MB. Each of them opened the file anew
  and looked for all of its frames, 56 GB in all.
- A column of names in a LAMMPS dump, such as `element`, no longer moves the
  columns behind it. An atom took the numbers of the wrong columns, without an
  error, or was left out. An atom line without a number in a column that the
  reader uses is named on standard error, and a frame whose header names no
  `type` or no coordinate column is refused by the name of that column.
- A compiler from the Nix store does not link the libFuzzer runtime of the host.
  On Debian and Ubuntu with LLVM 18, 19 or 20 that link stopped the build in
  `nix develop`.
- A compressed LAMMPS dump (`run.lammpstrj.gz`) with a tilted cell is refused with
  a request to decompress it. It was read with the bounding box of the cell for
  its edges.
- A cutoff `q_l` call whose neighbour list throws leaves the OpenMP width of the calling thread as it was.
- A frame of a LAMMPS dump read by its number takes the bytes of that frame
  alone. 2000 reads of a 36 MB dump read 0.21 GB; each went through the whole
  file, 145 GB in all. A dump moved over another one of the same size and time
  is read anew. The places of the frames in the old file were used for it.
- A frame of a LAMMPS dump that lacks an atom line is refused also when `ITEM:
  TIME` or `ITEM: UNITS` follows it, which `dump_modify time yes` and `units yes`
  write in front of a frame. The value behind the item counted as an atom line,
  and the frame came back with fewer atoms than its header says.
- A frame range over a GRO, CON or other chemfiles file that meets a broken
  frame prints the frames before it, writes "cannot read frame N of PATH:
  REASON" and exits with status 2. The range ended there as at the end of the
  file. An error of the caller, such as a per-atom file that `seams ions` cannot
  write, was lost in the same way.
- A k-nearest `nneigh::SkinNeighborList` ranks the partners of an atom by the
  stored coordinates where rounding would rank them, for an atom far outside the
  cell and along a very long edge. In a tilted cell an atom about 2^60 edges out
  threw `gen::mic::RangeError`. At right angles its distances were those of the
  rounded difference, 4 for a partner that is 2 away in an edge of 10.
- A neighbour plane that covers a seeding face takes that face.
  The cell then closes without another search for that face.
- A parent process and its forked children read the same LAMMPS dump side by
  side, also under Python `multiprocessing` with the `fork` start method. Each
  read names its position in the file. The processes shared one position and
  moved it for each other: a read failed with "frame has no atoms", or returned
  the atoms or the cell of another frame without an error.
- A partial refresh of saved CHILL bond order replaces every selected row,
  including sites that lose all neighbours. Shorter rows no longer retain
  indices or harmonics from the previous shell.
- A placed team reads the process list for about two percent of its time, not after every call over 8 ms.
- A region without a molecule gives selection files that hold their comment lines
  alone. `writeMoleculeIDsInSlice` and `writeMoleculeIDsExpressionSelectOVITO`
  read past the end of the empty list of molecules.
- A tilted cell keeps the edges and the origin it was given by. `seams_system_box`
  returns the values that were passed in, and every neighbour list decides a pair
  at the cutoff with them. The cell was held only as the bound spans of a LAMMPS
  dump, which gave an edge back up to a rounding longer or shorter: 12 with a tilt
  of 4.9 became 11.999999999999998. `molSys::PointCloud` has a new last member
  `boxEdges` for them, and `nneigh::setBoxFromLammpsEdges`,
  `nneigh::setBoxFromLengthsAngles` and `nneigh::dumpBoundsToH` take the cloud.
  The cell of a LAMMPS dump is still the one that its bounds define.
- A tilted cell with edges below about 1e-80 lists every pair inside the cutoff.
  The separations of its faces came from the areas of the faces, which a double
  holds as zero there, so the lists took atoms of a neighbouring image for far
  ones. `gen::faceSeparations` takes them from ratios of lengths.
- A vacuum image copies its base offset before the plane buffer grows.
  A perturbed allocator then leaves the pinned nanotube volume in place.
- A vacuum slab includes the periodic images of every site across the gap.
- An undecided nearest image keeps the distance of the candidate minimage found.
- CHILL and CHILL+ bonds of a frame without a cell use plain differences. An axis
  that has an edge still repeats, unless the box is tilted. Every bond of such a
  frame had a correlation of one.
- Cartesian cubic shells fit with zero RMSD at any common scale.
  The crystal matcher can recover a pairing when a single bond crosses
  the angular cutoff and still measures the distortion on the input sites.
- Compensated order parameters, shell centres and bootstrap means retain
  the low part of the sum through division. On samples that share an exact
  integer scale the bootstrap ranks the draws before computing their means.
- Compensated real and complex dots recover finite answers when large
  products cancel or several products below the subnormal spacing add
  up to a representable value. Compensated matrix products recover
  those entries even when the caller requests no error bounds.
- Copies of a program that share a cpu mask read the load of other processes on
  their own part of it. They took each other for that load and halved their
  teams once more.
- Copy discovery and plan ranking read this process pid from /proc/self.
  A child pid namespace with a parent /proc keeps its own mask.
- Coverage builds keep branch records on three else-if lines.
- Coverage builds leave forced inlining off so branch records stay complete.
- Coverage filters stay on seams sources and out of the zlib-ng probe.
- Crystal templates keep their labels under rotations and permutations
  of the neighbour list. Crystal shells and hydrate cages share a search
  for a pairing that preserves every bond.
- Cutoff Steinhardt orders and the combined q4, q6 and CHILL+ calculation
  use the original Cartesian bonds. A displacement can cross several
  periodic cells even when the frame lies far from the box origin.
- Every analysis of the `seams` command names a frame without a periodic cell on
  standard error. No atom of such a frame has a neighbour, so its counts are zero.
  A second line tells when the box of an XYZ file is the extent of its atoms.
- Every frame of a range goes by the `--water-types` that were given when `--mol`
  is set too. The frames after the first one chose their oxygens from the
  molecules alone, or were refused where a molecule has several sites that stand
  once, as with a charge site. With `--jobs` several threads changed the list.
- Every neighbour list by atom ID gives the same answer for a frame that has an ID
  on two atoms. The ID belongs to the atom that `idIndexMap` names, the last one
  read with it, and the other atom has an empty row and is in no other row. A list
  built on a window of the box, and the k-nearest lists, gave rows to both.
- For a rational switch with m = 2n, the derivative retains small slopes
  near the inner radius. The scalar and batched calls share one formula
  and keep both parts of the power through its final multiplication.
- For a rational switch with m = 2n, the near side carries the error of
  the power through division. This keeps the stored six-ring count on a
  body-centred cubic lattice in agreement with both ring joins.
- Front velocities and their uncertainty retain the fractional part
  of the mean time on long trajectories. Ring and ice correlations
  remain defined for small signals whose squared norms multiply to
  zero. The fits reuse storage across draws and lags.
- Front velocities, their bootstrap intervals and the lag between ring
  and ice fractions retain their scale when squared observations would
  overflow or underflow.
- Front velocity fits keep a finite standard error when a change of
  time and position units makes its square overflow or round to zero.
- Gyration retains a fractional centroid after a large translation.
  The radius needs only the diagonal of the tensor, and the ellipsoid
  volume uses the principal radii from the rgsafemath eigensolver.
  All gyration clauses in one state evaluation share the unwrapped frame.
- Gyration retains small contributions to the tensor from atoms near
  the centroid. State clauses reuse the periodic bond displacements,
  ring weights and moments of the same selection.
- Ice labels are the same with and without AVX2 where the length of a bond meets
  a limit of the ice check to the last bit.
- In a build with rgdesc (`-Dwith_rgdesc=enabled`, off by default),
  `seams_soap_spectrum` gives each atom type in the frame its own radial
  channels in ascending order of the types, and a length query
  (`values == NULL`) does no descriptor setup. In releases 2.17.0 to 2.20.4
  atoms with a type of zero or below shared the channels of type 1.
- In a tilted cell the halo of a rank holds every atom within the cutoff. Beside
  an edge where two faces of the cell meet at an obtuse angle it lacked some, so
  CHILL+ labels and bond orders under MPI could miss a neighbour there.
- In the OVITO form of CHILL+, a neighbour without a row of its own in the
  list has no correlation. Its harmonics could come from an earlier frame.
- Large switch powers keep the remainder of the distance ratio. The
  engine skips the taper on rows below its onset and omits the slope
  when only values are requested.
- Meson setup against an installed linkcell found by pkg-config checks for
  `linkcell-gpu` and links `linkcell_gpu` for CUDA batches
  (`gpu::analyzeResident`) only when that pkg-config file is present.
  Before, when an installed linkcell was built without gpulite and lacked
  `linkcell_gpu`, a default setup (`with_gpulite=auto`) failed in the
  compiler with `linkcell_gpu.hpp: No such file or directory`. Without
  `linkcell-gpu`, a default build omits the CUDA batches and
  `gpu::analyzeResident` reports that they are not built, while
  `-Dwith_gpulite=enabled` stops setup and names `linkcell-gpu`. The
  bundled linkcell, used when none is installed, was not affected.
- On a busy machine a library call chooses the width of its team before it pins
  the workers. It pinned a full team, narrowed it, and started the missing
  workers again on the cpu of the calling thread when the call returned.
- Ozaki-II dot products recover small remainders after cancellation.
  Hermitian products share the real dot kernels. Bond correlations
  retain their value and error bound when the product of the squared
  lengths would overflow or underflow.
- Published CHILL+ on the cutoff shell uses the original Cartesian bonds
  in the command line and the language bindings, as in the C API. A bond
  can cross several periodic cells, and its correlations keep their low
  bits in a frame far from the box origin.
- Pull-request checks run on a stacked base branch.
- Rational switches with arbitrary exponents retain small slopes near
  the inner radius. The engine builds their geometric sums in a number
  of steps logarithmic in the exponents.
- Shell and interface fits use the determinant sign to choose the
  orientation before solving for the rotation. Exact triple products
  distinguish nearly planar shells from ties.
- Sixty-four distance bands keep the reference plane order.
  Cell volume is the pyramid sum of face area and neighbour distance.
- Soft thresholds retain small probabilities and gradients when the
  opposite probability rounds to one. Composed states keep this precision
  when taking a complement or applying another threshold near one.
  Value-only calls omit the gradient buffers.
- The 17-site ice fit measures displacements after applying the fitted
  scale and rotation. Small departures from an ideal shell survive even
  when the squared correlation rounds to one.
- The AVX2 edge clip uses separate products for plane sides.
- The AVX2 shell distance uses separate products.
- The C++ reference uses the same traffic dashboard, usage figures,
  citation links and reading switch as the manual.
- The Linux release build uses the subproject sources in the source archive.
  Cargo works offline from the vendored crates in that archive.
- The Nix build keeps a wrapped uv script shebang.
- The Nix build patches the shebangs of the wrapped dependency scripts.
- The Nix cargo vendor hashes match the batch geometry pins.
- The Nix cargo vendor hashes match the pinned commits of linkcell, minimage and
  rgsafemath.
- The Nix vendor hashes match the pinned minimage and linkcell locks.
- The OpenMP target (`SEAMS_OFFLOAD=1`) and CUDA batch (`gpu_batch.hpp`)
  double-diamond cage searches return the same cages as the host: each of
  the six peripheral rings must share exactly three molecules with the
  equatorial ring, and the seven rings must hold 14 distinct molecules.
  Both device searches lacked those two conditions in releases 2.12.0 to
  2.20.4, so on a disordered network they could report a double-diamond
  cage that the host does not. For ideal ice, host and device gave the
  same cages.
- The PLUMED action `SEAMS` ends the run when its `DUMP` file does not take a
  frame, and `gmx-seams` does the same for `-dump`. Both name the file and the
  reason. On a full disk the frames were lost without a word.
- The PLUMED action `SEAMS` takes a cell of any orientation. It dropped what a cell
  vector has above the diagonal, so a crystal turned by 30 degrees about z was
  scored in a cell that does not hold it, without a word. Cell and atoms are now
  turned together until a points along x and b lies in the xy plane, and the
  derivatives of `seams.q6` are turned back.
- The Python reference, source archive and Nix package use PydSEAMSlib 2.20.4.
- The Voronoi asv benchmark reads `seams_voronoi_find` from the driver.
  The driver frees the result before it reports the sample.
  A build from the European Environment for Scientific Software
  Installations no longer loads inside pixi Python.
- The Voronoi asv configuration names `HEAD`.
  asv 0.6.5 resolves each configured branch before it records a commit.
  A fresh checkout with no `main` branch now runs.
  The default pixi environment installs asv 0.6.5 for that rule.
  The Voronoi base arm defaults to main 4e0691d9.
- The Voronoi head-to-head opens the Open Visualization Tool (OVITO)
  libraries by absolute path before Qt loads.
  OVITO 3.18 includes those libraries and skips a bundled copy when the
  host file exists.
  The European Environment for Scientific Software Installations
  interpreter does not search that host directory.
  The loader opens the bundled copies, then the libraries the bundle does
  not carry.
  The bench driver and the asv benchmark share this loader.
  The seams arms keep `LD_LIBRARY_PATH` unset.
- The Voronoi source builds when OpenMP is off.
- The Voronoi sources and the Voronoi bench driver compile with Clang.
- The Yggdrasil source archive note names the pinned upstream releases.
- The `seams_operations` benchmark builds with Clang 21 and older releases when
  warnings are errors.
- The bulk unit matching refuses a template file without its cage: "no hexagonal
  cage in FILE" or "no double-diamond cage in FILE". It read past an empty list
  before. A cage whose basal rings have no common order keeps the RMSD -1, the
  sign for a cage without a match, and no longer gets a number.
- The cage search on a dense graph skips the pairs that could only close a ring
  shorter than six. Cages use six-membered rings, so it rejected each of them.
  On one thread the 432-atom bcc frame takes 0.04 s instead of 2.0 s at 3.5 A,
  and 0.8 s instead of 1.1 s at 2.75 A.
- The campaign check lists reachable objects in a partial clone.
  That listing does not fetch the missing objects.
- The campaign record check reads reachable objects without fetching them.
- The changelog links its fragment folder on GitHub, so the link names a page.
- The check of the brine video compares its frames on macOS too. The three frames
  have other counts there because OpenMM, built with another compiler, draws the
  random numbers of its thermostat in another order. A frame made on macOS gets
  the same counts on Linux.
- The command and the C API read an XYZ file by the columns that `Properties=`
  names in its comment line, with the cell of `Lattice=` and the corner of
  `Origin=`. A number between the name and the place shifted the coordinates
  without an error, and the C API took a turned lattice for an upright one. A list
  without a place and a turned lattice are now refused.
- The conda recipe test now expects rgsafemath 0.28.1.
  That matches the version vendored in the release archive.
- The critical-size estimate retains the fractional mean when computing the
  sample spread. Changing the units of a cluster size no longer causes its
  squared differences to underflow or overflow. Layer and nucleus means
  keep both parts of the compensated sum through division.
- The crystal matcher reads compressed neighbour lists by cloud index.
  It can fit a shell without an atom ID map and avoids a second copy of
  the graph.
- The cutoff image helper is a file-level function.
- The docs C family examples build against an installed libseams.
  That build works when conda pkg-config sees the prefix on `CPATH`.
  The installed check names the staged prefix and sets no sysroot.
  The compile line then keeps its include directory.
- The external linkcell check and the binding-sources build download the pinned minimage source.
- The first look counts other runnable threads on the team cpus.
  A mask that spans the machine reads the machine-wide count.
  The same machine-wide count is used when /proc cannot be listed.
- The fitted front velocity stays zero when fluctuations cancel, even
  when the mean front position falls between two representable values.
- The frames of a CON file are counted by the line counts in their headers. A
  frame with an atom that does not parse counts, a cut-off last frame is left
  out, and an unreadable header with text behind it is an error. The count
  stopped at the first broken frame without a word, and was 0 for an unreadable
  file in the Python, R and Julia packages.
- The full-suite job fails on a test over its time limit, an unexpected pass and a crash of Meson.
- The fuzz tests pass with Clang 23. They ran in libFuzzer's experimental fork
  mode, whose parent process crashed there. One process now runs every input,
  and an input that hangs or needs more than 4 GB fails the test instead of
  being skipped.
- The ice labels find every bond in a cell with a short edge. A search cell along
  that edge was narrower than a bond, and a perfect cubic crystal with an edge of
  11.2 Angstrom kept 160 of its 480 labels. A lattice with entries above the
  diagonal and a crystal one cell thick keep their labels as well.
- The ice labels, brine fronts and pockets, the layers of a front, the q6 score
  and the interface study measure a tilted cell along its edges and between its
  faces. They took the bounds instead, and a perfect crystal of 512 waters kept as
  few as 182 of its labels.
- The interface and brine summaries keep the low part of the running sum
  through division. The brine summary stores the last liquid concentration
  and the running partition coefficient in constant space.
- The interface census uses both neighbour shells to estimate the BCC
  lattice spacing and checks the full bond chain in each signature.
  The census and ice classifier share the test for close-packed bonds.
- The interface study counts a sheet of confined ice once when the lower face of
  the cell cuts it. It counted twice, so a monolayer was labelled a bilayer.
- The linkcell pin reads a hashed OpenMP runtime first on the loader list.
- The linkcell wrap pins the probe that uses the platform library name.
  The OpenMP runtime lookup copies each symbol without a pointer cast.
- The linkcell wrap pins the rustfmt fix in the host test.
- The linkcell wrap pins the stub build that passes `--target-dir` later.
- The load scan reads one status line for a process with one thread.
- The lone-team load guard counts other runnable threads.
  Only the allowed cpus enter that count.
  A mask that spans the machine keeps the machine-wide thread count.
- The minimage 0.6.1 wrap uses the same rgsafemath-core as linkcell.
  The cargo linker check finds the Meson build files of a nested minimage.
- The minimage CMake build copies Cargo outputs from the target folder.
- The neighbour distances use the prefixed entry points of minimage.
- The neighbour lists by atom ID and by index hold the pairs of a cell that
  linkcell refuses: one with an edge too long for its mesh, one so thin that the
  cutoff reaches more than 2^24 images, and one whose volume leaves the range that
  it takes. They threw `linkcell::Error`, a cube of edge 1 from a cutoff of 127 on.
  `nneigh::orthoFullCsr` lists those pairs. A cutoff past half the diagonal of the
  edges takes every pair without a search.
- The neighbour-list cut zeros a marginal side before the edge splits.
  Only a long hull may reject a plane before that side test.
- The neighbour-list first pass keeps the filled-box Voronoi cell hashes.
- The offline source tarball image installs make for the zlib-ng build.
- The operation benchmarks pass atom IDs to the bond order and template
  analyses. An iron frame exercises crystal matching on complete shells.
- The page on the Nix flake says why `nix build` stops on an Intel Mac.
- The periodic kernels share a coordinate bound that detects a nonfinite
  axis without summing the coordinates. A finite frame can use the certified
  wrap even when adding its axes would overflow.
- The pin_host check allows the placement that libomp sets itself.
- The pinned minimage records the candidate of an undecided golden row.
- The pinned upstream releases include the nearest image of a slanted cell, the
  isotope type blocks of readcon-core, and the fixes for NaN and infinity.
  The pinned linkcell walks an open cell in groups of atoms.
- The placement check asks for a pinned lone team on a quiet machine.
- The places of the frames in a CON file are looked up once when many of them
  are read by number. A pass over 2000 frames of 512 atoms takes 0.08 ms a frame
  in place of 2.3 ms, because each read walked past all frames before its own.
- The public collective-variable test uses the same 120 second limit.
- The rational switch keeps both terms of the slope across a short taper.
  It also retains the distance ratio for large exponents at subnormal lengths.
- The rational switch retains normal derivatives at small length scales
  even when a power in the derivative rounds to zero.
- The readcon-db, rgdesc and vesin wraps name commits instead of tags.
  They pin the v0.4.0, v0.1.0 and v0.5.7 release commits.
  Every git wrap now names a commit.
- The readers of a LAMMPS dump, a bond file and an XYZ file say on standard error
  that the file or the frame does not exist. The line stood on standard output,
  before the JSON of `seams --format json read` and among the rows of
  `brine_front`.
- The reduction of a tilted cell ends for every cell. With two edges many orders of
  magnitude longer than the third, and tilts as long as those edges, it took one
  multiple of the short vector off at a time, practically without an end. It names
  every lattice vector by its integer coordinates in the cell and takes the sign of
  a scalar product without rounding, and so do the last steps of a minimum image
  that rounding leaves open. The minimum image of a wrapped vector is longer than
  the nearest one by less than 2^-45 of that vector, whatever the cell. Only the
  cells of the tests stood behind that.
- The release tests and `meson dist` start no automatic maintenance of git in
  their temporary repositories. A repack in the background could write into
  `.git` while the directory was being removed, and the removal then failed.
- The release, offline tarball and Linux release builds use Rust 1.91.1, the rust-version of the linkcell and minimage pins.
- The retry-row visitor is a file-level functor.
- The rgsafemath pin requires CMake 3.22 and accepts Windows target paths.
- The rgsafemath pin stages the CMake Cargo library at a fixed path.
- The rgsafemath pin treats a backslash in a target path only on Windows.
- The rgsafemath source includes the 0.13.0 CMake and social-card fix.
- The solo placement check runs on a quiet narrower mask.
  Load outside that mask no longer fails the solo check.
- The spatial cut and the ring rows of a frame are not reused for a frame that
  differs from it only in the signs of an even number of coordinates.
- The test suite and the documentation runners remove the temporary directories they make.
- The test suite passes in a build with `-Dwith_chemfiles=disabled` and
  `-Dwith_plumed=disabled`. The two tests that fail when `plumed` is installed
  without the plugin belong to builds that allow PLUMED, and the test of the page
  examples leaves out those on files that only chemfiles reads and names them.
- The tests that compare with OVITO start Python with the library folder of the
  host only if Python starts that way. A Python with its own C library, such as
  the one in `nix develop`, stopped there on Debian and Ubuntu. These tests now
  skip when it has no OVITO.
- The two CHILL+ rules in nucleus and layer analyses read the cutoff
  graph directly. Both work when the input cloud has no atom ID map.
  Per-atom output no longer copies the frame for the second rule.
- The vendored chemfiles builds with Homebrew's clang while Xcode is selected: it takes SQLite3 from the SDK that the compiler uses, not from the one that `xcrun` names.
- The vertices of a face from `seams_voronoi_find` and `chill::voronoiCells` go
  round the face outwards, as both headers say. The faces of most cells had them
  in the other order. Areas, volumes, neighbours and shifts stay the same.
- Threads filling neighbour rows read the same cutoff list. Collective
  variables use the periodic search for the selected atoms.
  A cell whose volume is too small for linkcell can use the same
  cutoff test as an ordinary neighbour list. A mesh that is too fine
  still leaves the topology intact and returns a range error.
- Tilted cells preserve short bonds far from the origin by subtracting
  the lattice translation from the Cartesian displacement. Single pairs
  and batches use the same rounding.
- Trajectories in a tilted cell take the minimum image from the lattice
  reduction. It came from a search over every lattice shift, which does not end
  for a tilt of many edges, and which took a fractional image for the nearest one
  in a cell with edges below about 1e-80. A step without an image in binary64 is
  `SEAMS_ERR_RANGE` in a tilted cell, and the frame before it stays the last one
  of an MSD accumulator. A step shorter than half the narrowest face separation is
  added as it is, without rounding.
- Under MPI, CHILL+, the bond order and the rings of a frame use the halo, the
  cell and the atom IDs of that frame. A frame with as many atoms as the one
  before it kept those of the earlier frame, and got wrong labels where atoms
  had moved.
- Unwrapped orthorhombic coordinates use the general Voronoi wrapping.
  A coordinate-clipper fallback replays every plane on a later clip.
- Voronoi faces on unwrapped orthorhombic coordinates keep lattice shifts beyond one box.
- With `OMP_PROC_BIND` or `OMP_PLACES` set, the calling thread stays on its own
  place during a call. It could run on the cpu of one of its bound workers, and
  the two then waited for each other at every barrier.
- With `m = 0`, the switch and workspace constructors check `n` before
  doubling it. Even the most negative integer returns `SEAMS_ERR_RANGE` safely.
- Without a positive bin width `seams_frame_rdf2d` takes the 0.05 that
  `seams_frame_rdf2d_nbin` counts its bins with. It returned zero distances and
  values that are no numbers, with the code of a success.
- Writers of result files throw `std::runtime_error` with the path and the reason
  when a directory cannot be made, a file cannot be opened, or a part of it could
  not be written. They reported success in all three cases. `seams_frame_rdf2d`,
  `seams_frame_prisms` and `seams_frame_monolayer` return 1 with that text.
- `brine_front` reads its dump again. It dropped the frame that the reader hands
  back, so since 2.14.0 it printed a summary of no frames and exited 1. A C++
  caller that drops the result of `sinp::readLammpsTrj`, `readLammpsTrjO` or
  `readLammpsTrjreduced` now gets a compiler warning, because the cloud it passed
  in holds no atoms after the call.
- `brine_front`, `nucleation-pathway` and `science-front` name a dump that they
  cannot read or that holds no frame to read, and exit with 1 before they write a
  table or a summary. `nucleation-pathway` wrote a table without rows and exited
  with 0. `brine_front` names a frame without atoms in the middle of a dump. It
  ended there as if the dump did. A command line of the other two without a dump
  exits with 2. It exited with 0 when any other argument was there.
- `chill::chillPlusPublishedCutoff` labels an orthorhombic frame with more than
  2^31 - 1 pairs from the pairs that a list would hold. It compared rounded
  distances there, which could take in a molecule exactly at the cutoff, it
  counted a neighbour several times in a box less than three cutoffs wide, and
  a molecule with a coordinate that is not finite stood at the box origin.
- `compute dseams` compiled into LAMMPS with `extras/lammps/build_compute.sh`
  gives the same CHILL+ labels on several MPI ranks as on one. The script built a
  second copy of the compute, which passed only the atoms of each rank to CHILL+
  with the whole periodic box, so atoms next to a domain boundary got wrong
  labels with no message. It now builds the source of the plugin,
  `engines/lammps/compute_dseams.cpp`, and `extras/lammps` keeps the script, the
  deck and its data. The keyword `mol ID` of the second copy is gone: use a
  LAMMPS group (`group one molecule ID`, then `compute ice one dseams type I`),
  whose other atoms read `-1`.
- `dist_vendor.py --install-cargo` accepts a source tarball in which cargo wrote
  the version of a sibling subproject into `Cargo.lock`.
  Every other difference between the two lock files is still an error.
- `findDDC` and `cageAffiliation` find every double-diamond cage of an equator that more than 256 triples of rings surround on one parity.
  The search tried only the pairs that hold the ring of least rank, so it lost a cage when none of those pairs spans 14 molecules.
  It also dropped odd triples whose neighbour is the next even one, so some rings of a cage had no flag.
  Both gaps are in the releases from 2.12.0 to 2.20.4.
- `match::matchPrismBlock` returns false for two rings that cannot be aligned with
  its reference block, for example because the reference ring holds a coordinate
  that is not a number. For rings of three nodes or an even number of nodes it
  reported a match.
- `neighListLinkcell` restores the caller's OpenMP width when it returns.
  Below 4,096 atoms it left the caller capped at four threads, so later
  calls on the same thread ran with at most four threads as well.
- `nix develop` compiles the debug build that Meson sets up by default. On Linux
  the C tests stopped it, because the fortified headers of glibc warn in a build
  without optimization. On macOS linkcell did not find libomp.
- `nneigh::CutoffSkin::update` returned false, with an empty list, when the
  candidates out to `cutoff + skin` were more pairs than a 32-bit offset counts,
  although the list at `cutoff` could be built. It now builds that list directly,
  and tries the wider one again in the next frame.
- `pin_host` starts the OpenMP runtime before it reads the first mask. libomp ties
  the calling thread to every cpu in turn while it starts, and the test took those
  cpus for the placement. It now checks groups of processes and `OMP_PLACES` with
  two cpus or more, where it needed eight, and every mask has to lie in the
  places, those of linkcell's own threads included. Where the machine allows no
  private process list, it starts no more busy processes than there are cpus
  beside the mask. The checks that expect an unplaced team hide foreign load where
  they can, since such load leaves a team unplaced too. Its two MPI ranks also
  start inside a Slurm job of one task. Under the address sanitizer they use
  shared memory alone, because the memory hooks of a network library overwrite
  the sanitizer's own `munmap` and `mprotect`.
- `ring::maximumEquators` (`topo_bulk.hpp`) keeps the conflicts of an
  equatorial ring beyond the eighth in a table that all threads of the
  process share, and frees them together with the list of that ring. In
  releases 2.14.0 to 2.20.4 a call that ended emptied the whole table while
  another host thread still read from it, which could crash or return another
  packing of double-diamond cages. `ring::findDDC` leaves alone what a
  caller's `ring::EquatorChoice` holds past its sixth ring; that caller frees
  it with `ring::releaseEquatorOverflow()`. In the same releases
  `ring::findDDC` dropped it on return, and another host thread then read
  ring 0 in its place. Only C++ programs that call these functions directly
  are concerned: the library's own cage search has at most six conflicts and
  six rings per choice, so its results and those of the C and other
  interfaces were not affected.
- `science::layersOf`, `science::nucleusOf`, `science::labelAtoms` and
  the census of `iface::studyCloud` throw `std::runtime_error` when the
  neighbours of a frame cannot be listed, for example because more than
  2^31 - 1 of them lie within the cutoff. They took such a frame for one
  without neighbours and labelled every molecule a liquid.
- `scripts/build_lammps_serial.sh` starts over when an earlier run was stopped
  before it installed LAMMPS. The object files a killed compiler leaves empty
  went into the library, and the hosts linked to it ended with an undefined
  symbol.
- `seams --frame N` on an XYZ file gives an empty frame for every `N` but 1, and
  exits 2 with `--strict-input`. It printed the atoms of the first frame, whatever
  `N` was.
- `seams --strict-input` fails a frame range that asks for a frame the file does
  not have, and names the first one. Such a range ended with status 0, even over
  a file that does not exist.
- `seams cluster` counts the atoms of the type that it joins. For an XYZ or CON
  file, whose atoms are all loaded, `subset` and `percolation` took every atom of
  the frame.
- `seams cluster` joins the atoms that are neighbours. It read the rows of the
  neighbour list by index as atom IDs, so two bonded atoms gave `largest 1` and
  atoms far apart could be joined.
- `seams f4` and the jump time of two frames work for files without molecules. F4
  was nan there and no water ever jumped. A frame that lists its atoms in another
  order no longer counts as a jump, and it keeps its proton key.
- `seams hbonds` and the hydrogen-bond functions find the bonds of a frame without
  molecules, such as a LAMMPS dump without a `mol` column, an XYZ or a CON file.
  They gave zero bonds. Each hydrogen of such a frame now belongs to the nearest
  atom within 1.6 Angstrom.
- `seams hbonds` without `--type` exits 2 and asks for both types when the
  guessed oxygens have the type of `--htype`. It took the oxygens for the
  hydrogens and printed 0 bonds.
- `seams ions` and `seams_brine_analyse` no longer crash on a frame without a
  cell. A distance along an axis without an edge is the plain difference. A tilted
  box with an edge of zero no longer gives undefined distances.
- `seams_chill_plus` and `seams_chill_plus_n` with `SEAMS_CHILL_OVITO` run
  on distinct handles in separate host threads at the same time without
  mixing results, as `seams.h` promises, because each calling thread keeps
  its own work arrays. In releases 2.14.0 to 2.20.4, all threads of the
  process shared those arrays, so two such calls at the same time could
  return labels of the wrong frame or mixed labels. `SEAMS_CHILL_PUBLISHED`
  and single-threaded callers were not affected.
- `seams_directed_hbonds` finds the bonds of a water model with a charge site, such
  as TIP4P/2005. The site is nearer to the hydrogens than the oxygen and took them,
  so a frame that lists the sites had no directed bond.
- `seams_directed_hbonds` gives no bond for a frame without a cell, such as a PDB
  file without a `CRYST1` record. It read past the end of the empty cell and ended
  the process.
- `seams_soap_spectrum` returns `SEAMS_ERR_BOX` for a frame without a cell when
  the library is built without rgdesc. It returned `SEAMS_ERR_INTERNAL`.
- `seams` exits with 2, and `brine_front`, `science-front` and
  `nucleation-pathway` exit with 1, when standard output or a result file does not
  take their results, as on a full disk. They exited with 0. An error in the one
  frame that `seams` reads, in the output directory of `science-front` or in the
  dump of `nucleation-pathway` is reported in the same way. It aborted them.
- `seams` keeps the results of a frame range by the frames that it has read.
  It held 36 bytes for every number up to `--last`, whether the file had that
  frame or not, and `--frame 0 --last 2147483647` printed nothing.
- `seams` refuses a compressed dump such as `run.lammpstrj.gz` with exit status 2
  and a request to decompress it. It printed `nop 0` for one frame and nothing for
  a range, with exit status 0.
- `seams` refuses an entry of `--water-types`, `--ion-types` or `--guest-types`
  that is no type and exits with 2, whatever the command. The first of them
  aborted the program. The second dropped the rest of its list unless the command
  was `ions`.
- `seams` without `--type` takes the oxygens of each frame of a LAMMPS range, as
  it does of a single frame. `rdf`, `cn`, `cluster`, `prisms`, `symmetry` and
  `hbonds` took every atom of a range, or the species of its first atom.
- `sout::writeAllCages` returns 1 when a cage was left out, for example because
  the basal rings of a hexagonal cage have no order. The other cages are written
  as before; the function reported success.
- `writeBasalRingsHex` names all twelve atoms of a hexagonal cage. A second basal
  ring that runs the other way round, with no bond to the first atom of the first
  ring, had 0 in place of one atom and a write past the end of the ring.


## [2.20.4] - 2026-12-24

### Fixed

- A dry run of `scripts/h2h_campaign.py` accepts every CPU of the machine for
  `--core`, also where the process may run on a few of them only. Recording
  timed samples still needs a CPU of that set.
- The reference pages of the Python, Julia, R, Rust, Fortran and Lua bindings
  describe the current releases. They had stayed at 2.16.3. The pages, the source
  archive and the Nix flake read the binding revisions from one list,
  `docs/binding_pins.json`, and a daily check compares it with the releases.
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


## [2.20.3] - 2026-12-24

### Changed

- The Yggdrasil recipe needs no patches, names every optional backend and
  installs the licenses of Chemfiles and of the libraries inside it. The install
  page names GCC 11.3 as the oldest compiler, and CI builds the recipe's
  configuration with GCC 11.
- The conda recipe stays on Eigen 3.4, the version the engine is tested with,
  and does not ask for Highway at run time, because the engine only compiles
  its headers.
- The manual uses Snapper's WebAssembly sentence splitter when readers choose one sentence per line.

### Fixed

- LinkCell places its worker threads on musl as well. musl has no
  `pthread_attr_setaffinity_np`, so each thread takes its place once it exists.
- The README, the manual and `context7.json` name only packages that can be
  installed. The conda-forge badge is gone until `libseams` is on that channel,
  Lua and Fennel install with `luarocks install dseams`, and the Python hints
  name `pydseamslib` without a patch version. The live registry check reads
  badges, links and `context7.json` as well. No result and no interface of the
  engine changes.
- The build of the bundled Chemfiles honours `CMAKE_BUILD_PARALLEL_LEVEL`, and
  it installs into the build directory when a CMake toolchain file sets a
  prefix of its own.
- The macOS build reports a function that is newer than its deployment target.
  It had switched that check off for one call, the `std::to_chars` for `double`,
  which the system library has only from macOS 13.3. The engine writes those
  numbers through a stream in the C locale, with the same digits. The sources
  compile with the macOS 12.3 SDK for macOS 11.0; the 11.3 SDK lacks parts of
  the C++20 library they use. The Meson dependency and the pkg-config files no
  longer hand that setting to other builds, so a program built against the
  engine gets the same check.
- The release archive builds where `CARGO_BUILD_TARGET` is set, as in a cross
  build and under the conda-forge compilers. The wraps of minimage,
  readcon-core, readcon-db and rgsafemath look for the Rust library in the
  directory of that target, and take the linker flags from the library's suffix.
- `libyodaLib` on Linux keeps the symbols of the Rust archives it links to
  itself and drops the parts of Rust's standard library that nothing uses. One
  of them names a function that musl 1.1 lacks. The functions of LinkCell and
  rgsafemath stay exported.


## [2.20.2] - 2026-12-23

### Changed

- pydseamslib 2.20.2 builds this release and reads the tilted cells of
  readcon-chemfiles 0.27.3 correctly. The troubleshooting page names the older
  versions that do not. No result and no interface of the engine changes.


## [2.20.1] - 2026-12-23

### Changed

- The pinned linkcell is 0.8.8. It also compiles for targets other than x86-64
  and AArch64, such as RISC-V, POWER and WebAssembly, where every search takes
  the scalar path. No result changes.

### Fixed

- `src/smooth_cv.cpp` compiles without a warning on Apple clang 16. The
  loop over the two directions of a bond copied each pair.


## [2.20.0] - 2026-12-22

### Changed

- Every build requires rgsafemath 0.7.0 or newer. Meson uses an installed
  copy or builds the pinned 0.9.0 source. All `SEAMS_PRODUCT` and
  `SEAMS_SUM` modes are available in every build.
- The C++ classes `nneigh::CutoffSkin` and `nneigh::SkinNeighborList` have
  different private members. Code that uses them must be compiled again.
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

### Deprecated

- The Meson option `with_rgsafemath` is deprecated. The library is always
  used, so `enabled` changes nothing and `disabled` stops the setup.

### Removed

- `-Dwith_rgsafemath=disabled` is a configure error. The separate sums and
  products that such a build used are removed.

### Fixed

- A crash found by `capi_fuzzer`, `capi_array_fuzzer` or
  `capi_reload_fuzzer` fails the test. libFuzzer ends with exit code 77 on
  a finding, which the test runner reported as a skipped test. The three
  tests set the exit code to 1.
- An atom with a non-finite coordinate has no neighbours in
  `nneigh::orthoFullCsr`, `nneigh::blockWindowRows` and
  `nneigh::cellListRowsThreaded`. The first placed it at the origin, the
  second at the end of its window, and the third could write outside its
  arrays. `nneigh::SkinNeighborList` throws for such an atom in every
  frame. A list kept from an older frame had hidden the error.
- Spherical harmonics of degrees other than 3, 4, 6 and 8 keep their
  nonzero orders for bonds close to the z axis. Their polar sine was
  rebuilt from a cosine that rounds to one within about 1e-8 rad of the
  axis.
- The OpenMP target kernel of CHILL+ gives no correlation to a bond whose
  shell cancels, as the host code does. On a square lattice, rounding noise
  had decided the label.
- The OpenMP target kernel of CHILL+ takes the polar sine of a bond from
  its distance to the z axis. Small tilts away from that axis are kept.
- The built-in SOAP calculation takes the polar angle of a bond from its
  distance to the z axis. An arccosine lost the angle of bonds close to
  that axis.
- The calls of `seams.h` that build a neighbour list return `SEAMS_ERR_RANGE`
  when it has more than 2^31 - 1 entries. They had returned
  `SEAMS_ERR_INTERNAL`, and `seams_coverage` had returned `SEAMS_ERR_BOX`.
- The linkcell lists refuse a periodic axis with a negative edge, as they do
  one with an edge of zero.
- The nearest-neighbour graphs of `nneigh::SkinNeighborList` match those of
  a new list in every frame. A list kept from an older frame could miss an
  atom that had moved in from outside the skin and become one of the
  nearest. The list is now built again when that is possible. With fewer
  than `k` atoms within the skin of some atom, that is every frame with
  motion.
- The quickstart configures without `--wrap-mode=nofallback`, so Meson
  builds the pinned rgsafemath and any other library that is not
  installed. The old command stopped at the first one missing.
- The skin list of `seams_frame_chill_rings` gives the labels and rings of
  a call without a skin. In a tilted cell it keeps a pair whose fractional
  wrap is not its nearest image, and so do the mutual and union
  nearest-neighbour graphs of the bindings. With a type of 0 it bonds the
  same atoms. An atom with a non-finite coordinate has no bonds and no
  longer fails the call.
- The solid-bond score of a nucleation pathway takes the polar sine of a
  bond from its distance to the z axis. The sine came from a cosine that
  rounds to one within about 1e-8 rad of the axis.
- `CutoffSkin` and `SkinNeighborList` charge a change of the cell and the
  motion of the atoms to one skin. Each used to get half the skin to
  itself, so a reused list could miss a pair that had come inside the
  cutoff.
- `SEAMS_CV_GYRATION_VOLUME` and its gradient are accurate for thin
  clusters. For a needle of eight atoms whose two small gyration
  eigenvalues are 1e-8 of the large one, the relative error of the volume
  falls from 4e-3 to 4e-9. At 1e-9 the volume was 0, although the
  documented limit for a flat cluster is 1e-10. The volume, the flatness
  test and the gradient now use the principal axes of the gyration tensor
  from Jacobi rotations.
- `nneigh::CutoffSkin` and `nneigh::SkinNeighborList` match a new list for
  atoms far outside the box, for very small cells and for neighbours at
  equal distances. Those are ranked by their index. A vectorized loop had
  measured the same distance differently depending on its place in the list.
  A negative skin counts as none, and a cutoff that is not positive is
  refused, as a new list refuses it.
- `nneigh::SkinNeighborList` builds its list again when an atom changes its
  type, and `nneigh::CutoffSkin` when the subset vector holds other
  indices. Both do so after a build that failed. They had returned the
  rows of the old atoms, or no rows. After an exception `bonds()` is empty,
  where it had kept the bonds of an older frame.
- `nneigh::blockWindowRows` builds lists of more than 2^31 - 1 entries, such
  as that of a 600 by 600 by 100 angstrom slab with 0.1 atoms per cubic
  angstrom at a cutoff of 12. The sum of the row lengths wrapped around and
  ended in an exception or in writes outside the array.
- `nneigh::blockWindowRows` compares each pair of atoms once when fewer
  than three cutoffs fit along a periodic axis. It compared a pair up to
  three times for each such axis. The rows are the same.
- `nneigh::blockWindowRows` folds atoms into the box along an axis that
  wraps. Pairs across the periodic face are found for coordinates outside
  the box and for a box whose lower bound is not zero.
- `nneigh::cellListRowsThreaded` leaves out a pair at exactly the cutoff,
  like every other cutoff list.
- `nneigh::orthoFullCsr` lists a few atoms of a large cloud at a cutoff
  larger than half the cell diagonal. It had counted the pairs of the whole
  cloud against the limit of 2^31 - 1 entries and returned false.
- `nneigh::reusedShellList` returns the partners of an atom by ascending
  atom ID for a slab as well. They had come in the order of the cloud.
- `rdf::partialRdf`, `rdf::runningCN` and `rdf::coordinationNumber` get the
  volume of a distance bin without subtracting two cubes, which lost digits
  for thin bins at long range.
- `science::labelAtoms` and `iface::studyCloud` read past the end of an
  empty list when the neighbour list of a frame could not be built, for
  example with more than 2^31 - 1 pairs within the cutoff. That step now
  takes the frame as one without neighbours.
- `seams_frame_chill_rings`, `seams_frame_neighbours`, `seams_frame_wl`,
  `seams_frame_q4_q6` and `seams_frame_q4_q6_chill` use only the atoms picked
  by `seams_frame_select`. They had used every atom of the type, and
  `seams_frame_q4_q6_chill` had refused a frame of more than one type.
- `site::ionEnvironment` leaves a water with a non-finite coordinate out
  of every ion shell, and an ion with one has an empty shell. In an
  orthorhombic box narrower than three cutoffs, a water with a NaN
  coordinate used to be in every shell.


## [2.19.1] - 2026-12-20

### Added

- Run `uv run scripts/interface_order_nucleus.py --check` to measure the
  nucleus and compare the CSV and Org section without rewriting either file.

### Changed

- Bootstrap intervals use SEAMS_SUM for the observed mean and each
  resampled mean. The two type 7 percentiles use partial selection
  and preserve the seeded draw order.
- CHILL and CHILL+ avoid OpenMP worker placement and parallel label
  counts when a frame has fewer than 16,384 atoms or its caller is
  inside a parallel region.
- CHILL and CHILL+ check the coordinate range of an orthorhombic frame
  once. Short bonds avoid periodic wrapping. Tilted cells and large
  coordinates retain the pairwise minimum-image calculation.
- Dense orthorhombic frames use a finer initial mesh for four-nearest-neighbour
  searches. The search still expands to the exact fourth neighbour.
- Prism radius and height estimates sort the measurements once, compute both
  quartiles in place and use the selected summation mode for the retained data.
- Requests for several ring sizes on the same frame share one traversal of
  the stored rings. The total and each size use independent compensated sums
  in ring order. Changes to bond weights or topology invalidate the totals.
- SOAP power spectra reuse the symmetry of the radial pairs. Compensated,
  reproducible and Ozaki products compute the real contribution directly
  without evaluating the two unused norms.
- Shell matching and continuous shape measurements share a read-only
  set of ideal coordinates for the three ice shells, three cages and
  two rings.
- Tetrahedral order uses the selected product and sum, and normalizes
  only the retained neighbours. The local structure index sorts the
  interior radii and keeps the nearest exterior partner for its last
  gap. Builds with rgsafemath compute the population variance of the
  gaps with Welford's algorithm.
- The Willard-Chandler interface uses SEAMS_SUM for the crystal
  centre, local densities and radial profiles. SEAMS_PRODUCT selects
  the product for the mean square fluctuation of the surface. The
  density scan shares the periodic cell and Gaussian normalization
  across probes.
- The Willard-Chandler scan screens groups of twelve probes in
  orthorhombic cells. It retains the input atom order and the exact
  Gaussian cutoff at each probe. Tilted cells and large translations
  use the full minimum-image search.
- The built-in SOAP calculation applies SEAMS_SUM to the real and imaginary
  coefficients over neighbours. The default follows input order. Other
  sums reuse the radial factors and spherical harmonics for each neighbour.
- The four-neighbour and radial-gap calculations for array frames share
  the engine's angular products, reductions and variance. A bounded
  nearest-neighbour search keeps memory linear in the frame size.
- The interface census fits a tetrahedron with one orthogonal decomposition
  for all 24 neighbour assignments. The centroid uses `SEAMS_SUM`, and the
  covariance and squared residual use `SEAMS_PRODUCT`. The RMSD cutoff is 0.1.
- The nucleus report evaluates Gaussian weights eight samples at a time
  with Dot2 and uses reproducible sums for profile means, scaled norms for
  distances and Welford's population variance for the surface spread.
- Water bond networks share the periodic cell and angular threshold across
  all pairs in a frame. The Boolean donor check uses the scaled half angle
  at close cutoffs and exceptional vector lengths.

### Fixed

- Dense six-ring searches count a lower bound on disjoint paths before storing
  the cycles. A root that provably exceeds its storage budget uses the same
  summed ring counts without allocating the intervening cycle lists.
  Stored topologies allocate the vertex and edge tables once from the
  lengths of the distinct rings.
- Hydrogen bonds use the rgsafemath half-angle formula on the three displacement
  components. Nearly parallel bonds retain their small angles, and a zero-length
  direction cannot qualify as a bond.
- Quaternion distances identify both signs of a rotation and preserve small
  angles. The engine uses the acute angle between the quaternion axes in
  rgsafemath. Scaled chord lengths cover angles whose squares underflow.
  Nonzero rescaling of either quaternion leaves the distance unchanged.
- Streaming ring coverage uses the engine's CPU and operating system checks
  for AVX-512. Intel macOS cross-builds can link without `__cpu_model`.
- The built-in C SOAP calculation uses the requested Gaussian width and
  includes all atom types in a single channel. It writes each distinct
  radial pair once, including the final diagonal, in increasing order of
  the two radial indices and then harmonic degree.
- The conda recipe finds the rgsafemath archive in Cargo's target
  directory when the compiler environment sets `CARGO_BUILD_TARGET`.
- The continuous shape measure sums the squared residuals of the
  scaled overlay directly. Small distortions of a regular ring remain
  visible. SEAMS_SUM selects centroid reductions and SEAMS_PRODUCT
  selects the scale and residual dot products.
- The interface growth fit centres the time and population offsets in
  their own units. A large time origin no longer changes the fitted
  rate when the frame spacings are representable. SEAMS_SUM selects
  the means and SEAMS_PRODUCT selects the two least-squares products.
- The nucleus report includes only profiles that reach both levels
  in each mean width. It records the number of contributing directions
  and leaves a width empty in the CSV when no profile qualifies. The
  surface radius uses the separate midpoint crossing.
- The nucleus report uses the installed Python binding and fits unit
  bond directions with rgsafemath norms. Every ordering of a regular
  tetrahedron gives the same score. The report keeps OVITO's separate
  diamond classification.


## [2.19.0] - 2026-12-19

### Added

- `SEAMS_PRODUCT=repro` computes real and complex dot products with a single
  rounding per component, including cancelling products outside the binary64
  range. It requires rgsafemath 0.7.0 or newer.

### Changed

- CHILL and CHILL+ apply the selected summation and dot product to the same
  seven real harmonics in row, CSR, fused and distributed calculations.
  Compensated reductions keep the SIMD polynomial evaluation and avoid
  reconstructing neighbour rows from CSR indices. A four-bond shell uses
  one SIMD batch and accumulates its four Dot2 correlations together.
- Meson requires rgsafemath by default. Use
  `-Dwith_rgsafemath=disabled` for a standalone control or
  `-Dwith_rgsafemath=auto` for optional discovery.
- Nix supplies rgsafemath 0.9.0 and LinkCell 0.8.7 with their locked Cargo
  dependencies and enables the arithmetic backend in offline builds.
- Offline source builds, Linux archives, the libseams recipe and the Julia
  binary recipe require rgsafemath. Binary packages include its MIT licence.
- Ozaki-I keeps short products on the stack and reuses symmetric slice
  products for squared harmonic norms. The certificate uses the full
  pairwise sum.
- Packed Dot2 matrix products use the rgsafemath matrix kernel. Products with
  padding or error bounds share a single transpose. Finite means avoid copying
  the input when every value is finite.
- Pairwise Steinhardt sums process adjacent bonds together on short
  shells. Product modes that the OpenMP target cannot evaluate run on the
  host.
- Steinhardt order parameters respect the selected sums and products for
  degree twelve and masked rows. Sphericart normalisation visits each bond
  once. Degrees four and six retain their batched harmonic evaluation for
  compensated sums.
- The dense and sparse ring joins share the rgsafemath error-free transforms.
  Stored ring counts and ring participation use ordered compensated sums.
  Value-only queries avoid allocating the gradient buffers.
- The engine wrap pins rgsafemath 0.9.0. Check the resolved version with
  `pkg-config --variable=rgsafemath_version seams` and the selected product
  and reduction modes with `seams --features`.
- The four-neighbour Q6 correlation reuses each neighbour list and harmonic
  norm. Both passes honour the selected product and summation methods.
- The install, CLI and API guides explain backend discovery and how to
  choose product and reduction modes for each process.

### Fixed

- Absolute orientation uses scaled norms for the scale factor and RMSD.
  The centroid follows the selected sum, and covariance products read
  contiguous columns without copying each pair. Polar angles retain small
  transverse displacements near the poles and scale extreme bond vectors.
- The `seams-core` pkg-config file exports the engine's Eigen alignment and threading settings. A consumer can release a matrix returned by the orientation routines even when the engine targets a wider SIMD instruction set.
- The standalone Dot2 calculation accumulates product and sum residuals
  together. Cancellation tests use the same result with either backend.


## [2.18.8] - 2026-12-19

### Changed

- Bumped `subprojects/rgsafemath.wrap` to `v0.8.0` and `subprojects/linkcell.wrap` to `v0.8.7`, hardened count-cut cache hashing, config parsing, and `makePath` error handling, updated the `-Dwith_chemfiles=disabled` Neumaier reference ring count in `tests/test_smooth_cv.cpp`, and aligned Ozaki Scheme II source comments with the published IJHPCA 2026 DOI (`10.1177/10943420261467787`).


## [2.18.7] - 2026-12-19

### Fixed

- Replaced `long double` ring-weight accumulation in `src/ring_count_fast.cpp`, `src/ring_count_dense.cpp`, and `tests/test_smooth_cv.cpp` with 106-bit IEEE-754 double-double (`DD`) arithmetic and disabled FP contraction across the ring-count, smooth-CV, and Ozaki translation units so macOS ARM64 matches x86_64 bit-for-bit despite 64-bit `long double` and hardware FMA; added `-Dbuildtype=debugoptimized` to `pixi.toml` (`setup`), `.github/workflows/ci_test.yml` (`unsigned-char`), and `.github/workflows/ci_clang_warn.yml` (`clang21-all`) to prevent `-O0` test timeouts in `smooth_cv`, `smooth_cv_published_inputs`, and `ring_oracle`.


## [2.18.6] - 2026-12-18

### Fixed

- Added the `with_highway` Meson feature option (`auto`, `enabled`, `disabled`) in `meson_options.txt`, `meson.build`, `tests/meson.build`, and `docs/orgmode/getting-started/install.org`; removed the local `within2` lambda in `src/coverage_stream.cpp` to fix GCC 15 `lcov` inconsistent-record errors; reverted `twoSum` and `twoProd` in `src/ring_count_dense.cpp` to plain IEEE-754/FMA arithmetic and replaced the stack spill in `reduce512` with register-only AVX-512 reduction (fixing `smooth_cv` and `ring_oracle` timeouts, the macOS ARM64 2-ULP diff, and the GCC ASan SEGV); updated `subprojects/rgsafemath.wrap` to `v0.7.0`; and ignored `subprojects/rgdesc/` and `subprojects/rgsafemath/` in `.gitignore`.


## [2.18.5] - 2026-12-17

### Fixed

- Avoided PLT interposition of `seams_path_nframes` in `bindings/cxx/seams_lang.cpp`, added the missing entry to `tests/capi_sections.txt`, raised the `smooth_cv` test timeout, and mirrored extensionless HTML routes in `.github/workflows/ci_docs.yml` for lychee dotted-filename checks.


## [2.18.4] - 2026-12-17

### Fixed

- Added `seams_soap_spectrum` to `scripts/abi_baseline.txt`, `docs/examples/c_api_tour.c`, and `docs/api/c.md`; aligned `docs/finalize_seo.py` and `docs/check_seo.py` with lowercase extensionless canonical URLs; fixed `2.18.3` towncrier spacing in `CHANGELOG.md`; and updated `subprojects/rgsafemath.wrap` to `v0.6.0` (dropping the superseded `0.5.3` lockfile patch).


## [2.18.3] - 2026-12-17

### Added

- Cage occupancy can be read as the radius assignment and the ray-parity inside test together. An ion shell reports that census beside the capped-ring and broken-ring counts.

### Fixed

- Moved the `2.18.2` towncrier fragment into `changelog.d/2.18.2/` and rebuilt its `CHANGELOG.md` section so `docs/check_towncrier.py` passes cleanly on release tags.


## [2.18.2] - 2026-12-17

### Fixed

- Regenerated the C API documentation, ``docs/capi/symbols.txt``, ``tests/capi_symbols.txt``, ``tests/capi_sections.txt``, and contract checks to cover ``seams_soap_spectrum`` (134 exported functions), pinned ``subprojects/linkcell.wrap`` to the immutable ``v0.8.6`` commit SHA (and updated ``scripts/check_external_linkcell.sh`` to dereference tag pins), and patched ``subprojects/rgsafemath.wrap`` so ``rgsafemath`` ``v0.5.3`` ``Cargo.lock`` matches its workspace version during offline vendored tarball builds.


## [2.18.1] - 2026-12-17

### Fixed

- Updated the `rgsafemath` wrap to `v0.5.3` and split header-only vs link-time propagation across `libyodaLib` so static subproject builds (including `PydSEAMSlib` wheels) and offline vendored source tarballs build cleanly without `link_whole` conflicts. Disabled the optional `with_rgdesc` subproject by default, skipped `rgdesc` during offline Cargo vendoring, resolved `-Wshadow` warnings in `src/voronoi_qlm.cpp`, and exported `seams_has_structure_readers` for `dseams-plumed` subproject builds.


## [2.18.0] - 2026-12-17

### Added

- Wire optional `rgsafemath` (>=0.5.2, `-Dwith_rgsafemath=auto|enabled|disabled`, `subprojects/rgsafemath.wrap`) as the certified compensated floating-point backend for `SEAMS_PRODUCT=dot2`, Residue Number System Ozaki Scheme II (`SEAMS_PRODUCT=ozaki2`), compensated summation (`SEAMS_SUM=neumaier`), and permutation/thread-order invariant reproducible summation (`SEAMS_SUM=repro`). Pin `linkcell` to `v0.8.6` (dropping local Meson subproject patches), add `seams --features` reporting for `rgsafemath` and `rgdesc`, `--no-cite` / `DSEAMS_NO_CITE=1` runtime citation suppression, and update `voronoi_qlm.cpp` to use `linkcell`'s per-call clipped row-grid API (`for_point`/`for_point_shell`/`for_point_within` with `[lower, upper]` bounds) without thread-local state.
- `seams_cv_value()` accepts `SEAMS_CV_CAGE_LABEL`, the soft population of the water, hexagonal, double-diamond and both labels from the cutoff-graph ring flags.
- `seams_cv_value()` accepts `SEAMS_CV_EQUATOR_COUNT`, the soft number of hexagons that pass the equatorial test and are not hexagonally affiliated.
- `seams_cv_value()` accepts `SEAMS_CV_GYRATION_E2`, the sum of the pairwise products of the gyration eigenvalues. The term stays smooth on a flat cluster and its gradient is nonzero when an in-plane motion changes the extent. The ellipsoid volume is unchanged. A zero total weight still returns 0, and a non-compact selection keeps the minimum-image placement with a finite value and gradient.
- `seams_cv_value()` accepts `SEAMS_CV_PRISM_STACKS`, the soft number of vertex-disjoint equal rings that pass the prism basal test in either direction.
- seams_coverage returns the projected area of the primitive rings on the XY, XZ, and YZ planes. A frame is covered without copying the rings out. The monolayer writer uses that sum for the coverage columns.

### Changed

- A Voronoi bisector through one vertex of the edge cell is applied on that cell. The vertex gains one edge and the polygon mesh is not rebuilt for that plane.
- A Voronoi plane through several cell vertices is cut in the edge table, on those vertices.
- A stored frame sums ring counts of length 3 to 6 by adding the stored ring weights in double, in ring order. A frame that does not store its cycles uses the neighbourhood join, with no degree cut and no search-step cap. Both match the earlier ring sum bit for bit. A ring longer than six still walks stored cycles, and a stored ring or a ring gradient still stops at the candidate limit.
- A stored ring count of length 3 to 6 is a Neumaier compensated sum in double, rounded once. The bits do not depend on the width of long double. The published ice Ih frame stays 223.25918830373843 with chemfiles and 223.25918830373865 without it.
- Declined conflict components of 20 vertices or fewer stay on the branch-and-bound search. A larger bipartite component is a König matching: up to 512 vertices the matching and the repair walk return the lexicographically least maximum set in rank order, and from 513 to 4096 vertices the matching is used only when the rank-greedy set is already maximum. Past 4096 vertices, and when that greedy set is short of the maximum, the component stays on the search. A non-bipartite component uses treewidth DP when it has at most 512 vertices and minimum-degree elimination width at most 11, and the search otherwise. On the König and DP path the kept set can differ from the branch-and-bound pick at the same size. PackingCertificate method 3 records a packing that used that path and did not use the search.
- Dense crystal graphs with more than 128 atoms, at most 512 atoms, and degree at least 80 sum rings of length 3 to 6 with a 2-slice matrix product instead of the neighbourhood join. The hexagon term stores the cube of the atom count in doubles, 1 GiB at 512 atoms, so larger frames stay on the join. The pentagon 5-clique term is accumulated in long double, because a double product of that contraction rounds one ulp below the neighbourhood join on the 432-atom crystal. On the published frames the counts match the join to the last bit with or without BLAS, with one or four BLAS threads, and with the scalar kernel or AVX-512, where long double is the x87 80-bit type. Other dense graphs can differ from the join, or between a BLAS and a plain-loop build, by a few ulp. Other frames stay on the neighbourhood join.
- Documented that facet weights are double-precision face areas over the cell surface, while freud 3.6.1 tessellates float32 coordinates and omits a face whose voro++ normal is zero. bench/match_freud.py applies that definition on both sides at the original 1e-4 tolerance.
- Sparse ring counts above 2048 atoms look up each bond and gap weight in an open-addressed row. The 9000-atom frames keep the same doubles and the speed of the previous walk.
- Voronoi neighbour bins follow each box length at the mean spacing, and a long box with a thin occupied axis is closed by periodic images instead of a cube of the empty volume.
- Voronoi neighbour bins stay no finer than half the current search radius, and a filled box keeps the cutoff edge. A long box with a thin occupied axis is still binned at the mean spacing.
- Voronoi reuses the neighbour grid, the clipper, and the face-vertex buffers across frames, and a face of at most twelve vertices no longer allocates.
- Voronoi volumes and facet-area weights apply strict bisectors on a compact degree-3 cell, and continue a marginal bisector on the polygon mesh from the cuts already made.
- Voronoi volumes and facet-area weights keep a closed cell between cutoff passes, reject neighbour bins that cannot cut a flat cell, and close a thin periodic direction with images of the layer already in hand.
- Voronoi volumes and facet-area weights keep a requested radius that sits near one neighbour shell, and defer a much wider radius until a cell is still open.

### Fixed

- A Voronoi cell kept between cutoff passes resumes from its own neighbour list. The scratch buffer of the site handled next on the same thread is no longer left in that list.
- Projected ring coverage on a dense cutoff graph is summed while the primitive rings are counted, instead of storing one vector per ring. A 16-atom body-centered cell at a 3.5 Å cutoff still has 560 triangles, and the three projected areas match that ring list.
- The smooth ring search grows each simple cycle once, from its lowest-index atom, as two vertex-disjoint paths no longer than half the ring. A root may take the sum of D^k path steps for k from 1 to half the ring, D the largest degree, and at most the smaller of the square of that sum and the square of the maximum ring times that sum cycles. Passing either stores no cycles, and the error names that limit and the root. The stored cycles of one frame hold at most 2147483647 ring atoms, and passing that is refused the same way. A complete graph is refused before the search when its closed-form cycle count or its simple-path node count passes that budget. Shortcuts longer than two edges are limited per ring by that same degree and ring size, and they are not stored. Hexagon pairs are indexed by vertex pair at every frame size.


## [2.17.0] - 2026-12-14
### Added

- Optional `rgdesc` integration (`-Dwith_rgdesc=enabled`, `subprojects/rgdesc.wrap` pinned to `v0.1.0`) exposing `seams_soap_spectrum` in `include/seams.h` and `src/seams_api.cpp` (delegating to `rgdesc.hpp` when `SEAMS_HAS_RGDESC=1`) for periodic and free-boundary SOAP power spectra over the stable C ABI.


## [2.16.4] - 2026-12-08

### Changed

- Eliminated redundant work on two-pass C API queries: `seams_rdf`, `seams_running_cn`, `seams_density_axis`, `seams_msd_curve`, `seams_hbond_tcf_curve`, and `seams_reorient_curve` answer size-only queries and short-buffer rejections in O(1), `partial_of` avoids copying uniform-type point clouds, `seams_directed_hbonds` and `seams_hbond_edges` reuse the count-pass result on the matching fill call without lingering memory, and `HbondLifetimeAccumulator::push` reuses its edge scratch buffer across frames.

### Fixed

- Release builds keep the optimization level Meson was given. Pixi activation and the conda-forge recipe remove whole-token -O flags from the compiler variables before meson setup, so a conda-forge -O2 no longer overrides -O3, and -Wl,-O2 stays. The -D_FORTIFY_SOURCE that came with that -O goes too, because a FORTIFY define without optimization warns under -Werror; Meson restores the level for any build that optimizes, so unoptimized builds build and optimized builds keep the hardening. The pore disk-intersection roots are sorted with an explicit two-element swap, which is exact and keeps the release -O3 build free of GCC's -Warray-bounds false positive under -Werror.


## [2.16.3] - 2026-12-05

### Fixed

- Check ring-count accumulation before converting to the public integer bins, including worker reductions and quenched count differences. Unrepresentable counts return a range error.
- Include the integer type declarations required by the vendored cxxopts header so its configuration smoke test works with GCC 16.
- Install matching bundled LinkCell and minimage headers for C++ development consumers, and advertise the LinkCell exception library or external dependencies through `seams-core.pc`.
- Keep source offsets for dense ring handles so reverse and random reads reuse the census prefix. Check each source against its recorded count and retain only one ring page.
- Preserve small positive smooth hexagon weights by summing compatible paths directly, including when several nearly fully bonded shortcuts compete.
- Propagate allocation failures in the summed smooth ring walk to the API error handler across OpenMP workers.


## [2.16.2] - 2026-12-05

### Changed

- The smooth-CV summed ring count reads a dense neighbourhood row from its stored index instead of probing the sparse hash table, and each thread clears only the ring-count bins a walk actually reached instead of the whole table. The OpenMP ring walk also moved out of the generic switch-exponent lambda into its own function template, so it builds under Clang as well as GCC. On the 432-atom `bcc-real-30` fixture, the summed ring count is about 1.27 times faster than before at 1 thread and at 8 threads, and its counts of every ring size are bit-identical to the previous walk at both thread counts.

### Fixed

- A frame whose rings the handle does not store refuses, with `SEAMS_ERR_INTERNAL`, a ring walk that would write past the census count or end short of it, instead of writing past a buffer sized by `seams_rings_count()`. `seams_rings_find()` refuses with `SEAMS_ERR_RANGE` a frame with more rings than an `int` indexes, or a census bin that wrapped, instead of keeping a wrong count. The header now says that such dense frames give size-only symmetry codes, with no cage or prism codes.
- Coverage and quenched analysis count primitive rings on a dense cutoff graph instead of storing one vector per ring. The size histogram is the full count, and a ring index still returns that ring.
- Ring counts past the search limit keep each atom's distance-3 neighbourhood instead of two dense pair matrices, so a large sparse frame no longer asks for a quadratic allocation.
- Smooth ring counts of length at most 6 are the sum over every simple cycle when listing them would pass the ring-search limit, instead of failing those frames.
- The Yggdrasil build copies the backward-cpp overlay onto a pre-seeded subproject, which is what the offline recipes have to do because Meson does not re-apply wrap patches once that directory contains meson.build.


## [2.16.1] - 2026-12-03

### Fixed

- Direct the API map's Python order analysis examples to public `pydseams.Frame` methods and the runnable tutorial.
- Place the periodic Voronoi tutorial under Rings, cages, and order and link to it from Confined ice.
- Same-species coordination numbers account for the central site excluded from the radial distribution normalization. A shell with four neighbours integrates to four, including in small simulation cells.
- The `seams rdf` and `seams cn` commands load the requested species for an explicit same-species `--pair-types` selection in both single-frame and frame-range runs.
- Use the compact layout for generated C and C++ reference pages so that the symbol signature and local outline have room apart from the book navigation.
- Use the shipped ice Ih trajectory path in the C Voronoi tutorial so the documented program also runs from a source checkout.
- Validate the core against the current public Python bindings by default. Set `PYDSEAMSLIB_REF` to pin a binding branch or tag.


## [2.16.0] - 2026-12-01

### Added

- The native Voronoi tessellator produces certified volumes, surface areas and oriented face vertices. Each face identifies its neighbouring site and periodic lattice shift.
- `SEAMS_EH_STATIC` leaves `SEAMS_EH_API` empty on Windows so a single-module embedder keeps the exception class in the current module. libyodaLib keeps building with `SEAMS_EH_EXPORT`.

### Changed

- A release bump moves notes staged under a version newer than the last tag into the version it cuts, drops `CHANGELOG.md` sections newer than the last tag, renders a series that lost such a release again as of its newest tag, and runs the changelog, bump and retarget self-tests before the commit and tag, so a fix staged as a patch lands in the minor release a later feature selects without hand edits.
- Retry only uncertified periodic Voronoi cells. Reuse their supporting planes and read each expanded search shell from LinkCell's periodic grid.
- Share periodic Voronoi vertices and edge intersections across adjacent faces. Construct each new facet by walking its boundary.
- The Python tutorials and generated reference use the single `pydseams.Frame` interface from the `pydseamslib` distribution.
- The offline source-tarball workflow uploads `tarball-results/` with actions/upload-artifact 7.0.2. The release workflow's tarball and distro jobs download the `release` artifact into `dist` with actions/download-artifact 8.0.2.

### Fixed

- Bound periodic Voronoi image searches by the cell geometry. Small starting radii can reach distant periodic images in elongated cells.
- Keep release-note validation independent of fragments for other versions.
- Run the cubic-ice ring and clathrate cage censuses in the migration guide and keep its C API mappings in sync.
- Voronoi-weighted bond order includes all periodic images that share a facet, including self-images in small cells. Use the displacement to each face's generator to evaluate its bond-order contribution.


## [2.15.0] - 2026-11-29

### Added

- Collective variables with analytic gradients for biased sampling and Markov state models. `seams_switch_rational()` is the PLUMED RATIONAL switch times a C2 taper to zero at d_max. A `seams_cv` handle fixes the candidate rings between neighbour-list rebuilds and returns soft primitive-ring counts by size, ring-atom counts, soft HC basal hexagon pairs, the squared radius of gyration and the gyration-ellipsoid volume of a cluster, and products of logistic state clauses, each with its gradient in the coordinates under orthorhombic and triclinic periodic boundaries. The ring counts, ring-atom counts and hexagon pairs are twice continuously differentiable for n >= 3, and for n = 2 with d0 = 0. The squared radius of gyration and the volume are smooth only for a compact selection of positive total weight, and the volume has a kink where the cluster becomes flat. A value or gradient outside double range is `SEAMS_ERR_RANGE`, not a NaN or an infinity.

### Changed

- The `seams_neighbours_build` reference states pinned frames for type 0. Type 99 on the mutual frames of the atoms (1, 1, 1) and (2, 1.2, 1.1) on the orthorhombic cell of edge 1e160 with origin (0, 0, 0), and on the triclinic cell of that edge with that origin and tilts 1, 0.5 and -0.25, returns `SEAMS_OK` and an empty list at cutoffs 0.5 and 3.5. Type 99 on that triclinic cell's cutoff graph at cutoff 0.5 returns `SEAMS_OK` and an empty list. When the orthorhombic cutoff graph bins a coordinate, the fraction is (coordinate - origin) times the binary64 reciprocal of the edge. When that fraction is outside [0, 1) it subtracts the floor. A result that is not strictly below 1, NaN included, becomes 0. For a pair the orthorhombic cutoff cell list visits, it keeps the neighbour only when the squared separation of the wrapped coordinates and a periodic cell shift is strictly below the squared cutoff, both computed in binary64. An overflowing square and a NaN square fail that test. Type 0 on (0, 0, 0) and (2e154, 0, 0), edge 1e160, origin (0, 0, 0), cutoff 3e154, returns `SEAMS_OK` and an empty list. `seams_cv_needs_rebuild` compares state only and does not bin the cell, writes stale only on `SEAMS_OK` and leaves it unchanged on any error, and its return list names the range error.

### Fixed

- Each seams output test case that writes files now uses a directory of its own, so parallel and repeated runs no longer share `../output` or fixed paths under the system temporary directory.
- Parallel and repeated runs of the `writeHisto` test no longer share `cij.txt`, `q3.txt` and `q6.txt`, because each run works in its own temporary directory.
- Smooth collective variables bound ring and shortcut enumeration by the ring size and return a range error naming the step, ring, or path limit when a denser graph would pass it, instead of running without a bound. Any atom-type change marks a type-filtered selection stale. A gyration cluster whose smallest eigenvalue is at most 1e-10 times the largest has volume and gradient 0. Switch exponents above 4096 are rejected and the error names 4096.
- The nanotube tutorial links each of the six yodaStruct iceNanotube example files, and the Rust API page links the published lib.rs source.
- With an installed linkcell (a shared library, as conda-forge and system packages provide), `libseams`, `libseams_lang` and the programs now link it directly. They call `lc_` functions from headers, and libyodaLib re-exports those symbols only when it holds the bundled linkcell, so a link with `-Wl,--no-undefined` failed with undefined references to `lc_set_threads` and `lc_team_run`.
- `seams_cv_rebuild`, `seams_cv_needs_rebuild`, `seams_cv_value` and `seams_cv_states` return `SEAMS_ERR_RANGE` with the linked-cell or minimum-image message when the cell is outside what those searches resolve, instead of `SEAMS_ERR_INTERNAL`. A cell of edges 1e8, 1e8 and 20 makes `seams_cv_rebuild` report that the linked-cell mesh is too fine.


## [2.14.3] - 2026-11-25

### Added

- Fractional density profiles follow a triclinic cell axis or an arbitrary direction, with slab volumes taken from the cell. Pore profiles add a cell-edge axis and centre, cylindrical radial and azimuthal shells, and axial slabs, as number and mass density. A radial shell is the Voronoi cell of the perpendicular lattice clipped by the outer radius, times the pore-edge length. A crossing of that circle with a polygon edge is kept on the edge, including a crossing that lands on a vertex. Azimuthal sectors split a wedge, including a wedge of half a turn. Azimuth zero points along the perpendicular projection of the next cell edge, (axis + 1) mod 3. The radial coordinate is the distance to the nearest periodic image of the axis. Axis -1 selects the longest cell edge, and any other negative axis is rejected. r_max of zero covers the perpendicular face, and a negative r_max is rejected.

  Host-guest queries report the nearest framework site and contact counts by framework type. The distance is the triclinic minimum image. The shared helper is triclinicMinImage, also used by site distances, water selection, and the periodic distance functions, with the same refinement applied to batched, cached-frame, and 2D RDF (`rdf2::sampleRDF_AA` / `seams_frame_rdf2d`) distances outside the Smith ball. Outside the Smith ball it refines both the fractional wrap and, when linked, minimage's candidate. The cell is reduced by Lagrange and Selling steps, and each reduced vector is re-evaluated from its integer coordinates in the cell with an error-free dot product. A descent then runs over the shortest member of each coset of L / 2L, which contains every Voronoi-relevant vector, so the result is the minimum image on every LAMMPS-legal cell. That includes FCC primitive, tiny tilts, tilts at `xy = lx/2` and at the corner `|xy| = |xz| = lx/2`, `|yz| = ly/2`, and elongated cells. The descent starts from the fractional wrap when probes at 3/8 of each cell edge settle within three steps and at most one of the four probes at 3/8 of the cell diagonals does not, and from the Babai point otherwise. A binary64 result is kept only when little cancelled: the Babai step subtracted lattice vectors no longer than twice the wrap, a descent from the Babai point took at most two steps, a descent from the wrap took at most three steps, and the image is at least 1/16 of the wrap. Every other image is evaluated without cancellation error, from the recorded wrap steps with exact rounding errors or from its integer lattice coefficients with error-free products and compensated sums, and kept when it clears the Voronoi cell by more than its rounding. Near ties continue in extended precision until the norm stops falling, skipping a step that does not lower the norm for the next candidate. Non-finite inputs or intermediates, singular bases, and lattice coefficients at or above 2^52 report an error without poisoning the per-thread basis cache. On the cells in `tests/test_pore.cpp`, the returned length differs from the exact minimum by at most 4 ulps of the wrapped length, 4 * 2^-52 * `|wrap|`, and by at most `1e-14` relative. Those cells are 1200 with an edge aspect ratio up to 40, 3000 each at edge aspect `1e3`, `1e5`, and `1e8`, and an aspect-`1e8` cell whose wrap is about 4e7 times its image. A positive three-length box wraps each orthorhombic axis. A box with fewer than six values does not read tilt factors. A guest type equal to the framework type is an error. framework_type 0 keeps every other type.

  Mass density is the caller's mass unit per cubic Angstrom. A mass in amu is amu per cubic Angstrom, and multiplying by 1.66054 converts that density to grams per cubic centimetre. The library does not apply the factor.
- The `with_openmp` Meson option, a feature that defaults to `auto`, builds every loop single-threaded without OpenMP when disabled, and stops the configure step when enabled and an OpenMP parallel region does not link.

### Changed

- The linkcell subproject pin moves from `0bc73576ceb4ea79909a3ad7a7931275b59a9fe4` to `d-SEAMS/linkcell` main at `f5ea5d6f0cc490686daec5e8352fdee8bc9b2314`. That commit defines `linkcell::Error`'s key function out of line in `src/error.cpp` and builds it as the shared library `linkcell_eh` (Meson `eh_shared` defaults to true; CMake `LINKCELL_EH_STATIC` is the fully static link). The wrap drops `linkcell-exception-typeinfo.patch`, and the Nix, Yggdrasil and conda pre-seeds drop the same manual patch, because the pin already contains the fix. Every target that includes the C++ headers links `linkcell_eh`, and libyodaLib keeps the one copy of the Rust archive. `gen::mic::RangeError` and `pore::BoxError` are dllexport from libyodaLib when `SEAMS_EH_EXPORT` is set and dllimport in every other translation unit, which is how the Windows build exports them; on ELF they stay one default-visibility typeinfo. The wrap and the Nix pre-seed still apply `linkcell-omp-test.patch`, which sets `OMP_NUM_THREADS=2` for linkcell's cargo tests, because Nix's check hook would otherwise leave that two-worker check on one thread. Remove that patch when the pin sets the variable itself; `f5ea5d6f0cc490686daec5e8352fdee8bc9b2314` does not.
- The linkcell subproject pin moves from the v0.6.0 tag to d-SEAMS/linkcell main. That commit has the CSR single-pass path, the macOS OpenMP search and runtime-path fixes, the Meson sanitize option, which links every consumer with the ThreadSanitizer runtime, and the cargo_profile option, which builds the release Cargo profile in a subproject on every Meson version. The wrap and the offline pre-seeds do not apply an exception-typeinfo patch, because the pinned linkcell carries that fix. The conda OpenMP patch and the macOS runtime-path patch are removed.
- The test suite keeps each listed input and its expected value on a shorter sample. Cage fuzz keeps the first 16 trials of seed `20261101 + frames*9973 + trial*10007`, the eight half-box shifts, and the dense-graph rule. The ring oracle keeps the first 80 random graphs of seed `20261121 + threads` at one and four threads, plus the hand-built cycles, components, and ice lattices. Carried liquid frames are two consecutive frames, and the 7-frame crystal graphs, chill-plus, and the 6-frame drift stay. SIMD sizes, Ql reference values, XYZ error sentences, and tracked-file git outcomes are each one table. The frame tutorial check is removed because the interface, nucleation, and brine tutorial checks already run those mains. The science brine snippet is covered by the science tutorial check, which still requires hexagonal counts 733 and 741. Those frames are vendored and returned by an in-process `urlretrieve`, and a checksum miss fails the run. Molecule stills are copied from vendored bytes, and the pixel compare stays.

### Fixed

- A linked-cell search that cannot represent the frame's cell, because an edge needs more bins than linkcell allows or the cell is too large for its cell construction, is `SEAMS_ERR_RANGE` from the C API with linkcell's message, instead of `SEAMS_ERR_INTERNAL`. The mutual neighbour graph and the other k-nearest paths on a needle cell, such as edges 2^30, 1 and 0.375, report it that way. A non-finite coordinate reported by linkcell is `SEAMS_ERR_ARG`.
- A minimum-image range error, from a tilted cell whose minimum image needs a lattice coefficient at or above 2^52, a numerically singular cell, or a non-finite intermediate, is `SEAMS_ERR_RANGE` from the C API with the minimum-image message in `seams_last_error()`, instead of `SEAMS_ERR_INTERNAL`. Host-guest queries and the other pore calls report it the same way.
- An exception inside a threaded neighbour, contact, CHILL, CHILL+, Steinhardt, bond-order, cage-matching, crystal-template or SOAP loop that measures minimum-image distances is returned to the caller once the loop ends, at one thread, at many threads and without OpenMP, instead of terminating the process. `seams_contact_pairs` on a cell outside the minimum-image range returns `SEAMS_ERR_RANGE` instead of aborting.
- No OpenMP region in the library lets an exception escape any more. The primitive-ring search and its incremental updater, cage enumeration, affiliation and packing, the cage-topology, prism and fingerprint passes, the neighbour-list and cutoff-graph builders, the C API helpers, the 2D RDF, the shell matcher and the matrix product kernels now hand an exception, such as a failed allocation, to their caller after the region instead of terminating the process. The handler that keeps the first exception no longer takes a lock, and Eigen is built with `EIGEN_DONT_PARALLELIZE`, so it opens no OpenMP region of its own.
- The `capi_sanitize=thread` build sets Linkcell's `sanitize=thread` option, which rebuilds Linkcell, its Rayon pool and the Rust standard library with `-Zsanitizer=thread` (from the `rust-src` package in the pixi environment) and links the shared liblinkcell, so ThreadSanitizer sees the pool's handoffs and joins. `capi_suite` no longer reports every chunk the pool runs as a data race when other processes keep half the cpus busy and `seams::team::run` hands its stages to Linkcell.
- The exact minimum image checks that its starting image is a lattice translate of the pair's displacement, and starts from the displacement's own fractional wrap when it is not. With minimage 0.1.4 linked, its Euclidean image on a needle cell, such as edges 1e12, 1 and 0.4 with tilts of 0.3, is often off the lattice, and the tilted cutoff neighbour graph on that cell returned `SEAMS_OK` with pairs missing and extra. It now matches the build without minimage.
- The macOS CI SDK archive is downloaded under `RUNNER_TEMP` instead of the source tree, so the checkout does not gain an untracked `MacOSX11.0.sdk.tar.xz` before the source-tree tests.
- The tilted-cell cutoff neighbour graph, CHILL, CHILL+, q4/q6 and the other paths through `gen::refineEuclidean` return `SEAMS_ERR_RANGE` on a cell outside the minimum-image range instead of keeping the fractional wrap. Keeping the wrap dropped about a fifth of the directed pairs, with `SEAMS_OK`, on a needle cell with edges 1e17, 1 and 0.4 and tilts of 0.3, at every thread count. With minimage linked, its candidate outside the Smith ball is now refined by the same exact minimum image as the other distance paths, so that cell no longer returns a wrong neighbour graph in that build either.
- With minimage linked, minimage's Euclidean image is re-evaluated from its own lattice coefficients before the exact minimum-image search, the way the fractional wrap is. minimage 0.1.4 drops a tilt near 1e-14 of an edge, and loses tens of roundings on needle and elongated cells, and the lattice check accepted those images, so `gen::refineEuclidean`, the pore distances, the cached-frame distances and the 2D RDF returned an image off the lattice by that much. They now match the binary128 reference in `tests/mic_oracle` as the build without minimage does.
- With minimage linked, the threaded cell-list neighbour rows, the nearest unlike atom behind `seams_contact_pairs`, the batched periodic distances and the pair loop of the RDF no longer take minimage's batched wrap as the distance. minimage 0.1.4 returns wrong wrapped distances on needle cells, some of them inside the Smith ball where the result was kept as exact. The distances now come from the library's own fractional wrap, and minimage's Euclidean image only starts the exact search past the Smith ball.
- With minimage linked, trajectory unwrapping, molecule centres, water orientation and dipole vectors, and `seams_msd_push` take a displacement past the Smith ball from the library's bounded lattice search, as in the build without minimage, instead of minimage's Euclidean image, which minimage 0.1.4 returns off the lattice on needle cells.
- `gen::mic::RangeError` and `pore::BoxError` each have one default-visibility key function in libyodaLib, and `linkcell::Error` has its key function in linkcell's shared liblinkcell_eh. The C API, built with hidden visibility, therefore reports a minimum-image or linked-cell range failure as `SEAMS_ERR_RANGE` and a pore box failure as `SEAMS_ERR_BOX` on libc++, which matches `typeinfo` by address. `exception_typeinfo` builds a hidden-visibility shared library and fails if its `typeinfo` addresses differ.
- `seams_rings_labels` and `seams_rings_labels_n` return `SEAMS_ERR_RANGE` when the prism pass meets a minimum-image range error, instead of returning the size and cage labels without the prism codes.
- libyodaLib no longer defines weak fallbacks for `lc_set_threads`, `lc_num_threads`, `lc_set_places` and `lc_owned_mask`. Linkcell 0.6.0, the oldest supported release, exports all four, and against a shared liblinkcell the dynamic linker bound libyodaLib's calls to its own fallbacks, so the thread width never reached Linkcell.

## [2.14.2] - 2026-11-19

### Added

- The `ring_oracle` and `ring_oracle_python` tests compare primitive and shortest-path ring sets, ring labels and cage counts against a brute-force enumerator. They cover random graphs, edge cases (lone atoms, repeated bonds, hubs, the max-depth boundary, rings across periodic boundaries), ice Ih, Ic, II and III cells, and hand-built prism and clathrate cages, across the C++ engine, the C API and PydSEAMSlib. `scripts/gen_ring_oracle_cells.py` regenerates the ice II and III cells from GenIce2.
- The chemfiles that d-SEAMS builds reads every VMD molfile format chemfiles 0.10.4 can compile and that returns atoms: 33 plugins and 37 formats instead of 3. Among them are PQR, XSF, Gaussian cube, AMBER7 restart and parm7, CHARMM coordinates, Maestro, VTF, DESRES trajectories and DMS, Gromacs g96, CPMD and Gaussian logs, DL_POLY, GAMESS, and VASP POSCAR, OUTCAR, XDATCAR and vasprun.xml. `cmake/patches/chemfiles-0.10.4-molfiles.patch` enables them in the Meson and CMake builds, and the DMS reader links the system SQLite3. Counting the frames of an AMBER7 restart no longer crashes, an AMBER7 restart with no atom count on its second line no longer hangs, and an empty file or a file in which a plugin finds no atoms is an error.
- The head-to-head campaign keeps fastatomstruct 2.2.0 selectable and times the release build of fastatomstruct 2.3.0 on King's rings and local q6.
- The head-to-head campaign times d-SEAMS against freud, OVITO, vesin, mdapy, pyscal3, rings-statistics-matter, SQQ, fastatomstruct and cycless for neighbour lists (a 3.5 A cutoff and the four nearest neighbours) and ring statistics on ice, mixed-phase, mW water and sII hydrate frames from 136 to 110592 molecules. `scripts/h2h_campaign.py` takes one sample per fresh process pinned to one required `--core` with single-thread environment variables and tool knobs and no warm-up call, interleaves the arms and the cells round by round with the odd rounds reversed, runs d-SEAMS twice in every cell as its own A/A band, records wall time, CPU time, peak resident memory, `os_threads`, and `calls_per_sample`, and checks round-0 neighbour-list outputs against d-SEAMS and (for `cutoff` and `knn` on frames up to 4096 molecules) against a brute-force minimum-image oracle; ring statistics (`rings`, because the oracle covers only quadratic minimum-image neighbour sets) and frames above 4096 molecules (`ice32768` and `ice110592`, due to quadratic runtime and memory cost) are excluded from the brute-force oracle and cross-checked against d-SEAMS. Its `lanes` subcommand runs the asv timing lanes with `SEAMS_BENCH_PREWARM=0` and records per-sample call and warm-up counts on every row, and the `campaign_h2h` suite exposes only valid head-to-head cells under asv. The record `data/h2h-campaign/<stamp>.jsonl` is append-only and carries the host id, pinned core, CPU model, lscpu summary, kernel, code revision, upstream base revision and commit tree on every row, and reports the actual observed OS thread counts from the record.
- The head-to-head campaign times local Steinhardt q6 on ideal ice Ic at 1000, 10648 and 110592 molecules, at the same 3.5 A cutoff and the same pinned serial protocol as the ring cells.
- The stable C API (`seams_rings_from_csr`, `seams_rings_winding`) and the language ABI (`seams_graph_rings`, `seams_frame_ring_winding`) find primitive rings in a caller CSR graph. Directed edges are symmetrized, and with a periodic frame each ring reports its oriented winding along a cell axis and whether it is contractible.
- The stable C API (`seams_tetrahedral_order`, `seams_lsi`) and the language ABI (`seams_frame_tetrahedral`, `seams_frame_lsi`) compute Errington-Debenedetti tetrahedral order and the Shiratani-Sasai Local Structure Index for independent centre and partner selections. The four-nearest and cutoff-shell conventions are explicit, and a centre whose shell is too small gets NaN.
- The workflow rules `h2h_release_build`, `h2h_neighbours`, `h2h_rings`, `h2h_lanes`, `h2h_asv`, `h2h_inventory`, `h2h_summary` and `h2h_campaign` run the head-to-head campaign as one chain on one shared `--core` (`h2h_core`, default `0`) with at least 12 interleaved rounds (`h2h_rounds` and `h2h_asv_rounds`, default `12`), and write a done marker under `bbdir-h2h/<stamp>/`. Running the `h2h_campaign` target on one core with `h2h_stamp=<stamp>` executes the chain; an interrupted stage resumes its run and skips the samples already recorded, and `h2h_attempt=-2` adds a suffix to the run ids, raw logs and done markers of `h2h_lanes`, `h2h_asv` and `h2h_inventory`.
- `LICENSE.note` and `AUTHORS` give the licence and the authors of every part of the chemfiles build that d-SEAMS compiles and installs as `libseams-chemfiles`, down to the molfile plugin files under their own terms, including the DESRES DMS reader, the CPMD and Gaussian log readers, the mmtf-cpp authors and the lzma SHA-256 authors. The Data Formats page lists each molfile reader with its authors and copyright holder, and lists every plugin that is not built.

### Changed

- Configure keeps an installed chemfiles only when it has all 37 VMD molfile readers and counts the frame of an AMBER7 restart. An unpatched 0.10.x has three, so configure prints how many it has and which are missing, and builds the patched 0.10.4. The probe is built with the same prefix and compilers as the rest of the build, and a compile failure is reported separately from a crash in the AMBER7 restart, mmCIF or MOL2 read. No build links a chemfiles with fewer readers.
- Public documentation now contains reader instructions and scientific results only. Maintainer workflows, repository policy, provenance pins, and video-production notes have moved out of the published manual.
- The three large example trajectories now live in the public `d-SEAMS/seams-core-inputs` Hugging Face dataset. Benchmarks and documentation fetch them through `input/fetch.py` with SHA-256 verification, while the test suite uses small committed fixtures and remains offline.
- `scripts/release_build.py` also builds `libseams`, `bench_stages`, `bench_ddc_ladder` and `bench_shell_scale`, the binaries the asv lanes run.
- `seams` reads the 33 VMD molfile suffixes (`.pqr`, `.xsf`, `.cube`, `.rst7`, `.parm7`, `.mae`, `.dms`, `.g96`, `.out`, `.POSCAR`, `.OUTCAR`, ...) with chemfiles. It read them as LAMMPS dumps and found no atoms. A `.log` path is GAMESS, a `.xml` path is VASP output, and a `.out` path is a CPMD log, not a LAMMPS dump. Gaussian logs are reached by format name, because `.log` is GAMESS.
- `tests/test_seams_input.cpp`'s `seams_input` suite passes all 77 test cases, but its total assertion count varies between runs. One case (`tests/test_seams_input.cpp:1190`, "replacing a dump during the index does not fault") races a background thread against 300 dump rewrites on the main thread and asserts once per loop pass the background thread completes, so how many passes finish before the main thread stops it depends on OS thread scheduling.
- linkcell is the only neighbour backend and is always built; it needs linkcell 0.6.0, and `subprojects/linkcell.wrap` pins the v0.6.0 tag, the first release with `lc_pairs_within_csr`. Every cutoff list (`neighListO`, `halfNeighList`, `getNewNeighbourListByIndex`, `neighListPair`, the refill variants, `reusedShellList` and the `SkinNeighborList` candidates) comes from that threaded CSR query on orthorhombic, triclinic and open boundaries, and k-nearest lists come from linkcell alone. The vesin path, the in-tree cell lists, the in-tree k-nearest graph and the brute-force loops are removed, so `-Dwith_linkcell=disabled` is a configure error and the option is deprecated. The rows are the bytes the removed builders gave. A cutoff that is not finite and positive throws `std::invalid_argument`, a coordinate that is not finite throws `linkcell::Error`, a `SkinNeighborList` without a box throws, and the CHILL+ C entry points return nonzero with the message in `seams_c_error()` instead of letting the exception out.

### Removed

- `src/include/external` is gone. `cxxopts.hpp`, `backward.hpp` and `rang.hpp` are now Meson WrapDB wraps (`subprojects/cxxopts.wrap`, `subprojects/backward-cpp.wrap`, `subprojects/rang.wrap`), each requested with `dependency(..., fallback: ...)`, so a system package satisfies them too. `argum.h`, the CLI's locally patched argument parser, moved to `third_party/argum/` (see its `NOTICE.md` for the patch and why it is not wrapped); `iralib_interf.h` moved to `src/include/internal/`. A new `with_backward` auto feature controls the pretty-stack-trace build. `subprojects/packagefiles/backward-cpp` overlays WrapDB's own `backward-cpp_1.6-6` packaging with its two upstream-crashing demo executables removed from `meson.build`, since they otherwise build as default targets and fail to compile under `-Dwerror=true`; the overlay stays applied under `--wrap-mode=nodownload` too, through the wrap's `patch_directory` key. The conda-forge recipe, the Yggdrasil build, and the Nix package all keep `with_backward` enabled and the packaged `seams` CLI still prints a backtrace on a crash: each pre-seeds `subprojects/backward-cpp-1.6` with the upstream v1.6 tarball plus that same packagefiles overlay before their network-free build step runs, so Meson resolves that one subproject from disk instead of needing a wrap fetch `--wrap-mode=nodownload` would otherwise forbid. `tests/option_names.py` resolves each WrapDB wrap's on-disk directory from its `directory =` key instead of assuming it matches the wrap's own name, since it does not for these three (e.g. `backward-cpp.wrap`'s directory is `backward-cpp-1.6`); and `c_api_installed`/`seams_lang_pkgconfig` now depend on the wrap's own installed `libbackward-cpp`, since enabling `with_backward` by default means `tests_do_not_rebuild` would otherwise catch that lib as installed-but-untracked.

### Fixed

- A GAMESS log and a valid CPMD output read through chemfiles. The molfile reader passed a null QM timestep to plugins that parse each frame in `read_qm_timestep_metadata`, which it never called, so both crashed; the Gaussian and Molden readers take the same guard. A CPMD output with an over-long version line is an error instead of a stack overflow.
- A fourth hardening and fuzzing pass under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer fixed all remaining memory leaks, out-of-bounds reads, integer overflows and hangs across the vendored chemfiles readers and bundled libraries, with regression fixtures under `input/hostile/`: `Molfile<F>` now closes plugin handles with RAII when `read_topology()` throws from the constructor; `gaussianplugin`, `cpmdlogplugin`, `gamessplugin`, `gromacsplugin`, `moldenplugin`, `carplugin`, `cpmdplugin`, `vaspposcarplugin`, `dmsplugin`, `vtfplugin`, `mdfplugin`, `abinitplugin`, `xbgfplugin`, `ReadPARM.h` and `Gromacs.h` release allocated handles, statements and buffers on error paths and guard null or out-of-bounds pointers; `TNG` uses RAII buffers, bounds compressed unpacking in `coder.c` and `tng_compress.c`, bounds data-block allocations against file length, rejects non-monotonic frame-set navigation offsets and frees `tng_gen_block` and `molecule_cnt_list` on error; `PDB` guards empty `atom_offsets_` in `CONECT`, nucleic `O3'`/`O5'` lookups, zero `HELIX` class and empty `decode_hybrid36` inputs; `MMTF` throws `FormatError` instead of asserting on `atomSkip_ > id`, validates `chainsPerModel`/`groupsPerChain` totals and bounds MessagePack sizes; `gemmi` prevents signed integer overflow in `atox.hpp` and `numb.hpp` exponents; and `CSSR`, `SDF`, `LAMMPSData`, `MOL2`, `AmberNetCDF`, `XYZ` and `XTC`/`XDRFile` guard short lines, empty splits, huge extended property repeat counts and integer overflows.
- A second fuzzing pass over the fixed readers found more crashes, now fixed with a fixture each under `input/hostile/`: GAMESS gradient and coordinate rows past the atoms counted, BGF and XBGF records shorter than their columns and CONECT records past the bonds counted, VASP XDATCAR and POSCAR atom counts that overflow an `int`, signed shifts in the js and Gromacs byte swaps, a LAMMPS dump without its `NUMBER OF ATOMS` item or with an atom id out of range, an MMTF transform matrix that is empty or short, TNG string blocks freed or filled with the wrong counts, a TNG file that declares far more particles than it stores positions for, a TRR frame with atoms but no positions, velocities or forces, an empty SMI square brace, a TPR function type outside the GROMACS table, and an extended XYZ comment with an `=` that has no name before it (the parser looped on it). TNG now refuses a frame set whose blocks leave a particle without values instead of returning uninitialised memory. The VTF reader no longer parses a line containing NUL differently on the second open of a file, which made `nsteps()` pass a null handle to the plugin; it now joins continuation lines ending in `\`, which it never did.
- A text file with a line longer than chemfiles' read buffer keeps the right offset for the steps after it. The next frame of such an XYZ file was read from the wrong place, and an SMI file with such a line and a blank tail looped forever. The mmCIF writer prints `?` for an empty atom name or type, which the reader reads back as empty, so the row keeps its columns.
- A truncated InsightII MDF, an over-long AMBER7 parm token, a long or hostile VTF record, an AMBER7 restart whose atom count does not fit in the file, and a VMD Tinker file with that kind of count are errors. They used to crash or hang inside the molfile plugin. A header count larger than the file is an error for the other dense molfile readers too. A whitespace-only mmCIF, a LAMMPS Data file with no section, a LAMMPS atom count that does not fit, and an XDR record longer than the file (TPR, TRR, XTC) are errors as well.
- Campaign dry runs can plan on macOS. Recording timed samples still requires Linux CPU affinity.
- Compute triclinic fractional coordinates `(sx, sy, sz)` before wrapping to `[0, 1)` in `cutoffSolid` and `chill::q4q6ChillPlus`, so atoms shifted into periodic images outside the primary cell keep exact tilt coupling.
- Every format the chemfiles build enables was fuzzed under AddressSanitizer and UndefinedBehaviorSanitizer, and each crash, hang and sanitizer report is fixed in its reader. A truncated AMBER7 parm or parm7 file, a Gaussian cube with a huge atom count, an mmCIF row without its model column, a one-byte Maestro file, a PQR line that starts with NUL, a BINPOS atom count that overflows, and hostile DESRES, js, XSF, XBGF, CAR, DL_POLY, g96, TRJ, XTC, TRR, TPR, DCD, Amber NetCDF, CSSR, GRO, SMI, TNG and MMTF files are errors. A VTF reader that runs out of memory keeps its bond count, and the molfile and LAMMPS Data readers define `S_ISREG` where the C library lacks it (MSVC). Each fix has a fixture under `input/hostile/` that `chemfiles_hostile` reads.
- Files with `.lammpsdata` and `.data` suffixes use the Chemfiles LAMMPS Data reader. Frame counting validates the coordinate frame and reports failure for a malformed file.
- Initialize `ylm` rows, divide by the count of non-zero-distance bonds, clamp `cos(theta)`, and guard zero-norm denominators in `chill::getq6`, and guard empty `c_ij` lists in `chill::reclassifyWater`.
- Mutual and seeded graphs in the language bindings keep a pair only when its minimum-image distance is strictly inside the cutoff plus 1.5 Å. `kNearestNeighbourList` and `kNearestNeighbourPair` take that length only as a cell-size hint, and `pairs_within` applies the distance test in `bond_list`, on the mutual chordless graph, and on the seeded cage graphs.
- On an empty frame `seams_frame_q4_q6_chill` returns zero counts. It now rejects a cutoff that is zero, negative or not finite.
- Precompute exact periodic minimum-image bond vectors via `gen::relDistFromPoint` in `chill::specializedChillPlus` so triclinic cells use full tilt-aware MIC instead of orthorhombic `mic1`, and clamp `dz / r` and zero-distance bonds in `y3`.
- Reading a malformed `.lammpsdata` file, or one with an unrecognized header keyword line, is an error. Release builds of the vendored chemfiles 0.10.4 spun forever on such a file; a patch makes the reader throw a format error, and the system-library probe rejects a copy that still spins.
- Refine triclinic displacements with exact Euclidean minimum-image reduction outside the Smith ball in `passTilt` (`src/cutoff_csr.cpp`) and in Steinhardt and CHILL/CHILL+ bond-vector kernels (`src/steinhardt_parallel.cpp`, `src/bop.cpp`), and use `floor` for fallback cell counts in `orthoChill`.
- Release-note verification renders each release draft in-process through the builder command instead of spawning a nested Python subprocess per release, keeping the changelog verification checks within their time limit under AddressSanitizer.
- Remove the trajectory dataset revision hash from documentation pages so only `input/fetch.py` stores it, and flag dataset revision hashes in source and rendered documentation checks.
- Split documentation reader-text checks from live package-registry validation. The offline check still parses install claims. Live registry claim checks run in a dedicated docs workflow job.
- The Linux archive, conda recipe, and Julia build include the Linkcell licence for the neighbour backend compiled into libyodaLib.
- The Meson dist script does not run when seams-core is a subproject.
- The Nix package source includes `scripts/dist_strip_vcs.py`, which Meson reads when it finds Python. The development shell omits the workflow runner that depends on the broken `stopit` package. Source snapshots preserve the tracked-file inventory used by the docs checks.
- The PLUMED 2.10 engine environment now includes pytest, so bindings configure in that lane instead of failing at configure time.
- The Python binding install script now runs in a source tree without `.git`, such as an unpacked `meson dist` tarball: `--if-missing` reports that an existing install cannot be matched to that tree and reinstalls, and the install stamp records a null tree that no later `--if-missing` accepts.
- The README names the public dataset and `python3 input/fetch.py` without repeating the dataset revision. The fetch helper keeps that revision in `input/fetch.py` and downloads it.
- The asv lanes drop warm-up calls when `SEAMS_BENCH_PREWARM=0`. `CutoffIce` and `ChillPlusIce` set one OpenMP and one Rayon thread before the library loads, so they no longer time an oversubscribed thread team on one pinned core, which cost about a hundred times the serial call on a thousand molecules. `SEAMS_BENCH_PREWARM=0` drops the setup warm-up calls of `DdcArm`, `LocalQl` and `OmpScaling` and the per-operation warm-up call of `OmpScale` (`omp-session` still runs eight timed calls of each of four operations per sample). The lanes that run a binary use the release build. An arm without a source, a binary, a frame or an installed tool skips with its reason, where it used to pass without running or fail the sample. `h2h_literature` takes the release library and the running interpreter by default, `CageHeadToHead` has one class per tool so that a missing tool skips only its own arm, and `asv.conf.json` benchmarks `main`.
- The brine pocket census reads ice flags only at water indices, and a frame with no ice counts all its liquid water as reservoir instead of returning an empty census.
- The bundled Linkcell adds the libomp runtime directory to Cargo-built Mach-O targets so they can load Conda's OpenMP library on macOS.
- The bundled Linkcell build finds the OpenMP headers and runtime in the active conda environment on macOS.
- The chemfiles name-filter example in the CLI reference runs on `input/traj/confined_water_40.xtc`, the committed three-frame confined-water trajectory with its same-stem GROMACS `.gro` topology.
- The core Nix flake uses Nixpkgs 26.05 on Intel macOS, selects OVITO and Qt test wheels for each platform, and enables optional engines when Nixpkgs provides them for the target. The legacy Python wrapper in the Nix check uses the bundled Linkcell headers. The Nix build uses patched Chemfiles for trajectory reading and links the LAMMPS plugin against an MPI-enabled LAMMPS build.
- The glibc 2.28 release build gives the extracted source to the container user and replaces the packaged readcon checkout before pinning it.
- The head-to-head campaign provenance check caches Git object and commit lookups per run, and the AddressSanitizer Python launcher drops the sanitizer preload for Git subprocesses so the check completes within its time limit.
- The science tutorial check has a 600 s timeout and runs serially in AddressSanitizer builds.
- The vendored chemfiles `span.hpp` constructor omits its unused `size` parameter name under `NDEBUG` via `cmake/patches/chemfiles-0.10.4-span-unused.patch`, and `tests/ring_oracle.hpp`, `tests/test_ring_oracle.cpp` and `tests/test_chemfiles_hostile.cpp` cast signed indices to `std::size_t` or `std::ptrdiff_t`, so Clang 21 and GCC 15 builds pass with `-Dwerror=true`.
- Unwrap cluster atoms in `clump::recenterClusterCloud` along a BFS spanning tree of the neighbour list `nList` rather than Stoddard's linked-list cycle, preventing clusters spanning more than half a box edge from being split across periodic boundaries.
- VTF reads a declared atom count of any size that fits in the signed index and in the allocation, including the 201000, 330000 and 1000002 atom structures the 200000 ceiling refused. Extended XYZ keeps every property whose columns are on the atom line, including a 5000-wide SOAP vector, and reports a repeat the line does not carry. TNG XTC2 and XTC3 check every read and write against the packed length, and the Huffman decoder sorts code lengths the way upstream TNG does, so a valid BWLZH or XTC3 frame decodes and a short or unordered table fails cleanly. The run-length, LZ77, move-to-front and Burrows-Wheeler stages return an error instead of reading off their buffers, and the compressor allocates the packed block it measured. A DESRES trajectory opens from its directory or from the empty clickme.dtr inside it once the directory has the timekeys, frame files, metadata and .ddparams the DESRES reader expects; a clickme.dtr outside such a directory is refused and any other empty .dtr file is reported as empty. binpos rejects an atom count the file is too short to hold before allocating it, and a TNG particle array is sized from the decompressed block rather than from a 4096:1 ratio of the file. GAMESS refuses a log whose basis function count is negative or too large for the coefficient table it sizes, instead of allocating from it.
- Vendored Chemfiles installs its shared library when seams-core is built as a Meson subproject.
- `pixi run test` and `pixi run coverage-run` now install `pydseamslib` (`dseams` and `pydseams`) automatically when missing before running the test suite, and the Python binding installer removes its temporary build directory on exit.
- `primitive::countAllRingsFromIndex` with `removeNonSPrings` lists each ring once when a neighbour row repeats a partner, and no longer reads past an empty row. It now returns the same ring set as `primitive::ringNetwork`, which already dropped repeats.
- `seams read` exits 2 and prints `cannot read <path>` when a PDB, GRO, DCD, or `.con` path is missing, empty, a directory, or not readable, and when a type filter keeps no atoms. A file that opens and contains atoms is unchanged.
- `seams_chill_plus_graph_lammps`, `seams_chill_plus_rule`, `seams_q4_q6` and `seams_q4_q6_lammps` return nonzero and set `seams_c_error()` when an argument is invalid or the neighbour search fails, instead of letting the exception leave the C call or returning without a message.
- `seams_rings_labels` and `seams_rings_labels_n` now label every six-ring of ideal ice Ih as a hexagonal-cage face (N/2 basal, 3N/2 prismatic) on the cutoff graph of an orthorhombic box. The label pass rebuilt its neighbour rows from the cutoff CSR without the leading self entry that the cage and prism tests skip, so each atom lost one bond: 668 of the 8192 six-rings of a 4096-molecule ice Ih cell came back as plain `SEAMS_RING_HEXAGON`, and prism labels read the same short rows. Triclinic frames and the mutual graph were not affected.
- `sinp::openFrame` and `seams_system_read` now refuse chemfiles-only trajectory formats (`.pdb`, `.gro`, `.dcd`, `.xtc`, `.trr`, `.nc`, `.netcdf`, `.tng`, `.mmtf`) with `chemfiles is not in this build; <ext> input needs it` instead of falling through to the LAMMPS dump reader when built with `-Dwith_chemfiles=disabled`, and `trajectory_python` asserts that refusal in chemfiles-off builds.
- `subprojects/packagefiles/backward-cpp/backward.hpp` is the header this repository used to vendor, matching upstream backward-cpp v1.6 plus the 27 commits after it. The wrap's `patch_directory` copies that file over the v1.6 tarball, and the conda, Yggdrasil and Nix pre-seeds copy the same overlay, so those builds compile that header.
- `third_party/argum/LICENSE` is upstream argum v2.9's BSD 3-Clause License, Copyright (c) 2022, Eugene Gershnik, the file `argum.h` names. The conda recipe, the Yggdrasil build and the Nix package record that licence beside the project MIT licence. `tests/vendored_licenses.py` requires the file, that attribution, and those packaging records, and it still requires `third_party/csm/LICENSE.MD`.

## [2.14.1] - 2026-11-16

### Added

- The linux-x86_64 tarball carries LICENSE and the license texts for Eigen, argum, backward-cpp, readcon-core, readcon-db, and the GCC runtime objects in its binaries.
- The release upload now checks the linux-x86_64 tarball in fresh Ubuntu
  22.04, Rocky Linux 9, and Debian 12 containers. Each check compiles
  `docs/examples/quickstart.c` with the `pkg-config` flags for `seams` and
  runs it on an eight-molecule ice frame.

### Changed

- Linux release binaries build inside manylinux_2_28 and need glibc 2.28 or newer.
- On glibc the first library call raises the heap trim threshold to 256 MiB and the mmap threshold to 32 MiB, so the buffers one call frees are reused by the next instead of being faulted in again. The same call varied by 10 to 30 percent between runs before. The setting is process-wide; `SEAMS_MALLOC_TUNE=0` skips it, and a caller that set `MALLOC_*_` or a `glibc.malloc` tunable keeps its own values.
- Rings with symmetry codes build the atom-to-ring index on the team and no longer copy a frame whose rings all have one size before the cage and prism passes. `seams_rings_find` on 110592-molecule ice Ic takes 31.3 ms at 8 threads instead of 36.6, 4.1 times faster than 1 thread instead of 3.5, and 302 ms instead of 358 on 884736 molecules. The 1-thread times are no slower, and every label is identical to the previous build at 1, 3 and 8 threads.
- The k-nearest neighbour graph scales with OpenMP threads. linkcell 0.4.3 scatters the k-nearest mesh by bin owner, builds the graph rows and the CSR in the search's own parallel region and keeps a one-thread search on one thread; no OpenMP team is started for the call. Neighbour order is unchanged, ties included, at every thread count. On 110592-molecule ice Ic in the omp-scaling sitting of source tree 1c41a929, `seams_neighbours_knn` with four neighbours takes 40.6, 22.5, 13.0 and 7.9 ms at 1, 2, 4 and 8 threads instead of 58.2, 45.6, 37.0 and 33.2; on 884736 molecules it takes 62.5 ms at 8 threads instead of 279.8. In the same sitting OVITO takes 17.7 ms, mdapy 2.0.0 17.0 ms, freud 3.6.1 23.7 ms and pyscal3 4.1.0 103.5 ms for the same graph at 8 threads.
- The linux-x86_64 archive loads the system OpenMP runtime (`libgomp1` on Debian and Ubuntu, `libgomp` on RHEL).
- The linux-x86_64 release notes record the glibc version, OpenMP runtime, pkg-config prefix, and binding versions measured for that build.
- The pixi full-suite now fails whenever a test is skipped, so a passing
  run confirms that the required analyses and documentation checks all ran.

  `-Dwith_lammps=enabled` now requires the LAMMPS class headers needed for
  `compute dseams`; Meson errors unless `lammps_src_include` points to
  matching sources.

### Fixed

- A ThreadSanitizer build gives plumed, gmx and lmp the unsanitized plugin, because those hosts cannot map `libclang_rt.tsan`. Interpreter shims map that runtime before they dlopen `libseams`.
- A ThreadSanitizer death fails the TSan C API suite. The suite runs with `exitcode=0` so that the libgomp barrier races do not fail it, and that was also the exit status of a FATAL, a CHECK failure or a deadly signal, in the suite and in each `capi_cpp_ref` it starts, so a crashed reference still left "capi suite ok". `abort_on_error=1` makes such a death SIGABRT, and `tests/capi_tsan_gate.py` passes the suite only on exit 0, a "capi suite ok" line, and no ThreadSanitizer output but data races among the main thread and the libgomp workers it started.
- An unbound 8-thread team no longer stalls when another thread is runnable. When the team fills the mask on an otherwise idle machine, workers take one allowed cpu each unless `OMP_PROC_BIND` is already set, and linkcell's pool keeps that cpu list instead of inheriting the caller's pin. With only `OMP_NUM_THREADS=8`, neighbours and q6 on 110592-molecule ice Ic take 2.4 ms each in one fresh process, ahead of the 13.0 ms (OVITO q6) and 17.0 ms (mdapy k-nearest graph) rival times.
- C API fuzzers built with `b_sanitize=thread` link `-fsanitize=thread,fuzzer` and the shared thread runtime.
- Library calls cope better when other processes keep the cores busy. Placement reads the threads other processes have runnable: beside a few it narrows the team to the free cpus and leaves it unplaced, and beside half the mask or more it leaves the team to the scheduler and runs the cutoff list, cutoff q_l, CHILL+ and the shell match as stages whose chunks linkcell's pool claims, so no stage waits for a worker the scheduler has parked. A lone team narrower than the mask is not pinned. Linkcell's pool keeps the requested width when the OpenMP team is narrowed, the k-nearest graph passes are handed out in parts, a full-width fork that waits out a time slice halves the team at once, and the frame calls of the R and Julia fronts narrow as the C API does. Beside an 8-thread spinner on 8 cores, the 884736-molecule k-nearest graph takes 114 ms bound and 110 ms unbound instead of 345 and 365 (OVITO 209 and 207), and on 110592 molecules 20.0 ms bound and 19.1 ms unbound instead of 54.5 and 59.1 (OVITO 28.2 and 28.3). q6 on 110592 molecules takes 12.2 ms bound and 11.1 ms unbound (OVITO 23.6 and 23.2).
- Malformed MOL2 and mmCIF files that chemfiles refuses now report a read error through the C API and every language binding instead of returning a frame with zero atoms.
- Replaying the video tapes compares the replayed output, the seams census and the rest of the run with recorded.txt, and no longer treats a LAMMPS warning or its docs URL as part of that result.
- Ring and cage search diagnostics stay on the calling thread. Concurrent searches no longer share the process-global profile, phase and split records, and an OpenMP team copies the calling thread's flags when it starts.
- Source archives now include every subproject, the patched chemfiles
  source, and pinned tutorial inputs, so users can build and test in
  offline environments.
- The 2.14 release-notes page title names 2.14.1 instead of 2.14.0.
- The cage invariance fuzzer sizes its trial pool to the CPUs the process may run on.
- The default pixi environment installs OpenMM on macOS, so the OpenMM engine page and the engine walkthrough run it there. The two scripts load `e2e_common` by file. `engines/openmm` on `sys.path` imported as an empty package and hid the missing module until `import openmm.app` failed.
- The docs publish job drew every molecule still twice at 4096 px and 256 samples, so Publish the book sat on the runner for hours. The delivered pictures are 2048 px, and a denoised 64-sample frame at that size matches the old stills. The job now stops if it runs for more than two hours.
- The docs workflow check reads `contents: write` from the build-deploy job and stops at the next job.
- The documentation build rewrites sitemap entries to lowercase extensionless routes after the link and metadata pass, and video end cards no longer include publication-status text.
- The four-process placement check runs on a four-cpu mask. Each process keeps one cpu, and a sample counts that cpu. A lone process still has to show two cpus in the same sample.
- The fused k-nearest graph and linkcell's stage runner are used when that library provides `lc_knearest_csr` and `lc_team_run`. A linkcell 0.4.2 build keeps the in-tree graph and the OpenMP stages.
- The in-situ reporter returns the five-item descriptor tuple required by OpenMM 8.0.
- The k-nearest degree scan starts after the linkcell pool joins, so it no longer reads a row while that row is still being stored.
- The release recipe enables the .con reader when `SEAMS_WITH_READCON=enabled`. A checkout that already contains the readcon wrap leaves the reader off, as does the conda-forge archive.
- The sH cell header snippet compiles with the C compiler the build was configured with, and without the suite's library path, so the loader opens the libc that compiler linked.
- The sanitizer suite does not preload libasan into the test harness. Interpreter wrappers and the cargo test runner map it for the process that hosts libseams. Host shells, compilers, and `mpirun` do not inherit it. `pin_host` exports the runtime only to its MPI ranks, turns off Open MPI's memory patcher for that launch, and turns leak detection off for those ranks. Open MPI and PMIx keep allocations until the rank exits, and those frames are not added to the suppression list.
- The science tutorial check keeps a 180 s timeout, and allows 900 s when `b_sanitize` is set. Alone under AddressSanitizer the tutorial takes about 24 s; in the full sanitizer suite it shares the cores and takes more than 180 s.
- The science tutorials and the science snippet pages run the Julia and R tutorials from the bindings they moved to. With `julia` on PATH, the Julia leg runs `examples/science_tutorials.jl` of the developed Dseams.jl against this build's libseams; with `Rscript`, the R leg runs the `examples/science_tutorials.R` that the installed dseams package carries. They ran `docs/examples/science_tutorials.jl`, `science_tutorials.R` and `science_r.c`, which left with the bindings, and failed wherever Julia or R was installed. A missing Dseams.jl or dseams fails the tutorial and names the binding.
- The serial LAMMPS hook calls `lammps_mpi_finalize` after `lammps_close`, which frees the ReadData and Run commands the stub would otherwise leave allocated. The MPI build still calls `MPI_Finalize`.
- Worker placement now stays inside the host mask and is undone when the call returns. `SEAMS_PIN=0` leaves placement to the host. `OMP_PROC_BIND`, `OMP_PLACES`, `GOMP_CPU_AFFINITY`, `KMP_AFFINITY`, and a caller already bound to one cpu are left as the host set them. Several copies of the program share the mask in disjoint slices instead of all pinning worker i to cpu i.
- `chill::cutoffSolid` calls `seams::ylm::ylmAdd8` only when `SEAMS_YLM_AVX512` is set. That function is built only on x86-64. The call used to stay in the binary at -O0 on every other machine, and a debug macOS arm64 link failed with the symbol undefined. `ylm_add8_o0` compiles that file at -O0 without the flag and rejects an undefined `ylmAdd8`.
- `pin_host` is registered on Linux only. It reads cpu masks with `sched_getaffinity` and the proc filesystem, and the placement it checks exists only on Linux. On macOS it stopped at the missing `libyodaLib.so`, and it could not have passed with the dylib either.
- `scripts/sanitize_thread.sh` links with the host `ld`. The conda `ld` took `libdl.so.2` from the conda sysroot and libc from the host, so meson rejected `-fsanitize=thread`. `scripts/build_tsan_openmp.sh` builds Archer from the LLVM release that matches clang. A libomp from an older release left `__kmpc_dispatch_deinit` undefined when the tests loaded it.
- `seams.pc` and the other pkg-config files in the Linux tarball use `prefix=${pcfiledir}/../..`, so the link line follows wherever the tarball is unpacked.
- `seams_system_read` in the Linux tarball reads .con files, because the release build turns the readcon reader on.
- d-SEAMS builds against an installed chemfiles 0.10.4 or a later 0.10 release, including the copy in Chemfiles_jll. The build finds it through `-Dchemfiles_dir`, pkg-config or the CMake package. A cross build with `-Dwith_chemfiles=auto` that finds no chemfiles stops with an error that lists the places it searched, and never builds a copy for the build machine. The option `-Duse_vendored_chemfiles` takes `auto`, `enabled` or `disabled`. CMake builds take `SEAMS_CHEMFILES_DIR` and `SEAMS_USE_VENDORED_CHEMFILES`. With an installed chemfiles 0.10.4, d-SEAMS refuses a MOL2 file with no counts line and an mmCIF file with no `label_entity_id` column and an unset `label_seq_id`. Each gives a message where it used to crash.

## [2.14.0] - 2026-11-15

### Added

- A CI job compiles the library sources PydSEAMSlib and dseams-r build under Clang 22 with `-Wsign-conversion -Wunneeded-internal-declaration -Werror`, once without OpenMP or any optional backend and once with them, and builds those libraries with `-Dwerror=true`. The compiler-warnings workflow also runs on `release/**` branches.
- A Reproduce the paper catalog lists each seams-core figure and table with the command, input frame and printed numbers. Small analyses run by default, while `-Dpaper_full=true` enables the full set. Each head-to-head names its result table.
- A linux-64 pixi environment, `cycles`, holds Python 3.13 and `bpy` 5.3 for the Cycles molecule stills. `pixi install -e cycles` is enough: the molecule renderer finds that interpreter without `MOLECULES_BPY`. A missing `bpy` interpreter is reported instead of silently substituting another renderer. The environment adds lock entries and leaves the default environment's solve alone.
- A nucleation-pathway census reports primitive rings by size, both CHILL+ rules, Lechner-Dellago q6-bar, and diamond symmetry labels on every frame.
  The CHILL+ staggered and eclipsed edges are unchanged.
  Largest-cluster size and the Ic/Ih fraction are recorded for each definition.
  `nucleation-pathway` writes the table. `input/nucleation/regenerate.py` rebuilds the short mW quenches outside the work tree.
- A running molecular dynamics calculation can call the in-situ engine on
  each frame it chooses.
  The engine reports the primitive ring census.
  It also reports the published common neighbour ice labeling (CHILL)
  labels.
  The cage flags cover hexagonal and double-diamond cages.
  LAMMPS, GROMACS, OpenMM, i-PI, and the Atomic Simulation Environment
  attach through optional adapters.
  -Dplumed=enabled now errors. Live analysis does not use PLUMED.
- A test run now fails `source_tree_untracked_check` when the run leaves an untracked, non-ignored file in the source tree that was not there when `source_tree_untracked_snapshot` ran before the other tests. Each test run keeps its own snapshot, so concurrent runs on one build directory cannot mask each other's artifacts, and a check without a snapshot from the same run fails. `source_tree_untracked_parallel` reproduces two such runs. The run is found from `/proc`, or from `ps` where `/proc` is missing or cannot read a process; when neither can, both tests fail with a message.
- A top-level Comparisons page links the OVITO FindRings, freud, SQQ, and PLUMED head-to-head results already recorded in this book.
- Add `pydseams.TrajectorySequence`, a multi-frame trajectory container opened with `pydseams.open_trajectory()`, with lazy streaming, `len`, negative indexing, slicing, unwrapping, and the MSD, hydrogen-bond, and reorientation accumulators. `pydseams.Trajectory` stays an alias of the single-frame `pydseams.Frame` throughout 2.14.x, so `Trajectory is Frame` still holds; a future major version may rebind `Trajectory` to the sequence class.
- Add `seams_rings_chordless`, which lists every chordless cycle of one size (3 to 12) in a neighbour graph as sorted canonical rows, the same for any thread count, with per-atom counts. It meets two induced half-paths in the middle, and the six-ring census in `bench/ring_ice.c` now calls it: 3.1 ms instead of 20.6 ms on 4096 mW molecules, one thread.
- Add a pinned head-to-head of cutoff neighbours, q4, q6, diamond, rings and local symmetry against mdapy, pyscal3, vesin, IRA and SQQ.
- Add optional IRA, SOFI and spglib symmetry reports for ice shells, hydrate cages and rings.
- Add periodic trajectory unwrapping (including triclinic and deforming NPT cells), per-molecule water orientation and charge-weighted dipole vectors, axis-projected `P1` and `P2` order parameters, and streaming multi-origin accumulators for axial and lateral MSD (`seams_msd`), intermittent and continuous hydrogen-bond lifetimes (`seams_hbond_tcf`), and dipole reorientation `C1` and `C2` (`seams_reorient`) across C++, `include/seams.h`, `include/seams.hpp`, and Python.
- Add pinned head-to-heads of 5^12 cages against ClavisCage TRACE and of q4, q6 and coordination against PLUMED.
- Added `seams_system_set_hydrogen_frame` and `seams_directed_hbonds` so a frame can be built from a heavy-atom cloud plus a separate hydrogen cloud, with per-atom types and molecule ids, and so directed donor-hydrogen-acceptor edges can be counted for one donor type set and one acceptor type set. The angle is acceptor-first (0 degrees is linear). The same calls are on the C++ wrapper, `seams_frame_from_hydrogen_cloud`, and `seams_frame_directed_hbonds`.
- Added a stable per-frame hydrogen-bond edge export to the C API (`seams_hbond_edges`) and `libseams_lang` (`seams_frame_hbond_edges`), including deterministic row ordering by `(donor, acceptor, hydrogen)` and optional hydrogen/geometry fields, and added `seams_quenched_analysis`, a callback-driven raw-vs-quenched frame analysis entry point that runs CHILL+, primitive ring counts, and H-bond analysis on callback-returned coordinates, then reports per-frame H-bond edge, ring-count, and classification deltas.
- All twenty recordings embed their Odysee claims. The cages transcript adds the ice Ih hexagonal-cage census and the cubic double-diamond census, and keeps the clathrate lines. The brine transcript again includes the three-frame front beside the nacl census. The GROMACS `overhead_s` timer is machine-dependent.
- An `unsigned-char` CI job builds every target on x86_64 Linux with `-funsigned-char` and runs the suite on it, so code that reads a plain `char` as signed fails without an aarch64 runner.
- C API: `seams_last_error_message`, `seams_system_natoms`, `seams_neighbours_nrows`, `seams_rings_nrings`, and the length-checked `seams_chill_plus_n`, `seams_q4q6_n`, `seams_rings_labels_n`, and `seams_rings_histogram_n`. Every public declaration in `seams.h` now has a Doxygen block with parameters, ownership, thread safety, and an example.
- C API: `seams_system_set_positions` overwrites the coordinates, and optionally the cell, of a stored frame, and `seams_system_box`, `seams_system_positions`, `seams_system_types`, and `seams_system_ids` copy the stored frame back out through a const handle. `seams_system_set_atoms` reuses the storage of the frame it replaces, and keeps the id index when the ids are 1 to n, so loading 110592 atoms costs about the same as building the frame in C++.
- CI builds each engine plugin against the conda-forge engine and runs its `engines-e2e` tests, with LAMMPS on one and two ranks; a skip fails the job.
  The PLUMED checks take the `libplumedKernel.so` beside `plumed` when `PLUMED_KERNEL` is unset, and `gromacs_plumed_e2e` reads the action log from `PLUMED.OUT` under GROMACS 2025 and later.
  C and Fortran snippets link against the patched chemfiles meson builds when the system one is rejected.
- Direct-coexistence mW growth is scored on basal and secondary-prism slabs of 8064 molecules at 1 bar.
  The 2015 CHILL+ thresholds are unchanged.
- Each OpenMP thread owns a block of the linkcell weighted cell cut and writes the neighbour rows of those cells. The halo is painted in that owned walk.
- Each engine runs for 200 steps on ice and liquid (mW in LAMMPS and in LAMMPS with `fix plumed`, TIP4P/Ice in GROMACS, in `gmx mdrun -plumed` and in OpenMM), dumps the coordinates d-SEAMS classified with their labels, and requires `seams chill-plus` to give the same label to every site of every frame. The reproducibility recipe writes the measurements to `data/engines-e2e.csv`.
- Each language front reports rings, cages, signature cages and symmetry, and every binding exercises those calls.
- Every target also builds under GCC 15 in release mode with `-Dwerror=true`, and a `gcc15-all` CI job next to `clang21-all` builds that configuration and runs the suite on it.
- Every target, tests, benchmarks, bindings, engines and subproject examples included, builds under Clang 21 with `-Dwerror=true`, and a CI job builds that configuration and runs the suite on it.
- Fortran callers use a `seams` module of derived types with final procedures, allocatable results, and an optional `stat`/`errmsg` pair (d-SEAMS/dseams-fortran), and Lua callers get a Fennel module, a rockspec, and LDoc comments (d-SEAMS/yodaStruct). The numbers match the existing tests.
- Julia, R, and C++ call the analyses `seams.h` now exports. Julia uses `ccall` on `libseams`. R keeps the `libseams_lang` frame API and adds a C shim. `seams.hpp` is a header-only RAII wrapper whose exceptions carry `seams_handle_error`.
- Library calls narrow their OpenMP team when other processes hold the cores. Beside an idle resident 8-thread OpenMP team in its default wait, 8-thread CHILL+ on 110592-molecule ice Ic took 74 ms and now takes 7 ms, and the shell match went from 76 to 9 ms, with idle-machine times unchanged. `SEAMS_FAIR_WIDTH=0` keeps the requested width.
- Live analysis for LAMMPS, GROMACS, and OpenMM calls the library.
  The LAMMPS plugin and the in-tree package share one fix.
  GROMACS uses a module inside mdrun.
  OpenMM uses a reporter.
  Chemfiles reads the saved trajectory.
- Local q4 and q6 on the cutoff shell use the solid-harmonic kernel from `seams steinhardt`, `seams_q4_q6`, and the Python, R, and Julia `q4_q6` fronts.
- Meson builds `compute dseams` as `dseamsplugin.so` for LAMMPS `plugin load` when the LAMMPS class headers are installed. The compute takes `cutoff`, `graph cutoff|mutual` and `rule published|ovito`, and logs its call count and seconds per call when LAMMPS deletes it.
- Meson options `-Dwith_blas`, `-Dwith_readcon`, and `-Dsystem_libseams`. The last builds only the `dseams` module against an installed `libseams`.
- One sitting pairs ice Ic at 884736 molecules with freud, mdapy, vesin, OVITO PTM and CHILL+, and rings-statistics-matter, at 1, 2, 4 and 8 threads. The detail column records agreement on that frame. The rings row is the cutoff list and ring search together; the ringNetwork-only row isolates the ring kernel.
- One sitting retimes neighbours, q4, q6, CHILL+, rings, symmetry and hydrate cages at 110592 and 884736 molecules on one thread and on eight. The measured lines are published with the comparison results.
- OpenMM, rings, and cages each have a recording beside the rings and cages recording.
- Orthorhombic frames are cut by linkcell's weighted recursive coordinate bisection of the cell grid. The halo is the stencil painted while walking the cells a rank owns, and the same cut is reused on the next frame of that size. Neighbour rows, CHILL+, q6 and primitive rings keep their scratch across that repeat, and the ring search answers a length-2 shortcut that passes below the source.
- Primitive rings are the Franzblau shortest-path census. OVITO FindRings is a subset: K2,3 has three chordless 4-rings and FindRings reports two, and every ring on the 864-atom interface frame at 3.5 Å is primitive.
- Python, Julia, Rust and Fortran call the C API. Python reads NumPy arrays in place and accepts ASE and MDAnalysis frames. Julia uses ccall. Rust splits the raw FFI from the safe crate. Fortran binds the same symbols with iso_c_binding.
- Saved trajectories other than CON are read with chemfiles, including xyz, a LAMMPS dump, gro, pdb, dcd, xtc and Amber NetCDF. A selection expression names water oxygen and hydrogen. The dependency is optional and on by default.
- TIP4P/2005 ring updates at 0.01, 0.1 and 1 ps stay inside the hop ball and match a full search. The strict seeded graph is 8.3, 3.3 and 2.6 times a rebuild.
- The 884736-molecule sitting adds pyscal3 neighbours and q6, PLUMED q6 with PLUMED_NUM_THREADS set to the row width, and OVITO coordination. Those rows agree with d-SEAMS on the same ice Ic frame. scripts/plot_sitting_large_time.py draws time against threads and does not store the PDF.
- The Lua binding (d-SEAMS/yodaStruct) finds the Lua 5.4 module through the `lua` pkg-config name that conda-forge and Homebrew use, builds `dseams_ffi.lua` by default, and fetches the Fennel 1.5.3 compiler with a checked sha256 when none is installed.
- The PLUMED SEAMS collective variable reports q6, the CHILL+ ice fraction and the six-ring fraction, and a restraint can bias q6.
- The PLUMED `SEAMS` action takes `MODE=all|q6|q6bar` and `DUMP=file`. `MODE=q6` and `MODE=q6bar` compute only the mean local q6 or the mean q6-bar, without CHILL+ or the ring search. `DUMP` appends the coordinates handed to d-SEAMS and the per-atom value, plus the CHILL+ label under `MODE=all`.
- The PLUMED q6 comparison runs `Q6`, `LOCAL_AVERAGE` and `LOCAL_Q6` beside d-SEAMS `q6` and `q6bar` through `SEAMS` in `plumed driver` on the same mW ice/liquid frames at 4096 and 110592 molecules, serial and with 8 threads, and records per-atom agreement and seconds per frame. The asv benchmark times the same decks.
- The Python Frame reference runs `read`, `steinhardt`, `ring_census`, `rdf_2d`, `monolayer_rings`, `find_prisms`, `to_ase`, and `to_solvis` on ice Ih and shows each result.
- The R package `dseams` (d-SEAMS/dseams-r) builds as a self-contained source package that carries its own copy of the engine, or links an installed `libseams_lang` through `SEAMS_LIBDIR` and `SEAMS_INCLUDE`. The Julia package `Dseams` (d-SEAMS/Dseams.jl) takes its engine from `libseams_jll`, or from the `libseams_lang` that `SEAMS_LANG_LIB` or `Dseams.set_library!` names. `packaging/yggdrasil/L/libseams` in this repository is the Yggdrasil recipe for `libseams_jll`.
- The Rust bindings are the crates `dseams-sys` and `dseams` (library names `seams_sys` and `seams`), built from the sources in d-SEAMS/dseams-rs. `dseams-sys` compiles a bundled C API by default and links an installed `libseams` with the `system` feature. The Fortran module is available as the fpm Git dependency `dseams` from d-SEAMS/dseams-fortran. The Lua 5.1 to 5.4 and LuaJIT source is available from d-SEAMS/yodaStruct and provides `require("dseams")`.
- The Rust, Fortran, and Python ctypes bindings call the analyses `seams.h` now exports, including frame reading, CHILL, Steinhardt parameters, cages, neighbour lists, the RDF, hydrogen bonds, density, the fingerprint, prisms, and the monolayer.
- The binding-overhead session times each language wrapper of read, k-nearest neighbours, q6 with q6bar, CHILL, and primitive rings on ice Ih, and records the median and interquartile range.
- The docs build writes a description, a social card, and JSON-LD on each page, plus sitemap dates, robots.txt, a 404 page, a Markdown file beside each HTML page, and llms-full.txt.
- The documentation landing page names the d-SEAMS 2.0 paper, Incremental ring and cage algorithms for ice structure analysis, by Rohit Goswami, Amrita Goswami, Ruhila Goswami, and Jayant K. Singh, and cites the 2020 JCIM paper for the software.
- The ice label is the residual of the seventeen-atom shell after the optimal rotation and scale. The shell is the four bonded neighbours and each of their bonded neighbours.
- The ice label takes an eclipsed-cosine cutoff, and cage, ring and shell naming runs in parallel.
- The installed C library reads frames from arrays and files. Callers can build neighbour lists and primitive rings, evaluate q3, q4, q6, and q6-bar, and run CHILL, CHILL+, cages, the shell classifier, and the brine front. `seams.pc` and `seams-config.cmake` ship with the library, and `examples/c` builds against that install.
- The mW front speed was measured again under the other readings of L and tau, under Lechner-Dellago q6, on the three faces, and at a 5 fs step.
  The one-front speed is a quarter of Espinosa et al. Table I at both 240 K and 260 K, and it matches the primary-prism markers in Shi et al., J. Chem. Phys. 162, 054714 (2025), Figure 3.
  Equation 2 is unchanged.
- The mW one-front speed was measured on the basal, primary-prism and secondary-prism faces from 220 K to 265 K.
  A Wilson-Frenkel curve is fit to the count-slope estimator on each face.
- The manual has a Use with AI assistants page. skills/d-seams/SKILL.md tells an agent how to install the engine and call it, and llms.txt links the Markdown twin of each page.
- The rings recording uses the 250-oxygen exampleTraj census and the ice Ih six-ring count. The Rust recording prints the ice Ih census. The GROMACS recording runs gmx-seams after gmx mdrun. Only published Odysee claims appear in the gallery. End cards invite questions, issues, discussions and pull requests. The Python pages show dseams.Frame next to pydseams.
- The secondary-prism speed is reported under equation 2 and under the solid-count slope, on the 4000-molecule cell.
  The 2015 CHILL+ thresholds are unchanged.
- The source build installs `libyodaLib`, `libseams`, `libseams_lang`, the `seams` CLI, headers, pkg-config metadata, and CMake metadata. PyPI provides the `pydseamslib` 2.14.0 wheels from d-SEAMS/PydSEAMSlib.
- The videos gallery and the README link the d-SEAMS Odysee channel.
- `-Dcapi_fuzz_coverage=true` instruments this project's code for libFuzzer under clang, so the fuzzers see coverage inside `libseams` and not only in the harness. Subprojects stay uninstrumented, so their examples link without a sanitizer runtime; with sanitizers or coverage on, clang links the shared libraries with `-z undefs` and leaves the runtime's symbols to the executable.
- `-Dcapi_sanitize=address,undefined` builds the C API suite under ASan and UBSan at once, and every UBSan build also checks float-to-int overflow, which GCC leaves out of `-fsanitize=undefined`.
- `-Dlammps_src_include=DIR` builds `compute dseams` against conda-forge LAMMPS, which installs `library.h` without the class headers. `scripts/fetch_lammps_headers.sh DEST` checks out `src` of the release that `lmp` reports and prints the directory.
- `DseamsReporter` writes its `dump` argument: each report appends a LAMMPS dump frame of the classified sites with their CHILL+ labels. `seconds` and `calls` time the reports. Callers that passed a placeholder name now pass nothing.
- `Frame.cages_by_signature` takes `edge`, and Lua `dseams.cages_by_signature` reads `edge` from its options table. Both call the same window as `--cage-edge`: empty keeps `2.65,3.15`, and `none` leaves the cage bound to the face census. The C entry for the libseams path is `seams_signature_cages_edge`. `seams_frame_signature_vertices_edge` returns the vertices of that window.
- `bench/capi_thread_scale.txt` records `capi_thread_scale` on a release build. At 8 threads the cutoff-list build is about 60% of `seams_ql_cutoff` and 74% of `seams_cutoff_csr`, and the serial point-cloud conversion about 15% and 18%.
- `bench_rings_h2h` times primitive rings against OVITO FindRings with the cutoff graph outside the timer. A small-graph test checks that census against a brute-force cycle list.
- `capi_abi_2_13` holds `libseams_lang`, the C interface of the 2.13.0 release (`seams_lang.h`), to that release's ABI: it compares a debug build of the library with the libabigail corpus in `scripts/abi_2.13.0_seams_lang.abi`, passes functions added since, and fails on a removed function or a changed signature. `capi_abi_2_13_selftest` edits copies of the corpus to prove both failures are caught. The `capi-abi` CI job runs both. Without `abidiff` they are skipped.
- `capi_abi` compares libseams type by type with the 2.14.0 ABI 1 corpus through libabigail's `abidiff` when it is installed, and passes only added functions. The `abi` pixi environment provides `abidiff`, and the `capi-abi` CI job uses it. Without `abidiff`, or with one too old to read the corpus, that step is skipped.
- `capi_docs_complete` fails when a function in `tests/capi_symbols.txt` lacks a `seams.h` doc comment with a brief, every parameter, the return codes, thread safety, and ownership for pointer arguments, or when its C API page section is missing or differs from that comment. `capi_docs_selftest` removes each of those pieces from a copy of the header or page and requires the check to report it.
- `capi_installed_examples` installs libseams into a staging directory and builds the six family examples in `docs/examples/c` out of tree against it, once with the flags from `pkg-config seams` and once through `find_package(seams)` with the new `docs/examples/c/CMakeLists.txt`, both as C11 with `-Wall -Wextra -Wpedantic -Werror`. Every binary must load the installed `libseams.so` and pass its own checks.
- `capi_reload_fuzzer` drives `seams_system_set_atoms`, `seams_system_set_positions` and `seams_system_stage_positions` with random atom counts, NULL pointers, wrong lengths, NaN and infinite values in both reload modes, and reads the frame back after every call. Under clang the libFuzzer harnesses are built with `-fsanitize=fuzzer` and the `capi_sanitize` sanitizer.
- `capi_thread_scale` runs `seams_cutoff_csr` and `seams_ql_cutoff` at 1, 2, 4 and 8 OpenMP threads on 110592-molecule ice Ic, requires every width to return the one-thread bytes, and logs the per-stage times.
- `docs/examples/c/` holds one short C program per C API family: neighbours, rings, CHILL+, q4 and q6, cages, and errors. Each checks its own results on the in-tree ice Ih fixture, and `capi_example_<family>` compiles it as C11 with `-Wall -Wextra -Wpedantic -Werror` and runs it. The C API page includes all six.
- `interface_order wc` reports a Willard-Chandler width on the crystal center of mass.
  `input/interface/campaign.py` grows the shipped mW slab at several temperatures and seeds.
  The 2015 CHILL+ thresholds are unchanged.
- `interface_order` compares the Nguyen and Molinero 2015 CHILL+ rule with the OVITO 3.17.2 rule on one frame or a short trajectory.
  The thresholds are unchanged.
  A square, pentagonal or hexagonal nanotube is labeled by its prism blocks, and a honeycomb sheet by its polygon or bilayer rings.
- `pydseams` in `pydseamslib` 2.14.0 has the documented Frame handle.
  `pydseams.read`, `from_ase`, `to_ase`, `to_solvis`, `chill_plus`, `cages`,
  `cages_by_signature`, `steinhardt`, `rdf_2d`, `monolayer_rings`,
  `find_prisms`, and `pydseams.band.ring_census` call `libseams_lang`.
  The tutorials keep those calls.
- `require("dseams")` is a Lua 5.4 and LuaJIT module over `seams.h`, with userdata handles and a Fennel wrapper on the same module. Reading, CHILL, Steinhardt parameters, cages, neighbour lists, the RDF, hydrogen bonds, density, the fingerprint, prisms, and the monolayer call that header.
- `seams chill` and `seams chill-plus` take `--per-atom FILE` and append a LAMMPS dump frame with a `label` column, the CHILL or CHILL+ class of each site. Workers under `--jobs` append whole frames.
- `seams_c_last_stages` returns the wall seconds of the last `seams_cutoff_csr` or `seams_ql_cutoff` call on the calling thread, split into point-cloud conversion, cutoff-list build, q_l and copy-out.
- `seams_frame_chordless` lists the chordless cycles of one size on a `libseams_lang` frame, with the same rows as `seams_rings_chordless` on that frame. `seams.hpp` returns them from `Neighbours::chordless` and `rings_chordless`.
- codemeta.json records the release beside CITATION.cff, and context7.json names the documentation folders an index should read.
- science::layersOf bins published CHILL+, the shell label and q6 along the interface normal. science::criticalSize is the mean size of the band around the smallest largest cluster. That number is an upper bound when the minimum falls in the first two frames. It is not a committor.
- seams rings prints the primitive-ring census by size. seams prisms counts perfect and imperfect prisms of size 3 to 6. seams cluster prints the largest domain, the subset, and whether it percolates.
- seams.h is ABI 1. A frame carries an orthorhombic or triclinic cell, and the library returns neighbours, both CHILL+ rules, q4 and q6, primitive rings, and ring symmetry labels.
- seams_frame_q4_q6_chill and the Python wrapper write q4, q6, q4-bar and q6-bar together with the published CHILL+ labels.

### Changed

- A cold cage frame searches six-rings only, and the six triplet walks of the equatorial check share one read of each atom's ring row.
- A dense frame mixes each repeated neighbour-color signature once, instead of once per vertex.
- A dense neighbourhood counts repeated colors instead of sorting every neighbour list. The frame key is unchanged.
- A dense ring census counts size-5 rings on the first shell's own bit rows, and size-7 arms that share a far vertex are kept or dropped together. That census uses the team below the sparse cutoff.
- A dense ring search builds each thread's adjacency bits once, instead of once per atom.
- A dense size-7 ring drops an arm that already fails on its own, and the frame takes that walk as soon as a vertex has two shortest paths.
- A fingerprint and a per-atom ring count tally rings while searching and do not keep the list. `seams fingerprint --by-atom` reads those per-atom counts.
- A five-ring census walks only the arms that belong to one of the two vertices, skipping the arms they share.
- A five-ring census walks the shorter of the two exclusive arm sets.
- A four-ring census counts non-adjacent arms from the shell bit rows.
- A frame whose shell is three words wide counts five-rings from that fixed width.
- A large sparse census counts rings from the parent at the previous level instead of copying every shortest path.
- A neighbourhood of fewer than 400 vertices counts a wide color palette instead of sorting each neighbour list.
- A neighbourhood row longer than 16 stays in visit order, because that ball does not repeat.
- A regular frame's first color round is the root, its neighbours, and the rest.
- A repeated neighbourhood builds its bond list once, the first time that ball is seen.
- A repeated small neighbourhood is recognised from one flat neighbour list, without rebuilding a graph for every atom. A team of threads keeps the direct row walk.
- A ring census adds up its seven-rings and publishes one total per atom, instead of one atomic increment per ring.
- A ring census counts each size into a per-thread bin and adds the bins after the search, so a dense frame no longer updates one shared counter for every ring.
- A six-ring census drops arm pairs that share a second-shell vertex, or whose second-shell vertices are adjacent, before walking them.
- A small ball mixes a wide palette from the colors that occur, in palette order.
- A sparse ring census keeps one scratch list per thread instead of one empty list per atom. A dense frame still keeps a list per source.
- A threaded cutoff neighbour list on an orthorhombic cell uses the scaling cell list instead of linkcell's buffered walk. The rows stay the same sorted cutoff set, so the ring search matches the one-thread list.
- A two-word shell counts seven-rings by testing each neighbour of the far vertex in place.
- A type-1 crystal is read once; the default oxygen choice no longer parses that frame twice.
- An empty Steinhardt shell is 0. The harmonic row stays zero and is not divided by the neighbour count, so freud and pyscal3 store NaN for that same atom. A NaN switch is not added: it would enter every mean and every CHILL+ label, and a neighbour count of zero already names the shell.
- C API: `seams_system_set_atoms` and `seams_system_set_positions` check the coordinates with a vector scan that runs from the end of the input, so the write pass that follows finds the start of it still in cache. A default reload in a trajectory loop costs 2 to 5% more than writing the coordinates into the C++ frame directly at 4096 and 110592 molecules, against 13 to 15% before, and about 12% at 884736.
- C API: `seams_system_stage_positions` makes `seams_system_set_positions` check and write the coordinates in one pass, into a second set of per-atom records that it swaps in only when every value is finite, at about 72 bytes per atom. By default a reload checks every coordinate first and writes in place, with no extra memory; either way a failed reload keeps the old frame.
- CHILL, CHILL+, the shell match, rings, prisms and the 2D RDF use the OpenMP team for more of their work. The kNN graph rows, the shell-match cell sorts, the ring-pool merge and the prism ring index run on the team, and the 2D RDF bins its cells inside the pair-loop region. `test_thread_invariance` checks that every result is identical at 1, 2, 4 and 8 threads.
- Cutoff neighbour lists (`neighListPair`, `halfNeighList`, `SkinNeighborList`, and `neighListO` / `getNewNeighbourListByIndex` below 2048 atoms) come from linkcell's `lc_pairs_within` with cells of about 20 atoms, and vesin is the fallback. `halfNeighList` on 8192 atoms at water density with a 3.5 Å cutoff goes from 8.9 to 4.7 ms on one thread and 4.0 ms on eight. The first linkcell cutoff list keeps freed pages on the heap for the rest of the process (`M_TRIM_THRESHOLD`, `M_MMAP_THRESHOLD`).
- Documented seams lines that named FILE, dump.lammpstrj, or water.lammpstrj keep that template and gain a twin on input/traj/il_tiny.lammpstrj or ice1h.lammpstrj. The suite runs every twin, including the ionic-liquid commands and the chill line that exits 2.
- Each bonded neighbourhood is color-refined once, and the hop walk reuses one stamp instead of a fresh map.
- Each function section of the C API page now carries its full `seams.h` documentation: purpose, every parameter, return codes, ownership, thread safety, and the header example. `docs/capi_docs.py --write` rewrites those sections from the header, and `docs/render_c_api.py` uses the same renderer. Every function that takes or returns a pointer now says in `seams.h` who owns each argument and how long the library holds it.
- Every Python block in the docs runs in the suite, and a printed value is asserted. seams commands that name a frame in the tree run as well, and a quoted count in the following paragraph has to appear in the output.
- Every public symbol of the C headers and C++ language header is listed in the reference pages with its parameters, return value, ownership and error behavior. The reference is rejected when a public symbol is missing or a listed symbol is absent from the header. Each binding repository checks its own language likewise.
- Hydrogen atoms are indexed by molecule once, so a hydrogen bond no longer scans the hydrogen cloud for every oxygen.
- Interior cells of the one-thread orthorhombic cutoff skip the periodic-shift branches. A parallel ring search writes each neighbour row, already sorted, into one array, so the walk after the cell list matches the walk after linkcell.
- MPI ring analyses can reduce ring counts and per-atom ring types with `seams::domain::reduceRings`, which keeps each rank on its own domain and sends only owned atoms to the root instead of gathering every ring on every rank.
- Neighbour, order-parameter, ring and shell calls keep one worker pool and leave the OpenMP team running between a Rayon search and the next region. A per-atom walk runs on the team the caller asked for, whatever the frame size. Ring sources still take one thread per eighty sources. The one-thread and several-thread results match.
- Neighbour-list q3 uses the one-bond kernel. The eight-bond batch stays on degrees 4 and 6.
- Neighbours, CHILL, CHILL+, rings and cages can keep water oxygens by atom type or by molecule, and leave ions out of that graph.
  `seams --mol water` uses the atom that appears once in a multi-atom molecule.
  `seams --mol 1,5-12` keeps those molecule ids.
  A type or molecule that is not in the frame is an error.
  On a LAMMPS dump with multi-atom molecules and no `--type`, the same choice replaces the old preference for type 2, which labeled hydrogens or sodium.
  `compute dseams`, as the LAMMPS plugin and as the copy-in style in `extras/lammps`, takes `type I` and `mol water` and scores only those oxygens; the other atoms it is given read 6. A group of several types that sets neither is an error.
  CHILL+ then reports `ion-ice`, `ion-liquid` and `ion-front` when ions remain in the frame.
- Per-atom keys of a frame whose neighbourhood is the whole graph are refined on that one graph, counting repeated neighbour colors instead of sorting them.
- Per-atom keys on a sparse frame reuse one repeated neighbourhood instead of refining it again, and the atoms of a large frame are refined together.
- Release builds define NDEBUG, so the libstdc++ assertions that meson adds when b_ndebug is false no longer run in them. The closed-cage search on the sI 2x2x2 crystal takes 13.2 ms instead of 16.0 ms, with the same output.
- Seven-rings share the tests of one near vertex across the arms that leave it.
- The C API version macros come from the project version at build time. This release is 2.14.0.
- The Comparisons pages use the vendored head-to-head CSVs. ClavisCage TRACE records the cage-by-cage census, including the seven periodic-wrap cages it drops on the 46-molecule sI cell, and serial TRACE times against d-SEAMS at one and eight threads. SQQ records the exact edge and ring match on the 4096-molecule TIP4P/2005 frame and the timing ratios. Each timed row names the version, thread count, repeat count and core count.
- The Comparisons tables link the upstream seams-core repository instead of a local remote. Long census and timing tables sit in collapsible blocks under a short per-cell summary. The C, C++, Python, Fortran, Julia, R, Rust and Lua examples are executable or asserted.
- The Python and Lua bindings read neighbour lists through `seams_neighbours_copy` instead of the deprecated `seams_neighbours_csr` borrow, which stays only for ABI 1 callers.
- The Python binding is released on PyPI as `pydseamslib` 2.14.0 from d-SEAMS/PydSEAMSlib, the distribution name of the 2.11 wheels, so `pip install -U pydseamslib` upgrades them in place. It provides `import dseams` and `import pydseams`.
- The averaged q4 and q6 rows keep m = -l..0. The positive orders are the conjugate partners, and the power adds them in the full order.
- The carried ring update sorts ring indices and merges the kept rings in parallel, and it keeps dropped ring buffers instead of freeing them on the update. The orthorhombic cutoff list counts each pair once, a z layer at a time, so several threads beat the single-thread walk. One-thread and several-thread results still match.
- The cutoff list now covers restricted triclinic boxes.
  A half list keeps each pair on the lower index.
  A skin reuses the wide list while every atom stays inside the Verlet shell.
  CHILL+, the ring census, and the template overlay read that CSR.
- The documentation navigation, landing page, and `llms.txt` place `linkcell` in a dedicated Libraries section instead of among the language-binding links.
- The documentation sidebar is eight groups: Getting started, Tutorials, How-to, Reference (every language and the C API), Engines, Comparisons, Explanation (the paper and the architecture), and Project. The suite-stack diagram is a top-down figure with body-sized labels in light and dark theme.
- The fingerprint options use the American spelling. `seams fingerprint --color-types` is the name help shows, and `--colour-types` remains a hidden deprecated alias of that same option. The Fortran `frame_fingerprint` keyword is `colors`, and `colours` remains an optional deprecated keyword with the same meaning; giving both different values is an error. `seams_fingerprint` takes `color_types`. Python `fingerprint(color_types=...)`, Rust `FingerprintOptions::color_types`, and the Lua `colors` field follow the same rename and do not accept the old names. A key library writes `colors` in its header and still reads `colours` as a deprecated alias, so a 2.13 library file with `colours 1` keeps its type colors.
- The full paper reproductions stay out of the default analysis set. `meson setup -Dpaper_full=true` enables them explicitly.
- The hexagonal-cage sweep in `seams cages` runs across the threads. One thread and several threads mark the same rings.
- The hydrate signature search scales with threads. The cutoff list is the threaded linkcell list, built on one reused worker pool, and crystals under a few thousand molecules stay at four threads so a wider team does not slow them down. Neighbour rows are placed on the calling thread until the pair list is large enough that a parallel sort is the smaller cost. The cage index is merged from per-thread buckets in ring order. Census and cage membership match the one-thread result.
- The ice cage search counts distinct atoms in a small buffer and builds only the least ring reading.
- The in-plane RDF builds an explicit grid whose cells are the cutoff and bins packed coordinates from the neighbouring cells. Each thread keeps its own histogram until the frame finishes.
- The landing page hides the root toctree and replaces that dump with cards for Tutorials, How-to, the language reference, the engines, Comparisons, and the paper reproductions. The suite-stack diagram fills the article column.
- The language bindings move to their own repositories: Python to d-SEAMS/PydSEAMSlib (`pydseamslib`, `import dseams` and `import pydseams`), Lua and Fennel to d-SEAMS/yodaStruct Git source, R to d-SEAMS/dseams-r, Julia to d-SEAMS/Dseams.jl, Rust to d-SEAMS/dseams-rs (crates `dseams-sys` and `dseams`), and Fortran to the d-SEAMS/dseams-fortran fpm Git dependency. seams-core builds the engine, C API `libseams`, C ABI `libseams_lang`, `seams` CLI and engine drivers, and releases conda `libseams` and the Yggdrasil recipe for `libseams_jll`. Options for in-tree bindings are removed.
- The linkcell wrap names the v0.4.2 tag and carries no patches.
- The minimage wrap names the v0.1.4 tag. Distances use mi_displacement_euclidean, and a failed call keeps the in-tree formula.
- The one-thread carried ring update copies and sorts its rings directly again. Several threads still sort indices and merge in parallel. A team narrower than the process is bound once to that many cores of the allowed set. Interior cells of the orthorhombic cutoff skip the periodic-shift arithmetic. One-thread and several-thread results still match.
- The one-thread ring search packs sorted neighbour rows in one pass, and interior cells of a triclinic cutoff skip the image-wrap branches. Both stencils keep the same directed pairs as the branchy walk.
- The orthorhombic cutoff list, cutoff q_l and the primitive ring census scale with OpenMP threads. Each thread fills its own CSR rows from a slot-balanced cell range, the C API reuses per-thread frame buffers, and the ring census counts sizes per thread without gathering the rings. On 110592-molecule ice Ic in `bench/omp-scaling`, 8 threads run the cutoff list 4.8 times, q4 5.8 times, q6 5.9 times and rings 6.1 times faster than 1 thread, and the 1-thread times are no slower than before. The CSR, q_l and ring counts are identical at 1, 2, 4 and 8 threads.
- The orthorhombic cutoff neighbour list is built by a parallel cell sort.
  Each thread counts its atoms, a prefix sum places them, and the pairs are
  written straight into one CSR. The same buffers are reused on the next frame.
  The pair set does not depend on the thread count.
  q_l reads that CSR. The neighbour average is skipped when only q_l is requested.
- The prism search without shape matching, which `seams_rings_find` and `seams_prisms` run, pairs each ring only with the rings that hold a neighbour of its first atom, the pairs the basal test can accept. On the 21 in-situ frames of 4096 mW molecules from `engines/lammps/in.mw.lmp`, `seams_rings_find` on one thread went from 0.672 to 0.0333 s per frame (median of 8), with the same rings, cages and prism counts. `bench/seams_ring_frames` times it on a LAMMPS dump.
- The seeded cage binding searches one graph when the mutual and union edge sets match. A dirty cage frame starts the backoff before it returns, so the following frames are warm sweeps instead of another diff.
- The seeded cage call searches once when the mutual and union edge sets match. fellBack() runs before a dirty frame returns, so the following frames are warm sweeps.
- The triclinic cutoff list uses the same stencil as the orthorhombic list.
  CHILL+ evaluates the real spherical harmonics on that CSR.
  The diamond common-neighbour test reads the same rows.
  The ring census uses the short-hop search on that CSR.
- Users who run chill-plus on a cutoff list now see different counts.
  This is a bug fix in the shell count.
  The old code counted bonds after the list had been cut to four.
  A crystal row needs four neighbours inside the cutoff.
  On the mixed TIP4P fixture, interClathrate moves from 12 to 9.
  Water on that fixture moves from 238 to 241.
  Default q3 uses up to four nearest neighbours in the cutoff.
  Interfacial rows keep the neighbour test from the published table.
  Users who want the OVITO labels use the ovito-chill+ command.
  That command averages q3 on the full shell and skips the test.
  Plain CHILL keeps four closest neighbours and Moore's test.
  A reader error now returns exit code 2 instead of aborting the process.
  We print reCubic and reHex as plain text.
  A path that ends in xyz and cannot be opened returns an error.
  An exception outside std::exception returns exit code 2.
- When a vertex has more shortest paths than the pairing walk stores, the same primitive rings are taken from the breadth-first levels, and a dense census counts them instead of storing each ring. Each search keeps its own count and path cap.
- `q4_q6_equal` compares per-atom and Lechner-Dellago q4 and q6 with freud and pyscal3 on ideal ice Ih, ideal ice Ic, and one liquid. OVITO 3.15 has no Steinhardt modifier, so that test no longer skips on it. pyscal3 matches to 1e-10. freud stores q_l as float32, and an empty shell is 0 here and NaN there.
- `scripts/sanitize_suite.sh` links `run_hook` to a serial LAMMPS that `scripts/build_lammps_serial.sh` builds, so no process in the AddressSanitizer run starts Open MPI, whose allocations outlive `MPI_Finalize`. Only the wrappers in `scripts/asan-path` whose program is installed go on `PATH`, so an absent Julia takes its skip. `pkg-config`, `Xvfb`, `packmol` and the installed C API examples run without the preloaded runtime they are not built with.
- `seams chill-plus` on a published cutoff classifies from the fused CSR kernel. `seams steinhardt` computes the degrees named by `--l` (default `4,6`). `seams symmetry` builds the reported shell from the cells inside 5 Å. Primitive rings and the orthorhombic cutoff list stay on one thread below 2048 atoms. The vendored vesin meson project reports 0.5.7.
- q12 is the Cartesian solid harmonic, eight bonds at a time. The value matches the associated-Legendre form.
- q4 and q6 share one cutoff list. A multi-thread cutoff walk records each pair once. Seeded cages with identical neighbour rows search rings and cages once, and the k-nearest nomination uses the same thread count as the rest of the command.
- seams-core pins linkcell 8da70c18, whose tests run their full-size inputs again. The pin also brings linkcell's fix for fused k-nearest queries, which no longer run on a standing OpenMP team wider than the scratch the caller prepared.

### Deprecated

- `--types` is a deprecated exact alias of `--pair-types`. The exact names both bind, and using `--types` prints a one-line warning on stderr.

### Removed

- Benchmark records and figure data for the d-SEAMS 2.0 paper are the Hugging Face datasets `d-SEAMS/dseams2-benchmark-records` and `d-SEAMS/dseams2-paper-figure-data`. The performance pages show tables produced from those records.

### Fixed

- A Clang build loads one OpenMP runtime. linkcell compiled its OpenMP k-nearest region with the environment's GCC and linked libgomp next to Clang's libomp, and the two runtimes disagreed on thread numbers, so neighbour, ring, CHILL+ and C API calls indexed past their per-thread buffers and aborted. linkcell 0.4.1 compiles that region with the C compiler Meson chose and links that compiler's runtime.
- A LAMMPS dump that grows while it is read is kept. The language fronts follow the build Python and skip a library mismatch.
- A LAMMPS dump whose `NUMBER OF ATOMS` line comes after `ITEM: ATOMS` no longer indexes past the id table, which was sized for the previous count. Found by `capi_read_fuzzer`.
- A LAMMPS installed by its own CMake build is found through `liblammps.pc`, and `run_hook` links and loads that LAMMPS even when the environment holds another `liblammps.so.0`. `compute dseams` is built only when every LAMMPS header it includes compiles, so an install without `lammpsplugin.h` no longer stops the build. `scripts/fetch_lammps_headers.sh` also fetches the bundled `nlohmann` headers that `atom.h` includes since the 2025 releases.
- A MOL2 molecule whose counts line is empty no longer crashes `seams_path_nframes`. The vendored chemfiles 0.10.4 indexed the first count of an empty line; the build now applies `cmake/patches/chemfiles-0.10.4-mol2.patch` and refetches chemfiles when the patch set changes. Found by `capi_read_fuzzer`.
- A build with `-Dwith_tests=false`, including seams-core as a Meson subproject, registers no tests: the CLI, docs, C API, C ABI and engine plugin checks and their test programs follow `with_tests`, and the wrapped linkcell and minimage get the same `with_tests` and `with_examples`.
- A cage ring is filled only when the cycle closes on a bond. A six-cycle that winds the periodic box is left unfilled, so the still is not a sheet the size of the cell.
- A call that narrows the OpenMP team below the caller's width, such as `seams_prisms` on a few thousand molecules at eight threads, pinned the calling thread to one cpu for the rest of the process. Every OpenMP worker and Rayon thread created afterwards inherited that cpu, so on 21 frames of 4096 mW molecules `seams_rings_find` after `seams_prisms` took 0.590 s per frame at eight threads instead of 0.0182 s. The caller now keeps its mask; one thread is unchanged at 0.035 s.
- A chemfiles LAMMPS dump keeps the reduced cell edge. The bound span was being padded by the tilt a second time, so genice sH reported 31.05 Å instead of 24.84 Å. OVITO FindRings is compared as a subset of the primitive-ring census: K2,3 has three chordless 4-rings and FindRings reports two.
- A fresh build directory builds the ring benchmark before the suite runs it.
- A macOS build finds `libomp`, the shared library Meson produced, and an open dump after `unlink`. Apple ld is not passed `-rpath-link`, Apple nm reads the exported C ABI, and the TIP4P overhead test skips when OpenMM cannot be imported.
- A one-thread bond-order search no longer starts Rayon's global pool at the CPU count. linkcell 0.4.2 fills the columns of `lc_pairs_within` on the width set with `lc_set_threads`. A Clang build also finds a libomp that only `LIBRARY_PATH` reaches, such as the Archer runtime of the ThreadSanitizer job, instead of stopping on "finding libomp failed".
- A one-thread run keeps a single thread, and a bound run keeps the cpus of its OpenMP places. At `OMP_NUM_THREADS=1` or after `seams_set_num_threads(1)`, the neighbour, CHILL+, q6 and ring calls started a Rayon worker beside the caller: `libseams` and every executable carried their own copy of linkcell, so the one-thread width never reached the searches `libyodaLib` runs, and linkcell's walks asked rayon for its global pool even at width one. `libyodaLib` now holds the only copy, and linkcell runs a one-thread search, its walks and its fused k-nearest region on the calling thread. Under `OMP_PROC_BIND` the calling thread stayed on the first OpenMP place and the linkcell pool built from it inherited that one cpu, so two threads under `taskset -c 0,1` ended on cpu 0; the caller now gets back the cpus of the OpenMP places, and no cpu outside the launch mask. `test_serial_affinity` checks the mask and the thread count under taskset.
- A ring with no edge throws.
  An empty species pattern throws.
  A vertex at the minimum integer throws.
  The sphere test checks tiling before the closed test.
- A sanitized build does not preload AddressSanitizer into Julia, R, or `nm`. Those hosts abort in their own startup. The runtime is mapped when they load `libseams`.
- A short LAMMPS frame no longer returns from the reading rank before `MPI_Gatherv`. Both ranks gather, and the frames that did read still print. On the 11-frame dump cut short, frames 1-10 stay whole and frame 11 keeps its header and two atoms.
- A tilted cell's cage edge window uses the lattice minimum image, so a GenIce sH dump keeps every 5^12, 4^3 5^6 6^3 and 5^12 6^8 cage. The comparison against ClavisCage and cycless reports every case.
- An MPI build without linkcell compiles again. `distributedRings` reads the measured cell weights only when that linkcell slot exists, and a multi-rank run fails if the ring measurement was not stored.
- An install is relocatable. The vendored chemfiles is installed beside `libyodaLib` as `libseams-chemfiles.so.0.10`, and the installed `libyodaLib`, `libseams`, `libseams_lang` and `libSeamsPlumed` find each other through an `$ORIGIN` rpath instead of a build-tree path.
- Build the Sphinx book with warnings as errors from the committed sources. Doxygen XML and the C++ pages are optional, and each page is listed in one toctree.
- Builds without OpenMP or chemfiles, such as dseams-r on macOS, no longer carry functions nothing calls, so Clang's `-Wunneeded-internal-declaration` and `-Wunused-function` stay quiet. The unused `tallyRing` in `shell2_count.cpp` and the per-atom counting path it served are gone, and helpers that only OpenMP or chemfiles builds call are compiled only there.
- C API: `seams_ql`, `seams_q4q6`, `seams_q4q6_n`, `seams_q6bar`, and `seams_steinhardt` kept their q_lm scratch in function-local statics, so two of them on different handles in different threads corrupted each other's results or the heap. The scratch now belongs to the calling thread, and the one-time affinity setup they reach is guarded, so q calls on different handles may run at the same time.
- C API: calls on a const handle no longer write the handle on success, and take a lock to record a failure, so several threads may query one handle at once. The ring label cache that `seams_rings_labels` fills on the first symmetry request is now built once under a lock and marked done only when complete; before, a second thread arriving during that request, or any request after a failed one, could read unfinished labels.
- C API: libseams exports only the `seams_*` functions in `seams.h` (hidden visibility plus a linker export list). No call aborts or exits: the MIS self-test throws instead of calling `exit`, every allocation in the wrappers is caught, a missing trajectory returns `SEAMS_ERR_ARG`, and infinite cutoffs are rejected by `seams_hbonds` and `seams_monolayer`.
- CHILL+ defaults to the cutoff list on the CLI, the C API, the LAMMPS `compute dseams`, and every language binding. The mutual four-nearest list is `graph = mutual`. On `input/traj/exampleTraj.lammpstrj` (oxygen, type 2) the cutoff list is 9 interClathrate and 241 water; the mutual list is 1 clathrate, 7 interClathrate, and 242 water. The docs tutorials run against the `pydseamslib` 2.14.0 package built from d-SEAMS/PydSEAMSlib.
- Clang builds record the directory of clang's `libomp.so` as a runpath, so the libraries, tests and libFuzzer harnesses start without `LD_LIBRARY_PATH` with an EESSI LLVM and with the apt.llvm.org packages, whose `libomp` lives in `/usr/lib/llvm-<version>/lib`.
- Each engine how-to runs in a temporary directory under `build/docs-examples` and removes it afterwards. Engine examples and recording scenes formerly shared one fixed directory, and PLUMED, which renames every `colvar` it finds to a numbered backup, refused to run once 101 backups had accumulated.
- Engine checks load the plugin from the build tree. A copy staged under an install destdir is left alone.
- Fixed two README source links so they resolve in-tree: the clang-format configuration now links to `./.clang-format`, and the related-pages note now links to `docs/orgmode/user/index.org` instead of a generated `pages.html`.
- Keep BondClassifier at the 2.13 layout, three doubles and one int. Open edges are an argument of classifyBond, so a caller that passes the struct by value is unchanged.
- Keep a diamond shell while eight good (4,2,1) signatures, or the ambiguous band, are still reachable. The old count stopped once four bad rows made nine good signatures unreachable.
- Keep generated symbols in the API tree and resolve missing Doxygen links
  on their owning reference pages.
- Keep spherical-harmonic scratch local to each call so concurrent frames and changing thread counts do not share buffers.
- Keep the 2.13 signatures of `getCorrelPlus`, `getIceTypePlus`, and `getIceTypePlusNoPrint` as overloads. The longer forms take the open-edge flag and the OVITO neighbour test.
- Keep the cutoff shell list and the per-share ring scratch on the calling thread. Overlapping calls no longer share those buffers.
- Linkcell's cargo tests still compile at opt-level 3 with debug assertions, and the test profile no longer emits debuginfo. On the offline tarball suite, cargo finished that optimized debuginfo build in 3 min 55 s, and meson killed the still-running test at the 300 s timeout with SIGTERM.
- Name the site-site pair flag `--pair-types`. Give the gpulite and vesin wraps their own option files so `meson configure` does not copy the engine options onto them.
- On a crowded shell the diamond label uses the four nearest neighbours, the list mdapy uses, and the labels stay those of the cutoff list.
- Read a halo source from the frame index in share.local. The old index walked the local list as if it were the frame.
- Recording transcript comparison ignores the note LAMMPS prints when `OMP_NUM_THREADS` is unset, so the transcript matches with or without that variable. The `using 1 OpenMP thread(s)` line after it is still compared.
- Recording validation distinguishes an unavailable engine or frame from a failed scene. Every scene that runs must match its own transcript, and all remaining tapes continue to run.
- Require readcon-db 0.1.8 so static consumers receive only the archive and shared consumers receive the runtime search path.
- Sanitized builds of the `seams`, `brine_front`, `science-front` and `nucleation-pathway` executables leave fatal signals to the sanitizer. The backward-cpp crash handler had replaced the ASan and libFuzzer handlers, so a fuzzer stopped with no report and no saved input. `capi_signal_owner` checks that `libseams` installs no `SIGABRT` handler in plain or sanitized builds.
- The 1.x migration guide lists only the Lua globals v1.0.1 registered (readFrame, chillPlus_iceType, getPrimitiveRings and the rest). The dseams table and the later Lua names sit under the yodaStruct release that first shipped each one, and coordination, density, fingerprint, contact pairs, domains, k-NN and signature search are marked new in 2.x. The migrate video narration says the same.
- The AMX INT8 product behind `ozaki-ii-amx` is checked against exact row, weighted-row and column checksums of its inputs, and recomputed with VNNI or scalar code when one disagrees. On a KVM guest that corrupted AMX tiles while separate processes used AMX at once, `ozaki` failed in 62 of 1200 concurrent runs and now passes all of them.
- The AVX-512 spherical-harmonic kernels behind Steinhardt q4, q6, q12 and the batched Ylm run only on a CPU that reports AVX-512F, AVX-512DQ and FMA, the three their file is compiled with. The q12 path checked AVX-512F alone and the batched paths AVX-512DQ alone, so a CPU with one of the three but not the others could stop on an illegal instruction. Every call now goes through one check, other CPUs take the scalar path with the same values, and a test forces that path and compares the two.
- The AVX2 per-atom ice classifier behind `symmetry` and the shell labels, and the AVX2 scan that builds a one-thread full neighbour list in a triclinic cell, run only on a CPU that reports AVX2 and FMA. The classifier's file was compiled with `-mavx2 -mfma` and called without a check, so `symmetry` stopped on an illegal instruction on a CPU without AVX2 or without FMA, and the inline header code that file emitted could replace the library's own copies at link time. The triclinic scan checked the CPU inside a function that was itself compiled for AVX2. The classifier is now built twice, once for any CPU and once with a target pragma below its includes, the scan is split the same way, and each call takes the AVX2 copy only after the check. The double-precision product in `ozaki` now also requires FMA, and the AMX INT8 path requires the AMX-TILE and AMX-INT8 bits and the operating system's tile state before it asks Linux for the tiles. One test switch holds the AVX-512 kernels, the classifier and the scan on their generic path, and a test compares the labels, the diamond signatures and the neighbour lists of the two paths. On a CPU with AVX2 and FMA the output is unchanged.
- The C API builds q4 and q6 from one cutoff shell and does not fill an atom-index map on that path.
- The Fortran bindings free the result buffers after the copy, and a dump that cannot be opened names its path. The cubic example drops the arrays it owns after the frame is closed, which LeakSanitizer otherwise reports before a Fortran main finalizes its allocatables.
- The Fortran methods that size a buffer and then fill it (`rdf`, `running_cn`, `density`, `brine_profile`, the fingerprint keys and the neighbour columns) pass the capacity in its own variable. They passed one variable as both the by-value capacity and the `intent(out)` length, which leaves the capacity undefined on entry.
- The Lua LuaJIT FFI module `dseams_ffi.lua` is written by a plain build of the Lua binding, not only by its example test, so the LuaJIT FFI tutorial runs on a fresh build. The Lua binding lives in d-SEAMS/yodaStruct.
- The Ozaki residue division uses shifts, so clang-cl no longer emits `__udivti3` and `__umodti3` for a 128-bit operator that lld-link does not pull into the DLL.
- The PLUMED `SEAMS` action scaled positions and the box by 10 whatever PLUMED's length unit, so under `UNITS LENGTH=A` it saw a cell a hundred times too large: on the ideal 64-molecule cell `seams.ice` was 0 and `seams.q6` 0 instead of 1 and 0.6285. It now reads the unit from PLUMED. The PLUMED length-unit run is the regression.
- The PLUMED q6 derivative is expressed per nanometer. A 0.001 angstrom step matched an independent difference to 3.99e-11 on a shifted eight-molecule cell.
- The Python binding build uses the subproject wraps of this tree, so pydseamslib gets the linkcell version seams-core requires instead of an older binding pin.
- The XYZ and LAMMPS dump readers no longer size their buffers from the header atom count alone. A few-byte file that declared 99999999 atoms made `seams_system_read` allocate several gigabytes before reporting the truncated frame, and under `MALLOC_PERTURB_` it pushed `capi_fuzzer` past its 4 GB limit. Reservations are now capped by what the unread bytes can hold, and the dump id index sizes its bitmap only after the rows confirm the count. `capi_contract` checks the peak RSS on Linux.
- The `source_tree_untracked_*` tests are registered only in a top-level build with `-Dwith_tests=true`, where they require `git` and `python3` instead of disappearing when either is missing. They are not registered when seams-core is a Meson subproject. The new `with_tests_false_registers_none` test configures the source tree with `-Dwith_tests=false` and fails if any test is registered.
- The backtrace signal handler now outlives static destruction. A sanitizer abort at exit hit the freed handler stack and hung `lammps_hook` until its timeout.
- The brine CLI example fetches the 230 K frame through the same checked download as the science tutorials. The download takes a lock and lands through a `.part` file, so concurrent readers do not see a partial frame.
- The brine, interface, nucleation and rings picture tracks now show the paper-frame transcripts: 873 atoms with hexagonal 352 and water 434, the 864-molecule interface, 148 nucleation frames, and the 11-frame mW cell. Every tape output and spoken number must agree with its transcript.
- The cargo-from-source check accepts a working directory that is the manifest directory even when getcwd has resolved a symlink in the path. On macOS that is `/private/var` for a temporary directory under `/var`.
- The cutoff cell window is timed with `steady_clock` when OpenMP is off, so the macOS R package and the wheels build that loop without `omp_get_wtime`.
- The cutoff neighbour search clamps its cell count and stencil reach before converting them to integers. A cell edge many orders of magnitude shorter or longer than the cutoff overflowed both, which is undefined behavior and in practice left the reach at one cell. Found by `capi_reload_fuzzer` under UBSan.
- The documentation build publishes redirects in `docs/page_redirects.json` for every page removed since the previous `gh-pages` tree.
- The engine builds with clang, libc++ and musl and on macOS. CPU features are read with cpuid instead of `__builtin_cpu_supports`, which needs compiler-rt's `__cpu_model` on macOS. The AVX-512 row work in `ozaki.cpp` moved into target functions, since clang does not give an OpenMP region the target attribute of the enclosing function. The dump reader replaces `__gnu_cxx::stdio_filebuf`, which libc++ lacks, with its own seekable buffer. `backward.cpp` compiles to nothing where `<execinfo.h>` is missing, the ring profiler ticks use `steady_clock` off x86, and the AMX request in `ozaki.cpp` is Linux only.
- The engine compiles on aarch64, Apple silicon, and musl. The AVX kernels are built for x86_64 only and other targets take the scalar paths, `backward.cpp` is skipped without `execinfo.h`, and `LinearFit::stderr` is now `slopeStdErr` because musl defines `stderr` as a macro.
- The four nearest bonds are ordered by an insertion sort of that bounded count. GCC 15 no longer inlines `std::sort` past the end of the stack array once OpenMP outlines the loop, and the order is unchanged. AVX dispatch uses the CPUID helper, which exists on aarch64.
- The generated version header takes its text from the Meson project version, and the install and tutorial pages name that release without a second copy of the number.
- The landing-page and architecture diagrams quote labels that contain a slash or a quote, so Mermaid 11 draws the suite stack.
- The library builds with clang again: the prism code in `topo_one_dim.cpp` casts its signed ring and atom indices explicitly, as the rest of the tree does, so the `-Werror=sign-conversion` and `-Werror=shorten-64-to-32` that clang builds use no longer stop it.
- The library sources PydSEAMSlib and dseams-r compile build without a warning under `-Wsign-conversion` and `-Wshorten-64-to-32` with GCC and the newest Clang, with or without OpenMP, chemfiles, MPI and sphericart. Indices are `std::size_t` or pass a range check on the way, so PydSEAMSlib's `-Werror` build on macOS no longer stops on them. Every count is unchanged.
- The linux-64 pixi lock keeps PLUMED 2.9, because a LAMMPS build that links PLUMED 2.10 needs glibc 2.38 and this lock is glibc 2.28. It also keeps libcurl before 8.10, because Julia 1.10.4 aborts in Downloads when that libcurl runs the socket callback during `curl_multi_cleanup`.
- The multi-thread cutoff list records neighbour ids during the count walk, and the linkcell pool is sized to the OpenMP width.
- The opt-in paper runs print the molecule count, the frame count, and the file they read, next to the size the paper states. Rings reads frame 1 of the 11-frame 4096-molecule mW dump. The interface and brine runs read the shipped 864-water frames. Nucleation reads the figshare trajectory, 148 frames of 4096 molecules.
- The paper tutorials, science figures and gallery render with Tachyon under Qt's `offscreen` platform, so no display, OpenGL context or `libxcb-cursor0` is needed. The science tutorials no longer start Xvfb with `QT_QPA_PLATFORM=xcb`, which aborted where `libxcb-cursor0` was absent. OVITO 3.15.5 remains paired with PySide6 6.9.3; OVITO 3.17.2 needs PySide6 6.12. Concurrent science pages lock the figure directory while writing it.
- The primitive ring search no longer crashes on a vertex with more than 48 neighbours when it searches by hops alone, as it does up to six-membered rings. Such a row fell through to the distance table that only the longer search builds; `seams_rings_find` over every atom of `input/traj/dump-bcc` was one case.
- The release checks run on every platform again. `test_serial_affinity` counted a sampler thread from its previous call as a library thread, because `pthread_join` returns before the joined thread leaves `/proc/self/task`; each call now waits until it is gone. `padding_probe` reads the process cpu mask only on Linux, so the macOS build compiles it and counts every online cpu there. The ThreadSanitizer C API suite runs with address randomisation off, since GCC's libtsan stops with "unexpected memory mapping" under the 32-bit mmap randomisation of newer kernels. The Julia and R binding pages link the README sections by the ids GitHub gives them.
- The thread pool stays inside the CPU mask it inherited. A restricted taskset or cpuset is no longer widened to every CPU the kernel would allow.
- The trajectory adapter preserves the installed frame package's public names for compatibility imports.
- The unused declaration of `keepAxialRingsOnly` is gone from `topo_one_dim.hpp`. Nothing defined it and nothing called it.
- The vendored argument parser passes a wide character to `iswspace` as `wint_t`. It cast through `unsigned`, which is a sign change where `wint_t` is `int`, so the macOS build stopped under `-Werror=sign-conversion`.
- The vendored fmt 6 in chemfiles 0.10.4 counts format strings without `std::char_traits`, so the macOS build compiles under libc++ 19.
- The vesin 0.5.7 fallback builds under `-Werror` with GCC 15 and Clang 21. A wrap patch orders the `BoundingBox` initializers with the members, value-initializes `VesinNeighborList` instead of clearing it with `memset`, and leaves the debug-only allocation length unnamed in release builds.
- The videos page and the 1.x migration guide play the migrate recording, now the twentieth cut, from its Odysee claim. The docs book builds again with warnings as errors: the video player fragments are no longer read as untitled pages, and the `q6DotScore` comment no longer reaches Sphinx as an undefined substitution. The docs deploy job draws the science and engine walkthrough figures before the book, so those pages show the figures instead of blank stand-ins.
- Tilted LAMMPS dumps are read by the native reader again. Chemfiles 0.10.4 took the cell edge as `xhi_bound - xlo_bound` and kept the tilt padding, so the GenIce sH dump came back with an edge of 31.053 instead of 24.8424228 angstrom.
- Use the one-cell neighbour stencil from two cells per edge, so a short box is not left on the general walk.
- When `SEAMS_LIBDIR` is set, the R configure script exports `DSEAMS_ROOT` so it can find `seams.h`. A missing header names that variable.
- `-Dwith_cli=false` configures again; `seams_lang_fixtures` referenced the CLI target unconditionally, so `pip install .` failed.
- `-Dwith_linkcell=disabled` builds and links again: the k-nearest neighbour list merges its rows on the OpenMP team instead of calling linkcell's slab walk, and the GPU batch helpers build under `-Werror` without linkcell.
- `TrajectorySequence.orientation_order`, `molecule_dipoles` and `water_vectors` read each frame in the first frame's atom order, so a dump that lists atoms differently each frame no longer moves the charge-free dipole anchor, applies `charges` to the wrong atoms, or flips the H-H vector. `reorientation` and these results raise `ValueError` when an atom changes molecule while molecule IDs are read from the file, as `unwrap_centres` and `msd(by_molecule=True)` already do, and `hbond_lifetime` does the same when it reads the trajectory.
- `TrajectorySequence.unwrap_positions`, `unwrap_centres`, `msd` and `reorientation` match atoms across frames by atom ID and molecules by molecule ID, so a dump that lists atoms in a different order each frame no longer pairs different atoms or molecules between frames. A frame whose atom IDs differ from the first frame's, an atom that changes molecule while molecule IDs are read from the file, or repeated IDs within a frame raise `ValueError`.
- `bench_rings_h2h --repl` answered every sample with the ring search on a graph built before the clock, so the inside row repeated the prebuilt one. An `in` line now times the neighbour list, its index and the ring search as one call, and `scripts/rings_one_thread.py` records the prebuilt and inside rows side by side and writes them to a CSV next to the JSON. The one-thread table on the Rings on one thread page is the prebuilt row and does not change.
- `c_api_installed` and `capi_installed_examples` install into a fresh directory under `install-stages` in the build tree and remove it on exit, so a repeated run can start two copies at once.
- `capi_abi_2_13` and `capi_abi_2_13_selftest` run in the pixi suite with the abi environment's `abidiff` instead of being accepted as skipped.
- `capi_fuzzer` writes its per-format scratch files under names that include the process id. `-fork` jobs and parallel test runs shared fixed names in one working directory, so one process could truncate a file another had mapped and die with SIGBUS. The fuzz targets also rebuild when their source changes.
- `capi_symbols`, which holds the exported functions of `libseams` to `tests/capi_symbols.txt`, reads the exports with `readelf` when `nm` is missing and reports a skip when neither exists; it used to pass without checking. `capi_symbols_selftest` proves that the check rejects an unlisted export and a listed function the library no longer exports, and that `nm` and `readelf` agree.
- `compute dseams` on several MPI ranks classified each rank's own atoms as a separate cell, so atoms near a subdomain boundary lost neighbours. On two ranks, 8312 of 86016 labels over 21 frames of 4096-molecule mW ice and liquid differed from `seams chill-plus` on the same dump. The compute now gathers every atom to rank 0, classifies the whole cell once, and returns each rank its labels; all 86016 match. The two-rank LAMMPS engine run is the regression.
- `dseams-sys` declares the C functions that return nothing without `-> ()`, so `cargo clippy --all-targets` with warnings denied passes on the 1.85 MSRV toolchain as well as on current stable. `gen_sys.py` writes the declarations that way.
- `dump_index_eintr`, `dump_index_eio` and `dump_fstat_keeps_atoms` each write their dump under a directory of their own. The three run one driver in parallel and shared a fixed temporary directory, so one test's cleanup could remove the other's file and abort it with `filesystem error: cannot remove`.
- `gmx-seams` classified every site of the trajectory, which for TIP4P/Ice put hydrogens and virtual sites into the CHILL+ graph. `-select` now picks the sites (`-s topol.tpr -select 'name OW'`), `-dump` writes the classified frames with their labels, and molecules are no longer made whole before classification. The `gromacs_legacy_include` option builds it against GROMACS 2023 and later, which install neither the trajectory-analysis headers nor `libgromacs_export.h`.
- `lammps_hook` and the other engine tests run through `skip_missing_lib.sh` fail when the engine program fails. The wrapper read the exit status after its `if` block, where it is always 0, so a crashing `run_hook` was reported as passing.
- `language_fronts` gives `cargo test` the `SEAMS_SOURCE_ROOT` and `SEAMS_CPP_ORACLE` that the Rust `cpp_match` tests read, and builds `binding_oracle` first.
- `libSeamsPlumed.so`, `run_hook` and `seams_openmm` carry an rpath to `libplumedKernel.so`, `liblammps.so` and `libOpenMM.so`. Without `LD_LIBRARY_PATH`, PLUMED's `LOAD` failed with "libplumedKernel.so: cannot open shared object file" and the two drivers did not start.
- `libyodaLib` no longer installs backward-cpp's crash handler. Its static `SignalHandling` replaced the SIGSEGV handler of any process that loaded the library, so Julia, which faults on purpose at its GC safepoints, died with signal 11 at random points of `Pkg.test()` once `libseams_lang` was open. `backward.cpp` is now compiled into the `seams`, `brine_front`, `science-front` and `nucleation-pathway` executables, which keep their stack traces on a crash.
- `libyodaLib`, and every program and binding that loads it, finds `chemfiles::seams_with_frame` in a pixi or conda environment. The patched chemfiles is built as `libseams-chemfiles`, with the soname `libseams-chemfiles.so.0.10`. Meson renamed it only when `patchelf` was on `PATH`, and pixi does not install `patchelf`. Without it the library kept the soname `libchemfiles.so.0.10`, and the loader opened the unpatched conda copy that the conda compiler puts first on the RPATH.
- `meson-uninstalled/seams-lang-uninstalled.pc` and `seams-core-uninstalled.pc` name the build tree. They passed `-L` a lib directory under the build root that nothing is built into, and no include path, so a binding with `PKG_CONFIG_PATH` at `meson-uninstalled` did not find `seams_lang.h` and did not link `-lseams_lang` or `-lyodaLib`. The installed `seams-lang.pc` and `seams-core.pc` resolve to the same flags as before.
- `option_names`, `tests_do_not_rebuild`, `c_api_installed`, `seams_lang_pkgconfig` and `capi_installed_examples` pass when seams-core is built as a Meson subproject with `-Dwith_tests=true`: their scripts configure, introspect and install the parent's build directory and read `meson-uninstalled` from it, instead of handing Meson seams-core's own build directory, which it refuses. `subproject_build_dirs` configures a scratch consumer project to check this, and `with_tests_false_registers_none` now checks `-Dseams-core:with_tests=false` through the same consumer, using only wraps the build already unpacked.
- `plumed_driver` runs PLUMED in a scratch directory under the build tree, not beside the deck in the source tree, so two build trees no longer share its colvar.
- `pydseams.MsdAccumulator`, `HbondLifetimeAccumulator` and `ReorientationAccumulator` raise `ValueError` naming the argument when a count, `max_lag` or `origin_stride` is negative or above `SIZE_MAX`, where ctypes used to wrap it silently into `size_t`, and `pydseams.hbond_lifetime([])` raises `ValueError` instead of returning an empty curve.
- `require("dseams")` loads the module built for that interpreter. The Lua binding used to put the LuaJIT module first on the search path, and PUC Lua 5.4 then mapped that shared object.
- `ringNetwork`, `RingUpdater` and `seams_rings_find` keep their odd rings on targets where plain `char` is unsigned, such as aarch64. The two-coloring that decides whether odd rings can be skipped stored its unvisited mark of -1 in a plain `char`; read back as 255, every graph looked bipartite and every three-, five- and seven-membered ring was dropped. The GenIce sII host now gives its 144 five-membered rings there too. The color is a `std::int8_t`.
- `scripts/test_engines_api.sh` builds linkcell from the pinned wrap. `--wrap-mode=nofallback` still skips every other wrap, and `--force-fallback-for=linkcell` keeps a linkcell that pkg-config finds, including an older install on `PKG_CONFIG_PATH`, from replacing that pin.
- `scripts/test_engines_api.sh` configures with `-Dwith_tests=false` and compiles `test_seams_api`. A top-level build creates that one program when the suite is off, not as a default target and without registering `test()`. A subproject with `with_tests` off still skips it.
- `seams::unwrap_positions` and `seams::unwrap_centres` in `include/seams.hpp` throw `seams::Error` with `SEAMS_ERR_RANGE` when the `xyz` span is not exactly `nframes * 3 * natoms` long or that product overflows `size_t`, instead of reading past the span.
- `seams_msd_create`, `seams_reorient_create` and `seams_hbond_tcf_create` return `SEAMS_ERR_RANGE` with no handle when `3 * natoms`, `3 * n_vectors` or `max_lag + 1` would not fit in memory (above `PTRDIFF_MAX` bytes of doubles), where `max_lag = SIZE_MAX` used to wrap to an empty lag table that the first push wrote past. The C++ accumulators and trajectory unwrappers refuse the same counts.
- `seams_rings_find` classifies prisms from the neighbour index instead of
  an all-pairs scan, and the ice Ih stacking-plane pass runs across
  threads. Ring lists and labels on the 4096- and 32768-molecule cells
  are unchanged.
- `seams_status_string` reads its argument as an `int`, so a code outside `seams_status` returns "unknown status" without undefined behaviour in the C++ library; clang's UBSan enum check aborted on it.
- `source_tree_untracked_snapshot` and `source_tree_untracked_check` also accept a source root that is not a git checkout, such as an unpacked release, and compare the files left there, keep untracked names that are not UTF-8, run `ps` in the C locale so its start times parse under any `LANG`, and say that `ps` is not on `PATH` when `/proc` has no entry for an ancestor of the run.
- `source_tree_untracked_snapshot`, `source_tree_untracked_check`, `source_tree_untracked_selftest` and `source_tree_untracked_parallel` stay out of a consumer's test list when seams-core is a Meson subproject, including with `-Dseams-core:with_tests=true`. `source_tree_untracked_not_in_subproject` configures a scratch consumer and fails if any of those four is registered.
- `tip4p_overhead` and `engines/openmm/bench_overhead.py` no longer write the reporter's LAMMPS dump as `unused` in the working directory, which for the test was the source root. The dump goes to a temporary directory that is removed afterwards, and the test checks that every report reached it.
- `topo_bulk` calls `omp_get_thread_num` only when OpenMP is on.
- `with_sphericart=auto` takes sphericart only from pkg-config or CMake. The library inside a pip wheel is used only with `-Dwith_sphericart=enabled`, and then `yds_dep` carries the `-rpath-link` a consumer of `libyodaLib` needs. The probe calls the constructor and `compute` the engine uses and links without `--allow-shlib-undefined`, and `sphericart_consumer` links a program against `libyodaLib` alone the same way.
- q4 and q6 build the multi-thread cutoff list in one pass again, instead of copying each linkcell block.

## [2.13.0] - 2026-11-06

### Changed

- The bond test used a dense bit for every atom pair.
  Each row is now the sorted neighbour ids.
- The cage search hashes the sorted undirected edges and compares the lists.
  One search is reused only when the edge sets match.
  Each graph is searched on its own when the lists differ.
  The default cages command uses that check.
- The paper records the release comparison on one core.
  The build rule writes the ring times and the neighbour times.
  It writes the two commands, the resident set, and the abort.
  The Open Visualization Tool call includes startup and draws no cages.
  The diamond finder gives one label to each point.
- The ring search reads one offset and column table.
  A single thread writes one output list.
  The scan of those rows is the parallel prefix in par_team.hpp.
- The rings of one atom are one block of a single list.
  The search stops when a candidate shares an atom with the ring.
  A clash is stored in a row that grows as further clashes are found.
- v2.12.0 was tagged on a tree whose CI was red.

### Fixed

- The Ozaki tests link libmpfr and libgmp.
  Linux pixi environments did not install either library.
  The pixi environment installs both, so the test build file finds them.
- The bindings job fetches Julia 1.11.6 from the published x64 archive.
- The conda libc++ for macOS 11 deletes floating std::from_chars.
  Cage edge windows and runtime double options call that function.
  A C locale conversion accepts the same decimal text on every toolchain.
- The coverage build updates arc counters, and 8 cores bounce them.
  The bulk and cage tests then exceed the existing time limit.
  One thread and a non-atomic update keep those counters and those tests.
  The cage fuzz pool follows that same one-thread request.
- The ignore pattern run* matched runtests.jl in every directory.
  The pattern is anchored at the repository root, and the bindings job runs that file.
- The runner ignores sudo -E, so a root install cannot see the engine paths.
  cpp11, testthat, and dseams install into the user library, and the configure script sees those paths.
  testthat's fs package builds against libuv headers.
- The version pin howto names the version written in the other version sources.
- pydseamslib chill_plus takes no graph argument.
  That call labels the cutoff neighbour list.
  The agreement test builds the mutual list itself and checks the cutoff counts.
  No graph argument is added to the Python package.


## [2.12.0] - 2026-11-01

### Added

- R (`bindings/r/dseams`) and Julia (`bindings/julia/Dseams`) call `libseams_lang`.
  Python stays `pydseamslib`.
  The executable tutorials under `docs/tutorials` import `pydseams`.

### Changed

- On the all-site niu2f1 frame, one thread, one run of `findHC`, `findDDC` and `findBySignatures` together takes 176.4 s.
  TRACE on that frame takes 1762.064 s.

Eleven release runs of `bench_cage_h2h` on this tree.
The median is the 6th value.
The bracket is the 3rd and the 9th.

| input | threads | d-SEAMS ms |
|---|---|---|
| mw | 1 | 10.2957 [10.2441, 10.3796] |
| mw | 4 | 5.1094 [5.0790, 5.1514] |
| mw | 8 | 4.4331 [4.1860, 4.9120] |
| nuc148 | 1 | 7.9022 [7.8521, 7.9838] |
| nuc148 | 4 | 5.9419 [5.8551, 6.0224] |
| nuc148 | 8 | 5.4825 [5.2546, 8.8501] |
| sI | 1 | 0.2567 [0.2517, 0.2630] |
| sI | 4 | 0.2555 [0.2534, 0.2673] |
| sI | 8 | 0.2586 [0.2521, 0.2645] |
| sII | 1 | 0.5342 [0.5293, 0.5411] |
| sII | 4 | 0.4253 [0.4163, 0.4297] |
| sII | 8 | 0.3941 [0.3901, 0.4181] |
| niu3f148 | 1 | 5.1213 [5.0898, 5.1600] |
| niu3f148 | 4 | 4.6676 [4.6178, 4.7560] |
| niu3f148 | 8 | 4.4719 [4.4143, 4.5055] |
| sI222 | 1 | 1.3870 [1.3747, 1.3927] |
| sI222 | 4 | 0.9477 [0.9215, 0.9606] |
| sI222 | 8 | 0.8243 [0.8139, 0.8585] |
- findDDC on the mixed-site frame returns 0, not 605243.
  A double-diamond cage is kept only when its seven rings span 14 molecules and each peripheral shares three equatorial atoms, and every hexagon of that frame fails the test.
  Clathrate faces are rings whose edges all lie between 2.65 and 3.15 angstroms, so the closure search stays inside one cage instead of the whole ring complex.
- The clathrate face-edge window is `SEAMS_CAGE_EDGE` and `--cage-edge`, default `2.65,3.15` in the coordinate units of the file.
  `none` turns the window off, and the cage bound is then the face census alone.
  `seams_frame_signature_edge` takes the same string.
  Python is `frame.cages_by_signature("512", edge="none")` and Lua is `dseams.cages_by_signature(frame, "512", {edge = "none"})`.
- A peripheral set is kept only when the seven rings span 14 molecules and each peripheral shares exactly three atoms with the equator.
  On a 5508-frame census the seeded partition changes on 498 frames, all from this rule.
  The deposited main-text seeded counts do not move.
- CHILL and CHILL+ use one default neighbour list on every front: the cutoff list (pairs closer than `cutoff`, 3.5 Å by default).
  The mutual four-nearest list is `graph = "mutual"` under that name everywhere: `seams chill` and `seams chill-plus --graph mutual`, R `chill_plus(graph = "mutual")`, Julia `chill_plus(; graph = "mutual")`, pydseamslib `Frame.chill_plus(graph="mutual")`, the C ABI `seams_chill_plus_graph`, and the LAMMPS `compute dseams ... graph mutual`.
  `seams chill`, R, Julia, `seams_chill_plus`, and `compute dseams` used the mutual list by default before.
  `tests/chill_plus_fronts.py` checks that the CLI, Python, R, and Julia agree on `exampleTraj.lammpstrj` with both lists.
- Release builds define NDEBUG, so the libstdc++ assertions that meson adds when b_ndebug is false no longer run in them.
  The closed-cage search keeps the same output.
- The closed-cage search skips a ring that shares two consecutive edges with a chosen face or passes through a vertex whose faces already close, and keeps the vertex and edge counts inside V - E + F = 2.
  No cage is lost.
  The search runs on dense edge ids, adds the forced faces and picks the open edge with the fewest rings in one pass, and lists the cages of a signature by their sorted faces.
- The orthorhombic cutoff list folds coordinates into the cell, bins them one cutoff wide, and shares the 27-cell stencil across the atoms in a cell.
  Interior cells skip the periodic wrap.
  A squared distance within 1e-8 of the cutoff squared falls through to the existing list.
  The walk is used when the box is orthogonal, the subset has at least 2048 atoms, and every edge is at least three cutoffs.
  CHILL and CHILL+ on the default left-to-right fp64 path evaluate the l=3 harmonics as real and imaginary parts under OpenMP.
  On all 5508 frames the neighbour rows match the pre-patch rows and the CHILL+ ice labels match.
- When the product of rings through the even or odd triplets exceeds 256, `equatorialConditions` builds the chains from edges that share at least three atoms and keeps the lexicographically least assignment that spans 14 molecules and gives each peripheral three equatorial atoms.
  Smaller products stay on the triple loop.
  Cubic mW stays at 2048 double-diamond cages, certificate method 1.
  Nucleation frame 148 stays at 102 hexagonal cages, 121 double-diamond cages, and 223 cages in total, with seeded counts 255, 363, and 377.
- `findDDC` keeps a maximum non-conflicting set and certifies it.
  The mutual-conflict graph is built once.
  A one-cage component is kept.
  A component whose neighbourhoods are the two cliques of a bipartite line graph is a maximum matching, certified by a König cover.
  Any other component is a branch-and-bound maximum independent set, certified by a clique partition.
  On cubic mW the certificate is method 1 and the double-diamond count is 2048; the unpatched library reported 2040.
  On nucleation frame 148 the double-diamond count is 121 and the hexagonal count stays 102; the unpatched library reported 122 double-diamond cages.
  Seeded labels on that frame stay 255 hexagonal, 363 cubic, and 377 both, and the deposited mW seeded row stays 0 / 4096 / 0 / 0.

### Fixed

- The equatorial search keeps a degree-one candidate and drops only that one conflict.
  K4 minus an edge keeps two vertices.
- Cage object counts no longer follow the wrapped coordinates.
  `findDDC` reports a maximum set of non-conflicting double-diamond cages, and both searches order rings by sorted atom indices plus the unwrapped shift of the cycle.
  A periodic translation or a permutation of the atoms leaves the count unchanged.
- Cage search drops rings whose minimum-image lattice shifts wind through the periodic cell, and refuses a cutoff that can see two images of one pair.
  The R, Julia and C fronts keep the seeded label on the host rule when offload is requested.
  `seams cages` and the language fronts report disjoint hexagonal, cubic, both and water counts.
  `scripts/rerun_main_text.py` reruns the engine counts behind the main-text cage numbers and writes the archive hash.
- `cages --signature` counts a face set as a cage only when its faces tile a sphere: every vertex lies on at least three faces that close around it, and V - E + F = 2.
  Rings whose minimum-image bonds add up to a lattice vector wind through the periodic cell, bound no face, and are dropped first (`ring::contractibleRings`).
  On frame 1 of the figshare mW nucleation run (4096 molecules, 3.5 Å cutoff) the search found 3 5¹²6², 20 5¹²6⁴, 270 5¹²6⁸ and 143 4³5⁶6³ cages in the liquid; it now finds none.
  On the GenIce sI unit cell it found 90 5¹²6², 4248 5¹²6⁴ and 218305 5¹²6⁸; it now finds 2 5¹² and 6 5¹²6².
- `tests/check_invariance` exits 2 when the trajectory cannot be read, the frame holds no atom of the requested type, or the graph has no six-ring.
  It used to compare empty results, print PASS and exit 0.
  The meson tests `invariance_missing_input` and `invariance_empty_frame` expect that failure.
- The Sphinx book builds with no warnings.
  The CHILL tables are verbatim, the book title underline matches the title, the nanotube page is in the tutorial contents, and each generated API link has a target.


## [2.11.0] - 2026-10-09

### Added

- Ice XXI library matches the Lee et al. 2026 I-42d oxygen cell (SI CIF, Z=152).
- Under mpiexec, an MPI build of `seams` shares a LAMMPS dump's `--frame`/`--last` frames among the ranks in serpentine rounds (`sinp::forEachLammpsFrame` takes a part and a part count), and rank 0 prints every frame in order. Other readers stay on rank 0, `--per-atom` needs a single rank, ranks that differ in arguments, directory or `SEAMS_` settings are refused, `OMP_NUM_THREADS` and `RAYON_NUM_THREADS` default to 1 on a launch of several ranks, and a run without a launcher, or with `SEAMS_MPI=0`, never starts MPI. `chill::setSteinhardtAtomSplit(false)` keeps `steinhardtQl` from splitting atoms over ranks that hold different frames, and a dump frame cut short keeps the atoms it read, with its warning on stderr. With Open MPI's libfabric probe skipped (`--mca btl ^ofi`), eight ranks match eight `--jobs` workers on one node for `cages` over 32 frames of 32768-atom ice (4.2 against 4.3 s), and keep load balance 0.99 where frame cost steps or alternates along the run (2.6 s against 2.8 and 3.1 s for `--jobs`; contiguous blocks reach 0.59 on the step). On two four-core core sets standing in for nodes, with MPI over TCP only, eight ranks take 4.4 s against 8.7 s for threads on one, at POP parallel efficiency 0.98 (release builds).
- `seams::domain` splits a periodic frame over ranks: cells ordered along a Hilbert curve are cut into runs of equal atom count, and each rank also holds every atom within a halo of its own. `domain::rings` finds the primitive rings whose lowest-indexed member a rank owns from its share alone, `primitive::ringNetwork` takes a mask of the sources to enumerate from, and `domain::gatherRings` collects every rank's rings on every MPI rank in the order `ringNetwork` lists them. On one eight-core node threads still win (a 65536-atom frame takes 58 ms on one rank of eight threads and 67 ms on eight single-thread ranks), and every rank rebuilding the whole list costs 72 ms of 251 at 262144 atoms on eight ranks; `bench_strong` reports it as `domain/ms` in MPI builds, and CI runs the gather under `mpiexec`.

### Changed

- Below half the narrowest face separation the cutoff list skips minimage's pair reduction, which only sorted there, and sorts its rows on every thread; `getNewNeighbourListByIndex` and `neighListO` fill their rows in parallel, and `neighListO` takes the cutoff list first at every thread count. On `bench_strong`'s 65536-atom frame the index list goes from 25.8 to 13.9 ms on one thread and from 22.7 to 7.8 ms on eight (release builds).
- CON frames are read with readcon-core's frame iterator. Lengths and angles become the minimage cell, and that cell is the dump box linkcell already uses. A readcon-db corpus, including a sharded campaign root, is selected and decoded with the same reader.
- Cutoff neighbour lists use linkcell pairs_within with cells of about 20 atoms rather than one cutoff, ahead of the threaded cell rows. The neighbour list still keeps one index per atom. k-nearest stays knearest.
- Inside the one-image ball the in-plane RDF walks Rapaport cell pairs: cells span the cutoff across each face separation, a half stencil visits each neighbouring pair of cells once, and one lattice shift serves the pair. It replaces the packed grid and the vesin list; 8192 atoms at a 6 Å cutoff take 2.2 ms on one thread and 0.4 ms on eight.
- Pair distances use the fractional wrap below half the narrowest face separation, and call the Euclidean image only past that. The in-plane RDF bins the cell-list distance inside that ball, and the direct loop runs in parallel.
- The SOAP power spectrum evaluates each neighbour's spherical harmonics once and reuses them for every radial function, since its basis is a product of the two; the values are unchanged. On 8192 atoms at water density with nMax 8, lMax 6 and a 6 Å cutoff, `soapSpectrumAll` goes from 831 to 199 ms on one thread (release builds).
- The cutoff lists bin linkcell's pairs by row on every thread: the pairs are dealt into blocks of rows, four per thread, and one thread counts, places and sorts each block, so no pass waits on shared counters and the rows do not depend on the thread count. linkcell fills a buffer through `lc_pairs_within_rows`, where `linkcell::pairs_within` zeroes its vector on one thread first, and `neighListO` allocates each row once, on the thread that fills it. On a jittered 65536-atom lattice at water density the cutoff list goes from 17.6 to 14.5 ms on one thread, and at 262144 atoms from 67.7 to 57.6 ms on one thread and from 35.1 to 15.2 ms on eight (medians of three interleaved rounds, release builds, both on the same linkcell build).
- The linkcell wrap tracks v0.3.9 and the minimage wrap tracks v0.1.4. The linkcell patch builds that crate against the minimage wrap checked out beside it.
- The ring search builds each source's shortest paths once, in breadth-first order into one buffer, keeps the graph in two packed arrays, and moves the per-source results out on every thread. With the fix above, `bench_strong`'s ring stage at 65536 atoms goes from 1408 to 265 ms on one thread and from 190 to 40 ms on eight (release builds), and lists the same rings in the same order.
- `cageAffiliation` runs its hexagonal- and double-diamond-cage sweeps on every thread, and `basalConditions` and `commonElementsInThreeRings` stop allocating per call. Seeded cage affiliation of a 32768-atom jittered cubic-ice frame goes from 1046 to 849 ms on one thread and to 132 ms on eight, and `cages` over 32 such frames from 36.2 to 6.3 s on eight threads (release builds).
- `nearestUnlike` and the threaded neighbour rows score candidates with minimage's `mi_dist2_many` over positions packed once per call, and take the Euclidean image on that call's cell; the in-plane RDF's direct loop past the one-image ball takes each row's Euclidean images in one `mi_dist2_euclidean_many` call. On eight threads `nearestUnlike` over 8192 atoms goes from 24.6 to 3.7 ms, the orthorhombic direct loop from 4.2 to 1.6 ms, and tilted threaded rows from 3.7 to 2.4 ms. Under tilt the row batch takes the direct loop on 2048 atoms at a 30 Å cutoff from 60.4 to 19.5 ms on one thread, against `mi_dist2_many` plus one Euclidean call per pair past the Smith ball, with the same distances bit for bit on default compiler flags.
- `steinhardtQl` builds its bond table with the box computed once rather than once per bond, and counts and fills its rows on every thread; the values are unchanged. On `bench_strong`'s 65536-atom frame the stage goes from 11.7 to 4.0 ms on eight threads and from 23.1 to 19.7 ms on one (release builds).

### Fixed

- An orthorhombic displacement wraps every period, not one. Unfolded coordinates 16 apart in a 10 box are 4 apart, not 6.
- Coordination and homopolar counts skip the leading self entry on an index neighbour row.
- Host OpenMP cell-list loops no longer fork under nvc++ `-mp=gpu`, so `[bulkTUM][offload]` reaches `usedDevice`.
- In OpenMP builds the threaded neighbour rows gave an atom missing from `idIndexMap` its neighbours' IDs as a row header, and gave its partners -1. That atom now keeps an empty row.
- SOAP now fills every l through lMax. classifyBonds reuses a Ylm buffer. Fingerprint builds one hop graph per atom.
- The 2D RDF histogram, `nearestUnlike`, and `shellSeparation` trust the fractional wrap only below half the narrowest face separation of a tilted cell. Half an edge or half a bound span let a pair inside the cutoff wrap to a longer image and drop out, and let the RDF grid put a pair two cells apart.
- The cutoff neighbour list sizes its row buffer from the pairs found. A shell denser than the ideal-gas estimate no longer writes past that buffer.
- The ring search no longer clears the level field over every lower index for each source, a pass quadratic in the frame: on one thread `bench_strong`'s ring stage grew about threefold with each doubling of the frame, to 16.9 s at 262144 atoms, and now doubles.
- Use linkcell 0.3.10 and minimage 0.1.4 without a downstream source patch. The with_linkcell and with_minimage options can require these dependencies.


## [2.10.0] - 2026-09-06

### Added

- Add Rodger F4 and host-only Steinhardt l=12 so the Zeron q3/q12 hydrate pair is a per-atom field.
- Add TUM/rings stacking planes (HC-basal and DDC-equatorial) next to the CHILL+ I_sd molecule-bin reference.
- Add a C ABI seams_chill_plus for native and emscripten builds.
- Add extras/lammps compute dseams that writes seams_chill_plus per atom.
- Assign guests by ray-parity inside fan-triangulated cage faces, and count ions per ice cluster on the oxygen graph.
- Bin CHILL+ cubic and hexagonal molecules into basal layers and emit cubicity Phi_c plus the H/C stacking string.
- Build CHILL+, cages, seeded ions and k-NN on an explicit water-type mask (`--water-types`) so substrate and ions never enter the four-neighbour list. The flag loads the mixed dump; ice and cage counts are the water types only.
- Enumerate cups and incomplete cages on the ring graph; closed signature counts stay the closed path.
- Hexagonal channels are stacked six-ring prisms, not a raw six-ring count. Ice XXI (Lee et al. 2026, Z=152 BCT) also requires a tetrahedral 3.5 A graph and a primitive six-ring. Hydrogen MSD uses the minimum image. Glass labels use local-density windows for ice/LDA/MDA/HDA. `compute dseams` ships with `water.data` and `pair_style zero`.
- Name 51264, 51268 and sH cages, and report a per-cage occupancy histogram.
- OpenMP target offload of the TUM ice score: hop-bound primitive six-rings and HC/DDC cage affiliation. `SEAMS_OFFLOAD=1` cage counts match the host on mW cubic, including `seams cages --graph seeded` (union 4-NN graph). Device CHILL+ is not this path.
- Update topology keys only on the hop-ball of atoms whose neighbourhood changed.

### Changed

- CHILL and CHILL+ default to the mutual four-nearest graph. vesin still owns cutoff pairs; linkcell still owns k-nearest.
- Dump MIC and vesin pair reduction go through the minimage wrap. The simd Catch2 binary links it when the wrap is present.

### Fixed

- Accept a cup that fills the signature face count with dangling edges.
- Evaluate Steinhardt l=12 qlBar on the host so the 25-component average does not overflow the device barRe[17] buffer.
- Load oxygen and hydrogen together for `seams f4` so Rodger F4 is finite when mol IDs exist.
- Place sI hydrogens with TIP3P HOH and a 15 degree libration so Rodger F4 sits near 0.7, score Zeron q12bar against a disordered liquid, and evaluate host l=12 Ylm when sphericart is off.


## [2.9.2] - 2026-09-02

### Added

- The cutoff neighbour list and the index-ordered list are built by a threaded cell list (`nneigh::cellListRowsThreaded`) from 2048 atoms when OpenMP is compiled: atoms are binned in fractional coordinates of the recovered triclinic cell, every axis needs three cells of perpendicular width one cutoff, and each row is one thread's task; the rows equal the minimum-image reference. `neighbourListByIndex` runs one row per thread. `bench_strong` times every host stage of the ring pipeline, prints their sum and takes the best of five runs, so the strong-scaling figure covers the whole pipeline rather than the ring stage alone.

### Changed

- Document the two LAMMPS type-filtered readers: ~readLammpsTrjO~
  flags ~inSlice~ and keeps every atom of the type;
  ~readLammpsTrjreduced~ drops atoms outside the slice. An axis with
  ~lo == hi~ is unconstrained.

### Fixed

- The nucleation notebook rule declares ``figshare-incremental.json``
  as an output. A later ``test -s`` stamp cannot see a side-effect
  file because Snakemake deletes declared outputs before the job.
- The reproducibility DAG builds yodaStruct as ``require("dseams")`` and
  runs the five figshare deposits through that library. There is no
  in-tree ``yodaStruct`` binary.


## [2.9.1] - 2026-09-02

### Added

- OpenMP target offload for the Steinhardt kernel compiles and links with nvc++ 23.7 (`-mp=gpu`) against CUDA 12.2 on an NVIDIA A100-PCIE-40GB. The Catch2 suite is green, including the identity check that the device path matches the serial and threaded host paths bit for bit on the FCC lattice and on `input/traj/mW_cubic.lammpstrj`. `nsys stats --force-export=true` writes a non-empty kernel and memcpy summary. `SEAMS_OFFLOAD=0` still forces the host path.

## [2.9.0] - 2026-09-02

### Added

- `cage::Signature` names a polyhedron by its ring-size census (`sodalite` is `{4:6, 6:8}`). `cage::findBySignature` grows face-sharing primitive rings that close (every edge shared by exactly two faces). `seams cages --signature 4:6,6:8` or a named table entry (`sodalite|alpha|512|51262|hc|ddc`) prints the cage and atom counts. Named `hc` and `ddc` call `findHC` / `findDDC` so the vertex sets match those finders; a raw list `4:6,6:2` is the hexagonal prism.
- `topo::matchLibraries` names atoms against key libraries at several hop counts, the deepest library that holds an atom's key winning, and reports the depth that named each atom, so a molecule whose wide neighbourhood is disturbed still gets its name from the inner shells. Libraries record whether their keys carry vertex colors (`colors` in the header; an absent field reads as uncolored) and a colored library is refused against plain keys. `seams fingerprint --library` accepts a comma separated list and prints the per-depth counts. `site::guestOccupancy` places guests (methane, THF, ions) in enumerated cages by the periodic centroid of each cage's vertices and counts occupied, multiply occupied and free, the occupancy of a clathrate hydrate; `site::periodicCentroid` is the helper. `site::IonEnvironment` lists each ion's shell molecules and `site::shellRingCensus` counts the rings of the water network that pass through a shell, by size: how far the network survives around an ion. `seams cages --signature SPEC --guest-types T,U` places guests in the found cages and reports occupied, multiply occupied and free. `--per-atom FILE` on `cages`, `fingerprint` and `ions` appends a LAMMPS dump frame with one extra column (cage membership, topology class or library label, water and ion state) so OVITO or VMD color the trajectory by the engine's decision.

## [2.8.0] - 2026-09-02

### Added

- `topo::localKey` names the isomorphism class of an atom's rooted bonded neighbourhood within a number of hops (the nauty certificate with the center in its own color cell when nauty is linked, a Weisfeiler-Lehman refinement hash otherwise); `topo::fingerprint` keys a frame by the sorted refinement hashes and the primitive ring census, so relabelled configurations share a key. `site::ionEnvironment` classes ions by their first water shell against a per-atom ice flag. `seams fingerprint` and `seams ions` expose both; `seams cages --graph seeded --complete` turns on the ring completion; `--hops`, `--ion-types` and `--ion-cutoff` are new options. Vertex colors (atom types) partition the keys by species (`--color-types`). A `topo::KeyLibrary` collects the keys of reference structures under labels and names any atom whose key it holds; a key shared by several references carries all their labels. `seams fingerprint --emit-library LABEL` writes a frame's keys as library lines and `--library FILE` names the atoms of a frame by one. The readcon-core fallback follows the engine's library kind, so a static engine embeds the CON reader; CON and chemfiles input without their reader is refused instead of returning an empty frame.

## [2.7.0] - 2026-09-02

### Added

- `ring::seededCageAffiliation` takes an optional completion flag: `ring::ringAdjacentCompletion` fills the last vertex of any six-ring whose other vertices carry a cage label, iterated to a fixed point, separately for the HC and DDC labels. The rule is stated and proven in `lean/` (Mathlib): the completion is the least fixed point above the seed, empty on an empty seed, sound, and independent of visiting order; the edge-sharing rule it replaces is shown unsound on a five-vertex instance. `tests/walk_compare` walks a trajectory and prints per-frame CHILL+ and cage labels with their largest clusters. The reproducibility workflow moved to the `dseams2_repro` package.

## [2.6.0] - 2026-08-17

### Changed

- Meson links FlexiBLAS when pkg-config or libflexiblas is present, and falls back to the conda-forge libblas/liblapack ABI packages. The reproducibility campaign no longer configures in-tree Python; bindings come from pydseamslib on PyPI. The nucleation notebook reads CageScore fields. Figshare Lua demos resolve example_lua from yodaStruct.

## [2.5.0] - 2026-08-16

### Changed

- `--family` (default `waterIce`) is an input. Ice scores refuse non-water families and name the family. `seams cn --ions` is cage degree on `site::ionCloud`; `seams pairs` is the mutual-nearest contact-pair count, not ionicity. `seams domains` is the largest polar or apolar Stoddard component. `seams density-z` is type-resolved `rho(z)` with slab volume from dump H. Running CN and the first minimum of `g_IJ` come from `rdf::runningCN` / `firstMinimumBin`. Dump writers emit `xy, xz, yz` when the cloud carries tilt.

## [2.4.0] - 2026-08-16

### Changed

- Partial 3D site-site `g_IJ(r)` and coordination numbers under the dump MIC, with `seams rdf` and `seams cn`. Site chemistry is a `site::Table` of LAMMPS types and optional atom-ID overrides; `site::ionCloud` collapses each ion `molID` to one unwrapped COM vertex. Hydrogen bonds accept an explicit donor-H index set (`populateHbondsFromDonors`). `seams hbonds --donors` uses every hydrogen as a donor candidate; water cutoffs stay on that command and are not an ionic-liquid criterion. In-plane RDF normalization uses the dump-cell volume `|det H|` and the restricted-triclinic in-plane area `lx*ly`, not the particle AABB or bound-span product.

## [2.3.4] - 2026-08-16

### Changed

- Steinhardt, hydrogen-bond, and cluster wraps use the dump minimum image, not an independent-axis wrap on bound spans.

## [2.3.3] - 2026-08-16

### Changed

- Cutoff fallbacks and the skin Verlet refresh use the dump 3x3 minimum image, not a diagonal of bound spans.

## [2.3.2] - 2026-08-16

### Changed

- Cutoff lists take the LAMMPS dump 3x3, not a diagonal of bound spans. Device ice-score batches pass `lammpsBoxToLinkcell` when the dump tilt is present. `linkcell` wrap pin is v0.3.1.

## [2.3.1] - 2026-08-16

### Changed

- `neighList`, `halfNeighList`, and the in-plane RDF sampler use the vesin cell list (same helper as `neighListO`). Brute force remains the fallback. The GPU ice-score workspace is unchanged.

## [2.3.0] - 2026-08-16

### Changed

- The TUM ice score (mutual four-nearest graph, primitive hexagons, HC/DDC) runs as a device-resident frame batch when gpulite and `linkcell` 0.3.0 are present. CHILL and `q_{lm}` stay on the host. Runtime knobs are twelve-factor: `SEAMS_CONFIG` or `./seams.env`, then the environment, then CLI flags. `seams --print-config` dumps the table. Examples and the README use `seams` / `pydseams` / `require("dseams")`; the 2020 `yodaStruct -c` / `conf.yaml` surface is gone.
- The C++ API in the book is Doxygen via doxyrest (`api/index`).

## [2.2.5] - 2026-08-16

### Changed

- `subprojects/linkcell.wrap` is v0.2.4. A static `libyodaLib.a` no longer passes `liblinkcell.so` to `ar`. Wrap consumers link the static archive, so `pydseams.yoda` does not need `liblinkcell` at import time. Dump doubles parse with `strtod` on Apple libc++.

## [2.2.4] - 2026-08-16

### Changed

- Periodic *k*-nearest graphs via `d-SEAMS/linkcell` v0.2.2. `kNearestNeighbourList` / `kNearestNeighbourPair` write packed `n*k` nominations. Mutual and union come from one walk. The LAMMPS dump box is bound spans plus `xy, xz, yz`; `periodicDistSq` recovers H. Empty frames no longer abort the walker.
- Docs orgmode covers the `seams` CLI, the Nix flake, and the three-repo split. Tutorials use the live APIs.

## [2.2.3] - 2026-08-15

### Changed

- The `seams` CLI uses Argum, the same parser as eonclient. Help, errors, ice-type counts, and `--features` are colorized. `NO_COLOR` turns the colors off.

## [2.2.2] - 2026-08-15

### Changed

- The compiled Python surface is `pydseams.yoda`. Docs and the repro scripts use that name. `_core` remains an alias.

## [2.2.1] - 2026-08-15

### Added

- Flake-based Nix package for `libyodaLib` and the `seams` CLI
- (meson, not the CMake-era `yodaStruct` derivation).
- `nLammpsFrames` / `dropLammpsDumpIndex`: live dump session with a
- lazy `ITEM: TIMESTEP` offset table (LAMMPS `ReaderNative` cursor, chemfiles `read_step`, readcon frame offsets). Sequential `load_frame` walks no longer rescan prior snapshots.
- `forEachLammpsFrame`: OpenMP walk over a frame range. Each worker
- opens its own handle and seeks. `seams --frame N --last M --jobs J`.
- `SkinNeighborList`: vesin candidates at cutoff+skin, rebuilt on
- the Verlet trigger. `BondGraph` is chosen at runtime (`cutoff`, `knn`, `knn-union`). `seams cages --graph` adds `seeded`.

### Fixed

- LAMMPS readers bind `xu`/`yu`/`zu` and `xs`/`ys`/`zs`
- when `x y z` are absent (Niu/Parrinello TIP4P/Ice dumps).

## [2.2.0] - 2026-08-15

### Added

- `seams` CLI: `read`, `chill`, `chill-plus`, `cages`.
- This is the engine command line. Lua is the `dseams` library (yodaStruct repo). Python is `pydseams`.

## [2.1.2] - 2026-08-15

### Removed

- CMake-era Nix entrypoints (`default.nix`, `shell.nix`,
- `nix/yodaStruct.nix`). They still named the product `yodaStruct`. Build with pixi.

## [2.1.1] - 2026-08-15

### Fixed

- CHILL `isInterfacial` walks the four nearest neighbours, the same
- star as `c_ij`.
- CHILL `getIceType` / `getIceTypeNoPrint` send atoms without four
- recorded bonds to water, matching CHILL+.
- Seeded affiliation floods HC and DDC separately so an HC seed does
- not keep a DDC-only atom in the same H-bond component.

## [2.1.0] - 2026-08-15

### Changed

- The C++ engine is this repository. Front ends are not.

### Changed

- The `yodaStruct` Lua and Fennel CLI moved to
- https://github.com/d-SEAMS/yodaStruct . `-Dwith_lua=enabled` is now an error that names that repository.
- Python bindings remain in
- https://github.com/d-SEAMS/PydSEAMSlib (moved in 2.0.1).
- C++ `getCorrel`, `getCorrelPlus`, `getIceType`,
- `getIceTypeNoPrint`, `getIceTypePlus`, `getIceTypePlusNoPrint` and `reclassifyWater` return `void`. They already took the cloud by reference; the extra copy was the return. PydSEAMSlib still returns the object from `_core`.

### Added

- Incremental Franzblau rings, order-free HC/DDC affiliation, seeded
- hysteresis, Voronoi `c/2` certificate, scalar Steinhardt parameters, and the neighbour-list reverse-index that makes those paths linear.

## [2.0.1] - 2026-04-07

### Changed

- Build and CI fixes following v2.0.0 release.

### Fixed

- Python bindings moved to
- https://github.com/d-SEAMS/PydSEAMSlib . This repository is the C++ engine. The Lua CLI later moved to yodaStruct (2.1.0).
- Fix Eigen install path in wheel builds
- Fix macOS deployment target (bump to 14), remove --enable-new-dtags on macOS
- Regenerate pixi.lock for chemfiles compatibility
- Increase test timeout to 120s for bulkTUM tests on macOS
- Drop macOS x86_64 wheel builds (no macos-13 runners available)

### Changed

- Added release workflow for automatic Zenodo DOI minting on tag push

## [2.0.0] - 2026-03-22

### Changed

- This is a major release that modernizes the entire codebase.

### Changed

- Replaced Lua scripting interface with Python bindings via nanobind
- All C++ APIs converted from pointer to reference parameters
- Removed Nix build system in favor of Meson + pixi (conda-forge)
- License changed from GPL to MIT

### Added

- Python package `pydseamslib` with high-level `Trajectory` class
- O(n) cell-list neighbor search via vesin (optional, with brute-force fallback)
- SIMD-vectorized distance computation via Highway
- chemfiles integration for reading PDB, GRO, DCD, and 40+ trajectory formats
- readcon-core integration for reading .con format (eOn trajectories)
- Formal verification pipeline: SymPy symbolic proofs, Coq machine-checked
- proofs, Hypothesis property-based tests (32 properties)
- Comprehensive test suite: 21 Catch2 test binaries, 100% function coverage
- Binary wheels for Linux and macOS via cibuildwheel
- Cross-platform CI (GitHub Actions) for Linux, macOS, and coverage

### Fixed

- Fixed 5/9 incorrect elements in quaternion rotation matrix (quat2RotMatrix)
- Fixed division by zero in getAverageWithoutOutliers
- Fixed off-by-one in getAverageWithoutOutliers fallback loop
- Fixed XZ/YZ return order swap in projAreaSingleRing
- Fixed acos domain vulnerability in eigenVecAngle and angDistDegQuaternions
- Fixed iceCloud++ instead of iatom++ in cluster.cpp loop
- Fixed out-of-bounds in populateHbonds when molecule ID not in H-atom list
- Fixed out-of-bounds in populateHbonds when molecule has <2 hydrogen atoms
- Fixed writeLAMMPSdata accessing rings[0] before empty guard
- Fixed moleculesInSingleSlice overwriting inSlice from molecule-mate
- Fixed matchPrism/matchUntetheredPrism crash on failed basal ordering
- Fixed relOrderPrismBlock crash on symmetric (equidistant) prisms
- Fixed H-bond network duplicate entries from symmetric pair processing
- Fixed topoUnitMatchingBulk hardcoded template path (now configurable)

### Changed

- Required: Eigen 3.4+, BLAS, LAPACK, Catch2 3.6+, Meson 1.3+, nanobind 2.0+
- Optional: Highway 1.3+ (SIMD), vesin (cell-list), chemfiles 0.10+ (formats),
- readcon-core 0.5+ (.con format)
- Version 1.0.0 (2020)
- Initial release. See Goswami et al., J. Chem. Inf. Model. 2020, 60, 2169-2177.
