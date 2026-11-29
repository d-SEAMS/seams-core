.. Generated from the news fragments.
.. Edit the fragment, not this file.

2.14.4
------

Added
~~~~~

- Collective variables with analytic gradients for biased sampling and Markov state models. ``seams_switch_rational()`` is the PLUMED RATIONAL switch times a C2 taper to zero at d_max. A ``seams_cv`` handle fixes the candidate rings between neighbour-list rebuilds and returns soft primitive-ring counts by size, ring-atom counts, soft HC basal hexagon pairs, the squared radius of gyration and the gyration-ellipsoid volume of a cluster, and products of logistic state clauses, each with its gradient in the coordinates under orthorhombic and triclinic periodic boundaries. The ring counts, ring-atom counts and hexagon pairs are twice continuously differentiable for n >= 3, and for n = 2 with d0 = 0. The squared radius of gyration and the volume are smooth only for a compact selection of positive total weight, and the volume has a kink where the cluster becomes flat. A value or gradient outside double range is ``SEAMS_ERR_RANGE``, not a NaN or an infinity.

Changed
~~~~~~~

- The ``seams_neighbours_build`` reference states pinned frames for type 0. Type 99 on the mutual frames of the atoms (1, 1, 1) and (2, 1.2, 1.1) on the orthorhombic cell of edge 1e160 with origin (0, 0, 0), and on the triclinic cell of that edge with that origin and tilts 1, 0.5 and -0.25, returns ``SEAMS_OK`` and an empty list at cutoffs 0.5 and 3.5. Type 99 on that triclinic cell's cutoff graph at cutoff 0.5 returns ``SEAMS_OK`` and an empty list. When the orthorhombic cutoff graph bins a coordinate, the fraction is (coordinate - origin) times the binary64 reciprocal of the edge. When that fraction is outside [0, 1) it subtracts the floor. A result that is not strictly below 1, NaN included, becomes 0. For a pair the orthorhombic cutoff cell list visits, it keeps the neighbour only when the squared separation of the wrapped coordinates and a periodic cell shift is strictly below the squared cutoff, both computed in binary64. An overflowing square and a NaN square fail that test. Type 0 on (0, 0, 0) and (2e154, 0, 0), edge 1e160, origin (0, 0, 0), cutoff 3e154, returns ``SEAMS_OK`` and an empty list. ``seams_cv_needs_rebuild`` compares state only and does not bin the cell, writes stale only on ``SEAMS_OK`` and leaves it unchanged on any error, and its return list names the range error.

Fixed
~~~~~

- ``seams_cv_rebuild``, ``seams_cv_needs_rebuild``, ``seams_cv_value`` and ``seams_cv_states`` return ``SEAMS_ERR_RANGE`` with the linked-cell or minimum-image message when the cell is outside what those searches resolve, instead of ``SEAMS_ERR_INTERNAL``. A cell of edges 1e8, 1e8 and 20 makes ``seams_cv_rebuild`` report that the linked-cell mesh is too fine.

- The nanotube tutorial links each of the six yodaStruct iceNanotube example files, and the Rust API page links the published lib.rs source.

- Each seams output test case that writes files now uses a directory of its own, so parallel and repeated runs no longer share ``../output`` or fixed paths under the system temporary directory.

- Smooth collective variables bound ring and shortcut enumeration by the ring size and return a range error naming the step, ring, or path limit when a denser graph would pass it, instead of running without a bound. Any atom-type change marks a type-filtered selection stale. A gyration cluster whose smallest eigenvalue is at most 1e-10 times the largest has volume and gradient 0. Switch exponents above 4096 are rejected and the error names 4096.

- Parallel and repeated runs of the ``writeHisto`` test no longer share ``cij.txt``, ``q3.txt`` and ``q6.txt``, because each run works in its own temporary directory.

2.14.3
------

Added
~~~~~

- The ``with_openmp`` Meson option, a feature that defaults to ``auto``, builds every loop single-threaded without OpenMP when disabled, and stops the configure step when enabled and an OpenMP parallel region does not link.

- Fractional density profiles follow a triclinic cell axis or an arbitrary direction, with slab volumes taken from the cell. Pore profiles add a cell-edge axis and centre, cylindrical radial and azimuthal shells, and axial slabs, as number and mass density. A radial shell is the Voronoi cell of the perpendicular lattice clipped by the outer radius, times the pore-edge length. A crossing of that circle with a polygon edge is kept on the edge, including a crossing that lands on a vertex. Azimuthal sectors split a wedge, including a wedge of half a turn. Azimuth zero points along the perpendicular projection of the next cell edge, (axis + 1) mod 3. The radial coordinate is the distance to the nearest periodic image of the axis. Axis -1 selects the longest cell edge, and any other negative axis is rejected. r_max of zero covers the perpendicular face, and a negative r_max is rejected.

  Host-guest queries report the nearest framework site and contact counts by framework type. The distance is the triclinic minimum image. The shared helper is triclinicMinImage, also used by site distances, water selection, and the periodic distance functions, with the same refinement applied to batched, cached-frame, and 2D RDF (``rdf2::sampleRDF_AA`` / ``seams_frame_rdf2d``) distances outside the Smith ball. Outside the Smith ball it refines both the fractional wrap and, when linked, minimage's candidate. The cell is reduced by Lagrange and Selling steps, and each reduced vector is re-evaluated from its integer coordinates in the cell with an error-free dot product. A descent then runs over the shortest member of each coset of L / 2L, which contains every Voronoi-relevant vector, so the result is the minimum image on every LAMMPS-legal cell. That includes FCC primitive, tiny tilts, tilts at ``xy = lx/2`` and at the corner ``|xy| = |xz| = lx/2``, ``|yz| = ly/2``, and elongated cells. The descent starts from the fractional wrap when probes at 3/8 of each cell edge settle within three steps and at most one of the four probes at 3/8 of the cell diagonals does not, and from the Babai point otherwise. A binary64 result is kept only when little cancelled: the Babai step subtracted lattice vectors no longer than twice the wrap, a descent from the Babai point took at most two steps, a descent from the wrap took at most three steps, and the image is at least 1/16 of the wrap. Every other image is evaluated without cancellation error, from the recorded wrap steps with exact rounding errors or from its integer lattice coefficients with error-free products and compensated sums, and kept when it clears the Voronoi cell by more than its rounding. Near ties continue in extended precision until the norm stops falling, skipping a step that does not lower the norm for the next candidate. Non-finite inputs or intermediates, singular bases, and lattice coefficients at or above 2^52 report an error without poisoning the per-thread basis cache. On the cells in ``tests/test_pore.cpp``, the returned length differs from the exact minimum by at most 4 ulps of the wrapped length, 4 * 2^-52 * ``|wrap|``, and by at most ``1e-14`` relative. Those cells are 1200 with an edge aspect ratio up to 40, 3000 each at edge aspect ``1e3``, ``1e5``, and ``1e8``, and an aspect-``1e8`` cell whose wrap is about 4e7 times its image. A positive three-length box wraps each orthorhombic axis. A box with fewer than six values does not read tilt factors. A guest type equal to the framework type is an error. framework_type 0 keeps every other type.

  Mass density is the caller's mass unit per cubic Angstrom. A mass in amu is amu per cubic Angstrom, and multiplying by 1.66054 converts that density to grams per cubic centimetre. The library does not apply the factor.

Changed
~~~~~~~

- The linkcell subproject pin moves from the v0.6.0 tag to d-SEAMS/linkcell main. That commit has the CSR single-pass path, the macOS OpenMP search and runtime-path fixes, the Meson sanitize option, which links every consumer with the ThreadSanitizer runtime, and the cargo_profile option, which builds the release Cargo profile in a subproject on every Meson version. The wrap and the offline pre-seeds do not apply an exception-typeinfo patch, because the pinned linkcell carries that fix. The conda OpenMP patch and the macOS runtime-path patch are removed.

- The linkcell subproject pin moves from ``0bc73576ceb4ea79909a3ad7a7931275b59a9fe4`` to ``d-SEAMS/linkcell`` main at ``f5ea5d6f0cc490686daec5e8352fdee8bc9b2314``. That commit defines ``linkcell::Error``'s key function out of line in ``src/error.cpp`` and builds it as the shared library ``linkcell_eh`` (Meson ``eh_shared`` defaults to true; CMake ``LINKCELL_EH_STATIC`` is the fully static link). The wrap drops ``linkcell-exception-typeinfo.patch``, and the Nix, Yggdrasil and conda pre-seeds drop the same manual patch, because the pin already contains the fix. Every target that includes the C++ headers links ``linkcell_eh``, and libyodaLib keeps the one copy of the Rust archive. ``gen::mic::RangeError`` and ``pore::BoxError`` are dllexport from libyodaLib when ``SEAMS_EH_EXPORT`` is set and dllimport in every other translation unit, which is how the Windows build exports them; on ELF they stay one default-visibility typeinfo. The wrap and the Nix pre-seed still apply ``linkcell-omp-test.patch``, which sets ``OMP_NUM_THREADS=2`` for linkcell's cargo tests, because Nix's check hook would otherwise leave that two-worker check on one thread. Remove that patch when the pin sets the variable itself; ``f5ea5d6f0cc490686daec5e8352fdee8bc9b2314`` does not.

- The test suite keeps each listed input and its expected value on a shorter sample. Cage fuzz keeps the first 16 trials of seed ``20261101 + frames*9973 + trial*10007``, the eight half-box shifts, and the dense-graph rule. The ring oracle keeps the first 80 random graphs of seed ``20261121 + threads`` at one and four threads, plus the hand-built cycles, components, and ice lattices. Carried liquid frames are two consecutive frames, and the 7-frame crystal graphs, chill-plus, and the 6-frame drift stay. SIMD sizes, Ql reference values, XYZ error sentences, and tracked-file git outcomes are each one table. The frame tutorial check is removed because the interface, nucleation, and brine tutorial checks already run those mains. The science brine snippet is covered by the science tutorial check, which still requires hexagonal counts 733 and 741. Those frames are vendored and returned by an in-process ``urlretrieve``, and a checksum miss fails the run. Molecule stills are copied from vendored bytes, and the pixel compare stays.

Fixed
~~~~~

- The ``capi_sanitize=thread`` build sets Linkcell's ``sanitize=thread`` option, which rebuilds Linkcell, its Rayon pool and the Rust standard library with ``-Zsanitizer=thread`` (from the ``rust-src`` package in the pixi environment) and links the shared liblinkcell, so ThreadSanitizer sees the pool's handoffs and joins. ``capi_suite`` no longer reports every chunk the pool runs as a data race when other processes keep half the cpus busy and ``seams::team::run`` hands its stages to Linkcell.

- ``gen::mic::RangeError`` and ``pore::BoxError`` each have one default-visibility key function in libyodaLib, and ``linkcell::Error`` has its key function in linkcell's shared liblinkcell_eh. The C API, built with hidden visibility, therefore reports a minimum-image or linked-cell range failure as ``SEAMS_ERR_RANGE`` and a pore box failure as ``SEAMS_ERR_BOX`` on libc++, which matches ``typeinfo`` by address. ``exception_typeinfo`` builds a hidden-visibility shared library and fails if its ``typeinfo`` addresses differ.

- The exact minimum image checks that its starting image is a lattice translate of the pair's displacement, and starts from the displacement's own fractional wrap when it is not. With minimage 0.1.4 linked, its Euclidean image on a needle cell, such as edges 1e12, 1 and 0.4 with tilts of 0.3, is often off the lattice, and the tilted cutoff neighbour graph on that cell returned ``SEAMS_OK`` with pairs missing and extra. It now matches the build without minimage.

- A linked-cell search that cannot represent the frame's cell, because an edge needs more bins than linkcell allows or the cell is too large for its cell construction, is ``SEAMS_ERR_RANGE`` from the C API with linkcell's message, instead of ``SEAMS_ERR_INTERNAL``. The mutual neighbour graph and the other k-nearest paths on a needle cell, such as edges 2^30, 1 and 0.375, report it that way. A non-finite coordinate reported by linkcell is ``SEAMS_ERR_ARG``.

- libyodaLib no longer defines weak fallbacks for ``lc_set_threads``, ``lc_num_threads``, ``lc_set_places`` and ``lc_owned_mask``. Linkcell 0.6.0, the oldest supported release, exports all four, and against a shared liblinkcell the dynamic linker bound libyodaLib's calls to its own fallbacks, so the thread width never reached Linkcell.

- The macOS CI SDK archive is downloaded under ``RUNNER_TEMP`` instead of the source tree, so the checkout does not gain an untracked ``MacOSX11.0.sdk.tar.xz`` before the source-tree tests.

- With minimage linked, trajectory unwrapping, molecule centres, water orientation and dipole vectors, and ``seams_msd_push`` take a displacement past the Smith ball from the library's bounded lattice search, as in the build without minimage, instead of minimage's Euclidean image, which minimage 0.1.4 returns off the lattice on needle cells.

- With minimage linked, the threaded cell-list neighbour rows, the nearest unlike atom behind ``seams_contact_pairs``, the batched periodic distances and the pair loop of the RDF no longer take minimage's batched wrap as the distance. minimage 0.1.4 returns wrong wrapped distances on needle cells, some of them inside the Smith ball where the result was kept as exact. The distances now come from the library's own fractional wrap, and minimage's Euclidean image only starts the exact search past the Smith ball.

- With minimage linked, minimage's Euclidean image is re-evaluated from its own lattice coefficients before the exact minimum-image search, the way the fractional wrap is. minimage 0.1.4 drops a tilt near 1e-14 of an edge, and loses tens of roundings on needle and elongated cells, and the lattice check accepted those images, so ``gen::refineEuclidean``, the pore distances, the cached-frame distances and the 2D RDF returned an image off the lattice by that much. They now match the binary128 reference in ``tests/mic_oracle`` as the build without minimage does.

- A minimum-image range error, from a tilted cell whose minimum image needs a lattice coefficient at or above 2^52, a numerically singular cell, or a non-finite intermediate, is ``SEAMS_ERR_RANGE`` from the C API with the minimum-image message in ``seams_last_error()``, instead of ``SEAMS_ERR_INTERNAL``. Host-guest queries and the other pore calls report it the same way.

- The tilted-cell cutoff neighbour graph, CHILL, CHILL+, q4/q6 and the other paths through ``gen::refineEuclidean`` return ``SEAMS_ERR_RANGE`` on a cell outside the minimum-image range instead of keeping the fractional wrap. Keeping the wrap dropped about a fifth of the directed pairs, with ``SEAMS_OK``, on a needle cell with edges 1e17, 1 and 0.4 and tilts of 0.3, at every thread count. With minimage linked, its candidate outside the Smith ball is now refined by the same exact minimum image as the other distance paths, so that cell no longer returns a wrong neighbour graph in that build either.

- No OpenMP region in the library lets an exception escape any more. The primitive-ring search and its incremental updater, cage enumeration, affiliation and packing, the cage-topology, prism and fingerprint passes, the neighbour-list and cutoff-graph builders, the C API helpers, the 2D RDF, the shell matcher and the matrix product kernels now hand an exception, such as a failed allocation, to their caller after the region instead of terminating the process. The handler that keeps the first exception no longer takes a lock, and Eigen is built with ``EIGEN_DONT_PARALLELIZE``, so it opens no OpenMP region of its own.

- An exception inside a threaded neighbour, contact, CHILL, CHILL+, Steinhardt, bond-order, cage-matching, crystal-template or SOAP loop that measures minimum-image distances is returned to the caller once the loop ends, at one thread, at many threads and without OpenMP, instead of terminating the process. ``seams_contact_pairs`` on a cell outside the minimum-image range returns ``SEAMS_ERR_RANGE`` instead of aborting.

- ``seams_rings_labels`` and ``seams_rings_labels_n`` return ``SEAMS_ERR_RANGE`` when the prism pass meets a minimum-image range error, instead of returning the size and cage labels without the prism codes.

2.14.2
------

Added
~~~~~

- The stable C API (``seams_rings_from_csr``, ``seams_rings_winding``) and the language ABI (``seams_graph_rings``, ``seams_frame_ring_winding``) find primitive rings in a caller CSR graph. Directed edges are symmetrized, and with a periodic frame each ring reports its oriented winding along a cell axis and whether it is contractible.

- The stable C API (``seams_tetrahedral_order``, ``seams_lsi``) and the language ABI (``seams_frame_tetrahedral``, ``seams_frame_lsi``) compute Errington-Debenedetti tetrahedral order and the Shiratani-Sasai Local Structure Index for independent centre and partner selections. The four-nearest and cutoff-shell conventions are explicit, and a centre whose shell is too small gets NaN.

- ``LICENSE.note`` and ``AUTHORS`` give the licence and the authors of every part of the chemfiles build that d-SEAMS compiles and installs as ``libseams-chemfiles``, down to the molfile plugin files under their own terms, including the DESRES DMS reader, the CPMD and Gaussian log readers, the mmtf-cpp authors and the lzma SHA-256 authors. The Data Formats page lists each molfile reader with its authors and copyright holder, and lists every plugin that is not built.

- The chemfiles that d-SEAMS builds reads every VMD molfile format chemfiles 0.10.4 can compile and that returns atoms: 33 plugins and 37 formats instead of 3. Among them are PQR, XSF, Gaussian cube, AMBER7 restart and parm7, CHARMM coordinates, Maestro, VTF, DESRES trajectories and DMS, Gromacs g96, CPMD and Gaussian logs, DL_POLY, GAMESS, and VASP POSCAR, OUTCAR, XDATCAR and vasprun.xml. ``cmake/patches/chemfiles-0.10.4-molfiles.patch`` enables them in the Meson and CMake builds, and the DMS reader links the system SQLite3. Counting the frames of an AMBER7 restart no longer crashes, an AMBER7 restart with no atom count on its second line no longer hangs, and an empty file or a file in which a plugin finds no atoms is an error.

- The workflow rules ``h2h_release_build``, ``h2h_neighbours``, ``h2h_rings``, ``h2h_lanes``, ``h2h_asv``, ``h2h_inventory``, ``h2h_summary`` and ``h2h_campaign`` run the head-to-head campaign as one chain on one shared ``--core`` (``h2h_core``, default ``0``) with at least 12 interleaved rounds (``h2h_rounds`` and ``h2h_asv_rounds``, default ``12``), and write a done marker under ``bbdir-h2h/<stamp>/``. Running the ``h2h_campaign`` target on one core with ``h2h_stamp=<stamp>`` executes the chain; an interrupted stage resumes its run and skips the samples already recorded, and ``h2h_attempt=-2`` adds a suffix to the run ids, raw logs and done markers of ``h2h_lanes``, ``h2h_asv`` and ``h2h_inventory``.

- The head-to-head campaign times d-SEAMS against freud, OVITO, vesin, mdapy, pyscal3, rings-statistics-matter, SQQ, fastatomstruct and cycless for neighbour lists (a 3.5 A cutoff and the four nearest neighbours) and ring statistics on ice, mixed-phase, mW water and sII hydrate frames from 136 to 110592 molecules. ``scripts/h2h_campaign.py`` takes one sample per fresh process pinned to one required ``--core`` with single-thread environment variables and tool knobs and no warm-up call, interleaves the arms and the cells round by round with the odd rounds reversed, runs d-SEAMS twice in every cell as its own A/A band, records wall time, CPU time, peak resident memory, ``os_threads``, and ``calls_per_sample``, and checks round-0 neighbour-list outputs against d-SEAMS and (for ``cutoff`` and ``knn`` on frames up to 4096 molecules) against a brute-force minimum-image oracle; ring statistics (``rings``, because the oracle covers only quadratic minimum-image neighbour sets) and frames above 4096 molecules (``ice32768`` and ``ice110592``, due to quadratic runtime and memory cost) are excluded from the brute-force oracle and cross-checked against d-SEAMS. Its ``lanes`` subcommand runs the asv timing lanes with ``SEAMS_BENCH_PREWARM=0`` and records per-sample call and warm-up counts on every row, and the ``campaign_h2h`` suite exposes only valid head-to-head cells under asv. The record ``data/h2h-campaign/<stamp>.jsonl`` is append-only and carries the host id, pinned core, CPU model, lscpu summary, kernel, code revision, upstream base revision and commit tree on every row, and reports the actual observed OS thread counts from the record.

- The head-to-head campaign keeps fastatomstruct 2.2.0 selectable and times the release build of fastatomstruct 2.3.0 on King's rings and local q6.

- The head-to-head campaign times local Steinhardt q6 on ideal ice Ic at 1000, 10648 and 110592 molecules, at the same 3.5 A cutoff and the same pinned serial protocol as the ring cells.

- The ``ring_oracle`` and ``ring_oracle_python`` tests compare primitive and shortest-path ring sets, ring labels and cage counts against a brute-force enumerator. They cover random graphs, edge cases (lone atoms, repeated bonds, hubs, the max-depth boundary, rings across periodic boundaries), ice Ih, Ic, II and III cells, and hand-built prism and clathrate cages, across the C++ engine, the C API and PydSEAMSlib. ``scripts/gen_ring_oracle_cells.py`` regenerates the ice II and III cells from GenIce2.

Changed
~~~~~~~

- Configure keeps an installed chemfiles only when it has all 37 VMD molfile readers and counts the frame of an AMBER7 restart. An unpatched 0.10.x has three, so configure prints how many it has and which are missing, and builds the patched 0.10.4. The probe is built with the same prefix and compilers as the rest of the build, and a compile failure is reported separately from a crash in the AMBER7 restart, mmCIF or MOL2 read. No build links a chemfiles with fewer readers.

- ``seams`` reads the 33 VMD molfile suffixes (``.pqr``, ``.xsf``, ``.cube``, ``.rst7``, ``.parm7``, ``.mae``, ``.dms``, ``.g96``, ``.out``, ``.POSCAR``, ``.OUTCAR``, ...) with chemfiles. It read them as LAMMPS dumps and found no atoms. A ``.log`` path is GAMESS, a ``.xml`` path is VASP output, and a ``.out`` path is a CPMD log, not a LAMMPS dump. Gaussian logs are reached by format name, because ``.log`` is GAMESS.

- linkcell is the only neighbour backend and is always built; it needs linkcell 0.6.0, and ``subprojects/linkcell.wrap`` pins the v0.6.0 tag, the first release with ``lc_pairs_within_csr``. Every cutoff list (``neighListO``, ``halfNeighList``, ``getNewNeighbourListByIndex``, ``neighListPair``, the refill variants, ``reusedShellList`` and the ``SkinNeighborList`` candidates) comes from that threaded CSR query on orthorhombic, triclinic and open boundaries, and k-nearest lists come from linkcell alone. The vesin path, the in-tree cell lists, the in-tree k-nearest graph and the brute-force loops are removed, so ``-Dwith_linkcell=disabled`` is a configure error and the option is deprecated. The rows are the bytes the removed builders gave. A cutoff that is not finite and positive throws ``std::invalid_argument``, a coordinate that is not finite throws ``linkcell::Error``, a ``SkinNeighborList`` without a box throws, and the CHILL+ C entry points return nonzero with the message in ``seams_c_error()`` instead of letting the exception out.

- Public documentation now contains reader instructions and scientific results only. Maintainer workflows, repository policy, provenance pins, and video-production notes have moved out of the published manual.

- ``scripts/release_build.py`` also builds ``libseams``, ``bench_stages``, ``bench_ddc_ladder`` and ``bench_shell_scale``, the binaries the asv lanes run.

- ``tests/test_seams_input.cpp``'s ``seams_input`` suite passes all 77 test cases, but its total assertion count varies between runs. One case (``tests/test_seams_input.cpp:1190``, "replacing a dump during the index does not fault") races a background thread against 300 dump rewrites on the main thread and asserts once per loop pass the background thread completes, so how many passes finish before the main thread stops it depends on OS thread scheduling.

- The three large example trajectories now live in the public ``d-SEAMS/seams-core-inputs`` Hugging Face dataset. Benchmarks and documentation fetch them through ``input/fetch.py`` with SHA-256 verification, while the test suite uses small committed fixtures and remains offline.

Removed
~~~~~~~

- ``src/include/external`` is gone. ``cxxopts.hpp``, ``backward.hpp`` and ``rang.hpp`` are now Meson WrapDB wraps (``subprojects/cxxopts.wrap``, ``subprojects/backward-cpp.wrap``, ``subprojects/rang.wrap``), each requested with ``dependency(..., fallback: ...)``, so a system package satisfies them too. ``argum.h``, the CLI's locally patched argument parser, moved to ``third_party/argum/`` (see its ``NOTICE.md`` for the patch and why it is not wrapped); ``iralib_interf.h`` moved to ``src/include/internal/``. A new ``with_backward`` auto feature controls the pretty-stack-trace build. ``subprojects/packagefiles/backward-cpp`` overlays WrapDB's own ``backward-cpp_1.6-6`` packaging with its two upstream-crashing demo executables removed from ``meson.build``, since they otherwise build as default targets and fail to compile under ``-Dwerror=true``; the overlay stays applied under ``--wrap-mode=nodownload`` too, through the wrap's ``patch_directory`` key. The conda-forge recipe, the Yggdrasil build, and the Nix package all keep ``with_backward`` enabled and the packaged ``seams`` CLI still prints a backtrace on a crash: each pre-seeds ``subprojects/backward-cpp-1.6`` with the upstream v1.6 tarball plus that same packagefiles overlay before their network-free build step runs, so Meson resolves that one subproject from disk instead of needing a wrap fetch ``--wrap-mode=nodownload`` would otherwise forbid. ``tests/option_names.py`` resolves each WrapDB wrap's on-disk directory from its ``directory =`` key instead of assuming it matches the wrap's own name, since it does not for these three (e.g. ``backward-cpp.wrap``'s directory is ``backward-cpp-1.6``); and ``c_api_installed``/``seams_lang_pkgconfig`` now depend on the wrap's own installed ``libbackward-cpp``, since enabling ``with_backward`` by default means ``tests_do_not_rebuild`` would otherwise catch that lib as installed-but-untracked.

Fixed
~~~~~

- ``third_party/argum/LICENSE`` is upstream argum v2.9's BSD 3-Clause License, Copyright (c) 2022, Eugene Gershnik, the file ``argum.h`` names. The conda recipe, the Yggdrasil build and the Nix package record that licence beside the project MIT licence. ``tests/vendored_licenses.py`` requires the file, that attribution, and those packaging records, and it still requires ``third_party/csm/LICENSE.MD``.

- The asv lanes drop warm-up calls when ``SEAMS_BENCH_PREWARM=0``. ``CutoffIce`` and ``ChillPlusIce`` set one OpenMP and one Rayon thread before the library loads, so they no longer time an oversubscribed thread team on one pinned core, which cost about a hundred times the serial call on a thousand molecules. ``SEAMS_BENCH_PREWARM=0`` drops the setup warm-up calls of ``DdcArm``, ``LocalQl`` and ``OmpScaling`` and the per-operation warm-up call of ``OmpScale`` (``omp-session`` still runs eight timed calls of each of four operations per sample). The lanes that run a binary use the release build. An arm without a source, a binary, a frame or an installed tool skips with its reason, where it used to pass without running or fail the sample. ``h2h_literature`` takes the release library and the running interpreter by default, ``CageHeadToHead`` has one class per tool so that a missing tool skips only its own arm, and ``asv.conf.json`` benchmarks ``main``.

- ``subprojects/packagefiles/backward-cpp/backward.hpp`` is the header this repository used to vendor, matching upstream backward-cpp v1.6 plus the 27 commits after it. The wrap's ``patch_directory`` copies that file over the v1.6 tarball, and the conda, Yggdrasil and Nix pre-seeds copy the same overlay, so those builds compile that header.

- The brine pocket census reads ice flags only at water indices, and a frame with no ice counts all its liquid water as reservoir instead of returning an empty census.

- ``seams_chill_plus_graph_lammps``, ``seams_chill_plus_rule``, ``seams_q4_q6`` and ``seams_q4_q6_lammps`` return nonzero and set ``seams_c_error()`` when an argument is invalid or the neighbour search fails, instead of letting the exception leave the C call or returning without a message.

- Release-note verification renders each release draft in-process through the builder command instead of spawning a nested Python subprocess per release, keeping the changelog verification checks within their time limit under AddressSanitizer.

- A second fuzzing pass over the fixed readers found more crashes, now fixed with a fixture each under ``input/hostile/``: GAMESS gradient and coordinate rows past the atoms counted, BGF and XBGF records shorter than their columns and CONECT records past the bonds counted, VASP XDATCAR and POSCAR atom counts that overflow an ``int``, signed shifts in the js and Gromacs byte swaps, a LAMMPS dump without its ``NUMBER OF ATOMS`` item or with an atom id out of range, an MMTF transform matrix that is empty or short, TNG string blocks freed or filled with the wrong counts, a TNG file that declares far more particles than it stores positions for, a TRR frame with atoms but no positions, velocities or forces, an empty SMI square brace, a TPR function type outside the GROMACS table, and an extended XYZ comment with an ``=`` that has no name before it (the parser looped on it). TNG now refuses a frame set whose blocks leave a particle without values instead of returning uninitialised memory. The VTF reader no longer parses a line containing NUL differently on the second open of a file, which made ``nsteps()`` pass a null handle to the plugin; it now joins continuation lines ending in ``\``, which it never did.

- A fourth hardening and fuzzing pass under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer fixed all remaining memory leaks, out-of-bounds reads, integer overflows and hangs across the vendored chemfiles readers and bundled libraries, with regression fixtures under ``input/hostile/``: ``Molfile<F>`` now closes plugin handles with RAII when ``read_topology()`` throws from the constructor; ``gaussianplugin``, ``cpmdlogplugin``, ``gamessplugin``, ``gromacsplugin``, ``moldenplugin``, ``carplugin``, ``cpmdplugin``, ``vaspposcarplugin``, ``dmsplugin``, ``vtfplugin``, ``mdfplugin``, ``abinitplugin``, ``xbgfplugin``, ``ReadPARM.h`` and ``Gromacs.h`` release allocated handles, statements and buffers on error paths and guard null or out-of-bounds pointers; ``TNG`` uses RAII buffers, bounds compressed unpacking in ``coder.c`` and ``tng_compress.c``, bounds data-block allocations against file length, rejects non-monotonic frame-set navigation offsets and frees ``tng_gen_block`` and ``molecule_cnt_list`` on error; ``PDB`` guards empty ``atom_offsets_`` in ``CONECT``, nucleic ``O3'``/``O5'`` lookups, zero ``HELIX`` class and empty ``decode_hybrid36`` inputs; ``MMTF`` throws ``FormatError`` instead of asserting on ``atomSkip_ > id``, validates ``chainsPerModel``/``groupsPerChain`` totals and bounds MessagePack sizes; ``gemmi`` prevents signed integer overflow in ``atox.hpp`` and ``numb.hpp`` exponents; and ``CSSR``, ``SDF``, ``LAMMPSData``, ``MOL2``, ``AmberNetCDF``, ``XYZ`` and ``XTC``/``XDRFile`` guard short lines, empty splits, huge extended property repeat counts and integer overflows.

- Every format the chemfiles build enables was fuzzed under AddressSanitizer and UndefinedBehaviorSanitizer, and each crash, hang and sanitizer report is fixed in its reader. A truncated AMBER7 parm or parm7 file, a Gaussian cube with a huge atom count, an mmCIF row without its model column, a one-byte Maestro file, a PQR line that starts with NUL, a BINPOS atom count that overflows, and hostile DESRES, js, XSF, XBGF, CAR, DL_POLY, g96, TRJ, XTC, TRR, TPR, DCD, Amber NetCDF, CSSR, GRO, SMI, TNG and MMTF files are errors. A VTF reader that runs out of memory keeps its bond count, and the molfile and LAMMPS Data readers define ``S_ISREG`` where the C library lacks it (MSVC). Each fix has a fixture under ``input/hostile/`` that ``chemfiles_hostile`` reads.

- A text file with a line longer than chemfiles' read buffer keeps the right offset for the steps after it. The next frame of such an XYZ file was read from the wrong place, and an SMI file with such a line and a blank tail looped forever. The mmCIF writer prints ``?`` for an empty atom name or type, which the reader reads back as empty, so the row keeps its columns.

- VTF reads a declared atom count of any size that fits in the signed index and in the allocation, including the 201000, 330000 and 1000002 atom structures the 200000 ceiling refused. Extended XYZ keeps every property whose columns are on the atom line, including a 5000-wide SOAP vector, and reports a repeat the line does not carry. TNG XTC2 and XTC3 check every read and write against the packed length, and the Huffman decoder sorts code lengths the way upstream TNG does, so a valid BWLZH or XTC3 frame decodes and a short or unordered table fails cleanly. The run-length, LZ77, move-to-front and Burrows-Wheeler stages return an error instead of reading off their buffers, and the compressor allocates the packed block it measured. A DESRES trajectory opens from its directory or from the empty clickme.dtr inside it once the directory has the timekeys, frame files, metadata and .ddparams the DESRES reader expects; a clickme.dtr outside such a directory is refused and any other empty .dtr file is reported as empty. binpos rejects an atom count the file is too short to hold before allocating it, and a TNG particle array is sized from the decompressed block rather than from a 4096:1 ratio of the file. GAMESS refuses a log whose basis function count is negative or too large for the coefficient table it sizes, instead of allocating from it.

- A truncated InsightII MDF, an over-long AMBER7 parm token, a long or hostile VTF record, an AMBER7 restart whose atom count does not fit in the file, and a VMD Tinker file with that kind of count are errors. They used to crash or hang inside the molfile plugin. A header count larger than the file is an error for the other dense molfile readers too. A whitespace-only mmCIF, a LAMMPS Data file with no section, a LAMMPS atom count that does not fit, and an XDR record longer than the file (TPR, TRR, XTC) are errors as well.

- ``sinp::openFrame`` and ``seams_system_read`` now refuse chemfiles-only trajectory formats (``.pdb``, ``.gro``, ``.dcd``, ``.xtc``, ``.trr``, ``.nc``, ``.netcdf``, ``.tng``, ``.mmtf``) with ``chemfiles is not in this build; <ext> input needs it`` instead of falling through to the LAMMPS dump reader when built with ``-Dwith_chemfiles=disabled``, and ``trajectory_python`` asserts that refusal in chemfiles-off builds.

- A GAMESS log and a valid CPMD output read through chemfiles. The molfile reader passed a null QM timestep to plugins that parse each frame in ``read_qm_timestep_metadata``, which it never called, so both crashed; the Gaussian and Molden readers take the same guard. A CPMD output with an over-long version line is an error instead of a stack overflow.

- The vendored chemfiles ``span.hpp`` constructor omits its unused ``size`` parameter name under ``NDEBUG`` via ``cmake/patches/chemfiles-0.10.4-span-unused.patch``, and ``tests/ring_oracle.hpp``, ``tests/test_ring_oracle.cpp`` and ``tests/test_chemfiles_hostile.cpp`` cast signed indices to ``std::size_t`` or ``std::ptrdiff_t``, so Clang 21 and GCC 15 builds pass with ``-Dwerror=true``.

- Vendored Chemfiles installs its shared library when seams-core is built as a Meson subproject.

- Precompute exact periodic minimum-image bond vectors via ``gen::relDistFromPoint`` in ``chill::specializedChillPlus`` so triclinic cells use full tilt-aware MIC instead of orthorhombic ``mic1``, and clamp ``dz / r`` and zero-distance bonds in ``y3``.

- The chemfiles name-filter example in the CLI reference runs on ``input/traj/confined_water_40.xtc``, the committed three-frame confined-water trajectory with its same-stem GROMACS ``.gro`` topology.

- Unwrap cluster atoms in ``clump::recenterClusterCloud`` along a BFS spanning tree of the neighbour list ``nList`` rather than Stoddard's linked-list cycle, preventing clusters spanning more than half a box edge from being split across periodic boundaries.

- The Meson dist script does not run when seams-core is a subproject.

- Remove the trajectory dataset revision hash from documentation pages so only ``input/fetch.py`` stores it, and flag dataset revision hashes in source and rendered documentation checks.

- Split documentation reader-text checks from live package-registry validation. The offline check still parses install claims. Live registry claim checks run in a dedicated docs workflow job.

- Initialize ``ylm`` rows, divide by the count of non-zero-distance bonds, clamp ``cos(theta)``, and guard zero-norm denominators in ``chill::getq6``, and guard empty ``c_ij`` lists in ``chill::reclassifyWater``.

- The head-to-head campaign provenance check caches Git object and commit lookups per run, and the AddressSanitizer Python launcher drops the sanitizer preload for Git subprocesses so the check completes within its time limit.

- Files with ``.lammpsdata`` and ``.data`` suffixes use the Chemfiles LAMMPS Data reader. Frame counting validates the coordinate frame and reports failure for a malformed file.

- Reading a malformed ``.lammpsdata`` file, or one with an unrecognized header keyword line, is an error. Release builds of the vendored chemfiles 0.10.4 spun forever on such a file; a patch makes the reader throw a format error, and the system-library probe rejects a copy that still spins.

- Mutual and seeded graphs in the language bindings keep a pair only when its minimum-image distance is strictly inside the cutoff plus 1.5 Å. ``kNearestNeighbourList`` and ``kNearestNeighbourPair`` take that length only as a cell-size hint, and ``pairs_within`` applies the distance test in ``bond_list``, on the mutual chordless graph, and on the seeded cage graphs.

- On an empty frame ``seams_frame_q4_q6_chill`` returns zero counts. It now rejects a cutoff that is zero, negative or not finite.

- The Linux archive, conda recipe, and Julia build include the Linkcell licence for the neighbour backend compiled into libyodaLib.

- The glibc 2.28 release build gives the extracted source to the container user and replaces the packaged readcon checkout before pinning it.

- Campaign dry runs can plan on macOS. Recording timed samples still requires Linux CPU affinity.

- The bundled Linkcell build finds the OpenMP headers and runtime in the active conda environment on macOS.

- The bundled Linkcell adds the libomp runtime directory to Cargo-built Mach-O targets so they can load Conda's OpenMP library on macOS.

- The Nix package source includes ``scripts/dist_strip_vcs.py``, which Meson reads when it finds Python. The development shell omits the workflow runner that depends on the broken ``stopit`` package. Source snapshots preserve the tracked-file inventory used by the docs checks.

- The core Nix flake uses Nixpkgs 26.05 on Intel macOS, selects OVITO and Qt test wheels for each platform, and enables optional engines when Nixpkgs provides them for the target. The legacy Python wrapper in the Nix check uses the bundled Linkcell headers. The Nix build uses patched Chemfiles for trajectory reading and links the LAMMPS plugin against an MPI-enabled LAMMPS build.

- ``pixi run test`` and ``pixi run coverage-run`` now install ``pydseamslib`` (``dseams`` and ``pydseams``) automatically when missing before running the test suite, and the Python binding installer removes its temporary build directory on exit.

- The PLUMED 2.10 engine environment now includes pytest, so bindings configure in that lane instead of failing at configure time.

- The Python binding install script now runs in a source tree without ``.git``, such as an unpacked ``meson dist`` tarball: ``--if-missing`` reports that an existing install cannot be matched to that tree and reinstalls, and the install stamp records a null tree that no later ``--if-missing`` accepts.

- ``seams read`` exits 2 and prints ``cannot read <path>`` when a PDB, GRO, DCD, or ``.con`` path is missing, empty, a directory, or not readable, and when a type filter keeps no atoms. A file that opens and contains atoms is unchanged.

- The README names the public dataset and ``python3 input/fetch.py`` without repeating the dataset revision. The fetch helper keeps that revision in ``input/fetch.py`` and downloads it.

- ``seams_rings_labels`` and ``seams_rings_labels_n`` now label every six-ring of ideal ice Ih as a hexagonal-cage face (N/2 basal, 3N/2 prismatic) on the cutoff graph of an orthorhombic box. The label pass rebuilt its neighbour rows from the cutoff CSR without the leading self entry that the cage and prism tests skip, so each atom lost one bond: 668 of the 8192 six-rings of a 4096-molecule ice Ih cell came back as plain ``SEAMS_RING_HEXAGON``, and prism labels read the same short rows. Triclinic frames and the mutual graph were not affected.

- ``primitive::countAllRingsFromIndex`` with ``removeNonSPrings`` lists each ring once when a neighbour row repeats a partner, and no longer reads past an empty row. It now returns the same ring set as ``primitive::ringNetwork``, which already dropped repeats.

- The science tutorial check has a 600 s timeout and runs serially in AddressSanitizer builds.

- Refine triclinic displacements with exact Euclidean minimum-image reduction outside the Smith ball in ``passTilt`` (``src/cutoff_csr.cpp``) and in Steinhardt and CHILL/CHILL+ bond-vector kernels (``src/steinhardt_parallel.cpp``, ``src/bop.cpp``), and use ``floor`` for fallback cell counts in ``orthoChill``.

- Compute triclinic fractional coordinates ``(sx, sy, sz)`` before wrapping to ``[0, 1)`` in ``cutoffSolid`` and ``chill::q4q6ChillPlus``, so atoms shifted into periodic images outside the primary cell keep exact tilt coupling.

2.14.1
------

Added
~~~~~

- The linux-x86_64 tarball carries LICENSE and the license texts for Eigen, argum, backward-cpp, readcon-core, readcon-db, and the GCC runtime objects in its binaries.

- The release upload now checks the linux-x86_64 tarball in fresh Ubuntu
  22.04, Rocky Linux 9, and Debian 12 containers. Each check compiles
  ``docs/examples/quickstart.c`` with the ``pkg-config`` flags for ``seams`` and
  runs it on an eight-molecule ice frame.

Changed
~~~~~~~

- On glibc the first library call raises the heap trim threshold to 256 MiB and the mmap threshold to 32 MiB, so the buffers one call frees are reused by the next instead of being faulted in again. The same call varied by 10 to 30 percent between runs before. The setting is process-wide; ``SEAMS_MALLOC_TUNE=0`` skips it, and a caller that set ``MALLOC_*_`` or a ``glibc.malloc`` tunable keeps its own values.

- The k-nearest neighbour graph scales with OpenMP threads. linkcell 0.4.3 scatters the k-nearest mesh by bin owner, builds the graph rows and the CSR in the search's own parallel region and keeps a one-thread search on one thread; no OpenMP team is started for the call. Neighbour order is unchanged, ties included, at every thread count. On 110592-molecule ice Ic in the omp-scaling sitting of source tree 1c41a929, ``seams_neighbours_knn`` with four neighbours takes 40.6, 22.5, 13.0 and 7.9 ms at 1, 2, 4 and 8 threads instead of 58.2, 45.6, 37.0 and 33.2; on 884736 molecules it takes 62.5 ms at 8 threads instead of 279.8. In the same sitting OVITO takes 17.7 ms, mdapy 2.0.0 17.0 ms, freud 3.6.1 23.7 ms and pyscal3 4.1.0 103.5 ms for the same graph at 8 threads.

- The linux-x86_64 release notes record the glibc version, OpenMP runtime, pkg-config prefix, and binding versions measured for that build.

- Linux release binaries build inside manylinux_2_28 and need glibc 2.28 or newer.

- The linux-x86_64 archive loads the system OpenMP runtime (``libgomp1`` on Debian and Ubuntu, ``libgomp`` on RHEL).

- The pixi full-suite now fails whenever a test is skipped, so a passing
  run confirms that the required analyses and documentation checks all ran.

  ``-Dwith_lammps=enabled`` now requires the LAMMPS class headers needed for
  ``compute dseams``; Meson errors unless ``lammps_src_include`` points to
  matching sources.

- Rings with symmetry codes build the atom-to-ring index on the team and no longer copy a frame whose rings all have one size before the cage and prism passes. ``seams_rings_find`` on 110592-molecule ice Ic takes 31.3 ms at 8 threads instead of 36.6, 4.1 times faster than 1 thread instead of 3.5, and 302 ms instead of 358 on 884736 molecules. The 1-thread times are no slower, and every label is identical to the previous build at 1, 3 and 8 threads.

Fixed
~~~~~

- The sanitizer suite does not preload libasan into the test harness. Interpreter wrappers and the cargo test runner map it for the process that hosts libseams. Host shells, compilers, and ``mpirun`` do not inherit it. ``pin_host`` exports the runtime only to its MPI ranks, turns off Open MPI's memory patcher for that launch, and turns leak detection off for those ranks. Open MPI and PMIx keep allocations until the rank exits, and those frames are not added to the suppression list.

- The cage invariance fuzzer sizes its trial pool to the CPUs the process may run on.

- Ring and cage search diagnostics stay on the calling thread. Concurrent searches no longer share the process-global profile, phase and split records, and an OpenMP team copies the calling thread's flags when it starts.

- C API fuzzers built with ``b_sanitize=thread`` link ``-fsanitize=thread,fuzzer`` and the shared thread runtime.

- A ThreadSanitizer death fails the TSan C API suite. The suite runs with ``exitcode=0`` so that the libgomp barrier races do not fail it, and that was also the exit status of a FATAL, a CHECK failure or a deadly signal, in the suite and in each ``capi_cpp_ref`` it starts, so a crashed reference still left "capi suite ok". ``abort_on_error=1`` makes such a death SIGABRT, and ``tests/capi_tsan_gate.py`` passes the suite only on exit 0, a "capi suite ok" line, and no ThreadSanitizer output but data races among the main thread and the libgomp workers it started.

- d-SEAMS builds against an installed chemfiles 0.10.4 or a later 0.10 release, including the copy in Chemfiles_jll. The build finds it through ``-Dchemfiles_dir``, pkg-config or the CMake package. A cross build with ``-Dwith_chemfiles=auto`` that finds no chemfiles stops with an error that lists the places it searched, and never builds a copy for the build machine. The option ``-Duse_vendored_chemfiles`` takes ``auto``, ``enabled`` or ``disabled``. CMake builds take ``SEAMS_CHEMFILES_DIR`` and ``SEAMS_USE_VENDORED_CHEMFILES``. With an installed chemfiles 0.10.4, d-SEAMS refuses a MOL2 file with no counts line and an mmCIF file with no ``label_entity_id`` column and an unset ``label_seq_id``. Each gives a message where it used to crash.

- Malformed MOL2 and mmCIF files that chemfiles refuses now report a read error through the C API and every language binding instead of returning a frame with zero atoms.

- The documentation build rewrites sitemap entries to lowercase extensionless routes after the link and metadata pass, and video end cards no longer include publication-status text.

- The docs workflow check reads ``contents: write`` from the build-deploy job and stops at the next job.

- The docs publish job drew every molecule still twice at 4096 px and 256 samples, so Publish the book sat on the runner for hours. The delivered pictures are 2048 px, and a denoised 64-sample frame at that size matches the old stills. The job now stops if it runs for more than two hours.

- The k-nearest degree scan starts after the linkcell pool joins, so it no longer reads a row while that row is still being stored.

- The serial LAMMPS hook calls ``lammps_mpi_finalize`` after ``lammps_close``, which frees the ReadData and Run commands the stub would otherwise leave allocated. The MPI build still calls ``MPI_Finalize``.

- The fused k-nearest graph and linkcell's stage runner are used when that library provides ``lc_knearest_csr`` and ``lc_team_run``. A linkcell 0.4.2 build keeps the in-tree graph and the OpenMP stages.

- ``seams.pc`` and the other pkg-config files in the Linux tarball use ``prefix=${pcfiledir}/../..``, so the link line follows wherever the tarball is unpacked.

- The release recipe enables the .con reader when ``SEAMS_WITH_READCON=enabled``. A checkout that already contains the readcon wrap leaves the reader off, as does the conda-forge archive.

- ``seams_system_read`` in the Linux tarball reads .con files, because the release build turns the readcon reader on.

- Source archives now include every subproject, the patched chemfiles
  source, and pinned tutorial inputs, so users can build and test in
  offline environments.

- Library calls cope better when other processes keep the cores busy. Placement reads the threads other processes have runnable: beside a few it narrows the team to the free cpus and leaves it unplaced, and beside half the mask or more it leaves the team to the scheduler and runs the cutoff list, cutoff q_l, CHILL+ and the shell match as stages whose chunks linkcell's pool claims, so no stage waits for a worker the scheduler has parked. A lone team narrower than the mask is not pinned. Linkcell's pool keeps the requested width when the OpenMP team is narrowed, the k-nearest graph passes are handed out in parts, a full-width fork that waits out a time slice halves the team at once, and the frame calls of the R and Julia fronts narrow as the C API does. Beside an 8-thread spinner on 8 cores, the 884736-molecule k-nearest graph takes 114 ms bound and 110 ms unbound instead of 345 and 365 (OVITO 209 and 207), and on 110592 molecules 20.0 ms bound and 19.1 ms unbound instead of 54.5 and 59.1 (OVITO 28.2 and 28.3). q6 on 110592 molecules takes 12.2 ms bound and 11.1 ms unbound (OVITO 23.6 and 23.2).

- Worker placement now stays inside the host mask and is undone when the call returns. ``SEAMS_PIN=0`` leaves placement to the host. ``OMP_PROC_BIND``, ``OMP_PLACES``, ``GOMP_CPU_AFFINITY``, ``KMP_AFFINITY``, and a caller already bound to one cpu are left as the host set them. Several copies of the program share the mask in disjoint slices instead of all pinning worker i to cpu i.

- An unbound 8-thread team no longer stalls when another thread is runnable. When the team fills the mask on an otherwise idle machine, workers take one allowed cpu each unless ``OMP_PROC_BIND`` is already set, and linkcell's pool keeps that cpu list instead of inheriting the caller's pin. With only ``OMP_NUM_THREADS=8``, neighbours and q6 on 110592-molecule ice Ic take 2.4 ms each in one fresh process, ahead of the 13.0 ms (OVITO q6) and 17.0 ms (mdapy k-nearest graph) rival times.

- The in-situ reporter returns the five-item descriptor tuple required by OpenMM 8.0.

- The default pixi environment installs OpenMM on macOS, so the OpenMM engine page and the engine walkthrough run it there. The two scripts load ``e2e_common`` by file. ``engines/openmm`` on ``sys.path`` imported as an empty package and hid the missing module until ``import openmm.app`` failed.

- The four-process placement check runs on a four-cpu mask. Each process keeps one cpu, and a sample counts that cpu. A lone process still has to show two cpus in the same sample.

- ``pin_host`` is registered on Linux only. It reads cpu masks with ``sched_getaffinity`` and the proc filesystem, and the placement it checks exists only on Linux. On macOS it stopped at the missing ``libyodaLib.so``, and it could not have passed with the dylib either.

- The 2.14 release-notes page title names 2.14.1 instead of 2.14.0.

- The science tutorials and the science snippet pages run the Julia and R tutorials from the bindings they moved to. With ``julia`` on PATH, the Julia leg runs ``examples/science_tutorials.jl`` of the developed Dseams.jl against this build's libseams; with ``Rscript``, the R leg runs the ``examples/science_tutorials.R`` that the installed dseams package carries. They ran ``docs/examples/science_tutorials.jl``, ``science_tutorials.R`` and ``science_r.c``, which left with the bindings, and failed wherever Julia or R was installed. A missing Dseams.jl or dseams fails the tutorial and names the binding.

- The science tutorial check keeps a 180 s timeout, and allows 900 s when ``b_sanitize`` is set. Alone under AddressSanitizer the tutorial takes about 24 s; in the full sanitizer suite it shares the cores and takes more than 180 s.

- The sH cell header snippet compiles with the C compiler the build was configured with, and without the suite's library path, so the loader opens the libc that compiler linked.

- ``scripts/sanitize_thread.sh`` links with the host ``ld``. The conda ``ld`` took ``libdl.so.2`` from the conda sysroot and libc from the host, so meson rejected ``-fsanitize=thread``. ``scripts/build_tsan_openmp.sh`` builds Archer from the LLVM release that matches clang. A libomp from an older release left ``__kmpc_dispatch_deinit`` undefined when the tests loaded it.

- A ThreadSanitizer build gives plumed, gmx and lmp the unsanitized plugin, because those hosts cannot map ``libclang_rt.tsan``. Interpreter shims map that runtime before they dlopen ``libseams``.

- Replaying the video tapes compares the replayed output, the seams census and the rest of the run with recorded.txt, and no longer treats a LAMMPS warning or its docs URL as part of that result.

- ``chill::cutoffSolid`` calls ``seams::ylm::ylmAdd8`` only when ``SEAMS_YLM_AVX512`` is set. That function is built only on x86-64. The call used to stay in the binary at -O0 on every other machine, and a debug macOS arm64 link failed with the symbol undefined. ``ylm_add8_o0`` compiles that file at -O0 without the flag and rejects an undefined ``ylmAdd8``.

2.14.0
------

Added
~~~~~

- The manual has a Use with AI assistants page. skills/d-seams/SKILL.md tells an agent how to install the engine and call it, and llms.txt links the Markdown twin of each page.

- The binding-overhead session times each language wrapper of read, k-nearest neighbours, q6 with q6bar, CHILL, and primitive rings on ice Ih, and records the median and interquartile range.

- A CI job compiles the library sources PydSEAMSlib and dseams-r build under Clang 22 with ``-Wsign-conversion -Wunneeded-internal-declaration -Werror``, once without OpenMP or any optional backend and once with them, and builds those libraries with ``-Dwerror=true``. The compiler-warnings workflow also runs on ``release/**`` branches.

- The installed C library reads frames from arrays and files. Callers can build neighbour lists and primitive rings, evaluate q3, q4, q6, and q6-bar, and run CHILL, CHILL+, cages, the shell classifier, and the brine front. ``seams.pc`` and ``seams-config.cmake`` ship with the library, and ``examples/c`` builds against that install.

- ``Frame.cages_by_signature`` takes ``edge``, and Lua ``dseams.cages_by_signature`` reads ``edge`` from its options table. Both call the same window as ``--cage-edge``: empty keeps ``2.65,3.15``, and ``none`` leaves the cage bound to the face census. The C entry for the libseams path is ``seams_signature_cages_edge``. ``seams_frame_signature_vertices_edge`` returns the vertices of that window.

- ``capi_abi_2_13`` holds ``libseams_lang``, the C interface of the 2.13.0 release (``seams_lang.h``), to that release's ABI: it compares a debug build of the library with the libabigail corpus in ``scripts/abi_2.13.0_seams_lang.abi``, passes functions added since, and fails on a removed function or a changed signature. ``capi_abi_2_13_selftest`` edits copies of the corpus to prove both failures are caught. The ``capi-abi`` CI job runs both. Without ``abidiff`` they are skipped.

- ``capi_abi`` compares libseams type by type with the 2.14.0 ABI 1 corpus through libabigail's ``abidiff`` when it is installed, and passes only added functions. The ``abi`` pixi environment provides ``abidiff``, and the ``capi-abi`` CI job uses it. Without ``abidiff``, or with one too old to read the corpus, that step is skipped.

- Julia, R, and C++ call the analyses ``seams.h`` now exports. Julia uses ``ccall`` on ``libseams``. R keeps the ``libseams_lang`` frame API and adds a C shim. ``seams.hpp`` is a header-only RAII wrapper whose exceptions carry ``seams_handle_error``.

- The Rust, Fortran, and Python ctypes bindings call the analyses ``seams.h`` now exports, including frame reading, CHILL, Steinhardt parameters, cages, neighbour lists, the RDF, hydrogen bonds, density, the fingerprint, prisms, and the monolayer.

- ``capi_docs_complete`` fails when a function in ``tests/capi_symbols.txt`` lacks a ``seams.h`` doc comment with a brief, every parameter, the return codes, thread safety, and ownership for pointer arguments, or when its C API page section is missing or differs from that comment. ``capi_docs_selftest`` removes each of those pieces from a copy of the header or page and requires the check to report it.

- ``docs/examples/c/`` holds one short C program per C API family: neighbours, rings, CHILL+, q4 and q6, cages, and errors. Each checks its own results on the in-tree ice Ih fixture, and ``capi_example_<family>`` compiles it as C11 with ``-Wall -Wextra -Wpedantic -Werror`` and runs it. The C API page includes all six.

- C API: ``seams_system_set_positions`` overwrites the coordinates, and optionally the cell, of a stored frame, and ``seams_system_box``, ``seams_system_positions``, ``seams_system_types``, and ``seams_system_ids`` copy the stored frame back out through a const handle. ``seams_system_set_atoms`` reuses the storage of the frame it replaces, and keeps the id index when the ids are 1 to n, so loading 110592 atoms costs about the same as building the frame in C++.

- ``-Dcapi_fuzz_coverage=true`` instruments this project's code for libFuzzer under clang, so the fuzzers see coverage inside ``libseams`` and not only in the harness. Subprojects stay uninstrumented, so their examples link without a sanitizer runtime; with sanitizers or coverage on, clang links the shared libraries with ``-z undefs`` and leaves the runtime's symbols to the executable.

- ``capi_installed_examples`` installs libseams into a staging directory and builds the six family examples in ``docs/examples/c`` out of tree against it, once with the flags from ``pkg-config seams`` and once through ``find_package(seams)`` with the new ``docs/examples/c/CMakeLists.txt``, both as C11 with ``-Wall -Wextra -Wpedantic -Werror``. Every binary must load the installed ``libseams.so`` and pass its own checks.

- ``seams_c_last_stages`` returns the wall seconds of the last ``seams_cutoff_csr`` or ``seams_ql_cutoff`` call on the calling thread, split into point-cloud conversion, cutoff-list build, q_l and copy-out.

- ``capi_reload_fuzzer`` drives ``seams_system_set_atoms``, ``seams_system_set_positions`` and ``seams_system_stage_positions`` with random atom counts, NULL pointers, wrong lengths, NaN and infinite values in both reload modes, and reads the frame back after every call. Under clang the libFuzzer harnesses are built with ``-fsanitize=fuzzer`` and the ``capi_sanitize`` sanitizer.

- ``-Dcapi_sanitize=address,undefined`` builds the C API suite under ASan and UBSan at once, and every UBSan build also checks float-to-int overflow, which GCC leaves out of ``-fsanitize=undefined``.

- C API: ``seams_last_error_message``, ``seams_system_natoms``, ``seams_neighbours_nrows``, ``seams_rings_nrings``, and the length-checked ``seams_chill_plus_n``, ``seams_q4q6_n``, ``seams_rings_labels_n``, and ``seams_rings_histogram_n``. Every public declaration in ``seams.h`` now has a Doxygen block with parameters, ownership, thread safety, and an example.

- ``bench/capi_thread_scale.txt`` records ``capi_thread_scale`` on a release build. At 8 threads the cutoff-list build is about 60% of ``seams_ql_cutoff`` and 74% of ``seams_cutoff_csr``, and the serial point-cloud conversion about 15% and 18%.

- ``capi_thread_scale`` runs ``seams_cutoff_csr`` and ``seams_ql_cutoff`` at 1, 2, 4 and 8 OpenMP threads on 110592-molecule ice Ic, requires every width to return the one-thread bytes, and logs the per-stage times.

- Saved trajectories other than CON are read with chemfiles, including xyz, a LAMMPS dump, gro, pdb, dcd, xtc and Amber NetCDF. A selection expression names water oxygen and hydrogen. The dependency is optional and on by default.

- codemeta.json records the release beside CITATION.cff, and context7.json names the documentation folders an index should read.

- Every target, tests, benchmarks, bindings, engines and subproject examples included, builds under Clang 21 with ``-Dwerror=true``, and a CI job builds that configuration and runs the suite on it.

- Add pinned head-to-heads of 5^12 cages against ClavisCage TRACE and of q4, q6 and coordination against PLUMED.

- A top-level Comparisons page links the OVITO FindRings, freud, SQQ, and PLUMED head-to-head results already recorded in this book.

- A linux-64 pixi environment, ``cycles``, holds Python 3.13 and ``bpy`` 5.3 for the Cycles molecule stills. ``pixi install -e cycles`` is enough: the molecule renderer finds that interpreter without ``MOLECULES_BPY``. A missing ``bpy`` interpreter is reported instead of silently substituting another renderer. The environment adds lock entries and leaves the default environment's solve alone.

- Added ``seams_system_set_hydrogen_frame`` and ``seams_directed_hbonds`` so a frame can be built from a heavy-atom cloud plus a separate hydrogen cloud, with per-atom types and molecule ids, and so directed donor-hydrogen-acceptor edges can be counted for one donor type set and one acceptor type set. The angle is acceptor-first (0 degrees is linear). The same calls are on the C++ wrapper, ``seams_frame_from_hydrogen_cloud``, and ``seams_frame_directed_hbonds``.

- The docs build writes a description, a social card, and JSON-LD on each page, plus sitemap dates, robots.txt, a 404 page, a Markdown file beside each HTML page, and llms-full.txt.

- The documentation landing page names the d-SEAMS 2.0 paper, Incremental ring and cage algorithms for ice structure analysis, by Rohit Goswami, Amrita Goswami, Ruhila Goswami, and Jayant K. Singh, and cites the 2020 JCIM paper for the software.

- Each engine runs for 200 steps on ice and liquid (mW in LAMMPS and in LAMMPS with ``fix plumed``, TIP4P/Ice in GROMACS, in ``gmx mdrun -plumed`` and in OpenMM), dumps the coordinates d-SEAMS classified with their labels, and requires ``seams chill-plus`` to give the same label to every site of every frame. The reproducibility recipe writes the measurements to ``data/engines-e2e.csv``.

- CI builds each engine plugin against the conda-forge engine and runs its ``engines-e2e`` tests, with LAMMPS on one and two ranks; a skip fails the job.
  The PLUMED checks take the ``libplumedKernel.so`` beside ``plumed`` when ``PLUMED_KERNEL`` is unset, and ``gromacs_plumed_e2e`` reads the action log from ``PLUMED.OUT`` under GROMACS 2025 and later.
  C and Fortran snippets link against the patched chemfiles meson builds when the system one is rejected.

- The mW front speed was measured again under the other readings of L and tau, under Lechner-Dellago q6, on the three faces, and at a 5 fs step.
  The one-front speed is a quarter of Espinosa et al. Table I at both 240 K and 260 K, and it matches the primary-prism markers in Shi et al., J. Chem. Phys. 162, 054714 (2025), Figure 3.
  Equation 2 is unchanged.

- The secondary-prism speed is reported under equation 2 and under the solid-count slope, on the 4000-molecule cell.
  The 2015 CHILL+ thresholds are unchanged.

- Local q4 and q6 on the cutoff shell use the solid-harmonic kernel from ``seams steinhardt``, ``seams_q4_q6``, and the Python, R, and Julia ``q4_q6`` fronts.

- ``seams_frame_chordless`` lists the chordless cycles of one size on a ``libseams_lang`` frame, with the same rows as ``seams_rings_chordless`` on that frame. ``seams.hpp`` returns them from ``Neighbours::chordless`` and ``rings_chordless``.

- Each language front reports rings, cages, signature cages and symmetry, and every binding exercises those calls.

- Every target also builds under GCC 15 in release mode with ``-Dwerror=true``, and a ``gcc15-all`` CI job next to ``clang21-all`` builds that configuration and runs the suite on it.

- The mW one-front speed was measured on the basal, primary-prism and secondary-prism faces from 220 K to 265 K.
  A Wilson-Frenkel curve is fit to the count-slope estimator on each face.

- Added a stable per-frame hydrogen-bond edge export to the C API (``seams_hbond_edges``) and ``libseams_lang`` (``seams_frame_hbond_edges``), including deterministic row ordering by ``(donor, acceptor, hydrogen)`` and optional hydrogen/geometry fields, and added ``seams_quenched_analysis``, a callback-driven raw-vs-quenched frame analysis entry point that runs CHILL+, primitive ring counts, and H-bond analysis on callback-returned coordinates, then reports per-frame H-bond edge, ring-count, and classification deltas.

- TIP4P/2005 ring updates at 0.01, 0.1 and 1 ps stay inside the hop ball and match a full search. The strict seeded graph is 8.3, 3.3 and 2.6 times a rebuild.

- Fortran callers use a ``seams`` module of derived types with final procedures, allocatable results, and an optional ``stat``/``errmsg`` pair (d-SEAMS/dseams-fortran), and Lua callers get a Fennel module, a rockspec, and LDoc comments (d-SEAMS/yodaStruct). The numbers match the existing tests.

- ``pydseams`` in ``pydseamslib`` 2.14.0 has the documented Frame handle.
  ``pydseams.read``, ``from_ase``, ``to_ase``, ``to_solvis``, ``chill_plus``, ``cages``,
  ``cages_by_signature``, ``steinhardt``, ``rdf_2d``, ``monolayer_rings``,
  ``find_prisms``, and ``pydseams.band.ring_census`` call ``libseams_lang``.
  The tutorials keep those calls.

- A running molecular dynamics calculation can call the in-situ engine on
  each frame it chooses.
  The engine reports the primitive ring census.
  It also reports the published common neighbour ice labeling (CHILL)
  labels.
  The cage flags cover hexagonal and double-diamond cages.
  LAMMPS, GROMACS, OpenMM, i-PI, and the Atomic Simulation Environment
  attach through optional adapters.
  -Dplumed=enabled now errors. Live analysis does not use PLUMED.

- Live analysis for LAMMPS, GROMACS, and OpenMM calls the library.
  The LAMMPS plugin and the in-tree package share one fix.
  GROMACS uses a module inside mdrun.
  OpenMM uses a reporter.
  Chemfiles reads the saved trajectory.

- ``interface_order wc`` reports a Willard-Chandler width on the crystal center of mass.
  ``input/interface/campaign.py`` grows the shipped mW slab at several temperatures and seeds.
  The 2015 CHILL+ thresholds are unchanged.

- ``interface_order`` compares the Nguyen and Molinero 2015 CHILL+ rule with the OVITO 3.17.2 rule on one frame or a short trajectory.
  The thresholds are unchanged.
  A square, pentagonal or hexagonal nanotube is labeled by its prism blocks, and a honeycomb sheet by its polygon or bilayer rings.

- Meson builds ``compute dseams`` as ``dseamsplugin.so`` for LAMMPS ``plugin load`` when the LAMMPS class headers are installed. The compute takes ``cutoff``, ``graph cutoff|mutual`` and ``rule published|ovito``, and logs its call count and seconds per call when LAMMPS deletes it.

- ``-Dlammps_src_include=DIR`` builds ``compute dseams`` against conda-forge LAMMPS, which installs ``library.h`` without the class headers. ``scripts/fetch_lammps_headers.sh DEST`` checks out ``src`` of the release that ``lmp`` reports and prints the directory.

- Python, Julia, Rust and Fortran call the C API. Python reads NumPy arrays in place and accepts ASE and MDAnalysis frames. Julia uses ccall. Rust splits the raw FFI from the safe crate. Fortran binds the same symbols with iso_c_binding.

- Orthorhombic frames are cut by linkcell's weighted recursive coordinate bisection of the cell grid. The halo is the stencil painted while walking the cells a rank owns, and the same cut is reused on the next frame of that size. Neighbour rows, CHILL+, q6 and primitive rings keep their scratch across that repeat, and the ring search answers a length-2 shortcut that passes below the source.

- Add a pinned head-to-head of cutoff neighbours, q4, q6, diamond, rings and local symmetry against mdapy, pyscal3, vesin, IRA and SQQ.

- Add optional IRA, SOFI and spglib symmetry reports for ice shells, hydrate cages and rings.

- ``require("dseams")`` is a Lua 5.4 and LuaJIT module over ``seams.h``, with userdata handles and a Fennel wrapper on the same module. Reading, CHILL, Steinhardt parameters, cages, neighbour lists, the RDF, hydrogen bonds, density, the fingerprint, prisms, and the monolayer call that header.

- The Lua binding (d-SEAMS/yodaStruct) finds the Lua 5.4 module through the ``lua`` pkg-config name that conda-forge and Homebrew use, builds ``dseams_ffi.lua`` by default, and fetches the Fennel 1.5.3 compiler with a checked sha256 when none is installed.

- The Rust bindings are the crates ``dseams-sys`` and ``dseams`` (library names ``seams_sys`` and ``seams``), built from the sources in d-SEAMS/dseams-rs. ``dseams-sys`` compiles a bundled C API by default and links an installed ``libseams`` with the ``system`` feature. The Fortran module is available as the fpm Git dependency ``dseams`` from d-SEAMS/dseams-fortran. The Lua 5.1 to 5.4 and LuaJIT source is available from d-SEAMS/yodaStruct and provides ``require("dseams")``.

- Direct-coexistence mW growth is scored on basal and secondary-prism slabs of 8064 molecules at 1 bar.
  The 2015 CHILL+ thresholds are unchanged.

- A nucleation-pathway census reports primitive rings by size, both CHILL+ rules, Lechner-Dellago q6-bar, and diamond symmetry labels on every frame.
  The CHILL+ staggered and eclipsed edges are unchanged.
  Largest-cluster size and the Ic/Ih fraction are recorded for each definition.
  ``nucleation-pathway`` writes the table. ``input/nucleation/regenerate.py`` rebuilds the short mW quenches outside the work tree.

- Library calls narrow their OpenMP team when other processes hold the cores. Beside an idle resident 8-thread OpenMP team in its default wait, 8-thread CHILL+ on 110592-molecule ice Ic took 74 ms and now takes 7 ms, and the shell match went from 76 to 9 ms, with idle-machine times unchanged. ``SEAMS_FAIR_WIDTH=0`` keeps the requested width.

- ``DseamsReporter`` writes its ``dump`` argument: each report appends a LAMMPS dump frame of the classified sites with their CHILL+ labels. ``seconds`` and ``calls`` time the reports. Callers that passed a placeholder name now pass nothing.

- Primitive rings are the Franzblau shortest-path census. OVITO FindRings is a subset: K2,3 has three chordless 4-rings and FindRings reports two, and every ring on the 864-atom interface frame at 3.5 Å is primitive.

- Meson options ``-Dwith_blas``, ``-Dwith_readcon``, and ``-Dsystem_libseams``. The last builds only the ``dseams`` module against an installed ``libseams``.

- A Reproduce the paper catalog lists each seams-core figure and table with the command, input frame and printed numbers. Small analyses run by default, while ``-Dpaper_full=true`` enables the full set. Each head-to-head names its result table.

- ``seams chill`` and ``seams chill-plus`` take ``--per-atom FILE`` and append a LAMMPS dump frame with a ``label`` column, the CHILL or CHILL+ class of each site. Workers under ``--jobs`` append whole frames.

- The PLUMED SEAMS collective variable reports q6, the CHILL+ ice fraction and the six-ring fraction, and a restraint can bias q6.

- The PLUMED ``SEAMS`` action takes ``MODE=all|q6|q6bar`` and ``DUMP=file``. ``MODE=q6`` and ``MODE=q6bar`` compute only the mean local q6 or the mean q6-bar, without CHILL+ or the ring search. ``DUMP`` appends the coordinates handed to d-SEAMS and the per-atom value, plus the CHILL+ label under ``MODE=all``.

- The PLUMED q6 comparison runs ``Q6``, ``LOCAL_AVERAGE`` and ``LOCAL_Q6`` beside d-SEAMS ``q6`` and ``q6bar`` through ``SEAMS`` in ``plumed driver`` on the same mW ice/liquid frames at 4096 and 110592 molecules, serial and with 8 threads, and records per-atom agreement and seconds per frame. The asv benchmark times the same decks.

- The Python Frame reference runs ``read``, ``steinhardt``, ``ring_census``, ``rdf_2d``, ``monolayer_rings``, ``find_prisms``, ``to_ase``, and ``to_solvis`` on ice Ih and shows each result.

- seams_frame_q4_q6_chill and the Python wrapper write q4, q6, q4-bar and q6-bar together with the published CHILL+ labels.

- The R package ``dseams`` (d-SEAMS/dseams-r) builds as a self-contained source package that carries its own copy of the engine, or links an installed ``libseams_lang`` through ``SEAMS_LIBDIR`` and ``SEAMS_INCLUDE``. The Julia package ``Dseams`` (d-SEAMS/Dseams.jl) takes its engine from ``libseams_jll``, or from the ``libseams_lang`` that ``SEAMS_LANG_LIB`` or ``Dseams.set_library!`` names. ``packaging/yggdrasil/L/libseams`` in this repository is the Yggdrasil recipe for ``libseams_jll``.

- One sitting retimes neighbours, q4, q6, CHILL+, rings, symmetry and hydrate cages at 110592 and 884736 molecules on one thread and on eight. The measured lines are published with the comparison results.

- Add ``seams_rings_chordless``, which lists every chordless cycle of one size (3 to 12) in a neighbour graph as sorted canonical rows, the same for any thread count, with per-atom counts. It meets two induced half-paths in the middle, and the six-ring census in ``bench/ring_ice.c`` now calls it: 3.1 ms instead of 20.6 ms on 4096 mW molecules, one thread.

- ``bench_rings_h2h`` times primitive rings against OVITO FindRings with the cutoff graph outside the timer. A small-graph test checks that census against a brute-force cycle list.

- seams rings prints the primitive-ring census by size. seams prisms counts perfect and imperfect prisms of size 3 to 6. seams cluster prints the largest domain, the subset, and whether it percolates.

- The ice label is the residual of the seventeen-atom shell after the optimal rotation and scale. The shell is the four bonded neighbours and each of their bonded neighbours.

- science::layersOf bins published CHILL+, the shell label and q6 along the interface normal. science::criticalSize is the mean size of the band around the smallest largest cluster. That number is an upper bound when the minimum falls in the first two frames. It is not a committor.

- seams.h is ABI 1. A frame carries an orthorhombic or triclinic cell, and the library returns neighbours, both CHILL+ rules, q4 and q6, primitive rings, and ring symmetry labels.

- The 884736-molecule sitting adds pyscal3 neighbours and q6, PLUMED q6 with PLUMED_NUM_THREADS set to the row width, and OVITO coordination. Those rows agree with d-SEAMS on the same ice Ic frame. scripts/plot_sitting_large_time.py draws time against threads and does not store the PDF.

- One sitting pairs ice Ic at 884736 molecules with freud, mdapy, vesin, OVITO PTM and CHILL+, and rings-statistics-matter, at 1, 2, 4 and 8 threads. The detail column records agreement on that frame. The rings row is the cutoff list and ring search together; the ringNetwork-only row isolates the ring kernel.

- A test run now fails ``source_tree_untracked_check`` when the run leaves an untracked, non-ignored file in the source tree that was not there when ``source_tree_untracked_snapshot`` ran before the other tests. Each test run keeps its own snapshot, so concurrent runs on one build directory cannot mask each other's artifacts, and a check without a snapshot from the same run fails. ``source_tree_untracked_parallel`` reproduces two such runs. The run is found from ``/proc``, or from ``ps`` where ``/proc`` is missing or cannot read a process; when neither can, both tests fail with a message.

- The ice label takes an eclipsed-cosine cutoff, and cage, ring and shell naming runs in parallel.

- Each OpenMP thread owns a block of the linkcell weighted cell cut and writes the neighbour rows of those cells. The halo is painted in that owned walk.

- OpenMM, rings, and cages each have a recording beside the rings and cages recording.

- Add periodic trajectory unwrapping (including triclinic and deforming NPT cells), per-molecule water orientation and charge-weighted dipole vectors, axis-projected ``P1`` and ``P2`` order parameters, and streaming multi-origin accumulators for axial and lateral MSD (``seams_msd``), intermittent and continuous hydrogen-bond lifetimes (``seams_hbond_tcf``), and dipole reorientation ``C1`` and ``C2`` (``seams_reorient``) across C++, ``include/seams.h``, ``include/seams.hpp``, and Python.

- Add ``pydseams.TrajectorySequence``, a multi-frame trajectory container opened with ``pydseams.open_trajectory()``, with lazy streaming, ``len``, negative indexing, slicing, unwrapping, and the MSD, hydrogen-bond, and reorientation accumulators. ``pydseams.Trajectory`` stays an alias of the single-frame ``pydseams.Frame`` throughout 2.14.x, so ``Trajectory is Frame`` still holds; a future major version may rebind ``Trajectory`` to the sequence class.

- An ``unsigned-char`` CI job builds every target on x86_64 Linux with ``-funsigned-char`` and runs the suite on it, so code that reads a plain ``char`` as signed fails without an aarch64 runner.

- The videos gallery and the README link the d-SEAMS Odysee channel.

- All twenty recordings embed their Odysee claims. The cages transcript adds the ice Ih hexagonal-cage census and the cubic double-diamond census, and keeps the clathrate lines. The brine transcript again includes the three-frame front beside the nacl census. The GROMACS ``overhead_s`` timer is machine-dependent.

- The rings recording uses the 250-oxygen exampleTraj census and the ice Ih six-ring count. The Rust recording prints the ice Ih census. The GROMACS recording runs gmx-seams after gmx mdrun. Only published Odysee claims appear in the gallery. End cards invite questions, issues, discussions and pull requests. The Python pages show dseams.Frame next to pydseams.

- The source build installs ``libyodaLib``, ``libseams``, ``libseams_lang``, the ``seams`` CLI, headers, pkg-config metadata, and CMake metadata. PyPI provides the ``pydseamslib`` 2.14.0 wheels from d-SEAMS/PydSEAMSlib.

Changed
~~~~~~~

- Every public symbol of the C headers and C++ language header is listed in the reference pages with its parameters, return value, ownership and error behavior. The reference is rejected when a public symbol is missing or a listed symbol is absent from the header. Each binding repository checks its own language likewise.

- A repeated neighbourhood builds its bond list once, the first time that ball is seen.

- The language bindings move to their own repositories: Python to d-SEAMS/PydSEAMSlib (``pydseamslib``, ``import dseams`` and ``import pydseams``), Lua and Fennel to d-SEAMS/yodaStruct Git source, R to d-SEAMS/dseams-r, Julia to d-SEAMS/Dseams.jl, Rust to d-SEAMS/dseams-rs (crates ``dseams-sys`` and ``dseams``), and Fortran to the d-SEAMS/dseams-fortran fpm Git dependency. seams-core builds the engine, C API ``libseams``, C ABI ``libseams_lang``, ``seams`` CLI and engine drivers, and releases conda ``libseams`` and the Yggdrasil recipe for ``libseams_jll``. Options for in-tree bindings are removed.

- The Python and Lua bindings read neighbour lists through ``seams_neighbours_copy`` instead of the deprecated ``seams_neighbours_csr`` borrow, which stays only for ABI 1 callers.

- Neighbours, CHILL, CHILL+, rings and cages can keep water oxygens by atom type or by molecule, and leave ions out of that graph.
  ``seams --mol water`` uses the atom that appears once in a multi-atom molecule.
  ``seams --mol 1,5-12`` keeps those molecule ids.
  A type or molecule that is not in the frame is an error.
  On a LAMMPS dump with multi-atom molecules and no ``--type``, the same choice replaces the old preference for type 2, which labeled hydrogens or sodium.
  ``compute dseams``, as the LAMMPS plugin and as the copy-in style in ``extras/lammps``, takes ``type I`` and ``mol water`` and scores only those oxygens; the other atoms it is given read 6. A group of several types that sets neither is an error.
  CHILL+ then reports ``ion-ice``, ``ion-liquid`` and ``ion-front`` when ions remain in the frame.

- The C API version macros come from the project version at build time. This release is 2.14.0.

- The hexagonal-cage sweep in ``seams cages`` runs across the threads. One thread and several threads mark the same rings.

- The seeded cage binding searches one graph when the mutual and union edge sets match. A dirty cage frame starts the backoff before it returns, so the following frames are warm sweeps instead of another diff.

- The ice cage search counts distinct atoms in a small buffer and builds only the least ring reading.

- The seeded cage call searches once when the mutual and union edge sets match. fellBack() runs before a dirty frame returns, so the following frames are warm sweeps.

- A cold cage frame searches six-rings only, and the six triplet walks of the equatorial check share one read of each atom's ring row.

- Each function section of the C API page now carries its full ``seams.h`` documentation: purpose, every parameter, return codes, ownership, thread safety, and the header example. ``docs/capi_docs.py --write`` rewrites those sections from the header, and ``docs/render_c_api.py`` uses the same renderer. Every function that takes or returns a pointer now says in ``seams.h`` who owns each argument and how long the library holds it.

- C API: ``seams_system_set_atoms`` and ``seams_system_set_positions`` check the coordinates with a vector scan that runs from the end of the input, so the write pass that follows finds the start of it still in cache. A default reload in a trajectory loop costs 2 to 5% more than writing the coordinates into the C++ frame directly at 4096 and 110592 molecules, against 13 to 15% before, and about 12% at 884736.

- C API: ``seams_system_stage_positions`` makes ``seams_system_set_positions`` check and write the coordinates in one pass, into a second set of per-atom records that it swaps in only when every value is finite, at about 72 bytes per atom. By default a reload checks every coordinate first and writes in place, with no extra memory; either way a failed reload keeps the old frame.

- A ring census counts each size into a per-thread bin and adds the bins after the search, so a dense frame no longer updates one shared counter for every ring.

- A sparse ring census keeps one scratch list per thread instead of one empty list per atom. A dense frame still keeps a list per source.

- A dense ring census counts size-5 rings on the first shell's own bit rows, and size-7 arms that share a far vertex are kept or dropped together. That census uses the team below the sparse cutoff.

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

- A dense ring search builds each thread's adjacency bits once, instead of once per atom.

- ``seams chill-plus`` on a published cutoff classifies from the fused CSR kernel. ``seams steinhardt`` computes the degrees named by ``--l`` (default ``4,6``). ``seams symmetry`` builds the reported shell from the cells inside 5 Å. Primitive rings and the orthorhombic cutoff list stay on one thread below 2048 atoms. The vendored vesin meson project reports 0.5.7.

- Documented seams lines that named FILE, dump.lammpstrj, or water.lammpstrj keep that template and gain a twin on input/traj/il_tiny.lammpstrj or ice1h.lammpstrj. The suite runs every twin, including the ionic-liquid commands and the chill line that exits 2.

- A dense frame mixes each repeated neighbour-color signature once, instead of once per vertex.

- The fingerprint options use the American spelling. ``seams fingerprint --color-types`` is the name help shows, and ``--colour-types`` remains a hidden deprecated alias of that same option. The Fortran ``frame_fingerprint`` keyword is ``colors``, and ``colours`` remains an optional deprecated keyword with the same meaning; giving both different values is an error. ``seams_fingerprint`` takes ``color_types``. Python ``fingerprint(color_types=...)``, Rust ``FingerprintOptions::color_types``, and the Lua ``colors`` field follow the same rename and do not accept the old names. A key library writes ``colors`` in its header and still reads ``colours`` as a deprecated alias, so a 2.13 library file with ``colours 1`` keeps its type colors.

- The Comparisons tables link the upstream seams-core repository instead of a local remote. Long census and timing tables sit in collapsible blocks under a short per-cell summary. The C, C++, Python, Fortran, Julia, R, Rust and Lua examples are executable or asserted.

- The Comparisons pages use the vendored head-to-head CSVs. ClavisCage TRACE records the cage-by-cage census, including the seven periodic-wrap cages it drops on the 46-molecule sI cell, and serial TRACE times against d-SEAMS at one and eight threads. SQQ records the exact edge and ring match on the 4096-molecule TIP4P/2005 frame and the timing ratios. Each timed row names the version, thread count, repeat count and core count.

- The orthorhombic cutoff neighbour list is built by a parallel cell sort.
  Each thread counts its atoms, a prefix sum places them, and the pairs are
  written straight into one CSR. The same buffers are reused on the next frame.
  The pair set does not depend on the thread count.
  q_l reads that CSR. The neighbour average is skipped when only q_l is requested.

- A threaded cutoff neighbour list on an orthorhombic cell uses the scaling cell list instead of linkcell's buffered walk. The rows stay the same sorted cutoff set, so the ring search matches the one-thread list.

- The triclinic cutoff list uses the same stencil as the orthorhombic list.
  CHILL+ evaluates the real spherical harmonics on that CSR.
  The diamond common-neighbour test reads the same rows.
  The ring census uses the short-hop search on that CSR.

- The cutoff list now covers restricted triclinic boxes.
  A half list keeps each pair on the lower index.
  A skin reuses the wide list while every atom stays inside the Verlet shell.
  CHILL+, the ring census, and the template overlay read that CSR.

- Per-atom keys of a frame whose neighbourhood is the whole graph are refined on that one graph, counting repeated neighbour colors instead of sorting them.

- A dense size-7 ring drops an arm that already fails on its own, and the frame takes that walk as soon as a vertex has two shortest paths.

- When a vertex has more shortest paths than the pairing walk stores, the same primitive rings are taken from the breadth-first levels, and a dense census counts them instead of storing each ring. Each search keeps its own count and path cap.

- The documentation navigation, landing page, and ``llms.txt`` place ``linkcell`` in a dedicated Libraries section instead of among the language-binding links.

- Each bonded neighbourhood is color-refined once, and the hop walk reuses one stamp instead of a fresh map.

- A five-ring census walks only the arms that belong to one of the two vertices, skipping the arms they share.

- A repeated small neighbourhood is recognised from one flat neighbour list, without rebuilding a graph for every atom. A team of threads keeps the direct row walk.

- A four-ring census counts non-adjacent arms from the shell bit rows.

- Hydrogen atoms are indexed by molecule once, so a hydrogen bond no longer scans the hydrogen cloud for every oxygen.

- Per-atom keys on a sparse frame reuse one repeated neighbourhood instead of refining it again, and the atoms of a large frame are refined together.

- The landing page hides the root toctree and replaces that dump with cards for Tutorials, How-to, the language reference, the engines, Comparisons, and the paper reproductions. The suite-stack diagram fills the article column.

- Cutoff neighbour lists (``neighListPair``, ``halfNeighList``, ``SkinNeighborList``, and ``neighListO`` / ``getNewNeighbourListByIndex`` below 2048 atoms) come from linkcell's ``lc_pairs_within`` with cells of about 20 atoms, and vesin is the fallback. ``halfNeighList`` on 8192 atoms at water density with a 3.5 Å cutoff goes from 8.9 to 4.7 ms on one thread and 4.0 ms on eight. The first linkcell cutoff list keeps freed pages on the heap for the rest of the process (``M_TRIM_THRESHOLD``, ``M_MMAP_THRESHOLD``).

- The linkcell wrap names the v0.4.2 tag and carries no patches.

- seams-core pins linkcell 8da70c18, whose tests run their full-size inputs again. The pin also brings linkcell's fix for fused k-nearest queries, which no longer run on a standing OpenMP team wider than the scratch the caller prepared.

- A neighbourhood row longer than 16 stays in visit order, because that ball does not repeat.

- The minimage wrap names the v0.1.4 tag. Distances use mi_displacement_euclidean, and a failed call keeps the in-tree formula.

- MPI ring analyses can reduce ring counts and per-atom ring types with ``seams::domain::reduceRings``, which keeps each rank on its own domain and sends only owned atoms to the root instead of gathering every ring on every rank.

- CHILL, CHILL+, the shell match, rings, prisms and the 2D RDF use the OpenMP team for more of their work. The kNN graph rows, the shell-match cell sorts, the ring-pool merge and the prism ring index run on the team, and the 2D RDF bins its cells inside the pair-loop region. ``test_thread_invariance`` checks that every result is identical at 1, 2, 4 and 8 threads.

- The orthorhombic cutoff list, cutoff q_l and the primitive ring census scale with OpenMP threads. Each thread fills its own CSR rows from a slot-balanced cell range, the C API reuses per-thread frame buffers, and the ring census counts sizes per thread without gathering the rings. On 110592-molecule ice Ic in ``bench/omp-scaling``, 8 threads run the cutoff list 4.8 times, q4 5.8 times, q6 5.9 times and rings 6.1 times faster than 1 thread, and the 1-thread times are no slower than before. The CSR, q_l and ring counts are identical at 1, 2, 4 and 8 threads.

- A type-1 crystal is read once; the default oxygen choice no longer parses that frame twice.

- The in-plane RDF builds an explicit grid whose cells are the cutoff and bins packed coordinates from the neighbouring cells. Each thread keeps its own histogram until the frame finishes.

- The full paper reproductions stay out of the default analysis set. ``meson setup -Dpaper_full=true`` enables them explicitly.

- The carried ring update sorts ring indices and merges the kept rings in parallel, and it keeps dropped ring buffers instead of freeing them on the update. The orthorhombic cutoff list counts each pair once, a z layer at a time, so several threads beat the single-thread walk. One-thread and several-thread results still match.

- The one-thread carried ring update copies and sorts its rings directly again. Several threads still sort indices and merge in parallel. A team narrower than the process is bound once to that many cores of the allowed set. Interior cells of the orthorhombic cutoff skip the periodic-shift arithmetic. One-thread and several-thread results still match.

- Neighbour, order-parameter, ring and shell calls keep one worker pool and leave the OpenMP team running between a Rayon search and the next region. A per-atom walk runs on the team the caller asked for, whatever the frame size. Ring sources still take one thread per eighty sources. The one-thread and several-thread results match.

- The prism search without shape matching, which ``seams_rings_find`` and ``seams_prisms`` run, pairs each ring only with the rings that hold a neighbour of its first atom, the pairs the basal test can accept. On the 21 in-situ frames of 4096 mW molecules from ``engines/lammps/in.mw.lmp``, ``seams_rings_find`` on one thread went from 0.672 to 0.0333 s per frame (median of 8), with the same rings, cages and prism counts. ``bench/seams_ring_frames`` times it on a LAMMPS dump.

- The Python binding is released on PyPI as ``pydseamslib`` 2.14.0 from d-SEAMS/PydSEAMSlib, the distribution name of the 2.11 wheels, so ``pip install -U pydseamslib`` upgrades them in place. It provides ``import dseams`` and ``import pydseams``.

- Every Python block in the docs runs in the suite, and a printed value is asserted. seams commands that name a frame in the tree run as well, and a quoted count in the following paragraph has to appear in the output.

- Neighbour-list q3 uses the one-bond kernel. The eight-bond batch stays on degrees 4 and 6.

- An empty Steinhardt shell is 0. The harmonic row stays zero and is not divided by the neighbour count, so freud and pyscal3 store NaN for that same atom. A NaN switch is not added: it would enter every mean and every CHILL+ label, and a neighbour count of zero already names the shell.

- ``q4_q6_equal`` compares per-atom and Lechner-Dellago q4 and q6 with freud and pyscal3 on ideal ice Ih, ideal ice Ic, and one liquid. OVITO 3.15 has no Steinhardt modifier, so that test no longer skips on it. pyscal3 matches to 1e-10. freud stores q_l as float32, and an empty shell is 0 here and NaN there.

- q4 and q6 share one cutoff list. A multi-thread cutoff walk records each pair once. Seeded cages with identical neighbour rows search rings and cages once, and the k-nearest nomination uses the same thread count as the rest of the command.

- The averaged q4 and q6 rows keep m = -l..0. The positive orders are the conjugate partners, and the power adds them in the full order.

- q12 is the Cartesian solid harmonic, eight bonds at a time. The value matches the associated-Legendre form.

- Release builds define NDEBUG, so the libstdc++ assertions that meson adds when b_ndebug is false no longer run in them. The closed-cage search on the sI 2x2x2 crystal takes 13.2 ms instead of 16.0 ms, with the same output.

- A fingerprint and a per-atom ring count tally rings while searching and do not keep the list. ``seams fingerprint --by-atom`` reads those per-atom counts.

- ``scripts/sanitize_suite.sh`` links ``run_hook`` to a serial LAMMPS that ``scripts/build_lammps_serial.sh`` builds, so no process in the AddressSanitizer run starts Open MPI, whose allocations outlive ``MPI_Finalize``. Only the wrappers in ``scripts/asan-path`` whose program is installed go on ``PATH``, so an absent Julia takes its skip. ``pkg-config``, ``Xvfb``, ``packmol`` and the installed C API examples run without the preloaded runtime they are not built with.

- Interior cells of the one-thread orthorhombic cutoff skip the periodic-shift branches. A parallel ring search writes each neighbour row, already sorted, into one array, so the walk after the cell list matches the walk after linkcell.

- A ring census adds up its seven-rings and publishes one total per atom, instead of one atomic increment per ring.

- Seven-rings share the tests of one near vertex across the arms that leave it.

- A five-ring census walks the shorter of the two exclusive arm sets.

- The documentation sidebar is eight groups: Getting started, Tutorials, How-to, Reference (every language and the C API), Engines, Comparisons, Explanation (the paper and the architecture), and Project. The suite-stack diagram is a top-down figure with body-sized labels in light and dark theme.

- A six-ring census drops arm pairs that share a second-shell vertex, or whose second-shell vertices are adjacent, before walking them.

- A neighbourhood of fewer than 400 vertices counts a wide color palette instead of sorting each neighbour list.

- A large sparse census counts rings from the parent at the previous level instead of copying every shortest path.

- The one-thread ring search packs sorted neighbour rows in one pass, and interior cells of a triclinic cutoff skip the image-wrap branches. Both stencils keep the same directed pairs as the branchy walk.

- A frame whose shell is three words wide counts five-rings from that fixed width.

- The hydrate signature search scales with threads. The cutoff list is the threaded linkcell list, built on one reused worker pool, and crystals under a few thousand molecules stay at four threads so a wider team does not slow them down. Neighbour rows are placed on the calling thread until the pair list is large enough that a parallel sort is the smaller cost. The cage index is merged from per-thread buckets in ring order. Census and cage membership match the one-thread result.

- A two-word shell counts seven-rings by testing each neighbour of the far vertex in place.

- A regular frame's first color round is the root, its neighbours, and the rest.

- A dense neighbourhood counts repeated colors instead of sorting every neighbour list. The frame key is unchanged.

- A small ball mixes a wide palette from the colors that occur, in palette order.

Deprecated
~~~~~~~~~~

- ``--types`` is a deprecated exact alias of ``--pair-types``. The exact names both bind, and using ``--types`` prints a one-line warning on stderr.

Removed
~~~~~~~

- Benchmark records and figure data for the d-SEAMS 2.0 paper are the Hugging Face datasets ``d-SEAMS/dseams2-benchmark-records`` and ``d-SEAMS/dseams2-paper-figure-data``. The performance pages show tables produced from those records.

Fixed
~~~~~

- The thread pool stays inside the CPU mask it inherited. A restricted taskset or cpuset is no longer widened to every CPU the kernel would allow.

- The AMX INT8 product behind ``ozaki-ii-amx`` is checked against exact row, weighted-row and column checksums of its inputs, and recomputed with VNNI or scalar code when one disagrees. On a KVM guest that corrupted AMX tiles while separate processes used AMX at once, ``ozaki`` failed in 62 of 1200 concurrent runs and now passes all of them.

- The vendored argument parser passes a wide character to ``iswspace`` as ``wint_t``. It cast through ``unsigned``, which is a sign change where ``wint_t`` is ``int``, so the macOS build stopped under ``-Werror=sign-conversion``.

- The AVX2 per-atom ice classifier behind ``symmetry`` and the shell labels, and the AVX2 scan that builds a one-thread full neighbour list in a triclinic cell, run only on a CPU that reports AVX2 and FMA. The classifier's file was compiled with ``-mavx2 -mfma`` and called without a check, so ``symmetry`` stopped on an illegal instruction on a CPU without AVX2 or without FMA, and the inline header code that file emitted could replace the library's own copies at link time. The triclinic scan checked the CPU inside a function that was itself compiled for AVX2. The classifier is now built twice, once for any CPU and once with a target pragma below its includes, the scan is split the same way, and each call takes the AVX2 copy only after the check. The double-precision product in ``ozaki`` now also requires FMA, and the AMX INT8 path requires the AMX-TILE and AMX-INT8 bits and the operating system's tile state before it asks Linux for the tiles. One test switch holds the AVX-512 kernels, the classifier and the scan on their generic path, and a test compares the labels, the diamond signatures and the neighbour lists of the two paths. On a CPU with AVX2 and FMA the output is unchanged.

- The AVX-512 spherical-harmonic kernels behind Steinhardt q4, q6, q12 and the batched Ylm run only on a CPU that reports AVX-512F, AVX-512DQ and FMA, the three their file is compiled with. The q12 path checked AVX-512F alone and the batched paths AVX-512DQ alone, so a CPU with one of the three but not the others could stop on an illegal instruction. Every call now goes through one check, other CPUs take the scalar path with the same values, and a test forces that path and compares the two.

- The backtrace signal handler now outlives static destruction. A sanitizer abort at exit hit the freed handler stack and hung ``lammps_hook`` until its timeout.

- Keep BondClassifier at the 2.13 layout, three doubles and one int. Open edges are an argument of classifyBond, so a caller that passes the struct by value is unchanged.

- The brine CLI example fetches the 230 K frame through the same checked download as the science tutorials. The download takes a lock and lands through a ``.part`` file, so concurrent readers do not see a partial frame.

- A ring with no edge throws.
  An empty species pattern throws.
  A vertex at the minimum integer throws.
  The sphere test checks tiling before the closed test.

- A cage ring is filled only when the cycle closes on a bond. A six-cycle that winds the periodic box is left unfilled, so the still is not a sheet the size of the cell.

- A call that narrows the OpenMP team below the caller's width, such as ``seams_prisms`` on a few thousand molecules at eight threads, pinned the calling thread to one cpu for the rest of the process. Every OpenMP worker and Rayon thread created afterwards inherited that cpu, so on 21 frames of 4096 mW molecules ``seams_rings_find`` after ``seams_prisms`` took 0.590 s per frame at eight threads instead of 0.0182 s. The caller now keeps its mask; one thread is unchanged at 0.035 s.

- Keep the cutoff shell list and the per-share ring scratch on the calling thread. Overlapping calls no longer share those buffers.

- C API: libseams exports only the ``seams_*`` functions in ``seams.h`` (hidden visibility plus a linker export list). No call aborts or exits: the MIS self-test throws instead of calling ``exit``, every allocation in the wrappers is caught, a missing trajectory returns ``SEAMS_ERR_ARG``, and infinite cutoffs are rejected by ``seams_hbonds`` and ``seams_monolayer``.

- C API: calls on a const handle no longer write the handle on success, and take a lock to record a failure, so several threads may query one handle at once. The ring label cache that ``seams_rings_labels`` fills on the first symmetry request is now built once under a lock and marked done only when complete; before, a second thread arriving during that request, or any request after a failed one, could read unfinished labels.

- C API: ``seams_ql``, ``seams_q4q6``, ``seams_q4q6_n``, ``seams_q6bar``, and ``seams_steinhardt`` kept their q_lm scratch in function-local statics, so two of them on different handles in different threads corrupted each other's results or the heap. The scratch now belongs to the calling thread, and the one-time affinity setup they reach is guarded, so q calls on different handles may run at the same time.

- ``capi_symbols``, which holds the exported functions of ``libseams`` to ``tests/capi_symbols.txt``, reads the exports with ``readelf`` when ``nm`` is missing and reports a skip when neither exists; it used to pass without checking. ``capi_symbols_selftest`` proves that the check rejects an unlisted export and a listed function the library no longer exports, and that ``nm`` and ``readelf`` agree.

- The cargo-from-source check accepts a working directory that is the manifest directory even when getcwd has resolved a symlink in the path. On macOS that is ``/private/var`` for a temporary directory under ``/var``.

- The vendored fmt 6 in chemfiles 0.10.4 counts format strings without ``std::char_traits``, so the macOS build compiles under libc++ 19.

- A MOL2 molecule whose counts line is empty no longer crashes ``seams_path_nframes``. The vendored chemfiles 0.10.4 indexed the first count of an empty line; the build now applies ``cmake/patches/chemfiles-0.10.4-mol2.patch`` and refetches chemfiles when the patch set changes. Found by ``capi_read_fuzzer``.

- CHILL+ defaults to the cutoff list on the CLI, the C API, the LAMMPS ``compute dseams``, and every language binding. The mutual four-nearest list is ``graph = mutual``. On ``input/traj/exampleTraj.lammpstrj`` (oxygen, type 2) the cutoff list is 9 interClathrate and 241 water; the mutual list is 1 clathrate, 7 interClathrate, and 242 water. The docs tutorials run against the ``pydseamslib`` 2.14.0 package built from d-SEAMS/PydSEAMSlib.

- Keep the 2.13 signatures of ``getCorrelPlus``, ``getIceTypePlus``, and ``getIceTypePlusNoPrint`` as overloads. The longer forms take the open-edge flag and the OVITO neighbour test.

- ``capi_abi_2_13`` and ``capi_abi_2_13_selftest`` run in the pixi suite with the abi environment's ``abidiff`` instead of being accepted as skipped.

- Clang builds record the directory of clang's ``libomp.so`` as a runpath, so the libraries, tests and libFuzzer harnesses start without ``LD_LIBRARY_PATH`` with an EESSI LLVM and with the apt.llvm.org packages, whose ``libomp`` lives in ``/usr/lib/llvm-<version>/lib``.

- The library builds with clang again: the prism code in ``topo_one_dim.cpp`` casts its signed ring and atom indices explicitly, as the rest of the tree does, so the ``-Werror=sign-conversion`` and ``-Werror=shorten-64-to-32`` that clang builds use no longer stop it.

- The engine builds with clang, libc++ and musl and on macOS. CPU features are read with cpuid instead of ``__builtin_cpu_supports``, which needs compiler-rt's ``__cpu_model`` on macOS. The AVX-512 row work in ``ozaki.cpp`` moved into target functions, since clang does not give an OpenMP region the target attribute of the enclosing function. The dump reader replaces ``__gnu_cxx::stdio_filebuf``, which libc++ lacks, with its own seekable buffer. ``backward.cpp`` compiles to nothing where ``<execinfo.h>`` is missing, the ring profiler ticks use ``steady_clock`` off x86, and the AMX request in ``ozaki.cpp`` is Linux only.

- The cutoff neighbour search clamps its cell count and stencil reach before converting them to integers. A cell edge many orders of magnitude shorter or longer than the cutoff overflowed both, which is undefined behavior and in practice left the reach at one cell. Found by ``capi_reload_fuzzer`` under UBSan.

- The multi-thread cutoff list records neighbour ids during the count walk, and the linkcell pool is sized to the OpenMP width.

- Keep a diamond shell while eight good (4,2,1) signatures, or the ambiguous band, are still reachable. The old count stopped once four bad rows made nine good signatures unreachable.

- On a crowded shell the diamond label uses the four nearest neighbours, the list mdapy uses, and the labels stay those of the cutoff list.

- The videos page and the 1.x migration guide play the migrate recording, now the twentieth cut, from its Odysee claim. The docs book builds again with warnings as errors: the video player fragments are no longer read as untitled pages, and the ``q6DotScore`` comment no longer reaches Sphinx as an undefined substitution. The docs deploy job draws the science and engine walkthrough figures before the book, so those pages show the figures instead of blank stand-ins.

- The documentation build publishes redirects in ``docs/page_redirects.json`` for every page removed since the previous ``gh-pages`` tree.

- A LAMMPS dump whose ``NUMBER OF ATOMS`` line comes after ``ITEM: ATOMS`` no longer indexes past the id table, which was sized for the previous count. Found by ``capi_read_fuzzer``.

- A chemfiles LAMMPS dump keeps the reduced cell edge. The bound span was being padded by the tilt a second time, so genice sH reported 31.05 Å instead of 24.84 Å. OVITO FindRings is compared as a subset of the primitive-ring census: K2,3 has three chordless 4-rings and FindRings reports two.

- ``dump_index_eintr``, ``dump_index_eio`` and ``dump_fstat_keeps_atoms`` each write their dump under a directory of their own. The three run one driver in parallel and shared a fixed temporary directory, so one test's cleanup could remove the other's file and abort it with ``filesystem error: cannot remove``.

- Engine checks load the plugin from the build tree. A copy staged under an install destdir is left alone.

- Each engine how-to runs in a temporary directory under ``build/docs-examples`` and removes it afterwards. Engine examples and recording scenes formerly shared one fixed directory, and PLUMED, which renames every ``colvar`` it finds to a numbered backup, refused to run once 101 backups had accumulated.

- ``libSeamsPlumed.so``, ``run_hook`` and ``seams_openmm`` carry an rpath to ``libplumedKernel.so``, ``liblammps.so`` and ``libOpenMM.so``. Without ``LD_LIBRARY_PATH``, PLUMED's ``LOAD`` failed with "libplumedKernel.so: cannot open shared object file" and the two drivers did not start.

- ``lammps_hook`` and the other engine tests run through ``skip_missing_lib.sh`` fail when the engine program fails. The wrapper read the exit status after its ``if`` block, where it is always 0, so a crashing ``run_hook`` was reported as passing.

- ``scripts/test_engines_api.sh`` configures with ``-Dwith_tests=false`` and compiles ``test_seams_api``. A top-level build creates that one program when the suite is off, not as a default target and without registering ``test()``. A subproject with ``with_tests`` off still skips it.

- ``scripts/test_engines_api.sh`` builds linkcell from the pinned wrap. ``--wrap-mode=nofallback`` still skips every other wrap, and ``--force-fallback-for=linkcell`` keeps a linkcell that pkg-config finds, including an older install on ``PKG_CONFIG_PATH``, from replacing that pin.

- The Fortran methods that size a buffer and then fill it (``rdf``, ``running_cn``, ``density``, ``brine_profile``, the fingerprint keys and the neighbour columns) pass the capacity in its own variable. They passed one variable as both the by-value capacity and the ``intent(out)`` length, which leaves the capacity undefined on entry.

- The Fortran bindings free the result buffers after the copy, and a dump that cannot be opened names its path. The cubic example drops the arrays it owns after the frame is closed, which LeakSanitizer otherwise reports before a Fortran main finalizes its allocatables.

- ``capi_fuzzer`` writes its per-format scratch files under names that include the process id. ``-fork`` jobs and parallel test runs shared fixed names in one working directory, so one process could truncate a file another had mapped and die with SIGBUS. The fuzz targets also rebuild when their source changes.

- ``gmx-seams`` classified every site of the trajectory, which for TIP4P/Ice put hydrogens and virtual sites into the CHILL+ graph. ``-select`` now picks the sites (``-s topol.tpr -select 'name OW'``), ``-dump`` writes the classified frames with their labels, and molecules are no longer made whole before classification. The ``gromacs_legacy_include`` option builds it against GROMACS 2023 and later, which install neither the trajectory-analysis headers nor ``libgromacs_export.h``.

- A LAMMPS dump that grows while it is read is kept. The language fronts follow the build Python and skip a library mismatch.

- Read a halo source from the frame index in share.local. The old index walked the local list as if it were the frame.

- Keep spherical-harmonic scratch local to each call so concurrent frames and changing thread counts do not share buffers.

- The XYZ and LAMMPS dump readers no longer size their buffers from the header atom count alone. A few-byte file that declared 99999999 atoms made ``seams_system_read`` allocate several gigabytes before reporting the truncated frame, and under ``MALLOC_PERTURB_`` it pushed ``capi_fuzzer`` past its 4 GB limit. Reservations are now capped by what the unread bytes can hold, and the dump id index sizes its bitmap only after the rows confirm the count. ``capi_contract`` checks the peak RSS on Linux.

- ``bench_rings_h2h --repl`` answered every sample with the ring search on a graph built before the clock, so the inside row repeated the prebuilt one. An ``in`` line now times the neighbour list, its index and the ring search as one call, and ``scripts/rings_one_thread.py`` records the prebuilt and inside rows side by side and writes them to a CSV next to the JSON. The one-thread table on the Rings on one thread page is the prebuilt row and does not change.

- ``c_api_installed`` and ``capi_installed_examples`` install into a fresh directory under ``install-stages`` in the build tree and remove it on exit, so a repeated run can start two copies at once.

- The unused declaration of ``keepAxialRingsOnly`` is gone from ``topo_one_dim.hpp``. Nothing defined it and nothing called it.

- A LAMMPS installed by its own CMake build is found through ``liblammps.pc``, and ``run_hook`` links and loads that LAMMPS even when the environment holds another ``liblammps.so.0``. ``compute dseams`` is built only when every LAMMPS header it includes compiles, so an install without ``lammpsplugin.h`` no longer stops the build. ``scripts/fetch_lammps_headers.sh`` also fetches the bundled ``nlohmann`` headers that ``atom.h`` includes since the 2025 releases.

- ``compute dseams`` on several MPI ranks classified each rank's own atoms as a separate cell, so atoms near a subdomain boundary lost neighbours. On two ranks, 8312 of 86016 labels over 21 frames of 4096-molecule mW ice and liquid differed from ``seams chill-plus`` on the same dump. The compute now gathers every atom to rank 0, classifies the whole cell once, and returns each rank its labels; all 86016 match. The two-rank LAMMPS engine run is the regression.

- The landing-page and architecture diagrams quote labels that contain a slash or a quote, so Mermaid 11 draws the suite stack.

- ``meson-uninstalled/seams-lang-uninstalled.pc`` and ``seams-core-uninstalled.pc`` name the build tree. They passed ``-L`` a lib directory under the build root that nothing is built into, and no include path, so a binding with ``PKG_CONFIG_PATH`` at ``meson-uninstalled`` did not find ``seams_lang.h`` and did not link ``-lseams_lang`` or ``-lyodaLib``. The installed ``seams-lang.pc`` and ``seams-core.pc`` resolve to the same flags as before.

- ``language_fronts`` gives ``cargo test`` the ``SEAMS_SOURCE_ROOT`` and ``SEAMS_CPP_ORACLE`` that the Rust ``cpp_match`` tests read, and builds ``binding_oracle`` first.

- ``libyodaLib`` no longer installs backward-cpp's crash handler. Its static ``SignalHandling`` replaced the SIGSEGV handler of any process that loaded the library, so Julia, which faults on purpose at its GC safepoints, died with signal 11 at random points of ``Pkg.test()`` once ``libseams_lang`` was open. ``backward.cpp`` is now compiled into the ``seams``, ``brine_front``, ``science-front`` and ``nucleation-pathway`` executables, which keep their stack traces on a crash.

- A one-thread bond-order search no longer starts Rayon's global pool at the CPU count. linkcell 0.4.2 fills the columns of ``lc_pairs_within`` on the width set with ``lc_set_threads``. A Clang build also finds a libomp that only ``LIBRARY_PATH`` reaches, such as the Archer runtime of the ThreadSanitizer job, instead of stopping on "finding libomp failed".

- Linkcell's cargo tests still compile at opt-level 3 with debug assertions, and the test profile no longer emits debuginfo. On the offline tarball suite, cargo finished that optimized debuginfo build in 3 min 55 s, and meson killed the still-running test at the 300 s timeout with SIGTERM.

- ``-Dwith_linkcell=disabled`` builds and links again: the k-nearest neighbour list merges its rows on the OpenMP team instead of calling linkcell's slab walk, and the GPU batch helpers build under ``-Werror`` without linkcell.

- A Clang build loads one OpenMP runtime. linkcell compiled its OpenMP k-nearest region with the environment's GCC and linked libgomp next to Clang's libomp, and the two runtimes disagreed on thread numbers, so neighbour, ring, CHILL+ and C API calls indexed past their per-thread buffers and aborted. linkcell 0.4.1 compiles that region with the C compiler Meson chose and links that compiler's runtime.

- The Lua LuaJIT FFI module ``dseams_ffi.lua`` is written by a plain build of the Lua binding, not only by its example test, so the LuaJIT FFI tutorial runs on a fresh build. The Lua binding lives in d-SEAMS/yodaStruct.

- ``require("dseams")`` loads the module built for that interpreter. The Lua binding used to put the LuaJIT module first on the search path, and PUC Lua 5.4 then mapped that shared object.

- A macOS build finds ``libomp``, the shared library Meson produced, and an open dump after ``unlink``. Apple ld is not passed ``-rpath-link``, Apple nm reads the exported C ABI, and the TIP4P overhead test skips when OpenMM cannot be imported.

- The 1.x migration guide lists only the Lua globals v1.0.1 registered (readFrame, chillPlus_iceType, getPrimitiveRings and the rest). The dseams table and the later Lua names sit under the yodaStruct release that first shipped each one, and coordination, density, fingerprint, contact pairs, domains, k-NN and signature search are marked new in 2.x. The migrate video narration says the same.

- An MPI build without linkcell compiles again. ``distributedRings`` reads the measured cell weights only when that linkcell slot exists, and a multi-rank run fails if the ring measurement was not stored.

- A short LAMMPS frame no longer returns from the reading rank before ``MPI_Gatherv``. Both ranks gather, and the frames that did read still print. On the 11-frame dump cut short, frames 1-10 stay whole and frame 11 keeps its header and two atoms.

- The four nearest bonds are ordered by an insertion sort of that bounded count. GCC 15 no longer inlines ``std::sort`` past the end of the stack array once OpenMP outlines the loop, and the order is unchanged. AVX dispatch uses the CPUID helper, which exists on aarch64.

- Use the one-cell neighbour stencil from two cells per edge, so a short box is not left on the general walk.

- ``topo_bulk`` calls ``omp_get_thread_num`` only when OpenMP is on.

- The paper tutorials, science figures and gallery render with Tachyon under Qt's ``offscreen`` platform, so no display, OpenGL context or ``libxcb-cursor0`` is needed. The science tutorials no longer start Xvfb with ``QT_QPA_PLATFORM=xcb``, which aborted where ``libxcb-cursor0`` was absent. OVITO 3.15.5 remains paired with PySide6 6.9.3; OVITO 3.17.2 needs PySide6 6.12. Concurrent science pages lock the figure directory while writing it.

- A fresh build directory builds the ring benchmark before the suite runs it.

- The Ozaki residue division uses shifts, so clang-cl no longer emits ``__udivti3`` and ``__umodti3`` for a 128-bit operator that lld-link does not pull into the DLL.

- Name the site-site pair flag ``--pair-types``. Give the gpulite and vesin wraps their own option files so ``meson configure`` does not copy the engine options onto them.

- The opt-in paper runs print the molecule count, the frame count, and the file they read, next to the size the paper states. Rings reads frame 1 of the 11-frame 4096-molecule mW dump. The interface and brine runs read the shipped 864-water frames. Nucleation reads the figshare trajectory, 148 frames of 4096 molecules.

- The linux-64 pixi lock keeps PLUMED 2.9, because a LAMMPS build that links PLUMED 2.10 needs glibc 2.38 and this lock is glibc 2.28. It also keeps libcurl before 8.10, because Julia 1.10.4 aborts in Downloads when that libcurl runs the socket callback during ``curl_multi_cleanup``.

- ``plumed_driver`` runs PLUMED in a scratch directory under the build tree, not beside the deck in the source tree, so two build trees no longer share its colvar.

- The PLUMED q6 derivative is expressed per nanometer. A 0.001 angstrom step matched an independent difference to 3.99e-11 on a shifted eight-molecule cell.

- The PLUMED ``SEAMS`` action scaled positions and the box by 10 whatever PLUMED's length unit, so under ``UNITS LENGTH=A`` it saw a cell a hundred times too large: on the ideal 64-molecule cell ``seams.ice`` was 0 and ``seams.q6`` 0 instead of 1 and 0.6285. It now reads the unit from PLUMED. The PLUMED length-unit run is the regression.

- The engine compiles on aarch64, Apple silicon, and musl. The AVX kernels are built for x86_64 only and other targets take the scalar paths, ``backward.cpp`` is skipped without ``execinfo.h``, and ``LinearFit::stderr`` is now ``slopeStdErr`` because musl defines ``stderr`` as a macro.

- The Python binding build uses the subproject wraps of this tree, so pydseamslib gets the linkcell version seams-core requires instead of an older binding pin.

- ``pydseams.MsdAccumulator``, ``HbondLifetimeAccumulator`` and ``ReorientationAccumulator`` raise ``ValueError`` naming the argument when a count, ``max_lag`` or ``origin_stride`` is negative or above ``SIZE_MAX``, where ctypes used to wrap it silently into ``size_t``, and ``pydseams.hbond_lifetime([])`` raises ``ValueError`` instead of returning an empty curve.

- q4 and q6 build the multi-thread cutoff list in one pass again, instead of copying each linkcell block.

- The C API builds q4 and q6 from one cutoff shell and does not fill an atom-index map on that path.

- When ``SEAMS_LIBDIR`` is set, the R configure script exports ``DSEAMS_ROOT`` so it can find ``seams.h``. A missing header names that variable.

- Require readcon-db 0.1.8 so static consumers receive only the archive and shared consumers receive the runtime search path.

- Fixed two README source links so they resolve in-tree: the clang-format configuration now links to ``./.clang-format``, and the related-pages note now links to ``docs/orgmode/user/index.org`` instead of a generated ``pages.html``.

- The release checks run on every platform again. ``test_serial_affinity`` counted a sampler thread from its previous call as a library thread, because ``pthread_join`` returns before the joined thread leaves ``/proc/self/task``; each call now waits until it is gone. ``padding_probe`` reads the process cpu mask only on Linux, so the macOS build compiles it and counts every online cpu there. The ThreadSanitizer C API suite runs with address randomisation off, since GCC's libtsan stops with "unexpected memory mapping" under the 32-bit mmap randomisation of newer kernels. The Julia and R binding pages link the README sections by the ids GitHub gives them.

- An install is relocatable. The vendored chemfiles is installed beside ``libyodaLib`` as ``libseams-chemfiles.so.0.10``, and the installed ``libyodaLib``, ``libseams``, ``libseams_lang`` and ``libSeamsPlumed`` find each other through an ``$ORIGIN`` rpath instead of a build-tree path.

- The primitive ring search no longer crashes on a vertex with more than 48 neighbours when it searches by hops alone, as it does up to six-membered rings. Such a row fell through to the distance table that only the longer search builds; ``seams_rings_find`` over every atom of ``input/traj/dump-bcc`` was one case.

- ``seams_rings_find`` classifies prisms from the neighbour index instead of
  an all-pairs scan, and the ice Ih stacking-plane pass runs across
  threads. Ring lists and labels on the 4096- and 32768-molecule cells
  are unchanged.

- A sanitized build does not preload AddressSanitizer into Julia, R, or ``nm``. Those hosts abort in their own startup. The runtime is mapped when they load ``libseams``.

- Sanitized builds of the ``seams``, ``brine_front``, ``science-front`` and ``nucleation-pathway`` executables leave fatal signals to the sanitizer. The backward-cpp crash handler had replaced the ASan and libFuzzer handlers, so a fuzzer stopped with no report and no saved input. ``capi_signal_owner`` checks that ``libseams`` installs no ``SIGABRT`` handler in plain or sanitized builds.

- ``seams::unwrap_positions`` and ``seams::unwrap_centres`` in ``include/seams.hpp`` throw ``seams::Error`` with ``SEAMS_ERR_RANGE`` when the ``xyz`` span is not exactly ``nframes * 3 * natoms`` long or that product overflows ``size_t``, instead of reading past the span.

- A one-thread run keeps a single thread, and a bound run keeps the cpus of its OpenMP places. At ``OMP_NUM_THREADS=1`` or after ``seams_set_num_threads(1)``, the neighbour, CHILL+, q6 and ring calls started a Rayon worker beside the caller: ``libseams`` and every executable carried their own copy of linkcell, so the one-thread width never reached the searches ``libyodaLib`` runs, and linkcell's walks asked rayon for its global pool even at width one. ``libyodaLib`` now holds the only copy, and linkcell runs a one-thread search, its walks and its fused k-nearest region on the calling thread. Under ``OMP_PROC_BIND`` the calling thread stayed on the first OpenMP place and the linkcell pool built from it inherited that one cpu, so two threads under ``taskset -c 0,1`` ended on cpu 0; the caller now gets back the cpus of the OpenMP places, and no cpu outside the launch mask. ``test_serial_affinity`` checks the mask and the thread count under taskset.

- The library sources PydSEAMSlib and dseams-r compile build without a warning under ``-Wsign-conversion`` and ``-Wshorten-64-to-32`` with GCC and the newest Clang, with or without OpenMP, chemfiles, MPI and sphericart. Indices are ``std::size_t`` or pass a range check on the way, so PydSEAMSlib's ``-Werror`` build on macOS no longer stops on them. Every count is unchanged.

- ``ringNetwork``, ``RingUpdater`` and ``seams_rings_find`` keep their odd rings on targets where plain ``char`` is unsigned, such as aarch64. The two-coloring that decides whether odd rings can be skipped stored its unvisited mark of -1 in a plain ``char``; read back as 255, every graph looked bipartite and every three-, five- and seven-membered ring was dropped. The GenIce sII host now gives its 144 five-membered rings there too. The color is a ``std::int8_t``.

- ``source_tree_untracked_snapshot`` and ``source_tree_untracked_check`` also accept a source root that is not a git checkout, such as an unpacked release, and compare the files left there, keep untracked names that are not UTF-8, run ``ps`` in the C locale so its start times parse under any ``LANG``, and say that ``ps`` is not on ``PATH`` when ``/proc`` has no entry for an ancestor of the run.

- ``source_tree_untracked_snapshot``, ``source_tree_untracked_check``, ``source_tree_untracked_selftest`` and ``source_tree_untracked_parallel`` stay out of a consumer's test list when seams-core is a Meson subproject, including with ``-Dseams-core:with_tests=true``. ``source_tree_untracked_not_in_subproject`` configures a scratch consumer and fails if any of those four is registered.

- The ``source_tree_untracked_*`` tests are registered only in a top-level build with ``-Dwith_tests=true``, where they require ``git`` and ``python3`` instead of disappearing when either is missing. They are not registered when seams-core is a Meson subproject. The new ``with_tests_false_registers_none`` test configures the source tree with ``-Dwith_tests=false`` and fails if any test is registered.

- ``with_sphericart=auto`` takes sphericart only from pkg-config or CMake. The library inside a pip wheel is used only with ``-Dwith_sphericart=enabled``, and then ``yds_dep`` carries the ``-rpath-link`` a consumer of ``libyodaLib`` needs. The probe calls the constructor and ``compute`` the engine uses and links without ``--allow-shlib-undefined``, and ``sphericart_consumer`` links a program against ``libyodaLib`` alone the same way.

- Build the Sphinx book with warnings as errors from the committed sources. Doxygen XML and the C++ pages are optional, and each page is listed in one toctree.

- ``seams_status_string`` reads its argument as an ``int``, so a code outside ``seams_status`` returns "unknown status" without undefined behaviour in the C++ library; clang's UBSan enum check aborted on it.

- The cutoff cell window is timed with ``steady_clock`` when OpenMP is off, so the macOS R package and the wheels build that loop without ``omp_get_wtime``.

- ``option_names``, ``tests_do_not_rebuild``, ``c_api_installed``, ``seams_lang_pkgconfig`` and ``capi_installed_examples`` pass when seams-core is built as a Meson subproject with ``-Dwith_tests=true``: their scripts configure, introspect and install the parent's build directory and read ``meson-uninstalled`` from it, instead of handing Meson seams-core's own build directory, which it refuses. ``subproject_build_dirs`` configures a scratch consumer project to check this, and ``with_tests_false_registers_none`` now checks ``-Dseams-core:with_tests=false`` through the same consumer, using only wraps the build already unpacked.

- A build with ``-Dwith_tests=false``, including seams-core as a Meson subproject, registers no tests: the CLI, docs, C API, C ABI and engine plugin checks and their test programs follow ``with_tests``, and the wrapped linkcell and minimage get the same ``with_tests`` and ``with_examples``.

- ``dseams-sys`` declares the C functions that return nothing without ``-> ()``, so ``cargo clippy --all-targets`` with warnings denied passes on the 1.85 MSRV toolchain as well as on current stable. ``gen_sys.py`` writes the declarations that way.

- A tilted cell's cage edge window uses the lattice minimum image, so a GenIce sH dump keeps every 5^12, 4^3 5^6 6^3 and 5^12 6^8 cage. The comparison against ClavisCage and cycless reports every case.

- Tilted LAMMPS dumps are read by the native reader again. Chemfiles 0.10.4 took the cell edge as ``xhi_bound - xlo_bound`` and kept the tilt padding, so the GenIce sH dump came back with an edge of 31.053 instead of 24.8424228 angstrom.

- ``tip4p_overhead`` and ``engines/openmm/bench_overhead.py`` no longer write the reporter's LAMMPS dump as ``unused`` in the working directory, which for the test was the source root. The dump goes to a temporary directory that is removed afterwards, and the test checks that every report reached it.

- ``seams_msd_create``, ``seams_reorient_create`` and ``seams_hbond_tcf_create`` return ``SEAMS_ERR_RANGE`` with no handle when ``3 * natoms``, ``3 * n_vectors`` or ``max_lag + 1`` would not fit in memory (above ``PTRDIFF_MAX`` bytes of doubles), where ``max_lag = SIZE_MAX`` used to wrap to an empty lag table that the first push wrote past. The C++ accumulators and trajectory unwrappers refuse the same counts.

- ``TrajectorySequence.unwrap_positions``, ``unwrap_centres``, ``msd`` and ``reorientation`` match atoms across frames by atom ID and molecules by molecule ID, so a dump that lists atoms in a different order each frame no longer pairs different atoms or molecules between frames. A frame whose atom IDs differ from the first frame's, an atom that changes molecule while molecule IDs are read from the file, or repeated IDs within a frame raise ``ValueError``.

- ``TrajectorySequence.orientation_order``, ``molecule_dipoles`` and ``water_vectors`` read each frame in the first frame's atom order, so a dump that lists atoms differently each frame no longer moves the charge-free dipole anchor, applies ``charges`` to the wrong atoms, or flips the H-H vector. ``reorientation`` and these results raise ``ValueError`` when an atom changes molecule while molecule IDs are read from the file, as ``unwrap_centres`` and ``msd(by_molecule=True)`` already do, and ``hbond_lifetime`` does the same when it reads the trajectory.

- The trajectory adapter preserves the installed frame package's public names for compatibility imports.

- Builds without OpenMP or chemfiles, such as dseams-r on macOS, no longer carry functions nothing calls, so Clang's ``-Wunneeded-internal-declaration`` and ``-Wunused-function`` stay quiet. The unused ``tallyRing`` in ``shell2_count.cpp`` and the per-atom counting path it served are gone, and helpers that only OpenMP or chemfiles builds call are compiled only there.

- ``libyodaLib``, and every program and binding that loads it, finds ``chemfiles::seams_with_frame`` in a pixi or conda environment. The patched chemfiles is built as ``libseams-chemfiles``, with the soname ``libseams-chemfiles.so.0.10``. Meson renamed it only when ``patchelf`` was on ``PATH``, and pixi does not install ``patchelf``. Without it the library kept the soname ``libchemfiles.so.0.10``, and the loader opened the unpatched conda copy that the conda compiler puts first on the RPATH.

- The generated version header takes its text from the Meson project version, and the install and tutorial pages name that release without a second copy of the number.

- The vesin 0.5.7 fallback builds under ``-Werror`` with GCC 15 and Clang 21. A wrap patch orders the ``BoundingBox`` initializers with the members, value-initializes ``VesinNeighborList`` instead of clearing it with ``memset``, and leaves the debug-only allocation length unnamed in release builds.

- Recording transcript comparison ignores the note LAMMPS prints when ``OMP_NUM_THREADS`` is unset, so the transcript matches with or without that variable. The ``using 1 OpenMP thread(s)`` line after it is still compared.

- The brine, interface, nucleation and rings picture tracks now show the paper-frame transcripts: 873 atoms with hexagonal 352 and water 434, the 864-molecule interface, 148 nucleation frames, and the 11-frame mW cell. Every tape output and spoken number must agree with its transcript.

- Recording validation distinguishes an unavailable engine or frame from a failed scene. Every scene that runs must match its own transcript, and all remaining tapes continue to run.

- ``-Dwith_cli=false`` configures again; ``seams_lang_fixtures`` referenced the CLI target unconditionally, so ``pip install .`` failed.
