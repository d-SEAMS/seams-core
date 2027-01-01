<!-- https://docs.dseams.info/reference/release-2.18.md -->

# 2.18.8 release notes {#release-notes}

These notes describe the user-visible changes in this release.

## 2.18.8 {#id1}

### Changed {#changed}

- Bumped `subprojects/rgsafemath.wrap` to `v0.8.0` and `subprojects/linkcell.wrap` to `v0.8.7`, hardened count-cut cache hashing, config parsing, and `makePath` error handling, updated the `-Dwith_chemfiles=disabled` Neumaier reference ring count in `tests/test_smooth_cv.cpp`, and aligned Ozaki Scheme II source comments with the published IJHPCA 2026 DOI (`10.1177/10943420261467787`).

## 2.18.7 {#id2}

### Fixed {#fixed}

- Replaced `long double` ring-weight accumulation in `src/ring_count_fast.cpp`, `src/ring_count_dense.cpp`, and `tests/test_smooth_cv.cpp` with 106-bit IEEE-754 double-double (`DD`) arithmetic and disabled FP contraction across the ring-count, smooth-CV, and Ozaki translation units so macOS ARM64 matches x86_64 bit-for-bit despite 64-bit `long double` and hardware FMA; added `-Dbuildtype=debugoptimized` to `pixi.toml` (`setup`), `.github/workflows/ci_test.yml` (`unsigned-char`), and `.github/workflows/ci_clang_warn.yml` (`clang21-all`) to prevent `-O0` test timeouts in `smooth_cv`, `smooth_cv_published_inputs`, and `ring_oracle`.

## 2.18.6 {#id3}

### Fixed {#id4}

- Added the `with_highway` Meson feature option (`auto`, `enabled`, `disabled`) in `meson_options.txt`, `meson.build`, `tests/meson.build`, and `docs/orgmode/getting-started/install.org`; removed the local `within2` lambda in `src/coverage_stream.cpp` to fix GCC 15 `lcov` inconsistent-record errors; reverted `twoSum` and `twoProd` in `src/ring_count_dense.cpp` to plain IEEE-754/FMA arithmetic and replaced the stack spill in `reduce512` with register-only AVX-512 reduction (fixing `smooth_cv` and `ring_oracle` timeouts, the macOS ARM64 2-ULP diff, and the GCC ASan SEGV); updated `subprojects/rgsafemath.wrap` to `v0.7.0`; and ignored `subprojects/rgdesc/` and `subprojects/rgsafemath/` in `.gitignore`.

## 2.18.5 {#id5}

### Fixed {#id6}

- Avoided PLT interposition of `seams_path_nframes` in `bindings/cxx/seams_lang.cpp`, added the missing entry to `tests/capi_sections.txt`, raised the `smooth_cv` test timeout, and mirrored extensionless HTML routes in `.github/workflows/ci_docs.yml` for lychee dotted-filename checks.

## 2.18.4 {#id7}

### Fixed {#id8}

- Added `seams_soap_spectrum` to `scripts/abi_baseline.txt`, `docs/examples/c_api_tour.c`, and `docs/api/c.md`; aligned `docs/finalize_seo.py` and `docs/check_seo.py` with lowercase extensionless canonical URLs; fixed `2.18.3` towncrier spacing in `CHANGELOG.md`; and updated `subprojects/rgsafemath.wrap` to `v0.6.0` (dropping the superseded `0.5.3` lockfile patch).

## 2.18.3 {#id9}

### Added {#added}

- Cage occupancy can be read as the radius assignment and the ray-parity inside test together. An ion shell reports that census beside the capped-ring and broken-ring counts.

### Fixed {#id10}

- Moved the `2.18.2` towncrier fragment into `changelog.d/2.18.2/` and rebuilt its `CHANGELOG.md` section so `docs/check_towncrier.py` passes cleanly on release tags.

## 2.18.2 {#id11}

### Fixed {#id12}

- Regenerated the C API documentation, ```docs/capi/symbols.txt````, ````tests/capi_symbols.txt````, ````tests/capi_sections.txt````, and contract checks to cover ````seams_soap_spectrum```` (134 exported functions), pinned ````subprojects/linkcell.wrap```` to the immutable ````v0.8.6```` commit SHA (and updated ````scripts/check_external_linkcell.sh```` to dereference tag pins), and patched ````subprojects/rgsafemath.wrap```` so ````rgsafemath```` ````v0.5.3```` ````Cargo.lock``` matches its workspace version during offline vendored tarball builds.

## 2.18.1 {#id13}

### Fixed {#id14}

- Updated the `rgsafemath` wrap to `v0.5.3` and split header-only vs link-time propagation across `libyodaLib` so static subproject builds (including `PydSEAMSlib` wheels) and offline vendored source tarballs build cleanly without `link_whole` conflicts. Disabled the optional `with_rgdesc` subproject by default, skipped `rgdesc` during offline Cargo vendoring, resolved `-Wshadow` warnings in `src/voronoi_qlm.cpp`, and exported `seams_has_structure_readers` for `dseams-plumed` subproject builds.

## 2.18.0 {#id15}

### Added {#id16}

- `seams_cv_value()` accepts `SEAMS_CV_CAGE_LABEL`, the soft population of the water, hexagonal, double-diamond and both labels from the cutoff-graph ring flags.
- seams_coverage returns the projected area of the primitive rings on the XY, XZ, and YZ planes. A frame is covered without copying the rings out. The monolayer writer uses that sum for the coverage columns.
- `seams_cv_value()` accepts `SEAMS_CV_EQUATOR_COUNT`, the soft number of hexagons that pass the equatorial test and are not hexagonally affiliated.
- `seams_cv_value()` accepts `SEAMS_CV_GYRATION_E2`, the sum of the pairwise products of the gyration eigenvalues. The term stays smooth on a flat cluster and its gradient is nonzero when an in-plane motion changes the extent. The ellipsoid volume is unchanged. A zero total weight still returns 0, and a non-compact selection keeps the minimum-image placement with a finite value and gradient.
- `seams_cv_value()` accepts `SEAMS_CV_PRISM_STACKS`, the soft number of vertex-disjoint equal rings that pass the prism basal test in either direction.
- Wire optional `rgsafemath` (>=0.5.2, `-Dwith_rgsafemath=auto|enabled|disabled`, `subprojects/rgsafemath.wrap`) as the certified compensated floating-point backend for `SEAMS_PRODUCT=dot2`, Residue Number System Ozaki Scheme II (`SEAMS_PRODUCT=ozaki2`), compensated summation (`SEAMS_SUM=neumaier`), and permutation/thread-order invariant reproducible summation (`SEAMS_SUM=repro`). Pin `linkcell` to `v0.8.6` (dropping local Meson subproject patches), add `seams --features` reporting for `rgsafemath` and `rgdesc`, `--no-cite` / `DSEAMS_NO_CITE=1` runtime citation suppression, and update `voronoi_qlm.cpp` to use `linkcell`’s per-call clipped row-grid API (`for_point`/`for_point_shell`/`for_point_within` with `[lower, upper]` bounds) without thread-local state.

### Changed {#id17}

- Declined conflict components of 20 vertices or fewer stay on the branch-and-bound search. A larger bipartite component is a König matching: up to 512 vertices the matching and the repair walk return the lexicographically least maximum set in rank order, and from 513 to 4096 vertices the matching is used only when the rank-greedy set is already maximum. Past 4096 vertices, and when that greedy set is short of the maximum, the component stays on the search. A non-bipartite component uses treewidth DP when it has at most 512 vertices and minimum-degree elimination width at most 11, and the search otherwise. On the König and DP path the kept set can differ from the branch-and-bound pick at the same size. PackingCertificate method 3 records a packing that used that path and did not use the search.
- Documented that facet weights are double-precision face areas over the cell surface, while freud 3.6.1 tessellates float32 coordinates and omits a face whose voro++ normal is zero. bench/match_freud.py applies that definition on both sides at the original 1e-4 tolerance.
- A stored ring count of length 3 to 6 is a Neumaier compensated sum in double, rounded once. The bits do not depend on the width of long double. The published ice Ih frame stays 223.25918830373843 with chemfiles and 223.25918830373865 without it.
- A stored frame sums ring counts of length 3 to 6 by adding the stored ring weights in double, in ring order. A frame that does not store its cycles uses the neighbourhood join, with no degree cut and no search-step cap. Both match the earlier ring sum bit for bit. A ring longer than six still walks stored cycles, and a stored ring or a ring gradient still stops at the candidate limit.
- Dense crystal graphs with more than 128 atoms, at most 512 atoms, and degree at least 80 sum rings of length 3 to 6 with a 2-slice matrix product instead of the neighbourhood join. The hexagon term stores the cube of the atom count in doubles, 1 GiB at 512 atoms, so larger frames stay on the join. The pentagon 5-clique term is accumulated in long double, because a double product of that contraction rounds one ulp below the neighbourhood join on the 432-atom crystal. On the published frames the counts match the join to the last bit with or without BLAS, with one or four BLAS threads, and with the scalar kernel or AVX-512, where long double is the x87 80-bit type. Other dense graphs can differ from the join, or between a BLAS and a plain-loop build, by a few ulp. Other frames stay on the neighbourhood join.
- Sparse ring counts above 2048 atoms look up each bond and gap weight in an open-addressed row. The 9000-atom frames keep the same doubles and the speed of the previous walk.
- Voronoi neighbour bins follow each box length at the mean spacing, and a long box with a thin occupied axis is closed by periodic images instead of a cube of the empty volume.
- Voronoi volumes and facet-area weights apply strict bisectors on a compact degree-3 cell, and continue a marginal bisector on the polygon mesh from the cuts already made.
- A Voronoi plane through several cell vertices is cut in the edge table, on those vertices.
- A Voronoi bisector through one vertex of the edge cell is applied on that cell. The vertex gains one edge and the polygon mesh is not rebuilt for that plane.
- Voronoi volumes and facet-area weights keep a closed cell between cutoff passes, reject neighbour bins that cannot cut a flat cell, and close a thin periodic direction with images of the layer already in hand.
- Voronoi reuses the neighbour grid, the clipper, and the face-vertex buffers across frames, and a face of at most twelve vertices no longer allocates.
- Voronoi neighbour bins stay no finer than half the current search radius, and a filled box keeps the cutoff edge. A long box with a thin occupied axis is still binned at the mean spacing.
- Voronoi volumes and facet-area weights keep a requested radius that sits near one neighbour shell, and defer a much wider radius until a cell is still open.

### Fixed {#id18}

- Projected ring coverage on a dense cutoff graph is summed while the primitive rings are counted, instead of storing one vector per ring. A 16-atom body-centered cell at a 3.5 Å cutoff still has 560 triangles, and the three projected areas match that ring list.
- The smooth ring search grows each simple cycle once, from its lowest-index atom, as two vertex-disjoint paths no longer than half the ring. A root may take the sum of D^k path steps for k from 1 to half the ring, D the largest degree, and at most the smaller of the square of that sum and the square of the maximum ring times that sum cycles. Passing either stores no cycles, and the error names that limit and the root. The stored cycles of one frame hold at most 2147483647 ring atoms, and passing that is refused the same way. A complete graph is refused before the search when its closed-form cycle count or its simple-path node count passes that budget. Shortcuts longer than two edges are limited per ring by that same degree and ring size, and they are not stored. Hexagon pairs are indexed by vertex pair at every frame size.
- A Voronoi cell kept between cutoff passes resumes from its own neighbour list. The scratch buffer of the site handled next on the same thread is no longer left in that list.
