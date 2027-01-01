<!-- https://docs.dseams.info/reference/release-2.16.md -->

# 2.16.4 release notes {#release-notes}

These notes describe the user-visible changes in this release.

## 2.16.4 {#id1}

### Changed {#changed}

- Eliminated redundant work on two-pass C API queries: `seams_rdf`, `seams_running_cn`, `seams_density_axis`, `seams_msd_curve`, `seams_hbond_tcf_curve`, and `seams_reorient_curve` answer size-only queries and short-buffer rejections in O(1), `partial_of` avoids copying uniform-type point clouds, `seams_directed_hbonds` and `seams_hbond_edges` reuse the count-pass result on the matching fill call without lingering memory, and `HbondLifetimeAccumulator::push` reuses its edge scratch buffer across frames.

### Fixed {#fixed}

- Release builds keep the optimization level Meson was given. Pixi activation and the conda-forge recipe remove whole-token -O flags from the compiler variables before meson setup, so a conda-forge -O2 no longer overrides -O3, and -Wl,-O2 stays. The -D_FORTIFY_SOURCE that came with that -O goes too, because a FORTIFY define without optimization warns under -Werror; Meson restores the level for any build that optimizes, so unoptimized builds build and optimized builds keep the hardening. The pore disk-intersection roots are sorted with an explicit two-element swap, which is exact and keeps the release -O3 build free of GCC’s -Warray-bounds false positive under -Werror.

## 2.16.3 {#id2}

### Fixed {#id3}

- Include the integer type declarations required by the vendored cxxopts header so its configuration smoke test works with GCC 16.
- Keep source offsets for dense ring handles so reverse and random reads reuse the census prefix. Check each source against its recorded count and retain only one ring page.
- Install matching bundled LinkCell and minimage headers for C++ development consumers, and advertise the LinkCell exception library or external dependencies through `seams-core.pc`.
- Check ring-count accumulation before converting to the public integer bins, including worker reductions and quenched count differences. Unrepresentable counts return a range error.
- Preserve small positive smooth hexagon weights by summing compatible paths directly, including when several nearly fully bonded shortcuts compete.
- Propagate allocation failures in the summed smooth ring walk to the API error handler across OpenMP workers.

## 2.16.2 {#id4}

### Changed {#id5}

- The smooth-CV summed ring count reads a dense neighbourhood row from its stored index instead of probing the sparse hash table, and each thread clears only the ring-count bins a walk actually reached instead of the whole table. The OpenMP ring walk also moved out of the generic switch-exponent lambda into its own function template, so it builds under Clang as well as GCC. On the 432-atom `bcc-real-30` fixture, the summed ring count is about 1.27 times faster than before at 1 thread and at 8 threads, and its counts of every ring size are bit-identical to the previous walk at both thread counts.

### Fixed {#id6}

- Coverage and quenched analysis count primitive rings on a dense cutoff graph instead of storing one vector per ring. The size histogram is the full count, and a ring index still returns that ring.
- A frame whose rings the handle does not store refuses, with `SEAMS_ERR_INTERNAL`, a ring walk that would write past the census count or end short of it, instead of writing past a buffer sized by `seams_rings_count()`. `seams_rings_find()` refuses with `SEAMS_ERR_RANGE` a frame with more rings than an `int` indexes, or a census bin that wrapped, instead of keeping a wrong count. The header now says that such dense frames give size-only symmetry codes, with no cage or prism codes.
- Smooth ring counts of length at most 6 are the sum over every simple cycle when listing them would pass the ring-search limit, instead of failing those frames.
- Ring counts past the search limit keep each atom’s distance-3 neighbourhood instead of two dense pair matrices, so a large sparse frame no longer asks for a quadratic allocation.
- The Yggdrasil build copies the backward-cpp overlay onto a pre-seeded subproject, which is what the offline recipes have to do because Meson does not re-apply wrap patches once that directory contains meson.build.

## 2.16.1 {#id7}

### Fixed {#id8}

- Use the compact layout for generated C and C++ reference pages so that the symbol signature and local outline have room apart from the book navigation.
- Direct the API map’s Python order analysis examples to public `pydseams.Frame` methods and the runnable tutorial.
- Validate the core against the current public Python bindings by default. Set `PYDSEAMSLIB_REF` to pin a binding branch or tag.
- The `seams rdf` and `seams cn` commands load the requested species for an explicit same-species `--pair-types` selection in both single-frame and frame-range runs.
- Same-species coordination numbers account for the central site excluded from the radial distribution normalization. A shell with four neighbours integrates to four, including in small simulation cells.
- Place the periodic Voronoi tutorial under Rings, cages, and order and link to it from Confined ice.
- Use the shipped ice Ih trajectory path in the C Voronoi tutorial so the documented program also runs from a source checkout.

## 2.16.0 {#id9}

### Added {#added}

- `SEAMS_EH_STATIC` leaves `SEAMS_EH_API` empty on Windows so a single-module embedder keeps the exception class in the current module. libyodaLib keeps building with `SEAMS_EH_EXPORT`.
- The native Voronoi tessellator produces certified volumes, surface areas and oriented face vertices. Each face identifies its neighbouring site and periodic lattice shift.

### Changed {#id10}

- The Python tutorials and generated reference use the single `pydseams.Frame` interface from the `pydseamslib` distribution.
- A release bump moves notes staged under a version newer than the last tag into the version it cuts, drops `CHANGELOG.md` sections newer than the last tag, renders a series that lost such a release again as of its newest tag, and runs the changelog, bump and retarget self-tests before the commit and tag, so a fix staged as a patch lands in the minor release a later feature selects without hand edits.
- The offline source-tarball workflow uploads `tarball-results/` with actions/upload-artifact 7.0.2. The release workflow’s tarball and distro jobs download the `release` artifact into `dist` with actions/download-artifact 8.0.2.
- Share periodic Voronoi vertices and edge intersections across adjacent faces. Construct each new facet by walking its boundary.
- Retry only uncertified periodic Voronoi cells. Reuse their supporting planes and read each expanded search shell from LinkCell’s periodic grid.

### Fixed {#id11}

- Keep release-note validation independent of fragments for other versions.
- Run the cubic-ice ring and clathrate cage censuses in the migration guide and keep its C API mappings in sync.
- Voronoi-weighted bond order includes all periodic images that share a facet, including self-images in small cells. Use the displacement to each face’s generator to evaluate its bond-order contribution.
- Bound periodic Voronoi image searches by the cell geometry. Small starting radii can reach distant periodic images in elongated cells.
